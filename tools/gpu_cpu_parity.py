"""Compare PyORBIT's NumPy/BATMAN and JAX kernels on synthetic inputs."""

import argparse
from importlib.metadata import version
import os
from statistics import median
import sys
from time import perf_counter


def measure(evaluate, to_host, repeats):
    start = perf_counter()
    result = to_host(evaluate())
    first_ms = (perf_counter() - start) * 1000
    for _ in range(3):
        to_host(evaluate())
    samples = []
    for _ in range(repeats):
        start = perf_counter()
        to_host(evaluate())
        samples.append((perf_counter() - start) * 1000)
    return result, first_ms, median(samples)


def compare(name, reference, candidate, atol, repeats, np):
    cpu, cpu_first, cpu_warm = measure(reference, np.asarray, repeats)
    jax, jax_first, jax_warm = measure(candidate, np.asarray, repeats)
    if not np.isfinite(cpu).all() or not np.isfinite(jax).all():
        raise ValueError(f"{name}: non-finite kernel output")
    np.testing.assert_allclose(jax, cpu, rtol=0, atol=atol, err_msg=name)
    error = np.max(np.abs(cpu - jax))
    print(
        f"{name}: max abs diff {error:.3g} (atol {atol:g}), "
        f"first CPU/JAX calls {cpu_first:.3f}/{jax_first:.3f} ms, "
        f"warm CPU/JAX medians {cpu_warm:.3f}/{jax_warm:.3f} ms"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", choices=("cpu", "cuda"), default="cuda")
    parser.add_argument("--repeats", type=int, default=11)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be at least one")

    # JAX selects the backend on first use. A requested CUDA run must fail
    # if CUDA cannot initialize.
    os.environ["JAX_PLATFORMS"] = args.platform
    os.environ["JAX_ENABLE_X64"] = "true"
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")

    import jax
    import numpy as np
    import batman

    devices = jax.devices()
    expected = "cpu" if args.platform == "cpu" else "gpu"
    if jax.default_backend() != expected or not jax.config.jax_enable_x64:
        raise RuntimeError(f"Expected JAX {args.platform} with float64, got {devices}")
    device = devices[0]

    from pyorbit.subroutines.kepler_exo import kepler_E, kepler_compute_rv_deltabjd
    from pyorbit.subroutines.kepler_exo_jax import kepler_E_jax, kepler_compute_rv_deltabjd_jax
    from pyorbit.subroutines.transit_gpu import circular_transit

    print(f"Python {sys.version.split()[0]}, JAX device {device}, float64 enabled")
    for package in ("pyorbit-package", "numpy", "jax", "jaxlib", "jaxoplanet", "batman-package"):
        print(f"{package} {version(package)}")
    print(f"3 warmup calls, {args.repeats} timed warm calls per kernel")

    mean_anomaly = np.linspace(0.0, 2 * np.pi, 1024, endpoint=False)
    eccentricity = np.linspace(0.0, 0.99, mean_anomaly.size)
    anomaly = np.asarray(jax.jit(kepler_E_jax)(mean_anomaly, eccentricity))
    np.testing.assert_allclose(anomaly, kepler_E(mean_anomaly, eccentricity), rtol=0, atol=2e-11)
    residual = np.max(np.abs(anomaly - eccentricity * np.sin(anomaly) - mean_anomaly))
    if not np.isfinite(residual) or residual > 1e-12:
        raise ValueError(f"Kepler residual {residual} exceeds 1e-12")
    print(f"Kepler equation: max absolute residual {residual:.3g} rad")

    jax_rv = jax.jit(kepler_compute_rv_deltabjd_jax)
    orbit = (18.0, 21.0, 121.0, 0.8, 76.0, 0.0)
    for size in (1_000, 10_000, 100_000):
        time = np.linspace(-50.0, 50.0, size)
        device_time = jax.device_put(time, device)
        compare(
            f"RV N={size}",
            lambda: kepler_compute_rv_deltabjd(time, *orbit),
            lambda: jax_rv(device_time, *orbit),
            1e-8, args.repeats, np,
        )

    params = batman.TransitParams()
    params.t0, params.per, params.rp, params.a = 0.0, 3.0, 0.1, 10.0
    params.inc, params.ecc, params.w = 88.0, 0.0, 90.0
    params.u, params.limb_dark = [0.3, 0.2], "quadratic"
    time = np.linspace(-0.15, 0.15, 1_000)
    exposure_days = 120.0 / 86400.0
    samples = 5
    cpu_transit = batman.TransitModel(
        params, time, supersample_factor=samples, exp_time=exposure_days
    )
    device_time = jax.device_put(time, device)
    limb_darkening = jax.device_put(np.array(params.u), device)
    compare(
        "Quadratic circular transit N=1000",
        lambda: cpu_transit.light_curve(params) - 1.0,
        lambda: circular_transit(
            device_time, params.per, params.t0, params.rp, params.a,
            np.deg2rad(params.inc), limb_darkening, exposure_days, samples=samples,
        ),
        1e-6, args.repeats, np,
    )


if __name__ == "__main__":
    main()
