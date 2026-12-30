(gpu_usage)=

# Using the GPU

PyORBIT 12 can dispatch selected model calculations to an NVIDIA GPU. Model
setup, sampler control flow, and some per-sample work still run on the host.

:::{admonition} *Thank you*!
:class: tip

Thank you [Tiziano Zingales&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0001-6880-5356), for the improvements described in this page!
:::

## Note on GPU acceleration

GPU acceleration comes in two flavours:
- acceleration only to the tinyGP modules, provided by [Jinglin Zhao&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0001-5290-2952) and described in [Code speed-up](code_speed_up.md)
- acceleration on a wider selection of models, prepared by [Tiziano Zingales&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0001-6880-5356) and described in this page



## Installation

The base install requires Python `>=3.14` and pins `jax==0.12.1` and
`jaxlib==0.12.1`. The `gpu` extra in `pyproject.toml` adds
`jax[cuda12]==0.12.1`, `ml-dtypes==0.7.0`, `cupy-cuda12x>=14.2.0,<15`,
and `jaxoplanet==0.2.0`. tinygp and S+LEAF are base dependencies.
`extra_requirements.txt` installs the PyDE and BATMAN forks. The transit model
uses BATMAN during setup on both backends.

From the repository root in a Python 3.14 environment on Linux or WSL2 with
a CUDA 12-compatible NVIDIA driver:

```{code} bash
python3.14 -m venv .venv-gpu
source .venv-gpu/bin/activate
python -m pip install -e '.[gpu]' -r extra_requirements.txt
python -m pip check
nvidia-smi
JAX_PLATFORMS=cuda JAX_ENABLE_X64=true python -c \
  'import jax; print(jax.__version__, jax.default_backend(), jax.devices())'
python -c 'import cupy; print(cupy.__version__, cupy.cuda.runtime.getDeviceCount())'
```

JAX should report a CUDA device, and CuPy should report at least one device for
the S+LEAF ESP path. See the [JAX installation guide](https://docs.jax.dev/en/latest/installation.html)
for driver and platform support. If CuPy cannot find the CUDA 12 libraries
needed by the ESP kernel, see the [CuPy CUDA 12 package](https://pypi.org/project/cupy-cuda12x/14.2.0/)
for CUDA Toolkit and `ctk` installation options.

## YAML settings and device selection

```yaml
parameters:
  gpu: true
  gpu_device: 0
  gpu_verbose: true
  gpu_workers: 1

solver:
  nested_sampling:
    use_threading_pool: false
```

- `parameters.gpu` defaults to `false`. With `true`, the run initializes
  the PyORBIT GPU backend, enables JAX float64, and checks the fit against the
  GPU allowlists during setup. An unavailable GPU or an incompatible model
  raises `GPUSupportedModelError`. With `false`, PyORBIT disables its GPU dispatch
  and leaves JAX's platform selection to the environment. A tinygp model can
  therefore still use CUDA when JAX chooses it.
- `gpu_device` sets `CUDA_VISIBLE_DEVICES` if the variable is unset. It
  defaults to `0`. An existing CUDA mask takes precedence, and PyORBIT uses
  the first GPU JAX sees. Set the mask before launching to make the choice
  explicit when using multiple cards.
- `gpu_verbose` defaults to `false`. Set it to `true` to print the JAX
  backend, device, and float64 status.
- `gpu_workers` and `gpu_vram_fraction` configure the dynesty GPU
  pool. The default `gpu_workers: 1` runs GPU likelihoods in the main
  process. CPU runs use `solver.nested_sampling.use_threading_pool`.

`python PyORBIT_Run.py <sampler> <config.yaml>` reads `gpu: true` and supplies
CUDA and float64 environment defaults before importing PyORBIT. The installed
`pyorbit_run` command initializes the GPU backend after reading the YAML.
To select CUDA before imports with either launcher, set the environment
explicitly:

```{code} bash
CUDA_VISIBLE_DEVICES=0 JAX_PLATFORMS=cuda JAX_ENABLE_X64=true \
  pyorbit_run emcee fit.yaml
```

Use the concrete platform name `cuda` in `JAX_PLATFORMS`. Restart the process
if JAX has already selected another backend. For a CPU baseline use
`gpu: false` and start a fresh process with `JAX_PLATFORMS=cpu`. Set
`JAX_ENABLE_X64=true` for both legs of a numerical comparison.

### GPU memory

For a single-process GPU run, PyORBIT supplies XLA allocator defaults if the
corresponding `XLA_PYTHON_CLIENT_*` variables are unset. It normally requests
preallocation with fraction `0.30`. If the first `nvidia-smi` row reports less
than 10 GiB free, it requests on-demand allocation with fraction `0.10`.
An existing `XLA_PYTHON_CLIENT_PREALLOCATE` or
`XLA_PYTHON_CLIENT_MEM_FRACTION` takes precedence at initialization. If the
XLA variable is unset, `PYORBIT_XLA_PREALLOCATE` or
`PYORBIT_XLA_MEM_FRACTION` can supply its value. Set the desired variables
before launch. These settings control the JAX allocator. Budget separately
for CuPy, CUDA contexts, and other processes.

## Supported models

`GPU_ALLOWED_MODELS` and `GPU_ALLOWED_COMMON` in `pyorbit/model_definitions.py`
define the setup check. The table lists the YAML model keywords and the work
dispatched by each supported class. A fit can contain common parameter objects
only if their classes also pass the common allowlist. Planets, activity,
stellar parameters, and limb darkening are examples of allowed common
objects. `CommonSpectrograph` and `CommonExomoons` are outside that list.

| YAML model keyword | Class or family | Execution with `gpu: true` |
|---|---|---|
| `radial_velocities`, `planetary_velocities`, `rv_planets` with `orbit: circular`, `keplerian` or `apodized` | `RVkeplerian`, `ApodizedRVkeplerian` | JAX Keplerian RV and apodization |
| `transit_times` with `orbit: circular` or `keplerian` | `TransitTimeKeplerian` | JAX conversion from mean longitude when needed, with NumPy epoch calculation on the host. An explicit `Tc` skips that conversion |
| `batman_transit` | `Batman_Transit` | jaxoplanet light curve for `orbit: circular` and `ld_quadratic` |
| `spleaf_esp`, `spleaf_exponentialsineperiodic` | `SPLEAF_ESP` | CuPy CUDA ESP likelihood with SciPy Bessel weights |
| `spleaf_multidimensional_esp`, `spleaf_multidimensional_exponentialsineperiodic` | `SPLEAF_Multidimensional_ESP` | CuPy CUDA ESP likelihood with SciPy Bessel weights |
| `tinygp_quasiperiodic`, `tinygp_quasiperiodic_derivative`, `tinygp_quasiperiodic_cosine`, `tinygp_quasiperiodic_squaredexponential`, `tinygp_sho`, `tinygp_matern32` | Single-dataset tinygp classes | JAX through tinygp |
| `tinygp_multidimensional_quasiperiodic`, `tinygp_multidimensional_quasiperiodic_cosine`, `tinygp_multidimensional_quasiperiodic_squaredexponential`, `tinygp_multidimensional_matern32`, `tinygp_multiquasiperiodic_trainedsquaredexponential` | Multi-dataset tinygp classes | JAX through tinygp |
| `polynomial_trend` | `PolynomialTrend` | JAX polynomial evaluation |
| `common_offset`, `common_jitter`, `dilution_factor`, `local_dilution_factor`, `normalization_factor`, `local_normalization_factor`, `subset_normalization_factor` | Offset, jitter, dilution and normalization models | Scalar bookkeeping and arithmetic |

The tinygp aliases without the underscore before `cosine`,
`squaredexponential` or `trainedsquaredexponential` also map to the listed
classes. BATMAN's GPU path checks the configured orbit type, so use
`orbit: circular` even if the Keplerian eccentricity would be fixed to zero.
`supersample_factor` and `exposure_time` apply per light curve, with the
exposure specified in seconds in YAML.

PyTransit, BATMAN's TTV/subset/eclipse variants, TRADES, Rossiter–McLaughlin,
the S+LEAF `_slow` and `_devel` variants, and the shared/local/subset polynomial
models require CPU mode. For example, the gate can suggest
`tinygp_quasiperiodic` for `gp_quasiperiodic` or `tinygp_matern32` for a
celerite2 Matérn-3/2 model. Check the kernel and priors when substituting a GP.

## Samplers and results

| Command | Behavior in PyORBIT 12 |
|---|---|
| `emcee` | With GPU enabled, the sampler and its PyDE warmup run in a single process, even with `use_threading_pool: true`. With emcee 3.x, included priors, and a compatible fit structure, PyORBIT automatically batches walker likelihoods. GP/internal likelihoods and models without `compute_batch`, including the transit and trend models, use per-walker evaluations. A batched evaluation can also revert to per-walker evaluation at runtime. There is no YAML `vectorize` switch for this path. |
| `dynesty`, `dynesty_static` | With `gpu: true` and `gpu_workers: 1`, likelihood evaluations run in the main process. The ordinary process pool is suppressed. With `gpu: true` and `gpu_workers > 1`, dynesty starts the GPU worker pool. With `gpu: false`, the ordinary CPU pool or serial execution follows `solver.nested_sampling.use_threading_pool`. |
| `dynesty_dryrun` | Builds the model through the dynamic dynesty entry point and skips nested sampling. It checks setup and evaluates the point obtained from the centre of the prior unit cube. |
| `dynesty_static` | Uses a separate implementation that reads `solver.nested_sampling.use_threading_pool` and ignores the GPU worker settings. Set the pool flag to `false` for a single-process GPU trial. |
| `pyde`, `emcee_mpi`, `nautilus` and other entry points | Each uses its own execution path. The GPU guards and automatic walker batching in `emcee` apply only to that entry point. |

The [dynesty worker pool](https://github.com/joshspeagle/dynesty/blob/v3.1.0/py/dynesty/pool.py)
starts fresh processes via `spawn`. On its first task, each worker
initializes the GPU backend from the YAML parameters before building or
evaluating its model. Later tasks reuse that worker's model. Prior
transforms called in the main process reuse its existing model.

The workers inherit `XLA_PYTHON_CLIENT_PREALLOCATE=false` and the configured
`gpu_vram_fraction` as `XLA_PYTHON_CLIENT_MEM_FRACTION`. The fraction
defaults to `min(0.30, max(0.05, 0.90 / (gpu_workers + 1)))`. The main
process initializes JAX before this pool starts and keeps its own
allocator settings.

`pyorbit_results` is a separate process that reloads the fit but skips
`gpu_backend.initialize()`. The YAML `gpu` setting alone leaves PyORBIT's
GPU dispatch disabled in that process. JAX-native models still follow JAX's
environment. For predictable CPU post-processing, launch with
`JAX_PLATFORMS=cpu`. `parameters.results_cpu_threads: 1` selects serial
results evaluation. When using a results pool, PyORBIT prefers `spawn` over
`fork` when JAX is loaded and includes timeout and serial fallback handling.

## Reproducing measurements on PyORBIT 12

The dependency declarations, model dispatch, and sampler behavior above were
checked against PyORBIT 12.0.1. The NumPy and JAX Kepler solvers use a float64
residual tolerance of `1e-12` and up to 20 updates. The archived benchmarks
used the earlier one-update solver.

In WSL with Python 3.14.10, NumPy 2.5.5, JAX/jaxlib 0.12.1, and
jaxoplanet 0.2.0, the probe passed on the CPU. The maximum absolute
differences were `2.11e-11` across the tested RV grids and `3.75e-09` in
the synthetic transit flux. A small synthetic RV fit also completed with
emcee and dynesty, and the Kepler-63 b example below passed
`dynesty_dryrun` on the CPU. The CUDA extra resolved in a dependency check.
This WSL environment
had no NVIDIA device available, so CUDA timings and CPU–CUDA numerical
comparisons for PyORBIT 12.0.1 remain pending.

### Kernel parity and latency

From the repository root, activate the environment installed above. The probe
compares NumPy with the JAX Keplerian RV implementation and BATMAN with the
jaxoplanet transit implementation. It checks numerical agreement before
reporting warm median latency. JAX inputs are staged ahead of time. Timings
include synchronizing and bringing the output to the host. The CPU mode
exercises the same JAX implementations on the CPU.

```{code} bash
git rev-parse HEAD
python -m pip freeze --all
nvidia-smi

python -m tools.gpu_cpu_parity --platform cpu
CUDA_VISIBLE_DEVICES=0 python -m tools.gpu_cpu_parity --platform cuda
```

For just the CPU probe, install the base package, the source dependencies and
`jaxoplanet==0.2.0` in a Python 3.14 environment.

```{code} bash
python -m pip install -e . -r extra_requirements.txt 'jaxoplanet==0.2.0'
python -m tools.gpu_cpu_parity --platform cpu
```

### Fit wall time

Use two copies of a GPU-compatible fit configuration with the same data,
priors, sampler settings, and stopping criteria. Set `gpu: false` in
`fit_cpu.yaml` and `gpu: true` in `fit_gpu.yaml`. Use different, fresh
`output` names to avoid reusing checkpoints. Keep `gpu_workers: 1` and
disable the CPU process pools in both legs. For emcee, disable
`use_threading_pool` in both `solver.pyde` and `solver.emcee`. For dynesty,
disable it in `solver.nested_sampling`.

For a concrete dynesty A/B using the public Kepler-63 b inputs, run this from
the PyORBIT 12 checkout with the environment above activated.

```{code} bash
pyorbit_source="$PWD"
fit_dir=$(mktemp -d)
git archive dd27902683502367265b3d96437a40fe1b0bc7a7 development/examples/kepler63b_gpu \
  | tar -x -C "$fit_dir"
cd "$fit_dir/development/examples/kepler63b_gpu"
python - <<'PY'
from pathlib import Path
import yaml

source = Path("TOI1554_GPU_dynesty_phot_WIDE_Trend.yaml")
for backend, gpu in (("cpu", False), ("gpu", True)):
    config = yaml.safe_load(source.read_text())
    config.update(output=f"fit-{backend}")
    config["parameters"].update(gpu=gpu, gpu_workers=1, gpu_verbose=True)
    config["solver"]["nested_sampling"]["use_threading_pool"] = False
    Path(f"fit_{backend}.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
PY
```

Run each leg from the directory containing its data. Use `dynesty_dryrun`
in place of `dynesty` for a setup check before starting the fit.

```{code} bash
sampler=dynesty  # use emcee for configs with emcee settings
env -u PYORBIT_GPU JAX_PLATFORMS=cpu JAX_ENABLE_X64=true \
  /usr/bin/time -p python "$pyorbit_source/PyORBIT_Run.py" \
  "$sampler" fit_cpu.yaml > fit_cpu.log 2>&1
CUDA_VISIBLE_DEVICES=0 JAX_PLATFORMS=cuda JAX_ENABLE_X64=true \
  /usr/bin/time -p python "$pyorbit_source/PyORBIT_Run.py" \
  "$sampler" fit_gpu.yaml > fit_gpu.log 2>&1
```

Record the device, package versions, settings, and seed if the harness controls
it. Check that both fits completed and keep the sampler logs. For emcee, record
whether the batch path was selected. Time `pyorbit_results` separately.

## Historical measurements from PR #96

The [PR #96 head](https://github.com/LucaMalavolta/PyORBIT/tree/dd27902683502367265b3d96437a40fe1b0bc7a7)
was PyORBIT 12.0.0b0. Its GPU extra used JAX 0.6.2, jaxoplanet 0.1.0,
CuPy 13.x, and NumPy below 2. The [archived GPU guide](https://github.com/LucaMalavolta/PyORBIT/blob/dd27902683502367265b3d96437a40fe1b0bc7a7/docs/gpu_usage.md)
records the November 18, 2026 measurements and the original tolerances.

| Historical workload | Reported measurement |
|---|---|
| Transit, S+LEAF ESP, and tinygp parity probes | Maximum absolute differences of `7.794456e-09` in transit flux, `1.742301e-07` in ESP log likelihood, and `1.935405e-09` in tinygp log probability |
| Kepler RV at 100,000 points, transit at 10,000 points, ESP at 1,000 or 5,000 points | CPU/GPU median time ratios of 36.55×, 1.38×, and 0.18×, respectively |
| Kepler-63 b emcee fit, 68 walkers and 500 steps, GP with per-walker evaluation | 25.9 s with `gpu: false` and 69.8 s with `gpu: true`. The timing excludes post-processing |
| Separate synthetic emcee batch harness | Approximately 1.83–1.87× relative to the per-walker GPU path |

### Historical reproduction

The `development/` scripts are tracked at the PR head. Use a separate
worktree and environment. These commands recreate the old dependency
constraints and run the archived probes. Exact timings also depend on the
original hardware and resolved transitive dependencies.

```{code} bash
git worktree add --detach ../PyORBIT-pr96 dd27902683502367265b3d96437a40fe1b0bc7a7
cd ../PyORBIT-pr96
python3.11 -m venv .venv-pr96
source .venv-pr96/bin/activate
# Keep the supplemental dependencies without their conflicting stack pins.
history_requirements=$(mktemp)
sed -E '/^(jax(lib)?|numpy|scipy)[[:space:]]*[<>=]/d' extra_requirements.txt > "$history_requirements"
python -m pip install -e '.[gpu]' -r "$history_requirements"
python -m pip check
python -m pip freeze --all

python development/gpu_cpu_parity.py
for probe in development/gpu_parity_b{1_transit,3_esp,4_apodized,5_trend,6_tinygp}.py; do
  python "$probe" || break
done
python development/gpu_perf_surfaces.py --mode all --reps 11 --warmup 3 \
  --logdir "$(mktemp -d)"
python development/emcee_v2_ab.py
```

The historical tree includes a
[Kepler-63 b dynesty example](https://github.com/LucaMalavolta/PyORBIT/tree/dd27902683502367265b3d96437a40fe1b0bc7a7/development/examples/kepler63b_gpu)
with data and YAML files. For a new single-process A/B, use those inputs as
templates, set `gpu_workers: 1` in both configurations, and use the fit commands
above. The historical 25.9 s and 69.8 s measurements came from emcee.
To rerun that exact workload, supply the original emcee YAML and data directory
to the archived driver in its expected Conda environment:

```{code} bash
PYORBIT_REPO_DIR="$PWD" bash development/run_kepler63b_gpu_test.sh \
  /absolute/path/to/kepler63b-data /absolute/path/to/original-emcee.yaml
```

The archived `gpu_clean_run.sh` also expects named Conda environments and an
author-specific input directory. Use the individual commands above for the
portable kernel and synthetic emcee runs.
