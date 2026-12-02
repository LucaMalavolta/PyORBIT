"""JAX implementations of the Keplerian RV and orbital utilities.

PyORBIT loads this module when the GPU backend is enabled.
"""

import jax
import jax.numpy as jnp

import pyorbit.subroutines.constants as constants
from pyorbit.subroutines.kepler_exo import _KEPLER_MAX_ITERATIONS, _KEPLER_TOL, _kepler_step


def kepler_E_jax(M_in, ecc):
    """Solve Kepler's equation for the eccentric anomaly given M and e."""
    mx = jnp.atleast_1d(jnp.asarray(M_in)) % (2. * jnp.pi)
    ecc = jnp.asarray(ecc, dtype=jnp.result_type(mx, ecc))
    return _solve_kepler(mx, ecc)


@jax.custom_jvp
def _solve_kepler(mx, ecc):
    # Fulton starter and the same residual tolerance as the NumPy solver.
    e0 = mx + jnp.sign(jnp.sin(mx)) * 0.85 * ecc
    tol = jnp.maximum(_KEPLER_TOL, jnp.finfo(e0.dtype).eps * jnp.maximum(1., mx))
    ecc_sin = ecc * jnp.sin(e0)

    def needs_update(state):
        iteration, anomaly, ecc_sin = state
        residual = anomaly - ecc_sin - mx
        return (iteration < _KEPLER_MAX_ITERATIONS) & jnp.any(jnp.abs(residual) > tol)

    def update(state):
        iteration, anomaly, ecc_sin = state
        residual = anomaly - ecc_sin - mx
        correction = _kepler_step(residual, ecc_sin, ecc * jnp.cos(anomaly))
        anomaly = jnp.where(jnp.abs(residual) > tol, anomaly + correction, anomaly)
        return iteration + 1, anomaly, ecc * jnp.sin(anomaly)

    _, anomaly, _ = jax.lax.while_loop(needs_update, update, (0, e0, ecc_sin))
    return anomaly % (2. * jnp.pi)


@_solve_kepler.defjvp
def _solve_kepler_jvp(primals, tangents):
    mx, ecc = primals
    dmx, decc = tangents
    anomaly = _solve_kepler(mx, ecc)
    # Implicit derivative of E - e sin(E) = M.
    danomaly = (dmx + jnp.sin(anomaly) * decc) / (1. - ecc * jnp.cos(anomaly))
    return anomaly, danomaly


def kepler_compute_rv_semiamplitude_jax(mass_primary, mass_secondary, period, inclination, eccentricity):
    """JAX port of ``kepler_exo.kepler_compute_rv_semiamplitude`` (pure arithmetic)."""
    return (2. * jnp.pi * constants.Gsi * constants.Msun / 86400.) ** (1. / 3.) \
           * (jnp.sin(inclination * constants.deg2rad) / jnp.sqrt(1. - eccentricity ** 2.)) * period ** (-1. / 3.) \
           * (mass_secondary * (mass_primary + mass_secondary) ** (-2. / 3.))


def kepler_compute_rv_deltabjd_jax(bjd_tref, rv_semiamplitude, period, mean_long, ecc, omega_deg, Omega_deg=0.0):
    """JAX port of ``kepler_exo.kepler_compute_rv_deltabjd``.

    The two eccentricity branches are expressed with ``jax.lax.cond`` so the
    function traces under ``jax.jit``.
    """
    omega = jnp.asarray(omega_deg) * constants.deg2rad
    Omega = jnp.asarray(Omega_deg) * constants.deg2rad
    MeAn = (2. * jnp.pi * (bjd_tref / period) + (mean_long * constants.deg2rad - omega - Omega)) % (2. * jnp.pi)
    # Normalise MeAn to >=1-D up front. The eccentric branch routes it through
    # kepler_E_jax -- which, like the numpy kepler_E, applies atleast_1d -- while
    # the circular branch returns it directly. jax.lax.cond type-checks *both*
    # branches at trace time and requires identical output shapes, so the raw
    # `()` scalar the circular branch would otherwise return mismatches the
    # eccentric branch's `(1,)`. Doing it here keeps both branches consistent for
    # scalar (unit-test) and array (real sampling) inputs alike, changing no value.
    MeAn = jnp.atleast_1d(MeAn)

    def circular(_):
        return (MeAn, jnp.asarray(0.), omega)

    def eccentric(_):
        def pos(_):
            return (ecc, omega)
        def neg(_):
            return (-ecc, omega + jnp.pi)

        ecc_eq, omega_e = jax.lax.cond(ecc < 0., neg, pos, None)
        # Eccentric Anomaly
        EccAn = kepler_E_jax(MeAn, ecc_eq)
        TrAn = 2. * jnp.arctan(jnp.sqrt((1.0 + ecc_eq) / (1.0 - ecc_eq)) * jnp.tan(EccAn / 2.0))
        return (TrAn, ecc_eq, omega_e)

    TrAn, ecc_eq, omega = jax.lax.cond(jnp.abs(ecc) < 1e-3, circular, eccentric, None)
    rv = rv_semiamplitude * (jnp.cos(TrAn + omega) + ecc_eq * jnp.cos(omega))
    return rv


def kepler_compute_deltaTc_from_meanlong_jax(period, mean_long, ecc=0., omega_deg=90., Omega_deg=0.0):
    """JAX port of ``kepler_exo.kepler_compute_deltaTc_from_meanlong`` (pure arithmetic)."""
    omega = omega_deg * constants.deg2rad
    Omega = Omega_deg * constants.deg2rad
    TrAn = jnp.pi / 2 - omega
    EccAn = 2. * jnp.arctan(jnp.sqrt((1.0 - ecc) / (1.0 + ecc)) * jnp.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * jnp.sin(EccAn)
    MeAn_Tref = mean_long * constants.deg2rad - omega - Omega
    return (MeAn - MeAn_Tref) / (2. * jnp.pi) * period % period


def kepler_compute_meanlong_from_deltaTc_jax(period, delta_Tc, ecc, omega_deg, Omega_deg=0.0):
    """JAX port of ``kepler_exo.kepler_compute_meanlong_from_deltaTc`` (pure arithmetic)."""
    omega = omega_deg * constants.deg2rad
    Omega = Omega_deg * constants.deg2rad
    TrAn = jnp.pi / 2 - omega
    EccAn = 2. * jnp.arctan(jnp.sqrt((1.0 - ecc) / (1.0 + ecc)) * jnp.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * jnp.sin(EccAn)
    return ((omega + Omega + MeAn - delta_Tc / period * 2. * jnp.pi) * constants.rad2deg) % 360.


def convert_rho_to_ars_jax(P, rho):
    """JAX port of ``common.convert_rho_to_ars`` (pure arithmetic)."""
    return jnp.power(constants.Gsi * (constants.d2s * constants.d2s) * (P ** 2)
                     * rho * constants.rho_Sun / (3. * jnp.pi), 1. / 3.)


def convert_b_to_i_jax(b, e, o, a):
    """JAX port of ``common.convert_b_to_i``.

    The Python list-comprehension clamp on ``arccos_argument`` becomes a single
    ``jnp.clip`` (works for both scalar and array inputs).
    """
    o_rad = o * constants.deg2rad
    rho_e = (1. - e ** 2) / (1. + e * jnp.sin(o_rad))
    arccos_argument = b / a / rho_e
    arccos_argument = jnp.clip(arccos_argument, -1., 1.)
    return jnp.arccos(arccos_argument) * 180. / jnp.pi
