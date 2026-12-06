"""
pyorbit.fast.kepler -- compiled (numba) Kepler solver and Keplerian RV curve.

These kernels mirror, operation by operation, the numpy routines of
``pyorbit/subroutines/kepler_exo.py`` (PyORBIT 12):

    kepler_E(M, ecc)                                          -> kepler_E_nb
    kepler_compute_rv_deltabjd(x0, K, P, mean_long, e, omega, Omega)
                                                              -> kepler_rv_deltabjd, kepler_rv_deltabjd_add
    kepler_compute_meanlong_from_deltaTc(P, dTc, e, omega, Omega)
                                                              -> kepler_meanlong_from_deltatc

They remove the numpy per-call overhead (about 40 small array operations per curve) and can
be called from other compiled code (the compiled likelihood, ``pyorbit.fast.compiler``).

What is reproduced (do not "improve" it here: the plan validation compares the compiled
likelihood with the Python one):

* ``kepler_E``: Fulton starting guess ``E0 = M + sign(sin M) * 0.85 * e``, then the 4th-order
  step of ``_kepler_step`` repeated while ``|E - e sin E - M| > tol`` with
  ``tol = max(_KEPLER_TOL, eps * max(1, M))``, at most ``_KEPLER_MAX_ITERATIONS`` times, and
  the final ``E % 2 pi``.  The numpy routine works on the still-unconverged elements of the
  array; every element is independent, so the element-by-element loop here performs exactly
  the same steps.
* Circular branch ``abs(e) < 1e-3``: true anomaly = mean anomaly, e = 0, omega kept.
* ``e < 0``: e = -e and omega += pi, after the mean anomaly was computed.
* numpy float ``%`` semantics, degree -> radian conversion as ``x * constants.deg2rad``,
  ``TrAn = 2 arctan(sqrt((1+e)/(1-e)) tan(E/2))``, ``rv = K (cos(TrAn+omega) + e cos(omega))``.

Floating point: no fastmath, IEEE semantics, same association order as the numpy code.  The
remaining differences are those of the libm (numba calls the system libm, numpy may use its
own SIMD kernels): a few ulp per transcendental call.

All kernels are ``@njit(cache=True, error_model='numpy', nogil=True)``.
"""
import math

import numpy as np
from numba import njit

from pyorbit.subroutines import constants
from pyorbit.subroutines import kepler_exo as _reference

__all__ = ['kepler_E_nb', 'kepler_rv_deltabjd_add', 'kepler_rv_deltabjd', 'kepler_meanlong_from_deltatc']

_PI = np.pi
_TWOPI = 2. * np.pi
_FOURPI = 2. * _TWOPI
_HALFPI = np.pi / 2
_DEG2RAD = float(constants.deg2rad)
_RAD2DEG = float(constants.rad2deg)
_ONE_SIXTH = 1. / 6.
_ONE_24TH = 1. / 24.
_FULTON_K = 0.85
# the tolerance and the iteration limit of the reference (frozen when the kernels are compiled:
# kepler_exo.py is part of the key of the numba cache directory, see pyorbit.fast.__init__)
_KEPLER_TOL = float(_reference._KEPLER_TOL)
_KEPLER_MAX_ITERATIONS = int(_reference._KEPLER_MAX_ITERATIONS)
_EPS = float(np.finfo(np.float64).eps)

_jit = njit(cache=True, error_model='numpy', nogil=True)


@_jit
def _npmod(a, b):
    """numpy.remainder for float64 (numba lowers float ``%`` to the same algorithm:
    fmod, then ``mod += b`` when the signs differ; b == 0 gives NaN)."""
    return a % b


@_jit
def _mod_twopi(x):
    """x % (2. * np.pi) with numpy semantics, bitwise identical to _npmod(x, _TWOPI).

    For 0 < x < 2pi fmod(x, 2pi) == x, and for 2pi <= x < 4pi the quotient is 1 and x - 2pi
    is exact (Sterbenz lemma).  Zeros, negatives, large values, inf and NaN go through the
    generic remainder."""
    if 0.0 < x < _TWOPI:
        return x
    if _TWOPI <= x < _FOURPI:
        return x - _TWOPI
    return x % _TWOPI


@_jit
def _sign_sin_reduced(mx):
    """np.sign(np.sin(mx)) for mx = M % (2*pi), i.e. mx in [0, 2*pi_double] or NaN.

    pi_double < pi < nextafter(pi_double, inf) and 2*pi_double < 2*pi, and a faithful libm
    returns the correct sign of sin, hence sin(mx) > 0 for 0 < mx <= pi_double, < 0 for
    pi_double < mx <= 2*pi_double, == 0 at 0."""
    if mx > 0.0:
        if mx <= _PI:
            return 1.0
        return -1.0
    if mx == 0.0:
        return 0.0
    if mx < 0.0:  # cannot happen for a remainder by 2*pi; generic np.sign(sin) semantics
        s = math.sin(mx)
        return 1.0 if s > 0.0 else (-1.0 if s < 0.0 else 0.0)
    return mx  # NaN propagates like np.sign(nan)


@_jit
def _kepler_step(residual, ecc_sin, ecc_cos):
    """kepler_exo._kepler_step: fourth-order correction, same expressions and association
    (numpy evaluates u ** 2 as a multiplication and u ** 3 with pow())."""
    f1 = 1. - ecc_cos
    u1 = -residual / f1
    u2 = -residual / (f1 + 0.5 * ecc_sin * u1)
    u3 = -residual / (f1 + 0.5 * ecc_sin * u2 + _ONE_SIXTH * ecc_cos * (u2 * u2))
    return -residual / (
        f1 + 0.5 * ecc_sin * u3 + _ONE_SIXTH * ecc_cos * (u3 * u3)
        - _ONE_24TH * ecc_sin * math.pow(u3, 3.0)
    )


@_jit
def _ecc_anomaly(M, ecc):
    """kepler_exo.kepler_E for one element."""
    mx = _mod_twopi(M)
    e0 = mx + _sign_sin_reduced(mx) * _FULTON_K * ecc
    tol = _EPS * (mx if mx > 1. else 1.)
    if not (tol > _KEPLER_TOL):
        tol = _KEPLER_TOL
    ecc_sin = ecc * math.sin(e0)
    residual = e0 - ecc_sin - mx
    it = 0
    while abs(residual) > tol and it < _KEPLER_MAX_ITERATIONS:
        e0 = e0 + _kepler_step(residual, ecc_sin, ecc * math.cos(e0))
        ecc_sin = ecc * math.sin(e0)
        residual = e0 - ecc_sin - mx
        it += 1
    return _mod_twopi(e0)


@_jit
def kepler_E_nb(M_array, ecc):
    """Mirror of kepler_exo.kepler_E for a 1-D float64 array and a scalar eccentricity."""
    n = M_array.shape[0]
    out = np.empty(n, dtype=np.float64)
    for i in range(n):
        out[i] = _ecc_anomaly(M_array[i], ecc)
    return out


@_jit
def _store(out, i, value, accumulate):
    if accumulate:
        out[i] += value
    else:
        out[i] = value


@_jit
def _rv_deltabjd_core(x0, K, period, mean_long, ecc, omega_deg, Omega_deg, out, accumulate):
    omega = omega_deg * _DEG2RAD
    Omega = Omega_deg * _DEG2RAD
    # (mean_long*deg2rad - omega - Omega): the scalar part, computed once as numpy does,
    # and before omega is shifted by pi for a negative eccentricity
    offset = mean_long * _DEG2RAD - omega - Omega
    n = x0.shape[0]
    if abs(ecc) < 1e-3:
        e_cos_omega = 0.0 * math.cos(omega)
        for i in range(n):
            MeAn = _npmod(_TWOPI * (x0[i] / period) + offset, _TWOPI)
            _store(out, i, K * (math.cos(MeAn + omega) + e_cos_omega), accumulate)
        return
    e = ecc
    if ecc < 0.:
        e = -1 * e
        omega += _PI
    sq = math.sqrt((1.0 + e) / (1.0 - e))
    e_cos_omega = e * math.cos(omega)
    for i in range(n):
        MeAn = _npmod(_TWOPI * (x0[i] / period) + offset, _TWOPI)
        EccAn = _ecc_anomaly(MeAn, e)
        TrAn = 2. * math.atan(sq * math.tan(EccAn / 2.0))
        _store(out, i, K * (math.cos(TrAn + omega) + e_cos_omega), accumulate)


@_jit
def kepler_rv_deltabjd_add(x0, K, period, mean_long, ecc, omega_deg, Omega_deg, out):
    """out[i] += kepler_compute_rv_deltabjd(x0, K, period, mean_long, ecc, omega_deg, Omega_deg)[i]"""
    _rv_deltabjd_core(x0, K, period, mean_long, ecc, omega_deg, Omega_deg, out, True)


@_jit
def kepler_rv_deltabjd(x0, K, period, mean_long, ecc, omega_deg, Omega_deg):
    """Mirror of kepler_exo.kepler_compute_rv_deltabjd for a 1-D float64 x0 and scalar parameters."""
    out = np.empty(x0.shape[0], dtype=np.float64)
    _rv_deltabjd_core(x0, K, period, mean_long, ecc, omega_deg, Omega_deg, out, False)
    return out


@_jit
def kepler_meanlong_from_deltatc(period, delta_Tc, ecc, omega_deg, Omega_deg):
    """Scalar mirror of kepler_exo.kepler_compute_meanlong_from_deltaTc (mean longitude, deg)."""
    omega = omega_deg * _DEG2RAD
    Omega = Omega_deg * _DEG2RAD
    TrAn = _HALFPI - omega
    EccAn = 2. * math.atan(math.sqrt((1.0 - ecc) / (1.0 + ecc)) * math.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * math.sin(EccAn)
    return _npmod((omega + Omega + MeAn - delta_Tc / period * 2 * _PI) * _RAD2DEG, 360.)
