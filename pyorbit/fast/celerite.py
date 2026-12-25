"""Pack and evaluate the independent Celerite2 Gaussian processes."""

import numpy as np
from numba import njit

from pyorbit.fast.spleaf_esp import semisep_loglike
from pyorbit.models.celerite2_granulation_oscillation_rotation import Celerite2_Granulation_Oscillation_Rotation
from pyorbit.models.celerite2_granulation_rotation import Celerite2_Granulation_Rotation
from pyorbit.models.celerite2_matern32 import Celerite2_Matern32
from pyorbit.models.celerite2_rotation import Celerite2_Rotation
from pyorbit.models.celerite2_sho import Celerite2_SHO


MODELS = (Celerite2_SHO, Celerite2_Matern32, Celerite2_Rotation,
          Celerite2_Granulation_Rotation, Celerite2_Granulation_Oscillation_Rotation)
SHO_DECAY, SHO_QUALITY, MATERN32, ROTATION = range(4)
_TWO_PI = 2.0 * np.pi
_SHO_EPS = 1e-5
_MATERN_EPS = 0.01
# The sine coefficients can be much larger than the covariance diagonal,
# especially for short Matérn time scales and nearly critically damped SHOs.
_MAX_VARIANCE_RATIO = 1024.0
_MAX_COEFFICIENT_RATIO = 65536.0
_NJIT = dict(cache=True, nogil=True, error_model='numpy')


def components(model, p, constant):
    """Resolve the sampled or fixed parameter slots of a dataset's kernel."""
    kind = type(model)
    unused = -1
    if kind is Celerite2_SHO:
        model.update_parameter_values(p, replace_rotation='sho_scale', replace_decay='sho_decay')
        return [(SHO_DECAY, p['sho_sigma'], p['sho_scale'], p['sho_decay'], unused, unused)]
    if kind is Celerite2_Matern32:
        if 'matern32_rho' in p:
            p['matern32_scale'] = p['matern32_rho']
        model.update_parameter_values(p, replace_rotation='matern32_scale', replace_decay='matern32_scale')
        return [(MATERN32, p['matern32_sigma'], p['matern32_scale'], unused, unused, unused)]

    model.update_parameter_values(p)
    rotation = []
    if kind is not Celerite2_Granulation_Oscillation_Rotation or model.rotation_kernels == 1:
        rotation.append((ROTATION, p['rot_sigma'], p['Prot'], p['rot_Q0'], p['rot_deltaQ'], p['rot_fmix']))
    if kind is Celerite2_Rotation:
        return rotation
    granulation_quality = constant(model.Q_granulation)
    if kind is Celerite2_Granulation_Rotation:
        return [(SHO_QUALITY, p['grn_sigma'], p['grn_period'], granulation_quality, unused, unused)] + rotation
    return rotation + [
        (SHO_QUALITY, p[f'grn_k{i}_sigma'], p[f'grn_k{i}_period'], granulation_quality, unused, unused)
        for i in range(model.granulation_kernels)
    ] + [
        (SHO_QUALITY, p[f'osc_k{i}_sigma'], p[f'osc_k{i}_period'], p[f'osc_k{i}_Q0'], unused, unused)
        for i in range(model.oscillation_kernels)
    ]


@njit(**_NJIT)
def _sho(real, oscillatory, nr, nc, power, frequency, quality):
    """Append the real pair or damped sinusoid used by SHOTerm."""
    decay = 0.5 * frequency / quality
    if quality < 0.5:
        f = np.sqrt(np.maximum(1.0 - 4.0 * quality**2, _SHO_EPS))
        amplitude = 0.5 * power * frequency * quality
        real[nr, 0] = amplitude * (1.0 + 1.0 / f)
        real[nr, 1] = decay * (1.0 - f)
        real[nr + 1, 0] = amplitude * (1.0 - 1.0 / f)
        real[nr + 1, 1] = decay * (1.0 + f)
        return nr + 2, nc
    f = np.sqrt(np.maximum(4.0 * quality**2 - 1.0, _SHO_EPS))
    amplitude = power * frequency * quality
    oscillatory[nc, 0] = amplitude
    oscillatory[nc, 1] = amplitude / f
    oscillatory[nc, 2] = decay
    oscillatory[nc, 3] = decay * f
    return nr, nc + 1


@njit(**_NJIT)
def _coefficients(pv, terms):
    real = np.empty((2 * len(terms), 2))
    oscillatory = np.empty((2 * len(terms), 4))
    nr = nc = 0
    for kind, amp, period, third, fourth, fifth in terms:
        variance = pv[amp] ** 2
        scale = pv[period]
        if kind == MATERN32:
            decay = np.sqrt(3.0) / scale
            power = variance / decay
            oscillatory[nc, 0] = decay * power
            oscillatory[nc, 1] = decay**2 * power / _MATERN_EPS
            oscillatory[nc, 2] = decay
            oscillatory[nc, 3] = _MATERN_EPS
            nc += 1
        elif kind == ROTATION:
            mix = pv[fifth]
            variance /= 1.0 + mix
            quality = 0.5 + pv[third] + pv[fourth]
            frequency = 2.0 * _TWO_PI * quality / (scale * np.sqrt(4.0 * quality**2 - 1.0))
            nr, nc = _sho(real, oscillatory, nr, nc, variance / (frequency * quality), frequency, quality)
            quality = 0.5 + pv[third]
            frequency = 4.0 * _TWO_PI * quality / (scale * np.sqrt(4.0 * quality**2 - 1.0))
            nr, nc = _sho(real, oscillatory, nr, nc, mix * variance / (frequency * quality), frequency, quality)
        else:
            frequency = _TWO_PI / scale
            quality = pv[third]
            if kind == SHO_DECAY:
                quality = 0.5 * frequency * quality
            nr, nc = _sho(real, oscillatory, nr, nc, variance / (frequency * quality), frequency, quality)
    return real[:nr], oscillatory[:nc]


@njit(**_NJIT)
def loglike(t, y, model, e2, jitter, pv, terms):
    """Evaluate the same zero-mean semiseparable GP as Celerite2."""
    real, oscillatory = _coefficients(pv, terms)
    nr = len(real)
    rank = nr + 2 * len(oscillatory)
    n = len(t)
    variance = 0.0
    coefficient = 0.0
    for j in range(nr):
        variance += real[j, 0]
        coefficient = np.maximum(coefficient, abs(real[j, 0]))
    for j in range(len(oscillatory)):
        a, b = oscillatory[j, 0], oscillatory[j, 1]
        variance += a
        coefficient = np.maximum(coefficient, np.maximum(abs(a), abs(b)))

    diagonal = np.empty(n)
    for i in range(n):
        diag = e2[i] + jitter[i] ** 2
        # Different rounding in the two LDL reductions becomes significant
        # when terms in the semiseparable factors overwhelm the noise floor.
        if not (diag > 0.0 and abs(variance) <= _MAX_VARIANCE_RATIO * diag
                and coefficient <= _MAX_COEFFICIENT_RATIO * diag):
            return np.nan
        diagonal[i] = diag + variance

    residual = np.empty(n)
    u = np.empty((n, rank))
    v = np.empty((n, rank))
    phi = np.empty((n - 1, rank))
    for i in range(n):
        residual[i] = y[i] - model[i]
        dt = t[i] - t[i - 1] if i else 0.0
        for j in range(nr):
            u[i, j] = real[j, 0]
            v[i, j] = 1.0
            if i:
                phi[i - 1, j] = np.exp(-real[j, 1] * dt)
        for j in range(len(oscillatory)):
            a, b, decay, frequency = oscillatory[j]
            col = nr + 2 * j
            angle = frequency * t[i]
            cosine, sine = np.cos(angle), np.sin(angle)
            u[i, col] = a * cosine + b * sine
            u[i, col + 1] = a * sine - b * cosine
            v[i, col] = cosine
            v[i, col + 1] = sine
            if i:
                phi[i - 1, col] = np.exp(-decay * dt)
                phi[i - 1, col + 1] = phi[i - 1, col]

    return semisep_loglike(diagonal, u, v, phi, residual)
