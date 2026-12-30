"""
PyORBIT-fast plan compiler (PyORBIT 12).

`build_plan(mc)` walks a fully set-up PyORBIT ModelContainer (after model_setup(),
boundaries_setup(), initialize_logchi2()) and translates everything that the generic
`ModelContainer._log_priors_likelihood_python` does for one theta into flat arrays:

  * parameter transformations   theta -> physical "slots"  (get_var_val, get_var_exp_base2, ...)
  * priors                      (kind, slot, parameters) in the exact accumulation order
  * check_bounds                hard bounds + planet constraints (e range, period overlap, ordering)
  * datasets                    offsets / jitters (masks), additive Keplerian RV models,
                                quadratic PyTransit RoadRunner transits, deterministic systematics,
                                Gaussian log-likelihood (model_logchi2)
  * independent Celerite2 and S+LEAF ESP / SHO Gaussian processes
  * S+LEAF multidimensional ESP GP (spleaf_multidimensional_esp), with the conditions on its
                                hyper-parameters that PyORBIT 12 enforces in lnlk_compute
  * tinygp multidimensional quasi-periodic GP (tinygp_multidimensional_quasiperiodic), on
                                request (build_plan(..., batched_gp=True)): the kernel
                                writes the input of the GP term of every row and one JAX
                                call evaluates the GP terms of the batch (tinygp_batch.py)

The arrays are packed into one int64 array (I) and one float64 array (F), and a single
numba-compiled kernel evaluates (log_priors, log_likelihood).  Anything that is not
explicitly supported raises `Unsupported`, and PyORBIT keeps using the original Python
implementation: GPU runs, dynamical models, other transits, models with several planets or a
parent model, external datasets, correlated residuals, other GP models, RV models
parametrised with the planet mass, ...  After building, the plan is validated against the
original implementation on random parameter vectors; any mismatch disables it.
"""
import numpy as np
from numba import njit, prange

from pyorbit.subroutines import common as C
from pyorbit.subroutines import constants

__all__ = ['build_plan', 'FastPlan', 'Unsupported']


class Unsupported(Exception):
    pass


# --------------------------------------------------------------------------------------
# Kepler + GP kernels (sibling modules)
# --------------------------------------------------------------------------------------
from pyorbit.fast.kepler import kepler_rv_deltabjd_add as _kep_add
from pyorbit.fast.kepler import kepler_meanlong_from_deltatc as _kep_tc2ml
from pyorbit.fast.spleaf_esp import (esp_multiseries_loglike as _esp_loglike,
                                   esp_single_loglike as _esp_single_loglike, sho_loglike as _sho_loglike)
from pyorbit.models.spleaf_esp_activity import SPLEAF_ESP
from pyorbit.models.spleaf_sho import SPLEAF_SHO
from pyorbit.fast.systematics import Systematics, apply_systematics, _FIELDS as _SYSTEMATICS_FIELDS
from pyorbit.fast.celerite import (MODELS as _CELERITE_MODELS, components as _celerite_components,
                                  loglike as _celerite_loglike, SHO_DECAY)
_HAVE_SPLEAF = True
_SPLEAF_SINGLE_MODELS = (SPLEAF_ESP, SPLEAF_SHO)
_INDEPENDENT_GP_MODELS = _CELERITE_MODELS + _SPLEAF_SINGLE_MODELS


# --------------------------------------------------------------------------------------
# op codes
# --------------------------------------------------------------------------------------
OP_VAL, OP_FIX, OP_EXP2, OP_EXP, OP_EXP10, OP_SRE, OP_E2, OP_OMEGA, \
    OP_ASIN, OP_ACOS, OP_SIN, OP_COS, OP_LD_C1, OP_LD_C2, OP_STELLAR_DENSITY = range(15)

_TRANSFORM_OPS = {
    C.get_var_val: OP_VAL,
    C.get_fix_val: OP_FIX,
    C.get_var_exp_base2: OP_EXP2,
    C.get_var_exp: OP_EXP2,          # get_var_exp is exp2 as well (legacy 'Logarithmic')
    C.get_var_exp_natural: OP_EXP,
    C.get_var_exp_base10: OP_EXP10,
    C.get_2var_sre: OP_SRE,
    C.get_2var_e: OP_E2,
    C.get_2var_o: OP_OMEGA,
    C.get_var_arcsine: OP_ASIN,
    C.get_var_arccosine: OP_ACOS,
    C.get_var_sin: OP_SIN,
    C.get_var_sine: OP_SIN,
    C.get_var_cosine: OP_COS,
    C.get_2var_c1: OP_LD_C1,
    C.get_2var_c2: OP_LD_C2,
    C.get_2var_rho: OP_STELLAR_DENSITY,
}

_LOG_SAMPLING_SCALES = np.zeros(OP_STELLAR_DENSITY + 1)
for _transform, _scale in C.LOG_SAMPLING_SCALES.items():
    _LOG_SAMPLING_SCALES[_TRANSFORM_OPS[_transform]] = _scale

PR_NONE, PR_CONST, PR_GAUSS, PR_HALFGAUSS, PR_NEGHALFGAUSS, PR_JEFFREYS, PR_MODJEFFREYS, \
    PR_RAYLEIGH, PR_WHITENOISE, PR_BETA, PR_PERIODIC_GAUSS, PR_JOINT_GAUSS, PR_JACOBIAN = range(13)

LIK_NONE, LIK_CHI2, LIK_GP, LIK_CELERITE, LIK_SPLEAF_ESP, LIK_SPLEAF_SHO = range(6)
SYS_JITTER, SYS_OFFSET = 0, 1
STEP_KEPLERIAN, STEP_SYSTEMATICS, STEP_TRANSIT = range(3)

# packed-field indices: (name, dtype)
_FIELDS = [
    ('slot_op', 'i'), ('slot_i0', 'i'), ('slot_i1', 'i'), ('slot_fix', 'f'),
    ('pr_slot', 'i'), ('pr_kind', 'i'), ('pr_group', 'i'), ('pr_par', 'f'),          # pr_par: 6 per prior (p0,p1,b0,b1,c0,c1)
    ('pl_P', 'i'), ('pl_e', 'i'), ('pl_elim', 'f'), ('pl_order', 'i'), ('pl_b', 'i'), ('pl_R', 'i'),
    ('misc', 'i'),                                                                     # [n_ordered, gp_active, nharm, n_series, n_gpjit, gp_external (1: GP term evaluated outside the kernel), cond01, cond02, cond03, cond04]
    ('misc_f', 'f'),                                                                   # [decay_rotation_factor]
    ('ds_start', 'i'), ('ds_n', 'i'), ('ds_lik', 'i'),
    ('x0', 'f'), ('y', 'f'), ('e2', 'f'),
    ('sys_ds', 'i'), ('sys_kind', 'i'), ('sys_slot', 'i'), ('sys_ptr', 'i'), ('sys_idx', 'i'),
    ('kep_ds', 'i'), ('kep_slots', 'i'), ('kep_tc', 'i'), ('kep_tref', 'f'),          # kep_slots: 6 per entry (P,K,e,omega,mean_long|Tc,Omega)
    ('gp_t', 'f'), ('gp_sid', 'i'), ('gp_err2', 'f'), ('gp_jterm', 'i'),
    ('gp_pos', 'i'),                                                                   # merged position of each global data point (-1 if not in GP)
    ('gp_alpha_slot', 'i'), ('gp_beta_slot', 'i'), ('gp_jit_src', 'i'),
    ('gp_hyp_slot', 'i'),                                                              # Prot, Pdec, Oamp slots
    ('model_steps', 'i'),                                                              # kind, start/index, end/destination
    ('normalized_datasets', 'i'),
    ('ephemeris_slots', 'i'), ('ephemeris_ptr', 'i'), ('ephemeris_sources', 'i'),
    ('ephemeris_weights', 'f'), ('ephemeris_bounds', 'f'),
    ('celerite_ranges', 'i'), ('celerite_terms', 'i'), ('independent_gp_checks', 'i'),
    ('spleaf_single_terms', 'i'), ('spleaf_single_order', 'i'), ('spleaf_single_jitter', 'i'),
    ('joint_prior_specs', 'i'), ('joint_prior_slots', 'i'), ('joint_prior_values', 'f'),
] + _SYSTEMATICS_FIELDS
_FIDX = {name: k for k, (name, _) in enumerate(_FIELDS)}
NFIELDS = len(_FIELDS)
_MODEL_STEPS = _FIDX['model_steps']
_NORMALIZED_DATASETS = _FIDX['normalized_datasets']
_EPHEMERIS_SLOTS = _FIDX['ephemeris_slots']
_EPHEMERIS_PTR = _FIDX['ephemeris_ptr']
_EPHEMERIS_SOURCES = _FIDX['ephemeris_sources']
_EPHEMERIS_WEIGHTS = _FIDX['ephemeris_weights']
_EPHEMERIS_BOUNDS = _FIDX['ephemeris_bounds']
_CELERITE_RANGES = _FIDX['celerite_ranges']
_CELERITE_TERMS = _FIDX['celerite_terms']
_INDEPENDENT_GP_CHECKS = _FIDX['independent_gp_checks']
_SPLEAF_SINGLE_TERMS = _FIDX['spleaf_single_terms']
_SPLEAF_SINGLE_ORDER = _FIDX['spleaf_single_order']
_SPLEAF_SINGLE_JITTER = _FIDX['spleaf_single_jitter']
_JOINT_PRIOR_SPECS = _FIDX['joint_prior_specs']
_JOINT_PRIOR_SLOTS = _FIDX['joint_prior_slots']
_JOINT_PRIOR_VALUES = _FIDX['joint_prior_values']
_TREND_MODELS = _FIDX['trend_models']
_TREND_POINTS = _FIDX['trend_points']
_TREND_TERMS = _FIDX['trend_terms']
_TREND_COEFFICIENTS = _FIDX['trend_coefficients']
_TREND_COORDINATES = _FIDX['trend_coordinates']
_TREND_SCALES = _FIDX['trend_scales']
# the kernel addresses fields by position; guard against accidental reordering
assert [_FIDX[n] for n in ('slot_op', 'pr_slot', 'pl_P', 'misc', 'misc_f', 'ds_start', 'x0', 'sys_ds', 'kep_ds',
                           'gp_t', 'gp_pos', 'gp_alpha_slot', 'gp_hyp_slot')] == [0, 4, 8, 14, 15, 16, 19, 22, 27, 31, 35, 36, 39]

_RAD2DEG = float(constants.rad2deg)
_DEG2RAD = float(constants.deg2rad)
_LOG_RAD2DEG = float(np.log(_RAD2DEG))


@njit(cache=True, nogil=True, inline='always')
def _iv(I, k):
    s = I[2 * k]
    return I[s:s + I[2 * k + 1]]


@njit(cache=True, nogil=True, inline='always')
def _fv(I, F, k):
    s = I[2 * k]
    return F[s:s + I[2 * k + 1]]


# --------------------------------------------------------------------------------------
# numerics
# --------------------------------------------------------------------------------------
# numpy-identical pairwise summation (non-recursive: numba cannot load cached functions
# that call recursive ones -- that segfaults).  Shared with the GP kernel.
from pyorbit.fast.spleaf_esp import _np_sum as _np_sum_n


@njit(cache=True, error_model='numpy', nogil=True)
def _compute_slots(theta, slot_op, slot_i0, slot_i1, slot_fix, out):
    for k in range(slot_op.size):
        op = slot_op[k]
        if op == 0:
            out[k] = theta[slot_i0[k]]
        elif op == 1:
            out[k] = slot_fix[k]
        elif op == 2:
            out[k] = np.exp2(theta[slot_i0[k]])
        elif op == 3:
            out[k] = np.exp(theta[slot_i0[k]])
        elif op == 4:
            out[k] = 10. ** theta[slot_i0[k]]
        elif op == 5:
            a = theta[slot_i0[k]]
            b = theta[slot_i1[k]]
            out[k] = a * a + b * b
        elif op == 6:
            a = theta[slot_i0[k]]
            b = theta[slot_i1[k]]
            out[k] = np.sqrt(a * a + b * b)
        elif op == 7:
            out[k] = np.arctan2(theta[slot_i1[k]], theta[slot_i0[k]]) * _RAD2DEG
        elif op == 8:
            out[k] = np.arcsin(theta[slot_i0[k]]) * _RAD2DEG
        elif op == 9:
            out[k] = np.arccos(theta[slot_i0[k]]) * _RAD2DEG
        elif op == 10:
            out[k] = np.sin(theta[slot_i0[k]] * _DEG2RAD)
        elif op == OP_COS:
            out[k] = np.cos(theta[slot_i0[k]] * _DEG2RAD)
        elif op == OP_LD_C1:
            q1 = theta[slot_i0[k]]
            q2 = theta[slot_i1[k]]
            out[k] = 2.0 * np.sqrt(q1) * q2
        elif op == OP_LD_C2:
            q1 = theta[slot_i0[k]]
            q2 = theta[slot_i1[k]]
            out[k] = np.sqrt(q1) * (1.0 - 2.0 * q2)
        elif op == OP_STELLAR_DENSITY:
            out[k] = theta[slot_i0[k]] / theta[slot_i1[k]]**3
        else:
            raise ValueError('unknown parameter transformation opcode')


@njit(cache=True, error_model='numpy', nogil=True)
def _prior_value(kind, val, p):
    # p = (p0, p1, b0, b1, c0, c1); c0/c1 are constants precomputed in Python
    if kind == PR_NONE or kind == PR_JACOBIAN:
        return 0.0
    elif kind == 1:
        return p[4]
    elif kind == PR_GAUSS or kind == PR_PERIODIC_GAUSS:
        if kind == PR_PERIODIC_GAUSS:
            val = p[0] + (val - p[0] + 180.) % 360. - 180.
        return -(val - p[0]) ** 2 / (2 * p[1] ** 2) - p[4] - p[5]
    elif kind == 3:
        if val >= p[0]:
            y = (val - p[0]) / p[1]
            return np.log(2 * (np.exp(-y ** 2 / 2.0) / p[4] / p[1]))
        return -np.inf
    elif kind == 4:
        if val <= p[0]:
            y = (val - p[0]) / p[1]
            return np.log(2 * (np.exp(-y ** 2 / 2.0) / p[4] / p[1]))
        return -np.inf
    elif kind == 5:
        return np.log(1. / (val * p[4]))
    elif kind == 6 or kind == 8:
        return np.log(1. / (p[0] * (1. + val / p[0])) * 1. / p[4])
    elif kind == 7:
        return np.log((val / p[0] ** 2 * np.exp(-0.5 * (val / p[0]) ** 2)) / p[4])
    else:
        # Beta distribution on (val-b0)/(b1-b0) with shape (p0, p1); p[4] = log B(p0, p1)
        x = (val - p[2]) / (p[3] - p[2])
        if x < 0.0 or x > 1.0:
            return -np.inf
        # xlogy semantics: a shape parameter equal to 1 contributes 0 even at x = 0 or 1
        t1 = 0.0 if p[0] == 1.0 else (p[0] - 1.0) * np.log(x)
        t2 = 0.0 if p[1] == 1.0 else (p[1] - 1.0) * np.log1p(-x)
        return t1 + t2 - p[4]


# --------------------------------------------------------------------------------------
# the kernel
# --------------------------------------------------------------------------------------
@njit(cache=True, error_model='numpy', nogil=True)
def _joint_prior_value(pv, slots, values):
    n = len(slots)
    delta = pv[slots] - values[1:1 + n]
    norm_squared = 0.0
    for i in range(n):
        whitened = 0.0
        for j in range(n):
            whitened += values[1 + n + i * n + j] * delta[j]
        norm_squared += whitened**2
    return values[0] - 0.5 * norm_squared


@njit(cache=True, error_model='numpy', nogil=True)
def _priors_sum(pv, I, F):
    slot_op = _iv(I, 0)
    pr_slot = _iv(I, 4)
    pr_kind = _iv(I, 5)
    pr_group = _iv(I, 6)
    pr_par = _fv(I, F, 7)
    joint_specs = _iv(I, _JOINT_PRIOR_SPECS).reshape(-1, 3)
    joint_slots = _iv(I, _JOINT_PRIOR_SLOTS)
    joint_values = _fv(I, F, _JOINT_PRIOR_VALUES)
    log_priors = 0.0
    gsum = 0.0
    cur = -1
    for k in range(pr_slot.size):
        g = pr_group[k]
        if g != cur:
            if cur >= 0:
                log_priors += gsum
            gsum = 0.0
            cur = g
        slot = pr_slot[k]
        kind = pr_kind[k]
        if kind == PR_JOINT_GAUSS:
            start, offset, n = joint_specs[slot]
            gsum += _joint_prior_value(pv, joint_slots[start:start + n], joint_values[offset:])
        elif slot >= 0:
            value = pv[slot]
            log_prior = _prior_value(kind, value, pr_par[6 * k:6 * k + 6])
            if kind != PR_CONST and kind != PR_NONE:
                op = slot_op[slot]
                scale = _LOG_SAMPLING_SCALES[op]
                if scale > 0.:
                    log_prior += np.log(value) + np.log(scale)
                elif op == OP_ASIN:
                    log_prior += _LOG_RAD2DEG - np.log(np.abs(np.cos(value * _DEG2RAD)))
                elif op == OP_ACOS:
                    log_prior += _LOG_RAD2DEG - np.log(np.abs(np.sin(value * _DEG2RAD)))
            gsum += log_prior
    if cur >= 0:
        log_priors += gsum
    return log_priors


@njit(cache=True, error_model='numpy', nogil=True)
def _parameter_values(theta, I, F, pv):
    _compute_slots(theta, _iv(I, 0), _iv(I, 1), _iv(I, 2), _fv(I, F, 3), pv)
    outputs = _iv(I, _EPHEMERIS_SLOTS)
    ptr = _iv(I, _EPHEMERIS_PTR)
    sources = _iv(I, _EPHEMERIS_SOURCES)
    weights = _fv(I, F, _EPHEMERIS_WEIGHTS)
    for k in range(outputs.size // 2):
        origin = pv[sources[ptr[k]]]
        period = 0.0
        epoch_offset = 0.0
        # The reference fits the centered event times to retain BJD precision.
        for j in range(ptr[k], ptr[k + 1]):
            offset = pv[sources[j]] - origin
            period += weights[2 * j] * offset
            epoch_offset += weights[2 * j + 1] * offset
        pv[outputs[2 * k]] = period
        pv[outputs[2 * k + 1]] = origin + epoch_offset


@njit(cache=True, error_model='numpy', nogil=True)
def _logprior_kernel(theta, I, F):
    """ModelContainer.log_priors(theta) (no bounds check, as in the reference)."""
    pv = np.empty(_iv(I, 0).size)
    _parameter_values(theta, I, F, pv)
    lp = _priors_sum(pv, I, F)
    if np.isnan(lp):
        return -np.inf
    return lp


@njit(cache=True, error_model='numpy', parallel=True)
def _logprior_batch_kernel(thetas, I, F, out):
    for i in prange(thetas.shape[0]):
        out[i] = _logprior_kernel(thetas[i], I, F)


@njit(cache=True, nogil=True)
def _inside_bounds(theta, bounds):
    for i in range(theta.size):
        if not (bounds[i, 0] < theta[i] < bounds[i, 1]):
            return False
    return True


@njit(cache=True, error_model='numpy', nogil=True)
def _planet_constraints(pv, I, F):
    ephemerides = _iv(I, _EPHEMERIS_SLOTS)
    limits = _fv(I, F, _EPHEMERIS_BOUNDS)
    for j in range(0, ephemerides.size, 2):
        period, epoch = pv[ephemerides[j]], pv[ephemerides[j + 1]]
        if period <= 0.0 or not (np.isfinite(period) and np.isfinite(epoch)):
            return False
        if not (limits[2 * j] < period < limits[2 * j + 1]
                and limits[2 * j + 2] < epoch < limits[2 * j + 3]):
            return False

    n_ordered = _iv(I, 14)[0]

    # ---- planet constraints (ModelContainer.check_bounds) ----
    pl_P = _iv(I, 8)
    pl_e = _iv(I, 9)
    pl_elim = _fv(I, F, 10)
    pl_order = _iv(I, 11)
    pl_b = _iv(I, 12)
    pl_R = _iv(I, 13)
    npl = pl_P.size
    ordered = np.zeros(n_ordered)
    for j in range(npl):
        P = pv[pl_P[j]]
        if pl_order[j] >= 0:
            ordered[pl_order[j]] = P
        if pl_e[j] >= 0:
            e = pv[pl_e[j]]
            if not (pl_elim[2 * j] <= e < pl_elim[2 * j + 1]):
                return False
        if pl_b[j] >= 0:
            if not (abs(pv[pl_b[j]]) <= 1 + pv[pl_R[j]]):
                return False
    for j in range(npl - 1):
        Pj = pv[pl_P[j]]
        m = np.inf
        for k in range(j + 1, npl):
            d = abs(pv[pl_P[k]] - Pj)
            if d < m:
                m = d
        if m / Pj < 0.025:
            return False
    for j in range(n_ordered - 1):
        m = np.inf
        for k in range(j + 1, n_ordered):
            d = ordered[k] - ordered[j]
            if d < m:
                m = d
        if m < 0.0:
            return False

    return True


@njit(cache=True, error_model='numpy', nogil=True)
def _transit_parameters(thetas, bounds, I, F):
    values = np.empty((len(thetas), _iv(I, 0).size))
    accepted = np.zeros(len(thetas), dtype=np.bool_)
    for i in range(len(thetas)):
        if _inside_bounds(thetas[i], bounds):
            _parameter_values(thetas[i], I, F, values[i])
            accepted[i] = _planet_constraints(values[i], I, F)
    return values, accepted


@njit(cache=True, nogil=True, inline='always')
def _gp_conditions_pass(scale, decay, oamp, flags, decay_factor):
    return ((not flags[0] or decay**2 > (3. / 2. / np.pi) * oamp**2 * scale**2)
            and (not flags[1] or decay > 2. * scale)
            and (not flags[2] or decay > 0.5 * scale)
            and (not flags[3] or decay > decay_factor * scale))


@njit(cache=True, error_model='numpy', nogil=True)
def _logprob_kernel(theta, bounds, I, F, gp_out, transit_flux):
    # gp_out is used only when tinygp evaluates its term outside this kernel.
    ninf = -np.inf
    if not _inside_bounds(theta, bounds):
        return ninf, ninf

    pv = np.empty(_iv(I, 0).size)
    _parameter_values(theta, I, F, pv)
    if not _planet_constraints(pv, I, F):
        return ninf, ninf
    misc = _iv(I, 14)

    # ---- priors, accumulated group by group exactly as the reference does ----
    log_priors = _priors_sum(pv, I, F)

    # ---- datasets ----
    ds_start = _iv(I, 16)
    ds_n = _iv(I, 17)
    ds_lik = _iv(I, 18)
    x0 = _fv(I, F, 19)
    yv = _fv(I, F, 20)
    e2 = _fv(I, F, 21)
    ntot = x0.size
    model = np.zeros(ntot)
    jitter = np.zeros(ntot)

    sys_ds = _iv(I, 22)
    sys_kind = _iv(I, 23)
    sys_slot = _iv(I, 24)
    sys_ptr = _iv(I, 25)
    sys_idx = _iv(I, 26)
    for k in range(sys_ds.size):
        v = pv[sys_slot[k]]
        if sys_kind[k] == 0:
            for q in range(sys_ptr[k], sys_ptr[k + 1]):
                jitter[sys_idx[q]] += v
        else:
            for q in range(sys_ptr[k], sys_ptr[k + 1]):
                model[sys_idx[q]] += v

    kep_ds = _iv(I, 27)
    kep_slots = _iv(I, 28)
    kep_tc = _iv(I, 29)
    kep_tref = _fv(I, F, 30)
    normalized_datasets = _iv(I, _NORMALIZED_DATASETS)
    n_flux = ntot if normalized_datasets.size else 0
    unitary = np.zeros(n_flux)
    normalization = np.ones(n_flux)

    # Apply each configured contribution in dataset model order, including
    # additive RVs, unitary transit/detrending terms and multiplicative factors.
    steps = _iv(I, _MODEL_STEPS).reshape(-1, 3)
    trend_models = _iv(I, _TREND_MODELS).reshape(-1, 8)
    trend_points = _iv(I, _TREND_POINTS)
    trend_terms = _iv(I, _TREND_TERMS).reshape(-1, 6)
    trend_coefficients = _iv(I, _TREND_COEFFICIENTS)
    trend_coordinates = _fv(I, F, _TREND_COORDINATES)
    trend_scales = _fv(I, F, _TREND_SCALES)
    for kind, k, end in steps:
        if kind == STEP_SYSTEMATICS:
            apply_systematics(pv, model, unitary, normalization, jitter, k, end,
                              trend_models, trend_points, trend_terms, trend_coefficients,
                              trend_coordinates, trend_scales)
            continue
        if kind == STEP_TRANSIT:
            s0 = ds_start[k]
            n = ds_n[k]
            unitary[s0:s0 + n] += transit_flux[end:end + n]
            continue
        d = kep_ds[k]
        s0 = ds_start[d]
        n = ds_n[d]
        P = pv[kep_slots[6 * k + 0]]
        K = pv[kep_slots[6 * k + 1]]
        ecc = pv[kep_slots[6 * k + 2]]
        om = pv[kep_slots[6 * k + 3]]
        Om = pv[kep_slots[6 * k + 5]]
        if kep_tc[k] == 1:
            ml = _kep_tc2ml(P, pv[kep_slots[6 * k + 4]] - kep_tref[k], ecc, om, Om)
        else:
            ml = pv[kep_slots[6 * k + 4]]
        _kep_add(x0[s0:s0 + n], K, P, ml, ecc, om, Om, model[s0:s0 + n])

    for d in normalized_datasets:
        s0 = ds_start[d]
        for j in range(s0, s0 + ds_n[d]):
            model[j] += (1.0 + unitary[j]) * normalization[j]

    log_likelihood = 0.0
    gp_active = misc[1]
    gp_pos = _iv(I, 35)
    gp_res = np.empty(0)
    if gp_active:
        gp_res = np.zeros(_fv(I, F, 31).size)

    celerite_ranges = _iv(I, _CELERITE_RANGES).reshape(-1, 2)
    celerite_terms = _iv(I, _CELERITE_TERMS).reshape(-1, 6)
    independent_gp_checks = _iv(I, _INDEPENDENT_GP_CHECKS).reshape(-1, 6)
    spleaf_single = _iv(I, _SPLEAF_SINGLE_TERMS).reshape(-1, 5)
    spleaf_order = _iv(I, _SPLEAF_SINGLE_ORDER)
    spleaf_jitter = _iv(I, _SPLEAF_SINGLE_JITTER)
    log2pi = np.log(2 * np.pi)
    for d in range(ds_start.size):
        lk = ds_lik[d]
        if lk == 0:
            continue
        s0 = ds_start[d]
        n = ds_n[d]
        if lk == LIK_CELERITE:
            start, end = celerite_ranges[d]
            terms = celerite_terms[start:end]
            if terms[0, 0] == SHO_DECAY:
                flags = independent_gp_checks[d]
                scale, decay = pv[terms[0, 2]], pv[terms[0, 3]]
                if not _gp_conditions_pass(scale, decay, pv[flags[4]], flags, pv[flags[5]]):
                    log_likelihood += ninf
                    continue
            obs = slice(s0, s0 + n)
            gp_ll = _celerite_loglike(x0[obs], yv[obs], model[obs], e2[obs], jitter[obs], pv, terms)
            if not np.isfinite(gp_ll):
                # Signal to FastPlan that this proposal needs the reference factorization.
                return log_priors, np.nan
            log_likelihood += gp_ll
        elif lk == LIK_SPLEAF_ESP or lk == LIK_SPLEAF_SHO:
            start, amp_slot, period_slot, decay_slot, harmonics = spleaf_single[d]
            flags = independent_gp_checks[d]
            scale, decay = pv[period_slot], pv[decay_slot]
            if not _gp_conditions_pass(scale, decay, pv[flags[4]], flags, pv[flags[5]]):
                log_likelihood += ninf
                continue
            order = spleaf_order[start:start + n]
            residuals = np.empty(n)
            jitter2 = np.zeros(n)
            for i in range(n):
                j = order[i]
                residuals[i] = yv[j] - model[j]
                source = spleaf_jitter[start + i]
                if source >= 0:
                    jitter2[i] = jitter[source] ** 2

            if lk == LIK_SPLEAF_ESP:
                gp_ll = _esp_single_loglike(
                    x0[order], e2[order], jitter2, scale, decay, pv[flags[4]], pv[amp_slot], residuals, harmonics)
            else:
                gp_ll = _sho_loglike(x0[order], e2[order], jitter2, scale, decay, pv[amp_slot], residuals)
            if not np.isfinite(gp_ll):
                return log_priors, np.nan
            log_likelihood += gp_ll
        elif lk == LIK_CHI2:
            buf = np.empty(n)
            for i in range(n):
                env = 1.0 / (e2[s0 + i] + jitter[s0 + i] ** 2.0)
                r = yv[s0 + i] - model[s0 + i]
                buf[i] = r ** 2 * env - np.log(env)
            log_likelihood += -0.5 * (n * log2pi + _np_sum_n(buf, n))
        else:
            for i in range(n):
                gp_res[gp_pos[s0 + i]] = yv[s0 + i] - model[s0 + i]

    if gp_active and misc[5] == 1:
        # GP term evaluated outside this kernel (tinygp, all the rows of a batch in one JAX
        # call, see pyorbit.fast.tinygp_batch): only its input is written here, as
        # gp_out = [Prot, Pdec, gamma, con_amp of each data set, rot_amp of each data set,
        #           residuals, variances (error^2 + jitter^2)], the last two in the order of
        # the points of the GP model. A row whose log-likelihood is -inf on return (point
        # rejected above, or conditions on the hyper-parameters not met) has no GP term.
        nser = misc[3]
        a_slot = _iv(I, 36)
        b_slot = _iv(I, 37)
        hyp = _iv(I, 39)
        Prot = pv[hyp[0]]
        Pdec = pv[hyp[1]]
        Oamp = pv[hyp[2]]
        if _gp_conditions_pass(Prot, Pdec, Oamp, misc[6:], _fv(I, F, 15)[0]):
            n_gp = gp_res.size
            gp_out[0] = Prot
            gp_out[1] = Pdec
            gp_out[2] = 1. / (2. * Oamp ** 2)
            for s in range(nser):
                gp_out[3 + s] = pv[a_slot[s]]
                gp_out[3 + nser + s] = pv[b_slot[s]]
            o_res = 3 + 2 * nser
            o_var = o_res + n_gp
            for j in range(n_gp):
                gp_out[o_res + j] = gp_res[j]
            for d in range(ds_start.size):
                if ds_lik[d] == 2:
                    s0 = ds_start[d]
                    for i in range(ds_n[d]):
                        gp_out[o_var + gp_pos[s0 + i]] = e2[s0 + i] + jitter[s0 + i] ** 2.0
        else:
            log_likelihood += ninf
    elif gp_active:
        nser = misc[3]
        a_slot = _iv(I, 36)
        b_slot = _iv(I, 37)
        jsrc = _iv(I, 38)
        hyp = _iv(I, 39)
        alpha = np.empty(nser)
        beta = np.empty(nser)
        for s in range(nser):
            alpha[s] = pv[a_slot[s]]
            beta[s] = pv[b_slot[s]]
        jsig = np.empty(jsrc.size)
        for j in range(jsrc.size):
            jsig[j] = jitter[jsrc[j]]
        Prot = pv[hyp[0]]
        Pdec = pv[hyp[1]]
        Oamp = pv[hyp[2]]
        # conditions on the hyper-parameters (check_hyperparameter_values): PyORBIT 12
        # returns -inf from lnlk_compute when one of the requested conditions fails
        if _gp_conditions_pass(Prot, Pdec, Oamp, misc[6:], _fv(I, F, 15)[0]):
            log_likelihood += _esp_loglike(_fv(I, F, 31), _iv(I, 32), _fv(I, F, 33), _iv(I, 34),
                                           Prot, Pdec, Oamp, alpha, beta, jsig, gp_res, misc[2])
        else:
            log_likelihood += ninf

    if np.isnan(log_priors) or np.isnan(log_likelihood):
        return ninf, ninf
    return log_priors, log_likelihood


@njit(cache=True, error_model='numpy', parallel=True)
def _logprob_batch_kernel(thetas, bounds, I, F, out_lp, out_ll, gp_out, transit_flux):
    for i in prange(thetas.shape[0]):
        lp, ll = _logprob_kernel(thetas[i], bounds, I, F, gp_out[i], transit_flux[i])
        out_lp[i] = lp
        out_ll[i] = ll


@njit(cache=True, error_model='numpy', nogil=True)
def _logprob_serial_kernel(thetas, bounds, I, F, out_lp, out_ll, gp_out, transit_flux):
    for i in range(thetas.shape[0]):
        lp, ll = _logprob_kernel(thetas[i], bounds, I, F, gp_out[i], transit_flux[i])
        out_lp[i] = lp
        out_ll[i] = ll


# --------------------------------------------------------------------------------------
# Python side: plan construction
# --------------------------------------------------------------------------------------
class _Packer:
    def __init__(self):
        self.ints = {}
        self.flts = {}

    def set(self, name, arr):
        kind = dict(_FIELDS)[name]
        if kind == 'i':
            self.ints[name] = np.ascontiguousarray(np.asarray(arr, dtype=np.int64).ravel())
        else:
            self.flts[name] = np.ascontiguousarray(np.asarray(arr, dtype=np.float64).ravel())

    def pack(self):
        hdr = np.zeros(2 * NFIELDS, dtype=np.int64)
        ipieces, fpieces = [], []
        ioff = 2 * NFIELDS
        foff = 0
        for k, (name, kind) in enumerate(_FIELDS):
            if kind == 'i':
                a = self.ints.get(name, np.zeros(0, dtype=np.int64))
                hdr[2 * k] = ioff
                hdr[2 * k + 1] = a.size
                ipieces.append(a)
                ioff += a.size
            else:
                a = self.flts.get(name, np.zeros(0, dtype=np.float64))
                hdr[2 * k] = foff
                hdr[2 * k + 1] = a.size
                fpieces.append(a)
                foff += a.size
        I = np.concatenate([hdr] + ipieces).astype(np.int64)
        F = np.concatenate(fpieces) if fpieces else np.zeros(0)
        return np.ascontiguousarray(I), np.ascontiguousarray(F.astype(np.float64))


class _Slots:
    def __init__(self):
        self.key2slot = {}
        self.op, self.i0, self.i1, self.fix = [], [], [], []

    def get(self, transformation, fixed, index):
        op = _TRANSFORM_OPS.get(transformation, None)
        if op is None:
            raise Unsupported('parameter transformation {0}'.format(getattr(transformation, '__name__', transformation)))
        if op == OP_FIX:
            key = (op, -1, -1, float(fixed[index]))
        elif op in (OP_SRE, OP_E2, OP_OMEGA, OP_LD_C1, OP_LD_C2, OP_STELLAR_DENSITY):
            key = (op, int(index[0]), int(index[1]), 0.0)
        else:
            key = (op, int(index), -1, 0.0)
        if key not in self.key2slot:
            self.key2slot[key] = len(self.op)
            self.op.append(key[0])
            self.i0.append(key[1])
            self.i1.append(key[2])
            self.fix.append(key[3])
        return self.key2slot[key]

    def reserve(self):
        """Reserve a slot filled after the direct parameter transformations."""
        index = len(self.op)
        self.op.append(OP_FIX)
        self.i0.append(-1)
        self.i1.append(-1)
        self.fix.append(0.0)
        return index

    def constant(self, value):
        """A slot holding a constant that is not a parameter of the fit (e.g. a default)."""
        key = (OP_FIX, -1, -1, float(value))
        if key not in self.key2slot:
            self.key2slot[key] = len(self.op)
            self.op.append(key[0])
            self.i0.append(key[1])
            self.i1.append(key[2])
            self.fix.append(key[3])
        return self.key2slot[key]


def _prior_entry(kind, bounds, pams):
    """Return (code, [p0, p1, b0, b1, c0, c1]) replicating subroutines.common.giveback_priors."""
    p = [0.0] * 6
    if kind == 'None':
        return PR_NONE, p
    if kind == 'Uniform':
        p[4] = float(np.log(1. / (bounds[1] - bounds[0])))
        return PR_CONST, p
    if kind in ('Gaussian', 'Normal'):
        p[0], p[1] = float(pams[0]), float(pams[1])
        p[4] = float(0.5 * np.log(2 * np.pi))
        p[5] = float(np.log(pams[1]))
        return PR_GAUSS, p
    if kind in ('HalfGaussian', 'PositiveHalfGaussian', 'NegativeHalfGaussian'):
        p[0], p[1] = float(pams[0]), float(pams[1])
        p[4] = float(np.sqrt(2 * np.pi))
        return (PR_NEGHALFGAUSS if kind == 'NegativeHalfGaussian' else PR_HALFGAUSS), p
    if kind in ('Jeffreys', 'TruncatedJeffreys'):
        p[4] = float(np.log(bounds[1] / bounds[0]))
        return PR_JEFFREYS, p
    if kind in ('ModifiedJeffreys', 'TruncatedModifiedJeffreys', 'WhiteNoisePrior'):
        p[0] = float(pams[0])
        p[4] = float(np.log(1. + bounds[1] / pams[0]))
        return (PR_WHITENOISE if kind == 'WhiteNoisePrior' else PR_MODJEFFREYS), p
    if kind == 'TruncatedRayleigh':
        p[0] = float(pams[0])
        p[4] = float(1. - np.exp(-0.5 * (bounds[1] / pams[0]) ** 2))
        return PR_RAYLEIGH, p
    if kind in ('BetaDistribution', 'Beta'):
        from scipy.special import betaln
        p[0], p[1] = float(pams[0]), float(pams[1])
        p[2], p[3] = float(bounds[0]), float(bounds[1])
        p[4] = float(betaln(pams[0], pams[1]))
        return PR_BETA, p
    raise Unsupported('prior kind {0}'.format(kind))


def _is_plain(obj, method_name, base):
    return getattr(type(obj), method_name) is getattr(base, method_name)


_NO_GP_OUT = np.empty(0)

# GP model whose likelihood term is evaluated outside the compiled kernel, for all the rows
# of a batch in one JAX call (pyorbit.fast.tinygp_batch): (module, class)
_TINYGP_MODEL = ('pyorbit.models.tinygp_multidimensional_quasiperiodic_activity',
                 'TinyGP_Multidimensional_QuasiPeriodicActivity')


def _gp_conditions(gp):
    """Resolve the standard hyperparameter checks enabled on a GP."""
    from pyorbit.models.abstract_gaussian_processes import AbstractGaussianProcesses as AGP

    flags = np.zeros(4, dtype=np.int64)
    for k, (attr, ref) in enumerate((('hyper_condition', AGP._hypercond_01),
                                     ('rotdec_condition', AGP._hypercond_02),
                                     ('halfrotdec_condition', AGP._hypercond_03),
                                     ('rotdec_factor_condition', AGP._hypercond_04))):
        fn = getattr(gp, attr)
        method = getattr(fn, '__func__', fn)
        if method is ref:
            flags[k] = 1
        elif method is not AGP._hypercond_00:
            raise Unsupported('unknown GP condition in ' + attr)
    return flags, float(gp.decay_rotation_factor) if flags[3] else 0.0


def batched_gp_model(mc):
    """The GP model of this container when it is the tinygp model above, else None."""
    try:
        for dataset in mc.dataset_dict.values():
            for model_name in dataset.models:
                model = mc.models.get(model_name, None)
                if model is not None and getattr(model, 'internal_likelihood', False) and \
                        (type(model).__module__, type(model).__name__) == _TINYGP_MODEL:
                    return model
    except Exception:
        pass
    return None


def build_plan(mc, verbose=True, validate=True, batched_gp=False):
    """batched_gp: accept the tinygp multidimensional quasi-periodic GP. Its term of the
    log-likelihood is then evaluated by JAX for all the rows of a batch in one call (on the
    GPU with gpu: true); everything else stays in the compiled kernel on the CPU. Asked
    for by the drivers that evaluate whole batches (emcee, PyDE)."""
    from pyorbit.common.abstract_common import AbstractCommon
    from pyorbit.common.dataset import Dataset
    from pyorbit.common.limb_darkening import LimbDarkening_2Pam
    from pyorbit.common.planets import CommonPlanets
    from pyorbit.models.abstract_model import AbstractModel
    from pyorbit.models.keplerian_modelling import RVkeplerian
    from pyorbit.models.pytransit_transit import PyTransit_Transit
    from pyorbit.models.pytransit_transit_ttv import PyTransit_Transit_TTV
    from pyorbit.models.pytransit_transit_ttv_ancillary import PyTransit_Transit_TTV_Ancillary
    from pyorbit.models.pytransit_transit_ttv_subset import PyTransit_Transit_TTV_Subset
    from pyorbit.models.pytransit_transit_ttv_tclist import PyTransit_Transit_TTV_TClist

    grouped_ttv = (PyTransit_Transit_TTV_Ancillary, PyTransit_Transit_TTV_Subset,
                   PyTransit_Transit_TTV_TClist)
    pytransit_models = (PyTransit_Transit, PyTransit_Transit_TTV) + grouped_ttv
    if mc.bounds is None or mc.ndim == 0:
        raise Unsupported('model container not set up')
    import pyorbit.common.gpu_backend as gpu_backend
    if gpu_backend.gpu_enabled() and not (batched_gp and batched_gp_model(mc) is not None):
        raise Unsupported('gpu: true (the compiled likelihood runs on the CPU)')
    if getattr(mc, 'dynamical_model', None) is not None:
        raise Unsupported('dynamical model')
    if getattr(mc, 'parent_models', None):
        raise Unsupported('parent models (models shared by several planets)')
    from pyorbit.classes.model_container_abstract import ModelContainer
    for attr in ('check_bounds', '_log_priors_likelihood_python'):
        if getattr(type(mc), attr) is not getattr(ModelContainer, attr):
            raise Unsupported('custom ModelContainer.' + attr)

    slots = _Slots()
    pk = _Packer()
    pr_slot, pr_kind, pr_group, pr_par = [], [], [], []
    joint_specs, joint_slots, joint_values = [], [], []
    group = [0]
    ephemeris_by_name = {}
    ephemeris_slots, ephemeris_ptr, ephemeris_sources = [], [0], []
    ephemeris_weights, ephemeris_bounds = [], []
    for name in getattr(mc, 'linear_ephemeris_planets', ()):
        ephemeris = mc.common_models[name].linear_ephemeris
        derived = {pam: slots.reserve() for pam in ('P', 'Tc')}
        ephemeris_by_name[name] = derived
        ephemeris_slots.extend(derived.values())
        ephemeris_sources.extend(slots.get(*source) for source in ephemeris.sources)
        ephemeris_ptr.append(len(ephemeris_sources))
        ephemeris_weights.extend(ephemeris.coefficients.T.ravel())
        for pam in derived:
            ephemeris_bounds.extend(ephemeris.bounds.get(pam, (-np.inf, np.inf)))

    def common_parameters(name, model):
        indices = dict(ephemeris_by_name.get(name, {}))
        for pam, index in model.parameter_index.items():
            indices[pam] = slots.get(model.transformation[pam], model.fixed, index)
        return indices

    def add_prior(slot, code, params=(0.0,) * 6):
        pr_slot.append(slot)
        pr_kind.append(code)
        pr_group.append(group[0])
        pr_par.extend(params)

    def add_joint_prior(names, distribution, indices):
        n = len(names)
        if distribution.cov_object.rank != n or any(pam not in indices for pam in names):
            raise Unsupported('unavailable parameter or singular covariance in a multivariate prior')
        add_prior(len(joint_specs), PR_JOINT_GAUSS)
        joint_specs.append((len(joint_slots), len(joint_values), n))
        joint_slots.extend(indices[pam] for pam in names)
        joint_values.append(-0.5 * (n * np.log(2. * np.pi) + distribution.cov_object.log_pdet))
        joint_values.extend(distribution.mean)
        # SciPy's whitening accepts one observation per row.
        joint_values.extend(distribution.cov_object.whiten(np.eye(n)).T.ravel())

    def add_common_priors(model, name=None):
        """AbstractCommon.return_priors and the additional priors on the sampled parameters that
        are replaced by derived ones (Kipping coefficients, eccentricity vector)."""
        kipping_prior_method = isinstance(model, LimbDarkening_2Pam) and _is_plain(
            model, 'return_priors', LimbDarkening_2Pam)
        planet_prior_method = isinstance(model, CommonPlanets) and _is_plain(
            model, 'return_priors', CommonPlanets)
        if not _is_plain(model, 'convert', AbstractCommon) or not (
                _is_plain(model, 'return_priors', AbstractCommon) or kipping_prior_method or planet_prior_method):
            raise Unsupported('custom convert/return_priors in ' + type(model).__name__)
        indices = common_parameters(name, model)
        joint_names = model.multivariate_pams if getattr(model, 'multivariate_priors', False) else ()
        if joint_names:
            add_joint_prior(joint_names, model.multivariate_func, indices)
        periodic_omega = planet_prior_method and model.has_periodic_omega_prior()
        if kipping_prior_method or planet_prior_method:
            for pam in ('ld_q1', 'ld_q2') if kipping_prior_method else model.eccentricity_vector:
                if pam in model.sampler_parameters and pam not in indices:
                    indices[pam] = slots.get(model.transformation[pam], model.fixed, model.sampler_parameters[pam])
        for pam, slot in indices.items():
            if pam in joint_names:
                add_prior(slot, PR_JACOBIAN)
            else:
                code, par = _prior_entry(model.prior_kind[pam], model.bounds[pam], model.prior_pams[pam])
                if pam == 'omega' and periodic_omega:
                    code = PR_PERIODIC_GAUSS
                add_prior(slot, code, par)
        group[0] += 1

    def add_model_priors(model, dataset_name):
        """AbstractModel.return_priors"""
        if not (_is_plain(model, 'convert', AbstractModel) and _is_plain(model, 'return_priors', AbstractModel)):
            raise Unsupported('custom convert/return_priors in ' + type(model).__name__)
        indices = {
            par: slots.get(model.transformation[dataset_name][par], model.fixed,
                           model.parameter_index[dataset_name][par])
            for par in model.list_pams_dataset
        }
        joint_names = ()
        if getattr(model, 'multivariate_priors', {}).get(dataset_name):
            joint_names = model.multivariate_pams[dataset_name]
        if joint_names:
            add_joint_prior(joint_names, model.multivariate_func[dataset_name], indices)
        for par in model.list_pams_dataset:
            if par in joint_names:
                add_prior(indices[par], PR_JACOBIAN)
            else:
                code, ppar = _prior_entry(model.prior_kind[dataset_name][par], model.bounds[dataset_name][par],
                                          model.prior_pams[dataset_name][par])
                add_prior(indices[par], code, ppar)
        # Preserve the accumulation order even for an empty group.
        if not model.list_pams_dataset:
            add_prior(-1, PR_NONE)
        group[0] += 1

    def common_slot(common_refs, pam):
        # the container fills parameter_values with dict.update over common_ref, in
        # order: for a name defined by several common models the LAST one is used
        for cref in reversed(list(common_refs)):
            cm = mc.common_models[cref]
            if pam in cm.parameter_index:
                return slots.get(cm.transformation[pam], cm.fixed, cm.parameter_index[pam])
            if pam in ephemeris_by_name.get(cref, {}):
                return ephemeris_by_name[cref][pam]
        return None

    def check_generic_model(model, model_name):
        """What the container does for every model of a dataset before its own branch."""
        if getattr(model, 'requires_secondary_star', False):
            raise Unsupported('model with a secondary star ' + model_name)
        if getattr(model, 'multiple_planets', None):
            raise Unsupported('multiple_planets in ' + model_name)
        if getattr(model, 'accepts_multiple_planets', False) or getattr(model, 'parent_model', None):
            raise Unsupported('multi-planet / parent model ' + model_name)
        if not (_is_plain(model, 'precompute', AbstractModel) and _is_plain(model, 'reset_precompute', AbstractModel)):
            raise Unsupported('model with precompute ' + model_name)
        if getattr(model, 'external_dataset', False):
            raise Unsupported('external_dataset model ' + model_name)

    # ---------------- planets / check_bounds ----------------
    pl_P, pl_e, pl_elim, pl_order, pl_b, pl_R = [], [], [], [], [], []
    for name, model in mc.common_models.items():
        if model.model_class != 'planet':
            continue
        period_slot = common_slot((name,), 'P')
        if period_slot is None:
            raise Unsupported('planet without period')
        pl_P.append(period_slot)
        if name in mc.ordered_planets:
            o = mc.ordered_planets[name]
            if not (isinstance(o, (int, np.integer)) and 0 <= int(o) < len(mc.ordered_planets)):
                raise Unsupported('ordered_planets indices must be 0..n-1')
            pl_order.append(int(o))
        else:
            pl_order.append(-1)
        if 'e' in model.parameter_index:
            pl_e.append(slots.get(model.transformation['e'], model.fixed, model.parameter_index['e']))
            pl_elim.extend([float(model.bounds['e'][0]), float(model.bounds['e'][1])])
        else:
            pl_e.append(-1)
            pl_elim.extend([0.0, 0.0])
        if 'b' in model.parameter_index and 'R_Rs' in model.parameter_index:
            pl_b.append(slots.get(model.transformation['b'], model.fixed, model.parameter_index['b']))
            pl_R.append(slots.get(model.transformation['R_Rs'], model.fixed, model.parameter_index['R_Rs']))
        else:
            pl_b.append(-1)
            pl_R.append(-1)
        if 'phase_amp' in model.parameter_index and 'delta_occ' in model.parameter_index:
            raise Unsupported('phase_amp/delta_occ constraint')

    # ---------------- common priors ----------------
    for name, model in mc.common_models.items():
        add_common_priors(model, name)

    # Independent GPs can coexist with one delayed multiseries GP.
    gp_name = None
    gp_model = None
    for dataset in mc.dataset_dict.values():
        if 'none' in dataset.models or 'None' in dataset.models:
            continue
        gp_names = [name for name in dataset.models if getattr(mc.models[name], 'internal_likelihood', False)]
        if len(gp_names) > 1:
            raise Unsupported('more than one GP for dataset ' + dataset.name_ref)
        for model_name in gp_names:
            m = mc.models[model_name]
            if type(m) in _INDEPENDENT_GP_MODELS:
                continue
            if gp_name is None:
                gp_name, gp_model = model_name, m
            elif gp_name != model_name:
                raise Unsupported('more than one delayed GP model')

    gp_kind = None
    if gp_model is not None:
        from pyorbit.models.spleaf_multidimensional_esp_activity import SPLEAF_Multidimensional_ESP
        if type(gp_model) is SPLEAF_Multidimensional_ESP:
            gp_kind = 'spleaf'
            if not _HAVE_SPLEAF:
                raise Unsupported('compiled S+LEAF kernel not available')
        elif (type(gp_model).__module__, type(gp_model).__name__) == _TINYGP_MODEL:
            gp_kind = 'tinygp'
            if not batched_gp:
                raise Unsupported('tinygp GP model (its batched evaluation is for emcee and PyDE, with gpu: true '
                                  'or parameters: fast_tinygp_batch: True)')
        else:
            raise Unsupported('GP model {0}'.format(type(gp_model).__name__))
        if not getattr(gp_model, 'delayed_lnlk_computation', False):
            raise Unsupported('non-delayed GP')
        for flag in ('use_activity_Prot', 'use_activity_Pdec', 'use_stellar_rotation_period',
                     'use_stellar_activity_decay'):
            if getattr(gp_model, flag, False):
                raise Unsupported('GP flag ' + flag)
        from pyorbit.models.abstract_gaussian_processes import AbstractGaussianProcesses
        for method in ('check_hyperparameter_values', 'update_parameter_values'):
            if not _is_plain(gp_model, method, AbstractGaussianProcesses):
                raise Unsupported('custom GP ' + method)

    # ---------------- datasets ----------------
    ds_start, ds_n, ds_lik = [], [], []
    x0s, ys, e2s = [], [], []
    model_steps = []
    normalized_datasets = []
    systematics = Systematics(slots.constant)
    sys_ds, sys_kind, sys_slot, sys_ptr, sys_idx = [], [], [], [0], []
    kep_ds, kep_slots, kep_tc, kep_tref = [], [], [], []
    roadrunner_transits = []
    transit_offset = 0
    gp_datasets = {}
    offset = 0
    ds_names = list(mc.dataset_dict.keys())
    celerite_terms = []
    celerite_ranges = np.zeros((len(ds_names), 2), dtype=np.int64)
    independent_gp_checks = np.zeros((len(ds_names), 6), dtype=np.int64)
    spleaf_single_terms = np.zeros((len(ds_names), 5), dtype=np.int64)
    spleaf_single_order = []
    spleaf_single_jitter = []
    for d, (dname, dataset) in enumerate(mc.dataset_dict.items()):
        if type(dataset) is not Dataset:
            raise Unsupported('dataset class ' + type(dataset).__name__)
        n = int(dataset.n)
        if np.ndim(dataset.y) != 1 or dataset.y.size != n:
            raise Unsupported('non 1-D dataset')
        ds_start.append(offset)
        ds_n.append(n)
        x0s.append(np.asarray(dataset.x0, dtype=np.float64))
        ys.append(np.asarray(dataset.y, dtype=np.float64))
        e2s.append(np.asarray(dataset.e, dtype=np.float64) ** 2.0)

        # Dataset.compute: loop over list_pams
        for var in dataset.list_pams:
            kind = dataset.variable_expanded[var]
            if kind not in ('jitter', 'offset'):
                continue
            s = slots.get(dataset.transformation[var], dataset.fixed, dataset.parameter_index[var])
            idx = np.flatnonzero(np.asarray(dataset.mask[var]).ravel()) + offset
            sys_ds.append(d)
            sys_kind.append(SYS_JITTER if kind == 'jitter' else SYS_OFFSET)
            sys_slot.append(s)
            sys_idx.extend(idx.tolist())
            sys_ptr.append(len(sys_idx))

        add_common_priors(dataset)  # Dataset.return_priors == AbstractCommon.return_priors

        if 'none' in dataset.models or 'None' in dataset.models or not dataset.models:
            ds_lik.append(LIK_NONE)
            offset += n
            continue

        lik = LIK_CHI2
        has_normalization = False
        for model_name in dataset.models:
            model = mc.models[model_name]
            add_model_priors(model, dname)
            check_generic_model(model, model_name)
            if getattr(model, 'residuals_analysis', False):
                raise Unsupported('residuals_analysis model ' + model_name)
            model_type = type(model)
            if model_type in _INDEPENDENT_GP_MODELS:
                parameters = {}
                for ref in model.common_ref:
                    parameters.update(common_parameters(ref, mc.common_models[ref]))
                for pam, index in model.parameter_index.get(dname, {}).items():
                    parameters[pam] = slots.get(model.transformation[dname][pam], model.fixed, index)

                zero = slots.constant(0.0)
                if model_type in _CELERITE_MODELS:
                    x = dataset.x0
                    if n == 0 or not np.all(np.isfinite(x)) or np.any(x[1:] < x[:-1]):
                        raise Unsupported('invalid Celerite2 time axis in ' + dname)
                    terms = _celerite_components(model, parameters, slots.constant)
                    if not terms:
                        raise Unsupported('empty Celerite2 kernel in ' + model_name)

                    start = len(celerite_terms)
                    celerite_terms.extend(terms)
                    celerite_ranges[d] = (start, len(celerite_terms))
                    if terms[0][0] == SHO_DECAY:
                        flags, factor = _gp_conditions(model)
                        oamp = parameters['Oamp'] if flags[0] else zero
                        independent_gp_checks[d] = (*flags, oamp, slots.constant(factor))
                    lik = LIK_CELERITE
                    continue

                order = model._sorting_mask[dname]
                times = dataset.x0[order]
                if n == 0 or not np.all(np.isfinite(times)) or np.any(times[1:] < times[:-1]):
                    raise Unsupported('invalid S+LEAF time axis in ' + dname)

                # Independent S+LEAF uses the first jitter value of each
                # native InstrumentJitter mask, including in an unsorted input.
                jitter_sources = np.full(n, -1, dtype=np.int64)
                for sorted_mask, mask in zip(model._sorted_jitter_mask[dname], model._unsort_jitter_mask[dname]):
                    source = np.flatnonzero(mask)
                    if source.size == 0 or np.any(jitter_sources[sorted_mask] >= 0):
                        raise Unsupported('invalid S+LEAF jitter masks in ' + dname)
                    jitter_sources[sorted_mask] = offset + source[0]

                start = len(spleaf_single_order)
                spleaf_single_order.extend(offset + order)
                spleaf_single_jitter.extend(jitter_sources)
                flags, factor = _gp_conditions(model)
                if model_type is SPLEAF_ESP:
                    model.update_parameter_values(parameters)
                    amp, period, decay, harmonics = 'Hamp', 'Prot', 'Pdec', model.n_harmonics
                    oamp = parameters['Oamp']
                    lik = LIK_SPLEAF_ESP
                else:
                    model.update_parameter_values(parameters, replace_rotation='sho_scale', replace_decay='sho_decay')
                    amp, period, decay, harmonics = 'sho_sigma', 'sho_scale', 'sho_decay', 0
                    oamp = parameters['Oamp'] if flags[0] else zero
                    lik = LIK_SPLEAF_SHO
                spleaf_single_terms[d] = (start, parameters[amp], parameters[period], parameters[decay], harmonics)
                independent_gp_checks[d] = (*flags, oamp, slots.constant(factor))
                continue
            if getattr(model, 'internal_likelihood', False):
                lik = LIK_GP
                continue
            if getattr(dataset, 'dynamical', False) and getattr(model, 'dynamical_model', False):
                raise Unsupported('dynamical model')

            def model_slot(pam):
                dataset_index = model.parameter_index.get(dname, {})
                if pam in model.list_pams_dataset and pam in dataset_index:
                    return slots.get(model.transformation[dname][pam], model.fixed, dataset_index[pam])
                return common_slot(model.common_ref, pam)

            first_model = len(systematics.models)
            if systematics.add(model, dataset, offset, model_slot):
                model_steps.append((STEP_SYSTEMATICS, first_model, len(systematics.models)))
                if not getattr(model, 'jitter_model', False) and (model.unitary_model or model.normalization_model):
                    has_normalization = True
                continue
            if getattr(model, 'jitter_model', False):
                raise Unsupported('jitter model ' + model_name)
            if type(model) in pytransit_models:
                if not model.use_roadrunner or model.limb_darkening_model != 'quadratic':
                    raise Unsupported('PyTransit without quadratic RoadRunner')
                if model.ldvars != {'ld_c1': 0, 'ld_c2': 1} or not model.unitary_model or model.normalization_model:
                    raise Unsupported('custom PyTransit model ' + model_name)

                has_normalization = True
                multi_epoch = type(model) in grouped_ttv
                if multi_epoch and not model.number_of_transits[dname]:
                    continue
                from pyorbit.fast import _import_with_cache
                try:
                    roadrunner = _import_with_cache('pyorbit.fast.roadrunner')
                except ImportError as exc:
                    raise Unsupported('compiled PyTransit RoadRunner kernels unavailable') from exc

                parameter_slots = {}
                for ref in model.common_ref:
                    parameter_slots.update(common_parameters(ref, mc.common_models[ref]))
                for pam in model.list_pams_dataset:
                    parameter_slots[pam] = model_slot(pam)
                transit_class = roadrunner.RoadRunnerTTV if multi_epoch else roadrunner.RoadRunnerTransit
                roadrunner_transits.append(transit_class(model, dataset, transit_offset, parameter_slots))
                model_steps.append((STEP_TRANSIT, d, transit_offset))
                transit_offset += n
                continue
            if model.unitary_model or model.normalization_model:
                raise Unsupported('unitary/normalization model ' + model_name)
            if type(model) is not RVkeplerian:
                raise Unsupported('model {0} ({1})'.format(model_name, type(model).__name__))
            for flag in ('use_mass', 'use_scaled_mass', 'use_stellar_scaled_mass'):
                if getattr(model, flag, False):
                    raise Unsupported('RV model with ' + flag)
            if len(model.list_pams_dataset) > 0:
                raise Unsupported('RV model with dataset parameters')
            refs = model.common_ref
            sl = []
            for pam in ('P', 'K', 'e', 'omega'):
                s = common_slot(refs, pam)
                if s is None:
                    raise Unsupported('RV model missing ' + pam)
                sl.append(s)
            if model.use_time_inferior_conjunction:
                s = common_slot(refs, 'Tc')
                kep_tc.append(1)
            else:
                s = common_slot(refs, 'mean_long')
                kep_tc.append(0)
            if s is None:
                raise Unsupported('RV model missing mean_long/Tc')
            sl.append(s)
            # longitude of the ascending node: parameter_values.get("Omega", default_Omega)
            s = common_slot(refs, 'Omega')
            if s is None:
                s = slots.constant(getattr(model, 'default_Omega', 0.0))
            sl.append(s)
            model_steps.append((STEP_KEPLERIAN, len(kep_ds), 0))
            kep_ds.append(d)
            kep_slots.extend(sl)
            kep_tref.append(float(dataset.reference_time))
        if has_normalization:
            normalized_datasets.append(d)
        if lik == LIK_GP:
            gp_datasets[dname] = d
        ds_lik.append(lik)
        offset += n

    ntot = offset
    pk.set('ds_start', ds_start)
    pk.set('ds_n', ds_n)
    pk.set('ds_lik', ds_lik)
    pk.set('x0', np.concatenate(x0s) if x0s else np.zeros(0))
    pk.set('y', np.concatenate(ys) if ys else np.zeros(0))
    pk.set('e2', np.concatenate(e2s) if e2s else np.zeros(0))
    pk.set('sys_ds', sys_ds)
    pk.set('sys_kind', sys_kind)
    pk.set('sys_slot', sys_slot)
    pk.set('sys_ptr', sys_ptr)
    pk.set('sys_idx', sys_idx)
    pk.set('kep_ds', kep_ds)
    pk.set('kep_slots', kep_slots)
    pk.set('kep_tc', kep_tc)
    pk.set('kep_tref', kep_tref)
    pk.set('model_steps', model_steps)
    pk.set('normalized_datasets', normalized_datasets)
    systematics.pack(pk)
    pk.set('celerite_ranges', celerite_ranges)
    pk.set('celerite_terms', celerite_terms)
    pk.set('independent_gp_checks', independent_gp_checks)
    pk.set('spleaf_single_terms', spleaf_single_terms)
    pk.set('spleaf_single_order', spleaf_single_order)
    pk.set('spleaf_single_jitter', spleaf_single_jitter)

    misc = np.zeros(10, dtype=np.int64)
    misc_f = np.zeros(1)
    misc[0] = len(mc.ordered_planets)
    gp_pos = -np.ones(ntot, dtype=np.int64)

    if gp_kind == 'tinygp':
        # the points of the GP are the data sets one after the other, in the order in which
        # the model received them (TinyGP_Multidimensional_QuasiPeriodicActivity._X)
        gp = gp_model
        if set(gp._dataset_names.keys()) != set(gp_datasets.keys()):
            raise Unsupported('GP datasets mismatch')
        nser = int(gp._added_datasets)
        t = np.asarray(gp._X[0], dtype=np.float64)
        labels = np.asarray(gp._X[1])
        n_gp = t.size
        if n_gp != int(gp._n_cov_matrix) or labels.size != n_gp:
            raise Unsupported('GP points mismatch')
        a_slot = np.zeros(nser, dtype=np.int64)
        b_slot = np.zeros(nser, dtype=np.int64)
        hyp = None
        for dname, d in gp_datasets.items():
            dataset = mc.dataset_dict[dname]
            d_ind = int(gp._dataset_names[dname])
            n0, n1 = (int(v) for v in gp._dataset_nindex[d_ind])
            if n1 - n0 != dataset.n or not np.all(labels[n0:n1] == d_ind):
                raise Unsupported('GP series mismatch')
            if not (np.array_equal(t[n0:n1], np.asarray(dataset.x0, dtype=np.float64))
                    and np.array_equal(np.asarray(gp._dataset_e2[n0:n1], dtype=np.float64),
                                       np.asarray(dataset.e, dtype=np.float64) ** 2.0)):
                raise Unsupported('GP data differ from the data set')
            gp_pos[ds_start[d]:ds_start[d] + dataset.n] = np.arange(n0, n1)
            gp_dataset_pams = gp.parameter_index.get(dname, {})
            for p in ('con_amp', 'rot_amp'):
                if p not in gp_dataset_pams:
                    raise Unsupported('GP amplitude {0} is not a dataset parameter'.format(p))
            for p in ('Prot', 'Pdec', 'Oamp'):
                if p in gp_dataset_pams:
                    raise Unsupported('GP hyper-parameter {0} defined per dataset'.format(p))
            a_slot[d_ind] = slots.get(gp.transformation[dname]['con_amp'], gp.fixed,
                                      gp.parameter_index[dname]['con_amp'])
            b_slot[d_ind] = slots.get(gp.transformation[dname]['rot_amp'], gp.fixed,
                                      gp.parameter_index[dname]['rot_amp'])
            h = tuple(common_slot(gp.common_ref, p) for p in ('Prot', 'Pdec', 'Oamp'))
            if any(x is None for x in h):
                raise Unsupported('GP hyper-parameters not found')
            if hyp is None:
                hyp = h
            elif hyp != h:
                raise Unsupported('GP hyper-parameters differ between datasets')
        pk.set('gp_t', t)
        pk.set('gp_sid', labels)
        pk.set('gp_err2', np.asarray(gp._dataset_e2, dtype=np.float64))
        pk.set('gp_alpha_slot', a_slot)
        pk.set('gp_beta_slot', b_slot)
        pk.set('gp_hyp_slot', hyp)
        misc[1] = 1
        misc[3] = nser
        misc[5] = 1          # the GP term is evaluated outside the compiled kernel
        misc[6:10], misc_f[0] = _gp_conditions(gp)

    if gp_kind == 'spleaf':
        gp = gp_model
        if set(gp._dataset_nindex.keys()) != set(gp_datasets.keys()):
            raise Unsupported('GP datasets mismatch')
        nser = int(gp._added_datasets)
        t = np.asarray(gp.spleaf_time, dtype=np.float64)
        n_gp = t.size
        sid = -np.ones(n_gp, dtype=np.int64)
        for s_i, idx in enumerate(gp.spleaf_series_index):
            sid[np.asarray(idx)] = s_i
        if np.any(sid < 0):
            raise Unsupported('GP series index does not cover all merged points')
        jterm = -np.ones(n_gp, dtype=np.int64)
        for j, jm in enumerate(gp._jitter_mask):
            jm = np.asarray(jm)
            if jm.dtype == bool:
                jm = np.flatnonzero(jm)
            if np.any(jterm[jm] >= 0):
                raise Unsupported('overlapping GP jitter masks')
            jterm[jm] = j
        a_slot = np.zeros(nser, dtype=np.int64)
        b_slot = np.zeros(nser, dtype=np.int64)
        jit_src = np.zeros(int(gp._added_jitters), dtype=np.int64)
        hyp = None
        for dname, d in gp_datasets.items():
            dataset = mc.dataset_dict[dname]
            d_ind = gp._dataset_nindex[dname]
            positions = np.asarray(gp.spleaf_series_index[d_ind])
            if positions.size != dataset.n:
                raise Unsupported('GP series length mismatch')
            gp_pos[ds_start[d]:ds_start[d] + dataset.n] = positions
            # parameter_values of the GP: the common models, then the parameters of the GP
            # model for this dataset (which would replace a common one of the same name)
            gp_dataset_pams = gp.parameter_index.get(dname, {})
            for p in ('con_amp', 'rot_amp'):
                if p not in gp_dataset_pams:
                    raise Unsupported('GP amplitude {0} is not a dataset parameter'.format(p))
            for p in ('Prot', 'Pdec', 'Oamp'):
                if p in gp_dataset_pams:
                    raise Unsupported('GP hyper-parameter {0} defined per dataset'.format(p))
            a_slot[d_ind] = slots.get(gp.transformation[dname]['con_amp'], gp.fixed,
                                      gp.parameter_index[dname]['con_amp'])
            b_slot[d_ind] = slots.get(gp.transformation[dname]['rot_amp'], gp.fixed,
                                      gp.parameter_index[dname]['rot_amp'])
            for j_jit in gp._dataset_njitter[dname]:
                jmask = np.flatnonzero(np.asarray(gp._dataset_jitmask[j_jit]).ravel())
                if jmask.size == 0:
                    raise Unsupported('empty GP jitter mask')
                jit_src[j_jit] = ds_start[d] + int(jmask[0])
            h = tuple(common_slot(gp.common_ref, p) for p in ('Prot', 'Pdec', 'Oamp'))
            if any(x is None for x in h):
                raise Unsupported('GP hyper-parameters not found')
            if hyp is None:
                hyp = h
            elif hyp != h:
                raise Unsupported('GP hyper-parameters differ between datasets')
        if np.any(np.isnan(np.asarray(gp.spleaf_err, dtype=float))):
            raise Unsupported('nan errors in GP')
        pk.set('gp_t', t)
        pk.set('gp_sid', sid)
        pk.set('gp_err2', np.asarray(gp.spleaf_err, dtype=np.float64) ** 2)
        pk.set('gp_jterm', jterm)
        pk.set('gp_alpha_slot', a_slot)
        pk.set('gp_beta_slot', b_slot)
        pk.set('gp_jit_src', jit_src)
        pk.set('gp_hyp_slot', hyp)
        misc[1] = 1
        misc[2] = int(gp.n_harmonics)
        misc[3] = nser
        misc[4] = jit_src.size

        misc[6:10], misc_f[0] = _gp_conditions(gp)

    pk.set('gp_pos', gp_pos)
    pk.set('misc', misc)
    pk.set('misc_f', misc_f)
    pk.set('slot_op', slots.op)
    pk.set('slot_i0', slots.i0)
    pk.set('slot_i1', slots.i1)
    pk.set('slot_fix', slots.fix)
    pk.set('pr_slot', pr_slot)
    pk.set('pr_kind', pr_kind)
    pk.set('pr_group', pr_group)
    pk.set('pr_par', pr_par)
    pk.set('joint_prior_specs', joint_specs)
    pk.set('joint_prior_slots', joint_slots)
    pk.set('joint_prior_values', joint_values)
    pk.set('pl_P', pl_P)
    pk.set('pl_e', pl_e)
    pk.set('pl_elim', pl_elim)
    pk.set('pl_order', pl_order)
    pk.set('pl_b', pl_b)
    pk.set('pl_R', pl_R)
    pk.set('ephemeris_slots', ephemeris_slots)
    pk.set('ephemeris_ptr', ephemeris_ptr)
    pk.set('ephemeris_sources', ephemeris_sources)
    pk.set('ephemeris_weights', ephemeris_weights)
    pk.set('ephemeris_bounds', ephemeris_bounds)

    I, F = pk.pack()
    has_gp = gp_model is not None or bool(celerite_terms) or bool(spleaf_single_order)
    plan = FastPlan(I, F, mc.ndim, has_gp, roadrunner_transits,
                    has_independent_gp=bool(celerite_terms or spleaf_single_order))
    gp_text = ', S+LEAF GP' if gp_kind == 'spleaf' else ''
    if gp_kind == 'tinygp':
        from pyorbit.fast.tinygp_batch import TinygpBatch
        plan.gp_ext = TinygpBatch(gp_model, nser, n_gp)
        plan.gp_out_size = 3 + 2 * nser + 2 * n_gp
        plan.rtol_ll = plan.gp_ext.rtol
        gp_text = ', tinygp GP term of a whole batch in one JAX call on the {0}'.format(plan.gp_ext.backend)
    # parameters of the fit that set the eccentricity of each Keplerian: the validation
    # places points on both sides of the circular-orbit branch of the Kepler solver
    for k in range(len(kep_ds)):
        s = kep_slots[6 * k + 2]
        idx = tuple(int(i) for i in (slots.i0[s], slots.i1[s]) if i >= 0)
        if idx and idx not in plan.ecc_theta:
            plan.ecc_theta.append(idx)
    if celerite_terms:
        gp_text += ', Celerite2 GP'
    if spleaf_single_order:
        gp_text += ', independent S+LEAF GP'
    transit_text = ', PyTransit RoadRunner' if roadrunner_transits else ''
    plan.description ='PyORBIT-fast: compiled likelihood enabled ({0} parameters, {1} data points{2}{3})'.format(
        mc.ndim, ntot, gp_text, transit_text)
    if validate:
        plan.validate(mc, verbose=verbose)
    if verbose:
        print(plan.description)
    return plan


class FastPlan(object):

    def __init__(self, I, F, ndim, has_gp, roadrunner_transits=(), has_independent_gp=False):
        import hashlib
        self.I = I
        self.F = F
        self.ndim = ndim
        self.has_gp = has_gp
        self.has_independent_gp = has_independent_gp
        h = hashlib.sha1(I.tobytes())
        h.update(F.tobytes())
        h.update(str(ndim).encode())
        self.roadrunner_transits = tuple(roadrunner_transits)
        for transit in self.roadrunner_transits:
            transit.update_fingerprint(h)
        self.fingerprint = h.hexdigest()
        self.description = ''
        self.ecc_theta = []
        # GP term evaluated outside the compiled kernel (tinygp): the callable that takes
        # the rows the kernel wrote (gp_out) and returns their GP log-likelihoods
        self.gp_ext = None
        self.gp_out_size = 0
        self.rtol_ll = 0.0        # tolerance of the validation on that term (set with gp_ext)

    def logprob(self, mc, theta):
        th = np.asarray(theta, dtype=np.float64)
        if th.ndim != 1 or th.shape[0] != self.ndim:
            return mc._log_priors_likelihood_python(theta)
        if not th.flags.c_contiguous:
            th = np.ascontiguousarray(th)
        if self.gp_ext is not None or self.roadrunner_transits:
            lp, ll = self.logprob_batch(mc, th.reshape(1, -1), parallel=False)
            return float(lp[0]), float(ll[0])
        lp, ll = _logprob_kernel(th, mc.bounds, self.I, self.F, _NO_GP_OUT, _NO_GP_OUT)
        if self.has_independent_gp and np.isnan(ll):
            return mc._log_priors_likelihood_python(th)
        return lp, ll

    def _transit_flux(self, thetas, bounds, parallel):
        if not self.roadrunner_transits:
            return np.empty((len(thetas), 0))
        flux = np.zeros((len(thetas), self.roadrunner_transits[-1].target.stop))
        values, accepted = _transit_parameters(thetas, bounds, self.I, self.F)
        rows = np.flatnonzero(accepted)
        values = values[rows]
        if rows.size:
            for transit in self.roadrunner_transits:
                transit.add(flux, values, rows, parallel)
        return flux

    def logprob_batch(self, mc, thetas, parallel=True):
        thetas = np.ascontiguousarray(thetas, dtype=np.float64)
        n = thetas.shape[0]
        lp = np.empty(n)
        ll = np.empty(n)
        bounds = np.ascontiguousarray(mc.bounds, dtype=np.float64)
        gp_out = np.empty((n, self.gp_out_size))      # no column unless gp_ext is set
        transit_flux = self._transit_flux(thetas, bounds, parallel)
        if parallel and n > 1:
            _logprob_batch_kernel(thetas, bounds, self.I, self.F, lp, ll, gp_out, transit_flux)
        else:
            _logprob_serial_kernel(thetas, bounds, self.I, self.F, lp, ll, gp_out, transit_flux)
        if self.gp_ext is not None:
            # the rows the kernel did not reject: their GP terms in one call. A term that
            # is not a number (covariance matrix not positive definite) rejects the row
            # (log-likelihood -inf; PyORBIT 12 returns the NaN, on which emcee stops).
            rows = np.flatnonzero(np.isfinite(ll))
            if rows.size:
                ll[rows] += self.gp_ext(gp_out[rows])
                ll[rows[np.isnan(ll[rows])]] = -np.inf
        if self.has_independent_gp:
            for row in np.flatnonzero(np.isnan(ll)):
                lp[row], ll[row] = mc._log_priors_likelihood_python(thetas[row])
        return lp, ll

    def log_priors_batch(self, mc, thetas):
        thetas = np.ascontiguousarray(np.atleast_2d(thetas), dtype=np.float64)
        out = np.empty(thetas.shape[0])
        _logprior_batch_kernel(thetas, self.I, self.F, out)
        return out

    # ------------------------------------------------------------------
    def _compare_gp_input(self, mc, th, rtol, atol):
        """GP term evaluated outside the kernel: what the kernel writes for it at this point against
        what the Python implementation handed to its GP model in the call just made there
        (hyper-parameters, amplitudes, residuals, variances).  These are compared with the
        tolerance of everything else; the GP term itself, a dense factorisation by JAX, has the
        tolerance of the device (rtol_ll), since a GPU factorises a batch of matrices with
        another routine than one matrix."""
        gp = batched_gp_model(mc)
        row = np.empty((1, self.gp_out_size))
        lp = np.empty(1)
        ll = np.empty(1)
        thetas = np.ascontiguousarray(th, dtype=np.float64).reshape(1, -1)
        bounds = np.ascontiguousarray(mc.bounds, dtype=np.float64)
        transit_flux = self._transit_flux(thetas, bounds, parallel=False)
        _logprob_serial_kernel(thetas, bounds, self.I, self.F, lp, ll, row, transit_flux)
        if gp is None or not np.isfinite(ll[0]):
            return
        pv = gp.internal_parameter_values
        ref = np.concatenate([[float(pv['Prot']), float(pv['Pdec']), 1. / (2. * float(pv['Oamp']) ** 2)],
                              np.asarray(gp.internal_coeff_prime, dtype=np.float64).ravel(),
                              np.asarray(gp.internal_coeff_deriv, dtype=np.float64).ravel(),
                              np.asarray(gp._dataset_res, dtype=np.float64).ravel(),
                              np.asarray(gp._dataset_ej2, dtype=np.float64).ravel()])
        if ref.shape != row[0].shape or not np.allclose(row[0], ref, rtol=rtol, atol=atol):
            raise Unsupported('validation mismatch in the input of the GP term')

    def _compare(self, mc, th, rtol, atol, check_priors=True):
        """Python implementation against the compiled kernel at one point: log-prior and
        log-likelihood of the log-probability call, and the prior kernel against
        mc.log_priors.  Returns True when the log-likelihood of the Python implementation
        is finite there."""
        ref_lp, ref_ll = mc._log_priors_likelihood_python(th.copy())
        if self.gp_ext is not None:
            self._compare_gp_input(mc, th, rtol, atol)
        new_lp, new_ll = self.logprob(mc, th)
        for a, b, what, tol in ((ref_lp, new_lp, 'log_prior', rtol),
                                (ref_ll, new_ll, 'log_likelihood', max(rtol, self.rtol_ll))):
            a = float(a)
            b = float(b)
            if np.isfinite(a) or np.isfinite(b):
                if not (np.isfinite(a) and np.isfinite(b)) or abs(a - b) > atol + tol * abs(a):
                    raise Unsupported('validation mismatch in {0}: python {1!r} vs compiled {2!r}'.format(what, a, b))
                if a != b:
                    self._max_rel = max(self._max_rel, abs(a - b) / max(abs(a), 1e-300))
            elif not (a == b or (np.isnan(a) and np.isnan(b))
                      or (self.gp_ext is not None and what == 'log_likelihood' and np.isnan(a) and b == -np.inf)):
                # (a GP term that is not a number rejects the point here, see logprob_batch)
                raise Unsupported('validation mismatch (non-finite) in {0}: {1!r} vs {2!r}'.format(what, a, b))
        if not check_priors:
            return bool(np.isfinite(float(ref_ll)))
        # mc.log_priors returns 0.0 when include_priors is False (all nested-sampling
        # containers); compare the prior itself, independently of that flag
        saved = getattr(mc, 'include_priors', True)
        try:
            mc.include_priors = True
            a = float(mc.log_priors(th.copy()))
        finally:
            mc.include_priors = saved
        b = float(_logprior_kernel(th, self.I, self.F))
        if (np.isfinite(a) or np.isfinite(b)) and not (
                np.isfinite(a) and np.isfinite(b) and abs(a - b) <= atol + rtol * abs(a)):
            raise Unsupported('validation mismatch in log_priors: {0!r} vs {1!r}'.format(a, b))
        return bool(np.isfinite(float(ref_ll)))

    def validate(self, mc, n_random=400, n_finite_min=12, n_near=150, rtol=1e-9, atol=1e-9, verbose=True,
                 seed=20261112):
        """Compare against the original Python implementation; raise Unsupported on mismatch.

        Points: n_random uniform draws in the box of the parameters and 20 near its centre.
        At least n_finite_min of them must have a finite log-likelihood (otherwise only the
        rejections would have been compared): when the first draws do not give that many,
        further points are taken around the finite ones found so far and around the
        starting point of the fit, and without n_finite_min finite points the plan is not
        used.  Then n_near points around the finite ones: a third plain neighbours, a third
        with the eccentricity of one planet moved to either side of the circular-orbit
        branch of the Kepler solver, a third with one parameter exactly on one of its
        bounds."""
        rng = np.random.default_rng(seed)
        lo = np.array(mc.bounds[:, 0], dtype=np.float64)
        hi = np.array(mc.bounds[:, 1], dtype=np.float64)
        width = hi - lo
        self._max_rel = 0.0
        thetas = []
        for i in range(n_random):
            u = rng.random(mc.ndim)
            thetas.append(lo + width * (0.001 + 0.998 * u))
        mid = 0.5 * (lo + hi)
        for i in range(20):
            thetas.append(mid + width * 0.05 * (rng.random(mc.ndim) - 0.5))
        finite = []
        n_checked = 0
        for th in thetas:
            n_checked += 1
            if self._compare(mc, th, rtol, atol):
                finite.append(th)
        if len(finite) < n_finite_min:
            seeds = list(finite)
            start = getattr(mc, 'starting_point', None)
            if start is not None:
                start = np.asarray(start, dtype=np.float64)
                if start.shape == lo.shape and np.all(np.isfinite(start)):
                    seeds.append(start)
            for k in range(20 * n_random):
                if len(finite) >= n_finite_min:
                    break
                if seeds and k % 2 == 0:
                    base = seeds[int(rng.integers(len(seeds)))]
                    th = base + width * 0.02 * rng.standard_normal(mc.ndim)
                    th = np.minimum(np.maximum(th, lo + 1e-6 * width), hi - 1e-6 * width)
                else:
                    th = lo + width * (0.001 + 0.998 * rng.random(mc.ndim))
                n_checked += 1
                if self._compare(mc, th, rtol, atol):
                    finite.append(th)
                    seeds.append(th)
        if len(finite) < n_finite_min:
            raise Unsupported('validation found only {0} points with a finite log-likelihood among {1} '
                              '(at least {2} are needed to check the compiled likelihood)'.format(
                                  len(finite), n_checked, n_finite_min))
        seeds = list(finite)
        for k in range(n_near):
            base = seeds[int(rng.integers(len(seeds)))]
            th = base + width * 0.01 * rng.standard_normal(mc.ndim)
            th = np.minimum(np.maximum(th, lo + 1e-6 * width), hi - 1e-6 * width)
            on_bound = False
            if k % 3 == 1 and self.ecc_theta:
                # |e| < 1e-3 is the circular-orbit branch: well inside it and around its limit
                scale = (3e-4, 3e-2)[(k // 3) % 2]
                for i in self.ecc_theta[int(rng.integers(len(self.ecc_theta)))]:
                    value = scale * (2. * rng.random() - 1.)
                    th[i] = min(max(value, lo[i] + 1e-9 * width[i]), hi[i] - 1e-9 * width[i])
            elif k % 3 == 2:
                i = int(rng.integers(mc.ndim))
                th[i] = (lo[i], hi[i])[int(rng.integers(2))]
                on_bound = True
            n_checked += 1
            # on a bound the log-probability call rejects the point before any prior is
            # evaluated: the priors alone are not compared there (log of zero, ...)
            if self._compare(mc, th, rtol, atol, not on_bound):
                finite.append(th)
        n_fin = len(finite)
        self.validated = (n_checked, n_fin, self._max_rel)
        if verbose:
            print('PyORBIT-fast: validated against the original implementation on {0} points ({1} in-support), '
                  'largest relative difference {2:.1e}'.format(n_checked, n_fin, self._max_rel))
        return True
