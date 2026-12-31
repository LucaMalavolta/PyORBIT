import weakref

import numpy as np
from scipy.special import ndtri as _ndtri

from pyorbit.classes.model_container_nested_priors import ModelContainerNestedPriors, _PRIOR_SPACE_FUNCTIONS
from pyorbit.subroutines.common import nested_sampling_prior_compute


def _fast_enabled():
    try:
        from pyorbit.fast import enabled
        return enabled()
    except Exception:
        return False


# PyORBIT-fast: prior kinds evaluated with the vectorized quantile functions
#   0: scipy.stats.norm.ppf(q, loc, scale)                = ndtri(q)*scale + loc
#   1: scipy.stats.halfnorm.ppf(q, loc, scale)            = ndtri((1+q)/2.0)*scale + loc
#   2: loc - scipy.stats.halfnorm.ppf(q, 0, scale)
_PRIOR_KIND_CODES = {
    'Gaussian': 0,
    'Normal': 0,
    'HalfGaussian': 1,
    'PositiveHalfGaussian': 1,
    'NegativeHalfGaussian': 2,
}


class _DynestyPriorTransform(object):
    """Transform joint Gaussian blocks and vectorize independent priors.

    The independent transform matches the per-dimension reference.

    Built lazily from (priors, spaces) and cached outside the model container
    (never pickled, see _get_prior_transform).

    Independent dimensions are assigned to one of three groups:
      - Uniform:            val*(coeff[1]-coeff[0]) + coeff[0]
      - Gaussian-like:      quantile function evaluated with scipy.special.ndtri
                            (exactly what scipy.stats.norm/halfnorm.ppf do
                            internally for 0 < q < 1), followed by the same space
                            transformation as nested_sampling_prior_compute
      - anything else:      original nested_sampling_prior_compute call
    Gaussian-like points with q outside the open interval (0, 1) (q==0, q==1, NaN,
    out of range) are delegated to the original function as well, so the scipy
    edge-case handling (+-inf, NaN) is reproduced exactly.
    """

    def __init__(self, priors, spaces, joint_plan):
        self.priors_ref = priors
        self.spaces_ref = spaces
        n = len(priors)
        self.n = n
        self.joint_plan = joint_plan

        uni_idx, uni_lo, uni_width = [], [], []
        g_idx, g_code, g_loc, g_scale, g_space = [], [], [], [], []
        other_idx = []

        for i in range(n):
            if i in joint_plan.indices:
                continue
            kind = priors[i][0]
            coeff = priors[i][2]
            space = spaces[i]
            try:
                if kind == 'Uniform':
                    c0 = np.float64(coeff[0])
                    c1 = np.float64(coeff[1])
                    # identical to the original only if the coefficients
                    # are already double precision numbers
                    if not (np.asarray(coeff[0]).dtype == np.float64
                            and np.asarray(coeff[1]).dtype == np.float64):
                        raise TypeError
                    uni_idx.append(i)
                    uni_lo.append(c0)
                    uni_width.append(c1 - c0)
                    continue

                if kind in _PRIOR_KIND_CODES and space in _PRIOR_SPACE_FUNCTIONS:
                    code = _PRIOR_KIND_CODES[kind]
                    loc = np.float64(coeff[0])
                    scale = np.float64(coeff[1])
                    # scipy returns NaN (badvalue) when scale <= 0 or loc is NaN
                    # (for the NegativeHalfGaussian, loc=0 inside halfnorm.ppf);
                    # keep those (pathological) cases on the original path
                    if not (scale > 0) or (code < 2 and not (loc == loc)):
                        raise ValueError
                    g_idx.append(i)
                    g_code.append(code)
                    g_loc.append(loc)
                    g_scale.append(scale)
                    g_space.append(space)
                    continue
            except (TypeError, ValueError, IndexError):
                pass
            other_idx.append(i)

        # Uniform priors are evaluated on the full vector (width=lo=0 for the
        # other dimensions, which are overwritten afterwards): same element-wise
        # operations as the original, without gather/scatter
        self.uni_idx = np.asarray(uni_idx, dtype=np.intp)
        self.uni_lo = np.zeros(n, dtype=np.double)
        self.uni_width = np.zeros(n, dtype=np.double)
        self.uni_lo[self.uni_idx] = uni_lo
        self.uni_width[self.uni_idx] = uni_width
        self.all_uniform = len(uni_idx) == n

        g_code = np.asarray(g_code, dtype=np.int64)
        g_idx = np.asarray(g_idx, dtype=np.intp)
        g_loc = np.asarray(g_loc, dtype=np.double)
        g_scale = np.asarray(g_scale, dtype=np.double)

        self.has_gauss = len(g_idx) > 0
        self.g_idx = g_idx
        # per kind: (cube indices, loc, scale)
        self.g_kinds = []
        for code in (0, 1, 2):
            sel = g_code == code
            if np.any(sel):
                self.g_kinds.append((code, g_idx[sel].copy(), g_loc[sel].copy(), g_scale[sel].copy()))

        # space transformations, grouped by space (cube indices)
        self.g_space_groups = []
        for space in sorted(set(g_space)):
            func = _PRIOR_SPACE_FUNCTIONS[space]
            if func is None:
                continue
            sel = np.asarray([s == space for s in g_space], dtype=bool)
            self.g_space_groups.append((g_idx[sel].copy(), func))

        self.other_idx = other_idx

    def valid_for(self, priors, spaces):
        return priors is self.priors_ref and spaces is self.spaces_ref and len(priors) == self.n

    def __call__(self, cube, priors, spaces):
        cube = np.asarray(cube, dtype=np.double)
        if len(self.uni_idx):
            # new array; NaN*0 is quiet and the unit cube never contains inf
            theta = cube * self.uni_width + self.uni_lo
            if self.all_uniform:
                return theta
        else:
            theta = np.zeros(self.n, dtype=np.double)

        if self.has_gauss:
            # open-interval check; NaN compares False -> original path
            if all(0.0 < x < 1.0 for x in cube[self.g_idx].tolist()):
                for code, idx, loc, scale in self.g_kinds:
                    if code == 0:
                        # scipy.stats.norm.ppf(q, loc, scale)
                        theta[idx] = _ndtri(cube[idx]) * scale + loc
                    elif code == 1:
                        # scipy.stats.halfnorm.ppf(q, loc, scale)
                        theta[idx] = _ndtri((1+cube[idx])/2.0) * scale + loc
                    else:
                        # loc - scipy.stats.halfnorm.ppf(q, 0, scale)
                        theta[idx] = loc - (_ndtri((1+cube[idx])/2.0) * scale + 0)
                for idx, func in self.g_space_groups:
                    theta[idx] = func(theta[idx])
            else:
                for i in self.g_idx:
                    theta[i] = nested_sampling_prior_compute(
                        cube[i], priors[i][0], priors[i][2], spaces[i])

        for i in self.other_idx:
            theta[i] = nested_sampling_prior_compute(
                cube[i], priors[i][0], priors[i][2], spaces[i])

        self.joint_plan.apply(cube, theta)
        return theta


def _dynesty_priors_reference(mc, cube):
    return mc.nested_prior_transform(cube)


# PyORBIT-fast: the precomputed transformations live in a module-level cache keyed
# (weakly) by the model container, so that nothing is added to the pickled object
_PRIOR_TRANSFORM_CACHE = weakref.WeakKeyDictionary()


def _get_prior_transform(mc):
    try:
        transform = _PRIOR_TRANSFORM_CACHE.get(mc, None)
    except TypeError:
        return _DynestyPriorTransform(mc.priors, mc.spaces, mc.joint_prior_plan())
    if transform is None or not transform.valid_for(mc.priors, mc.spaces):
        transform = _DynestyPriorTransform(mc.priors, mc.spaces, mc.joint_prior_plan())
        _PRIOR_TRANSFORM_CACHE[mc] = transform
    return transform


class ModelContainerDynesty(ModelContainerNestedPriors):

    sampler_option_defaults = {
        'periodic': None,
        'reflective': None,
        'ncdim': None,
        'rstate': None,
        'queue_size': None,  # Calculate it from the CPU pool settings.
        'use_pool': None,  # Use the existing PyORBIT pool policy.
        'save_evaluation_history': False,
        'history_filename': None,  # Derive it from checkpoint_file.
        'live_points': None,
    }
    run_option_defaults = {
        'maxiter': None,
        'print_progress': True,
        'print_func': None,
        'save_bounds': True,
    }
    static_run_option_defaults = {
        'logl_max': np.inf,
        'add_live': True,
    }
    dynamic_run_option_defaults = {
        'nlive_init': None,
        'nlive_batch': None,
        'maxiter_init': None,
        'maxcall_init': None,
        'logl_max_init': np.inf,
        'maxiter_batch': None,
        'maxcall_batch': None,
        'maxbatch': None,
        'n_effective': None,
        'wt_kwargs': None,
        'stop_kwargs': None,
        'use_stop': True,
    }

    def __init__(self):
        super(self.__class__, self).__init__()

        # Default values, taken from the PyPolyChord wrapper in PolyChord official distribution, V1.9
        self.include_priors = False
        self.nested_sampling_parameters = {'shutdown_jitter': False,
                                           'nthreads': 16,
                                           'include_priors': False,
                                           'dlogz':0.01,
                                           'pfrac': 0.00,
                                           'sample': 'auto',
                                           'bound': 'multi',
                                           'default': False,
                                           'use_default': False,
                                           'use_threading_pool':True }

        self.output_directory = None

    def has_dynesty_joint_priors(self):
        return bool(self.joint_prior_plan().groups)

    def prepare_dynesty_joint_priors(self, *, resuming, saved_model):
        return self.prepare_joint_prior_checkpoint(
            'Dynesty', resuming=resuming, saved_model=saved_model,
            version_attr='_dynesty_joint_prior_version')

    def dynesty_priors_reference(self, cube):
        """Transform independent priors with the scalar loop and joint priors in blocks."""
        return _dynesty_priors_reference(self, cube)

    def dynesty_priors(self, cube):
        """Transform the unit cube to the sampling coordinates."""
        if not _fast_enabled():
            return _dynesty_priors_reference(self, cube)
        transform = _get_prior_transform(self)
        if len(cube) != transform.n:
            return _dynesty_priors_reference(self, cube)
        return transform(cube, self.priors, self.spaces)

    def dynesty_call(self, theta):

        chi_out = self.nested_log_likelihood(theta)

        """ check for finite log_likelihood"""
        if  np.isnan(chi_out):
            chi_out = -np.inf

        # A plain Python float: a JAX model returns a JAX value, and a worker of
        # a process pool would send it back as such. Reading it starts JAX in the
        # main process, and a pool forked after that deadlocks.
        return float(chi_out)
