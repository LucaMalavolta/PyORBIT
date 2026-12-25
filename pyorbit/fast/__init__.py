"""
pyorbit.fast -- compiled (numba) fast path for PyORBIT log-probability evaluations.

Public API (used by the model containers and the sampler drivers):

    enabled(mc=None)                  -> bool   (environment and optional model setting)
    setup(mc, verbose=True)           -> bool   build + validate a compiled plan, stored in mc._fast_plan
    logprob(mc, theta)                -> (log_priors, log_likelihood)  for one theta
    logprob_batch(mc, thetas, include_priors=True)
                                      -> (log_priors[n], log_likelihood[n])  (multi-threaded when possible)

If the configuration contains anything the compiled path does not support, setup() returns
False and every function transparently falls back to the original pure-Python implementation.
"""
import os
import numpy as np

__all__ = ['enabled', 'env_flag', 'import_kepler', 'setup', 'batched_gp_candidate', 'logprob', 'logprob_batch',
           'log_priors_batch', 'set_num_threads']


_FALSE = ('0', 'false', 'no', 'off', 'n', 'f')
_TRUE = ('1', 'true', 'yes', 'on', 'y', 't')


def env_flag(name, default):
    """Boolean environment switch, case-insensitive: 0/false/no/off -> False,
    1/true/yes/on -> True, unset or empty -> default (anything else -> default)."""
    v = os.environ.get(name, None)
    if v is None:
        return default
    v = v.strip().lower()
    if v in _FALSE:
        return False
    if v in _TRUE:
        return True
    return default


def enabled(mc=None):
    return getattr(mc, 'fast_likelihood', True) and env_flag('PYORBIT_FAST', True)


_compiler = None
_kepler = None
_cache_dir = None


def _numba_cache_dir():
    """numba on-disk cache directory keyed by a hash of ALL pyorbit/fast sources, of the
    constants the kernels freeze (pyorbit/subroutines/constants.py) and of the numba/numpy
    versions.  numba only checks the timestamp of the file in which a cached function is
    defined, so a cached kernel that inlines functions from sibling modules could silently go
    stale (and even segfault) after one of those modules changes; keying the directory on the
    content of every source file makes that impossible.  If the default location (or
    PYORBIT_FAST_CACHE_DIR) is not writable, a per-user directory is used instead."""
    global _cache_dir
    if _cache_dir is not None:
        return _cache_dir
    import hashlib
    from importlib.metadata import PackageNotFoundError, version
    import tempfile
    import numba
    here = os.path.dirname(os.path.abspath(__file__))
    h = hashlib.sha1()
    files = [os.path.join(here, fn) for fn in sorted(os.listdir(here)) if fn.endswith('.py')]
    files.append(os.path.join(os.path.dirname(here), 'subroutines', 'constants.py'))
    # the Kepler kernels freeze the tolerance and the iteration limit of kepler_exo.py
    files.append(os.path.join(os.path.dirname(here), 'subroutines', 'kepler_exo.py'))
    for fn in files:
        h.update(os.path.basename(fn).encode())
        with open(fn, 'rb') as f:
            h.update(f.read())
    h.update(numba.__version__.encode())
    h.update(np.__version__.encode())
    # The RoadRunner kernel calls compiled PyTransit and meepmeep functions.
    for dependency in ('PyTransit', 'meepmeep'):
        h.update(dependency.encode())
        try:
            h.update(version(dependency).encode())
        except PackageNotFoundError:
            pass
    key = h.hexdigest()[:16]
    candidates = []
    if os.environ.get('PYORBIT_FAST_CACHE_DIR'):
        candidates.append(os.environ['PYORBIT_FAST_CACHE_DIR'])
    candidates.append(os.path.join(os.path.dirname(os.path.dirname(here)), '.numba_cache'))
    candidates.append(os.path.join(os.path.expanduser('~'), '.cache', 'pyorbit_fast'))
    candidates.append(os.path.join(tempfile.gettempdir(), 'pyorbit_fast_{0}'.format(os.getuid())))
    for base in candidates:
        d = os.path.join(base, key)
        try:
            os.makedirs(d, exist_ok=True)
            with tempfile.TemporaryFile(dir=d):
                pass
            _cache_dir = d
            return d
        except OSError:
            continue
    _cache_dir = ''
    return _cache_dir


def _import_with_cache(modname):
    """Import a pyorbit.fast submodule with numba.config.CACHE_DIR pointing to the
    hash-keyed directory (the cache locator is chosen when @njit decorators run)."""
    import importlib
    import sys
    if modname in sys.modules:
        return sys.modules[modname]
    import numba
    d = _numba_cache_dir()
    old = numba.config.CACHE_DIR
    try:
        if d:
            numba.config.CACHE_DIR = d
        return importlib.import_module(modname)
    finally:
        numba.config.CACHE_DIR = old


def import_kepler():
    """pyorbit.fast.kepler, imported through the hash-keyed numba cache."""
    global _kepler
    if _kepler is None:
        _kepler = _import_with_cache('pyorbit.fast.kepler')
    return _kepler


def _import_compiler():
    global _compiler
    if _compiler is None:
        import_kepler()
        _import_with_cache('pyorbit.fast.spleaf_esp')
        _compiler = _import_with_cache('pyorbit.fast.compiler')
    return _compiler


# plans validated in this process (inherited by forked workers), keyed by fingerprint:
# copies of a model container that are pickled/unpickled (e.g. sent to pool workers)
# re-attach the already validated plan instead of rebuilding and re-validating it
_PLANS = {}


def attach_known_plan(mc, fingerprint):
    plan = _PLANS.get(fingerprint, None)
    if plan is not None and enabled(mc):
        mc._fast_plan = plan
        mc._fast_tried = True
        return True
    return False


def setup(mc, verbose=True, validate=True, batched_gp=False):
    """Build (once) the compiled plan for this model container. Returns True if available."""
    if not enabled(mc):
        mc._fast_plan = None
        mc._fast_tried = True
        if verbose and not getattr(mc, 'fast_likelihood', True):
            print('PyORBIT-fast: compiled likelihood disabled by parameters.fast_likelihood')
        return False
    if getattr(mc, '_fast_tried', False):
        return getattr(mc, '_fast_plan', None) is not None
    mc._fast_tried = True
    mc._fast_plan = None
    try:
        build_plan = _import_compiler().build_plan
    except ImportError as exc:
        if verbose:
            print('PyORBIT-fast: compiled likelihood NOT available ({0})'.format(exc))
        return False
    try:
        plan = build_plan(mc, verbose=False, validate=False, batched_gp=batched_gp)
        known = _PLANS.get(plan.fingerprint, None)
        if known is not None:
            plan = known
        else:
            if validate:
                plan.validate(mc, verbose=verbose)
            if verbose:
                print(plan.description)
            if validate:
                _PLANS[plan.fingerprint] = plan
    except Exception as exc:  # unsupported configuration or failed validation
        if verbose:
            print('PyORBIT-fast: compiled likelihood NOT used ({0})'.format(exc))
        plan = None
    mc._fast_plan = plan
    return plan is not None


def batched_gp_candidate(mc):
    """True when the GP model of this container is the tinygp one whose likelihood term
    can be evaluated for a whole batch in one JAX call (setup(..., batched_gp=True))."""
    if not enabled(mc):
        return False
    try:
        return _import_compiler().batched_gp_model(mc) is not None
    except Exception:
        return False


def _plan(mc):
    plan = getattr(mc, '_fast_plan', None)
    if plan is None and not getattr(mc, '_fast_tried', False):
        setup(mc, verbose=False)
        plan = getattr(mc, '_fast_plan', None)
    return plan


def logprob(mc, theta):
    plan = _plan(mc)
    if plan is None:
        return mc._log_priors_likelihood_python(theta)
    return plan.logprob(mc, theta)


def _check_thetas(mc, thetas):
    thetas = np.ascontiguousarray(np.atleast_2d(thetas), dtype=np.double)
    if thetas.ndim != 2 or thetas.shape[1] != mc.ndim:
        raise ValueError('PyORBIT-fast: expected thetas of shape (n, {0}), got {1}'.format(mc.ndim, thetas.shape))
    return thetas


def logprob_batch(mc, thetas, include_priors=True):
    thetas = _check_thetas(mc, thetas)
    plan = _plan(mc)
    if plan is None:
        out = np.array([mc._log_priors_likelihood_python(th) for th in thetas], dtype=np.double)
        lp, ll = out[:, 0].copy(), out[:, 1].copy()
    else:
        lp, ll = plan.logprob_batch(mc, thetas)
    if not include_priors:
        lp = np.where(np.isfinite(lp), 0.0, lp)
    return lp, ll


def log_priors_batch(mc, thetas):
    """ModelContainer.log_priors of many parameter vectors in one threaded call."""
    thetas = _check_thetas(mc, thetas)
    if not getattr(mc, 'include_priors', True):
        return np.zeros(thetas.shape[0])
    plan = _plan(mc)
    if plan is None:
        return np.array([mc.log_priors(th) for th in thetas], dtype=np.double)
    return plan.log_priors_batch(mc, thetas)


def set_num_threads(n):
    """Set the number of threads used by logprob_batch (numba parallel layer)."""
    try:
        import numba
        n = int(max(1, min(n, numba.config.NUMBA_NUM_THREADS)))
        numba.set_num_threads(n)
        return n
    except Exception:
        return 1
