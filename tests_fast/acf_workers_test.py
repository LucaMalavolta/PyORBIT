"""Number of processes pyorbit_emcee gives to the autocorrelation report of a save (_acf_workers).

    python acf_workers_test.py SPLEAF.yaml TINYGP.yaml          (compute node; with this tree on PYTHONPATH)

Worker processes are forked only from a process in which JAX does not compute.  Checked with the two kinds of model:
  - an S+LEAF model built, compiled and evaluated as the emcee driver does: JAX is imported by PyORBIT but has
    started nothing, so the report of a fit on N threads gets N worker processes;
  - a tinygp model built and evaluated: JAX has computed, so the report runs in the one process.
Prints one line per check and "ACF WORKERS: PASS" or "ACF WORKERS: FAIL"; exit status 0 on PASS.
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lnprob_dump import build_mc                                    # noqa: E402
from pyorbit.samplers import pyorbit_emcee                           # noqa: E402

failed = 0


def check(text, condition):
    global failed
    failed += not condition
    print('%s %s' % ('ok  ' if condition else 'BAD ', text))


def state():
    bridge = sys.modules.get('jax._src.xla_bridge')
    try:
        started = bridge.backends_are_initialized() if bridge is not None else False
    except Exception as error:
        started = 'cannot be asked (%s)' % type(error).__name__
    return 'JAX imported: %s, back-end started: %s' % ('jax' in sys.modules, started)


def evaluate(mc):
    """one finite evaluation of the log-probability at the centre of the boundaries (or wherever it is finite)"""
    bounds = np.asarray(mc.bounds, dtype=np.float64)
    rng = np.random.default_rng(1)
    theta = 0.5 * (bounds[:, 0] + bounds[:, 1])
    for _ in range(200):
        lp, ll = mc.log_priors_likelihood(theta)
        if np.isfinite(lp) and np.isfinite(ll):
            return True
        theta = bounds[:, 0] + rng.random(len(bounds)) * (bounds[:, 1] - bounds[:, 0])
    return False


spleaf, tinygp = sys.argv[1:3]
print('     after importing the emcee driver: ' + state())

mc, _ = build_mc(spleaf)
compiled = bool(mc.fast_setup(verbose=False))
finite = evaluate(mc)
print('     after building and evaluating the S+LEAF model: ' + state())
check('S+LEAF model: compiled likelihood built (%s), a finite value found (%s)' % (compiled, finite), compiled and finite)
n = pyorbit_emcee._acf_workers(4, mc)
check('S+LEAF model: 4 worker processes for 4 threads (got %d)' % n, n == 4)

mc, _ = build_mc(tinygp)
finite = evaluate(mc)
print('     after building and evaluating the tinygp model: ' + state())
n = pyorbit_emcee._acf_workers(4, mc)
check('tinygp model: a finite value found (%s); the report stays in one process (got %d)' % (finite, n),
      finite and n == 1)

print('ACF WORKERS: %s' % ('FAIL' if failed else 'PASS'))
sys.exit(1 if failed else 0)
