"""Check a finished emcee run against the log-probability of the PyORBIT that runs this script.

    python emcee_chain_check.py FIT.yaml            (in the directory of the run)

Meant to be run with the UNMODIFIED PyORBIT 12 on a chain sampled by this tree: the stored ln-probability and
ln-prior of every walker at the first, a middle and the last stored step are compared with the values that the
Python implementation gives at the stored positions.  This covers the whole path of the vectorized evaluation
(compiled likelihood, batch on threads, order of the walkers, the ln-prior blobs, save and reload).
"""
import os
import sys
import numpy as np

from pyorbit.subroutines.input_parser import yaml_parser
from pyorbit.subroutines.io_subroutines import emcee_load_from_cpickle
import pyorbit.common.gpu_backend as gpu_backend
import pyorbit

config_in = yaml_parser(sys.argv[1])
gpu_backend.initialize(config_in.get('parameters', {}))
out = emcee_load_from_cpickle('./' + config_in['output'] + '/emcee/')
mc, chain, lnprob, lnprior = out[0], out[4], out[5], out[8]
mc.model_setup()
mc.initialize_logchi2()
if lnprior is not None:
    lnprior = np.asarray(lnprior, dtype=float)
    if lnprior.shape != lnprob.shape and lnprior.T.shape == lnprob.shape:
        lnprior = lnprior.T
nwalkers, nsaved, ndim = chain.shape
steps = sorted(set([0, nsaved // 2, nsaved - 1]))
worst = 0.0
bad = 0
n = 0
for s in steps:
    for w in range(nwalkers):
        lp, ll = mc.log_priors_likelihood(chain[w, s, :])
        lp, ll = float(lp), float(ll)
        n += 1
        pairs = [(lp + ll, float(lnprob[w, s]))]
        if lnprior is not None and lnprior.shape == lnprob.shape:
            pairs.append((lp, float(lnprior[w, s])))
        for a, b in pairs:
            if np.isfinite(a) and np.isfinite(b):
                rel = abs(a - b) / max(1.0, abs(a))
                worst = max(worst, rel)
                if rel > 1e-9:
                    bad += 1
            elif not (a == b):
                bad += 1
print('pyorbit used for the check: %s' % os.path.dirname(pyorbit.__file__))
print('chain %s, checked %d positions (steps %s), ln-prior chain %s' % (
    chain.shape, n, steps, 'compared' if (lnprior is not None and lnprior.shape == lnprob.shape) else 'NOT available'))
print('largest relative difference %.2e, values out of tolerance %d' % (worst, bad))
ok = bad == 0 and lnprior is not None and lnprior.shape == lnprob.shape
print('RESULT:', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
