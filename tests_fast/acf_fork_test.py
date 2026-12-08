"""The autocorrelation report on worker processes, forked from a process that uses the compiled likelihood on
threads (what pyorbit_emcee does at every save), and the compiled likelihood afterwards.

    python acf_fork_test.py FIT.yaml EMCEE_DIR NTHIN REFERENCE.npz

FIT.yaml       a configuration whose model has a compiled likelihood
EMCEE_DIR      a saved chain of that model, long enough for the convergence table
REFERENCE.npz  `acf_test.py dump` of the unmodified PyORBIT 12 for that chain
Steps: likelihood of the last walker positions on 4 threads; the report with 4 worker processes; the same
likelihood again.  PASS if the report is the reference (arrays and printed text, bit for bit) and the two
likelihood evaluations are equal.
"""
import contextlib
import io
import os
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lnprob_dump import build_mc

yaml_file, folder, nthin, reference = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
mc, config_in = build_mc(yaml_file)
if not mc.fast_setup(verbose=False):
    print('    no compiled likelihood for this model: nothing tested')
    print('FAIL')
    sys.exit(1)
from pyorbit import fast as pyorbit_fast
from pyorbit.subroutines import results_analysis

threads = pyorbit_fast.set_num_threads(4)
chain = pickle.load(open(folder + '/sampler_chain.p', 'rb'))
theta_dict = pickle.load(open(folder + '/theta_dict.p', 'rb'))
thetas = np.ascontiguousarray(chain[:, -1, :])
before = mc.fast_logprob_batch(thetas)
text = io.StringIO()
t0 = time.perf_counter()
with contextlib.redirect_stdout(text):
    i_sampler, acf_trace, acf_diff, converged, dict_acf = results_analysis.print_integrated_ACF(
        chain, theta_dict, nthin, workers=4)
seconds = time.perf_counter() - t0
after = mc.fast_logprob_batch(thetas)

ref = np.load(reference)
same_report = (acf_trace is not None and 'acf_trace' in ref.files
               and str(ref['text']) == text.getvalue()
               and np.array_equal(ref['i_sampler'], i_sampler)
               and np.array_equal(ref['acf_trace'], acf_trace)
               and np.array_equal(ref['acf_diff'], acf_diff, equal_nan=True)
               and np.array_equal(ref['converged'], converged))
same_likelihood = all(np.array_equal(a, b, equal_nan=True) for a, b in zip(before, after))
finite = int(np.sum(np.isfinite(before[1])))
print('    likelihood of {0} walkers on {1} threads ({2} finite), report with 4 worker processes in {3:.1f} s '
      '({4} values of the trace): report {5}; likelihood after the fork {6}'.format(
          len(thetas), threads, finite, seconds, 0 if acf_trace is None else acf_trace.size,
          'SAME as the unmodified code (arrays and text)' if same_report else 'DIFFERENT from the unmodified code',
          'equal to before' if same_likelihood else 'DIFFERENT'))
ok = same_report and same_likelihood and finite > 0
print('PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
