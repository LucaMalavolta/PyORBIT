"""The autocorrelation report of emcee fits (results_analysis.print_integrated_ACF) on a saved chain: what it
returns, what it prints and how long it takes, with whichever pyorbit is imported.

    python acf_test.py dump OUT.npz EMCEE_DIR NTHIN [THREADS [MAXSTEPS]]
    python acf_test.py compare REFERENCE.npz OTHER.npz

dump     EMCEE_DIR holds sampler_chain.p and theta_dict.p of a fit (written at every save of pyorbit_emcee);
         THREADS is given to the port (the unmodified code has no such argument); MAXSTEPS keeps only the first
         saved steps (a shorter chain: other branches of the function).
compare  every returned array and the printed text must be EQUAL (not close): prints SAME or DIFFERENT, exit 1.
"""
import contextlib
import inspect
import io
import pickle
import sys
import time

import numpy as np


def dump(out, folder, nthin, threads, maxsteps):
    from pyorbit.subroutines import results_analysis

    chain = pickle.load(open(folder + '/sampler_chain.p', 'rb'))
    theta_dict = pickle.load(open(folder + '/theta_dict.p', 'rb'))
    if maxsteps:
        chain = chain[:, :maxsteps, :]
    kwargs = {}
    if "workers" in inspect.signature(results_analysis.print_integrated_ACF).parameters:
        kwargs["workers"] = threads
    text = io.StringIO()
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(text):
        i_sampler, acf_trace, acf_diff, converged, dict_acf = results_analysis.print_integrated_ACF(
            chain, theta_dict, nthin, **kwargs)
    seconds = time.perf_counter() - t0
    arrays = {'text': np.array(text.getvalue()), 'seconds': np.array(seconds)}
    for name, value in (('i_sampler', i_sampler), ('acf_trace', acf_trace), ('acf_diff', acf_diff),
                        ('converged', converged)):
        if value is not None:
            arrays[name] = np.asarray(value)
    for key in sorted(dict_acf or {}):
        value = dict_acf[key]
        if isinstance(value, dict):
            for sub in sorted(value):
                arrays['dict/{0}/{1}'.format(key, sub)] = np.asarray(value[sub])
        else:
            arrays['dict/{0}'.format(key)] = np.asarray(value)
    np.savez(out, **arrays)
    print('    {0}: chain {1}, {2} worker processes, {3:.1f} s; {4} values of the trace; code {5}'.format(
        out.split('/')[-1], chain.shape, kwargs.get("workers", "no"), seconds,
        0 if acf_trace is None else acf_trace.size, results_analysis.__file__))


def compare(name_a, name_b):
    a, b = np.load(name_a), np.load(name_b)
    different = []
    for key in sorted(set(a.files) | set(b.files)):
        if key == 'seconds':
            continue
        if key not in a.files or key not in b.files:
            different.append(key + ' (missing in one)')
        elif a[key].dtype.kind in 'US' or b[key].dtype.kind in 'US':
            if str(a[key]) != str(b[key]):
                different.append(key)
        elif a[key].shape != b[key].shape or not np.array_equal(a[key], b[key], equal_nan=True):
            worst = ''
            if a[key].shape == b[key].shape:
                with np.errstate(all='ignore'):
                    worst = ' (largest difference {0:.3g})'.format(float(np.nanmax(np.abs(a[key] - b[key]))))
            different.append(key + worst)
    print('    {0} / {1}: {2}; {3:.1f} s / {4:.1f} s'.format(
        name_a.split('/')[-1], name_b.split('/')[-1],
        'SAME ({0} arrays and the printed text, bit for bit)'.format(len(a.files) - 1) if not different
        else 'DIFFERENT: ' + ', '.join(different[:8]), float(a['seconds']), float(b['seconds'])))
    return not different


if __name__ == '__main__':
    if sys.argv[1] == 'dump':
        dump(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 1,
             int(sys.argv[6]) if len(sys.argv) > 6 else 0)
    else:
        sys.exit(0 if compare(sys.argv[2], sys.argv[3]) else 1)
