"""Compare the results of two Nautilus runs (directories that contain results.p and
checkpoint.hdf5). Prints one line: IDENTICAL when the stored points, their likelihoods and
weights and log Z are equal bit for bit, otherwise DIFFERENT with what differs; the line also
gives log Z, the effective sample size and the number of likelihood calls of both runs.

    python nautilus_compare.py DIR_A DIR_B
"""
import os
import pickle
import sys

import h5py
import numpy as np


def load(directory):
    with open(os.path.join(directory, 'results.p'), 'rb') as fstream:
        results = pickle.load(fstream)
    with h5py.File(os.path.join(directory, 'checkpoint.hdf5'), 'r') as fstream:
        attrs = fstream['sampler'].attrs
        results['_n_like'] = int(attrs['n_like'])
        results['_n_bounds'] = int(len(attrs['shell_n']))
        results['_n_batch'] = int(attrs['n_batch'])
    return results


a, b = load(sys.argv[1]), load(sys.argv[2])
different = []
for key in ('unweighted_points', 'unweighted_log_w', 'unweighted_log_l'):
    x, y = np.asarray(a[key]), np.asarray(b[key])
    if x.shape != y.shape:
        different.append('{0}: shapes {1} and {2}'.format(key, x.shape, y.shape))
    elif not np.array_equal(x, y):
        # -inf in both runs is the same value; the difference is taken where both are finite
        both = np.isfinite(x) & np.isfinite(y)
        if not np.array_equal(np.isfinite(x), np.isfinite(y)):
            different.append('{0}: not finite at different places'.format(key))
        elif np.array_equal(x[both], y[both]):
            continue
        else:
            different.append('{0}: largest difference {1:.3g}'.format(key, float(np.max(np.abs(x[both] - y[both])))))
for key in ('log_z', 'unweighted_log_z', 'effective_sample_size', '_n_like', '_n_bounds'):
    if a[key] != b[key]:
        different.append('{0}: {1!r} and {2!r}'.format(key, a[key], b[key]))
for name in a['points']:
    if name not in b['points'] or not np.array_equal(a['points'][name], b['points'][name]):
        different.append('equal-weight sample differs')
        break

summary = 'log Z {0:.4f} / {1:.4f}, N_eff {2:.0f} / {3:.0f}, calls {4} / {5}, bounds {6} / {7}, batch {8} / {9}'.format(
    a['log_z'], b['log_z'], a['effective_sample_size'], b['effective_sample_size'], a['_n_like'], b['_n_like'],
    a['_n_bounds'], b['_n_bounds'], a['_n_batch'], b['_n_batch'])
if different:
    print('DIFFERENT ({0}); {1}'.format('; '.join(different[:4]), summary))
else:
    print('IDENTICAL; ' + summary)
