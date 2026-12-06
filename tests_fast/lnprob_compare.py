"""Compare two outputs of lnprob_dump.py (same THETAS): reference against this tree.

    python lnprob_compare.py REF_PREFIX NEW_PREFIX [--rtol 1e-10]

Exit status 0 when the pattern of finite / -inf / nan values is identical and all finite values agree within
rtol * max(1, |value|).
"""
import sys
import json
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('ref')
ap.add_argument('new')
ap.add_argument('--rtol', type=float, default=1e-10)
args = ap.parse_args()
a = np.load(args.ref + '_vals.npy')
b = np.load(args.new + '_vals.npy')
ia = json.load(open(args.ref + '_info.json'))
ib = json.load(open(args.new + '_info.json'))
print('reference: %s' % ia['pyorbit_dir'])
print('new:       %s (compiled plan in use: %s)' % (ib['pyorbit_dir'], ib.get('fast_plan')))
if a.shape != b.shape:
    print('FAIL: shapes differ', a.shape, b.shape)
    sys.exit(1)
ok = True
for k, what in enumerate(('log_prior', 'log_likelihood')):
    x, y = a[:, k], b[:, k]
    fa, fb = np.isfinite(x), np.isfinite(y)
    pattern = np.array_equal(fa, fb) and np.array_equal(np.isnan(x), np.isnan(y)) and np.array_equal(x[~fa & ~np.isnan(x)], y[~fb & ~np.isnan(y)])
    both = fa & fb
    d = np.abs(x[both] - y[both])
    rel = d / np.maximum(1.0, np.abs(x[both]))
    good = pattern and (rel.size == 0 or rel.max() <= args.rtol)
    ok = ok and good
    print('%-15s %s  finite %d of %d, same pattern %s, max |diff| %.3e, max rel %.3e, bitwise equal %d of %d'
          % (what, 'ok  ' if good else 'FAIL', both.sum(), len(x), pattern, d.max() if d.size else 0.0,
             rel.max() if rel.size else 0.0, int((x[both] == y[both]).sum()), int(both.sum())))
    if not pattern:
        bad = np.where(fa != fb)[0][:10]
        print('   rows with a different finite pattern:', bad, x[bad], y[bad])
for key in ('us_per_call',):
    if key in ia and key in ib:
        print('time per call: reference %.1f us, new %.1f us (x%.2f)' % (ia[key], ib[key], ia[key] / ib[key]))
print('RESULT:', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
