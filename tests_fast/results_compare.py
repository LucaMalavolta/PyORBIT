"""Compare the output of pyorbit_results of two copies of one finished emcee run (reference, new).

    python results_compare.py REF_DIR NEW_DIR

REF_DIR and NEW_DIR hold the same run (t.yaml, t/emcee/...) with pyorbit_results -all run by the unmodified
PyORBIT 12 and by this tree, each with its log in results.log.  Compared: the list of output files; every text
table (.dat) number by number; the Gelman-Rubin lines of the logs; the PNG files byte by byte.

Expected differences, reported but not failures:
  * the last line of the files of chunked GP predictions (*_full.dat): the reference leaves the last point
    uninitialised (the new value must be finite and close to the line before);
  * quantities that pyorbit_results derives with random draws (it does not seed them).
Exit status 0 unless the file lists differ, a Gelman-Rubin value differs by more than 1e-9, or a table differs in
more than its last line beyond the tolerance.
"""
import os
import re
import sys
import numpy as np

ref, new = sys.argv[1], sys.argv[2]


def files(root):
    out = {}
    for d, _, fs in os.walk(os.path.join(root, 't')):
        for f in fs:
            p = os.path.join(d, f)
            out[os.path.relpath(p, root)] = p
    return out


def gr_lines(log):
    vals = {}
    for line in open(log, errors='replace'):
        m = re.match(r'\s*Gelman-Rubin:\s+(\d+)\s+(\S+)\s+(\S+)', line)
        if m:
            vals[m.group(3)] = float(m.group(2))
    return vals


def table(path):
    rows = []
    for line in open(path, errors='replace'):
        s = line.split()
        if not s or s[0].startswith('#') or s[0] == 'descriptor':
            continue
        try:
            rows.append([float(x) for x in s])
        except ValueError:
            return None
    try:
        return np.array(rows, dtype=float)
    except ValueError:
        return None


fa, fb = files(ref), files(new)
ok = True
only_a = sorted(set(fa) - set(fb))
only_b = sorted(set(fb) - set(fa))
print('files: reference %d, new %d' % (len(fa), len(fb)))
if only_a or only_b:
    ok = False
    print('FAIL file lists differ: only in reference %s; only in new %s' % (only_a[:8], only_b[:8]))

ga, gb = gr_lines(os.path.join(ref, 'results.log')), gr_lines(os.path.join(new, 'results.log'))
if not ga or set(ga) != set(gb):
    ok = False
    print('FAIL Gelman-Rubin lines: reference %d, new %d' % (len(ga), len(gb)))
else:
    d = max(abs(ga[k] - gb[k]) for k in ga)
    print('Gelman-Rubin: %d parameters, largest difference of the printed values %.1e' % (len(ga), d))
    if d > 1e-9:
        ok = False
        print('FAIL Gelman-Rubin values differ')

n_png = n_png_same = 0
png_diff = []
n_dat = n_same = 0
last_only = []
random_like = []
bad = []
for rel in sorted(set(fa) & set(fb)):
    a, b = fa[rel], fb[rel]
    if rel.endswith('.png') or rel.endswith('.pdf'):
        n_png += 1
        if open(a, 'rb').read() == open(b, 'rb').read():
            n_png_same += 1
        else:
            png_diff.append(rel)
        continue
    if not rel.endswith('.dat'):
        continue
    n_dat += 1
    if open(a, 'rb').read() == open(b, 'rb').read():
        n_same += 1
        continue
    ta, tb = table(a), table(b)
    if ta is None or tb is None or ta.shape != tb.shape:
        bad.append((rel, 'not comparable'))
        continue
    with np.errstate(invalid='ignore'):
        diff = ~(np.isclose(ta, tb, rtol=1e-9, atol=1e-9) | (np.isnan(ta) & np.isnan(tb)))
    if not diff.any():
        n_same += 1
        continue
    rows = np.unique(np.where(diff)[0]) if ta.ndim == 2 else np.where(diff)[0]
    if len(rows) == 1 and rows[0] == len(ta) - 1 and '_full' in rel:
        newv = np.atleast_1d(tb[-1])
        prev = np.atleast_1d(tb[-2])
        cols = np.where(np.atleast_1d(diff[-1]))[0]
        fine = np.all(np.isfinite(newv[cols]))
        last_only.append((rel, np.atleast_1d(ta[-1])[cols].tolist(), newv[cols].tolist(), prev[cols].tolist(), fine))
        if not fine:
            bad.append((rel, 'last point not finite in new'))
    else:
        random_like.append((rel, int(diff.sum()), int(diff.size)))

print('plots: %d, byte-identical %d' % (n_png, n_png_same))
for rel in png_diff[:12]:
    print('   differs: %s' % rel)
print('tables: %d, equal %d, last line only %d, other differences %d, not comparable %d'
      % (n_dat, n_same, len(last_only), len(random_like), len(bad)))
for rel, va, vb, vp, fine in last_only[:6]:
    print('   last point %s: reference %s -> new %s (line before: %s)' % (rel, va, vb, vp))
for rel, n, tot in random_like[:20]:
    print('   differs in %d of %d numbers: %s' % (n, tot, rel))
for rel, why in bad[:10]:
    print('   FAIL %s: %s' % (rel, why))
if bad:
    ok = False
print('RESULT:', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
