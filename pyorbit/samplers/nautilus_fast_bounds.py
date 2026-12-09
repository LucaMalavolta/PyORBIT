"""nautilus_fast_bounds.py - the parts of nautilus-sampler 1.0.6 bound building and bookkeeping that are NOT
network training, made cheaper WITHOUT changing any result.

Self-contained: needs numpy, scipy, scikit-learn, threadpoolctl and nautilus 1.0.6 only (no numba, no pyorbit).
Nothing in site-packages is edited: `install()` replaces attributes of the imported nautilus modules in this
process (do it BEFORE the sampler pool is created, the workers are forked and inherit it), `uninstall()` puts the
upstream objects back. For bound_bench.py the same replacements are offered as variants (FAST, FAST_SERIAL, ...).

What is replaced, and why the result is the same (the test is test_fast_nonnn.py / e2e_run.py, not this text):

 1. contains()  (Ellipsoid, UnitCubeEllipsoidMixture, Union, NeuralBound, NautilusBound)
    Upstream evaluates |B_inv (x - c)|^2 < 1 with np.einsum for every point it is given, every stored point of
    every shell included, and runs every sklearn network (with input validation) on every point inside the
    ellipsoid. Here the OUTPUT IS THE SAME BOOLEAN MASK, obtained by screening:
      - a bounding box of the ellipsoid (with a margin that covers the rounding of the upstream formula) removes
        most stored points with a few comparisons;
      - the quadratic form of the survivors is computed with BLAS together with a rigorous bound of its rounding
        error; only points whose value is closer to 1 than that bound are re-evaluated with the upstream code;
      - the networks are evaluated with a plain forward pass (optionally float32 first); a point is decided only
        if its score is further from the threshold than a margin that covers the difference to upstream's value,
        otherwise the upstream function is called on the upstream batch.
    The neural part is evaluated only for points inside the outer union (upstream ANDs the two masks).
 2. minimum_volume_enclosing_ellipsoid: same iteration, same arithmetic for everything that enters the result
    (python list comprehension -> broadcasting, O(n) temporary per rank-1 update -> in place), and a cache of the
    last results keyed by the content of the input (upstream computes the ellipsoid of the live points three
    times per bound).
 3. UnitCubeEllipsoidMixture.compute: the trial projections that upstream evaluates for EVERY dimension only
    decide WHICH dimension to drop (np.argmin). The candidates are found with a closed form (one matrix product),
    and upstream's own expression is evaluated only for those that can be the minimum.
 4. NautilusBound.compute: same calls, same order of random numbers, but the neural part (waiting for the pool
    that trains the networks) runs in a thread while the main thread builds the outer union; with SPECULATE the
    training starts before the split attempt of the first union, and is redone if that split succeeds.
 5. Sampler.add_bound: one argsort instead of three sorts, no sorted copy of all points (only the rows that are
    used are gathered, in the same order), per-shell containment tests with the screening of 1., shells that
    lose no point are not copied.
 6. Sampler.sample_shell: later bounds are tested only on the points still in the shell (and the loop stops when
    none is left); shell_association is skipped when no transfer candidate is left and walks down only as far as
    the lowest shell that still has candidates; the loop over shells visits only shells that can match.

Not bit-identical by construction, hence not here: anything that changes a random draw, a float that is stored,
or the training.  STATS counts how often the slow exact paths were needed.
"""
from __future__ import print_function

import hashlib
import json
import os
import threading
import time

import numpy as np
from scipy.special import logsumexp
from scipy.stats import multivariate_normal
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits

import nautilus.bounds.basic as _basic
import nautilus
import nautilus.bounds.nautilus as _nbound
import nautilus.bounds.neural as _neural
import nautilus.bounds.union as _union
import nautilus.sampler as _sampler

VERSION = 4
# The version the replacements were written against. Against 1.0.5 (VERSION 3, PyORBIT-fast for PyORBIT 11):
# bounds/basic.py, bounds/union.py, neural.py and NeuralBound are byte-identical; NautilusBound moved to
# bounds/nautilus.py and got periodic parameters (attribute `shift`, argument `periodic`); Sampler.add_bound passes
# `periodic`; Sampler.sample_shell and shell_association are unchanged. Periodic parameters are sent upstream.
SUPPORTED_NAUTILUS = ('1.0.6', )
EPS = float(np.finfo(float).eps)

# ---- settings (module globals; set them before install() / before the pool is forked)
THREADS = True        # 4.: neural part in a thread while the main thread builds the outer union
SPECULATE = True      # 4.: start the training before the split attempt of the first union (True, False, 'auto')
SPEC_RATIO = 0.05     # 4.: 'auto' speculates while the last split attempt took >= SPEC_RATIO x the last training
USE_F32 = False       # 1.: float32 first pass of the networks (decisions stay exact through the margin TAU32)
TAU32 = 5e-3          # a float32 score is trusted only if it is further than this from the threshold
N_BOX = 2048          # from this many points on, the bounding-box prefilter is used
N_CAND_TOL = 100.0    # 3.: safety factor on the observed error of the closed form
CHECK = os.environ.get('NONNN_CHECK', '0') == '1'      # paranoid mode: also run upstream and compare (slow)
FORCE_WASTE = os.environ.get('NONNN_FORCE_WASTE', '0') == '1'   # test only: every speculation is thrown away
TIMES_FILE = os.environ.get('NONNN_TIMES_FILE', '')    # if set: one JSON line of stage times per bound

STATS = {}
LAST_TIMES = {}
_LAST = {'n_neural': 1, 'split_s': None, 'train_s': None}


def _count(key, n=1):
    STATS[key] = STATS.get(key, 0) + n


def _speculate():
    """Whether to start the training before the split attempt of the first union (only asked when the last bound
    had one neural ellipsoid). The training does not draw from the random generator, so a kept speculation gives
    the same numbers; a wasted one (the first union does split) costs one training thrown away. 'auto' (2026-12-09):
    speculate while the split attempt of the last bound took at least SPEC_RATIO times its training, i.e. while
    the gain (one split attempt per bound, off the critical path) outweighs the expected loss (one training each
    time the first union really splits: at most 3 of 198 bounds in the audits of NOTES.md). Early in a fit the
    trainings take seconds and the split attempts a few seconds; late in long fits the trainings take minutes.
    Without a measurement (the first bound built in this process, e.g. right after a restart) 'auto' does not
    speculate: that costs one split attempt, and the next bound is decided from measured times."""
    if SPECULATE == 'auto':
        split_s, train_s = _LAST.get('split_s'), _LAST.get('train_s')
        return split_s is not None and train_s is not None and split_s >= SPEC_RATIO * train_s
    return bool(SPECULATE)


def reset_stats():
    STATS.clear()


def _raw(owner, name):
    obj = vars(owner)[name]
    return obj.__func__ if isinstance(obj, (classmethod, staticmethod)) else obj


# the upstream objects, taken when this module is imported (import it before anything else patches nautilus)
ORIG = {
    'mvee': _basic.minimum_volume_enclosing_ellipsoid,
    'invert': _basic.invert_symmetric_positive_semidefinite_matrix,
    'Ellipsoid.compute': _raw(_basic.Ellipsoid, 'compute'),
    'Ellipsoid.contains': _raw(_basic.Ellipsoid, 'contains'),
    'Ellipsoid.transform': _raw(_basic.Ellipsoid, 'transform'),
    'Mixture.compute': _raw(_basic.UnitCubeEllipsoidMixture, 'compute'),
    'Mixture.contains': _raw(_basic.UnitCubeEllipsoidMixture, 'contains'),
    'Union.compute': _raw(_union.Union, 'compute'),
    'Union.contains': _raw(_union.Union, 'contains'),
    'Union.split': _raw(_union.Union, 'split'),
    'Union.trim': _raw(_union.Union, 'trim'),
    'Union.sample': _raw(_union.Union, 'sample'),
    'ellipsoids_overlap': _union.ellipsoids_overlap,
    'GaussianMixture.fit': GaussianMixture.fit,
    'NeuralBound.contains': _raw(_neural.NeuralBound, 'contains'),
    'NautilusBound.contains': _raw(_nbound.NautilusBound, 'contains'),
    'NautilusBound.compute': _raw(_nbound.NautilusBound, 'compute'),
    'Sampler.add_bound': _raw(_sampler.Sampler, 'add_bound'),
    'Sampler.sample_shell': _raw(_sampler.Sampler, 'sample_shell'),
    'Sampler.shell_association': _raw(_sampler.Sampler, 'shell_association'),
}


def _is_points(points):
    return isinstance(points, np.ndarray) and points.ndim == 2 and points.dtype == np.float64


# =============================================================================================================
# 2. minimum-volume enclosing ellipsoid
# =============================================================================================================
_MVEE_CACHE = []          # [(key, c, A, A_inv)], most recent last
_MVEE_CACHE_SIZE = 6
_MVEE_LOCK = threading.Lock()


def mvee_core(points, n_max=100, n_batch=20):
    """nautilus.bounds.basic.minimum_volume_enclosing_ellipsoid with the same arithmetic (bit-identical output)"""
    n_points, n_dim = points.shape
    invert = ORIG['invert']
    q = np.append(points, np.ones(shape=(n_points, 1)), axis=1)
    u = np.repeat(1.0 / n_points, n_points)
    # upstream: np.array([np.outer(q_i, q_i) for q_i in q]) - the same products, without the python loop
    # upstream's array is C-ordered whatever the layout of `points` (a column selection points[:, mask] is
    # Fortran-ordered, and np.append keeps that): the order of summation of the einsum below depends on it
    q_c = np.ascontiguousarray(q)
    q_outer = np.ascontiguousarray(q_c[:, :, np.newaxis] * q_c[:, np.newaxis, :])
    d1 = n_dim + 1

    for i in range(n_max):
        if i % 1000 == 0:
            v = np.einsum('ji,j,jk', q, u, q)
            v_inv = invert(v)
        g_all = np.einsum('ijk,jk', q_outer, v_inv)
        first = True
        for j in np.argsort(g_all)[-n_batch:][::-1]:
            if first:
                g = g_all[j]
                first = False
            else:
                g = np.einsum('jk,jk', q_outer[j], v_inv)
            if g < d1:
                continue
            a = (g - d1) / (d1 * (g - 1))
            v = v * (1 - a) + a * q_outer[j]
            v_inv = invert(v)
            # upstream: u = u * (1 - a) + a * (np.arange(n_points) == j); the same values: u_i (1 - a) + 0 and
            # u_j (1 - a) + a (a >= 0 here, so no signed zero can differ)
            u *= (1 - a)
            u[j] += a

    c = np.atleast_1d(np.average(points, weights=u, axis=0))
    A_inv = np.atleast_2d(np.cov(points, aweights=u, rowvar=False, bias=True))
    A = np.linalg.inv(A_inv)

    scale = np.amax(np.einsum('...i,ij,...j', points - c, A, points - c))
    A /= scale
    A_inv *= scale

    return c, A, A_inv


def mvee(points, n_max=100, n_batch=20):
    """replacement of nautilus.bounds.basic.minimum_volume_enclosing_ellipsoid: mvee_core + a content-keyed cache"""
    if not _is_points(points) or points.shape[0] < 2:
        return ORIG['mvee'](points, n_max=n_max, n_batch=n_batch)
    # the memory layout is part of the key: the last steps (np.average, np.cov, einsum) sum in an order that
    # depends on it, so only a result computed from the same layout is bit-identical
    key = (points.shape, points.strides, bool(points.flags.c_contiguous), n_max, n_batch,
           hashlib.blake2b(np.ascontiguousarray(points).tobytes(), digest_size=20).digest())
    with _MVEE_LOCK:
        for item in _MVEE_CACHE:
            if item[0] == key:
                _count('mvee_cached')
                return item[1].copy(), item[2].copy(), item[3].copy()
    c, A, A_inv = mvee_core(points, n_max=n_max, n_batch=n_batch)
    _count('mvee_computed')
    with _MVEE_LOCK:
        _MVEE_CACHE.append((key, c.copy(), A.copy(), A_inv.copy()))
        del _MVEE_CACHE[:-_MVEE_CACHE_SIZE]
    return c, A, A_inv


def ellipsoid_compute(cls, points, enlarge_per_dim=1.1, rng=None):
    """Ellipsoid.compute with mvee() (the caller is inside threadpool_limits(limits=1), as in add_bound)"""
    bound = cls()
    bound.n_dim = points.shape[1]

    if enlarge_per_dim < 1.0:
        raise ValueError("The 'enlarge_per_dim' factor cannot be smaller than unity.")

    if not points.shape[0] > bound.n_dim:
        raise ValueError('Number of points must be larger than number ' + 'dimensions.')

    bound.c, bound.A, A_inv = mvee(points)

    bound.A /= enlarge_per_dim**2.0
    A_inv *= enlarge_per_dim**2.0
    bound.B = np.linalg.cholesky(A_inv)
    bound.B_inv = np.linalg.inv(bound.B)

    if rng is None:
        bound.rng = np.random.default_rng()
    else:
        bound.rng = rng

    return bound


# =============================================================================================================
# 1. contains(): ellipsoid
# =============================================================================================================
def _ell_aux(ell):
    """per-ellipsoid constants of the screening (kept on the object; rebuilt if its arrays were replaced)"""
    aux = ell.__dict__.get('_nonnn')
    if aux is not None and aux['B_inv'] is ell.B_inv and aux['cc'] is ell.c:
        return aux
    aux = {'B_inv': ell.B_inv, 'cc': ell.c, 'ok': False}
    try:
        B = np.asarray(ell.B, dtype=float)
        B_inv = np.asarray(ell.B_inv, dtype=float)
        c = np.asarray(ell.c, dtype=float)
        k = len(c)
        if (B.shape == (k, k) and B_inv.shape == (k, k) and np.all(np.isfinite(B)) and
                np.all(np.isfinite(B_inv)) and np.all(np.isfinite(c))):
            aux['k'] = k
            aux['BinvT'] = np.ascontiguousarray(B_inv.T)
            aux['absBinvT'] = np.abs(aux['BinvT'])
            # |fl(sum_j b_j d_j) - sum_j b_j d_j| <= gamma sum_j |b_j| |d_j| for any order of summation
            aux['gamma'] = (k + 2) * EPS * 1.01
            # bounding box: x - c = B z + (1 - B B_inv)(x - c) with z = B_inv (x - c), so
            # |x_k - c_k| <= |z| (h_k + |R_k| |B| / (1 - |R|)), h_k = |row k of B|
            h = np.sqrt(np.einsum('ij,ij->i', B, B))
            resid = np.eye(k) - B @ B_inv
            r_row = np.sqrt(np.einsum('ij,ij->i', resid, resid))
            r_all = float(np.linalg.norm(resid))
            norm_b = float(np.linalg.norm(B))
            kappa = norm_b * float(np.linalg.norm(B_inv))
            fl = 200.0 * k * EPS * kappa          # rounding of the upstream evaluation, relative to |z|
            if r_all < 0.1 and fl < 1e-2 and np.all(h > 0):
                aux['H'] = (h + r_row * norm_b / (1.0 - r_all)) * (1.0 + fl) * (1.0 + 1e-9)
                aux['order'] = np.argsort(aux['H'])
                aux['box_ok'] = True
            else:
                aux['box_ok'] = False
            aux['ok'] = True
    except Exception:
        aux['ok'] = False
    ell.__dict__['_nonnn'] = aux
    return aux


def _ell_inside(ell, aux, sub, want=False):
    """exact mask of Ellipsoid.contains for the rows of `sub` (m, k); with want=True also the BLAS transform t
    and the bound e of its rounding error (|t - t_upstream| <= 2 gamma e)"""
    d = sub - ell.c
    t = d @ aux['BinvT']
    r2 = np.einsum('ij,ij->i', t, t)
    np.abs(d, out=d)
    e = d @ aux['absBinvT']
    ta = np.abs(t)
    g = aux['gamma']
    slack = 4.0 * g * (2.0 * np.einsum('ij,ij->i', ta, e) + g * np.einsum('ij,ij->i', e, e)) + 4.0 * g * r2
    inside = r2 < 1.0
    near = ~(np.abs(r2 - 1.0) > slack)             # also true for nan
    if near.any():
        idx = np.flatnonzero(near)
        inside[idx] = ORIG['Ellipsoid.contains'](ell, sub[idx])
        _count('ell_near', len(idx))
    if want:
        return inside, t, e
    return inside


def _box_rows(points, cols, aux):
    """rows of `points` that can be inside the ellipsoid (bounding box, most selective dimensions first) and
    their coordinates in the dimensions of the ellipsoid"""
    c, H, order = aux['cc'], aux['H'], aux['order']
    idx = None
    for count, j in enumerate(order):
        col = j if cols is None else cols[j]
        x = points[:, col] if idx is None else points[idx, col]
        keep = np.abs(x - c[j]) <= H[j]
        idx = np.flatnonzero(keep) if idx is None else idx[keep]
        if len(idx) == 0 or count >= 5 or len(idx) * 8 < len(points):
            break
    if len(idx) == 0:
        return idx, np.zeros((0, len(c)))
    sub = points[idx] if cols is None else points[idx[:, np.newaxis], cols]
    keep = np.all(np.abs(sub - c) <= H, axis=1)
    if not keep.all():
        idx, sub = idx[keep], sub[keep]
    return idx, sub


def _ell_mask(ell, points, cols=None, want=False):
    """exact Ellipsoid.contains(points[:, cols]); returns (rows or None, mask of those rows[, t, e])"""
    aux = _ell_aux(ell)
    n = len(points)
    if not aux['ok']:
        sub = points if cols is None else points[:, cols]
        inside = ORIG['Ellipsoid.contains'](ell, sub)
        if want:
            return None, inside, None, None
        return None, inside
    if n >= N_BOX and aux['box_ok']:
        idx, sub = _box_rows(points, cols, aux)
        _count('box_in', n)
        _count('box_out', len(idx))
    else:
        idx = None
        sub = points if cols is None else points[:, cols]
    res = _ell_inside(ell, aux, sub, want=want)
    if want:
        return idx, res[0], res[1], res[2]
    return idx, res


def ellipsoid_contains(self, points):
    """replacement of Ellipsoid.contains: the same mask"""
    if not _is_points(points) or points.shape[0] == 0:
        return ORIG['Ellipsoid.contains'](self, points)
    idx, inside = _ell_mask(self, points)
    if idx is None:
        out = inside
    else:
        out = np.zeros(len(points), dtype=bool)
        out[idx] = inside
    if CHECK:
        assert np.array_equal(out, ORIG['Ellipsoid.contains'](self, points)), 'ellipsoid_contains differs'
    return out


def mixture_contains(self, points):
    """replacement of UnitCubeEllipsoidMixture.contains: the same mask"""
    if not _is_points(points) or points.shape[0] == 0 or self.ellipsoid is None:
        if _is_points(points) and self.ellipsoid is None:
            in_bound = np.ones(points.shape[:-1], dtype=bool)
            if self.cube is not None:
                idx = np.arange(self.n_dim)[self.dim_cube]
                in_bound = in_bound & self.cube.contains(points[..., idx])
            return in_bound
        return ORIG['Mixture.contains'](self, points)
    n = len(points)
    cols = self.__dict__.get('_nonnn_cols')
    if cols is None or cols[2] is not self.dim_cube:
        cols = (np.flatnonzero(~np.asarray(self.dim_cube, dtype=bool)),
                np.flatnonzero(np.asarray(self.dim_cube, dtype=bool)), self.dim_cube)
        self.__dict__['_nonnn_cols'] = cols
    idx, inside = _ell_mask(self.ellipsoid, points, cols=cols[0])
    rows = np.flatnonzero(inside) if idx is None else idx[inside]
    if self.cube is not None and len(rows) and len(cols[1]):
        p = points[rows[:, np.newaxis], cols[1]]
        rows = rows[np.all((p >= 0) & (p < 1), axis=-1)]
    out = np.zeros(n, dtype=bool)
    out[rows] = True
    if CHECK:
        assert np.array_equal(out, ORIG['Mixture.contains'](self, points)), 'mixture_contains differs'
    return out


def _basic_contains(bound, points):
    if isinstance(bound, _basic.UnitCubeEllipsoidMixture):
        return mixture_contains(bound, points)
    if isinstance(bound, _basic.Ellipsoid):
        return ellipsoid_contains(bound, points)
    return bound.contains(points)


def union_contains(self, points):
    """replacement of Union.contains: the same mask (the unit-cube test only on the rows inside a bound)"""
    if not _is_points(points) or points.shape[0] == 0:
        return ORIG['Union.contains'](self, points)
    hit = None
    for bound in self.bounds:
        mask = _basic_contains(bound, points)
        hit = mask if hit is None else (hit | mask)
    if getattr(self, 'cube', None) is not None:
        rows = np.flatnonzero(hit)
        if len(rows):
            p = points[rows]
            ok = np.all((p >= 0) & (p < 1), axis=-1)
            if not ok.all():
                hit[rows[~ok]] = False
    return hit


# =============================================================================================================
# 1. contains(): networks
# =============================================================================================================
def _emu_aux(emu):
    aux = emu.__dict__.get('_nonnn')
    nets = emu.neural_networks
    if aux is not None and aux['nets'] is nets and aux['mean'] is emu.mean:
        return aux
    aux = {'nets': nets, 'mean': emu.mean, 'ok': False, 'f32_ok': False}
    try:
        W, b, lip = [], [], []
        for net in nets:
            act = getattr(net, 'activation', None)
            act = act.decode() if isinstance(act, bytes) else act
            out_act = getattr(net, 'out_activation_', None)
            out_act = out_act.decode() if isinstance(out_act, bytes) else out_act
            if act != 'relu' or out_act != 'identity':
                raise ValueError('unsupported network')
            ws = [np.ascontiguousarray(w, dtype=float) for w in net.coefs_]
            bs = [np.ascontiguousarray(x, dtype=float) for x in net.intercepts_]
            if ws[-1].shape[1] != 1 or not all(np.all(np.isfinite(w)) for w in ws + bs):
                raise ValueError('unsupported network')
            W.append(ws)
            b.append(bs)
            lip.append(float(np.prod([np.linalg.norm(w, 2) for w in ws])))
        mean = np.asarray(emu.mean, dtype=float)
        scale = np.asarray(emu.scale, dtype=float)
        if not (np.all(np.isfinite(mean)) and np.all(np.isfinite(scale)) and np.all(scale > 0)):
            raise ValueError('unsupported normalisation')
        aux.update(W=W, b=b, lip=float(np.mean(lip)), m=mean, s=scale, K=len(nets), L=len(W[0]), ok=len(nets) > 0)
        if USE_F32 and len(set(tuple(w.shape for w in ws) for ws in W)) == 1:
            width = W[0][0].shape[1]
            aux['W0'] = np.ascontiguousarray(np.hstack([ws[0] for ws in W]), dtype=np.float32)
            aux['b0'] = np.concatenate([bs[0] for bs in b]).astype(np.float32)
            aux['W32'] = [[w.astype(np.float32) for w in ws] for ws in W]
            aux['b32'] = [[x.astype(np.float32) for x in bs] for bs in b]
            aux['sl'] = [slice(i * width, (i + 1) * width) for i in range(len(W))]
            aux['f32_ok'] = True
    except Exception:
        aux['ok'] = False
    emu.__dict__['_nonnn'] = aux
    return aux


def _forward64(aux, x):
    """mean of the networks' predictions for normalised inputs x (float64; rounding differs from sklearn's call
    only through the composition of the batch)"""
    total = None
    last = aux['L'] - 1
    for ws, bs in zip(aux['W'], aux['b']):
        a = x
        for layer in range(last + 1):
            a = a @ ws[layer]
            a += bs[layer]
            if layer < last:
                np.maximum(a, 0, out=a)
        total = a[:, 0].copy() if total is None else total + a[:, 0]
    return total / aux['K']


def _forward32(aux, x):
    last = aux['L'] - 1
    h = x.astype(np.float32) @ aux['W0']
    h += aux['b0']
    if last > 0:
        np.maximum(h, 0, out=h)
    total = np.zeros(len(x), dtype=np.float64)
    for k in range(aux['K']):
        a = h[:, aux['sl'][k]]
        for layer in range(1, last + 1):
            a = a @ aux['W32'][k][layer]
            a += aux['b32'][k][layer]
            if layer < last:
                np.maximum(a, 0, out=a)
        total += a[:, 0]
    return total / aux['K']


def _decide(nb, aux, t, e, gamma):
    """1 / 0: the score of the row is certainly above / below upstream's threshold; -1: too close to tell"""
    thr = nb.score_predict_min - 1e-9
    x = (t - aux['m']) / aux['s']
    m = len(x)
    dec = np.full(m, -1, dtype=np.int8)
    und = np.arange(m)
    if aux['f32_ok'] and m >= 64:
        p = _forward32(aux, x)
        n_audit = 4
        p64 = _forward64(aux, x[:n_audit])
        if not np.max(np.abs(p64 - p[:n_audit])) < TAU32 / 50.0:
            aux['f32_ok'] = False
            _count('f32_disabled')
        else:
            far = np.abs(p - thr) > TAU32
            dec[far] = p[far] > thr
            und = np.flatnonzero(~far)
            _count('f32_rows', m)
            _count('f32_undecided', len(und))
    if len(und):
        xs = x if len(und) == m else x[und]
        p = _forward64(aux, xs)
        es = e if len(und) == m else e[und]
        # the transform fed to the networks differs from upstream's by at most 2 gamma e per coordinate
        err = 2.0 * gamma * np.sqrt(np.einsum('ij,ij->i', es / aux['s'], es / aux['s']))
        margin = aux['lip'] * err + 1e-10 * (1.0 + np.abs(p))
        far = np.abs(p - thr) > margin
        dec[und[far]] = p[far] > thr
    return dec


def _neural_rows(nb, points, rows):
    """exact NeuralBound.contains(points)[rows] (rows None: all), `points` being the batch upstream is given"""
    sub = points if rows is None else points[rows]
    ell = nb.outer_bound
    if nb.emulator is None:
        idx, inside = _ell_mask(ell, sub)
        if idx is None:
            return inside
        out = np.zeros(len(sub), dtype=bool)
        out[idx] = inside
        return out
    aux = _emu_aux(nb.emulator)
    if not aux['ok'] or not _ell_aux(ell)['ok']:
        _count('nn_upstream')
        full = ORIG['NeuralBound.contains'](nb, points)
        return full if rows is None else full[rows]
    idx, inside, t, e = _ell_mask(ell, sub, want=True)
    out = np.zeros(len(sub), dtype=bool)
    r = np.flatnonzero(inside)
    if len(r) == 0:
        return out
    dec = _decide(nb, aux, t[r], e[r], _ell_aux(ell)['gamma'])
    _count('nn_rows', len(r))
    if (dec < 0).any():
        _count('nn_upstream_batches')
        _count('nn_undecided_rows', int((dec < 0).sum()))
        full = ORIG['NeuralBound.contains'](nb, points)
        return full if rows is None else full[rows]
    r_abs = r if idx is None else idx[r]
    out[r_abs] = dec.astype(bool)
    return out


def neural_bound_contains(self, points):
    """replacement of NeuralBound.contains: the same mask"""
    points = np.atleast_2d(points)
    if not _is_points(points) or points.shape[0] == 0:
        return ORIG['NeuralBound.contains'](self, points)
    out = _neural_rows(self, points, None)
    if CHECK:
        assert np.array_equal(out, ORIG['NeuralBound.contains'](self, points)), 'neural_bound_contains differs'
    return out


def _nautilus_rows(bound, points, rows=None):
    """exact NautilusBound.contains(points)[rows]"""
    sub = points if rows is None else points[rows]
    outer = union_contains(bound.outer_bound, sub)
    if len(bound.neural_bounds) == 0:
        return outer
    r = np.flatnonzero(outer)
    out = np.zeros(len(sub), dtype=bool)
    if len(r) == 0:
        return out
    r_abs = r if rows is None else rows[r]
    acc = None
    for nb in bound.neural_bounds:
        mask = _neural_rows(nb, points, r_abs)
        acc = mask if acc is None else (acc | mask)
    out[r[acc]] = True
    return out


def nautilus_bound_contains(self, points):
    """replacement of NautilusBound.contains: the same mask"""
    if self.shift is not None or not _is_points(points) or points.shape[0] == 0:
        return ORIG['NautilusBound.contains'](self, points)
    out = _nautilus_rows(self, points, None)
    if CHECK:
        assert np.array_equal(out, ORIG['NautilusBound.contains'](self, points)), 'nautilus_bound_contains differs'
    return out


def _bound_rows(bound, points, rows=None):
    """exact bound.contains(points)[rows] for any bound of the sampler"""
    if isinstance(bound, _nbound.NautilusBound) and bound.shift is None and _is_points(points):
        if rows is not None and len(rows) == 0:
            return np.zeros(0, dtype=bool)
        if len(points) == 0:
            return ORIG['NautilusBound.contains'](bound, points)
        return _nautilus_rows(bound, points, rows)
    full = bound.contains(points)
    return full if rows is None else full[rows]


# =============================================================================================================
# 3. unit cube / ellipsoid mixture
# =============================================================================================================
def _exact_log_v(points_e, c, A_inv, i):
    """upstream's expression (basic.py 510-517) for dropping dimension i"""
    points_proj = np.delete(points_e, i, axis=1)
    c_proj = np.delete(c, i)
    A_inv_proj = np.delete(np.delete(A_inv, i, axis=0), i, axis=1)
    A_proj = np.linalg.inv(A_inv_proj)
    scale = np.amax(np.einsum('...i,ij,...j', points_proj - c_proj, A_proj, points_proj - c_proj))
    A_proj /= scale
    return np.linalg.slogdet(np.linalg.inv(A_proj))[1]


def _drop_dimension(points_e, ellipsoid):
    """np.argmin of upstream's log_v over the dimensions of the ellipsoid, evaluating upstream's expression only
    for the dimensions that can be the minimum"""
    c = ellipsoid.c
    A_inv = np.linalg.inv(ellipsoid.A)
    k = len(c)
    approx = None
    try:
        # projecting the ellipsoid along dimension i: A_proj is the Schur complement of A_ii, so
        # x_proj' A_proj x_proj = x' A x - (A x)_i^2 / A_ii and log det A_proj = log det A - log A_ii
        A = ellipsoid.A
        x = points_e - c
        y = x @ A
        qf = np.einsum('ij,ij->i', y, x)
        diag = np.diag(A)
        scale = np.max(qf[:, np.newaxis] - y * y / diag, axis=0)
        sign, logdet = np.linalg.slogdet(A)
        if sign > 0 and np.all(diag > 0) and np.all(scale > 0):
            approx = -(logdet - np.log(diag)) + (k - 1) * np.log(scale)
            if not np.all(np.isfinite(approx)):
                approx = None
    except Exception:
        approx = None
    if approx is None or k <= 3:
        _count('drop_all_exact')
        return int(np.argmin([_exact_log_v(points_e, c, A_inv, i) for i in range(k)]))
    order = np.argsort(approx, kind='stable')
    exact = {}
    for i in order[:2]:
        exact[int(i)] = _exact_log_v(points_e, c, A_inv, int(i))
    err = max(abs(exact[i] - approx[i]) for i in exact)
    tol = N_CAND_TOL * err + 1e-9 * (1.0 + abs(float(approx[order[0]])))
    best = min(exact.values())
    # every dimension whose exact value can be <= the best exact value found so far
    for i in order[2:]:
        if approx[i] - tol > best + tol:
            break
        exact[int(i)] = _exact_log_v(points_e, c, A_inv, int(i))
        best = min(best, exact[int(i)])
    _count('drop_steps')
    _count('drop_exact_evaluations', len(exact))
    STATS['drop_max_err'] = max(STATS.get('drop_max_err', 0.0), float(err))
    best = min(exact.values())
    choice = min(i for i in exact if exact[i] == best)        # np.argmin: the first minimum
    if CHECK:
        full = [_exact_log_v(points_e, c, A_inv, i) for i in range(k)]
        STATS['drop_max_err_all'] = max(STATS.get('drop_max_err_all', 0.0), float(np.max(np.abs(full - approx))))
        assert int(np.argmin(full)) == choice, 'dropped dimension differs'
    return choice


def mixture_compute(cls, points, enlarge_per_dim=1.1, rng=None):
    """replacement of UnitCubeEllipsoidMixture.compute: the same bound"""
    bound = cls()
    bound.n_dim = points.shape[1]
    Ellipsoid, UnitCube = _basic.Ellipsoid, _basic.UnitCube

    kwargs = dict(enlarge_per_dim=enlarge_per_dim, rng=rng)

    ellipsoid = ellipsoid_compute(Ellipsoid, points, **kwargs)
    bound.dim_cube = np.zeros(bound.n_dim, dtype=bool)

    while np.sum(~bound.dim_cube) > 1:
        i_min = _drop_dimension(points[:, ~bound.dim_cube], ellipsoid)
        dim = np.arange(bound.n_dim)[~bound.dim_cube][i_min]
        bound.dim_cube[dim] = True
        ellipsoid_proj = ellipsoid_compute(Ellipsoid, points[:, ~bound.dim_cube], **kwargs)

        if ellipsoid_proj.log_v < ellipsoid.log_v:
            ellipsoid = ellipsoid_proj
        else:
            bound.dim_cube[dim] = False
            break

    if ellipsoid.log_v > 0:
        ellipsoid = UnitCube.compute(points)
        bound.dim_cube = np.ones(bound.n_dim, dtype=bool)
        tested = np.zeros(bound.n_dim, dtype=bool)
        while ~np.all(tested):
            for dim in np.arange(bound.n_dim)[~tested]:
                bound.dim_cube[dim] = False
                tested[dim] = True
                ellipsoid_test = ellipsoid_compute(Ellipsoid, points[:, ~bound.dim_cube], **kwargs)
                if ellipsoid.log_v > ellipsoid_test.log_v:
                    ellipsoid = ellipsoid_test
                    tested[bound.dim_cube] = False
                else:
                    bound.dim_cube[dim] = True

    if np.any(bound.dim_cube):
        bound.cube = UnitCube.compute(np.sum(bound.dim_cube), rng=rng)
    else:
        bound.cube = None

    if np.all(bound.dim_cube):
        bound.ellipsoid = None
    else:
        bound.ellipsoid = ellipsoid

    return bound


# =============================================================================================================
# unions: ports of Union.compute / split / sample / log_v that call the functions above directly
# (same statements, same random draws; used for the outer union and for the split attempt of the first union)
# =============================================================================================================
def _ellipsoid_sample(ell, n_points):
    points = ell.rng.normal(size=(n_points, ell.n_dim))
    points = points / np.sqrt(np.sum(points**2, axis=1))[:, np.newaxis]
    points *= ell.rng.uniform(size=n_points)[:, np.newaxis]**(1.0 / ell.n_dim)
    return ORIG['Ellipsoid.transform'](ell, points, inverse=True)


def _mixture_sample(mix, n_points):
    points = np.zeros((n_points, mix.n_dim))
    if mix.cube is not None:
        idx = np.arange(mix.n_dim)[mix.dim_cube]
        points[:, idx] = mix.cube.sample(n_points)
    if mix.ellipsoid is not None:
        idx = np.arange(mix.n_dim)[~mix.dim_cube]
        points[:, idx] = _ellipsoid_sample(mix.ellipsoid, n_points)
    return points


def _mixture_transform(mix, points):
    points_t = np.copy(points)
    if mix.cube is not None:
        idx = np.arange(mix.n_dim)[mix.dim_cube]
        points_t[:, idx] = points[:, idx] * 2 - 1
    if mix.ellipsoid is not None:
        idx = np.arange(mix.n_dim)[~mix.dim_cube]
        points_t[:, idx] = ORIG['Ellipsoid.transform'](mix.ellipsoid, points[:, idx])
    return points_t


def _is_mixture_union(union):
    return isinstance(union.bounds[0], _basic.UnitCubeEllipsoidMixture)


def _union_new(points, enlarge_per_dim, n_points_min, rng):
    """Union.compute(points, bound_class=UnitCubeEllipsoidMixture)"""
    bound = _union.Union()
    bound.n_dim = points.shape[1]
    bound.enlarge_per_dim = enlarge_per_dim

    if n_points_min is None:
        bound.n_points_min = bound.n_dim + 1
    else:
        if n_points_min < bound.n_dim + 1:
            raise ValueError('The number of points per bound must be ' +
                             'larger than the number of dimensions.')
        bound.n_points_min = n_points_min

    bound.cube = _basic.UnitCube.compute(bound.n_dim, rng=rng)

    bound.points_bounds = [points]
    bound.bounds = [mixture_compute(_basic.UnitCubeEllipsoidMixture, points, enlarge_per_dim=enlarge_per_dim,
                                    rng=rng)]
    bound.log_v_all = np.array([bound.bounds[0].log_v])
    bound.block = np.atleast_1d(len(points) < 2 * bound.n_points_min)

    bound.points = np.zeros((0, points.shape[1]))
    bound.n_sample = 0
    bound.n_reject = 0

    if rng is None:
        bound.rng = np.random.default_rng()
    else:
        bound.rng = rng

    return bound


def _union_sample(self, n_points=100):
    """Union.sample for a union of mixtures"""
    while len(self.points) < n_points:
        n_sample = 1000

        p = np.exp(np.array(self.log_v_all) - logsumexp(self.log_v_all))
        n_per_bound = self.rng.multinomial(n_sample, p)

        points = np.vstack([_mixture_sample(bound, n) for bound, n in zip(self.bounds, n_per_bound)])
        if self.cube is not None:
            points = points[self.cube.contains(points)]
        self.rng.shuffle(points)
        n_bound = np.sum([mixture_contains(bound, points) for bound in self.bounds], axis=0)
        p = 1 - 1.0 / n_bound
        points = points[self.rng.random(size=len(points)) > p]
        self.points = np.vstack([self.points, points])

        self.n_sample += n_sample
        self.n_reject += n_sample - len(points)

    points = self.points[:n_points]
    self.points = self.points[n_points:]
    return points


def _union_log_v(self):
    if self.n_sample == 0:
        _union_sample(self)
    return logsumexp(self.log_v_all) + np.log(1.0 - self.n_reject / self.n_sample)


def _union_split(self, allow_overlap=True):
    """Union.split"""
    mixtures = _is_mixture_union(self)
    if not allow_overlap and mixtures:
        raise ValueError("'allow_overlap' can only be False if " + "bounds are ellipsoids.")

    if not np.any(~self.block):
        return False

    index = np.argmax(np.where(~self.block, self.log_v_all, -np.inf))
    if mixtures:
        points = _mixture_transform(self.bounds[index], self.points_bounds[index])
    else:
        points = ORIG['Ellipsoid.transform'](self.bounds[index], self.points_bounds[index])

    gmm = GaussianMixture(n_components=2, n_init=10, random_state=self.rng.integers(2**32 - 1))
    ORIG['GaussianMixture.fit'](gmm, points)
    p = np.vstack([multivariate_normal.logpdf(
        points, mean=gmm.means_[i], cov=gmm.covariances_[i]) +
        np.log(gmm.weights_[i]) for i in range(2)]).T

    labels = np.argmax(p, axis=1)
    if not np.all(np.bincount(labels) >= self.n_points_min):
        label = np.argmin(np.bincount(labels))
        labels[np.argsort(-p[:, label])[:self.n_points_min]] = label

    new_bounds = []
    points = self.points_bounds[index]
    for label in [0, 1]:
        if mixtures:
            new_bounds.append(mixture_compute(type(self.bounds[0]), points[labels == label],
                                              enlarge_per_dim=self.enlarge_per_dim, rng=self.rng))
        else:
            new_bounds.append(ellipsoid_compute(type(self.bounds[0]), points[labels == label],
                                                enlarge_per_dim=self.enlarge_per_dim, rng=self.rng))

    if not allow_overlap and ORIG['ellipsoids_overlap'](
            self.bounds[:index] + self.bounds[index+1:] + new_bounds):
        return False

    if (logsumexp([new_bounds[0].log_v, new_bounds[1].log_v]) > self.bounds[index].log_v):
        self.block[index] = True
        return _union_split(self, allow_overlap=allow_overlap)

    self.points_bounds.pop(index)
    self.points_bounds.append(points[labels == 0])
    self.points_bounds.append(points[labels == 1])
    self.bounds.pop(index)
    self.bounds = self.bounds + new_bounds
    self.log_v_all = np.array([bound.log_v for bound in self.bounds])
    self.block = np.concatenate(
        (np.delete(self.block, index),
         [len(self.points_bounds[-2]) < 2 * self.n_points_min,
          len(self.points_bounds[-1]) < 2 * self.n_points_min]))

    self.reset()

    return True


def _outer_union(points_live, n_dim, log_v_target, enlarge_per_dim, n_points_min, split_threshold, rng):
    """neural.py 271-288: the outer union of unit cube / ellipsoid mixtures, split and trimmed"""
    outer = _union_new(points_live, enlarge_per_dim, n_points_min, rng)
    while _union_log_v(outer) - log_v_target > np.log(split_threshold * enlarge_per_dim**n_dim):
        if not _union_split(outer, allow_overlap=True):
            break
    while _union_log_v(outer) - log_v_target > np.log(split_threshold * enlarge_per_dim**n_dim):
        if not ORIG['Union.trim'](outer):
            break
    return outer


# =============================================================================================================
# 4. NautilusBound.compute
# =============================================================================================================
def _build(cls, n_dim, points_live, select, log_l_min, log_v_target, enlarge_per_dim, n_points_min,
           split_threshold, n_networks, neural_network_kwargs, pool, rng):
    """NautilusBound.compute. `select(ellipsoid)` returns the points and likelihoods upstream passes to
    NeuralBound.compute for that ellipsoid (all stored points inside it, sorted by likelihood)."""
    times = {'t0': time.time()}
    t_start = time.perf_counter()
    bound = cls()
    bound.n_dim = n_dim
    bound.shift = None          # nautilus 1.0.6: no periodic parameters here (the callers send those upstream)
    bound.neural_bounds = []

    # through the class attributes: whatever is installed there (upstream, this module, a timing wrapper)
    multi_ellipsoid = _union.Union.compute(
        points_live, enlarge_per_dim=enlarge_per_dim, n_points_min=n_points_min,
        bound_class=_basic.Ellipsoid, rng=rng)
    times['union1_compute'] = time.perf_counter() - t_start

    holder = {}

    def neural(ellipsoids):
        t_0 = time.perf_counter()
        try:
            result = []
            for ellipsoid in ellipsoids:
                points_sel, log_l_sel = select(ellipsoid)
                result.append(_neural.NeuralBound.compute(
                    points_sel, log_l_sel, log_l_min, enlarge_per_dim=enlarge_per_dim, n_networks=n_networks,
                    neural_network_kwargs=neural_network_kwargs, pool=pool, rng=rng))
            holder['bounds'] = result
        except BaseException as exc:                        # re-raised in the main thread
            holder['error'] = exc
        holder['seconds'] = time.perf_counter() - t_0

    threaded = bool(THREADS and pool is not None and n_networks > 0)
    thread = None
    speculated = False
    if threaded and _LAST['n_neural'] == 1 and _speculate():
        first = multi_ellipsoid.bounds[0]
        thread = threading.Thread(target=neural, args=([first], ))
        thread.start()
        speculated = True
        _count('speculation_started')

    t_0 = time.perf_counter()
    if threaded:
        # only code that no other module wraps runs in the main thread from here on
        while _union_split(multi_ellipsoid, allow_overlap=False):
            pass
    else:
        while multi_ellipsoid.split(allow_overlap=False):
            pass
    times['union1_split'] = time.perf_counter() - t_0

    if speculated and (FORCE_WASTE or not (len(multi_ellipsoid.bounds) == 1 and multi_ellipsoid.bounds[0] is first)):
        # the first union was split after all: the training that was started is not the one upstream does.
        # Its result is dropped whatever it holds, an exception included (upstream never runs that training; a
        # real failure comes back in the training on the split union).
        thread.join()
        if 'error' in holder:
            _count('speculation_error_dropped')
        holder.clear()
        thread = None
        _count('speculation_wasted')
        times['speculation_wasted'] = True
    if threaded and thread is None:
        thread = threading.Thread(target=neural, args=(list(multi_ellipsoid.bounds), ))
        thread.start()
    if not threaded:
        neural(list(multi_ellipsoid.bounds))
        if 'error' in holder:
            raise holder['error']

    t_0 = time.perf_counter()
    outer = _outer_union(points_live, n_dim, log_v_target, enlarge_per_dim, n_points_min, split_threshold, rng)
    times['outer_union'] = time.perf_counter() - t_0

    if thread is not None:
        t_0 = time.perf_counter()
        thread.join()
        times['wait_for_neural'] = time.perf_counter() - t_0
        if 'error' in holder:
            raise holder['error']
    times['neural'] = holder.get('seconds')

    bound.neural_bounds = holder['bounds']
    bound.outer_bound = outer

    if rng is None:
        bound.rng = np.random.default_rng()
    else:
        bound.rng = rng

    bound.points = np.zeros((0, n_dim))
    bound.n_sample = 0
    bound.n_reject = 0

    _LAST['n_neural'] = len(bound.neural_bounds)
    _LAST['split_s'] = times['union1_split']
    _LAST['train_s'] = holder.get('seconds')
    times['compute'] = time.perf_counter() - t_start
    times.update(threaded=threaded, speculated=speculated, n_neural=len(bound.neural_bounds),
                 n_outer=len(outer.bounds), n_live=int(len(points_live)))
    LAST_TIMES.clear()
    LAST_TIMES.update(times)
    return bound


def nautilus_bound_compute(cls, points, log_l, log_l_min, log_v_target, enlarge_per_dim=1.1, n_points_min=None,
                           split_threshold=100, periodic=None, n_networks=4, neural_network_kwargs={}, pool=None,
                           rng=None):
    """replacement of NautilusBound.compute: the same bound (periodic parameters, new in nautilus 1.0.6, are
    left to the upstream function)"""
    if periodic is not None:
        _count('periodic_upstream')
        return ORIG['NautilusBound.compute'](
            cls, points, log_l, log_l_min, log_v_target, enlarge_per_dim=enlarge_per_dim,
            n_points_min=n_points_min, split_threshold=split_threshold, periodic=periodic, n_networks=n_networks,
            neural_network_kwargs=neural_network_kwargs, pool=pool, rng=rng)

    def select(ellipsoid):
        mask = ellipsoid.contains(points)
        return points[mask], log_l[mask]

    bound = _build(cls, points.shape[1], points[log_l >= log_l_min], select, log_l_min, log_v_target,
                   enlarge_per_dim, n_points_min, split_threshold, n_networks, neural_network_kwargs, pool, rng)
    _write_times()
    return bound


def _write_times(extra=None):
    if extra:
        LAST_TIMES.update(extra)
    if TIMES_FILE:
        try:
            with open(TIMES_FILE, 'a') as f:
                f.write(json.dumps(dict((k, v) for k, v in LAST_TIMES.items())) + '\n')
        except Exception:
            pass


# =============================================================================================================
# 5. Sampler.add_bound
# =============================================================================================================
def _gather(arrays, starts, rows, n_dim):
    """rows of np.concatenate(arrays), in the order given, without building the concatenation"""
    out = np.empty((len(rows), n_dim))
    if len(rows) == 0:
        return out
    shell = np.searchsorted(starts, rows, side='right') - 1
    order = np.argsort(shell, kind='stable')
    shell_sorted = shell[order]
    cuts = np.flatnonzero(np.diff(shell_sorted)) + 1
    begin = np.concatenate(([0], cuts))
    end = np.concatenate((cuts, [len(rows)]))
    for b, e in zip(begin, end):
        s = shell_sorted[b]
        where = order[b:e]
        out[where] = arrays[s][rows[where] - starts[s]]
    return out


def sampler_add_bound(self, verbose=False):
    """replacement of nautilus.Sampler.add_bound: the same sampler state afterwards"""
    if len(self.bounds) == 0 or getattr(self, 'periodic', None) is not None:
        return ORIG['Sampler.add_bound'](self, verbose=verbose)

    t_start = time.perf_counter()
    if verbose:
        self.print_status('Bounding', end='\r')
    sizes = np.array([len(a) for a in self.log_l], dtype=np.int64)
    starts = np.concatenate(([0], np.cumsum(sizes)))[:-1]
    log_l_all = np.concatenate(self.log_l)
    # upstream sorts three times (np.argsort for the points, np.sort, np.argsort again in log_v_live);
    # the same call on the same array gives the same permutation
    order = np.argsort(log_l_all)
    log_l = log_l_all[order]
    log_l_min = log_l[-self.n_live]

    if (np.sum(log_l == log_l_min) > 1 and
            np.sum(log_l > log_l_min) >= self.n_points_min):
        log_l_min = np.amin(log_l[log_l > log_l_min])

    times = {}
    if np.all(log_l >= log_l_min):
        success = False
    else:
        # Sampler.log_v_live
        log_v = np.repeat(self.shell_log_v - np.log(np.maximum(self.shell_n, 1)), self.shell_n)
        log_v_live = logsumexp(log_v[order[-self.n_live:]])

        n_dim = self.n_dim
        points_live = _gather(self.points, starts, order[np.flatnonzero(log_l >= log_l_min)], n_dim)
        times['sort'] = time.perf_counter() - t_start

        def select(ellipsoid):
            t_0 = time.perf_counter()
            mask = np.concatenate([ellipsoid_contains(ellipsoid, p) if len(p) else np.zeros(0, dtype=bool)
                                   for p in self.points])
            position = np.flatnonzero(mask[order])          # in the sorted arrays, ascending
            points_sel = _gather(self.points, starts, order[position], n_dim)
            times['select'] = times.get('select', 0.0) + time.perf_counter() - t_0
            return points_sel, log_l[position]

        with threadpool_limits(limits=1):
            bound = _build(_nbound.NautilusBound, n_dim, points_live, select, log_l_min, log_v_live,
                           self.enlarge_per_dim, self.n_points_min, self.split_threshold, self.n_networks,
                           self.neural_network_kwargs, self.pool_s, self.rng)
            t_0 = time.perf_counter()
            bound.sample(1000, return_points=False, pool=self.pool_s)
            times['sample1000'] = time.perf_counter() - t_0

        if bound.log_v < self.bounds[-1].log_v:
            self.bounds.append(bound)
            success = True
        else:
            success = False

    if success:
        self.shell_n = np.append(self.shell_n, 0)
        self.shell_n_sample = np.append(self.shell_n_sample, 0)
        self.shell_n_eff = np.append(self.shell_n_eff, 0)
        self.shell_log_l = np.append(self.shell_log_l, np.nan)
        self.shell_log_v = np.append(self.shell_log_v, np.nan)
        self.shell_log_l_min = np.append(self.shell_log_l_min, log_l_min)
        self.points.append(np.zeros((0, self.n_dim)))
        self.log_l.append(np.zeros(0))
        if self.blobs is not None:
            self.blobs.append(
                np.zeros(self.blobs[-1][:0].shape, dtype=self.blobs_dtype))
    else:
        self.shell_log_l_min[-1] = log_l_min
        _write_times(dict(times, accepted=False, add_bound=time.perf_counter() - t_start))
        return False

    if len(self.bounds) > 1:
        t_0 = time.perf_counter()

        self.shell_t = []
        self.points_t = []
        self.log_l_t = []
        if self.blobs is not None:
            self.blobs_t = []

        new = self.bounds[-1]
        for shell in range(len(self.bounds) - 1):

            in_bound = _bound_rows(new, self.points[shell])
            n_in = np.sum(in_bound)
            self.shell_t.append(np.repeat(shell, n_in))

            if n_in > 0:
                self.points_t.append(self.points[shell][in_bound])
                self.points[shell] = self.points[shell][~in_bound]

                self.log_l_t.append(self.log_l[shell][in_bound])
                self.log_l[shell] = self.log_l[shell][~in_bound]

                if self.blobs is not None:
                    self.blobs_t.append(self.blobs[shell][in_bound])
                    self.blobs[shell] = self.blobs[shell][~in_bound]
            else:
                # nothing leaves this shell: upstream makes copies with the same content
                self.points_t.append(self.points[shell][:0])
                self.log_l_t.append(self.log_l[shell][:0])
                if self.blobs is not None:
                    self.blobs_t.append(self.blobs[shell][:0])

            self.shell_n[shell] -= n_in
            self.update_shell_info(shell)

        self.shell_t = np.concatenate(self.shell_t)
        self.points_t = np.concatenate(self.points_t)
        self.log_l_t = np.concatenate(self.log_l_t)
        if self.blobs is not None:
            self.blobs_t = np.concatenate(self.blobs_t)
        times['transfer'] = time.perf_counter() - t_0

    _write_times(dict(times, accepted=True, add_bound=time.perf_counter() - t_start,
                      n_total=int(sizes.sum()), n_bounds=len(self.bounds)))
    return True


# =============================================================================================================
# 6. Sampler.sample_shell
# =============================================================================================================
def _shell_association(self, points, n_max, stop_below):
    """Sampler.shell_association, stopped below the lowest shell that still has transfer candidates (the
    points left at -1 would be associated with shells that cannot match)"""
    shell = np.repeat(-1, len(points))
    for i in range(n_max - 1, -1, -1):
        if i < stop_below:
            break
        todo = np.flatnonzero(shell < 0)
        if len(todo) == 0:
            break
        # upstream: mask[~mask] = ~bound.contains(points[~mask]); shell[~mask] = i
        inside = _bound_rows(self.bounds[i], points[todo])
        shell[todo[inside]] = i
    return shell


def sampler_sample_shell(self, index, shell_t=None):
    """replacement of nautilus.Sampler.sample_shell: the same points, the same random numbers"""
    if shell_t is not None and index not in [-1, len(self.bounds) - 1]:
        raise ValueError("'shell_t' must be empty list if not sampling " +
                         "from the last bound/shell.")

    n_bound = 0
    n_sample = 0
    idx_t = np.zeros(0, dtype=int)
    points_all = []

    with threadpool_limits(limits=1):
        while n_sample < self.n_batch:
            points = self.bounds[index].sample(
                self.n_batch - n_sample, pool=self.pool_s)
            n_bound += self.n_batch - n_sample

            # Remove points that are actually in another shell: each later bound is asked only about the
            # points that are still in the shell
            later = self.bounds[index:][1:]
            if len(later) > 0:
                alive = np.arange(len(points))
                for bound in later:
                    if len(alive) == 0:
                        break
                    alive = alive[~_bound_rows(bound, points, alive)]
                points = points[alive]

            # Replace points for which we can use transfer points.
            replace = np.zeros(len(points), dtype=bool)
            if shell_t is not None and len(shell_t) > 0:
                candidates = shell_t >= 0
                if candidates.any():
                    shell_p = _shell_association(self, points, len(self.bounds) - 1,
                                                 int(shell_t[candidates].min()))
                    for shell in np.unique(shell_p[shell_p >= 0]):
                        idx_1 = np.flatnonzero(shell_t == shell)
                        idx_2 = np.flatnonzero(shell_p == shell)
                        n = min(len(idx_1), len(idx_2))
                        if n > 0:
                            idx_t = np.append(idx_t, self.rng.choice(
                                idx_1, size=n, replace=False))
                            shell_t[idx_t] = -1
                            replace[self.rng.choice(
                                idx_2, size=n, replace=False)] = True

            points = points[~replace]

            if len(points) > 0:
                points_all.append(points)
                n_sample += len(points)

    points = np.concatenate(points_all)

    if shell_t is None:
        return points, n_bound
    else:
        return points, n_bound, idx_t


# =============================================================================================================
# install / variants
# =============================================================================================================
PATCHES = {
    'nautilus.bounds.basic.minimum_volume_enclosing_ellipsoid': mvee,
    'nautilus.bounds.basic.Ellipsoid.contains': ellipsoid_contains,
    'nautilus.bounds.basic.UnitCubeEllipsoidMixture.compute': mixture_compute,
    'nautilus.bounds.basic.UnitCubeEllipsoidMixture.contains': mixture_contains,
    'nautilus.bounds.union.Union.contains': union_contains,
    'nautilus.bounds.neural.NeuralBound.contains': neural_bound_contains,
    'nautilus.bounds.nautilus.NautilusBound.contains': nautilus_bound_contains,
    'nautilus.bounds.nautilus.NautilusBound.compute': nautilus_bound_compute,
}
SAMPLER_PATCHES = {
    'nautilus.sampler.Sampler.add_bound': sampler_add_bound,
    'nautilus.sampler.Sampler.sample_shell': sampler_sample_shell,
}
_INSTALLED = []


def _owner(target):
    import importlib
    parts = target.split('.')
    for i in range(len(parts) - 1, 0, -1):
        try:
            owner = importlib.import_module('.'.join(parts[:i]))
            break
        except ImportError:
            continue
    for name in parts[i:-1]:
        owner = getattr(owner, name)
    return owner, parts[-1]


def install(threads=True, speculate=True, f32=False, sampler=True, only=None):
    """Put the faster functions into the imported nautilus modules. Call it BEFORE the sampler's process pool is
    created (the workers are forked: they inherit the patched modules; containment tests and the drawing of
    points run there). only: list of target names (keys of PATCHES / SAMPLER_PATCHES) to restrict the patch."""
    global THREADS, SPECULATE, USE_F32
    if nautilus.__version__ not in SUPPORTED_NAUTILUS:
        raise RuntimeError('nautilus_fast_bounds follows the code of nautilus {0} line by line; nautilus {1} is '
                           'installed: not used'.format(' / '.join(SUPPORTED_NAUTILUS), nautilus.__version__))
    if _INSTALLED:
        uninstall()
    THREADS, USE_F32 = bool(threads), bool(f32)
    SPECULATE = 'auto' if speculate == 'auto' else bool(speculate)
    _LAST.update(n_neural=1, split_s=None, train_s=None)
    patches = dict(PATCHES)
    if sampler:
        patches.update(SAMPLER_PATCHES)
    for target, replacement in patches.items():
        if only is not None and target not in only:
            continue
        owner, attr = _owner(target)
        raw = vars(owner)[attr]
        if isinstance(raw, classmethod):
            replacement = classmethod(replacement)
        setattr(owner, attr, replacement)
        _INSTALLED.append((owner, attr, raw))
    return sorted(patches)


def uninstall():
    for owner, attr, raw in reversed(_INSTALLED):
        setattr(owner, attr, raw)
    del _INSTALLED[:]


# ---- variants for bound_bench.py (--variant .../fast_nonnn.py:NAME). bound_bench does not use Sampler.add_bound
# or sample_shell (it has its own copy of the sort and of the transfer loop), so only PATCHES apply there.
def _settings(threads, speculate, f32):
    global THREADS, SPECULATE, USE_F32
    THREADS, SPECULATE, USE_F32 = threads, speculate, f32
    _LAST.update(n_neural=1, split_s=None, train_s=None)


def FAST(st, settings):
    """everything, the neural part in a thread, training started before the split attempt"""
    _settings(True, True, False)
    return dict(PATCHES)


def FAST_NOSPEC(st, settings):
    """everything, the neural part in a thread, no speculation"""
    _settings(True, False, False)
    return dict(PATCHES)


def FAST_SERIAL(st, settings):
    """everything except the thread: upstream's order of work (for the stage table of bound_bench)"""
    _settings(False, False, False)
    return dict(PATCHES)


def FAST_F32(st, settings):
    """FAST with the float32 first pass of the networks"""
    _settings(True, True, True)
    return dict(PATCHES)


def CONTAINS_ONLY(st, settings):
    _settings(False, False, False)
    return dict((k, v) for k, v in PATCHES.items() if k.endswith('.contains'))


def GEOMETRY_ONLY(st, settings):
    """mvee (cache, lean) and the mixture, upstream's order of work, upstream's contains"""
    _settings(False, False, False)
    return dict((k, v) for k, v in PATCHES.items() if not k.endswith('.contains') and not k.endswith('NautilusBound.compute'))


def THREAD_ONLY(st, settings):
    """only the restructured NautilusBound.compute (thread + speculation), upstream geometry functions inside
    the main-thread port are still the ones of this module"""
    _settings(True, True, False)
    return {'nautilus.bounds.nautilus.NautilusBound.compute': nautilus_bound_compute}
