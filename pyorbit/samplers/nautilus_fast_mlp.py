"""fast_mlp.py (label: trainer) - a faster drop-in for nautilus.neural.train_network (nautilus-sampler 1.0.5).

    import fast_mlp
    fast_mlp.warmup()                                   # optional: compile before the pool is forked
    nautilus.neural.train_network = fast_mlp.train_network_numba_f32      # or _numba_f64, _numpy_f32, _numpy_f64

Self-contained: needs numpy, scikit-learn (for the MLPRegressor object that is returned) and, for the numba
back end, numba + scipy (numba's np.dot calls the BLAS that scipy ships). No other file of this folder is used.

WHAT IT DOES
nautilus trains every network with sklearn.neural_network.MLPRegressor(random_state=k, hidden_layer_sizes=
(100, 50, 20), alpha=0, learning_rate_init=1e-2, max_iter=10000, tol=0, n_iter_no_change=10).fit(x, y): Adam on
mini-batches of min(200, n) points, the batches of an epoch being slices of a permutation of the points. sklearn
runs that as a Python loop of small numpy calls. This module runs THE SAME ALGORITHM

  * same Glorot-uniform initialisation, drawn from np.random.RandomState(random_state) in sklearn's order, so the
    initial weights are those of sklearn (cast to float32 for the float32 variants);
  * same shuffling: before every epoch sample_idx = sample_idx[perm], perm = RandomState.shuffle(arange(n)), from the
    same generator, so the mini-batches are those of sklearn;
  * same loss (mean squared error / 2, plus sklearn's L2 term when alpha > 0), ReLU hidden layers, identity output;
  * same Adam (beta_1, beta_2, epsilon, bias-corrected step size, sklearn's order of operations);
  * same stopping rule (after each epoch: loss > best_loss - tol counts as "no improvement"; stop when there were
    more than n_iter_no_change such epochs in a row; max_iter epochs at most, with sklearn's ConvergenceWarning)

with one compiled routine per epoch (numba; the matrix products are BLAS calls into preallocated buffers, all the
rest are plain loops) or, without numba, with a lean numpy loop. In float64 the result follows sklearn to rounding
(the loss curves agree to ~1e-12 at the start and drift apart slowly, as any two orders of floating point sums do);
float32 is the same algorithm in single precision (sklearn itself trains in float32 when it is given float32 input).

It returns an ordinary sklearn MLPRegressor with the fitted attributes set (coefs_, intercepts_ as float64 arrays,
n_layers_, n_outputs_, out_activation_, n_features_in_, n_iter_, t_, loss_, loss_curve_, best_loss_,
_no_improvement_count, validation_scores_, best_validation_score_), so MLPRegressor.predict, nautilus'
NeuralNetworkEmulator.write / read (HDF5 checkpoint) and pickling to the pool workers work unchanged. NOT set, on
purpose: _optimizer, _best_coefs, _best_intercepts, _random_state. sklearn keeps them after fit, nothing in nautilus
reads them, nautilus cannot store them in the checkpoint (so a resumed run never had them) and they make the pickled
network 4x larger (297 kB instead of 73 kB).

Anything this module does not implement (solver other than adam, activation other than relu, early_stopping,
warm_start, sparse input, several outputs) is passed to the original sklearn path (FALLBACK counts those calls).

Settings (module-level, inherited by forked pool workers; or use the fixed functions train_network_<backend>_<dtype>):
    fast_mlp.configure(backend='numba' | 'numpy' | 'sklearn', dtype='float32' | 'float64', n_threads=1)
    environment: FAST_MLP_BACKEND, FAST_MLP_DTYPE, FAST_MLP_THREADS, FAST_MLP_FLUSH, FAST_MLP_CACHE_DIR (numba
    on-disk cache; default: $PYORBIT_FAST_CACHE_DIR/fast_mlp if that variable is set, else numba's own location).
    CONFIG['flush'] (numba back end; 'auto' = 1e-30 in float32 and 1e-200 in float64, a number, or 0 = off): the
    SUBNORMAL GUARD. Adam's first moment of a parameter whose gradient is exactly zero (inactive ReLU unit) decays
    by 0.9 per step, becomes subnormal after about 830 steps (float32) or 6700 steps (float64) and then STAYS at the
    smallest subnormal number for ever (0.9 x it rounds back to it); 12-21 % of the 9091 parameters were in that
    state in the tests, and arithmetic on subnormal numbers is slow on x86. With the guard, moments below the
    threshold (and gradients below its square root) are set to exactly 0. Values that small cannot change a weight
    (the step they cause is below 1e-24, resp. 1e-194), so the trained network is the same, bit for bit in the tests.

HOOK FOR THE DRIVER (pyorbit/samplers/pyorbit_nautilus.py), to be placed BEFORE the process pool is created
(multiprocessing.Pool(num_threads, initializer=_pool_worker)), so that the forked workers inherit the patch and the
compiled kernel; e.g. behind a new key  nautilus_options: {fast_trainer: float32}  (float32 | float64 | absent):

    precision = nautilus_options.pop('fast_trainer', None)
    if precision:
        from pyorbit.samplers import fast_mlp            # this file, moved next to the driver
        fast_mlp.install(backend='numba', dtype=precision, verbose=True)     # patches nautilus.neural.train_network

Nothing else changes: the networks are ordinary MLPRegressor objects, so checkpoints written with and without the
fast trainer can be resumed by either. nautilus pickles the function by name (fast_mlp.train_network), so the module
must be importable in the workers (it is, when they are forked after the import).

Measured numbers: /work2/lbuc/jzhao/PyORBIT_fast_runs/nautilus_dev/improve/trainer/NOTES.md
"""
import os
import time
import warnings

import numpy as np

# 1.0 (fast_mlp_v1.py): first version.  1.1 (fast_mlp_v2.py): all parameters in one flat vector.
# 1.2 (fast_mlp_v3.py): numba error_model='numpy' (the Adam loop is vectorised), subnormal guard for float32.
# 1.3: subnormal guard for float64 too (CONFIG['flush'] = 'auto').
__version__ = '1.3'

CONFIG = dict(backend=os.environ.get('FAST_MLP_BACKEND', 'numba'),
              dtype=os.environ.get('FAST_MLP_DTYPE', 'float32'),
              n_threads=int(os.environ.get('FAST_MLP_THREADS', '1')),
              flush=os.environ.get('FAST_MLP_FLUSH', 'auto'))
FLUSH_AUTO = {'float32': 1e-30, 'float64': 1e-200}
LAST_ARRAYS = {}                                # diagnostics of the last training with return_state=True
FALLBACK = dict(calls=0, last_reason=None)      # calls handed to sklearn because a setting is not implemented
LAST = {}                                       # timing of the last training in this process (for tests)

_KERNEL = None          # the compiled epoch routine (None until first use; False if numba is not usable)
_KERNEL_ERROR = None


def configure(backend=None, dtype=None, n_threads=None, flush=None):
    """Set the defaults used by train_network(). Call it before the pool is created (forked workers inherit it)."""
    if backend is not None:
        if backend not in ('numba', 'numpy', 'sklearn'):
            raise ValueError('backend must be numba, numpy or sklearn')
        CONFIG['backend'] = backend
    if dtype is not None:
        if np.dtype(dtype) not in (np.dtype('float32'), np.dtype('float64')):
            raise ValueError('dtype must be float32 or float64')
        CONFIG['dtype'] = np.dtype(dtype).name
    if n_threads is not None:
        CONFIG['n_threads'] = int(n_threads)
    if flush is not None:
        CONFIG['flush'] = 'auto' if flush == 'auto' else float(flush)
    return dict(CONFIG)


# ----------------------------------------------------------------------------------------------------------------
# numba kernel: one epoch
# ----------------------------------------------------------------------------------------------------------------
def _epoch_py(X, y, idx, batch_size, Ws, bs, gWs, gbs, acts, deltas, yb, hyp, t, scal, P, G, M, V, n_weights):
    """One epoch of mini-batch Adam on an MLP with ReLU hidden layers, identity output and squared loss / 2.

    X (n, d), y (n,): training set (C-contiguous, float32 or float64).  idx (n,) int64: order of the points.
    P, G, M, V: flat vectors of all parameters (first the n_weights weights, then the biases), their gradient and
    the two Adam moments.  Ws, bs: tuples of the weight matrices (fan_in, fan_out) and bias vectors, VIEWS of P;
    gWs, gbs: the same views of G; acts: tuple of (batch_size, units) buffers, one per layer including the input;
    deltas: tuple of (batch_size, units) buffers, one per layer after the input; yb (batch_size,).
    hyp: float64 [learning_rate_init, beta_1, beta_2, epsilon, alpha].  t: number of Adam steps done so far.
    scal: 1-element array of the working dtype (used to cast scalars).
    Returns (sum over the batches of batch_loss * batch length, t)."""
    n = idx.shape[0]
    d = X.shape[1]
    L = len(Ws)
    n_par = P.shape[0]
    lr = hyp[0]
    b1 = hyp[1]
    b2 = hyp[2]
    alpha = hyp[4]
    scal[0] = 0.0
    zero = scal[0]
    scal[0] = b1
    fb1 = scal[0]
    scal[0] = 1.0 - b1
    fomb1 = scal[0]
    scal[0] = b2
    fb2 = scal[0]
    scal[0] = 1.0 - b2
    fomb2 = scal[0]
    scal[0] = hyp[3]
    feps = scal[0]
    scal[0] = alpha
    falpha = scal[0]
    flush = hyp[5]              # > 0: values below it are set to 0 in the Adam step (subnormal guard)
    scal[0] = flush
    ftiny = scal[0]
    scal[0] = np.sqrt(flush)
    fgtiny = scal[0]
    acc = 0.0
    start = 0
    while start < n:
        nb = min(batch_size, n - start)
        scal[0] = nb
        fnb = scal[0]
        # ---- the mini-batch
        a0 = acts[0]
        for j in range(nb):
            r = idx[start + j]
            for k in range(d):
                a0[j, k] = X[r, k]
            yb[j] = y[r]
        # ---- forward pass
        for i in range(L):
            a_out = acts[i + 1][:nb]
            np.dot(acts[i][:nb], Ws[i], a_out)
            b = bs[i]
            nu = b.shape[0]
            if i < L - 1:
                for j in range(nb):
                    for k in range(nu):
                        v = a_out[j, k] + b[k]
                        a_out[j, k] = v if v > zero else zero
            else:
                for j in range(nb):
                    for k in range(nu):
                        a_out[j, k] += b[k]
        # ---- loss and the delta of the output layer
        out = acts[L]
        dl = deltas[L - 1]
        s = 0.0
        for j in range(nb):
            diff = out[j, 0] - yb[j]
            dl[j, 0] = diff
            s += diff * diff
        loss = 0.5 * s / nb
        if alpha > 0.0:
            w2 = 0.0
            for i in range(L):
                W = Ws[i]
                for a in range(W.shape[0]):
                    for c in range(W.shape[1]):
                        w2 += W[a, c] * W[a, c]
            loss += 0.5 * alpha * w2 / nb
        acc += loss * nb
        # ---- backward pass (all gradients with the weights of before the update)
        for i in range(L - 1, -1, -1):
            dlt = deltas[i][:nb]
            np.dot(acts[i][:nb].T, dlt, gWs[i])
            gb = gbs[i]
            nu = gb.shape[0]
            for k in range(nu):
                gb[k] = zero
            for j in range(nb):
                for k in range(nu):
                    gb[k] += dlt[j, k]
            if i > 0:
                dprev = deltas[i - 1][:nb]
                np.dot(dlt, Ws[i].T, dprev)
                a = acts[i]
                for j in range(nb):
                    for k in range(dprev.shape[1]):
                        dprev[j, k] = dprev[j, k] if a[j, k] != zero else zero
        # ---- Adam step: one loop over the flat vectors (the gradients were written into G through gWs, gbs)
        t += 1
        scal[0] = lr * np.sqrt(1.0 - b2 ** t) / (1.0 - b1 ** t)
        neg_lr = -scal[0]
        if alpha > 0.0:
            for p in range(n_weights):
                G[p] += falpha * P[p]
        if flush > 0.0:
            for p in range(n_par):
                gg = G[p] / fnb
                if abs(gg) < fgtiny:
                    gg = zero
                mm = fb1 * M[p] + fomb1 * gg
                if abs(mm) < ftiny:
                    mm = zero
                vv = fb2 * V[p] + fomb2 * (gg * gg)
                if vv < ftiny:
                    vv = zero
                M[p] = mm
                V[p] = vv
                P[p] += neg_lr * mm / (np.sqrt(vv) + feps)
        else:
            for p in range(n_par):
                gg = G[p] / fnb
                mm = fb1 * M[p] + fomb1 * gg
                vv = fb2 * V[p] + fomb2 * (gg * gg)
                M[p] = mm
                V[p] = vv
                P[p] += neg_lr * mm / (np.sqrt(vv) + feps)
        start += nb
    return acc, t


def cache_dir():
    """Directory of the numba on-disk cache of the kernel ('' = numba's default)."""
    d = os.environ.get('FAST_MLP_CACHE_DIR')
    if not d and os.environ.get('PYORBIT_FAST_CACHE_DIR'):
        d = os.path.join(os.environ['PYORBIT_FAST_CACHE_DIR'], 'fast_mlp')
    return d or ''


def _get_kernel():
    """The numba-compiled epoch routine, or None when numba (or its BLAS support) cannot be used."""
    global _KERNEL, _KERNEL_ERROR
    if _KERNEL is None:
        try:
            import numba
            d = cache_dir()
            old = numba.config.CACHE_DIR
            try:
                if d:
                    os.makedirs(d, exist_ok=True)
                    numba.config.CACHE_DIR = d      # the cache locator is chosen when the decorator runs
                # error_model='numpy': a division by zero gives inf / nan as in numpy (and in sklearn) instead of
                # raising ZeroDivisionError; without the hidden zero tests the Adam loop can be vectorised
                _KERNEL = numba.njit(cache=True, nogil=True, error_model='numpy')(_epoch_py)
            finally:
                numba.config.CACHE_DIR = old
        except Exception as error:      # numba missing or broken: the numpy back end is used instead
            _KERNEL = False
            _KERNEL_ERROR = repr(error)
    return _KERNEL or None


# ----------------------------------------------------------------------------------------------------------------
# numpy kernel: one epoch (same arithmetic, array by array)
# ----------------------------------------------------------------------------------------------------------------
def _epoch_numpy(X, y, idx, batch_size, Ws, bs, gWs, gbs, acts, deltas, yb, hyp, t, scal, P, G, M, V, n_weights):
    n = idx.shape[0]
    L = len(Ws)
    dtype = X.dtype.type
    lr, b1, b2, eps, alpha = (float(h) for h in hyp[:5])
    fb1, fomb1, fb2, fomb2, feps = dtype(b1), dtype(1.0 - b1), dtype(b2), dtype(1.0 - b2), dtype(eps)
    w1 = np.empty_like(P)
    w2 = np.empty_like(P)
    masks = [np.empty(a.shape, dtype=bool) for a in acts]
    acc = 0.0
    for start in range(0, n, batch_size):
        nb = min(batch_size, n - start)
        full = nb == batch_size
        batch = idx[start:start + nb]
        a = [None] * (L + 1)
        dl = [None] * L
        if full:
            np.take(X, batch, axis=0, out=acts[0], mode='clip')    # 'clip': no buffering; the indices are valid
            a[0] = acts[0]
        else:
            a[0] = X[batch]
        y_batch = y[batch]
        for i in range(L):
            a[i + 1] = acts[i + 1] if full else acts[i + 1][:nb]
            np.dot(a[i], Ws[i], out=a[i + 1])
            a[i + 1] += bs[i]
            if i < L - 1:
                np.maximum(a[i + 1], 0, out=a[i + 1])
        dl[L - 1] = deltas[L - 1] if full else deltas[L - 1][:nb]
        np.subtract(a[L][:, 0], y_batch, out=dl[L - 1][:, 0])
        diff = dl[L - 1][:, 0]
        loss = 0.5 * float(np.dot(diff, diff)) / nb
        if alpha > 0.0:
            loss += 0.5 * alpha * sum(float(np.dot(W.ravel(), W.ravel())) for W in Ws) / nb
        acc += loss * nb
        for i in range(L - 1, -1, -1):
            np.dot(a[i].T, dl[i], out=gWs[i])
            np.sum(dl[i], axis=0, out=gbs[i])
            if i > 0:
                dl[i - 1] = deltas[i - 1] if full else deltas[i - 1][:nb]
                np.dot(dl[i], Ws[i].T, out=dl[i - 1])
                mask = masks[i] if full else masks[i][:nb]
                np.not_equal(a[i], 0, out=mask)
                dl[i - 1] *= mask
        t += 1
        neg_lr = dtype(-lr * np.sqrt(1.0 - b2 ** t) / (1.0 - b1 ** t))
        fnb = dtype(nb)
        # Adam on the flat vectors (Ws, bs are views of P; gWs, gbs views of G), sklearn's order of operations
        if alpha > 0.0:
            np.multiply(P[:n_weights], dtype(alpha), out=w1[:n_weights])
            G[:n_weights] += w1[:n_weights]
        G /= fnb
        M *= fb1
        np.multiply(G, fomb1, out=w1)
        M += w1
        V *= fb2
        np.multiply(G, G, out=w1)
        w1 *= fomb2
        V += w1
        np.sqrt(V, out=w1)
        w1 += feps
        np.multiply(M, neg_lr, out=w2)
        w2 /= w1
        P += w2
    return acc, t


# ----------------------------------------------------------------------------------------------------------------
# the trainer
# ----------------------------------------------------------------------------------------------------------------
def _sklearn_train(x, y, neural_network_kwargs, random_state):
    """What nautilus.neural.train_network does (the original)."""
    from sklearn.neural_network import MLPRegressor
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        return MLPRegressor(random_state=random_state, **neural_network_kwargs).fit(x, y)


def _unsupported(net, x, y):
    """Reason why this call cannot be handled here, or None."""
    if net.solver != 'adam':
        return 'solver {0!r}'.format(net.solver)
    if net.activation != 'relu':
        return 'activation {0!r}'.format(net.activation)
    if net.early_stopping:
        return 'early_stopping'
    if net.warm_start:
        return 'warm_start'
    if getattr(net, 'loss', 'squared_error') != 'squared_error':
        return 'loss {0!r}'.format(net.loss)
    if not isinstance(x, np.ndarray) or x.ndim != 2:
        return 'x is not a 2-d numpy array'
    if not (isinstance(y, np.ndarray) and (y.ndim == 1 or (y.ndim == 2 and y.shape[1] == 1))):
        return 'y is not a vector'
    if not isinstance(net.random_state, (int, np.integer)) and net.random_state is not None:
        return 'random_state is not an integer'
    if net.batch_size != 'auto' and not isinstance(net.batch_size, (int, np.integer)):
        return 'batch_size {0!r}'.format(net.batch_size)
    return None


def train(x, y, neural_network_kwargs, random_state, backend=None, dtype=None, n_threads=None,
          return_state=False):
    """Train one network; see the module docstring. Returns a fitted sklearn MLPRegressor
    (with return_state=True: (network, dict with the timing and the back end that was really used))."""
    from sklearn.neural_network import MLPRegressor

    backend = CONFIG['backend'] if backend is None else backend
    dtype = np.dtype(CONFIG['dtype'] if dtype is None else dtype)
    n_threads = CONFIG['n_threads'] if n_threads is None else int(n_threads)
    t_start = time.perf_counter()
    c_start = time.process_time()

    net = MLPRegressor(random_state=random_state, **neural_network_kwargs)
    reason = 'backend sklearn' if backend == 'sklearn' else _unsupported(net, x, y)
    if reason is None and (not np.all(np.isfinite(x)) or not np.all(np.isfinite(y))):
        reason = 'non-finite input'             # let sklearn raise its own error
    if reason is not None:
        if backend != 'sklearn':
            FALLBACK['calls'] += 1
            FALLBACK['last_reason'] = reason
        net = _sklearn_train(x, y, neural_network_kwargs, random_state)
        state = dict(backend='sklearn', dtype='float64', reason=reason, wall=time.perf_counter() - t_start,
                     cpu=time.process_time() - c_start)
        LAST.clear()
        LAST.update(state)
        return (net, state) if return_state else net

    kernel = _get_kernel() if backend == 'numba' else None
    used = 'numba' if kernel is not None else 'numpy'
    if kernel is None:
        kernel = _epoch_numpy

    X = np.ascontiguousarray(x, dtype=dtype)
    yv = np.ascontiguousarray(np.asarray(y).reshape(-1), dtype=dtype)
    n, d = X.shape
    hidden = net.hidden_layer_sizes
    hidden = [int(h) for h in (hidden if hasattr(hidden, '__iter__') else [hidden])]
    if any(h <= 0 for h in hidden):
        raise ValueError('hidden_layer_sizes must be > 0, got %s.' % hidden)
    units = [d] + hidden + [1]
    L = len(units) - 1
    batch_size = min(200, n) if net.batch_size == 'auto' else int(np.clip(net.batch_size, 1, n))

    # ---- initialisation: sklearn's _init_coef, same generator, same order of draws
    # All parameters live in one flat vector P (first all weights, then all biases); Ws[i], bs[i] are views of it,
    # gWs[i], gbs[i] the same views of the gradient vector G; M, V are the Adam moments. So the Adam step is one loop.
    rs = np.random.RandomState(random_state)
    w_size = [units[i] * units[i + 1] for i in range(L)]
    n_weights = int(sum(w_size))
    n_par = n_weights + int(sum(units[1:]))
    P = np.zeros(n_par, dtype=dtype)
    G = np.zeros(n_par, dtype=dtype)
    M = np.zeros(n_par, dtype=dtype)
    V = np.zeros(n_par, dtype=dtype)
    w_off = np.concatenate([[0], np.cumsum(w_size)]).astype(int)
    b_off = n_weights + np.concatenate([[0], np.cumsum(units[1:])]).astype(int)
    Ws = tuple(P[w_off[i]:w_off[i + 1]].reshape(units[i], units[i + 1]) for i in range(L))
    bs = tuple(P[b_off[i]:b_off[i + 1]] for i in range(L))
    gWs = tuple(G[w_off[i]:w_off[i + 1]].reshape(units[i], units[i + 1]) for i in range(L))
    gbs = tuple(G[b_off[i]:b_off[i + 1]] for i in range(L))
    for i in range(L):
        bound = np.sqrt(6.0 / (units[i] + units[i + 1]))
        Ws[i][...] = rs.uniform(-bound, bound, (units[i], units[i + 1]))
        bs[i][...] = rs.uniform(-bound, bound, units[i + 1])
    acts = tuple(np.zeros((batch_size, u), dtype=dtype) for u in units)
    deltas = tuple(np.zeros((batch_size, u), dtype=dtype) for u in units[1:])
    yb = np.zeros(batch_size, dtype=dtype)
    scal = np.zeros(1, dtype=dtype)
    flush = CONFIG.get('flush', 'auto')
    flush = FLUSH_AUTO[dtype.name] if flush in ('auto', None) else float(flush)      # subnormal guard, 0 = off
    hyp = np.array([net.learning_rate_init, net.beta_1, net.beta_2, net.epsilon, net.alpha, flush],
                   dtype=np.float64)

    max_iter = int(net.max_iter)
    tol = float(net.tol)
    patience = int(net.n_iter_no_change)
    sample_idx = np.arange(n, dtype=np.int64)
    loss_curve = []
    best_loss = np.inf
    no_improvement = 0
    n_iter = 0
    t = 0

    def run():
        nonlocal sample_idx, best_loss, no_improvement, n_iter, t
        for _ in range(max_iter):
            if net.shuffle:
                # sklearn.utils.shuffle(sample_idx, random_state=rs): a new permutation applied to the old order
                indices = np.arange(n)
                rs.shuffle(indices)
                sample_idx = sample_idx[indices]
            acc, t = kernel(X, yv, sample_idx, batch_size, Ws, bs, gWs, gbs, acts, deltas, yb, hyp, t, scal,
                            P, G, M, V, n_weights)
            n_iter += 1
            loss = np.float64(acc) / n              # numpy float64, as sklearn's loss_ and loss_curve_ entries
            loss_curve.append(loss)
            if loss > best_loss - tol:
                no_improvement += 1
            else:
                no_improvement = 0
            if loss < best_loss:
                best_loss = loss
            if no_improvement > patience:
                break
            if n_iter == max_iter:
                from sklearn.exceptions import ConvergenceWarning
                warnings.warn("Stochastic Optimizer: Maximum iterations (%d) reached and the optimization "
                              "hasn't converged yet." % max_iter, ConvergenceWarning)

    limits = None
    try:
        from threadpoolctl import threadpool_limits
        limits = threadpool_limits(limits=max(1, n_threads))
    except Exception:
        pass
    try:
        run()
    finally:
        if limits is not None:
            limits.restore_original_limits()

    weights = [np.array(W, dtype=np.float64) for W in Ws] + [np.array(b, dtype=np.float64) for b in bs]   # copies
    if not all(np.isfinite(w).all() for w in weights):
        raise ValueError('Solver produced non-finite parameter weights. The input data may contain large values '
                         'and need to be preprocessed.')

    # ---- an ordinary fitted MLPRegressor
    net.n_features_in_ = int(d)
    net.n_outputs_ = 1
    net.n_layers_ = L + 1
    net.out_activation_ = 'identity'
    net.coefs_ = weights[:L]
    net.intercepts_ = weights[L:]
    net.n_iter_ = int(n_iter)
    net.t_ = int(n_iter) * int(n)
    net.loss_ = loss_curve[-1]
    net.loss_curve_ = loss_curve
    net.best_loss_ = best_loss
    net._no_improvement_count = int(no_improvement)
    net.validation_scores_ = None
    net.best_validation_score_ = None

    if return_state:        # diagnostics: non-zero values below the smallest normal number of the working precision
        tiny = np.finfo(dtype).tiny
        LAST_ARRAYS.clear()
        LAST_ARRAYS.update(subnormal={name: int(np.count_nonzero((np.abs(a) < tiny) & (a != 0)))
                                      for name, a in (('P', P), ('G', G), ('M', M), ('V', V))},
                           subnormal_acts=int(sum(np.count_nonzero((np.abs(a) < tiny) & (a != 0)) for a in acts)),
                           subnormal_deltas=int(sum(np.count_nonzero((np.abs(a) < tiny) & (a != 0))
                                                    for a in deltas)),
                           below_1e30={name: int(np.count_nonzero((np.abs(a) < 1e-30) & (a != 0)))
                                       for name, a in (('G', G), ('M', M), ('V', V))},
                           zero_G=int(np.count_nonzero(G == 0)), n_par=int(n_par))
    state = dict(backend=used, dtype=dtype.name, reason=None, n_threads=n_threads, epochs=int(n_iter),
                 wall=time.perf_counter() - t_start, cpu=time.process_time() - c_start)
    LAST.clear()
    LAST.update(state)
    return (net, state) if return_state else net


# ---- drop-in functions: f(x, y, neural_network_kwargs, random_state) -> MLPRegressor ---------------------------
def train_network(x, y, neural_network_kwargs, random_state):
    """nautilus.neural.train_network with the back end and precision of fast_mlp.CONFIG."""
    return train(x, y, neural_network_kwargs, random_state)


def train_network_numba_f32(x, y, neural_network_kwargs, random_state):
    return train(x, y, neural_network_kwargs, random_state, backend='numba', dtype='float32')


def train_network_numba_f64(x, y, neural_network_kwargs, random_state):
    return train(x, y, neural_network_kwargs, random_state, backend='numba', dtype='float64')


def train_network_numpy_f32(x, y, neural_network_kwargs, random_state):
    return train(x, y, neural_network_kwargs, random_state, backend='numpy', dtype='float32')


def train_network_numpy_f64(x, y, neural_network_kwargs, random_state):
    return train(x, y, neural_network_kwargs, random_state, backend='numpy', dtype='float64')


def warmup(dtypes=None, hidden_layer_sizes=(100, 50, 20), verbose=False):
    """Compile (or load from the on-disk cache) the numba kernel for the given precisions and network depth.
    Call it in the main process before the pool is created: forked workers then inherit the compiled code.
    Returns the seconds it took per precision ({} when the numba back end is not available)."""
    if _get_kernel() is None:
        if verbose:
            print('fast_mlp: numba kernel not available ({0}); the numpy back end will be used'.format(
                _KERNEL_ERROR))
        return {}
    took = {}
    rng = np.random.RandomState(0)
    x = rng.standard_normal((64, 3))
    y = rng.uniform(size=64)
    kwargs = dict(hidden_layer_sizes=tuple(hidden_layer_sizes), alpha=0, learning_rate_init=1e-2, max_iter=2, tol=0,
                  n_iter_no_change=10)
    for name in (dtypes or (CONFIG['dtype'],)):
        t0 = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            train(x, y, kwargs, 0, backend='numba', dtype=name)
        took[np.dtype(name).name] = time.perf_counter() - t0
        if verbose:
            print('fast_mlp: kernel for {0} ready in {1:.2f} s (cache: {2})'.format(
                name, took[np.dtype(name).name], cache_dir() or 'numba default'))
    return took


def install(backend=None, dtype=None, n_threads=None, do_warmup=True, verbose=False):
    """Replace nautilus.neural.train_network by this module's trainer (for the driver). Returns the original."""
    import nautilus.neural
    configure(backend=backend, dtype=dtype, n_threads=n_threads)
    original = nautilus.neural.train_network
    if do_warmup and CONFIG['backend'] == 'numba':
        warmup(verbose=verbose)
    nautilus.neural.train_network = train_network
    return original
