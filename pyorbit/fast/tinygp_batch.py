"""
PyORBIT-fast: the GP term of the tinygp multidimensional quasi-periodic model for a whole
batch of parameter vectors in one JAX call.

PyORBIT 12 evaluates this term once per parameter vector (lnlk_compute -> the jitted
_loss_tinygp of pyorbit.models.tinygp_multidimensional_quasiperiodic_activity): one dense
covariance matrix and one Cholesky factorisation per call, each call with its own transfer
to and from the device. Here the function PyORBIT itself uses to build the GP
(_build_tinygp_multidimensional of that module) is mapped over the rows of a batch with
jax.vmap, so the values are those of the per-vector call (to rounding), and a batch costs
one dispatch. On a V100 with 525 data points: 0.9 ms per vector one at a time, 0.1 ms per
vector in batches of 116 (2026-12-06).

The input of a row is written by the compiled kernel (pyorbit.fast.compiler, GP section):
    [Prot, Pdec, gamma, con_amp of each data set, rot_amp of each data set,
     residuals (n points), variances (n points)]
JAX runs on its default device: the GPU with `gpu: true`, the CPU otherwise.
"""
import os
import sys

import numpy as np

__all__ = ['TinygpBatch']


def _padded(k):
    """Rows of a call: JAX compiles the function once per number of rows, and the number of
    rows changes from call to call (rejected walkers have no GP term). It is therefore
    rounded up, to a multiple of 8 up to 64 and then to eight sizes per factor of two
    (72, 80, ... 128, 144, 160, ...): at most 1/8 more rows than needed, and a handful of
    compilations in a run. The extra rows repeat the first one."""
    if k <= 4:
        return k
    step = 8 if k <= 64 else 1 << ((k - 1).bit_length() - 4)
    return step * ((k + step - 1) // step)


class TinygpBatch(object):

    def __init__(self, model, n_series, n_points):
        import jax
        import jax.numpy as jnp

        module = sys.modules[type(model).__module__]
        build = module._build_tinygp_multidimensional
        X = (jnp.asarray(np.asarray(model._X[0], dtype=np.float64)),
             jnp.asarray(np.asarray(model._X[1]).astype(np.int64)))
        ns, n = int(n_series), int(n_points)
        o_res = 3 + 2 * ns
        o_var = o_res + n

        def one(row):
            y = row[o_res:o_var]
            gp = build(dict(Prot=row[0], Pdec=row[1], gamma=row[2],
                            coeff_prime=row[3:3 + ns], coeff_deriv=row[3 + ns:o_res],
                            diag=row[o_var:o_var + n], X=X, y=y))
            return gp.log_probability(y)

        self._function = jax.jit(jax.vmap(one))
        self.n_points = n
        self.width = o_var + n
        self.backend = 'GPU' if str(jax.default_backend()).lower() in ('gpu', 'cuda') else 'CPU'
        # relative tolerance of the plan's validation on the GP term against the per-vector
        # call of PyORBIT 12: none of its own on the CPU (same routine, the values are
        # identical), 1e-6 on a GPU, which factorises a batch of matrices with another
        # routine than one matrix (the differences grow with the condition number)
        self.rtol = 1.0e-6 if self.backend == 'GPU' else 0.0
        self.n_series = ns
        # rows per call: one array of covariance matrices of at most about 1 GB
        try:
            rows = int(os.environ.get('PYORBIT_FAST_TINYGP_ROWS', '0'))
        except ValueError:
            rows = 0
        self.max_rows = rows if rows > 0 else max(1, int(1.0e9 // (8 * n * n)))

    def __call__(self, rows):
        rows = np.ascontiguousarray(rows, dtype=np.float64)
        m = rows.shape[0]
        out = np.empty(m)
        for start in range(0, m, self.max_rows):
            chunk = rows[start:start + self.max_rows]
            k = chunk.shape[0]
            size = _padded(k)
            if size != k:
                chunk = np.concatenate([chunk, np.repeat(chunk[:1], size - k, axis=0)])
            out[start:start + k] = np.asarray(self._function(chunk), dtype=np.float64)[:k]
        return out
