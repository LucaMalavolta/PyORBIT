"""The compiled network trainer (pyorbit/samplers/nautilus_fast_mlp.py, nautilus_options: fast_trainer) against
the training nautilus does with scikit-learn (nautilus.neural.train_network), on training sets of the kind
nautilus builds: normalised points in 29 dimensions and a score between 0 and 1, with the network settings of nautilus.

float64: the same algorithm in another order of floating-point sums, so the loss after each of the first 20
epochs must agree to 1e-8 (relative) and the predictions of the trained networks to 0.02 (rms, scores 0 to 1).
float32: the same in single precision: first 20 epochs to 1e-3, predictions to 0.05.
A trained network must also go through nautilus' own emulator object (write / read in a checkpoint).
Prints one line per case and PASS or FAIL.

    python nautilus_trainer_test.py
"""
import sys
import time

import numpy as np

import nautilus.neural as neural

upstream_train = neural.train_network            # taken before anything is installed

from pyorbit.samplers import nautilus_fast_mlp as fast_mlp

fast_mlp.warmup()
rng = np.random.default_rng(20261207)
failed = False
# the settings nautilus gives every network (NeuralNetworkEmulator.train)
kwargs = dict(hidden_layer_sizes=(100, 50, 20), alpha=0, learning_rate_init=1e-2, max_iter=10000, tol=0,
              n_iter_no_change=10)
for n_points, random_state in ((1200, 0), (4000, 3)):
    x = rng.random((n_points, 29))
    x = (x - np.mean(x, axis=0)) / np.std(x, axis=0)          # nautilus trains on normalised points
    r = np.sqrt(np.sum(x[:, :6]**2, axis=1)) / 3.5
    y = np.clip(1.2 - 2.0 * r + 0.05 * rng.standard_normal(n_points), 0, 1)
    x_test = (rng.random((3000, 29)) - 0.5) * np.sqrt(12.0)
    t0 = time.perf_counter()
    ref = upstream_train(x, y, kwargs, random_state)
    t_ref = time.perf_counter() - t0
    p_ref = ref.predict(x_test)
    for dtype, tol_loss, tol_pred in (('float64', 1e-8, 0.02), ('float32', 1e-3, 0.05)):
        t0 = time.perf_counter()
        net = fast_mlp.train(x, y, kwargs, random_state, backend='numba', dtype=dtype)
        t_new = time.perf_counter() - t0
        n = min(20, len(ref.loss_curve_), len(net.loss_curve_))
        a, b = np.array(ref.loss_curve_[:n]), np.array(net.loss_curve_[:n])
        d_loss = float(np.max(np.abs(a - b) / np.abs(a)))
        d_pred = float(np.sqrt(np.mean((net.predict(x_test) - p_ref)**2)))
        ok = d_loss <= tol_loss and d_pred <= tol_pred and np.all(np.isfinite(net.predict(x_test)))
        failed = failed or not ok
        print('    {0} points, {1}: loss of the first {2} epochs agrees to {3:.1e}, predictions to {4:.4f} rms; '
              'epochs {5} / {6}; {7:.2f} s against {8:.2f} s with scikit-learn{9}'.format(
                  n_points, dtype, n, d_loss, d_pred, ref.n_iter_, net.n_iter_, t_new, t_ref,
                  '' if ok else '   <-- outside the tolerance'))

# through nautilus' emulator: train (with the fast trainer installed), write to HDF5, read back, same predictions
import h5py
import os
import tempfile

fast_mlp.install(backend='numba', dtype='float32')
x = rng.random((1500, 29))
y = np.clip(1.5 - 3.0 * np.abs(x[:, 0] - 0.5) - 2.0 * np.abs(x[:, 1] - 0.5), 0, 1)
emulator = neural.NeuralNetworkEmulator.train(x, y, n_networks=4, neural_network_kwargs={}, pool=None)
p_before = emulator.predict(x)
with tempfile.TemporaryDirectory() as folder:
    name = os.path.join(folder, 'emulator.hdf5')
    with h5py.File(name, 'w') as fstream:
        emulator.write(fstream.create_group('emulator'))
    with h5py.File(name, 'r') as fstream:
        again = neural.NeuralNetworkEmulator.read(fstream['emulator'])
ok = np.array_equal(again.predict(x), p_before) and float(np.sqrt(np.mean((p_before - y)**2))) < 0.2
failed = failed or not ok
print('    emulator of 4 networks trained by the fast trainer: written and read back, predictions {0}; rms of the '
      'fit {1:.3f}'.format('equal' if np.array_equal(again.predict(x), p_before) else 'DIFFERENT',
                           float(np.sqrt(np.mean((p_before - y)**2)))))
print('FAIL' if failed else 'PASS')
sys.exit(1 if failed else 0)
