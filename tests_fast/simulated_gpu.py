"""Run a script with the `gpu: true` code of PyORBIT 12 switched on while JAX stays on the CPU.

    python simulated_gpu.py SCRIPT [arguments]        e.g.  simulated_gpu.py $TREE/bin/pyorbit_run emcee X.yaml

For CPU nodes, which have no GPU: gpu_backend.initialize() is replaced by a function that sets the "GPU enabled"
state without asking for a GPU.  Everything PyORBIT 12 does differently with gpu: true is then executed (the JAX
Keplerians, the residuals as JAX arrays, a single process, and in this tree the batched tinygp likelihood without
a request), on the CPU.  It tests that code path, not the arithmetic of a GPU: use a YAML file WITHOUT gpu: true.
"""
import sys
import runpy

import jax
import pyorbit.common.gpu_backend as gpu_backend


def initialize(parameters=None):
    jax.config.update('jax_enable_x64', True)
    gpu_backend._enabled = True
    gpu_backend._device = jax.devices('cpu')[0]
    gpu_backend._verbose = False
    gpu_backend._initialized = True
    print('[simulated_gpu] gpu_enabled() is True, JAX on', jax.default_backend())
    return True


gpu_backend.initialize = initialize
sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name='__main__')
