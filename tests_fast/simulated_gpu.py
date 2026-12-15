"""Run a script with the `gpu: true` code of PyORBIT 12 switched on while JAX stays on the CPU.

    python simulated_gpu.py SCRIPT [arguments]        e.g.  simulated_gpu.py $TREE/bin/pyorbit_run emcee X.yaml

For CPU nodes, which have no GPU: gpu_backend.initialize() is replaced by a function that sets the "GPU enabled"
state without asking for a GPU.  Everything PyORBIT 12 does differently with gpu: true is then executed (the JAX
Keplerians, the residuals as JAX arrays, a single process, and in this tree the batched tinygp likelihood without
a request), on the CPU.  It tests that code path, not the arithmetic of a GPU.

Models: the tinygp models, whose gpu: true code is JAX.  The S+LEAF models of gpu: true are CUDA kernels (cupy)
and cannot be simulated.

YAML file: `gpu: true` is not needed (the state is set whatever the file says).  It is needed, together with
`gpu_workers: N`, for the pool of GPU worker processes of dynesty.  Those processes are started with 'spawn': each
one executes the main module again, as __mp_main__, before it does anything else.  This file stays the main module
(the script is executed in a namespace of its own, not through runpy, which would put the script in its place), so
initialize() is replaced in every worker too, and the script itself runs in the main process only.
"""
import sys
import multiprocessing

import jax
import pyorbit.common.gpu_backend as gpu_backend


def initialize(parameters=None):
    jax.config.update('jax_enable_x64', True)
    gpu_backend._enabled = True
    gpu_backend._device = jax.devices('cpu')[0]
    gpu_backend._verbose = False
    gpu_backend._initialized = True
    # one write per message: the workers of a pool start together and share the log
    sys.stdout.write('[simulated_gpu] gpu_enabled() is True, JAX on {0} ({1})\n'.format(
        jax.default_backend(), multiprocessing.current_process().name))
    sys.stdout.flush()
    return True


gpu_backend.initialize = initialize

if __name__ == '__main__':
    sys.argv = sys.argv[1:]
    with open(sys.argv[0], 'rb') as handle:
        code = compile(handle.read(), sys.argv[0], 'exec')
    exec(code, {'__name__': '__main__', '__file__': sys.argv[0], '__builtins__': __builtins__})
