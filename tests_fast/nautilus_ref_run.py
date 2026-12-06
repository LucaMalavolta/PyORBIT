"""Run the Nautilus driver of whatever PyORBIT is first on the path with a random seed and,
optionally, a limit on the number of likelihood calls, without touching its code: the driver takes
nautilus.Sampler when it runs, so a subclass that fills in the two values is put in its place.
Used to compare the driver of this tree (solver/nested_sampling/seed and nautilus_options)
with the one of the unmodified PyORBIT 12, which has neither option.

    python nautilus_ref_run.py SEED N_LIKE_MAX config.yaml        (N_LIKE_MAX 0 = no limit)
"""
import sys

seed, n_like_max, config_file = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]

import nautilus

_Sampler = nautilus.Sampler


class SeededSampler(_Sampler):

    def __init__(self, *args, **kwargs):
        kwargs.setdefault('seed', seed)
        _Sampler.__init__(self, *args, **kwargs)

    def run(self, *args, **kwargs):
        if n_like_max > 0:
            kwargs.setdefault('n_like_max', n_like_max)
        return _Sampler.run(self, *args, **kwargs)


nautilus.Sampler = SeededSampler

import pyorbit
from pyorbit.pyorbit_run import pyorbit_run

print('nautilus_ref_run: PyORBIT from', pyorbit.__file__, '; seed', seed, '; n_like_max', n_like_max, flush=True)

sys.argv = ['pyorbit_run', 'nautilus', config_file]
sys.exit(pyorbit_run())
