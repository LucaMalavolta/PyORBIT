"""The transformation the Nautilus driver of this tree uses for a Gaussian prior on a parameter
sampled in a non-Linear space (_SpaceDistribution) against nested_sampling_prior_compute, the
transformation of the other nested samplers of PyORBIT. nautilus evaluates isf(1 - u), the other
samplers ppf(u): the two differ by the rounding of 1 - u, so the comparison is made to 1e-9
(relative) for u between 1e-6 and 1 - 1e-6. Prints one line per space and PASS or FAIL.

    python nautilus_prior_test.py
"""
import sys

import numpy as np
from scipy.stats import norm

from pyorbit.samplers.pyorbit_nautilus import _SpaceDistribution
from pyorbit.subroutines.common import nested_sampling_prior_compute

rng = np.random.default_rng(20261206)
u = np.concatenate(([1e-6, 1e-3, 0.5, 1 - 1e-3, 1 - 1e-6], 1e-6 + (1 - 2e-6) * rng.random(5000)))
failed = False
for loc, scale in ((0.35, 0.035), (38.0, 5.0)):
    for space in _SpaceDistribution.spaces:
        new = _SpaceDistribution(norm(loc=loc, scale=scale), space).isf(1 - u)
        ref = np.array([nested_sampling_prior_compute(value, 'Gaussian', [loc, scale], space) for value in u])
        difference = float(np.max(np.abs(new - ref) / np.maximum(np.abs(ref), 1e-300)))
        ok = bool(np.all(np.isfinite(new) == np.isfinite(ref))) and difference <= 1e-9
        failed = failed or not ok
        print('    Gaussian({0}, {1}) in {2}: largest relative difference {3:.1e} on {4} values{5}'.format(
            loc, scale, space, difference, u.size, '' if ok else '   <-- differs'))
print('FAIL' if failed else 'PASS')
sys.exit(1 if failed else 0)
