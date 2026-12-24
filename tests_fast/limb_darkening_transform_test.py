"""Check the compiled Kipping transformations against the NumPy reference."""

import unittest
from itertools import product

import numpy as np

from pyorbit.fast.compiler import _Slots, _compute_slots
from pyorbit.subroutines.common import get_2var_c1, get_2var_c2


class KippingTransformTest(unittest.TestCase):
    def test_compiled_coefficients_match_numpy(self):
        slots = _Slots()
        indices = [3, 1]
        transforms = (get_2var_c1, get_2var_c2)
        for transform in transforms:
            slots.get(transform, None, indices)

        packed = tuple(np.asarray(field) for field in (slots.op, slots.i0, slots.i1, slots.fix))
        points = list(product((0.0, 0.25, 1.0), (0.0, 0.5, 0.75, 1.0)))
        points.extend(np.random.default_rng(42).random((64, 2)))
        thetas = np.full((len(points), 4), -2.0)
        thetas[:, indices] = points

        compiled = np.empty((len(thetas), len(transforms)))
        for theta, coefficients in zip(thetas, compiled):
            _compute_slots(theta, *packed, coefficients)

        reference = np.column_stack([transform(thetas, None, indices) for transform in transforms])
        np.testing.assert_array_equal(compiled, reference)


if __name__ == '__main__':
    unittest.main()
