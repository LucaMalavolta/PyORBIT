"""Parity of compiled photometric systematics and their model composition."""

import unittest

import numpy as np

from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input


class SystematicsTest(unittest.TestCase):
    def test_subset_normalization_and_polynomial_model(self):
        names = {
            'trend': {'model': 'subset_polynomial_trend', 'order': 2, 'unitary_model': True},
            'subset_norm': {'model': 'subset_normalization_factor'},
            'local_norm': {'model': 'local_normalization_factor'},
            'dilution': {'model': 'local_dilution_factor'},
            'offset': {'model': 'common_offset'},
            'jitter': {'model': 'common_jitter'},
        }
        config = {
            'inputs': {'photometry': {'kind': 'photometry', 'models': list(names)}},
            'common': {},
            'models': names,
            'parameters': {'reference_time': 2459750.0},
            'solver': {},
            'output': 'systematics_test',
        }

        data = np.column_stack((
            2459750.0 + np.linspace(-1.0, 1.0, 9), np.linspace(0.97, 1.03, 9),
            np.full(9, 0.02), np.zeros(9), np.zeros(9), [0, 0, 0, -1, 0.5, 1, 1, 1, 1],
        ))
        mc = ModelContainerEmcee()
        pars_input(config, mc, {'photometry': data})
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        self.assertTrue(mc.fast_setup(verbose=False, validate=False))

        rng = np.random.default_rng(42)
        lo, hi = mc.bounds.T
        points = lo + (hi - lo) * (0.25 + 0.5 * rng.random((32, mc.ndim)))
        points[0, 0] = lo[0]
        expected = np.array([mc._log_priors_likelihood_python(point) for point in points])
        self.assertTrue(np.all(np.isfinite(expected[1:])))
        batch = np.column_stack(mc.fast_logprob_batch(points))
        scalar = np.array([mc.log_priors_likelihood(point) for point in points])
        np.testing.assert_allclose(batch, expected, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(batch, scalar, rtol=2e-15, atol=1e-12)


if __name__ == '__main__':
    unittest.main()
