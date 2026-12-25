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

    def test_common_dilution_is_shared_by_two_light_curves(self):
        config = {
            'inputs': {
                name: {'kind': 'photometry', 'models': ['contamination', 'normalization']}
                for name in ('first', 'second')
            },
            'common': {
                'contamination': {
                    'type': 'dilution_factor',
                    'priors': {'d_factor': ['Gaussian', 0.25, 0.03]},
                },
            },
            'models': {
                'normalization': {'model': 'local_normalization_factor', 'fixed': {'n_factor': 0.8}},
            },
            'parameters': {'reference_time': 2459750.0},
            'solver': {},
            'output': 'common_dilution_test',
        }
        times = 2459750.0 + np.linspace(0.0, 1.0, 9)
        first = np.column_stack((
            times, np.linspace(0.97, 1.03, 9), np.full(9, 0.02), np.full((9, 3), -1.0),
        ))
        second = first.copy()
        second[:, 0] += 2.0
        second[:, 1] += 0.01

        mc = ModelContainerEmcee()
        pars_input(config, mc, {'first': first, 'second': second})
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        self.assertEqual(mc.ndim, 1)
        self.assertTrue(mc.fast_setup(verbose=False, validate=False))

        points = np.array([[0.18], [0.30], [0.25], [-0.01]])
        expected = np.array([mc._log_priors_likelihood_python(point) for point in points])
        self.assertTrue(np.all(np.isfinite(expected[:3])))
        self.assertTrue(np.all(np.isneginf(expected[-1])))
        mc._log_priors_likelihood_python(points[2])
        for dataset in mc.dataset_dict.values():
            np.testing.assert_allclose(dataset.model, 1.0)
        np.testing.assert_allclose(np.column_stack(mc.fast_logprob_batch(points)), expected,
                                   rtol=1e-9, atol=1e-9)

    def test_cheops_factor_model_with_sampled_scale(self):
        config = {
            'inputs': {'photometry': {'kind': 'photometry', 'models': ['factor', 'normalization']}},
            'common': {},
            'models': {
                'factor': {
                    'model': 'cheops_factormodel',
                    'fit_roll_angle': False,
                    'fit_constant_trend': True,
                    'fixed': {'dfdbg': 0.6},
                    'boundaries': {'scale_factor': [0.8, 1.8]},
                    'priors': {'scale_factor': ['Gaussian', 1.2, 0.2]},
                },
                'normalization': {'model': 'local_normalization_factor', 'fixed': {'n_factor': 1.2}},
            },
            'parameters': {'reference_time': 2459750.0},
            'solver': {},
            'output': 'cheops_factor_test',
        }
        times = 2459750.0 + np.linspace(-1.0, 1.0, 9)
        data = np.column_stack((
            times, np.linspace(0.97, 1.03, 9), np.full(9, 0.02),
            np.full((9, 3), -1.0),
        ))

        mc = ModelContainerEmcee()
        pars_input(config, mc, {'photometry': data})
        mc.dataset_dict['photometry'].ancillary = np.rec.fromarrays(
            (times, np.linspace(10.0, 20.0, 9), np.linspace(50.0, 150.0, 9)),
            names='time,bg,roll_angle',
        )
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        self.assertTrue(mc.fast_setup(verbose=False, validate=False))

        scale = mc.models['factor'].sampler_parameters['photometry']['scale_factor']
        points = np.tile(mc.bounds.mean(axis=1), (2, 1))
        points[:, scale] = [1.0, 1.5]
        expected = np.array([mc._log_priors_likelihood_python(point) for point in points])
        self.assertTrue(np.all(np.isfinite(expected)))
        self.assertNotEqual(expected[0, 1], expected[1, 1])
        np.testing.assert_allclose(np.column_stack(mc.fast_logprob_batch(points)), expected,
                                   rtol=1e-9, atol=1e-9)


if __name__ == '__main__':
    unittest.main()
