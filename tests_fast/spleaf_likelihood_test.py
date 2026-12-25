"""Parity of independent S+LEAF likelihoods with sorted native kernels."""

import unittest
from unittest.mock import patch

import numpy as np

from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input

try:
    import spleaf  # noqa: F401
except ImportError:
    spleaf = None


@unittest.skipIf(spleaf is None, 'S+LEAF unavailable')
class SpleafLikelihoodTest(unittest.TestCase):
    def make_container(self, kind, options, activity_options, error_scale=1.0):
        config = {
            'inputs': {
                'first': {'kind': 'photometry', 'models': ['gp', 'normalization', 'extra_jitter']},
                'second': {'kind': 'photometry', 'models': ['gp', 'normalization', 'extra_jitter']},
            },
            'common': {
                'activity': activity_options,
                'star': {'star_parameters': {'fixed': {'rotation_period': 3.0, 'activity_decay': 9.0}}},
            },
            'models': {
                'gp': {'model': kind, 'common': ['activity', 'star_parameters'], **options},
                'normalization': {'model': 'local_normalization_factor', 'boundaries': {'n_factor': [0.8, 1.2]}},
                'extra_jitter': {'model': 'common_jitter', 'fixed': {'jitter': 0.02}},
            },
            'parameters': {'reference_time': 2459750.0},
            'solver': {},
            'output': 'test_spleaf_likelihood',
        }
        data = {}
        for i, name in enumerate(('first', 'second')):
            size = 43 if i == 0 else 29
            times = np.sort(np.random.default_rng(i).uniform(-4.0, 9.0, size))
            times[9] = times[8]
            jitter_groups = np.arange(size) % 3 - 1 if i == 0 else np.full(size, -1.0)
            rows = np.column_stack((
                2459750.0 + times + 17 * i, 1.0 + 0.1 * np.sin(times),
                error_scale * (0.07 + 0.015 * np.cos(times)), jitter_groups, np.full((size, 2), -1.0),
            ))
            data[name] = rows[::-1].copy() if i == 0 else rows

        mc = ModelContainerEmcee()
        pars_input(config, mc, data)
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        self.assertTrue(mc.fast_setup(verbose=False, validate=False))
        return mc

    def compare(self, mc, points, finite_count):
        expected = np.array([mc._log_priors_likelihood_python(row) for row in points])
        self.assertEqual(np.count_nonzero(np.isfinite(expected[:, 1])), finite_count)
        compiled = np.column_stack(mc.fast_logprob_batch(points))
        scalar = np.array([mc.log_priors_likelihood(row) for row in points])
        np.testing.assert_allclose(compiled, expected, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(compiled, scalar, rtol=2e-15, atol=1e-12)

    def test_esp_uses_native_jitter_groups_and_stellar_hyperparameters(self):
        for harmonics in (0, 4):
            with self.subTest(harmonics=harmonics):
                mc = self.make_container('spleaf_esp', {
                    'n_harmonics': harmonics, 'use_stellar_rotation_period': True,
                    'use_stellar_activity_decay': True, 'rotation_decay_condition': True,
                    'boundaries': {'Hamp': [0.04, 0.25]},
                }, {'boundaries': {'Oamp': [0.15, 0.65]}})
                lo, hi = mc.bounds.T
                rng = np.random.default_rng(116)
                points = lo + (hi - lo) * rng.uniform(0.1, 0.9, (24, mc.ndim))
                points[0, 0] = lo[0]
                self.compare(mc, points, finite_count=23)

    def test_sho_at_and_on_both_sides_of_critical_damping(self):
        mc = self.make_container('spleaf_sho', {
            'use_shared_hyperparameters': True, 'decay_rotation_factor': 0.08,
        }, {
            'fixed': {'sho_scale': 2 * np.pi},
            'boundaries': {'sho_decay': [0.2, 2.0], 'sho_sigma': [0.05, 0.25]},
            'spaces': {'sho_decay': 'Linear'},
        })
        decay = mc.common_models['activity'].sampler_parameters['sho_decay']
        points = np.tile(mc.bounds.mean(axis=1), (6, 1))
        points[:, decay] = [0.3, 0.7, 0.999999, 1.0, 1.000001, 1.8]
        self.compare(mc, points, finite_count=5)


    def test_esp_uses_reference_for_large_variance_contrast(self):
        mc = self.make_container('spleaf_esp', {
            'boundaries': {'Hamp': [0.02, 0.25]},
            'spaces': {'Hamp': 'Linear'},
        }, {
            'fixed': {'Prot': 3.0, 'Pdec': 8.0, 'Oamp': 0.3},
        }, error_scale=0.005)
        first = mc.models['gp'].sampler_parameters['first']['Hamp']
        second = mc.models['gp'].sampler_parameters['second']['Hamp']
        points = np.tile(mc.bounds.mean(axis=1), (2, 1))
        points[:, first] = 0.04
        points[:, second] = [0.04, 0.24]
        reference = mc._log_priors_likelihood_python
        expected = np.array([reference(row) for row in points])
        self.assertTrue(np.all(np.isfinite(expected)))

        with patch.object(mc, '_log_priors_likelihood_python', wraps=reference) as fallback:
            compiled = np.column_stack(mc.fast_logprob_batch(points))
        self.assertEqual(fallback.call_count, 1)
        np.testing.assert_array_equal(fallback.call_args.args[0], points[1])
        np.testing.assert_allclose(compiled, expected, rtol=1e-9, atol=1e-9)


if __name__ == '__main__':
    unittest.main()
