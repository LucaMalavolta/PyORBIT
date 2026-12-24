"""Parity of independent compiled Celerite2 Gaussian processes."""

from copy import deepcopy
import unittest
from unittest.mock import patch

import numpy as np

from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input

try:
    import celerite2  # noqa: F401
except ImportError:
    celerite2 = None


_BOUNDS = {
    'sho_scale': [5.0, 7.0], 'sho_decay': [0.2, 4.0], 'sho_sigma': [0.08, 0.4],
    'matern32_scale': [0.3, 5.0], 'matern32_sigma': [0.05, 0.5],
    'Prot': [2.0, 4.0], 'Pdec': [0.4, 8.0],
    'rot_sigma': [0.08, 0.4], 'rot_Q0': [0.2, 3.0], 'rot_deltaQ': [0.2, 3.0], 'rot_fmix': [0.1, 0.9],
    'grn_period': [0.8, 2.0], 'grn_sigma': [0.05, 0.3],
    'grn_k0_period': [0.5, 1.0], 'grn_k0_sigma': [0.05, 0.3],
    'grn_k1_period': [1.2, 2.5], 'grn_k1_sigma': [0.03, 0.2],
    'osc_k0_period': [0.4, 1.2], 'osc_k0_Q0': [0.15, 2.0], 'osc_k0_sigma': [0.05, 0.5],
}


@unittest.skipIf(celerite2 is None, 'Celerite2 unavailable')
class CeleriteLikelihoodTest(unittest.TestCase):
    def make_container(self, models, assignments, stellar_period=None):
        config = {
            'inputs': {
                dataset: {'kind': 'photometry', 'models': ['normalization', *names]}
                for dataset, names in assignments.items()
            },
            'common': {
                'activity': {'boundaries': deepcopy(_BOUNDS)},
                'star': {'star_parameters': {}},
            },
            'models': {
                'normalization': {'model': 'local_normalization_factor', 'boundaries': {'n_factor': [0.8, 1.2]}},
                **{name: {'boundaries': deepcopy(_BOUNDS), **kwargs} for name, kwargs in models.items()},
            },
            'parameters': {'reference_time': 2459750.0},
            'solver': {},
            'output': 'test_celerite_likelihood',
        }
        if stellar_period is not None:
            config['common']['star']['star_parameters']['fixed'] = {'rotation_period': stellar_period}

        data = {}
        for i, dataset in enumerate(assignments):
            times = np.sort(np.random.default_rng(i).uniform(-4.0, 9.0, 43))
            times[9] = times[8]
            data[dataset] = np.column_stack((
                2459750.0 + times + 17 * i, 1.0 + 0.1 * np.sin(times),
                0.07 + 0.015 * np.cos(times), (np.arange(len(times)) >= 15).astype(float),
                np.full((len(times), 2), -1.0),
            ))

        mc = ModelContainerEmcee()
        pars_input(config, mc, data)
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        self.assertTrue(mc.fast_setup(verbose=False, validate=False))
        return mc

    def compare(self, mc, proposals, min_finite):
        expected = np.array([mc._log_priors_likelihood_python(row) for row in proposals])
        self.assertGreaterEqual(np.count_nonzero(np.isfinite(expected[:, 1])), min_finite)
        compiled = np.column_stack(mc.fast_logprob_batch(proposals))
        scalar = np.array([mc.log_priors_likelihood(row) for row in proposals])
        np.testing.assert_allclose(compiled, expected, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(compiled, scalar, rtol=2e-15, atol=1e-12)
        return expected

    def test_all_kernels(self):
        for kind, kwargs in (
            ('celerite2_sho', {'use_shared_scale': True}),
            ('celerite2_matern32', {'use_shared_hyperparameters': True}),
            ('celerite2_rotation', {'use_shared_hyperparameters': True}),
            ('celerite2_granulation_rotation', {}),
            ('celerite2_granulation_oscillation_rotation', {'common_amplitudes': True}),
        ):
            with self.subTest(model=kind):
                mc = self.make_container({'gp': {'model': kind, **kwargs}}, {'first': ['gp'], 'second': ['gp']})
                lo, hi = mc.bounds.T
                rng = np.random.default_rng(16)
                proposals = lo + (hi - lo) * rng.uniform(0.1, 0.9, (32, mc.ndim))
                proposals[0, 0] = lo[0]
                self.compare(mc, proposals, min_finite=31)

    def test_multiple_independent_processes_and_sho_conditions(self):
        models = {
            'sho': {'model': 'celerite2_sho', 'common': 'activity',
                    'use_activity_Prot': True, 'use_activity_Pdec': True,
                    'decay_rotation_factor': 0.8},
            'matern': {'model': 'celerite2_matern32', 'use_stellar_rotation_period': True,
                       'common': ['activity', 'star_parameters']},
            'osc': {'model': 'celerite2_granulation_oscillation_rotation',
                    'rotation_kernels': 0, 'granulation_kernels': 0, 'oscillation_kernels': 1},
        }
        mc = self.make_container(models, {'first': ['sho'], 'second': ['matern'],
                                          'third': ['osc'], 'white_noise': []}, stellar_period=3.0)
        decay = mc.common_models['activity'].sampler_parameters['Pdec']
        proposals = np.tile(mc.bounds.mean(axis=1), (2, 1))
        lo, hi = mc.bounds[decay]
        proposals[:, decay] = [lo + 0.05 * (hi - lo), hi - 0.05 * (hi - lo)]
        result = self.compare(mc, proposals, min_finite=1)
        self.assertTrue(np.isfinite(result[0, 0]))
        self.assertTrue(np.isneginf(result[0, 1]))
        self.assertTrue(np.isfinite(result[1, 1]))


    def test_mat32_with_large_cancellation_uses_reference_for_that_row(self):
        models = {'gp': {'model': 'celerite2_matern32', 'boundaries': {
            'matern32_scale': [0.002, 2.0], 'matern32_sigma': [0.1, 1.0],
        }}}
        mc = self.make_container(models, {'first': ['gp']})
        scale = mc.models['gp'].sampler_parameters['first']['matern32_scale']
        amp = mc.models['gp'].sampler_parameters['first']['matern32_sigma']
        proposals = np.tile(mc.bounds.mean(axis=1), (2, 1))
        proposals[:, scale] = np.log10([1.0, 0.003])
        lo, hi = mc.bounds[amp]
        proposals[1, amp] = hi - 0.01 * (hi - lo)
        dataset = mc.dataset_dict['first']
        for name, index in dataset.sampler_parameters.items():
            if dataset.variable_expanded[name] == 'jitter':
                lo, hi = mc.bounds[index]
                proposals[:, index] = lo + 0.001 * (hi - lo)
        reference = mc._log_priors_likelihood_python
        expected = np.array([reference(row) for row in proposals])
        self.assertTrue(np.all(np.isfinite(expected)))

        with patch.object(mc, '_log_priors_likelihood_python', wraps=reference) as fallback:
            compiled = np.column_stack(mc.fast_logprob_batch(proposals))
        self.assertEqual(fallback.call_count, 1)
        np.testing.assert_array_equal(fallback.call_args.args[0], proposals[1])
        np.testing.assert_allclose(compiled, expected, rtol=1e-9, atol=1e-9)


if __name__ == '__main__':
    unittest.main()
