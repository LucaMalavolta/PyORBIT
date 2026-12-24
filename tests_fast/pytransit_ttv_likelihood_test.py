"""Compiled priors and RVs for an ephemeris derived from local transit centers."""

import unittest
from unittest.mock import patch

import numpy as np

from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input

try:
    from pyorbit.fast import roadrunner
except ImportError:
    roadrunner = None


@unittest.skipIf(roadrunner is None, 'PyTransit RoadRunner kernels unavailable')
class JointTransitLikelihoodTest(unittest.TestCase):
    def test_individual_transit_centers_set_rv_ephemeris(self):
        ref = 2459000.0
        config = {
            'output': 'test_joint_transit_ephemeris',
            'inputs': {
                'first': {'kind': 'photometry', 'models': ['transit'], 'id_transit': 0},
                'later': {'kind': 'photometry', 'models': ['transit'], 'id_transit': 2},
                'rv': {'kind': 'radial_velocity', 'models': ['rv_model']},
            },
            'models': {
                'transit': {'model': 'pytransit_transit_ttv', 'planets': ['b']},
                'rv_model': {'model': 'radial_velocities', 'planets': ['b']},
            },
            'common': {
                'planets': {'b': {
                    'orbit': 'circular', 'use_linear_ephemeris': True,
                    'boundaries': {'P': [1.95, 2.05], 'K': [8.0, 12.0],
                                   'b': [0.2, 0.5], 'R_Rs': [0.07, 0.12]},
                    'priors': {'P': ['Gaussian', 2.0, 0.03]},
                }},
                'star': {
                    'star_parameters': {'boundaries': {'density': [0.8, 1.2]}},
                    'limb_darkening': {
                        'type': 'ld_quadratic', 'parametrization': 'Kipping',
                        'priors': {'ld_q1': ['Gaussian', 0.42, 0.15],
                                   'ld_q2': ['Gaussian', 0.28, 0.13],
                                   'ld_c1': ['Gaussian', 0.4, 0.1]},
                    },
                },
            },
            'parameters': {'reference_time': ref},
            'solver': {},
        }

        def data(times, y, error):
            n = len(times)
            return np.column_stack((times, y, np.full(n, error),
                                    np.zeros(n), np.zeros(n), np.full(n, -1.0)))

        phase = np.linspace(-0.15, 0.15, 17)
        rv_times = np.linspace(0.3, 5.3, 25)
        observations = {
            'first': data(ref + 1.0 + phase, 1.0 - 0.008 * np.exp(-(phase / 0.04)**2), 0.0003),
            'later': data(ref + 5.0 + phase, 1.0 - 0.008 * np.exp(-(phase / 0.04)**2), 0.0003),
            'rv': data(ref + rv_times, 10.0 * np.sin(np.pi * rv_times), 1.0),
        }
        mc = ModelContainerEmcee()
        pars_input(config, mc, observations)
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        with patch.dict('os.environ', {'PYORBIT_FAST': '1'}):
            self.assertTrue(mc.fast_setup(verbose=False, validate=False))

        transit = next(model for model in mc.models.values()
                       if getattr(model, 'individual_transit_ttv', False))
        later = transit.sampler_parameters['later']['Tc']
        q1 = mc.common_models['limb_darkening'].sampler_parameters['ld_q1']
        center = mc.bounds.mean(axis=1)
        shifted = center.copy()
        shifted[later] += 0.015
        shifted[q1] = 0.34
        outside = center.copy()
        outside[later] += 0.12
        self.assertTrue(mc.check_bounds(shifted))
        self.assertFalse(mc.check_bounds(outside))

        thetas = np.array([center, shifted, outside])
        reference = np.array([mc._log_priors_likelihood_python(theta) for theta in thetas])
        self.assertTrue(np.all(np.isfinite(reference[:2])))
        self.assertTrue(np.all(np.isneginf(reference[2])))
        self.assertNotEqual(mc.log_priors_likelihood(center, rv_only=True)[1],
                            mc.log_priors_likelihood(shifted, rv_only=True)[1])
        np.testing.assert_allclose(np.column_stack(mc.fast_logprob_batch(thetas)), reference,
                                   rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose([mc.log_priors_likelihood(theta) for theta in thetas],
                                   reference, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(mc.fast_log_priors_batch(thetas),
                                   [mc.log_priors(theta) for theta in thetas], rtol=1e-12, atol=1e-12)


if __name__ == '__main__':
    unittest.main()
