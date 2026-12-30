"""Joint Gaussian prior parity between Dynesty and the MCMC density."""

import contextlib
import copy
import io
import pickle
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.stats import norm, qmc

from pyorbit.classes.model_container_dynesty import ModelContainerDynesty
from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.classes.model_container_nautilus import ModelContainerNautilus
from pyorbit.classes.model_container_ultranest import ModelContainerUltranest
from pyorbit.classes.model_container_ultranest_warmstart import ModelContainerUltranestWarmstart
from pyorbit.samplers.pyorbit_nautilus import _build_nautilus_priors
from pyorbit.subroutines.results_analysis import get_theta_dictionary_for_nautilus
from pyorbit.subroutines.input_parser import pars_input


T0 = 2459000.
PERCENTILES = np.array([0.16, 0.50, 0.84])
MEAN = np.array([10., 10.])
COVARIANCE = np.array([[4., 3.2], [3.2, 4.]])


def write_prior(path, mean, covariance):
    # Four symmetric rows give exactly the specified median and sample covariance.
    offsets = np.vstack((np.eye(2), -np.eye(2))) * np.sqrt(1.5)
    np.savetxt(path, mean + offsets @ np.linalg.cholesky(covariance).T)
    return str(path)


def observations():
    times = T0 + np.linspace(-1., 1., 9)
    return np.column_stack((times, np.zeros(9), np.full(9, 20.), np.full((9, 3), -1.)))


def setup(config, data, container):
    mc = container()
    with contextlib.redirect_stdout(io.StringIO()):
        pars_input(copy.deepcopy(config), mc, data)
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
    return mc


def rv_config(prior_file, bounds, *, fixed=None):
    planet = {
        'orbit': 'circular', 'fixed': {'mean_long': 30., **(fixed or {})},
        'boundaries': dict(zip(('P', 'K'), bounds)),
        'spaces': {'P': 'Log_Base2', 'K': 'Log_Base10'},
        'priors': {'K': ['Gaussian', 2., 0.3],
                   'multivariate': {'file': prior_file, 'parameters': ['K', 'P']}},
    }
    return {
        'output': 'prior_test',
        'inputs': {'rv': {'kind': 'RV', 'models': ['planet_rv']}},
        'common': {'planets': {'b': planet}, 'star': {'star_parameters': {}}},
        'models': {'planet_rv': {'model': 'radial_velocities', 'planets': ['b']}},
        'parameters': {'reference_time': T0},
        'solver': {},
    }


def mcmc_marginals(mc, names):
    planet = mc.common_models['b']
    indices = [planet.sampler_parameters[name] for name in names]
    bins = 1024 if len(indices) == 1 else 256
    edges = [np.linspace(*mc.bounds[index], bins + 1) for index in indices]
    midpoints = [(grid[1:] + grid[:-1]) / 2. for grid in edges]
    log_density = np.empty((bins,) * len(indices))
    theta = mc.bounds.mean(axis=1)
    for index in np.ndindex(log_density.shape):
        theta[indices] = [axis[i] for axis, i in zip(midpoints, index)]
        log_density[index] = planet.return_priors(theta)

    density = np.exp(log_density - np.max(log_density))
    quantile_points = np.tile(theta, (len(PERCENTILES), 1))
    for axis, (index, grid) in enumerate(zip(indices, edges)):
        marginal = density if len(indices) == 1 else density.sum(axis=1 - axis)
        cdf = np.r_[0., np.cumsum(marginal)]
        quantile_points[:, index] = np.interp(PERCENTILES, cdf / cdf[-1], grid)
    values = planet.convert(quantile_points)
    return np.column_stack([values[name] for name in names])


def dynesty_marginals(mc, names):
    cubes = qmc.Sobol(mc.ndim, scramble=True, seed=56).random_base2(15)
    theta = np.array([mc.dynesty_priors(cube) for cube in cubes])
    inside = np.all((mc.bounds[:, 0] < theta) & (theta < mc.bounds[:, 1]), axis=1)
    values = mc.common_models['b'].convert(theta[inside])
    physical = np.column_stack([values[name] for name in names])
    return np.quantile(physical, PERCENTILES, axis=0), np.corrcoef(physical.T)[0, 1]


def nautilus_in_sampler_order(mc, cubes):
    theta_info, _ = get_theta_dictionary_for_nautilus(mc)
    prior = _build_nautilus_priors(mc, theta_info)
    order = np.array([info[0] for info in theta_info.values()])
    return prior.unit_to_physical(cubes[..., order])[..., np.argsort(order)]


class NestedMultivariatePriorTest(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.file = write_prior(self.directory / 'prior.txt', MEAN, COVARIANCE)
        self.data = {'rv': observations()}

    def assert_compiled_prior_parity(self, mc, points):
        points = np.atleast_2d(points)
        reference = [mc._log_priors_likelihood_python(theta) for theta in points]
        self.assertTrue(mc.fast_setup())
        scalar = [mc.log_priors_likelihood(theta) for theta in points]
        batch = np.column_stack(mc.fast_logprob_batch(points))
        np.testing.assert_allclose(scalar, reference, rtol=1e-11, atol=1e-11)
        np.testing.assert_allclose(batch, reference, rtol=1e-11, atol=1e-11)
        saved = mc.include_priors
        try:
            mc.include_priors = True
            np.testing.assert_allclose(mc.fast_log_priors_batch(points), [mc.log_priors(theta) for theta in points],
                                       rtol=1e-11, atol=1e-11)
        finally:
            mc.include_priors = saved

    def test_marginals_with_broad_and_clipping_bounds(self):
        for label, bounds in (
            ('broad', [[0.01, 100.], [0.01, 100.]]),
            ('clipped', [[7., 10.], [9.5, 13.]]),
        ):
            with self.subTest(bounds=label):
                config = rv_config(self.file, bounds)
                mcmc = setup(config, self.data, ModelContainerEmcee)
                nested = setup(config, self.data, ModelContainerDynesty)
                expected = mcmc_marginals(mcmc, ('P', 'K'))
                actual, correlation = dynesty_marginals(nested, ('P', 'K'))
                print(f'{label} MCMC {expected.T.round(4)}\n{label} Dynesty {actual.T.round(4)}', flush=True)
                np.testing.assert_allclose(actual, expected, rtol=0., atol=0.015)
                if label == 'broad':
                    np.testing.assert_allclose(expected[1], MEAN, atol=0.015)
                    self.assertAlmostEqual(correlation, 0.8, delta=0.005)
                cube = np.array([0.35, 0.75])
                np.testing.assert_array_equal(
                    nested.dynesty_priors(cube), nested.dynesty_priors_reference(cube))
                theta = nested.dynesty_priors(np.full(nested.ndim, .55))
                self.assert_compiled_prior_parity(mcmc, theta)
                if nested.check_bounds(theta):
                    expected_likelihood = nested.dynesty_call(theta)
                    nested.include_priors = True
                    self.assertAlmostEqual(nested.dynesty_call(theta), expected_likelihood, places=10)

    def test_nautilus_and_ultranest_marginals_with_clipping_bounds(self):
        config = rv_config(self.file, [[7., 10.], [9.5, 13.]])
        mcmc = setup(config, self.data, ModelContainerEmcee)
        dynesty = setup(config, self.data, ModelContainerDynesty)
        nautilus = setup(config, self.data, ModelContainerNautilus)
        ultranest = setup(config, self.data, ModelContainerUltranest)
        warmstart = setup(config, self.data, ModelContainerUltranestWarmstart)

        names = ('P', 'K')
        expected = mcmc_marginals(mcmc, names)
        cubes = qmc.Sobol(dynesty.ndim, scramble=True, seed=56).random_base2(15)
        reference = np.array([dynesty.dynesty_priors(cube) for cube in cubes])
        accepted = np.all((dynesty.bounds[:, 0] < reference) & (reference < dynesty.bounds[:, 1]), axis=1)
        for label, mc, points in (
            ('Nautilus', nautilus, nautilus_in_sampler_order(nautilus, cubes)),
            ('UltraNest', ultranest, ultranest.ultranest_transform(cubes)),
            ('UltraNest warm-start', warmstart, warmstart.ultranest_transform(cubes)),
        ):
            with self.subTest(sampler=label):
                inside = np.all((mc.bounds[:, 0] < points) & (points < mc.bounds[:, 1]), axis=1)
                np.testing.assert_array_equal(inside, accepted)
                np.testing.assert_allclose(points[inside], reference[accepted], rtol=2e-14, atol=2e-14)
                values = mc.common_models['b'].convert(points[inside])
                actual = np.quantile(np.column_stack([values[name] for name in names]), PERCENTILES, axis=0)
                print(f'{label} clipped quantiles {actual.T.round(4)}', flush=True)
                np.testing.assert_allclose(actual, expected, rtol=0., atol=0.015)

        # A Gaussian can draw negative physical values for a log-sampled parameter.
        # UltraNest must receive finite coordinates and a finite rejection likelihood.
        point = ultranest.ultranest_transform(np.array([.5, 1.e-10]))
        self.assertTrue(np.all(np.isfinite(point)))
        self.assertFalse(ultranest.check_bounds(point))
        self.assertEqual(ultranest.ultranest_call(point), -0.5e10)

    def test_nautilus_joint_prior_preserves_named_column_order(self):
        config = rv_config(self.file, [[1., 20.], [1., 20.]])
        rv = observations()
        rv[:, 3] = 0.  # The dataset's free jitter appears first in Nautilus.
        data = {'rv': rv}
        nautilus = setup(config, data, ModelContainerNautilus)
        dynesty = setup(config, data, ModelContainerDynesty)
        theta_info, _ = get_theta_dictionary_for_nautilus(nautilus)
        order = np.array([info[0] for info in theta_info.values()])
        self.assertFalse(np.array_equal(order, np.arange(nautilus.ndim)))
        prior = _build_nautilus_priors(nautilus, theta_info)
        cube = np.array([.42, .65, .25])
        dictionary = prior.unit_to_dictionary(cube[order])
        actual = np.array([dictionary[key] for key in theta_info])[np.argsort(order)]
        np.testing.assert_allclose(actual, dynesty.dynesty_priors(cube))

    def test_condition_on_a_fixed_parameter(self):
        config = rv_config(self.file, [[1., 20.], [1., 20.]], fixed={'P': 11.2})
        mcmc = setup(config, self.data, ModelContainerEmcee)
        nested = setup(config, self.data, ModelContainerDynesty)
        self.assertEqual(nested.ndim, 1)
        expected = mcmc_marginals(mcmc, ('K',))[:, 0]
        analytic = norm.ppf(PERCENTILES, loc=10.96, scale=1.2)
        actual = np.array([nested.common_models['b'].convert(nested.dynesty_priors([u]))['K']
                           for u in PERCENTILES])
        np.testing.assert_allclose(actual, analytic, atol=1e-10)
        np.testing.assert_allclose(actual, expected, atol=2e-4)
        self.assert_compiled_prior_parity(nested, [nested.dynesty_priors([u]) for u in PERCENTILES])

    def test_stellar_mass_radius_prior_with_roadrunner(self):
        try:
            from pytransit import RoadRunnerModel  # noqa: F401
        except ImportError:
            self.skipTest('PyTransit RoadRunner unavailable')
        file = write_prior(self.directory / 'stellar.txt', [1., 1.], [[.01, .005], [.005, .01]])
        config = {
            'output': 'prior_test',
            'inputs': {'lc': {'kind': 'Phot', 'models': ['transit']}},
            'common': {
                'planets': {'b': {'orbit': 'circular', 'use_time_inferior_conjunction': True,
                                  'fixed': {'P': 5., 'Tc': T0, 'R_Rs': .08, 'b': .2}}},
                'star': {'star_parameters': {'boundaries': {'mass': [.8, 1.2], 'radius': [.8, 1.2]},
                                              'priors': {'multivariate': {'file': file, 'parameters': ['mass', 'radius']}}},
                         'ld': {'model': 'ld_quadratic', 'fixed': {'ld_c1': .2, 'ld_c2': .15}}},
            },
            'models': {'transit': {'model': 'pytransit_transit', 'planets': ['b'], 'limb_darkening': 'ld'}},
            'parameters': {'reference_time': T0},
            'solver': {},
        }
        times = T0 + np.linspace(-.15, .15, 101)
        data = np.column_stack((times, np.ones_like(times), np.full_like(times, .001),
                                np.full((times.size, 3), -1.)))
        nested = setup(config, {'lc': data}, ModelContainerDynesty)
        points = nested.nested_prior_transform([[.5, .5], [.2, .8], [.8, .2]])
        self.assert_compiled_prior_parity(nested, points)
        self.assertGreater(np.ptp([nested.dynesty_call(theta) for theta in points]), 1.)

    def test_dataset_prior_uses_only_its_own_parameter_indices(self):
        config = {
            'output': 'prior_test',
            'inputs': {name: {'kind': 'RV', 'models': ['trend']} for name in ('one', 'two')},
            'common': {},
            'models': {'trend': {
                'model': 'local_polynomial_trend', 'order': 2,
                'boundaries': {'poly_c1': [1., 21.], 'poly_c2': [1., 21.]},
                'one': {'priors': {'multivariate': {'file': self.file, 'parameters': ['poly_c2', 'poly_c1']}}},
            }},
            'parameters': {'reference_time': T0},
            'solver': {},
        }
        nested = setup(config, {name: observations() for name in ('one', 'two')}, ModelContainerDynesty)
        trend = nested.models['trend']
        cube = np.linspace(.15, .85, nested.ndim)
        theta = nested.dynesty_priors(cube)
        indices = [trend.sampler_parameters['one'][name] for name in ('poly_c2', 'poly_c1')]
        expected = MEAN + np.linalg.cholesky(COVARIANCE) @ norm.ppf(cube[indices])
        np.testing.assert_allclose(theta[indices], expected)
        for index in trend.sampler_parameters['two'].values():
            np.testing.assert_allclose(theta[index], 1. + 20. * cube[index])
        self.assert_compiled_prior_parity(nested, theta)

    def test_derived_member_is_applied_as_a_conditional_density(self):
        mean = [10., 0.3]
        covariance = np.array([[4., 0.12], [0.12, 0.01]])
        file = write_prior(self.directory / 'derived.txt', mean, covariance)
        config = rv_config(file, [[5., 15.], [1., 20.]], fixed={'K': 10.})
        planet = config['common']['planets']['b']
        planet['orbit'] = 'keplerian'
        planet['priors']['multivariate']['parameters'] = ['P', 'e']
        nested = setup(config, self.data, ModelContainerDynesty)
        cube = np.full(nested.ndim, .6)
        model = nested.common_models['b']
        theta = nested.dynesty_priors(cube)
        values = model.convert(theta)
        np.testing.assert_allclose(values['P'], norm.ppf(.6, 10., 2.))
        self.assertTrue(nested.check_bounds(theta))
        self.assert_compiled_prior_parity(nested, theta)
        base_likelihood = nested.log_priors_likelihood(theta, return_priors=False)
        conditional = norm.logpdf(values['e'], loc=.3 + covariance[1, 0] / 4. * (values['P'] - 10.),
                                  scale=np.sqrt(.01 - covariance[1, 0] ** 2 / 4.))
        self.assertAlmostEqual(nested.dynesty_call(theta) - base_likelihood, conditional)
        for container, method in (
            (ModelContainerNautilus, 'nautilus_call'),
            (ModelContainerUltranest, 'ultranest_call'),
            (ModelContainerUltranestWarmstart, 'ultranest_call'),
        ):
            with self.subTest(container=container.__name__):
                other = setup(config, self.data, container)
                self.assertAlmostEqual(getattr(other, method)(theta) - base_likelihood, conditional)
                self.assert_compiled_prior_parity(other, theta)
                if container is ModelContainerNautilus:
                    points = np.array([theta, nested.dynesty_priors(np.full(nested.ndim, .7)),
                                       other.bounds[:, 0]])
                    for include_priors in (False, True):
                        other.include_priors = include_priors
                        expected = [other.nautilus_call(point) for point in points]
                        np.testing.assert_allclose(other.nautilus_call_batch(points), expected,
                                                   rtol=1e-11, atol=1e-11)

    def test_checkpoint_version_and_pickle_round_trip(self):
        config = rv_config(self.file, [[1., 20.], [1., 20.]])
        nested = setup(config, self.data, ModelContainerDynesty)
        with self.assertRaisesRegex(ValueError, 'checkpoint predates joint prior transforms'):
            nested.prepare_dynesty_joint_priors(resuming=True, saved_model=nested)
        self.assertTrue(nested.prepare_dynesty_joint_priors(resuming=False, saved_model=None))
        restored = pickle.loads(pickle.dumps(nested))
        self.assertFalse(restored.prepare_dynesty_joint_priors(resuming=True, saved_model=restored))
        np.testing.assert_array_equal(restored.dynesty_priors([.25, .75]), nested.dynesty_priors([.25, .75]))


if __name__ == '__main__':
    unittest.main()
