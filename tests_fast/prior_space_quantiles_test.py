"""Compare physical prior quantiles across every supported Dynesty prior and space."""

import contextlib
import io
import unittest

import numpy as np
from scipy.stats import gaussian_kde

from pyorbit.classes.model_container_dynesty import ModelContainerDynesty
from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.common.abstract_common import AbstractCommon
from pyorbit.subroutines.common import nested_sampling_prior_compute


PROBABILITIES = np.array([0.16, 0.50, 0.84])
CUBE = (np.arange(2**17) + 0.5) / 2**17
SPACES = {
    'Linear': np.asarray,
    'Log_Natural': np.log,
    'Log_Base10': np.log10,
    'Log_Base2': np.log2,
    'Logarithmic': np.log2,
    'Sine_Angle': lambda degrees: np.sin(np.deg2rad(degrees)),
    'Cosine_Angle': lambda degrees: np.cos(np.deg2rad(degrees)),
}
ALL_SPACES = {
    'Uniform': [],
    'Gaussian': [10., 4.],
    'Normal': [10., 4.],
    'HalfGaussian': [10., 4.],
    'PositiveHalfGaussian': [10., 4.],
    'NegativeHalfGaussian': [10., 4.],
    'Beta': [2., 3.],
    'BetaDistribution': [2., 3.],
}
LINEAR_ONLY = {
    'Jeffreys': ([0.01, 100.], []),
    'TruncatedJeffreys': ([0.001, 1000.], []),
    'ModifiedJeffreys': ([0., 999.], [1.]),
    'TruncatedModifiedJeffreys': ([0.2, 99.], [0.1]),
    'WhiteNoisePrior': ([0., 99.], [0.1]),
    'TruncatedRayleigh': ([0., 1.], [0.2]),
    'ComplementaryGaussian': ([0., 180.], [65., 12.]),
    'SymmetricGaussian': ([-8., 8.], [2., 0.7]),
    'File': ([0., 8.], gaussian_kde([0.7, 1.1, 1.5, 2.8, 3.1, 3.6, 5., 6.])),
}


class PriorParameter(AbstractCommon):
    model_class = 'test'
    parameters_dictionary = {
        'x': {'bounds': [0.01, 100.], 'priors': ['Uniform', []], 'spaces': 'Linear', 'fixed': 0.},
    }


def setup_prior(kind, space, bounds, pams):
    model = PriorParameter('test')
    model.bounds['x'] = np.asarray(bounds)
    model.spaces['x'] = space
    model.prior_kind['x'] = kind
    model.prior_pams['x'] = pams
    ndim, config = model.define_parameter_properties(
        0, {'bounds': [], 'spaces': [], 'priors': []}, ['x'])
    nested = ModelContainerDynesty()
    nested.ndim = ndim
    nested.bounds = np.asarray(config['bounds'])
    nested.spaces = config['spaces']
    nested.priors = config['priors']
    return model, nested


def mcmc_quantiles(model, kind, space, bounds, pams, compiled):
    # Integrate MCMC density over sampler bins whose edges are spaced in physical
    # units. Using midpoints keeps log/angle transformations away from endpoints.
    lower, upper = bounds
    grid = np.geomspace if lower > 0. and upper / lower >= 50. else np.linspace
    if kind in ('HalfGaussian', 'PositiveHalfGaussian', 'NegativeHalfGaussian') and lower < pams[0] < upper:
        edges = np.r_[grid(lower, pams[0], 4097)[:-1], grid(pams[0], upper, 4097)]
    elif kind in ('ModifiedJeffreys', 'TruncatedModifiedJeffreys', 'WhiteNoisePrior'):
        edges = np.geomspace(lower + pams[0], upper + pams[0], 8193) - pams[0]
    else:
        edges = grid(lower, upper, 8193)
    sampler_edges = SPACES[space](edges)
    points = SPACES[space]((edges[1:] + edges[:-1]) / 2.)
    log_density = np.array([model.return_priors(np.array([point])) for point in points])
    if compiled is not None:
        np.testing.assert_allclose(compiled.fast_log_priors_batch(points[:, None]), log_density,
                                   rtol=2e-12, atol=2e-12)
    mass = np.exp(log_density - np.max(log_density)) * np.abs(np.diff(sampler_edges))
    cdf = np.r_[0., np.cumsum(mass)]
    return np.interp(PROBABILITIES, cdf / cdf[-1], edges)


def dynesty_quantiles(model, nested, kind, space):
    # Dense, stratified cube evaluates the same scalar transform in one call.
    # This also handles decreasing and folded transforms without assumptions
    # about the order of the physical values.
    coeff = nested.priors[0][2]
    theta = nested_sampling_prior_compute(CUBE, kind, coeff, space)
    check = slice(31, None, 1024)
    fast = np.array([nested.dynesty_priors(np.array([u]))[0] for u in CUBE[check]])
    np.testing.assert_allclose(fast, theta[check], rtol=2e-14, atol=2e-14, equal_nan=True)
    lo, hi = nested.bounds[0]
    accepted = theta[(lo < theta) & (theta < hi)]
    physical = model.convert(accepted[:, None])['x']
    positions = (np.arange(physical.size) + 0.5) / physical.size
    return np.interp(PROBABILITIES, positions, np.sort(physical))


class PriorSpaceQuantilesTest(unittest.TestCase):
    def assert_quantiles(self, kind, space, bounds, pams):
        model, nested = setup_prior(kind, space, bounds, pams)
        compiled = None
        if kind not in ('File', 'SymmetricGaussian', 'ComplementaryGaussian'):
            compiled = ModelContainerEmcee()
            compiled.common_models = {'test': model}
            compiled.bounds = nested.bounds
            compiled.ndim = nested.ndim
            self.assertTrue(compiled.fast_setup(verbose=False, validate=False))
        mcmc = mcmc_quantiles(model, kind, space, bounds, pams, compiled)
        dynesty = dynesty_quantiles(model, nested, kind, space)
        error = np.max(np.abs(mcmc - dynesty)) / np.ptp(bounds)
        print(f'{kind:25s} {space:14s} {mcmc.round(6)} {dynesty.round(6)} {error:.3g}', flush=True)
        # Numerical integration, finite sampling of the cube, and (for some
        # Linear priors) Dynesty's interpolated inverse CDF all contribute error.
        np.testing.assert_allclose(mcmc, dynesty, rtol=0., atol=1e-5 * np.ptp(bounds))

    def test_supported_prior_space_matrix(self):
        for kind, pams in ALL_SPACES.items():
            for space in SPACES:
                bounds = [1., 70.] if space in ('Sine_Angle', 'Cosine_Angle') else [0.01, 100.]
                angular_gaussian = space in ('Sine_Angle', 'Cosine_Angle') and kind in ('Gaussian', 'Normal')
                with self.subTest(kind=kind, space=space):
                    self.assert_quantiles(kind, space, bounds, [30., 10.] if angular_gaussian else pams)

        for kind, (bounds, pams) in LINEAR_ONLY.items():
            with self.subTest(kind=kind, space='Linear'):
                self.assert_quantiles(kind, 'Linear', bounds, pams)

    def test_gaussian_near_angular_branch_boundary(self):
        for kind, space, bounds, pams in (
            ('Gaussian', 'Sine_Angle', [60., 90.], [87., 8.]),
            ('Gaussian', 'Cosine_Angle', [0., 30.], [3., 8.]),
            ('PositiveHalfGaussian', 'Sine_Angle', [60., 90.], [78., 8.]),
            ('NegativeHalfGaussian', 'Cosine_Angle', [0., 30.], [12., 8.]),
            ('NegativeHalfGaussian', 'Sine_Angle', [-90., -60.], [-78., 8.]),
            ('PositiveHalfGaussian', 'Cosine_Angle', [150., 180.], [168., 8.]),
        ):
            with self.subTest(kind=kind, space=space):
                self.assert_quantiles(kind, space, bounds, pams)


    def test_linear_only_priors_reject_other_spaces(self):
        for kind, (_, pams) in LINEAR_ONLY.items():
            for space in SPACES:
                if space != 'Linear':
                    with self.subTest(kind=kind, space=space), contextlib.redirect_stdout(io.StringIO()):
                        with self.assertRaises(SystemExit):
                            setup_prior(kind, space, [1., 70.], pams)

    def test_angular_bounds_and_starts(self):
        for space, bounds, invalid, start in (
            ('Sine_Angle', [-90., 90.], [-91., 90.], 60.),
            ('Cosine_Angle', [0., 180.], [0., 181.], 120.),
        ):
            with self.subTest(space=space):
                with self.assertRaisesRegex(ValueError, space):
                    setup_prior('Uniform', space, invalid, [])
                model, _ = setup_prior('Uniform', space, bounds, [])
                model.starts['x'] = start
                theta = np.zeros(1)
                model.define_starting_point(theta)
                np.testing.assert_allclose(model.convert(theta)['x'], start)


if __name__ == '__main__':
    unittest.main()
