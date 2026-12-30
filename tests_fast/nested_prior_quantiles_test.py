"""Prior transforms of the nested samplers against the analytic quantiles, and against the density
used by the MCMC samplers (giveback_priors).

    python nested_prior_quantiles_test.py
"""
import contextlib
import io
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.stats import beta, norm

from pyorbit.classes.model_container_dynesty import ModelContainerDynesty
from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input
from pyorbit.subroutines.common import (
    giveback_priors, nested_sampling_prior_compute, nested_sampling_prior_prepare)

T0 = 2459000.
failed = False


def report(name, ok, detail=''):
    global failed
    failed = failed or not ok
    print('    {0}: {1}{2}'.format(name, detail or 'ok', '' if ok else '   <-- FAILED'))


def build(inputs, common, models, data, container=ModelContainerDynesty):
    conf = {'output': 'test', 'inputs': inputs, 'common': dict({'star': {'star_parameters': {}}}, **common),
            'models': models, 'parameters': {'reference_time': T0}, 'solver': {}}
    mc = container()
    with contextlib.redirect_stdout(io.StringIO()):
        pars_input(conf, mc, data)
        mc.model_setup()
        mc.boundaries_setup()
        mc.starting_points_setup()
        mc.initialize_logchi2()
    return mc


def dataset(x, y, e, jitter=-1., offset=-1., subset=-1.):
    return np.column_stack([np.broadcast_to(np.asarray(v, dtype=float), np.shape(x)) for v in (x, y, e, jitter, offset, subset)])


cube = np.array([0.001, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.999])
cases = (('Jeffreys', [0.01, 100.], [0.]), ('Jeffreys', [0.001, 1000.], [0.]), ('ModifiedJeffreys', [0., 999.], [1.]),
         ('WhiteNoisePrior', [0., 99.], [0.1]), ('TruncatedRayleigh', [0., 1.], [0.2]), ('Beta', [0., 0.5], [2., 3.]),
         ('Beta', [0., 1.], [0.867, 3.03]))
for kind, bounds, pams in cases:
    grid = bounds[0] + (bounds[1] - bounds[0]) * np.linspace(0., 1., 400001)[1:-1]
    if kind == 'Jeffreys':
        grid = np.geomspace(*bounds, 400001)
    density = np.exp([giveback_priors(kind, bounds, pams, value) for value in grid[::20]])
    cdf = cumulative_trapezoid(density, grid[::20], initial=0.)
    expected = np.interp(cube, cdf / cdf[-1], grid[::20])
    coeff = nested_sampling_prior_prepare(kind, bounds, pams, 'Linear')
    result = np.array([nested_sampling_prior_compute(value, kind, coeff, 'Linear') for value in cube])
    error = np.max(np.abs(result - expected) / np.maximum(np.abs(expected), 0.02 * (bounds[1] - bounds[0]) if kind != 'Jeffreys' else 0.))
    report('{0} {1} {2}'.format(kind, bounds, pams), error < 0.01, 'largest relative difference {0:.1e}'.format(error))

def rv_fit(space, prior, container):
    planet = {
        'orbit': 'circular', 'fixed': {'P': 5., 'mean_long': 30.},
        'spaces': {'K': space}, 'boundaries': {'K': [0.01, 100.]}, 'priors': {'K': prior},
    }
    return build({'RV': {'kind': 'RV', 'models': ['rv']}}, {'planets': {'b': planet}},
                 {'rv': {'model': 'radial_velocities', 'planets': ['b']}},
                 {'RV': dataset(T0 + np.arange(10.), 0., 1.)}, container)


gaussian = ['Gaussian', 10., 4.]
x = np.array([1., 6., 10., 14.])
for space, to_sampler, derivative_scale in (
    ('Log_Base2', np.log2, np.log(2.)), ('Logarithmic', np.log2, np.log(2.)),
    ('Log_Base10', np.log10, np.log(10.)), ('Log_Natural', np.log, 1.),
    ('Linear', np.copy, None),
):
    mc = rv_fit(space, gaussian, ModelContainerEmcee)
    points = to_sampler(x)[:, None]
    correction = 0. if derivative_scale is None else np.log(x * derivative_scale)
    expected = norm.logpdf(x, *gaussian[1:]) + correction
    python_priors = np.array([mc.log_priors(point) for point in points])
    report(f'{space} Gaussian log density', np.allclose(python_priors, expected))
    compiled = mc.fast_setup(verbose=False, validate=False)
    report(f'{space} compiled log density',
           compiled and np.allclose(mc.fast_log_priors_batch(points), expected))

mc = rv_fit('Log_Base2', ['Uniform'], ModelContainerEmcee)
points = np.log2(x)[:, None]
python_priors = np.array([mc.log_priors(point) for point in points])
report('Uniform is flat in Log_Base2', np.allclose(python_priors, python_priors[0]))
report('Compiled Uniform is flat in Log_Base2',
       mc.fast_setup(verbose=False, validate=False)
       and np.allclose(mc.fast_log_priors_batch(points), python_priors))

mc = rv_fit('Log_Base2', gaussian, ModelContainerEmcee)
nested = rv_fit('Log_Base2', gaussian, ModelContainerDynesty)
theta = np.linspace(*mc.bounds[0], 4097)
planet = mc.common_models['b']
density = np.exp([planet.return_priors(np.array([point])) for point in theta])
cdf = cumulative_trapezoid(density, theta, initial=0.)
probabilities = np.array([0.16, 0.50, 0.84])
mcmc_quantiles = np.exp2(np.interp(probabilities, cdf / cdf[-1], theta))
lower, upper = norm.cdf([0.01, 100.], *gaussian[1:])
nested_quantiles = np.array([
    np.exp2(nested.dynesty_priors(np.array([u]))[0])
    for u in lower + (upper - lower) * probabilities
])
report('K Gaussian physical quantiles', np.allclose(mcmc_quantiles, nested_quantiles, atol=1e-4),
       f'MCMC {mcmc_quantiles.round(3)}, nested {nested_quantiles.round(3)}')

photometry = build(
    {'phot': {'kind': 'photometry', 'models': ['normalization'],
              'spaces': {'jitter': 'Log_Natural'}, 'boundaries': {'jitter': [0.01, 2.]},
              'priors': {'jitter': ['HalfGaussian', 0., 0.1]}}},
    {},
    {'normalization': {'model': 'local_normalization_factor', 'spaces': {'n_factor': 'Log_Base10'},
                       'boundaries': {'n_factor': [0.5, 1.5]}, 'priors': {'n_factor': ['Beta', 2., 3.]}}},
    {'phot': dataset(T0 + np.arange(10.), 1., 0.01, jitter=0.)},
    ModelContainerEmcee)
jitter = np.array([0.025, 0.05, 0.10])
factor = np.array([0.75, 1.0, 1.25])
points = np.empty((len(jitter), photometry.ndim))
points[:, photometry.dataset_dict['phot'].sampler_parameters['jitter_0']] = np.log(jitter)
points[:, photometry.models['normalization'].sampler_parameters['phot']['n_factor']] = np.log10(factor)
expected = (norm.logpdf(jitter, 0., 0.1) + np.log(2. * jitter)
            + beta.logpdf(factor - 0.5, 2., 3.) + np.log(factor * np.log(10.)))
report('Dataset jitter and per-dataset normalization',
       np.allclose([photometry.log_priors(point) for point in points], expected))
report('Compiled dataset jitter and per-dataset normalization',
       photometry.fast_setup(verbose=False, validate=False)
       and np.allclose(photometry.fast_log_priors_batch(points), expected))

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
