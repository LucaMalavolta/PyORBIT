"""Prior transforms of the nested samplers against the analytic quantiles, and against the density
used by the MCMC samplers (giveback_priors).

    python nested_prior_quantiles_test.py
"""
import contextlib
import io
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid

from pyorbit.classes.model_container_dynesty import ModelContainerDynesty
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

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
