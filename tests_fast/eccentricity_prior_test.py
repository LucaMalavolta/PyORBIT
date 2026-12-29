"""Priors on the eccentricity vector in MCMC fits. The priors on the sampled sre_coso, sre_sino,
e_coso and e_sino must enter the log-prior, and the compiled log-prior must give the same values.

    python eccentricity_prior_test.py
"""
import contextlib
import io
import sys

import numpy as np

from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input

T0 = 2459000.
failed = False


def report(name, ok, detail=''):
    global failed
    failed = failed or not ok
    print('    {0}: {1}{2}'.format(name, detail or 'ok', '' if ok else '   <-- FAILED'))


def build(inputs, common, models, data, container=ModelContainerEmcee):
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


times = T0 + np.arange(0., 60., 2.)


def fit(planet):
    return build({'RV': {'kind': 'RV', 'models': ['rv']}}, {'planets': {'b': dict(planet, orbit='keplerian')}},
                 {'rv': {'model': 'radial_velocities', 'planets': ['b']}}, {'RV': dataset(times, np.sin(times), 1.)})


def log_prior(mc, **values):
    theta = np.average(mc.bounds, axis=1)
    planet = mc.common_models['b']
    for name, value in values.items():
        theta[planet.sampler_parameters[name]] = value
    return planet.return_priors(theta), theta


for parametrization, names in (('Eastman2013', ('sre_coso', 'sre_sino')), ('Ford2006', ('e_coso', 'e_sino'))):
    mc = fit({'parametrization': parametrization, 'priors': {name: ['Gaussian', 0., 0.05] for name in names}})
    difference = log_prior(mc, **{name: 0. for name in names})[0] - log_prior(mc, **{name: 0.1 for name in names})[0]
    report(parametrization, np.isclose(difference, 4.), 'log-prior(0) - log-prior(2 sigma) = {0:.3f}, expected 4'.format(difference))
    if mc.fast_setup(verbose=False):
        theta = log_prior(mc, **{name: 0.1 for name in names})[1]
        report('    compiled', np.isclose(mc.fast_log_priors_batch(theta[None, :])[0], mc.log_priors(theta)))

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
