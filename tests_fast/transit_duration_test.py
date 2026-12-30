"""Total transit duration T_41 as a free parameter (use_transit_duration).
T_41 -> a_Rs must invert Winn (2010), eq. 14. The log-likelihood must be the same as with
use_scaled_semimajor_axis at the same orbit, T_41 must be exported as sampled, and the
configurations that do not support the keyword must stop. Prints one line per case and PASS or FAIL.

    python transit_duration_test.py
"""
import contextlib
import io
import os
import sys
import tempfile

import numpy as np

from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.common import convert_t41_to_ars
from pyorbit.subroutines.input_parser import pars_input
from pyorbit.subroutines.results_analysis import get_planet_parameters

period, t_ref = 20.5, 2459000.0
failed = False


def report(name, ok, detail=''):
    global failed
    failed = failed or not ok
    print('    {0}: {1}{2}'.format(name, detail or 'ok', '' if ok else '   <-- FAILED'))


def winn_t41(a_rs, b, k, P):
    sin_i = np.sqrt(1. - (b / a_rs)**2)
    return P / np.pi * np.arcsin(np.sqrt((1. + k)**2 - b**2) / (a_rs * sin_i))


def build(data_file, planet_conf, model='batman_transit', model_conf=None, output=None):
    planet = {'orbit': 'circular', 'use_time_inferior_conjunction': True,
              'boundaries': {'P': [20., 21.], 'Tc': [t_ref - 0.1, t_ref + 0.1], 'R_Rs': [0.001, 0.2], 'b': [0., 1.2]},
              'spaces': {'P': 'Linear'}}
    planet.update(planet_conf)
    transit = {'model': model, 'planets': ['b'], 'limb_darkening': 'ld', 'exposure_time': 120., 'supersample_factor': 3}
    transit.update(model_conf or {})
    conf = {'output': 'test', 'inputs': {'LC': {'file': data_file, 'kind': 'Phot', 'models': ['lc']}},
            'common': {'planets': {'b': planet},
                       'star': {'star_parameters': {'priors': {'radius': ['Gaussian', 1.0, 0.02],
                                                               'mass': ['Gaussian', 1.0, 0.02]}},
                                'ld': {'model': 'ld_quadratic', 'parametrization': 'Kipping'}}},
            'models': {'lc': transit}, 'parameters': {'Tref': t_ref, 'cpu_threads': 1},
            'solver': {'emcee': {'nsteps': 10}}}
    mc = ModelContainerEmcee()
    with contextlib.redirect_stdout(output or io.StringIO()):
        pars_input(conf, mc)
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
    return mc


def theta_of(mc, values):
    theta = np.zeros(mc.ndim)
    for model in mc.common_models.values():
        for name, index in model.sampler_parameters.items():
            theta[index] = values[name]
    return theta


rng = np.random.default_rng(20261224)
n = 10000
k, a_rs = rng.uniform(0.005, 0.2, n), rng.uniform(3., 300., n)
b, P = rng.uniform(0., 1., n) * (1. + k) * 0.9999, rng.uniform(1., 500., n)
error = np.max(np.abs(convert_t41_to_ars(winn_t41(a_rs, b, k, P), b, k, P) / a_rs - 1.))
report('T_41 to a_Rs against the direct formula', error < 1e-8, 'largest relative difference {0:.1e}'.format(error))
report('no transit for b >= 1 + k', convert_t41_to_ars(0.2, 1.15, 0.1, 10.) == 1.15)
report('T_41 capped at P / 2', np.isclose(convert_t41_to_ars(8., 0.3, 0.1, 10.), convert_t41_to_ars(5., 0.3, 0.1, 10.)))

with tempfile.TemporaryDirectory() as folder:
    data_file = os.path.join(folder, 'lc.dat')
    times = t_ref + np.arange(-0.3, 0.3, 2. / 1440.)
    shape = (1.1**2 - 0.3**2 - ((times - t_ref) / 0.1)**2) > 0.
    flux = 1. - 0.0025 * shape + rng.normal(0., 5e-4, times.size)
    np.savetxt(data_file, np.c_[times, flux, np.full(times.size, 5e-4), np.full(times.size, -1),
                                np.full(times.size, -1), np.full(times.size, -1)], fmt='%.8f %.8f %.8f %d %d %d')

    t41_conf = {'use_transit_duration': True}
    ars_conf = {'use_scaled_semimajor_axis': True}
    for model in ('batman_transit', 'pytransit_transit'):
        mc_t41, mc_ars = build(data_file, t41_conf, model), build(data_file, ars_conf, model)
        sampled = set(mc_t41.common_models['b'].sampler_parameters)
        report(model + ', sampled parameters', sampled == {'P', 'Tc', 'R_Rs', 'b', 'T_41'}, ' '.join(sorted(sampled)))
        differences, spread, points = [], [], []
        for _ in range(200):
            values = {'P': rng.uniform(20., 21.), 'Tc': t_ref + rng.uniform(-0.02, 0.02), 'R_Rs': rng.uniform(0.01, 0.1),
                      'b': rng.uniform(0., 1.), 'a_Rs': rng.uniform(20., 100.), 'ld_q1': 0.3, 'ld_q2': 0.3}
            values['T_41'] = winn_t41(values['a_Rs'], values['b'], values['R_Rs'], values['P'])
            lnl = [mc.log_priors_likelihood(theta_of(mc, values))[1] for mc in (mc_t41, mc_ars)]
            points.append(theta_of(mc_t41, values))
            differences.append(abs(lnl[0] - lnl[1]))
            spread.append(lnl[1])
        # batman and pytransit are deterministic here; the spread shows that the points are informative.
        report(model + ', log-likelihood against a_Rs', np.all(np.isfinite(spread)) and max(differences) < 1e-6 and np.ptp(spread) > 1.,
               'largest difference {0:.1e}, range {1:.1e}'.format(max(differences), np.ptp(spread)))

        if model == 'pytransit_transit':
            points += [theta_of(mc_t41, dict(values, R_Rs=0.1, b=impact)) for impact in (1.099, 1.101)]
            points = np.asarray(points)
            reference = np.array([mc_t41._log_priors_likelihood_python(theta) for theta in points])
            active = mc_t41.fast_setup()
            report('RoadRunner with T_41 activates the compiled likelihood', active)
            if active:
                scalar = [mc_t41.log_priors_likelihood(theta) for theta in points]
                batch = np.column_stack(mc_t41.fast_logprob_batch(points))
                report('RoadRunner scalar likelihood matches Python',
                       np.allclose(scalar, reference, rtol=0., atol=1e-8))
                report('RoadRunner batched likelihood matches Python',
                       np.allclose(batch, reference, rtol=0., atol=1e-8))

    thetas = np.array([theta_of(mc_t41, dict(values, T_41=t41)) for t41 in np.linspace(0.05, 0.3, 50)])
    with contextlib.redirect_stdout(io.StringIO()):
        planet = get_planet_parameters(mc_t41, thetas)['b']
    report('exported T_41 is the sampled one', np.array_equal(planet['T_41'], np.linspace(0.05, 0.3, 50)))
    back = winn_t41(planet['a_Rs'], planet['b'], planet['R_Rs'], planet['P'])
    report('exported a_Rs is consistent with T_41', np.allclose(back, planet['T_41'], rtol=1e-10, atol=0.))

    for name, planet_conf, model, model_conf in (
            ('eccentric orbit', {'orbit': 'keplerian'}, 'batman_transit', None),
            ('use_inclination', {'use_inclination': True}, 'batman_transit', None),
            ('use_scaled_semimajor_axis', ars_conf, 'batman_transit', None),
            ('use_semimajor_axis', {'use_semimajor_axis': True}, 'batman_transit', None),
            ('use_mass', {'use_mass': True}, 'batman_transit', None),
            ('one R_Rs per subset', {}, 'batman_transit_rprs_subset', None),
            ('astrometry', {}, 'gaiadr4_orbit', None)):
        message = io.StringIO()
        try:
            build(data_file, dict(t41_conf, **planet_conf), model, model_conf, message)
            stopped = False
        except SystemExit:
            stopped = 'UNRECOVERABLE' in message.getvalue() and '    use_transit_duration' in message.getvalue()
        report('stops with ' + name, stopped)

print('FAIL' if failed else 'PASS')
sys.exit(1 if failed else 0)
