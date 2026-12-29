"""batman_transit_rprs_subset must give the light curve of batman from the first call, at the times
relative to the reference time.

    python rprs_subset_test.py
"""
import contextlib
import io
import sys

import batman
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


def transit_flux(times, radius, ecc=0., omega=90., period=3., tc=T0 + 0.1, law='quadratic', u=(0.3, 0.2)):
    params = batman.TransitParams()
    params.t0, params.per, params.rp, params.a = tc - T0, period, radius, 9.
    params.ecc, params.w, params.limb_dark, params.u = ecc, omega, law, list(u)
    params.inc = np.degrees(np.arccos(0.2 / 9. * (1. + ecc * np.sin(np.radians(omega))) / (1. - ecc**2)))
    return params, batman.TransitModel(params, times - T0, max_err=0.01).light_curve(params)


PLANET = {'orbit': 'keplerian', 'parametrization': 'Standard', 'use_time_inferior_conjunction': True,
          'use_scaled_semimajor_axis': True, 'boundaries': {'P': [2., 4.], 'Tc': [T0 - 0.5, T0 + 0.5]}}
VALUES = {'P': 3., 'Tc': T0 + 0.1, 'e': 0., 'omega': 90., 'R_Rs': 0.1, 'b': 0.2, 'a_Rs': 9., 'ld_c1': 0.3, 'ld_c2': 0.2}


times = np.concatenate([T0 + 0.1 + epoch * 3. + np.arange(-0.15, 0.15, 0.004) for epoch in range(2)])
subset = np.repeat([0., 1.], times.size // 2)
mc = build({'LC': {'kind': 'Phot', 'models': ['lc']}},
           {'planets': {'b': PLANET}, 'star': {'star_parameters': {}, 'ld': {'model': 'ld_quadratic'}}},
           {'lc': {'model': 'batman_transit_rprs_subset', 'planets': ['b'], 'limb_darkening': 'ld'}},
           {'LC': dataset(times, 1., 1e-4, subset=subset)})
np.random.seed(1)
values = dict(VALUES, Omega=180., R_Rs_0=0.10, R_Rs_1=0.08)
model = mc.models['lc_b'].compute(values, mc.dataset_dict['LC']) + 1.
reference = np.where(subset == 0., transit_flux(times, 0.10)[1], transit_flux(times, 0.08)[1])
error = 1e6 * np.max(np.abs(model - reference))
report('first evaluation against batman', error < 0.1, 'largest difference {0:.3g} ppm'.format(error))

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
