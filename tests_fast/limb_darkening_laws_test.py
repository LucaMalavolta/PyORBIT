"""Transit models with all the limb darkening laws of the documentation, against batman.

    python limb_darkening_laws_test.py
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


times = T0 + np.linspace(-0.05, 0.25, 501)
laws = {'ld_linear': ('linear', (0.3,)), 'ld_quadratic': ('quadratic', (0.3, 0.2)), 'ld_square-root': ('squareroot', (0.3, 0.2)),
        'ld_logarithmic': ('logarithmic', (0.3, 0.2)), 'ld_power2': ('power2', (0.6, 0.7)),
        'ld_nonlinear': ('nonlinear', (0.3, 0.2, 0.1, 0.05))}
for backend, tolerance in (('batman_transit', 20.), ('pytransit_transit', 20.)):
    for law, (name, coefficients) in laws.items():
        try:
            mc = build({'LC': {'kind': 'Phot', 'models': ['lc']}},
                       {'planets': {'b': PLANET}, 'star': {'star_parameters': {}, 'ld': {'model': law}}},
                       {'lc': {'model': backend, 'planets': ['b'], 'limb_darkening': 'ld'}}, {'LC': dataset(times, 1., 1e-4)})
            values = dict(VALUES, **{'ld_c' + repr(i + 1): value for i, value in enumerate(coefficients)})
            model = mc.models['lc_b'].compute(values, mc.dataset_dict['LC']) + 1.
            error = 1e6 * np.max(np.abs(model - transit_flux(times, 0.1, law=name, u=coefficients)[1]))
            report(backend + ' ' + law, error < tolerance, 'largest difference {0:.2g} ppm'.format(error))
        except (Exception, SystemExit) as error:
            report(backend + ' ' + law, False, repr(error)[:80])

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
