"""Transit, eclipse and phase curve of an eccentric orbit. The transit must stay at Tc, the eclipse must
be at the time given by batman, and repeated evaluations must give the same model. (Tc changes from one case
to the next, as in a fit: batman moves t0 when t_secondary changes.)

    python phase_curve_eclipse_test.py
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


times = T0 + np.linspace(-1.5, 1.5, 3001)
mc = build({'LC': {'kind': 'Phot', 'models': ['lc']}},
           {'planets': {'b': PLANET}, 'star': {'star_parameters': {}, 'ld': {'model': 'ld_quadratic'}}},
           {'lc': {'model': 'batman_transit_eclipse_phasecurve', 'planets': ['b'], 'limb_darkening': 'ld'}},
           {'LC': dataset(times, 1., 1e-4)})
for ecc, omega, tc in ((0., 90., T0 + 0.1), (0.1, 20., T0 + 0.11), (0.3, 200., T0 + 0.12)):
    values = dict(VALUES, Tc=tc, e=ecc, omega=omega, phase_amp=0., delta_occ=0.001, phase_off=0.)
    models = [mc.models['lc_b'].compute(dict(values), mc.dataset_dict['LC']) for _ in range(3)]
    params, reference = transit_flux(times, 0.1, ecc, omega, tc=tc)
    params.fp, params.t_secondary = 0.001, 0.
    params.t_secondary = batman.TransitModel(params, times - T0).get_t_secondary(params)
    eclipse = batman.TransitModel(params, times - T0, transittype='secondary').light_curve(params)
    error = 1e6 * max(np.max(np.abs(model - (reference + eclipse - 2.))) for model in models)
    report('e = {0}, omega = {1}'.format(ecc, omega), error < 0.1, 'largest difference {0:.3g} ppm'.format(error))

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
