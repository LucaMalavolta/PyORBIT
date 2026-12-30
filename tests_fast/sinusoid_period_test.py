"""The sinusoid models must have the period given by sine_period.

    python sinusoid_period_test.py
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


times = T0 + np.arange(0., 20., 0.5)
for name in ('sinusoid', 'local_sinusoid', 'sinusoid_common_period', 'sinusoid_polynomial_modulation'):
    mc = build({'RV': {'kind': 'RV', 'models': ['sine']}}, {}, {'sine': {'model': name, 'order': 1}},
               {'RV': dataset(times, np.sin(times), 1.)})
    values = {'sine_amp': 2., 'sine_period': 10., 'sine_phase': 30., 'poly_c0': 1., 'poly_c1': 0., 'x_zero': T0}
    expected = 2. * np.sin(2. * np.pi * (times - T0) / 10. - np.radians(30.))
    data_model = mc.models['sine'].compute(values, mc.dataset_dict['RV'])
    plot_model = mc.models['sine'].compute(values, mc.dataset_dict['RV'], times - T0)
    error = max(np.max(np.abs(data_model - expected)), np.max(np.abs(plot_model - expected)))
    report(name, error < 1e-10, 'largest difference {0:.1e}'.format(error))

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
