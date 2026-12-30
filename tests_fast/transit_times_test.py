"""Linear ephemeris of transit times (kind Tcent). An observed time must be compared with the closest predicted
transit, also when the reference time is close to a transit, and the model must use the same eccentricity
parameters as the radial velocities.

    python transit_times_test.py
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


rng = np.random.default_rng(4)
epochs = np.arange(-20, 21)
for offset in (0.0005, -0.0005, 0., 3.3):
    observed = T0 + offset + 10. * epochs + rng.normal(0., 0.002, epochs.size)
    mc = build({'TT': {'kind': 'Tcent', 'models': ['tt']}},
               {'planets': {'b': {'orbit': 'circular', 'use_time_inferior_conjunction': True}}},
               {'tt': {'model': 'transit_times', 'planets': ['b']}},
               {'TT': np.column_stack([epochs, observed, np.full(epochs.size, 0.002), np.full((epochs.size, 3), -1.)])})
    dataset_tt = mc.dataset_dict['TT']
    for name, model in (('', mc.models['tt_b'].compute({'P': 10., 'Tc': T0 + offset}, dataset_tt)),
                        (' (plot)', mc.models['tt_b'].compute({'P': 10., 'Tc': T0 + offset}, dataset_tt, dataset_tt.x0))):
        error = np.max(np.abs(observed - model))
        report('Tc - Tref = {0}{1}'.format(offset, name), error < 0.02, 'largest O-C {0:.4f} d'.format(error))

times = T0 + np.arange(0., 60., 2.)
for order in (('tt', 'rv'), ('rv', 'tt')):
    models = {'tt': {'model': 'transit_times', 'planets': ['b']}, 'rv': {'model': 'radial_velocities', 'planets': ['b']}}
    mc = build({'TT': {'kind': 'Tcent', 'models': ['tt']}, 'RV': {'kind': 'RV', 'models': ['rv']}},
               {'planets': {'b': {'orbit': 'keplerian'}}}, {name: models[name] for name in order},
               {'TT': np.column_stack([epochs, T0 + 3. + 10. * epochs, np.full(epochs.size, 0.002), np.full((epochs.size, 3), -1.)]),
                'RV': dataset(times, np.sin(times), 1.)})
    parameters = sorted(mc.common_models['b'].sampler_parameters)
    report('parameters with ' + order[0] + ' first', parameters == ['K', 'P', 'mean_long', 'sre_coso', 'sre_sino'], ' '.join(parameters))

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
