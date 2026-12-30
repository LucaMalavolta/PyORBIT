"""The uncertainty of the GP prediction written by pyorbit_results (compute_gp_variance) must be the standard
deviation given by the covariance matrix, whatever the package of the kernel, and tinygp_sho must agree with
celerite2_sho.

    python gp_prediction_test.py
"""
import contextlib
import io
import sys

import numpy as np

from pyorbit.classes.model_container_emcee import ModelContainerEmcee
from pyorbit.subroutines.input_parser import pars_input
from pyorbit.subroutines.results_analysis import get_model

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


rng = np.random.default_rng(1)
times = T0 + np.sort(rng.uniform(0., 60., 45))
grid = np.linspace(0., 60., 121)
values = {'Prot': 11.3, 'Pdec': 25., 'Oamp': 0.4, 'Hamp': 3., 'sho_scale': 8., 'sho_decay': 20., 'sho_sigma': 2.}


def kernel(x0, x1):
    delta = np.subtract.outer(x0, x1)
    return 9. * np.exp(-np.sin(np.pi * delta / 11.3)**2 / (2. * 0.4**2) - delta**2 / (2. * 25.**2))


def predict(model, amplitude=1.):
    mc = build({'RV': {'kind': 'RV', 'models': ['gp']}}, {'activity': {}}, {'gp': {'model': model, 'common': 'activity'}},
               {'RV': dataset(times, rng.normal(0., 3., 45), 1.)})
    theta = np.zeros(mc.ndim)
    for container in (mc.common_models['activity'].sampler_parameters, mc.models['gp'].sampler_parameters['RV']):
        for name, index in container.items():
            log_space = np.max(np.abs(mc.bounds[index])) < 25. and name != 'Prot'
            theta[index] = np.log2(values[name]) if log_space else values[name]
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        _, prediction = get_model(mc, theta, {'RV': {'x0_plot': grid, 'x_plot': grid + T0}}, compute_gp_variance=True)
    return np.asarray(prediction['RV']['gp']), np.asarray(prediction['RV']['gp_std'])


cross = kernel(grid, times - T0)
covariance = kernel(times - T0, times - T0) + np.identity(45)
expected = np.sqrt(9. - np.sum(cross * np.linalg.solve(covariance, cross.T).T, axis=1))
for name, tolerance in (('gp_quasiperiodic', 1e-6), ('gp_quasiperiodic_alternative', 1e-6), ('tinygp_quasiperiodic', 1e-6),
                        ('spleaf_esp', 0.1)):
    ratio = predict(name)[1] / expected
    report(name, np.max(np.abs(ratio - 1.)) < tolerance, 'std / expected between {0:.4f} and {1:.4f}'.format(ratio.min(), ratio.max()))

rng = np.random.default_rng(2)
reference = predict('celerite2_sho')
rng = np.random.default_rng(2)
result = predict('tinygp_sho')
error = max(np.max(np.abs(result[i] - reference[i])) for i in range(2))
report('tinygp_sho against celerite2_sho', error < 1e-6, 'largest difference {0:.1e}'.format(error))

print('FAIL' if failed else 'PASS')
sys.exit(int(failed))
