"""Priors and starting points of the two-coefficient limb darkening in the Kipping parametrization.
The log-prior used by emcee and PyDE must contain the priors on the sampled ld_q1 and ld_q2, must
keep the priors set on the derived ld_c1 and ld_c2, and must stay constant when all of them are
uniform. A start given as (ld_c1, ld_c2) must map back to itself; a start given as (ld_q1, ld_q2)
must be used as it is. Prints one line per case and PASS or FAIL.

    python kipping_ld_prior_test.py
"""
import sys

import numpy as np
from scipy.stats import norm

from pyorbit.common.limb_darkening import LimbDarkening_Quadratic
from pyorbit.subroutines.common import get_2var_c1, get_2var_c2

pams = ['ld_q1', 'ld_q2']
gauss_q = {'ld_q1': (0.345, 0.1), 'ld_q2': (0.274, 0.05)}
gauss_c = {'ld_c1': (0.3, 0.05), 'ld_c2': (0.2, 0.08)}


def build(priors, starts=None):
    model = LimbDarkening_Quadratic('limb_darkening')
    model.parametrization = 'Kipping'
    for pam, values in priors.items():
        model.prior_kind[pam] = 'Gaussian'
        model.prior_pams[pam] = np.array(values)
    model.starts = starts or {}
    model.define_parameter_properties(0, {'bounds': [], 'spaces': [], 'priors': []}, pams)
    return model


def expected(priors, theta):
    values = {'ld_q1': theta[0], 'ld_q2': theta[1],
              'ld_c1': get_2var_c1(theta, None, [0, 1]), 'ld_c2': get_2var_c2(theta, None, [0, 1])}
    return sum(norm.logpdf(values[pam], *priors[pam]) for pam in priors)


failed = False


def report(name, difference):
    global failed
    ok = bool(difference <= 1e-10)
    failed = failed or not ok
    print('    {0}: largest difference {1:.1e}{2}'.format(name, difference, '' if ok else '   <-- differs'))


rng = np.random.default_rng(20261224)
thetas = rng.uniform(0.01, 0.99, (1000, 2))
for name, priors in (('uniform priors', {}), ('priors on q1, q2', gauss_q), ('priors on c1, c2', gauss_c),
                     ('priors on q1, q2, c1, c2', {**gauss_q, **gauss_c})):
    model = build(priors)
    # The uniform priors add a constant, so the comparison is made relative to the first point.
    new = np.array([model.return_priors(theta) for theta in thetas])
    ref = np.array([expected(priors, theta) for theta in thetas])
    report(name, float(np.max(np.abs((new - new[0]) - (ref - ref[0])))))

for name, starts in (('start on c1, c2', {'ld_c1': 0.4, 'ld_c2': 0.2}), ('start on q1, q2', {'ld_q1': 0.3, 'ld_q2': 0.6})):
    point = np.full(2, 0.05)
    build({}, starts).define_starting_point(point)
    if 'ld_c1' in starts:
        point = np.array([get_2var_c1(point, None, [0, 1]), get_2var_c2(point, None, [0, 1])])
    report(name, float(np.max(np.abs(point - np.array(list(starts.values()))))))

print('FAIL' if failed else 'PASS')
sys.exit(1 if failed else 0)
