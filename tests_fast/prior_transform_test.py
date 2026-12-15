"""dynesty prior transform of this tree against the per-dimension loop of PyORBIT 12, bit for bit.

    python prior_transform_test.py [FIT.yaml ...]

A synthetic container with every prior kind and sampling space that nested_sampling_prior_prepare accepts, and the
containers of the given configuration files, are evaluated on random points of the unit cube and on points with
coordinates exactly 0 and 1.  Exit status 0 when ModelContainerDynesty.dynesty_priors returns exactly what the loop
over nested_sampling_prior_compute returns.
"""
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pyorbit.classes.model_container_dynesty import ModelContainerDynesty, _dynesty_priors_reference
from pyorbit.subroutines.common import nested_sampling_prior_prepare


def synthetic():
    mc = ModelContainerDynesty()
    priors, spaces = [], []
    all_spaces = ['Linear', 'Log_Base2', 'Logarithmic', 'Log_Base10', 'Log_Natural', 'Sine_Angle', 'Cosine_Angle']
    cases = [('Uniform', [0.5, 10.0], []), ('Uniform', [-3.0, 3.0], []),
             ('Gaussian', [0.1, 60.0], [20.0, 2.5]), ('Normal', [0.1, 60.0], [12.0, 0.7]),
             ('HalfGaussian', [0.0, 10.0], [1.0, 2.0]), ('PositiveHalfGaussian', [0.0, 10.0], [0.5, 1.5]),
             ('NegativeHalfGaussian', [0.0, 10.0], [8.0, 1.5]), ('Beta', [0.0, 1.0], [0.867, 3.03]),
             ('BetaDistribution', [0.0, 1.0], [2.0, 2.0])]
    for kind, bounds, pams in cases:
        for space in all_spaces:
            priors.append([kind, pams, nested_sampling_prior_prepare(kind, np.asarray(bounds), pams, space)])
            spaces.append(space)
    for kind, bounds, pams in [('Jeffreys', [0.01, 100.0], []), ('TruncatedJeffreys', [0.5, 30.0], []),
                               ('ModifiedJeffreys', [0.0, 999.0], [1.0]), ('TruncatedRayleigh', [0.0, 0.9], [0.2]),
                               ('WhiteNoisePrior', [0.0, 99.0], [1.0])]:
        try:
            priors.append([kind, pams, nested_sampling_prior_prepare(kind, np.asarray(bounds), pams, 'Linear')])
            spaces.append('Linear')
        except Exception as exc:
            print('   (%s not prepared: %s)' % (kind, str(exc)[:60]))
    mc.priors, mc.spaces, mc.ndim = priors, spaces, len(priors)
    return mc


def check(name, mc, n=1500, seed=3):
    rng = np.random.default_rng(seed)
    ndim = len(mc.priors)
    cubes = [rng.random(ndim) for _ in range(n)]
    for edge in (0.0, 1.0):
        for k in range(min(ndim, 40)):
            c = rng.random(ndim)
            c[k] = edge
            cubes.append(c)
    cubes.append(np.zeros(ndim))
    cubes.append(np.ones(ndim))
    bad = 0
    with np.errstate(all='ignore'):
        for c in cubes:
            a = _dynesty_priors_reference(mc, c.copy())
            b = mc.dynesty_priors(c.copy())
            if not np.array_equal(a, b, equal_nan=True):
                bad += 1
                if bad <= 3:
                    k = int(np.flatnonzero(~((a == b) | (np.isnan(a) & np.isnan(b))))[0])
                    print('   differs: dimension %d (%s, %s) cube %r: reference %r, new %r'
                          % (k, mc.priors[k][0], mc.spaces[k], c[k], a[k], b[k]))
        t0 = time.perf_counter()
        for c in cubes[:300]:
            _dynesty_priors_reference(mc, c)
        t_ref = (time.perf_counter() - t0) / 300
        t0 = time.perf_counter()
        for c in cubes[:300]:
            mc.dynesty_priors(c)
        t_new = (time.perf_counter() - t0) / 300
    kinds = sorted(set(p[0] for p in mc.priors))
    print('%s %s: %d dimensions (%s), %d cubes, %d differ; %.1f -> %.1f us per call'
          % ('PASS' if bad == 0 else 'FAIL', name, ndim, ', '.join(kinds), len(cubes), bad, 1e6 * t_ref, 1e6 * t_new))
    return bad == 0


ok = check('synthetic', synthetic())
for yaml_file in sys.argv[1:]:
    from lnprob_dump import build_mc
    mc, _ = build_mc(yaml_file, 'dynesty')
    ok = check(os.path.basename(yaml_file), mc) and ok
print('RESULT:', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
