"""Check the compiled light-curve contribution against PyTransit's RoadRunner."""

import unittest

import numpy as np

try:
    from pytransit import RoadRunnerModel
    from pyorbit.fast.roadrunner import _add_flux, _add_flux_batch
except ImportError:
    RoadRunnerModel = None


@unittest.skipIf(RoadRunnerModel is None, 'PyTransit RoadRunner kernels unavailable')
class RoadRunnerTransitTest(unittest.TestCase):
    def test_quadratic_transits_match_reference(self):
        time = np.linspace(-0.15, 0.15, 201)
        model = RoadRunnerModel('quadratic')
        model.set_data(time, nsamples=5, exptimes=120.0 / 86400.0)
        params = np.array([
            [0.00, 2.2, 8.0, 1.53, 0.0, 1.5, 0.15, 0.4, 0.2],
            [0.01, 2.2, 8.0, 1.53, 0.3, 0.8, 0.18, 0.2, 0.3],
            [0.00, 2.2, 8.0, 1.57, 0.1, 0.8, 0.004, 0.2, 0.3],
            [0.00, 2.2, 8.0, 0.00, 0.0, 0.0, 0.15, 0.4, 0.2],
            [0.00, 2.2, 0.9, 1.57, 0.0, 0.0, 0.15, 0.4, 0.2],
        ])
        rows = np.array([1, 2, 4, 5, 6])
        args = (model.time, model.mu, model._t0, model._dt, model._rules,
                model.ng, model.splimit, model.nsamples[0], model.exptimes[0])
        reference = np.zeros((len(params) + 2, time.size))
        serial = np.zeros_like(reference)
        batch = np.zeros_like(reference)
        for row, theta in zip(rows, params):
            tc, period, ars, inc, ecc, omega, radius, _, _ = theta
            if inc != 0.0:
                reference[row] = model.evaluate(radius, theta[7:], tc, period, ars, inc, ecc, omega) - 1.0
            _add_flux(serial[row], theta, *args)
        _add_flux_batch(batch, rows, params, *args)
        np.testing.assert_allclose(serial, reference, rtol=0.0, atol=2e-15, equal_nan=True)
        np.testing.assert_array_equal(batch, serial)


if __name__ == '__main__':
    unittest.main()
