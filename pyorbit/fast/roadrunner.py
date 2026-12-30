"""Use the PyTransit RoadRunner kernels for quadratic light curves."""

import numpy as np
from numba import njit, prange
from pytransit.models.limb_darkening.quadratic import ld_quadratic, ldi_quadratic
from pytransit.models.roadrunner.model_simple import rr_simple_flux_serial, rr_simple_precompute

from pyorbit.subroutines.common import convert_b_to_i, convert_rho_to_ars, convert_t41_to_ars
from pyorbit.subroutines.constants import deg2rad
from pyorbit.subroutines.kepler_exo import kepler_compute_deltaTc_from_meanlong


@njit(cache=True, nogil=True)
def _add_flux(out, params, times, mu, pt0, pdt, rules, ng, splimit, samples, exposure):
    tc, period, ars, inc, ecc, omega, radius, _, _ = params
    if inc == 0.0:
        return

    coefficients = params[7:]
    profile = ld_quadratic(mu, coefficients)
    intensity = ldi_quadratic(coefficients)
    bad, small_planet, gc, n1, coef, xyc, bt1, bt4 = rr_simple_precompute(
        radius, period, ars, inc, ecc, omega, splimit, profile, pt0, pdt, rules, ng)
    if bad:
        out[:] = np.nan
        return

    margin = 0.003 + exposure
    flux = rr_simple_flux_serial(times, radius, tc, period, xyc, bt1 - margin, bt4 + margin,
                                 gc, n1, coef, profile, pt0, pdt, small_planet, samples,
                                 exposure, intensity)
    out += flux - 1.0


@njit(cache=True, nogil=True, parallel=True)
def _add_flux_batch(out, rows, params, times, mu, pt0, pdt, rules, ng, splimit, samples, exposure):
    for i in prange(len(rows)):
        _add_flux(out[rows[i]], params[i], times, mu, pt0, pdt, rules, ng, splimit, samples, exposure)


class RoadRunnerTransit:
    def __init__(self, model, dataset, start, slots):
        self.target = slice(start, start + dataset.n)
        self.slots = slots
        self.reference_time = dataset.reference_time
        self.model_reference_time = model.reference_time
        self.default_omega_node = model.default_Omega
        self.density_from_mass_radius = model.multivariate_mass_radius
        self.derive_semimajor_axis = model.compute_scaled_semimajor_axis
        self.derive_semimajor_axis_from_duration = model.compute_scaled_semimajor_axis_from_duration
        self.derive_inclination = model.compute_inclination
        self.derive_conjunction = model.compute_time_inferior_conjunction

        native = model.pytransit_models[dataset.name_ref]
        self.times = np.array(native.time, dtype=np.float64, order='C', copy=True)
        self.mu = np.array(native.mu, order='C', copy=True)
        self.rules = np.array(native._rules, order='C', copy=True)
        self.settings = (native._t0, native._dt, native.ng, native.splimit or 0.0,
                         native.nsamples[0], native.exptimes[0])

    def update_fingerprint(self, digest):
        settings = (self.target.start, self.target.stop, self.settings, self.reference_time,
                    self.model_reference_time, self.default_omega_node,
                    self.density_from_mass_radius, self.derive_semimajor_axis,
                    self.derive_semimajor_axis_from_duration, self.derive_inclination,
                    self.derive_conjunction, tuple(self.slots.items()),
                    self.rules.shape)
        digest.update(repr(settings).encode())
        for array in (self.times, self.mu, self.rules):
            digest.update(array.tobytes())

    def _parameters(self, values):
        params = {name: values[:, slot] for name, slot in self.slots.items()}
        if self.density_from_mass_radius:
            params['density'] = params['mass'] / params['radius'] ** 3
        if self.derive_semimajor_axis:
            params['a_Rs'] = convert_rho_to_ars(params['P'], params['density'])
        if self.derive_semimajor_axis_from_duration:
            params['a_Rs'] = convert_t41_to_ars(params['T_41'], params['b'], params['R_Rs'], params['P'])
        if self.derive_inclination:
            params['i'] = convert_b_to_i(params['b'], params['e'], params['omega'], params['a_Rs'])
        if self.derive_conjunction:
            delta_tc = kepler_compute_deltaTc_from_meanlong(
                params['P'], params['mean_long'], params['e'], params['omega'],
                params.get('Omega', self.default_omega_node))
            params['Tc'] = delta_tc + self.model_reference_time

        return params

    def _pack(self, params, conjunction):
        return np.column_stack((conjunction - self.reference_time, params['P'],
                                params['a_Rs'], params['i'] * deg2rad, params['e'],
                                params['omega'] * deg2rad, params['R_Rs'],
                                params['ld_c1'], params['ld_c2']))

    def add(self, output, values, rows, parallel):
        params = self._parameters(values)
        self._add_single(output[:, self.target], rows, self._pack(params, params['Tc']), parallel)

    def _add_single(self, output, rows, packed, parallel):
        pt0, pdt, ng, splimit, samples, exposure = self.settings
        args = (self.times, self.mu, pt0, pdt, self.rules, ng, splimit, samples, exposure)
        if parallel and len(rows) > 1:
            _add_flux_batch(output, rows, packed, *args)
        else:
            for row, parameters in zip(rows, packed):
                _add_flux(output[row], parameters, *args)

@njit(cache=True, nogil=True)
def _quadratic_profiles(mu, coefficients):
    profile = np.empty((len(coefficients), 1, len(mu)))
    intensity = np.empty((len(coefficients), 1))
    for j in range(len(coefficients)):
        profile[j, 0] = ld_quadratic(mu, coefficients[j])
        intensity[j, 0] = ldi_quadratic(coefficients[j])
    return profile, intensity


class RoadRunnerTTV(RoadRunnerTransit):
    """Use each observed point's fitted epoch and the native RoadRunner flux kernel."""

    def __init__(self, model, dataset, start, slots):
        super().__init__(model, dataset, start, slots)
        name = dataset.name_ref
        native = model.pytransit_models[name]
        self.selection = np.flatnonzero(model.subset_selection[name])
        self.epoch_slots = tuple(slots[tc] for tc in model.Tc_names[name])
        self.light_curve_counts = native.nlc, native.npb, native.nep
        self.light_curves = tuple(
            np.array(getattr(native, field), order='C', copy=True)
            for field in ('lcids', 'pbids', 'epids', 'nsamples', 'exptimes'))
        if native.nlc > 1:
            from pytransit.models.roadrunner.model_full import rr_full
            self.full_flux = rr_full

    def update_fingerprint(self, digest):
        super().update_fingerprint(digest)
        digest.update(repr((self.epoch_slots, self.light_curve_counts)).encode())
        for array in (self.selection, *self.light_curves):
            digest.update(array.tobytes())

    def add(self, output, values, rows, parallel):
        params = self._parameters(values)
        # Match the TTV reference's zero contribution for face-on or NaN inputs.
        valid = (params['i'] != 0.0) & ~np.isnan(np.column_stack(tuple(params.values()))).any(axis=1)
        if not np.any(valid):
            return
        centers = values[:, self.epoch_slots][valid]
        packed = self._pack(params, values[:, self.epoch_slots[0]])[valid]
        rows = rows[valid]
        if self.light_curve_counts[0] == 1:
            delta = np.zeros((len(rows), len(self.times)))
            self._add_single(delta, np.arange(len(rows)), packed, parallel)
        else:
            profile, intensity = _quadratic_profiles(self.mu, packed[:, 7:])
            pt0, pdt, ng, _, _, _ = self.settings
            delta = self.full_flux(
                self.times, packed[:, 6:7], centers - self.reference_time,
                packed[:, 1], packed[:, 2], packed[:, 3], packed[:, 4], packed[:, 5],
                parallel and len(rows) > 1, *self.light_curve_counts, *self.light_curves,
                profile, intensity, pt0, pdt, self.rules, ng) - 1.0
        output[np.ix_(rows, self.target.start + self.selection)] += delta
