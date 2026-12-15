"""Analytical CCF models for the unobscured stellar disc."""

from numpy.polynomial import polynomial

from pyorbit.models.abstract_model import AbstractModel
from pyorbit.models.abstract_transit import AbstractTransit
from pyorbit.subroutines import constants
from pyorbit.subroutines.common import (
    OrderedSet, get_2darray_from_val, get_2var_c1, get_2var_c2, get_2var_prot_rstar_veq, np,
)
from pyorbit.subroutines.stellar_broadening import gaussian_stellar_ccf


class SpectralRotation(AbstractModel, AbstractTransit):
    model_class = "spectral_rotation"
    split_rv_offsets = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.model_conf = {}
        self.unitary_model = True
        self.ldvars = {}

    def initialize_model(self, mc, **kwargs):
        star = mc.common_models[self.stellar_ref]
        spectrograph = mc.common_models[self.spectrograph_ref]
        self.line_contrast = "natural_contrast" if spectrograph.use_stellar_lines else "line_contrast"
        self.line_broadening = "natural_broadening" if spectrograph.use_stellar_lines else "line_broadening"
        self.macroturbulence = (
            "macroturbulence" if spectrograph.use_stellar_macroturbulence else "line_macroturbulence"
        )
        self.list_pams_common = OrderedSet([
            self.line_contrast, self.line_broadening, self.macroturbulence, "instrumental_broadening",
        ])

        self.rv_offset = None
        self.dataset_rv_offset = False
        if spectrograph.use_rv_offset:
            if spectrograph.use_instrument_rv_offset:
                self.rv_offset = "line_rv_offset"
            else:
                self.rv_offset = "rv_offset"
                self.dataset_rv_offset = spectrograph.use_dataset_rv_offset

            if not self.dataset_rv_offset:
                self.list_pams_common.add(self.rv_offset)
            elif not self.split_rv_offsets:
                self.list_pams_dataset.add(self.rv_offset)

        star_options = {
            "use_stellar_differential_rotation": star.use_differential_rotation,
            "use_stellar_rotation": star.use_stellar_rotation_period,
            **kwargs,
        }
        self._prepare_star_parameters(mc, **star_options)
        self._prepare_limb_darkening_coefficients(mc, **kwargs)
        self.rv_step = kwargs.get("rv_step", spectrograph.rv_step)
        self.baseline_RV = kwargs.get("baseline_RV", True)
        self.reference_wavelength = kwargs.get("reference_wavelength", 5500.0)

    def _velocity_axis(self, dataset, x0_input):
        x = dataset.x if x0_input is None else np.asarray(x0_input) + dataset.reference_time
        if self.baseline_RV:
            return np.asarray(x, dtype=float)
        return (np.asarray(x) / self.reference_wavelength - 1) * (constants.speed / 1000)

    def _profile(self, parameter_values, velocity):
        i_star = parameter_values.get("i_star", 90.0)
        if "i_star" not in parameter_values and "cosi_star" in parameter_values:
            i_star = np.rad2deg(np.arccos(parameter_values["cosi_star"]))

        if "v_sini" in parameter_values:
            vsini = parameter_values["v_sini"]
        else:
            # CommonStarParameters may leave derived values implicit if inputs are fixed.
            veq = parameter_values.get("veq_star")
            if veq is None:
                period_radius = [parameter_values["rotation_period"], parameter_values["radius"]]
                veq = get_2var_prot_rstar_veq(period_radius, None, (0, 1))
            vsini = veq * np.sin(np.deg2rad(i_star))

        if ("ld_q1" in parameter_values and "ld_q2" in parameter_values
                and "ld_c1" not in parameter_values):
            q = [parameter_values["ld_q1"], parameter_values["ld_q2"]]
            ld_par = [get_2var_c1(q, None, (0, 1)), get_2var_c2(q, None, (0, 1))]
        else:
            ld_par = self._limb_darkening_coefficients(parameter_values)
        convective_coefficients = tuple(
            parameter_values[f"convective_c{order}"] for order in range(1, self.convective_order + 1)
        )
        return gaussian_stellar_ccf(
            velocity, parameter_values[self.line_contrast],
            parameter_values[self.line_broadening] / constants.sigma2FWHM,
            parameter_values["instrumental_broadening"], rv_step=self.rv_step, vsini=vsini,
            intensity=lambda mu: self.compute_limb_darkening(ld_par, mu),
            macroturbulence=parameter_values[self.macroturbulence],
            alpha_rotation=parameter_values["alpha_rotation"] if self.use_differential_rotation else 0.0,
            i_star=i_star, convective_coefficients=convective_coefficients,
        )

    def compute(self, parameter_values, dataset, x0_input=None):
        velocity = self._velocity_axis(dataset, x0_input)
        offset = 0.0 if self.rv_offset is None else parameter_values[self.rv_offset]
        return self._profile(parameter_values, velocity - offset)


class SubsetSpectralRotation(SpectralRotation):
    model_class = "subset_spectral_rotation"
    split_rv_offsets = True

    def initialize_model(self, mc, **kwargs):
        super().initialize_model(mc, **kwargs)
        self.subset_offsets = ()
        if not self.dataset_rv_offset:
            return
        count = max((dataset.submodel_flag or 1 for dataset in mc.dataset_dict.values()
                     if self.model_name in dataset.models), default=1)
        self.subset_offsets = tuple(f"rv_offset_sub{index}" for index in range(count))
        self.list_pams_dataset.update(self.subset_offsets)
        star = mc.common_models[self.stellar_ref]
        for defaults, source in ((self.default_bounds, star.default_bounds),
                                 (self.default_spaces, star.default_spaces),
                                 (self.default_priors, star.default_priors)):
            defaults.update(dict.fromkeys(self.subset_offsets, source[self.rv_offset]))

    def initialize_model_dataset(self, mc, dataset, **kwargs):
        if not self.subset_offsets:
            return
        present = np.unique(dataset.submodel_id) if dataset.submodel_flag else [0]
        for index, name in enumerate(self.subset_offsets):
            for properties in (self.bounds, self.spaces, self.prior_kind, self.prior_pams,
                               self.fix_list, self.starts):
                dataset_properties = properties.setdefault(dataset.name_ref, {})
                if self.rv_offset in dataset_properties:
                    dataset_properties.setdefault(name, dataset_properties[self.rv_offset])
            if index not in present:
                # The framework registers the union of dataset parameters on each dataset.
                self.fix_list[dataset.name_ref][name] = get_2darray_from_val(0.0)

    def compute(self, parameter_values, dataset, x0_input=None):
        if not dataset.submodel_flag:
            if not self.subset_offsets:
                return super().compute(parameter_values, dataset, x0_input)
            velocity = self._velocity_axis(dataset, x0_input)
            return self._profile(parameter_values, velocity - parameter_values[self.subset_offsets[0]])

        subset = np.asarray(dataset.submodel_id, dtype=int)
        selected = (subset >= 0) & (subset < dataset.submodel_flag)
        if x0_input is not None:
            if not self.subset_offsets:
                return super().compute(parameter_values, dataset, x0_input)
            if np.array_equal(x0_input, dataset.x0):
                return self.compute(parameter_values, dataset)
            present = np.unique(subset[selected])
            if present.size == 1:
                velocity = self._velocity_axis(dataset, x0_input)
                offset = parameter_values[self.subset_offsets[present[0]]]
                return self._profile(parameter_values, velocity - offset)
            # A prediction grid has no way to distinguish different subset offsets.
            return np.zeros_like(x0_input, dtype=float)

        velocity = self._velocity_axis(dataset, None)
        if self.subset_offsets:
            offsets = np.array([parameter_values[name] for name in self.subset_offsets])
            offset = offsets[subset[selected]]
        else:
            offset = 0.0 if self.rv_offset is None else parameter_values[self.rv_offset]
        profile = np.zeros_like(velocity)
        profile[selected] = self._profile(parameter_values, velocity[selected] - offset)
        return profile


class SubsetSpectralRotationPolynomial(SubsetSpectralRotation):
    model_class = "subset_spectral_rotation_polynomial"
    default_common = "polynomial_trend"

    def initialize_model(self, mc, **kwargs):
        super().initialize_model(mc, **kwargs)
        for ref in np.atleast_1d(kwargs.get("common") or []):
            if ref not in self.common_ref:
                self.common_ref.append(ref)
        self.polynomial_parameters = tuple(
            f"poly_c{order}" for order in range(1, kwargs.get("polynomial_order", 6) + 1)
        )
        self.list_pams_common.update(self.polynomial_parameters)

    def _profile(self, parameter_values, velocity):
        profile = super()._profile(parameter_values, velocity)
        coefficients = [0.0] + [parameter_values[name] for name in self.polynomial_parameters]
        if not self.baseline_RV:
            velocity = velocity * (self.reference_wavelength / (constants.speed / 1000))
        return profile + polynomial.polyval(velocity, coefficients)
