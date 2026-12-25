"""A linear ephemeris derived from the sampled mid-times of one planet."""

from collections.abc import Mapping
from numbers import Integral

import numpy as np


class LinearEphemeris:
    def __init__(self, mc, planet_name):
        planet = mc.common_models[planet_name]
        context = f"Planet {planet_name!r}: use_linear_ephemeris"
        if planet.orbit == "dynamical":
            raise ValueError(f"{context} requires a non-dynamical orbit")
        if {"P", "Tc"}.intersection(planet.fix_list):
            raise ValueError(f"{context} derives P and Tc. Remove them from fixed.")

        # Limits on the old free parameters are optional for a derived ephemeris.
        configured_bounds = planet.model_conf.get("boundaries", {})
        self.bounds = {name: configured_bounds[name] for name in ("P", "Tc")
                       if name in configured_bounds}

        transit_times = {}
        for dataset_name, dataset in mc.dataset_dict.items():
            for model_name in dataset.models:
                model = mc.models.get(model_name)
                if getattr(model, "planet_ref", None) != planet_name:
                    continue

                if getattr(model, "individual_transit_ttv", False):
                    epoch = getattr(dataset, "id_transit", None)
                    if isinstance(epoch, Mapping):
                        epoch = epoch.get(planet_name)
                    if not isinstance(epoch, Integral) or isinstance(epoch, bool):
                        raise ValueError(
                            f"{context} requires an integer id_transit for dataset {dataset_name!r}"
                        )
                    events = [(epoch, "Tc")]
                else:
                    names = getattr(model, "Tc_names", {}).get(dataset_name, ())
                    epochs = getattr(model, "Tc_number", {}).get(dataset_name, ())
                    events = zip(epochs, names)

                local_indices = model.parameter_index.get(dataset_name, {})
                for epoch, parameter in events:
                    sources = transit_times.setdefault(epoch, {})
                    if parameter in local_indices:
                        sources[(model_name, dataset_name, parameter)] = (
                            model.transformation[dataset_name][parameter],
                            model.fixed,
                            local_indices[parameter],
                            model.sampler_parameters[dataset_name].get(parameter),
                        )
                    else:
                        # Repeated observations of a shared Tc use the same sample.
                        sources[parameter] = (
                            planet.transformation[parameter],
                            planet.fixed,
                            planet.parameter_index[parameter],
                            planet.sampler_parameters.get(parameter),
                        )

        if len(transit_times) < 2:
            raise ValueError(f"{context} requires at least two distinct observed transit IDs")

        # Use the actual cycle numbers, including gaps. Each epoch has equal
        # weight, even if it is observed by multiple instruments.
        epoch_ids = sorted(transit_times)
        epochs = np.asarray(epoch_ids, dtype=float)
        centered = epochs - epochs.mean()
        slope = centered / np.dot(centered, centered)
        intercept = 1.0 / len(epochs) - epochs.mean() * slope
        sources = []
        coefficients = []
        for epoch, period_weight, tc_weight in zip(epoch_ids, slope, intercept):
            entries = transit_times[epoch].values()
            sources.extend(entries)
            weight = np.asarray((period_weight, tc_weight)) / len(entries)
            coefficients.extend([weight] * len(entries))
        self.sources = tuple(source[:3] for source in sources)
        self.coefficients = np.asarray(coefficients).T
        self.sample_coefficients = {
            index: self.coefficients[:, column]
            for column, (*_, index) in enumerate(sources) if index is not None
        }

    def evaluate(self, theta):
        times = np.stack(np.broadcast_arrays(*[
            transform(theta, fixed, index) for transform, fixed, index in self.sources
        ]))
        # Center the times before computing the slope, which also works for BJD
        # input and for posterior chains (one column per sample in times).
        period, tc_offset = self.coefficients @ (times - times[0])
        return {"P": period, "Tc": times[0] + tc_offset}
