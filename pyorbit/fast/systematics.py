"""Pack deterministic model terms for the compiled likelihood."""

import numpy as np
from numba import njit

from pyorbit.models.cheops_detrending import CheopsDetrending
from pyorbit.models.cheops_factormodel import CheopsFactorModel
from pyorbit.models.common_jitter import Jitter
from pyorbit.models.common_offset import Offset
from pyorbit.models.detrending import ExponentialDetrending, FullDetrending, PolynomialDetrending
from pyorbit.models.dilution_factor import DilutionFactor, LocalDilutionFactor
from pyorbit.models.normalization_factor import (
    LocalNormalizationFactor, NormalizationFactor, SubsetNormalizationFactor,
)
from pyorbit.models.polynomial_trend import (
    LocalPolynomialTrend, PolynomialTrend, SharedPolynomialTrend, SubsetPolynomialTrend,
)


ADD, UNITARY, NORMALIZE, JITTER = range(4)
LINEAR, EXP, EXP10 = range(3)

_FIELDS = [
    ('trend_models', 'i'), ('trend_points', 'i'), ('trend_terms', 'i'),
    ('trend_coefficients', 'i'), ('trend_coordinates', 'f'), ('trend_scales', 'f'),
]

_SCALAR_MODELS = {
    NormalizationFactor: 'n_factor',
    LocalNormalizationFactor: 'n_factor',
    DilutionFactor: 'd_factor',
    LocalDilutionFactor: 'd_factor',
    Offset: 'offset',
    Jitter: 'jitter',
}
_POLYNOMIAL_MODELS = (PolynomialTrend, LocalPolynomialTrend, SharedPolynomialTrend)
_DETRENDING_MODELS = (PolynomialDetrending, ExponentialDetrending, FullDetrending)
_CHEOPS_MODELS = (CheopsDetrending, CheopsFactorModel)


@njit(cache=True, error_model='numpy', nogil=True, inline='always')
def _transform(value, op):
    if op == EXP:
        return np.exp(value)
    if op == EXP10:
        return 10.0 ** value
    return value


@njit(cache=True, error_model='numpy', nogil=True)
def apply_systematics(pv, model, unitary, normalization, jitter, first, last,
                      models, points, terms, coefficients, coordinates, scales):
    for k in range(first, last):
        mode, i0, i1, t0, t1, baseline, factor, op = models[k]
        for j in range(i0, i1):
            value = pv[baseline]
            for t in range(t0, t1):
                x0, c0, c1, origin, offset, term_op = terms[t]
                x = (coordinates[x0 + j - i0] - pv[origin] - pv[offset]) / scales[t]
                # Match numpy.polynomial.polynomial.polyval, including NaN coordinates.
                term = pv[coefficients[c1 - 1]] + x * 0.0
                for c in range(c1 - 2, c0 - 1, -1):
                    term = pv[coefficients[c]] + term * x
                value += _transform(term, term_op)
            value = _transform(value, op) * pv[factor]
            index = points[j]
            if mode == ADD:
                model[index] += value
            elif mode == UNITARY:
                unitary[index] += value
            elif mode == NORMALIZE:
                normalization[index] *= value
            else:
                jitter[index] += value


class Systematics:
    def __init__(self, constant):
        self.constant = constant
        self.models = []
        self.points = []
        self.terms = []
        self.coefficients = []
        self.coordinates = []
        self.coordinate_count = 0
        self.scales = []

    def _add_term(self, coordinate, coefficients, origin, offset, scale=1.0, op=LINEAR):
        coordinate = np.asarray(coordinate, dtype=np.float64)
        c0 = len(self.coefficients)
        self.coefficients.extend(coefficients)
        self.terms.append((self.coordinate_count, c0, len(self.coefficients), origin, offset, op))
        self.coordinates.append(coordinate)
        self.coordinate_count += coordinate.size
        self.scales.append(scale)

    def _add_model(self, mode, indices, first_term, baseline, factor, op=LINEAR):
        i0 = len(self.points)
        self.points.extend(indices)
        self.models.append((mode, i0, len(self.points), first_term, len(self.terms), baseline, factor, op))

    def add(self, model, dataset, start, resolve):
        model_type = type(model)
        if (model_type not in _SCALAR_MODELS and model_type not in _POLYNOMIAL_MODELS
                and model_type not in _DETRENDING_MODELS and model_type not in _CHEOPS_MODELS
                and model_type not in (SubsetPolynomialTrend, SubsetNormalizationFactor)):
            return False

        def parameter(name, default=None):
            index = resolve(name)
            if index is not None:
                return index
            if default is not None:
                return self.constant(default)
            raise ValueError(f'{model.model_name} is missing parameter {name}')

        zero, one = self.constant(0.0), self.constant(1.0)
        indices = np.arange(start, start + dataset.n)
        if getattr(model, 'jitter_model', False):
            mode = JITTER
        elif model.unitary_model:
            mode = UNITARY
        elif model.normalization_model:
            mode = NORMALIZE
        else:
            mode = ADD
        first_term = len(self.terms)

        if model_type in _SCALAR_MODELS:
            baseline = parameter(_SCALAR_MODELS[model_type])
            self._add_model(mode, indices, first_term, baseline, one)
        elif model_type in (SubsetPolynomialTrend, SubsetNormalizationFactor):
            ids = dataset.submodel_id
            for subset in range(dataset.submodel_flag):
                selected = ids == subset
                first_term = len(self.terms)
                if model_type is SubsetNormalizationFactor:
                    baseline = parameter(f'n_factor_sub{subset}')
                else:
                    coefficients = [zero] * model.starting_order + [
                        parameter(f'poly_sub{subset}_c{i}')
                        for i in range(model.starting_order, model.order + 1)]
                    origin = parameter(f'x_zero_sub{subset}')
                    self._add_term(dataset.x[selected], coefficients, origin, zero, model.time_interval)
                    baseline = zero
                self._add_model(mode, indices[selected], first_term, baseline, one)
            if mode == NORMALIZE:
                excluded = ~np.isin(ids, np.arange(dataset.submodel_flag))
                self._add_model(mode, indices[excluded], len(self.terms), zero, one)
        elif model_type in _POLYNOMIAL_MODELS:
            coefficients = [zero] * model.starting_order + [
                parameter(f'poly_c{i}') for i in range(model.starting_order, model.order + 1)]
            origin = parameter('x_zero')
            offset = parameter('x_offset', 0.0) if model_type is SharedPolynomialTrend else zero
            factor = parameter('poly_factor') if model_type is SharedPolynomialTrend else one
            self._add_term(dataset.x, coefficients, origin, offset, model.time_interval)
            self._add_model(mode, indices, first_term, zero, factor)
        elif model_type in _CHEOPS_MODELS:
            # Evaluate the diagnostic basis at unit scale so the sampled or
            # fixed scale_factor multiplies the full trend during the fit.
            names = [name for name in model.list_pams_dataset if name != 'scale_factor']
            values = dict.fromkeys(names, 0.0)
            factor = one
            if model_type is CheopsFactorModel:
                values['scale_factor'] = 1.0
                factor = parameter('scale_factor')
            for name in names:
                values[name] = 1.0
                self._add_term(model.compute(values, dataset), (zero, parameter(name)), zero, zero)
                values[name] = 0.0
            self._add_model(mode, indices, first_term, zero, factor)
        else:
            exp_op = EXP if model.natural_base else EXP10
            for name, order in model.pams_order.items():
                coefficients = [zero] + [parameter(f'det_{name}_c{i}') for i in range(1, order + 1)]
                origin = parameter(f'x_zero_{name}')
                term_op = LINEAR
                if model_type is FullDetrending and model.detrending_type[name] == 'exponential_detrending':
                    term_op = exp_op
                self._add_term(dataset.ancillary[name], coefficients, origin, zero, op=term_op)
            model_op = LINEAR
            if model_type is not FullDetrending and model.exponential_detrending:
                model_op = exp_op
            baseline = parameter('det_c0', model.baseline_value)
            self._add_model(mode, indices, first_term, baseline, one, model_op)

        return True

    def pack(self, packer):
        packer.set('trend_models', np.asarray(self.models, dtype=np.int64))
        packer.set('trend_points', self.points)
        packer.set('trend_terms', np.asarray(self.terms, dtype=np.int64))
        packer.set('trend_coefficients', self.coefficients)
        packer.set('trend_coordinates', np.concatenate(self.coordinates) if self.coordinates else [])
        packer.set('trend_scales', self.scales)
