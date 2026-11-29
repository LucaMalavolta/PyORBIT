from pyorbit.subroutines.common import *
from pyorbit.models.abstract_model import AbstractModel
from pyorbit.models.abstract_gaussian_processes import AbstractGaussianProcesses
from pyorbit.keywords_definitions import *

from scipy.linalg import cho_factor, cho_solve, lapack, LinAlgError
from numpy import matrix
from scipy import spatial
import sys

__all__ = ['SPLEAF_Multidimensional_ESP']


try:
    from spleaf import cov as spleaf_cov
    from spleaf import term as spleaf_term
except (ModuleNotFoundError,ImportError):
    pass


def _spleaf_rows_in_input_order(times, sorted_rows):
    # S+LEAF returns increasing row indices for each series. Preserve the
    # input order when assigning dataset residuals and jitter masks to them.
    return [
        rows[np.argsort(np.argsort(time, kind="stable"))]
        for time, rows in zip(times, sorted_rows)
    ]


def _merge_spleaf_series(times, *values):
    merged_time, *merged_values, rows = spleaf_cov.merge_series(times, *values)
    return merged_time, *merged_values, _spleaf_rows_in_input_order(times, rows)


def _restore_spleaf_series_order(model):
    if all(
        np.array_equal(model.spleaf_time[rows], time)
        for time, rows in zip(model._dataset_x0, model.spleaf_series_index)
    ):
        return False
    model.spleaf_series_index = _spleaf_rows_in_input_order(
        model._dataset_x0, [np.sort(rows) for rows in model.spleaf_series_index]
    )
    return True


def _update_spleaf_jitter_masks(model):
    model._jitter_mask = []
    model._dataset_jitmask = []
    for name, masks in model._dataset_temporary_jitmask.items():
        rows = model.spleaf_series_index[model._dataset_nindex[name]]
        for mask in masks:
            model._dataset_jitmask.append(mask)
            model._jitter_mask.append(rows[mask])


def _spleaf_rv_log_likelihood(model, dataset_names, variance, *, use_gpu=False):
    if dataset_names is None:
        dataset_names = [
            name for name, is_rv in model._dataset_rvflag_dict.items() if is_rv
        ]
    if not dataset_names:
        return 0.0

    parameters = model.internal_parameter_values
    if not model.check_hyperparameter_values(parameters):
        return -np.inf

    series_ids = [model._dataset_nindex[name] for name in dataset_names]
    series = [model.spleaf_series_index[index] for index in series_ids]
    rv_rows = np.sort(np.concatenate(series))
    if not rv_rows.size:
        return 0.0

    rv_series = [np.searchsorted(rv_rows, rows) for rows in series]
    time = model.spleaf_time[rv_rows]
    residuals = model.spleaf_res[rv_rows]
    variance = variance[rv_rows]
    alpha = model.internal_coeff_prime[series_ids]
    beta = model.internal_coeff_deriv[series_ids]
    period, decay, amplitude = (parameters[name] for name in ("Prot", "Pdec", "Oamp"))

    if use_gpu:
        from pyorbit.subroutines.esp_gpu import esp_loglike

        alpha_per_point = np.empty_like(time)
        beta_per_point = np.empty_like(time)
        for index, rows in enumerate(rv_series):
            alpha_per_point[rows] = alpha[index]
            beta_per_point[rows] = beta[index]
        return esp_loglike(
            time, residuals, variance, period, decay, amplitude,
            alpha_per_point, beta_per_point, model.n_harmonics,
        )

    kernel = spleaf_term.ESPKernel(1.0, period, decay, amplitude, nharm=model.n_harmonics)
    covariance = spleaf_cov.Cov(
        time,
        err=spleaf_term.Error(np.sqrt(variance)),
        GP=spleaf_term.MultiSeriesKernel(kernel, rv_series, alpha, beta),
    )
    return covariance.loglike(residuals)


def _spleaf_noise_variance(model):
    variance = model.spleaf_err**2
    for index, rows in enumerate(model._jitter_mask):
        variance[rows] += model.internal_jitter[index]**2
    return variance


class SPLEAF_Multidimensional_ESP(AbstractModel, AbstractGaussianProcesses):
    ''' Three parameters out of four are the same for all the datasets, since they are related to
    the properties of the physical process rather than the observed effects on a dataset
     From Grunblatt+2015, Affer+2016
     - theta: is usually related to the rotation period of the star( or one of its harmonics);
     - lambda: is the correlation decay timescale, and it can be related to the lifetime of the active regions.
     - omega: is the length scale of the periodic component, and can be linked to the size evolution of the active regions;
     - h: represents the amplitude of the correlations '''

    default_common = 'activity'

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        super(AbstractModel, self).__init__(*args, **kwargs)

        self.model_class = 'multidimensional_gaussian_process'

        self.internal_likelihood = True
        self.delayed_lnlk_computation = True

        self.list_pams_common = OrderedSet([
            'Prot',  # Rotational period of the star
            'Pdec',  # Decay timescale of activity
            'Oamp',  # Granulation of activity
        ])
        self.list_pams_dataset = OrderedSet([
            'rot_amp', # Amplitude of the covariance matrix
            'con_amp' # Amplitude of the first derivative of the covariance matrix
        ])

        try:
            from spleaf import cov as spleaf_cov
            from spleaf import term as spleaf_term
        except (ModuleNotFoundError,ImportError):
            print("ERROR: S+LEAF package not installed, this will not work")
            quit()


        self.internal_parameter_values = None

        self._dataset_x0 = []
        self._dataset_label = []
        self._dataset_err = []
        self._dataset_names = {}

        self._jitter_mask = []
        self._dataset_jitmask = []

        self._dataset_nindex = {}
        self._dataset_njitter = {}

        self._dataset_temporary_jitmask = {}

        self.internal_coeff_prime = None
        self.internal_coeff_deriv = None

        self._dataset_ej2 = None
        self._dataset_res = None

        self._added_datasets = 0
        self._added_jitters = 0
        self.n_harmonics = 4

        self.D_spleaf = None
        self.D_param = None
        self.input_param = None

        ### NEW Addded in PyORBIT v10.10
        self._dataset_rvflag_dict = {}

    def initialize_model(self, mc,  **kwargs):

        self.n_harmonics = kwargs.get('n_harmonics', self.n_harmonics)
        print(self.model_name,  ' S+LEAF model, number of harmonics:', self.n_harmonics)
        print()

        self._prepare_hyperparameter_conditions(mc, **kwargs)
        self._prepare_rotation_replacement(mc, **kwargs)
        self._prepare_decay_replacement(mc, **kwargs)

    def initialize_model_dataset(self, mc, dataset, **kwargs):

        """ when reloading the .p files, the object is not reinitialized, so we have to skip the
        incremental addition of datasets if they are already present  """
        if dataset.name_ref in self._dataset_nindex:
            if _restore_spleaf_series_order(self):
                _update_spleaf_jitter_masks(self)
                self._reset_kernel()
            return

        ## NEW Addded in PyORBIT v10.10
        if (dataset.kind in ('RV', 'radial_velocity')):
            self._dataset_rvflag_dict[dataset.name_ref] = True
        else:
            self._dataset_rvflag_dict[dataset.name_ref] = False

        self._dataset_x0.append(dataset.x0)
        self._dataset_err.append(dataset.e)
        self._dataset_nindex[dataset.name_ref] = self._added_datasets

        self._dataset_njitter[dataset.name_ref] = []


        self._dataset_temporary_jitmask[dataset.name_ref] = []

        for var in dataset.list_pams:
            if dataset.variable_expanded[var] != 'jitter':
                continue
            self._dataset_temporary_jitmask[dataset.name_ref].append(dataset.mask[var])
            self._dataset_njitter[dataset.name_ref].append(self._added_jitters)
            self._added_jitters += 1

        self.spleaf_time, self.spleaf_res, self.spleaf_err, self.spleaf_series_index = \
            _merge_spleaf_series(self._dataset_x0, self._dataset_err, self._dataset_err)


        _update_spleaf_jitter_masks(self)

        self._added_datasets += 1

        d_ind = self._dataset_nindex[dataset.name_ref]

        self.spleaf_res[self.spleaf_series_index[d_ind]] = dataset.residuals

        self.internal_parameter_values = {
            'Prot': 30.0,
            'Pdec': 100.0,
            'Oamp': 0.35
        }

        self.internal_jitter = np.ones(self._added_jitters)
        self.internal_coeff_prime = np.ones(self._added_datasets)
        self.internal_coeff_deriv = np.ones(self._added_datasets)

        self._reset_kernel()

        self._set_derivative_option(mc, dataset, **kwargs)

        return

    def add_internal_dataset(self, parameter_values, dataset):

        self.update_parameter_values(parameter_values)
        self.internal_parameter_values = parameter_values

        d_ind = self._dataset_nindex[dataset.name_ref]
        j_ind = self._dataset_njitter[dataset.name_ref]

        self.spleaf_res[self.spleaf_series_index[d_ind]] = dataset.residuals

        for j_jit in j_ind:
            self.internal_jitter[j_jit] =  dataset.jitter[self._dataset_jitmask[j_jit]][0]

        self.internal_coeff_prime[d_ind] = parameter_values['con_amp']
        self.internal_coeff_deriv[d_ind] = parameter_values['rot_amp']


    def lnlk_compute(self):

        pass_conditions = self.check_hyperparameter_values(self.internal_parameter_values)

        if not pass_conditions:
            return -np.inf

        from pyorbit.common import gpu_backend
        if gpu_backend.gpu_enabled():
            from pyorbit.subroutines.esp_gpu import esp_loglike
            variance = _spleaf_noise_variance(self)
            alpha = np.empty_like(self.spleaf_time)
            beta = np.empty_like(self.spleaf_time)
            for index, selection in enumerate(self.spleaf_series_index):
                alpha[selection] = self.internal_coeff_prime[index]
                beta[selection] = self.internal_coeff_deriv[index]
            return esp_loglike(self.spleaf_time, self.spleaf_res, variance,
                self.internal_parameter_values['Prot'], self.internal_parameter_values['Pdec'],
                self.internal_parameter_values['Oamp'], alpha, beta, self.n_harmonics)

        """
        Randomly reset the kernel with a probability of 0.1%
        To prevent memory allocations issues I suspect are happening
        """
        random_selector = np.random.randint(1000)
        if random_selector == 50:
            self._reset_kernel()


        input_param = np.concatenate(([self.internal_parameter_values['Prot'],
                        self.internal_parameter_values['Pdec'],
                        self.internal_parameter_values['Oamp']],
                        self.internal_coeff_prime,
                        self.internal_coeff_deriv,
                        self.internal_jitter))
        self.D_spleaf.set_param(input_param, self.D_param)

        return self.D_spleaf.loglike(self.spleaf_res)


    def lnlk_rvonly_compute(self, dataset_names=None):
        from pyorbit.common import gpu_backend

        return _spleaf_rv_log_likelihood(
            self, dataset_names, _spleaf_noise_variance(self),
            use_gpu=gpu_backend.gpu_enabled(),
        )

    def sample_predict(self, dataset, x0_input=None, return_covariance=False, return_variance=False):

        input_param = np.concatenate(([self.internal_parameter_values['Prot'],
                        self.internal_parameter_values['Pdec'],
                        self.internal_parameter_values['Oamp']],
                        self.internal_coeff_prime,
                        self.internal_coeff_deriv,
                        self.internal_jitter))

        self.D_spleaf.set_param(input_param, self.D_param)
        """ I'm creating the kernel here has """

        d_ind = self._dataset_nindex[dataset.name_ref]

        self.D_spleaf.kernel['GP'].set_conditional_coef(series_id=d_ind)


        if x0_input is None:
            t_predict = dataset.x0
            sorting_predict = np.argsort(dataset.x0)
        else:
            t_predict = x0_input
            sorting_predict = np.argsort(x0_input)

        mu = np.empty_like(t_predict)

        if return_variance:
            var = np.empty_like(t_predict)
            mu[sorting_predict], var[sorting_predict]  = self.D_spleaf.conditional(self.spleaf_res, t_predict[sorting_predict], calc_cov='diag')
            return mu, np.sqrt(var)
        else:
            mu[sorting_predict] = self.D_spleaf.conditional(self.spleaf_res, t_predict[sorting_predict])
            return mu

    def _reset_kernel(self):

        kwargs = {
            'err': spleaf_term.Error(self.spleaf_err),
            'GP': spleaf_term.MultiSeriesKernel(spleaf_term.ESPKernel(1.,
                                                                    self.internal_parameter_values['Prot'],
                                                                    self.internal_parameter_values['Pdec'],
                                                                    self.internal_parameter_values['Oamp'],
                                                                    nharm=self.n_harmonics),
                                            self.spleaf_series_index,
                                            self.internal_coeff_prime,
                                            self.internal_coeff_deriv)
        }
        for n_jit in range(0, self._added_jitters):
            kwargs['jitter_'+repr(n_jit)] = spleaf_term.InstrumentJitter(self._jitter_mask[n_jit], self.internal_jitter[n_jit])

        self.D_spleaf = spleaf_cov.Cov(self.spleaf_time, **kwargs)
        self.D_param = self.D_spleaf.param[1:]
