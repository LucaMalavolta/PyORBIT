from pyorbit.subroutines.common import *
from pyorbit.models.abstract_model import AbstractModel
from pyorbit.models.abstract_gaussian_processes import (
    AbstractGaussianProcesses,
    gaussian_log_likelihood,
)
from pyorbit.keywords_definitions import *

from scipy.linalg import cho_factor, cho_solve

try:
    import pyaneti
except:
    pass

class GP_Pyaneti_QuasiPeriodicActivity(AbstractModel, AbstractGaussianProcesses):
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

        try:
            import pyaneti
        except (ModuleNotFoundError,ImportError):
            print("ERROR: pyaneti not installed, this will not work")
            quit()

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


        self.internal_parameter_values = None
        self._dist_t1 = None
        self._dist_t2 = None
        self._added_datasets = 0
        self.dataset_ordering = {}
        self.inds_cache = None

        self._original_x0 = []
        self._dataset_x0 = []
        self._dataset_e2 = []
        self._dataset_names = {}

        self._dataset_nindex = []

        self.use_derivative_dict = {}

        self.internal_coefficients = []

        self._dataset_ej2 = []
        self._dataset_res = []

        self._added_datasets = 0
        self._n_cov_matrix = 0

        self.pi2 = np.pi * np.pi

        ### NEW Addded in PyORBIT v10.10
        self._dataset_rvflag_dict = {}

    def initialize_model(self, mc,  **kwargs):

        self._prepare_hyperparameter_conditions(mc, **kwargs)
        self._prepare_rotation_replacement(mc, **kwargs)
        self._prepare_decay_replacement(mc, **kwargs)

    def initialize_model_dataset(self, mc, dataset, **kwargs):

        """ when reloading the .p files, the object is not reinitialized, so we have to skip the
        incremental addition of datasets if they are already present  """
        if dataset.name_ref in self._dataset_names:
            return

        ## NEW Addded in PyORBIT v10.10
        if (dataset.kind == 'RV' or dataset.kind == 'radial_velocity'):
            #TODO remove option 'RV' in version PyORBIT version 12
            self._dataset_rvflag_dict[dataset.name_ref] = True
        else:
            self._dataset_rvflag_dict[dataset.name_ref] = False

        self._dataset_nindex.append([self._n_cov_matrix,
                                     self._n_cov_matrix+dataset.n])
        self.internal_coefficients.append([0.00, 0.00])

        self._original_x0.append(dataset.x0)

        self._dataset_x0 = np.append(self._dataset_x0, dataset.x0)
        self._dataset_e2 = np.append(self._dataset_e2, dataset.e**2)

        self._dataset_names[dataset.name_ref] = self._added_datasets
        self._n_cov_matrix += dataset.n
        self._added_datasets += 1

        self._dataset_ej2 = self._dataset_e2 * 1.
        self._dataset_res = self._dataset_e2 * 0.
        self._fake_jitter = np.zeros(self._added_datasets)

        self._set_derivative_option(mc, dataset, **kwargs)

        return


    def add_internal_dataset(self, parameter_values, dataset):

        self.update_parameter_values(parameter_values)

        self.internal_parameter_values = parameter_values

        d_ind = self._dataset_names[dataset.name_ref]
        d_nstart, d_nend = self._dataset_nindex[d_ind]

        self._dataset_ej2[d_nstart:d_nend] = self._dataset_e2[d_nstart:d_nend] + dataset.jitter**2.0
        self._dataset_res[d_nstart:d_nend] = dataset.residuals

        self.internal_coefficients[d_ind] = [parameter_values['con_amp'], parameter_values['rot_amp']]

    def _gp_covariance(self, indices, time, labels):
        coefficients = np.asarray(self.internal_coefficients)[indices].ravel()
        # PyAneti reserves five hyperparameter slots for its multidimensional
        # kernels. The quasi-periodic kernel uses the first three.
        parameters = np.concatenate((
            coefficients,
            [self.internal_parameter_values[name] for name in ("Pdec", "Oamp", "Prot")],
            np.zeros(2),
        ))
        kernel = "MQ" + str(len(indices))
        if hasattr(pyaneti, "covfunc_multigp"):
            return pyaneti.covfunc_multigp(kernel, parameters, time, time, labels, labels)

        # Older PyAneti versions require a shared grid. Use a common grid
        # for covariance construction and read back the original observations.
        grid, positions = np.unique(time, return_inverse=True)
        shared_time = np.tile(grid, len(indices))
        covariance = pyaneti.covfunc(kernel, parameters, shared_time, shared_time)
        rows = labels * grid.size + positions
        return covariance[np.ix_(rows, rows)]

    def _likelihood_for_datasets(self, indices):
        if not indices:
            return 0.0
        if not self.check_hyperparameter_values(self.internal_parameter_values):
            return -np.inf

        ranges = [self._dataset_nindex[i] for i in indices]
        rows = np.concatenate([np.arange(start, end) for start, end in ranges])
        labels = np.repeat(np.arange(len(indices)), [end - start for start, end in ranges])
        covariance = self._gp_covariance(indices, self._dataset_x0[rows], labels)
        covariance[np.diag_indices_from(covariance)] += self._dataset_ej2[rows]
        return gaussian_log_likelihood(self._dataset_res[rows], covariance)

    def lnlk_compute(self):
        return self._likelihood_for_datasets(list(range(self._added_datasets)))

    def lnlk_rvonly_compute(self, dataset_names=None):
        if dataset_names is None:
            dataset_names = [
                name for name, is_rv in self._dataset_rvflag_dict.items() if is_rv
            ]
        return self._likelihood_for_datasets([self._dataset_names[name] for name in dataset_names])

    def sample_predict(self, dataset, x0_input=None, return_covariance=False, return_variance=False):
        dataset_index = self._dataset_names[dataset.name_ref]
        indices = list(range(self._added_datasets))
        labels = np.repeat(np.arange(self._added_datasets), [
            end - start for start, end in self._dataset_nindex
        ])
        if x0_input is None:
            start, end = self._dataset_nindex[dataset_index]
            prediction_rows = slice(start, end)
            covariance = self._gp_covariance(indices, self._dataset_x0, labels)
        else:
            prediction_rows = slice(self._n_cov_matrix, None)
            covariance = self._gp_covariance(
                indices, np.concatenate((self._dataset_x0, x0_input)),
                np.concatenate((labels, np.full(len(x0_input), dataset_index))),
            )

        observations = slice(0, self._n_cov_matrix)
        observed_covariance = covariance[observations, observations] + np.diag(self._dataset_ej2)
        cross_covariance = covariance[prediction_rows, observations]
        factor = cho_factor(observed_covariance)
        prediction = cross_covariance @ cho_solve(factor, self._dataset_res)

        if return_covariance:
            print('Covariance matrix output not implemented - ERROR')
            quit()
        if return_variance:
            solved = cho_solve(factor, cross_covariance.T)
            variance = np.diag(covariance[prediction_rows, prediction_rows])
            variance = variance - np.sum(cross_covariance * solved.T, axis=1)
            return prediction, np.sqrt(np.maximum(variance, 0.0))
        return prediction

    def sample_conditional(self, dataset, x0_input=None):
        val = self.sample_predict(dataset, x0_input, return_variance=False)
        return val
