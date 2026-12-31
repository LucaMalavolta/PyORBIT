import numpy as np

from pyorbit.classes.model_container_nested_priors import ModelContainerNestedPriors


class ModelContainerUltranest(ModelContainerNestedPriors):

    sampler_option_defaults = {
        'wrapped_params': None,
        'num_test_samples': 2,
        'vectorized': False,
        'storage_backend': 'hdf5',
        'resume': True,
        'warmstart_max_tau': -1,
    }
    run_option_defaults = {
        'dKL': 0.5,
        'Lepsilon': 0.001,
        'log_interval': None,
        'viz_callback': 'auto',
        'region_class': 'MLFriends',
        'insertion_test_zscore_threshold': 4,
        'insertion_test_window': 10,
        'widen_before_initial_plateau_num_warn': 10000,
        'widen_before_initial_plateau_num_max': 50000,
    }
    step_option_defaults = {
        'scale': 1.0,
        'check_nsteps': 'move-distance',
        'region_filter': False,
        'generate_direction': 'generate_mixture_random_direction',
        'starting_point_selector': 'select_random_livepoint',
        'log': False,
    }

    def __init__(self):
        super().__init__()

        self.include_priors = False
        self.nested_sampling_parameters = {'shutdown_jitter': False,
                                           'nlive': 500,
                                           'desired_accuracy': 0.5,
                                           'min_ess':400,
                                           'improvement_loops': 3,
                                           'include_priors': False}

        self.output_directory = None

    def ultranest_transform(self, cube):
        theta = self.nested_prior_transform(cube)
        if self.joint_prior_plan().groups:
            # UltraNest stores and checks transformed points on resume.
            # Non-finite proposals use a finite boundary that check_bounds rejects.
            theta = np.where(np.isfinite(theta), theta, self.bounds[:, 0])
        return theta

    def ultranest_call(self, theta):
        chi_out = self.nested_log_likelihood(theta)
        if not np.isfinite(chi_out) or chi_out < -0.5e10:
            return -0.5e10
        return chi_out


    def ultranest_call_batch(self, thetas):
        return np.asarray([self.ultranest_call(theta) for theta in thetas])
