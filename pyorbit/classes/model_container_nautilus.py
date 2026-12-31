import numpy as np

from pyorbit.classes.model_container_nested_priors import ModelContainerNestedPriors


class ModelContainerNautilus(ModelContainerNestedPriors):

    sampler_option_defaults = {'periodic': None}
    run_option_defaults = {
        'timeout': np.inf,
        'verbose': True,  # PyORBIT traditionally displays progress.
    }

    def __init__(self):
        super(self.__class__, self).__init__()

        # Default values, taken from the PyPolyChord wrapper in PolyChord official distribution, V1.9
        self.include_priors = False
        self.nested_sampling_parameters = {'shutdown_jitter': False,
                                           'nthreads': 16,
                                           'include_priors': False,
                                           'default': False,
                                           'use_default': False,
                                           'use_threading_pool':True,
                                           'n_networks': 4,
                                           'equal_weight_boost': 2,
                                           'discard_exploration': True,
                                           'nautilus_nlive_multiplier': 1,}

        self.output_directory = None

    def nautilus_call(self, theta):

        chi_out = self.nested_log_likelihood(theta)

        """ check for finite log_likelihood"""
        if  np.isnan(chi_out):
            chi_out = -np.inf

        return chi_out

    def nautilus_call_batch(self, thetas):
        """nautilus_call for an array of points (n_points, n_dim). With the compiled
        likelihood the points are evaluated on threads by the kernel a single call
        uses, so the values are those of nautilus_call; without it this is a loop."""
        thetas = np.atleast_2d(np.asarray(thetas, dtype=np.double))
        if not self.fast_available():
            return np.array([self.nautilus_call(theta) for theta in thetas], dtype=np.double)

        log_priors, log_likelihood = self.fast_logprob_batch(thetas, include_priors=True)
        if self.include_priors:
            chi_out = log_priors + log_likelihood
        else:
            chi_out = np.array(log_likelihood, dtype=np.double)

        """ check for finite log_likelihood"""
        if self.joint_prior_plan().groups:
            for i in np.flatnonzero(np.isfinite(chi_out)):
                chi_out[i] = self.joint_prior_log_likelihood(
                    thetas[i], chi_out[i], include_priors=self.include_priors)
        chi_out[np.isnan(chi_out)] = -np.inf

        return chi_out
