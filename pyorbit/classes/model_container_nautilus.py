from pyorbit.subroutines.common import np, nested_sampling_prior_compute
from pyorbit.classes.model_container_abstract import ModelContainer


class ModelContainerNautilus(ModelContainer):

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

    """
    def nautilus_priors(self, cube):
        theta = np.zeros(len(cube), dtype=np.double)

        for i in range(0, len(cube)):
            theta[i] = nested_sampling_prior_compute(
                cube[i], self.priors[i][0], self.priors[i][2], self.spaces[i])
        return theta
    """

    def nautilus_call(self, theta):

        chi_out = self(theta, self.include_priors)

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
        chi_out[np.isnan(chi_out)] = -np.inf

        return chi_out
