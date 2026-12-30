import numpy as np

from pyorbit.classes.model_container_nested_priors import ModelContainerNestedPriors


class ModelContainerUltranest(ModelContainerNestedPriors):

    def __init__(self):
        super().__init__()

        # Default values, taken from the PyPolyChord wrapper in PolyChord official distribution, V1.9
        self.include_priors = False
        self.nested_sampling_parameters = {'shutdown_jitter': False,
                                           'nlive': 500,
                                           'desired_accuracy': 0.5,
                                           'update_interval_iter_fraction': 0.4,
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
