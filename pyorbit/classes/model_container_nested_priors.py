"""Joint Gaussian prior transforms shared by the nested samplers."""

import weakref

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import ndtri
from scipy.stats import multivariate_normal

from pyorbit.classes.model_container_abstract import ModelContainer
from pyorbit.subroutines.common import (
    cosine_angle_to_sampler,
    get_fix_val,
    nested_sampling_prior_compute,
    sampling_log_jacobian,
    sine_angle_to_sampler,
)


# Move physical values into the coordinates expected by the likelihood.
_PRIOR_SPACE_FUNCTIONS = {
    'Linear': None,
    'Log_Base2': np.log2,
    'Logarithmic': np.log2,
    'Log_Base10': np.log10,
    'Log_Natural': np.log,
    'Sine_Angle': sine_angle_to_sampler,
    'Cosine_Angle': cosine_angle_to_sampler,
}

class _JointGaussianPrior:
    """Map a joint physical prior to the fitted coordinates of one model."""

    def __init__(self, owner, names, distribution, spaces, dataset_name=None):
        self.owner = weakref.ref(owner)
        self.dataset_name = dataset_name
        self.names = tuple(names)
        self.distribution = distribution
        sampler_indices = owner.sampler_parameters
        parameter_indices = owner.parameter_index
        transformations = owner.transformation
        if dataset_name is not None:
            sampler_indices = sampler_indices[dataset_name]
            parameter_indices = parameter_indices[dataset_name]
            transformations = transformations[dataset_name]
        self.transformations = transformations

        fixed, sampled, derived = [], [], []
        fixed_values, indices = [], []
        for i, name in enumerate(self.names):
            if name in sampler_indices and name in parameter_indices:
                sampled.append(i)
                indices.append(sampler_indices[name])
            elif transformations.get(name) is get_fix_val:
                fixed.append(i)
                fixed_values.append(get_fix_val(None, owner.fixed, parameter_indices[name]))
            elif name in parameter_indices or (
                getattr(owner, 'linear_ephemeris', None) is not None and name in ('P', 'Tc')
            ):
                derived.append(i)
            else:
                raise ValueError(f'The multivariate prior refers to an unavailable parameter {name!r}')

        self.indices = np.asarray(indices, dtype=np.intp)
        self.spaces = [_PRIOR_SPACE_FUNCTIONS[spaces[i]] for i in indices]
        self.sampled_names = tuple(self.names[i] for i in sampled)
        self.derived_names = tuple(self.names[i] for i in derived)

        # Put fixed variables first. The trailing block of the Cholesky factor
        # gives the covariance factor conditional on their physical values.
        order = fixed + sampled + derived
        mean = distribution.mean[order]
        factor = np.linalg.cholesky(distribution.cov[np.ix_(order, order)])
        nf = len(fixed)
        if nf:
            z_fixed = solve_triangular(factor[:nf, :nf], np.asarray(fixed_values) - mean[:nf], lower=True)
            mean = mean[nf:] + factor[nf:, :nf] @ z_fixed
            factor = factor[nf:, nf:]

        ns = len(sampled)
        self.mean = mean[:ns]
        self.factor = factor[:ns, :ns]
        if derived:
            # The sampled block uses the Gaussian marginal. The conditional
            # density of any derived parameters is evaluated at the model output.
            self.derived_cross = factor[ns:, :ns]
            derived_factor = factor[ns:, ns:]
            self.derived_prior = multivariate_normal(
                mean[ns:], derived_factor @ derived_factor.T)

    def apply(self, cube, theta):
        probabilities = cube[..., self.indices]
        valid = np.all((0. < probabilities) & (probabilities < 1.), axis=-1, keepdims=True)
        normals = ndtri(np.where(valid, probabilities, 0.5))
        physical = self.mean + normals @ self.factor.T
        for j, transform in enumerate(self.spaces):
            if transform is not None:
                physical[..., j] = transform(physical[..., j])
        theta[..., self.indices] = np.where(valid, physical, np.nan)

    def likelihood_correction(self, theta, include_priors):
        if not self.derived_names and not include_priors:
            return 0.

        owner = self.owner()
        if self.dataset_name is None:
            values = owner.convert(theta)
        else:
            values = owner.convert(theta, self.dataset_name)

        correction = 0.
        if self.derived_names:
            derived_values = np.array([values[name] for name in self.derived_names])
            if self.sampled_names:
                physical = np.array([values[name] for name in self.sampled_names])
                z = solve_triangular(self.factor, physical - self.mean, lower=True)
                derived_values -= self.derived_cross @ z
            correction += self.derived_prior.logpdf(derived_values)
            correction += sum(sampling_log_jacobian(values[name], self.transformations.get(name))
                              for name in self.derived_names)

        if include_priors:
            # Remove the joint term already returned by ModelContainer.__call__.
            # The cube transform and the conditional term above apply it once.
            correction -= self.distribution.logpdf([values[name] for name in self.names])
            correction -= sum(sampling_log_jacobian(values[name], self.transformations.get(name))
                              for name in self.names)
        return correction


def _joint_gaussian_priors(mc):
    for owner in (*mc.common_models.values(), *mc.dataset_dict.values()):
        if getattr(owner, 'multivariate_priors', False) and owner.multivariate_pams:
            yield _JointGaussianPrior(owner, owner.multivariate_pams, owner.multivariate_func, mc.spaces)

    for dataset_name, dataset in mc.dataset_dict.items():
        if 'none' in dataset.models or 'None' in dataset.models:
            continue
        for model_name in dataset.models:
            model = mc.models[model_name]
            if (getattr(model, 'residuals_analysis', False) and
                    dataset_name == model.y_dataset and dataset_name != model.x_dataset):
                continue
            if getattr(model, 'multivariate_priors', {}).get(dataset_name):
                yield _JointGaussianPrior(model, model.multivariate_pams[dataset_name],
                                          model.multivariate_func[dataset_name], mc.spaces, dataset_name)


class _JointPriorPlan:
    def __init__(self, mc):
        self.priors = mc.priors
        self.spaces = mc.spaces
        self.groups = tuple(_joint_gaussian_priors(mc))
        indices = [i for group in self.groups for i in group.indices]
        self.indices = frozenset(indices)
        if len(self.indices) != len(indices):
            raise ValueError('A sampled parameter belongs to more than one component of the multivariate prior')

    def apply(self, cube, theta):
        for group in self.groups:
            group.apply(cube, theta)


_JOINT_PRIOR_PLANS = weakref.WeakKeyDictionary()


class ModelContainerNestedPriors(ModelContainer):
    """Common Gaussian blocks for nested sampler likelihoods and transforms."""

    def joint_prior_plan(self):
        plan = _JOINT_PRIOR_PLANS.get(self)
        if plan is None or plan.priors is not self.priors or plan.spaces is not self.spaces:
            plan = _JointPriorPlan(self)
            _JOINT_PRIOR_PLANS[self] = plan
        return plan

    def nested_prior_transform(self, cube):
        plan = self.joint_prior_plan()
        cube = np.asarray(cube, dtype=np.double)
        if plan.groups and cube.shape[-1] != len(self.priors):
            raise ValueError('The unit cube must have one coordinate per sampled parameter')
        theta = np.zeros_like(cube)
        for i in range(cube.shape[-1]):
            if i not in plan.indices:
                kind, _, coeff = self.priors[i]
                theta[..., i] = nested_sampling_prior_compute(cube[..., i], kind, coeff, self.spaces[i])
        plan.apply(cube, theta)
        return theta

    def joint_prior_log_likelihood(self, theta, log_likelihood, *, include_priors):
        if np.isfinite(log_likelihood):
            for prior in self.joint_prior_plan().groups:
                log_likelihood += prior.likelihood_correction(theta, include_priors)
        return log_likelihood

    def nested_log_likelihood(self, theta):
        log_likelihood = self(theta, self.include_priors)
        return self.joint_prior_log_likelihood(theta, log_likelihood, include_priors=self.include_priors)

    def prepare_joint_prior_checkpoint(self, sampler, *, resuming, saved_model,
                                       version_attr='_nested_joint_prior_version'):
        """Validate checkpoint compatibility and return whether to save the model."""
        if not self.joint_prior_plan().groups:
            return False
        compatible = getattr(saved_model, version_attr, None) == 1
        if resuming and not compatible:
            raise ValueError(f'This {sampler} checkpoint predates joint prior transforms. '
                             'Choose a new output name to sample the multivariate prior.')
        setattr(self, version_attr, 1)
        return not compatible
