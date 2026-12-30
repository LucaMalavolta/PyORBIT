"""Static dynesty entry point and callback names for legacy checkpoints."""

from pyorbit.samplers.pyorbit_dynesty import (
    dynesty_loglikelihood,
    dynesty_priors,
    pyorbit_dynesty,
)

__all__ = ["pyorbit_dynesty_static"]


def pyorbit_dynesty_static(config_in, input_datasets=None, return_output=None):
    return pyorbit_dynesty(config_in, input_datasets, return_output, _static=True)
