"""UltraNest with slice proposals."""

from pyorbit.samplers.pyorbit_ultranest import pyorbit_ultranest

__all__ = ["pyorbit_ultranest_stepsampler"]


def pyorbit_ultranest_stepsampler(config_in, input_datasets=None, return_output=None):
    return pyorbit_ultranest(config_in, input_datasets, return_output, _stepsampler=True)
