"""MPI entry point for the PyDE and emcee driver."""

from contextlib import redirect_stdout
import os

from pyorbit.common import gpu_backend
from pyorbit.samplers.pyorbit_emcee import pyorbit_emcee

__all__ = ["pyorbit_emcee_mpi"]


def log_priors_likelihood_blob(theta):
    # Older MPI checkpoints refer to the likelihood function in this module.
    from pyorbit.samplers.pyorbit_emcee import log_priors_likelihood_blob as evaluate

    return evaluate(theta)


def pyorbit_emcee_mpi(config_in, input_datasets=None, return_output=None):
    try:
        from mpi4py import MPI
        from schwimmbad import MPIPool
    except (ImportError, RuntimeError) as exc:
        raise RuntimeError("emcee_mpi requires MPI, mpi4py and schwimmbad") from exc

    if MPI.COMM_WORLD.size < 2:
        raise ValueError("Launch emcee_mpi with mpiexec and at least two MPI ranks")
    if gpu_backend.gpu_enabled():
        raise ValueError("emcee_mpi supports CPU evaluation")

    if MPI.COMM_WORLD.rank == 0:
        return pyorbit_emcee(config_in, input_datasets, return_output, _mpi_pool=MPIPool)

    # Every rank prepares the model so MPI can send just the walker coordinates.
    with open(os.devnull, "w") as stream, redirect_stdout(stream):
        return pyorbit_emcee(config_in, input_datasets, return_output, _mpi_pool=MPIPool)
