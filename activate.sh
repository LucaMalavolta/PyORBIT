# PyORBIT 12 fast: activation.  Use AFTER the PyORBIT 12 environment is active:
#
#     conda activate pyorbit12            # or however your PyORBIT 12 environment is activated
#     source /path/to/PyORBIT_v12-fast/activate.sh
#
# After this, `pyorbit_run` / `pyorbit_results` (and `import pyorbit`) use the package in this
# directory instead of the PyORBIT 12 clone the environment was installed from.  Nothing in the
# environment or in that clone is modified.  To go back: open a new shell.
_PYORBIT12_FAST_HOME="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)"
export PYORBIT12_FAST_HOME="${_PYORBIT12_FAST_HOME}"
export PYTHONPATH="${_PYORBIT12_FAST_HOME}${PYTHONPATH:+:${PYTHONPATH}}"
export PATH="${_PYORBIT12_FAST_HOME}/bin:${PATH}"
export PYTHONNOUSERSITE=1
# one BLAS/OpenMP thread per process: parallelism comes from the samplers / numba
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset _PYORBIT12_FAST_HOME
