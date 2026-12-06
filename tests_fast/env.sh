# Environment of the port's tests (sourced by the test scripts; run them on a compute node, never on a login node).
#   REF  : python of the PyORBIT 12 environment with the unmodified clone it was installed from
#   NEW  : the same python with this tree first on PYTHONPATH
E12=/work2/lbuc/jzhao/PyORBIT_fast_envs/pyorbit12/bin
TREE=${PYORBIT12_FAST_TREE:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
DEV=${PYORBIT12_FAST_DEV:-/work2/lbuc/jzhao/PyORBIT_fast_runs/pyorbit12_fast_dev}
export PYTHONNOUSERSITE=1 MPLBACKEND=Agg PYTHONUNBUFFERED=1
export JAX_PLATFORMS=cpu CUDA_VISIBLE_DEVICES= JAX_ENABLE_X64=true
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MPLCONFIGDIR=$DEV/.mpl
unset PYTHONPATH
REF () { env -u PYTHONPATH "$E12/python" "$@"; }
NEW () { env PYTHONPATH=$TREE "$E12/python" "$@"; }
