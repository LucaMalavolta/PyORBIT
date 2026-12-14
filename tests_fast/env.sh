# Environment of the port's tests (sourced by the test scripts; run them on a compute node, never on a login node).
#   REF  : python of the PyORBIT 12 environment with the unmodified PyORBIT (installed, or PYORBIT12_REF_TREE)
#   NEW  : the same python with this tree first on PYTHONPATH
#
# Paths of the machine the tests run on: set them in the environment, or in tests_fast/env.local.sh
# (ignored by git; snapshot.sh copies it along), for example
#     PYORBIT12_ENV_BIN=/path/to/pyorbit12-env/bin     # python of an environment with unmodified PyORBIT 12
#     PYORBIT12_FAST_DEV=/path/to/test-work-folder      # cfg/ (test configurations), out/, snapshots/
#     PYORBIT12_REF_TREE=/path/to/unmodified/PyORBIT    # optional: a checkout of the unmodified PyORBIT to compare with;
#                                                       # without it the reference is the PyORBIT installed in that environment
_env_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "$_env_dir/env.local.sh" ] && . "$_env_dir/env.local.sh"
unset _env_dir
E12=${PYORBIT12_ENV_BIN:?set PYORBIT12_ENV_BIN (see tests_fast/env.sh)}
TREE=${PYORBIT12_FAST_TREE:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
DEV=${PYORBIT12_FAST_DEV:?set PYORBIT12_FAST_DEV (see tests_fast/env.sh)}
V12=${PYORBIT12_REF_TREE:-}
export PYTHONNOUSERSITE=1 MPLBACKEND=Agg PYTHONUNBUFFERED=1
export JAX_PLATFORMS=cpu CUDA_VISIBLE_DEVICES= JAX_ENABLE_X64=true
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MPLCONFIGDIR=$DEV/.mpl
unset PYTHONPATH
REFPATH=${V12:+PYTHONPATH=$V12}                         # empty: the installed PyORBIT is the reference
REF () { env -u PYTHONPATH $REFPATH "$E12/python" "$@"; }
NEW () { env PYTHONPATH=$TREE "$E12/python" "$@"; }
