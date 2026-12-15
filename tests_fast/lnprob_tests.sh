#!/bin/bash
# The log-probability of this tree against the reference values of the unmodified PyORBIT 12 (tests_fast/baseline.sh),
# at the same parameter vectors (compute node, about 2 minutes):
#     tests_fast/lnprob_tests.sh            # configurations of $CONFIGS (default: nogp2p gp2p gp3p and three var_*)
# For every configuration: the values of this tree (compiled likelihood when it is available) against the reference
# (lnprob_compare.py), the batch evaluation against the single calls, the compiled ln-prior against mc.log_priors,
# and the time per call.  With PYORBIT_FAST=0 this tree must reproduce the reference with its Python code.
. "$(dirname "$(readlink -f "$0")")/env.sh"
mkdir -p $DEV/out $DEV/.mpl
TAG=${TAG:-new}
fails=0
for c in ${CONFIGS:-nogp2p gp2p gp3p var_rv var_gp var_gp_two_rv}; do
    echo "== $c"
    NEW $TREE/tests_fast/lnprob_dump.py $DEV/cfg/$c.yaml $DEV/out/${TAG}_$c --thetas $DEV/out/ref_${c}_thetas.npy --time \
        > $DEV/out/${TAG}_$c.log 2>&1 || { echo "FAIL dump of $c (see $DEV/out/${TAG}_$c.log)"; tail -5 $DEV/out/${TAG}_$c.log; fails=$((fails + 1)); continue; }
    grep -a "PyORBIT-fast" $DEV/out/${TAG}_$c.log
    grep -a '^{' $DEV/out/${TAG}_$c.log | tail -1 | tr ',' '\n' | grep -a "fast_plan\|us_per_call\|batch_identical\|batch_max\|log_priors_batch\|numba_threads\|n_finite" | tr '\n' ' '; echo
    echo "   reference: $(tr ',' '\n' < $DEV/out/ref_${c}_info.json | grep -a 'us_per_call' | tr -d '\n ')"
    NEW $TREE/tests_fast/lnprob_compare.py $DEV/out/ref_$c $DEV/out/${TAG}_$c | sed 's/^/   /'
    [ "${PIPESTATUS[0]}" = 0 ] || fails=$((fails + 1))
    if grep -aq '"fast_plan": true' $DEV/out/${TAG}_$c.log; then
        grep -aq '"batch_identical_to_single": true' $DEV/out/${TAG}_$c.log || { echo "   FAIL batch evaluation differs from the single calls"; fails=$((fails + 1)); }
        grep -aq '"log_priors_batch_agree": true' $DEV/out/${TAG}_$c.log || { echo "   FAIL compiled ln-prior differs from mc.log_priors"; fails=$((fails + 1)); }
    fi
done
echo "LNPROB TESTS: $fails failed"
