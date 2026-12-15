#!/bin/bash
# Tests of the autocorrelation report of emcee fits (results_analysis.print_integrated_ACF), which pyorbit_emcee
# runs at every save and pyorbit_results once (run on a compute node with 4 cores):
#     tests_fast/acf_tests.sh EMCEE_DIR [NTHIN [FIT.yaml [fork]]]
# EMCEE_DIR: the emcee folder of a fit (sampler_chain.p, theta_dict.p), long enough for the convergence table;
# NTHIN: its thinning (default 50); FIT.yaml: its configuration (test 3); "fork": test 3 only (after a run of test 1).
#   1  the whole chain: what this tree returns and prints, with 1 and with 4 worker processes, against the unmodified
#      PyORBIT 12: every array and the text must be equal, bit for bit; wall times
#   2  the same for the first 1500, 600 and 100 saved steps (short chains: the other branches of the function)
#   3  as pyorbit_emcee does it: the worker processes are forked from a process that has used the compiled
#      likelihood on threads; the report must be that of test 1 and the likelihood must give the same values after
# Each test prints one line starting with PASS or FAIL; the last line is "ACF TESTS: n failed".
. "$(dirname "$(readlink -f "$0")")/env.sh"
D=${1:?usage: acf_tests.sh EMCEE_DIR [NTHIN [FIT.yaml [fork]]]}
NTHIN=${2:-50}
Y=$3
W=$DEV/acf_tests; mkdir -p $W $DEV/.mpl
T=$TREE/tests_fast/acf_test.py
fails=0
verdict () { if [ "$1" = 0 ]; then echo "PASS $2"; else echo "FAIL $2"; fails=$((fails + 1)); fi; }

if [ "$4" != fork ]; then
bad=0
REF $T dump $W/ref_all.npz $D $NTHIN 2> $W/ref_all.err || bad=1
NEW $T dump $W/new_all_1.npz $D $NTHIN 1 2> $W/new_all_1.err || bad=1
NEW $T dump $W/new_all_4.npz $D $NTHIN 4 2> $W/new_all_4.err || bad=1
REF $T compare $W/ref_all.npz $W/new_all_1.npz || bad=1
REF $T compare $W/ref_all.npz $W/new_all_4.npz || bad=1
verdict $bad "1 autocorrelation report of the whole chain: unmodified PyORBIT 12, this tree with 1 and with 4 worker processes"

bad=0
for n in 1500 600 100; do
    REF $T dump $W/ref_$n.npz $D $NTHIN 1 $n 2> $W/ref_$n.err || bad=1
    NEW $T dump $W/new_$n.npz $D $NTHIN 4 $n 2> $W/new_$n.err || bad=1
    REF $T compare $W/ref_$n.npz $W/new_$n.npz || bad=1
done
verdict $bad "2 the same for the first 1500, 600 and 100 saved steps"
fi

if [ -n "$Y" ]; then
    export NUMBA_CACHE_DIR=$W/.numba
    NEW $TREE/tests_fast/acf_fork_test.py $Y $D $NTHIN $W/ref_all.npz 2> $W/fork.err | grep -v "^PASS$\|^FAIL$"
    verdict ${PIPESTATUS[0]} "3 worker processes forked from a process that uses the compiled likelihood on threads"
fi
echo "ACF TESTS: $fails failed"
