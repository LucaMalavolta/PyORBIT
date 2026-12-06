#!/bin/bash
# Tests of the emcee driver and of the results stage of this tree (compute node, 4 cores, about 20 minutes):
#     tests_fast/emcee_tests.sh [steps|results|vector|all]
#   steps    1  nsteps 1000, nsave 300: exactly 1000 steps are run (exact_nsteps default)
#            2  the same with exact_nsteps: False: 1200 steps, as PyORBIT 12.0.1
#            3  stopped after the first save and started again: continues to exactly 1000 steps
#   results  4  pyorbit_results -all of the unmodified PyORBIT 12 and of this tree on the SAME short GP chain:
#               Gelman-Rubin values, plots and output files compared (results_compare.py)
#   vector   5  short GP emcee with PYORBIT_FAST=0 (pool of processes) and with the compiled likelihood on threads:
#               times, and both chains checked by the unmodified PyORBIT 12 (emcee_chain_check.py)
#            6  a run saved by this tree is continued by the unmodified PyORBIT 12
# Each test prints one line starting with PASS or FAIL; the last line is "EMCEE TESTS: n failed".
. "$(dirname "$(readlink -f "$0")")/env.sh"
WHAT=${1:-all}
W=$DEV/emcee_tests; mkdir -p $W $DEV/.mpl
fails=0
verdict () { if [ "$1" = 0 ]; then echo "PASS $2"; else echo "FAIL $2"; fails=$((fails + 1)); fi; }
config () {   # $1 base config, $2 output yaml, $3 ngen, $4 nsteps, $5 nsave, $6 nburn, $7 extra line for solver/emcee
    sed -e "s/^  cpu_threads: .*/  cpu_threads: 4/" -e "s/^  safe_reload: .*/  safe_reload: False/" \
        -e "s/^    ngen: .*/    ngen: $3/" -e "s/^    nsteps: .*/    nsteps: $4/" -e "s/^    nsave: .*/    nsave: $5/" \
        -e "s/^    nburn: .*/    nburn: $6/" -e "s/^    thin: .*/    thin: 10/" $DEV/cfg/$1.yaml > $2
    [ -n "$7" ] && sed -i "s/^    thin: 10/    thin: 10\n    $7/" $2
    return 0
}
steps_done () {   # steps in the saved chain: stored samples x thin
    NEW - "$1" <<'EOF'
import sys, pickle
from pyorbit.subroutines.io_subroutines import emcee_load_from_cpickle
out = emcee_load_from_cpickle(sys.argv[1])
mc, chain = out[0], out[4]
print(int(chain.shape[1] * mc.emcee_parameters['thin']))
EOF
}

if [ $WHAT = steps ] || [ $WHAT = all ]; then
    rm -rf $W/s1 $W/s2 $W/s3; mkdir -p $W/s1 $W/s2 $W/s3
    cd $W/s1; config nogp2p t.yaml 200 1000 300 200
    NEW $TREE/bin/pyorbit_run emcee t.yaml > run.log 2>&1; rc=$?
    n=$(steps_done ./t/emcee/ 2>/dev/null | tail -1)
    [ $rc = 0 ] && [ "$n" = 1000 ]; verdict $? "1 exact_nsteps (default): asked 1000 steps with nsave 300, chain has ${n:-?} (exit $rc)"

    cd $W/s2; config nogp2p t.yaml 200 1000 300 200 "exact_nsteps: False"
    NEW $TREE/bin/pyorbit_run emcee t.yaml > run.log 2>&1; rc=$?
    n=$(steps_done ./t/emcee/ 2>/dev/null | tail -1)
    [ $rc = 0 ] && [ "$n" = 1200 ]; verdict $? "2 exact_nsteps: False: asked 1000 steps with nsave 300, chain has ${n:-?} (PyORBIT 12.0.1: 1200) (exit $rc)"

    cd $W/s3; config nogp2p t.yaml 200 1000 300 200
    sed -i "s/^  safe_reload: .*/  safe_reload: True/" t.yaml      # safe_reload: one save per invocation
    k=0; n=0
    while [ $k -lt 8 ]; do
        k=$((k + 1))
        NEW $TREE/bin/pyorbit_run emcee t.yaml > run_$k.log 2>&1
        grep -aq "emcee completed" run_$k.log && break
    done
    n=$(steps_done ./t/emcee/ 2>/dev/null | tail -1)
    [ "$n" = 1000 ] && [ $k = 6 ]; verdict $? "3 one save per invocation (safe_reload): chain has ${n:-?} steps after $k invocations (expected 1000 after 6: PyDE, 300, 300, 300, 100, end)"
fi

if [ $WHAT = results ] || [ $WHAT = all ]; then
    rm -rf $W/r; mkdir -p $W/r/run; cd $W/r/run
    config gp2p t.yaml 300 600 600 200
    t0=$(date +%s)
    NEW $TREE/bin/pyorbit_run emcee t.yaml > run.log 2>&1; rc=$?
    echo "   short GP emcee run: exit $rc, $(( $(date +%s) - t0 )) s"
    cd $W/r; cp -a run ref; cp -a run new
    (cd ref; t0=$(date +%s); REF $E12/pyorbit_results emcee t.yaml -all > results.log 2>&1; echo "   reference pyorbit_results -all: exit $?, $(( $(date +%s) - t0 )) s")
    (cd new; t0=$(date +%s); NEW $TREE/bin/pyorbit_results emcee t.yaml -all > results.log 2>&1; echo "   this tree pyorbit_results -all: exit $?, $(( $(date +%s) - t0 )) s")
    NEW $TREE/tests_fast/results_compare.py ref new; verdict $? "4 results stage: reference against this tree on the same chain"
fi

if [ $WHAT = vector ] || [ $WHAT = all ]; then
    # ---- 5: GP emcee with the compiled likelihood on threads; chain checked by the unmodified PyORBIT 12
    rm -rf $W/v $W/vp; mkdir -p $W/v $W/vp
    cd $W/vp; config gp2p t.yaml 300 600 300 200
    t0=$(date +%s); PYORBIT_FAST=0 NEW $TREE/bin/pyorbit_run emcee t.yaml > run.log 2>&1; rcp=$?; tp=$(( $(date +%s) - t0 ))
    cd $W/v; config gp2p t.yaml 300 600 300 200
    t0=$(date +%s); NEW $TREE/bin/pyorbit_run emcee t.yaml > run.log 2>&1; rc=$?; tv=$(( $(date +%s) - t0 ))
    ok=0
    grep -aq "PyORBIT-fast vectorized evaluation: True" run.log || ok=1
    grep -aq "PyORBIT-fast vectorized evaluation: False" ../vp/run.log || ok=1
    [ $rc = 0 ] && [ $rcp = 0 ] || ok=1
    REF $TREE/tests_fast/emcee_chain_check.py t.yaml > check.log 2>&1 || ok=1
    sed 's/^/   /' check.log | tail -4
    (cd ../vp; REF $TREE/tests_fast/emcee_chain_check.py t.yaml > check.log 2>&1) || ok=1
    verdict $ok "5 GP emcee, PyDE 300 generations + 600 steps on 4 cores: PYORBIT_FAST=0 (pool of processes) $tp s, compiled on threads $tv s (exit $rcp / $rc); both chains reproduced by the unmodified PyORBIT 12"

    # ---- 6: a run saved by this tree is continued by the unmodified PyORBIT 12
    rm -rf $W/c; mkdir -p $W/c; cd $W/c
    config nogp2p t.yaml 200 600 300 200
    sed -i "s/^  safe_reload: .*/  safe_reload: True/" t.yaml
    NEW $TREE/bin/pyorbit_run emcee t.yaml > run_1.log 2>&1      # PyDE
    NEW $TREE/bin/pyorbit_run emcee t.yaml > run_2.log 2>&1      # 300 steps, saved by this tree (vectorized)
    REF $E12/pyorbit_run emcee t.yaml > run_3.log 2>&1           # 300 more steps by the unmodified code
    REF $E12/pyorbit_run emcee t.yaml > run_4.log 2>&1
    n=$(steps_done ./t/emcee/ 2>/dev/null | tail -1)
    ok=0
    grep -aq "PyORBIT-fast vectorized evaluation: True" run_2.log || ok=1
    grep -aq "emcee completed" run_4.log || ok=1
    [ "$n" = 600 ] || ok=1
    grep -aq "Traceback" run_3.log run_4.log && ok=1
    verdict $ok "6 run saved by this tree (vectorized) and continued by the unmodified PyORBIT 12: chain has ${n:-?} steps (expected 600)"
fi
echo "EMCEE TESTS: $fails failed"
