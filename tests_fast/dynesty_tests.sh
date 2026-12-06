#!/bin/bash
# Tests of the dynesty driver of this tree (run on a compute node with 4 cores, about 15 minutes):
#     tests_fast/dynesty_tests.sh [spleaf|tinygp|all]
#   1  a double run (pfrac -1) from start to end: both result files, no checkpoint left
#   2  stopped in the first run, started again: restored, keeps writing checkpoints, keeps its call limit
#   3  stopped in the second run, started again: first run not repeated, second continued
#   4  results.p next to a checkpoint (what PyORBIT 12.0.1 writes when it restores a run): continued, not skipped
#   5  tinygp model: the double run completes in one invocation, one thread per worker
# Each test prints one line starting with PASS or FAIL; the last line is "DYNESTY TESTS: n failed".
. "$(dirname "$(readlink -f "$0")")/env.sh"
WHAT=${1:-all}
W=$DEV/dynesty_tests; mkdir -p $W $DEV/.mpl
fails=0
verdict () { if [ "$1" = 0 ]; then echo "PASS $2"; else echo "FAIL $2"; fails=$((fails + 1)); fi; }
alive () { ps -o stat= -p $1 2>/dev/null | grep -qv Z; }
config () {   # $1 output yaml, $2 model line, $3 maxcall, $4 checkpoint_every
    sed -e "s/^  cpu_threads: .*/  cpu_threads: 4/" -e "s/^    nlive_mult: .*/    nlive_mult: 3/" -e "/^    maxcall:/d" \
        -e "s/^    dlogz: .*/    dlogz: 0.5\n    maxcall: $3/" -e "s/^    checkpoint_every: .*/    checkpoint_every: $4/" \
        -e "s/^    model: spleaf_multidimensional_esp/    model: $2/" $DEV/cfg/gp2p.yaml > $1
    [ "$2" = spleaf_multidimensional_esp ] || sed -i "/^    n_harmonics:/d" $1
}
ncall () { tr '\r' '\n' < $1 | grep -a "^ncall:" | awk '{printf "%d ", $2}'; }
start () { setsid timeout -k 20 ${2:-900} env PYTHONPATH=$TREE $E12/python $TREE/bin/pyorbit_run dynesty t.yaml > $1 2>&1 & pid=$!; }
stop_when () {   # kill the run $2 seconds after file $1 has appeared
    while alive $pid && [ ! -f $1 ]; do sleep 1; done
    sleep $2
    kill -KILL -- -$pid 2>/dev/null; wait $pid 2>/dev/null
}

if [ $WHAT = spleaf ] || [ $WHAT = all ]; then
    # ---- 1: complete double run
    rm -rf $W/t1; mkdir -p $W/t1; cd $W/t1
    config t.yaml spleaf_multidimensional_esp 40000 5
    t0=$(date +%s); start run.log; wait $pid; rc=$?
    ok=0
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && [ -f t/dynesty/results_maxevidence.p ] || ok=1
    ls t/dynesty/*.save > /dev/null 2>&1 && ok=1
    [ "$(ncall run.log | wc -w)" = 2 ] || ok=1
    grep -aq "Checkpoints: every 5 seconds" run.log || ok=1
    verdict $ok "1 double run complete in $(( $(date +%s) - t0 )) s (exit $rc; calls: $(ncall run.log); files: $(ls t/dynesty | tr '\n' ' '))"

    grep -aq "PyORBIT-fast compiled likelihood available: True" run.log; verdict $? "1b the compiled likelihood is used by the workers (S+LEAF model)"
    rm -rf $W/t1p; mkdir -p $W/t1p; cd $W/t1p
    config t.yaml spleaf_multidimensional_esp 40000 5
    t0=$(date +%s); PYORBIT_FAST=0; export PYORBIT_FAST; start run.log; wait $pid; rc=$?; unset PYORBIT_FAST
    grep -aq "PyORBIT-fast compiled likelihood available: False" run.log; verdict $? "1c the same double run with PYORBIT_FAST=0 (Python likelihood): $(( $(date +%s) - t0 )) s (exit $rc; calls: $(ncall run.log))"

    # ---- 2: stopped in the first run
    rm -rf $W/t2; mkdir -p $W/t2; cd $W/t2
    config t.yaml spleaf_multidimensional_esp 240000 5
    start run_a.log; stop_when t/dynesty/dynesty_maxevidence.save 6
    c1=$(stat -c %Y t/dynesty/dynesty_maxevidence.save 2>/dev/null)
    start run_b.log
    seen=""
    while alive $pid; do
        sleep 4
        m=$(stat -c %Y t/dynesty/dynesty_maxevidence.save 2>/dev/null)
        [ -n "$m" ] && [ "$m" != "$c1" ] && seen="$seen $m"
    done
    wait $pid; rc=$?
    nsaves=$(echo $seen | tr ' ' '\n' | sort -u | grep -c .)
    ok=0
    grep -aq "Restoring Dynamic Nested Sampling for MaxEvidence" run_b.log || ok=1
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && [ -f t/dynesty/results_maxevidence.p ] || ok=1
    [ $nsaves -ge 2 ] || ok=1
    n1=$(ncall run_b.log | awk '{print $1}')
    [ -n "$n1" ] && [ $n1 -le 255000 ] || ok=1          # the call limit of the YAML still holds after the restore
    tr "\r" "\n" < run_b.log | grep -a "dlogz:" | grep -aq "> *0\.010" && ok=1     # and its stopping criterion (0.5, not the default)
    verdict $ok "2 first run stopped and restored (exit $rc; checkpoints written after the restore: $nsaves; calls: $(ncall run_b.log); limit 240000; calls at the stop: $(tr '\r' '\n' < run_a.log | grep -ao 'ncall: [0-9]*' | tail -1 | tr -dc 0-9))"

    # ---- 3: stopped in the second run
    rm -rf $W/t3; mkdir -p $W/t3; cd $W/t3
    config t.yaml spleaf_multidimensional_esp 120000 5
    start run_a.log; stop_when t/dynesty/dynesty.save 12
    first_a=$(ncall run_a.log | awk '{print $1}')
    start run_b.log; wait $pid; rc=$?
    ok=0
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && ! ls t/dynesty/*.save > /dev/null 2>&1 || ok=1
    grep -aq "Restoring Dynamic Nested Sampling for MaxEvidence" run_b.log || ok=1
    [ "$(grep -ac "Restoring Dynamic Nested Sampling" run_b.log)" = 2 ] || ok=1
    first_b=$(ncall run_b.log | awk '{print $1}')
    [ -n "$first_a" ] && [ "$first_a" = "$first_b" ] || ok=1           # the finished first run is not sampled again
    verdict $ok "3 second run stopped and restored (exit $rc; first run calls before / after: $first_a / $first_b; calls: $(ncall run_b.log))"

    # ---- 4: results.p next to a checkpoint
    rm -rf $W/t4; mkdir -p $W/t4; cd $W/t4
    config t.yaml spleaf_multidimensional_esp 120000 5
    start run_a.log; stop_when t/dynesty/dynesty.save 12
    cp t/dynesty/results_maxevidence.p t/dynesty/results.p        # stands for the unfinished results.p
    start run_b.log; wait $pid; rc=$?
    ok=0
    grep -aq "results.p found together with a checkpoint" run_b.log || ok=1
    [ $rc = 0 ] && [ "$(ncall run_b.log | wc -w)" = 2 ] && ! ls t/dynesty/*.save > /dev/null 2>&1 || ok=1
    cmp -s t/dynesty/results.p t/dynesty/results_maxevidence.p && ok=1
    start run_c.log; wait $pid                                     # a finished fit is left alone
    grep -aq "Dynesty results already saved" run_c.log || ok=1
    verdict $ok "4 results.p next to a checkpoint is continued; a finished fit is skipped (exit $rc; calls: $(ncall run_b.log))"
fi

if [ $WHAT = tinygp ] || [ $WHAT = all ]; then
    # ---- 5: tinygp double run in one invocation
    rm -rf $W/t5; mkdir -p $W/t5; cd $W/t5
    config t.yaml tinygp_multidimensional_quasiperiodic 40000 30
    t0=$(date +%s); start run.log 1200
    threads=""
    while alive $pid; do
        sleep 5
        if [ -z "$threads" ] && [ $(( $(date +%s) - t0 )) -ge 25 ]; then
            main=$(pgrep -u $(id -u) -f "pyorbit_run dynesty t.yaml" | head -1)
            threads=$(ps -u $(id -u) -o pid,ppid,nlwp,pcpu,comm | awk '$5 ~ /python/ {printf "%s/%s%% ", $3, $4}')
        fi
    done
    wait $pid; rc=$?
    ok=0
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && [ -f t/dynesty/results_maxevidence.p ] && [ "$(ncall run.log | wc -w)" = 2 ] || ok=1
    a=$(stat -c %Y t/dynesty/results_maxevidence.p 2>/dev/null); b=$(stat -c %Y t/dynesty/results.p 2>/dev/null)
    n2=$(ncall run.log | awk '{print $2}')
    us=""; [ -n "$n2" ] && [ -n "$a" ] && [ -n "$b" ] && us="second run $(( 1000000 * (b - a) / n2 )) us per call on 4 workers; "
    verdict $ok "5 tinygp double run in one invocation (exit $rc, $(( $(date +%s) - t0 )) s; ${us}calls: $(ncall run.log); threads/cpu per python process after 25 s: $threads)"
fi
echo "DYNESTY TESTS: $fails failed"
