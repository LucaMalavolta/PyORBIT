#!/bin/bash
# Tests of the dynesty driver of this tree (run on a compute node with 4 cores, about 15 minutes):
#     tests_fast/dynesty_tests.sh [spleaf|tinygp|workers|options|all]
#   1  a double run (pfrac -1) from start to end: both result files, no checkpoint left
#   2  stopped in the first run, started again: restored, keeps writing checkpoints, keeps its call limit
#   3  stopped in the second run, started again: first run not repeated, second continued
#   4  results.p next to a checkpoint (what PyORBIT 12.0.1 writes when it restores a run): continued, not skipped
#   5  tinygp model: the double run completes in one invocation, one thread per worker
#   6  queue_mult 4 and pin_workers on four cores: messages, workers on one core each, wall time and CPU efficiency
#   7  a run started with the default queue is continued with queue_mult 4; pin_workers on a node without cores of its own
#   8  slices / walks given in solver/nested_sampling reach dynesty (PyORBIT 12 passes nlive, bound and sample only)
# Not part of "all" (about 20 minutes):  tests_fast/dynesty_tests.sh simgpu
# the gpu: true code of the driver on a CPU node, JAX on the CPU (tests_fast/simulated_gpu.py), tinygp model.  With
# gpu_workers: N PyORBIT 12 gives dynesty a pool of N worker processes that share the GPU; this tree keeps that pool
# and puts its checkpoints, its restarts and its single pool for both runs around it.
#   9   log-probability of the dynesty container with gpu: true: this tree against the unmodified PyORBIT, same points
#   10  unmodified PyORBIT, gpu_workers 3: a double run from start to end (the simulation runs the reference code)
#   11  this tree, same file: double run complete, one pool of 3 workers for both runs, no compiled likelihood
#   12  this tree: stopped in the first run, started again
#   13  this tree: stopped in the second run, started again with queue_mult and pin_workers (ignored, with a message)
#   14  this tree: gpu: true in one process (no gpu_workers); pyorbit_results on the fit of test 11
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

if [ $WHAT = workers ] || [ $WHAT = all ]; then
    # four CPUs of this process on four different physical cores stand in for the cores of a batch job
    cores=$(for c in $(taskset -cp $$ | sed 's/.*: //' | tr ',' '\n' | awk -F- '{if (NF == 2) for (i = $1; i <= $2; i++) print i; else print $1}'); do
                t=/sys/devices/system/cpu/cpu$c/topology
                echo "$(cat $t/physical_package_id 2>/dev/null):$(cat $t/core_id 2>/dev/null) $c"
            done | sort -u -k1,1 | awk '{print $2}' | sort -n | tail -4 | paste -sd,)
    wconfig () {   # $1 maxcall, then the lines to add to solver/nested_sampling; one run, 406 live points
        config t.yaml spleaf_multidimensional_esp $1 5
        sed -i -e "s/^    nlive_mult: .*/    nlive_mult: 14/" -e "s/^    pfrac: .*/    pfrac: 0.0/" t.yaml
        shift
        for line in "$@"; do sed -i "/^    maxcall:/a\\    $line" t.yaml; done
    }
    timed_start () {   # the fit confined to the four cores, in the background; wall, user and system time in time.txt
        ( TIMEFORMAT='%R %U %S'
          { time taskset -c $cores env PYTHONPATH=$TREE $E12/python $TREE/bin/pyorbit_run dynesty t.yaml > run.log 2>&1; echo $? > rc.txt; } 2> time.txt ) & tpid=$!
    }
    eff () { awk '{printf "%.0f s, CPU time / (4 cores x wall time) %.0f %%", $1, 100 * ($2 + $3) / (4 * $1)}' time.txt 2>/dev/null; }
    affinity () { for p in $(pgrep -u $(id -u) -f "pyorbit_run dynesty t.yaml"); do awk '/Cpus_allowed_list/ {print $2}' /proc/$p/status 2>/dev/null; done | sort | uniq -c | awk '{printf "%sx[%s] ", $1, $2}'; }

    # ---- 6: the same fit with the queue of PyORBIT 12, with queue_mult 4, and with queue_mult 4 and pin_workers
    summary=""; ok=0
    for v in q1 q4 q4pin; do
        rm -rf $W/t6$v; mkdir -p $W/t6$v; cd $W/t6$v
        case $v in
            q1) wconfig 400000 ;;
            q4) wconfig 400000 "queue_mult: 4" ;;
            q4pin) wconfig 400000 "queue_mult: 4" "pin_workers: true" ;;
        esac
        timed_start; aff=""
        t0=$(date +%s)
        while alive $tpid; do
            sleep 5
            [ -z "$aff" ] && [ $(( $(date +%s) - t0 )) -ge 40 ] && aff=$(affinity)
        done
        wait $tpid
        [ "$(cat rc.txt 2>/dev/null)" = 0 ] && [ -f t/dynesty/results.p ] || ok=1
        case $v in
            q1) grep -aq "dynesty queue:" run.log && ok=1 ;;
            q4) grep -aq "dynesty queue: 16 proposals per round for 4 workers" run.log || ok=1 ;;
            q4pin) grep -aq "pin_workers: the 4 workers are bound to the cores $cores" run.log || ok=1
                   [ "$(echo $aff | tr ' ' '\n' | grep -c '^1x\[[0-9]*\]$')" = 4 ] || ok=1 ;;
        esac
        summary="$summary $v: $(eff), calls $(ncall run.log), ln Z $(tr '\r' '\n' < run.log | grep -a '^logz:' | tail -1 | cut -d' ' -f2-), affinities $aff;"
    done
    verdict $ok "6 queue_mult and pin_workers on the cores $cores:$summary"

    # ---- 7: a run started with the queue of PyORBIT 12 is continued with queue_mult 4; pin_workers without cores of its own
    rm -rf $W/t7; mkdir -p $W/t7; cd $W/t7
    wconfig 400000
    start run_a.log; stop_when t/dynesty/dynesty.save 8
    wconfig 400000 "queue_mult: 4" "pin_workers: true"
    start run_b.log; wait $pid; rc=$?
    ok=0
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] || ok=1
    grep -aq "The checkpoint had a dynesty queue of 4 proposals; set to 16 for 4 workers" run_b.log || ok=1
    grep -aq "not confined to cores of its own" run_b.log || ok=1
    grep -aq "Restoring the sampler with the original queue_size" run_b.log && ok=1
    verdict $ok "7 run continued with another queue, pin_workers without cores of its own (exit $rc; calls: $(ncall run_b.log); $(grep -a 'The checkpoint had' run_b.log | head -1))"
fi
if [ $WHAT = options ] || [ $WHAT = all ]; then
    # ---- 8: sampler options of dynesty that PyORBIT 12 does not pass on.  What is checked is their effect: the
    #         likelihood calls per iteration of the first run fall when fewer slices / walk steps are asked for.
    per_iter () { tr '\r' '\n' < $1 | awk '/^niter:/ && !n {n = $2} /^ncall:/ && !c {c = $2} END {if (n > 0) printf "%.1f", c / n; else printf "0"}'; }
    rm -rf $W/t8a $W/t8b $W/t8c; mkdir -p $W/t8a $W/t8b $W/t8c
    cd $W/t8a; config t.yaml spleaf_multidimensional_esp 40000 5
    start run.log; wait $pid; rca=$?
    cd $W/t8b; config t.yaml spleaf_multidimensional_esp 40000 5
    sed -i "s/^    maxcall: .*/&\n    slices: 4/" t.yaml
    start run.log; wait $pid; rcb=$?
    cd $W/t8c; config t.yaml spleaf_multidimensional_esp 40000 5
    sed -i -e "s/^    sample: .*/    sample: 'rwalk'/" -e "s/^    maxcall: .*/&\n    walks: 5/" t.yaml
    start run.log; wait $pid; rcc=$?
    a=$(per_iter $W/t8a/run.log); b=$(per_iter $W/t8b/run.log); c=$(per_iter $W/t8c/run.log)
    ok=0
    [ $rca = 0 ] && [ $rcb = 0 ] && [ $rcc = 0 ] || ok=1
    for d in t8a t8b t8c; do [ -f $W/$d/t/dynesty/results.p ] && [ -f $W/$d/t/dynesty/results_maxevidence.p ] || ok=1; done
    grep -aq "dynesty sampler options passed on" $W/t8a/run.log && ok=1
    grep -aq "dynesty sampler options passed on.*slices = 4" $W/t8b/run.log || ok=1
    grep -aq "dynesty sampler options passed on.*walks = 5" $W/t8c/run.log || ok=1
    grep -aq "sample =  rwalk" $W/t8c/run.log || ok=1
    awk -v a="$a" -v b="$b" -v c="$c" 'BEGIN {exit !(a > 0 && b > 0 && c > 0 && b < 0.5 * a && c < 0.5 * a)}' || ok=1
    verdict $ok "8 sampler options reach dynesty (exit $rca / $rcb / $rcc): calls per iteration $a with the dynesty default (rslice, 3 + ndim slices), $b with slices: 4, $c with rwalk and walks: 5; no message without options"
fi

if [ $WHAT = simgpu ]; then
    G=$W/simgpu; rm -rf $G; mkdir -p $G
    SIM=$TREE/tests_fast/simulated_gpu.py
    # one JAX thread per process, as on a GPU node the work is on the card: 3 workers and the main process on 4 cores
    export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
    gconfig () {   # $1 output yaml, $2 maxcall, $3 gpu_workers (0: key not given)
        config $1 tinygp_multidimensional_quasiperiodic $2 5
        sed -i "s/^parameters:/parameters:\n  gpu: true/" $1
        [ "$3" = 0 ] || sed -i "s/^  gpu: true/&\n  gpu_workers: $3/" $1
    }
    gstart () {    # $1 REF or NEW, $2 log, $3 time limit
        if [ $1 = REF ]; then
            setsid timeout -k 20 ${3:-1500} env -u PYTHONPATH $REFPATH $E12/python $SIM $E12/pyorbit_run dynesty t.yaml > $2 2>&1 & pid=$!
        else
            setsid timeout -k 20 ${3:-1500} env PYTHONPATH=$TREE $E12/python $SIM $TREE/bin/pyorbit_run dynesty t.yaml > $2 2>&1 & pid=$!
        fi
    }
    workers () { grep -a -o 'SpawnPoolWorker-[0-9]*' $1 | sort -u | wc -l; }   # worker processes that built the model (their messages can share a line)
    files () { ls t/dynesty 2>/dev/null | tr '\n' ' '; }

    # ---- 9: values of the gpu: true code, this tree against the unmodified PyORBIT
    mkdir -p $G/t9; cd $G/t9
    gconfig t.yaml 40000 3
    REF $SIM $TREE/tests_fast/lnprob_dump.py t.yaml $G/t9/ref --sampler dynesty --n 200 > ref.log 2>&1; rca=$?
    NEW $SIM $TREE/tests_fast/lnprob_dump.py t.yaml $G/t9/new --sampler dynesty --thetas $G/t9/ref_thetas.npy > new.log 2>&1; rcb=$?
    NEW $TREE/tests_fast/lnprob_compare.py $G/t9/ref $G/t9/new > compare.log 2>&1; rcc=$?
    sed 's/^/   /' compare.log
    ok=0
    [ $rca = 0 ] && [ $rcb = 0 ] && [ $rcc = 0 ] || ok=1
    grep -aq "simulated_gpu. gpu_enabled() is True" ref.log && grep -aq "simulated_gpu. gpu_enabled() is True" new.log || ok=1
    grep -aq '"fast_plan": false' new.log || ok=1                 # no compiled CPU likelihood with gpu: true
    verdict $ok "9 gpu: true code path on the CPU, dynesty container: log-prior and log-likelihood of this tree against the unmodified PyORBIT at the same points (exit $rca / $rcb / $rcc; $(tail -1 compare.log); $(grep -a 'PyORBIT-fast' new.log | head -1))"

    # ---- 10: the unmodified PyORBIT with its pool of GPU workers
    mkdir -p $G/t10; cd $G/t10
    gconfig t.yaml 40000 3
    t0=$(date +%s); gstart REF run.log; wait $pid; rc=$?; tref=$(( $(date +%s) - t0 ))
    ok=0
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && [ -f t/dynesty/results_maxevidence.p ] && [ "$(ncall run.log | wc -w)" = 2 ] || ok=1
    grep -aq "Using 3-worker dynesty pool" run.log || ok=1
    verdict $ok "10 unmodified PyORBIT, gpu: true and gpu_workers: 3 on the CPU: double run complete in $tref s (exit $rc; calls: $(ncall run.log); worker processes that built the model: $(workers run.log); files: $(files))"

    # ---- 11: this tree, same file
    mkdir -p $G/t11; cd $G/t11
    gconfig t.yaml 40000 3
    t0=$(date +%s); gstart NEW run.log; wait $pid; rc=$?; tnew=$(( $(date +%s) - t0 ))
    ok=0
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && [ -f t/dynesty/results_maxevidence.p ] && [ "$(ncall run.log | wc -w)" = 2 ] || ok=1
    ls t/dynesty/*.save > /dev/null 2>&1 && ok=1
    grep -aq "Using 3-worker dynesty pool" run.log || ok=1
    grep -aq "PyORBIT-fast compiled likelihood available: False" run.log || ok=1
    grep -aq "Checkpoints: every 5 seconds" run.log || ok=1
    [ "$(workers run.log)" = 3 ] || ok=1                          # one pool for both runs
    verdict $ok "11 this tree, gpu: true and gpu_workers: 3 on the CPU: double run complete in $tnew s (exit $rc; calls: $(ncall run.log); worker processes that built the model: $(workers run.log); files: $(files))"

    # ---- 12: stopped in the first run
    mkdir -p $G/t12; cd $G/t12
    gconfig t.yaml 120000 3
    gstart NEW run_a.log; stop_when t/dynesty/dynesty_maxevidence.save 6
    c1=$(stat -c %Y t/dynesty/dynesty_maxevidence.save 2>/dev/null)
    at_stop=$(tr '\r' '\n' < run_a.log | grep -ao 'ncall: [0-9]*' | tail -1 | tr -dc 0-9)
    gstart NEW run_b.log
    seen=""
    while alive $pid; do
        sleep 4
        m=$(stat -c %Y t/dynesty/dynesty_maxevidence.save 2>/dev/null)
        [ -n "$m" ] && [ "$m" != "$c1" ] && seen="$seen $m"
    done
    wait $pid; rc=$?
    nsaves=$(echo $seen | tr ' ' '\n' | sort -u | grep -c .)
    ok=0
    [ -n "$c1" ] || ok=1
    grep -aq "Restoring Dynamic Nested Sampling for MaxEvidence" run_b.log || ok=1
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && [ -f t/dynesty/results_maxevidence.p ] || ok=1
    ls t/dynesty/*.save > /dev/null 2>&1 && ok=1
    [ $nsaves -ge 2 ] || ok=1
    n1=$(ncall run_b.log | awk '{print $1}')
    [ -n "$n1" ] && [ $n1 -le 128000 ] || ok=1                    # the call limit of the YAML still holds after the restore
    grep -aq "Restoring the sampler with the original queue_size\|The checkpoint had a dynesty queue" run_b.log && ok=1
    verdict $ok "12 gpu_workers: 3, first run stopped and restored (exit $rc; checkpoints written after the restore: $nsaves; calls: $(ncall run_b.log); limit 120000; calls at the stop: $at_stop; worker processes after the restart: $(workers run_b.log))"

    # ---- 13: stopped in the second run; started again with the options of the CPU pool in the file
    mkdir -p $G/t13; cd $G/t13
    gconfig t.yaml 60000 3
    gstart NEW run_a.log; stop_when t/dynesty/dynesty.save 6
    first_a=$(ncall run_a.log | awk '{print $1}')
    [ -f t/dynesty/dynesty.save ]; have=$?
    sed -i "s/^    maxcall: .*/&\n    queue_mult: 4\n    pin_workers: true/" t.yaml
    gstart NEW run_b.log; wait $pid; rc=$?
    ok=0
    [ $have = 0 ] || ok=1
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && ! ls t/dynesty/*.save > /dev/null 2>&1 || ok=1
    [ "$(grep -ac "Restoring Dynamic Nested Sampling" run_b.log)" = 2 ] || ok=1
    first_b=$(ncall run_b.log | awk '{print $1}')
    [ -n "$first_a" ] && [ "$first_a" = "$first_b" ] || ok=1      # the finished first run is not sampled again
    grep -aq "queue_mult and pin_workers apply to the CPU pool only; ignored with the GPU worker pool" run_b.log || ok=1
    grep -aq "Restoring the sampler with the original queue_size\|The checkpoint had a dynesty queue\|pin_workers: the" run_b.log && ok=1
    verdict $ok "13 gpu_workers: 3, second run stopped and restored, queue_mult and pin_workers ignored with a message (exit $rc; first run calls before / after: $first_a / $first_b; calls: $(ncall run_b.log))"

    # ---- 14: gpu: true in one process; the results of a fit made with the pool of GPU workers
    mkdir -p $G/t14; cd $G/t14
    gconfig t.yaml 12000 0
    t0=$(date +%s); gstart NEW run.log; wait $pid; rc=$?; tone=$(( $(date +%s) - t0 ))
    ok=0
    [ $rc = 0 ] && [ -f t/dynesty/results.p ] && [ -f t/dynesty/results_maxevidence.p ] || ok=1
    grep -aq "GPU enabled: single-process (use_threading_pool is ignored)" run.log || ok=1
    grep -aq "Running Dynamic Nested Sampling without parallelization" run.log || ok=1
    grep -aq "PyORBIT-fast compiled likelihood available: False" run.log || ok=1
    cd $G/t11
    t0=$(date +%s); timeout -k 20 900 env PYTHONPATH=$TREE $E12/python $TREE/bin/pyorbit_results dynesty t.yaml > results.log 2>&1; rcr=$?; tres=$(( $(date +%s) - t0 ))
    [ $rcr = 0 ] || ok=1
    grep -aq "Traceback" results.log && ok=1
    verdict $ok "14 gpu: true in one process: double run complete in $tone s (exit $rc; calls: $(ncall $G/t14/run.log)); pyorbit_results on the fit of test 11: exit $rcr, $tres s, $(ls $G/t11/t/dynesty 2>/dev/null | wc -l) files in the output folder"
fi
echo "DYNESTY TESTS: $fails failed"
