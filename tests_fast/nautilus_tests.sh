#!/bin/bash
# Tests of the Nautilus driver of this tree (run on a compute node with 4 cores):
#     tests_fast/nautilus_tests.sh [identity|stop|checks|gp|speedups|gpfast|all|1 ... 10]   ("all" = identity, stop, checks)
#   1  the same seed gives the same run, bit for bit, with the driver of the unmodified PyORBIT 12 (ref), this driver
#      with the Python likelihood (py), with the compiled likelihood point by point (point), in batches (fast), and in
#      batches with every f_live compared with the value of nautilus (check); wall times
#   2  killed (SIGKILL) while it samples, started again: continues from the checkpoint and finishes
#   3  SIGUSR2 to all processes of the run (what LSF sends at the run limit): saves, exits with 140; started again with
#      an empty results.p next to the checkpoint and stopped a second time, later; started again: finishes, same result
#      as the uninterrupted run
#   4  a run stopped here is continued by the unmodified PyORBIT 12, and a run of the unmodified PyORBIT 12 killed
#      while it samples is continued here
#   5  a checkpoint without its model container, and a truncated checkpoint, are reported and nothing is overwritten
#   6  (gp) the two-planet S+LEAF model: wall time and log Z of the unmodified PyORBIT 12 and of this driver with
#      Oamp in the Linear space, and of this driver with the configuration as it is (PyORBIT 12 refuses it)
#   7  a Gaussian prior on a parameter sampled in a non-Linear space is transformed as by the other nested samplers
#   8  (speedups) nautilus_options fast_bounds: the same run as without it, bit for bit; also with every replaced
#      function compared with the one of nautilus while it runs, and killed and started again; and with
#      speculate: true / auto (also with every early training thrown away, and auto killed and started again)
#   9  (speedups) nautilus_options fast_trainer: the compiled trainer against scikit-learn's training, then whole runs
#      with float64, float32 and with both speed-ups (not the default run by design: they must finish)
#  10  (gpfast) the S+LEAF model: default, fast_bounds (same run) and fast_bounds + fast_trainer; wall times
# Every run has a seed and stops after a fixed number of likelihood calls (n_like_max): the two-planet model needs
# far more calls than a test can afford to reach the default targets of nautilus.
# Each test prints one line starting with PASS or FAIL; the last line is "NAUTILUS TESTS: n failed".
. "$(dirname "$(readlink -f "$0")")/env.sh"
WHAT=${1:-all}
W=$DEV/nautilus_tests; mkdir -p $W $DEV/.mpl
SEED=20261206
NCALL=${NAUTILUS_TEST_NCALL:-60000}         # the test runs stop after this number of likelihood calls (n_like_max)
NLIVE=${NAUTILUS_TEST_NLIVE:-20}           # nlive_mult of the test runs
fails=0
verdict () { if [ "$1" = 0 ]; then echo "PASS $2"; else echo "FAIL $2"; fails=$((fails + 1)); fi; }
alive () { ps -o stat= -p $1 2>/dev/null | grep -qv Z; }
want () { local w; for w in "$@"; do [ "$WHAT" = "$w" ] && return 0; done; return 1; }
config () {   # $1 model (a file of $DEV/cfg), then lines to add to solver/nested_sampling; writes t.yaml
    local model=$1; shift
    sed -e "s/^  cpu_threads: .*/  cpu_threads: 4/" -e "s/^    checkpoint_every: .*/    checkpoint_every: 5/" \
        -e "s/^    nlive_mult: .*/    nlive_mult: $NLIVE/" $DEV/cfg/$model.yaml > t.yaml
    sed -i "/^    checkpoint_every:/a\\    seed: $SEED\n    nautilus_options: {n_like_max: $NCALL$NOPT}" t.yaml
    for line in "$@"; do sed -i "/^    checkpoint_every:/a\\    $line" t.yaml; done
}
newdir () { rm -rf $1; mkdir -p $1; cd $1; }
# one run in the foreground: wall time in time.txt, exit status in rc.txt
run_new () {  # $1 log, then environment settings (NAME=value)
    local log=$1; shift
    ( TIMEFORMAT='%R'; { time env PYTHONPATH=$TREE "$@" $E12/python $TREE/bin/pyorbit_run nautilus t.yaml > $log 2>&1; echo $? > rc.txt; } 2> time.txt )
}
run_ref () {
    ( TIMEFORMAT='%R'; { time env -u PYTHONPATH $REFPATH $E12/python $TREE/tests_fast/nautilus_ref_run.py $SEED $NCALL t.yaml > $1 2>&1; echo $? > rc.txt; } 2> time.txt )
}
# one run in the background, in a session of its own: $pid is the main Python process and the id of its process group
start_new () { setsid env PYTHONPATH=$TREE $E12/python $TREE/bin/pyorbit_run nautilus t.yaml > $1 2>&1 & pid=$!; }
start_ref () { setsid env -u PYTHONPATH $REFPATH $E12/python $TREE/tests_fast/nautilus_ref_run.py $SEED $NCALL t.yaml > $1 2>&1 & pid=$!; }
signal_when () {   # send signal $1 to the whole process group $3 seconds after file $2 has appeared
    while alive $pid && [ ! -f $2 ]; do sleep 1; done
    sleep $3
    kill -$1 -- -$pid 2>/dev/null
}
compare () { $E12/python $TREE/tests_fast/nautilus_compare.py $1/t/nautilus $2/t/nautilus 2>&1 | tail -1; }
wall () { printf "%.0f s" "$(cat $1/time.txt 2>/dev/null)"; }
left () { pgrep -g $pid 2>/dev/null | wc -l; }    # processes of the group that are still there
uninterrupted () {   # the batch run of test 1, made here if that test was not run
    if [ ! -f $W/n1/fast/t/nautilus/results.p ]; then newdir $W/n1/fast; config nogp2p; run_new run.log; fi
}

if want all identity 1; then
    # ---- 1: one seed, five ways of running it
    ok=0; summary=""
    for v in ref py point fast check; do
        newdir $W/n1/$v; config nogp2p
        case $v in
            ref) run_ref run.log ;;
            py) run_new run.log PYORBIT_FAST=0 ;;
            point) run_new run.log PYORBIT_FAST_VECTORIZE=0 ;;
            fast) run_new run.log ;;
            check) run_new run.log PYORBIT_FAST_NAUTILUS_CHECK=1 ;;
        esac
        [ "$(cat rc.txt 2>/dev/null)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
        summary="$summary $v $(wall .)"
        if [ $v != ref ]; then
            c=$(compare $W/n1/ref $W/n1/$v); echo "    ref / $v: $c"
            [ "${c%%;*}" = IDENTICAL ] || ok=1
        fi
    done
    # the reference run must load the unmodified PyORBIT 12 (the clone in PYORBIT12_REF_TREE if set), not this tree
    ref_from=$(grep -a "nautilus_ref_run: PyORBIT from" $W/n1/ref/run.log | head -1)
    case "$ref_from" in
        "") ok=1 ;;
        *"PyORBIT from $TREE/"*) ok=1 ;;
        *) [ -z "$V12" ] || case "$ref_from" in *"PyORBIT from $V12/"*) ;; *) ok=1 ;; esac ;;
    esac
    grep -aq "as in PyORBIT 12" $W/n1/py/run.log || ok=1
    grep -aq "compiled likelihood available: True" $W/n1/point/run.log && grep -aq "point by point through the pool" $W/n1/point/run.log || ok=1
    grep -aq "Likelihood: batches on 4 thread" $W/n1/fast/run.log || ok=1
    compared=$(grep -a "evaluations by nautilus near the target" $W/n1/check/run.log | tail -1 | sed 's/.*, \([0-9]* compared\).*/\1/')
    echo "$compared" | grep -q "^[1-9][0-9]* compared" || ok=1
    verdict $ok "1 same seed, same run:$summary; f_live: $compared; $(grep -a '^nautilus run' $W/n1/fast/run.log | tail -1 | cut -c1-200)"
fi

if want all stop 2 3 4; then
    uninterrupted
fi
if want all stop 2; then
    # ---- 2: SIGKILL while it samples
    newdir $W/n2; config nogp2p
    start_new run_a.log; signal_when KILL t/nautilus/checkpoint.hdf5 12; wait $pid 2>/dev/null; sleep 2
    calls_a=$(tr '\r' '\n' < run_a.log | grep -a "^Computing\|^Sampling\|^Exploring" | tail -1 | awk -F'|' '{print $5+0}')
    run_new run_b.log
    ok=0
    [ "$(cat rc.txt)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
    grep -aq "Continuing the nautilus run saved in" run_b.log || ok=1
    c=$(compare $W/n1/fast $W/n2)
    verdict $ok "2 killed and started again (last status before the kill: $calls_a calls); uninterrupted / continued: $c"

fi
if want all stop 3; then
    # ---- 3: SIGUSR2 to the whole process group, then a restart with an empty results.p
    newdir $W/n3; config nogp2p
    start_new run_a.log; signal_when USR2 t/nautilus/checkpoint.hdf5 12; wait $pid; rc_a=$?
    sleep 1; remaining=$(left)
    ok=0
    [ $rc_a = 140 ] || ok=1
    grep -aq "nautilus stopped by signal 12 after" run_a.log || ok=1
    [ "$remaining" = 0 ] || ok=1
    [ -f t/nautilus/checkpoint.hdf5 ] && [ ! -f t/nautilus/checkpoint.tmp.hdf5 ] && [ ! -f t/nautilus/results.p ] || ok=1
    stopped=$(grep -a "nautilus stopped by signal" run_a.log | sed 's/; the checkpoint.*//')
    rm -rf $W/n4a $W/n5a $W/n5b; mkdir -p $W/n4a $W/n5a $W/n5b
    for d in n4a n5a n5b; do cp -r t t.yaml $W/$d/; done
    : > t/nautilus/results.p
    # started again and stopped a second time, later in the run; then started again to the end
    start_new run_b.log; sleep ${NAUTILUS_TEST_LATE_STOP:-70}; kill -USR2 -- -$pid 2>/dev/null; wait $pid; rc_b=$?; echo $rc_b > rc.txt
    stopped_b=$(grep -a "nautilus stopped by signal" run_b.log | sed 's/; the checkpoint.*//; s/nautilus stopped by signal 12 //')
    if [ $rc_b = 0 ]; then stopped_b="the run had finished before the second signal"; else [ $rc_b = 140 ] && [ -n "$stopped_b" ] || ok=1; fi
    [ -f t/nautilus/results.p ] || run_new run_c.log
    [ "$(cat rc.txt)" = 0 ] && [ -s t/nautilus/results.p ] && [ -f t/nautilus/results.p.partial ] || ok=1
    c=$(compare $W/n1/fast $W/n3)
    [ "${c%%;*}" = IDENTICAL ] || ok=1
    verdict $ok "3 SIGUSR2: exit $rc_a, $remaining processes left, '$stopped'; started again and stopped again: exit $rc_b, $stopped_b; started again: exit $(cat rc.txt); uninterrupted / continued: $c"

fi
if want all stop 4; then
    if [ ! -f $W/n4a/t/nautilus/checkpoint.hdf5 ]; then echo "FAIL 4 no stopped run to continue (run test 3 first)"; fails=$((fails + 1)); echo "NAUTILUS TESTS: $fails failed"; exit; fi
    # ---- 4: checkpoints go both ways between this driver and the unmodified PyORBIT 12
    cd $W/n4a
    run_ref run_b.log
    ok=0
    [ "$(cat rc.txt)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
    grep -aq "Resuming nautilus run" run_b.log || ok=1
    c=$(compare $W/n1/fast $W/n4a)
    [ "${c%%;*}" = IDENTICAL ] || ok=1
    newdir $W/n4b; config nogp2p
    start_ref run_a.log; signal_when KILL t/nautilus/checkpoint.hdf5 20; wait $pid 2>/dev/null; sleep 2
    pkill -KILL -g $pid 2>/dev/null
    run_new run_b.log
    if grep -aq "ERROR: the checkpoint .* cannot be read" run_b.log; then
        back="the unmodified driver was killed while it wrote its checkpoint, which this driver reports as unreadable (not counted)"
    else
        [ "$(cat rc.txt)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
        grep -aq "Continuing the nautilus run saved in" run_b.log || ok=1
        back="exit $(cat rc.txt); uninterrupted / continued: $(compare $W/n1/fast $W/n4b)"
    fi
    verdict $ok "4 stopped here, continued by the unmodified PyORBIT 12: exit $(cat $W/n4a/rc.txt), uninterrupted / continued: $c; killed there, continued here: $back"
fi

if want all checks 5; then
    # ---- 5: start-up checks on the stopped run of test 3
    ok=0
    if [ ! -f $W/n5a/t/nautilus/checkpoint.hdf5 ]; then
        verdict 1 "5 start-up checks: no stopped run to test with (run the stop tests first)"
    else
        cd $W/n5a; rm t/nautilus/model_container.p; sum_a=$(md5sum < t/nautilus/checkpoint.hdf5)
        run_new run.log; rc_a=$(cat rc.txt)
        [ "$rc_a" != 0 ] && grep -aq "exists but the model container it was made with" run.log || ok=1
        [ "$sum_a" = "$(md5sum < t/nautilus/checkpoint.hdf5)" ] && [ ! -f t/nautilus/model_container.p ] || ok=1
        cd $W/n5b; size=$(stat -c %s t/nautilus/checkpoint.hdf5); truncate -s $((size / 2)) t/nautilus/checkpoint.hdf5
        sum_b=$(md5sum < t/nautilus/checkpoint.hdf5)
        run_new run.log; rc_b=$(cat rc.txt)
        [ "$rc_b" != 0 ] && grep -aq "ERROR: the checkpoint .* cannot be read" run.log || ok=1
        [ "$sum_b" = "$(md5sum < t/nautilus/checkpoint.hdf5)" ] || ok=1
        verdict $ok "5 start-up checks: no model container: exit $rc_a; truncated checkpoint: exit $rc_b; files left as they were"
    fi
fi

if want all checks 7; then
    # ---- 7: Gaussian prior on a parameter sampled in a non-Linear space
    out=$(NEW $TREE/tests_fast/nautilus_prior_test.py 2>&1); rc=$?
    echo "$out" | grep -a "^    "
    verdict $rc "7 Gaussian prior in a non-Linear space: same values as the transformation of the other nested samplers ($(echo "$out" | grep -ac '^    ') cases)"
fi

if want gp 6; then
    # ---- 6: S+LEAF model. PyORBIT 12 does not accept the Gaussian prior on Oamp in its logarithmic space, so the
    #         comparison uses Oamp in the Linear space (lin); this driver also runs the configuration as it is (log)
    NCALL=${NAUTILUS_TEST_GP_NCALL:-40000}
    ok=0; summary=""
    for v in ref_lin fast_lin fast_log; do
        newdir $W/n6/$v; config gp2p; sed -i "s/^    nlive_mult: .*/    nlive_mult: ${NAUTILUS_TEST_GP_NLIVE:-10}/" t.yaml
        [ $v = fast_log ] || sed -i "s/^      Oamp: \['Gaussian', \(.*\)\]$/      Oamp: ['Gaussian', \1]\n    spaces:\n      Oamp: Linear/" t.yaml
        if [ $v = ref_lin ]; then run_ref run.log; else run_new run.log; fi
        [ "$(cat rc.txt 2>/dev/null)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
        summary="$summary $v $(wall .)"
    done
    grep -aq "^      Oamp: Linear" $W/n6/ref_lin/t.yaml || ok=1
    for v in fast_lin fast_log; do grep -aq "Likelihood: batches on 4 thread" $W/n6/$v/run.log || ok=1; done
    grep -aq "Gaussian prior on the value, sampled in the Log_Base2 space" $W/n6/fast_log/run.log || ok=1
    # the unmodified driver on the configuration as it is: stops before sampling
    newdir $W/n6/ref_log; config gp2p; run_ref run.log
    refuses="exit $(cat rc.txt), $(grep -ac 'non-Linear exploration of parameter with non-Uniform priors not implemented yet' run.log) error message, results.p $([ -f t/nautilus/results.p ] && echo written || echo 'not written')"
    echo "    ref_lin / fast_lin: $(compare $W/n6/ref_lin $W/n6/fast_lin)"
    echo "    fast_lin / fast_log: $(compare $W/n6/fast_lin $W/n6/fast_log)"
    for v in fast_lin fast_log; do echo "    $v: $(grep -a '^nautilus run' $W/n6/$v/run.log | tail -1 | cut -c1-230)"; echo "    $v: $(grep -a '^work of nautilus' $W/n6/$v/run.log | tail -1 | cut -c1-230)"; done
    verdict $ok "6 S+LEAF model, $NCALL calls:$summary; the unmodified PyORBIT 12 on Oamp in its logarithmic space: $refuses"
fi

if want speedups bounds 8; then
    # ---- 8: fast_bounds (nautilus_fast_bounds.py): the same run as without it, bit for bit; also with every
    #         replaced function compared with the one of nautilus as it runs (NONNN_CHECK=1), and killed + restarted
    uninterrupted
    ok=0; summary="default $(wall $W/n1/fast)"
    # 2026-12-09, speculate (training started before the split attempt of the first union; same numbers):
    #   fbspec  speculate: true, it must have started (count > 0)
    #   fbwaste speculate: true with NONNN_FORCE_WASTE=1: every started training is thrown away and redone
    #           (the path taken when the first union does split, rare in real runs); all must be thrown away
    #   fbauto  speculate: auto; fbautokill the same, killed and started again
    for v in fb fbcheck fbkill fbspec fbwaste fbauto fbautokill; do
        case $v in
            fbspec|fbwaste) NOPT=", fast_bounds: true, speculate: true" ;;
            fbauto|fbautokill) NOPT=", fast_bounds: true, speculate: auto" ;;
            *) NOPT=", fast_bounds: true" ;;
        esac
        newdir $W/n8/$v; config nogp2p
        case $v in
            fb|fbspec|fbauto) run_new run.log ;;
            fbcheck) run_new run.log NONNN_CHECK=1 ;;
            fbwaste) run_new run.log NONNN_FORCE_WASTE=1 ;;
            fbkill|fbautokill)
                    start_new run_a.log; signal_when KILL t/nautilus/checkpoint.hdf5 12; wait $pid 2>/dev/null; sleep 2
                    run_new run.log
                    grep -aq "Continuing the nautilus run saved in" run.log || ok=1 ;;
        esac
        [ "$(cat rc.txt 2>/dev/null)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
        grep -aq "by nautilus_fast_bounds version" run.log || ok=1
        spec=$(grep -a '^training started before the split attempt' run.log | tail -1)
        n_start=$(echo "$spec" | sed -n 's/.*: \([0-9]*\) times, .*/\1/p'); n_waste=$(echo "$spec" | sed -n 's/.* times, \([0-9]*\) of them.*/\1/p')
        case $v in
            fbspec|fbauto|fbautokill) [ "${n_start:-0}" -gt 0 ] || { ok=1; echo "    $v: no training was started early"; } ;;
            fbwaste) [ "${n_start:-0}" -gt 0 ] && [ "$n_waste" = "$n_start" ] || { ok=1; echo "    $v: not every early training was thrown away"; } ;;
        esac
        summary="$summary, $v $(wall .)"
        c=$(compare $W/n1/fast $W/n8/$v); echo "    default / $v: $c${spec:+ | $spec}"
        [ "${c%%;*}" = IDENTICAL ] || ok=1
    done
    NOPT=
    for v in n1/fast n8/fb n8/fbspec n8/fbwaste n8/fbauto; do echo "    $v: $(grep -a '^work of nautilus' $W/$v/run.log | tail -1 | cut -c1-230)"; done
    verdict $ok "8 fast_bounds, same seed, same run: $summary"
fi

if want speedups trainer 9; then
    # ---- 9: fast_trainer (nautilus_fast_mlp.py): the trainer against scikit-learn on its own, then whole runs.
    #         The rounding differs, so a run is not the default run: it has to finish and to give a comparable log Z
    out=$(NEW $TREE/tests_fast/nautilus_trainer_test.py 2>&1); rc=$?
    echo "$out" | grep -a "^    "
    [ $rc = 0 ] || echo "$out" | tail -5
    verdict $rc "9a the compiled trainer against the training of scikit-learn"
    uninterrupted
    ok=0; summary="default $(wall $W/n1/fast)"
    for v in ft64 ft32 fbt32; do
        case $v in ft64) o=", fast_trainer: float64";; ft32) o=", fast_trainer: float32";; fbt32) o=", fast_bounds: true, fast_trainer: float32";; esac
        newdir $W/n9/$v; NOPT="$o" config nogp2p; run_new run.log
        [ "$(cat rc.txt 2>/dev/null)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
        grep -aq "network training by nautilus_fast_mlp" run.log || ok=1
        summary="$summary, $v $(wall .)"
        echo "    default / $v: $(compare $W/n1/fast $W/n9/$v)"
        echo "    $v: $(grep -a '^work of nautilus' run.log | tail -1 | cut -c1-230)"
    done
    verdict $ok "9b fast_trainer, whole runs (not the default run by design): $summary"
fi

if want gpfast 10; then
    # ---- 10: S+LEAF model (Oamp Linear, as test 6): default, fast_bounds (same run), fast_bounds + fast_trainer
    NCALL=${NAUTILUS_TEST_GP_NCALL:-40000}
    ok=0; summary=""
    for v in default fb fbt32; do
        case $v in default) o="";; fb) o=", fast_bounds: true";; fbt32) o=", fast_bounds: true, fast_trainer: float32";; esac
        newdir $W/n10/$v; NOPT="$o" config gp2p; sed -i "s/^    nlive_mult: .*/    nlive_mult: ${NAUTILUS_TEST_GP_NLIVE:-10}/" t.yaml
        sed -i "s/^      Oamp: \['Gaussian', \(.*\)\]$/      Oamp: ['Gaussian', \1]\n    spaces:\n      Oamp: Linear/" t.yaml
        run_new run.log
        [ "$(cat rc.txt 2>/dev/null)" = 0 ] && [ -f t/nautilus/results.p ] || ok=1
        summary="$summary $v $(wall .)"
        echo "    $v: $(grep -a '^nautilus run' run.log | tail -1 | cut -c1-230)"; echo "    $v: $(grep -a '^work of nautilus' run.log | tail -1 | cut -c1-230)"
    done
    c=$(compare $W/n10/default $W/n10/fb); echo "    default / fb: $c"
    [ "${c%%;*}" = IDENTICAL ] || ok=1
    echo "    default / fbt32: $(compare $W/n10/default $W/n10/fbt32)"
    verdict $ok "10 S+LEAF model, $NCALL calls:$summary"
fi
echo "NAUTILUS TESTS: $fails failed"
