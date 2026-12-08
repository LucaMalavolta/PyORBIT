#!/bin/bash
# Tests of the batched tinygp likelihood of this tree (compute node, 4 cores, about 15 minutes; JAX on the CPU):
#     tests_fast/tinygp_tests.sh [check|emcee|all]    (also: "simgpu", tests 8 and 9; "gpu" on a GPU node, tests 6 and 7)
#   check  1  tinygp_check.py on $DEV/cfg/tinygp2p.yaml: the batch against the Python implementation of PyORBIT 12,
#             batches of many sizes, single calls, ln-prior, time per row
#          2  without the request for the batch (what dynesty and nautilus do): the plan is not built and the
#             values are those of the Python code
#   emcee  3  short emcee (PyDE 40 generations + 120 steps): the PyORBIT 12 code (PYORBIT_FAST=0, one save per
#             invocation as PyORBIT 12 asks for tinygp) and the batched likelihood (PYORBIT_FAST_TINYGP=1, one
#             invocation): times, and both chains checked by the unmodified PyORBIT 12 (emcee_chain_check.py)
#          4  the batched likelihood with safe_reload: True (one save per invocation)
#          5  on the CPU without the request: the PyORBIT 12 code is used
# On a GPU node (gpu: true in the YAML file, where the batch is used without asking): tinygp_tests.sh gpu, started by
# the job script $DEV/tinygp_batch/job_gpu_port_test.sh.  Each test prints one line starting with PASS or FAIL; the
# last line is "TINYGP TESTS: n failed".
GPU_DEVICES=${CUDA_VISIBLE_DEVICES-}          # env.sh hides the GPU: kept for the gpu test
. "$(dirname "$(readlink -f "$0")")/env.sh"
WHAT=${1:-all}
W=$DEV/tinygp_tests; mkdir -p $W $DEV/.mpl
CFG=${TINYGP_CFG:-$DEV/cfg/tinygp2p.yaml}
fails=0
verdict () { if [ "$1" = 0 ]; then echo "PASS $2"; else echo "FAIL $2"; fails=$((fails + 1)); fi; }
config () {   # $1 output yaml, $2 safe_reload, then ngen nsteps nsave nburn thin (default 40 120 60 40 1)
    sed -e "s/^  cpu_threads: .*/  cpu_threads: 4/" -e "s/^  safe_reload: .*/  safe_reload: $2/" \
        -e "s/^    ngen: .*/    ngen: ${3:-40}/" -e "s/^    nsteps: .*/    nsteps: ${4:-120}/" -e "s/^    nsave: .*/    nsave: ${5:-60}/" \
        -e "s/^    nburn: .*/    nburn: ${6:-40}/" -e "s/^    thin: .*/    thin: ${7:-1}/" $CFG > $1
}
invocations () {   # run pyorbit_run emcee until "emcee completed" (at most 8 times); prints the number of invocations
    k=0
    while [ $k -lt 8 ]; do
        k=$((k + 1))
        "$@" > run_$k.log 2>&1
        grep -aq "emcee completed" run_$k.log && break
    done
    echo $k
}

if [ $WHAT = check ] || [ $WHAT = all ]; then
    rm -rf $W/k; mkdir -p $W/k; cd $W/k
    NEW $TREE/tests_fast/tinygp_check.py $CFG check.json > check.log 2>&1; rc=$?
    grep -a "PyORBIT-fast" check.log | sed 's/^/   /'
    NEW - check.json <<'EOF' | sed 's/^/   /'
import sys, json
d = json.load(open(sys.argv[1]))
b = d['batch_vs_python']
print('JAX on the %s, %d numba threads, plan built and validated in %.1f s' % (d['gp_backend'], d['numba_threads'], d['fast_setup_s']))
print('batch against Python: %d points (%d finite), largest relative difference %.1e, mismatches %d, Python NaN %d'
      % (b['n'], b['n_finite'], b['max_rel'], b['mismatch'], b['ref_nan']))
print('batch sizes %s: mismatches %d, largest relative difference %.1e' % (d['sizes']['sizes'], d['sizes']['mismatch'], d['sizes']['max_rel']))
print('single calls against the batch: mismatches %d; compiled ln-prior agrees: %s' % (d['single_vs_batch']['mismatch'], d['log_priors_batch_agree']))
print('Python implementation: %.3f ms per call' % d.get('python_ms_per_call', float('nan')))
for k, v in d.get('batch_ms_per_row', {}).items():
    print('batch of %4s rows: %.3f ms per row (GP term %.3f, rest %.4f)' % (k, v['total'], v['gp_term'], v['rest']))
EOF
    grep -aq "TINYGP CHECK: PASS" check.log && [ $rc = 0 ]; verdict $? "1 batched tinygp likelihood against the Python implementation ($(tail -1 check.log))"

    NEW $TREE/tests_fast/lnprob_dump.py $CFG nobatch --thetas check_thetas.npy > nobatch.log 2>&1; rc=$?
    PYORBIT_FAST=0 NEW $TREE/tests_fast/lnprob_dump.py $CFG python --thetas check_thetas.npy > python.log 2>&1
    ok=0
    grep -a "PyORBIT-fast" nobatch.log | sed 's/^/   /'
    grep -aq "NOT used (tinygp GP model" nobatch.log || ok=1
    grep -aq '"fast_plan": false' nobatch.log || ok=1
    NEW $TREE/tests_fast/lnprob_compare.py python nobatch | sed 's/^/   /'
    [ "${PIPESTATUS[0]}" = 0 ] && [ $rc = 0 ] || ok=1
    verdict $ok "2 without the request for the batch: plan not built, values of the Python code"
fi

if [ $WHAT = emcee ] || [ $WHAT = all ]; then
    rm -rf $W/e_ref $W/e_batch $W/e_reload $W/e_norequest; mkdir -p $W/e_ref $W/e_batch $W/e_reload $W/e_norequest
    # ---- 3
    cd $W/e_ref; config t.yaml True
    t0=$(date +%s); kr=$(PYORBIT_FAST=0 invocations NEW $TREE/bin/pyorbit_run emcee t.yaml); tr=$(( $(date +%s) - t0 ))
    cd $W/e_batch; config t.yaml False
    t0=$(date +%s); PYORBIT_FAST_TINYGP=1 NEW $TREE/bin/pyorbit_run emcee t.yaml > run_1.log 2>&1; rc=$?; tb=$(( $(date +%s) - t0 ))
    ok=0
    grep -a "PyORBIT-fast" run_1.log | sed 's/^/   /'
    grep -aq "PyORBIT-fast vectorized evaluation: True" run_1.log || ok=1
    grep -aq "tinygp GP term of a whole batch" run_1.log || ok=1
    grep -aq "emcee completed" run_1.log || ok=1
    grep -aq "PyORBIT-fast vectorized evaluation: False" ../e_ref/run_1.log || ok=1
    [ $rc = 0 ] || ok=1
    REF $TREE/tests_fast/emcee_chain_check.py t.yaml > check.log 2>&1 || ok=1
    sed 's/^/   /' check.log | tail -4
    (cd ../e_ref; REF $TREE/tests_fast/emcee_chain_check.py t.yaml > check.log 2>&1) || ok=1
    verdict $ok "3 tinygp emcee, PyDE 40 generations + 120 steps on 4 cores: PyORBIT 12 code $tr s in $kr invocations, batched likelihood $tb s in one (exit $rc); both chains reproduced by the unmodified PyORBIT 12"

    # ---- 4
    cd $W/e_reload; config t.yaml True
    t0=$(date +%s); k=$(PYORBIT_FAST_TINYGP=1 invocations NEW $TREE/bin/pyorbit_run emcee t.yaml); t=$(( $(date +%s) - t0 ))
    ok=0
    grep -aq "PyORBIT-fast vectorized evaluation: True" run_2.log || ok=1       # the first sampling invocation
    grep -aq "emcee completed" run_$k.log || ok=1
    grep -aq "Traceback" run_*.log && ok=1
    REF $TREE/tests_fast/emcee_chain_check.py t.yaml > check.log 2>&1 || ok=1
    sed 's/^/   /' check.log | tail -2
    verdict $ok "4 batched likelihood with safe_reload: True: completed after $k invocations, $t s; chain reproduced by the unmodified PyORBIT 12"

    # ---- 5
    cd $W/e_norequest; config t.yaml True
    sed -i -e "s/^    ngen: .*/    ngen: 5/" t.yaml
    NEW $TREE/bin/pyorbit_run emcee t.yaml > run_1.log 2>&1
    ok=0
    grep -a "PyORBIT-fast" run_1.log | sed 's/^/   /'
    grep -aq "NOT used (tinygp GP model" run_1.log || ok=1
    grep -aq "PyORBIT-fast vectorized evaluation: False" run_1.log || ok=1
    grep -aq "Traceback" run_1.log && ok=1
    verdict $ok "5 on the CPU without the request: the PyORBIT 12 code is used"
fi

if [ $WHAT = gpu ]; then
    # On a GPU node: gpu: true in the YAML file, JAX on the GPU (env.sh selects the CPU for the other tests).
    #   6  tinygp_check.py with the GP terms on the GPU, on the test points of test 1 when they exist
    #   7  emcee with the batched likelihood, used without asking (PyDE 200 generations + 3000 steps, one invocation):
    #      time per step from the time stamps of the log, chain checked by the unmodified PyORBIT 12 (its own GPU code)
    export JAX_PLATFORMS=cuda CUDA_VISIBLE_DEVICES=$GPU_DEVICES
    CFG=${TINYGP_CFG:-$DEV/cfg/tinygp2p_gpu.yaml}
    G=${TINYGP_GPU_DIR:-$W/gpu}
    rm -rf $G; mkdir -p $G/k $G/e
    cd $G/k
    pts=""; [ -f $W/k/check_thetas.npy ] && pts="--thetas $W/k/check_thetas.npy"
    NEW $TREE/tests_fast/tinygp_check.py $CFG check.json $pts > check.log 2>&1; rc=$?
    grep -a "PyORBIT-fast" check.log | sed 's/^/   /'
    NEW - check.json <<'PYEOF' | sed 's/^/   /'
import sys, json
d = json.load(open(sys.argv[1]))
b = d['batch_vs_python']
print('JAX on the %s (%s), %d numba threads, plan built in %.1f s, validated by the plan itself: %s'
      % (d['gp_backend'], d.get('jax_devices'), d['numba_threads'], d['fast_setup_s'], d.get('validated_by_plan')))
print('batch against Python: %d points (%d finite), largest relative difference %.1e, mismatches %d, Python NaN %d'
      % (b['n'], b['n_finite'], b['max_rel'], b['mismatch'], b['ref_nan']))
print('batch sizes %s: mismatches %d, largest relative difference %.1e' % (d['sizes']['sizes'], d['sizes']['mismatch'], d['sizes']['max_rel']))
print('single calls against the batch: mismatches %d; compiled ln-prior agrees: %s' % (d['single_vs_batch']['mismatch'], d['log_priors_batch_agree']))
print('Python implementation (gpu: true): %.3f ms per call' % d.get('python_ms_per_call', float('nan')))
for k, v in d.get('batch_ms_per_row', {}).items():
    print('batch of %4s rows: %.3f ms per row (GP term %.3f, rest %.4f)' % (k, v['total'], v['gp_term'], v['rest']))
PYEOF
    grep -aq "TINYGP CHECK: PASS" check.log && [ $rc = 0 ]; verdict $? "6 batched tinygp likelihood on the GPU against the Python implementation ($(tail -1 check.log))"

    cd $G/e; config t.yaml False 200 3000 1000 1000 10
    t0=$(date +%s.%N)
    NEW $TREE/bin/pyorbit_run emcee t.yaml 2>&1 | while IFS= read -r line; do printf '%s %s\n' "$(date +%s.%N)" "$line"; done > run_1.log
    rc=${PIPESTATUS[0]}; t1=$(date +%s.%N)
    ok=0
    grep -a "PyORBIT-fast" run_1.log | cut -d' ' -f2- | sed 's/^/   /'
    grep -aq "PyORBIT-fast vectorized evaluation: True" run_1.log || ok=1
    grep -aq "tinygp GP term of a whole batch in one JAX call on the GPU" run_1.log || ok=1
    grep -aq "emcee completed" run_1.log || ok=1
    [ $rc = 0 ] || ok=1
    nw=$(grep -a "Nwalkers = " run_1.log | head -1 | awk '{print $NF}')
    awk -v t0=$t0 -v t1=$t1 -v nw=${nw:-0} '
        / PyDE running/ {tp = $1}
        / Running emcee/ {te = $1; last = $1; printf "   start-up %.1f s, PyDE (200 generations) and its output %.1f s\n", tp - t0, te - tp}
        / steps completed, average lnprob/ {n = $2 - done; dt = $1 - last; if (n > 0 && nw > 0) printf "   steps %d-%d: %.1f s, %.2f ms per step of %d walkers, %.4f ms per likelihood call\n", done + 1, $2, dt, 1e3 * dt / n, nw, 1e3 * dt / n / nw; done = $2; last = $1}
        END {printf "   whole invocation %.1f s\n", t1 - t0}' run_1.log
    REF $TREE/tests_fast/emcee_chain_check.py t.yaml > check.log 2>&1 || ok=1
    sed 's/^/   /' check.log | tail -4
    verdict $ok "7 tinygp emcee on the GPU with the batched likelihood, PyDE 200 generations + 3000 steps in one invocation (exit $rc); chain reproduced by the unmodified PyORBIT 12"
fi

if [ $WHAT = simgpu ]; then
    # On a CPU node, the gpu: true code of PyORBIT 12 with JAX on the CPU (tests_fast/simulated_gpu.py):
    #   8  tinygp_check.py: the plan is built and validated against the JAX Keplerians and JAX residuals
    #   9  short emcee: the batch is used without a request; chain checked by the unmodified PyORBIT 12 (CPU code)
    S=$W/simgpu; rm -rf $S; mkdir -p $S/k $S/e
    cd $S/k
    pts=""; [ -f $W/k/check_thetas.npy ] && pts="--thetas $W/k/check_thetas.npy"
    NEW $TREE/tests_fast/simulated_gpu.py $TREE/tests_fast/tinygp_check.py $CFG check.json $pts > check.log 2>&1; rc=$?
    grep -a "PyORBIT-fast\|simulated_gpu" check.log | sed 's/^/   /'
    grep -a '"gpu":\|"validated_by_plan"\|"python_ms_per_call"\|"max_rel"\|"mismatch"' check.log | tr -d '\n' | tr -s ' ' | sed 's/^/   /'; echo
    grep -aq "TINYGP CHECK: PASS" check.log && grep -aq '"gpu": true' check.log && [ $rc = 0 ]
    verdict $? "8 gpu: true code path on the CPU: batched tinygp likelihood against the Python implementation ($(tail -1 check.log))"

    cd $S/e; config t.yaml False
    t0=$(date +%s); NEW $TREE/tests_fast/simulated_gpu.py $TREE/bin/pyorbit_run emcee t.yaml > run_1.log 2>&1; rc=$?; t=$(( $(date +%s) - t0 ))
    ok=0
    grep -a "PyORBIT-fast\|GPU enabled" run_1.log | sed 's/^/   /'
    grep -aq "PyORBIT-fast vectorized evaluation: True" run_1.log || ok=1
    grep -aq "tinygp GP term of a whole batch" run_1.log || ok=1
    grep -aq "emcee completed" run_1.log || ok=1
    [ $rc = 0 ] || ok=1
    REF $TREE/tests_fast/emcee_chain_check.py t.yaml > check.log 2>&1 || ok=1
    sed 's/^/   /' check.log | tail -3
    verdict $ok "9 gpu: true code path on the CPU: emcee with the batched likelihood without a request, $t s (exit $rc); chain reproduced by the unmodified PyORBIT 12"
fi
echo "TINYGP TESTS: $fails failed"
