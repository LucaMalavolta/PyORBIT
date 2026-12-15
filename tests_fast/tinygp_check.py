"""Batched tinygp likelihood of this tree against the Python implementation of PyORBIT 12.

    python tinygp_check.py FIT.yaml OUT.json [--thetas THETAS.npy] [--n 240] [--seed 3] [--rtol 1e-8]

FIT.yaml uses the model tinygp_multidimensional_quasiperiodic (with gpu: true the GP terms are evaluated on
the GPU, otherwise on the CPU).  The compiled plan is built as the emcee driver builds it
(mc.fast_setup(batched_gp=True), which validates it on about 570 points), then on the test points:
  1  the batch evaluation against the Python implementation, point by point
  2  batches of many sizes (padding, order of the rows) against the values of the full batch
  3  single calls (mc.log_priors_likelihood) against the batch
  4  the compiled ln-prior against mc.log_priors
  5  time per row for the batch sizes of a fit (PyDE population, half and whole emcee ensemble)
The test points: a third uniform in the prior box, the others around points with a finite log-probability,
and points on and outside the boundaries (lnprob_dump.draw_thetas).  Last line: TINYGP CHECK: PASS or FAIL.
"""
import os
import sys
import json
import time
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lnprob_dump import build_mc, draw_thetas  # noqa: E402


def compare(ref, new, rtol, atol=1e-9):
    """ref, new: arrays (n, 2) of log-prior and log-likelihood.  Returns a dict of counts and differences."""
    out = dict(n=int(len(ref)), mismatch=0, ref_nan=0, max_abs=0.0, max_rel=0.0, n_finite=0)
    for r, v in zip(ref, new):
        if np.isnan(r).any():
            # the Python implementation returns "not a number" (emcee would stop there); this tree rejects the point
            out['ref_nan'] += 1
            if not np.isneginf(v[1]):
                out['mismatch'] += 1
            continue
        if np.isfinite(r).all():
            out['n_finite'] += 1
        for a, b in zip(r, v):
            if np.isfinite(a) and np.isfinite(b):
                d = abs(a - b)
                out['max_abs'] = max(out['max_abs'], float(d))
                out['max_rel'] = max(out['max_rel'], float(d / max(abs(a), 1e-300)))
                if d > atol + rtol * abs(a):
                    out['mismatch'] += 1
            elif not (a == b):
                out['mismatch'] += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('yaml')
    ap.add_argument('out')
    ap.add_argument('--thetas', default=None)
    ap.add_argument('--n', type=int, default=240)
    ap.add_argument('--seed', type=int, default=3)
    ap.add_argument('--rtol', type=float, default=1e-8)
    args = ap.parse_args()

    import numba
    import pyorbit
    import pyorbit.common.gpu_backend as gpu_backend
    mc, config_in = build_mc(args.yaml, 'emcee')
    threads = int(config_in.get('parameters', {}).get('cpu_threads', 1))
    info = dict(pyorbit_dir=os.path.dirname(pyorbit.__file__), yaml=os.path.abspath(args.yaml), ndim=int(mc.ndim),
                gpu=bool(gpu_backend.gpu_enabled()))
    try:
        import jax
        info['jax_backend'] = str(jax.default_backend())
        info['jax_devices'] = [str(d) for d in jax.devices()]
    except Exception as exc:
        info['jax_backend'] = 'unknown ({0})'.format(exc)

    t0 = time.perf_counter()
    ok = mc.fast_setup(verbose=True, batched_gp=True)
    info['fast_setup_s'] = time.perf_counter() - t0
    plan = getattr(mc, '_fast_plan', None)
    fails = []
    info['validated_by_plan'] = bool(ok and plan is not None)
    if plan is None:
        # the plan was refused (its own validation asks for 1e-9): build it without that validation, so that
        # the comparisons below show by how much the values differ; the check fails in any case
        fails.append('the plan was not accepted by its own validation')
        mc._fast_tried = False
        mc.fast_setup(verbose=True, validate=False, batched_gp=True)
        plan = getattr(mc, '_fast_plan', None)
    if plan is None or plan.gp_ext is None:
        print('the batched tinygp plan was not built')
        print('TINYGP CHECK: FAIL')
        return 1
    from pyorbit import fast
    info['numba_threads'] = int(fast.set_num_threads(threads))
    validated = getattr(plan, 'validated', None)
    info['validated'] = [int(validated[0]), int(validated[1]), float(validated[2])] if validated else None
    info['gp_backend'] = plan.gp_ext.backend
    info['gp_points'] = int(plan.gp_ext.n_points)
    info['gp_max_rows'] = int(plan.gp_ext.max_rows)
    py = mc._log_priors_likelihood_python

    def call(theta):
        lp, ll = py(np.array(theta, dtype=np.float64))
        return float(lp), float(ll)

    bounds = np.asarray(mc.bounds, dtype=np.float64)
    if args.thetas:
        thetas = np.load(args.thetas)
    else:
        thetas = draw_thetas(call, bounds, args.n, args.seed)
        np.save(os.path.splitext(args.out)[0] + '_thetas.npy', thetas)
    thetas = np.ascontiguousarray(thetas, dtype=np.float64)
    n = len(thetas)

    # 1: batch against the Python implementation
    t0 = time.perf_counter()
    ref = np.array([call(th) for th in thetas])
    t_ref = time.perf_counter() - t0
    lp, ll = mc.fast_logprob_batch(thetas)
    full = np.column_stack([lp, ll])
    info['batch_vs_python'] = compare(ref, full, args.rtol)
    if info['batch_vs_python']['mismatch'] or info['batch_vs_python']['n_finite'] < 20:
        fails.append('batch against the Python implementation')

    # 2: batches of many sizes against the full batch (the same points, taken in another order)
    rng = np.random.default_rng(args.seed + 1)
    worst = 0.0
    bad = 0
    sizes = [1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 33, 58, 64, 65, 116, 174, 232]
    for k in sizes:
        idx = rng.integers(0, n, size=k)
        lpk, llk = mc.fast_logprob_batch(thetas[idx])
        c = compare(full[idx], np.column_stack([lpk, llk]), args.rtol)
        worst = max(worst, c['max_rel'])
        bad += c['mismatch']
    info['sizes'] = dict(sizes=sizes, mismatch=int(bad), max_rel=float(worst))
    if bad:
        fails.append('batches of different sizes')

    # 3: single calls against the batch
    idx = np.arange(0, n, max(1, n // 40))
    single = np.array([[float(v) for v in mc.log_priors_likelihood(thetas[i])] for i in idx])
    info['single_vs_batch'] = compare(full[idx], single, args.rtol)
    if info['single_vs_batch']['mismatch']:
        fails.append('single calls against the batch')

    # 4: compiled ln-prior against mc.log_priors
    saved = mc.include_priors
    mc.include_priors = True
    ref_prior = np.array([float(mc.log_priors(th)) for th in thetas])
    new_prior = mc.fast_log_priors_batch(thetas)
    mc.include_priors = saved
    okp = np.isclose(ref_prior, new_prior, rtol=1e-10, atol=1e-10) | (ref_prior == new_prior)
    info['log_priors_batch_agree'] = bool(okp.all())
    if not okp.all():
        fails.append('compiled ln-prior')

    # 5: times.  Python: per call on the points with a finite log-probability; batch: per row
    fin = np.isfinite(ref).all(axis=1)
    info['n'] = int(n)
    info['n_finite'] = int(fin.sum())
    if fin.any():
        tf = thetas[fin]
        best = np.inf
        for rep in range(2):
            t0 = time.perf_counter()
            for th in tf[:60]:
                py(th.copy())
            best = min(best, (time.perf_counter() - t0) / len(tf[:60]))
        info['python_ms_per_call'] = 1e3 * best
        gp_time = [0.0]
        gp_ext = plan.gp_ext

        def timed(rows):
            t = time.perf_counter()
            r = gp_ext(rows)
            gp_time[0] += time.perf_counter() - t
            return r
        plan.gp_ext = timed
        nwalkers = int(mc.emcee_parameters.get('npop_mult', 8)) * int(mc.ndim)
        npop = int(mc.pyde_parameters.get('npop_mult', 6)) * int(mc.ndim)
        info['batch_ms_per_row'] = {}
        for k in sorted(set([1, 8, nwalkers // 2, npop, nwalkers])):
            tb = np.ascontiguousarray(tf[np.arange(k) % len(tf)])
            mc.fast_logprob_batch(tb)                      # compilation for this number of rows
            best, best_gp = np.inf, np.inf
            for rep in range(5):
                gp_time[0] = 0.0
                t0 = time.perf_counter()
                mc.fast_logprob_batch(tb)
                dt = time.perf_counter() - t0
                if dt < best:
                    best, best_gp = dt, gp_time[0]
            info['batch_ms_per_row'][str(k)] = dict(total=1e3 * best / k, gp_term=1e3 * best_gp / k,
                                                    rest=1e3 * (best - best_gp) / k)
        plan.gp_ext = gp_ext
    info['python_first_pass_s'] = t_ref
    info['fails'] = fails
    with open(args.out, 'w') as fh:
        json.dump(info, fh, indent=1)
    print(json.dumps(info, indent=1))
    print('TINYGP CHECK: ' + ('FAIL (' + '; '.join(fails) + ')' if fails else 'PASS'))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
