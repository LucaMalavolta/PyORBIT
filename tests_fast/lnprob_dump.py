"""Log-prior and log-likelihood of one fit configuration on a fixed set of parameter vectors.

    python lnprob_dump.py FIT.yaml OUT_PREFIX [--thetas THETAS.npy] [--n 300] [--seed 1] [--python-path]
                                              [--sampler emcee|dynesty] [--time]

Run once with the unmodified PyORBIT 12 on PYTHONPATH (reference) and once with this tree, on the SAME
THETAS.npy, then compare the two outputs with lnprob_compare.py.  Without --thetas, test points are drawn
here and written to OUT_PREFIX_thetas.npy: a third uniform in the prior box, the rest as small steps away
from points with a finite log-probability (so that most of them are inside the support), plus a few points
on and outside the boundaries.

Written: OUT_PREFIX_thetas.npy (if drawn here), OUT_PREFIX_vals.npy with columns log_prior, log_likelihood,
and OUT_PREFIX_info.json.  --python-path forces PyORBIT's own Python code where a compiled path exists.
"""
import os
import sys
import json
import time
import argparse
import numpy as np


def build_mc(yaml_file, sampler='emcee'):
    """Model container as pyorbit_emcee / pyorbit_dynesty of PyORBIT 12 build it."""
    import pyorbit
    from pyorbit.subroutines.input_parser import yaml_parser, pars_input
    import pyorbit.common.gpu_backend as gpu_backend
    cwd = os.getcwd()
    os.chdir(os.path.dirname(os.path.abspath(yaml_file)))
    try:
        config_in = yaml_parser(os.path.basename(yaml_file))
        gpu_backend.initialize(config_in.get('parameters', {}))
        if sampler == 'dynesty':
            from pyorbit.classes.model_container_dynesty import ModelContainerDynesty
            mc = ModelContainerDynesty()
        else:
            from pyorbit.classes.model_container_emcee import ModelContainerEmcee
            mc = ModelContainerEmcee()
        pars_input(config_in, mc, None)
        if sampler == 'dynesty' and mc.nested_sampling_parameters.get('shutdown_jitter', False):
            for dataset in mc.dataset_dict.values():
                dataset.shutdown_jitter()
        mc.model_setup()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        if sampler == 'dynesty':
            mc.starting_points_setup()
    finally:
        os.chdir(cwd)
    return mc, config_in


def draw_thetas(call, bounds, n, seed):
    rng = np.random.default_rng(seed)
    ndim = len(bounds)
    lo, hi = bounds[:, 0], bounds[:, 1]
    out = []
    good = []
    tries = 0
    n_box = n // 3
    while (len(out) < n_box or len(good) < 8) and tries < 40 * n:
        tries += 1
        th = lo + (hi - lo) * rng.random(ndim)
        lp, ll = call(th)
        if np.isfinite(lp) and np.isfinite(ll):
            good.append(th)
        if len(out) < n_box:
            out.append(th)
    good = np.array(good) if good else np.array(out[:1])
    while len(out) < n - 2 * ndim:
        base = good[rng.integers(len(good))]
        scale = 10.0 ** rng.uniform(-4, -0.7)
        th = base + scale * (hi - lo) * rng.standard_normal(ndim)
        if rng.random() < 0.85:
            th = np.clip(th, lo + 1e-9 * (hi - lo), hi - 1e-9 * (hi - lo))
        out.append(th)
    for k in range(ndim):                       # exactly on a boundary, and just outside
        base = good[rng.integers(len(good))].copy()
        base[k] = lo[k] if rng.random() < 0.5 else hi[k]
        out.append(base)
        base = good[rng.integers(len(good))].copy()
        base[k] = lo[k] - 1e-3 * (hi[k] - lo[k]) if rng.random() < 0.5 else hi[k] + 1e-3 * (hi[k] - lo[k])
        out.append(base)
    return np.array(out[:n]) if len(out) >= n else np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('yaml')
    ap.add_argument('out')
    ap.add_argument('--thetas', default=None)
    ap.add_argument('--n', type=int, default=300)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--sampler', default='emcee')
    ap.add_argument('--python-path', action='store_true')
    ap.add_argument('--time', action='store_true')
    args = ap.parse_args()

    import pyorbit
    t0 = time.time()
    mc, config_in = build_mc(args.yaml, args.sampler)
    t_setup = time.time() - t0
    py = getattr(mc, '_log_priors_likelihood_python', None)
    if args.python_path and py is not None:
        fn = py
    else:
        if hasattr(mc, 'fast_setup'):       # what the sampler drivers of this tree do
            t0 = time.time()
            mc.fast_setup(verbose=True)
            print('fast_setup: %.1f s' % (time.time() - t0))
        fn = mc.log_priors_likelihood

    def call(theta):
        lp, ll = fn(theta)
        return float(lp), float(ll)

    bounds = np.asarray(mc.bounds, dtype=np.float64)
    if args.thetas:
        thetas = np.load(args.thetas)
    else:
        thetas = draw_thetas(call, bounds, args.n, args.seed)
        np.save(args.out + '_thetas.npy', thetas)
    t0 = time.perf_counter()
    vals = np.array([call(th) for th in thetas])
    t_first = time.perf_counter() - t0
    np.save(args.out + '_vals.npy', vals)
    fin = np.isfinite(vals).all(axis=1)
    info = dict(pyorbit=pyorbit.__version__, pyorbit_dir=os.path.dirname(pyorbit.__file__), yaml=os.path.abspath(args.yaml),
                ndim=int(mc.ndim), n=int(len(thetas)), n_finite=int(fin.sum()), setup_s=t_setup, first_pass_s=t_first,
                fast_plan=bool(getattr(mc, '_fast_plan', None) is not None), python_path=bool(args.python_path))
    if args.time and fin.any():
        tf = thetas[fin]
        best = np.inf
        for rep in range(3):
            t0 = time.perf_counter()
            for th in tf:
                fn(th)
            best = min(best, (time.perf_counter() - t0) / len(tf))
        info['us_per_call'] = 1e6 * best
    if info['fast_plan'] and not args.python_path:
        # the batch evaluation (numba threads) must return what the single calls return,
        # and the compiled ln-prior what mc.log_priors returns
        import numba
        lp, ll = mc.fast_logprob_batch(thetas)
        batch = np.column_stack([lp, ll])
        same = (batch == vals) | (np.isnan(batch) & np.isnan(vals))
        info['batch_identical_to_single'] = bool(same.all())
        info['batch_max_abs_diff'] = float(np.nanmax(np.where(same, 0.0, np.abs(batch - vals)))) if not same.all() else 0.0
        saved = mc.include_priors
        mc.include_priors = True
        ref_prior = np.array([float(mc.log_priors(th)) for th in thetas])
        new_prior = mc.fast_log_priors_batch(thetas)
        mc.include_priors = saved
        okp = np.isclose(ref_prior, new_prior, rtol=1e-10, atol=1e-10) | ((ref_prior == new_prior))
        info['log_priors_batch_agree'] = bool(okp.all())
        info['numba_threads'] = int(numba.get_num_threads())
        if args.time and fin.any():
            tf = np.ascontiguousarray(np.tile(thetas[fin], (max(1, 400 // int(fin.sum())), 1)))
            best = np.inf
            for rep in range(3):
                t0 = time.perf_counter()
                mc.fast_logprob_batch(tf)
                best = min(best, (time.perf_counter() - t0) / len(tf))
            info['us_per_call_batch'] = 1e6 * best
    with open(args.out + '_info.json', 'w') as fh:
        json.dump(info, fh, indent=1)
    print(json.dumps(info))
    return 0


if __name__ == '__main__':
    sys.exit(main())
