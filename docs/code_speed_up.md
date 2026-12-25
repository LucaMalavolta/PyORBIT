(code_speed_up)=

# Code speed-up

Version `12.1` provides a substantial speedup in computational time for transit modelling (including TTV measurement), Gaussian process regression using `S+LEAF`, and better handling of the MCMC/NS samplers. 

:::{admonition} *Thank you*!
:class: tip

Thank you [Jinglin Zhao&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0001-5290-2952), for the improvements described in this page!
:::

The following models will benefit from the compiled likelihood:
- radial velocity modelling of exoplanetary signals.
- transit modelling, through `pytransit` only.
- most common photometric normalisation and flattening methods
- Gaussian process regression through `S+LEAF` and `celerite2` 

The terminal output will describe whether the compiled likelihood can be generated; otherwise, it will specify which model is blocking it. 

## In short

Same models, same configuration files, same results, several times faster: full emcee and dynesty fits of RV + S+LEAF GP models run 4.7–6.0× faster on 8 CPU cores, Nautilus up to 5.8×, and an emcee fit with the tinygp multidimensional GP on a V100 GPU 55–60×. `README.md` is not touched; everything is described in `FAST.md` (options, why each change is faster, checks, benchmarks, limitations).

:::{tip}
`PyORBIT` uses the compiled likelihood by default when the model supports it.
To use the reference likelihood for a fit, add this setting to its YAML configuration.

```yaml
parameters:
  fast_likelihood: false
```

:::

### What it adds

- **`pyorbit/fast/`**: one Numba kernel for the log-prior and log-likelihood of RV Keplerian models with offsets, jitters and the S+LEAF multidimensional GP. It is built at start-up and checked against the Python code on random points; unsupported models, or any mismatch, keep the Python code.
- **emcee and PyDE**: all walkers of a step in one threaded call; the autocorrelation report on worker processes.
- **dynesty**: compiled likelihood in the workers, `checkpoint_every`, `queue_mult`, `pin_workers`, restart of either run, sampler options (`slices`, `walks`, ...) passed on.
- **Nautilus**: compiled likelihood in batches, atomic checkpoints, clean stop on signals, `seed`, `nautilus_options`, optional `fast_bounds` / `fast_trainer` / `speculate`.
- **tinygp multidimensional quasi-periodic GP**: GP term of all walkers in one batched JAX call (emcee and PyDE; automatic with `gpu: true`).
- **`tests_fast/`**: scripts that compare this branch with unmodified PyORBIT.

### Bugs fixed

All are still in main; the table with commits is in `FAST.md`.

- `pyorbit_results nautilus` crashes.
- The last data point gets no GP prediction (`id_end = -1`).
- `starts:` of e and omega are converted wrongly.
- `moves: <name>` stops with `UnboundLocalError`.
- A restored dynesty fit continues with dynesty's defaults and a fresh call budget; a JAX value returned by `dynesty_call` deadlocks the second run.
- Nautilus refuses a Gaussian prior on a log-sampled parameter and exits with status 0; a damaged checkpoint silently starts a new run.

### Defaults that change

Details are in `FAST.md`, section "Behaviour that differs".

- emcee runs exactly `nsteps` steps, not `ceil(nsteps/nsave)*nsave` (`exact_nsteps: False` restores it).
- dynesty checkpoints every 900 s instead of 60 s.
- The speed-ups for the nested samplers (`queue_mult`, `pin_workers`, `fast_bounds`, `fast_trainer`) are off unless asked for.

### GPU back-end (#96)

- Developed on 12.0.1, which already contained it. No GPU keyword is added or changed, and none of the new keywords exists in 12.0.7.
- With `gpu: true` the compiled CPU likelihood is not built. The only place where the two meet is emcee/PyDE with the tinygp multidimensional GP, which `lnprob_batch` declines.
- On a real GPU only that path was tested.
- dynesty with `gpu: true` and `gpu_workers: 3` was tested with JAX on the CPU in place of the GPU (tinygp model, `tests_fast/dynesty_tests.sh simgpu`): values bit-identical to 12.0.7, a double run finishes, and a fit killed in either run continues from its checkpoint.
- Not tested: the S+LEAF models with `gpu: true` (CUDA code) and Nautilus with `gpu: true`.

### Merge with 12.0.7

Main at 479e9f3 (12.0.7 plus five commits) is merged in. One line follows the rename `Tref` → `reference_time`.

### Tests

Against a clean checkout of main (12f9cd5; the log-probability tests repeated at 479e9f3):

- Log-probability on six configurations: 0 failed; bitwise equal without a GP, 8e-13 relative with S+LEAF; unmodified 12.0.7 is bit-identical to 12.0.1 at the same points.
- Prior transform and autocorrelation-worker tests pass.
- Sampler suites (emcee, dynesty, Nautilus, tinygp on the CPU, autocorrelation report): 37 checks, none failed, including kill and restart of dynesty and Nautilus fits.
- The full-length benchmark fits were made on the 12.0.1-based tree and have not been re-timed.

Happy to split this into smaller pull requests (bug fixes, compiled likelihood, sampler drivers) if that is easier to review.

🤖 Generated with [Claude Code](https://claude.com/claude-code)



## PyORBIT fast paths: changes, options, checks and open work

**Short version. **** This branch adds to PyORBIT 12.0.7 a compiled likelihood, batched evaluation of the
walkers, faster and restartable dynesty and Nautilus drivers, a batched tinygp path for GPUs, and
fixes for bugs found on the way. Configuration files run unchanged, and results agree with unmodified
PyORBIT within sampling noise, 4.7–6× faster on CPU fits. Below: where it comes from, how to use it,
why each change makes fits faster, every option, what differs by default, how it was checked, the
measured numbers, the limitations, and what could be improved next.

Contents: [Origin and status](#origin-and-status) · [Use](#use) ·
[Why these changes](#why-these-changes-and-why-they-make-fits-faster) · [Options](#options) ·
[Behaviour that differs from unmodified PyORBIT](#behaviour-that-differs-from-unmodified-pyorbit) ·
[Bugs fixed](#bugs-fixed) · [How it was checked](#how-it-was-checked) ·
[Benchmarks](#benchmarks) · [Limitations and hazards](#limitations-and-hazards) ·
[Things to improve](#things-to-improve) · [Commits](#commits)

## Origin and status

- **Developed on PyORBIT 12.0.1** (commit `7b943b4`, which already contains the GPU back-end of pull
  request #96, `gpu: true`), in
  [jinglinzhao/PyORBIT_v12-fast](https://github.com/jinglinzhao/PyORBIT_v12-fast).
- **Merged with PyORBIT main at `12f9cd5`** (12.0.7 plus four commits) on 2026-12-14. The only conflict
  was `README.md`, where the upstream text is kept. One line of the compiled path had to follow the
  rename `Tref` → `reference_time`. Main at `479e9f3` (one more commit, docstrings only) was merged on
  2026-12-15, without conflict.
- **The likelihood did not change between 12.0.1 and 12.0.7:** on the six test configurations the
  unmodified codes give bit-identical log-prior and log-likelihood values at 300 points each. The
  benchmarks and full-length comparison fits below were made on the 12.0.1-based tree and carry over.
- **GPU back-end:** no GPU keyword is added or changed (`gpu`, `gpu_device`, `gpu_verbose`,
  `gpu_workers`, `gpu_vram_fraction`, `PYORBIT_GPU`). With `gpu: true` the compiled CPU likelihood is
  not built and the GPU code runs as before. The one exception is emcee/PyDE with the tinygp
  multidimensional quasi-periodic GP, which the GPU batch (`lnprob_batch`) declines: there the GP
  terms of all walkers go to the GPU in one call.
- The ideas come from *PyORBIT-fast*, our optimised copy of PyORBIT 11. Only 42 of 135 files are
  identical between PyORBIT 11.0.1 and 12.0.1, and the model container, the Keplerian model, the
  results code and the emcee driver were rewritten. So nothing could be patched over: every change was
  re-implemented for PyORBIT 12 and re-tested against the new library versions (dynesty 3.2.0, nautilus
  1.0.6, numba 0.68.1, Python 3.14).
- Changes by [jinglinzhao](https://github.com/jinglinzhao), written with the help of Claude Code, as the
  `Co-Authored-By` trailers of the commits record.

## Use

```bash
# inside an environment where PyORBIT 12 already works, to run this checkout without installing it
source /path/to/this/checkout/activate.sh
pyorbit_run emcee config.yaml        # or dynesty, nautilus, ...
pyorbit_results emcee config.yaml
```

Nothing has to be switched on: the compiled likelihood is used whenever the model is supported.
`activate.sh` is optional. It puts this tree first on `PYTHONPATH` and the wrappers in `bin/` first on
`PATH`, sets `PYTHONNOUSERSITE=1`, and sets one BLAS/OpenMP thread per process (the samplers and numba
provide the parallelism). It does not touch the environment; a new shell goes back to the installed
PyORBIT. `pyorbit.fast` is in the package list of `pyproject.toml`, but a `pip install` of this tree
has not been tested.

Versions it was tested with: Python 3.14, numpy 2.5.5, scipy 1.18.1, numba 0.68.1, dynesty 3.2.0,
nautilus-sampler 1.0.6, spleaf 2.1.20, emcee 3.1.6, pyde 2.0, jax / jaxlib 0.12.1, tinygp 0.3.1,
scikit-learn 1.9.1.

The first run compiles the numba kernels and caches them in `.numba_cache/` next to
the package, or in `~/.cache/pyorbit_fast` if that is not writable (`PYORBIT_FAST_CACHE_DIR`
overrides). The cache key includes every source file the kernels depend on, so a cache cannot go stale.

## Why these changes, and why they make fits faster

**Short version.** Most of PyORBIT 12's time went into Python bookkeeping and waiting, not into the
mathematics. Each likelihood call was slow because of interpreter overhead, and the samplers'
workers sat idle between small tasks. On top of that, saves and the samplers' own housekeeping were
done on a single core. We compiled the likelihood, changed how work is handed to the cores, and
moved the remaining serial work off the critical path. The model and its likelihood values stay
exactly those of PyORBIT 12. The few options that change a sampler's path (`queue_mult`,
`fast_trainer`) are opt-in and give statistically equivalent results.

- **One compiled function for the likelihood.** In PyORBIT 12 one log-probability call walks through
  model objects and dictionaries and runs dozens of small numpy operations on arrays of a few hundred
  points. Each step has a fixed Python cost, and together they dominate. `pyorbit/fast/` translates
  the configured model once, at start-up, into flat arrays and one numba-compiled kernel: parameter
  transformations, priors, Kepler solver, offsets, jitters and the S+LEAF GP. Per call, a two-planet
  GP model went from 3.3 ms to 0.73 ms and a model without GP from 621 µs to 127 µs. Because a
  translation can be wrong, the kernel is compared with PyORBIT's own Python code at the start of
  every run, and anything unsupported or different falls back to Python.
- **All walkers in one call (emcee, PyDE).** PyORBIT 12 sends each walker to a pool of processes,
  one task per walker. That means pickling parameters, inter-process messages and a process waiting
  on each result, costs as large as a compiled call itself. Now one call evaluates all walkers of a
  step on threads in the same process, with no copying. A short GP emcee run on 4 cores went from
  about 131 s to about 45 s.
- **The autocorrelation report on several cores (emcee).** At every save PyORBIT prints an
  autocorrelation report whose cost grows with the square of the chain length. It ran on one core,
  and in a 200,000-step fit it took 43 % of the emcee stage while the other cores waited. Computing
  it on worker processes, with the same numbers, cut the stage from 7172 s to 5048 s and raised core
  use from 58 % to 83 %.
- **Keeping dynesty's workers busy.** PyORBIT 12 gives each worker one proposal per round, so every
  worker waits for the slowest proposal of the round (slice sampling varies a lot in cost).
  `queue_mult` hands out several proposals per worker, and `pin_workers` keeps each worker on its own
  core. Together they lifted core use from 60–70 % to 75–80 % and calls per second by 1.1–1.3×.
  The compiled plan is built before the pool starts so every worker inherits it, and the prior
  transform runs in one array operation (248 µs to 11 µs).
- **Fewer, larger dynesty checkpoints.** dynesty saved every 60 s, but a checkpoint of a long run is
  hundreds of MB and takes tens of seconds to write, so long runs spent up to a third of their time
  saving. The default is now 900 s.
- **Nautilus' own overhead.** Once the likelihood is compiled, 77–82 % of a Nautilus run is spent
  building its bounds: ellipsoids, passes over all stored points, and neural-network training. The
  optional `fast_bounds` does the ellipsoid and point work with less repetition and builds the outer
  bound while the networks train, giving the same run bit for bit. `fast_trainer` trains the networks
  in a compiled loop instead of scikit-learn. Two costs that grow with the square of the number of
  calls were also removed: the f_live update and status lines that sort every stored likelihood value.
  The Nautilus benchmark fit went from 2.33 h to 1.22 h with the compiled likelihood and these two fixes,
  then to 0.40 h with both options.
- **Batching on the GPU (tinygp).** With `gpu: true` PyORBIT 12 evaluates one walker at a time on
  the GPU, including the Keplerians and residuals. Each call launches many tiny GPU operations:
  9.3 ms per call, of which the GP itself was 0.9 ms. Now the Keplerians and residuals run in the
  compiled CPU kernel, and one batched JAX call computes the GP term of all walkers at once (about
  0.13 ms per walker). One emcee step of 232 walkers went from 1.6 s to 0.02 s.
- **Changes made for reliability, not speed.** Long fits on a batch cluster get stopped at run-time
  limits, so dynesty and Nautilus now stop cleanly on the cluster's signals, write checkpoints
  atomically and continue exactly where they stopped. The fixed bugs (listed below) made
  fits crash, run more steps than asked, or start from wrong values.

## Options

All new YAML keys are optional. Without them a fit behaves as in unmodified PyORBIT, except for the
fixes in the next section. None of these keys exists in PyORBIT 12.0.7.

### Compiled likelihood

| Where | Key | Meaning |
|---|---|---|
| env | `PYORBIT_FAST=0` | do not build the compiled plan: PyORBIT 12's Python code everywhere |
| `parameters:` | `fast_vectorize: False` (env `PYORBIT_FAST_VECTORIZE=0`) | emcee and PyDE keep PyORBIT 12's pool of processes instead of one threaded call for all walkers |
| `parameters:` | `fast_tinygp_batch: True` (env `PYORBIT_FAST_TINYGP=1`) | batched tinygp GP term on CPU (automatic with `gpu: true`; on CPU it is not faster) |
| env | `PYORBIT_ACF_WORKERS=N` | worker processes for the autocorrelation report (the emcee driver sets it from `cpu_threads`) |

The compiled path covers: the parameter transformations and priors these models use (an unknown
transformation or prior kind falls back to Python), hard bounds and planet constraints (eccentricity
range, period ordering and overlap), offsets, jitters, additive Keplerian RV models, and the S+LEAF
multidimensional ESP GP with the hyper-parameter conditions PyORBIT 12 enforces.
The CPU path also supports `pytransit_transit` with quadratic limb darkening and the RoadRunner
backend when PyTransit provides the compiled RoadRunner kernels. It uses the configured passband
coefficients and exposure settings, with parallelism across walkers for batched sampling.
The tinygp multidimensional quasi-periodic GP is covered through the batched JAX call. Anything else
(GPU runs without the batch, dynamical models, other transits, parent models, external datasets,
correlated residuals, other GP models, mass-parametrised RV models, ...) raises `Unsupported` and
the run uses the Python code.
### emcee

| Key under `solver: emcee:` | Meaning |
|---|---|
| `exact_nsteps` (default `True`) | run `nsteps` steps; `False` gives the old `ceil(nsteps/nsave)*nsave` |

The existing `moves` key is unchanged, except that a single move name (`moves: stretch`) now works
(see the bugs below).

### dynesty (`solver: nested_sampling:`)

| Key | Default | Meaning |
|---|---|---|
| `checkpoint_every` | 900 s | seconds between checkpoints (dynesty's own 60 s makes long runs spend a third of their time saving) |
| `queue_mult` | 1 | hand K × workers proposals to the pool per round, capped at 4 × workers and at nlive / 25 |
| `pin_workers` | false | bind the k-th worker to the k-th core, only when the job owns its cores |
| `slices`, `walks`, `facc`, `bootstrap`, `enlarge`, `update_interval`, `first_update` | dynesty's | passed to `DynamicNestedSampler` (PyORBIT 12 passes only nlive, bound and sample) |

`checkpoint_every`, `queue_mult` and `pin_workers` are read from the configuration file of the current
start, so they can be changed when a stopped fit is continued.

### Nautilus (`solver: nested_sampling:`)

| Key | Default | Meaning |
|---|---|---|
| `checkpoint_every` | 60 s | atomic, time-throttled checkpoints |
| `status_every` | 1 s | at most one transient status line per interval |
| `seed` | none | makes a run reproducible |
| `nautilus_options` | `{}` | `n_update`, `n_like_new_bound`, `enlarge_per_dim`, `n_points_min`, `split_threshold`, `neural_network_kwargs`, `n_batch`, `f_live`, `n_shell`, `n_eff`, `n_like_max`, plus the speed-ups below |
| `nautilus_options: fast_bounds` | false | faster bound building, same numbers as nautilus bit for bit |
| `nautilus_options: fast_trainer` | false | `float32` or `float64`: network training as a compiled loop (same model and stopping rule; rounding differs, so the run differs as with another seed) |
| `nautilus_options: speculate` | false | `true` or `auto` (needs `fast_bounds`): start the network training before the split attempt; same numbers |

## Behaviour that differs from unmodified PyORBIT

These are fixes, on by default:

1. **emcee runs exactly `nsteps` steps** (12.0.7 runs `ceil(nsteps/nsave)*nsave`). `exact_nsteps: False`
   restores the old count.
2. **dynesty checkpoints every 900 s**, not every 60 s. A stopped fit continues in the run it was in
   (baseline or maximum-evidence run) with the `dlogz` and `maxcall` of the configuration file
   (12.0.7 continues with dynesty's defaults), and the baseline run keeps its call limit across a
   restore (dynesty 3.2.0 restarts the count). Both runs share one pool.
3. **Nautilus stops cleanly** on SIGUSR2 (the run limit of LSF), SIGTERM and SIGINT: it saves its
   checkpoint and exits with status 128 + signal. It continues with the same random stream when
   started again. An unreadable checkpoint is reported instead of silently starting a new run, and
   `results.p` is written atomically.
4. **Nautilus accepts a Gaussian prior on a parameter sampled in log space** (for example `Oamp` in
   `Log_Base2` in the standard activity model). 12.0.7 prints "not implemented yet" and exits with
   status 0. The transformation is the one PyORBIT's other nested samplers use.
5. **`starts:` of e and omega** are converted correctly (see the bugs below).
6. **Results stage:** `pyorbit_results nautilus` runs to the end; the last point of chunked GP
   predictions gets its prediction.

## Bugs fixed

All found in PyORBIT 12.0.1 while porting. Each was looked up again in main at `12f9cd5`
(12.0.7 + 4 commits) on 2026-12-14 and is still there.

| Bug in 12.0.1 and 12.0.7 | Effect | Commit |
|---|---|---|
| `moves: <name>` (a single name instead of a dictionary) uses `emcee_moves` before it is defined | emcee stops with `UnboundLocalError` | `da1963e` |
| `pyorbit_results nautilus` unpacks `np.shape()` of a dictionary, then uses an unset `theta_dictionary` | the results stage of every Nautilus fit crashes | `a82f4cf` |
| `id_end = -1` for the last chunk of GP predictions (four places in `results_analysis.py`) | the last data point has no prediction in model files and plots | `59d9e6d` |
| `starts:` of e and omega use cos/sin of degrees as radians, and `sre_sino` is written into the `sre_coso` slot | wrong starting points | `6745b40` |
| emcee runs `ceil(nsteps/nsave)*nsave` steps | more steps than asked | `da1963e` |
| `dynesty_call` returns a JAX value from JAX models | reading it starts JAX in the main process; the second dynesty run deadlocks after the fork | `27a14e3` |
| a restored dynesty run continues with dynesty's defaults and a fresh call budget | a stopped fit can use more than twice its `maxcall` | `27a14e3`, `32f97b9` |
| a restored dynesty 3.2.0 checkpoint keeps the queue size it was written with | a fit continued with another number of workers gets a warning and the old queue | `26bf74b` |
| only nlive, bound and sample reach dynesty | slices, walks, bootstrap, ... cannot be set | `86e67d8` |
| Nautilus refuses Gaussian priors in log space and exits with status 0 | the standard activity model cannot run, and job scripts see success | `f72a9f9` |
| Nautilus reads its checkpoint inside a bare `except:` | a damaged checkpoint silently starts a new run | `d4fda61` |

Seen but not changed: `pick_sampleMED_parameters` normalises by the full sample range (`np.ptp`,
`common.py`), and on the same configuration file ln Z from PyORBIT 12 is about 60 higher than from
PyORBIT 11 because the log-prior differs (likelihoods agree); neither has been investigated further.

## How it was checked

- **At the start of every run** the compiled plan is compared with PyORBIT 12's Python code on random
  points in the bounds, neighbours of accepted points, small eccentricities and points on the bounds;
  at least 12 points must be inside the support. Any mismatch disables the plan.
- **`tests_fast/`** compares this tree with unmodified PyORBIT 12 (`baseline.sh` makes the reference
  values):
  - `lnprob_tests.sh`: log-probabilities equal to 8e-13 relative (bitwise without a GP) on six
    configurations, with the same `-inf` pattern;
  - `prior_transform_test.py`: the vectorised dynesty prior transform gives the same bits;
  - `emcee_tests.sh`, `dynesty_tests.sh` (8 tests), `nautilus_tests.sh` (10 tests incl. kill/restart,
    signals, checkpoint exchange with unmodified PyORBIT 12, the speed-ups);
  - `acf_tests.sh`, `acf_workers_test.py`, `tinygp_tests.sh` (also on a V100 GPU).
  An independent review compared 3000 more points on four configurations, and the Kepler kernel on
  24,000 combinations bit for bit.
- **After the merge with 12.0.7** (2026-12-14) the tests take their reference from a clean checkout of
  main at `12f9cd5` (`PYORBIT12_REF_TREE`):
  - `lnprob_tests.sh`: 0 failed on the six configurations, compiled plan in use, 4.3–8.4× faster per
    call than unmodified 12.0.7;
  - the values of the merged tree are bit-identical to those of the tree before the merge;
  - `prior_transform_test.py` and `acf_workers_test.py` pass;
  - the sampler suites pass, 37 checks and none failed: `emcee_tests.sh` (6), `dynesty_tests.sh` (10),
    `nautilus_tests.sh` (11), `tinygp_tests.sh` on the CPU (7), `acf_tests.sh` (3).
- **After the merge of main at `479e9f3`** (2026-12-15, one commit, docstrings only): `lnprob_tests.sh`
  0 failed against the unmodified code at `479e9f3`; the unmodified code and the merged tree both give
  the same bits as before that commit; `prior_transform_test.py` passes. The sampler suites were not
  repeated.
- **dynesty with `gpu: true`, simulated** (`dynesty_tests.sh simgpu`, 6 tests, 2026-12-14): the GPU code
  of the driver with JAX on the CPU in place of the GPU (`simulated_gpu.py`), tinygp model,
  `gpu_workers: 3`, against unmodified 12.0.7:
  - log-prior and log-likelihood are bit-identical, and the compiled CPU likelihood is not built;
  - a double run finishes, with one pool of three workers for both runs (12.0.7 starts a second pool);
  - a fit killed in the first or in the second run continues from its checkpoint and keeps its call limit;
  - `queue_mult` and `pin_workers` are ignored with a message;
  - `gpu: true` in one process finishes, and `pyorbit_results` reads the fit made with the pool.
  This checks the code path, not the arithmetic or the memory of a GPU.
- **Same seed, same run:** a Nautilus fit with the same seed gives the same points, calls, bounds and
  ln Z as unmodified PyORBIT 12, with default settings and with `fast_bounds`. Stored emcee chains are
  reproduced by unmodified PyORBIT 12 at the saved positions to about 1e-15.
- **Full-length fits:**
  - dynesty, 2 planets: 14 runs with these changes against 8 unmodified runs. Parameters: no detectable
    difference (largest Welch |t| 2.56 over 29 parameters). ln Z: indistinguishable (means differ
    by 0.9 ± 1.1).
  - emcee, 3 planets: same solution, all parameters within 0.08 σ.
  - emcee, 2 planets: the unmodified chain settled in another period solution for one planet
    (51.7 d against 61.6 d). Which mode PyDE picks is random (no fixed seed), and dynesty finds both.
    All other parameters agree within 0.6 σ.
  - tinygp on GPU, started from the same PyDE population as the unmodified GPU fit: largest median
    difference 0.021 σ.

## Benchmarks

8 cores of an Intel Xeon E5-2650 v4 node, Nautilus on 5 cores, simulated RV and activity-indicator data,
identical configuration files (only the worker count set). Measured on the 12.0.1-based tree; the
likelihood of 12.0.7 is bit-identical to that of 12.0.1 on the test configurations.

| Fit | PyORBIT 12.0.1 | With these changes | Speed-up |
|---|---|---|---|
| emcee, 2 planets + S+LEAF GP, 200,000 steps | 6.91 h (531 µs per call) | 1.30 h (100 µs) | 5.3× |
| emcee, 3 planets + S+LEAF GP, 272 walkers × 200,000 steps | 7.45 h (483 µs) | 1.38 h (90 µs) | 5.4× |
| dynesty, 2 planets + S+LEAF GP, both runs | 8.23–8.85 h (666–703 µs) | 1.38 h (116 µs) | 6.0× |
| dynesty, 3 planets + S+LEAF GP, both runs | 11.10 h (704 µs) | 2.34 h (130 µs) | 4.7× (5.4× per call) |
| Nautilus, 2 planets + S+LEAF GP, narrowed period windows, same seed | 2.33 h | 1.22 h default | 1.9× |
| same, `fast_bounds` (identical run) | | 1.05 h | 2.2× |
| same, `fast_bounds` + `fast_trainer: float32` | | 0.40 h | 5.8× |
| emcee, 2 planets + tinygp GP, one V100 GPU | 92.6 h | 1.53–1.71 h | 55–60× |
| emcee, 2 planets + tinygp GP, 8 CPU cores | 20.2 h | (no CPU speed-up for tinygp) | |

Per likelihood call on larger models (47–58 parameters, about 860 points in 9 series): 5.0–6.3 ms →
1.08–1.29 ms (4.6–5.1×).

Core efficiency of dynesty rose from 60–70 % to 75–80 % with `queue_mult: 4` and `pin_workers`, and
emcee from 58 % to 83 % once the autocorrelation report ran on workers.
The results stage takes the same time in both codes.

## Limitations and hazards

- **numba and fork.** numba uses the GNU OpenMP threading layer. Never run a parallel (prange) kernel
  in a process that later forks workers which use it. The drivers respect this (validation uses single
  calls, the vectorised emcee has no pool).
- **tinygp** is fast only on a GPU, and only for emcee and PyDE; dynesty and Nautilus keep PyORBIT 12's
  code for tinygp models.
- **`gpu: true` ran on a real GPU only for emcee and PyDE with the tinygp GP.** dynesty with `gpu: true`
  (one process, and the pool of `gpu_workers`) ran only with JAX on the CPU in place of the GPU, and only
  for the tinygp model: the GPU code of the S+LEAF models is CUDA and needs a card. Nautilus with
  `gpu: true` was not run; its driver has no GPU handling, here or in 12.0.7.
- **`fast_bounds`** works only with nautilus 1.0.6 and refuses other versions.
- **GPU results stage** prints "parallel ... failed, retrying serially" when the GPU is in
  exclusive-process mode; the serial retry works.
- **`tests_fast/`** was only run on one LSF cluster. It needs the python of an environment with
  unmodified PyORBIT 12 and a work folder with the test configurations: set `PYORBIT12_ENV_BIN`,
  `PYORBIT12_FAST_DEV` (and optionally `PYORBIT12_REF_TREE`) in the environment or in
  `tests_fast/env.local.sh` (see `tests_fast/env.sh`). The test configurations (`cfg/*.yaml`) are not in
  this repository yet.

## Things to improve

1. **Cover more models in the compiled path:** other photometry and transit models, celerite2 and other GP kernels,
   mass-parametrised RV models, parent and multi-planet models, dynamical models. Each would need its
   kernel plus the start-up validation.
2. **Nautilus bound building:** with the likelihood compiled, 77–82 % of a default Nautilus run is spent
   building bounds, and Nautilus uses 40–70 % of its cores. `fast_bounds` and `fast_trainer` help;
   porting them in a way that does not depend on nautilus internals (or upstreaming them to nautilus)
   would make them durable.
3. **Results stage:** profile `pyorbit_results`; it takes minutes for long GP chains and is unchanged.
4. **emcee saves:** on GPU fits about a quarter of the time is still serial work at each save (pickles,
   summaries).
5. **Evidence reliability:** with wide period priors, dynesty's ln Z scatters by about 2.4 between repeat
   fits (quoted error 0.26), because each run settles on its own mix of period solutions; at
   `nlive_mult: 40` it also reads about 1.4 too high on a 29-parameter GP model (it agrees with Nautilus
   at `nlive_mult: 160`). Unmodified PyORBIT behaves the same. Worth documenting, and maybe a warning.
6. **Benchmarks on 12.0.7:** the full-length benchmark fits were made on the 12.0.1-based tree. The
   likelihood is bit-identical, so the ratios should hold, but they have not been re-timed.
7. **Packaging and tests:** a tested `pip install`, the test configurations and data in the repository,
   and continuous integration.
8. **GPU:** keep the Keplerians and residuals on the CPU when only the GP needs the GPU (PyORBIT 12's
   `gpu: true` moves everything to the GPU, one walker at a time).
9. **A gradient-based sampler with flow-based evidence:** NUTS for the posterior and the learned harmonic
   mean ([harmonic](https://github.com/astro-informatics/harmonic), normalizing flow) for ln Z. A prototype
   exists outside this repository, still being validated:
   - it exports a configured PyORBIT model (parameters, priors, data, reference ln L at test points);
   - it re-implements the RV Keplerians, offsets, jitters and the S+LEAF multidimensional GP in JAX,
     agreeing with PyORBIT's likelihood to about 1e-12;
   - it runs NUTS with NumPyro and checks the harmonic ln Z against importance sampling and a bridge
     estimate with the same flow.

   It could be built in as a sampler (`pyorbit_run nuts`) once validated. Each supported model would need
   a differentiable JAX version, checked at start-up against PyORBIT the way `pyorbit/fast/` is.

## Commits

The changes after PyORBIT 12.0.1 (`7b943b4`), oldest first (documentation commits left out):

| Commit | Change |
|---|---|
| `ccb6641` | activation script, console-script wrappers, log-probability comparison tests |
| `da1963e` | emcee: run the number of steps asked for; `moves` option |
| `27a14e3` | dynesty: checkpoint interval, restore of both runs, one pool |
| `59d9e6d` | results: Gelman–Rubin trace in one pass, one scatter call, chunked GP predictions |
| `6745b40` | planets: starting points of e and omega |
| `f3c6927` | tests of the emcee, dynesty and results changes |
| `32f97b9` | dynesty: keep the call limit of the baseline run across a restore |
| `e432f9f` | `pyorbit.fast`: compiled log-prior and log-likelihood for RV + S+LEAF models |
| `39a6ae7` | emcee, PyDE: batch evaluation with the compiled likelihood on threads |
| `deac755` | dynesty: compiled likelihood in the workers, prior transform prepared once |
| `26bf74b` | dynesty: `queue_mult` and `pin_workers` |
| `d4fda61` | Nautilus: atomic checkpoints, clean stop, start-up checks, compiled likelihood in batches |
| `f72a9f9` | Nautilus: Gaussian prior on a parameter sampled in a non-linear space |
| `dab87b9` | Nautilus: optional `fast_bounds` and `fast_trainer` (nautilus 1.0.6) |
| `b22465d` | emcee: autocorrelation report on worker processes |
| `a82f4cf` | results: `pyorbit_results nautilus` runs to the end |
| `ac94427` | tests: autocorrelation workers after the compiled likelihood was used |
| `8948884` | tinygp: GP term of all walkers in one batched call |
| `4734ad7` | merge of the Nautilus and emcee work |
| `f932fa7` | emcee: fork the autocorrelation workers only when JAX has not computed |
| `86e67d8` | dynesty: pass sampler options from the YAML to dynesty |
| `60c056f` | Nautilus: `speculate` option |
| `d4efa71` | packaging: `pyorbit.fast` in the package list |
| `5e9d588` | tests: machine paths out of the tracked files |
| `6672b6c` | merge of PyORBIT main at `12f9cd5` (12.0.7 + 4 commits) |
| `1d2d6e8` | compiled path follows the rename `Tref` → `reference_time`; tests against a chosen reference |
| `1b6953b` | tests: dynesty with `gpu: true` and the pool of GPU workers, simulated on a CPU |
| `bebace3` | merge of PyORBIT main at `479e9f3` (one more commit, docstrings only) |



