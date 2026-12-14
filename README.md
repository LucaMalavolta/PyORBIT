# PyORBIT 12 fast

> **An unofficial, speed-focused fork of [PyORBIT](https://github.com/LucaMalavolta/PyORBIT) 12.0.1
> by Luca Malavolta.** It uses the same models and configuration files and gives the same results,
> several times faster. For what PyORBIT itself does, its documentation and support, see the
> [upstream project](https://github.com/LucaMalavolta/PyORBIT#readme) (links at the end of this page).

## In short

- **What it is:** PyORBIT 12.0.1 with a compiled likelihood (numba), all walkers evaluated in one
  batched call, and faster, restartable dynesty and Nautilus drivers.
- **How much faster:** full fits run 4.7–6.0× faster with emcee and dynesty on 8 CPU cores, up to
  5.8× faster with Nautilus, and 55–60× faster for an emcee fit with a tinygp GP on a GPU.
- **Same answers:** every run checks the compiled likelihood against PyORBIT's own Python code
  before using it, and falls back to the Python code for anything unsupported or different.
  Benchmark fits agree with unmodified PyORBIT 12 within sampling noise.
- **Drop-in:** existing configuration files run unchanged. The speed-ups for nested samplers are
  opt-in. A few upstream bugs are fixed, and those fixes change behaviour (listed in [FAST.md](FAST.md)).
- **Details:** [FAST.md](FAST.md) has every change, option, test, benchmark and known limitation.

## Where it comes from

- **Upstream:** [LucaMalavolta/PyORBIT](https://github.com/LucaMalavolta/PyORBIT), version 12.0.1,
  commit `7b943b4`, under the MIT licence (unchanged, copyright Luca Malavolta). The full upstream
  history is kept here, so the changes of this fork are exactly the commits after `7b943b4`.
  Upstream has moved on since (version 12.0.7 on 2026-12-11, 23 commits with bug fixes and
  documentation); those commits are not merged here yet.
- **Predecessor:** *PyORBIT-fast*, our optimised copy of PyORBIT 11. PyORBIT 12 rewrote most of the
  code, so the changes that had proven useful there were re-implemented and re-tested for
  PyORBIT 12, not patched in.
- **Authors:** changes by [jinglinzhao](https://github.com/jinglinzhao), written with the help of
  Claude Code (Anthropic's AI coding assistant), as the commit trailers record. Each change was
  checked against unmodified PyORBIT 12 by the scripts in `tests_fast/` and by full-length
  benchmark fits.
- **Citing:** this fork adds speed and fixes, not new science. If you use it, cite PyORBIT as upstream
  asks: [Malavolta et al. (2016)](https://ui.adsabs.harvard.edu/abs/2016A%26A...588A.118M/abstract)
  and [Malavolta et al. (2018)](https://ui.adsabs.harvard.edu/abs/2018AJ....155..107M/abstract).

## What changed

| Area | Change | Default |
|---|---|---|
| Likelihood | `pyorbit/fast/`: one numba kernel computes the log-prior and log-likelihood of RV Keplerian models with offsets, jitters and the multidimensional S+LEAF GP. It is built and validated at the start of every run; unsupported models keep the Python code. | on (`PYORBIT_FAST=0` turns it off) |
| emcee, PyDE | All walkers of a step are evaluated in one multi-threaded call instead of a pool of processes. The autocorrelation report of each save runs on worker processes. The run has exactly `nsteps` steps. New `moves` option. | on |
| dynesty | Compiled likelihood in the workers; the prior transform is prepared once; one pool for both runs; checkpoints every 900 s; restart of either run with the call limit kept. Options `queue_mult` and `pin_workers`; `slices`, `walks`, `bootstrap`, `enlarge` and related settings are passed on to dynesty. | as upstream, except checkpointing |
| Nautilus | Compiled likelihood in batches; atomic checkpoints; clean stop on SIGUSR2/SIGTERM/SIGINT; `seed`; other nautilus settings passed on; Gaussian priors on log-sampled parameters (upstream stops). Optional `fast_bounds`, `fast_trainer`, `speculate`. | speed-ups off |
| tinygp | The GP term of all walkers is computed in one batched JAX call (emcee and PyDE). | automatic with `gpu: true` |
| Results | `pyorbit_results nautilus` runs to the end (it crashes in 12.0.1); Gelman–Rubin trace in one pass; the last point of chunked GP predictions is no longer dropped. | on |
| Small fixes | `starts:` values of e and omega are converted correctly. | on |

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
  The fit in the table went from 2.33 h to 1.22 h with the compiled likelihood and these two fixes,
  then to 0.40 h with both options.
- **Batching on the GPU (tinygp).** With `gpu: true` PyORBIT 12 evaluates one walker at a time on
  the GPU, including the Keplerians and residuals. Each call launches many tiny GPU operations:
  9.3 ms per call, of which the GP itself was 0.9 ms. Now the Keplerians and residuals run in the
  compiled CPU kernel, and one batched JAX call computes the GP term of all walkers at once (about
  0.13 ms per walker). One emcee step of 232 walkers went from 1.6 s to 0.02 s.
- **Changes made for reliability, not speed.** Long fits on a batch cluster get stopped at run-time
  limits, so dynesty and Nautilus now stop cleanly on the cluster's signals, write checkpoints
  atomically and continue exactly where they stopped. The fixed bugs (in [FAST.md](FAST.md)) made
  fits crash, run more steps than asked, or start from wrong values.

## Measured speed

Same configuration files, same hardware (8 cores of an Intel Xeon E5-2650 v4 node, Nautilus on
5 cores), simulated RV and activity-indicator data:

| Fit | PyORBIT 12.0.1 | This fork | Speed-up |
|---|---|---|---|
| emcee, 2 planets + S+LEAF GP, 200,000 steps | 6.91 h | 1.30 h | 5.3× |
| emcee, 3 planets + S+LEAF GP, 200,000 steps | 7.45 h | 1.38 h | 5.4× |
| dynesty, 2 planets + S+LEAF GP (both runs) | 8.23 h | 1.38 h | 6.0× |
| dynesty, 3 planets + S+LEAF GP (both runs) | 11.10 h | 2.34 h | 4.7× (5.4× per call) |
| Nautilus, 2 planets + S+LEAF GP, same seed | 2.33 h | 1.22 h / 1.05 h / 0.40 h | 1.9× / 2.2× / 5.8× |
| emcee, 2 planets + tinygp GP, one V100 GPU | 92.6 h | 1.5–1.7 h | 55–60× |

The three Nautilus numbers are default settings, `fast_bounds`, and `fast_bounds` with the float32
trainer. With the same seed, the first two give a run identical to unmodified PyORBIT 12's.

## How to use it

With a working PyORBIT 12 environment active:

```bash
git clone https://github.com/jinglinzhao/PyORBIT_v12-fast.git
source PyORBIT_v12-fast/activate.sh
pyorbit_run emcee your_config.yaml
```

`activate.sh` puts this tree first on `PYTHONPATH` and its `bin/` wrappers first on `PATH`. Nothing
in the environment is changed; open a new shell to go back. Tested with Python 3.14, numba 0.68.1,
dynesty 3.2.0, nautilus-sampler 1.0.6, spleaf 2.1.20, emcee 3.1.6, jax 0.12.1 and tinygp 0.3.1.

## Things to improve

- **More models in the compiled path.** Today it covers RV Keplerians with the S+LEAF multidimensional
  GP. Photometry and transits, other GP kernels, dynamical models and mass-parametrised RV models
  still use the Python code.
- **Nautilus' own work.** With the likelihood compiled, most of a Nautilus run is spent building its
  bounds, and Nautilus uses only 40–70 % of its cores. `fast_bounds` depends on nautilus 1.0.6
  internals and refuses other versions.
- **The results stage** (`pyorbit_results`) is not faster yet and has not been profiled.
- **dynesty evidence.** With wide period priors, ln Z of repeat fits scatters by about 2.4 (quoted
  error 0.26). At `nlive_mult: 40` it reads about 1.4 too high on a 29-parameter GP model. This
  happens in upstream PyORBIT 12 too. Compare models with repeat fits, more live points, or Nautilus.
- **A gradient-based sampler with flow-based evidence.** A prototype outside this repository exports a
  PyORBIT model into JAX (RV Keplerians with the S+LEAF multidimensional GP; likelihood equal to
  PyORBIT's to about 1e-12). It samples the posterior with NUTS (NumPyro) and computes the evidence
  with [harmonic](https://github.com/astro-informatics/harmonic) (learned harmonic mean with a
  normalizing flow), cross-checked by importance and bridge sampling. It is still being validated.
  Building it into PyORBIT as a sampler would need a JAX version of each supported model.
- **Keeping up with upstream.** Merge newer upstream commits, and offer the bug fixes upstream as
  pull requests.
- **Portability.** The scripts in `tests_fast/` need a few machine paths (set in the environment or in
  `tests_fast/env.local.sh`, see `tests_fast/env.sh`) and were only run on one LSF cluster; there is no
  continuous integration, and `pip install` of this tree is untested.

See [FAST.md](FAST.md) for the full list.

## PyORBIT itself

- [Upstream repository and README](https://github.com/LucaMalavolta/PyORBIT#readme)
- [PyORBIT 12 documentation](https://pyorbit.readthedocs.io/)
- [PyORBIT examples](https://github.com/LucaMalavolta/PyORBIT_examples)
