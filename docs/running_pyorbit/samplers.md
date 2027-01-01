(samplers)=

# Samplers

PyORBIT supports ensemble Markov chain Monte Carlo (MCMC) and nested sampling.
See {ref}`mcmc_nested_caveats` for how each method handles priors and sampling
coordinates.

After sampling, emcee, dynesty, UltraNest, and Nautilus report the elapsed
wall-clock time in seconds. When you resume from a checkpoint, the message
reports the sampling time for the current invocation.

## PyDE + emcee

[PyDE](https://github.com/hpparvi/PyDE) uses differential evolution to find
an initial population of walkers. [emcee](https://emcee.readthedocs.io/en/stable/)
then samples the posterior. Both emcee commands use a saved chain first.
For a fresh chain, PyORBIT looks for a saved PyDE population, a starting point
from `optimize`, or `starts` in the YAML file, in that order. When none is
available, PyORBIT runs PyDE.

| Command keyword | Purpose |
| --- | --- |
| **emcee** | Initialize and sample on a single machine. PyORBIT can evaluate walkers as a batch, in a pool of local processes, or serially. |
| **emcee_mpi** | Initialize and sample using MPI ranks on CPUs. |
| **pyde** | Run only the initialization and save the population for a subsequent emcee run. |
| **optimize** | Use SciPy to save a starting point that emcee can use to initialize its walkers. |

### Run an analysis

```bash
pyorbit_run emcee configuration_file.yaml
pyorbit_results emcee configuration_file.yaml
```

To run PyDE separately, use `pyorbit_run pyde configuration_file.yaml`. Use the
same output name when launching emcee and set `npop_mult` to the same value in
`solver.pyde` and `solver.emcee` so both stages agree on the number of walkers.

For MPI, install a compatible MPI runtime and `mpi4py` in the environment that
runs PyORBIT. The MPI driver uses `schwimmbad`. Launch at least two ranks. One
rank manages the sampler and writes the checkpoints. The remaining ranks
evaluate walker positions.

```bash
mpiexec -n 4 pyorbit_run emcee_mpi configuration_file.yaml
pyorbit_results emcee_mpi configuration_file.yaml
```

MPI enables `parameters.safe_reload` automatically. Repeat the MPI launch
command after PyDE finishes and after each intermediate checkpoint, until
PyORBIT prints `emcee completed`. Run `pyorbit_results` as a single process.

### Configure PyDE and emcee

This is an example of the sampler settings in a YAML file. Choose chain and
burn-in lengths based on convergence diagnostics for your model.

```yaml
parameters:
  cpu_threads: 4
  safe_reload: false
  progress_bar: true
solver:
  recenter_bounds: true
  pyde:
    ngen: 100000
    npop_mult: 4
  emcee:
    nsteps: 20000
    nsave: 5000
    nburn: 5000
    thin: 10
    npop_mult: 4
    moves:
      de: 0.8
      de_snooker: 0.2
```

#### PyDE options

| Option | Default | Effect |
| --- | --- | --- |
| `ngen` | `100000` | Number of differential evolution generations. |
| `npop_mult` | `4` | Population size per free parameter for standalone `pyde`, rounded up to an even total. PyDE launched by emcee uses `solver.emcee.npop_mult`. |
| `use_threading_pool` | `true` | Enable a local pool of processes when PyDE uses scalar CPU evaluations. |

#### emcee options

| Option | Default | Effect |
| --- | --- | --- |
| `nsteps` | Required | Target number of steps per walker, including burn-in. |
| `nsave` | `0` | Interval between checkpoints in steps per walker. Zero saves at the end of sampling. |
| `nburn` | `0` | Discard this many steps per walker when summarizing the chain. For a checkpoint too short for the requested burn-in, PyORBIT uses one quarter of the available samples. |
| `thin` | `1` | Store every `thin`-th step of each walker. |
| `npop_mult` | `4` | Multiply by the number of free parameters and round up to an even total to obtain the number of walkers. |
| `moves` | `stretch` | Specify one move name or a mapping of move names to relative weights. Available names are `stretch`, `de` (`differential_evolution`), `de_snooker`, and `walk`. |
| `starts_relative_dispersion` | `true` | When initializing from `starts` or `optimize`, scatter finite starting values by a Gaussian standard deviation of `0.0001 × abs(start)`. At zero, or when the option is false, use a standard deviation of `0.0001` in sampling coordinates. Draw unspecified coordinates uniformly within their bounds. |
| `use_threading_pool` | `true` | Enable a local pool of processes for scalar CPU evaluations. |
| `progress_bar` | `true` | Show the emcee progress bar when `parameters.progress_bar` is also true. |
| `exact_nsteps` | `true` | Round the target up to a multiple of `thin`. Align intermediate chunks to `thin` and shorten the final chunk to reach that target. With checkpointing enabled, setting this to `false` runs full `nsave` chunks, which can overshoot `nsteps`. Use multiples of `thin` for `nsteps` and `nsave` with this setting so saved samples count steps consistently across launches. |

`solver.mcmc` and `solver.affine` are historical aliases for `solver.emcee`.
Use one of these sections per configuration. `multirun` and `multirun_iter`
are obsolete and print a warning when supplied.

The following options also go under `solver.emcee` and apply to both
`emcee` and `emcee_mpi`. [emcee sampler API](https://emcee.readthedocs.io/en/stable/user/sampler/).

| Option | Default | Effect |
| --- | --- | --- |
| `move_options` | Native move defaults | Map each selected move name to constructor options. For example, set `stretch: {a: 1.8}` or `de: {sigma: 0.00001}`. |
| `blobs_dtype` | Inferred by emcee | NumPy dtype of the saved log-prior values, such as `float32`. |
| `parameter_names` | Unnamed array | A list in sampling order or a mapping of names to parameter indices. A mapping can group several indices under one name. This uses per-walker likelihood evaluation. |
| `seed` | Random | Seed for emcee proposals on a fresh chain. PyDE initialization and the random state in an existing emcee checkpoint follow their own workflows. |
| `tune` | `false` | Let the selected moves use their native tuning hook. |
| `skip_initial_state_check` | PyORBIT initialization policy | Override emcee's initial walker check. With `null`, PyORBIT skips the check for populations built around user-defined or optimized starts. |
| `progress_kwargs` | emcee defaults | Keyword arguments for the progress bar, such as `desc` or `leave`. The existing `progress_bar` key controls whether the bar appears. |
| `thin_by` | Existing `thin` behavior | Use emcee's native thinning argument while keeping `nsteps` and `nsave` in proposal steps. If both thinning keys are set, give them the same value. With `exact_nsteps: false`, each chunk must be a multiple of `thin_by`. |
| `store` | `true` | Store the chain. For a diagnostic run without a saved chain, use `store: false`, `nsave: 0` and a fresh output name. |

The `gaussian` and `kde` moves are also available. Set
`move_options.gaussian.cov` for a Gaussian proposal. Use `RedBlueMove`
parameters such as `nsplits` in `move_options` for moves that inherit
from it. [emcee move constructors](https://emcee.readthedocs.io/en/stable/user/moves/)

#### Model and execution options

| Option | Default | Effect |
| --- | --- | --- |
| `solver.recenter_bounds` | `true` | After PyDE, recenter the bounds of circular parameters on the population median and repair walkers outside the resulting bounds. |
| `solver.include_priors` | `true` | Include the log-prior in the objective for PyDE and emcee. The settings under `solver.pyde` and `solver.emcee` also apply to the shared model, with the emcee setting taking precedence if both are present. Set `solver.include_priors` to specify the value for the workflow. Hard bounds still apply when sampling with the likelihood alone. |
| `solver.shutdown_jitter` | `false` | Remove fitted dataset jitter terms. PyDE and emcee share the same model dimensions, so enabling this for either stage disables the terms for both. |
| `parameters.cpu_threads` | Available CPUs for `emcee`, `1` for `pyde` | Set the local process count or the number of threads for supported batch evaluations. With `emcee_mpi`, the MPI launcher sets the number of ranks. |
| `parameters.mp_method` | `fork` | Select the multiprocessing start method. The local process pools in the combined PyDE + emcee run require `fork`. |
| `parameters.safe_reload` | `false` for `emcee`, `true` for `emcee_mpi` | Exit after saving a new PyDE population or an intermediate emcee checkpoint. The next invocation loads the saved state. |
| `parameters.fast_vectorize` | `true` | Enable batch evaluation for `emcee` and its PyDE stage when PyORBIT-fast supports the model. In this mode, both stages use threads for the batch and bypass their local process pools. See {ref}`tinygp_caveats` for tinygp-specific settings. |

Older emcee runs could include priors even with `include_priors: false`.
When PyORBIT resumes one of these chains, it keeps the original target
density. Use a fresh output name to run with the likelihood alone.

### Checkpoints and output

Both emcee commands use the same directories for a given output name.

| Directory | Contents |
| --- | --- |
| `<output>/pyde/` | Initial walker population, parameter mapping, boundaries, and model container. With `recenter_bounds: true`, files with the `orig_` prefix contain the original PyDE population and bounds. |
| `<output>/emcee/` | Chain, walker state, log probabilities, and log-prior contributions. |
| `<output>/emcee_plot/` | Files generated by `pyorbit_results emcee` or `pyorbit_results emcee_mpi`. |

Relaunch with the same output name to resume. You can increase `nsteps`
or change `nsave` and `nburn` when reloading. The saved chain keeps its
thinning factor, number of walkers, sampling moves, and target density.
Use a new output name to change the model, prior treatment, or sampler
configuration for a fresh chain.

## dynesty

[dynesty](https://dynesty.readthedocs.io/en/stable/) estimates the model
evidence and produces weighted posterior samples. PyORBIT uses the same prior
transform for both sampling modes. See {ref}`parameter_defaults` for prior
definitions and joint Gaussian priors.

| Command keyword | Purpose |
| --- | --- |
| **dynesty** | Run dynamic nested sampling. After an initial run, dynesty can add batches of live points where they improve the posterior or evidence estimate. |
| **dynesty_static** | Run static nested sampling with a fixed number of live points. |
| **dynesty_dryrun** | Build the model and validate the dynamic sampler setup from the current YAML file. Print a model summary at the prior transform of the unit-cube midpoint, without starting nested sampling or writing output files. This command also works with an output name that already has results. |

```bash
pyorbit_run dynesty_dryrun configuration_file.yaml
pyorbit_run dynesty configuration_file.yaml
pyorbit_results dynesty configuration_file.yaml
```

For a static run, use `dynesty_static` in both the run and results commands.
For plots provided by dynesty, pass `-ddp` to `pyorbit_results`.

#### Live points, proposals, and stopping

Set these options under `solver.nested_sampling`. This example uses the same
settings for dynamic and static sampling.

```yaml
parameters:
  cpu_threads: 4
solver:
  nested_sampling:
    nlive: 500
    bound: multi
    sample: rwalk
    walks: 25
    dlogz: 0.1
    checkpoint_every: 900
```

| Option | Default | Effect |
| --- | --- | --- |
| `nlive` or `nlive_mult` | One required | `nlive` sets the initial live point count for dynamic sampling and the fixed count for static sampling. `nlive_mult` takes precedence and multiplies the number of free parameters. |
| `bound` | `multi` | Bounding method used to propose points. For example, `single` uses one ellipsoid and `multi` can use multiple ellipsoids. |
| `sample` | `auto` | Proposal method. For example, `rwalk` uses random walks and `rslice` uses random-direction slice sampling. |
| `walks`, `slices`, `facc` | dynesty defaults | Random-walk steps, slice count, and target random-walk acceptance fraction. Set options that apply to the selected proposal method. |
| `bootstrap`, `enlarge`, `update_interval`, `first_update` | dynesty defaults | Options for bounding volumes and their update schedule. `first_update` is a mapping with `min_ncall` and `min_eff` keys. |
| `dlogz` | `0.01` | Evidence stopping threshold for the whole static run or for the initial stage of a dynamic run. |
| `maxcall` | No PyORBIT limit | Approximate budget for likelihood calls per run. Dynesty may exceed this budget while initializing live points or completing a proposal. A run that stops at the limit can still produce results before convergence. |
| `pfrac` | `0.0` | Dynamic only. Weight given to posterior accuracy relative to evidence accuracy when allocating additional batches. Use `0` for evidence, `1` for posterior, or a value between them for a mix. A value outside `[0, 1]` runs two separate dynamic fits. |
| `use_default` or `default` | `false` | Use dynesty's own evidence stopping threshold and, for dynamic sampling, its default allocation weight of `0.8`. Other constructor options and `maxcall` still apply. |
| `shutdown_jitter` | `false` | Remove fitted dataset jitter terms before setting up the model. |
| `ordered_planets` | Empty mapping | Map planet names to zero-based indices to enforce increasing orbital periods in that order. |
| `include_priors` | `false` | Keep the default for standard nested sampling. The prior transform still applies. Setting this to `true` adds model prior terms to the likelihood and changes the target density. |

The following native controls also go under `solver.nested_sampling`.
`dlogz` remains the PyORBIT key for the dynamic baseline threshold
`dlogz_init`. [dynesty 3.2 API](https://dynesty.readthedocs.io/en/v3.2.0/api.html)

| Mode | Options | Default or effect |
| --- | --- | --- |
| Both | `periodic`, `reflective` | Lists of zero-based sampling-coordinate indices. The default is no wrapped or reflected indices. |
| Both | `ncdim` | Number of clustered dimensions. The default is all dimensions. |
| Both | `rstate` | Integer seed for dynesty's NumPy random generator. The default is an unseeded run. |
| Both | `live_points` | Provide `[unit_cube, transformed, log_likelihood]` for initial live points. Use values from the current transform and likelihood. The default is to draw the live points from the model prior. |
| Both | `maxiter` | Iteration limit. The default is unlimited. |
| Both | `save_bounds`, `print_progress` | Save bound history and show progress. Both default to `true`. |
| Both | `print_func` | Use `plain` for text status or `null` for dynesty's default formatter. |
| Both | `save_evaluation_history`, `history_filename` | Opt in to HDF5 history with `save_evaluation_history: true`. The default filename is derived from the checkpoint. Place relative filenames under the sampler output directory. |
| Static | `logl_max`, `add_live` | Stop at a maximum log-likelihood and append the remaining live points. The defaults are infinity and `true`. |
| Dynamic | `nlive_init`, `nlive_batch` | Set the baseline and batch live-point counts. The default for each is the sampler's live-point count. |
| Dynamic | `maxiter_init`, `maxcall_init`, `maxiter_batch`, `maxcall_batch` | Set per-phase iteration and likelihood-call budgets. The defaults are unlimited, subject to the overall limits. |
| Dynamic | `logl_max_init` | Baseline log-likelihood ceiling. The default is infinity. |
| Dynamic | `maxbatch`, `n_effective` | Limit the number of additional batches or set a target effective sample size. The defaults are dynesty's automatic settings. |
| Dynamic | `wt_kwargs`, `stop_kwargs`, `use_stop` | Configure the built-in weighting and stopping functions. Use the existing `pfrac` key for the posterior weight. `use_stop` defaults to `true`. |

#### Workers and checkpoints

| Option | Default | Effect |
| --- | --- | --- |
| `solver.nested_sampling.use_threading_pool` | `true` | Enable a pool of local CPU processes. Set to `false` for serial CPU evaluation. |
| `parameters.cpu_threads` | Available CPUs | Number of CPU workers when the pool is enabled. |
| `parameters.mp_method` | `fork` | Multiprocessing start method for the CPU pool. |
| `solver.nested_sampling.queue_mult` | `1` | Multiply the CPU proposal queue size by the worker count. PyORBIT caps the increase according to the worker count and live point count. |
| `solver.nested_sampling.pin_workers` | `false` | Bind workers to distinct physical cores when the Linux job is restricted to enough cores. |
| `solver.nested_sampling.queue_size` | Calculated from the CPU pool | Set the CPU proposal queue size directly. Overrides `queue_mult` for this pool. |
| `solver.nested_sampling.use_pool` | `prior_transform: false`, other dynesty defaults | Mapping of stages to booleans. Use `prior_transform`, `loglikelihood`, `propose_point`, `update_bound` or `stop_function`. |
| `solver.nested_sampling.checkpoint_every` | `900` | Time between checkpoints, in seconds. A value of `0` enables checkpointing at every opportunity. |

The CPU queue and affinity options apply to the local process pool. See
{ref}`gpu_usage` for GPU configuration.

| Directory | Contents |
| --- | --- |
| `<output>/dynesty/` | Dynamic model, checkpoint, and results. A double run stores the evidence-focused results in `results_maxevidence.p` and the posterior-focused results in `results.p`. |
| `<output>/dynesty_static/` | Static model, checkpoint, and results. |
| `<output>/dynesty_plot/` and `<output>/dynesty_static_plot/` | Files produced by the corresponding `pyorbit_results` command. |

Relaunch the same command with the same model and output name to resume an
interrupted run. The checkpoint keeps its sampler constructor settings.
PyORBIT reapplies the current call budget, stopping threshold, checkpoint
interval, and CPU pool settings. A completed run keeps its saved results and
removes its checkpoints. Use a new output name to start a fresh run.

## UltraNest

[UltraNest](https://johannesbuchner.github.io/UltraNest/) uses reactive nested
sampling to estimate model evidence and draw weighted posterior samples. The
two commands share the same model, likelihood and prior transform, and use
different methods to propose replacements for the live points.

| Command keyword | Proposals |
| --- | --- |
| **ultranest** | Draw candidates from the sampling regions constructed by UltraNest. |
| **ultranest_stepsampler** | Use UltraNest's slice sampler, with a mixture of differential and region-oriented directions. |

```bash
pyorbit_run ultranest configuration_file.yaml
pyorbit_results ultranest configuration_file.yaml
```

For slice proposals, use `ultranest_stepsampler` in both commands. The
commands write to `<output>/ultranest/` and
`<output>/ultranest_stepsampler/` respectively. UltraNest stores evaluated
points in `results/points.hdf5` and writes the posterior and evidence summary
to `chains/` and `info/`. `pyorbit_results` copies the native diagnostic
plots to the results directory in PDF format. Relaunch with the same model and
output name to resume. Use another output name when changing the model or
priors.

Older PyORBIT versions stored both variants under `<output>/ultranest/`.
`pyorbit_results ultranest_stepsampler` can read this location when the
dedicated step sampler directory is absent.

### Run on multiple CPU cores in WSL

Install `mpi4py` and the matching MPI implementation inside the Conda
environment used to run PyORBIT. Here is a setup with MPICH. [mpi4py installation guide](https://mpi4py.readthedocs.io/en/stable/install.html)

```bash
conda activate pyorbit
python -m pip install mpi4py mpich

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

mpiexec -n 4 python -c 'from mpi4py import MPI; c = MPI.COMM_WORLD; print(c.rank, c.size)'
```

The check should print ranks `0` through `3`, each with a size of `4`.
If it prints `0 1` repeatedly, check that `mpiexec` and Python come from
the same active environment and that `mpi4py` uses the same MPI
implementation. [UltraNest MPI diagnostics](https://johannesbuchner.github.io/UltraNest/debugging.html)

```bash
mpiexec -n 4 pyorbit_run ultranest configuration_file.yaml
pyorbit_results ultranest configuration_file.yaml
```

The same launch works with `ultranest_stepsampler`. UltraNest distributes
likelihood evaluations across the ranks and rank zero writes to the shared
output directory. Choose the rank count with `mpiexec -n`. Run
`pyorbit_results` once from the shell. MPI communication adds overhead,
so measure the runtime on your model, especially when likelihood evaluations
are cheap. [UltraNest parallelisation](https://johannesbuchner.github.io/UltraNest/performance.html#parallelisation)

### Configure the run

Set these options under `solver.nested_sampling`.

| Option | Default | Effect |
| --- | --- | --- |
| `nlive` or `nlive_mult` | `nlive: 500` | Minimum live point count. `nlive_mult` takes precedence and multiplies the number of free parameters. |
| `desired_accuracy` | `0.5` | Target uncertainty on log evidence, passed to UltraNest as `dlogz`. |
| `min_ess` | `400` | Target effective posterior sample size. |
| `improvement_loops` | `3` | Maximum number of additional improvement loops. Set to `0` to stop after the initial pass. |
| `frac_remain` | `0.01` | Target fraction of evidence left in the live points at termination. |
| `max_ncalls`, `max_iters` | No limit | Limit likelihood calls or iterations for a diagnostic run. A proposal batch can take the likelihood call count past the requested limit. Check convergence before reporting the evidence. |
| `cluster_num_live_points` | `40` | Minimum live point count per identified cluster. |
| `update_interval_volume_fraction`, `update_interval_ncall` | `0.8`, automatic | Sampling-region update thresholds for the prior volume and likelihood calls. `update_interval_iter_fraction` is accepted as an alias for the volume fraction. |
| `num_bootstraps` | `30` | Number of region and evidence bootstrap replicates. |
| `draw_multiple`, `ndraw_min`, `ndraw_max` | `true`, `128`, `65536` | Control batch sizes for proposals from the sampling region. |
| `show_status` | `parameters.progress_bar`, or `true` | Show live sampling status. |
| `shutdown_jitter` | `false` | Remove fitted dataset jitter terms. |
| `ordered_planets` | Empty mapping | Map planet names to zero-based indices to enforce increasing orbital periods. |
| `include_priors` | `false` | The prior transform applies in all cases. With `true`, additional model prior terms enter the likelihood and change the target density. |

These native options also go under `solver.nested_sampling`.
[UltraNest ReactiveNestedSampler API](https://johannesbuchner.github.io/UltraNest/ultranest.html#ultranest.integrator.ReactiveNestedSampler)

| Option | Default | Effect |
| --- | --- | --- |
| `wrapped_params` | None | Boolean mask in sampling-coordinate order for wrapped dimensions. |
| `num_test_samples` | `2` | Number of points used to check the likelihood and transform on startup. |
| `vectorized` | `false` | Pass batches to PyORBIT's transform and likelihood interface. This lets UltraNest apply its `draw_multiple` batch settings. |
| `storage_backend` | `hdf5` | Use an `hdf5`, `tsv` or `csv` point store. Preserve the format when resuming an existing run. |
| `resume`, `warmstart_max_tau` | `true`, `-1` | Use normal resume by default. For native `resume-similar`, run serially with HDF5 and set an explicit tolerance between zero and one. Use a new `output` name for a fresh run. |
| `dKL`, `Lepsilon` | `0.5`, `0.001` | Posterior-information uncertainty target and likelihood plateau tolerance. |
| `log_interval`, `viz_callback` | Automatic, `auto` | Control live logging. Set `viz_callback: false` to disable live visualization. `show_status: false` also disables visualization when the callback setting is omitted. |
| `region_class` | `MLFriends` | Select `MLFriends`, `RobustEllipsoidRegion` or `SimpleRegion`. |
| `insertion_test_zscore_threshold`, `insertion_test_window` | `4`, `10` | Configure the insertion-order convergence diagnostic. |
| `widen_before_initial_plateau_num_warn`, `widen_before_initial_plateau_num_max` | `10000`, `50000` | Warning threshold and maximum live-point widening at an initial likelihood plateau. |

### Choose slice steps

`ultranest_stepsampler` starts with `nsteps = 2 * ndim`, where `ndim`
is the number of free parameters. You can set `nsteps` explicitly under
`solver.nested_sampling`. `adaptive_nsteps` defaults to `false`. If
you enable an UltraNest adaptation strategy such as `move-distance`,
`max_nsteps` limits the adapted count and defaults to `1000`.

On the five-parameter HD 189733 RV quickstart with narrowed test priors,
region proposals used 4,571 likelihood calls. Slice proposals with 24 steps
used 75,620 calls. The log evidence estimates agreed within their combined
reported uncertainties.

Additional slice options use the same YAML section.

| Option | Default | Effect |
| --- | --- | --- |
| `scale` | `1.0` | Initial scale of slice proposals. |
| `check_nsteps` | `move-distance` | Diagnostic for distances covered by the slice steps. |
| `region_filter` | `false` | Filter proposals with the sampling region. |
| `generate_direction` | `generate_mixture_random_direction` | Name of a built-in UltraNest slice direction, such as `generate_random_direction` or `generate_region_random_direction`. |
| `starting_point_selector` | `select_random_livepoint` | Use random live points or configure island selection with `island_size` and optional `exchange_probability`. |
| `log` | `false` | Write slice diagnostics to `slice_steps.txt` in the run directory. |

Slice sampling can help when the valid parameter region is narrow and curved.
In a ten-dimensional synthetic test in WSL with the same likelihood-call
budget of about 380,000, slice sampling gave a log evidence of −31.23 and
882 effective samples. Region proposals gave −37.07 and one effective sample.
The reference log evidence was −31.54. At fourteen dimensions both methods hit
the budget before matching the reference within their reported uncertainty.

For a new model, compare the evidence, effective sample size and likelihood
calls. Repeat with twice the slice step count and check that the evidence and
posterior estimates agree before relying on the result.
[UltraNest step sampler diagnostics](https://johannesbuchner.github.io/UltraNest/debugging.html#debugging-step-sampler-quality)

## Nautilus

[Nautilus](https://nautilus-sampler.readthedocs.io/en/stable/) uses importance
nested sampling with bounds learned from the evaluated points. It estimates
the model evidence and produces weighted posterior samples. PyORBIT passes
the model priors to Nautilus in sampling coordinates.

```bash
pyorbit_run nautilus configuration_file.yaml
pyorbit_results nautilus configuration_file.yaml
```

### Run on multiple CPU cores in WSL

Launch one `pyorbit_run` command. `parameters.cpu_threads` sets the size
of the local pool when `solver.nested_sampling.use_threading_pool` is true.
For example, the following configuration sends individual likelihood
evaluations to four worker processes.

```yaml
parameters:
  cpu_threads: 4
  mp_method: fork
  fast_vectorize: false
solver:
  nested_sampling:
    nlive: 500
    use_threading_pool: true
    seed: 4201
    nautilus_options:
      f_live: 0.01
      n_eff: 10000
```

```bash
conda activate pyorbit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
pyorbit_run nautilus configuration_file.yaml
```

The log reports the worker start method and `point by point through the pool
of 4 processes` for this configuration. `fork` is the WSL default.
`spawn` and `forkserver` also work for the CPU RV quickstart. When calling
PyORBIT from a Python script using either of these start methods, put the
call under `if __name__ == "__main__"`. [Nautilus multiprocessing guide](https://nautilus-sampler.readthedocs.io/en/stable/guides/parallelization.html)

With `fast_vectorize: true`, the default, PyORBIT uses a compiled batch
likelihood when the model supports it. In this mode, likelihood evaluations
use threads in the main process. The local process pool handles Nautilus work
such as neural network training. Set `use_threading_pool: false` for serial
execution. See {ref}`code_speed_up` for the compiled likelihood.

### Configure Nautilus

Set these options under `solver.nested_sampling`.

| Option | Default | Effect |
| --- | --- | --- |
| `nlive` or `nlive_mult` | One required | Number of live points. `nlive_mult` takes precedence and multiplies the number of free parameters. |
| `nautilus_nlive_multiplier` | `1` | Multiply the live point count obtained from either option. |
| `n_networks` | `4` | Number of neural networks trained for a bound. |
| `discard_exploration` | `true` | Exclude exploration samples from the estimates once the exploration phase ends. A run capped during exploration can still report interim estimates. |
| `equal_weight_boost` | `2` | Control resampling of the saved equal-weight posterior. |
| `seed` | Random | Seed for a fresh run. The checkpoint stores the random generator state for a resumed run. Keep the sampling options, batch size and pool size fixed for reproducibility. |
| `checkpoint_every` | `60` | Requested checkpoint interval in seconds. PyORBIT may extend the interval when writes take a significant fraction of the interval. |
| `status_every` | `1` | Minimum time in seconds between transient status updates. Use `0` to print every status update. |
| `shutdown_jitter` | `false` | Remove fitted dataset jitter terms. |
| `ordered_planets` | Empty mapping | Map planet names to zero-based indices to enforce increasing orbital periods. |
| `include_priors` | `false` | The prior transform applies in all cases. With `true`, additional model prior terms enter the likelihood and change the target density. |

Put the following options inside `solver.nested_sampling.nautilus_options`.

| Option | Effect |
| --- | --- |
| `f_live` | Fraction of the evidence in the live set at which exploration ends. The default is `0.01`. |
| `n_eff`, `n_shell` | Minimum effective sample size and minimum sample count per shell. The defaults are `10000` and `1`. |
| `n_like_max` | Likelihood-call budget. Nautilus checks the limit between batches. The run can return interim results with `success: False`. |
| `periodic` | Zero-based indices of periodic sampling coordinates. The default is no periodic parameters. |
| `timeout` | Time budget in seconds. The default is unlimited. |
| `verbose` | Show Nautilus live progress. The PyORBIT default is `true`. |
| `n_batch` | Calls per batch. Choose a multiple of the number of workers when evaluating the likelihood in a process pool. The default is the smallest multiple of the pool size greater than or equal to 100. |
| `n_update`, `n_like_new_bound` | Control the cadence of new bounds. |
| `enlarge_per_dim`, `n_points_min`, `split_threshold` | Control the enlargement and subdivision of bounds. |
| `neural_network_kwargs` | Keyword arguments for the neural network trainer, such as `hidden_layer_sizes`. |
| `fast_bounds` | Enable the optimized bound-building routines. Defaults to `false`. |
| `fast_trainer` | Use the compiled network trainer in `float32` or `float64`. Defaults to `false`. Rounding can change the sampling sequence. |
| `speculate` | With `fast_bounds: true` and a process pool, use `true` or `auto` to start network training during the first split attempt. Defaults to `false`. |

The [Nautilus API reference](https://nautilus-sampler.readthedocs.io/en/stable/api_high.html)
describes the sampler defaults in detail.

### Checkpoints and output

Nautilus stores its model and `checkpoint.hdf5` in `<output>/nautilus/`.
It also writes `sample.hdf5` and `results.p` at the end of the run.
`pyorbit_results nautilus` reads the saved results and writes to
`<output>/nautilus_plot/`.

Relaunch with the same model and output name to resume from the checkpoint.
If a run finished at its likelihood-call limit, increase `n_like_max`
above the number of calls already recorded and relaunch. PyORBIT keeps the
existing results available until the resumed run writes its new results.
You can change the local pool settings when resuming. Use a fresh output name
when changing the model or priors.

## Options supplied by PyORBIT

The YAML model supplies the native likelihood and prior callbacks and the
number of free parameters. These interfaces are managed by the PyORBIT drivers.

| Sampler | Native API arguments supplied by the driver |
| --- | --- |
| emcee | `nwalkers` comes from `npop_mult` and the model dimension. The CPU and MPI settings select the pool. The driver supplies the likelihood arguments, initial ensemble, saved state and chain backend. |
| dynesty | The driver supplies the likelihood and transform arguments, pool, checkpoint path and resume state. `wt_kwargs` and `stop_kwargs` configure the built-in callbacks. Extra blob metadata and custom callbacks require Python likelihood code. |
| UltraNest | The model supplies parameter names and the transform. `output` selects the run directory and MPI supplies the communicator. UltraNest's separate run-number and overwrite workflow is represented in PyORBIT by choosing a fresh output name. |
| Nautilus | The driver supplies the prior, dictionary likelihood arguments, pool and checkpoint path. `parameters.fast_vectorize` controls the batch interface for supported models. Extra blob metadata requires a Python likelihood that returns it. |

## Other nested samplers

| Family | Command keywords |
| --- | --- |
| [nestle](http://kylebarbary.com/nestle/) | **nestle** |
| [PolyChordLite](https://github.com/PolyChord/PolyChordLite) | **polychord** |
| [MultiNest](https://github.com/farhanferoz/MultiNest) via [PyMultiNest](https://johannesbuchner.github.io/PyMultiNest/) | **multinest** |
