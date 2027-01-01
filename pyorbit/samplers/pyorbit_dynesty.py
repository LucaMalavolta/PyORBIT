from contextlib import contextmanager
import gc
import multiprocessing
import os
from pathlib import Path
import sys
from time import perf_counter
import warnings

import numpy as np

from pyorbit.classes.model_container_dynesty import ModelContainerDynesty
import pyorbit.common.gpu_backend as gpu_backend
import pyorbit.samplers.dynesty_pool as dynesty_pool
from pyorbit.subroutines.input_parser import pars_input
from pyorbit.subroutines.io_subroutines import (
    dynesty_results_maxevidence_save_to_cpickle,
    dynesty_results_save_to_cpickle,
    nested_sampling_load_from_cpickle,
    nested_sampling_save_to_cpickle,
    nested_sampling_write_dummy_file,
)
import pyorbit.subroutines.results_analysis as results_analysis

__all__ = ["pyorbit_dynesty"]


_model_container = None


def _set_model_container(mc):
    global _model_container
    _model_container = mc


def dynesty_priors(cube):
    return _model_container.dynesty_priors(cube)


def dynesty_loglikelihood(theta):
    return _model_container.dynesty_call(theta)


@contextmanager
def _gpu_pool_ctx(gpu_workers, config_in, input_datasets, mc, vram_fraction=None):
    """Share one GPU across spawned dynesty workers with per-worker XLA settings."""
    from dynesty.pool import Pool

    if vram_fraction is None:
        vram_fraction = min(0.30, max(0.05, 0.90 / (gpu_workers + 1)))
    allocator_env = {
        'XLA_PYTHON_CLIENT_PREALLOCATE': 'false',
        'XLA_PYTHON_CLIENT_MEM_FRACTION': str(vram_fraction),
    }
    previous_allocator_env = {key: os.environ.get(key) for key in allocator_env}
    os.environ.update(allocator_env)
    dynesty_pool.set_master_mc(mc)
    try:
        with Pool(gpu_workers,
                  dynesty_pool.pool_loglike,
                  dynesty_pool.pool_priors,
                  logl_args=(config_in, input_datasets),
                  ptform_args=(config_in, input_datasets)) as pool:
            yield pool
    finally:
        dynesty_pool.set_master_mc(None)
        for key, value in previous_allocator_env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


# Seconds between two checkpoints when solver/nested_sampling/checkpoint_every
# is not given. dynesty's own default is 60 s; one checkpoint of a long run is
# hundreds of MB and takes tens of seconds to write, so at 60 s such a run
# spends a third or more of its time saving.
_DEFAULT_CHECKPOINT_EVERY = 900


def _one_thread_per_worker():
    """Each worker of a CPU pool evaluates one likelihood at a time: give it one
    thread. Without this a JAX (tinygp) worker starts one thread per core of the
    node, and the workers fight for the cores of the job. Variables already set
    by the user are left alone. Has to run before the pool is created."""
    os.environ.setdefault(
        'XLA_FLAGS',
        '--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1')
    for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ.setdefault(name, '1')


def _run_option(config_in, mc, name, default):
    """An option of the run, not of the model (checkpoint interval, queue, binding of
    the workers): the configuration file of this start comes first. When a fit is
    continued the model container is read from the output directory, with the
    nested_sampling settings of the first start, and these options may be changed
    between two starts."""
    try:
        conf = config_in['solver']['nested_sampling'] or {}
    except (KeyError, TypeError):
        conf = {}
    if name in conf:
        return conf[name]
    return mc.nested_sampling_parameters.get(name, default)


# Optional constructor arguments common to both dynesty samplers.
_DYNESTY_SAMPLER_OPTIONS = ('slices', 'walks', 'facc', 'bootstrap', 'enlarge',
                            'update_interval', 'first_update')


def _sampler_options(config_in, mc):
    """Read optional constructor arguments for new dynesty samplers."""
    options = {}
    for name in _DYNESTY_SAMPLER_OPTIONS:
        value = _run_option(config_in, mc, name, None)
        if value is not None:
            options[name] = value
    return options


def _configured_live_points(config_in, mc, nlive):
    points = _run_option(config_in, mc, 'live_points', mc.sampler_option_defaults['live_points'])
    if points is None:
        return None
    if len(points) != 3:
        raise ValueError('dynesty live_points requires [unit_cube, transformed, log_likelihood]')
    unit_cube, transformed, log_likelihood = (np.asarray(array, dtype=float) for array in points)
    shape = (nlive, mc.ndim)
    if unit_cube.shape != shape or transformed.shape != shape or log_likelihood.shape != (nlive,):
        raise ValueError(f'dynesty live_points must contain {nlive} points of dimension {mc.ndim}')
    return unit_cube, transformed, log_likelihood


def _dynesty_plain_progress(*args, pbar=None, **kwargs):
    from dynesty.utils import print_fn_fallback

    return print_fn_fallback(*args, **kwargs)


def _dynesty_run_options(config_in, mc, static):
    mode_options = mc.static_run_option_defaults if static else mc.dynamic_run_option_defaults
    defaults = {**mc.run_option_defaults, **mode_options}
    options = {name: _run_option(config_in, mc, name, default) for name, default in defaults.items()}
    progress = options['print_func']
    if progress is None:
        return options
    if progress != 'plain':
        raise ValueError("dynesty print_func must be 'plain' or null")
    options['print_func'] = _dynesty_plain_progress
    return options


def _cores_of_this_job():
    """(logical CPUs this process may use, one of them per physical core), both
    sorted; (None, None) where the affinity cannot be read (not Linux)."""
    try:
        allowed = sorted(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return None, None
    seen, cores = set(), []
    for c in allowed:
        try:
            base = '/sys/devices/system/cpu/cpu{0}/topology/'.format(c)
            with open(base + 'physical_package_id') as fp:
                key = fp.read().strip()
            with open(base + 'core_id') as fp:
                key = (key, fp.read().strip())
        except (OSError, IOError):
            key = ('cpu', c)
        if key not in seen:
            seen.add(key)
            cores.append(c)
    return allowed, cores


def _initialize_cpu_worker(mc, counter, cores):
    """Make the model available to spawned workers and apply requested affinity."""
    _set_model_container(mc)
    if cores is not None:
        try:
            with counter.get_lock():
                index = counter.value
                counter.value += 1
            os.sched_setaffinity(0, {cores[index % len(cores)]})
        except (AttributeError, OSError):
            pass


def _queue_size_for(num_threads, queue_mult, nlive):
    """Proposals that dynesty hands to the pool per round. With queue_mult 1 it
    is the number of workers, as in PyORBIT 12. A larger queue keeps the workers
    busy, within two limits: more than 4 proposals per worker would make
    multiprocessing hand them out in chunks (chunk = queue / (4 x workers)), and
    a queue that is long against the live points wastes proposals (at most
    nlive / 25, 2 % of them)."""
    queue_size = num_threads * queue_mult
    if queue_mult > 1:
        queue_size = max(num_threads, min(queue_size, 4 * num_threads, int(nlive) // 25))
    return queue_size


def _set_queue(dsampler, queue_size, num_threads):
    """dynesty keeps the queue size of the checkpoint when a run is restored
    (restore() only replaces the pool): a run continued with another number of
    workers or another queue_mult would keep the old queue. The queue size is
    read afresh at every refill, so it can be set on a restored run."""
    changed = []
    for obj in (dsampler, getattr(dsampler, 'sampler', None), getattr(dsampler, 'batch_sampler', None)):
        old = getattr(obj, 'queue_size', None)
        if old is not None and old != queue_size:
            obj.queue_size = queue_size
            changed.append(old)
    if changed:
        print('The checkpoint had a dynesty queue of {0} proposals; set to {1} for {2} workers'.format(
            changed[0], queue_size, num_threads))


@contextmanager
def _sampling_pool(use_worker_pool, use_threading_pool, num_threads, gpu_workers,
                   config_in, input_datasets, mc, gpu_vram_fraction,
                   queue_size, pin_cores):
    """Share one pool across the stages of a dynesty invocation."""
    if use_worker_pool:
        with _gpu_pool_ctx(gpu_workers, config_in, input_datasets, mc, gpu_vram_fraction) as pool:
            yield pool, pool.loglike, pool.prior_transform, gpu_workers
    elif use_threading_pool:
        _one_thread_per_worker()
        mp_method = config_in['parameters'].get('mp_method', 'fork')
        context = multiprocessing.get_context(mp_method)
        counter = context.Value('i', 0) if pin_cores is not None else None
        with context.Pool(num_threads, initializer=_initialize_cpu_worker,
                          initargs=(mc, counter, pin_cores)) as pool:
            yield pool, dynesty_loglikelihood, dynesty_priors, queue_size
    else:
        yield None, dynesty_loglikelihood, dynesty_priors, 1


def _run_or_resume(sampler_class, checkpoint, pool, sampler_args, sampler_kwargs,
                   run_kwargs, *, static, label=''):
    """Restore a checkpoint and reapply the stopping and checkpoint settings."""
    name = 'Static Nested Sampling' if static else 'Dynamic Nested Sampling'
    sampler = None
    if os.path.exists(checkpoint):
        try:
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore', message='Restoring the sampler with the original queue_size')
                sampler = sampler_class.restore(checkpoint, pool=pool)
        except Exception as err:
            corrupt_checkpoint = checkpoint + '.corrupt'
            os.replace(checkpoint, corrupt_checkpoint)
            print('WARNING: could not restore checkpoint {0} ({1}); moved aside to {2} and starting a fresh run'.format(
                checkpoint, err, corrupt_checkpoint))

    if sampler is not None:
        queue_size = sampler_kwargs.get('queue_size', 1)
        _set_queue(sampler, queue_size, getattr(pool, '_processes', None) or queue_size)
        print('Restoring {0}{1}'.format(name, label))
        sys.stdout.flush()
        resume_kwargs = dict(run_kwargs)
        if resume_kwargs.get('maxcall') is not None:
            # Dynesty counts these limits from the beginning of each call.
            # Dynamic maxcall is also the global limit for adding new batches.
            key = 'maxcall' if static else 'maxcall_init'
            remaining = max(0, int(resume_kwargs['maxcall']) - int(sampler.ncall))
            init_limit = resume_kwargs.get('maxcall_init')
            resume_kwargs[key] = remaining if init_limit is None else min(remaining, init_limit)
        resume_kwargs.pop('live_points', None)
        sampler.run_nested(resume=True, **resume_kwargs)
    else:
        sampler_kwargs = sampler_kwargs.copy()
        run_kwargs = run_kwargs.copy()
        if 'live_points' in sampler_kwargs:
            sampler_kwargs['live_points'] = tuple(array.copy() for array in sampler_kwargs['live_points'])
        if 'live_points' in run_kwargs:
            run_kwargs['live_points'] = tuple(array.copy() for array in run_kwargs['live_points'])
        if sampler_kwargs.get('save_evaluation_history', False):
            checkpoint_path = Path(checkpoint)
            configured = sampler_kwargs.get('history_filename')
            filename = (
                checkpoint_path.parent / configured
                if configured is not None
                else checkpoint_path.with_name(checkpoint_path.stem + '_history.hdf5')
            )
            if configured is not None and label:
                filename = filename.with_name(filename.stem + '_maxevidence' + filename.suffix)
            if filename.exists():
                raise FileExistsError(f'dynesty evaluation history already exists at {filename}')
            sampler_kwargs['history_filename'] = str(filename)
        sampler = sampler_class(*sampler_args, **sampler_kwargs)
        print('Running {0}{1}'.format(name, ' without parallelization' if pool is None else ''))
        sys.stdout.flush()
        sampler.run_nested(**run_kwargs)
    print()
    return sampler


def _print_summary(results):
    #taken from dynesty/dynesty/results.py  but without the nlive point causing an error
    res = ("niter: {:d}\n"
            "ncall: {:d}\n"
            "eff(%): {:6.3f}\n"
            "logz: {:6.3f} +/- {:6.3f}"
            .format(results.niter, sum(results.ncall),
                    results.eff, results.logz[-1], results.logzerr[-1]))

    print()
    print('Summary\n=======\n'+res)


def pyorbit_dynesty(config_in, input_datasets=None, return_output=None, run_nested=True,
                    *, _static=False):
    import dynesty

    sampler_class = dynesty.NestedSampler if _static else dynesty.DynamicNestedSampler
    output_name = 'dynesty_static' if _static else 'dynesty'
    output_directory = './' + config_in['output'] + '/' + output_name + '/'
    save_checkpoint = output_directory + 'dynesty.save'
    save_checkpoint_maxevidence = output_directory + 'dynesty_maxevidence.save'
    has_checkpoint = os.path.exists(save_checkpoint)
    resuming = run_nested and (
        has_checkpoint or (not _static and os.path.exists(save_checkpoint_maxevidence))
    )

    if run_nested and os.path.isfile(output_directory + 'results.p'):
        if not has_checkpoint:
            print('Dynesty results already saved in the respective directory, run pyorbit_results')
            if return_output:
                return nested_sampling_load_from_cpickle(output_directory)
            return
        print('results.p found together with a checkpoint: the run did not finish, continuing it')

    mc = None
    if resuming:
        try:
            mc = nested_sampling_load_from_cpickle(output_directory)
        except FileNotFoundError:
            pass

    reloaded_dynesty = mc is not None
    if not reloaded_dynesty:
        mc = ModelContainerDynesty()
        pars_input(config_in, mc, input_datasets)
        if mc.nested_sampling_parameters['shutdown_jitter']:
            print('Jitter term not included for evidence calculation')
            for dataset in mc.dataset_dict.values():
                dataset.shutdown_jitter()

    mc.output_directory = output_directory
    os.environ["OMP_NUM_THREADS"] = "1"
    try:
        num_threads = int(config_in['parameters'].get('cpu_threads', multiprocessing.cpu_count()))
    except (ValueError, TypeError):
        print('Invalid cpu_threads, switching back to 1 CPU')
        num_threads = 1

    mc.model_setup()
    mc.print_model_info()
    if not reloaded_dynesty:
        mc.boundaries_setup()
    mc.initialize_logchi2()
    mc.starting_points_setup()
    results_analysis.print_bayesian_info(mc)

    settings = mc.nested_sampling_parameters
    if 'nlive_mult' in settings:
        nlive = mc.ndim * settings['nlive_mult']
    elif 'nlive' in settings:
        nlive = settings['nlive']
    else:
        raise ValueError('Set nlive or nlive_mult in solver.nested_sampling')

    print('Number of live points:', nlive)
    print('number of multiprocessing threads:', num_threads)
    print('Reference Time:', mc.reference_time)
    print()

    use_default = settings.get('default', False) or settings.get('use_default', False)
    pfrac_value = 0.8 if use_default else settings.get('pfrac', 0.0)
    if _static and settings.get('pfrac', 0.0) != 0.0:
        print('pfrac applies to dynamic nested sampling; dynesty_static uses a single run')

    dlogz = _run_option(config_in, mc, 'dlogz', 0.01)
    maxcall = _run_option(config_in, mc, 'maxcall', None)
    if maxcall is not None:
        error = 'solver.nested_sampling.maxcall must be a nonnegative integer'
        try:
            call_limit = int(maxcall)
        except (OverflowError, TypeError, ValueError):
            raise ValueError(error) from None
        if call_limit != maxcall or call_limit < 0:
            raise ValueError(error)
        maxcall = call_limit
    if not use_default and (not np.isfinite(dlogz) or dlogz < 0):
        raise ValueError('solver.nested_sampling.dlogz must be nonnegative and finite')

    configured_interval = _run_option(config_in, mc, 'checkpoint_every', None)
    checkpoint_every = float(_DEFAULT_CHECKPOINT_EVERY if configured_interval is None else configured_interval)
    if not np.isfinite(checkpoint_every) or checkpoint_every < 0:
        raise ValueError('solver.nested_sampling.checkpoint_every must be nonnegative and finite')

    sampler_kwargs = dict(nlive=nlive, bound=settings['bound'], sample=settings['sample'])
    extra_options = _sampler_options(config_in, mc)
    if extra_options:
        sampler_kwargs.update(extra_options)
        print('dynesty sampler options passed on (new runs only; a restored run keeps its own): '
              + ', '.join('{0} = {1}'.format(name, value) for name, value in extra_options.items()))

    new_options = {
        name: _run_option(config_in, mc, name, default)
        for name, default in mc.sampler_option_defaults.items()
    }
    for name in ('periodic', 'reflective', 'ncdim'):
        if new_options[name] is not None:
            sampler_kwargs[name] = new_options[name]
    if new_options['rstate'] is not None:
        sampler_kwargs['rstate'] = np.random.default_rng(new_options['rstate'])

    run_kwargs = _dynesty_run_options(config_in, mc, _static)
    run_kwargs.update(checkpoint_file=save_checkpoint, checkpoint_every=checkpoint_every, maxcall=maxcall)
    live_count = nlive if _static else (run_kwargs['nlive_init'] or nlive)
    live_points = _configured_live_points(config_in, mc, live_count)
    if live_points is not None:
        if _static:
            sampler_kwargs['live_points'] = live_points
        else:
            run_kwargs['live_points'] = live_points

    weight_options = {} if _static else dict(run_kwargs['wt_kwargs'] or {})
    if 'pfrac' in weight_options:
        raise ValueError('Set dynesty pfrac directly under solver.nested_sampling, outside wt_kwargs')
    if not _static and weight_options:
        run_kwargs['wt_kwargs'] = weight_options
    print('bound =', settings['bound'], '| sample =', settings['sample'], '| maxcall =', maxcall)
    if use_default:
        print('Using default Dynesty stopping criterion and weighting')
    else:
        run_kwargs['dlogz' if _static else 'dlogz_init'] = dlogz
        print('Evidence stopping criterion:', dlogz)
        if not _static:
            print('Posterior/evidence split:', pfrac_value)
            run_kwargs['wt_kwargs'] = dict(weight_options, pfrac=pfrac_value)
    print('Checkpoints: every {0:g} seconds{1}'.format(
        checkpoint_every, '' if configured_interval is not None
        else ' (default; set solver/nested_sampling/checkpoint_every to change it)'))

    use_threading_pool = _run_option(config_in, mc, 'use_threading_pool', True)
    parameters = config_in['parameters']
    gpu_enabled = gpu_backend.gpu_enabled()
    gpu_workers = (
        int(parameters.get('gpu_workers', 1))
        if parameters.get('gpu', False) and gpu_enabled
        else 1
    )
    gpu_vram_fraction = parameters.get('gpu_vram_fraction')
    use_worker_pool = gpu_workers > 1

    if gpu_enabled and use_threading_pool and not use_worker_pool:
        # Forking a worker after the parent has used CUDA is unsafe, and the
        # spawn pool is not requested here, so fall back to the single-process
        # path (both 'use_threading_pool' branches below take the no-pool route).
        print('GPU enabled: single-process (use_threading_pool is ignored).')
        print()
        use_threading_pool = False

    # The GPU worker pool takes precedence over the ordinary CPU pool.
    if use_worker_pool:
        use_threading_pool = False

    # solver/nested_sampling/queue_mult: K (CPU pool only). dynesty hands queue_size
    # proposals to the pool per round and waits for all of them. With queue_size =
    # number of workers (PyORBIT 12, queue_mult 1) every worker waits for the slowest
    # proposal of its round: one slice-sampling proposal is hundreds of likelihood
    # calls, of varying number. K x workers proposals per round keep the workers
    # busy. Proposals queued behind a rising likelihood threshold are tested against
    # it when they are used (dynesty does this for any queue), so the result stays
    # valid; a share of about K x workers / (2 x live points) of them is discarded.
    try:
        queue_mult = int(_run_option(config_in, mc, 'queue_mult', 1))
    except (TypeError, ValueError):
        raise ValueError('solver: nested_sampling: queue_mult must be a positive integer')
    if queue_mult < 1:
        raise ValueError('solver: nested_sampling: queue_mult must be a positive integer')
    queue_size = _queue_size_for(num_threads, queue_mult, nlive)
    explicit_queue = new_options['queue_size']
    if explicit_queue is not None:
        if not isinstance(explicit_queue, int) or explicit_queue < 1:
            raise ValueError('dynesty queue_size must be a positive integer')
        if use_threading_pool:
            queue_size = explicit_queue
        elif explicit_queue > 1:
            raise ValueError('dynesty queue_size greater than 1 requires the local CPU pool')

    # solver/nested_sampling/pin_workers: true (CPU pool only) binds every pool
    # worker to one core of the job, the k-th worker to the k-th allowed core.
    # Without it the kernel moves the workers between the cores of the job, and when
    # the batch system gives the job cores on two sockets two workers share a core
    # for part of the time while another core of the job idles. It changes where the
    # workers run, not what they compute. Workers are bound only when the process is
    # confined to cores of its own (a batch job) with one physical core per worker;
    # otherwise the option does nothing and says so: where the process may use every
    # core (a laptop, an interactive node) the first cores may be busy with other work.
    pin_workers = _run_option(config_in, mc, 'pin_workers', False)
    if not isinstance(pin_workers, bool):
        raise ValueError('solver: nested_sampling: pin_workers must be true or false')
    pin_cores = None
    if pin_workers and use_threading_pool:
        allowed_cpus, pin_cores = _cores_of_this_job()
        if allowed_cpus is None:
            print('pin_workers is not available on this system; workers are not bound to cores')
            pin_cores = None
        elif len(allowed_cpus) >= (os.cpu_count() or 0):
            print('pin_workers: this process is not confined to cores of its own (all {0} of the '
                  'machine are allowed); workers are not bound to cores'.format(len(allowed_cpus)))
            pin_cores = None
        elif len(pin_cores) < num_threads:
            print('pin_workers needs one core per worker, the job has {0} cores for {1} workers; '
                  'workers are not bound to cores'.format(len(pin_cores), num_threads))
            pin_cores = None

    _set_model_container(mc)
    if not run_nested:
        print()
        print('Dry run requested: validating configuration without sampling')
        # Construct only the dynamic sampler. Starting a static sampler would
        # draw live points and evaluate the likelihood during construction.
        sampler_class(dynesty_loglikelihood, dynesty_priors, mc.ndim, **sampler_kwargs)
        theta = dynesty_priors(np.full(mc.ndim, 0.5))
        results_analysis.results_summary(mc, theta, compute_lnprob=True, is_starting_point=True)
        print('Dry run completed: setup validated, sampling not performed')
        return mc if return_output else None

    if use_worker_pool:
        print('Using {0}-worker dynesty pool (per-worker VRAM fraction {1})'.format(
            gpu_workers, gpu_vram_fraction if gpu_vram_fraction is not None else 'auto'))
        if queue_mult != 1 or pin_workers:
            print('queue_mult and pin_workers apply to the CPU pool only; ignored with the GPU worker pool')
    else:
        print('Using threading pool for dynesty:', use_threading_pool)
        if use_threading_pool:
            if queue_mult != 1:
                print('dynesty queue: {0} proposals per round for {1} workers (queue_mult {2}; PyORBIT 12 '
                      'uses {1})'.format(queue_size, num_threads, queue_mult))
            if pin_cores is not None:
                print('pin_workers: the {0} workers are bound to the cores {1}'.format(
                    num_threads, ','.join(str(c) for c in pin_cores[:num_threads])))
        elif queue_mult != 1 or pin_workers:
            print('queue_mult and pin_workers need the pool of processes; ignored')

    os.makedirs(output_directory, exist_ok=True)
    save_joint_prior_model = mc.prepare_dynesty_joint_priors(
        resuming=resuming,
        saved_model=mc if reloaded_dynesty else None,
    )
    if not reloaded_dynesty:
        """ A dummy file is created to let the cpulimit script to proceed with the next step"""
        nested_sampling_write_dummy_file(mc)
    if not reloaded_dynesty or save_joint_prior_model:
        nested_sampling_save_to_cpickle(mc)

    double_run = not _static and not 0.0 <= pfrac_value <= 1.0

    # PyORBIT-fast (CPU): compiled log-likelihood, built and checked against the
    # Python implementation here, before the pool is created, so that the forked
    # workers inherit it. Models it does not cover are left as they are, without
    # any likelihood evaluation in this process.
    fast_available = False
    if not gpu_enabled:
        fast_available = mc.fast_setup(verbose=True)
    print('PyORBIT-fast compiled likelihood available:', fast_available)
    print()

    sampling_started = perf_counter()
    with _sampling_pool(use_worker_pool, use_threading_pool, num_threads, gpu_workers,
                        config_in, input_datasets, mc, gpu_vram_fraction,
                        queue_size, pin_cores) as (pool, loglike, ptform, queue_size):

        sampler_args = (loglike, ptform, mc.ndim)
        if pool is not None:
            use_pool = {'prior_transform': False}
            use_pool.update(new_options['use_pool'] or {})
            sampler_kwargs.update(pool=pool, queue_size=queue_size, use_pool=use_pool)
        if new_options['save_evaluation_history']:
            sampler_kwargs.update(save_evaluation_history=True,
                                  history_filename=new_options['history_filename'])

        if double_run:
            print('Double run with 0/100 posterior/evidence split; then 100/0 posterior/evidence split')
            maxevidence_kwargs = dict(run_kwargs, checkpoint_file=save_checkpoint_maxevidence,
                                      wt_kwargs=dict(weight_options, pfrac=0.0))
            maxevidence_sampler = _run_or_resume(
                sampler_class, save_checkpoint_maxevidence, pool, sampler_args, sampler_kwargs,
                maxevidence_kwargs, static=False, label=' for MaxEvidence')
            maxevidence_results = maxevidence_sampler.results
            _print_summary(maxevidence_results)
            dynesty_results_maxevidence_save_to_cpickle(output_directory, maxevidence_results)
            del maxevidence_sampler, maxevidence_results
            gc.collect()
            run_kwargs['wt_kwargs'] = dict(weight_options, pfrac=1.0)

        sampler = _run_or_resume(
            sampler_class, save_checkpoint, pool, sampler_args, sampler_kwargs, run_kwargs,
            static=_static)

    results = sampler.results
    _print_summary(results)
    dynesty_results_save_to_cpickle(output_directory, results)

    checkpoints = [save_checkpoint]
    if double_run:
        checkpoints.append(save_checkpoint_maxevidence)
    for checkpoint in checkpoints:
        try:
            os.remove(checkpoint)
        except FileNotFoundError:
            pass

    elapsed = perf_counter() - sampling_started
    print(f'{output_name} completed, it took {elapsed:12.1f} seconds')
    return mc if return_output else None
