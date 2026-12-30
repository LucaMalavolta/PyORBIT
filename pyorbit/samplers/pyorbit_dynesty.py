from __future__ import print_function
from __future__ import print_function
#from pyorbit.classes.common import *
from pyorbit.classes.model_container_dynesty import ModelContainerDynesty
from pyorbit.subroutines.input_parser import yaml_parser, pars_input
from pyorbit.subroutines.io_subroutines import nested_sampling_save_to_cpickle, \
    nested_sampling_load_from_cpickle, nested_sampling_write_dummy_file, \
    dynesty_results_save_to_cpickle, dynesty_results_load_from_cpickle, \
    dynesty_results_maxevidence_save_to_cpickle, dynesty_results_maxevidence_load_from_cpickle

import pyorbit.subroutines.results_analysis as results_analysis
import gc
import os
import warnings
import sys
import argparse
import numpy as np
import multiprocessing
import matplotlib.pyplot as plt
from pyorbit.subroutines.common import np, nested_sampling_prior_compute

import pyorbit.common.gpu_backend as gpu_backend
import pyorbit.samplers.dynesty_pool as dynesty_pool
from contextlib import contextmanager

__all__ = ["pyorbit_dynesty"]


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


# Arguments of dynesty's sampler that PyORBIT 12 does not hand over: it passes nlive,
# bound and sample only, so dynesty uses its own defaults for these (3 + ndim slices for
# 'rslice', ndim + 20 steps for 'rwalk', bounds enlarged by 1.25, no bootstrap).
_DYNESTY_SAMPLER_OPTIONS = ('slices', 'walks', 'facc', 'bootstrap', 'enlarge',
                            'update_interval', 'first_update')


def _sampler_options(config_in, mc):
    """The keys of solver/nested_sampling among ``_DYNESTY_SAMPLER_OPTIONS``, to be
    passed to ``dynesty.DynamicNestedSampler`` as they are. Without any of them the
    sampler is built exactly as PyORBIT 12 builds it. They take effect when a run is
    created: a run continued from a checkpoint keeps the options it was started with."""
    options = {}
    for name in _DYNESTY_SAMPLER_OPTIONS:
        value = _run_option(config_in, mc, name, None)
        if value is not None:
            options[name] = value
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


def _pin_pool_worker(counter, cores):
    """Initializer of the pool workers with pin_workers: the k-th worker of the
    pool is bound to the k-th core of the job."""
    try:
        with counter.get_lock():
            k = counter.value
            counter.value += 1
        os.sched_setaffinity(0, {cores[k % len(cores)]})
    except Exception:
        # never let this stop a worker: a pool whose initializer fails starts
        # new workers for ever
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
                   config_in, input_datasets, mc, gpu_vram_fraction, loglike, ptform,
                   queue_size=None, pin_cores=None):
    """The pool of one invocation, with the likelihood, the prior transform and
    the queue size that go with it. ONE pool serves both runs of a double run:
    a second pool forked after the first run can deadlock with JAX models."""
    if use_worker_pool:
        with _gpu_pool_ctx(gpu_workers, config_in, input_datasets, mc, gpu_vram_fraction) as pool:
            yield pool, pool.loglike, pool.prior_transform, gpu_workers
    elif use_threading_pool:
        _one_thread_per_worker()
        pool_kwargs = {}
        if pin_cores is not None:
            pool_kwargs = {'initializer': _pin_pool_worker,
                           'initargs': (multiprocessing.Value('i', 0), pin_cores[:num_threads])}
        with multiprocessing.Pool(num_threads, **pool_kwargs) as pool:
            yield pool, loglike, ptform, (queue_size if queue_size is not None else num_threads)
    else:
        yield None, loglike, ptform, None


def _run_or_resume(dynesty, checkpoint, pool, sampler_args, sampler_kwargs, run_kwargs, label=''):
    """Continue the dynamic nested sampling saved in ``checkpoint``, or start it.

    A restored run gets the SAME ``run_nested`` arguments as a new one: dynesty
    takes the checkpoint file, its interval, the stopping criterion, the call
    limit and the weight function from the current call, not from the
    checkpoint. With ``run_nested(resume=True)`` alone a restored run writes no
    further checkpoint (what it samples is lost if it is stopped again) and
    continues with dynesty's default settings."""
    dsampler = None
    if os.path.exists(checkpoint):
        try:
            if pool is None:
                dsampler = dynesty.DynamicNestedSampler.restore(checkpoint)
            else:
                with warnings.catch_warnings():
                    # dynesty keeps the queue size of the checkpoint and warns when the
                    # pool has another number of workers; the queue is set below
                    warnings.filterwarnings('ignore', message='Restoring the sampler with the original queue_size')
                    dsampler = dynesty.DynamicNestedSampler.restore(checkpoint, pool=pool)
                queue_size = sampler_kwargs.get('queue_size', None)
                if queue_size is not None:
                    _set_queue(dsampler, queue_size, getattr(pool, '_processes', None) or queue_size)
        except Exception as err:
            dsampler = None
            corrupt_checkpoint = checkpoint + '.corrupt'
            os.replace(checkpoint, corrupt_checkpoint)
            print('WARNING: could not restore checkpoint {0} ({1}); moved aside to {2} and starting a fresh run'.format(checkpoint, err, corrupt_checkpoint))

    if dsampler is not None:
        print('Restoring Dynamic Nested Sampling{0}'.format(label))
        sys.stdout.flush()
        resume_kwargs = dict(run_kwargs)
        if resume_kwargs.get('maxcall', None) is not None:
            # dynesty counts the call limit of the baseline run from the restore, not
            # from the start of the fit: give it what is left of the limit
            resume_kwargs['maxcall_init'] = max(1, int(resume_kwargs['maxcall']) - int(dsampler.ncall))
        dsampler.run_nested(resume=True, **resume_kwargs)
    else:
        dsampler = dynesty.DynamicNestedSampler(*sampler_args, **sampler_kwargs)
        if pool is None:
            print('Running Dynamic Nested Sampling without parallelization')
        else:
            print('Running Dynamic Nested Sampling')
        sys.stdout.flush()
        dsampler.run_nested(**run_kwargs)
    print()
    return dsampler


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

"""
def show(filepath):
    # open the output (pdf) file for the user
    if os.name == 'mac': subprocess.call(('open', filepath))
    elif os.name == 'nt': os.startfile(filepath)
"""


def pyorbit_dynesty(config_in, input_datasets=None, return_output=None, run_nested=True):

    mp_method = config_in['parameters'].get('mp_method', 'fork')
    multiprocessing.set_start_method(mp_method)

    reloaded_dynesty = False
    output_directory = './' + config_in['output'] + '/dynesty/'
    save_checkpoint = output_directory + 'dynesty.save'
    save_checkpoint_maxevidence = output_directory + 'dynesty_maxevidence.save'

    if not os.path.exists(output_directory):
        os.makedirs(output_directory)

    try:
        mc = nested_sampling_load_from_cpickle(output_directory)
        reloaded_dynesty = True

        pars_input(config_in, mc, input_datasets, reload_emcee=True)
        mc.output_directory = output_directory

    except:
        mc = ModelContainerDynesty()

        pars_input(config_in, mc, input_datasets)
        mc.output_directory = output_directory

    # A finished fit has results.p and no checkpoint: the checkpoints are removed
    # once the results are saved. results.p next to a checkpoint is the unfinished
    # file older versions wrote when they restored a run (or a fit stopped between
    # the two steps): the run is continued, and results.p is written again at the end.
    try:
        results = dynesty_results_load_from_cpickle(mc.output_directory)
        if os.path.exists(save_checkpoint):
            print('results.p found together with a checkpoint: the run did not finish, continuing it')
            print()
            del results
        else:
            print('Dynesty results already saved in the respective directory, run pyorbit_results')
            if return_output:
                return mc
            else:
                return
    except FileNotFoundError:
        pass


    if mc.nested_sampling_parameters['shutdown_jitter']:
        'Jitter term not included for evidence calculation'
        print()
        for dataset_name, dataset in mc.dataset_dict.items():
            dataset.shutdown_jitter()

    os.environ["OMP_NUM_THREADS"] = "1"
    try:
        num_threads = int(config_in['parameters'].get('cpu_threads',  multiprocessing.cpu_count()))
    except:
        print(" Something happened when trying to setup multiprocessing, switching back to 1 CPU")
        num_threads = 1

    if reloaded_dynesty:
        mc.model_setup()
        mc.print_model_info()
        #mc.boundaries_setup()
        mc.initialize_logchi2()
    else:
        mc.model_setup()
        mc.print_model_info()
        mc.boundaries_setup()
        mc.initialize_logchi2()

    mc.starting_points_setup()

    results_analysis.print_bayesian_info(mc)


    if 'nlive_mult' in mc.nested_sampling_parameters:
        nlive = mc.ndim * mc.nested_sampling_parameters['nlive_mult']
    else:
        nlive = mc.nested_sampling_parameters['nlive']


    global dynesty_priors
    def dynesty_priors(cube):
        return mc.dynesty_priors(cube)

    global dynesty_loglikelihood
    def dynesty_loglikelihood(theta):
        return mc.dynesty_call(theta)



    print('Number of live points:', nlive)
    print()
    print('number of multiprocessing threads:', num_threads)

    print()
    print('Reference Time: ', mc.reference_time)
    print()
    print('*************************************************************')
    print()

    try:
        import dynesty
    except (ModuleNotFoundError,ImportError):
        print("ERROR: dynesty not installed, this will not work")
        quit()


    dlogz = mc.nested_sampling_parameters.get('dlogz', 0.01)
    maxcall = mc.nested_sampling_parameters.get('maxcall', None)
    use_threading_pool = mc.nested_sampling_parameters.get('use_threading_pool', True)
    checkpoint_every_set = _run_option(config_in, mc, 'checkpoint_every', None) is not None
    checkpoint_every = float(_run_option(config_in, mc, 'checkpoint_every', _DEFAULT_CHECKPOINT_EVERY))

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

    pfrac_value = mc.nested_sampling_parameters.get('pfrac', 0.000)
    use_default = (mc.nested_sampling_parameters.get('default', False) | mc.nested_sampling_parameters.get('use_default', False))

    if use_default:
        pfrac_value = 0.80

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

    if not run_nested:
        print()
        print('*************************************************************')
        print()
        print('Dry run requested: validating configuration without sampling')
        print()
        print('*************************************************************')
        print()

        if use_default:
            print('Setting up the Dynamic Nested Sampling, number of live points = {0:6.0f}'.format(nlive))
            print('Using default Dynesty hyperparameters')
            print()
        else:
            print('Setting up the Dynamic Nested Sampling, number of live points = {0:6.0f}'.format(nlive))
            print('                                        posterior/evidence split = {0:4.3f}'.format(pfrac_value))
            print('                                        initial stopping criterion = {0:5.4f}'.format(dlogz))
            print('                                        bound = ', mc.nested_sampling_parameters['bound'])
            print('                                        sample = ', mc.nested_sampling_parameters['sample'])
            print()

        """ Constructing the sampler (without a pool, without a checkpoint file) validates
        nlive/bound/sample eagerly and cheaply: dynesty raises immediately on an unsupported
        bounding method or sampling method, and no likelihood evaluation happens until
        run_nested() is actually called. """
        dynesty.DynamicNestedSampler(dynesty_loglikelihood,
                                      dynesty_priors,
                                      mc.ndim,
                                      nlive=nlive,
                                      bound=mc.nested_sampling_parameters['bound'],
                                      sample=mc.nested_sampling_parameters['sample'],
                                      **_sampler_options(config_in, mc))

        theta = dynesty_priors(0.5 * np.ones(mc.ndim))
        results_analysis.results_summary(
            mc, theta, compute_lnprob=True, is_starting_point=True)

        print('Dry run completed: setup validated, sampling not performed')
        print()

        if return_output:
            return mc
        else:
            return

    save_joint_prior_model = mc.prepare_dynesty_joint_priors(
        resuming=os.path.exists(save_checkpoint) or os.path.exists(save_checkpoint_maxevidence),
        saved_model=mc if reloaded_dynesty else None,
    )
    if not reloaded_dynesty:
        """ A dummy file is created to let the cpulimit script to proceed with the next step"""
        nested_sampling_write_dummy_file(mc)
    if not reloaded_dynesty or save_joint_prior_model:
        nested_sampling_save_to_cpickle(mc)

    double_run = pfrac_value > 1.0 or pfrac_value < 0.0

    # PyORBIT-fast (CPU): compiled log-likelihood, built and checked against the
    # Python implementation here, before the pool is created, so that the forked
    # workers inherit it. Models it does not cover are left as they are, without
    # any likelihood evaluation in this process.
    fast_available = False
    if not gpu_enabled:
        fast_available = mc.fast_setup(verbose=True)
    print('PyORBIT-fast compiled likelihood available:', fast_available)
    print()

    print('Checkpoints: every {0:.0f} seconds{1}'.format(
        checkpoint_every,
        '' if checkpoint_every_set
        else ' (default; set solver/nested_sampling/checkpoint_every to change it)'))
    print()

    with _sampling_pool(use_worker_pool, use_threading_pool, num_threads, gpu_workers,
                        config_in, input_datasets, mc, gpu_vram_fraction,
                        dynesty_loglikelihood, dynesty_priors,
                        queue_size=queue_size, pin_cores=pin_cores) as (pool, loglike, ptform, queue_size):

        sampler_args = (loglike, ptform, mc.ndim)
        sampler_kwargs = dict(nlive=nlive,
                              bound=mc.nested_sampling_parameters['bound'],
                              sample=mc.nested_sampling_parameters['sample'])
        extra_options = _sampler_options(config_in, mc)
        if extra_options:
            sampler_kwargs.update(extra_options)
            print('dynesty sampler options passed on (new runs only; a restored run keeps its own): '
                  + ', '.join('{0} = {1}'.format(name, value) for name, value in extra_options.items()))
            print()
        if pool is not None:
            sampler_kwargs.update(pool=pool,
                                  queue_size=queue_size,
                                  use_pool={'prior_transform': False})

        if double_run:
            print('Double run with 0/100 posterior/evidence split; then 100/0 posterior/evidence split')
            print()
            pfrac_value = 0.000

            print('Setting up the Dynamic Nested Sampling, posterior/evidence split = {0:4.3f}'.format(pfrac_value))
            print()

            # "Dynamic" nested sampling.
            dsampler_maxevidence = _run_or_resume(
                dynesty, save_checkpoint_maxevidence, pool, sampler_args, sampler_kwargs,
                dict(checkpoint_file=save_checkpoint_maxevidence,
                     checkpoint_every=checkpoint_every,
                     dlogz_init=dlogz,
                     maxcall=maxcall,
                     wt_kwargs={'pfrac': pfrac_value}),
                label=' for MaxEvidence')

            print()

            print('Getting the results')
            results_maxevidence = dsampler_maxevidence.results
            _print_summary(results_maxevidence)

            print()
            print()

            """ A dummy file is created to let the cpulimit script to proceed with the next step"""
            dynesty_results_maxevidence_save_to_cpickle(mc.output_directory, results_maxevidence)

            # the first run is on disk (results and checkpoint): free its memory
            # before the second run starts
            del dsampler_maxevidence, results_maxevidence
            gc.collect()

            pfrac_value = 1.000

        if use_default:
            print('Setting up the Dynamic Nested Sampling, number of live points = {0:6.0f}'.format(nlive))
            print('Using default Dynesty hyperparameters')
            print()
            run_kwargs = dict(checkpoint_file=save_checkpoint,
                              checkpoint_every=checkpoint_every,
                              maxcall=maxcall)
        else:
            print('Setting up the Dynamic Nested Sampling, number of live points = {0:6.0f}'.format(nlive))
            print('                                        posterior/evidence split = {0:4.3f}'.format(pfrac_value))
            print('                                        initial stopping criterion = {0:5.4f}'.format(dlogz))
            print('                                        bound = ', mc.nested_sampling_parameters['bound'])
            print('                                        sample = ', mc.nested_sampling_parameters['sample'])
            print()
            run_kwargs = dict(checkpoint_file=save_checkpoint,
                              checkpoint_every=checkpoint_every,
                              dlogz_init=dlogz,
                              maxcall=maxcall,
                              wt_kwargs={'pfrac': pfrac_value})

        dsampler = _run_or_resume(dynesty, save_checkpoint, pool, sampler_args, sampler_kwargs, run_kwargs)

    print()

    print('Getting the results')
    results = dsampler.results
    _print_summary(results)

    print()


    """ A dummy file is created to let the cpulimit script to proceed with the next step"""
    #nested_sampling_write_dummy_file(mc)
    #nested_sampling_save_to_cpickle(mc)
    dynesty_results_save_to_cpickle(mc.output_directory, results)

    # the results are saved: the checkpoints are not needed any more (each one
    # removed on its own, a single-run fit has no MaxEvidence checkpoint)
    for checkpoint in (save_checkpoint, save_checkpoint_maxevidence):
        try:
            os.remove(checkpoint)
        except OSError:
            pass

    if return_output:
        return mc
    else:
        return
