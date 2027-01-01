from contextlib import nullcontext, redirect_stdout
import io
import os
from time import perf_counter
import warnings

import numpy as np

from pyorbit.classes.model_container_ultranest import ModelContainerUltranest
from pyorbit.subroutines.input_parser import pars_input
from pyorbit.subroutines.io_subroutines import (
    nested_sampling_load_from_cpickle,
    nested_sampling_save_to_cpickle,
    nested_sampling_write_dummy_file,
)
import pyorbit.subroutines.results_analysis as results_analysis

__all__ = ["pyorbit_ultranest"]


def _ultranest_mpi_comm():
    # Prevent several independent serial samplers from opening the same HDF5
    # store when launched with an MPI runtime that mpi4py cannot use.
    launch_size = max(
        int(os.environ.get(key, '1'))
        for key in ('OMPI_COMM_WORLD_SIZE', 'PMI_SIZE', 'MV2_COMM_WORLD_SIZE')
    )
    try:
        from mpi4py import MPI
    except (ImportError, RuntimeError) as exc:
        if launch_size > 1:
            raise RuntimeError(
                'UltraNest MPI requires mpi4py and the matching MPI runtime in the active environment'
            ) from exc
        return None

    comm = MPI.COMM_WORLD
    if launch_size > 1 and comm.Get_size() != launch_size:
        raise RuntimeError(
            'UltraNest MPI launcher and mpi4py disagree on the number of ranks. '
            'Use mpiexec and mpi4py from the same environment.'
        )
    return comm if comm.Get_size() > 1 else None


def _prepare_ultranest_joint_prior_run(mc, checkpoint):
    if not mc.joint_prior_plan().groups:
        return

    resuming = os.path.isfile(checkpoint)
    saved_model = None
    if resuming:
        try:
            saved_model = nested_sampling_load_from_cpickle(mc.output_directory)
        except FileNotFoundError:
            pass
    mc.prepare_joint_prior_checkpoint('UltraNest', resuming=resuming, saved_model=saved_model)


def _ultranest_step_sampler(mc, log):
    from ultranest import stepsampler

    settings = mc.nested_sampling_parameters
    options = {name: settings.get(name, default) for name, default in mc.step_option_defaults.items()}
    direction = options.pop('generate_direction')
    directions = (
        'generate_random_direction', 'generate_cube_oriented_direction',
        'generate_cube_oriented_differential_direction', 'generate_differential_direction',
        'generate_partial_differential_direction', 'generate_region_oriented_direction',
        'generate_region_random_direction', 'generate_mixture_random_direction',
        'generate_region_sample_direction',
    )
    if direction not in directions:
        raise ValueError(f'Unsupported UltraNest slice direction {direction!r}')
    selector = options.pop('starting_point_selector')
    if selector == 'select_random_livepoint':
        selector = stepsampler.select_random_livepoint
    elif isinstance(selector, dict):
        selector = stepsampler.IslandPopulationRandomLivepointSelector(**selector)
    else:
        raise ValueError('UltraNest starting_point_selector must be select_random_livepoint '
                         'or a mapping with island_size and optional exchange_probability')

    options['log'] = log
    return stepsampler.SliceSampler(
        nsteps=settings.get('nsteps', 2 * mc.ndim),
        generate_direction=getattr(stepsampler, direction),
        starting_point_selector=selector,
        adaptive_nsteps=settings.get('adaptive_nsteps', False),
        max_nsteps=settings.get('max_nsteps', 1000),
        **options,
    )


def pyorbit_ultranest(config_in, input_datasets=None, return_output=None, *, _stepsampler=False):
    from ultranest import ReactiveNestedSampler

    comm = _ultranest_mpi_comm()
    is_root = comm is None or comm.Get_rank() == 0
    sampler_name = 'ultranest_stepsampler' if _stepsampler else 'ultranest'
    output_directory = './' + config_in['output'] + '/' + sampler_name + '/'
    os.environ['OMP_NUM_THREADS'] = '1'

    # Old runs sometimes saved the complete sampler as a pickle.
    if os.path.isfile(output_directory + 'sampler.p'):
        if is_root:
            print('UltraNest results already saved in the respective directory, run pyorbit_results')
        return nested_sampling_load_from_cpickle(output_directory) if return_output else None

    with nullcontext() if is_root else redirect_stdout(io.StringIO()):
        mc = ModelContainerUltranest()
        pars_input(config_in, mc, input_datasets)
        mc.output_directory = output_directory

        settings = mc.nested_sampling_parameters
        if settings['shutdown_jitter']:
            print('Jitter term not included for evidence calculation')
            for dataset in mc.dataset_dict.values():
                dataset.shutdown_jitter()

        mc.model_setup()
        mc.print_model_info()
        mc.boundaries_setup()
        mc.initialize_logchi2()
        mc.starting_points_setup()
        results_analysis.print_bayesian_info(mc)

    theta_dictionary = results_analysis.get_theta_dictionary(mc)
    labels = [None] * mc.ndim
    for name, index in theta_dictionary.items():
        labels[index] = name.replace('_', '-')

    nlive = settings['nlive']
    if 'nlive_mult' in settings:
        nlive = mc.ndim * settings['nlive_mult']

    show_status = settings.get('show_status', config_in['parameters'].get('progress_bar', True))
    run_options = dict(
        min_num_live_points=nlive,
        dlogz=settings['desired_accuracy'],
        min_ess=settings['min_ess'],
        max_num_improvement_loops=settings['improvement_loops'],
        show_status=show_status,
    )
    from ultranest import mlfriends

    run_options.update({
        name: settings.get(name, default) for name, default in mc.run_option_defaults.items()
    })
    if not show_status and 'viz_callback' not in settings:
        run_options['viz_callback'] = False
    if run_options['viz_callback'] not in (False, None, 'auto'):
        raise ValueError('UltraNest viz_callback must be auto, false, or null')
    region_name = run_options['region_class']
    if region_name not in ('MLFriends', 'RobustEllipsoidRegion', 'SimpleRegion'):
        raise ValueError(f'Unsupported UltraNest region_class {region_name!r}')
    run_options['region_class'] = getattr(mlfriends, region_name)
    for name in ('frac_remain', 'max_ncalls', 'max_iters', 'cluster_num_live_points',
                 'update_interval_ncall', 'update_interval_volume_fraction'):
        if name in settings:
            run_options[name] = settings[name]
    if 'update_interval_iter_fraction' in settings:
        run_options.setdefault('update_interval_volume_fraction', settings['update_interval_iter_fraction'])

    sampler_options = {
        name: settings.get(name, default) for name, default in mc.sampler_option_defaults.items()
    }
    for name in ('num_bootstraps', 'draw_multiple', 'ndraw_min', 'ndraw_max'):
        if name in settings:
            sampler_options[name] = settings[name]

    storage = sampler_options['storage_backend']
    if storage not in ('hdf5', 'tsv', 'csv'):
        raise ValueError('UltraNest storage_backend must be hdf5, tsv, or csv')
    checkpoint = os.path.join(output_directory, 'results', f'points.{storage}')
    other_stores = set(('hdf5', 'tsv', 'csv')) - {storage}
    if any(os.path.isfile(os.path.join(output_directory, 'results', f'points.{ext}'))
           for ext in other_stores):
        raise ValueError('Use a new output name to change the UltraNest storage backend')

    resume_mode = sampler_options['resume']
    if resume_mode not in (True, 'resume', 'resume-similar'):
        raise ValueError('UltraNest resume must be true, resume, or resume-similar; '
                         'use a new output name for a fresh run')
    if resume_mode == 'resume-similar':
        if comm is not None or storage != 'hdf5':
            raise ValueError('UltraNest resume-similar requires serial execution and HDF5 storage')
        if not 0 <= sampler_options['warmstart_max_tau'] <= 1:
            raise ValueError('UltraNest resume-similar requires warmstart_max_tau between 0 and 1')

    _prepare_ultranest_joint_prior_run(mc, checkpoint)
    if is_root:
        print('Running UltraNest with {} MPI rank(s)'.format(comm.Get_size() if comm else 1))
        print('UltraNest run options:', run_options)
        os.makedirs(output_directory, exist_ok=True)
        if not os.path.isfile(checkpoint):
            nested_sampling_save_to_cpickle(mc)

    sampler_class = ReactiveNestedSampler
    if storage in ('tsv', 'csv'):
        class TextCheckpointSampler(ReactiveNestedSampler):
            def _check_likelihood_function(self, transform, loglike, num_test_samples):
                # Native text stores load lists; the resume check expects arrays.
                # For CSV, the native loader also assumes whitespace delimiters.
                if self.log_to_pointstore:
                    store = self.pointstore
                    if storage == 'csv' and os.path.getsize(checkpoint):
                        rows = np.loadtxt(checkpoint, delimiter=',', ndmin=2)
                        store.stack = list(enumerate(rows))
                        self.ncall = store.ncalls = len(rows)
                    else:
                        store.stack = [(index, np.asarray(row)) for index, row in store.stack]
                    store.reset()
                    store.delimiter = '\t' if storage == 'tsv' else ','
                return super()._check_likelihood_function(transform, loglike, num_test_samples)

        sampler_class = TextCheckpointSampler

    write_step_log = _stepsampler and is_root and settings.get('log', mc.step_option_defaults['log'])
    step_log = (
        open(os.path.join(output_directory, 'slice_steps.txt'), 'a') if write_step_log
        else nullcontext(False)
    )
    sampling_started = perf_counter()
    with step_log as log:
        loglike = mc.ultranest_call_batch if sampler_options['vectorized'] else mc.ultranest_call
        with warnings.catch_warnings():
            if storage == 'csv':
                warnings.filterwarnings('ignore', message='skipping unparsable line in')
            sampler = sampler_class(
                labels, loglike, transform=mc.ultranest_transform,
                log_dir=output_directory, **sampler_options,
            )
        if _stepsampler:
            sampler.stepsampler = _ultranest_step_sampler(mc, log)
            if is_root:
                print('UltraNest slice steps per sample:', sampler.stepsampler.nsteps)
        sampler.run(**run_options)

        if is_root:
            nested_sampling_save_to_cpickle(mc)
            elapsed = perf_counter() - sampling_started
            print(f'{sampler_name} completed, it took {elapsed:12.1f} seconds')
            sampler.print_results()
            sampler.plot()
            sampler.plot_trace()
            sampler.plot_run()
            nested_sampling_write_dummy_file(mc)

    return mc if return_output else None
