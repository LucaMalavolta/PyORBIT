from contextlib import nullcontext, redirect_stdout
import io
import os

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


def _prepare_ultranest_joint_prior_run(mc):
    if not mc.joint_prior_plan().groups:
        return

    checkpoint = os.path.join(mc.output_directory, 'results', 'points.hdf5')
    resuming = os.path.isfile(checkpoint)
    saved_model = None
    if resuming:
        try:
            saved_model = nested_sampling_load_from_cpickle(mc.output_directory)
        except FileNotFoundError:
            pass
    mc.prepare_joint_prior_checkpoint('UltraNest', resuming=resuming, saved_model=saved_model)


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
    if not show_status:
        run_options['viz_callback'] = False
    for name in ('frac_remain', 'max_ncalls', 'max_iters', 'cluster_num_live_points',
                 'update_interval_ncall', 'update_interval_volume_fraction'):
        if name in settings:
            run_options[name] = settings[name]
    if 'update_interval_iter_fraction' in settings:
        run_options.setdefault('update_interval_volume_fraction', settings['update_interval_iter_fraction'])

    sampler_options = {}
    for name in ('num_bootstraps', 'draw_multiple', 'ndraw_min', 'ndraw_max'):
        if name in settings:
            sampler_options[name] = settings[name]

    step_sampler = None
    if _stepsampler:
        from ultranest.stepsampler import SliceSampler, generate_mixture_random_direction

        step_sampler = SliceSampler(
            nsteps=settings.get('nsteps', 2 * mc.ndim),
            generate_direction=generate_mixture_random_direction,
            adaptive_nsteps=settings.get('adaptive_nsteps', False),
            max_nsteps=settings.get('max_nsteps', 1000),
        )

    _prepare_ultranest_joint_prior_run(mc)
    if is_root:
        print('Running UltraNest with {} MPI rank(s)'.format(comm.Get_size() if comm else 1))
        print('UltraNest run options:', run_options)
        if step_sampler is not None:
            print('UltraNest slice steps per sample:', step_sampler.nsteps)
        os.makedirs(output_directory, exist_ok=True)
        if not os.path.isfile(output_directory + 'results/points.hdf5'):
            nested_sampling_save_to_cpickle(mc)

    sampler = ReactiveNestedSampler(
        labels, mc.ultranest_call, transform=mc.ultranest_transform,
        log_dir=output_directory, resume=True, **sampler_options,
    )
    if step_sampler is not None:
        sampler.stepsampler = step_sampler
    sampler.run(**run_options)

    if is_root:
        nested_sampling_save_to_cpickle(mc)
        sampler.print_results()
        sampler.plot()
        sampler.plot_trace()
        sampler.plot_run()
        nested_sampling_write_dummy_file(mc)

    return mc if return_output else None
