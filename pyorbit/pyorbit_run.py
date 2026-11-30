from __future__ import print_function
import pyorbit
import argparse
import os
import sys
import warnings

def pyorbit_run():

    print()
    print(':::---::: PyORBIT v{0} :::---:::'.format(pyorbit.__version__))
    print()
    print('Python version in use:')
    print(sys.version)

    #print((' *** Important behaviour change in v11.1.0 *** '
    #' The mean longitude now strictly follows its definition as the sum of the argument of pericenter(omega),'
    #' the longitude of the nodes (Omega), and the mean anomaly at Tref.'
    #' The default value for the longitude of the nodes (Omega) has been changed to 180 degrees.'
    #' check the documentation for more details: https://pyorbit.readthedocs.io/ '))

    parser = argparse.ArgumentParser(prog='PyORBIT_run.py', description='PyORBIT runner')
    parser.add_argument('sampler', type=str, nargs=1, help='sampler (emcee or polychord)')
    parser.add_argument('config_file', type=str, nargs=1, help='config file')

    args = parser.parse_args()
    sampler = args.sampler[0]
    file_conf = args.config_file[0]

    config_in = pyorbit.subroutines.input_parser.yaml_parser(file_conf)

    # GPU enablement (Round 1): decide, once, from the config whether this run
    # targets a GPU. With the default `gpu: false` this is a strict no-op (JAX is
    # never touched). With `gpu: true` it forces float64, retargets JAX's default
    # backend to the GPU, and raises an actionable GPUSupportedModelError if a
    # GPU is not actually reachable. It runs here -- after the config is parsed
    # and before any sampler ever evaluates mc(theta) -- so that every JAX op
    # created afterwards (tinygp/pytransit kernels, the JAX Keplerian solver)
    # inherits the GPU as its default device.
    pyorbit.common.gpu_backend.initialize(config_in.get('parameters', {}))

    sampler_keyword = {
        'pyde': ['pyde', 'PyDE', 'pyDE', 'global', 'global_solution', 'global_optimization'],
        'multinest':['multinest', 'MultiNest', 'multi'],
        'polychord':['polychord', 'PolyChord', 'polychrod', 'poly'],
        'emcee': ['emcee', 'MCMC', 'Emcee'],
        'emcee_mpi': ['emcee_MPI', 'MCMC_MPI', 'Emcee_MPI','emcee_mpi', 'MCMC_mpi', 'Emcee_mpi'],
        'dynesty': ['dynesty', 'DyNesty', 'Dynesty', 'DYNESTY'],
        'dynesty_dryrun': ['dynesty_dryrun', 'DyNesty_dryrun', 'Dynesty_dryrun', 'DYNESTY_dryrun'],
        'dynesty_static': ['dynesty_static', 'DyNesty_static', 'Dynesty_static', 'DYNESTY_static'],
        'nestle': ['nestle', 'Nestle', 'NESTLE', 'nelste'],
        'ultranest': ['ultranest', 'UltraNest', 'Ultranest', 'ULTRANEST', 'ultra','Unest'],
        'ultranest_stepsampler': ['ultranest_stepsampler', 'UltraNest_StepSampler', 'Ultranest_Stepsampler', 'ULTRANEST_STEPSAMPLER', 'ultra_step','Unest_StepS'],
        'optimize': ['optimize', 'scipy', 'Optimize', 'OPTIMIZE'],
        'nautilus': ['nautilus', 'Nautilus', 'NAUTILUS'],
    }

    known_samplers = [alias for aliases in sampler_keyword.values() for alias in aliases]
    if sampler not in known_samplers:
        print('ERROR: unrecognized sampler "{0}"'.format(sampler))
        print('Accepted sampler keywords: {0}'.format(', '.join(sorted(known_samplers))))
        sys.exit(1)

    if sampler in sampler_keyword['pyde']:
        pyorbit.pyorbit_pyde(config_in)

    if sampler in sampler_keyword['emcee']:
        pyorbit.pyorbit_emcee(config_in)

    if sampler in sampler_keyword['emcee_mpi']:
        pyorbit.pyorbit_emcee_mpi(config_in)

    if sampler in sampler_keyword['multinest']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_multinest(config_in)

    if sampler in sampler_keyword['polychord']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_polychord(config_in)

    if sampler in sampler_keyword['dynesty']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_dynesty(config_in)

    if sampler in sampler_keyword['dynesty_dryrun']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_dynesty(config_in, run_nested=False)

    if sampler in sampler_keyword['dynesty_static']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_dynesty_static(config_in)

    if sampler in sampler_keyword['nestle']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_nestle(config_in)

    if sampler in sampler_keyword['nautilus']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_nautilus(config_in)

    if sampler in sampler_keyword['ultranest']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_ultranest(config_in)

    if sampler in sampler_keyword['ultranest_stepsampler']:
        config_in = pyorbit.subroutines.input_parser.yaml_fix_nested(config_in)
        pyorbit.pyorbit_ultranest_stepsampler(config_in)

    if sampler in sampler_keyword['optimize']:
        pyorbit.pyorbit_optimize(config_in)
