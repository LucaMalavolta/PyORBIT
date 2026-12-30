from __future__ import print_function
from pyorbit.subroutines.common import *
import pyorbit.subroutines.constants as constants
import pyorbit.subroutines.kepler_exo as kepler_exo
from packaging.version import Version

from tqdm import tqdm

__all__ = ["print_bayesian_info", "results_summary", "results_derived", "get_planet_parameters", "get_theta_dictionary", "get_model",
           "print_theta_bounds", "print_dictionary", "get_stellar_parameters", "print_integrated_ACF"]


def print_bayesian_info(mc):

    dict_bayesian_info = {}

    print()
    print('====================================================================================================')
    print('     Ids, spaces (s), boundaries (b) and priors (p) of the sampler parameters     ')
    print('====================================================================================================')
    print()

    for dataset_name, dataset in mc.dataset_dict.items():

        print('----- dataset: ', dataset_name)
        dict_bayesian_info[dataset_name] = {}
        dict_bayesian_info[dataset_name]['dataset_variables'] = print_analysis_info(dataset.sampler_parameters,
                            mc.bounds,
                            mc.spaces,
                            mc.priors,
                            dataset.prior_kind,
                            dataset.prior_pams,
                            dataset.fix_list)

        for model_name in dataset.models:
            if len(mc.models[model_name].sampler_parameters[dataset_name])==0: continue
            print('----- dataset: {0:25s} ----- model: {1:30s}'.format(dataset_name,model_name))

            dict_bayesian_info[dataset_name][model_name] = \
            print_analysis_info(mc.models[model_name].sampler_parameters[dataset_name],
                                mc.bounds,
                                mc.spaces,
                                mc.priors,
                                mc.models[model_name].prior_kind[dataset_name],
                                mc.models[model_name].prior_pams[dataset_name],
                                mc.models[model_name].fix_list[dataset_name])

    for model_name, model in mc.common_models.items():
        print('----- common model: ', model_name)
        dict_bayesian_info[model_name] = \
        print_analysis_info(model.sampler_parameters,
                            mc.bounds,
                            mc.spaces,
                            mc.priors,
                            model.prior_kind,
                            model.prior_pams,
                            model.fix_list)   


    return dict_bayesian_info

def results_summary(mc, theta,
                    skip_theta=False,
                    compute_lnprob=False,
                    chain_med=False,
                    return_samples=False,
                    is_starting_point=False,
                    is_MAP=False,
                    posterior_summary=None):
    # Function with two goals:
    # * Unfold and print out the output from theta
    # * give back a parameter name associated to each value in the result array

    sampler_percentiles, parameter_percentiles, derived_percentiles = (
        posterior_summary or ({}, {}, {}))

    if is_starting_point or is_MAP:
        fixed_warning = False
    else:
        fixed_warning = True


    print('==============================================================================================================')
    if is_starting_point:
        print('     Starting point of the sample/optimization routines    ')
    else:
        print('     Statistics on the posterior of the sampler parameters     ')

    print('==============================================================================================================')
    print()

    dict_sampler_summary = {}

    for dataset_name, dataset in mc.dataset_dict.items():

        print('----- dataset: ', dataset_name)
        dataset_percentiles = sampler_percentiles.get(dataset_name, {})
        dict_sampler_summary[dataset_name] = {}
        dict_sampler_summary[dataset_name]['dataset_variables'] = print_theta_bounds(
            dataset.sampler_parameters, theta, mc.bounds,
            posterior_percentiles=dataset_percentiles.get('dataset_variables'))
        for model_name in dataset.models:
            if len(mc.models[model_name].sampler_parameters[dataset_name])==0: continue
            print('----- dataset: {0:25s} ----- model: {1:30s}'.format(dataset_name,model_name))
            dict_sampler_summary[dataset_name][model_name] = print_theta_bounds(
                mc.models[model_name].sampler_parameters[dataset_name], theta, mc.bounds,
                posterior_percentiles=dataset_percentiles.get(model_name))

    for model_name, model in mc.common_models.items():
        print('----- common model: ', model_name)
        dict_sampler_summary[model_name] = print_theta_bounds(
            model.sampler_parameters, theta, mc.bounds,
            posterior_percentiles=sampler_percentiles.get(model_name))



    print('==============================================================================================================')
    if is_starting_point:
        print('     Starting point projected onto the model parameter space     ')
    else:
        print('     Statistics on the model parameters obtained from the posteriors samples     ')
    print('==============================================================================================================')
    print()

    dict_parameters_summary = {}

    for dataset_name, dataset in mc.dataset_dict.items():
        dict_parameters_summary[dataset_name] = {}
        dataset_percentiles = parameter_percentiles.get(dataset_name, {})

        print('----- dataset: ', dataset_name)
        parameter_values = dataset.convert(theta)
        dict_parameters_summary[dataset_name]['dataset_variables'] = print_dictionary(
            parameter_values, fixed_warning=fixed_warning,
            posterior_percentiles=dataset_percentiles.get('dataset_variables'))

        print()
        for model_name in dataset.models:
            parameter_values = mc.models[model_name].convert(
                theta, dataset_name)
            if len(parameter_values)==0: continue
            print('----- dataset: {0:25s} ----- model: {1:30s}'.format(dataset_name,model_name))
            dict_parameters_summary[dataset_name][model_name] = print_dictionary(
                parameter_values, fixed_warning=fixed_warning,
                posterior_percentiles=dataset_percentiles.get(model_name))

    for model_name, model in mc.common_models.items():
        print('----- common model: ', model_name)
        parameter_values = model.convert(theta)
        if chain_med is not False:
            recenter_pams = {}
            parameter_values_med = model.convert(chain_med)

            for par in list(OrderedSet(model.recenter_pams) & OrderedSet(parameter_values_med)):
                recenter_pams[par] = [parameter_values_med[par],
                                      model.default_bounds[par][1] - model.default_bounds[par][0]]
            dict_parameters_summary[model_name] = \
            print_dictionary(parameter_values, recenter=recenter_pams, fixed_warning=fixed_warning)

        else:
            dict_parameters_summary[model_name] = print_dictionary(
                parameter_values, fixed_warning=fixed_warning,
                posterior_percentiles=parameter_percentiles.get(model_name))

    print('==============================================================================================================')
    if is_starting_point:
        print('     Derived parameters obtained from starting point     ')
    else:
        print('     Statistics on the derived parameters obtained from the posteriors samples     ')
    print('==============================================================================================================')
    print()

    returned_samples, dict_derived_summary = get_planet_parameters(
        mc, theta, verbose=True, posterior_percentiles=derived_percentiles)

    if compute_lnprob:
        print()
        print('==============================================================================================================')
        print('     Statistics on the log-likelihood     ')
        print('==============================================================================================================')
        print()

        if len(np.shape(theta)) == 2:
            n_samples, n_values = np.shape(theta)
            logchi2_collection = np.zeros(n_samples)
            for i in range(0, n_samples):
                logchi2_collection[i] = mc(theta[i, :])
            perc0, perc1, perc2 = np.percentile(
                logchi2_collection, [15.865, 50, 84.135], axis=0)
            print(' LN probability: %12f   %12f %12f (15-84 p) ' %
                  (perc1, perc0 - perc1, perc2 - perc1))
        else:
            print(' LN probability: %12f ' % (mc(theta)))

    print()
    print('==============================================================================================================')
    print('     ----------------------------------------------------------------------------------------------------     ')
    print('==============================================================================================================')
    print()
    print()

    if return_samples:
        return returned_samples, dict_sampler_summary, dict_parameters_summary, dict_derived_summary


def get_stellar_parameters(mc, theta, warnings=True, stellar_ref=None):
    try:
        n_samplings, n_pams = np.shape(theta)
    except:
        n_samplings = 1
        n_pams = np.shape(theta)

    "Stellar mass, radius and density are pre-loaded since they are are required by most of the common models"

    """
    #TODO associate to each planet the corresponding stellar parameters
    """
    try:
        stellar_model = mc.common_models[stellar_ref]
    except:
        for model_name, model_obj in mc.common_models.items():
            if getattr(model_obj,'model_class', None) == 'star_parameters':
                stellar_model = mc.common_models[model_name]

    stellar_values = stellar_model.convert(theta)

    if 'density' not in stellar_values:

        if 'radius' not in stellar_values:
            try:
                if stellar_model.prior_kind['radius'] == 'Gaussian':
                    stellar_values['radius'] = np.random.normal(stellar_model.prior_pams['radius'][0],
                                                                stellar_model.prior_pams['radius'][1],
                                                                size=n_samplings)
            except:
                if warnings:
                    print(' *** Please provide a prior on stellar mass, radius or density *** ')
                    print()

        if 'mass' not in stellar_values:
            try:
                if stellar_model.prior_kind['mass'] == 'Gaussian':
                    stellar_values['mass'] = np.random.normal(stellar_model.prior_pams['mass'][0],
                                                              stellar_model.prior_pams['mass'][1],
                                                              size=n_samplings)
            except:
                if warnings:
                    print(' *** Please provide a prior on stellar mass, radius, or density *** ')
                    print()

        if 'mass' in stellar_values.keys() and 'radius' in stellar_values.keys():
            stellar_values['density'] = stellar_values['mass'] / \
                stellar_values['radius'] ** 3
            if warnings:
                print('Note: stellar density derived from stellar mass and radius posteriors')
                print()

    else:
        if 'mass' in stellar_values and 'radius' in stellar_values:
            if warnings:
                print('Note: stellar mass, radius and density provided independently, ')
                print('    no check for consistency among posteriors is performed')
                print()
        elif 'mass' in stellar_values:
            stellar_values['radius'] = (
                stellar_values['mass'] / stellar_values['density']) ** (1. / 3.)
            if warnings:
                print('Note: stellar radius derived from stellar mass and density posteriors')
                print()
        elif 'radius' in stellar_values:
            stellar_values['mass'] = stellar_values['radius'] ** 3. * stellar_values['density']
            if warnings:
                print('Note: stellar mass derived from stellar radius and density posteriors')
                print()

        else:
            if 'mass' in stellar_model.prior_pams and 'radius' in stellar_model.prior_pams:
                if warnings:
                    print('Note: priors on both stellar mass and radius provided independently from the measured density')
                    print('    no check for consistency with density posterior is performed')
                    print()
                if stellar_model.prior_kind['mass'] == 'Gaussian':
                        stellar_values['mass'] = np.random.normal(stellar_model.prior_pams['mass'][0],
                                                                  stellar_model.prior_pams['mass'][1],
                                                                  size=n_samplings)
                if stellar_model.prior_kind['radius'] == 'Gaussian':
                    stellar_values['radius'] = np.random.normal(stellar_model.prior_pams['radius'][0],
                                                                stellar_model.prior_pams['radius'][1],
                                                                size=n_samplings)
            elif 'mass' in stellar_model.prior_pams:
                if stellar_model.prior_kind['mass'] == 'Gaussian':
                    stellar_values['mass'] = np.random.normal(stellar_model.prior_pams['mass'][0],
                                                              stellar_model.prior_pams['mass'][1],
                                                              size=n_samplings)
                    stellar_values['radius'] = (
                        stellar_values['mass'] / stellar_values['density']) ** (1. / 3.)
                if warnings:
                    print('Note: stellar radius derived from the density posterior and the mass prior')
                    print()

            elif 'radius' in stellar_model.prior_pams:

                if stellar_model.prior_kind['radius'] == 'Gaussian':
                    stellar_values['radius'] = np.random.normal(stellar_model.prior_pams['radius'][0],
                                                                stellar_model.prior_pams['radius'][1],
                                                                size=n_samplings)
                    stellar_values['mass'] = stellar_values['radius'] ** 3. * \
                        stellar_values['density']
                if warnings:
                    print('Note: stellar radius derived from its measured density and its prior on mass')
                    print()

            else:
                if warnings:
                    print(
                        ' *** Please provide a prior either on stellar Mass or stellar Radius *** ')
                    print()

    return stellar_values


def results_derived(mc, theta):
    _, _ = get_planet_parameters(mc, theta, verbose=True)


def get_planet_parameters(mc, theta, verbose=False, posterior_percentiles=None):
    """
    Derived parameters from the Common Models are listed

    :param mc:
    :return:
    """

    has_posterior_samples = np.ndim(theta) == 2
    n_samplings = np.shape(theta)[0] if has_posterior_samples else 1

    planet_parameters = {}
    derived_percentiles = {}
    posterior_percentiles = posterior_percentiles or {}

    for common_name, common_model in mc.common_models.items():

        parameter_values = common_model.convert(theta)
        derived_parameters = {}

        if common_model.model_class == 'planet':

            stellar_ref = getattr(common_model, 'stellar_ref', None)

            stellar_parameters = get_stellar_parameters(mc,
                                                    theta,
                                                    warnings=False,
                                                    stellar_ref=stellar_ref)

            if verbose:
                print('----- common model: planet ', common_name)

            """
            Check if the eccentricity and argument of pericenter were set as free parameters or fixed by simply
            checking the size of their distribution
            """

            if Version(mc.pyorbit_version) <= Version("11.1.0"):
                default_Omega = 0.00
            else:
                default_Omega = 180.00
            if 'Omega' not in parameter_values.keys():
                parameter_values['Omega'] = default_Omega

            for par in parameter_values.keys():
                if np.size(parameter_values[par]) == 1:
                    parameter_values[par] = parameter_values[par] * \
                        np.ones(n_samplings)

            if 'a_Rs' not in parameter_values and getattr(common_model, 'use_transit_duration', False) \
                and all(par in parameter_values for par in ('T_41', 'b', 'R_Rs')):
                derived_parameters['a_Rs'] = True
                parameter_values['a_Rs'] = convert_t41_to_ars(parameter_values['T_41'],
                                                        parameter_values['b'],
                                                        parameter_values['R_Rs'],
                                                        parameter_values['P'])

            if 'a_Rs' not in parameter_values.keys() and 'density' in stellar_parameters.keys():
                derived_parameters['a_Rs'] = True
                parameter_values['a_Rs'] = convert_rho_to_ars(parameter_values['P'],
                                                        stellar_parameters['density'])

            stellar_mass = stellar_parameters.get('mass')
            if stellar_mass is not None and 'M_Me' not in parameter_values:
                if 'Me_Ms' in parameter_values:
                    parameter_values['M_Me'] = parameter_values['Me_Ms'] * stellar_mass
                    derived_parameters['M_Me'] = True
                elif 'M_Ms' in parameter_values:
                    parameter_values['M_Me'] = parameter_values['M_Ms'] * stellar_mass * constants.Msear
                    derived_parameters['M_Me'] = True

            if 'i' not in parameter_values:
                if 'i' in common_model.fix_list:
                    fixed_i, sigma_i = common_model.fix_list['i']
                    parameter_values['i'] = np.random.normal(fixed_i, sigma_i, size=n_samplings)
                    derived_parameters['i'] = True
                elif 'b' in parameter_values and 'a_Rs' in parameter_values:
                    parameter_values['i'] = convert_b_to_i(parameter_values['b'],
                                                          parameter_values['e'],
                                                          parameter_values['omega'],
                                                          parameter_values['a_Rs'])
                    derived_parameters['i'] = True
                elif 'b' not in parameter_values and (
                    'M_Me' in parameter_values or ('K' in parameter_values and stellar_mass is not None)
                ):
                    if has_posterior_samples:
                        cos_i = np.random.uniform(size=n_samplings)
                    else:
                        # Use the prior median for individual solutions (MAP, sampleMED).
                        cos_i = np.full(n_samplings, 0.5)
                    parameter_values['i'] = np.degrees(np.arccos(cos_i))
                    derived_parameters['i'] = True
                    if verbose:
                        print('Planet name {}: inclination from a uniform prior in cos(i)'.format(common_name))

            if stellar_mass is not None and 'K' in parameter_values:
                period = parameter_values['P']
                eccentricity = parameter_values['e']
                semi_amplitude = parameter_values['K']
                min_mass = kepler_exo.kepler_get_planet_mass(
                    period, semi_amplitude, eccentricity, stellar_mass, approximation_limit=0., verbose=False)

                if 'i' in parameter_values:
                    sin_i = np.abs(np.sin(np.radians(parameter_values['i'])))
                    # The RV mass function depends on K / sin(i), including when
                    # the companion mass contributes appreciably to the total mass.
                    edge_on_amplitude = np.divide(
                        semi_amplitude, sin_i, out=np.zeros_like(sin_i), where=sin_i != 0)
                    true_mass = kepler_exo.kepler_get_planet_mass(
                        period, edge_on_amplitude, eccentricity, stellar_mass, approximation_limit=0., verbose=False)
                    parameter_values['M_Me'] = np.where(sin_i != 0, true_mass, np.inf) * constants.Msear
                    derived_parameters['M_Me'] = True

            elif stellar_mass is not None and 'M_Me' in parameter_values and 'i' in parameter_values:
                parameter_values['K'] = kepler_exo.kepler_compute_rv_semiamplitude(
                    stellar_mass,
                    parameter_values['M_Me'] / constants.Msear,
                    parameter_values['P'],
                    parameter_values['i'],
                    parameter_values['e'])
                derived_parameters['K'] = True
                min_mass = kepler_exo.kepler_get_planet_mass(
                    parameter_values['P'], parameter_values['K'], parameter_values['e'],
                    stellar_mass, approximation_limit=0., verbose=False)
            else:
                min_mass = None

            if min_mass is not None:
                parameter_values['M_min_Me'] = min_mass * constants.Msear
                parameter_values['M_min_Mj'] = min_mass * constants.Msjup
                derived_parameters['M_min_Me'] = True
                derived_parameters['M_min_Mj'] = True

            if 'M_Me' in parameter_values:
                parameter_values['M_Mj'] = parameter_values['M_Me'] * (constants.Msjup / constants.Msear)
                derived_parameters['M_Mj'] = True

            if 'Tc' in parameter_values.keys():
                if 'e' in parameter_values:
                    derived_parameters['mean_long'] = True
                    parameter_values['mean_long'] = kepler_exo.kepler_compute_meanlong_from_deltaTc(parameter_values['P'],
                                                                           parameter_values['Tc'] -mc.reference_time,
                                                                           parameter_values['e'],
                                                                           parameter_values['omega'],
                                                                           parameter_values['Omega'])

                    derived_parameters['Tperi'] = True
                    parameter_values['Tperi'] = kepler_exo.kepler_compute_deltaTperi_from_deltaTc(
                        parameter_values['P'],
                        parameter_values['Tc'] - mc.reference_time,
                        parameter_values['e'],
                        parameter_values['omega']) + mc.reference_time

            elif 'mean_long' in parameter_values.keys():
                derived_parameters['Tc'] = True
                parameter_values['Tc'] = mc.reference_time + kepler_exo.kepler_compute_deltaTc_from_meanlong(parameter_values['P'],
                                                                                  parameter_values['mean_long'],
                                                                                  parameter_values['e'],
                                                                                  parameter_values['omega'],
                                                                                  parameter_values['Omega'])

                derived_parameters['Tperi'] = True
                parameter_values['Tperi'] = kepler_exo.kepler_compute_deltaTperi_from_meanlong(
                        parameter_values['P'],
                        parameter_values['mean_long'],
                        parameter_values['e'],
                        parameter_values['omega'],
                        parameter_values['Omega']) + mc.reference_time



            if 'R_Rs' in parameter_values.keys() and 'radius' in stellar_parameters.keys():
                parameter_values['R_Rj'] = parameter_values['R_Rs'] * \
                    constants.Rsjup * stellar_parameters['radius']
                derived_parameters['R_Rj'] = True

                parameter_values['R_Re'] = parameter_values['R_Rs'] * \
                    constants.Rsear * stellar_parameters['radius']
                derived_parameters['R_Re'] = True

            try:
                k = parameter_values['R_Rs']
                e = parameter_values['e']
                omega = np.radians(parameter_values['omega'])

                # Approximate eccentric transit durations from Winn (2010),
                # eqs. 14-16 (arXiv:1001.2010).
                transit_speed_correction = np.sqrt(1. - e**2) / (1. + e * np.sin(omega))
                duration_scale = parameter_values['P'] / np.pi * transit_speed_correction

                # With use_transit_duration T_41 is a sampled parameter, and it is kept as it is.
                if 'T_41' not in parameter_values:
                    parameter_values['T_41'] = duration_scale \
                        * np.arcsin(1./parameter_values['a_Rs'] *
                                    np.sqrt((1. + k)**2 - parameter_values['b']**2)
                                    / np.sin(parameter_values['i']*constants.deg2rad))
                    derived_parameters['T_41'] = True

                parameter_values['T_32'] = duration_scale \
                    * np.arcsin(1./parameter_values['a_Rs'] *
                                np.sqrt((1. - k)**2 - parameter_values['b']**2)
                                / np.sin(parameter_values['i']*constants.deg2rad))
                derived_parameters['T_32'] = True

            except:
                pass

            try:
                derived_parameters['a_AU_(M)'] = True
                parameter_values['a_AU_(M)'] = convert_PMsMp_to_a(
                    parameter_values['P'],
                    stellar_parameters['mass'],
                    parameter_values['M_Me'])
            except (KeyError, ValueError):
                pass

            try:
                derived_parameters['a_AU_(rho,R)'] = True
                parameter_values['a_AU_(rho,R)'] = convert_ars_to_a(
                    parameter_values['a_Rs'],
                    stellar_parameters['radius'])
            except (KeyError, ValueError):
                pass

            try:
                derived_parameters['insol'] = True
                parameter_values['insol]'] = \
                    convert_RTaAU_to_insol(
                        stellar_parameters['radius'],
                        stellar_parameters['temperature'],
                        parameter_values['a_AU_(rho,R)']
                    )
            except (KeyError, ValueError):
                pass

            planet_parameters[common_name] = parameter_values.copy()

            for par in planet_parameters[common_name].keys():
                if par not in derived_parameters.keys():
                    del parameter_values[par]

            if verbose:
                derived_percentiles[common_name] = print_dictionary(
                    parameter_values, fixed_warning=False,
                    posterior_percentiles=posterior_percentiles.get(common_name))

    if verbose:
        return planet_parameters, derived_percentiles
    else:
        return planet_parameters

def get_theta_dictionary(mc):
    # * give back a parameter name associated to each value in the result array

    theta_dictionary = {}
    for dataset_name, dataset in mc.dataset_dict.items():
        for par, i in dataset.sampler_parameters.items():
            try:
                theta_dictionary[dataset_name + '_' + par] = i
            except:
                theta_dictionary[repr(dataset_name) + '_' + par] = i

        for model_name in dataset.models:
            for par, i in mc.models[model_name].sampler_parameters[dataset_name].items():
                try:
                    theta_dictionary[dataset_name +
                                     '_' + model_name + '_' + par] = i
                except:
                    theta_dictionary[repr(dataset_name) +
                                     '_' + model_name + '_' + par] = i

    for model_name, model in mc.common_models.items():
        for par, i in model.sampler_parameters.items():
            theta_dictionary[model.common_ref + '_' + par] = i

    return theta_dictionary


def get_theta_dictionary_for_nautilus(mc):
    # * give back a parameter name associated to each value in the result array

    theta_info_dictionary = {}
    additional_dictionary = {}
    for dataset_name, dataset in mc.dataset_dict.items():
        for par, i in dataset.sampler_parameters.items():
            try:
                theta_info_dictionary[dataset_name + '_' + par] = (i, mc.priors[i], mc.bounds[i], mc.spaces[i])
            except:
                theta_info_dictionary[repr(dataset_name) + '_' + par] = (i, mc.priors[i], mc.bounds[i], mc.spaces[i])


        for par in dataset.prior_kind:
            if par not in dataset.sampler_parameters:
                try:
                    additional_dictionary[dataset_name + '_' + par] = (dataset.prior_kind[par], dataset.prior_pams[par])
                except:
                    additional_dictionary[repr(dataset_name) + '_' + par] = (dataset.prior_kind[par], dataset.prior_pams[par])

        for model_name in dataset.models:
            for par, i in mc.models[model_name].sampler_parameters[dataset_name].items():
                try:
                    theta_info_dictionary[dataset_name +
                                            '_' + model_name + '_' + par] = (i, mc.priors[i], mc.bounds[i], mc.spaces[i])
                except:
                    theta_info_dictionary[repr(dataset_name) +
                                            '_' + model_name + '_' + par] = (i, mc.priors[i], mc.bounds[i], mc.spaces[i])


            if dataset_name not in mc.models[model_name].prior_kind:
                continue
            for par in mc.models[model_name].prior_kind[dataset_name]:
                if par not in mc.models[model_name].sampler_parameters[dataset_name]:
                    try:
                        additional_dictionary[dataset_name +
                                            '_' + model_name + '_' + par] = (mc.models[model_name].prior_kind[dataset_name][par],
                                                                            mc.models[model_name].prior_pams[dataset_name][par])
                    except:
                        additional_dictionary[repr(dataset_name) +
                                            '_' + model_name + '_' + par] = (mc.models[model_name].prior_kind[dataset_name][par],
                                                                            mc.models[model_name].prior_pams[dataset_name][par])

    for model_name, model in mc.common_models.items():
        for par, i in model.sampler_parameters.items():
            theta_info_dictionary[model.common_ref + '_' + par] = (i, mc.priors[i], mc.bounds[i], mc.spaces[i])

        for par in model.prior_kind:
            if par not in model.sampler_parameters:
                additional_dictionary[model.common_ref + '_' + par] = (model.prior_kind[par], model.prior_pams[par])

    return theta_info_dictionary, additional_dictionary


def get_model(mc, theta, bjd_dict, **kwargs):
    model_out = {}
    model_x0 = {}

    delayed_lnlk_computation = {}

    progress_bar = kwargs.get('progress_bar', True)

    if mc.dynamical_model is not None:
        """ check if any keyword ahas get the output model from the dynamical tool
        we must do it here because all the planet are involved"""

        print('Computation of the dynamical model, it may take a while...')
        dynamical_output_x0 = mc.dynamical_model.compute(
            mc, theta, bjd_dict['combined']['x_plot'])
        dynamical_output = mc.dynamical_model.compute(mc, theta)
        print()
    
    for dataset_name, dataset in mc.dataset_dict.items():

        if not getattr(dataset, 'compute_plot', True):
            continue

        x0_plot = bjd_dict[dataset_name]['x0_plot']
        use_model_grid = getattr(dataset, 'compute_model_plot', True)

        n_input = np.size(x0_plot)
        model_out[dataset_name] = {}
        model_x0[dataset_name] = {}
        dataset.model_reset()

        additive_model = np.zeros(np.size(x0_plot))
        unitary_model = np.zeros(np.size(x0_plot))
        external_model = np.zeros(np.size(x0_plot))
        buffer_model = np.zeros(np.size(x0_plot))
        normalization_model = None

        parameter_values = dataset.convert(theta)
        dataset.compute(parameter_values)

        for model_name in dataset.models:
            if getattr(mc.models[model_name], 'parent_model', None) is not None:
                continue

            parameter_values = {}

            for common_ref in mc.models[model_name].common_ref:
                parameter_values.update(
                    mc.common_models[common_ref].convert(theta))

            #TODO: remove try-except starting from PyORBIT version 12 !!
            try:
                for planet_name in mc.models[model_name].multiple_planets:
                    parameter_values.update(
                        mc.common_models[planet_name].convert_with_name(theta, planet_name))
            except TypeError:
                pass

            parameter_values.update(
                mc.models[model_name].convert(theta, dataset_name))

            if getattr(mc.models[model_name], 'jitter_model', False):
                dataset.jitter += mc.models[model_name].compute(
                    parameter_values, dataset)
                continue

            if getattr(mc.models[model_name], 'systematic_model', False):
                dataset.additive_model += mc.models[model_name].compute(
                    parameter_values, dataset)

        model_out[dataset_name]['systematics'] = dataset.additive_model.copy()
        model_out[dataset_name]['jitter'] = dataset.jitter.copy()
        model_out[dataset_name]['complete'] = np.zeros(
            dataset.n, dtype=np.double)
        model_out[dataset_name]['time_independent'] = np.zeros(
            dataset.n, dtype=np.double)

        model_x0[dataset_name]['complete'] = np.zeros(n_input, dtype=np.double)

        if 'none' in dataset.models or 'None' in dataset.models:
            continue
        if not dataset.models:
            continue

        logchi2_gp_model = None
        parent_planets = {}

        for model_name in dataset.models:
            model = mc.models[model_name]
            parent_name = getattr(model, 'parent_model', None)
            parameter_values = {}
            for common_ref in model.common_ref:
                parameter_values.update(
                    mc.common_models[common_ref].convert(theta))

            if parent_name is not None and getattr(model, 'requires_secondary_star', False):
                parameter_values.update(
                    mc.common_models[model.binary_ref].convert_with_name(theta, 'bin'))

            for planet_name in getattr(model, 'multiple_planets', None) or ():
                parameter_values.update(
                    mc.common_models[planet_name].convert_with_name(theta, planet_name))

            parameter_values.update(model.convert(theta, dataset_name))

            if parent_name is not None:
                planet_ref = model.planet_ref
                parameter_values.update(
                    mc.common_models[planet_ref].convert_with_name(theta, planet_ref))
                model.update_parameter_values(parameter_values, planet_ref)

                parent = mc.parent_models[parent_name]
                if parent_name not in parent_planets:
                    parent_planets[parent_name] = []
                    parent.parameter_values.clear()
                parent.parameter_values.update(parameter_values)
                parent_planets[parent_name].append(planet_ref)
                continue

            if getattr(model, 'internal_likelihood', False):
                logchi2_gp_model = model_name
                continue

            #if getattr(dataset, 'dynamical', False):
            #    dataset.external_model = dynamical_output[dataset_name]
            #    external_model = dynamical_output_x0[dataset_name].copy()
            #    model_out[dataset_name]['dynamical'] = dynamical_output[dataset_name].copy()
            #    model_x0[dataset_name]['dynamical'] = dynamical_output_x0[dataset_name].copy()

            if getattr(dataset, 'dynamical', False) and getattr(mc.models[model_name], 'dynamical_model', False):
                if dataset.kind == 'photometry' :

                    #buffer_model = mc.models[model_name].compute_dynamical(parameter_values, dataset, dynamical_output[dataset_name], x0_input=x0_plot)
                    #dataset.buffer_model = mc.models[model_name].compute_dynamical(parameter_values, dataset, dynamical_output[dataset_name])

                    model_out[dataset_name][model_name] = mc.models[model_name].compute_dynamical(parameter_values, dataset, dynamical_output[dataset_name])
                    model_x0[dataset_name][model_name] = mc.models[model_name].compute_dynamical(parameter_values, dataset, dynamical_output_x0[dataset_name], x0_input=x0_plot)

                else:
                    dataset.external_model = dynamical_output[dataset_name]
                    external_model = dynamical_output_x0[dataset_name].copy()

                    model_out[dataset_name][model_name] = 0.
                    model_x0[dataset_name][model_name] = 0.

                    #model_out[dataset_name][model_name] = dynamical_output[dataset_name].copy()
                    #model_x0[dataset_name][model_name] = dynamical_output_x0[dataset_name].copy()


            else:
                model_out[dataset_name][model_name] = mc.models[model_name].compute(
                    parameter_values, dataset)

                if getattr(mc.models[model_name], 'time_independent_model', False):
                    model_x0[dataset_name][model_name] = np.zeros(
                        np.size(x0_plot), dtype=np.double)
                    model_out[dataset_name]['time_independent'] += mc.models[model_name].compute(
                        parameter_values, dataset)
                elif use_model_grid:
                    model_x0[dataset_name][model_name] = mc.models[model_name].compute(
                        parameter_values, dataset, x0_plot)
                else:
                    model_x0[dataset_name][model_name] = np.copy(model_out[dataset_name][model_name])

            if getattr(mc.models[model_name], 'systematic_model', False):
                continue

            if getattr(mc.models[model_name], 'jitter_model', False):
                continue

            if getattr(mc.models[model_name], 'unitary_model', False):
                dataset.unitary_model += model_out[dataset_name][model_name]
                unitary_model += model_x0[dataset_name][model_name]

                if dataset.normalization_model is None:
                    dataset.normalization_model = np.ones(
                        dataset.n, dtype=np.double)
                    normalization_model = np.ones(
                        np.size(x0_plot), dtype=np.double)

            elif getattr(mc.models[model_name], 'normalization_model', False):
                if dataset.normalization_model is None:
                    dataset.normalization_model = np.ones(
                        dataset.n, dtype=np.double)
                    normalization_model = np.ones(
                        np.size(x0_plot), dtype=np.double)
                dataset.normalization_model *= model_out[dataset_name][model_name]
                normalization_model *= model_x0[dataset_name][model_name]

            else:
                dataset.additive_model += model_out[dataset_name][model_name]
                additive_model += model_x0[dataset_name][model_name]

        for parent_name, planet_list in parent_planets.items():
            parent = mc.parent_models[parent_name]
            if getattr(parent, 'external_dataset', False):
                continue

            try:
                parent.precompute(planet_list, dataset)
                observed_model = parent.compute(planet_list, dataset)
                if use_model_grid:
                    grid_model = parent.compute(planet_list, dataset, x0_plot)
                else:
                    # Gaia needs the scan geometry stored at each observed epoch.
                    grid_model = np.copy(observed_model)
            finally:
                parent.reset_precompute()

            model_out[dataset_name][parent_name] = observed_model
            model_x0[dataset_name][parent_name] = grid_model

            if dataset.normalization_model is None and (parent.unitary_model or parent.normalization_model):
                dataset.normalization_model = np.ones(dataset.n, dtype=np.double)
                normalization_model = np.ones(n_input, dtype=np.double)

            if parent.unitary_model:
                dataset.unitary_model += observed_model
                unitary_model += grid_model
            elif parent.normalization_model:
                dataset.normalization_model *= observed_model
                normalization_model *= grid_model
            else:
                dataset.additive_model += observed_model
                additive_model += grid_model

        dataset.compute_model()
        dataset.compute_residuals()


        model_x0[dataset_name]['complete'] += dataset.compute_model_from_arbitrary_datasets(additive_model,
                                                                                            unitary_model,
                                                                                            normalization_model,
                                                                                            external_model)
        model_out[dataset_name]['complete'] += dataset.model

        """ Gaussian Process check MUST be the last one or the program will fail
         that's because for the GP to work we need to know the _deterministic_ part of the model
         (i.e. the theoretical values you get when you feed your model with the parameter values) """
        if logchi2_gp_model:
            parameter_values = {}
            try:
                for common_ref in mc.models[logchi2_gp_model].common_ref:
                    parameter_values.update(
                        mc.common_models[common_ref].convert(theta))
            except:
                pass

            parameter_values.update(
                mc.models[logchi2_gp_model].convert(theta, dataset.name_ref))

            if hasattr(mc.models[logchi2_gp_model], 'delayed_lnlk_computation'):
                mc.models[logchi2_gp_model].add_internal_dataset(parameter_values, dataset)
                delayed_lnlk_computation[dataset.name_ref] = logchi2_gp_model

            else:

                model_out[dataset_name][logchi2_gp_model] = \
                    mc.models[logchi2_gp_model].sample_predict(parameter_values, dataset)
                model_out[dataset_name]['complete'] += model_out[dataset_name][logchi2_gp_model]

                """ Attempt to avoid RAM overflow
                """
                x0_len = len(x0_plot)

                plot_split_threshold = kwargs.get('plot_split_threshold', 10000)
                low_ram_plot = kwargs.get('low_ram_plot', False)
                compute_gp_variance = kwargs.get('compute_gp_variance', False)

                #if (x0_len * dataset.n) > ram_occupancy:
                if (x0_len > plot_split_threshold) or low_ram_plot:

                    x0_out = np.empty(x0_len)
                    x0_var = np.zeros(x0_len)

                    if dataset.n < plot_split_threshold/10.:

                        array_length = int(x0_len / dataset.n)

                        if low_ram_plot:
                            array_length = dataset.n
                        elif plot_split_threshold < array_length:
                            array_length = plot_split_threshold
                    else:
                        if low_ram_plot:
                            array_length = int(plot_split_threshold / 10.0)
                        else:
                            array_length = plot_split_threshold

                    id_start = 0
                    id_end = array_length

                    max_iterations = x0_len//array_length + 1

                    print('Dataset under analysis: {0:25s} - GP model: {1:30s}'.format(dataset_name, logchi2_gp_model))
                    print('    Splitting the plot array to allow GP prediction of extended datasets, it may take a while...')
                    print('    # {0:d} chunks with {1:d} data points in each chunk'.format(max_iterations, array_length))
                    print('    Check the documentation if the code is taking too long or if it crashes...')

                    try:
                        mc.models[logchi2_gp_model].sample_predict_prepare_kernel(parameter_values, dataset)
                        internal_kernel = True
                    except Exception as e:
                        internal_kernel = False
                        #print(f"Error occurred while preparing GP kernel for {dataset_name}: {e}")

                    if progress_bar:

                        for i_gp in tqdm(range(max_iterations)):

                            if (id_end+array_length >= x0_len):
                                id_end = x0_len   # to the end: [id_start:-1] left the last point out
                            x0_temp = x0_plot[id_start:id_end]

                            if compute_gp_variance:
                                if internal_kernel:
                                    x0_out[id_start:id_end], x0_var[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict_internal(
                                        dataset, x0_temp, return_variance=compute_gp_variance)
                                else:
                                    x0_out[id_start:id_end], x0_var[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict(
                                        parameter_values, dataset, x0_temp, return_variance=compute_gp_variance)
                            else:

                                if internal_kernel:
                                    x0_out[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict_internal(
                                        dataset, x0_temp, return_variance=compute_gp_variance)
                                else:
                                    x0_out[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict(
                                        parameter_values, dataset, x0_temp, return_variance=compute_gp_variance)

                            if id_end >= x0_len: break

                            id_start += array_length
                            id_end += array_length
                    else:
                        for i_gp in range(max_iterations):

                            if (id_end+array_length >= x0_len):
                                id_end = x0_len   # to the end: [id_start:-1] left the last point out

                            x0_temp = x0_plot[id_start:id_end]

                            if compute_gp_variance:
                                if internal_kernel:
                                    x0_out[id_start:id_end], x0_var[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict_internal(
                                        dataset, x0_temp, return_variance=compute_gp_variance)
                                else:
                                    x0_out[id_start:id_end], x0_var[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict(
                                        parameter_values, dataset, x0_temp, return_variance=compute_gp_variance)
                            else:

                                if internal_kernel:
                                    x0_out[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict_internal(
                                        dataset, x0_temp, return_variance=compute_gp_variance)
                                else:
                                    x0_out[id_start:id_end] = \
                                        mc.models[logchi2_gp_model].sample_predict(
                                        parameter_values, dataset, x0_temp, return_variance=compute_gp_variance)

                            if id_end >= x0_len: break

                            id_start += array_length
                            id_end += array_length

                else:
                    print('Dataset under analysis: {0:20s} - GP model: {1:30s}'.format(dataset_name, logchi2_gp_model))
                    print('     computing GP prediction for the whole temporal range, it may take a while...')


                    if compute_gp_variance:
                        x0_out, x0_var = \
                        mc.models[logchi2_gp_model].sample_predict(
                            parameter_values, dataset, x0_plot, return_variance=compute_gp_variance)
                    else:
                        x0_out = \
                        mc.models[logchi2_gp_model].sample_predict(
                            parameter_values, dataset, x0_plot, return_variance=compute_gp_variance)
                        x0_var = np.zeros_like(x0_out)

                print('     Storing results.')
                model_x0[dataset_name][logchi2_gp_model] = x0_out

                # sample_predict returns the standard deviation of the prediction
                model_x0[dataset_name][logchi2_gp_model + '_std'] = x0_var
                model_x0[dataset_name]['complete'] += model_x0[dataset_name][logchi2_gp_model]
                print('     Model results stored.')

    for dataset_name, logchi2_gp_model in delayed_lnlk_computation.items():

        """ parameter_values is embedded in mc.dataset_dict[dataset_name]
            dictionary
        """
        model_out[dataset_name][logchi2_gp_model] = \
            mc.models[logchi2_gp_model].sample_predict(mc.dataset_dict[dataset_name])

        model_out[dataset_name]['complete'] += model_out[dataset_name][logchi2_gp_model]

        """ Attempt to avoid RAM overflow
        """

        x0_plot = bjd_dict[dataset_name]['x0_plot']
        x0_len = len(x0_plot)

        plot_split_threshold = kwargs.get('plot_split_threshold', 10000)
        low_ram_plot = kwargs.get('low_ram_plot', False)
        compute_gp_variance = kwargs.get('compute_gp_variance', False)


        #if (6* x0_len * dataset.n * len(delayed_lnlk_computation)**2) > ram_occupancy:
        if (x0_len > plot_split_threshold) or low_ram_plot:

            x0_out = np.empty(x0_len)
            x0_var = np.zeros(x0_len)

            if dataset.n < plot_split_threshold/10.:

                array_length = int(x0_len / dataset.n)

                if low_ram_plot:
                    array_length = dataset.n
                elif plot_split_threshold < array_length:
                    array_length = plot_split_threshold
            else:
                if low_ram_plot:
                    array_length = int(plot_split_threshold / 10.0)
                else:
                    array_length = plot_split_threshold

            id_start = 0
            id_end = array_length

            max_iterations = x0_len//array_length + 1

            print('Dataset under analysis: {0:25s} - GP model: {1:30s}'.format(dataset_name, logchi2_gp_model))
            print('     Splitting the plot array to allow GP prediction of extended datasets, it may take a while...')
            print('     # {0:d} chunks of {1:d} data points in each chunk'.format(max_iterations, array_length))
            print('     Check the documentation if the code is taking too long or if it crashes...')

            if progress_bar:

                for i_gp in tqdm(range(max_iterations)):

                    #print("{0:4.1f}%".format(100/max_iterations*i_gp), end = '')

                    if (id_end+array_length >= x0_len):
                        id_end = x0_len   # to the end: [id_start:-1] left the last point out

                    x0_temp = x0_plot[id_start:id_end]

                    if compute_gp_variance:
                        x0_out[id_start:id_end], x0_var[id_start:id_end] = \
                            mc.models[logchi2_gp_model].sample_predict(
                            mc.dataset_dict[dataset_name], x0_temp, return_variance=True)
                    else:
                        x0_out[id_start:id_end] = \
                            mc.models[logchi2_gp_model].sample_predict(
                            mc.dataset_dict[dataset_name], x0_temp, return_variance=False)

                    if id_end >= x0_len: break

                    id_start += array_length
                    id_end += array_length

            else:
                for i_gp in range(max_iterations):

                    #print("{0:4.1f}%".format(100/max_iterations*i_gp), end = '')

                    if (id_end+array_length >= x0_len):
                        id_end = x0_len   # to the end: [id_start:-1] left the last point out

                    x0_temp = x0_plot[id_start:id_end]

                    if compute_gp_variance:
                        x0_out[id_start:id_end], x0_var[id_start:id_end] = \
                            mc.models[logchi2_gp_model].sample_predict(
                            mc.dataset_dict[dataset_name], x0_temp, return_variance=True)
                    else:
                        x0_out[id_start:id_end] = \
                            mc.models[logchi2_gp_model].sample_predict(
                            mc.dataset_dict[dataset_name], x0_temp, return_variance=False)

                    if id_end >= x0_len: break

                    id_start += array_length
                    id_end += array_length

            #print('   ...Done')
        else:
            print('     computing GP prediction for the whole temporal range, it may take a while...')

            if compute_gp_variance:
                x0_out, x0_var = \
                mc.models[logchi2_gp_model].sample_predict(
                    mc.dataset_dict[dataset_name], x0_plot, return_variance=True)
            else:
                x0_out = \
                mc.models[logchi2_gp_model].sample_predict(
                    mc.dataset_dict[dataset_name], x0_plot, return_variance=False)
                x0_var = np.zeros_like(x0_out)


        #model_x0[dataset_name][logchi2_gp_model], var = \
        #    mc.models[logchi2_gp_model].sample_predict(
        #        mc.dataset_dict[dataset_name], x0_plot, return_variance=True)

        print('     Storing results.')
        model_x0[dataset_name][logchi2_gp_model] = x0_out
        model_x0[dataset_name][logchi2_gp_model + '_std'] = x0_var
        model_x0[dataset_name]['complete'] += model_x0[dataset_name][logchi2_gp_model]
        print('     Model results stored.')
    # workaround to avoid memory leaks from GP module
    # gc.collect()

    if np.shape(model_out) == 1:
        return model_out * np.ones(), model_x0

    else:
        return model_out, model_x0


def print_theta_bounds(i_dict, theta, bounds, posterior_percentiles=None):
    format_string = '{0:12s}  {1:4d}  {2:12f} [{3:10.4f}, {4:10.4f}]'

    dict_out = {}
    posterior_percentiles = posterior_percentiles or {}

    for par, i in i_dict.items():
        if len(np.shape(theta)) == 2:
            percentiles = dict_out[par] = compute_percentiles(theta[:, i])
            value = percentiles[3]
        else:
            value = dict_out[par] = theta[i]
            percentiles = posterior_percentiles.get(par)
            if percentiles is None:
                print(format_string.format(par, i, value, bounds[i, 0], bounds[i, 1]))
                continue

        lower_offset = percentiles[2] - value
        upper_offset = percentiles[4] - value
        s0, s1 = return_significant_figures(value, lower_offset, upper_offset)
        format_string_long = '{0:12s}  {1:4d}  {2:12.'+repr(max(s0,s1))+'f} {3:12.'+repr(s0)+'f} {4:12.'+repr(s1)+'f}   (15-84 p)   [{5:10.4f}, {6:10.4f}]'
        print(format_string_long.format(
            par, i, value, lower_offset, upper_offset, bounds[i, 0], bounds[i, 1]))
    print()
    return dict_out


def print_analysis_info(i_dict, bounds, spaces, priors, additional_kind, additonal_pams, fixed_pams):
    format_string_v1 = '{0:26s}  id:{1:4d}  s:{2:11s} b:[{3:12.4f}, {4:12.4f}]   p:{5:s}  '
    format_string_v2 = '{0:26s}  derived (no id, space, bound) {1:25s} p:{2:s}  '
    format_string_v3 = '{0:26s}  fixed (no id, space, bound) {1:27s} p:{2:s}  '
    dict_output = {}

    for par, i in i_dict.items():
        print(format_string_v1.format(
                par, i, spaces[i], bounds[i, 0], bounds[i, 1],priors[i][0]), priors[i][1])
        dict_output[par] = {
            'theta_index': i,
            'spaces': spaces[i],
            'boundaries': [bounds[i, 0], bounds[i, 1]],
            'prior_type': priors[i][0],
            'prior_pam': priors[i][1]
        }

    for par in additional_kind:

        if par in fixed_pams:
            print(format_string_v3.format(par, '', 'Fixed'), fixed_pams[par])
            dict_output[par] = {
                'additional_kind': 'Fixed',
                'additonal_pams': fixed_pams[par],
            }
        elif par not in i_dict:
            print(format_string_v2.format(par, '', additional_kind[par]), additonal_pams[par])
            dict_output[par] = {
                'additional_kind': additional_kind[par],
                'additonal_pams': additonal_pams[par],
            }


    print()
    return dict_output


def return_significant_figures(perc0, perc1=None, perc2=None, are_percentiles=False):

        if perc1==None and perc2==None:
            if np.isnan(perc0):
                return 0

            abs_value = np.abs(perc0)
            if abs_value > 10.:
                return 6
            elif  abs_value > 1:
                return 6
            elif abs_value == 0:
                return 2
            else:
                return 6
                #x1 = np.log10(abs_value)
                #return int(np.ceil(abs(x1))+1)

        elif perc2==None:
            if np.isnan(perc0) or np.isnan(perc1):
                return 0
            value_err = np.abs(perc1)

            if value_err > 10. or value_err > 10.:
                return 0
            elif  value_err > 1. or value_err > 1.:
                return 1
            else:
                x0 = np.log10(value_err)
                return int(np.ceil(abs(x0))+1)
        else:
            if np.isnan(perc0) or np.isnan(perc1) or np.isnan(perc2):
                return 2, 2

            if are_percentiles:
                minus_err = np.abs(perc0 - perc1)
                plus_err = np.abs(perc2 - perc1)
            else:
                minus_err = np.abs(perc1)
                plus_err = np.abs(perc2)


            if minus_err > 10.:
                sig_minus = 0
            elif minus_err > 1.:
                sig_minus = 1
            else:
                try:
                    x0 = np.log10(minus_err)
                    sig_minus = int(np.ceil(abs(x0))+1)
                except OverflowError:
                    sig_minus = 6

            if plus_err > 10.:
                sig_plus = 0
            elif plus_err > 1.:
                sig_plus = 1
            else:
                try:
                    x0 = np.log10(plus_err)
                    sig_plus = int(np.ceil(abs(x0))+1)
                except OverflowError:
                    sig_plus = 6

            return sig_minus, sig_plus

def print_dictionary(parameter_values, recenter=[], fixed_warning=True, posterior_percentiles=None):
    format_boundary = 0.00001
    dict_out = {}
    posterior_percentiles = posterior_percentiles or {}
    for par_names, par_vals in parameter_values.items():
        is_distribution = np.size(par_vals) > 1
        percentiles = posterior_percentiles.get(par_names)
        if is_distribution or np.size(percentiles) > 1:
            if not is_distribution:
                dict_out[par_names] = par_vals
                perc0, perc1, perc2 = (
                    percentiles[2], np.asarray(par_vals).item(), percentiles[4])
            elif par_names in recenter:
                move_back = (
                    par_vals > recenter[par_names][0] + recenter[par_names][1] / 2.)
                move_forw = (
                    par_vals < recenter[par_names][0] - recenter[par_names][1] / 2.)
                par_vals_recentered = par_vals.copy()
                par_vals_recentered[move_back] -= recenter[par_names][1]
                par_vals_recentered[move_forw] += recenter[par_names][1]
                perc0, perc1, perc2 = np.percentile(
                    par_vals_recentered, [15.865, 50, 84.135], axis=0)

                dict_out[par_names] = compute_percentiles(par_vals_recentered)

            else:
                dict_out[par_names] = compute_percentiles(par_vals)
                perc0, perc1, perc2 = np.percentile(
                    par_vals, [15.865, 50, 84.135], axis=0)

            s0, s1 = return_significant_figures(perc0, perc1, perc2, are_percentiles=True)

            """
            if np.abs(perc1) < format_boundary or \
                    np.abs(perc0 - perc1) < format_boundary or \
                    np.abs(perc2 - perc1) < format_boundary:#0

                format_string_long_exp = '{0:12s}   {1:15e} {2:12.2e} {3:12.2e} (15-84 p)'

                print(format_string_long_exp.format(
                    par_names, perc1, perc0 - perc1, perc2 - perc1))
            else:

                format_string_long = '{0:12s}   {1:15.'+repr(max(s0,s1))+'f} {2:12.'+repr(s0)+'f} {3:12.'+repr(s1)+'f} (15-84 p)'

                print(format_string_long.format(
                    par_names, perc1, perc0 - perc1, perc2 - perc1))

            """
            format_string_long = '{0:12s}   {1:15.'+repr(max(s0,s1))+'f} {2:12.'+repr(s0)+'f} {3:12.'+repr(s1)+'f}    (15-84 p)'
            print(format_string_long.format(par_names, perc1, perc0 - perc1, perc2 - perc1))

        else:

            try:
                par_temp = par_vals[0]
            except:
                par_temp = par_vals

            dict_out[par_names] =  par_vals

            s0 = return_significant_figures(par_temp)
            if fixed_warning:
                format_string = '{0:12s}   {1:15.'+repr(s0)+'f}                              [fixed]'
            else:
                format_string = '{0:12s}   {1:15.'+repr(s0)+'f} '

            print(format_string.format(par_names, par_temp))

    print()
    return dict_out


def _acf_tau(series, i_sam, c, block=16):
    """Integrated autocorrelation time of one parameter from the first ``i_sam`` saved steps of all walkers.

    ``series`` has shape (walkers, steps), C-contiguous.  The same operations, in the same order, as the loop

        for i_cha: integrated_part += emcee.autocorr.function_1d(chain[:i_sam, i_cha, i_dim])

    followed by the window search, so the value is the same number; the transforms of ``block`` walkers go through
    one numpy call instead of one call per walker, with the zero padding written out so that numpy can transform
    several rows at once (1.6 times faster on one core; only used when it reproduces the single-row transform to
    the bit, see ``_acf_block_is_exact``).
    """
    from emcee.autocorr import auto_window, next_pow_two

    n_cha = series.shape[0]
    n = next_pow_two(i_sam)
    integrated_part = np.zeros(i_sam)
    for start in range(0, n_cha, block):
        x = series[start:start + block, :i_sam]
        padded = np.zeros((x.shape[0], 2 * n), dtype=complex)
        padded[:, :i_sam] = x - np.mean(x, axis=1)[:, None]
        f = np.fft.fft(padded, axis=1)
        acf = np.fft.ifft(f * np.conjugate(f), axis=1)[:, :i_sam].real
        acf /= acf[:, 0].copy()[:, None]
        for row in acf:
            integrated_part += row
    integrated_part /= (1.*n_cha)
    taus = 2.0 * np.cumsum(integrated_part) - 1.0
    return taus[auto_window(taus, c)]


_ACF_BLOCK_EXACT = None


def _acf_block_is_exact():
    """True if numpy transforms a block of rows to the same bits as row by row (checked once per process)."""
    global _ACF_BLOCK_EXACT
    if _ACF_BLOCK_EXACT is None:
        from emcee.autocorr import function_1d

        rng = np.random.RandomState(12345)
        series = np.cumsum(rng.standard_normal((40, 700)), axis=1)
        exact = True
        for i_sam in (300, 512, 700):
            reference = np.zeros(i_sam)
            for i_cha in range(series.shape[0]):
                reference += function_1d(series[i_cha, :i_sam])
            reference /= (1.*series.shape[0])
            taus = 2.0 * np.cumsum(reference) - 1.0
            from emcee.autocorr import auto_window
            exact = exact and (taus[auto_window(taus, 5)] == _acf_tau(series, i_sam, 5))
        _ACF_BLOCK_EXACT = bool(exact)
    return _ACF_BLOCK_EXACT


_ACF_SHARED = None


def _acf_trace_column(i_dim):
    """One column of the autocorrelation trace (one parameter, all chain lengths); reads the chain from the
    module variable set by ``_acf_trace``, so that forked workers use the copy of the parent."""
    swapped_chains, i_sampler, c, block = _ACF_SHARED
    series = np.ascontiguousarray(swapped_chains[:, :, i_dim].T)
    column = np.empty(len(i_sampler))
    for id_sam, i_sam in enumerate(i_sampler):
        column[id_sam] = _acf_tau(series, int(i_sam), c, block)
    return column


def _acf_trace(swapped_chains, i_sampler, c, workers=1):
    """``acf_trace[id_sam, i_dim]``: integrated autocorrelation time of every parameter from the first
    ``i_sampler[id_sam]`` saved steps.  The numbers of the original double loop of ``print_integrated_ACF``
    (every value depends on its own chain segment only).  With ``workers`` > 1 the parameters are spread over
    forked processes: they read the chain of the parent without a copy and use numpy only (threads gain little
    here: many short numpy calls).  Any problem with the processes: computed in this process instead."""
    global _ACF_SHARED
    n_dim = swapped_chains.shape[2]
    block = 16 if _acf_block_is_exact() else 1
    workers = max(1, min(int(workers), n_dim))
    _ACF_SHARED = (swapped_chains, i_sampler, c, block)
    try:
        columns = None
        if workers > 1:
            import multiprocessing
            import sys
            import warnings

            try:
                sys.stdout.flush()
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', DeprecationWarning)      # "fork() in a multi-threaded process"
                    with multiprocessing.get_context('fork').Pool(workers) as pool:
                        columns = pool.map(_acf_trace_column, range(n_dim), chunksize=1)
            except Exception as error:
                print('autocorrelation trace: no worker processes ({0}: {1}); computed in this process'.format(
                    type(error).__name__, error))
                columns = None
        if columns is None:
            columns = [_acf_trace_column(i_dim) for i_dim in range(n_dim)]
    finally:
        _ACF_SHARED = None
    return np.stack(columns, axis=1)


def print_integrated_ACF(sampler_chain, theta_dict, nthin, workers=None):
    """``workers``: number of processes for the autocorrelation trace (default: environment variable
    PYORBIT_ACF_WORKERS, else 1).  The printed and returned numbers do not depend on it."""

    from emcee.autocorr import integrated_time, function_1d, AutocorrError, auto_window

    if workers is None:
        import os
        workers = int(os.environ.get("PYORBIT_ACF_WORKERS", "1"))
    # if not emcee.__version__[0] == '3': return

    swapped_chains = np.swapaxes(sampler_chain, 1, 0)

    print()
    print('Computing the autocorrelation time of the chains')

    dict_output = {}

    try:
        tolerance = 50
        integrated_ACF = integrated_time(
            swapped_chains, tol=tolerance, quiet=False)
        print()
        print('The chains are more than 50 times longer than the ACF, the estimate can be trusted')

    except (AutocorrError):
        tolerance = 20
        print()
        print('***** WARNING ******')
        print('The integrated autocorrelation time cannot be reliably estimated')
        print('likely the chains are too short, and ACF analysis is not fully reliable')
        print('emcee.autocorr.integrated_time tolerance lowered to 20')
        print('If you still get a warning, you should drop these results entirely')
        integrated_ACF = integrated_time(
            swapped_chains, tol=tolerance, quiet=True)
    except (NameError, TypeError):
        print()
        print('Old version of emcee, this function is not implemented')
        print()
        return None, None, None, None, None

    dict_output['tolerance'] = tolerance

    """ computing the autocorrelation time every 1000 steps, skipping the first 5000 """

    n_sam = swapped_chains.shape[0]
    n_cha = swapped_chains.shape[1]
    n_dim = swapped_chains.shape[2]
    try:
        acf_len = int(np.nanmax(integrated_ACF))  # 1000//nthin
    except:
        print('Error in computing the maximum integrated ACF, skipped ')
        print()
        dict_output['error'] = 'Error in computing the maximum integrated ACF, skipped '
        return None, None, None, None, dict_output

    if acf_len==0:
        print('Error in computing integrated ACF, chains too short, skipped ')
        print()
        dict_output['error'] = 'Error in computing integrated ACF, chains too short, skipped '
        return None, None, None, None, dict_output

    c = 5
    dict_output['c_value'] = c
    dict_output['nthin'] = nthin

    if n_sam > acf_len*tolerance:

        acf_previous = np.ones(n_dim)
        acf_current = np.ones(n_dim)
        acf_counter = np.zeros(n_dim, dtype=np.int64)
        acf_converged_at = np.zeros(n_dim, dtype=np.int64) - 1

        i_sampler = np.arange(acf_len*3, n_sam, acf_len, dtype=np.int64)

        # every value of the trace depends on its own chain segment only: all of them first (in worker processes), then the
        # sequential convergence bookkeeping, unchanged
        acf_trace = _acf_trace(swapped_chains, i_sampler, c, workers)
        acf_diff = np.full(acf_trace.shape, np.inf)

        for id_sam, i_sam in enumerate(i_sampler):

            acf_previous = 1.*acf_current
            acf_current = acf_trace[id_sam, :] * 1.
            # Only compare positive, finite autocorrelation times.
            valid_acf = (
                np.isfinite(acf_current) & (acf_current > 0.0)
                & np.isfinite(acf_previous) & (acf_previous > 0.0)
            )
            acf_diff[id_sam, valid_acf] = (
                np.abs(acf_current[valid_acf] - acf_previous[valid_acf])
                / acf_current[valid_acf]
            )

            converged = (i_sam > integrated_ACF*tolerance) \
                & (acf_diff[id_sam, :] < 0.01) \
                & (acf_converged_at < 0.)

            acf_counter[converged] += 1

            converged_stable = (converged) & (acf_counter == 5)

            acf_converged_at[converged_stable] = i_sam * nthin

            #if np.sum((acf_converged_at > 0), dtype=np.int64) == n_dim:
            #    break
        dict_output['step_sampler'] = i_sampler

        acf_converged_flag = (acf_converged_at>0)
        how_many_ACF = (n_sam - acf_converged_at/nthin)/integrated_ACF
        how_many_ACF[(acf_converged_at < 0)] = -1

        still_required_050 = (50-how_many_ACF)*(nthin*integrated_ACF)
        still_required_050_flag = (still_required_050 > 0)
        still_required_050[~still_required_050_flag] = 0
        still_required_100 = (100-how_many_ACF)*(nthin*integrated_ACF)
        still_required_100_flag = (still_required_100 > 0)
        still_required_100[~still_required_100_flag] = 0


        print()
        print('Reference thinning used in the analysis:', nthin)
        print('Maximum value of the integrated ACF: {0:d}'.format(acf_len))
        print(
            'Step length used in the analysis: {0:d}*nthin = {1:d}'.format(acf_len, acf_len*nthin))
        print()
        print('Convergence criteria: less than 1% variation in ACF after {0:d} times the integrated ACF'.format(
            tolerance))
        print('At least 50*ACF after convergence, 100*ACF would be ideal')
        print('Negative values: not converged yet')
        print()
        print('   sampler parameter              |    ACF   | ACF*nthin | converged at | nsteps/ACF | to 100*ACF')
        print('                                  |          |           |              |            | ')

        for key_name, key_val in theta_dict.items():

            dict_output[key_name]={}
            dict_output[key_name]['integrated_ACF']= integrated_ACF[key_val]
            dict_output[key_name]['integrated_ACF*nthin']= integrated_ACF[key_val]*nthin
            dict_output[key_name]['converged_at']= acf_converged_at[key_val]*nthin
            dict_output[key_name]['nsteps/ACF']= how_many_ACF[key_val]
            dict_output[key_name]['nsteps_to_50*ACF']= still_required_050[key_val]
            dict_output[key_name]['nsteps_to_100*ACF']= still_required_100[key_val]


            print('   {0:30s} | {1:7.2f}  | {2:8.0f}  |  {3:7.0f}     |  {4:6.0f}    | {5:7.0f} '.format(key_name,
                                                                                                   integrated_ACF[key_val],
                                                                                                    integrated_ACF[key_val] *
                                                                                                    nthin,
                                                                                                    acf_converged_at[key_val],
                                                                                                    how_many_ACF[key_val],
                                                                                                    still_required_100[key_val]))

        print()

        if np.sum((acf_converged_at > 0), dtype=np.int64) == n_dim:
            if np.sum(how_many_ACF > 100, dtype=np.int64) == n_dim:
                print('All the chains are longer than 100*ACF ')
                dict_output['result'] = 'All the chains are longer than 100*ACF '
            elif (np.sum(how_many_ACF > 50, dtype=np.int64) == n_dim):
                print("""All the chains are longer than 50*ACF, but some are shorter than 100*ACF
PyORBIT should keep running for about {0:.0f} more steps to reach 100*ACF""".format(np.average(still_required_100[still_required_100_flag])))
                dict_output['result'] = """All the chains are longer than 50*ACF, but some are shorter than 100*ACF
PyORBIT should keep running for about {0:.0f} more steps to reach 100*ACF""".format(np.average(still_required_100[still_required_100_flag]))

            else:
                print("""All the chains have converged, but PyORBIT should keep running for about:
{0:.0f} more steps to reach 50*ACF,
{1:.0f} more steps to reach 100*ACF""".format(np.average(still_required_050[still_required_050_flag]), np.average(still_required_100[still_required_100_flag])))
                dict_output['result'] = """All the chains have converged, but PyORBIT should keep running for about:
{0:.0f} more steps to reach 50*ACF,
{1:.0f} more steps to reach 100*ACF""".format(np.average(still_required_050[still_required_050_flag]), np.average(still_required_100[still_required_100_flag]))


            print('Suggested value for burnin: {0:.0f}'.format(np.average(acf_converged_at)))
            dict_output['suggested_burnin'] = np.average(acf_converged_at)

        else:
            print(' {0:5.0f} chains have not converged yet, keep going '.format(
                np.sum((acf_converged_at < 0), dtype=np.int64)))

        print()
        print('Check the documentation for the correct interpretation of these results:')
        print('https://pyorbit.readthedocs.io/running_pyorbit/terminal_output/#autocorrelation-analysis')
        print()

        return i_sampler, acf_trace, acf_diff, acf_converged_at, dict_output

    else:
        print("Chains too short to apply convergence criteria")
        print(
            "They should be at least {0:d}*nthin = {1:d}".format(50*acf_len, 50*acf_len*nthin))
        print()

        dict_output['result'] = """Chains too short to apply convergence criteria,
            they should be at least {0:d}*nthin = {1:d}""".format(50*acf_len, 50*acf_len*nthin)

        return None, None, None, None, dict_output
