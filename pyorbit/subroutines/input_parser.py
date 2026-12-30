from __future__ import print_function

from pyorbit.model_definitions import *
from pyorbit.datatype_definitions import *
from pyorbit.keywords_definitions import *
# Special import for Dataset, it had to be escluded from
# model_definitons to avoid circular import
from pyorbit.common.dataset import Dataset
from pyorbit.common.dataset_expanded import DatasetExpanded
from pyorbit.common.dataset_external import DatasetExternal

from pyorbit.subroutines.common import np, get_2darray_from_val

import sys
import yaml
import copy
from scipy.stats import gaussian_kde, multivariate_normal

from pyorbit.subroutines.common import np, get_2darray_from_val, OrderedSet

__all__ = ["pars_input", "yaml_parser", "yaml_fix_nested"]


def yaml_parser(file_conf):
    """yaml_parser
    Load the input configuration file and return the configuration dictionary. If the output name is not specified, it will be generated from the input file name.

    :param file_conf: Input configuration file name
    :type file_conf: string
    :return: Prepare configuration dictionary
    :rtype: dict
    """
    stream = open(file_conf, 'r')

    try:
        config_in = yaml.load(stream, Loader=yaml.FullLoader)
    except AttributeError:
        config_in = yaml.load(stream)
        print(' Consider updating YAML')
    except OSError:
        print(' OSError while reading the configuration file')
        quit()

    if 'output' not in config_in:

        for extension in accepted_extensions:
            if file_conf.find(extension) > 0:
                output_name = file_conf.replace(extension, "")
                continue

        config_in['output'] = output_name

    return config_in


def yaml_fix_nested(config_in):
    """
    Fix the nested sampling compatibility of priors in the configuration.

    :param config_in: Input configuration dictionary
    :type config_in: dict
    :return: Fixed configuration dictionary
    :rtype: dict
    """

    print()
    print('Internal reformatting for Nested Sampling compatibility of priors')
    common_conf = config_in['common']

    for keyword in (k for k in ['planets', 'exomoons'] if k in common_conf):
        for body_name in common_conf[keyword]:

            if common_conf[keyword][body_name].get('orbit', 'keplerian') == 'circular':
                continue

            prev_parametrization = common_conf[keyword][body_name].get('parametrization', 'Eastman2013')
            use_time_inferior_conjunction = common_conf[keyword][body_name].get('use_time_inferior_conjunction', False)
            if prev_parametrization[:5] == 'Stand':
                continue

            change_parametrization = False
            if common_conf[keyword][body_name].get('priors', False):
                if 'e' in common_conf[keyword][body_name]['priors'] or \
                    'omega' in common_conf[keyword][body_name]['priors']:
                    change_parametrization = True

            if change_parametrization:
                if prev_parametrization[-5:] == 'Tcent' or use_time_inferior_conjunction:
                    common_conf[keyword][body_name]['parametrization'] = 'Standard_Tcent'
                else:
                    common_conf[keyword][body_name]['parametrization'] = 'Standard'
                print('    {0:s} {1:s} - parametrization changed from {2:s} to {3:s}'.format(keyword, body_name,
                    prev_parametrization, common_conf[keyword][body_name]['parametrization']))


    if 'star' not in common_conf:
        print()
        return config_in

    star_conf = config_in['common']['star']
    for starpam_name in star_conf:
        """ We assume that a prior on ld_c1 will be necessarily specified in a limb_darkening object"""
        try:
            if 'ld_c1' in star_conf[starpam_name]['priors']:
                star_conf[starpam_name]['parametrization'] = 'Standard'
                print('    LD {0:s} - LD parametrization changed to Standard'.format(starpam_name))
        except:
            pass

    print()

    return config_in


def get_model_type(model_conf, model_name):
    if 'type' in model_conf:
        model_type = model_conf['type']
    elif 'kind' in model_conf:
        model_type = model_conf['kind']
    elif 'model' in model_conf:
        model_type = model_conf['model']
    else:
        model_type = model_name
    return model_type

def associate_models_to_stars(mc, star_name, common_name, model_name):
    if star_name not in primary_model_names:
        search_name = common_name + '_' + star_name
        if search_name in mc.common_models:
            return search_name
        else:
            print('    WARNING: common model {0:s} assoociated to model {1:s} '.format(common_name, model_name))
            print('             does not seem to be associated with the star {0:s}'.format(star_name))
            print('    Please check the configuration file and make sure that the common model is associated with the correct star')
            print('    common model {0:s} will be used for this model, check if this what you had in mind'.format(common_name))
            print()
    return common_name

def associate_common_models(mc, model_object, model_name, model_conf):
    """ Check if the name of the star has been specified in the configuration modelling.
    If not we assume that the star is the primary one.
    If the name is different form those assigned to the primary star in model_definitions:primary_model_names
    then it means that common models have been included under a star label and hence renamed"""
    star_name = model_conf.get('star', 'star')

    """ Associate limb darkening coefficients for those models that can have different parametrization """
    if model_object.model_class in model_requires_limb_darkening:

        common_name = model_conf.get('limb_darkening', 'limb_darkening')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        model_object.model_conf['limb_darkening_model'] = \
            mc.common_models[common_name].ld_type

        model_object.model_conf['limb_darkening_ncoeff'] = \
            mc.common_models[common_name].ld_ncoeff

        model_object.common_ref.append(common_name)

    """ Adding the star by default, even if the model is not listed in model_requires_star,
    because some models may require the stellar parameters for internal computations"""
    if model_object.model_class in model_requires_star +  model_requires_planets:

        common_name = model_conf.get('star_parameters', 'star_parameters')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        model_object.common_ref.append(common_name)
        model_object.stellar_ref = common_name

    """ Adding the associated spectrograph common model if required by the model class"""
    if model_object.model_class in model_requires_spectrograph:
        common_name = model_conf.get('spectrograph', 'spectrograph')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        model_object.common_ref.append(common_name)
        model_object.spectrograph_ref = common_name


    """ Adding the associated exomoon common model if required by the model class"""
    if model_object.model_class in model_requires_exomoon:
        common_name = model_conf.get('exomoon', 'exomoon')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        model_object.common_ref.append(common_name)
        model_object.exomoon_ref = common_name


def associate_common_models_deprecated(mc, model_name, model_conf):
    """ Check if the name of the star has been specified in the configuration modelling.
    If not we assume that the star is the primary one.
    If the name is different form those assigned to the primary star in model_definitions:primary_model_names
    then it means that common models have been included under a star label and hence renamed"""
    star_name = model_conf.get('star', 'star')

    """ Associate limb darkening coefficients for those models that can have different parametrization """
    if mc.models[model_name].model_class in model_requires_limb_darkening:

        common_name = model_conf.get('limb_darkening', 'limb_darkening')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        mc.models[model_name].model_conf['limb_darkening_model'] = \
            mc.common_models[common_name].ld_type

        mc.models[model_name].model_conf['limb_darkening_ncoeff'] = \
            mc.common_models[common_name].ld_ncoeff

        mc.models[model_name].common_ref.append(common_name)

    """ Adding the star by default, even if the model is not listed in model_requires_star,
    because some models may require the stellar parameters for internal computations"""
    if mc.models[model_name].model_class in model_requires_star +  model_requires_planets:

        common_name = model_conf.get('star_parameters', 'star_parameters')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        mc.models[model_name].common_ref.append(common_name)
        mc.models[model_name].stellar_ref = common_name

    """ Adding the associated spectrograph common model if required by the model class"""
    if mc.models[model_name].model_class in model_requires_spectrograph:
        common_name = model_conf.get('spectrograph', 'spectrograph')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        mc.models[model_name].common_ref.append(common_name)
        mc.models[model_name].spectrograph_ref = common_name


    """ Adding the associated exomoon common model if required by the model class"""
    if mc.models[model_name].model_class in model_requires_exomoon:
        common_name = model_conf.get('exomoon', 'exomoon')
        common_name = associate_models_to_stars(mc, star_name, common_name, model_name)

        mc.models[model_name].common_ref.append(common_name)
        mc.models[model_name].exomoon_ref = common_name

def associate_default_common(mc, model_name, model_type, model_conf, initialize=False):

    """Default model association, without including the star, spectrograph,
    limb darkening, exomoon models"""

    if model_conf.get('common', False):
        common_ref = model_conf['common']

        """ This part should not be required, as all the common models listed
        in the configuration file should have been already initialized in the previous loop

        if inizialize:
            mc.models[model_name].common_ref.append(common_ref)

            if common_ref not in mc.common_models:
                mc.common_models[common_ref] = define_common_type_to_class[common_type](common_ref)
        """

    elif hasattr(define_type_to_class[model_type], 'default_common'):

        """ Some data-specific models may noy need a common model, e.g., local polynomial trends,
            however the code requires that such common model is provided in order to have a fall-back for the
            default priors, boundaries, spaces, and fixed parameters. Such common model is saved with the same
            name of the data-specific model.
            Default common model only works it has been defined in the model class as a Class attribute
            There is no default star association to these models.
        """
        common_type = define_type_to_class[model_type].default_common
        common_ref = model_name
        try:
            """ model has been already initialized, common_ref is added to the model"""
            mc.models[model_name].common_ref.append(common_ref)
        except:
            """ Model has not bee initialized yet, it will be with the common_ref resulting from this fuction"""
            pass

        if common_ref not in mc.common_models:
            mc.common_models[common_ref] = define_common_type_to_class[common_type](common_ref)

    else:
        common_ref = None

    return common_ref

def pars_input(config_in, mc, input_datasets=None, reload_emcee=False, reload_affine=False, shutdown_jitter=False):

    mc.output_name = config_in['output']

    conf_inputs = config_in['inputs']
    conf_models = config_in['models']
    conf_common = config_in['common']
    conf_parameters = config_in['parameters']
    conf_solver = config_in['solver']

    fast_likelihood = conf_parameters.get('fast_likelihood', True)
    if not isinstance(fast_likelihood, (bool, np.bool_)):
        raise ValueError('parameters.fast_likelihood must be true or false')
    if fast_likelihood != getattr(mc, 'fast_likelihood', True):
        mc._fast_plan = None
        mc._fast_tried = False
    mc.fast_likelihood = bool(fast_likelihood)

    if conf_models is None:
        conf_models = {'dummy_model': True}


    ordering_dict = {}
    #TODO: Added in PyORBIT version 12 beta
    planets_in_model = {}

    #TODO: Added in PyORBIT version 12 beta
    """ First thing we do, we get the referecen time, that now is a global parameter,
    and we assign it to all the datasets."""

    #TODO Remove safety check in PyORBIT version 13
    if not hasattr(mc ,'reference_time'):
        if hasattr(mc ,'Tref'):
            mc.reference_time = mc.Tref
        else:
            mc.reference_time = 2460000.000

    #TODO added in PyORBIT version 12
    for key in keywords_reference_time:
        mc.reference_time = np.asarray(conf_parameters.get(key, mc.reference_time))

    #TODO Remove safety check in PyORBIT version 13
    if not hasattr(mc ,'bjd_offset'):
        mc.bjd_offset = 0.0
    for key in keywords_offset_reference_time:
        mc.bjd_offset = np.asarray(conf_parameters.get(key, mc.bjd_offset))

    mc.gaia_reference_time = 2457936.87477064 - mc.bjd_offset
    for key in keywords_gaia_reference_time:
        mc.gaia_reference_time = np.asarray(conf_parameters.get(key, mc.gaia_reference_time))

    """ Beginning of snippet dedicated to the reloading of parameters that are not involved in the fit procedure"""
    if reload_emcee or reload_affine:
        if hasattr(mc, 'emcee_parameters'):
            conf = None
            for conf_name in ['mcmc', 'affine', 'emcee']:
                if conf_name in conf_solver: conf = conf_solver[conf_name]

            if conf:
                if 'multirun' in conf:
                    mc.emcee_parameters['multirun'] = np.asarray(
                        conf['multirun'], dtype=np.int64)

                if 'multirun_iter' in conf:
                    mc.emcee_parameters['multirun_iter'] = np.asarray(
                        conf['multirun_iter'], dtype=np.int64)

                if 'nsave' in conf:
                    mc.emcee_parameters['nsave'] = np.asarray(
                        conf['nsave'], dtype=np.double)

                if 'nsteps' in conf:
                    mc.emcee_parameters['nsteps'] = np.asarray(
                        conf['nsteps'], dtype=np.int64)

                if 'nburn' in conf:
                    mc.emcee_parameters['nburn'] = np.asarray(
                        conf['nburn'], dtype=np.int64)

                """ Chanign the thining factor screws up with the computation of the chain length"""
                #if 'thin' in conf:
                #    mc.emcee_parameters['thin'] = np.asarray(
                #        conf['thin'], dtype=np.int64)


        # Check if inclination has been updated
        for model_name, model_conf in conf_common.items():
            if not isinstance(model_name, str):
                model_name = repr(model_name)

            if model_name == 'planets':

                for planet_name, planet_conf in model_conf.items():

                    if 'star_parameters' in planet_conf:
                        mc.common_models[planet_name].stellar_ref = planet_conf['star_parameters']
                    else:
                        for common_name, common_obj in mc.common_models.items():
                            if getattr(common_obj,'model_class', None) == 'star_parameters':
                                mc.common_models[planet_name].stellar_ref = common_name

                    if 'fixed' in planet_conf:
                        fixed_conf = planet_conf['fixed']
                        for par in fixed_conf:
                            mc.common_models[planet_name].fix_list[par] = get_2darray_from_val(
                                fixed_conf[par])

            #TODO: make more general case - star_parameters with different label
            if model_conf.get('kind',model_name) == 'star_parameters':
                bounds_space_priors_starts_fixed(
                    mc, mc.common_models[model_name], model_conf)

            if model_name == 'star':
                for submodel_name, submodel_conf in model_conf.items():
                    if submodel_conf.get('kind', submodel_name) == 'star_parameters':
                        bounds_space_priors_starts_fixed(
                            mc, mc.common_models[submodel_name], submodel_conf)

        return
    """ End of snippet dedicated to the reloading of parameters that are not involved in the fit procedure"""

    for dataset_name, dataset_conf in conf_inputs.items():

        if not isinstance(dataset_name, str):
            dataset_name = repr(dataset_name)

        """ The keyword in dataset_dict and the name assigned internally to the dataset must be the same
            or everything will fall apart """
        print('Opening: ', dataset_name)

        for key in extended_dataset_keylist:
            add_extended_dataset = dataset_conf.get(key, False)
            if add_extended_dataset:
                break

        for key in external_dataset_keylist:
            add_external_dataset = dataset_conf.get(key, False)
            if add_external_dataset:
                break

        if add_extended_dataset:
            mc.dataset_dict[dataset_name] = DatasetExpanded(dataset_name,
                                                    dataset_conf['kind'],
                                                    np.atleast_1d(dataset_conf['models']).tolist())
        elif add_external_dataset:
            mc.dataset_dict[dataset_name] = DatasetExternal(dataset_name,
                                                    dataset_conf['kind'],
                                                    np.atleast_1d(dataset_conf['models']).tolist())
        else:
            mc.dataset_dict[dataset_name] = Dataset(dataset_name,
                                        dataset_conf['kind'],
                                        np.atleast_1d(dataset_conf['models']).tolist())

        try:
            data_input = input_datasets[dataset_name]
        except:
            try:
                data_input = mc.dataset_dict[dataset_name].convert_dataset_from_file(
                    dataset_conf['file'])
            except:
                print('There was en error while processing input data')
                quit()


        mc.dataset_dict[dataset_name].define_dataset_base(
            data_input, mc.reference_time, False, shutdown_jitter)
        mc.dataset_dict[dataset_name].check_internal_consistency()
        if 'id_transit' in dataset_conf:
            mc.dataset_dict[dataset_name].id_transit = dataset_conf['id_transit']

        if 'boundaries' in dataset_conf:
            bound_conf = dataset_conf['boundaries']
            for par in bound_conf:
                mc.dataset_dict[dataset_name].bounds[par] = np.asarray(
                    bound_conf[par], dtype=np.double)

        if 'spaces' in dataset_conf:
            space_conf = dataset_conf['spaces']
            for par in space_conf:
                mc.dataset_dict[dataset_name].spaces[par] = space_conf[par]

        if 'priors' in dataset_conf:
            prior_conf = dataset_conf['priors']
            for par in prior_conf:
                prior_pams = np.atleast_1d(prior_conf[par])
                mc.dataset_dict[dataset_name].prior_kind[par] = prior_pams[0]

                if prior_pams[0] == 'File':
                    data_file = np.genfromtxt(prior_pams[1])
                    mc.dataset_dict[dataset_name].prior_pams[par] = \
                        gaussian_kde(data_file)
                    data_file = None
                elif np.size(prior_pams) > 1:
                    mc.dataset_dict[dataset_name].prior_pams[par] = \
                        np.asarray(prior_pams[1:], dtype=np.double)
                else:
                    mc.dataset_dict[dataset_name].prior_pams[par] = \
                        np.asarray([0.00], dtype=np.double)

        if 'starts' in dataset_conf:
            mc.starting_point_flag = True
            starts_conf = dataset_conf['starts']
            for par in starts_conf:
                mc.dataset_dict[dataset_name].starts[par] = np.asarray(
                    starts_conf[par], dtype=np.double)

        if 'fixed' in dataset_conf:
            fixed_conf = dataset_conf['fixed']
            for par in fixed_conf:
                mc.dataset_dict[dataset_name].fix_list[par] = get_2darray_from_val(fixed_conf[par])

        mc.dataset_dict[dataset_name].update_bounds_spaces_priors_starts()

        """ Added in PyORBIT 9: ancillary datasets for additional datasets that
            are required for the modelling (e.g., instrumental parameters) but
            do not required any modelling themselves
            Differently from the standard pyorbit dataset, the first row must
            include the dataset names
         """
        for ancillary in ['ancillary_file', 'ancillary', 'ancillary_data', 'ancillary_dataset']:
            if ancillary in dataset_conf:
                mc.dataset_dict[dataset_name].append_ancillary(dataset_conf[ancillary])

    print()

    for model_name, model_conf in conf_common.items():

        """ Accept names starting with numbers (but why you should do that?"""
        if not isinstance(model_name, str):
            model_name = repr(model_name)

        if model_name == 'planets' or model_name == 'exomoons':

            for body_name, body_conf in model_conf.items():

                # print('Adding common model of {0:s}:  {1:s}'.format(model_name, body_name))

                if not isinstance(body_name, str):
                    body_name = repr(body_name)

                mc.common_models[body_name] = define_common_type_to_class[model_name](
                    body_name)

                bounds_space_priors_starts_fixed(
                    mc, mc.common_models[body_name], body_conf)

                try:
                    if body_conf['ordering'] >=0:
                        ordering_dict[body_name] = body_conf['ordering']
                except:
                    pass

                mc.common_models[body_name].orbit = body_conf['orbit']

                mc.common_models[body_name].model_conf = body_conf.copy()

                # special case for dynamical integration
                if body_conf['orbit'] == 'dynamical':
                    mc.dynamical_dict[body_name] = True

                    # print('    Dynamical model for {0:s} is enabled'.format(body_name))

        #TODO changed in PyORBIT version 12 beta
        elif model_name in star_model_names:

            star_dynamical_model = False
            """ Double check if there is planet using a dynamical model
                Dynamical models requires mass and radius of the star, the density cannot be treated as a free parameter
            """
            try:
                for planet_name, planet_conf in conf_common['planets'].items():
                    if planet_conf['orbit'] == 'dynamical':
                        star_dynamical_model = True
            except KeyError:
                pass
            """ stellar models can be gathered under a specific label"""

            if star_dynamical_model and model_name not in primary_model_names:
                print("UNRECOVERABLE ERROR model {0:s} :".format(model_name))
                print('    dynamical modelling is supperted only for planets around the primary star')
                quit()

            for iter_name, star_conf in model_conf.items():
                model_type = get_model_type(star_conf, iter_name)

                if model_name in primary_model_names:
                    conf_name = iter_name
                else:
                    conf_name = iter_name + '_' + model_name

                mc.common_models[conf_name] = define_common_type_to_class[model_type](conf_name)
                bounds_space_priors_starts_fixed(mc, mc.common_models[conf_name], star_conf)

                """ Automatic detection of common models without dataset-specific parameters"""
                for dataset_name, dataset in mc.dataset_dict.items():
                    if conf_name in dataset.models and not (conf_name in conf_models):
                        conf_models[conf_name] = {'common': conf_name}

                mc.common_models[conf_name].model_conf = star_conf.copy()

                """ Photodynamical models require the use of both mass and radius, left as free parameters with prior
                    (this is the best way to avoid MCMC going nuts)
                    Hence, we need to compute the density from mass and radius to avoid discrepancies
                """
                if star_dynamical_model:
                    if not any(k in  mc.common_models[conf_name].model_conf for k in ['compute_density', 'compute_mass', 'compute_radius']):
                        mc.common_models[conf_name].model_conf['compute_density'] = True

        else:

            """
                If the object type/kind has been specified, than the section name is treated just as a label.
                Otherwise, it is assumed that the section name correspond to the object name
            """
            model_type = get_model_type(model_conf, model_name)

            mc.common_models[model_name] = define_common_type_to_class[model_type](
                model_name)

            bounds_space_priors_starts_fixed(
                mc, mc.common_models[model_name], model_conf)

            mc.common_models[model_name].model_conf = model_conf.copy()

            """ Automatic detection of common models without dataset-specific parameters
                If the required parameters are included in the "model-specific section",
                the relative dictionary is created and the keywords are copied there
            """

            for dataset_name, dataset in mc.dataset_dict.items():
                if model_name in dataset.models and (model_name in conf_models):
                    """ Using the same name for a common model and a data-specific model causes
                    the automatic assignment of the former to the latter
                    """
                    conf_models[model_name].update(model_conf)
                    conf_models[model_name]['common'] = model_name
                if model_name in dataset.models and not (model_name in conf_models):
                    """ Common model will be used as data-specific model for this dataset"""

                    try:
                        conf_models[model_name] = model_conf
                        conf_models[model_name]['common'] = model_name
                    except:
                        conf_models[model_name] = {'common': model_name}

    for model_name in mc.common_models:
        mc.common_models[model_name].print_warning()

    """ Check if there is any planet that requires dynamical computations"""
    if mc.dynamical_dict:
        mc.dynamical_model = DynamicalIntegrator()

    for model_name, model_conf in conf_models.items():
        if model_name == 'dummy_model':
            continue

        if not isinstance(model_name, str):
            model_name = repr(model_name)

        """ Check if the keplerian approximation must be used for this dataset even if the planet has the dynamical flag"""

        keplerian_approximation = False
        if 'keplerian_approximation' in model_conf:
            keplerian_approximation = model_conf['keplerian_approximation']
            # print('Using Keplerian approximation')

        model_type = get_model_type(model_conf, model_name)

        try:
            temporary_model = define_type_to_class[model_type](model_name, None)
        except TypeError:
            temporary_model = define_type_to_class[model_type]['circular'](model_name, None)

        #TODO here possible check for models requiring a binary companion

        """ Some models require one or more planets, with some specific properties.
        In this approach, a copy of the model will be created for each planet in the system

        """
        if temporary_model.model_class in model_requires_planets:

            """ radial_velocities and transits are just wrappers for the planets to be actually included in the model, so we
                substitute it with the individual planets in the list"""

            try:
                model_name_expanded = []
                model_name_original = []
                planet_list = []
                for key, val in model_conf['models'].items():
                    model_name_original.append(key)
                    model_name_expanded.append(key)
                    planet_list.append(val)

            except:
                try:
                    try:
                        planet_list = np.atleast_1d(model_conf['planets']).tolist()
                    except:
                        planet_list = np.atleast_1d(model_conf['planet']).tolist()
                except:
                    planet_list = np.atleast_1d(model_conf['common']).tolist()

                #TODO changed in PyORBIT version 12 beta
                model_name_original = [model_name for pl_name in planet_list]
                model_name_expanded = [model_name + '_' + pl_name for pl_name in planet_list]
                planets_in_model[model_name] = planet_list

            """ For each dataset we check if the current model is included in the list of models.
                We then remove the generic model name  and include all the planet-specific  model names
            """


            for dataset_name, dataset in mc.dataset_dict.items():

                if model_name in dataset.models:
                    dataset.models.remove(model_name)
                    dataset.models.extend(model_name_expanded)

                    if len(list(OrderedSet(planet_list) & OrderedSet(mc.dynamical_dict))) and not keplerian_approximation:
                        dataset.dynamical = True

            #TODO: changed in PyORBIT version 12 beta
            for model_name_org, model_name_exp, planet_name in zip(model_name_original, model_name_expanded, planet_list):

                try:
                    mc.models[model_name_exp] = \
                        define_type_to_class[model_type][mc.common_models[planet_name].orbit](
                            model_name_exp, planet_name)

                    #TODO: check if it still makes sense to have this check/flag here
                    if keplerian_approximation:
                        """ override default model from input file, to apply keplerian approximation """
                        mc.models[model_name_exp] = \
                            define_type_to_class[model_type]['keplerian'](
                                model_name_exp, planet_name)

                except:
                    mc.models[model_name_exp] = \
                        define_type_to_class[model_type](
                            model_name_exp, planet_name)

                    mc.models[model_name_exp].model_conf = model_conf.copy()

                    if getattr(mc.models[model_name_exp], 'accepts_multiple_planets', False):

                        if model_name_org not in mc.parent_models:
                            mc.parent_models[model_name_org] = \
                                define_type_to_class[model_type](model_name_org, None)
                            mc.parent_models[model_name_org].model_conf = model_conf.copy()
                            mc.parent_models[model_name_org].planet_list = planets_in_model[model_name_org]

                        associate_common_models(mc, mc.parent_models[model_name_org], model_name_org, model_conf)


                        mc.models[model_name_exp].skip_print_info = True
                        mc.models[model_name_exp].parent_model = model_name_org
                    #else:
                    #    mc.models[model_name_exp].print_warning()


                if model_type in dynamical_timing_models:

                    for dataset_name, dataset in mc.dataset_dict.items():

                        if planet_name in mc.dynamical_dict and \
                                model_name_exp in dataset.models and \
                                not keplerian_approximation:
                            dataset.planet_name = planet_name
                            dataset.dynamical = True


                #TODO: added in PyORBIT version 12 beta
                associate_common_models(mc, mc.models[model_name_exp], model_name_exp, model_conf)
                common_ref = associate_default_common(mc, model_name_exp, model_type, model_conf)


                for dataset_name, dataset in mc.dataset_dict.items():
                    if model_name_exp in dataset.models:
                        try:
                            if dataset_name not in model_conf:
                                model_conf[dataset_name] = {}
                                mc.models[model_name_exp].model_conf[dataset_name] = {}

                            bounds_space_priors_starts_fixed(mc, mc.models[model_name_exp], model_conf[dataset_name],
                                                            dataset=dataset_name, backup_conf=model_conf)
                        except TypeError:
                            continue

                    #TODO: added in PyORBIT version 12 beta
                    for parent_model_name in mc.parent_models:
                        if model_name_exp in dataset.models and mc.parent_models[parent_model_name].force_model_dataset_initialization:
                            mc.parent_models[parent_model_name].model_conf[dataset_name] = {}



        else:

            #TODO added in PyORBIT version 12 beta
            common_ref = associate_default_common(mc, model_name, model_type, model_conf)

            mc.models[model_name] = define_type_to_class[model_type](model_name, common_ref)
            mc.models[model_name].print_warning()

            #TODO added in PyORBIT version 12 beta
            associate_common_models(mc, mc.models[model_name], model_name, model_conf)


            """ A model can be exclusively unitary, additive, multiplicative, or acting as a normalization factor.
                The differenze between
                How the individual model are combined to provided the final model is embedded in the Dataset class
            """
            try:
                if model_conf['normalization_model'] is True:
                    mc.models[model_name].normalization_model = True
                    mc.models[model_name].unitary_model = False
                    #print('Model type: normalization')
            except KeyError:
                pass

            try:
                if model_conf['multiplicative_model'] is True:
                    mc.models[model_name].normalization_model = True
                    mc.models[model_name].unitary_model = False
                    mc.models[model_name].exclude_zero_point = True
                    #print('Model type: multiplicative')
            except KeyError:
                pass


            try:
                if model_conf['unitary_model'] is True:
                    mc.models[model_name].unitary_model = True
                    mc.models[model_name].normalization_model = False
                    #print('Model type: unitary')
            except KeyError:
                pass

            try:
                if model_conf['additive_model'] is True:
                    mc.models[model_name].unitary_model = False
                    mc.models[model_name].normalization_model = False
                    #print('Model type: additive')
            except KeyError:
                pass


            """ Using key_list specified in common if missing in model definition"""
            try:
                if type(common_ref) == str:
                    common_list = [common_ref]
                else:
                    common_list = common_ref


                for common_mod in common_list:
                    for key_list in ['boundaries', 'spaces', 'priors', 'starts', 'fixed']:
                        for key, val in mc.common_models[common_mod].model_conf.get(key_list, {}).items():
                            model_conf[key_list][key] =  model_conf[key_list].get(key, val)
            except (KeyError, TypeError, AttributeError):
                pass


            """ Using default key_list if one dataset is missing"""
            try:
                for dataset_name, dataset in mc.dataset_dict.items():
                    if model_name in dataset.models:

                        if dataset_name not in model_conf:
                            model_conf[dataset_name] = {}

                        for key_list in ['boundaries', 'spaces', 'priors', 'starts', 'fixed']:
                            if key_list in model_conf:

                                if dataset_name in model_conf[key_list]:

                                    try:
                                        model_conf[dataset_name][key_list].update(model_conf[key_list][dataset_name])
                                    except:
                                        model_conf[dataset_name][key_list] = model_conf[key_list][dataset_name].copy()

                        bounds_space_priors_starts_fixed(mc,
                                                            mc.models[model_name],
                                                            model_conf[dataset_name],
                                                            dataset=dataset_name,
                                                            backup_conf=model_conf)

            except:
                pass

            try:
                mc.models[model_name].model_conf.update(model_conf)
            except:
                mc.models[model_name].model_conf = model_conf.copy()


    if 'ordered_planets' in conf_parameters:
        mc.ordered_planets = conf_parameters['ordered_planets']
    elif ordering_dict:
        mc.ordered_planets = ordering_dict
    if mc.ordered_planets:
        min_plan = 1
        for p_name, p_order in  mc.ordered_planets.items():
            min_plan = min(min_plan, p_order)
        if min_plan == 1:
            for p_name in  mc.ordered_planets:
                mc.ordered_planets[p_name] -=1


    if 'star_mass' in conf_parameters:
        mc.star_mass = np.asarray(
            conf_parameters['star_mass'][:], dtype=np.double)
    if 'star_radius' in conf_parameters:
        mc.star_radius = np.asarray(
            conf_parameters['star_radius'][:], dtype=np.double)

    if 'dynamical_integrator' in conf_parameters:
        try:
            mc.dynamical_model.dynamical_integrator = conf_parameters['dynamical_integrator']
        except:
            pass

        try:
            mc.dynamical_model.check_Tc_approximation = conf_parameters['check_Tc_approximation']
        except:
            pass

    # stability checks for the dynamical integration (TRADES)
    if mc.dynamical_model is not None:
        for key in ['encounter_check', 'do_hill_check', 'amd_hill_check', 'rv_res_gls']:
            if key in conf_parameters:
                setattr(mc.dynamical_model, key, bool(conf_parameters[key]))
        print('TRADES stability checks: encounter_check={0}, do_hill_check={1}, amd_hill_check={2}'.format(
            mc.dynamical_model.encounter_check, mc.dynamical_model.do_hill_check, mc.dynamical_model.amd_hill_check))
        
        if getattr(mc.dynamical_model, "rv_res_gls", False):
            print('TRADES RV residual check with GLS={0}'.format(mc.dynamical_model.rv_res_gls))
        print()


    if 'dynamical_integrator' in conf_solver:
        try:
            mc.dynamical_model.dynamical_integrator = conf_solver['dynamical_integrator']
        except:
            pass

        try:
            mc.dynamical_model.check_Tc_approximation = conf_parameters['check_Tc_approximation']
        except:
            pass

    shutdown_jitter = False
    if 'shutdown_jitter' in conf_parameters:
        shutdown_jitter = conf_parameters['shutdown_jitter']

    if 'shutdown_jitter' in conf_solver:
        shutdown_jitter = conf_solver['shutdown_jitter']

    if 'pyde' in conf_solver and hasattr(mc, 'pyde_parameters'):
        conf = conf_solver['pyde']

        if 'ngen' in conf:
            mc.pyde_parameters['ngen'] = np.asarray(
                conf['ngen'], dtype=np.double)

        if 'npop_mult' in conf:
            mc.pyde_parameters['npop_mult'] = np.asarray(
                conf['npop_mult'], dtype=np.int64)

        if 'shutdown_jitter' in conf:
            mc.pyde_parameters['shutdown_jitter'] = np.asarray(
                conf['shutdown_jitter'], dtype=bool)
        elif shutdown_jitter:
            mc.pyde_parameters['shutdown_jitter'] = shutdown_jitter

        if 'include_priors' in conf:
            mc.include_priors = np.asarray(conf['include_priors'], dtype=bool)

        if 'use_threading_pool' in conf:
            mc.pyde_parameters['use_threading_pool'] = np.asarray(conf['use_threading_pool'], dtype=bool)


    if hasattr(mc, 'emcee_parameters'):
        conf = None
        for conf_name in ['mcmc', 'affine', 'emcee']:
            if conf_name in conf_solver: conf = conf_solver[conf_name]
        if conf:
            if 'multirun' in conf:
                mc.emcee_parameters['multirun'] = np.asarray(
                    conf['multirun'], dtype=np.int64)

            if 'multirun_iter' in conf:
                mc.emcee_parameters['multirun_iter'] = np.asarray(
                    conf['multirun_iter'], dtype=np.int64)

            if 'nsave' in conf:
                mc.emcee_parameters['nsave'] = np.asarray(
                    conf['nsave'], dtype=np.double)

            if 'nsteps' in conf:
                mc.emcee_parameters['nsteps'] = np.asarray(
                    conf['nsteps'], dtype=np.int64)

            if 'nburn' in conf:
                mc.emcee_parameters['nburn'] = np.asarray(
                    conf['nburn'], dtype=np.int64)

            if 'npop_mult' in conf:
                mc.emcee_parameters['npop_mult'] = np.asarray(
                    conf['npop_mult'], dtype=np.int64)

            if 'thin' in conf:
                mc.emcee_parameters['thin'] = np.asarray(
                    conf['thin'], dtype=np.int64)

            if 'shutdown_jitter' in conf:
                mc.emcee_parameters['shutdown_jitter'] = np.asarray(
                    conf['shutdown_jitter'], dtype=bool)
            elif shutdown_jitter:
                mc.emcee_parameters['shutdown_jitter'] = shutdown_jitter

            if 'include_priors' in conf:
                mc.include_priors = np.asarray(conf['include_priors'], dtype=bool)

            if 'starts_relative_dispersion' in conf:
                mc.emcee_parameters['starts_relative_dispersion'] = np.asarray(conf['starts_relative_dispersion'], dtype=bool)

            if 'use_threading_pool' in conf:
                mc.emcee_parameters['use_threading_pool'] = np.asarray(conf['use_threading_pool'], dtype=bool)

            if 'moves' in conf:
                mc.emcee_parameters['moves'] = conf['moves']


    if 'nested_sampling' in conf_solver and hasattr(mc, 'nested_sampling_parameters'):
        conf = conf_solver['nested_sampling']

        for key_name, key_value in conf.items():
            mc.nested_sampling_parameters[key_name] = key_value

        if 'include_priors' in conf:
            mc.include_priors = np.asarray(conf['include_priors'], dtype=bool)

        if 'ordered_planets' in conf:
            mc.ordered_planets = conf['ordered_planets']

    if 'optimize' in conf_solver and hasattr(mc, 'optimize_parameters'):
        conf = conf_solver['optimize']

        for key_name, key_value in conf.items():
            mc.optimize_parameters[key_name] = key_value

    if 'recenter_bounds' in conf_solver:
        """
        required to avoid a small bug in the code
        if the dispersion of PyDE walkers around the median value is too broad,
        then emcee walkers will start outside the bounds, causing an error
        """
        mc.recenter_bounds_flag = conf_solver['recenter_bounds']

    if 'include_priors' in conf_solver:
        mc.include_priors = np.asarray(
            conf_solver['include_priors'], dtype=bool)

def bounds_space_priors_starts_fixed(mc,
                                     model_obj,
                                     input_conf,
                                     dataset=None,
                                     add_par_name='',
                                     backup_conf=None):
    # type: (object, object, object, object, object, object) -> object

    conf = input_conf.copy()
    key_list = ['boundaries', 'spaces', 'priors', 'starts', 'fixed']


    """ Copy the missing keys from the backup configuration
    Example: we have N+1 datasets, namely LCdata_transit00 ... LCdata_transitN,
    all including a local_polynomial_trend model.
    In the "models" section of the configuration file we can specify:

    models:
      ...
      local_polynomial_trend:
        common: polynomial_trend
        normalization_model: True
        order: 2
        boundaries:
          poly_c0: [-2.0, 2.0]
          poly_c1: [-1.0, 1.0]
          poly_c2: [-1.0, 1.0]
        LCdata_transit00:
          boundaries:
            poly_c0: [-4.0, 4.0]
            poly_c1: [-3.0, 3.0]
            poly_c2: [-3.0, 3.0]
    parameters:
      ...

    Datasets LCdata_transit00 will have boundaries poly_c0: [-4.0, 4.0],
    poly_c1: [-3.0, 3.0], etc
    All the other datasets will have bondaries poly_c0: [-2.0, 2.0],
    poly_c1: [-1.0, 1.0], etc

    This formatting applies to all the items in "key_list"

    Code is super-ugly, and probably a real coder will faint by looking at it :-(
    """

    for key_name in key_list:
        if backup_conf is None:
            continue
        if key_name not in backup_conf:
            continue
        if key_name not in conf:
            conf[key_name] = backup_conf[key_name]
        else:
            for par_name in backup_conf[key_name]:
                if par_name not in  conf[key_name]:
                    conf[key_name][par_name] = backup_conf[key_name][par_name]

    if dataset is None:
        if 'boundaries' in conf:
            bound_conf = conf['boundaries']
            for par in bound_conf:
                model_obj.bounds[add_par_name +
                                 par] = np.asarray(bound_conf[par], dtype=np.double)

        if 'spaces' in conf:
            space_conf = conf['spaces']
            for par in space_conf:
                model_obj.spaces[add_par_name+par] = space_conf[par]

        if 'priors' in conf:
            prior_conf = conf['priors']
            for par in prior_conf:

                if par == 'multivariate':
                    model_obj.multivariate_priors = True

                    #! replace with parameters taken from the header of the file
                    model_obj.multivariate_pams = prior_conf[par]['parameters']
                    data_file = np.genfromtxt(prior_conf[par]['file'])

                    ll = []
                    for ii in range(len(model_obj.multivariate_pams)):
                        ll.append(data_file[:,ii])
                    cov_data = np.stack(ll, axis=0)

                    model_obj.multivariate_cov = np.cov(cov_data)
                    model_obj.multivariate_med = np.median(data_file, axis=0)
                    model_obj.multivariate_func = multivariate_normal(model_obj.multivariate_med,
                                                                    model_obj.multivariate_cov)

                    #multi_var = [parameter_value[ii] for ii in model_obj.multivariate_pams]
                    #pdf = self.multivariate_func.pdf(multi_var)
                    ll = None
                    cov_data = None
                    data_file = None

                else:
                    prior_pams = np.atleast_1d(prior_conf[par])
                    model_obj.prior_kind[add_par_name+par] = prior_pams[0]

                    if prior_pams[0] == 'File':
                        data_file = np.genfromtxt(prior_pams[1])
                        model_obj.prior_pams[add_par_name + par] = \
                            gaussian_kde(data_file)
                        data_file = None
                    elif np.size(prior_pams) > 1:
                        model_obj.prior_pams[add_par_name + par] = \
                            np.asarray(prior_pams[1:], dtype=np.double)
                    else:
                        model_obj.prior_pams[add_par_name + par] = \
                            np.asarray([0.00], dtype=np.double)

        if 'starts' in conf:
            mc.starting_point_flag = True
            starts_conf = conf['starts']
            for par in starts_conf:
                model_obj.starts[add_par_name + par] = \
                    np.asarray(starts_conf[par], dtype=np.double)

        if 'fixed' in conf:
            fixed_conf = conf['fixed']
            for par in fixed_conf:
                model_obj.fix_list[add_par_name + par] = \
                    get_2darray_from_val(fixed_conf[par])

    else:
        model_obj.bounds[dataset] = {}
        model_obj.spaces[dataset] = {}
        model_obj.starts[dataset] = {}
        model_obj.fix_list[dataset] = {}
        model_obj.prior_kind[dataset] = {}
        model_obj.prior_pams[dataset] = {}

        if 'boundaries' in conf:
            bound_conf = conf['boundaries']
            for par in bound_conf:
                if type(bound_conf[par]) == dict: continue
                model_obj.bounds[dataset][add_par_name + par] = \
                    np.asarray(bound_conf[par], dtype=np.double)

        if 'spaces' in conf:
            space_conf = conf['spaces']
            for par in space_conf:
                if type(space_conf[par]) == dict: continue
                model_obj.spaces[dataset][add_par_name + par] = \
                    space_conf[par]

        if 'priors' in conf:
            prior_conf = conf['priors']
            for par in prior_conf:

                if par == 'multivariate':
                    model_obj.multivariate_priors[dataset] = True

                    model_obj.multivariate_pams[dataset] = prior_conf[par]['parameters']
                    data_file = np.genfromtxt(prior_conf[par]['file'])

                    ll = []
                    for ii in range(len(model_obj.multivariate_pams[dataset])):
                        ll.append(data_file[:,ii])
                    cov_data = np.stack(ll, axis=0)
                    model_obj.multivariate_cov[dataset] = np.cov(cov_data)
                    model_obj.multivariate_med[dataset] = np.median(data_file, axis=0)
                    model_obj.multivariate_func[dataset] = multivariate_normal(model_obj.multivariate_med[dataset],
                                                                    model_obj.multivariate_cov[dataset])
                    ll = None
                    cov_data = None
                    data_file = None
                    continue

                if type(par) == dict: continue

                prior_pams = np.atleast_1d(prior_conf[par])
                model_obj.prior_kind[dataset][add_par_name + par] = \
                    prior_conf[par][0]

                if prior_conf[par][0] == 'File':
                    data_file = np.genfromtxt(prior_pams[1])
                    model_obj.prior_pams[dataset][add_par_name + par] = \
                        gaussian_kde(data_file)
                    data_file = None
                elif np.size(prior_conf[par]) > 1:
                    model_obj.prior_pams[dataset][add_par_name + par] = \
                        np.asarray(prior_pams[1:], dtype=np.double)
                else:
                    model_obj.prior_pams[dataset][add_par_name + par] = \
                        np.asarray([0.00], dtype=np.double)


        if 'starts' in conf:
            mc.starting_point_flag = True
            starts_conf = conf['starts']
            for par in starts_conf:
                if type(starts_conf[par]) == dict: continue
                model_obj.starts[dataset][add_par_name + par] = \
                    np.asarray(starts_conf[par], dtype=np.double)

        if 'fixed' in conf:
            fixed_conf = conf['fixed']
            for par in fixed_conf:
                if type(fixed_conf[par]) == dict: continue
                model_obj.fix_list[dataset][add_par_name + par] = \
                    get_2darray_from_val(fixed_conf[par])


    return
