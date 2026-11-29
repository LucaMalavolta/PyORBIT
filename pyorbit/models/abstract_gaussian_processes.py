from scipy.linalg import LinAlgError, cho_factor, cho_solve

from pyorbit.subroutines.common import np
from pyorbit.keywords_definitions import *
from pyorbit.datatype_definitions import activity_noderivative

def gaussian_log_likelihood(residuals, covariance):
    """Log density of a zero-mean Gaussian with the supplied covariance."""
    try:
        factor = cho_factor(covariance)
        alpha = cho_solve(factor, residuals)
    except (LinAlgError, ValueError):
        return -np.inf
    log_det = 2 * np.sum(np.log(np.diag(factor[0])))
    return -0.5 * (residuals.size * np.log(2 * np.pi) + residuals @ alpha + log_det)


class AbstractGaussianProcesses(object):

    def __init__(self, *args, **kwargs):
        self.use_stellar_rotation_period = False
        self.use_stellar_activity_decay = False

        """ Additional flags for those GP kernels that are not inherently connected to the stellar activity
            but can be used to model it
        """
        self.use_activity_Prot = False
        self.use_activity_Pdec = False
        self.use_shared_scale = False
        self.use_shared_decay = False
        self.use_shared_hyperparameters = False

        self.hyper_condition_flag = False
        self.rotdec_condition_flag = False
        self.halfrotdec_condition_flag = False
        self.decay_rotation_factor = 0
        self.model_class = 'gaussian_process'


    def _compute_distance(self, bjd0, bjd1):
        """Return signed and squared pairwise time differences."""
        delta = np.subtract.outer(
            np.asarray(bjd0, dtype=float), np.asarray(bjd1, dtype=float)
        )
        return delta, np.square(delta)

    def _rv_observation_mask(self, dataset_names):
        if dataset_names is None:
            if hasattr(self, "_rv_dataset_flag"):
                return np.asarray(self._rv_dataset_flag, dtype=bool)
            dataset_names = (
                name for name, is_rv in self._dataset_rvflag_dict.items() if is_rv
            )

        mask = np.zeros(len(self._dataset_res), dtype=bool)
        for name in dataset_names:
            start, end = self._dataset_nindex[self._dataset_names[name]]
            mask[start:end] = True
        return mask

    def _abstract_print_info(self):

        if self.hyper_condition_flag:
            print('    Hyperparameter condition: True')

        if self.rotdec_condition_flag:
            print('    Decay timescale force to be at least twice the rotation timescale: True')

        if self.halfrotdec_condition_flag:
            print('    Decay timescale timescale force to be at least half the rotation timescale: True')

        if self.decay_rotation_factor > 0.0:
            print('    Minimum ratio of decay / rotation timescales: {0:.3f}'.format(self.decay_rotation_factor))
            if self.rotdec_condition_flag:
                print('        WARNING: will override rotation_decay_condition')
            if self.halfrotdec_condition_flag:
                print('        WARNING: will override halfrotation_decay_condition')


    def _prepare_hyperparameter_conditions(self, mc, **kwargs):


        if kwargs.get('hyperparameters_condition', False):
            self.hyper_condition_flag = True
            self.hyper_condition = self._hypercond_01
        else:
            self.hyper_condition = self._hypercond_00

        if kwargs.get('rotation_decay_condition', False):
            self.rotdec_condition_flag = True
            self.rotdec_condition = self._hypercond_02
        else:
            self.rotdec_condition = self._hypercond_00

        if kwargs.get('halfrotation_decay_condition', False):
            self.halfrotdec_condition_flag = True
            self.halfrotdec_condition = self._hypercond_03
        else:
            self.halfrotdec_condition = self._hypercond_00

        self.rotdec_factor_condition = self._hypercond_00
        if kwargs.get('decay_rotation_factor', False):
            self.decay_rotation_factor = kwargs.get('decay_rotation_factor', 0)
            self.rotdec_factor_condition = self._hypercond_04

        if kwargs.get('rotation_decay_factor', False):
            self.decay_rotation_factor = kwargs.get('rotation_decay_factor', 0)
            self.rotdec_factor_condition = self._hypercond_04
            print('    decay_rotation_factor: {0:.3f}'.format(self.decay_rotation_factor))

    def _prepare_shared_hyperparameters(self, pam_scale=None, pam_decay=None, **kwargs):

        for keyword in keywords_shared_hyperparameters:
            self.use_shared_hyperparameters =  kwargs.get(keyword, self.use_shared_hyperparameters)
        if self.use_shared_hyperparameters:
            self.use_shared_scale  = True
            self.use_shared_decay  = True
            pams_copy = self.list_pams_dataset.copy()
            for pam in pams_copy:
                self.list_pams_common.update([pam])
                self.list_pams_dataset.discard(pam)
            print('    shared hyperparameters:  True')


        for keyword in keywords_shared_timescale:
            self.use_shared_scale =  kwargs.get(keyword, self.use_shared_scale)
        if self.use_shared_scale and pam_scale is not None:
            self.list_pams_common.update([pam_scale])
            self.list_pams_dataset.discard(pam_scale)
            print('    shared time scale:  True')

        for keyword in keywords_shared_decay:
            self.use_shared_decay =  kwargs.get(keyword, self.use_shared_decay)
        if self.use_shared_decay and pam_decay is not None:
            self.list_pams_common.update([pam_decay])
            self.list_pams_dataset.discard(pam_decay)
            print('    shared time decay:  True')

    def _check_extra_conditions(self, **kwargs):

        flag_check = [self.use_activity_Prot, self.use_activity_Pdec, self.use_stellar_rotation_period, self.use_stellar_activity_decay]
        if sum(flag_check) > 1:
            print("UNRECOVERABLE ERROR model {0:s} :".format(self.common_ref))
            print('The rotation and decay flags are mutually exclusive. Please choose one of the following options:')
            print('use_activity_Prot, use_activity_Pdec, use_stellar_rotation_period, use_stellar_activity_decay')
            raise ValueError()

    def _prepare_rotation_replacement(self, mc, parameter_name ='Prot', common_pam=True, check_common=True, **kwargs):

        if check_common:
            for common_ref in self.common_ref:
                if mc.common_models[common_ref].model_class == 'activity':
                    for keyword in keywords_stellar_rotation:

                        self.use_stellar_rotation_period = getattr(mc.common_models[common_ref], keyword, self.use_stellar_rotation_period)
                    break

        for keyword in keywords_activity_Prot:
            self.use_activity_Prot = kwargs.get(keyword, self.use_activity_Prot)


        if self.use_activity_Prot:
            self.list_pams_common.update(['Prot'])
            if common_pam:
                self.list_pams_common.discard(parameter_name)
            else:
                self.list_pams_dataset.discard(parameter_name)

        for keyword in keywords_stellar_rotation:
            self.use_stellar_rotation_period = kwargs.get(keyword, self.use_stellar_rotation_period)

        if self.use_stellar_rotation_period:
            self.list_pams_common.update(['rotation_period'])
            if common_pam:
                self.list_pams_common.discard(parameter_name)
            else:
                self.list_pams_dataset.discard(parameter_name)

        flag_check = [self.use_activity_Prot, self.use_stellar_rotation_period]
        if sum(flag_check) > 1:
            print("UNRECOVERABLE ERROR model {0:s} :".format(self.common_ref))
            raise ValueError('The rotation and Prot flags are mutually exclusive. Please choose one of the following options: '
                                'use_activity_Prot, use_stellar_rotation_period')

    def _prepare_decay_replacement(self, mc, parameter_name ='Pdec', common_pam=True,  check_common=True, **kwargs):

        if check_common:
            for common_ref in self.common_ref:
                if mc.common_models[common_ref].model_class == 'activity':
                    for keyword in keywords_stellar_activity_decay:
                        self.use_stellar_activity_decay = getattr(mc.common_models[common_ref], keyword, self.use_stellar_activity_decay)
                    break

        for keyword in keywords_activity_Pdec:
            self.use_activity_Pdec = kwargs.get(keyword, self.use_activity_Pdec)

        if self.use_activity_Pdec:
            self.list_pams_common.update(['Pdec'])
            if common_pam:
                self.list_pams_common.discard(parameter_name)
            else:
                self.list_pams_dataset.discard(parameter_name)


        for keyword in keywords_stellar_activity_decay:
            self.use_stellar_activity_decay = kwargs.get(keyword, self.use_stellar_activity_decay)

        if self.use_stellar_activity_decay:
            self.list_pams_common.update(['activity_decay'])
            if common_pam:
                self.list_pams_common.discard(parameter_name)
            else:
                self.list_pams_dataset.discard(parameter_name)

        flag_check = [self.use_activity_Pdec, self.use_stellar_activity_decay]
        if sum(flag_check) > 1:
            print("UNRECOVERABLE ERROR model {0:s} :".format(self.common_ref))
            raise ValueError('The rotation and Prot flags are mutually exclusive. Please choose one of the following options: '
                                'use_activity_Pdec, use_stellar_activity_decay')


    def _set_derivative_option(self, mc, dataset, return_flag=False, **kwargs):

        #if dataset.kind in ['H-alpha', 'FWHM', 'EWs', 'Ca_HK', 'S_index']:
        if dataset.kind in activity_noderivative:
            use_derivative = False
        else:
            use_derivative = True

        if 'derivative'in kwargs:
            use_derivative = kwargs['derivative'].get(dataset.name_ref, use_derivative)
        elif dataset.name_ref in kwargs:
            use_derivative = kwargs[dataset.name_ref].get('derivative', use_derivative)
        else:
            print('    WARNING: derivative option not set for dataset {0:s}. Using default value: {1:s}'.format(dataset.name_ref, str(use_derivative)))

        """ instead of taking an action on the parameter, the flag is returned"""
        if return_flag:
            return use_derivative

        if not use_derivative:
            try:
                self.fix_list[dataset.name_ref]['rot_amp']=[0., 0.]
            except:
                self.fix_list[dataset.name_ref] = {'rot_amp': [0., 0.]}

    def update_parameter_values(self,
                                parameter_values,
                                input_prepend='',
                                replace_rotation='Prot',
                                replace_decay='Pdec'):

        if input_prepend == '':
            prepend = ''
        else:
            prepend = input_prepend + '__'

        if self.use_activity_Prot:
            parameter_values[replace_rotation] = parameter_values['Prot']

        if self.use_activity_Pdec:
            parameter_values[replace_decay] = parameter_values['Pdec']

        if self.use_stellar_rotation_period:
            parameter_values[replace_rotation] = parameter_values['rotation_period']

        if self.use_stellar_activity_decay:
            parameter_values[replace_decay] = parameter_values['activity_decay']

    def check_hyperparameter_values(self, parameter_values, pam_scale=None, pam_decay=None):

        if pam_scale is not None:
            parameter_values['Prot'] = parameter_values[pam_scale]
        if pam_decay is not None:
            parameter_values['Pdec'] = parameter_values[pam_decay]

        if not self.hyper_condition(parameter_values):
            return False
        if not self.rotdec_condition(parameter_values):
            return False
        if not self.halfrotdec_condition(parameter_values):
            return False
        if not self.rotdec_factor_condition(parameter_values):
            return False

        return True

    def _hypercond_04(self, parameter_values):
        #Condition on Rotation period and decay timescale
        return parameter_values['Pdec'] > self.decay_rotation_factor * parameter_values['Prot']

    @staticmethod
    def _hypercond_00(parameter_values):
        #Condition from Rajpaul 2017, Rajpaul+2021
        return True

    @staticmethod
    def _hypercond_01(parameter_values):
        # Condition from Rajpaul 2017, Rajpaul+2021
        # Taking into account that Pdec^2 = 2*lambda_2^2
        return parameter_values['Pdec']**2 > (3. / 2. / np.pi) * parameter_values['Oamp']**2 * parameter_values['Prot']**2

    @staticmethod
    def _hypercond_02(parameter_values):
        #Condition on Rotation period and decay timescale
        return parameter_values['Pdec'] > 2. * parameter_values['Prot']

    @staticmethod
    def _hypercond_03(parameter_values):
        #Condition on Rotation period and decay timescale
        return parameter_values['Pdec'] > 0.5 * parameter_values['Prot']

