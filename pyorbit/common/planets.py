from pyorbit.subroutines.common import *
from pyorbit.common.abstract_common import *

from pyorbit.subroutines.common import np, convert_rho_to_ars, convert_b_to_i
import pyorbit.subroutines.constants as constants
import pyorbit.subroutines.kepler_exo as kepler_exo
from pyorbit.keywords_definitions import *
from packaging.version import Version


class CommonPlanets(AbstractCommon):

    r"""
    Inherited class from AbstractCommon

    For computational reason it is better to fit :math:`\sqrt{e}\sin{\omega}` and :math:`\sqrt{e}\cos{\omega}`.

    Attributes:
        :model_class (string): identify the kind of class
        :list_pams: all the possible parameters that can be assigned to a planet are listed here
        :default_bounds: these default boundaries are used when the user does not define them in the yaml file
        :recenter_pams: circular parameters that may need a recentering around the most likely value after the global
            optimization run
        :period_average: variable used only by TRADES
    """

    model_class = 'planet'

    r""" choice to parametrize the eccentricity and argument of pericenter:
        Standard: $e$ and $\omega$
        Ford2006: $e \cos{\omega }$ and $e \sin{\omega}$
        Eastman2013: $\sqrt{e} \cos{\omega }$ and $\sqrt{e} \sin{\omega}$
    """
    parametrization_list = ['Ford2006', 'Eastman2013', 'Standard',
                            'Ford2006_Tcent', 'Eastman2013_Tcent', 'Standard_Tcent',
                            'Ford2006_Tc', 'Eastman2013_Tc', 'Standard_Tc']
    orbit_list = ['circular', 'keplerian', 'dynamical', 'apodized']


    parameters_dictionary = {
        'P': # Orbital period of the planet
            {
                'bounds': [0.4, 100000.0],
                'priors': ['Uniform', []],
                'spaces': 'Log_Base2',
                'fixed' : None,
                'unit': 'days',
            },
        'K': # RV semi-amplitude, in m/s
            {
                'bounds': [0.001, 2000.0],
                'priors': ['Uniform', []],
                'spaces': 'Log_Base2',
                'fixed' : None,
            },
        'Tc':
            {
                'bounds': [0.0, 1000.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : None,
            },
        'Tc_Tref':
            {
                'bounds': [0.0, 1000.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : None,
            },
        'mean_long':
            {
                'bounds': [0.0, 360.],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0000,
            },
        'e_coso':
            {
                'bounds': [-1.0, 1.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0000,
            },
        'e_sino':
            {
                'bounds': [-1.0, 1.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0000,
            },
        'sre_coso':
            {
                'bounds': [-1.0, 1.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0000,
            },
        'sre_sino':
            {
                'bounds': [-1.0, 1.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0000,
            },
        'e':
            {
                'bounds': [0.0, 1.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0000,
            },
        'omega':
            {
                'bounds': [0.0, 360.],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 90.,
            },
        'M_Me':
            {
                'bounds': [0.05, 1000.0],
                'priors': ['Uniform', []],
                'spaces': 'Log_Base2',
                'fixed' : None,
            },
        'M_Ms':
            {
                'bounds': [0.000000001, 0.5],
                'priors': ['Uniform', []],
                'spaces': 'Log_Base2',
                'fixed' : None,
            },
        'Me_Ms':
            {
                'bounds': [0.1, 2000.],
                'priors': ['Uniform', []],
                'spaces': 'Log_Base2',
                'fixed' : None,
            },
        'i':
            {
                'bounds':  [0.0, 180],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 90.,
            },
        'Omega':
            {
                'bounds':  [0.0, 360.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 180.,
            },
        'R_Rs':
            {
                'bounds': [0.00001, 0.5],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.05,
            },
        'a_Rs':
            {
                'bounds': [0.00001, 500.],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 1.0,
            },
        'T_41':
            {
                'bounds': [0.001, 2.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.1,
            },
        'b':
            {
                'bounds': [0.0, 2.0],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0,
            },
        'lambda':
            {
                'bounds': [-180.0000, 180.0000],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0,
            },
        'phase_amp':
            {
                'bounds':  [0.00, 0.50],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0,
            },
        'delta_occ':
            {
                'bounds': [0.00, 0.50],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0,
            },
        'phase_off':
            {
                'bounds': [-180.0, 180.0],  #FIX
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0,
            },
        'albedo':
            {
                'bounds': [0., 1.],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0,
            },
        'redist':
            {
                'bounds': [0., 1.],
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : 0.0,
            },
        'insol':
            {
                'bounds': [0, 1000000000],
                'priors': ['Uniform', []],
                'spaces': 'Log_Base2',
                'fixed' : 1.00000,
            },
        'apo_center':
            {
                'bounds': {},
                'priors': ['Uniform', []],
                'spaces': 'Linear',
                'fixed' : None,
            },
        'apo_timescale':
            {
                'bounds': [10., 100000.0],
                'priors': ['Uniform', []],
                'spaces': 'Log_Base10',
                'fixed' : None,
            },
    }

    recenter_pams = {'mean_long', 'omega', 'Omega'}

    """ Class attribute, so that it is defined for planets saved by previous versions as well """
    eccentricity_vector = ('e_coso', 'e_sino', 'sre_coso', 'sre_sino')
    use_transit_duration = False
    use_linear_ephemeris = False
    linear_ephemeris = None

    def __init__(self, *args, **kwargs):
        super(CommonPlanets, self).__init__(*args, **kwargs)

        self.orbit = 'keplerian'
        self.parametrization = 'Eastman2013'

        self.use_inclination = False
        self.use_scaled_semimajor_axis = False
        self.use_semimajor_axis = False
        self.use_time_inferior_conjunction = False
        self.use_mass = False
        self.use_scaled_mass = False
        self.use_stellar_scaled_mass = False
        self.use_shared_ttvs = False
        self.use_longitude_of_nodes = False

        self.omega_star = True

        self.period_average = None
        # Variable used only by TRADES

        self.compute_inclination = True
        self.compute_time_inferior_conjunction = True
        self.compute_mass = False
        self.compute_mean_longitude = False
        self.compute_scaled_semimajor_axis = True
        self.compute_semimajor_axis = True
        self.compute_semimajor_axis_from_mass = False
        self.compute_planet_mass = False

    def initialize_model(self, mc, **kwargs):

        self.reference_time = mc.reference_time

        self.use_circular_orbit = kwargs.get('use_circular_orbit', False)
        self.orbit = kwargs.get('orbit', self.orbit)

        if self.orbit in self.orbit_list:

            if self.orbit == 'circular' or self.use_circular_orbit:
                self.fix_list['e'] = np.asarray([0.000, 0.0000], dtype=np.double)
                self.fix_list['omega'] = np.asarray([90.0, 0.0000], dtype=np.double)

        else:
            print("UNRECOVERABLE ERROR model {0:s} :".format(self.common_ref))
            print('    {0:s} orbital model not supported, check configuration file'.format(self.orbit))
            quit()


        self.parametrization = kwargs.get('parametrization', self.parametrization)
        if self.parametrization in self.parametrization_list:
            if self.parametrization[-5:] == 'Tcent' or self.parametrization[-5:] == 'Tc':
                self.use_time_inferior_conjunction = True
        else:
            print("UNRECOVERABLE ERROR model {0:s} :".format(self.common_ref))
            print('    {0:s} parametrization not supported, check configuration file'.format(self.parametrization))
            quit()

        self.use_scaled_semimajor_axis = kwargs.get('use_scaled_semimajor_axis', self.use_scaled_semimajor_axis)
        if self.use_scaled_semimajor_axis:
            self.compute_scaled_semimajor_axis = False

        self.use_semimajor_axis = kwargs.get('use_semimajor_axis', self.use_semimajor_axis)
        if self.use_semimajor_axis:
            self.compute_semimajor_axis = False

        self.use_inclination = kwargs.get('use_inclination', self.use_inclination)
        if self.use_inclination:
            self.compute_inclination = False

        self.use_mass = kwargs.get('use_mass', self.use_mass)

        self.use_scaled_mass = kwargs.get('use_scaled_mass', self.use_scaled_mass)
 
        self.use_stellar_scaled_mass = kwargs.get('use_stellar_scaled_mass', self.use_stellar_scaled_mass)


        """ The total transit duration T_41 replaces the scaled semi-major axis, which is computed by
            inverting Winn (2010), eq. 14. The inversion holds for circular orbits, and only the
            transit models support it """
        self.use_transit_duration = kwargs.get('use_transit_duration', self.use_transit_duration)
        if self.use_transit_duration:
            if not (self.orbit == 'circular' or self.use_circular_orbit) \
                or self.use_scaled_semimajor_axis or self.use_semimajor_axis or self.use_inclination \
                or self.use_mass or self.use_scaled_mass or self.use_stellar_scaled_mass:
                print("UNRECOVERABLE ERROR model {0:s} :".format(self.common_ref))
                print('    use_transit_duration requires a circular orbit and the impact parameter, and it')
                print('    cannot be combined with use_scaled_semimajor_axis, use_semimajor_axis, use_mass,')
                print('    use_scaled_mass or use_stellar_scaled_mass')
                quit()
            self.compute_scaled_semimajor_axis = False

        self.use_linear_ephemeris = kwargs.get('use_linear_ephemeris', False)
        self.use_time_inferior_conjunction = self.use_linear_ephemeris or kwargs.get(
            'use_time_inferior_conjunction', self.use_time_inferior_conjunction)
        if self.use_time_inferior_conjunction:
            self.compute_time_inferior_conjunction = False
            self.compute_mean_longitude = True
        else:
            self.compute_time_inferior_conjunction = True
            self.compute_mean_longitude = False

        self.use_longitude_of_nodes = kwargs.get('use_longitude_of_nodes', self.use_longitude_of_nodes)

        for use_shared_ttvs in keywords_shared_ttv:
            self.use_shared_ttvs = kwargs.get(use_shared_ttvs, self.use_shared_ttvs)
            if self.use_shared_ttvs:
                break

        """ list of expected transit times for a planet, to exclude the most obvious deviant solution and speed up PyDE optimization """ 
        for tc_list in keywords_tc_list:
            self.tc_list = kwargs.get(tc_list, None)
            if self.tc_list:
                break

        for tc_tols in keywords_tc_tolerance:
            self.tc_tols = kwargs.get(tc_tols, None)
            if self.tc_tols:
                break

        """ file with excluded time ranges (t_min t_max, same time system as the data) where the planet was
            observed but did NOT transit, as obs_excluded.dat in TRADES: solutions with a transit (T0, T1 or T4)
            inside any range are rejected """
        self.excluded_windows = kwargs.get('excluded_windows', None)

        """ name of the column in the ancillary file associated to the a given planet
        for the identification of a transit whem measuring TTVs"""
        for tc_flag in keywords_tc_flag:
            self.tc_flag = kwargs.get(tc_flag, None)
            if self.tc_flag:
                break

        if Version(mc.pyorbit_version) <= Version("11.1.0"):
            self.default_Omega = 0.00
        else:
            self.default_Omega = 180.00


    def print_info(self):
        print("*** planet {0:s} global parameters:".format(self.common_ref))

        if self.orbit == 'circular' or self.use_circular_orbit:
            print('    orbital model: circular')
        else:
            print("    orbital model: ", self.orbit)
        print("    orbital parametrization: ", self.parametrization)
        if self.use_time_inferior_conjunction:
            print("    time of inferior conjunction replacing mean longitude as a free parameter: ", self.use_time_inferior_conjunction)
        else:
            print('    mean longitude as free parameter (non-transiting planets or dynamical model): ', True)

        print("    default longitude of ascending node (when fixed): ", self.default_Omega)

        if self.use_scaled_semimajor_axis:
            print("    scaled semi-major axis replacing stellar density as a free parameter: ", self.use_scaled_semimajor_axis)
        if self.use_transit_duration:
            print("    total transit duration T_41 replacing stellar density as a free parameter: ", self.use_transit_duration)
        if self.use_semimajor_axis:
            print("    semi-major axis in AU replacing period as a free parameter: ", self.use_semimajor_axis)
        if self.use_inclination:
            print("    inclination replacing impact parameter as a free parameter: ", self.use_inclination)
        if self.use_mass :
            print("    planetary mass replacing RV semi-amplitude as a free parameter: ", self.use_mass)
            print('        WARNING: You will need to use either inclination or impact parameter as free/fixed parameter')

        if self.compute_semimajor_axis_from_mass:
            print("    planetary semi-major axis computed from planet/star masses: ", self.compute_semimajor_axis_from_mass)
            print("       WARNING: this flag should be true only if you are fitting for planetary masses")
            print("                and stellar density is not a free/fixed parameter (e.g. as in transit fitting)")

        if self.use_scaled_mass :
            print('    scaled planetary mass replacing RV semi-amplitude as a free parameter: ', self.use_scaled_mass)
            print('        WARNING: You will need to use either inclination or impact parameter as free/fixed parameter')

        if self.use_stellar_scaled_mass :
            print('    scaled planetary mass in stellar unit replacing RV semi-amplitude as a free parameter: ', True)
            print('        WARNING: You will need to use either inclination or impact parameter as free/fixed parameter')

        if self.use_longitude_of_nodes:
            print("    longitude of ascending node as a free parameter: ", self.use_longitude_of_nodes)

        if self.use_shared_ttvs:
            print("    use of a single Tc for observations covering the same transit (TTVs): ", self.use_shared_ttvs)

        if self.tc_list:
            print('    list of times of inferior conjuctions: ', self.tc_list)
        if self.excluded_windows:
            print('    windows without transits (excluded): ', self.excluded_windows)

        if self.tc_flag:
                print('    dataset flag of times of inferior conjuctions: ', self.tc_flag)


        print()

    def define_parameter_properties(self, ndim, output_lists, parameters_list):
        if self.use_linear_ephemeris:
            parameters_list = OrderedSet(parameters_list) - {'P', 'Tc'}
        return super().define_parameter_properties(ndim, output_lists, parameters_list)

    def define_derived_parameters(self):

        derived_list = []

        if 'e_coso' in self.sampler_parameters and  \
            'e_sino' in self.sampler_parameters:

            pam00_index = self.sampler_parameters['e_coso']
            pam01_index = self.sampler_parameters['e_sino']

            try:
                del self.parameter_index['e_coso']
                del self.parameter_index['e_sino']
            except:
                pass

            if 'e' not in self.parameter_index:
                self.transformation['e'] = get_2var_e
                self.parameter_index['e'] = [pam00_index, pam01_index]
                derived_list.append('e')

            if 'omega' not in self.parameter_index:
                self.transformation['omega'] = get_2var_o
                self.parameter_index['omega'] = [pam00_index, pam01_index]
                derived_list.append('omega')

        if 'sre_coso' in self.sampler_parameters and  \
            'sre_sino' in self.sampler_parameters:

            pam00_index = self.sampler_parameters['sre_coso']
            pam01_index = self.sampler_parameters['sre_sino']

            try:
                del self.parameter_index['sre_coso']
                del self.parameter_index['sre_sino']
            except:
                pass

            if 'e' not in self.parameter_index:
                self.transformation['e'] = get_2var_sre
                self.parameter_index['e'] = [pam00_index, pam01_index]
                derived_list.append('e')

            if 'omega' not in self.parameter_index:
                self.transformation['omega'] = get_2var_o
                self.parameter_index['omega'] = [pam00_index, pam01_index]
                derived_list.append('omega')

            #if 'mean_long' in self.sampler_parameters:
            #    pam00_index = self.sampler_parameters['P']
            #    pam01_index = self.sampler_parameters['mean_long']

            #    if 'Tc_Tref' not in self.parameter_index:
            #        self.transformation['Tc_Tref'] = kepler_exo.kepler_compute_deltaTc_from_meanlong
            #        self.parameter_index['Tc_Tref'] = [pam00_index, pam01_index]
            #        derived_list.append('Tc_Tref')

        for pam in derived_list:
            if pam not in self.bounds:
                self.bounds[pam] = self.default_bounds[pam]

            if pam not in self.prior_pams:

                if pam in self.bounds:
                    self.prior_pams[pam] = self.bounds[pam]
                else:
                    self.prior_pams[pam] = self.default_bounds[pam]

                self.prior_kind[pam] = 'Uniform'

        return


    def return_priors(self, theta, parameter_value=None):
        """ define_derived_parameters replaces the eccentricity vector with e and omega in
        self.parameter_index, so the inherited method evaluates only the priors on e and omega.
        The priors on the sampled e_coso, e_sino, sre_coso and sre_sino are added here.
        The derived omega is between -180 and 180 degrees: a prior centred outside this range
        is evaluated at the equivalent angle closest to its centre. """

        if parameter_value is None:
            parameter_value = self.convert(theta)

        if self.has_periodic_omega_prior():
            parameter_value = dict(parameter_value)
            center = self.prior_pams['omega'][0]
            parameter_value['omega'] = center + (parameter_value['omega'] - center + 180.) % 360. - 180.

        prior_out = super().return_priors(theta, parameter_value)

        for pam in self.eccentricity_vector:
            if pam in self.sampler_parameters and pam not in self.parameter_index:
                value = self.transformation[pam](
                    theta, self.fixed, self.sampler_parameters[pam])
                prior_out += sampled_log_prior(
                    self.prior_kind[pam], self.bounds[pam], self.prior_pams[pam],
                    value, self.transformation[pam])

        return prior_out

    def has_periodic_omega_prior(self):
        return 'omega' in self.parameter_index and 'omega' not in self.sampler_parameters \
            and 'omega' not in self.fix_list and self.prior_kind['omega'] in ('Gaussian', 'Normal') \
            and not (getattr(self, 'multivariate_priors', False) and 'omega' in self.multivariate_pams)

    def define_starting_point_from_derived(self, starting_point, var_sampler):
        r"""
        Eccentricity and argument of pericenter require a special treatment

        since they can be provided as fixed individual values or may need to be combined
        in :math:`\sqrt{e}\sin{\omega}` and :math:`\sqrt{e}\cos{\omega}` if are both free variables

        Args:
            :starting_point:
            :var_sampler:
        Returns:
            :bool:

        """
        if var_sampler == 'sre_coso' or var_sampler=='sre_sino':

            if 'e' in self.starts and 'omega' in self.starts:

                starting_point[self.sampler_parameters['sre_coso']] = \
                    np.sqrt(self.starts['e']) * np.cos(self.starts['omega'] * constants.deg2rad)
                starting_point[self.sampler_parameters['sre_sino']] = \
                    np.sqrt(self.starts['e']) * np.sin(self.starts['omega'] * constants.deg2rad)

            elif 'sre_coso' in self.starts and 'sre_sino' in self.starts:
                starting_point[self.sampler_parameters['sre_coso']] = self.starts['sre_coso']
                starting_point[self.sampler_parameters['sre_sino']] = self.starts['sre_sino']

            return True

        if var_sampler == 'e_coso' or var_sampler=='e_sino':

            if 'e' in self.starts and 'omega' in self.starts:
                starting_point[self.sampler_parameters['e_coso']] = \
                    self.starts['e'] * np.cos(self.starts['omega'] * constants.deg2rad)
                starting_point[self.sampler_parameters['e_sino']] = \
                    self.starts['e'] * np.sin(self.starts['omega'] * constants.deg2rad)

            elif 'e_coso' in self.starts and 'e_sino' in self.starts:
                starting_point[self.sampler_parameters['e_coso']] = self.starts['e_coso']
                starting_point[self.sampler_parameters['e_sino']] = self.starts['e_sino']

            return True

        return False


    def update_parameter_values_for_dynamical(self, parameter_values, input_prepend=''):

        if input_prepend == '':
            prepend = ''
        else:
            prepend = input_prepend + '__'


        if self.compute_semimajor_axis_from_mass and self.compute_scaled_semimajor_axis:

            """ Inclination must be known if the mass has to be computed from the RV semi-amplitude """
            if self.compute_planet_mass:
                sin_i = abs(np.sin(parameter_values[prepend+"i"]*constants.deg2rad))
                parameter_values[prepend+'M_Me'] = kepler_exo.kepler_get_planet_mass(
                    parameter_values[prepend+'P'],
                    parameter_values[prepend+'K'],
                    parameter_values[prepend+'e'],
                    parameter_values['mass'],
                    approximation_limit=10,
                    verbose=False) * constants.Msear / sin_i

            parameter_values[prepend+'a_AU']= convert_PMsMp_to_a(
                    parameter_values[prepend+'P'],
                    parameter_values['mass'],
                    parameter_values[prepend+'M_Me'])
            parameter_values[prepend+'a_Rs'] = convert_a_to_ars(parameter_values[prepend+'a_AU'], parameter_values['radius'])

            """ To compute the inclination from the impact parameter, the scaled semi-major axis must be known 
                In this case, the scaled semimajor axis is derived from the mass of the planet and the mass of the star
            """
            if self.compute_inclination:
                parameter_values[prepend+'i'] = convert_b_to_i(
                    parameter_values[prepend+'b'], parameter_values[prepend+'e'],
                    parameter_values[prepend+'omega'], parameter_values[prepend+'a_Rs'])

        else:
            if self.compute_inclination:
                if self.compute_scaled_semimajor_axis:
                    parameter_values[prepend+'a_Rs'] = convert_rho_to_ars(parameter_values[prepend+'P'], parameter_values['density'])
                parameter_values[prepend+'i'] = convert_b_to_i(
                    parameter_values[prepend+'b'], parameter_values[prepend+'e'], parameter_values[prepend+'omega'], parameter_values[prepend+'a_Rs'])

            if self.compute_semimajor_axis:
                if self.compute_scaled_semimajor_axis:
                    parameter_values[prepend+'a_Rs'] = convert_rho_to_ars(parameter_values[prepend+'P'], parameter_values['density'])
                parameter_values[prepend+'a_AU'] = convert_ars_to_a(parameter_values[prepend+'a_Rs'], parameter_values['radius'])

            if self.compute_planet_mass:
                """ Recompute the mass with the updated inclination """
                sin_i = abs(np.sin(parameter_values[prepend+"i"]*constants.deg2rad))
                parameter_values[prepend+'M_Me'] = kepler_exo.kepler_get_planet_mass(
                    parameter_values[prepend+'P'],
                    parameter_values[prepend+'K'],
                    parameter_values[prepend+'e'],
                    parameter_values['mass'],
                    approximation_limit=10,
                    verbose=False) * constants.Msear / sin_i


        if self.compute_time_inferior_conjunction:
            parameter_values[prepend+'Tc']= kepler_exo.kepler_compute_deltaTc_from_meanlong(
                parameter_values[prepend+'P'],
                parameter_values[prepend+'mean_long'],
                parameter_values[prepend+'e'],
                parameter_values[prepend+'omega'],
                parameter_values[prepend+'Omega']) + self.reference_time

        if self.compute_mean_longitude:
            parameter_values[prepend+'mean_long'] = kepler_exo.kepler_compute_meanlong_from_deltaTc(
                parameter_values[prepend+'P'],
                parameter_values[prepend+'Tc'] - self.reference_time,
                parameter_values[prepend+'e'],
                parameter_values[prepend+'omega'],
                parameter_values[prepend+'Omega'])

            parameter_values[prepend+'Tperi'] = kepler_exo.kepler_compute_deltaTperi_from_deltaTc(
                    parameter_values[prepend+'P'],
                    parameter_values[prepend+'Tc'] - self.reference_time,
                    parameter_values[prepend+'e'],
                    parameter_values[prepend+'omega'])
        else:
            parameter_values[prepend+'Tperi'] = kepler_exo.kepler_compute_deltaTperi_from_meanlong(
                    parameter_values[prepend+'P'],
                    parameter_values[prepend+'mean_long'],
                    parameter_values[prepend+'e'],
                    parameter_values[prepend+'omega'],
                    parameter_values[prepend+'Omega'])