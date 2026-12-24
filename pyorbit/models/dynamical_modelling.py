
from pyorbit.subroutines.common import *
from pyorbit.models.abstract_model import AbstractModel
import pyorbit.subroutines.kepler_exo as kepler_exo
from pyorbit.subroutines.transformations import *

try:
    from pytrades import pytrades
except (ModuleNotFoundError,ImportError):
    pass

class AbstractDynamical(object):

    def __init__(self, *args, **kwargs):

        ''' Orbital parameters to be used in the dynamical fit '''
        self.list_pams_common = OrderedSet([
            'P',     # Period in days
            'Omega', # longitude of ascending node
            'e',     # eccentricity, uniform prior - to be fixed
            #'R_Rs',  # planet radius (in units of stellar radii)
            'omega', # argument of pericenter
            #'i',     # inclination in degrees
        ])

        self.list_pams_dataset = OrderedSet()
        self.dynamical_model = True

    # brainless workaround
    def _prepare_dynamical_parameters(self, mc, **kwargs):

        _prepare_planet_parametrization(self, mc, **kwargs)
        _prepare_planet_scaled_semimajor_axis(self, mc, **kwargs)
        _prepare_planet_mass(self, mc, **kwargs)
        _prepare_stellar_mass(self, mc, **kwargs)
        _prepare_planet_inclination(self, mc, **kwargs)
        _prepare_planet_time_inferior_conjunction(self, mc, **kwargs)

class RVdynamical(AbstractModel, AbstractDynamical):
    model_class = 'radial_velocities'

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        super(AbstractModel, self).__init__(*args, **kwargs)

    # brainless workaround
    def initialize_model(self, mc, **kwargs):
        self._prepare_dynamical_parameters(mc, **kwargs)

class TransitTimeDynamical(AbstractModel, AbstractDynamical):
    model_class = 'transit_times'

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        super(AbstractModel, self).__init__(*args, **kwargs)

    # brainless workaround
    def initialize_model(self, mc, **kwargs):
        self._prepare_dynamical_parameters(mc, **kwargs)


class DynamicalIntegrator:
    def __init__(self):
        self.model_name = 'dynamical_integrator'
        self.dynamical_integrator = 'TRADES'

        self.dynamical_set = {}
        self.t0_planet_idflag = {}
        self.planet_idflag = {}

        self.to_be_initialized = True

        # stability checks passed to TRADES (can be changed from the yaml 'parameters' section)
        self.encounter_check = True
        self.do_hill_check = False
        self.amd_hill_check = False
        self.rv_res_gls = False

        print("+++ {0:s} WARNING:".format(self.model_name))
        print('    Dynamical modelling requires the use of the stellar mass')
        print('    This may cause a clash with models requiring stellar density and radius, e.g., RM modelling')
        print('    The use of a multivariate approach is strongly suggested')
        print('    You can control the behaviour of mass/radius/density with the specific keywords')
        print('    compute_mass, compute_radius, compute_density')
        print()

    def __setstate__(self, state):
        self.__dict__.update(state)
        # TRADES keeps its native state in the process that initialized it.
        self.to_be_initialized = True

    def compute(self, mc, theta, x_input=None, *args, **kwargs):
        """
        Run the appropriate subroutine according to chosen dynamical integrator
        :param mc:
        :return:
        """

        if self.dynamical_integrator == 'TRADES':
            output = self.compute_trades(mc, theta, x_input, *args, **kwargs)
        #if self.dynamical_integrator == 'ttvfast':
        #    output = self.compute_ttvfast(mc, *args, **kwargs)
        return output

    def prepare_trades(self, mc):
        """
        :param mc:
        :return:
        """
        dataset_rv = 0
        dataset_lc = 0
        int_buffer = dict(rv_time=[], rv_ref=[],
                          lc_time=[], lc_ref=[],
                          t0_time=[], t0_ref=[], key_ref={})


        """ Putting all the RV epochs in the same array, flagging in the temporary buffer
            the stored values according to their dataset of origin
        """
        for dataset_name, dataset in mc.dataset_dict.items():
            if dataset.dynamical is False: continue
            if dataset.kind == 'radial_velocity':
                int_buffer['rv_time'].extend(dataset.x.tolist())
                int_buffer['rv_ref'].extend(dataset.x * 0.0 + dataset_rv)
                int_buffer['key_ref'][dataset_name] = dataset_rv
                dataset_rv += 1
            elif dataset.kind == 'photometry':
                int_buffer['lc_time'].extend(dataset.x.tolist())
                dataset_lc += 1
            elif dataset.kind == 'transit_time':
                int_buffer['t0_time'].extend(dataset.x.tolist())

        self.dataset_key_ref = int_buffer['key_ref']

        """ Excluded time ranges (as obs_excluded.dat in TRADES): the integration must cover them too.
            File columns: t_min t_max  (a 3-column TRADES line 'body_id t_min t_max' is also accepted) """
        self.excluded_windows = {}
        for planet_name in mc.dynamical_dict:
            win_file = getattr(mc.common_models[planet_name], 'excluded_windows', None)
            if win_file:
                windows = np.atleast_2d(np.genfromtxt(win_file))[:, -2:]
                self.excluded_windows[planet_name] = windows
                int_buffer['t0_time'].extend(windows.flatten().tolist())

        try:
            rv_minmax = [np.amin(int_buffer['rv_time']), np.amax(int_buffer['rv_time'])]
        except ValueError:
            rv_minmax = [mc.reference_time-2, mc.reference_time+2]

        try:
            t0_minmax = [np.amin(int_buffer['t0_time']), np.amax(int_buffer['t0_time'])]
        except ValueError:
            t0_minmax = [mc.reference_time-2, mc.reference_time+2]

        try:
            lc_minmax = [np.amin(int_buffer['lc_time']), np.amax(int_buffer['lc_time'])]
        except ValueError:
            lc_minmax = [mc.reference_time-2, mc.reference_time+2]

        self.ti_beg = np.min([rv_minmax[0], t0_minmax[0], lc_minmax[0]]) - 10
        self.ti_end = np.max([rv_minmax[1], t0_minmax[1], lc_minmax[1]]) + 10
        self.ti_int = self.ti_end - self.ti_beg
        self.ti_ref = np.float64(mc.reference_time)
        self.i_step = np.float64(1.e-3)


        """First iteration to identify the number of transits
        stored for each planet, including the planets in the dynamical
        simulation but without observed transit
        """
        self.n_body = 1  # The star is included among the bodies
        self.duration_check = 1

        for planet_name in mc.dynamical_dict:
            self.n_body += 1
            self.planet_idflag[planet_name] = self.n_body * 1

        self.rv_epochs_argsort = np.argsort(int_buffer['rv_time'])
        self.rv_epochs = np.asarray(int_buffer['rv_time'], dtype=np.float64)[self.rv_epochs_argsort]
        self.rv_epochs_reference = np.asarray(int_buffer['rv_ref'])

        self.encounter_check = getattr(self, 'encounter_check', True)
        self.do_hill_check = getattr(self, 'do_hill_check', False)
        self.amd_hill_check = getattr(self, 'amd_hill_check', False)
        self.rv_res_gls = getattr(self, 'rv_res_gls', False)

        pytrades.args_init(
            self.n_body, # mandatory
            self.duration_check, # duration_check # mandatory
            t_epoch=self.ti_ref, # not needed here
            t_start=self.ti_beg, # not needed here
            t_int=self.ti_int, # not needed here
            encounter_check=self.encounter_check, # better alway True, we do not want close encounters!
            do_hill_check=self.do_hill_check, # at will, as input option
            amd_hill_check=self.amd_hill_check, # at will, as input option
            rv_res_gls=self.rv_res_gls, # at will, as input option
        )


        self.dynamical_pams = {
            'M': np.zeros(self.n_body, dtype=np.float64),
            'R': np.zeros(self.n_body, dtype=np.float64),
            'P': np.zeros(self.n_body, dtype=np.float64),
            'e': np.zeros(self.n_body, dtype=np.float64),
            'omega': np.zeros(self.n_body, dtype=np.float64),
            'i': np.zeros(self.n_body, dtype=np.float64),
            'Omega': np.zeros(self.n_body, dtype=np.float64),
            'mA': np.zeros(self.n_body, dtype=np.float64)
        }


        """ #NEW Introduced in PyORBIT version 11.2.0
            Check if the transit times corresponding to the linear ephemeris are broadly consistent with the
            the list of transit times provided by the user
            The provided transit times may be the observed one or a list of expected transit times knowing
            approximate values for the period and time of inferior conjunction
        """

        #TODO check a keyword to activate this option
        self.tc_comparison_set = {}
        for planet_name in mc.dynamical_dict:
            try:
                self.tc_comparison_set[planet_name] = np.genfromtxt(mc.common_models[planet_name].tc_list)
                if mc.common_models[planet_name].tc_tols is None:
                    tc_tols = 0.1
                else:
                    tc_tols = mc.common_models[planet_name].tc_tols

                err_sel = (self.tc_comparison_set[planet_name][:,2] < tc_tols)

                #print('   Planet %s: Using Tc predictions from file %s' % (planet_name, mc.common_models[planet_name].tc_list))
                #if np.sum(err_sel) > 0:
                #    print('   Planet %s: Using Tc predictions with error inflated to %.3f days (%.2f hours)' % (planet_name, tc_tols, tc_tols*24.))
                #else:
                #    print('   Planet %s: Using Tc predictions' % planet_name)
                #print()
                self.tc_comparison_set[planet_name][err_sel,2] = tc_tols

            except:
                self.tc_comparison_set[planet_name] = None

        self.to_be_initialized = False

        return


    def compute_trades(self, mc, theta, x_input):
        """
            This function compute the expected Tc, durations, RVs, and orbital parameters for dynamically interacting planets.
            The user can specify which planets are subject to interactions, e.g. long-period planets can be approximated
            with a Keplerian function

        Note: starting form version 11.3 of PyORBIT, dynamical modelling is performed assuming a stellar mass equal to one
        and scaled masses for all the other objects in the system. Correction factor to the predicted RV and transit durations
        are applied to account for the actual stellar mass, which is a free parameter of the fit.

        :param mc: the class containing all the information about the model and the datasets
        :param theta: set of parameters optimized by the sampler, in the order specified by the list of parameters of the model
        :param x_input: array of times at which the user wants to compute the model, for plotting purposes
        :return: a dictionary containing the computed values for the datasets, e.g. RVs, transit times, transit durations,
            the orbital parameters for photodynamical modelling, and a flag for the stability of the system

         """

        #time_0 = time.time()

        """ Output initizialization """
        output = {'stable': False, 'pass': True, 'tc_check': True}

        if self.to_be_initialized:
            self.prepare_trades(mc)

        """ Adding star and planetary parameters"""
        star_counter = 0
        for planet_name in mc.dynamical_dict:
            n_plan = self.planet_idflag[planet_name]

            if star_counter == 0:
                star_model = mc.common_models[planet_name].stellar_ref
                star_parameters = mc.common_models[star_model].convert(theta)

                self.dynamical_pams['M'][0] = 1.  # star_parameters['mass']
                self.dynamical_pams['R'][0] = np.power(1. / star_parameters['density'], 1./3.) # star_parameters['radius']
                #star_parameters['density'] = star_parameters['mass']/star_parameters['radius']**3
                star_counter += 1

            parameter_values = mc.common_models[planet_name].convert(theta)
            parameter_values.update(star_parameters)
            mc.common_models[planet_name].update_parameter_values_for_dynamical(parameter_values)

            if self.tc_comparison_set[planet_name] is not None:
                new_idx =  np.round((self.tc_comparison_set[planet_name][:,1] - parameter_values['Tc'])/parameter_values['P'])

                #print('   Planet %s: Checking the consistency of the predicted transit times with the provided list of transit times' % planet_name)
                #print('   Planet %s: Predicted Tc = %.6f, P = %.6f' % (planet_name, parameter_values['Tc'], parameter_values['P']))
                #print('   Planet %s: Provided transit times = %s' % (planet_name, self.tc_comparison_set[planet_name][:,1]))
                #print('   Planet %s: Predicted transit times = %s' % (planet_name, parameter_values['Tc'] + new_idx * parameter_values['P']))
                #print('   Planet %s: Provided transit time uncertainties = %s' % (planet_name, self.tc_comparison_set[planet_name][:,2]))
                #print('   Planet %s: Predicted transit time differences = %s' % (planet_name, np.abs(self.tc_comparison_set[planet_name][:,1] - (parameter_values['Tc'] + new_idx * parameter_values['P']))))


                new_t0 = parameter_values['Tc'] + new_idx * parameter_values['P']
                delta_time = np.abs(self.tc_comparison_set[planet_name][:,1] - new_t0)
                within_transit_window = (delta_time < self.tc_comparison_set[planet_name][:,2]).all()
                #print('   Planet %s: Predicted transit time differences = %s' % (planet_name, delta_time))
                #print('   Planet %s: Within transit window = %s' % (planet_name, within_transit_window))
                #print()
                if not within_transit_window:
                    return {'stable': False, 'pass': False, 'tc_check': False}


            if 'R_Rs' in parameter_values:
                """ Converting the radius from Stellar units to Solar units"""
                self.dynamical_pams['R'][n_plan-1] = parameter_values['R_Rs'] * self.dynamical_pams['R'][0]
            else:
                """ Default value: slightly more than 1 Earth radii in Solar units"""
                self.dynamical_pams['R'][n_plan-1] = 0.001

            if mc.common_models[planet_name].use_scaled_mass:
                """ Converting the mass from Stellar units to Solar units"""
                self.dynamical_pams['M'][n_plan-1] = parameter_values['Me_Ms'] / constants.Msear
            elif mc.common_models[planet_name].use_stellar_scaled_mass:
                """ Converting the mass from Stellar units to Solar units"""
                self.dynamical_pams['M'][n_plan-1] = parameter_values['M_Ms']
            else:
                self.dynamical_pams['M'][n_plan-1] = parameter_values['M_Me'] / constants.Msear / star_parameters['mass']

            self.dynamical_pams['P'][n_plan-1] = parameter_values['P']
            self.dynamical_pams['e'][n_plan-1] = parameter_values['e']
            self.dynamical_pams['i'][n_plan-1] = parameter_values['i']
            self.dynamical_pams['omega'][n_plan-1] = parameter_values['omega']
            self.dynamical_pams['Omega'][n_plan-1] = parameter_values['Omega']
            self.dynamical_pams['mA'][n_plan-1] = (parameter_values['mean_long'] - parameter_values['omega'] - parameter_values['Omega']) % 360.0

            #TODO add the check here and return output['tc_check'] = False if failed


        #time_1 = time.time()
        #print('Dynamical parameters prepared in %.8f seconds' % (time_1 - time_0))
        #print('STARTING Dynamical parameters', self.dynamical_pams)


        if x_input is None:

            time_steps, orbits, stable = pytrades.kelements_to_orbits_full(
                self.ti_ref,
                self.ti_beg,
                self.ti_int,
                self.dynamical_pams['M'],
                self.dynamical_pams['R'],
                self.dynamical_pams['P'],
                self.dynamical_pams['e'],
                self.dynamical_pams['omega'],
                self.dynamical_pams['mA'],
                self.dynamical_pams['i'],
                self.dynamical_pams['Omega'],
                specific_times=self.rv_epochs # add additional times to compute orbits, e.g. time of RV observations
                #step_size=1.0, # define the output stepsize
                #n_steps_smaller_orbits=None # number of output steps of the inner planet
            )

            if stable == 0:
                return {'stable': False, 'pass': False, 'tc_check': False}
            if len(self.rv_epochs) > 0:
                """ The RVs computed by TRADES are ordered according to the input time array, so we need to sort them according to the original order of the RV epochs provided by the user """
                sel_t_rv = np.isin(time_steps, self.rv_epochs)
                rvs = pytrades.orbits_to_rvs(self.dynamical_pams['M'], orbits[sel_t_rv, :])* parameter_values['mass']**(1./3.)

                rv_sorted = np.zeros_like(rvs)
                rv_sorted[self.rv_epochs_argsort] = rvs

        else:

            time_steps, orbits, stable = pytrades.kelements_to_orbits_full(
                self.ti_ref,
                self.ti_beg,
                self.ti_int,
                self.dynamical_pams['M'],
                self.dynamical_pams['R'],
                self.dynamical_pams['P'],
                self.dynamical_pams['e'],
                self.dynamical_pams['omega'],
                self.dynamical_pams['mA'],
                self.dynamical_pams['i'],
                self.dynamical_pams['Omega'],
                specific_times=x_input # add additional times to compute orbits, e.g. time of RV observations
                #step_size=1.0, # define the output stepsize
                #n_steps_smaller_orbits=None # number of output steps of the inner planet
            )

            if stable == 0:
                return {'stable': False, 'pass': False, 'tc_check': False}

            if len(x_input) > 0:
                """ The RVs computed by TRADES are ordered according to the input time array, so we need to sort them according to the original order of the RV epochs provided by the user """
                sel_t_rv = np.isin(time_steps, x_input)
                rv_sorted = pytrades.orbits_to_rvs(self.dynamical_pams['M'], orbits[sel_t_rv, :]) * parameter_values['mass']**(1./3.)
                # apply correction factor to account for the actual stellar mass

        #print('COMPLETED Dynamical parameters', self.dynamical_pams)
        output['stable'] = bool(stable)

        transiting_body = 1
        n_all_transits = len(time_steps)*(self.n_body-1)

        transits, durations, lambda_rm, kep_elem, body_flag = pytrades.orbits_to_transits(
            n_all_transits,
            time_steps, self.dynamical_pams['M'], self.dynamical_pams['R'], orbits,
            transiting_body
        )

        """ Excluded time ranges, same criterion as TRADES (check_if_excluded_timerange in ode_run.f90):
            the solution is rejected if, for any transit of the planet, the mid-transit time T0, the first contact T1
            or the fourth contact T4 falls in [t_min, t_max]  (T0 in [t_min, t_max], T1 in [t_min, t_max), T4 in (t_min, t_max]).
            TRADES then sets Hc = .false. -> solution treated as unstable -> lnprob = -inf """
        if x_input is None:
            for planet_name, windows in getattr(self, 'excluded_windows', {}).items():
                sel = (body_flag == self.planet_idflag[planet_name])
                t_mid = transits[sel]
                half_dur = durations[sel] / 1440. / 2.     # TRADES durations are in minutes
                t_1 = t_mid - half_dur
                t_4 = t_mid + half_dur
                for t_min, t_max in windows:
                    check_t0 = (t_mid >= t_min) & (t_mid <= t_max)
                    check_t1 = (t_1 >= t_min) & (t_1 < t_max)
                    check_t4 = (t_4 > t_min) & (t_4 <= t_max)
                    if np.any(check_t0 | check_t1 | check_t4):
                        return {'stable': False, 'pass': False, 'tc_check': False}

        for dataset_name, dataset in mc.dataset_dict.items():

            if dataset.dynamical is False: continue

            if dataset.kind == 'radial_velocity':
                if x_input is None:

                    sel = (self.rv_epochs_reference == self.dataset_key_ref[dataset_name])

                    output[dataset_name] = rv_sorted[sel]
                else:
                    output[dataset_name] = rv_sorted

            elif dataset.kind == 'photometry':

                rp_rs, per, aRs, inc, ecc, w = pytrades.set_transit_parameters(
                    self.dynamical_pams['R'], transits, body_flag, kep_elem)

                output[dataset_name]  = {}

                for planet_name in mc.dynamical_dict:
                    n_plan = self.planet_idflag[planet_name]

                    planet_selection = (body_flag==n_plan)
                    output[dataset_name][planet_name] = {
                        'Rp_Rs': rp_rs[planet_selection],
                        'P': per[planet_selection],
                        'a_Rs': aRs[planet_selection],
                        'i': inc[planet_selection],
                        'e': ecc[planet_selection],
                        'omega': w[planet_selection],
                        'transits': transits[planet_selection],
                        'durations': durations[planet_selection],
                    }


            elif dataset.kind == 'transit_time' and dataset.planet_name in mc.dynamical_dict:

                n_plan = self.planet_idflag[dataset.planet_name]

                transits_planets = np.sort(transits[body_flag==n_plan])
                epoch_synthetic =  np.rint( ( transits_planets - dataset.x[0] ) / self.dynamical_pams['P'][n_plan-1] ) + dataset.n_transit[0]

                find_epoch = np.isin(epoch_synthetic, dataset.n_transit)
                output[dataset_name] = transits_planets[find_epoch]

                if np.sum(find_epoch) != dataset.n:
                    output[dataset_name] = np.zeros(dataset.n)
                    output['pass'] = False

            elif dataset.kind == 'transit_duration' and dataset.planet_name in mc.dynamical_dict:
                n_plan = self.planet_idflag[dataset.planet_name]

                sorting_index = np.argsort(transits[body_flag==n_plan])
                transits_planets = transits[body_flag==n_plan][sorting_index]
                durations_planets = durations[body_flag==n_plan][sorting_index]
                epoch_synthetic =  np.rint( ( transits_planets - dataset.x[0] ) / self.dynamical_pams['P'][n_plan-1] ) + dataset.n_transit[0]

                find_epoch = np.isin(epoch_synthetic, dataset.n_transit)
                output[dataset_name] = durations_planets[find_epoch]

                if np.sum(find_epoch) != dataset.n:
                    output[dataset_name] = np.zeros(dataset.n)
                    output['pass'] = False

        return output
