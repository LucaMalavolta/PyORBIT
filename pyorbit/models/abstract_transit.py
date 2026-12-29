from pyorbit.subroutines.common import np, convert_rho_to_ars, convert_t41_to_ars, convert_b_to_i
import pyorbit.subroutines.constants as constants
import pyorbit.subroutines.kepler_exo as kepler_exo
from pyorbit.keywords_definitions import *
from pyorbit.subroutines.transformations import *

class AbstractTransit(object):

    """ Class attributes, so that they are defined for models saved by previous versions as well """
    accepts_transit_duration = True
    compute_scaled_semimajor_axis_from_duration = False

    def __init__(self, *args, **kwargs):

        self.model_class = 'transit'
        self.unitary_model = True

        self.ldvars = {}
        self.ld_ncoeff = 2
        self.parametrization = 'Standard'

        """ Keywords inherited from Planet common model (with switched logical sign)"""
        self.compute_scaled_semimajor_axis = True
        self.compute_inclination = True
        self.compute_time_inferior_conjunction = False

        """ These keywords are specific to Rossiter-McLaughlin analysis"""
        self.compute_Omega_rotation = False
        self.compute_Omega_rotation_model = -1

        """ This keywords is specific to TTV analysis analysis
        Right now implemented only in pytransit_ttv_ancillary
        """
        self.use_shared_ttvs = False

        self.limb_darkening_model = None

        self.multivariate_mass_radius = False
        self.code_options = {}



    def _prepare_planet_parameters(self, mc, **kwargs):

        """ Inherit planet properties to check which parameters 
        are needed for the transit fit """
        self.reference_time = mc.reference_time
        if self.planet_ref is None:
            return

        _prepare_planet_parametrization(self, mc, **kwargs)
        _prepare_planet_scaled_semimajor_axis(self, mc, **kwargs)
        _prepare_planet_inclination(self, mc, **kwargs)
        _prepare_planet_time_inferior_conjunction(self, mc, **kwargs)


        self.use_shared_ttvs =  mc.common_models[self.planet_ref].use_shared_ttvs
        for use_shared_ttvs in keywords_shared_ttv:
            self.use_shared_ttvs = kwargs.get(use_shared_ttvs, self.use_shared_ttvs)
            if self.use_shared_ttvs:
                print('Shared transit-specific time of transits (i.e., TTVs): ', True)
                break

        try:
            self.default_Omega = mc.common_models[self.planet_ref].default_Omega
        except AttributeError:
            self.default_Omega = 0.00



    def _prepare_star_parameters(self, mc, **kwargs):
        """ Additional stellar parameters
        """

        self.use_differential_rotation = kwargs.get(mc.common_models[self.stellar_ref].use_differential_rotation, False)
        for keyword in keywords_differential_rotation:
            self.use_differential_rotation = kwargs.get(keyword, self.use_differential_rotation)

        self.use_stellar_rotation_period = kwargs.get(mc.common_models[self.stellar_ref].use_stellar_rotation_period, False)
        for keyword in keywords_stellar_rotation:
            self.use_stellar_rotation_period = kwargs.get(keyword, self.use_stellar_rotation_period)

        """ check if the differential rotation should be included in the model"""
        if self.use_differential_rotation:
            #self.list_pams_common.discard('v_sini')
            self.list_pams_common.update(['alpha_rotation'])

            mc.common_models[self.stellar_ref].use_differential_rotation = True

            if self.use_stellar_rotation_period:
                mc.common_models[self.stellar_ref].use_differential_rotation = True
                mc.common_models[self.stellar_ref].use_stellar_inclination = True
                mc.common_models[self.stellar_ref].use_stellar_rotation_period = True
                mc.common_models[self.stellar_ref].use_stellar_radius = True
                mc.common_models[self.stellar_ref].use_projected_velocity = False
            else:
                mc.common_models[self.stellar_ref].use_equatorial_velocity =  True
                mc.common_models[self.stellar_ref].use_stellar_inclination =  True
                mc.common_models[self.stellar_ref].use_projected_velocity = False

            """ If stellar rotation is provided as a prior or as the outcome of the fit,
                the code will check if the derived stellar radius is consistent with the prior
            """

        if mc.common_models[self.stellar_ref].use_projected_velocity:
            self.list_pams_common.update(['v_sini'])
        else:
            self.list_pams_common.discard('v_sini')

        if mc.common_models[self.stellar_ref].use_stellar_inclination:
            self.list_pams_common.update(['i_star'])

        if mc.common_models[self.stellar_ref].use_cosine_stellar_inclination:
            self.list_pams_common.update(['cosi_star'])
            try:
                self.list_pams_common.discard('i_star')
            except:
                pass

        if mc.common_models[self.stellar_ref].use_equatorial_velocity:
            self.list_pams_common.update(['veq_star'])

        if mc.common_models[self.stellar_ref].use_stellar_rotation_period:
            self.list_pams_common.update(['rotation_period'])

        if mc.common_models[self.stellar_ref].use_stellar_radius:
            self.list_pams_common.update(['radius'])

        if mc.common_models[self.stellar_ref].use_stellar_rotation_period and mc.common_models[self.stellar_ref].use_equatorial_velocity:
            print('   ***  WARNING *** stellar rotation period and equatorial velocity  ')
            print('                    included as independent parameters ')

        self.convective_order = kwargs.get('convective_order', mc.common_models[self.stellar_ref].convective_order)
        self.mu_step = 0.00001
        self.mu_integral = np.arange(0.,1.+self.mu_step, self.mu_step)
        if self.convective_order == 0:
            self.retrieve_convective_c0 = self._convective_c0_order0
            self.retrieve_convective_rv = self._convective_rv_order0
        elif self.convective_order == 1:
            self.retrieve_convective_c0 = self._convective_c0_order1
            self.retrieve_convective_rv = self._convective_rv_order1
            self.list_pams_common.update(['convective_c1'])
        elif self.convective_order == 2:
            self.retrieve_convective_c0 = self._convective_c0_order2
            self.retrieve_convective_rv = self._convective_rv_order2
            self.list_pams_common.update(['convective_c1'])
            self.list_pams_common.update(['convective_c2'])
        elif self.convective_order == 3:
            self.retrieve_convective_c0 = self._convective_c0_order3
            self.retrieve_convective_rv = self._convective_rv_order3
            self.list_pams_common.update(['convective_c1'])
            self.list_pams_common.update(['convective_c2'])
            self.list_pams_common.update(['convective_c3'])
        else:
            print(' Maximum order for polynomial model for convective RV shift is 3')
            quit()


    def _prepare_limb_darkening_coefficients(self, mc, **kwargs):
        """ Setting up the limb darkening calculation"""

        self.limb_darkening_model = kwargs['limb_darkening_model']
        self.ld_vars = [0.00] * kwargs['limb_darkening_ncoeff']

        for common_model in self.common_ref:
            if mc.common_models[common_model].model_class == 'limb_darkening':
                ld_parametrization = getattr(mc.common_models[common_model], 'parametrization', 'Standard')

        if ld_parametrization=='Kipping':
            self.ldvars['ld_c1'] = 0
            self.ldvars['ld_c2'] = 1
            self.list_pams_common.update(['ld_q1'])
            self.list_pams_common.update(['ld_q2'])
        else:
            for i_coeff in range(1, kwargs['limb_darkening_ncoeff'] + 1):
                par = 'ld_c' + repr(i_coeff)
                self.ldvars[par] = i_coeff - 1
                self.list_pams_common.update([par])

        if self.limb_darkening_model == 'uniform':
            self.compute_limb_darkening = self._limb_darkening_uniform
        elif self.limb_darkening_model == 'linear':
            self.compute_limb_darkening = self._limb_darkening_linear
        elif self.limb_darkening_model == 'quadratic':
            self.compute_limb_darkening = self._limb_darkening_quadratic
        elif self.limb_darkening_model == 'square-root':
            self.compute_limb_darkening = self._limb_darkening_squareroot
        elif self.limb_darkening_model == 'logarithmic':
            self.compute_limb_darkening = self._limb_darkening_logarithmic
        elif self.limb_darkening_model == 'exponential':
            self.compute_limb_darkening = self._limb_darkening_exponential
        elif self.limb_darkening_model == 'power2':
            self.compute_limb_darkening = self._limb_darkening_power2
        elif self.limb_darkening_model == 'nonlinear':
            self.compute_limb_darkening = self._limb_darkening_nonlinear
        else:
            print('ERROR: Selected limb darkening law not implemented')
            quit()

    def _limb_darkening_name(self, backend):
        """ Name of the limb darkening law in the external transit packages """
        names = {'batman': {'square-root': 'squareroot'},
                 'pytransit': {'square-root': 'square_root', 'power2': 'power-2'}}
        return names[backend].get(self.limb_darkening_model, self.limb_darkening_model)

    def _prepare_dataset_options(self, mc, dataset, **kwargs):

        sample_factor = 1
        exposure_time = 0.01

        """ Check if supersampling options is provided in the configuration file"""
        for dict_name in keywords_supersample:
            if kwargs[dataset.name_ref].get(dict_name, False):
                sample_factor = kwargs[dataset.name_ref][dict_name]
            elif kwargs.get(dict_name, False):
                sample_factor = kwargs[dict_name]

        """ Check if lightcurve exposure time is provided in the configuration file"""
        for dict_name in keywords_exptime:
            if kwargs[dataset.name_ref].get(dict_name, False):
                exposure_time = kwargs[dataset.name_ref][dict_name]
            elif kwargs.get(dict_name, False):
                exposure_time = kwargs[dict_name]

        self.code_options[dataset.name_ref] = {
            'sample_factor': sample_factor,
            'exp_time': exposure_time / constants.d2s,
        }

        """ Lower and upper wavelength boundaries for the filter, in (nm), used by SPIDERMAN """
        for dict_name in kwywords_wavebounds:
            if kwargs[dataset.name_ref].get(dict_name, False):
                self.code_options[dataset.name_ref]['l1'] = kwargs[dataset.name_ref][dict_name][0] / 10**9
                self.code_options[dataset.name_ref]['l2'] = kwargs[dataset.name_ref][dict_name][1] / 10**9
            elif kwargs.get(dict_name, False):
                self.code_options[dataset.name_ref]['l1'] = kwargs[dict_name][0] / 10**9
                self.code_options[dataset.name_ref]['l2'] = kwargs[dict_name][1] / 10**9

        """ TTV MODULE
            Keep track of the boundaries of each dataset, so that the user do
            not have to write down the boundaries of each transit in case of TTV fit
            We also read the priors on Tc, if specified
        """

        tc_boundaries = [np.amin(dataset.x), np.amax(dataset.x)]
        if kwargs[dataset.name_ref].get('boundaries', False):
            tc_boundaries = kwargs[dataset.name_ref]['boundaries']['Tc']
        else:
            for dict_name in keywords_tc_boundaries:
                if kwargs[dataset.name_ref].get(dict_name, False):
                    tc_boundaries = kwargs[dataset.name_ref][dict_name]
                if kwargs.get(dict_name, False):
                    if kwargs[dict_name].get(dataset.name_ref, False):
                        tc_boundaries = kwargs[dict_name][dataset.name_ref]



        tc_priors = ['Uniform', 0.00, 0.00]
        if kwargs[dataset.name_ref].get('priors', False):
            tc_priors = np.atleast_1d(kwargs[dataset.name_ref]['priors']['Tc'])
        else:
            for dict_name in keywords_tc_priors:
                if kwargs[dataset.name_ref].get(dict_name, False):
                    tc_priors = kwargs[dataset.name_ref][dict_name]
                if kwargs.get(dict_name, False):
                    if kwargs[dict_name].get(dataset.name_ref, False):
                        tc_priors = kwargs[dict_name][dataset.name_ref]

        if 'Tc' in self.list_pams_dataset:
            self.bounds[dataset.name_ref]['Tc'] = tc_boundaries
            self.prior_kind[dataset.name_ref]['Tc'] = tc_priors[0]
            try:
                self.prior_pams[dataset.name_ref]['Tc'] = np.asarray(tc_priors[1:], dtype=np.double)
            except:
                self.prior_pams[dataset.name_ref]['Tc'] = np.asarray([0.00], dtype=np.double)


    """ function for internal transformation of parameters """

    def update_parameter_values(self, parameter_values, input_prepend=''):

        if input_prepend == '':
            prepend = ''
        else:
            prepend = input_prepend + '__'
        
        parameter_values[prepend+'Omega'] = parameter_values.get(prepend+'Omega', self.default_Omega)

        #t1_start = process_time()
        if self.multivariate_mass_radius:
            parameter_values['density'] = parameter_values['mass']/parameter_values['radius']**3

        if self.compute_scaled_semimajor_axis:
            parameter_values[prepend+'a_Rs'] = convert_rho_to_ars(parameter_values[prepend+'P'], parameter_values['density'])

        if self.compute_scaled_semimajor_axis_from_duration:
            parameter_values[prepend+'a_Rs'] = convert_t41_to_ars(
                parameter_values[prepend+'T_41'], parameter_values[prepend+'b'],
                parameter_values[prepend+'R_Rs'], parameter_values[prepend+'P'])

        if self.compute_inclination:
            parameter_values[prepend+'i'] = convert_b_to_i(
            parameter_values[prepend+'b'], parameter_values[prepend+'e'], parameter_values[prepend+'omega'], parameter_values[prepend+'a_Rs'])

        if self.compute_time_inferior_conjunction:
            parameter_values[prepend+'Tc']= kepler_exo.kepler_compute_deltaTc_from_meanlong(parameter_values[prepend+'P'],
                                               parameter_values[prepend+'mean_long'],
                                               parameter_values[prepend+'e'],
                                               parameter_values[prepend+'omega'],
                                               parameter_values[prepend+'Omega']) + self.reference_time


    @staticmethod
    def _observing_epochs(dataset, x0_input):
        """Return relative times and whether they match the original observations."""
        if x0_input is None:
            return dataset.x0, True
        bjd = np.asarray(x0_input, dtype=np.double)
        return bjd, np.array_equal(bjd, dataset.x0)

    @staticmethod
    def _exposure_samples(bjd, exptime, time_step, *, observed_times=True):
        """Return the sampled times and the boundaries of each exposure in that array."""
        if not observed_times:
            exptime = np.mean(exptime)
        exptime = np.broadcast_to(exptime, bjd.shape)
        counts = np.maximum(1, (exptime / time_step).astype(np.intp))
        counts += 1 - counts % 2
        half_duration = exptime / (2. * constants.d2s)
        times = np.concatenate([
            np.linspace(center - half, center + half, count) if count > 1 else np.array([center])
            for center, half, count in zip(bjd, half_duration, counts)
        ])
        return times, np.r_[0, np.cumsum(counts)]

    @staticmethod
    def _projected_positions(parameter_values, reference_time, times):
        true_anomaly, distance = kepler_exo.kepler_compute_trueanomaly_orbitaldistance(
            times,
            parameter_values['a_Rs'],
            parameter_values['Tc'] - reference_time,
            parameter_values['P'],
            parameter_values['e'],
            parameter_values['omega'],
            parameter_values['Omega'],
        )
        inclination = parameter_values['i'] * constants.deg2rad

        # Sky-plane convention of Cegla et al. (2016), in units of stellar radius.
        phase = parameter_values['omega'] * constants.deg2rad + true_anomaly
        sin_phase = np.sin(phase)
        x = -distance * np.cos(phase)
        y = -distance * (sin_phase * np.cos(inclination))
        z = distance * (sin_phase * np.sin(inclination))
        return x, y, z

    @staticmethod
    def _occulting_positions(positions, sample_edges, radius):
        """Yield projected foreground positions that can occult the star in each exposure."""
        x, y, z = positions
        eclipsing = (z > 0.) & (x ** 2 + y ** 2 < (1. + radius) ** 2)
        for start, end in zip(sample_edges[:-1], sample_edges[1:]):
            in_transit = eclipsing[start:end]
            yield x[start:end][in_transit], y[start:end][in_transit]

    def _limb_darkening_coefficients(self, parameter_values):
        ld_par = np.zeros(max(2, len(self.ldvars)))
        for par, i_par in self.ldvars.items():
            ld_par[i_par] = parameter_values[par]
        return ld_par

    def _limb_darkening_uniform(self, ld_par, mu):
        return  1

    def _limb_darkening_linear(self, ld_par, mu):
        return  1 - ld_par[0]*(1. - mu)

    def _limb_darkening_quadratic(self, ld_par, mu):
        return  1 - ld_par[0]*(1. - mu) - ld_par[1]*(1. - mu)**2

    def _limb_darkening_squareroot(self, ld_par, mu):
        return  1 - ld_par[0]*(1. - mu) - ld_par[1]*(1. - np.sqrt(mu))

    def _limb_darkening_logarithmic(self, ld_par, mu):
        return  1 - ld_par[0]*(1. - mu) - ld_par[1]*mu*np.log(mu)

    def _limb_darkening_exponential(self, ld_par, mu):
        return  1 - ld_par[0]*(1. - mu) - ld_par[1]/(1. - np.exp(mu))

    def _limb_darkening_power2(self, ld_par, mu):
        return  1 - ld_par[0]*(1. - mu**ld_par[1])

    def _limb_darkening_nonlinear(self, ld_par, mu):
        return  1 - ld_par[0]*(1. - mu**0.5) - ld_par[1]*(1. - mu) \
            - ld_par[2]*(1. - mu**1.5) - ld_par[3]*(1. - mu**2)




    def _convective_c0_order0(self, ld_par, parameter_values):
        return 0

    def _convective_rv_order0(self, mean_mu, parameter_values):
        return 0

    def _convective_integration_nodes(self):
        mu = self.mu_integral
        if self.limb_darkening_model in ('logarithmic', 'exponential') and mu[0] == 0.0:
            # Use midpoints when the intensity formula is undefined at the limb.
            return mu[1:] - self.mu_step / 2.0
        return mu

    def _convective_c0_order1(self, ld_par, parameter_values):

        mu = self._convective_integration_nodes()
        I_integral = self.compute_limb_darkening(ld_par, mu)

        int_1=parameter_values['convective_c1']*np.sum(I_integral*(mu**2.)*self.mu_step)
        dnm=np.sum(I_integral*mu*self.mu_step)
        return -(int_1)/dnm

    def _convective_rv_order1(self, mean_mu, parameter_values):

        return parameter_values['convective_c1']*mean_mu

    def _convective_c0_order2(self, ld_par, parameter_values):

        mu = self._convective_integration_nodes()
        I_integral = self.compute_limb_darkening(ld_par, mu)

        int_1=parameter_values['convective_c1']*np.sum(I_integral*(mu**2.)*self.mu_step)
        int_2=parameter_values['convective_c2']*np.sum(I_integral*(mu**3.)*self.mu_step)
        dnm=np.sum(I_integral*mu*self.mu_step)
        return -(int_1+int_2)/dnm

    def _convective_rv_order2(self, mean_mu, parameter_values):
        return parameter_values['convective_c1']*mean_mu+(parameter_values['convective_c2']*mean_mu**2)

    def _convective_c0_order3(self, ld_par, parameter_values):

        mu = self._convective_integration_nodes()
        I_integral = self.compute_limb_darkening(ld_par, mu)

        int_1=parameter_values['convective_c1']*np.sum(I_integral*(mu**2.)*self.mu_step)
        int_2=parameter_values['convective_c2']*np.sum(I_integral*(mu**3.)*self.mu_step)
        int_3=parameter_values['convective_c3']*np.sum(I_integral*(mu**4.)*self.mu_step)
        dnm=np.sum(I_integral*mu*self.mu_step)
        return -(int_1+int_2+int_3)/dnm

    def _convective_rv_order3(self, mean_mu, parameter_values):
        return ((parameter_values['convective_c1']*mean_mu)
            + (parameter_values['convective_c2']*mean_mu**2)
            + (parameter_values['convective_c3']*mean_mu**3))

