from pyorbit.subroutines.common import np, OrderedSet, sys, os
import pyorbit.subroutines.constants as constants
import pyorbit.subroutines.kepler_exo as kepler_exo
from pyorbit.models.abstract_model import AbstractModel
from pyorbit.models.abstract_transit import AbstractTransit

try:
    import pyarome
except (ModuleNotFoundError,ImportError):
    pass

class RossiterMcLaughlin_Pyarome(AbstractModel, AbstractTransit):
    model_class = 'rossiter_mclaughlin_test'

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)  # this calls all constructors up to AbstractModel
        super(AbstractModel, self).__init__(*args, **kwargs)

        try:
            import pyarome
            #https://github.com/andres-jordan/PyARoME
        except (ModuleNotFoundError,ImportError):
            print("ERROR: arome/pyarome not installed, this will not work")
            quit()

        self.unitary_model = False

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            #NEW Added in PyORBIT version 12
            'macroturbulence',  # macroturbulence velocity (in km/s)
            'instrumental_broadening',  # instrumental broadening (in km/s)
            'measured_ccf_width',  # FWHM of the CCF (in km/s)
            'quadratic_ld_c1',  # quadratic limb darkening coefficient c1
            'quadratic_ld_c2',  # quadratic limb darkening coefficient c2
        ])

        self.arome_parameters = {}
        self.model_class = 'rossiter_mclaughlin_nold'

    def initialize_model(self, mc, **kwargs):

        self._prepare_planet_parameters(mc, **kwargs)
        self._prepare_star_parameters(mc, **kwargs)
        #self._prepare_limb_darkening_coefficients(mc, **kwargs)

        self.arome_parameters['measurement_technique'] =  kwargs.get('measurement_technique', 'ccf')
        if self.arome_parameters['measurement_technique'] not in ['ccf', 'iodine']:
            raise ValueError('{0:s} error: measurement_technique must be either "ccf" or "iodine"'.format(self.model_name))


    def print_info(self):
        print("*** model {0:s} parameters:".format(self.model_name))
        print('    Note: assumption of quadratic limb darkening for RML computation')
        for key, value in self.arome_parameters.items():
            print(f"        {key}: {value}")
        print()

    def compute(self, parameter_values, dataset, x0_input=None):
        """
        :param parameter_values:
        :param dataset:
        :param x0_input:
        :return:
        """
        #t1_start = process_time()

        self.update_parameter_values(parameter_values)

        for key, key_val in parameter_values.items():
            if np.isnan(key_val):
                return 0.

        if x0_input is not None:
            x0 = x0_input
        else:
            x0 = dataset.x0

        rm_args = (
            float(parameter_values['lambda']),
            1. * x0,  # Older versions of pyarome.RM modify the input times.
            float(parameter_values['P']),
            float(parameter_values['i']),
            float(parameter_values['e']),
            float(parameter_values['omega']),
            float(parameter_values['Tc'] - dataset.reference_time),
            float(parameter_values['a_Rs']),
            float(parameter_values['quadratic_ld_c1']),
            float(parameter_values['quadratic_ld_c2']),
            float(parameter_values['instrumental_broadening']),
            float(parameter_values['v_sini']),
            float(parameter_values['measured_ccf_width'] / constants.sigma2FWHM),
            float(parameter_values['macroturbulence']),
            2,
            float(parameter_values['R_Rs']),
        )
        use_ccf = self.arome_parameters['measurement_technique'] == 'ccf'
        method = 'RM_CCF' if use_ccf else 'RM_iodine'
        compute_rm = getattr(pyarome, method, None)

        try:
            if compute_rm is None:
                ccf, iodine, offset = pyarome.RM(*rm_args)
                signal = ccf if use_ccf else iodine
            else:
                signal, offset = compute_rm(*rm_args)
        except RuntimeError:
            return -np.inf

        if offset != 0:
            return -np.inf

        return signal * 1000.
