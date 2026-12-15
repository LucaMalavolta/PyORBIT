
# Shapely is only needed in one rare situation: the moon overlaps the planet
# AND touches the stellar limb at the same time (three circles together).
from pyorbit.models.rossitermclaughlin_bodycentricgrids_abstract import RossiterMcLaughlin_BodyCentricGrids_Abstract

from pyorbit.subroutines.common import np, OrderedSet
import pyorbit.subroutines.constants as constants
import pyorbit.subroutines.kepler_exo as kepler_exo

class RossiterMcLaughlin_Classic(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = True
        self.rml_revolutions = False
        self.rml_fullmodel = False
        self.only_lightcurve = False

        """ Three possible options for the model:
            a) one single planet with RM signal
            b) a planet with an exomoon 
            c) two transiting planets - but no exomoons
        """
        self.has_exomoon = False
        self.accepts_multiple_planets = False

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = False

        """ The following two keywords are used only whem modelling the full intransit CCF,
            i.e., if  `rml_fullmodel` is True OR when using `compute_fastccf_lc`
            `use_model_ccf`, `return_improved_model`
        """

        """ when rml_fullmodel = True or  when using `compute_fastccf_lc`:
        a) return_improved_model = False
            This is the CCF originally modelled by RM Revolutions
            that one would observe if they new the exact amopunt of flux subtracted by planet and exomoon
            Not actually used as it is impossible to know the flux of moon & planet in real observations
            unless simultanous observationas are happening

        b) return_improved_model = True
            The model returns the CCF that one obtains after normalizing each observed CCF by the local continuum
            This is an obligatory step as the absolute flux of the CCF cannot be retrieved, and normalization
            is the only way to take out variations due to the transparency of the sky
            """
        self.return_improved_model = True

        """ In addition to the previous conditions, when return_improved_model = True:
            a) use_model_ccf = True: the model returns the CCF that one would observe if they new the exact amopunt of flux subtracted by planet and exomoon
            b) use_model_ccf = False: the model returns the CCF that one obtains after normalizing each observed CCF by the local continuum
        """
        self.use_model_ccf = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = False
        self.initialize_rv_axes = True

        self.model_class = 'rossiter_mclaughlin'
        
    def precompute(self, parameter_values, dataset):
        self._precompute(parameter_values, dataset)

    def compute(self, parameter_values, dataset, x0_input=None):
        return self.compute_rml_exomoon(parameter_values, dataset, x0_input)


class RossiterMcLaughlin_Classic_MultiPlanets(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = True
        self.rml_revolutions = False
        self.rml_fullmodel = False
        self.only_lightcurve = False

        self.has_exomoon = False
        self.accepts_multiple_planets = True

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = False

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = True
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = False
        self.initialize_rv_axes = True

        self.model_class = 'rossiter_mclaughlin'

        
    def precompute(self, planet_list, dataset):
        self._precompute(self.parameter_values, dataset)

    def compute(self, planet_list, dataset, x0_input=None):
        return self.compute_rml_exomoon(self.parameter_values, dataset, x0_input, multiple_planets=planet_list)


class Lightcurve_MultiPlanets(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = False
        self.rml_revolutions = False
        self.rml_fullmodel = False
        self.only_lightcurve = True

        self.has_exomoon = False
        self.accepts_multiple_planets = True

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = True

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = False
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = False
        self.initialize_rv_axes = True

        self.model_class = 'transit'

        
    def precompute(self, parameter_values, dataset):
        self._precompute(parameter_values, dataset)

    def compute(self, parameter_values, dataset, x0_input=None):
        return self.compute_rml_exomoon(parameter_values, dataset, x0_input)


class Lightcurve_Exomoon(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in degrees)
            'Omega',  # longitude of the ascending node (in degrees)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'M_Me',  # moon mass (in units of Earth masses)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
            'em_P',  # moon period (in days)
            'em_Tc',  # time of inferior conjunction of the moon (in days)
            'em_M_Me',  # moon mass (in units of Earth masses)
            'em_R_Rs',  # moon radius (in units of planetary radii)
            'em_omega',  # moon argument of pericenter (in degrees)
            'em_i',  # moon inclination (in degrees)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = False
        self.rml_revolutions = False
        self.rml_fullmodel = False
        self.only_lightcurve = True

        self.has_exomoon = True
        self.accepts_multiple_planets = False

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = True

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = False
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = False
        self.initialize_rv_axes = True

        self.model_class = 'transit_exomoon'

        
    def precompute(self, parameter_values, dataset):
        self._precompute(parameter_values, dataset)

    def compute(self, parameter_values, dataset, x0_input=None):
        return self.compute_fastccf_lc(parameter_values, dataset, x0_input)


class RossiterMcLaughlin_Classic_Exomoon(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in degrees)
            'Omega',  # longitude of the ascending node (in degrees)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'M_Me',  # moon mass (in units of Earth masses)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
            'em_P',  # moon period (in days)
            'em_Tc',  # time of inferior conjunction of the moon (in days)
            'em_M_Me',  # moon mass (in units of Earth masses)
            'em_R_Rs',  # moon radius (in units of planetary radii)
            'em_omega',  # moon argument of pericenter (in degrees)
            'em_i',  # moon inclination (in degrees)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = True
        self.rml_revolutions = False
        self.rml_fullmodel = False
        self.only_lightcurve = False

        self.has_exomoon = True
        self.accepts_multiple_planets = False

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = False

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = True
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = False
        self.initialize_rv_axes = True

        self.model_class = 'rossiter_mclaughlin_exomoon'

        
    def precompute(self, parameter_values, dataset):
        self._precompute(parameter_values, dataset)

    def compute(self, parameter_values, dataset, x0_input=None):
        return self.compute_rml_exomoon(parameter_values, dataset, x0_input)


class RossiterMcLaughlin_Revolutions_Exomoon(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
            'em_P',  # moon period (in days)
            'em_Tc',  # time of inferior conjunction of the moon (in days)
            'em_M_Me',  # moon mass (in units of Earth masses)
            'em_R_Rs',  # moon radius (in units of planetary radii)
            'em_omega',  # moon argument of pericenter (in degrees)
            'em_i',  # moon inclination (in degrees)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = False
        self.rml_revolutions = True
        self.rml_fullmodel = False
        self.only_lightcurve = False

        self.has_exomoon = True
        self.accepts_multiple_planets = False

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = False

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = True
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = True
        self.initialize_rv_axes = True

        self.model_class = 'rossiter_mclaughlin_exomoon'

        
    def precompute(self, planet_list, dataset):
        self._precompute(self.parameter_values, dataset)

    def compute(self, parameter_values, dataset, x0_input=None):
        return self.compute_fastccf_lc(self.parameter_values, dataset, x0_input, multiple_planets=planet_list)




class RossiterMcLaughlin_Revolutions_MultiPlanets(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = False
        self.rml_revolutions = True
        self.rml_fullmodel = False
        self.only_lightcurve = False

        self.has_exomoon = False
        self.accepts_multiple_planets = True

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = False

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = True
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = True
        self.initialize_rv_axes = True

        self.model_class = 'rossiter_mclaughlin'

        
    def precompute(self, planet_list, dataset):
        self._precompute(self.parameter_values, dataset)

    def compute(self, planet_list, dataset, x0_input=None):
        return self.compute_fastccf_lc(self.parameter_values, dataset, x0_input, multiple_planets=planet_list)



class RossiterMcLaughlin_FullModel_Exomoon(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = False
        self.rml_revolutions = False
        self.rml_fullmodel = True
        self.only_lightcurve = False

        self.has_exomoon = True
        self.accepts_multiple_planets = False

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = False

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = True
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = True
        self.initialize_rv_axes = True

        self.model_class = 'rossiter_mclaughlin_exomoon'

        
    def precompute(self, planet_list, dataset):
        self._precompute(self.parameter_values, dataset)

    def compute(self, parameter_values, dataset, x0_input=None):
        return self.compute_rml_exomoon(self.parameter_values, dataset, x0_input)



class RossiterMcLaughlin_FullModel_MultiPlanets(RossiterMcLaughlin_BodyCentricGrids_Abstract):

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # Must be moved here because it will updated depending on the selected limb darkening
        self.list_pams_common = OrderedSet([
            'P',  # Period, log-uniform prior
            'e',  # eccentricity, uniform prior
            'omega',  # argument of pericenter (in radians)
            'lambda', # Sky-projected angle between stellar rotation axis and normal of orbit plane [deg]
            'R_Rs',  # planet radius (in units of stellar radii)
            'natural_contrast',  # relative depth of the CCF
            'natural_broadening',  # natural broadening of the CCF (in km/s)
            'instrumental_broadening',  # instrumental broadening of the CCF (in km/s)
            'macroturbulence',  # macroturbulence of the star (in km/s)
        ])

        """Decide what to computed depending on the model_out selected"""
        self.rml_classic = False
        self.rml_revolutions = False
        self.rml_fullmodel = True
        self.only_lightcurve = False

        self.has_exomoon = False
        self.accepts_multiple_planets = True

        """ unitary model for CCF and lightcurve modelling """
        self.unitary_model = False

        """ This one could be changed, default return the best modelling """
        self.use_model_ccf = True
        self.return_improved_model = True

        """ self.use_dataset_rv_axes = True when the model produces a CCF map """
        self.use_dataset_rv_axes = True
        self.initialize_rv_axes = True

        self.model_class = 'rossiter_mclaughlin_exomoon'

        
    def precompute(self, planet_list, dataset):
        self._precompute(self.parameter_values, dataset)

    def compute(self, planet_list, dataset, x0_input=None):
        return self.compute_rml_exomoon(self.parameter_values, dataset, x0_input, multiple_planets=planet_list)

