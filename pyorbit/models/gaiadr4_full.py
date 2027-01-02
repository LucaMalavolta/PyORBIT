from pyorbit.subroutines.common import np, OrderedSet
from pyorbit.models.abstract_astrometry import AbstractAstrometry
from pyorbit.models.gaiadr4_baseline import GaiaDR4AstrometricBaseline
from pyorbit.subroutines.kepler_exo import kepler_E
import pyorbit.subroutines.constants as constants


class GaiaDR4AstrometricFull(GaiaDR4AstrometricBaseline, AbstractAstrometry):
    model_class = 'gaia_astrometry_orbit'
    time_independent_model = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        AbstractAstrometry.__init__(self, *args, **kwargs)

        ''' Orbital parameters to be used in the astrometric fit '''
        self.list_pams_common = OrderedSet([
            'P',     # Period in days
            #'M_Me', # planet mass in Earth masses
            'Omega', # longitude of ascending node
            'e',     # eccentricity, uniform prior - to be fixed
            'i',
            'omega', # argument of pericenter
            #'i',     # inclination in degrees
            'mass', #stellar mass
        ]) | self.list_pams_common

        self.accepts_multiple_planets = True
        self.force_model_dataset_initialization = True

    def initialize_model_parameters(self, mc, **kwargs):

        self._prepare_astrometry_parameters(mc, **kwargs)

    def print_info(self):
        print("*** model {0:s} parameters:".format(self.model_name))
        self._abstract_print_info()
        self._print_gaia_geometry()
        print()

    @staticmethod
    def _orbit_offsets(x0, period, eccentricity, omega_deg, mean_long_deg,
                       i_deg, Omega_deg, a_star_mas):
        """Return east (dalpha*) and north (ddelta) photocentre offsets."""
        omega = omega_deg * constants.deg2rad
        Omega = Omega_deg * constants.deg2rad
        inc = i_deg * constants.deg2rad

        mean_anomaly = (
            2.0 * np.pi * x0 / period
            + np.deg2rad(
                mean_long_deg - omega_deg - Omega_deg
            )
        ) % (2.0 * np.pi)

        eccentricity = float(eccentricity)
        eccentric_anomaly = kepler_E(mean_anomaly, eccentricity)

        X = np.cos(eccentric_anomaly) - eccentricity
        Y = np.sqrt(max(0.0, 1.0 - eccentricity * eccentricity)) * np.sin(
            eccentric_anomaly
        )

        sin_Omega = np.sin(Omega)
        cos_Omega = np.cos(Omega)
        sin_omega = np.sin(omega)
        cos_omega = np.cos(omega)
        cos_i = np.cos(inc)

        # Omega is measured from north through east. These expressions return
        # east=dalpha* and north=ddelta.

        # The node direction is (east, north) = (sin Omega, cos Omega).
        east_X = cos_omega * sin_Omega + sin_omega * cos_i * cos_Omega
        east_Y = -sin_omega * sin_Omega + cos_omega * cos_i * cos_Omega
        north_X = cos_omega * cos_Omega - sin_omega * cos_i * sin_Omega
        north_Y = -sin_omega * cos_Omega - cos_omega * cos_i * sin_Omega

        # PyORBIT omega belongs to the planet. The host star is on the opposite
        # side of the system barycentre, hence the explicit minus sign.
        east_planet = -a_star_mas*(east_X * X + east_Y * Y)
        north_planet = -a_star_mas*(north_X * X + north_Y * Y)
        return east_planet, north_planet

    def compute(self, not_used, dataset, x0_input=None):


        parameter_values = self.parameter_values
        if x0_input is not None:
            return np.zeros_like(x0_input, dtype=float)

        delta_year = (dataset.x - self.gaia_reference_time) * constants.day2year

        east = (
            parameter_values["offset_ra"]
            + parameter_values["pm_ra"] * delta_year
        )
        north = (
            parameter_values["offset_dec"]
            + parameter_values["pm_dec"] * delta_year
        )

        for planet_name in self.planet_list:
            prepend = planet_name + '__'

            planet_mass =  parameter_values[prepend+'M_Me'] * constants.Mears
            a_star_mas = (self.parameter_values[prepend+'a_AU'] 
                * planet_mass / (self.parameter_values['mass'] + planet_mass)) * self.parameter_values['parallax']

            east_orbit, north_orbit = self._orbit_offsets(
                x0=dataset.x0,
                period=self.parameter_values[prepend+"P"],
                eccentricity=self.parameter_values[prepend+"e"],
                omega_deg=self.parameter_values[prepend+"omega"],
                mean_long_deg=self.parameter_values[prepend+"mean_long"],
                i_deg=self.parameter_values[prepend+"i"],
                Omega_deg=self.parameter_values[prepend+"Omega"],
                a_star_mas=a_star_mas,
            )

            east += east_orbit
            north += north_orbit

        return self._project_al(parameter_values, dataset, east, north)
