from pyorbit.subroutines.common import np
from scipy.optimize import fsolve
import pyorbit.subroutines.constants as constants

__all__ = ["kepler_E", "kepler_compute_rv_semiamplitude", "kepler_compute_rv", "kepler_compute_rv_deltabjd", "kepler_compute_deltaTc_from_meanlong",
           "kepler_compute_meanlong_from_deltaTc", "kepler_compute_deltaTperi_from_deltaTc", "kepler_compute_deltaTperi_from_meanlong",
           "kepler_get_planet_mass", "kepler_compute_trueanomaly_orbitaldistance", "kepler_compute_deltaTc_from_deltaTperi"]


def f0_keplerE(ecan_tmp, ecc, mx):
    """ Support function for kepler_E """
    return (ecan_tmp - ecc * np.sin(ecan_tmp) - mx) % (2 * np.pi)

def f1_keplerE(ecan_tmp, ecc, mx):
    """ Support function for kepler_E """
    ## f' = 1-e*cosE
    return (1. - ecc * np.cos(ecan_tmp)) % (2 * np.pi)

_KEPLER_TOL = 1.0e-12
_KEPLER_MAX_ITERATIONS = 20  # Bound the solve if an update stalls.


def _kepler_step(residual, ecc_sin, ecc_cos):
    """Fourth-order correction for Kepler's equation."""
    f1 = 1. - ecc_cos
    u1 = -residual / f1
    u2 = -residual / (f1 + 0.5 * ecc_sin * u1)
    u3 = -residual / (f1 + 0.5 * ecc_sin * u2 + (1. / 6.) * ecc_cos * u2 ** 2)
    return -residual / (
        f1 + 0.5 * ecc_sin * u3 + (1. / 6.) * ecc_cos * u3 ** 2
        - (1. / 24.) * ecc_sin * u3 ** 3
    )


def kepler_E(M_in, ecc):
    """Solve Kepler's equation for the eccentric anomaly given M and e."""
    mx = np.atleast_1d(M_in) % (2. * np.pi)
    # Fulton starter.
    e0 = mx + np.sign(np.sin(mx)) * 0.85 * ecc
    mx = np.broadcast_to(mx, e0.shape)
    ecc = np.broadcast_to(np.asarray(ecc, dtype=e0.dtype), e0.shape)
    # Allow for rounding in the residual at lower precision.
    tol = np.maximum(_KEPLER_TOL, np.finfo(e0.dtype).eps * np.maximum(1., mx))

    ecc_sin = ecc * np.sin(e0)
    residual = e0 - ecc_sin - mx
    for _ in range(_KEPLER_MAX_ITERATIONS):
        active = np.abs(residual) > tol
        if not active.any():
            break

        e = ecc[active]
        anomaly = e0[active]
        anomaly += _kepler_step(residual[active], ecc_sin[active], e * np.cos(anomaly))
        e0[active] = anomaly
        ecc_sin[active] = e * np.sin(anomaly)
        residual[active] = anomaly - ecc_sin[active] - mx[active]

    return e0 % (2. * np.pi)


def kepler_compute_rv_semiamplitude(mass_primary, mass_secondary, period, inclination, eccentricity):
    """ Computes the radial velocity semi-amplitude of the primary star
    Period must be given in days, conversion factor to seconds are included in the routine
    constants.Gsi: Gravitational constant in SI system [m^3 kg^-1 s^-2]
    constants.Msun: Sun mass in SI system [kg]

    :param mass_primary: mass of the primary (in Solar mass units)
    :param mass_secondary: mass of the secondary/planet (in Solar mass units)
    :param period: orbital period of star2, (in days)
    :param inclination: orbital inclination of star2 wrt the observer (0=face on) (in degrees)
    :param eccentricity: orbital eccentricity of star2
    :return: k1, the observed radial velocity semi-amplitude of the primary (in m/s)
    """

    # 86400. / constants.d2s: seconds in a day

    return (2. * np.pi * constants.Gsi * constants.Msun / 86400.) ** (1. / 3.) \
           * (np.sin(inclination * constants.deg2rad) / np.sqrt(1. - eccentricity ** 2.)) * period ** (-1. / 3.) \
           * (mass_secondary * (mass_primary + mass_secondary) ** (-2. / 3.))


def kepler_compute_rv(bjd, Tperi, period, rv_semiamplitude, ecc, omega_deg):
    """ Compute the radial velocity at a given time (bjd) if the time of periastron passage (Tperi)
    is known, assuming a Keplerian orbit with given period,
    eccentricity (ecc), and argument of pericenter (omega_deg).
    :param bjd: Barycentric Julian Date at which to compute the radial velocity (in days)
    :param Tperi: Time of periastron passage (in days)
    :param period: Orbital period of the planet (in days)
    :param rv_semiamplitude: Radial velocity semi-amplitude (in m/s)
    :param ecc: Orbital eccentricity (default is 0)
    :param omega_deg: Argument of pericenter (in degrees, default is 90)
    :return: Radial velocity at time bjd (in m/s)
    """

    MeAn = 2. * np.pi * (1. + (bjd - Tperi) / period % 1.)

    if abs(ecc) < 1e-3:
        TrAn = np.asarray(MeAn, dtype=np.double)
        ecc_eq = np.asarray(0., dtype=np.double)
        omega = np.asarray(0., dtype=np.double)
    else:
        if ecc < 0.:
            ecc_eq = np.asarray(-ecc, dtype=np.double)
            omega = np.asarray(omega_deg, dtype=np.double)*constants.deg2rad + np.pi
        else:
            ecc_eq = np.asarray(ecc, dtype=np.double)
            omega = np.asarray(omega_deg, dtype=np.double)*constants.deg2rad

        # Eccentric Anomaly
        EccAn = kepler_E(MeAn, ecc_eq)
        TrAn = 2. * np.arctan(np.sqrt((1.0 + ecc_eq) / (1.0 - ecc_eq)) * np.tan(EccAn / 2.0))

    rv = rv_semiamplitude * (np.cos(TrAn + omega) + ecc_eq * np.cos(omega))

    return rv


def kepler_compute_rv_deltabjd(bjd_tref, rv_semiamplitude, period, mean_long, ecc, omega_deg, Omega_deg=0.0):
    """
    Compute the radial velocity at a given time difference from a reference epoch (bjd_tref=BJD-reference_time)
    from the mean longitude at reference epoch (mean_long) assuming a Keplerian orbit with given period, 
    eccentricity (ecc), argument of pericenter (omega_deg), and longitude of the ascending node (Omega_deg).
    :param bjd_tref: Time difference from reference epoch (in days)
    :param rv_semiamplitude: Radial velocity semi-amplitude (in m/s)
    :param period: Orbital period of the planet (in days)
    :param mean_long: Mean longitude at reference epoch (in degrees)
    :param ecc: Orbital eccentricity (default is 0)
    :param omega: Argument of pericenter (in degrees, default is 90)
    :param Omega: Longitude of the ascending node (in degrees, default is 0)
    :return: Radial velocity at time bjd_tref (in m/s)
    """

    omega = np.asarray(omega_deg, dtype=np.double)* constants.deg2rad
    Omega = np.asarray(Omega_deg, dtype=np.double)* constants.deg2rad
    ecc_eq = np.asarray(ecc, dtype=np.double)
    MeAn = (2*np.pi *(bjd_tref / period) + (mean_long*constants.deg2rad - omega - Omega)) % (2 * np.pi)

    if abs(ecc) < 1e-3:
        TrAn = np.asarray(MeAn, dtype=np.double)
        ecc_eq = np.asarray(0., dtype=np.double)
    else:
        if ecc < 0.:
            ecc_eq = -1 * ecc_eq
            omega += np.pi

        # Eccentric Anomaly
        EccAn = kepler_E(MeAn, ecc_eq)
        TrAn = 2. * np.arctan(np.sqrt((1.0 + ecc_eq) / (1.0 - ecc_eq)) * np.tan(EccAn / 2.0))

    rv = rv_semiamplitude * (np.cos(TrAn + omega) + ecc_eq * np.cos(omega))

    return rv


def kepler_compute_deltaTc_from_meanlong(period, mean_long, ecc=0., omega_deg=90., Omega_deg=0.0):
    """
    Compute the difference between the first *time of inferior conjunction* (Tc) and the Reference Time
    from the mean longitude at reference epoch (mean_long) assuming a Keplerian orbit with given period, 
    eccentricity (ecc), argument of pericenter (omega_deg), and longitude of the ascending node (Omega_deg).
    The *time of inferior conjunction* is defined as the time when the planet is closest to the line of sight
    between the observer and the star, i.e. when the true anomaly (TrAn) is equal to pi/2 - omega.
    For circular orbits, the time of inferior conjunction corresponds to the central time of transit.

    :param period: Orbital period of the planet (in days)
    :param mean_long: Mean longitude at reference epoch (in degrees)
    :param ecc: Orbital eccentricity (default is 0)
    :param omega: Argument of pericenter (in degrees, default is 90)
    :param Omega: Longitude of the ascending node (in degrees, default is 0)
    :return: minimum positive difference between the time of inferior conjunction (Tv) and reference time (Tref)
    """
    omega = omega_deg * constants.deg2rad
    Omega = Omega_deg * constants.deg2rad
    TrAn = np.pi / 2 - omega
    EccAn = 2. * np.arctan(np.sqrt((1.0 - ecc) / (1.0 + ecc)) * np.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * np.sin(EccAn)
    MeAn_Tref = mean_long*constants.deg2rad - omega - Omega
    return (MeAn - MeAn_Tref) / (2 * np.pi) * period % period

def kepler_compute_meanlong_from_deltaTc(period, delta_Tc, ecc, omega_deg, Omega_deg=0.0):
    """
    Compute the mean longitude at reference epoch (mean_long) from delta_Tc, i.e., the difference between the first
    *time of inferior conjunction* (Tc) and the Reference Time, assuming a Keplerian orbit with given period, 
    eccentricity (ecc), argument of pericenter (omega_deg), and longitude of the ascending node (Omega_deg).
    The *time of inferior conjunction* is defined as the time when the planet is closest to the line of sight
    between the observer and the star, i.e. when the true anomaly (TrAn) is equal to pi/2 - omega.  

    :param period: Orbital period of the planet (in days)
    :param delta_Tc: Difference between the time of inferior conjunction and reference time (in days)
    :param ecc: Orbital eccentricity
    :param omega: Argument of pericenter (in degrees)
    :param Omega: Longitude of the ascending node (in degrees, default is 0)
    :return: Mean longitude at reference epoch (in degrees, in the range 0-360)
    """
    omega = omega_deg * constants.deg2rad
    Omega = Omega_deg * constants.deg2rad
    TrAn = np.pi / 2 - omega
    EccAn = 2. * np.arctan(np.sqrt((1.0 - ecc) / (1.0 + ecc)) * np.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * np.sin(EccAn)
    return ((omega + Omega + MeAn - delta_Tc / period * 2 * np.pi) * constants.rad2deg) % 360.

def kepler_compute_deltaTperi_from_deltaTc(period, delta_Tc , ecc, omega_deg):
    """
    Compute difference between the *time of periastron passage* (Tperi) and the reference time (Tref)
    starting from delta_Tc, i.e., the difference between the first *time of inferior conjunction* (Tc) 
    and the reference time (Tref), assuming a Keplerian orbit with given period, 
    eccentricity (ecc), and argument of pericenter (omega_deg).

    :param period: Orbital period of the planet (in days)
    :param delta_Tc: Difference between the time of inferior conjunction and reference time (in days)
    :param ecc: Orbital eccentricity
    :param omega: Argument of pericenter (in degrees)
    :return: minimum positive difference between the time of periastron passage (Tperi) and reference time (Tref)
    """
    TrAn = np.pi / 2 - omega_deg * constants.deg2rad
    EccAn = 2. * np.arctan(np.sqrt((1.0 - ecc) / (1.0 + ecc)) * np.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * np.sin(EccAn)
    return delta_Tc - MeAn/(2*np.pi)*period


def kepler_compute_deltaTc_from_deltaTperi(period, delta_Tperi, ecc, omega_deg):
    """
    Compute difference between the *time of inferior conjunction* (Tc) and the reference time (Tref)
    starting from delta_Tperi, i.e., the difference between the *time of periastron passage* (Tperi) 
    and the reference time (Tref), assuming a Keplerian orbit with given period, 
    eccentricity (ecc), and argument of pericenter (omega_deg).

    :param period: Orbital period of the planet (in days)
    :param delta_Tperi: Difference between the time of periastron passage and reference time (in days)
    :param ecc: Orbital eccentricity
    :param omega: Argument of pericenter (in degrees)
    :return:difference between the first time of inferior conjunction (Tc) after the given periastro passage and reference time (Tref)
    """
    TrAn = np.pi / 2 - omega_deg * constants.deg2rad
    EccAn = 2. * np.arctan(np.sqrt((1.0 - ecc) / (1.0 + ecc)) * np.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * np.sin(EccAn)
    return delta_Tperi + MeAn/(2*np.pi)*period


def kepler_compute_deltaTperi_from_meanlong(period, mean_long, ecc, omega_deg, Omega_deg=0.0):
    """
    Compute difference between the *time of periastron passage* (Tperi) and the reference time (Tref)
    starting from the mean longitude at reference epoch (mean_long) assuming a Keplerian orbit with given period, 
    eccentricity (ecc), argument of pericenter (omega_deg), and longitude of the ascending node (Omega_deg).

    :param period: Orbital period of the planet (in days)
    :param mean_long: Mean longitude at reference epoch (in degrees)
    :param ecc: Orbital eccentricity
    :param omega: Argument of pericenter (in degrees)
    :param Omega: Longitude of the ascending node (in degrees, default is 0)
    :return: minimum positive difference between the time of periastron passage (Tperi) and reference time (Tref)
    """
    omega = omega_deg * constants.deg2rad
    Omega = Omega_deg * constants.deg2rad
    TrAn = np.pi / 2 - omega
    EccAn = 2. * np.arctan(np.sqrt((1.0 - ecc) / (1.0 + ecc)) * np.tan(TrAn / 2.0))
    MeAn = EccAn - ecc * np.sin(EccAn)
    MeAn_Tref = mean_long*constants.deg2rad - omega - Omega
    Tcent = (MeAn - MeAn_Tref) / (2 * np.pi) * period % period
    return Tcent - MeAn/(2*np.pi)*period

def f_get_mass(mass_secondary, mass_primary, period, ecc, rv_semiamplitude):
    """ Compute the difference between the input radial velocity semi-amplitude
    of the primary star and the value corresponding to the provided orbital parameters.
    Supporting function to *kepler_get_planet_mass* subroutine.

    constants.Gsi: Gravitational constant in SI system [m^3 kg^-1 s^-2]
    constants.Msun: Sun mass in SI system [kg]

    :param mass_secondary: mass of the secondary/planet (in Solar mass units)
    :param mass_primary: mass of the primary star (in Solar mass units)
    :param period: orbital period of the secondary (in days)
    :param ecc: orbital eccentricity of the planet
    :param rv_semiamplitude: observed RV semi-amplitude of the primary (in m/s)
    :return: the difference between the observed and theoretical RV semi-amplitude of the primary (in m/s)
    """

    return rv_semiamplitude - ((2. * np.pi * constants.Gsi * constants.Msun / 86400.0) ** (1. / 3.)
            * (1. / np.sqrt(1. - ecc ** 2.))
            * period ** (-1. / 3.)
            * (mass_secondary * (mass_primary + mass_secondary) ** (-2. / 3.)))

def get_approximate_mass(period, rv_semiamplitude, ecc, mass_primary):
    """ Return the approximate mass of the planet in Solar mass units, under the assumption that
    the mass of the planet is negligible compared to the mass of the star.
    Supporting function to *kepler_get_planet_mass* subroutine.
    For a more precise calculation, decrease the *approximation_limit* value of the function
    *kepler_get_planet_mass* to enable the Newton-Raphson method. 

    :param period: orbital period of the planet (in days)
    :param rv_semiamplitude: observed RV semi-amplitude of the primary (in m/s)
    :param ecc: orbital eccentricity of star2
    :param mass_primary: mass of the primary star (in Solar mass units)
    :return: mass of the planet (in Solar mass units)
    """
    return rv_semiamplitude / ((2. * np.pi * constants.Gsi * constants.Msun / 86400.0) ** (1. / 3.)
         * (1. / np.sqrt(1. - ecc ** 2.))
         * period ** (-1. / 3.)
         * (mass_primary ** (-2. / 3.)))


def kepler_get_planet_mass(period, rv_semiamplitude, ecc, mass_star, approximation_limit=30., verbose=True):
    """ Compute the mass of the planet in Solar mass units, given the orbital period (in days),
    the observed RV semi-amplitude (in m/s), the orbital eccentricity, and the mass of the primary star (in Solar mass units).
    If the approximate mass of the planet (computed under the assumption that the mass of the planet is negligible compared to the mass of the star)
    is larger than the specified approximation limit, the function will use the more accurate method to compute the planet's mass. 
    The default value for the approximation limit is 30 Earth masses, which is a good compromise between speed and accuracy.
    To force the more accurate method, decrease the *approximation_limit* value.
    To convert the planetary mass,
    ```python
    import pyorbit.subroutines.constants as constants
    mass_planet_earth = mass_planet_solar * constants.Msear
    mass_planet_jupiter = mass_planet_solar * constants.Msjup
    ```
    :param period: orbital period of the planet (in days)
    :param rv_semiamplitude: observed RV semi-amplitude of the primary (in m/s)
    :param ecc: orbital eccentricity of the planet
    :param mass_star: mass of the primary star (in Solar mass units)
    :param approximation_limit: threshold in Earth mass units to switch between the approximate and the more accurate method (default is 30 Earth masses)
    :return: Planet mass in Solar mass units as an array with the broadcast shape of the inputs.
             Scalar inputs return a one-element array.
    """

    period, rv_semiamplitude, ecc, mass_star = np.broadcast_arrays(
        period, rv_semiamplitude, ecc, mass_star,
    )
    M_approx = get_approximate_mass(period, rv_semiamplitude, ecc, mass_star)

    exact_mass = (
        M_approx.size == 1 or approximation_limit <= 0.
        or np.average(M_approx) > approximation_limit / constants.Msear
    )
    if not exact_mass:
        if verbose:
            print('Computing planetary mass under the approximation M_planet << M_star (threshold at {0:3.1f} Me)'.format(approximation_limit))
        return M_approx

    if verbose and M_approx.size > 1:
        print('Computing exact planetary masses')

    if np.all(np.isfinite(M_approx) & (M_approx >= 0.) & (mass_star > 0.)):
        # With x = (1 + M_planet / M_star)**(1/3) and u = M_approx / M_star,
        # the mass function becomes x**2 * (x - u) = 1. Scale x and u
        # together so the Newton updates stay well conditioned at large u.
        u = M_approx / mass_star
        scale = np.maximum(1., u)
        scaled_u = u / scale
        target = (1. / scale)**3
        x = scaled_u + 1. / scale
        for _ in range(8):
            x -= (x**2 * (x - scaled_u) - target) / (x * (3. * x - 2. * scaled_u))
        return (M_approx * (x * scale)**2).reshape(period.shape or (1,))

    if M_approx.size == 1:
        M_init = min(M_approx.item(), 2 * constants.Msear)
        return fsolve(
            f_get_mass,
            M_init,
            args=(mass_star.item(), period.item(), ecc.item(), rv_semiamplitude.item()),
        ).reshape(period.shape or (1,))

    M_init = np.average(M_approx)
    for index in np.ndindex(M_approx.shape):
        M_approx[index] = fsolve(
            f_get_mass,
            M_init,
            args=(mass_star[index], period[index], ecc[index], rv_semiamplitude[index]),
        ).item()
    return M_approx


def kepler_compute_trueanomaly_orbitaldistance(bjd_tref, semimajor_axis, delta_Tc, period, ecc, omega_deg, Omega_deg=0.0):
    """Compute the true anomaly and orbital distance of at the time bjd_tref (BJD-Tref) given its orbital parameters.
    :param bjd_tref: Time difference from reference epoch (in days)
    :param semimajor_axis: Semi-major axis of the planet (either stellar units or AU)
    :param delta_Tc: Difference between the time of inferior conjunction and reference time (in days)
    :param period: Orbital period of the planet (in days)
    :param ecc: Orbital eccentricity
    :param omega_deg: Argument of pericenter (in degrees)
    :param Omega_deg: Longitude of the ascending node (in degrees, default is 0)
    :return: True anomaly (in radians) and orbital distance (same input as semi-major axis) at time bjd_tref
    """

    mean_long = kepler_compute_meanlong_from_deltaTc(period, delta_Tc, ecc, omega_deg, Omega_deg) * constants.deg2rad

    omega = np.asarray(omega_deg, dtype=np.double) * constants.deg2rad
    Omega = np.asarray(Omega_deg, dtype=np.double) * constants.deg2rad
    ecc_array = np.asarray(ecc, dtype=np.double)
    MeAn = (2*np.pi *(bjd_tref / period) + (mean_long - omega - Omega)) % (2 * np.pi)

    if abs(ecc) < 1e-3:
        TrAn = np.asarray(MeAn, dtype=np.double)
        ecc_array = np.asarray(0., dtype=np.double)
        r_orb = semimajor_axis
    else:
        if ecc < 0.:
            ecc_array = -1 * ecc_array
            omega += np.pi

        # Eccentric Anomaly
        EccAn = kepler_E(MeAn, ecc_array)
        TrAn = 2. * np.arctan(np.sqrt((1.0 + ecc_array) / (1.0 - ecc_array)) * np.tan(EccAn / 2.0))
        r_orb = semimajor_axis * (1. - ecc_array ** 2) / (1. + ecc_array * np.cos(TrAn))
    return TrAn, r_orb
