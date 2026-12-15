"""
Rossiter-McLaughlin effect for a planet + moon system: BODY-CENTRIC GRIDS
=========================================================================

WHAT THIS MODULE DOES
---------------------
It simulates what we observe when a planet (and its moon) transit in front of
a rotating star:

  * the radial velocity anomaly (Rossiter-McLaughlin effect, RM), and
  * the light curve (how much stellar flux is blocked).

The star is described by:
  * its limb darkening (the disc is darker near the edge), and
  * its rotation velocity field (one side of the disc moves towards us,
    the other away from us).

Every small piece of the stellar surface emits a spectral line whose shape we
describe with its cross-correlation function (CCF): a Gaussian absorption line
centred on the local velocity of that piece of surface. The CCF of the whole
star is the sum of the CCFs of all the pieces, weighted by their brightness.

When a body covers part of the star, the light from the covered pieces is
missing:

    CCF_observed = CCF_whole_star - CCF_of_the_covered_pieces

The radial velocity measured from CCF_observed (centre of a Gaussian fit) is
the RM signal; the missing flux (continuum of the covered CCF) is the light
curve.

WHY "BODY-CENTRIC" GRIDS
------------------------
The original code (rml_planetwithmoon.py) puts one fine grid (e.g. 2001 x 2001
cells) on the whole star and, at every time step, looks for the cells covered
by the planet and the moon. That is slow (~700 s per run).

Here, instead:
  1. The CCF of the WHOLE star is computed only once, on a reference stellar
     grid (star_ngrid x star_ngrid), and kept in memory ("cache").
  2. A small square grid is centred on the planet (planet_ngrid x planet_ngrid)
     and another one on the moon (moon_ngrid x moon_ngrid). They move with the
     bodies. At every time step we only look at the star "under" these small
     grids, which is much faster.

HOW EACH BODY IS TREATED (the accuracy corrections)
---------------------------------------------------
A grid made of square cells cannot describe a round body perfectly. Four
corrections make the result accurate to a small fraction of a ppm:

  (a) Exact area of the body.
      Each cell of the body grid is given the area  pi R^2 / (number of cells),
      so that all the cells together cover exactly pi R^2.

  (b) Partial cells along the edges.
      A cell crossed by the edge of the body, by the edge of the star, or (for
      the moon) by the edge of the planet is split into
      edge_subsamples x edge_subsamples sub-cells. The cell then counts only
      for the fraction of its area that really covers the star. This removes
      the "staircase" (zig-zag) that appears when whole cells enter or leave
      the stellar disc one at a time.

  (c) True visible area at every time step.
      At every sub-exposure the CCF of each body is multiplied by
           (true visible area) / (area of the selected cells),
      where the true visible area is computed exactly with the formula for the
      intersection of two circles (body and star), minus the part of the moon
      hidden behind the planet. The covered area is therefore exact at every
      instant, also during ingress and egress.

  (d) Brightness inside each cell.
      The brightness of the star changes inside a cell (especially close to
      the stellar limb). Cells fully inside the star are integrated with a
      cell_quad x cell_quad Gauss-Legendre quadrature; cells close to the
      stellar limb use the edge_subsamples x edge_subsamples sub-cells.

Finally, the covered flux is divided by the EXACT total flux of the star
(an integral computed once), not by a sum over a grid.

UNITS
-----
  * Positions and radii on the sky: stellar radii (the star is the unit disc).
  * Velocities: km/s inside the CCFs, m/s for the output radial velocities.
  * rv_offset: stellar CCF offset in km/s, configured in star_parameters.
    The default is zero if omitted.
  * Times: days. Exposure time and time step: seconds.

MAIN INPUTS AND OUTPUTS
-----------------------
    model = RossiterMcLaughlin_BodyCentricGrids(planet_ngrid=21, moon_ngrid=11, ...)
    model_out = model.compute(parameter_values, dataset, x0_input=None)

  model_out  : model to be compared to data
  #flag      : 1 = Gaussian fit OK, -1 = fit failed
"""



from pyorbit.subroutines.common import np, OrderedSet
import pyorbit.subroutines.constants as constants
import pyorbit.subroutines.kepler_exo as kepler_exo
from pyorbit.models.abstract_model import AbstractModel
from pyorbit.models.abstract_transit import *
from scipy.ndimage import gaussian_filter1d
from lmfit.models import GaussianModel
from PyAstronomy import pyasl


try:
    from shapely.geometry import Point as ShapelyPoint
except ImportError:
    pass



import inspect
import warnings
from functools import wraps

def without_runtime_warning(method):
    @wraps(method)
    def execute(*args, **kwargs):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return method(*args, **kwargs)

    return execute

def silenzia_runtime_warning(cls):
    for name, member in list(vars(cls).items()):
        if isinstance(member, (staticmethod, classmethod)):
            setattr(cls, name, type(member)(without_runtime_warning(member.__func__)))
        elif inspect.isfunction(member):
            setattr(cls, name, without_runtime_warning(member))
    return cls


# =============================================================================
# THE MODEL
# =============================================================================
@silenzia_runtime_warning
class RossiterMcLaughlin_BodyCentricGrids_Abstract(AbstractModel, AbstractTransit):
    """
    RM effect and light curve of a planet + moon, computed on small grids that
    move with the planet and the moon.

    Settings (keyword arguments, with default values):
      star_ngrid      = 501   cells per side of the reference stellar grid
                              (used only once, for the CCF of the whole star)
      planet_ngrid    = 101   cells per side of the grid on the planet
      moon_ngrid      = 51    cells per side of the grid on the moon
      edge_subsamples = 64    sub-cells per side for cells crossed by an edge
      edge_limb_cells = 4     body-edge cells closer than this number of cells
                              to the stellar limb are also split into sub-cells
      cell_quad       = 4     Gauss-Legendre points per side for whole cells
      time_step       = 149   [s] step of the sub-exposures inside one exposure
      rv_min, rv_max, rv_step = -20, 20, 0.25  [km/s] velocity grid of the CCF
      natural_broadening = 1.5, natural_contrast = 0.5,
      instrumental_broadening = 1.108  [km/s]   shape of the spectral line
      use_differential_rotation    = False
      orbital_parameters_of_planet = False
          False: the planet+moon BARYCENTRE follows the Keplerian orbit given in
                 planet_dictionary (same convention as Pandora);
          True : the PLANET itself follows that orbit.

    This abstract class will provide the base for the different classes proving a specific observable

    """

    model_class = 'rossiter_mclaughlin'

    def __init__(self, *args, **kwargs):

        super().__init__(*args, **kwargs)  # this calls all constructors up to AbstractModel
        super(AbstractModel, self).__init__(*args, **kwargs)

        try:
            from shapely.geometry import Point as ShapelyPoint
            self.SHAPELY_AVAILABLE = True
        except ImportError:
            self.SHAPELY_AVAILABLE = False


        try:
            from lmfit.models import GaussianModel
        except (ModuleNotFoundError,ImportError):
            print("ERROR: lmfit not installed, this will not work")
            quit()

        import warnings
        from scipy.optimize import OptimizeWarning
        warnings.filterwarnings("ignore", category=OptimizeWarning)

        self.fit_ccf = False

    def print_info(self):
        print("*** model {0:s} parameters:".format(self.model_name))
        if self.only_lightcurve:
            print("    Calcolation of the lightcurve using embedded model")
        else:
            if self.rml_classic:
                print("    Classic Rossiter-McLaughlin (RV model)")
            if self.rml_revolutions:
                print("    Rossiter-McLaughlin Revolutions (CCF model)")
            if self.rml_classic:
                print("    Rossiter-McLaughlin Full Model (CCF model)")
            print("    instrument: ", self.spectrograph_ref)

        if self.has_exomoon:
            print("    This model includes the effect of an exomoon")
        elif self.accepts_multiple_planets:
            print("    This model includes the effect of multiple planets")

        if self.use_instrument_specific_line:
            print("    The model includes the effect of an instrument-specific stellar line")
        if self.use_instrument_macroturbulence:
            print("    The model includes the effect of an instrument-specific macroturbulence")

        if self.use_rv_offset:
            if self.use_instrument_rv_offset:
                print("    The model includes the effect of an instrument-specific RV zero point")
            else:
                print("    The model includes the effect of a common RV zero point")
        if self.fit_ccf:
            print("    The out-of-transit of CCF will be fitted as an external dataset")

        #print("    Note: assumption of quadratic limb darkening for RML computation"
        for key, value in self.ccf_variables.items():
            print(f"        {key}: {value}")
        print(f"        {'star_ngrid'} : {self.star_ngrid}")
        print(f"        {'planet_ngrid'}: {self.planet_ngrid}")
        if self.has_exomoon:
            print(f"        {'moon_ngrid'}: {self.moon_ngrid}")
        # --- Accuracy settings (see the module description) ---
        print(f"        {'edge_subsamples'}: {self.edge_subsamples}")
        print(f"        {'edge_limb_cells'}: {self.edge_limb_cells}")
        print(f"        {'cell_quad'}: {self.cell_quad}")
        # --- Time sampling inside one exposure [s] ---
        print(f"        {'time_step'}: {self.time_step}")
        print(f"        {'improved_model'} : {self.return_improved_model}")
        print()

    def initialize_model(self, mc, **kwargs):


        self._prepare_planet_parameters(mc, **kwargs)
        self._prepare_star_parameters(mc, **kwargs)
        self._prepare_limb_darkening_coefficients(mc, **kwargs)

        for common_ref in self.common_ref:
            if getattr(mc.common_models[common_ref], 'model_class', None) == 'spectrograph':
                self.spectrograph_ref = common_ref
                break

        spectrograph = mc.common_models[self.spectrograph_ref]
        self.use_instrument_specific_line = not spectrograph.use_stellar_lines
        self.use_instrument_macroturbulence = not spectrograph.use_stellar_macroturbulence
        if self.use_instrument_specific_line:
            self.list_pams_common.discard('natural_contrast')
            self.list_pams_common.discard('natural_broadening')
            self.list_pams_common.update(['line_broadening'])
            self.list_pams_common.update(['line_contrast'])

        if self.use_instrument_macroturbulence:
            self.list_pams_common.discard('macroturbulence')
            self.list_pams_common.update(['line_macroturbulence'])

        self.use_rv_offset = spectrograph.use_rv_offset
        self.use_instrument_rv_offset = spectrograph.use_instrument_rv_offset
        self.use_dataset_rv_offset = spectrograph.use_dataset_rv_offset

        if self.use_rv_offset:
            if self.use_instrument_rv_offset:
                self.list_pams_common.update(['line_rv_offset'])
            elif self.use_dataset_rv_offset:
                self.list_pams_dataset.update(['rv_offset'])
            else:
                self.list_pams_common.update(['rv_offset'])

        # HARPS-N instrumental braodening: FWHM of 3.1 pixels
        # At 530 nm for example, in the center of the CCD,
        # the scale is 0.001415 nm/pixel, and the spectral
        # resolution taking into account the measured spotsize
        # is computed to about R = 124’000.
        # fwhm = 2.355 sigma
        # fwhm = 0.01415 * 3.1 * 299792.458 / 5300 = 2.48 km/s
        # instrumental_broadening =  fwhm / 2.355 = 1.108 km/s

        # --- velocity grid [km/s] ---
        """ Values from spectrograph common object"""
        self.ccf_variables = {
            'rv_min': mc.common_models[self.spectrograph_ref].rv_min,
            'rv_max': mc.common_models[self.spectrograph_ref].rv_max,
            'rv_step': mc.common_models[self.spectrograph_ref].rv_step,
        }

        self.fit_ccf = kwargs.get("fit_ccf", self.fit_ccf)
        self.use_analytical_ccf = kwargs.get("use_analytical_ccf", False)
        # --- Grids ---
        self.star_ngrid = kwargs.get("star_ngrid", 101)
        # Odd numbers of cells, so that one cell sits exactly on the body centre.
        self.planet_ngrid = kwargs.get("planet_ngrid", 21) // 2 * 2 + 1
        self.moon_ngrid = kwargs.get("moon_ngrid", 11) // 2 * 2 + 1

        # --- Accuracy settings (see the module description) ---
        self.edge_subsamples = int(kwargs.get("edge_subsamples", 64))
        self.edge_limb_cells = float(kwargs.get("edge_limb_cells", 4))
        self.cell_quad = int(kwargs.get("cell_quad", 4))

        # --- Time sampling inside one exposure [s] ---
        self.time_step = kwargs.get("time_step", 49)

        # --- Physics options ---
        #self.use_differential_rotation = kwargs.get("use_differential_rotation", False)  inside _prepare_star_parameters
        self.orbital_parameters_of_planet = kwargs.get("orbital_parameters_of_planet", False)

        for key in self.ccf_variables:
            if key in kwargs:
                self.ccf_variables[key] = kwargs[key]
        self.rv_step = self.ccf_variables["rv_step"]
        self.zz = np.arange(self.ccf_variables["rv_min"],
                            self.ccf_variables["rv_max"] + self.rv_step/2.,
                            self.rv_step)
        self.len_zz = len(self.zz)

        # Everything about the star is computed once by prepare_star().
        self.star = None


    def initialize_model_dataset(self, mc, dataset, **kwargs):

        self._prepare_dataset_options(mc, dataset, **kwargs)

        if self.use_dataset_rv_axes:
            if self.initialize_rv_axes:

                self.ccf_variables["rv_min"] = np.min(dataset.x1)
                self.ccf_variables["rv_max"] = np.max(dataset.x1)
                self.len_zz = len(dataset.x1)
                self.ccf_variables["rv_step"] = (self.ccf_variables["rv_max"]-self.ccf_variables["rv_min"])/(self.len_zz-1)

            else:
                cond1 =  (self.ccf_variables["rv_min"] == np.min(dataset.x1))
                cond2 =  (self.ccf_variables["rv_max"] == np.max(dataset.x1))
                cond3 =  (self.len_zz == len(dataset.x1))
                if not (cond1 and cond2 and cond3):
                    print("UNRECOVERABLE ERROR from dataset definition - RM models")
                    print("    2d datasets using the same models must have the same x1 axis")
                    print("    Please check if the CCF have been interpolated to the same RV axis")
                    print()
                    quit()
            self.initialize_rv_axes = False

    def _precompute(self, parameter_values, dataset):

        # In a joint model, the planet-specific models already prepare the orbits.
        if not self.accepts_multiple_planets:
            self.update_parameter_values(parameter_values)

        for key, key_val in parameter_values.items():
            if np.isnan(key_val):
                pass 

        if self.precomputed == True:
            pass

        ld_par = self._limb_darkening_coefficients(parameter_values)

        star = {
            'radius': parameter_values['radius'],
            'ld_par': ld_par,
            'v_sini': parameter_values['v_sini'],
            'i_star': parameter_values.get('i_star', 90.0), 
            'alpha_rotation': parameter_values.get('alpha_rotation', 0.0),
            'mass': parameter_values['mass'],
            'convective_c0': self.retrieve_convective_c0(ld_par, parameter_values),
            'convective_c1': parameter_values.get('convective_c1', 0.0),
            'convective_c2': parameter_values.get('convective_c2', 0.0),
            'convective_c3': parameter_values.get('convective_c3', 0.0),
            }

        if self.use_instrument_specific_line:
                star['natural_contrast'] = parameter_values['line_contrast']
                star['natural_broadening'] = parameter_values['line_broadening']
        else:
                star['natural_contrast'] = parameter_values['natural_contrast']
                star['natural_broadening'] = parameter_values['natural_broadening']

        if self.use_rv_offset:
            if self.use_instrument_rv_offset:
                star['rv_offset'] = parameter_values['line_rv_offset']
            else:
                star['rv_offset'] = parameter_values['rv_offset']
        else:
            star['rv_offset'] = 0.0

        if self.use_instrument_macroturbulence:
            star['macroturbulence'] = parameter_values['line_macroturbulence']
        else:
            star['macroturbulence'] = parameter_values['macroturbulence']

        star['instrumental_broadening'] = parameter_values['instrumental_broadening']


        if self.star is None or not self.same_star(self.star, star):
            self.prepare_star(star)
        self.star = star

    # -------------------------------------------------------------------------
    # The star
    # -------------------------------------------------------------------------
    def prepare_star(self, star):
        """
        Compute (once) everything that depends only on the star:
          * the CCF of the whole star (the "background" from which the covered
            part is subtracted),
          * its centre (the out-of-transit radial velocity),
          * the exact total flux of the star (used to normalise the covered flux).
        The out-of-transit radial velocity [m/s] is stored in the grid cache.
        """

        # Convective blueshift: v_conv(mu) = c0 + c1 * mu, with c0 chosen so that
        # the disc-integrated convective shift is zero.
        #mu_values = np.arange(0.0, 1.0 + 1e-5, 1e-5)
        #I_mu = self.compute_limb_darkening(star['ld_par'], mu_values)

        self.star_grid = {}

        use_analytical_ccf = (
            getattr(self, "use_analytical_ccf", False)
            and not self.only_lightcurve
            and (self.use_model_ccf or self.fit_ccf)
        )

        if not use_analytical_ccf:
            # Reference grid on the whole stellar disc (unit circle).
            n = self.star_ngrid
            axis = np.linspace(-1.0, 1.0, n)
            x, y = np.meshgrid(axis, axis)
            inside = np.sqrt(x ** 2 + y ** 2) < 1.0
            x, y = x[inside], y[inside]
            self.star_grid["n_cells_inside"] = int(inside.sum())

            # Brightness and velocity of every cell, then the CCF of the whole star.
            # The brightness is normalised so that the whole star sums to 1.
            #I, v = self.stellar_brightness_and_velocity(x, y, star)
            I, v, mu = self.stellar_brightness_velocity_mu(x, y, star)
            I = I / np.sum(I)

        # Exact total flux of the star: F = 2 pi * integral_0^1 I(mu(r)) r dr
        # (fine numerical integral, midpoint rule with 200000 steps).
        r = (np.arange(200000) + 0.5) / 200000.0
        self.star_grid["total_flux"] = 2.0 * np.pi * np.mean(self.compute_limb_darkening(star['ld_par'], np.sqrt(1.0 - r ** 2)) * r)

        if self.only_lightcurve:
            return

        if self.use_model_ccf or self.fit_ccf:
            if use_analytical_ccf:
                from pyorbit.subroutines.stellar_broadening import gaussian_stellar_ccf

                # Keep ccf_total pre-instrumental for the subtraction of occulted light.
                self.star_grid["ccf_total"] = 1.0 + gaussian_stellar_ccf(
                    self.zz - star.get("rv_offset", 0.0),
                    star["natural_contrast"],
                    star["natural_broadening"] / constants.sigma2FWHM,
                    instrumental_sigma=0.0,
                    rv_step=self.rv_step,
                    vsini=star["v_sini"],
                    intensity=lambda mu: self.compute_limb_darkening(star["ld_par"], mu),
                    macroturbulence=star["macroturbulence"],
                    alpha_rotation=star["alpha_rotation"] if self.use_differential_rotation else 0.0,
                    i_star=star["i_star"],
                    convective_coefficients=tuple(
                        star[f"convective_c{order}"] for order in range(1, self.convective_order + 1)
                    ),
                )
            else:
                self.star_grid["ccf_total"] = self.ccf_of_cells(v, I, mu, star['natural_contrast'], star['natural_broadening'], star['macroturbulence'])
            # Out-of-transit CCF as seen by the instrument (normalised to 1), and its centre.
            self.star_grid["ccf_star"] = self.instrumental_broadening_method(self.star_grid["ccf_total"] / np.max(self.star_grid["ccf_total"]), star['instrumental_broadening'])
            self.star_grid["rv_unperturbed"] = self.fit_ccf_centre(self.star_grid["ccf_star"])  # [m/s]
        else:
            self.star_grid["rv_unperturbed"] = 0.0
    
    # This method is not used anymore, we left it here for reference
    def stellar_brightness_and_velocity(self, x, y, star):
        """
        Brightness (limb darkening, not normalised) and line-of-sight velocity
        [km/s] of the stellar surface at the sky positions (x, y).
        """
        mu = np.sqrt(np.maximum(0.0, 1.0 - x ** 2 - y ** 2))
        brightness =  self.compute_limb_darkening(star['ld_par'], mu)

        # Rotation: the velocity grows linearly with x (rigid rotation) ...
        velocity = x * star["v_sini"]
        if self.use_differential_rotation:
            # ... and decreases towards the poles with differential rotation.
            beta = np.pi / 2.0 - star["i_star"] * constants.deg2rad
            y_rot = mu * np.sin(beta) + y * np.cos(beta)
            velocity = velocity * (1.0 - star["alpha_rotation"] * y_rot ** 2)

        # Convective blueshift (zero if convective_c1 = 0).
        velocity = velocity + star["convective_c0"] + self.retrieve_convective_rv(mu, star)
        return brightness, velocity

    def stellar_brightness_velocity_mu(self, x, y, star):
        """
        Brightness (limb darkening, not normalised) and line-of-sight velocity
        [km/s] of the stellar surface at the sky positions (x, y).
        """
        mu = np.sqrt(np.maximum(0.0, 1.0 - x ** 2 - y ** 2))
        brightness =  self.compute_limb_darkening(star['ld_par'], mu)

        # Rotation: the velocity grows linearly with x (rigid rotation) ...
        velocity = x * star["v_sini"]
        if self.use_differential_rotation:
            # ... and decreases towards the poles with differential rotation.
            beta = np.pi / 2.0 - star["i_star"] * constants.deg2rad
            y_rot = mu * np.sin(beta) + y * np.cos(beta)
            velocity = velocity * (1.0 - star["alpha_rotation"] * y_rot ** 2)

        # Convective blueshift (zero if convective_c1 = 0).
        velocity = velocity + star["convective_c0"] + self.retrieve_convective_rv(mu, star)
        # Shift the local line centres into the observed CCF velocity frame.
        velocity = velocity + star.get("rv_offset", 0.0)
        return brightness, velocity, mu


    # -------------------------------------------------------------------------
    # The spectral line (CCF)
    # -------------------------------------------------------------------------
    #nel modello radiale–tangenziale l’allargamento macroturbulento locale dipende dal limb angle,
    #  cioè dall’angolo \(\theta\) tra la normale alla superficie e la linea di vista. 
    # La dipendenza nasce dalla proiezione delle velocità verso l’osservatore.

    def ccf_of_cells(self, velocities, brightnesses, limbangle, contrast, fwhm, macroturbulence):
        """
        Sum of the CCFs of many pieces of stellar surface:
            CCF(zz) = sum_i  brightness_i * (1 - contrast * Gaussian(zz - velocity_i))
        Computed in blocks of 20000 cells to limit the memory use.
        """
        sigma = fwhm / 2.35482004503   # FWHM -> sigma
        velocities = np.ravel(velocities)
        brightnesses = np.ravel(brightnesses)
        limbangle = np.ravel(limbangle)
        brightnesses = np.ravel(brightnesses)
        ## New addition to take into account macroturbulence
        if macroturbulence > 0:
            projected_sigma = macroturbulence / np.sqrt(2.0)
            sigma_radial = np.hypot(sigma, projected_sigma * limbangle)
            sigma_tangential = np.hypot(sigma, projected_sigma * np.sqrt(1.0 - limbangle**2))

        def gaussian(delta, width):
            # Scale before squaring. An infinite scaled offset has zero absorption.
            with np.errstate(over="ignore"):
                return np.exp(-0.5 * (delta / width) ** 2)

        ccf = np.zeros(self.len_zz)
        for start in range(0, velocities.size, 20000):
            block = slice(start, start + 20000)
            v = velocities[block, None]
            b = brightnesses[block, None]
            delta = self.zz[None, :] - v

            if macroturbulence == 0:
                line = 1.0 - contrast * gaussian(delta, sigma)
            else:
                sr = sigma_radial[block, None]
                st = sigma_tangential[block, None]
                # Each Gaussian convolution preserves the area of the local absorption.
                radial = (sigma / sr) * gaussian(delta, sr)
                tangential = (sigma / st) * gaussian(delta, st)
                line = 1.0 - 0.5 * contrast * (radial + tangential)
            ccf += np.sum(b * line, axis=0)
        return ccf

    def instrumental_broadening_method(self, ccf, instrumental_broadening):
        """Convolve a CCF with the Gaussian instrumental profile."""
        return gaussian_filter1d(ccf, instrumental_broadening / self.rv_step)

    def fit_ccf_centre(self, ccf):
        """Centre of a Gaussian fitted to an (absorption) CCF, in m/s."""
        model = GaussianModel()
        guess = model.guess(1.0 - ccf, x=self.zz)
        result = model.fit(1.0 - ccf, x=self.zz, params=guess)
        #result = model.fit(1.0 - ccf, x=self.zz)
        return result.params["center"].value * 1000.0

    # -------------------------------------------------------------------------
    # The grid that moves with a body
    # -------------------------------------------------------------------------
    def make_body_grid(self, n_grid, R):
        """
        Square grid of n_grid x n_grid cells centred on a body of radius R.
        Everything here depends only on the body, so it is prepared once.

        For every cell we store:
          x, y          : position of the cell centre relative to the body centre
          body_fraction : fraction of the cell area inside the body disc (0-1)
          sub_inside    : which of its sub-cells are inside the body disc
          centroid_dx/dy: centre of the part of the cell inside the body
        Returns None for a body of zero radius (e.g. "planet only" runs).
        """
        if R <= 0.0:
            return None
        cell = 2.0 * R / (n_grid - 1)                  # size of one cell
        half_diagonal = cell * np.sqrt(2.0) / 2.0

        # Cell centres; keep only the cells that can touch the body disc.
        axis = np.linspace(-R, R, n_grid)
        x, y = np.meshgrid(axis, axis)
        touching = np.sqrt(x ** 2 + y ** 2) < R + half_diagonal
        x, y = x[touching], y[touching]

        # Sub-cell centres (offsets from the cell centre), k x k per cell.
        k = self.edge_subsamples
        offsets = ((np.arange(k) + 0.5) / k - 0.5) * cell
        sub_dx, sub_dy = [a.ravel() for a in np.meshgrid(offsets, offsets)]

        # Fraction of each cell inside the body (counting the sub-cells inside).
        sub_inside = (x[:, None] + sub_dx) ** 2 + (y[:, None] + sub_dy) ** 2 <= R ** 2
        body_fraction = sub_inside.mean(axis=1)

        # Drop the cells that turned out to be completely outside the body.
        keep = body_fraction > 0
        x, y, sub_inside, body_fraction = x[keep], y[keep], sub_inside[keep], body_fraction[keep]

        # Centre of the part of each cell that lies inside the body.
        n_inside = sub_inside.sum(axis=1)
        centroid_dx = (sub_inside * sub_dx).sum(axis=1) / n_inside
        centroid_dy = (sub_inside * sub_dy).sum(axis=1) / n_inside

        # Gauss-Legendre points and weights on one cell (weights sum to 1).
        nodes, weights = np.polynomial.legendre.leggauss(self.cell_quad)
        gauss_dx, gauss_dy = [a.ravel() for a in np.meshgrid(nodes * cell / 2, nodes * cell / 2)]
        gauss_w = np.outer(weights, weights).ravel() / 4.0

        return {
            "R": R, "cell": cell, "half_diagonal": half_diagonal,
            "x": x, "y": y,
            "body_fraction": body_fraction,
            "on_body_edge": body_fraction < 1.0,
            "sub_inside": sub_inside, "sub_dx": sub_dx, "sub_dy": sub_dy,
            "centroid_dx": centroid_dx, "centroid_dy": centroid_dy,
            "gauss_dx": gauss_dx, "gauss_dy": gauss_dy, "gauss_w": gauss_w,
            # Correction (a): the cells together cover exactly pi R^2.
            "area_per_cell": np.pi * R ** 2 / np.sum(body_fraction),
        }

    def covered_cells(self, grid, body_x, body_y, hidden_by=None):
        """
        Cells of a body grid (body centred at body_x, body_y) that cover the star.

        Returns three arrays, one value per useful cell:
          brightness : mean stellar brightness under the cell
          velocity   : brightness-weighted mean stellar velocity under the cell [km/s]
          weight     : fraction of the cell area that really covers the star (0-1)
        hidden_by = (x, y, R) of the planet, to skip the part of the moon that
        overlaps the planet.
        """
        
        #TODO ADD AVERAGE OF MU WEIGHTED BY CELL INTENSITY
        
        x = grid["x"] + body_x                   # cell centres on the stellar disc
        y = grid["y"] + body_y
        r = np.sqrt(x ** 2 + y ** 2)            # distance from the stellar centre
        hd = grid["half_diagonal"]

        # Sort the cells into groups:
        inside_star = r < 1.0 - hd              # the whole cell is on the star
        outside_star = r >= 1.0 + hd            # the whole cell is off the star
        far_from_limb = r < 1.0 - max(hd, self.edge_limb_cells * grid["cell"])
        if hidden_by is not None:
            xp, yp, Rp = hidden_by
            d_planet = np.sqrt((x - xp) ** 2 + (y - yp) ** 2)
            inside_star &= d_planet >= Rp + hd    # ... and not touching the planet
            outside_star |= d_planet < Rp - hd    # ... or fully behind the planet

        whole = inside_star & ~grid["on_body_edge"]                     # case 1
        body_edge = inside_star & far_from_limb & grid["on_body_edge"]  # case 2
        split = ~whole & ~body_edge & ~outside_star                     # case 3

        brightness, velocity, limbangle, weight = [], [], [], []

        # Case 1: whole cells on the star -> Gauss-Legendre average of I and v.
        if np.any(whole):
            gx = x[whole, None] + grid["gauss_dx"]
            gy = y[whole, None] + grid["gauss_dy"]
            #I, v = self.stellar_brightness_and_velocity(gx, gy)
            I, v, mu = self.stellar_brightness_velocity_mu(gx, gy, self.star)
            I_weighted = I * grid["gauss_w"]
            brightness.append(I_weighted.sum(axis=1))
            velocity.append((I_weighted * v).sum(axis=1) / np.maximum(I_weighted.sum(axis=1), 1e-300))
            limbangle.append((I_weighted * mu).sum(axis=1) / np.maximum(I_weighted.sum(axis=1), 1e-300))
            weight.append(np.ones(int(whole.sum())))

        # Case 2: cells on the body edge, far from the stellar limb -> values
        # at the centre of the part of the cell inside the body.
        if np.any(body_edge):
            #I, v = self.stellar_brightness_and_velocity(x[body_edge] + grid["centroid_dx"][body_edge],
            #                                            y[body_edge] + grid["centroid_dy"][body_edge])

            I, v, mu = self.stellar_brightness_velocity_mu(x[body_edge] + grid["centroid_dx"][body_edge],
                                                        y[body_edge] + grid["centroid_dy"][body_edge], self.star)
            brightness.append(I)
            velocity.append(v)
            limbangle.append(mu)
            weight.append(grid["body_fraction"][body_edge])

        # Case 3: cells crossed by the stellar limb or by the planet edge, and
        # body-edge cells close to the limb -> split into sub-cells and keep the
        # sub-cells inside the body, inside the star and outside the planet.
        if np.any(split):
            sx = x[split, None] + grid["sub_dx"]
            sy = y[split, None] + grid["sub_dy"]
            useful = grid["sub_inside"][split] & (sx ** 2 + sy ** 2 < 1.0)
            if hidden_by is not None:
                useful &= (sx - xp) ** 2 + (sy - yp) ** 2 >= Rp ** 2
            n_useful = useful.sum(axis=1)
            has_useful = n_useful > 0
            if np.any(has_useful):
                sx, sy, useful = sx[has_useful], sy[has_useful], useful[has_useful]
                n_useful = n_useful[has_useful].astype(float)
                #I, v = self.stellar_brightness_and_velocity(sx, sy)
                I, v, mu = self.stellar_brightness_velocity_mu(sx, sy, self.star)
                I = np.where(useful, I, 0.0)              # ignore the sub-cells not covering the star
                brightness.append(I.sum(axis=1) / n_useful)
                velocity.append((I * v).sum(axis=1) / np.maximum(I.sum(axis=1), 1e-300))
                limbangle.append((I * mu).sum(axis=1) / np.maximum(I.sum(axis=1), 1e-300))
                weight.append(n_useful / grid["sub_dx"].size)

        if not weight:
            return np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0)
        return np.concatenate(brightness), np.concatenate(velocity), np.concatenate(limbangle), np.concatenate(weight)

    def body_ccf(self, grid, body_x, body_y, hidden_by=None):
        """
        CCF of the stellar light covered by one body, and the covered area.

        The CCF is in the same units as the CCF of the whole star (whose
        continuum is 1), so its continuum is the fraction of stellar flux that
        is blocked. Returns (ccf, covered_area); covered_area is in units of
        (stellar radius)^2.
        """
        if grid is None:
            return np.zeros(self.len_zz), 0.0
        brightness, velocity, limbangle, weight = self.covered_cells(grid, body_x, body_y, hidden_by)
        if weight.size == 0:
            return np.zeros(self.len_zz), 0.0

        # Area of the selected cells, and correction (c): rescale to the true
        # visible area at this instant.
        cells_area = np.sum(weight) * grid["area_per_cell"]
        true_area = self.visible_area(body_x, body_y, grid["R"], hidden_by)
        rescale = 1.0 if (true_area is None or cells_area <= 0.0) else true_area / cells_area

        # Each cell contributes  brightness x (its area) / (total stellar flux).
        cell_flux = brightness * weight * grid["area_per_cell"] * rescale / self.star_grid["total_flux"]
        return self.ccf_of_cells(velocity, cell_flux, limbangle, self.star['natural_contrast'], self.star['natural_broadening'], self.star['macroturbulence']), cells_area * rescale

    def body_rvstar(self, grid, body_x, body_y, hidden_by=None):

        """ almost identical to body_ccf except for the last line 
        We can skip the CCF calculation and make the code much faster """

        if grid is None:
            return np.zeros(self.len_zz), 0.0
        brightness, velocity, limbangle, weight = self.covered_cells(grid, body_x, body_y, hidden_by)
        if weight.size == 0:
            return np.zeros(self.len_zz), 0.0

        # Area of the selected cells, and correction (c): rescale to the true
        # visible area at this instant.
        cells_area = np.sum(weight) * grid["area_per_cell"]
        true_area = self.visible_area(body_x, body_y, grid["R"], hidden_by)
        rescale = 1.0 if (true_area is None or cells_area <= 0.0) else true_area / cells_area

        # Each cell contributes  brightness x (its area) / (total stellar flux).
        cell_flux = brightness * weight * grid["area_per_cell"] * rescale / self.star_grid["total_flux"]
        return cell_flux, velocity, limbangle, cells_area * rescale

    # -------------------------------------------------------------------------
    # Orbits: where are the planet and the moon on the sky?
    # -------------------------------------------------------------------------
    def sky_positions_planet_moon(self, times, parameter_values, binary_orbit, star_radius, reference_time):
        """
        Sky positions (x, y in stellar radii) and the 'towards the observer'
        coordinate z of the planet and of the moon at the given times [days].
        z > 0 means the body is in front of the star.
        """
        # Moon around the planet-moon barycentre (PyAstronomy two-body orbit).
        # r1 = planet, r2 = moon, both relative to the barycentre, in metres.
        r1, r2 = binary_orbit.xyzPos((times - parameter_values['em_Tc'] - reference_time) * 86400.0)
        r1 = r1 / (constants.Rsun * 1000.0 * star_radius)        # -> stellar radii
        r2 = r2 / (constants.Rsun * 1000.0 * star_radius)

        # Keplerian orbit around the star (of the barycentre or of the planet).
        true_anomaly, distance = kepler_exo.kepler_compute_trueanomaly_orbitaldistance(
                times,
                parameter_values['a_Rs'],
                parameter_values['Tc']-reference_time,
                parameter_values['P'],
                parameter_values['e'],
                parameter_values['omega'],
                parameter_values['Omega'])
        angle = parameter_values["omega"] * constants.deg2rad + true_anomaly
        inclination = parameter_values["i"] * constants.deg2rad
        x_orbit = -distance * np.cos(angle)
        y_orbit = -distance * np.sin(angle) * np.cos(inclination)
        z_orbit = distance * np.sin(angle) * np.sin(inclination)

        if self.orbital_parameters_of_planet:
            # The planet is on the Keplerian orbit; the moon is placed relative to it.
            xp, yp = x_orbit, y_orbit
            xm, ym = x_orbit + r2[:, 0] - r1[:, 0], y_orbit + r2[:, 1] - r1[:, 1]
        else:
            # The barycentre is on the Keplerian orbit; planet and moon move around it.
            xp, yp = x_orbit + r1[:, 0], y_orbit + r1[:, 1]
            xm, ym = x_orbit + r2[:, 0], y_orbit + r2[:, 1]

        # Rotate by the projected spin-orbit angle lambda.
        lam = parameter_values["lambda"] * constants.deg2rad
        rotate = lambda a, b: (a * np.cos(lam) - b * np.sin(lam), a * np.sin(lam) + b * np.cos(lam))
        xp, yp = rotate(xp, yp)
        xm, ym = rotate(xm, ym)
        return xp, yp, z_orbit, xm, ym, z_orbit

    def sky_positions_planet(self, times, parameter_values, star_radius, reference_time, planet=None):
        """
        Sky positions (x, y in stellar radii) and the 'towards the observer'
        coordinate z of the planet and of the moon at the given times [days].
        z > 0 means the body is in front of the star.
        """
        if planet is not None:
            prepend = planet + '__'
        else:
            prepend = ''

        # Keplerian orbit around the star (of the barycentre or of the planet).
        true_anomaly, distance = kepler_exo.kepler_compute_trueanomaly_orbitaldistance(
                times,
                parameter_values[prepend+'a_Rs'],
                parameter_values[prepend+'Tc']-reference_time,
                parameter_values[prepend+'P'],
                parameter_values[prepend+'e'],
                parameter_values[prepend+'omega'],
                parameter_values[prepend+'Omega'])
        angle = parameter_values[prepend+"omega"] * constants.deg2rad + true_anomaly
        inclination = parameter_values[prepend+"i"] * constants.deg2rad
        x_orbit = -distance * np.cos(angle)
        y_orbit = -distance * np.sin(angle) * np.cos(inclination)
        z_orbit = distance * np.sin(angle) * np.sin(inclination)

        # Rotate by the projected spin-orbit angle lambda.
        lam = parameter_values["lambda"] * constants.deg2rad
        rotate = lambda a, b: (a * np.cos(lam) - b * np.sin(lam), a * np.sin(lam) + b * np.cos(lam))
        x_orbit, y_orbit = rotate(x_orbit, y_orbit)
        return x_orbit, y_orbit, z_orbit



    # -------------------------------------------------------------------------
    # Helper used by the analysis notebooks
    # -------------------------------------------------------------------------
    @staticmethod
    def get_total_stellar_cells(self):
        """Number of cells inside the stellar disc on the reference grid."""
        axis = np.linspace(-1.0, 1.0, self.star_ngrid)
        x, y = np.meshgrid(axis, axis)
        return int(np.sum(np.sqrt(x ** 2 + y ** 2) < 1.0))



    # =============================================================================
    # PHYSICS AND GEOMETRY FUNCTIONS
    # =============================================================================
    @staticmethod
    def circle_overlap_area(r1, r2, d):
        """
        Area of the intersection of two circles with radii r1, r2 whose centres
        are a distance d apart (exact formula).
        """
        if r1 <= 0.0 or r2 <= 0.0 or d >= r1 + r2:
            return 0.0                                  # the circles do not touch
        if d <= abs(r1 - r2):
            return np.pi * min(r1, r2) ** 2             # one circle is inside the other
        # General case: sum of two circular segments.
        angle1 = np.arccos(np.clip((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1), -1.0, 1.0))
        angle2 = np.arccos(np.clip((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2), -1.0, 1.0))
        triangle = (-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)
        return r1 * r1 * angle1 + r2 * r2 * angle2 - 0.5 * np.sqrt(max(triangle, 0.0))

    def visible_area(self, x, y, R, hidden_by=None):
        """
        True area of a body (centre x, y, radius R) that is in front of the star.

        hidden_by = (x_p, y_p, R_p) is used for the moon: the part of the moon that
        is behind/in front of the planet must not be counted twice, so it is
        removed. Returns None only in the rare three-circle case without shapely.
        """
        # Body inside the stellar disc (the star is the unit circle at the origin).
        area = self.circle_overlap_area(1.0, R, np.hypot(x, y))
        if hidden_by is None or area <= 0.0:
            return area

        xp, yp, Rp = hidden_by
        d_body_planet = np.hypot(x - xp, y - yp)
        if d_body_planet >= R + Rp:
            return area                                 # no overlap with the planet
        if np.hypot(x, y) + R <= 1.0:
            # The body is fully on the stellar disc: just remove the lens shared with the planet.
            return area - self.circle_overlap_area(R, Rp, d_body_planet)
        if d_body_planet + R <= Rp:
            return 0.0                                  # body completely hidden by the planet

        # Rare case: overlap with the planet AND on the stellar limb.
        # Use high-resolution polygons (relative error ~1e-6).
        if not self.SHAPELY_AVAILABLE:
            return None
        star = ShapelyPoint(0.0, 0.0).buffer(1.0, quad_segs=2048)
        body = ShapelyPoint(x, y).buffer(R, quad_segs=512)
        planet = ShapelyPoint(xp, yp).buffer(Rp, quad_segs=512)
        return area - body.intersection(star).intersection(planet).area

    @staticmethod
    def same_star(star_a, star_b):
        """True if two star dictionaries contain the same parameters."""
        if set(star_a) != set(star_b):
            return False
        return all(np.array_equal(np.asarray(star_a[k]), np.asarray(star_b[k])) for k in star_a)



    # -------------------------------------------------------------------------
    # The main calculation
    # -------------------------------------------------------------------------

    def compute_rml_exomoon(self, parameter_values, dataset, x0_input=None, multiple_planets=None):

        for key, key_val in self.parameter_values.items():
            if np.isnan(key_val):
                return 0.

        if not self.accepts_multiple_planets:
            self.update_parameter_values(parameter_values)

        if self.use_dataset_rv_offset:
            self._precompute(parameter_values, dataset)

        ld_par = self._limb_darkening_coefficients(parameter_values)
        star = self.star

        if self.has_exomoon:
            R_p, R_m = parameter_values["R_Rs"], parameter_values["rm_R_Rs"]
            planet_grid = self.make_body_grid(self.planet_ngrid, R_p)
            moon_grid = self.make_body_grid(self.moon_ngrid, R_m)

            # Two-body orbit of planet and moon (masses in solar masses for PyAstronomy).
            mass_ratio = max(parameter_values["em_M_Me"] / max(parameter_values["M_Me"], 1e-30), 1e-12)
            total_mass = (parameter_values["em_M_Me"] + parameter_values["M_Me"]) * constants.Mears
            binary_orbit = pyasl.BinaryOrbit(mass_ratio, total_mass, parameter_values["em_P"], Omega=0.0,
                                            w=parameter_values["em_omega"], e=parameter_values["em_e"], i=parameter_values["em_i"])

        elif self.accepts_multiple_planets:
            R_p, R_m = parameter_values[multiple_planets[0] + '__'+'R_Rs'], parameter_values[multiple_planets[1] + '__'+'R_Rs']
            planet_grid = self.make_body_grid(self.planet_ngrid, R_p)
            moon_grid = self.make_body_grid(self.planet_ngrid, R_m)
        else:
            R_p= parameter_values["R_Rs"]
            planet_grid = self.make_body_grid(self.planet_ngrid, R_p)

        if x0_input is None:
            times = dataset.x - dataset.reference_time
            try:
                exptime = dataset.ancillary['exptime']
            except:
                dt = np.diff(np.sort(times)) * 86400.0
                exptime = np.ones_like(times, dtype=np.single) * np.median(dt, dtype=np.single)
        else:
            times = x0_input
            try:
                exptime = np.ones_like(times, dtype=np.single) * np.mean(dataset.ancillary['exptime'], dtype=np.single)
            except:
                dt = np.diff(np.sort(times)) * 86400.0
                exptime = np.ones_like(times, dtype=np.single) * np.median(dt, dtype=np.single)

        n_obs = len(times)
        rv = np.zeros(n_obs)
        lightcurve = np.zeros(n_obs)
        flag = np.ones(n_obs, dtype=np.int16)

        if self.rml_fullmodel:
            ccf_model_out = np.zeros((n_obs, self.len_zz))

        for i, t in enumerate(times):
            # --- Sub-exposure times (odd number, spread over the exposure) ---
            n_sub = max(1, int(exptime[i] / self.time_step))

            if n_sub % 2 == 0:
                n_sub += 1
            half = exptime[i] / 2.0 / 86400.0
            t_sub = np.linspace(t - half, t + half, n_sub)

            if self.has_exomoon:
                xp, yp, zp, xm, ym, zm = self.sky_positions_planet_moon(
                    t_sub, 
                    parameter_values,
                    binary_orbit,
                    star["radius"],
                    dataset.reference_time)
            elif self.accepts_multiple_planets:
                xp, yp, zp = self.sky_positions_planet(
                        t_sub,
                        parameter_values,
                        star["radius"],
                        dataset.reference_time,
                        multiple_planets[0])
                xm, ym, zm = self.sky_positions_planet(
                        t_sub,
                        parameter_values,
                        star["radius"],
                        dataset.reference_time,
                        multiple_planets[1])
            else:
                xp, yp, zp = self.sky_positions_planet(
                        t_sub,
                        parameter_values,
                        star["radius"],
                        dataset.reference_time)
                xm, ym, zm = np.ones(n_sub), np.ones(n_sub), -1.0*np.ones(n_sub)

            rp, rm = np.hypot(xp, yp), np.hypot(xm, ym)

            # --- Sum over the sub-exposures ---
            ccf_planet_sum = np.zeros(self.len_zz)
            ccf_moon_sum = np.zeros(self.len_zz)

            for j in range(n_sub):
                planet_in_front = zp[j] > 0.0 and rp[j] < 1.0 + R_p
                moon_in_front = zm[j] > 0.0 and rm[j] < 1.0 + R_m

                # Planet.
                if planet_in_front:
                    ccf, area = self.body_ccf(planet_grid, xp[j], yp[j])
                    ccf_planet_sum += ccf

                # Moon (without the part overlapping the planet, if the planet is in front too).
                if moon_in_front:
                    hidden_by = (xp[j], yp[j], R_p) if (planet_in_front and R_p > 0) else None
                    ccf, area = self.body_ccf(moon_grid, xm[j], ym[j], hidden_by)
                    ccf_moon_sum += ccf

            # --- Averages over the sub-exposures ---
            ccf_eclipsed_sum = ccf_planet_sum + ccf_moon_sum

            lightcurve[i] = 1.0 - np.max(ccf_eclipsed_sum/n_sub) # broadening non necessario
            if dataset.kind == 'photometry':
                continue

            if self.rml_fullmodel:

                if self.return_improved_model:

                    if self.use_model_ccf: 
                        ccf_observed_sum = n_sub * self.star_grid["ccf_total"] - ccf_eclipsed_sum
                        ccf_observed = self.instrumental_broadening_method(ccf_observed_sum / np.max(ccf_observed_sum), parameter_values["instrumental_broadening"])
                        ccf_model_out[i] = ccf_observed / np.max(ccf_observed)
                    else:
                        """ A master CCF is used for the out-of-transit CCF - not sure if this is relevant anymore
                        It shouldbe avoided when possible """
                        ccf_eclipsed = self.instrumental_broadening_method(ccf_eclipsed_sum / n_sub, parameter_values["instrumental_broadening"])
                        ccf_model_out[i] = (dataset.ancillary['ccf_master'] -  ccf_eclipsed * (1 - lightcurve[i])) / lightcurve[i]

                else:
                    ccf_eclipsed = self.instrumental_broadening_method(ccf_eclipsed_sum / n_sub, parameter_values["instrumental_broadening"])
                    ccf_model_out[i] = ccf_eclipsed / np.max(ccf_eclipsed)

            if self.rml_classic:

                ccf_observed_sum = n_sub * self.star_grid["ccf_total"] - ccf_eclipsed_sum
                ccf_observed = self.instrumental_broadening_method(ccf_observed_sum / np.max(ccf_observed_sum), parameter_values["instrumental_broadening"])

                # --- Radial velocity: centre of the observed CCF minus the out-of-transit centre ---
                try:
                    rv[i] = self.fit_ccf_centre(ccf_observed) - self.star_grid["rv_unperturbed"]
                except Exception:
                    rv[i], flag[i] = 0.0, -1

        
        if dataset.kind == 'photometry':
            return lightcurve

        if self.rml_fullmodel:
            return ccf_model_out

        if self.rml_classic:
            return rv


    def compute_fastccf_lc(self, parameter_values, dataset, x0_input=None, multiple_planets=None):

        for key, key_val in self.parameter_values.items():
            if np.isnan(key_val):
                return 0.

        if not self.accepts_multiple_planets:
            self.update_parameter_values(parameter_values)

        ld_par = self._limb_darkening_coefficients(parameter_values)
        star = self.star

        if self.has_exomoon:
            R_p, R_m = parameter_values["R_Rs"], parameter_values["em_R_Rs"]
            planet_grid = self.make_body_grid(self.planet_ngrid, R_p)
            moon_grid = self.make_body_grid(self.moon_ngrid, R_m)

            # Two-body orbit of planet and moon (masses in solar masses for PyAstronomy).
            mass_ratio = max(parameter_values["em_M_Me"] / max(parameter_values["M_Me"], 1e-30), 1e-12)
            total_mass = (parameter_values["em_M_Me"] + parameter_values["M_Me"]) * constants.Mears
            binary_orbit = pyasl.BinaryOrbit(mass_ratio, total_mass, parameter_values["em_P"], Omega=0.0,
                                            w=parameter_values["em_omega"], e=parameter_values["em_e"], i=parameter_values["em_i"])

        elif self.accepts_multiple_planets:
            R_p, R_m = parameter_values[multiple_planets[0] + '__'+'R_Rs'], parameter_values[multiple_planets[1] + '__'+'R_Rs']
            planet_grid = self.make_body_grid(self.planet_ngrid, R_p)
            moon_grid = self.make_body_grid(self.planet_ngrid, R_m)
        else:
            R_p= parameter_values["R_Rs"]
            planet_grid = self.make_body_grid(self.planet_ngrid, R_p)

        if x0_input is None:
            times = dataset.x - dataset.reference_time
            exptime = dataset.ancillary['exptime']

        else:
            times = x0_input
            exptime = np.ones_like(times, dtype=np.single) * np.mean(dataset.ancillary['exptime'], dtype=np.single)

        n_obs = len(times)
        rv = np.zeros(n_obs)
        lightcurve = np.zeros(n_obs)
        flag = np.ones(n_obs, dtype=np.int16)

        if not self.only_lightcurve:
            if self.has_exomoon or self.accepts_multiple_planets:
                planet_ccf = np.zeros((n_obs, self.len_zz))
                moon_ccf = np.zeros((n_obs, self.len_zz))
            else:
                planet_ccf = np.zeros((n_obs, self.len_zz))

            ccf_model_out = np.zeros((n_obs, self.len_zz))

        for i, t in enumerate(times):
            # --- Sub-exposure times (odd number, spread over the exposure) ---
            n_sub = max(1, int(exptime[i] / self.time_step))

            if n_sub % 2 == 0:
                n_sub += 1
            half = exptime[i] / 2.0 / 86400.0
            t_sub = np.linspace(t - half, t + half, n_sub)

            if self.has_exomoon:
                xp, yp, zp, xm, ym, zm = self.sky_positions_planet_moon(
                    t_sub, 
                    parameter_values,
                    binary_orbit,
                    star["radius"],
                    dataset.reference_time)
            elif self.accepts_multiple_planets:
                xp, yp, zp = self.sky_positions_planet(
                        t_sub,
                        parameter_values,
                        star["radius"],
                        dataset.reference_time,
                        multiple_planets[0])
                xm, ym, zm = self.sky_positions_planet(
                        t_sub,
                        parameter_values,
                        star["radius"],
                        dataset.reference_time,
                        multiple_planets[1])
            else:
                xp, yp, zp = self.sky_positions_planet(
                        t_sub,
                        parameter_values,
                        star["radius"],
                        dataset.reference_time)
                xm, ym, zm = np.ones(n_sub), np.ones(n_sub), -1.0*np.ones(n_sub)

            rp, rm = np.hypot(xp, yp), np.hypot(xm, ym)

            if self.only_lightcurve:
                flux_planet_sum = 0.
                flux_moon_sum = 0.
            elif self.simplified_revolutions:
                planet_rv_star  = 0.
                moon_rv_star    = 0.
                planet_contrast   = 0.
                moon_contrast     = 0.
                planet_sigma  = 0.
                moon_sigma    = 0.
                planet_cell_flux = 0.
                moon_cell_flux   = 0.
            else:
                ccf_planet_sum = np.zeros(self.len_zz)
                ccf_moon_sum = np.zeros(self.len_zz)

            for j in range(n_sub):

                planet_in_front = zp[j] > 0.0 and rp[j] < 1.0 + R_p
                moon_in_front = zm[j] > 0.0 and rm[j] < 1.0 + R_m

                # Planet.
                if planet_in_front:

                    cell_flux, velocity, limbangle, area = self.body_rvstar(planet_grid, xp[j], yp[j])

                    if self.only_lightcurve:
                        flux_planet_sum += cell_flux
                    else:
                        rv_star = velocity + parameter_values['rv_offset']
                        contrast = limbangle * parameter_values['contrast_m'] + parameter_values['contrast_q']
                        sigma = (limbangle * parameter_values['fwhm_m'] + parameter_values['fwhm_q']) / constants.sigma2FWHM

                        if self.simplified_revolutions:
                            planet_rv_star += rv_star / n_sub
                            planet_contrast += contrast / n_sub
                            planet_sigma += sigma / n_sub
                            planet_cell_flux += cell_flux / n_sub
                        else:
                            ccf_planet_sum +=  cell_flux * (1. - contrast*np.exp(-(rv_star - dataset.x1)**2/(2*sigma**2) )) / n_sub

                # Moon (without the part overlapping the planet, if the planet is in front too).
                if moon_in_front:
                    hidden_by = (xp[j], yp[j], R_p) if (planet_in_front and R_p > 0) else None
                    cell_flux, velocity, limbangle, area = self.body_rvstar(moon_grid, xm[j], ym[j], hidden_by)

                    if self.only_lightcurve:
                        flux_moon_sum += cell_flux
                    else:

                        rv_star = velocity + parameter_values['rv_offset']
                        contrast = limbangle * parameter_values['contrast_m'] + parameter_values['contrast_q']
                        sigma = (limbangle * parameter_values['fwhm_m'] + parameter_values['fwhm_q']) / constants.sigma2FWHM

                        if self.simplified_revolutions:
                            moon_rv_star += rv_star / n_sub
                            moon_contrast += contrast / n_sub
                            moon_sigma += sigma / n_sub
                            moon_cell_flux += cell_flux / n_sub
                        else:
                            ccf_moon_sum +=  cell_flux * (1. - contrast*np.exp(-(rv_star - dataset.x1)**2/(2*sigma**2) )) / n_sub

            # --- Averages over the sub-exposures ---
            if self.only_lightcurve:
                lightcurve[i] = 1.0 - (flux_planet_sum + flux_moon_sum)
                continue

            if self.simplified_revolutions:
                ccf_eclipsed_sum = planet_cell_flux * (1. - planet_contrast*np.exp(-(planet_rv_star - dataset.x1)**2/(2*planet_sigma**2) ))
                ccf_moon_sum = moon_cell_flux * (1. - moon_contrast*np.exp(-(moon_rv_star - dataset.x1)**2/(2*moon_sigma**2) ))
            
            ccf_eclipsed_sum = ccf_planet_sum + ccf_moon_sum

            lightcurve[i] = 1.0 - np.max(ccf_eclipsed_sum/n_sub) # broadening non necessario

            if self.return_improved_model:

                if self.use_model_ccf:
                    ccf_observed_sum = self.star_grid["ccf_total"] - ccf_eclipsed_sum
                    ccf_observed = self.instrumental_broadening_method(ccf_observed_sum / np.max(ccf_observed_sum), parameter_values["instrumental_broadening"])
                    ccf_model_out[i] = ccf_observed / np.max(ccf_observed)
                else:
                    """ A master CCF is used for the out-of-transit CCF - not sure if this is relevant anymore
                    It shouldbe avoided when possible """
                    ccf_eclipsed = self.instrumental_broadening_method(ccf_eclipsed_sum / n_sub, parameter_values["instrumental_broadening"])
                    ccf_model_out[i] = (dataset.ancillary['ccf_master'] -  ccf_eclipsed * (1 - lightcurve[i])) / lightcurve[i]

            else:
                ccf_eclipsed = self.instrumental_broadening_method(ccf_eclipsed_sum / n_sub, parameter_values["instrumental_broadening"])
                ccf_model_out[i] = ccf_eclipsed / np.max(ccf_eclipsed)


        if self.only_lightcurve:
            return lightcurve

        return ccf_model_out

