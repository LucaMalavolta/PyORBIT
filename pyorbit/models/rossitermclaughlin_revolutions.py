from pyorbit.subroutines.common import np, OrderedSet
import pyorbit.subroutines.constants as constants
from pyorbit.models.abstract_model import AbstractModel
from pyorbit.models.abstract_transit import AbstractTransit

try:
    import batman
except ImportError:
    batman = None


class RossiterMcLaughlin_Revolutions(AbstractModel, AbstractTransit):
    model_class = 'rossiter_mclaughlin'
    default_common = 'ccf_parameters'
    use_stellar_grid = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        super(AbstractModel, self).__init__(*args, **kwargs)

        self.unitary_model = False
        self.list_pams_common = OrderedSet(['P', 'e', 'omega', 'lambda', 'R_Rs'])
        self.list_pams_dataset = OrderedSet([
            'contrast_m', 'contrast_q', 'fwhm_m', 'fwhm_q', 'rv_offset'
        ])
        self.planet_grid = {}
        self.star_grid = {}

    def initialize_model(self, mc, **kwargs):
        self._prepare_planet_parameters(mc, **kwargs)
        self._prepare_star_parameters(mc, **kwargs)
        self._prepare_limb_darkening_coefficients(mc, **kwargs)

        self.use_improved_model = kwargs.get('use_improved_model', True)
        if self.use_improved_model and batman is None:
            raise ImportError('RM Revolutions requires batman-package when use_improved_model is true.')
        print('RMR improved modelling of data: ', self.use_improved_model)

        if self.limb_darkening_model in ('logarithmic', 'exponential'):
            # Midpoints avoid evaluating the center-to-limb integrand at mu = 0.
            self.mu_integral = self.mu_integral[1:] - self.mu_step / 2.

        self.use_stellar_grid = kwargs.get('use_stellar_grid', False)
        if self.use_stellar_grid:
            self.star_grid = self._initialize_grid(
                kwargs.get('star_ngrid', 51), kwargs.get('time_step', 100)
            )
        else:
            self.planet_grid = self._initialize_grid(
                kwargs.get('planet_ngrid', 21), kwargs.get('time_step', 149)
            )

    @staticmethod
    def _initialize_grid(n_grid, time_step):
        if not np.isfinite(time_step) or time_step <= 0.:
            raise ValueError('RM Revolutions time_step must be a positive number of seconds.')
        axis = np.linspace(-1., 1., n_grid, dtype=np.double)
        x, y = np.meshgrid(axis, axis, indexing='xy')
        return {
            'n_grid': n_grid,
            'time_step': time_step,
            'xc': x,
            'yc': y,
            'inside': x ** 2 + y ** 2 < 1.,
        }

    def _limb_darkening_uniform(self, ld_par, mu):
        return np.ones_like(mu)

    def compute(self, parameter_values, dataset, x0_input=None):
        self.update_parameter_values(parameter_values)
        if any(np.isnan(value) for value in parameter_values.values()):
            return 0.

        bjd, observed_times = self._observing_epochs(dataset, x0_input)
        velocity_axis = self._ccf_on_time_grid(dataset.x1, observed_times, '2nd_axis')
        if bjd.size == 0:
            return np.empty((0, velocity_axis.shape[-1]))

        grid = self.star_grid if self.use_stellar_grid else self.planet_grid
        sample_times, sample_edges = self._exposure_samples(
            bjd, dataset.ancillary['exptime'], grid['time_step'], observed_times=observed_times
        )
        positions = self._projected_positions(parameter_values, dataset.reference_time, sample_times)
        ld_par = self._limb_darkening_coefficients(parameter_values)
        mean_mu, mean_rv = self._occulted_surface(
            parameter_values, ld_par, grid, positions, sample_edges
        )
        local_ccf = self._local_ccf(parameter_values, velocity_axis, mean_mu, mean_rv)

        if self.use_improved_model:
            master = self._ccf_on_time_grid(
                dataset.ancillary['ccf_master'], observed_times, 'ccf_master'
            )
            flux = self._transit_flux(
                parameter_values, dataset.reference_time, ld_par, sample_times, sample_edges
            )[:, np.newaxis]
            return (master - local_ccf * (1. - flux)) / flux

        return local_ccf

    @staticmethod
    def _ccf_on_time_grid(values, observed_times, name):
        values = np.atleast_1d(values)
        if observed_times or values.ndim == 1 or values.shape[0] == 1:
            return values
        if np.all(values == values[0]):
            return values[0]
        raise ValueError(f'{name} must be shared between exposures to evaluate new x0_input times.')

    def _surface_weights(self, parameter_values, ld_par):
        lambda_rad = parameter_values['lambda'] * constants.deg2rad
        cos_lambda, sin_lambda = np.cos(lambda_rad), np.sin(lambda_rad)
        v_sini = parameter_values['v_sini']
        convective_c0 = self.retrieve_convective_c0(ld_par, parameter_values)
        if self.use_differential_rotation:
            beta = (np.pi / 2.) - parameter_values['i_star'] * constants.deg2rad
            sin_beta, cos_beta = np.sin(beta), np.cos(beta)
            alpha = parameter_values['alpha_rotation']

        def evaluate(x, y, mu):
            intensity = self.compute_limb_darkening(ld_par, mu)
            rv = (x * cos_lambda - y * sin_lambda) * v_sini
            if self.use_differential_rotation:
                y_ortho = x * sin_lambda + y * cos_lambda
                y_equator = mu * sin_beta + y_ortho * cos_beta
                rv *= 1. - alpha * y_equator ** 2
            rv += convective_c0 + self.retrieve_convective_rv(mu, parameter_values)
            return np.array([intensity, mu * intensity, rv * intensity])

        return evaluate

    def _occulted_surface(self, parameter_values, ld_par, grid, positions, sample_edges):
        radius = parameter_values['R_Rs']
        weights_at = self._surface_weights(parameter_values, ld_par)
        grid_x = grid['xc'][grid['inside']]
        grid_y = grid['yc'][grid['inside']]
        if self.use_stellar_grid:
            star_mu = np.sqrt(1. - (grid_x ** 2 + grid_y ** 2))
            star_weights = weights_at(grid_x, grid_y, star_mu)
        else:
            grid_x *= radius
            grid_y *= radius

        occulting_positions = self._occulting_positions(positions, sample_edges, radius)
        mean_mu = np.zeros(sample_edges.size - 1)
        mean_rv = np.zeros_like(mean_mu)
        for i, (xp, yp) in enumerate(occulting_positions):
            totals = np.zeros(3)
            for x, y in zip(xp, yp):
                if self.use_stellar_grid:
                    covered = (x - grid_x) ** 2 + (y - grid_y) ** 2 <= radius ** 2
                    weights = star_weights[:, covered]
                else:
                    cell_x = x + grid_x
                    cell_y = y + grid_y
                    r2 = cell_x ** 2 + cell_y ** 2
                    covered = r2 < 1.
                    weights = weights_at(cell_x[covered], cell_y[covered], np.sqrt(1. - r2[covered]))
                totals += np.sum(weights, axis=1)

            intensity, mu_intensity, rv_intensity = totals
            if intensity > 0.:
                mean_mu[i] = mu_intensity / intensity
                mean_rv[i] = rv_intensity / intensity

        return mean_mu, mean_rv

    @staticmethod
    def _local_ccf(parameter_values, velocity_axis, mean_mu, mean_rv):
        center = mean_rv + parameter_values['rv_offset']
        contrast = mean_mu * parameter_values['contrast_m'] + parameter_values['contrast_q']
        contrast[mean_mu == 0.] = 0.
        sigma = (mean_mu * parameter_values['fwhm_m'] + parameter_values['fwhm_q']) / constants.sigma2FWHM
        offset = velocity_axis - center[:, np.newaxis]
        width = 2. * sigma[:, np.newaxis] ** 2
        # The zero-width Gaussian is the pointwise limit at each velocity bin.
        exponent = np.where(offset == 0., 0., np.inf)
        np.divide(offset ** 2, width, out=exponent, where=width > 0.)
        return 1. - contrast[:, np.newaxis] * np.exp(-exponent)

    def _transit_flux(self, parameter_values, reference_time, ld_par, times, sample_edges):
        params = batman.TransitParams()
        params.a = parameter_values['a_Rs']
        params.inc = parameter_values['i']
        params.t0 = parameter_values['Tc'] - reference_time
        params.per = parameter_values['P']
        params.rp = parameter_values['R_Rs']
        params.ecc = parameter_values['e']
        params.w = parameter_values['omega']
        params.limb_dark = (
            'squareroot' if self.limb_darkening_model == 'square-root' else self.limb_darkening_model
        )
        params.u = ld_par[:len(self.ldvars)].tolist()
        lightcurve = batman.TransitModel(params, times).light_curve(params)
        return np.add.reduceat(lightcurve, sample_edges[:-1]) / np.diff(sample_edges)
