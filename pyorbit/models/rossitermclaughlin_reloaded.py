from pyorbit.subroutines.common import np, OrderedSet
import pyorbit.subroutines.constants as constants
from pyorbit.models.abstract_model import AbstractModel
from pyorbit.models.abstract_transit import AbstractTransit


class RossiterMcLaughlin_Reloaded(AbstractModel, AbstractTransit):
    model_class = 'rossiter_mclaughlin'
    use_stellar_grid = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        super(AbstractModel, self).__init__(*args, **kwargs)

        self.unitary_model = False
        self.list_pams_common = OrderedSet(['P', 'e', 'omega', 'lambda', 'R_Rs'])
        self.star_grid = {}
        self.planet_grid = {}

    def __setstate__(self, state):
        """Restore the grid selection from checkpoints saved before the option was renamed."""
        if 'use_faster' in state:
            state.setdefault('use_stellar_grid', state.pop('use_faster'))
        self.__dict__.update(state)

    def initialize_model(self, mc, **kwargs):
        self._prepare_planet_parameters(mc, **kwargs)
        self._prepare_star_parameters(mc, **kwargs)
        self._prepare_limb_darkening_coefficients(mc, **kwargs)

        self.use_stellar_grid = kwargs.get(
            'use_stellar_grid', kwargs.get('use_faster', type(self).use_stellar_grid)
        )
        if self.use_stellar_grid:
            self.star_grid = self._initialize_grid(
                kwargs.get('star_ngrid', 51), kwargs.get('time_step', 145)
            )
            inside = self.star_grid['inside']
            mu = np.zeros_like(self.star_grid['rc'])
            mu[inside] = np.sqrt(1. - self.star_grid['rc'][inside] ** 2)
            self.star_grid['mu'] = mu
        else:
            self.planet_grid = self._initialize_grid(
                kwargs.get('planet_ngrid', 21), kwargs.get('time_step', 149)
            )

    @staticmethod
    def _initialize_grid(n_grid, time_step):
        if not np.isfinite(time_step) or time_step <= 0.:
            raise ValueError('RM Reloaded time_step must be a positive number of seconds.')
        xx = np.linspace(-1., 1., n_grid, dtype=np.double)
        xc, yc = np.meshgrid(xx, xx, indexing='xy')
        rc = np.sqrt(xc ** 2 + yc ** 2)
        return {
            'n_grid': n_grid,
            'half_grid': int((n_grid - 1) / 2),
            'time_step': time_step,
            'xx': xx,
            'xc': xc,
            'yc': yc,
            'rc': rc,
            'inside': rc < 1.,
            'outside': rc >= 1.,
        }

    def _limb_darkening_uniform(self, ld_par, mu):
        return np.ones_like(mu)

    def compute(self, parameter_values, dataset, x0_input=None):
        self.update_parameter_values(parameter_values)
        if any(np.isnan(value) for value in parameter_values.values()):
            return 0.

        bjd, observed_times = self._observing_epochs(dataset, x0_input)
        mean_vstar = np.zeros(bjd.size)
        if not bjd.size:
            return mean_vstar

        grid = self.star_grid if self.use_stellar_grid else self.planet_grid
        sample_times, sample_edges = self._exposure_samples(
            bjd, dataset.ancillary['exptime'], grid['time_step'], observed_times=observed_times
        )
        positions = self._projected_positions(parameter_values, dataset.reference_time, sample_times)
        occulting_positions = self._occulting_positions(positions, sample_edges, parameter_values['R_Rs'])
        ld_par = self._limb_darkening_coefficients(parameter_values)
        convective_c0 = self.retrieve_convective_c0(ld_par, parameter_values)

        if self.use_stellar_grid:
            self._integrate_star_grid(parameter_values, ld_par, convective_c0, occulting_positions, mean_vstar)
        else:
            self._integrate_planet_grid(parameter_values, ld_par, convective_c0, occulting_positions, mean_vstar)
        return mean_vstar

    def _integrate_planet_grid(self, parameter_values, ld_par, convective_c0, positions, mean_vstar):
        grid = self.planet_grid
        radius = parameter_values['R_Rs']
        grid_x = grid['xc'][grid['inside']] * radius
        grid_y = grid['yc'][grid['inside']] * radius
        lambda_rad = parameter_values['lambda'] * constants.deg2rad
        cos_lambda, sin_lambda = np.cos(lambda_rad), np.sin(lambda_rad)
        if self.use_differential_rotation:
            beta = (np.pi / 2.) - parameter_values['i_star'] * constants.deg2rad
            sin_beta, cos_beta = np.sin(beta), np.cos(beta)

        for i_obs, (xp, yp) in enumerate(positions):
            intensity_sum = 0.
            velocity_intensity_sum = 0.
            for planet_x, planet_y in zip(xp, yp):
                x = grid_x + planet_x
                y = grid_y + planet_y
                r2 = x ** 2 + y ** 2
                inside = r2 < 1.
                x, y = x[inside], y[inside]
                mu = np.sqrt(1. - r2[inside])
                intensity = self.compute_limb_darkening(ld_par, mu)

                x_ortho = x * cos_lambda - y * sin_lambda
                rv = x_ortho * parameter_values['v_sini']
                if self.use_differential_rotation:
                    y_ortho = x * sin_lambda + y * cos_lambda
                    y_equator = mu * sin_beta + y_ortho * cos_beta
                    rv *= 1. - parameter_values['alpha_rotation'] * y_equator ** 2

                rv += convective_c0 + self.retrieve_convective_rv(mu, parameter_values)
                velocity_intensity_sum += np.sum(rv * intensity)
                intensity_sum += np.sum(intensity)

            if intensity_sum > 0.:
                mean_vstar[i_obs] = velocity_intensity_sum / intensity_sum

    def _integrate_star_grid(self, parameter_values, ld_par, convective_c0, positions, mean_vstar):
        grid = self.star_grid
        inside = grid['inside']
        grid_x = grid['xc'][inside]
        grid_y = grid['yc'][inside]
        radius_squared = parameter_values['R_Rs'] ** 2
        mu = grid['mu'][inside]
        intensity = self.compute_limb_darkening(ld_par, mu)

        lambda_rad = parameter_values['lambda'] * constants.deg2rad
        cos_lambda, sin_lambda = np.cos(lambda_rad), np.sin(lambda_rad)
        x_ortho = grid_x * cos_lambda - grid_y * sin_lambda
        rv = x_ortho * parameter_values['v_sini']
        if self.use_differential_rotation:
            beta = (np.pi / 2.) - parameter_values['i_star'] * constants.deg2rad
            y_ortho = grid_x * sin_lambda + grid_y * cos_lambda
            y_equator = mu * np.sin(beta) + y_ortho * np.cos(beta)
            rv *= 1. - parameter_values['alpha_rotation'] * y_equator ** 2

        rv += convective_c0 + self.retrieve_convective_rv(mu, parameter_values)
        velocity_intensity = intensity * rv

        for i_obs, (xp, yp) in enumerate(positions):
            intensity_sum = 0.
            velocity_intensity_sum = 0.
            for planet_x, planet_y in zip(xp, yp):
                distance_squared = (planet_x - grid_x) ** 2 + (planet_y - grid_y) ** 2
                occulted = distance_squared <= radius_squared
                intensity_sum += np.sum(intensity[occulted])
                velocity_intensity_sum += np.sum(velocity_intensity[occulted])

            if intensity_sum > 0.:
                mean_vstar[i_obs] = velocity_intensity_sum / intensity_sum
