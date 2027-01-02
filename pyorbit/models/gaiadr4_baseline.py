from pyorbit.subroutines.common import np, OrderedSet
from pyorbit.models.abstract_model import AbstractModel
import pyorbit.subroutines.constants as constants


class GaiaDR4AstrometricBaseline(AbstractModel):
    model_class = 'gaia_astrometry_baseline'
    time_independent_model = True
    fit_pseudocolour = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        ''' Orbital parameters to be used in the astrometric fit '''
        self.list_pams_common = OrderedSet([
            'parallax', #stellar parallax
            "offset_ra",
            "offset_dec",
            "pm_ra",
            "pm_dec",
        ])

        self.list_pams_dataset = OrderedSet()

        self.scan_angle_column = "scan_angle_deg"
        self.parallax_factor_column = "parallax_factor_al"
        self.scan_angle_sign = 1.0
        self.scan_angle_offset_deg = 0.0
        self.parallax_factor_sign = 1.0

        self.gaia_instrumental = {}

    def print_info(self):
        print("*** model {0:s} parameters:".format(self.model_name))
        self._print_gaia_geometry()
        print()

    def _print_gaia_geometry(self):
        print('    scan_angle_column: {0:s}'.format(self.scan_angle_column))
        print('    parallax_factor_column: {0:s}'.format(self.parallax_factor_column))
        print('    scan_angle_sign: {0:g}'.format(self.scan_angle_sign))
        print('    scan_angle_offset_deg: {0:g}'.format(self.scan_angle_offset_deg))
        print('    parallax_factor_sign: {0:g}'.format(self.parallax_factor_sign))
        if self.fit_pseudocolour:
            print('    fit_pseudocolour: True (colour_factor_al)')

    def initialize_model(self, mc, **kwargs):
        self.reference_time = mc.reference_time
        self.gaia_reference_time = mc.gaia_reference_time

        """Read fixed geometry conventions from the model configuration."""
        self.scan_angle_column = kwargs.get(
            "scan_angle_column", self.scan_angle_column
        )
        self.parallax_factor_column = kwargs.get(
            "parallax_factor_column", self.parallax_factor_column
        )
        self.scan_angle_sign = float(
            kwargs.get("scan_angle_sign", self.scan_angle_sign)
        )
        self.scan_angle_offset_deg = float(
            kwargs.get("scan_angle_offset_deg", self.scan_angle_offset_deg)
        )
        self.parallax_factor_sign = float(
            kwargs.get("parallax_factor_sign", self.parallax_factor_sign)
        )

        self.fit_pseudocolour = kwargs.get("fit_pseudocolour", False)
        if not isinstance(self.fit_pseudocolour, (bool, np.bool_)):
            raise ValueError("fit_pseudocolour must be true or false.")
        if self.fit_pseudocolour:
            self.list_pams_common.add("delta_pseudocolour")
        else:
            self.list_pams_common.discard("delta_pseudocolour")

    def initialize_model_dataset(self, mc, dataset, **kwargs):
        required = (self.scan_angle_column, self.parallax_factor_column)
        if self.fit_pseudocolour:
            required += ("colour_factor_al",)

        names = () if dataset.ancillary is None else (dataset.ancillary.dtype.names or ())
        missing = [name for name in required if name not in names]
        if missing:
            raise ValueError(
                "Missing Gaia AL ancillary column(s): " + ", ".join(missing)
            )

        for name in required:
            values = np.asarray(dataset.ancillary[name], dtype=float)
            if values.shape[0] != dataset.n:
                raise ValueError(
                    f"Ancillary column {name!r} has {values.shape[0]} rows; "
                    f"dataset has {dataset.n}."
                )
            if not np.all(np.isfinite(values)):
                raise ValueError(f"Ancillary column {name!r} contains non-finite values.")

        psi_deg = np.asarray(dataset.ancillary[self.scan_angle_column], dtype=np.double)
        psi = (self.scan_angle_sign * psi_deg + self.scan_angle_offset_deg) * constants.deg2rad

        geometry = {
            "sin_psi": np.sin(psi),
            "cos_psi": np.cos(psi),
            "parallax_factor_al": np.asarray(
                dataset.ancillary[self.parallax_factor_column] * self.parallax_factor_sign,
                dtype=float,
            ),
        }
        if self.fit_pseudocolour:
            geometry["colour_factor_al"] = np.asarray(
                dataset.ancillary["colour_factor_al"], dtype=float
            )
        self.gaia_instrumental[dataset.name_ref] = geometry

    def _project_al(self, parameter_values, dataset, east, north):
        geometry = self.gaia_instrumental[dataset.name_ref]
        along_scan = (
            east * geometry["sin_psi"]
            + north * geometry["cos_psi"]
            + parameter_values["parallax"] * geometry["parallax_factor_al"] * self.parallax_factor_sign
        )
        if "colour_factor_al" in geometry:
            # Subtract the correction to predict the published centroid
            # (Hernández et al. 2026, Eq. D.5).
            along_scan -= geometry["colour_factor_al"] * parameter_values["delta_pseudocolour"]
        return along_scan


    def compute(self, parameter_values, dataset, x0_input=None):
        """Return the single-star prediction in AL, in mas."""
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

        return self._project_al(parameter_values, dataset, east, north)

