(rossitermclaughlin_classic)=

# Classic Rossiter–McLaughlin model

The model computes the radial-velocity anomaly during a single planet's
transit. It integrates the out-of-transit stellar cross-correlation function
(CCF) on a reference stellar grid. A smaller grid follows the planet and
integrates the part of the CCF blocked during each exposure. The anomaly is
the difference between the Gaussian-fit centres of the in-transit and
out-of-transit CCFs.

## Model definition and requirements

- model name: `rossitermclaughlin_classic` (alias `rossitermclaughlin`)
- requires `lmfit`, `PyAstronomy`, one planet, stellar and limb-darkening
  common objects, and a spectrograph common object.
- use a one-dimensional `RV` dataset in m/s with an `exptime` column in
  seconds. Include it in the RV file header or supply it in a separate
  ancillary file. The internal CCF velocity grid is in km/s.

Add a separate [planetary RV model](../radial_velocities/planetary_signals.md)
to the same dataset when fitting the star's orbital motion.

## Model parameters

| Parameter | Meaning |
| --- | --- |
| `P`, `Tc`, `e`, `omega` | Orbital period, time of inferior conjunction, eccentricity and argument of periastron. PyORBIT derives the physical values for the selected orbital parametrization. |
| `R_Rs`, `a_Rs`, `i`, `lambda` | Radius ratio, scaled semimajor axis, inclination and sky-projected spin–orbit angle. PyORBIT can derive `a_Rs` from stellar density and `i` from the impact parameter `b`. |
| `v_sini`, `radius`, `mass` | Stellar projected rotation in km/s, radius and mass. In the example, PyORBIT derives `mass` from the fitted radius and density. |
| `alpha_rotation`, `i_star` | Differential-rotation coefficient and stellar spin inclination in degrees when differential rotation is enabled. |
| `convective_c1`, `convective_c2`, `convective_c3` | Convective velocity polynomial coefficients up to the selected order. |
| Limb-darkening coefficients | Coefficients of the selected [stellar intensity law](../common_objects/limb_darkening.md). The example uses a quadratic law. |
| `natural_contrast`, `natural_broadening` | Intrinsic CCF depth and Gaussian FWHM in km/s from `star_parameters`. |
| `line_contrast`, `line_broadening` | Instrument-specific depth and Gaussian FWHM in km/s used when the spectrograph sets `use_stellar_lines: False`. |
| `instrumental_broadening` | Gaussian width (standard deviation) of the instrumental profile in km/s. |

## Keywords

Model-wide keywords, with the default value in boldface.

**planets**
* accepted values: a list containing one planet name
* selects the planet defined in `common.planets`.

**star_parameters**
* accepted values: stellar common-object name | **`star_parameters`**
* selects the stellar parameters.

**limb_darkening**
* accepted values: limb-darkening common-object name | **`limb_darkening`**
* selects the intensity law and coefficients for the spectroscopic passband.

**spectrograph**
* accepted values: spectrograph common-object name | **`spectrograph`**
* selects the CCF grid and instrumental profile. The model keywords
  `rv_min`, `rv_max` and `rv_step` override the corresponding spectrograph
  settings when supplied.

**star_ngrid**
* accepted values: integer | **`101`**
* sets the number of grid points per axis for the reference stellar disk.

**planet_ngrid**
* accepted values: integer | **`21`**
* sets the number of cells per axis on the grid centred on the planet. Even
  values are rounded up to the next odd integer.

**edge_subsamples**, **edge_limb_cells**, **cell_quad**
* default values: **`64`**, **`4`**, **`4`**, respectively
* control sub-cell sampling at occultation edges, the extent of the
  refined region near the stellar limb, and the quadrature order per axis
  for whole cells.

**time_step**
* accepted values: positive number in seconds | **`49`**
* controls the time sampling within each exposure. The exposure durations
  come from the ancillary `exptime` column.

**use_differential_rotation**
* accepted values: `True` | **`False`**
* enables differential rotation of the stellar surface.

**convective_order**
* accepted values: **`0`** | `1` | `2` | `3`
* selects the order of the convective velocity polynomial. By default,
  the model uses the value from its `star_parameters` common object.

## Examples

This configuration fits a single transit. The ancillary file must contain
one row per RV measurement in the same order, with a header that includes
`exptime`. Set `Tref` and the `Tc` bounds in the same time system as the RV
epochs.

```yaml
output: rm_classic_example

inputs:
  RV_transit:
    file: datasets/RV_transit.dat
    ancillary: datasets/RV_transit_ancillary.dat
    kind: radial_velocity
    models: [rm_classic]

common:
  planets:
    b:
      orbit: circular
      parametrization: Eastman2013_Tcent
      boundaries:
        P: [2.0, 3.0]
        Tc: [59000.0, 59001.0]
        R_Rs: [0.05, 0.2]
        lambda: [-180.0, 180.0]
      fixed:
        b: 0.3
  star:
    star_parameters:
      use_stellar_radius: True
      priors:
        radius: ['Gaussian', 1.0, 0.05]
        density: ['Gaussian', 1.0, 0.1]
      boundaries:
        radius: [0.7, 1.3]
        density: [0.5, 1.5]
        v_sini: [1.0, 20.0]
    limb_darkening_RV:
      type: ld_quadratic
      fixed:
        ld_c1: 0.4
        ld_c2: 0.2
  spectrograph:
    model: spectrograph
    rv_min: -20.0
    rv_max: 20.0
    rv_step: 0.25
    fixed:
      instrumental_broadening: 1.108

models:
  rm_classic:
    model: rossitermclaughlin_classic
    planets: [b]
    limb_darkening: limb_darkening_RV
    spectrograph: spectrograph
    planet_ngrid: 21
    time_step: 49

parameters:
  Tref: 59000.5

solver: {}
```

The TOI-837 configuration uses the alias `rossitermclaughlin` with the
exposure times stored in the ESPRESSO RV file.
[TOI-837 Classic RM configuration](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/example01_simplified_TOI837_RML.yaml)
