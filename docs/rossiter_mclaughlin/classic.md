(rossitermclaughlin_classic)=

# Rossiter–McLaughlin model

The model computes the radial-velocity anomaly during a single planet's
transit. It integrates the out-of-transit stellar cross-correlation function
(CCF) on a reference stellar grid. A smaller grid follows the planet and
integrates the part of the CCF blocked during each exposure. The anomaly is
the difference between the Gaussian-fit centres of the in-transit and
out-of-transit CCFs, i.e., the model is zero outside the transit window. The {ref}`two-planet variant <rossitermclaughlin_classic_multiplanets>`
handles overlapping planetary silhouettes.

:::{admonition} *Thank you*!
:class: tip

Thank you [Virginia Bettio&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0009-0009-7126-0268) and [Giacomo Mantovan&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0002-6871-6131), for the improvements described in this page!
:::

## Model definition and requirements

- model name: `rossitermclaughlin` (alias `rossitermclaughlin_classic`)
- requires `lmfit`, `PyAstronomy`, one planet, stellar and limb-darkening
  common objects, and a spectrograph common object.
- use a one-dimensional `RV` dataset in m/s with an `exptime` column in
  seconds. Include it in the RV file header or supply it in a separate
  ancillary file. The internal CCF velocity grid is in km/s.

Add a separate [planetary RV model](../radial_velocities/planetary_signals.md)
to the same dataset when fitting the star's orbital motion.

(rossitermclaughlin_classic_multiplanets)=
### Multi-planet variant for overlapping transits

Use `rossitermclaughlin_classic_multiplanets` (alias
`rossitermclaughlin_multiplanets`) with `planets: [b, c]` for two planets
defined in `common.planets`. The model follows a grid centred on each planet
and counts any part of the stellar disk covered by both planets only once
at each time sample.

Each planet has its own orbit and transit geometry. Both planets share the
stellar surface, limb darkening and spectrograph. The requirements and other
keywords are the same as for the single-planet model.

## Model parameters

| Parameter | Meaning |
| --- | --- |
| `P`, `Tc`, `e`, `omega` | Orbital period, time of inferior conjunction, eccentricity and argument of periastron. PyORBIT derives the physical values for the selected orbital parametrization. |
| `R_Rs`, `a_Rs`, `i`, `lambda` | Radius ratio, scaled semimajor axis, inclination and sky-projected spin–orbit angle. PyORBIT can derive `a_Rs` from stellar density and `i` from the impact parameter `b`. |
| `v_sini`, `radius`, `mass` | Stellar projected rotation in km/s, radius and mass. |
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

**use_analytical_ccf**
* accepted values: `True` | **`False`**
* computes the out-of-transit stellar CCF with the same disc integration as
  [spectral_rotation](spectral_rotation.md). The model still integrates
  the occulted CCF on the planet-centred grid and applies instrumental
  broadening to the resulting profile.

## Examples

The HD 189733 configuration combines TESS photometry, orbital RVs and two
HARPS transit nights. This excerpt shows one HARPS night, whose RV file
includes an `exptime` column in seconds. The `rv_planets` component models
the orbital RV and `rossiter_mclaughlin` models the transit anomaly.
[Full HD 189733 Classic RM YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/example01_HD189733_rossitermclaughlin_standard.yaml) ·
[HARPS RV data for 2007-07-19](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/datasets/RVfile_2007-07-19_PyORBIT.dat)

```yaml
inputs:
  RVfile_2007-07-19:
    file: ./datasets/RVfile_2007-07-19_PyORBIT.dat
    kind: radial_velocities
    models:
      - rv_planets
      - rossiter_mclaughlin

common:
  star:
    limb_darkening_HARPS:
      model: ld_quadratic
      priors:
        ld_c1: ['Gaussian', 0.57, 0.02]
        ld_c2: ['Gaussian', 0.14, 0.03]
  spectrograph_HARPS:
    model: spectrograph
    rv_min: -20.0
    rv_max: 20.0
    rv_step: 0.50
    priors:
      instrumental_broadening: ['Gaussian', 1.108, 0.01] #Espresso: 0.91, 0.01
      measured_ccf_width: ['Gaussian', 7.73, 0.05]

models:
  rv_planets:
    planets:
      - b
  rossiter_mclaughlin:
    model: rossitermclaughlin
    spectrograph: spectrograph_HARPS
    limb_darkening: limb_darkening_HARPS
    planets:
      - b
    star_ngrid: 101
    planet_ngrid: 11
    time_step: 49
```

### Joint fit of an out-of-transit CCF and in-transit RVs

Example 08 uses `use_analytical_ccf: True` for the RM component. The
`spectral_rotation` component fits the out-of-transit CCF, and both
components use the same stellar, limb-darkening and spectrograph objects.

[Full HD 189733 joint CCF and analytical RM YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/example08_HD189733_joint_ccf_rm_analytical.yaml)

### Multi-planet configuration

The HD 189733 example adds a second transiting body, `c`, with a fixed
period and time of inferior conjunction. Both bodies contribute to the RM
component, and `rv_planets` models the orbital RV from `b`.
[Full HD 189733 multi-planet Classic RM YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/example11_HD189733_rossitermclaughlin_multiplanets_legacy.yaml)

```yaml
common:
  planets:
    c:
      orbit: circular
      parametrization: Eastman2013_Tcent
      fixed:
        P: 4.0000
        b: 0.0
        lambda: 0.0
        Tc: 2454341.527666
      spaces:
        P: Linear

models:
  rossiter_mclaughlin:
    model: rossitermclaughlin_multiplanets
    spectrograph: spectrograph_HARPS
    limb_darkening: limb_darkening_HARPS
    planets:
      - b
      - c
    star_ngrid: 101
    planet_ngrid: 11
    time_step: 49
```
