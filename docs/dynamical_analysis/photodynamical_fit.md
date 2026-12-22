(photodynamical_fit)=

# Photodynamical fit

A photodynamical fit uses the transit light curves and radial velocities
to constrain the orbits of interacting planets. TRADES integrates the
orbits and predicts the times, durations and geometry of the transits.
`pytransit_dynamical` uses those predictions to evaluate each light curve.

:::{admonition} *Thank you*!
:class: tip

Thank you [Luca Borsato&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0003-0066-9268) and [Pietro Leonardi&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0001-6026-9202), for the improvements described in this page!
:::


## Model definition and requirements

Before proceeding, install TRADES and PyTransit in the PyORBIT environment.
[TRADES setup](pyorbit_trades_integration.md) ·
[PyTransit models](../photometry/transit_light_curve_models.md)


## Model parameters

Planetary parameters involved in the dynamical modelling are the same as in the [TTV and RV fit](TTV_and_RV_fit.md). For the transiting planets, it is possible (and strongly suggested) to use the *impact parameter* instead of the inclination.

## Keywords

Both configurations specify `orbit: dynamical` under `common.planets`.
They sample the scaled mass `Me_Ms`, the impact parameter `b`, and the
planet-to-star radius ratio `R_Rs`. They use the same reference epoch,
`parameters.reference_time: 0.0`, in the time coordinates of the example datasets.

The second configuration sets `use_time_inferior_conjunction: True` on
the planet. See [TTV and RV fit](TTV_and_RV_fit.md#keywords) for the shared
TRADES settings.

## Examples

### Datasets and models

Both examples assign a `pytransit_dynamical` model to each planet's light
curve. The two models share the quadratic limb-darkening object. The
`rv_planets` model uses the same dynamical orbits to predict radial
velocities from both planets. The following excerpt shows both sections.
[Mean-longitude YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/example02_RV_Phot_meanlong_dynamical.yaml)

```yaml
inputs:
  LCdata_planet_b:
    file: datasets_mod02/b_lc_all.dat
    kind: photometry
    models:
      - lc_model_planet_b
  LCdata_planet_c:
    file: datasets_mod02/c_lc_all.dat
    kind: photometry
    models:
      - lc_model_planet_c
  RVdata:
    file: datasets_mod02/obsRV_PyORBIT.dat
    kind: radial_velocity
    models:
      - rv_planets
    boundaries:
      jitter: [0.00, 20.0]

models:
  lc_model_planet_b:
    model: pytransit_dynamical
    limb_darkening: limb_darkening
    planets:
      - b
  lc_model_planet_c:
    model: pytransit_dynamical
    limb_darkening: limb_darkening
    planets:
      - c
  rv_planets:
    planets:
      - b
      - c
```

[Planet b light curve](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/datasets_mod02/b_lc_all.dat) ·
[Planet c light curve](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/datasets_mod02/c_lc_all.dat) ·
[Radial velocities](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/datasets_mod02/obsRV_PyORBIT.dat)

### Mean longitude at the reference epoch

PyORBIT samples `mean_long` at `reference_time` with the planet settings below.
[Full RV and photometry YAML using mean longitude](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/example02_RV_Phot_meanlong_dynamical.yaml)

```yaml
common:
  planets:
    b:
      use_scaled_mass: True
      #use_inclination: True
      orbit: dynamical
      parametrization: Eastman2013
      boundaries:
        P: [16.8, 17.3]
        R_Rs: [0.05, 0.15]
        Me_Ms: [0.1, 300.0]
        e: [0., 0.25]
        b: [0., 1.]
      spaces:
        P: Linear
        Me_Ms: Linear
      fixed:
        Omega: 180.000
```

### Time of inferior conjunction

The second configuration sets `use_time_inferior_conjunction: True`
and gives bounds on `Tc` for each planet. PyORBIT samples this orbital
phase parameter and converts it to mean longitude for the integration.
TRADES then predicts the sequence of transit times.
[Full RV and photometry YAML using Tc](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/example03_RV_Phot_Tc_dynamical.yaml)

```yaml
common:
  planets:
    b:
      use_scaled_mass: True
      use_time_inferior_conjunction: True
      #use_inclination: True
      orbit: dynamical
      parametrization: Eastman2013
      boundaries:
        P: [16.8, 17.3]
        R_Rs: [0.05, 0.15]
        Me_Ms: [0.1, 300.0]
        e: [0., 0.25]
        b: [0., 1.]
        Tc: [8.75, 8.85]
      spaces:
        P: Linear
        Me_Ms: Linear
      fixed:
        Omega: 180.000
```
