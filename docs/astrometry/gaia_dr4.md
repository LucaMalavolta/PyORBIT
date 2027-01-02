(gaia_dr4_astrometry)=

# Gaia DR4 along-scan models


The Gaia DR4 models predict an along-scan (AL) displacement in milliarcseconds.
They project east and north sky offsets using the scan angle supplied for each
epoch.

:::{admonition} *Thank you*!
:class: tip

Thank you [Domenico Nardiello&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0003-1149-3659), for the improvements described in this page!
:::

```{warning}
Below, you can find important updates regarding the use of the correct **reference time** and **orbital parameters**
```

## Model definition and requirements

| Model | Components | Planets |
| --- | --- | --- |
| `gaiadr4_baseline` | position offsets, proper motion and annual parallax | none |
| `gaiadr4_astrometric_baseline` | alias of `gaiadr4_baseline` | none |
| `gaiadr4_orbit` | stellar reflex orbit | one |
| `gaiadr4_astrometric_orbit` | alias of `gaiadr4_orbit` | one |
| `gaiadr4_full` | baseline, parallax and reflex orbits | one or more |

**Additional useful information** for astrometric fit:

- Astrometric fit will require the stellar mass of the star to work properly. This will become a parameter of the model, and not just a value to be used during the `pyorbit_results` step.

- If you are **not** modelling a transiting planet, you have to force the use of the *orbital inclination* of the planet as a free parameter. Otherwise, the code will keep using the *impact parameter* with unexpected results. Exploring the inclination in the `Cosine` space is a good idea for uniformly sampling the orbital inclination. 

```yaml
  planets:
    b:
      orbit: keplerian
      use_mass: True
      use_inclination: True
```

- Planetary mass is a parameter of the astrometric fit as well. If you are fitting radial velocity data as well, you can either decide to use the RV semiamplitude `K` as the main parameter, and then the mass `M_Me` will be derived using the stellar mass, or the other way around. Using both `K` and `M_Me` as free parameters may produce unexpected results.

- Priors on `parallax`, proper motion in right ascension (`pm_ra`) and declination (`pm_dec`) are not required in the `gaiadr4_baseline` and `gaiadr4_full` models, as these parameters will be fit; however, some broad priors may speed up the global optimisation search.

### Required ancillary columns

[Domenico Nardiello&nbsp;![ORCID iD](/_static/orcid-id.svg){w=18px}](https://orcid.org/0000-0003-1149-3659),
 has gently prepared Python scripts to prepare Gaia DR4 epoch astrometry to the format expected by `PyORBIT`.
You can find the scripts [inside this repository](https://github.com/DNardiello/gaiadr4/) 

```{attention}
`PyORBIT` does not produce (yet) the data to plot the astrometric orbital model. A script will be provided soon in [Domenico Nardiello's repository](https://github.com/DNardiello)
```

Required ancillary columns:

- `scan_angle_deg` for all three model families
- `parallax_factor_al` for `gaiadr4_baseline` and `gaiadr4_full`

For example:

```text
# scan_angle_deg parallax_factor_al
73.42   0.614
164.08 -0.231
28.17   0.845
```

The ancillary columns can be provided as an external file, or together with the main data. Remember that the first six columns are reserved for the standard data input

```text
# time value error jit off sub scan_angle_deg parallax_factor_al transit_index ccd_index used_by_agis_al ccd_proc_flags ipd_error_al calculated_pos_ac
2457039.133819794282 129.113577007750 0.091296918690 0 -1 -1 154.596158760368 0.683531701565 6 1 1 8192 0.058543145657 158.349858309735
2457039.133875995874 129.013868091982 0.076829344034 0 -1 -1 154.596190817534 0.683531701565 6 2 1 0 0.053557947278 158.369761133764
2457039.133932244498 128.961944452078 0.072594784200 0 -1 -1 154.596222945922 0.683531701565 6 3 1 0 0.051469340920 158.368385502504
```


## Model parameters

The baseline parameters are `offset_ra`, `offset_dec` in milliarcseconds,
`pm_ra`, `pm_dec` in milliarcseconds per year, and `parallax` in
milliarcseconds. Orbital models also use stellar mass and the planet's `P`,
`M_Me`, `e`, `i`, `omega`, `Omega` and phase parameterization.

## Keywords

Model-wide keywords, with defaults in boldface. The baseline and full models require a parallax-factor column; all models require a scan-angle column.

**scan_angle_column**
* accepted values: ancillary-column name | **`scan_angle_deg`**
* selects the scan-angle values.

**parallax_factor_column**
* accepted values: ancillary-column name | **`parallax_factor_al`**
* selects the parallax factors for `gaiadr4_baseline` and `gaiadr4_full`.

**scan_angle_sign**
* accepted values: number | **`1.0`**
* sets the sign convention for the scan angle.

**scan_angle_offset_deg**
* accepted values: angle in degrees | **`0.0`**
* adds an offset to the scan angle.

**parallax_factor_sign**
* accepted values: number | **`1.0`**
* sets the parallax-factor sign convention in models that use that column.

### Fitting the Gaia pseudocolour

Set `fit_pseudocolour: true` on a `gaiadr4_baseline` or `gaiadr4_full` model
to fit the stellar parameter `delta_pseudocolour` in inverse micrometres.
With a separate `gaiadr4_baseline` and `gaiadr4_orbit`, set the option on
the baseline model. The default is `false`.

When enabled, each attached dataset must have a finite `colour_factor_al`
for every row. The column can be supplied in the main file header or in
the ancillary file. For the published Gaia AL centroids, the prediction
includes the term `-colour_factor_al * delta_pseudocolour` in mas.
The estimated pseudocolour is
`nu_eff_used_in_astrometry + delta_pseudocolour`.
The reference colour is only needed to report the absolute pseudocolour.
See Eq. (D.5) of [Hernández et al. (2026)](https://arxiv.org/abs/2612.03167).

The default prior is uniform on `[-0.5, 0.5]` in inverse micrometres.
For example, to use a Gaussian prior centred on the Gaia reference colour,
add the prior to the stellar parameters. The standard deviation of
`0.085` in this example is the value used by AGIS.

```yaml
models:
  gaia_solution:
    model: gaiadr4_baseline
    fit_pseudocolour: true

common:
  star:
    star_parameters:
      priors:
        delta_pseudocolour: [Gaussian, 0.0, 0.085]
```

### Reference epochs

The reference epoch for Gaia DR4 astrometric parameters is J2017.5 (see [ESA official webpage](https://www.cosmos.esa.int/web/gaia/dr4)), corresponding to ${\rm JD} = 2 457 936.875 {\rm (TCB)}$ or ${\rm BJD} = 2 457 936.87477064 {\rm (TDB)}$. Prior to **version 12.0.2**, `PyORBIT` used the same reference time for planetary orbital parameters and Gaia DR4 astrometry, as provided in `parameters: Tref`.
If you used `PyORBIT < 12.0.2`, you have to redo the analysis by setting

```yaml
parameters:
  Tref: 2457936.875
```

Starting from version `12.0.2`, the `Tref` parameter has been renamed to `reference_time`, and a new independent parameter `gaia_reference_time: 2457936.87477064` is now automatically set at runtime.

If you decided to remove an offset from your epoch of observations, you have to declare it in the configuration file, so that the correct Gaia reference time can be computed:

```yaml
parameters:
  reference_time: 7950.000
  bjd_offset: 2450000.00
```

Alternatively, you can directly provide the modified Gaia reference time:

```yaml
parameters:
  reference_time: 7950.000
  bjd_offset: 2450000.000
  gaia_reference_time: 7936.87477064
```

Providing the ' gaia_reference_time ' directly will replace the internal shift computed by `PyORBIT` using `bjd_offset`.

`gaia_reference_time` also accepts `Gaia_Tref`, `Gaia_tref`,
`gaia_Tref`, `gaia_tref`, `Gaia_reference_time`,
`Gaia_reference_epoch` and `gaia_reference_epoch`.

In addition to `bjd_offset` and `time_offset`, the offset can be set with
`offset_bjd`, `offset_time`, `tref_offset`, `offset_tref`, `Tref_offset`,
`offset_Tref`, `reference_time_offset`, `offset_reference_time`,
`reference_epoch_offset` or `offset_reference_epoch`.

## Examples

The joint Gaia and radial-velocity fit uses `gaiadr4_full` for the
along-scan data. The excerpt shows the model selection and the orbital
reference epoch used by both datasets.

[Full Gaia and radial-velocity YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/astrometry/gaia4_astro_test03.yaml)

```yaml
inputs:
  gaia4_epoch_astrometry:
    file: ./gaia4_al_pyorbit.dat
    kind: astrometry
    models:
      - gaia_solution
  gaia4_rv:
    file: ./gaia4_rv.dat
    kind: radial_velocity
    models:
      - rv_planets

models:
  rv_planets:
    planets:
      - b
  gaia_solution:
    model: gaiadr4_full
    planets: b
    scan_angle_column: scan_angle_deg
    parallax_factor_column: parallax_factor_al
    scan_angle_sign: 1.0
    scan_angle_offset_deg: 0.0
    parallax_factor_sign: 1.0

parameters:
  reference_time: 2457936.875
```

Alternatively, attach a `gaiadr4_baseline` model and one `gaiadr4_orbit`
model to the same dataset when a separate single-planet orbit component is
preferred.

```{note}
Astrometry alone has the usual 180-degree ambiguity in the ascending node.
Simultaneous radial velocities can select the physically consistent node.
```

[Example 01](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/astrometry/gaia4_astro_test01.yaml)
uses separate baseline and orbital components.
