(TTV_and_RV_fit)=

# TTV and RV fit

The example fits transit timing variations (TTVs) for two interacting
planets together with a radial-velocity (RV) time series.

```{note}
PyORBIT and TRADES predict the time of inferior conjunction $T_c$.
For eccentric orbits it can differ from the centre of the transit.
This guide uses **transit time** for $T_c$.
```

## Model definition and requirements

- requires the [TRADES integration](pyorbit_trades_integration.md) and planet
  objects with `orbit: dynamical`. Declare `transit_time` and `RV` datasets
  for the same planetary system.

### Preparing the datasets

The dataset must be prepared following the instructions in <project:../prepare_datasets.md#times-of-inferior-conjunction-transit-time> for the TTV files, and <project:../prepare_datasets.md#how-to-properly-format-a-dataset> for the RV files.

Keep in mind the following facts when preparing the dataset files:
- The code will assume that the transit time measurements included in a file belong to the same planet, so you cannot mix $T_c$ measurements of different planets within the same file.
- You cannot include in the same file two $T_c$ measurements referring to the same transits, e.g. from two different instruments.

Each dataset will have its corresponding jitter parameter. To use the same jitter parameter across different datasets, use the `common_jitter` model.

## Model parameters

### The planet model

For independent Keplerian RV fits, each planet's mass and orbital inclination enter through the RV semi-amplitude. Dynamical modelling needs
the planet-to-star mass ratios to compute gravitational interactions and
the relative orbital orientations to capture their effects. The main
orbital parameters are listed below.

| Name        | Symbol | Parameter | Unit     |
| :---        | :-- | :----     | :---     |
| P      | $P$ | Orbital period of the planet                      | days     |
| mean_long | $L_0$ | Mean longitude of the orbit at $T_{\rm ref}$  | degrees |
| e      | $e$ | eccentricity of the orbit | adimensional |
| omega  | $\omega_p$ | argument of periastron of the *planet*  | degrees |
| `M_Me` | $M_{\rm p}$ | planet mass in Earth masses | $M_\oplus$ |
| `Me_Ms` | | planet mass in Earth masses divided by stellar mass in solar masses | dimensionless |
| i | $i$ | orbital inclination with respect to the plane of the sky | degrees |
| Omega  | $\Omega$ | longitude of the ascending node | degrees |

A transit light curve alone is symmetric about $i=90^{\circ}$. Dynamical
interactions can distinguish between different mutual inclinations. For
example, $i_b=87^{\circ}$ and $i_c=93^{\circ}$ can produce the same transit
shapes as $i_b=i_c=87^{\circ}$, with different dynamical signatures. If you
fix the reference planet's inclination below $90^{\circ}$, allow the other
inclinations to span both sides of $90^{\circ}$ when fitting mutual
inclinations. With impact parameters, the equivalent is to allow both signs
of $b$ for those planets.

Fix one planet's longitude of the ascending node $\Omega$ to define the
reference direction. Fit the other nodes as needed to model mutual inclinations.

## Keywords

Set the following keywords on each object under `common.planets`.

**orbit**
* accepted value for this fit: `dynamical`
* computes the planets' orbital motion and transit times with TRADES.

**use_mass**
* accepted values: `True` | **`False`**
* set to `True` to use `M_Me` for the planet mass.

**use_scaled_mass**
* accepted values: `True` | **`False`**
* set to `True` to sample the scaled mass `Me_Ms`, as in the example below.

**use_inclination**
* accepted values: `True` | **`False`**
* set to `True` to use orbital inclination `i` directly.

## Examples

The dataset section assigns a transit-time series to each planet and an
RV series to `rv_planets`. In `models.Tc_model.models`, `ttv_b` and `ttv_c`
map their corresponding datasets to planets `b` and `c`.
[Full RV and TTV YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/example01_RV_TTV_dynamical.yaml)

```yaml
inputs:
  TCdata_b:
    file: datasets_mod01/NB2_observations_PyORBIT.dat
    kind: transit_time
    models: ttv_b
  TCdata_c:
    file: datasets_mod01/NB3_observations_PyORBIT.dat
    kind: transit_time
    models: ttv_c
  RVdata:
    file: datasets_mod01/obsRV_PyORBIT.dat
    kind: radial_velocity
    models: rv_planets
    boundaries:
      jitter: [0.00, 20.0]

models:
  Tc_model:
    kind: transit_times
    planets:
      - b
      - c
    models:
      ttv_b: b
      ttv_c: c
  rv_planets:
    planets:
      - b
      - c
```

[Planet b transit times](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/datasets_mod01/NB2_observations_PyORBIT.dat) ·
[Planet c transit times](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/datasets_mod01/NB3_observations_PyORBIT.dat) ·
[Radial velocities](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/photodynamical_analysis/datasets_mod01/obsRV_PyORBIT.dat)

Both planet definitions use `orbit: dynamical` and sample `Me_Ms`.
This configuration fixes the inclinations, radius ratios and ascending nodes.
The excerpt shows the settings for planet `b`.

```yaml
common:
  planets:
    b:
      use_scaled_mass: True
      use_inclination: True
      orbit: dynamical
      parametrization: Eastman2013
      boundaries:
        P: [16.8, 17.3]
        Me_Ms: [0.1, 300.0]
        e: [0., 0.25]
        i: [80., 100.]
      spaces:
        P: Linear
        Me_Ms: Linear
      fixed:
        Omega: 180.000
        R_Rs: 0.09490842
        i: 88.554
```

To fit the transit photometry directly, see the
[photodynamical fit](photodynamical_fit.md).
