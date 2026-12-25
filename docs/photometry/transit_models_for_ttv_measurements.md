# Transit models for TTV measurements

The TTV transit models fit independent mid-transit times instead of forcing all
events to follow the same `Tc + N * P` ephemeris.  They keep the usual transit
shape parameters (`R_Rs`, impact parameter or inclination, stellar density or
`a_Rs`, eccentricity parametrization and limb darkening), but replace the single
global conjunction epoch with one fitted `Tc` per observed transit.

These models are the right choice when the measured transit times themselves are
the scientific product.  For ordinary transit fits with one shared
inferior-conjunction epoch, use
[Transit light-curve models](transit_light_curve_models.md).

The examples in the external
[PyORBIT_examples TTV directory](https://github.com/LucaMalavolta/PyORBIT_examples/tree/main/ttv_measurement)
show the same four workflows described below: one file per transit, transit
identifiers in a `subset` column, an external transit-time list, and ancillary
columns carrying the transit identifiers.

## Model definition and requirements

### Shared planet setup

TTV models force the planet to use inferior-conjunction times.  It is still good
practice to state this explicitly in the planet common object:

```yaml
planet_b:
  common: planets
  orbit: circular
  parametrization: Eastman2013
  use_time_inferior_conjunction: True
```

The period `P` is still part of the planet common object.  It provides the
linear ephemeris used to label or initialize transit events, while the observed
mid-times are fitted as independent `Tc` parameters.



### Linear ephemeris from the sampled transit times

Set `use_linear_ephemeris: True` on each planet that should use this option.
It works with all four TTV model families below. At each joint light-curve and
RV likelihood evaluation, PyORBIT fits `Tc + N * P` to that planet's sampled
mid-transit times. The transit model uses the derived period for the transit
shape and the individual mid-times for the transit centers. The Keplerian RV
component for that planet uses both derived values.

Use orbital cycle numbers as the transit IDs, preserving gaps for missing
transits. The reference `Tc` is the ephemeris at cycle zero. PyORBIT needs at
least two distinct observed IDs per enabled planet. Each ID has equal weight
in the straight-line fit. If there are multiple independently fitted times
for an ID, PyORBIT averages them first. A shared fitted time is counted once.

For `_subset`, `_ancillary` and `_tclist`, the existing transit IDs supply
the cycle numbers. For one file per transit, put `id_transit` under the input
dataset:

```yaml
inputs:
  LCdata_transit00:
    file: individual_transits/lc_transit00.dat
    kind: photometry
    models: lc_model
    id_transit: 0

common:
  planets:
    b:
      orbit: keplerian
      use_linear_ephemeris: True
```

If one input contains individual-transit models for multiple planets, use an
ID mapping such as `id_transit: {b: 0, c: 3}`. The example above shows one
of the required transit datasets. Add the RV dataset and refer to the same
planet name in the `radial_velocities` model.

With the flag enabled, remove any `fixed.P` and `fixed.Tc` from the planet
definition. Optional `boundaries.P` and `boundaries.Tc` constrain the derived
values. Check that the `Tc` limits refer to cycle zero in the same time system
as the data. The existing per-transit timing boundaries and priors still
apply. `pyorbit_results` exports the derived `P` and `Tc` from the stored
samples. The flag defaults to `False`, and the one-file-per-transit models
only require `id_transit` when it is enabled.

The [joint two-planet photometry and RV example](https://github.com/LucaMalavolta/PyORBIT_examples/tree/main/ttv_measurement#joint-photometry-and-radial-velocities-with-two-planets)
includes the YAML for both planets, tracked synthetic observations, and
commands to run the fit and inspect the derived ephemerides with
`pyorbit_results`.

### Model families

| Workflow | Batman model | PyTransit model | Transit-time parameters |
| --- | --- | --- | --- |
| One dataset per transit | `batman_transit_ttv` | `pytransit_transit_ttv` | one dataset-level `Tc` for each dataset |
| Transit IDs from `subset` | `batman_transit_ttv_subset` | `pytransit_transit_ttv_subset` | `Tc_0`, `Tc_1`, ... from the dataset subsets |
| External transit-time list | `batman_transit_ttv_tclist` | `pytransit_transit_ttv_tclist` | `Tc_N` for events selected from the list |
| Transit IDs from ancillary columns | `batman_transit_ttv_ancillary` | `pytransit_transit_ttv_ancillary` | `Tc_N` from the selected ancillary flag |

The aliases `subset_batman_transit_ttv`, `subset_pytransit_transit_ttv`,
`tclist_batman_transit_ttv`, `tclist_pytransit_transit_ttv`,
`ancillary_batman_transit_ttv` and `ancillary_pytransit_transit_ttv` are also
accepted.

### Choosing the workflow

Use the one-dataset-per-transit models for small, already segmented light-curve
sets.  Use `_subset` when a standard PyORBIT `subset` column already identifies
the transit event.  Use `_tclist` when the event windows are easier to maintain
outside the light-curve files, especially for multi-planet systems.  Use
`_ancillary` when the transit IDs are already part of the data table or when
different planets require different event labels in the same file.

## Model parameters

The planet common object supplies the period `P` and the usual transit-shape parameters: `R_Rs`, impact parameter or inclination, stellar density or `a_Rs`, eccentricity parametrization, and limb darkening. Each observed event receives an independently fitted `Tc`; its name and scope depend on the selected model family, as shown above.

## Keywords

Model-wide keywords and planet options:

**planets**
* accepted values: list of planet names
* selects the planets included in the transit model.

**limb_darkening**
* accepted values: limb-darkening common-object name
* selects the law used for the model light curve.

**Tc_boundaries**, **Tc_bounds**, **Tc_priors**
* accepted values: bounds or prior definitions
* override the defaults assigned to fitted transit times.

**use_shared_ttv**
* accepted values: `True` | **`False`**
* shares a fitted transit time across datasets when enabled; otherwise the parameters are local to each dataset/model instance.

**minimum_number_of_observations**
* accepted values: integer
* skips listed transit windows with too few data points in `_tclist` models.

**TTV_Tc_list**, **TTV_Tc_flag**
* accepted values: transit-time list path or ancillary-column name, respectively
* select the event list for `_tclist` models or the transit-ID column for `_ancillary` models in the planet common object.

## Examples

### Shared transit times across datasets

```yaml
lc_model:
  model: batman_transit_ttv_tclist
  planets: [b]
  limb_darkening: ld_quadratic
  use_shared_ttv: True
```



This is especially useful for simultaneous multi-instrument observations and for
multi-planet configurations where each planet has its own transit-time list.

For a complete example with shared times across two datasets, see the
[Batman YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model007_tclist.yaml) and [PyTransit YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model007_tclist.yaml).

### One dataset per transit

Use `batman_transit_ttv` or `pytransit_transit_ttv` when each input file contains
one transit event.  This is the most explicit layout: every dataset gets its own
dataset-level `Tc`.

```yaml
inputs:
  LCdata_transit00:
    file: individual_transits/lc_transit00.dat
    kind: photometry
    models:
      - lc_model

  LCdata_transit01:
    file: individual_transits/lc_transit01.dat
    kind: photometry
    models:
      - lc_model

lc_model:
  model: batman_transit_ttv
  planets: [b]
  limb_darkening: ld_quadratic
```

Use this form when the light curves are already split by transit and no extra
transit identifier column is needed.

Complete configurations with one light-curve file per transit are available for
[Batman YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model001_individual_transits.yaml) and [PyTransit YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model001_individual_transits.yaml).

### TTVs from dataset subsets

Use the `_subset` models when one file contains many transits and the dataset
has a `subset` column identifying the event.  The example data in
`PyORBIT_examples/ttv_measurement/subset_transits` use a header like:

```text
# time flux flux_error jitter offset subset
```

Each non-negative subset value identifies a fitted transit time.  For example,
subset `0` maps to `Tc_0`, subset `1` maps to `Tc_1`, and so on.

```yaml
inputs:
  LCdata_inst0:
    file: subset_transits/lc_inst0.dat
    kind: photometry
    models:
      - lc_model_inst0

lc_model_inst0:
  model: pytransit_transit_ttv_subset
  planets: [b]
  limb_darkening: ld_quadratic
  use_shared_ttv: True
```

This layout is convenient when different instruments observe the same sequence
of transits and the fitted `Tc_N` values must be common to all of them.

| Example configuration | Batman | PyTransit |
| --- | --- | --- |
| One dataset | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model002_subset_transits.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model002_subset_transits.yaml) |
| Two datasets with independent times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model003_subset_transits.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model003_subset_transits.yaml) |
| Two datasets with shared times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model004_subset_transits.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model004_subset_transits.yaml) |

### TTVs from an external transit-time list

The Batman and PyTransit `_tclist` models read a whitespace-separated file
with three numeric columns. Each data row describes one expected transit.

| Column | Contents |
| --- | --- |
| `transit_id` | Integer identifying the event within the planet's list. ID `0` maps to the fitted parameter `Tc_0`. |
| `transit_time` | Expected mid-transit time in the same units and time reference as the light curve's time column. |
| `transit_window` | Full width of the search window, in the same units as `transit_time`. A width of `0.5` days selects observations within `0.25` days of the expected time. |

```text
# transit_id transit_time transit_window
0 2.170000 0.50000
1 6.329151 0.50000
```

The first column must contain the integer transit ID. A planet label such as
`b` in that column is read as `NaN` and causes
`ValueError: cannot convert float NaN to integer`. Associate the list with the
planet by setting `TTV_Tc_list` in its entry under `common.planets`.

```yaml
common:
  planets:
    b:
      orbit: circular
      parametrization: Eastman2013
      use_time_inferior_conjunction: True
      TTV_Tc_list: tclist_transits/WASP47_simulated_planetb_tclist.dat

models:
  lc_model:
    model: batman_transit_ttv_tclist
    planets: [b]
    minimum_number_of_observations: 20
    use_shared_ttv: False
```

The model searches the dataset around each listed transit window and creates a
fitted `Tc_N` parameter for the events with enough data points.  Increase
`minimum_number_of_observations` to skip poorly covered windows.

| Example configuration | Batman | PyTransit |
| --- | --- | --- |
| One planet, one dataset | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model005_tclist.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model005_tclist.yaml) |
| One planet, two datasets with independent times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model006_tclist.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model006_tclist.yaml) |
| One planet, two datasets with shared times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model007_tclist.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model007_tclist.yaml) |

For a multi-planet TTV fit, give each planet its own transit-time file and
include both planet names in the model's `planets` list.

```yaml
common:
  planets:
    b:
      TTV_Tc_list: twoplanets_transits/WASP47_simulated_planetb_tclist.dat
    c:
      TTV_Tc_list: twoplanets_transits/WASP47_simulated_planetc_tclist.dat

models:
  lc_model:
    model: batman_transit_ttv_tclist
    planets: [b, c]
    use_shared_ttv: True
```

| Example configuration | Batman | PyTransit |
| --- | --- | --- |
| Two planets, one dataset | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_batman_model011_tclist.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_pytransit_model011_tclist.yaml) |
| Two planets, two datasets with independent times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_batman_model012_tclist.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_pytransit_model012_tclist.yaml) |
| Two planets, two datasets with shared times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_batman_model013_tclist.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_pytransit_model013_tclist.yaml) |

### TTVs from ancillary transit flags

Use the `_ancillary` models when the input file already includes one column that
labels the transit number for each planet.  The two-planet examples use columns
like:

```text
# time flux flux_error jitter offset subset id_transit_b id_transit_c
```

Connect the planet to the correct ancillary column with `TTV_Tc_flag`:

```yaml
planet_b:
  common: planets
  orbit: circular
  parametrization: Eastman2013
  use_time_inferior_conjunction: True
  TTV_Tc_flag: id_transit_b

lc_model:
  model: pytransit_transit_ttv_ancillary
  planets: [b]
  limb_darkening: ld_quadratic
  use_shared_ttv: False
```

Rows with a negative flag are ignored; non-negative identifiers are mapped to
the corresponding `Tc_N` parameter.

| Example configuration | Batman | PyTransit |
| --- | --- | --- |
| One planet, one dataset | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model008_ancillary.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model008_ancillary.yaml) |
| One planet, two datasets with independent times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model009_ancillary.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model009_ancillary.yaml) |
| One planet, two datasets with shared times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_batman_model010_ancillary.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_measurement_pytransit_model010_ancillary.yaml) |
| Two planets, one dataset | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_batman_model014_ancillary.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_pytransit_model014_ancillary.yaml) |
| Two planets, two datasets with independent times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_batman_model015_ancillary.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_pytransit_model015_ancillary.yaml) |
| Two planets, two datasets with shared times | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_batman_model016_ancillary.yaml) | [YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/ttv_measurement/ttv_twoplanets_pytransit_model016_ancillary.yaml) |
