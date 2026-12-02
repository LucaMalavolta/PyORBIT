(cheops_detrending)=

# Additive CHEOPS detrending

`cheops_detrending` builds an additive correction from CHEOPS diagnostic
vectors. Its coefficients are dataset-specific and are inherited from the
automatically associated `cheops_modelling` common object.

## Model definition and requirements

- model name: `cheops_detrending`
- requires CHEOPS diagnostic ancillary columns; `time` and `roll_angle` must be labelled.

### Ancillary columns

The ancillary file must contain a labelled `time` column and a labelled
`roll_angle` column. The supported diagnostic columns are:

| Column | Terms |
| --- | --- |
| `roll_angle` | sine and cosine harmonics through order 3 |
| `smear` | `dfdsmear` |
| `deltaT` | `ramp` |
| `xoff`, `yoff` | linear, quadratic and cross terms |
| `bg` | `dfdbg` |
| `contam` | `dfdcontam` |

`sinphi` and `cosphi` are derived automatically from `roll_angle` when they
are not already present. Missing optional diagnostics are replaced by zero and
their associated coefficients are fixed to zero.

The CHEOPS example supplies the visit diagnostics separately from the
light curve. The ancillary table starts with this header and these rows.
[CHEOPS ancillary file](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/CHEOPS_detrending/datasets/CHEOPS_anyplanet_PyORBIT_ancillary.dat)

```text
# time flux flux_err xoff yoff bg contam smear deltaT roll_angle
9052.138151  1.000289  0.000259  0.230865  -1.670593  0.015518  0.023160  0.000013  0.669403  194.377112
9052.138846  1.000069  0.000258  0.447083  -1.553406  0.015485  0.023059  0.000012  0.648865  192.682123
```

## Model parameters

The model creates dataset-specific coefficients for the available diagnostics: `dfdbg`, `dfdcontam`, `dfdsmear`, `ramp`, `dfdx`, `dfdy`, `d2fdx2`, `d2fdxdy`, and `d2fdy2`. With roll-angle fitting it also creates sine and cosine coefficients through the third harmonic. `dfdt` and `d2fdt2` are added according to the selected time-trend keywords.

## Keywords

Model-wide keywords, with the default value in boldface.

**fit_roll_angle**
* accepted values: **`True`** | `False`
* include sine/cosine harmonics through the third harmonic.

**fit_linear_trend**
* accepted values: `True` | **`False`**
* include `dfdt`.

**fit_quadratic_trend**
* accepted values: `True` | **`False`**
* include both `dfdt` and `d2fdt2`.

If both time-trend keywords are false, no time term is included. The
quadratic choice takes precedence when both are true.

## Examples

Both configurations use a `batman_transit` model and fit the roll-angle
harmonics for the same CHEOPS visit.
[CHEOPS light curve](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/CHEOPS_detrending/datasets/CHEOPS_anyplanet_PyORBIT.dat) ·
[CHEOPS ancillary file](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/CHEOPS_detrending/datasets/CHEOPS_anyplanet_PyORBIT_ancillary.dat)

### Constant normalization

The first configuration combines additive detrending with a dataset-specific
`local_normalization_factor`.
[Full CHEOPS YAML with constant normalization](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/CHEOPS_detrending/example01_cheops_detrending.yaml)

```yaml
inputs:
  LCdata_CHEOPS:
    file: datasets/CHEOPS_anyplanet_PyORBIT.dat
    kind: photometry
    ancillary: datasets/CHEOPS_anyplanet_PyORBIT_ancillary.dat
    models:
      - lc_model
      - cheops_detrending
      - normalization

models:
  cheops_detrending:
    fit_roll_angle: True
    #fixed:
    #  dfdsinphi: 0.23400000
  lc_model:
    kind: batman_transit
    planets:
      - b
  normalization:
    kind: local_normalization_factor
```

### Quadratic normalization

The second configuration uses a second-order `local_polynomial_trend` as
the multiplicative baseline. The CHEOPS diagnostics still enter through
`cheops_detrending`. Replace the input model list and the corresponding
normalization block as shown in the excerpt.
[Full CHEOPS YAML with quadratic normalization](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/CHEOPS_detrending/example02_cheops_detrending.yaml)

```yaml
inputs:
  LCdata_CHEOPS:
    file: datasets/CHEOPS_anyplanet_PyORBIT.dat
    kind: photometry
    ancillary: datasets/CHEOPS_anyplanet_PyORBIT_ancillary.dat
    models:
      - lc_model
      - cheops_detrending
      - local_polynomial_trend

models:
  local_polynomial_trend:
    normalization_model: True
    order: 2
    boundaries:
        poly_c0: [-2.0, 2.0] # can be restricted
        poly_c1: [-1.0, 1.0]
        poly_c2: [-1.0, 1.0]
```
