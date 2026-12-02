(cheops_factormodel)=

# CHEOPS factor model

`cheops_factormodel` uses the same diagnostic vectors and coefficients as
[`cheops_detrending`](cheops_detrending.md), but contributes to the
multiplicative normalization component. The resulting diagnostic trend is
multiplied by the dataset-specific `scale_factor`.

## Model definition and requirements

- model name: `cheops_factormodel`
- uses the same CHEOPS diagnostic ancillary input as [`cheops_detrending`](cheops_detrending.md).

The model recognizes `time`, `roll_angle`, `smear`, `deltaT`, `xoff`, `yoff`,
`bg` and `contam` ancillary columns. Optional missing columns contribute zero.

## Model parameters

The default fixed value of `scale_factor` is one; it must be given boundaries
or a prior if it is intended to vary.

The diagnostic and roll-angle coefficients are dataset-specific, as in [`cheops_detrending`](cheops_detrending.md). The chosen time-trend mode adds `dfdt` and, when quadratic, `d2fdt2`.

## Keywords

Model-wide time and roll-angle keywords, with the default value in boldface.

**fit_roll_angle**
* accepted values: **`True`** | `False`
* include roll-angle harmonics through order 3.

**fit_constant_trend**
* accepted values: `True` | **`False`**
* omit `dfdt` and `d2fdt2`.

**fit_linear_trend**
* accepted values: `True` | **`False`**
* include only `dfdt`.

When neither time-trend keyword is enabled, the factor model includes both
`dfdt` and `d2fdt2`. `fit_constant_trend` takes precedence over
`fit_linear_trend`.

## Examples

Start from the additive example, which supplies the photometry, ancillary
diagnostics and transit model.
[CHEOPS visit YAML](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/CHEOPS_detrending/example01_cheops_detrending.yaml)

Set `model: cheops_factormodel` under `models.cheops_detrending`. The label
`cheops_detrending` can stay in `inputs.LCdata_CHEOPS.models` because the
`model` field selects the implementation. To use the factor model as the
sole normalization component, remove `normalization` from the dataset's
model list and remove the corresponding `models.normalization` block.
