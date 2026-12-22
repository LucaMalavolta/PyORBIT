(rossitermclaughlin_fullmodel_multiplanets)=

# Multi-planet Rossiter–McLaughlin Full Model

The Full Model is intended to predict the normalized, disk-integrated CCF
during transits of multiple planets by modelling the stellar CCF and
subtracting the contribution of the occulted surface.

```{warning}
This variant is experimental. Initializing a two-planet configuration
raises `KeyError: 'exomoon'` because the current implementation selects the
exomoon model class.
```

## Model definition and requirements

- Model name: `rossitermclaughlin_fullmodel_multiplanets`
  (alias `rml_fullmodel_multiplanets`).
- Intended input: normalized observed CCFs in the expanded
  two-dimensional dataset format. See
  [Preparing an RM Revolutions dataset](revolutions_preparation.md) for the
  data layout.

## Model parameters

The implementation declares `P`, `e`, `omega`, `lambda` and `R_Rs` for
the transit geometry. It uses `natural_contrast`, `natural_broadening`,
`macroturbulence` and `instrumental_broadening` for the stellar and
instrumental line profile.

## Keywords

The dataset keyword `dataset_2d: True` selects the expanded CCF dataset
format. The inherited `use_analytical_ccf` option defaults to `False`.
It selects how the [unobscured stellar CCF](classic.md#keywords) is
computed.

## Examples

[HD 189733 example 06](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/example06_HD189733_rossitermclaughlin_revolutions_improved.yaml)
shows how to declare a normalized CCF time series for single-planet RM
Revolutions. It provides an example of the input format.
