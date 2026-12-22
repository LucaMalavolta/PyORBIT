(rossitermclaughlin_revolutions_multiplanets)=

# Multi-planet RM Revolutions

This variant extends the RM Revolutions calculation to CCF time series
affected by two transiting planets.

```{warning}
This variant is experimental. Evaluating a two-planet configuration with
the HD 189733 CCF data raises an `AttributeError` for the uninitialized
`simplified_revolutions` attribute.
```

## Model definition and requirements

- Model name: `rossitermclaughlin_revolutions_multiplanets`
  (alias `rml_revolutions_multiplanets`).
- Requires an expanded two-dimensional CCF dataset with one row per
  exposure and one column per velocity bin. Include the exposure times
  in `exptime`. See [Preparing an RM Revolutions dataset](revolutions_preparation.md).

## Model parameters

Each planet contributes orbital and transit parameters, including `P`,
`e`, `omega`, `lambda` and `R_Rs`. Both planets share the stellar and
instrumental line parameters, including `natural_contrast`,
`natural_broadening`, `macroturbulence` and `instrumental_broadening`.

## Keywords

Set `planets` to the two planet names. The dataset keyword
`dataset_2d: True` selects the expanded CCF dataset format. The inherited
`use_analytical_ccf` option defaults to `False` and selects how the
[unobscured stellar CCF](classic.md#keywords) is computed.

## Examples

[HD 189733 example 06](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/example06_HD189733_rossitermclaughlin_revolutions_improved.yaml)
shows the input format with single-planet RM Revolutions.
