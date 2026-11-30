(rossitermclaughlin_revolutions_multiplanets)=

# Multi-planet RM Revolutions

This variant is intended to extend [RM Revolutions](revolutions.md) to CCF
time series affected by more than one transiting planet.

```{warning}
This entry is registered as a placeholder. Use
[`rossitermclaughlin_revolutions`](revolutions.md) for a single-planet CCF
fit.
```

## Model definition and requirements

- model name: `rossitermclaughlin_revolutions_multiplanets`
- intended input: an expanded two-dimensional CCF dataset with one row per
  exposure and one column per velocity bin. See
  [Preparing an RM Revolutions dataset](revolutions_preparation.md).

## Model parameters

The multi-planet class declares no fit parameters yet. The orbital, stellar
and local line-profile parameters of the implemented single-planet model are
described in [RM Revolutions](revolutions.md#model-parameters).

## Keywords

The placeholder exposes no model-specific keywords. The dataset keyword
`dataset_2d: True` selects the expanded CCF dataset format.

## Examples

See the single-planet [RM Revolutions YAML example](revolutions.md#examples)
for the dataset declaration and the model settings supported today.
