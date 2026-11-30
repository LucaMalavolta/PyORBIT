(rossitermclaughlin_fullmodel_multiplanets)=

# Multi-planet Rossiter–McLaughlin Full Model

The Full Model is intended to predict the normalized, disk-integrated CCF
during transits of multiple planets by modelling the stellar CCF and
subtracting the contribution of the occulted surface.

```{warning}
This entry is registered as a placeholder. Dataset preparation can use the
existing RM Revolutions workflow.
```

## Model definition and requirements

- model name: `rossitermclaughlin_fullmodel_multiplanets`
- intended input: the same expanded two-dimensional dataset format used by
  [RM Revolutions](revolutions_preparation.md). Follow the improved
  representation in that guide. Store the normalized observed CCFs in
  `data` and the out-of-transit master CCF in `ccf_master`.

## Model parameters

The class declares no fit parameters yet. The shared surface calculation
provides the intended basis for modelling transit geometry, stellar rotation,
limb darkening and the stellar line profile.

## Keywords

The placeholder exposes no model-specific keywords. The dataset keyword
`dataset_2d: True` selects the expanded CCF dataset format.

## Examples

The [improved RM Revolutions example](https://github.com/LucaMalavolta/RM_revolutions_example/blob/main/revolutions_RM/example02_improved_TESSonly_RevolutionRML.yaml)
shows how to load the normalized CCF dataset with the implemented
single-planet model. See also the [expanded dataset writer](revolutions_preparation.md#5-write-the-expanded-dataset).
