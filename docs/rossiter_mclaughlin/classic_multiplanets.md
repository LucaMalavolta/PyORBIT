(rossitermclaughlin_classic_multiplanets)=

# Multi-planet Classic Rossiter–McLaughlin model

This variant of the [Classic RM model](classic.md) takes two transiting
planets. The calculation follows one grid per planet
and accounts for overlap between their silhouettes so that the same area of
the stellar disk is counted once.

## Model definition and requirements

- model name: `rossitermclaughlin_classic_multiplanets` (alias
  `rossitermclaughlin_multiplanets`)
- input: a one-dimensional `RV` dataset in m/s, with an `exptime` column
  in seconds as for the [Classic RM model](classic.md).
- common objects: two planets, stellar parameters, limb darkening,
  and a spectrograph.

## Model parameters

The class declares the same orbital, line-profile and broadening parameters
as the [Classic RM model](classic.md#model-parameters). Each planet has its
own orbital and transit geometry. The stellar surface, limb darkening and
spectrograph are shared.

## Keywords

Select two planets with `planets: [b, c]`, where both labels
refer to `common.planets`. The [Classic RM keywords](classic.md#keywords)
describe the shared grid, exposure and common-object settings.

## Examples

The TOI-837 configuration illustrates the two-planet setup with the alias
`rossitermclaughlin_multiplanets`. It fixes both orbital periods to
`8.3249059` days. The standard likelihood rejects periods within 2.5%
of each other before it evaluates the model.
[TOI-837 multi-planet Classic RM configuration](https://github.com/LucaMalavolta/PyORBIT_examples/blob/main/rossiter_mclaughlin/example02_simplified_TOI837_RML_multiplanets.yaml)
