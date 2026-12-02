(cheops_detrending_models)=

# CHEOPS detrending

These models use the diagnostic vectors distributed with CHEOPS light curves
to describe instrumental systematics. Both models can include roll-angle
harmonics, centroid-position terms, background, contamination, smear, ramp and
time trends. They differ in how their result enters the complete light-curve
model.

The two configurations use the same CHEOPS visit and additive detrending.
They pair it with either a constant or a quadratic normalization.
[CHEOPS examples and datasets](https://github.com/LucaMalavolta/PyORBIT_examples/tree/main/CHEOPS_detrending)

```{toctree}
:maxdepth: 1
cheops_detrending/cheops_detrending
cheops_detrending/cheops_factormodel
```
