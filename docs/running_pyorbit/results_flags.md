(results_flags)=

# `results` flags

(results_parameters)=
## Statistical settings

Set these options in the `parameters` section of the YAML file.

```yaml
parameters:
  compute_rv_like: true
  compute_mgic: true
  rv_lnlike_samplings: 1000
  mgic_samplings: 2000
  print_acf: true
  compute_gelman_rubin: true
  results_cpu_threads: 4
```

- `compute_rv_like` enables the RV log-likelihood conditioned on the other time series in the shared Gaussian process. It defaults to `false`. The `-compute_rv_like` flag enables it for the current run.
- `compute_mgic` defaults to `true` for fits with active RV observations, including RV-only fits. Use `-compute_mgic` or `-no_mgic` to override it for the current run.
- `rv_lnlike_samplings` (aliases `rv_loglike_samplings` and `rv_like_samplings`) and `mgic_samplings` (alias `rv_mgic_samplings`) accept positive integers. PyORBIT draws the largest count specified for the enabled diagnostics, or 5000 samples if no count is set. It draws without replacement, up to the number of available samples. When both diagnostics run, they share the same sample indices and reuse the conditional log-likelihood.
- `print_acf` enables the integrated autocorrelation calculation for emcee and defaults to `true`. Use `plot_acf` under {ref}`plot_parameters` or the `-a` flag to compute and plot it. The `-noacf` flag disables both for the current run.
- `compute_gelman_rubin` reports the Gelman–Rubin diagnostic for emcee and defaults to `false`. Set `plot_traces: true` under {ref}`plot_parameters` or use `-t` to compute it and save the trace plots.
- `results_cpu_threads` sets the number of processes for results calculations. It defaults to `cpu_threads` or one process. `results_mp_method` defaults to `mp_method` if set, otherwise `fork` where available and `spawn` elsewhere.

If your configuration has any of these settings in `plot_parameters`, move them to `parameters`.

### RV outputs

The `lnlike_rv` entry of `dictionaries/sampler_posteriors.p` stores the conditional RV log-likelihood. The experimental RV information criteria count the free parameters of the RV datasets and of the datasets used for conditioning.

The MGIC uses the conditional RV likelihood and the RV Gaussian-process smoother trace from [Barragán (2026)](https://doi.org/10.1093/mnras/stag1054). The explicit parameter count includes free parameters of the RV datasets and any datasets connected to them by a shared Gaussian process. Shared parameters are counted once. Compare scores across fits that use the same RV observations and different combinations of activity indicators. Lower scores are preferred.

The terminal reports the posterior median and percentile interval for MGIC, plus the score at the highest joint log-likelihood. The `mgic_rv` entry of `dictionaries/sampler_posteriors.p` stores the sample indices, the scores, the conditional RV log-likelihoods, `kp`, `ks`, and the best-fit result.

`dictionaries/rv_information_criteria.p` contains the selected sampler parameter vectors in the rows of `theta`. The `parameter_names` list labels the columns and `index` records each row's position in the flattened chain. The arrays `mgic`, `aic`, `aicc`, and `bic` follow the same row order. PyORBIT writes this file whenever MGIC or the conditional RV log-likelihood is available, and reuses the likelihood evaluated for those samples. Unavailable MGIC values and undefined AICc values are stored as `NaN`.

## Planetary masses

`M_min_Me` and `M_min_Mj` give the minimum mass, obtained from the RV mass
function at an inclination of 90 degrees. `M_Me` and `M_Mj` give the true
mass in Earth and Jupiter masses respectively.

When neither inclination nor impact parameter is specified, PyORBIT uses
an isotropic orientation for the mass calculation. It draws one value of
`cos(i)` uniformly in [0, 1) for each posterior sample. Point summaries
such as MAP use the median of this inclination prior (60 degrees). Both
masses are included in the derived summaries and the samples written by
`-wp`.

## Command-line options

```bash

(base) [~]$ pyorbit_results -h

usage: PyORBIT_GetResults.py [-h] [-p [P]] [-w [W]] [-wp [WP]] [-ws [WS]] [-c [C]] [-a [A]] [-ln [LN]] [-t [T]] [-fc [FC]] [-cc [CC]] [-dc [DC]] [-v [V]] [-all_corners [ALL_CORNERS]] [-all [ALL]] [-dfm_corner [DFM_CORNER]]
                             [-getdist_corner [GETDIST_CORNER]] [-noacf [NOACF]] [-compute_rv_like [COMPUTE_RV_LIKE]] [-compute_mgic | -no_mgic]
                             sampler config_file

positional arguments:
  sampler               sampler (emcee or polychord)
  config_file           config file

optional arguments:
  -h, --help            show this help message and exit
  -p [P]                Plot model files
  -w [W]                Write model files
  -wp [WP]              Write samples for orbital parameters
  -ws [WS]              Write all samples
  -c [C]                Save chains plots
  -a [A]                Save ACF plots
  -noacf [NOACF]        Skip ACF, even when all the flags are active
  -ln [LN]              Save ln_prob chain plot
  -t [T]                Compute and save Gelman-Rubin traces
  -fc [FC]              Save full correlation plot - it may be slow!
  -cc [CC]              Save corner plots of common variables
  -dc [DC]              Save individual corner plots of reach dataset
  -v [V]                Write Veusz files for corner plot
  -all_corners [ALL_CORNERS]
                        Do all the corner plots
  -all [ALL]            Active all flags
  -dfm_corner [DFM_CORNER]
                        Use DFM corner script for corner plots
  -getdist_corner [GETDIST_CORNER]
                        Use getdist script for corner plots
  -compute_rv_like [COMPUTE_RV_LIKE]
                        Compute the conditional RV log-likelihood on posterior samples
  -compute_mgic         Compute the RV MGIC on posterior samples
  -no_mgic              Skip the RV MGIC calculation

```

