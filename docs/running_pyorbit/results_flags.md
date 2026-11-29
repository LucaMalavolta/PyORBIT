(results_flags)=

# `results` flags

`pyorbit_results sampler configuration_file.yaml` computes the RV MGIC whenever the fit has active RV observations, including fits with RV data alone. Use `-no_mgic` to skip the calculation. Compare scores across fits that use the same RV observations and different combinations of activity indicators. Lower scores are preferred.

Use `-compute_rv_like` to evaluate the RV log-likelihood conditioned on the other time series in the shared GP. Each diagnostic defaults to up to 5000 posterior draws. Set `mgic_samplings` or `rv_lnlike_samplings` in {ref}`plot_parameters` to change the respective sample count. When both diagnostics are enabled, they share one subset capped by the smaller setting and reuse the conditional log-likelihood for each draw.

```bash

(base) [~]$ pyorbit_results -h

usage: PyORBIT_GetResults.py [-h] [-p [P]] [-w [W]] [-wp [WP]] [-ws [WS]] [-c [C]] [-ln [LN]] [-t [T]] [-fc [FC]] [-cc [CC]] [-dc [DC]] [-v [V]] [-all_corners [ALL_CORNERS]] [-all [ALL]] [-dfm_corner [DFM_CORNER]]
                             [-getdist_corner [GETDIST_CORNER]] [-compute_rv_like [COMPUTE_RV_LIKE]] [-compute_mgic | -no_mgic]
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
  -compute_mgic         Compute the RV MGIC on posterior samples (default)
  -no_mgic              Skip the RV MGIC calculation

```

