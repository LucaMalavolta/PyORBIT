(plot_parameters)=

# Plot parameters

Starting with version `11.2.3`, it is possible to provide additional plotting parameters to speed up the plot model calculation when running `pyorbit_results`.

Set plotting options in `plot_parameters`. If this section is absent or empty, PyORBIT reads plotting options from `parameters`. Explicit {ref}`results_flags` override the corresponding YAML switches for the current run. For diagnostics and results calculations, see {ref}`results_parameters`.

```{code} yaml
parameters:
  reference_time: 2456000.00
  cpu_threads: 128
  safe_reload: False
plot_parameters:
  low_ram_plot: True
  plot_split_threshold: 1000
  ...
```

The default keyword (i.e., the value used by `PyORBIT` if not provided in the `yaml` configuration file) is highlighted in boldface.



## Which plots to generate

Use YAML booleans for the plot switches.

- `plot_models` generates model plots. Use {ref}`model_step_size` to set the time spacing of the model curves.
- `plot_chains`, `plot_lnprob_chain`, `plot_acf` and `plot_traces` generate emcee chain, log-probability, autocorrelation and Gelman–Rubin plots, respectively. Enabling an autocorrelation or Gelman–Rubin plot runs the calculation it needs.
- `full_correlation`, `common_corner` and `dataset_corner` generate corner plots for the full fit, common parameters and individual datasets, respectively.
- `dynesty_default_plots` generates Dynesty's built-in plots.
- `P_versus_lnprob` plots orbital period against log probability. It defaults to `true` for nested samplers and `false` for emcee. The other switches default to `false`.

```yaml
plot_parameters:
  plot_models: true
  plot_chains: true
  plot_traces: false
  save_pdf: true
```

Existing configurations can still use `chains`, `lnprob_chain` and `traces`. If both names for the same option appear in the same section, the `plot_` name takes precedence.

**save_pdf**
* accepted values: `True` | **`False`** 
* If `True`, files are saved to PDF instead of PNG format.

**font_label**
* accepted values: any integer | **9**
* Default font size for the majority of the plots
Plots have been generated with matplotlib using `figure.figsize=(9,9)` and the Arial font family. Some codes may override these settings. 

**correlation_plot**
* accepted values: **`pygtc`** | `corner` | `getdist`
* Default code to compute the corner plot, among [pygtc](https://pygtc.readthedocs.io/en/latest/), [corner](https://corner.readthedocs.io/en/latest/), [getdist](https://getdist.readthedocs.io/en/latest/).

**force_full_correlation_plot**
* accepted values: `True` | **`False`**
* When the model has more than 30 parameters, the full correlation plot is not generated anymore as the crowding would render it useless. Set this flag to `True` to disable this behaviour.


(model_step_size)=
## Plot step size

Set `model_step_size` under `plot_parameters` to control the time interval between model evaluations on the plotting grid. Supply a mapping with positive numbers in **minutes**.

```yaml
plot_parameters:
  plot_models: true
  model_step_size:
    photometry: 2
    radial_velocity: 15
    activity: 30
    HARPS: 5
  use_shared_axis_for_rv: false
```

Use `photometry`, `radial_velocity`, and `activity` to set steps by dataset type. For a specific dataset, use its exact name as listed under `inputs`. In this example, `HARPS` uses 5 minutes and other RV datasets use 15 minutes. A dataset-specific entry takes precedence over the type entry. RV datasets fall back to `activity` when `radial_velocity` is absent.

For outputs evaluated at the observed times, the observation times set the spacing.

### Shared time grids

The shared grid uses the smallest step among the non-photometric datasets evaluated on a plotting grid. Use the switches below to apply each RV or activity dataset's own step.

- `use_shared_axis_for_rv` defaults to `true`. Set it to `false` to give each RV dataset its own time grid, as in the example above.
- `use_shared_axis_for_activity` defaults to `true`. Set it to `false` to give each activity dataset its own time grid.

### Automatic step size

When no step is configured for a dataset, PyORBIT uses half the smallest positive interval between observations as a candidate, or 5 minutes if no positive interval exists. The reference period is the longest orbital period in the median solution, with a lower limit of 2 days. For this calculation, the dataset span has a lower limit of 0.1 days.

- For photometry, PyORBIT uses 5 minutes when the dataset span exceeds three reference periods. Otherwise, it uses the candidate from the observation times.
- For other datasets evaluated on a plotting grid, PyORBIT uses the smallest of that candidate, one twentieth of the reference period, and the dataset span divided by ten times the number of observations.

## GP regression 

Computing the model with denser sampling than the original data can be computationally expensive for datasets with a large temporal baseline, as the computational time can increase with the cube of the covariance matrix size. These options should reduce runtime and RAM usage.

```{tip}
If you get a *segmentation fault* error or the code stops abruptly while generating plots, you most likely exceeded the maximum RAM usage.
 ```


**plot_split_threshold** 
* accepted values: any integer | **10000** 
* The calculation of models involving the covariance matrix (e.g., GP regression) will be split into smaller chunks of $N=$`plot_split_threshold` data points. Helpful to speed up the calculation of GP regression for large datasets or multivariate GP analysis.


**low_ram_plot** 
* accepted values: `True` | **`False`** 
* If `True`, the `plot_split_threshold` is further enforced for larger datasets.

**compute_gp_variance**
* accepted values: `True` | **`False`** 
* If `True`, the variance of the GP regression is computed together with the model.


**progress_bar**
* accepted values: **`True`** | `False`
* It will show a progress bar when computing the model using a split threshold. **Note**_ the progress bar is not entirely accurate, so it may not reach 100% even for a successful job.
