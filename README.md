# PyORBIT 12 fast

> **An unofficial, speed-focused fork of [PyORBIT](https://github.com/LucaMalavolta/PyORBIT) 12.0.1
> by Luca Malavolta.** It uses the same models and configuration files and gives the same results,
> several times faster. For the reference code, documentation and support, go to the upstream project.
> The original PyORBIT README follows below the line.

## In short

- **What it is:** PyORBIT 12.0.1 with a compiled likelihood (numba), all walkers evaluated in one
  batched call, and faster, restartable dynesty and Nautilus drivers.
- **How much faster:** full fits run 4.7–6.0× faster with emcee and dynesty on 8 CPU cores, up to
  5.8× faster with Nautilus, and 55–60× faster for an emcee fit with a tinygp GP on a GPU.
- **Same answers:** every run checks the compiled likelihood against PyORBIT's own Python code
  before using it, and falls back to the Python code for anything unsupported or different.
  Benchmark fits agree with unmodified PyORBIT 12 within sampling noise.
- **Drop-in:** existing configuration files run unchanged. The speed-ups for nested samplers are
  opt-in. A few upstream bugs are fixed, and those fixes change behaviour (listed in [FAST.md](FAST.md)).
- **Details:** [FAST.md](FAST.md) has every change, option, test, benchmark and known limitation.

## Where it comes from

- **Upstream:** [LucaMalavolta/PyORBIT](https://github.com/LucaMalavolta/PyORBIT), version 12.0.1,
  commit `7b943b4`, under the MIT licence (unchanged, copyright Luca Malavolta). The full upstream
  history is kept here, so the changes of this fork are exactly the commits after `7b943b4`.
  One later upstream commit (`c3d6cc2`, a Rossiter–McLaughlin model) is not merged yet.
- **Predecessor:** *PyORBIT-fast*, our optimised copy of PyORBIT 11. PyORBIT 12 rewrote most of the
  code, so the changes that had proven useful there were re-implemented and re-tested for
  PyORBIT 12, not patched in.
- **Authors:** changes by [jinglinzhao](https://github.com/jinglinzhao), written with the help of
  Claude Code (Anthropic's AI coding assistant), as the commit trailers record. Each change was
  checked against unmodified PyORBIT 12 by the scripts in `tests_fast/` and by full-length
  benchmark fits.
- **Citing:** this fork adds speed and fixes, not new science. If you use it, cite PyORBIT as upstream
  asks: [Malavolta et al. (2016)](https://ui.adsabs.harvard.edu/abs/2016A%26A...588A.118M/abstract)
  and [Malavolta et al. (2018)](https://ui.adsabs.harvard.edu/abs/2018AJ....155..107M/abstract).

## What changed

| Area | Change | Default |
|---|---|---|
| Likelihood | `pyorbit/fast/`: one numba kernel computes the log-prior and log-likelihood of RV Keplerian models with offsets, jitters and the multidimensional S+LEAF GP. It is built and validated at the start of every run; unsupported models keep the Python code. | on (`PYORBIT_FAST=0` turns it off) |
| emcee, PyDE | All walkers of a step are evaluated in one multi-threaded call instead of a pool of processes. The autocorrelation report of each save runs on worker processes. The run has exactly `nsteps` steps. New `moves` option. | on |
| dynesty | Compiled likelihood in the workers; the prior transform is prepared once; one pool for both runs; checkpoints every 900 s; restart of either run with the call limit kept. Options `queue_mult` and `pin_workers`; `slices`, `walks`, `bootstrap`, `enlarge` and related settings are passed on to dynesty. | as upstream, except checkpointing |
| Nautilus | Compiled likelihood in batches; atomic checkpoints; clean stop on SIGUSR2/SIGTERM/SIGINT; `seed`; other nautilus settings passed on; Gaussian priors on log-sampled parameters (upstream stops). Optional `fast_bounds`, `fast_trainer`, `speculate`. | speed-ups off |
| tinygp | The GP term of all walkers is computed in one batched JAX call (emcee and PyDE). | automatic with `gpu: true` |
| Results | `pyorbit_results nautilus` runs to the end (it crashes in 12.0.1); Gelman–Rubin trace in one pass; the last point of chunked GP predictions is no longer dropped. | on |
| Small fixes | `starts:` values of e and omega are converted correctly. | on |

## Measured speed

Same configuration files, same hardware (8 cores of an Intel Xeon E5-2650 v4 node, Nautilus on
5 cores), simulated RV and activity-indicator data:

| Fit | PyORBIT 12.0.1 | This fork | Speed-up |
|---|---|---|---|
| emcee, 2 planets + S+LEAF GP, 200,000 steps | 6.91 h | 1.30 h | 5.3× |
| emcee, 3 planets + S+LEAF GP, 200,000 steps | 7.45 h | 1.38 h | 5.4× |
| dynesty, 2 planets + S+LEAF GP (both runs) | 8.23 h | 1.38 h | 6.0× |
| dynesty, 3 planets + S+LEAF GP (both runs) | 11.10 h | 2.34 h | 4.7× (5.4× per call) |
| Nautilus, 2 planets + S+LEAF GP, same seed | 2.33 h | 1.22 h / 1.05 h / 0.40 h | 1.9× / 2.2× / 5.8× |
| emcee, 2 planets + tinygp GP, one V100 GPU | 92.6 h | 1.5–1.7 h | 55–60× |

The three Nautilus numbers are default settings, `fast_bounds`, and `fast_bounds` with the float32
trainer. With the same seed, the first two give a run identical to unmodified PyORBIT 12's.

## How to use it

With a working PyORBIT 12 environment active:

```bash
git clone https://github.com/jinglinzhao/PyORBIT_v12-fast.git
source PyORBIT_v12-fast/activate.sh
pyorbit_run emcee your_config.yaml
```

`activate.sh` puts this tree first on `PYTHONPATH` and its `bin/` wrappers first on `PATH`. Nothing
in the environment is changed; open a new shell to go back. Tested with Python 3.14, numba 0.68.1,
dynesty 3.2.0, nautilus-sampler 1.0.6, spleaf 2.1.20, emcee 3.1.6, jax 0.12.1 and tinygp 0.3.1.

## Things to improve

- **More models in the compiled path.** Today it covers RV Keplerians with the S+LEAF multidimensional
  GP. Photometry and transits, other GP kernels, dynamical models and mass-parametrised RV models
  still use the Python code.
- **Nautilus' own work.** With the likelihood compiled, most of a Nautilus run is spent building its
  bounds, and Nautilus uses only 40–70 % of its cores. `fast_bounds` depends on nautilus 1.0.6
  internals and refuses other versions.
- **The results stage** (`pyorbit_results`) is not faster yet and has not been profiled.
- **dynesty evidence.** With wide period priors, ln Z of repeat fits scatters by about 2.4 (quoted
  error 0.26). At `nlive_mult: 40` it reads about 1.4 too high on a 29-parameter GP model. This
  happens in upstream PyORBIT 12 too. Compare models with repeat fits, more live points, or Nautilus.
- **Keeping up with upstream.** Merge newer upstream commits, and offer the bug fixes upstream as
  pull requests.
- **Portability.** The scripts in `tests_fast/` need a few machine paths (set in the environment or in
  `tests_fast/env.local.sh`, see `tests_fast/env.sh`) and were only run on one LSF cluster; there is no
  continuous integration, and `pip install` of this tree is untested.

See [FAST.md](FAST.md) for the full list.

---

![PyORBIT logo](docs/_static/PyORBIT_logo_transp.png?raw=true)


# State-of-the-art modelling of astrometric, photometric, and spectroscopic data for exoplanet characterisation


[![GitHub][github-badge]][github-link]
[![PyPI version fury.io](https://badge.fury.io/py/pyorbit-package.svg)](https://pypi.org/project/pyorbit-package/)


``PyORBIT`` is a robust, versatile framework for characterising planetary systems.

First made public in January 2016, PyORBIT holds the record of being *the first Python package* for characterising exoplanet orbits while simultaneously modelling the activity of their host stars.


With ``PyORBIT``, you can model astrometry, light curves, radial velocities, activity indices, and transit-time variations.
In addition to the exoplanet signature, you can add to your model instrumental systematics and stellar activity,
including Gaussian process regression with a variety of kernels. The code supports both Markov Chain Monte-Carlo samplers and Nested Sampling algorithms.
You can use different parametrisations for orbital parameters, and compute orbits using dynamical integration or non-interacting Keplerians.
For every parameter in the model, it is possible to set a prior, explore it in linear or logarithmic space,
or keep it fixed if necessary. Thanks to abstraction, you can implement virtually any physical model you can think of.

All the information you need to analyse your data is contained in an easy-to-use and portable configuration file in the ``yaml`` format.
Alternatively, for easy automation, `PyORBIT` can be called as a Python function by passing a dictionary instead of a configuration file.


## Documentation update

I have extensively updated the documentation, and several examples are now available in a new dedicated repository. Check them out:
- [`PyORBIT` 12 Documentation](https://pyorbit.readthedocs.io/)
- [`PyORBIT` examples repository](https://github.com/LucaMalavolta/PyORBIT_examples)

If you want to know more about me, visit my [personal webpage](https://lucamalavolta.github.io).

## Updates on version 12

`PyORBIT` 12 is the latest version of the Bayesian framework for exoplanet characterisation. 

**Gaia DR4 Astrometry**: be ready to exploit the wealth of data coming from the latest Gaia release. You can include astrometry in your analysis by adding a couple of lines to your existing configuration file, after downloading and formatting the epoch astrometry time series from the official Gaia website.

**Dynamical / Photodynamical fit**: Thanks to the interface with the N-body integrator TRADES, the code now enables robust photodynamical modelling of transits and radial velocity, combined with well-established Gaussian process (GP) regression of different kinds, enabling state-of-the-art stellar activity mitigation in both photometry and spectroscopy while accounting for dynamical interactions among planets.

**Improved Rossiter-McLaughlin models**: the Rossiter-McLaughlin model has been rewritten from scratch to allow more precise modelling for small planets. It is now possible to accommodate stellar activity in two ways: by modelling the stellar surface before calculating the RV anomaly (e.g., to model spot-crossing events, together with the light curve generated by the same model), or by applying a GP to the time series (to model deformation from unocculted active regions).

**Support for exomoons and circumbinary planets**: the models will be implemented soon, but the 

**CHEOPS detrending**: this feature was already here (and used in several publications) but never properly exposed in the documentation 

**GPU acceleration** is available for selected RV, transit, and Gaussian process models. See [GPU settings and supported models](docs/gpu_usage.md).


:::{admonition} Keep `PyORBIT` updated!
:class: tip

`PyORBIT` 12 now runs on **Python 3.14** with support for **Numpy 2**.
:::


## Why should I try `PyORBIT`?

`PyORBIT` has a steep learning curve, and you may be discouraged at first by the complexity of its configuration file and output. If you are working on a simple problem, it may be more instructive to write your own code (as I do with my students in the Astrophysics Laboratory 2 course). If you are planning to pursue a research path, however, you should definitely try `PyORBIT`!

**State-of-the-art data modelling**: fast Gaussian Process regression for simultaneous photometric and spectroscopic data, Rossiter-McLaughlin modelling of overlapping planets, photodynamic modelling of young planets, Gaia DR4 astrometry, exomoons and circumbinary planets…  The list of top-notch features is long, what you can do with them is up to you!

**Versatility**: `PyORBIT` provides a wide variety of models for diverse purposes, with the possibility of combining different models (e.g., simultaneous detrending and GP regression on CHEOPS data ). Today, PyORBIT is among the most feature-rich codebases for exoplanetary analysis.

**Reliability**: with its first public release in early 2016, `PyORBIT` is the first open-source Python code for exoplanet characterisation. Its core functionalities have been validated in hundreds of papers and countless analyses over the years, while new features can count on an expert, proficient user base to spot even the tiniest bugs.

**Long-term support**: `PyORBIT` is the main tool empowering my research and a convenient way to kickstart my students' thesis projects. Keeping PyORBIT working and up to date with the latest technology is in my interest as well. And there are still too many years before retirement!

**Made by humans**: I started `PyORBIT` in 2015 to transition from Fortran to Python, and still today I keep learning something new every time I implement a new feature. While AIs are great at finding bugs and solving technical issues, I don't plan to stop learning anytime soon.

## Relevant features from previous versions 

**Multidimensional Gaussian Process** probably the reason why you started using `PyORBIT` in the first place.

**BIC/AIC/AICc information., in addition to MGIC for multidimensional Gaussian Process regression** provided in output and in dictionaries when running `pyorbit_results`

**'tinygp' and `S+LEAF` Gaussian  process regression** with support for several kernels, with support for an unlimited number of datasets with heterogeneous sizes.

**Outputs available as Python dictionaries**: textual output is now also saved as dictionaries in the corresponding *dictionaries* folder.

**Updated TTV measurement**: TTV measurement models have all been revised and improved to support a variety of cases. 

**Improved speed**: after several failed attempts, I finally managed to apply the advice from the [emcee parallelisation page](https://emcee.readthedocs.io/en/stable/tutorials/parallel/) to the rather complex structure of PyORBIT. The speed-up is noticeable for large datasets (e.g., photometry).


**
Version 12 is not compatible with the results obtained with previous versions.
You can create a dedicated environment and install older versions through `pip`.
**

## Collaborators

A lot of people helped me in the development and testing of `PyORBIT`, this is an incomplete list (in alphabetical order):

[Virginia Bettio](https://orcid.org/0009-0009-7126-0268),  
[Luca Borsato](https://orcid.org/0000-0003-0066-9268),  
Caterina Guerra,  
[Pietro Leonardi](https://orcid.org/0000-0001-6026-9202),  
[Giacomo Mantovan](https://orcid.org/0000-0002-6871-6131),  
[Domenico Nardiello](https://orcid.org/0000-0003-1149-3659),  
[Alessandro Ruggieri](https://orcid.org/0000-0001-9349-1272),  
[Tiziano Zingales](https://orcid.org/0000-0001-6880-5356).

Several former UniPD students have used `PyORBIT` in their theses and provided valuable feedback to improve it:

[Júlia Cristina Pacheco de Medeiros Mestre](https://orcid.org/0009-0000-1532-6095),  
[Ricardo de León Barrios](https://orcid.org/0000-0002-7252-5370),  
Flutura Balaj,  
[Ilaria Giovannini](https://orcid.org/0009-0005-9376-7044),  
Bianca Ponnekanti,  
[Davide Savio](https://orcid.org/0009-0004-8166-8543).

## References

If you find `PyORBIT` useful for your work, please cite [Malavolta et al. (2016)](https://ui.adsabs.harvard.edu/abs/2016A%26A...588A.118M/abstract) and [Malavolta et al. (2018)](https://ui.adsabs.harvard.edu/abs/2018AJ....155..107M/abstract).
<!---
PyORBIT has been used in the following works
--->


## Some background

``PyORBIT`` started in 2015 as an exercise to learn Python (2), and also because at
the time the only publicly available code for the Bayesian analysis of RVs was
written in IDL, for which I didn't have a license. Since then, I've added new options as I needed them, and I kept updating the code while improving my Python skills.

If you are wondering what ``PyORBIT`` stands for: I am bad at acronym creation, so I decided to write it with capital _ORBIT_ just because I liked how it looked.
Feel free to submit your retrofitting acronym!

``PyORBIT`` has been converted to and tested for Python 3 for a while, and recently moved from Python 3.10 to Python 3.14 and from Numpy 1.x to Numpy 2. Since version 12, backwards compatibility with Python 2/3.10 is no longer guaranteed. If you haven't done it already, I strongly suggest you move to Python 3.14 and Numpy 2 .

[github-badge]: https://img.shields.io/badge/GitHub-PyORBIT-blue
[github-link]: https://github.com/LucaMalavolta/PyORBIT


**Some papers using `PyORBIT`**
There are more than 100 papers using `PyORBIT`, so don't take it personally if I'm not citing your paper here 

- Orbital obliquity of the young planet TOI-5398 b and the evolutionary history of the system [Mantovan et al. 2024b](https://ui.adsabs.harvard.edu/abs/2024A%26A...684L..17M/abstract)
- Gliese 12 b, a temperate Earth-sized planet at 12 parsecs discovered with TESS and CHEOPS [Dholakia & Palethorpe et al. 2024](https://ui.adsabs.harvard.edu/abs/2024MNRAS.531.1276D/abstract)
- The GAPS Programme at TNG. LIII. New insights on the peculiar XO-2 system [Ruggieri et al. 2024](https://ui.adsabs.harvard.edu/abs/2024A%26A...684A.116R/abstract)
- The GAPS programme at TNG. L. TOI-4515 b: An eccentric warm Jupiter orbiting a 1.2 Gyr-old G-star [Carleo et al. 2024](https://ui.adsabs.harvard.edu/abs/2024A%26A...682A.135C/abstract)
- GAPS XLIX. TOI-5398, the youngest compact multi-planet system composed of an inner sub-Neptune and an outer warm Saturn [Mantovan et al. 2024a](https://ui.adsabs.harvard.edu/abs/2024A%26A...682A.129M/abstract).
- Confronting compositional confusion through the characterization of the sub-Neptune orbiting HD 77946 [Palethorpe et al. 2024](https://ui.adsabs.harvard.edu/abs/2024MNRAS.529.3323P/abstract)
- TASTE. V. A new ground-based investigation of orbital decay in the ultra-hot Jupiter WASP-12b [Leonardi et al. 2024](https://ui.adsabs.harvard.edu/abs/2024A%26A...686A..84L/abstract)
- A new dynamical modeling of the WASP-47 system with CHEOPS observations [Nascimbeni et al. 2023](https://ui.adsabs.harvard.edu/abs/2023A%26A...673A..42N/abstract)
- GAPS XXXVII. A precise density measurement of the young ultra-short period planet TOI-1807 b [Nardiello et al. (2022)](https://ui.adsabs.harvard.edu/abs/2022A%26A...664A.163N/abstract)
- Investigating the architecture and internal structure of the TOI-561 system planets with CHEOPS, HARPS-N, and TESS [Lacedelli et al. (2022)](https://ui.adsabs.harvard.edu/abs/2022MNRAS.511.4551L/abstract)
- Independent validation of the temperate Super-Earth HD79211 b using HARPS-N [DiTommaso et al. (2022)](https://ui.adsabs.harvard.edu/abs/2022arXiv221012211D/abstract)
- Multi-mask least-squares deconvolution: extracting RVs using tailored masks [Lienhard et al. (2022)](https://ui.adsabs.harvard.edu/abs/2022MNRAS.513.5328L/abstract)
- Kepler-102: Masses and Compositions for a Super-Earth and Sub-Neptune Orbiting an Active Star [Brinkman et al. (2022)](https://ui.adsabs.harvard.edu/abs/2022arXiv221105196B/abstract)
- TIC 257060897b: An inflated, low-density, hot-Jupiter transiting a rapidly evolving subgiant star [Montalto et al. (2022)](https://ui.adsabs.harvard.edu/abs/2022MNRAS.509.2908M/abstract)
- A PSF-based Approach to TESS High quality data Of Stellar clusters (PATHOS) - IV. Candidate exoplanets around stars in open clusters: frequency and age-planetary radius distribution [Nardiello et al. (2021)](https://ui.adsabs.harvard.edu/abs/2021MNRAS.505.3767N/abstract)
- An unusually low density ultra-short period super-Earth and three mini-Neptunes around the old star TOI-561 [Lacedelli et al. (2021)](https://ui.adsabs.harvard.edu/abs/2021MNRAS.501.4148L/abstract)
- K2-111: an old system with two planets in near-resonance [Mortier et al. (2020)](https://ui.adsabs.harvard.edu/abs/2020MNRAS.499.5004M/abstract)
- GAPS XXIX. No detection of reflected light from 51 Peg b using optical high-resolution spectroscopy [Scandariato et al. (2021)](https://ui.adsabs.harvard.edu/abs/2021A%26A...646A.159S/abstract)
- GAPS XXVIII. A pair of hot-Neptunes orbiting the young star TOI-942 [Carleo et al. (2021)](https://ui.adsabs.harvard.edu/abs/2021A%26A...645A..71C/abstract)

And many more I may have missed!
