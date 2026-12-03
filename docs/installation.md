(installation)=

# Installing PyORBIT

## Using PyORBIT on Windows

Short version: don't do it.
Long version: I never tested `PyORBIT` on Windows, so I cannot guarantee that the outcome of the analysis is what it is supposed to be, or if it will work at all.

Rather than trying to fix `PyORBIT` or Python on Windows, I usually suggest [setting up an Ubuntu machine with Windows Subsystem for Linux 2](https://canonical-ubuntu-wsl.readthedocs-hosted.com/en/latest/). With respect to installing a virtual machine, WSL2 will use fewer computer resources while giving direct access from Windows to Linux files and vice versa.


## Setting up an environment

Create a dedicated **Python 3.14** environment for PyORBIT with Conda.

```{code} bash
conda create --name pyorbit python=3.14 pip
```

On Apple silicon, use a native ARM64 Conda installation. Alternatively, the following command should force conda to install x86_64 versions of Python and all packages (many thanks to Jinglin Zhao for the tip):

```{code} bash
CONDA_SUBDIR=osx-64 conda create -n pyorbit python=3.14
```

To list the available environments do:

```{code} bash
conda env list
```

The active environment will be marked with a \*

To activate the `pyorbit` environment:

```{code} bash
conda activate pyorbit
```

(install-using-pip)=

## Install using pip

You can then install `PyORBIT` by using `pip`:

```{code} bash
 pip install pyorbit-package
```

Note that the name is `pyorbit-package` and not `pyorbit`, as the former was already taken by another package in PyPI (although not installable). The name for package importation will still be `pyorbit`:

```{code} bash
 python -c "import pyorbit"
```

In a few cases, I created a GitHub fork of those packages that have incompatibility issues with Python 3.14 or Numpy 2. GitHub forks cannot be installed through PyPI, so it is necessary to proceed manually.

```{code} bash
rm extra_requirements.txt
wget https://raw.githubusercontent.com/LucaMalavolta/PyORBIT/main/extra_requirements.txt
pip install -r extra_requirements.txt
```

```{warning}
 You may encounter several dependency errors if an old `extra_requirements.txt` file already exists in your folder. Delete the old file before downloading the updated version.
 ```

%```{tip}
%The requirement file has weaker constraints on package versioning (see below), so remember to install `PyORBIT` first  to avoid version incompatibilities
%```


## Install from the repository

(full-checkout-installation)=

Installation from the repository can be useful if you want to try a new feature that has not been released yet. Depending on the development status, new features may reside in the `development` branch or in the `main` branch already

```{code} bash
git clone https://github.com/LucaMalavolta/PyORBIT.git
cd PyORBIT 
git checkout development 
```

If you get an error at the checkout stage, it means that there is no development version on GitHub - it usually happens when I'm more focused on small bugfixes or introducing secondary features.

Install `PyORBIT` by running these commands:

```{code} bash
python -m pip install -r requirements.txt
python -c "import pyorbit"
```

This installs PyORBIT and the BATMAN and PyDE forks listed in `extra_requirements.txt`. For dynamical or photodynamical modelling, see the {ref}`TRADES installation guide <pyorbit_trades_integration>`.

Keep in mind that you can still run PyORBIT by specifying the full path of the code, without installing it. For example, if you cloned the repository in the folder ``~/CODE/PyORBIT``, you can run the analysis and explore the results with these scripts:

```{code} bash
python ~/CODE/PyORBIT/PyORBIT_Run.py emcee configuration_file.yaml
python ~/CODE/PyORBIT/PyORBIT_Results.py emcee configuration_file.yaml -all
```

## NVIDIA GPU installation

The `gpu` extra installs the CUDA 12 dependencies for supported models.
See {ref}`gpu_usage` for the installation command, model requirements,
and device and sampler settings.

## TRADES installation for (photo)dynamical analysis

`TRADES` is freely available on [this GitHub repository](https://github.com/lucaborsato/trades) by Luca Borsato; however, it is not pip-installable due to the Fortran compilation.
Momentarily, the version on GitHub is not compatible with Python 3.14 and Numpy 2, so I made a fixed version available on [my GitHub fork:](https://github.com/LucaMalavolta/trades)


The following installation instructions come from the official `TRADES` repository, but they have been adapted and shortened to take into account the packages already installed by `PyORBIT`.

First, make sure you have a Fortran 90 compiler installed on your Linux box, for example, by running `gfortran --version`. 

```{code} bash
gfortran --version
> GNU Fortran (Ubuntu 11.4.0-1ubuntu1\~22.04.2) 11.4.0
> Copyright (C) 2021 Free Software Foundation, Inc.
```

If it isn't already preinstalled on your Linux distribution, it can usually be installed with a single command via your distribution's repository manager.
Remember to also install the other tools needed to build the Fortran extension.

```{code} bash
sudo apt install gcc gfortran make git
```

Download the `TRADES` repository in a folder of your choice:

```{code} bash
git clone https://github.com/LucaMalavolta/trades.git
```

Enter the `src` directory inside the repository and execute the installation command to

```{code} bash
cd trades/src
make cleanall
make full_parallel_release
```

Ignore the following warning if you get it:

```{code} bash
WARN: Could not locate executable armflang
```

Finally, you need to install the Python wrapper of the code, of course within `pyorbit` environment:

```{code} bash
conda activate pyorbit
cd ..
pip install .
```

If you update `TRADES`, remember to reinstall the Python wrapper as well.


## ARoME and PyARoME installation

PyORBIT can use PyARoME, Andres Jordan's Python interface to the C library ARoME, to model the Rossiter–McLaughlin effect. [Boué et al. 2013](https://ui.adsabs.harvard.edu/abs/2013A%26A...550A..53B/abstract)

### Install the ARoME library

On Ubuntu or WSL, build and install the native library first so the Python extension can find its header and shared library.

```{code} bash
sudo apt install build-essential gfortran git wget
wget https://www.astro.up.pt/resources/arome/files/arome-1.0.0.tar.gz
tar -xzf arome-1.0.0.tar.gz
cd arome-1.0.0
./configure
make
sudo make install
sudo ldconfig
```

The default installation puts `arome.h` in `/usr/local/include` and the library in `/usr/local/lib`. If you install ARoME under a custom prefix, see the [PyARoME instructions for passing the include and library paths](https://github.com/LucaMalavolta/PyARoME#installation).

(install-pyarome)=

### Install the PyARoME package

Use the same Python 3.14 environment as PyORBIT. Pip builds the Python extension against the installed ARoME library.

```{code} bash
conda activate pyorbit
python -m pip install "PyARoME @ git+https://github.com/LucaMalavolta/PyARoME.git"
python -c "import pyarome; print(pyarome.__file__)"
```


## Installation troubleshooting

### Missing `gfortran`, `g++`, or C compiler 

In order to work, some packages require `g++` (available through `gcc`), while `blas` libraries are optional.
It may be possible that you already have `g++` installed; in this case, you should get a  `fatal error` when trying to run iot without an input file
```{code} bash
g++
   g++: fatal error: no input files
   compilation terminated.
```

On Ubuntu 24.04 and newer versions, the installation is quite straightforward.
```{code} bash
sudo apt install gcc gfortran
sudo apt install build-essential libopenblas-dev
```

On older Ubuntu versions, I managed to install `g++` and `blas` libraries only after installing `aptitude`.
```{code} bash
sudo apt install gcc gfortran
sudo apt install build-essential manpages-dev software-properties-common
sudo apt install aptitude
sudo aptitude install g++
sudo aptitude install libopenblas-dev
```
In the case of `g++`, I had to take a step further by checking the proposed solutions to resolve conflicts.

Installation on Fedora was much more straightforward.

```{code} bash
sudo yum install gcc-c++
sudo yum install blas blas-devel
```

### Annoying `findfont` problem

You may get this problem because Matplotlib is trying to use Microsoft fonts that aren't installed on your computer.
```{code} bash
findfont: Font family 'Arial' not found.
```
I found several solutions around; the only ones that worked for me are
[Alexander Lab @ WHOI](https://alexanderlabwhoi.github.io/post/2021-03-missingfont/) and on [StackOverflow](https://stackoverflow.com/questions/42097053/matplotlib-cannot-find-basic-fonts)

In the first solution, you install the fonts through `conda`:
```{code} bash
conda activate pyorbit
conda install -c conda-forge mscorefonts
rm ~/.cache/matplotlib -rf
```
In my WSL2 Ubuntu 22.04, this solution did not work, so I tried the one suggested on Stack Overflow:

```{code} bash
sudo apt install msttcorefonts -qq
rm ~/.cache/matplotlib -rf           # remove cache
```
One comment suggested reinstalling `findfont`, but it wasn't needed in my case.

Note that this one will only work on Ubuntu or systems using Ubuntu's *Advanced Packaging Tool* (APT)

<!---

## `starry` support **updated**

The [`starry`](https://starry.readthedocs.io/en/latest/) code package is a suite of tools for mapping stars and exoplanets based on time series data, and it has been implemented in several models within `PyORBIT`. Due to the use of discontinued libraries as [`Theano`](https://github.com/Theano), its installation requires some different steps.

### `g++` installation
In order to work, starry requires `g++` (available through `gcc`), while `blas` libraries are optional.
It may be possible that you already have `g++` installed, in this cause you should get a  `fatal error` when trying to run iot without an input file
```{code} bash
g++
   g++: fatal error: no input files
   compilation terminated.
```

On my Ubuntu computer, I managed to install `g++` and `blas` libraries only after installing `aptitude`.
```{code} bash
sudo apt install build-essential manpages-dev software-properties-common
sudo apt install aptitude
sudo aptitude install g++
sudo aptitude install libopenblas-dev
```
In the case of `g++`, I had to take a step further by checking the proposed solutions to solve conflicts.

Installation on Fedora was much more straightforward.

```{code} bash
sudo yum install gcc-c++
sudo yum install blas blas-devel
```

I'm just reporting these issues for your convenience, if you are running into any trouble, please check with your IT crowd / best friend.

### installing `starry`

```{note}
The following instructions will work only with PyORBIT version 10.3.0 or above
```


First of all, create a dedicated environment:
```{code} bash
conda create --name starry python=3.9
```
This step is **strongly** suggested as the installation of `starry` will downgrade several packages, causing dependency issues.

The best way to make sure that our packages are compatible with `starry` is to install it as the first package in the newly created environment, together with some extra packages.

```{code} bash
conda activate starry

```

We all the packages required by `starry`, after I painfully checked all the required versions to avoid dependency errors:
```{code} bash
wget https://raw.githubusercontent.com/LucaMalavolta/PyORBIT/main/starry_requirements.txt
pip install -r starry_requirements.txt
```
This command will install `starry` as well.

We finally install `PyORBIT` using `pip`, but without checking for dependencies
```{code} bash
pip install --no-dependencies pyorbit-package
```

```{warning}
`tinygp` and all the packages relying on `jax` will not work with this installation.
```

You should see something like this:
```{code} bash
(starry) [~]$ python
Python 3.9.17 (main, Jul  5 2023, 20:41:20)
[GCC 11.2.0] :: Anaconda, Inc. on linux
Type "help", "copyright", "credits" or "license" for more information.
>>> import starry
>>> starry.__version__
'1.2.0'
>>>
```

If you get an error relative to `g++`, it means that something went wrong during its installation and you will not be able to use `starry` until you fix it. If you get an error about the `blas` library, you may still use `starry` but with possibly slower performances.

-->


## Install an older release from PyPI

Older PyORBIT releases are available as `pyorbit-package` on PyPI. To use an older release, activate a Python environment compatible with that release and specify its version. [PyORBIT on PyPI](https://pypi.org/project/pyorbit-package/)

```{code} bash
python -m pip install pyorbit-package==10.0.0
```

## Requirements

```{admonition} Give people credit for their work

If you are using any of those packages listed above, *please be sure to cite the proper references*, as stated in the relative web page.
```

These packages are installed automatically when using pip.

- `numpy`, `scipy`, `matplotlib`: pretty standard
- `numba`: open source JIT compiler, actually required as an undeclared dependency by some packages ([numba home page])
- `argparse`: Parser for command-line options, arguments and sub-commands, required to pass terminal keywords ([argpares home page])
- `pyyaml`: a full-featured YAML framework for the Python programming language.  YAML is the language used for the configuration file ([pyyaml home page], [yaml home page])
- `h5py`: HDF5 for Python ([h5py home page])
- `pygtc`: Make a publication-ready giant-triangle-confusogram (GTC) ([pygtc home page])
- `tqdm`: A Fast, Extensible Progress Bar for Python and CLI ([tqdm home page])

Basic analysis can be performed using the `scipy.optimize` package, however to fully unwind the power of `PyORBIT` these packages are required:

- `pyDE`: global optimization package ([PyDE home page])
- `emcee`: ensemble sampling toolkit for affine-invariant MCMC ([emcee home page]).
- `dynesty`: a pure Python Dynamic Nested Sampling package for estimating Bayesian posteriors and evidence ([dynesty home page])
- `UltraNest`: fit and compare complex models reliably and rapidly with advanced sampling techniques ([UltraNest home page])


### Additional requirements

<!---
Simply speaking, `PyDE` searches for the best global solution and passes it to `emcee`, ensuring that the MCMC will not be stuck around a local minimum of the chi-square. The `PyDE` + `emcee` combination is the easiest to install and set up, but it is possible to specify the starting point of `emcee` instead of using the outcome of `PyDE`.
It is possible to use other samplers as well, such as:

- `MultiNEST` ([MultiNest home page] and [PyMultiNest home page])
- `PolyChordLite`, previously known as just `PolyChord` ([PolyChordLite home page])

Additional packages may be required to perform certain types of analysis:

- `batman`: Bad-Ass Transit Model cAlculatioN ([BATMAN home page])
- `george` : Fast and flexible Gaussian Process regression in Python ([george home page])
- `celerite` : scalable 1D Gaussian Processes ([celerite home page])
- `TTVfast` : transit times for and radial velocities for n-planet systems ([TTVfast home page])
- `cython` : C extension for Python ([Cython home page])
- `getdist`: For the analysis of MCMC chains ([getdist home page])


Other models:

- `PyAstronomy`: a collection of astronomy-related packages ([PyAstronomy home page])
- `spiderman`: A fast code to simulate secondary transits and phase curves ([spiderman home page])

````{warning}
 `spiderman` installation with recent version of matplotlib will fail, a working version can be found [at this repository] and can be installed directly from terminal with this comand:

```{code} bash
pip install git+https://github.com/LucaMalavolta/SPIDERMAN.git
```

as the installation of this package may result problematic for its many dependencies, it has been excluded from the `extra_requirements.txt` file.

-->
Depending on the kind of analysis you want to perform, you may need the following packages:

Transit modelling:

- `batman`: Bad-Ass Transit Model cAlculatioN ([BATMAN home page])
- `PyTransit`: a package for exoplanet transit light curve modelling ([Pttransit home page])

Gaussian Process Regression:

- `george`: a fast and flexible Python library for Gaussian process regression ([george home page])
- `celerite` or `celerite2`: an algorithm for fast and scalable Gaussian process regression ([celerite home page], [celerite2 home page])
- `tinygp': The tiniest of Gaussian Process libraries ([tinygp home page])
- 'S+LEAF': Semiseparable + leaf matrix ([spleaf home page])


Photodynamical modelling:

- `TRADES` : dynamical simulation of exoplanetary systems ([TRADES home page])



Install the `PyDE` and `batman` fork using the full checkout installation above, or run the following command from the checkout after installing PyORBIT.

```{code} bash
python -m pip install -r extra_requirements.txt
```


````

[PyORBIT repository]: https://github.com/LucaMalavolta/PyORBIT

[numba home page]: https://numba.pydata.org/
[tqdm home page]: https://tqdm.github.io/
[pygtc home page]: https://pygtc.readthedocs.io/
[argpares home page]: https://docs.python.org/3/library/argparse.html
[pyyaml home page]: https://pyyaml.org/
[yaml home page]: https://yaml.org/
[emcee home page]: https://emcee.readthedocs.io/
[h5py home page]: http://docs.h5py.org/
[zeus home page]: https://zeus-mcmc.readthedocs.io/

[BATMAN home page]: https://github.com/lkreidberg/batman
[celerite home page]: https://celerite.readthedocs.io/
[celerite2 home page]: https://celerite2.readthedocs.io/
[PyTransit home page]: https://pytransit.readthedocs.io/
[george home page]: https://george.readthedocs.io/
[dynesty home page]: https://dynesty.readthedocs.io/
[UltraNest home page]: https://johannesbuchner.github.io/UltraNest/index.html
[PyAstronomy home page]: https://pyastronomy.readthedocs.io/
[starry home page]: https://starry.readthedocs.io/
[spiderman home page]: https://spiderman.readthedocs.io/en/latest/
[at this repository]: https://github.com/LucaMalavolta/SPIDERMAN
[UltraNest home page]: https://johannesbuchner.github.io/UltraNest/
[tinygp home page]: https://tinygp.readthedocs.io/en/stable/
[spleaf home page]: https://delisle.frama.io/doc/spleaf
