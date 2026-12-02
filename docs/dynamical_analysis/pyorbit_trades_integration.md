(pyorbit_trades_integration)=

# Integration with TRADES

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

If you update `TRADES`, remember to reinstall the wrapper as well.

