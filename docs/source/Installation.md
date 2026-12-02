# Installation

Use Conda to set up the Python environment for **IGRINS RV**.
***

## Package installation (part 1)

First, download/clone **igrins_rv** from github to the directory of your choice. Then `cd` to that directory in terminal. 

### Package installation with conda
You can use a single command to setup an environment with all needed packages (except the ``Telfit`` package):
```
conda env create -f environment.yml
```
(this reads the **environment.yml** file and installs all the packages listed inside)

The above command will create an environment called ``igrins_rv``. You can use
```
conda info --envs
```
to check all available environments.

Use
```
conda activate igrins_rv
```
or
```
source activate igrins_rv
```
to enter the environment.

If you are successful, your command line will look something like
```
(igrins_rv) ~$
```

### Manual package installation
If you install without conda, use Python 3.13 with NumPy 2.4.x and
NLopt 2.11.x. Install the Python dependencies into that environment:

```bash
python -m pip install 'numpy==2.4.*' 'nlopt==2.11.*' matplotlib pandas scipy astropy multiprocess cython setuptools requests numba synphot more-itertools pqdm
```

Then install TelFit from source as described below.


***

## Packages installation (part 2) - Telfit

These steps install TelFit with [LBLRTM 12.17](https://github.com/AER-RC/LBLRTM/releases/tag/v12.17),
[LNFL 3.2](https://github.com/AER-RC/LNFL/releases/tag/v3.2), and the
[AER 3.9 line database](https://zenodo.org/records/18881607).

(telfit-build-dependencies)=
### 1. Install GNU Fortran and NetCDF

We recommend GNU Fortran (`gfortran`) for this release. The TelFit
installation was tested with `gfortran` on Apple Silicon macOS.

Intel discontinued its classic Fortran compiler (`ifort`) in oneAPI 2025
and now provides `ifx`. Intel Fortran builds are outside the supported
installation for this release. If you use `ifort` or `ifx` and need
support, please [open a GitHub issue](https://github.com/shihyuntang/igrins_rv/issues)
with your operating system and compiler version so we can work on it.
[Intel Fortran release notes](https://www.intel.com/content/www/us/en/developer/articles/release-notes/fortran-compiler/2025.html)

TelFit requires Git, `curl`, `tar`, Make, a C compiler, GNU Fortran, and the
NetCDF C and Fortran development libraries.

**macOS.** Install GNU Fortran and NetCDF with Homebrew.

```bash
brew install gcc netcdf-fortran
```

**Linux.** On Ubuntu or Debian, you can install the dependencies with `apt`
if you have administrator access.

```bash
sudo apt install git curl tar make gcc gfortran libnetcdf-dev libnetcdff-dev
```

If you already have the build tools, you can install NetCDF in the
`igrins_rv` environment with Conda.

```bash
conda install -n igrins_rv -c conda-forge libnetcdf netcdf-fortran
```

### 2. Install TelFit from source

In a terminal, go to the source directory for the updated
[Telluric-Fitter repository](https://github.com/shihyuntang/Telluric-Fitter.git).
From the directory containing `setup.py`, activate the environment and run:

```bash
conda activate igrins_rv
python setup.py build && python -m pip install --no-build-isolation .
```

The first build can take a while because it downloads large model data files
and compiles LNFL and LBLRTM.

If you installed the Python packages without conda, run the build and install
command in that Python environment.

TelFit uses the profile selected by `~/.TelFit/current`. Setup creates this link
on the first install and preserves any existing selection. For Step 1, activate
`igrins_rv` as usual.

When a newer LBLRTM, LNFL, or AER release becomes available, see
{doc}`Use latest lblrtm` to build and select a new profile.

***
## Packages installation (part 3) - ``igrins plp``

> If you are only testing the functionality of **IGRINS RV**, you can skip steps related to `plp`, and go to the {ref}`Demo for IGRINS RV` section under the {doc}`Demo with Example Data (GJ281)`. 

To enable error estimation, **IGRINS RV** cannot get RVs from the 1D spectra reduced by ``igrins plp v2.2.0`` from combined ABs/ABBAs/etc. Users will always need to re-run ``igrins plp`` to get separated A and B frame 1D spectra.
Download or clone ``igrins plp v2.2.0`` at [https://github.com/shihyuntang/plp](https://github.com/shihyuntang/plp).
See {doc}`Setup Input 1D spectra (plp)` for more details.

> If you already have ``igrins plp v2.2.0`` on your machine, you can just download `plp_main_step1.py`, `plp_main_step2.py`, and `plp_main_step2_s.py`. Put these three `.py` files at the same level as the `igr_pipe.py`.

