# GITM

This is the home of the Global Ionosphere/Thermosphere Model (GITM).

[![DOI](https://zenodo.org/badge/468565917.svg)](https://doi.org/10.5281/zenodo.7509933)

GITM has been developed in fortran-90. It has been tested with gfortran
on Linux and MacOS as well as ifort/ifx on HPC systems.

For the complete documentation, see [GITM's Read the Docs Page](https://gitm.readthedocs.io).

GITM's stable version is the main branch, which is downloaded by default.  If you want the latest changes, you can use the 'develop' version, which is described below.  If you don't know what you are doing, please just use the main version (i.e., don't checkout a different branch).

## Quick Start

> GITM needs MPI to work properly. This can be installed with your system's package manager, or loaded as a `module` on an HPC system.
> See [the installation guide](https://gitm.readthedocs.io/en/latest/install/#requirements) for more information.

1\. Clone the repository and cd into the repo folder

```shell
git clone git@github.com:GITMCode/GITM.git
```

Substitute the URL with the `https` link from the "Code" button above if you do not have SSH keys set up.

2\. Go into the repo directory

```shell
cd GITM
```

If you want/need to change to a different branch, do that now with the command:
```shell
git checkout develop
```
but, again, we don't recommend this unless you know what you are doing!

3\. Configure the Fortran compiler and download the external electrodynamics library (the install should do this automagically):

```shell
./Config.pl -install -earth -compiler=gfortran
```

The above command is that it assumes that you have a working gfortran compiler and
things like mpif90 work ok.  If you don't have gfortran and mpif90, then you need
to get these things for your computer. 

> `Config.pl` should automatically determine your gfortran version.
> If you notice that `Config.pl` does not detect the correct gfortran version, set
> `-compiler=gfortran` if you have gfortran <10 or `-compiler=gfortran10` for 
> gfortran>=10. This is nexessary because gfortran>=10 uses different compilation
> commands than versions 9 and below.

In theory, Mars, Venus, Titan, and LV-426 should work.  These are in
various states of completion, so I wouldn't count on them being
perfect. To configure with one of these, simple use the planet as
an option (like '-venus', instead of '-earth)'.

If running on a NASA HECC system, you may need to have these
in your start-up script (.cshrc, .bashrc, etc):

```
module load comp-intel
module load mpi-hpe
```

And you can use the below line below to configure the code:

```shell
./Config.pl -install -earth -compiler=ifort
```

If you are using the newer `ifx` compiler (with the `mpiifx` wrapper), use
`-compiler=ifx` instead. See the installation guide for more options.

4\. Make the binary:

```shell
make
```

5\. Creates a run directory that has all of the input files:

```shell
make rundir
```

6\. Go into the run directory:

```shell
cd run
```

7\. Run the code:

```shell
mpirun -np 4 ./GITM.exe
```

GITM reads in a file called `UAM.in`, which sets the configuration of
the simulation. The default `UAM.in` file has 2 lat blocks and 2 lon
blocks with 9 x 9 cells each, so the default resolution is 180 (deg
lat) / (2 \* 9) = 10 deg lat, by 360 (deg lon) / (2 \* 9) = 20 deg
lon. See below for how to set the resolution.

8\. Post process the output files by running:

```shell
./post_process.py
```

> This can be called from `run/` and will postprocess the files in UA/output.
> It has functionality to copy files to a remote location, monitor the
> output folder throughout a run, and more. Run `./post_process.py --help` to
> see available options.

> The legacy postprocessors are still available, but are not built by default. To build
> PostProcess.exe, run `make POST`. The csh script can be found at `src/pGITM`.

9\. Go into the output directory:

```shell
cd UA/data
```

10\. Make some plots with an old plotter:

```shell
../../../srcPython/plot_model_results.py -var=3 -alt=300 3DALL_t021221_000500.bin
```

Then look at the png file that is created.  You can use a `-h` to see
how to run this code.

10b\. A more advanced plotter is available through aetherpy. This is a bit more
complicated, since you need to install aetherpy. If you don't use python
much, this is harder. Here is how to do this:

```shell
cd <directory where you started from>
git clone https://github.com/AetherModel/aetherpy
ls
```

(you should see 2 directories: GITM and aetherpy)

```shell
cd aetherpy
git checkout develop
```

(install the aetherpy libraries)

```shell
python setup.py develop --user
```

10c\. Test out the new plotter:

```shell
cd <directory where you started from>
cd GITM/run/UA/data
../../../srcPython/aetherpy/run_plot_model_results.py -var=34 -alt=300 3DALL_t021221_000500.bin
```

(look at the beautiful plot)

## Contributing

1. Please feel free to e-mail the development team to suggest ideas.

2. Please feel free to open an issue on github.  The development team
gets these issues and will review them.  We can then reach out to you
to figure out how to incorporate them.

3. Please feel free to fork this repository, make changes as you see
fit, and do a pull request.  Your suggested changes will be reviewed
and incorporated if they fit.

See [CONTRIBUTING.md](.github/CONTRIBUTING.md) for more details.

## External Codes

There are a number of external codes that are not developed by the GITM
team.  For example:

1. APEX - the magnetic coordinate system in the code.  Developed at
NCAR. The IGRF code that comes with it is also not developed at UM.

2. Many electrodynamics models (Weimer, Newell's Ovation Prime,
Mitchell's Ovation SME, others in the 
[GITMCode/Electrodynamics](https://github.com/GITMCode/Electrodynamics)
repository).

3. MSIS and IRI, which are in util/EMPIRICAL/srcUA. MSIS is used as a
lower BC at Earth and was developed at NRL. IRI is used to initialize
the code.

4. The horizonal wind model (HWM) is used as a lower BC at Earth and
was developed at NRL.

## Setting the Resolution

GITM uses a 2d domain decomposition with blocks. This means that in
each direction, you set the number of cells in each block with
`./Config.pl -g=nLons,nLats,nAlts` (for example
`./Config.pl -g=8,8,50`), which writes them into
srcUABATL/BATL_size.f90, the only place the block size is set. nLons and
nLats must be even. You can then set the resolution by asking for the
number of blocks you want in the `UAM.in` file. The maximum number of
blocks per processor is set at run time only, with `#GRIDBLOCK` in
`UAM.in`; without it each processor gets enough blocks for the root grid
(a refined grid needs `#GRIDBLOCK`).

If you wanted a grid that is (for example) 1 deg (lat) by 5 deg (lon)
with 18 cells per block (`-g=18,18,50`), you would need 10 blocks
(18 x 10 = 180 cells) in latitude and 4 blocks (18 x 4 = 72 cells) in
longitude, 40 blocks in all. You can change the `UAM.in` file for these
number of blocks. With one block per processor that needs 40 processors;
with fewer processors, give each processor more blocks with
`#GRIDBLOCK` (for example 5 blocks per processor on 8 processors).

See the 
[grid page](https://gitm.readthedocs.io/en/latest/internals/grid/#horizontal-resolution)
in the documentation for more details and some examples.
