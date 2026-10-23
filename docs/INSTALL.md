# Installation

The solver module builds against OpenFOAM 13 on Linux. The case generator and
the offline test suite need only Python and a C++ compiler and also run on
macOS. If you only want to run cases on Google Colab, nothing needs to be
installed locally; see the README.

Contents:

1. [Requirements](#1-requirements)
2. [OpenFOAM 13](#2-openfoam-13)
3. [SuiteSparse and OpenBLAS](#3-suitesparse-and-openblas)
4. [Intel MKL (optional)](#4-intel-mkl-optional)
5. [Building the solver module](#5-building-the-solver-module)
6. [Checking the installation](#6-checking-the-installation)
7. [Libraries of earlier releases](#7-libraries-of-earlier-releases)
8. [Requirements of the test suite](#8-requirements-of-the-test-suite)

## 1. Requirements

| Component | Needed for | Notes |
| --- | --- | --- |
| Linux | building and running the solver | the Colab runner uses the Colab (Ubuntu) image |
| OpenFOAM 13, the OpenFOAM Foundation release | building and running the solver | section 2 |
| C++14 compiler | the solver (through `wmake`) and the kernel tests | |
| SuiteSparse (UMFPACK) headers and library | the solver, the block-coupled kernel tests | section 3 |
| OpenBLAS | recommended BLAS under UMFPACK | section 3 |
| Intel MKL 2026.1 runtime | the default block linear solver, PARDISO | optional, section 4 |
| Python 3.10 or later, standard library only | the case generator, the case scripts, the test suite | some analysis scripts also use numpy and scipy |

## 2. OpenFOAM 13

Install OpenFOAM 13 from the OpenFOAM Foundation (packaged or built from
source) and load its environment before building or running:

```
source <OpenFOAM-13>/etc/bashrc
```

The Colab runner builds a specific revision, commit
`18870c24d21c6b982e2cdec27b2f59738cca5f90` of
`https://github.com/OpenFOAM/OpenFOAM-13`, with

```
git clone --no-checkout https://github.com/OpenFOAM/OpenFOAM-13.git OpenFOAM-13
git -C OpenFOAM-13 fetch --depth 1 origin 18870c24d21c6b982e2cdec27b2f59738cca5f90
git -C OpenFOAM-13 checkout 18870c24d21c6b982e2cdec27b2f59738cca5f90
source OpenFOAM-13/etc/bashrc && export ZOLTAN_TYPE=none
cd OpenFOAM-13 && ./Allwmake -j$(nproc)
```

after installing, on Ubuntu, `build-essential bison flex git m4 cmake
zlib1g-dev libopenmpi-dev openmpi-bin libscotch-dev libptscotch-dev
libfftw3-dev libboost-system-dev libreadline-dev libncurses-dev libxt-dev
rsync zstd`. The repository's Colab runs use that revision; other revisions
of OpenFOAM 13 are not checked by it.

## 3. SuiteSparse and OpenBLAS

The block-coupled step calls UMFPACK directly. On Debian or Ubuntu:

```
sudo apt-get install libsuitesparse-dev libopenblas-dev
```

`user-applications/phaseClotAxisymmetricFluid/Make/options` adds
`-I/usr/include/suitesparse` to the include path and links `-lumfpack`. If
SuiteSparse is installed elsewhere, edit that include path and add the
matching `-L<dir>` to `LIB_LIBS`. OpenBLAS is not required; the Colab
runner installs it so that UMFPACK uses it as its BLAS.

## 4. Intel MKL (optional)

`blockLinearSolver pardiso`, the default, solves the block system with Intel
MKL PARDISO. MKL is not linked into the library and is not part of this
repository: at run time the solver loads `libmkl_rt.so.3` from the library
search path, or the file named by the environment variable
`PHASE_CLOT_MKL_RT`, and refuses to continue unless MKL reports version
2026.1. One way to obtain it, as the Colab runner does:

```
python3 -m pip install mkl==2026.1.0
export PHASE_CLOT_MKL_RT="$(python3 -c 'import sys; print(sys.prefix)')/lib/libmkl_rt.so.3"
```

For a per-user installation the file is under `$(python3 -m site --user-base)/lib`
instead; check that `PHASE_CLOT_MKL_RT` names an existing file. The runner also
sets `MKL_NUM_THREADS` and `KMP_BLOCKTIME=0`. MKL is proprietary software
under Intel's licence terms.

Without MKL, set

```
blockLinearSolver umfpack;
```

in the case's `constant/phaseClotProperties` (for generated children, in the
template; see section 6). The UMFPACK path never loads MKL.

## 5. Building the solver module

```
source <OpenFOAM-13>/etc/bashrc
cd user-applications/phaseClotAxisymmetricFluid
./Allwmake
```

`Allwmake` stops with exit status 2 if the OpenFOAM environment is not
loaded, and otherwise runs `wmake libso`. The result is
`$FOAM_USER_LIBBIN/libphaseClotAxisymmetricFluid.so`. Cases load it with

```
solver phaseClotAxisymmetricFluid;
libs ("libphaseClotAxisymmetricFluid.so");
```

in `system/controlDict`. The headers in `user-applications/beTransport/` and
`user-applications/plateletContent/` are included by the module; they are
not built separately.

The assessor of the main case checks the build log if it finds one at
`log.Allwmake` in the case directory, and otherwise reports the check as
`NOT_CHECKED` without failing
([USER_GUIDE.md](USER_GUIDE.md#4-running-children)). To have your build
checked, keep its log there:

```
./Allwmake > ../../cases/AM2020_planar_mural_detachment/log.Allwmake 2>&1
```

A log kept there that is empty, or that reports an error, fails the check
and makes the assessor exit with status 1.

## 6. Checking the installation

1. The library exists: `ls $FOAM_USER_LIBBIN/libphaseClotAxisymmetricFluid.so`.
2. Generate and run a short child (20 time steps; `runs/` must not exist):

   ```
   cd cases/AM2020_planar_mural_detachment
   ./Allrun W_DRY_281
   ```

   Without MKL, first add the line `blockLinearSolver umfpack;` to
   `cases/AM2020_planar_mural_detachment/template/constant/phaseClotProperties`;
   the generator carries it into every child that does not set its own block
   solver, `W_DRY_281` among them. Keep it as a local change: the offline
   checks are written against the shipped template.
3. In `runs/W_DRY_281/log.phaseClotAxisymmetricFluid`, the start-up lines
   `PHASE_CLOT_S19_CONFIG` (block solver, threads and MKL version) and
   `PHASE_CLOT_S25_CONFIG` echo the configuration the solver built, and one
   `PHASE_CLOT_DT` line is printed per step.
4. `Allrun` ends with the assessor's summary and exits with status 0 when the
   child is admissible. Unless you kept `log.Allwmake` in the case directory
   (section 5), the summary's `library_compile_check` begins with
   `NOT_CHECKED`.

## 7. Libraries of earlier releases

Seventeen children of the main case name an earlier release in
`solver_library` ([USER_GUIDE.md](USER_GUIDE.md#4-running-children)). Each
such child needs a variable that names a directory holding that release's
`libphaseClotAxisymmetricFluid.so`:

| `solver_library` | Variable |
| --- | --- |
| `p2prime` | `PHASE_CLOT_P2PRIME_LIBBIN` |
| `s22` | `PHASE_CLOT_S22_LIBBIN` |
| `baseline` | `PHASE_CLOT_BASELINE_LIBBIN` |
| `s26` | `PHASE_CLOT_S26_LIBBIN` |

The source of those releases is not published: the repository's history
starts at 0.2.1. Without the library, the child's `child.env` refuses it and
the child is not solved (exit 97 or 98). If you have the source of such a
release, build its `user-applications/phaseClotAxisymmetricFluid` into a
separate directory,

```
source <OpenFOAM-13>/etc/bashrc
export FOAM_USER_LIBBIN=/path/to/libbin-for-that-release
cd <release>/user-applications/phaseClotAxisymmetricFluid && bash ./Allwmake
```

and export the matching variable (for example
`PHASE_CLOT_S22_LIBBIN=/path/to/libbin-for-that-release`) before `Allrun`.

## 8. Requirements of the test suite

The offline tests ([VERIFICATION.md](VERIFICATION.md)) need no OpenFOAM:

- Python 3.10 or later;
- a C++14 compiler on the path as `c++`;
- SuiteSparse headers and the UMFPACK library for the block-coupled kernel
  tests, found under `$SUITESPARSE_ROOT` (`include/suitesparse/umfpack.h` and
  `lib/libumfpack.*`) or under `/usr`. The block-coupled check also looks in
  `/usr/local` and `/opt/homebrew`, but the S27 kernel tests do not, so for
  an installation under another prefix set `SUITESPARSE_ROOT` to it.
  `tools/sync_from_workspace.py` sets `SUITESPARSE_ROOT` to
  `~/.cache/openfoam_blood/suitesparse` when it is not already set.
