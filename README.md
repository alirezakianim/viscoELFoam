# viscoELFoam

An OpenFOAM 13 solver module for soft, porous, viscoelastic materials in flow.
A fluid and a deformable solid network occupy the same space. Each has its own
velocity, and they share one pressure. The network deforms at finite strain,
damps motion (Kelvin-Voigt). It can be damaged and can rupture. Everything is
solved on a fixed (Eulerian) mesh, so the solid can bend, tear and split
without remeshing.

The formulation is not specific to one material: stiffness, viscosity,
permeability and rupture limits are case inputs. It is written for gel-like
fiber networks with liquid in their pores. The repository also holds a case
generator, a Google Colab runner, and an offline test suite.

Coupling to Lagrangian particles, including a GPU discrete element method
(DEM) solver, is planned and is not in this release. See the
[roadmap](#roadmap-lagrangian-particles).

Version 0.2.1 (2026-10-22). See [docs/CHANGELOG.md](docs/CHANGELOG.md).

> **Status: research code.** The model has not been validated against
> experiments, and no parameter value is claimed to be calibrated for any
> material. It must not be used for clinical decisions, diagnosis, or the
> design of medical devices. Interfaces change between releases. The current
> build runs two-dimensional planar cases only, in serial, with solids that are
> not bonded to the wall. Read [docs/LIMITATIONS.md](docs/LIMITATIONS.md).

## Features

- **`phaseClotAxisymmetricFluid`**, a `foamRun` solver module derived from
  OpenFOAM 13's `incompressibleFluid` (the name is historical; see the status
  note).
- **Two velocities.** The interstitial fluid velocity `U` and the network
  velocity `Vs`, coupled by a Kozeny-Carman drag evaluated at the network's
  intrinsic density, with mixture continuity for the shared pressure.
- **Solid as transported content.** The solid is carried as two
  contents (core and shell) with a diffuse edge, carried by flux-corrected
  transport that keeps them non-negative and conserved.
- **Finite-strain network.** The elastic left Cauchy-Green tensor is
  transported on the fixed mesh. The deviatoric stress is neo-Hookean, or an
  optional Valanis-Landel trilinear law, and a network pressure resists
  compaction and dilation.
- **Damage and rupture.** Progressive damage above an onset stretch, terminal
  rupture at a critical stretch or by a volumetric tear, release over a set
  time, and broken network carried as a uniaxial fibre until released. Torn
  network is debris that transmits no tension. A phase-field fracture damage
  can remove solid material.
- **Kelvin-Voigt network viscosity**, solved implicitly.
- **Suspended species as a concentration field** (platelets in the supplied
  cases): transport, and deposition localised at the solid surface with a
  shear-dependent adhesion speed (deposition is switched off in the supplied
  cases).
- **One block-coupled solve per step** for `(Ux, Uy, Vsx, Vsy, p)`, with Intel
  MKL PARDISO or SuiteSparse UMFPACK.
- **Derived time-step bounds** for stability and declared accuracy, each
  logged every step with the one that binds.
- **Restart** from any full write, with the solver's internal state
  persisted.
- **Case generator, Colab runner and test suite.** Cases are generated from
  one controls file; Colab runs a pinned, content-verified release; the
  offline test suite needs no OpenFOAM.

The equations are in [docs/MODEL.md](docs/MODEL.md).

## Roadmap: Lagrangian particles

The next goal is particle-laden flow that interacts with a deformable solid,
where particles strike, load and deform a viscoelastic or plastic material. A
further goal is particle flow with heat transfer for energy systems such as
solar particle receivers. **This release contains no particle solver, no
plasticity model, no heat transfer and no GPU code.** The planned solver joins three existing
projects by the same author:

| Project | What it provides |
| --- | --- |
| viscoELFoam (this repository) | Eulerian fluid and viscoelastic solid network in OpenFOAM 13 |
| [FluiDEM](https://github.com/alirezakianim/FluiDEM) (2023) | GPU discrete element method (CUDA): particle-particle and particle-wall contact, conduction, ray-based radiation, and force and energy exchange with a CFD solver (ANSYS Fluent) |
| [FBSI](https://github.com/alirezakianim/FBSI) (2026) | particle-to-cell mapping on any mesh ([doi:10.1016/j.cma.2026.119161](https://doi.org/10.1016/j.cma.2026.119161)) |

| Step | Status |
| --- | --- |
| Source-term interface: the fluid momentum equation accepts OpenFOAM `fvModels`, which OpenFOAM's own Lagrangian `clouds` use | in the code, not yet tested with particles |
| Particles carried by the fluid through OpenFOAM `clouds`, one-way and then two-way | planned |
| GPU particles from FluiDEM coupled to OpenFOAM, with FBSI mapping | planned |
| Contact between particles and the deformable solid, with plastic deformation | planned |
| Particle heat transfer for solar receivers | planned here; conduction and radiation models exist in FluiDEM |

## Supplied cases

The case series in this repository models one material of this class: a blood
clot, a fibrin network in an artery. This is the only material the solver has
been run on so far, and the names in the code and the dictionaries come from it.

## Requirements

- Linux with OpenFOAM 13 (the OpenFOAM Foundation release).
- A C++14 compiler, SuiteSparse (UMFPACK) headers and library, and OpenBLAS
  (recommended).
- Intel MKL 2026.1 at run time for the default block solver; without it, set
  `blockLinearSolver umfpack`.
- Python 3.10 or later (standard library) for the generator, the case scripts
  and the tests.

Details: [docs/INSTALL.md](docs/INSTALL.md).

## Build

```
source <OpenFOAM-13>/etc/bashrc
cd user-applications/phaseClotAxisymmetricFluid
./Allwmake      # wmake libso -> $FOAM_USER_LIBBIN/libphaseClotAxisymmetricFluid.so
```

`Make/options` expects the SuiteSparse headers in `/usr/include/suitesparse`
(Debian and Ubuntu: `apt-get install libsuitesparse-dev libopenblas-dev`).

## Quick start

### 1. Generate cases

```
cd cases/AM2020_planar_mural_detachment
python3 scripts/create_cases.py W_DRY_281    # one child; no argument generates all 71
```

This writes the OpenFOAM case `runs/W_DRY_281/` and `runs/matrix.json`. The
generator refuses to run if `runs/` already exists. Arguments are child ids
or series names.

### 2. Run one child locally

With OpenFOAM 13 loaded and the library built:

```
cd cases/AM2020_planar_mural_detachment
rm -rf runs
./Allrun W_DRY_281
```

`Allrun` generates the child, meshes it, writes the initial fields, runs
`foamRun` and assesses the result. `W_DRY_281` stops after 20 time steps.
`Allrun` exits with the assessor's status, 0 when at least one child is
admissible. The assessor checks the solver's build log only if it finds one
at `log.Allwmake` in the case directory (the Colab runner always writes one);
without it, the check is reported as `NOT_CHECKED` and does not change the
exit status. Without MKL, first add `blockLinearSolver umfpack;` to
`template/constant/phaseClotProperties`. Most children are long (hours of wall
time or more). See [docs/USER_GUIDE.md](docs/USER_GUIDE.md).

### 3. Run on Google Colab

The notebook `notebooks/AM2020_main_case_colab.ipynb` runs children on Colab
and stores everything in Google Drive under `MyDrive/OpenFOAM_Blood/`. Its
first cell is a text header that describes the cells, the default batch and
its launches; four code cells follow.

1. Open the notebook in Colab.
2. Run the first code cell, which mounts Google Drive.
3. In the second code cell, choose the children with `BATCH` (and `LAUNCH`
   for a batch split into several sessions) from the cell's `BATCHES` and
   `LAUNCHES` tables, then run it. The cell clones this repository at the tag
   `EXPECTED_TAG`, recomputes the repository digest and refuses unless it
   equals `EXPECTED_REPO_DIGEST`, then starts the runner
   `cases/AM2020_planar_mural_detachment/scripts/run_main_case_colab.py`.
   The runner installs the build packages, restores or builds OpenFOAM 13
   (a first build can take hours; the result is cached in Drive), installs
   MKL, builds the solver, runs the children through `Allrun` and archives
   the run.
4. The third code cell prints the assessor's tables; the fourth zips the run
   and downloads it.

No GitHub token is needed: the repository is public, so the clone is
anonymous. If a Colab secret named `GITHUB_TOKEN` exists (with notebook access
on), the clone uses it instead, which can help when GitHub limits anonymous
clones. The token is never printed, and a wrong or expired one makes the
clone fail.

A launch that continues over several sessions starts cold in its first
session (`RESTART_FROM = ''`). For each later session, set `RESTART_FROM` to
the previous session's `case-after-run-*.tar.gz` on Drive. The runner
restarts each child from its last full write, and refuses the session if the
regenerated dictionaries differ from those of the session that wrote it.

The pins in the notebook point to the release it was built for. To run a
modified tree, push it to a repository you control, tag it, and set
`REPO_URL`, `EXPECTED_TAG` and `EXPECTED_REPO_DIGEST`; the digest is computed
by the notebook's own `repo_digest` function (the block between
`# >>> repo_digest` and `# <<< repo_digest` in the second code cell) over
`tools/manifest.txt`. A private repository also needs the `GITHUB_TOKEN`
secret, holding a token with read access to its contents. The notebook is the
author's working notebook: its batch tables carry working notes and are best
read as worked examples.

## Repository layout

```
user-applications/phaseClotAxisymmetricFluid/   the solver module (wmake libso)
    phaseClotAxisymmetricFluid.{H,C}            the solver
    clotWallAdhesionFvPatchVectorField.{H,C}    wall-adhesion condition for Us
    blockCoupledKernel.H                        block-coupled step (UMFPACK, PARDISO)
    dtBoundKernel.H                             time-step bounds
    damagePartitionKernel.H, fibreReleaseKernel.H,
    networkPressureKernel.H, skeletonLawKernel.H header-only kernels
user-applications/beTransport/                  transport of the elastic strain be
user-applications/plateletContent/              free-platelet transport and transfer
cases/AM2020_planar_mural_detachment/           main case: controls, template, Allrun,
                                                generator, assessor, Colab runner, dry run
cases/AM2020_mural_geometry_gate/               geometry, mesh and initialiser it imports
cases/AM2020_straight_tube_growth_mechanics_smoke/template/
                                                dictionaries read by the geometry generator
cases/AM2020_paper_cylinder_platelet_initial_condition_gate/scripts/
                                                Colab bootstrap (packages, OpenFOAM)
cases/ARCHIVED_CASES.json                       registry of retired cases
notebooks/AM2020_main_case_colab.ipynb          Colab notebook
scripts/                                        checks, kernel tests, analysis and scorers
tools/manifest.txt, tools/sync_from_workspace.py file manifest and test runner
docs/                                           documentation
tests/README.md                                 how to run the tests
```

The generators, the case scripts and the checks find one another by relative
path. Keep the layout.

## Configuration

A case is configured by `constant/phaseClotProperties`, read once at
start-up. `timeScale`, `momentumPressureCoupling blockCoupled` and the network
viscosity (`networkViscosity kelvinVoigt` with `networkViscosityTau`) are
required, the physical parameters have documented defaults, and any value
the solver does not implement is refused by name. Options removed in earlier
releases are refused as well, and this release does not reproduce their
behaviour. Every entry, the requirements on `controlDict`, `fvSchemes` and
`fvSolution`, and the wall condition are listed in
[docs/USER_GUIDE.md](docs/USER_GUIDE.md).

## Outputs

- **Fields** at every write time: besides `U`, `p` and `phi`, the network
  velocity `Vs`, the contents `thetaC` and `thetaH`, the elastic strain `be`,
  the stress `sigmaElastic`, the drag `clotDrag`, the permeability `poroPerm`,
  the damage fields and the platelet fields
  ([docs/USER_GUIDE.md](docs/USER_GUIDE.md#9-fields)).
- **Log lines** tagged `PHASE_CLOT_*`, with `key=value` pairs: the
  configuration at start-up, and every step the time-step bounds
  (`PHASE_CLOT_DT`), the block solve (`PHASE_CLOT_S19`), the load ratio
  (`PHASE_CLOT_LAMBDA`), rupture and balances.
- **Per child** (`Allrun`): `log.*` for each step, `run-exit-code.txt` and
  `log.wallTime` in `runs/<child>/`.
- **Per case**: the assessor's `postProcessing/mainCase/result.json`.
- **On Colab**: `MyDrive/OpenFOAM_Blood/runs/<run id>/`, holding the complete
  case after the run as `case-after-run-*.tar.gz`, an unpacked copy without
  time directories, the environment record and the assessor's result.

## Tests

The offline suite needs Python, a C++ compiler and SuiteSparse, not OpenFOAM:

```
python3 tools/sync_from_workspace.py --check-only
```

It copies the manifest files into an empty temporary directory and runs 56
steps there: case generation, guards on the solver source with planted
defects, and the numerical kernels compiled from the solver's own headers. It
does not compile the solver against OpenFOAM or run a case. See
[docs/VERIFICATION.md](docs/VERIFICATION.md) and
[tests/README.md](tests/README.md).

## Documentation

| Document | Contents |
| --- | --- |
| [docs/INSTALL.md](docs/INSTALL.md) | OpenFOAM, SuiteSparse, MKL, building, checking the installation |
| [docs/USER_GUIDE.md](docs/USER_GUIDE.md) | cases, generation, running, restart, dictionary entries, log lines, fields |
| [docs/MODEL.md](docs/MODEL.md) | governing equations and constitutive laws, with sources |
| [docs/NUMERICS.md](docs/NUMERICS.md) | the time step, transport schemes, block solve, time-step bounds, restart |
| [docs/VERIFICATION.md](docs/VERIFICATION.md) | what each test checks and how to run it |
| [docs/LIMITATIONS.md](docs/LIMITATIONS.md) | status, scope, model limitations, known open issues |
| [docs/CHANGELOG.md](docs/CHANGELOG.md) | changes by release, and the tags a release carries |

## Citation

If you use this software, please cite it as described in
[CITATION.cff](CITATION.cff), and cite the published work the model builds
on, listed in [docs/MODEL.md](docs/MODEL.md#16-sources), in particular
M. Čapek (2020), *Applications of Mathematics* 65(4), 447-481,
doi:10.21136/AM.2020.0056-19.

## Licence

GNU General Public License v3.0 ([LICENSE](LICENSE)). The solver is a module
for OpenFOAM, which is itself distributed under the GPL v3. Intel MKL, which
the default block solver loads at run time, is not part of this repository
and is distributed under Intel's own terms.

## Contributing and issues

Questions and bug reports are welcome as GitHub issues. Please give the
release tag or commit, the child or case, the command you ran, and the
`PHASE_CLOT_*_CONFIG` lines and the last lines of
`log.phaseClotAxisymmetricFluid`. Before proposing a change to the solver,
run the test suite. Changes to the solver in this repository come with a
guard or kernel test that fails without them; a proposed change should do
the same.
