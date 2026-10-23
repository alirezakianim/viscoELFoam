# User guide

How to generate and run cases with the solver module, what the dictionary
entries do, and what the solver writes. Install the module first
([INSTALL.md](INSTALL.md)). The equations are in [MODEL.md](MODEL.md) and the
discretisation in [NUMERICS.md](NUMERICS.md).

Contents:

1. [Workflow](#1-workflow)
2. [The case directories](#2-the-case-directories)
3. [Generating children](#3-generating-children)
4. [Running children](#4-running-children)
5. [Restarting](#5-restarting)
6. [`constant/phaseClotProperties`](#6-constantphaseclotproperties)
7. [Other case files](#7-other-case-files)
8. [Log lines](#8-log-lines)
9. [Fields](#9-fields)

## 1. Workflow

The repository does not ship ready-to-run case directories. A case series is
described in one controls file, and a generator writes one OpenFOAM case
directory, a *child*, per entry:

```
constant/mainCaseControls.json  --create_cases.py-->  runs/<child>/   (one OpenFOAM case each)
runs/<child>/  --Allrun-->  mesh, initial fields, foamRun, logs
runs/          --assess_case.py-->  postProcessing/mainCase/result.json
```

All paths in this guide are relative to the repository root unless stated.
The generators, the initialisers and the checks find one another by relative
path, so keep the directory layout as it is.

## 2. The case directories

| Path | Contents |
| --- | --- |
| `cases/AM2020_planar_mural_detachment/` | The main case: `constant/mainCaseControls.json` (the controls), `constant/yGate/` (pre-built Y-bifurcation meshes), `template/` (the dictionaries every child starts from), `Allrun`, and `scripts/` (the generator `create_cases.py`, the assessor `assess_case.py`, the restart driver `restart_driver.py`, the Colab runner `run_main_case_colab.py`, the offline dry run `dry_run.py`, mesh and initialisation helpers, `y_gate/`) |
| `cases/AM2020_mural_geometry_gate/` | Geometry, mesh and initialiser (`scripts/initialise_cases.py`) that the main case's generator imports |
| `cases/AM2020_straight_tube_growth_mechanics_smoke/template/` | Dictionaries read by the mural-geometry generator; listed in `cases/ARCHIVED_CASES.json` and not runnable on its own |
| `cases/AM2020_paper_cylinder_platelet_initial_condition_gate/scripts/` | The Colab bootstrap that installs packages and restores or builds OpenFOAM |
| `cases/ARCHIVED_CASES.json` | Registry of retired cases the current solver refuses to construct |

**The series in this release.** `constant/mainCaseControls.json` defines 71
children in 10 series, all two-dimensional and planar:

| Series | Children | Geometry |
| --- | --- | --- |
| `throat_free_shell` | 33 | channel with a smooth throat, free clot |
| `throat_embolus` | 4 | channel with a throat |
| `xu2017_fig5` | 5 | channel with a wall-mounted dome |
| `s25_5a` | 11 | straight channel |
| `s25_ygate` | 2 | asymmetric Y bifurcation, flow only |
| `s25_ys794`, `s25_ys850` | 1 each | symmetric Y bifurcations, flow only |
| `s25_ys794_plug`, `s25_ys850_plug` | 6, 1 | symmetric Y with a free occlusive plug |
| `s262_wideclot` | 7 | symmetric Y with a wide free clot, pressure driven |

The `xu2017_fig5` series takes its dome-shaped clot and its wall shear rates
from Figure 5 of S. Xu, Z. Xu, O. V. Kim, R. I. Litvinov, J. W. Weisel and
M. Alber (2017), Model predictions of deformation, embolization and
permeability of partially obstructive blood clots under variable shear flow,
*Journal of the Royal Society Interface* 14, 20170441,
doi:10.1098/rsif.2017.0441.

Seventeen children name an earlier solver release in `solver_library`
(section 4); the other 54 run on this release's library. Every child that
runs on this release sets `plateletTransportOnly yes`, `alpha 0`, `k0 0` and
`coreShell no`: platelets are transported but nothing deposits, and the clot
is one material.

The controls file also holds the author's working notes on each series and
child (keys that begin with `_`, `role`, `expectation`). They record why a
child exists; they are not documentation of results.

## 3. Generating children

```
cd cases/AM2020_planar_mural_detachment
python3 scripts/create_cases.py                 # every child
python3 scripts/create_cases.py W_DRY_281       # one child, by id
python3 scripts/create_cases.py s262_wideclot   # one series
```

- Arguments are filters: a child is generated if its id or its series name
  is given. A filter that matches nothing is an error.
- The generator refuses to run if `runs/` already exists. Remove it, or work
  in a fresh copy of the case directory.
- It validates the whole controls file even when filtering, and refuses
  configurations the solver would refuse, configurations below its mesh
  resolution floors (for example fewer than four cells across the diffuse
  interface) and outputs above its size budget.
- It writes `runs/<child>/` for each selected child, with `0/`, `constant/`,
  `system/`, `child.json` (the generator's record of the child), an empty
  `case.foam` for ParaView and, for children that name `solver_library`, a
  `child.env`. `runs/matrix.json` lists what was built.

Physical parameters in the controls carry unit suffixes (`G_pa`, `k0p_m2`,
`tau_v_s`, ...), and physical times are scaled by the child's `time_scale`
when written. The generated `constant/phaseClotProperties` holds the values a
child actually runs with; read it rather than the controls.

## 4. Running children

Load OpenFOAM 13, build the library ([INSTALL.md](INSTALL.md)), then:

```
cd cases/AM2020_planar_mural_detachment
./Allrun W_DRY_281
```

`Allrun` passes its arguments to `create_cases.py` as filters (so `runs/`
must not exist), runs every child in `runs/matrix.json`, and finally runs
`scripts/assess_case.py` on the case. For each child, inside `runs/<child>/`,
it runs in order, stopping the child at the first failure:

1. `blockMesh`
2. `scripts/apply_throat.py . constant/throatProfile.json` (throat children
   only; bends the mesh to the throat profile)
3. `checkMesh`
4. `scripts/y_gate/y_mesh_gate.py . --blockmesh-exit 0` (Y children only;
   checks the `checkMesh` report and the mesh against the child's mesh
   specification)
5. `postProcess -func writeCellCentres -time 0` and
   `postProcess -func writeCellVolumes -time 0`
6. the initialiser: `cases/AM2020_mural_geometry_gate/scripts/initialise_cases.py .`,
   or `scripts/y_gate/y_initialise.py .` for Y children; it writes the clot
   shape as the profile `0/c` (+1 in blood, -1 in clot), sets `0/w` to 1 and
   `0/Dg`, `0/H`, `0/U` and `0/Us` to zero, and writes `0/shell` for a core
   and shell clot
7. `scripts/seed_stage2_content.py .`, which converts `0/c` (and `0/shell`,
   if present) into the contents `0/thetaC` and `0/thetaH` with
   `theta = phi0 max((1 - c)/2, 0)`
8. `scripts/seed_theta_peak.py .` (children with `constant/seedTheta.json`
   only)
9. `scripts/restart_driver.py` (only when restarting, see below)
10. `foamRun`, with its output in `log.phaseClotAxisymmetricFluid`

Each child's directory then holds `log.*` files for every step,
`run-exit-code.txt` (the solver's exit status) and `log.wallTime`. A failed
set-up step writes its exit status to `run-exit-code.txt` and the next child
starts.

Two kinds of children need a helper running beside `foamRun`, which `Allrun`
starts automatically: children whose `controlDict` declares `stopAfterStep`
(stopped after a set number of steps by `scripts/step_stop_watcher.py`) and
children whose `controlDict` declares `stopWatcher`
(`scripts/clot_free_watcher.py`). Run such children through `Allrun`.

**Environment variables.**

- `AM2020_CONCURRENCY` (default 1): the number of children run at once. Each
  child stays a serial OpenFOAM run.
- `AM2020_RESTART_FROM`: see [Restarting](#5-restarting).
- `PHASE_CLOT_MKL_RT`: the MKL runtime library to load for the default
  `blockLinearSolver pardiso` ([INSTALL.md](INSTALL.md#4-intel-mkl-optional)).

**Children on an earlier library.** A child whose controls name
`solver_library` (`s22`, `p2prime`, `baseline` or `s26`) reproduces an
earlier release's physics. Its `child.env` requires the matching variable
(`PHASE_CLOT_S22_LIBBIN`, `PHASE_CLOT_P2PRIME_LIBBIN`,
`PHASE_CLOT_BASELINE_LIBBIN` or `PHASE_CLOT_S26_LIBBIN`) to name a directory
holding that release's `libphaseClotAxisymmetricFluid.so`, and refuses
otherwise (exit 97 or 98, the child is not solved). The repository's
published history starts at 0.2.1, so the source of those releases is not
published, and a clone can run only the 54 children on the current library
([INSTALL.md](INSTALL.md#7-libraries-of-earlier-releases)).

**Cost.** Most children are budgeted at hours of wall time per session
(`wall_budget_h` in the controls, enforced by the `wallBudget` function
object, which stops the run with a write), and some continue over several
sessions by restarting. The `W_DRY_*` children stop after 20 steps and are a
practical first run.

**Assessment.** `python3 scripts/assess_case.py .` (run by `Allrun`) reads
every child's logs and fields and writes
`postProcessing/mainCase/result.json`, with an admissibility verdict per
child and the series' tables. `Allrun` exits with the assessor's status. It
is 1 when no child is admissible, or when the solver build log
`log.Allwmake` in the case directory is empty or reports an error (the Colab
runner always puts one there). Without `log.Allwmake`, as in a local run,
the compile check is reported as `NOT_CHECKED` (`library_compile_check` in
the result) and does not change the exit status. To have a local build
checked, save its output there, for example
`./Allwmake > ../../cases/AM2020_planar_mural_detachment/log.Allwmake 2>&1`
from the solver directory.

## 5. Restarting

A child can continue from a previous run's full write:

```
export AM2020_RESTART_FROM=/path/to/previous/runs   # one directory per child: <child>/<time dirs>, constant/, system/
./Allrun W_281
```

For each child, `Allrun` then calls
`scripts/restart_driver.py restart . --source "$AM2020_RESTART_FROM/<child>" --apply`
after the set-up steps. The driver picks the latest time directory that is a
full write (it contains `w`) and intact (every file complete), refuses when
the source carries `constant/` and `system/` that differ from the regenerated
ones (run-control entries apart), copies the directory in, and sets
`startFrom startTime; startTime <time>;`. It never uses `latestTime`.
`restart_driver.py --help` lists its options. What the solver restores is
described in [NUMERICS.md](NUMERICS.md#6-restart).

## 6. `constant/phaseClotProperties`

The solver module reads this dictionary once, at construction, and refuses
any value it does not implement and any combination it cannot honour; the
messages name the key. Start from a generated child's dictionary.

### Required

| Key | Units | Meaning |
| --- | --- | --- |
| `rho` | kg/m3 (dimensioned) | density |
| `nu` | m2/s (dimensioned) | kinematic viscosity used by the module (drag, shear rate); keep it equal to `nu` in `constant/physicalProperties` |
| `D` | m2/s (dimensioned) | platelet diffusivity of the `w` field |
| `alpha` | m2/s (dimensioned) | coefficient of the diagnostic interface speed `Vn` |
| `k0` | m/s (dimensioned) | base adhesion speed |
| `etaP` | s (dimensioned) | scale of the diagnostic field `clotPenalty` |
| `gradFloor` | 1/m (dimensioned) | floor on the gradient in the interface normal |
| `qFloor` | - (dimensioned) | floor on `|q|` in the platelet ratio |
| `timeScale` | - | `t_sim/t_phys`; no default; `1.0` for an unscaled case |
| `momentumPressureCoupling` | word | must be `blockCoupled` (the default `segregated` is refused) |
| `networkViscosity` | word | `kelvinVoigt`, or `none` together with `sensitivityLimit tanDelta0` |
| `networkViscosityTau` | s | required with `kelvinVoigt`; at least `timeScale * 5e-4` |

`sensitivityLimit` has one value, `tanDelta0`, which labels a run without
network viscosity (`networkViscosity none`); it is refused together with
`kelvinVoigt`.

### Block solve

| Key | Default | Meaning |
| --- | --- | --- |
| `blockLinearSolver` | `pardiso` | `pardiso` (Intel MKL, loaded at run time) or `umfpack` |
| `blockSolverThreads` | 0 | solver threads; with PARDISO, 0 uses `MKL_NUM_THREADS` if set, else the physical cores; with UMFPACK, a positive value sets the OpenBLAS threads |
| `blockSolverReproducible` | `true` | MKL conditional numerical reproducibility (PARDISO) |

### Network and material

| Key | Default | Meaning |
| --- | --- | --- |
| `skeletonVolumeFraction` | 0.01 | `phi0`, nominal solid fraction of deposited network (must be > 0) |
| `G` | 58.6 Pa | shear modulus (shell modulus with `coreShell yes`) |
| `poissonRatio` | 0.12 | Poisson ratio; sets the bulk modulus in the phase-field fracture energy |
| `k0p` | 3.5e-14 m2 | permeability at the deposited density |
| `coreShell` | `no` | two materials, blended by the `shell` field |
| `Gcore`, `Gccore`, `k0pcore` | the shell values | core modulus, toughness and permeability |
| `materialLabelBasis` | `transportedLabel` | `contentComposition` derives the label from the contents (needs `coreShell yes`) |
| `skeletonLaw` | `shipped` | `shipped` (neo-Hookean deviator) or `valanisLandelTrilinear` |
| `skeletonLawCoeffs` | - | `{ E1; E2; D1; D2; kappa; }`, required with `valanisLandelTrilinear`; then `G = E1/2` and `networkPressureCoeff = kappa` exactly |
| `networkPressureCoeff` | 1.0 | `K_n`, network bulk modulus in units of `g_D G` |
| `phiSMax` | 0.6 | pole of the network pressure under the shipped law (must exceed `skeletonVolumeFraction`) |
| `networkPressureWeight` | `depositedOccupancy` | `depositedOccupancy` or `networkPresence` (`contentRatio` is refused with `blockCoupled`) |
| `residualChi` | 0.0 | indicator scale of the network fringe: below it the network row is regularised, below half of it a cell has no network row, and it scales network presence and memory; must be > 0 for `networkPresence` |
| `residualPhiS` | 1e-4 | scale of the regularisation drag `K_res` |
| `skeletonSolidFloor` | 1e-4 | floor of the deviatoric stress weight |
| `depositionContentCap` | `phiSMax` | content above which a cell accepts no deposit; in (0, 1) |
| `beRelaxRate` | 1e6 1/s | relaxation rate of `be` where no intact network is present |
| `beCorrectors` | 3 | sweeps of the explicit `be` stretch per step |
| `nPhaseCorrectors` | 1 | passes of the content transport and deposition per step |

### Damage and rupture

| Key | Default | Meaning |
| --- | --- | --- |
| `networkDamageOnsetStretch` | 2.105 | `lambda_f`, onset of progressive damage (> 1) |
| `networkDamageStretchScale` | 1.0 | `Delta lambda_f` (> 0) |
| `networkCriticalStretch` | 2.8 | `lambda_c`, terminal rupture (> `lambda_f`) |
| `networkReleaseTime` | `timeScale * 3.3e-4` s | release time of broken network (> 0) |
| `volumetricTearRatio` | 21.95 | `R_c` of the volumetric tear (> 1) |
| `Gc` | 1.0 J/m2 | fracture toughness of the phase-field damage `Dg` |
| `ell` | 2.6e-4 m | phase-field length |
| `etaRes` | 1e-6 | residual stiffness in `g_D` |
| `DgDetach` | 0.95 | `Dg` above which clot content is removed |

### Platelets

| Key | Default | Meaning |
| --- | --- | --- |
| `plateletTransportOnly` | `no` | `yes` switches deposition off |
| `plateletAdhesionSpeed` | -1 | fixed adhesion speed for deposition (m/s); negative uses the shear-dependent speed; 0 is refused |
| `plateletYield` | `vP` | deposited volume per platelet-equivalent (m3, > 0) |
| `vP` | 1e-17 m3 | declared volume per platelet-equivalent |
| `plateletDiffusivity` | 0 | diffusivity of the free platelets `nP` (m2/s, >= 0) |
| `gammaLow`, `gammaHigh` | 3000, 8000 1/s | shear-rate thresholds of the enhancement |
| `enhancementMax` | 20 | maximum enhancement |
| `clotErosionRate` | 0 | erosion coefficient of the diagnostic `Vn` (0 = off) |
| `clotErosionTauPa` | 3.0 Pa | erosion threshold stress |

### Time step

| Key | Default | Meaning |
| --- | --- | --- |
| `beAccuracyEpsilon` | 1e-2 | `epsilon` of the accuracy bounds; in (0, 5e-2] |
| `elasticCourant` | 0.5 | coefficient of the logged shear-wave limit `dtWave` |
| `elasticRelaxCourant` | 0.2 | coefficient of the logged limits `dtKV`, `dtKVTangent` |
| `elasticCourantModulus` | `constant` (`tangent` under the Valanis-Landel law) | modulus of the logged `dtWave`; `tangent` is refused under the shipped law |

### Walls and release (inactive in this release)

These keys feed the wall bond, the bond hold and the `released` field. The
block-coupled step refuses bonded walls, so they have no effect on the
solution in this release: `bondHoldDilation` (default -1), `bondHoldPenalty`
(0), `releaseSupportLimit` (0), `releaseSupportSweeps` (400),
`releaseCoreExempt` (`true`).

### Read but without effect

`penaltyExponent` (default 1) shapes only the diagnostic `clotPenalty`.
`biharmonicCourant`, `skeletonDivergenceRun`, `fsiRelaxation` and
`permeabilityFloor` are read and do not change the solution.
`skeletonPinExponent` (default 8) must be at least 1 and is only logged.
`plateletBindRate` (default 0) must be non-negative and is only logged.
`projSiteLog` (default `no`) adds diagnostic lines and is refused in
parallel. `mobility` is accepted only as 0. `plateletAttempt` must be 0.
Generated dictionaries also contain `epsilonC` and `clipPhaseField`, which
the solver does not read.

### Refused keys

- **Built in.** These 78 entries were options of earlier releases; the solver
  now runs one value and refuses the key whatever it is set to:
  `advectReleased`, `beDetRenormalise`, `beFluxConsistentGradU`,
  `beRelaxBasis`, `beStretchGradient`, `beTermDiagnostic`,
  `beTraceFreeSource`, `blockCoupledLumen`, `blockFaceInverse`,
  `bondHoldCarrier`, `bondHoldTaper`, `clotMechanics`, `constitutiveModel`,
  `contentModel`, `contentOperator`, `contentTransportScheme`, `cplusOrder`,
  `damageTransport`, `dragDriver`, `dragOccupancyBasis`, `elasticCoupling`,
  `elasticStabilityStiffness`, `eulerianBrinkman`,
  `eulerianMaterialFluxIsPhi`, `eulerianSolid`, `explicitStabilityBounds`,
  `faceConsistentElasticForce`, `fibreArithmetic`, `fibreSlack`,
  `finiteStrain`, `frozenPendingPressure`, `fsiAitken`, `fsiSweepTrace`,
  `growthClosure`, `interfaceDepletionModel`, `materialCarrierBlend`,
  `networkDamageProgressive`, `networkPressureDamage`,
  `networkPressureForce`, `networkPressureModel`,
  `networkPressureReference`, `networkRupture`, `operatorAudit`,
  `operatorLocalisationAudit`, `permeabilityModel`, `phaseDeltaBasis`,
  `phaseFieldMaterialVelocity`, `phaseFluidFractionBasis`,
  `phaseForceBasis`, `phaseGrowthDriver`, `phaseIndicatorBasis`,
  `phaseLimiterBasis`, `phaseMomentumFluxBasis`, `phaseNormalBasis`,
  `phasePlateletFluxBasis`, `phaseWeightBasis`, `plateletBindLocalisation`,
  `plateletCarrierArchive`, `plateletContentFormulation`,
  `plateletContentModel`, `plateletFluxConsistent`,
  `plateletFluxConvention`, `plateletOuterForceReject`,
  `plateletOuterTransactions`, `releasedCarrier`, `shearEnhancementModel`,
  `skeletonDiffuseDomain`, `skeletonFloorBasis`, `skeletonMomentumForm`,
  `skeletonPressureForce`, `skeletonResidualDiagnostic`,
  `skeletonWallFace`, `stressFaceTransmission`, `stronglyCoupledFSI`,
  `twoVelocitySkeleton`, `unlocalisedPhaseWeightsAccepted`,
  `vnCapEnabled`, `wallPatchSplit`.
- **Deleted.** These 22 entries are no longer read and are refused:
  `fsiNormProbeFraction`, `fsiOmegaMax`, `fsiOmegaMin`, `fsiTolerance`,
  `k1`, `materialCourant`, `materialDeltaTMin`, `nFSICorrectors`,
  `nMaterialFloorSteps`, `nSkeletonCorrectors`, `nSkeletonDivergedSteps`,
  `nStaggeredCorrectors`, `operatorAuditEvery`, `phi0`,
  `releasedAmbientQ`, `releasedMaskDilation`, `releasedMaskLimit`,
  `releasedMaskSweeps`, `skeletonDivergenceGrowth`,
  `skeletonFixedPointTolerance`, `skeletonImplicitFactor`,
  `skeletonUsBound`.
- **Also refused:** `skeletonPinStart`, `skeletonDiluteDragRate` above 0.

A run made with an earlier option value cannot be reproduced with this
release, and releases before 0.2.1 are not published (see
[CHANGELOG.md](CHANGELOG.md#release-tags)).

## 7. Other case files

**Mesh.** Two-dimensional, x-y, one cell in z, with `empty` front and back
patches. Patches named `inlet` and `outlet` are required, and at least one
patch must be of type `wall`.

**`0/`.** The solver requires `U`, `p` and `w`. In practice a case also
supplies `thetaC`, `thetaH` and `nP` together (without them the solver seeds
no clot). `Us` carries the wall condition `clotWallAdhesion` in the generated
cases. Every other field is created by the solver and read if present
(restart). `0/c` is an input to the case scripts; the solver reads neither
`0/c` nor `0/muC`.

**`constant/physicalProperties` and `constant/momentumTransport`.** As for
`incompressibleFluid`: `viscosityModel constant` with `nu`, and
`simulationType laminar`.

**`system/controlDict`.**

- `application foamRun; solver phaseClotAxisymmetricFluid;
  libs ("libphaseClotAxisymmetricFluid.so");`
- `adjustTimeStep yes` with `maxCo` and `maxDeltaT`; the solver adds its own
  bounds ([NUMERICS.md](NUMERICS.md#5-time-step-control)).
- A function object of type `setTimeStep` is refused.
- Integer-typed OpenFOAM entries, such as `stopTime` of a `stopAtClockTime`
  function object, must be written as integers.
- The generated cases write `writePrecision 17`, stop at a wall-clock budget
  with the `wallBudget` (`stopAtClockTime`) function object, and record inlet
  and outlet flux and pressure with `surfaceFieldValue` function objects.

**`system/fvSchemes`.**

- `div(phiFluidFlux,U)` and `div(phiSkelFlux,Vs)` must start with `bounded`.
- `div(phiReleased,c)` must be present and spelled `bounded Gauss <scheme>`;
  `div(phiReleased,Wp)` must not be present.
- `ddt(thetaPending)`, `ddt(thetaTaut)`, `ddt(thetaPendingB)` and
  `ddt(thetaPendingP)` must resolve to `Euler`.
- The generated cases use `default none` in `divSchemes`, so every scheme
  the solver names must be listed. Copy a generated `fvSchemes`.

**`system/fvSolution`.**

- `Vs` and `VsFinal` entries are required, and must not use a solver for
  symmetric matrices only (`PCG`, `PPCG`, `PPCR`).
- `thetaPending`, `thetaTaut`, `thetaPendingB`, `thetaPendingP` and their
  `Final` entries must be one identical fixed-sweep entry: `smoothSolver`
  with `symGaussSeidel` or `GaussSeidel` and `minIter 3; maxIter 3;`.
- `PIMPLE { nNonOrthogonalCorrectors }` may not be 1. The generated cases use
  `nOuterCorrectors 1` and `nNonOrthogonalCorrectors` 0 or 2.

**The wall condition `clotWallAdhesion`** (on `Us`): `adhesiveStrength`
(Pa, required), `sigma` (stress field name; the generated cases use
`sigmaElastic`), `q` (default `q`), `bonded` and `injury` (per-face states;
`uniform 0` in the generated cases), `clotThresholdQ` (default 0.5) and
`armed`. See the header of
`user-applications/phaseClotAxisymmetricFluid/clotWallAdhesionFvPatchVectorField.H`.

## 8. Log lines

The solver writes tagged lines to standard output, captured by `Allrun` in
`log.phaseClotAxisymmetricFluid`. Each starts with `PHASE_CLOT_` and carries
`key=value` pairs, so it can be extracted with `grep`. The solver prints about
a hundred tags; the most useful are below. The full list is
`grep -ohE 'PHASE_CLOT_[A-Z0-9_]+' user-applications/phaseClotAxisymmetricFluid/phaseClotAxisymmetricFluid.C | sort -u`.

**At start-up**, one line each, echoing the configuration the solver built:
`PHASE_CLOT_CONFIG` (network pressure and regularisation),
`PHASE_CLOT_MATERIAL` (moduli and permeabilities, core cells),
`PHASE_CLOT_CONSTITUTIVE`, `PHASE_CLOT_S12_CONFIG` (drag at the reference
density), `PHASE_CLOT_S16_CONFIG` (rupture law), `PHASE_CLOT_S19_CONFIG`
(block solver, threads, MKL version, CPU), `PHASE_CLOT_S23_CONFIG` (torn set),
`PHASE_CLOT_S25_CONFIG` (time scale, release time, viscosity time and floor,
deposition cap, skeleton law), `PHASE_CLOT_S26_CONFIG` and
`PHASE_CLOT_S261_CONFIG` (time-step bounds), `PHASE_CLOT_FREEPLATELET_CONFIG`,
`PHASE_CLOT_CONTENT_INIT`, and `PHASE_CLOT_S25_RESTART` (`state=seeded` on a
cold start, `state=restored` on a restart).

**Every step:**

| Tag | Contents |
| --- | --- |
| `PHASE_CLOT_DT` | the step, every time-step bound and the binding one (`binder=`); see [NUMERICS.md](NUMERICS.md#reading-phase_clot_dt) |
| `PHASE_CLOT_S19` | the block solve: solver, timings, matrix size, residuals, continuity error, `qInlet`, `qOutlet` |
| `PHASE_CLOT_LAMBDA` | load ratios `lambdaClot`, `lambdaDom` and the modulus used |
| `PHASE_CLOT_RUPTURE` | newly ruptured cells, ruptured content fraction, largest intact and ruptured stretch |
| `PHASE_CLOT_S23` | torn cells and faces, volumetric and stretch tear events, the drained-reference ratio `R` |
| `PHASE_CLOT_S23_EVENT` | one line per tear event: cell, position, branch, stretch, damage |
| `PHASE_CLOT_S16`, `PHASE_CLOT_S17`, `PHASE_CLOT_S17B` | the damage partition, the pending fibre and fibre slack |
| `PHASE_CLOT_CONTENT_BALANCE` | content volume, boundary flux, transfer, removal and the balance residual |
| `PHASE_CLOT_CONTENT_FCT` | limiter statistics of the content transport |
| `PHASE_CLOT_FREEPLATELET` | free-platelet transport and deposition |
| `PHASE_CLOT_PHASE_BOUNDS`, `PHASE_CLOT_PHASE_INDICATOR` | range of `q` and of the indicator |
| `PHASE_CLOT_EULERIAN` | `be` positivity, largest stretch, determinant error |
| `PHASE_CLOT_NETWORK` | solid fraction and network pressure ranges |
| `PHASE_CLOT_SKELETON_VELOCITY` | `Vs` against `U` in the clot and in the whole field |
| `PHASE_CLOT_REFI` | the passive intact reference |
| `PHASE_CLOT_COST` | wall-clock time per part of the step |
| `PHASE_CLOT_DEBOND` | wall bond state of the `clotWallAdhesion` condition |

**On events:** `PHASE_CLOT_DETACHMENT` (content removed by the phase-field
damage).

## 9. Fields

Written at every write time, besides OpenFOAM's `U`, `p` and `phi`:

| Group | Fields |
| --- | --- |
| Velocities and fluxes | `Vs` (network velocity), `phiFluidOwn`, `phiSkelOwn` (phase fluxes), `Us` (passive displacement) |
| Contents and indicators | `thetaC`, `thetaH`, `thetaNetRef`, `thetaNetRefIntact`, `q`, `phiSkel`, `shell`, `phaseNormal`, `interfaceDelta`, `deltaTheta`, `phaseGradient` |
| Network | `be`, `sigmaElastic`, `Gfield`, `Gcfield`, `poroPerm` (intrinsic permeability), `clotDrag` (drag `K`, 1/s) |
| Damage | `ruptured` (`d`), `thetaIntact`, `thetaPending`, `thetaBroken`, `thetaTaut`, `thetaPendingB`, `thetaPendingP`, `pendingAxis`, `pendingStretch`, `pendingB`, `pendingPressure`, `Dg`, `H` |
| Platelets | `w`, `Wp`, `e`, `nP`, `NP`, `epsP`, `shearPa`, `shearRate`, `adhesionEnhancement`, `adhesionSpeed`, `adhesionSpeedEff` |
| Diagnostic only | `Vn`, `clotPenalty`, `plateletLossCoeff`, `released`, `bondHold`, `skelElasticForce`, `skelPressForce` |
| Solver state | `uniform/phaseClotState` |

Notes for post-processing:

- `U` is the fluid's interstitial velocity and `Vs` the network's; `Us` is a
  displacement. Colour by the indicator `q` (or `thetaC + thetaH`) to see
  where the clot is.
- `clotDrag` and `poroPerm` span many decades; view them on a logarithmic
  scale.
- Extract returned archives on a case-sensitive file system: some cases hold
  both `c` and `C` files.
