# Changelog

Newest first. Stage labels (S19a, S21, ...) are the development stages named
in the source comments and in some log keys.

## Release f106d2b5 (2026-11-17): the clot's elastic force as one sum of face tractions; restart probes (BATCH 90)

### Solver

- The elastic force of the clot skeleton is now one Gauss sum of one face
  traction (stages S31 and S32). Summed over the clot body it equals the
  tractions on the body's boundary, so the body receives no net force from
  its own stress. Three terms broke that sum before: slip walls carried
  shear, open patches carried traction, and a torn face lost force instead
  of traction.
  - The pressure part and the deviatoric part of the stress cross a face
    with the same series weight.
  - A torn face carries its contact value only. A wall face carries contact
    pressure only, and the implicit tangent pair drops its wall coefficient
    on a face whose traction is zero.
  - Each step prints a `PHASE_CLOT_S31` record with the residual of the sum,
    and the assessor reads it.
- The direct solver of the block-coupled step keeps its analysis from one
  time step to the next (stage S30).
- The segregated pressure-velocity path is deleted, with the members and the
  thirteen log records that only it used (about 2,200 lines).
  `momentumPressureCoupling` accepts `blockCoupled` only, as before, and
  `segregated` is still refused at start-up.
- Members that nothing read and intermediate values that were overwritten
  are removed. No result changes.

### Cases and pipeline

- New restart probes `MCA_RS_A` and `MCA_RS_B`. Each restarts this release
  from a saved state of an earlier `MCA_S29` run (0.0242 s and 0.04196 s)
  and advances 75 steps, so the new force is compared with the old run at
  the same state. They need that run's saved state (`RESTART_FROM` in the
  notebook).
- The notebook's default is `BATCH = 90` (launch 1: `MCA_RS_A`; launch 2:
  `MCA_RS_B`).
- The build runs the checks that need numpy under one named interpreter.
  Without numpy they now fail; they used to be skipped.

### Not yet shown

- No run of this release has returned. The compile with gcc, the link and
  the run itself are tested on Colab only.
- In nearly empty cells at the edge of the clot the pressure per unit
  content is not maintained. This release does not change that.

## Release e123b6ad (2026-11-12): BATCH 89, unequal daughters at the measured-angle bifurcation

### Cases and pipeline

- New series `y_mcu` with three children: `MCU_STEADY` (stock
  `incompressibleFluid`, a fixed mean inlet velocity), `MCU_GATE` (a
  clot-free hold with the resistive inlet) and `MCU_S29` (the 8 mm,
  29.3 kPa clot of `MCA_S29`, started from `MCU_GATE`).
- The bifurcation keeps the measured angles of `y_mca` (42.9° and 52.5°).
  The daughters are now unequal: 0.8750 and 0.5833 parent diameters
  (2.63 mm and 1.75 mm for the 3 mm parent), a ratio of 1.5. The larger
  daughter is the 42.9° one. Imaging studies of normal middle-cerebral-artery
  bifurcations put the larger trunk at 0.82 to 0.89 of the parent diameter
  and the smaller at 0.56 to 0.68 (Kaspera et al. 2020; Zhang et al. 2019;
  Benlice et al. 2021). Murray's cube law would give 0.917 and 0.611.
- The mesh has 142,860 cells: 100 across the parent, 88 and 58 across the
  daughters. `y_mca_mesh.py` now takes one width per daughter, and its
  validator refuses a 1% change of either width as well as a 1° change of
  either deflection.
- For this series the clot-free gate G3 compares the daughter flow split of
  `MCU_GATE` with that of `MCU_STEADY` about a reference split (the planar
  Poiseuille value 0.7715, read from the scorer card), and it limits the
  flow mismatch between the two runs. A `y_mcu` card without the reference
  is refused.
- A clot child started from a gate run now refuses that run if its exit code
  is missing or not 0. This applies to `y_mm`, `y_mca` and `y_mcu`.
- `MCU_S29` writes 44 frames under a 4.45 GiB cap.
- `y_mm_measures.py` now reads the `y_mca` children. It refuses the `y_mcu`
  children until their geometry reader is added.
- The notebook's default is `BATCH = 89` (launch 1: `MCU_STEADY` then
  `MCU_GATE`; launch 2: `MCU_S29`).

## Release 38223f32 (2026-11-12): BATCH 88, a stiff clot at a measured-angle bifurcation

### Cases and pipeline

- New series `y_mca` with three children: `MCA_STEADY` (stock
  `incompressibleFluid`, a fixed mean inlet velocity), `MCA_GATE` (a
  clot-free hold with the resistive inlet) and `MCA_S29` (the 8 mm clot,
  started from `MCA_GATE`).
- The bifurcation takes its angles from CT angiography of 50 normal
  middle-cerebral-artery bifurcations (Zhang et al., Neuroradiology 2020).
  The daughters leave the parent axis at 42.9° and 52.5°, 95.4° apart. The
  diameters are those of the `y_mm` series: a 3 mm parent and two equal
  Murray-law daughters. The apex radius stays at 0.25 parent diameters; no
  measured value was found.
- The clot's small-strain shear modulus is 29.3 kPa (8.7 kPa in `MM_LT`), so
  the driving pressure is 0.27 of the modulus instead of 0.91. In unconfined
  compression the model clot has a tangent modulus of 218 kPa at 40% strain
  and 1849 kPa at 75% strain, the stiff end of the range measured on stroke
  thrombi (Boodt et al., 2021).
- The mesh has 140,250 cells, 100 across the parent. `y_mca_mesh.py` builds
  it, and its validator refuses a 1° change of either deflection.
- For this series the clot-free gate G3 compares the daughter flow split of
  `MCA_GATE` with that of `MCA_STEADY` at matched flow (`g3_split` in
  `y_mm_gates.py`). The pressure-drop form stays the default for `y_mm`.
- `MCA_S29` writes a frame every 1.1e-3 s (44 frames). Its output cap is
  4.4 GiB; the cap of a clot child is now set per series.
- `y_mm_measures.py`, the offline reader of the written fields, ships with
  this release. It refuses the `y_mca` children until their geometry reader
  is added.

## Release e2810dd5 (2026-11-10): BATCH 87, a velocity inlet for MM_STEADY

### Cases and pipeline

- `MM_STEADY` now drives its inlet with a fixed mean velocity (the series'
  v̄, 1.004e-2 m/s) and a zero-gradient pressure. The steady SIMPLE run with
  the flux-dependent `fanPressure` inlet diverged from the first iteration.
  `MM_GATE` and `MM_LT` keep the resistive inlet.
- `MM_GATE` holds for three transit times, so the fan inlet can relax from
  the steady seed. Its gate on the clot-free flow (G3) is judged at matched
  flow.
- G1, the gate on `MM_STEADY`, reads the inlet pressure and the daughter
  flow split. It passes when the inlet pressure is positive and either the
  residuals converge below 1e-6, or they sit on a plateau below 1e-4 with
  the pressure and the split settled.
- `MM_GATE` starts only from a `MM_STEADY` that exited 0 and passes G1.
- `MM_STEADY`'s wall budget is 4.6 h (measured 0.73 s per iteration), so
  launch 1 (`MM_STEADY` then `MM_GATE`) fits one session.
- `Allrun`'s live log echo also shows the continuity errors, the crash stack,
  `FOAM FATAL` and the steady convergence line.

## Release 50c6b72f (2026-11-10): BATCH 87, the millimetre-scale Y

### Cases and pipeline

- New series `y_mm`: the planar Y bifurcation at clinical scale. The parent
  vessel is 3 mm across. The clot is 8 mm long and as wide as the parent less
  a three-cell fluid gap at each wall. Every dimensionless group (Re 282,
  Darcy number, stress and time ratios) is matched at a rescaled simulation
  size.
- Three children, run in order:
  - `MM_STEADY`: steady clot-free flow, run with the stock `incompressibleFluid`
    module;
  - `MM_GATE`: a clot-free hold in the clot solver;
  - `MM_LT`: the clot run, started from `MM_GATE`'s velocity and pressure.
- The inlet is resistive. A stock `fanPressure` condition with a linear fan
  curve, p = P - R Q, takes the place of a fixed velocity, so an occluding
  clot can cut the flow.
- New offline scoring, `y_mm_gates.py`, with self-tests; and new checks:
  - `check_y_mm_scoring.py`;
  - the y_mm mesh validator;
  - a per-child output cap. `MM_LT` gets 4.0 GiB; the others keep 3.0.
- `check_fvschemes_coverage.py` now generates the shipped children in a
  scratch copy instead of reading whatever `runs/` holds on disk. It also
  knows the stock `incompressibleFluid` module's scheme request.

### Solver

- A pressure patch for the block-coupled step may now be any condition derived
  from `fixedValue` (such as `fanPressure`), as well as `zeroGradient`.

## 0.2.1 (2026-10-22)

A maintenance release. The solver's code is unchanged from 0.2.0 (its edits
are to comments only), and so is every OpenFOAM dictionary and mesh input
the generator writes.

### Published history

- The repository's public history restarts at 0.2.1. Earlier commits,
  branches and tags are no longer published; the entries for 0.2.0 and 0.1.0
  below are kept as the record of those releases.
- The 17 children that name an earlier solver library (`solver_library`)
  therefore cannot be run from a clone: the source of those libraries is not
  published ([USER_GUIDE.md](USER_GUIDE.md#4-running-children)).

### Colab notebook

- No GitHub token is needed. The notebook clones the public repository
  anonymously and uses a `GITHUB_TOKEN` Colab secret only if one exists. The
  token reaches git only through the environment and is never printed.
- The header cell is rewritten for the current default batch, its launches
  and the chains of sessions.

### Cases and pipeline

- `assess_case.py` checks the solver's build log only when the case
  directory holds `log.Allwmake`. Without one, the check is reported as
  `NOT_CHECKED` (`library_compile_check` in the result, with
  `library_compiled` null) and does not fail the exit status, so a local
  `./Allrun` exits 0 when its children are admissible. An empty build log,
  or one that reports an error, still fails.
- Code comments, case descriptions and the notes in the controls file are
  reworded. Four keys are renamed with them: in
  `constant/mainCaseControls.json`, `_the_headline_question`,
  `limitations_to_state` and, under `deformation_axis`,
  `_this_is_deliberately_outside_the_venous_brief`; in the assessor's result,
  `shows_the_requested_tear`. The assessor reads the new names, so it stops,
  naming the missing key, on a case directory whose controls file predates
  0.2.1.
- The 71 generated children are identical to those of 0.2.0 except for the
  descriptive `role` text in `child.json` and `runs/matrix.json`. The restart
  driver, which compares the regenerated `constant/` and `system/` with those
  of the run it continues, therefore sees no difference between the two
  releases.

### Tests

- `check_network_pressure_law.py` tests the current law, `convexExcess`, and
  only that law: the properties it must have (stress-free at the deposited
  fraction, bulk modulus `K` at the reference, strictly monotone, a barrier at
  each end, no softening of the partial pressure); planted wrong laws, each of
  which must lose the property it targets; the solver's refusal of
  `phiSMax <= skeletonVolumeFraction`; and pins on the C++ that implements
  it. Its tests of the deleted laws are removed.
- The main case's dry run also drives the assessor without a build log and
  with an empty one.

### Documentation

- `README.md`, `docs/INSTALL.md` and `docs/USER_GUIDE.md` describe the
  anonymous clone and a local run without a build log.
- The table of earlier tags is replaced by a description of the tag scheme
  ([Release tags](#release-tags)), and no document cites a commit, branch or
  tag that is no longer published.
- `tools/sync_from_workspace.py`: its docstring gives the current number of
  children, 71.
- `CITATION.cff`: version 0.2.1.

## 0.2.0 (2026-10-22)

The code of 0.2.0 is that of the last tested state before it, the case
update after S28; 0.2.0 adds the rewritten documentation. Changes since
0.1.0:

### Solver

- **S19a.** UMFPACK now factorises the block matrix itself (its compressed
  columns, `UMFPACK_A`), so its row equilibration acts on the right rows.
  Per-step matrix statistics are logged.
- **S19b.** In lumen cells the network velocity is no longer an unknown of
  the block system (`Vs = U` there).
- **S21, the clean solver.** 78 options that every kept case set to one value
  are built in, and the code of their other values is deleted; 22 entries
  that only deleted code read are deleted. A dictionary that names either is
  refused by name.
- **S20.** In the shared limiter of the content transport, a field whose
  antidiffusive flux on a face is exactly zero no longer constrains that face.
- **S22.** MKL PARDISO solves the block system by default
  (`blockLinearSolver pardiso`; `umfpack` remains), with
  `blockSolverThreads` and `blockSolverReproducible`. MKL is loaded at run
  time and must be version 2026.1; it is never linked.
- **S23 (rev. 4.1).** A torn network is debris: the torn set (by majority
  membership), the torn-face rule (no tension or shear across a torn face, a
  scaled packing push), and a terminal volumetric tear
  (`volumetricTearRatio`). The Kelvin-Voigt network viscosity is required;
  `sensitivityLimit tanDelta0` labels a run without it, and
  `networkViscosityTau` has a floor.
- **Maintenance (2026-10-08).** The content balance books the transport's
  boundary flux before the flux correction; the platelet ratio `w` and its
  diffusive conductance are defined for `q` below `qFloor` and for negative
  `q`.
- **D74.** A passive intact-network reference, `thetaNetRefIntact`, logged in
  `PHASE_CLOT_REFI`; no equation reads it. Revision 3.1 transfers it only on
  a real rupture event.
- **S25.** An optional skeleton law, Valanis-Landel trilinear
  (`skeletonLaw`, `skeletonLawCoeffs`, `elasticCourantModulus`). The
  free-platelet field is transported as the deviation `e = Wp - q`. Restart
  state is persisted (`uniform/phaseClotState`; the phase fluxes, `phiSkel`
  and the pending contents are written and read back). The network-pressure
  diffusion bound is computed on the block-coupled path. New log lines
  `PHASE_CLOT_DT` and `PHASE_CLOT_LAMBDA`. `timeScale` is required and scales
  the physical times. New deposit is limited by `depositionContentCap`
  instead of stopping the run.
- **S25.1.** A restart restores the old time level of the phase fractions; a
  restart without `phiSkel` is refused. The diffusion of `w` acts on `w - 1`,
  so `e` stays exactly zero when the platelet field equals the content.
- **S26.** The explicit elastic limits `dtWave` and `dtKV` are logged and no
  longer applied. The step is bounded by the as-solved elastic stability, by
  the positivity of the `be` stretch and by a declared accuracy of the `be`
  stress shape (`beAccuracyEpsilon`). The segregated coupling is refused.
- **S26.1.** Transient, transport and content-weighted accuracy bounds
  replace the per-cell accuracy bound (which is now only logged). The two
  strict bounds are presented at `1/1.01` of their value. A `setTimeStep`
  function object is refused.
- **S27.** The network-diffusion bound prices the force as applied (the
  tension branch weighted by the intact share). `be` relaxes wherever no
  intact network remains. The skeleton face correction is zero on faces with
  a lumen side. `PHASE_CLOT_DT` names the cell of the binding bound.
- **S28.** The network-diffusion bound includes the scaling the torn-face rule
  applies; `networkPressureWeight contentRatio` is refused while torn cells
  exist. New log-only keys on `PHASE_CLOT_S23`.

### Cases and pipeline

- The Colab notebook clones this repository at a pinned tag and verifies its
  content (`EXPECTED_TAG`, `EXPECTED_REPO_DIGEST`) instead of reading a
  package zip from Google Drive. The zip path remains (`SOURCE = 'zip'`).
- At S21 the controls were cut to the series still in use (from 224
  children to 18). This release has 71 children in 10 series, among them two-dimensional
  Y-bifurcation series (flow-only geometry checks, a free occlusive plug, a
  wide free clot under a pressure drive) and straight-channel series for the
  Valanis-Landel law.
- The generator requires `time_scale` per child, mirrors the solver's
  refusals, writes integer OpenFOAM entries as integers, and ties write
  intervals to the time-step limit.
- Children can name an earlier solver release (`solver_library`); `Allrun`
  sources their `child.env`, and the Colab runner builds those libraries on
  request.
- A restart driver (`scripts/restart_driver.py`) restarts children from their
  last full write; the Colab runner's `--restart-from` uses it.

### Tests

- New guards and kernel tests for the OpenFOAM integer entries, the torn
  network, the intact reference, the S26 time-step bounds and the S27 and S28
  changes, and self-tests of the run scorers. The clean-room suite has 56
  steps (41 at 0.1.0).

### Documentation

- `README.md`, `CITATION.cff` and `tests/README.md` rewritten;
  `docs/MODEL.md` rewritten for the current solver; `docs/INSTALL.md`,
  `docs/USER_GUIDE.md`, `docs/NUMERICS.md`, `docs/VERIFICATION.md`,
  `docs/LIMITATIONS.md` and this changelog added.
- `CITATION.cff`: version 0.2.0, an updated title and abstract (the clot is
  now described as a diffuse interface carried by transported content, not a
  phase field), and the cited author's given name corrected (Marek Čapek).

## 0.1.0 (2026-10-04)

Initial public import: the solver module with the block-coupled step and its
UMFPACK kernel, the main-case generator (219 children, 146 of them retired),
the Colab bootstrap, runner and notebook (package zip from Google Drive), and
the offline checks (41 clean-room steps).

## Release tags

Besides its version tag (`v0.2.1` for this release), a release carries two
tags that the Colab notebook pins, each derived from the release's content:

- `digest-<12 hex digits>`: the first digits of the repository digest, a
  SHA-256 over the files listed in `tools/manifest.txt`, computed by the
  notebook's `repo_digest` function. The notebook clones this tag
  (`EXPECTED_TAG`) and refuses unless the clone's digest equals its
  `EXPECTED_REPO_DIGEST`. Documentation files are not in the manifest, so a
  documentation change does not change the digest.
- `release-<8 hex digits>`: the first digits of the SHA-256 of the Colab
  package zip built for that release, which the notebook checks as
  `EXPECTED_SHA` when `SOURCE = 'zip'`. The package itself is not
  distributed with this repository.

The published history starts at 0.2.1, so no earlier tag is published. To
reproduce a run, check out the tag its record names and build the solver from
that tree.
