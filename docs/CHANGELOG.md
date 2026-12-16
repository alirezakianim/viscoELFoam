# Changelog

Newest first. Stage labels (S19a, S21, ...) are the development stages named
in the source comments and in some log keys.

## Release f9ab8633 (2026-12-16): all six pending-fibre components carried with a planar rotation (S49), an optional tear layer that leaves the flank of a cell intact (S50), strict-bounds transport of the elastic memory (S39); BATCH 114 staged

This entry covers three releases: b236f408 (S39), fb30a5fd (S49) and
f9ab8633 (S50).

### Solver

- **Strict-bounds transport of `be` (S39).** The transport of the elastic
  memory keeps its bounds by construction; 53 of 53 kernel tests pass.
- **Pending fibres carry all six components (S49).** On a planar mesh
  OpenFOAM does not solve the two out-of-plane components of a symmetric
  tensor, and the fibre rotation seeded them from face-area round-off. The
  pending-fibre tensor now carries all six components and the rotation is
  kept in the plane. A bit-gate application, `pendingFibreBitGate` (with
  `-mutate`), runs the shipped `skippedComponentSolve.H`; guards
  `check_s49_source.py` and `check_s49_assessor.py`.
- **`tearLayerWidth` (S50, absent = the present tear rule).** A stretch tear
  converts the share w/h of the cell's intact network instead of all of it,
  with h the cell size normal to the tear; the converted share starts from
  the identity as a named convention. Event keys `s50S`, `s50HP`, `s50Wall`,
  `s50TornAfter`, `s50E1x`, `s50E1y` and a `PHASE_CLOT_S50_CONFIG` line;
  guard `check_s50_source.py` (17 mutants), reader `scripts/s50_read.py`.

### Cases

- **BATCH 114 (staged):** the tear layer against the present rule on two
  mesh sizes; four restarts from 24.2 ms and eight cold starts. Nine
  returned children retired.
- The coarse-mesh series `y_mca_2h` is active again, with its own refusal
  scenario restored in `dry_run.py` and its synthesiser entry.
- `dry_run.py`: three refusal checks no longer pre-empted by the tear-layer
  check; each is refused for its own stated reason.

## Release 16e93470 (2026-12-10): longer runs and four new cases for the three outcomes at the fork; safer resumes; BATCH 111

### Cases

- **BATCH 111, six continuations** on today's build, each from its last full
  write. The clot still held in the parent runs to 0.169 s; the clots that
  enter one daughter or drape over the tip run to 0.073 s (simulated time).
  Each continuation's first steps must reproduce its source's logged steps
  before it is read.
- **Four new cases,** each to 0.169 s:
  - at the stiffest measured clot stiffness (G0 11.7 kPa), a twin of the
    retained case at 19 mmHg, and a pair at 20.7 mmHg with tear stretches
    2.27 and 1.80;
  - the retained case with a 5.16 mm clot instead of 8.0 mm.
- BATCH 109 and 110 retired.

### Runner and notebook

- **Resuming a continuation:** `RESUME_FROM` passes `--resume`. The runner
  restarts from the newest full write of the child's own run, refuses a state
  that holds only the source run, and checks a resumed tarball's build key,
  as it already did for a checkpoint folder. The launch cell refuses a
  `RESUME_FROM` that names the launch's source run.
- New cases for the resume path in `check_restart_driver.py`,
  `check_checkpoint.py`, `check_notebook_batch_selector.py` and
  `check_notebook_launch_cell.py`; each fails without its fix.

## Release 42405285 (2026-12-06): the fibre-network law made production-ready (S46 stage 2), a tear measure on the total stretch, a fibrin-rich clot type; BATCH 109 and 110

### Solver

- **Faster fibre-network law, same digits.** The exact wave-tangent pass is
  skipped where a cheap bound proves it cannot act (slack test `lT < 1`);
  patch faces get memo slots; the kernel loop is tuned. The dynamics stay
  bit-identical to the stage 1 law. Per-step counters and a
  `PHASE_CLOT_S46_COST` line make the cost readable part by part.
- **`tearStretchMeasure isochoric|total`** (default `isochoric`, the present
  behaviour). `total` judges the tear on the total fibre stretch,
  cbrt(phi0/a) times the isochoric stretch, and is accepted only with
  `skeletonLaw fibreNetwork`. Its event lines carry the values that rebuild
  the stretch.

### Cases

- **BATCH 109:** a one-session cost check of the fibre-network law against
  the present law (old-new-old order), then the gate run from rest to
  24.2 ms, a present-law control at the new permeability, a repeat, and a
  one-step check from rest.
- **BATCH 110:** a fibrin-rich clot type (6.33 kPa, tear stretch 2.27) to
  24.2 ms, with one planned resume.
- BATCH 108 retired. New guard `check_s48_arm_children.py`.

## Release 34e5121e (2026-12-05): conditional refinement removed; BATCH 107 retired, BATCH 108 is the default

### Solver

- **Conditional refinement removed.** On the digit-gate run the unrefined
  final solve never met the accept test, so every step solved twice (about
  0.75 s more per step). The final back-substitution is refined again, as in
  release 8296be69. The answer is unchanged: the gate run matched the earlier
  build to every printed digit.
- One stress evaluation and one phase pass stay. The phase pass halved the
  phase-field time (about 0.75 s per step).

### Cases

- **BATCH 107 retired.** Its six arms returned and were read; they are kept in
  `archive/retiredChildren.json`.
- **BATCH 108 is the default launch** (no longer staged), with its launch
  values unchanged.
- The digit-gate reader sets aside two log lines that only the newer binary
  prints when it compares the two older binaries.

## Release 5c9cb17e (2026-12-05): three step-cost savings, a matrix switch, a cores test and a solver benchmark (S47); BATCH 107 and 108

### Solver

- **One stress evaluation.** The block step evaluates the skeleton stress
  once per step instead of three times; the sums are meant to agree with the
  earlier build to a few ulp.
- **Conditional refinement.** The final linear solve runs unrefined and is
  repeated with iterative refinement only when its residual fails the accept
  test. The answer moves in its last digits.
- **One phase pass.** `nPhaseCorrectors 1` in the case template (a case
  entry, no code).
- **The matrix switch.** `writeLinearSystem` writes the assembled system of
  a chosen solve (compressed rows, right-hand side, solution, initial guess
  and a record) and logs `PHASE_CLOT_LINEAR_SYSTEM`.

### Cases

- **BATCH 107, the digit gate.** Six arms restart the 24.2 ms write of
  W86_M22 at a fixed 48 us step in one session: the two earlier binaries,
  built beside the new one, bracket the savings; a two-thread arm is the
  round-off control.
- **BATCH 108, staged behind 107.** The step at one thread and at every
  physical core, a matrix dump, and a standalone benchmark of the dumped
  matrix (PARDISO in double and single precision, GMRES with ILU(2)). The
  benchmark programs ship in `scripts/bench`.
- BATCH 105 is retired; W86_M22 stays as the arms' restart source.

### Checks

- The generator checks each key's value before the arm rules.
- The kernel digest test compares with the refined repeat forced.
- The reference-library, one-core and resume checks follow a staged
  multi-core batch and the two reference libraries of BATCH 107.
- Two tests no longer depend on the build machine's free disk.

### Limits

- A continuation of a run made before this release is refused on
  `nPhaseCorrectors`.
- The savings are not yet measured on Colab; BATCH 107 is their first run.

## Release 8296be69 (2026-12-05): a fibre-network skeleton law beside the present one, with its two gates (S46 stage 1); BATCH 106

### Solver

- **Why.** Pulled and drained, the present skeleton laws gain volume: the
  deviator acts on the isochoric stretches and the volume is a separate law,
  so the lateral stress in tension is compressive and the network pressure
  turns negative. A pulled fibrin network loses liquid instead.
- **The law** (law name `fibreNetwork`; `fibreNetworkKernel.H`,
  `fibreNetworkTable.H`). Fibres carry tension only. The Kirchhoff stress is
  an average over 1200 directions (a Gauss-Legendre product rule on one
  octant) of a tabulated fibre law at the fibre stretch; a slack fibre
  (stretch below 1) carries nothing. Compression is carried by the packing
  branch of the network pressure, with `skeletonLawCoeffs.kappa` as its
  stiffness; damage never degrades it.
- **One tensor under one weight.** The deviator of the fibre stress enters
  the skeleton stress. Its isotropic part enters the network partial pressure
  after the damage mapping, on the compact pressure flux. Both parts carry
  the same factor: the solid weight after the torn-cell weight, the intact
  share, the phase-field degradation and the modulus. Under this law
  `networkPressure()` returns the packing branch only, and a torn face
  removes the fibre part.
- **The time-step bound** of the network pressure adds the fibre slope: the
  larger in-plane principal value of the derivative of the applied fibre
  stress with respect to the solid fraction, where it is positive.
  `PHASE_CLOT_S46_STEP` prints, each step, the memo counts and the number of
  taut cells whose slope is not positive.
- **A per-cell memo** keyed on the inputs bit for bit keeps the kernel to one
  evaluation per cell and step. A hit returns the stored bits.
- **A cell-set probe** (`cellSetProbeFile`): `PHASE_CLOT_GATE3_SET` once and
  `PHASE_CLOT_GATE3_EDGE` each step for a frozen list of cells: the mean
  volume ratio, the time-integrated outward relative flux, the applied
  network partial pressure and its fibre part. Without the entry there is no
  print and no cost. Serial runs only.
- `PHASE_CLOT_S46_CONFIG` prints under this law only. Every other law's code
  path is meant to be unchanged; launch 1 of BATCH 106 tests that on a run.

### Case and tooling

- BATCH 106: two launches on the one-core runtime.
- Launch 1, `S46_G2B`: the card of `W86_BM` from t = 0, stopped after 20
  steps, a seeded cold start. Every `PHASE_CLOT_*` line is compared with the
  log of the earlier build.
- Launch 2, five arms in one session, each a restart of the 24.2 ms write of
  `W86_M22`. `S46_A`: the new law at the same modulus, packing stiffness
  0.33. `S46_B` and `S46_B2`: the present law twice (the noise floor).
  `S46_C`: the present law at packing stiffness 0.33. Each of these runs 75
  steps of 48 us. `S46_B0`: the present law for 10 adaptive steps,
  information only.
- The reader in `assess_case.py` carries the pass and fail rules of the
  arms; one of them: the fibre part of the edge pressure must not be positive
  at any step.
- `constant/s46Gate3Cells.txt` is the frozen cell list of the probe.

### Limits

- No run of the new law exists yet: there is no OpenFOAM build on the
  development machine. The kernel is tested offline (a host test with
  floating-point traps, and deletion tests on the source). The two launches
  are its first runs.
- The law is not calibrated in this release: the arms use the modulus of
  `W86_M22`. A pass of launch 2 shows the sign of the liquid exchange over 75
  steps; it is not a physical result.
- The fibre slope is not positive in part of the partly occupied cells. The
  bound adds nothing there, and the count is logged.
- As built, the law costs more per step than the present one.

## Release e8ed9d27 (2026-12-03): a backup of the running case to Drive and a resume from it (S45); BATCH 105 unchanged

### Solver

- **A full state on request.** When the file `writeCheckpoint` exists in the
  case directory at the end of a step, the solver removes it, writes the time
  dictionary and every registered field (the set of a scheduled write) and
  prints `PHASE_CLOT_CHECKPOINT time=<t> index=<n>`.
- The write does not mark the step as a write time. The block pattern is
  therefore not rebuilt on the next step, as it is after a scheduled write,
  and a run that is backed up takes the same steps as one that is not. This
  holds by construction of the code; it is first measured on the next runs.
- Serial runs only. No dictionary entry and no switch.

### Case and tooling

- **Why.** A Colab session that ends early left only the inputs on Drive: the
  case was copied at the end of the run. Two 7-hour sessions of BATCH 105
  were lost that way, twice.
- **The backup thread** (`run_main_case_colab.py`, `--checkpoint-minutes`,
  default 30, 0 = off). It asks the solver for a state 180 s after the first
  step and then at the interval, never within two steps of a frame time or a
  scheduled write. It packs the state with the child's logs and dictionaries
  as `state-<NNNN>.tar.gz` with a sha256, removes the backup directory from
  the running case, and copies the tarball to `<run on Drive>/checkpoint/`
  (written as `.partial`, then renamed; the newest two are kept). Frames
  written so far are copied once under `checkpoint/times/`. A failed backup
  is printed and never stops the run.
- **The resume** (notebook: `RESUME_FROM`). It names a backup directory or an
  end-of-run tarball; the same launch continues from the newest state whose
  sha256 holds on a local copy. A backup written by another build is refused.
- `Allrun` waits for a backup in flight before the end-of-run assessment.
- New offline checks: `scripts/check_checkpoint.py` (the thread against a
  stub solver, 25 cases) and `scripts/check_s45_hook.py` (the text and order
  of the solver hook, with a self-test of 18 mutants).
- The generated cases of BATCH 105 are byte-identical to release cc191c2c.

### Limits

- The solver hook and a resume were not run before this release: there is no
  OpenFOAM build on the development machine. The first Colab sessions test
  them.
- A run that spans several sessions is returned as several folders; a reader
  that joins them is not in this release.
- A resume from an end-of-run tarball is not compared against the build.

## Release cc191c2c (2026-12-02): five follow-up children of the held-clot case (BATCH 105); a continuation from a clock stop; the modulus rule as a fit per row

### Solver

- No change. The solver sources are those of release d0438378.

### Case and tooling

- BATCH 104 has returned and its two children are retired from the launch
  set. With one skeleton law (Valanis-Landel trilinear with its tension
  branch) the held clot behaves differently at the two moduli: at G0 36.5 kPa
  it travels 3.3 um between 21.55 and 43.5 ms; at 13.07 kPa it travels
  71.9 um and 58 % of its content is inside one daughter when that run stops
  on its wall-clock limit. Lowering G0 lowers the elastic law, the network
  pressure and the Kelvin-Voigt viscosity together, so the pair does not
  isolate the elastic modulus.
- BATCH 105, five children of the same clot and seed, one Colab session
  each:
  - W86_CA_DC: the 13.07 kPa child with its time step capped at 0.0011/155 s,
    to 7.8 ms. It tests whether the larger steps the softer run took before
    it reached the fork, not its modulus, start the difference.
  - W86_M22: the same law at G0 21.84 kPa (a sensitivity value, not a clot
    type).
  - W86_CAX: a continuation of W86_CA from the state it wrote at its
    wall-clock stop, to the planned end time.
  - W86_BM: the same clot at G0 3.06 kPa, the fit at the median 75 %
    compression stiffness of retrieved thrombi (Boodt et al. 2021, 560 kPa).
  - W86_BM21: W86_BM with the rupture stretch at 2.10 in place of 1.80.
  Each child's gates, readings and noise floors are in its `expectation`.
- A continuation may now start from the write a run makes at its wall-clock
  stop: the child key `restart_source_clock_stop`. The generator lets such a
  child end at its source's end time and requires its movie fields to equal
  the source's; the restart driver accepts the write only if the source log
  holds the stop line, the chosen time is the log's last step and no later
  full write exists. The key is refused on every other kind of child.
- The notebook refuses a seed or restart tarball that does not name the run
  it must come from.
- CORRECTION to release 31a7c662. That release keyed the modulus rule on the
  rupture stretch and its notes implied the two fitted ratios (163.6 and
  176.2) differ because the two clot types have different rupture stretches.
  They do not: the ratio does not depend on the rupture stretch. It is set by
  the damage onset stretch (1.30 and 1.50 for the two types), and it also
  moves with the onset width, the target and the sample width of the fit.
  The two released moduli (11.31 and 13.07 kPa) are unchanged.
  `scripts/y_gate/y_mm_units.py`: `modulus_from_75pct` is now a fit per row,
  keyed on the 75 % target, the onset stretch and its width; the rupture
  stretch is only checked; an unfitted row is refused. Rows: 1849.2 kPa at
  onset 1.30 gives 11.31 kPa; 2303.6 kPa at 1.50 gives 13.07 kPa; 560.0 kPa
  at 1.50 gives 3.06 kPa.
- A clot child may set `max_delta_t_s` apart from its gate (a step control).
- The dry run checks the five cards against their baseline key by key, the
  rule's rows and refusals, the continuation's refusals each for its own
  reason, and the restart from the real returned tarball.

## Release 31a7c662 (2026-12-01): a modulus rule for the skeleton law with its tension branch; two test children at today's and at the new modulus (BATCH 104)

### Solver

- No change. The solver sources are those of release d0438378.

### Case and tooling

- A rule for the shear modulus G0 of the Valanis-Landel trilinear law when it
  carries its tension branch (eight coefficients). At the moduli used so far
  (29.3 and 36.5 kPa, set for the law without the tension branch) that law
  overshoots the tangent stiffness measured on retrieved thrombi at 75 %
  compression (Boodt et al. 2021) 2.6 to 2.9 times.
- The rule: G0 is the value at which an offline model of that
  unconfined-compression test (the solver's own constitutive kernel, with
  drainage, the damage driver and the tear rule on) best fits the three
  reported stiffness values: the tangents at 40 % and 75 % strain and the
  secant from 0 to 75 %, each taken as a median and scaled to the clot type's
  75 % target. It gives 13.07 kPa for the 36.5 kPa type (rupture stretch
  1.80) and 11.31 kPa for the 29.3 kPa type (rupture stretch 1.55).
- `scripts/y_gate/y_mm_units.py`: `modulus_from_75pct(target_75_pa,
  tear_stretch)` returns that G0. Only the two fitted rupture stretches are
  accepted; any other is refused, not interpolated. G0 is the law's shear
  modulus, not a compressive tangent.
- Limits of the rule: one dataset of 41 thrombi; two of its three values are
  reported as means and were converted to medians with a lognormal
  assumption; fitting the 75 % point alone or the 40 % point alone gives 12.4
  and 14.1 kPa for the 36.5 kPa type.
- What moves with G0 in a case: G, E1, E2, the tension coefficient E2t, the
  network pressure coefficient and the Kelvin-Voigt viscosity (the viscous
  time is held). The permeability, the fracture energy, the time scale and
  the drive are held, so the load ratio rises as G0 falls.
- BATCH 104, two cold-start children of the held-clot case from the same
  seed, one Colab session each: W86_TK44 (the tension branch at G0 36.5 kPa)
  and W86_CA (the same at 13.07 kPa). Together they show one law at two
  moduli. Their gates and readings are in each child's `expectation`.
- W86_FS (BATCH 103) has returned and is retired. It met its gates: none of
  its 1892 stretch tear events had a fibre stretch below lc.
- The 29.3 kPa type is not run with the tension branch in this release.
- The dry run checks the two cards against the retired baseline card key by
  key, the rule's values and its refusals, and the seed.

## Release d0438378 (2026-12-01): the network tears on its fibre stress; the damage driver drops the expansion term; a new held-clot baseline (BATCH 103)

### Solver

- The network's tear rule now reads the stress carried by its fibres. Until
  this release a skeleton cell tore when its largest total stretch reached the
  rupture stretch lc. In a cell whose network had been packed or swollen the
  fibres themselves could be well below lc at that moment: in the last
  held-clot run, 1726 of 2231 tear events had a fibre stretch below lc.
- A skeleton cell now tears when sigE >= sc. sigE is the network's stress per
  fibre: the Rankine maximum of the deviator of the skeleton law's own tauHat,
  less the packing relief max(J_a p_n, 0)/((1 + etaRes) G), with J_a the
  network's volume ratio. sc is the same stress at the uniaxial state of lc,
  so the tear stretch in undrained uniaxial tension is unchanged.
- The damage ramp before the tear reads the same measure through the
  equivalent uniaxial stretch L = f^-1(sigE), found by bisection on
  [lf, lc]; it is zero at and below f(lf).
- The volumetric override is evaluated first and is unchanged. The
  non-skeleton branch is unchanged. A kernel refusal outside the override is a
  FatalError.
- The stretch frozen at a tear is the value at which the stress first reached
  sc along the cell's own logarithmic strain path (`tearRayStretch`); at a
  ramp raise it is the largest stretch, and at an override transfer it is
  min(l1, lc). The released network's b1 reads the same value.
- The phase-field damage driver keeps the packing relief only: network
  dilation no longer adds to it. The state word is
  `damageDriver=tensileStressPackingOnly`; a state written by an earlier build
  is refused, and the message says to start cold from a seed.
- Known consequence: the tear rule and the phase-field onset are now the same
  test, and the tear runs first, so the phase field does not start from new
  loading in a skeleton cell that holds network. The fracture energy does not
  shape new tearing in this release.
- No new dictionary key and no switch.

### Logging

- New start-up line `PHASE_CLOT_S44` (the state word, sc, wT, the driver's
  spot values and the kernel's L at the uniaxial lc state).
- `PHASE_CLOT_S23_EVENT` and `PHASE_CLOT_S18_DAMAGE` carry L, ratioE and the
  fibre stretch lbar1 of each event.
- `PHASE_CLOT_RUPTURE` counts stretch events, events with a fibre stretch
  below lc (`eventsBelowLc`, 0 by construction), ramp cells, ramp cells below
  lf, and the content each event tore.
- New line `PHASE_CLOT_S44_REF`: the deposited reference content before and
  after its transport step.
- `PHASE_CLOT_DT` ends with three more keys: the transient bound's largest
  cell and the split of its numerator between intact and released network.

### Case and tooling

- BATCH 103: W86_FS, the held-clot case of BATCH 102 from the same seed on
  this build; it is the new baseline. Every movie frame also carries the
  deposited reference content (`movie_extra_fields`). BATCH 102 is retired.
- Assessor: gate G-S43 accepts only the new state word and checks the new
  spot values; the tear check reads the fibre stretch on a log of this build.
- Host tests for the tear law, the event value and the driver; the dry run's
  checks of the time-step line and of the restart refusals follow the new
  keys.

## Release 8a37ffa2 (2026-11-30): damage driven by the network's tensile stress only; the held-clot case with the new driver (BATCH 102)

### Solver

- The phase-field damage is now driven by the network's tensile stress only.
  The previous driver was the whole isochoric energy, so a squeezed direction
  drove damage as much as a stretched one, and a clot compressed to 75 %
  strain, which does not tear in experiments, was damaged from about 45 %.
- The new driver is the Rankine maximum of the network's principal stress per
  fibre: the deviator of the skeleton law's own tauHat minus J_a times the
  network pressure (J_a the network's volume ratio). It is compared with the
  same stress at the uniaxial state of the rupture stretch, so the onset in
  undrained uniaxial tension is unchanged. Packing relieves the driver;
  network dilation adds to it.
- The whole driver lives in one host-tested kernel function,
  `tensileDriverRatio`, which the cell loop, the boundary loop and the
  start-up check line all call.
- Restart: H is reseeded once from the new driver on a cold start or a seed;
  a state written by an earlier build is refused (it cannot be continued).
- New log lines: `PHASE_CLOT_S43` (critical stress, threshold, reseed, spot
  values) and `PHASE_CLOT_S43_WATCH` (per step: what the dilation term adds
  against the same driver without it); the field `damageDilationExcess` is
  written at each write. The config line gains `damageDriver=tensileStress`.

### Case and tooling

- Gate G-S43 in the assessor reads the new lines.
- BATCH 102: `W86_DT`, the held-clot case with the new driver, from the same
  seed as the previous control. BATCH 101 is retired.

## Release 6c065d86 (2026-11-30): an optional tension branch for the skeleton law; the held-clot case with and without it (BATCH 101)

### Solver

- The Valanis-Landel trilinear skeleton law can now have its own tension
  side. Three optional coefficients in `skeletonLawCoeffs`, `E2t` (Pa),
  `D1t` and `D2t`, give the stretches above 1 their own blend and large-strain
  slope; the compression side is unchanged. With the three keys absent the
  law is the previous one, bit for bit (the kernel test's earlier vectors
  are unchanged).
- Why. In tension, whole-blood clots stay close to linear in nominal stress
  up to failure, while the previous law (fitted in compression) softened to
  0.6 of its initial slope in both directions. Fitted to published tension
  data, the tension side now stiffens to about 3.3 times the initial slope.
- Start-up refusals: the three keys come all together or not at all;
  `E2t > 0` and `0 < D1t < D2t`; the law must stay admissible (positive slope,
  convex energy, real wave speeds) for stretches 0.02 to 3.
- The configuration log line gains `ltE2t`, `ltD1t`, `ltD2t` and
  `ltTension=odd|asymmetric`; a new `PHASE_CLOT_LT_TENSION` line prints the
  law at five stretches to full precision.

### Case and tooling

- A child opts in by naming the three numbers in its own
  `skeleton_law_coeffs` (eight numbers instead of five); no series default
  changes. The assessor reads the new line (gate G-S42-LT).
- BATCH 101: `W86_TK`, the held-clot case with the tension branch, and
  `W86_LC`, the same case with the previous law, both from the same seed.
  BATCH 100 is retired.

## Release ee1bbf98 (2026-11-28): the transient time-step bound returns to its single-part form; the held-clot case repeated at half the step tolerance (BATCH 100)

### Solver

- The two-part transient time-step bound of release 3a27cc47 is withdrawn.
  The solver source is that of release 139dcb52 again, byte for byte: the
  transient bound (S26.1) has its earlier single-part form, the three extra
  keys of the time-step log line are gone, and the peak speed is no longer
  written into the restart state. A state written by release 3a27cc47 or
  91f8895c still restarts; its extra key is ignored.
- Why. BATCH 99 launch 4 showed that the rule used after 0.0215 s does not
  decide the outcome at rest: from the same state both rules gave the same
  slide. The two-part bound did change the step sequence during the clot's
  arrival, by about 1 %, and in the held-clot case that was enough to turn a
  near-hold at the fork into a slide into a daughter branch. It was also not
  needed: the single-part bound does not stall on this case (launch 1).
- The release build now checks the sha256 of the three source files that
  carry the time-step rule against the source of release 139dcb52, and
  fails if one of them differs.

### Cases and tools

- **BATCH 100.** The held-clot case is repeated from the same seed with half
  the step tolerance (`beAccuracyEpsilon` 0.005; the three accuracy bounds
  of the time step scale with it). Launch 1 (W86_H) runs to 0.0215 s and
  launch 2 (W86_HC) continues it to 0.0484 s. The pair shows whether a finer
  step gives the near-hold or the slide. Until it returns, the held-clot
  result is borderline: a 1 % change of the step sequence changes it.
- The pair is scored on the first two log rows against the original run's
  (the build and the tolerance), the step-rule identity on every row, the
  restart, and the travel of the clot at rest (3.5 um or less and slowing:
  a hold; 5 um or more and speeding up: a slide).
- The assessor checks the transient bound's identity in its single-part
  form again.
- The clot-against-gate rule of the generator lets a clot case differ from
  its gate in the step tolerance, and in nothing else.
- The three BATCH 99 cases that ran on the two-part bound moved to the
  archive file. The checks follow the new active set.

## Release 91f8895c (2026-11-28): the held-clot rest state on the previous time-step rule (BATCH 99 launch 4)

### Cases and tools

- **BATCH 99, launch 4 (W86_TC).** The held-clot case is restarted from its
  0.0215 s state, written on the two-part transient bound, on the solver of
  release ce33af99 (the previous bound, built from its tag as a reference
  library), and runs to 0.0484 s. It differs from launch 3 (W86_S41C) only
  in the time-step rule. In launch 3 the resting clot tore slightly at the
  fork and slid into a daughter branch; this case shows whether the rule or
  the state at 0.0215 s causes that. Until it returns, results at rest from
  the two-part bound should not be used.
- A case may now name a solver library together with a continuation
  restart. A source that names a library of its own is refused.
- Launch 3 may be repeated unchanged as a replica.
- Five returned cases (the four fixed-step restarts of launch 1 and the
  original held-clot case) moved to the archive file. The checks follow the
  new active set.

## Release 3a27cc47 (2026-11-27): a two-part transient time-step bound; a fixed-step measurement of the previous bound (BATCH 99)

### Solver

- The transient time-step bound (S26.1) now has two parts, and the step is
  limited by the larger of the two. The first compares the whole per-step
  change of the clot velocity with the largest speed reached so far in the
  run. The second compares the per-step change of the clot's mean velocity
  with the current speed. No new constant is introduced; the bound keeps its
  name and every existing log key.
- While the clot moves at its peak speed, the new bound equals the previous
  one. Once the clot slows down, local changes of the clot velocity are no
  longer held to the previous tolerance; its mean motion still is (1 %).
- The peak speed is written into the restart state. A state written by an
  earlier release is refused, so every run on this release starts cold.
- Three keys are added at the end of the time-step log line:
  `transientDPeak`, `transientCoh` and `transientRateF0` (the previous
  bound's rate, printed for comparison only). The assessor checks the new
  bound's identity on every logged step.

### Cases and tools

- **BATCH 99.** Launch 1: four short cases restart from the 0.0484 s write
  of an earlier held-clot run and take 50 fixed steps each, at 5e-7 to
  5e-5 s, on the solver of release ce33af99 (built from its tag as a
  reference library). They measure how close the previous bound came to
  limiting the step at that state. Launch 2 reruns the held-clot case from
  cold on this build to 0.0215 s; launch 3 continues it to 0.0484 s. Until
  launch 2's checks pass, results from this build should not be used.
- A continuation case may keep its source's write schedule; the restart
  driver leaves the movie-output windows out when it compares the two.
- A fixed-step restart may now take steps up to the source run's maximum
  step (the limit was 1e-5 s).
- The three BATCH 98 cases have run and moved to the archive file.
- Two check scripts that no longer ran are removed.

## Release 139dcb52 (2026-11-26): the coupled kernel written over a component count; a digit-for-digit check of the build (BATCH 98)

### Solver

- No change in results is intended. This release prepares a later 3-D
  solver without building any of it.
- `blockCoupledKernel.H` is written over a compile-time component count
  (`nComp`, 2 today) instead of naming x and y. The caller is unchanged. The
  closed-form 2 x 2 least-squares inverse stays as the 2-component version;
  a 3-component one is not written yet.
- The seven things the coupled step needs from a linear solver are stated
  once, in the kernel header, so that an iterative solver can be added later
  without touching the row assembly. The two thresholds that trigger a
  re-factorisation are constants of each solver class.
- The leftover branches of `momentumPressureCoupling` are removed. The key
  stays, only `blockCoupled` is accepted, and a missing key is refused. Every
  log line is unchanged.

### Cases and tools

- **BATCH 98, a check of this build.** Three short cases start from the same
  seed and run 60 steps each in one session: two on the solver of release
  ce33af99 (built from its tag as a reference library) and one on this build.
  The solver logs are then compared at every step: the 17-digit maxima of
  the fluid velocity, the clot velocity and the pressure, and two further
  logged quantities. The two reference runs must agree with each other first;
  then this build must agree with them digit for digit. Until that passes,
  results from this build should not be used.
- The two smaller-clot cases of BATCH 97 have run and moved to the archive
  file.
- The notebook check that executes the launch cell now takes the pending
  batch from the notebook itself.

## Release ce33af99 (2026-11-25): only the cases still to launch are built and checked; a narrower clot at the fork (BATCH 97)

### Solver

- No change. This release ships the solver of release 93bfa33a.

### Cases and tools

- **The active set.** The controls file now holds only the cases still to
  launch (5 children). The 104 cases that have already run moved to
  `cases/AM2020_planar_mural_detachment/archive/retiredChildren.json`;
  `scripts/retire_children.py revive <id> --root <scratch copy>` brings one
  back byte-identical, `apply` retires the returned ones at each release.
  `scripts/check_active_set.py` runs first in the build and refuses a returned
  case, a batch in the notebook tables that is not pending, a retired case
  name in a script the build runs, or a dry run that grows past its budget.
  The main dry run went from about 10,500 lines to about 3,500 and the whole
  build from over three hours to under half an hour.
- **BATCH 97, a narrower clot at the fork.** The generator admits a stadium
  `clot_override` (`width_D0`, `length_D0`, with the physical length pinned by
  `clot_length_phys_m`) on a clot child of the measured-angle fork series.
  `MCA_W86` is the 36.5 kPa fork run with the clot 0.86 D0 wide instead of
  0.92 D0, at the same 8 mm length; `MCA_W86_R` is 0.86 D0 wide and 5.16 mm
  long. The fluid gap between the clot and the parent wall goes from 3 and 5
  mesh cells to 6 and 8 on the same mesh. The question is whether a clot with
  a better-resolved gap is held at the fork or keeps sliding as the wider one
  does. Each case carries its scoring rules in `expectation`; a run is read at
  the last frame it wrote, against the wider clot's run at the same frame.
- The notebook's launch cell is now executed by two checks before a release
  (`scripts/check_notebook_cell_order.py`,
  `scripts/check_notebook_launch_cell.py`), after a release stopped on a name
  read before it was assigned.
- Unpacking a restart state shared by two cases reads the archive once
  (9 s instead of about 3 min on a 700 MB state). A case that reaches its end
  time before its step stop is now reported complete.
- The scripts of BATCH 96 (`slide_probe_gate.py`) and of earlier retired
  batches left the repository with their cases.

## Release 93bfa33a (2026-11-25): a restart probe of the late slide of a held clot (BATCH 96) and one measuring key

### Solver

- One measuring key, `tearIndicatorMin`. When it is absent the solver is
  unchanged. When it is present, the tear state is not raised in cells whose
  phase indicator is below it, so tearing in the dilute fringe of the clot is
  switched off without touching the clot body. It is a probe setting for one
  arm of BATCH 96, not a model choice: the only admitted value is 0.5, the
  solver refuses any other, and it logs `PHASE_CLOT_MEASURING_KEY` when the
  key is in use.
- The torn-network guard (`check_s23_torn_network.py`) pins the gated form of
  the tear law, and a new check, `check_probe_tear_gate_wiring.py`, confirms
  the key reaches the law and fails on a planted mis-wiring.

### Cases and tools

- BATCH 96 restarts one fork run (36.5 kPa, rupture stretch 1.80) from its
  24.2 ms state, where the clot starts to slide faster again at constant inlet
  pressure, and compares four arms: an unchanged control (`CTRL37`), fringe
  tearing switched off (`A_FT0`), the network viscosity time doubled
  (`B_TV2`), and the previous release's solver (`CTRL36`, a pinned build).
  The control must reproduce the slide, otherwise the comparison is void.
- Two short gate children (`CTRL37_G`, `A_FT0_G`) run first. A new script,
  `slide_probe_gate.py`, reads their logs and writes an exit code: both long
  arms may run, only the control may run, or the launch is refused. The
  notebook's second launch reads that code, so it must follow the first in the
  same runtime.

## Release 5803ee59 (2026-11-24): the skeleton/lumen row switch made continuous; its test batch (BATCH 95)

### Solver

- In the block-coupled step a cell's skeleton row used to switch to the lumen
  row (clot velocity set equal to the fluid velocity) at a fixed content
  threshold. As the content of a skeleton cell tends to zero, its row tends to
  a finite creep velocity and not to the fluid velocity, so the switch jumped
  by an amount that does not depend on the time step. A few dozen nearly empty
  cells beside a held clot flipped between the two rows every step; the
  transient time-step bound read this as a fast change and stalled the run.
- The switch is now a ramp (stage S37). Between half the residual threshold
  and the threshold itself the row is a blend of the skeleton row and a row
  that ties the clot velocity to the fluid velocity through the cell's own
  diagonal. Elastic face terms are weighted by the product of the two cells'
  ramp values. Cells above the threshold are unchanged bit for bit. There is
  no dictionary entry, and the solver refuses a non-positive residual
  threshold.
- The time-step log line gains five keys at its end: `transientF2`,
  `transientF7`, `transientNum2Ramp`, `transientNum2S1` and `nRampCells`.
- Kernel tests K22a to K22e compare the new kernel with a frozen copy of the
  earlier one (`scripts/s37_block_kernel_reference.H`).

### Cases and tools

- BATCH 95 tests the ramp: four fixed-time-step readers (5e-8, 5e-7, 2e-6 and
  5e-6 s, 50 steps each), four free-step arms of 300 steps (two on this
  release and two on the previous one as controls, from two saved states) and
  a start-up pair. The control arms run a pinned build of the previous
  release (`solver_library` `s36`).
- A new restart kind, `adaptive_dt`, restarts a saved state with the
  time-step controller free. A state written before release 17a93676 is
  admitted for it only with a recorded proof (`s33_state_proof`).
- The assessor scores the batch (`s37_run1`) and reports a case-relative path
  when a child cannot be read.

## Release ee3551ab (2026-11-21): the damage Laplacian without the lagged non-orthogonal correction; the fixed-time-step probe re-defined (BATCH 94); the round vessel's taper fixed (BATCH 93)

### Solver

- The phase-field damage equation's Laplacian is discretised without the
  explicit non-orthogonal correction (stage S36). The correction was built
  from the previous step's damage field and let a cell with no damage source
  exceed its neighbours on the skewed cells of the fork mesh. The uncorrected
  operator keeps the M-matrix property, so such a cell cannot exceed its
  neighbours. The implicit part is unchanged; there is no dictionary entry.
- `PHASE_CLOT_S34_HC_DG` gains `hcGateTolerance` (a per-cell tolerance from
  the solve's residual) and `hcZeroSourceMax` (the largest source over cells
  with no damage source, exactly 0 by construction).
- The solver refuses a damage-solver tolerance above 1e-12 or a non-zero
  `relTol`, so the gate's tolerance cannot be loosened from a dictionary.

### Cases and tools

- The step-count watcher takes its deadline from the case's own clock budget
  plus a margin, and logs when it starts, when it stops the run and when it
  gives up. It no longer gives up silently after a fixed hour.
- The fixed-time-step probe (BATCH 94): three children restart from the
  warm-up's last write of an earlier session at 5e-8, 5e-7 and 5e-6 s. The
  sibling-restart form of this kind is removed. A restart may name the
  release its state must come from (`restart_state_release`).
- The round vessel's taper finds the outlet column of points by tolerance:
  the mesh generator writes one column's x-coordinates with last-digit
  differences, and an exact comparison picked the wrong points.
- Checks: the selector's self-test prints each refusal in full; the
  time-scale check leaves copied returned-run fixtures out of its population.

## Release a4fd7b96 (2026-11-21): a round vessel, release 1: the wedge mesh and a flow-only geometry gate (BATCH 93)

### Cases and tools

- A new series `ax_ret`: an axisymmetric round vessel narrowing from the
  parent diameter to 0.7937 of it through a cosine taper with a 30 degree peak
  wall angle, meshed as a 5 degree wedge of 42,650 cells.
  - `ax_mesh.py` writes the wedge block mesh; `ax_taper.py` maps it onto the
    taper (both radial coordinates scaled, written at 17 digits);
    `ax_mesh_gate.py` checks the generated mesh against an analytic replica
    (point positions, wedge flatness, the wedge-face normals and the hoop
    ratio the axisymmetric clot step will need).
  - `ax_units.py` converts between physical and simulation units with the
    round cross-section's area.
- One child, `AX_STEADY` (BATCH 93): the open tube on the stock
  incompressible solver (SIMPLE), a Poiseuille inlet profile and a fixed
  outlet pressure. It is scored against round Hagen-Poiseuille flow (the
  parent's pressure gradient, the contraction loss).
- Every clot child of the series is refused by the generator until the clot
  solver admits a wedge mesh (`AX_ROLES_ADMITTED`).
- The generator prices the series' output through its own view of the
  series block, and the checks recognise a stock child by `ax_role steady`
  as they do by `mm_role steady`.
- New checks `scripts/check_ax_mesh.py` and `scripts/check_ax_scoring.py`;
  the dry run gains the series' sections.

## Release 17a93676 (2026-11-20): the reference content and the damage history carried with the clot's own limited flux; network pressure kept in compaction; a thresholded phase-field driver; the flat-fork tip-tear series (BATCH 91) and a fixed-time-step restart probe (BATCH 92)

### Solver

- The reference content, the intact reference content and the history field
  of the phase-field damage are carried with the clot content's own final,
  limited flux (stage S34). They were transported with their own operator
  and limiter, so the ratio of reference to content, which sets the volume
  factor of the rupture rule, and the history per unit content were not
  carried with the material.
  - `PHASE_CLOT_CONTENT_FCT` gains `refHullOut=`, the count of cells whose
    carried ratio leaves the hull of its donors; each
    `PHASE_CLOT_S23_EVENT` line gains `Rold=`, `Rlow=` and `RstencilD=`.
- The phase-field damage no longer softens the network pressure in
  compaction: the pressure is `max(pU, 0) + min(pD, 0)`, with `pU` the
  undamaged and `pD` the damaged expression. Only the tensile part is
  degraded.
- The phase-field driver is thresholded: `Hc = max(H - w_c, 0)`, where `w_c`
  is the active skeleton law's own energy at the uniaxial state of the
  rupture stretch, evaluated by the same function that drives `H`. Below it
  the phase field has no source. `PHASE_CLOT_S34_CONFIG` prints the stretch,
  the energy and the law.
  - In planar and equibiaxial states the same energy is reached at lower
    stretches than the uniaxial rupture stretch.
- New log line `PHASE_CLOT_S34_HC_DG`: after each damage solve, the cells
  with no source (`Hc = 0`) whose damage exceeds every face neighbour's by
  more than the solve's tolerance. A correct solve gives 0.

### Cases and tools

- A clot child of a Y series may name its own small-strain shear modulus,
  `G0_phys_pa`. Three new children of the measured-angle bifurcation
  (BATCH 91, one child a launch): `MCA_TT_S29_R18` (29.3 kPa, onset and
  rupture stretches 1.50 and 1.80), `MCA_TT_S36_R155` (36.5 kPa, 1.30 and
  1.55) and `MCA_TT_S36_R18` (36.5 kPa, 1.50 and 1.80); launch 1 re-runs
  `MCA_S29` on this release.
- A restart kind `fixed_dt`: the restarted child runs at a fixed time step
  (`adjustTimeStep no`). Four children, `FD_W`, `FD_8`, `FD_7` and `FD_6`
  (BATCH 92, one launch at concurrency 1), restart from a returned state of
  `MCA_NT`: a warm-up, then three reading children at 5e-8, 5e-7 and
  5e-6 s that restart from the warm-up's last write. A restart from a state
  written before this release is refused for every other kind.
- The assessor scores the fixed-step children (the ratio of the median
  per-step change at the largest and smallest step) and gates the new S34
  log lines; the Y scorer reads the ruptured fraction from the tear events.
- New check `scripts/check_s34_damage_threshold.py`; the dry run gains the
  S34 and fixed-step sections.

## Release 3b454c08 (2026-11-19): rupture on the total stretch, a damage history carried with the clot, plasma viscosity in the clot drag; a no-tearing clot child (BATCH 88 launch 3)

### Solver

- The fibre rupture rule reads the total stretch of the network (stage S33).
  The stored elastic tensor is isochoric and the volume change sits in the
  network content against its reference, so the rule now compares
  `cbrt(reference/content) * sqrt(max eigenvalue)` with the damage onset and
  rupture stretches. The test is a product form with no division.
  - The volume factor is applied in skeleton cells only. Where the content
    is below the skeleton threshold the rule reads the isochoric stretch.
  - One function gives both the damage target and the tear test.
  - When a dilated cell loses its last intact network, its reference content
    is reset together with the elastic tensor. Each event line carries
    `lambdaTotal=` and `refReset=`.
- The history field of the phase-field damage is transported with the clot
  content, with the content's own conservative upwind operator. It was kept
  per grid cell before, so material arriving in a cell inherited the history
  of whatever had been there. The history is set to zero where content is
  released.
- The drag between the clot skeleton and its pore fluid uses a separate,
  required dictionary entry `nuPore`. The open flow keeps `nu`.
- Log records: `binder=` in `PHASE_CLOT_DT` names the bound that set the
  step and `trim=` the end-of-step trim; `PHASE_CLOT_S19` gains
  `patternRebuildCause=`; `PHASE_CLOT_DAMAGE_DRIVER` gains `HoverRaw=` and
  `HrawMax=`; `PHASE_CLOT_RUPTURE` gains the two total-stretch maxima.
- The derived bulk platelet content is written as `NPbulk`. It was `NP`,
  which collided with `nP` on a case-insensitive file system.

### Cases and tools

- `template/system/fvSolution` declares the linear solver of `H`, and the
  generator refuses a template without it.
- A clot child of a Y series may name its own rupture stretches and fracture
  energy, and a series may hold more than one clot child.
- New child `MCA_NT` (BATCH 88, launch 3): the stiff clot at the
  measured-angle bifurcation with both damage routes out of reach.
- The pore-fluid viscosity of the three rescaled Y series is plasma at 37 C,
  1.30 mPa s. Every other series keeps `nuPore` equal to `nu`.
- The 8 GiB output cap of a wide series applies to each launch set. An
  unfiltered generation of a series above the cap is refused;
  `scripts/generate_whole_matrix.py` generates the whole matrix in launch
  sets for the checks that need every child.
- The restart driver knows a declared restart kind, `step_halved`, which
  lets a restart differ from its source in `maxCo`, `maxDeltaT` and
  `beAccuracyEpsilon` only, none larger than the source's.
- The assessor judges the body's zig-zag score at the full writes and
  reports its maximum over all steps. The Y scorer gains `plug_speed_ratio`.
  `run_digest.py` prints the CPU model.
- The restart probes of BATCH 90 belong to release f106d2b5: a restart from
  a state written by that release is refused on this one.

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
