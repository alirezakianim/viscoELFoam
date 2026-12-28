# Limitations

Read this before using the solver or anything computed with it.

## Status

- This is research code. The model has not been validated against
  experiments, and no parameter value in the solver or in the case series is
  claimed to be calibrated for blood, for platelets or for any clot.
- It must not be used for clinical decisions, diagnosis, or the design or
  assessment of medical devices.
- Interfaces (dictionary keys, log lines, file layout) change between
  releases. Earlier behaviour is not kept behind switches; it is reproduced
  from the tag of the release that had it. The published history starts at
  0.2.1, so the behaviour of earlier releases cannot be reproduced from this
  repository.

## What the current build can run

- **Two-dimensional, planar.** The block-coupled step, which this release
  requires, solves an x-y problem on a mesh one cell thick in z with `empty`
  front and back patches, and refuses any other mesh. The name
  `phaseClotAxisymmetricFluid` is historical: axisymmetric (wedge) and
  three-dimensional cases cannot be run.
- **Serial.** The block-coupled step refuses a parallel run.
- **Free clots.** The block-coupled step refuses to run while any wall face
  under clot material is bonded, so the wall-adhesion model is not usable in
  this release. On walls the network slips without friction.
- **No particles, no plasticity, no heat transfer, no GPU code.** Coupling to
  Lagrangian particles is planned (see the README roadmap).
- **One application.** Only blood-clot cases are supplied, and only
  these have been run.
- **Blood is a Newtonian, laminar fluid** with constant viscosity.
- **Patch names.** The mesh needs patches named `inlet` and `outlet` and at
  least one patch of type `wall`.
- **Linear solver.** The default block solver needs Intel MKL version 2026.1
  at run time; otherwise set `blockLinearSolver umfpack`.

## What the shipped cases exercise

- Every child that runs on this release has platelet deposition switched off
  (`plateletTransportOnly yes`, `alpha 0`, `k0 0`) and a single material
  (`coreShell no`). The growth path and the core and shell blend are in the
  code but are not exercised by any shipped case.
- 17 of the 71 children run on earlier solver releases and need those
  libraries. Their source is not published, so these children cannot be run
  from a clone ([USER_GUIDE.md](USER_GUIDE.md#4-running-children)).
- The free-platelet concentration `w` feeds only diagnostics; deposition
  uses the free-platelet number `nP`.

## Model limitations

- **Diffuse interface.** The clot edge is spread over several cells (the case
  generator requires at least four cells across it). Quantities near the edge
  depend on the mesh and on the thresholds that decide where a network row
  exists (`residualChi`, `residualPhiS`). The indicators `q` and `ind` are not
  volume fractions.
- **Constitutive choices.** The deviatoric law is neo-Hookean in the elastic
  left Cauchy-Green tensor, or the optional Valanis-Landel law; the network
  pressure is a pole law whose bulk coefficient and pole are case
  parameters. Some parameters have no measured source, and the source code
  says so where they are declared; for example the wall adhesive strength
  and the default deposition cap.
- **Two damage mechanisms coexist.** The network-rupture law (stretch and
  volumetric tear, with a timed release) and the phase-field fracture damage
  `Dg`. Content that the phase-field damage releases is removed from the
  domain, not tracked as a fragment.
- **Explicit terms.** The `be` stretch and the elastic force at the start of
  a step are explicit (an implicit tangent and the Kelvin-Voigt viscosity act
  on the increment). The time-step bounds of [NUMERICS.md](NUMERICS.md) keep
  these terms stable and within a declared accuracy; they can make steps
  short.

## Known open issues

These are recorded in the project's tracker under the identifiers given.

- **The network-diffusion bound covers internal faces only (OI-97).** The
  bound is evaluated over internal faces with the orthogonal delta
  coefficients. The torn-face rule also rewrites the force on a torn cell's
  boundary faces and uses the non-orthogonal coefficients. Those boundary
  faces are not covered by the bound.
- **The volumetric tear ratio does not follow the critical stretch (OI-98).**
  The default `volumetricTearRatio` 21.95 equals 2.8 cubed, matching the
  default `networkCriticalStretch` 2.8. A case that lowers the critical
  stretch keeps 21.95 unless it sets the ratio itself; the shipped
  `s262_wideclot` children use a critical stretch of 1.55 with the default
  ratio. Whether the tear ratio should follow the critical stretch is open.
- **A log-only instrument mixes events with rates (OI-99).** `tornMaxDeltaA`
  on `PHASE_CLOT_S23` reports the largest step change of the intrinsic
  fraction `a` over torn cells. A volumetric tear resets the reference
  content, which changes `a` in one step, so the instrument records tear
  events as well as compaction. It drives nothing.
- **The transient-accuracy bound can hold the step small (OI-100).** The
  change of `Vs` from one step to the next can stop shrinking as the step
  shrinks; the transient bound of S26.1 then keeps the step small for long
  periods. The suspected cause is the torn set changing membership from step
  to step, which switches the torn-face rule on and off at the affected faces.
  The results remain valid (the bound only shortens steps), but runs become
  expensive. No fix is designed.
- **Broken content has no size (OI-101).** Fully ruptured network is a
  continuum without a fragment size. Debris in contact with a no-slip wall
  therefore moves at the speed of the fluid in the wall-adjacent cells, which
  depends on the mesh spacing, whereas a fragment of finite size would move
  with the fluid at its centre. There is no wall friction model either. A
  fragment-size model is a possible future addition.

## Limits of the testing

The offline test suite checks the case files, the solver's source text and
its numerical kernels; it does not compile the solver against OpenFOAM or run
a case ([VERIFICATION.md](VERIFICATION.md)).
