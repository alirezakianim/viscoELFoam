# Numerics

How the solver advances the model of [MODEL.md](MODEL.md) in time: the order
of operations in a step, the transport schemes, the block-coupled solve, and
the time-step bounds. Function names refer to
`user-applications/phaseClotAxisymmetricFluid/phaseClotAxisymmetricFluid.C`
unless another file is named.

Contents:

1. [One time step](#1-one-time-step)
2. [Content transport](#2-content-transport)
3. [Network strain transport](#3-network-strain-transport)
4. [The block-coupled step](#4-the-block-coupled-step)
5. [Time-step control](#5-time-step-control)
6. [Restart](#6-restart)

## 1. One time step

The solver is a `foamRun` module derived from `incompressibleFluid`. The
generated cases run one PIMPLE outer iteration per step
(`nOuterCorrectors 1`; the case generator refuses other values). The step is:

1. **Time-step choice.** `foamRun` calls `maxDeltaT()`, which returns the
   smallest of the bounds of section 5. The bounds that need the previous
   step's solve read values stored by it.
2. **Transport and growth** (`prePredictor()`, first PIMPLE iteration only):
   - `updateDerivedFields()`: `q`, the interface normal and delta, the
     interface shear, the adhesion speed and the diagnostic `Vn`;
   - `updateReleasedIndicator()`, `updateBondHold()`, `reportWoundState()`:
     wall and release bookkeeping (diagnostic in this release, see
     [MODEL.md](MODEL.md#14-walls));
   - `solvePhaseField()`: `nPhaseCorrectors` passes, each starting again from
     the step's accepted state, of the content transport (section 2) and the
     free-platelet transport and deposition; the last pass is kept;
   - `solvePlatelets()`: the free-platelet deviation `e`.
3. **Network mechanics, explicit** (also in `prePredictor()`):
   - `solveElasticStrain()`: the `be` transport (section 3), the pending-fibre
     rotation and the rupture law (`ruptureOverstretchedNetwork()`);
   - `elasticStress()` into the written field `sigmaElastic`;
   - `solvePassiveDisplacement()`, `solveDamage()` (phase-field fracture),
     `releaseDetachedMaterial()`, `commitWallBonds()`;
   - `updatePermeability()`.
4. **Momentum matrices** (`momentumPredictor()`): the phase fractions, the
   drag `K` and the permeability, and the fluid and network matrices with the
   implicit elastic tangent. Under `blockCoupled` nothing is solved here.
5. **The block solve** (`pressureCorrector()` calls
   `solveBlockCoupledStep()`): one direct solve for `(Ux, Uy, Vsx, Vsy, p)`,
   which also stores two of the time-step bounds for the next step.
6. **After the solve** (`postSolve()`): balance and diagnostic lines, the
   load ratio, the transient rate for the next step's bound, the content
   moments at write times, and the restart state.

The elastic force, the drag and the network pressure are therefore evaluated
on the state reached before the momentum solve, with the velocities of the
previous step; the elastic tangent and the Kelvin-Voigt viscosity make the
stress increment implicit.

## 2. Content transport

The contents `thetaC` and `thetaH`, the deposited reference `thetaNetRef` and
the damage partition are carried by the network flux `phiSkelOwn`
(`solveContentComponents()`):

1. **Predictor.** Each content is solved implicitly with first-order upwind
   weights. Upwind weights do not depend on the field, so the matrices are
   M-matrices and the contents' fluxes add up exactly to the total.
2. **Correction.** The antidiffusive flux
   `A_f = F_f (w_lin - w_up)(f_owner - f_neighbour)` (the difference between
   the linear and the upwind face flux) is added with a Zalesak limiter
   `lambda_f` in [0, 1] (`fctLimiter()`, `fctApply()`): each cell's new value
   stays within the minimum and maximum of the predictor and the old value
   over the cell and its face neighbours. Boundary faces carry no correction.
3. **One limiter.** `lambda_f` is the minimum of the limiters of `thetaC`,
   `thetaH`, their total and `thetaNetRef`. A field whose antidiffusive flux
   on a face is exactly zero imposes no constraint there. The effective face
   weight `w_up + lambda (w_lin - w_up)` is reused for the face value of the
   network's momentum flux and for the free-platelet deviation `e`.
4. **Damage partition.** Each part of the partition takes its donor cell's
   share of the content's limited flux (`damagePartitionKernel.H`), followed
   by a zero-sum composition correction with its own limiter, so the parts
   remain non-negative and sum to the content.

The correction chooses between the low- and high-order values of the same
physical flux; it adds no flux of its own, and there is no interface
compression.

## 3. Network strain transport

- `be` is advanced by `beTransport::solve()`
  (`user-applications/beTransport/beTransport.H`) with the stretch term
  explicit and iterated `beCorrectors` times. The first time step (time index
  1) uses Euler whatever the `ddtSchemes` entry, because a scheme such as
  `backward` has only one old time level there; later steps use the case's
  scheme.
- The velocity gradient is built by Gauss from a face velocity whose normal
  component is the network flux, so its trace is the flux divergence
  (`skeletonStretchGradient()`). The same gradient drives the pending-fibre
  rotation and the time-step bounds on `be`.
- After the solve, `be` is rescaled to unit determinant, the rupture law is
  applied, and the solver stops if the smallest leading minor of `be` is not
  positive.

## 4. The block-coupled step

`momentumPressureCoupling blockCoupled` is required in this release.
`solveBlockCoupledStep()` reads the matrices and fields the solver has
already built and passes them to the OpenFOAM-free kernel
`blockCoupledKernel.H`.

**Unknowns.** Five per cell, interleaved: `Ux, Uy, Vsx, Vsy, p`. In a lumen
cell (no network row, see [MODEL.md](MODEL.md#3-momentum-and-mass-two-velocities-one-pressure))
`Vs` is not an unknown: every coefficient on it is moved onto the same cell's
`U`, and `Vs = U` is restored after the solve.

**Rows.**

- Momentum rows: the diagonal, off-diagonals and source of the assembled
  fluid and network matrices (boundary coefficients included, as
  `fvMatrix::solveSegregated` forms them), plus the drag pair
  `K(U - Vs)` and `(K + K_res)(Vs - U)`, and `phi grad p` from the Gauss
  linear gradient on both phases' rows. The network rows add the elastic
  force `F_el` (explicit) and, with `networkViscosity kelvinVoigt`, the
  viscous operator including its transpose cross terms.
- Pressure row: the sum over the cell's faces of the mixture face flux, with
  an implicit Rhie-Chow term whose coefficient comes from the face-assembled
  inverse of the 2x2 drag-coupled block, and the elastic face correction on
  faces where both sides carry a network row.

**Non-orthogonality.** The matrix is factorised once per step and
back-substituted `nNonOrthogonalCorrectors` times, the explicit
non-orthogonal correction being updated from the new pressure between
back-substitutions. The value 1 is refused (it would lag the correction);
use 0 on an orthogonal mesh or 2 or more.

**Linear solvers** (`blockLinearSolver`):

- `pardiso` (default): Intel MKL PARDISO, real unsymmetric (`mtype 11`),
  with scaling, matching, at most two iterative-refinement steps and a pivot
  perturbation of 1e-13. A perturbed pivot is refused. MKL is not linked:
  `libmkl_rt.so.3`, or the file named by the environment variable
  `PHASE_CLOT_MKL_RT`, is loaded at run time, and the solver refuses an MKL
  that does not report version 2026.1. `blockSolverThreads` sets the thread
  count (0: `MKL_NUM_THREADS` if set, else the physical cores).
  `blockSolverReproducible` (default `true`) selects MKL's conditional
  numerical reproducibility at that thread count.
- `umfpack`: SuiteSparse UMFPACK on the matrix itself (its rows are
  equilibrated). The symbolic factorisation is kept while the sparsity
  pattern is unchanged. `blockSolverThreads > 0` sets the OpenBLAS thread
  count. MKL is not loaded.

The three keys are refused unless `momentumPressureCoupling blockCoupled` is
set.

**Run-time refusals.** The step stops on: a parallel run (it is serial); a
mesh that is not two-dimensional in x-y with an empty z direction; a mesh
without patches named `inlet` and `outlet`; any wall face bonded under clot
material; a singular or sign-indefinite 2x2 block where the network pressure
acts.

**Output.** `U`, `Vs` and `p` are written back; `phi` becomes the mixture face
flux and `phiFluidOwn` and `phiSkelOwn` the phases' own fluxes (zero network
flux through walls). One `PHASE_CLOT_S19` line per step reports the solve:
linear solver, timings, matrix size and fill, residuals, the continuity
error, inlet and outlet flux, and the Kelvin-Voigt power.

## 5. Time-step control

Set `adjustTimeStep yes` and `maxCo` and `maxDeltaT` in `controlDict` as for
any OpenFOAM case. The solver's `maxDeltaT()` then lowers the step further.
Every bound is computed from the current fields without a safety constant
other than those stated; no field is limited to satisfy a bound.

### The bounds

| Binder label | Bound | Kind | Evaluated |
| --- | --- | --- | --- |
| `fluidCo` | OpenFOAM's Courant limit on the mixture flux `phi`, from `maxCo` | stability | current |
| `carrier` | Courant number of the network flux `phiSkelOwn` at most 0.5 | stability | current |
| `netDiff` | network-pressure diffusion number at most 0.2 | stability | from the previous block solve |
| `elastic` | as-solved elastic stability | stability, strict | from the previous block solve |
| `be` | positivity of the explicit `be` stretch | stability, strict | current |
| `beAccuracy` | content-weighted accuracy of the `be` stress shape | accuracy | current |
| `transport` | accuracy of the transport of the network stress | accuracy | current |
| `transient` | accuracy of the change of `Vs` over a step | accuracy | from the previous step |
| `max` | `maxDeltaT` of `controlDict` (and any `fvModels` limit) | user | current |
| `growth` | OpenFOAM's growth limit, `deltaTFactor` (1.2 by default) times the last step | user | current |

`ε` below is `beAccuracyEpsilon` (default 1e-2, refused outside (0, 5e-2]).
Sums run over cells; `V_P` is the cell volume.

**Network flux Courant number (`carrier`).**

```math
\Delta t\le\Big[\max_P\frac{1}{V_P}\sum_{f\in P}|F_{s,f}|\Big]^{-1},
```

which is a Courant number of 0.5 in OpenFOAM's convention.

**Network-pressure diffusion (`netDiff`; stages S25, S27, S28).** The network
pressure acts explicitly; its diffusion number is held below 0.2:

```math
\Delta t\le\frac{0.2}{\max_P r_P},\qquad
r_P=\frac{\varphi_{s,P}\;i_{A_S,P}\;\sigma_P\;(\max_{f\in P}\Delta_f)^2}{\rho}\;\mathrm{fac}_P .
```

- `Delta_f` is the face delta coefficient (internal faces only).
- `i_A_S` is the network mobility projected by the pressure (the Schur
  complement of the cell's 2x2 drag-coupled block): with the block
  `[A B; C D] = [A_U + K, -K; -(K + K_res), A_Vs + K + K_res + A_KV]` and its
  inverse `i`,
  `a_S = i10 phi_f + i11 phi_s`, `c_E = phi_f i01 + phi_s i11`,
  `r_A = phi_f(i00 phi_f + i01 phi_s) + phi_s a_S` and
  `i_A_S = i11 - a_S c_E/r_A`. `A_KV` is the Kelvin-Voigt diagonal.
- `sigma_P` is the slope of the applied network pressure with respect to the
  intrinsic fraction `a` (S27): `w_Pi dp_n/da` on the packing branch
  (`a >= phi0`) and `w_Pi dp_n/da s_I` on the tension branch, with

```math
\frac{dp_n}{da}=K_n g_D G\,\frac{(a_{\mathrm{pole}}-\varphi_0)\big[(a-\varphi_0)^2+\varphi_0(a_{\mathrm{pole}}-\varphi_0)\big]}{\big[a\,(a_{\mathrm{pole}}-a)\big]^2}.
```

- `fac_P` accounts for torn faces (S28): it is 1 for a cell without a torn
  face. For a cell with torn faces it is the larger of 1 (if it also has an
  untorn face) and `max_f s_f (sigma_C/sigma_P)` over its torn faces, where
  `s_f` is the packing scale the torn-face rule applies and `sigma_C` the
  slope of the compressive branch alone (equal to `sigma_P` for `a >= phi0`,
  zero below).
- Cells without network (`phi_s = 0`) or with a non-positive slope are
  skipped. `networkPressureWeight contentRatio` is refused when the torn set
  is not empty.

The rate is computed in the block solve of step n and bounds step n + 1.

**Elastic stability (`elastic`; S26).** With the elastic tangent and the
Kelvin-Voigt term implicit, the elastic mode is stable at any step while the
true tangent stiffness is at most four times the stiffness assembled in
`Gamma_t`. Per cell, `r = k_true/k_used` is that ratio: `k_used` is the
`k_eff` of [MODEL.md](MODEL.md#6-deviatoric-network-stress), and `k_true` the
same mix with the intact part's largest wave stiffness (the largest
eigenvalue of `be` under the shipped law). Then

```math
\mathrm{rate}_P=\frac{a'\,(r-4)_+}{2\,(1-a'+\mu')\,\Delta t},\qquad
a'=i_{A_S}\,g,\qquad \mu'=\frac{i_{A_S}\,\varphi_s}{\Delta t},\qquad
\Delta t\le\frac{1}{\max_P\mathrm{rate}_P},
```

where `g` is the diagonal of the implicit tangent per unit volume. The rate
is zero wherever `r <= 4`. It is computed in the block solve and bounds the
next step.

**`be` positivity (`be`; S26).** The explicit stretch keeps `be` symmetric
positive definite if `dt rate_be < 1` in every cell, with

```math
\mathrm{rate}_{be}=\max\big(0,\;-\lambda_{\min}(\mathbf L_c^{-1}\mathbf X\,\mathbf L_c^{-T})\big),\qquad
\mathbf X=\mathbf B\,\mathbf L^{T}+\mathbf L\,\mathbf B+r_\tau\mathbf I,\qquad \mathbf B=\mathbf b_e=\mathbf L_c\mathbf L_c^{T},
```

`L` the network velocity gradient of section 3 and `L_c` the Cholesky factor
of `be`.

**`be` accuracy (`beAccuracy`; S26.1).** With the stress shape
`s_P = theta_P G_P |dev be_P|`, the weight `w_P = V_P s_P^2` and
`sigma_P` the largest singular value of the network velocity gradient:

```math
\Delta t\le\varepsilon\sqrt{\frac{\sum_P w_P}{\sum_P w_P\,\sigma_P^2}} .
```

The weighting by content keeps cells with almost no network from setting the
step.

**Transport accuracy (`transport`; S26.1).** With the network stress content
`s = theta G dev(be)` and its advection by `Vs` computed with linear face
values:

```math
\Delta t\le\frac{2\varepsilon}{r_a},\qquad
r_a=\frac{\big|(\mathbf V_s\cdot\nabla)\,s\big|_V}{|s|_V},\qquad |x|_V^2=\sum_P V_P\,|x_P|^2 .
```

**Transient accuracy (`transient`; S26.1).** With the content weights
`w_P = theta_P V_P` and `|v|_w^2 = sum_P w_P |v_P|^2`, after step n:

```math
r^{\,n}=\frac{|\mathbf V_s^{\,n}-\mathbf V_s^{\,n-1}|_w}{\Delta t^{\,n}\,D^{\,n}},\qquad
D^{\,n}=\max\big(|\mathbf V_s^{\,n}|_w,\;|\mathbf V_s^{\,n-1}|_w,\;|\mathbf U^{\,n}|_w\big),\qquad
\Delta t^{\,n+1}\le\frac{2\,\varepsilon_{C1}}{r^{\,n}},\quad \varepsilon_{C1}=\frac{\varepsilon}{2}.
```

The bound is inactive when `Vs` did not change. Because `D` bounds the change,
the bound is never below `epsilon_C1 dt^n`.

**Strict bounds.** OpenFOAM's `adjustDeltaT` may raise the chosen step by
less than 1 % to land on a write time. The two stability bounds that must not
be reached, `elastic` and `be`, are therefore presented to the minimum as
`dt_bound/1.01`; the log shows the bounds themselves. A `functions` entry of
type `setTimeStep` would bypass all of this and is refused at start-up.

**Logged but not applied.** `dtWave` (the explicit shear-wave limit
`elasticCourant h_min/c_s`), `dtKV` and `dtKVTangent` (the Kelvin-Voigt
relaxation time `rho nu/G` times `elasticRelaxCourant`) and `dtBeAccMax` (the
per-cell form of the `be` accuracy bound) are printed for comparison only.

### Reading `PHASE_CLOT_DT`

One line per step, printed at the start of the step, gives `deltaT`, each
bound by name (`dtFluidCo`, `dtElastic`, `dtBe`, `dtBeAcc`, `dtTransient`,
`dtTransport`, `dtCarrier`, `dtNetDiff`, `dtMax`, `dtGrowth`, and the logged
ones) and `binder=`, the label of the smallest. `binder=writeAlign` means the
step is below every bound because OpenFOAM shortened it to reach a write or
function-object time. Further keys name the cell of the binding bound
(`minBoundCell`, `netDiffCell`, `elasticCell`, `beRateCell`, `carrierCell`)
and the inputs of the network-pressure and elastic bounds at their cells.

## 6. Restart

A run can be continued from any full write.

- Fields that carry state are written and read back: among them `be`, `Vs`,
  `e`, the contents and their reference, the damage partition, the pending
  fibre (`thetaPendingB`, `thetaPendingP`, `pendingAxis`, `pendingStretch`,
  `pendingPressure`, `thetaTaut`), `phiSkel`, and the phase fluxes
  `phiFluidOwn` and `phiSkelOwn`.
- The scalar state that a step reads before it writes it, including the two
  lagged time-step rates and the transient rate, is written to
  `<time>/uniform/phaseClotState` and read back all-or-none
  (`PHASE_CLOT_S25_RESTART` reports `state=restored` or `state=seeded`).
- Related fields are read all-or-none and refused if only some are present:
  `thetaC`, `thetaH` and `nP`; the damage partition with `thetaNetRefIntact`;
  the pending fibre.
- A restart from a time directory without `phiSkel` is refused: the old time
  of the phase fractions cannot be restored without it.
- The generated cases write with `writePrecision 17`.
- The case scripts include a restart driver,
  `cases/AM2020_planar_mural_detachment/scripts/restart_driver.py`, which
  picks the last full, intact write (never `latestTime`, which may be a
  partial frame) and sets `startFrom startTime`; see
  [USER_GUIDE.md](USER_GUIDE.md#5-restarting).
