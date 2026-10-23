# Model

This document states the equations that the solver module
`phaseClotAxisymmetricFluid` (in `user-applications/phaseClotAxisymmetricFluid/`)
assembles in release 0.2.1. It describes the code as it stands. Where an
equation is evaluated by a named function, the function is given so that the
statement can be checked against the source.

The model is research code. It has not been validated against experiments,
and no parameter value in it is claimed to be calibrated for blood or for any
clot. See [LIMITATIONS.md](LIMITATIONS.md).

Contents:

1. [Conventions](#1-conventions)
2. [Phase representation](#2-phase-representation)
3. [Momentum and mass: two velocities, one pressure](#3-momentum-and-mass-two-velocities-one-pressure)
4. [Interphase drag and permeability](#4-interphase-drag-and-permeability)
5. [Network strain: the elastic left Cauchy-Green tensor](#5-network-strain-the-elastic-left-cauchy-green-tensor)
6. [Deviatoric network stress](#6-deviatoric-network-stress)
7. [Network pressure](#7-network-pressure)
8. [Network damage, rupture and release](#8-network-damage-rupture-and-release)
9. [The torn network](#9-the-torn-network)
10. [Kelvin-Voigt network viscosity](#10-kelvin-voigt-network-viscosity)
11. [The elastic force on the network and the block coupling](#11-the-elastic-force-on-the-network-and-the-block-coupling)
12. [Phase-field fracture and cohesive release](#12-phase-field-fracture-and-cohesive-release)
13. [Platelets and growth](#13-platelets-and-growth)
14. [Walls](#14-walls)
15. [Load ratio and time scale](#15-load-ratio-and-time-scale)
16. [Sources](#16-sources)

## 1. Conventions

- **Geometry.** The current build solves two-dimensional planar problems:
  an x-y mesh one cell thick in z, with `empty` front and back patches. The
  solver's name is historical; axisymmetric (wedge) meshes are refused by the
  block-coupled step (see [NUMERICS.md](NUMERICS.md)).
- **Units.** SI throughout. As in OpenFOAM's incompressible solvers, the
  pressure `p` is kinematic (pressure divided by the density `rho`), and the
  momentum equations are kinematic.
- **Velocities.** `U` is the interstitial velocity of the fluid (blood). `Vs`
  is the velocity of the clot's fibrin network, called the skeleton in the
  source. `Us` is not a velocity: it is a passively transported displacement
  kept for diagnostics (`solvePassiveDisplacement()`), and no equation of the
  model reads it.
- **Keys.** Names in `code` that are not fields or functions are entries of
  `constant/phaseClotProperties` unless stated otherwise. Their defaults and
  admissible values are listed in [USER_GUIDE.md](USER_GUIDE.md).
- **Stage labels.** Comments in the source and some log keys carry stage
  labels such as S23 or S26.1. Each label is a development stage; the stages
  are summarised in [CHANGELOG.md](CHANGELOG.md).

## 2. Phase representation

The clot is represented by two transported solid contents, the volume
fractions of network in the core and in the shell: `thetaC` and `thetaH`.
There is no Cahn-Hilliard phase field and no level set; the interface is the
diffuse edge of the content. With `phi0 = skeletonVolumeFraction`, the
nominal solid fraction of deposited network:

```math
\theta=\theta_C+\theta_H,\qquad
\mathrm{ind}=\frac{\max(\theta,0)}{\varphi_0},\qquad
q=1-\frac{\theta}{\varphi_0}.
```

`ind` (`phaseIndicator()`) is a clot indicator and `q` (field `q`) a fluid
indicator. Neither is a volume fraction and neither is clamped: `ind` exceeds
1 where the network is compacted beyond its nominal density. The volume
fractions used in the momentum equations are

```math
\varphi_s=\min\big(\max(\theta,0),\,0.9\big),\qquad \varphi_f=1-\varphi_s
```

(fields `phiSkel` and `phiFluid`). The interface normal and the interface
delta function are taken from the content (`updateDerivedFields()`):

```math
\mathbf n=\frac{-2\nabla(\theta/\varphi_0)}{\max\big(|2\nabla(\theta/\varphi_0)|,\;g_{\mathrm{floor}}\big)},
\qquad
\delta_\Gamma=\frac{|\nabla\theta|}{\varphi_0},
```

with `g_floor = gradFloor` (fields `phaseNormal` and `interfaceDelta`).

**Deposited reference.** `thetaNetRef` holds the content as it was
deposited. It starts equal to `theta`, is transported with the content, is
increased by new deposit, and is reset to `theta` by a volumetric tear
(section 8). The difference `theta - thetaNetRef` is compaction (positive) or
dilation (negative) of the network relative to its as-deposited state.
`thetaNetRefIntact` is a second reference carried with the intact share only;
it is a diagnostic (log key `PHASE_CLOT_REFI`) and no equation reads it.

**Core and shell.** With `coreShell yes`, the shell label `shell` (1 in the
shell, 0 in the core) blends the material parameters geometrically:

```math
G = G_{\mathrm{core}}\left(\frac{G}{G_{\mathrm{core}}}\right)^{s},\qquad
G_c = G_{c,\mathrm{core}}\left(\frac{G_c}{G_{c,\mathrm{core}}}\right)^{s},\qquad
k_{0p} = k_{0p,\mathrm{core}}\left(\frac{k_{0p}}{k_{0p,\mathrm{core}}}\right)^{s},
```

where the unsubscripted values are the shell's (`G`, `Gc`, `k0p`) and `s` is
the label clipped to [0, 1] (`updateMaterialFields()`). Under
`materialLabelBasis contentComposition` the label is derived as
`s = thetaH/theta`; under the default `transportedLabel` it is transported
with the content. With `coreShell no` (the default) the material is uniform.
The second Lame parameter is `lambda = 2 G nu_p/(1 - 2 nu_p)` with
`nu_p = poissonRatio`.

**Content transport.** Each content is carried by the network's own face
flux `F_s` (field `phiSkelOwn`), which is zero through walls:

```math
\partial_t\theta_k+\nabla\cdot(F_s\,\theta_k)=0,\qquad k\in\{C,H\}.
```

The discretisation is an implicit first-order upwind predictor followed by a
flux-corrected (Zalesak) antidiffusive correction with one limiter shared by
every transported content; see [NUMERICS.md](NUMERICS.md). The deposited
reference uses the same flux and the same limiter, and each part of the
damage partition (section 8) takes its donor cell's share of the content's
limited flux, so the parts stay non-negative and sum to the content.

## 3. Momentum and mass: two velocities, one pressure

The fluid and the network each carry a momentum equation, coupled by drag
and sharing the pressure. Written per unit volume and divided by the density,
as assembled in `momentumPredictor()` and solved together in
`solveBlockCoupledStep()`:

**Fluid**

```math
\varphi_f\,\partial_t\mathbf U+\nabla\cdot(F_f\,\mathbf U)-\mathbf U\,\nabla\cdot F_f
+\varphi_f\,\mathcal D_\nu(\mathbf U)
+K\,(\mathbf U-\mathbf V_s)+\varphi_f\nabla p=0
```

**Network** (in cells where a network exists, see below)

```math
\varphi_s\,\partial_t\mathbf V_s+\nabla\cdot(F_{\theta}\,\mathbf V_s)-\mathbf V_s\,\nabla\cdot F_{\theta}
+(K+K_{\mathrm{res}})(\mathbf V_s-\mathbf U)+\varphi_s\nabla p
=\mathbf f_{\mathrm{el}}+\nabla\cdot\big[\nu_3(\nabla\mathbf V_s+\nabla\mathbf V_s^{T})\big]
+\nabla\cdot\big[\Gamma_t\nabla(\mathbf V_s-\mathbf V_s^{\,n})\big]
```

**Mixture continuity**

```math
\nabla\cdot\big(\varphi_f\,\mathbf U+\varphi_s\,\mathbf V_s\big)=0 .
```

The terms are:

- `F_f = interpolate(phiFluid) * phiFluidOwn` is the fluid's phase flux, and
  `F_theta = (phi_s)_f * phiSkelOwn` the network's, with the face value of
  `phi_s` interpolated with the face weights the content transport used. Both
  convection terms must use a `bounded` scheme (the solver checks the
  `div(phiFluidFlux,U)` and `div(phiSkelFlux,Vs)` entries), so with the time
  term they form `phi (dV/dt + v.grad V)`: the phase-continuity
  (non-conservative) form.
- `D_nu(U)` is the laminar viscous term of OpenFOAM's `incompressibleFluid`
  with the viscosity `nu` of `constant/physicalProperties`, multiplied by
  `phi_f`. The model is Newtonian.
- `K` is the interphase drag and `K_res` a regularisation of the network row
  where the network vanishes (section 4).
- `f_el` is the elastic force on the network: the deviatoric stress
  (section 6), the network pressure (section 7) and the torn-face rule
  (section 9), applied explicitly at time level n (section 11).
- `nu_3` is the Kelvin-Voigt network viscosity (section 10).
- The last term is the implicit elastic tangent: `Gamma_t` is the network's
  tangent stiffness times the time step (section 11), applied to the velocity
  change over the step. It vanishes when `Vs` does not change.

**Lumen cells.** A cell carries a network row only if it holds network:
`ind >= residualChi/2` when `residualChi > 0`, otherwise
`phi_s >= residualPhiS/2` (the `isSkel` predicate). In every other cell `Vs`
is not an unknown: `Vs = U` there, and the block system eliminates it.

**Fluxes.** After the solve, `phi` holds the mixture flux and `phiFluidOwn`
and `phiSkelOwn` the phases' own fluxes, with
`phi_f,f phiFluidOwn + phi_s,f phiSkelOwn = phi` on every internal face. The
network's flux through wall faces is zero.

**Bond hold.** If `bondHoldPenalty > 0` and `bondHoldDilation >= 0`, a
penalty `bondHoldPenalty * bondHold * ind` is added to the diagonal of both
rows in cells anchored to an intact wall bond. The block-coupled step refuses
to run while any wall face is bonded (section 14), so in this release the
field `bondHold` is zero and the term has no effect.

## 4. Interphase drag and permeability

The network's intrinsic solid fraction is measured relative to its
deposited state (`networkPressureArgument()`):

```math
a=\varphi_0+\theta-\theta_{\mathrm{ref}} .
```

The intrinsic permeability is a Kozeny-Carman law anchored at `k0p` when
`a = phi0` (`intrinsicPermeability()`, field `poroPerm`):

```math
k(a)=k_{0p}\,\frac{(1-a)^3/a^2}{(1-\varphi_0)^3/\varphi_0^2},
```

and the kinematic drag coefficient, in 1/s, is the network's own drag weighted
by its occupancy (`intrinsicDragRate()`, field `clotDrag`):

```math
K=\mathrm{ind}\,\frac{(1-a)^2\,\nu}{k(a)},
```

with `nu` the viscosity in `phaseClotProperties`. The solver refuses any cell
with `a` outside `(0, a_pole)` (`checkNetworkArgument()`; `a_pole` is defined
in section 7). The network row also carries

```math
K_{\mathrm{res}}=\frac{\texttt{residualPhiS}}{\texttt{residualChi}}\,
\frac{\max(\texttt{residualChi}-\mathrm{ind},\,0)}{\Delta t}
\quad(\texttt{residualChi}>0),
```

or `max(residualPhiS - phi_s, 0)/dt` when `residualChi = 0`
(`skeletonResidualDrag()`). It acts only in the vanishing-network fringe and
drives `Vs` towards `U` there.

## 5. Network strain: the elastic left Cauchy-Green tensor

The network's elastic strain is carried on the fixed mesh as the elastic left
Cauchy-Green tensor `be` (field `be`; the identity where unstrained). The
transport is in `user-applications/beTransport/beTransport.H` and is called
from `solveElasticStrain()`:

```math
\partial_t\mathbf b_e+\nabla\cdot(F_s\,\mathbf b_e)-\mathbf b_e\,\nabla\cdot F_s
=\mathbf L\,\mathbf b_e+\mathbf b_e\,\mathbf L^{T}-r_\tau\,(\mathbf b_e-\mathbf I),
```

- `F_s` is the network flux `phiSkelOwn`.
- `L` is the velocity gradient of the network, built by the Gauss theorem from
  a face velocity whose normal component is exactly `F_s/|S_f|`
  (`skeletonStretchGradient()`). The stretch term is explicit and is iterated
  `beCorrectors` times per step.
- `r_tau` relaxes `be` to the identity only where there is no intact network:

```math
r_\tau=r_{\mathrm{be}}\,m^2,\qquad
m=\max\!\left(1-\frac{\min(\theta_I,\;\theta_{\mathrm{ref}}\,s_I)}{\texttt{residualChi}\;\varphi_0},\;0\right),
```

  with `r_be = beRelaxRate`, `theta_I` the intact content and `s_I` the intact
  share (section 8).
- After each solve, `be` is rescaled to unit determinant,
  `be <- be det(be)^(-1/3)`, and the solver stops if `be` is not symmetric
  positive definite.
- Where a cell holds network content but none of it is intact after the
  damage update (section 8), `be` is reset to the identity.
- **Stress-free deposit.** New content `dtheta` deposited in a cell is mixed
  into `be` without stress (`solvePlateletContent()`):
  `be <- (r_I be + dtheta I)/(r_I + dtheta)`, with `r_I = thetaNetRef * s_I`,
  followed by the unit-determinant rescaling.

## 6. Deviatoric network stress

The deviatoric stress per unit mixture area is

```math
\boldsymbol\sigma_d=w\,g_D\,G\,\mathbf M,\qquad
w=\max(\mathrm{ind},\,w_{\mathrm{floor}})\,(1-d),\qquad
g_D=(1-D_g)^2+\eta_{\mathrm{res}},
```

where `w_floor = skeletonSolidFloor`, `d` is the released damage
(section 8), `D_g` the phase-field fracture damage (section 12) and
`eta_res = etaRes`. The stress shape `M` mixes the intact network and the
broken-but-not-released network, which carries tension along one axis
(`splitDeviatoricStress()`; `fibreReleaseKernel::splitDev`):

```math
\mathbf M=\frac{s_I\,\operatorname{dev}(\mathbf b_e)+s_T\,T(\lambda_f)\,\operatorname{dev}(\mathbf n_f\otimes\mathbf n_f)}{1-d},
\qquad T(\lambda)=\lambda^2-\frac1\lambda,
```

with `s_I = thetaIntact/S` and `s_T = thetaTaut/S` the intact and taut-pending
shares of the cell's network content `S`, and `n_f`, `lambda_f` the pending
fibre's axis and stretch (section 8). `M = 0` where `d = 1`.

**Constitutive law.** Under `skeletonLaw shipped` (the default), the intact
part is `G dev(be)`, the deviatoric stress of an incompressible neo-Hookean
network. Under `skeletonLaw valanisLandelTrilinear`, `dev(be)` is replaced by
the deviator of a Valanis-Landel law in the principal isochoric stretches
(`skeletonLawKernel.H`), with `G = E1/2`:

- the principal Kirchhoff stress `tau(lambda)` of each isochoric principal
  stretch is linear with slope `E1` for `|lambda - 1| < D1` and with slope
  `E2` for `|lambda - 1| > D2`, joined by a C1 quadratic blend; the
  compressive branch is the odd extension;
- the coefficients are given in the subdictionary
  `skeletonLawCoeffs { E1; E2; D1; D2; kappa; }`; the solver requires
  `G = E1/2` and `networkPressureCoeff = kappa` exactly, refuses
  `coreShell yes`, and moves the network-pressure pole to `a = 1`
  (section 7);
- the stress is evaluated from invariants only, without eigenvectors.

**Tangent stiffness.** The implicit tangent of section 11 uses the stiffness
per unit weight (`mixedTangentStiffness()`):

```math
k_{\mathrm{eff}}=\frac{s_I\,k_I+s_T\,T(\lambda_f)}{1-d},\qquad
k_I=\tfrac{8}{9}b_1+\tfrac{2}{9}(b_2+b_3)
```

for the shipped law, with `b1 >= b2, b3` the eigenvalues of `be`; under the
Valanis-Landel law `k_I` is that law's tangent (`skeletonLawKernel.H`).

## 7. Network pressure

The deviatoric stress has no volumetric part, so the network's resistance to
compaction and dilation is an isotropic network (osmotic) pressure in the form
of Cogan and Guy (2010), evaluated at the intrinsic fraction `a` of section 4
(`networkPressure()`):

```math
p_n(a)=K_n\,g_D\,G\;\frac{(a_{\mathrm{pole}}-\varphi_0)(a-\varphi_0)}{a\,(a_{\mathrm{pole}}-a)} .
```

- `K_n = networkPressureCoeff`.
- `a_pole = phiSMax` under the shipped law and `a_pole = 1` under the
  Valanis-Landel law (`networkPole()`).
- `p_n = 0` at the deposited density `a = phi0`, it is positive (packing) for
  `a > phi0` and negative (tension) for `a < phi0`, and it diverges at both
  ends of `(0, a_pole)`. A state outside that interval is refused, not
  clipped.
- Under the shipped law the solver refuses `phiSMax <= skeletonVolumeFraction`.

The pressure enters the force as a partial pressure,
`Pi_u = w_Pi p_n(a)`, with the weight chosen by `networkPressureWeight`
(`networkPartialPressureUndamaged()`):

| `networkPressureWeight` | `w_Pi` |
| --- | --- |
| `depositedOccupancy` (default) | `thetaNetRef/phi0` |
| `networkPresence` | `min(1, thetaNetRef/(residualChi phi0))` |
| `contentRatio` | `networkPresence * theta/thetaNetRef` (0 where `thetaNetRef = 0`) |

`networkPresence` and `contentRatio` require `residualChi > 0`.
`contentRatio` is refused together with `momentumPressureCoupling
blockCoupled`, which this release requires, so it cannot be used. The
generated cases use `networkPresence`. A broken
network resists no dilation but its debris still resists packing, so damage
acts on the tension branch only (`networkPressureDamaged()`):

```math
\Pi=\max(\Pi_u,0)+s_I\,\min(\Pi_u,0).
```

The force on the network is the compact face gradient `-snGrad(Pi)|S_f|/rho`
(section 11).

## 8. Network damage, rupture and release

Rupture is driven by the largest principal stretch of the intact network,
`lambda_1 = sqrt(max eig be)`, in cells where network is present
(`thetaNetRef > residualChi phi0`). The implementation is in
`ruptureOverstretchedNetwork()`, called after every `be` update.

**The damage partition.** A cell's network content `S = theta` is split into
three non-negative parts carried with the content: intact `thetaIntact`,
pending `thetaPending` (broken but not yet released) and broken
`thetaBroken`. The damage fractions are

```math
d^{*}=\frac{\theta_P+\theta_B}{S},\qquad d=\frac{\theta_B}{S}\;(\text{field }\texttt{ruptured}),\qquad
s_I=\frac{\theta_I}{S}=1-d^{*},
```

with `d = d* = 0` and `s_I = 1` where `S = 0`.

**The target law.** With `lambda_f = networkDamageOnsetStretch`,
`Delta lambda_f = networkDamageStretchScale` and
`lambda_c = networkCriticalStretch`:

```math
d^{*}_{\mathrm{law}}(\lambda_1)=
\begin{cases}
0, & \lambda_1\le\lambda_f,\\[2pt]
1-\exp\!\left(-\dfrac{\lambda_1-\lambda_f}{2\,\Delta\lambda_f}\right), & \lambda_f<\lambda_1<\lambda_c,\\[6pt]
1, & \lambda_1\ge\lambda_c,
\end{cases}
```

the progressive damage law of Kliuchnikov et al. (2025, Eq. 6) below the
critical stretch and terminal rupture at it (Tutwiler et al. 2020). The
solver requires `lambda_f > 1`, `Delta lambda_f > 0` and `lambda_c > lambda_f`.

**Volumetric tear.** A cell that carries a network row and whose deposited
reference has been drained to `thetaNetRef >= R_c theta`, with
`R_c = volumetricTearRatio`, tears terminally: `d*_law = 1`. If its intact
content is then zero, `thetaNetRef` is reset to `theta`.

**Irreversibility and timed release.** The target only rises,
`d* <- max(d*, d*_law)`. The released damage relaxes to it over the release
time `tau_rel = networkReleaseTime`, by backward Euler of
`dd/dt = (d* - d)/tau_rel`:

```math
(d^{*}-d)^{\,n+1}=\frac{(d^{*}-d)^{\,n}}{1+r},\qquad r=\frac{\Delta t}{\tau_{\mathrm{rel}}},
```

and the partition is rewritten as `thetaIntact = S(1 - d*)`,
`thetaPending = S(d* - d)`, `thetaBroken = S d`.

**The pending share is a fibre.** Network that breaks keeps its tension
along one axis until it is released (`fibreReleaseKernel.H`). Its state is a
unimodular uniaxial tensor

```math
\mathbf B_P=\frac{1}{\lambda_f}\,\mathbf I+\Big(\lambda_f^2-\frac{1}{\lambda_f}\Big)\,\mathbf n_f\otimes\mathbf n_f ,
```

carried as the contents `thetaPendingB = theta_T B_P` and `thetaPendingP`,
with the fields `pendingAxis` (`n_f`) and `pendingStretch` (`lambda_f`).

- *At a break*, the newly pending content takes the axis of the largest
  eigenvalue of `be` and the stretch `min(lambda_1, lambda_c)`.
- *Mixing* with fibre content already in the cell is projected back to one
  fibre: `n_f` is the major eigenvector of `dev(B_mix)` and
  `T(lambda_f) = (3/2) lambda_max(dev B_mix)`.
- *Each step*, the axis rotates with the material line, `F = exp(L dt)`, and
  the stretch never increases:
  `lambda_f <- lambda_f min(1, |F n_f| det(F)^(-1/3))`.
- *Slack.* A fibre carried back to its rest length (`lambda_f <= 1`) goes
  slack: its taut content `thetaTaut` and its tension go to zero, and it stays
  pending until released.
- The pending network's frozen pressure share is stored but applies no force.

Content released to `thetaBroken` keeps its drag and its packing resistance
(section 7) but carries no deviatoric stress.

## 9. The torn network

Torn material is debris: it resists packing but transmits no tension and no
shear (`tornNetworkCells()`, `applyTornStressWeight()`,
`correctTornFaces()`).

- **The torn set.** A cell is torn if it carries a network row and its damage
  target is past the midpoint between the progressive ceiling and 1:

```math
T=\Big\{\,\mathrm{isSkel}\;\wedge\;d^{*}\ge\tfrac12(1+d_p)\Big\},\qquad
d_p=1-\exp\!\left(-\frac{\lambda_c-\lambda_f}{2\,\Delta\lambda_f}\right).
```

- **Stress weight.** In a torn cell the deviatoric weight uses the target:
  `w = max(ind, w_floor)(1 - d*)`.
- **Torn faces.** On every face with a torn side, the elastic force flux is
  replaced by a scaled packing push with the tension removed:

```math
f_f=-\,s_f\Big[\,\mathrm{snGrad}(\Pi)_f-\Delta c_f\,\big(P_{t,N}-P_{t,P}\big)\Big]\frac{|\mathbf S_f|}{\rho},
\qquad P_t=s_I\min(\Pi_u,0),
```

  with `Delta c_f` the face's non-orthogonal delta coefficient,
  `s_f = min(s_P, s_N)` and the packing scale `s_X = (1 - d*_X) + d*_X ind_X`.
  No deviatoric traction crosses a torn face. A torn cell's own boundary
  faces are treated the same way, with the patch value as the neighbour and
  `s_f = s_P`.

## 10. Kelvin-Voigt network viscosity

With `networkViscosity kelvinVoigt`, the network rows carry a viscous stress
in parallel with the elastic one, solved implicitly inside the block
(`blockCoupledKernel.H`):

```math
-\nabla\cdot\big[\nu_3(\nabla\mathbf V_s+\nabla\mathbf V_s^{T})\big],\qquad
\nu_{3,f}=\frac{\tau_v\;\mathrm{series}(w)_f\;\big[g_D G\big]_f}{\rho},
```

where `tau_v = networkViscosityTau`, `series(w)_f` is the series face weight of
section 11 and `[g_D G]_f` the linear face interpolation. Per unit content
this is a network viscosity `eta_n = G tau_v/phi0`. No viscous traction acts
on boundary faces. The transpose term is assembled from least-squares cell
gradients, so the operator is fully implicit.

The network viscosity is required in this release. `networkViscosity none`
(the default when the key is absent) is refused unless the run is labelled
`sensitivityLimit tanDelta0`, the limit of a purely elastic network, and
`kelvinVoigt` needs an explicit `networkViscosityTau >= timeScale * 5e-4` s
(section 15).

## 11. The elastic force on the network and the block coupling

**Face transmission.** The deviatoric stress crosses a face only through
network present on both sides (`seriesFaceWeights()`,
`skeletonFaceStress()`):

```math
\boldsymbol\sigma_f=\mathrm{series}(w)_f\,\big[g_D\,G\,\mathbf M\big]_f,\qquad
\mathrm{series}(w)_f=\frac{w_P\,w_N}{\lambda_f\,w_N+(1-\lambda_f)\,w_P},
```

with `lambda_f` the mesh interpolation weight; the weight is zero on a face
with an empty side.

**Force.** The elastic force flux on a face is (`skeletonElasticForceFlux()`)

```math
f_{\mathrm{el},f}=\Big[\frac{1}{\rho}\,\frac{1}{V}\sum_{\mathrm{faces}}\mathbf S\cdot\boldsymbol\sigma_f\Big]_f\cdot\mathbf S_f
-\mathrm{snGrad}(\Pi)_f\,\frac{|\mathbf S_f|}{\rho},
```

corrected on torn faces (section 9). Its cell form `F_el` is the
reconstruction of this flux. The written field `sigmaElastic`
(`elasticStress()`) is the cell stress `w g_D G M - Pi I`.

**Implicit tangent.** The network row carries
`-div(Gamma_t grad(Vs - Vs^n))` with

```math
\Gamma_{t,f}=\mathrm{series}(w)_f\,\big[g_D\,G\,k_{\mathrm{eff}}\big]_f\,\frac{\Delta t}{\rho},
```

so that the stress increment of one step acts implicitly while the stress at
time level n stays explicit in `f_el`.

**The block.** Per time step, one linear system is solved for
`(Ux, Uy, Vsx, Vsy, p)` (`momentumPressureCoupling blockCoupled`, required in
this release):

- the fluid row: the assembled fluid matrix plus `K (U - Vs) + phi_f grad p`;
- the network row (cells with `isSkel`): the assembled network matrix plus
  `(K + K_res)(Vs - U) + phi_s grad p`, the Kelvin-Voigt term and the force
  `F_el`;
- the pressure row: the sum over the cell's faces of the mixture flux
  `F_f = phi_f,f S_f . U_f + phi_s,f S_f . Vs_f`, completed by an implicit
  Rhie-Chow pressure term built from the face-assembled 2x2 inverse of the
  momentum block, and by the face correction
  `cE_f (f_el,f - S_f . [F_el]_f)` on faces where both cells carry a network
  row.

The discretisation, the linear solvers and the time-step control are in
[NUMERICS.md](NUMERICS.md).

## 12. Phase-field fracture and cohesive release

A second, independent damage `D_g` (field `Dg`) follows an AT2 phase-field
fracture model with an irreversible history field `H` (field `H`), in the
operator-split form of Miehe et al. (2010) (`solveDamage()`):

```math
\Big(\frac{G_c}{\ell}+2H\Big)D_g-\nabla\cdot(G_c\,\ell\,\nabla D_g)=2H,
\qquad H\leftarrow\max(H,\;\mathrm{ind}\;\psi^{+}),
```

```math
\psi^{+}=\tfrac12\,K_b\,\big(\max(\ln J,0)\big)^2+\tfrac12\,G\,\big(\bar I_1-3\big),\qquad
J=\max\big(\sqrt{\det\mathbf b_e},10^{-3}\big),\;\;\bar I_1=J^{-2/3}\operatorname{tr}\mathbf b_e,
```

with `G_c = Gc` (blended for a core and shell), `ell = ell` and the bulk
modulus `K_b = lambda + 2G/3`. Under the Valanis-Landel law the deviatoric
energy is that law's. `D_g` is clipped to [0, 1] and degrades the stress and
the network pressure through `g_D`. Cells with `D_g > DgDetach` and
`ind > 0.5` lose their content: it is removed from the domain and reported as
`PHASE_CLOT_DETACHMENT` (`releaseDetachedMaterial()`).

## 13. Platelets and growth

Two platelet fields are transported.

**Free platelets that deposit (`nP`).** The pore concentration of free
platelets, with porosity `epsilon = 1 - theta`, is transported by the fluid
(`plateletContent.H`, `solvePlateletContent()`):

```math
\partial_t(\epsilon\,n_P)+\nabla\cdot(F_\epsilon\,n_P)-\nabla\cdot(\epsilon\,D_{\mathrm{eff}}\nabla n_P)=0,
\qquad F_{\epsilon,f}=\epsilon_f\,(\texttt{phiFluidOwn})_f ,
```

with `D_eff = plateletDiffusivity`. The solver refuses `epsilon <= 0`.
Deposition is applied after transport as one accepted increment per cell
(`plateletTransferKernel.H`). With `N = epsilon n_P` (field `NP`), the binding
rate `lambda_b = delta_Gamma k` and `Y = plateletYield`:

```math
\Delta B=\min\!\Big(\frac{\Delta t\,\lambda_b\,N}{1+\Delta t\,\lambda_b},\;N,\;\frac{(\theta_{\mathrm{cap}}-\theta)_+}{Y}\Big),
\qquad N\leftarrow N-\Delta B,\qquad \theta_H\leftarrow\theta_H+Y\,\Delta B,
```

where `theta_cap = depositionContentCap`. A cell compacted beyond the cap
accepts no new deposit. `k` is `plateletAdhesionSpeed` if that key is
positive (0 is refused), otherwise the shear-dependent adhesion speed below.
Deposit adds
to the shell content, to `thetaNetRef` and to the intact share, and enters
`be` stress-free (section 5). `plateletTransportOnly yes` switches the
deposition off. `plateletBindRate` is checked and logged but does not enter
the rate.

**Shear-dependent adhesion speed.** From the tangential viscous traction on
the interface, `tau_t = |t - n(n.t)|` with `t = 2 rho nu sym(grad U) . n`
(field `shearPa`), the shear rate `gamma = tau_t/(rho nu)` (field
`shearRate`), and the threshold-and-saturating enhancement of Shankar et al.
(2022):

```math
E=1+(E_{\max}-1)\,\min\!\Big(\max\Big(\frac{\dot\gamma-\dot\gamma_{\mathrm{low}}}{\dot\gamma_{\mathrm{high}}-\dot\gamma_{\mathrm{low}}},0\Big),1\Big),\qquad
k=\max(k_0\,E,\,0),
```

with `E_max = enhancementMax`, `gamma_low = gammaLow`, `gamma_high = gammaHigh`
and `k0 = k0` (fields `adhesionEnhancement`, `adhesionSpeed`,
`adhesionSpeedEff`).

**Free platelets in blood (`w`).** The platelet concentration per unit blood
`w` of Čapek (2020), with content `W = q w`, is transported as the deviation
`e = W - q` (fields `e`, `Wp = q + e`, `w`) by the network's flux with the
content's face weights and limiter (`solvePlatelets()`):

```math
\partial_t e+\nabla\cdot(F_s\,e)+\frac{\delta_\Gamma k}{q_{\mathrm{eff}}}\,(e+q)-\dot e_{\mathrm{dep}}
=\nabla\cdot\big(\gamma_f\,\nabla(w-1)\big),
\qquad q_{\mathrm{eff}}=\max(|q|,\,q_{\mathrm{floor}}).
```

The sink is the interface condition `D dw/dn = k w` written as a volume term
and treated implicitly. The diffusion is explicit, evaluated at the old time
level: `gamma_f` is the harmonic face interpolation of `q_eff D` (with
`D = D`), set to zero on faces with a side where `q <= 0`. `e_dep = Y dB/(phi0 dt)`
books each deposit into `e` so that deposition alone does not change `W`.
`w` is recovered as `W/q` where `|q| >= qFloor` and as
`1 + e/(sign(q) max(|q|, qFloor))` otherwise. `Wp = q` (`e = 0`) is an exact
fixed point. In this release `w` drives only the diagnostic interface speed
`Vn = (alpha/D) k W/q_eff` (field `Vn`), which is written and logged but does
not move the clot: growth is the deposition above. The diagnostic fields
`clotPenalty` and `plateletLossCoeff` are likewise written and not consumed.

**Erosion.** With `clotErosionRate > 0`, a shear-driven erosion speed
`clotErosionRate * max(tau_t - clotErosionTauPa, 0)` is subtracted from the
diagnostic `Vn` and logged as `PHASE_CLOT_EROSION`.

## 14. Walls

- **Fluid.** The wall condition of `U` is set in `0/U` (the generated cases use
  `noSlip`).
- **Network.** On every patch of type `wall`, `Vs` has a `slip` condition
  (no normal component, zero tangential gradient), and the network flux
  through the wall is zero. The network therefore slides along walls without
  friction. The solver refuses a mesh without a wall patch.
- **Adhesion.** The condition `clotWallAdhesion` on `Us` models a rigid-brittle
  bond (`clotWallAdhesionFvPatchVectorField.H`): a bonded face fails
  irreversibly when the traction of the `sigmaElastic` stress reaches
  `adhesiveStrength`. The block-coupled step refuses to run while any face
  under clot material is bonded, so in this release clots are free: the
  generated cases set `bonded uniform 0` and `injury uniform 0`.

## 15. Load ratio and time scale

**Load ratio.** Every step the solver logs `PHASE_CLOT_LAMBDA` with

```math
\Lambda_{\mathrm{clot}}=\frac{\rho\,(\max_K p-\min_K p)}{G_{\max}},\qquad
\Lambda_{\mathrm{dom}}=\frac{\rho\,(\bar p_{\mathrm{inlet}}-\bar p_{\mathrm{outlet}})}{G_{\max}},
```

where `K` is the set of cells with `ind > 0.5`, the patch means are
area-weighted over the patches named `inlet` and `outlet`, and `G_max` is the
largest shear modulus in the domain. It compares the pressure drop across the
clot with the clot's stiffness.

**Time scale.** `timeScale = t_sim/t_phys` has no default and is required in
every dictionary. It scales the physical times written in seconds: the
default release time `networkReleaseTime = timeScale * 3.3e-4`, the default
`networkViscosityTau = timeScale * 2.5e-4`, and the floor
`timeScale * 5e-4` on `networkViscosityTau`. A case that is not rescaled
states `timeScale 1.0`.

## 16. Sources

The model draws on the following published work. None of it is reproduced
verbatim; each is cited for the element named.

- M. Čapek (2020). A phase-field method applied to interface tracking for
  blood clot formation. *Applications of Mathematics* 65(4), 447-481.
  doi:10.21136/AM.2020.0056-19. The free-platelet transport, the interface
  uptake condition and the reaction form of the diagnostic interface speed
  (section 13). The paper's Cahn-Hilliard phase field is not used.
- N. G. Cogan and R. D. Guy (2010). Multiphase flow models of biogels from
  crawling cells to bacterial biofilms. *HFSP Journal* 4(1), 11-25.
  doi:10.2976/1.3291142. The network pressure and the two-phase momentum
  balance.
- J. Du and A. L. Fogelson (2018). A two-phase mixture model of platelet
  aggregation. *Mathematical Medicine and Biology* 35, 225-256.
  doi:10.1093/imammb/dqx001. Two-phase mixture model; close-packing fraction.
- X. Li, J. Lowengrub, A. Rätz and A. Voigt (2009). Solving PDEs in complex
  geometries: a diffuse domain approach. *Communications in Mathematical
  Sciences* 7(1), 81-107. Weighting of bulk terms by the diffuse indicator.
- A. R. Wufsus, N. E. Macera and K. B. Neeves (2013). The hydraulic
  permeability of blood clots as a function of fibrin and platelet density.
  *Biophysical Journal* 104, 1812-1823. doi:10.1016/j.bpj.2013.02.055.
  Permeability scale.
- K. N. Shankar, Y. Zhang, T. Sinno and S. L. Diamond (2022). A
  three-dimensional multiscale model for the prediction of thrombus growth
  under flow with single-platelet resolution. *PLOS Computational Biology*
  18(1), e1009850. doi:10.1371/journal.pcbi.1009850. Threshold-and-saturating
  shear enhancement.
- V. Tutwiler et al. (2020). Rupture of blood clots: mechanics and
  pathophysiology. *Science Advances* 6, eabc0496.
  doi:10.1126/sciadv.abc0496. Critical stretch for network rupture.
- E. Kliuchnikov et al. (2025). Strength, deformability, damage and fracture
  toughness of fibrous material networks: application to fibrin clots.
  *Acta Biomaterialia* 201, 347-359. doi:10.1016/j.actbio.2025.05.057.
  Progressive damage law (Eq. 6).
- N. E. Hudson et al. (2013). Submillisecond elastic recoil reveals molecular
  origins of fibrin fiber mechanics. *Biophysical Journal* 104, 2671-2680.
  doi:10.1016/j.bpj.2013.04.052. Fibre recoil time behind the default release
  time.
- C. Schmitt, A. Hadj Henni and G. Cloutier (2011). Characterization of blood
  clot viscoelasticity by dynamic ultrasound elastography and modeling of the
  rheological behavior. *Journal of Biomechanics* 44, 622-629.
  doi:10.1016/j.jbiomech.2010.11.015. Time scale behind the default network
  viscosity.
- C. Miehe, M. Hofacker and F. Welschinger (2010). A phase field model for
  rate-independent crack propagation: robust algorithmic implementation based
  on operator splits. *Computer Methods in Applied Mechanics and Engineering*
  199, 2765-2778. doi:10.1016/j.cma.2010.04.011. The history-field form of
  section 12.
- S. T. Zalesak (1979). Fully multidimensional flux-corrected transport
  algorithms for fluids. *Journal of Computational Physics* 31, 335-362.
  The content limiter.
- K. C. Valanis and R. F. Landel (1967). The strain-energy function of a
  hyperelastic material in terms of the extension ratios. *Journal of
  Applied Physics* 38, 2997. The form of the optional skeleton law.
