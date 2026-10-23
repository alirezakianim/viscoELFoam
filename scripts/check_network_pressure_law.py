#!/usr/bin/env python3
"""Guard for `networkPressureModel convexExcess` -- the compaction law.

The network's volumetric Cauchy stress comes from a CONVEX energy,
s(J) = K(1-J_c) J (J-1)/(J-J_c) with J = phi0/a and J_c = phi0/phimax; in the
excess argument a = phi_s0 + (theta - thetaNetRef) it is

    p(a)/K = (phimax - phi0)(a - phi0) / (a (phimax - a)),

weighted by the DEPOSITED occupancy thetaNetRef/phi0. It is the only law the
solver has (S21): the earlier laws (`cubic`, `poleAtMax`, `poleCubic`) and
their switches are deleted, so this file tests only the current one.

WHAT IS ASSERTED, as a property function applied to the law and to each
plausible wrong law (a guard that cannot fail is worthless):

  stress_free   p(phi0) = 0 and the sign is right below and above it
  bulk_K        dp/dJ = -K at the reference, i.e. phi0 * dp/da = 1
  monotone      p strictly increasing on the whole domain (0, phimax)
  barriers      p -> -infinity at a -> 0 and +infinity at a -> phimax
  no_spinodal   the deposited-weighted partial pressure never softens, for any
                deposited occupancy

plus the pricing against the measured Darcy load, the deposited reference, and
pins on the C++ that implements it.
"""

import math
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOLVER = ROOT / "user-applications" / "phaseClotAxisymmetricFluid" \
              / "phaseClotAxisymmetricFluid.C"

# The main case's anchors (PHASE_CLOT_CONFIG of the runs on record).
PHI0 = 0.45
PHIMAX = 0.6

# The measured Darcy load across a mural clot: dp = 0.01151 m2/s2 * rho 1050.
LOAD_PA = 12.1
G_SHELL = 4.0
G_CORE = 40.0


def slope(f, x, h=1e-7):
    return (f(x + h) - f(x - h)) / (2.0 * h)


def convex_excess(a, phi0=PHI0, phimax=PHIMAX):
    """p/K for networkPressureModel convexExcess, argument a (the excess)."""
    return (phimax - phi0)*(a - phi0)/(a*(phimax - a))


def partial(law, theta, theta_ref, phi0=PHI0, weight="deposited"):
    """Partial (per mixture area) pressure Pi at content theta.

    convexExcess weights by the deposited occupancy theta_ref/phi0; a
    content weight (theta) is the contrast used for the wrong laws.
    """
    a = phi0 + theta - theta_ref
    w = theta_ref/phi0 if weight == "deposited" else theta
    return w*law(a)


def softens_somewhere(law, theta_ref, weight):
    """True if Pi DEcreases with theta anywhere a is in (0, phimax): a
    spinodal, where a dilated cell pulls back less the more it dilates."""
    lo = max(theta_ref - PHI0, 0.0) + 1e-4
    hi = PHIMAX - PHI0 + theta_ref - 1e-4
    n = 20000
    prev = None
    for i in range(n + 1):
        th = lo + (hi - lo)*i/n
        if th <= 0:
            continue
        v = partial(law, th, theta_ref, weight=weight)
        if prev is not None and v < prev - 1e-12:
            return True
        prev = v
    return False


def properties(law):
    """The five properties of a candidate law, each True or False."""
    out = {}
    out["stress_free"] = (
        law(PHI0) == 0.0 and law(0.3) < 0.0 and law(0.55) > 0.0)
    out["bulk_K"] = abs(slope(law, PHI0)*PHI0 - 1.0) < 1e-5
    prev, mono = law(1e-5), True
    for i in range(1, 6000):
        a = 1e-5 + (PHIMAX - 2e-5)*i/6000
        v = law(a)
        if not v > prev:
            mono = False
            break
        prev = v
    out["monotone"] = mono
    out["barriers"] = law(1e-9) < -1e6 and law(PHIMAX - 1e-9) > 1e6
    out["no_spinodal"] = not any(
        softens_somewhere(law, ref, "deposited") for ref in (0.01, 0.05, 0.2, 0.45))
    return out


class SourceMatchesTheLaw(unittest.TestCase):
    """The C++ actually implements the form tested above."""

    # S21: poleAtMax, cubic and poleCubic are deleted from the solver
    # (S21B hunks a19, a20, a22, d02), so the branch, its shape and the
    # unknown-model refusal have no source left to pin. The law's properties
    # above stay: they are the record of why convexExcess replaced them.

    def setUp(self):
        self.src = SOLVER.read_text(encoding="utf-8")

    def test_construction_refuses_a_pole_with_no_room(self):
        """phiSMax <= phi_s0 inverts the law's sign; it must be fatal.
        S21 (S21B hunk d03): the cubic exemption went with the cubic, so the
        refusal is unconditional."""
        self.assertIn("needs phiSMax > skeletonVolumeFraction", self.src)
        flat = "".join(self.src.split())
        self.assertIn(
            'if(phiSMax_<=skeletonVolumeFraction_){FatalErrorInFunction'
            '<<"networkPressureModel="<<"convexExcess"'
            '<<"needsphiSMax>skeletonVolumeFraction,butphiSMax="', flat,
            "phiSMax <= phi_s0 must be refused, with no exemption")

    def test_the_cap_is_instrumented(self):
        """A bound no law can report is unfailable (this project's retired
        G3). What CAN fail is the clamp engaging, so it must be counted."""
        self.assertIn("pnCapCells", self.src)
        self.assertIn('" pnCapCells="', self.src)
        self.assertIn('" pnCapFrac="', self.src)


# S21: GeneratorAndSolverAgree is retired. networkPressureModel is built in
# (convexExcess): the solver has no value test left to derive a set from, and
# the generator writes none of the built-in keys (case-engineer report 07,
# item 3), so neither side of the comparison exists.


class DepositedReference(unittest.TestCase):
    """S10 fix 1: networkPressureReference `deposited` (built in since S21).

    Run 20260922-104613 (em49, G = 400) broke 24 of 56 wall bonds ON STEP 1.
    The earlier law read theta < phi_s0 on the seeded diffuse interface as
    DILATED network, so the interface was in tension at t = 0 and its wall
    faces carried theta*|p_n| of normal traction before anything had moved.
    `deposited` evaluates the law at phi_s0 + (theta - thetaNetRef), with
    thetaNetRef = theta at the start of the run.
    """

    COEFF = 1.0

    def traction(self, chi, arg, G):
        """|t| on a wall face = theta * |p_n(arg)| with K_n = coeff*G."""
        theta = chi * PHI0
        return theta * abs(self.COEFF * G * convex_excess(arg))

    def test_deposited_is_stress_free_at_the_start_for_every_chi(self):
        for c in (1e-9, 1e-4, 0.01, 0.3, 0.5, 0.818, 0.95, 1.0):
            theta = c * PHI0
            arg = PHI0 + (theta - theta)          # thetaNetRef = theta
            self.assertEqual(self.traction(c, arg, 4000.0), 0.0)

    def test_deposited_bulk_is_the_shipped_law(self):
        """thetaNetRef = phi_s0 in the undeformed bulk: argument = theta."""
        for theta in (0.40, 0.45, 0.50, 0.57):
            self.assertEqual(convex_excess(PHI0 + (theta - PHI0)),
                             convex_excess(theta))

    def test_compaction_and_dilation_are_both_resisted(self):
        ref = 0.2                                  # a part-filled edge cell
        self.assertGreater(convex_excess(PHI0 + (ref * 1.1 - ref)), 0.0)
        self.assertLess(convex_excess(PHI0 + (ref * 0.9 - ref)), 0.0)

    def test_growth_is_not_compaction(self):
        theta, ref, d = 0.23, 0.21, 0.017
        self.assertEqual(PHI0 + ((theta + d) - (ref + d)),
                         PHI0 + (theta - ref))

    def test_why_an_excess_and_not_a_ratio(self):
        """The lumen: content is a numerical tail and the skeleton flux is not
        solenoidal, so theta/thetaNetRef can drift by orders of magnitude.
        The ratio form then leaves the law's domain (a < phimax); the excess
        form stays inside it and its term is negligible."""
        theta, ref = 1e-4, 1e-6                   # ratio 100
        ratio_arg = PHI0 * theta / ref
        excess_arg = PHI0 + (theta - ref)
        self.assertGreaterEqual(ratio_arg, PHIMAX,
                                "the ratio form must leave the law's domain")
        self.assertTrue(PHI0 < excess_arg < PHIMAX)
        self.assertLess(theta * abs(convex_excess(excess_arg)), 1e-7)

    def test_the_source_implements_the_excess(self):
        src = SOLVER.read_text()
        i = src.find("phaseClotAxisymmetricFluid::networkPressureArgument()")
        self.assertGreater(i, 0, "networkPressureArgument() is gone")
        body = "".join(src[i:src.find("\n}\n", i)].split())
        # S21: deposited is built in -- the guard (S21B hunk d34) and the
        # nominal forceFraction() fall-back (a18) are deleted, so the excess
        # is the function's last and only return.
        self.assertIn("skeletonVolumeFraction_)+(thetaC_+thetaH_)-thetaNetRef_",
                      body)
        self.assertTrue(body.endswith("+(thetaC_+thetaH_)-thetaNetRef_);}"),
                        "the excess must be the argument the function returns")

    def test_a_ratio_form_in_the_source_would_fail(self):
        src = SOLVER.read_text()
        good = "          + (thetaC_ + thetaH_)\n          - thetaNetRef_"
        self.assertEqual(src.count(good), 1, "mutation target absent")
        bad = "          *(thetaC_ + thetaH_)\n          /thetaNetRef_"
        mutated = src.replace(good, bad, 1)
        self.assertNotEqual(mutated, src)
        i = mutated.find("phaseClotAxisymmetricFluid::networkPressureArgument()")
        body = "".join(mutated[i:mutated.find("\n}\n", i)].split())
        self.assertNotIn(
            "skeletonVolumeFraction_)+(thetaC_+thetaH_)-thetaNetRef_", body)


class ConvexExcess(unittest.TestCase):
    def test_the_law_has_every_property(self):
        self.assertEqual(properties(convex_excess), {
            "stress_free": True, "bulk_K": True, "monotone": True,
            "barriers": True, "no_spinodal": True})

    def test_stress_free_as_deposited(self):
        self.assertEqual(convex_excess(PHI0), 0.0)

    def test_equilibrium_sign_either_side_of_nominal(self):
        """Negative below phi_s0 (resists dilation), positive above."""
        for a in (0.05, 0.2, 0.35, 0.449):
            self.assertLess(convex_excess(a), 0.0)
        for a in (0.451, 0.5, 0.55):
            self.assertGreater(convex_excess(a), 0.0)

    def test_bulk_modulus_is_K_exactly(self):
        """dp/dJ = -K at the reference, J = phi0/a."""
        dpda = slope(convex_excess, PHI0)
        self.assertAlmostEqual(dpda*PHI0, 1.0, places=6)

    def test_strictly_monotone_on_the_whole_domain(self):
        prev = convex_excess(1e-5)
        for i in range(1, 60000):
            a = 1e-5 + (PHIMAX - 2e-5)*i/60000
            v = convex_excess(a)
            self.assertGreater(v, prev, f"not increasing at a = {a}")
            prev = v

    def test_closed_form_derivative_numerator_has_no_root(self):
        """d/da [(a-phi0)/(a(phimax-a))] has numerator (a-phi0)^2 +
        phi0(phimax-phi0) > 0 -- the reason the solver's comment gives."""
        for a in (0.01, 0.2, PHI0, 0.55, 0.59):
            num = (a - PHI0)**2 + PHI0*(PHIMAX - PHI0)
            analytic = (PHIMAX - PHI0)*num/(a*(PHIMAX - a))**2
            self.assertAlmostEqual(slope(convex_excess, a), analytic,
                                   delta=1e-4*abs(analytic))
            self.assertGreater(num, 0)

    def test_both_ends_are_infinite_barriers(self):
        self.assertLess(convex_excess(1e-9), -1e6)
        self.assertGreater(convex_excess(PHIMAX - 1e-9), 1e6)

    def test_the_partial_pressure_never_softens(self):
        """No spinodal for ANY deposited occupancy, checked across the fringe
        and the bulk."""
        for ref in (0.01, 0.05, 0.2, 0.45):
            self.assertFalse(softens_somewhere(convex_excess, ref, "deposited"),
                             f"convexExcess softens at thetaNetRef {ref}")

    def test_the_fringe_carries_no_force_where_nothing_was_deposited(self):
        """The deposited weight thetaNetRef/phi0 is 0 on the diffuse fringe
        that carries no material, so the partial pressure is exactly 0 there
        whatever the content theta (the defect a finite suction on that fringe
        caused, run 20260906-210336, is closed by the weight)."""
        for theta in (1e-9, 1e-6, 1e-3, 0.1):
            self.assertEqual(partial(convex_excess, theta, 0.0), 0.0)

    def test_priced_against_the_measured_load(self):
        """The law must reply to the measured 12.1 Pa inside its domain, and
        the pricing is HONEST about the shell: a 4 Pa network under a 12 Pa
        load nearly close-packs, which is the material, not the law."""
        def settle(G):
            # closed form of convex_excess(a)*G = LOAD:
            # r a^2 + ((phimax-phi0) - r phimax) a - (phimax-phi0) phi0 = 0
            r = LOAD_PA/G
            b = (PHIMAX - PHI0) - r*PHIMAX
            return (-b + math.sqrt(b*b + 4.0*r*(PHIMAX - PHI0)*PHI0))/(2.0*r)
        core, shell = settle(G_CORE), settle(G_SHELL)
        # the closed form really solves the equation
        self.assertAlmostEqual(convex_excess(core)*G_CORE, LOAD_PA, delta=1e-9)
        self.assertAlmostEqual(convex_excess(shell)*G_SHELL, LOAD_PA, delta=1e-9)
        self.assertGreater(core, PHI0)
        self.assertLess(core, 0.57, f"core settles at {core}")
        self.assertGreater(shell, 0.58, f"shell settles at {shell}")
        self.assertLess(shell, PHIMAX)

    def test_the_source_implements_it(self):
        src = SOLVER.read_text(encoding="utf-8")
        # S21: convexExcess is built in. Its `if` (S21B hunk d35) is gone, so
        # the body checked is all of networkPressure(); the FatalError the
        # old branch held was the deposited refusal (a21), deleted, and the
        # out-of-domain report is the shared check it calls.
        i = src.index("phaseClotAxisymmetricFluid::networkPressure() const")
        body = src[i:src.index("\n}\n", i)]
        flat = "".join(body.split())
        self.assertIn(
            "(phiSMax-phiS0)*(phiS-phiS0)/(phiS*(phiSMax-phiS))", flat)
        self.assertIn('checkNetworkArgument(phiS,"convexExcessnetworkpressure");',
                      flat, "out-of-domain must be reported, not bounded")
        self.assertNotIn("min(phiS", flat)
        self.assertNotIn("max(phiS", flat)
        self.assertNotIn("phiSc", flat, "the legacy clamp must not be used")
        # S16 (2026-09-24): the S11 body moved, unchanged, into
        # networkPartialPressureUndamaged(); networkPartialPressure() is now
        # networkPressureDamaged() of it (the identity unless
        # networkPressureDamage tensile). Both halves are checked.
        j = src.index("phaseClotAxisymmetricFluid::networkPartialPressureUndamaged()")
        pp = "".join(src[j:src.index("\n}\n", j)].split())
        self.assertIn('thetaNetRef_/dimensionedScalar("phiS0"', pp)
        # S21: the legacy-law forceFraction() weight was unreachable once
        # convexExcess is built in and is deleted (S21B hunk a30).
        k = src.index("phaseClotAxisymmetricFluid::networkPartialPressure() const")
        wrap = "".join(src[k:src.index("\n}\n", k)].split())
        self.assertIn(
            "returnnetworkPressureDamaged(networkPartialPressureUndamaged());",
            wrap)

    # S21: test_generator_and_solver_refuse_it_without_deposited is retired:
    # the solver refusal is deleted (S21B hunk a21) and the generator writes
    # neither key (case-engineer report 07, item 3).


class ConvexExcessMutations(unittest.TestCase):
    """Each wrong law must lose the property it is supposed to lose: the same
    `properties()` that passes the real law is run on each mutant."""

    WRONG = {
        # no pole at phimax: p stays finite at close packing
        "no_pole": (lambda a: (PHIMAX - PHI0)*(a - PHI0)/a, "barriers"),
        # multiplying by (phimax - a) instead of dividing: it DEcreases near packing
        "multiplied_pole": (lambda a: (PHIMAX - PHI0)*(a - PHI0)*(PHIMAX - a)/a,
                            "monotone"),
        # Cogan-Guy's pole form (drops the 1/a): no barrier at a -> 0
        "cogan_guy": (lambda a: (PHIMAX - PHI0)*(a - PHI0)/(PHI0*(PHIMAX - a)),
                      "barriers"),
        # no (phimax - phi0) normalisation: dp/dJ is not -K
        "no_normalisation": (lambda a: (a - PHI0)/(a*(PHIMAX - a)), "bulk_K"),
        # the sign flipped: it pushes the network the wrong way
        "wrong_sign": (lambda a: -convex_excess(a), "stress_free"),
    }

    def test_each_wrong_law_loses_its_property(self):
        for name, (law, lost) in self.WRONG.items():
            props = properties(law)
            self.assertFalse(props[lost], f"{name} kept {lost}: {props}")
            self.assertFalse(all(props.values()), f"{name} passes everything")

    def test_the_content_weight_softens_the_cogan_guy_form(self):
        """Why the weight matters: Cogan-Guy's pole form weighted by the
        CURRENT content has a spinodal below theta = 0.30."""
        cg = lambda a: (PHIMAX - PHI0)*(a - PHI0)/(PHI0*(PHIMAX - a))
        pole = lambda a: (a - PHI0)/(PHIMAX - a)
        self.assertTrue(softens_somewhere(pole, PHI0, "content"))
        self.assertTrue(softens_somewhere(cg, PHI0, "content"))

    # NOT a mutation, and recorded because it was first written as one: for
    # fully deposited material, theta*p(theta) = K(phimax-phi0)(theta-phi0)/
    # (phimax-theta) is Cogan-Guy's INTRINSIC form, which is monotone -- the
    # 1/a cancels the content weight exactly. The deposited weight is chosen
    # because it is exact for the dense network and zero where nothing was
    # deposited, not because the other weight would soften.
    def test_content_weight_is_Cogan_Guy_intrinsic_when_fully_deposited(self):
        for th in (0.05, 0.2, 0.44, 0.55):
            cg = (PHIMAX - PHI0)*(th - PHI0)/(PHIMAX - th)
            self.assertAlmostEqual(
                partial(convex_excess, th, PHI0, weight="content"), cg,
                places=12)


if __name__ == "__main__":
    unittest.main(verbosity=2)
