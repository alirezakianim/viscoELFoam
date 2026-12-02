#!/usr/bin/env python3
"""The physical -> simulation unit map of the Y_MM series and the resistive inlet's P and R (design research/designs/2026-11-09-case-y-mm-clot.md sections 1-2).

STANDARD LIBRARY ONLY (the generator, the dry run and the Colab-side scripts import it under plain python3).

THE MAP (design section 1, "Units: rescaled, with every group matched"): the simulation keeps W_281's D0 (58.33 um) and v_bar (1.004e-2 m/s); the physical vessel is
D0 3 mm at v_bar 0.344 m/s. With the same density (1050 kg/m3 on both sides):
    length  L_r = D0_sim / D0_phys          velocity U_r = v_sim / v_phys          time  T_r = L_r / U_r          stress  S_r = U_r^2 (rho_sim = rho_phys)
    nu_sim = nu_phys L_r U_r   (the Reynolds number is the same: Re = v D0 / nu = 282.2 on both sides)
THE RESISTIVE INLET (design section 2): the reservoir total pressure P* (the measured occlusion gradient, source 162 p44) minus the planar resistance of the domain and the
dynamic head is what the inlet resistance R* carries at the measured flow:
    R* A_in = (P* - dP_dom - dyn_head) / v_bar_phys            [Pa s / m]  (area-specific; dP_dom 106 Pa = planar Hagen-Poiseuille over 20 D0 at v_bar 0.344, dyn_head 75 Pa = rho <u^2>/2)
    P_m2_s2 = P* S_r / rho_sim                                   the fanPressure `p0 + fanCurve(0)` in kinematic units
    R_fan   = (R* A_in) (S_r / U_r) / rho_sim / A_patch          [(m2/s2) / (m3/s)]: fanPressure's Q is a VOLUME flow through the patch, whose area includes the mesh depth
so that, on the sealed vessel (Q = 0), the inlet carries P*, and on the open vessel the flow settles where P* - R* Q equals the domain's own drop.
OpenFOAM-13 writes a Polynomial1 as a flat list in increasing power (Polynomial1.C: `fanCurve polynomial (a0 a1)`); the older ((c e) (c e)) pair form is refused there.
"""
from __future__ import annotations

import math

# the design's printed numbers (section 2): the self-test asserts the computed ones against these, to the digits printed
DESIGN = {
    "length_ratio": (0.019444, 1e-4), "velocity_ratio": (0.029186, 1e-4), "stress_ratio": (8.518e-4, 1e-3), "time_ratio": (0.6662, 1e-4),
    "nu_sim_m2_s": (2.0753e-9, 1e-4), "Re": (282.2, 1e-3), "t_tr_phys_s": (8.721e-3, 1e-3), "t_tr_sim_s": (5.810e-3, 1e-3),
    "P_sim_pa": (6.738, 1e-3), "P_m2_s2": (6.417e-3, 1e-3), "RA_phys_pa_s_per_m": (2.247e4, 1e-3),
    "G0_sim_pa": (7.411, 1e-3), "E1_sim_pa": (14.82, 1e-3), "E2_sim_pa": (8.850, 1e-3), "k_sim_m2": (1.323e-17, 1e-3), "Gc_sim_j_m2": (9.187e-5, 1e-3),
    "tau_v_written_s": (9.82e-4, 1e-3), "network_release_written_s": (2.20e-4, 1e-3),
    # S33 F4 (design 2026-11-18-S33-fixes-release section 2.5): the PORE fluid's viscosity, plasma at 37 C 1.30 mPa s (source 175 pp.250-251), by the same ratios as nu: 1.30e-3 / 1050 x L_r x U_r.
    # The whole-blood 3.84e-3 must fail this pin (self_test negative): the drag would then be 2.95 times the design's.
    "nu_pore_sim_m2_s": (7.0262e-10, 1e-4),
    # NOT printed in the design: the arithmetic of its section 2 recipe by hand (2.247e4 x 0.029186 / 1050 / (58.333e-6 x 1e-6) = 1.0706e10 s/m), so that a wrong patch
    # area (a missing mesh depth) changes a pinned number; the area itself is cross-checked against the blockMeshDict by the generator
    "R_fan": (1.0706e10, 1e-4),
}
# Y_MCA (design research/designs/2026-11-12-case-y-mca-stiff-clot.md section 2): the same map, drive and every other number; only the material is the 29.3 kPa clot,
# the whole tau(lambda) curve scaled with G0 (E1 = 2 G0, E2/E1 kept). The design prints G0 / E1 / E2 sim = 24.96 / 49.92 / 29.80 Pa.
DESIGN_Y_MCA = dict(DESIGN, G0_sim_pa=(24.96, 1e-3), E1_sim_pa=(49.92, 1e-3), E2_sim_pa=(29.80, 1e-3))
SERIES_DESIGN = {"y_mm": DESIGN, "y_mca": DESIGN_Y_MCA, "y_mcu": DESIGN_Y_MCA}     # y_mcu: the y_mca clot unchanged (design 2026-11-12-case-y-mcu section 2)
# A clot child that names its own G0_phys_pa (the flat-fork tip-tear series, design 2026-11-19-case-fork-tip-tear section 3): the drained-clot top 36.5 kPa (Boodt, source 119 p.2512) prints 31.09 / 62.18 / 37.13 Pa
# sim (numerics 01 section 2, the printed digits). NOT a series table: the series' own G0 stays 29.3 kPa (SERIES_DESIGN above); the self-test pins child_material against this one.
DESIGN_Y_MCA_G365 = dict(DESIGN, G0_sim_pa=(31.09, 1e-3), E1_sim_pa=(62.18, 1e-3), E2_sim_pa=(37.13, 1e-3))


def unit_map(d0_phys: float, v_phys: float, d0_sim: float, v_sim: float, rho_phys: float, rho_sim: float) -> dict:
    """the four ratios of the module docstring"""
    L, U = d0_sim / d0_phys, v_sim / v_phys
    S = (rho_sim / rho_phys) * U * U
    return {"length_ratio": L, "velocity_ratio": U, "time_ratio": L / U, "stress_ratio": S}


def drive(units: dict, p_star_phys: float, dp_dom_phys: float, dyn_head_phys: float, v_phys: float, rho_sim: float, d0_sim: float, depth_sim: float) -> dict:
    """P and R of the inlet fanPressure, in the kinematic simulation units (module docstring)."""
    ra_phys = (p_star_phys - dp_dom_phys - dyn_head_phys) / v_phys
    area = d0_sim * depth_sim
    p_sim = p_star_phys * units["stress_ratio"]
    return {"RA_phys_pa_s_per_m": ra_phys, "P_sim_pa": p_sim, "P_m2_s2": p_sim / rho_sim,
            "R_fan": ra_phys * (units["stress_ratio"] / units["velocity_ratio"]) / rho_sim / area, "A_patch_m2": area}


def derive(sc: dict) -> dict:
    """Every derived number of the series from the controls block `y_mm` (sc), the simulation D0 / v_bar / depth / rho / nu of the series. Pure arithmetic."""
    u = sc["units"]
    um = unit_map(u["D0_phys_m"], u["v_bar_phys_m_s"], u["D0_sim_m"], u["v_bar_sim_m_s"], u["rho_phys_kg_m3"], u["rho_sim_kg_m3"])
    nu_phys = u["mu_phys_pa_s"] / u["rho_phys_kg_m3"]
    out = dict(um)
    out["nu_phys_m2_s"] = nu_phys
    out["nu_sim_m2_s"] = nu_phys * um["length_ratio"] * um["velocity_ratio"]
    out["nu_pore_phys_m2_s"] = sc["material_phys"]["mu_pore_phys_pa_s"] / u["rho_phys_kg_m3"]      # the Darcy drag's viscosity (S33 F4): the pore fluid, not the blood
    out["nu_pore_sim_m2_s"] = out["nu_pore_phys_m2_s"] * um["length_ratio"] * um["velocity_ratio"]
    out["Re"] = u["v_bar_phys_m_s"] * u["D0_phys_m"] / nu_phys
    out["Re_sim"] = u["v_bar_sim_m_s"] * u["D0_sim_m"] / out["nu_sim_m2_s"]
    out["t_tr_phys_s"] = u["D0_phys_m"] / u["v_bar_phys_m_s"]
    out["t_tr_sim_s"] = u["D0_sim_m"] / u["v_bar_sim_m_s"]
    d = sc["drive"]
    out.update(drive(um, d["P_star_phys_pa"], d["dP_dom_phys_pa"], d["dynamic_head_phys_pa"], u["v_bar_phys_m_s"], u["rho_sim_kg_m3"], u["D0_sim_m"], u["depth_sim_m"]))
    m = sc["material_phys"]
    out["G0_sim_pa"] = m["G0_phys_pa"] * um["stress_ratio"]
    out["E1_sim_pa"] = m["E1_phys_pa"] * um["stress_ratio"]
    out["E2_sim_pa"] = m["E2_phys_pa"] * um["stress_ratio"]
    out["k_sim_m2"] = m["k_phys_m2"] * um["length_ratio"] ** 2
    out["Gc_sim_j_m2"] = m["Gc_phys_j_m2"] * um["stress_ratio"] * um["length_ratio"]
    out["tau_v_written_s"] = m["tau_v_phys_s"] * um["time_ratio"]
    out["network_release_written_s"] = m["network_release_phys_s"] * um["time_ratio"]
    return out


def child_material(d: dict, material_phys: dict, g0_phys: float) -> dict:
    """The stiffness of a clot child that names its own G0_phys_pa, in case units: G0 x the series' stress ratio, E1 = 2 G0 (the series' rule: the solver refuses G != E1/2), E2 = E1 x the series' E2/E1
    (the whole tau(lambda) curve scaled with G0). `d` is derive()'s dict (its stress_ratio), `material_phys` the series' y_mm.material_phys (its E2/E1 only). Returns the three keys of derive(): the child's
    G0_sim_pa, E1_sim_pa, E2_sim_pa. At the series' own G0 it equals derive() (self_test)."""
    s_r = d["stress_ratio"]
    e1 = 2.0 * g0_phys * s_r
    return {"G0_sim_pa": g0_phys * s_r, "E1_sim_pa": e1, "E2_sim_pa": e1 * (material_phys["E2_phys_pa"] / material_phys["E1_phys_pa"])}


# ---- the modulus rule of the law with its own tension side (roadmap step 3; design research/designs/2026-12-01-modulus-rule-for-the-tension-side-law.md rev. 2, APPROVED by Alireza 2026-12-01,
# DECISIONS D1 of docket research/investigations/20261201-1955-np-modulus-rule/) ----
# G0 is the law's SHEAR modulus (pure-shear stress 4 G0 x strain), NOT a compressive tangent. The rule (design section 2, "all-values fit"): the G0 at which the offline model of Boodt's test (source 119
# pp.2510-2513; the solver's physics, S44's rules) best fits his three stiffness values (the tangents at 40 % and 75 % and the secant 0-75 %, each a MEDIAN, scaled to the clot type's 75 % target),
# so G0 = (the type's 75 % target) / N. N is a FITTED number of the clot type, not a constant: it depends on the type's tear stretch (the two differ by 7.7 %), so a tear stretch that was not
# fitted is REFUSED, never interpolated (design section 2 [R1]; a single constant for every clot type is step 4's to fix).
# The fit's own printed numbers, probes/pa04_refit.py -> probes/pa04_refit.out.txt L57 (29.3 kPa type) and L58 (36.5 kPa type), medians, rule (c): (75 % target kPa, G0 kPa) = (1849.2, 11.306) at tear
# stretch 1.55 and (2303.6, 13.071) at 1.80; N = target / G0 = 163.56 and 176.24, printed there as 163.6 and 176.2 (the design's "163.6 and 176.2"). G0 is returned to the 4 significant digits the design
# approved (11.31 and 13.07 kPa): the printed N alone would give 11.30 kPa for the 29.3 type (1849.2 / 163.6 = 11.303), so the rule carries the fit's G0 digits, not the rounded N.
MODULUS_FIT = {   # tear stretch lc -> (75 % target in kPa, fitted G0 in kPa, the type's old G0 in kPa, the report line)
    1.55: (1849.2, 11.306, 29.3, "probes/pa04_refit.out.txt L57 (medians, rule (c), the 29.3 kPa type)"),
    1.80: (2303.6, 13.071, 36.5, "probes/pa04_refit.out.txt L58 (medians, rule (c), the 36.5 kPa type)"),
}
MODULUS_RULE_DIGITS = 4     # the digits of the approved values (11.31 and 13.07 kPa; the controls carry 13070 for the W86 clot)


def modulus_ratio(tear_stretch: float) -> float:
    """N = the 75 % target / G0 of the fit for this tear stretch. Only the two fitted tear stretches (1.55 and 1.80, to 1e-9 relative) are accepted; any other is refused, never interpolated."""
    if isinstance(tear_stretch, bool) or not isinstance(tear_stretch, (int, float)) or not math.isfinite(tear_stretch):
        raise ValueError(f"y_mm_units modulus rule: tear stretch {tear_stretch!r} is not a finite number")
    for lc, (target, g0, _old, _src) in MODULUS_FIT.items():
        if math.isclose(tear_stretch, lc, rel_tol=1e-9, abs_tol=0.0):
            return target / g0
    raise ValueError(f"y_mm_units modulus rule: tear stretch {tear_stretch!r} was not fitted (fitted: {sorted(MODULUS_FIT)}); the rule is not interpolated (design 2026-12-01-modulus-rule rev. 2 section 2 [R1])")


def modulus_from_75pct(target_75_pa: float, tear_stretch: float) -> float:
    """G0_phys_pa (the law's shear modulus, Pa) of a clot type from its 75 % target (Pa) and its tear stretch: target / N, to MODULUS_RULE_DIGITS significant digits. The two fitted types give
    11310 Pa (target 1849.2 kPa, lc 1.55) and 13070 Pa (2303.6 kPa, lc 1.80)."""
    if isinstance(target_75_pa, bool) or not isinstance(target_75_pa, (int, float)) or not math.isfinite(target_75_pa) or not target_75_pa > 0:
        raise ValueError(f"y_mm_units modulus rule: the 75 % target {target_75_pa!r} must be a finite number above 0 (Pa)")
    g0 = target_75_pa / modulus_ratio(tear_stretch)
    return float(f"{g0:.{MODULUS_RULE_DIGITS - 1}e}")


def modulus_rule_self_test() -> None:
    """The rule on the fit's two types, to the digits the fit carries, and the negatives it must refuse; each negative is a call that must raise (the test cannot pass on a rule that accepts it)."""
    for lc, (target, g0, old, _src) in MODULUS_FIT.items():
        got = modulus_from_75pct(target * 1e3, lc)
        want = float(f"{g0 * 1e3:.{MODULUS_RULE_DIGITS - 1}e}")
        if not (got == want and math.isclose(got, {1.55: 11310.0, 1.80: 13070.0}[lc], rel_tol=1e-12)):
            raise ValueError(f"y_mm_units modulus rule: lc {lc}: G0 {got!r} Pa, the fit carries {g0} kPa (approved {want!r} Pa)")
        if not math.isclose(modulus_ratio(lc), {1.55: 163.6, 1.80: 176.2}[lc], abs_tol=0.05):
            raise ValueError(f"y_mm_units modulus rule: N {modulus_ratio(lc)!r} does not print as the report's {{1.55: 163.6, 1.80: 176.2}}[{lc}]")
        if not math.isclose(target, 63.112 * old, rel_tol=2e-5):      # the type's 75 % target is the old law's own 75 % tangent, 63.112 x its old G0 (1849.2 and 2303.6 kPa): the table's target is pinned by a second route,
            raise ValueError(f"y_mm_units modulus rule: the 75 % target {target!r} kPa of lc {lc} is not 63.112 x the old G0 {old} kPa")      # because target / (target / G0) returns G0 for ANY table target (verification 07 m1)
        if not math.isclose(g0 / old, {1.55: 0.3859, 1.80: 0.3581}[lc], abs_tol=5e-5):      # the factors on today's 29.3 and 36.5 kPa (report 04 table: 0.3859, 0.3581)
            raise ValueError(f"y_mm_units modulus rule: the factor {g0 / old!r} is not the report's for lc {lc}")
    for label, args in (("an unfitted tear stretch between the two (1.65): interpolation", (2.0e6, 1.65)), ("an unfitted tear stretch 1.5", (1.8e6, 1.5)), ("a tear stretch 1.8001 (off by 5.6e-5 relative)", (2.3e6, 1.8001)),
                        ("a tear stretch as a string", (2.3e6, "1.80")), ("a tear stretch NaN", (2.3e6, float("nan"))), ("a tear stretch True", (2.3e6, True)),
                        ("a target of 0", (0.0, 1.80)), ("a negative target", (-2.3e6, 1.80)), ("a target NaN", (float("nan"), 1.80)), ("a target in kPa as a string", ("2303.6", 1.80)),
                        ("a target True", (True, 1.80))):
        try:
            modulus_from_75pct(*args)
        except ValueError:
            continue
        raise ValueError(f"y_mm_units modulus rule: the negative {label!r} was not refused (the self-test cannot fail)")
    # a target that is NOT in the table, against a literal: 2000 kPa at lc 1.80 is 2000 / 176.24 = 11.35 kPa (so a changed N or target in the table shows)
    if modulus_from_75pct(2.0e6, 1.80) != 11350.0 or modulus_from_75pct(2.0e6, 1.55) != 12230.0:
        raise ValueError(f"y_mm_units modulus rule: 2000 kPa gives {modulus_from_75pct(2.0e6, 1.80)!r} / {modulus_from_75pct(2.0e6, 1.55)!r} Pa, not 11350 / 12230")
    # the two ratios cannot be swapped or merged: each type's own N must give the other's G0 away
    if math.isclose(modulus_from_75pct(2303.6e3, 1.55), modulus_from_75pct(2303.6e3, 1.80), rel_tol=1e-3):
        raise ValueError("y_mm_units modulus rule: lc 1.55 and 1.80 give the same G0 for one target (the ratios were merged)")
    if modulus_from_75pct(1849.2e3, 1.80) == 11310.0 or modulus_from_75pct(2303.6e3, 1.55) == 13070.0:
        raise ValueError("y_mm_units modulus rule: a type gives the other type's G0 (the ratios were swapped)")


def check_design(got: dict, design: dict = DESIGN) -> None:
    """Every printed design number reproduced to its printed digits; raises ValueError naming the first that is not."""
    for key, (want, tol) in design.items():
        if key not in got:
            raise ValueError(f"y_mm_units: the derived set lacks {key}")
        if not math.isclose(got[key], want, rel_tol=tol):
            raise ValueError(f"y_mm_units: {key} derives to {got[key]!r}, the design prints {want!r} (relative tolerance {tol})")


def fan_curve_text(p_m2_s2: float, r_fan: float) -> str:
    """the OpenFOAM-13 entry body for fanCurve: a flat increasing-power coefficient list (P, -R)"""
    return f"polynomial ({p_m2_s2!r} {-r_fan!r})"


def self_test() -> None:
    """The formula against the design's own table, on the design's own inputs (a fixed block, independent of the controls), and the negatives it must refuse."""
    sc = {"units": {"D0_phys_m": 3e-3, "v_bar_phys_m_s": 0.344, "D0_sim_m": 5.8333333333333326e-05, "v_bar_sim_m_s": 1.004e-2, "rho_phys_kg_m3": 1050.0, "rho_sim_kg_m3": 1050.0,
                  "mu_phys_pa_s": 3.84e-3, "depth_sim_m": 1e-6},
          "drive": {"P_star_phys_pa": 7910.0, "dP_dom_phys_pa": 106.0, "dynamic_head_phys_pa": 75.0},
          "material_phys": {"G0_phys_pa": 8700.0, "E1_phys_pa": 17400.0, "E2_phys_pa": 10390.0, "k_phys_m2": 3.5e-14, "Gc_phys_j_m2": 5.547,
                            "tau_v_phys_s": 1.474e-3, "network_release_phys_s": 3.3e-4, "mu_pore_phys_pa_s": 1.30e-3}}
    got = derive(sc)
    check_design(got)
    # an independent route to R_fan: sealed P = R_fan * Q_open * (P* / (P* - dP - dyn))... i.e. the open-vessel flow v_bar_sim through A_patch loses (R* A)(v) of the P*:
    q_open = sc["units"]["v_bar_sim_m_s"] * got["A_patch_m2"]
    drop = got["R_fan"] * q_open                                  # kinematic drop across the inlet resistance at the open-vessel flow
    want = (7910.0 - 106.0 - 75.0) * got["stress_ratio"] / 1050.0
    if not math.isclose(drop, want, rel_tol=1e-12):
        raise ValueError(f"y_mm_units: R_fan x Q_open = {drop!r}, the (P* - dP_dom - dyn) share of P is {want!r}")
    # the negatives: each of these slips must change a printed number beyond its tolerance
    for label, mutate in (("depth left out of A_patch", lambda s: s["units"].__setitem__("depth_sim_m", 1.0)),
                          ("dP_dom 381 Pa (revision 1)", lambda s: s["drive"].__setitem__("dP_dom_phys_pa", 381.0)),
                          ("rho_sim 1000", lambda s: s["units"].__setitem__("rho_sim_kg_m3", 1000.0)),
                          ("v_bar_sim 1.0e-2", lambda s: s["units"].__setitem__("v_bar_sim_m_s", 1.0e-2)),
                          ("pore viscosity = the blood's 3.84e-3 (S33 F4)", lambda s: s["material_phys"].__setitem__("mu_pore_phys_pa_s", 3.84e-3))):
        bad = {k: dict(v) for k, v in sc.items()}
        mutate(bad)
        try:
            check_design(derive(bad))
        except ValueError:
            continue
        raise ValueError(f"y_mm_units: the negative {label!r} was not refused (the self-test cannot fail)")
    # Y_MCA: G0 29.3 kPa, E1 = 2 G0, E2 = E1 x 10390 / 17400 (the y_mm ratio kept) -> the printed 24.96 / 49.92 / 29.80 Pa sim; the y_mm material must fail that table and
    # the y_mca material must fail y_mm's (each table can tell the two clots apart)
    mca = {k: dict(v) for k, v in sc.items()}
    mca["material_phys"].update(G0_phys_pa=29300.0, E1_phys_pa=58600.0, E2_phys_pa=58600.0 * 10390.0 / 17400.0)
    check_design(derive(mca), DESIGN_Y_MCA)
    for label, inp, table in (("the y_mm clot against the y_mca table", sc, DESIGN_Y_MCA), ("the y_mca clot against the y_mm table", mca, DESIGN)):
        try:
            check_design(derive(inp), table)
        except ValueError:
            continue
        raise ValueError(f"y_mm_units: the negative {label!r} was not refused (the self-test cannot fail)")
    # child_material (design 2026-11-19-case-fork-tip-tear section 3): at the series' own G0 it IS derive(); at 36.5 kPa it prints 31.09 / 62.18 / 37.13 Pa, which the 29.3 kPa clot must fail (and the 36.5 kPa
    # clot must fail the 29.3 table); E1 = G0 (the factor 2 dropped) must be refused by the same table
    own = child_material(got, mca["material_phys"], mca["material_phys"]["G0_phys_pa"])
    for k, v in own.items():
        if not math.isclose(v, derive(mca)[k], rel_tol=1e-12):
            raise ValueError(f"y_mm_units: child_material at the series' own G0 gives {k} {v!r}, derive() gives {derive(mca)[k]!r}")
    g365 = dict(derive(mca), **child_material(derive(mca), mca["material_phys"], 36500.0))
    check_design(g365, DESIGN_Y_MCA_G365)
    no_factor_two = dict(g365, E1_sim_pa=g365["G0_sim_pa"])
    for label, inp, table in (("the 29.3 kPa clot against the 36.5 kPa table", derive(mca), DESIGN_Y_MCA_G365), ("the 36.5 kPa clot against the 29.3 kPa table", g365, DESIGN_Y_MCA),
                              ("E1 = G0 (the factor 2 dropped) against the 36.5 kPa table", no_factor_two, DESIGN_Y_MCA_G365)):
        try:
            check_design(inp, table)
        except ValueError:
            continue
        raise ValueError(f"y_mm_units: the negative {label!r} was not refused (the self-test cannot fail)")
    modulus_rule_self_test()


if __name__ == "__main__":
    self_test()
    print("y_mm_units self-test ok")
