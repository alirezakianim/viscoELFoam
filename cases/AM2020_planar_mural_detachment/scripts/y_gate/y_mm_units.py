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
SERIES_DESIGN = {"y_mm": DESIGN, "y_mca": DESIGN_Y_MCA, "y_mcu": DESIGN_Y_MCA, "y_mca_2h": DESIGN_Y_MCA}     # y_mca_2h: y_mca coarsened (OI-160 h/2h), the same units and clot     # y_mcu: the y_mca clot unchanged (design 2026-11-12-case-y-mcu section 2)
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


# BATCH 111 (N1-N3, docket research/investigations/20261210-1008-he-three-outcomes/ 56-build.md section 1): the drive of a child that is not R13's, with R*A re-derived so that the seed's open-vessel operating point stays R13's.
# The seed (MCA_GATE's last full write 0.0174 of run 20261112-121136, tarball sha256 d1eb45fe5a95...e927eb) holds the inlet flux sum(phi) = -5.88449444595212e-13 m3/s over the 100 inlet faces (MEASURED: 0.0174/phi, boundaryField inlet),
# the recipe's Q0 = v_bar_sim x D0_sim x depth_sim = 5.856666666666666e-13: the ratio below. The recipe's R*A = (P* - dP_dom - dyn_head) / v_bar_phys holds only if the domain's real drop at the flow is the recipe's 181 Pa; the gate's own
# state says P* - R*A v is 144.3 Pa at Q = 1.00475 Q0 (D_op below). A child with P*' and R*A' = (P*' - D_op) / (v_bar_phys x ratio) has P*' - R*A' v_seed = P* - R*A v_seed: the same inlet pressure at the seed's state, the same equilibrium open flow.
SEED_OPEN_FLOW_RATIO = 1.0047514705666682


def seed_anchored_ra(p_star_phys: float, ymm: dict) -> float:
    """R*A (Pa s/m, physical, per unit mean inlet speed) of a drive P*' that keeps the seed's operating point: (P*' - D_op) / (v_bar_phys x SEED_OPEN_FLOW_RATIO), D_op = P* - R*A_recipe v_bar_phys x ratio of the series' own drive (`ymm`: the series block y_mm)."""
    d, v = ymm["drive"], ymm["units"]["v_bar_phys_m_s"]
    ra_ref = (d["P_star_phys_pa"] - d["dP_dom_phys_pa"] - d["dynamic_head_phys_pa"]) / v
    d_op = d["P_star_phys_pa"] - ra_ref * v * SEED_OPEN_FLOW_RATIO
    return (p_star_phys - d_op) / (v * SEED_OPEN_FLOW_RATIO)


def drive_from_pair(units: dict, p_star_phys: float, ra_phys: float, rho_sim: float, d0_sim: float, depth_sim: float) -> dict:
    """drive() with R*A given instead of derived: P and R of the inlet fanPressure in the kinematic simulation units (the same formulas, so that at P* 7910 and the recipe's R*A it equals drive())."""
    area = d0_sim * depth_sim
    p_sim = p_star_phys * units["stress_ratio"]
    return {"RA_phys_pa_s_per_m": ra_phys, "P_sim_pa": p_sim, "P_m2_s2": p_sim / rho_sim, "R_fan": ra_phys * (units["stress_ratio"] / units["velocity_ratio"]) / rho_sim / area, "A_patch_m2": area}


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
# DECISIONS D1 of docket research/investigations/20261201-1955-np-modulus-rule/; REBUILT as a fit PER ROW with BATCH 105, design research/designs/2026-12-02-case-b105-w86-followups.md section 9, second bullet,
# from research/designs/2026-12-02-step4-clot-type-link.md rev. 1 section 3a) ----
# G0 is the law's SHEAR modulus (pure-shear stress 4 G0 x strain), NOT a compressive tangent. The rule (design section 2, "all-values fit"): the G0 at which the offline model of Boodt's test (source 119
# pp.2510-2513; the solver's physics, S44's rules) best fits his three stiffness values (the tangents at 40 % and 75 % and the secant 0-75 %, each a MEDIAN, scaled to the clot type's 75 % target),
# so G0 = (the row's 75 % target) / N, with N a FITTED number of the ROW. A row is the triple (75 % target, damage onset stretch lf, onset width dlf = network_damage_stretch_scale), at the 2 mm sample of the
# fit: N is set by the onset stretch (163 at 1.30, 176-183 at 1.45 or above), and it also moves with the onset width (150 at half today's width), the target (3-4 % higher at 560 kPa) and the sample width
# (step 4 design F5). The tear stretch is NOT part of the key: N does not depend on it (step 4 report 02: lc 1.55-3.0 give the same N to 0.1 at a fixed lf), so it is only CHECKED, against the lowest tear
# stretch of a child built on the row (a stated build choice: "no tear before 75 % at the stated width" is the design's wording, and its per-row bound is not tabulated). Any row that was not fitted is
# REFUSED, never interpolated and never divided by a fixed factor (the BATCH 104 rule divided every target by one N per tear stretch).
# The fit's own printed numbers, medians, rule (c): probes/pa04_refit.out.txt L57 (29.3 kPa type: 75 % target 1849.2 kPa, lf 1.30, lc 1.55, G0 11.306 kPa, N 163.6) and L58 (36.5 kPa type: 2303.6 kPa, lf 1.50,
# lc 1.80, G0 13.071 kPa, N 176.2) of docket 20261201-1955-np-modulus-rule; the third row from docket 20261202-1004-np-step4-clot-type-link probes/pa02e_n_target.out.txt L61 (Boodt's median 75 % stiffness 560.0 kPa,
# lf 1.50, G0 3.060 kPa, N 183.0). G0 is returned to the 4 significant digits the design approved (11.31, 13.07 and 3.06 kPa): the printed N alone would give 11.30 kPa for the first row
# (1849.2 / 163.6 = 11.303), so the rule carries the fit's G0 digits, not the rounded N.
# W86_TK44's 36500 and W86_M22's 21840 are SENSITIVITY values, not rows of this rule (nothing here produces them).
MODULUS_FIT = {   # (75 % target in kPa, onset stretch lf, onset width dlf) -> (fitted G0 in kPa, the N the report prints, the row's old G0 in kPa or None, lowest tear stretch of a child built on the row, the report line)
    (1849.2, 1.30, 1.0): (11.306, 163.6, 29.3, 1.55, "probes/pa04_refit.out.txt L57 (medians, rule (c), the 29.3 kPa type)"),
    (2303.6, 1.50, 1.0): (13.071, 176.2, 36.5, 1.80, "probes/pa04_refit.out.txt L58 (medians, rule (c), the 36.5 kPa type)"),
    (560.0, 1.50, 1.0): (3.060, 183.0, None, 1.80, "step 4 docket probes/pa02e_n_target.out.txt L61 (Boodt's median 75 % stiffness)"),
    # the fourth row (BATCH 110, S5-2; design research/designs/2026-12-02-step4-clot-type-link.md rev. 3 R7 and R11, APPROVED by Alireza 2026-12-06: "Approve, keep per-type factors (Recommended)"): the fibrin-rich clot on Boodt's line, 75 % target 1150 kPa (figure read, SUSPECTED), onset 1.50,
    # lowest tear stretch 2.27 (source 206 p.5, mixes 9-10: 2.36, 2.20, SUSPECTED); the three rows above and their per-type factors are unchanged, so no existing child moves.
    (1150.0, 1.50, 1.0): (6.331, 181.7, None, 2.27, "step 4 docket probes/pa02e_n_target.out.txt L63 (1150.0 kPa lf 1.5: G0 6.331 kPa N 181.7; the fibrin-rich Boodt line, S5-2)"),
    # the fifth row (BATCH 111, N1-N3 of docket 20261210-1008-he-three-outcomes DESIGN section 1 and 2 item 3): Boodt's STIFFEST measured clot, 75 % target 2070 kPa (figure read +-50, source 119 notes L49-50; research/investigations/20261210-1008-he-three-outcomes/53-retention-conditions.md section 3),
    # onset 1.50, width 1.0, lowest tear stretch 1.80 (R13's, N1 and N3; N2 uses 2.27): fitted by the SAME tool and call as the 1150 row (pa02e's `fixpt(r_fit(medians, (Et40, Et75, Sec)))`, G0 start target/170), gated on the 560 and 1150 rows in the same run (3.060020 and 6.330524 kPa):
    # G0 11.691151 kPa, N 177.057 (the same G0 at lc 1.80, 2.0 and 2.27); research/investigations/20261210-1008-he-three-outcomes/56-build.md section 1, scratch probe fit2070_digits.out lines 56-61. No other row moves.
    (2070.0, 1.50, 1.0): (11.691, 177.1, None, 1.80, "docket 20261210-1008-he-three-outcomes 56-build.md section 1 (2070.0 kPa lf 1.5: G0 11.691 kPa N 177.1; Boodt's stiffest, N1-N3)"),
}
MODULUS_RULE_DIGITS = 4     # the digits of the approved values (11.31, 13.07 and 3.06 kPa; the controls carry 13070 for the W86 clot)


def _rule_number(value, what: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"y_mm_units modulus rule: {what} {value!r} is not a finite number")
    return float(value)


def modulus_row(target_75_pa: float, onset_stretch: float, onset_width: float) -> tuple:
    """The fitted row (its key, its values) for a 75 % target (Pa), an onset stretch and an onset width, each to 1e-9 relative; any other row is refused, never interpolated."""
    got = (_rule_number(target_75_pa, "the 75 % target (Pa)"), _rule_number(onset_stretch, "the onset stretch"), _rule_number(onset_width, "the onset width"))
    if not got[0] > 0:
        raise ValueError(f"y_mm_units modulus rule: the 75 % target {target_75_pa!r} must be a finite number above 0 (Pa)")
    for key, val in MODULUS_FIT.items():
        if all(math.isclose(a, b, rel_tol=1e-9, abs_tol=0.0) for a, b in zip(got, (key[0] * 1e3, key[1], key[2]))):
            return key, val
    raise ValueError(f"y_mm_units modulus rule: no fitted row for target {target_75_pa!r} Pa, onset stretch {onset_stretch!r}, onset width {onset_width!r} (fitted rows (kPa, lf, dlf): {sorted(MODULUS_FIT)}); the rule is not interpolated (step 4 design 3a)")


def modulus_ratio(target_75_pa: float, onset_stretch: float, onset_width: float) -> float:
    """N = the row's 75 % target / its fitted G0."""
    key, val = modulus_row(target_75_pa, onset_stretch, onset_width)
    return key[0] / val[0]


def modulus_from_75pct(target_75_pa: float, onset_stretch: float, onset_width: float, tear_stretch: float) -> float:
    """G0_phys_pa (the law's shear modulus, Pa) of a clot row: its fitted G0 to MODULUS_RULE_DIGITS significant digits. The rows give 11310 Pa (1849.2 kPa, lf 1.30), 13070 Pa (2303.6 kPa, lf 1.50) and
    3060 Pa (560.0 kPa, lf 1.50), each at dlf 1.0. The tear stretch is only checked: finite, above the onset stretch and not below the lowest tear stretch of a child built on the row."""
    key, val = modulus_row(target_75_pa, onset_stretch, onset_width)
    lc = _rule_number(tear_stretch, "the tear stretch")
    if not lc > key[1] or lc < val[3] * (1.0 - 1e-9):
        raise ValueError(f"y_mm_units modulus rule: tear stretch {tear_stretch!r} is below the row's checked minimum {val[3]} (or not above its onset {key[1]}): the fit's 'no tear before 75 %' is not shown for it")
    g0 = target_75_pa / modulus_ratio(target_75_pa, onset_stretch, onset_width)      # target / N of the row, which is the row's fitted G0
    return float(f"{g0:.{MODULUS_RULE_DIGITS - 1}e}")


def modulus_rule_self_test() -> None:
    """The rule on the fit's three rows, to the digits the fit carries, and the negatives it must refuse; each negative is a call that must raise (the test cannot pass on a rule that accepts it)."""
    for key, (g0, n_printed, old, lc_min, _src) in MODULUS_FIT.items():
        got = modulus_from_75pct(key[0] * 1e3, key[1], key[2], lc_min)
        want = float(f"{g0 * 1e3:.{MODULUS_RULE_DIGITS - 1}e}")
        if not (got == want and math.isclose(got, {(1849.2, 1.30, 1.0): 11310.0, (2303.6, 1.50, 1.0): 13070.0, (560.0, 1.50, 1.0): 3060.0, (1150.0, 1.50, 1.0): 6331.0, (2070.0, 1.50, 1.0): 11690.0}[key], rel_tol=1e-12)):
            raise ValueError(f"y_mm_units modulus rule: row {key}: G0 {got!r} Pa, the fit carries {g0} kPa (approved {want!r} Pa)")
        if not math.isclose(modulus_ratio(key[0] * 1e3, key[1], key[2]), n_printed, abs_tol=0.05 + n_printed * 0.0005 / g0):      # N printed to 0.1 (+-0.05) and the fit's G0 to 0.001 kPa (+-0.0005 kPa, which moves target / G0 by N x 0.0005 / G0: 0.014 for the fourth row)
            raise ValueError(f"y_mm_units modulus rule: N {modulus_ratio(key[0] * 1e3, key[1], key[2])!r} does not print as the report's {n_printed} for row {key}")
        if old is not None:
            if not math.isclose(key[0], 63.112 * old, rel_tol=2e-5):      # the type's 75 % target is the old law's own 75 % tangent, 63.112 x its old G0 (1849.2 and 2303.6 kPa): the table's target is pinned by a second route,
                raise ValueError(f"y_mm_units modulus rule: the 75 % target {key[0]!r} kPa of row {key} is not 63.112 x the old G0 {old} kPa")      # because target / (target / G0) returns G0 for ANY table target (verification 07 m1)
            if not math.isclose(g0 / old, {(1849.2, 1.30, 1.0): 0.3859, (2303.6, 1.50, 1.0): 0.3581}[key], abs_tol=5e-5):      # the factors on today's 29.3 and 36.5 kPa (report 04 table: 0.3859, 0.3581)
                raise ValueError(f"y_mm_units modulus rule: the factor {g0 / old!r} is not the report's for row {key}")
        elif not any(math.isclose(key[0], tgt, rel_tol=1e-12) for tgt in (560.0, 1150.0, 2070.0)):      # the third row's target is Boodt's median 75 % stiffness, 560.0 kPa (step 4 report 02); the fourth's is the fibrin-rich Boodt-line value 1150.0 kPa (figure read, step 4 design R3): neither a derived one
            raise ValueError(f"y_mm_units modulus rule: the 75 % target {key[0]!r} kPa of row {key} is not Boodt's median 560.0 kPa, the fibrin-rich line's 1150.0 kPa or Boodt's stiffest 2070.0 kPa")
    # the tear stretch is only checked, not a key: any tear stretch from the row's minimum up gives the same G0
    if modulus_from_75pct(1849.2e3, 1.30, 1.0, 2.0) != 11310.0 or modulus_from_75pct(560.0e3, 1.50, 1.0, 1.80) != modulus_from_75pct(560.0e3, 1.50, 1.0, 2.5):
        raise ValueError("y_mm_units modulus rule: the tear stretch moved G0 (it is only checked)")
    for label, args in (("a target in no row (2000 kPa, lf 1.50): the BATCH 104 rule divided it by a fixed N", (2.0e6, 1.50, 1.0, 1.80)),
                        ("an onset stretch in no row (1.40: between the two fitted)", (2303.6e3, 1.40, 1.0, 1.80)),
                        ("row 2's target at row 1's onset (swapped pair)", (2303.6e3, 1.30, 1.0, 1.80)), ("row 1's target at row 2's onset (swapped pair)", (1849.2e3, 1.50, 1.0, 1.80)),
                        ("the 560 kPa target at lf 1.30 (a fit of step 4's table, not run as a row)", (560.0e3, 1.30, 1.0, 1.80)),
                        ("half today's onset width on row 2", (2303.6e3, 1.50, 0.5, 1.80)), ("a target 1 % off row 2", (2303.6e3 * 1.01, 1.50, 1.0, 1.80)),
                        ("an onset stretch 1.5001 (off by 6.7e-5 relative)", (2303.6e3, 1.5001, 1.0, 1.80)),
                        ("a tear stretch below row 2's minimum (1.55)", (2303.6e3, 1.50, 1.0, 1.55)), ("a tear stretch below row 3's minimum (1.55)", (560.0e3, 1.50, 1.0, 1.55)), ("a tear stretch below row 4's minimum (2.26)", (1150.0e3, 1.50, 1.0, 2.26)),
                        ("row 4's target at row 3's onset (1150 kPa at lf 1.30: fitted at 6.969, not a row)", (1150.0e3, 1.30, 1.0, 2.27)),
                        ("row 5's target at row 3's onset (2070 kPa at lf 1.30: not a fitted row)", (2070.0e3, 1.30, 1.0, 1.80)), ("a target 1 % off row 5", (2070.0e3 * 1.01, 1.50, 1.0, 1.80)),
                        ("a tear stretch below row 5's minimum (1.79)", (2070.0e3, 1.50, 1.0, 1.79)), ("a target between rows 4 and 5 (1600 kPa, lf 1.50: never interpolated)", (1600.0e3, 1.50, 1.0, 2.27)),
                        ("a tear stretch below row 1's minimum (1.50)", (1849.2e3, 1.30, 1.0, 1.50)), ("a tear stretch at the onset", (560.0e3, 1.50, 1.0, 1.50)),
                        ("a tear stretch as a string", (2.3036e6, 1.50, 1.0, "1.80")), ("a tear stretch NaN", (2303.6e3, 1.50, 1.0, float("nan"))), ("a tear stretch True", (2303.6e3, 1.50, 1.0, True)),
                        ("an onset width as a string", (2303.6e3, 1.50, "1.0", 1.80)), ("an onset width True (== 1.0: only the bool refusal sees it)", (2303.6e3, 1.50, True, 1.80)), ("an onset stretch NaN", (2303.6e3, float("nan"), 1.0, 1.80)),
                        ("a target of 0", (0.0, 1.50, 1.0, 1.80)), ("a negative target", (-2303.6e3, 1.50, 1.0, 1.80)), ("a target NaN", (float("nan"), 1.50, 1.0, 1.80)),
                        ("a target in kPa as a string", ("2303.6", 1.50, 1.0, 1.80)), ("a target True", (True, 1.50, 1.0, 1.80))):
        try:
            modulus_from_75pct(*args)
        except ValueError:
            continue
        raise ValueError(f"y_mm_units modulus rule: the negative {label!r} was not refused (the self-test cannot fail)")
    # a row against a literal, so a changed table value shows: row 3 is 560.0 kPa / 183.0 = 3.06 kPa; the three rows give three different G0
    if modulus_from_75pct(560.0e3, 1.50, 1.0, 1.80) != 3060.0 or modulus_from_75pct(1150.0e3, 1.50, 1.0, 2.27) != 6331.0 or modulus_from_75pct(2070.0e3, 1.50, 1.0, 1.80) != 11690.0 or modulus_from_75pct(2070.0e3, 1.50, 1.0, 2.27) != 11690.0 \
            or len({modulus_from_75pct(k[0] * 1e3, k[1], k[2], v[3]) for k, v in MODULUS_FIT.items()}) != 5:
        raise ValueError("y_mm_units modulus rule: the 560 kPa row does not give 3060 Pa, the 1150 kPa row 6331 Pa, the 2070 kPa row 11690 Pa (at tear stretch 1.80 and 2.27), or two rows give one G0 (the rows were merged)")
    for sens in (36500.0, 21840.0):      # the sensitivity values (W86_TK44's, W86_M22's) are not rows of the rule
        if any(modulus_from_75pct(k[0] * 1e3, k[1], k[2], v[3]) == sens for k, v in MODULUS_FIT.items()):
            raise ValueError(f"y_mm_units modulus rule: the sensitivity value {sens} Pa is a rule row")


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
    drive_pair_self_test(sc, got)


def drive_pair_self_test(sc: dict, got: dict) -> None:
    """The seed-anchored drive (BATCH 111): at the series' own P* it IS the recipe's R*A; drive_from_pair at that pair IS drive(); the two N rows' R*A print to 0.1; the seed ratio is the measured flux over the recipe's Q0; and the negatives."""
    ymm = {"drive": sc["drive"], "units": sc["units"]}
    if not math.isclose(seed_anchored_ra(7910.0, ymm), got["RA_phys_pa_s_per_m"], rel_tol=1e-12):
        raise ValueError(f"y_mm_units: the seed-anchored R*A at the series' own P* is {seed_anchored_ra(7910.0, ymm)!r}, the recipe's {got['RA_phys_pa_s_per_m']!r}")
    um = {k: got[k] for k in ("length_ratio", "velocity_ratio", "time_ratio", "stress_ratio")}
    u = sc["units"]
    same = drive_from_pair(um, 7910.0, got["RA_phys_pa_s_per_m"], u["rho_sim_kg_m3"], u["D0_sim_m"], u["depth_sim_m"])
    if any(not math.isclose(same[k], got[k], rel_tol=1e-12) for k in ("P_m2_s2", "R_fan", "P_sim_pa", "A_patch_m2")):
        raise ValueError("y_mm_units: drive_from_pair at the series' own pair is not drive()")
    q0 = u["v_bar_sim_m_s"] * u["D0_sim_m"] * u["depth_sim_m"]
    if not math.isclose(5.88449444595212e-13 / q0, SEED_OPEN_FLOW_RATIO, rel_tol=1e-12):
        raise ValueError(f"y_mm_units: SEED_OPEN_FLOW_RATIO {SEED_OPEN_FLOW_RATIO!r} is not the seed's measured inlet flux 5.88449444595212e-13 over Q0 {q0!r}")
    # the operating point is kept: P*' - R*A' v ratio = P* - R*A v ratio, for each admitted P*
    v = u["v_bar_phys_m_s"]
    for p_new, ra_print in ((2533.4, 6912.3), (2759.8, 7567.3)):
        ra = seed_anchored_ra(p_new, ymm)
        if abs(ra - ra_print) > 0.05 or not math.isclose(p_new - ra * v * SEED_OPEN_FLOW_RATIO, 7910.0 - got["RA_phys_pa_s_per_m"] * v * SEED_OPEN_FLOW_RATIO, rel_tol=1e-9):
            raise ValueError(f"y_mm_units: the seed-anchored R*A of P* {p_new} is {ra!r}, the table prints {ra_print} (or the seed's operating point moved)")
    # the negatives: the recipe's own R*A (the 181 Pa form) for a lower P* moves the operating point by about 25 Pa, and a ratio of 1 is the same slip
    recipe_n1 = (2533.4 - 106.0 - 75.0) / v
    if abs(recipe_n1 - seed_anchored_ra(2533.4, ymm)) < 50.0 or abs(2533.4 - recipe_n1 * v * SEED_OPEN_FLOW_RATIO - (7910.0 - got["RA_phys_pa_s_per_m"] * v * SEED_OPEN_FLOW_RATIO)) < 10.0:
        raise ValueError("y_mm_units: the recipe's R*A for a lower P* is not told apart from the seed-anchored one (the self-test cannot fail)")


if __name__ == "__main__":
    self_test()
    print("y_mm_units self-test ok")
