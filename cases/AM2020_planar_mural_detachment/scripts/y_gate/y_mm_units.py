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


if __name__ == "__main__":
    self_test()
    print("y_mm_units self-test ok")
