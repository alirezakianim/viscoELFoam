#!/usr/bin/env python3
"""The unit map and the resistive inlet of the ax_ret series, with a ROUND area (design research/designs/2026-11-19-case-ax-retention.md rev. 3 section 5, piece 2). Stdlib only.

REUSED UNCHANGED from scripts/y_gate/y_mm_units.py: `unit_map` and the material half of `derive` (nu, nuPore, Re, t_tr, G0/E1/E2, k, Gc, tau_v, release time) and `child_material` (E1 = 2 G0,
E2 = E1 x the series' E2/E1). `derive` is not factored into a material half and y_mm_units.py is not edited here (every Y child must stay byte-identical), so the material half is obtained by
calling `derive` on the series' own numbers and DISCARDING its five planar-drive outputs (they are deleted from the result, so a planar number cannot reach a caller).
NOT REUSED (silent wrong numbers, design [06m] s12 item 1): y_mm_units.drive (area = D0 x depth), the planar dP_dom 106 Pa and the planar dynamic head 75 Pa.

THE ROUND DRIVE. Sealed (Q = 0) the inlet carries P* whatever R is. Open at the measured flow v_bar, the fanPressure drop R_fan Q takes what is left of P*:
    R* A_in = (P* - dP_dom - dyn_head) / v_bar_phys          [Pa s/m]
    dP_dom  = the open vessel's own drop at v_bar: Poiseuille viscous drop of the parent, of the taper (integral of 8 mu v R0^2 / r^4 dx) and of the daughter, plus the developed-profile
              acceleration 0.5 rho v^2 alpha (1/r1^4 - 1) with alpha = 2 (Poiseuille kinetic-energy factor): the design's "developed limit"
    dyn     = 0.5 rho <u^2> = 0.5 rho (4/3) v^2               (Poiseuille <u^2> = 4/3 v^2; the planar 1.2 is not this)
    R_fan   = (R* A_in) (S_r / U_r) / rho_sim / A_patch        fanPressure's Q is the VOLUME flow through the patch: A_patch is the wedge inlet's own face area R^2 sin(h) cos(h)
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "y_gate"))
import y_mm_units  # noqa: E402

# the design's printed numbers (section 5, probe ce_ax_numbers); (value, relative tolerance)
DESIGN = {
    "length_ratio": (0.019444, 1e-4), "velocity_ratio": (0.029186, 1e-4), "stress_ratio": (8.518e-4, 1e-3), "time_ratio": (0.6662, 1e-4),
    "nu_sim_m2_s": (2.0753e-9, 1e-4), "Re": (282.2, 1e-3), "t_tr_phys_s": (8.721e-3, 1e-3), "t_tr_sim_s": (5.810e-3, 1e-3),
    "nu_pore_sim_m2_s": (7.0262e-10, 1e-4), "k_sim_m2": (1.323e-17, 1e-3), "Gc_sim_j_m2": (9.187e-5, 1e-3),
    "tau_v_written_s": (9.82e-4, 1e-3), "network_release_written_s": (2.20e-4, 1e-3),
    "G0_sim_pa": (24.96, 1e-3), "E1_sim_pa": (49.92, 1e-3), "E2_sim_pa": (29.80, 1e-3),     # the series' own clot: MCA_S29's 29.3 kPa (design s5: "equals MCA_S29's card exactly")
    "A_patch_m2": (3.70715e-11, 1e-5),                                                       # R^2 sin(2.5 deg) cos(2.5 deg)
    "P_sim_pa": (6.7379, 1e-4), "P_m2_s2": (6.4171e-3, 1e-4),
    "dP_dom_phys_pa": (397.3, 1e-3), "dynamic_head_phys_pa": (82.8, 2e-3),                  # 208.4 viscous (59.9 + 6.5 + 142.0) + 188.8 acceleration; 0.5 rho (4/3) v^2
    "RA_phys_pa_s_per_m": (2.1598e4, 1e-4), "R_fan": (1.6195e10, 1e-4),
}
SERIES_DESIGN = {"ax_ret": DESIGN}
# the per-child stiffness rungs the design prints (section 5, sim Pa): G0, E1, E2
CHILD_DESIGN = {18400.0: (15.6736, 31.3472, 18.7182), 25200.0: (21.4660, 42.9320, 25.6358), 29300.0: (24.9585, 49.9170, 29.8067), 36500.0: (31.0916, 62.1832, 37.1313)}
G0_RANGE_PA = (18400.0, 36500.0)           # the parent docket's sourced range (design s5: Boodt Q3 undrained to the draining top); outside is refused, never clamped
DROP_KEYS = ("RA_phys_pa_s_per_m", "P_sim_pa", "P_m2_s2", "R_fan", "A_patch_m2")      # y_mm_units.drive's planar outputs: discarded
SC_UNITS = ("D0_phys_m", "v_bar_phys_m_s", "D0_sim_m", "v_bar_sim_m_s", "rho_phys_kg_m3", "rho_sim_kg_m3", "mu_phys_pa_s")


def a_patch(d0_sim_m: float, wedge_angle_deg: float) -> float:
    """the wedge inlet's own face area (a triangle y = R cos(h), z = +-R sin(h)): R^2 sin(h) cos(h), h = half the wedge angle; NEVER D0 x depth"""
    h = math.radians(wedge_angle_deg / 2.0)
    return (d0_sim_m / 2.0) ** 2 * math.sin(h) * math.cos(h)


def domain_drop_phys(units: dict, geo: dict, n: int = 4000) -> dict:
    """The open vessel's drop at v_bar, physical Pa, from the geometry (D0-relative lengths: parent, cosine taper, daughter) and the blood's mu: three viscous Poiseuille pieces and the
    developed-profile acceleration. The taper integral is composite Simpson over the cosine profile R(s) = R0 - dR (1 - cos(pi s))/2."""
    d0, v, mu, rho = units["D0_phys_m"], units["v_bar_phys_m_s"], units["mu_phys_pa_s"], units["rho_phys_kg_m3"]
    r0, r1 = d0 / 2.0, geo["d1_over_D0"] * d0 / 2.0
    lp, lt, ld = geo["parent_length_D0"] * d0, geo["taper_length_D0"] * d0, geo["daughter_length_D0"] * d0
    k = 8.0 * mu * v * r0 * r0                                           # dp/dx = k / r^4 for the lubrication-limit Poiseuille flow of flux pi r0^2 v
    parent, daughter = k / r0 ** 4 * lp, k / r1 ** 4 * ld
    if n % 2:
        n += 1
    f = lambda s: 1.0 / (r0 - (r0 - r1) * (1.0 - math.cos(math.pi * s)) / 2.0) ** 4
    h = 1.0 / n
    simpson = f(0.0) + f(1.0) + sum((4 if i % 2 else 2) * f(i * h) for i in range(1, n))
    taper = k * lt * simpson * h / 3.0
    accel = 0.5 * rho * v * v * 2.0 * ((r0 / r1) ** 4 - 1.0)             # 0.5 rho v^2 alpha (1/r1^4 - 1) in units of R0, alpha = 2 (design s5: 0.5 rho v^2 (2/r1^4 - 2))
    return {"viscous_parent": parent, "viscous_taper": taper, "viscous_daughter": daughter, "viscous": parent + taper + daughter, "acceleration": accel,
            "total": parent + taper + daughter + accel}


def drive_round(sc_units: dict, p_star_phys_pa: float, geo: dict, wedge_angle_deg: float, um: dict) -> dict:
    """P and R of the inlet fanPressure in kinematic simulation units, over the wedge area. `geo` is the series' ax_gate block (D0-relative lengths); `um` is unit_map's dict."""
    u = sc_units
    dp = domain_drop_phys(u, geo)["total"]
    dyn = 0.5 * u["rho_phys_kg_m3"] * (4.0 / 3.0) * u["v_bar_phys_m_s"] ** 2
    ra = (p_star_phys_pa - dp - dyn) / u["v_bar_phys_m_s"]
    area = a_patch(u["D0_sim_m"], wedge_angle_deg)
    p_sim = p_star_phys_pa * um["stress_ratio"]
    return {"RA_phys_pa_s_per_m": ra, "P_sim_pa": p_sim, "P_m2_s2": p_sim / u["rho_sim_kg_m3"],
            "R_fan": ra * (um["stress_ratio"] / um["velocity_ratio"]) / u["rho_sim_kg_m3"] / area, "A_patch_m2": area,
            "dP_dom_phys_pa": dp, "dynamic_head_phys_pa": dyn}


def derive(sc: dict, geo: dict, wedge_angle_deg: float) -> dict:
    """Every derived number of the series from its `ax` block `sc` (units, drive.P_star_phys_pa, material_phys) and the `ax_gate` geometry. The material half is y_mm_units.derive's, unchanged;
    its five planar-drive outputs are deleted before the round ones are added."""
    u = sc["units"]
    extra = sorted(k for k in u if not k.startswith("_") and k not in SC_UNITS)
    if extra or any(k not in u for k in SC_UNITS):
        raise ValueError(f"ax.units holds {sorted(k for k in u if not k.startswith('_'))}, it must hold exactly {list(SC_UNITS)} (a depth is a planar number: the wedge has none)")
    if set(k for k in sc["drive"] if not k.startswith("_")) != {"P_star_phys_pa"}:
        raise ValueError("ax.drive holds P_star_phys_pa alone: the domain drop and the dynamic head are DERIVED from the geometry here (the planar 106 Pa and 75 Pa are refused)")
    planar = {"units": dict(u, depth_sim_m=1.0), "drive": {"P_star_phys_pa": sc["drive"]["P_star_phys_pa"], "dP_dom_phys_pa": 0.0, "dynamic_head_phys_pa": 0.0},
              "material_phys": sc["material_phys"]}
    out = y_mm_units.derive(planar)
    for k in DROP_KEYS:
        del out[k]
    if not math.isclose(u["D0_sim_m"], geo["D0_m"], rel_tol=1e-12):
        raise ValueError(f"ax.units.D0_sim_m {u['D0_sim_m']!r} != ax_gate.D0_m {geo['D0_m']!r}: one vessel, one D0")
    out.update(drive_round(u, sc["drive"]["P_star_phys_pa"], geo, wedge_angle_deg, y_mm_units.unit_map(u["D0_phys_m"], u["v_bar_phys_m_s"], u["D0_sim_m"], u["v_bar_sim_m_s"],
                                                                                              u["rho_phys_kg_m3"], u["rho_sim_kg_m3"])))
    return out


def child_material(d: dict, material_phys: dict, g0_phys: float) -> dict:
    """The stiffness of a child that names its own G0_phys_pa (case units): y_mm_units.child_material's rule, with the sourced range enforced (a value outside is refused, never clamped)."""
    if isinstance(g0_phys, bool) or not isinstance(g0_phys, (int, float)) or not G0_RANGE_PA[0] - 1e-9 <= g0_phys <= G0_RANGE_PA[1] + 1e-9:
        raise ValueError(f"G0_phys_pa {g0_phys!r} must lie in {G0_RANGE_PA} Pa (the sourced range: Boodt Q3 undrained to the draining top)")
    return y_mm_units.child_material(d, material_phys, g0_phys)


def check_design(got: dict, design: dict = DESIGN) -> None:
    y_mm_units.check_design(got, design)


def _test_block() -> tuple:
    sc = {"units": {"D0_phys_m": 3e-3, "v_bar_phys_m_s": 0.344, "D0_sim_m": 5.8333333333333326e-05, "v_bar_sim_m_s": 1.004e-2, "rho_phys_kg_m3": 1050.0, "rho_sim_kg_m3": 1050.0,
                  "mu_phys_pa_s": 3.84e-3},
          "drive": {"P_star_phys_pa": 7910.0},
          "material_phys": {"G0_phys_pa": 29300.0, "E1_phys_pa": 58600.0, "E2_phys_pa": 34991.6091954023, "k_phys_m2": 3.5e-14, "Gc_phys_j_m2": 5.547,
                            "tau_v_phys_s": 1.474e-3, "network_release_phys_s": 3.3e-4, "mu_pore_phys_pa_s": 1.30e-3}}
    geo = {"D0_m": 5.8333333333333326e-05, "d1_over_D0": 0.7937, "parent_length_D0": 4.25, "taper_length_D0": 0.28064, "daughter_length_D0": 4.0}
    return sc, geo, 5.0


def self_test() -> None:
    """The formula against the design's own printed numbers on the design's own inputs (a fixed block, independent of the controls), the four per-child rungs, and the negatives, each of which
    must change a pinned number beyond its tolerance."""
    sc, geo, wedge = _test_block()
    got = derive(sc, geo, wedge)
    check_design(got)
    dd = domain_drop_phys(sc["units"], geo)
    for k, want, tol in (("viscous_parent", 59.9, 2e-3), ("viscous_taper", 6.5, 1e-2), ("viscous_daughter", 142.0, 2e-3), ("viscous", 208.4, 2e-3), ("acceleration", 188.8, 2e-3)):
        if not math.isclose(dd[k], want, rel_tol=tol):
            raise ValueError(f"ax_units: the {k} drop derives to {dd[k]!r}, the design prints {want!r} (s5)")
    # an independent route to R_fan: the open flow through A_patch loses (R* A) v of P* in the inlet
    q_open = sc["units"]["v_bar_sim_m_s"] * got["A_patch_m2"]
    if not math.isclose(got["R_fan"] * q_open, (7910.0 - got["dP_dom_phys_pa"] - got["dynamic_head_phys_pa"]) * got["stress_ratio"] / 1050.0, rel_tol=1e-12):
        raise ValueError("ax_units: R_fan x Q_open is not the (P* - dP_dom - dyn) share of P")
    # the per-child rungs (design s5 printed sim Pa)
    for g0, want in CHILD_DESIGN.items():
        m = child_material(got, sc["material_phys"], g0)
        for k, w in zip(("G0_sim_pa", "E1_sim_pa", "E2_sim_pa"), want):
            if not math.isclose(m[k], w, rel_tol=2e-4):
                raise ValueError(f"ax_units: G0 {g0} Pa gives {k} {m[k]!r}, the design prints {w!r}")
    # the series' own clot equals the rung 29.3 (the design: MCA_S29's card exactly) and the Y derivation of the same inputs
    if not (math.isclose(got["G0_sim_pa"], child_material(got, sc["material_phys"], 29300.0)["G0_sim_pa"], rel_tol=1e-12)
            and math.isclose(got["E2_sim_pa"], child_material(got, sc["material_phys"], 29300.0)["E2_sim_pa"], rel_tol=1e-12)):
        raise ValueError("ax_units: the series' own material differs from its 29.3 kPa rung")
    # the negatives: each must be refused by the pins (check_design) or by the range
    # negatives that go through derive(): a changed input must move a pinned number
    for label, mutate in (("rho_sim 1000", lambda g, s, w: s["units"].__setitem__("rho_sim_kg_m3", 1000.0)),
                          ("v_bar_sim 1.0e-2", lambda g, s, w: s["units"].__setitem__("v_bar_sim_m_s", 1.0e-2)),
                          ("pore viscosity = the blood's 3.84e-3 (S33 F4)", lambda g, s, w: s["material_phys"].__setitem__("mu_pore_phys_pa_s", 3.84e-3)),
                          ("an ax_gate narrowing of 0.75 D0 (the drop and the pins move)", lambda g, s, w: g.__setitem__("d1_over_D0", 0.75))):
        s2, g2 = {k: dict(v) for k, v in sc.items()}, dict(geo)
        mutate(g2, s2, wedge)
        try:
            check_design(derive(s2, g2, wedge))
        except ValueError:
            continue
        raise ValueError(f"ax_units: the negative {label!r} was not refused (the self-test cannot fail)")
    # the planar drive (y_mm_units.drive, area D0 x 1 um) on the round drop and head: R_fan 1.5735x low
    um = y_mm_units.unit_map(sc["units"]["D0_phys_m"], sc["units"]["v_bar_phys_m_s"], sc["units"]["D0_sim_m"], sc["units"]["v_bar_sim_m_s"], 1050.0, 1050.0)
    pl = y_mm_units.drive(um, 7910.0, got["dP_dom_phys_pa"], got["dynamic_head_phys_pa"], 0.344, 1050.0, sc["units"]["D0_sim_m"], 1e-6)
    if not math.isclose(got["R_fan"] / pl["R_fan"], 1.5735, rel_tol=1e-3):
        raise ValueError(f"ax_units: the planar area changes R_fan by {got['R_fan'] / pl['R_fan']!r}, the design says 1.5735")
    for label, bad in (("the planar area in the drive (R_fan 1.5735x low)", dict(got, R_fan=pl["R_fan"], A_patch_m2=pl["A_patch_m2"])),
                       ("a 29.3 kPa material on a child that names 25.2", dict(got, G0_sim_pa=child_material(got, sc["material_phys"], 25200.0)["G0_sim_pa"]))):
        try:
            check_design(bad)
        except ValueError:
            continue
        raise ValueError(f"ax_units: the negative {label!r} was not refused (the self-test cannot fail)")
    for label, mutate in (("planar dP_dom 106 Pa", lambda b: b.__setitem__("dP_dom_phys_pa", 106.0)), ("planar dynamic head 75 Pa", lambda b: b.__setitem__("dynamic_head_phys_pa", 75.0))):
        bad = dict(got)
        mutate(bad)
        try:
            check_design(bad)
        except ValueError:
            continue
        raise ValueError(f"ax_units: the negative {label!r} was not refused (the self-test cannot fail)")
    for label, g0 in (("G0 17.9 kPa (below the range)", 17900.0), ("G0 37.0 kPa (above the range)", 37000.0)):
        try:
            child_material(got, sc["material_phys"], g0)
        except ValueError:
            continue
        raise ValueError(f"ax_units: the negative {label!r} was not refused")
    for label, mutate in (("a planar depth key in ax.units", lambda s: s["units"].__setitem__("depth_sim_m", 1e-6)),
                          ("the planar drive keys in ax.drive", lambda s: s["drive"].update({"dP_dom_phys_pa": 106.0, "dynamic_head_phys_pa": 75.0}))):
        s2 = {k: dict(v) for k, v in sc.items()}
        mutate(s2)
        try:
            derive(s2, geo, wedge)
        except ValueError:
            continue
        raise ValueError(f"ax_units: the negative {label!r} was not refused")


if __name__ == "__main__":
    self_test()
    print("ax_units self-test OK")
