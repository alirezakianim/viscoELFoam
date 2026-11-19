#!/usr/bin/env python3
"""check_y_mm_scoring: the scoring side of case Y_MM, on fixtures (design research/designs/2026-11-09-case-y-mm-clot.md section 4 and section 5 item 2a; docket 12-case-engineer.md).
Run with a numpy python (assess_case's s19 reader imports free_shell_timeseries):   ~/.local/graphify-venv/bin/python -B scripts/check_y_mm_scoring.py

  1. y_gate/y_mm_gates.py --self-test   every gate on a good fixture and on each mutated one (G1-G5, the MM_LT verdicts and the FAIL list)
  2. assess_case.s19_report             a fanPressure inlet: refused without a card (g4 False, source error names the refusal), Q0 = the card's with one, a fixedValue inlet unchanged
  3. assess_case.assess_child           a y_mm MM_STEADY and MM_GATE case on disk (postProcessing + 0/p + log): the per-child route, then the card-scored gates, G4 failing on a 1e-6 m depth error
(the other two readers, free_shell_timeseries.drive_of and s262_wideclot_compare.dry_checks, are shown on a fanPressure fixture in their own --self-test.)"""
from __future__ import annotations

import importlib.util
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases/AM2020_planar_mural_detachment"
sys.path.insert(0, str(CASE / "scripts"))
sys.path.insert(0, str(CASE / "scripts/y_gate"))
import y_mm  # noqa: E402
import y_mm_gates as G  # noqa: E402

spec_ = importlib.util.spec_from_file_location("assess_case", CASE / "scripts/assess_case.py")
A = importlib.util.module_from_spec(spec_)
spec_.loader.exec_module(A)

FAILS = []


def check(cond, what):
    print(("ok   " if cond else "FAIL ") + what)
    if not cond:
        FAILS.append(what)


def write_dat(case: Path, name: str, column: str, rows) -> None:
    d = case / "postProcessing" / name / "0"
    d.mkdir(parents=True, exist_ok=True)
    (d / "surfaceFieldValue.dat").write_text(f"# Surface field value\n# Time\t{column}\n" + "".join(f"{t!r}\t{v!r}\n" for t, v in rows))


T = G.PINS["t_tr_sim_s"]
Q0, P, R = 5.86e-13, 6.4171e-3, 1.0706e10
D0, DEPTH = 5.8333333333333326e-05, 1e-6


def gate_case(root: Path, name: str, r_written=R, depth=DEPTH) -> Path:
    """a MM_GATE case: 2.5 t_tr of rows at T/150, Q constant, p_in and U2 from the identity with the lag-free flow (so any row offset reproduces it); 0/p carries R as written"""
    case = root / name
    (case / "0").mkdir(parents=True)
    (case / "0" / "p").write_text(G._p_text(P, r_written))
    ts = [k * T / 150 for k in range(1, 376)]
    u2 = (1.0e-2 * 1.5) ** 2
    write_dat(case, "inletFlux", "orientedSum(phi)", [(t, -Q0) for t in ts])
    write_dat(case, "outletFlux1", "orientedSum(phi)", [(t, 0.5 * Q0) for t in ts])
    write_dat(case, "outletFlux2", "orientedSum(phi)", [(t, 0.5 * Q0) for t in ts])
    write_dat(case, "inletP", "areaAverage(p)", [(t, P - R * Q0 - 0.5 * u2) for t in ts])
    write_dat(case, "outletP", "areaAverage(p)", [(t, 0.0) for t in ts])
    write_dat(case, "inletU2", "areaAverage(magSqrU)", [(t, u2) for t in ts])
    (case / "run-exit-code.txt").write_text("0\n")
    (case / "log.phaseClotAxisymmetricFluid").write_text("".join(f"Time = {t!r}\n" for t in ts) + "End\n")
    return case


P_IN_STEADY = 8.6e-5          # ~ dP_dom (sim units) of a steady with a velocity inlet: p_in is what G1 reads (Amendment 3 item 2)


def steady_case(root: Path, name: str, p_of, res_of, split_of=lambda k: 1.0) -> Path:
    """a MM_STEADY case (Amendment 3: U fixedValue (v_bar 0 0), p zeroGradient inlet): Q_inlet is v_bar A by construction; G1 reads p_in (p_of(k) x P_IN_STEADY) and the split q_d1/q_in (0.5 x split_of(k))"""
    case = root / name
    (case / "0").mkdir(parents=True)
    (case / "0" / "p").write_text("internalField uniform 0;\nboundaryField\n{\n    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n}\n")
    its = list(range(1, 401))
    write_dat(case, "inletFlux", "orientedSum(phi)", [(float(k), -Q0) for k in its])
    write_dat(case, "outletFlux1", "orientedSum(phi)", [(float(k), 0.5 * Q0 * split_of(k)) for k in its])
    write_dat(case, "inletP", "areaAverage(p)", [(float(k), P_IN_STEADY * p_of(k)) for k in its])
    write_dat(case, "outletP", "areaAverage(p)", [(float(k), 0.0) for k in its])
    (case / "run-exit-code.txt").write_text("0\n")
    (case / "log.foamRun").write_text("".join(f"Time = {k}\n\nsmoothSolver:  Solving for Ux, Initial residual = {res_of(k)!r}, Final residual = 1e-9, No Iterations 1\n"
                                              f"smoothSolver:  Solving for Uy, Initial residual = {res_of(k)!r}, Final residual = 1e-9, No Iterations 1\n"
                                              f"GAMG:  Solving for p, Initial residual = {res_of(k)!r}, Final residual = 1e-9, No Iterations 1\n\n" for k in its) + "End\n")
    return case


def child_spec(cid, role, end):
    return {"child_id": cid, "series": "y_mm", "mm_role": role, **({"end_time_s": end} if end is not None else {})}


def main() -> int:
    # 1. the gates' own self-test
    rc = subprocess.run([sys.executable, "-B", str(CASE / "scripts/y_gate/y_mm_gates.py"), "--self-test"], capture_output=True, text=True)
    check(rc.returncode == 0 and "PASS" in rc.stdout.splitlines()[-1], f"y_mm_gates --self-test exits 0 ({rc.stdout.count('ok   ')} checks ok)")
    # 1b. S33 fix round 16: the plug_speed_ratio line of the y_mca card's MM_LT verdict, on both sides of its 1.05 pin (a pin of 1.5 or of 1.04 fails here)
    plug = lambda x: [f for f in G.lt_verdict(G._mca_card(), {"plug_speed_ratio": x}, "")["fails"] if f.startswith("plug_speed_ratio")]
    check(plug(1.049) == [] and len(plug(1.051)) == 1 and "> 1.05" in plug(1.051)[0] and len(plug(math.nan)) == 1 and plug(None) == [],
          f"lt_verdict (y_mca card): plug_speed_ratio 1.049 passes, 1.051 FAILS ({plug(1.051)}), NaN FAILS, None is not judged")
    # 2. s19_report on a fanPressure inlet
    s19 = {"s19": {"momentumPressureCoupling": "blockCoupled", "networkViscosity": "none"}}
    with tempfile.TemporaryDirectory() as tmp:
        fan = Path(tmp) / "fan"
        (fan / "0").mkdir(parents=True)
        (fan / "0" / "p").write_text(G._p_text(P, R))
        r = A.s19_report("", s19, fan)
        check(r["g4"] is False and r["q0"] is None and "Refused" in r.get("g4_source_error", ""), f"s19_report: a fanPressure inlet without a card is refused (g4 {r['g4']!r}, {r.get('g4_source_error', '')[:70]})")
        card = {"drive": {"inlet": "fanPressure", "P_m2_s2": P, "R_fan_s_per_m3": R, "Q0_m3_s": -Q0, "p_in_m2_s2": 6.35e-3, "t_tr_sim_s": T}}
        r = A.s19_report("", s19, fan, card)
        check(r["q0"] == Q0, f"s19_report: with a filled card Q0 is the card's {r['q0']!r} (the fixedValue formula gives {4.7249e-13 * P / 0.334326:.3g})")
        card["drive"]["Q0_m3_s"] = None
        check(A.s19_report("", s19, fan, card)["g4"] is False, "s19_report: an unfilled card (Q0 null) is refused")
        fixed = Path(tmp) / "fixed"
        (fixed / "0").mkdir(parents=True)
        (fixed / "0" / "p").write_text("boundaryField { inlet { type fixedValue; value uniform 0.0737066; } }")
        r = A.s19_report("", s19, fixed)
        if importlib.util.find_spec("numpy") is None:
            check(False, "s19_report: the fixedValue regression needs numpy (free_shell_timeseries); run this under PY_NUMPY, a skip under a PASS is the defect")
        else:
            check(r["q0"] is not None and math.isclose(r["q0"], 1.0417e-13, rel_tol=1e-4) and r["g4"] is None, f"s19_report: a fixedValue inlet is unchanged (q0 {r['q0']!r}, g4 {r['g4']!r})")
        # 3. the per-child route
        root = Path(tmp)
        st = steady_case(root, "steady", lambda k: 1 + 1e-10 * math.exp(-k / 30), lambda k: 1e-8)
        c = A.assess_child(st, child_spec("MM_STEADY", "steady", None), {})
        check(c["y_mm_verdict"] == "PASS" and c["completed"] and c["y_mm"]["gates"]["G1"]["verdict"] == "PASS", f"assess_child: a converged MM_STEADY is PASS and complete ({c['y_mm_verdict']})")
        st2 = steady_case(root, "steady_drift", lambda k: 1 + 4e-7 * k, lambda k: 5e-5)
        c2 = A.assess_child(st2, child_spec("MM_STEADY", "steady", None), {})
        check(c2["y_mm_verdict"] == "FAIL", f"assess_child: MM_STEADY with p_in drifting 4e-5 per 100 iterations on a 5e-5 residual plateau is FAIL ({c2['y_mm']['gates']['G1']['why']})")
        st4 = steady_case(root, "steady_split", lambda k: 1 + 1e-10 * math.exp(-k / 30), lambda k: 5e-5, split_of=lambda k: 1 + 1e-6 * k)
        c4 = A.assess_child(st4, child_spec("MM_STEADY", "steady", None), {})
        check(c4["y_mm_verdict"] == "FAIL" and "split" in c4["y_mm"]["gates"]["G1"]["why"], f"assess_child: MM_STEADY with a constant p_in and the split drifting 1e-4 per 100 iterations is FAIL ({c4['y_mm']['gates']['G1']['why']})")
        st3 = steady_case(root, "steady_res", lambda k: 1 + 1e-10 * math.exp(-k / 30), lambda k: 4e-4)
        check(A.assess_child(st3, child_spec("MM_STEADY", "steady", None), {})["y_mm_verdict"] == "FAIL", "assess_child: MM_STEADY with residuals plateaued at 4e-4 is FAIL")
        gc = gate_case(root, "gate")
        end = 375 * T / 150
        c = A.assess_child(gc, child_spec("MM_GATE", "gate", end), {})
        gs = c["y_mm"]["gates"]
        check(gs["G2"]["verdict"] == "PASS" and gs["G4"]["verdict"] == "INCOMPLETE" and c["y_mm_verdict"] == "INCOMPLETE",
              f"assess_child: MM_GATE on Colab (no card): G2 PASS, G4 INCOMPLETE (no row offset), the child INCOMPLETE ({c['y_mm_verdict']})")
        check(math.isclose(c["y_mm"]["q0_last_m3_s"], -Q0), "assess_child: the child reports its last Q_inlet, the number the card takes as Q0")
        full = {"drive": {"inlet": "fanPressure", "P_m2_s2": P, "R_fan_s_per_m3": R, "Q0_m3_s": -Q0, "p_in_m2_s2": P - R * Q0 - 0.5 * (1.5e-2) ** 2, "t_tr_sim_s": T, "g4_row_offset": 1},
                "geometry": {"A_in_m2": D0 * DEPTH}}
        res = G.assess_dir(gc, "gate", full, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2 + 1e-5 * P, steady_q=-Q0)
        check(res["verdict"] == "PASS" and all(g["verdict"] == "PASS" for g in res["gates"].values()), f"assess_dir: MM_GATE with the card scores G2-G5 PASS ({ {k: v['verdict'] for k, v in res['gates'].items()} })")
        # G4 on a 1e-6 m depth error: R written for a depth of 2e-6 m (= DEPTH + 1e-6) while the flow follows the true R
        r_bad = R * DEPTH / (DEPTH + 1e-6)
        gb = gate_case(root, "gate_depth", r_written=r_bad)
        res = G.assess_dir(gb, "gate", full, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2, steady_q=-Q0)
        check(res["gates"]["G4"]["verdict"] == "FAIL" and res["gates"]["G4"]["err_max"] > 0.1, f"G4 on a 1e-6 m depth error in R: FAIL (err {res['gates']['G4']['err_max']:.3g} of P, limit 1e-6)")
        res = G.assess_dir(gc, "gate", {**full, "geometry": {"A_in_m2": D0 * (DEPTH + 1e-6)}}, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2, steady_q=-Q0)
        check(res["gates"]["G5"]["verdict"] == "FAIL", f"G5 on a 1e-6 m depth error in the inlet area: FAIL ({res['gates']['G5']['why']})")
        res = G.assess_dir(gc, "gate", full, steady_dp=1.5 * (P - R * Q0), steady_q=-Q0)
        check(res["gates"]["G3"]["verdict"] == "FAIL" and res["verdict"] == "FAIL", "G3 against a MM_STEADY dP_dom 50% off: FAIL")
        res = G.assess_dir(gc, "gate", full, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2)
        check(res["gates"]["G3"]["verdict"] == "INCOMPLETE" and res["verdict"] == "INCOMPLETE", "G3 without MM_STEADY's Q_inlet: INCOMPLETE (matched flow cannot be judged; r is never assumed 1)")
        # matched flow end to end: MM_STEADY at 1% less flow than the gate (r = 1.0101) with its dP 1.0201 times lower than the gate's: PASS; the same dP at equal flow (2.01% apart) FAILS
        dpg = P - R * Q0 - 0.5 * (1.5e-2) ** 2
        res = G.assess_dir(gc, "gate", full, steady_dp=dpg / 1.0201, steady_q=-Q0 / 1.0101)
        check(res["gates"]["G3"]["verdict"] == "PASS", f"G3 at matched flow end to end (r {res['gates']['G3']['r_flow']:.5g}, ratio {res['gates']['G3']['ratio']:.5g}): PASS")
        res = G.assess_dir(gc, "gate", full, steady_dp=dpg / 1.0201, steady_q=-Q0)
        check(res["gates"]["G3"]["verdict"] == "FAIL", "G3 at equal flow with the dP 2.01% apart: FAIL")
        # the steady's G1 report carries the two numbers G3 needs (dP_dom and the last Q_inlet), and main() passes both
        g1r = G.assess_dir(st, "steady")["gates"]["G1"]
        check(math.isclose(g1r["dp_dom"], P_IN_STEADY) and math.isclose(g1r["q_in_last"], -Q0), "assess_dir steady: G1 carries dp_dom and q_in_last for G3")
    tpl = json.loads((ROOT / "research/investigations/20261109-1436-case-y-mm-clot/ymm_card.template.json").read_text())
    G.load_card(tpl)
    check(tpl["drive"]["Q0_m3_s"] is None and tpl["drive"]["p_in_m2_s2"] is None and tpl["drive"]["g4_row_offset"] is None, "scorer card template: Q0, p_in and the row offset are unfilled")
    try:
        G.fan_drive(tpl, G._p_text(tpl["drive"]["P_m2_s2"], tpl["drive"]["R_fan_s_per_m3"]))
        check(False, "scorer card template: refused by fan_drive until filled")
    except G.Refused:
        check(True, "scorer card template: refused by fan_drive until filled")
    print("check_y_mm_scoring:", "PASS" if not FAILS else f"FAIL ({len(FAILS)})")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
