#!/usr/bin/env python3
"""check_y_mm_scoring: the scoring side of case Y_MM, on fixtures (design research/designs/2026-11-09-case-y-mm-clot.md section 4 and section 5 item 2a; docket 12-case-engineer.md).
Run with a numpy python (assess_case's s19 reader imports free_shell_timeseries):   ~/.local/graphify-venv/bin/python -B scripts/check_y_mm_scoring.py

  1. y_gate/y_mm_gates.py --self-test   every gate on a good fixture and on each mutated one (G1-G5, the lt verdicts and the FAIL list)
  2. assess_case.s19_report             a fanPressure inlet: refused without a card (g4 False, source error names the refusal), Q0 = the card's with one, a fixedValue inlet unchanged
  3. assess_case.assess_child           a y_mm MCA_STEADY and MCA_GATE case on disk (postProcessing + 0/p + log): the per-child route, then the card-scored gates, G4 failing on a 1e-6 m depth error
  4. (main, last) OI-144: the step-stop rule.
  5. D6 gates, the two plants the retired probe check held (docket 20261119-1256 D6): G-S34-HC (assess_case.s34_report, the choice-B Hc count) and G-S34-hull on the Y path (s262_child, reached by every
     active child: y_mm_child and ax_child both call it). Each gate is switched off in a scratch copy of assess_case.py and the plants must then FAIL (d6_mutants).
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
    """a MCA_GATE case: 2.5 t_tr of rows at T/150, Q constant, p_in and U2 from the identity with the lag-free flow (so any row offset reproduces it); 0/p carries R as written"""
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
    """a MCA_STEADY case (Amendment 3: U fixedValue (v_bar 0 0), p zeroGradient inlet): Q_inlet is v_bar A by construction; G1 reads p_in (p_of(k) x P_IN_STEADY) and the split q_d1/q_in (0.5 x split_of(k))"""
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


def yb(c):
    """the Y block of an assess_child result: the one dict whose `<name>_verdict` sits beside it (the block's key is the scorer's, not this script's); two candidates raise, so a second block can never be picked by dict order"""
    cands = [k[:-len("_verdict")] for k in c if k.endswith("_verdict") and isinstance(c.get(k[:-len("_verdict")]), dict)]
    if len(cands) != 1:
        raise ValueError(f"yb: exactly one <name>/<name>_verdict block is expected in the result, found {cands}")
    return c[cands[0]]


def child_spec(cid, role, end):
    return {"child_id": cid, "series": "y_mca", "mm_role": role, **({"end_time_s": end} if end is not None else {})}


# ---- 5. the D6 gates (G-S34-HC, G-S34-hull) on the Y path -------------------------------------------------------------------------------------------------------------------------
CFG_PRE36 = "PHASE_CLOT_S34_CONFIG damageThresholdStretch=1.55 damageThresholdEnergy=0.34641129032258083 damageThresholdLaw=shipped\n"
CFG = CFG_PRE36.replace("\n", " damageLaplacian=GaussLinearUncorrected\n")      # an S36 build, which the shipped solver prints unconditionally (phaseClotAxisymmetricFluid.C PHASE_CLOT_S34_CONFIG): G-S34-HC gated
PROPS = "networkCriticalStretch 1.55;\n"


def hc_line(cells=30, above=0, excess=-2.1e-4, tol=1e-12, t=1e-6, gtol=2.0e-15, src=0.0):
    return (f"PHASE_CLOT_S34_HC_DG time={t:g} hcZeroCells={cells} hcZeroDgAbove={above} hcZeroDgMaxExcess={float(excess):g} dgTolerance={tol:g}"
            f" hcGateTolerance={float(gtol):g} hcZeroSourceMax={float(src):g}\n")


def dt_lines(n):
    return "".join(f"PHASE_CLOT_DT step={i} time={i * 1e-6:g} deltaT=1e-06\n" for i in range(1, n + 1))


def fct(h):
    return f"PHASE_CLOT_CONTENT_FCT time=1e-06 activeFaces=10 lambdaFluxMean=0.9 negAfter=0 zeroFluxRule=exactZero refHullOut={h}\n"


def d6_cases(mod, role="lt", cid="MCA_X"):
    """[(label, ok)]: every D6 plant on `mod` (assess_case, or a scratch copy of it with one gate switched off)."""
    R = []

    def add(label, ok):
        R.append((label, bool(ok)))

    def s34(log):
        with tempfile.TemporaryDirectory() as td:
            case = Path(td)
            (case / "constant").mkdir()
            (case / "constant" / "phaseClotProperties").write_text(PROPS)
            return mod.s34_report(log, case)

    def y_child(log, r=role):
        with tempfile.TemporaryDirectory() as td:
            case = Path(td) / cid
            (case / "constant").mkdir(parents=True)
            (case / "constant" / "phaseClotProperties").write_text(PROPS)
            (case / "log.phaseClotAxisymmetricFluid").write_text("Time = 1e-06\n" + log + "Time = 2e-06\nExecutionTime = 1 s\nEnd\n")
            (case / "run-exit-code.txt").write_text("0\n")
            return mod.assess_child(case, {"child_id": cid, "series": "y_mca", "mm_role": r, "end_time_s": 2e-06}, {})
    good = s34(CFG + dt_lines(3) + hc_line(t=1e-6) + hc_line(t=2e-6) + hc_line(t=3e-6))
    add("G-S34-HC: 3 steps, 3 lines, count 0 on every line: ok, the report carries lines and cells", good["ok"] is True and good["hc"]["lines"] == 3 and good["hc"]["hc_zero_cells_max"] == 30 and good["hc"]["vacuous"] is False)
    bad = s34(CFG + dt_lines(3) + hc_line() + hc_line(above=2, excess=5.6e-2) + hc_line())
    add("G-S34-HC: a count of 2 on one line fails with reason G-S34-HC and the planted excess 5.6e-2", bad["ok"] is False and bad["hc"]["lines_above"] == 1 and "G-S34-HC" in bad["reason"] and "5.600e-02" in bad["reason"])
    nol = s34(CFG + dt_lines(3))
    add("G-S34-HC: an S36 log without any PHASE_CLOT_S34_HC_DG line fails (not measured)", nol["ok"] is False and "G-S34-HC" in (nol["reason"] or ""))
    add("G-S34-HC: 1 line for 3 records fails (one step may be cut, two may not)", s34(CFG + dt_lines(3) + hc_line())["ok"] is False)
    src = s34(CFG + hc_line(src=2.5e-19))
    add("G-S34-HC: hcZeroSourceMax 2.5e-19 (a source where Hc = 0) fails with reason G-S34-HC", src["ok"] is False and src["hc"]["source_lines"] == 1 and "G-S34-HC" in src["reason"])
    pre = s34(CFG_PRE36 + dt_lines(3) + hc_line().split(" hcGateTolerance=")[0] + "\n")
    pre2 = s34(CFG_PRE36 + dt_lines(3) + (hc_line(above=2, excess=5.6e-2).split(" hcGateTolerance=")[0] + "\n") * 2)
    add("G-S34-HC (D2): a pre-S36 log (no damageLaplacian) with a count of 2 is REPORTED, not gated: ok True, hc gated False, no G-S34-HC reason", pre["ok"] is True and pre2["ok"] is True and pre2["hc"]["gated"] is False and pre2["hc"]["ok"] is False and pre2["reason"] is None)
    ylog = lambda hc, h: CFG + dt_lines(1) + hc + fct(h)
    yg = y_child(ylog(hc_line(), 0))
    add("Y path (assess_child -> y_mm_child -> s262_child): a good log (Hc count 0, refHullOut 0) is admissible", yg["completed"] is True and yg["admissible"] is True and yg["s34"]["ok"] is True and yg["s34_hull_ok"] is True)
    yh = y_child(ylog(hc_line(above=2, excess=5.6e-2), 0))
    add("Y path: an Hc count of 2 is inadmissible with reason G-S34-HC", yh["admissible"] is False and "G-S34-HC" in str(yh["bounds_reason"]))
    add("Y path: a log without the HC line is inadmissible with reason G-S34-HC", y_child(ylog("", 0))["admissible"] is False and "G-S34-HC" in str(y_child(ylog("", 0))["bounds_reason"]))
    yhull = y_child(ylog(hc_line(), 3))
    add("Y path: refHullOut 3 on an FCT line is inadmissible with reason G-S34-hull", yhull["admissible"] is False and yhull["s34_hull_ok"] is False and str(yhull["bounds_reason"]).startswith("G-S34-hull"))
    yhull1 = y_child(ylog(hc_line(), -1))
    add("Y path: refHullOut -1 (not measured) is not a pass", yhull1["admissible"] is False and yhull1["s34_hull_ok"] is False)
    ypre = y_child(dt_lines(1) + fct(0).replace(" refHullOut=0", ""))
    add("Y path: a pre-S34 log (no refHullOut) is not gated by the hull (N/A)", ypre["s34_hull_ok"] is True and ypre["admissible"] is True)
    ygate = y_child(ylog(hc_line(), 3), "gate")
    add("Y path, role gate (MCA_GATE's): refHullOut 3 is inadmissible with reason G-S34-hull", ygate["admissible"] is False and str(ygate["bounds_reason"]).startswith("G-S34-hull"))
    # S43 (design 2026-11-30-S43 section 9, V6): the threshold reader branches on damageDriver (absent = today's driver)
    ys43 = y_child(CFG.replace("\n", " damageDriver=tensileStress damageCriticalStress=1.4483870967741935\n") + dt_lines(1) + hc_line() + fct(0))
    add("Y path: an S43 log (damageDriver=tensileStress) carrying today's w_c 0.346411 is inadmissible with reason G-S34-WC",
        ys43["admissible"] is False and "G-S34-WC" in str(ys43["bounds_reason"]))
    ykey = y_child(CFG.replace("0.34641129032258083", "0.70125") + dt_lines(1) + hc_line() + fct(0))
    add("Y path: a log WITHOUT damageDriver carrying S43's wT 0.70125 is inadmissible with reason G-S34-WC (absent = today's driver)",
        ykey["admissible"] is False and "G-S34-WC" in str(ykey["bounds_reason"]))
    h = mod.s34_hull_gate(mod.s10_report(fct(2), None))
    add("s34_hull_gate: refHullOut 2 -> (False, reason G-S34-hull); 0 -> (True, None)", h[0] is False and h[1].startswith("G-S34-hull") and mod.s34_hull_gate(mod.s10_report(fct(0), None)) == (True, None))
    return R


D6_MUTANTS = (
    ("HC: the count not gated", 'above_lines else None)\n    out["hc"]', 'False else None)\n    out["hc"]'),
    ("HC: one line is enough (the per-step count dropped)", "if len(hc) < n_dt - 1", "if False"),
    ("HC: the gate left out of ok", 'out["ok"] = why_wc is None and why_t is None and hc_gated_why is None', 'out["ok"] = why_wc is None and why_t is None'),
    ("HC: hcZeroSourceMax not gated", "if source_lines\n", "if False\n"),
    ("HC: a missing line read as a pass", '"no PHASE_CLOT_S34_HC_DG line on an S34 log (the instrument is not in the build, or not printed: not measured)" if not hc', "None if not hc"),
    ("HC: every log gated (D2 ignored)", "hc_gated_why = why_hc if s36 else None", "hc_gated_why = why_hc"),
    ("HC: no log gated", "hc_gated_why = why_hc if s36 else None", "hc_gated_why = None"),
    ("hull: the helper always ok", 'ok = s10["s34_hull_ok"] is not False', "ok = True"),
    ("hull: left out of the Y path's admissible", 'completed_s34 = completed and s34["ok"] is not False and s34h_ok', 'completed_s34 = completed and s34["ok"] is not False'),
    ("hull: the Y path's reason dropped", '"bounds_reason": reason or s34["reason"] or s34h_reason,', '"bounds_reason": reason or s34["reason"],'),
)


def d6_mutants():
    """Each D6 gate switched off in a scratch copy of assess_case.py: d6_cases must then fail (a plant that passes the mutant plants nothing)."""
    text = (CASE / "scripts/assess_case.py").read_text()
    for label, old, new in D6_MUTANTS:
        check(text.count(old) == 1, f"D6 mutant anchor unique: {label} ({text.count(old)} hits)")
        if text.count(old) != 1:
            continue
        mod = importlib.util.module_from_spec(importlib.util.spec_from_file_location("assess_case_d6", CASE / "scripts/assess_case.py"))
        try:
            exec(compile(text.replace(old, new), str(CASE / "scripts/assess_case.py"), "exec"), mod.__dict__)
            fails = [l for l, ok in d6_cases(mod) if not ok]
        except Exception as exc:      # a mutant that crashes the scoring is caught too
            fails = [f"crashed: {type(exc).__name__}: {str(exc)[:80]}"]
        check(bool(fails), f"D6 mutant caught: {label}" + (f"  <- {fails[0][:90]}" if fails else ""))


def main() -> int:
    # 1. the gates' own self-test
    rc = subprocess.run([sys.executable, "-B", str(CASE / "scripts/y_gate/y_mm_gates.py"), "--self-test"], capture_output=True, text=True)
    check(rc.returncode == 0 and "PASS" in rc.stdout.splitlines()[-1], f"y_mm_gates --self-test exits 0 ({rc.stdout.count('ok   ')} checks ok)")
    # 1b. S33 fix round 16: the plug_speed_ratio line of the y_mca card's lt verdict, on both sides of its 1.05 pin (a pin of 1.5 or of 1.04 fails here)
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
        c = A.assess_child(st, child_spec("MCA_STEADY", "steady", None), {})
        check(c["y_mm_verdict"] == "PASS" and c["completed"] and yb(c)["gates"]["G1"]["verdict"] == "PASS", f"assess_child: a converged MCA_STEADY is PASS and complete ({c['y_mm_verdict']})")
        st2 = steady_case(root, "steady_drift", lambda k: 1 + 4e-7 * k, lambda k: 5e-5)
        c2 = A.assess_child(st2, child_spec("MCA_STEADY", "steady", None), {})
        check(c2["y_mm_verdict"] == "FAIL", f"assess_child: MCA_STEADY with p_in drifting 4e-5 per 100 iterations on a 5e-5 residual plateau is FAIL ({yb(c2)['gates']['G1']['why']})")
        st4 = steady_case(root, "steady_split", lambda k: 1 + 1e-10 * math.exp(-k / 30), lambda k: 5e-5, split_of=lambda k: 1 + 1e-6 * k)
        c4 = A.assess_child(st4, child_spec("MCA_STEADY", "steady", None), {})
        check(c4["y_mm_verdict"] == "FAIL" and "split" in yb(c4)["gates"]["G1"]["why"], f"assess_child: MCA_STEADY with a constant p_in and the split drifting 1e-4 per 100 iterations is FAIL ({yb(c4)['gates']['G1']['why']})")
        st3 = steady_case(root, "steady_res", lambda k: 1 + 1e-10 * math.exp(-k / 30), lambda k: 4e-4)
        check(A.assess_child(st3, child_spec("MCA_STEADY", "steady", None), {})["y_mm_verdict"] == "FAIL", "assess_child: MCA_STEADY with residuals plateaued at 4e-4 is FAIL")
        gc = gate_case(root, "gate")
        end = 375 * T / 150
        c = A.assess_child(gc, child_spec("MCA_GATE", "gate", end), {})
        gs = yb(c)["gates"]
        check(gs["G2"]["verdict"] == "PASS" and gs["G4"]["verdict"] == "INCOMPLETE" and c["y_mm_verdict"] == "INCOMPLETE",
              f"assess_child: MCA_GATE on Colab (no card): G2 PASS, G4 INCOMPLETE (no row offset), the child INCOMPLETE ({c['y_mm_verdict']})")
        check(math.isclose(yb(c)["q0_last_m3_s"], -Q0), "assess_child: the child reports its last Q_inlet, the number the card takes as Q0")
        try:                                                            # the helper must refuse a second block (plant: foo / foo_verdict beside y_mm)
            yb({**c, "foo": {"gates": {}}, "foo_verdict": "PASS"})
            two_ok = False
        except ValueError as e:
            two_ok = "found ['y_mm', 'foo']" in str(e)
        check(two_ok, "yb: a result with a second <name>/<name>_verdict block is refused, not resolved by dict order")
        full = {"drive": {"inlet": "fanPressure", "P_m2_s2": P, "R_fan_s_per_m3": R, "Q0_m3_s": -Q0, "p_in_m2_s2": P - R * Q0 - 0.5 * (1.5e-2) ** 2, "t_tr_sim_s": T, "g4_row_offset": 1},
                "geometry": {"A_in_m2": D0 * DEPTH}}
        res = G.assess_dir(gc, "gate", full, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2 + 1e-5 * P, steady_q=-Q0)
        check(res["verdict"] == "PASS" and all(g["verdict"] == "PASS" for g in res["gates"].values()), f"assess_dir: MCA_GATE with the card scores G2-G5 PASS ({ {k: v['verdict'] for k, v in res['gates'].items()} })")
        # G4 on a 1e-6 m depth error: R written for a depth of 2e-6 m (= DEPTH + 1e-6) while the flow follows the true R
        r_bad = R * DEPTH / (DEPTH + 1e-6)
        gb = gate_case(root, "gate_depth", r_written=r_bad)
        res = G.assess_dir(gb, "gate", full, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2, steady_q=-Q0)
        check(res["gates"]["G4"]["verdict"] == "FAIL" and res["gates"]["G4"]["err_max"] > 0.1, f"G4 on a 1e-6 m depth error in R: FAIL (err {res['gates']['G4']['err_max']:.3g} of P, limit 1e-6)")
        res = G.assess_dir(gc, "gate", {**full, "geometry": {"A_in_m2": D0 * (DEPTH + 1e-6)}}, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2, steady_q=-Q0)
        check(res["gates"]["G5"]["verdict"] == "FAIL", f"G5 on a 1e-6 m depth error in the inlet area: FAIL ({res['gates']['G5']['why']})")
        res = G.assess_dir(gc, "gate", full, steady_dp=1.5 * (P - R * Q0), steady_q=-Q0)
        check(res["gates"]["G3"]["verdict"] == "FAIL" and res["verdict"] == "FAIL", "G3 against a MCA_STEADY dP_dom 50% off: FAIL")
        res = G.assess_dir(gc, "gate", full, steady_dp=P - R * Q0 - 0.5 * (1.5e-2) ** 2)
        check(res["gates"]["G3"]["verdict"] == "INCOMPLETE" and res["verdict"] == "INCOMPLETE", "G3 without MCA_STEADY's Q_inlet: INCOMPLETE (matched flow cannot be judged; r is never assumed 1)")
        # matched flow end to end: MCA_STEADY at 1% less flow than the gate (r = 1.0101) with its dP 1.0201 times lower than the gate's: PASS; the same dP at equal flow (2.01% apart) FAILS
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
    # 4. OI-144: a child with a step stop (a CAP) is complete when it reaches its end time OR its cap, and says which; one that reaches neither is incomplete, named
    import inspect
    import re

    def stop_log(n_steps: int, dt=1e-6) -> str:
        return "".join(f"Time = {k * dt!r}\nPHASE_CLOT_DT step={k} dt={dt!r}\n" for k in range(1, n_steps + 1)) + "ExecutionTime = 1 s\nEnd\n"

    def stop_child(label: str, n_steps: int, *, stop=20, exit_code="0", tail=None) -> dict:
        with tempfile.TemporaryDirectory() as td:
            case = Path(td) / "MCA_X"
            case.mkdir()
            (case / "log.phaseClotAxisymmetricFluid").write_text(stop_log(n_steps) if tail is None else stop_log(n_steps).replace("ExecutionTime = 1 s\nEnd\n", tail))
            (case / "run-exit-code.txt").write_text(exit_code + "\n")
            return A.assess_child(case, {**child_spec("MCA_X", "lt", 1e-05), "stop_after_step": stop}, {})
    end_first = stop_child("endTime before the cap", 10)                  # endTime 1e-5 = step 10; the cap is 20
    neither = stop_child("neither", 7)
    cap_first = stop_child("the cap before endTime", 5, stop=5)
    check(end_first["completed"] is True and end_first["status"] == "COMPLETE" and end_first["reached"] == "reached endTime at step 10" and end_first["bounds_reason"] is None,
          f"assess_child: a child with a step stop that reached endTime first is COMPLETE, saying which ({end_first['status']}, {end_first['reached']!r})")
    check(neither["completed"] is False and neither["status"] == "INCOMPLETE" and neither["reached"] is None and neither["bounds_reason"] == "did not reach step 20: exit code 0, last logged step 7",
          f"assess_child: a child that reached neither is INCOMPLETE with today's reason ({neither['bounds_reason']!r})")
    check(cap_first["completed"] is True and cap_first["reached"] == "reached its step stop 5" and cap_first["bounds_reason"] is None,
          f"assess_child: a child that stopped at its step stop is COMPLETE as before ({cap_first['reached']!r})")
    check(stop_child("exit 1", 10, exit_code="1")["completed"] is False and stop_child("no End marker", 10, tail="")["completed"] is False,
          "assess_child: endTime reached with exit code 1, or without the completed marker, is still INCOMPLETE")
    # the test can fail: the helper with the endTime branch removed (the released rule) must lose end_first and keep cap_first
    src = inspect.getsource(A.reached_stop_or_end)
    assert src.count("if closed and at_end:") == 1
    ns = {"COMPLETED": A.COMPLETED}
    exec(src.replace("if closed and at_end:", "if False:"), ns)
    old_rule = ns["reached_stop_or_end"](stop_log(10), 0, list(range(1, 11)), [k * 1e-6 for k in range(1, 11)], 20, 1e-05, None, False)
    kept = ns["reached_stop_or_end"](stop_log(5), 0, list(range(1, 6)), [k * 1e-6 for k in range(1, 6)], 5, 1e-05, None, False)
    check(old_rule[0] is False and old_rule[2].startswith("did not reach step 20") and kept[0] is True,
          "the released rule (no endTime branch) calls the endTime-first child INCOMPLETE 'did not reach step 20': the test above fails on it; the cap-first child is unchanged")
    # 5. the D6 gates: the plants on the real scorer, then each gate switched off
    for label, ok in d6_cases(A):
        check(ok, f"D6 {label}")
    d6_mutants()
    print("check_y_mm_scoring:", "PASS" if not FAILS else f"FAIL ({len(FAILS)})")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
