#!/usr/bin/env python3
"""S26 smoke: the PAIRED gates of design research/designs/2026-10-17-S26-remove-redundant-elastic-dt-bounds.md rev. 2
section 5 B, as amended by rev. 2.1 D3-D6 (solver-engineer 08, docket research/investigations/20261017-0525-S26-elastic-dt-bound/).
The per-child gates (S26-EPS, S26-DT, S26-EL, S26-SPD; F3) are in assess_case.s26_report / s25_report; this script needs the
S25.1 CONTROL runs, which are not in the smoke's tree, so it runs locally on the returned cases.

usage:
  python3 -B scripts/s26_smoke_compare.py --arm1 FULL HALF CONTROL --arm2 B C CONTROL [--json OUT]
    FULL/HALF  the returned S26_Y81_FULL / S26_Y81_HALF case directories (runs/<child>, time directories extracted)
    CONTROL    arm 1: B81 session 1's Y81_YS794_PLUG case (preflight/20261016-115042); arm 2: S25_5a_tan (preflight/20261013-023606)
    B/C        the returned S26_5a_B / S26_5a_C case directories
  python3 -B scripts/s26_smoke_compare.py --self-test
exit 0 = no FAIL, 1 = a FAIL, 2 = an input is missing or unreadable.

S26.1 (design 2026-10-18-S26.1 amendment rev. 2.1 R7; solver-engineer 09): this scorer is RE-POINTED to the BATCH 84 (S26-build)
logs only. Its DT_RATIO_BAND rule (step counts over the half-millisecond ending at a mark) and its arms are BATCH 84's. A log
printed by the S26.1 build (it carries PHASE_CLOT_S261_CONFIG) is REFUSED with exit 2: BATCH 85 is scored by
scripts/s261_smoke_compare.py (per-mark windows, in-band share of simulated time, the S26.1 binders).

ARM 1 (Y81, marks 4 / 8 / 12 ms sim; 1 ms dropped, numerics 05 row 10):
  GATED observables (D5): maxVsClot (PHASE_CLOT_SKELETON_VELOCITY) and explicitMag (PHASE_CLOT_SKEL_BSD), interpolated linearly
  to the mark from the per-step series; the bulk centroid X and be lambda1 max - 1 over the bulk (y_plug_assess.reduce_case) at the
  write nearest the mark, MEASURED only if |dO/dt| |t_write - t_mark|/|O| <= 0.1 x the pass line (C4), dO/dt from the neighbouring
  writes. lambda1 enters as lambda1 - 1, the proxy numerics 05 replayed (na05_c2.txt "l1max-1").
  PASS LINE (C2): |S26 - S25.1|/|S25.1| <= 1e-2 per observable and mark; FAIL above.
  RATIO (C3): |S26half - S25.1|/|S26 - S25.1|: PASS in [0.20, 0.65], FAIL above 0.80, INVESTIGATE otherwise. NOT MEASURED when
  (a) |S26 - S25.1|/|S25.1| is below S25.1's own replayed error at that mark (the conditioning floor, CONDITIONING_FLOOR below,
  from numerics 05's na05_c2.txt), (b) below 1e-6 (the noise floor), (c) clotCells differs between the arms at the mark (maxVsClot
  only). D4: the PREDICTED ratio (dt_half - dt_A)/(dt_full - dt_A) from the arms' logged time-mean deltaT over [0, mark] is printed
  beside each measured ratio (reported; the band is rev. 2's, which rev. 2.1 does not restate).
  REPORTED (D5, not gated): contentVolume, be lambda1 RMS / local int theta / body lambda1 are not formed here.
ARM 2 (5a, marks 0.5 / 1 / 1.5 / 2 ms, exact writes):
  RICHARDSON (D3): E_B = 2 ||dev be_B - dev be_C||_rms / ||dev be_C||_rms over the network cells of C; PASS <= 1.2e-2, FAIL > 2e-2,
  INVESTIGATE between; NOT MEASURED unless dt_C/dt_B (= N_B/N_C, the step counts over the half-millisecond ending at the mark) is in
  [0.45, 0.55].
  REGRESSION (D3): R_B = ||dev be_B - dev be_A||_rms / ||dev be_A||_rms over A's network cells <= 1e-2 (a coupled-path check; it
  does NOT test eps). Network cells: thetaNetRef thI/(thI + thP + thB) >= residualChi phi0 (numerics 05 na05_be.py L86, L117).
  STEPS (C6): N_B / 2,052 in [1/1.4, 1.4] is REPORTED (a prediction, not a gate).
BOTH ARMS, each S26 run: F3 rMax <= 4, beMinMinor > 0, max over steps of maxVs/maxU <= 20 (VS_WHOLE_FIELD_LIMIT), and the
GROWTH gate (section 5 B "sustained geometric growth over >= 50 steps in any logged maximum"; numerics 02 row 15(c) "where
S25.1 at matched t is flat"): FAIL if ln(O_S26/O_S25.1) at matched time rises on 50 consecutive S26 steps with a non-decaying rate
(the mean ln increment of the window's second half >= its first half) AND by more than ln(1 + 1e-2) over the window, for
O = maxVsClot or explicitMag. A per-run rising window alone is NOT a failure: the S25.1 controls themselves rise on >= 50 steps.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import random
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE_SCRIPTS = ROOT / "cases" / "AM2020_planar_mural_detachment" / "scripts"
CONTROLS = ROOT / "cases" / "AM2020_planar_mural_detachment" / "constant" / "mainCaseControls.json"

PASS_LINE = 1e-2
NOISE_FLOOR = 1e-6
RATIO_PASS = (0.20, 0.65)
RATIO_FAIL = 0.80
ALIGN_FRACTION = 0.1
ARM1_MARKS = (0.004, 0.008, 0.012)
ARM2_MARKS = (0.0005, 0.001, 0.0015, 0.002)
# numerics 05, probes/na05_c2.txt L29-46: S25.1's own replayed error ("err vs ref: S25.1") at 4 / 8 / 12 ms
CONDITIONING_FLOOR = {
    "maxVsClot": (1.926e-04, 1.788e-04, 1.733e-04),
    "explicitMag": (3.062e-04, 2.851e-04, 2.488e-04),
    "X": (1.262e-04, 1.265e-04, 1.288e-04),
    "lam1max": (5.489e-04, 3.716e-04, 3.322e-04),
}
E_B_PASS, E_B_FAIL = 1.2e-2, 2e-2
DT_RATIO_BAND = (0.45, 0.55)
R_B_LIMIT = 1e-2
S25_5A_STEPS, STEPS_FACTOR = 2052, 1.4
F3_R_MAX, VS_LIMIT = 4.0, 20.0
GROWTH_STEPS = 50


def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _pairs(line: str) -> dict:
    return dict(re.findall(r"(\w+)=(\S+)", line))


def parse_log(text: str) -> dict:
    rows = lambda p: [_pairs(m) for m in re.findall(rf"^{p} (.*)$", text, re.M)]
    dt = rows("PHASE_CLOT_DT")
    sv = rows("PHASE_CLOT_SKELETON_VELOCITY")
    bsd = rows("PHASE_CLOT_SKEL_BSD")
    return {
        "dt": [(_num(r.get("time")), _num(r.get("deltaT")), r.get("binder"), _num(r.get("dtBeAcc"))) for r in dt],
        "maxVsClot": [(_num(r.get("time")), _num(r.get("maxVsClot"))) for r in sv],
        "clotCells": [(_num(r.get("time")), _num(r.get("clotCells"))) for r in sv],
        "vsOverU": [(_num(r.get("maxVs")), _num(r.get("maxU"))) for r in sv],
        "explicitMag": [(_num(r.get("time")), _num(r.get("explicitMag"))) for r in bsd],
        "rMax": [_num(r.get("rMax")) for r in rows("PHASE_CLOT_S25_F3")],
        "beMinMinor": [_num(r.get("beMinMinor")) for r in rows("PHASE_CLOT_EULERIAN")],
    }


class S261LogRefused(ValueError):
    """An S26.1-build log handed to the BATCH 84 scorer (R7)."""


def read_log(case: Path) -> dict:
    p = Path(case) / "log.phaseClotAxisymmetricFluid"
    text = p.read_text(errors="replace")
    if re.search(r"^PHASE_CLOT_S261_CONFIG ", text, re.M):
        raise S261LogRefused(f"{p} is an S26.1-build log (PHASE_CLOT_S261_CONFIG): this scorer reads the BATCH 84 S26 logs only; "
                             f"score BATCH 85 with scripts/s261_smoke_compare.py")
    return parse_log(text)


def interp(series, t):
    pts = [(a, b) for a, b in series if a is not None and b is not None]
    for (t0, v0), (t1, v1) in zip(pts, pts[1:]):
        if t0 <= t <= t1:
            return v0 if t1 == t0 else v0 + (v1 - v0) * (t - t0) / (t1 - t0)
    return None


def nearest(series, t):
    pts = [(a, b) for a, b in series if a is not None and b is not None]
    return min(pts, key=lambda p: abs(p[0] - t))[1] if pts else None


def mean_dt(lg: dict, t_end: float):
    d = [x[1] for x in lg["dt"] if x[0] is not None and x[1] is not None and x[0] <= t_end + 1e-15]
    return sum(d) / len(d) if d else None


# OpenFOAM's great = 1/DBL_EPSILON = 2^52, the S26 bounds' inactive value (doubleScalar.H L62-63; solver-engineer 08b).
S26_GREAT = 2.0 ** 52


def run_gates(lg: dict) -> dict:
    r = [x for x in lg["rMax"] if x is not None]
    m = [x for x in lg["beMinMinor"] if x is not None]
    vu = [a / b for a, b in lg["vsOverU"] if a is not None and b is not None and b > 0]
    binders: dict = {}
    for x in lg["dt"]:
        binders[x[2]] = binders.get(x[2], 0) + 1
    acc = [x[3] for x in lg["dt"] if x[3] is not None and x[3] < S26_GREAT]
    return {
        "F3": None if not r else ("FAIL" if max(r) > F3_R_MAX else "PASS"), "rMax_max": max(r) if r else None,
        "SPD": None if not m else ("FAIL" if min(m) <= 0 else "PASS"), "beMinMinor_min": min(m) if m else None,
        "VS": None if not vu else ("FAIL" if max(vu) > VS_LIMIT else "PASS"), "maxVs_over_maxU": max(vu) if vu else None,
        "steps": len(lg["dt"]), "binder_counts": binders, "dtBeAcc_min": min(acc) if acc else None,
    }


def growth_gate(run: list, ctl: list, t_end: float):
    """FAIL index / None. run, ctl: [(t, value)]."""
    ln = []
    for t, v in run:
        if t is None or v is None or t > t_end + 1e-15:
            continue
        a = interp(ctl, t)
        ln.append(math.log(v / a) if (a is not None and a > 0 and v > 0) else None)
    inc = []
    for i in range(1, len(ln)):
        if ln[i] is None or ln[i - 1] is None or not ln[i] > ln[i - 1]:
            inc = []
            continue
        inc.append(ln[i] - ln[i - 1])
        if len(inc) >= GROWTH_STEPS:
            w = inc[-GROWTH_STEPS:]
            h = GROWTH_STEPS // 2
            if sum(w[h:]) / (GROWTH_STEPS - h) >= sum(w[:h]) / h and sum(w) > math.log(1 + PASS_LINE):
                return i - GROWTH_STEPS
    return None


def ratio_verdict(x):
    if x is None:
        return None
    if RATIO_PASS[0] <= x <= RATIO_PASS[1]:
        return "PASS"
    return "FAIL" if x > RATIO_FAIL else "INVESTIGATE"


def write_obs(case: Path):
    """[(t, X, lam1max - 1)] from y_plug_assess.reduce_case, or raises."""
    sys.path.insert(0, str(CASE_SCRIPTS / "y_gate"))
    sys.path.insert(0, str(CASE_SCRIPTS))
    import y_plug_assess as YP  # noqa: E402
    controls = json.loads(CONTROLS.read_text())
    params = YP.load_params(controls)
    spec = json.loads((Path(case) / "child.json").read_text())
    red = YP.reduce_case(Path(case), spec, params)
    return [(r["t"], r["X"], (r["lam1_bulk_max"] - 1.0) if r["lam1_bulk_max"] is not None else None)
            for r in red["records"] if not r.get("initial")]


def aligned_value(recs, k, t):
    """The write nearest t of component k, and its C4 alignment status."""
    pts = [(r[0], r[k]) for r in recs if r[k] is not None]
    if len(pts) < 2:
        return None, "NOT MEASURED: fewer than two writes"
    i = min(range(len(pts)), key=lambda j: abs(pts[j][0] - t))
    tw, v = pts[i]
    lo, hi = pts[max(i - 1, 0)], pts[min(i + 1, len(pts) - 1)]
    slope = (hi[1] - lo[1]) / (hi[0] - lo[0]) if hi[0] != lo[0] else 0.0
    mis = abs(slope) * abs(tw - t) / abs(v) if v else math.inf
    if mis > ALIGN_FRACTION * PASS_LINE:
        return None, f"NOT MEASURED: write at {tw:.6g} s misaligned ({mis:.2e} > {ALIGN_FRACTION * PASS_LINE:.0e})"
    return v, None


def arm1(full: dict, half: dict, ctl: dict, wfull=None, whalf=None, wctl=None) -> dict:
    out = {"marks": [], "gates": {}}
    fails = []
    for mi, t in enumerate(ARM1_MARKS):
        row = {"t": t, "predicted_ratio": None, "obs": {}}
        dA, dF, dH = mean_dt(ctl, t), mean_dt(full, t), mean_dt(half, t)
        if None not in (dA, dF, dH) and dF != dA:
            row["predicted_ratio"] = (dH - dA) / (dF - dA)
        for name in ("maxVsClot", "explicitMag", "X", "lam1max"):
            o = {"verdict_pass_line": None, "ratio": None, "verdict_ratio": None, "why": None}
            if name in ("maxVsClot", "explicitMag"):
                A, F, H = interp(ctl[name], t), interp(full[name], t), interp(half[name], t)
                why = None if None not in (A, F, H) else "NOT MEASURED: the mark is outside a per-step series"
            else:
                k = 1 if name == "X" else 2
                if None in (wfull, whalf, wctl):
                    A = F = H = None
                    why = "NOT MEASURED: the write records were not read"
                else:
                    (A, wa), (F, wf), (H, wh) = (aligned_value(w, k, t) for w in (wctl, wfull, whalf))
                    why = wa or wf or wh
            o.update({"A": A, "full": F, "half": H})
            if why or not A:
                o["why"] = why or "NOT MEASURED: the control value is 0"
                row["obs"][name] = o
                continue
            d_f, d_h = abs(F - A) / abs(A), abs(H - A) / abs(A)
            o["d_full"], o["d_half"] = d_f, d_h
            o["verdict_pass_line"] = "PASS" if d_f <= PASS_LINE else "FAIL"
            if o["verdict_pass_line"] == "FAIL":
                fails.append(f"{name} at {t}: |S26 - S25.1|/|S25.1| {d_f:.3e} > {PASS_LINE}")
            if d_f < NOISE_FLOOR:
                o["why"] = f"ratio NOT MEASURED (b): {d_f:.2e} below the noise floor {NOISE_FLOOR}"
            elif d_f < CONDITIONING_FLOOR[name][mi]:
                o["why"] = f"ratio NOT MEASURED (a): {d_f:.2e} below S25.1's replayed error {CONDITIONING_FLOOR[name][mi]:.3e}"
            elif name == "maxVsClot" and len({nearest(lg["clotCells"], t) for lg in (ctl, full, half)}) != 1:
                o["why"] = "ratio NOT MEASURED (c): clotCells differs between the arms at the mark"
            else:
                o["ratio"] = d_h / d_f
                o["verdict_ratio"] = ratio_verdict(o["ratio"])
                if o["verdict_ratio"] == "FAIL":
                    fails.append(f"{name} at {t}: ratio {o['ratio']:.3f} > {RATIO_FAIL}")
            row["obs"][name] = o
        out["marks"].append(row)
    for lab, lg in (("full", full), ("half", half)):
        g = run_gates(lg)
        out[lab] = g
        for k in ("F3", "SPD", "VS"):
            if g[k] == "FAIL":
                fails.append(f"{lab}: {k}")
        for name in ("maxVsClot", "explicitMag"):
            gi = growth_gate(lg[name], ctl[name], ARM1_MARKS[-1])
            g[f"growth_{name}"] = gi
            if gi is not None:
                fails.append(f"{lab}: {name} grows geometrically against S25.1 from S26 step {gi}")
    out["fails"] = fails
    out["verdict"] = "FAIL" if fails else "PASS"
    return out


def _dev_rms_diff(bx, by, mask):
    """||dev bx - dev by||_rms / ||dev by||_rms over the masked cells (Frobenius per cell, unweighted mean)."""
    def dev(b):
        tr = (b[0] + b[3] + b[5]) / 3.0
        return (b[0] - tr, b[1], b[2], b[3] - tr, b[4], b[5] - tr)

    def fro2(d):
        return d[0] ** 2 + d[3] ** 2 + d[5] ** 2 + 2 * (d[1] ** 2 + d[2] ** 2 + d[4] ** 2)
    num = den = 0.0
    n = 0
    for i, m in enumerate(mask):
        if not m:
            continue
        dx, dy = dev(bx[i]), dev(by[i])
        num += fro2(tuple(a - b for a, b in zip(dx, dy)))
        den += fro2(dy)
        n += 1
    if n == 0 or den <= 0:
        return None
    return math.sqrt(num / n) / math.sqrt(den / n)


def _network_mask(case: Path, tdir: str, n: int):
    sys.path.insert(0, str(CASE_SCRIPTS / "y_gate"))
    import y_gate_report as G  # noqa: E402
    d = Path(case) / tdir
    ref = G.read_internal(d / "thetaNetRef", 1, n)
    thI, thP, thB = (G.read_internal(d / f, 1, n) for f in ("thetaIntact", "thetaPending", "thetaBroken"))
    spec = json.loads((Path(case) / "child.json").read_text()) if (Path(case) / "child.json").is_file() else {}
    rchi = float(spec.get("residual_chi", 2.2222e-4))
    phi0 = float(spec.get("skeleton_volume_fraction", 0.45))
    out = []
    for i in range(n):
        s = thI[i] + thP[i] + thB[i]
        a = thI[i] / s if s > 0 else 1.0
        out.append(ref[i] * a >= rchi * phi0)
    return out


def _ncells(case: Path) -> int:
    owner = (Path(case) / "constant" / "polyMesh" / "owner").read_text()
    m = re.search(r"nCells:\s*(\d+)", owner)
    if not m:
        raise ValueError(f"{case}: no nCells in constant/polyMesh/owner")
    return int(m.group(1))


def _steps_in(lg, t0, t1):
    return sum(1 for x in lg["dt"] if x[0] is not None and t0 + 1e-15 < x[0] <= t1 + 1e-15)


def arm2(b_case: Path, c_case: Path, a_case: Path, lb: dict, lc: dict, la: dict) -> dict:
    sys.path.insert(0, str(CASE_SCRIPTS / "y_gate"))
    import y_gate_report as G  # noqa: E402
    n = _ncells(b_case)
    out = {"marks": [], "gates": {}}
    fails = []
    for t in ARM2_MARKS:
        tdir = f"{t:g}"
        row = {"t": t}
        nb, nc = _steps_in(lb, t - 0.0005, t), _steps_in(lc, t - 0.0005, t)
        row["dt_C_over_dt_B"] = nb / nc if nc else None
        be = {k: G.read_internal(Path(cs) / tdir / "be", 6, n) for k, cs in (("A", a_case), ("B", b_case), ("C", c_case))}
        mc = _network_mask(c_case, tdir, n)
        ma = _network_mask(a_case, tdir, n)
        e_b = _dev_rms_diff(be["B"], be["C"], mc)
        e_b = 2.0 * e_b if e_b is not None else None
        row["E_B"] = e_b
        if row["dt_C_over_dt_B"] is None or not DT_RATIO_BAND[0] <= row["dt_C_over_dt_B"] <= DT_RATIO_BAND[1]:
            row["verdict_E_B"] = f"NOT MEASURED: dt_C/dt_B {row['dt_C_over_dt_B']} outside {list(DT_RATIO_BAND)}"
        elif e_b is None:
            row["verdict_E_B"] = "NOT MEASURED: no network cell"
        else:
            row["verdict_E_B"] = "PASS" if e_b <= E_B_PASS else ("FAIL" if e_b > E_B_FAIL else "INVESTIGATE")
            if row["verdict_E_B"] == "FAIL":
                fails.append(f"E_B at {t}: {e_b:.3e} > {E_B_FAIL}")
        r_b = _dev_rms_diff(be["B"], be["A"], ma)
        row["R_B"] = r_b
        row["verdict_R_B"] = None if r_b is None else ("PASS" if r_b <= R_B_LIMIT else "FAIL")
        if row["verdict_R_B"] == "FAIL":
            fails.append(f"R_B at {t}: {r_b:.3e} > {R_B_LIMIT}")
        out["marks"].append(row)
    for lab, lg in (("B", lb), ("C", lc)):
        g = run_gates(lg)
        out[lab] = g
        for k in ("F3", "SPD", "VS"):
            if g[k] == "FAIL":
                fails.append(f"{lab}: {k}")
        for name in ("maxVsClot", "explicitMag"):
            gi = growth_gate(lg[name], la[name], ARM2_MARKS[-1])
            g[f"growth_{name}"] = gi
            if gi is not None:
                fails.append(f"{lab}: {name} grows geometrically against S25.1 from S26 step {gi}")
    sb = out["B"]["steps"]
    out["steps_B_over_S25_5a"] = sb / S25_5A_STEPS
    out["steps_reported_in_band"] = 1 / STEPS_FACTOR <= sb / S25_5A_STEPS <= STEPS_FACTOR
    out["fails"] = fails
    out["verdict"] = "FAIL" if fails else "PASS"
    return out


def _self_test_arm2(expect) -> None:
    """Arm 2 on synthetic returned cases (solver-engineer 10, from verification 09's arm2_test.py): 30 cells, C's be random
    near I, B = C + q dev(C), so dev be_B - dev be_C = q dev be_C and E_B = 2 q EXACTLY; every cell a network cell
    (thetaNetRef 1e-2 >= residualChi phi0 = 1e-4). The step counts per half millisecond set dt_C/dt_B = N_B/N_C."""
    n = 30
    rnd = random.Random(3)
    base = []
    for _ in range(n):
        d = [rnd.uniform(-0.3, 0.3) for _ in range(6)]
        base.append((1 + d[0], d[1], d[2], 1 + d[3], d[4], 1 + d[5]))

    def dev(b):
        tr = (b[0] + b[3] + b[5]) / 3.0
        return (b[0] - tr, b[1], b[2], b[3] - tr, b[4], b[5] - tr)

    def field(vals, kind):
        body = "\n".join(repr(v) if kind == "scalar" else "(" + " ".join(repr(x) for x in v) + ")" for v in vals)
        return f"FoamFile{{}}\ninternalField nonuniform List<{kind}> {len(vals)}\n(\n{body}\n)\n;\n"

    def case(root, name, q, per_half):
        c = Path(root) / name
        (c / "constant" / "polyMesh").mkdir(parents=True)
        (c / "constant" / "polyMesh" / "owner").write_text(f'note "nPoints:1 nCells:{n} nFaces:1 nInternalFaces:0";\n')
        (c / "child.json").write_text("{}")
        be = [tuple(b[k] + q * dev(b)[k] for k in range(6)) for b in base]
        for t in ARM2_MARKS:
            d = c / f"{t:g}"
            d.mkdir()
            (d / "be").write_text(field(be, "symmTensor"))
            for f, v in (("thetaNetRef", 1e-2), ("thetaIntact", 1.0), ("thetaPending", 0.0), ("thetaBroken", 0.0)):
                (d / f).write_text(field([v] * n, "scalar"))
        lines, k = [], 0
        for h in range(len(ARM2_MARKS)):
            for j in range(per_half):
                k += 1
                t = 0.0005 * h + 0.0005 * (j + 1) / per_half
                lines.append(f"PHASE_CLOT_DT step={k} time={t!r} deltaT={0.0005 / per_half!r} binder=beAccuracy dtBeAcc=1e-06")
        (c / "log.phaseClotAxisymmetricFluid").write_text("\n".join(lines) + "\n")
        return c

    def scenario(q_b, n_b=100, n_c=200, q_a=None):
        with tempfile.TemporaryDirectory(prefix="s26_arm2_") as r:
            c, b = case(r, "C", 0.0, n_c), case(r, "B", q_b, n_b)
            a = case(r, "A", q_b if q_a is None else q_a, 10)
            res = arm2(b, c, a, read_log(b), read_log(c), read_log(a))
        return res, res["marks"][-1]
    for q, want in ((0.003, "PASS"), (0.008, "INVESTIGATE"), (0.011, "FAIL")):
        res, m = scenario(q)
        expect(f"arm 2: B = C + {q} dev C gives E_B = 2 x {q} = {2 * q:.3g} exactly (the Richardson factor 2)",
               m["E_B"] is not None and abs(m["E_B"] - 2 * q) <= 1e-12)
        expect(f"arm 2: E_B {2 * q:.3g} is {want} (PASS <= {E_B_PASS}, FAIL > {E_B_FAIL})", m["verdict_E_B"] == want
               and res["verdict"] == ("FAIL" if want == "FAIL" else "PASS"))
    res, m = scenario(0.03, n_c=130)
    expect("arm 2: dt_C/dt_B 100/130 = 0.77 outside [0.45, 0.55] is NOT MEASURED even for E_B 0.06",
           m["verdict_E_B"].startswith("NOT MEASURED") and res["verdict"] == "PASS")
    res, m = scenario(0.003, q_a=0.0)
    expect("arm 2: R_B = 0.003 (A = C) passes the regression line 1e-2", abs(m["R_B"] - 0.003) <= 1e-12 and m["verdict_R_B"] == "PASS")
    res, m = scenario(0.03, n_c=130, q_a=0.0)
    expect("arm 2: R_B = 0.03 fails the regression line 1e-2 (E_B not measured)", m["verdict_R_B"] == "FAIL" and res["verdict"] == "FAIL")


def self_test() -> int:
    ok = True

    def expect(what, cond):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + what)
        ok &= bool(cond)

    def log(n, dt, vs, em, r=1.0, mm=0.8, cc=40, vsu=1.0, binder="max"):
        lines, t = [], 0.0
        for k in range(1, n + 1):
            t += dt
            lines.append(f"PHASE_CLOT_DT step={k} time={t!r} deltaT={dt!r} binder={binder} dtBeAcc=4503599627370496")
            lines.append(f"PHASE_CLOT_SKELETON_VELOCITY time={t!r} clotCells={cc} maxVs={vsu} maxU=1 maxVsClot={vs(t)!r}")
            lines.append(f"PHASE_CLOT_SKEL_BSD time={t!r} GammaMax=1 explicitMag={em(t)!r}")
            lines.append(f"PHASE_CLOT_S25_F3 time={t!r} cells=1 stiffNonPositive=0 rMax={r}")
            lines.append(f"PHASE_CLOT_EULERIAN time={t!r} beMinMinor={mm} beMaxStretch=2")
        return parse_log("\n".join(lines) + "\n")
    base = lambda t: 1.0 + 10.0 * t
    ctl = log(2410, 5e-6, base, base)
    # first-order error: full off by 5e-3 at dtMax 5e-5, half by 2.5e-3 -> ratio 0.5
    full = log(242, 5e-5, lambda t: base(t) * (1 + 5e-3), lambda t: base(t) * (1 + 5e-3))
    half = log(482, 2.5e-5, lambda t: base(t) * (1 + 2.5e-3), lambda t: base(t) * (1 + 2.5e-3))
    r = arm1(full, half, ctl)
    m = r["marks"][2]["obs"]["maxVsClot"]
    expect("a first-order pair passes the line and the ratio band (0.5)", r["verdict"] == "PASS" and abs(m["ratio"] - 0.5) < 1e-9
           and m["verdict_ratio"] == "PASS")
    expect("X / lambda1 without write records are NOT MEASURED, not passed", r["marks"][0]["obs"]["X"]["why"].startswith("NOT MEASURED"))
    bad = log(242, 5e-5, lambda t: base(t) * (1 + 2e-2), base)
    expect("a 2e-2 difference FAILS the pass line", arm1(bad, half, ctl)["verdict"] == "FAIL")
    nodec = log(242, 5e-5, lambda t: base(t) * (1 + 5e-3), base)
    hnodec = log(482, 2.5e-5, lambda t: base(t) * (1 + 4.5e-3), base)
    expect("a difference that does not shrink with dt FAILS the ratio (0.9 > 0.8)",
           any("ratio" in f for f in arm1(nodec, hnodec, ctl)["fails"]))
    tiny = log(242, 5e-5, lambda t: base(t) * (1 + 1e-7), base)
    expect("a difference below 1e-6 is NOT MEASURED (b), not a ratio",
           arm1(tiny, tiny, ctl)["marks"][2]["obs"]["maxVsClot"]["why"].startswith("ratio NOT MEASURED (b)"))
    cond = log(242, 5e-5, lambda t: base(t) * (1 + 1e-4), base)
    expect("a difference below S25.1's replayed error is NOT MEASURED (a)",
           arm1(cond, cond, ctl)["marks"][2]["obs"]["maxVsClot"]["why"].startswith("ratio NOT MEASURED (a)"))
    ev = log(482, 2.5e-5, lambda t: base(t) * (1 + 2.5e-3), base, cc=41)
    expect("clotCells differing between the arms is NOT MEASURED (c)",
           arm1(full, ev, ctl)["marks"][2]["obs"]["maxVsClot"]["why"].startswith("ratio NOT MEASURED (c)"))
    grow = log(242, 5e-5, lambda t: base(t) * math.exp(400 * max(t - 0.006, 0.0) ** 1.0) , base)
    expect("geometric growth against the control FAILS (GROWTH)", any("grows geometrically" in f for f in arm1(grow, half, ctl)["fails"]))
    expect("growth of the control itself does not trip GROWTH", arm1(full, half, ctl)["full"]["growth_maxVsClot"] is None)
    expect("F3 rMax > 4 FAILS", "full: F3" in arm1(log(242, 5e-5, base, base, r=4.2), half, ctl)["fails"])
    expect("beMinMinor <= 0 FAILS", "full: SPD" in arm1(log(242, 5e-5, base, base, mm=0.0), half, ctl)["fails"])
    expect("maxVs/maxU > 20 FAILS", "full: VS" in arm1(log(242, 5e-5, base, base, vsu=21.0), half, ctl)["fails"])
    # the C4 alignment and the dev-be norm
    recs = [(0.001 * k + 2e-5, 1.0 + 0.02 * k, 0.2) for k in range(1, 14)]
    v, why = aligned_value(recs, 1, 0.004)
    expect("a write 2e-5 s off a mark with |dO/dt| dt/O = 20 x 2e-5/1.08 = 3.7e-4 <= 1e-3 is measured", v is not None and why is None)
    recs2 = [(0.001 * k + 2e-4, 1.0 + 1.0 * k, 0.2) for k in range(1, 14)]
    v2, why2 = aligned_value(recs2, 1, 0.004)
    expect("a write 2e-4 s off a fast mark is NOT MEASURED (C4)", v2 is None and why2.startswith("NOT MEASURED"))
    bx = [(1.2, 0.1, 0, 0.9, 0, 1.0)] * 3
    expect("dev-be RMS difference of a field with itself is 0", _dev_rms_diff(bx, bx, [True] * 3) == 0.0)
    by = [(1.2 * 1.01, 0.1 * 1.01, 0, 0.9 + 0.01 * 0.9 - 0.01 * 0.9, 0, 1.0)] * 3
    expect("dev-be RMS difference is finite and positive for a perturbed field", (_dev_rms_diff(by, bx, [True] * 3) or 0) > 0)
    expect("no masked cell gives None, not 0", _dev_rms_diff(bx, bx, [False] * 3) is None)
    # inactive bounds: the solver prints great = 2^52 (B79_Y_GATE's S25.1 log, dtFluidCo=4503599627370496); that is not an
    # active dtBeAcc, while 1e-6 is (solver-engineer 10: S26_GREAT -> 1e300 passed every check above)
    acc = parse_log("PHASE_CLOT_DT step=1 time=1e-06 deltaT=1e-06 binder=max dtBeAcc=4503599627370496\n"
                    "PHASE_CLOT_DT step=2 time=2e-06 deltaT=1e-06 binder=beAccuracy dtBeAcc=1e-06\n")
    expect("dtBeAcc = great (2^52) is inactive; 1e-6 is the active minimum", run_gates(acc)["dtBeAcc_min"] == 1e-06)
    expect("a log whose dtBeAcc is great on every step has no active minimum", run_gates(ctl)["dtBeAcc_min"] is None)
    _self_test_arm2(expect)
    # R7: an S26.1-build log is refused, a BATCH 84 one is read
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "log.phaseClotAxisymmetricFluid").write_text(
            "PHASE_CLOT_S261_CONFIG beAccuracyEpsilon=0.01 transientEpsilon=0.005\n"
            "PHASE_CLOT_DT step=1 time=1e-06 deltaT=1e-06 binder=transient dtBeAcc=4503599627370496\n")
        try:
            read_log(d)
            refused = False
        except S261LogRefused:
            refused = True
        expect("R7: an S26.1-build log (PHASE_CLOT_S261_CONFIG) is refused", refused)
        (d / "log.phaseClotAxisymmetricFluid").write_text("PHASE_CLOT_DT step=1 time=1e-06 deltaT=1e-06 binder=max dtBeAcc=1e-06\n")
        expect("R7: a BATCH 84 S26 log is read", len(read_log(d)["dt"]) == 1)
    print("S26 SMOKE COMPARE SELF-TEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--arm1", nargs=3, metavar=("FULL", "HALF", "CONTROL"))
    ap.add_argument("--arm2", nargs=3, metavar=("B", "C", "CONTROL"))
    ap.add_argument("--json")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.arm1 and not a.arm2:
        ap.print_usage()
        return 2
    res = {}
    try:
        if a.arm1:
            f, h, c = (Path(x) for x in a.arm1)
            lf, lh, lc = read_log(f), read_log(h), read_log(c)
            try:
                wf, wh, wc = write_obs(f), write_obs(h), write_obs(c)
            except Exception as e:  # the write records are optional evidence; their absence is NOT MEASURED
                print(f"arm 1: write records not read ({type(e).__name__}: {e}); X and lambda1 are NOT MEASURED")
                wf = wh = wc = None
            res["arm1"] = arm1(lf, lh, lc, wf, wh, wc)
        if a.arm2:
            b, c2, ctl = (Path(x) for x in a.arm2)
            res["arm2"] = arm2(b, c2, ctl, read_log(b), read_log(c2), read_log(ctl))
    except S261LogRefused as e:
        print(f"s26_smoke_compare: REFUSED: {e}")
        return 2
    except (OSError, ValueError) as e:
        print(f"s26_smoke_compare: input unreadable: {e}")
        return 2
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1, default=str) + "\n")
    for arm, r in res.items():
        print(f"{arm}: {r['verdict']}" + "".join(f"\n  FAIL {x}" for x in r["fails"]))
    return 1 if any(r["verdict"] == "FAIL" for r in res.values()) else 0


if __name__ == "__main__":
    sys.exit(main())
