#!/usr/bin/env python3
"""S27, the continuation gates G1-G5: the scorer of design research/designs/2026-10-20-S27-ghost-network.md section 6 (Colab) as
superseded by amendment rev. 2.1 (R4, R4b, R5) and the CE's E ruling (R-E1 to R-E3). Docket
research/investigations/20261020-0606-20261019-b86-l23-session1/. It runs nothing; it reads returned case directories. The readers
(fields, function-object .dat files, the log, the card) are scripts/s262_wideclot_compare.py's own, imported unchanged.

usage:
  python3 -B scripts/s27_continuation_gates.py --card CARD.json [--s1-35 D1 --s2-35 D2] [--s1-281 D1 --s2-281 D2] [--json OUT]
  python3 -B scripts/s27_continuation_gates.py --self-test
  python3 -B scripts/s27_continuation_gates.py --plant          (each planted defect must make --self-test exit non-zero)
    D1 = session 1's returned case directory of the child (eefa7263): log.phaseClotAxisymmetricFluid, 0/{Vc,Ccx,Ccy},
         constant/phaseClotProperties, postProcessing/<q_in FO>, its last two time directories holding q and its last full write.
    D2 = session 2's (S27) returned case directory of the same child: the same members, system/controlDict, the movie frames.
    CARD = the BATCH 86 card (s262's load_card; Q0_m3_s must be set).
exit 0 = every gate PASS; 3 = no FAIL, no INCOMPLETE, at least one PRICING-MISS; 1 = a FAIL (the chain STOPS and returns to the
CE) or an INCOMPLETE gate; 2 = an input is missing or refused.

THE GATES (x is the centroid's x component, the (1 - q)V-weighted mean over the cells with q < 0.5, as research/investigations/
20261020-0606-20261019-b86-l23-session1/probes/rt04_centroid.py measured the pre-registered speeds; Q/Q0 = Q_in/Q0, the card's q_in
FO and the drive's Q0_m3_s, as s262 scores it; a window mean is s262's trapezoid window_mean):
  G1 (W_35, from 56.26 ms):  speed (x(63 ms) - x(57 ms))/6 ms within +-10% of 0.4185 um/ms;  mean Q/Q0 over [57, 63] ms within
       +-0.03 of 0.3274;  median deltaT of the PHASE_CLOT_DT steps with time in [57, 62] ms >= 2.5e-5 s.
  G2 (W_281, from 28.40 ms): advance x(32 ms) - x(29 ms) within 0.5-1.5x of 0.2377 um/ms * int_{29}^{32} exp(-(t - 28.40)/9.3) dt
       (t in ms; 0.571 um);  every Q/Q0 record from the restart to 32 ms <= 0.05, and no rise > 0.02 within any 1 ms;
       median deltaT over [29, 31] ms >= 1e-5 s.
  The median-dt verdict (rev. 2.1 R4): >= the line PASS; below it with ghost-bound steps > 5% FAIL; below it otherwise PRICING-MISS.
  G3 (R-E3): the share of the steps in the chain's median-dt window whose binding bound's cell is a ghost is <= 5%. A ghost:
       minBoundCell >= 0 AND minBoundQ >= 0.999 AND minBoundThetaIRC < 1 (thetaI < RC) AND minBoundRefTheta >= 10 (ref >= 10 theta;
       the logged -1 means theta <= 0 and is NOT a ghost; 1e300 is). A step with minBoundCell -1 (dtMax, dtGrowth, writeAlign) is not.
  G4: at the FIRST full write after the restart (a time directory holding w, thetaC, thetaH), the content share in isSkel = 0 cells
       (max(theta, 0)/phi0 < residualChi/2, theta = thetaC + thetaH; share = sum theta V over them / sum theta V) is <= 2x its
       session-1 value, pre-registered 5.75e-6 (W_35) and 1.48e-5 (W_281).
  G5: no nan/inf in a PHASE_CLOT_ line of session 2, and every PHASE_CLOT_EULERIAN beMinMinor finite and > 0 (SPD).
THE SESSION-1 REFERENCES (REFUSED, exit 2, unless session 1 reproduces each pin): the speed of its last two q frames (0.4185 /
  0.2377 um/ms, to 5e-5), its last full write's G4 share (to half the pin's last digit) and, for W_35, its [50, 56] ms mean Q/Q0
  (0.3274, to 1e-3). Session 2 must start at session 1's last full write (system/controlDict startTime), on the same mesh and phi0.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import deque
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("s262_readers_for_s27", REPO / "scripts" / "s262_wideclot_compare.py")
s262 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(s262)
Refused = s262.Refused

# ---- the pre-registration (design section 6, rev. 2.1) --------------------------------------------------------------------
UM_MS = 1e-3                     # 1 um/ms in m/s
T_TOL = 1e-9                     # s: a frame "at" 57 ms is within 1 ns of it (dt >= 6e-6 s)
GHOST_Q, GHOST_REF_THETA, GHOST_SHARE = 0.999, 10.0, 0.05
FRINGE_FACTOR = 2.0
CHAINS = {
    "W_35": {"drive": "35", "gate": "G1", "speed_um_ms": 0.4185, "speed_band": 0.10, "speed_window": (0.057, 0.063),
             "q_pin": 0.3274, "q_band": 0.03, "q_window": (0.057, 0.063), "q_s1_window": (0.050, 0.056), "q_s1_tol": 1e-3,
             "dt_window": (0.057, 0.062), "dt_line": 2.5e-5, "fringe_pin": 5.75e-6, "fringe_tol": 5e-9},
    "W_281": {"drive": "281", "gate": "G2", "speed_um_ms": 0.2377, "tau_ms": 9.3, "origin_ms": 28.40, "adv_window": (0.029, 0.032),
              "adv_band": (0.5, 1.5), "q_line": 0.05, "q_rise": 0.02, "rise_span": 1e-3, "q_end": 0.032,
              "dt_window": (0.029, 0.031), "dt_line": 1e-5, "fringe_pin": 1.48e-5, "fringe_tol": 5e-8},
}
SPEED_TOL = 5e-5                 # um/ms: the pins carry 4 decimals
E_KEYS = ("minBoundCell", "minBoundQ", "minBoundThetaIRC", "minBoundRefTheta")


# ---- readers (s262's, plus what the gates add) ----------------------------------------------------------------------------
def props(root: Path) -> tuple:
    p = root / "constant" / "phaseClotProperties"
    if not p.is_file():
        raise Refused(f"{root}: no constant/phaseClotProperties")
    text = p.read_text()
    out = []
    for key in ("skeletonVolumeFraction", "residualChi"):
        m = re.search(rf"(?m)^\s*{key}\s+(\S+?);", text)
        if not m:
            raise Refused(f"{p}: no {key}")
        out.append(float(m.group(1)))
    if not out[0] > 0 or not out[1] > 0:
        raise Refused(f"{p}: skeletonVolumeFraction {out[0]} and residualChi {out[1]} must be > 0 (isSkel is the ind rule only then)")
    return tuple(out)


def start_time(root: Path) -> str:
    p = root / "system" / "controlDict"
    if not p.is_file():
        raise Refused(f"{root}: no system/controlDict")
    text = p.read_text()
    if not re.search(r"(?m)^startFrom\s+startTime\s*;", text):
        raise Refused(f"{p}: session 2 must say startFrom startTime (restart_driver --apply)")
    m = re.search(r"(?m)^startTime\s+([^;\s]+)\s*;", text)
    if not m:
        raise Refused(f"{p}: no top-level startTime")
    return m.group(1)


def q_frames(case) -> list:
    return [(t, n) for t, n in case.times if case.has(n, "q")]


def frame_at(case, t: float):
    hits = [n for tt, n in q_frames(case) if abs(tt - t) <= T_TOL]
    return hits[0] if hits else None


def full_writes(case) -> list:
    return [(t, n) for t, n in case.times if all(case.has(n, f) for f in ("w", "thetaC", "thetaH"))]


def centroid_x(case, name: str) -> float:
    q = s262.read_scalar(case.root / name / "q", case.n)
    w = [(1.0 - qi) * v for qi, v in zip(q, case.V) if qi < 0.5]
    x = [c[0] for qi, c in zip(q, case.C) if qi < 0.5]
    tot = sum(w)
    if not tot > 0:
        raise Refused(f"{case.root}/{name}: no body cell (q < 0.5): the centroid is undefined")
    return sum(wi * xi for wi, xi in zip(w, x)) / tot


def fringe_share(case, name: str, phi0: float, chi: float) -> float:
    d = case.root / name
    th = [a + b for a, b in zip(s262.read_scalar(d / "thetaC", case.n), s262.read_scalar(d / "thetaH", case.n))]
    tot = sum(t * v for t, v in zip(th, case.V))
    if not tot > 0:
        raise Refused(f"{d}: zero content: the fringe share is undefined")
    return sum(t * v for t, v in zip(th, case.V) if max(t, 0.0) / phi0 < 0.5 * chi) / tot


def qq_series(case, card: dict, drive: str) -> list:
    q0 = card["drives"][drive]["Q0_m3_s"]
    return [(t, v / q0) for t, v in s262.read_fo(case.root, card["flux_objects"]["q_in"], "orientedSum(phi)")]


def dt_rows(case, a: float, b: float) -> list:
    out = []
    for r in case.log["dt"]:
        t = s262._num(r.get("time"))
        if t is not None and a - T_TOL <= t <= b + T_TOL:
            out.append(r)
    return out


def log_end(case) -> float:
    ts = [s262._num(r.get("time")) for r in case.log["dt"]]
    ts = [t for t in ts if t is not None]
    return max(ts) if ts else -math.inf


def is_ghost(r: dict) -> bool:
    """R-E3. A non-finite E value counts as ghost-bound (conservative; G5 fails that line anyway)."""
    missing = [k for k in E_KEYS if k not in r]
    if missing:
        raise Refused(f"PHASE_CLOT_DT step {r.get('step')} has no {', '.join(missing)}: the log predates S27's E keys")
    cell = s262._num(r["minBoundCell"])
    q, thirc, refth = (s262._num(r[k]) for k in E_KEYS[1:])
    if cell is None or (cell >= 0 and None in (q, thirc, refth)):
        return True
    if cell < 0:
        return False
    if thirc < 0:
        raise Refused(f"PHASE_CLOT_DT step {r.get('step')}: minBoundThetaIRC {thirc} < 0 with a cell: RC <= 0, the ghost is undefined")
    return q >= GHOST_Q and thirc < 1.0 and refth != -1.0 and refth >= GHOST_REF_THETA


def max_rise(series: list, span: float) -> float:
    """max over j of r_j - min{r_i : t_j - span <= t_i <= t_j} (a monotone deque)."""
    best, dq = 0.0, deque()
    for t, r in series:
        while dq and dq[-1][1] >= r:
            dq.pop()
        dq.append((t, r))
        while dq[0][0] < t - span - T_TOL:
            dq.popleft()
        best = max(best, r - dq[0][1])
    return best


def g2_expected_um(c: dict) -> float:
    a, b = (1e3 * x - c["origin_ms"] for x in c["adv_window"])
    return c["speed_um_ms"] * c["tau_ms"] * (math.exp(-a / c["tau_ms"]) - math.exp(-b / c["tau_ms"]))


# ---- session 1: the references must reproduce the pins ------------------------------------------------------------------
def s1_refs(name: str, s1, card: dict) -> dict:
    c = CHAINS[name]
    fr = q_frames(s1)
    if len(fr) < 2:
        raise Refused(f"{s1.root}: fewer than two time directories hold q")
    (ta, na), (tb, nb) = fr[-2], fr[-1]
    v = (centroid_x(s1, nb) - centroid_x(s1, na)) / (tb - ta) / UM_MS
    if abs(v - c["speed_um_ms"]) > SPEED_TOL:
        raise Refused(f"{name} session 1: the speed {v:.6f} um/ms over {na}-{nb} does not reproduce the pin {c['speed_um_ms']}")
    fw = full_writes(s1)
    if not fw:
        raise Refused(f"{s1.root}: no full write (w, thetaC, thetaH)")
    phi0, chi = props(s1.root)
    sh = fringe_share(s1, fw[-1][1], phi0, chi)
    if abs(sh - c["fringe_pin"]) > c["fringe_tol"]:
        raise Refused(f"{name} session 1: the isSkel = 0 share {sh:.4e} at {fw[-1][1]} does not reproduce the pin {c['fringe_pin']}")
    out = {"speed_um_ms": v, "speed_frames": [na, nb], "last_full": fw[-1][1], "fringe": sh, "phi0": phi0, "chi": chi}
    if "q_pin" in c:
        m = s262.window_mean(qq_series(s1, card, c["drive"]), *c["q_s1_window"])
        if m is None or abs(m - c["q_pin"]) > c["q_s1_tol"]:
            raise Refused(f"{name} session 1: the [50, 56] ms mean Q/Q0 {m} does not reproduce the pin {c['q_pin']} (to {c['q_s1_tol']})")
        out["q_s1_mean"] = m
    return out


# ---- session 2: the gates -------------------------------------------------------------------------------------------------
def dt_gate(c: dict, s2, end: float) -> tuple:
    a, b = c["dt_window"]
    if end < b - T_TOL:
        return ("INCOMPLETE", f"the log ends at {end!r} s, before the window end {b}"), ("INCOMPLETE", "no window")
    rows = dt_rows(s2, a, b)
    dts = [s262._num(r.get("deltaT")) for r in rows]
    if not rows or None in dts:
        raise Refused(f"{s2.root}: the window [{a}, {b}] holds {len(rows)} steps, or a non-finite deltaT")
    med = statistics.median(dts)
    ghosts = sum(1 for r in rows if is_ghost(r))
    share = ghosts / len(rows)
    g3 = ("PASS" if share <= GHOST_SHARE else "FAIL", f"ghost-bound {ghosts}/{len(rows)} = {share:.4f} (line {GHOST_SHARE})")
    if med >= c["dt_line"]:
        v = "PASS"
    else:
        v = "FAIL" if share > GHOST_SHARE else "PRICING-MISS"
    return (v, f"median deltaT {med:.4e} s over {len(rows)} steps in [{a}, {b}] (line {c['dt_line']:g}; ghost share {share:.4f})"), g3


def score_chain(name: str, s1, s2, card: dict, ref: dict) -> dict:
    c = CHAINS[name]
    st = start_time(s2.root)
    if abs(float(st) - float(ref["last_full"])) > 1e-12 * float(ref["last_full"]):
        raise Refused(f"{name}: session 2 starts at {st}, not at session 1's last full write {ref['last_full']}")
    if s2.n != s1.n:
        raise Refused(f"{name}: session 2 has {s2.n} cells, session 1 {s1.n}")
    phi0, chi = props(s2.root)
    if (phi0, chi) != (ref["phi0"], ref["chi"]):
        raise Refused(f"{name}: session 2's phi0/residualChi {phi0}/{chi} differ from session 1's {ref['phi0']}/{ref['chi']}")
    t_r = float(st)
    end = log_end(s2)
    g = {}
    qs = [(t, r) for t, r in qq_series(s2, card, c["drive"]) if t >= t_r - T_TOL]
    if c["gate"] == "G1":
        a, b = c["speed_window"]
        fa, fb = frame_at(s2, a), frame_at(s2, b)
        if fa is None or fb is None:
            g["G1.speed"] = ("INCOMPLETE", f"no q frame at {a if fa is None else b} s")
        else:
            v = (centroid_x(s2, fb) - centroid_x(s2, fa)) / (b - a) / UM_MS
            lo, hi = c["speed_um_ms"] * (1 - c["speed_band"]), c["speed_um_ms"] * (1 + c["speed_band"])
            g["G1.speed"] = ("PASS" if lo <= v <= hi else "FAIL", f"{v:.4f} um/ms over [{fa}, {fb}] (band [{lo:.5f}, {hi:.5f}])")
        a, b = c["q_window"]
        if not qs or qs[-1][0] < b - T_TOL or qs[0][0] > a + T_TOL:
            g["G1.Q"] = ("INCOMPLETE", f"the Q_in records do not cover [{a}, {b}]")
        else:
            m = s262.window_mean(qs, a, b)
            g["G1.Q"] = ("PASS" if abs(m - c["q_pin"]) <= c["q_band"] else "FAIL",
                         f"mean Q/Q0 {m:.4f} over [{a}, {b}] (pin {c['q_pin']} +- {c['q_band']}; session 1 [50, 56] {ref['q_s1_mean']:.4f})")
        g["G1.dt"], g["G3"] = dt_gate(c, s2, end)
    else:
        a, b = c["adv_window"]
        fa, fb = frame_at(s2, a), frame_at(s2, b)
        if fa is None or fb is None:
            g["G2.advance"] = ("INCOMPLETE", f"no q frame at {a if fa is None else b} s")
        else:
            adv = (centroid_x(s2, fb) - centroid_x(s2, fa)) * 1e6
            e = g2_expected_um(c)
            lo, hi = c["adv_band"][0] * e, c["adv_band"][1] * e
            g["G2.advance"] = ("PASS" if lo <= adv <= hi else "FAIL", f"{adv:.4f} um over [{fa}, {fb}] (expected {e:.4f}; band [{lo:.4f}, {hi:.4f}])")
        w = [(t, r) for t, r in qs if t <= c["q_end"] + T_TOL]
        if not qs or qs[-1][0] < c["q_end"] - T_TOL:
            g["G2.Q"] = ("INCOMPLETE", f"the Q_in records end before {c['q_end']} s")
        else:
            top, rise = max(r for _, r in w), max_rise(w, c["rise_span"])
            ok = top <= c["q_line"] and rise <= c["q_rise"]
            g["G2.Q"] = ("PASS" if ok else "FAIL", f"max Q/Q0 {top:.4f} (line {c['q_line']}), max 1-ms rise {rise:.4f} (line {c['q_rise']}) "
                                                   f"over {len(w)} records [{st}, {c['q_end']}]")
        g["G2.dt"], g["G3"] = dt_gate(c, s2, end)
    fw = [(t, n) for t, n in full_writes(s2) if t > t_r + T_TOL]
    if not fw:
        g["G4"] = ("INCOMPLETE", "no full write after the restart yet")
    else:
        sh = fringe_share(s2, fw[0][1], phi0, chi)
        g["G4"] = ("PASS" if sh <= FRINGE_FACTOR * c["fringe_pin"] else "FAIL",
                   f"isSkel = 0 share {sh:.4e} at the first full write {fw[0][1]} (line {FRINGE_FACTOR} x {c['fringe_pin']:g}; session 1 {ref['fringe']:.4e})")
    minor = s2.log["minor"]
    if not minor:
        raise Refused(f"{s2.root}: no PHASE_CLOT_EULERIAN line: G5 cannot be read")
    nan, bad = s2.log["nan_lines"], [m for m in minor if m is None or not m > 0]
    g["G5"] = ("PASS" if not nan and not bad else "FAIL", f"{len(nan)} nan/inf PHASE_CLOT_ lines; {len(bad)} of {len(minor)} beMinMinor <= 0 or non-finite")
    return g


def score(card: dict, pairs: dict) -> dict:
    s262.load_card(card, need_q0=True)
    out = {}
    for name, (d1, d2) in pairs.items():
        s1 = s262.Case(Path(d1))
        ref = s1_refs(name, s1, card)
        out[name] = {"session1": ref, "gates": score_chain(name, s1, s262.Case(Path(d2)), card, ref) if d2 else {}}
    return out


def exit_code(res: dict) -> int:
    vs = [v for c in res.values() for v, _ in c["gates"].values()]
    if any(v in ("FAIL", "INCOMPLETE") for v in vs) or not vs:
        return 1
    return 3 if "PRICING-MISS" in vs else 0


def run(args) -> int:
    pairs = {}
    for name, a, b in (("W_35", args.s1_35, args.s2_35), ("W_281", args.s1_281, args.s2_281)):
        if b and not a:
            raise Refused(f"{name}: session 2 given without session 1")
        if a:
            pairs[name] = (a, b)
    if not pairs:
        raise Refused("no chain given")
    res = score(json.loads(Path(args.card).read_text()), pairs)
    for name, r in res.items():
        ref = r["session1"]
        print(f"{name} session 1: speed {ref['speed_um_ms']:.5f} um/ms ({ref['speed_frames'][0]}-{ref['speed_frames'][1]}), isSkel = 0 share "
              f"{ref['fringe']:.4e} at {ref['last_full']}" + (f", [50, 56] ms Q/Q0 {ref['q_s1_mean']:.5f}" if "q_s1_mean" in ref else ""))
        if not r["gates"]:
            print(f"{name}: INCOMPLETE (no session 2 given)")
        for gate, (v, why) in r["gates"].items():
            print(f"{name} {gate:<11} {v:<12} {why}")
    if args.json:
        Path(args.json).write_text(json.dumps(res, indent=1) + "\n")
    code = exit_code(res)
    print({0: "S27 CONTINUATION: PASS", 3: "S27 CONTINUATION: PRICING-MISS (continue and re-price)",
           1: "S27 CONTINUATION: FAIL or INCOMPLETE (a FAIL STOPS the chain and returns to the CE)"}[code])
    return code


# ---- the self-test --------------------------------------------------------------------------------------------------------
ST_N, ST_V, ST_SLIDE_X = 60, 1e-18, 1000e-6
ST_BODY = range(10, 30)               # q = 0, x = i um
ST_FRINGE = range(40, 50)             # the isSkel = 0 content of a full write
ST_EDGE = (50, 51)                    # theta 6e-5 > residualChi phi0/2 = 5.0e-5: isSkel = 1, lumen (q > 0.5)
ST_PROPS = "skeletonVolumeFraction 0.45;\nresidualChi 0.00022222;\n"
ST_RESTART = {"W_35": "0.05625558948", "W_281": "0.02839836939"}
FOOT = "// ************************************************************************* //\n"


def st_q(X_um: float) -> list:
    """q per cell with the body centroid at X_um: the body block (sum x = 390 um, weight 20) plus the slider at 1000 um, weight s."""
    s = (20.0 * X_um - 390.0) / (1000.0 - X_um)
    assert 0.5 < s <= 1.0, X_um
    q = [1.0] * ST_N
    for i in ST_BODY:
        q[i] = 0.0
    q[ST_N - 1] = 1.0 - s
    return q


def st_theta(share: float) -> list:
    th = [0.0] * ST_N
    for i in ST_BODY:
        th[i] = 0.45
    for i in ST_EDGE:
        th[i] = 6e-5
    T = sum(th)
    f = share * T / (1.0 - share) / len(ST_FRINGE)
    assert f < 0.5 * 0.00022222 * 0.45
    for i in ST_FRINGE:
        th[i] = f
    return th


def st_mesh(root: Path) -> None:
    xs = [i * 1e-6 for i in range(ST_N - 1)] + [ST_SLIDE_X]
    s262._foam(root / "0" / "Vc", "volScalarField", "scalar", [ST_V] * ST_N)
    s262._foam(root / "0" / "Ccx", "volScalarField", "scalar", xs)
    s262._foam(root / "0" / "Ccy", "volScalarField", "scalar", [0.0] * ST_N)
    (root / "constant").mkdir(parents=True, exist_ok=True)
    (root / "constant" / "phaseClotProperties").write_text(ST_PROPS)


def st_frame(root: Path, name: str, X_um: float, share=None) -> None:
    q = st_q(X_um)
    s262._foam(root / name / "q", "volScalarField", "scalar", q)
    th = st_theta(share) if share is not None else [0.45 * (1 - x) for x in q]
    s262._foam(root / name / "thetaC", "volScalarField", "scalar", th)
    s262._foam(root / name / "thetaH", "volScalarField", "uniform", 0)
    if share is not None:
        (root / name / "w").write_text("w\n" + FOOT)


def st_row(n: int, t: float, dt: float, kind: str, nan: bool = False) -> str:
    e = {"none": "minBoundCell=-1 minBoundQ=-1 minBoundThetaIRC=-1 minBoundRefTheta=-1",
         "body": "minBoundCell=12 minBoundQ=0.2 minBoundThetaIRC=40 minBoundRefTheta=1.1",
         "zero": "minBoundCell=55 minBoundQ=0.9999 minBoundThetaIRC=0 minBoundRefTheta=-1",
         "big": "minBoundCell=56 minBoundQ=0.9995 minBoundThetaIRC=0.0008 minBoundRefTheta=1e+300",
         "ghost": "minBoundCell=57 minBoundQ=0.9991 minBoundThetaIRC=0.5 minBoundRefTheta=50"}[kind]
    binder = "dtMax" if kind == "none" else "dtNetDiff"
    return (f"PHASE_CLOT_DT step={n} time={t!r} deltaT={dt!r} dtNetDiff={'nan' if nan else '1'} binder={binder} carrierCell=3 {e}\n"
            f"PHASE_CLOT_EULERIAN time={t!r} beMinMinor=0.9 beMaxStretch=1.1\n")


def st_session_log(t0: float, t_end: float, window: tuple, dt_main: float, ghost: float, zero: float, nan_at=None, spd_at=None) -> str:
    """Steps from t0 to t_end. Inside the window every 4th step is a writeAlign sliver (1e-7 s; the median is dt_main, the mean is
    below the line); a share `ghost` of the window steps is ghost-bound (alternately 1e300 and 50), a share `zero` carries
    minBoundRefTheta -1 (theta <= 0, not a ghost); every step OUTSIDE the window is ghost-bound."""
    L, t, n, k, ng = [], t0, 0, 0, 0
    while t < t_end - 1e-15:
        inside = window[0] <= t <= window[1]
        dt = (1e-7 if k % 4 == 3 else dt_main) if inside else 2e-5
        t, n = t + dt, n + 1
        if window[0] - T_TOL <= t <= window[1] + T_TOL:
            g = math.floor((k + 1) * ghost) > math.floor(k * ghost)
            z = math.floor((k + 1) * zero) > math.floor(k * zero)
            kind = ("big" if ng % 2 == 0 else "ghost") if g else ("zero" if z else ("none" if k % 4 == 3 else "body"))
            k, ng = k + 1, ng + g
        else:
            kind = "ghost"
        row = st_row(n, t, dt, kind, nan=nan_at is not None and n == nan_at)
        if spd_at is not None and n == spd_at:
            row = row.replace("beMinMinor=0.9", "beMinMinor=-0.1")
        L.append(row)
    return "".join(L)


def st_chain(root: Path, name: str, p: dict) -> tuple:
    c = CHAINS[name]
    s1, s2 = root / name / "s1", root / name / "s2"
    rs = ST_RESTART[name]
    tr = float(rs)
    for d in (s1, s2):
        st_mesh(d)
    q0 = s262.st_card()["drives"][c["drive"]]["Q0_m3_s"]
    # session 1: two q frames at the pinned speed, the last one a full write at the pinned fringe share; Q/Q0 at its pin
    v1 = p.get("s1_speed", c["speed_um_ms"])
    X1 = lambda t: 44.0 + v1 * (1e3 * t - (50.0 if name == "W_35" else 27.0))
    prev = "0.054" if name == "W_35" else "0.028"
    st_frame(s1, prev, X1(float(prev)))
    st_frame(s1, rs, X1(tr), share=c["fringe_pin"])
    r1 = c.get("q_pin", 0.03)
    s262._dat(s1, "inletFlux", "orientedSum(phi)", [(1e-4 * k, q0 * r1) for k in range(1, int(tr / 1e-4) + 1)] + [(tr, q0 * r1)])
    (s1 / "log.phaseClotAxisymmetricFluid").write_text(st_row(1, 1e-5, 1e-5, "none"))
    # session 2
    (s2 / "system").mkdir(parents=True)
    (s2 / "system" / "controlDict").write_text(f"startFrom startTime;\nstartTime {p.get('start', rs)};\nendTime 0.24;\n")
    st_frame(s2, rs, X1(tr), share=c["fringe_pin"])                          # the restored write (copied by restart_driver)
    x0 = X1(tr)
    if name == "W_35":
        X2 = lambda t: x0 + p.get("v2", 1.0) * c["speed_um_ms"] * (1e3 * t - 1e3 * tr)
        frames, full, later, end = (0.057, 0.060, 0.063), "0.1", "0.12", p.get("end", 0.0632)
    else:
        X2 = lambda t: x0 + p.get("v2", 1.0) * c["speed_um_ms"] * c["tau_ms"] * (1 - math.exp(-(1e3 * t - c["origin_ms"]) / c["tau_ms"]))
        frames, full, later, end = (0.029, 0.030, 0.031, 0.032), "0.04", "0.06", p.get("end", 0.0322)
    for t in frames:
        if t <= end:
            st_frame(s2, repr(t), X2(t))
    if p.get("full", True):
        st_frame(s2, full, X2(min(end, frames[-1])), share=p.get("fringe", 1.0) * c["fringe_pin"])
        st_frame(s2, later, X2(min(end, frames[-1])), share=c["fringe_pin"])
    rq = p.get("q2", lambda t: r1)
    s262._dat(s2, "inletFlux", "orientedSum(phi)", [(tr, q0 * rq(tr))] + [(1e-4 * k, q0 * rq(1e-4 * k))
                                                                         for k in range(int(tr / 1e-4) + 1, int(end / 1e-4) + 1)], t0=rs)
    dt_main = p.get("dt", 3e-5 if name == "W_35" else 1.2e-5)
    (s2 / "log.phaseClotAxisymmetricFluid").write_text(
        st_session_log(tr, end, c["dt_window"], dt_main, p.get("ghost", 0.04), p.get("zero", 0.03), p.get("nan_at"), p.get("spd_at")))
    return str(s1), str(s2)


GATES = {"W_35": ("G1.speed", "G1.Q", "G1.dt", "G3", "G4", "G5"), "W_281": ("G2.advance", "G2.Q", "G2.dt", "G3", "G4", "G5")}
ST_CASES = (   # (case, {chain: params}, {(chain, gate): expected verdict}; every other gate PASS)
    ("all pass", {}, {}),
    ("W_35 stalled clot", {"W_35": {"v2": 0.0}}, {("W_35", "G1.speed"): "FAIL"}),
    ("W_281 stalled clot", {"W_281": {"v2": 0.0}}, {("W_281", "G2.advance"): "FAIL"}),
    ("W_35 clot 2x too fast", {"W_35": {"v2": 2.0}}, {("W_35", "G1.speed"): "FAIL"}),
    ("W_281 clot 2x too fast", {"W_281": {"v2": 2.0}}, {("W_281", "G2.advance"): "FAIL"}),
    ("W_35 ghost-bound 6% (dt above the line)", {"W_35": {"ghost": 0.06}}, {("W_35", "G3"): "FAIL"}),
    ("W_281 ghost-bound 6% (dt above the line)", {"W_281": {"ghost": 0.06}}, {("W_281", "G3"): "FAIL"}),
    ("W_281 ghost-bound and dt 8e-6", {"W_281": {"ghost": 0.5, "dt": 8e-6}}, {("W_281", "G3"): "FAIL", ("W_281", "G2.dt"): "FAIL"}),
    ("W_35 pricing miss (dt 1.5e-5, 4% ghost)", {"W_35": {"dt": 1.5e-5}}, {("W_35", "G1.dt"): "PRICING-MISS"}),
    ("W_281 pricing miss (dt 8e-6, 4% ghost)", {"W_281": {"dt": 8e-6}}, {("W_281", "G2.dt"): "PRICING-MISS"}),
    ("fringe share 3x at the first full write", {"W_35": {"fringe": 3.0}, "W_281": {"fringe": 3.0}},
     {("W_35", "G4"): "FAIL", ("W_281", "G4"): "FAIL"}),
    ("W_35 Q/Q0 jump to 0.40", {"W_35": {"q2": lambda t: 0.40}}, {("W_35", "G1.Q"): "FAIL"}),
    ("W_281 Q/Q0 rise 0.03 in 1 ms, under 0.05", {"W_281": {"q2": lambda t: 0.015 if t < 0.030 else 0.045}}, {("W_281", "G2.Q"): "FAIL"}),
    ("W_281 Q/Q0 drifts past 0.05", {"W_281": {"q2": lambda t: 0.03 + 10.0 * max(0.0, t - 0.0285)}}, {("W_281", "G2.Q"): "FAIL"}),
    ("W_281 NaN", {"W_281": {"nan_at": 40}}, {("W_281", "G5"): "FAIL"}),
    ("W_35 SPD violation", {"W_35": {"spd_at": 7}}, {("W_35", "G5"): "FAIL"}),
    ("W_35 stopped at 60 ms, no full write", {"W_35": {"end": 0.0605, "full": False}},
     {("W_35", g): "INCOMPLETE" for g in ("G1.speed", "G1.Q", "G1.dt", "G3", "G4")}),
)
ST_REFUSALS = (
    ("session 2 starts elsewhere", {"W_35": {"start": "0.05"}}, "not at session 1's last full write"),
    ("session 1 does not reproduce the speed pin", {"W_281": {"s1_speed": 0.25}}, "does not reproduce the pin"),
)


def self_test() -> int:
    fails = []

    def check(ok: bool, what: str) -> None:
        print(f"  {'ok  ' if ok else 'FAIL'} {what}")
        if not ok:
            fails.append(what)
    card = s262.st_card()
    c281 = CHAINS["W_281"]
    check(abs(g2_expected_um(c281) - 0.5714) < 5e-4, f"G2's expected advance {g2_expected_um(c281):.4f} um = 0.571 (re-check 05 R5)")
    check(max_rise([(0.0, 0.0), (5e-4, 0.03), (2e-3, 0.0), (2.9e-3, 0.019)], 1e-3) == 0.03, "max_rise: 0.03 within 1 ms, 0.019 later")
    for kind, want in (("none", False), ("body", False), ("zero", False), ("big", True), ("ghost", True)):
        r = s262._kv(st_row(1, 0.06, 1e-5, kind).splitlines()[0])
        check(is_ghost(r) is want, f"R-E3 ghost({kind}) = {want}")
    with tempfile.TemporaryDirectory(prefix="s27-gates-") as tmp:
        tmp = Path(tmp)
        for i, (label, params, expect) in enumerate(ST_CASES):
            root = tmp / f"case{i}"
            pairs = {n: st_chain(root, n, params.get(n, {})) for n in CHAINS}
            try:
                res = score(card, pairs)
            except Refused as e:
                check(False, f"{label}: scored (REFUSED: {e})")
                continue
            got = {(n, g): v for n in res for g, (v, _) in res[n]["gates"].items()}
            want = {(n, g): expect.get((n, g), "PASS") for n in CHAINS for g in GATES[n]}
            bad = {k: (got.get(k), w) for k, w in want.items() if got.get(k) != w}
            check(not bad and set(got) == set(want), f"{label}: {'as expected' if not bad else bad}")
        for i, (label, params, why) in enumerate(ST_REFUSALS):
            root = tmp / f"ref{i}"
            pairs = {n: st_chain(root, n, params.get(n, {})) for n in CHAINS}
            try:
                score(card, pairs)
                check(False, f"refused: {label}")
            except Refused as e:
                check(why in str(e), f"refused: {label} ({str(e)[:90]})")
        root = tmp / "noE"
        pairs = {n: st_chain(root, n, {}) for n in CHAINS}
        lp = Path(pairs["W_35"][1]) / "log.phaseClotAxisymmetricFluid"
        lp.write_text(re.sub(r" minBoundCell=\S+", "", lp.read_text()))
        try:
            score(card, pairs)
            check(False, "refused: a session-2 log without minBoundCell")
        except Refused as e:
            check("predates S27" in str(e), f"refused: a session-2 log without minBoundCell ({str(e)[:80]})")
        # the exit codes, through main
        cp = tmp / "card.json"
        cp.write_text(json.dumps(card))
        for label, i, want in (("all pass", 0, 0), ("a FAIL", 1, 1), ("a PRICING-MISS", 8, 3), ("an INCOMPLETE", 16, 1)):
            pr = tmp / f"case{i}"
            argv = [sys.executable, "-B", str(Path(__file__).resolve()), "--card", str(cp)]
            for n, tag in (("W_35", "35"), ("W_281", "281")):
                argv += [f"--s1-{tag}", str(pr / n / "s1"), f"--s2-{tag}", str(pr / n / "s2")]
            rc = subprocess.run(argv, capture_output=True, text=True).returncode
            check(rc == want, f"main: {label} exits {want} (got {rc})")
        rc = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--card", str(cp), "--s1-35", str(tmp / "ref0" / "W_35" / "s1"),
                             "--s2-35", str(tmp / "ref0" / "W_35" / "s2")], capture_output=True, text=True).returncode
        check(rc == 2, f"main: a refused input exits 2 (got {rc})")
    print(f"SELF-TEST: {'PASS' if not fails else 'FAIL (' + str(len(fails)) + ')'}")
    return 0 if not fails else 1


# ---- the planted defects: each must make --self-test exit non-zero; the no-op must pass ------------------------------------
PLANTS = (
    ("no-op (identity)", "GHOST_Q, GHOST_REF_THETA, GHOST_SHARE = 0.999, 10.0, 0.05", "GHOST_Q, GHOST_REF_THETA, GHOST_SHARE = 0.999, 10.0, 0.05"),
    ("G3: the logged -1 (theta <= 0) counts as a ghost", "refth != -1.0 and refth >= GHOST_REF_THETA", "(refth == -1.0 or refth >= GHOST_REF_THETA)"),
    ("G3: 1e300 is not a ghost", "refth != -1.0 and refth >= GHOST_REF_THETA", "refth != -1.0 and GHOST_REF_THETA <= refth < 1e299"),
    ("G3: the 5% line at 10%", "GHOST_SHARE = 0.999, 10.0, 0.05", "GHOST_SHARE = 0.999, 10.0, 0.10"),
    ("G3: every step of the log, not the window", "    rows = dt_rows(s2, a, b)\n", "    rows = dt_rows(s2, -1.0, 1.0)\n"),
    ("G1: the speed band +-100%", '"speed_band": 0.10', '"speed_band": 1.00'),
    ("centroid: the y component", "    x = [c[0] for qi, c", "    x = [c[1] for qi, c"),
    ("centroid: unweighted (q < 0.5 cells count 1)", "w = [(1.0 - qi) * v for qi, v", "w = [v for qi, v"),
    ("median dt: the mean", "    med = statistics.median(dts)\n", "    med = statistics.mean(dts)\n"),
    ("median dt: below the line is always a pricing miss", 'v = "FAIL" if share > GHOST_SHARE else "PRICING-MISS"', 'v = "PRICING-MISS"'),
    ("Q/Q0: Q_in not divided by Q0", "[(t, v / q0) for t, v in", "[(t, v) for t, v in"),
    ("G2: no 1-ms rise test", "ok = top <= c[\"q_line\"] and rise <= c[\"q_rise\"]", "ok = top <= c[\"q_line\"]"),
    ("G2: the decay from t = 0, not 28.40 ms", 'a, b = (1e3 * x - c["origin_ms"] for x', 'a, b = (1e3 * x for x'),
    ("G4: the LAST full write", 'fringe_share(s2, fw[0][1], phi0, chi)', 'fringe_share(s2, fw[-1][1], phi0, chi)'),
    ("G4: the restored write counts", "if t > t_r + T_TOL]", "if t >= t_r - T_TOL]"),
    ("G4: the 2x line at 20x", "FRINGE_FACTOR = 2.0", "FRINGE_FACTOR = 20.0"),
    ("G5: nan lines ignored", 'g["G5"] = ("PASS" if not nan and not bad', 'g["G5"] = ("PASS" if not bad'),
    ("G5: SPD read as beMinMinor > -1", "m is None or not m > 0]", "m is None or not m > -1]"),
)


def plant() -> int:
    src = Path(__file__).resolve().read_text()
    cut = src.index("\nPLANTS = (")
    head, tail = src[:cut], src[cut:]                 # the anchors are matched in the code above PLANTS, never in the table
    bad = []
    with tempfile.TemporaryDirectory(prefix="s27-plant-") as tmp:
        sd = Path(tmp) / "scripts"
        sd.mkdir()
        (sd / "s262_wideclot_compare.py").symlink_to(REPO / "scripts" / "s262_wideclot_compare.py")
        for label, old, new in PLANTS:
            if head.count(old) != 1:
                bad.append(f"{label}: the anchor occurs {head.count(old)} times")
                print(f"  ANCHOR {label}: {head.count(old)} occurrences")
                continue
            body = head.replace(old, new, 1) + tail
            p = sd / "s27_planted.py"
            p.write_text(body)
            done = subprocess.run([sys.executable, "-B", str(p), "--self-test"], capture_output=True, text=True)
            rc, out = done.returncode, done.stdout
            want_zero = old == new
            # a planted defect must be CAUGHT by a check (the self-test's own verdict), never by a crash (a traceback also exits 1)
            ok = (rc == 0 and "SELF-TEST: PASS" in out) if want_zero else (rc == 1 and "SELF-TEST: FAIL" in out)
            first = next((ln.strip()[5:95] for ln in out.splitlines() if ln.strip().startswith("FAIL ")), "")
            print(f"  {'ok  ' if ok else 'MISS'} {label}: self-test exit {rc} ({'must pass' if want_zero else 'must fail'}){'; first: ' + first if first else ''}")
            if not ok:
                bad.append(label)
    print(f"PLANT: {'PASS' if not bad else 'FAIL ' + str(bad)} ({len(PLANTS) - 1} defects + the no-op)")
    return 0 if not bad else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--card")
    for a in ("s1-35", "s2-35", "s1-281", "s2-281"):
        ap.add_argument(f"--{a}")
    ap.add_argument("--json")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--plant", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    if args.plant:
        return plant()
    try:
        if not args.card:
            raise Refused("--card is required")
        return run(args)
    except Refused as e:
        print(f"REFUSED: {e}")
        return 2


if __name__ == "__main__":
    sys.exit(main())
