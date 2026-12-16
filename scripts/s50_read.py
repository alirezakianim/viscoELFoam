#!/usr/bin/env python3
"""S50 (design research/designs/2026-12-15-S50-intact-flank-layer.md rev. 2.2 section 9; OI-160 D10): the pre-registered gates G0-G8 and the readings of the h/2h option
matrix. Standard library only. Sim times in s (12.1 / 24.2 / 36.3 ms = 0.0121 / 0.0242 / 0.0363). Per-run numbers come from the run's log (`arm`); the outcome readings of G5-G7
(content past the tip in points, centroid in vessel mm, inlet flow in points of Q0) are report 26's readings and are given per arm, not recomputed here.

    s50_read.py arm <log> [--end 0.0363]   one run: cumulative eventContent at the three times; G3 (share of same-cell stretch gaps of 5 steps or fewer, events to --end); G8 (max R over
                                          stretch rows to --end, its 95 % point, max R over all rows to --end and the number of volumetric/both rows: the FAIL clause reads these two); the cut-through reading when the rows carry s50S (option arms)
    s50_read.py gates <json>               the matrix: {"arms": {"h_today": [arm, ...], "h_option": [...], "2h_today": [...], "2h_option": [...]}} each arm the `arm` JSON plus
                                          {"outcome": {"tip": [3], "centroid": [3], "flow": [3]}}; prints G0-G8, NOT READABLE and the G2 / G6 / cut-through readings; exit 3 on any FAIL
    s50_read.py self-test                  a passing matrix passes; each gate fails on its own planted input (one per gate)
EXIT: 0 PASS; 3 FAIL; 2 bad usage, a missing input, or a log `arm` refuses (no solver lines, or its last `Time = ` line short of --end: report 45 F3).
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

TIMES = (0.0121, 0.0242, 0.0363)
# section 9, every number pasted from the design table (bands are on the ratio 2h/h)
G0_BAND = ((1.481, 1.635), (1.483, 1.692), (1.464, 1.624))       # today's pair range, na35 out:40
G1_BAND = ((0.929, 1.077), (0.887, 1.127), (0.942, 1.062))       # the upper edge is the NOT READABLE limit on the option's same-mesh max/min (38 L39, 41 row 2)
G2_PREDICTED = {"k = 0": (1.342, 1.414, 1.306), "measured retention": (1.778, 1.935, 1.847), "k = 1": (1.940, 2.162, 2.089)}
G3_MAX_SHARE, G3_GAP_STEPS = 0.05, 5
G4_BAND = {"h": (0.94, 1.06), "2h": (0.89, 1.13)}
G5_TOL, G6_TOL, G7_TOL = 0.84, 0.044, 3.5                        # points past the tip; vessel mm; points of Q0 (report 26 t.1-t.3)
G8_RC = 21.95
G8_TODAY_P95 = {"E": 2.18, "H_P": 2.21, "2H": 1.93, "2H_P": 1.75, "2H_DT": 1.90}
CUT_KEPT = 0.05
KV = re.compile(r"(\w+)=(\S+)")
TIME_LINE = re.compile(r"(?m)^Time = ([-+0-9.eE]+)s?\s*$")      # OF-13's step line, `Time = 0.07263666667s` (W86_M22_E's log, run 20261211-142224)
REACH_RTOL = 1e-9          # the last step line must reach --end to this relative tolerance (Time prints 10 digits)


def _num(s: str) -> float:
    return float(s)


def arm(log_text: str, end: float = TIMES[-1]) -> dict:
    """one run's log -> the per-run numbers of G1/G4 (cumulative eventContent), G3, G8 and the cut-through reading"""
    cum, steps, n_rup = [0.0, 0.0, 0.0], [], 0
    rows = []
    for ln in log_text.splitlines():
        if ln.startswith("PHASE_CLOT_RUPTURE "):
            d = dict(KV.findall(ln))
            if "eventContent" not in d or "time" not in d:
                continue
            n_rup += 1
            t, ev = _num(d["time"]), _num(d["eventContent"])
            for k, T in enumerate(TIMES):
                if t <= T * (1 + 1e-12):
                    cum[k] += ev
        elif ln.startswith("PHASE_CLOT_S23_EVENT "):
            d = dict(KV.findall(ln))
            rows.append(d)
    if n_rup == 0:
        raise ValueError("no PHASE_CLOT_RUPTURE line with time= and eventContent=: not a solver log of this build")
    # report 45 F3: a run that stopped before --end reads as a result (cumulative content frozen, G3/G8 pass, G4 'effect'): refused, never read
    reached = max((float(x) for x in TIME_LINE.findall(log_text)), default=None)
    if reached is None or not reached >= end * (1 - REACH_RTOL):
        raise ValueError(f"the log reaches t = {reached} s (its last `Time = ` line), short of --end {end} s: a run that stopped early is not an arm (no gate is read from it)")
    to_end = [r for r in rows if _num(r["time"]) <= end * (1 + 1e-12)]
    stretch = [r for r in to_end if r.get("branch") == "stretch"]
    last, gaps = {}, []
    for r in stretch:
        c, s = int(r["cell"]), int(r["step"])
        if c in last:
            gaps.append(s - last[c])
        last[c] = s
    Rs = sorted(_num(r["R"]) for r in stretch if _num(r["R"]) >= 0)
    p95 = Rs[min(len(Rs) - 1, int(0.95 * (len(Rs) - 1) + 0.5))] if Rs else None
    # G8's FAIL clause reads every row: a volumetric/both row is R >= Rc by definition and a stretch row never is (networkPressureKernel.H volumetricTear; tearLaw)
    R_all = [_num(r["R"]) for r in to_end if _num(r["R"]) >= 0]
    out = {"reached_s": reached, "cum_event_content": cum, "events_to_end": len(to_end), "stretch_events_to_end": len(stretch),
           "g3_gaps": len(gaps), "g3_short": sum(1 for g in gaps if g <= G3_GAP_STEPS),
           "g3_share": (sum(1 for g in gaps if g <= G3_GAP_STEPS) / len(gaps)) if gaps else None,
           "g3_median_gap_steps": sorted(gaps)[len(gaps) // 2] if gaps else None,
           "g8_max_R": Rs[-1] if Rs else None, "g8_p95_R": p95, "g8_max_R_all_rows": max(R_all) if R_all else None,
           "volumetric_events_to_end": sum(1 for r in to_end if r.get("branch") in ("volumetric", "both")),
           "option": any("s50S" in r for r in rows)}
    if out["option"]:
        out["cut_through"] = cut_through(stretch)
    return out


def cut_through(stretch: list) -> dict:
    """38 L52: over cells with at least one event, the share whose kept intact fraction prod(1 - s) is 0.05 or less, at each time; for those, n and the time first event -> cut"""
    res = []
    for T in TIMES:
        kept, first, cut = {}, {}, {}
        for r in stretch:
            t = _num(r["time"])
            if t > T * (1 + 1e-12):
                continue
            c, s = int(r["cell"]), _num(r["s50S"])
            first.setdefault(c, t)
            kept[c] = kept.get(c, 1.0) * (1.0 - s if s < 1 else 0.0)
            if kept[c] <= CUT_KEPT and c not in cut:
                cut[c] = t - first[c]
        res.append({"cells": len(kept), "cut": len(cut), "share": (len(cut) / len(kept)) if kept else None,
                    "time_to_cut_median_ms": 1e3 * sorted(cut.values())[len(cut) // 2] if cut else None})
    return {"per_time": res}


def _mean(xs):
    return sum(xs) / len(xs)


def _ratio_of_means(a: list, b: list, k: int):
    ma, mb = _mean([x["cum_event_content"][k] for x in a]), _mean([x["cum_event_content"][k] for x in b])
    return ma / mb if mb > 0 else None


def _maxmin(arms: list, k: int):
    v = [x["cum_event_content"][k] for x in arms]
    return max(v) / min(v) if min(v) > 0 else None


def _pair_rule(h: list, t: list, key: str, k: int, tol: float) -> dict:
    """report 26's rule (36 f.7 a): D = |mean h - mean 2h|; FAIL iff D > tol AND D > max(S_h, S_2h), S = the same-mesh spread (max - min)"""
    vh, vt = [x["outcome"][key][k] for x in h], [x["outcome"][key][k] for x in t]
    D = abs(_mean(vh) - _mean(vt))
    S = max(max(vh) - min(vh), max(vt) - min(vt))
    return {"D": D, "S": S, "fail": D > tol and D > S}


def gates(m: dict) -> tuple:
    A = m["arms"]
    for k in ("h_today", "h_option", "2h_today", "2h_option"):
        if not A.get(k):
            raise ValueError(f"arms.{k} is empty: every gate compares two meshes and two rules on the same build")
    out, fail = {}, []
    # G0: today's pair on this build reads today's range and passes G5
    g0 = []
    for k, (lo, hi) in enumerate(G0_BAND):
        r = _ratio_of_means(A["2h_today"], A["h_today"], k)
        g5 = _pair_rule(A["h_today"], A["2h_today"], "tip", k, G5_TOL)
        bad = r is None or not lo <= r <= hi or g5["fail"]
        g0.append({"t": TIMES[k], "ratio": r, "band": (lo, hi), "g5_today_fail": g5["fail"], "fail": bad})
        if bad: fail.append(f"G0 at {TIMES[k]}: the baseline moved with S49 and every band is void (ratio {r}, G5 today {'FAIL' if g5['fail'] else 'pass'})")
    out["G0"] = g0
    # NOT READABLE, then G1 and G4 where readable
    unread = []
    for k, (lo, hi) in enumerate(G1_BAND):
        mm = [_maxmin(A["h_option"], k), _maxmin(A["2h_option"], k)]
        if any(x is None or x > hi for x in mm):
            unread.append(k)
    out["not_readable_times"] = [TIMES[k] for k in unread]
    g1 = []
    for k, (lo, hi) in enumerate(G1_BAND):
        r = _ratio_of_means(A["2h_option"], A["h_option"], k)
        if k in unread:
            g1.append({"t": TIMES[k], "ratio": r, "verdict": "NOT READABLE"})
            continue
        bad = r is None or not lo <= r <= hi
        g1.append({"t": TIMES[k], "ratio": r, "band": (lo, hi), "verdict": "FAIL" if bad else "pass"})
        if bad: fail.append(f"G1 at {TIMES[k]}: 2h/h {r} outside {lo}-{hi}: the torn amount still depends on the mesh")
    if len(unread) == len(TIMES):
        fail.append("G1 NOT READABLE at every time: no torn-amount result (recorded, stop)")
    out["G1"] = g1
    out["G2_reading"] = {"read": [_ratio_of_means(A["2h_option"], A["h_option"], k) for k in range(3)], "predicted": G2_PREDICTED, "gate": None}
    g4 = []
    for k in range(3):
        row = {"t": TIMES[k]}
        if k in unread:
            row["verdict"] = "NOT READABLE"; g4.append(row); continue
        none = []
        for mesh in ("h", "2h"):
            r = _ratio_of_means(A[f"{mesh}_option"], A[f"{mesh}_today"], k)
            lo, hi = G4_BAND[mesh]
            row[mesh] = r
            if r is None or r > hi:
                fail.append(f"G4 at {TIMES[k]} on {mesh}: option/today {r} above {hi}: the option tears MORE")
            elif r >= lo:
                none.append(mesh)
        if len(none) == 2:
            fail.append(f"G4 at {TIMES[k]}: none measurable on both meshes: the option did nothing")
        g4.append(row)
    out["G4"] = g4
    # G3, G8 per option arm (today's printed beside)
    rows = []
    for name in ("h_today", "h_option", "2h_today", "2h_option"):
        for i, a in enumerate(A[name]):
            v = a["g3_share"]
            rows.append({"arm": f"{name}[{i}]", "g3_share": v})
            if name.endswith("option") and v is not None and v > G3_MAX_SHARE:
                fail.append(f"G3 on {name}[{i}]: g3_share {v} (a step rate: share of gaps <= 5 steps above 0.05)")
    out["G3"] = rows
    # G8: the reading is max R over stretch rows; the FAIL clause is any row (any branch) with R >= Rc, or any volumetric/both row (its R prints -1 when theta = 0)
    rows = []
    for name in ("h_today", "h_option", "2h_today", "2h_option"):
        for i, a in enumerate(A[name]):
            v, n_vol = a["g8_max_R_all_rows"], a["volumetric_events_to_end"]
            rows.append({"arm": f"{name}[{i}]", "g8_max_R": a["g8_max_R"], "g8_max_R_all_rows": v, "volumetric_events_to_end": n_vol})
            if name.endswith("option") and ((v is not None and v >= G8_RC) or n_vol > 0):
                fail.append(f"G8 on {name}[{i}]: max R over all rows {v}, volumetric/both rows {n_vol} (R >= Rc 21.95: the volumetric branch)")
    out["G8"] = rows
    for gate, key, tol in (("G5", "tip", G5_TOL), ("G7", "flow", G7_TOL)):
        rows = []
        for k in range(3):
            o = _pair_rule(A["h_option"], A["2h_option"], key, k, tol)
            tdy = _pair_rule(A["h_today"], A["2h_today"], key, k, tol)
            rows.append({"t": TIMES[k], "option": o, "today": tdy})
            if o["fail"] and not tdy["fail"]:
                fail.append(f"{gate} at {TIMES[k]}: the option pair fails (D {o['D']:.4g} > {tol} and > spread {o['S']:.4g}) where the same build's today pair passes")
        out[gate] = rows
    out["G6_reading"] = [{"t": TIMES[k], **_pair_rule(A["h_option"], A["2h_option"], "centroid", k, G6_TOL), "tolerance": G6_TOL} for k in range(3)]
    for r in out["G6_reading"]:
        r.pop("fail")
    out["cut_through_reading"] = {name: [a.get("cut_through") for a in A[name]] for name in ("h_option", "2h_option")}
    return out, fail


def _fake_arm(c, tip=(50.0, 55.0, 60.0), cen=(1.0, 1.1, 1.2), flow=(90.0, 80.0, 70.0), g3=0.0, R=3.0):
    return {"cum_event_content": list(c), "g3_share": g3, "g8_max_R": R, "g8_max_R_all_rows": R, "volumetric_events_to_end": 0, "outcome": {"tip": list(tip), "centroid": list(cen), "flow": list(flow)}}


def _passing() -> dict:
    h = (1.0, 2.0, 3.0)
    return {"arms": {"h_today": [_fake_arm(h), _fake_arm([x * 1.01 for x in h])],
                     "2h_today": [_fake_arm([x * 1.55 for x in h]), _fake_arm([x * 1.56 for x in h])],
                     "h_option": [_fake_arm([x * 0.70 for x in h]), _fake_arm([x * 0.705 for x in h])],
                     "2h_option": [_fake_arm([x * 0.70 for x in h]), _fake_arm([x * 0.702 for x in h])]}}


def self_test() -> int:
    import copy
    bad = 0
    _, f = gates(_passing())
    ok = not f
    print(("PASS " if ok else "FAIL ") + "control: a matrix inside every band passes" + ("" if ok else f": {f}"))
    bad += not ok

    def plant(name, edit, want):
        nonlocal bad
        m = copy.deepcopy(_passing())
        edit(m["arms"])
        _, f = gates(m)
        ok = any(x.startswith(want) for x in f)
        print(("PASS " if ok else "FAIL ") + f"planted `{name}` fails {want}" + (f": {[x for x in f if x.startswith(want)][0][:100]}" if ok else f": got {f}"))
        bad += not ok

    def scale(arms, key, fac, k=None):
        for a in arms[key]:
            a["cum_event_content"] = [x * fac if k is None or i == k else x for i, x in enumerate(a["cum_event_content"])]
    plant("today's 2h/h moved below its range", lambda A: scale(A, "2h_today", 0.9), "G0")
    plant("option 2h/h above the band at 24.2 ms", lambda A: scale(A, "2h_option", 1.2, 1), "G1")
    plant("option arms 20 % apart on 2h at every time (NOT READABLE everywhere)", lambda A: A["2h_option"][1].__setitem__("cum_event_content", [x * 1.2 for x in A["2h_option"][1]["cum_event_content"]]), "G1 NOT READABLE")
    plant("option tears MORE on h", lambda A: (scale(A, "h_option", 1.6), scale(A, "2h_option", 1.6)), "G4")
    plant("option did nothing (option = today on both meshes)", lambda A: (A.__setitem__("h_option", copy.deepcopy(A["h_today"])), A.__setitem__("2h_option", copy.deepcopy(A["2h_today"]))), "G4")
    plant("a step rate on one 2h option arm", lambda A: A["2h_option"][0].__setitem__("g3_share", 0.06), "G3")
    plant("R at Rc on one h option arm", lambda A: A["h_option"][1].__setitem__("g8_max_R_all_rows", 21.95), "G8")
    plant("option pair 2 points apart past the tip, spread 0", lambda A: [a["outcome"]["tip"].__setitem__(2, 62.0) for a in A["2h_option"]], "G5")
    plant("option pair 5 points of Q0 apart, spread 0", lambda A: [a["outcome"]["flow"].__setitem__(0, 95.0) for a in A["2h_option"]], "G7")
    # the log reader on a real line shape (copied from W86_M22_E's log, 20261211-142224), and the option keys of this build
    log = ("Time = 0.0364s\n"
           "PHASE_CLOT_RUPTURE time=0.0005 criticalStretch=1.8 eventContent=2e-12\n"
           "PHASE_CLOT_S23_EVENT time=0.00053375076581183446 step=58 cell=71260 x=-2.3e-05 y=-3.0e-05 branch=stretch R=1.576358690097208 theta=0.00015 ref=0.00024 ind=0.00033 dStarBefore=0.1258 d=0.0331 s50S=0.7 s50HP=6e-07\n"
           "PHASE_CLOT_RUPTURE time=0.013 criticalStretch=1.8 eventContent=1e-12\n"
           "PHASE_CLOT_S23_EVENT time=0.013 step=61 cell=71260 x=0 y=0 branch=stretch R=2.0 theta=0.0001 ref=0.0002 ind=0.0002 dStarBefore=0.7 d=0.1 s50S=0.7 s50HP=6e-07\n"
           "PHASE_CLOT_S23_EVENT time=0.014 step=70 cell=71260 x=0 y=0 branch=stretch R=2.5 theta=0.0001 ref=0.0002 ind=0.0002 dStarBefore=0.91 d=0.1 s50S=0.7 s50HP=6e-07\n")
    a = arm(log)
    ok = (all(math.isclose(x, y, rel_tol=1e-12) for x, y in zip(a["cum_event_content"], [2e-12, 3e-12, 3e-12])) and a["g3_gaps"] == 2 and a["g3_short"] == 1 and a["g3_share"] == 0.5 and a["g8_max_R"] == 2.5
          and a["option"] and a["cut_through"]["per_time"][0]["cut"] == 0 and a["cut_through"]["per_time"][1]["cut"] == 1)
    print(("PASS " if ok else "FAIL ") + f"log reader: cumulative content, gaps (3 and 9 steps), max R and the cut-through (one event to 12.1 ms: kept 0.3; three to 24.2 ms: 0.3^3 = 0.027 <= 0.05): {a if not ok else ''}")
    bad += not ok
    # G8 on planted logs through arm(): volumetric/both rows (the solver's branch= print) must fail G8 though every stretch row is below Rc (report 43 B1)
    ev = "PHASE_CLOT_S23_EVENT time={t} step={n} cell=5 x=0 y=0 branch={b} R={R} theta=0.0001 ref=0.0002 ind=0.0002 dStarBefore=0.7 d=0.1 s50S=0.7 s50HP=6e-07\n"
    head = "PHASE_CLOT_RUPTURE time=0.0005 criticalStretch=1.8 eventContent=2e-12\n" + ev.format(t=0.001, n=10, b="stretch", R=2.1) + "Time = 0.06s\n"
    for name, extra in (("volumetric R=23.5 and both R=30.5", ev.format(t=0.02, n=200, b="volumetric", R=23.5) + ev.format(t=0.03, n=300, b="both", R=30.5)),
                        ("volumetric with R printed -1 (theta = 0)", ev.format(t=0.02, n=200, b="volumetric", R=-1))):
        a = arm(head + extra)
        m = copy.deepcopy(_passing())
        m["arms"]["h_option"][1].update({k: a[k] for k in ("g8_max_R", "g8_max_R_all_rows", "volumetric_events_to_end")})
        _, f = gates(m)
        ok = a["g8_max_R"] == 2.1 and any(x.startswith("G8") for x in f)
        print(("PASS " if ok else "FAIL ") + f"planted log `{name}` (stretch max 2.1) fails G8" + (f": {[x for x in f if x.startswith('G8')][0][:100]}" if ok else f": arm {a}, got {f}"))
        bad += not ok
    a = arm(head + ev.format(t=0.05, n=500, b="volumetric", R=23.5))
    ok = a["g8_max_R_all_rows"] == 2.1 and a["volumetric_events_to_end"] == 0
    print(("PASS " if ok else "FAIL ") + "a volumetric row after --end (50 ms > 36.3 ms) is not read by G8 (report only)" + ("" if ok else f": {a}"))
    bad += not ok
    try:
        arm("no solver lines\n"); ok = False
    except ValueError:
        ok = True
    print(("PASS " if ok else "FAIL ") + "a log with no PHASE_CLOT_RUPTURE line is refused")
    bad += not ok
    # report 45 F3: a log that stops short of --end is refused, not read; one that reaches it (to REACH_RTOL) is read
    for name, txt, end, want in (("stopped at 20 ms, --end 36.3 ms", log.replace("Time = 0.0364s", "Time = 0.02s"), 0.0363, "short of --end"),
                                 ("no `Time = ` line at all", log.replace("Time = 0.0364s\n", ""), 0.0363, "short of --end")):
        try:
            arm(txt, end); ok = False; why = "read"
        except ValueError as e:
            ok, why = want in str(e), str(e)
        print(("PASS " if ok else "FAIL ") + f"planted log `{name}` is refused" + ("" if ok else f": {why}"))
        bad += not ok
    a = arm(log.replace("Time = 0.0364s", "Time = 0.03629999999s"), 0.0363)
    ok = a["reached_s"] == 0.03629999999
    print(("PASS " if ok else "FAIL ") + "a log whose last step is 0.0363 s to 10 printed digits reaches --end 0.0363" + ("" if ok else f": {a}"))
    bad += not ok
    print("s50_read self-test:", f"FAILED ({bad})" if bad else "the control passes; each gate fails on its planted input; the reader reads its lines")
    return 3 if bad else 0


def main(argv: list) -> int:
    if not argv:
        print(__doc__); return 2
    if argv[0] == "self-test":
        return self_test()
    if argv[0] == "arm" and len(argv) >= 2:
        end = float(argv[argv.index("--end") + 1]) if "--end" in argv else TIMES[-1]
        p = Path(argv[1])
        if not p.is_file():
            print(f"no such log {p}"); return 2
        try:
            print(json.dumps(arm(p.read_text(errors="replace"), end), indent=1)); return 0
        except ValueError as e:
            print(f"REFUSED {p}: {e}"); return 2
    if argv[0] == "gates" and len(argv) == 2:
        out, fail = gates(json.loads(Path(argv[1]).read_text()))
        print(json.dumps(out, indent=1, default=str))
        for f in fail: print("FAIL " + f)
        print("S50 GATES", "FAILED" if fail else "PASSED"); return 3 if fail else 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
