#!/usr/bin/env python3
"""BATCH 96 gates G1 and G2 of the late-slide probe (design research/designs/2026-11-24-probe-late-slide.md rev. 1 section 5, as amended by rev. 1a items 5-7).

Run by the notebook between launch 96/1 (CTRL37_G and A_FT0_G, 50 steps each from D's write 1370) and launch 96/2 (CTRL37, then A_FT0). It reads the two solver logs and prints one
line per check, then ONE decision line, and exits:
    0   launch 96/2 with CTRL37 and A_FT0       (G1 PASS or INDETERMINATE, G2 PASS or INDETERMINATE)
    10  launch 96/2 with CTRL37 ONLY            (G1 PASS or INDETERMINATE, G2 FAIL: the measuring arm is not launched)
    2   launch nothing                           (G1 FAIL, a log missing, unreadable or holding a FatalError, or any error of this script: argparse exits 2 too)

G1 (identity; CTRL37_G against D's own log, D = run 20261120-205849, child MCA_TT_S36_R18, the values pinned below):
    first record step 1371; deltaT of steps 1371 and 1372 equal to D's to 1e-9 relative; r3Power within 1e-3 (PASS) / 5e-2 (INDETERMINATE) relative, else FAIL; rCF within 1e-4 and the tear counts
    within +-1, else INDETERMINATE. Any FAIL is exit 2.
G2 (A_FT0_G against CTRL37_G over the steps present, 50 expected; fewer than 20 lines is INDETERMINATE, rev. 1a item 7):
    (a) fringe events (newlyRuptured - newlyRupturedBulk) on every RUPTURE line of A_FT0_G must be 0, and sum(blocked) of its PHASE_CLOT_TEARGATE lines >= 200 (PASS), 50..200 (INDETERMINATE), < 50 (FAIL);
    (b) the median of dt_A / dt_C over steps 41-50 (the last 10 lines present when fewer than 41): >= 0.8 PASS, 0.38..0.8 INDETERMINATE, < 0.38 FAIL; the median over all steps is printed beside it.
    A G2 FAIL is exit 10.
Standard library only.
"""
from __future__ import annotations

import argparse
import math
import re
import statistics
import sys
from pathlib import Path

EXIT_BOTH, EXIT_CTRL_ONLY, EXIT_NONE = 0, 10, 2
FIRST_STEP = 1371
# D's own values (run 20261120-205849, preflight/.../runs/MCA_TT_S36_R18/log.phaseClotAxisymmetricFluid): PHASE_CLOT_DT L157360 / L157474 (deltaT), PHASE_CLOT_RUPTURE L157428 / L157546 (newlyRuptured,
# newlyRupturedBulk, rupturedContentFraction = rCF), PHASE_CLOT_S19 L157443 / L157561 (r3Power); design section 5 row G1.
D_PIN = {1371: {"deltaT": 3.4375000000000117e-05, "tears": 10, "bulk": 1, "rCF": 0.0028030449629328469, "r3Power": -2.216312958964133e-17},
         1372: {"deltaT": 4.0985576923077082e-05, "tears": 9, "bulk": 1, "rCF": 0.0028038419590107389, "r3Power": -2.2112214316183347e-17}}
DT_REL, R3_PASS, R3_INDET, RCF_REL, TEARS_ABS = 1e-9, 1e-3, 5e-2, 1e-4, 1
BLOCKED_PASS, BLOCKED_INDET = 200, 50
RATIO_PASS, RATIO_INDET = 0.8, 0.38
MIN_LINES, WINDOW, STEPS = 20, (41, 50), 50
PASS, INDET, FAIL = "PASS", "INDETERMINATE", "FAIL"
_RANK = {PASS: 0, INDET: 1, FAIL: 2}

_DT = re.compile(r"^PHASE_CLOT_DT step=(\d+) time=(\S+) deltaT=(\S+)")
_RUP = re.compile(r"^PHASE_CLOT_RUPTURE time=(\S+) .*?newlyRuptured=(\d+) newlyRupturedBulk=(\d+) rupturedContentFraction=(\S+)")
_S19 = re.compile(r"^PHASE_CLOT_S19 time=\S+ step=(\d+) .*?r3Power=(\S+)")
_GATE = re.compile(r"^PHASE_CLOT_TEARGATE time=(\S+) blocked=(\d+)")
_FATAL = re.compile(r"FOAM FATAL (IO )?ERROR|FatalError|Floating point exception|Segmentation fault")


def parse_log(text: str) -> dict:
    """{'steps': {step: {deltaT, tears, bulk, rCF, r3Power, blocked}} in log order (first record of a step wins), 'order': [steps], 'fatal': first fatal line or None}."""
    steps, order, cur, t_cur, fatal = {}, [], None, None, None
    for line in text.splitlines():
        if fatal is None and _FATAL.search(line):
            fatal = line.strip()[:160]
        m = _DT.match(line)
        if m:
            n = int(m.group(1))
            cur, t_cur = (None, None) if n in steps else (steps.setdefault(n, {"deltaT": float(m.group(3))}), m.group(2))
            if cur is not None:
                order.append(n)
            continue
        if cur is None:
            continue
        m = _RUP.match(line)
        if m and m.group(1) == t_cur and "tears" not in cur:
            cur.update(tears=int(m.group(2)), bulk=int(m.group(3)), rCF=float(m.group(4)))
            continue
        m = _GATE.match(line)
        if m and m.group(1) == t_cur and "blocked" not in cur:
            cur["blocked"] = int(m.group(2))
            continue
        m = _S19.match(line)
        if m and int(m.group(1)) in steps and "r3Power" not in steps[int(m.group(1))]:
            try:
                steps[int(m.group(1))]["r3Power"] = float(m.group(2))
            except ValueError:
                pass
    return {"steps": steps, "order": order, "fatal": fatal}


def _rel(a: float, b: float) -> float:
    return abs(a - b) / abs(b) if b else (0.0 if a == b else math.inf)


def _worst(levels) -> str:
    return max(levels, key=lambda s: _RANK[s], default=PASS)


def g1(ctrl: dict) -> tuple[str, list[str]]:
    out, levels = [], []

    def put(level: str, text: str) -> None:
        levels.append(level)
        out.append(f"G1 {text}: {level}")
    if ctrl["fatal"]:
        put(FAIL, f"CTRL37_G log holds a fatal line ({ctrl['fatal']!r})")
    first = ctrl["order"][0] if ctrl["order"] else None
    put(PASS if first == FIRST_STEP else FAIL, f"first record is step {first} (want {FIRST_STEP}: the restart is D's write 1370)")
    for n, pin in D_PIN.items():
        rec = ctrl["steps"].get(n)
        if rec is None:
            put(FAIL, f"step {n} absent from the CTRL37_G log")
            continue
        r = _rel(rec["deltaT"], pin["deltaT"])
        put(PASS if r <= DT_REL else FAIL, f"deltaT step {n} {rec['deltaT']!r} vs D {pin['deltaT']!r} (rel {r:.3g}, limit {DT_REL:g})")
        if "r3Power" in rec:
            r = _rel(rec["r3Power"], pin["r3Power"])
            put(PASS if r <= R3_PASS else INDET if r <= R3_INDET else FAIL, f"r3Power step {n} {rec['r3Power']!r} vs D {pin['r3Power']!r} (rel {r:.3g}, limits {R3_PASS:g} / {R3_INDET:g})")
        else:
            put(INDET, f"r3Power step {n} NOT LOGGED (not computable)")
        if "rCF" in rec:
            r = _rel(rec["rCF"], pin["rCF"])
            put(PASS if r <= RCF_REL else INDET, f"rCF step {n} {rec['rCF']!r} vs D {pin['rCF']!r} (rel {r:.3g}, limit {RCF_REL:g})")
            ok = abs(rec["tears"] - pin["tears"]) <= TEARS_ABS and abs(rec["bulk"] - pin["bulk"]) <= TEARS_ABS
            put(PASS if ok else INDET, f"tears step {n} {rec['tears']}/{rec['bulk']} (newlyRuptured/bulk) vs D {pin['tears']}/{pin['bulk']} (limit +-{TEARS_ABS})")
        else:
            put(INDET, f"rCF and tear counts step {n} NOT LOGGED (not computable)")
    return _worst(levels), out


def g2(ctrl: dict, arm: dict) -> tuple[str, list[str]]:
    out, levels = [], []

    def put(level: str, text: str) -> None:
        levels.append(level)
        out.append(f"G2 {text}: {level}")
    if arm["fatal"]:
        put(FAIL, f"A_FT0_G log holds a fatal line ({arm['fatal']!r}): the key does not run")
    if not arm["order"] or arm["order"][0] != FIRST_STEP:
        put(FAIL, f"A_FT0_G first record is step {arm['order'][0] if arm['order'] else None} (want {FIRST_STEP})")
        return FAIL, out
    both = [n for n in arm["order"] if n in ctrl["steps"] and n < FIRST_STEP + STEPS]      # the gate children stop at step 1420; a watcher overshoot is not read
    n_lines = len(both)
    if n_lines < MIN_LINES:
        put(INDET, f"only {n_lines} matched step lines in the two logs (rev. 1a item 7: fewer than {MIN_LINES} is INDETERMINATE)")
        return _worst(levels), out
    fringe = [(n, arm["steps"][n]["tears"] - arm["steps"][n]["bulk"]) for n in both if "tears" in arm["steps"][n]]
    leaks = [(n, k) for n, k in fringe if k != 0]
    put(FAIL if leaks or len(fringe) != n_lines else PASS, f"(a) fringe events newlyRuptured - newlyRupturedBulk over {len(fringe)} of {n_lines} RUPTURE lines: {len(leaks)} lines nonzero {leaks[:5]}")
    blocked = sum(arm["steps"][n].get("blocked", 0) for n in both)
    put(PASS if blocked >= BLOCKED_PASS else INDET if blocked >= BLOCKED_INDET else FAIL,
        f"(a) sum(blocked) over {n_lines} steps = {blocked} ({sum(1 for n in both if 'blocked' in arm['steps'][n])} PHASE_CLOT_TEARGATE lines; limits {BLOCKED_PASS} / {BLOCKED_INDET})")
    ratio = [arm["steps"][n]["deltaT"] / ctrl["steps"][n]["deltaT"] for n in both]
    lo, hi = WINDOW
    win = ratio[lo - 1:hi] if n_lines >= lo else ratio[-10:]
    med, med_all = statistics.median(win), statistics.median(ratio)
    put(PASS if med >= RATIO_PASS else INDET if med >= RATIO_INDET else FAIL,
        f"(b) median dt_A/dt_C over {'steps ' + str(lo) + '-' + str(min(hi, n_lines)) if n_lines >= lo else 'the last ' + str(len(win)) + ' lines'} = {med:.4f} (limits {RATIO_PASS} / {RATIO_INDET}); over all {n_lines} steps {med_all:.4f}, min {min(ratio):.4f}")
    return _worst(levels), out


def decide(ctrl_text: str | None, arm_text: str | None) -> tuple[int, list[str]]:
    """(exit code, the lines to print). A missing CTRL37_G log is exit 2; a missing A_FT0_G log is exit 10 (CTRL37 alone can still run)."""
    if ctrl_text is None:
        return EXIT_NONE, ["GATE exit 2: the CTRL37_G log is missing or unreadable: nothing is launched"]
    lines = []
    ctrl = parse_log(ctrl_text)
    v1, l1 = g1(ctrl)
    lines += l1 + [f"G1 verdict: {v1}"]
    if v1 == FAIL:
        return EXIT_NONE, lines + ["GATE exit 2: G1 FAIL (the build or the restart moves the state D resumed from): launch 96/2 is refused"]
    if arm_text is None:
        return EXIT_CTRL_ONLY, lines + ["G2 A_FT0_G log is missing or unreadable: FAIL", "GATE exit 10: G2 FAIL: launch CTRL37 only"]
    v2, l2 = g2(ctrl, parse_log(arm_text))
    lines += l2 + [f"G2 verdict: {v2}"]
    if v2 == FAIL:
        return EXIT_CTRL_ONLY, lines + ["GATE exit 10: G2 FAIL: the measuring arm is not launched, CTRL37 alone runs"]
    flag = " (G1 INDETERMINATE: CTRL37 against D reads as 'build + restart', CTRL36 attributes)" if v1 == INDET else ""
    return EXIT_BOTH, lines + [f"GATE exit 0: G1 {v1}, G2 {v2}: launch CTRL37 and A_FT0{flag}"]


def _read(path: Path | None) -> str | None:
    try:
        return None if path is None else path.read_text(errors="replace")
    except OSError:
        return None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ctrl", type=Path, required=True, help="log.phaseClotAxisymmetricFluid of CTRL37_G")
    ap.add_argument("--arm", type=Path, required=True, help="log.phaseClotAxisymmetricFluid of A_FT0_G")
    ap.add_argument("--exit-file", type=Path, default=None, help="write the exit code (one line) here; the notebook's launch_plan reads it for launch 96/2")
    args = ap.parse_args(sys.argv[1:] if argv is None else argv)
    try:
        code, lines = decide(_read(args.ctrl), _read(args.arm))
    except Exception as error:      # any failure of the gate itself launches nothing
        code, lines = EXIT_NONE, [f"GATE exit 2: the gate script failed ({error!r}): nothing is launched"]
    print("\n".join(lines))
    if args.exit_file is not None:
        args.exit_file.write_text(f"{code}\n")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
