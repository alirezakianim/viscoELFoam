#!/usr/bin/env python3
"""S28, the pre-registered gates: the scorer of design research/designs/2026-10-21-S28-torn-bound.md section 6 (Colab) as superseded
by amendment rev. 2.1 (R3, R4, R5, R9), amendment 2.2 (R5') and amendment 2.3 (P-churn, G-S28-safe's churn test). Docket research/investigations/20261021-0504-20261020-b86-l23-session2/
(numerics 16 built it). It runs nothing; it reads returned runs. The field and function-object readers are
scripts/s262_wideclot_compare.py's own (frame_obs, lambda1_obs, read_fo, load_card), and the fringe share is
scripts/s27_continuation_gates.py's fringe_share, imported unchanged. The movie-mark method is
research/investigations/20261021-0504-20261020-b86-l23-session2/probes/matched_time.py's.

usage:
  python3 -B scripts/s28_gates.py probe LOG                                  (LAUNCH 1, R5')
  python3 -B scripts/s28_gates.py dt RUN CHILD                               (G-S28-dt, R3)
  python3 -B scripts/s28_gates.py match S28RUN S27RUN CHILD [--card C]       (G-S28-M, R4 + R9)
  python3 -B scripts/s28_gates.py safe S28RUN S27RUN CHILD                   (G-S28-safe)
  python3 -B scripts/s28_gates.py envelope S1RUN S27RUN CHILD [--dump F]     (the lambda1 band's measurement, R4)
  python3 -B scripts/s28_gates.py fixtures S27RUN CHILD                      (writes scripts/fixtures/s28_s27_<CHILD>_*.log)
  python3 -B scripts/s28_gates.py --self-test
    RUN = a returned run (preflight/<stamp>-am2020-main-case: case-after-run-*/runs/<CHILD>/child.json and the tarball beside it) or
          a child case directory holding child.json. The child is CONFIRMED from child.json's child_id (a mismatch is REFUSED).
          Time directories absent from the unpacked tree are extracted from the run's tarball, member by member, to --work
          (default <tmp>/s28_gates_cache): 0/{Vc,Ccx,Ccy}, constant/phaseClotProperties, system/controlDict, postProcessing/*.dat,
          the log, and per time directory only q thetaC thetaH be ruptured w (never 0/C|0/c or NP|nP: macOS merges them).
exit 0 = every gate PASS; 1 = a FAIL or an INCOMPLETE gate; 2 = an input is missing or REFUSED.

THE GATES
  probe (R5'; the step ordinal k counts the PHASE_CLOT_DT lines of THIS log, 1-based: a restart keeps OpenFOAM's time index):
    P-safe   no nan/inf in any PHASE_CLOT_ line; every PHASE_CLOT_EULERIAN beMinMinor finite and > 0 (SPD).
    P-reach  at some k <= 50, dtNetDiff > min of the other applied CAPS on the same line (the .C L13698-13703 set less dtGrowth:
             dtFluidCo, dtElastic/1.01, dtBe/1.01, dtBeAcc, dtTransient, dtTransport, dtCarrier, dtMax). The binder= label is NOT read.
             dtGrowth (1.2 x the previous dt) is a rate limiter, not a cap (R5 "the binding cap (dtMax, or the next non-netDiff
             bound)"; s262's lock test excludes it too): with it, S27 W_35's do-nothing PASSES at k = 30, where a writeAlign dip to
             4.09e-6 s puts dtGrowth 4.91e-6 below dtNetDiff 1.66e-5 (numerics 16).
    P-rate   r_k = tornMaxDeltaA_k/deltaT_k (PHASE_CLOT_S23, the same line's deltaT; -1 = undefined, skipped):
             max r over k in [41, 50] <= 1.5 x max r over k in [2, 10]. A base max of 0 judges nothing (verification 19 G3): both
             maxima 0 is INCOMPLETE; a base of 0 under a late max > 0 is FAIL (the ratio is infinite).
    P-churn  (amendment 2.3) tornExitMaxDtRatio = deltaT x max over the cells leaving T of this step's rate x fac / 0.2 (PHASE_CLOT_S23;
             -1 = undefined, skipped): FAIL if any step's ratio > 1 (the bound's contract broken on a churned cell); else INCOMPLETE if
             the probe has 0 exits in total (R1 untested); else PASS. Reported: the max ratio and its step, the steps above 2.69
             (= 10/kappa, where |G| > 1 becomes admissible), and the gross exit and entry totals.
    A log without tornMaxDeltaA, or without any of tornExits / tornEntries / tornExitMaxDtRatio, on PHASE_CLOT_S23 is REFUSED (exit 2);
    so is a line whose three churn keys are not all -1 or all defined, or a ratio > 0 with 0 exits. Fewer than 50 steps without a
    P-safe FAIL is INCOMPLETE.
  dt (R3): W_281 median deltaT over t in [0.036, 0.048] s >= 1.0e-5; W_35 over [0.085, 0.093] s >= 2.5e-5; the median logged
    dtNetDiff over the same window >= 5e-5. A log ending before the window end is INCOMPLETE.
  match (R4 + R9; common = the same time directory name to 1e-9 s in both runs):
    M-movie  at every common movie mark (a time dir holding q) <= 0.048 s (W_281) / 0.093 s (W_35): |d centroid x| (s262 frame_obs's
             content-weighted X[0], matched_time.py's measure, the one the 0.15 band was set on) <= 0.15 um; |d front| <= 0.10 um; max over both mouths |d past| <= 0.002;
             |d Q/Q0| (the FO record nearest each mark, within 1e-4 s) <= 0.015 (W_281) / 0.010 (W_35).
    M-grow   per quantity, over the LAST 5 common marks: the offset rising strictly at each mark AND the last offset > its FLOOR
             FAILS. The floor (amendment 2.2 C2) = max(band/2, the neutral pair's largest offset for that child), fixed in GROW_FLOOR
             before any S28 data; lambda1's floor is LAMBDA_BAND/2.
    M-lambda core lambda1 max (s262 lambda1_obs: core = body cells > 2 eps from the theta/phi0 = 0.5 contour of THAT mark's own
             theta) only at common marks holding BOTH be and q: |d| <= LAMBDA_BAND; M-grow applies when >= 5 such marks exist.
    M-rupt   at every common full write holding ruptured (not the clock-stop write): n = #(theta/phi0 >= 0.5 and ruptured > 0.5);
             |n_S28 - n_S27| <= 3, and none of S28's in the core.
  safe: no nan/inf, SPD (as P-safe) on S28's log; at every common full write (w, thetaC, thetaH) the isSkel = 0 content share
    (s27 fringe_share) <= 2 x S27's. No common full write is INCOMPLETE.
    S-churn (amendment 2.3): P-churn's ratio > 1 test over the WHOLE cold-run log (every PHASE_CLOT_S23 line): FAIL if any step's
    tornExitMaxDtRatio > 1; INCOMPLETE if no step's churn is defined (every line -1: nothing judged); else PASS, with the same report.
    The keys are read and REFUSED as for the probe.
THE LAMBDA BAND (R4): 2 x the envelope max |d core lambda1 max| between session 1 (eefa7263) and S27 (6d55f62d) at their common
  be-and-q marks, both children pooled (envelope subcommand; numerics 16). Measured: see LAMBDA_ENVELOPE.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import statistics
import sys
import tarfile
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _load(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s262 = _load("s262_readers_for_s28", "scripts/s262_wideclot_compare.py")
s27 = _load("s27_gates_for_s28", "scripts/s27_continuation_gates.py")
Refused = s262.Refused
REFUSALS = (s262.Refused, s27.Refused)

# ---- the pre-registration -------------------------------------------------------------------------------------------------
CARD_DEFAULT = REPO / "research" / "investigations" / "20261018-2300-case-y-wide-clot-nofriction" / "b86_card.json"
FIXTURES = REPO / "scripts" / "fixtures"
T_TOL = 1e-9
PROBE_STEPS, BASE_WIN, LATE_WIN, RATE_RATIO = 50, (2, 10), (41, 50), 1.5
OTHER_BOUNDS = ("dtFluidCo", "dtElastic", "dtBe", "dtBeAcc", "dtTransient", "dtTransport", "dtCarrier", "dtMax")   # the CAPS; not dtGrowth
STRICT_MARGIN = {"dtElastic": 1.01, "dtBe": 1.01}          # dtBoundKernel.H L543 strictBoundMargin, .C L13698-13703
DT_GATE = {"W_281": {"window": (0.036, 0.048), "dt_line": 1.0e-5}, "W_35": {"window": (0.085, 0.093), "dt_line": 2.5e-5}}
NETDIFF_LINE = 5e-5
# amendment 2.3: the churn gate. FAIL above CHURN_LINE (dt ran past an exiting cell's own limit); steps above CHURN_G_LINE = 10/kappa
# (kappa <= 3.72, numerics 07; |G| > 1 admissible) are reported separately. Fixed before any S28 data.
CHURN_KEYS = ("tornExits", "tornEntries", "tornExitMaxDtRatio")
CHURN_LINE, CHURN_G_LINE = 1.0, 2.69
MIN_WINDOW_STEPS = 10
MATCH = {"W_281": {"end": 0.048, "bands": {"centroid_um": 0.15, "front_um": 0.10, "past": 0.002, "qq": 0.015}},
         "W_35": {"end": 0.093, "bands": {"centroid_um": 0.15, "front_um": 0.10, "past": 0.002, "qq": 0.010}}}
Q_NEAR = 1e-4
GROW_MARKS = 5
# Amendment 2.2 C2 (CE ruling on scorer 16): the M-grow floor per child and observable = max(band/2, the neutral pair's largest
# offset). The neutral pair is session 1 (eefa7263) vs S27 (6d55f62d): W_281 = 210948 vs 190936 (28 movie marks, 1-28 ms), printed
# in research/investigations/20261021-0504-20261020-b86-l23-session2/probes/nm16_live.txt (past 0.00123, centroid x 0.1053 um,
# Q/Q0 0.01272) and held EXACTLY in scripts/fixtures/s28_neutral_W_281.json (the values below; the 4-digit prints round DOWN past
# 0.0012300711 and centroid 0.1053236, which would leave the neutral pair itself FAILING). Constants, never recomputed from the
# judged pair. W_35: every floor stays at band/2 (its neutral maxima 0.0202 um, 1e-10, 0.00211 are all below band/2).
GROW_FLOOR = {"W_281": {"centroid_um": 0.10532358100980224, "front_um": 0.5 * 0.10, "past": 0.0012300710782321839,
                        "qq": 0.012719521846710408},
              "W_35": {"centroid_um": 0.5 * 0.15, "front_um": 0.5 * 0.10, "past": 0.5 * 0.002, "qq": 0.5 * 0.010}}
# R4, measured by numerics 16 (envelope subcommand, 2026-10-21): max |d core lambda1 max| between session 1 (eefa7263) and S27
# (6d55f62d) over their common be+q marks. W_281 (210948 vs 190936): 5/10/15/20/25 ms = 3e-6, 1.3e-5, 5.9e-5, 1.882e-3,
# 7.212e-3; W_35 (210937 vs 190942): 30/50 ms = 2e-6, 7.9e-5. Pooled max = W_281 at 25 ms. The band is 2x it (the placeholder 0.01
# is retired). None would REFUSE M-lambda.
LAMBDA_ENVELOPE = 0.007211764620540295
LAMBDA_BAND = 2.0 * LAMBDA_ENVELOPE
RUPTURE_TOL = 3
FRINGE_FACTOR = 2.0
NEED_FIELDS = ("q", "thetaC", "thetaH", "be", "ruptured", "w")
NEED_FILES = ("log.phaseClotAxisymmetricFluid", "child.json", "constant/phaseClotProperties", "system/controlDict",
              "0/Vc", "0/Ccx", "0/Ccy")


def verdict_exit(gates: list) -> int:
    return 0 if all(v == "PASS" for _, v, _ in gates) else 1


def show(title: str, gates: list) -> None:
    print(title)
    for g, v, d in gates:
        print(f"  {g:9s} {v:10s} {d}")
    print(f"VERDICT: {'PASS' if verdict_exit(gates) == 0 else 'FAIL/INCOMPLETE'}")


# ---- the log (streamed) ---------------------------------------------------------------------------------------------------
NAN_RE = re.compile(r"=(-?nan|-?inf)\b", re.I)


def read_log_lines(lines) -> dict:
    out = {"dt": [], "s23": [], "minor": [], "nan": []}
    for raw in lines:
        line = raw.decode("latin1") if isinstance(raw, bytes) else raw
        if not line.startswith("PHASE_CLOT_"):
            continue
        if NAN_RE.search(line):
            out["nan"].append(line[:160].rstrip())
        if line.startswith("PHASE_CLOT_DT "):
            out["dt"].append(s262._kv(line))
        elif line.startswith("PHASE_CLOT_S23 "):
            out["s23"].append(s262._kv(line))
        elif line.startswith("PHASE_CLOT_EULERIAN "):
            out["minor"].append(s262._kv(line).get("beMinMinor"))
    return out


def read_log(path: Path) -> dict:
    if not Path(path).is_file():
        raise Refused(f"{path}: no log")
    with open(path, "rb") as f:
        return read_log_lines(f)


def num(r: dict, key: str, where: str) -> float:
    if key not in r:
        raise Refused(f"{where}: no {key}")
    x = s262._num(r[key])
    if x is None:
        raise Refused(f"{where}: {key}={r[key]} is not finite")
    return x


def safe_log(lg: dict) -> tuple:
    if lg["nan"]:
        return "FAIL", f"{len(lg['nan'])} PHASE_CLOT_ lines with nan/inf; first: {lg['nan'][0][:100]}"
    if not lg["minor"]:
        return "INCOMPLETE", "no PHASE_CLOT_EULERIAN beMinMinor"
    bad = [m for m in lg["minor"] if s262._num(m) is None or not s262._num(m) > 0]
    if bad:
        return "FAIL", f"{len(bad)} PHASE_CLOT_EULERIAN lines with beMinMinor not finite > 0 (SPD); first {bad[0]}"
    return "PASS", f"no nan/inf; beMinMinor > 0 on {len(lg['minor'])} lines (min {min(float(m) for m in lg['minor']):.4g})"


# ---- probe (R5') ----------------------------------------------------------------------------------------------------------
def reach(dt_rows: list) -> tuple:
    """(verdict, detail): dtNetDiff > min(other applied bounds) at some ordinal k <= PROBE_STEPS, on the logged numbers."""
    for k, r in enumerate(dt_rows[:PROBE_STEPS], start=1):
        w = f"PHASE_CLOT_DT step {r.get('step')}"
        nd = num(r, "dtNetDiff", w)
        others = {b: num(r, b, w) / STRICT_MARGIN.get(b, 1.0) for b in OTHER_BOUNDS}
        bmin = min(others, key=others.get)
        if nd > others[bmin]:
            return "PASS", f"k={k} (step {r.get('step')}): dtNetDiff {nd:.4g} > {bmin} {others[bmin]:.4g} (label binder={r.get('binder')})"
    k = min(len(dt_rows), PROBE_STEPS)
    return "FAIL", f"dtNetDiff <= the smallest other applied bound at every k <= {k}"


def rate_rows(lg: dict) -> list:
    """[(k, r or None)] for k = 1..: r = tornMaxDeltaA/deltaT from PHASE_CLOT_S23, None when tornMaxDeltaA = -1."""
    out = []
    for k, (s, d) in enumerate(zip(lg["s23"], lg["dt"]), start=1):
        if s.get("step") != d.get("step"):
            raise Refused(f"PHASE_CLOT_S23 #{k} is step {s.get('step')}, PHASE_CLOT_DT #{k} is step {d.get('step')}: unpaired")
        if "tornMaxDeltaA" not in s:
            raise Refused(f"PHASE_CLOT_S23 step {s.get('step')} has no tornMaxDeltaA: the log predates the S28 R5 key (never passed)")
        a = num(s, "tornMaxDeltaA", f"PHASE_CLOT_S23 step {s.get('step')}")
        dt = num(s, "deltaT", f"PHASE_CLOT_S23 step {s.get('step')}")
        if a == -1.0:
            out.append((k, None))
            continue
        if a < 0 or not dt > 0:
            raise Refused(f"PHASE_CLOT_S23 step {s.get('step')}: tornMaxDeltaA {a} (only -1 may be negative) or deltaT {dt} <= 0")
        out.append((k, a / dt))
    return out


def rate_cells(lg: dict, rows: list) -> dict:
    """{k: tornMaxDeltaACell} on the steps whose rate is defined (house rule 6: this is the key's reader). The solver prints the
    two R5 keys together (check_s28_wiring), so a defined tornMaxDeltaA without its cell is a malformed log: REFUSED."""
    out = {}
    for (k, r), s in zip(rows, lg["s23"]):
        if r is None:
            continue
        if "tornMaxDeltaACell" not in s:
            raise Refused(f"PHASE_CLOT_S23 step {s.get('step')} has tornMaxDeltaA but no tornMaxDeltaACell: the S28 R5 keys print together")
        out[k] = int(num(s, "tornMaxDeltaACell", f"PHASE_CLOT_S23 step {s.get('step')}"))
    return out


def churn_rows(lg: dict) -> list:
    """[(step, exits, entries, ratio)] over every PHASE_CLOT_S23 line whose churn is defined (amendment 2.3). A line without one of
    the three keys is REFUSED (never passed), as is a line whose keys are not all -1 or all defined (the solver prints them from
    one call), a negative defined value, or a ratio > 0 with 0 exits (the ratio is 0 when nothing exits)."""
    out = []
    for s in lg["s23"]:
        w = f"PHASE_CLOT_S23 step {s.get('step')}"
        miss = [k for k in CHURN_KEYS if k not in s]
        if miss:
            raise Refused(f"{w} has no {', '.join(miss)}: the log predates the S28 amendment 2.3 churn keys (never passed)")
        x, n, r = (num(s, k, w) for k in CHURN_KEYS)
        und = [v == -1.0 for v in (x, n, r)]
        if all(und):
            continue
        if any(und) or min(x, n, r) < 0 or x != int(x) or n != int(n):
            raise Refused(f"{w}: tornExits {x}, tornEntries {n}, tornExitMaxDtRatio {r}: not all -1 nor all defined (counts integers >= 0)")
        if x == 0 and r != 0:
            raise Refused(f"{w}: tornExitMaxDtRatio {r} with 0 exits (the solver prints 0 when no cell exits)")
        out.append((s.get("step"), int(x), int(n), r))
    return out


def churn_gate(rows: list, need_exits: bool) -> tuple:
    """(verdict, detail): FAIL if any ratio > CHURN_LINE; INCOMPLETE if nothing is judged (need_exits: 0 exits in total, the probe's
    R1-untested rule; else: no defined step); else PASS. The detail carries the max ratio, the steps above CHURN_G_LINE and the
    gross exit and entry totals."""
    tx, tn = sum(r[1] for r in rows), sum(r[2] for r in rows)
    over = [r for r in rows if r[3] > CHURN_LINE]
    big = [r[0] for r in rows if r[3] > CHURN_G_LINE]
    top = max(rows, key=lambda r: r[3]) if rows else None
    d = (f"max tornExitMaxDtRatio {top[3]:.4g} (step {top[0]}) " if top else "no defined step ") + \
        (f"over {len(rows)} defined steps; exits {tx}, entries {tn} (gross totals); steps above {CHURN_G_LINE} (|G| > 1 admissible): "
         f"{big if big else 'none'}")
    if over:
        return "FAIL", f"{len(over)} step(s) with ratio > {CHURN_LINE:g} (first: step {over[0][0]}, {over[0][3]:.4g}); {d}"
    if (need_exits and tx == 0) or not rows:
        return "INCOMPLETE", f"{'0 exits in total: R1 untested' if rows else 'no defined churn'}; {d}"
    return "PASS", d


def probe_notes(lg: dict, rows: list) -> str:
    """Not a gate: the cell holding each window's max r, and the probe's median dtNetDiff (DECISIONS 2026-10-21, the watch item on
    G-S28-dt's direct line, read by the CE before the cold runs launch)."""
    cells = rate_cells(lg, rows)

    def argcell(lo, hi):
        v = [(r, k) for k, r in rows if lo <= k <= hi and r is not None]
        return (cells[max(v)[1]], max(v)[1]) if v else (None, None)
    (cb, kb), (cl, kl) = argcell(*BASE_WIN), argcell(*LATE_WIN)
    nds = [num(d, "dtNetDiff", f"PHASE_CLOT_DT step {d.get('step')}") for d in lg["dt"][:PROBE_STEPS]]
    med = (f"median dtNetDiff steps 1-{len(nds)} {statistics.median(nds):.4g}"
           + (f", steps 11-{len(nds)} {statistics.median(nds[10:]):.4g}" if len(nds) > 10 else "")) if nds else "no PHASE_CLOT_DT line"
    return (f"max-r cell: steps {BASE_WIN[0]}-{BASE_WIN[1]} cell {cb} (k {kb}), steps {LATE_WIN[0]}-{LATE_WIN[1]} cell {cl} (k {kl}); "
            f"{med} (watch item, not a gate; G-S28-dt's direct line is 5e-05)")


def rate_gate(rows: list) -> tuple:
    def wmax(lo, hi):
        v = [r for k, r in rows if lo <= k <= hi and r is not None]
        return (max(v), len(v)) if v else (None, 0)
    b, nb = wmax(*BASE_WIN)
    l, nl = wmax(*LATE_WIN)
    if b is None or l is None:
        return "INCOMPLETE", f"no defined rate in steps {BASE_WIN} ({nb}) or {LATE_WIN} ({nl})"
    span = (f"max r steps {LATE_WIN[0]}-{LATE_WIN[1]} {l:.4g} vs steps {BASE_WIN[0]}-{BASE_WIN[1]} {b:.4g} 1/s")
    # verification 19 G3: a zero base judges nothing. b <= 0 and l <= 0: the instrument read 0 in both windows (a dead
    # tornMaxDeltaA, e.g. its store moved before the call) -> INCOMPLETE, never PASS. b <= 0 < l: the ratio is infinite -> FAIL.
    if b <= 0:
        if l <= 0:
            return "INCOMPLETE", f"{span}: both windows read 0, a zero instrument judges nothing"
        return "FAIL", f"{span}: ratio inf (base 0, late > 0; line {RATE_RATIO})"
    ok = l <= RATE_RATIO * b
    return ("PASS" if ok else "FAIL"), f"{span}: ratio {l / b:.4g} (line {RATE_RATIO})"


def score_probe(lg: dict) -> list:
    gates = [("P-safe",) + safe_log(lg)]
    if not lg["s23"]:
        raise Refused("no PHASE_CLOT_S23 line: tornMaxDeltaA cannot be read (never passed)")
    rows = rate_rows(lg)                       # REFUSES a log without the key, before any verdict
    crows = churn_rows(lg)                     # REFUSES a log without the 2.3 churn keys, before any verdict
    first = rows[0][1] if rows else None
    if len(lg["dt"]) < PROBE_STEPS:
        v = "FAIL" if gates[0][1] == "FAIL" else "INCOMPLETE"
        gates.append(("P-steps", v, f"{len(lg['dt'])} steps < {PROBE_STEPS}"))
    gates.append(("P-reach",) + reach(lg["dt"]))
    gates.append(("P-rate",) + rate_gate(rows))
    gates.append(("P-churn",) + churn_gate(crows, need_exits=True))
    gates.append(("P-note", "PASS", probe_notes(lg, rows)))
    if first is not None:
        gates.append(("P-note", "PASS", f"step 1 tornMaxDeltaA is {first} (design: -1 on the first step after a restart)"))
    return gates


# ---- the runs -------------------------------------------------------------------------------------------------------------
def _child_dir(run: Path, child: str) -> tuple:
    run = Path(run)
    if (run / "child.json").is_file():
        return run, None
    hits = [p for p in run.glob(f"case-after-run-*/runs/{child}") if p.is_dir()]
    if len(hits) != 1:
        raise Refused(f"{run}: {len(hits)} case-after-run-*/runs/{child} directories (need 1)")
    tars = sorted(run.glob("case-after-run-*.tar.gz"))
    return hits[0], (tars[0] if len(tars) == 1 else None)


def confirm_child(cdir: Path, child: str) -> dict:
    p = cdir / "child.json"
    if not p.is_file():
        raise Refused(f"{cdir}: no child.json")
    j = json.loads(p.read_text())
    if j.get("child_id") != child:
        raise Refused(f"{p}: child_id {j.get('child_id')!r}, not {child!r}")
    return j


def log_path(run: Path, child: str) -> Path:
    cdir, _ = _child_dir(run, child)
    confirm_child(cdir, child)
    return cdir / "log.phaseClotAxisymmetricFluid"


def _wanted(rel: str) -> bool:
    if rel in NEED_FILES:
        return True
    if rel.startswith("postProcessing/") and rel.endswith(".dat"):
        return True
    parts = rel.split("/")
    return len(parts) == 2 and s262._is_time(parts[0]) and float(parts[0]) > 0 and parts[1] in NEED_FIELDS


def case_dir(run: Path, child: str, work: Path) -> Path:
    """the child case directory holding its time dirs; extracted from the run's tarball when the unpacked tree has none."""
    cdir, tar = _child_dir(run, child)
    confirm_child(cdir, child)
    if any(p.is_dir() and s262._is_time(p.name) and float(p.name) > 0 and (p / "q").is_file() for p in cdir.iterdir()):
        return cdir
    if tar is None:
        raise Refused(f"{cdir}: no time directory holds q and no tarball beside it")
    dest = Path(work) / Path(run).resolve().name / child
    if (dest / ".complete").is_file():
        confirm_child(dest, child)
        return dest
    dest.mkdir(parents=True, exist_ok=True)
    prefix = None
    n = 0
    with tarfile.open(tar, "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            i = m.name.find(f"/runs/{child}/")
            if i < 0:
                continue
            rel = m.name[i + len(f"/runs/{child}/"):]
            if not _wanted(rel):
                continue
            out = dest / rel
            out.parent.mkdir(parents=True, exist_ok=True)
            with tf.extractfile(m) as src, open(out, "wb") as dst:
                dst.write(src.read())
            n += 1
    for f in NEED_FILES:
        if not (dest / f).is_file():
            raise Refused(f"{tar}: no runs/{child}/{f}")
    confirm_child(dest, child)
    (dest / ".complete").write_text(f"{n} members from {tar}\n")
    return dest


# ---- dt (R3) --------------------------------------------------------------------------------------------------------------
def score_dt(lg: dict, child: str) -> list:
    g = DT_GATE[child]
    a, b = g["window"]
    times = [s262._num(r.get("time")) for r in lg["dt"]]
    end = max((t for t in times if t is not None), default=-math.inf)
    if end < b - T_TOL:
        return [("dt-median", "INCOMPLETE", f"the log ends at {end:.6g} s, before the window end {b}"),
                ("dt-netDiff", "INCOMPLETE", "no window")]
    rows = [r for r, t in zip(lg["dt"], times) if t is not None and a - T_TOL <= t <= b + T_TOL]
    if len(rows) < MIN_WINDOW_STEPS:
        raise Refused(f"the window [{a}, {b}] holds {len(rows)} steps (< {MIN_WINDOW_STEPS})")
    dts = [num(r, "deltaT", f"step {r.get('step')}") for r in rows]
    nds = [num(r, "dtNetDiff", f"step {r.get('step')}") for r in rows]
    md, mn = statistics.median(dts), statistics.median(nds)
    return [("dt-median", "PASS" if md >= g["dt_line"] else "FAIL",
             f"median deltaT {md:.4e} s over {len(rows)} steps in [{a}, {b}] s (line {g['dt_line']:g})"),
            ("dt-netDiff", "PASS" if mn >= NETDIFF_LINE else "FAIL",
             f"median dtNetDiff {mn:.4e} s over the same steps (line {NETDIFF_LINE:g})")]


# ---- match (R4 + R9) ------------------------------------------------------------------------------------------------------
def _times(cdir: Path, field: str) -> dict:
    return {round(float(p.name), 9): p.name for p in cdir.iterdir()
            if p.is_dir() and s262._is_time(p.name) and float(p.name) > 0 and (p / field).is_file()}


def observe(cdir: Path, card: dict, child: str, marks: dict) -> dict:
    """the per-mark observations of one run at the given common marks {kind: [t]}: movie, lambda, rupture, fringe."""
    c = s262.Case(cdir)
    q0 = card["drives"][s262.CHILD_DRIVE[child]]["Q0_m3_s"]
    qq = [(t, v / q0) for t, v in s262.flux_series(c, card)["q_in"]]
    names = _times(cdir, "q")
    out = {"movie": {}, "lambda": {}, "rupture": {}, "fringe": {}}
    for t in marks.get("movie", []):
        name = names[t]
        o = s262.frame_obs(c, name, c.theta(name), card)
        tq, vq = min(qq, key=lambda x: abs(x[0] - t))
        if abs(tq - t) > Q_NEAR:
            raise Refused(f"{cdir}: no inlet-flux record within {Q_NEAR} s of {t}")
        out["movie"][str(t)] = {"X": list(o["X"]), "front": o["front"], "past": list(o["past"]), "qq": vq}
    for t in marks.get("lambda", []):
        name = names[t]
        L = s262.lambda1_obs(c, name, c.theta(name), card)
        out["lambda"][str(t)] = None if L["core"] is None else L["core"]["max"]
    for t in marks.get("rupture", []):
        name = names[t]
        th = c.theta(name)
        tp = [x / c.phi0 for x in th]
        rup = s262.read_scalar(cdir / name / "ruptured", c.n)
        core = s262.core_flags(c.C, tp, card["geometry"]["eps_m"])
        cells = [i for i in core if rup[i] > 0.5]
        out["rupture"][str(t)] = {"n": len(cells), "in_core": sum(1 for i in cells if core[i])}
    if marks.get("fringe"):
        phi0, chi = s27.props(cdir)
        fw = {round(t, 9): n for t, n in s27.full_writes(c)}
        for t in marks["fringe"]:
            out["fringe"][str(t)] = s27.fringe_share(c, fw[t], phi0, chi)
    return out


def common_marks(a: Path, b: Path, child: str) -> dict:
    end = MATCH[child]["end"]
    qa, qb = _times(a, "q"), _times(b, "q")
    mv = sorted(t for t in set(qa) & set(qb) if t <= end + T_TOL)
    be = sorted(t for t in set(mv) & set(_times(a, "be")) & set(_times(b, "be")))
    ru = sorted(t for t in set(mv) & set(_times(a, "ruptured")) & set(_times(b, "ruptured")))
    return {"movie": mv, "lambda": be, "rupture": ru}


def growing(offsets: list, floor: float) -> tuple:
    last = offsets[-GROW_MARKS:]
    if len(last) < GROW_MARKS:
        return False, f"{len(last)} marks < {GROW_MARKS}: not applicable"
    mono = all(y > x for x, y in zip(last, last[1:]))
    fail = mono and last[-1] > floor
    return fail, f"last {GROW_MARKS} offsets {', '.join(f'{x:.4g}' for x in last)}: {'rising' if mono else 'not rising'}, " \
                 f"last {'>' if last[-1] > floor else '<='} floor {floor:.6g}"


def score_match(A: dict, B: dict, child: str, lam_band) -> list:
    """A = the run under test (S28), B = the reference (S27); per-mark observations from observe()."""
    bands = MATCH[child]["bands"]
    marks = sorted(A["movie"], key=float)
    if not marks or sorted(B["movie"], key=float) != marks:
        return [("M-movie", "INCOMPLETE", f"{len(marks)} common movie marks")]
    off = {k: [] for k in bands}
    for m in marks:
        a, b = A["movie"][m], B["movie"][m]
        off["centroid_um"].append(abs(a["X"][0] - b["X"][0]) * 1e6)
        off["front_um"].append(abs(a["front"] - b["front"]) * 1e6)
        off["past"].append(max(abs(a["past"][0] - b["past"][0]), abs(a["past"][1] - b["past"][1])))
        off["qq"].append(abs(a["qq"] - b["qq"]))
    gates = []
    worst = {k: max(v) for k, v in off.items()}
    over = [k for k in bands if worst[k] > bands[k]]
    at = {k: marks[off[k].index(worst[k])] for k in bands}
    gates.append(("M-movie", "FAIL" if over else "PASS",
                  f"{len(marks)} marks {float(marks[0])*1e3:.1f}-{float(marks[-1])*1e3:.1f} ms; worst "
                  + "; ".join(f"{k} {worst[k]:.4g} at {float(at[k])*1e3:.1f} ms (band {bands[k]:g})" for k in bands)))
    for k in bands:
        f, d = growing(off[k], GROW_FLOOR[child][k])
        gates.append((f"M-grow", "FAIL" if f else "PASS", f"{k}: {d}"))
    lm = sorted((m for m in A["lambda"] if m in B["lambda"]), key=float)
    if lam_band is None:
        raise Refused("LAMBDA_BAND is not set: the band must be measured (envelope) and written before launch")
    if not lm:
        gates.append(("M-lambda", "INCOMPLETE", "no common mark holding both be and q"))
    else:
        none = [m for m in lm if A["lambda"][m] is None or B["lambda"][m] is None]
        if none:
            gates.append(("M-lambda", "INCOMPLETE", f"no core population at {none}"))
        else:
            dl = [abs(A["lambda"][m] - B["lambda"][m]) for m in lm]
            gates.append(("M-lambda", "PASS" if max(dl) <= lam_band else "FAIL",
                          f"{len(lm)} be+q marks ({', '.join(f'{float(m)*1e3:g}' for m in lm)} ms): max |d core lambda1 max| "
                          f"{max(dl):.4g} (band {lam_band:.4g})"))
            f, d = growing(dl, 0.5 * lam_band)
            gates.append(("M-grow", "FAIL" if f else "PASS", f"lambda1: {d}"))
    rm = sorted((m for m in A["rupture"] if m in B["rupture"]), key=float)
    if not rm:
        gates.append(("M-rupt", "INCOMPLETE", "no common full write holding ruptured"))
    for m in rm:
        a, b = A["rupture"][m], B["rupture"][m]
        ok = abs(a["n"] - b["n"]) <= RUPTURE_TOL and a["in_core"] == 0
        gates.append(("M-rupt", "PASS" if ok else "FAIL", f"{float(m)*1e3:g} ms: ruptured body cells {a['n']} vs {b['n']} "
                      f"(+-{RUPTURE_TOL}); in the core {a['in_core']} (must be 0)"))
    return gates


def score_safe(lg: dict, A: dict, B: dict) -> list:
    crows = churn_rows(lg)                     # REFUSES a log without the 2.3 churn keys, before any verdict
    gates = [("S-log",) + safe_log(lg), ("S-churn",) + churn_gate(crows, need_exits=False)]
    fm = sorted((m for m in A["fringe"] if m in B["fringe"]), key=float)
    if not fm:
        gates.append(("S-fringe", "INCOMPLETE", "no common full write"))
    for m in fm:
        a, b = A["fringe"][m], B["fringe"][m]
        gates.append(("S-fringe", "PASS" if a <= FRINGE_FACTOR * b else "FAIL",
                      f"{float(m)*1e3:g} ms: share {a:.4e} vs {b:.4e} = x{a / b if b > 0 else math.inf:.3f} (line x{FRINGE_FACTOR:g})"))
    return gates


def envelope(A: dict, B: dict) -> tuple:
    lm = sorted((m for m in A["lambda"] if m in B["lambda"] and A["lambda"][m] is not None and B["lambda"][m] is not None), key=float)
    return [(m, A["lambda"][m], B["lambda"][m], abs(A["lambda"][m] - B["lambda"][m])) for m in lm]


# ---- the commands ---------------------------------------------------------------------------------------------------------
def _card(path) -> dict:
    p = Path(path) if path else CARD_DEFAULT
    if not p.is_file():
        raise Refused(f"{p}: no card")
    return s262.load_card(json.loads(p.read_text()))


def cmd_pair(args, kinds) -> tuple:
    work = Path(args.work)
    a = case_dir(Path(args.run_a), args.child, work)
    b = case_dir(Path(args.run_b), args.child, work)
    card = _card(args.card)
    marks = common_marks(a, b, args.child) if kinds != ("fringe",) else {}
    marks = {k: marks[k] for k in kinds if k in marks}
    if "fringe" in kinds:
        ca, cb = s262.Case(a, fields=False), s262.Case(b, fields=False)
        fa = {round(t, 9) for t, _ in s27.full_writes(ca)}
        fb = {round(t, 9) for t, _ in s27.full_writes(cb)}
        marks["fringe"] = sorted(fa & fb)
    return a, observe(a, card, args.child, marks), observe(b, card, args.child, marks)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--self-test", action="store_true")
    sub = ap.add_subparsers(dest="cmd")
    p = sub.add_parser("probe"); p.add_argument("log")
    p = sub.add_parser("dt"); p.add_argument("run"); p.add_argument("child", choices=sorted(DT_GATE))
    for name in ("match", "safe", "envelope"):
        p = sub.add_parser(name)
        p.add_argument("run_a"); p.add_argument("run_b"); p.add_argument("child", choices=sorted(MATCH))
        p.add_argument("--card"); p.add_argument("--work", default=str(Path(tempfile.gettempdir()) / "s28_gates_cache"))
        p.add_argument("--dump")
    p = sub.add_parser("fixtures"); p.add_argument("run"); p.add_argument("child", choices=sorted(DT_GATE))
    args = ap.parse_args(argv)
    try:
        if args.self_test:
            return self_test()
        if args.cmd == "probe":
            gates = score_probe(read_log(Path(args.log)))
            show(f"S28 LAUNCH-1 probe (R5'): {args.log}", gates)
            return verdict_exit(gates)
        if args.cmd == "dt":
            gates = score_dt(read_log(log_path(Path(args.run), args.child)), args.child)
            show(f"G-S28-dt {args.child}: {args.run}", gates)
            return verdict_exit(gates)
        if args.cmd == "fixtures":
            return write_fixtures(Path(args.run), args.child)
        if args.cmd in ("match", "envelope"):
            a, A, B = cmd_pair(args, ("movie", "lambda", "rupture"))
            if args.dump:
                Path(args.dump).write_text(json.dumps({"child": args.child, "A": A, "B": B, "run_a": args.run_a, "run_b": args.run_b},
                                                      indent=1))
            if args.cmd == "envelope":
                rows = envelope(A, B)
                print(f"core lambda1 max at the common be+q marks, {args.child}: A = {args.run_a}, B = {args.run_b}")
                for m, la, lb, d in rows:
                    print(f"  t {float(m)*1e3:7.3f} ms: A {la:.6f}  B {lb:.6f}  |d| {d:.6f}")
                print(f"ENVELOPE {max((r[3] for r in rows), default=float('nan')):.6g} over {len(rows)} marks")
                return 0 if rows else 1
            gates = score_match(A, B, args.child, LAMBDA_BAND)
            show(f"G-S28-M {args.child}: S28 {args.run_a} vs S27 {args.run_b}", gates)
            return verdict_exit(gates)
        if args.cmd == "safe":
            a, A, B = cmd_pair(args, ("fringe",))
            gates = score_safe(read_log(a / "log.phaseClotAxisymmetricFluid"), A, B)
            show(f"G-S28-safe {args.child}: S28 {args.run_a} vs S27 {args.run_b}", gates)
            return verdict_exit(gates)
        ap.print_help()
        return 2
    except REFUSALS as e:
        print(f"REFUSED: {e}")
        return 2


# ---- fixtures (from a real S27 log) ---------------------------------------------------------------------------------------
FIX_DT_KEYS = ("step", "time", "deltaT", "dtNetDiff", "binder")


def write_fixtures(run: Path, child: str) -> int:
    lp = log_path(run, child)
    keep = {"dt": [], "s23": [], "eul": []}
    with open(lp, "rb") as f:
        for raw in f:
            if raw.startswith(b"PHASE_CLOT_DT "):
                keep["dt"].append(raw.decode("latin1").rstrip("\n"))
            elif raw.startswith(b"PHASE_CLOT_S23 "):
                keep["s23"].append(raw.decode("latin1").rstrip("\n"))
            elif raw.startswith(b"PHASE_CLOT_EULERIAN "):
                keep["eul"].append(raw.decode("latin1").rstrip("\n"))
    FIXTURES.mkdir(exist_ok=True)
    s23 = [" ".join(f"{k}={v}" for k, v in s262._kv(l).items() if k in ("time", "step", "deltaT")) for l in keep["s23"][-PROBE_STEPS:]]
    eul = [" ".join(f"{k}={v}" for k, v in s262._kv(l).items() if k in ("time", "beMinMinor")) for l in keep["eul"][-PROBE_STEPS:]]
    last = []
    for d, s, e in zip(keep["dt"][-PROBE_STEPS:], s23, eul):
        last += [d, "PHASE_CLOT_S23 " + s, "PHASE_CLOT_EULERIAN " + e]
    hdr = f"# s28_gates fixture: {lp} (S27 release 6d55f62d), the last {PROBE_STEPS} steps; S23/EULERIAN reduced to the keys read\n"
    (FIXTURES / f"s28_s27_{child}_last50.log").write_text(hdr + "\n".join(last) + "\n")
    a, b = DT_GATE[child]["window"]
    win = []
    for l in keep["dt"]:
        r = s262._kv(l)
        t = s262._num(r.get("time"))
        if t is not None and a - T_TOL <= t <= b + T_TOL:
            win.append("PHASE_CLOT_DT " + " ".join(f"{k}={r[k]}" for k in FIX_DT_KEYS if k in r))
    hdr = f"# s28_gates fixture: {lp} (S27 release 6d55f62d), PHASE_CLOT_DT in [{a}, {b}] s reduced to {FIX_DT_KEYS}\n"
    (FIXTURES / f"s28_s27_{child}_dtwindow.log").write_text(hdr + "\n".join(win) + "\n")
    print(f"wrote {FIXTURES}/s28_s27_{child}_last50.log ({len(last)} lines), s28_s27_{child}_dtwindow.log ({len(win)} lines)")
    return 0


# ---- the self-test --------------------------------------------------------------------------------------------------------
def _dt_line(step, t, dt, nd, growth, mx=5e-5, big=4.5e15, binder="growth"):
    return (f"PHASE_CLOT_DT step={step} time={t!r} deltaT={dt!r} dtFluidCo={big} dtWave=1e-6 dtKV=3e-6 dtKVTangent=3e-6 "
            f"dtCarrier={big} dtNetDiff={nd!r} netDiffForm=block dtMax={mx!r} dtGrowth={growth!r} binder={binder} "
            f"dtElastic={big} dtBe={big} dtBeAcc={big} dtTransport={big} dtTransient={big}")


def synth_log(dts, rates, nd_of=lambda dt: 1e-3, mx=5e-5, key=True, nan_at=None, minor_at=None, step0=2771, binder="growth",
              churn=lambda k: (1, 1, 0.1), churn_key=True) -> list:
    lines, t, prev = [], 0.0, None
    for k, (dt, r) in enumerate(zip(dts, rates), start=1):
        t += dt
        step = step0 + k
        growth = 1.2 * (prev if prev else dt)
        lines.append(_dt_line(step, t, dt, nd_of(dt), growth, mx=mx, binder=binder))
        a = -1 if k == 1 else r * dt
        s = f"PHASE_CLOT_S23 time={t!r} step={step} deltaT={dt!r} tornCells=378"
        cx, cn, cr = (-1, -1, -1) if k == 1 else churn(k)
        lines.append(s + (f" tornMaxDeltaA={a!r} tornMaxDeltaACell=12" if key else "")
                     + (f" tornExits={cx} tornEntries={cn} tornExitMaxDtRatio={cr!r}" if churn_key else ""))
        lines.append(f"PHASE_CLOT_EULERIAN time={t!r} beMinMinor={0.0 if minor_at == k else 0.22}")
        if nan_at == k:
            lines.append(f"PHASE_CLOT_DIAGNOSTIC time={t!r} x=nan")
        prev = dt
    return lines


def self_test() -> int:
    fails = []

    def check(cond, what):
        print(f"  {'ok  ' if cond else 'FAIL'} {what}")
        if not cond:
            fails.append(what)

    def verdict(gates, name):
        return [v for g, v, _ in gates if g == name]

    def refused(fn):
        try:
            fn()
        except REFUSALS:
            return True
        return False

    print("probe (R5')")
    # healthy ramp from S27's last W_281 dt: x1.2 per step to dtMax, constant rate
    dts = [min(5.8e-6 * 1.2 ** k, 5e-5) for k in range(60)]
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60)))
    check(verdict_exit(g) == 0, f"healthy ramp (dt x1.2/step, constant rate) PASSES: {[(x, v) for x, v, _ in g]}")
    check(any(x == "P-note" and "cell 12 (k 10)" in d and "cell 12 (k 50)" in d and "median dtNetDiff steps 1-50 0.001" in d for x, v, d in g),
          f"the probe reads tornMaxDeltaACell and reports the median dtNetDiff: {[d for x, v, d in g if x == 'P-note']}")
    _bad = [ln.replace(" tornMaxDeltaACell=12", "") if ln.startswith("PHASE_CLOT_S23") and "step=2801" in ln else ln for ln in synth_log(dts, [100.0] * 60)]
    check(refused(lambda: score_probe(read_log_lines(_bad))), "a defined tornMaxDeltaA without its tornMaxDeltaACell is REFUSED")
    g = score_probe(read_log_lines(synth_log([2e-5] * 60, [100.0 * 1.02 ** k for k in range(60)], mx=2e-5)))
    check(verdict(g, "P-rate") == ["FAIL"] and verdict(g, "P-reach") == ["PASS"],
          f"constant-dt mode growing x1.02/step FAILS P-rate (reach PASSES): {[(x, v, d[:60]) for x, v, d in g if x == 'P-rate']}")
    check(refused(lambda: score_probe(read_log_lines(synth_log(dts, [100.0] * 60, key=False)))), "a log without tornMaxDeltaA is REFUSED")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, nan_at=30)))
    check(verdict(g, "P-safe") == ["FAIL"], "a nan line FAILS P-safe")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, minor_at=30)))
    check(verdict(g, "P-safe") == ["FAIL"], "beMinMinor = 0 FAILS P-safe (SPD)")
    g = score_probe(read_log_lines(synth_log(dts[:30], [100.0] * 30)))
    check(verdict_exit(g) == 1 and verdict(g, "P-steps") == ["INCOMPLETE"], "30 steps is INCOMPLETE, never PASS")
    # verification 19 G3: a dead instrument (tornMaxDeltaA = 0 on every step) and a zero base under a live late window
    g = score_probe(read_log_lines(synth_log(dts, [0.0] * 60)))
    check(verdict(g, "P-rate") == ["INCOMPLETE"] and verdict_exit(g) == 1,
          f"tornMaxDeltaA = 0 on every step (b = l = 0) is P-rate INCOMPLETE, exit 1, never PASS: {[(x, v, d[-50:]) for x, v, d in g if x == 'P-rate']}")
    g = score_probe(read_log_lines(synth_log(dts, [0.0] * 40 + [100.0] * 20)))
    check(verdict(g, "P-rate") == ["FAIL"] and verdict_exit(g) == 1,
          f"b = 0 < l (steps 2-10 read 0, steps 41-50 read 100 1/s) is P-rate FAIL, exit 1: {[(x, v, d[-40:]) for x, v, d in g if x == 'P-rate']}")
    # verification 19 G4: the line 1.5 is inclusive. dt = 2^-17 s makes r*dt and (r*dt)/dt exact, so l = 1.5 b to the bit
    dte = [2.0 ** -17] * 60
    g = score_probe(read_log_lines(synth_log(dte, [100.0] * 40 + [150.0] * 20)))
    check(verdict(g, "P-rate") == ["PASS"], f"a ratio of exactly 1.5 (150 vs 100 1/s) PASSES P-rate: {[(x, v, d[-30:]) for x, v, d in g if x == 'P-rate']}")
    g = score_probe(read_log_lines(synth_log(dte, [100.0] * 40 + [math.nextafter(150.0, math.inf)] * 20)))
    check(verdict(g, "P-rate") == ["FAIL"], "one ulp above 1.5 (late max nextafter(150)) FAILS P-rate")
    # verification 19 G4: the 1.01 on dtBe. The solver presents the strict be-positivity bound to the dt minimum as dtBe/1.01
    # (dtBoundKernel::strictBoundPresented, .C L13557/L13704) because OpenFOAM's adjustDeltaT may raise dt by < 1%, and it LOGS
    # dtBe itself (.C L13410). So netDiff binds the applied minimum when dtNetDiff > dtBe/1.01, even below the logged dtBe.
    # dtBe = 1e-5 the smallest cap, dtNetDiff = 9.95e-6 in (dtBe/1.01, dtBe] = (9.901e-6, 1e-5]: reach PASSES only with the margin.
    _be = lambda nd: [re.sub(r" dtBe=\S+", " dtBe=1e-05", ln) for ln in synth_log(dts, [100.0] * 60, nd_of=lambda dt: nd)]
    g = score_probe(read_log_lines(_be(9.95e-6)))
    check(verdict(g, "P-reach") == ["PASS"],
          f"dtNetDiff 9.95e-6 above the APPLIED be cap dtBe/1.01 = 9.901e-6 (below the logged dtBe 1e-5) PASSES P-reach: {[d[:70] for x, v, d in g if x == 'P-reach']}")
    g = score_probe(read_log_lines(_be(9.85e-6)))
    check(verdict(g, "P-reach") == ["FAIL"], "dtNetDiff 9.85e-6 below dtBe/1.01 = 9.901e-6 (the smallest cap) FAILS P-reach")
    # report 20's hand-off: the same 1.01 on dtElastic (STRICT_MARGIN; .C L13698-13703 presents dtElastic/1.01 as well). dtElastic = 1e-5
    # the smallest cap, dtNetDiff 9.95e-6 in (dtElastic/1.01, dtElastic]: reach PASSES only with the margin; 9.85e-6 FAILS.
    _el = lambda nd: [re.sub(r" dtElastic=\S+", " dtElastic=1e-05", ln) for ln in synth_log(dts, [100.0] * 60, nd_of=lambda dt: nd)]
    g = score_probe(read_log_lines(_el(9.95e-6)))
    check(verdict(g, "P-reach") == ["PASS"],
          f"dtNetDiff 9.95e-6 above the APPLIED elastic cap dtElastic/1.01 = 9.901e-6 (below the logged dtElastic 1e-5) PASSES P-reach: {[d[:70] for x, v, d in g if x == 'P-reach']}")
    g = score_probe(read_log_lines(_el(9.85e-6)))
    check(verdict(g, "P-reach") == ["FAIL"], "dtNetDiff 9.85e-6 below dtElastic/1.01 = 9.901e-6 (the smallest cap) FAILS P-reach")
    # labels are not read: netDiff labelled writeAlign but numerically above every other bound reaches; labelled netDiff but min does not
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, binder="writeAlign")))
    check(verdict(g, "P-reach") == ["PASS"], "reach on the numbers: binder=writeAlign with dtNetDiff above the rest PASSES")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, nd_of=lambda dt: dt, binder="max")))
    check(verdict(g, "P-reach") == ["FAIL"], "reach on the numbers: binder=max with dtNetDiff = deltaT the smallest cap FAILS")
    for child in ("W_281", "W_35"):
        f = FIXTURES / f"s28_s27_{child}_last50.log"
        if not f.is_file():
            check(False, f"fixture {f.name} present")
            continue
        lg = read_log(f)
        check(len(lg["dt"]) == PROBE_STEPS, f"{f.name}: {len(lg['dt'])} real S27 steps")
        v, d = reach(lg["dt"])
        check(v == "FAIL", f"S27's last 50 steps ({child}) FAIL P-reach: {d}")
        check(refused(lambda: score_probe(lg)), f"S27's last 50 steps ({child}) as a probe log are REFUSED (no tornMaxDeltaA)")
        for s in lg["s23"]:
            s["tornMaxDeltaA"] = repr(100.0 * float(s["deltaT"]))
            s["tornMaxDeltaACell"] = "30083"           # the two R5 keys print together (rate_cells refuses one alone)
            s.update(tornExits="1", tornEntries="1", tornExitMaxDtRatio="0.1")   # and the 2.3 churn keys (churn_rows refuses a log without)
        g = score_probe(lg)
        check(verdict(g, "P-reach") == ["FAIL"] and verdict_exit(g) == 1,
              f"S27's last 50 steps with a planted constant rate: the probe FAILS on reach alone: {[(x, v) for x, v, _ in g]}")

    print("churn (amendment 2.3: P-churn on the probe, S-churn in G-S28-safe)")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60)))
    pc = [d for x, v, d in g if x == "P-churn"]
    check(verdict(g, "P-churn") == ["PASS"] and pc and "max tornExitMaxDtRatio 0.1" in pc[0] and "exits 59, entries 59" in pc[0]
          and "above 2.69 (|G| > 1 admissible): none" in pc[0],
          f"a healthy churn (1 exit, 1 entry, ratio 0.1 per step; step 1 -1) PASSES P-churn and reports max, totals, steps > 2.69: {pc}")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (2, 1, 1.0 if k == 30 else 0.2))))
    check(verdict(g, "P-churn") == ["PASS"], "a ratio of exactly 1.0 PASSES P-churn (the line is > 1)")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (2, 1, math.nextafter(1.0, 2.0) if k == 30 else 0.2))))
    check(verdict(g, "P-churn") == ["FAIL"] and verdict_exit(g) == 1, "one ulp above 1 on ONE step FAILS P-churn, exit 1")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (3, 0, 3.5 if k in (12, 40) else (1.5 if k == 20 else 0.1)))))
    pc = [d for x, v, d in g if x == "P-churn"]
    check(verdict(g, "P-churn") == ["FAIL"] and pc and "steps above 2.69 (|G| > 1 admissible): ['2783', '2811']" in pc[0]
          and "3 step(s) with ratio > 1" in pc[0],
          f"ratios 3.5 at k 12 and 40 and 1.5 at k 20 FAIL P-churn; the two steps above 2.69 are reported separately: {pc}")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (0, 2, 0.0))))
    check(verdict(g, "P-churn") == ["INCOMPLETE"] and verdict_exit(g) == 1,
          f"a probe with 0 exits in total (entries only) is P-churn INCOMPLETE, exit 1, never PASS: {[d[:60] for x, v, d in g if x == 'P-churn']}")
    g = score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (-1, -1, -1))))
    check(verdict(g, "P-churn") == ["INCOMPLETE"], "a probe whose churn is -1 on every step (nothing defined) is P-churn INCOMPLETE")
    check(refused(lambda: score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn_key=False)))),
          "a probe log without the three churn keys is REFUSED")
    for key in CHURN_KEYS:
        _one = [re.sub(r" " + key + r"=\S+", "", ln) if ln.startswith("PHASE_CLOT_S23") and "step=2801" in ln else ln
                for ln in synth_log(dts, [100.0] * 60)]
        check(refused(lambda: score_probe(read_log_lines(_one))), f"a probe log missing {key} on ONE line is REFUSED")
    check(refused(lambda: score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (-1, 1, 0.1) if k == 7 else (1, 1, 0.1))))),
          "a line with tornExits -1 but the other churn keys defined is REFUSED (they print together)")
    check(refused(lambda: score_probe(read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (0, 1, 0.3) if k == 7 else (1, 1, 0.1))))),
          "a ratio > 0 with 0 exits is REFUSED")
    # G-S28-safe: the same > 1 test over the WHOLE cold-run log (a step beyond the probe's 50)
    lgc = read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (1, 0, 1.2 if k == 57 else 0.1)))
    A0 = {"fringe": {"0.02": 1.0e-5}}
    check(verdict(score_safe(lgc, A0, A0), "S-churn") == ["FAIL"], "a ratio 1.2 at step k = 57 (beyond 50) FAILS S-churn in G-S28-safe")
    lgc = read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (1, 0, 1.0 if k == 57 else 0.1)))
    check(verdict(score_safe(lgc, A0, A0), "S-churn") == ["PASS"], "a ratio of exactly 1.0 PASSES S-churn")
    lgc = read_log_lines(synth_log(dts, [100.0] * 60, churn=lambda k: (0, 1, 0.0)))
    check(verdict(score_safe(lgc, A0, A0), "S-churn") == ["PASS"], "S-churn with no exit at all PASSES (only the probe needs an exit)")
    check(refused(lambda: score_safe(read_log_lines(synth_log(dts, [100.0] * 60, churn_key=False)), A0, A0)),
          "a cold-run log without the churn keys is REFUSED by G-S28-safe")

    print("dt (R3)")
    for child in ("W_281", "W_35"):
        f = FIXTURES / f"s28_s27_{child}_dtwindow.log"
        if not f.is_file():
            check(False, f"fixture {f.name} present")
            continue
        g = score_dt(read_log(f), child)
        check(verdict(g, "dt-median") == ["FAIL"] and verdict(g, "dt-netDiff") == ["FAIL"],
              f"the do-nothing (S27 {child}) FAILS both: {[d for _, _, d in g]}")
    a, b = DT_GATE["W_281"]["window"]
    n = 400
    ts = [a + (b - a) * i / (n - 1) for i in range(n)]
    ok = [f"PHASE_CLOT_DT step={i} time={t!r} deltaT=3e-05 dtNetDiff=0.0001" for i, t in enumerate(ts)]
    check(verdict_exit(score_dt(read_log_lines(ok), "W_281")) == 0, "a synthetic S28 window (dt 3e-5, netDiff 1e-4) PASSES")
    low = [l.replace("dtNetDiff=0.0001", "dtNetDiff=4e-05") for l in ok]
    check(verdict(score_dt(read_log_lines(low), "W_281"), "dt-netDiff") == ["FAIL"], "median dtNetDiff 4e-5 FAILS the direct gate")
    check(verdict(score_dt(read_log_lines(ok[: n // 2]), "W_281"), "dt-median") == ["INCOMPLETE"], "a log ending mid-window is INCOMPLETE")

    print("match (R4 + R9)")
    band = LAMBDA_BAND if LAMBDA_BAND is not None else 0.01
    f, d = growing([0.007, 0.010, 0.013, 0.015, 0.018], GROW_FLOOR["W_35"]["centroid_um"])
    check(not f, f"W_35's neutral 0.007 -> 0.018 um passes the floor: {d}")
    f, d = growing([0.040, 0.050, 0.060, 0.070, 0.080], 0.075)
    check(f, f"a rising offset ending at 0.080 > band/2 0.075 FAILS: {d}")
    f, d = growing([0.040, 0.050, 0.060, 0.070, 0.074], 0.075)
    check(not f, f"the floor is band/2 exactly: ending 0.074 passes: {d}")
    for child in ("W_281", "W_35"):
        fx = FIXTURES / f"s28_neutral_{child}.json"
        if not fx.is_file():
            check(False, f"fixture {fx.name} present")
            continue
        J = json.loads(fx.read_text())
        A, B = J["A"], J["B"]
        g = score_match(A, B, child, band)
        check(verdict(g, "M-movie") == ["PASS"], f"the neutral pair session 1 vs S27 ({child}) PASSES the movie marks: "
              f"{[d[:110] for x, v, d in g if x == 'M-movie']}")
        check(verdict(g, "M-grow") and "FAIL" not in verdict(g, "M-grow"),
              f"the neutral pair ({child}) PASSES M-grow at the 2.2 C2 floors: {[d[:90] for x, v, d in g if x == 'M-grow']}")
        check("FAIL" not in verdict(g, "M-lambda"), f"the neutral pair ({child}) PASSES M-lambda at band {band:.4g}")
        marks = sorted(B["movie"], key=float)

        def plant_centroid(ramp):
            P = json.loads(json.dumps(A))
            for m, o in zip(marks[-5:], ramp):
                P["movie"][m]["X"] = [B["movie"][m]["X"][0] + o * 1e-6, B["movie"][m]["X"][1]]
            return score_match(P, B, child, band)

        def plant_past(ramp):
            P = json.loads(json.dumps(A))
            for m, o in zip(marks[-5:], ramp):
                P["movie"][m]["past"] = [B["movie"][m]["past"][0] + o, B["movie"][m]["past"][1]]
            return score_match(P, B, child, band)

        # planted: a rising centroid offset above its floor, inside the 0.15 band
        cf = GROW_FLOOR[child]["centroid_um"]
        ramp = [cf - 0.04 + 0.01 * i for i in range(4)] + [cf + 0.0005]
        g = plant_centroid(ramp)
        check(verdict(g, "M-movie") == ["PASS"] and "FAIL" in verdict(g, "M-grow"),
              f"{child}: a planted rising centroid offset ending {ramp[-1]:.4f} um, just above its floor {cf:.4f} (inside the 0.15 "
              f"band), FAILS M-grow")
        ramp = ramp[:4] + [cf - 0.0005]
        g = plant_centroid(ramp)
        check("FAIL" not in verdict(g, "M-grow"), f"{child}: the same ramp ending {ramp[-1]:.4f} um, just below the floor, PASSES M-grow")
        if child == "W_281":
            g = plant_past([0.0009, 0.0010, 0.0011, 0.0012, 0.0013])
            check(verdict(g, "M-movie") == ["PASS"] and "FAIL" in verdict(g, "M-grow"),
                  "W_281: a planted past offset rising to 0.0013 (> floor 0.00123007, < band 0.002) FAILS M-grow")
            g = plant_past([0.0008, 0.0009, 0.0010, 0.0011, 0.0012])
            check(verdict(g, "M-movie") == ["PASS"] and "FAIL" not in verdict(g, "M-grow"),
                  "W_281: a planted past offset rising to 0.0012 (> band/2 0.001, <= floor 0.00123007) PASSES M-grow")
        else:
            g = plant_past([0.0006, 0.0007, 0.0008, 0.0009, 0.00101])
            check("FAIL" in verdict(g, "M-grow"), "W_35: a planted past offset rising to 0.00101 (> band/2 0.001) FAILS M-grow")
        P = json.loads(json.dumps(A))
        m = marks[len(marks) // 2]
        P["movie"][m]["qq"] = B["movie"][m]["qq"] + 1.01 * MATCH[child]["bands"]["qq"]
        check(verdict(score_match(P, B, child, band), "M-movie") == ["FAIL"], f"{child}: a Q/Q0 offset of 1.01 band FAILS M-movie")
        P = json.loads(json.dumps(A))
        lm = sorted(B["lambda"], key=float)
        if lm:
            P["lambda"][lm[-1]] = B["lambda"][lm[-1]] + 1.01 * band
            check(verdict(score_match(P, B, child, band), "M-lambda") == ["FAIL"], f"{child}: a core lambda1 offset of 1.01 band FAILS")
        rm = sorted(B["rupture"], key=float)
        if rm:
            P = json.loads(json.dumps(A)); P["rupture"][rm[0]]["n"] = B["rupture"][rm[0]]["n"] + 4
            check("FAIL" in verdict(score_match(P, B, child, band), "M-rupt"), f"{child}: ruptured +4 FAILS M-rupt")
            P = json.loads(json.dumps(A)); P["rupture"][rm[0]]["in_core"] = 1
            check("FAIL" in verdict(score_match(P, B, child, band), "M-rupt"), f"{child}: a ruptured core cell FAILS M-rupt")
    check(refused(lambda: score_match({"movie": {"0.01": {"X": [0, 0], "front": 0, "past": [0, 0], "qq": 0}}, "lambda": {}, "rupture": {}},
                                      {"movie": {"0.01": {"X": [0, 0], "front": 0, "past": [0, 0], "qq": 0}}, "lambda": {}, "rupture": {}},
                                      "W_35", None)), "an unset lambda band is REFUSED")

    print("safe")
    lg = read_log_lines(synth_log(dts, [100.0] * 60))
    A, B = {"fringe": {"0.02": 2.0e-5}}, {"fringe": {"0.02": 1.0e-5}}
    check(verdict_exit(score_safe(lg, A, B)) == 0, "fringe share exactly 2x S27's PASSES")
    A = {"fringe": {"0.02": 2.01e-5}}
    check(verdict(score_safe(lg, A, B), "S-fringe") == ["FAIL"], "fringe share 2.01x S27's FAILS")
    lg = read_log_lines(synth_log(dts, [100.0] * 60, nan_at=5))
    check(verdict(score_safe(lg, B, B), "S-log") == ["FAIL"], "a nan line FAILS S-log")
    check(verdict(score_safe(read_log_lines(synth_log(dts, [100.0] * 60)), {"fringe": {}}, B), "S-fringe") == ["INCOMPLETE"],
          "no common full write is INCOMPLETE")

    print(f"S28 GATES SELF-TEST {'PASSED' if not fails else 'FAILED'} ({len(fails)} failures)")
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
