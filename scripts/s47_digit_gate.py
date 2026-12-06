#!/usr/bin/env python3
"""S47 digit gate (BATCH 107): reads the six arms of a returned run against the pre-registration (design research/designs/2026-12-05-S47-step-cost-savings-and-benchmark.md section 5).

Arms (each a restart of W86_M22's write at 24.2 ms, fixed 48 us step): G0 release e8ed9d27 (2 passes, 20 steps), GA release 8296be69 (2, 40), GB S47 (1 pass, all three savings, 40), GC release 8296be69 again (40),
GD S47 at 2 solver threads (the round-off control, 40), GX S47 at 2 passes (items 2.1 and 2.2 only, 5 steps).

Gates (a status each: PASS, FAIL, NOT READ, REPORTED):
  PRE   before anything is read: the run digests (environment.json s45_reference / s46_reference carry two different library hashes; G0's child.env names the s45 library, GA's and GC's the s46 one, GB / GD / GX
        none), tornFaces > 0 at step 1 of G0 and GA, enough steps (G0 20, GA GB GC GD 40, GX 5). Any of these missing = NOT READ (a log with no torn face would pass; two logs from one library would pass).
  FLOOR GA and GC equal in every token that is not a timer (check_s46_gate2b.compare: the clock lines, the S19 wall-clock values and rssGB set aside; a line printed only at a write time is set aside at a stop only when
        the other arm did not write there), and |rssGB(GA) - rssGB(GC)| < 30 MB at every step (ruling R1: the real same-binary pair S46_B / S46_B2 spreads up to 12.97 MB). If not, there is NO READING: every gate below is NOT READ.
  G0    check_s46_gate2b.compare(reference = GA, new = G0, 20 steps) byte-equal (this order only). FAILS on any differing token: release 8296be69 changed today's law on a torn state. A G0 that differs only in rssGB beyond RSS_BAND_GB reads: memory band exceeded (not a token); today's law not judged.
  X     at step 1, for devResidualMag, piResidualMag, forceResidualMag and edgeLeakMag of PHASE_CLOT_S31, the product key x FpBody of GX and of GA agree to |ratio - 1| <= 2e-15 (FpBody and the `along` keys are formed after the solve
        and are not compared). FAILS above: item 2.1 is reverted.
  F1/F2 the scaled difference GB against GA of uMax, vsMax, pMax, bodySlipRms and the time (d(s) = |GB(s) - GA(s)| / max over s of |GA|): <= 2e-9 at step 1 (F1) and <= 1e-7 at every step (F2). F2 is read only if
        1e-7 is at least 10 times the largest scaled |GD - GB| (else NOT READ).
  F3    |dQoutD| <= 3.7e-21 m^3 and |dJaD_mean| <= 2e-4 at the last step (PHASE_CLOT_GATE3_EDGE), GB against GA.
  D2    the PHASE_CLOT_S23_EVENT lines of GA and GB name the same (step, cell) set. A difference is NOT READ (not FAIL) when GD's set differs from GB's too (round-off alone moves an event).
  R     in GB no stale redo and no perturbed pivot, largest linResScaled <= 3.4e-14 and largest linRes <= 2.6e-12. Reported: the share of steps with irFinal = 0.
  F5    irFinal = 0 in at least 90 % of GB's steps; the median tSolve <= 0.70 and the median phaseField <= 0.75 of the mean of GA's and GC's (steps 2 on). |GA - GC| / GA is printed for each part.
  GD    reported: the largest scaled |GD - GB| of F1's quantities, both event sets, the step time at 2 threads; if GD equals GB in every token there is no round-off control, and it says so.

Usage:  s47_digit_gate.py RUN_DIR            RUN_DIR = a returned run folder (case-after-run-*/runs/S47_<arm>/log.phaseClotAxisymmetricFluid, environment.json)
        s47_digit_gate.py --logs G0=f GA=f GB=f GC=f GD=f GX=f [--environment environment.json]
        s47_digit_gate.py --self-test
Exit 0 = every gate PASS or REPORTED, 1 = a FAIL, 2 = something NOT READ (and no FAIL). Standard library only; not in the launch path.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_s46_gate2b as g2b  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
ARMS = ("G0", "GA", "GB", "GC", "GD", "GX")
NEED = {"G0": 20, "GA": 40, "GB": 40, "GC": 40, "GD": 40, "GX": 5}
X_KEYS = ("devResidualMag", "piResidualMag", "forceResidualMag", "edgeLeakMag")
X_TOL = 2e-15
F1_KEYS = ("uMax", "vsMax", "pMax", "bodySlipRms", "time")
F1_TOL, F2_TOL = 2e-9, 1e-7
F3_QOUT, F3_JA = 3.7e-21, 2e-4
R_LINRES, R_SCALED = 2.6e-12, 3.4e-14
F5_IR0, F5_TSOLVE, F5_PHASE = 0.90, 0.70, 0.75
RSS_BAND_GB = 0.030
KV = re.compile(rb"(\w+)=(\S+)")
CHILD_DIR = re.compile(rb"/runs/[^/\s]+/")     # the child's own directory (PHASE_CLOT_GATE3_SET file=<case>/constant/...): two arms differ in it by construction, so it is masked
LIB_VAR = {"G0": b"PHASE_CLOT_S45_LIBBIN", "GA": b"PHASE_CLOT_S46_LIBBIN", "GC": b"PHASE_CLOT_S46_LIBBIN"}


def masked(data: bytes) -> bytes:
    return CHILD_DIR.sub(b"/runs/<child>/", data)


def kv(line: bytes) -> dict:
    out = {}
    for k, v in KV.findall(line):
        try:
            out[k.decode()] = float(v)
        except ValueError:
            out[k.decode()] = v.decode(errors="replace")
    return out


def parse(data: bytes) -> list:
    """One dict per step (the `Time = ` blocks, in order): the key-values of the S19, S23, S31, COST and GATE3_EDGE lines of that step, and its S23_EVENT lines as (step, cell)."""
    steps, cur = [], None
    for line in data.split(b"\n"):
        if line.startswith(b"Time = "):
            cur = {"events": []}
            steps.append(cur)
        elif cur is not None and line.startswith(b"PHASE_CLOT_"):
            tag = line.split(b" ", 1)[0]
            name = {b"PHASE_CLOT_S19": "s19", b"PHASE_CLOT_S23": "s23", b"PHASE_CLOT_S31": "s31", b"PHASE_CLOT_COST": "cost", b"PHASE_CLOT_GATE3_EDGE": "edge"}.get(tag)
            if name and name not in cur:
                cur[name] = kv(line)
            elif tag == b"PHASE_CLOT_S23_EVENT":
                e = kv(line)
                cur["events"].append((int(e["step"]), int(e["cell"])) if "step" in e and "cell" in e else (-1, -1))
    return steps


def num(d: dict, key: str) -> float:
    v = d.get(key)
    return v if isinstance(v, float) else float("nan")


def scaled_diff(new: list, old: list, key: str) -> list:
    """d(s) = |new(s) - old(s)| / max over s of |old|, over the steps both hold (key from the S19 line; 'time' too)."""
    n = min(len(new), len(old))
    ov = [num(old[i].get("s19", {}), key) for i in range(n)]
    nv = [num(new[i].get("s19", {}), key) for i in range(n)]
    top = max((abs(x) for x in ov if x == x), default=float("nan"))
    return [abs(a - b) / top if top > 0 else (0.0 if a == b else float("inf")) for a, b in zip(nv, ov)]


def events(steps: list) -> set:
    return {e for s in steps for e in s["events"]}


def median_from2(steps: list, tag: str, key: str) -> float:
    v = [num(s.get(tag, {}), key) for s in steps[1:]]
    v = [x for x in v if x == x]
    return statistics.median(v) if v else float("nan")


def rss(steps: list) -> list:
    return [num(s.get("s19", {}), "rssGB") for s in steps]


def read_gates(logs: dict, env: dict, child_env: dict) -> list:
    """-> [(gate, status, text)]. `logs` arm -> bytes; `env` the run's environment.json (or {}); `child_env` arm -> the text of runs/S47_<arm>/child.env ('' when none)."""
    rows = []
    add = lambda g, s, t: rows.append((g, s, t))
    logs = {a: masked(v) for a, v in logs.items()}
    P = {a: parse(logs[a]) for a in ARMS if a in logs}
    # ---- PRE
    pre = []
    for a in ARMS:
        if a not in logs:
            pre.append(f"{a}: no log")
        elif len(P[a]) < NEED[a]:
            pre.append(f"{a}: {len(P[a])} steps, fewer than {NEED[a]}")
    s45, s46 = (env.get("s45_reference") or {}).get("sha256"), (env.get("s46_reference") or {}).get("sha256")
    if not s45 or not s46 or s45 == s46:
        pre.append(f"environment.json s45_reference.sha256 {s45!r} and s46_reference.sha256 {s46!r}: two different library hashes are needed (two logs from one library would pass)")
    for a in ("G0", "GA", "GB", "GC", "GD", "GX"):
        txt = child_env.get(a, "").encode() if isinstance(child_env.get(a, ""), str) else child_env.get(a, b"")
        want = LIB_VAR.get(a)
        if want and want not in txt:
            pre.append(f"{a}: child.env does not name {want.decode()}")
        if not want and txt.strip():
            pre.append(f"{a}: child.env names a reference library but {a} runs the S47 build")
    for a in ("G0", "GA"):
        if a in P and P[a] and not num(P[a][0].get("s23", {}), "tornFaces") > 0:
            pre.append(f"{a}: tornFaces = {num(P[a][0].get('s23', {}), 'tornFaces')} at step 1 (a log with no torn face would pass)")
    if pre:
        add("PRE", "NOT READ", "; ".join(pre))
        return rows + [(g, "NOT READ", "the run does not meet the preconditions") for g in ("FLOOR", "G0", "X", "F1", "F2", "F3", "D2", "R", "F5", "GD")]
    add("PRE", "PASS", f"six logs of enough steps; library hashes s45 {s45[:12]} s46 {s46[:12]}; G0 {num(P['G0'][0]['s23'], 'tornFaces'):.0f} and GA {num(P['GA'][0]['s23'], 'tornFaces'):.0f} torn faces at step 1")
    # ---- FLOOR
    ra, rc = rss(P["GA"]), rss(P["GC"])
    band = max((abs(x - y) for x, y in zip(ra, rc)), default=float("nan"))
    floor_prob = [x for x in g2b.compare(logs["GA"], logs["GC"], 40) if not x.startswith("rssGB")]     # compare holds its own 2 MB rssGB check; here memory is judged on its own, against RSS_BAND_GB (ruling R1)
    if not band < RSS_BAND_GB or floor_prob:
        why = (f"rssGB(GA) - rssGB(GC) reaches {band * 1e3:.3f} MB (the band is {RSS_BAND_GB * 1e3:.0f} MB)" if not band < RSS_BAND_GB else "") + ("; " if floor_prob and not band < RSS_BAND_GB else "") + (f"GA and GC differ: {floor_prob[0][:200]}" if floor_prob else "")
        add("FLOOR", "NOT READ", "GA and GC are not equal in every non-timer token, or their memory band is open: there is no reading. " + why)
        return rows + [(g, "NOT READ", "no floor") for g in ("G0", "X", "F1", "F2", "F3", "D2", "R", "F5", "GD")]
    add("FLOOR", "PASS", f"GA and GC equal in every non-timer token over 40 steps; memory band {band * 1e3:.3f} MB < {RSS_BAND_GB * 1e3:.0f} MB")
    # ---- G0
    s46_only = lambda d: b"".join(l for l in d.splitlines(True) if not l.startswith((b"PHASE_CLOT_GATE3_EDGE", b"PHASE_CLOT_GATE3_SET")))     # lines release 8296be69 added (S46 Gate 3); e8ed9d27 cannot print them (BATCH 107 read 2026-12-05: 1329 against 1308 lines, 0 differing tokens without them)
    pr = [x for x in g2b.compare(s46_only(logs["GA"]), s46_only(logs["G0"]), 20) if not x.startswith("rssGB")]     # ruling R1: memory against RSS_BAND_GB, not compare's 2 MB
    r0 = max((abs(x - y) for x, y in zip(rss(P["GA"])[:20], rss(P["G0"])[:20])), default=float("nan"))
    mem = "" if r0 < RSS_BAND_GB else f"rssGB(GA) - rssGB(G0) reaches {r0 * 1e3:.3f} MB (band {RSS_BAND_GB * 1e3:.0f} MB)"
    if pr:
        add("G0", "FAIL", f"release 8296be69 changed today's law on a torn state: {pr[0][:240]}" + (f"; {mem}" if mem else ""))
    elif mem:      # memory alone is not a token of the law (report 20 finding 4)
        add("G0", "FAIL", f"memory band exceeded (not a token); today's law not judged: {mem}")
    else:
        add("G0", "PASS", "release e8ed9d27 (G0) and release 8296be69 (GA) are byte-equal over 20 steps on 732 torn cells (clock fields and rssGB set aside)")
    # ---- X
    bad, vals = [], []
    for k in X_KEYS:
        a, x = P["GA"][0]["s31"], P["GX"][0]["s31"]
        pa, px = num(a, k) * num(a, "FpBody"), num(x, k) * num(x, "FpBody")
        if pa != pa or px != px:
            bad.append(f"{k}: unreadable")
        elif pa == 0:
            if px != 0:
                bad.append(f"{k}: GA product 0, GX {px:.3e}")
        else:
            r = abs(px / pa - 1)
            vals.append(r)
            if r > X_TOL:
                bad.append(f"{k}: |ratio - 1| = {r:.3e}")
    add("X", "FAIL" if bad else "PASS", ("item 2.1 is reverted: " + "; ".join(bad)) if bad else f"four products agree, largest |ratio - 1| {max(vals, default=0):.2e} <= {X_TOL:g}")
    # ---- F1 / F2 / GD
    d_ab = {k: scaled_diff(P["GB"], P["GA"], k) for k in F1_KEYS}
    d_db = {k: scaled_diff(P["GD"], P["GB"], k) for k in F1_KEYS}
    f1 = max(d[0] for d in d_ab.values())
    f2 = max(max(d) for d in d_ab.values())
    gdmax = max(max(d) for d in d_db.values())
    add("F1", "FAIL" if not f1 <= F1_TOL else "PASS", f"largest scaled |GB - GA| at step 1: {f1:.3e} (limit {F1_TOL:g}; predicted <= 1e-11)")
    if f2 <= F2_TOL:
        f2_status = "PASS"
    else:
        f2_status = "FAIL"
    if not F2_TOL >= 10 * gdmax:
        add("F2", "NOT READ", f"the round-off control is too large: largest scaled |GD - GB| {gdmax:.3e} (1e-7 must be at least 10 times it); GA - GB reaches {f2:.3e}")
    else:
        add("F2", f2_status, f"largest scaled |GB - GA| over 40 steps: {f2:.3e} (limit {F2_TOL:g}); largest scaled |GD - GB| {gdmax:.3e}")
    # ---- F3
    qa, qb = num(P["GA"][-1].get("edge", {}), "QoutD"), num(P["GB"][-1].get("edge", {}), "QoutD")
    ja, jb = num(P["GA"][-1].get("edge", {}), "JaD_mean"), num(P["GB"][-1].get("edge", {}), "JaD_mean")
    if any(v != v for v in (qa, qb, ja, jb)):
        add("F3", "NOT READ", "PHASE_CLOT_GATE3_EDGE QoutD / JaD_mean unreadable at the last step")
    else:
        add("F3", "FAIL" if abs(qb - qa) > F3_QOUT or abs(jb - ja) > F3_JA else "PASS", f"|dQoutD| {abs(qb - qa):.3e} m3 (limit {F3_QOUT:g}), |dJaD_mean| {abs(jb - ja):.3e} (limit {F3_JA:g}) at the last step")
    # ---- D2
    ea, eb, ed = events(P["GA"]), events(P["GB"]), events(P["GD"])
    if ea == eb:
        add("D2", "PASS", f"GA and GB name the same {len(ea)} tear events (GD {len(ed)})")
    elif ed != eb:
        add("D2", "NOT READ", f"GA {len(ea)} and GB {len(eb)} tear events differ, and GD ({len(ed)}) differs from GB too: round-off alone moves an event; the decision is escalated with the three event sets")
    else:
        add("D2", "FAIL", f"events added {sorted(eb - ea)[:6]} lost {sorted(ea - eb)[:6]} (GA {len(ea)}, GB {len(eb)}, GD {len(ed)} equals GB)")
    # ---- R
    gb = P["GB"]
    redo = sum(num(s["s19"], "staleRedo") > 0 or num(s["s19"], "perturbedPivots") > 0 for s in gb)
    lr, ls = max(num(s["s19"], "linRes") for s in gb), max(num(s["s19"], "linResScaled") for s in gb)
    ir0 = sum(num(s["s19"], "irFinal") == 0 for s in gb) / len(gb)
    add("R", "FAIL" if redo or not lr <= R_LINRES or not ls <= R_SCALED else "PASS", f"GB: {redo} steps with a stale redo or a perturbed pivot, largest linRes {lr:.3e} (limit {R_LINRES:g}), largest linResScaled {ls:.3e} (limit {R_SCALED:g}); share of steps with irFinal = 0: {ir0:.3f}")
    # ---- F5
    ts = {a: median_from2(P[a], "s19", "tSolve") for a in ("GA", "GB", "GC")}
    ph = {a: median_from2(P[a], "cost", "phaseField") for a in ("GA", "GB", "GC")}
    rt, rp = ts["GB"] / ((ts["GA"] + ts["GC"]) / 2), ph["GB"] / ((ph["GA"] + ph["GC"]) / 2)
    fl = lambda d: abs(d["GA"] - d["GC"]) / d["GA"]
    bad = ([f"irFinal = 0 in {ir0:.3f} of the steps (< {F5_IR0})"] if not ir0 >= F5_IR0 else []) + ([f"tSolve ratio {rt:.3f} > {F5_TSOLVE}"] if not rt <= F5_TSOLVE else []) + ([f"phaseField ratio {rp:.3f} > {F5_PHASE}"] if not rp <= F5_PHASE else [])
    add("F5", "FAIL" if bad else "PASS", (("a saving that did not act (reported, not shipped as a gain): " + "; ".join(bad) + "; ") if bad else "each saving acted: ") + f"tSolve GB/mean(GA, GC) {rt:.3f}, phaseField {rp:.3f}, irFinal = 0 in {ir0:.3f}; |GA - GC|/GA tSolve {fl(ts):.3f}, phaseField {fl(ph):.3f}")
    # ---- GD
    same = not [x for x in g2b.compare(logs["GB"], logs["GD"], 40) if not x.startswith("rssGB")]     # ruling R1: memory is not a digit
    st = lambda a: median_from2(P[a], "cost", "step")
    add("GD", "REPORTED", ("GD equals GB in every non-timer token: 2 threads moved no digit, there is no round-off control (D2 and F2 are read as written); " if same else "") + f"largest scaled |GD - GB| {gdmax:.3e}; tear events GB {len(eb)}, GD {len(ed)}; median step GD {st('GD'):.3f} s against GB {st('GB'):.3f} s")
    return rows


def verdict(rows: list) -> int:
    st = [s for _g, s, _t in rows]
    return 1 if "FAIL" in st else 2 if "NOT READ" in st else 0


def run_dir_inputs(run: Path):
    logs, child_env = {}, {}
    for arm in ARMS:
        hits = sorted(run.glob(f"case-after-run-*/runs/S47_{arm}/log.phaseClotAxisymmetricFluid"))
        if hits:
            logs[arm] = hits[0].read_bytes()
            ce = hits[0].parent / "child.env"
            child_env[arm] = ce.read_text() if ce.is_file() else ""
    env_f = run / "environment.json"
    env = json.loads(env_f.read_text()) if env_f.is_file() else {}
    return logs, env, child_env


# ---------------------------------------------------------------------------------------- self-test
def synth(n: int = 40, torn: float = 732, ir: int = 2, ts: float = 1.4, ph: float = 1.6, rss0: float = 3.087, events_at: tuple = ((5, 111), (9, 222)), step0: int = 1034) -> bytes:
    """A log in the shape of the real one, n steps."""
    L = [b"PHASE_CLOT_CONFIG a=1"]
    for s in range(1, n + 1):
        t = 0.0242 + 4.8e-5 * s
        L.append(b"Time = %.6gs" % t)
        L.append(b"PHASE_CLOT_S19 time=%.17g step=%d tSolve=%.9g tNumeric=8.1 tSymbolic=0 symbolicCount=1 linRes=8.35e-15 linResScaled=3.33e-15 staleRedo=0 perturbedPivots=0 irFirst=0 irFinal=%d rssGB=%.6f uMax=%.17g vsMax=%.17g pMax=%.17g bodySlipRms=%.17g"
                 % (t, step0 + s, ts * (1 + 0.01 * (s % 3)), ir, rss0 + 1e-5 * s, 3.0e-3 + 1e-6 * s, 3.1e-3 + 1e-6 * s, 2.0e-2 + 1e-5 * s, 8.5e-6 + 1e-9 * s))
        L.append(b"PHASE_CLOT_S23 time=%.17g step=%d tornCells=732 tornFaces=%.0f" % (t, step0 + s, torn))
        L.append(b"PHASE_CLOT_S31 time=%.17g step=%d FpBody=1.74e-13 devResidualMag=1.09e-14 piResidualMag=5.05e-15 forceResidualMag=2.69e-15 edgeLeakMag=1.9e-4" % (t, step0 + s))
        L.append(b"PHASE_CLOT_COST time=%.6g step=%.4f phaseField=%.4f block=14.6" % (t, 18.6 + s * 0.01, ph * (1 + 0.01 * (s % 4))))
        L.append(b"PHASE_CLOT_GATE3_EDGE step=%d time=%.10e deltaT=4.8e-05 JaD_mean=1.14e+00 QoutD=-1.92e-20" % (step0 + s, t))
        for (es, cell) in events_at:
            if es == s:
                L.append(b"PHASE_CLOT_S23_EVENT time=%.17g step=%d cell=%d branch=stretch" % (t, step0 + s, cell))
    return b"\n".join(L) + b"\n"


def edit(data: bytes, key: str, fn, steps=None) -> bytes:
    """Apply fn(old float) to every `key=` value of every PHASE_CLOT_S19 line (or the listed 1-based steps)."""
    out, n = [], 0
    for line in data.split(b"\n"):
        if line.startswith(b"Time = "):
            n += 1
        if line.startswith(b"PHASE_CLOT_S19 ") and (steps is None or n in steps):
            line = re.sub(rb"(?<= %s=)(\S+)" % key.encode(), lambda m: repr(fn(float(m.group(1)))).encode(), line)
        out.append(line)
    return b"\n".join(out)


def sub_line(data: bytes, tag: bytes, key: str, fn, step: int) -> bytes:
    out, n = [], 0
    for line in data.split(b"\n"):
        if line.startswith(b"Time = "):
            n += 1
        if line.startswith(tag + b" ") and n == step:
            line = re.sub(rb"(?<= %s=)(\S+)" % key.encode(), lambda m: repr(fn(float(m.group(1)))).encode(), line)
        out.append(line)
    return b"\n".join(out)


def gate3_set(arm: str, name: str = "s46Gate3Cells.txt"):
    return lambda d: d.replace(b"\nPHASE_CLOT_S23 ", b"\nPHASE_CLOT_GATE3_SET file=/content/r/AM2020_planar_mural_detachment/runs/%s/constant/%s nCells=140250\nPHASE_CLOT_S23 " % (arm.encode(), name.encode()), 1)


GOOD_ENV = {"s45_reference": {"sha256": "a" * 64}, "s46_reference": {"sha256": "b" * 64}}
GOOD_CE = {"G0": "export PHASE_CLOT_S45_LIBBIN=x", "GA": "export PHASE_CLOT_S46_LIBBIN=x", "GC": "export PHASE_CLOT_S46_LIBBIN=x", "GB": "", "GD": "", "GX": ""}


def good_logs() -> dict:
    ga = synth()
    gb = edit(edit(edit(edit(edit(edit(ga, "uMax", lambda v: v * (1 + 1e-13)), "irFinal", lambda v: 0.0), "tSolve", lambda v: v * 0.5), "linRes", lambda v: v * 1.2), "pMax", lambda v: v * (1 - 1e-13)), "time", lambda v: v)
    gb = re.sub(rb"phaseField=([\d.]+)", lambda m: b"phaseField=%.4f" % (float(m.group(1)) * 0.6), gb)
    gd = edit(gb, "uMax", lambda v: v * (1 + 2e-14))
    return {"GA": ga, "GC": synth(), "GB": gb, "GD": gd, "GX": synth(5), "G0": synth(20)}


def status(rows: list, gate: str) -> str:
    return next(s for g, s, _t in rows if g == gate)


def self_test() -> int:
    fails = []

    def expect(label, rows, gate, want):
        got = status(rows, gate)
        ok = got == want
        print(("ok    " if ok else "FAIL  ") + f"{label}: {gate} {got}" + ("" if ok else f" (wanted {want}): " + next(t for g, _s, t in rows if g == gate)[:200]))
        if not ok:
            fails.append(label)
    base = good_logs()
    rows = read_gates(base, GOOD_ENV, GOOD_CE)
    for g in ("PRE", "FLOOR", "G0", "X", "F1", "F2", "F3", "D2", "R", "F5"):
        expect("positive control (all within the limits)", rows, g, "PASS")
    expect("positive control", rows, "GD", "REPORTED")
    assert verdict(rows) == 0, rows

    def run(label, gate, want, edits=None, env=None, ce=None):
        logs = dict(base)
        for a, f in (edits or {}).items():
            logs[a] = f(logs[a])
        expect(label, read_gates(logs, env if env is not None else GOOD_ENV, ce if ce is not None else GOOD_CE), gate, want)
    # PRE
    run("NEGATIVE G0 holds 19 steps", "PRE", "NOT READ", {"G0": lambda d: synth(19)})
    run("NEGATIVE GA has no torn face at step 1", "PRE", "NOT READ", {"GA": lambda d: synth(torn=0)})
    run("NEGATIVE one library hash for both references", "PRE", "NOT READ", env={"s45_reference": {"sha256": "c" * 64}, "s46_reference": {"sha256": "c" * 64}})
    run("NEGATIVE G0's child.env names the s46 library", "PRE", "NOT READ", ce=dict(GOOD_CE, G0=GOOD_CE["GA"]))
    run("NEGATIVE GB's child.env names a reference library", "PRE", "NOT READ", ce=dict(GOOD_CE, GB=GOOD_CE["GA"]))
    run("NEGATIVE a log missing (GD)", "PRE", "NOT READ", {"GD": lambda d: b""})
    # FLOOR
    run("NEGATIVE GA and GC differ in one non-timer digit", "FLOOR", "NOT READ", {"GC": lambda d: sub_line(d, b"PHASE_CLOT_S19", "pMax", lambda v: v * (1 + 1e-15), 7)})
    run("NEGATIVE the memory band between GA and GC is 40 MB", "FLOOR", "NOT READ", {"GC": lambda d: edit(d, "rssGB", lambda v: v + 0.040)})
    run("GA and GC differ only in their own child directory (PHASE_CLOT_GATE3_SET file=)", "FLOOR", "PASS", {"GA": gate3_set("S47_GA"), "GC": gate3_set("S47_GC")})
    run("NEGATIVE GA and GC name different cell-set files (beyond the child directory)", "FLOOR", "NOT READ", {"GA": gate3_set("S47_GA"), "GC": gate3_set("S47_GC", "other.txt")})
    run("GA and GC differ only in timers and 1 MB of memory", "FLOOR", "PASS", {"GC": lambda d: edit(edit(d, "tSolve", lambda v: v * 1.07), "rssGB", lambda v: v + 0.001)})
    # G0
    run("NEGATIVE one digit of one S23 value differs in G0", "G0", "FAIL", {"G0": lambda d: d.replace(b"tornCells=732 tornFaces=732", b"tornCells=732 tornFaces=733", 1)})
    run("G0 prints no GATE3 lines (release e8ed9d27 has none; BATCH 107)", "G0", "PASS", {"G0": lambda d: b"".join(l for l in d.splitlines(True) if not l.startswith(b"PHASE_CLOT_GATE3_"))})
    run("NEGATIVE G0 prints no GATE3 lines and one S23 digit differs", "G0", "FAIL", {"G0": lambda d: b"".join(l for l in d.splitlines(True) if not l.startswith(b"PHASE_CLOT_GATE3_")).replace(b"tornCells=732 tornFaces=732", b"tornCells=732 tornFaces=733", 1)})
    run("NEGATIVE G0 differs in a non-clock S19 key (linRes)", "G0", "FAIL", {"G0": lambda d: sub_line(d, b"PHASE_CLOT_S19", "linRes", lambda v: v * 1.0000001, 12)})
    # X
    run("X: 1e-16 relative change of a product", "X", "PASS", {"GX": lambda d: sub_line(d, b"PHASE_CLOT_S31", "devResidualMag", lambda v: v * (1 + 1e-16), 1)})
    run("NEGATIVE X: a product off by 1e-13", "X", "FAIL", {"GX": lambda d: sub_line(d, b"PHASE_CLOT_S31", "piResidualMag", lambda v: v * (1 + 1e-13), 1)})
    run("NEGATIVE X: FpBody off by 1e-9 (every product moves)", "X", "FAIL", {"GX": lambda d: sub_line(d, b"PHASE_CLOT_S31", "FpBody", lambda v: v * (1 + 1e-9), 1)})
    # F1 / F2
    run("NEGATIVE F1: uMax off by 3e-9 (scaled) at step 1", "F1", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "uMax", lambda v: v + 3e-9 * 4.0e-3, 1)})
    run("NEGATIVE F2: pMax off by 2e-7 (scaled) at step 20 in GB and GD (the S47 build)", "F2", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "pMax", lambda v: v + 2e-7 * 2.4e-2, 20), "GD": lambda d: sub_line(d, b"PHASE_CLOT_S19", "pMax", lambda v: v + 2e-7 * 2.4e-2, 20)})
    run("F2 NOT READ when the round-off control is large (GD - GB 5e-8)", "F2", "NOT READ", {"GD": lambda d: sub_line(d, b"PHASE_CLOT_S19", "uMax", lambda v: v + 5e-8 * 4.0e-3, 30)})
    run("NEGATIVE F1: the time differs", "F1", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "time", lambda v: v + 1e-6, 1)})
    # F3
    run("NEGATIVE F3: QoutD moved by 4e-21", "F3", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_GATE3_EDGE", "QoutD", lambda v: v + 4e-21, 40)})
    run("NEGATIVE F3: JaD_mean moved by 3e-4", "F3", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_GATE3_EDGE", "JaD_mean", lambda v: v + 3e-4, 40)})
    # D2
    run("NEGATIVE D2: an event moved a step in GB and GD (the S47 build)", "D2", "FAIL", {"GB": lambda d: d.replace(b"step=1039 cell=111", b"step=1040 cell=111"), "GD": lambda d: d.replace(b"step=1039 cell=111", b"step=1040 cell=111")})
    run("D2 NOT READ: GB and GD both moved it (round-off alone moves an event)", "D2", "NOT READ", {"GB": lambda d: d.replace(b"step=1039 cell=111", b"step=1040 cell=111"), "GD": lambda d: d.replace(b"step=1039 cell=111", b"step=1041 cell=111")})
    run("NEGATIVE D2: an event lost in GB and GD (the S47 build)", "D2", "FAIL", {"GB": lambda d: re.sub(rb"PHASE_CLOT_S23_EVENT[^\n]*cell=222[^\n]*\n", b"", d), "GD": lambda d: re.sub(rb"PHASE_CLOT_S23_EVENT[^\n]*cell=222[^\n]*\n", b"", d)})
    # R
    run("NEGATIVE R: a stale redo in GB", "R", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "staleRedo", lambda v: 1.0, 9)})
    run("NEGATIVE R: linResScaled 4e-14", "R", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "linResScaled", lambda v: 4e-14, 9)})
    run("NEGATIVE R: linRes 3e-12", "R", "FAIL", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "linRes", lambda v: 3e-12, 9)})
    # F5
    run("NEGATIVE F5: GB still refines (irFinal 2)", "F5", "FAIL", {"GB": lambda d: edit(d, "irFinal", lambda v: 2.0)})
    run("NEGATIVE F5: tSolve of GB is 0.8 of GA's", "F5", "FAIL", {"GB": lambda d: edit(d, "tSolve", lambda v: v * 1.6)})
    run("NEGATIVE F5: phaseField of GB is 0.9 of GA's", "F5", "FAIL", {"GB": lambda d: re.sub(rb"phaseField=([\d.]+)", lambda m: b"phaseField=%.4f" % (float(m.group(1)) * 1.5), d)})
    # GD equal to GB
    rows = read_gates(dict(base, GD=base["GB"]), GOOD_ENV, GOOD_CE)
    ok = "no round-off control" in next(t for g, _s, t in rows if g == "GD")
    print(("ok    " if ok else "FAIL  ") + "GD equal to GB says there is no round-off control")
    if not ok:
        fails.append("gd equal")
    # the real step-stopped pair (Gate 3's S46_B / S46_B2, one Xeon session, 75 fixed steps): 0 differing non-clock tokens, replayed to the END
    real = ROOT / "preflight/20261205-094134-am2020-main-case/case-after-run-AM2020_planar_mural_detachment/runs"
    if (real / "S46_B/log.phaseClotAxisymmetricFluid").is_file() and (real / "S46_B2/log.phaseClotAxisymmetricFluid").is_file():
        a, b = (real / "S46_B/log.phaseClotAxisymmetricFluid").read_bytes(), (real / "S46_B2/log.phaseClotAxisymmetricFluid").read_bytes()
        n = len(parse(a))
        ok = any("PHASE_CLOT_GATE3_SET" in x for x in g2b.compare(a, b, 75))
        print(("ok    " if ok else "FAIL  ") + "NEGATIVE real pair, child directory unmasked: the PHASE_CLOT_GATE3_SET file= path differs (runs/S46_B against runs/S46_B2)")
        if not ok:
            fails.append("real pair unmasked")
        a, b = masked(a), masked(b)
        pr = g2b.compare(a, b, 75)
        tokens = [x for x in pr if not x.startswith("rssGB")]      # the memory band is judged on its own below
        ok = tokens == [] and n >= 75
        print(("ok    " if ok else "FAIL  ") + f"the real pair S46_B / S46_B2 replayed to its END ({n} steps), child directory masked: {len(tokens)} differing non-clock tokens" + ("" if ok else f": {tokens[:2]}"))
        if not ok:
            fails.append("real pair")
        flip = re.sub(rb"(?m)(^PHASE_CLOT_S19 [^\n]*? uMax=)(\d)", lambda m: m.group(1) + (b"9" if m.group(2) != b"9" else b"8"), b, count=1)
        ok = [x for x in g2b.compare(a, flip, 75) if not x.startswith("rssGB")] != []
        print(("ok    " if ok else "FAIL  ") + "MUTATION real pair: the first digit of the first uMax of S46_B2 changed -> a difference is found")
        if not ok:
            fails.append("real mutation")
        band = max(abs(x - y) for x, y in zip(rss(parse(a)), rss(parse(b))))
        rows = read_gates({"GA": a, "GC": b, "G0": b, "GB": a, "GD": b, "GX": b}, GOOD_ENV, GOOD_CE)
        floor_text = next(t for g, _s, t in rows if g == "FLOOR")
        ok = status(rows, "FLOOR") == "PASS" and "PHASE_CLOT line" not in floor_text
        print(("ok    " if ok else "FAIL  ") + f"the real pair as the floor (GA, GC): FLOOR {status(rows, 'FLOOR')} (wanted PASS: memory band {band * 1e3:.3f} MB against {RSS_BAND_GB * 1e3:.0f} MB; no token differs)")
        if not ok:
            fails.append("real floor")
        b40 = edit(b, "rssGB", lambda v: v + 0.040)
        band40 = max(abs(x - y) for x, y in zip(rss(parse(a)), rss(parse(b40))))
        rows = read_gates({"GA": a, "GC": b40, "G0": b40, "GB": a, "GD": b40, "GX": b40}, GOOD_ENV, GOOD_CE)
        ok = status(rows, "FLOOR") == "NOT READ"
        print(("ok    " if ok else "FAIL  ") + f"NEGATIVE real pair, 40 MB planted on every rssGB of S46_B2: FLOOR {status(rows, 'FLOOR')} (wanted NOT READ: memory band {band40 * 1e3:.3f} MB)")
        if not ok:
            fails.append("real floor 40 MB")
        rows = read_gates({"GA": a, "GC": a, "G0": b40, "GB": a, "GD": a, "GX": a}, GOOD_ENV, GOOD_CE)
        g0_text = next(t for g, _s, t in rows if g == "G0")
        ok = status(rows, "G0") == "FAIL" and "memory band exceeded (not a token); today's law not judged" in g0_text and "changed today's law" not in g0_text
        print(("ok    " if ok else "FAIL  ") + f"NEGATIVE 40 MB planted on G0 only: G0 {status(rows, 'G0')} (wanted FAIL with the memory text, not the law-change text, ruling R1): {g0_text[:120]}")
        if not ok:
            fails.append("G0 40 MB")
        rows = read_gates({"GA": a, "GC": a, "G0": b, "GB": a, "GD": a, "GX": a}, GOOD_ENV, GOOD_CE)
        ok = status(rows, "G0") == "PASS"
        print(("ok    " if ok else "FAIL  ") + f"the real pair as G0 (GA, G0 = S46_B, S46_B2): G0 {status(rows, 'G0')} (wanted PASS: 12.97 MB is inside the 30 MB band)")
        if not ok:
            fails.append("G0 real pair")
    else:
        print("FAIL  the real step-stopped pair is absent (preflight/20261205-094134-am2020-main-case S46_B, S46_B2)")
        fails.append("real pair absent")
    # source mutants: a threshold or a comparison weakened must flip a negative above
    src = Path(__file__).read_text()
    edits = [("\nF1_TOL, F2_TOL = 2e-9, 1e-7", "\nF1_TOL, F2_TOL = 2e-9, 1e9", "F2", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "pMax", lambda v: v + 2e-7 * 2.4e-2, 20), "GD": lambda d: sub_line(d, b"PHASE_CLOT_S19", "pMax", lambda v: v + 2e-7 * 2.4e-2, 20)}, "PASS"),
             ("\nX_TOL = 2e-15", "\nX_TOL = 1.0", "X", {"GX": lambda d: sub_line(d, b"PHASE_CLOT_S31", "piResidualMag", lambda v: v * (1 + 1e-13), 1)}, "PASS"),
             ("\nR_LINRES, R_SCALED = 2.6e-12, 3.4e-14", "\nR_LINRES, R_SCALED = 2.6e-12, 1.0", "R", {"GB": lambda d: sub_line(d, b"PHASE_CLOT_S19", "linResScaled", lambda v: 4e-14, 9)}, "PASS"),
             ("\nF5_IR0, F5_TSOLVE, F5_PHASE = 0.90, 0.70, 0.75", "\nF5_IR0, F5_TSOLVE, F5_PHASE = 0.0, 9.0, 9.0", "F5", {"GB": lambda d: edit(d, "tSolve", lambda v: v * 1.6)}, "PASS"),
             ("    elif ed != eb:\n", "    elif False:\n", "D2", {"GB": lambda d: d.replace(b"step=1039 cell=111", b"step=1040 cell=111"), "GD": lambda d: d.replace(b"step=1039 cell=111", b"step=1041 cell=111")}, "FAIL"),
             ("    logs = {a: masked(v) for a, v in logs.items()}\n", "", "FLOOR", {"GA": gate3_set("S47_GA"), "GC": gate3_set("S47_GC")}, "NOT READ"),
             ("    pr = [x for x in g2b.compare(s46_only(logs[\"GA\"]), s46_only(logs[\"G0\"]), 20) if not x.startswith(\"rssGB\")]", "    pr = [x for x in [] if not x.startswith(\"rssGB\")]", "G0", {"G0": lambda d: d.replace(b"tornFaces=732", b"tornFaces=733", 1)}, "PASS")]
    for old, new, gate, ed, want in edits:
        assert src.count(old) == 1, old
        ns = {"__name__": "mutant", "__file__": __file__}
        exec(compile(src.replace(old, new), "<mutant>", "exec"), ns)
        logs = dict(base)
        for a, f in ed.items():
            logs[a] = f(logs[a])
        got = status(ns["read_gates"](logs, GOOD_ENV, GOOD_CE), gate)
        killed = got == want
        print(("ok    " if killed else "FAIL  ") + f"SOURCE MUTANT ({old.strip()[:60]!r}): the {gate} negative now reads {got}: " + ("killed (the unmutated gate reads it otherwise)" if killed else "SURVIVED"))
        if not killed:
            fails.append("source mutant " + old[:30])
    print(f"{len(fails)} failed" if fails else "S47 DIGIT GATE SELF-TEST PASSED")
    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run", nargs="?", help="a returned run folder")
    ap.add_argument("--logs", nargs="*", default=[], help="ARM=path, ...")
    ap.add_argument("--environment", default=None)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.run:
        logs, env, child_env = run_dir_inputs(Path(a.run))
    elif a.logs:
        logs = {kv_.split("=", 1)[0]: Path(kv_.split("=", 1)[1]).read_bytes() for kv_ in a.logs}
        env = json.loads(Path(a.environment).read_text()) if a.environment else {}
        child_env = {}
    else:
        print("a run folder, --logs or --self-test is required", file=sys.stderr)
        return 2
    rows = read_gates(logs, env, child_env)
    for g, s, t in rows:
        print(f"{g:6} {s:9} {t}")
    code = verdict(rows)
    print({0: "S47 DIGIT GATE: PASS", 1: "S47 DIGIT GATE: FAIL", 2: "S47 DIGIT GATE: NOT READ"}[code])
    return code


if __name__ == "__main__":
    sys.exit(main())
