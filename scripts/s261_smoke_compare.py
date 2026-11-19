#!/usr/bin/env python3
"""BATCH 85, the S26.1 smoke: the PAIRED gates of design research/designs/2026-10-18-S26.1-transient-transport-weighted-accuracy.md
rev. 2 section 5, as amended by rev. 2.1 R1-R9 (solver-engineer 09, docket research/investigations/20261018-0100-S26.1-transient-
accuracy/). The per-child gates (S26-EPS, S26-DT's bound check, S26-EL's consistency, S26-SPD, S261-CONFIG / SHARES / CONTENT)
are in assess_case.s26_report; this script needs all three children, so it runs locally on the returned cases. It runs nothing.

usage:
  python3 -B scripts/s261_smoke_compare.py --card CARD.json --s1 S1 --s2 S2 --s3 S3 [--rt-b RT_B] [--json OUT]
  python3 -B scripts/s261_smoke_compare.py --self-test
    S1 = S26.1 at eps; S2 = S26.1 at eps/2 (eps_C1 = eps/4), dtMax/2, deltaT0/2 (the Richardson reference); S3 = S26 (126d7e91),
    each a returned case directory (log.phaseClotAxisymmetricFluid, child.json, 0/Vc 0/Ccx 0/Ccy 0/Ccz, the time directories).
    CARD (pre-registered before launch 2; the case engineer writes it): {"t_s": s, "h_c": m, "N_S1_pred": steps (R6),
    "action_intervals": [s, ...] (every adjustableRunTime write/FO interval; R2: [5e-5] covers the 1e-4 and 1e-3 grids),
    "apex": [x, y, z] m, "contact_distance": m (one interface width + h), "s3_fallback": bool (R5),
    "seconds_per_step": s (the dry run's measured S1 s/step), "saddle_T_s": [0.15, 0.2]}. A missing key is REFUSED (exit 2).
exit 0 = no FAIL, 1 = a FAIL, 2 = an input or the card is missing or unreadable.

THE FIELDS. theta = thetaC + thetaH (the gate fields, written every 5e-5 s through the run, R2); when a write holds only q,
theta = phi0 (1 - q) (.C L7306; phi0 = skeletonVolumeFraction from constant/phaseClotProperties; the 5a B84 frames). Weights
w = theta V. X = sum w x/sum w; |Vs|_w = sqrt(sum w |Vs|^2); M = sum w (x - X)(x - X)^T/sum w.
t_c (section 5): the first write of the child at which a cell with q <= 0.5 lies within contact_distance of the apex. The marks
use S2's t_c (the reference); every child's t_c is printed.
THE MARKS (section 5): start-up t_s + 0.05/0.1/0.2/0.3/0.5/1 ms; contact t_c + the same; every 1 ms write. A mark that does not
coincide with a write of S1 AND S2 (within 1e-12 s) is NOT MEASURED (R2).
THE RATIO RULE (R1): per mark, over that mark's own window -- [t_s, mark] for a start-up mark and a 1 ms write before t_c,
[t_c, mark] for a contact mark and a 1 ms write after t_c -- the share of simulated time with dt_S2/dt_S1 in [0.45, 0.55] must be
>= 0.9, excluding S1's steps 1-2 (by simulated time) for the start-up windows. Otherwise NOT MEASURED.
RICHARDSON (common): E = 2|X_S1 - X_S2|/|X_S2|; PASS <= 1.2e-2, INVESTIGATE (1.2e-2, 2e-2], FAIL > 2e-2.
  P1  position: E = 2|(X_S1 - X_S2).e|/d, e = unit(X_S2(last write) - X_S2(t_s)), d = (X_S2(t) - X_S2(t_s)).e; NOT MEASURED when
      d < h_c, a content drift > 1e-6 (either run, against its own t_s content), or the mark is in the lodged window (t >= t_c, R4).
  P2  shape: sigma_e = the content std along e; E = 2|sigma_S1 - sigma_S2|/d; NOT MEASURED as P1.
  C1  transient: |Vs|_w (from the fields, all three children); E against S2 at the start-up and contact marks; NOT MEASURED when
      |Vs_S2|_w = 0. And C1 binds >= 1 S1 step in each transient window ([t_s, t_s + 1 ms]; [t_c, t_c + 1 ms]): 0 binds is FAIL
      (the bound is inert). Without a t_c the contact window is NOT MEASURED.
      S33 F3 (design 2026-11-18-S33 section 2.3): a bind is a step whose `binder` is `transient`. From S33 the label names the
      argmin on every step and the end-of-step trim is its own key (`trim=`); before S33 a trimmed step read `writeAlign`
      (2143 of 2162 steps on run 20261118-000315, up to 138 of them bound by the transient), so an S33 log counts those
      steps and a pre-S33 log does not. No past verdict is re-scored.
  A gate NOT MEASURED at every one of its marks reads INCONCLUSIVE (R1): not a pass; S26.1 is not verified while P1 or C1 is.
  NOT DISCRIMINATING (section 5): P1 (C1) discriminates only if E(S3 vs S2) >= 1e-2 at some mark where the gate is MEASURED and
      S3 wrote. Reported per mark group; under the S3 fallback (R5) the contact group is UNTESTED (S3 fallback), never a pass.
  speed: S1 steps <= 1.5 N_S1_pred (R6), FAIL above.
  S26-DT: OpenFOAM-13's rule replayed on every logged step n >= 2 of each child: dt_pre = min(1.2 deltaT_(n-1), min applied) (the
      strict bounds / the child's logged strictBoundMargin, 1 on S3); T = the time to the next action from the card's intervals;
      N = label(T/dt_pre + 0.99); expected T/N (dt_pre when N = 0, or no intervals); FAIL on any step not reproduced to 1e-12.
  S26-EL: selected by child.json's s26_colab_check (restart_inject: judged by s26_do_nothing_check.py inject); otherwise a positive
      elasticRateMax while every F3 rMax <= 4 is a FAIL.
  standard: F3 rMax <= 4, SPD beMinMinor > 0, no nan/inf in a PHASE_CLOT_ line, VS max(maxVs/maxU) <= 20 (s26_smoke_compare).
  INSTRUMENT: at each S1/S2 main write, this scorer's content, X and |Vs|_w from the fields equal the solver's
      PHASE_CLOT_S261_CONTENT line to 1e-6 relative (fields at writePrecision 17); FAIL otherwise (a scorer/solver mismatch).
REPORTED (not gated): R1, the content stress resultant sum theta G dev(be) V (each run's own theta and G) where be was written,
  2|R_S1 - R_S2|/|R_S2| beside the SMOKE prediction (R3: about 8e-5 to 1.1e-3 plus the contact transient, order only; the 5a-type
  travel drift, 4-12.5% at 2 ms of continuous fast travel, is NOT TESTED by this smoke); P2' (lodged): 2|lambda_i,S1 - lambda_i,S2|
  /|lambda_i,S2(t) - lambda_i,S2(t_c)|, NOT MEASURED below 1e-6 lambda_S2(t_c) (R4); the band shares of sigmaW and r_a over
  [t_c, t_c + 2 ms] and the saddle line (R8): (150-200 ms)/(S1's median dt there) x seconds_per_step: FEASIBLE <= 100 h, INFEASIBLE
  > 240 h, between: Alireza's decision; explicitMag/GammaMax per child at the marks; the RT restart (R9, --rt-b): the restored
  s261TransientRate > 0, else the RT test is INCONCLUSIVE. A2 (aligned stress) is NOT FORMED here (it needs the face addressing).
"""
from __future__ import annotations

import argparse
import bisect
import json
import math
import re
import statistics
import sys
import tempfile
from pathlib import Path

PASS_LINE, FAIL_LINE = 1.2e-2, 2e-2
DISCRIMINATING = 1e-2
RATIO_BAND = (0.45, 0.55)
IN_BAND_SHARE = 0.9
MARK_TOL = 1e-12
DRIFT_MAX = 1e-6
SPEED_FACTOR = 1.5
F3_R_MAX, VS_LIMIT = 4.0, 20.0
DT_REL = 1e-12
INSTRUMENT_REL = 1e-6
P2P_FLOOR = 1e-6
SADDLE_FEASIBLE_H, SADDLE_INFEASIBLE_H = 100.0, 240.0
OFFSETS = (5e-5, 1e-4, 2e-4, 3e-4, 5e-4, 1e-3)
R1_SMOKE_PREDICTION = "8e-5 to 1.1e-3 plus the contact transient (numerics 07 section 3, order only)"
GREAT = 2.0 ** 52
CARD_KEYS = ("t_s", "h_c", "N_S1_pred", "action_intervals", "apex", "contact_distance", "s3_fallback", "seconds_per_step",
             "saddle_T_s")
APPLIED = ("dtFluidCo", "dtElastic", "dtBe", "dtBeAcc", "dtTransient", "dtTransport", "dtCarrier", "dtNetDiff", "dtMax")
STRICT = ("dtElastic", "dtBe")


class Refused(ValueError):
    pass


# ---- fields ---------------------------------------------------------------------------------------------------------------
def _body(text: str) -> str:
    i = text.find("internalField")
    if i < 0:
        raise ValueError("no internalField")
    return text[i:]


def read_scalar(path: Path, n: int | None = None) -> list:
    b = _body(path.read_text(errors="replace"))
    m = re.match(r"internalField\s+uniform\s+(\S+?);", b)
    if m:
        if n is None:
            raise ValueError(f"{path}: uniform field and no cell count")
        return [float(m.group(1))] * n
    m = re.match(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", b)
    if not m:
        raise ValueError(f"{path}: not a scalar internalField")
    k = int(m.group(1))
    vals = b[m.end():].split(")", 1)[0].split()
    if len(vals) != k:
        raise ValueError(f"{path}: {len(vals)} values for {k} cells")
    return [float(v) for v in vals]


def read_vector(path: Path, n: int | None = None) -> list:
    b = _body(path.read_text(errors="replace"))
    m = re.match(r"internalField\s+uniform\s+\(([^)]*)\)\s*;", b)
    if m:
        if n is None:
            raise ValueError(f"{path}: uniform field and no cell count")
        return [tuple(float(x) for x in m.group(1).split())] * n
    m = re.match(r"internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", b)
    if not m:
        raise ValueError(f"{path}: not a vector internalField")
    k = int(m.group(1))
    trip = re.findall(r"\(([^()]*)\)", b[m.end():].split("\n)", 1)[0])
    if len(trip) != k:
        raise ValueError(f"{path}: {len(trip)} vectors for {k} cells")
    return [tuple(float(x) for x in t.split()) for t in trip]


def read_symm(path: Path, n: int | None = None) -> list:
    b = _body(path.read_text(errors="replace"))
    m = re.match(r"internalField\s+uniform\s+\(([^)]*)\)\s*;", b)
    if m:
        return [tuple(float(x) for x in m.group(1).split())] * n
    m = re.match(r"internalField\s+nonuniform\s+List<symmTensor>\s*(\d+)\s*\(", b)
    if not m:
        raise ValueError(f"{path}: not a symmTensor internalField")
    trip = re.findall(r"\(([^()]*)\)", b[m.end():].split("\n)", 1)[0])
    return [tuple(float(x) for x in t.split()) for t in trip]


class Case:
    def __init__(self, root: Path):
        self.root = Path(root)
        self.log_text = (self.root / "log.phaseClotAxisymmetricFluid").read_text(errors="replace")
        cj = self.root / "child.json"
        self.spec = json.loads(cj.read_text()) if cj.is_file() else {}
        self.V = read_scalar(self.root / "0" / "Vc")
        n = len(self.V)
        cx, cy, cz = (read_scalar(self.root / "0" / f"Cc{a}", n) for a in "xyz")
        self.C = list(zip(cx, cy, cz))
        self.n = n
        self.times = sorted((float(p.name), p.name) for p in self.root.iterdir() if p.is_dir() and _is_time(p.name))
        self.phi0 = None
        pp = self.root / "constant" / "phaseClotProperties"
        if pp.is_file():
            m = re.search(r"^\s*skeletonVolumeFraction\s+(\S+?);", pp.read_text(), re.M)
            self.phi0 = float(m.group(1)) if m else None
        self.log = parse_log(self.log_text)
        self._cache: dict = {}

    def write_at(self, t: float):
        for tv, name in self.times:
            if abs(tv - t) <= MARK_TOL:
                return name
        return None

    def theta(self, name: str) -> list:
        d = self.root / name
        if (d / "thetaC").is_file() and (d / "thetaH").is_file():
            a, b = read_scalar(d / "thetaC", self.n), read_scalar(d / "thetaH", self.n)
            return [x + y for x, y in zip(a, b)]
        if (d / "q").is_file() and self.phi0 is not None:
            return [self.phi0 * (1.0 - x) for x in read_scalar(d / "q", self.n)]
        raise ValueError(f"{d}: neither thetaC + thetaH nor q (with phi0)")

    def q(self, name: str) -> list:
        d = self.root / name
        if (d / "q").is_file():
            return read_scalar(d / "q", self.n)
        if self.phi0:
            return [1.0 - x / self.phi0 for x in self.theta(name)]
        raise ValueError(f"{d}: no q")

    def obs(self, name: str) -> dict:
        """content, X, M (3x3 rows), |Vs|_w at one write."""
        if name in self._cache:
            return self._cache[name]
        th = self.theta(name)
        vs = read_vector(self.root / name / "Vs", self.n) if (self.root / name / "Vs").is_file() else None
        w = [a * v for a, v in zip(th, self.V)]
        c = sum(w)
        X = tuple(sum(wi * p[k] for wi, p in zip(w, self.C)) / c for k in range(3)) if c > 0 else None
        M = None
        if X is not None:
            M = [[sum(wi * (p[i] - X[i]) * (p[j] - X[j]) for wi, p in zip(w, self.C)) / c for j in range(3)] for i in range(3)]
        vn = math.sqrt(sum(wi * (u[0] ** 2 + u[1] ** 2 + u[2] ** 2) for wi, u in zip(w, vs))) if vs is not None else None
        o = {"content": c, "X": X, "M": M, "vsNormW": vn}
        self._cache[name] = o
        return o

    def resultant(self, name: str):
        """R = sum theta G dev(be) V (R1), or None when be or Gfield was not written."""
        d = self.root / name
        if not (d / "be").is_file() or not (d / "Gfield").is_file():
            return None
        th, G, be = self.theta(name), read_scalar(d / "Gfield", self.n), read_symm(d / "be", self.n)
        R = [0.0] * 6
        for t, g, b, v in zip(th, G, be, self.V):
            tr = (b[0] + b[3] + b[5]) / 3.0
            dv = (b[0] - tr, b[1], b[2], b[3] - tr, b[4], b[5] - tr)
            for k in range(6):
                R[k] += t * g * dv[k] * v
        return R


def _is_time(name: str) -> bool:
    try:
        float(name)
        return True
    except ValueError:
        return False


# ---- the log --------------------------------------------------------------------------------------------------------------
def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def parse_log(text: str) -> dict:
    rows = lambda p: [dict(re.findall(r"(\w+)=(\S+)", m)) for m in re.findall(rf"^{p} (.*)$", text, re.M)]
    cfg = re.search(r"^PHASE_CLOT_S261_CONFIG (.*)$", text, re.M)
    cfg = dict(re.findall(r"(\w+)=(\S+)", cfg.group(1))) if cfg else None
    content = []
    for m in re.findall(r"^PHASE_CLOT_S261_CONTENT (.*)$", text, re.M):
        kv = dict(re.findall(r"(\w+)=(\([^)]*\)|\S+)", m))
        content.append(kv)
    nan_lines = [l for l in text.splitlines() if l.startswith("PHASE_CLOT_") and re.search(r"=(-?nan|-?inf)\b", l, re.I)]
    restart = rows("PHASE_CLOT_S25_RESTART")
    return {"dt": rows("PHASE_CLOT_DT"), "config": cfg, "content": content, "f3": [_num(r.get("rMax")) for r in rows("PHASE_CLOT_S25_F3")],
            "minor": [_num(r.get("beMinMinor")) for r in rows("PHASE_CLOT_EULERIAN")],
            "vs": [(_num(r.get("maxVs")), _num(r.get("maxU"))) for r in rows("PHASE_CLOT_SKELETON_VELOCITY")],
            "bsd": rows("PHASE_CLOT_SKEL_BSD"), "nan_lines": nan_lines, "restart": restart}


def dt_steps(lg: dict) -> list:
    """[(t_end, dt)] of every logged step, in order."""
    out = []
    for r in lg["dt"]:
        t, d = _num(r.get("time")), _num(r.get("deltaT"))
        if t is not None and d is not None:
            out.append((t, d))
    return out


# ---- the ratio rule (R1) --------------------------------------------------------------------------------------------------
def in_band_share(s1: list, s2: list, a: float, b: float, exclude_to: float = -math.inf):
    """Share of [max(a, exclude_to), b] where dt_S2(t)/dt_S1(t) is in RATIO_BAND. s1, s2: [(t_end, dt)] in order; step k covers
    (t_end of step k-1, t_end of step k] (the first from t_end - dt), so rounding in t_end - dt leaves no gap. None when the window
    is empty or not covered by both runs."""
    lo = max(a, exclude_to)
    if not b > lo or not s1 or not s2:
        return None

    def grid(steps):
        ends = [steps[0][0] - steps[0][1]] + [t for t, _ in steps]
        return ends, [d for _, d in steps]
    g1, g2 = grid(s1), grid(s2)
    if min(g1[0][0], g2[0][0]) > lo + MARK_TOL or max(g1[0][0], g2[0][0]) > lo + MARK_TOL or g1[0][-1] < b - MARK_TOL or g2[0][-1] < b - MARK_TOL:
        return None
    pts = sorted({lo, b} | {t for t in g1[0] if lo < t < b} | {t for t in g2[0] if lo < t < b})

    def dt_at(g, t):
        ends, dts = g
        i = bisect.bisect_left(ends, t)          # ends[i-1] < t <= ends[i]
        i = min(max(i, 1), len(dts))
        return dts[i - 1]
    inb = 0.0
    for x, y in zip(pts, pts[1:]):
        mid = 0.5 * (x + y)
        if RATIO_BAND[0] <= dt_at(g2, mid) / dt_at(g1, mid) <= RATIO_BAND[1]:
            inb += y - x
    return inb / (b - lo)


def richardson(e):
    if e is None:
        return None
    return "PASS" if e <= PASS_LINE else ("INVESTIGATE" if e <= FAIL_LINE else "FAIL")


def gate_verdict(rows: list) -> str:
    v = [r["verdict"] for r in rows]
    if "FAIL" in v:
        return "FAIL"
    if "INVESTIGATE" in v:
        return "INVESTIGATE"
    if "PASS" in v:
        return "PASS"
    return "INCONCLUSIVE"


# ---- t_c, marks -----------------------------------------------------------------------------------------------------------
def contact_time(case: Case, apex, dist: float):
    near = [i for i, p in enumerate(case.C) if math.dist(p, apex) <= dist]
    if not near:
        return None
    for tv, name in case.times:
        try:
            q = case.q(name)
        except (ValueError, OSError):
            continue
        if any(q[i] <= 0.5 for i in near):
            return tv
    return None


def marks(card: dict, t_c, t_end: float) -> list:
    """[(t, group, window_start, exclude_steps_1_2)]."""
    ts = float(card["t_s"])
    out = [(ts + o, "start-up", ts, True) for o in OFFSETS]
    if t_c is not None:
        out += [(t_c + o, "contact", t_c, False) for o in OFFSETS]
    k = 1
    while ts + k * 1e-3 <= t_end + MARK_TOL:
        t = ts + k * 1e-3
        if t_c is not None and t > t_c:
            out.append((t, "1ms", t_c, False))
        else:
            out.append((t, "1ms", ts, True))
        k += 1
    return sorted(out)


# ---- the scorer -----------------------------------------------------------------------------------------------------------
def score(card: dict, s1: Case, s2: Case, s3: Case | None, rt_b: Path | None = None) -> dict:
    missing = [k for k in CARD_KEYS if k not in card]
    if missing:
        raise Refused(f"the card lacks {missing} (pre-registered before launch 2; section 5, R5, R6, R8)")
    res: dict = {"gates": {}, "reported": {}, "fails": [], "t_c": {}}
    apex, dist = tuple(card["apex"]), float(card["contact_distance"])
    for nm, c in (("S1", s1), ("S2", s2), ("S3", s3)):
        res["t_c"][nm] = contact_time(c, apex, dist) if c is not None else None
    t_c = res["t_c"]["S2"]
    st1, st2 = dt_steps(s1.log), dt_steps(s2.log)
    t_end = min(st1[-1][0] if st1 else 0.0, st2[-1][0] if st2 else 0.0)
    ts = float(card["t_s"])
    excl = st1[1][0] if len(st1) >= 2 else ts                 # S1's steps 1-2 by simulated time
    mk = marks(card, t_c, t_end)
    res["marks"] = [m[0] for m in mk]
    w0 = {nm: c.write_at(ts) for nm, c in (("S1", s1), ("S2", s2), ("S3", s3)) if c is not None}
    o0 = {nm: (c.obs(w0[nm]) if w0.get(nm) else None) for nm, c in (("S1", s1), ("S2", s2), ("S3", s3)) if c is not None}
    last2 = s2.times[-1][1] if s2.times else None
    e = None
    if o0.get("S2") and o0["S2"]["X"] and last2:
        Xe, X0 = s2.obs(last2)["X"], o0["S2"]["X"]
        dvec = [a - b for a, b in zip(Xe, X0)]
        nrm = math.sqrt(sum(x * x for x in dvec))
        e = [x / nrm for x in dvec] if nrm > 0 else None
    res["travel_axis_e"] = e
    hc = float(card["h_c"])
    p1, p2, c1 = [], [], []
    disc = {"P1": {"start-up": [], "contact": []}, "C1": {"start-up": [], "contact": []}}
    for t, group, wstart, ex in mk:
        n1, n2 = s1.write_at(t), s2.write_at(t)
        n3 = s3.write_at(t) if s3 is not None else None
        base = {"t": t, "group": group}
        share = in_band_share(st1, st2, wstart, t, excl if ex else -math.inf)
        base["in_band_share"] = share
        why = None
        if n1 is None or n2 is None:
            why = "no write of S1 and S2 at the mark (R2)"
        elif share is None or share < IN_BAND_SHARE:
            why = f"dt_S2/dt_S1 in-band share {share} < {IN_BAND_SHARE} over [{wstart}, {t}] (R1)"
        a = s1.obs(n1) if n1 else None
        b = s2.obs(n2) if n2 else None
        # P1 / P2
        for rows, kind in ((p1, "P1"), (p2, "P2")):
            row = dict(base)
            w = why
            if w is None and (t_c is not None and t >= t_c):
                w = "the lodged window (t >= t_c): d stops growing (R4)"
            if w is None and e is None:
                w = "no travel axis (S2 did not move)"
            d = None
            if w is None:
                d = sum((x - y) * k for x, y, k in zip(b["X"], o0["S2"]["X"], e))
                drift = max(abs(a["content"] / o0["S1"]["content"] - 1.0), abs(b["content"] / o0["S2"]["content"] - 1.0))
                if d < hc:
                    w = f"d {d:.4g} < h_c {hc:.4g}"
                elif drift > DRIFT_MAX:
                    w = f"content drift {drift:.3g} > {DRIFT_MAX}"
            if w is None:
                if kind == "P1":
                    E = 2.0 * abs(sum((x - y) * k for x, y, k in zip(a["X"], b["X"], e))) / d
                    E3 = (2.0 * abs(sum((x - y) * k for x, y, k in zip(s3.obs(n3)["X"], b["X"], e))) / d) if n3 else None
                else:
                    sig = lambda o: math.sqrt(max(0.0, sum(o["M"][i][j] * e[i] * e[j] for i in range(3) for j in range(3))))
                    E = 2.0 * abs(sig(a) - sig(b)) / d
                    E3 = (2.0 * abs(sig(s3.obs(n3)) - sig(b)) / d) if n3 else None
                row.update({"E": E, "d": d, "verdict": richardson(E), "E_S3_vs_S2": E3})
                if kind == "P1" and group in disc["P1"]:
                    disc["P1"][group].append(E3)
            else:
                row.update({"verdict": "NOT MEASURED", "why": w})
            rows.append(row)
        # C1
        if group in ("start-up", "contact"):
            row = dict(base)
            w = why
            if w is None and not (b["vsNormW"] and b["vsNormW"] > 0):
                w = "|Vs_S2|_w = 0"
            if w is None:
                E = 2.0 * abs(a["vsNormW"] - b["vsNormW"]) / b["vsNormW"]
                E3 = (2.0 * abs(s3.obs(n3)["vsNormW"] - b["vsNormW"]) / b["vsNormW"]) if n3 else None
                row.update({"E": E, "verdict": richardson(E), "E_S3_vs_S2": E3})
                disc["C1"][group].append(E3)
            else:
                row.update({"verdict": "NOT MEASURED", "why": w})
            c1.append(row)
    # C1 must bind in each transient window
    binds = {}
    for nm, (a, b) in (("start-up", (ts, ts + 1e-3)), ("contact", (t_c, t_c + 1e-3) if t_c is not None else (None, None))):
        if a is None:
            binds[nm] = None
            continue
        binds[nm] = sum(1 for r in s1.log["dt"] if r.get("binder") == "transient" and a < (_num(r.get("time")) or -1) <= b + MARK_TOL)
    res["C1_binds"] = binds
    for nm, k in binds.items():
        if k == 0:
            c1.append({"t": None, "group": nm, "verdict": "FAIL", "why": f"C1 bound 0 S1 steps in the {nm} window (inert)"})
    for name, rows in (("P1", p1), ("P2", p2), ("C1", c1)):
        res["gates"][name] = gate_verdict(rows)
        res[name] = rows
    # NOT DISCRIMINATING
    res["discrimination"] = {}
    for g in ("P1", "C1"):
        out = {}
        for grp in ("start-up", "contact"):
            if grp == "contact" and card.get("s3_fallback"):
                out[grp] = "UNTESTED (S3 fallback)"
                continue
            vals = [x for x in disc[g][grp] if x is not None]
            out[grp] = ("NOT MEASURED" if not vals else ("DISCRIMINATING" if max(vals) >= DISCRIMINATING else "NOT DISCRIMINATING"))
        res["discrimination"][g] = out
    # speed
    n_s1, pred = len(s1.log["dt"]), float(card["N_S1_pred"])
    res["speed"] = {"S1_steps": n_s1, "N_S1_pred": pred, "limit": SPEED_FACTOR * pred}
    res["gates"]["speed"] = "PASS" if n_s1 <= SPEED_FACTOR * pred else "FAIL"
    # per-child gates
    for nm, c in (("S1", s1), ("S2", s2), ("S3", s3)):
        if c is None:
            continue
        rep = s26_dt_replay(c.log, card["action_intervals"])
        res["gates"][f"S26-DT {nm}"] = rep["verdict"]
        res.setdefault("s26_dt", {})[nm] = rep
        res["gates"][f"S26-EL {nm}"] = s26_el(c)
        for g, v in standard(c.log).items():
            res["gates"][f"{g} {nm}"] = v
        if nm in ("S1", "S2"):
            res["gates"][f"INSTRUMENT {nm}"] = instrument(c)
    # REPORTED
    res["reported"]["R1"] = r1_report(s1, s2, mk)
    res["reported"]["R1_smoke_prediction"] = R1_SMOKE_PREDICTION
    res["reported"]["R1_note"] = ("the 5a-type travel drift (4-12.5% at 2 ms of continuous fast travel) is NOT TESTED by this smoke; "
                                  "the lodged decay is measured on near-lodged Y81 and SUSPECTED under bypass shear (R3)")
    res["reported"]["P2prime"] = p2prime(s1, s2, mk, t_c)
    res["reported"]["A2"] = "NOT FORMED by this scorer (the Taylor shift needs the mesh's face addressing; see its docstring)"
    res["reported"]["band_shares"], res["reported"]["saddle"] = saddle(s1.log, t_c, card)
    res["reported"]["explicitMag_over_GammaMax"] = {nm: bsd_ratio(c.log, [m[0] for m in mk]) for nm, c in (("S1", s1), ("S2", s2), ("S3", s3)) if c is not None}
    if rt_b is not None:
        res["reported"]["RT"] = rt_restart(Path(rt_b))
    res["verdict"] = "FAIL" if any(v == "FAIL" for v in res["gates"].values()) else "NO FAIL"
    res["fails"] = [k for k, v in res["gates"].items() if v == "FAIL"]
    res["verified"] = (res["verdict"] != "FAIL" and res["gates"]["P1"] != "INCONCLUSIVE" and res["gates"]["C1"] != "INCONCLUSIVE")
    return res


def s26_dt_replay(lg: dict, intervals: list) -> dict:
    margin = _num((lg["config"] or {}).get("strictBoundMargin")) or 1.0
    rows = lg["dt"]
    bad, n = [], 0
    for prev, r in zip(rows, rows[1:]):
        d, dp, t = _num(r.get("deltaT")), _num(prev.get("deltaT")), _num(r.get("time"))
        if None in (d, dp, t) or int(r.get("step", 0)) != int(prev.get("step", -1)) + 1:
            continue
        lims = []
        for k in APPLIED:
            v = _num(r.get(k))
            if v is not None and v < GREAT:
                lims.append(v / margin if k in STRICT else v)
        dt_pre = min([1.2 * dp] + lims)
        tp = _num(prev.get("time"))          # the step starts where the previous one ended (not t - deltaT: that is self-consistent)
        if tp is None:
            continue
        exp = dt_pre
        if intervals:
            ttna = min((math.floor(tp / I + 1e-6) + 1) * I - tp for I in intervals)
            ttna = max(0.0, ttna)
            ns = ttna / dt_pre
            k = int(ns + 0.99)
            exp = ttna / k if k > 0 else dt_pre
        n += 1
        if abs(d / exp - 1.0) > DT_REL:
            bad.append((r.get("step"), d, exp))
    return {"steps_replayed": n, "not_reproduced": len(bad), "first": bad[:5], "verdict": None if n == 0 else ("FAIL" if bad else "PASS")}


def s26_el(c: Case) -> str:
    if c.spec.get("s26_colab_check") == "restart_inject":
        return "judged by scripts/s26_do_nothing_check.py inject"
    f3 = [x for x in c.log["f3"] if x is not None]
    rate = [_num(r.get("elasticRateMax")) for r in c.log["dt"]]
    pos = any(x is not None and x > 0 for x in rate)
    if f3 and max(f3) > F3_R_MAX:
        return "NOT APPLICABLE (F3 saw r > 4)"
    return "FAIL" if pos else "PASS"


def standard(lg: dict) -> dict:
    f3 = [x for x in lg["f3"] if x is not None]
    mm = [x for x in lg["minor"] if x is not None]
    vu = [a / b for a, b in lg["vs"] if a is not None and b is not None and b > 0]
    return {"F3": None if not f3 else ("FAIL" if max(f3) > F3_R_MAX else "PASS"),
            "SPD": None if not mm else ("FAIL" if min(mm) <= 0 else "PASS"),
            "NaN": "FAIL" if lg["nan_lines"] else "PASS",
            "VS": None if not vu else ("FAIL" if max(vu) > VS_LIMIT else "PASS")}


def instrument(c: Case) -> str:
    if not c.log["content"]:
        return "NOT MEASURED (no PHASE_CLOT_S261_CONTENT line)"
    bad = 0
    seen = 0
    for kv in c.log["content"]:
        t = _num(kv.get("time"))
        name = c.write_at(t) if t is not None else None
        if name is None:
            continue
        o = c.obs(name)
        seen += 1
        cl, vl = _num(kv.get("content")), _num(kv.get("vsNormW"))
        rel = lambda a, b: abs(a - b) <= INSTRUMENT_REL * max(abs(a), abs(b), 1e-300)
        ok = cl is not None and rel(cl, o["content"]) and (vl is None or o["vsNormW"] is None or rel(vl, o["vsNormW"]))
        if ok and o["X"] is not None and kv.get("X", "none") != "none":
            X = [float(x) for x in kv["X"].strip("()").split()]
            scale = max(abs(x) for x in o["X"]) or 1.0
            ok = all(abs(a - b) <= INSTRUMENT_REL * scale for a, b in zip(X, o["X"]))
        bad += not ok
    if not seen:
        return "NOT MEASURED (no content line at a write)"
    return "FAIL" if bad else "PASS"


def r1_report(s1: Case, s2: Case, mk: list) -> list:
    out = []
    for t, group, _, _ in mk:
        n1, n2 = s1.write_at(t), s2.write_at(t)
        if not (n1 and n2):
            continue
        a, b = s1.resultant(n1), s2.resultant(n2)
        if a is None or b is None:
            continue
        nb = math.sqrt(sum(x * x for x in b))
        out.append({"t": t, "group": group, "R1": (2.0 * math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b))) / nb) if nb > 0 else None})
    return out


def _eig3(M):
    """eigenvalues of a symmetric 3x3, ascending (cyclic Jacobi)."""
    m = [row[:] for row in M]
    for _ in range(64):
        off = m[0][1] ** 2 + m[0][2] ** 2 + m[1][2] ** 2
        if off <= 1e-30 * (m[0][0] ** 2 + m[1][1] ** 2 + m[2][2] ** 2) or off == 0:
            break
        for p in range(2):
            for q in range(p + 1, 3):
                if m[p][q] == 0:
                    continue
                th = (m[q][q] - m[p][p]) / (2.0 * m[p][q])
                t = (1.0 if th >= 0 else -1.0) / (abs(th) + math.hypot(th, 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(3):
                    a, b = m[k][p], m[k][q]
                    m[k][p], m[k][q] = c * a - s * b, s * a + c * b
                for k in range(3):
                    a, b = m[p][k], m[q][k]
                    m[p][k], m[q][k] = c * a - s * b, s * a + c * b
    return sorted(m[i][i] for i in range(3))


def p2prime(s1: Case, s2: Case, mk: list, t_c) -> list:
    if t_c is None:
        return [{"verdict": "NOT MEASURED", "why": "no t_c"}]
    nc = s2.write_at(t_c)
    if nc is None:
        return [{"verdict": "NOT MEASURED", "why": "no S2 write at t_c"}]
    lc = _eig3(s2.obs(nc)["M"])
    out = []
    for t, group, _, _ in mk:
        if group != "contact":
            continue
        n1, n2 = s1.write_at(t), s2.write_at(t)
        if not (n1 and n2):
            out.append({"t": t, "verdict": "NOT MEASURED", "why": "no write"})
            continue
        l1, l2 = _eig3(s1.obs(n1)["M"]), _eig3(s2.obs(n2)["M"])
        row = {"t": t, "E": []}
        for i in range(3):
            den = abs(l2[i] - lc[i])
            row["E"].append(None if (lc[i] == 0 or den < P2P_FLOOR * abs(lc[i])) else 2.0 * abs(l1[i] - l2[i]) / den)
        out.append(row)
    return out


def saddle(lg: dict, t_c, card: dict):
    if t_c is None:
        return ({"why": "no t_c"}, {"verdict": "NOT MEASURED", "why": "no t_c"})
    win = [r for r in lg["dt"] if t_c < (_num(r.get("time")) or -1) <= t_c + 2e-3 + MARK_TOL]
    shares = {}
    for k in ("beAccShare0", "beAccShare1", "beAccShare2", "transportShare0", "transportShare1", "transportShare2", "traceShareW"):
        v = [_num(r.get(k)) for r in win if r.get(k) not in (None, "none")]
        v = [x for x in v if x is not None]
        shares[k] = {"mean": statistics.fmean(v), "max": max(v)} if v else None
    dts = [_num(r.get("deltaT")) for r in win]
    dts = [x for x in dts if x is not None]
    if not dts:
        return shares, {"verdict": "NOT MEASURED", "why": "no S1 step in [t_c, t_c + 2 ms]"}
    med = statistics.median(dts)
    hours = {f"{T}": T / med * float(card["seconds_per_step"]) / 3600.0 for T in card["saddle_T_s"]}
    worst = max(hours.values())
    v = "FEASIBLE" if worst <= SADDLE_FEASIBLE_H else ("INFEASIBLE" if worst > SADDLE_INFEASIBLE_H else "ALIREZA'S DECISION (100-240 h)")
    return shares, {"median_dt": med, "projected_hours": hours, "verdict": v}


def bsd_ratio(lg: dict, ts: list) -> list:
    pts = [(_num(r.get("time")), _num(r.get("explicitMag")), _num(r.get("GammaMax"))) for r in lg["bsd"]]
    pts = [p for p in pts if None not in p and p[2] != 0]
    out = []
    for t in ts:
        near = min(pts, key=lambda p: abs(p[0] - t)) if pts else None
        out.append({"t": t, "ratio": (near[1] / near[2]) if near else None})
    return out


def rt_restart(case: Path) -> dict:
    text = (case / "log.phaseClotAxisymmetricFluid").read_text(errors="replace")
    m = re.findall(r"^PHASE_CLOT_S25_RESTART (.*)$", text, re.M)
    kv = dict(re.findall(r"(\w+)=(\S+)", m[0])) if len(m) == 1 else {}
    r = _num(kv.get("s261TransientRate"))
    if kv.get("state") != "restored" or r is None:
        return {"verdict": "INCONCLUSIVE", "why": f"no restored s261TransientRate ({m!r})"}
    return {"restored_rate": r, "verdict": "NON-TRIVIAL (rate > 0)" if r > 0 else "INCONCLUSIVE (a zero-rate restore is a trivial test, R9)"}


# ---- self-test: the R1 host tests and a planted defect per gate -----------------------------------------------------------
def _foam(path: Path, cls: str, kind: str, vals: list):
    path.parent.mkdir(parents=True, exist_ok=True)
    if kind == "scalar":
        body = "\n".join(repr(float(v)) for v in vals)
    else:
        body = "\n".join("(" + " ".join(repr(float(x)) for x in v) + ")" for v in vals)
    path.write_text(f"FoamFile\n{{\n    format ascii;\n    class {cls};\n}}\n\ninternalField   nonuniform List<{kind}> \n{len(vals)}\n(\n{body}\n)\n;\n")


def _synthetic(root: Path, name: str, *, steps: list, X, V, sigma=6e-6, lag=0.0, vs_gain=1.0, binder_fn=None, apex_x=None,
               writes: list, rate_pos=False, content_line=True, nan=False, phi0=0.5, smear=1.0, y_off=0.0, drift=0.0, be_a=None):
    """A 1-D row of cells; theta a Gaussian blob of std sigma*smear centred at X(t) - lag(t); Vs = vs_gain V(t) where theta > 0.
    steps = [(t_end, dt)]; writes = the write times. The log prints every key the scorer reads, in the solver's format.
    y_off: every cell centre displaced by y_off along y (perpendicular to the travel); drift: theta x (1 + drift) at every write
    t > 0 (a content drift of exactly drift); be_a: be = (1 + be_a, 0, 0, 1, 0, 1) and Gfield 1e3 written (R1's inputs; dev(be)
    is proportional to be_a)."""
    case = root / name
    n, h = 400, 1e-6
    xs = [(i + 0.5) * h for i in range(n)]
    _foam(case / "0" / "Vc", "volScalarField", "scalar", [h * h * 1e-6] * n)
    _foam(case / "0" / "Ccx", "volScalarField", "scalar", xs)
    _foam(case / "0" / "Ccy", "volScalarField", "scalar", [y_off] * n)
    _foam(case / "0" / "Ccz", "volScalarField", "scalar", [0.0] * n)
    (case / "constant").mkdir(parents=True, exist_ok=True)
    (case / "constant" / "phaseClotProperties").write_text(f"skeletonVolumeFraction {phi0};\n")
    lines = ["PHASE_CLOT_S261_CONFIG beAccuracyEpsilon=0.01 transientEpsilon=0.005 transportEpsilon=0.01 strictBoundMargin=1.01\n"]
    for k, (t, d) in enumerate(steps, 1):
        b = binder_fn(k, t) if binder_fn else "max"
        lines.append(f"PHASE_CLOT_DT step={k} time={t!r} deltaT={d!r} dtFluidCo={GREAT!r} dtCarrier={GREAT!r} dtNetDiff={GREAT!r} "
                     f"dtMax={1.0!r} dtGrowth={1.0!r} binder={b} dtElastic={GREAT!r} elasticRateMax={(3.0 if rate_pos else 0.0)!r} "
                     f"dtBe={GREAT!r} dtBeAcc={GREAT!r} dtTransient={GREAT!r} dtTransport={GREAT!r} beAccShare0=0.1 beAccShare1=0.6 "
                     f"beAccShare2=0.3 transportShare0=0.0 transportShare1=0.5 transportShare2=0.5 traceShareW=0.001\n")
        lines.append(f"PHASE_CLOT_S25_F3 time={t!r} rMax=1.0\nPHASE_CLOT_EULERIAN time={t!r} beMinMinor=0.8\n"
                     f"PHASE_CLOT_SKELETON_VELOCITY time={t!r} maxVs={'nan' if (nan and k == 3) else '1.0'} maxU=1.0\n")
    for t in writes:
        tn = f"{t:.12g}"
        c0, s = X(t) - lag * (t / writes[-1] if writes[-1] > 0 else 0), sigma * smear
        amp = phi0 * ((1.0 + drift) if t > 0 else 1.0)
        th = [amp * math.exp(-((x - c0) ** 2) / (2 * s * s)) for x in xs]
        th = [v if v > 1e-12 else 0.0 for v in th]
        _foam(case / tn / "thetaC", "volScalarField", "scalar", th)
        _foam(case / tn / "thetaH", "volScalarField", "scalar", [0.0] * n)
        _foam(case / tn / "q", "volScalarField", "scalar", [1.0 - v / phi0 for v in th])
        _foam(case / tn / "Vs", "volVectorField", "vector", [((vs_gain * V(t)) if v > 0 else 0.0, 0.0, 0.0) for v in th])
        if be_a is not None:
            _foam(case / tn / "be", "volSymmTensorField", "symmTensor", [(1.0 + be_a, 0.0, 0.0, 1.0, 0.0, 1.0)] * n)
            _foam(case / tn / "Gfield", "volScalarField", "scalar", [1e3] * n)
        if content_line:
            w = [v * h * h * 1e-6 for v in th]
            cc = sum(w)
            Xc = sum(a * x for a, x in zip(w, xs)) / cc
            vn = math.sqrt(sum(a * (vs_gain * V(t)) ** 2 for a, v in zip(w, th) if v > 0))
            lines.append(f"PHASE_CLOT_S261_CONTENT step=0 time={t!r} content={cc!r} vsNormW={vn!r} X=({Xc!r} {y_off!r} 0) M=(0 0 0 0 0 0) "
                         f"lambda=(0 0 0) e1=(0 0 1) e2=(0 1 0) e3=(1 0 0)\n")
    (case / "log.phaseClotAxisymmetricFluid").write_text("".join(lines))
    (case / "child.json").write_text(json.dumps({"child_id": name}))
    return case


def _steps_from(dts: list, t0=0.0) -> list:
    out, t = [], t0
    for d in dts:
        t += d
        out.append((t, d))
    return out


def self_test() -> int:
    ok = True

    def expect(what, cond, got=None):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + what + ("" if cond else f"   got {got}"))
        ok &= bool(cond)

    # ---- the ratio rule, R1 host tests (pure step lists) ----
    # a from-rest pair at an exact ratio of 2: S1 dt1 = 6e-6, then C1-like dt = eps dt1, x1.2 growth to dtMax 5e-5; S2's first two
    # steps lie inside S1's first (dt/2 and a C1 step 2 (eps/4)(dt1/2), ratio < 0.005), then S2 halves every S1 step exactly
    d1 = [6e-6, 6e-8]
    while sum(d1) < 3e-3:
        d1.append(min(d1[-1] * 1.2, 5e-5))
    s1 = _steps_from(d1)
    tiny = 2 * 2.5e-3 * 3e-6
    d2 = [3e-6, tiny, 3e-6 - tiny] + [x for d in d1[1:] for x in (d / 2, d / 2)]
    s2 = _steps_from(d2)
    shares = [in_band_share(s1, s2, 0.0, m, s1[1][0]) for m in OFFSETS]
    expect("R1: a from-rest pair at exactly ratio 2 is in band on every start-up window (share >= 0.9)",
           all(x is not None and x >= IN_BAND_SHARE for x in shares), shares)
    shares_noexcl = [in_band_share(s1, s2, 0.0, m) for m in OFFSETS[:1]]
    expect("R1: without the steps 1-2 exclusion S2's from-rest steps fall outside the band at 0.05 ms", shares_noexcl[0] < 1.0, shares_noexcl)
    # a pair whose contact steps run at ratio 1: [t_c, t_c + 0.2 ms] at equal dt reads NOT MEASURED at the contact marks
    tc = 1.5e-3
    d2c = []
    for (te, d) in s1:
        d2c += [d] if te - d >= tc else [d / 2, d / 2]
    s2c = _steps_from(d2c)
    sc = [in_band_share(s1, s2c, tc, tc + o) for o in OFFSETS[:4]]
    expect("R1: contact steps at ratio 1 read out of band at every contact mark", all(x is not None and x < IN_BAND_SHARE for x in sc), sc)
    expect("R1: and the start-up marks of the same pair stay in band", in_band_share(s1, s2c, 0.0, 1e-3, s1[1][0]) >= IN_BAND_SHARE)
    sh0 = in_band_share(s1, s2c, 0.0, tc + 1e-4, s1[1][0])
    expect("R1: [0, t_c + 0.1 ms] would read in band (why the window is per mark, N1)", sh0 >= IN_BAND_SHARE, sh0)
    # ---- the full scorer on synthetic cases ----
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        # S2 the reference; S1 a run whose position lags S2 by 0.2% of d (PASS) -- the clot travels at V, stops at t_c = 1.5 ms
        V = lambda t: 3e-3 * (1 - math.exp(-t / 1e-4)) if t < 1.5e-3 else 0.0
        def X(t):
            tt = min(t, 1.5e-3)
            return 1e-4 + 3e-3 * (tt - 1e-4 * (1 - math.exp(-tt / 1e-4)))
        writes = sorted({round(k * 5e-5, 12) for k in range(0, 61)})
        S1steps = _steps_from([5e-5] * 60)
        S2steps = _steps_from([2.5e-5] * 120)
        bind = lambda k, t: "transient" if k in (2, 32) else "max"
        apex_x = X(1.0e-3) + 1.1774 * 6e-6 + 1.2e-5            # the q = 0.5 front at 1.0 ms, plus the contact distance
        card = {"t_s": 0.0, "h_c": 1e-6, "N_S1_pred": 60, "action_intervals": [5e-5], "apex": [apex_x, 0, 0],
                "contact_distance": 1.2e-5, "s3_fallback": False, "seconds_per_step": 10.0, "saddle_T_s": [0.15, 0.2]}
        mk = lambda nm, **kw: Case(_synthetic(root, nm, steps=kw.pop("steps", S1steps), X=X, V=V, writes=writes, binder_fn=kw.pop("binder_fn", bind), **kw))
        c2 = Case(_synthetic(root, "S2", steps=S2steps, X=X, V=V, writes=writes, binder_fn=bind))
        c1 = mk("S1", lag=1e-9)
        c3 = mk("S3", lag=6e-7, vs_gain=0.95)
        r = score(card, c1, c2, c3)
        expect("scorer: t_c is found from the q writes (S2)", r["t_c"]["S2"] is not None, r["t_c"])
        expect("scorer: P1 PASSes on a 1 nm lag", r["gates"]["P1"] == "PASS", (r["gates"], [x for x in r["P1"] if x["verdict"] != "NOT MEASURED"][:2]))
        expect("scorer: P2 and C1 PASS on the matched pair", r["gates"]["P2"] == "PASS" and r["gates"]["C1"] == "PASS", r["gates"])
        expect("scorer: P1 is NOT MEASURED in the lodged window (every mark >= t_c)",
               all(x["verdict"] == "NOT MEASURED" for x in r["P1"] if x["t"] >= r["t_c"]["S2"]), [x for x in r["P1"] if x["t"] >= r["t_c"]["S2"]][:1])
        expect("scorer: S3 (0.6 um lag, 5% slow) DISCRIMINATES on P1 and C1 at start-up",
               r["discrimination"]["P1"]["start-up"] == "DISCRIMINATING" and r["discrimination"]["C1"]["start-up"] == "DISCRIMINATING", r["discrimination"])
        expect("scorer: S26-DT replays the synthetic grid-aligned steps", r["gates"]["S26-DT S1"] == "PASS" and r["gates"]["S26-DT S2"] == "PASS", r.get("s26_dt"))
        expect("scorer: INSTRUMENT S1 PASSes (field reductions = the content lines)", r["gates"]["INSTRUMENT S1"] == "PASS", r["gates"])
        expect("scorer: speed PASSes at 60 of 1.5 x 60", r["gates"]["speed"] == "PASS")
        expect("scorer: the saddle line is formed", r["reported"]["saddle"].get("verdict") in ("FEASIBLE", "INFEASIBLE", "ALIREZA'S DECISION (100-240 h)"), r["reported"]["saddle"])
        # planted defects, each caught
        expect("planted: S1 lags 3% of d -> P1 FAIL", score(card, mk("S1lag", lag=1.2e-6), c2, c3)["gates"]["P1"] == "FAIL")
        expect("planted: S1 smeared x1.5 -> P2 FAIL", score(card, mk("S1smear", smear=1.5), c2, c3)["gates"]["P2"] == "FAIL")
        expect("planted: S1 |Vs| 3% low -> C1 FAIL", score(card, mk("S1slow", vs_gain=0.97), c2, c3)["gates"]["C1"] == "FAIL")
        rr = score(card, mk("S1inert", binder_fn=lambda k, t: "max"), c2, c3)
        expect("planted: C1 binds 0 steps -> C1 FAIL (inert)", rr["gates"]["C1"] == "FAIL" and rr["C1_binds"]["start-up"] == 0, rr["C1_binds"])
        # S33 F3: the transient steps trimmed at the end of the step. The S33 label (argmin, then trim=) counts them; the
        # pre-S33 label (writeAlign on a trimmed step) hides them and C1 reads inert.
        rt = score(card, mk("S1trim", binder_fn=lambda k, t: "transient trim=0.98" if k in (2, 32) else "max trim=0.98"), c2, c3)
        expect("S33: transient steps trimmed at the step's end still bind C1 (binder names the argmin, trim= after it)",
               rt["gates"]["C1"] == "PASS" and rt["C1_binds"]["start-up"] == 1, (rt["gates"]["C1"], rt["C1_binds"]))
        rw = score(card, mk("S1writeAlign", binder_fn=lambda k, t: "writeAlign"), c2, c3)
        expect("planted: the pre-S33 label (writeAlign on every trimmed step) -> C1 FAIL (inert)",
               rw["gates"]["C1"] == "FAIL" and rw["C1_binds"]["start-up"] == 0, rw["C1_binds"])
        expect("planted: 100 S1 steps against a prediction of 60 -> speed FAIL",
               score(card, mk("S1long", steps=_steps_from([3e-5] * 100)), c2, c3)["gates"]["speed"] == "FAIL")
        bad = list(S1steps)
        bad[10] = (bad[10][0], bad[10][1] * 1.02)
        rd = score(card, mk("S1stretch", steps=bad), c2, c3)
        expect("planted: one step stretched 2% -> S26-DT FAIL", rd["gates"]["S26-DT S1"] == "FAIL", rd["s26_dt"]["S1"])
        bad9 = list(S1steps)
        bad9[10] = (bad9[10][0], bad9[10][1] * (1 + 1e-9))
        rd9 = score(card, mk("S1stretch9", steps=bad9), c2, c3)
        expect("planted: one step off by 1e-9 relative -> S26-DT FAIL (the replay is exact to 1e-12)", rd9["gates"]["S26-DT S1"] == "FAIL", rd9["s26_dt"]["S1"])
        # R1 at the scorer level: S2 at ratio 2 until 1 ms, then at ratio 1 through contact -> the contact C1 marks are NOT MEASURED
        # (each over [t_c, mark]) while the start-up marks are MEASURED
        tc2 = r["t_c"]["S2"]
        ncut = int(round(tc2 / 2.5e-5))
        cut = _steps_from([2.5e-5] * ncut + [5e-5] * int(round((3e-3 - tc2) / 5e-5)))   # ratio 2 to t_c, ratio 1 after
        c2cut = Case(_synthetic(root, "S2cut", steps=cut, X=X, V=V, writes=writes, binder_fn=bind))
        rc = score(card, c1, c2cut, c3)
        cont = [x for x in rc["C1"] if x["group"] == "contact" and x["t"] is not None]
        su = [x for x in rc["C1"] if x["group"] == "start-up" and x["t"] is not None]
        expect("R1 scorer: contact marks at ratio 1 read NOT MEASURED; start-up marks MEASURED",
               cont and all(x["verdict"] == "NOT MEASURED" and "in-band" in x.get("why", "") for x in cont)
               and all(x["verdict"] != "NOT MEASURED" for x in su if x["t"] > 1e-4 + 1e-12), [(x["t"], x["verdict"], x.get("in_band_share")) for x in cont + su])
        # OpenFOAM's rule at fractional nSteps (Time.C L82-94, written out here independently of s26_dt_replay): dtMax a
        # 5.015th of the 5e-5 interval (N = label(5.015 + 0.99) = 6: lowered) and a 5.005th (N = 5: RAISED by 0.1%)
        for frac, strict in ((5.015, False), (5.005, False), (6.05, True)):
            m = 5e-5 / frac
            t, seq = 0.0, []
            for _ in range(40):
                T = (math.floor(t / 5e-5 + 1e-6) + 1) * 5e-5 - t
                N = int(T / m + 0.99)
                d = T / N if N > 0 else m
                t += d
                seq.append((t, d))
            cf = _synthetic(root, f"S1frac{frac}", steps=seq, X=X, V=V, writes=writes[:2], binder_fn=bind)
            txt = (cf / "log.phaseClotAxisymmetricFluid").read_text()
            # strict: the be bound binds, logged as the bound itself (1.01 m) and presented to the minimum as m (F4)
            txt = txt.replace(f"dtBe={GREAT!r} ", f"dtBe={1.01 * m!r} ") if strict else txt.replace("dtMax=1.0 ", f"dtMax={m!r} ")
            (cf / "log.phaseClotAxisymmetricFluid").write_text(txt)
            rep = s26_dt_replay(parse_log(txt), [5e-5])
            expect(f"S26-DT replay: OpenFOAM's 0.99 rule at nSteps {frac}{' (dtBe binding: dt_b/1.01)' if strict else ''} is reproduced on every step", rep["verdict"] == "PASS" and rep["steps_replayed"] == 39, rep)
        expect("planted: elasticRateMax > 0 with rMax <= 4 on an uninjected child -> S26-EL FAIL",
               score(card, mk("S1el", rate_pos=True), c2, c3)["gates"]["S26-EL S1"] == "FAIL")
        expect("planted: a nan in a PHASE_CLOT_ line -> NaN FAIL", score(card, mk("S1nan", nan=True), c2, c3)["gates"]["NaN S1"] == "FAIL")
        c1i = mk("S1inst")
        (c1i.root / "log.phaseClotAxisymmetricFluid").write_text(c1i.log_text.replace("content=", "content=1.5*", 1).replace("content=1.5*", "content=9e-99", 1))
        expect("planted: a content line that disagrees with the fields -> INSTRUMENT FAIL", score(card, Case(c1i.root), c2, c3)["gates"]["INSTRUMENT S1"] == "FAIL")
        # NOT MEASURED, INCONCLUSIVE, UNTESTED
        c2eq = Case(_synthetic(root, "S2eq", steps=S1steps, X=X, V=V, writes=writes, binder_fn=bind))
        ri = score(card, c1, c2eq, c3)
        expect("a pair at ratio 1 everywhere: P1 and C1 read INCONCLUSIVE (NOT MEASURED at every mark), not PASS",
               ri["gates"]["P1"] == "INCONCLUSIVE" and ri["gates"]["C1"] == "INCONCLUSIVE" and not ri["verified"], ri["gates"])
        rh = score(dict(card, h_c=1.0), c1, c2, c3)
        expect("d < h_c everywhere: P1 INCONCLUSIVE", rh["gates"]["P1"] == "INCONCLUSIVE", rh["gates"])
        c1off = Case(_synthetic(root, "S1off", steps=S1steps, X=X, V=V, writes=[w for w in writes if abs(w - 1e-4) > 1e-12], binder_fn=bind))
        ro = score(card, c1off, c2, c3)
        expect("a mark with no S1 write (0.1 ms) is NOT MEASURED (R2)",
               [x["verdict"] for x in ro["P1"] if abs(x["t"] - 1e-4) < 1e-12] == ["NOT MEASURED"], [x for x in ro["P1"] if abs(x["t"] - 1e-4) < 1e-12])
        rf = score(dict(card, s3_fallback=True), c1, c2, c3)
        expect("S3 fallback: the contact discrimination reads UNTESTED (S3 fallback)",
               rf["discrimination"]["P1"]["contact"] == "UNTESTED (S3 fallback)" and rf["discrimination"]["C1"]["contact"] == "UNTESTED (S3 fallback)", rf["discrimination"])
        c3same = mk("S3same", lag=1e-9)
        rn = score(card, c1, c2, c3same)
        expect("an S3 equal to S2: NOT DISCRIMINATING (not a pass)", rn["discrimination"]["P1"]["start-up"] == "NOT DISCRIMINATING", rn["discrimination"])
        try:
            score({k: v for k, v in card.items() if k != "N_S1_pred"}, c1, c2, c3)
            refused = False
        except Refused:
            refused = True
        expect("a card without N_S1_pred is REFUSED", refused)

        # ---- hand-computed values (solver-engineer 16; verification 15 item 3a: each plant its battery caught, and the two that
        # nothing caught, makes one of these FAIL). The synthetic blob is a Gaussian sampled at sigma/h = 6, so its discrete mean and
        # std equal the continuous X(t) - lag(t) and sigma to far below the tolerances used here.
        X0 = X(0.0)
        hand_d = lambda t: X(t) - X0                                    # S2's travel along e (lag 0, on the x axis)
        hand_lag = lambda L, t: L * t / writes[-1]                      # _synthetic's lag at a write
        m1 = [x for x in r["P1"] if x["verdict"] != "NOT MEASURED"]
        expect("hand P1: E = 2 lag(t)/d(t) at every measured mark (1 nm lag at the last write; 1e-6 relative)",
               m1 and all(abs(x["E"] / (2.0 * hand_lag(1e-9, x["t"]) / hand_d(x["t"])) - 1.0) <= 1e-6
                          and abs(x["d"] / hand_d(x["t"]) - 1.0) <= 1e-6 for x in m1),
               [(x["t"], x.get("E"), 2.0 * hand_lag(1e-9, x["t"]) / hand_d(x["t"]), x.get("d"), hand_d(x["t"])) for x in m1])
        ry = score(card, mk("S1perp", lag=1e-9, y_off=1e-7), c2, c3)
        my = [x for x in ry["P1"] if x["verdict"] != "NOT MEASURED"]
        expect("hand P1: S1 offset 0.1 um perpendicular to e: every P1 row (t, E, verdict) equals the unoffset S1's (only (X1 - X2).e enters)",
               len(my) == len(m1) and all(a["t"] == b["t"] and a["verdict"] == b["verdict"] and abs(a["E"] - b["E"]) <= 1e-12 * b["E"]
                                          for a, b in zip(my, m1)), [(a["t"], a["E"], b["E"]) for a, b in zip(my, m1)])
        dl = 1e-3
        rp = score(card, mk("S1sig", smear=1.0 + dl), c2, c3)
        mp = [x for x in rp["P2"] if x["verdict"] != "NOT MEASURED"]
        expect("hand P2: S1 sigma = 6 um x (1 + 1e-3): E = 2 (6 um x 1e-3)/d(t) at every measured mark (1e-5 relative)",
               mp and all(abs(x["E"] / (2.0 * 6e-6 * dl / hand_d(x["t"])) - 1.0) <= 1e-5 for x in mp),
               [(x["t"], x["E"], 2.0 * 6e-6 * dl / hand_d(x["t"])) for x in mp])
        # R1 is REPORTED, never gated (section 6; R3): an R1 of 1 changes no gate, the verdict, the fails or verified
        c2be = Case(_synthetic(root, "S2be", steps=S2steps, X=X, V=V, writes=writes, binder_fn=bind, be_a=0.1))
        rb0 = score(card, mk("S1be0", lag=1e-9, be_a=0.1), c2be, c3)
        rb1 = score(card, mk("S1be1", lag=1e-9, be_a=0.15), c2be, c3)
        r1v = [x["R1"] for x in rb1["reported"]["R1"]]
        expect("hand R1: dev(be) of S1 1.5 x S2's: the reported R1 = 2|0.15 - 0.1|/0.1 = 1 at every mark (1e-8)",
               r1v and all(v is not None and abs(v - 1.0) <= 1e-8 for v in r1v), r1v[:4])
        expect("R1 never enters a gate: R1 = 1 (50 x the FAIL line) leaves the gates, verdict, fails and verified equal to the matched pair's",
               rb1["gates"] == rb0["gates"] and rb1["verdict"] == rb0["verdict"] == "NO FAIL" and rb1["fails"] == rb0["fails"] == []
               and rb1["verified"] is True and rb0["verified"] is True,
               ({k: (rb0["gates"].get(k), rb1["gates"].get(k)) for k in set(rb0["gates"]) | set(rb1["gates"]) if rb0["gates"].get(k) != rb1["gates"].get(k)},
                rb0["verdict"], rb1["verdict"], rb0["fails"], rb1["fails"], rb0["verified"], rb1["verified"]))
        # the ratio band [0.45, 0.55] (section 5), at its edges, on pure step lists: S2 at a constant ratio r of S1's 5e-5
        u1 = _steps_from([5e-5] * 20)
        for rr_, inb in ((0.449, False), (0.451, True), (0.549, True), (0.551, False)):
            sh = in_band_share(u1, _steps_from([rr_ * 5e-5] * (int(1e-3 / (rr_ * 5e-5)) + 2)), 0.0, 1e-3)
            expect(f"R1 band: dt_S2/dt_S1 = {rr_} reads {'in' if inb else 'out of'} [0.45, 0.55]", sh is not None and abs(sh - (1.0 if inb else 0.0)) <= 1e-12, sh)
        # the Richardson lines (section 5: PASS <= 1.2e-2, INVESTIGATE (1.2e-2, 2e-2], FAIL > 2e-2), at their edges and on the scorer:
        # a 58 nm lag gives E = 2 L t/(3 ms d(t)) = 1.61e-2 at 0.5 ms and 1.43e-2 at 1 ms -> P1 INVESTIGATE
        expect("Richardson lines: 1.2e-2 PASS, 1.21e-2 and 2e-2 INVESTIGATE, 2.01e-2 FAIL",
               [richardson(x) for x in (1.2e-2, 1.21e-2, 2e-2, 2.01e-2)] == ["PASS", "INVESTIGATE", "INVESTIGATE", "FAIL"],
               [richardson(x) for x in (1.2e-2, 1.21e-2, 2e-2, 2.01e-2)])
        rv = score(card, mk("S1inv", lag=5.8e-8), c2, c3)
        mv = [x for x in rv["P1"] if x["verdict"] != "NOT MEASURED"]
        expect("hand P1: a 58 nm lag reads E in (1.2e-2, 2e-2] at every measured mark -> P1 INVESTIGATE",
               rv["gates"]["P1"] == "INVESTIGATE" and mv and all(PASS_LINE < 2.0 * hand_lag(5.8e-8, x["t"]) / hand_d(x["t"]) <= FAIL_LINE
                                                                  and x["verdict"] == "INVESTIGATE" for x in mv),
               (rv["gates"]["P1"], [(x["t"], x.get("E")) for x in mv]))
        # the in-band share >= 0.9 (R1): S2 at ratio 2 except one out-of-band segment from 0.4 ms; the 1 ms start-up mark's window is
        # [S1's step 2 end = 0.1 ms, 1 ms]: a 0.18 ms segment (ratio 0.9) is 20% of it (share 0.8, NOT MEASURED); a 0.072 ms segment
        # (ratio 0.36) is 8% (share 0.92, MEASURED)
        def s2_seg(a, ln, dt):
            d = [2.5e-5] * int(round(a / 2.5e-5)) + [dt] * int(round(ln / dt))
            return _steps_from(d + [2.5e-5] * int(math.ceil((3e-3 - a - ln) / 2.5e-5)))
        for nm, ln, dt, share_h, measured in (("S2out20", 1.8e-4, 4.5e-5, 0.8, False), ("S2out8", 7.2e-5, 1.8e-5, 0.92, True)):
            ro_ = score(card, c1, Case(_synthetic(root, nm, steps=s2_seg(4e-4, ln, dt), X=X, V=V, writes=writes, binder_fn=bind)), c3)
            row = [x for x in ro_["C1"] if x["group"] == "start-up" and x["t"] is not None and abs(x["t"] - 1e-3) < 1e-12]
            ok_ = (len(row) == 1 and row[0]["in_band_share"] is not None and abs(row[0]["in_band_share"] - share_h) <= 1e-9
                   and ((row[0]["verdict"] == "PASS") if measured else (row[0]["verdict"] == "NOT MEASURED" and "in-band" in row[0].get("why", ""))))
            expect(f"R1 share: a {round(100 * (1 - share_h))}%-out-of-band 1 ms window reads share {share_h} -> {'MEASURED (PASS)' if measured else 'NOT MEASURED'}",
                   ok_, [(x["t"], x["in_band_share"], x["verdict"], x.get("why")) for x in row])
        # the content drift gate (P1, P2: NOT MEASURED when the drift > 1e-6): S1's content x (1 + 2e-6) -> NOT MEASURED at every
        # mark the matched pair measured; x (1 + 5e-7) -> measured there
        for dr, measured in ((2e-6, False), (5e-7, True)):
            rd_ = score(card, mk(f"S1drift{dr}", lag=1e-9, drift=dr), c2, c3)
            at = {x["t"] for x in m1}
            rows_ = [x for x in rd_["P1"] + rd_["P2"] if x["t"] in at]
            ok_ = len(rows_) == 2 * len(m1) and all((x["verdict"] != "NOT MEASURED") if measured else
                                                    (x["verdict"] == "NOT MEASURED" and "content drift" in x.get("why", "")) for x in rows_)
            expect(f"drift: S1 content drift {dr} -> P1 and P2 {'measured' if measured else 'NOT MEASURED (content drift > 1e-6)'} at the matched pair's measured marks",
                   at and ok_, [(x["t"], x["verdict"], x.get("why")) for x in rows_])
        # R1's per-mark window after t_c: a 1 ms write after t_c uses [t_c, mark], never [0, mark]. S2 at ratio 2 except ratio 1 over
        # [t_c, t_c + 0.15 ms]: at the 2 ms mark [t_c, 2 ms] has share 1 - 0.15/(2 - t_c[ms]) < 0.9 (NOT MEASURED by the ratio rule),
        # while [0, 2 ms] would read 1 - 0.15/1.9 = 0.92 (MEASURED)
        mw = [m for m in marks(card, tc2, 3e-3) if m[1] == "1ms" and m[0] > tc2 + 1e-12]
        expect("marks(): every 1 ms write after t_c has window [t_c, mark] and no steps 1-2 exclusion",
               mw and all(m[2] == tc2 and m[3] is False for m in mw), mw)
        dw = [2.5e-5] * int(round(tc2 / 2.5e-5)) + [5e-5] * 3
        dw += [2.5e-5] * int(math.ceil((3e-3 - tc2 - 1.5e-4) / 2.5e-5))
        c2w = Case(_synthetic(root, "S2win", steps=_steps_from(dw), X=X, V=V, writes=writes, binder_fn=bind))
        rw = score(card, c1, c2w, c3)
        w2 = [x for x in rw["P1"] if x["group"] == "1ms" and abs(x["t"] - 2e-3) < 1e-12]
        hw = 1.0 - 1.5e-4 / (2e-3 - tc2)
        st1_ = dt_steps(c1.log)
        sh0w = in_band_share(st1_, dt_steps(c2w.log), 0.0, 2e-3, st1_[1][0])
        expect(f"R1 window: the 1 ms write at 2 ms (after t_c = {tc2:.4g}) reads share {hw:.4f} over [t_c, mark] -> NOT MEASURED by the ratio "
               f"rule; [0, mark] would read {sh0w if sh0w is None else round(sh0w, 4)} (MEASURED)",
               len(w2) == 1 and w2[0]["in_band_share"] is not None and abs(w2[0]["in_band_share"] - hw) <= 1e-9 and hw < IN_BAND_SHARE
               and "in-band" in w2[0].get("why", "") and sh0w is not None and sh0w >= IN_BAND_SHARE,
               [(x["t"], x["in_band_share"], x.get("why")) for x in w2])
        # the steps 1-2 exclusion at the scorer: a from-rest pair whose S1 steps 1-2 ([0, 20.2 us]: deltaT0 2e-5, then C1's 1e-2
        # deltaT0) are out of band (S2 one step across both, ratio 1.01 then 101), then S2 halves every S1 step. The 0.05 and 0.1 ms
        # start-up marks are MEASURED only through the exclusion: without it the shares are 1 - 20.2/50 = 0.596 and 1 - 20.2/100 = 0.798
        fr1 = [2e-5, 2e-7]
        while sum(fr1) < 3e-3:
            fr1.append(min(fr1[-1] * 1.2, 5e-5))
        S1fr = _steps_from(fr1)
        S2fr = _steps_from([fr1[0] + fr1[1]] + [x for d in fr1[2:] for x in (d / 2, d / 2)])
        rfr = score(card, mk("S1fr", lag=1e-9, steps=S1fr), Case(_synthetic(root, "S2fr", steps=S2fr, X=X, V=V, writes=writes, binder_fn=bind)), c3)
        sfr = [x for x in rfr["C1"] if x["group"] == "start-up" and x["t"] is not None and x["t"] <= 1e-4 + 1e-12]
        nofr = [in_band_share(S1fr, S2fr, 0.0, m) for m in (5e-5, 1e-4)]
        expect("R1 exclusion: from rest with S1's steps 1-2 out of band, the 0.05 and 0.1 ms start-up marks read share 1 and C1 MEASURED (PASS)",
               len(sfr) == 2 and all(x["verdict"] == "PASS" and abs(x["in_band_share"] - 1.0) <= 1e-9 for x in sfr),
               [(x["t"], x["in_band_share"], x["verdict"], x.get("why")) for x in sfr])
        expect("R1 exclusion: the same windows without it read 0.596 and 0.798 (< 0.9: the exclusion is what measures them)",
               all(s is not None for s in nofr) and abs(nofr[0] - (1 - 2.02e-5 / 5e-5)) <= 1e-9 and abs(nofr[1] - (1 - 2.02e-5 / 1e-4)) <= 1e-9, nofr)
    print("S261 SMOKE COMPARE SELF-TEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--card")
    ap.add_argument("--s1")
    ap.add_argument("--s2")
    ap.add_argument("--s3")
    ap.add_argument("--rt-b")
    ap.add_argument("--json")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not (a.card and a.s1 and a.s2 and a.s3):
        ap.print_usage()
        return 2
    try:
        card = json.loads(Path(a.card).read_text())
        res = score(card, Case(Path(a.s1)), Case(Path(a.s2)), Case(Path(a.s3)), a.rt_b)
    except Refused as e:
        print(f"s261_smoke_compare: REFUSED: {e}")
        return 2
    except (OSError, ValueError) as e:
        print(f"s261_smoke_compare: input unreadable: {e}")
        return 2
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1, default=str) + "\n")
    print(f"BATCH 85: {res['verdict']}; verified: {res['verified']}")
    for k, v in res["gates"].items():
        print(f"  {k}: {v}")
    print(f"  discrimination: {res['discrimination']}")
    print(f"  saddle: {res['reported']['saddle']}")
    return 1 if res["verdict"] == "FAIL" else 0


if __name__ == "__main__":
    sys.exit(main())
