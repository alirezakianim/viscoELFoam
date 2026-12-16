#!/usr/bin/env python3
"""OI-160 h/2h: the build checks and the gate readers of design research/designs/2026-12-11-case-oi160-h-2h.md Rev 3 (R3.6; G0 = option (c) by DECISIONS D2 of docket
research/investigations/20261211-1750-case-oi160-h-2h/). Standard library only (the replicas' .npy are read by _npy); g-kern compiles the solver's own header-only law kernel.

    oi160_read.py twins                         every 2h clot child equals its h twin in every key but create_cases.OI160_TWIN_FREE (controls)
    oi160_read.py pool                          refuses a pooled score while any oi160_pool slot is null (design R3.2: refused until filled)
    oi160_read.py dt-table <E log> <table>      the 2H_DT table re-derived from E's PHASE_CLOT_DT lines, byte for byte
    oi160_read.py g1 [<h child> <2h child>]     drawn clot content sum((1-c)/2 A) on the 2h replica within 1 % of h's (default W86_M22_E / W86_M22_2H)
    oi160_read.py g-bin <pin64> <run dir>...    environment.json (root and artifacts/main_case_v1) cluster.solver_so_sha256 == pin on every run
    oi160_read.py g-flow <h gate case> <2h gate case>   window means over the final 0.5 t_tr: |p ratio-1| <= 1e-2, |q ratio-1| <= 2e-4, |s1 2h - s1 h| <= 2e-3, s1 > 0.5
    oi160_read.py g-act-p <2H log> <2H_P log>   2H_P step-1 deltaT == 1e-7 (rel 1e-12) and != 2H's
    oi160_read.py g-act-dt <source log> <2H_DT log>   |dt/dt_src - 1| <= 1e-6 on >= 95 % of steps, step count within +-1 % of the source's
    oi160_read.py g-dg <log>...                 maxDg = 0 (DgCore, DgShell) and nOnset = 0 on every PHASE_CLOT_DAMAGE_DRIVER line
    oi160_read.py g-kern <log> <child id>       the child's law (controls skeleton_law_coeffs, lc = network_critical_stretch) reproduces the log's PHASE_CLOT_S44 sc, wT (rel 1e-7)
    oi160_read.py g-het <lnR:sigma>...          Cochran Q = sum w (ln R_k - ln R)^2 <= chi2(k-1, 0.99)
    oi160_read.py g0z <json>                    {"count": [a, b], "A_lo": [..], "A_hi": [..], "E_total": [a, b, cv], "E_first": [a, b, cv]}: counts/A within 5 %, e-sums within 3 sqrt2 cv
    oi160_read.py self-test                     every gate PASSES on real data where it exists and each negative FAILS
EXIT: 0 PASS; 3 FAIL or refused (the gate's own message); 2 bad usage or a missing input.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import math
import re
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

WS = Path(__file__).resolve().parents[1]
CASE = WS / "cases" / "AM2020_planar_mural_detachment"
CONTROLS = CASE / "constant" / "mainCaseControls.json"
SOLVER = WS / "user-applications" / "phaseClotAxisymmetricFluid"
SO_PIN = "c106f2536c3de3d310014915bd2a950f56fba3659be15174293df579eda3acff"   # W86_M22_E's environment.json (both copies); design R3.6 G-bin "c106f2536c3d..."
E_RUN = Path("/Volumes/phaseclot-results/runs/20261211-142224-am2020-main-case-W86_M22_E")
E_LOG = E_RUN / "case-after-run-AM2020_planar_mural_detachment/runs/W86_M22_E/log.phaseClotAxisymmetricFluid"
H_GATE = WS / "preflight/20261112-121136-am2020-main-case"      # MCA_GATE (h): its tarball holds runs/MCA_GATE/postProcessing
# thresholds, each with its source
FLOW = {"p_rel": 1e-2, "q_rel": 2e-4, "s1_abs": 2e-3, "window_t_tr": 0.5}     # design R2.5 G-flow (numerics 03 1e)
ACT_P_DT, ACT_P_REL = 1e-7, 1e-12                                                 # design R2.1.3 G-act
ACT_DT_REL, ACT_DT_SHARE, ACT_DT_STEPS = 1e-6, 0.95, 0.01                         # design R2.1.3 / R3.6 G-act (E 4146 +-1 % = 4105-4187)
KERN_REL = 1e-7                                                                   # design R3.6 G-kern
G0_COUNT_REL, G0_Z = 0.05, 3.0                                                    # design R3.6 G0(c), DECISIONS D2
G1_REL = 0.01                                                                     # design R2.5 G1
CHI2_99 = {1: 6.635, 2: 9.21, 3: 11.34, 4: 13.28}                                 # chi2(k-1, 0.99), k = 2..5 (design R3.6 prints 9.21 at k=3, 11.34 at k=4)


class Fail(Exception):
    """a gate that FAILS or a read that is refused (exit 3)"""


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _cc():
    sys.path.insert(0, str(CASE / "scripts"))
    sys.path.insert(0, str(CASE / "scripts" / "y_gate"))
    return _load("create_cases_oi160", CASE / "scripts" / "create_cases.py")


def _controls(text: str | None = None) -> dict:
    return json.loads(text if text is not None else CONTROLS.read_text())


def _kids(c: dict) -> dict:
    return {k["child_id"]: k for k in c["children"]}


# ---- controls checks -------------------------------------------------------------------------------------------------------------------------------------------
def twins(c: dict, free: set) -> list:
    """[(2h child, its twin)] after the key-by-key equality; Fail on the first difference"""
    by = _kids(c)
    out = []
    for k in c["children"]:
        if k["series"] in ("y_mca_2h",) and k.get("mm_role") == "lt" and "restart_kind" not in k:      # S50: a restart child (tear_layer) carries its source's keys, held equal by create_cases.tear_layer_restart_refusal
            t = by.get(k.get("twin_of_child"))
            if t is None:
                raise Fail(f"{k['child_id']}: twin {k.get('twin_of_child')!r} is not a child")
            diff = sorted(x for x in set(k) | set(t) if not x.startswith("_") and x not in free and k.get(x) != t.get(x))
            if diff:
                raise Fail(f"{k['child_id']} differs from its h twin {t['child_id']} in {diff}")
            out.append((k["child_id"], t["child_id"]))
    if not out:
        raise Fail("no 2h clot child found (empty is not a pass)")
    return out


def pool(c: dict) -> dict:
    p = {k: v for k, v in c["series"]["y_mca_2h"]["oi160_pool"].items() if not k.startswith("_")}
    null = sorted(k for k, v in p.items() if v is None)
    if null:
        raise Fail(f"pooled score refused: slots {null} are null (design R3.2: filled after BATCH 111 returns, by S_k = n_k / cv_k^2)")
    return p


def dt_rows(log_text: str) -> list:
    rows = []
    for s in log_text.splitlines():
        if s.startswith("PHASE_CLOT_DT "):
            kv = dict(re.findall(r"(\w+)=(\S+)", s))
            rows.append((int(kv["step"]), float(kv["time"]), float(kv["deltaT"])))
    if not rows:
        raise Fail("no PHASE_CLOT_DT line")
    return rows


def dt_table_text(log_text: str) -> str:
    rows = dt_rows(log_text)
    if [r[0] for r in rows] != list(range(1, len(rows) + 1)):
        raise Fail("PHASE_CLOT_DT steps are not 1..N (a resumed or merged log)")
    ts = [t - d for _s, t, d in rows]
    if any(b <= a for a, b in zip(ts, ts[1:])):
        raise Fail("t_start is not strictly increasing")
    hdr = ("// OI-160 W86_M22_2H_DT (design 2026-12-11-case-oi160-h-2h.md R2.1, R3.4): (t_start dt) per step of W86_M22_E, run 20261211-142224 (Sapelo2 job 50973502),\n"
           "// from its 4146 PHASE_CLOT_DT lines: t_start = time - deltaT ('time' is the step's end, numerics 03 2c), dt = deltaT; written by scripts/oi160_read.py dt-table.\n")
    return hdr + "(\n" + "".join("    (%.17g %.17g)\n" % (a, r[2]) for a, r in zip(ts, rows)) + ")\n"


# ---- G1: drawn content on the replicas --------------------------------------------------------------------------------------------------------------------------
def _npy(path: Path) -> tuple:
    """(shape, flat float64 list) of a little-endian float64 C-order .npy v1/v2 (np.save of the replicas)"""
    b = path.read_bytes()
    if b[:6] != b"\x93NUMPY":
        raise Fail(f"{path.name}: not an .npy file")
    major = b[6]
    hl, off = (struct.unpack("<H", b[8:10])[0], 10) if major == 1 else (struct.unpack("<I", b[8:12])[0], 12)
    h = ast.literal_eval(b[off:off + hl].decode("latin1"))
    if h["descr"] != "<f8" or h["fortran_order"]:
        raise Fail(f"{path.name}: {h} is not little-endian float64 C order")
    n = 1
    for d in h["shape"]:
        n *= d
    return h["shape"], list(struct.unpack(f"<{n}d", b[off + hl:off + hl + 8 * n]))


def content(series: dict, child: dict) -> dict:
    """sum over the replica's cells of (1 - c)/2 x cell area (the depth is common), c = y_plug.c_field_stadium of the child's merged stadium, as create_cases draws it"""
    sys.path.insert(0, str(CASE / "scripts" / "y_gate"))
    import y_plug
    m = series["y_gate"]["mesh"]
    (np_, _d), pts = _npy(CASE / m["points_ref"])
    (nq, k), quads = _npy(CASE / m["quads_ref"])
    (nc, _d2), cen = _npy(CASE / m["cells_ref"])
    if nq != nc or k != 4:
        raise Fail(f"replica quads {nq}x{k} vs centres {nc}")
    P = [(pts[2 * i], pts[2 * i + 1]) for i in range(np_)]
    area = []
    for q in range(nq):
        v = [P[int(quads[4 * q + j])] for j in range(4)]
        area.append(0.5 * abs(sum(v[j][0] * v[(j + 1) % 4][1] - v[(j + 1) % 4][0] * v[j][1] for j in range(4))))
    p = {kk: vv for kk, vv in series["clot_override"].items() if kk in y_plug.STADIUM_KEYS}
    p.update({kk: vv for kk, vv in child.get("clot_override", {}).items() if kk in y_plug.STADIUM_KEYS})
    D0, eps = series["y_gate"]["geometry_sim"]["D0_m"], series["geometry_override"]["interface_width_m"]
    anchors = y_plug.dict_anchors((CASE / m["blockMeshDict"]).read_text())
    c = y_plug.c_field_stadium([(cen[2 * i], cen[2 * i + 1]) for i in range(nc)], p, D0, eps, anchors)
    return {"content_m2": sum((1 - ci) / 2 * a for ci, a in zip(c, area)), "cells": nc, "area_m2": sum(area), "clot_cells": sum(1 for ci in c if ci < 0)}


def g1(c: dict, h_id: str = "W86_M22_E", t_id: str = "W86_M22_2H") -> dict:
    by = _kids(c)
    h = content(c["series"][by[h_id]["series"]], by[h_id])
    t = content(c["series"][by[t_id]["series"]], by[t_id])
    gap = t["content_m2"] / h["content_m2"] - 1
    r = {"h": h, "2h": t, "gap": gap}
    if not abs(gap) <= G1_REL:
        raise Fail(f"G1: drawn content 2h/h - 1 = {gap:+.3e}, outside +-{G1_REL} ({r})")
    return r


# ---- run readers ------------------------------------------------------------------------------------------------------------------------------------------------
def g_bin(pin: str, runs: list) -> list:
    out = []
    for r in runs:
        got = set()
        for p in (Path(r) / "environment.json", Path(r) / "artifacts" / "main_case_v1" / "environment.json"):
            if not p.is_file():
                raise Fail(f"G-bin: {p} is absent")
            v = json.loads(p.read_text()).get("cluster", {}).get("solver_so_sha256")
            if not isinstance(v, str) or not re.fullmatch(r"[0-9a-f]{64}", v):
                raise Fail(f"G-bin: {p} has no cluster.solver_so_sha256")
            got.add(v)
        if len(got) != 1:
            raise Fail(f"G-bin: {r}: the two environment.json copies disagree {sorted(got)}")
        v = got.pop()
        if v != pin:
            raise Fail(f"G-bin: {r}: solver_so_sha256 {v[:12]}... != pin {pin[:12]}...")
        out.append((str(r), v))
    return out


def _window_means(case: Path) -> dict:
    sys.path.insert(0, str(CASE / "scripts" / "y_gate"))
    import y_mm_gates as G
    s = G.read_gate_series(case)
    rows = G.join(s, ("q_in", "q_d1", "p_in"))
    if not rows:
        raise Fail(f"G-flow: {case}: no common rows")
    t_end = rows[-1][0]
    w = [r for r in rows if r[0] >= t_end - FLOW["window_t_tr"] * G.PINS["t_tr_sim_s"]]
    n = len(w)
    return {"t_end": t_end, "rows": n, "q_in": sum(r[1] for r in w) / n, "s1": sum(abs(r[2] / r[1]) for r in w) / n, "p_in": sum(r[3] for r in w) / n}


def g_flow(h_case: Path, t_case: Path) -> dict:
    h, t = _window_means(h_case), _window_means(t_case)
    pr, qr, ds = t["p_in"] / h["p_in"] - 1, t["q_in"] / h["q_in"] - 1, t["s1"] - h["s1"]
    r = {"h": h, "2h": t, "p_rel": pr, "q_rel": qr, "s1_diff": ds}
    bad = [x for x, ok in (("p", abs(pr) <= FLOW["p_rel"]), ("q", abs(qr) <= FLOW["q_rel"]), ("s1", abs(ds) <= FLOW["s1_abs"]), ("s1>0.5", t["s1"] > 0.5)) if not ok]
    if bad:
        raise Fail(f"G-flow FAILS on {bad}: {r}")
    return r


def g_act_p(free_log: str, p_log: str) -> dict:
    a, b = dt_rows(free_log)[0], dt_rows(p_log)[0]
    if a[0] != 1 or b[0] != 1:
        raise Fail("G-act: the first PHASE_CLOT_DT line is not step 1")
    if not abs(b[2] / ACT_P_DT - 1) <= ACT_P_REL:
        raise Fail(f"G-act: 2H_P step-1 deltaT {b[2]!r} != {ACT_P_DT} (rel {ACT_P_REL}): the cap did not bind or the object did not load")
    if a[2] == b[2]:
        raise Fail(f"G-act: 2H_P step-1 deltaT equals 2H's ({a[2]!r})")
    return {"dt1_free": a[2], "dt1_P": b[2]}


def g_act_dt(src_log: str, arm_log: str) -> dict:
    s, a = dt_rows(src_log), dt_rows(arm_log)
    n = min(len(s), len(a))
    ok = sum(1 for i in range(n) if abs(a[i][2] / s[i][2] - 1) <= ACT_DT_REL)
    share = ok / len(s)
    r = {"steps_src": len(s), "steps_arm": len(a), "matched": ok, "share": share}
    if share < ACT_DT_SHARE or abs(len(a) / len(s) - 1) > ACT_DT_STEPS:
        raise Fail(f"G-act (dt arm): {r}: needs >= {ACT_DT_SHARE:.0%} matched and steps within +-{ACT_DT_STEPS:.0%}")
    return r


def g_dg(log_text: str) -> dict:
    n = 0
    for s in log_text.splitlines():
        if s.startswith("PHASE_CLOT_DAMAGE_DRIVER "):
            kv = dict(re.findall(r"(\w+)=(\S+)", s))
            n += 1
            if float(kv["DgCore"]) != 0 or float(kv["DgShell"]) != 0 or int(kv["nOnset"]) != 0:
                raise Fail(f"G-Dg: line {n} at time {kv['time']}: DgCore {kv['DgCore']} DgShell {kv['DgShell']} nOnset {kv['nOnset']} (INCONCLUSIVE)")
    if n == 0:
        raise Fail("G-Dg: no PHASE_CLOT_DAMAGE_DRIVER line (empty is not a pass)")
    return {"lines": n}


KERNEL_C = r"""#include "skeletonLawKernel.H"
#include <cstdio>
using namespace skeletonLawKernel;
int main() { const Coeffs c = {%s}; const Law L = makeLaw(c); const double lc = %.17g;
  std::printf("%%.17g %%.17g\n", tensileCriticalStress(true, L, lc), energy1(L, lc)); }
"""


def kernel(child: dict, lc: float | None = None) -> tuple:
    """(sc, wT) of the solver's own law kernel (skeletonLawKernel.H, as research/investigations/20261211-1735-oi160-carried-damage/probes/r5_wuni.C) with the child's coefficients"""
    k = child["skeleton_law_coeffs"]
    co = [k[x] for x in ("E1_pa", "E2_pa", "D1", "D2", "kappa", "E2t_pa", "D1t", "D2t")]
    lc = child["network_critical_stretch"] if lc is None else lc
    with tempfile.TemporaryDirectory() as d:
        src = Path(d) / "k.C"
        src.write_text(KERNEL_C % (", ".join("%.17g" % v for v in co), lc))
        subprocess.run(["c++", "-std=c++17", "-O2", f"-I{SOLVER}", str(src), "-o", str(Path(d) / "k")], check=True, capture_output=True)
        sc, wT = (float(x) for x in subprocess.run([str(Path(d) / "k")], check=True, capture_output=True, text=True).stdout.split())
    return sc, wT


def g_kern(log_text: str, child: dict, lc: float | None = None) -> dict:
    m = re.search(r"^PHASE_CLOT_S44 .*$", log_text, re.M)
    if not m:
        raise Fail("G-kern: no PHASE_CLOT_S44 line")
    kv = dict(re.findall(r"(\w+)=(\S+)", m.group(0)))
    sc, wT = kernel(child, lc)
    r = {"sc": sc, "wT": wT, "log_sc": float(kv["sc"]), "log_wT": float(kv["wT"]), "lc": child["network_critical_stretch"] if lc is None else lc}
    if abs(sc / r["log_sc"] - 1) > KERN_REL or abs(wT / r["log_wT"] - 1) > KERN_REL:
        raise Fail(f"G-kern: the kernel does not reproduce the S44 line: {r}")
    return r


def g_het(pairs: list) -> dict:
    """pairs [(ln R_k, sigma_k)] -> Q and the pooled ln R (inverse-variance; design R3.3)"""
    if len(pairs) < 2:
        raise Fail("G-het needs k >= 2 clots")
    w = [1 / s ** 2 for _l, s in pairs]
    lnR = sum(wi * l for wi, (l, _s) in zip(w, pairs)) / sum(w)
    Q = sum(wi * (l - lnR) ** 2 for wi, (l, _s) in zip(w, pairs))
    r = {"k": len(pairs), "Q": Q, "limit": CHI2_99[len(pairs) - 1], "lnR": lnR, "sigma": 1 / math.sqrt(sum(w))}
    if Q > r["limit"]:
        raise Fail(f"G-het: Q {Q:.3f} > chi2(k-1, 0.99) {r['limit']}: the clots disagree, no pooled verdict")
    return r


def g0z(d: dict) -> dict:
    out = {}
    for k in ("count", "A_lo", "A_hi"):
        a, b = d[k][:2]
        out[k] = abs(a / b - 1)
        if out[k] > G0_COUNT_REL:
            raise Fail(f"G0(c): {k} gap {out[k]:.4f} > {G0_COUNT_REL} (STOP)")
    for k in ("E_total", "E_first"):
        a, b, cv = d[k]
        lim = G0_Z * math.sqrt(2) * cv
        out[k] = (abs(a / b - 1), lim)
        if out[k][0] > lim:
            raise Fail(f"G0(c): {k} gap {out[k][0]:.4f} > 3 sqrt2 x CV_cl {cv} = {lim:.4f} (STOP)")
    return out


# ---- self-test: each gate on real data where it exists, and each negative seen to FAIL ---------------------------------------------------------------------------
def self_test() -> int:
    bad = []

    def must(label, fn, fail):
        try:
            r = fn()
        except Fail as e:
            ok = fail
            print(f"{'ok' if ok else 'WRONG'}: {label}: FAIL {str(e)[:150]}")
        else:
            ok = not fail
            print(f"{'ok' if ok else 'WRONG'}: {label}: PASS {str(r)[:150]}")
        if not ok:
            bad.append(label)

    cc = _cc()
    c = _controls()
    by = _kids(c)
    free = set(cc.OI160_TWIN_FREE)
    must("twins on the live controls", lambda: twins(c, free), False)
    c2 = _controls(); _kids(c2)["W86_M22_2H"]["network_critical_stretch"] = 1.9
    must("NEG twins: W86_M22_2H at lc 1.9 (E 1.8)", lambda: twins(c2, free), True)
    must("pool on the live controls (slots 2-4 null): refused until filled", lambda: pool(c), True)
    c3 = _controls(); c3["series"]["y_mca_2h"]["oi160_pool"].update(slot_2="W86_BM_E", slot_3="W86_BM21_E", slot_4="S5_2_E")
    must("pool with every slot filled", lambda: pool(c3), False)
    elog = E_LOG.read_text(errors="replace") if E_LOG.is_file() else None
    tbl = CASE / by["W86_M22_2H_DT"]["fluid_max_delta_t_table"]["file"]
    if elog is None:
        bad.append(f"E's log {E_LOG} is absent: the real-data rows cannot run")
    else:
        must("dt-table re-derived from E's log equals the pinned file", lambda: (dt_table_text(elog) == tbl.read_text()) or (_ for _ in ()).throw(Fail("differs")), False)
        must("NEG dt-table: a log with a repeated step (a resume)", lambda: dt_table_text(elog + "\n" + next(s for s in elog.splitlines() if s.startswith("PHASE_CLOT_DT "))), True)
        must("G-Dg on E's real log", lambda: g_dg(elog), False)
        neg = elog.replace("DgCore=0 ", "DgCore=1e-3 ", 1)
        must("NEG G-Dg: one line with DgCore 1e-3", lambda: g_dg(neg), True)
        must("NEG G-Dg: no DAMAGE_DRIVER line", lambda: g_dg("x\n"), True)
        must("G-kern on E's log, W86_M22_E's law and lc", lambda: g_kern(elog, by["W86_M22_E"]), False)
        must("G-kern on E's log, W86_M22_2H's (the twin's) law", lambda: g_kern(elog, by["W86_M22_2H"]), False)
        must("NEG G-kern: E's law with BM21's lc 2.1", lambda: g_kern(elog, by["W86_M22_E"], lc=by["W86_BM21_E"]["network_critical_stretch"]), True)
        must("G-act-dt: E's log against itself", lambda: g_act_dt(elog, elog), False)
        dts = [l for l in elog.splitlines() if l.startswith("PHASE_CLOT_DT ")]
        must("NEG G-act-dt: an arm of 4300 steps (E's + 154 extra)", lambda: g_act_dt(elog, "\n".join(dts + dts[:154])), True)
        halved = "\n".join(re.sub(r"deltaT=(\S+)", lambda m: f"deltaT={float(m.group(1)) * 0.5!r}", l, count=1) if i % 10 else l for i, l in enumerate(dts))
        must("NEG G-act-dt: 90 % of steps at half dt", lambda: g_act_dt(elog, halved), True)
        p_ok = re.sub(r"deltaT=\S+", "deltaT=9.9999999999999995e-08", dts[0], count=1)
        must("G-act-p: P step 1 at 1e-7, free at E's", lambda: g_act_p(dts[0], p_ok), False)
        must("NEG G-act-p: P step 1 equal to the free run's", lambda: g_act_p(dts[0], dts[0]), True)
    if (E_RUN / "environment.json").is_file():
        must("G-bin on E (pin c106f2536c3d...)", lambda: g_bin(SO_PIN, [E_RUN]), False)
        must("NEG G-bin: E against a different pin", lambda: g_bin("0" * 64, [E_RUN]), True)
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / "artifacts" / "main_case_v1").mkdir(parents=True)
            (Path(d) / "environment.json").write_text((E_RUN / "environment.json").read_text())
            j = json.loads((E_RUN / "environment.json").read_text()); j["cluster"].pop("solver_so_sha256")
            (Path(d) / "artifacts" / "main_case_v1" / "environment.json").write_text(json.dumps(j))
            must("NEG G-bin: the artifacts copy lacks the sha", lambda: g_bin(SO_PIN, [Path(d)]), True)
    hg = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    if hg and (hg / "postProcessing").is_dir():
        must("G-flow: MCA_GATE (h) against itself", lambda: g_flow(hg, hg), False)
        with tempfile.TemporaryDirectory() as d:
            for f in hg.glob("postProcessing/*/0/surfaceFieldValue.dat"):
                out = Path(d) / f.relative_to(hg)
                out.parent.mkdir(parents=True)
                txt = f.read_text()
                if f.parent.parent.name == "inletP":     # p_in x 1.015: outside the 1 % band
                    txt = "\n".join(l if l.startswith("#") or not l.strip() else f"{l.split()[0]}\t{float(l.split()[1]) * 1.015!r}" for l in txt.splitlines()) + "\n"
                out.write_text(txt)
            must("NEG G-flow: 2h p_in 1.5 % above h's", lambda: g_flow(hg, Path(d)), True)
    else:
        print("(G-flow rows need MCA_GATE (h)'s postProcessing directory as argv[2]; not given)")
        bad.append("G-flow rows not run")
    must("G1 on the replicas (W86_M22_E h, W86_M22_2H 2h)", lambda: g1(c), False)
    c4 = _controls(); _kids(c4)["W86_M22_2H"]["clot_override"]["width_D0"] = 0.84
    must("NEG G1: the 2h clot drawn at width 0.84 D0", lambda: g1(c4), True)
    must("G-het: three clots that agree (ln 2 +- 0.1, 0.12, 0.09)", lambda: g_het([(math.log(2.0), 0.1), (math.log(2.1), 0.12), (math.log(1.9), 0.09)]), False)
    must("NEG G-het: k = 4, one clot at ln R = 0 (Q 29.2 > 11.34)", lambda: g_het([(math.log(2.0), 0.08), (math.log(2.05), 0.08), (math.log(1.95), 0.08), (0.0, 0.12)]), True)
    must("G0(c) on T6's numbers (count 4.02 %, first-E 19.53 % at CV 7.33 %)", lambda: g0z({"count": [1.0402, 1], "A_lo": [1, 1], "A_hi": [1, 1], "E_total": [0.9172, 1, 0.1188], "E_first": [1.1953, 1, 0.0733]}), False)
    must("NEG G0(c): first-E gap 45 % at CV 9.5 % (limit 40.3 %)", lambda: g0z({"count": [1, 1], "A_lo": [1, 1], "A_hi": [1, 1], "E_total": [1, 1, 0.1], "E_first": [1.45, 1, 0.095]}), True)
    must("NEG G0(c): 2H_P 6 % fewer events", lambda: g0z({"count": [0.94, 1], "A_lo": [1, 1], "A_hi": [1, 1], "E_total": [1, 1, 0.1], "E_first": [1, 1, 0.1]}), True)
    print(f"self-test: {'OK' if not bad else 'FAILED ' + str(bad)}")
    return 0 if not bad else 1


def main(argv: list) -> int:
    try:
        if argv[:1] == ["self-test"]:
            return self_test()
        cmd, rest = argv[0], argv[1:]
        if cmd == "twins":
            print(twins(_controls(), set(_cc().OI160_TWIN_FREE)))
        elif cmd == "pool":
            print(pool(_controls()))
        elif cmd == "dt-table":
            want = dt_table_text(Path(rest[0]).read_text(errors="replace"))
            if want != Path(rest[1]).read_text():
                raise Fail("dt-table: the pinned table is not what E's log gives")
            print("dt-table: equal")
        elif cmd == "g1":
            print(json.dumps(g1(_controls(), *rest), indent=1))
        elif cmd == "g-bin":
            print(g_bin(rest[0], rest[1:]))
        elif cmd == "g-flow":
            print(json.dumps(g_flow(Path(rest[0]), Path(rest[1])), indent=1))
        elif cmd == "g-act-p":
            print(g_act_p(Path(rest[0]).read_text(errors="replace"), Path(rest[1]).read_text(errors="replace")))
        elif cmd == "g-act-dt":
            print(g_act_dt(Path(rest[0]).read_text(errors="replace"), Path(rest[1]).read_text(errors="replace")))
        elif cmd == "g-dg":
            print([g_dg(Path(p).read_text(errors="replace")) for p in rest])
        elif cmd == "g-kern":
            print(g_kern(Path(rest[0]).read_text(errors="replace"), _kids(_controls())[rest[1]]))
        elif cmd == "g-het":
            print(g_het([tuple(float(x) for x in a.split(":")) for a in rest]))
        elif cmd == "g0z":
            print(g0z(json.loads(Path(rest[0]).read_text())))
        else:
            print(__doc__)
            return 2
    except Fail as e:
        print(f"FAIL: {e}")
        return 3
    except (IndexError, FileNotFoundError, KeyError) as e:
        print(f"usage or input: {e!r}\n{__doc__}")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
