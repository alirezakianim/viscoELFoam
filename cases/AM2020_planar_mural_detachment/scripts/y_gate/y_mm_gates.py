#!/usr/bin/env python3
"""The scoring side of the Y_MM series (design research/designs/2026-11-09-case-y-mm-clot.md section 4 and section 5 item 2a; docket research/investigations/20261109-1436-case-y-mm-clot/12-case-engineer.md).
PURE PYTHON, STANDARD LIBRARY ONLY (assess_case.py on Colab, the dry run and the offline scorer import it under plain python3).

    G1  MM_STEADY   AMENDMENT 3 item 2 + 3.1 C3 (the steady inlet is a VELOCITY, so Q_inlet is fixed by construction and is no longer read): the area-mean p_in moves < 1e-5 per 100 iterations (RELATIVE
                    to the window's LAST p_in, never to P: P is 75x the domain's p_in), AND the daughter split q_d1/q_in spreads < 1e-5 (relative) over the last 100 iterations, AND the initial residuals
                    of U and p < 1e-6 at the last iteration OR a residual plateau < 1e-4 over the last 100 iterations (08 finding 8: a TVD limiter switches)
    G2  MM_GATE     |dq_i/q_i| < 1e-4 per 0.5 t_tr over the last t_tr (parent inletFlux, daughters outletFlux1 / outletFlux2) AND no periodic amplitude (max-min)/(2|mean|) >= 1e-4 (a period of
                    0.5 t_tr has a zero 0.5 t_tr difference, so the difference alone cannot see it)
    G3  MM_GATE     dP_dom (area-mean inletP - outletP, last row) within 2% of MM_STEADY's AT MATCHED FLOW (Amendment 3.1 C2): with r = |Q_gate| / |Q_steady| (last inletFlux rows), PASS iff
                    dP_gate / dP_steady lies in [min(r, r^2) / 1.02, max(r, r^2) x 1.02] (the dP scales between r and r^2 with the flow; r = 1 is the old +-2%)
    G4  MM_GATE/LT  the BC identity: inletP + 0.5 inletU2 = P - R Q to 1e-6 of P at every row after the offset, Q taken `offset` rows earlier (06 section 1: fanPressure reads phi of the
                    previous step); the offset is the DRY RUN's (card `g4_row_offset`), never guessed here
    G5  MM_GATE     v_bar = |Q_inlet| / A_in within 3% of 0.344 m/s x U_r (sim 1.004e-2 m/s); Q alone is not a gate (06 section 4)
    LT  MM_LT       CLOG / SPLIT / UNDECIDED / FAIL (design section 4); a quantity not measured is `NOT_MEASURED`, never a pass

Q0 = MM_GATE's last Q_inlet, ON THE SCORER CARD (`drive.Q0_m3_s`); no reader derives it from the inlet pressure (08 finding 2). A fanPressure child's drive is read ONLY through `fan_drive` below, which
refuses without a filled card.

`python3 -B y_mm_gates.py --self-test` runs every gate on a good fixture and on each mutated one; `--score` scores returned cases against a card.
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
import y_mm  # noqa: E402  (fan_parse: the written inlet entry)

PASS, FAIL, INCOMPLETE, NOT_MEASURED = "PASS", "FAIL", "INCOMPLETE", "NOT_MEASURED"
FLUX_NAMES = {"q_in": "inletFlux", "q_d1": "outletFlux1", "q_d2": "outletFlux2"}                 # create_cases.py WIDE_ZONE_FLUX_OBJECTS + the existing inletFlux
PINS = {   # every number and its source: design section 4 (MM_STEADY G1, MM_GATE G2-G5, MM_LT) unless noted
    "g1_p_rel_100": 1e-5, "g1_split_rel_100": 1e-5, "g1_window": 100, "g1_res_final": 1e-6, "g1_res_plateau": 1e-4,   # Amendment 3 item 2 / 3.1 C3: 1e-7 x R Q / dP_dom (72.9) rounded up to 1e-5; the split is G2's 1e-4 tightened 10x
    "g2_rel": 1e-4, "g3_rel": 0.02, "g4_rel_of_P": 1e-6, "g5_rel": 0.03, "g4_offsets": (0, 1, 2),
    "t_tr_sim_s": 5.810e-3,                    # D0_sim 58.333 um / v_bar_sim 1.004e-2 m/s (design section 2; y_mm_units t_tr_sim_s, asserted there to 1e-3)
    "v_bar_sim_m_s": 1.004e-2,                 # 0.344 m/s x U_r 0.029186 (design section 2)
    "clog_q": 0.05, "clog_hold_t_tr": 2.0, "clog_v_over_vbar": 0.01, "split_q": 0.3, "split_pieces": 2,          # section 4 verdicts [RT08 #1]
    "extend_q_lo": 0.05, "extend_q_hi": 0.3,                                                                      # section 3, the continuation window
    "dlam_core_sealed_max": 0.19, "distal_strain_min": 0.05, "distal_strain_max": 0.40, "J_min_floor": 0.76,     # section 4 FAIL list
    "speed_over_vbar_max": 2.0, "lambda_rel": 0.05, "dg_mesh_limited": 0.3, "a4_window_t_tr": 2.0, "a4_ratio": 0.1, "rw_stall": 0.5,
    "banner_rel": 1e-3,                        # G, timeScale, taus against the card: the generator's literals (G 7.41 vs 7.4108) agree to 1.1e-4
}


class Refused(ValueError):
    """a drive or card the scorer will not read: named, never a silent default"""


# ---- the card and the drive of a fanPressure child ------------------------------------------------------------------------------------------------------------------
def load_card(card, need: tuple = ()) -> dict:
    """card: the parsed scorer card (research/investigations/20261109-1436-case-y-mm-clot/ymm_card.template.json filled in). `need`: dotted keys that must be numbers (not null / unfilled)."""
    if not isinstance(card, dict) or not isinstance(card.get("drive"), dict):
        raise Refused("no scorer card (or no `drive` block): a fanPressure child's Q0 and p_in are read from the card, never derived from the inlet pressure")
    d = card["drive"]
    if d.get("inlet") != "fanPressure":
        raise Refused(f"card drive.inlet is {d.get('inlet')!r}, not fanPressure")
    if not math.isclose(d.get("t_tr_sim_s", math.nan), PINS["t_tr_sim_s"], rel_tol=1e-3):
        raise Refused(f"card drive.t_tr_sim_s {d.get('t_tr_sim_s')!r} is not the pinned {PINS['t_tr_sim_s']}")
    for key in need:
        blk, k = key.split(".")
        v = (card.get(blk) or {}).get(k)
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
            raise Refused(f"scorer card {key} is {v!r}: the card is unfilled (it is filled from MM_GATE's last row before MM_LT is launched)")
    return card


def inlet_is_fan(p_text: str) -> bool:
    """True when the inlet block of a written 0/p is a fanPressure entry (any other type, including an absent block, is False)"""
    m = re.search(r"\binlet\s*\{([^}]*)\}", p_text)
    return bool(m and re.search(r"\btype\s+fanPressure\s*;", m.group(1)))


def fan_drive(card, p_text: str) -> dict:
    """{'q0_m3_s' (positive), 'p_in_m2_s2', 'P_m2_s2', 'R_fan'} of a fanPressure child, from the card; raises Refused when the card is absent / unfilled or does not describe THIS case's 0/p."""
    card = load_card(card, need=("drive.Q0_m3_s", "drive.p_in_m2_s2", "drive.P_m2_s2", "drive.R_fan_s_per_m3"))
    d = card["drive"]
    if d["Q0_m3_s"] == 0:
        raise Refused("card drive.Q0_m3_s is 0")
    parsed = y_mm.fan_parse(p_text)                                  # ValueError on any other inlet form
    for k_card, k_case, what in (("P_m2_s2", "a0", "P"), ("R_fan_s_per_m3", "a1", "R")):
        want = d[k_card] * (-1.0 if k_case == "a1" else 1.0)
        if not math.isclose(parsed[k_case], want, rel_tol=1e-9):
            raise Refused(f"the case's fanCurve {what} ({parsed[k_case]!r}) is not the card's ({want!r}): the card describes another case")
    return {"q0_m3_s": abs(d["Q0_m3_s"]), "p_in_m2_s2": d["p_in_m2_s2"], "P_m2_s2": d["P_m2_s2"], "R_fan": d["R_fan_s_per_m3"]}


# ---- series readers (stdlib; the numpy-free twin of free_shell_timeseries.read_surface_field_value) -------------------------------------------------------------------
def read_dat(case: Path, name: str, column: str) -> list:
    """[(t, v)] of one column of postProcessing/<name>/<t0>/surfaceFieldValue.dat, restarts merged (later wins); raises FileNotFoundError / ValueError, never an empty list"""
    root = Path(case) / "postProcessing" / name
    files = sorted((d / "surfaceFieldValue.dat" for d in root.glob("*") if d.is_dir() and (d / "surfaceFieldValue.dat").is_file()), key=lambda f: float(f.parent.name))
    if not files:
        raise FileNotFoundError(f"{name}: no postProcessing/{name}/<t>/surfaceFieldValue.dat")
    rows = {}
    for f in files:
        col = None
        for line in f.read_text().splitlines():
            if line.startswith("#"):
                labels = [s.strip() for s in line.lstrip("#").split("\t")]
                if labels and labels[0] == "Time":
                    if column not in labels:
                        raise ValueError(f"{f.parent.name}: no column {column!r} in {labels}")
                    col = labels.index(column)
            elif line.strip():
                if col is None:
                    raise ValueError(f"{f.parent.name}: data before the '# Time' header")
                c = line.split()
                rows[float(c[0])] = float(c[col])
    return sorted(rows.items())


def join(series: dict, names: tuple) -> list:
    """[(t, v_name1, v_name2, ...)] over the times every named series has (relative 1e-9); empty when they share none"""
    base = {round(t, 15): v for t, v in series[names[0]]}
    out = []
    for key, v0 in sorted(base.items()):
        row = [key, v0]
        for n in names[1:]:
            hit = next((v for t, v in series[n] if abs(t - key) <= 1e-9 * max(abs(key), 1e-30)), None)
            if hit is None:
                break
            row.append(hit)
        else:
            out.append(tuple(row))
    return out


def steady_residuals(text: str) -> list:
    """[(iteration, {'Ux':r, 'Uy':r, 'p':r})]: the FIRST `Solving for` initial residual of each field in each `Time = n` block of a stock foamRun log (OpenFOAM-13 prints `Time = 6075s`: the
    unit suffix is read past; the returned run 20261110-122752 has that form and the first version of this reader raised on it)"""
    out = []
    for blk in re.split(r"(?m)^Time = ", text)[1:]:
        n = re.match(r"\s*([-+0-9.eE]+)", blk).group(1)
        r = {}
        for f, v in re.findall(r"Solving for (Ux|Uy|p), Initial residual = ([-+0-9.eE]+|nan)", blk):
            r.setdefault(f, float(v))
        out.append((float(n), r))
    return out


# ---- the gates ----------------------------------------------------------------------------------------------------------------------------------------------------------
def _rel(a: float, b: float) -> float:
    """|a| / |b| with the DENOMINATOR guarded (inf, never a ZeroDivisionError or a NaN pass)"""
    return abs(a) / abs(b) if b else math.inf


def ratio_series(q_in: list, q_d1: list) -> list:
    """[(t, q_d1 / q_in)] over the rows both series share (the daughter split); a row with q_in == 0 carries NaN (g1 fails on it), never a ZeroDivisionError"""
    rows = join({"a": q_in, "b": q_d1}, ("a", "b"))
    return [(t, b / a if a else math.nan) for t, a, b in rows]


def g1(p_series: list, split_series: list, residuals: list) -> dict:
    """MM_STEADY (Amendment 3 item 2, 3.1 C3): p_series [(iteration, area-mean p_in)]; split_series [(iteration, q_d1/q_in)] (ratio_series); residuals steady_residuals(log). Both clauses divide by the
    window's LAST value (the denominator is guarded), and each reads the spread (max - min) as well as the endpoint change, which sees an oscillation of period 100 whose endpoints agree."""
    w = PINS["g1_window"]
    out = {"gate": "G1", "window": w, "n_p": len(p_series), "n_split": len(split_series), "n_res": len(residuals)}
    if len(p_series) < w + 1 or len(split_series) < w + 1 or len(residuals) < w:
        return {**out, "verdict": INCOMPLETE, "why": f"fewer than {w + 1} p_in / split rows or {w} residual blocks"}
    lp = [v for _, v in p_series[-(w + 1):]]
    ls = [v for _, v in split_series[-(w + 1):]]
    if any(math.isnan(v) for v in ls + lp):
        return {**out, "verdict": FAIL, "why": "a NaN p_in or a zero / missing Q_inlet (no split) in the last 100 iterations"}
    out["p_in_last"] = lp[-1]
    out["dp_rel_100"] = _rel(lp[-1] - lp[0], lp[-1])
    out["spread_rel_100"] = _rel(max(lp) - min(lp), lp[-1])              # >= |dp|: also sees an oscillation of period 100 whose endpoints agree
    out["split_last"] = ls[-1]
    out["split_spread_rel_100"] = _rel(max(ls) - min(ls), ls[-1])
    res = [max((r.get(f, math.nan) for f in ("Ux", "Uy", "p")), default=math.nan) for _, r in residuals]
    if any(math.isnan(x) for x in res[-w:]):
        return {**out, "verdict": FAIL, "why": "a missing or NaN initial residual in the last 100 iterations"}
    out["res_last"], out["res_plateau_max"] = res[-1], max(res[-w:])
    p_ok = out["dp_rel_100"] < PINS["g1_p_rel_100"] and out["spread_rel_100"] < PINS["g1_p_rel_100"]
    s_ok = out["split_spread_rel_100"] < PINS["g1_split_rel_100"]
    converged = out["res_last"] < PINS["g1_res_final"]    # the residualControl stop: a converged field; its convergence tail's drift is not judged (docket 20261110-1700 D3)
    plateau = out["res_plateau_max"] < PINS["g1_res_plateau"]
    r_ok = converged or plateau
    p_pos = out["p_in_last"] > 0                           # a fixed inflow needs a positive pressure drop (outlet p 0)
    ok = p_pos and (converged or (plateau and p_ok and s_ok))
    why = [] if ok else [m for ok, m in ((p_pos, f"p_in {out['p_in_last']:.3g} is not positive (a fixed inflow with no pressure drop)"), (p_ok, f"p_in moves {out['spread_rel_100']:.3g} (relative to its last value) in the last 100 iterations, limit 1e-5"),
                           (s_ok, f"the split q_d1/q_in spreads {out['split_spread_rel_100']:.3g} (relative) in the last 100 iterations, limit 1e-5"),
                           (r_ok, f"residuals: last {out['res_last']:.3g}, plateau max {out['res_plateau_max']:.3g}")) if not ok]
    return {**out, "verdict": PASS if ok else FAIL, "why": "; ".join(why) or ("converged" if converged else "steady on a residual plateau")}


def _interp(series: list, t: float):
    for (t0, v0), (t1, v1) in zip(series, series[1:]):
        if t0 <= t <= t1:
            return v0 if t1 == t0 else v0 + (v1 - v0) * (t - t0) / (t1 - t0)
    return None


def g2(series: dict, t_tr: float = PINS["t_tr_sim_s"]) -> dict:
    """MM_GATE drift: series {'q_in':[(t,v)], 'q_d1':..., 'q_d2':...}"""
    out = {"gate": "G2", "per": {}}
    bad = []
    for key in ("q_in", "q_d1", "q_d2"):
        s = series.get(key) or []
        if len(s) < 3 or s[-1][0] - s[0][0] < 1.5 * t_tr:
            return {**out, "verdict": INCOMPLETE, "why": f"{key}: fewer than 1.5 t_tr of rows"}
        t_end = s[-1][0]
        win = [(t, v) for t, v in s if t >= t_end - t_tr - 1e-12 * t_end]
        drift = max(_rel(v - _interp(s, t - 0.5 * t_tr), v) for t, v in win)
        mean = sum(v for _, v in win) / len(win)
        amp = _rel(max(v for _, v in win) - min(v for _, v in win), 2.0 * mean)
        out["per"][key] = {"drift_max": drift, "amplitude": amp}
        if not (drift < PINS["g2_rel"] and amp < PINS["g2_rel"]):
            bad.append(f"{key} drift {drift:.3g} amplitude {amp:.3g} (limit 1e-4)")
    return {**out, "verdict": FAIL if bad else PASS, "why": "; ".join(bad) or "no drift, no oscillation over the last t_tr"}


def dp_dom(series: dict) -> float:
    """area-mean inletP - outletP at the last common row"""
    rows = join(series, ("p_in", "p_out"))
    if not rows:
        raise Refused("no common inletP / outletP row")
    return rows[-1][1] - rows[-1][2]


def g3(dp_gate: float, dp_steady: float, q_gate: float, q_steady: float) -> dict:
    """Amendment 3.1 C2: dP_dom at MATCHED FLOW. r = |q_gate| / |q_steady| (the last inletFlux rows of the two children); the ratio dP_gate / dP_steady must lie in
    [min(r, r^2) / 1.02, max(r, r^2) x 1.02] (the dP follows the flow between linearly and quadratically; r = 1 is +-2%). A zero reference dP or Q fails (guarded denominators)."""
    out = {"gate": "G3", "dp_gate": dp_gate, "dp_steady": dp_steady, "q_gate": q_gate, "q_steady": q_steady}
    if not dp_steady or not q_steady:
        return {**out, "verdict": FAIL, "why": "MM_STEADY's dP_dom or Q_inlet is zero: no reference"}
    r, ratio = abs(q_gate) / abs(q_steady), dp_gate / dp_steady
    lo, hi = min(r, r * r) / (1.0 + PINS["g3_rel"]), max(r, r * r) * (1.0 + PINS["g3_rel"])
    return {**out, "r_flow": r, "ratio": ratio, "lo": lo, "hi": hi, "rel": abs(ratio - 1.0), "verdict": PASS if lo <= ratio <= hi else FAIL,
            "why": f"dP_gate/dP_steady {ratio:.6g} at flow ratio r {r:.6g}: allowed [{lo:.6g}, {hi:.6g}] (min(r, r^2)/1.02 .. max(r, r^2) x 1.02)"}


def g4(series: dict, p_m2_s2: float, r_fan: float, offset) -> dict:
    """series {'q_in','p_in','u2_in'} (inletFlux sum(phi), inletP, inletU2); Q = -sum(phi) (fanPressure: sign -1 for `direction in`); the identity at every row t > 0 after `offset` rows"""
    out = {"gate": "G4", "offset": offset}
    if offset not in PINS["g4_offsets"]:
        return {**out, "verdict": INCOMPLETE, "why": f"row offset {offset!r} is not fixed (0, 1 or 2): the dry run fixes it (card `g4_row_offset`)"}
    rows = [r for r in join(series, ("q_in", "p_in", "u2_in")) if r[0] > 0]
    if len(rows) <= offset + 1:
        return {**out, "verdict": INCOMPLETE, "why": "too few rows"}
    errs = [abs(p + 0.5 * u2 - (p_m2_s2 - r_fan * (-rows[i - offset][1]))) / abs(p_m2_s2) for i, (_, _q, p, u2) in enumerate(rows) if i >= offset]
    out.update(err_max=max(errs), err_last=errs[-1], n_rows=len(errs))
    return {**out, "verdict": PASS if out["err_max"] <= PINS["g4_rel_of_P"] else FAIL,
            "why": f"max |p + 0.5 U2 - (P - R Q)| / P = {out['err_max']:.3g} over {len(errs)} rows (limit 1e-6)"}


def g5(q0_m3_s: float, a_in_m2: float) -> dict:
    v = abs(q0_m3_s) / a_in_m2
    r = abs(v / PINS["v_bar_sim_m_s"] - 1.0)
    return {"gate": "G5", "v_bar_sim_m_s": v, "target_m_s": PINS["v_bar_sim_m_s"], "rel": r, "verdict": PASS if r <= PINS["g5_rel"] else FAIL,
            "why": f"v_bar {v:.5g} m/s against {PINS['v_bar_sim_m_s']} ({r:.3g}, limit 0.03)"}


# ---- MM_LT --------------------------------------------------------------------------------------------------------------------------------------------------------------
def trailing_run(series: list, line: float) -> float:
    """duration of the trailing run of records with v <= line (0 when the last record is above it)"""
    if not series or series[-1][1] > line:
        return 0.0
    i = len(series) - 1
    while i > 0 and series[i - 1][1] <= line:
        i -= 1
    return series[-1][0] - series[i][0]


def dt_rows(text: str) -> list:
    return [(float(t), float(d)) for t, d in re.findall(r"^PHASE_CLOT_DT step=\d+ time=(\S+) deltaT=(\S+)", text, re.M)]


def a4(steps: list, t_contact, t_tr: float = PINS["t_tr_sim_s"]):
    """OI-100 / A4: the first window of 2 t_tr after contact whose median dt is below 1/10 of the pre-contact median -> (t0, median); None when none; INCOMPLETE data -> NOT_MEASURED"""
    if t_contact is None:
        return None
    pre = [d for t, d in steps if t < t_contact]
    post = [(t, d) for t, d in steps if t >= t_contact]
    if len(pre) < 3 or not post:
        return NOT_MEASURED
    floor = PINS["a4_ratio"] * statistics.median(pre)
    w = PINS["a4_window_t_tr"] * t_tr
    for i, (t0, _) in enumerate(post):
        win = [d for t, d in post[i:] if t <= t0 + w]
        if post[-1][0] < t0 + w:
            break
        if statistics.median(win) < floor:
            return t0, statistics.median(win)
    return None


def lt_verdict(card: dict, m: dict, log_text: str = "") -> dict:
    """card: load_card(...) with drive.Q0_m3_s; m: the measures (None / absent = NOT_MEASURED):
         q_series [(t, Q_inlet)], t_end, speed (|V|, SE, |V|+2SE) over the final window [m/s], pieces, t_contact,
         core_median_dlam_sealed, distal_strain, J_min, core_rupt_cells_while_sealed, max_dg, clot_speed_max, lambda_sealed,
         stall_before_contact (bool), rw_before_stall.
       -> {'verdict': FAIL | CLOG | SPLIT | UNDECIDED, 'fails': [...], 'not_measured': [...], 'complete': bool, 'extend': bool, 'logged': {...}}"""
    card = load_card(card, need=("drive.Q0_m3_s",))
    d = card["drive"]
    q0, vbar, t_tr = abs(d["Q0_m3_s"]), PINS["v_bar_sim_m_s"], PINS["t_tr_sim_s"]
    qs = [(t, abs(q) / q0) for t, q in m.get("q_series") or []]
    fails, nm = [], []

    def item(key, bad, why):
        v = m.get(key)
        if v is None:
            nm.append(key)
        elif bad(v):
            fails.append(f"{key}: {why(v)}")
    gl = re.findall(r"^PHASE_CLOT_LAMBDA .*?\bG=(\S+)", log_text, re.M)
    cfg = re.search(r"^PHASE_CLOT_S25_CONFIG .*?\btimeScale=(\S+) networkReleaseTime=(\S+) networkViscosityTau=(\S+)", log_text, re.M)
    if not gl or not cfg or "banner" not in card:
        nm.append("banner")
    else:
        bn, rel = card["banner"], PINS["banner_rel"]
        want = (("G", float(gl[0]), bn["G_sim_pa"]), ("timeScale", float(cfg.group(1)), bn["time_scale"]),
                ("networkReleaseTime", float(cfg.group(2)), bn["network_release_s"]), ("networkViscosityTau", float(cfg.group(3)), bn["network_viscosity_tau_s"]))
        for k, got, w in want:
            if not math.isclose(got, w, rel_tol=rel):
                fails.append(f"banner {k} {got:.6g} is not the card's {w:.6g}")
    item("core_median_dlam_sealed", lambda v: v > PINS["dlam_core_sealed_max"], lambda v: f"sealed core-median lambda1 - 1 = {v:.3g} > 0.19")
    item("distal_strain", lambda v: not PINS["distal_strain_min"] <= v <= PINS["distal_strain_max"], lambda v: f"distal strain {v:.3g} outside 5-40%")
    item("J_min", lambda v: v <= PINS["J_min_floor"], lambda v: f"J {v:.3g} <= 0.76")
    item("core_rupt_cells_while_sealed", lambda v: v > 0, lambda v: f"{v} core cells at lambda1 >= lambda_c while sealed")
    item("clot_speed_max", lambda v: v > PINS["speed_over_vbar_max"] * vbar, lambda v: f"clot speed {v:.3g} m/s > 2 v_bar")
    item("stall_before_contact", lambda v: bool(v) and (m.get("rw_before_stall") is None or m["rw_before_stall"] > PINS["rw_stall"]),
         lambda v: f"a stall before contact with Rw {m.get('rw_before_stall')}")
    if re.search(r"(?im)^PHASE_CLOT_\w+ .*=-?(nan|inf)\b", log_text):
        fails.append("a NaN / inf in a PHASE_CLOT_ line")
    elif not log_text:
        nm.append("nan_scan")
    p_over_g0 = (card.get("load") or {}).get("P_over_G0")
    if m.get("lambda_sealed") is None or not qs or p_over_g0 is None:
        nm.append("lambda_sealed")
    else:
        qm = statistics.fmean(q for t, q in qs if t >= qs[-1][0] - PINS["clog_hold_t_tr"] * t_tr)
        want = p_over_g0 * (1.0 - qm)                                        # P*/G0 from the card; P* total pressure on both sides (design section 4)
        if _rel(m["lambda_sealed"] - want, want) > PINS["lambda_rel"]:
            fails.append(f"sealed Lambda {m['lambda_sealed']:.4g} is not (P*/G0)(1 - Q/Q0) = {want:.4g} within 5%")
    steps = dt_rows(log_text)
    hit = a4(steps, m.get("t_contact")) if steps else NOT_MEASURED
    if hit == NOT_MEASURED:
        nm.append("A4")
    elif hit:
        fails.append(f"A4: median dt {hit[1]:.3g} s over 2 t_tr from {hit[0]:.4g} s is below 1/10 of the pre-contact median (the child stops, the CE re-plans)")
    dg = m.get("max_dg")
    flags = [f"maxDg {dg:.3g} > 0.3: ell-limited (mesh), not read as material damage"] if dg is not None and dg > PINS["dg_mesh_limited"] else []
    if dg is None:
        nm.append("max_dg")
    # the class: contact needed for a clot call (A1': no contact is class 5, never CLOG)
    sp, pieces, t_end = m.get("speed"), m.get("pieces"), m.get("t_end")
    q_tail = trailing_run(qs, PINS["clog_q"]) if qs else 0.0
    q_end = statistics.fmean(q for t, q in qs if t >= qs[-1][0] - PINS["clog_hold_t_tr"] * t_tr) if qs else None
    clog = (qs and q_tail >= PINS["clog_hold_t_tr"] * t_tr and sp is not None and sp[2] < PINS["clog_v_over_vbar"] * vbar and m.get("t_contact") is not None)
    split = (q_end is not None and q_end > PINS["split_q"] and pieces is not None and pieces >= PINS["split_pieces"])
    if fails:
        verdict = FAIL
    elif clog and not split:
        verdict = "CLOG"
    elif split and not clog:
        verdict = "SPLIT"
    else:
        verdict = "UNDECIDED"
    rising = len(qs) >= 4 and qs[-1][1] > qs[len(qs) // 2][1]
    return {"verdict": verdict, "fails": fails, "not_measured": nm, "complete": not nm, "flags": flags,
            "extend": verdict == "UNDECIDED" and q_end is not None and (PINS["extend_q_lo"] < q_end <= PINS["extend_q_hi"] or rising),
            "logged": {"min_q_inlet_signed": min((q for _, q in m.get("q_series") or []), default=None), "q_over_q0_end": q_end, "q_hold_t_tr": q_tail / t_tr if qs else None,
                       "class_note": "B86 classes (A1': no contact is class 5); logged, not judged"}}


# ---- one returned case -------------------------------------------------------------------------------------------------------------------------------------------------
def read_gate_series(case: Path) -> dict:
    s = {"q_in": read_dat(case, "inletFlux", "orientedSum(phi)"), "p_in": read_dat(case, "inletP", "areaAverage(p)"), "p_out": read_dat(case, "outletP", "areaAverage(p)")}
    for k in ("q_d1", "q_d2"):
        s[k] = read_dat(case, FLUX_NAMES[k], "orientedSum(phi)")
    s["u2_in"] = read_dat(case, "inletU2", "areaAverage(magSqrU)")
    return s


def assess_dir(case: Path, role: str, card=None, steady_dp=None, offset=None, steady_q=None) -> dict:
    """role 'steady' | 'gate' | 'lt'. Gates that need the card (G4's offset, G5's area) or MM_STEADY's last dP_dom and Q_inlet (G3, at matched flow) say INCOMPLETE without them; nothing is guessed."""
    case = Path(case)
    if role == "steady":
        text = next((p.read_text(errors="replace") for n in ("log.foamRun", "log.incompressibleFluid", "log.phaseClotAxisymmetricFluid") if (p := case / n).is_file()), "")
        q = read_dat(case, "inletFlux", "orientedSum(phi)")
        p_in = read_dat(case, "inletP", "areaAverage(p)")
        r = g1(p_in, ratio_series(q, read_dat(case, FLUX_NAMES["q_d1"], "orientedSum(phi)")), steady_residuals(text))
        r["q_in_last"] = q[-1][1]                                               # MM_STEADY's flow, for G3's matched-flow ratio
        try:
            r["dp_dom"] = dp_dom({"p_in": p_in, "p_out": read_dat(case, "outletP", "areaAverage(p)")})
        except (FileNotFoundError, ValueError, Refused) as e:
            r["dp_dom_error"] = str(e)
        return {"role": role, "gates": {"G1": r}, "verdict": r["verdict"]}
    s = read_gate_series(case)
    out = {"role": role, "gates": {"G2": g2(s) if role == "gate" else None}}
    p_text = (case / "0" / "p").read_text()
    fan = y_mm.fan_parse(p_text)
    q_last = s["q_in"][-1][1]
    out["q0_last_m3_s"] = q_last                                        # the number written on the card as drive.Q0_m3_s
    out["p_in_last_m2_s2"] = s["p_in"][-1][1]
    out["dp_dom"] = dp_dom(s)
    if card is not None:
        card = load_card(card)
        offset = card["drive"].get("g4_row_offset", offset)
    out["gates"]["G4"] = g4({"q_in": s["q_in"], "p_in": s["p_in"], "u2_in": s["u2_in"]}, fan["a0"], -fan["a1"], offset)
    if role == "gate":
        out["gates"]["G3"] = (g3(out["dp_dom"], steady_dp, q_last, steady_q) if steady_dp and steady_q else
                              {"gate": "G3", "verdict": INCOMPLETE, "why": "MM_STEADY's dP_dom and last Q_inlet were not both given (G3 is judged at matched flow)"})
        a_in = (card or {}).get("geometry", {}).get("A_in_m2") if card else None
        out["gates"]["G5"] = g5(q_last, a_in) if a_in else {"gate": "G5", "verdict": INCOMPLETE, "why": "card geometry.A_in_m2 absent"}
    vs = [g["verdict"] for g in out["gates"].values() if g]
    out["verdict"] = FAIL if FAIL in vs else (PASS if all(v == PASS for v in vs) else INCOMPLETE)
    return out


# ---- self-test: every gate on a good fixture and on each mutated one ---------------------------------------------------------------------------------------------------
def _card(q0=-5.86e-13, offset=1):
    return {"drive": {"inlet": "fanPressure", "P_m2_s2": 6.4171e-3, "R_fan_s_per_m3": 1.0706e10, "Q0_m3_s": q0, "p_in_m2_s2": 6.35e-3, "t_tr_sim_s": 5.810e-3, "g4_row_offset": offset},
            "geometry": {"A_in_m2": 5.8333e-11}, "load": {"P_over_G0": 6.738 / 7.411},
            "banner": {"G_sim_pa": 7.41, "time_scale": 0.6662, "network_release_s": 2.20e-4, "network_viscosity_tau_s": 9.82e-4}}


def _p_text(P=6.4171e-3, R=1.0706e10):
    return f"internalField uniform 0;\nboundaryField\n{{\n{y_mm.fan_entry(P, R)}\n    outlet {{ type fixedValue; value uniform 0; }}\n}}\n"


def self_test() -> int:
    bad = []

    def check(cond, what):
        print(("ok   " if cond else "FAIL ") + what)
        if not cond:
            bad.append(what)

    def refused(fn, what):
        try:
            fn()
        except Refused:
            check(True, what)
        else:
            check(False, what + " (not refused)")
    # -- G1 (Amendment 3 item 2 / 3.1 C3): p_in and the daughter split, each relative to the window's last value; the residual clause is unchanged --
    q0 = 5.86e-13
    P_IN = 8.6e-5                                                              # ~ dP_dom in simulation units (the red team's 8.600e-05): p_in at the inlet of a steady with a velocity inlet
    ps = lambda f: [(float(k), P_IN * f(k)) for k in range(1, 501)]
    sp = lambda f: [(float(k), 0.5 * f(k)) for k in range(1, 501)]            # q_d1 / q_in of a symmetric Y
    res = lambda f: [(float(k), {"Ux": f(k), "Uy": f(k), "p": f(k)}) for k in range(1, 501)]
    conv = lambda k: 1 + 1e-10 * math.exp(-k / 30)
    good_p, good_s, good_r = ps(conv), sp(conv), res(lambda k: 1e-8)
    plat_r = res(lambda k: 5e-5)                                               # a residual plateau: the only case in which G1 judges p_in and the split (D3)
    check(g1(good_p, good_s, good_r)["verdict"] == PASS, "G1 good: converged p_in and split, residuals 1e-8")
    check(g1(good_p, good_s, res(lambda k: 5e-5))["verdict"] == PASS, "G1 good: residual plateau 5e-5 (below 1e-4) with a converged p_in and split")
    check(g1(ps(lambda k: 1 + 5e-8 * k), good_s, plat_r)["verdict"] == PASS, "G1 bracket: p_in drifting 5e-6 per 100 iterations (below the 1e-5 line) passes")
    r = g1(ps(lambda k: 1 + 2e-7 * k), good_s, plat_r)
    check(r["verdict"] == FAIL and "p_in moves" in r["why"], "G1 mutated: p_in drifting 2e-5 per 100 iterations (above the 1e-5 line) FAILS and says p_in")
    check(abs(r["p_in_last"] * r["dp_rel_100"]) / 6.4171e-3 < PINS["g1_p_rel_100"] < r["dp_rel_100"],
          f"G1 denominator: that drift is {r['dp_rel_100']:.3g} of the window's last p_in (FAIL) but {abs(r['p_in_last'] * r['dp_rel_100']) / 6.4171e-3:.3g} of P (a PASS): the pin divides by p_in, never by P")
    check(g1(ps(lambda k: 1 + 1e-5 * math.sin(2 * math.pi * k / 100)), good_s, plat_r)["verdict"] == FAIL, "G1 mutated: p_in oscillating with period 100 (endpoints agree; the spread sees it)")
    r = g1(ps(lambda k: 1 + 1e-6 * k / 500), sp(lambda k: 1 + 1e-6 * k), plat_r)
    check(r["verdict"] == FAIL and "split" in r["why"] and "p_in moves" not in r["why"],
          f"G1 mutated (3.1 C3): p_in constant to 1e-6 with q_d1/q_in drifting 1e-4 per 100 iterations FAILS on the split alone ({r['split_spread_rel_100']:.3g})")
    check(g1(good_p, sp(lambda k: 1 + 5e-8 * k), plat_r)["verdict"] == PASS, "G1 bracket: the split drifting 5e-6 per 100 iterations passes")
    check(g1(ps(lambda k: 1 + 2e-7 * k), sp(lambda k: 1 + 1e-6 * k), good_r)["verdict"] == PASS, "G1 (D3): residuals converged to 1e-8, so a 2e-5 p_in and 1e-4 split tail drift is the convergence tail and PASSES")
    check(g1(good_p, good_s, res(lambda k: 3e-4))["verdict"] == FAIL, "G1 mutated: residual plateau 3e-4 (above 1e-4)")
    check(g1(good_p[:50], good_s, good_r)["verdict"] == INCOMPLETE and g1(good_p, good_s[:50], good_r)["verdict"] == INCOMPLETE, "G1: 50 p_in or split rows is INCOMPLETE, never PASS")
    check(g1([(float(k), 0.0) for k in range(1, 501)], good_s, good_r)["verdict"] == FAIL, "G1 mutated: p_in identically 0 (guarded denominator, FAIL)")
    zero = [(float(k), 0.0) for k in range(1, 501)]
    check(g1(good_p, ratio_series(zero, zero), good_r)["verdict"] == FAIL, "G1 mutated: Q_inlet identically 0, so no split (NaN, FAIL, no ZeroDivisionError)")
    check(ratio_series([(1.0, -4.0), (2.0, -2.0)], [(1.0, 2.0), (2.0, 1.0)]) == [(1.0, -0.5), (2.0, -0.5)], "ratio_series: q_d1 / q_in on the shared rows")
    log = "".join(f"Time = {k}\n\nsmoothSolver:  Solving for Ux, Initial residual = 1e-{k % 9 + 1}, Final residual = 1e-9, No Iterations 1\nGAMG:  Solving for p, Initial residual = 3e-4, Final residual = 1e-6, No Iterations 2\n"
                  "GAMG:  Solving for p, Initial residual = 9e-9, Final residual = 1e-10, No Iterations 2\n" for k in range(1, 4))
    pr = steady_residuals(log)
    pr_s = steady_residuals(log.replace("Time = 1\n", "Time = 1s\n").replace("Time = 2\n", "Time = 2s\n").replace("Time = 3\n", "Time = 3s\n"))
    check(pr_s == pr and [k for k, _ in pr_s] == [1.0, 2.0, 3.0], "steady_residuals: OpenFOAM-13's `Time = 1s` (unit suffix) reads as iteration 1, same blocks as `Time = 1`")
    check(len(pr) == 3 and pr[0][1] == {"Ux": 1e-2, "p": 3e-4}, "steady_residuals: first initial residual per field per block (the corrector's second p solve is not read)")
    # -- G2 --
    T = PINS["t_tr_sim_s"]
    ts = [k * T / 300 for k in range(1, 901)]                                # 3 t_tr
    flat = lambda a=0.0, per=None, drift=0.0: [(t, -q0 * (1 + drift * t / T + (a * math.sin(2 * math.pi * t / per) if per else 0.0))) for t in ts]
    mk = lambda **kw: {"q_in": flat(**kw), "q_d1": [(t, -0.5 * v) for t, v in flat()], "q_d2": [(t, -0.5 * v) for t, v in flat()]}
    check(g2(mk(drift=1e-5))["verdict"] == PASS, "G2 good: 1e-5 drift per t_tr")
    check(g2(mk(drift=4e-4))["verdict"] == FAIL, "G2 mutated: parent drift 4e-4 per t_tr (2e-4 per 0.5 t_tr)")
    check(g2(mk(a=3e-4, per=0.5 * T))["verdict"] == FAIL, "G2 mutated: periodic q(t), amplitude 3e-4, period 0.5 t_tr (the 0.5 t_tr difference alone is 0)")
    bd = mk(); bd["q_d2"] = [(t, v * (1 + 6e-4 * t / T)) for t, v in bd["q_d2"]]
    check(g2(bd)["verdict"] == FAIL and "q_d2" in g2(bd)["why"], "G2 mutated: a drift in daughter 2 only is named")
    check(g2({k: v[:200] for k, v in mk().items()})["verdict"] == INCOMPLETE, "G2: under 1.5 t_tr of rows is INCOMPLETE")
    # Amendment 3.1 C1: the seed runs at v_bar A, Q relaxes to the fan's operating point with tau = L/(R A) = 0.2425 t_tr; a 1% offset must fail a 2 t_tr hold and pass a 3 t_tr one (threshold unchanged)
    tau = 0.2425 * T
    relax = lambda n: {"q_in": [(k * T / 300, -q0 * (1 + 0.01 * math.exp(-(k * T / 300) / tau))) for k in range(1, n + 1)],
                       "q_d1": [(k * T / 300, -0.5 * q0 * (1 + 0.01 * math.exp(-(k * T / 300) / tau))) for k in range(1, n + 1)],
                       "q_d2": [(k * T / 300, -0.5 * q0 * (1 + 0.01 * math.exp(-(k * T / 300) / tau))) for k in range(1, n + 1)]}
    r2, r3 = g2(relax(600)), g2(relax(900))
    d2, d3 = r2["per"]["q_in"]["drift_max"], r3["per"]["q_in"]["drift_max"]
    check(r2["verdict"] == FAIL and 0.9e-3 < d2 < 1.3e-3, f"G2 C1: a 1% offset decaying at 0.2425 t_tr FAILS a 2 t_tr hold (worst drift {d2:.3g}, predicted 0.111 x 0.01 = 1.1e-3)")
    check(r3["verdict"] == PASS and 0.5e-5 < d3 < 3e-5, f"G2 C1: the same offset PASSES a 3 t_tr hold (worst drift {d3:.3g}, predicted 0.0018 x 0.01 = 1.8e-5)")
    # -- G3 --
    check(g3(1.015, 1.0, 1.0, 1.0)["verdict"] == PASS and g3(1.03, 1.0, 1.0, 1.0)["verdict"] == FAIL and g3(1.0, 0.0, 1.0, 1.0)["verdict"] == FAIL and g3(1.0, 1.0, 1.0, 0.0)["verdict"] == FAIL,
          "G3 at r = 1: 1.5% passes, 3% fails, a zero reference dP or Q fails")
    r = g3(1.0201, 1.0, 1.01, 1.0)
    check(r["verdict"] == PASS and r["rel"] > PINS["g3_rel"], f"G3 C2: r 1.01 with ratio 1.0201 PASSES (the old +-2% form gave {r['rel']:.4g} and FAILED)")
    check(g3(1.021, 1.0, 1.00, 1.0)["verdict"] == FAIL, "G3 C2: r 1.00 with ratio 1.021 FAILS")
    check(g3(1.0, 1.0, 1.03, 1.0)["verdict"] == FAIL and g3(1.0609, 1.0, 1.03, 1.0)["verdict"] == PASS, "G3 C2: 3% more flow with an UNCHANGED dP FAILS (it should rise by 3% to 6.1%); r^2 = 1.0609 passes")
    check(g3(0.9605, 1.0, 0.99, 1.0)["verdict"] == FAIL and g3(0.962, 1.0, 0.99, 1.0)["verdict"] == PASS, "G3 C2: r 0.99 brackets the lower edge 0.9801 / 1.02 = 0.96088")
    # -- G4: rows built from the identity at row offset 1 (the dry run's number) --
    P, R = 6.4171e-3, 1.0706e10
    nrow = 60
    Q = [q0 * (1 + 1e-4 * k) for k in range(nrow)]                          # a fast ramp: a wrong offset is visible
    U2 = [(1.0e-2 * 1.5) ** 2 * (1 + 1e-4 * k) for k in range(nrow)]

    def rows_for(Rm, off=1, dq=0.0):
        qq = {"q_in": [(k * 1e-6, -Q[k]) for k in range(1, nrow)], "u2_in": [(k * 1e-6, U2[k]) for k in range(1, nrow)]}
        qq["p_in"] = [(k * 1e-6, P - Rm * (Q[k - off] if k - off >= 0 else Q[0]) - 0.5 * U2[k] + dq) for k in range(1, nrow)]
        return qq
    check(g4(rows_for(R), P, R, 1)["verdict"] == PASS, "G4 good: the identity at offset 1")
    check(g4(rows_for(R), P, R, 0)["verdict"] == FAIL, "G4 mutated: the dry run's offset is 1, scored at 0 (a lag error of 1e-4 per row)")
    depth = 1e-6
    r_bad = R * depth / (depth + 1e-6)                                      # R_fan = ... / (D0 x depth): a depth wrong by 1e-6 m halves it
    check(g4(rows_for(r_bad), P, R, 1)["verdict"] == FAIL, "G4 mutated: R written with a depth wrong by 1e-6 m")
    check(g4(rows_for(R * (1 + 1e-5)), P, R, 1)["verdict"] == FAIL, "G4 mutated: R off by 1e-5 relative")
    check(g4(rows_for(R, dq=2e-6 * P), P, R, 1)["verdict"] == FAIL, "G4 mutated: p_in off by 2e-6 of P")
    check(g4(rows_for(R, dq=5e-7 * P), P, R, 1)["verdict"] == PASS, "G4 good: p_in off by 5e-7 of P is inside the 1e-6 line")
    check(g4(rows_for(R), P, R, None)["verdict"] == INCOMPLETE and g4(rows_for(R), P, R, 5)["verdict"] == INCOMPLETE, "G4: an unfixed or out-of-range offset is INCOMPLETE")
    # -- G5 --
    A = 5.8333e-11
    check(g5(-1.004e-2 * A, A)["verdict"] == PASS and g5(-1.02e-2 * A, A)["verdict"] == PASS, "G5 good: v_bar at the target and +1.6%")
    check(g5(-1.05e-2 * A, A)["verdict"] == FAIL and g5(-0.95e-2 * A, A)["verdict"] == FAIL, "G5 mutated: v_bar +4.6% and -5.4%")
    # -- the drive of a fanPressure child --
    pt = _p_text()
    check(fan_drive(_card(), pt)["q0_m3_s"] == 5.86e-13, "fan_drive: Q0 and p_in from a filled card")
    refused(lambda: fan_drive(None, pt), "fan_drive refuses no card")
    refused(lambda: fan_drive(_card(q0=None), pt), "fan_drive refuses an unfilled card (Q0 null)")
    refused(lambda: fan_drive(_card(), _p_text(P=6.5e-3)), "fan_drive refuses a card for another case (P differs)")
    check(inlet_is_fan(pt) and not inlet_is_fan("boundaryField { inlet { type fixedValue; value uniform 1; } }"), "inlet_is_fan tells fanPressure from fixedValue")
    # -- MM_LT: a CLOG, then each mutation --
    tt = [k * T / 10 for k in range(1, 8 * 10 + 1)]                         # 8 t_tr
    qlt = [(t, -q0 * (1.0 if t < 3 * T else 0.02)) for t in tt]
    steps = [(k * T / 200, 5e-6) for k in range(1, 8 * 200 + 1)]
    log = "".join(f"PHASE_CLOT_DT step={i} time={t!r} deltaT={d!r} x=1\n" for i, (t, d) in enumerate(steps, 1))
    log += "PHASE_CLOT_LAMBDA time=1e-06 step=1 G=7.41 clotCells=9 lambdaClot=1 lambdaDom=1\nPHASE_CLOT_S25_CONFIG timeScale=0.6662 networkReleaseTime=0.00022 networkViscosityTau=0.000982 x=1\n"
    good = {"q_series": qlt, "t_end": tt[-1], "speed": (1e-5, 1e-5, 3e-5), "pieces": 1, "t_contact": 2 * T, "core_median_dlam_sealed": 0.134, "distal_strain": 0.223, "J_min": 0.86,
            "core_rupt_cells_while_sealed": 0, "max_dg": 0.02, "clot_speed_max": 1.0e-2, "lambda_sealed": (6.738 / 7.411) * (1 - 0.02), "stall_before_contact": False, "rw_before_stall": None}
    r0 = lt_verdict(_card(), good, log)
    check(r0["verdict"] == "CLOG" and r0["complete"] and not r0["fails"], f"LT good: CLOG, complete, no FAIL (got {r0['verdict']} {r0['fails']} {r0['not_measured']})")
    mut = lambda **kw: lt_verdict(_card(), {**good, **kw}, log)
    check(mut(q_series=[(t, -q0 * (1.0 if t < 3 * T else 0.02)) for t in tt[:-35]], lambda_sealed=None)["verdict"] == "UNDECIDED", "LT mutated: Q/Q0 <= 0.05 for under 2 t_tr is UNDECIDED, never CLOG")
    check(mut(speed=(1e-4, 5e-5, 2e-4))["verdict"] == "UNDECIDED", "LT mutated: |V|+2SE = 0.02 v_bar (not stalled) is UNDECIDED")
    check(mut(t_contact=None)["verdict"] == "UNDECIDED", "LT mutated: no contact is never CLOG (class 5)")
    qsp = [(t, -q0 * (1.0 if t < 3 * T else 0.5)) for t in tt]
    r = mut(q_series=qsp, pieces=2, speed=(1e-3, 1e-4, 1.2e-3), lambda_sealed=(6.738 / 7.411) * 0.5)
    check(r["verdict"] == "SPLIT", f"LT: Q/Q0 0.5 with 2 pieces is SPLIT (got {r['verdict']} {r['fails']})")
    check(mut(q_series=qsp, pieces=1, speed=(1e-3, 1e-4, 1.2e-3), lambda_sealed=(6.738 / 7.411) * 0.5)["verdict"] == "UNDECIDED", "LT mutated: Q/Q0 0.5 with 1 piece is UNDECIDED")
    qmid = [(t, -q0 * (1.0 if t < 3 * T else 0.15)) for t in tt]
    r = mut(q_series=qmid, speed=(1e-3, 1e-4, 1.2e-3), lambda_sealed=(6.738 / 7.411) * 0.85)
    check(r["verdict"] == "UNDECIDED" and r["extend"], "LT: Q/Q0 0.15 at the end is UNDECIDED with the continuation flag")
    def at_q(qf, **kw):                                                     # a tail held at Q/Q0 = qf (the Lambda follows the sealed law)
        return mut(q_series=[(t, -q0 * (1.0 if t < 3 * T else qf)) for t in tt], lambda_sealed=(6.738 / 7.411) * (1 - qf), speed=(1e-5, 1e-5, 3e-5), **kw)
    check(at_q(0.04)["verdict"] == "CLOG" and at_q(0.06)["verdict"] == "UNDECIDED", "LT bracket: Q/Q0 0.04 held is CLOG, 0.06 held is UNDECIDED (the 0.05 line)")
    check(at_q(0.31, pieces=2)["verdict"] == "SPLIT" and at_q(0.29, pieces=2)["verdict"] == "UNDECIDED", "LT bracket: Q/Q0 0.31 with 2 pieces is SPLIT, 0.29 is UNDECIDED (the 0.3 line)")
    for key, val, frag in (("core_median_dlam_sealed", 0.20, "lambda1"), ("distal_strain", 0.04, "distal"), ("distal_strain", 0.41, "distal"), ("J_min", 0.76, "J "),
                           ("core_rupt_cells_while_sealed", 3, "core cells"), ("clot_speed_max", 2.1e-2, "clot speed"), ("lambda_sealed", 0.75, "Lambda")):
        r = mut(**{key: val})
        check(r["verdict"] == FAIL and any(frag in f for f in r["fails"]), f"LT FAIL list: {key} = {val}")
    check(mut(stall_before_contact=True, rw_before_stall=0.8)["verdict"] == FAIL and mut(stall_before_contact=True, rw_before_stall=0.1)["verdict"] == "CLOG",
          "LT FAIL list: a stall before contact with Rw 0.8 fails, with Rw 0.1 does not")
    check(mut(max_dg=0.4)["verdict"] == "CLOG" and mut(max_dg=0.4)["flags"], "LT: maxDg 0.4 is flagged ell-limited (mesh), not a FAIL")
    check(lt_verdict(_card(), good, log.replace("G=7.41", "G=3.7"))["verdict"] == FAIL, "LT FAIL list: the banner G is half the card's")
    check(lt_verdict(_card(), good, log.replace("timeScale=0.6662", "timeScale=8.333"))["verdict"] == FAIL, "LT FAIL list: the banner time scale is W_281's 8.333")
    check(lt_verdict(_card(), good, log + "PHASE_CLOT_DT step=999999 time=nan deltaT=nan x=1\n")["verdict"] == FAIL, "LT FAIL list: a NaN line")
    slow = ("".join(f"PHASE_CLOT_DT step={i} time={t!r} deltaT={(d if t < 2 * T else d / 20)!r} x=1\n" for i, (t, d) in enumerate(steps, 1)) + log[log.index("PHASE_CLOT_LAMBDA"):])
    r = lt_verdict(_card(), good, slow)
    check(r["verdict"] == FAIL and any(f.startswith("A4") for f in r["fails"]), "LT FAIL list: A4, the median dt after contact 1/20 of the pre-contact one")
    r = lt_verdict(_card(), {k: v for k, v in good.items() if k != "distal_strain"}, log)
    check(not r["complete"] and "distal_strain" in r["not_measured"], "LT: an unmeasured FAIL item is listed NOT_MEASURED, the verdict is not complete")
    refused(lambda: lt_verdict(_card(q0=None), good, log), "LT refuses a card without Q0")
    print("y_mm_gates self-test:", "PASS" if not bad else f"FAIL ({len(bad)})")
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--card")
    ap.add_argument("--steady")
    ap.add_argument("--gate")
    ap.add_argument("--lt")
    ap.add_argument("--lt-measures", help="JSON of the MM_LT field instruments (lt_verdict docstring); q_series is read from the case when absent")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    card = json.loads(Path(a.card).read_text()) if a.card else None
    rep, rc = {}, 0
    if a.steady:
        rep["steady"] = assess_dir(Path(a.steady), "steady")
    g1r = (rep.get("steady") or {}).get("gates", {}).get("G1", {})
    if a.gate:
        rep["gate"] = assess_dir(Path(a.gate), "gate", card, g1r.get("dp_dom"), steady_q=g1r.get("q_in_last"))
    if a.lt:
        m = json.loads(Path(a.lt_measures).read_text()) if a.lt_measures else {}
        m.setdefault("q_series", [[t, v] for t, v in read_dat(Path(a.lt), "inletFlux", "orientedSum(phi)")])
        log = (Path(a.lt) / "log.phaseClotAxisymmetricFluid").read_text(errors="replace")
        rep["lt"] = lt_verdict(card, {**m, "q_series": [tuple(x) for x in m["q_series"]]}, log)
    print(json.dumps(rep, indent=1, default=str))
    return 0 if all(v.get("verdict") in (PASS, "CLOG", "SPLIT", "UNDECIDED") for v in rep.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
