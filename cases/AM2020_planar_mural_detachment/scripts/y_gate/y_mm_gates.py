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
                    Y_MCA (design 2026-11-12 section 4, Amendment 1.6): a y_mca card's ymca_pending numbers and banner are read by limits() or Refused; WHOLE, SQUEEZE, the stalled wording and the outlet cut (ymca_calls)
                    + STEP 1 (design L138-142): Reader A flooredCells = 0 (PHASE_CLOT_PERMEABILITY, clotCells > 0, the pinned floor); Reader B the step-1 mass balance (continuity line, closure, the t = 0 row = the rebuilt phi,
                    the step-1 row not above Q0); y_mm_measures.py feeds the field instruments of s262 into `--lt-measures`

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
    "g3_split_abs": 2e-3, "g3_split_window_t_tr": 0.5, "g3_split_band": (0.55, 0.80),   # Y_MCA G3-split (design 2026-11-12 section 4 [RT04 C3], re-registered by Amendment 1.4: the matched-flow bracket, 2e-3 either side of it);
    # g3_split_band: Y_MCU's steady split (design 2026-11-12-case-y-mcu section 4 [RT03 C8]), read only with the card's g3_split_ref
    "g2_rel": 1e-4, "g3_rel": 0.02, "g4_rel_of_P": 1e-6, "g5_rel": 0.03, "g4_offsets": (0, 1, 2),
    "t_tr_sim_s": 5.810e-3,                    # D0_sim 58.333 um / v_bar_sim 1.004e-2 m/s (design section 2; y_mm_units t_tr_sim_s, asserted there to 1e-3)
    "v_bar_sim_m_s": 1.004e-2,                 # 0.344 m/s x U_r 0.029186 (design section 2)
    "clog_q": 0.05, "clog_hold_t_tr": 2.0, "clog_v_over_vbar": 0.01, "split_q": 0.3, "split_pieces": 2,          # section 4 verdicts [RT08 #1]
    "extend_q_lo": 0.05, "extend_q_hi": 0.3,                                                                      # section 3, the continuation window
    "dlam_core_sealed_max": 0.19, "distal_strain_min": 0.05, "distal_strain_max": 0.40, "J_min_floor": 0.76,     # section 4 FAIL list
    "plug_speed_ratio_max": 1.05,              # S31 section 7 / S32 section 7.2 (registered 2026-11-16): the body's speed in a daughter over that daughter's mean flow speed (OI-128; y_mm_measures.plug_speed_ratio)
    "speed_over_vbar_max": 2.0, "lambda_rel": 0.05, "dg_mesh_limited": 0.3, "a4_window_t_tr": 2.0, "a4_ratio": 0.1, "rw_stall": 0.5,
    "banner_rel": 1e-3,                        # G, timeScale, taus against the card: the generator's literals (G 7.41 vs 7.4108) agree to 1.1e-4
    # MM_LT step 1 (design L138-142; docket 20261110-2302, 05-case-engineer-1.md: every number measured on the returned MM_GATE 20261110-225511)
    "perm_floor": 1e-20, "perm_floor_rel": 1e-6,   # design section 5 item 3 (permeabilityFloor 1e-20); the gate's log prints floor=9.9999999999999995e-21; flooredCells must be 0
    "step1_cont_max": 1e-15,                   # sum local and |global| of `time step continuity errors` at step 1: MM_GATE settled 3.0e-17, its own cold-started step 1 8.03e-17 (12x margin); a diverging run is >= 1e-9
    "step1_closure_max": 1e-12,                # |Q_in + Q_d1 + Q_d2| / |Q_in| at the step-1 row: MM_GATE 2.6e-14 at step 1 (3.9e-3 at t = 0), median 2.6e-16; s262 DRY_CLOSURE is the same 1e-12
    "step1_q_rel": 3e-4,                       # |Q| of the t = 0 row (the rebuilt phi) and an UPPER bound on the step-1 row, relative to the card's Q0: expected 7.8e-5 (phi rebuilt from the 0.0174 U), failure example 8.6e-3
    "step1_rebuild_rel": 1e-12,                # the t = 0 row against sum(U_owner . Sf) of 0/U: MM_GATE's agrees to all 17 digits (0), 100x margin over summation round-off at writePrecision 17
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


G3_FORMS = ("dp", "split")      # the card's gates.g3: "dp" (y_mm, Amendment 3.1 C2; the default when the card has no gates block) or "split" (y_mca, design 2026-11-12 section 4)


G3_SERIES = ("y_mm", "y_mca", "y_mcu")      # the card's optional `series`; y_mcu must carry gates.g3_split_ref (design 2026-11-12-case-y-mcu section 4 [RT03 C7])


def g3_split_ref(card):
    """the re-registered G3-split's flow-independent reference s_ref (design 2026-11-12-case-y-mcu section 4): the card's gates.g3_split_ref, a number in (0, 1). None = the y_mm / y_mca form
    (reference 0.5, Amendment 1.4 of design 2026-11-12-case-y-mca, its output unchanged). A y_mcu card without it, an unknown series, or a value that is not a number in (0, 1) is Refused."""
    c = card or {}
    series = c.get("series")
    if series is not None and series not in G3_SERIES:
        raise Refused(f"card series is {series!r}, not one of {G3_SERIES}")
    ref = (c.get("gates") or {}).get("g3_split_ref")
    if ref is None:
        if series == "y_mcu":
            raise Refused("a y_mcu card must carry gates.g3_split_ref (design 2026-11-12-case-y-mcu section 4: the unequal daughters' Poiseuille split; 0.5 is not defaulted for it)")
        return None
    if isinstance(ref, bool) or not isinstance(ref, (int, float)) or not math.isfinite(ref) or not 0.0 < ref < 1.0:
        raise Refused(f"card gates.g3_split_ref {ref!r} is not a number in (0, 1)")
    return float(ref)


def g3_form(card) -> str:
    form = ((card or {}).get("gates") or {}).get("g3", "dp")
    if form not in G3_FORMS:
        raise Refused(f"card gates.g3 is {form!r}, not one of {G3_FORMS}")
    return form


YMCA_KEYS = ("core_median_dlam_sealed_max", "distal_strain_band", "whole_ruptured_fraction_max", "squeeze_centroid_offset_d0", "squeeze_front_speed_d0_per_t_tr",
             "front_stalled_d0_per_t_tr", "outlet_rule_d0")          # the card's ymca_pending block (design 2026-11-12 section 4, Amendment 1.6)
YMCA_BANNER = ("G_sim_pa", "E1_sim_pa", "E2_sim_pa", "time_scale", "network_release_s", "network_viscosity_tau_s")   # Amendment 1.2: the banner the y_mca card carries
YMCU_KEYS = ("daughter_median_dlam_max", "pass_rupt_fraction_max", "pass_smaller_content_max", "falsify_smaller_content_min", "falsify_pieces_min")
# the y_mcu card's `ymcu` block (design 2026-11-12-case-y-mcu section 4 L72-88: 0.20, 0.05, 0.05, 0.50, 2); a y_mcu card (series y_mcu) without any of them is Refused


def is_ymca(card) -> bool:
    """a y_mca card: it carries ymca_pending, gates.g3 = split, or E1 / E2 in its banner (any one of them; a y_mm card carries none)"""
    c = card or {}
    return "ymca_pending" in c or g3_form(c) == "split" or any(k in (c.get("banner") or {}) for k in ("E1_sim_pa", "E2_sim_pa"))


def limits(card) -> dict:
    """the card-driven numbers of lt_verdict. A y_mm card keeps PINS (0.19, 5-40%); a y_mca card must carry every ymca_pending number and every banner value
    (finite numbers, the distal band two of them, low < high), else Refused: nothing is defaulted from PINS."""
    if not is_ymca(card):
        return {"core_max": PINS["dlam_core_sealed_max"], "distal": (PINS["distal_strain_min"], PINS["distal_strain_max"]), "ymca": None}
    num = lambda v: not isinstance(v, bool) and isinstance(v, (int, float)) and math.isfinite(v)
    y, bn = card.get("ymca_pending"), card.get("banner")
    for blk, d, keys in (("ymca_pending", y, [k for k in YMCA_KEYS if k != "distal_strain_band"]), ("banner", bn, YMCA_BANNER)):
        bad = keys if not isinstance(d, dict) else [k for k in keys if not num(d.get(k))]
        if bad:
            raise Refused(f"y_mca card {blk} lacks {bad} (design 2026-11-12 Amendment 1.6: read from the card, never defaulted)")
    band = y.get("distal_strain_band")
    if not (isinstance(band, list) and len(band) == 2 and all(num(v) for v in band) and band[0] < band[1]):
        raise Refused(f"y_mca card ymca_pending.distal_strain_band is {band!r}, not [low, high]")
    out = {"core_max": y["core_median_dlam_sealed_max"], "distal": (band[0], band[1]), "ymca": {k: y[k] for k in YMCA_KEYS}}
    if card.get("series") == "y_mcu":
        u = card.get("ymcu")
        bad = YMCU_KEYS if not isinstance(u, dict) else [k for k in YMCU_KEYS if not num(u.get(k))]
        if bad:
            raise Refused(f"y_mcu card ymcu lacks {bad} (design 2026-11-12-case-y-mcu section 4: MCU_S29's lines are read from the card, never defaulted)")
        out["ymcu"] = {k: u[k] for k in YMCU_KEYS}
    return out


def probe_items(lim: dict) -> tuple:
    """(key, bad, why) of the two card-driven FAIL items (design 2026-11-12 section 4: 0.065 replaces 0.19 for y_mca; the distal band [RT04 C1])"""
    cm, (lo, hi) = lim["core_max"], lim["distal"]
    return (("core_median_dlam_sealed", lambda v: v > cm, lambda v: f"sealed core-median lambda1 - 1 = {v:.3g} > {cm:g}"),
            ("distal_strain", lambda v: not lo <= v <= hi, lambda v: f"distal strain {v:.3g} outside {lo:g}-{hi:g}"))


def log_until(text: str, t: float) -> str:
    """the log up to the first `Time = ` block later than t (the outlet rule: nothing after the last scored frame is judged)"""
    m = next((m for m in re.finditer(r"(?m)^Time = ([-+0-9.eE]+)", text) if float(m.group(1)) > t + 1e-12), None)
    return text if m is None else text[:m.start()]


def ymca_calls(y: dict, m: dict, verdict: str, hold_t_tr: float, sp) -> dict:
    """design 2026-11-12 section 4 with the card's numbers (y = limits(card)['ymca']); None = NOT_MEASURED.
    WHOLE = pieces 1 AND rupt_fraction_end <= max AND core_rupt_cells_end 0. SQUEEZE = |centroid_y_D0| > offset AND the front of the daughter on the centroid's side
    advancing faster than the speed (front_slope_D0_per_t_tr, final window). The wording: UNDECIDED, Q/Q0 <= 0.05 held 2 t_tr, every front slower than the stall
    line, and the centroid clause (|V| + 2 SE < 0.01 v_bar) failing."""
    pc, rf, cr = m.get("pieces"), m.get("rupt_fraction_end"), m.get("core_rupt_cells_end")
    whole = None if None in (pc, rf, cr) else (pc == 1 and rf <= y["whole_ruptured_fraction_max"] and cr == 0)
    cy, fs = m.get("centroid_y_D0"), m.get("front_slope_D0_per_t_tr") or [None, None]
    k = None if cy is None else (1 if cy > 0 else 2)
    sk = fs[k - 1] if k else None
    squeeze = None if sk is None else (abs(cy) > y["squeeze_centroid_offset_d0"] and sk > y["squeeze_front_speed_d0_per_t_tr"])
    moving = [abs(s) for s in fs if s is not None]
    stalled = bool(moving) and max(moving) < y["front_stalled_d0_per_t_tr"]
    wording = (verdict == "UNDECIDED" and hold_t_tr >= PINS["clog_hold_t_tr"] and stalled and sp is not None
               and not sp[2] < PINS["clog_v_over_vbar"] * PINS["v_bar_sim_m_s"])
    words = [verdict] + (["WHOLE (the whole clot stuck)" if verdict == "CLOG" else "WHOLE"] if whole else []) + ([f"SQUEEZE into daughter {k}"] if squeeze else []) \
        + (["sealed, front stalled, rear compacting"] if wording else [])
    return {"whole": whole, "squeeze": squeeze, "squeeze_daughter": k if squeeze else None, "front_stalled": stalled, "stalled_wording": wording, "text": "; ".join(words)}


def ymcu_calls(u: dict, m: dict, verdict: str, calls: dict) -> dict:
    """MCU_S29 (design 2026-11-12-case-y-mcu section 4 L72-81) with the card's numbers (u = limits(card)['ymcu']); daughter 1 is the larger (+42.9 deg), 2 the smaller.
    predicted: the passage clauses (True / False / None = NOT_MEASURED); met = False if any is False, None if any is None. falsified_by: the falsifiers, a RESULT (the model is
    fine), never a FAIL. Amendment 3: 'on the apex side' (L76) is descriptive, not a clause (3.6); 'a lobe torn into the smaller daughter' (L80) = content in the smaller
    daughter at the last scored frame > pass_smaller_content_max AND rupt_fraction_end > pass_rupt_fraction_max (3.7); the core-rupture line (L85) is a RESULT flag with its
    population, never a FAIL (3.8): daughter_core_rupt = {new, pairs [t0, t1, new, eligible], result}, result None (NOT_MEASURED) when no pair has an eligible cell.
    The in-daughter core clause (L76) is not a predicted clause (3.12): no_core_rupture already judges every core cell, and the flag above reports the daughter."""
    cd = m.get("content_daughter_end") or [None, None]
    pc, rf, cr = m.get("pieces"), m.get("rupt_fraction_end"), m.get("daughter_core_rupt_new")
    nn = lambda v, fn: None if v is None else fn(v)
    pred = {"squeeze_into_daughter_1": nn(calls["squeeze"], lambda s: s is True and calls["squeeze_daughter"] == 1),
            "one_piece": nn(pc, lambda v: v == 1),
            "rupt_fraction_at_most": nn(rf, lambda v: v <= u["pass_rupt_fraction_max"]),
            "no_core_rupture": nn(m.get("core_rupt_cells_end"), lambda v: v == 0),
            "smaller_content_below": nn(cd[1], lambda v: v < u["pass_smaller_content_max"])}
    and3 = lambda *xs: False if any(x is False for x in xs) else (None if any(x is None for x in xs) else True)
    vals = list(pred.values())
    met = False if any(v is False for v in vals) else (None if any(v is None for v in vals) else True)
    fals = {"clog_and_whole": (None if calls["whole"] is None else calls["whole"] is True) if verdict == "CLOG" else False,
            "pieces_at_least": nn(pc, lambda v: v >= u["falsify_pieces_min"]),
            "smaller_content_above": nn(cd[1], lambda v: v > u["falsify_smaller_content_min"]),
            "lobe_torn_into_smaller": and3(nn(cd[1], lambda v: v > u["pass_smaller_content_max"]), nn(rf, lambda v: v > u["pass_rupt_fraction_max"]))}
    hit = [k for k, v in fals.items() if v is True]
    text = (f"RESULT: the call is falsified ({', '.join(hit)})" if hit else
            {True: "the predicted passage is met", False: "the predicted passage is not met", None: "the predicted passage is NOT_MEASURED"}[met])
    return {"predicted": pred, "predicted_met": met, "falsified_by": hit, "falsifiers": fals, "daughter_median_dlam_logged": m.get("daughter_median_dlam"),
            "daughter_median_frames": m.get("daughter_median_frames"), "content_daughter_end": m.get("content_daughter_end"), "content_daughter_max": m.get("content_daughter_max"),
            "J_min_logged": m.get("J_min"), "text": text, "daughter_core_rupt": {"new": cr, "pairs": (m.get("probe_detail") or {}).get("daughter_core_rupt_pairs"),
                                                                   "result": nn(cr, lambda v: v > 0)}}


def g3_split(split_gate: list, split_steady, q_gate=None, q_steady=None, t_tr: float = PINS["t_tr_sim_s"], s_ref=None) -> dict:
    """Y_MCA G3-split (design 2026-11-12 Amendment 1.4): split_gate [(t, q_d1/q_in)] of the gate (ratio_series), split_steady the steady child's last split (g1 split_last, the same ratio),
    q_gate / q_steady the two children's last Q_inlet rows (as G3). s = |q_d1/q_in| (the zone's orientation is not assumed; a sign that differs between the two children is FAIL), the gate's s is
    its mean over the final 0.5 t_tr; r = |q_gate|/|q_steady|, a = s_steady - 0.5. PASS iff s_gate - 0.5 lies in [min(a, a r^2) - 2e-3, max(a, a r^2) + 2e-3] (the split's dependence on the
    flow bracketed between none and quadratic). Fewer than 0.5 t_tr of rows, no steady value or no flows is INCOMPLETE; a NaN or a zero Q_steady is FAIL.
    s_ref given (Y_MCU, design 2026-11-12-case-y-mcu section 4, the card's g3_split_ref): a = s_steady - s_ref and s_gate - s_ref is bracketed as above, AND |a| |r^2 - 1| <= 2e-3 [RT03 C6],
    AND s_steady lies in PINS g3_split_band [RT03 C8]; otherwise FAIL. s_ref None keeps the y_mca form above with its output unchanged."""
    out = {"gate": "G3-split", "split_steady": split_steady, "q_gate": q_gate, "q_steady": q_steady, "limit_abs": PINS["g3_split_abs"]}
    if split_steady is None or q_gate is None or q_steady is None or len(split_gate) < 2 or split_gate[-1][0] - split_gate[0][0] < PINS["g3_split_window_t_tr"] * t_tr:
        return {**out, "verdict": INCOMPLETE, "why": "no steady split or Q_inlet, no gate Q_inlet, or fewer than 0.5 t_tr of gate rows"}
    t_end = split_gate[-1][0]
    win = [v for t, v in split_gate if t >= t_end - PINS["g3_split_window_t_tr"] * t_tr - 1e-12 * t_end]
    if any(math.isnan(v) for v in win) or any(math.isnan(v) for v in (split_steady, q_gate, q_steady)) or not q_steady:
        return {**out, "verdict": FAIL, "why": "a NaN split (a zero Q_inlet row) or flow, or a zero steady Q_inlet: no matched-flow reference"}
    mean = sum(win) / len(win)
    if mean * split_steady <= 0.0:
        return {**out, "split_gate_mean": mean, "verdict": FAIL, "why": f"the daughter-1 split changed sign (or is zero) between the steady ({split_steady:.6g}) and the gate ({mean:.6g})"}
    ref = 0.5 if s_ref is None else s_ref
    r, a = abs(q_gate) / abs(q_steady), abs(split_steady) - ref
    d, lim = abs(mean) - ref, PINS["g3_split_abs"]
    lo, hi = min(a, a * r * r) - lim, max(a, a * r * r) + lim
    out.update(split_gate_mean=mean, r_flow=r, a=a, d=d, lo=lo, hi=hi)
    if s_ref is not None:
        cap, (b_lo, b_hi) = abs(a) * abs(r * r - 1.0), PINS["g3_split_band"]
        out.update(s_ref=s_ref, cap=cap, band=[b_lo, b_hi])
        why = [f"s_gate - s_ref = {d:.6g} at flow ratio r {r:.6g}, a = s_steady - s_ref = {a:.6g} (s_ref {s_ref:g}): allowed [{lo:.6g}, {hi:.6g}]"]
        bad = [] if lo <= d <= hi else ["outside the bracket"]
        if not cap <= lim:
            bad.append(f"|a| |r^2 - 1| = {cap:.3g} > {lim:g} (the flows differ too much for the bracket to judge)")
        if not b_lo <= abs(split_steady) <= b_hi:
            bad.append(f"the steady split {abs(split_steady):.6g} is outside [{b_lo:g}, {b_hi:g}] (swapped outlets or equal widths)")
        return {**out, "verdict": FAIL if bad else PASS, "why": "; ".join(why + bad)}
    return {**out, "verdict": PASS if lo <= d <= hi else FAIL,
            "why": f"s_gate - 0.5 = {d:.6g} at flow ratio r {r:.6g}, a = s_steady - 0.5 = {a:.6g}: allowed [{lo:.6g}, {hi:.6g}] (min(a, a r^2) - {lim:g} .. max(a, a r^2) + {lim:g})"}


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
    """series {'q_in','p_in','u2_in'} (inletFlux sum(phi), inletP, inletU2); Q = -sum(phi) (fanPressure: sign -1 for `direction in`); the identity at every row t > 0 after `offset` rows.
    p(n) pairs with Q AND U2 of row n - offset: fanPressure is evaluated in p.correctBoundaryConditions() before phi and U are updated (docket 20261110-2302, 02 section 1)."""
    out = {"gate": "G4", "offset": offset}
    if offset not in PINS["g4_offsets"]:
        return {**out, "verdict": INCOMPLETE, "why": f"row offset {offset!r} is not fixed (0, 1 or 2): the dry run fixes it (card `g4_row_offset`)"}
    rows = [r for r in join(series, ("q_in", "p_in", "u2_in")) if r[0] > 0]
    if len(rows) <= offset + 1:
        return {**out, "verdict": INCOMPLETE, "why": "too few rows"}
    errs = [abs(p + 0.5 * rows[i - offset][3] - (p_m2_s2 - r_fan * (-rows[i - offset][1]))) / abs(p_m2_s2) for i, (_, _q, p, _u2) in enumerate(rows) if i >= offset]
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


def step1_block(log_text: str, q_series: list):
    """the text of the FIRST `Time = ` block of the log when it is the run's step 1 (its time is the first inletFlux row after t = 0, 1e-6 relative); else None (a restarted session's log, or no rows)"""
    blocks = re.split(r"(?m)^Time = ", log_text)
    t1 = next((t for t, _ in q_series if t > 0), None)
    if len(blocks) < 2 or t1 is None:
        return None
    t = re.match(r"\s*([-+0-9.eE]+)", blocks[1])
    return blocks[1] if t and math.isclose(float(t.group(1)), t1, rel_tol=1e-6) else None


def step1_floor(blk: str):
    """Reader A -> (PASS | FAIL | NOT_MEASURED, why): every PHASE_CLOT_PERMEABILITY line of step 1 (the solver prints two) shows clotCells > 0, flooredCells = 0 and the pinned floor.
    A line is the only evidence: none is NOT_MEASURED; clotCells = 0 is FAIL (a clot-free line says flooredCells=0 of nothing: MM_GATE's does)."""
    rows = [dict(re.findall(r"(\w+)=(\S+)", ln)) for ln in re.findall(r"^PHASE_CLOT_PERMEABILITY .*$", blk, re.M)]
    if not rows or any(k not in r for r in rows for k in ("clotCells", "flooredCells", "floor")):
        return NOT_MEASURED, "no PHASE_CLOT_PERMEABILITY line carrying clotCells, flooredCells and floor in step 1"
    cc, fl, fv = (max(float(r[k]) for r in rows) for k in ("clotCells", "flooredCells", "floor"))
    if not all(math.isclose(float(r["floor"]), PINS["perm_floor"], rel_tol=PINS["perm_floor_rel"]) for r in rows):
        return FAIL, f"permeability floor {fv:.6g} is not the pinned {PINS['perm_floor']:g}"
    if min(float(r["clotCells"]) for r in rows) <= 0:
        return FAIL, "clotCells = 0 at step 1: no clot in the solver, flooredCells = 0 is vacuous"
    return (PASS, f"flooredCells 0 of {cc:.0f} clot cells at step 1") if fl == 0 else (FAIL, f"flooredCells {fl:.0f} of {cc:.0f} clot cells at step 1 (limit 0)")


def step1_continuity(blk: str):
    """Reader B, the solver's own line -> (PASS | FAIL | NOT_MEASURED, why, worst): sum local and |global| of `time step continuity errors` at step 1 below the pin (a NaN fails)"""
    rows = [(float(a), abs(float(b))) for a, b in re.findall(r"^time step continuity errors : sum local = (\S+), global = (\S+)", blk, re.M)]
    if not rows:
        return NOT_MEASURED, "no `time step continuity errors` line in step 1", None
    worst = max(max(r) for r in rows) if all(math.isfinite(x) for r in rows for x in r) else math.nan
    ok = worst <= PINS["step1_cont_max"]                                            # NaN compares False
    return (PASS if ok else FAIL), f"step-1 continuity error {worst:.3g} (limit {PINS['step1_cont_max']:g})", worst


def step1_closure(q_in: list, q_d1: list, q_d2: list):
    """|Q_in + Q_d1 + Q_d2| / |Q_in| at the first row after t = 0 (the step-1 mass balance of the whole domain); None when a series is missing there or Q_in is 0"""
    rows = [r for r in join({"i": q_in, "a": q_d1, "b": q_d2}, ("i", "a", "b")) if r[0] > 0]
    return abs(rows[0][1] + rows[0][2] + rows[0][3]) / abs(rows[0][1]) if rows and rows[0][1] else None


def lt_verdict(card: dict, m: dict, log_text: str = "") -> dict:
    """card: load_card(...) with drive.Q0_m3_s; m: the measures (None / absent = NOT_MEASURED):
         q_series [(t, Q_inlet)] (the t = 0 row and the step-1 row included), t_end, speed (|V|, SE, |V|+2SE) over the final window [m/s], pieces, t_contact,
         core_median_dlam_sealed, distal_strain, J_min, core_rupt_cells_while_sealed, max_dg, clot_speed_max, lambda_sealed,
         stall_before_contact (bool), rw_before_stall, closure_step1 (step1_closure), q_rebuild_pred (sum U_owner . Sf of 0/U: what the solver's rebuilt phi gives at the inlet),
         no_contact (True ONLY when the adapter saw frames with clot content and none touched the apex: design L87 "A1': no contact means class 5, never clogged" makes 'no contact' a measured class,
         so a null t_contact is NOT_MEASURED unless this flag is set; speed and pieces are NOT_MEASURED when null), probe_detail (logged under logged.probes, never judged).
       STEP 1 (design L138-142): the first `Time = ` block of the log must be the run's step 1 (step1_block), else its clauses are NOT_MEASURED: floored_cells_step1 (step1_floor), step1_continuity,
         step1_closure, step1_q_t0 (the t = 0 row within 3e-4 of the card's Q0), step1_q_rebuild (the t = 0 row = q_rebuild_pred to 1e-12: phi IS rebuilt from the copied U), step1_q_row (the step-1 row
         not ABOVE the card's Q0 by 3e-4: a resistive clot cannot add flow; the lower side is the clot's own kinematic seal and is only logged).
       -> {'verdict': FAIL | CLOG | SPLIT | UNDECIDED, 'fails': [...], 'not_measured': [...], 'complete': bool, 'extend': bool, 'logged': {...}}"""
    card = load_card(card, need=("drive.Q0_m3_s",))
    d = card["drive"]
    lim = limits(card)                                                       # y_mca: the card's numbers or Refused (Amendment 1.6)
    y, o, u = lim["ymca"], m.get("outlet_rule"), lim.get("ymcu")
    if (m.get("series") == "y_mcu") != (u is not None):
        raise Refused(f"the measures are of a {m.get('series') or 'y_mm / y_mca'} case and the card is " + ("y_mcu" if u else "not y_mcu") + ": MCU_S29 is scored only with a y_mcu card")
    if y and o is not None and not math.isclose(o.get("d0", math.nan), y["outlet_rule_d0"], rel_tol=1e-12):
        raise Refused(f"the measures applied the outlet rule at {o.get('d0')!r} D0, the card says {y['outlet_rule_d0']!r} D0")
    cut = (o or {}).get("t_cut") if y else None                              # the outlet rule: the log and Q after the last scored frame are not judged
    if cut is not None:
        log_text = log_until(log_text, cut)
    q0, vbar, t_tr = abs(d["Q0_m3_s"]), PINS["v_bar_sim_m_s"], PINS["t_tr_sim_s"]
    qs = [(t, abs(q) / q0) for t, q in m.get("q_series") or [] if cut is None or t <= cut + 1e-12]
    fails, nm = [], []
    if y and o is None:
        nm.append("outlet_rule")

    def item(key, bad, why):
        v = m.get(key)
        if v is None:
            nm.append(key)
        elif isinstance(v, float) and not math.isfinite(v):                    # NaN compares False everywhere, so `bad` alone would pass it (docket 09 defect 10)
            fails.append(f"{key}: {v} is not finite")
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
        # Y_MCA (design 2026-11-12 section 4, Amendment 1.2): a card whose banner carries E1_sim_pa / E2_sim_pa is judged on the solver's ltE1 / ltE2 against them and on G = E1/2
        if "E1_sim_pa" in bn or "E2_sim_pa" in bn:
            if "E1_sim_pa" not in bn or "E2_sim_pa" not in bn:
                raise Refused("card banner: E1_sim_pa and E2_sim_pa come together (design 2026-11-12 Amendment 1.2)")
            le = re.search(r"^PHASE_CLOT_S25_CONFIG .*?\bltE1=(\S+) ltE2=(\S+)", log_text, re.M)
            if not le:
                nm.append("banner_E")
            else:
                e1, e2 = float(le.group(1)), float(le.group(2))
                for k, got, w in (("E1", e1, bn["E1_sim_pa"]), ("E2", e2, bn["E2_sim_pa"]), ("G", float(gl[0]), e1 / 2.0)):
                    if not math.isclose(got, w, rel_tol=rel):
                        fails.append(f"banner {k} {got:.6g} is not {'E1/2' if k == 'G' else 'the card' + chr(39) + 's'} {w:.6g}")
    for key, bad, why in probe_items(lim):
        item(key, bad, why)
    if not u:                                                                # y_mcu: J <= 0.76 is UNABLE TO FAIL (be rescaled to det 1, OI-107): logged in ymcu, not judged
        item("J_min", lambda v: v <= PINS["J_min_floor"], lambda v: f"J {v:.3g} <= 0.76")
    else:
        item("daughter_median_dlam", lambda v: v > u["daughter_median_dlam_max"],
             lambda v: f"median lambda1 - 1 of the body in the straight larger daughter {v:.3g} > {u['daughter_median_dlam_max']:g}")
        # daughter_core_rupt_new is a RESULT flag (Amendment 3.8: it could not fail and could fail falsely), reported in ymcu, never a FAIL item
    item("core_rupt_cells_while_sealed", lambda v: v > 0, lambda v: f"{v} core cells flagged ruptured (lambda1 reached lambda_c) while sealed")
    item("clot_speed_max", lambda v: v > PINS["speed_over_vbar_max"] * vbar, lambda v: f"clot speed {v:.3g} m/s > 2 v_bar")
    if m.get("plug_speed_ratio") is not None:                                # S33: judged where the body is in a daughter (y_mca / y_mcu measures); None = not judged there, never INCOMPLETE (S32 7.2: 'not judged' with the body in the parent)
        psr = m["plug_speed_ratio"]
        if not math.isfinite(psr):
            fails.append(f"plug_speed_ratio: {psr} is not finite")
        elif psr > PINS["plug_speed_ratio_max"]:
            fails.append(f"plug_speed_ratio: the body moves at {psr:.4g} times its daughter's mean flow speed > {PINS['plug_speed_ratio_max']:g}")
    item("stall_before_contact", lambda v: bool(v) and (m.get("rw_before_stall") is None or m["rw_before_stall"] > PINS["rw_stall"]),
         lambda v: f"a stall before contact with Rw {m.get('rw_before_stall')}")
    if re.search(r"(?im)^PHASE_CLOT_\w+ .*=-?(nan|inf)\b", log_text):
        fails.append("a NaN / inf in a PHASE_CLOT_ line")
    elif not log_text:
        nm.append("nan_scan")
    s1 = {}                                                                  # step 1 (the clauses are listed in the docstring); every clause is NOT_MEASURED unless its own evidence is present
    blk = step1_block(log_text, m.get("q_series") or [])
    rows = sorted((t, abs(q) / q0) for t, q in m.get("q_series") or [])       # |Q| / Q0, the card's Q0 = MM_GATE's last row
    r0 = next((v for t, v in rows if t == 0), None)
    r1 = next((v for t, v in rows if t > 0), None)

    def clause(key, verdict, why):
        if verdict == NOT_MEASURED:
            nm.append(key)
        elif verdict == FAIL:
            fails.append(f"{key}: {why}")
    for key, fn in (("floored_cells_step1", step1_floor), ("step1_continuity", step1_continuity)):
        v, why, *worst = fn(blk) if blk else (NOT_MEASURED, "", None)
        clause(key, v, why)
        s1[key] = {"verdict": v, "why": why, **({"worst": worst[0]} if worst else {})}
    cl = m.get("closure_step1")
    clause("step1_closure", NOT_MEASURED if cl is None or not blk else (PASS if cl <= PINS["step1_closure_max"] else FAIL), f"|Q_in + Q_d1 + Q_d2| / |Q_in| = {cl:.3g} at the step-1 row (limit {PINS['step1_closure_max']:g})" if cl is not None else "")
    s1["closure"] = cl
    ds = {}
    ds["t0"] = abs(r0 - 1.0) if r0 is not None else None
    ds["row1_above"] = r1 - 1.0 if r1 is not None else None
    clause("step1_q_t0", NOT_MEASURED if ds["t0"] is None or not blk else (PASS if ds["t0"] <= PINS["step1_q_rel"] else FAIL),
           f"the t = 0 row is {r0 if r0 is None else format(r0, '.6g')} of the card's Q0 (limit +-{PINS['step1_q_rel']:g}): the seed's flow did not carry into the rebuilt phi")
    clause("step1_q_row", NOT_MEASURED if ds["row1_above"] is None or not blk else (PASS if ds["row1_above"] <= PINS["step1_q_rel"] else FAIL),
           f"the step-1 row is {r1 if r1 is None else format(r1, '.6g')} of the card's Q0, ABOVE it by more than {PINS['step1_q_rel']:g} (a clot cannot add flow)")
    pred = m.get("q_rebuild_pred")
    rb = abs(abs(next((q for t, q in m.get("q_series") or [] if t == 0), math.nan)) - abs(pred)) / abs(pred) if pred else None
    clause("step1_q_rebuild", NOT_MEASURED if rb is None or r0 is None or not blk else (PASS if rb <= PINS["step1_rebuild_rel"] else FAIL),
           f"the t = 0 row differs from sum(U_owner . Sf) of 0/U by {rb if rb is None else format(rb, '.3g')} (limit {PINS['step1_rebuild_rel']:g}): phi was not rebuilt from the copied U")
    s1.update(q_t0_over_q0=r0, q_step1_over_q0=r1, rebuild_rel=rb)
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
    for key in ("speed", "pieces"):                                           # D3 (docket 07): a null clot measure can not be `complete`
        if m.get(key) is None:
            nm.append(key)
    if m.get("t_contact") is None and not m.get("no_contact"):                # design L87: no contact is a measured class (5), so only an explicit no_contact flag stands for it
        nm.append("t_contact")
    elif m.get("t_contact") is not None and m.get("no_contact"):
        fails.append(f"t_contact {m['t_contact']} and no_contact set together: the adapter's contact measure contradicts itself")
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
    calls = ymca_calls(y, m, verdict, q_tail / t_tr, sp) if y else None
    for key in ("whole", "squeeze"):
        if calls and calls[key] is None:
            nm.append(key)
    if u and m.get("content_daughter_end") is None:
        nm.append("content_daughter_end")
    out = {"verdict": verdict, "fails": fails, "not_measured": nm, "complete": not nm, "flags": flags,
           "extend": verdict == "UNDECIDED" and q_end is not None and (PINS["extend_q_lo"] < q_end <= PINS["extend_q_hi"] or rising),
           "logged": {"min_q_inlet_signed": min((q for _, q in m.get("q_series") or []), default=None), "q_over_q0_end": q_end, "q_hold_t_tr": q_tail / t_tr if qs else None,
                      "step1": s1, "probes": m.get("probe_detail"), "class_note": "B86 classes (A1': no contact is class 5); logged, not judged"}}
    if "plug_speed_ratio" in m:                                              # only the y_mca / y_mcu measures carry it, so a y_mm verdict is unchanged key for key
        out["logged"]["plug_speed_ratio"] = m["plug_speed_ratio"]
    if y:                                                                    # y_mca only, so a y_mm verdict is unchanged key for key
        out["ymca"] = {**calls, "outlet_rule": o, "contact_layer_median": m.get("contact_layer_median"), "limits": y}
    if u:
        out["ymcu"] = {**ymcu_calls(u, m, verdict, calls), "limits": u}
    return out


# ---- one returned case -------------------------------------------------------------------------------------------------------------------------------------------------
def read_gate_series(case: Path) -> dict:
    s = {"q_in": read_dat(case, "inletFlux", "orientedSum(phi)"), "p_in": read_dat(case, "inletP", "areaAverage(p)"), "p_out": read_dat(case, "outletP", "areaAverage(p)")}
    for k in ("q_d1", "q_d2"):
        s[k] = read_dat(case, FLUX_NAMES[k], "orientedSum(phi)")
    s["u2_in"] = read_dat(case, "inletU2", "areaAverage(magSqrU)")
    return s


def assess_dir(case: Path, role: str, card=None, steady_dp=None, offset=None, steady_q=None, steady_split=None) -> dict:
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
        if g3_form(card) == "split":
            out["gates"]["G3"] = g3_split(ratio_series(s["q_in"], s["q_d1"]), steady_split, q_last, steady_q, s_ref=g3_split_ref(card))
        else:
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


def closure_fixture() -> bool:
    qi = [(0.0, -5.8338e-13), (6e-6, -5.8863e-13), (1.2e-5, -5.8864e-13)]
    q1 = [(0.0, 2.9e-13), (6e-6, 2.94315e-13), (1.2e-5, 2.9432e-13)]
    q2 = [(0.0, 2.9e-13), (6e-6, 2.94315e-13 + 1.5e-26), (1.2e-5, 2.9432e-13)]
    got = step1_closure(qi, q1, q2)                                          # the t = 0 row (closure 3.9e-3 here) is skipped; row 2 closes to 1.5e-26 / 5.8863e-13 = 2.55e-14
    return got is not None and math.isclose(got, 1.5e-26 / 5.8863e-13, rel_tol=1e-3) and step1_closure(qi, q1[:1], q2) is None and step1_closure([(0.0, 0.0), (6e-6, 0.0)], q1, q2) is None


def _mca_card(**pending) -> dict:
    """a filled y_mca card: _card() + gates.g3 split + the Amendment 1.2 banner + ymca_pending (the docket template's numbers, overridable)"""
    c = _card()
    c["gates"] = {"g3": "split"}
    c["banner"].update(G_sim_pa=24.958481611681997, E1_sim_pa=49.91696322336399, E2_sim_pa=29.80673838452597)
    c["ymca_pending"] = {"core_median_dlam_sealed_max": 0.065, "distal_strain_band": [0.05, 0.40], "whole_ruptured_fraction_max": 0.01, "squeeze_centroid_offset_d0": 0.1,
                         "squeeze_front_speed_d0_per_t_tr": 0.1, "front_stalled_d0_per_t_tr": 0.02, "outlet_rule_d0": 1.0, **pending}
    return c


def _mcu_card(**lines) -> dict:
    """a filled y_mcu card: _mca_card() + series y_mcu + gates.g3_split_ref 0.7715 + the ymcu block (design 2026-11-12-case-y-mcu section 4's numbers, overridable)"""
    c = _mca_card()
    c["series"] = "y_mcu"
    c["gates"]["g3_split_ref"] = 0.7715
    c["ymcu"] = {"daughter_median_dlam_max": 0.20, "pass_rupt_fraction_max": 0.05, "pass_smaller_content_max": 0.05, "falsify_smaller_content_min": 0.50, "falsify_pieces_min": 2, **lines}
    return c


def ymcu_self_test(check, refused, mgood, elog, tt, q0) -> None:
    """MCU_S29's verdict lines (design 2026-11-12-case-y-mcu section 4 L72-88) on lt_verdict, read from the card: the predicted passage, the falsifiers (a RESULT), the two new
    FAIL lines and J logged, each with a fixture that passes and one that fails, and the card moving each line"""
    T = PINS["t_tr_sim_s"]
    qo = [(t, -q0 * (1.0 if t < 3 * T else 0.5)) for t in tt]                # an open vessel: the clot passes, nothing is sealed
    ok = {**mgood, "series": "y_mcu", "q_series": [(0.0, mgood["q_series"][0][1]), (6e-6, mgood["q_series"][1][1])] + qo, "lambda_sealed": None, "speed": (1e-3, 1e-4, 1.2e-3),
          "centroid_y_D0": 0.15, "front_slope_D0_per_t_tr": [0.15, 0.0], "pieces": 1, "rupt_fraction_end": 0.03, "core_rupt_cells_end": 0, "J_min": 0.5,
          "daughter_core_rupt_new": 0, "daughter_median_dlam": 0.08, "daughter_median_frames": 3, "content_daughter_end": [0.9, 0.02], "content_daughter_max": [0.9, 0.03]}
    v = lambda card=None, **kw: lt_verdict(card or _mcu_card(), {**ok, **kw}, elog)
    fail_of = lambda r, key: next((f for f in r["fails"] if f.startswith(key)), None)
    r = v()
    u = r["ymcu"]
    check(not r["fails"] and r["verdict"] == "UNDECIDED" and all(x is True for x in u["predicted"].values()) and "rupture_on_apex_side" not in u["predicted"] and u["predicted_met"] is True
          and u["text"] == "the predicted passage is met" and not u["falsified_by"] and u["daughter_median_dlam_logged"] == 0.08 and u["limits"]["daughter_median_dlam_max"] == 0.20,
          f"MCU_S29 passing: every predicted clause met ('on the apex side' is descriptive, Amendment 3.6, not a clause): predicted_met True, nothing falsified, no FAIL ({u['text']})")
    un = v(daughter_core_rupt_new=None)["ymcu"]
    check("no_core_rupture_in_straight_daughter" not in un["predicted"] and un["predicted_met"] is True and un["daughter_core_rupt"]["result"] is None,
          "the in-daughter core clause is not a predicted clause (Amendment 3.12): an unmeasured flag leaves predicted_met True and is reported NOT_MEASURED")
    check(not fail_of(r, "J_min") and u["J_min_logged"] == 0.5 and fail_of(lt_verdict(_mca_card(), {**{k: x for k, x in ok.items() if k != "series"}}, elog), "J_min"),
          "J on y_mcu: 0.5 is LOGGED, not judged (UNABLE TO FAIL, OI-107); a y_mca card still FAILS it")
    for k, x, want in (("squeeze_into_daughter_1", dict(centroid_y_D0=-0.15, front_slope_D0_per_t_tr=[0.0, 0.15]), False), ("one_piece", dict(pieces=2), False),
                       ("rupt_fraction_at_most", dict(rupt_fraction_end=0.051), False), ("no_core_rupture", dict(core_rupt_cells_end=1), False),
                       ("smaller_content_below", dict(content_daughter_end=[0.9, 0.051]), False), ("smaller_content_below", dict(content_daughter_end=[0.9, 0.049]), True)):
        got = v(**x)["ymcu"]
        check(got["predicted"][k] is want and (got["predicted_met"] is False) == (want is False), f"predicted passage: {x} gives {k} {want}")
    check(v(_mcu_card(pass_smaller_content_max=0.10), content_daughter_end=[0.9, 0.06])["ymcu"]["predicted"]["smaller_content_below"] is True
          and v(_mcu_card(pass_rupt_fraction_max=0.02))["ymcu"]["predicted"]["rupt_fraction_at_most"] is False, "predicted passage: the card's 0.10 and 0.02 move the content and rupture clauses")
    r = v(content_daughter_end=[0.4, 0.51])
    check(r["ymcu"]["falsified_by"] == ["smaller_content_above"] and not r["fails"] and r["ymcu"]["text"].startswith("RESULT"), f"falsifier: 0.51 of the content in the smaller daughter is a RESULT, not a FAIL ({r['ymcu']['text']})")
    check(not v(content_daughter_end=[0.4, 0.49])["ymcu"]["falsified_by"] and not v(_mcu_card(falsify_smaller_content_min=0.6), content_daughter_end=[0.4, 0.51])["ymcu"]["falsified_by"],
          "falsifier bracket: 0.49 does not falsify; the card's 0.6 moves the line")
    check(v(pieces=2)["ymcu"]["falsified_by"] == ["pieces_at_least"] and not v(_mcu_card(falsify_pieces_min=3), pieces=2)["ymcu"]["falsified_by"], "falsifier: two pieces; the card's 3 moves it")
    r = lt_verdict(_mcu_card(), {**mgood, "series": "y_mcu", "daughter_core_rupt_new": 0, "daughter_median_dlam": None, "content_daughter_end": [0.0, 0.0]}, elog)
    check(r["verdict"] == "CLOG" and r["ymcu"]["falsified_by"] == ["clog_and_whole"] and r["ymcu"]["falsifiers"]["clog_and_whole"] is True and not r["fails"],
          "falsifier: CLOG AND WHOLE at the fork (outcome 1) is a RESULT; the verdict stays CLOG")
    check(v(rupt_fraction_end=0.004)["ymcu"]["falsifiers"]["clog_and_whole"] is False and v(rupt_fraction_end=0.004)["verdict"] == "UNDECIDED", "falsifier: WHOLE without CLOG is not outcome 1")
    lobe = lambda c=None, **kw: v(c, **kw)
    r = lobe(content_daughter_end=[0.6, 0.051], rupt_fraction_end=0.051)
    check(r["ymcu"]["falsifiers"]["lobe_torn_into_smaller"] is True and "lobe_torn_into_smaller" in r["ymcu"]["falsified_by"] and not r["fails"] and r["verdict"] != "FAIL"
          and r["ymcu"]["text"].startswith("RESULT"), f"falsifier 3.7: 0.051 of the content in the smaller daughter AND rupturedContentFraction 0.051 is a lobe torn in, a RESULT, not a FAIL ({r['ymcu']['text']})")
    for kw, want in ((dict(content_daughter_end=[0.6, 0.049], rupt_fraction_end=0.051), False), (dict(content_daughter_end=[0.6, 0.051], rupt_fraction_end=0.049), False),
                     (dict(content_daughter_end=[0.6, 0.051], rupt_fraction_end=None), None), (dict(content_daughter_end=None, rupt_fraction_end=0.051), None),
                     (dict(content_daughter_end=[0.6, 0.049], rupt_fraction_end=None), False)):
        got = lobe(**kw)["ymcu"]
        check(got["falsifiers"]["lobe_torn_into_smaller"] is want and "lobe_torn_into_smaller" not in got["falsified_by"], f"falsifier 3.7 bracket: {kw} gives {want}")
    check(lobe(_mcu_card(pass_smaller_content_max=0.10), content_daughter_end=[0.6, 0.06], rupt_fraction_end=0.06)["ymcu"]["falsifiers"]["lobe_torn_into_smaller"] is False
          and lobe(_mcu_card(pass_rupt_fraction_max=0.10), content_daughter_end=[0.6, 0.06], rupt_fraction_end=0.06)["ymcu"]["falsifiers"]["lobe_torn_into_smaller"] is False
          and lobe(content_daughter_end=[0.6, 0.06], rupt_fraction_end=0.06)["ymcu"]["falsifiers"]["lobe_torn_into_smaller"] is True,
          "falsifier 3.7: the card's pass_smaller_content_max 0.10 and pass_rupt_fraction_max 0.10 each move the line (0.06 / 0.06 is torn under 0.05 / 0.05)")
    med = lambda x, **c: fail_of(v(_mcu_card(**c), daughter_median_dlam=x), "daughter_median_dlam")
    check(med(0.21) and not med(0.19) and not med(0.21, daughter_median_dlam_max=0.25) and med(math.nan), "FAIL line: the daughter-body median 0.21 > 0.20 FAILS, 0.19 passes, the card's 0.25 moves it, a NaN FAILS")
    r = v(daughter_median_dlam=None)
    check("daughter_median_dlam" in r["not_measured"] and not r["complete"], "FAIL line: an unjudged daughter-body median (under 20% of the body there) is NOT_MEASURED")
    cr = lambda x: v(daughter_core_rupt_new=x, probe_detail={"daughter_core_rupt_pairs": [[0.02, 0.04, x, 40]]})
    r1, r0, rn = cr(3), cr(0), cr(None)
    check(not fail_of(r1, "daughter_core_rupt") and r1["verdict"] != "FAIL" and r1["ymcu"]["daughter_core_rupt"] == {"new": 3, "pairs": [[0.02, 0.04, 3, 40]], "result": True}
          and r0["ymcu"]["daughter_core_rupt"]["result"] is False and rn["ymcu"]["daughter_core_rupt"]["result"] is None and "daughter_core_rupt_new" not in rn["not_measured"],
          "RESULT 3.8: 3 core cells first flagged in the straight daughter is a RESULT flag with its pairs and eligible counts, never a FAIL; 0 is False; NOT_MEASURED is None (not judged)")
    check("content_daughter_end" in v(content_daughter_end=None)["not_measured"], "content in a daughter unmeasured is NOT_MEASURED")
    pz = (6.738 / 7.411) * (1.0 - 0.5)                                       # (P*/G0)(1 - Q/Q0) on `ok`'s final 2 t_tr (Q/Q0 0.5); sealed Lambda is judged unscoped (3.5)
    check(not fail_of(v(lambda_sealed=pz), "sealed Lambda") and fail_of(v(lambda_sealed=0.9 * pz), "sealed Lambda") and "lambda_sealed" in v()["not_measured"],
          "sealed Lambda on y_mcu (Amendment 3.5): judged as y_mca, the balance passes, 0.9 of it FAILS, absent is NOT_MEASURED")
    for k in ("daughter_median_dlam_max", "pass_rupt_fraction_max", "pass_smaller_content_max", "falsify_smaller_content_min", "falsify_pieces_min"):   # the design's list, not YMCU_KEYS
        c = _mcu_card()
        del c["ymcu"][k]
        refused(lambda c=c: lt_verdict(c, ok, elog), f"a y_mcu card without ymcu.{k} is Refused")
    for bad_v in (None, True, "0.2", math.nan):
        refused(lambda b=bad_v: lt_verdict(_mcu_card(daughter_median_dlam_max=b), ok, elog), f"ymcu.daughter_median_dlam_max {bad_v!r} is Refused")
    c = _mcu_card()
    del c["ymcu"]
    refused(lambda: lt_verdict(c, ok, elog), "a y_mcu card with no ymcu block is Refused")


def ymca_self_test(check, refused, good, mgood, log, elog, qlt, tt, q0) -> None:
    """Amendment 1.6 items 1-4 on lt_verdict: each number read from the card (a fixture that passes, one that fails, and the card moving the line), WHOLE, SQUEEZE,
    the stalled wording and the outlet cut"""
    T = PINS["t_tr_sim_s"]
    v = lambda card, mm, lg=elog: lt_verdict(card, mm, lg)
    fail_of = lambda r, key: next((f for f in r["fails"] if f.startswith(key)), None)
    core = lambda x, **c: fail_of(v(_mca_card(**c), {**mgood, "core_median_dlam_sealed": x}), "core_median_dlam_sealed")
    r = v(_mca_card(), mgood)
    check(r["verdict"] == "CLOG" and not r["fails"] and r["ymca"]["limits"]["core_median_dlam_sealed_max"] == 0.065, f"y_mca card: CLOG, no fail, the card's numbers logged ({r['fails']})")
    check(not core(0.064) and core(0.066) and "> 0.065" in core(0.066), f"y_mca core bracket: 0.064 passes, 0.066 FAILS ({core(0.066)})")
    check(not core(0.066, core_median_dlam_sealed_max=0.07), "the core line is the CARD's: a card at 0.07 passes 0.066")
    check(not fail_of(lt_verdict(_card(), {**good, "core_median_dlam_sealed": 0.066}, log), "core"), "a y_mm card keeps 0.19: 0.066 passes there")
    dis = lambda x, **c: fail_of(v(_mca_card(**c), {**mgood, "distal_strain": x}), "distal_strain")
    check(dis(0.049) and not dis(0.051) and not dis(0.399) and dis(0.401), "y_mca distal band [0.05, 0.40]: 0.049 and 0.401 FAIL, 0.051 and 0.399 pass")
    check(dis(0.35, distal_strain_band=[0.05, 0.30]) and not dis(0.35), "the distal band is the CARD's: [0.05, 0.30] fails 0.35")
    for k in YMCA_KEYS:
        c = _mca_card()
        del c["ymca_pending"][k]
        refused(lambda c=c: v(c, mgood), f"a y_mca card without ymca_pending.{k} is Refused, never defaulted")
    for k in YMCA_BANNER:
        c = _mca_card()
        del c["banner"][k]
        refused(lambda c=c: v(c, mgood), f"a y_mca card without banner.{k} is Refused")
    for bad_v in (None, True, "0.065", math.nan):
        refused(lambda b=bad_v: v(_mca_card(core_median_dlam_sealed_max=b), mgood), f"ymca_pending core max {bad_v!r} is Refused")
    for band in ([0.4, 0.05], [0.05], [0.05, None]):
        refused(lambda b=band: v(_mca_card(distal_strain_band=b), mgood), f"distal_strain_band {band!r} is Refused")
    c = _mca_card()
    del c["ymca_pending"]
    refused(lambda: v(c, mgood), "a card marked y_mca (gates.g3 split) with no ymca_pending block is Refused")
    check(g3_form(_card()) == "dp" and limits(_card())["ymca"] is None, "gates.g3 keeps its dp default; a y_mm card is not y_mca")
    # WHOLE = pieces 1 AND rupturedContentFraction <= 0.01 AND 0 ruptured core cells
    w = lambda c=None, **kw: v(c or _mca_card(), {**mgood, **kw})
    check(w()["ymca"]["whole"] is True and "WHOLE (the whole clot stuck)" in w()["ymca"]["text"], f"WHOLE: 1 piece, 0.004, 0 core cells; CLOG AND WHOLE ({w()['ymca']['text']})")
    check(w(pieces=2)["ymca"]["whole"] is False and w(core_rupt_cells_end=1)["ymca"]["whole"] is False, "WHOLE: 2 pieces, or 1 ruptured core cell, is not whole")
    check(w(rupt_fraction_end=0.0099)["ymca"]["whole"] is True and w(rupt_fraction_end=0.0101)["ymca"]["whole"] is False, "WHOLE bracket: rupturedContentFraction 0.0099 whole, 0.0101 not")
    check(w(_mca_card(whole_ruptured_fraction_max=0.005), rupt_fraction_end=0.0099)["ymca"]["whole"] is False, "WHOLE: the card's 0.005 makes 0.0099 not whole")
    r = w(rupt_fraction_end=None)
    check(r["ymca"]["whole"] is None and "whole" in r["not_measured"] and not r["complete"], "WHOLE: an unmeasured fraction is NOT_MEASURED, never whole")
    # SQUEEZE = centroid > 0.1 D0 off the parent axis toward one daughter AND that daughter's front advancing > 0.1 D0 per t_tr
    s = lambda cy, fs, **c: w(_mca_card(**c), centroid_y_D0=cy, front_slope_D0_per_t_tr=fs)["ymca"]
    check(s(0.15, [0.15, 0.0])["squeeze"] is True and "SQUEEZE into daughter 1" in s(0.15, [0.15, 0.0])["text"] and s(-0.15, [0.0, 0.15])["squeeze_daughter"] == 2,
          "SQUEEZE: centroid +0.15 D0 with daughter 1's front at 0.15 D0/t_tr (and the mirror into daughter 2)")
    check(s(0.11, [0.15, 0.0])["squeeze"] is True and s(0.09, [0.15, 0.0])["squeeze"] is False, "SQUEEZE centroid bracket: 0.11 D0 yes, 0.09 D0 no")
    check(s(0.15, [0.11, 0.0])["squeeze"] is True and s(0.15, [0.09, 0.0])["squeeze"] is False, "SQUEEZE speed bracket: 0.11 D0/t_tr yes, 0.09 no")
    check(s(0.15, [0.0, 0.15])["squeeze"] is False, "SQUEEZE: the other daughter's advancing front does not make a squeeze toward daughter 1")
    check(s(0.15, [0.15, 0.0], squeeze_centroid_offset_d0=0.2)["squeeze"] is False and s(0.15, [0.15, 0.0], squeeze_front_speed_d0_per_t_tr=0.2)["squeeze"] is False,
          "SQUEEZE: the card's 0.2 lines move both clauses")
    r = w(centroid_y_D0=None)
    check(r["ymca"]["squeeze"] is None and "squeeze" in r["not_measured"], "SQUEEZE: an unmeasured centroid is NOT_MEASURED")
    # the wording: sealed 2 t_tr, every front < 0.02 D0/t_tr, the centroid clause failing (|V| + 2SE = 0.02 v_bar)
    slow = {**mgood, "speed": (1e-4, 5e-5, 2e-4)}
    wd = lambda mm, **c: v(_mca_card(**c), mm)
    r = wd({**slow, "front_slope_D0_per_t_tr": [0.019, -0.019]})
    check(r["verdict"] == "UNDECIDED" and r["ymca"]["stalled_wording"] and r["ymca"]["text"].endswith("sealed, front stalled, rear compacting"), f"wording: {r['ymca']['text']!r}")
    check(not wd({**slow, "front_slope_D0_per_t_tr": [0.021, 0.0]})["ymca"]["stalled_wording"], "wording: a front at 0.021 D0/t_tr is not stalled")
    check(not wd({**slow, "front_slope_D0_per_t_tr": [0.019, 0.0]}, front_stalled_d0_per_t_tr=0.015)["ymca"]["stalled_wording"], "wording: the card's 0.015 line moves it")
    check(wd(mgood)["verdict"] == "CLOG" and not wd(mgood)["ymca"]["stalled_wording"], "wording: a CLOG (the centroid clause met) is not reworded")
    r = wd({**mgood, "front_slope_D0_per_t_tr": [0.01, 0.0], "t_contact": None, "no_contact": True})
    check(r["verdict"] == "UNDECIDED" and not r["ymca"]["stalled_wording"], "wording: sealed and stalled but the centroid clause MET (UNDECIDED for no contact) is not reworded")
    short = [(t, -q0 * (1.0 if t < 6.5 * T else 0.02)) for t in tt]
    check(not wd({**slow, "q_series": short, "lambda_sealed": None})["ymca"]["stalled_wording"], "wording: Q/Q0 <= 0.05 held 1.5 t_tr is not 'sealed'")
    # the outlet rule: the measures' cut is honoured (Q and the log after it are not judged) and its distance must be the card's
    o = lambda cut, d0=1.0: {"d0": d0, "t_cut": cut, "t_reached": cut, "scored_frames": 3, "excluded_frames": 2}
    nanlog = elog + "Time = 0.04s\nPHASE_CLOT_DT step=999999 time=nan deltaT=nan x=1\n"
    r = v(_mca_card(), {**mgood, "outlet_rule": o(0.03)}, nanlog)
    check(v(_mca_card(), mgood, nanlog)["verdict"] == FAIL and r["verdict"] == "CLOG" and r["ymca"]["outlet_rule"]["excluded_frames"] == 2,
          "outlet rule: a NaN after the last scored frame (0.03 s) is outlet reached, not a FAIL (uncut it FAILS); the excluded count is reported")
    check(v(_mca_card(), {**mgood, "outlet_rule": o(0.025), "lambda_sealed": None})["verdict"] == "UNDECIDED" and v(_mca_card(), {**mgood, "lambda_sealed": None})["verdict"] == "CLOG",
          "outlet rule: Q after the cut is not read (sealed from 0.0174 s, cut 0.025 s: 1.3 t_tr held, UNDECIDED; uncut CLOG)")
    refused(lambda: v(_mca_card(), {**mgood, "outlet_rule": o(None, d0=0.5)}), "outlet rule: measures cut at 0.5 D0 against the card's 1.0 D0 is Refused")
    check("outlet_rule" in v(_mca_card(), {k: x for k, x in mgood.items() if k != "outlet_rule"})["not_measured"], "outlet rule: y_mca measures without it are NOT_MEASURED")
    check(lt_verdict(_card(), {**good, "outlet_rule": o(0.025)}, log)["verdict"] == "CLOG" and "ymca" not in lt_verdict(_card(), good, log), "a y_mm card neither cuts nor adds a ymca block")
    check(v(_mca_card(), {**mgood, "contact_layer_median": 5.0})["verdict"] == "CLOG" and v(_mca_card(), mgood)["ymca"]["contact_layer_median"] == 0.3, "contact_layer_median is logged, never judged")
    # OI-109 (verification 10 of docket 20261112-0025): T07, T04, Q07, O18, C09
    r = wd({**slow, "front_slope_D0_per_t_tr": [0.019, -0.019], "clot_speed_max": 2.1e-2})
    check(r["verdict"] == FAIL and not r["ymca"]["stalled_wording"] and "front stalled" not in r["ymca"]["text"], "T07: a FAIL (clot speed 2.1e-2 > 2 v_bar), sealed and stalled, is not reworded: only UNDECIDED is")
    r = wd({**slow, "front_slope_D0_per_t_tr": [-0.5, None]})
    check(r["ymca"]["front_stalled"] is False and not r["ymca"]["stalled_wording"], "T04: a front retreating at -0.5 D0/t_tr is not stalled (|slope| is read)")
    check(s(0.15, [-0.15, 0.0])["squeeze"] is False, "Q07: a daughter-1 front retreating at -0.15 D0/t_tr is not a SQUEEZE (the signed slope is read)")
    o2 = {"d0": 1.0, "t_cut": 0.03, "t_reached": 0.05, "scored_frames": 3, "excluded_frames": 2}
    r = v(_mca_card(), {**mgood, "outlet_rule": o2}, nanlog)
    check(r["verdict"] == "CLOG" and not r["fails"], "O18: the log is cut at t_cut (0.03 s), not t_reached (0.05 s): the NaN at 0.04 s is not judged")
    check(dis(0.06, distal_strain_band=[0.07, 0.40]) and not dis(0.06), "C09: the distal band's LOW edge is the card's: [0.07, 0.40] fails 0.06 (PINS' 0.05 would pass it)")
    # S33 fix round 16: the plug_speed_ratio line (PINS 1.05) on both sides, so a pin of 1.04 or of 1.5 fails here; None is not judged; NaN FAILS
    psr = lambda x: fail_of(w(plug_speed_ratio=x), "plug_speed_ratio")
    check(psr(1.049) is None and w(plug_speed_ratio=1.049)["verdict"] == "CLOG" and w(plug_speed_ratio=1.049)["logged"]["plug_speed_ratio"] == 1.049, "plug_speed_ratio 1.049 is under the 1.05 line: not a FAIL, logged")
    check(psr(1.051) is not None and "> 1.05" in psr(1.051) and w(plug_speed_ratio=1.051)["verdict"] == FAIL, f"plug_speed_ratio 1.051 is over the 1.05 line: FAILS ({psr(1.051)})")
    check(psr(math.nan) is not None and "not finite" in psr(math.nan) and psr(None) is None, "plug_speed_ratio NaN FAILS, None is not judged")


def _write_dat(case: Path, name: str, col: str, rows: list) -> None:
    d = Path(case) / "postProcessing" / name / "0"
    d.mkdir(parents=True, exist_ok=True)
    (d / "surfaceFieldValue.dat").write_text(f"# Time\t{col}\n" + "".join(f"{t!r}\t{v!r}\n" for t, v in rows))


def g3_wiring_self_test(check) -> None:
    """OI-108 (verification 08 finding 2): G3-split's window (the final 0.5 t_tr), its mean, and its wiring through assess_dir and main"""
    import contextlib
    import io
    import tempfile
    T, q, s = PINS["t_tr_sim_s"], -5.86e-13, -0.55                          # s: the steady q_d1/q_in (a = 0.05)
    rows = lambda f: [(k * T / 40, f(k)) for k in range(41)]                 # 1 t_tr of gate rows; the final 0.5 t_tr is k >= 20
    check(g3_split(rows(lambda k: s - 0.01 if k < 20 else s), s, q, q)["verdict"] == PASS, "G3-split window: 0.01 off before the final 0.5 t_tr is not read (a 1 t_tr window FAILS)")
    check(g3_split(rows(lambda k: s - 0.006 if 20 <= k < 30 else s), s, q, q)["verdict"] == FAIL, "G3-split window: 0.006 off in the first half of the final 0.5 t_tr FAILS (mean 2.9e-3 off; a 0.25 t_tr window passes)")
    ramp = g3_split(rows(lambda k: s - 0.01 if k < 20 else s - 0.004 * (k - 30) / 10), s, q, q)
    check(ramp["verdict"] == PASS and math.isclose(ramp["split_gate_mean"], s, rel_tol=1e-12), f"G3-split mean: a +-0.004 ramp across the window means to s ({ramp['split_gate_mean']}); its first or last row alone FAILS")
    nanr = g3_split(rows(lambda k: math.nan if k == 40 else s), s, q, q)
    check(nanr["verdict"] == FAIL and "zero Q_inlet row" in nanr["why"], "G3-split: a NaN row in the window FAILS by the NaN guard")
    with tempfile.TemporaryDirectory() as td:
        def gate_case(name, s1, r=1.03):
            c = Path(td) / name
            (c / "0").mkdir(parents=True)
            (c / "0" / "p").write_text(_p_text())
            ts = [k * T / 40 for k in range(81)]
            _write_dat(c, "inletFlux", "orientedSum(phi)", [(t, q * r) for t in ts])
            _write_dat(c, "outletFlux1", "orientedSum(phi)", [(t, -s1 * q * r) for t in ts])
            _write_dat(c, "outletFlux2", "orientedSum(phi)", [(t, -(1 - s1) * q * r) for t in ts])
            for nm_, col, val in (("inletP", "areaAverage(p)", 6.35e-3), ("outletP", "areaAverage(p)", 0.0), ("inletU2", "areaAverage(magSqrU)", 2.25e-4)):
                _write_dat(c, nm_, col, [(t, val) for t in ts])
            return c
        card = {**_card(), "gates": {"g3": "split"}}
        g = assess_dir(gate_case("g", 0.554), "gate", card, steady_q=q, steady_split=s)["gates"]["G3"]
        check(g["gate"] == "G3-split" and g["verdict"] == PASS and math.isclose(g["r_flow"], 1.03, rel_tol=1e-12) and math.isclose(g["d"], 0.054, rel_tol=1e-9),
              f"G3-split through assess_dir: daughter 1 at 0.554 with r 1.03 PASSES (d {g['d']:.6g}, hi {g['hi']:.6g}); daughter 2 (0.446) or r swapped to 1/1.03 FAILS")
        check(assess_dir(gate_case("g2", 0.5555), "gate", card, steady_q=q, steady_split=s)["gates"]["G3"]["verdict"] == FAIL, "G3-split through assess_dir: 0.5555 at r 1.03 FAILS (hi 0.055045)")
        gu = assess_dir(gate_case("gu", 0.554), "gate", {**card, "series": "y_mcu", "gates": {"g3": "split", "g3_split_ref": 0.7715}}, steady_q=q, steady_split=s)["gates"]["G3"]
        check(gu["verdict"] == FAIL and gu.get("s_ref") == 0.7715 and "|a| |r^2 - 1|" in gu["why"], f"OI-109 (06 D1, L659): a y_mcu card's s_ref reaches assess_dir: the run that PASSES at 0.5 FAILS about 0.7715 ({gu['why'][:70]})")
        st = Path(td) / "st"
        its = range(1, 121)
        for nm_, col, val in (("inletFlux", "orientedSum(phi)", q), ("outletFlux1", "orientedSum(phi)", -0.55 * q), ("inletP", "areaAverage(p)", 8.6e-5), ("outletP", "areaAverage(p)", 0.0)):
            _write_dat(st, nm_, col, [(float(k), val) for k in its])
        (st / "log.foamRun").write_text("".join(f"Time = {k}s\n\nsmoothSolver:  Solving for Ux, Initial residual = 1e-08, Final residual = 1e-09, No Iterations 1\n"
                                                f"smoothSolver:  Solving for Uy, Initial residual = 1e-08, Final residual = 1e-09, No Iterations 1\n"
                                                f"GAMG:  Solving for p, Initial residual = 1e-08, Final residual = 1e-10, No Iterations 2\n" for k in its))
        (Path(td) / "card.json").write_text(json.dumps(card))
        argv, buf = sys.argv, io.StringIO()
        sys.argv = ["y_mm_gates.py", "--steady", str(st), "--gate", str(gate_case("g3", 0.554)), "--card", str(Path(td) / "card.json")]
        try:
            with contextlib.redirect_stdout(buf):
                main()
        finally:
            sys.argv = argv
        rep = json.loads(buf.getvalue())
        g = rep["gate"]["gates"]["G3"]
        check(math.isclose(rep["steady"]["gates"]["G1"]["split_last"], s, rel_tol=1e-12) and g["verdict"] == PASS and math.isclose(g["split_steady"], s, rel_tol=1e-12),
              f"G3-split through main: the steady child's G1 split_last ({g['split_steady']}) reaches the gate's G3-split, which PASSES")


def self_test() -> int:
    bad = []
    # G3-split (Y_MCA, Amendment 1.4): a gate split 0.5 t_tr long at the steady value + offset. At r = 1: 1.9e-3 passes, 2.1e-3 and 5e-3 fail (either sign of the zone's orientation);
    # +4e-3 with a = 0.05 passes at r = 1.03 (bracket [0.048, 0.055045]) and fails at r = 1; a sign change fails; the card form is read, never inert
    tt, q = PINS["t_tr_sim_s"], -5.86e-13
    sp = lambda base, off: [(k * tt / 40, base + off) for k in range(41)]
    for base, off, r, want in ((-0.5631, 0.0, 1.0, PASS), (-0.5631, 1.9e-3, 1.0, PASS), (-0.5631, -1.9e-3, 1.0, PASS), (-0.5631, 2.1e-3, 1.0, FAIL), (-0.5631, -5e-3, 1.0, FAIL),
                               (0.5631, 5e-3, 1.0, FAIL), (0.5631, -5e-3, 1.0, FAIL), (0.55, 4e-3, 1.03, PASS), (0.55, 4e-3, 1.0, FAIL), (0.55, -2.5e-3, 1.03, FAIL),
                               (0.55, -4e-3, 0.97, PASS), (0.55, -4e-3, 1.0, FAIL)):   # r < 1: the bracket's lower end is a r^2 = 0.047045
        got = g3_split(sp(base, off), base, q * r, q)
        if got["verdict"] != want:
            bad.append(f"G3-split steady {base} offset {off} r {r}: {got} is not {want}")
    if (g3_split(sp(0.5631, 0.0)[:10], 0.5631, q, q)["verdict"] != INCOMPLETE or g3_split(sp(0.5631, 0.0), None, q, q)["verdict"] != INCOMPLETE
            or g3_split(sp(0.5631, 0.0), 0.5631)["verdict"] != INCOMPLETE or g3_split(sp(0.5631, 0.0), math.nan, q, q)["verdict"] != FAIL
            or g3_split(sp(0.5631, 0.0), 0.5631, q, 0.0)["verdict"] != FAIL or g3_split(sp(-0.5631, 0.0), 0.5631, q, q)["verdict"] != FAIL):
        bad.append("G3-split: a short window / no steady value / no flows is not INCOMPLETE, or a NaN / zero Q_steady / a sign change is not FAIL")
    # Y_MCU G3-split (design 2026-11-12-case-y-mcu section 4): s_ref 0.7715; at a = -0.10, r = 1.00475 offsets +-5e-3 FAIL and -2.5e-3 PASSES (FAILS at r = 1); at a = -0.13, r = 1.03 an
    # offset of -5e-3 FAILS on the cap |a| |r^2 - 1| <= 2e-3 alone (inside the bracket); the steady band [0.55, 0.80] fails swapped outlets (0.30) and equal widths (0.509)
    sr = 0.7715
    for s_st, off, r, want, why in ((sr - 0.10, 0.0, 1.00475, PASS, ""), (sr - 0.10, 5e-3, 1.00475, FAIL, "outside the bracket"), (sr - 0.10, -5e-3, 1.00475, FAIL, "outside the bracket"),
                                    (sr - 0.10, -2.5e-3, 1.00475, PASS, ""), (sr - 0.10, -2.5e-3, 1.0, FAIL, "outside the bracket"), (-(sr - 0.10), -2.5e-3, 1.00475, PASS, ""),
                                    (sr - 0.13, -5e-3, 1.03, FAIL, "|a| |r^2 - 1|"), (sr + 0.02, 0.0, 1.0, PASS, ""), (0.30, 0.0, 1.0, FAIL, "outside [0.55, 0.8]"),
                                    (0.509, 0.0, 1.0, FAIL, "outside [0.55, 0.8]"), (0.549, 0.0, 1.0, FAIL, "outside [0.55, 0.8]"), (0.551, 0.0, 1.0, PASS, ""),
                                    # OI-109 (verification 06 D1): a > 0 at r 1.01 brackets the upper end a r^2 + 2e-3 (y_mm_gates L347); a = -0.10, r = 1.015 FAILS on the cap alone,
                                    # 0.1 x 0.030225 = 3.0e-3, where |r - 1| would give 1.5e-3 (L350)
                                    (sr + 0.0185, 0.0185 * (1.01 ** 2 - 1) + 1.9e-3, 1.01, PASS, ""), (sr + 0.0185, 0.0185 * (1.01 ** 2 - 1) + 2.1e-3, 1.01, FAIL, "outside the bracket"),
                                    (sr - 0.10, 0.0, 1.015, FAIL, "|a| |r^2 - 1|")):
        base = s_st
        got = g3_split([(t_, (abs(v) + off) * (1 if base > 0 else -1)) for t_, v in sp(base, 0.0)], base, q * r, q, s_ref=sr)
        if got["verdict"] != want or why not in got["why"]:
            bad.append(f"Y_MCU G3-split steady {base} offset {off} r {r}: {got['verdict']} ({got['why']}) is not {want} for {why!r}")
    legacy = g3_split(sp(0.5631, 1.9e-3), 0.5631, q * 1.00475, q)
    if "s_ref" in legacy or "cap" in legacy or legacy["verdict"] != PASS:
        bad.append(f"G3-split without s_ref is not the y_mca form: {legacy}")
    mca_card = {"gates": {"g3": "split"}}
    if g3_split_ref(mca_card) is not None or g3_split_ref({**mca_card, "series": "y_mca"}) is not None or g3_split_ref(None) is not None \
            or g3_split_ref({"series": "y_mcu", "gates": {"g3": "split", "g3_split_ref": 0.7715}}) != 0.7715:
        bad.append("g3_split_ref: a y_mm / y_mca card does not use 0.5 (None), or a y_mcu card's 0.7715 is not read")
    for lbl, cd in (("a y_mcu card without g3_split_ref", {"series": "y_mcu", "gates": {"g3": "split"}}), ("g3_split_ref 1.2", {"series": "y_mcu", "gates": {"g3_split_ref": 1.2}}),
                    ("g3_split_ref true", {"gates": {"g3_split_ref": True}}), ("series y_mcx", {"series": "y_mcx"})):
        try:
            g3_split_ref(cd)
            bad.append(f"g3_split_ref accepted {lbl}")
        except Refused:
            pass
    if g3_form(None) != "dp" or g3_form({"gates": {"g3": "split"}}) != "split":
        bad.append("G3 form: the default is not dp or the card's split is not read")
    try:
        g3_form({"gates": {"g3": "splt"}})
        bad.append("G3 form: an unknown card value was accepted")
    except Refused:
        pass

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
    g3_wiring_self_test(check)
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

    def rows_for(Rm, off=1, dq=0.0, u2_lag=1):
        qq = {"q_in": [(k * 1e-6, -Q[k]) for k in range(1, nrow)], "u2_in": [(k * 1e-6, U2[k]) for k in range(1, nrow)]}
        qq["p_in"] = [(k * 1e-6, P - Rm * (Q[k - off] if k - off >= 0 else Q[0]) - 0.5 * U2[max(k - u2_lag, 0)] + dq) for k in range(1, nrow)]
        return qq
    check(g4(rows_for(R), P, R, 1)["verdict"] == PASS, "G4 good: the identity at offset 1")
    check(g4(rows_for(R, u2_lag=0), P, R, 1)["verdict"] == FAIL, "G4 mutated: U2 of row n paired with Q of row n-1 (the pre-20261110-2302 scorer's pairing; 1.75e-6 of P per row)")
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
    # step 1 of a real log (MM_GATE 20261110-225511 prints two PERMEABILITY lines and one continuity line per step; the format is dry_run.py L515-522 + the solver's)
    perm = lambda cells, floored, floor: f"PHASE_CLOT_PERMEABILITY time=5.9999999999999993e-06 model=kozenyCarmanSolid clotCells={cells} kClotMin=9.7e-14 kClotMax=9.7e-14 flooredCells={floored} floor={floor} kRatioMin=1\n"
    s1log = lambda cells=10344, floored=0, floor="9.9999999999999995e-21", cont="8.0302685023520951e-17", glob="1.4945260553532874e-18", t="6e-06", nperm=2, second=None: (
        f"Time = {t}s\n" + (perm(cells, floored, floor) + perm(*second) if second else perm(cells, floored, floor) * nperm) + f"time step continuity errors : sum local = {cont}, global = {glob}\n" + "Time = 1.2e-05s\n")
    log = s1log() + log
    rebuilt = -q0 * (1 + 7.8e-5)                                            # MM_GATE: sum(U_owner . Sf) of the 0.0174 U is 7.8e-5 above the gate's last Q (05-case-engineer-1.md)
    q_s1 = [(0.0, rebuilt), (6e-6, -q0 * (1 - 1e-3))] + qlt                 # the t = 0 row (the rebuilt phi) and the step-1 row (the clot's seal already 0.1%)
    good = {"closure_step1": 2.64e-14, "q_rebuild_pred": rebuilt, "q_series": q_s1, "t_end": tt[-1], "speed": (1e-5, 1e-5, 3e-5), "pieces": 1, "t_contact": 2 * T, "core_median_dlam_sealed": 0.134, "distal_strain": 0.223, "J_min": 0.86,
            "core_rupt_cells_while_sealed": 0, "max_dg": 0.02, "clot_speed_max": 1.0e-2, "lambda_sealed": (6.738 / 7.411) * (1 - 0.02), "stall_before_contact": False, "rw_before_stall": None}
    r0 = lt_verdict(_card(), good, log)
    check(r0["verdict"] == "CLOG" and r0["complete"] and not r0["fails"], f"LT good: CLOG, complete, no FAIL (got {r0['verdict']} {r0['fails']} {r0['not_measured']})")
    mut = lambda **kw: lt_verdict(_card(), {**good, **kw}, log)
    check(mut(q_series=[(t, -q0 * (1.0 if t < 3 * T else 0.02)) for t in tt[:-35]], lambda_sealed=None)["verdict"] == "UNDECIDED", "LT mutated: Q/Q0 <= 0.05 for under 2 t_tr is UNDECIDED, never CLOG")
    check(mut(speed=(1e-4, 5e-5, 2e-4))["verdict"] == "UNDECIDED", "LT mutated: |V|+2SE = 0.02 v_bar (not stalled) is UNDECIDED")
    check(mut(t_contact=None)["verdict"] == "UNDECIDED", "LT mutated: no contact is never CLOG (class 5)")
    for k in ("speed", "pieces", "t_contact"):                                   # D3 (docket 07): a null clot measure is listed and `complete` is False
        r = mut(**{k: None})
        check(k in r["not_measured"] and not r["complete"], f"LT D3: {k} = None is NOT_MEASURED and the verdict is not complete (got {r['not_measured']}, complete {r['complete']})")
    r = mut(t_contact=None, no_contact=True)
    check("t_contact" not in r["not_measured"] and r["complete"] and r["verdict"] == "UNDECIDED", f"LT D3: a MEASURED no contact (no_contact True) is complete, class 5, never CLOG (got {r['verdict']} {r['not_measured']})")
    r = mut(no_contact=True)
    check(r["verdict"] == FAIL and any(f.startswith("t_contact") for f in r["fails"]), "LT D3: t_contact and no_contact together contradict and FAIL")
    check(mut(t_contact=None, no_contact=False)["not_measured"] == ["t_contact"], "LT D3: no_contact False with a null t_contact is NOT_MEASURED, not a measured no-contact")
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
    # Y_MCA banner (Amendment 1.2): E1, E2 from the card, G = E1/2; the card's numbers are y_mm_units' (G0 24.958, E1 49.917, E2 29.807), never the rounded 49.92 / 29.80
    ec = _mca_card()
    mgood = {**good, "core_median_dlam_sealed": 0.05, "rupt_fraction_end": 0.004, "core_rupt_cells_end": 0, "centroid_y_D0": 0.02, "front_slope_D0_per_t_tr": [0.005, -0.003],
             "outlet_rule": {"d0": 1.0, "t_cut": None, "t_reached": None, "scored_frames": 80, "excluded_frames": 0}, "contact_layer_median": 0.3}   # a y_mca CLOG under 0.065
    elog = log.replace("G=7.41", "G=24.958481611681997").replace("x=1\n", "ltE1=49.91696322336399 ltE2=29.80673838452597 ltD1=0.188\n")
    check(lt_verdict(ec, mgood, elog)["verdict"] == "CLOG", "LT banner E: the y_mca card's G, E1, E2 met")
    for frag, rep, why in (("ltE1=49.91696322336399", "ltE1=14.821760411032994", "E1"), ("ltE2=29.80673838452597", "ltE2=8.8504649810708518", "E2"),
                           ("ltE2=29.80673838452597", "ltE2=29.77", "E2"), ("G=24.958481611681997", "G=24.9", "G")):   # 29.77: 1.2e-3 off, just outside banner_rel
        r = lt_verdict(ec, mgood, elog.replace(frag, rep))
        check(r["verdict"] == FAIL and any(f.startswith(f"banner {why} ") for f in r["fails"]), f"LT banner E: {rep} fails on {why}")
    e60 = _mca_card(); e60["banner"].update(E1_sim_pa=60.0)
    r = lt_verdict(e60, mgood, elog.replace("ltE1=49.91696322336399", "ltE1=60.0"))
    check(r["verdict"] == FAIL and [f for f in r["fails"] if f.startswith("banner")] == ["banner G 24.9585 is not E1/2 30"], "LT banner E: card and log agree on E1 60 but G is not E1/2")
    # the flat-fork tip-tear series (design 2026-11-19-case-fork-tip-tear section 3): a 36.5 kPa child's card carries ITS banner (G 31.0916, E1 62.1832, E2 37.1313 Pa: y_mm_units.child_material at G0 36500) and
    # load.P_over_G0 0.21671 (7910/36500), read from the card like every other number, so no scorer code changes: it passes on a 36.5 log and FAILS `banner G` (and E1, E2) on the 29.3 kPa log, and the 29.3 card fails on the 36.5 log
    c365 = _mca_card(core_median_dlam_sealed_max=0.0522)
    c365["banner"].update(G_sim_pa=31.091623850730134, E1_sim_pa=62.18324770146027, E2_sim_pa=37.13126112748116)
    c365["load"] = dict(c365.get("load") or {}, P_over_G0=7910.0 / 36500.0)
    elog365 = elog.replace("G=24.958481611681997", "G=31.091623850730134").replace("ltE1=49.91696322336399", "ltE1=62.18324770146027").replace("ltE2=29.80673838452597", "ltE2=37.13126112748116")
    mg365 = {**mgood, "lambda_sealed": (7910.0 / 36500.0) * 0.98}          # the sealed balance (P*/G0)(1 - Q/Q0) at the card's own P*/G0 (the fixture's Q/Q0 is 0.02: mgood's 0.891 is 0.909 x 0.98)
    check(elog365 != elog and lt_verdict(c365, mg365, elog365)["verdict"] == "CLOG", "LT banner E: the 36.5 kPa card's G, E1, E2 and P*/G0 met on a 36.5 kPa log")
    check(any(f.startswith("sealed Lambda") for f in lt_verdict(c365, mgood, elog365)["fails"]), "LT banner E: the 36.5 kPa card's load.P_over_G0 is what the sealed-Lambda balance reads (the old 0.891 fails it)")
    for who, card_, log_ in (("the 36.5 kPa card on the 29.3 kPa log", c365, elog), ("the 29.3 kPa card on the 36.5 kPa log", ec, elog365)):
        r = lt_verdict(card_, mg365 if card_ is c365 else mgood, log_)
        check(r["verdict"] == FAIL and all(any(f.startswith(f"banner {w} ") for f in r["fails"]) for w in ("G", "E1", "E2")), f"LT banner E: {who} fails on banner G, E1 and E2")
    check("banner_E" in lt_verdict(ec, mgood, log.replace("G=7.41", "G=24.958481611681997"))["not_measured"], "LT banner E: a log without ltE1/ltE2 is NOT_MEASURED, not passed")
    check(lt_verdict(_card(), good, log.replace("x=1\n", "ltE1=1 ltE2=1\n"))["verdict"] == "CLOG", "LT banner E: a y_mm card (no E keys) does not judge ltE1 / ltE2")
    half = _card(); half["banner"]["E1_sim_pa"] = 49.9
    refused(lambda: lt_verdict(half, good, elog), "LT banner E: E1_sim_pa without E2_sim_pa is refused")
    ymca_self_test(check, refused, good, mgood, log, elog, qlt, tt, q0)
    ymcu_self_test(check, refused, mgood, elog, tt, q0)
    check(lt_verdict(_card(), good, log + "PHASE_CLOT_DT step=999999 time=nan deltaT=nan x=1\n")["verdict"] == FAIL, "LT FAIL list: a NaN line")
    slow = ("".join(f"PHASE_CLOT_DT step={i} time={t!r} deltaT={(d if t < 2 * T else d / 20)!r} x=1\n" for i, (t, d) in enumerate(steps, 1)) + log[log.index("PHASE_CLOT_LAMBDA"):])
    r = lt_verdict(_card(), good, slow)
    check(r["verdict"] == FAIL and any(f.startswith("A4") for f in r["fails"]), "LT FAIL list: A4, the median dt after contact 1/20 of the pre-contact one")
    r = lt_verdict(_card(), {k: v for k, v in good.items() if k != "distal_strain"}, log)
    check(not r["complete"] and "distal_strain" in r["not_measured"], "LT: an unmeasured FAIL item is listed NOT_MEASURED, the verdict is not complete")
    refused(lambda: lt_verdict(_card(q0=None), good, log), "LT refuses a card without Q0")
    # -- MM_LT step 1 (design L138-142): Reader A (flooredCells = 0) and Reader B (the step-1 mass balance), each clause on a fixture that PASSES and one that FAILS --
    body = log[log.index("Time = 1.2e-05s"):]
    why = lambda r, key: next((f for f in r["fails"] if f.startswith(key)), None)
    for name in ("floored_cells_step1", "step1_continuity", "step1_closure", "step1_q_t0", "step1_q_row", "step1_q_rebuild"):
        check(name not in r0["not_measured"] and not why(r0, name), f"step 1 good: {name} measured and not failed")
    s = lambda **kw: lt_verdict(_card(), good, s1log(**kw) + body)
    check(not why(s(), "floored"), "Reader A good: flooredCells 0 of 10344 clot cells")
    check(why(s(floored=324), "floored_cells_step1") and s(floored=324)["verdict"] == FAIL, "Reader A mutated: flooredCells 324 (the dry run's synthetic permeability_floored value) FAILS")
    check(why(s(floored=1), "floored_cells_step1"), "Reader A mutated: ONE floored cell FAILS (the limit is 0, not a fraction)")
    check(why(s(cells=0), "floored_cells_step1") and "vacuous" in why(s(cells=0), "floored_cells_step1"), "Reader A mutated: clotCells 0 (MM_GATE's own line) FAILS: flooredCells=0 of nothing is not a pass")
    check(why(s(floor="2.2204460492503131e-16"), "floored_cells_step1"), "Reader A mutated: the W_281 floor 2.22e-16 instead of 1e-20 FAILS")
    ok_floor = "9.9999999999999995e-21"                                    # D4 (docket 07): the solver prints TWO PERMEABILITY lines per step; they may DIFFER, and every one is read
    check(not why(s(second=(10344, 0, ok_floor)), "floored"), "Reader A: two different-time-but-clean lines PASS (control for the next four)")
    check(why(s(second=(10344, 7, ok_floor)), "floored_cells_step1") and why(s(cells=10344, floored=7, second=(10344, 0, ok_floor)), "floored_cells_step1"),
          "Reader A mutated: flooredCells 7 on the SECOND line only, and on the FIRST line only, each FAILS (a first-line-only or last-line-only reader passes one of them)")
    check(why(s(second=(0, 0, ok_floor)), "floored_cells_step1"), "Reader A mutated: clotCells 0 on the second line only FAILS (min over lines)")
    check(why(s(second=(10344, 0, "2.2204460492503131e-16")), "floored_cells_step1"), "Reader A mutated: the floor of the second line off the pin FAILS")
    check("floored_cells_step1" in lt_verdict(_card(), good, body)["not_measured"], "Reader A: a log without step 1's block (its first block is a later step) is NOT_MEASURED")
    miss = lt_verdict(_card(), good, s1log(nperm=0) + body)
    check("floored_cells_step1" in miss["not_measured"] and not miss["complete"] and miss["verdict"] != PASS, "Reader A: an absent PERMEABILITY line is NOT_MEASURED (listed, not complete), never a pass")
    check(not why(s(cont="9.9e-16"), "step1_continuity") and why(s(cont="1.1e-15"), "step1_continuity"), "Reader B continuity bracket: 9.9e-16 passes, 1.1e-15 FAILS (the 1e-15 line)")
    check(why(s(glob="-2e-15"), "step1_continuity") and not why(s(glob="-9e-16"), "step1_continuity"), "Reader B continuity: |global| is read with its sign dropped (-2e-15 FAILS)")
    check(why(s(cont="nan"), "step1_continuity") and why(s(cont="1e-9"), "step1_continuity"), "Reader B continuity: a NaN and a diverging 1e-9 FAIL")
    check("step1_continuity" in lt_verdict(_card(), good, s1log() .replace("time step continuity", "time step continuitY") + body)["not_measured"], "Reader B continuity: an absent line is NOT_MEASURED")
    restart = lt_verdict(_card(), good, s1log(t="0.0123") + body)
    check(all(k in restart["not_measured"] for k in ("floored_cells_step1", "step1_continuity")) and not why(restart, "floored"), "Reader B/A: a log whose first block is not the first inletFlux row (a restarted session) is NOT_MEASURED, not read as step 1")
    c = lambda x: lt_verdict(_card(), {**good, "closure_step1": x}, log)
    check(c(2.64e-14)["fails"] == [] and why(c(2e-12), "step1_closure") and why(c(math.nan), "step1_closure"), "Reader B closure: MM_GATE's own 2.64e-14 passes; 2e-12 and NaN FAIL (a t = 0 closure of 3.9e-3 fails by 9 decades)")
    check("step1_closure" in lt_verdict(_card(), {k: v for k, v in good.items() if k != "closure_step1"}, log)["not_measured"], "Reader B closure: no closure measure is NOT_MEASURED")
    q = lambda r0=1 + 7.8e-5, r1=1 - 1e-3, **kw: lt_verdict(_card(), {**good, "q_series": [(0.0, -q0 * r0), (6e-6, -q0 * r1)] + qlt, **kw}, log)
    check(not why(q(), "step1_q_t0") and not why(q(r0=1 - 2.9e-4), "step1_q_t0") and why(q(r0=1 + 3.1e-4), "step1_q_t0") and why(q(r0=1 - 3.1e-4), "step1_q_t0"), "Reader B t = 0 row: within +-3e-4 of Q0 passes (2.9e-4), 3.1e-4 either side FAILS")
    check(why(q(r0=1.0086), "step1_q_t0") and why(q(r0=0.0), "step1_q_t0"), "Reader B t = 0 row: MM_GATE's own cold start (8.6e-3 off) and a phi of 0 (stale or absent) FAIL")
    check(not why(q(r1=1 + 2.9e-4), "step1_q_row") and why(q(r1=1 + 3.1e-4), "step1_q_row"), "Reader B step-1 row: 2.9e-4 above Q0 passes, 3.1e-4 above FAILS (the gate's own step 1 is 3.6e-4 above and fails)")
    check(not why(q(r1=0.93), "step1_q_row") and not why(q(r1=0.5), "step1_q_row"), "Reader B step-1 row: the lower side is only logged (0.93 = the clot's kinematic seal, 0.5) and does not fail")
    check(q()["logged"]["step1"]["q_step1_over_q0"] == 1 - 1e-3, "Reader B step-1 row: the ratio is logged")
    check(not why(q(), "step1_q_rebuild") and why(q(r0=1.0), "step1_q_rebuild") and why(q(r0=1 + 7.8e-5 + 2e-12), "step1_q_rebuild"), "Reader B rebuild: the t = 0 row = sum(U_owner . Sf) passes; Q0 itself (phi NOT rebuilt from U: 7.8e-5 off) and 2e-12 off FAIL")
    check("step1_q_rebuild" in lt_verdict(_card(), {k: v for k, v in good.items() if k != "q_rebuild_pred"}, log)["not_measured"] and "step1_q_t0" in lt_verdict(_card(), {**good, "q_series": qlt}, log)["not_measured"],
          "Reader B: no prediction, or no t = 0 row, is NOT_MEASURED")
    check(closure_fixture(), "step1_closure: |Q_in + Q_d1 + Q_d2| / |Q_in| at the first row after t = 0 (a t = 0 row of 3.9e-3 is skipped)")
    print("y_mm_gates self-test:", "PASS" if not bad else f"FAIL ({len(bad)})")
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--card")
    ap.add_argument("--steady")
    ap.add_argument("--gate")
    ap.add_argument("--lt")
    ap.add_argument("--lt-measures", help="JSON of the MM_LT field instruments (y_mm_measures.py writes it; lt_verdict docstring); q_series and closure_step1 are read from the case when absent")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    card = json.loads(Path(a.card).read_text()) if a.card else None
    rep, rc = {}, 0
    if a.steady:
        rep["steady"] = assess_dir(Path(a.steady), "steady")
    g1r = (rep.get("steady") or {}).get("gates", {}).get("G1", {})
    if a.gate:
        rep["gate"] = assess_dir(Path(a.gate), "gate", card, g1r.get("dp_dom"), steady_q=g1r.get("q_in_last"), steady_split=g1r.get("split_last"))
    if a.lt:
        m = json.loads(Path(a.lt_measures).read_text()) if a.lt_measures else {}
        m.setdefault("q_series", [[t, v] for t, v in read_dat(Path(a.lt), "inletFlux", "orientedSum(phi)")])
        if "closure_step1" not in m:                                                    # the step-1 mass balance from the case's own flux tables (a missing table is NOT_MEASURED)
            try:
                m["closure_step1"] = step1_closure(*(read_dat(Path(a.lt), FLUX_NAMES[k], "orientedSum(phi)") for k in ("q_in", "q_d1", "q_d2")))
            except (FileNotFoundError, ValueError):
                m["closure_step1"] = None
        log = (Path(a.lt) / "log.phaseClotAxisymmetricFluid").read_text(errors="replace")
        rep["lt"] = lt_verdict(card, {**m, "q_series": [tuple(x) for x in m["q_series"]]}, log)
    print(json.dumps(rep, indent=1, default=str))
    return 0 if all(v.get("verdict") in (PASS, "CLOG", "SPLIT", "UNDECIDED") for v in rep.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
