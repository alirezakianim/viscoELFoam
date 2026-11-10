#!/usr/bin/env python3
"""BATCH 86, the wide clot in the Murray-law Y without friction: the scorer of design
research/designs/2026-10-18-case-y-wide-clot-nofriction.md sections 5 and 8, as superseded by amendment rev. 2.1 A1-A7 (the amendment
wins where they differ). Docket research/investigations/20261018-2300-case-y-wide-clot-nofriction/ (numerics 05 section 4 for the
instruments, physics 04 for the classes). It runs nothing; it reads returned case directories.

usage:
  python3 -B scripts/s262_wideclot_compare.py --card CARD.json [--gate-35 D --gate-281 D] [--dry-35 D --dry-281 D]
                                              [--w-281 D] [--w-281-soft D] [--json OUT]
    (W_35 left the controls 2026-10-21: there is no --w-35. --w-281-soft needs the soft card, whose "soft" block is read and pinned:
     research/investigations/20261021-1130-case-w281-soft/b86_soft_card.json)
  python3 -B scripts/s262_wideclot_compare.py --self-test [--b85 RUNS]
    D = a returned case directory: log.phaseClotAxisymmetricFluid, 0/Vc 0/Ccx 0/Ccy (writeCellVolumes/writeCellCentres),
    constant/phaseClotProperties (skeletonVolumeFraction = phi0), postProcessing/<FO>/<t0>/surfaceFieldValue.dat, the time dirs.
    RUNS (self-test) = the B85 runs directory holding S261_S1/S2/S3/log.phaseClotAxisymmetricFluid (default: the preflight copy).
exit 0 = no FAIL; 1 = a FAIL, a STOP (A4), a RE-PLAN (A5) or an INCOMPLETE child; 2 = the card or an input is missing or refused.

THE CARD (written before launch; the case engineer writes it; a missing key is REFUSED, exit 2; the pinned values below are
checked against the design and a mismatch is REFUSED):
  {"geometry": {"D0_m": 5.8333333333333326e-05, "tip_m": [0.72643 D0, 0], "mouth_normals": [[0.74896, 0.66262], [0.74896, -0.66262]],
                "eps_m": 3e-6 (= 4h), "h_m": 7.5e-7, "centreline_x_m": x of the parent centreline station},
   "drives": {"35":  {"p_in_m2_s2": 1.341158e-3, "lambda_dom": 0.03385, "G_sim_Pa": 41.6, "u_bar_m_s": ubar, "u_centreline_m_s": u_cal,
                      "Q0_m3_s": the W_GATE_35 Q_in (null before launch 1 returns; REFUSED null when a child is scored)},
              "281": {"p_in_m2_s2": 1.0705e-2,  "lambda_dom": 0.27020, ... the same keys}},
   "flux_objects": {"q_in": "inletFlux", "q_out": "outletFlux", "q_out1": FO, "q_out2": FO, "p_in": "inletP", "p_out": "outletP"},
   "children": {"W_281": {"drive": "281", "t_s": s, "end_s": 0.120, "window_s": 0.037},
                "W_281_SOFT": {"drive": "281", "t_s": s, "end_s": 0.120, "window_s": 0.037, "G_sim_Pa": 4.16},   # scored only with the soft card
                "W_35": {...}   # LEGACY: optional, validated when present (s28_gates scores returned S27/S28 W_35 data through CHILD_DRIVE)},
   "gates": {"W_GATE_35": {"drive": "35", "movie_interval_s": 3e-3, "end_s": 0.027},
             "W_GATE_281": {"drive": "281", "movie_interval_s": 1e-3, "end_s": 0.009}}}

THE INSTRUMENTS (section 5; numerics 05 section 4).
  Q_in, Q_out, Q_out1, Q_out2: orientedSum(phi) of the card's FOs, per step (restarts merged, the later start wins). Q_out1/2 are the
    plane faceZones at 3.5 D0 along each daughter, oriented downstream (normal a_i), so Q_in < 0 < Q_out1, Q_out2. Q/Q0 = Q_in/Q0 with
    Q0 the same drive's W_GATE Q_in (the card's Q0_m3_s).
  Frames: every time dir t > 0 holding thetaC + thetaH (theta = their sum) or q (theta = phi0 (1 - q)). w = theta V.
  Centroid X = sum w x/sum w. |V| = the magnitude of the least-squares slope of (X, Y) over the window, with SE propagated;
    the |V| test uses |V| + 2 SE (numerics 05 L79).
  Content past mouth i = sum over {(P - T).a_i > 0 and sign_i y > 0} of w / sum w, T = the apex tip (0.72643 D0, 0).
  Front distance = min |P - T| over the cells with q <= 0.5; contact iff <= eps + h (physics 04 section 3).
  Theta-gap (A1 "a band of theta/phi0 < 0.05 across the tip"): max theta/phi0 over the cells within eps of T is < 0.05 (the band of
    numerics 05 L83 at A1's line).
  Lambda(t): the logged PHASE_CLOT_LAMBDA lambdaClot and lambdaDom (reported; the physiology-first rule is compared, not enforced).
  lambda1 = sqrt(max eig be) per cell over the BODY theta/phi0 >= 0.5, at frames holding be and theta: the content-weighted mean, the
    max with its (x, y), and core/shell, core = the body cells more than 2 eps from the theta/phi0 = 0.5 contour (the contour points
    interpolated linearly between each body cell and its non-body neighbours, neighbours = within 1.75x the cell's nearest spacing).
THE PARTITION (A1; on the final window_s = 37 ms; the content fractions and the gap at the end frame, Q/Q0 and |V| over the window;
  in THIS order, the first match wins):
  2s  >= 10% past EACH mouth AND the theta-gap.            4  >= 95% past one mouth.        3  25% <= past one mouth < 95%.
  1   Q/Q0 <= 0.05 sustained >= 20 ms (the trailing run), < 25% past either, |V| + 2SE < 0.01 ubar, contact made.
  2   0.05 < window-mean Q/Q0 <= 0.5, < 25% past either, |V| + 2SE < 0.01 ubar, contact made.
  1c  window-mean Q/Q0 <= 0.5, < 25% past either, |V| + 2SE >= 0.01 ubar, contact made.
      (1, 2 and 1c presume contact: physics 04 L46, L77; CE ruling 2026-10-19. A parent stall without contact is 5.)
  5   the front never within eps + h of the tip (every frame of the run).                     UNRESOLVED  none of these.
THE LOCK TEST (A2 = numerics 05 L58-65, verbatim), on each W_GATE: r_n = deltaT_n/min(dtFluidCo, dtElastic/1.01, dtBe/1.01, dtBeAcc,
  dtTransient, dtTransport, dtCarrier, dtNetDiff, dtMax) from the same PHASE_CLOT_DT line (the bounds present on the line); dtGrowth
  is EXCLUDED from the min and NO step is dropped for being growth-limited. Counted: step >= 30 and t > the first movie mark I_m.
  PASS iff the share of counted r >= 0.95 is >= 0.95, >= 9 movie marks are written, every written movie time is within 1e-9 I_m of
  k I_m, and the number of written movie dirs (time dirs t > 0 holding the whole movie set) equals the planned marks floor(end/I_m).
LAUNCH 1 (section 8; A3): per gate, Q0 steady (|dQ_in/dt| over the last 1 ms x 10 ms/|Q0| < 1e-3), the split Q_out1/(Q_out1 +
  Q_out2) at the last record in 0.500 +- 0.005, the flux closure max |Q_in + Q_out|/|Q_in| and |Q_in + Q_out1 + Q_out2|/|Q_in| < 1e-6
  (records t > 0), the parent centreline (max U_x over the cell column nearest centreline_x_m, the last write holding U) within +-5%
  of u_centreline_m_s; the lock test; and 7.982 (1 - 0.02) <= Q0(281)/Q0(35) <= 7.982 (1 + 0.002) (A3, one-sided).
THE DRY RUNS (section 8; A5): no nan/inf in a PHASE_CLOT_ line, SPD (beMinMinor > 0), p_in echoed (inletP = card to 1e-12 rel,
  |outletP| <= 1e-15), lambdaDom and G echoed (1e-4 rel), the flux closure <= 1e-12 (and Q_out1 + Q_out2 = Q_out to 1e-12 |Q_in|),
  clotCells at step 1 = 13,338; A5: deltaT/time at step 20 in [0.005, 0.02] and the median s/step (ExecutionTime increments, steps
  3-20) in [9.6, 16.9] (rev. 2.2), else RE-PLAN.
THE CHILDREN (section 8; A4, A6, A7): FAIL on nan/inf, an SPD violation, rMax > 4, or the clot never moving before contact (a span
  of >= 20 ms of frames in [t_s + 1 ms, contact) with centroid speed < 0.05 ubar). A4 (drive 281 only): STOP when the median dt over
  any 2 ms of steps after contact is < 5e-6 ("dt collapse in entry"). A6: the travel flag, centroid speed over [t_s + 1 ms, contact]
  (to the end without contact) < 0.2 ubar: the contact and entry times are numerically damped (not a FAIL). A7: the answer to the clog test per
  class, the inverted pair as an anomaly, and the three conditions, printed with every answer.
THE SOFT CHILD W_281_SOFT (design research/designs/2026-10-21-case-w281-soft.md section 4 and amendment 2.1; docket
  research/investigations/20261021-1130-case-w281-soft/, numerics 04 = the instruments, ported from probes/nm04_instruments.py). Scored
  with the soft card, whose "soft" block holds the pre-registration (pinned here; a mismatch is REFUSED). The instruments run on W_281 as
  well when the card carries the block (the matched-time comparison, C4). Populations from the case's own fields: tp = theta/phi0,
  body tp >= 0.5, core = body more than 2 eps inside the tp = 0.5 contour (core_flags), shell = the rest of the body. The solver's
  `shell` field is the material label and is NOT used.
  Rw, S_w, Sabs (C8; amendment 2.1 item 1) at every movie frame holding q, clotDrag, U, Vs: f = rho clotDrag (U - Vs)_x V on the body
    (q < 0.5), the wall row = the owner cells of every polyMesh `wall` patch whose U is noSlip (the two must agree or REFUSED).
    Rw = -sum_wallrow min(f, 0) / sum_body max(f, 0) is the ATTRIBUTION line: an F1 hold with Rw >= 0.5 (window mean of the movie frames)
    is a "numerical (wall-row drag) hold". S_w = sum_wallrow f / sum_body f is reported only when den > 0 and den >= 0.5 sum|f|, else
    UNDEFINED with the reason (a friction hold makes f < 0 on the wall row, so S_w is never >= 0.5 there); Sabs = sum_wall|f| / sum_body|f|.
  Ruptured content (C10) at the FULL writes only (the dirs holding `ruptured`): theta-weighted ruptured > 0.5 over the body, core and shell;
    the be = I proxy is FALSIFIED (0 of 44 cells on W_281 S27) and is not ported. Pieces (C11): face-connected body components holding
    >= 1% of body content. Core/shell content-weighted mean lambda1 at the be marks that also carry theta; a be-only mark (no theta, e.g. 45 ms)
    is listed as UNSCORABLE.
  The falsifiers F1, F2, F5, F40 and the numerical failures A4s (dt collapse, STOP), A4s' (mean dt over the last 5 ms, RE-PLAN) and A8 (output
    over the cap, FAIL) are evaluated from the card; A4s'' (tornExitMaxDtRatio) is scored by scripts/s28_gates.py unchanged. A falsifier
    that fires is an OUTCOME (printed, not an exit status); an instrument input that is missing is INCOMPLETE (exit 1) with the reason,
    and a tree without the mesh files or 0/U is REFUSED (exit 2).
"""
from __future__ import annotations

import argparse
import bisect
import json
import math
import re
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
B85_RUNS = REPO / "preflight/20261018-194830-am2020-main-case/case-after-run-AM2020_planar_mural_detachment/runs"
B85_SHARES = (("S261_S1", 0.000), ("S261_S2", 0.015), ("S261_S3", 0.641))   # numerics 05 L61 (na05_pair.txt C)
B85_FIRST_MARK = 5e-5                                                         # B85's gateFineEarly interval = dtMax (na05_pair.py L79)

# ---- the design's numbers -------------------------------------------------------------------------------------------------
WINDOW_S = 0.037                                    # A1: the final 37 ms window
PAST_SPLIT, THETA_GAP_LINE = 0.10, 0.05             # A1 2s
PAST_FULL, PAST_PARTIAL = 0.95, 0.25                # A1 4, 3 (and the lodged line)
Q_CLOG, Q_LEAK, SUSTAIN_S = 0.05, 0.5, 0.020        # A1 1, 2, 1c
V_LODGED = 0.01                                     # A1: |V| < 0.01 ubar
CLASS_ORDER = ("2s", "4", "3", "1", "2", "1c", "5")  # A1: in THIS order; then UNRESOLVED
LOCK_BOUNDS = ("dtFluidCo", "dtElastic", "dtBe", "dtBeAcc", "dtTransient", "dtTransport", "dtCarrier", "dtNetDiff", "dtMax")
LOCK_STRICT, LOCK_STRICT_DIV = ("dtElastic", "dtBe"), 1.01
LOCK_R, LOCK_SHARE, LOCK_MIN_STEP, LOCK_MIN_MARKS, LOCK_GRID_REL = 0.95, 0.95, 30, 9, 1e-9
Q0_RATIO, Q0_RATIO_LO, Q0_RATIO_HI = 7.982, 0.02, 0.002   # A3: 7.982 (1 - 0.02) <= ratio <= 7.982 (1 + 0.002)
A4_DRIVE, A4_WINDOW_S, A4_DT_MIN = "281", 2e-3, 5e-6
C1_STEP, C1_BAND, SPS_BAND, SPS_STEPS = 20, (0.005, 0.02), (9.6, 16.9), (3, 20)   # A5 (s/step band: rev. 2.2)
A6_OFFSET_S, A6_FLAG = 1e-3, 0.2
STALL_V, STALL_S, F3_R_MAX = 0.05, 0.020, 4.0       # section 8 FAILING
STEADY_WINDOW_S, STEADY_HORIZON_S, STEADY_LINE = 1e-3, 1e-2, 1e-3
SPLIT_NOM, SPLIT_TOL, CLOSURE_LINE, CENTRE_TOL = 0.5, 0.005, 1e-6, 0.05
DRY_PIN_REL, DRY_POUT_ABS, DRY_ECHO_REL, DRY_CLOSURE, BODY_CELLS = 1e-12, 1e-15, 1e-4, 1e-12, 13338
BODY_LINE, CORE_EPS, NEIGHBOUR_FACTOR = 0.5, 2.0, 1.75
MOVIE_SET = ("q", "thetaC", "thetaH", "Vs", "U", "p", "clotDrag", "poroPerm", "Gfield")   # section 6
DRIVES = ("35", "281")
# W_35 left the controls 2026-10-21 (design 2026-10-21-case-w281-soft.md C1): it is LEGACY here, kept in CHILD_DRIVE because
# scripts/s28_gates.py (score of returned S27/S28 W_35 data) reads s262.CHILD_DRIVE["W_35"] and its self-test uses it, and because the
# classifier's self-test plants drive-35 clots. It is not a live child: no --w-35, no required card entry, no A7 pair.
LEGACY_CHILDREN = ("W_35",)
LIVE_CHILDREN = ("W_281", "W_281_SOFT")
SOFT_CHILD, SOFT_G = "W_281_SOFT", 4.16                       # E1 = E2 = 8.32 Pa, G0 = E1/2 = 4.16 Pa sim (10x softer than W_281's 41.6)
CHILD_DRIVE = {"W_35": "35", "W_281": "281", "W_281_SOFT": "281"}
SW_HOLD, RUPT_LINE, PIECE_FRAC, SW_CANCEL = 0.5, 0.5, 0.01, 0.5   # amendment 2.1 / numerics 04 (the instruments' lines)
SOFT_PINS = {   # design 2026-10-21-case-w281-soft.md section 4 + amendment 2.1; the card's "soft" block must carry exactly these
    "instruments": {"body_line": BODY_LINE, "rupt_line": RUPT_LINE, "piece_frac": PIECE_FRAC, "cancel": SW_CANCEL, "sw_hold": SW_HOLD,
                    "core_eps_multiple": CORE_EPS},
    "F1": {"q_window_max": 0.05, "past_max": 0.25, "core_rupt_frac_max": 0.01, "core_lambda1_max": 1.30, "rw_min": 0.5},
    "F2": {"core_rupt_frac_max": 0.01, "shell_rupt_frac_min": 0.01, "core_dlambda_max": 0.3, "at_s": 0.120},
    "F5": {"body_rupt_frac_max": 0.01},
    "F40": {"at_s": 0.04, "past_max": 0.10, "q_max": 0.05},
    "A4s": {"window_s": A4_WINDOW_S, "median_dt_min": A4_DT_MIN},
    "A4s_prime": {"tail_s": 5e-3, "mean_dt_min": 1e-5},
    "A4s_dprime": {"fail_gt": 1.0, "stop_gt": 2.69},
    "A8": {"cap_gib": 3.0},
}
GATE_DRIVE = {"W_GATE_35": "35", "W_GATE_281": "281"}
PINNED = {"D0_m": 5.8333333333333326e-05, "tip_D0": 0.72643, "normal": (0.74896, 0.66262), "eps_m": 3e-6, "h_m": 7.5e-7,
          "p_in": {"35": 1.341158e-3, "281": 1.0705e-2}, "lambda_dom": {"35": 0.03385, "281": 0.27020}, "G": 41.6,
          "end_281": 0.120, "end_35": (0.150, 0.240), "gate": {"35": (3e-3, 0.027), "281": (1e-3, 0.009)}}
DRIVE_TEXT = {"35": "the calibrated 35 Pa drive", "281": "the 281 Pa drive (the vessel table)"}
ANSWER = {   # A7
    "1": "a measured-stiffness clot CLOGS without friction at {drive}",
    "2": "it lodges but LEAKS (Q/Q0 {q:.3g}): a partial clog",
    "2s": "it SPLITS on the apex",
    "3": "it does NOT clog: it enters a branch",
    "4": "it does NOT clog: it enters a branch",
    "1c": "still seating at the end: undecided",
    "5": "no contact: inconclusive at this drive",
    "UNRESOLVED": "UNRESOLVED: reported as such",
}
CONDITIONS = (   # A7, printed with every answer
    "(i) the pressure inlet caps the load at p_in, which biases toward a clog",
    "(ii) at real network pressures (1.65-4 kPa on an occluding clot), no measured G holds this wedge (physics 01/46)",
    "(iii) the wall Brinkman layer is numerical: it slows the travel and sets the entry times; only the fact of entry is physical",
)
INVERTED = "ANOMALY: an inverted pair (W_35 passes while W_281 lodges): to investigate, never an answer"
GREAT = 2.0 ** 52


class Refused(ValueError):
    pass


# ---- the card -------------------------------------------------------------------------------------------------------------
def _need(d: dict, key: str, where: str):
    if not isinstance(d, dict) or key not in d:
        raise Refused(f"card: missing key {where}.{key}")
    return d[key]


def _pin(val, want, rel, what):
    if not isinstance(val, (int, float)) or not math.isfinite(val) or abs(val - want) > rel * abs(want):
        raise Refused(f"card: {what} = {val!r}, the design pins {want!r} (rel {rel:g})")


def load_card(card: dict, need_q0: bool = False) -> dict:
    g = _need(card, "geometry", "card")
    D0 = _need(g, "D0_m", "geometry")
    _pin(D0, PINNED["D0_m"], 1e-9, "geometry.D0_m")
    tip = _need(g, "tip_m", "geometry")
    if not (isinstance(tip, list) and len(tip) == 2) or abs(tip[0] / D0 - PINNED["tip_D0"]) > 5e-6 or abs(tip[1]) > 1e-12:
        raise Refused(f"card: geometry.tip_m = {tip!r}, the design pins ({PINNED['tip_D0']} D0, 0)")
    nm = _need(g, "mouth_normals", "geometry")
    ax, ay = PINNED["normal"]
    if not (isinstance(nm, list) and len(nm) == 2 and all(isinstance(a, list) and len(a) == 2 for a in nm)) or \
            any(abs(nm[0][k] - w) > 1e-5 for k, w in enumerate((ax, ay))) or any(abs(nm[1][k] - w) > 1e-5 for k, w in enumerate((ax, -ay))):
        raise Refused(f"card: geometry.mouth_normals = {nm!r}, the design pins ({ax}, +-{ay})")
    _pin(_need(g, "eps_m", "geometry"), PINNED["eps_m"], 1e-9, "geometry.eps_m")
    _pin(_need(g, "h_m", "geometry"), PINNED["h_m"], 1e-9, "geometry.h_m")
    cx = _need(g, "centreline_x_m", "geometry")
    if not isinstance(cx, (int, float)) or not math.isfinite(cx):
        raise Refused(f"card: geometry.centreline_x_m = {cx!r}")
    drv = _need(card, "drives", "card")
    for k in DRIVES:
        d = _need(drv, k, "drives")
        _pin(_need(d, "p_in_m2_s2", f"drives.{k}"), PINNED["p_in"][k], 1e-9, f"drives.{k}.p_in_m2_s2")
        _pin(_need(d, "lambda_dom", f"drives.{k}"), PINNED["lambda_dom"][k], 1e-12, f"drives.{k}.lambda_dom")
        _pin(_need(d, "G_sim_Pa", f"drives.{k}"), PINNED["G"], 1e-12, f"drives.{k}.G_sim_Pa")
        for key in ("u_bar_m_s", "u_centreline_m_s"):
            v = _need(d, key, f"drives.{k}")
            if not isinstance(v, (int, float)) or not v > 0:
                raise Refused(f"card: drives.{k}.{key} = {v!r} (must be > 0)")
        q0 = _need(d, "Q0_m3_s", f"drives.{k}")
        if q0 is not None and (not isinstance(q0, (int, float)) or not math.isfinite(q0) or q0 == 0):
            raise Refused(f"card: drives.{k}.Q0_m3_s = {q0!r} (null or a nonzero number)")
        if need_q0 and q0 is None:
            raise Refused(f"card: drives.{k}.Q0_m3_s is null: a child cannot be scored before its gate's Q0 is on the card")
    fo = _need(card, "flux_objects", "card")
    for key in ("q_in", "q_out", "q_out1", "q_out2", "p_in", "p_out"):
        if not isinstance(_need(fo, key, "flux_objects"), str):
            raise Refused(f"card: flux_objects.{key} must be an FO name")
    ch = _need(card, "children", "card")
    for name, k in CHILD_DRIVE.items():
        if name not in ch and (name in LEGACY_CHILDREN or name == SOFT_CHILD):
            continue   # W_35 left the controls; W_281_SOFT is required where it is scored (run / score_child), not by the older card
        c = _need(ch, name, "children")
        if _need(c, "drive", f"children.{name}") != k:
            raise Refused(f"card: children.{name}.drive = {c['drive']!r}, the design's {k!r}")
        _pin(_need(c, "window_s", f"children.{name}"), WINDOW_S, 1e-12, f"children.{name}.window_s")
        ts = _need(c, "t_s", f"children.{name}")
        if not isinstance(ts, (int, float)) or ts < 0:
            raise Refused(f"card: children.{name}.t_s = {ts!r}")
        e = _need(c, "end_s", f"children.{name}")
        if k == "281":
            _pin(e, PINNED["end_281"], 1e-12, f"children.{name}.end_s")
        elif not isinstance(e, (int, float)) or not PINNED["end_35"][0] - 1e-12 <= e <= PINNED["end_35"][1] + 1e-12:
            raise Refused(f"card: children.{name}.end_s = {e!r}, the design's refit lies in {PINNED['end_35']}")
        if name == SOFT_CHILD:
            _pin(_need(c, "G_sim_Pa", f"children.{name}"), SOFT_G, 1e-12, f"children.{name}.G_sim_Pa")
    gt = _need(card, "gates", "card")
    for name, k in GATE_DRIVE.items():
        c = _need(gt, name, "gates")
        if _need(c, "drive", f"gates.{name}") != k:
            raise Refused(f"card: gates.{name}.drive = {c['drive']!r}, the design's {k!r}")
        _pin(_need(c, "movie_interval_s", f"gates.{name}"), PINNED["gate"][k][0], 1e-12, f"gates.{name}.movie_interval_s")
        _pin(_need(c, "end_s", f"gates.{name}"), PINNED["gate"][k][1], 1e-12, f"gates.{name}.end_s")
    return card


def load_soft(card: dict) -> dict:
    """The "soft" block of the soft card: every pre-registered number is read (a missing key is REFUSED) and pinned to the design's value
    (a mismatch is REFUSED); the prediction and the W_281 S27 baselines are structure-checked (their numbers are measurements/predictions,
    not pins). Returns the block."""
    s = _need(card, "soft", "card")
    for grp, keys in SOFT_PINS.items():
        g = _need(s, grp, "soft")
        for key, want in keys.items():
            _pin(_need(g, key, f"soft.{grp}"), want, 1e-12, f"soft.{grp}.{key}")
    pr = _need(s, "prediction", "soft")
    for key in ("contact_ms", "by_20ms", "by_40ms", "at_120ms", "likelihoods"):
        _need(pr, key, "soft.prediction")
    for grp, keys in (("by_20ms", ("shell_rupt_content_gt",)), ("by_40ms", ("core_rupt_content_gt", "past_each_mouth_min", "q_over_q0")),
                      ("at_120ms", ("class", "q_over_q0", "pieces_min", "body_rupt_frac_min", "core_rupt_content_gt", "shell_rupt_content_gt"))):
        for key in keys:
            _need(pr[grp], key, f"soft.prediction.{grp}")
    if not (isinstance(pr["contact_ms"], list) and len(pr["contact_ms"]) == 2):
        raise Refused(f"card: soft.prediction.contact_ms = {pr['contact_ms']!r} (a [lo, hi] pair)")
    bl = _need(s, "baselines", "soft")
    for key in ("source", "writes", "wall_drag", "lambda1"):
        _need(bl, key, "soft.baselines")
    for w, b in _need(bl, "writes", "soft.baselines").items():
        for key in ("t_s", "core_rupt_cells", "shell_rupt_cells", "shell_rupt_frac", "pieces"):
            _need(b, key, f"soft.baselines.writes.{w}")
    for w, b in _need(bl, "lambda1", "soft.baselines").items():
        for key in ("t_s", "core", "shell"):
            _need(b, key, f"soft.baselines.lambda1.{w}")
    for key in ("window_s", "Rw_max", "Sabs_max", "S_w_min", "S_w_max"):
        _need(bl["wall_drag"], key, "soft.baselines.wall_drag")
    return s


def mouths(card: dict):
    g = card["geometry"]
    T = (float(g["tip_m"][0]), float(g["tip_m"][1]))
    return T, [((float(a[0]), float(a[1])), 1.0 if a[1] > 0 else -1.0) for a in g["mouth_normals"]]


# ---- the readers ----------------------------------------------------------------------------------------------------------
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


def _read_tuples(path: Path, kind: str, n: int | None) -> list:
    b = _body(path.read_text(errors="replace"))
    m = re.match(r"internalField\s+uniform\s+\(([^)]*)\)\s*;", b)
    if m:
        if n is None:
            raise ValueError(f"{path}: uniform field and no cell count")
        return [tuple(float(x) for x in m.group(1).split())] * n
    m = re.match(rf"internalField\s+nonuniform\s+List<{kind}>\s*(\d+)\s*\(", b)
    if not m:
        raise ValueError(f"{path}: not a {kind} internalField")
    k = int(m.group(1))
    trip = re.findall(r"\(([^()]*)\)", b[m.end():].split("\n)", 1)[0])
    if len(trip) != k:
        raise ValueError(f"{path}: {len(trip)} {kind}s for {k} cells")
    return [tuple(float(x) for x in t.split()) for t in trip]


def _is_time(name: str) -> bool:
    try:
        float(name)
        return True
    except ValueError:
        return False


def read_fo(root: Path, name: str, label: str) -> list:
    """[(t, value)] of one column of postProcessing/<name>/<t0>/surfaceFieldValue.dat, restarts merged (the later start wins)."""
    base = root / "postProcessing" / name
    if not base.is_dir():
        raise Refused(f"{root.name}: no postProcessing/{name}")
    rows: dict = {}
    for _, d in sorted((float(p.name), p) for p in base.iterdir() if p.is_dir() and _is_time(p.name)):
        f = d / "surfaceFieldValue.dat"
        if not f.is_file():
            continue
        col = None
        for line in f.read_text(errors="replace").splitlines():
            if line.startswith("#"):
                head = line.lstrip("#")
                labels = [s.strip() for s in (head.split("\t") if "\t" in head else head.split())]
                if labels and labels[0] == "Time":
                    if label not in labels:
                        raise Refused(f"{f}: no column {label!r} in {labels}")
                    col = labels.index(label)
                continue
            parts = line.split()
            if col is None or len(parts) <= col:
                continue
            rows[float(parts[0])] = float(parts[col])
    if not rows:
        raise Refused(f"{root.name}: postProcessing/{name} holds no records")
    return sorted(rows.items())


def _kv(s: str) -> dict:
    return dict(re.findall(r"(\w+)=(\S+)", s))


def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def parse_log(text: str) -> dict:
    rows = lambda p: [_kv(m) for m in re.findall(rf"^{p} (.*)$", text, re.M)]
    nan_lines = [l for l in text.splitlines() if l.startswith("PHASE_CLOT_") and re.search(r"=(-?nan|-?inf)\b", l, re.I)]
    return {"dt": rows("PHASE_CLOT_DT"), "lambda": rows("PHASE_CLOT_LAMBDA"),
            "minor": [_num(r.get("beMinMinor")) for r in rows("PHASE_CLOT_EULERIAN")],
            "f3": [_num(r.get("rMax")) for r in rows("PHASE_CLOT_S25_F3")],
            "exec": [float(x) for x in re.findall(r"^ExecutionTime = (\S+) s", text, re.M)], "nan_lines": nan_lines}


def dt_rows_from_file(path: Path) -> list:
    """The PHASE_CLOT_DT lines of a (large) log, streamed."""
    out = []
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b"PHASE_CLOT_DT "):
                out.append(_kv(line.decode("latin1")))
    return out


class Case:
    def __init__(self, root: Path, fields: bool = True):
        self.root = Path(root)
        lp = self.root / "log.phaseClotAxisymmetricFluid"
        if not lp.is_file():
            raise Refused(f"{self.root}: no log.phaseClotAxisymmetricFluid")
        self.log = parse_log(lp.read_text(errors="replace"))
        self.times = sorted((float(p.name), p.name) for p in self.root.iterdir()
                            if p.is_dir() and _is_time(p.name) and float(p.name) > 0)
        self.V = self.C = None
        self.n = 0
        if fields:
            for f in ("Vc", "Ccx", "Ccy"):
                if not (self.root / "0" / f).is_file():
                    raise Refused(f"{self.root}: no 0/{f}")
            self.V = read_scalar(self.root / "0" / "Vc")
            self.n = len(self.V)
            self.C = list(zip(read_scalar(self.root / "0" / "Ccx", self.n), read_scalar(self.root / "0" / "Ccy", self.n)))
        pp = self.root / "constant" / "phaseClotProperties"
        m = re.search(r"^\s*skeletonVolumeFraction\s+(\S+?);", pp.read_text(), re.M) if pp.is_file() else None
        self.phi0 = float(m.group(1)) if m else None
        self._mesh = None
        self._rho = None

    def rho(self) -> float:
        """The skeleton density of constant/phaseClotProperties (`rho [dims] value;`), for the wall-drag force. REFUSED when absent."""
        if self._rho is None:
            pp = self.root / "constant" / "phaseClotProperties"
            m = re.search(r"^\s*rho\s+\[[^\]]*\]\s+(\S+?);", pp.read_text(errors="replace"), re.M) if pp.is_file() else None
            if not m:
                raise Refused(f"{self.root}: no `rho [dims] value;` in constant/phaseClotProperties (the wall-drag share needs it)")
            self._rho = float(m.group(1))
        return self._rho

    def mesh(self):
        """(owner, neighbour, wall-row cell set, adjacency) from constant/polyMesh/{owner,neighbour,boundary} and 0/U, read once. REFUSED when a
        file is missing, the cell counts disagree, or a wall patch is not noSlip (or the reverse)."""
        if self._mesh is None:
            for f in ("constant/polyMesh/owner", "constant/polyMesh/neighbour", "constant/polyMesh/boundary", "0/U"):
                if not (self.root / f).is_file():
                    raise Refused(f"{self.root}: no {f} (the wall-drag share and the pieces need the mesh and the wall condition)")
            own = read_label_list(self.root / "constant/polyMesh/owner")
            nei = read_label_list(self.root / "constant/polyMesh/neighbour")
            if max(own) + 1 != self.n:
                raise Refused(f"{self.root}: polyMesh/owner addresses {max(own) + 1} cells, 0/Vc holds {self.n}")
            self._mesh = (own, nei, wall_row(own, wall_patches(self.root)), adjacency(own, nei, self.n))
        return self._mesh

    def has(self, name: str, field: str) -> bool:
        return (self.root / name / field).is_file()

    def theta(self, name: str):
        d = self.root / name
        if (d / "thetaC").is_file() and (d / "thetaH").is_file():
            return [a + b for a, b in zip(read_scalar(d / "thetaC", self.n), read_scalar(d / "thetaH", self.n))]
        if (d / "q").is_file():
            if self.phi0 is None:
                raise Refused(f"{self.root}: q without phi0 (constant/phaseClotProperties)")
            return [self.phi0 * (1.0 - x) for x in read_scalar(d / "q", self.n)]
        return None

    def q(self, name: str, th: list) -> list:
        if (self.root / name / "q").is_file():
            return read_scalar(self.root / name / "q", self.n)
        return [1.0 - t / self.phi0 for t in th]


# ---- the soft child's mesh readers and instruments (nm04_instruments.py, ported; stdlib only) ---------------------------------------
def read_label_list(path: Path) -> list:
    t = Path(path).read_text(errors="replace")
    i = t.find("}")                                 # end of the FoamFile header
    m = re.compile(r"\n(\d+)\s*\n\(").search(t, i)
    if not m:
        raise Refused(f"{path}: not a labelList")
    k = int(m.group(1))
    vals = t[m.end():].split(")", 1)[0].split()
    if len(vals) != k:
        raise Refused(f"{path}: {len(vals)} labels for {k}")
    return [int(v) for v in vals]


def wall_patches(root: Path) -> list:
    """[(name, startFace, nFaces)] of the no-slip walls: polyMesh type wall AND 0/U type noSlip, each both or REFUSED."""
    b = (Path(root) / "constant/polyMesh/boundary").read_text(errors="replace")
    pm = {n: (ty, int(nf), int(sf)) for n, ty, nf, sf in
          re.findall(r"(\w+)\s*\{[^{}]*?type\s+(\w+);[^{}]*?nFaces\s+(\d+);[^{}]*?startFace\s+(\d+);[^{}]*?\}", b)}
    u = (Path(root) / "0/U").read_text(errors="replace")
    ubc = dict(re.findall(r"(\w+)\s*\{[^{}]*?type\s+(\w+);", u[u.find("boundaryField"):]))
    out = []
    for n, (ty, nf, sf) in pm.items():
        ns = ubc.get(n) == "noSlip"
        if (ty == "wall") != ns:
            raise Refused(f"patch {n}: polyMesh type {ty}, U {ubc.get(n)}: wall and noSlip disagree")
        if ns:
            out.append((n, sf, nf))
    if not out:
        raise Refused(f"{root}: no no-slip wall patch in constant/polyMesh/boundary and 0/U")
    return out


def wall_row(owner: list, patches: list) -> set:
    return {owner[f] for _, sf, nf in patches for f in range(sf, sf + nf)}


def adjacency(owner: list, neighbour: list, n: int) -> list:
    adj = [[] for _ in range(n)]
    for f, c in enumerate(neighbour):
        adj[owner[f]].append(c)
        adj[c].append(owner[f])
    return adj


def wall_drag_share(V, q, K, U, Vs, wall: set, rho: float) -> dict:
    """C8. S_w = sum_{wall row & body} f / sum_body f, f = rho K (U - Vs)_x V, body = q < 0.5.
    SIGN HANDLING: f is the x force of the fluid ON the skeleton. Driving drag is f > 0; a wall-row cell whose skeleton outruns the no-slip
    fluid has f < 0 (it resists). S_w is reported only when the body sum is downstream-positive AND not a cancellation: den > 0 and
    den >= SW_CANCEL sum|f|; otherwise None with the reason 'UNDEFINED: ...'. Its parts are always returned: Sabs = sum_wall|f| / sum_body|f|
    (in [0, 1] by construction) and Rw = -sum_wall min(f, 0) / sum_body max(f, 0) (the share of the downstream drag that the wall row's
    resisting drag cancels). A wall-row FRICTION hold shows as f < 0 there: S_w < 0 or undefined, never >= 0.5; Rw is the line that sees
    it (amendment 2.1 item 1): the attribution 'numerical (wall-row drag) hold' iff Rw >= SW_HOLD."""
    body = [i for i in range(len(q)) if q[i] < BODY_LINE]
    f = {i: rho * K[i] * (U[i][0] - Vs[i][0]) * V[i] for i in body}
    wb = [i for i in body if i in wall]
    num = sum(f[i] for i in wb)
    den = sum(f.values())
    absb = sum(abs(v) for v in f.values())
    absw = sum(abs(f[i]) for i in wb)
    posb = sum(v for v in f.values() if v > 0)
    negw = sum(max(-f[i], 0.0) for i in wb)
    out = {"body": len(body), "wall_body": len(wb), "num": num, "den": den, "abs_body": absb,
           "Sabs": absw / absb if absb > 0 else None, "Rw": negw / posb if posb > 0 else None,
           "cancel": den / absb if absb > 0 else None}
    if not den > 0:
        out["S_w"], out["why"] = None, "UNDEFINED: body x-drag not downstream (den <= 0)"
    elif den < SW_CANCEL * absb:
        out["S_w"], out["why"] = None, f"UNDEFINED: body x-drag cancels (den/sum|f| = {den / absb:.3f} < {SW_CANCEL})"
    else:
        out["S_w"], out["why"] = num / den, ("WALL-ROW CARRIES THE PUSH" if num / den >= SW_HOLD else "S_w < 0.5")
    out["Rw_verdict"] = ("WALL-ROW FRICTION HOLD" if (out["Rw"] or 0) >= SW_HOLD else "Rw < 0.5")
    return out


def ruptured_content(th, V, rup, core: dict) -> dict:
    """C10. content = theta V; ruptured content = content of the body cells with ruptured > RUPT_LINE, for body, core and shell (core_flags)."""
    out = {}
    for tag, sel in (("body", list(core)), ("core", [i for i in core if core[i]]), ("shell", [i for i in core if not core[i]])):
        c = sum(th[i] * V[i] for i in sel)
        r = [i for i in sel if rup[i] > RUPT_LINE]
        rc = sum(th[i] * V[i] for i in r)
        out[tag] = {"cells": len(sel), "content": c, "rupt_cells": len(r), "rupt_content": rc, "rupt_frac": rc / c if c > 0 else None}
    return out


def pieces(tp, th, V, adj: list) -> dict:
    """C11. Face-connected components of the body (tp >= BODY_LINE); a piece holds >= PIECE_FRAC of the body content, smaller ones are fringe."""
    body = [i for i in range(len(tp)) if tp[i] >= BODY_LINE]
    isb = set(body)
    seen, comps = set(), []
    for s in body:
        if s in seen:
            continue
        stack, comp = [s], []
        seen.add(s)
        while stack:
            c = stack.pop()
            comp.append(c)
            for d in adj[c]:
                if d in isb and d not in seen:
                    seen.add(d)
                    stack.append(d)
        comps.append((sum(th[i] * V[i] for i in comp), len(comp)))
    tot = sum(c for c, _ in comps)
    comps.sort(reverse=True)
    big = [(c, n) for c, n in comps if tot > 0 and c >= PIECE_FRAC * tot]
    return {"components": len(comps), "pieces": len(big), "piece_shares": [c / tot for c, _ in big],
            "piece_cells": [n for _, n in big], "fringe_share": 1 - sum(c for c, _ in big) / tot if tot > 0 else None}


# ---- statistics -----------------------------------------------------------------------------------------------------------
def lsq(ts: list, ys: list):
    """(slope, SE of the slope); None below 3 points or with no time spread."""
    n = len(ts)
    if n < 3:
        return None
    tm, ym = sum(ts) / n, sum(ys) / n
    sxx = sum((t - tm) ** 2 for t in ts)
    if sxx <= 0:
        return None
    b = sum((t - tm) * (y - ym) for t, y in zip(ts, ys)) / sxx
    a = ym - b * tm
    res = sum((y - a - b * t) ** 2 for t, y in zip(ts, ys))
    return b, math.sqrt(max(res, 0.0) / (n - 2) / sxx)


def speed(frames: list):
    """(|V|, SE, |V| + 2 SE) of the centroid over the frames; None below 3 frames."""
    ts = [f["t"] for f in frames]
    fx, fy = lsq(ts, [f["X"][0] for f in frames]), lsq(ts, [f["X"][1] for f in frames])
    if fx is None or fy is None:
        return None
    s = math.hypot(fx[0], fy[0])
    se = math.hypot(fx[0] * fx[1], fy[0] * fy[1]) / s if s > 0 else math.hypot(fx[1], fy[1])
    return s, se, s + 2.0 * se


def window_mean(series: list, t0: float, t1: float):
    """the time-weighted (trapezoid) mean of [(t, v)] over [t0, t1]; None below 2 records."""
    pts = [(t, v) for t, v in series if t0 - 1e-12 <= t <= t1 + 1e-12]
    if len(pts) < 2 or pts[-1][0] <= pts[0][0]:
        return None
    a = sum(0.5 * (v0 + v1) * (t1_ - t0_) for (t0_, v0), (t1_, v1) in zip(pts, pts[1:]))
    return a / (pts[-1][0] - pts[0][0])


def trailing_run(series: list, line: float) -> float:
    """the duration of the trailing run of records with v <= line (0 when the last record is above it)."""
    if not series or series[-1][1] > line:
        return 0.0
    i = len(series) - 1
    while i > 0 and series[i - 1][1] <= line:
        i -= 1
    return series[-1][0] - series[i][0]


# ---- the field instruments ------------------------------------------------------------------------------------------------
def frame_obs(case: Case, name: str, th: list, card: dict) -> dict:
    T, ms = mouths(card)
    g = card["geometry"]
    eps, h = g["eps_m"], g["h_m"]
    phi0 = case.phi0
    w = [a * v for a, v in zip(th, case.V)]
    tot = sum(w)
    if not tot > 0:
        raise Refused(f"{case.root.name}/{name}: zero content")
    X = (sum(wi * p[0] for wi, p in zip(w, case.C)) / tot, sum(wi * p[1] for wi, p in zip(w, case.C)) / tot)
    past = []
    for (ax, ay), sg in ms:
        past.append(sum(wi for wi, p in zip(w, case.C) if (p[0] - T[0]) * ax + (p[1] - T[1]) * ay > 0 and sg * p[1] > 0) / tot)
    q = case.q(name, th)
    front = min((math.hypot(p[0] - T[0], p[1] - T[1]) for qi, p in zip(q, case.C) if qi <= 0.5), default=math.inf)
    near = [t / phi0 for t, p in zip(th, case.C) if math.hypot(p[0] - T[0], p[1] - T[1]) <= eps]
    gap_max = max(near) if near else None
    return {"t": float(name), "content": tot, "X": X, "past": past, "front": front, "contact": front <= eps + h,
            "gap_max": gap_max, "gap": gap_max is not None and gap_max < THETA_GAP_LINE}


def _eig_max(b) -> float:
    xx, xy, xz, yy, yz, zz = b
    if xz == 0 and yz == 0:
        m, d = 0.5 * (xx + yy), math.hypot(0.5 * (xx - yy), xy)
        return max(m + d, zz)
    M = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]
    for _ in range(64):   # cyclic Jacobi
        off = M[0][1] ** 2 + M[0][2] ** 2 + M[1][2] ** 2
        if off <= 1e-30 * (M[0][0] ** 2 + M[1][1] ** 2 + M[2][2] ** 2) or off == 0:
            break
        for p in range(2):
            for r in range(p + 1, 3):
                if M[p][r] == 0:
                    continue
                th = (M[r][r] - M[p][p]) / (2.0 * M[p][r])
                t = (1.0 if th >= 0 else -1.0) / (abs(th) + math.hypot(th, 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(3):
                    a, bb = M[k][p], M[k][r]
                    M[k][p], M[k][r] = c * a - s * bb, s * a + c * bb
                for k in range(3):
                    a, bb = M[p][k], M[r][k]
                    M[p][k], M[r][k] = c * a - s * bb, s * a + c * bb
    return max(M[i][i] for i in range(3))


def _grid(C: list, idx, g: float) -> dict:
    out: dict = {}
    for i in idx:
        out.setdefault((math.floor(C[i][0] / g), math.floor(C[i][1] / g)), []).append(i)
    return out


def _within(grid: dict, g: float, P, r: float, C: list):
    k = math.ceil(r / g)
    bx, by = math.floor(P[0] / g), math.floor(P[1] / g)
    for i in range(bx - k, bx + k + 1):
        for j in range(by - k, by + k + 1):
            for c in grid.get((i, j), ()):
                d = math.hypot(C[c][0] - P[0], C[c][1] - P[1])
                if d <= r:
                    yield c, d


def core_flags(C: list, tp: list, eps: float) -> dict:
    """{body cell: True if core}: core = more than CORE_EPS eps from the theta/phi0 = BODY_LINE contour."""
    body = [i for i, t in enumerate(tp) if t >= BODY_LINE]
    g = eps
    allg = _grid(C, range(len(C)), g)
    pts = []
    for b in body:
        nn = math.inf
        r = g
        while nn == math.inf and r <= 64 * g:
            nn = min((d for c, d in _within(allg, g, C[b], r, C) if c != b), default=math.inf)
            r *= 2
        if nn == math.inf:
            continue
        for c, d in _within(allg, g, C[b], NEIGHBOUR_FACTOR * nn, C):
            if c != b and tp[c] < BODY_LINE:
                f = (tp[b] - BODY_LINE) / (tp[b] - tp[c])
                pts.append((C[b][0] + f * (C[c][0] - C[b][0]), C[b][1] + f * (C[c][1] - C[b][1])))
    pg = _grid(pts, range(len(pts)), g)
    lim = CORE_EPS * eps
    out = {}
    for b in body:
        out[b] = next(_within(pg, g, C[b], lim, pts), None) is None
    return out


def lambda1_obs(case: Case, name: str, th: list, card: dict, core: dict | None = None) -> dict:
    """core: the frame's core_flags when the caller already computed them (the soft child's instruments share one split per frame)."""
    be = _read_tuples(case.root / name / "be", "symmTensor", case.n)
    tp = [t / case.phi0 for t in th]
    if core is None:
        core = core_flags(case.C, tp, card["geometry"]["eps_m"])
    lam = {i: math.sqrt(_eig_max(be[i])) for i in core}
    w = {i: th[i] * case.V[i] for i in core}
    out = {"t": float(name), "body_cells": len(core)}
    for tag, sel in (("body", list(core)), ("core", [i for i in core if core[i]]), ("shell", [i for i in core if not core[i]])):
        sw = sum(w[i] for i in sel)
        if not sel or not sw > 0:
            out[tag] = None
            continue
        imax = max(sel, key=lambda i: lam[i])
        out[tag] = {"cells": len(sel), "mean": sum(w[i] * lam[i] for i in sel) / sw, "max": lam[imax], "at": case.C[imax],
                    "max_in_core": bool(core[imax])}
    return out


def soft_frame(case: Case, name: str, th: list, core: dict | None) -> dict:
    """The soft child's per-frame instruments. Rw/S_w/Sabs where the frame holds clotDrag, U and Vs (q or theta gives the body); ruptured
    content by core and shell, and pieces, where it holds `ruptured` (a full write); `core` is that frame's core_flags."""
    out = {"t": float(name)}
    _, _, wall, adj = case.mesh()
    d = case.root / name
    if all((d / f).is_file() for f in ("clotDrag", "U", "Vs")):
        out["drag"] = wall_drag_share(case.V, case.q(name, th), read_scalar(d / "clotDrag", case.n), _read_tuples(d / "U", "vector", case.n),
                                      _read_tuples(d / "Vs", "vector", case.n), wall, case.rho())
    if (d / "ruptured").is_file():
        out["rupt"] = ruptured_content(th, case.V, read_scalar(d / "ruptured", case.n), core)
        out["pieces"] = pieces([x / case.phi0 for x in th], th, case.V, adj)
    return out


def a4s_prime(steps: list, tail_s: float, line: float):
    """A4s': the mean deltaT over the last tail_s of the session's steps [(time, dt)]; (mean, tripped). None for an empty log."""
    if not steps:
        return None
    t1 = steps[-1][0]
    dts = [dt for t, dt in steps if t >= t1 - tail_s - 1e-12]
    mean = sum(dts) / len(dts)
    return mean, mean < line


def output_gib(root: Path) -> float:
    """A8: the bytes of this session's time directories (names that are numbers > 0), in GiB."""
    tot = 0
    for p in Path(root).iterdir():
        if p.is_dir() and _is_time(p.name) and float(p.name) > 0:
            tot += sum(f.stat().st_size for f in p.rglob("*") if f.is_file())
    return tot / 2.0 ** 30


# ---- the partition (A1) ---------------------------------------------------------------------------------------------------
def _rule(cls: str, o: dict) -> bool:
    p1, p2 = o["past"]
    pmax = max(p1, p2)
    v, vline = o["v_upper"], V_LODGED * o["u_bar"]
    # 1, 2 and 1c are LODGED/SEATED classes: they presume contact (physics 04 L46, L77; CE ruling 2026-10-19). A clot that stalls
    # in the parent without reaching the tip is class 5, never "clogged".
    seated = pmax < PAST_PARTIAL and o["ever_contact"]
    if cls == "2s":
        return p1 >= PAST_SPLIT and p2 >= PAST_SPLIT and o["gap"]
    if cls == "4":
        return pmax >= PAST_FULL
    if cls == "3":
        return PAST_PARTIAL <= pmax < PAST_FULL
    if cls == "1":
        return o["q_sustain_s"] >= SUSTAIN_S and seated and v is not None and v < vline
    if cls == "2":
        return o["q_mean"] is not None and Q_CLOG < o["q_mean"] <= Q_LEAK and seated and v is not None and v < vline
    if cls == "1c":
        return o["q_mean"] is not None and o["q_mean"] <= Q_LEAK and seated and v is not None and v >= vline
    if cls == "5":
        return not o["ever_contact"]
    raise ValueError(cls)


def classify(o: dict) -> str:
    for cls in CLASS_ORDER:
        if _rule(cls, o):
            return cls
    return "UNRESOLVED"


# ---- the lock test (A2) ---------------------------------------------------------------------------------------------------
def lock_r(row: dict):
    lim = [float(row[k]) / (LOCK_STRICT_DIV if k in LOCK_STRICT else 1.0) for k in LOCK_BOUNDS if k in row]
    return float(row["deltaT"]) / min(lim) if lim else None


def lock_test(rows: list, interval: float, end: float, written) -> dict:
    """rows: PHASE_CLOT_DT key dicts; written: the written movie times (t > 0), or None when no directories are available (then
    the test cannot PASS)."""
    rs = []
    for row in rows:
        if int(row["step"]) < LOCK_MIN_STEP or float(row["time"]) <= interval:
            continue
        r = lock_r(row)
        if r is not None:
            rs.append(r)
    share = sum(1 for r in rs if r >= LOCK_R) / len(rs) if rs else 0.0
    out = {"counted": len(rs), "share": share, "median_r": statistics.median(rs) if rs else None, "share_ok": bool(rs) and share >= LOCK_SHARE}
    planned = math.floor(end / interval + 1e-9)
    if written is None:
        out.update(marks=None, planned=planned, verdict="FAIL" if not out["share_ok"] else "NOT EVALUATED (no directories)")
        return out
    off = [t for t in written if abs(t - round(t / interval) * interval) > LOCK_GRID_REL * interval]
    out.update(marks=len(written), planned=planned, off_grid=off)
    ok = out["share_ok"] and len(written) >= LOCK_MIN_MARKS and not off and len(written) == planned
    out["verdict"] = "PASS" if ok else "FAIL"
    return out


def movie_times(case: Case) -> list:
    return [t for t, name in case.times if all(case.has(name, f) for f in MOVIE_SET)]


# ---- launch 1: the gates (section 8; A3) ----------------------------------------------------------------------------------
def flux_series(case: Case, card: dict) -> dict:
    fo = card["flux_objects"]
    return {k: read_fo(case.root, fo[k], "orientedSum(phi)") for k in ("q_in", "q_out", "q_out1", "q_out2")}


def _joined(s: dict, keys) -> list:
    common = set.intersection(*(set(t for t, _ in s[k]) for k in keys))
    d = {k: dict(s[k]) for k in keys}
    return [(t,) + tuple(d[k][t] for k in keys) for t in sorted(common) if t > 0]


def gate_checks(s: dict, u_column: list, u_cal: float) -> dict:
    """s: the flux series; u_column: U_x over the centreline column at the last U write."""
    qin = [(t, v) for t, v in s["q_in"] if t > 0]
    if len(qin) < 3:
        raise Refused("gate: fewer than 3 Q_in records")
    q0 = qin[-1][1]
    rows = _joined(s, ("q_in", "q_out", "q_out1", "q_out2"))
    if not rows:
        raise Refused("gate: no common flux records")
    # A gate with no inlet flux (or no daughter flux) is a FAIL line, never an exception: every ratio below divides by it.
    if not math.isfinite(q0) or q0 == 0 or any(a == 0 for _, a, *_ in rows) or rows[-1][3] + rows[-1][4] == 0:
        return {"Q0": q0, "steady": None, "split": None, "closure": None, "closure_planes": None, "u_centreline": None, "u_cal": u_cal,
                "checks": {"Q_in and Q_out1 + Q_out2 nonzero and finite (no flow through the gate)": False}}
    tail = [(t, v) for t, v in qin if t >= qin[-1][0] - STEADY_WINDOW_S - 1e-15]
    fit = lsq([t for t, _ in tail], [v for _, v in tail])
    steady = abs(fit[0]) * STEADY_HORIZON_S / abs(q0) if fit else None
    clos = max(abs(a + b) / abs(a) for _, a, b, _c, _d in rows)
    clos_p = max(abs(a + c + d) / abs(a) for _, a, _b, c, d in rows)
    _, _, _, q1, q2 = rows[-1]
    split = q1 / (q1 + q2)
    ucl = max(u_column) if u_column else None
    out = {"Q0": q0, "steady": steady, "split": split, "closure": clos, "closure_planes": clos_p, "u_centreline": ucl, "u_cal": u_cal}
    out["checks"] = {
        "Q0 steady": steady is not None and steady < STEADY_LINE,
        "split 0.500 +- 0.005": abs(split - SPLIT_NOM) <= SPLIT_TOL,
        "flux closure < 1e-6": clos < CLOSURE_LINE and clos_p < CLOSURE_LINE,
        "centreline +-5%": ucl is not None and abs(ucl / u_cal - 1.0) <= CENTRE_TOL,
    }
    return out


def q0_ratio_ok(q35: float, q281: float):
    if not (math.isfinite(q35) and math.isfinite(q281)) or q35 == 0:
        return None, False
    r = q281 / q35
    return r, Q0_RATIO * (1.0 - Q0_RATIO_LO) <= r <= Q0_RATIO * (1.0 + Q0_RATIO_HI)


def centreline_column(case: Case, card: dict) -> list:
    us = [name for _, name in case.times if case.has(name, "U")]
    if not us:
        raise Refused(f"{case.root.name}: no write holds U")
    U = _read_tuples(case.root / us[-1] / "U", "vector", case.n)
    xc, h = card["geometry"]["centreline_x_m"], card["geometry"]["h_m"]
    col = [u[0] for u, p in zip(U, case.C) if abs(p[0] - xc) <= 0.5 * h]
    if not col:
        raise Refused(f"{case.root.name}: no cell centre within h/2 of centreline_x_m {xc!r}")
    return col


def score_gates(card: dict, dirs: dict, out: list) -> dict:
    res = {}
    for name, d in dirs.items():
        k = GATE_DRIVE[name]
        c = Case(d)
        g = gate_checks(flux_series(c, card), centreline_column(c, card), card["drives"][k]["u_centreline_m_s"])
        gi = card["gates"][name]
        lk = lock_test(c.log["dt"], gi["movie_interval_s"], gi["end_s"], movie_times(c))
        res[name] = {"gate": g, "lock": lk}
        out.append(f"== {name} (drive {k}): Q0 = {g['Q0']!r} m3/s (write this on the card as drives.{k}.Q0_m3_s)")
        for key, ok in g["checks"].items():
            out.append(f"   {key}: {'PASS' if ok else 'FAIL'}")
        out.append(f"      steady {g['steady']}; split {g['split']!r}; closure {g['closure']!r} / planes {g['closure_planes']!r}; "
                   f"centreline {g['u_centreline']} vs {g['u_cal']}")
        out.append(f"   lock test (A2): {lk['verdict']}: counted {lk['counted']}, share r >= 0.95 = {lk['share']:.3f}, median r "
                   f"{lk['median_r']}, marks {lk['marks']}/{lk['planned']} planned, off grid {lk.get('off_grid')}")
    if "W_GATE_35" in res and "W_GATE_281" in res:
        r, ok = q0_ratio_ok(res["W_GATE_35"]["gate"]["Q0"], res["W_GATE_281"]["gate"]["Q0"])
        res["ratio"] = {"ratio": r, "ok": ok}
        out.append(f"== Q0(281)/Q0(35) = {r!r} in [{Q0_RATIO*(1-Q0_RATIO_LO):.4f}, {Q0_RATIO*(1+Q0_RATIO_HI):.4f}] (A3, one-sided): "
                   f"{'PASS' if ok else 'FAIL'}")
    return res


# ---- the dry runs (section 8; A5) -----------------------------------------------------------------------------------------
def dry_checks(lg: dict, s: dict, drive: dict) -> dict:
    """lg: parse_log; s: {q_in, q_out, q_out1, q_out2, p_in, p_out} series."""
    if drive.get("inlet") == "fanPressure":
        # "p_in echoed" is a CONSTANT-inlet check. A fanPressure inlet (case Y_MM) carries p = P - R Q - 0.5 |U|^2, which moves with the flow, so there is no constant to echo and the
        # card's Q0 / p_in belong to y_gate/y_mm_gates (G4 is the identity, G5 the flow): refused by name, never scored against a pinned value (08-red-team-reviewer #2).
        raise Refused("dry_checks: the drive is a fanPressure inlet; its p_in is not a constant (score it with scripts/y_gate/y_mm_gates.py: G4 the identity, Q0 from the Y_MM scorer card)")
    chk, rep = {}, {}
    chk["no nan/inf"] = not lg["nan_lines"]
    chk["SPD"] = bool(lg["minor"]) and all(m is not None and m > 0 for m in lg["minor"])
    pin = [v for t, v in s["p_in"] if t > 0]
    pout = [v for t, v in s["p_out"] if t > 0]
    chk["p_in echoed"] = bool(pin) and all(abs(v - drive["p_in_m2_s2"]) <= DRY_PIN_REL * drive["p_in_m2_s2"] for v in pin) and \
        bool(pout) and all(abs(v) <= DRY_POUT_ABS for v in pout)
    lam = lg["lambda"]
    chk["lambdaDom echoed"] = bool(lam) and all(_num(r.get("lambdaDom")) is not None and
                                                abs(float(r["lambdaDom"]) - drive["lambda_dom"]) <= DRY_ECHO_REL * drive["lambda_dom"] for r in lam)
    chk["G echoed"] = bool(lam) and all(_num(r.get("G")) is not None and abs(float(r["G"]) - drive["G_sim_Pa"]) <= DRY_ECHO_REL * drive["G_sim_Pa"]
                                        for r in lam)
    rows = _joined(s, ("q_in", "q_out", "q_out1", "q_out2"))
    # a zero Q_in makes the closure infinite (a FAIL line), never a ZeroDivisionError (verification 15, L-b)
    clos = max((abs(a + b) / abs(a) if a else math.inf for _, a, b, _c, _d in rows), default=None)
    sums = max((abs(c + d - b) / abs(a) if a else math.inf for _, a, b, c, d in rows), default=None)
    chk["flux closure"] = clos is not None and clos <= DRY_CLOSURE and sums <= DRY_CLOSURE
    first = next((r for r in lam if r.get("step") == "1"), None)
    rep["clotCells_1"] = int(first["clotCells"]) if first and "clotCells" in first else None
    chk["body cells 13,338"] = rep["clotCells_1"] == BODY_CELLS
    st = next((r for r in lg["dt"] if r.get("step") == str(C1_STEP)), None)
    c1 = float(st["deltaT"]) / float(st["time"]) if st else None
    ex = lg["exec"]
    inc = [ex[k - 1] - ex[k - 2] for k in range(SPS_STEPS[0], SPS_STEPS[1] + 1) if k - 1 < len(ex)]
    sps = statistics.median(inc) if len(inc) == SPS_STEPS[1] - SPS_STEPS[0] + 1 else None
    rep.update(c1=c1, sps=sps, closure=clos, planes_vs_patch=sums)
    a5 = {"C1 dt/t at step 20 in [0.005, 0.02]": c1 is not None and C1_BAND[0] <= c1 <= C1_BAND[1],
          "s/step in [9.6, 16.9]": sps is not None and SPS_BAND[0] <= sps <= SPS_BAND[1]}
    return {"checks": chk, "a5": a5, "report": rep}


def score_dry(card: dict, dirs: dict, out: list) -> dict:
    res = {}
    fo = card["flux_objects"]
    for name, (k, d) in dirs.items():
        c = Case(d, fields=False)
        s = flux_series(c, card)
        s["p_in"] = read_fo(c.root, fo["p_in"], "areaAverage(p)")
        s["p_out"] = read_fo(c.root, fo["p_out"], "areaAverage(p)")
        r = dry_checks(c.log, s, card["drives"][k])
        res[name] = r
        out.append(f"== {name} (drive {k}) dry run: {r['report']}")
        for key, ok in r["checks"].items():
            out.append(f"   {key}: {'PASS' if ok else 'FAIL'}")
        for key, ok in r["a5"].items():
            out.append(f"   A5 {key}: {'in band' if ok else 'RE-PLAN (outside the band; launches 2-3 are re-planned before they start)'}")
    return res


# ---- the children (sections 5, 8; A1, A4, A6, A7) -------------------------------------------------------------------------
def a4_collapse(steps: list, t_c):
    """the first 2 ms window of steps after contact whose median dt < 5e-6, or None. steps: [(t, dt)]."""
    if t_c is None:
        return None
    post = [(t, d) for t, d in steps if t >= t_c]
    j, win = 0, []
    for i in range(len(post)):
        t0 = post[i][0]
        while j < len(post) and post[j][0] <= t0 + A4_WINDOW_S:
            bisect.insort(win, post[j][1])
            j += 1
        if j >= len(post):
            break   # the window is not a full 2 ms
        if statistics.median(win) < A4_DT_MIN:
            return t0, statistics.median(win)
        win.pop(bisect.bisect_left(win, post[i][1]))
    return None


def travel(frames: list, t_s: float, t_c, u_bar: float) -> dict:
    """A6 flag and the section 8 stall FAIL."""
    t1 = t_c if t_c is not None else frames[-1]["t"]
    tr = [f for f in frames if t_s + A6_OFFSET_S - 1e-12 <= f["t"] <= t1 + 1e-12]
    sp = speed(tr)
    v = sp[0] if sp else None
    fr = lsq([f["t"] for f in tr], [f["front"] for f in tr]) if tr and all(math.isfinite(f["front"]) for f in tr) else None
    pre = [f for f in frames if t_s + A6_OFFSET_S - 1e-12 <= f["t"] and (t_c is None or f["t"] < t_c)]
    stall = None
    for i in range(len(pre)):
        j = next((k for k in range(i, len(pre)) if pre[k]["t"] - pre[i]["t"] >= STALL_S - 1e-12), None)
        if j is None:
            break
        s = speed(pre[i:j + 1])
        if s is not None and s[0] < STALL_V * u_bar:
            stall = (pre[i]["t"], pre[j]["t"], s[0])
            break
    return {"v_travel": v, "v_front": -fr[0] if fr else None, "flag": v is not None and v < A6_FLAG * u_bar, "stall": stall,
            "window": (t_s + A6_OFFSET_S, t1)}


def _fmt(v, f=".4g"):
    return "None" if v is None else format(v, f)


def _at(rows: list, t: float, tol: float = 1e-9):
    """The row of [{"t": ...}] at time t (within tol), else None."""
    return next((r for r in rows if abs(r["t"] - t) <= tol), None)


def soft_score(card: dict, soft: dict, name: str, case: Case, res: dict, sf: list, l1: list, be_only: list, qq: list, steps: list,
               out: list, fails: list, replan: list) -> dict:
    """The soft child's instruments and verdict lines (design 2026-10-21-case-w281-soft.md section 4 + amendment 2.1). sf = soft_frame rows,
    l1 = lambda1 rows (theta-bearing be marks), be_only = be marks without theta. Appends to out; a missing instrument input is an
    INCOMPLETE line in `fails`, a tripped A4s' a line in `replan`. The F-falsifiers and the prediction are evaluated for W_281_SOFT only
    and are OUTCOMES (never an exit status)."""
    o, end, t_end, w0 = res["obs"], res["end_s"], res["t_end"], res["t_end"] - WINDOW_S
    complete = res["complete"]
    drag = [(r["t"], r["drag"]) for r in sf if "drag" in r]
    rupt = [r for r in sf if "rupt" in r]
    lam_core = lambda L: L["core"]["mean"] if L and L.get("core") else None
    sd = {"drag": drag, "rupt": [{"t": r["t"], "rupt": r["rupt"], "pieces": r["pieces"]} for r in rupt], "be_only": be_only, "missing": [],
          "lambda1": [{"t": L["t"], "core": L["core"], "shell": L["shell"], "body": L["body"]} for L in l1]}
    # -- C8
    if drag:
        rws = [(d["Rw"], t_) for t_, d in drag if d["Rw"] is not None]
        sws = [d["S_w"] for _, d in drag if d["S_w"] is not None]
        sabs = [d["Sabs"] for _, d in drag if d["Sabs"] is not None]
        rmax = max(rws, default=None)
        sd["Rw_max"] = rmax
        out.append(f"   C8 wall-row drag over {len(drag)} movie frames [{drag[0][0]:.6g}, {drag[-1][0]:.6g}]: Rw max {_fmt(rmax[0] if rmax else None, '.3e')}"
                   f" (at t = {_fmt(rmax[1] if rmax else None, '.6g')}); S_w defined at {len(sws)} of {len(drag)} frames, min {_fmt(min(sws, default=None), '.3e')}, "
                   f"max {_fmt(max(sws, default=None), '.3e')}; Sabs max {_fmt(max(sabs, default=None), '.3e')}; "
                   f"wall-row friction hold (Rw >= {SW_HOLD}) at {sum(1 for r_, _ in rws if r_ >= SW_HOLD)} frames; "
                   f"S_w >= {SW_HOLD} (wall row carries the push) at {sum(1 for s_ in sws if s_ >= SW_HOLD)}")
    else:
        sd["missing"].append("no movie frame holds clotDrag, U and Vs: Rw, S_w and Sabs are NOT SCORED")
    # -- C10, C11
    for r in rupt:
        R = r["rupt"]
        out.append(f"   C10/C11 t = {r['t']:.6g}: ruptured content (theta-weighted, > {RUPT_LINE}) core {R['core']['rupt_cells']} of {R['core']['cells']} cells "
                   f"= {_fmt(R['core']['rupt_frac'], '.3e')}; shell {R['shell']['rupt_cells']} of {R['shell']['cells']} = {_fmt(R['shell']['rupt_frac'], '.3e')}; "
                   f"body {R['body']['rupt_cells']} of {R['body']['cells']} = {_fmt(R['body']['rupt_frac'], '.3e')}; pieces {r['pieces']['pieces']} "
                   f"(components {r['pieces']['components']}, shares {[round(x, 5) for x in r['pieces']['piece_shares']]}, fringe {_fmt(r['pieces']['fringe_share'], '.2e')})")
    if not rupt:
        sd["missing"].append("no time directory holds `ruptured` (a full write): the ruptured content by core and shell, and the pieces, are NOT SCORED")
    # -- lambda1 at the theta-bearing be marks
    for L in l1:
        out.append(f"   lambda1 (content-weighted mean) t = {L['t']:.6g}: core {_fmt(L['core']['mean'] if L['core'] else None, '.5f')} "
                   f"({L['core']['cells'] if L['core'] else 0} cells), shell {_fmt(L['shell']['mean'] if L['shell'] else None, '.5f')} "
                   f"({L['shell']['cells'] if L['shell'] else 0} cells)")
    if not l1:
        sd["missing"].append("no time directory holds be and theta: the core/shell mean lambda1 is NOT SCORED")
    if be_only:
        out.append(f"   lambda1 UNSCORABLE at {len(be_only)} be-only marks (no thetaC/thetaH/q: no content weight, no core/shell split): "
                   f"t = {', '.join(format(x, '.6g') for x in be_only)}")
    # -- the W_281 S27 baselines (cross-build), at the matching times only
    bl = soft["baselines"]
    for w, b in bl["writes"].items():
        r = _at(rupt, b["t_s"])
        if r:
            R = r["rupt"]
            out.append(f"   baseline W_281 S27 (cross-build) t = {b['t_s']:.6g}: core ruptured cells {b['core_rupt_cells']} (this run {R['core']['rupt_cells']}), "
                       f"shell {b['shell_rupt_cells']} cells = {b['shell_rupt_frac']:.3e} of shell (this run {R['shell']['rupt_cells']} = {_fmt(R['shell']['rupt_frac'], '.3e')}), "
                       f"pieces {b['pieces']} (this run {r['pieces']['pieces']})")
    for w, b in bl["lambda1"].items():
        L = _at(l1, b["t_s"])
        if L:
            out.append(f"   baseline W_281 S27 (cross-build) lambda1 t = {b['t_s']:.6g}: core {b['core']:.5f} / shell {b['shell']:.5f} "
                       f"(this run {_fmt(L['core']['mean'] if L['core'] else None, '.5f')} / {_fmt(L['shell']['mean'] if L['shell'] else None, '.5f')})")
    wd = bl["wall_drag"]
    lo, hi = wd["window_s"]
    inw = [d for t_, d in drag if lo - 1e-9 <= t_ <= hi + 1e-9]
    rw_in = [d["Rw"] for d in inw if d["Rw"] is not None]
    out.append(f"   baseline W_281 S27 wall drag ({lo * 1e3:g}-{hi * 1e3:.2f} ms, {wd.get('frames', '?')} frames, cross-build): Rw max {wd['Rw_max']:.3e}, Sabs max {wd['Sabs_max']:.3e}, "
               f"S_w in [{wd['S_w_min']:.3e}, {wd['S_w_max']:.3e}]; this run over the same window ({len(inw)} frames): Rw max {_fmt(max(rw_in, default=None), '.3e')}")
    for m in sd["missing"]:
        fails.append(f"INCOMPLETE (soft instruments): {m}")
    if name != SOFT_CHILD:
        return sd
    # -- the numerical failures: A4s (the dt collapse, already scored above), A4s', A4s'', A8
    a = soft["A4s_prime"]
    ap = a4s_prime(steps, a["tail_s"], a["mean_dt_min"])
    sd["A4s_prime"] = ap
    if ap is None:
        out.append("   A4s': no PHASE_CLOT_DT steps: NOT EVALUABLE")
        fails.append("INCOMPLETE (soft instruments): no PHASE_CLOT_DT steps for A4s'")
    else:
        out.append(f"   A4s': mean dt over the last {a['tail_s'] * 1e3:g} ms of this session {ap[0]:.4e} vs {a['mean_dt_min']:g}: "
                   + ("RE-PLAN: the CE re-plans" if ap[1] else "ok"))
        if ap[1]:
            replan.append(f"A4s' mean dt {ap[0]:.3e} < {a['mean_dt_min']:g} over the last {a['tail_s'] * 1e3:g} ms")
    out.append(f"   A4s'': tornExitMaxDtRatio > {soft['A4s_dprime']['fail_gt']:g} is an S-churn FAIL, > {soft['A4s_dprime']['stop_gt']:g} STOPS: scored by scripts/s28_gates.py "
               f"(P-churn) unchanged, not here")
    gib = output_gib(case.root)
    sd["A8_gib"] = gib
    out.append(f"   A8: this session's time directories {gib:.3f} GiB vs the per-chain cap {soft['A8']['cap_gib']:g} GiB (a chain's sessions add; the CE sums them): "
               + ("OVER" if gib > soft["A8"]["cap_gib"] else "within"))
    if gib > soft["A8"]["cap_gib"]:
        fails.append(f"A8 output {gib:.3f} GiB > {soft['A8']['cap_gib']:g} GiB")
    # -- the falsifiers (OUTCOMES)
    fz = {}
    ne = lambda why: {"status": "NOT EVALUABLE", "why": why}
    qm, past = o["q_mean"], max(o["past"])
    wr = next((r for r in reversed(rupt) if r["t"] >= w0 - 1e-12), None)
    wl = next((L for L in reversed(l1) if L["t"] >= w0 - 1e-12), None)
    wdrag = [d["Rw"] for t_, d in drag if t_ >= w0 - 1e-12 and d["Rw"] is not None]
    f = soft["F1"]
    if not complete:
        fz["F1"] = ne(f"the run stopped at t = {t_end:.6g} before end_s = {end:.6g}")
    elif wr is None or wl is None or qm is None or wr["rupt"]["core"]["rupt_frac"] is None or lam_core(wl) is None:
        fz["F1"] = ne("the final window holds no full write with a core, or no theta-bearing be mark with a core, or no Q/Q0")
    else:
        cr, lc = wr["rupt"]["core"]["rupt_frac"], lam_core(wl)
        conds = {f"window-mean Q/Q0 {qm:.4g} <= {f['q_window_max']:g}": qm <= f["q_window_max"],
                 f"past either mouth {past:.4g} < {f['past_max']:g}": past < f["past_max"],
                 f"core ruptured content {cr:.3e} < {f['core_rupt_frac_max']:g} of core": cr < f["core_rupt_frac_max"],
                 f"core mean lambda1 {lc:.4f} < {f['core_lambda1_max']:g}": lc < f["core_lambda1_max"]}
        fires = all(conds.values())
        rw = sum(wdrag) / len(wdrag) if wdrag else None
        attr = ("NOT EVALUABLE (no movie frame with Rw in the window)" if rw is None else
                (f"numerical (wall-row drag) hold: window-mean Rw {rw:.3f} >= {f['rw_min']:g}" if rw >= f["rw_min"] else
                 f"not wall-drag held: window-mean Rw {rw:.3e} < {f['rw_min']:g}"))
        fz["F1"] = {"status": "FIRES" if fires else "NOT FIRED", "conds": conds, "Rw_window_mean": rw, "Rw_window_max": max(wdrag, default=None),
                    "attribution": attr if fires else None, "why": "; ".join(f"{k}: {v}" for k, v in conds.items())}
    f = soft["F2"]
    wr2, wl2 = _at(rupt, end), _at(l1, end)
    if not complete:
        fz["F2"] = ne(f"the run stopped at t = {t_end:.6g} before end_s = {end:.6g}")
    elif wr2 is None or wl2 is None or lam_core(wl2) is None or wr2["rupt"]["core"]["rupt_frac"] is None or wr2["rupt"]["shell"]["rupt_frac"] is None:
        fz["F2"] = ne(f"no full write with a core and a shell, or no theta-bearing be mark with a core, at t = {end:g}")
    else:
        cr, sr, dl = wr2["rupt"]["core"]["rupt_frac"], wr2["rupt"]["shell"]["rupt_frac"], lam_core(wl2) - 1.0
        conds = {f"core ruptured {cr:.3e} < {f['core_rupt_frac_max']:g}": cr < f["core_rupt_frac_max"],
                 f"shell ruptured {sr:.3e} >= {f['shell_rupt_frac_min']:g}": sr >= f["shell_rupt_frac_min"],
                 f"core mean lambda1 - 1 = {dl:.4f} < {f['core_dlambda_max']:g}": dl < f["core_dlambda_max"]}
        fz["F2"] = {"status": "FIRES" if all(conds.values()) else "NOT FIRED", "conds": conds, "why": "; ".join(f"{k}: {v}" for k, v in conds.items())}
    f = soft["F5"]
    last = rupt[-1] if rupt else None
    if not complete or res["class"] is None:
        fz["F5"] = ne("the run is incomplete: no class")
    elif last is None or last["rupt"]["body"]["rupt_frac"] is None:
        fz["F5"] = ne("no full write with a body")
    else:
        bf = last["rupt"]["body"]["rupt_frac"]
        c3 = res["class"] in ("3", "4")
        fz["F5"] = {"status": "FIRES" if c3 and bf < f["body_rupt_frac_max"] else "NOT FIRED",
                    "why": f"class {res['class']}; body ruptured content {bf:.3e} (t = {last['t']:.6g}) vs {f['body_rupt_frac_max']:g}"}
    f = soft["F40"]
    r40, f40 = _at(rupt, f["at_s"]), next((x for x in res["frame_table"] if abs(x["t"] - f["at_s"]) <= 1e-9), None)
    if r40 is None or f40 is None or f40["qq"] is None:
        fz["F40"] = ne(f"t_end = {t_end:.6g}: no full write, movie frame or Q/Q0 record at t = {f['at_s']:g}")
    else:
        cc = r40["rupt"]["core"]["rupt_cells"]
        conds = {f"core ruptured content = 0 ({cc} cells)": cc == 0, f"past at both mouths {max(f40['past']):.4g} < {f['past_max']:g}": max(f40["past"]) < f["past_max"],
                 f"Q/Q0 {f40['qq']:.4g} <= {f['q_max']:g}": f40["qq"] <= f["q_max"]}
        fz["F40"] = {"status": "FIRES" if all(conds.values()) else "NOT FIRED", "conds": conds, "why": "; ".join(f"{k}: {v}" for k, v in conds.items())}
    sd["falsifiers"] = fz
    for k_, v in fz.items():
        out.append(f"   {k_}: {v['status']}" + (f" ({v['why']})" if v.get("why") else "") + (f"; ATTRIBUTION: {v['attribution']}" if v.get("attribution") else ""))
    # -- the prediction (a prediction, not a gate)
    pr, pl = soft["prediction"], []
    lo, hi = pr["contact_ms"]
    tc = res["t_contact"]
    pl.append(("contact", None if tc is None else lo <= 1e3 * tc <= hi, f"t_c = {_fmt(None if tc is None else 1e3 * tc, '.4g')} ms vs [{lo:g}, {hi:g}]"))
    r20 = _at(rupt, 0.02)
    pl.append(("by 20 ms: shell ruptured content > 0", None if r20 is None else r20["rupt"]["shell"]["rupt_content"] > 0,
               "no full write at 20 ms" if r20 is None else f"{r20['rupt']['shell']['rupt_cells']} shell cells"))
    p4 = pr["by_40ms"]
    if r40 is None or f40 is None or f40["qq"] is None:
        for lab in ("core ruptured content > 0", f"past >= {p4['past_each_mouth_min']:g} at each mouth", f"Q/Q0 in {p4['q_over_q0']}"):
            pl.append((f"by 40 ms: {lab}", None, "no 40 ms write"))
    else:
        pl.append(("by 40 ms: core ruptured content > 0", r40["rupt"]["core"]["rupt_content"] > 0, f"{r40['rupt']['core']['rupt_cells']} core cells"))
        pl.append((f"by 40 ms: past >= {p4['past_each_mouth_min']:g} at each mouth", min(f40["past"]) >= p4["past_each_mouth_min"], f"past {[round(x, 4) for x in f40['past']]}"))
        pl.append((f"by 40 ms: Q/Q0 in {p4['q_over_q0']}", p4["q_over_q0"][0] <= f40["qq"] <= p4["q_over_q0"][1], f"Q/Q0 {f40['qq']:.4g}"))
    p1 = pr["at_120ms"]
    if not complete or res["class"] is None or wr2 is None:
        for lab in ("class", "Q/Q0", "pieces", "body ruptured content", "ruptured in both core and shell"):
            pl.append((f"at 120 ms: {lab}", None, "the run is incomplete"))
    else:
        R2 = wr2["rupt"]
        pl.append((f"at 120 ms: class {p1['class']}", res["class"] == p1["class"], f"class {res['class']}"))
        pl.append((f"at 120 ms: window-mean Q/Q0 in {p1['q_over_q0']}", qm is not None and p1["q_over_q0"][0] <= qm <= p1["q_over_q0"][1], f"Q/Q0 {_fmt(qm)}"))
        pl.append((f"at 120 ms: pieces >= {p1['pieces_min']}", wr2["pieces"]["pieces"] >= p1["pieces_min"], f"{wr2['pieces']['pieces']} pieces"))
        pl.append((f"at 120 ms: body ruptured content >= {p1['body_rupt_frac_min']:g}", (R2["body"]["rupt_frac"] or 0) >= p1["body_rupt_frac_min"], f"{_fmt(R2['body']['rupt_frac'], '.3e')}"))
        pl.append(("at 120 ms: ruptured content in both core and shell", R2["core"]["rupt_content"] > 0 and R2["shell"]["rupt_content"] > 0,
                   f"core {R2['core']['rupt_cells']} cells, shell {R2['shell']['rupt_cells']} cells"))
    sd["prediction"] = [{"clause": c_, "held": h_, "obs": w_} for c_, h_, w_ in pl]
    for c_, h_, w_ in pl:
        out.append(f"   prediction {c_}: {'HELD' if h_ else ('NOT EVALUABLE' if h_ is None else 'MISSED')} ({w_})")
    out.append("   likelihoods registered: " + "; ".join(f"{k_} {v_}" for k_, v_ in pr["likelihoods"].items() if not k_.startswith("_")))
    return sd


def soft_compare(ra: dict, rb: dict, out: list) -> None:
    """The primary comparison (C4): W_281 (a) against W_281_SOFT (b) at matched times, from the two results' soft blocks."""
    out.append("== W_281 against W_281_SOFT, matched time (primary comparison: the same build; the baselines are cross-build)")
    ta = {round(r["t"], 9): r for r in ra["frame_table"]}
    rows = [(t_, ta[t_], r) for r in rb["frame_table"] for t_ in [round(r["t"], 9)] if t_ in ta and abs(t_ * 1e3 - round(t_ * 1e3)) < 1e-6 and round(t_ * 1e3) % 10 == 0]
    ra_soft, rb_soft = ra.get("soft"), rb.get("soft")
    dra = {round(t_, 9): d for t_, d in (ra_soft or {}).get("drag", [])}
    drb = {round(t_, 9): d for t_, d in (rb_soft or {}).get("drag", [])}
    for t_, fa, fb in rows:
        out.append(f"   t = {t_ * 1e3:6.1f} ms: Q/Q0 {_fmt(fa['qq'])} | {_fmt(fb['qq'])}; max past {max(fa['past']):.4f} | {max(fb['past']):.4f}; "
                   f"Rw {_fmt((dra.get(t_) or {}).get('Rw'), '.3e')} | {_fmt((drb.get(t_) or {}).get('Rw'), '.3e')}   (W_281 | W_281_SOFT)")
    if not (ra_soft and rb_soft):
        out.append("   (the full-write and lambda1 comparison needs the soft block on both: score W_281 with the soft card)")
        return
    for r in rb_soft["rupt"]:
        a = _at(ra_soft["rupt"], r["t"])
        if a:
            out.append(f"   full write t = {r['t'] * 1e3:6.1f} ms: core ruptured {_fmt(a['rupt']['core']['rupt_frac'], '.3e')} | {_fmt(r['rupt']['core']['rupt_frac'], '.3e')}; "
                       f"shell {_fmt(a['rupt']['shell']['rupt_frac'], '.3e')} | {_fmt(r['rupt']['shell']['rupt_frac'], '.3e')}; "
                       f"pieces {a['pieces']['pieces']} | {r['pieces']['pieces']}")
    for L in rb_soft["lambda1"]:
        a = _at(ra_soft["lambda1"], L["t"])
        if a:
            g = lambda x: _fmt(x["mean"] if x else None, ".5f")
            out.append(f"   lambda1 t = {L['t'] * 1e3:6.1f} ms: core {g(a['core'])} | {g(L['core'])}; shell {g(a['shell'])} | {g(L['shell'])}")


def read_frames(c: Case, card: dict, with_soft: bool):
    """(frames, lambda1 rows, soft_frame rows, be-only marks) over every time directory of the case; the soft rows only when with_soft."""
    frames, l1, sf, be_only = [], [], [], []
    for t, nm in c.times:
        th = c.theta(nm)
        if th is None:
            if c.has(nm, "be"):
                be_only.append(float(nm))   # a be mark without theta: no content weight, lambda1 is not scorable there
            continue
        frames.append(frame_obs(c, nm, th, card))
        core = None
        if with_soft and (c.has(nm, "be") or c.has(nm, "ruptured")):
            core = core_flags(c.C, [x / c.phi0 for x in th], card["geometry"]["eps_m"])
        if c.has(nm, "be"):
            l1.append(lambda1_obs(c, nm, th, card, core))
        if with_soft:
            sf.append(soft_frame(c, nm, th, core))
    return frames, l1, sf, be_only


def score_child(card: dict, name: str, root: Path, out: list) -> dict:
    k = CHILD_DRIVE[name]
    ci = _need(_need(card, "children", "card"), name, "children")
    dv = card["drives"][k]
    soft = load_soft(card) if (name == SOFT_CHILD or (name in LIVE_CHILDREN and "soft" in card)) else None
    c = Case(root)
    if c.phi0 is None:
        raise Refused(f"{root}: no skeletonVolumeFraction in constant/phaseClotProperties")
    fails, replan = [], []
    lg = c.log
    if lg["nan_lines"]:
        fails.append(f"nan/inf in {len(lg['nan_lines'])} PHASE_CLOT_ lines")
    if not lg["minor"] or any(m is None or m <= 0 for m in lg["minor"]):
        fails.append("SPD: beMinMinor <= 0 (or absent)")
    if any(r is None or r > F3_R_MAX for r in lg["f3"]):
        fails.append(f"rMax > {F3_R_MAX}")
    frames, l1, sf, be_only = read_frames(c, card, soft is not None)
    if not frames:
        raise Refused(f"{root}: no frame holds theta")
    end, t_end = ci["end_s"], frames[-1]["t"]
    q0 = dv["Q0_m3_s"]
    qq = [(t, v / q0) for t, v in read_fo(c.root, card["flux_objects"]["q_in"], "orientedSum(phi)") if t > 0]
    t_c = next((f["t"] for f in frames if f["contact"]), None)
    tv = travel(frames, ci["t_s"], t_c, dv["u_bar_m_s"])
    if tv["stall"]:
        fails.append(f"the clot never moving before contact: speed {tv['stall'][2]:.3e} < {STALL_V} ubar over "
                     f"[{tv['stall'][0]:.6g}, {tv['stall'][1]:.6g}] s")
    steps = [(float(r["time"]), float(r["deltaT"])) for r in lg["dt"]]
    stop = a4_collapse(steps, t_c) if k == A4_DRIVE else None
    w0 = t_end - WINDOW_S
    win = [f for f in frames if f["t"] >= w0 - 1e-12]
    sp = speed(win)
    o = {"past": frames[-1]["past"], "gap": frames[-1]["gap"], "q_mean": window_mean(qq, w0, t_end),
         "q_sustain_s": trailing_run(qq, Q_CLOG), "v_upper": sp[2] if sp else None, "u_bar": dv["u_bar_m_s"],
         "ever_contact": t_c is not None}
    complete = t_end >= end - 1e-9
    cls = classify(o) if complete else None
    lam = lg["lambda"]
    lc = [(_num(r.get("time")), _num(r.get("lambdaClot"))) for r in lam]
    lc = [(t, v) for t, v in lc if t is not None and v is not None]
    lmax = max(lc, key=lambda x: x[1]) if lc else None
    lwin = [v for t, v in lc if t >= w0 - 1e-12]
    ldom = [_num(r.get("lambdaDom")) for r in lam]
    ftab = []
    for f_ in frames:
        rec = min(qq, key=lambda x: abs(x[0] - f_["t"]), default=None)
        ftab.append({"t": f_["t"], "past": f_["past"], "X": f_["X"], "qq": rec[1] if rec is not None and abs(rec[0] - f_["t"]) <= 1e-4 else None})
    res = {"class": cls, "complete": complete, "t_end": t_end, "end_s": end, "obs": o, "t_contact": t_c, "speed_window": sp,
           "travel": tv, "a4_stop": stop, "fails": fails, "replan": replan, "frame_table": ftab, "be_only": be_only,
           "lambda1": l1, "frames": len(frames), "last_frame": frames[-1],
           "Lambda": {"max": lmax, "window_mean": sum(lwin) / len(lwin) if lwin else None, "final": lc[-1][1] if lc else None,
                      "lambdaDom": (min(x for x in ldom if x is not None), max(x for x in ldom if x is not None)) if any(ldom) else None}}
    out.append(f"== {name} (drive {k}): {len(frames)} frames to t = {t_end:.6g} s (end {end:.6g}); contact t_c = {t_c}")
    out.append(f"   end frame: past d1 {o['past'][0]:.4%}, d2 {o['past'][1]:.4%}; theta-gap max theta/phi0 within eps of T "
               f"{frames[-1]['gap_max']} -> gap {o['gap']}; front {frames[-1]['front']:.4e} m")
    out.append(f"   window [{w0:.6g}, {t_end:.6g}]: mean Q/Q0 {o['q_mean']}; trailing Q/Q0 <= {Q_CLOG} for {o['q_sustain_s']:.4g} s; "
               f"|V|, SE, |V| + 2SE = {sp} vs {V_LODGED} ubar = {V_LODGED * dv['u_bar_m_s']:.4e} m/s")
    out.append(f"   Lambda (logged; compared, not enforced): max {res['Lambda']['max']}, window mean {res['Lambda']['window_mean']}, "
               f"final {res['Lambda']['final']}, lambdaDom range {res['Lambda']['lambdaDom']}")
    for L in l1[-1:]:
        out.append(f"   lambda1 at t = {L['t']:.6g} ({L['body_cells']} body cells): body {L['body']}; core {L['core']}; shell {L['shell']}")
    if l1:
        mx = max((L for L in l1 if L["body"]), key=lambda L: L["body"]["max"], default=None)
        if mx:
            out.append(f"   lambda1 run max {mx['body']['max']:.6f} at {mx['body']['at']} t = {mx['t']:.6g} (in core: {mx['body']['max_in_core']})")
    out.append(f"   A6 travel over [{tv['window'][0]:.6g}, {tv['window'][1]:.6g}]: centroid {tv['v_travel']}, front {tv['v_front']} m/s; "
               + ("FLAG: V < 0.2 ubar; the contact and entry times are numerically damped (not a FAIL)" if tv["flag"] else "no flag"))
    if k == A4_DRIVE:
        out.append("   A4: " + (f"STOP: dt collapse in entry (median dt {stop[1]:.3e} < 5e-6 over 2 ms from t = {stop[0]:.6g}); "
                                 "the CE re-plans" if stop else "no dt collapse after contact"))
    if soft is not None:
        res["soft"] = soft_score(card, soft, name, c, res, sf, l1, be_only, qq, steps, out, fails, replan)
    for f in fails:
        out.append(f"   FAIL: {f}")
    out.append(f"   CLASS (A1): {cls if complete else 'INCOMPLETE (the run did not reach end_s; no class)'}"
               + ("" if t_c is not None or cls is None else "  [contact: never]"))
    return res


def answer(classes: dict, qmeans: dict) -> list:
    """A7: the answer lines per child, the pair anomaly, and the three conditions."""
    lines = []
    for name, k in CHILD_DRIVE.items():
        if name not in classes or classes[name] is None:
            continue
        cls = classes[name]
        if name == SOFT_CHILD:   # the 10x softer clot is NOT the measured-stiffness clot of the clog test: a below-range sensitivity case (AGENTS rule 1 not met)
            lines.append(f"{name} (10x softer than the measured clot, G 4.16 Pa sim, at {DRIVE_TEXT[k]}): class {cls} (the A1 partition; a sensitivity case, "
                         f"not the answer to the clog test on the measured stiffness)")
            continue
        lines.append(f"{name} at {DRIVE_TEXT[k]}: class {cls}: " + ANSWER[cls].format(drive=DRIVE_TEXT[k], q=qmeans.get(name) or float("nan")))
    if classes.get("W_35") in ("3", "4") and classes.get("W_281") in ("1", "2"):
        lines.append(INVERTED)
    if lines:
        lines.append("Every answer carries three conditions:")
        lines.extend("   " + c for c in CONDITIONS)
    return lines


# ---- main -----------------------------------------------------------------------------------------------------------------
def run(args) -> int:
    try:
        card = json.loads(Path(args.card).read_text())
    except (OSError, ValueError) as e:
        print(f"REFUSED: the card {args.card}: {e}")
        return 2
    kids = {n: getattr(args, a) for n, a in (("W_281", "w_281"), (SOFT_CHILD, "w_281_soft")) if getattr(args, a)}
    gates = {n: getattr(args, a) for n, a in (("W_GATE_35", "gate_35"), ("W_GATE_281", "gate_281")) if getattr(args, a)}
    dry = {n: (k, getattr(args, a)) for n, k, a in (("W_DRY_35", "35", "dry_35"), ("W_DRY_281", "281", "dry_281")) if getattr(args, a)}
    if not (kids or gates or dry):
        print("REFUSED: no case directory given")
        return 2
    out, res, bad = [], {}, []
    try:
        load_card(card, need_q0=bool(kids))
        if gates:
            res["gates"] = score_gates(card, gates, out)
            for nm, r in res["gates"].items():
                if nm == "ratio":
                    bad += [] if r["ok"] else ["Q0 ratio"]
                    continue
                bad += [f"{nm} {k}" for k, ok in r["gate"]["checks"].items() if not ok]
                bad += [] if r["lock"]["verdict"] == "PASS" else [f"{nm} lock test"]
        if dry:
            res["dry"] = score_dry(card, dry, out)
            for nm, r in res["dry"].items():
                bad += [f"{nm} {k}" for k, ok in r["checks"].items() if not ok]
                bad += [f"{nm} RE-PLAN {k}" for k, ok in r["a5"].items() if not ok]
        if kids:
            res["children"] = {n: score_child(card, n, Path(d), out) for n, d in kids.items()}
            for n, r in res["children"].items():
                bad += [f"{n} {f}" for f in r["fails"]]
                bad += [f"{n} A4 STOP"] if r["a4_stop"] else []
                bad += [f"{n} RE-PLAN {x}" for x in r["replan"]]
                bad += [] if r["complete"] else [f"{n} INCOMPLETE"]
            if SOFT_CHILD in res["children"] and "W_281" in res["children"]:
                soft_compare(res["children"]["W_281"], res["children"][SOFT_CHILD], out)
            out.append("== A7, the answer to the clog test")
            out.extend("   " + l for l in answer({n: r["class"] for n, r in res["children"].items()},
                                                  {n: r["obs"]["q_mean"] for n, r in res["children"].items()}))
    except (Refused, ValueError, OSError) as e:
        print("\n".join(out))
        print(f"REFUSED: {e}")
        return 2
    except (LookupError, ArithmeticError) as e:   # an input of a shape the readers do not expect: a stated reason, exit 2, never a traceback
        print("\n".join(out))
        print(f"REFUSED: unexpected input shape ({type(e).__name__}: {e}); no verdict")
        return 2
    print("\n".join(out))
    print("VERDICT: " + ("FAIL/STOP/RE-PLAN: " + "; ".join(bad) if bad else "no FAIL"))
    if args.json:
        Path(args.json).write_text(json.dumps(res, indent=1, default=str))
    return 1 if bad else 0


# ---- the self-test --------------------------------------------------------------------------------------------------------
def _foam(path: Path, cls: str, kind: str, vals) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if kind == "uniform":
        path.write_text(f"FoamFile\n{{\n    format ascii;\n    class {cls};\n}}\n\ninternalField   uniform {vals};\n")
        return
    if kind == "scalar":
        body = "\n".join(repr(float(v)) for v in vals)
    else:
        body = "\n".join("(" + " ".join(repr(float(x)) for x in v) + ")" for v in vals)
    path.write_text(f"FoamFile\n{{\n    format ascii;\n    class {cls};\n}}\n\ninternalField   nonuniform List<{kind}> \n{len(vals)}\n(\n{body}\n)\n;\n")


def _dat(root: Path, name: str, label: str, rows: list, t0: str = "0") -> None:
    p = root / "postProcessing" / name / t0 / "surfaceFieldValue.dat"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(f"# Region type : patch\n# Time          \t{label}\n" + "".join(f"{t!r}\t{v!r}\n" for t, v in rows))


ST_D0 = PINNED["D0_m"]
ST_T = (PINNED["tip_D0"] * ST_D0, 0.0)
ST_A = ((0.74896, 0.66262), (0.74896, -0.66262))
ST_UBAR = {"35": 1.253e-3, "281": 1.0e-2}
ST_Q0 = {"35": -1.0e-13, "281": -1.0e-13 * 7.982 * 0.99}
ST_FO = {"q_in": "inletFlux", "q_out": "outletFlux", "q_out1": "daughter1Flux", "q_out2": "daughter2Flux", "p_in": "inletP", "p_out": "outletP"}
ST_H, ST_DEPTH = 2.5e-6, 1e-6


def st_card() -> dict:
    return {"geometry": {"D0_m": ST_D0, "tip_m": [ST_T[0], 0.0], "mouth_normals": [list(ST_A[0]), list(ST_A[1])], "eps_m": 3e-6,
                         "h_m": 7.5e-7, "centreline_x_m": -41.25e-6},
            "drives": {k: {"p_in_m2_s2": PINNED["p_in"][k], "lambda_dom": PINNED["lambda_dom"][k], "G_sim_Pa": 41.6,
                           "u_bar_m_s": ST_UBAR[k], "u_centreline_m_s": 1.5 * ST_UBAR[k], "Q0_m3_s": ST_Q0[k]} for k in DRIVES},
            "flux_objects": dict(ST_FO),
            "children": {"W_35": {"drive": "35", "t_s": 0.0, "end_s": 0.150, "window_s": 0.037},
                         "W_281": {"drive": "281", "t_s": 0.0, "end_s": 0.120, "window_s": 0.037}},
            "gates": {"W_GATE_35": {"drive": "35", "movie_interval_s": 3e-3, "end_s": 0.027},
                      "W_GATE_281": {"drive": "281", "movie_interval_s": 1e-3, "end_s": 0.009}}}


def st_mesh(root: Path) -> list:
    xs = [-60e-6 + ST_H * (i + 0.5) for i in range(72)]
    ys = [-55e-6 + ST_H * (j + 0.5) for j in range(44)]
    C = [(x, y) for y in ys for x in xs]
    _foam(root / "0" / "Vc", "volScalarField", "scalar", [ST_H * ST_H * ST_DEPTH] * len(C))
    _foam(root / "0" / "Ccx", "volScalarField", "scalar", [p[0] for p in C])
    _foam(root / "0" / "Ccy", "volScalarField", "scalar", [p[1] for p in C])
    (root / "constant").mkdir(parents=True, exist_ok=True)
    (root / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\n")
    return C


def st_theta(C: list, disks: list, eps=3e-6, phi0=0.45) -> list:
    return [phi0 * max(0.5 * (1.0 - math.tanh((math.hypot(p[0] - cx, p[1] - cy) - R) / eps)) for cx, cy, R in disks) for p in C]


def _tname(t: float) -> str:
    return repr(round(t, 12))


def st_log(steps: list, *, lam_dom=0.03385, clot_cells=BODY_CELLS, extra=None, exec_dt=9.0, nan=False) -> str:
    """steps: [(step, t, dt, {bound: value})]."""
    L = []
    for n, t, dt, b in steps:
        bd = {"dtFluidCo": GREAT, "dtElastic": GREAT, "dtBe": GREAT, "dtBeAcc": GREAT, "dtTransient": GREAT, "dtTransport": GREAT,
              "dtCarrier": GREAT, "dtNetDiff": GREAT, "dtMax": 5e-5, "dtGrowth": 1.2 * dt}
        bd.update(b)
        L.append(f"PHASE_CLOT_DT step={n} time={t!r} deltaT={dt!r} " + " ".join(f"{k}={v!r}" for k, v in bd.items()) + " binder=x")
        L.append(f"PHASE_CLOT_LAMBDA time={t!r} step={n} G=41.600000000000001 clotCells={clot_cells} lambdaClot={0.02 + 1e-3 * math.sin(n)!r} "
                 f"lambdaDom={lam_dom!r}")
        L.append(f"PHASE_CLOT_EULERIAN time={t!r} beMinMinor={'nan' if nan and n == 5 else '0.9'} beMaxStretch=1.1")
        L.append(f"PHASE_CLOT_S25_F3 time={t!r} cells=1 rMax=0.5")
        L.append(f"ExecutionTime = {exec_dt * n!r} s  ClockTime = {int(exec_dt * n)} s")
    return "\n".join(L) + "\n"


def st_child(root: Path, *, drive: str, pos, qfn, be_fn=None, dt_fn=None) -> Path:
    """pos(t) -> disks; qfn(t) -> Q/Q0; frames every 3 ms to the child's end; Q and steps every 0.5 ms (dt_fn overrides)."""
    C = st_mesh(root)
    card = st_card()
    end = card["children"]["W_35" if drive == "35" else "W_281"]["end_s"]
    for k in range(1, int(round(end / 3e-3)) + 1):
        t = k * 3e-3
        nm = _tname(t)
        th = st_theta(C, pos(t))
        _foam(root / nm / "thetaC", "volScalarField", "scalar", th)
        _foam(root / nm / "thetaH", "volScalarField", "uniform", 0)
        if be_fn is not None and abs(t - end) < 1e-12:
            _foam(root / nm / "be", "volSymmTensorField", "symmTensor", be_fn(C, th))
    steps, t, n = [], 0.0, 0
    while t < end - 1e-12:
        dt = dt_fn(t) if dt_fn else 5e-4
        t, n = t + dt, n + 1
        steps.append((n, t, dt, {}))
    q0 = ST_Q0[drive]
    qs = [(s[1], q0 * qfn(s[1])) for s in steps]
    _dat(root, ST_FO["q_in"], "orientedSum(phi)", qs)
    (root / "log.phaseClotAxisymmetricFluid").write_text(st_log(steps, lam_dom=PINNED["lambda_dom"][drive]))
    return root


def st_gate(root: Path, *, drive: str, split=0.5, closure=0.0, u_factor=1.0, drift=0.0, marks=None, off=0.0) -> Path:
    C = st_mesh(root)
    card = st_card()
    gi = card["gates"]["W_GATE_35" if drive == "35" else "W_GATE_281"]
    I, end = gi["movie_interval_s"], gi["end_s"]
    dt = 5e-5 if drive == "35" else 2e-5
    steps, t, n = [], 0.0, 0
    while t < end - 1e-12:
        t, n = t + dt, n + 1
        steps.append((n, t, dt, {"dtMax": 5e-5, "dtFluidCo": 1e-4 if drive == "35" else dt}))
    q0 = ST_Q0[drive]
    qi = [(s[1], q0 * (1.0 + drift * s[1])) for s in steps]
    _dat(root, ST_FO["q_in"], "orientedSum(phi)", qi)
    _dat(root, ST_FO["q_out"], "orientedSum(phi)", [(t_, -v * (1.0 + closure)) for t_, v in qi])
    _dat(root, ST_FO["q_out1"], "orientedSum(phi)", [(t_, -v * split) for t_, v in qi])
    _dat(root, ST_FO["q_out2"], "orientedSum(phi)", [(t_, -v * (1.0 - split)) for t_, v in qi])
    (root / "log.phaseClotAxisymmetricFluid").write_text(st_log(steps, lam_dom=PINNED["lambda_dom"][drive]))
    nm_ = marks if marks is not None else math.floor(end / I + 1e-9)
    ucal = card["drives"][drive]["u_centreline_m_s"]
    for k in range(1, nm_ + 1):
        d = root / _tname(k * I + (off if k == 3 else 0.0))
        d.mkdir(parents=True, exist_ok=True)
        for f in MOVIE_SET:
            (d / f).write_text("")
        if k == nm_:
            _foam(d / "U", "volVectorField", "vector", [(u_factor * ucal * (1.0 - (p[1] / 55e-6) ** 2), 0.0, 0.0) for p in C])
    return root


def st_dry(*, c1=0.01, sps=13.0, cells=BODY_CELLS, lam=0.03385, pin=PINNED["p_in"]["35"], closure=0.0):
    steps, t = [], 0.0
    dt0 = 5e-6
    for n in range(1, 21):
        dt = dt0 if n == 1 else (0.01 * dt0 if n == 2 else None)
        if dt is None:
            dt = c1 * t / (1.0 - c1) if n == 20 else t * 0.01
        t += dt
        steps.append((n, t, dt, {}))
    lg = parse_log(st_log(steps, lam_dom=lam, clot_cells=cells, exec_dt=sps))
    q0 = ST_Q0["35"]
    ts = [s[1] for s in steps]
    s = {"q_in": [(x, q0) for x in ts], "q_out": [(x, -q0 * (1 + closure)) for x in ts], "q_out1": [(x, -q0 / 2) for x in ts],
         "q_out2": [(x, -q0 / 2) for x in ts], "p_in": [(x, pin) for x in ts], "p_out": [(x, 0.0) for x in ts]}
    return lg, s


# ---- the soft child's fixtures and self-test (BATCH 86 soft child; planted negatives of numerics 04) ----------------------------
ST_NX, ST_NY = 72, 44


def st_soft_card() -> dict:
    """st_card() plus the soft child and a "soft" block built from SOFT_PINS (the design's numbers) and a structural prediction/baselines."""
    c = st_card()
    c["children"] = {"W_281": c["children"]["W_281"], SOFT_CHILD: {"drive": "281", "t_s": 0.0, "end_s": 0.120, "window_s": 0.037, "G_sim_Pa": SOFT_G}}
    s = {g: dict(v) for g, v in SOFT_PINS.items()}
    s["prediction"] = {"contact_ms": [13.0, 20.0], "by_20ms": {"shell_rupt_content_gt": 0.0},
                       "by_40ms": {"core_rupt_content_gt": 0.0, "past_each_mouth_min": 0.10, "q_over_q0": [0.05, 0.3]},
                       "at_120ms": {"class": "3", "q_over_q0": [0.3, 0.7], "pieces_min": 2, "body_rupt_frac_min": 0.05, "core_rupt_content_gt": 0.0,
                                    "shell_rupt_content_gt": 0.0},
                       "likelihoods": {"a": 0.55, "b": 0.20, "c": 0.20, "intact_jam": "< 0.05"}}
    s["baselines"] = {"source": "synthetic", "writes": {"0.02": {"t_s": 0.02, "core_rupt_cells": 0, "shell_rupt_cells": 6, "shell_rupt_frac": 8.4e-4, "pieces": 1}},
                      "wall_drag": {"window_s": [0.017, 0.0483], "Rw_max": 4.55e-3, "Sabs_max": 4.5e-3, "S_w_min": -4.6e-3, "S_w_max": 1.8e-3},
                      "lambda1": {"0.02": {"t_s": 0.02, "core": 1.0265, "shell": 1.0267}}}
    c["soft"] = s
    return c


def st_polymesh(root: Path, *, u_wall: str = "noSlip", wall_type: str = "wall", with_wall: bool = True) -> None:
    """constant/polyMesh/{owner,neighbour,boundary} and 0/U of the st_mesh grid (cell = j nx + i): inlet (i = 0), outlet (i = nx - 1), a wall
    patch (rows j = 0 and j = ny - 1) and an empty patch; the wall's U condition and polyMesh type are parameters (the refusal plants)."""
    nx, ny, n = ST_NX, ST_NY, ST_NX * ST_NY
    own, nei = [], []
    for j in range(ny):
        for i in range(nx):
            c = j * nx + i
            if i < nx - 1:
                own.append(c); nei.append(c + 1)
            if j < ny - 1:
                own.append(c); nei.append(c + nx)
    patches = [("inlet", "patch", [j * nx for j in range(ny)]), ("outlet", "patch", [j * nx + nx - 1 for j in range(ny)])]
    if with_wall:
        patches.append(("wall", wall_type, list(range(nx)) + [(ny - 1) * nx + i for i in range(nx)]))
    patches.append(("frontAndBack", "empty", list(range(n)) * 2))
    start, blocks = len(own), []
    for nm, ty, cells in patches:
        blocks.append(f"    {nm}\n    {{\n        type            {ty};\n        inGroups        List<word> 1({ty});\n"
                      f"        nFaces          {len(cells)};\n        startFace       {start};\n    }}\n")
        own = own + cells
        start += len(cells)
    hdr = lambda cls, obj: f"FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n\n"
    pm = root / "constant" / "polyMesh"
    pm.mkdir(parents=True, exist_ok=True)
    (pm / "owner").write_text(hdr("labelList", "owner") + f"\n{len(own)}\n(\n" + "\n".join(map(str, own)) + "\n)\n")
    (pm / "neighbour").write_text(hdr("labelList", "neighbour") + f"\n{len(nei)}\n(\n" + "\n".join(map(str, nei)) + "\n)\n")
    (pm / "boundary").write_text(hdr("polyBoundaryMesh", "boundary") + f"\n{len(patches)}\n(\n" + "".join(blocks) + ")\n")
    bc = {"inlet": "type fixedValue; value uniform (0 0 0);", "outlet": "type zeroGradient;", "wall": f"type {u_wall};", "frontAndBack": "type empty;"}
    (root / "0").mkdir(parents=True, exist_ok=True)
    (root / "0" / "U").write_text(hdr("volVectorField", "U") + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                                  + "".join(f"    {k}\n    {{\n        {v}\n    }}\n" for k, v in bc.items() if k != "wall" or with_wall) + "}\n")


def st_soft_child(root: Path, *, pos, qfn, rup_core: int = 0, rup_shell: int = 0, rup_from: float = 0.0, lam_core: float = 1.10,
                  lam_shell: float = 1.10, fric: float = 0.0, cut_x=None, drop=(), t_end: float = 0.120) -> Path:
    """A W_281_SOFT-shaped case on the st_mesh grid: frames every 10 ms to t_end (thetaC, thetaH, q, clotDrag, U, Vs, be), full writes every
    20 ms (ruptured: the first rup_core core cells and rup_shell shell cells, from rup_from on), a be-only dir at 45 ms, the inlet flux, the
    log and the mesh files. fric > 0 plants a wall-row friction (the wall-row skeleton outruns the fluid by fric x ubar); cut_x removes the
    cells within 1 um of x = cut_x from t = 0.06 on (two pieces); drop = field names to leave out of every frame (the missing-field negatives)."""
    C = st_mesh(root)
    (root / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\nrho [1 -3 0 0 0 0 0] 1050;\n")
    st_polymesh(root)
    phi0, ub, K0 = 0.45, ST_UBAR["281"], 2.0e6
    wall = {c for c in range(len(C)) if C[c][1] < -55e-6 + ST_H or C[c][1] > 55e-6 - ST_H}
    ks = range(1, int(round(t_end / 1e-2)) + 1)
    for k in ks:
        t = k * 1e-2
        nm = _tname(t)
        th = st_theta(C, pos(t))
        if cut_x is not None and t >= 0.06 - 1e-12:
            th = [0.0 if abs(C[i][0] - cut_x) < 1.0e-6 else th[i] for i in range(len(C))]
        tp = [x / phi0 for x in th]
        body = [i for i in range(len(C)) if tp[i] >= BODY_LINE]
        core = core_flags(C, tp, 3e-6)
        U = [(ub, 0.0, 0.0)] * len(C)
        Vs = [(0.9 * ub, 0.0, 0.0)] * len(C)
        U, Vs = list(U), list(Vs)
        for i in body:
            if i in wall:
                U[i] = (0.3 * ub, 0.0, 0.0)
                Vs[i] = (0.3 * ub + fric * ub, 0.0, 0.0) if fric else (0.28 * ub, 0.0, 0.0)
        fields = {"thetaC": ("scalar", th), "thetaH": ("uniform", 0), "q": ("scalar", [1.0 - x / phi0 for x in th]),
                  "clotDrag": ("scalar", [K0 if tp[i] >= BODY_LINE else 0.0 for i in range(len(C))]), "U": ("vector", U), "Vs": ("vector", Vs),
                  "be": ("symmTensor", [((lam_core if core[i] else lam_shell) ** 2, 0.0, 0.0, 1.0 / (lam_core if core[i] else lam_shell) ** 2, 0.0, 1.0)
                                        if i in core else (1.0, 0.0, 0.0, 1.0, 0.0, 1.0) for i in range(len(C))])}
        if k % 2 == 0:
            cs = sorted(i for i in core if core[i])[:rup_core] if t >= rup_from - 1e-12 else []
            ss = sorted(i for i in core if not core[i])[:rup_shell] if t >= rup_from - 1e-12 else []
            rup = [0.0] * len(C)
            for i in cs + ss:
                rup[i] = 1.0
            fields["ruptured"] = ("scalar", rup)
        cls_ = {"scalar": "volScalarField", "uniform": "volScalarField", "vector": "volVectorField", "symmTensor": "volSymmTensorField"}
        for f_, (kind, vals) in fields.items():
            if f_ not in drop:
                _foam(root / nm / f_, cls_[kind], kind, vals)
    _foam(root / _tname(0.045) / "be", "volSymmTensorField", "symmTensor", [(1.0, 0.0, 0.0, 1.0, 0.0, 1.0)] * len(C))   # a be-only mark
    steps, t, n = [], 0.0, 0
    while t < t_end - 1e-12:
        t, n = t + 5e-4, n + 1
        steps.append((n, t, 5e-4, {}))
    _dat(root, ST_FO["q_in"], "orientedSum(phi)", [(s[1], ST_Q0["281"] * qfn(s[1])) for s in steps])
    (root / "log.phaseClotAxisymmetricFluid").write_text(st_log(steps, lam_dom=PINNED["lambda_dom"]["281"]))
    return root


def soft_self_test(tmp: Path, check) -> None:
    """The planted negatives of numerics 04 (probes/nm04_run.py) on a synthetic W_281_SOFT-shaped case, then the falsifier scenarios."""
    card = st_soft_card()
    load_card(card, need_q0=True)
    load_soft(card)
    T, (a1, a2) = ST_T, ST_A
    R = 10e-6
    seat = (T[0] - R - 1.0e-6, 0.0)
    # a disk seated on the apex, a bar back along the centreline and a leg down to the bottom wall at x = -41 um: ONE body that touches the wall
    # row and has next to nothing past either mouth (the mouth regions lie downstream of the tip)
    leg = [(seat[0] - 8e-6 * k, 0.0, R) for k in range(10)] + [(seat[0] - 72e-6, -8e-6 * m, R) for m in range(1, 8)]
    held = lambda t: leg
    jam = lambda t: 0.01
    base = st_soft_child(tmp / "soft_jam", pos=held, qfn=jam)
    out = []
    r = score_child(card, SOFT_CHILD, base, out)
    sd = r["soft"]
    check(r["class"] == "1" and not r["fails"] and r["complete"], f"soft: a seated jam scores class 1 with no FAIL: class {r['class']}, fails {r['fails']}")
    check(sd["be_only"] == [0.045] and len(sd["lambda1"]) == 12, f"soft: the 45 ms be-only mark is UNSCORABLE and listed, 12 theta-bearing be marks scored: {sd['be_only']}, {len(sd['lambda1'])}")
    check(len(sd["rupt"]) == 6 and all(x["pieces"]["pieces"] == 1 for x in sd["rupt"]), "soft: 6 full writes, one piece at each")
    c = Case(base)
    own, nei, wall, adj = c.mesh()
    rho = c.rho()
    nm = _tname(0.04)
    th = c.theta(nm)
    q = c.q(nm, th)
    Kc = read_scalar(c.root / nm / "clotDrag", c.n)
    U = _read_tuples(c.root / nm / "U", "vector", c.n)
    Vs = _read_tuples(c.root / nm / "Vs", "vector", c.n)
    o = wall_drag_share(c.V, q, Kc, U, Vs, wall, rho)
    check(o["wall_body"] >= 3 and o["S_w"] is not None and 0 < o["S_w"] < 0.5 and o["Rw"] is not None and o["Rw"] < 0.01,
          f"C8 base: {o['wall_body']} wall-row body cells, S_w {o['S_w']}, Rw {o['Rw']}: defined, small, not a hold")
    check(wall == {i for i in range(c.n) if i // ST_NX in (0, ST_NY - 1)} and 0.0 <= o["Sabs"] <= 1.0,
          f"C8: the wall row is exactly the {len(wall)} cells of rows j = 0 and j = {ST_NY - 1} (the owners of the wall patch faces); Sabs {o['Sabs']:.3g} in [0, 1]")
    rw_base = o["Rw"]
    # Rw counts the resisting drag of the WALL ROW only: reverse the slip of a third of the interior body cells and Rw does not move
    Ui = [(2 * Vs[i][0] - U[i][0], U[i][1], U[i][2]) if (i not in wall and i % 3 == 0) else U[i] for i in range(c.n)]
    oi = wall_drag_share(c.V, q, Kc, Ui, Vs, wall, rho)
    check(oi["Rw"] == rw_base == 0.0 and oi["den"] < o["den"], f"C8: resisting drag OFF the wall row leaves Rw at {oi['Rw']} (unplanted {rw_base}) while the body sum falls")
    # NEG8a: drag zeroed off the wall row -> S_w = 1
    o = wall_drag_share(c.V, q, [Kc[i] if i in wall else 0.0 for i in range(c.n)], U, Vs, wall, rho)
    check(o["S_w"] is not None and abs(o["S_w"] - 1.0) < 1e-12 and o["why"] == "WALL-ROW CARRIES THE PUSH", f"NEG8a: drag zeroed off the wall row: S_w = {o['S_w']} (must be 1.0, flagged)")
    # NEG8b: wall-row slip x1e3 downstream -> S_w >= 0.5
    Ux = [(U[i][0] + (1e3 * abs(U[i][0] - Vs[i][0]) + 1e-3 if i in wall else 0.0), U[i][1], U[i][2]) for i in range(c.n)]
    o = wall_drag_share(c.V, q, Kc, Ux, Vs, wall, rho)
    check(o["S_w"] is not None and o["S_w"] >= SW_HOLD and o["why"] == "WALL-ROW CARRIES THE PUSH", f"NEG8b: wall-row slip x1e3 downstream: S_w = {o['S_w']} (must be >= 0.5, flagged)")
    # NEG8c: every slip reversed -> UNDEFINED
    Uf = [(2 * Vs[i][0] - U[i][0], U[i][1], U[i][2]) for i in range(c.n)]
    o = wall_drag_share(c.V, q, Kc, Uf, Vs, wall, rho)
    check(o["S_w"] is None and o["why"].startswith("UNDEFINED: body x-drag not downstream"), f"NEG8c: every slip reversed: S_w {o['S_w']}, {o['why']}")
    # UNDEFINED by cancellation: a body sum that is positive but below half the magnitude
    Uc = [(U[i][0] if i % 3 else 2 * Vs[i][0] - U[i][0], U[i][1], U[i][2]) for i in range(c.n)]
    o = wall_drag_share(c.V, q, Kc, Uc, Vs, wall, rho)
    check(o["S_w"] is None and "cancels" in o["why"] and o["cancel"] is not None and 0 < o["cancel"] < SW_CANCEL, f"S_w: a body sum that cancels is UNDEFINED, den/sum|f| = {o['cancel']}")
    # NEG8e: the wall-row friction plant: S_w UNDEFINED or negative, Rw >= 0.5 and flagged
    Vf = [(U[i][0] + 1e3 * abs(U[i][0] - Vs[i][0]) + 1e-3, Vs[i][1], Vs[i][2]) if i in wall else Vs[i] for i in range(c.n)]
    o = wall_drag_share(c.V, q, Kc, U, Vf, wall, rho)
    check((o["S_w"] is None or o["S_w"] < SW_HOLD) and o["Rw"] >= SW_HOLD and o["Rw_verdict"] == "WALL-ROW FRICTION HOLD",
          f"NEG8e: a wall-row friction plant: S_w {o['S_w']} can never reach 0.5 but Rw = {o['Rw']:.4g} is flagged ({o['Rw_verdict']})")
    # NEG8d: a wall row built from the inlet patch is not the wall row (overlap = the 2 corner cells)
    b = (c.root / "constant/polyMesh/boundary").read_text()
    nf, sfc = (int(x) for x in re.search(r"inlet\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);", b).groups())
    wi = wall_row(own, [("inlet", sfc, nf)])
    check(wi == {j * ST_NX for j in range(ST_NY)} and len(wi & wall) == 2 and wi != wall, f"NEG8d: the wall row from the inlet patch is {len(wi)} cells, overlap with the wall row {len(wi & wall)}")
    # the wall/noSlip agreement and the mesh files are refused, not guessed
    for tag, kw, key in (("U fixedValue on the wall patch", {"u_wall": "fixedValue"}, "disagree"), ("polyMesh patch type on a noSlip wall", {"wall_type": "patch"}, "disagree"),
                         ("no wall patch", {"with_wall": False}, "no no-slip wall patch")):
        d = tmp / ("soft_ref_" + tag.replace(" ", "_"))
        st_mesh(d)
        st_polymesh(d, **kw)
        (d / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\nrho [1 -3 0 0 0 0 0] 1050;\n")
        (d / "log.phaseClotAxisymmetricFluid").write_text("")
        try:
            Case(d).mesh()
            check(False, f"mesh: {tag} is REFUSED")
        except Refused as e:
            check(key in str(e), f"mesh: {tag} is REFUSED ({e})")
    for tag, rel in (("owner", "constant/polyMesh/owner"), ("0/U", "0/U"), ("boundary", "constant/polyMesh/boundary")):
        d = tmp / ("soft_miss_" + tag.replace("/", "_"))
        shutil_copy_tree(base, d, skip_times=True)
        (d / rel).unlink()
        try:
            Case(d).mesh()
            check(False, f"mesh: a tree without {rel} is REFUSED")
        except Refused as e:
            check(rel in str(e), f"mesh: a tree without {rel} is REFUSED, naming it")
    d = tmp / "soft_norho"
    shutil_copy_tree(base, d, skip_times=True)
    (d / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\n")
    try:
        Case(d).rho()
        check(False, "rho: a phaseClotProperties without rho is REFUSED")
    except Refused as e:
        check("rho" in str(e), "rho: a phaseClotProperties without rho is REFUSED")
    # NEG10a: ruptured cells planted in the core are counted in the core, theta-weighted and exactly
    tp = [x / c.phi0 for x in th]
    core = core_flags(c.C, tp, 3e-6)
    rup0 = [0.0] * c.n
    ci = sorted((i for i in core if core[i]), key=lambda i: -th[i])[:5]
    si = sorted((i for i in core if not core[i]), key=lambda i: -th[i])[:3]
    rp = list(rup0)
    for i in ci:
        rp[i] = 1.0
    o2 = ruptured_content(th, c.V, rp, core)
    planted = sum(th[i] * c.V[i] for i in ci)
    check(o2["core"]["rupt_cells"] == 5 and o2["shell"]["rupt_cells"] == 0 and abs(o2["core"]["rupt_content"] - planted) <= 1e-12 * planted,
          f"NEG10a: 5 core cells planted ruptured: core content {o2['core']['rupt_content']:.6e} = planted {planted:.6e}, shell 0")
    for i in si:
        rp[i] = 1.0
    o2 = ruptured_content(th, c.V, rp, core)
    check(o2["shell"]["rupt_cells"] == 3 and o2["body"]["rupt_cells"] == 8, "C10: 3 shell cells planted: shell 3, body 8")
    rp = [0.5] * c.n
    check(ruptured_content(th, c.V, rp, core)["body"]["rupt_cells"] == 0, "C10: ruptured = 0.5 is not ruptured (the line is > 0.5)")
    rp = [1.0 if i not in core else 0.0 for i in range(c.n)]
    check(ruptured_content(th, c.V, rp, core)["body"]["rupt_cells"] == 0, "C10: ruptured fringe cells (outside the body) are not counted (the population trap)")
    # NEG11a, NEG11b: pieces
    xs = sorted(c.C[i][0] for i in core)
    xm = xs[len(xs) // 2]
    th2 = [0.0 if abs(c.C[i][0] - xm) < 1.0e-6 else th[i] for i in range(c.n)]
    o3 = pieces([x / c.phi0 for x in th2], th2, c.V, adj)
    check(o3["pieces"] == 2 and abs(sum(o3["piece_shares"]) - 1.0) < 1e-12, f"NEG11a: the body cut at the median x: {o3['pieces']} pieces {[round(s, 3) for s in o3['piece_shares']]}")
    far = max(range(c.n), key=lambda i: c.C[i][0])
    th3 = list(th)
    th3[far] = c.phi0
    o4 = pieces([x / c.phi0 for x in th3], th3, c.V, adj)
    check(o4["components"] == 2 and o4["pieces"] == 1 and o4["fringe_share"] > 0, f"NEG11b: a 1-cell blob at the outlet end: components {o4['components']}, pieces {o4['pieces']} (fringe, not a piece)")
    check(pieces([0.0] * c.n, [0.0] * c.n, c.V, adj)["pieces"] == 0, "C11: no body: 0 pieces, no division by zero")
    # NEG-lam: core lambda1 planted 1.5 changes the core mean only
    be = _read_tuples(c.root / nm / "be", "symmTensor", c.n)
    be2 = list(be)
    for i in core:
        if core[i]:
            be2[i] = (1.5 ** 2, 0.0, 0.0, 1.0 / 1.5 ** 2, 0.0, 1.0)
    lam = {i: math.sqrt(_eig_max(be2[i])) for i in core}
    wsum = lambda sel: sum(th[i] * c.V[i] for i in sel)
    cs = [i for i in core if core[i]]
    ss = [i for i in core if not core[i]]
    check(abs(sum(th[i] * c.V[i] * lam[i] for i in cs) / wsum(cs) - 1.5) < 1e-12 and abs(sum(th[i] * c.V[i] * lam[i] for i in ss) / wsum(ss) - 1.10) < 1e-12,
          "NEG-lam: core lambda1 planted 1.5: core mean 1.5, shell mean unchanged (1.10)")
    L = next(x for x in sd["lambda1"] if abs(x["t"] - 0.04) < 1e-9)
    check(abs(L["core"]["mean"] - 1.10) < 1e-12 and abs(L["shell"]["mean"] - 1.10) < 1e-12, f"lambda1: the fixture's core/shell means are the planted 1.10: {L['core']['mean']}, {L['shell']['mean']}")
    # the shared core split: lambda1_obs given the frame's core_flags equals its own
    th4 = c.theta(nm)
    check(lambda1_obs(c, nm, th4, card)["core"]["mean"] == lambda1_obs(c, nm, th4, card, core_flags(c.C, [x / c.phi0 for x in th4], 3e-6))["core"]["mean"], "lambda1_obs: the shared core split changes nothing")
    # ---- the falsifier scenarios (outcomes), each seen to fire and not to fire
    def run_scen(tag, **kw):
        d = st_soft_child(tmp / f"soft_{tag}", **kw)
        o_ = []
        r_ = score_child(card, SOFT_CHILD, d, o_)
        return r_, r_["soft"]["falsifiers"], "\n".join(o_)

    r0, f0, txt0 = run_scen("jam_again", pos=held, qfn=jam)
    check(f0["F1"]["status"] == "FIRES" and "not wall-drag held" in (f0["F1"]["attribution"] or ""), f"F1: a physical jam (no rupture, Q/Q0 0.01, core lambda1 1.10) FIRES, not wall-drag held: {f0['F1'].get('attribution')}")
    check(f0["F40"]["status"] == "FIRES", f"F40: no core rupture, no extrusion, Q/Q0 0.01 at 40 ms FIRES: {f0['F40']['why']}")
    check(f0["F2"]["status"] == "NOT FIRED", f"F2: no shell rupture: NOT FIRED: {f0['F2']['why']}")
    check(f0["F5"]["status"] == "NOT FIRED", f"F5: class {r0['class']} is not a passage: NOT FIRED")
    rf, ff, _ = run_scen("wallheld", pos=held, qfn=jam, fric=10.0)
    check(ff["F1"]["status"] == "FIRES" and ff["F1"]["Rw_window_mean"] >= 0.5 and "numerical (wall-row drag) hold" in ff["F1"]["attribution"],
          f"F1 + Rw: the same jam with a wall-row friction plant is a numerical (wall-row drag) hold: Rw window mean {ff['F1']['Rw_window_mean']}")
    check(ff["F1"]["Rw_window_mean"] > 100 * max(f0["F1"]["Rw_window_mean"], 1e-12), "F1 + Rw: the friction plant raises Rw far above the unplanted jam's")
    rs, fs, _ = run_scen("shell_only", pos=held, qfn=jam, rup_shell=4)
    check(fs["F2"]["status"] == "FIRES", f"F2: shell-only rupture with core lambda1 1.10 FIRES: {fs['F2']['why']}")
    rc, fc, _ = run_scen("core_rupt", pos=held, qfn=jam, rup_core=4, rup_shell=4)
    check(fc["F1"]["status"] == "NOT FIRED" and fc["F2"]["status"] == "NOT FIRED" and fc["F40"]["status"] == "NOT FIRED",
          f"core rupture from the first write: F1, F2 (mode c has core ruptured content) and F40 (mode a stands) NOT FIRED: F1 {fc['F1']['status']}, F2 {fc['F2']['status']}, F40 {fc['F40']['status']}")
    rc2, fc2, _ = run_scen("core_rupt_late", pos=held, qfn=jam, rup_core=4, rup_shell=4, rup_from=0.06)
    check(fc2["F40"]["status"] == "FIRES" and fc2["F1"]["status"] == "NOT FIRED", f"core rupture only from 60 ms: F40 (the 40 ms state) FIRES, F1 (the final window) NOT FIRED: {fc2['F40']['why']}")
    rhi, fhi, _ = run_scen("lam_high", pos=held, qfn=jam, lam_core=1.35)
    check(fhi["F1"]["status"] == "NOT FIRED" and fhi["F2"]["status"] == "NOT FIRED", f"core mean lambda1 1.35: F1 (needs < 1.30) and F2 (needs - 1 < 0.3) NOT FIRED: {fhi['F1']['why']}")
    pas = lambda t: [(seat[0], 0.0, R)] if t < 0.05 else [(T[0] + 40e-6 * a1[0], T[1] + 40e-6 * a1[1], R)]
    rp_, fp_, _ = run_scen("passage", pos=pas, qfn=lambda t: 0.01 if t < 0.05 else 0.6)
    check(rp_["class"] in ("3", "4") and fp_["F5"]["status"] == "FIRES", f"F5: class {rp_['class']} reached with no ruptured content FIRES: {fp_['F5']['why']}")
    rp2, fp2, _ = run_scen("passage_rupt", pos=pas, qfn=lambda t: 0.01 if t < 0.05 else 0.6, rup_core=4, rup_shell=30)
    check(fp2["F5"]["status"] == "NOT FIRED", f"F5: the same passage with ruptured content NOT FIRED: {fp2['F5']['why']}")
    rcut, fcut, _ = run_scen("cut", pos=held, qfn=jam, cut_x=seat[0] - 5e-6)
    check(rcut["soft"]["rupt"][-1]["pieces"]["pieces"] == 2 and rcut["soft"]["rupt"][0]["pieces"]["pieces"] == 1, "C11 end to end: the body is one piece at 20 ms and two from 60 ms (a planted cut)")
    pr = rp2["soft"]["prediction"]
    check(any(x["clause"].startswith("at 120 ms: class 3") and x["held"] is not None for x in pr) and len(pr) == 10, f"prediction: 10 clauses evaluated: {len(pr)}")
    # the incomplete run and the missing fields are stated, not crashed
    short = st_soft_child(tmp / "soft_short", pos=held, qfn=jam, t_end=0.05)
    o_ = []
    rsh = score_child(card, SOFT_CHILD, short, o_)
    check(not rsh["complete"] and rsh["soft"]["falsifiers"]["F1"]["status"] == "NOT EVALUABLE" and rsh["soft"]["falsifiers"]["F2"]["status"] == "NOT EVALUABLE"
          and rsh["soft"]["falsifiers"]["F40"]["status"] == "FIRES", "an incomplete run: F1, F2 NOT EVALUABLE with the reason, F40 (reached 40 ms) still scored")
    for field, why in (("clotDrag", "clotDrag, U and Vs"), ("ruptured", "`ruptured`"), ("be", "be and theta")):
        d = st_soft_child(tmp / f"soft_no_{field}", pos=held, qfn=jam, drop=(field,))
        o_ = []
        rm = score_child(card, SOFT_CHILD, d, o_)
        check(any("INCOMPLETE (soft instruments)" in f and why in f for f in rm["fails"]), f"missing {field}: an INCOMPLETE FAIL line naming it: {rm['fails'][:1]}")
    # the wrong card
    plain = st_card()
    d = tmp / "soft_jam"
    try:
        score_child(plain, SOFT_CHILD, d, [])
        check(False, "a card without the soft child is REFUSED for W_281_SOFT")
    except Refused as e:
        check("W_281_SOFT" in str(e), f"a card without the soft child is REFUSED for W_281_SOFT ({e})")
    cc = st_soft_card()
    del cc["soft"]
    try:
        score_child(cc, SOFT_CHILD, d, [])
        check(False, "a card without the soft block is REFUSED for W_281_SOFT")
    except Refused as e:
        check("soft" in str(e), f"a card without the soft block is REFUSED for W_281_SOFT ({e})")
    for tag, mut, key in (("F1 core_lambda1_max 1.4", lambda s: s["F1"].__setitem__("core_lambda1_max", 1.4), "core_lambda1_max"),
                          ("F40 at 0.05", lambda s: s["F40"].__setitem__("at_s", 0.05), "at_s"),
                          ("F2 core_dlambda_max missing", lambda s: s["F2"].pop("core_dlambda_max"), "core_dlambda_max"),
                          ("A8 cap 4", lambda s: s["A8"].__setitem__("cap_gib", 4.0), "cap_gib"),
                          ("A4s_prime tail 0.01", lambda s: s["A4s_prime"].__setitem__("tail_s", 0.01), "tail_s"),
                          ("Rw line 0.6", lambda s: s["F1"].__setitem__("rw_min", 0.6), "rw_min"),
                          ("baselines lambda1 without core", lambda s: s["baselines"]["lambda1"]["0.02"].pop("core"), "core"),
                          ("prediction by_40ms without q_over_q0", lambda s: s["prediction"]["by_40ms"].pop("q_over_q0"), "q_over_q0")):
        cc = st_soft_card()
        mut(cc["soft"])
        try:
            load_soft(cc)
            check(False, f"soft card: {tag} is REFUSED")
        except Refused as e:
            check(key in str(e), f"soft card: {tag} is REFUSED ({e})")
    cc = st_soft_card()
    cc["children"][SOFT_CHILD]["G_sim_Pa"] = 41.6
    try:
        load_card(cc)
        check(False, "card: W_281_SOFT with G 41.6 (the stiff clot) is REFUSED")
    except Refused as e:
        check("G_sim_Pa" in str(e), "card: W_281_SOFT with G 41.6 (the stiff clot) is REFUSED")
    # A4s', A8
    steps = [(1e-3 * k, 5e-4) for k in range(1, 101)] + [(0.1 + 4e-6 * k, 4e-6) for k in range(1, 1500)]
    ap = a4s_prime(steps, 5e-3, 1e-5)
    check(ap is not None and ap[1] and abs(ap[0] - 4e-6) < 1e-9, f"A4s': a session ending at dt 4e-6 over its last 5 ms: RE-PLAN (mean {ap[0]:.3e})")
    ap = a4s_prime([(1e-3 * k, 2e-5) for k in range(1, 100)], 5e-3, 1e-5)
    check(ap is not None and not ap[1], "A4s': a session ending at dt 2e-5: ok")
    check(a4s_prime([], 5e-3, 1e-5) is None, "A4s': an empty log is not a pass")
    check(output_gib(base) > 0 and output_gib(base) < 0.5, f"A8: the output measure reads the time directories: {output_gib(base):.4f} GiB")
    # the soft child and the answer line
    a = answer({"W_281": "1", SOFT_CHILD: "3"}, {})
    check(any("W_281_SOFT" in l and "not the answer to the clog test" in l for l in a) and not any("CLOGS" in l and "W_281_SOFT" in l for l in a), "A7: the soft child's answer line is a sensitivity case, not the clog-test answer")
    # main: the soft card end to end, exit codes
    cp = tmp / "soft_card.json"
    cp.write_text(json.dumps(card))
    ex = lambda *a_: subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--card", str(cp), *a_], capture_output=True, text=True)
    r_ok = ex("--w-281-soft", str(base))
    check(r_ok.returncode == 0 and "VERDICT: no FAIL" in r_ok.stdout, f"main: the seated soft child scores with exit 0 (got {r_ok.returncode})")
    r_bad = ex("--w-281-soft", str(tmp / "soft_no_clotDrag"))
    check(r_bad.returncode == 1 and "INCOMPLETE (soft instruments): no movie frame holds clotDrag, U and Vs" in r_bad.stdout, f"main: a tree without clotDrag exits 1 with the reason (got {r_bad.returncode})")
    shutil_copy_tree(base, tmp / "soft_noU_full")
    (tmp / "soft_noU_full" / "0" / "U").unlink()
    r_mesh = ex("--w-281-soft", str(tmp / "soft_noU_full"))
    check(r_mesh.returncode == 2 and "REFUSED" in r_mesh.stdout and "no 0/U" in r_mesh.stdout, f"main: a tree without 0/U exits 2 with the reason (got {r_mesh.returncode})")
    cp2 = tmp / "plain_card.json"
    cp2.write_text(json.dumps(st_card()))
    r_nc = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--card", str(cp2), "--w-281-soft", str(base)], capture_output=True, text=True)
    check(r_nc.returncode == 2 and "W_281_SOFT" in r_nc.stdout, f"main: the older card for W_281_SOFT exits 2 (got {r_nc.returncode})")
    r_both = ex("--w-281", str(base), "--w-281-soft", str(base))
    check(r_both.returncode == 0 and "matched time" in r_both.stdout, f"main: both children give the matched-time comparison, exit 0 (got {r_both.returncode})")
    r_old = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--card", str(cp), "--w-35", str(base)], capture_output=True, text=True)
    check(r_old.returncode != 0, f"main: --w-35 is gone (argparse exit {r_old.returncode})")
    # the exit status of the numerical gates (verification 08, D1): each is a copy of the good tree above, scored through main, so a gate whose
    # line is dropped from `fails` / `bad`, or whose threshold moves, changes an exit status here
    def soft_variant(tag, *, tail_dt=None, pad_gib=None):
        d = tmp / ("soft_var_" + tag)
        shutil_copy_tree(base, d)
        if tail_dt is not None:   # a log whose steps after 114 ms all have deltaT = tail_dt (the A4s' window, 5 ms, lies inside them)
            steps, t, n = [], 0.0, 0
            while t < 0.114 - 1e-12:
                t, n = t + 5e-4, n + 1
                steps.append((n, t, 5e-4, {}))
            while t < 0.120 - 1e-12:
                t, n = t + tail_dt, n + 1
                steps.append((n, t, tail_dt, {}))
            (d / "log.phaseClotAxisymmetricFluid").write_text(st_log(steps, lam_dom=PINNED["lambda_dom"]["281"]))
        if pad_gib is not None:   # a sparse file: output_gib reads st_size, so the tree measures pad_gib without holding the bytes
            last = max((q_ for q_ in d.iterdir() if q_.is_dir() and _is_time(q_.name)), key=lambda q_: float(q_.name))
            with open(last / "pad", "wb") as fh:
                fh.truncate(int(pad_gib * 2 ** 30))
        return d
    for tag, kw, rc_want, word in (("A8 measured 3.5 GiB, over the 3.0 GiB cap", {"pad_gib": 3.5}, 1, "A8 output"),
                                   ("A8 measured 2.5 GiB, within the cap", {"pad_gib": 2.5}, 0, None),
                                   ("A4s' session-end mean dt 7e-6", {"tail_dt": 7e-6}, 1, "RE-PLAN A4s'"),
                                   ("A4s' mean dt 9e-6, under the 1e-5 line", {"tail_dt": 9e-6}, 1, "RE-PLAN A4s'"),
                                   ("A4s' mean dt 1.1e-5, over the 1e-5 line", {"tail_dt": 1.1e-5}, 0, None)):
        r_v = ex("--w-281-soft", str(soft_variant(re.sub(r"\W+", "_", tag)[:16], **kw)))
        v_line = next((l for l in r_v.stdout.splitlines() if l.startswith("VERDICT")), "(no VERDICT line)")
        if word:
            check(r_v.returncode == rc_want and word in v_line, f"main: {tag}: exit {rc_want} naming {word!r} (got {r_v.returncode}; {v_line[:120]})")
        else:
            check(r_v.returncode == rc_want and "RE-PLAN" not in r_v.stdout and "A8 output" not in v_line, f"main: {tag}: exit 0, no RE-PLAN, no A8 FAIL (got {r_v.returncode}; {v_line[:120]})")


def shutil_copy_tree(src: Path, dst: Path, skip_times: bool = False) -> None:
    """Copy a fixture case; skip_times leaves out the time directories (the mesh-file refusals need only constant/, 0/ and the log)."""
    import shutil
    shutil.copytree(src, dst, ignore=(lambda d, names: [n for n in names if _is_time(n) and float(n) > 0] + (["postProcessing"] if skip_times else [])) if skip_times else None)


def self_test(b85: Path) -> int:
    fails = []

    def check(cond: bool, what: str):
        print(("ok   " if cond else "FAIL ") + what)
        if not cond:
            fails.append(what)

    card = st_card()
    load_card(card, need_q0=True)
    T, (a1, a2) = ST_T, ST_A
    u35 = ST_UBAR["35"]
    R = 10e-6
    seat = (T[0] - R - 1.0e-6, 0.0)

    def travel_to_seat(v):
        x0 = seat[0] - 12e-6
        return lambda t: [(min(seat[0], x0 + v * t), 0.0, R)]

    def at(p, s, R_):
        return (T[0] + s * p[0], T[1] + s * p[1], R_)

    def creep(q_after_seat, v_cr, end=0.150):
        base = travel_to_seat(0.5 * u35)
        t0 = end - 0.040
        return (lambda t: [(base(t)[0][0], -v_cr * max(0.0, t - t0), R)])

    seat_q = lambda q_seat: (lambda t: 0.5 if t < 0.0192 else q_seat)
    late = lambda t: 0.5 if t < 0.0192 else (0.3 if t < 0.150 - 0.010 else 0.01)

    def be_fn(C, th):
        cx, cy = seat
        dist = [math.hypot(p[0] - cx, p[1] - cy) for p in C]
        pick = lambda r: min(range(len(C)), key=lambda i: abs(dist[i] - r))
        ic, i45, i15, ifr = pick(0.0), pick(5.5e-6), pick(8.5e-6), pick(11.0e-6)
        lamd = {ic: 1.1, i45: 1.25, i15: 1.3, ifr: 2.0}
        out = []
        for i in range(len(C)):
            l = lamd.get(i, 1.0)
            out.append((l * l, 0.0, 0.0, 1.0 / (l * l), 0.0, 1.0))
        be_fn.ids = (ic, i45, i15, ifr, lamd)
        return out

    with tempfile.TemporaryDirectory(prefix="s262-st-") as tmp:
        tmp = Path(tmp)
        cases = {   # name: (drive, pos, qfn, expected class, be)
            "class2s_12_12": ("35", lambda t: [at(a1, 25e-6, 5e-6), at(a2, 25e-6, 5e-6), (-30e-6, 0.0, 12e-6)], lambda t: 0.1, "2s"),
            "hole_split_40_40": ("35", lambda t: [at(a1, 20e-6, 8e-6), at(a2, 20e-6, 8e-6), (-30e-6, 0.0, 6e-6)], lambda t: 0.1, "2s"),
            "class4_d1": ("35", lambda t: [at(a1, 40e-6, R)], lambda t: 0.6, "4"),
            "hole_full_d2": ("281", lambda t: [at(a2, 40e-6, R)], lambda t: 0.6, "4"),
            "class3": ("35", lambda t: [at(a1, 2e-6, R)], lambda t: 0.4, "3"),
            "class1": ("35", travel_to_seat(0.5 * u35), seat_q(0.01), "1"),
            "nogap_20_20": ("35", lambda t: [(T[0] - 5e-6, 0.0, R)], lambda t: 0.01, "1"),
            "class2": ("35", travel_to_seat(0.5 * u35), seat_q(0.2), "2"),
            "late_clog": ("35", travel_to_seat(0.5 * u35), late, "2"),
            "class1c": ("35", creep(0.3, 0.05 * u35), seat_q(0.3), "1c"),
            "hole_creep": ("35", creep(0.02, 0.05 * u35), seat_q(0.02), "1c"),
            "unresolved": ("35", creep(0.7, 0.05 * u35), seat_q(0.7), "UNRESOLVED"),
            "class5": ("35", lambda t: [(-50e-6 + 0.25 * u35 * t, 0.0, R)], lambda t: 0.6, "5"),
            "nocontact_low_q_is_5": ("35", lambda t: [(-50e-6 + 0.25 * u35 * t, 0.0, R)], lambda t: 0.3, "5"),
            "nocontact_parent_clog_is_5": ("35", lambda t: [(-40e-6, 0.0, R)], lambda t: 0.01, "5"),
            "slow_travel": ("35", travel_to_seat(0.15 * u35), lambda t: 0.5 if t < 0.064 else 0.01, "1"),
            "stalled": ("35", lambda t: [(-40e-6, 0.0, R)], lambda t: 0.6, "5"),
        }
        res = {}
        for nm, (drv, pos, qfn, want) in cases.items():
            st_child(tmp / nm, drive=drv, pos=pos, qfn=qfn, be_fn=be_fn if nm == "class1" else None)
            out = []
            r = score_child(card, "W_35" if drv == "35" else "W_281", tmp / nm, out)
            res[nm] = r
            o = r["obs"]
            check(r["class"] == want, f"A1 {nm}: class {r['class']} (want {want}); past {o['past'][0]:.3f}/{o['past'][1]:.3f}, gap {o['gap']}, "
                                      f"Q mean {o['q_mean']:.3f}, sustain {o['q_sustain_s']:.4f}, |V|+2SE/ubar "
                                      f"{(o['v_upper'] or 0) / ST_UBAR[drv]:.4f}, contact {o['ever_contact']}")
        # the instruments' margins on the plants (each class case sits clear of the lines it tests)
        p = res["class2s_12_12"]["obs"]["past"]
        check(0.10 <= min(p) and max(p) < 0.25, f"2s 12/12 case: both past in [0.10, 0.25): {p}")
        p = res["hole_split_40_40"]["obs"]["past"]
        check(min(p) >= 0.25, f"40/40 split case: both past >= 0.25 (it is also a class-3 state): {p}")
        p = res["nogap_20_20"]["obs"]["past"]
        check(0.10 <= min(p) and max(p) < 0.25 and not res["nogap_20_20"]["obs"]["gap"], f"no-gap case: both past in [0.10, 0.25), no gap: {p}")
        check(res["class3"]["obs"]["past"][0] < 0.9, f"class 3 case: past d1 < 0.9: {res['class3']['obs']['past']}")
        check(res["class1"]["obs"]["past"][0] < 0.10, f"seated case: past d1 < 0.10 (a rigid clot at the tip): {res['class1']['obs']['past']}")
        check(res["late_clog"]["obs"]["q_mean"] > Q_CLOG and 0 < res["late_clog"]["obs"]["q_sustain_s"] < SUSTAIN_S,
              "late clog: window mean > 0.05 and the trailing run < 20 ms")
        # A6, the stall FAIL
        check(res["slow_travel"]["travel"]["flag"] and not res["slow_travel"]["fails"],
              f"A6: travel at 0.15 ubar is FLAGGED, not a FAIL: {res['slow_travel']['travel']['v_travel']}")
        check(not res["class1"]["travel"]["flag"], f"A6: travel at 0.5 ubar is not flagged: {res['class1']['travel']['v_travel']}")
        check(not res["class5"]["travel"]["flag"] and not res["class5"]["fails"], "A6/stall: travel at 0.25 ubar: no flag, no FAIL")
        check(any("never moving" in f for f in res["stalled"]["fails"]), "section 8: a clot that never moves before contact is a FAIL")
        # lambda1
        L = res["class1"]["lambda1"]
        ic, i45, i15, ifr, lamd = be_fn.ids
        if L:
            L = L[-1]
            c1 = Case(tmp / "class1")
            th = c1.theta(_tname(0.150))
            tp = [x / 0.45 for x in th]
            body = [i for i in range(c1.n) if tp[i] >= 0.5]
            want_mean = sum(th[i] * c1.V[i] * lamd.get(i, 1.0) for i in body) / sum(th[i] * c1.V[i] for i in body)
            check(tp[ifr] < 0.5 and tp[ifr] > 0.2, f"lambda1: the fringe plant sits at theta/phi0 {tp[ifr]:.3f} in (0.2, 0.5)")
            check(abs(L["body"]["max"] - 1.3) < 1e-12 and L["body"]["at"] == c1.C[i15], f"lambda1: body max 1.3 at the shell cell: {L['body']}")
            check(L["core"] is not None and abs(L["core"]["max"] - 1.1) < 1e-12, f"lambda1: core max 1.1 (the 4.5 um-deep 1.25 cell is shell): {L['core']}")
            check(abs(L["shell"]["max"] - 1.3) < 1e-12 and not L["body"]["max_in_core"], "lambda1: shell max 1.3")
            check(abs(L["body"]["mean"] - want_mean) <= 1e-12 * want_mean, f"lambda1: content-weighted body mean {L['body']['mean']} = {want_mean}")
        else:
            check(False, "lambda1: no be frame read")
        # A4
        steps = [(1e-3 * k, 5e-4) for k in range(1, 15)] + [(0.015 + 4e-6 * k, 4e-6) for k in range(1, 700)] + [(0.0178 + 5e-4 * k, 5e-4) for k in range(1, 50)]
        check(a4_collapse(steps, 0.012) is not None, "A4: dt 4e-6 over > 2 ms after contact: STOP")
        check(a4_collapse(steps, 0.0179) is None, "A4: the same collapse before contact: no STOP")
        steps6 = [(0.015 + 6e-6 * k, 6e-6) for k in range(1, 700)] + [(0.020 + 5e-4 * k, 5e-4) for k in range(1, 50)]
        check(a4_collapse(steps6, 0.012) is None, "A4: dt 6e-6 after contact: no STOP")
        mix = [(0.015 + 5.2e-6 * k, 4e-6 if k % 5 < 2 else 6e-6) for k in range(1, 900)] + [(0.0197 + 5e-4 * k, 5e-4) for k in range(1, 50)]
        check(a4_collapse(mix, 0.012) is None, "A4: 40% of the steps at 4e-6, 60% at 6e-6 (median 6e-6): no STOP")
        # A2, the lock test
        def rows(spec):
            out, t = [], 0.0
            for n, (dt, b) in enumerate(spec, 1):
                t += dt
                d = {"step": str(n), "time": repr(t), "deltaT": repr(dt), "dtGrowth": repr(1.2 * dt)}
                d.update({k: repr(v) for k, v in b.items()})
                out.append(d)
            return out
        I, end = 3e-3, 0.027
        grid = [k * I for k in range(1, 10)]
        good = rows([(5e-5, {"dtMax": 5e-5})] * 540)
        check(lock_test(good, I, end, grid)["verdict"] == "PASS", "A2: r = 1, 9 marks on grid: PASS")
        mixed = rows([(5e-5, {"dtMax": 5e-5}) if n % 2 else (3e-5, {"dtMax": 5e-5, "dtGrowth": 3e-5}) for n in range(900)])
        for d in mixed:
            if d["dtGrowth"] == d["deltaT"]:
                d["binder"] = "growth"
        lt = lock_test(mixed, I, end, grid)
        check(lt["verdict"] == "FAIL" and abs(lt["share"] - 0.5) < 0.01, f"A2: half the steps growth-limited at r 0.6: FAIL, share {lt['share']:.3f} (growth steps counted)")
        early = rows([(1e-5, {"dtMax": 1e-4})] * 29 + [(5e-5, {"dtMax": 5e-5})] * 300)
        check(lock_test(early, 1e-4, 0.0153, [k * 1e-4 for k in range(1, 154)])["verdict"] == "PASS",
              "A2: steps 1-29 at r 0.1 are not counted: PASS")
        premark = rows([(5e-5, {"dtMax": 5e-5})] * 30 + [(1e-5, {"dtMax": 1e-4})] * 140 + [(5e-5, {"dtMax": 5e-5})] * 600)
        lt = lock_test(premark, 3e-3, 0.033, [k * 3e-3 for k in range(1, 12)])
        check(lt["verdict"] == "PASS", f"A2: steps >= 30 at t <= the first mark are not counted: PASS ({lt['counted']} counted)")
        strict = rows([(5e-5 / 1.01, {"dtMax": 5e-5, "dtElastic": 5e-5})] * 540)
        check(lock_test(strict, I, end, grid)["median_r"] == 1.0, "A2: dtElastic/1.01 binding gives r = 1")
        check(lock_test(good, I, end, grid[:8])["verdict"] == "FAIL", "A2: 8 marks written: FAIL")
        check(lock_test(good, 3e-3, 0.024, grid[:8])["verdict"] == "FAIL", "A2: 8 marks planned and written (< 9): FAIL")
        check(lock_test(good, I, end, grid[:2] + [grid[2] + 1e-10] + grid[3:])["verdict"] == "FAIL", "A2: a mark 1e-10 s off grid: FAIL")
        check(lock_test(good, I, end, grid + [0.03])["verdict"] == "FAIL", "A2: 10 dirs for 9 planned marks: FAIL")
        check(lock_test(good, I, end, None)["verdict"] != "PASS", "A2: no directories: never PASS")
        # A2 on B85: the test can fail
        for ch, want in B85_SHARES:
            lp = b85 / ch / "log.phaseClotAxisymmetricFluid"
            if not lp.is_file():
                check(False, f"A2 on B85 {ch}: {lp} absent (pass --b85 RUNS)")
                continue
            lt = lock_test(dt_rows_from_file(lp), B85_FIRST_MARK, 1.0, None)
            check(lt["verdict"] == "FAIL" and round(lt["share"], 3) == want,
                  f"A2 on B85 {ch}: FAIL with share {lt['share']:.3f} (numerics 05: {want:.3f}); counted {lt['counted']}, median r {lt['median_r']:.3f}")
        # A3
        check(q0_ratio_ok(1.0, 7.982 * 0.985)[1], "A3: ratio 0.985 x 7.982 (inertia) PASSES")
        check(not q0_ratio_ok(1.0, 7.982 * 1.005)[1], "A3: ratio 1.005 x 7.982 FAILS (one-sided)")
        check(not q0_ratio_ok(1.0, 7.982 * 0.975)[1], "A3: ratio 0.975 x 7.982 FAILS")
        check(q0_ratio_ok(0.0, 1.0) == (None, False), "A3: a zero Q0(35) FAILS, never divides")
        zf = {k: [(1e-3 * n, 0.0) for n in range(1, 6)] for k in ("q_in", "q_out", "q_out1", "q_out2")}
        zg = gate_checks(zf, [0.0], 1.88e-3)
        check(zg["checks"] and not any(zg["checks"].values()), f"gates: a zero-flow gate is a FAIL line, not an exception: {zg['checks']}")
        lgz, sz = st_dry()
        sz = {k: ([(t, 0.0) for t, _ in v] if k.startswith("q_") else v) for k, v in sz.items()}
        dz = dry_checks(lgz, sz, {"p_in_m2_s2": PINNED["p_in"]["35"], "lambda_dom": 0.03385, "G_sim_Pa": PINNED["G"]})
        check(dz["checks"]["flux closure"] is False, f"dry: a zero-flow dry run is a FAIL line (flux closure), not an exception: {dz['report']}")
        # launch-1 gates, end to end
        out = []
        g = score_gates(card, {"W_GATE_35": st_gate(tmp / "g35", drive="35"), "W_GATE_281": st_gate(tmp / "g281", drive="281")}, out)
        check(all(g["W_GATE_35"]["gate"]["checks"].values()) and all(g["W_GATE_281"]["gate"]["checks"].values()), f"gates: all PASS: {[g[k]['gate']['checks'] for k in ('W_GATE_35', 'W_GATE_281')]}")
        check(g["W_GATE_35"]["lock"]["verdict"] == "PASS" and g["W_GATE_281"]["lock"]["verdict"] == "PASS", "gates: lock tests PASS")
        check(g["ratio"]["ok"], f"gates: ratio {g['ratio']['ratio']:.4f} PASS")
        for tag, kw, key in (("split 0.507", {"split": 0.507}, "split 0.500 +- 0.005"), ("closure 1e-5", {"closure": 1e-5}, "flux closure < 1e-6"),
                             ("centreline x1.06", {"u_factor": 1.06}, "centreline +-5%"), ("drift", {"drift": 2.0}, "Q0 steady")):
            gg = score_gates(card, {"W_GATE_35": st_gate(tmp / f"g35_{tag}", drive="35", **kw)}, [])
            check(not gg["W_GATE_35"]["gate"]["checks"][key], f"gates: {tag}: {key} FAILS")
        gg = score_gates(card, {"W_GATE_35": st_gate(tmp / "g35_ok2", drive="35", split=0.503, u_factor=1.04, closure=5e-7, drift=0.05)}, [])
        check(all(gg["W_GATE_35"]["gate"]["checks"].values()), f"gates: split 0.503, centreline x1.04, closure 5e-7, small drift PASS: {gg['W_GATE_35']['gate']}")
        gg = score_gates(card, {"W_GATE_35": st_gate(tmp / "g35_off", drive="35", off=1e-10)}, [])
        check(gg["W_GATE_35"]["lock"]["verdict"] == "FAIL", "gates: a movie dir 1e-10 s off grid: lock FAIL")
        # dry runs (A5 and section 8)
        dk = card["drives"]["35"]
        r = dry_checks(*st_dry(), dk)
        check(all(r["checks"].values()) and all(r["a5"].values()), f"dry: in band, all PASS: {r}")
        for tag, kw, key, sect in (("C1 0.03", {"c1": 0.03}, "C1 dt/t at step 20 in [0.005, 0.02]", "a5"),
                                   ("C1 0.004", {"c1": 0.004}, "C1 dt/t at step 20 in [0.005, 0.02]", "a5"),
                                   ("18 s/step", {"sps": 18.0}, "s/step in [9.6, 16.9]", "a5"), ("8 s/step", {"sps": 8.0}, "s/step in [9.6, 16.9]", "a5"),
                                   ("13,337 cells", {"cells": 13337}, "body cells 13,338", "checks"),
                                   ("lambdaDom +1e-3", {"lam": 0.03385 * 1.001}, "lambdaDom echoed", "checks"),
                                   ("p_in +1e-9", {"pin": PINNED["p_in"]["35"] * (1 + 1e-9)}, "p_in echoed", "checks"),
                                   ("closure 1e-10", {"closure": 1e-10}, "flux closure", "checks")):
            r = dry_checks(*st_dry(**kw), dk)
            check(not r[sect][key], f"dry: {tag}: {key} is {'RE-PLAN' if sect == 'a5' else 'FAIL'} ({r['report']})")
        # A7
        a = answer({"W_35": "1", "W_281": "3"}, {"W_35": 0.004, "W_281": 0.6})
        check(any("CLOGS without friction at the calibrated 35 Pa drive" in l for l in a) and any("does NOT clog: it enters a branch" in l for l in a)
              and all(any(c in l for l in a) for c in CONDITIONS) and INVERTED not in a, "A7: W_35 class 1, W_281 class 3, the three conditions")
        a7_design = ("the pressure inlet caps the load at p_in, which biases toward a clog",   # design A7 (i)-(iii), pinned here
                     "at real network pressures (1.65-4 kPa on an occluding clot), no measured G holds this wedge (physics 01/46)",
                     "the wall Brinkman layer is numerical: it slows the travel and sets the entry times; only the fact of entry is physical")
        check(all(any(f in l for l in a) for f in a7_design), "A7: the three conditions carry the design's text")
        a = answer({"W_35": "4", "W_281": "1"}, {})
        check(INVERTED in a, "A7: the inverted pair is an ANOMALY")
        a = answer({"W_35": "2", "W_281": "2s"}, {"W_35": 0.123})
        check(any("LEAKS (Q/Q0 0.123)" in l for l in a) and any("SPLITS on the apex" in l for l in a) and sum(c in l for l in a for c in CONDITIONS) == 3,
              "A7: class 2 with its Q/Q0, class 2s, three conditions once")
        a = answer({"W_35": "1c", "W_281": "5"}, {})
        check(any("still seating at the end: undecided" in l for l in a) and any("no contact: inconclusive at this drive" in l for l in a), "A7: 1c, 5")
        check(any("UNRESOLVED: reported as such" in l for l in answer({"W_35": "UNRESOLVED"}, {})), "A7: UNRESOLVED")
        check(set(ANSWER) == set(CLASS_ORDER) | {"UNRESOLVED"}, "A7: one answer per class")
        # the card's refusals
        for tag, mut in (("missing drives.281.u_bar_m_s", lambda c: c["drives"]["281"].pop("u_bar_m_s")),
                         ("missing gates", lambda c: c.pop("gates")),
                         ("tip off by 1e-4 D0", lambda c: c["geometry"].__setitem__("tip_m", [ST_T[0] + 1e-4 * ST_D0, 0.0])),
                         ("window 0.030", lambda c: c["children"]["W_35"].__setitem__("window_s", 0.030)),
                         ("W_35 end 0.260", lambda c: c["children"]["W_35"].__setitem__("end_s", 0.260)),
                         ("W_281 end 0.040", lambda c: c["children"]["W_281"].__setitem__("end_s", 0.040)),
                         ("gate 35 to 10 ms", lambda c: c["gates"]["W_GATE_35"].__setitem__("end_s", 0.010)),
                         ("lambda_dom 0.0339", lambda c: c["drives"]["35"].__setitem__("lambda_dom", 0.0339))):
            cc = st_card()
            mut(cc)
            try:
                load_card(cc)
                check(False, f"card: {tag} is REFUSED")
            except Refused as e:
                check(True, f"card: {tag} is REFUSED ({e})")
        cc = st_card()
        cc["drives"]["35"]["Q0_m3_s"] = None
        load_card(cc)
        try:
            load_card(cc, need_q0=True)
            check(False, "card: a null Q0 is REFUSED when a child is scored")
        except Refused:
            check(True, "card: a null Q0 is accepted for launch 1 and REFUSED when a child is scored")
        st_child(tmp / "main281", drive="281", pos=travel_to_seat(0.5 * ST_UBAR["281"]), qfn=seat_q(0.01))   # a seated W_281 for the exit-status checks
        cc = st_card()
        cc["drives"]["281"].pop("Q0_m3_s")
        cp = tmp / "card_missing.json"
        cp.write_text(json.dumps(cc))
        rc = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--card", str(cp), "--w-281", str(tmp / "main281")],
                            capture_output=True, text=True).returncode
        check(rc == 2, f"main: a card missing a key exits 2 (got {rc})")
        cp.write_text(json.dumps(st_card()))
        rc = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--card", str(cp), "--w-281", str(tmp / "main281")],
                            capture_output=True, text=True).returncode
        check(rc == 0, f"main: the seated W_281 child scores with exit 0 (got {rc})")
        soft_self_test(tmp, check)
        # the drive of a fanPressure child (case Y_MM, 08-red-team-reviewer #2): refused by name, on a fanPressure fixture; the unchanged drives still score
        sys.path.insert(0, str(REPO / "cases/AM2020_planar_mural_detachment/scripts/y_gate"))
        import y_mm_gates as ymm
        fan = {"inlet": "fanPressure", "p_in_m2_s2": 6.35e-3, "lambda_dom": 0.9, "G_sim_Pa": 7.41}
        try:
            dry_checks(*st_dry(), fan)
            check(False, "dry_checks: a fanPressure drive is REFUSED")
        except Refused:
            check(True, "dry_checks: a fanPressure drive is REFUSED (no constant p_in to echo)")
        try:
            load_card(ymm._card())
            check(False, "load_card: a Y_MM scorer card is REFUSED by the wide-clot scorer")
        except Refused:
            check(True, "load_card: a Y_MM scorer card is REFUSED by the wide-clot scorer (it pins drives 35 / 281)")
    print(f"SELF-TEST: {'PASS' if not fails else 'FAIL (' + str(len(fails)) + ')'}")
    return 0 if not fails else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--card")
    for a in ("gate-35", "gate-281", "dry-35", "dry-281", "w-281", "w-281-soft"):
        ap.add_argument(f"--{a}")
    ap.add_argument("--json")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--b85", default=str(B85_RUNS))
    args = ap.parse_args()
    if args.self_test:
        return self_test(Path(args.b85))
    if not args.card:
        print("REFUSED: --card is required")
        return 2
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
