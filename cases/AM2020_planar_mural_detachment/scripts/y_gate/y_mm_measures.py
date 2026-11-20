#!/usr/bin/env python3
"""The MM_LT adapter: scripts/s262_wideclot_compare.py's field instruments on a returned MM_LT case dir -> the JSON that `y_mm_gates.py --lt CASE --lt-measures JSON --card CARD` reads
(design research/designs/2026-11-09-case-y-mm-clot.md L138-142; docket research/investigations/20261110-2302-20261110-mm-gate-g3/, 05-case-engineer-1.md).
OFFLINE ONLY (never on Colab). STANDARD LIBRARY ONLY (s262 is stdlib).

    y_mm_measures.py CASE [--out JSON] [--window-s S] [--card CARD]     writes the measures, prints one line per lt_verdict key: its value and its instrument, or NOT_MEASURED and why
    y_mm_measures.py --self-test                          s262's synthetic soft-child fixtures on this adapter (a moving, a stalled, a contacting and a cut clot; a clot-free case), the rebuilt-flux reader on a 2-cell mesh

THE MAP (lt_verdict key <- s262 instrument; the window is the design's final 2 t_tr = 11.62 ms, not B86's 37 ms; the geometry is s262's PINNED YS794: the node at the origin, D0 58.333 um, +-41.5 deg,
eps 3e-6 m, h 7.5e-7 m, all checked against the case's constant/yGate.json and phaseClotProperties, else refused). Y_MCA (design 2026-11-12 section 5 item 3): any other
yGate.json is read by mca_geometry (apex tip and circle, axes, outlets, cell count from the dictionary it names) or refused; --card's ymca_pending.outlet_rule_d0 drops every
frame from the first whose clot is that close to a daughter outlet; WHOLE / SQUEEZE inputs (ymca_measures) and contact_layer_median (logged) are added
    q_series            read_dat inletFlux (the t = 0 row and the step-1 row included)           closure_step1   y_mm_gates.step1_closure of inletFlux / outletFlux1 / outletFlux2
    t_end               the last time dir holding thetaC + thetaH (or q); no_contact = True only when frames with clot content exist and none touched the apex (design L87: class 5)     speed           s262.speed(frame_obs centroids in the final window): (|V|, SE, |V| + 2 SE) m/s
    t_contact           the first s262.frame_obs frame with front <= eps + h                      pieces          s262.pieces(...)["pieces"] at the last frame with content
    stall_before_contact  s262.travel(...)["stall"] is not None (20 ms at < 0.05 v_bar)           rw_before_stall s262.soft_frame(...)["drag"]["Rw"], mean over the frames up to the stall's end
    lambda_sealed       mean of the logged lambdaClot over the SEALED rows (Q/Q0 <= 0.05) of the final 2 t_tr   q_rebuild_pred  sum(U_owner . Sf) over the inlet patch of 0/U (what the rebuilt phi gives; = the gate's t = 0 row to 17 digits)
THE SIX FIELD PROBES (docket 08; each reads the solver's written fields or log, each is NOT_MEASURED with a reason when its evidence is absent, never a default; PROBES below quotes the design line):
    core_median_dlam_sealed  max over the SEALED be frames of the median over core cells of (lambda1 - 1), lambda1 = sqrt(max eig be)       distal_strain  mean over the sealed be frames of the final window of 1 - sqrt(min eig be), content-weighted over the distal layer
    J_min                    min over all be frames and body cells of sqrt(det be)                                                           core_rupt_cells_while_sealed  max over the sealed frames of the core cells the solver flags `ruptured` > 0.5 (it ruptures a cell in the step that reaches lambda_c 1.55)
    clot_speed_max           max over all Vs frames of |Vs| over body cells                                                                  max_dg  max of the logged `maxDg=` (PHASE_CLOT_DAMAGE_DRIVER, the solver's gMax(Dg)) over the whole log
    "sealed" = a be frame whose time has Q/Q0 <= 0.05 (PINS clog_q) at the latest inletFlux row at or before it; Q0 comes from --card (drive.Q0_m3_s); without it the three sealed keys are NOT_MEASURED.
    core / body = s262's: body theta/phi0 >= 0.5, core = more than 2 epsilonC from that contour (core_flags). The solver's `shell` label is not used: the design's case has coreShell no (L39), so every cell is labelled shell.
A frame with no clot content (s262.frame_obs raises Refused) is skipped and counted; a case with no frame holding content measures NOTHING frame-based (the clot-free MM_GATE stand-in).
"""
from __future__ import annotations

import argparse
import atexit
import json
import math
import re
import shutil
import statistics
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "scripts"))
import s262_wideclot_compare as S  # noqa: E402
import y_mm_gates as G  # noqa: E402

PROBE_KEYS = ("core_median_dlam_sealed", "distal_strain", "J_min", "core_rupt_cells_while_sealed", "clot_speed_max", "max_dg")
# (S33 / OI-123: the rupture stretch is read from the CASE's networkCriticalStretch, not pinned: a clot child may carry its own, and the count `core_lam1_cells` is against that value)
GEOMETRY = {"geometry": {"D0_m": S.PINNED["D0_m"], "tip_m": [S.PINNED["tip_D0"] * S.PINNED["D0_m"], 0.0],
                         "mouth_normals": [list(S.PINNED["normal"]), [S.PINNED["normal"][0], -S.PINNED["normal"][1]]], "eps_m": S.PINNED["eps_m"], "h_m": S.PINNED["h_m"]}}


class Refused(ValueError):
    pass


CONTACT_LAYER_D0 = 0.05             # design 2026-11-12 section 4 [RT04 C2]: "body cells within 0.05 D0 of the apex circle"; logged, never judged


def check_eps(root: Path) -> None:
    if not (root / "constant" / "phaseClotProperties").is_file():
        raise Refused(f"{root}: no constant/phaseClotProperties (a stock-solver child carries no clot to measure)")
    pp = (root / "constant" / "phaseClotProperties").read_text(errors="replace")
    m = re.search(r"^\s*epsilonC\s+\[[^\]]*\]\s+(\S+?);", pp, re.M)
    if not m or not math.isclose(float(m.group(1)), S.PINNED["eps_m"], rel_tol=1e-9):
        raise Refused(f"{root}: epsilonC {m.group(1) if m else None} is not the pinned {S.PINNED['eps_m']}")


def check_geometry(root: Path) -> dict:
    """-> the geometry the instruments read, else Refused. y_mm: the s262 geometry the instruments are pinned to (the node at the origin, D0, the 41.5 degree daughters),
    returned as GEOMETRY itself (nothing about MM_LT's scoring changes). Any other yGate.json is scored only as y_mca (mca_geometry: its own apex, axes, outlets and cell
    count). epsilonC 3e-6 in both."""
    yg = root / "constant" / "yGate.json"
    if not yg.is_file():
        raise Refused(f"{root}: no constant/yGate.json to check the geometry against")
    j = json.loads(yg.read_text())
    g = j.get("geometry_sim") or {}
    ax = g.get("axes_deg") or {}
    if math.isclose(g.get("D0_m", math.nan), S.PINNED["D0_m"], rel_tol=1e-9) and g.get("node_m") == [0.0, 0.0] and ax.get("d1") == 41.5 and ax.get("d2") == -41.5:
        geo = {"series": "y_mm", "card": GEOMETRY, "apex": None, "outlets": None, "n_cells": None}
    else:
        geo = mca_geometry(root, j)
    check_eps(root)
    return geo


def mca_geometry(root: Path, j: dict) -> dict:
    """design 2026-11-12 section 5 item 3: a y_mca case's apex tip and circle, daughter axes, outlet mid-points and cell count, read off the blockMeshDict its yGate.json names
    (path relative to the main case, runs/<child>/../..; sha256 as yGate.json states; y_mca_mesh.shape_gate passes) and cross-checked against yGate.json (axes to
    y_mca_mesh.ANGLE_TOL_DEG, counts.nCells exactly, plug tip_D0 to 1e-9 D0 when the child has a plug), else Refused. No mirror symmetry is assumed: each daughter's axis
    and outlet are its own. The contact threshold keeps s262's eps + h (h 7.5e-7 m, the y_mm value: both meshes carry 100 cells across D0)."""
    import hashlib
    import y_mca_mesh as MC
    g, mesh, D0 = j.get("geometry_sim") or {}, j.get("mesh") or {}, S.PINNED["D0_m"]
    ax = g.get("axes_deg") or {}
    if not (math.isclose(g.get("D0_m", math.nan), D0, rel_tol=1e-9) and g.get("node_m") == [0.0, 0.0] and ax.get("parent") == 0.0):
        raise Refused(f"{root}: yGate.json geometry_sim is neither the pinned YS794 nor a y_mca Y (D0 {D0}, node (0, 0), parent axis 0): {g.get('D0_m')}, {g.get('node_m')}, {ax}")
    wd = (g.get("d1_over_D0"), g.get("d2_over_D0"))                              # Y_MCU (design 2026-11-12-case-y-mcu section 5 item 4): the series' widths; absent = y_mca as before
    series = "y_mca" if wd == (None, None) else next((s for s, w in MC.WIDTHS_D0.items() if (w[1], w[2]) == wd), None)
    if series is None:
        raise Refused(f"{root}: yGate.json geometry_sim widths (d1, d2) {wd} D0 are no series' in y_mca_mesh.WIDTHS_D0 {MC.WIDTHS_D0}")
    p = root.parents[1] / str(mesh.get("blockMeshDict"))
    if not p.is_file():
        raise Refused(f"{root}: yGate.json mesh.blockMeshDict {mesh.get('blockMeshDict')!r} is not a file under {root.parents[1]}")
    raw = p.read_bytes()
    if hashlib.sha256(raw).hexdigest() != mesh.get("blockMeshDict_sha256"):
        raise Refused(f"{root}: {p.name} does not hash to yGate.json's blockMeshDict_sha256")
    text = raw.decode()
    try:
        sg = MC.shape_gate(text, widths=MC.WIDTHS_D0[series])                       # the series' shape (42.9 / -52.5 deg, its widths, node on the axis), else ValueError
        f = MC.M._facts(text)
        v, b = f["v"], f["b"]
        dau = {d: MC._daughter(v, b, d) for d in (1, 2)}
    except (ValueError, KeyError) as e:
        raise Refused(f"{root}: {p.name} is not the {series} Y: {e}")
    for d, k in ((1, "d1"), (2, "d2")):
        if not abs(ax.get(k, math.nan) - sg[d]["deflection_deg"]) <= MC.ANGLE_TOL_DEG:
            raise Refused(f"{root}: yGate.json axes_deg.{k} {ax.get(k)!r} is not the dictionary's {sg[d]['deflection_deg']:.4f} deg")
    n = sum(i * jj * kk for _ln, i, jj, kk in b.values())
    if (mesh.get("counts") or {}).get("nCells") != n:
        raise Refused(f"{root}: yGate.json counts.nCells {(mesh.get('counts') or {}).get('nCells')!r} is not the dictionary's {n}")
    if not re.search(r"^\s*convertToMeters\s+1\s*;", text, re.M):
        raise Refused(f"{root}: {p.name} is not in metres (convertToMeters 1)")
    ids = {nm: i for i, (_ln, nm, _x, _y, z) in v.items() if z == 0.0}
    m = re.search(rf"polyLine\s+{ids.get('N2')}\s+{ids.get('N1')}\s*\(", text)
    if not m:
        raise Refused(f"{root}: {p.name} has no apex polyLine N2 -> N1")
    k, depth = m.end(), 1
    while depth:
        depth += {"(": 1, ")": -1}.get(text[k], 0)
        k += 1
    pts = [(float(a), float(c)) for a, c, z in re.findall(r"\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)", text[m.end():k - 1]) if float(z) == 0.0]
    (ax_, ay), (bx, by), (cx_, cy_) = pts[0], pts[len(pts) // 2], pts[-1]       # the circle through the first, middle and last apex points; every point must lie on it
    dd = 2.0 * (ax_ * (by - cy_) + bx * (cy_ - ay) + cx_ * (ay - by))
    cx = ((ax_ ** 2 + ay ** 2) * (by - cy_) + (bx ** 2 + by ** 2) * (cy_ - ay) + (cx_ ** 2 + cy_ ** 2) * (ay - by)) / dd
    cy = ((ax_ ** 2 + ay ** 2) * (cx_ - bx) + (bx ** 2 + by ** 2) * (ax_ - cx_) + (cx_ ** 2 + cy_ ** 2) * (bx - ax_)) / dd
    r = math.hypot(ax_ - cx, ay - cy)
    if max(abs(math.hypot(x - cx, y - cy) - r) for x, y in pts) > 1e-9 * D0:
        raise Refused(f"{root}: the apex polyLine is not a circular arc")
    tip = min(pts)                                                                   # y_plug.dict_anchors' tip: the apex point of least x (its y is the eccentric apex's)
    want = ((j.get("plug") or {}).get("resolved_D0") or {}).get("tip_D0") if j.get("plug") else tip[0] / D0
    if not (isinstance(want, (int, float)) and abs(want - tip[0] / D0) <= 1e-9):
        raise Refused(f"{root}: yGate.json plug tip_D0 {want!r} is not the dictionary's apex tip {tip[0] / D0:.10f} D0")
    outlets = []
    for d in (1, 2):
        o_, i_ = (v[x] for x in MC.M.OUTLET_VERTS[d][:2])                            # Oo, Oi: the outlet edge on z = 0
        outlets.append(((0.5 * (o_[2] + i_[2]), 0.5 * (o_[3] + i_[3])), dau[d]["axis"]))
    card = {"geometry": {"D0_m": D0, "tip_m": [tip[0], tip[1]], "mouth_normals": [list(dau[1]["axis"]), list(dau[2]["axis"])], "eps_m": S.PINNED["eps_m"], "h_m": S.PINNED["h_m"]}}
    out = {"series": series, "card": card, "apex": (cx, cy, r), "outlets": outlets, "n_cells": n}
    try:
        out["plug_geometry"] = plug_geometry(root, p.name, text, f, dau)
    except (Refused, KeyError, ValueError) as e:        # a geometry this line cannot read leaves plug_speed_ratio NOT_MEASURED; it must not stop the case being scored
        out["plug_geometry"] = {"why": f"{type(e).__name__}: {e}"}
    if series == "y_mcu":
        out.update(mcu_geometry(root, p.name, text, f, dau, (cx, cy, r)))
    return out


def mcu_geometry(root: Path, name: str, text: str, f: dict, dau: dict, apex: tuple) -> dict:
    """design 2026-11-12-case-y-mcu section 4 (the three new measures), off the dictionary: tip_bisector = the apex circle's point on the bisector of the two daughter axes
    (Amendment 1.2's tip, (0.56982, -0.15659) D0; the Y_MCA tip_m, the circle's least-x point, is kept for the front, contact and reach); straight = the z = 0 quads of
    daughter 1's straight outlet blocks (y_mca_mesh.DAUGHTER_BLOCKS[1]), each of their edges straight (no arc / polyLine on it), else Refused"""
    import y_mca_mesh as MC
    cx, cy, r = apex
    ux, uy = dau[1]["axis"][0] + dau[2]["axis"][0], dau[1]["axis"][1] + dau[2]["axis"][1]
    k = math.hypot(ux, uy)
    return {"tip_bisector": (cx - r * ux / k, cy - r * uy / k), "straight": straight_quads(root, name, text, f, 1)}


def straight_quads(root: Path, name: str, text: str, f: dict, d: int) -> list:
    """the z = 0 quads of daughter d's straight outlet blocks (y_mca_mesh.DAUGHTER_BLOCKS[d]), each of their edges straight (no arc / polyLine on it), else Refused"""
    import y_mca_mesh as MC
    curved = {frozenset(map(int, e)) for e in re.findall(r"(?m)^\s*(?:arc|polyLine|spline|BSpline)\s+(\d+)\s+(\d+)\b", re.sub(r"//[^\n]*", "", text))}
    quads = []
    for blk in MC.DAUGHTER_BLOCKS[d]:
        ids = [int(x) for x in re.match(r"\s*hex\s*\(([\d\s]+)\)", f["lines"][f["b"][blk][0]]).group(1).split()][:4]
        if any(f["v"][i][4] != 0.0 for i in ids) or any(frozenset((ids[j], ids[(j + 1) % 4])) in curved for j in range(4)):
            raise Refused(f"{root}: {name} block {blk} is not a straight z = 0 quad (a curved edge or a z != 0 vertex among {ids})")
        quads.append([(f["v"][i][2], f["v"][i][3]) for i in ids])
    return quads


def plug_geometry(root: Path, name: str, text: str, f: dict, dau: dict) -> dict:
    """S33 (case design 2026-11-18 section 4 item 4; S31 section 7): per daughter d, what `plug_speed_ratio` needs off the dictionary: the straight outlet quads, the axis (unit),
    the outlet's width (the Oo-Oi edge on z = 0, y_mm_mesh.OUTLET_VERTS) and the mesh depth (the z extent of the vertices). -> {d: {quads, axis, width_m, depth_m}}; Refused where a block is not straight"""
    import y_mca_mesh as MC
    zs = [vv[4] for vv in f["v"].values()]
    depth = max(zs) - min(zs)
    if not depth > 0:
        raise Refused(f"{root}: {name} has no z extent (depth {depth})")
    out = {}
    for d in (1, 2):
        o_, i_ = (f["v"][x] for x in MC.M.OUTLET_VERTS[d][:2])
        out[d] = {"quads": straight_quads(root, name, text, f, d), "axis": tuple(dau[d]["axis"]), "width_m": math.hypot(o_[2] - i_[2], o_[3] - i_[3]), "depth_m": depth}
    return out


def in_quads(p, quads: list) -> bool:
    """p inside (or on) any of the convex quads"""
    for q in quads:
        s = [(q[(j + 1) % 4][0] - q[j][0]) * (p[1] - q[j][1]) - (q[(j + 1) % 4][1] - q[j][1]) * (p[0] - q[j][0]) for j in range(4)]
        if all(x >= 0.0 for x in s) or all(x <= 0.0 for x in s):
            return True
    return False


def rebuild_flux(root: Path):
    """sum(U_owner . Sf) over the inlet patch of 0/U: the flux the solver's rebuilt phi gives there at time 0 (zeroGradient inlet: U_b = the owner cell's U). Sf from the face's diagonals (planar quads).
    -> (value, None) or (None, why): an inlet that is not zeroGradient, a binary polyMesh or a missing file measures nothing."""
    pm = root / "constant" / "polyMesh"
    try:
        bd = (pm / "boundary").read_text(errors="replace")
        m = re.search(r"\binlet\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);", bd)
        ut = (root / "0" / "U").read_text(errors="replace")
        ib = re.search(r"\binlet\s*\{([^}]*)\}", ut[ut.find("boundaryField"):])
        if not m or not ib or not re.search(r"\btype\s+zeroGradient;", ib.group(1)):
            return None, "the inlet patch or its zeroGradient U condition is not found"
        if any(re.search(r"format\s+binary", (pm / f).read_text(errors="replace")[:600]) for f in ("faces", "points")):
            return None, "polyMesh is binary"
        nf, sf = int(m.group(1)), int(m.group(2))
        own = S.read_label_list(pm / "owner")
        faces = re.findall(r"^4\((\d+) (\d+) (\d+) (\d+)\)", (pm / "faces").read_text(errors="replace"), re.M)
        pts = [tuple(map(float, p.split())) for p in re.findall(r"^\(([^()\n]+)\)$", (pm / "points").read_text(errors="replace"), re.M)]
        U = S._read_tuples(root / "0" / "U", "vector", max(own) + 1)
    except (OSError, ValueError, S.Refused) as e:
        return None, f"{type(e).__name__}: {e}"
    q = 0.0
    for f in range(sf, sf + nf):
        a, b, c, d = (pts[int(i)] for i in faces[f])
        u, v = [c[k] - a[k] for k in range(3)], [d[k] - b[k] for k in range(3)]
        n = (0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]), 0.5 * (u[0] * v[1] - u[1] * v[0]))
        q += sum(U[own[f]][k] * n[k] for k in range(3))
    return q, None


# ---- the six field probes (design 2026-11-09-case-y-mm-clot.md section 4 "A FAILING run looks like", L78-L83; docket 08) -------------------------------------------------------------
PROBES = {   # key: (design line, the definition read, the reading the design leaves open)
    "core_median_dlam_sealed": ("L78 'sealed core-median lambda1 - 1 > 0.19 at dp <= P*'", "median over the core cells of (sqrt(max eig be) - 1), per be frame; sealed = Q/Q0 <= clog_q",
                                "the key is the MAX of the per-frame medians over the sealed frames: one sealed frame above 0.19 fails"),
    "distal_strain": ("L79 'distal strain < 5% or > 40%' (L74 'distal-face strain 22.3%'; physics 07 L49: nominal strain = 1 - lambda_axial)", "1 - sqrt(min eig be), content-weighted over the body cells within 2 epsilonC of the downstream extreme (x) of the body",
                      "design names no instrument: the layer is s262's own skin width (2 epsilonC); the key is the MEAN over the sealed frames of the final window (a two-sided band needs a loaded steady value, not a worst frame)"),
    "J_min": ("L80 'J <= 0.76'", "sqrt(det be) per body cell (the solver's own J, .C L9018-L9035: J = sqrt(det be)); minimum over all be frames and body cells", "not gated on sealed: L80 has no 'while sealed'"),
    "core_rupt_cells_while_sealed": ("L81 'core network rupture (lambda1 >= lambda_c in core cells) while sealed'", "count of core cells with the solver's `ruptured` > 0.5 (s262 RUPT_LINE); the key is the max over the sealed frames; no `ruptured` written = NOT_MEASURED",
                                     "the solver ruptures a cell inside the step that reaches lambda_c (.C L4203: maxIntactStretch 'is below lambda_c by construction'), so a written lambda1 >= 1.55 cannot occur: on W_281_SOFT core lambda1 saturates at 1.5499 while 1510 core cells are flagged (docket 09, defect 1). The written-be count (core_lam1_cells) and core_lam1_max are logged beside it. A flag set before sealing counts: the core is not intact while sealed"),
    "clot_speed_max": ("L83 'a clot speed > 2 v_bar'", "max over all Vs frames of |Vs| over the body cells", "design says 'a clot speed': the fastest body cell is the conservative reading (a mean can hide a runaway cell); the content-weighted mean is logged beside it"),
    "max_dg": ("L82 'any maxDg > 0.3 is flagged ell-limited (mesh)'", "the largest `maxDg=` on a PHASE_CLOT_DAMAGE_DRIVER line (the solver's gMax(Dg_), .C L9219) over the whole log", "the written Dg field max over the frames is logged as a lower-bound cross-check, not used"),
}


def det3(b) -> float:
    xx, xy, xz, yy, yz, zz = b
    return xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)


def eig_min(b) -> float:
    """smallest eigenvalue of a symmetric tensor (xx xy xz yy yz zz) via s262's _eig_max on s I - b (eigenvalues s - lambda_i >= 0 for a positive tensor)"""
    t = b[0] + b[3] + b[5]
    return t - S._eig_max((t - b[0], -b[1], -b[2], t - b[3], -b[4], t - b[5]))


def be_probe(c: "S.Case", nm: str, th: list, lam_c: float = None, apex=None) -> dict:
    """one written `be` frame -> its core / J / distal numbers (None where the frame holds no body); apex (cx, cy, r) adds the contact layer: the median of lambda1 - 1 over
    the body cells within CONTACT_LAYER_D0 of the apex circle (logged)"""
    if apex is not None:
        out = be_probe(c, nm, th, lam_c)
        cx, cy, r = apex
        lay = [i for i, x in enumerate(th) if x / c.phi0 >= S.BODY_LINE and abs(math.hypot(c.C[i][0] - cx, c.C[i][1] - cy) - r) <= CONTACT_LAYER_D0 * S.PINNED["D0_m"]]
        be = S._read_tuples(c.root / nm / "be", "symmTensor", c.n) if lay else []
        out["contact_layer_cells"] = len(lay)
        out["contact_layer_median"] = statistics.median(math.sqrt(S._eig_max(be[i])) - 1.0 for i in lay) if lay and all(math.isfinite(x) for i in lay for x in be[i]) else (math.nan if lay else None)
        return out
    eps = S.PINNED["eps_m"]
    tp = [x / c.phi0 for x in th]
    core = S.core_flags(c.C, tp, eps)                                          # {body cell: is core}
    out = {"t": float(nm), "body_cells": len(core), "core_cells": 0, "core_median_dlam": None, "core_rupt_cells": None, "core_lam1_max": None, "core_lam1_cells": None, "J_min": None, "distal_strain": None, "distal_cells": 0}
    if not core:
        return out
    be = S._read_tuples(c.root / nm / "be", "symmTensor", c.n)
    if not all(math.isfinite(x) for i in core for x in be[i]):                 # a NaN must reach lt_verdict as NaN (it FAILS there); min/max/median would drop or misplace it
        return {**out, **{k: math.nan for k in ("core_median_dlam", "core_lam1_max", "J_min", "distal_strain")}}
    lam = {i: math.sqrt(S._eig_max(be[i])) for i in core}                      # s262.lambda1_obs's lambda1, per cell
    cl = [lam[i] for i in core if core[i]]
    out["core_cells"] = len(cl)
    if cl:
        out["core_median_dlam"] = statistics.median(cl) - 1.0
        out["core_lam1_max"] = max(cl)                                          # logged: W_281_SOFT's core lambda1 saturates at 1.5499 < lambda_c 1.55 while the solver flags 1510 core cells (docket 08)
        rp = c.root / nm / "ruptured"
        if rp.is_file():                                                        # the solver's own rupture record (docket 09 defect 1): the count the design's clause needs
            ru = S.read_scalar(rp, c.n)
            out["core_rupt_cells"] = sum(1 for i in core if core[i] and not ru[i] <= S.RUPT_LINE)   # `not <=`: a NaN flag counts
        out["core_lam1_cells"] = sum(1 for v in cl if v >= lam_c) if lam_c is not None else None
    out["J_min"] = min(math.sqrt(max(det3(be[i]), 0.0)) for i in core)         # the solver floors J at 1e-3 only to keep log finite; a floor-level J fails the 0.76 line anyway
    xmax = max(c.C[i][0] for i in core)
    lay = [i for i in core if c.C[i][0] >= xmax - S.CORE_EPS * eps]
    w = [th[i] * c.V[i] for i in lay]
    out["distal_cells"] = len(lay)
    if sum(w) > 0:
        out["distal_strain"] = sum(wi * (1.0 - math.sqrt(max(eig_min(be[i]), 0.0))) for wi, i in zip(w, lay)) / sum(w)
    return out


def vs_probe(c: "S.Case", nm: str, th: list) -> dict:
    """one written frame holding Vs -> the largest and the content-weighted mean |Vs| over its body cells"""
    body = [i for i, x in enumerate(th) if x / c.phi0 >= S.BODY_LINE]
    if not body:
        return {"t": float(nm), "vs_max": None, "vs_mean": None}
    vs = S._read_tuples(c.root / nm / "Vs", "vector", c.n)
    sp = {i: math.sqrt(sum(x * x for x in vs[i])) for i in body}
    if not all(math.isfinite(x) for x in sp.values()):
        return {"t": float(nm), "vs_max": math.nan, "vs_mean": math.nan}
    w = sum(th[i] * c.V[i] for i in body)
    return {"t": float(nm), "vs_max": max(sp.values()), "vs_mean": sum(th[i] * c.V[i] * sp[i] for i in body) / w}


def log_max_dg(log_path: Path, t_max: float = None):
    """(largest maxDg= on a PHASE_CLOT_DAMAGE_DRIVER line, number of such lines); streamed (the log is large); t_max (the outlet rule's cut) drops later lines"""
    best, n = None, 0
    with open(log_path, "rb") as f:
        for line in f:
            if line.startswith(b"PHASE_CLOT_DAMAGE_DRIVER "):
                if t_max is not None:
                    mt = re.search(rb"\btime=(\S+)", line)
                    tt = S._num(mt.group(1).decode()) if mt else None
                    if tt is None or tt > t_max + 1e-12:
                        continue
                m = re.search(rb"\bmaxDg=(\S+)", line)
                v = S._num(m.group(1).decode()) if m else None
                if v is not None:
                    n += 1
                    best = v if best is None else agg(max, (best, v))
    return best, n


def log_series(log_path: Path, prefix: bytes, key: str) -> list:
    """[(time, value)] of `key=` on the log lines starting with prefix (their own time=); streamed"""
    out = []
    with open(log_path, "rb") as f:
        for line in f:
            if line.startswith(prefix):
                t, v = (re.search(rb"\b" + k + rb"=(\S+)", line) for k in (b"time", key.encode()))
                if t and v:
                    out.append((S._num(t.group(1).decode()), S._num(v.group(1).decode())))
    return [(t, v) for t, v in out if t is not None]


def agg(fn, xs):
    """fn(xs), or NaN when any x is not finite (built-in min/max keep or drop a NaN depending on its position)"""
    xs = list(xs)
    return math.nan if any(not math.isfinite(x) for x in xs) else fn(xs)


def q_over_q0(q_series: list, q0: float, t: float):
    """|Q| / |Q0| at the latest inletFlux row at or before t; None before the first row"""
    r = None
    for tt, v in q_series:
        if tt > t + 1e-12:
            break
        r = v
    return None if r is None else abs(r) / abs(q0)


def field_probes(root: Path, c: "S.Case", held: list, q_series: list, q0, window_s: float, sealed_line: float = None, apex=None, t_max: float = None, tip_x: float = None) -> tuple:
    """-> (values, why, detail) for PROBE_KEYS (+ contact_layer_median, logged, when the geometry has an apex circle: y_mca). tip_x (y_mcu, design 2026-11-12-case-y-mcu
    section 4 L88): the core median and the distal band judge only the sealed be frames whose content centroid (theta V) lies upstream of x = tip_x"""
    v, why, det = {}, {}, {}
    pp = (root / "constant" / "phaseClotProperties").read_text(errors="replace")
    mc = re.search(r"^\s*networkCriticalStretch\s+(\S+?);", pp, re.M)
    lam_c = float(mc.group(1)) if mc else None
    line = G.PINS["clog_q"] if sealed_line is None else sealed_line               # sealed_line is for a demonstration on a real run that never sealed; the scoring path never passes it
    bef = [(t, nm, th) for t, nm, th in held if (root / nm / "be").is_file()]
    pf = [be_probe(c, nm, th, lam_c, apex) for t, nm, th in bef]
    for (_t, _nm, th), f in zip(bef, pf):
        r = q_over_q0(q_series, q0, f["t"]) if q0 else None
        f["q_over_q0"], f["sealed"] = r, r is not None and r <= line
        if tip_x is not None:
            w = sum(a * v for a, v in zip(th, c.V))
            f["centroid_x"] = sum(a * v * p[0] for a, v, p in zip(th, c.V, c.C)) / w if w > 0 else None
            f["upstream"] = f["centroid_x"] is not None and f["centroid_x"] < tip_x
    det["be_frames"] = [{k: f[k] for k in ("t", "q_over_q0", "sealed", "core_cells", "core_median_dlam", "core_rupt_cells", "core_lam1_max", "core_lam1_cells", "J_min", "distal_strain")
                         + (("contact_layer_median", "contact_layer_cells") if apex else ()) + (("centroid_x", "upstream") if tip_x is not None else ())} for f in pf]
    ok = [f for f in pf if f["body_cells"]]
    if not ok:
        for k in ("core_median_dlam_sealed", "distal_strain", "J_min", "core_rupt_cells_while_sealed") + (("contact_layer_median",) if apex else ()):
            v[k], why[k] = None, "no written frame holds `be` over a clot body" + (f" ({len(bef)} be frames, none with body cells)" if bef else "")
    else:
        v["J_min"] = agg(min, (f["J_min"] for f in ok))
        sealed = [f for f in ok if f["sealed"]]
        gone = "no Q0 (give --card: drive.Q0_m3_s), so no frame can be called sealed" if not q0 else f"no be frame with Q/Q0 <= {line:g} ({len(ok)} be frames; the vessel was not sealed at a full write)"
        scoped = [f for f in sealed if f.get("upstream", True)]
        if sealed and not scoped:
            gone = f"{len(sealed)} sealed be frames, each with its content centroid downstream of the tip x {tip_x:.6g} m (y_mcu: not the state the sealed lines were priced for)"
        cm = [f["core_median_dlam"] for f in scoped if f["core_median_dlam"] is not None]
        v["core_median_dlam_sealed"] = agg(max, cm) if cm else None
        if not cm:
            why["core_median_dlam_sealed"] = gone if not scoped else "sealed frames hold no core cell (the clot is thinner than 4 epsilonC)"
        if lam_c is None:
            v["core_rupt_cells_while_sealed"], why["core_rupt_cells_while_sealed"] = None, "no networkCriticalStretch in constant/phaseClotProperties"
        else:
            rc = [f["core_rupt_cells"] for f in sealed if f["core_rupt_cells"] is not None]
            v["core_rupt_cells_while_sealed"] = agg(max, rc) if rc else None
            if not rc:
                why["core_rupt_cells_while_sealed"] = gone if not sealed else "sealed frames hold no core cell"
        t_last = ok[-1]["t"]
        ds = [f["distal_strain"] for f in scoped if f["distal_strain"] is not None and f["t"] >= t_last - window_s - 1e-12]
        v["distal_strain"] = statistics.fmean(ds) if ds else None
        if not ds:
            why["distal_strain"] = gone if not scoped else f"no sealed be frame with a distal layer in the final {window_s:.4g} s"
        if apex:                                                                # logged only (design 2026-11-12 [RT04 C2]): the max over the sealed frames, as the core key
            cl = [f["contact_layer_median"] for f in sealed if f["contact_layer_median"] is not None]
            v["contact_layer_median"] = agg(max, cl) if cl else None
            if not cl:
                why["contact_layer_median"] = gone if not sealed else "sealed frames hold no body cell within 0.05 D0 of the apex circle"
    vf = []
    for t, nm, th in held:
        if (root / nm / "Vs").is_file():
            r = vs_probe(c, nm, th)
            if r["vs_max"] is not None:
                vf.append(r)
    v["clot_speed_max"] = agg(max, (r["vs_max"] for r in vf)) if vf else None
    if not vf:
        why["clot_speed_max"] = "no written frame holds Vs over a clot body"
    else:
        det["vs_mean_max"] = max(r["vs_mean"] for r in vf)
        det["vs_frames"] = len(vf)
    lp = root / "log.phaseClotAxisymmetricFluid"
    v["max_dg"], n_dg = log_max_dg(lp, t_max)
    if v["max_dg"] is None:
        why["max_dg"] = "no PHASE_CLOT_DAMAGE_DRIVER line with a numeric maxDg= in the log"
    det["dg_log_lines"] = n_dg
    dgf = [max(S.read_scalar(root / nm / "Dg", c.n)) for t, nm, th in held if (root / nm / "Dg").is_file()]
    det["dg_field_max"] = max(dgf) if dgf else None
    det["lambda_c"] = lam_c
    return v, why, det


def measures(root: Path, window_s: float = None, q0: float = None, sealed_line: float = None, outlet_d0: float = None, geo: dict = None) -> tuple:
    """-> (m, why): m is the --lt-measures dict (every lt_verdict key, null where unmeasured), why = {key: reason} for each null. q0: the card's drive.Q0_m3_s (the three 'sealed' probes need it).
    outlet_d0: the y_mca card's ymca_pending.outlet_rule_d0 (a y_mca case needs it; a y_mm case refuses it). geo: check_geometry(root) unless given (the self-test passes a
    y_mca geometry with its synthetic grid's cell count)."""
    root = Path(root)
    geo = check_geometry(root) if geo is None else geo
    if (geo["series"] != "y_mm") != (outlet_d0 is not None):                   # y_mca and y_mcu carry the outlet rule
        raise Refused(f"{root}: a {geo['series']} case " + ("is scored with its card's ymca_pending.outlet_rule_d0 (give --card)" if outlet_d0 is None else "has no outlet rule (a y_mca card on it)"))
    window_s = G.PINS["clog_hold_t_tr"] * G.PINS["t_tr_sim_s"] if window_s is None else window_s
    vbar = G.PINS["v_bar_sim_m_s"]
    c = S.Case(root)
    if c.phi0 is None:
        raise Refused(f"{root}: no skeletonVolumeFraction in constant/phaseClotProperties")
    if geo["n_cells"] is not None and c.n != geo["n_cells"]:
        raise Refused(f"{root}: the case's mesh holds {c.n} cells, its yGate.json {geo['n_cells']}")
    m, why, frames, skipped, held = {}, {}, [], 0, []
    for t, nm in c.times:
        th = c.theta(nm)
        if th is None:
            continue
        held.append((t, nm, th))
        try:
            frames.append((frame_with(c, nm, th, geo)))
        except S.Refused:
            skipped += 1
    cut = None
    if outlet_d0 is not None:                                                  # design 2026-11-12 section 4: only frames whose clot front is more than outlet_d0 short of a daughter outlet
        hit = next((f["t"] for f in frames if any(g is not None and not -g > outlet_d0 for g in f["reach_D0"])), None)
        kept = [h for h in held if hit is None or h[0] < hit - 1e-12]
        cut = None if hit is None else (kept[-1][0] if kept else 0.0)
        m["outlet_rule"] = {"d0": outlet_d0, "t_reached": hit, "t_cut": cut, "scored_frames": len(kept), "excluded_frames": len(held) - len(kept),
                            "note": "outlet reached: later frames, Q rows and log lines are not scored" if hit is not None else "no frame reached the outlet line"}
        held, frames = kept, [f for f in frames if hit is None or f["t"] < hit - 1e-12]
    m["q_series"] = [[t, v] for t, v in G.read_dat(root, "inletFlux", "orientedSum(phi)") if cut is None or t <= cut + 1e-12]
    try:
        m["closure_step1"] = G.step1_closure(*(G.read_dat(root, G.FLUX_NAMES[k], "orientedSum(phi)") for k in ("q_in", "q_d1", "q_d2")))
    except (FileNotFoundError, ValueError) as e:
        m["closure_step1"] = None
        why["closure_step1"] = str(e)
    if m["closure_step1"] is None:
        why.setdefault("closure_step1", "no row after t = 0 shared by the three flux tables, or Q_in = 0")
    m["q_rebuild_pred"], w = rebuild_flux(root)
    if w:
        why["q_rebuild_pred"] = w
    m["t_end"] = held[-1][0] if held else None
    if not held:
        why["t_end"] = "no time directory holds thetaC + thetaH (or q)"
    none_why = f"no frame with clot content ({skipped} of {len(held)} frames hold none)" if held else "no frame holds theta"
    if frames:
        t_c = next((f["t"] for f in frames if f["contact"]), None)
        m["t_contact"] = t_c
        m["no_contact"] = t_c is None                                          # a MEASURED no contact (design L87, class 5): frames with clot content exist and none touched the apex
        win = [f for f in frames if f["t"] >= frames[-1]["t"] - window_s - 1e-12]
        sp = S.speed(win)
        m["speed"] = list(sp) if sp else None
        if sp is None:
            why["speed"] = f"{len(win)} frames in the final {window_s:.4g} s (s262.speed needs 3)"
        last = frames[-1]["t"]
        th_last = next(th for t, nm, th in held if t == last)
        try:
            m["pieces"] = S.pieces([x / c.phi0 for x in th_last], th_last, c.V, c.mesh()[3])["pieces"]
        except S.Refused as e:
            m["pieces"] = None
            why["pieces"] = str(e)
        tv = S.travel(frames, 0.0, t_c, vbar)                              # MM_LT starts at time 0 (Amendment 2.1 #5)
        m["stall_before_contact"] = tv["stall"] is not None
        m["rw_before_stall"] = None
        if tv["stall"] is not None:
            rw = []
            try:
                for t, nm, th in held:
                    if S.A6_OFFSET_S - 1e-12 <= t <= tv["stall"][1] + 1e-12 and all((root / nm / f).is_file() for f in ("clotDrag", "U", "Vs")):
                        d = root / nm                                      # s262.soft_frame's drag clause (its ruptured / pieces clauses need core flags and are not wanted here)
                        r = S.wall_drag_share(c.V, c.q(nm, th), S.read_scalar(d / "clotDrag", c.n), S._read_tuples(d / "U", "vector", c.n),
                                              S._read_tuples(d / "Vs", "vector", c.n), c.mesh()[2], c.rho())["Rw"]
                        if r is not None:
                            rw.append(r)
            except S.Refused as e:
                why["rw_before_stall"] = str(e)
            m["rw_before_stall"] = statistics.fmean(rw) if rw else None
            if not rw:
                why.setdefault("rw_before_stall", "a stall, and no movie frame (clotDrag, U, Vs) before its end gives Rw")
    else:
        m["no_contact"] = False
        for k in ("t_contact", "speed", "pieces", "stall_before_contact", "rw_before_stall"):
            m[k], why[k] = None, none_why
    lam = [(S._num(r.get("time")), S._num(r.get("lambdaClot"))) for r in c.log["lambda"]]
    lam = [(t, v) for t, v in lam if t is not None and v is not None and (cut is None or t <= cut + 1e-12)]
    m["lambda_sealed"] = None
    win = [(t, v) for t, v in lam if t >= lam[-1][0] - window_s - 1e-12] if lam else []
    line = G.PINS["clog_q"] if sealed_line is None else sealed_line
    ratio = {t: q_over_q0(m["q_series"], q0, t) for t, v in win} if q0 else {}
    sl = [v for t, v in win if ratio.get(t) is not None and ratio[t] <= line]   # design L84 is "SEALED Lambda": an open vessel is not judged (run 20261111-085242 read 0.99 at Q/Q0 0.41)
    if sl:
        m["lambda_sealed"] = statistics.fmean(sl)
    elif not lam:
        why["lambda_sealed"] = "no PHASE_CLOT_LAMBDA line with a numeric lambdaClot (a clot-free run prints lambdaClot=none)"
    else:
        why["lambda_sealed"] = "no Q0 (give --card: drive.Q0_m3_s), so no row can be called sealed" if not q0 else f"no logged row with Q/Q0 <= {line:g} in the final window (the vessel was not sealed)"
    mcu = geo["series"] == "y_mcu"
    pv, pw, m["probe_detail"] = field_probes(root, c, held, m["q_series"], q0, window_s, sealed_line, geo["apex"], cut, geo["tip_bisector"][0] if mcu else None)
    if geo["series"] != "y_mm":
        ymca_measures(root, c, m, why, frames, held, window_s)
    if mcu:
        ymcu_measures(root, c, m, why, held, geo)                              # sealed Lambda stays on every sealed log row, unscoped, as y_mca (Amendment 3.5)
    if geo["series"] != "y_mm":                                                # S33: the body's speed in a daughter (y_mca and y_mcu; the y_mm measures keep their keys)
        m["plug_speed_ratio"], why_p, rows_p = plug_speed_ratio(root, c, held, geo, q0)
        if why_p:
            why["plug_speed_ratio"] = why_p
        m["probe_detail"]["plug_speed_pairs"] = rows_p
    dom = [S._num(r.get("lambdaDom")) for r in c.log["lambda"] if S._num(r.get("time")) is not None and win and S._num(r.get("time")) >= win[0][0]]
    dom = [v for v in dom if v is not None]
    m["probe_detail"]["lambda_window"] = {"lambdaClot_mean": statistics.fmean(v for t, v in win) if win else None, "lambdaDom_mean": statistics.fmean(dom) if dom else None, "sealed_rows": len(sl), "rows": len(win)}
    m.update(pv)
    why.update(pw)
    return m, why


def frame_with(c: "S.Case", nm: str, th: list, geo: dict = None) -> dict:
    """s262.frame_obs on the case's geometry. y_mca adds, per frame: front = the distance from the clot (q <= 0.5 cells) to the apex CIRCLE (an eccentric apex: a centred
    clot meets the circle 0.074 D0 from its tip point; s262's tip-point front is kept as front_tip) and contact on it; reach_D0[d] = the clot's furthest reach along daughter d's
    axis past its outlet mid-point (max of (P - O_d).a_d over the clot cells on daughter d's side of the apex tip, in D0; -reach is the distance short of the outlet)."""
    if geo is None or geo["apex"] is None:
        return S.frame_obs(c, nm, th, GEOMETRY if geo is None else geo["card"])
    f = S.frame_obs(c, nm, th, geo["card"])
    g = geo["card"]["geometry"]
    (cx, cy, r), T, D0 = geo["apex"], g["tip_m"], g["D0_m"]
    clot = [p for qi, p in zip(c.q(nm, th), c.C) if qi <= 0.5]
    f["front_tip"] = f["front"]
    f["front"] = min((math.hypot(p[0] - cx, p[1] - cy) - r for p in clot), default=math.inf)
    f["contact"] = f["front"] <= g["eps_m"] + g["h_m"]
    f["reach_D0"] = []
    for ((ox, oy), (ax, ay)), sg in zip(geo["outlets"], (1.0, -1.0)):
        side = [(p[0] - ox) * ax + (p[1] - oy) * ay for p in clot if sg * (p[1] - T[1]) >= 0.0]
        f["reach_D0"].append(max(side) / D0 if side else None)
    return f


def event_rupture_fraction(log_path: Path, V, theta, t_end: float) -> tuple:
    """(fraction, why). S34 (design 2026-11-19-S34 sections 2.3 and 9, choice B; Alireza D1): the ruptured fraction is the content TORN BY
    EVENTS, sum over the PHASE_CLOT_S23_EVENT lines with time <= t_end of (1 - dStarBefore) theta V[cell], over sum theta V (theta > 0) at the
    last scored frame. The logged rupturedContentFraction also counts the fibre law's progressive share (d up to its cap), which is not a
    rupture (docket 20261119-1256 03-numerics-damage-forms: events 0.0528 of the logged 0.0686 on the control at 48.4 ms). A log with no
    PHASE_CLOT_S23 step line to t_end has no event record (absent, not empty): None."""
    if V is None:
        return None, "no cell volumes (0/Vc)"
    den = sum(th * v for th, v in zip(theta, V) if th > 0)
    if not den > 0:
        return None, "no content at the last scored frame"
    num, steps = 0.0, 0
    with open(log_path, "rb") as f:
        for line in f:
            if not line.startswith(b"PHASE_CLOT_S23"):
                continue
            kv = dict(x.split(b"=", 1) for x in line.split()[1:] if b"=" in x)
            t = S._num(kv.get(b"time", b"").decode())
            if t is None or t > t_end + 1e-12:
                continue
            if line.startswith(b"PHASE_CLOT_S23 "):
                steps += 1
            elif line.startswith(b"PHASE_CLOT_S23_EVENT "):
                try:
                    k, ds, th = int(kv[b"cell"]), float(kv[b"dStarBefore"]), float(kv[b"theta"])
                    num += (1.0 - ds) * th * V[k]
                except (KeyError, ValueError, IndexError) as e:
                    raise Refused(f"{log_path}: a PHASE_CLOT_S23_EVENT line without a readable cell/dStarBefore/theta ({e!r}): {line[:120]!r}")
    if not steps:
        return None, "no PHASE_CLOT_S23 step line at or before t_end: the tear-event record is absent"
    return num / den, None


def ymca_measures(root: Path, c: "S.Case", m: dict, why: dict, frames: list, held: list, window_s: float) -> None:
    """the y_mca keys of lt_verdict (design 2026-11-12 section 4), on the scored frames only:
       centroid_y_D0             the content centroid's y (the parent axis is y = 0) at the last frame with content, in D0
       front_slope_D0_per_t_tr   [daughter 1, daughter 2]: the least-squares slope of reach_D0[d] against t / t_tr over the final window (None below 3 frames or with no clot on that side)
       rupt_fraction_end         the content torn by tear EVENTS to t_end over the content at the last scored frame (event_rupture_fraction; S34)
       core_rupt_cells_end       core cells flagged `ruptured` > 0.5 at the last scored frame that holds `ruptured` (its time: core_rupt_cells_end_t)"""
    D0, ttr = S.PINNED["D0_m"], G.PINS["t_tr_sim_s"]
    none = "no scored frame with clot content"
    m["centroid_y_D0"] = frames[-1]["X"][1] / D0 if frames else None
    win = [f for f in frames if f["t"] >= frames[-1]["t"] - window_s - 1e-12] if frames else []
    sl = []
    for d in (0, 1):
        pts = [(f["t"] / ttr, f["reach_D0"][d]) for f in win if f["reach_D0"][d] is not None]
        fit = S.lsq([a for a, _ in pts], [b for _, b in pts])
        sl.append(fit[0] if fit else None)
    m["front_slope_D0_per_t_tr"] = sl if any(x is not None for x in sl) else None
    if m["centroid_y_D0"] is None or m["front_slope_D0_per_t_tr"] is None:
        why["centroid_y_D0" if m["centroid_y_D0"] is None else "front_slope_D0_per_t_tr"] = none if not frames else f"{len(win)} frames in the final {window_s:.4g} s (a slope needs 3)"
    t_end = m.get("t_end")
    m["rupt_fraction_end"], w_rf = (None, "no scored frame") if t_end is None or not held else \
        event_rupture_fraction(root / "log.phaseClotAxisymmetricFluid", c.V, held[-1][2], t_end)
    if w_rf:
        why["rupt_fraction_end"] = w_rf
    last = next(((t, nm, th) for t, nm, th in reversed(held) if (root / nm / "ruptured").is_file()), None)
    m["core_rupt_cells_end"] = m["core_rupt_cells_end_t"] = None
    if last is None:
        why["core_rupt_cells_end"] = "no scored frame holds `ruptured`"
    else:
        core = S.core_flags(c.C, [x / c.phi0 for x in last[2]], S.PINNED["eps_m"])
        ru = S.read_scalar(root / last[1] / "ruptured", c.n)
        m["core_rupt_cells_end"], m["core_rupt_cells_end_t"] = sum(1 for i in core if core[i] and not ru[i] <= S.RUPT_LINE), last[0]


DAUGHTER_SHARE_MIN = 0.20          # design 2026-11-12-case-y-mcu L93: the daughter-body median is judged on a frame only when >= 20% of the body cells are in the straight larger daughter


def ymcu_measures(root: Path, c: "S.Case", m: dict, why: dict, held: list, geo: dict) -> None:
    """the y_mcu keys (design 2026-11-12-case-y-mcu section 4 L90-93, L85), on the scored frames only (held: after the outlet cut). Daughter 1 is the larger (+42.9 deg).
       content_daughter_end    [d1, d2]: sum(theta V) over the cells with x > x_tip and y > y_tip (d1) / y < y_tip (d2), over sum(theta V) of all cells, at the last scored frame with
                               content (its time: content_daughter_end_t); content_daughter_max: the max over the scored frames (logged). tip = geo tip_bisector. Content is theta V
                               (s262 C10; = phi0 (1 - q) V): the design's 'q.V' read as the clot content (07 D1)
       daughter_median_dlam    max over the judged be frames of the median of lambda1 - 1 over the body cells (theta/phi0 >= 0.5) whose centre lies in daughter 1's straight
                               outlet blocks (geo straight); a frame is judged only when those are >= DAUGHTER_SHARE_MIN of its body cells; daughter_median_frames = frames judged
       daughter_core_rupt_new  cells of the straight blocks that are core (s262 core_flags) at two consecutive scored full writes (frames holding `ruptured`) and whose `ruptured`
                               goes from <= 0.5 to > 0.5 between them, summed over the pairs (07 D2: the Eulerian reading of 'lies in the daughter at both writes'). A RESULT
                               flag, never a FAIL (Amendment 3.8); its population is logged per pair as [t0, t1, new, eligible], eligible = cells of the straight blocks
                               core at both writes; with no eligible cell in any pair the key is None (NOT_MEASURED), not 0"""
    m["series"] = "y_mcu"
    tx, ty = geo["tip_bisector"]
    ins = [in_quads(p, geo["straight"]) for p in c.C]
    rows = []
    for t, nm, th in held:
        w = [a * v for a, v in zip(th, c.V)]
        tot = sum(w)
        if tot > 0:
            rows.append((t, [sum(wi for wi, p in zip(w, c.C) if p[0] > tx and (p[1] > ty if d == 1 else p[1] < ty)) / tot for d in (1, 2)]))
    m["content_daughter_end"] = rows[-1][1] if rows else None
    m["content_daughter_end_t"] = rows[-1][0] if rows else None
    m["content_daughter_max"] = [max(r[1][k] for r in rows) for k in (0, 1)] if rows else None
    if not rows:
        why["content_daughter_end"] = "no scored frame with clot content"
    fr = []
    for t, nm, th in held:
        body = [i for i, x in enumerate(th) if x / c.phi0 >= S.BODY_LINE] if (root / nm / "be").is_file() else []
        if not body:
            continue
        inn = [i for i in body if ins[i]]
        rec = {"t": t, "body_cells": len(body), "cells": len(inn), "share": len(inn) / len(body), "median": None}
        if rec["share"] >= DAUGHTER_SHARE_MIN:
            be = S._read_tuples(root / nm / "be", "symmTensor", c.n)
            rec["median"] = statistics.median(math.sqrt(S._eig_max(be[i])) - 1.0 for i in inn) if all(math.isfinite(x) for i in inn for x in be[i]) else math.nan
        fr.append(rec)
    judged = [r["median"] for r in fr if r["median"] is not None]
    m["daughter_median_dlam"] = agg(max, judged) if judged else None
    m["daughter_median_frames"] = len(judged)
    m["probe_detail"]["daughter_frames"] = fr
    if not judged:
        why["daughter_median_dlam"] = f"no scored be frame with >= {DAUGHTER_SHARE_MIN:g} of its body cells in the straight larger daughter ({len(fr)} be frames with a body)"
    fw = [(t, nm, th) for t, nm, th in held if (root / nm / "ruptured").is_file()]
    pairs, prev = [], None
    for t, nm, th in fw:
        core = S.core_flags(c.C, [x / c.phi0 for x in th], S.PINNED["eps_m"])
        ru = S.read_scalar(root / nm / "ruptured", c.n)
        if prev is not None:
            pcore, pru = prev[1], prev[2]
            el = [i for i in core if core[i] and ins[i] and pcore.get(i)]
            pairs.append([prev[0], t, sum(1 for i in el if pru[i] <= S.RUPT_LINE and not ru[i] <= S.RUPT_LINE), len(el)])
        prev = (t, core, ru)
    m["daughter_core_rupt_new"] = sum(p[2] for p in pairs) if any(p[3] for p in pairs) else None
    m["probe_detail"]["daughter_core_rupt_pairs"] = pairs
    if not pairs:
        why["daughter_core_rupt_new"] = f"{len(fw)} scored full writes hold `ruptured` (two are needed)"
    elif m["daughter_core_rupt_new"] is None:
        why["daughter_core_rupt_new"] = f"no cell of the straight larger daughter is core at both writes of any of the {len(pairs)} pairs of full writes (Amendment 3.8: NOT_MEASURED, not 0)"


PLUG_FLUX_MIN_Q0 = 0.02            # S33 case design section 4 item 4: a daughter whose outflow is under this share of Q0 has no mean speed worth dividing by (NOT_MEASURED, no floor on the divisor)


def plug_speed_ratio(root: Path, c: "S.Case", held: list, geo: dict, q0) -> tuple:
    """S31 section 7 / S32 section 7.2 / OI-128: the body's speed in a daughter over that daughter's mean flow speed, on the scored frames (held), per daughter d:
       the content-weighted mean of Vs . axis_d over the body cells (theta/phi0 >= BODY_LINE) lying in daughter d's straight outlet blocks, over the outlet's flux Q_d (postProcessing/outletFluxd,
       orientedSum(phi), the row at or before the frame) divided by its cross-section (the Oo-Oi width from the blockMeshDict times the mesh depth). Judged on a (frame, daughter) only when those
       cells hold at least DAUGHTER_SHARE_MIN of the frame's body cells AND Q_d >= PLUG_FLUX_MIN_Q0 Q0; otherwise NOT_MEASURED for it (no divisor is floored). -> (the maximum over the judged
       (frame, daughter) pairs or None, the reason when None, the per-pair records [{t, daughter, share, q_over_q0, ratio}])"""
    pg = geo.get("plug_geometry")
    if not pg or "why" in pg:
        return None, "the daughters' outlet geometry could not be read off the blockMeshDict" + (f" ({pg['why']})" if pg else ""), []
    if not q0:
        return None, "no Q0 (give --card: drive.Q0_m3_s), so no daughter flux can be compared with 0.02 Q0", []
    try:
        fl = {d: G.read_dat(root, G.FLUX_NAMES[f"q_d{d}"], "orientedSum(phi)") for d in (1, 2)}
    except (FileNotFoundError, ValueError) as e:
        return None, f"{e}", []
    ins = {d: [in_quads(p, pg[d]["quads"]) for p in c.C] for d in (1, 2)}
    rows = []
    for t, nm, th in held:
        if not (root / nm / "Vs").is_file():
            continue
        body = [i for i, x in enumerate(th) if x / c.phi0 >= S.BODY_LINE]
        if not body:
            continue
        vs = S._read_tuples(root / nm / "Vs", "vector", c.n)
        for d in (1, 2):
            inn = [i for i in body if ins[d][i]]
            q_d = next((v for tt, v in reversed(fl[d]) if tt <= t + 1e-12), None)
            rec = {"t": t, "daughter": d, "share": len(inn) / len(body), "q_over_q0": None if q_d is None else q_d / abs(q0), "ratio": None}
            if rec["share"] >= DAUGHTER_SHARE_MIN and q_d is not None and q_d >= PLUG_FLUX_MIN_Q0 * abs(q0):
                w = sum(th[i] * c.V[i] for i in inn)
                ax = pg[d]["axis"]
                v_ax = sum(th[i] * c.V[i] * (vs[i][0] * ax[0] + vs[i][1] * ax[1]) for i in inn) / w if w > 0 else math.nan
                rec["ratio"] = v_ax / (q_d / (pg[d]["width_m"] * pg[d]["depth_m"]))
            rows.append(rec)
    judged = [r["ratio"] for r in rows if r["ratio"] is not None]
    if judged:
        return agg(max, judged), None, rows
    if not rows:
        return None, "no scored frame holds Vs over a clot body", rows
    return None, (f"no (frame, daughter) with at least {DAUGHTER_SHARE_MIN:g} of the body's cells in the daughter's outlet blocks and an outflow of at least {PLUG_FLUX_MIN_Q0:g} Q0 "
                  f"({len(rows) // 2} frames with a body)"), rows


def report(m: dict, why: dict) -> str:
    out = []
    for k in sorted(m):
        v = m[k]
        out.append(f"{k:30s} " + (f"NOT_MEASURED ({why.get(k, 'no value')})" if v is None else (f"{len(v)} rows" if k == "q_series" else (f"{len(v['be_frames'])} be frames, {v['vs_frames'] if 'vs_frames' in v else 0} Vs frames, {v['dg_log_lines']} maxDg lines" if k == "probe_detail" else str(v)))))
    return "\n".join(out)


# ---- self-test: s262's own synthetic fixtures through the adapter -----------------------------------------------------------------------------------------------------
def self_test() -> int:
    bad = []

    def check(cond, what):
        print(("ok   " if cond else "FAIL ") + what)
        if not cond:
            bad.append(what)
    tmp = Path(tempfile.mkdtemp(prefix="ymm_measures_"))
    atexit.register(shutil.rmtree, tmp, ignore_errors=True)  # about 120 MB of fixtures a run; unremoved, 528 runs filled the disk
    ub, T = S.ST_UBAR["281"], S.ST_T
    Q0 = abs(S.ST_Q0["281"])

    def child(name, pos, qfn=lambda t: 1.0, **kw):
        root = tmp / name
        S.st_soft_child(root, pos=pos, qfn=qfn, **kw)
        gj = {"geometry_sim": {"D0_m": S.PINNED["D0_m"], "node_m": [0.0, 0.0], "axes_deg": {"parent": 0.0, "d1": 41.5, "d2": -41.5}}}
        (root / "constant" / "yGate.json").write_text(json.dumps(gj))
        (root / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\nrho [1 -3 0 0 0 0 0] 1050;\nepsilonC [0 1 0 0 0 0 0] 3e-06;\nnetworkCriticalStretch 1.55;\n")
        return root
    # a clot sliding at 0.1 v_bar from x = -50 um (it stays on the 180 um grid): the window slope is 0.1 v_bar to its SE, no contact in 60 ms, above the 0.05 v_bar stall line
    mv, wv = measures(child("move", lambda t: [(-50e-6 + 0.1 * ub * t, 0.0, 9e-6)], t_end=0.06), window_s=0.04, q0=Q0)
    check(mv["speed"] is not None and math.isclose(mv["speed"][0], 0.1 * ub, rel_tol=0.02) and mv["t_contact"] is None and mv["stall_before_contact"] is False,
          f"a clot sliding at 0.1 v_bar: |V| {mv['speed'][0]:.4g} (0.1 v_bar = {0.1 * ub:.4g}), no contact, no stall")
    check(mv["pieces"] == 1 and mv["t_end"] == 0.06 and mv["lambda_sealed"] is None and "not sealed" in wv["lambda_sealed"] and mv["probe_detail"]["lambda_window"]["lambdaClot_mean"] is not None and mv["no_contact"] is True,
          "pieces 1, t_end 0.06, an OPEN vessel's lambda_sealed is NOT_MEASURED (its window mean is only logged), a MEASURED no contact (no_contact True)")
    # a clot at rest in the parent: |V| + 2 SE far below 0.01 v_bar, no contact; with no movie frame carrying Rw before a stall is a FAIL-side None (lt_verdict reads a stall with Rw None as FAIL)
    ms, ws = measures(child("rest", lambda t: [(-30e-6, 0.0, 9e-6)], t_end=0.06), window_s=0.04)
    check(ms["speed"][2] < 0.01 * ub and ms["stall_before_contact"] is True and ms["t_contact"] is None, f"a clot at rest: |V| + 2SE {ms['speed'][2]:.3g} < 0.01 v_bar, a stall before contact")
    check(ms["rw_before_stall"] is not None, f"the stall's Rw is read from the movie frames (Rw {ms['rw_before_stall']})")
    # a clot whose edge sits at the apex tip: contact at the first frame
    mc, wc = measures(child("contact", lambda t: [(T[0] - 6e-6, 0.0, 9e-6)], t_end=0.06), window_s=0.04)
    check(mc["t_contact"] == 0.01, f"a clot touching the apex: t_contact {mc['t_contact']} (the first 10 ms frame)")
    # two pieces
    m2, w2 = measures(child("cut", lambda t: [(-30e-6, 0.0, 9e-6)], cut_x=-31.25e-6, t_end=0.08), window_s=0.04)
    check(m2["pieces"] == 2, f"a clot cut across at 60 ms: {m2['pieces']} pieces")
    # a clot-free case (the MM_GATE stand-in): every frame is skipped, nothing frame-based is measured, nothing is defaulted
    mf, wf = measures(child("free", lambda t: [(-1.0, 0.0, 1e-9)], t_end=0.03), window_s=0.04)
    check(all(mf[k] is None for k in ("speed", "pieces", "t_contact", "stall_before_contact", "rw_before_stall")) and "no frame with clot content" in wf["speed"],
          "a clot-free case: speed, pieces, t_contact, stall and Rw are null with the reason, never a default")
    # the geometry is refused when it is not the pinned one
    bad_root = child("badgeo", lambda t: [(-30e-6, 0.0, 9e-6)], t_end=0.03)
    (bad_root / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\nepsilonC [0 1 0 0 0 0 0] 1e-06;\n")
    try:
        measures(bad_root)
        check(False, "a case with epsilonC 1e-6 is refused")
    except Refused:
        check(True, "a case with epsilonC 1e-6 (not the pinned 3e-6) is refused")
    # the rebuilt flux on a 2-cell mesh: two inlet faces at x = 0, dy = 1e-5, dz = 1e-6, U (0.01, 0, 0) and (0.02, 0, 0): Q = -(0.03) 1e-11
    m2c = tmp / "mesh2"
    (m2c / "constant" / "polyMesh").mkdir(parents=True)
    (m2c / "0").mkdir()
    P = [(x, y, z) for z in (0.0, 1e-6) for y in (0.0, 1e-5, 2e-5) for x in (0.0,)]
    pm = m2c / "constant" / "polyMesh"
    hdr = "FoamFile\n{\n    format ascii;\n}\n"
    (pm / "points").write_text(hdr + "6\n(\n" + "\n".join("(" + " ".join(repr(v) for v in p) + ")" for p in P) + "\n)\n")
    # point ids: z0: 0 (y0), 1 (y1), 2 (y2); z1: 3, 4, 5. Face A (y0..y1): a(0) b(3) c(4) d(1); face B (y1..y2): a(1) b(4) c(5) d(2)
    (pm / "faces").write_text(hdr + "2\n(\n4(0 3 4 1)\n4(1 4 5 2)\n)\n")
    (pm / "owner").write_text("FoamFile\n{\n    format ascii;\n    class labelList;\n}\n\n2\n(\n0\n1\n)\n")
    (pm / "boundary").write_text(hdr + "1\n(\n    inlet\n    {\n        type            patch;\n        nFaces          2;\n        startFace       0;\n    }\n)\n")
    (m2c / "0" / "U").write_text(hdr + "internalField nonuniform List<vector> 2((0.01 0 0) (0.02 0 0));\nboundaryField\n{\n    inlet\n    {\n        type            zeroGradient;\n    }\n}\n")
    q, why_q = rebuild_flux(m2c)
    check(q is not None and math.isclose(q, -0.03 * 1e-5 * 1e-6, rel_tol=1e-12), f"rebuild_flux on a 2-face inlet: {q} = -(0.01 + 0.02) dy dz = {-0.03 * 1e-11}")
    (m2c / "0" / "U").write_text((m2c / "0" / "U").read_text().replace("zeroGradient", "fixedValue"))
    check(rebuild_flux(m2c)[0] is None, "rebuild_flux: an inlet that is not zeroGradient measures nothing (None, with the reason)")
    # the adapter's measures feed lt_verdict: every key the adapter could not measure lands in not_measured (mv: Q/Q0 = 1, never sealed, no DAMAGE_DRIVER line)
    card = G._card()
    r = G.lt_verdict(card, {k: v for k, v in mv.items()}, "")
    unmeasured = [k for k in PROBE_KEYS if mv[k] is None]
    check(set(unmeasured) == {"core_median_dlam_sealed", "distal_strain", "core_rupt_cells_while_sealed", "max_dg"} and all(k in r["not_measured"] for k in unmeasured) and not r["complete"],
          f"lt_verdict lists the probes the open vessel could not measure ({unmeasured}) in not_measured and is not complete")
    check(mv["J_min"] is not None and mv["clot_speed_max"] is not None and r["logged"]["probes"] is not None, "the open vessel still measures J_min and the clot speed (not gated on sealed); the probe detail is logged")

    # ---- D1 (docket 07): q_series, closure_step1, q_rebuild_pred by VALUE through measures() (a constant / 0.0 / None wiring fails) -----------------------------------------------------------------------
    d1 = child("d1", lambda t: [(-30e-6, 0.0, 9e-6)], qfn=lambda t: 0.5 + 0.1 * t, t_end=0.03)
    rows = G.read_dat(d1, "inletFlux", "orientedSum(phi)")
    t0row = -5.0e-13
    S._dat(d1, "inletFlux", "orientedSum(phi)", [(0.0, t0row)] + rows)
    S._dat(d1, "outletFlux1", "orientedSum(phi)", [(0.0, -0.2 * t0row)] + [(t, -0.5 * v) for t, v in rows])
    S._dat(d1, "outletFlux2", "orientedSum(phi)", [(0.0, -0.2 * t0row)] + [(t, -0.5 * v * (1 - 2e-3)) for t, v in rows])    # first row after 0 closes to 1e-3; the t = 0 row (closure 0.6) must be skipped
    pm, nx, ny, hh, dz = d1 / "constant" / "polyMesh", S.ST_NX, S.ST_NY, S.ST_H, S.ST_DEPTH
    y0 = -55e-6
    pts = [(0.0, y0 + j * hh, z) for j in range(ny + 1) for z in (0.0, dz)]                                                          # point (j, z) = 2 j + (z > 0)
    nint = (nx - 1) * ny + nx * (ny - 1)                                                                                            # internal faces of the st_polymesh grid
    quads = ["4(0 0 0 0)"] * nint + [f"4({2 * j} {2 * j + 1} {2 * j + 3} {2 * j + 2})" for j in range(ny)]                          # a(y_j, 0) b(y_j, dz) c(y_j+1, dz) d(y_j+1, 0): outward normal -x
    hdr = "FoamFile\n{\n    format ascii;\n}\n"
    (pm / "points").write_text(hdr + f"{len(pts)}\n(\n" + "\n".join("(" + " ".join(repr(v) for v in p_) + ")" for p_ in pts) + "\n)\n")
    (pm / "faces").write_text(hdr + f"{len(quads)}\n(\n" + "\n".join(quads) + "\n)\n")
    ux = [ub * (1.0 + 0.01 * (c // nx)) for c in range(nx * ny)]                                                                    # the inlet cell of row j (cell j nx) carries ub (1 + 0.01 j)
    bnd = (d1 / "0" / "U").read_text()
    (d1 / "0" / "U").write_text(hdr + f"internalField nonuniform List<vector>\n{nx * ny}\n(\n" + "\n".join(f"({u} 0 0)" for u in ux) + "\n)\n;\n" + bnd[bnd.find("boundaryField"):].replace(
        "type fixedValue; value uniform (0 0 0);", "type zeroGradient;"))
    m1, w1 = measures(d1, window_s=0.02, q0=Q0)
    want_rb = -sum(ux[j * nx] * hh * dz for j in range(ny))
    check(m1["q_rebuild_pred"] is not None and math.isclose(m1["q_rebuild_pred"], want_rb, rel_tol=1e-12) and want_rb != 0.0, f"D1 q_rebuild_pred through measures(): {m1['q_rebuild_pred']} = -sum(U_j dy dz) = {want_rb} ({w1.get('q_rebuild_pred')})")
    qs1 = m1["q_series"]
    check(qs1[0] == [0.0, t0row] and len(qs1) == len(rows) + 1 and qs1[1][0] == rows[0][0] and qs1[-1] == [rows[-1][0], rows[-1][1]] and math.isclose(qs1[1][1], S.ST_Q0["281"] * (0.5 + 0.1 * rows[0][0]), rel_tol=1e-12),
          f"D1 q_series through measures(): {len(qs1)} rows, the t = 0 row {qs1[0]} kept, first/last values equal the inletFlux table")
    check(m1["closure_step1"] is not None and math.isclose(m1["closure_step1"], 1e-3, rel_tol=1e-6), f"D1 closure_step1 through measures(): {m1['closure_step1']} = 1e-3 (the t = 0 row's 0.6 skipped)")

    # ---- D2 (docket 07): the final-window filter, lambda_sealed and rw_before_stall by VALUE ---------------------------------------------------------------------------------------------------------
    hinge = child("hinge", lambda t: [(-50e-6 + (0.1 * ub * (t - 0.02) if t > 0.02 else 0.0), 0.0, 9e-6)], qfn=lambda t: 0.02 if t >= 0.04 - 1e-9 else 1.0, t_end=0.06)
    lamtxt = "".join(f"PHASE_CLOT_LAMBDA time={0.005 * k!r} step={k} G=7.41 clotCells=9 lambdaClot={1.0 if 0.005 * k < 0.02 - 1e-9 else (3.0 if 0.005 * k < 0.04 - 1e-9 else 5.0)!r} lambdaDom=1\n" for k in range(1, 13))
    (hinge / "log.phaseClotAxisymmetricFluid").write_text(lamtxt)
    mh, wh = measures(hinge, window_s=0.04, q0=Q0)
    ch = S.Case(hinge)
    fr_all = [frame_with(ch, nm, ch.theta(nm)) for t, nm in ch.times if ch.theta(nm) is not None]
    v_all = S.speed(fr_all)[0]
    check(abs(v_all - 0.1 * ub) > 0.1 * 0.1 * ub, f"D2 fixture discriminates: the all-frames speed {v_all:.4g} differs from the window's {0.1 * ub:.4g} by more than 10% of it")
    check(mh["speed"] is not None and math.isclose(mh["speed"][0], 0.1 * ub, rel_tol=0.02), f"D2 final-window filter: |V| {mh['speed'][0]:.4g} = 0.1 v_bar {0.1 * ub:.4g} (the clot rests before 0.02 s; all frames would give {v_all:.4g})")
    lw = mh["probe_detail"]["lambda_window"]
    check(mh["lambda_sealed"] == 5.0 and lw["sealed_rows"] == 5 and lw["rows"] == 9 and math.isclose(lw["lambdaClot_mean"], (4 * 3.0 + 5 * 5.0) / 9),
          f"lambda_sealed by value: {mh['lambda_sealed']} = 5.0, the mean over the 5 SEALED rows (Q/Q0 0.02 from 0.04 s) of the final window; the window mean {lw['lambdaClot_mean']:.4g} (9 rows) and the all-lines mean are not it")
    ph0 = 0.45
    rw_root = child("rw", lambda t: [(-30e-6, 0.0, 54e-6)], t_end=0.06, fric=0.3)
    cw = S.Case(rw_root)
    Cg = cw.C
    thg = S.st_theta(Cg, [(-30e-6, 0.0, 54e-6)])
    wallc = {c_ for c_ in range(len(Cg)) if Cg[c_][1] < -55e-6 + S.ST_H or Cg[c_][1] > 55e-6 - S.ST_H}
    body_ = [i for i in range(len(Cg)) if thg[i] / ph0 >= S.BODY_LINE]
    nw, nn = sum(1 for i in body_ if i in wallc), sum(1 for i in body_ if i not in wallc)
    rw_exp = 3.0 * nw / nn                                                       # wall body cells: f = rho K (0.3 - 0.6) ub V < 0; others: rho K (1.0 - 0.9) ub V > 0 -> Rw = 0.3 nw / (0.1 nn)
    for tt in (0.04, 0.05, 0.06):                                                # after the stall's end (0.03 s) the friction is gone: an all-frames mean would be Rw/2
        nm_ = S._tname(tt)
        U_ = S._read_tuples(rw_root / nm_ / "U", "vector", cw.n)
        S._foam(rw_root / nm_ / "Vs", "volVectorField", "vector", [(0.5 * u[0], 0.0, 0.0) for u in U_])
    mw, ww = measures(rw_root, window_s=0.04, q0=Q0)
    check(nw > 0 and mw["stall_before_contact"] is True and mw["rw_before_stall"] is not None and math.isclose(mw["rw_before_stall"], rw_exp, rel_tol=1e-9),
          f"D2 rw_before_stall by value: {mw['rw_before_stall']} = 3 nw / nn = 3 x {nw} / {nn} = {rw_exp:.6g} (frames up to the stall's end only)")

    # ---- the six field probes: a passing and a failing fixture each, and the sealed gate (design L78-L83) -----------------------------------------------------------------------------------------------
    lat = 0.777 ** -0.5                                                          # isochoric uniaxial compression by 22.3% (physics 07: lateral lambda 1.1344 = dlam 0.134)
    PASS_D = (0.777, lat, lat)
    sealed_q = lambda t: 0.02
    dgl = lambda vals: "".join(f"PHASE_CLOT_DAMAGE_DRIVER time={0.001 * (i + 1)!r} Hbulk=0 Hinterface=0 Hblood=0 Hcore=0 Hshell=0 DgCore=0 DgShell=0 maxDg={v!r}\n" for i, v in enumerate(vals))

    def pchild(name, qfn=sealed_q, diag=lambda t: PASS_D, vsx=0.9, dg=(0.01, 0.02), rupt=(), t_end=0.06, flag=0, jcell=None, jcell_t=None, rupt_shell=None, rupt_from=0.0, vs_one=None, vs_one_t=None, distal=None, nan_last_t=None):
        """a static clot (R 25 um at x = -30 um) with the be of each frame uniform diag(t) over its body, rupt = [lambda1 of the first core cells] from rupt_from on, rupt_shell = lambda1 of the first shell cell,
        jcell = the be diag of ONE shell cell (at frame jcell_t only), distal = the be diag of the body cells within 2 epsilonC of the downstream extreme, Vs vsx ub in the body (vs_one ub in ONE body cell, at the times vs_one_t) and 5 ub outside, maxDg lines"""
        root = child(name, lambda t: [(-30e-6, 0.0, 25e-6)], qfn=qfn, t_end=t_end)
        cp = S.Case(root)
        th0 = cp.theta(S._tname(0.01))
        tp0 = [x / cp.phi0 for x in th0]
        core = S.core_flags(cp.C, tp0, 3e-6)
        cores = sorted(i for i in core if core[i])
        shells = sorted(i for i in core if not core[i])
        xmx = max(cp.C[i][0] for i in core)
        lay = [i for i in core if cp.C[i][0] >= xmx - 6e-6]
        for k in range(1, int(round(t_end / 1e-2)) + 1):
            nm_ = S._tname(k * 1e-2)
            lx, ly, lz = diag(k * 1e-2)
            be = [(lx ** 2, 0.0, 0.0, ly ** 2, 0.0, lz ** 2) if i in core else (1.0, 0.0, 0.0, 1.0, 0.0, 1.0) for i in range(cp.n)]
            if distal is not None:
                for i in lay:
                    be[i] = tuple(v for v in (distal[0] ** 2, 0.0, 0.0, distal[1] ** 2, 0.0, distal[2] ** 2))
            if jcell is not None and (jcell_t is None or abs(k * 1e-2 - jcell_t) < 1e-9):
                be[shells[0]] = (jcell[0] ** 2, 0.0, 0.0, jcell[1] ** 2, 0.0, jcell[2] ** 2)
            if rupt_shell is not None:
                be[shells[1]] = (lx ** 2, 0.0, 0.0, rupt_shell ** 2, 0.0, rupt_shell ** 2)
            if nan_last_t is not None and abs(k * 1e-2 - nan_last_t) < 1e-9:
                be[max(core)] = (math.nan, 0.0, 0.0, 1.0, 0.0, 1.0)              # the LAST body cell: built-in min() drops a NaN that is not first
            for i, lam1 in zip(cores, rupt if k * 1e-2 >= rupt_from - 1e-12 else ()):
                be[i] = (lx ** 2, 0.0, 0.0, lam1 ** 2, 0.0, lam1 ** 2)
            S._foam(root / nm_ / "be", "volSymmTensorField", "symmTensor", be)
            one = vs_one if vs_one is not None and (vs_one_t is None or any(abs(k * 1e-2 - x) < 1e-9 for x in vs_one_t)) else None
            S._foam(root / nm_ / "Vs", "volVectorField", "vector", [((one if (one is not None and i == cores[0]) else (vsx if i in core else 5.0)) * ub, 0.0, 0.0) for i in range(cp.n)])
            if flag is not None:                                                # flag None: no `ruptured` written (NOT_MEASURED)
                on = cores[:flag] if k * 1e-2 >= rupt_from - 1e-12 else []
                S._foam(root / nm_ / "ruptured", "volScalarField", "scalar", [1.0 if i in on else 0.0 for i in range(cp.n)])
        if flag is None:                                                        # st_soft_child writes its own (zero) `ruptured`: remove it for the NOT_MEASURED fixture
            for f in root.glob("*/ruptured"):
                f.unlink()
        S._foam(root / S._tname(t_end) / "Dg", "volScalarField", "scalar", [0.5 * max(dg) if i == cores[0] else 0.0 for i in range(cp.n)])
        with open(root / "log.phaseClotAxisymmetricFluid", "a") as f:
            f.write(dgl(dg))
        return root
    probe_fail = lambda mm, key: next((f for f in G.lt_verdict(card, mm, "")["fails"] if f.startswith(key)), None)
    ws = 0.04
    mp, wp = measures(pchild("p_pass"), window_s=ws, q0=Q0)
    check(all(mp[k] is not None for k in PROBE_KEYS), f"probes, passing fixture: all six measured ({ {k: mp[k] for k in PROBE_KEYS} })")
    check(math.isclose(mp["core_median_dlam_sealed"], lat - 1.0, rel_tol=1e-9) and mp["core_median_dlam_sealed"] < G.PINS["dlam_core_sealed_max"] and not probe_fail(mp, "core_median_dlam_sealed"),
          f"core_median_dlam_sealed pass: {mp['core_median_dlam_sealed']:.6g} = lambda1 - 1 = {lat - 1.0:.6g}, under 0.19")
    check(math.isclose(mp["distal_strain"], 0.223, rel_tol=1e-9) and not probe_fail(mp, "distal_strain"), f"distal_strain pass: {mp['distal_strain']:.6g} = 1 - 0.777 = 0.223, inside 5-40%")
    check(math.isclose(mp["J_min"], 1.0, abs_tol=1e-12) and not probe_fail(mp, "J_min"), f"J_min pass: {mp['J_min']:.12g} = det^1/2 of the isochoric state")
    check(mp["core_rupt_cells_while_sealed"] == 0 and not probe_fail(mp, "core_rupt"), f"core_rupt_cells_while_sealed pass: {mp['core_rupt_cells_while_sealed']} core cells flagged ruptured while sealed")
    check(math.isclose(mp["clot_speed_max"], 0.9 * ub, rel_tol=1e-12) and not probe_fail(mp, "clot_speed_max"), f"clot_speed_max pass: {mp['clot_speed_max']:.6g} = 0.9 ub (the 5 ub of the non-body cells is not read)")
    mq, wq = measures(pchild("p_pass2", vs_one=1.7, vs_one_t=(0.03,), distal=(0.5, 2 ** 0.5, 2 ** 0.5)), window_s=ws, q0=Q0)
    check(math.isclose(mq["clot_speed_max"], 1.7 * ub, rel_tol=1e-12) and not probe_fail(mq, "clot_speed_max"), f"clot_speed_max: ONE cell at 1.7 ub in ONE middle frame is the maximum ({mq['clot_speed_max']:.6g}); the mean (0.9 ub) and the last frame (0.9 ub) are not, and 1.7 ub passes")
    check(math.isclose(mq["distal_strain"], 0.5, rel_tol=1e-9) and probe_fail(mq, "distal_strain"), f"distal_strain reads the distal layer only: {mq['distal_strain']:.6g} = 0.5 (the bulk body is at 0.223); 0.5 > 0.40 FAILS")
    check(mp["max_dg"] == 0.02 and not G.lt_verdict(card, mp, "")["flags"], f"max_dg pass: {mp['max_dg']} = the largest logged maxDg, no ell-limited flag")
    fx = [("core_median_dlam_sealed", dict(diag=lambda t: (0.64, 1.25, 1.25)), 0.25, "core_median_dlam_sealed"),
          ("distal_strain", dict(diag=lambda t: (0.97, 1.015, 1.015)), 0.03, "distal_strain"),
          ("distal_strain", dict(diag=lambda t: (0.55, 1 / 0.55 ** 0.5, 1 / 0.55 ** 0.5)), 0.45, "distal_strain"),
          ("J_min", dict(jcell=(0.777, lat, 0.8), jcell_t=0.03), 0.777 * lat * 0.8, "J_min"),
          ("core_rupt_cells_while_sealed", dict(rupt=(1.6, 1.6, 1.6, 1.54), flag=5, rupt_shell=1.6, rupt_from=0.04), 5, "core_rupt_cells_while_sealed"),
          ("core_rupt_cells_while_sealed", dict(flag=3, rupt_from=0.04), 3, "core_rupt_cells_while_sealed"),
          ("clot_speed_max", dict(vs_one=2.5), 2.5 * ub, "clot_speed_max")]
    for i, (key, kw, want, frag) in enumerate(fx):
        mf_, wf_ = measures(pchild(f"p_fail{i}", **kw), window_s=ws, q0=Q0)
        check(mf_[key] is not None and math.isclose(mf_[key], want, rel_tol=1e-9) and probe_fail(mf_, frag), f"{key} fail: {mf_[key]} = {want:.6g}, lt_verdict FAILS it ({probe_fail(mf_, frag)})")
        if key == "core_rupt_cells_while_sealed" and kw.get("rupt"):
            check(math.isclose(mf_["core_median_dlam_sealed"], lat - 1.0, rel_tol=1e-9), f"the median is robust to the 4 outlier core cells: {mf_['core_median_dlam_sealed']:.6g} = {lat - 1.0:.6g} (a mean would move)")
            bf = mf_["probe_detail"]["be_frames"]
            check(bf[-1]["core_lam1_cells"] == 3 and bf[0]["core_rupt_cells"] == 0 and math.isclose(bf[-1]["core_lam1_max"], 1.6, rel_tol=1e-12),
                  f"logged beside the flag count: the written-be count lambda1 >= 1.55 ({bf[-1]['core_lam1_cells']}), no flag before rupt_from ({bf[0]['core_rupt_cells']}), core lambda1 max {bf[-1]['core_lam1_max']:.6g}")
        elif key == "core_rupt_cells_while_sealed":
            check(mf_["probe_detail"]["be_frames"][-1]["core_lam1_cells"] == 0, "docket 09 defect 1: 3 core cells flagged ruptured with every written lambda1 < 1.55 (W_281_SOFT's case) FAIL; the old written-be count read 0 here")
    mn, wn = measures(pchild("p_noflag", flag=None), window_s=ws, q0=Q0)
    check(mn["core_rupt_cells_while_sealed"] is None and "core_rupt_cells_while_sealed" in G.lt_verdict(card, mn, "")["not_measured"], "no `ruptured` written: core_rupt_cells_while_sealed is NOT_MEASURED, never 0")
    mz, wz = measures(pchild("p_nan", jcell=(math.nan, 1.0, 1.0), jcell_t=0.02), window_s=ws, q0=Q0)
    check(math.isnan(mz["J_min"]) and probe_fail(mz, "J_min"), f"a NaN in one shell cell's be at one frame: J_min {mz['J_min']} reaches lt_verdict and FAILS ({probe_fail(mz, 'J_min')})")
    ml, wl = measures(pchild("p_nan_last", nan_last_t=0.02), window_s=ws, q0=Q0)
    check(math.isnan(ml["J_min"]) and probe_fail(ml, "J_min"), f"a NaN in the LAST body cell's be: J_min {ml['J_min']} FAILS (a per-cell built-in min would return 1.0)")
    check(math.isnan(agg(min, [1.0, math.nan])) and math.isnan(agg(min, [math.nan, 1.0])) and agg(min, [2.0, 1.0]) == 1.0, "agg: NaN propagates in either position (built-in min([1.0, nan]) is 1.0)")
    check(not probe_fail(measures(pchild("p_ok_speed", vs_one=1.9), window_s=ws, q0=Q0)[0], "clot_speed_max"), "clot_speed_max bracket: 1.9 ub passes (2 v_bar = 2.008e-2 against 1.9e-2)")
    mg, wg = measures(pchild("p_dg", dg=(0.01, 0.35, 0.02)), window_s=ws, q0=Q0)
    check(mg["max_dg"] == 0.35 and G.lt_verdict(card, mg, "")["flags"], f"max_dg fail: {mg['max_dg']} = the largest of the logged lines (a last-line reader gives 0.02), flagged ell-limited")
    check(mg["probe_detail"]["dg_field_max"] == 0.5 * 0.35 and mg["probe_detail"]["dg_log_lines"] == 3, "max_dg: the written Dg field max (0.175) is logged as the lower-bound cross-check, 3 log lines read")
    mu, wu = measures(pchild("p_open", qfn=lambda t: 1.0, diag=lambda t: (0.64, 1.25, 1.25)), window_s=ws, q0=Q0)
    check(all(mu[k] is None for k in ("core_median_dlam_sealed", "distal_strain", "core_rupt_cells_while_sealed")) and "was not sealed" in wu["core_median_dlam_sealed"] and not probe_fail(mu, "core_median_dlam_sealed"),
          "sealed gate: an open vessel (Q/Q0 = 1) with a 0.25 core is NOT_MEASURED with the reason, not a FAIL")
    check(math.isclose(mu["J_min"], 0.64 * 1.25 * 1.25, rel_tol=1e-12) and mu["clot_speed_max"] is not None, "sealed gate: J_min and the clot speed are not gated on sealed")
    check(measures(pchild("p_q049", qfn=lambda t: 0.049), window_s=ws, q0=Q0)[0]["core_median_dlam_sealed"] is not None and measures(pchild("p_q051", qfn=lambda t: 0.051), window_s=ws, q0=Q0)[0]["core_median_dlam_sealed"] is None,
          "sealed bracket: Q/Q0 0.049 is sealed, 0.051 is not (the 0.05 CLOG line, PINS clog_q)")
    mn, wn = measures(pchild("p_noq0"), window_s=ws)
    check(mn["core_median_dlam_sealed"] is None and "no Q0" in wn["core_median_dlam_sealed"] and mn["J_min"] is not None, "sealed gate: no Q0 (no --card) makes the sealed probes NOT_MEASURED, naming the missing card")
    lat2 = 1.17
    mix_d = lambda t: (0.64, 1.25, 1.25) if t < 0.025 else ((1 / lat2 ** 2, lat2, lat2) if t < 0.035 else PASS_D)
    mm, wm = measures(pchild("p_mix", qfn=lambda t: 1.0 if t < 0.025 else 0.02, diag=mix_d), window_s=0.02, q0=Q0)
    check(math.isclose(mm["core_median_dlam_sealed"], lat2 - 1.0, rel_tol=1e-9), f"sealed frames only, max over them: {mm['core_median_dlam_sealed']:.6g} = 0.17 (the open frames' 0.25 and the last frame's 0.1344 are not the answer)")
    check(math.isclose(mm["distal_strain"], 0.223, rel_tol=1e-9), f"distal_strain: the mean over the sealed frames of the final 0.02 s: {mm['distal_strain']:.6g} = 0.223 (all sealed frames would give {(1 - 1 / lat2 ** 2 + 3 * 0.223) / 4:.4g})")
    # S33 / OI-123: a case with another networkCriticalStretch is scored against ITS value: the same three core cells at lambda1 1.6 count 3 against 1.55 and 0 against 2.0
    for nm_l, lc_txt, want_n in (("p_lc155", "1.55", 3), ("p_lc200", "2.0", 0)):
        ch_l = pchild(nm_l, rupt=(1.6, 1.6, 1.6, 1.54), flag=5, rupt_from=0.04)
        if lc_txt != "1.55":
            (ch_l / "constant" / "phaseClotProperties").write_text((ch_l / "constant" / "phaseClotProperties").read_text().replace("1.55", lc_txt))
        ml_, _wl = measures(ch_l, window_s=ws, q0=Q0)
        dl_ = ml_["probe_detail"]
        check(dl_["lambda_c"] == float(lc_txt) and dl_["be_frames"][-1]["core_lam1_cells"] == want_n,
              f"a case with networkCriticalStretch {lc_txt} is scored against {lc_txt}: lambda_c {dl_['lambda_c']}, core cells at lambda1 >= it {dl_['be_frames'][-1]['core_lam1_cells']} (wanted {want_n}; the 1.55 pin is gone)")
    check(abs(eig_min((2.0, 0.3, 0.0, 1.0, 0.0, 1.5)) - ((3.0 - math.hypot(1.0, 0.6)) / 2)) < 1e-12 and abs(det3((2.0 - eig_min((2.0, 0.3, 0.1, 1.0, 0.2, 0.5)), 0.3, 0.1, 1.0 - eig_min((2.0, 0.3, 0.1, 1.0, 0.2, 0.5)), 0.2, 0.5 - eig_min((2.0, 0.3, 0.1, 1.0, 0.2, 0.5))))) < 1e-12 and math.isclose(det3((2.0, 0.3, 0.1, 1.0, 0.2, 0.5)), 2.0 * (0.5 - 0.04) - 0.3 * (0.15 - 0.02) + 0.1 * (0.06 - 0.1), rel_tol=1e-12),
          "eig_min and det3 on hand-computed tensors")
    ymca_self_test(tmp, check, child, Q0)
    ymcu_self_test(tmp, check, child, Q0)
    print("y_mm_measures self-test:", "PASS" if not bad else f"FAIL ({len(bad)})")
    return 1 if bad else 0


def be_frame_check(root: Path, t: float, card) -> int:
    """design 2026-11-12 section 5 item 3: the card scores one written be frame (W_281's 0.06 s) on its core-median and distal lines -> exit 0 inside both, 1 outside, 2 refused"""
    if card is None:
        raise Refused("--be-frame needs --card")
    check_eps(root)
    c = S.Case(root)
    nm = next((n for tt, n in c.times if math.isclose(tt, t, rel_tol=1e-9)), None)
    if nm is None or not (root / nm / "be").is_file():
        raise Refused(f"{root}: no written be frame at {t}")
    o = be_probe(c, nm, c.theta(nm))        # lam_c only feeds core_lam1_cells, which this check does not read (S33: no pinned stretch)
    m = {"core_median_dlam_sealed": o["core_median_dlam"], "distal_strain": o["distal_strain"]}
    fails = []
    for key, bad, why in G.probe_items(G.limits(card)):
        v = m[key]
        print(f"{key:24s} {v!r} ({o['core_cells'] if key.startswith('core') else o['distal_cells']} cells): " + ("NOT_MEASURED" if v is None else ("FAIL " + why(v) if not math.isfinite(v) or bad(v) else "inside the card's line")))
        if v is None or not math.isfinite(v) or bad(v):
            fails.append(key)
    print(f"be frame {nm}: " + ("PASS" if not fails else f"FAIL {fails}"))
    return 1 if fails else 0


def ymca_self_test(tmp: Path, check, child, Q0: float) -> None:
    """design 2026-11-12 section 5 item 3 / Amendment 1.6 on this adapter: the y_mca geometry from a case's own yGate.json (and its refusals), the circle front, the outlet
    rule, the SQUEEZE and WHOLE measures, the contact layer. The fields are s262's synthetic grid (3168 cells), so the y_mca geometry is passed with that cell count."""
    import hashlib
    import shutil
    D0, ub = S.PINNED["D0_m"], S.ST_UBAR["281"]
    dic = HERE.parents[1] / "constant" / "yGate" / "mca_blockMeshDict_P1b_L914"

    def mca_root(name, fn=lambda j: None):
        main = tmp / f"mca_{name}"
        (main / "constant" / "yGate").mkdir(parents=True)
        shutil.copy(dic, main / "constant" / "yGate" / dic.name)
        root = main / "runs" / "MCA_S29"
        (root / "constant").mkdir(parents=True)
        j = {"geometry_sim": {"D0_m": D0, "node_m": [0.0, 0.0], "axes_deg": {"parent": 0.0, "d1": 42.9, "d2": -52.5}},
             "mesh": {"blockMeshDict": f"constant/yGate/{dic.name}", "blockMeshDict_sha256": hashlib.sha256(dic.read_bytes()).hexdigest(), "counts": {"nCells": 140250}},
             "plug": {"resolved_D0": {"tip_D0": 0.6214904159874858}}}
        fn(j)
        (root / "constant" / "yGate.json").write_text(json.dumps(j))
        (root / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\nepsilonC [0 1 0 0 0 0 0] 3e-06;\nnetworkCriticalStretch 1.55;\n")
        return root
    geo = check_geometry(mca_root("ok"))
    (cx, cy, r), g = geo["apex"], geo["card"]["geometry"]
    ang = [math.degrees(math.atan2(a[1], a[0])) for a in g["mouth_normals"]]
    check(geo["series"] == "y_mca" and abs(g["tip_m"][0] / D0 - 0.621490) < 1e-6 and abs(cy / D0 + 0.0732) < 1e-4 and abs(r / D0 - 0.25) < 1e-9 and geo["n_cells"] == 140250
          and abs(ang[0] - 42.9) < 1e-6 and abs(ang[1] + 52.5) < 1e-6,
          f"y_mca adapter: apex tip {g['tip_m'][0] / D0:.6f} D0 and centre {cy / D0:.4f} D0 off axis (verification 08 derived 0.621490 and 0.0732), r {r / D0:.6f} D0, axes {ang}, 140250 cells, all from yGate.json's dictionary")
    check(all(5.9 < ((o[0] * a[0] + o[1] * a[1]) / D0) < 6.1 and abs(o[0] * a[1] - o[1] * a[0]) / D0 < 1e-6 for o, a in geo["outlets"]),
          f"y_mca outlets: each mid-point ~6 D0 down, and on, its own axis through the node ({[(round(o[0] / D0, 3), round(o[1] / D0, 3)) for o, a in geo['outlets']]} D0; a mirrored d2 axis is 1 D0 off)")
    for name, fn in (("d1 43.9", lambda j: j["geometry_sim"]["axes_deg"].__setitem__("d1", 43.9)), ("d2 mirrored -42.9", lambda j: j["geometry_sim"]["axes_deg"].__setitem__("d2", -42.9)),
                     ("nCells 140251", lambda j: j["mesh"]["counts"].__setitem__("nCells", 140251)), ("sha flipped", lambda j: j["mesh"].__setitem__("blockMeshDict_sha256", "0" * 64)),
                     ("tip_D0 + 1e-6", lambda j: j["plug"]["resolved_D0"].__setitem__("tip_D0", 0.6214914159874858)), ("node moved", lambda j: j["geometry_sim"].__setitem__("node_m", [1e-6, 0.0]))):
        try:
            check_geometry(mca_root(name.replace(" ", "_"), fn))
            check(False, f"a tampered y_mca yGate.json ({name}) is refused")
        except Refused as e:
            check(True, f"a tampered y_mca yGate.json ({name}) is refused: {str(e).split(': ', 1)[1][:90]}")
    ym = child("ymm_geo", lambda t: [(-30e-6, 0.0, 9e-6)], t_end=0.02)
    check(check_geometry(ym)["card"] is GEOMETRY, "y_mm: check_geometry returns the pinned GEOMETRY itself (MM_LT's scoring is untouched)")
    sg = lambda root: {**geo, "n_cells": S.Case(root).n}                     # the synthetic grid's own count
    for what, fn in (("a y_mca case without the card's outlet distance", lambda: measures(ym, window_s=0.04, q0=Q0, geo=sg(ym))),
                     ("a y_mm case given an outlet distance (a y_mca card)", lambda: measures(ym, window_s=0.04, q0=Q0, outlet_d0=1.0)),
                     ("a case whose mesh is not yGate.json's 140250 cells", lambda: measures(ym, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=geo))):
        try:
            fn()
            check(False, f"measures refuses {what}")
        except Refused as e:
            check(True, f"measures refuses {what}: {str(e).split(': ', 1)[1][:80]}")
    # the circle front: a clot touching the eccentric apex 12 um above its tip point is in contact; s262's tip-point front would not see it
    u = (-0.540, 0.8415)
    cc = child("circ", lambda t: [(cx + u[0] * (r + 4.5e-6), cy + u[1] * (r + 4.5e-6), 6e-6)], t_end=0.02)
    fc = frame_with(S.Case(cc), S._tname(0.01), S.Case(cc).theta(S._tname(0.01)), sg(cc))
    check(fc["contact"] and fc["front"] <= 3.75e-6 and fc["front_tip"] > 3.75e-6, f"circle front: {fc['front']:.3g} m to the apex circle is contact; the tip-point front {fc['front_tip']:.3g} m (> eps + h 3.75e-6) would miss it")
    # the outlet rule: a clot on daughter 1's side reaching 1 D0 short of an outlet placed between its 0.04 s and 0.05 s positions; Dg / rupture lines after the cut are not read
    pos = lambda t: [(-40e-6 + 1e-3 * t, 20e-6, 9e-6)]
    a1 = geo["outlets"][0][1]
    o1 = ((-40e-6 + 1e-3 * 0.045) + (9e-6 + D0) * a1[0], 20e-6 + (9e-6 + D0) * a1[1])
    near = {**geo, "outlets": [(o1, a1), geo["outlets"][1]]}
    def ochild(name):
        root = child(name, pos, qfn=lambda t: 0.02, rup_core=3, rup_from=0.05, t_end=0.06)
        # S34: the ruptured fraction is counted from tear events: one event (dStarBefore 0.5) at 0.03 s tearing 0.004 of the content at the
        # 0.04 s frame, one at 0.055 s that takes the 0.06 s fraction to 0.02; a PHASE_CLOT_RUPTURE line of 0.9 is NOT what is read
        cs = S.Case(root)
        con = {tt: sum(a * v for a, v in zip(cs.theta(S._tname(tt)), cs.V) if a > 0) for tt in (0.04, 0.06)}
        k = max(range(cs.n), key=lambda i: cs.theta(S._tname(0.04))[i])
        th1 = 0.004 * con[0.04] / (0.5 * cs.V[k])
        th2 = (0.02 * con[0.06] - 0.5 * th1 * cs.V[k]) / cs.V[k]
        with open(root / "log.phaseClotAxisymmetricFluid", "a") as f:
            f.write("".join(f"PHASE_CLOT_DAMAGE_DRIVER time={t!r} maxDg={d!r}\nPHASE_CLOT_RUPTURE time={t!r} rupturedContentFraction=0.9\n"
                            f"PHASE_CLOT_S23 time={t!r} step=1 events=1\nPHASE_CLOT_S23_EVENT time={t!r} step=1 cell={k} branch=stretch theta={th!r} "
                            f"dStarBefore={ds!r} d=1\n" for t, d, th, ds in ((0.03, 0.02, th1, 0.5), (0.055, 0.5, th2, 0.0))))
        return root
    oc = ochild("outlet")
    mo, wo = measures(oc, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sg(oc) | {"outlets": near["outlets"]})
    rule = mo["outlet_rule"]
    check(rule["t_reached"] == 0.05 and rule["t_cut"] == 0.04 and rule["excluded_frames"] == 2 and mo["t_end"] == 0.04 and mo["q_series"][-1][0] <= 0.04 + 1e-12,
          f"outlet rule: the 0.05 s frame is within 1 D0 of the outlet; frames 0.05 and 0.06 excluded ({rule['excluded_frames']}), t_end {mo['t_end']}, Q rows to {mo['q_series'][-1][0]}")
    check(mo["max_dg"] == 0.02 and math.isclose(mo["rupt_fraction_end"], 0.004, rel_tol=1e-9) and mo["core_rupt_cells_end"] == 0 and mo["core_rupt_cells_end_t"] == 0.04,
          f"outlet rule: maxDg {mo['max_dg']}, rupturedContentFraction {mo['rupt_fraction_end']} and the core cells flagged ({mo['core_rupt_cells_end']}, at {mo['core_rupt_cells_end_t']} s) are read to the cut only")
    mu, wu = measures(oc, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sg(oc))
    check(mu["outlet_rule"]["excluded_frames"] == 0 and mu["t_end"] == 0.06 and mu["max_dg"] == 0.5 and math.isclose(mu["rupt_fraction_end"], 0.02, rel_tol=1e-9) and mu["core_rupt_cells_end"] == 3,
          f"outlet rule negative: the real outlets (~6 D0 away) exclude nothing; t_end 0.06, maxDg 0.5, fraction 0.02, {mu['core_rupt_cells_end']} core cells flagged at 0.06 s")
    card = G._mca_card()
    wc, wu_ = (G.lt_verdict(card, x, "")["ymca"]["whole"] for x in (mo, mu))
    check(wc is True and wu_ is False, f"WHOLE through measures: whole at the cut ({wc}); uncut 0.02 and 3 core cells is not whole ({wu_})")
    # SQUEEZE: a clot 12 um (0.206 D0) above the parent axis moving 3e-3 m/s along x: daughter 1's front advances 3e-3 cos(42.9) t_tr / D0 = 0.2189 D0 per t_tr
    def sq(name, y, v):
        root = child(name, lambda t: [(-50e-6 + v * t, y, 9e-6)], t_end=0.03)
        mm, _ = measures(root, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sg(root))
        return mm, G.lt_verdict(card, mm, "")["ymca"]
    want = 3e-3 * a1[0] * G.PINS["t_tr_sim_s"] / D0
    ms_, ys_ = sq("sq", 12e-6, 3e-3)
    check(math.isclose(ms_["front_slope_D0_per_t_tr"][0], want, rel_tol=1e-9) and ms_["front_slope_D0_per_t_tr"][1] is None and abs(ms_["centroid_y_D0"] - 12e-6 / D0) < 0.01 and ys_["squeeze"] is True
          and ys_["squeeze_daughter"] == 1, f"SQUEEZE measured: daughter-1 front {ms_['front_slope_D0_per_t_tr'][0]:.6g} = {want:.6g} D0/t_tr, centroid {ms_['centroid_y_D0']:.4f} D0: SQUEEZE into daughter 1")
    check(sq("sq_slow", 12e-6, 1e-3)[1]["squeeze"] is False and sq("sq_axis", 4e-6, 3e-3)[1]["squeeze"] is False,
          "SQUEEZE negatives: the same clot at 1e-3 m/s (front 0.073 D0/t_tr) or 4 um off the axis (0.069 D0) is not a squeeze")
    hz = child("sq_stop", lambda t: [(-50e-6 + 3e-3 * min(t, 0.02), 12e-6, 9e-6)], t_end=0.05)
    mh_ = measures(hz, window_s=0.02, q0=Q0, outlet_d0=1.0, geo=sg(hz))[0]
    check(mh_["front_slope_D0_per_t_tr"][0] == 0.0 and G.lt_verdict(card, mh_, "")["ymca"]["front_stalled"], f"front slope over the final window only: a clot that moved to 0.02 s and rests through 0.03-0.05 s reads {mh_['front_slope_D0_per_t_tr'][0]} (all frames: > 0.1)")
    # the contact layer: body cells within 0.05 D0 of the apex circle carry lambda1 1.30, the rest of the body 1.10: the logged median is 0.30, the core's 0.10
    lc = child("layer", lambda t: [(cx, cy, r - 1e-6)], qfn=lambda t: 0.02, t_end=0.04)          # a body just inside the apex circle: fewer layer cells than either the band 0.05-0.1 D0 inside or the rest
    cl_ = S.Case(lc)
    for t_, nm_ in cl_.times:
        th_ = cl_.theta(nm_)
        if th_ is None or not (lc / nm_ / "be").is_file():
            continue
        lam = [1.30 if abs(math.hypot(p[0] - cx, p[1] - cy) - r) <= CONTACT_LAYER_D0 * D0 else 1.10 for p in cl_.C]
        S._foam(lc / nm_ / "be", "volSymmTensorField", "symmTensor", [(1 / x ** 2, 0.0, 0.0, x ** 2, 0.0, 1.0) for x in lam])
    ml, wl = measures(lc, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sg(lc))
    bf = ml["probe_detail"]["be_frames"]
    check(math.isclose(ml["contact_layer_median"], 0.30, rel_tol=1e-9) and bf[-1]["contact_layer_cells"] > 0 and math.isclose(ml["core_median_dlam_sealed"], 0.10, rel_tol=1e-9)
          and not any(f.startswith("contact") for f in G.lt_verdict(card, ml, "")["fails"]), f"contact_layer_median {ml['contact_layer_median']:.6g} = 0.30 over {bf[-1]['contact_layer_cells']} layer cells (the core reads 0.10); logged, not judged")
    mo_, wo_ = measures(child("layer_open", lambda t: [(cx + u[0] * (r + 4.5e-6), cy + u[1] * (r + 4.5e-6), 12e-6)], t_end=0.04), window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sg(lc))
    check(mo_["contact_layer_median"] is None and "not sealed" in wo_["contact_layer_median"] and "contact_layer_median" not in measures(ym, window_s=0.04, q0=Q0)[0],
          "contact_layer_median: an open vessel is NOT_MEASURED with the reason; a y_mm case carries no such key")
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        rc = (be_frame_check(lc, 0.02, card), be_frame_check(lc, 0.02, G._card()))
    check(rc == (1, 0), f"be-frame card check: core 0.10 FAILS the y_mca card's 0.065 (exit {rc[0]}) and passes a y_mm card's 0.19 (exit {rc[1]}): the card's line is the one read")
    # OI-109 (verification 10 of docket 20261112-0025): W11, K03b / K03c, O12
    w11 = child("w11", lambda t: [(-30e-6, 0.0, 9e-6)], qfn=lambda t: 0.02, rup_shell=3, rup_from=0.02, t_end=0.04)
    mw_ = measures(w11, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sg(w11))[0]
    nfl = sum(1 for x in S.read_scalar(w11 / S._tname(0.04) / "ruptured", S.Case(w11).n) if x > S.RUPT_LINE)
    check(nfl == 3 and mw_["core_rupt_cells_end"] == 0, f"W11: 3 SHELL cells flagged ruptured at 0.04 s ({nfl}) give core_rupt_cells_end {mw_['core_rupt_cells_end']} (core cells only; a body count gives 3)")
    c_ = S.Case(cc)
    nm_, th_ = S._tname(0.01), c_.theta(S._tname(0.01))
    f0 = frame_with(c_, nm_, th_, sg(cc))["front"]
    at = lambda tgt: frame_with(c_, nm_, th_, {**sg(cc), "apex": (cx, cy, r - (tgt - f0))})["contact"]       # front' = f0 + (r - r') = tgt
    check(at(3.4e-6) is True and at(4.0e-6) is False, "K03b/K03c: the contact line is eps + h = 3.75e-6 m from both sides: a front at 3.4e-6 m is contact (eps alone 3e-6 says no), 4.0e-6 m is not (2(eps + h) says yes)")
    o12 = child("o12", pos, qfn=lambda t: 0.02, t_end=0.06)
    (o12 / "log.phaseClotAxisymmetricFluid").write_text("".join(f"PHASE_CLOT_LAMBDA time={0.005 * k!r} step={k} G=7.41 clotCells=9 lambdaClot={2.0 if 0.005 * k <= 0.04 + 1e-9 else 7.0!r} lambdaDom=1\n" for k in range(1, 13)))
    m12 = measures(o12, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sg(o12) | {"outlets": near["outlets"]})[0]
    check(m12["outlet_rule"]["t_cut"] == 0.04 and m12["lambda_sealed"] == 2.0, f"O12: lambda rows after the outlet cut (0.04 s; 7.0 from 0.045 s) are not read: lambda_sealed {m12['lambda_sealed']} = 2.0")


def ymcu_self_test(tmp: Path, check, child, Q0: float) -> None:
    """design 2026-11-12-case-y-mcu section 4 / section 5 item 4 on this adapter: the y_mcu geometry (per-daughter widths, the bisector tip, the straight blocks) and its
    refusals; the three new measures (content in a daughter, the straight larger daughter, the daughter-body median with its 20% rule) and the core-rupture line, each with a
    fixture and a failing negative; the sealed lines scoped to frames whose content centroid is upstream of the tip. s262's synthetic grid (3168 cells)."""
    import hashlib
    import shutil
    D0 = S.PINNED["D0_m"]
    dic = HERE.parents[1] / "constant" / "yGate" / "mcu_blockMeshDict_Bp_L914"

    def mcu_root(name, fn=lambda j: None, text=None, src=dic):
        main = tmp / f"mcu_{name}"
        (main / "constant" / "yGate").mkdir(parents=True)
        dst = main / "constant" / "yGate" / src.name
        dst.write_text(text) if text is not None else shutil.copy(src, dst)
        root = main / "runs" / "MCU_S29"
        (root / "constant").mkdir(parents=True)
        j = {"geometry_sim": {"D0_m": D0, "node_m": [0.0, 0.0], "axes_deg": {"parent": 0.0, "d1": 42.9, "d2": -52.5}, "d1_over_D0": 0.875, "d2_over_D0": 0.5833},
             "mesh": {"blockMeshDict": f"constant/yGate/{src.name}", "blockMeshDict_sha256": hashlib.sha256(dst.read_bytes()).hexdigest(), "counts": {"nCells": 142860}},
             "plug": {"resolved_D0": {"tip_D0": 0.5689410281204572}}}
        fn(j)
        (root / "constant" / "yGate.json").write_text(json.dumps(j))
        (root / "constant" / "phaseClotProperties").write_text("skeletonVolumeFraction 0.45;\nepsilonC [0 1 0 0 0 0 0] 3e-06;\nnetworkCriticalStretch 1.55;\n")
        return root
    geo = check_geometry(mcu_root("ok"))
    (cx, cy, r), tb = geo["apex"], geo["tip_bisector"]
    check(geo["series"] == "y_mcu" and geo["n_cells"] == 142860 and abs(tb[0] / D0 - 0.56982) < 1e-5 and abs(tb[1] / D0 + 0.15659) < 1e-5 and abs(cx / D0 - 0.81894) < 1e-5
          and abs(cy / D0 + 0.17751) < 1e-5 and abs(geo["card"]["geometry"]["tip_m"][0] / D0 - 0.5689410281) < 1e-9,
          f"y_mcu adapter: bisector tip ({tb[0] / D0:.5f}, {tb[1] / D0:.5f}) D0 and centre ({cx / D0:.5f}, {cy / D0:.5f}) = Amendment 1.2's (0.56982, -0.15659), (0.81894, -0.17751); the Y_MCA least-x tip 0.568941 kept")
    import y_mca_mesh as MC
    v = MC.M._facts(dic.read_text())["v"]
    qi, qo, oi = [(v[i][2], v[i][3]) for i in (15, 14, 18)]                    # Qi1, Qo1, Oi1 (labels checked by shape_gate)
    ln = math.hypot(oi[0] - qi[0], oi[1] - qi[1])
    ax_, nx_ = ((oi[0] - qi[0]) / ln, (oi[1] - qi[1]) / ln), ((qo[0] - qi[0]) / 0.875 / D0, (qo[1] - qi[1]) / 0.875 / D0)
    area = sum(0.5 * abs(sum(q[j][0] * q[(j + 1) % 4][1] - q[(j + 1) % 4][0] * q[j][1] for j in range(4))) for q in geo["straight"])
    check(math.isclose(area, 0.875 * D0 * ln, rel_tol=1e-9) and len(geo["straight"]) == 2,
          f"straight larger daughter: Up3 + C3 cover {area / D0 ** 2:.6f} D0^2 = 0.875 D0 x the {ln / D0:.4f} D0 Qi1-Oi1 edge (daughter 1's straight blocks, read from the dictionary)")
    sgd = lambda root: {**geo, "n_cells": S.Case(root).n}
    g0 = child("mcu_grid", lambda t: [(-30e-6, 0.0, 9e-6)], t_end=0.01)
    C0 = S.Case(g0).C
    mine = {i for i, p in enumerate(C0) if in_quads(p, geo["straight"])}
    proj = {i for i, p in enumerate(C0) if 0.0 <= (p[0] - qi[0]) * ax_[0] + (p[1] - qi[1]) * ax_[1] <= ln and 0.0 <= (p[0] - qi[0]) * nx_[0] + (p[1] - qi[1]) * nx_[1] <= 0.875 * D0}
    check(mine == proj and len(mine) > 50, f"straight cells: {len(mine)} synthetic cells in the quads = the cells within [0, len] along daughter 1's axis and [0, 0.875 D0] across it from Qi1 ({len(proj)})")
    bad_arc = dic.read_text().replace("edges\n(\n", "edges\n(\n    arc 16 19 (2.4e-04 2.3e-04 0)\n", 1)
    for name, kw in (("widths 0.7937 / 0.7937 (y_mca's) on the y_mcu dictionary", dict(fn=lambda j: j["geometry_sim"].update(d1_over_D0=0.7937, d2_over_D0=0.7937))),
                     ("widths 0.88 / 0.5833 (no series)", dict(fn=lambda j: j["geometry_sim"].update(d1_over_D0=0.88))),
                     ("the bisector tip 0.56982 as plug tip_D0", dict(fn=lambda j: j["plug"]["resolved_D0"].update(tip_D0=0.56982))),
                     ("y_mcu widths on the y_mca dictionary", dict(src=HERE.parents[1] / "constant" / "yGate" / "mca_blockMeshDict_P1b_L914", fn=lambda j: j["mesh"]["counts"].update(nCells=140250))),
                     ("an arc on Up3's edge 16-19", dict(text=bad_arc))):
        try:
            check_geometry(mcu_root(name.replace(" ", "_").replace("/", "")[:40], **kw))
            check(False, f"a y_mcu geometry with {name} is refused")
        except Refused as e:
            check(True, f"a y_mcu geometry with {name} is refused: {str(e).split(': ', 1)[1][:90]}")
    card = G._mcu_card()
    mv = lambda root, gg=None, **kw: measures(root, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=gg or sgd(root), **kw)
    # (1) content in a daughter: two equal disks 40 cells apart, one past the tip on daughter 1's side, one in the parent: 0.5 / 0
    m1, w1 = mv(child("mcu_c1", lambda t: [(80e-6, 25e-6, 6e-6), (-20e-6, 25e-6, 6e-6)], t_end=0.02))
    c1 = m1["content_daughter_end"]
    k1 = S.Case(tmp / "mcu_c1")
    qq = k1.q("0.02", k1.theta("0.02"))
    qv = sum(a * b for a, b, p in zip(qq, k1.V, k1.C) if p[0] > tb[0] and p[1] > tb[1]) / sum(a * b for a, b in zip(qq, k1.V))
    check(abs(c1[0] - 0.5) < 1e-5 and c1[1] < 1e-5 and m1["content_daughter_end_t"] == 0.02 and abs(qv - 0.5) > 0.1,
          f"content in a daughter: [{c1[0]:.7f}, {c1[1]:.2e}] = [0.5, 0] (theta V); the literal q.V reading gives {qv:.3f} (the fluid share, 07 D1)")
    m2, _ = mv(child("mcu_c2", lambda t: [(80e-6, -30e-6, 6e-6)] if t < 0.015 else [(-20e-6, 25e-6, 6e-6)], t_end=0.02))
    check(m2["content_daughter_end"][1] < 1e-5 and m2["content_daughter_max"][1] > 0.99, f"content: judged at the last scored frame ({m2['content_daughter_end'][1]:.2e} in daughter 2), the max over frames logged ({m2['content_daughter_max'][1]:.6f})")
    m4 = mv(child("mcu_c4", lambda t: [(16e-6, 25e-6, 3e-6)], t_end=0.01))[0]["content_daughter_end"]
    m5 = mv(child("mcu_c5", lambda t: [(80e-6, -4.5e-6, 2e-6)], t_end=0.01))[0]["content_daughter_end"]
    check(m4[0] < 0.01 and m5[0] > 0.75 and m5[1] < 0.25, f"content: the tip's x (33.2 um) and y (-9.13 um) split, not the node's 0: a clot at x 16 um is upstream ({m4[0]:.2e}); one at y -4.5 um is daughter 1's ({m5[0]:.3f}, {m5[1]:.3f})")
    m3, _ = mv(child("mcu_c3", lambda t: [(80e-6, -30e-6, 6e-6)], t_end=0.02))
    r3 = G.lt_verdict(card, m3, "")["ymcu"]
    check(m3["content_daughter_end"][1] > 0.99 and "smaller_content_above" in r3["falsified_by"] and r3["predicted"]["smaller_content_below"] is False,
          f"content negative: {m3['content_daughter_end'][1]:.4f} of the content in daughter 2 falsifies the call (> 0.50, a RESULT: {r3['text']})")
    # (2)-(3) the daughter-body median over a clean synthetic straight block (x 45-115 um, |y| <= 50 um): lambda1 1.08 inside, 1.30 outside
    quad = [[(45e-6, -50e-6), (115e-6, -50e-6), (115e-6, 50e-6), (45e-6, 50e-6)]]
    gq = lambda root: {**sgd(root), "straight": quad}

    def med(name, disks, lam_in=1.08, t_end=0.04):
        root = child(name, lambda t: disks, t_end=t_end)
        cs = S.Case(root)
        for t_, nm_ in cs.times:
            if (root / nm_ / "be").is_file():
                li = lam_in(t_) if callable(lam_in) else lam_in
                S._foam(root / nm_ / "be", "volSymmTensorField", "symmTensor", [(1 / x ** 2, 0.0, 0.0, x ** 2, 0.0, 1.0) for x in (li if 45e-6 <= p[0] <= 115e-6 and abs(p[1]) <= 50e-6 else 1.30 for p in cs.C)])
        mm, ww = mv(root, gq(root))
        return mm, ww, G.lt_verdict(card, mm, "")
    ma, wa, ra = med("mcu_m1", [(80e-6, 0.0, 12e-6)])
    check(math.isclose(ma["daughter_median_dlam"], 0.08, rel_tol=1e-9) and ma["daughter_median_frames"] == 4 and not any(x.startswith("daughter_median") for x in ra["fails"]),
          f"daughter-body median: {ma['daughter_median_dlam']:.6g} = 0.08 over {ma['daughter_median_frames']} judged be frames, under 0.20")
    mb, wb, rb = med("mcu_m2", [(80e-6, 0.0, 12e-6)], lam_in=lambda t: 1.25 if t > 0.025 else 1.08)
    check(math.isclose(mb["daughter_median_dlam"], 0.25, rel_tol=1e-9) and any(x.startswith("daughter_median_dlam") for x in rb["fails"]) and rb["verdict"] == "FAIL",
          f"daughter-body median negative: 0.08 at 0.01-0.02 s, 0.25 from 0.03 s: any judged frame above 0.20 FAILS ({next((x for x in rb['fails'] if x.startswith('daughter_median')), None)})")
    share = lambda mm: mm["probe_detail"]["daughter_frames"][-1]["share"]
    mc_, wc_, rc_ = med("mcu_m3", [(80e-6, 0.0, 4e-6), (-30e-6, 0.0, 12e-6)])
    md_, wd_, rd_ = med("mcu_m4", [(80e-6, 0.0, 4e-6), (-30e-6, 0.0, 6e-6)])
    check(share(mc_) < 0.2 and mc_["daughter_median_dlam"] is None and mc_["daughter_median_frames"] == 0 and "daughter_median_dlam" in rc_["not_measured"] and "0.2" in wc_["daughter_median_dlam"],
          f"20% rule: {share(mc_):.3f} of the body in the straight daughter is NOT_MEASURED ({wc_['daughter_median_dlam'][:60]})")
    check(share(md_) >= 0.2 and math.isclose(md_["daughter_median_dlam"], 0.08, rel_tol=1e-9),
          f"20% rule: {share(md_):.3f} is judged, and the median is over the daughter's body cells only: 0.08 (the parent body's 0.30 is not read)")
    # (4) a core cell first flagged ruptured between two full writes while inside the straight larger daughter
    def crup(name, pos_, **kw):
        root = child(name, pos_, **kw)
        mm, _ = mv(root, gq(root))
        return mm, G.lt_verdict(card, mm, "")
    me_, re_ = crup("mcu_r1", lambda t: [(80e-6, 0.0, 15e-6)], rup_core=3, rup_from=0.04, t_end=0.06)
    pr_ = me_["probe_detail"]["daughter_core_rupt_pairs"]
    check(me_["daughter_core_rupt_new"] == 3 and [p[:3] for p in pr_] == [[0.02, 0.04, 3], [0.04, 0.06, 0]] and all(p[3] >= 3 for p in pr_) and not any(x.startswith("daughter_core_rupt") for x in re_["fails"])
          and re_["ymcu"]["daughter_core_rupt"] == {"new": 3, "pairs": pr_, "result": True},
          f"core rupture in the straight daughter (3.8): 3 core cells first flagged between the 0.02 s and 0.04 s full writes are a RESULT flag with the eligible count per pair, not a FAIL ({pr_})")
    for what, pos_, kw in (("carried in (the clot was upstream at the earlier write)", lambda t: [(-30e-6, 0.0, 15e-6)] if t < 0.03 else [(80e-6, 0.0, 15e-6)], dict(rup_core=3)),
                           ("shell cells only", lambda t: [(80e-6, 0.0, 15e-6)], dict(rup_shell=3))):
        mm, rr = crup("mcu_r_" + what.split()[0], pos_, rup_from=0.04, t_end=0.06, **kw)
        el_ = [p[3] for p in mm["probe_detail"]["daughter_core_rupt_pairs"]]
        check(mm["daughter_core_rupt_new"] == 0 and any(el_) and rr["ymcu"]["daughter_core_rupt"]["result"] is False, f"core rupture flag: {what} is 0 over eligible cells {el_}")
    mo_, ro_ = crup("mcu_r_core", lambda t: [(-30e-6, 0.0, 15e-6)], rup_core=3, rup_from=0.04, t_end=0.06)
    wo_ = measures(tmp / "mcu_r_core", window_s=0.04, q0=Q0, outlet_d0=1.0, geo=gq(tmp / "mcu_r_core"))[1]
    check(mo_["daughter_core_rupt_new"] is None and [p[3] for p in mo_["probe_detail"]["daughter_core_rupt_pairs"]] == [0, 0] and ro_["ymcu"]["daughter_core_rupt"]["result"] is None
          and "core at both writes" in wo_["daughter_core_rupt_new"], f"core rupture flag (3.8): core cells outside the straight daughter, 0 eligible in both pairs: NOT_MEASURED, not 0 ({str(wo_.get('daughter_core_rupt_new'))[:60]})")
    mn_, rn_ = crup("mcu_r_one", lambda t: [(80e-6, 0.0, 15e-6)], rup_core=3, t_end=0.02)
    check(mn_["daughter_core_rupt_new"] is None and rn_["ymcu"]["daughter_core_rupt"]["result"] is None and "daughter_core_rupt_new" not in rn_["not_measured"],
          "core rupture flag: one full write is NOT_MEASURED (result None), never 0; a RESULT, so not a judged line (3.8)")
    # the sealed lines judge only sealed frames whose content centroid is upstream of the tip (design L88); y_mca keeps judging every sealed frame
    def scope(name, x, gg):
        root = child(name, lambda t: [(x, 0.0, 9e-6)], qfn=lambda t: 0.02, t_end=0.04)
        cs = S.Case(root)
        for t_, nm_ in cs.times:
            if (root / nm_ / "be").is_file():
                S._foam(root / nm_ / "be", "volSymmTensorField", "symmTensor", [(1 / 1.1 ** 2, 0.0, 0.0, 1.1 ** 2, 0.0, 1.0)] * cs.n)
        return measures(root, window_s=0.04, q0=Q0, outlet_d0=1.0, geo=gg(root))
    mup, wup = scope("mcu_s_up", 20e-6, sgd)
    mdn, wdn = scope("mcu_s_dn", 50e-6, sgd)
    rup_, rdn_ = G.lt_verdict(card, mup, ""), G.lt_verdict(card, mdn, "")
    check(math.isclose(mup["core_median_dlam_sealed"], 0.10, rel_tol=1e-9) and any(x.startswith("core_median_dlam_sealed") for x in rup_["fails"]),
          "sealed scope: a sealed clot with its centroid 20 um (upstream of the 33.2 um tip): core median 0.10 > 0.065 FAILS")
    check(mdn["core_median_dlam_sealed"] is None and mdn["distal_strain"] is None and "downstream of the tip" in wdn["core_median_dlam_sealed"] and "core_median_dlam_sealed" in rdn_["not_measured"]
          and not any(x.startswith("core_median") for x in rdn_["fails"]), f"sealed scope negative: centroid at 50 um (downstream): NOT_MEASURED ({wdn['core_median_dlam_sealed'][:70]})")
    gmca = check_geometry(tmp / "mca_ok" / "runs" / "MCA_S29")
    mca_dn = measures(tmp / "mcu_s_dn", window_s=0.04, q0=Q0, outlet_d0=1.0, geo={**gmca, "n_cells": S.Case(tmp / "mcu_s_dn").n})[0]
    check(math.isclose(mca_dn["core_median_dlam_sealed"], 0.10, rel_tol=1e-9) and "series" not in mca_dn, "sealed scope: the same frames under y_mca's geometry are judged (0.10), as before")
    lam_ = (card["load"]["P_over_G0"]) * (1.0 - 0.02)                        # (P*/G0)(1 - Q/Q0) at the fixture's sealed Q/Q0 0.02
    lg_ = tmp / "mcu_s_dn" / "log.phaseClotAxisymmetricFluid"
    lg_.write_text(re.sub(r"lambdaClot=\S+", f"lambdaClot={lam_!r}", lg_.read_text()))
    mdl = measures(tmp / "mcu_s_dn", window_s=0.04, q0=Q0, outlet_d0=1.0, geo=sgd(tmp / "mcu_s_dn"))[0]
    mcl = measures(tmp / "mcu_s_dn", window_s=0.04, q0=Q0, outlet_d0=1.0, geo={**gmca, "n_cells": S.Case(tmp / "mcu_s_dn").n})[0]
    rdl = G.lt_verdict(card, mdl, "")
    check(mup["lambda_sealed"] is not None and "lambda_sealed_unscoped" not in mup["probe_detail"] and math.isclose(mdl["lambda_sealed"], lam_, rel_tol=1e-12)
          and mdl["lambda_sealed"] == mcl["lambda_sealed"] and mdl["core_median_dlam_sealed"] is None and not any(x.startswith("sealed Lambda") for x in rdl["fails"]) and "lambda_sealed" not in rdl["not_measured"],
          f"sealed Lambda on y_mcu (3.5): judged on every sealed log row, unscoped: centroid downstream of the tip (strain lines NOT_MEASURED), Lambda {mdl['lambda_sealed']} read as y_mca's {mcl['lambda_sealed']} and passes")
    rdn_l = G.lt_verdict(card, mdn, "")
    check(any(x.startswith("sealed Lambda") for x in rdn_l["fails"]) and rdn_l["verdict"] == "FAIL",
          f"sealed Lambda negative (3.5): the fixture's logged lambdaClot {mdn['lambda_sealed']} is not the balance {lam_:.3g}: FAILS on y_mcu, centroid downstream ({next((x for x in rdn_l['fails'] if x.startswith('sealed Lambda')), None)})")
    for what, fn in (("y_mcu measures with a y_mca card", lambda: G.lt_verdict(G._mca_card(), mup, "")), ("y_mca measures with a y_mcu card", lambda: G.lt_verdict(card, mca_dn, ""))):
        try:
            fn()
            check(False, f"lt_verdict refuses {what}")
        except G.Refused as e:
            check(True, f"lt_verdict refuses {what}: {str(e)[:80]}")

    plug_self_test(tmp, check, child, Q0, card, geo, sgd, gmca)


def plug_self_test(tmp: Path, check, child, Q0: float, card: dict, geo: dict, sgd, gmca: dict) -> None:
    """S33 plug_speed_ratio (S31 section 7; case design 2026-11-18 section 4 item 4): the geometry read off the real dictionaries (widths against y_mca_mesh.WIDTHS_D0), the ratio on synthetic
    frames at 1.04 (passes the 1.05 line) and 1.06 (FAILS), each NOT_MEASURED rule with its reason, a NaN, a frame whose body is in the other daughter, and y_mm / unreadable geometry."""
    import y_mca_mesh as MC
    D0, ub = S.PINNED["D0_m"], S.ST_UBAR["281"]
    for what, g_, ser in (("y_mcu", geo, "y_mcu"), ("y_mca", gmca, "y_mca")):
        pgr = g_["plug_geometry"]
        check("why" not in pgr and all(math.isclose(pgr[d]["width_m"], MC.WIDTHS_D0[ser][d] * D0, rel_tol=1e-9) and len(pgr[d]["quads"]) == 2 and math.isclose(math.hypot(*pgr[d]["axis"]), 1.0, rel_tol=1e-12) and pgr[d]["depth_m"] > 0 for d in (1, 2)),
              f"plug geometry ({what}): daughter widths {pgr[1]['width_m'] / D0:.4f} / {pgr[2]['width_m'] / D0:.4f} D0 = y_mca_mesh.WIDTHS_D0, two straight quads and a unit axis each, depth {pgr[1]['depth_m']:g} m")
    quad = [[(45e-6, -50e-6), (115e-6, -50e-6), (115e-6, 50e-6), (45e-6, 50e-6)]]
    far = [[(300e-6, 0.0), (310e-6, 0.0), (310e-6, 10e-6), (300e-6, 10e-6)]]
    W, DEP = 100e-6, 1e-6
    pg = {1: {"quads": quad, "axis": (1.0, 0.0), "width_m": W, "depth_m": DEP}, 2: {"quads": far, "axis": (1.0, 0.0), "width_m": W, "depth_m": DEP}}

    def pc(name, ratio, q1=0.5, q2=0.0, disks=((80e-6, 0.0, 12e-6),), vs_nan=False, pgx=None, t_end=0.02):
        """a clot whose Vs along daughter 1's axis is `ratio` times the mean speed (Q_1 / (W depth)); the outflows are q1 Q0 and q2 Q0 on both frames"""
        root = child(name, lambda t: list(disks), t_end=t_end)
        cs = S.Case(root)
        vm = q1 * Q0 / (W * DEP) if q1 > 0 else ub
        for t_, nm_ in cs.times:
            if (root / nm_ / "Vs").is_file():
                S._foam(root / nm_ / "Vs", "volVectorField", "vector", [(math.nan if vs_nan else ratio * vm, 0.0, 0.0) for i in range(cs.n)])
        S._dat(root, "outletFlux1", "orientedSum(phi)", [(0.0, q1 * Q0), (0.01, q1 * Q0), (0.02, q1 * Q0)])
        S._dat(root, "outletFlux2", "orientedSum(phi)", [(0.0, q2 * Q0), (0.01, q2 * Q0), (0.02, q2 * Q0)])
        mm, ww = measures(root, window_s=0.04, q0=Q0, outlet_d0=1.0, geo={**sgd(root), "plug_geometry": pg if pgx is None else pgx})
        return mm, ww, G.lt_verdict(card, mm, "")
    plug_fail = lambda rr: next((x for x in rr["fails"] if x.startswith("plug_speed_ratio")), None)
    m1, w1, r1 = pc("plug_104", 1.04)
    check(m1["plug_speed_ratio"] is not None and math.isclose(m1["plug_speed_ratio"], 1.04, rel_tol=1e-9) and plug_fail(r1) is None and r1["logged"]["plug_speed_ratio"] == m1["plug_speed_ratio"]
          and all(p["daughter"] == 1 for p in m1["probe_detail"]["plug_speed_pairs"] if p["ratio"] is not None),
          f"plug_speed_ratio 1.04 of daughter 1's mean speed: {m1['plug_speed_ratio']:.6g}, under 1.05: not a FAIL (the two frames, daughter 2 carries no body: not judged)")
    m2, w2, r2 = pc("plug_106", 1.06)
    check(math.isclose(m2["plug_speed_ratio"], 1.06, rel_tol=1e-9) and plug_fail(r2) is not None and r2["verdict"] == "FAIL", f"plug_speed_ratio negative: 1.06 > 1.05 FAILS ({plug_fail(r2)})")
    m2a, _w2a, r2a = pc("plug_1049", 1.049)       # S33 fix round 16: both sides of the 1.05 line, so a pin of 1.04 (1.049 would FAIL) or of 1.06 (1.051 would pass) fails here
    check(math.isclose(m2a["plug_speed_ratio"], 1.049, rel_tol=1e-9) and plug_fail(r2a) is None, f"plug_speed_ratio 1.049 (between 1.04 and 1.05): not a FAIL ({plug_fail(r2a)})")
    m2b, _w2b, r2b = pc("plug_1051", 1.051)
    check(math.isclose(m2b["plug_speed_ratio"], 1.051, rel_tol=1e-9) and plug_fail(r2b) is not None and r2b["verdict"] == "FAIL", f"plug_speed_ratio 1.051 (just above 1.05) FAILS ({plug_fail(r2b)})")
    m3, w3, r3 = pc("plug_flux", 1.06, q1=0.019)
    check(m3["plug_speed_ratio"] is None and "0.02 Q0" in w3["plug_speed_ratio"] and plug_fail(r3) is None and "plug_speed_ratio" not in r3["not_measured"],
          f"a daughter whose outflow is 0.019 Q0 (under 0.02): NOT_MEASURED with its reason, not judged, not INCOMPLETE ({w3['plug_speed_ratio'][:70]})")
    m3b = pc("plug_flux_ok", 1.06, q1=0.021)[0]
    check(m3b["plug_speed_ratio"] is not None and math.isclose(m3b["plug_speed_ratio"], 1.06, rel_tol=1e-9), f"the flux line brackets: 0.021 Q0 is judged ({m3b['plug_speed_ratio']})")
    m3c, w3c, _ = pc("plug_back", 1.06, q1=-0.3)
    check(m3c["plug_speed_ratio"] is None, "a daughter with a negative (inflow) flux is not judged: no divisor of the wrong sign")
    m4, w4, r4 = pc("plug_share", 1.06, disks=((80e-6, 0.0, 4e-6), (-30e-6, 0.0, 12e-6)))
    check(m4["plug_speed_ratio"] is None and "0.2" in w4["plug_speed_ratio"] and plug_fail(r4) is None, f"under 20% of the body in the daughter's blocks: NOT_MEASURED ({w4['plug_speed_ratio'][:60]})")
    m5, w5, r5 = pc("plug_swap", 1.06, q1=0.5, q2=0.5, disks=((80e-6, 0.0, 12e-6),), pgx={1: pg[2], 2: pg[1]})
    check(math.isclose(m5["plug_speed_ratio"], 1.06, rel_tol=1e-9) and all(p["daughter"] == 2 for p in m5["probe_detail"]["plug_speed_pairs"] if p["ratio"] is not None),
          "the daughters are not interchangeable: with the quads swapped the body is judged against daughter 2's flux")
    m5b = pc("plug_swapflux", 1.06, q1=0.5, q2=0.0, pgx={1: pg[2], 2: pg[1]})[0]
    check(m5b["plug_speed_ratio"] is None, "swapped daughters, daughter 2's outflow 0: the body (in daughter 2's blocks) has no flux to be compared with: NOT_MEASURED")
    m6, w6, r6 = pc("plug_nan", 1.0, vs_nan=True)
    check(m6["plug_speed_ratio"] is not None and not math.isfinite(m6["plug_speed_ratio"]) and plug_fail(r6) is not None and "not finite" in plug_fail(r6),
          f"a NaN Vs in the daughter's body cells reaches the verdict as not finite and FAILS, never dropped ({plug_fail(r6)})")
    mr, wr, rr = pc("plug_nogeo", 1.06, pgx={"why": "ValueError: test"})
    check(mr["plug_speed_ratio"] is None and "could not be read" in wr["plug_speed_ratio"] and plug_fail(rr) is None, "an unreadable daughter geometry: NOT_MEASURED with the reason, the case is still scored")
    mnq = measures(tmp / "plug_104", window_s=0.04, q0=None, outlet_d0=1.0, geo={**sgd(tmp / "plug_104"), "plug_geometry": pg})[0]
    check(mnq["plug_speed_ratio"] is None, "no Q0 (no card): NOT_MEASURED")
    mm_ = measures(tmp / "mcu_s_dn", window_s=0.04, q0=Q0, outlet_d0=1.0, geo={**gmca, "n_cells": S.Case(tmp / "mcu_s_dn").n})[0]
    check(mm_["plug_speed_ratio"] is None and "plug_speed_ratio" not in G.lt_verdict(G._mca_card(), mm_, "")["fails"], "a case with no outletFlux tables: NOT_MEASURED, no crash")
    ymm = G.lt_verdict(G._card(), {"q_series": [[0.0, -Q0], [0.01, -Q0]], "t_end": 0.01}, "")
    check("plug_speed_ratio" not in ymm["logged"], "a y_mm verdict carries no plug_speed_ratio key (unchanged key for key)")
    nan_v = G.lt_verdict(card, {**m1, "plug_speed_ratio": math.nan}, "")
    check(plug_fail(nan_v) is not None and "not finite" in plug_fail(nan_v), f"plug_speed_ratio NaN FAILS ({plug_fail(nan_v)})")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("case", nargs="?")
    ap.add_argument("--out")
    ap.add_argument("--window-s", type=float, help="the final window [s]; default 2 t_tr")
    ap.add_argument("--card", help="the filled scorer card: its drive.Q0_m3_s defines 'sealed' (Q/Q0 <= 0.05) for core_median_dlam_sealed, distal_strain and core_rupt_cells_while_sealed; without it they are NOT_MEASURED")
    ap.add_argument("--be-frame", type=float, help="judge ONE written be frame of CASE (any series; epsilonC checked) on --card's two card-driven lines (core median, distal band): the W_281 card check")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.case:
        ap.error("a case directory (or --self-test)")
    try:
        card = G.load_card(json.loads(Path(a.card).read_text())) if a.card else None
        if a.be_frame is not None:
            return be_frame_check(Path(a.case), a.be_frame, card)
        q0 = abs(G.load_card(card, need=("drive.Q0_m3_s",))["drive"]["Q0_m3_s"]) if card else None
        y = G.limits(card)["ymca"] if card else None
        m, why = measures(Path(a.case), a.window_s, q0, outlet_d0=y["outlet_rule_d0"] if y else None)
    except (Refused, G.Refused, S.Refused, FileNotFoundError, ValueError) as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2
    if a.out:
        Path(a.out).write_text(json.dumps(m, indent=1))
    print(report(m, why))
    return 0


if __name__ == "__main__":
    sys.exit(main())
