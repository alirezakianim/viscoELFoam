#!/usr/bin/env python3
"""The LENGTHENED measured-angle Y of the Y_MCA series (design research/designs/2026-11-12-case-y-mca-stiff-clot.md section 2 and section 5 item 1): the pinned
unlengthened dictionary constant/yGate/mca_blockMeshDict_P1b_h1 (the na06 15-block blocking of shape P1b: deflections +42.9 / -52.5 deg, both daughters 0.7937 D0,
apex radius 0.25 D0, fillets 1.0 D0, 77,150 cells; the same 52 labelled vertices and 15 labelled blocks as YS794) with the parent lengthened to 9.14 D0 upstream of the
node and each outlet 2 D0 longer, as y_mm_mesh.py does for YS794. The one difference: the two daughters' outlet blocks differ in length and cell count (224 / 215 rows
along d1 / d2), which y_mm_mesh.derive refuses (L106-107), so each daughter here gets its own row count in its own pinned cell size. y_mm_mesh.py is not changed.
NO TOPOLOGY CHANGE and nothing near the junction moves: only vertices 0-3 (+26-29) slide along -x and 17-19 / 23-25 (+z copies) along their own daughter axis; only the
cell counts of Up0 Ce0 Lo0 (parent), Up3 C3 (d1) and C4 Lo3 (d2) change. The added cells are the pinned sizes: smooth, zero slope at each join, monotonic, none inverted.

THE SHAPE GATE (shape_gate): the daughter axes read off the outlet block edges Qx -> Ox are +42.9 and -52.5 deg from the parent axis to within ANGLE_TOL_DEG, both
daughter widths |Oo - Oi| are W_D0 D0, the parent is D0 wide and centred on y = 0, and the two daughter centrelines cross the parent axis at one node (x = 0) to within
NODE_TOL_D0. A 1 deg change of either deflection is a negative that must be refused.
Y_MCU (design research/designs/2026-11-12-case-y-mcu-unequal-daughters.md section 5 item 1, Amendment 1.1): the same blocking and lengthening on the pinned
constant/yGate/mcu_blockMeshDict_Bp_h1 (numerics 01 case Bp_s, 88 / 58 cells across); its daughters are held per series in WIDTHS_D0 and each is checked against its
own width; a 1% change of either width is a negative that must be refused. y_mca's widths, header and dictionaries are unchanged.

    y_mca_mesh.py derive <pinned dictionary> <out dictionary> [y_mca]   stdlib: writes the lengthened dictionary, prints its facts (JSON)
    y_mca_mesh.py verify <pinned dictionary> <lengthened dictionary> [y_mca]   stdlib: re-derive, verify_pair, shape_gate on both, then every NEGATIVE (each must be refused);
                                                                       exit 0 / 1 (the series names the widths and the header; y_mca when absent)
    y_mca_mesh.py build  <lengthened dictionary> <out dir>             numpy + scipy (/usr/local/bin/python3): the replica arrays mca_*_ref and mca_facts (y_saddle_mesh.replica)
    y_mca_mesh.py coarsen <lengthened dictionary> <out dictionary>      stdlib: Y_MCA_2H (below), every hex count n -> ceil(n/2), prints its facts (JSON)
    y_mca_mesh.py verify-coarse <lengthened dictionary> <coarse dictionary>   stdlib: re-coarsen, verify_coarse, conformal, shape_gate, then every COARSE NEGATIVE; exit 0 / 1

Y_MCA_2H (design research/designs/2026-12-11-case-oi160-h-2h.md Rev 1 section 2, R2.2; docket research/investigations/20261211-1750-case-oi160-h-2h/): the pinned lengthened
dictionary mca_blockMeshDict_P1b_L914 with EVERY hex count n -> ceil(n/2) (z stays 1): vertices, polyLine/arc edges, patches and gradings (all simpleGrading (1 1 1)) kept byte for
byte, so nothing moves and no topology changes; equal source counts give equal new counts, so every shared edge stays conformal (conformal() checks every edge two blocks share).
140,250 -> 35,967 cells. Negatives (each must be refused): a non-conformal pair (one shared count changed), floor instead of ceil on one block, a vertex moved, a 1 deg deflection.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import y_mm_mesh as M  # noqa: E402  (the labelled-dictionary parser and the vertex / block maps; unchanged)

D0_M = M.D0_M
PARENT_D0 = 9.14                                  # design 2026-11-12 section 5 item 1: "the parent 9.14 D0 and the outlets lengthened as y_mm"
OUTLET_EXTRA_D0 = 2.0
DEFLECTIONS_DEG = {1: 42.9, 2: -52.5}             # design section 2 (source 164 Table 3, split in the ratio of the measured supplements)
W_D0 = 0.7937                                     # 2^(-1/3) = 0.79370 to the 4 digits the priced shape used (probes/na02_batch.sh YW=0.7937)
ANGLE_TOL_DEG = 0.05                              # 1/20 of the 1 deg negative; the written vertices carry 13 digits (angle error ~1e-9 deg)
NODE_TOL_D0 = 1e-6
WIDTHS_D0 = {"y_mca": {1: W_D0, 2: W_D0}}    # the coarsened Y of coarsen() below has the same widths (verify_coarsened reads the y_mca entry; its own series, y_mca_2h, retired 2026-12-15: revive it with its row)        # per series; y_mcu (d1 0.8750 / d2 0.5833 D0, design 2026-11-12-case-y-mcu Amendment 1.1) retired with its children: revive it with its row
WIDTH_NEGATIVE_REL = 0.01                         # design section 5 item 1: a 1% change of either width is refused (the gate's 1e-6 D0 is 1/5800 of it)
DAUGHTER_BLOCKS = {1: ("Up3", "C3"), 2: ("C4", "Lo3")}
NAMES = {14: "Qo1", 15: "Qi1", 16: "Qx1", 17: "Oo1", 18: "Oi1", 19: "Ox1", 20: "Qo2", 21: "Qi2", 22: "Qx2", 23: "Oo2", 24: "Oi2", 25: "Ox2",
         0: "It", 1: "Id", 2: "Ia", 3: "Ib", 4: "Pt", 7: "Pd"}
HEADER = ("/* Y_MCA: the pinned measured-angle Y (mca_blockMeshDict_P1b_h1) with the parent lengthened to {parent} D0 upstream of the node and each outlet {extra} D0 longer\n"
          "   (design research/designs/2026-11-12-case-y-mca-stiff-clot.md section 5 item 1). Written by scripts/y_gate/y_mca_mesh.py derive; vertices 0-3/26-29 slide along -x by\n"
          "   {nx} cells of {dx:.6e} m; daughter 1 (+{th1} deg) slides {ns1} cells of {ds1:.6e} m, daughter 2 ({th2} deg) {ns2} cells of {ds2:.6e} m; the cell counts of\n"
          "   Up0 Ce0 Lo0 ({npar}), Up3 C3 ({n1}) and C4 Lo3 ({n2}) change accordingly. Nothing else differs from the pinned dictionary. */\n")
HEADERS = {"y_mca": HEADER}


def _labels(v: dict) -> None:
    bad = {i: (v[i][1], n) for i, n in NAMES.items() if v[i][1] != n}
    if bad:
        raise ValueError(f"vertex labels differ from the YS794 numbering the slides assume: {bad}")


def _daughter(v: dict, b: dict, d: int) -> dict:
    """axis (unit), edge length and per-cell size of daughter d's outlet blocks, the three Q->O edges checked parallel and equal"""
    dirs = []
    for vid in M.OUTLET_VERTS[d][:3]:
        root = M.OUTLET_ROOT[vid]
        ax = (v[vid][2] - v[root][2], v[vid][3] - v[root][3])
        ln = math.hypot(*ax)
        dirs.append((ax[0] / ln, ax[1] / ln, ln))
    for dd in dirs[1:]:
        if abs(dd[0] - dirs[0][0]) > 1e-9 or abs(dd[1] - dirs[0][1]) > 1e-9 or abs(dd[2] - dirs[0][2]) > 1e-12:
            raise ValueError(f"daughter {d}: the three outlet block edges are not parallel and equal ({dirs})")
    n = {b[nm][1] for nm in DAUGHTER_BLOCKS[d]}
    if len(n) != 1:
        raise ValueError(f"daughter {d}: {DAUGHTER_BLOCKS[d]} disagree on the cells along the daughter")
    n = n.pop()
    return {"axis": (dirs[0][0], dirs[0][1]), "len": dirs[0][2], "n": n, "ds": dirs[0][2] / n}


def derive(src: str, d0_m: float = D0_M, parent_d0: float = PARENT_D0, extra_d0: float = OUTLET_EXTRA_D0, series: str = "y_mca") -> tuple[str, dict]:
    f = M._facts(src)
    v, b, lines = f["v"], f["b"], list(f["lines"])
    _labels(v)
    touched = set(M.INLET_VERTS) | set(M.OUTLET_VERTS[1]) | set(M.OUTLET_VERTS[2])
    if touched & M._edge_vertices(src):
        raise ValueError(f"a curved edge ends on a vertex that slides ({sorted(touched & M._edge_vertices(src))})")
    x_in, x_pt = v[0][2], v[4][2]
    n_par = b["Up0"][1]
    if not (b["Ce0"][1] == n_par == b["Lo0"][1]):
        raise ValueError("Up0, Ce0, Lo0 must carry the same number of cells along the parent")
    dx = (x_pt - x_in) / n_par
    nx = round((parent_d0 * d0_m - abs(x_in)) / dx)
    x_new = x_in - nx * dx
    dau = {d: _daughter(v, b, d) for d in (1, 2)}
    ns = {d: round(extra_d0 * d0_m / dau[d]["ds"]) for d in (1, 2)}

    def put(i: int, x: float, y: float, z: float):
        n, name, _x, _y, _z = v[i]
        m = M.VERT_RE.match(lines[n])
        lines[n] = f"{m.group(1)}({x:.12e} {y:.12e} {z:.6e}){m.group(5)}"
    for i in M.INLET_VERTS:
        put(i, x_new, v[i][3], v[i][4])
    for d, vs in M.OUTLET_VERTS.items():
        a, step = dau[d]["axis"], ns[d] * dau[d]["ds"]
        for vid in vs:
            put(vid, v[vid][2] + step * a[0], v[vid][3] + step * a[1], v[vid][4])
    for names, add in ((M.PARENT_BLOCKS, nx), (DAUGHTER_BLOCKS[1], ns[1]), (DAUGHTER_BLOCKS[2], ns[2])):
        for name in names:
            n, i, j, k = b[name]
            m = M.BLOCK_RE.match(lines[n])
            lines[n] = f"{m.group(1)}({i + add} {j} {k}){m.group(5)}"
    text = "\n".join(lines)
    end = text.index("*/") + 2
    head = HEADERS[series].format(parent=parent_d0, extra=extra_d0, nx=nx, dx=dx, th1=DEFLECTIONS_DEG[1], th2=DEFLECTIONS_DEG[2], ns1=ns[1], ds1=dau[1]["ds"],
                         ns2=ns[2], ds2=dau[2]["ds"], npar=f"{n_par} -> {n_par + nx}", n1=f"{dau[1]['n']} -> {dau[1]['n'] + ns[1]}",
                         n2=f"{dau[2]['n']} -> {dau[2]['n'] + ns[2]}")
    text = head + text[end:].lstrip("\n")
    across = {1: b["Up3"][2] + b["C3"][2], 2: b["C4"][2] + b["Lo3"][2]}
    facts = {"dx_m": dx, "n_added_parent": nx, "inlet_x_m": x_new, "inlet_x_D0": x_new / d0_m, "parent_cells_along": n_par + nx,
             "ds_m": [dau[1]["ds"], dau[2]["ds"]], "n_added_outlet": [ns[1], ns[2]], "outlet_cells_along": [dau[1]["n"] + ns[1], dau[2]["n"] + ns[2]],
             "outlet_extra_D0": [ns[d] * dau[d]["ds"] / d0_m for d in (1, 2)], "axes": {str(d): list(dau[d]["axis"]) for d in (1, 2)},
             "cells_added": nx * sum(b[n][2] for n in M.PARENT_BLOCKS) + ns[1] * across[1] + ns[2] * across[2]}
    return text, facts


def shape_gate(text: str, d0_m: float = D0_M, widths: dict | None = None) -> dict:
    """The measured-angle shape read off the dictionary text (module docstring); raises ValueError on the first clause that fails. widths {1: W1, 2: W2} in D0 (y_mca's when None)."""
    widths = WIDTHS_D0["y_mca"] if widths is None else widths
    f = M._facts(text)
    v, b = f["v"], f["b"]
    _labels(v)
    got = {}
    for d in (1, 2):
        a = _daughter(v, b, d)["axis"]
        th = math.degrees(math.atan2(a[1], a[0]))
        if abs(th - DEFLECTIONS_DEG[d]) > ANGLE_TOL_DEG:
            raise ValueError(f"daughter {d} is deflected {th:.4f} deg, not {DEFLECTIONS_DEG[d]} deg (+-{ANGLE_TOL_DEG})")
        o, i = M.OUTLET_VERTS[d][0], M.OUTLET_VERTS[d][1]                 # Oo, Oi
        w = math.hypot(v[o][2] - v[i][2], v[o][3] - v[i][3]) / d0_m
        if abs(w - widths[d]) > 1e-6:
            raise ValueError(f"daughter {d} is {w:.7f} D0 wide, not {widths[d]}")
        # the centreline through the outlet mid-point along the axis crosses y = 0 at the node x = 0
        mx, my = 0.5 * (v[o][2] + v[i][2]), 0.5 * (v[o][3] + v[i][3])
        x0 = (mx - my * a[0] / a[1]) / d0_m
        if abs(x0) > NODE_TOL_D0:
            raise ValueError(f"daughter {d}'s centreline crosses the parent axis at x = {x0:.3e} D0, not at the node x = 0")
        got[d] = {"deflection_deg": th, "width_D0": w, "node_x_D0": x0}
    for top, bot in ((0, 1), (4, 7)):
        if abs((v[top][3] - v[bot][3]) / d0_m - 1.0) > 1e-9 or abs(v[top][3] + v[bot][3]) / d0_m > 1e-9:
            raise ValueError(f"the parent at vertices {top}/{bot} is not 1 D0 wide and centred on y = 0")
    got["between_daughters_deg"] = got[1]["deflection_deg"] - got[2]["deflection_deg"]
    return got


def verify_pair(src: str, new: str, d0_m: float = D0_M, parent_d0: float = PARENT_D0, extra_d0: float = OUTLET_EXTRA_D0) -> dict:
    a, b_ = M._facts(src), M._facts(new)
    va, vb, ba, bb = a["v"], b_["v"], a["b"], b_["b"]
    moved = set(M.INLET_VERTS) | set(M.OUTLET_VERTS[1]) | set(M.OUTLET_VERTS[2])
    for i in va:
        if i not in moved and va[i][2:] != vb[i][2:]:
            raise ValueError(f"vertex {i} {va[i][1]} moved but is not one of the sliding vertices")
    def body(t):
        ls = t.split("\n")
        return [x for x in ls[next(k for k, x in enumerate(ls) if "*/" in x) + 1:] if x.strip()]
    la, lb = body(src), body(new)
    if len(la) != len(lb):
        raise ValueError(f"the line count differs ({len(la)} vs {len(lb)}): a topology edit")
    changing = M.PARENT_BLOCKS + DAUGHTER_BLOCKS[1] + DAUGHTER_BLOCKS[2]
    for x, y in zip(la, lb):
        if x == y:
            continue
        mv_a, mv_b = M.VERT_RE.match(x), M.VERT_RE.match(y)
        bl_a, bl_b = M.BLOCK_RE.match(x), M.BLOCK_RE.match(y)
        if mv_a and mv_b and int(mv_a.group(6)) in moved and mv_a.group(7) == mv_b.group(7):
            continue
        if bl_a and bl_b and bl_a.group(6) == bl_b.group(6) in changing and bl_a.group(1) == bl_b.group(1) and bl_a.group(3, 4) == bl_b.group(3, 4):
            continue
        raise ValueError(f"an unexpected line difference: {x.strip()[:90]!r} vs {y.strip()[:90]!r}")
    dx_a = (va[4][2] - va[0][2]) / ba["Up0"][1]
    dx_b = (vb[4][2] - vb[0][2]) / bb["Up0"][1]
    if any(not math.isclose(vb[i][2], vb[0][2], abs_tol=1e-18) for i in M.INLET_VERTS):
        raise ValueError("the inlet vertices do not share one x")
    if any(va[i][3:] != vb[i][3:] for i in M.INLET_VERTS):
        raise ValueError("an inlet vertex moved in y or z")
    if not vb[0][2] < va[0][2]:
        raise ValueError("the inlet did not move upstream")
    if not math.isclose(dx_a, dx_b, rel_tol=1e-9):
        raise ValueError(f"the parent cell size changed: {dx_a:.9e} -> {dx_b:.9e} m")
    if not all(bb[n][1] > ba[n][1] and bb[n][2:] == ba[n][2:] for n in M.PARENT_BLOCKS) or len({bb[n][1] for n in M.PARENT_BLOCKS}) != 1:
        raise ValueError("the parent blocks must gain one common number of cells along x and keep their cross-parent counts")
    got_d0 = abs(vb[0][2]) / d0_m
    if abs(got_d0 - parent_d0) > 0.5 * dx_b / d0_m + 1e-9:
        raise ValueError(f"the parent is {got_d0:.4f} D0 long, not {parent_d0} D0 (to within half a cell)")
    out = {"parent_D0": got_d0, "dx_m": dx_b, "inlet_x_m": vb[0][2], "outlet_extra_D0": [], "ds_m": []}
    for d, vs in M.OUTLET_VERTS.items():
        shifts = [(vb[vid][2] - va[vid][2], vb[vid][3] - va[vid][3]) for vid in vs]
        L = math.hypot(*shifts[0])
        if not L > 0.0:
            raise ValueError(f"daughter {d}: the outlet was not lengthened")
        if any(abs(s[0] - shifts[0][0]) > 1e-15 or abs(s[1] - shifts[0][1]) > 1e-15 for s in shifts):
            raise ValueError(f"daughter {d}: the outlet vertices were not displaced by one common vector")
        da, db = _daughter(va, ba, d), _daughter(vb, bb, d)
        cr = (shifts[0][0] * da["axis"][1] - shifts[0][1] * da["axis"][0]) / L
        if abs(cr) > 1e-9:
            raise ValueError(f"daughter {d}: the outlet displacement is off the daughter axis (sin angle {cr:.3e})")
        if any(vb[i][4] != va[i][4] for i in vs):
            raise ValueError(f"daughter {d}: an outlet vertex moved in z")
        if not math.isclose(da["ds"], db["ds"], rel_tol=1e-9):
            raise ValueError(f"daughter {d}: the outlet cell size changed: {da['ds']:.9e} -> {db['ds']:.9e} m")
        if abs(L / d0_m - extra_d0) > 0.5 * db["ds"] / d0_m + 1e-9:
            raise ValueError(f"daughter {d}: lengthened by {L / d0_m:.4f} D0, not {extra_d0} D0 (to within half a cell)")
        out["outlet_extra_D0"].append(L / d0_m)
        out["ds_m"].append(db["ds"])
    return out


def _negatives(src: str, new: str, widths: dict | None = None) -> list:
    """(label, check, mutated text): verify_pair(src, text) or shape_gate(text) must refuse each."""
    f = M._facts(new)
    lines, v, b = f["lines"], f["v"], f["b"]
    sv = M._facts(src)["v"]

    def edit(fn):
        ls = list(lines)
        fn(ls)
        return "\n".join(ls)

    def put(ls, i, x, y):
        n, name, _x, _y, z = v[i]
        m = M.VERT_RE.match(ls[n])
        ls[n] = f"{m.group(1)}({x:.12e} {y:.12e} {z:.6e}){m.group(5)}"

    def rotate(d, deg):
        """daughter d's Q and O vertices (and z copies) rotated by deg about the node (0, 0): the daughter deflected deg more, junction untouched otherwise"""
        c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
        ids = [i for i, (_n, nm, *_r) in v.items() if nm[0] in "QO" and nm[-1] == str(d)]
        return lambda ls: [put(ls, i, c * v[i][2] - s * v[i][3], s * v[i][2] + c * v[i][3]) for i in ids]

    def cnt(name, add):
        def fn(ls):
            n, i, j, k = b[name]
            m = M.BLOCK_RE.match(ls[n])
            ls[n] = f"{m.group(1)}({i + add} {j} {k}){m.group(5)}"
        return fn

    def widen(d, rel):
        """daughter d's outer side (Qo, Oo and z copies) moved along the outward normal by rel x its width: the axis is unchanged, the width is (1 + rel) W"""
        o, i = M.OUTLET_VERTS[d][0], M.OUTLET_VERTS[d][1]
        nx_, ny_ = v[o][2] - v[i][2], v[o][3] - v[i][3]
        ids = [k for k, (_n, nm, *_r) in v.items() if nm in (f"Qo{d}", f"Oo{d}")]
        return lambda ls: [put(ls, k, v[k][2] + rel * nx_, v[k][3] + rel * ny_) for k in ids]
    neg = [(f"daughter {d} width {'+' if s > 0 else '-'}{100 * WIDTH_NEGATIVE_REL:g}%", "shape", edit(widen(d, s * WIDTH_NEGATIVE_REL))) for d in (1, 2) for s in (1, -1)] + [
        ("daughter 1 deflected +1 deg (43.9)", "shape", edit(rotate(1, +1.0))),
        ("daughter 1 deflected -1 deg (41.9)", "shape", edit(rotate(1, -1.0))),
        ("daughter 2 deflected 1 deg more (-53.5)", "shape", edit(rotate(2, -1.0))),
        ("daughter 2 deflected 1 deg less (-51.5)", "shape", edit(rotate(2, +1.0))),
        ("inlet past the junction (an inverted parent block)", "pair", edit(lambda ls: [put(ls, i, v[i][2] + 9.14 * D0_M + 1e-3, v[i][3]) for i in M.INLET_VERTS])),
        ("one inlet vertex 1 um off the others in x", "pair", edit(lambda ls: put(ls, 0, v[0][2] - 1e-6, v[0][3]))),
        ("Ce0 one cell longer than Up0 and Lo0", "pair", edit(cnt("Ce0", 1))),
        ("outlet vertex 19 0.25 um off the daughter axis", "pair", edit(lambda ls: put(ls, 19, v[19][2], v[19][3] + 2.5e-7))),
        ("daughter 2 left at the pinned length", "pair", edit(lambda ls: [put(ls, i, sv[i][2], sv[i][3]) for i in M.OUTLET_VERTS[2]])),
        ("C3 one cell longer than Up3 (daughter 1 blocks disagree)", "pair", edit(cnt("C3", 1))),
        ("Lo3 given daughter 1's row count (the y_mm equal-count rule applied)", "pair", edit(cnt("Lo3", b["Up3"][1] - b["Lo3"][1]))),
        ("a hex block deleted", "pair", edit(lambda ls: ls.__delitem__(b["Lo3"][0]))),
    ]
    return neg


def verify(src_path: str, new_path: str, series: str = "y_mca") -> int:
    src, new = Path(src_path).read_text(), Path(new_path).read_text()
    widths = WIDTHS_D0[series]
    rederived, _facts = derive(src, series=series)
    if rederived != new:
        print("FAIL: the lengthened dictionary is not what derive() writes from the pinned one (hand edit?)")
        return 1
    print(f"verify_pair: ok {json.dumps(verify_pair(src, new))}")
    print(f"shape_gate (pinned): ok {json.dumps(shape_gate(src, widths=widths))}")
    print(f"shape_gate (lengthened): ok {json.dumps(shape_gate(new, widths=widths))}")
    bad = 0
    for label, kind, mut in _negatives(src, new, widths):
        try:
            shape_gate(mut, widths=widths) if kind == "shape" else verify_pair(src, mut)
        except (ValueError, KeyError, StopIteration, IndexError) as e:
            print(f"negative refused ({kind}): {label}: {str(e)[:110]}")
        else:
            print(f"NEGATIVE ACCEPTED (the validator cannot fail): {label}")
            bad += 1
    return 1 if bad else 0


def build(new_path: str, out_dir: str) -> dict:
    """numpy + scipy: the replica arrays beside the dictionary (y_saddle_mesh.replica), named mca_*."""
    import numpy as np
    import y_saddle_mesh as sm
    r = sm.replica(new_path)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pre, suffix = Path(new_path).name.split("_blockMeshDict_")          # mca_ (y_mca) or mcu_ (y_mcu)
    np.save(out / f"{pre}_points_ref_2d_{suffix}.npy", r["points"])
    np.save(out / f"{pre}_cells_ref_2d_{suffix}.npy", r["centres"])
    np.save(out / f"{pre}_wall_ref_2d_{suffix}.npy", r["wall"])
    np.save(out / f"{pre}_quads_ref_2d_{suffix}.npy", r["cells"].astype(np.float64))
    c = r["counts"]
    facts = {"nPoints": c["nPoints"], "nCells": c["nCells"], "nFaces": c["nFaces"], "nInternalFaces": c["nInternalFaces"],
             "patches": {k: v[1] for k, v in c["patches"].items()}, "outlet_faces": r["outlet_split"],
             "non_orth_max_deg": float(r["metrics"]["nomax"]), "skew_max": float(r["metrics"]["skmax"]),
             "points_ref_n": int(len(r["points"])), "area_min_m2": float(r["area"].min()), "area_max_m2": float(r["area"].max()), "inward_faces": len(c["inward"])}
    (out / f"{pre}_facts_{suffix}.json").write_text(json.dumps(facts, indent=1) + "\n")
    return facts


COARSEN_FACTOR = 2                                # design 2026-12-11-case-oi160-h-2h.md section 2: n -> ceil(n/2) ("coarser allowed, never finer", BRIEF D1/D5)
COARSE_HEADER = ("/* Y_MCA_2H: the pinned lengthened measured-angle Y (mca_blockMeshDict_P1b_L914) with every hex count n -> ceil(n/{f}) (design\n"
                 "   research/designs/2026-12-11-case-oi160-h-2h.md section 2). Written by scripts/y_gate/y_mca_mesh.py coarsen; vertices, edges, patches and gradings are the\n"
                 "   source's byte for byte; {nc_src} -> {nc} cells. */\n")
HEX_EDGES = {0: ((0, 1), (3, 2), (7, 6), (4, 5)), 1: ((0, 3), (1, 2), (5, 6), (4, 7)), 2: ((0, 4), (1, 5), (2, 6), (3, 7))}   # OpenFOAM hex: the four edges along i, j, k


def _hexes(text: str) -> dict:
    """{block name: (line index, the 8 vertex ids, [ni, nj, nk])} from the labelled hex lines"""
    out = {}
    for n, ln in enumerate(text.split("\n")):
        m = M.BLOCK_RE.match(ln)
        if m:
            vs = tuple(int(x) for x in m.group(1).split("(", 1)[1].split(")")[0].split())
            out[m.group(6)] = (n, vs, [int(m.group(2)), int(m.group(3)), int(m.group(4))])
    return out


def conformal(text: str) -> int:
    """every block edge (an unordered vertex pair) carries ONE cell count in every block that holds it, else ValueError; -> the number of shared edges checked"""
    seen, shared = {}, 0
    for name, (_n, vs, cnt) in _hexes(text).items():
        for d, edges in HEX_EDGES.items():
            for a, b in edges:
                e = (min(vs[a], vs[b]), max(vs[a], vs[b]))
                if e in seen:
                    shared += 1
                    if seen[e][1] != cnt[d]:
                        raise ValueError(f"edge {e} carries {seen[e][1]} cells in {seen[e][0]} but {cnt[d]} in {name}: a non-conformal pair")
                else:
                    seen[e] = (name, cnt[d])
    return shared


def _ncells(text: str) -> int:
    return sum(c[0] * c[1] * c[2] for _n, _v, c in _hexes(text).values())


def coarsen(src: str, factor: int = COARSEN_FACTOR) -> tuple[str, dict]:
    M._facts(src)                                   # the 15 labelled blocks and 52 labelled vertices
    lines = src.split("\n")
    for name, (n, _vs, (i, j, k)) in _hexes(src).items():
        m = M.BLOCK_RE.match(lines[n])
        lines[n] = f"{m.group(1)}({-(-i // factor)} {-(-j // factor)} {-(-k // factor)}){m.group(5)}"
    text = "\n".join(lines)
    text = COARSE_HEADER.format(f=factor, nc_src=_ncells(src), nc=_ncells(text)) + text[text.index("*/") + 2:].lstrip("\n")
    return text, {"cells_src": _ncells(src), "cells": _ncells(text), "shared_edges": conformal(text),
                  "counts": {nm: c for nm, (_n, _v, c) in _hexes(text).items()}}


def verify_coarse(src: str, new: str, factor: int = COARSEN_FACTOR) -> dict:
    """the coarse dictionary differs from its source ONLY in the hex counts, each ceil(n/factor), and is conformal"""
    def body(t):
        ls = t.split("\n")
        return [x for x in ls[next(k for k, x in enumerate(ls) if "*/" in x) + 1:] if x.strip()]
    la, lb = body(src), body(new)
    if len(la) != len(lb):
        raise ValueError(f"the line count differs ({len(la)} vs {len(lb)}): a topology edit")
    for x, y in zip(la, lb):
        if x == y:
            continue
        a, b = M.BLOCK_RE.match(x), M.BLOCK_RE.match(y)
        if not (a and b and a.group(1) == b.group(1) and a.group(5) == b.group(5)):
            raise ValueError(f"an unexpected line difference (only hex counts may change): {x.strip()[:90]!r} vs {y.strip()[:90]!r}")
        want = [-(-int(a.group(g)) // factor) for g in (2, 3, 4)]
        got = [int(b.group(g)) for g in (2, 3, 4)]
        if got != want:
            raise ValueError(f"block {a.group(6)}: counts {got}, not ceil({[int(a.group(g)) for g in (2, 3, 4)]}/{factor}) = {want}")
    if len(_hexes(new)) != len(_hexes(src)):
        raise ValueError("a hex block was added or removed")
    return {"cells_src": _ncells(src), "cells": _ncells(new), "shared_edges": conformal(new)}


def _coarse_negatives(new: str) -> list:
    """(label, mutated text): verify_coarse(src, text), conformal(text) or shape_gate(text) must refuse each"""
    hx = _hexes(new)
    lines = new.split("\n")
    def cnt(name, ijk):
        ls = list(lines)
        n = hx[name][0]
        m = M.BLOCK_RE.match(ls[n])
        ls[n] = f"{m.group(1)}({ijk[0]} {ijk[1]} {ijk[2]}){m.group(5)}"
        return "\n".join(ls)
    i, j, k = hx["Ce0"][2]
    v = M._facts(new)["v"]
    ls = list(lines)
    n0, _nm, x0, y0, z0 = v[14]
    m = M.VERT_RE.match(ls[n0])
    ls[n0] = f"{m.group(1)}({x0 + 1e-7:.12e} {y0:.12e} {z0:.6e}){m.group(5)}"
    moved = "\n".join(ls)
    c, s_ = math.cos(math.radians(1.0)), math.sin(math.radians(1.0))
    ls = list(lines)
    for vid, (n, nm, x, y, z) in v.items():
        if nm[0] in "QO" and nm[-1] == "1":
            mm = M.VERT_RE.match(ls[n])
            ls[n] = f"{mm.group(1)}({c * x - s_ * y:.12e} {s_ * x + c * y:.12e} {z:.6e}){mm.group(5)}"
    return [("Ce0 one cell more across (non-conformal with Up1/Ce1 neighbours)", cnt("Ce0", (i, j + 1, k))),
            ("Up0 floor(659/2) = 329 along x, not ceil 330 (wrong cell count; non-conformal with Ce0)", cnt("Up0", (329,) + tuple(hx["Up0"][2][1:]))),
            ("vertex 14 Qo1 moved 0.1 um in x", moved),
            ("daughter 1 deflected +1 deg (43.9)", "\n".join(ls))]


def verify_coarsened(src_path: str, new_path: str, series: str = "y_mca") -> int:      # the coarse Y carries the y_mca widths
    src, new = Path(src_path).read_text(), Path(new_path).read_text()
    if coarsen(src)[0] != new:
        print("FAIL: the coarse dictionary is not what coarsen() writes from the lengthened one (hand edit?)")
        return 1
    print(f"verify_coarse: ok {json.dumps(verify_coarse(src, new))}")
    print(f"shape_gate (coarse): ok {json.dumps(shape_gate(new, widths=WIDTHS_D0[series]))}")
    bad = 0
    for label, mut in _coarse_negatives(new):
        try:
            verify_coarse(src, mut)
            conformal(mut)
            shape_gate(mut, widths=WIDTHS_D0[series])
        except (ValueError, KeyError, StopIteration, IndexError) as e:
            print(f"negative refused: {label}: {str(e)[:110]}")
        else:
            print(f"NEGATIVE ACCEPTED (the validator cannot fail): {label}")
            bad += 1
    negs = _coarse_negatives(new)
    for label, fn, mut in ((negs[0][0], conformal, negs[0][1]), (negs[3][0], lambda t: shape_gate(t, widths=WIDTHS_D0[series]), negs[3][1])):   # each check ALONE must fail its own negative
        try:
            fn(mut)
        except ValueError as e:
            print(f"negative refused by {getattr(fn, '__name__', 'shape_gate')} alone: {label}: {str(e)[:100]}")
        else:
            print(f"NEGATIVE ACCEPTED by the single check: {label}")
            bad += 1
    return 1 if bad else 0


def main(argv) -> int:
    if len(argv) == 3 and argv[0] == "coarsen":
        text, facts = coarsen(Path(argv[1]).read_text())
        Path(argv[2]).write_text(text)
        print(json.dumps(facts, indent=1))
        return 0
    if len(argv) == 3 and argv[0] == "verify-coarse":
        return verify_coarsened(argv[1], argv[2])
    if len(argv) in (3, 4) and argv[0] == "derive" and (len(argv) == 3 or argv[3] in WIDTHS_D0):
        text, facts = derive(Path(argv[1]).read_text(), series=argv[3] if len(argv) == 4 else "y_mca")
        Path(argv[2]).write_text(text)
        print(json.dumps(facts, indent=1))
        return 0
    if len(argv) in (3, 4) and argv[0] == "verify" and (len(argv) == 3 or argv[3] in WIDTHS_D0):
        return verify(argv[1], argv[2], argv[3] if len(argv) == 4 else "y_mca")
    if len(argv) == 3 and argv[0] == "build":
        print(json.dumps(build(argv[1], argv[2]), indent=1))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
