#!/usr/bin/env python3
"""The LENGTHENED YS794 mesh of the Y_MM series (design research/designs/2026-11-09-case-y-mm-clot.md section 1): the pinned f = 1 YS794 blockMeshDict
(constant/yGate/na21_blockMeshDict_YS794_h1: 15 blocks, 76,330 cells) with the straight parent lengthened to 9.14 D0 upstream of the node (L_e95 at Re 282) and each
outlet 2 D0 longer. NO TOPOLOGY CHANGE and nothing near the junction moves: only the inlet vertices (0-3 and their z copies 26-29) slide along -x, only the outlet vertices
(17-19, 23-25 and their z copies) slide along their daughter axes, and only the cell counts of the seven straight blocks along those directions change (Up0 Ce0 Lo0, Up3 C3 C4 Lo3).
The cell size in the new length is the pinned mesh's own (delta_x = (x_Pt - x_It)/275 in the parent, delta_s = |Ox - Qx|/223 along each daughter), so every cell of the pinned
mesh is reproduced exactly and the added cells are the same size: smooth, zero slope at every join, monotonic, no inverted cell.

    y_mm_mesh.py derive <pinned dictionary> <out dictionary>       stdlib: writes the lengthened dictionary, prints its facts (JSON)
    y_mm_mesh.py verify <pinned dictionary> <lengthened dictionary>  stdlib: every claim above, then the NEGATIVES (each must be refused); exit 0 / 1
    y_mm_mesh.py build  <lengthened dictionary> <out dir>            numpy + scipy (/usr/local/bin/python3): the replica arrays mm_*_ref (y_saddle_mesh.replica)

The generator never imports the build step; it reads the arrays with y_plug.read_npy_2d (stdlib).
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

D0_M = 5.8333333333333326e-05          # sim D0 (design section 2: 3 mm x 0.019444 = 58.33 um), the geometry_sim.D0_m of the series
PARENT_D0 = 9.14                       # design section 1 / 06 section 3: L_e95 at Re 282
OUTLET_EXTRA_D0 = 2.0                  # design section 1: the outlets +2 D0
PARENT_BLOCKS = ("Up0", "Ce0", "Lo0")
OUTLET_BLOCKS = ("Up3", "C3", "C4", "Lo3")
INLET_VERTS = (0, 1, 2, 3, 26, 27, 28, 29)
OUTLET_VERTS = {1: (17, 18, 19, 43, 44, 45), 2: (23, 24, 25, 49, 50, 51)}      # daughter -> vertices that slide along its axis
OUTLET_ROOT = {17: 14, 18: 15, 19: 16, 43: 40, 44: 41, 45: 42, 23: 20, 24: 21, 25: 22, 49: 46, 50: 47, 51: 48}   # vertex -> the upstream end of its axis block edge
FLOAT = r"[-+0-9.eE]+"
VERT_RE = re.compile(r"^(\s*)\(\s*(" + FLOAT + r")\s+(" + FLOAT + r")\s+(" + FLOAT + r")\s*\)(\s*//\s*(\d+)\s+(\w+).*)$")
BLOCK_RE = re.compile(r"^(\s*hex\s*\([\d\s]+\)\s*)\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)(\s*simpleGrading\s*\([^)]*\)\s*//\s*(\w+).*)$")
HEADER = ("/* Y_MM: the pinned f = 1 YS794 Y (na21_blockMeshDict_YS794_h1) with the parent lengthened to {parent} D0 upstream of the node and each outlet {extra} D0 longer\n"
          "   (design research/designs/2026-11-09-case-y-mm-clot.md section 1). Written by scripts/y_gate/y_mm_mesh.py derive; vertices 0-3/26-29 slide along -x by {nx} cells of\n"
          "   {dx:.6e} m, vertices 17-19/23-25 (and z copies) slide along the daughter axes by {ns} cells of {ds:.6e} m; the cell counts of Up0 Ce0 Lo0 ({npar}) and Up3 C3 C4 Lo3 ({nout})\n"
          "   change accordingly. Nothing else differs from the pinned dictionary. */\n")


def _parse(text: str) -> tuple[list, dict]:
    """-> (lines, {'verts': {i: (name, x, y, z)}, 'blocks': {name: (i, j, k)}}) with the line index of each, from the labelled dictionary text."""
    lines = text.split("\n")
    verts, blocks = {}, {}
    for n, ln in enumerate(lines):
        m = VERT_RE.match(ln)
        if m:
            verts[int(m.group(6))] = (n, m.group(7), float(m.group(2)), float(m.group(3)), float(m.group(4)))
            continue
        m = BLOCK_RE.match(ln)
        if m:
            blocks[m.group(6)] = (n, int(m.group(2)), int(m.group(3)), int(m.group(4)))
    return lines, {"verts": verts, "blocks": blocks}


def _facts(text: str) -> dict:
    lines, p = _parse(text)
    v, b = p["verts"], p["blocks"]
    need = {"Up0", "Ce0", "Lo0", "Up3", "C3", "C4", "Lo3", "Up1"}
    if not need <= set(b) or len(b) != 15 or len(v) != 52:
        raise ValueError(f"the dictionary must carry 15 labelled blocks and 52 labelled vertices (found {len(b)} / {len(v)}; missing blocks {sorted(need - set(b))})")
    return {"lines": lines, "v": v, "b": b}


def _edge_vertices(text: str) -> set:
    """the vertex ids named by any curved edge (arc / polyLine)"""
    body = re.sub(r"//[^\n]*", "", text)
    out = set()
    for m in re.finditer(r"(?m)^\s*(?:arc|polyLine)\s+(\d+)\s+(\d+)\b", body):
        out.update((int(m.group(1)), int(m.group(2))))
    return out


def derive(src: str, d0_m: float = D0_M, parent_d0: float = PARENT_D0, extra_d0: float = OUTLET_EXTRA_D0) -> tuple[str, dict]:
    f = _facts(src)
    v, b, lines = f["v"], f["b"], list(f["lines"])
    touched = set(INLET_VERTS) | set(OUTLET_VERTS[1]) | set(OUTLET_VERTS[2])
    if touched & _edge_vertices(src):
        raise ValueError(f"a curved edge ends on a vertex that slides ({sorted(touched & _edge_vertices(src))}): the lengthening would bend it")
    x_in, x_pt = v[0][2], v[4][2]                                   # It and Pt: the x of the straight parent's two ends (vertices 0 and 4)
    n_par = b["Up0"][1]
    if not (b["Ce0"][1] == n_par == b["Lo0"][1]):
        raise ValueError("Up0, Ce0, Lo0 must carry the same number of cells along the parent")
    dx = (x_pt - x_in) / n_par
    nx = round((parent_d0 * d0_m - abs(x_in)) / dx)                 # the node is at the origin, x_in < 0: the added length is parent_d0 D0 - |x_in|, in whole pinned cells
    x_new = x_in - nx * dx
    # the outlets: the axis is the direction Qo -> Oo of each daughter (read, then checked parallel for the three block edges)
    axes, ds_l = {}, {}
    for d, vs in OUTLET_VERTS.items():
        dirs = []
        for vid in vs[:3]:
            root = OUTLET_ROOT[vid]
            ax = (v[vid][2] - v[root][2], v[vid][3] - v[root][3])
            ln = math.hypot(*ax)
            dirs.append((ax[0] / ln, ax[1] / ln, ln))
        for dd in dirs[1:]:
            if abs(dd[0] - dirs[0][0]) > 1e-9 or abs(dd[1] - dirs[0][1]) > 1e-9:
                raise ValueError(f"daughter {d}: the three outlet block edges are not parallel ({dirs})")
        axes[d] = (dirs[0][0], dirs[0][1])
        ds_l[d] = dirs[0][2]
    n_out = {b[n][1] for n in OUTLET_BLOCKS}
    if len(n_out) != 1:
        raise ValueError("Up3, C3, C4, Lo3 must carry the same number of cells along the daughters")
    n_out = n_out.pop()
    # the three blocks of one daughter share the edge length (parallel, equal-length block edges Qo->Oo, Qi->Oi, Qx->Ox: the blocks are rectangles in the axis frame)
    ds = ds_l[1] / n_out
    if abs(ds_l[1] - ds_l[2]) > 1e-12:
        raise ValueError("the two daughters' outlet block edges differ in length")
    ns = round(extra_d0 * d0_m / ds)
    # write
    def put(i: int, x: float, y: float, z: float):
        n, name, _x, _y, _z = v[i]
        m = VERT_RE.match(lines[n])
        lines[n] = f"{m.group(1)}({x:.12e} {y:.12e} {z:.6e}){m.group(5)}"
    for i in INLET_VERTS:
        put(i, x_new, v[i][3], v[i][4])
    for d, vs in OUTLET_VERTS.items():
        for vid in vs:
            put(vid, v[vid][2] + ns * ds * axes[d][0], v[vid][3] + ns * ds * axes[d][1], v[vid][4])
    for name in PARENT_BLOCKS:
        n, i, j, k = b[name]
        m = BLOCK_RE.match(lines[n])
        lines[n] = f"{m.group(1)}({i + nx} {j} {k}){m.group(5)}"
    for name in OUTLET_BLOCKS:
        n, i, j, k = b[name]
        m = BLOCK_RE.match(lines[n])
        lines[n] = f"{m.group(1)}({i + ns} {j} {k}){m.group(5)}"
    # the header comment (the first /* ... */ block) is replaced
    text = "\n".join(lines)
    end = text.index("*/") + 2
    head = HEADER.format(parent=parent_d0, extra=extra_d0, nx=nx, dx=dx, ns=ns, ds=ds, npar=f"{n_par} -> {n_par + nx}", nout=f"{n_out} -> {n_out + ns}")
    text = head + text[end:].lstrip("\n")
    facts = {"dx_m": dx, "n_added_parent": nx, "inlet_x_m": x_new, "inlet_x_D0": x_new / d0_m, "parent_cells_along": n_par + nx,
             "ds_m": ds, "n_added_outlet": ns, "outlet_cells_along": n_out + ns, "outlet_extra_D0": ns * ds / d0_m, "axes": {str(d): list(a) for d, a in axes.items()},
             }
    # cells added: the parent blocks nx x (35 + 30 + 35); each outlet ns x its two blocks' across counts (Up3 + C3 for d1, C4 + Lo3 for d2)
    facts["cells_added"] = nx * sum(b[n][2] for n in PARENT_BLOCKS) + ns * (b["Up3"][2] + b["C3"][2]) + ns * (b["C4"][2] + b["Lo3"][2])
    return text, facts


def verify_pair(src: str, new: str, d0_m: float = D0_M, parent_d0: float = PARENT_D0, extra_d0: float = OUTLET_EXTRA_D0) -> dict:
    """Every claim of the module docstring, from the two texts; raises ValueError on the first that fails; returns the measured facts."""
    a, b_ = _facts(src), _facts(new)
    va, vb, ba, bb = a["v"], b_["v"], a["b"], b_["b"]
    moved = set(INLET_VERTS) | set(OUTLET_VERTS[1]) | set(OUTLET_VERTS[2])
    for i in va:
        same = va[i][2:] == vb[i][2:]
        if i not in moved and not same:
            raise ValueError(f"vertex {i} {va[i][1]} moved but is not one of the sliding vertices {sorted(moved)}")
    # the lines other than vertices, block counts of the seven blocks and the header must be identical
    la = [ln for ln in src.split("\n")]
    lb = [ln for ln in new.split("\n")]
    body_a = "\n".join(la[la.index(next(x for x in la if "*/" in x)) + 1:]) if any("*/" in x for x in la) else src
    body_b = "\n".join(lb[lb.index(next(x for x in lb if "*/" in x)) + 1:]) if any("*/" in x for x in lb) else new
    ln_a, ln_b = body_a.split("\n"), body_b.split("\n")
    ln_a = [x for x in ln_a if x.strip()]
    ln_b = [x for x in ln_b if x.strip()]
    if len(ln_a) != len(ln_b):
        raise ValueError(f"the line count differs ({len(ln_a)} vs {len(ln_b)}): a topology edit")
    for x, y in zip(ln_a, ln_b):
        if x == y:
            continue
        mv_a, mv_b = VERT_RE.match(x), VERT_RE.match(y)
        bl_a, bl_b = BLOCK_RE.match(x), BLOCK_RE.match(y)
        if mv_a and mv_b and int(mv_a.group(6)) in moved and mv_a.group(7) == mv_b.group(7):
            continue
        if bl_a and bl_b and bl_a.group(6) == bl_b.group(6) and bl_a.group(6) in PARENT_BLOCKS + OUTLET_BLOCKS and bl_a.group(1) == bl_b.group(1) \
                and (bl_a.group(3), bl_a.group(4)) == (bl_b.group(3), bl_b.group(4)):
            continue
        raise ValueError(f"an unexpected line difference: {x.strip()[:90]!r} vs {y.strip()[:90]!r}")
    # the inlet vertices: same y, z; one common x, upstream of the pinned inlet, by a whole number of the pinned cell size
    dx_a = (va[4][2] - va[0][2]) / ba["Up0"][1]
    dx_b = (vb[4][2] - vb[0][2]) / bb["Up0"][1]
    if any(not math.isclose(vb[i][2], vb[0][2], abs_tol=1e-18) for i in INLET_VERTS):
        raise ValueError("the inlet vertices do not share one x")
    if any(va[i][3] != vb[i][3] or va[i][4] != vb[i][4] for i in INLET_VERTS):
        raise ValueError("an inlet vertex moved in y or z: the parent would not stay rectangular")
    if not vb[0][2] < va[0][2]:
        raise ValueError("the inlet did not move upstream")
    if not math.isclose(dx_a, dx_b, rel_tol=1e-9):
        raise ValueError(f"the parent cell size changed: {dx_a:.9e} -> {dx_b:.9e} m (the pinned cells must be reproduced)")
    if not all(bb[n][1] > ba[n][1] and bb[n][2:] == ba[n][2:] for n in PARENT_BLOCKS):
        raise ValueError("the parent blocks must gain cells along x and keep their cross-parent counts")
    if len({bb[n][1] for n in PARENT_BLOCKS}) != 1:
        raise ValueError("the three parent blocks disagree on the cells along x")
    x_in = vb[0][2]
    got_d0 = abs(x_in) / d0_m
    if abs(got_d0 - parent_d0) > 0.5 * dx_b / d0_m + 1e-9:
        raise ValueError(f"the parent is {got_d0:.4f} D0 long, not {parent_d0} D0 (to within half a cell)")
    # outlets: each vertex moved along its daughter axis by one common length, the three block edges stay parallel and equal
    out = {}
    for d, vs in OUTLET_VERTS.items():
        shifts = []
        for vid in vs:
            dxx, dyy = vb[vid][2] - va[vid][2], vb[vid][3] - va[vid][3]
            shifts.append((dxx, dyy))
        L = math.hypot(*shifts[0])
        if not L > 0.0:
            raise ValueError(f"daughter {d}: the outlet was not lengthened (zero displacement)")
        for s in shifts:
            if abs(s[0] - shifts[0][0]) > 1e-15 or abs(s[1] - shifts[0][1]) > 1e-15:
                raise ValueError(f"daughter {d}: the outlet vertices were not displaced by one common vector {shifts}")
        root = OUTLET_ROOT[vs[0]]
        axis = (va[vs[0]][2] - va[root][2], va[vs[0]][3] - va[root][3])
        axl = math.hypot(*axis)
        cr = (shifts[0][0] * axis[1] - shifts[0][1] * axis[0]) / (L * axl)
        if abs(cr) > 1e-9:
            raise ValueError(f"daughter {d}: the outlet displacement is off the daughter axis (sin angle {cr:.3e})")
        if any(vb[i][4] != va[i][4] for i in vs):
            raise ValueError(f"daughter {d}: an outlet vertex moved in z")
        out[d] = L
    if abs(out[1] - out[2]) > 1e-15:
        raise ValueError("the two daughters were lengthened by different amounts")
    n_out_b = {bb[n][1] for n in OUTLET_BLOCKS}
    n_out_a = {ba[n][1] for n in OUTLET_BLOCKS}
    if len(n_out_b) != 1 or len(n_out_a) != 1:
        raise ValueError("the four outlet blocks disagree on the cells along the daughters")
    nb, na = n_out_b.pop(), n_out_a.pop()
    ds_a = math.hypot(va[19][2] - va[16][2], va[19][3] - va[16][3]) / na
    ds_b = math.hypot(vb[19][2] - vb[16][2], vb[19][3] - vb[16][3]) / nb
    if not math.isclose(ds_a, ds_b, rel_tol=1e-9):
        raise ValueError(f"the outlet cell size changed: {ds_a:.9e} -> {ds_b:.9e} m")
    if abs(out[1] / d0_m - extra_d0) > 0.5 * ds_b / d0_m + 1e-9:
        raise ValueError(f"the outlets were lengthened by {out[1] / d0_m:.4f} D0, not {extra_d0} D0 (to within half a cell)")
    return {"parent_D0": got_d0, "dx_m": dx_b, "outlet_extra_D0": out[1] / d0_m, "ds_m": ds_b, "inlet_x_m": x_in}


def _negatives(src: str, new: str) -> list:
    """(label, mutated lengthened text) pairs, each of which verify_pair must refuse."""
    f = _facts(new)
    lines, v, b = f["lines"], f["v"], f["b"]
    neg = []

    def edit(fn):
        ls = list(lines)
        fn(ls)
        return "\n".join(ls)

    def move_vertex(i, dx=0.0, dy=0.0):
        def fn(ls):
            n, name, x, y, z = v[i]
            m = VERT_RE.match(ls[n])
            ls[n] = f"{m.group(1)}({x + dx:.12e} {y + dy:.12e} {z:.6e}){m.group(5)}"
        return fn
    # (1) the parent inverted: the inlet pushed past the junction (a parent of negative length)
    neg.append(("inlet past the junction (an inverted parent block)", edit(lambda ls: [move_vertex(i, dx=+9.14 * D0_M + 1e-3)(ls) for i in INLET_VERTS])))
    # (2) one inlet vertex off the line of the others (a skewed inlet)
    neg.append(("one inlet vertex 1 um off the others in x", edit(move_vertex(0, dx=-1e-6))))
    # (3) a block count changed in one parent block only (the cells along x disagree)
    def cnt(ls):
        n, i, j, k = b["Ce0"]
        m = BLOCK_RE.match(ls[n])
        ls[n] = f"{m.group(1)}({i + 1} {j} {k}){m.group(5)}"
    neg.append(("Ce0 one cell longer than Up0 and Lo0", edit(cnt)))
    # (4) an outlet vertex pushed off its axis by 0.25 um (a kinked outlet)
    neg.append(("outlet vertex 19 0.25 um off the daughter axis", edit(move_vertex(19, dy=2.5e-7))))
    # (5) the parent cell size changed (the pinned cells would not be reproduced): the inlet moved 0.7 cell without a count change
    neg.append(("the inlet moved by 0.7 cells with no count change", edit(lambda ls: [move_vertex(i, dx=-0.7 * (v[4][2] - v[0][2]) / b["Up0"][1])(ls) for i in INLET_VERTS])))
    # (6) a gap in the outlet lengthening: only daughter 1 lengthened (reuse: restore daughter 2's vertices to the pinned positions)
    sv = _facts(src)["v"]
    def short2(ls):
        for vid in OUTLET_VERTS[2]:
            n, name, x, y, z = v[vid]
            m = VERT_RE.match(ls[n])
            ls[n] = f"{m.group(1)}({sv[vid][2]:.12e} {sv[vid][3]:.12e} {z:.6e}){m.group(5)}"
    neg.append(("daughter 2 left at the pinned length", edit(short2)))
    # (7) a topology edit: a block line deleted
    neg.append(("a hex block deleted", edit(lambda ls: ls.__delitem__(b["Lo3"][0]))))
    return neg


def verify(src_path: str, new_path: str) -> int:
    src, new = Path(src_path).read_text(), Path(new_path).read_text()
    rederived, facts = derive(src)
    if rederived != new:
        print("FAIL: the lengthened dictionary is not what derive() writes from the pinned one (hand edit?)")
        return 1
    got = verify_pair(src, new)
    print(f"verify: ok {json.dumps(got)}")
    bad = 0
    for label, mut in _negatives(src, new):
        try:
            verify_pair(src, mut)
        except (ValueError, KeyError, StopIteration, IndexError) as e:
            print(f"negative refused: {label}: {str(e)[:110]}")
        else:
            print(f"NEGATIVE ACCEPTED (the validator cannot fail): {label}")
            bad += 1
    return 1 if bad else 0


def build(new_path: str, out_dir: str) -> dict:
    """numpy + scipy: the replica arrays beside the dictionary (y_saddle_mesh.replica), named mm_* (y_saddle_mesh.build writes na21_*)."""
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import y_saddle_mesh as sm
    r = sm.replica(new_path)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    suffix = Path(new_path).name.split("mm_blockMeshDict_")[-1]
    np.save(out / f"mm_points_ref_2d_{suffix}.npy", r["points"])
    np.save(out / f"mm_cells_ref_2d_{suffix}.npy", r["centres"])
    np.save(out / f"mm_wall_ref_2d_{suffix}.npy", r["wall"])
    np.save(out / f"mm_quads_ref_2d_{suffix}.npy", r["cells"].astype(np.float64))
    c = r["counts"]
    facts = {"nPoints": c["nPoints"], "nCells": c["nCells"], "nFaces": c["nFaces"], "nInternalFaces": c["nInternalFaces"],
             "patches": {k: v[1] for k, v in c["patches"].items()}, "outlet_faces": r["outlet_split"],
             "non_orth_max_deg": float(r["metrics"]["nomax"]), "skew_max": float(r["metrics"]["skmax"]),
             "points_ref_n": int(len(r["points"])), "area_min_m2": float(r["area"].min()), "area_max_m2": float(r["area"].max()), "inward_faces": len(c["inward"])}
    (out / f"mm_facts_{suffix}.json").write_text(json.dumps(facts, indent=1) + "\n")
    return facts


def main(argv) -> int:
    if len(argv) == 3 and argv[0] == "derive":
        text, facts = derive(Path(argv[1]).read_text())
        Path(argv[2]).write_text(text)
        print(json.dumps(facts, indent=1))
        return 0
    if len(argv) == 3 and argv[0] == "verify":
        return verify(argv[1], argv[2])
    if len(argv) == 3 and argv[0] == "build":
        print(json.dumps(build(argv[1], argv[2]), indent=1))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
