#!/usr/bin/env python3
"""OFFLINE replica of the symmetric-Y mesh for the S26.1 saddle smoke (BATCH 85): the reference arrays the generator and the checks read.

NUMPY + SCIPY (run with /usr/local/bin/python3; the generator never imports this file). It rebuilds the mesh from the blockMeshDict TEXT ALONE through
na09_roundtrip.py (the replica of OF-13 block::createPoints, lineDivide, arcEdge and polyLine; blockCreate.C L45-183) and writes three arrays next to the
dictionary, each pinned by sha256 in the controls (`y_gate.mesh.cells_ref` / `wall_ref` / `points_ref`):

  points_ref  (nPts, 2)  the merged z = 0 points (what y_mesh_gate.py compares blockMesh's points file against)
  cells_ref   (nCells, 4) per cell, in the replica's cell order: cx, cy (the 2-D AREA CENTROID, which is OF-13's cellCentre of a one-cell-deep prism), sqrt(area),
              and the cell's shortest edge (both in-plane sizes, for h_c)
  wall_ref    (nSeg, 4)  every segment (x0 y0 x1 y1) of the `wall` patch, from the dictionary's wall faces (edge_points along each wall block edge)
  quads_ref   (nCells, 4) the four points_ref indices of each cell, counter-clockwise, in cells_ref's order (float64 in the .npy so that the stdlib reader reads it):
              the offline mesh validator (scripts/check_saddle_mesh.py) forms every cell's signed area from points_ref and these ids, so an INVERTED cell is a negative number

The generator reads cells_ref and wall_ref with a stdlib .npy reader (y_plug.read_npy_2d), so the GENERATED q field can be measured before launch without numpy.
Metres throughout.

    y_saddle_mesh.py build <blockMeshDict> <out dir> <suffix>     write points/cells/wall arrays + a facts JSON
    y_saddle_mesh.py facts <blockMeshDict>                        print the OF counts, patch faces, outlet split, metrics
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import na09_roundtrip as rt  # noqa: E402
from na06_ymesh import metrics  # noqa: E402


def replica(dict_path: str) -> dict:
    """-> the replica mesh of a 15-block Y dictionary (z = 0 plane): points, cells (merged ids, counter-clockwise), centroids, areas, wall segments, OF counts."""
    V, B, E, P = rt.parse(dict_path)
    Pu, Cu, tag, tol = rt.build2d(V, B, E, 2)
    quad = Pu[Cu]                                                  # (nc, 4, 2)
    x, y = quad[:, :, 0], quad[:, :, 1]
    xr, yr = np.roll(x, -1, 1), np.roll(y, -1, 1)
    cross = x * yr - xr * y
    area = 0.5 * cross.sum(1)
    if not ((area > 0).all() or (area < 0).all()):
        raise ValueError("mixed or zero cell orientation in the replica")
    if (area < 0).all():
        Cu = Cu[:, ::-1]
        quad = Pu[Cu]
        x, y = quad[:, :, 0], quad[:, :, 1]
        xr, yr = np.roll(x, -1, 1), np.roll(y, -1, 1)
        cross = x * yr - xr * y
        area = 0.5 * cross.sum(1)
    cx = ((x + xr) * cross).sum(1) / (6.0 * area)                   # polygon area centroid
    cy = ((y + yr) * cross).sum(1) / (6.0 * area)
    edge_min = np.sqrt((x - xr) ** 2 + (y - yr) ** 2).min(1)
    m = metrics(Pu, Cu)
    counts = rt.of_counts(V, B, P, Pu, Cu, m, 2)
    # THE WALL SEGMENTS, from the dictionary's wall faces: each face is (a b b' a') with a, b on z = 0; the block edge a-b is divided into ni or nj cells.
    segs = []
    for nm, (ty, faces) in P.items():
        if nm != "wall":
            continue
        for f in faces:
            a, b = f[0], f[1]
            blk = [bb for bb in B if set(f) <= set(bb[0])]
            h, ni, nj, nk = blk[0]
            pa, pb = h.index(a), h.index(b)
            pair = {pa, pb}
            if pair in ({0, 1}, {3, 2}):
                n = ni
            elif pair in ({0, 3}, {1, 2}):
                n = nj
            else:
                raise ValueError(f"wall face {f}: edge {a}-{b} is not an i or j edge of its block")
            pts = rt.edge_points(V, E, a, b, n)[:, :2]
            for i in range(n):
                segs.append((pts[i, 0], pts[i, 1], pts[i + 1, 0], pts[i + 1, 1]))
    wall = np.array(segs)
    n_wall = counts["patches"]["wall"][1]
    if len(wall) != n_wall:
        raise ValueError(f"replica wall segments {len(wall)} != the wall patch's {n_wall} faces")
    # the outlet split: outlet face centres by the sign of y (the symmetric Y's d1 above the axis, d2 below)
    out_up = out_dn = 0
    for nm, (ty, faces) in P.items():
        if nm != "outlet":
            continue
        for f in faces:
            a, b = f[0], f[1]
            blk = [bb for bb in B if set(f) <= set(bb[0])]
            h, ni, nj, nk = blk[0]
            pair = {h.index(a), h.index(b)}
            n = ni if pair in ({0, 1}, {3, 2}) else nj
            ymid = 0.5 * (V[a][1] + V[b][1])
            if ymid > 0:
                out_up += n
            else:
                out_dn += n
    return {"points": Pu, "cells": Cu, "centres": np.stack([cx, cy, np.sqrt(area), edge_min], 1), "area": area, "wall": wall, "counts": counts, "metrics": m,
            "outlet_split": {"d1_y_positive": out_up, "d2_y_negative": out_dn}, "V": V}


def build(dict_path: str, out_dir: str, suffix: str) -> dict:
    r = replica(dict_path)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    np.save(out / f"na21_points_ref_2d_{suffix}.npy", r["points"])
    np.save(out / f"na21_cells_ref_2d_{suffix}.npy", r["centres"])
    np.save(out / f"na21_wall_ref_2d_{suffix}.npy", r["wall"])
    np.save(out / f"na21_quads_ref_2d_{suffix}.npy", r["cells"].astype(np.float64))
    c = r["counts"]
    facts = {"nPoints": c["nPoints"], "nCells": c["nCells"], "nFaces": c["nFaces"], "nInternalFaces": c["nInternalFaces"],
             "patches": {k: v[1] for k, v in c["patches"].items()}, "outlet_faces": r["outlet_split"],
             "non_orth_max_deg": float(r["metrics"]["nomax"]), "skew_max": float(r["metrics"]["skmax"]),
             "points_ref_n": int(len(r["points"])), "cells_ref_n": int(len(r["centres"])), "wall_ref_n": int(len(r["wall"])), "quads_ref_n": int(len(r["cells"])),
             "area_min_m2": float(r["area"].min()), "area_max_m2": float(r["area"].max())}
    (out / f"na21_facts_{suffix}.json").write_text(json.dumps(facts, indent=1) + "\n")
    return facts


def main(argv) -> int:
    if len(argv) >= 2 and argv[0] == "facts":
        r = replica(argv[1])
        c = r["counts"]
        print(json.dumps({"nPoints": c["nPoints"], "nCells": c["nCells"], "nFaces": c["nFaces"], "nInternalFaces": c["nInternalFaces"],
                          "patches": {k: v[1] for k, v in c["patches"].items()}, "outlet_split": r["outlet_split"],
                          "non_orth_max_deg": float(r["metrics"]["nomax"]), "skew_max": float(r["metrics"]["skmax"])}, indent=1))
        return 0
    if len(argv) == 4 and argv[0] == "build":
        print(json.dumps(build(argv[1], argv[2], argv[3]), indent=1))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
