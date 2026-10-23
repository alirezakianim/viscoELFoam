#!/usr/bin/env python3
"""The Y gate's initialiser: NO CLOT (the flow gates) or the OCCLUSIVE PLUG (the plug series). Imports the mural gate's file helpers
(initialise_cases.read_vectors / replace_scalar / replace_vector) and writes the same fields its main() writes for a clot -- c, w, Dg, H, U, Us --
with c = +1 (blood) in every cell, or, when constant/yGate.json carries a `plug` block (the generator writes it for a plug child only), with
c = tanh(sd/eps) of the plug of scripts/y_gate/y_plug.py (design 2026-10-14-case-symmetric-y-plug.md section 4): the signed distance is drawn
at the cell centres of 0/C against the fillet tangent and apex tip READ FROM system/blockMeshDict.

WHY NOT initialise_cases.py ITSELF: its main() draws a one-sided clot on the bottom wall of a structured nx x ny channel and REFUSES
a mesh without one ("clot has no solid bulk", "no open lumen" -- fine -- but also the row indexing `centres[:nx]` that assumes a single
i-fastest block). The Y mesh is 15 blocks and carries no clot. The mural gate's script is left untouched (every other child still
runs it), and this one is chosen by Allrun only when the child carries constant/yGate.json.

    y_initialise.py <case dir>
Reads constant/yGate.json and 0/C (postProcess -func writeCellCentres); refuses a cell count that is not the spec's.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MURAL_SCRIPTS = HERE.parents[2] / "AM2020_mural_geometry_gate" / "scripts"
sys.path.insert(0, str(MURAL_SCRIPTS))
import initialise_cases as mural_init  # noqa: E402
sys.path.insert(0, str(HERE))
import y_plug  # noqa: E402


def real_wall_segments(case: Path) -> list:
    """The `wall` patch of the REAL polyMesh as 2-D segments (x0, y0, x1, y1): each wall face is a quad with two points on the z = 0 plane (ascii points and faces,
    as y_mesh_gate.py reads them)."""
    import re
    import y_mesh_gate as mg
    poly = case / "constant" / "polyMesh"
    fmt, _gz, pts = mg.read_points(poly)
    if pts is None:
        raise ValueError(f"{poly / 'points'} is {fmt!r}, not ascii: the wall gap cannot be measured")
    wall = mg.boundary_patches(poly)["wall"]
    lines = (poly / "faces").read_text().splitlines()
    k = next(i for i, ln in enumerate(lines) if re.fullmatch(r"\s*\d+\s*", ln))
    if lines[k + 1].strip() != "(":
        raise ValueError(f"{poly / 'faces'}: the face list does not open on the line after its count")
    first = k + 2
    z0 = min(p[2] for p in pts)
    segs = []
    for i in range(wall["startFace"], wall["startFace"] + wall["nFaces"]):
        ids = [int(t) for t in re.findall(r"\d+", lines[first + i].split("(", 1)[1])]
        plane = [pts[j] for j in ids if abs(pts[j][2] - z0) < 1e-12]
        if len(plane) != 2:
            raise ValueError(f"wall face {i}: {len(plane)} points on the z = {z0} plane, expected 2")
        segs.append((plane[0][0], plane[0][1], plane[1][0], plane[1][1]))
    return segs


def main(argv) -> int:
    case = Path(argv[0]).resolve() if argv else Path.cwd()
    spec = json.loads((case / "constant" / "yGate.json").read_text())
    n = int(spec["mesh"]["counts"]["nCells"])
    centres = mural_init.read_vectors(case / "0" / "C", n)     # refuses a count other than n
    plug = spec.get("plug")
    gap = None
    if plug is None:
        c_values = [1.0] * n
    else:
        anchors = y_plug.dict_anchors((case / "system" / "blockMeshDict").read_text())
        p = {k: plug[k] for k in y_plug.keys_for_shape(plug["shape"])}
        if plug["shape"] == y_plug.STADIUM_SHAPE:
            y_plug.stadium_geometry(p, plug["D0_m"], plug["interface_width_m"], anchors)   # the keys, the consistency, the anchors against the controls
        else:
            y_plug.plug_geometry(p, plug["D0_m"], plug["interface_width_m"], anchors)       # the keys, the consistency, the anchors against the controls
        c_values = y_plug.c_field_of(centres, p, plug["D0_m"], plug["interface_width_m"], anchors)
        if not (min(c_values) < -0.99 and max(c_values) > 0.99):
            raise ValueError(f"the plug's c ranges over [{min(c_values):.4f}, {max(c_values):.4f}]: no bulk clot or no open lumen")
        if plug["shape"] == y_plug.STADIUM_SHAPE:
            # ALIREZA'S BINDING RULE, measured AGAIN on the REAL mesh (the generator measured it on the replica): fluid on every side, a gap >= 3 epsilonC from each wall to
            # the nearest q <= 0.5 (c <= 0) cell centre. The wall segments are the real polyMesh's `wall` faces; a mesh that differs from the replica cannot slip through.
            who = json.loads((case / "child.json").read_text())["child_id"]
            if plug.get("gap_rule") == "rows":
                # BATCH 86 (the wide clot): the floor is a COUNT of fluid rows (q > 0.5) per side, not 3 eps (y_plug.measure_fluid_rows); the generator measured it on the replica, this
                # measures it again on the real polyMesh's wall faces and the real cell centres.
                gap = y_plug.measure_fluid_rows(centres, c_values, real_wall_segments(case), plug["interface_width_m"])
                y_plug.rows_refusal(gap, who, int(plug["fluid_rows_floor"]))
            else:
                gap = y_plug.measure_wall_gap(centres, c_values, real_wall_segments(case), plug["interface_width_m"])
                y_plug.gap_refusal(gap, plug["interface_width_m"], who)
    mural_init.replace_scalar(case / "0" / "c", c_values)
    mural_init.replace_scalar(case / "0" / "w", [1.0] * n)
    mural_init.replace_scalar(case / "0" / "Dg", [0.0] * n)
    mural_init.replace_scalar(case / "0" / "H", [0.0] * n)
    mural_init.replace_vector(case / "0" / "U", [(0.0, 0.0, 0.0)] * n)
    mural_init.replace_vector(case / "0" / "Us", [(0.0, 0.0, 0.0)] * n)
    out = case / "postProcessing" / "initialisation"
    out.mkdir(parents=True, exist_ok=True)
    solid = sum(1 for v in c_values if v < 0.0)
    summary = {"child_id": json.loads((case / "child.json").read_text())["child_id"], "cell_count": n, "solid_cells": solid,
               "solid_fraction": solid / n, "c_min": min(c_values), "c_max": max(c_values), "shape": "none" if plug is None else plug["shape"],
               "centre_x_range_m": [min(c[0] for c in centres), max(c[0] for c in centres)],
               "centre_y_range_m": [min(c[1] for c in centres), max(c[1] for c in centres)]}
    if gap is not None:
        summary["wall_gap_real_mesh"] = {k: (list(v) if isinstance(v, tuple) else v) for k, v in gap.items()}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main(sys.argv[1:]))
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        raise SystemExit(f"y_initialise.py: {error}")
