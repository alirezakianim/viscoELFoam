#!/usr/bin/env python3
"""GATE 1 of the ax_ret geometry (design research/designs/2026-11-19-case-ax-retention.md rev. 3 section 11.1; S35 rev. 3 gate 2b), pattern scripts/y_gate/y_mesh_gate.py.
THE MESH-ONLY PRE-STEP: Allrun runs it after blockMesh, ax_taper.py and checkMesh and BEFORE foamRun; a non-zero exit makes the child's setup fail, so the solver never starts and
a mismatch costs minutes, not a session.

    ax_mesh_gate.py <case dir> [--blockmesh-exit N]

Reads <case>/constant/axGate.json (written by ax_mesh.marker()), log.checkMesh, log.blockMesh and constant/polyMesh/{points,faces,owner,neighbour,boundary}. Writes
<case>/postProcessing/axGate/gate1.json. Exits NON-ZERO unless ALL of:
  * blockMesh exited 0 and its log ends; checkMesh printed `Mesh OK.` with `Cell volumes OK.` (0 negative volumes);
  * the counts match the blocking EXACTLY: points, cells, faces, internal faces and every patch (polyMesh files, cross-checked against the checkMesh log's own `Mesh stats`);
  * max non-orthogonality (checkMesh log) is the replica's value in the marker +- non_orth_tol_deg (0.5);
  * THE POINTS: `points` says `format ascii` and no `points.gz` exists; every real point is within point_tol_m (1e-9 m) of the replica's point and vice versa (a 3-D grid hash, so the
    order of the points does not matter); every point is within plane_tol_m (1e-9 m) of the wedge planes (| |z| - |y| tan(half) |); (the axis points are among them: the replica has them at y = z = 0);
  * (S35 rev. 3 gate 2b, measured on the REAL files with the OpenFOAM-13 algorithms of ax_mesh.py) max |n_x| over every front and back face <= AX_NX_MAX (1e-8), every cell volume > 0, and
    S35's R5 ratio R_P = a_P y_P^2 / (2 V_P) inside R5_BAND [0.95, 1.45] for EVERY cell with a wedge face (all of them); the off-axis and the axis-cell ranges are logged.
An unreadable or missing file is a FAIL, never a crash that reads as a pass: every exception writes gate1.json with ok false and exits 1.
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ax_mesh as A  # noqa: E402

FLOAT = r"[-+0-9.eE]+"
GRID_CELL_M = 2e-8            # the search cell of the point matcher: 20x the 1e-9 tolerance; the closest pair of points in the mesh is 2.5e-8 m apart (z of the first ring)
SENTINEL_M = 1.0              # a point with no neighbour within the search radius reads 1 m (finite: the json forbids NaN/inf)


def directed_max(a, b, cell=GRID_CELL_M):
    """max over points of `a` of the distance to the nearest point of `b` (3-D grid hash); points with no neighbour within one search cell read SENTINEL_M and are counted. -> (max, n_unmatched)"""
    grid: dict = {}
    for j, (x, y, z) in enumerate(b):
        grid.setdefault((math.floor(x / cell), math.floor(y / cell), math.floor(z / cell)), []).append(j)
    worst, unmatched = 0.0, 0
    for (x, y, z) in a:
        cx, cy, cz = math.floor(x / cell), math.floor(y / cell), math.floor(z / cell)
        best = None
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in grid.get((cx + dx, cy + dy, cz + dz), ()):
                        d = math.sqrt((x - b[j][0]) ** 2 + (y - b[j][1]) ** 2 + (z - b[j][2]) ** 2)
                        if best is None or d < best:
                            best = d
        if best is None:
            unmatched += 1
            worst = max(worst, SENTINEL_M)
        else:
            worst = max(worst, best)
    return worst, unmatched


def check_mesh_log(text: str) -> dict:
    def last(pat):
        m = re.findall(pat, text, re.M)
        return m[-1] if m else None
    no = last(r"Mesh non-orthogonality Max:\s*(" + FLOAT + r")\s+average:\s*(" + FLOAT + r")")
    nneg = last(r"Number of negative volume cells:\s*(\d+)")
    vol_ok = "Cell volumes OK." in text and "Zero or negative cell volume" not in text
    return {
        "mesh_ok": bool(re.search(r"(?m)^\s*Mesh OK\.", text)) and not re.search(r"Failed \d+ mesh checks", text),
        "volumes_ok": vol_ok,
        "negative_volumes": 0 if vol_ok else (int(nneg) if nneg is not None else None),
        "non_orth_max_deg": float(no[0]) if no else None,
        "stats": {k: (int(v) if v else None) for k, v in (
            ("nPoints", last(r"(?m)^\s+points:\s+(\d+)\s*$")), ("nFaces", last(r"(?m)^\s+faces:\s+(\d+)\s*$")),
            ("nInternalFaces", last(r"(?m)^\s+internal faces:\s+(\d+)\s*$")), ("nCells", last(r"(?m)^\s+cells:\s+(\d+)\s*$")))},
    }


def owner_counts(poly: Path) -> dict:
    head = (poly / "owner").read_bytes()[:3000].decode("latin1")
    m = re.search(r'note\s+"nPoints:\s*(\d+)\s+nCells:\s*(\d+)\s+nFaces:\s*(\d+)\s+nInternalFaces:\s*(\d+)"', head)
    if not m:
        raise ValueError(f"{poly / 'owner'}: no `note \"nPoints:.. nCells:.. nFaces:.. nInternalFaces:..\"` in the header")
    return {"nPoints": int(m.group(1)), "nCells": int(m.group(2)), "nFaces": int(m.group(3)), "nInternalFaces": int(m.group(4))}


def judge(mesh: dict, geo: dict, pins: dict, check_log: dict | None = None) -> tuple[dict, list]:
    """the geometry half of the gate, on a mesh dict (ax_mesh.read_polymesh's shape): -> (record, reasons). Shared with scripts/check_ax_mesh.py's gate fixtures."""
    rec: dict = {}
    why: list = []
    c, p = A.mesh_counts(mesh)
    rec["counts"], rec["patches"] = c, p
    if c != pins["counts"]:
        why.append(f"counts {c} differ from the blocking's {pins['counts']}")
    if p != pins["patches"]:
        why.append(f"patch sizes {p} differ from the blocking's {pins['patches']}")
    if c != pins["counts"] or p != pins["patches"]:
        return rec, why                        # the point comparison is meaningless on another topology
    ref = A.replica(geo)["points"]
    pts = mesh["points"]
    d1, u1 = directed_max(pts, ref)
    d2, u2 = directed_max(ref, pts)
    rec["points"] = {"max_dist_real_to_replica_m": d1, "max_dist_replica_to_real_m": d2, "unmatched_real": u1, "unmatched_replica": u2}
    if d1 > pins["point_tol_m"] or d2 > pins["point_tol_m"] or u1 or u2:
        why.append(f"points: a real point is {d1:.3g} m (replica point {d2:.3g} m) from its partner, {u1}/{u2} unmatched; limit {pins['point_tol_m']:.0e} m")
    tan_half = math.tan(geo["half_rad"])
    plane = max(abs(abs(z) - abs(y) * tan_half) for _, y, z in pts)
    rec["wedge_plane_max_m"] = plane
    if plane > pins["plane_tol_m"]:
        why.append(f"wedge planes: a point is {plane:.3g} m off the plane (limit {pins['plane_tol_m']:.0e} m)")
    a = A.analyse(mesh)
    rec["analysis"] = {k: v for k, v in a.items() if k not in ("V", "R")}
    if a["n_nonpositive_V"]:
        why.append(f"{a['n_nonpositive_V']} cells with a non-positive volume (OpenFOAM-13 algorithm on the real files)")
    if a["nx_max"] > A.AX_NX_MAX:
        why.append(f"max |n_x| on the wedge faces {a['nx_max']:.3e} exceeds {A.AX_NX_MAX:.0e} (S35 rev. 3 R1)")
    lo, hi = A.R5_BAND
    if not a["R_finite"]:
        why.append("S35 R5: a ratio is not finite")
    else:
        rmin = min(a["R_off"][0], a["R_axis"][0]) if a["R_axis"] else a["R_off"][0]
        rmax = max(a["R_off"][1], a["R_axis"][1]) if a["R_axis"] else a["R_off"][1]
        if rmin < lo or rmax > hi:
            why.append(f"S35 R5 ratio {rmin:.4f}-{rmax:.4f} outside [{lo}, {hi}]")
    if check_log is not None and check_log.get("non_orth_max_deg") is not None:
        d = abs(check_log["non_orth_max_deg"] - pins["non_orth_max_deg"])
        if d > pins["non_orth_tol_deg"]:
            why.append(f"max non-orthogonality {check_log['non_orth_max_deg']} deg is {d:.3g} deg from the replica's {pins['non_orth_max_deg']} (limit {pins['non_orth_tol_deg']})")
    return rec, why


def run(case: Path, bm_exit: int) -> dict:
    spec = json.loads((case / "constant" / "axGate.json").read_text())
    if spec.get("series") != "ax_ret" or set(spec["mesh"]) != {"counts", "patches", "non_orth_max_deg", "non_orth_tol_deg", "point_tol_m", "plane_tol_m"}:
        raise ValueError(f"constant/axGate.json is not an ax_ret marker this gate reads: series {spec.get('series')!r}, mesh keys {sorted(spec.get('mesh', {}))} (no silently inert key)")
    geo, pins = A.geometry(spec["geometry"]), spec["mesh"]
    poly = case / "constant" / "polyMesh"
    rec: dict = {"blockMesh_exit": bm_exit, "failing_checks": []}
    why = rec["failing_checks"]
    if bm_exit != 0:
        why.append(f"blockMesh exited {bm_exit}")
    blog = case / "log.blockMesh"
    rec["blockMesh_log_ends"] = bool(blog.is_file() and "End" in blog.read_text(errors="replace")[-200:])
    if not rec["blockMesh_log_ends"]:
        why.append("log.blockMesh is absent or does not end with End")
    cm = check_mesh_log((case / "log.checkMesh").read_text(errors="replace"))
    rec["checkMesh"] = cm
    if not (cm["mesh_ok"] and cm["volumes_ok"]):
        why.append(f"checkMesh: mesh_ok {cm['mesh_ok']}, volumes_ok {cm['volumes_ok']}, negative volumes {cm['negative_volumes']}")
    if cm["non_orth_max_deg"] is None:
        why.append("checkMesh printed no `Mesh non-orthogonality Max`")
    oc = owner_counts(poly)
    rec["counts_owner_header"] = oc
    if cm["stats"] != {k: oc[k] for k in cm["stats"]}:
        why.append(f"checkMesh's mesh stats {cm['stats']} differ from the polyMesh owner header {oc}")
    if (poly / "points.gz").exists():
        why.append("points.gz exists")
    mesh = A.read_polymesh(poly)                          # raises on a binary points/faces file: a FAIL
    if oc != A.mesh_counts(mesh)[0]:
        why.append(f"the owner header {oc} differs from what the files hold {A.mesh_counts(mesh)[0]}")
    jr, jw = judge(mesh, geo, pins, cm)
    rec.update(jr)
    why.extend(jw)
    return rec


def main(argv) -> int:
    if not argv:
        print(__doc__)
        return 2
    case = Path(argv[0]).resolve()
    bm_exit = int(argv[argv.index("--blockmesh-exit") + 1]) if "--blockmesh-exit" in argv else 0
    out = case / "postProcessing" / "axGate"
    out.mkdir(parents=True, exist_ok=True)
    try:
        rec = run(case, bm_exit)
        rec["error"] = None
        ok, why = not rec["failing_checks"], list(rec["failing_checks"])
    except Exception as error:      # noqa: BLE001 -- ANY failure to read is a FAIL (a crash must not read as a pass)
        rec = {"blockMesh_exit": bm_exit, "error": f"{type(error).__name__}: {error}"}
        ok, why = False, [rec["error"]]
    rec["ok"] = bool(ok)
    rec["why"] = why
    (out / "gate1.json").write_text(json.dumps(rec, indent=1, allow_nan=False, default=str) + "\n")
    print(f"AX GATE 1 {'PASS' if ok else 'FAIL'}: " + ("the mesh is the replica" if ok else "; ".join(why)))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
