#!/usr/bin/env python3
"""Validate the S26.1 saddle smoke's mesh OFFLINE, because there is no blockMesh here (BATCH 85; design 2026-10-18-S26.1-transient-transport-weighted-accuracy.md rev. 2.2/2.3).

STDLIB ONLY (no numpy): it reads the reference arrays the controls pin (constant/yGate/na21_*), with the generator's own reader y_plug.read_npy_2d, and checks what Colab's
blockMesh/checkMesh would otherwise be the first to say:

  1. the sha256 pins of the dictionary and the four arrays (the controls' y_gate.mesh);
  2. the counts: cells_ref / quads_ref have nCells rows, points_ref has points_ref_n = nPoints / 2 rows, wall_ref has the wall patch's faces; EULER on the quad graph: the
     edges shared by two cells are nInternalFaces, the edges of one cell are inlet + outlet + wall, none is shared by more than two cells; nFaces = nInternalFaces + boundary
     edges + 2 nCells (the front and back faces); front = back = nCells;
  3. EVERY QUAD'S SIGNED AREA IS POSITIVE (counter-clockwise from points_ref and quads_ref: an inverted cell is a negative number) and the point ids are in range;
  4. cells_ref agrees with the points and quads: the area centroid (1e-12 m), sqrt(area) and the shortest edge (relative 1e-9) of every cell;
  5. wall_ref's segments are exactly the wall patch's boundary edges (each endpoint is a points_ref point, each pair a once-used quad edge), and the other boundary edges are the
     inlet (all at the smallest x) and the outlet;
  6. the stadium's measured fluid gap, wall to the nearest q <= 0.5 cell centre (the centres recomputed from the quads), is >= 3 epsilonC (Alireza's rule, 2026-10-18).
     For y_gate.kind "wide" (BATCH 86, design 2026-10-18-case-y-wide-clot-nofriction.md section 1) the MEASURED row rule REPLACES that floor (Alireza 2026-10-18/19 waived it):
     on each side (upper y > 0, lower y < 0) at least y_gate.wide.fluid_rows_floor (an integer >= 3) rows with q > 0.5 between the q = 0.5 contour and the wall, counted with the
     local wall-normal cell size: y_plug.measure_fluid_rows / rows_refusal, the generator's own rule. Every other kind is checked as before.

NEGATIVES (calibration, run by default and required to FAIL on the specific check): an inverted cell; a gap below 3 epsilonC (gap_D0 0.145: MEASURED 2.855 epsilonC at the apex; gap_D0 0.15 measures 3.055 on the cell centres and passes);
a shifted cells_ref centroid; a count mismatch (nInternalFaces + 1). For the wide kind the gap negative is replaced by two: the stadium shifted +0.26 um toward the upper wall
(2 fluid rows; DECISIONS R4, the threshold is a 0.2534 um shift) and y_gate.wide.fluid_rows_floor 2. The script exits 1 if the real check fails or if any negative is NOT refused.

    check_saddle_mesh.py [--controls PATH] [--series s261_smoke] [--no-negatives]      exit 0 pass, 1 fail, 2 series absent / bad usage
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CASE = ROOT / "cases/AM2020_planar_mural_detachment"
sys.path.insert(0, str(CASE / "scripts/y_gate"))
import y_plug  # noqa: E402  (stdlib only)

CENTROID_TOL_M = 1e-12        # float rounding of the replica is ~1e-20 m; one tenth of a cell is ~1e-7 m
REL_TOL = 1e-9
GAP_FLOOR_EPS = 3.0
PIN_KEYS = (("blockMeshDict", "blockMeshDict_sha256"), ("points_ref", "points_ref_sha256"), ("cells_ref", "cells_ref_sha256"),
            ("wall_ref", "wall_ref_sha256"), ("quads_ref", "quads_ref_sha256"))


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(controls: dict, case: Path, name: str) -> dict:
    s = controls["series"][name]
    m = s["y_gate"]["mesh"]
    d = {"series": s, "mesh": m, "case": case, "name": name}
    d["points"] = y_plug.read_npy_2d(case / m["points_ref"])
    d["cells"] = y_plug.read_npy_2d(case / m["cells_ref"])
    d["wall"] = y_plug.read_npy_2d(case / m["wall_ref"])
    d["quads"] = y_plug.read_npy_2d(case / m["quads_ref"])
    d["dict_text"] = (case / m["blockMeshDict"]).read_text()
    return d


def cell_geometry(pts, q):
    """-> (signed area, centroid x, centroid y, shortest edge) of the quad of point ids q (counter-clockwise gives a positive area)."""
    p = [pts[i] for i in q]
    cross = [p[i][0] * p[(i + 1) % 4][1] - p[(i + 1) % 4][0] * p[i][1] for i in range(4)]
    a = 0.5 * sum(cross)
    if a == 0.0:
        return 0.0, p[0][0], p[0][1], 0.0
    cx = sum((p[i][0] + p[(i + 1) % 4][0]) * cross[i] for i in range(4)) / (6.0 * a)
    cy = sum((p[i][1] + p[(i + 1) % 4][1]) * cross[i] for i in range(4)) / (6.0 * a)
    e = min(math.hypot(p[i][0] - p[(i + 1) % 4][0], p[i][1] - p[(i + 1) % 4][1]) for i in range(4))
    return a, cx, cy, e


def check(d: dict, verify_pins: bool = True, tag: str = "") -> list:
    """-> the list of problems (empty = pass); each is 'check N: text'."""
    m, case, s = d["mesh"], d["case"], d["series"]
    problems = []
    c = m["counts"]
    pt = m["patches"]
    # 1. pins
    if verify_pins:
        for rel, shak in PIN_KEYS:
            f = case / m[rel]
            if not f.is_file():
                problems.append(f"check 1: {m[rel]} is not a file")
            elif sha256(f) != m[shak]:
                problems.append(f"check 1: {m[rel]} sha256 {sha256(f)} != the pin {m[shak]}")
    # 2. counts
    n = c["nCells"]
    npts = len(d["points"])
    for what, got, want in (("cells_ref rows", len(d["cells"]), n), ("quads_ref rows", len(d["quads"]), n), ("points_ref rows", npts, m["points_ref_n"]),
                            ("2 x points_ref rows = nPoints", 2 * npts, c["nPoints"]), ("wall_ref rows = wall faces", len(d["wall"]), pt["wall"]),
                            ("front faces = nCells", pt["front"], n), ("back faces = nCells", pt["back"], n)):
        if got != want:
            problems.append(f"check 2: {what} {got} != {want}")
    if problems:
        return problems          # the arrays do not describe the mesh the controls pin: nothing below is meaningful
    inc = {}
    bad_id = 0
    for q in d["quads"]:
        ids = [int(v) for v in q]
        if any(v != int(v) for v in q) or any(not 0 <= i < npts for i in ids) or len(set(ids)) != 4:
            bad_id += 1
            continue
        for i in range(4):
            k = (min(ids[i], ids[(i + 1) % 4]), max(ids[i], ids[(i + 1) % 4]))
            inc[k] = inc.get(k, 0) + 1
    if bad_id:
        problems.append(f"check 2: {bad_id} quads with an id out of range, non-integer or repeated")
        return problems
    shared = sum(1 for v in inc.values() if v == 2)
    boundary = [k for k, v in inc.items() if v == 1]
    over = sum(1 for v in inc.values() if v > 2)
    nbnd = pt["inlet"] + pt["outlet"] + pt["wall"]
    if over:
        problems.append(f"check 2: {over} edges are used by more than two cells")
    if shared != c["nInternalFaces"]:
        problems.append(f"check 2: Euler: {shared} edges shared by two cells != nInternalFaces {c['nInternalFaces']}")
    if len(boundary) != nbnd:
        problems.append(f"check 2: Euler: {len(boundary)} edges of one cell != inlet + outlet + wall = {nbnd}")
    if c["nFaces"] != c["nInternalFaces"] + nbnd + 2 * n:
        problems.append(f"check 2: nFaces {c['nFaces']} != nInternalFaces + boundary + 2 nCells = {c['nInternalFaces'] + nbnd + 2 * n}")
    # 3. + 4. signed areas, centroids
    pts = d["points"]
    n_inv = 0
    first_inv = None
    n_cent = 0
    n_size = 0
    first_cent = None
    centres = []
    for i, q in enumerate(d["quads"]):
        a, cx, cy, e = cell_geometry(pts, [int(v) for v in q])
        centres.append((cx, cy))
        if not a > 0.0:
            n_inv += 1
            first_inv = i if first_inv is None else first_inv
            continue
        r = d["cells"][i]
        if abs(r[0] - cx) > CENTROID_TOL_M or abs(r[1] - cy) > CENTROID_TOL_M:
            n_cent += 1
            first_cent = i if first_cent is None else first_cent
        if abs(r[2] - math.sqrt(a)) > REL_TOL * math.sqrt(a) or abs(r[3] - e) > REL_TOL * e:
            n_size += 1
    if n_inv:
        problems.append(f"check 3: {n_inv} inverted or zero-area cells (signed area <= 0), the first is cell {first_inv}")
    if n_cent:
        problems.append(f"check 4: {n_cent} cells whose cells_ref centroid is off the points/quads centroid by more than {CENTROID_TOL_M:g} m, the first is cell {first_cent}")
    if n_size:
        problems.append(f"check 4: {n_size} cells whose sqrt(area) or shortest edge disagrees with the points/quads by more than {REL_TOL:g} relative")
    if n_inv:
        return problems
    # 5. wall_ref = the wall patch's boundary edges
    key = {}
    for i, p in enumerate(pts):
        key[(round(p[0] * 1e12), round(p[1] * 1e12))] = i

    def pid(x, y):
        kx, ky = round(x * 1e12), round(y * 1e12)
        for dx in (0, -1, 1):
            for dy in (0, -1, 1):
                if (kx + dx, ky + dy) in key:
                    return key[(kx + dx, ky + dy)]
        return None
    bset = set(boundary)
    wall_edges = set()
    n_off = 0
    for sgm in d["wall"]:
        a, b = pid(sgm[0], sgm[1]), pid(sgm[2], sgm[3])
        k = None if a is None or b is None else (min(a, b), max(a, b))
        if k is None or k not in bset:
            n_off += 1
        else:
            wall_edges.add(k)
    if n_off:
        problems.append(f"check 5: {n_off} wall_ref segments are not boundary edges of the quad mesh")
    if len(wall_edges) != len(d["wall"]) - n_off:
        problems.append("check 5: wall_ref repeats a segment")
    rest = [k for k in boundary if k not in wall_edges]
    xmin = min(p[0] for p in pts)
    inlet = [k for k in rest if pts[k[0]][0] == xmin and pts[k[1]][0] == xmin]
    if not n_off and (len(rest) != pt["inlet"] + pt["outlet"] or len(inlet) != pt["inlet"]):
        problems.append(f"check 5: the non-wall boundary edges are {len(rest)} (inlet at x = xmin {len(inlet)}), the patches say inlet {pt['inlet']} + outlet {pt['outlet']}")
    if n_off:
        return problems
    # 6. the measured gap
    sc = s["clot_override"]
    geo = s["geometry_override"]
    D0 = s["y_gate"]["geometry_sim"]["D0_m"]
    eps = geo["interface_width_m"]
    p = {k: sc[k] for k in y_plug.STADIUM_KEYS if k in sc}
    anchors = y_plug.dict_anchors(d["dict_text"])
    cf = y_plug.c_field_stadium(centres, p, D0, eps, anchors)
    if s["y_gate"].get("kind", "gate") == "wide":
        # BATCH 86 (design 2026-10-18-case-y-wide-clot-nofriction.md rev. 2 + 2.1 section 1; Alireza 2026-10-18/19, who waived the 3 epsilonC floor for this kind): the MEASURED
        # row rule, the generator's own (create_cases.py y_wide_floors: y_plug.measure_fluid_rows / rows_refusal at y_gate.wide.fluid_rows_floor), in place of the floor below.
        floor = s["y_gate"]["wide"]["fluid_rows_floor"]
        if not (isinstance(floor, int) and not isinstance(floor, bool) and floor >= y_plug.FLUID_ROWS_FLOOR):
            problems.append(f"check 6: y_gate.wide.fluid_rows_floor {floor!r} must be an integer >= {y_plug.FLUID_ROWS_FLOOR} (Alireza 2026-10-18/19: about 3 cells of fluid to each wall)")
            return problems
        rows = y_plug.measure_fluid_rows(centres, cf, [tuple(r) for r in d["wall"]], eps)
        d["gap"] = rows
        try:
            y_plug.rows_refusal(rows, f"series {d['name']}", floor)
        except ValueError as e:
            problems.append(f"check 6: {e}")
        return problems
    gap = y_plug.measure_wall_gap(centres, cf, [tuple(r) for r in d["wall"]], eps)
    g = gap["gap_all_m"]
    d["gap"] = gap
    if g is not None and g < GAP_FLOOR_EPS * eps:
        problems.append(f"check 6: the measured fluid gap is {g:.4e} m = {g / eps:.3f} epsilonC, below the {GAP_FLOOR_EPS:g} floor (at x, y = {gap['at_all_xy_m'][0]:.4e}, {gap['at_all_xy_m'][1]:.4e} m)")
    return problems


def negatives(d: dict) -> list:
    """-> [(name, expected check tag, problems)] for four deliberately broken inputs."""
    import copy
    out = []
    # (a) an inverted cell: one quad's vertex order reversed
    q2 = list(d["quads"])
    q2[1234] = tuple(reversed(q2[1234]))
    out.append(("an inverted cell", "check 3", check(dict(d, quads=q2), verify_pins=False)))
    s2 = copy.deepcopy(d["series"])
    if s2["y_gate"].get("kind", "gate") == "wide":
        # (b, wide) 2 fluid rows: the stadium shifted 0.26 um further toward the upper wall (DECISIONS R4: the measured threshold is a 0.2534 um shift; +0.26 um leaves 2 rows)
        s2["clot_override"]["shift_D0"] = s2["clot_override"]["shift_D0"] + 0.26e-6 / s2["y_gate"]["geometry_sim"]["D0_m"]
        out.append(("2 fluid rows (stadium shifted +0.26 um toward the upper wall)", "check 6", check(dict(d, series=s2), verify_pins=False)))
        # (b2, wide) the controls' floor lowered to 2: refused before any measurement
        s3 = copy.deepcopy(d["series"])
        s3["y_gate"]["wide"]["fluid_rows_floor"] = 2
        out.append(("y_gate.wide.fluid_rows_floor 2", "check 6", check(dict(d, series=s3), verify_pins=False)))
    else:
        # (b) a gap below 3 epsilonC: the stadium front moved to gap_D0 0.145 (measured 2.855 epsilonC; 0.15 is 2.917 by arithmetic but 3.055 on the cell centres, which pass)
        s2["clot_override"]["gap_D0"] = 0.145
        out.append(("a gap below 3 epsilonC (gap_D0 0.145)", "check 6", check(dict(d, series=s2), verify_pins=False)))
    # (c) a shifted cells_ref centroid: one cell moved by 1e-7 m
    c2 = list(d["cells"])
    r = c2[4321]
    c2[4321] = (r[0] + 1e-7, r[1], r[2], r[3])
    out.append(("a shifted cells_ref centroid (1e-7 m)", "check 4", check(dict(d, cells=c2), verify_pins=False)))
    # (d) a count mismatch
    m2 = copy.deepcopy(d["mesh"])
    m2["counts"]["nInternalFaces"] += 1
    out.append(("a count mismatch (nInternalFaces + 1)", "check 2", check(dict(d, mesh=m2), verify_pins=False)))
    return out


def main(argv) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--controls", default=str(CASE / "constant/mainCaseControls.json"))
    ap.add_argument("--series", default="s261_smoke")
    ap.add_argument("--no-negatives", action="store_true")
    a = ap.parse_args(argv)
    cp = Path(a.controls)
    controls = json.loads(cp.read_text())
    if a.series not in controls.get("series", {}):
        print(f"series {a.series!r} is not in {cp}: nothing to check")
        return 2
    case = cp.resolve().parent.parent
    d = load(controls, case, a.series)
    probs = check(d)
    if probs:
        print(f"SADDLE MESH CHECK FAILED ({a.series}):")
        for p in probs:
            print("  " + p)
        return 1
    g = d["gap"]
    if d["series"]["y_gate"].get("kind", "gate") == "wide":
        gtext = (f"measured fluid rows (q > 0.5) upper {g['n_fluid_upper']} (gap {g['gap_upper_m']:.4e} m, dn {g['dn_upper_m']:.4e} m), lower {g['n_fluid_lower']} "
                 f"(gap {g['gap_lower_m']:.4e} m, dn {g['dn_lower_m']:.4e} m) (floor {d['series']['y_gate']['wide']['fluid_rows_floor']} rows; the 3 epsilonC floor is waived for the wide kind)")
    else:
        gtext = f"measured stadium gap {g['gap_all_m']:.4e} m = {g['gap_all_interface_widths']:.3f} epsilonC (floor {GAP_FLOOR_EPS:g})"
    print(f"{a.series}: {len(d['cells'])} cells, {len(d['points'])} z=0 points, Euler shared {d['mesh']['counts']['nInternalFaces']}, "
          f"all signed areas > 0, cells_ref centroids within {CENTROID_TOL_M:g} m, wall_ref = the wall boundary edges; " + gtext)
    if a.no_negatives:
        print("PASS (negatives not run)")
        return 0
    ok = True
    for name, tag, probs in negatives(d):
        hit = [p for p in probs if p.startswith(tag)]
        print(f"  NEGATIVE {name}: " + (f"REFUSED ({hit[0][:110]})" if hit else f"NOT REFUSED (problems: {probs})"))
        ok = ok and bool(hit)
    print("PASS" if ok else "FAIL: a negative was not refused, so the check does not discriminate")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
