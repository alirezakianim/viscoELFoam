#!/usr/bin/env python3
"""Validate the ax_ret wedge mesh OFFLINE, because there is no blockMesh here (design research/designs/2026-11-19-case-ax-retention.md rev. 3 section 3; S35 rev. 3 gate 2b).
Style of scripts/check_throat_mesh.py: synthesise exactly the points blockMesh + ax_taper.py write (cases/AM2020_planar_mural_detachment/scripts/ax_mesh.py `replica`), run the
checks on them, and run each check against a deliberately broken mesh so a pass means the checks discriminate. Stdlib only (plain python3).

CHECKS (on the points as WRITTEN: blockMesh's 12-digit base, scaled in double, `.17g`; OpenFOAM-13's own face and cell algorithms):
  1 wedge planes: every point within 1e-9 m of | |z| - |y| tan(half) |
  2 joins: the profile is flat outside the taper and the first and last intervals INSIDE it have |slope| <= R''max dx (R''max = pi^2 dR/(2 TL^2), the cosine's own curvature at the
    joins: the sampled form of "zero slope at both joins"; a mesh of cell size dx cannot show 1e-9, a cone shows 0.37 against 0.065)
  3 monotone: wall radius non-increasing everywhere, strictly decreasing inside the taper, and > 0 everywhere
  4 volumes: no cell with a non-positive volume
  5 floors: the narrowest lumen radius >= 3 epsilonC (design s3 floor), measured on the points
  6 counts: points, cells, faces, internal faces and every patch equal the blocking's (the design's 86,254 / 42,650 / 170,650 / 84,397; 50 / 50 / 853 / 0 / 42,650 / 42,650);
    6b points: every point within 1e-9 m of the design replica (only when the counts agree)
  7 max |n_x| over every front and back face <= AX_NX_MAX (S35 rev. 3 R1: 1e-8)
  8 S35's R5 ratio R_P = a_P y_P^2 / (2 V_P) inside [0.95, 1.45] for every cell
  9 max non-orthogonality within the design's 29.8 +- 0.5 deg

    check_ax_mesh.py                       everything below; exit 0 only if every item behaves
    check_ax_mesh.py --section S           S in calibration | positive | negatives | gate | taper
    check_ax_mesh.py --negative NAME       ONE negative; exit 0 iff the validator FAILS it for its stated check (and passes the checks it must not touch); exit 1 otherwise
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "cases/AM2020_planar_mural_detachment/scripts"
sys.path.insert(0, str(SCRIPTS))
import ax_mesh as A      # noqa: E402
import ax_mesh_gate as GATE  # noqa: E402
import ax_taper as T     # noqa: E402

G_DESIGN = {k: A.GEOMETRY[k] for k in A.KEYS}
DESIGN = A.geometry(G_DESIGN)
DESIGN_NON_ORTH = (29.8, 0.5)                # design s3
NEGATIVES = ("n1_y_only", "n2_cone", "n3_non_monotone", "n4_inverted_cell", "n5_gap_below_floor", "n6_wrong_cell_count", "n7a_rotated_1e6", "n7b_jitter_1e10", "n8_dc_image")


# ---- the validator -------------------------------------------------------------------------------------------------------------------------------------------------------
def station_wall(mesh: dict):
    geo = mesh["geo"]
    nr = geo["nr"]
    return [(mesh["points"][A.pid(nr, i, nr, 1)]) for i in range(geo["nx"] + 1)]


def validate(mesh: dict, dc_scale: float = 1.0) -> dict:
    """-> {check id: (ok, detail)}; `mesh` is ax_mesh.replica's shape. Every threshold is a design number (DESIGN) or an S35 number, none scales with the mesh under test."""
    out: dict = {}
    pts = mesh["points"]
    tan_half = math.tan(DESIGN["half_rad"])
    flat = max(abs(abs(z) - abs(y) * tan_half) for _, y, z in pts)
    out["1"] = (flat <= A.PLANE_TOL_M, f"max wedge-plane deviation {flat:.3e} m (limit {A.PLANE_TOL_M:.0e})")
    wall = station_wall(mesh)
    X = [w[0] for w in wall]
    Rw = [math.copysign(math.hypot(w[1], w[2]), w[1]) for w in wall]     # signed: a wall that crosses the axis must read a negative radius
    x1, x2, R0 = DESIGN["x1"], DESIGN["x2"], DESIGN["R0"]
    rpp = math.pi ** 2 * DESIGN["dR"] / (2.0 * (x2 - x1) ** 2)
    dx = mesh["geo"]["L"] / mesh["geo"]["nx"]
    slopes = [(Rw[i + 1] - Rw[i]) / (X[i + 1] - X[i]) if X[i + 1] != X[i] else float("nan") for i in range(len(X) - 1)]
    inside = [i for i in range(len(slopes)) if X[i] >= x1 and X[i + 1] <= x2]
    outside = [i for i in range(len(slopes)) if X[i + 1] <= x1 or X[i] >= x2]
    flat_dev = max(abs(Rw[i + 1] - Rw[i]) for i in outside)
    first, last = abs(slopes[inside[0]]), abs(slopes[inside[-1]])
    bound = rpp * dx
    ok2 = flat_dev <= A.POINT_TOL_M and first <= bound and last <= bound
    out["2"] = (ok2, f"flat parts: radius step {flat_dev:.2e} m (limit {A.POINT_TOL_M:.0e}, the point tolerance); first/last slope inside the taper {first:.4f} / {last:.4f} (bound R''max dx = {bound:.4f}; a cone reads {DESIGN['dR'] / (x2 - x1):.4f})")
    dec = max(Rw[i + 1] - Rw[i] for i in range(len(Rw) - 1))
    strict = max(Rw[i + 1] - Rw[i] for i in inside)
    ok3 = dec <= A.POINT_TOL_M and strict < 0 and min(Rw) > 0
    out["3"] = (ok3, f"max step of the wall radius {dec:.2e} m (limit {A.POINT_TOL_M:.0e}), max step inside the taper {strict:.2e} m (must be < 0), min radius {min(Rw):.4g} m (must be > 0)")
    g = A.geometry_of(mesh)
    a = A.analyse(mesh, g, dc_scale)
    out["4"] = (a["n_nonpositive_V"] == 0, f"{a['n_nonpositive_V']} cells with V <= 0 (min V {a['min_V']:.3e} m3, sum V {a['sum_V']:.6e} m3)")
    gap = min(Rw) / DESIGN["epsilonC"]
    out["5"] = (gap >= A.FLOOR_EPSILONS, f"narrowest lumen radius {min(Rw):.4g} m = {gap:.3f} epsilonC (floor {A.FLOOR_EPSILONS})")
    c, p = A.mesh_counts(mesh)
    ok6 = c == A.DESIGN_COUNTS and p == A.DESIGN_PATCHES
    out["6"] = (ok6, f"counts {c} patches {p}" + ("" if ok6 else f"  (design {A.DESIGN_COUNTS} {A.DESIGN_PATCHES})"))
    if ok6:
        d1, u1 = GATE.directed_max(pts, A.replica(DESIGN)["points"])
        out["6b"] = (d1 <= A.POINT_TOL_M and not u1, f"max distance to the design replica {d1:.3e} m (limit {A.POINT_TOL_M:.0e}), {u1} unmatched")
    out["7"] = (a["nx_max"] <= A.AX_NX_MAX, f"max |n_x| on the wedge faces {a['nx_max']:.3e} (bound {A.AX_NX_MAX:.0e})")
    lo, hi = A.R5_BAND
    if a["R_finite"] and a["R_off"]:
        rmin = min(a["R_off"][0], a["R_axis"][0]); rmax = max(a["R_off"][1], a["R_axis"][1])
        out["8"] = (lo <= rmin and rmax <= hi, f"R5 off axis {a['R_off'][0]:.4f}-{a['R_off'][1]:.4f}, axis cells {a['R_axis'][0]:.4f}-{a['R_axis'][1]:.4f} (band [{lo}, {hi}])")
    else:
        out["8"] = (False, "R5 not finite (a cell volume <= 0 or a zero distance)")
    no = a["non_orth_max_deg"]
    out["9"] = (abs(no - DESIGN_NON_ORTH[0]) <= DESIGN_NON_ORTH[1], f"max non-orthogonality {no:.3f} deg (design {DESIGN_NON_ORTH[0]} +- {DESIGN_NON_ORTH[1]})")
    out["_analysis"] = a
    return out


def report(res: dict) -> str:
    return "\n".join(f"    check {k:2s} {'PASS' if v[0] else 'FAIL'}  {v[1]}" for k, v in res.items() if not k.startswith("_"))


# ---- the broken meshes -----------------------------------------------------------------------------------------------------------------------------------------------------
def with_geo(**kw) -> dict:
    g = dict(G_DESIGN); g.update(kw)
    return A.geometry(g)


def make(name: str) -> tuple[dict, float]:
    """-> (mesh, dc_scale). Each negative is one defect."""
    D = DESIGN
    if name == "n1_y_only":                        # the apply_throat.py map on a wedge: y scaled, z not
        return A.replica(D, y_only=True), 1.0
    if name == "n2_cone":                          # a linear taper over the same length: a slope jump at x1 and x2
        return A.replica(D, profile=lambda x: D["R0"] if x <= D["x1"] else (D["R1"] if x >= D["x2"] else D["R0"] - D["dR"] * (x - D["x1"]) / (D["x2"] - D["x1"]))), 1.0
    if name == "n3_non_monotone":                  # the cosine plus a 2% R0 bump sin^4(pi s) sin(8 pi s): the same joins and curvature there as the cosine (sin^4 flattens both ends), so only the monotonicity sees it
        def prof(x):
            base = T.radius(x, D["R0"], D["R1"], D["x1"], D["x2"])
            if D["x1"] < x < D["x2"]:
                sx = (x - D["x1"]) / (D["x2"] - D["x1"])
                base += 0.02 * D["R0"] * math.sin(math.pi * sx) ** 4 * math.sin(8.0 * math.pi * sx)
            return base
        return A.replica(D, profile=prof), 1.0
    if name == "n4_inverted_cell":                 # one station of the parent moved past its neighbour: the next cell is inside out
        m = A.replica(D)
        nr, i0 = D["nr"], 200
        for k in range(2 * nr + 1):
            q = A.pid(nr, i0, 0, 1) - nr + k
            x, y, z = m["points"][q]
            m["points"][q] = (x + 1.5 * D["dx"], y, z)
        return m, 1.0
    if name == "n5_gap_below_floor":               # R1 = 0.25 R0: radius 7.29 um < 3 epsilonC = 9 um
        return A.replica(with_geo(d1_over_D0=0.25)), 1.0
    if name == "n6_wrong_cell_count":              # nr 40
        return A.replica(with_geo(nr=40)), 1.0
    if name == "n7a_rotated_1e6":                  # S35 rev. 3 gate 2b's negative: the whole mesh rotated by 1e-6 rad about z
        m = A.replica(D)
        c, s = math.cos(1e-6), math.sin(1e-6)
        m["points"] = [(x * c - y * s, x * s + y * c, z) for x, y, z in m["points"]]
        return m, 1.0
    if name == "n7b_jitter_1e10":                  # alternate columns out of the wedge plane by 1e-10 m: inside check 1's 1e-9 m
        m = A.replica(D)
        nr = D["nr"]
        for i in range(1, D["nx"] + 1, 2):
            for k in range(2 * nr + 1):
                if k != nr:
                    q = i * (2 * nr + 1) + k
                    x, y, z = m["points"][q]
                    m["points"][q] = (x, y, z + 1e-10)
        return m, 1.0
    if name == "n8_dc_image":                      # dc taken as the image distance (x 0.5): S35 na03 E4
        return A.replica(D), 0.5
    raise SystemExit(f"unknown negative {name!r}; one of {NEGATIVES}")


# the stated check each negative must FAIL, and the checks it must NOT trip (so the stated check is the one that sees it)
STATED = {
    "n1_y_only": ("1", ()), "n2_cone": ("2", ("1", "3")), "n3_non_monotone": ("3", ("1", "2")), "n4_inverted_cell": ("4", ("1",)),
    "n5_gap_below_floor": ("5", ("1", "3")), "n6_wrong_cell_count": ("6", ("1",)), "n7a_rotated_1e6": ("7", ("1", "6b")),
    "n7b_jitter_1e10": ("7", ("1", "6b")), "n8_dc_image": ("8", ("1", "7")),
}


def run_negative(name: str, verbose: bool = True) -> bool:
    mesh, dcs = make(name)
    res = validate(mesh, dcs)
    stated, must_pass = STATED[name]
    fired = [k for k, v in res.items() if not k.startswith("_") and not v[0]]
    ok = (stated in fired) and all(res[k][0] for k in must_pass if k in res)
    if verbose:
        print(f"  {name}: validator FAILS check(s) {fired}; stated {stated}; must not trip {list(must_pass)} -> {'SEEN TO FAIL AS STATED' if ok else 'NOT AS STATED'}")
        print(report(res))
    return ok


# ---- calibration: the instrument itself ------------------------------------------------------------------------------------------------------------------------------------
def calibration() -> bool:
    ok = True
    # a straight tube: volume exact, R5 as S35 na03 reads it, n_x exactly 0
    geo = with_geo(d1_over_D0=1.0)
    m = A.replica(geo)
    a = A.analyse(m)
    exact = geo["L"] * geo["R0"] ** 2 * math.sin(geo["half_rad"]) * math.cos(geo["half_rad"])
    rel = abs(a["sum_V"] - exact) / exact
    print(f"  straight tube: sum V {a['sum_V']:.9e} vs L R0^2 sin cos {exact:.9e}: rel {rel:.2e} (limit 1e-6; the 12-digit points), R5 off {a['R_off'][0]:.4f}-{a['R_off'][1]:.4f}, axis {a['R_axis'][0]:.4f}-{a['R_axis'][1]:.4f}, max|n_x| {a['nx_max']:.2e}")
    ok &= rel < 1e-6 and 0.999 < a["R_off"][0] and a["R_off"][1] < 1.0375 and abs(a["R_axis"][0] - 4.0 / 3.0) < 1e-3 and a["nx_max"] < 1e-9
    # the taper's volume against a quadrature of the profile
    mt = A.replica(DESIGN)
    at = A.analyse(mt)
    n, s = 200000, 0.0
    for k in range(n):
        x = (k + 0.5) * DESIGN["L"] / n
        s += T.radius(x, DESIGN["R0"], DESIGN["R1"], DESIGN["x1"], DESIGN["x2"]) ** 2
    quad = s * DESIGN["L"] / n * math.sin(DESIGN["half_rad"]) * math.cos(DESIGN["half_rad"])
    rel2 = abs(at["sum_V"] - quad) / quad
    print(f"  tapered mesh: sum V {at['sum_V']:.9e} vs midpoint quadrature {quad:.9e}: rel {rel2:.2e} (limit 1e-5)")
    ok &= rel2 < 1e-5
    # the design's numbers, re-derived from the keys
    pk = DESIGN["peak_wall_angle_deg"]
    cc, pp = A.counts(DESIGN["nx"], DESIGN["nr"])
    print(f"  design numbers: peak wall angle {pk:.5f} deg (design 30.000), counts {cc == A.DESIGN_COUNTS and pp == A.DESIGN_PATCHES}, inlet area {DESIGN['inlet_area_m2']:.5e} m2 (design 3.70715e-11), "
          f"R1 {DESIGN['R1'] * 1e6:.3f} um = {DESIGN['R1'] / DESIGN['epsilonC']:.2f} epsilonC (design 7.7), dx {DESIGN['dx'] / DESIGN['D0']:.6f} D0 (design 0.010001)")
    ok &= abs(pk - 30.0) < 1e-3 and cc == A.DESIGN_COUNTS and pp == A.DESIGN_PATCHES and abs(DESIGN["inlet_area_m2"] - 3.70715e-11) < 1e-16 and abs(DESIGN["dx"] / DESIGN["D0"] - 0.010001) < 1e-6
    # the blockMeshDict text against the template's patch table and this vessel's numbers
    txt = A.wedge_mesh(G_DESIGN)
    tmpl = (ROOT / "cases/AM2020_straight_tube_growth_mechanics_smoke/template/system/blockMeshDict").read_text()
    faces = lambda t: re.findall(r"faces \(\(([\d ]+)\)\);", t)       # noqa: E731
    same = faces(txt) == [f for f in faces(tmpl)] or sorted(faces(txt)) == sorted(faces(tmpl))
    hexl = re.search(r"hex \(0 1 3 2 0 1 5 4\) \((\d+) (\d+) (\d+)\) simpleGrading \(1 1 1\)", txt)
    types = re.findall(r"(\w+)\s*\{\s*type (\w+);", txt)
    print(f"  blockMeshDict: face tuples equal the template's {same}; hex {hexl.groups() if hexl else None}; patches {types}")
    ok &= same and hexl is not None and hexl.groups() == ("853", "50", "1") and types == [("inlet", "patch"), ("outlet", "patch"), ("wall", "wall"), ("axis", "empty"), ("front", "wedge"), ("back", "wedge")]
    vs = [tuple(float(t) for t in m_.split()) for m_ in re.findall(r"(?m)^    \(([-0-9.e+ ]+)\)$", txt)]
    ok &= len(vs) == 6 and abs(vs[4][1] - DESIGN["Yw"]) < 1e-18 and abs(vs[4][2] - DESIGN["Zw"]) < 1e-18 and abs(vs[1][0] - DESIGN["L"]) < 1e-15 and vs[2][2] == -vs[4][2]
    # refusals are structural (an unread key) and the floors
    try:
        A.geometry(dict(G_DESIGN, stray=1.0)); ok = False; print("  unread key NOT refused")
    except ValueError:
        print("  an unread key is refused by ax_mesh.geometry")
    print(f"  floors: design refuses nothing {A.refusals(DESIGN) == []}; R1 0.25 R0 refused {A.refusals(with_geo(d1_over_D0=0.25)) != []}")
    ok &= A.refusals(DESIGN) == [] and A.refusals(with_geo(d1_over_D0=0.25)) != []
    # OBSERVATION: the design's negative 4 as worded (R1 = -0.1 R0) is an orientation-preserving point reflection through the axis; no cell inverts
    mi = A.replica(with_geo(d1_over_D0=-0.1))
    analysed = A.analyse(mi)
    print(f"  observation: R1 = -0.1 R0 gives {analysed['n_nonpositive_V']} cells with V <= 0 (min V {analysed['min_V']:.3e}); check 3 reads min radius {min(math.copysign(math.hypot(w[1], w[2]), w[1]) for w in station_wall(mi)):.3e} m")
    return ok


def positive() -> bool:
    res = validate(A.replica(DESIGN))
    print(report(res))
    a = res["_analysis"]
    print(f"  min V {a['min_V']:.4e} m3, sum V {a['sum_V']:.8e} m3, {a['n_axis_cells']} axis cells; replica 12-digit base -> .17g")
    return all(v[0] for k, v in res.items() if not k.startswith("_"))


# ---- gate fixtures and the taper CLI, on synthetic polyMesh files -----------------------------------------------------------------------------------------------------------------
def write_polymesh(mesh: dict, case: Path, fmt: str = "ascii") -> None:
    poly = case / "constant" / "polyMesh"
    poly.mkdir(parents=True, exist_ok=True)

    def head(cls, obj, note=""):
        return f'FoamFile\n{{\n    format {fmt};\n    class {cls};\n{note}    location "constant/polyMesh";\n    object {obj};\n}}\n\n\n'
    (poly / "points").write_text(head("vectorField", "points") + f"{len(mesh['points'])}\n(\n" + "\n".join(f"({x:.17g} {y:.17g} {z:.17g})" for x, y, z in mesh["points"]) + "\n)\n")
    (poly / "faces").write_text(head("faceList", "faces") + f"{len(mesh['faces'])}\n(\n" + "\n".join(f"{len(f)}({' '.join(map(str, f))})" for f in mesh["faces"]) + "\n)\n")
    c, _ = A.mesh_counts(mesh)
    note = f'    note        "nPoints:{c["nPoints"]}  nCells:{c["nCells"]}  nFaces:{c["nFaces"]}  nInternalFaces:{c["nInternalFaces"]}";\n'
    (poly / "owner").write_text(head("labelList", "owner", note) + f"{len(mesh['owner'])}\n(\n" + "\n".join(map(str, mesh["owner"])) + "\n)\n")
    (poly / "neighbour").write_text(head("labelList", "neighbour", note) + f"{len(mesh['neighbour'])}\n(\n" + "\n".join(map(str, mesh["neighbour"])) + "\n)\n")
    types = {"inlet": "patch", "outlet": "patch", "wall": "wall", "axis": "empty", "front": "wedge", "back": "wedge"}
    body = "".join(f"    {n}\n    {{\n        type {types[n]};\n        nFaces {mesh['patches'][n][1]};\n        startFace {mesh['patches'][n][0]};\n    }}\n" for n in A.PATCH_ORDER)
    (poly / "boundary").write_text(head("polyBoundaryMesh", "boundary") + f"6\n(\n{body})\n")
    cm = (f"Mesh stats\n    points:           {c['nPoints']}\n    faces:            {c['nFaces']}\n    internal faces:   {c['nInternalFaces']}\n    cells:            {c['nCells']}\n"
          f"Checking geometry...\n    Mesh non-orthogonality Max: {A.analyse(mesh)['non_orth_max_deg']:.4f} average: 3.1\n    Cell volumes OK.\n\nMesh OK.\n\nEnd\n")
    (case / "log.checkMesh").write_text(cm)
    (case / "log.blockMesh").write_text("blockMesh done\nEnd\n")


def gate_fixtures() -> bool:
    ok = True
    marker = A.marker(G_DESIGN)
    tmp = Path(tempfile.mkdtemp(prefix="ax_gate_fix_"))
    try:
        def case(name, mesh, fmt="ascii", mut=None):
            d = tmp / name
            (d / "constant").mkdir(parents=True)
            (d / "constant" / "axGate.json").write_text(json.dumps(marker))
            write_polymesh(mesh, d, fmt)
            if mut:
                mut(d)
            return d

        def gate(d, expect_ok, label):
            r = subprocess.run([sys.executable, "-B", str(SCRIPTS / "ax_mesh_gate.py"), str(d)], capture_output=True, text=True)
            line = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr[-300:]
            good = (r.returncode == 0) == expect_ok
            print(f"  gate fixture {label}: exit {r.returncode} (expected {0 if expect_ok else 1}) -> {'as stated' if good else 'WRONG'}: {line[:230]}")
            return good
        base = A.replica(DESIGN)
        ok &= gate(case("pos", base), True, "positive (the replica as written)")
        rot = A.replica(DESIGN)
        c_, s_ = math.cos(1e-6), math.sin(1e-6)
        rot["points"] = [(x * c_ - y * s_, x * s_ + y * c_, z) for x, y, z in rot["points"]]
        ok &= gate(case("rot", rot), False, "S35 gate 2b negative: rotated 1e-6 rad about z (reads n_x)")
        mv = A.replica(DESIGN)
        x, y, z = mv["points"][40000]
        mv["points"][40000] = (x, y + 1e-8, z)
        ok &= gate(case("moved", mv), False, "one point moved 1e-8 m (reads the replica distance)")
        ok &= gate(case("bin", base, "binary"), False, "points file says format binary")
        ok &= gate(case("badlog", base, mut=lambda d: (d / "log.checkMesh").write_text((d / "log.checkMesh").read_text().replace("Mesh OK.", "Failed 1 mesh checks."))), False, "checkMesh reports a failed check")
        def stray(d):
            m = json.loads((d / "constant" / "axGate.json").read_text())
            m["mesh"]["unread_key"] = 1
            (d / "constant" / "axGate.json").write_text(json.dumps(m))
        ok &= gate(case("stray", base, mut=stray), False, "a marker key nothing reads")
        nr40 = A.replica(with_geo(nr=40))
        ok &= gate(case("nr40", nr40), False, "nr 40 (the counts)")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return ok


def taper_cli() -> bool:
    ok = True
    marker = A.marker(G_DESIGN)
    tmp = Path(tempfile.mkdtemp(prefix="ax_taper_cli_"))
    try:
        d = tmp / "case"
        (d / "constant").mkdir(parents=True)
        (d / "constant" / "axGate.json").write_text(json.dumps(marker))
        base = {"points": A.base_points(DESIGN)}
        poly = d / "constant" / "polyMesh"
        poly.mkdir(parents=True)
        (poly / "points").write_text('FoamFile\n{\n    format ascii;\n    class vectorField;\n    object points;\n}\n\n\n'
                                     f"{len(base['points'])}\n(\n" + "\n".join("(%.12g %.12g %.12g)" % p for p in base["points"]) + "\n)\n")
        env = dict(**__import__("os").environ)
        r = subprocess.run([sys.executable, "-B", str(SCRIPTS / "ax_taper.py"), ".", "constant/axGate.json"], cwd=d, capture_output=True, text=True, env=env)
        print(f"  ax_taper.py on the straight wedge: exit {r.returncode}: {r.stdout.strip()[:200]}{r.stderr.strip()[:200]}")
        ok &= r.returncode == 0
        got = [tuple(float(t) for t in m.split()) for m in re.findall(r"\(([-0-9.e+ ]+)\)", (poly / "points").read_text().split("\n(\n", 1)[1])]
        rep = A.replica(DESIGN)["points"]
        dmax = max(max(abs(a - b) for a, b in zip(p, q)) for p, q in zip(got, rep))
        print(f"  written points vs the replica: {len(got)} points, max |difference| {dmax:.3e} m (must be exactly 0: the same double arithmetic)")
        ok &= len(got) == len(rep) and dmax == 0.0
        r2 = subprocess.run([sys.executable, "-B", str(SCRIPTS / "ax_taper.py"), ".", "constant/axGate.json"], cwd=d, capture_output=True, text=True, env=env)
        print(f"  second run (would scale twice): exit {r2.returncode} (must be non-zero): {(r2.stderr or r2.stdout).strip()[:160]}")
        ok &= r2.returncode != 0
        bad = dict(marker, geometry=dict(marker["geometry"], d1_over_D0=1.2))
        (d / "constant" / "axGate_bad.json").write_text(json.dumps(bad))
        (poly / "points").write_text('FoamFile\n{\n    format ascii;\n    class vectorField;\n    object points;\n}\n\n\n'
                                     f"{len(base['points'])}\n(\n" + "\n".join("(%.12g %.12g %.12g)" % p for p in base["points"]) + "\n)\n")
        r3 = subprocess.run([sys.executable, "-B", str(SCRIPTS / "ax_taper.py"), ".", "constant/axGate_bad.json"], cwd=d, capture_output=True, text=True, env=env)
        print(f"  R1 > R0 (a widening): exit {r3.returncode} (must be non-zero): {(r3.stderr or r3.stdout).strip()[:160]}")
        ok &= r3.returncode != 0
        # RUN 20261121-092018 (BATCH 93): blockMesh writes the points of ONE column with x differing in the last binary digits
        # (101 outlet points, 4 exactly equal to the largest x). ax_taper.py must find the column by tolerance, not by equality.
        G0 = A.geometry(marker["geometry"])
        # as in the returned mesh: the points near the axis hold the largest x, the outer points sit one last digit lower
        jit = [((x * (1.0 - 2.0 ** -52)) if y > 0.5 * G0["Yw"] else x, y, z) for (x, y, z) in base["points"]]
        xm = max(p[0] for p in jit)
        old_y = max(p[1] for p in jit if p[0] == xm)                       # the rule ax_taper.py used before the fix
        print(f"  last-digit jitter: exact-equality column keeps {sum(1 for p in jit if p[0] == xm)} points, tallest {old_y:.6g} m "
              f"(the wall is {G0['Yw']:.6g} m): the old rule {'REFUSES' if abs(old_y - G0['Yw']) > T.STRAIGHT_REL_TOL * G0['Yw'] else 'accepts'} it")
        ok &= abs(old_y - G0["Yw"]) > T.STRAIGHT_REL_TOL * G0["Yw"]       # the fixture has teeth: the old rule fails on it
        (poly / "points").write_text('FoamFile\n{\n    format ascii;\n    class vectorField;\n    object points;\n}\n\n\n'
                                     f"{len(jit)}\n(\n" + "\n".join("(%.17g %.17g %.17g)" % p for p in jit) + "\n)\n")
        r4 = subprocess.run([sys.executable, "-B", str(SCRIPTS / "ax_taper.py"), ".", "constant/axGate.json"], cwd=d, capture_output=True, text=True, env=env)
        print(f"  ax_taper.py on the jittered straight wedge: exit {r4.returncode} (must be 0): {(r4.stdout or r4.stderr).strip()[:160]}")
        ok &= r4.returncode == 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--section", choices=("calibration", "positive", "negatives", "gate", "taper"))
    ap.add_argument("--negative", choices=NEGATIVES)
    a = ap.parse_args()
    if a.negative:
        return 0 if run_negative(a.negative) else 1
    ok = True
    for name, fn in (("calibration", calibration), ("positive", positive), ("negatives", lambda: all([run_negative(n) for n in NEGATIVES])), ("gate", gate_fixtures), ("taper", taper_cli)):
        if a.section and a.section != name:
            continue
        print(f"\n[{name}]")
        r = bool(fn())
        print(f"[{name}] {'OK' if r else 'FAILED'}")
        ok &= r
    print("\nAX MESH CHECK " + ("OK" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
