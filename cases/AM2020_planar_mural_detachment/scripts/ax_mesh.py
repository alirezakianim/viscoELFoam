#!/usr/bin/env python3
"""The ax_ret mesh writer and its replica (design research/designs/2026-11-19-case-ax-retention.md rev. 3 sections 2, 3, 10 piece 1; S35 rev. 3 gate 2b). Stdlib only.

Route B, a new geometry: ONE hex block (a 5 degree wedge with a collapsed axis edge, the template's blocking), blockMesh, then ax_taper.py's point displacement. Beside
mural_gen.planar_mesh (cases/AM2020_mural_geometry_gate/scripts/create_cases.py L62), which is imported unchanged and never edited.

    geometry(g)      -> the derived numbers of the series block's `ax_gate` keys (KEYS); refuses an unknown or missing key, never a physical value
    wedge_mesh(g)    -> the system/blockMeshDict text (patches inlet, outlet, wall, axis (empty, 0 faces), front, back (wedge): the patch names of the Y mesh, never the template's)
    refusals(geo)    -> the resolution floors as a list of reasons (the generator's `ax_floors` refuses on a non-empty list): each lumen gap >= 3 epsilonC
    marker(g)        -> the constant/axGate.json dict (the Allrun mesh-gate branch keys on this file, as on yGate.json)
    replica(geo)     -> the mesh blockMesh + ax_taper.py write, built here: points (blockMesh's 12-digit base, scaled in double), the faces, owner, neighbour and patches
    geometry_of(mesh)-> OpenFOAM-13's own face centres/areas (OpenFOAM-13 face::areaAndCentre, faceTemplates.C L79-149) and cell centres/volumes (primitiveMeshCellCentresAndVols.C
                        L76-154), read from /Volumes/OpenFOAM-13/source on 2026-11-20
    analyse(mesh)    -> volumes, max|n_x| on the wedge faces, S35's R5 ratio per cell, max non-orthogonality
    read_polymesh(d) -> the same mesh dict from a real constant/polyMesh (ascii), so the Colab gate and the offline validator share ONE code path
"""
from __future__ import annotations

import json
import math
import re
from functools import lru_cache
from pathlib import Path

import ax_taper

HERE = Path(__file__).resolve().parent

# ---- the pinned design (case design s2, s3; every number and its source) ----------------------------------------------------------------------------------------------------
GEOMETRY = {
    "_every_number_and_its_source": {
        "D0_m": "5.8333333333333326e-05: the sim D0, 3 mm x 0.019444 (design s2; scripts/y_gate/y_mm_mesh.py D0_M, the Y series' own number)",
        "d1_over_D0": "0.7937: Murray 2^(-1/3) to the 4 digits the Y daughters use ([Y] s2, geometry_sim.d1_over_D0); the narrowing is a round daughter of diameter 0.7937 D0, R1 = 0.39685 D0, dR = 0.10315 D0",
        "parent_length_D0": "4.25: 1.43 rear clearance + 2.667 clot + 0.154 gap to the taper + 0.0 taper start (design s2 'Lengths', [06n] s2)",
        "taper_length_D0": "0.28064: l = dR pi / (2 tan 30 deg), the cosine profile with a 30 degree PEAK wall angle (decision A; design s2 'Taper')",
        "daughter_length_D0": "4.0 (design s2, [06n] s2)",
        "wedge_angle_deg": "5: the template blockMeshDict's wedge (+-2.5 deg about the x-y plane; the axis is x)",
        "nx": "853 = round(8.53064 D0 / 0.01 D0) (design s3: h = D0/100)",
        "nr": "50 radial cells everywhere, one block (decision B; design s3)",
        "epsilonC_m": "3e-06: the card's interface width ([Y]; design s3 'epsilonC')",
    },
    "D0_m": 5.8333333333333326e-05,
    "d1_over_D0": 0.7937,
    "parent_length_D0": 4.25,
    "taper_length_D0": 0.28064,
    "daughter_length_D0": 4.0,
    "wedge_angle_deg": 5.0,
    "nx": 853,
    "nr": 50,
    "epsilonC_m": 3e-06,
}
KEYS = tuple(k for k in GEOMETRY if not k.startswith("_"))
# design s3 table: counts and patches of the pinned mesh (counted from the blocking, derived; the replica must reproduce them)
DESIGN_COUNTS = {"nPoints": 86254, "nCells": 42650, "nFaces": 170650, "nInternalFaces": 84397}
DESIGN_PATCHES = {"inlet": 50, "outlet": 50, "wall": 853, "axis": 0, "front": 42650, "back": 42650}
AX_NX_MAX = 1e-8                 # S35 rev. 3 R1's n_x clause (09 B1); the case does not set it (design s3 check 7)
R5_BAND = (0.95, 1.45)           # S35 rev. 3 s5 R5 and gate 2b
POINT_TOL_M = 1e-9               # design 11.1: every point within 1e-9 m of the replica
PLANE_TOL_M = 1e-9               # design 11.1: wedge planes flat to 1e-9 m
NON_ORTH_TOL_DEG = 0.5           # design s3: 29.8 +- 0.5 (the Y gate's +-0.5 rule); the CENTRE is the replica's own value (marker), not the design's estimate
FLOOR_EPSILONS = 3               # design s3: each lumen gap >= 3 epsilonC
PATCH_ORDER = ("inlet", "outlet", "wall", "axis", "front", "back")


def geometry(g: dict) -> dict:
    """Derived numbers. Structural refusals only (keys, types, signs of the counts): a non-physical R1 is the VALIDATOR's to see (checks 4 and 5), so the negatives can build it."""
    keys = {k for k in g if not k.startswith("_")}
    if keys != set(KEYS):
        raise ValueError(f"ax_gate keys differ from the ones the writer reads: missing {sorted(set(KEYS) - keys)}, unread {sorted(keys - set(KEYS))} (no silently inert key)")
    for k in KEYS:
        if isinstance(g[k], bool) or not isinstance(g[k], (int, float)):
            raise ValueError(f"ax_gate.{k} must be a number, got {g[k]!r}")
    nx, nr = g["nx"], g["nr"]
    if nx != int(nx) or nr != int(nr) or nx < 2 or nr < 2:
        raise ValueError(f"nx {nx} and nr {nr} must be integers >= 2")
    nx, nr = int(nx), int(nr)
    if not 0.0 < g["wedge_angle_deg"] < 10.0:
        raise ValueError("wedge_angle_deg must lie in (0, 10)")
    if g["taper_length_D0"] <= 0 or g["parent_length_D0"] <= 0 or g["daughter_length_D0"] <= 0 or g["D0_m"] <= 0:
        raise ValueError("lengths and D0 must be positive")
    D0 = float(g["D0_m"])
    half = math.radians(g["wedge_angle_deg"] / 2.0)
    R0, R1 = D0 / 2.0, g["d1_over_D0"] * D0 / 2.0
    x1 = g["parent_length_D0"] * D0
    x2 = x1 + g["taper_length_D0"] * D0
    L = x2 + g["daughter_length_D0"] * D0
    dR = R0 - R1
    return {
        "D0": D0, "R0": R0, "R1": R1, "dR": dR, "x1": x1, "x2": x2, "L": L, "nx": nx, "nr": nr, "half_rad": half,
        "Yw": R0 * math.cos(half), "Zw": R0 * math.sin(half), "dx": L / nx, "epsilonC": float(g["epsilonC_m"]),
        "n_points": (nx + 1) * (2 * nr + 1), "n_cells": nx * nr,
        "peak_wall_angle_deg": math.degrees(math.atan(dR * math.pi / (2.0 * (x2 - x1)))),
        "inlet_area_m2": R0 * R0 * math.sin(half) * math.cos(half),
    }


def counts(nx: int, nr: int) -> tuple[dict, dict]:
    """the counts of the blocking (design s3): derived, never read from a mesh"""
    internal = (nx - 1) * nr + nx * (nr - 1)
    patches = {"inlet": nr, "outlet": nr, "wall": nx, "axis": 0, "front": nx * nr, "back": nx * nr}
    return {"nPoints": (nx + 1) * (2 * nr + 1), "nCells": nx * nr, "nFaces": internal + sum(patches.values()), "nInternalFaces": internal}, patches


def refusals(geo: dict) -> list[str]:
    """the resolution floors (design s3, skill pattern 5): a generator REFUSAL on a non-empty list. Core clearance is not applicable (core_shell false in the Y card); the
    attachment guard (wall-cell c <= -0.9 under the clot) belongs to the clot children's initialiser, release 2."""
    out = []
    gap = geo["R1"] / geo["epsilonC"]
    if gap < FLOOR_EPSILONS:
        out.append(f"the narrowest lumen's radius {geo['R1']:.4g} m is {gap:.3g} epsilonC, below the {FLOOR_EPSILONS} epsilonC floor")
    if not 0.0 < geo["R1"] < geo["R0"]:
        out.append(f"R1 {geo['R1']:.4g} m must lie strictly between 0 and R0 {geo['R0']:.4g} m")
    return out


def wedge_mesh(g: dict) -> str:
    """system/blockMeshDict: the template's wedge (cases/AM2020_straight_tube_growth_mechanics_smoke/template/system/blockMeshDict) with the Y mesh's patch names, the radius of this
    vessel and (nx nr 1) cells. The hex is degenerate on purpose: local vertices 0 and 4 are both the axis inlet point, 1 and 5 both the axis outlet point (0 1 3 2 0 1 5 4)."""
    G = geometry(g)
    L, Y, Z = G["L"], G["Yw"], G["Zw"]
    return f"""FoamFile
{{
    format ascii;
    class dictionary;
    object blockMeshDict;
}}

convertToMeters 1;

// ax_ret (design 2026-11-19-case-ax-retention.md rev. 3 s3): one block, a {g['wedge_angle_deg']:g} degree wedge about the x axis, R0 = {G['R0']:.9g} m.
// wall vertices at y = R0 cos(half), z = +-R0 sin(half); ax_taper.py then scales y and z by R(x)/R0 (cosine taper). The axis is the collapsed edge 0-1.
vertices
(
    (0 0 0)
    ({L:.17g} 0 0)
    (0 {Y:.17g} {-Z:.17g})
    ({L:.17g} {Y:.17g} {-Z:.17g})
    (0 {Y:.17g} {Z:.17g})
    ({L:.17g} {Y:.17g} {Z:.17g})
);

blocks
(
    hex (0 1 3 2 0 1 5 4) ({G['nx']} {G['nr']} 1) simpleGrading (1 1 1)
);

edges ();

boundary
(
    inlet
    {{
        type patch;
        faces ((0 0 4 2));
    }}
    outlet
    {{
        type patch;
        faces ((1 3 5 1));
    }}
    wall
    {{
        type wall;
        faces ((2 4 5 3));
    }}
    axis
    {{
        type empty;
        faces ((0 1 1 0));
    }}
    front
    {{
        type wedge;
        faces ((0 1 5 4));
    }}
    back
    {{
        type wedge;
        faces ((0 2 3 1));
    }}
);

mergePatchPairs ();
"""


# ---- the replica -----------------------------------------------------------------------------------------------------------------------------------------------------------
def pid(nr: int, i: int, j: int, s: int) -> int:
    """point id: station i, radius index j, side s (+1 front z>0, -1 back z<0); j = 0 is the one axis point of the station: 2 nr + 1 points per station"""
    return i * (2 * nr + 1) + nr + s * j


def base_points(geo: dict) -> list:
    """what blockMesh writes for the straight wedge: x = L i/nx, y = R0 cos(half) j/nr, z = +-R0 sin(half) j/nr, each printed with writePrecision 12 (every template controlDict)"""
    nx, nr, L, Yw, Zw = geo["nx"], geo["nr"], geo["L"], geo["Yw"], geo["Zw"]
    r12 = lambda v: float("%.12g" % v)           # noqa: E731
    out = []
    for i in range(nx + 1):
        x = r12(L * i / nx)
        for k in range(2 * nr + 1):
            j = k - nr
            out.append((x, r12(Yw * abs(j) / nr), r12(Zw * j / nr)))
    return out


def topology(nx: int, nr: int):
    """faces (outward from the owner), owner, neighbour (internal faces first) and patch ranges, every face built outward by construction (no orientation fix-up: an inverted
    cell must read a negative volume, as OpenFOAM would read it). Cell (i, j) = j nx + i. The axis cell (j = 0) is a prism: its x faces are triangles and it has no inner r face."""
    P = lambda i, j, s: pid(nr, i, j, s)      # noqa: E731

    def xface(i, j):                          # normal +x
        v = [P(i, j, -1), P(i, j + 1, -1), P(i, j + 1, 1), P(i, j, 1)]
        return tuple(a for n, a in enumerate(v) if a != v[n - 1])

    def rface(i, j):                          # normal +r (+y at z = 0)
        return (P(i, j, -1), P(i, j, 1), P(i + 1, j, 1), P(i + 1, j, -1))

    faces, owner, nei = [], [], []
    for j in range(nr):                       # internal x faces
        for i in range(1, nx):
            faces.append(xface(i, j)); owner.append(j * nx + i - 1); nei.append(j * nx + i)
    for j in range(1, nr):                    # internal r faces
        for i in range(nx):
            faces.append(rface(i, j)); owner.append((j - 1) * nx + i); nei.append(j * nx + i)
    n_int = len(faces)
    patches, start = {}, n_int

    def add(name, items):
        nonlocal start
        for f, o in items:
            faces.append(f); owner.append(o)
        patches[name] = (start, len(items))
        start += len(items)
    add("inlet", [(xface(0, j)[::-1], j * nx) for j in range(nr)])
    add("outlet", [(xface(nx, j), j * nx + nx - 1) for j in range(nr)])
    add("wall", [(rface(i, nr), (nr - 1) * nx + i) for i in range(nx)])
    add("axis", [])
    add("front", [((P(i, j, 1), P(i + 1, j, 1), P(i + 1, j + 1, 1), P(i, j + 1, 1)), j * nx + i) for j in range(nr) for i in range(nx)])
    add("back", [((P(i, j, -1), P(i, j + 1, -1), P(i + 1, j + 1, -1), P(i + 1, j, -1)), j * nx + i) for j in range(nr) for i in range(nx)])
    return faces, owner, nei, patches


def replica(geo: dict, profile=None, y_only: bool = False, nr: int | None = None) -> dict:
    """the mesh ax_taper.py leaves behind: blockMesh's 12-digit base scaled in double (no re-rounding). `profile`, `y_only`, `nr` exist for the validator's negatives only."""
    g2 = dict(geo)
    if nr is not None:
        g2["nr"] = nr
        g2["n_points"] = (g2["nx"] + 1) * (2 * nr + 1)
    pts = ax_taper.scale_points(base_points(g2), g2["R0"], g2["R1"], g2["x1"], g2["x2"], profile=profile, y_only=y_only)
    faces, owner, nei, patches = topology(g2["nx"], g2["nr"])
    return {"points": pts, "faces": faces, "owner": owner, "neighbour": nei, "patches": patches, "n_cells": g2["nx"] * g2["nr"], "geo": g2}


# ---- OpenFOAM-13's own face and cell geometry -----------------------------------------------------------------------------------------------------------------------------
def face_area_centre(p, ids):
    """face::areaAndCentre (OpenFOAM-13 faceTemplates.C L79-149): a triangle directly; otherwise the triangles about the point average, weighted by the area projected on the
    normalised sum (NOT |a|)"""
    if len(ids) == 3:
        a, b, c = p[ids[0]], p[ids[1]], p[ids[2]]
        u = (b[0] - a[0], b[1] - a[1], b[2] - a[2]); v = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
        return (0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]), 0.5 * (u[0] * v[1] - u[1] * v[0])), \
            ((a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0, (a[2] + b[2] + c[2]) / 3.0)
    n = len(ids)
    q = [p[i] for i in ids]
    ax = sum(v[0] for v in q) / n; ay = sum(v[1] for v in q) / n; az = sum(v[2] for v in q) / n
    tri = []
    sx = sy = sz = 0.0
    for k in range(n):
        a, b = q[k], q[(k + 1) % n]
        ux, uy, uz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
        vx, vy, vz = ax - a[0], ay - a[1], az - a[2]
        nx_, ny_, nz_ = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
        sx += nx_; sy += ny_; sz += nz_
        tri.append((nx_, ny_, nz_, a[0] + b[0] + ax, a[1] + b[1] + ay, a[2] + b[2] + az))
    m = math.sqrt(sx * sx + sy * sy + sz * sz)
    hx, hy, hz = (sx / m, sy / m, sz / m) if m > 0 else (0.0, 0.0, 0.0)
    san = scx = scy = scz = 0.0
    for t in tri:
        an = t[0] * hx + t[1] * hy + t[2] * hz
        san += an; scx += an * t[3]; scy += an * t[4]; scz += an * t[5]
    c = (scx / (3.0 * san), scy / (3.0 * san), scz / (3.0 * san)) if san > 1e-300 else (ax, ay, az)
    return (0.5 * sx, 0.5 * sy, 0.5 * sz), c


def geometry_of(mesh: dict) -> dict:
    """face areas Sf, face centres Cf, cell centres C and volumes V, as primitiveMeshCellCentresAndVols.C makeCellCentresAndVols (L76-154)"""
    p, faces, own, nei, nc = mesh["points"], mesh["faces"], mesh["owner"], mesh["neighbour"], mesh["n_cells"]
    Sf, Cf = [], []
    for f in faces:
        s, c = face_area_centre(p, f)
        Sf.append(s); Cf.append(c)
    est = [[0.0, 0.0, 0.0] for _ in range(nc)]
    cnt = [0] * nc
    for fi, o in enumerate(own):
        e = est[o]; c = Cf[fi]
        e[0] += c[0]; e[1] += c[1]; e[2] += c[2]; cnt[o] += 1
    for fi, o in enumerate(nei):
        e = est[o]; c = Cf[fi]
        e[0] += c[0]; e[1] += c[1]; e[2] += c[2]; cnt[o] += 1
    for k in range(nc):
        est[k] = [est[k][0] / cnt[k], est[k][1] / cnt[k], est[k][2] / cnt[k]]
    vol = [0.0] * nc
    ctr = [[0.0, 0.0, 0.0] for _ in range(nc)]
    for fi, o in enumerate(own):
        s, c, e = Sf[fi], Cf[fi], est[o]
        py = s[0] * (c[0] - e[0]) + s[1] * (c[1] - e[1]) + s[2] * (c[2] - e[2])
        w = ctr[o]
        w[0] += py * (0.75 * c[0] + 0.25 * e[0]); w[1] += py * (0.75 * c[1] + 0.25 * e[1]); w[2] += py * (0.75 * c[2] + 0.25 * e[2])
        vol[o] += py
    for fi, o in enumerate(nei):
        s, c, e = Sf[fi], Cf[fi], est[o]
        py = s[0] * (e[0] - c[0]) + s[1] * (e[1] - c[1]) + s[2] * (e[2] - c[2])
        w = ctr[o]
        w[0] += py * (0.75 * c[0] + 0.25 * e[0]); w[1] += py * (0.75 * c[1] + 0.25 * e[1]); w[2] += py * (0.75 * c[2] + 0.25 * e[2])
        vol[o] += py
    C = []
    for k in range(nc):
        if abs(vol[k]) > 1e-300:                  # vSmall (OpenFOAM double: 1e-300)
            C.append((ctr[k][0] / vol[k], ctr[k][1] / vol[k], ctr[k][2] / vol[k]))
        else:
            C.append(tuple(est[k]))
    return {"Sf": Sf, "Cf": Cf, "C": C, "V": [v / 3.0 for v in vol], "nFacesOfCell": cnt}


def analyse(mesh: dict, geom: dict | None = None, dc_scale: float = 1.0) -> dict:
    """volumes; max|n_x| over the wedge faces (design s3 check 7); S35's R5 per cell, R_P = a_P y_P^2 / (2 V_P), a_P = sum over the cell's wedge faces of 2|S_b| dc_b n_y^2,
    dc_b = 1/(n . (Cf - C)) (check 8; `dc_scale` 0.5 is the image-distance mistake, a negative only); max non-orthogonality over the internal faces (checkMesh's definition)."""
    g = geom or geometry_of(mesh)
    Sf, Cf, C, V, own, nei = g["Sf"], g["Cf"], g["C"], g["V"], mesh["owner"], mesh["neighbour"]
    nc = mesh["n_cells"]
    wedge = [n for n in ("front", "back") if n in mesh["patches"]]
    nxmax, aP = 0.0, [0.0] * nc
    for n in wedge:
        st, sz = mesh["patches"][n]
        for fi in range(st, st + sz):
            s = Sf[fi]
            m = math.sqrt(s[0] ** 2 + s[1] ** 2 + s[2] ** 2)
            nxv, nyv, nzv = s[0] / m, s[1] / m, s[2] / m
            nxmax = max(nxmax, abs(nxv))
            o = own[fi]
            d = nxv * (Cf[fi][0] - C[o][0]) + nyv * (Cf[fi][1] - C[o][1]) + nzv * (Cf[fi][2] - C[o][2])
            aP[o] += 2.0 * m * (dc_scale / d) * nyv * nyv if d != 0.0 else float("nan")
    R = [aP[k] * C[k][1] ** 2 / (2.0 * V[k]) if V[k] > 0.0 else float("nan") for k in range(nc)]
    nonorth = 0.0
    for fi in range(len(nei)):
        s = Sf[fi]; a, b = C[own[fi]], C[nei[fi]]
        d = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        den = math.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2) * math.sqrt(s[0] ** 2 + s[1] ** 2 + s[2] ** 2)
        if den > 0.0:
            nonorth = max(nonorth, math.degrees(math.acos(max(-1.0, min(1.0, (d[0] * s[0] + d[1] * s[1] + d[2] * s[2]) / den)))))
    axis = [k for k in range(nc) if g["nFacesOfCell"][k] == 5]
    off = [k for k in range(nc) if g["nFacesOfCell"][k] != 5]
    return {"V": V, "min_V": min(V), "sum_V": math.fsum(V), "n_nonpositive_V": sum(1 for v in V if not v > 0.0), "nx_max": nxmax, "R": R,
            "R_axis": (min(R[k] for k in axis), max(R[k] for k in axis)) if axis else None,
            "R_off": (min(R[k] for k in off), max(R[k] for k in off)) if off else None,
            "R_finite": all(math.isfinite(r) for r in R), "non_orth_max_deg": nonorth, "n_axis_cells": len(axis)}


# ---- the real mesh ---------------------------------------------------------------------------------------------------------------------------------------------------------
def _body(path: Path) -> str:
    text = path.read_bytes().decode("latin1")
    head = re.search(r"format\s+(\w+)\s*;", text[:2000])
    if not head or head.group(1) != "ascii":
        raise ValueError(f"{path}: not ascii ({head.group(1) if head else 'no format line'})")
    return text[text.rindex("}", 0, 2500) + 1:]


def read_polymesh(poly: Path) -> dict:
    """points, faces, owner, neighbour and patches of a real constant/polyMesh (ascii). A gz file or a binary one raises."""
    poly = Path(poly)
    flt = r"[-+0-9.eE]+"
    pts = [(float(a), float(b), float(c)) for a, b, c in re.findall(rf"\(\s*({flt})\s+({flt})\s+({flt})\s*\)", _body(poly / "points"))]
    faces = [tuple(int(t) for t in m.split()) for m in re.findall(r"(?m)^\s*\d+\(([\d ]+)\)\s*$", _body(poly / "faces"))]

    def labels(name):
        b = _body(poly / name)
        b = b[b.index("\n(") + 2:b.rindex(")")]
        return [int(t) for t in b.split()]
    own, nei = labels("owner"), labels("neighbour")
    bnd = (poly / "boundary").read_text()
    patches = {}
    for m in re.finditer(r"(?m)^\s*(\w+)\s*\{([^{}]*)\}", bnd):
        nf, sf = re.search(r"nFaces\s+(\d+)\s*;", m.group(2)), re.search(r"startFace\s+(\d+)\s*;", m.group(2))
        if nf and sf:
            patches[m.group(1)] = (int(sf.group(1)), int(nf.group(1)))
    return {"points": pts, "faces": faces, "owner": own, "neighbour": nei, "patches": patches, "n_cells": max(own) + 1}


def mesh_counts(mesh: dict) -> tuple[dict, dict]:
    return ({"nPoints": len(mesh["points"]), "nCells": mesh["n_cells"], "nFaces": len(mesh["faces"]), "nInternalFaces": len(mesh["neighbour"])},
            {k: v[1] for k, v in mesh["patches"].items()})


# ---- the marker ------------------------------------------------------------------------------------------------------------------------------------------------------------
@lru_cache(maxsize=8)
def _non_orth(key: str) -> float:
    geo = geometry(json.loads(key))
    return analyse(replica(geo))["non_orth_max_deg"]


def marker(g: dict) -> dict:
    """constant/axGate.json. `geometry` is the series block's `ax_gate` keys (what ax_taper.py and ax_mesh_gate.py re-derive from); `mesh` is what the gate pins: the
    counts and patches the blocking gives, and the max non-orthogonality of the REPLICA (design s3 says 29.8 +- 0.5 deg; the replica's own value is the centre, the +-0.5 stays)"""
    geo = geometry(g)
    problems = refusals(geo)
    if problems:
        raise ValueError("ax_mesh.refusals: " + "; ".join(problems))
    c, p = counts(geo["nx"], geo["nr"])
    clean = {k: g[k] for k in KEYS}
    return {
        "_what_this_is": "the marker of an ax_ret case (design 2026-11-19-case-ax-retention.md rev. 3 s10 piece 1): Allrun runs scripts/ax_taper.py after blockMesh and scripts/ax_mesh_gate.py after checkMesh for a case that carries this file",
        "series": "ax_ret",
        "geometry": clean,
        "mesh": {"counts": c, "patches": p, "non_orth_max_deg": round(_non_orth(json.dumps(clean, sort_keys=True)), 4), "non_orth_tol_deg": NON_ORTH_TOL_DEG,
                 "point_tol_m": POINT_TOL_M, "plane_tol_m": PLANE_TOL_M},
    }


if __name__ == "__main__":
    import sys
    g = {k: GEOMETRY[k] for k in KEYS}
    if sys.argv[1:] == ["blockMeshDict"]:
        print(wedge_mesh(g), end="")
    elif sys.argv[1:] == ["marker"]:
        print(json.dumps(marker(g), indent=1))
    else:
        raise SystemExit("usage: ax_mesh.py blockMeshDict | marker   (the pinned design geometry)")
