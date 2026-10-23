#!/usr/bin/env python3
"""The OCCLUSIVE PLUG of the symmetric Y: the signed distance that y_initialise.py draws and the generator checks
(design research/designs/2026-10-14-case-symmetric-y-plug.md rev. 2.1 section 4; the construction is numerics 25's, docket probe
probes/na25_plug.py `sd_st`/`sd_c1`, ported term for term).

PURE PYTHON, STANDARD LIBRARY ONLY: the generator, the initialiser on Colab and the dry run import it under plain python3.

THE SHAPE (every length in D0 = the parent width; x runs along the parent axis, the node at the origin, y across):
  * two capsules ("stadia") of axis y = shift (the lateral seed delta, toward +y), horizontal, front tip at xf = tip - gap, length L_c:
        W-stadium  half-width R_rear = Wp/2   (Wp 1.70: it OVERLAPS each parent wall, so the seal row is bulk clot)
        D-stadium  half-width R_front = 0.5   (physics 19's D0-wide stadium)
  * the signed distance is  sd = (1 - w) sd_W + w sd_D,  w = smoothstep(clip((x - xt)/(ell_b), 0, 1)),  xt = the parent fillet tangent
    and ell_b = blend_eps * eps: the Wp stadium in the straight parent, the D0 stadium past the tangent, blended over 2 eps (a hard
    switch leaves a notch: the wall row 0.998 -> 0.408 in one cell; 4 eps fails the width test; numerics 25 section 1).
  * the clot indicator is  c = tanh(sd / eps)  (the mural gate's convention: c = -1 in the clot, +1 in blood), so the content fraction
    theta/phi0 = (1 - c)/2 = (1 - tanh(sd/eps))/2.
THE ANCHORS xt (fillet tangent) and tip (the apex tip, the upstream-most point of the apex arc) are READ from the pinned blockMeshDict, not
typed: xt is the first interior point of the polyLine Pt-T1 (the parent wall, where the straight wall ends and the fillet begins) and tip is
the minimum x of the polyLine N2-N1 (the apex arc). The controls state the same two numbers to 5 digits (numerics 25's printed
`geometry (D0)` line); the generator refuses a dictionary that disagrees.
"""
from __future__ import annotations

import math
import re

FLOAT = r"[-+0-9.eE]+"
PLUG_KEYS = ("shape", "width_parent_D0", "rear_radius_D0", "front_radius_D0", "length_D0", "gap_D0", "shift_D0", "blend_eps",
             "anchors_check_D0")
ANCHOR_TOL_D0 = 1.5e-5        # the controls print the anchors to 5 decimals (half a unit in the last place = 5e-6 D0); 3x that


def _strip_comments(text: str) -> str:
    return re.sub(r"/\*.*?\*/", "", re.sub(r"//[^\n]*", "", text), flags=re.S)


def dict_anchors(text: str) -> dict:
    """-> {'tangent_x_m', 'tip_x_m', 'parent_half_width_m'} from a blockMeshDict text (convertToMeters 1, vertex labels in the `// i Name` comments)."""
    ctm = float(re.search(r"convertToMeters\s+(" + FLOAT + ")", text).group(1))
    label = {}
    vert = {}
    for m in re.finditer(r"\(\s*(" + FLOAT + r")\s+(" + FLOAT + r")\s+(" + FLOAT + r")\s*\)\s*//\s*(\d+)\s+(\w+)", text):
        if float(m.group(3)) != 0.0:
            continue                                   # the z = depth copies carry the same labels; the z = 0 plane is the mesh plane
        label[m.group(5)] = int(m.group(4))
        vert[int(m.group(4))] = (float(m.group(1)) * ctm, float(m.group(2)) * ctm)
    for need in ("Pt", "T1", "N1", "N2"):
        if need not in label:
            raise ValueError(f"the blockMeshDict has no vertex labelled {need!r} in its `// i Name` comments")
    body = _strip_comments(text)

    def polyline(a: int, b: int):
        m = re.search(rf"polyLine\s+{a}\s+{b}\s*\(", body)
        if not m:
            raise ValueError(f"the blockMeshDict has no `polyLine {a} {b}` edge")
        depth, j = 1, m.end()
        while depth:
            depth += {"(": 1, ")": -1}.get(body[j], 0)
            j += 1
        pts = [(float(x) * ctm, float(y) * ctm, float(z) * ctm) for x, y, z in
               re.findall(r"\(\s*(" + FLOAT + r")\s+(" + FLOAT + r")\s+(" + FLOAT + r")\s*\)", body[m.end() - 1:j])]
        return [(x, y) for x, y, z in pts if z == 0.0]
    wall = polyline(label["Pt"], label["T1"])
    apex = polyline(label["N2"], label["N1"])
    if len(wall) < 3 or len(apex) < 3:
        raise ValueError("a polyLine of the Pt-T1 / N2-N1 edges has fewer than 3 points on z = 0")
    half = vert[label["Pt"]][1]
    if not (abs(wall[0][1] - half) <= 1e-12 and abs(wall[1][1] - half) > 1e-12):
        raise ValueError(f"the first interior point of Pt-T1 is not the end of the straight parent wall y = {half:.6e} "
                         f"(it must lie on the wall and the second must have left it)")
    return {"tangent_x_m": wall[0][0], "tip_x_m": min(x for x, _y in apex), "parent_half_width_m": half}


def _smoothstep(t: float) -> float:
    t = min(max(t, 0.0), 1.0)
    return t * t * (3.0 - 2.0 * t)


def sd_capsule(x: float, y: float, radius: float, dy: float, xf: float, length: float) -> float:
    """numerics 25 `sd_st`: the signed distance to the capsule whose horizontal axis y = dy runs from x = xf - length + radius to xf - radius,
    so its front tip is at xf and its rear tip at xf - length. Lengths in any one unit."""
    ax, bx = xf - length + radius, xf - radius
    px = min(max(x, ax), bx)
    return math.hypot(x - px, y - dy) - radius


def signed_distance_D0(x: float, y: float, p: dict, xt: float, tip: float, eps: float) -> float:
    """sd (in D0) at (x, y) in D0: p = the plug numbers in D0, xt/tip/eps in D0."""
    xf = tip - p["gap_D0"]
    sw = sd_capsule(x, y, p["rear_radius_D0"], p["shift_D0"], xf, p["length_D0"])
    sdd = sd_capsule(x, y, p["front_radius_D0"], p["shift_D0"], xf, p["length_D0"])
    w = _smoothstep((x - xt) / (p["blend_eps"] * eps))
    return (1.0 - w) * sw + w * sdd


def plug_check(p: dict, name: str = "plug") -> None:
    """The keys and the internal consistency of the plug numbers (the generator and the initialiser both call it)."""
    missing = [k for k in PLUG_KEYS if k not in p]
    extra = [k for k in p if k not in PLUG_KEYS and not k.startswith("_")]
    if missing or extra:
        raise ValueError(f"{name}: keys missing {missing}, unexpected {extra} (the plug reads exactly {list(PLUG_KEYS)})")
    if p["shape"] != "occlusive plug":
        raise ValueError(f"{name}: shape {p['shape']!r} is not 'occlusive plug'")
    for k in PLUG_KEYS[1:-1]:
        v = p[k]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
            raise ValueError(f"{name}: {k} {v!r} is not a finite number")
    if not math.isclose(p["rear_radius_D0"], 0.5 * p["width_parent_D0"], rel_tol=1e-12):
        raise ValueError(f"{name}: rear_radius_D0 {p['rear_radius_D0']} != width_parent_D0/2 = {0.5 * p['width_parent_D0']} "
                         f"(the rear cap has the width of the straight-parent plug)")
    if p["width_parent_D0"] < 1.35:
        raise ValueError(f"{name}: width_parent_D0 {p['width_parent_D0']} < 1.35 D0: the plug must overlap each wall "
                         f"(a D0-wide stadium's seal row is only half clot; physics 24 / red team 23 C1)")
    if not (p["front_radius_D0"] > 0 and p["length_D0"] > 2 * p["rear_radius_D0"] and p["gap_D0"] > 0 and p["shift_D0"] > 0
            and p["blend_eps"] > 0):
        raise ValueError(f"{name}: front radius, length (> 2 R_rear), gap, shift and blend_eps must be positive")


def plug_geometry(p: dict, D0: float, eps_m: float, anchors: dict) -> dict:
    """The resolved numbers (D0 units and metres) for the generator's checks and child.json."""
    plug_check(p)
    xt, tip = anchors["tangent_x_m"] / D0, anchors["tip_x_m"] / D0
    for k, got in (("fillet_tangent_x", xt), ("apex_tip_x", tip)):
        want = p["anchors_check_D0"][k]
        if abs(got - want) > ANCHOR_TOL_D0:
            raise ValueError(f"plug: the dictionary's {k} is {got:.6f} D0, the controls state {want}")
    eps = eps_m / D0
    xf = tip - p["gap_D0"]
    return {"xt_D0": xt, "tip_D0": tip, "eps_D0": eps, "front_x_D0": xf, "rear_x_D0": xf - p["length_D0"],
            "seal_straight_arithmetic_D0": xt - (xf - p["length_D0"] + p["rear_radius_D0"]), "blend_length_D0": p["blend_eps"] * eps,
            "blend_end_x_D0": xt + p["blend_eps"] * eps}


def c_field(centres_m, p: dict, D0: float, eps_m: float, anchors: dict):
    """-> [c per cell] = tanh(sd/eps) for cell centres (x, y[, z]) in metres."""
    plug_check(p)
    xt, tip, eps = anchors["tangent_x_m"] / D0, anchors["tip_x_m"] / D0, eps_m / D0
    out = []
    for ctr in centres_m:
        sd = signed_distance_D0(ctr[0] / D0, ctr[1] / D0, p, xt, tip, eps)
        out.append(math.tanh(sd / eps))
    return out


# =====================================================================================================================================================
# THE SLENDER STADIUM OF THE S26.1 SADDLE SMOKE (BATCH 85; research/designs/2026-10-18-S26.1-transient-transport-weighted-accuracy.md section 5;
# physics 49: W 0.30 D0, L 3 D0, caps of radius W/2; Alireza's binding rule: FLUID ON EVERY SIDE, a gap >= 3 epsilonC from each wall to the nearest q <= 0.5 cell,
# MEASURED on the generated q field and refused otherwise).
#
#   sd = sd_capsule(x, y, W/2, shift, xf, L),   xf = tip - gap   (the c = 0 contour, i.e. q = 0.5, is the front tip's position)
#   c  = tanh(sd/eps),  q = (1 + c)/2 at t = 0 (solver .C L7306: q = 1 - (thetaC + thetaH)/phi0, and seed_stage2_content.py seeds theta = phi0 max((1 - c)/2, 0)).
# So "q <= 0.5" is "c <= 0" is "sd <= 0" at a cell centre. The generator draws it at the REPLICA centres (constant/yGate cells_ref, a stdlib .npy read);
# y_initialise.py draws the SAME function at the real 0/C and measures again on the real polyMesh walls, so a mesh that differs from the replica cannot slip through.
# =====================================================================================================================================================
STADIUM_SHAPE = "stadium"
STADIUM_KEYS = ("shape", "width_D0", "length_D0", "gap_D0", "shift_D0", "anchors_check_D0")
GAP_FLOOR_EPS = 3.0           # Alireza's rule and the generator's lumen-gap floor (create_cases.py): 3 interface widths


def keys_for_shape(shape: str) -> tuple:
    """The exact key set a clot_override of this shape reads (the generator refuses any other key: no silently inert key)."""
    if shape == "occlusive plug":
        return PLUG_KEYS
    if shape == STADIUM_SHAPE:
        return STADIUM_KEYS
    raise ValueError(f"clot shape {shape!r} is not a Y-mesh shape (occlusive plug, {STADIUM_SHAPE})")


def stadium_check(p: dict, name: str = "stadium") -> None:
    missing = [k for k in STADIUM_KEYS if k not in p]
    extra = [k for k in p if k not in STADIUM_KEYS and not k.startswith("_")]
    if missing or extra:
        raise ValueError(f"{name}: keys missing {missing}, unexpected {extra} (the stadium reads exactly {list(STADIUM_KEYS)})")
    if p["shape"] != STADIUM_SHAPE:
        raise ValueError(f"{name}: shape {p['shape']!r} is not {STADIUM_SHAPE!r}")
    for k in ("width_D0", "length_D0", "gap_D0", "shift_D0"):
        v = p[k]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
            raise ValueError(f"{name}: {k} {v!r} is not a finite number")
    if not (0.0 < p["width_D0"] < 1.0):
        raise ValueError(f"{name}: width_D0 {p['width_D0']} must lie in (0, 1) (a clot narrower than the parent: fluid on every side)")
    if not p["length_D0"] > p["width_D0"]:
        raise ValueError(f"{name}: length_D0 {p['length_D0']} must exceed width_D0 {p['width_D0']} (a stadium has two caps of radius W/2)")
    if not (p["gap_D0"] > 0 and p["shift_D0"] >= 0):
        raise ValueError(f"{name}: gap_D0 must be positive and shift_D0 non-negative")


def stadium_sd_D0(x: float, y: float, p: dict, tip: float) -> float:
    """The signed distance (D0) of the stadium at (x, y) in D0; negative inside the clot."""
    return sd_capsule(x, y, 0.5 * p["width_D0"], p["shift_D0"], tip - p["gap_D0"], p["length_D0"])


def stadium_geometry(p: dict, D0: float, eps_m: float, anchors: dict) -> dict:
    """The resolved numbers (D0 and metres) and the anchors check, like plug_geometry."""
    stadium_check(p)
    xt, tip = anchors["tangent_x_m"] / D0, anchors["tip_x_m"] / D0
    for k, got in (("fillet_tangent_x", xt), ("apex_tip_x", tip)):
        want = p["anchors_check_D0"][k]
        if abs(got - want) > ANCHOR_TOL_D0:
            raise ValueError(f"stadium: the dictionary's {k} is {got:.6f} D0, the controls state {want}")
    eps = eps_m / D0
    xf = tip - p["gap_D0"]
    return {"xt_D0": xt, "tip_D0": tip, "eps_D0": eps, "front_x_D0": xf, "rear_x_D0": xf - p["length_D0"],
            "half_width_D0": 0.5 * p["width_D0"], "core_width_interface_widths": (p["width_D0"] * D0 - 4.6 * eps_m) / eps_m,
            "width_interface_widths": p["width_D0"] * D0 / eps_m, "front_gap_interface_widths": p["gap_D0"] * D0 / eps_m,
            "parent_wall_gap_D0": 0.5 - 0.5 * p["width_D0"] - p["shift_D0"]}


def c_field_stadium(centres_m, p: dict, D0: float, eps_m: float, anchors: dict):
    """-> [c per cell] = tanh(sd/eps) for cell centres (x, y[, ...]) in metres."""
    stadium_check(p)
    tip, eps = anchors["tip_x_m"] / D0, eps_m / D0
    return [math.tanh(stadium_sd_D0(c[0] / D0, c[1] / D0, p, tip) / eps) for c in centres_m]


def c_field_of(centres_m, p: dict, D0: float, eps_m: float, anchors: dict):
    """c for either Y-mesh shape (dispatch on p['shape'])."""
    if p.get("shape") == STADIUM_SHAPE:
        return c_field_stadium(centres_m, p, D0, eps_m, anchors)
    return c_field(centres_m, p, D0, eps_m, anchors)


def read_npy_2d(path) -> list:
    """A stdlib reader for a C-order little-endian float64 .npy of shape (n, k): -> [tuple of k floats per row]. Refuses anything else."""
    import struct
    with open(path, "rb") as f:
        data = f.read()
    if data[:6] != b"\x93NUMPY":
        raise ValueError(f"{path}: not an .npy file")
    major = data[6]
    hlen, off = (struct.unpack("<H", data[8:10])[0], 10) if major == 1 else (struct.unpack("<I", data[8:12])[0], 12)
    header = data[off:off + hlen].decode("latin1")
    m = re.search(r"'descr':\s*'([^']+)'.*'fortran_order':\s*(True|False).*'shape':\s*\((\d+),\s*(\d+)\)", header, flags=re.S)
    if not m or m.group(1) != "<f8" or m.group(2) != "False":
        raise ValueError(f"{path}: header {header!r} is not a C-order <f8 (n, k) array")
    n, k = int(m.group(3)), int(m.group(4))
    body = data[off + hlen:]
    if len(body) != 8 * n * k:
        raise ValueError(f"{path}: {len(body)} data bytes != 8 x {n} x {k}")
    vals = struct.unpack(f"<{n * k}d", body)
    return [tuple(vals[i * k:(i + 1) * k]) for i in range(n)]


def _seg_dist(px: float, py: float, s) -> float:
    x0, y0, x1, y1 = s
    dx, dy = x1 - x0, y1 - y0
    L2 = dx * dx + dy * dy
    t = 0.0 if L2 == 0.0 else min(max(((px - x0) * dx + (py - y0) * dy) / L2, 0.0), 1.0)
    return math.hypot(px - (x0 + t * dx), py - (y0 + t * dy))


def measure_wall_gap(centres_m, c_values, wall_segments, eps_m: float) -> dict:
    """ALIREZA'S BINDING RULE, measured on the generated field: the distance from every wall segment to the nearest cell with q <= 0.5 (c <= 0).
    -> {gap_m, gap_interface_widths, upper/lower (y > 0 / y < 0 segments), at_wall_xy_m, n_clot_cells}. Pure python: the segments are pre-filtered by
    the clot cells' bounding box widened by 3 eps (a segment farther than that cannot lower the minimum below the floor, and the reported minimum is then
    the minimum over the pre-filtered set or, if the set is empty, 'beyond the window')."""
    clot = [(c[0], c[1]) for c, cv in zip(centres_m, c_values) if cv <= 0.0]
    if not clot:
        raise ValueError("no cell has q <= 0.5: there is no clot to measure a gap to")
    xs, ys = [p[0] for p in clot], [p[1] for p in clot]
    pad = 6.0 * eps_m
    x0, x1, y0, y1 = min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad
    near = [s for s in wall_segments if not (max(s[0], s[2]) < x0 or min(s[0], s[2]) > x1 or max(s[1], s[3]) < y0 or min(s[1], s[3]) > y1)]
    best = {"all": (math.inf, None), "upper": (math.inf, None), "lower": (math.inf, None)}
    for s in near:
        side = "upper" if 0.5 * (s[1] + s[3]) > 0.0 else "lower"
        for (px, py) in clot:
            d = _seg_dist(px, py, s)
            if d < best["all"][0]:
                best["all"] = (d, (0.5 * (s[0] + s[2]), 0.5 * (s[1] + s[3])))
            if d < best[side][0]:
                best[side] = (d, (0.5 * (s[0] + s[2]), 0.5 * (s[1] + s[3])))
    out = {"n_clot_cells": len(clot), "n_wall_segments_in_window": len(near), "window_pad_interface_widths": 6.0}
    for k, (d, xy) in best.items():
        out[f"gap_{k}_m"] = None if math.isinf(d) else d
        out[f"gap_{k}_interface_widths"] = None if math.isinf(d) else d / eps_m
        out[f"at_{k}_xy_m"] = xy
    return out


def gap_refusal(m: dict, eps_m: float, who: str) -> None:
    """Refuse the case when the measured gap is below 3 interface widths (or when nothing lies within the window, which cannot be established as >= 3)."""
    g = m["gap_all_m"]
    if g is None:
        return          # every wall segment lies beyond 6 eps of every clot cell: the floor holds with room
    if g < GAP_FLOOR_EPS * eps_m:
        raise ValueError(f"{who}: the generated q field has a q <= 0.5 cell {g:.4e} m = {g / eps_m:.3f} interface widths from a wall (at x, y = "
                         f"{m['at_all_xy_m'][0]:.4e}, {m['at_all_xy_m'][1]:.4e} m), below the {GAP_FLOOR_EPS:g} the case is built on (Alireza 2026-10-18: fluid on every side, "
                         f"MEASURED on the generated q; the case is refused otherwise)")


def saddle_cell_facts(cell_rows, c_values, phi0: float, theta_cut: float = 0.2) -> dict:
    """h_c, the min in-plane size of the cells with theta >= theta_cut (theta = phi0 (1 - c)/2): rows (cx, cy, sqrt(area), min_edge) of the cells_ref array.
    -> {h_c_edge_m, h_c_sqrtarea_m, n_cells}. Used by the card (the marks at which P1 and P2 are measurable: d >= h_c)."""
    pop = [r for r, cv in zip(cell_rows, c_values) if phi0 * 0.5 * (1.0 - cv) >= theta_cut]
    if not pop:
        raise ValueError(f"no cell has theta >= {theta_cut}: h_c is undefined")
    return {"h_c_edge_m": min(r[3] for r in pop), "h_c_sqrtarea_m": min(r[2] for r in pop), "n_cells": len(pop), "theta_cut": theta_cut, "skeleton_volume_fraction": phi0}


# =====================================================================================================================================================
# THE ROW RULE (BATCH 86, design 2026-10-18-case-y-wide-clot-nofriction.md rev. 2 + 2.1 section 1; numerics 02 section 1, Alireza 2026-10-18/19: "about 3 cells of fluid to each wall,
# the existing mesh"). It REPLACES the 3-epsilon gap floor (GAP_FLOOR_EPS) for the wide series ONLY. WHY a count of rows and not a length: the wall-normal cell of the parent is
# D0/100 = 0.5833 um, not h = 0.75 um, and no cell of the gap can be pure fluid on this mesh (the wall-row q is about 0.72 at eps = 4h), so "3 cells" is a count of q > 0.5 rows.
#   n_fluid(side) = floor(gap / dn - 0.5 + 1e-9),   gap = the distance from the wall to the NEAREST cell centre with q <= 0.5 (measure_wall_gap, per side: y > 0 'upper', y < 0 'lower'),
#   dn = the wall-normal size of the wall-row cell AT that wall segment = twice the distance from the wall to the nearest cell centre (read from the same centres the q is drawn at).
# The centres sit at (k + 1/2) dn from the wall, so gap/dn is a half-integer and the threshold falls half a row from both neighbouring values: it cannot flip on round-off.
# The case is REFUSED when either side has fewer than FLUID_ROWS_FLOOR such rows. The generator measures it on the replica (cells_ref, wall_ref); y_initialise.py measures AGAIN on the
# real polyMesh (0/C and the wall faces).
# =====================================================================================================================================================
FLUID_ROWS_FLOOR = 3
Q_FLUID_THRESHOLD = 0.5       # a row is fluid when q > 0.5 (c > 0), the same cut measure_wall_gap uses for the clot (c <= 0)


def wall_row_cell(centres_m, seg) -> dict:
    """The wall-row cell at a wall segment: the cell centre nearest to the segment. dn = 2 x that distance (the centre sits half a cell off the wall).
    -> {index, distance_m, dn_m, xy_m}."""
    best_d, best_i = math.inf, -1
    for i, c in enumerate(centres_m):
        d = _seg_dist(c[0], c[1], seg)
        if d < best_d:
            best_d, best_i = d, i
    return {"index": best_i, "distance_m": best_d, "dn_m": 2.0 * best_d, "xy_m": (centres_m[best_i][0], centres_m[best_i][1])}


def measure_fluid_rows(centres_m, c_values, wall_segments, eps_m: float) -> dict:
    """measure_wall_gap's dictionary plus, per side (upper, lower): the wall segment of the minimum, the wall-row cell there, dn, n_fluid = floor(gap/dn - 0.5 + 1e-9), and the
    q (= (1 + c)/2) of the wall-row cell. A side whose gap is None (no clot cell within 6 eps of any wall segment of that side) has n_fluid None: it holds with room."""
    m = measure_wall_gap(centres_m, c_values, wall_segments, eps_m)
    for side in ("upper", "lower"):
        g, mid = m[f"gap_{side}_m"], m[f"at_{side}_xy_m"]
        if g is None:
            m[f"dn_{side}_m"] = m[f"n_fluid_{side}"] = m[f"wall_row_q_{side}"] = None
            continue
        seg = min(wall_segments, key=lambda s: math.hypot(0.5 * (s[0] + s[2]) - mid[0], 0.5 * (s[1] + s[3]) - mid[1]))
        wr = wall_row_cell(centres_m, seg)
        m[f"dn_{side}_m"] = wr["dn_m"]
        m[f"n_fluid_{side}"] = int(math.floor(g / wr["dn_m"] - 0.5 + 1e-9))
        m[f"wall_row_q_{side}"] = 0.5 * (1.0 + c_values[wr["index"]])
        m[f"wall_row_xy_{side}_m"] = wr["xy_m"]
    return m


def rows_refusal(m: dict, who: str, floor: int = FLUID_ROWS_FLOOR) -> None:
    """Refuse the case when either side has fewer than `floor` fluid rows (q > 0.5) between the q = 0.5 contour and the wall. Names the side, the rows, the lengths and the place."""
    for side in ("upper", "lower"):
        n = m.get(f"n_fluid_{side}")
        if n is None:
            continue
        if n < floor:
            xy = m[f"at_{side}_xy_m"]
            raise ValueError(f"{who}: the generated q field has {n} fluid rows (q > 0.5) between the q = 0.5 contour and the {side} wall, below the {floor} the case is built on "
                             f"(nearest q <= 0.5 cell {m[f'gap_{side}_m']:.4e} m = {m[f'gap_{side}_m'] / m[f'dn_{side}_m']:.3f} wall-normal cells of {m[f'dn_{side}_m']:.4e} m, at x, y = "
                             f"{xy[0]:.4e}, {xy[1]:.4e} m; Alireza 2026-10-18/19: about 3 cells of fluid to each wall, MEASURED on the generated q; the case is refused otherwise)")


def plane_faces_replica(centres_m, quads, points, point_xy, normal_xy, include: str = "closest") -> dict:
    """The faces OF-13's plane zoneGenerator selects (plane_zoneGenerator.C generate(): an internal face whose owner and neighbour cell centres lie on opposite sides of the plane
    (c - point) . normal > 0), counted on the 2-D replica: the mesh is one cell deep, so a face is an edge shared by two cells' quads, and `closest` keeps the contiguous set (edges
    connected through shared points) nearest to `point`. -> {n_faces, n_faces_all, n_regions, normal, point}. The point ids of `quads` index `points`."""
    px, py = point_xy
    nx, ny = normal_xy
    above = [((c[0] - px) * nx + (c[1] - py) * ny) > 0.0 for c in centres_m]
    owner: dict = {}
    for i, q in enumerate(quads):
        ids = [int(v) for v in q]
        if len(set(ids)) != 4:
            raise ValueError(f"cell {i}: quad {ids} does not hold four distinct points")
        for j in range(4):
            owner.setdefault(frozenset((ids[j], ids[(j + 1) % 4])), []).append(i)
    edges = [e for e, cs in owner.items() if len(cs) == 2 and above[cs[0]] != above[cs[1]]]
    parent = {}

    def find(a):
        while parent.setdefault(a, a) != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for e in edges:
        a, b = tuple(e)
        parent[find(a)] = find(b)
    regions: dict = {}
    for e in edges:
        regions.setdefault(find(next(iter(e))), []).append(e)

    def dist_to_point(e):
        a, b = tuple(e)
        return math.hypot(0.5 * (points[a][0] + points[b][0]) - px, 0.5 * (points[a][1] + points[b][1]) - py)

    if include == "all" or not regions:
        n = len(edges)
    elif include == "closest":
        n = len(min(regions.values(), key=lambda es: min(dist_to_point(e) for e in es)))
    else:
        raise ValueError(f"plane include {include!r} must be 'all' or 'closest'")
    return {"n_faces": n, "n_faces_all": len(edges), "n_regions": len(regions), "normal": [nx, ny], "point": [px, py]}
