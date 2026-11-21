#!/usr/bin/env python3
"""Bend the straight 5 degree wedge into the ax_ret vessel: a round parent, a cosine taper, a narrower round daughter.

Design research/designs/2026-11-19-case-ax-retention.md rev. 3 section 2 'Taper map' and section 3 (Route B: a single-block blockMeshDict plus a point displacement,
in the style of apply_throat.py). Decision A: the taper is a COSINE with a 30 degree PEAK wall angle, not a cone:

    R(x) = R0                                      x <= x1
    R(x) = R0 - (R0 - R1)*0.5*(1 - cos(pi*s))      x1 < x < x2,  s = (x-x1)/(x2-x1)
    R(x) = R1                                      x >= x2

dR/dx = -(R0 - R1)*(pi/(2*(x2-x1)))*sin(pi*s) is 0 at s = 0 and s = 1: no corner anywhere (Alireza 2026-09-03, as apply_throat.py).

WHAT DIFFERS FROM apply_throat.py. apply_throat.py scales y alone. On a wedge that warps the two wedge planes (z/y must stay tan(2.5 deg)), so here BOTH y and z are
scaled by R(x)/R0; x is untouched (its token is copied verbatim) and the axis points (y = z = 0) stay where they are. The points are written at 17 significant digits
(`.17g`), not apply_throat.py L88's `.12g`: re-rounding the scaled values to 12 digits would re-introduce a plane error of about 2x the 12-digit rounding (max|n_x| on
the wedge faces 1.6e-11 instead of 7.3e-12, probes/ax10c_wedge_nx_r5.txt); the S35 R1 bound is 1e-8, so both pass, and `.17g` keeps what the scale computes.
NO TOPOLOGY CHANGE: every column keeps its cells; a mesh that was valid before is valid after unless R(x) is non-monotone or R1 <= 0, both refused below.

    ax_taper.py <case> <constant/axGate.json>          rewrites <case>/constant/polyMesh/points in place
It refuses a points file that is not the straight wedge blockMesh wrote (so a second run, which would scale twice, is refused: the last column's tallest point must read R0 cos(2.5 deg)).
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
HEADER = re.compile(r"(?s)^(.*?\n\(\n)(.*?)(\n\)\n.*)$")
COLUMN_REL_TOL = 1e-9            # the outlet column: points within this relative distance of the largest x
STRAIGHT_REL_TOL = 1e-9          # the last column's tallest point against R0 cos(half), relative: blockMesh's 12-digit rounding is 5e-13
PLANE_REL_TOL = 1e-6             # |z| against y tan(half), relative to R0: the 12-digit rounding is 3e-14 of R0 (z = 1.3e-6 m, written to 12 digits)


def radius(x: float, R0: float, R1: float, x1: float, x2: float) -> float:
    if x <= x1:
        return R0
    if x >= x2:
        return R1
    s = (x - x1) / (x2 - x1)
    return R0 - (R0 - R1) * 0.5 * (1.0 - math.cos(math.pi * s))


def scale_points(points, R0: float, R1: float, x1: float, x2: float, profile=None, y_only: bool = False):
    """[(x, y, z)] -> [(x, y*f, z*f)], f = R(x)/R0 (y_only: z untouched, the apply_throat.py map: a NEGATIVE of check_ax_mesh.py, never used for a case).
    `profile(x) -> R` replaces the cosine only for the negatives."""
    prof = profile if profile is not None else (lambda x: radius(x, R0, R1, x1, x2))
    out = []
    for x, y, z in points:
        f = prof(x) / R0
        out.append((x, y * f, z if y_only else z * f))
    return out


def main(argv) -> int:
    if len(argv) != 2:
        raise SystemExit("usage: ax_taper.py <case> <constant/axGate.json>")
    sys.path.insert(0, str(HERE))
    import ax_mesh  # noqa: E402  (geometry(): the one place the derived numbers are computed)
    case = Path(argv[0]).resolve()
    marker = json.loads(Path(argv[1]).read_text())             # relative to the working directory, as apply_throat.py (Allrun cd's into the case)
    G = ax_mesh.geometry(marker["geometry"])
    R0, R1, x1, x2 = G["R0"], G["R1"], G["x1"], G["x2"]
    if not 0.0 < R1 < R0:
        raise SystemExit(f"R1 {R1} must lie strictly between 0 and the parent radius {R0}")
    if x2 <= x1:
        raise SystemExit("the taper length must be positive")
    path = case / "constant" / "polyMesh" / "points"
    if not path.is_file():
        raise SystemExit(f"missing {path}; run blockMesh first")
    m = HEADER.match(path.read_text())
    if not m:
        raise SystemExit("unrecognised points file layout")
    head, body, tail = m.groups()
    rows = body.split("\n")
    tan_half = math.tan(G["half_rad"])
    parsed = []
    for row in rows:
        s = row.strip()
        if not (s.startswith("(") and s.endswith(")")):
            raise SystemExit(f"unrecognised point row: {row!r}")
        tok = s[1:-1].split()
        if len(tok) != 3:
            raise SystemExit(f"a point row without three components: {row!r}")
        parsed.append((tok[0], float(tok[0]), float(tok[1]), float(tok[2])))
    if len(parsed) != G["n_points"]:
        raise SystemExit(f"{len(parsed)} points in the file, {G['n_points']} expected for nx {G['nx']} nr {G['nr']}: this is not the block this taper was derived for")
    # THE INPUT MUST BE THE STRAIGHT WEDGE the map was derived for. A second run would scale twice and no later check would say so but the replica comparison.
    # The outlet column by a tolerance, never by float equality: blockMesh's points of one column differ in their last
    # binary digits (run 20261121-092018: 101 outlet points, only 4 exactly equal to the largest x, the tallest of them
    # 5.2e-6 m on the axis). COLUMN_REL_TOL is far below one axial cell (dx / L ~ 1/850) and far above that jitter (~1e-16).
    x_last = max(p[1] for p in parsed)
    column = [p for p in parsed if p[1] >= x_last - COLUMN_REL_TOL * abs(x_last)]
    y_last = max(p[2] for p in column)
    if abs(y_last - G["Yw"]) > STRAIGHT_REL_TOL * G["Yw"]:
        raise SystemExit(f"the last column's tallest point is {y_last:.9g} m, not R0 cos(half) = {G['Yw']:.9g} m: the file is not the straight wedge (already tapered?)")
    off = max(abs(abs(z) - abs(y) * tan_half) for _, _, y, z in parsed)
    if off > PLANE_REL_TOL * R0:
        raise SystemExit(f"the straight wedge's points are {off:.3g} m off the wedge planes (limit {PLANE_REL_TOL * R0:.3g} m)")
    out = []
    for tok, x, y, z in parsed:
        f = radius(x, R0, R1, x1, x2) / R0
        out.append(f"({tok} {y * f:.17g} {z * f:.17g})")
    path.write_text(head + "\n".join(out) + tail)
    n = 400
    slopes = [(radius(x1 + (i + 1) * (x2 - x1) / n, R0, R1, x1, x2) - radius(x1 + i * (x2 - x1) / n, R0, R1, x1, x2)) / ((x2 - x1) / n) for i in range(n)]
    print(f"ax_taper: {len(out)} points; radius {R0 * 1e6:.4f} -> {R1 * 1e6:.4f} um over {(x2 - x1) * 1e6:.4f} um; |dR/dx| max {max(abs(s) for s in slopes):.4f} "
          f"(peak wall angle {math.degrees(math.atan(max(abs(s) for s in slopes))):.3f} deg), at the joins {abs(slopes[0]):.2e} and {abs(slopes[-1]):.2e} (small by the cosine, 0 only in the limit)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
