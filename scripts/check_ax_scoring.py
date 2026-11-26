#!/usr/bin/env python3
"""check_ax_scoring: the scoring side of case AX_RET release 1 (AX_STEADY, the flow-only gate against round Hagen-Poiseuille), on fixtures with planted defects.
Design research/designs/2026-11-19-case-ax-retention.md rev. 3 section 11.1 (the table of reference / tolerance / derivation / failing reading) and section 10 pieces 7-8; the scorer is
cases/AM2020_planar_mural_detachment/scripts/assess_case.py (is_ax_child, ax_prepare, ax_flow_measures, ax_flow_gates, ax_steady_gates, ax_child). Plain python3 (stdlib): no numpy.

    check_ax_scoring.py                 every scenario; exit 0 iff every one behaves as stated
    check_ax_scoring.py --list          the scenario names
    check_ax_scoring.py --only NAME     ONE scenario alone (a negative is SEEN when its scenario exits 0: the scorer FAILED the planted defect, for the reason the scenario states)

A scenario is a positive (the good field PASSES: a gate that cannot pass is no gate) or a negative (the planted defect FAILS the named gate, the other gates are asserted where they must not move).
Fixtures are analytic Poiseuille fields sampled onto the replica's own cell centres (ax_mesh.replica: the points blockMesh + ax_taper.py write), and, for the file-level scenarios, a whole case
directory written to a temp dir (polyMesh, 0-style fields, postProcessing .dat files, log.foamRun, the REAL scripts/ax_mesh_gate.py run for gate1.json) read by assess_case.assess_child.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases/AM2020_planar_mural_detachment"
SCRIPTS = CASE / "scripts"
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(SCRIPTS / "y_gate"))
sys.path.insert(0, str(ROOT / "scripts"))
import ax_mesh as AM          # noqa: E402
import ax_units               # noqa: E402
import check_ax_mesh as CM    # noqa: E402  (write_polymesh: a real polyMesh from the replica)


def load_assess(path: Path | None = None, source: str | None = None):
    spec = importlib.util.spec_from_file_location("assess_case_ax", path or SCRIPTS / "assess_case.py")
    mod = importlib.util.module_from_spec(spec)
    if source is not None:
        sys.modules["assess_case_ax"] = mod
        exec(compile(source, str(path or SCRIPTS / "assess_case.py"), "exec"), mod.__dict__)
    else:
        spec.loader.exec_module(mod)
    return mod


A = load_assess()
CONTROLS = json.loads((CASE / "constant/mainCaseControls.json").read_text())
SERIES = CONTROLS["series"]["ax_ret"]
G_DESIGN = {k: SERIES["ax_gate"][k] for k in AM.KEYS}
GEO = AM.geometry(G_DESIGN)
UNITS = {k: v for k, v in SERIES["ax"]["units"].items() if not k.startswith("_")}
NU = UNITS["mu_phys_pa_s"] / UNITS["rho_phys_kg_m3"] * (UNITS["D0_sim_m"] / UNITS["D0_phys_m"]) * (UNITS["v_bar_sim_m_s"] / UNITS["v_bar_phys_m_s"])    # nu_sim = nu_phys L U
VBAR = UNITS["v_bar_sim_m_s"]
D0, YW = GEO["D0"], GEO["Yw"]
BIAS = 0.00254                     # design 11.1: the wedge's own bias on dp/dx (area deficit theta^2/6 = 0.127%, entering squared)
_CACHE: dict = {}


def mesh():
    if "mesh" not in _CACHE:
        _CACHE["mesh"] = AM.replica(GEO)
        _CACHE["prep"] = A.ax_prepare(_CACHE["mesh"], GEO)
    return _CACHE["mesh"], _CACHE["prep"]


# ---- fixtures ---------------------------------------------------------------------------------------------------------------------------------------------------------------
def poiseuille(prep, v=VBAR, g_scale=1.0, shape="parabola", rw=None, sign=1.0):
    """Ux and kinematic p of round Poiseuille flow of mean v on the replica's cell centres: u = 2 v (1 - r^2/rw^2), p = p0 - g_scale x 32 nu v / D0^2 x. `shape` "plug" is a uniform u = v."""
    rw = YW if rw is None else rw
    g = sign * g_scale * 32.0 * NU * v / (D0 * D0)
    ux, p = [], []
    for c in prep["C"]:
        r2 = c[1] * c[1] + c[2] * c[2]
        ux.append(v if shape == "plug" else 2.0 * v * (1.0 - r2 / (rw * rw)))
        p.append(1e-4 - g * c[0])
    return ux, p


def measure(ux, p, q_scale_out=1.0, q_in_scale=1.0, nu=None, inlet=True, rw=None):
    _, prep = mesh()
    q = VBAR * prep["inlet_area_m2"]
    rw = YW if rw is None else rw
    iu = [2.0 * VBAR * (1.0 - y * y / (rw * rw)) for y in prep["inlet_y"]] if inlet else None
    return A.ax_flow_measures(prep, ux, p, -q * q_in_scale, q * q_scale_out, NU if nu is None else nu, iu)


def gates_of(ux, p, **kw):
    return A.ax_flow_gates(measure(ux, p, **kw))


def verdicts(g):
    return {k: v["verdict"] for k, v in g.items() if k != "drop"}


# ---- the in-memory scenarios -------------------------------------------------------------------------------------------------------------------------------------------------
def s_pos_poiseuille():
    _, prep = mesh()
    m = measure(*poiseuille(prep))
    g = A.ax_flow_gates(m, 350.0)
    ok = all(v["verdict"] == "PASS" for v in g.values())
    return ok, f"dp/dx ratio {m['dpdx_ratio']:.6f}, centre ratio {m['centre_ratio']:.6f}, mass {m['mass_rel']:.1e}, {m['n_slabs']} slabs, A_in {m['inlet_area_m2']:.6e} m^2; verdicts {verdicts(g)}"


def s_pos_wedge_bias():
    _, prep = mesh()
    g = gates_of(*poiseuille(prep, g_scale=1 + BIAS))
    return g["dpdx"]["verdict"] == "PASS", f"the wedge's own bias +{BIAS:.3%} on dp/dx PASSES ({g['dpdx']['why']})"


def s_neg_dpdx_plus_1p5():
    _, prep = mesh()
    g = gates_of(*poiseuille(prep, g_scale=1.015))
    return g["dpdx"]["verdict"] == "FAIL" and g["centre"]["verdict"] == "PASS" and g["mass"]["verdict"] == "PASS", f"dp/dx +1.5% FAILS and only it ({verdicts(g)}): {g['dpdx']['why']}"


def s_neg_dpdx_minus_1p5():
    _, prep = mesh()
    g = gates_of(*poiseuille(prep, g_scale=0.985))
    return g["dpdx"]["verdict"] == "FAIL", f"dp/dx -1.5% FAILS: {g['dpdx']['why']}"


def s_edges_dpdx():
    _, prep = mesh()
    lo, hi = gates_of(*poiseuille(prep, g_scale=1.0099)), gates_of(*poiseuille(prep, g_scale=1.0101))
    lo2, hi2 = gates_of(*poiseuille(prep, g_scale=0.9901)), gates_of(*poiseuille(prep, g_scale=0.9899))
    ok = (lo["dpdx"]["verdict"], hi["dpdx"]["verdict"], lo2["dpdx"]["verdict"], hi2["dpdx"]["verdict"]) == ("PASS", "FAIL", "PASS", "FAIL")
    return ok, "the 1.0% edge: +0.99% PASS, +1.01% FAIL, -0.99% PASS, -1.01% FAIL (the gate resolves 0.02%, 12x under its tolerance)"


def s_neg_dpdx_reversed():
    _, prep = mesh()
    g = gates_of(*poiseuille(prep, sign=-1.0))
    return g["dpdx"]["verdict"] == "FAIL" and g["dpdx"]["value"] < 0, f"a pressure that RISES along the flow reads ratio {g['dpdx']['value']:.3f} and FAILS"


def s_neg_plug_profile():
    _, prep = mesh()
    g = gates_of(*poiseuille(prep, shape="plug"))
    return g["centre"]["verdict"] == "FAIL" and abs(g["centre"]["value"] - 0.5) < 1e-3 and g["dpdx"]["verdict"] == "PASS", f"a uniform profile (a dropped wedge face's O(1) error) reads centre/(2 v_bar) {g['centre']['value']:.4f} (Poiseuille 1) and FAILS"


def s_neg_centre_3pct():
    _, prep = mesh()
    ux, p = poiseuille(prep)
    bad = gates_of([1.03 * u for u in ux], p)
    near = gates_of([1.005 * u for u in ux], p)
    return bad["centre"]["verdict"] == "FAIL" and near["centre"]["verdict"] == "PASS", f"centreline +3% FAILS ({bad['centre']['value']:.4f}), +0.5% PASSES ({near['centre']['value']:.4f})"


def s_mass():
    _, prep = mesh()
    ux, p = poiseuille(prep)
    bad, good = gates_of(ux, p, q_scale_out=1 + 2e-4), gates_of(ux, p, q_scale_out=1 + 5e-5)
    return bad["mass"]["verdict"] == "FAIL" and good["mass"]["verdict"] == "PASS", f"|Q_out - Q_in|/Q_in 2e-4 FAILS ({bad['mass']['value']:.2e}), 5e-5 PASSES ({good['mass']['value']:.2e}); limit 1e-4"


def s_neg_mass_same_sign():
    _, prep = mesh()
    ux, p = poiseuille(prep)
    m = measure(ux, p)
    m2 = dict(m, q_out_m3_s=-m["q_out_m3_s"], flux_signs_opposite=False)
    g = A.ax_flow_gates(m2)
    return g["mass"]["verdict"] == "FAIL" and m2["mass_rel"] <= 1e-4, "an outlet flux of the SAME sign as the inlet's (equal magnitude, mass_rel 0) FAILS the mass gate: the magnitudes alone would pass it"


def s_neg_no_inflow():
    _, prep = mesh()
    ux, p = poiseuille(prep)
    g = gates_of(ux, p, q_in_scale=0.0, q_scale_out=0.0)
    return all(g[k]["verdict"] == "FAIL" for k in ("dpdx", "centre", "mass")), f"Q_in = 0 (no flow) FAILS every gate and raises nothing ({verdicts(g)}): the denominators are guarded"


def s_report_inlet_wall():
    _, prep = mesh()
    ux, p = poiseuille(prep)
    good = measure(ux, p)
    bad = measure(ux, p, rw=GEO["R0"])                                # the inlet values of the Rw = R0 mistake (design section 4)
    flag = lambda m: abs(m["inlet_wall_over_centre"]) > A.AX_STEADY_PINS["inlet_wall_flag"]   # noqa: E731
    want = math.sin(GEO["half_rad"]) ** 2
    g = A.ax_flow_gates(bad, 350.0)
    ok = (not flag(good) and flag(bad) and math.isclose(bad["inlet_wall_over_centre"], want, rel_tol=1e-6) and all(v["verdict"] == "PASS" for v in g.values()))
    return ok, f"Rw = R0 inlet reads u(Rw)/u(0) {bad['inlet_wall_over_centre']:.4e} (sin^2 half-angle {want:.4e}, the design's 0.19%), the exact profile {good['inlet_wall_over_centre']:.1e}; REPORTED, the gates do not move"


def s_drop_bracket():
    lo, hi = A.AX_STEADY_PINS["drop_lo_pa"], A.AX_STEADY_PINS["drop_hi_pa"]
    _, prep = mesh()
    m = measure(*poiseuille(prep))
    rows = [(lo - 1, "FAIL"), (lo + 1, "PASS"), (hi - 1, "PASS"), (hi + 1, "FAIL"), (math.nan, "FAIL")]
    got = [(x, A.ax_flow_gates(m, x)["drop"]["verdict"]) for x, _ in rows]
    return got == rows and A.ax_flow_gates(m)["drop"]["verdict"] == "INCOMPLETE", f"bracket [{lo:.1f}, {hi:.1f}] Pa: {[(round(x, 1), v) for x, v in got]}; no units -> INCOMPLETE"


def s_pins_derived():
    """the pins reproduced from their sources, so a hand-edited pin cannot stay"""
    pin = A.AX_STEADY_PINS
    theta = math.radians(G_DESIGN["wedge_angle_deg"])
    bias = 2 * theta * theta / 6
    d = ax_units.domain_drop_phys(UNITS, G_DESIGN)
    lo_src = 0.85 * (d["viscous"] + d["acceleration"] / 2)          # plug-flow acceleration is half the developed one (alpha 1 against 2)
    hi_src = 1.15 * d["total"]
    ok = (math.isclose(bias, BIAS, rel_tol=0.02) and pin["dpdx_rel"] >= 3.9 * bias * 0.999 and pin["dpdx_rel"] == pin["centre_rel"]
          and abs(pin["drop_lo_pa"] - lo_src) < 0.3 and abs(pin["drop_hi_pa"] - hi_src) < 0.1 and pin["mass_rel"] == 1e-4 and pin["dpdx_x0_D0"] == 1.0 and pin["dpdx_x1_D0"] == 3.0 and pin["centre_x_D0"] == 2.0)
    return ok, f"area bias {bias:.4%} (x2 = {2 * bias:.3%}), tolerance {pin['dpdx_rel']:.1%} = {pin['dpdx_rel'] / bias:.2f}x the area deficit's +{bias:.3%}; drop bracket {pin['drop_lo_pa']:.2f}-{pin['drop_hi_pa']:.2f} vs recomputed {lo_src:.2f}-{hi_src:.2f}"


def s_prep_inlet_area():
    _, prep = mesh()
    return math.isclose(prep["inlet_area_m2"], GEO["inlet_area_m2"], rel_tol=1e-9) and prep["n_cells"] == 42650 and sum(prep["axis"]) == 853, f"inlet area from the mesh {prep['inlet_area_m2']:.9e} vs the geometry's R^2 sin cos {GEO['inlet_area_m2']:.9e}; 42,650 cells, {sum(prep['axis'])} axis cells"


def s_ratio_wedge_dpdx_real():
    """the solver-side Poiseuille on THIS mesh is Colab's; here only that the gate's reference is the one the design states: 32 nu v_bar / D0^2 (kinematic)"""
    _, prep = mesh()
    m = measure(*poiseuille(prep))
    return math.isclose(m["dpdx_ref_m_s2"], 32 * NU * VBAR / D0 ** 2, rel_tol=1e-9) and math.isclose(NU, 2.0754521963824288e-09, rel_tol=1e-6), f"reference dp/dx {m['dpdx_ref_m_s2']:.6e} m/s^2 from nu {NU:.6e}"


def s_neg_slab_range():
    m, _ = mesh()
    try:
        A.ax_prepare(m, dict(GEO, dx=GEO["dx"] * 0.5))
    except ValueError as e:
        return "outside the axial range" in str(e), f"a slab width half the mesh's puts cells past the last slab: refused ({e})"
    return False, "cells outside the slab range were clamped into a slab, not refused"


def s_neg_field_length():
    _, prep = mesh()
    ux, p = poiseuille(prep)
    try:
        measure(ux, p[:-1])
    except ValueError as e:
        return "the mesh 42650 cells" in str(e), f"one p value short: refused ({e})"
    except Exception as e:  # noqa: BLE001 -- another exception is not the stated refusal
        return False, f"one p value short raised {type(e).__name__} ({e}), not the refusal"
    return False, "a short field was read"


# ---- the routing ------------------------------------------------------------------------------------------------------------------------------------------------------------
def s_route_flags():
    ok = (A.is_ax_child({"series": "ax_ret", "child_id": "AX_STEADY", "ax_role": "steady"}) and A.is_ax_child({"ax_role": "steady"}) and A.is_ax_child({"series": "ax_ret"})
          and not A.is_ax_child({"series": "y_mca", "mm_role": "steady"}) and not A.is_ax_child({"series": "y_mca"}) and not A.is_ax_child({}) and not A.is_y_mm_child({"series": "ax_ret", "ax_role": "steady"}))
    return ok, "is_ax_child: ax_ret / ax_role true; a y_mca steady, a y_mca and an empty spec false; is_y_mm_child is false for an ax child (no mm_role)"


def s_route_before_y_mm():
    src = (SCRIPTS / "assess_case.py").read_text()
    body = src[src.index("def assess_child("):]
    i, j = body.find("if is_ax_child(spec):"), body.find("if is_y_mm_child(spec):")
    if i < 0 or j < 0:
        return False, f"assess_child has no `if is_ax_child(spec):` ({i}) or no `if is_y_mm_child(spec):` ({j}) route"
    both = {"child_id": "X", "series": "ax_ret", "ax_role": "steady", "mm_role": "steady", "nu_m2_s": NU}       # carries both marks: the order decides
    with tempfile.TemporaryDirectory() as d:
        case = Path(d)
        (case / "log.foamRun").write_text("Time = 1s\nEnd\n")
        (case / "run-exit-code.txt").write_text("0\n")
        good = A.assess_child(case, both, CONTROLS)
        swapped = src.replace("    if is_ax_child(spec):      # BEFORE is_y_mm_child: an ax child is never read as a Y child\n", "    if False:\n").replace("    if is_y_mm_child(spec):", "    if is_y_mm_child(spec) or is_ax_child(spec):")
        if swapped == src:
            return False, "the routing lines were not found: the mutation did not apply"
        # the planted defect: the Y route first (and claiming the ax child)
        bad = load_assess(source=swapped).assess_child(case, both, CONTROLS)
    return 0 <= i < j and "ax" in good and not any(k.startswith("y_") for k in good) and any(k.startswith("y_") for k in bad) and "ax" not in bad, f"is_ax_child at {i} before is_y_mm_child at {j}; a spec with both marks routes to `ax` (keys {sorted(k for k in good if k == 'ax' or k.startswith('y_'))}), with the Y route first to the Y block (keys {sorted(k for k in bad if k == 'ax' or k.startswith('y_'))})"


def s_route_clot_roles_refused():
    outs = []
    for role in ("gate", "seed", "rest", "lt", None, "bogus"):
        spec = {"child_id": "X", "series": "ax_ret", **({"ax_role": role} if role else {}), "nu_m2_s": NU}
        try:
            A.ax_child(Path("/nonexistent"), spec, "", 0, None, None, [], None, False, CONTROLS)
            outs.append((role, "ACCEPTED"))
        except ValueError as e:
            outs.append((role, "refused" if "release 1 scores" in str(e) else f"other: {e}"))
    return all(v == "refused" for _, v in outs), f"every role but steady is refused by ax_child with 'release 1 scores': {outs}"


# ---- the file-level scenarios: a case directory on disk, read by assess_child ------------------------------------------------------------------------------------------------
def write_field(path: Path, cls: str, name: str, values, inlet=None):
    comp = "vector" if cls == "volVectorField" else "scalar"
    body = "\n".join(f"({v!r} 0 0)" for v in values) if comp == "vector" else "\n".join(repr(v) for v in values)
    bnd = "    outlet { type zeroGradient; }\n"
    if inlet is not None:
        bnd = ("    inlet\n    {\n        type            fixedProfile;\n        profile         polynomial ((0.02 0 0) (0 0 0) (-2.3e7 0 0));\n        direction       (0 1 0);\n        origin          0;\n"
               f"        value           nonuniform List<vector>\n{len(inlet)}\n(\n" + "\n".join(f"({v!r} 0 0)" for v in inlet) + "\n)\n;\n    }\n" + bnd)
    path.write_text(f"FoamFile\n{{\n    format      ascii;\n    class       {cls};\n    object      {name};\n}}\n\ndimensions      [0 1 -1 0 0 0 0];\n\n"
                    f"internalField   nonuniform List<{comp}>\n{len(values)}\n(\n{body}\n)\n;\n\nboundaryField\n{{\n{bnd}}}\n")


def write_dat(case: Path, name: str, column: str, rows) -> None:
    d = case / "postProcessing" / name / "0"
    d.mkdir(parents=True, exist_ok=True)
    (d / "surfaceFieldValue.dat").write_text(f"# Surface field value\n# Time\t{column}\n" + "".join(f"{t!r}\t{v!r}\n" for t, v in rows))


def dp_kin(pa: float) -> float:
    """a physical static drop (Pa) as the kinematic simulation value: p_sim = p_phys / (rho_phys (v_phys / v_sim)^2)"""
    return pa / (UNITS["rho_phys_kg_m3"] * (UNITS["v_bar_phys_m_s"] / UNITS["v_bar_sim_m_s"]) ** 2)


def spec_of(role="steady"):
    return {"child_id": "AX_STEADY", "series": "ax_ret", "ax_role": role, "nu_m2_s": NU, "rho_kg_m3": UNITS["rho_sim_kg_m3"], "mean_velocity_m_s": VBAR}


def build_case(root: Path, name: str, *, g_scale=1.0, ux_scale=1.0, q_out=1.0, res=1e-8, drop_pa=350.0, last=2000, field_it=None, gate="real", exit_code=0, rows=None):
    """a whole AX_STEADY case directory at iteration `last` (the fields at `field_it`, default the last). gate: "real" = the REAL ax_mesh_gate.py on the written polyMesh, "none", or "fail" (gate1.json with ok false)."""
    m, prep = mesh()
    case = root / name
    (case / "constant").mkdir(parents=True)
    (case / "constant" / "axGate.json").write_text(json.dumps(AM.marker(G_DESIGN)))
    CM.write_polymesh(m, case)
    ux, p = poiseuille(prep, g_scale=g_scale)
    ux = [ux_scale * u for u in ux]
    it = last if field_it is None else field_it
    (case / str(it)).mkdir()
    inlet = [2.0 * VBAR * (1.0 - y * y / (YW * YW)) for y in prep["inlet_y"]]
    write_field(case / str(it) / "U", "volVectorField", "U", ux, inlet)
    write_field(case / str(it) / "p", "volScalarField", "p", p)
    q = VBAR * prep["inlet_area_m2"]
    its = list(range(1, last + 1))
    write_dat(case, "inletFlux", "orientedSum(phi)", [(float(k), -q) for k in its])
    write_dat(case, "outletFlux", "orientedSum(phi)", [(float(k), q * q_out) for k in its])
    write_dat(case, "inletP", "areaAverage(p)", [(float(k), dp_kin(drop_pa)) for k in its])
    write_dat(case, "outletP", "areaAverage(p)", [(float(k), 0.0) for k in its])
    r = rows or (lambda k: res)
    (case / "log.foamRun").write_text("".join(f"Time = {k}s\n\nsmoothSolver:  Solving for Ux, Initial residual = {r(k)!r}, Final residual = 1e-9, No Iterations 1\n"
                                              f"smoothSolver:  Solving for Uy, Initial residual = {r(k)!r}, Final residual = 1e-9, No Iterations 1\n"
                                              f"GAMG:  Solving for p, Initial residual = {r(k)!r}, Final residual = 1e-9, No Iterations 1\n\n" for k in its) + "End\n")
    (case / "run-exit-code.txt").write_text(f"{exit_code}\n")
    if gate == "real":
        rc = subprocess.run([sys.executable, "-B", str(SCRIPTS / "ax_mesh_gate.py"), str(case)], capture_output=True, text=True)
        if rc.returncode != 0:
            raise RuntimeError(f"the real ax_mesh_gate.py failed on the replica: {rc.stdout[-300:]}")
    elif gate == "fail":
        (case / "postProcessing" / "axGate").mkdir(parents=True)
        (case / "postProcessing" / "axGate" / "gate1.json").write_text(json.dumps({"ok": False, "why": ["counts differ from the blocking's"]}))
    return case


def assess(case: Path, role="steady"):
    return A.assess_child(case, spec_of(role), CONTROLS)


def with_case(fn):
    def run():
        with tempfile.TemporaryDirectory(prefix="ax_score_") as d:
            return fn(Path(d))
    return run


@with_case
def s_file_pos(root):
    c = assess(build_case(root, "pos"))
    g = c["ax"]["gates"]
    ok = c["ax_verdict"] == "PASS" and c["completed"] and c["admissible"] and set(g) == set(A.AX_GATE_NAMES) and not any(k.startswith("y_") for k in c) and c["ax"]["measures"]["time"] == 2000.0
    return ok, f"a converged Poiseuille case on disk: verdict {c['ax_verdict']}, completed {c['completed']}, gates { {k: v['verdict'] for k, v in g.items()} }"


@with_case
def s_file_gate_real_negative(root):
    """the REAL mesh pre-step fails on a mesh with one point moved 1e-8 m, writes gate1.json ok false, and the scorer reads it as a FAIL of the mesh gate (the flow gates are not hidden by it)"""
    m, _ = mesh()
    case = build_case(root, "g", gate="none")
    (case / "log.checkMesh").unlink()
    moved = dict(m, points=list(m["points"]))
    x, y, z = moved["points"][40000]
    moved["points"][40000] = (x, y + 1e-8, z)
    shutil.rmtree(case / "constant" / "polyMesh")
    CM.write_polymesh(moved, case)
    rc = subprocess.run([sys.executable, "-B", str(SCRIPTS / "ax_mesh_gate.py"), str(case)], capture_output=True, text=True)
    c = assess(case)
    g = c["ax"]["gates"]
    return rc.returncode == 1 and g["mesh"]["verdict"] == "FAIL" and "points" in g["mesh"]["why"] and c["ax_verdict"] == "FAIL", f"ax_mesh_gate.py exit {rc.returncode}; the scorer: mesh {g['mesh']['verdict']} ({g['mesh']['why'][:110]}), child {c['ax_verdict']}"


@with_case
def s_file_neg_gate_absent(root):
    c = assess(build_case(root, "n", gate="none"))
    g = c["ax"]["gates"]
    return g["mesh"]["verdict"] == "INCOMPLETE" and c["ax_verdict"] == "INCOMPLETE" and g["dpdx"]["verdict"] == "PASS", f"no gate1.json: mesh INCOMPLETE ({g['mesh']['why'][:70]}), the child INCOMPLETE and never a PASS"


@with_case
def s_file_neg_gate_failed(root):
    c = assess(build_case(root, "n", gate="fail"))
    return c["ax"]["gates"]["mesh"]["verdict"] == "FAIL" and c["ax_verdict"] == "FAIL", f"gate1.json ok false: mesh FAIL, the child {c['ax_verdict']}"


@with_case
def s_file_neg_dpdx(root):
    c = assess(build_case(root, "n", g_scale=1.015))
    g = c["ax"]["gates"]
    return g["dpdx"]["verdict"] == "FAIL" and c["ax_verdict"] == "FAIL" and g["centre"]["verdict"] == "PASS", f"dp/dx +1.5% on disk: {g['dpdx']['why']}; child {c['ax_verdict']}"


@with_case
def s_file_neg_centre(root):
    c = assess(build_case(root, "n", ux_scale=1.03))
    g = c["ax"]["gates"]
    return g["centre"]["verdict"] == "FAIL" and c["ax_verdict"] == "FAIL", f"centreline +3% on disk: {g['centre']['why']}"


@with_case
def s_file_neg_mass(root):
    c = assess(build_case(root, "n", q_out=1 + 2e-4))
    g = c["ax"]["gates"]
    return g["mass"]["verdict"] == "FAIL" and c["ax_verdict"] == "FAIL", f"outlet flux 2e-4 high: {g['mass']['why']}"


@with_case
def s_file_neg_stale_fields(root):
    """the newest written fields are an earlier iteration than the last logged flux row: the gates compare the same iteration or none (matched time)"""
    c = assess(build_case(root, "n", field_it=1000))
    g = c["ax"]["gates"]
    return all(g[k]["verdict"] == "INCOMPLETE" for k in ("dpdx", "centre", "mass")) and c["ax_verdict"] == "INCOMPLETE" and "same iteration" in g["dpdx"]["why"], f"fields at 1000, fluxes to 2000: {g['dpdx']['why'][:110]}; child {c['ax_verdict']}"


@with_case
def s_file_neg_not_converged(root):
    c = assess(build_case(root, "n", res=4e-4, rows=lambda k: 4e-4 * (1.0 + 0.5 * math.sin(k))))
    g = c["ax"]["gates"]
    return g["converged"]["verdict"] == "FAIL" and c["ax_verdict"] == "FAIL" and g["dpdx"]["verdict"] == "PASS", f"residuals at a 4e-4 plateau: converged {g['converged']['verdict']} ({g['converged']['why'][:90]})"


@with_case
def s_file_pos_plateau(root):
    """G1 as MCA_STEADY's: a residual plateau under 1e-4 with p_in settled PASSES (the cap-with-plateau route), so the gate is not stricter than the one it copies"""
    c = assess(build_case(root, "n", res=5e-6))
    g = c["ax"]["gates"]
    return g["converged"]["verdict"] == "PASS" and c["ax_verdict"] == "PASS", f"plateau 5e-6 (MCA_STEADY's 5.66e-6): converged {g['converged']['verdict']} ({g['converged']['why']})"


@with_case
def s_file_neg_drop(root):
    lo = assess(build_case(root, "lo", drop_pa=250.0))["ax"]["gates"]["drop"]
    hi = assess(build_case(root, "hi", drop_pa=460.0))["ax"]["gates"]["drop"]
    ok_ = assess(build_case(root, "ok", drop_pa=397.0))
    return lo["verdict"] == "FAIL" and hi["verdict"] == "FAIL" and ok_["ax"]["gates"]["drop"]["verdict"] == "PASS", f"drop 250 Pa {lo['verdict']}, 460 Pa {hi['verdict']}, 397 Pa {ok_['ax']['gates']['drop']['verdict']} (physical, via the series' units)"


@with_case
def s_file_neg_unfinished(root):
    c = assess(build_case(root, "n", exit_code=1))
    return not c["completed"] and not c["admissible"] and c["status"] == "INCOMPLETE", f"exit code 1: completed {c['completed']}, status {c['status']}"


@with_case
def s_file_neg_short_field(root):
    """a p file one value short: the read raises, the child reads ERROR (never PASS, never a crash of the report)"""
    case = build_case(root, "n")
    f = case / "2000" / "p"
    t = f.read_text()
    head, rest = t.split("(\n", 1)
    lines = rest.split("\n")
    k = next(i for i, ln in enumerate(lines) if ln == ")")
    del lines[k - 1]
    f.write_text(head + "(\n" + "\n".join(lines))
    c = assess(case)
    return c["ax_verdict"] == "ERROR" and c["ax"]["gates"]["error"]["verdict"] == "ERROR", f"a p file with 42649 values: verdict {c['ax_verdict']} ({c['ax']['gates']['error']['why'][:100]})"


@with_case
def s_file_neg_role(root):
    try:
        assess(build_case(root, "n", gate="none"), role="lt")
    except ValueError as e:
        return "release 1 scores" in str(e), f"assess_child on ax_role lt: refused ({str(e)[:100]})"
    return False, "a clot role was scored"


SCENARIOS = {n[2:]: f for n, f in sorted(globals().items()) if n.startswith("s_") and callable(f)}
ORDER = [n for n in SCENARIOS if not n.startswith("file_")] + [n for n in SCENARIOS if n.startswith("file_")]


def run_one(name: str) -> bool:
    try:
        ok, note = SCENARIOS[name]()
    except Exception as exc:  # noqa: BLE001 -- a scenario that raises is a failed scenario, with its own text
        ok, note = False, f"RAISED {type(exc).__name__}: {exc}"
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {note}", flush=True)
    return ok


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--only")
    a = ap.parse_args()
    if a.list:
        print("\n".join(ORDER))
        return 0
    if a.only:
        if a.only not in SCENARIOS:
            print(f"unknown scenario {a.only!r}; --list names them")
            return 2
        return 0 if run_one(a.only) else 1
    bad = [n for n in ORDER if not run_one(n)]
    print(f"\ncheck_ax_scoring: {len(ORDER) - len(bad)}/{len(ORDER)} scenarios behave as stated" + (f"; FAILED: {bad}" if bad else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
