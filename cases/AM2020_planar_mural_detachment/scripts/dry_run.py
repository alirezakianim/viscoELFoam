#!/usr/bin/env python3
"""Drive assess_case.py end to end on synthesised OpenFOAM-shaped output.

The log formats are the REAL ones, taken from the returned logs of run
20260810-192247, including the PHASE_CLOT_DIAGNOSTIC line's full field list --
an earlier draft of the assessor matched a `maxShearRate=` line that the solver
does not print, and would have reported None forever while the control file
claimed the enhancement threshold was checked.

A results script has a failure mode a gate does not: it can quietly average an
inadmissible child into a table, or report a number computed from a field that
was never written. Most of the scenarios below are aimed at that.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


CASE = Path(__file__).resolve().parents[1]
N_CELLS = 6400
BOUNDARY = (
    "    inlet { type zeroGradient; }\n"
    "    outlet { type zeroGradient; }\n"
    "    bottom { type zeroGradient; }\n"
    "    top { type zeroGradient; }\n"
    "    front { type empty; }\n"
    "    back { type empty; }\n"
)
# Measured on this configuration, run 20260810-192247.
PEAK_TRACTION = 2.6456
V0 = 2.78885234631e-15
VN_AT_200 = 3.7577e-08
# The MEASURED skeleton displacement at 200/s, run 20260811-004647. The
# fixture scales it linearly with shear so the deformation table has a real
# trend to report rather than a constant.
US_MAX_AT_200 = 1.06e-07
# Must match the `cap` the assessor tests skelIters against.
SKEL_CAP = 20
BONDED_FACES = 60
# The shear rate the three demonstration regimes (full release / arrest /
# stall) were measured at, in runs 20260811-004647 and 20260812-062701.
REFERENCE_SHEAR_1_S = 200.0


# WHY THESE TWO FUNCTIONS ARE CACHED.
#
# The harness runs 46 scenarios over 136 synthesised children, and each child
# writes several fields of 31360 cells. That is tens of millions of float
# repr() calls, and a `sample` of a running build showed the process sitting in
# float_repr under PyUnicode_Join for most of its life -- the dry run had grown
# to ~70 minutes of a ~2 hour package build, almost all of it re-formatting the
# SAME numbers.
#
# The bodies are memoised on the exact value sequence, so the output is
# byte-identical by construction: a cache hit returns the string the join would
# have produced. The uniform fast path is the common case (a synthesised field
# is usually one value everywhere) and turns n repr() calls into one.
_BODY_CACHE: dict = {}
_BODY_CACHE_MAX = 64


def _cached_body(key, build):
    hit = _BODY_CACHE.get(key)
    if hit is None:
        if len(_BODY_CACHE) >= _BODY_CACHE_MAX:
            _BODY_CACHE.clear()
        hit = _BODY_CACHE[key] = build()
    return hit


def write_scalar(path: Path, values: list[float]) -> None:
    if values and min(values) == max(values):
        body = _cached_body(
            ("s", len(values), values[0]),
            lambda: "\n".join([repr(values[0])] * len(values)),
        )
    else:
        body = _cached_body(("S", tuple(values)),
                            lambda: "\n".join(repr(v) for v in values))
    path.write_text(
        "FoamFile\n{\n    format ascii;\n    class volScalarField;\n"
        f"    object {path.name};\n}}\n\n"
        "dimensions [0 0 0 0 0 0 0];\n"
        f"internalField nonuniform List<scalar>\n{len(values)}\n(\n{body}\n)\n;\n"
        f"boundaryField\n{{\n{BOUNDARY}}}\n"
    )


def write_vector(path: Path, values: list[tuple]) -> None:
    if values and len(set(values)) == 1:
        x, y, z = values[0]
        body = _cached_body(
            ("v", len(values), values[0]),
            lambda: "\n".join([f"({x!r} {y!r} {z!r})"] * len(values)),
        )
    else:
        body = _cached_body(
            ("V", tuple(values)),
            lambda: "\n".join(f"({a!r} {b!r} {c!r})" for a, b, c in values),
        )
    path.write_text(
        "FoamFile\n{\n    format ascii;\n    class volVectorField;\n"
        f"    object {path.name};\n}}\n\n"
        "dimensions [0 1 0 0 0 0 0];\n"
        f"internalField nonuniform List<vector>\n{len(values)}\n(\n{body}\n)\n;\n"
        f"boundaryField\n{{\n{BOUNDARY}}}\n"
    )


def synthesise_s262_child(case: Path, spec: dict, exit_code: int = 0, short: bool = False) -> None:
    """A BATCH 86 child (series s262_wideclot, kind wide: W_GATE_*, W_DRY_*, W_281, W_281_SOFT) as the assessor reads it: the log, the exit code and the wall time (assess_case.s262_child reads nothing else of
    the child; its fields and instruments are scored offline by scripts/s262_wideclot_compare.py). It REPLACES BATCH 85's synthesise_s261_child (the S261_* children were retired with release cc301b39;
    its S26-build branch, for the library child S261_S3, went with them). The log is the solver's own S26.1 format: PHASE_CLOT_S26_CONFIG + PHASE_CLOT_S261_CONFIG and, per step, PHASE_CLOT_DT with the
    S26.1 keys (the weighted beAccuracy inputs, the transport and transient bounds) and PHASE_CLOT_S261_CONTENT. The dt follows the rules the solver applies to a from-rest start: growth 1.2 from
    delta_t_s, then dtMax (no bound binds: every bound is inactive, printed as great = 2^52). A stop_after_step child (W_DRY_*) stops there; any other runs to end_time_s. `short` stops it at a third of the
    steps (the INCOMPLETE negative)."""
    G = 2.0 ** 52
    eps = float((spec.get("s26") or {}).get("beAccuracyEpsilon", 0.01))
    dt0, dtmax = float(spec["delta_t_s"]), float(spec.get("max_delta_t_s", 5e-5))
    stop = spec.get("stop_after_step")
    end = float(spec["end_time_s"])
    steps, t, d = [], 0.0, dt0
    while (len(steps) < int(stop)) if stop is not None else (t < end - 0.5 * d):
        d = min(dt0 * 1.2 ** min(len(steps), 80), dtmax)           # the exponent is capped: 1.2 ** 7000 overflows, and dtMax is reached after ~50 steps
        if stop is None and t + d > end:
            d = end - t                                  # the last step lands on endTime (adjustableRunTime)
        t += d
        steps.append((len(steps) + 1, t, d))
    if short:
        steps = steps[:max(1, len(steps) // 3)]
    out = (f"PHASE_CLOT_S26_CONFIG beAccuracyEpsilon={eps!r} appliedElasticBounds=elastic,be,beAccuracy loggedNotApplied=dtWave,dtKV,dtKVTangent\n"
           f"PHASE_CLOT_S261_CONFIG beAccuracyEpsilon={eps!r} transientEpsilon={eps / 2!r} transportEpsilon={eps!r} strictBoundMargin=1.01 strictBounds=elastic,be "
           f"appliedBounds=fluidCo,elastic,be,beAccuracy,transient,transport,carrier,netDiff,max,growth beAccuracyForm=contentWeighted "
           f"loggedNotApplied=dtWave,dtKV,dtKVTangent,dtBeAccMax\n")
    for k, tk, dk in steps:
        binder = "max" if dk >= dtmax else "growth"
        head = (f"Time = {tk:.10g}s\nPHASE_CLOT_DT step={k} time={tk!r} deltaT={dk!r} dtFluidCo={G!r} dtWave={G!r} dtKV={G!r} dtKVTangent={G!r} dtCarrier={G!r} dtNetDiff={G!r} "
                f"netDiffForm=block dtMax={dtmax!r} dtGrowth={1.2 * dk!r} binder={binder} threads=1 netDiffCell=-1 netDiffIAS=0 netDiffR3As=0 netDiffW=0 netDiffA=0 "
                f"dtElastic={G!r} elasticRateMax=0 elasticCell=-1 elasticR=0 elasticA=0 elasticMu=0 dtBe={G!r} beRateMax=0 beRateCell=-1 dtBeAcc={G!r}")
        out += (head + f" dtBeAccMax={G!r} sigmaW=0 traceShareW=none bodyFactorW=none beAccShare0=none beAccShare1=none beAccShare2=none dtTransport={G!r} transportRate=0 "
                f"transportShare0=none transportShare1=none transportShare2=none dtTransient={G!r} transientRate=0 transientNum=none transientD=none transientVsNorm=none "
                f"transientVsOldNorm=none transientUNorm=none transientDt=none\n"
                f"PHASE_CLOT_S261_CONTENT step={k} time={tk!r} content=0 vsNormW=0 X=none M=none lambda=none e1=none e2=none e3=none\n")
    out += "ExecutionTime = 90 s  ClockTime = 95 s\n\nEnd\n" if exit_code == 0 else "Foam::sigFpe::sigHandler(int) at ??:?\n"
    (case / "log.phaseClotAxisymmetricFluid").write_text(out)
    (case / "run-exit-code.txt").write_text(f"{exit_code}\n")
    (case / "log.wallTime").write_text("WALL_SECONDS=95\n")


def synthesise_ymm_child(case: Path, spec: dict, exit_code: int = 0, short: bool = False) -> None:
    """A Y_MM child (series y_mm, design 2026-11-09-case-y-mm-clot.md) as the assessor reads it: the log, the exit code and the wall time. MM_GATE and MM_LT are wide-clot-shaped (the S26.1 log of
    synthesise_s262_child, read by assess_case.s262_child through y_mm_child); MM_STEADY is the stock foamRun, so its log is log.foamRun (Allrun: mm_steady) in the stock form, `Time = k` blocks with
    the three "Solving for" lines and the SIMPLE convergence line before `End`. The fields and instruments (postProcessing) are NOT laid here: they are scored by y_mm_gates.py (check_y_mm_scoring.py
    plants them), so the report's `y_mm` block is its verdict for a child with none, which the tests below assert."""
    if spec.get("mm_role") != "steady" and spec.get("ax_role") != "steady":       # ax_role: AX_STEADY (series ax_ret), a stock foamRun child like MM_STEADY; a clot ax role is refused by the generator in release 1
        return synthesise_s262_child(case, spec, exit_code=exit_code, short=short)
    n = 40 if not short else 13
    out = "".join(f"Time = {k}\n\nsmoothSolver:  Solving for Ux, Initial residual = {1e-3 / k!r}, Final residual = 1e-9, No Iterations 1\n"
                  f"smoothSolver:  Solving for Uy, Initial residual = {1e-3 / k!r}, Final residual = 1e-9, No Iterations 1\n"
                  f"GAMG:  Solving for p, Initial residual = {1e-3 / k!r}, Final residual = 1e-9, No Iterations 1\n\n" for k in range(1, n + 1))
    out += (f"SIMPLE solution converged in {n} iterations\n\nExecutionTime = 9 s  ClockTime = 10 s\n\nEnd\n" if exit_code == 0 else "Foam::sigFpe::sigHandler(int) at ??:?\n")
    (case / "log.foamRun").write_text(out)
    (case / "run-exit-code.txt").write_text(f"{exit_code}\n")
    (case / "log.wallTime").write_text("WALL_SECONDS=10\n")


def synthesise_y_child(case: Path, spec: dict, exit_code: int = 0, short: bool = False, **options) -> None:
    """The Y-bifurcation gate's returned child (BATCH 79): the log, the exit code and the wall time, then the fields scripts/y_gate/y_synth.py lays on the replica's
    real cell and face positions (phi, p, U, be, q, thetaNetRef at the 18 runTime writes k tau1; the logged inletFlux / outletFlux; gate1.json). The same fixture whatever
    the phase-field convention (`theta_native` is the channel clot's): the Y report reads q, be and thetaNetRef only. The log runs to the step that passes endTime - dt/2
    (Time::run), as the solver's does without an adjustable write time. `short` stops it at a third of the steps (the INCOMPLETE negative)."""
    if spec.get("s26_colab_check") == "do_nothing":
        # S26 (solver-engineer 08b): the do-nothing child is B79's dictionaries stopped after stop_after_step steps. Its log is the
        # S26 ramp (PHASE_CLOT_DT step=1..S, what assess_case reads its stop from), its fields are not read; `short` stops it early.
        n = int(spec["stop_after_step"]) if not short else max(1, int(spec["stop_after_step"]) // 3)
        lines, t = [], 0.0
        for k in range(n):
            d = min(6e-06 * 1.2 ** k, 5e-05)
            t += d
            lines.append(f"Time = {t:.10g}s\nPHASE_CLOT_DT step={k + 1} time={t!r} deltaT={d!r} binder={'max' if d == 5e-05 else 'growth'} "
                         f"dtElastic=4503599627370496 elasticRateMax=0 dtBe=4503599627370496 dtBeAcc=4503599627370496\n")
        lines.append("ExecutionTime = 90 s  ClockTime = 95 s\n\nEnd\n" if exit_code == 0 else "Foam::sigFpe::sigHandler(int) at ??:?\n")
        (case / "log.phaseClotAxisymmetricFluid").write_text("".join(lines))
        (case / "run-exit-code.txt").write_text(f"{exit_code}\n")
        (case / "log.wallTime").write_text("WALL_SECONDS=95\n")
        return
    sys.path.insert(0, str(Path(__file__).resolve().parent / "y_gate"))
    import y_synth
    g6 = spec["y_gate"]["gate6"]
    dt, end = g6["dt_est_s"], spec["end_time_s"]
    n_steps = int(math.ceil((end - 0.5 * dt) / dt - 1e-9))              # Time::run() is true while t < endTime - dt/2: the step that first reaches it is the last
    if short:
        n_steps = max(1, n_steps // 3)
    lines = [f"Time = {k * dt:.10g}s\n" for k in range(1, n_steps + 1)]
    lines.append("ExecutionTime = 500 s  ClockTime = 510 s\n\nEnd\n" if exit_code == 0 else "Foam::sigFpe::sigHandler(int) at ??:?\n")
    (case / "log.phaseClotAxisymmetricFluid").write_text("".join(lines))
    (case / "run-exit-code.txt").write_text(f"{exit_code}\n")
    (case / "log.wallTime").write_text("WALL_SECONDS=510\n")
    y_synth.build_case(case, spec["y_gate"], spec["plasma"]["nu_m2_s"], **options)


def synthesise_y_plug_child(case: Path, spec: dict, exit_code: int = 0, short: bool = False, **options) -> None:
    """A child of the symmetric Y's PLUG series (case-engineer 27b): the restart-test arm Y80_RT_A / Y80_RT_B (spec has stop_after_step) or the clot child Y81_*_PLUG. The plug
    spec's y_gate block has no gate6 (kind 'plug': mesh, geometry_sim, drive, plug), so it must NOT go to synthesise_y_child (KeyError). scripts/y_gate/y_rt_synth.py lays out
    the files: for the pair, an EXACT restart (A: full writes at steps leg1 - 4 .. leg2 and a log from step 1; B: the leg-2 case, restart.json, the step-leg2 directory and a log
    from step leg1 + 1), so assess_case.y_rt_pair PASSES it; for the clot child, a log to endTime - dt/2 and the initial c drawn by y_plug.py at the replica's cell centres.
    `options` plant ONE defect (y_rt_synth.build_rt_case: ulp=, dt_ulp=, late_leg1=, cold_b=, ...); `short` stops the log early (INCOMPLETE)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent / "y_gate"))
    import y_rt_synth
    if spec.get("stop_after_step") is None:
        y_rt_synth.build_plug_case(case, spec, exit_code=exit_code, short=short, **options)
        return
    controls = json.loads((Path(__file__).resolve().parents[1] / "constant" / "mainCaseControls.json").read_text())
    entry = next(e for e in controls["y_rt_pairs"] if spec["child_id"] in (e["a"], e["b"]))
    which = "A" if spec["child_id"] == entry["a"] else "B"
    y_rt_synth.build_rt_case(case, which, entry, **options)
    log = case / "log.phaseClotAxisymmetricFluid"
    if short:
        lines = log.read_text().split("\n")
        log.write_text("\n".join(lines[: len(lines) // 2]) + "\n")                          # no End, and the last step is below the stop
    elif exit_code != 0:
        log.write_text(log.read_text().replace("End\n", "Foam::sigFpe::sigHandler(int) at ??:?\n"))
    (case / "run-exit-code.txt").write_text(f"{exit_code}\n")


def _synthesise_child_body(
    case: Path,
    spec: dict,
    peak_traction: float | None = None,
    vn: float | None = None,
    debond_schedule: list[int] | None = None,
    exit_code: int = 0,
    c_extreme: float = 0.999,
    dg_peak: float = 1e-9,
    cohesive_cells: int = 0,
    omit_fields: bool = False,
    nan_field: bool = False,
    # THETA-NATIVE OUTPUT, as the solver writes it after S6c-2 deleted `c`.
    # The written fields become q, thetaC and thetaH; `c` survives only in 0/,
    # because create_cases.py still writes an initial condition for it. That
    # asymmetry is the real post-deletion shape of a returned run and it is
    # what the assessor's per-case convention choice has to cope with:
    # reading 0/c against a reconstructed final would compare two conventions
    # whose difference is precisely the drift S6c-2 removes.
    theta_native: bool = False,
    short: bool = False,
    transport_shift_cells: int | None = 20,
    transport_exit_code: int = 0,
    transport_dissolves: bool = False,
    transport_smears_to: float | None = None,
    transport_erodes_cells: int = 0,
    skeleton_at_cap: bool = False,
    us_scale: float = 1.0,
    skeleton_diverges: bool = False,
    # The MEASURED ambient-band velocity from run 20260811-100050's field,
    # not the 4.06e-6 the broken adjacency shell reported.
    body_velocity: float = 1.21e-3,
    # Per-step growth of the ADHESIVE FOOTPRINT onto virgin wall. Zero is the
    # post-fix behaviour; a non-zero schedule reproduces run 20260812-062701's
    # ratchet so the assessor is tested against it.
    footprint_growth: list[int] | None = None,
    # How the run ENDS once the core has gone. None keeps the body in the
    # domain. "clean_exit" removes it and its material. "stranded" removes the
    # core but leaves the material behind -- run 20260812-200349, where the
    # clot reached the outlet and left 83% of itself as a frozen obstruction.
    final_state: str | None = None,
    # Extra ROWS added to the clot over the run, keeping its length. Run
    # 20260812-200349: a spurious Uy reaching 17% of Ux advected the body into
    # the no-slip wall it sits on, so it stretched instead of translating --
    # length pinned at 90 um, height 20 -> 34 um, core 336 -> 557 cells.
    transport_stretches_rows: int = 0,
    # THE COHESIVE TEAR. A band of cells whose damage has reached
    # DgDetach, at a given height above the wall in CELL ROWS. Row 0 is
    # the wall itself, which is the case tear_measurement must call out
    # as a bond failure wearing a tear's clothes rather than as the
    # through-body break that was asked for.
    tear_rows: tuple[int, int] | None = None,
    tear_from_step: float = 0.4,
    # Peak fracture driving energy in the phase interface, as a MULTIPLE
    # of the bulk value. Run 20260814-055141 measured 13.5 -- the damage
    # was driven by the numerical Us pin, not by the material, and every
    # child eroded from the outside in as a result. Default is below 1,
    # i.e. the post-fix behaviour.
    interface_driver_ratio: float = 0.3,
    # STREAMWISE extent of the tear band, in cells. The default spans the
    # whole clot AND one column past it, which is right for the homogeneous
    # cohesive-tear fixtures but makes every tear touch fluid and therefore
    # read as depth 1. A band inside the body is what a core/shell tear looks
    # like, so its extent has to be settable.
    tear_cols: tuple[int, int] = (50, 111),
    # CORE/SHELL. Rows and columns of the buried core, or None for a single
    # material. The core is the region whose Gc is physiological, so nothing
    # in it may ever be damaged; a fixture that puts the tear inside it is how
    # the assessor's core_survived check gets tested.
    core_rows: tuple[int, int] | None = None,
    core_cols: tuple[int, int] = (60, 100),
    # Extra clot rows added over the run by GROWTH, as distinct from
    # transport_stretches_rows, which is the advection defect of run
    # 20260812-200349 and has its own scenario.
    growth_rows: int = 0,
    # Realised clot permeability, as the solver now reports it. `floored`
    # reproduces every run before 2026-08-14: kozenyCarman on the phase
    # fraction returns ~1e-22 inside the clot, the floor takes over, and k0p
    # has no effect at all.
    permeability_floored: bool = False,
    # Cells the SHELL is carried downstream over the run while the core stays
    # put. This is source 33's signature -- their core retains its shape at
    # every shear rate while the shell is pushed into an elongated filament --
    # and it is the thing the report now measures instead of asking whether a
    # damage variable crossed a threshold.
    shell_shift_cells: int = 0,
    # ... and the failure that looks like it from a distance: the WHOLE body
    # translating, core and all, which is exactly what was rejected.
    core_shift_cells: int = 0,
    # THE CONTENT-FCT LINE (S20 G3'lambda), one per step, in the solver's own format
    # (phaseClotAxisymmetricFluid.C, the PHASE_CLOT_CONTENT_FCT Info). None emits no
    # line (every other scenario); (lambdaFluxMean, zeroFluxRule) emits one, with
    # zeroFluxRule None giving the pre-S20 line (run 20261001-102832 xu5_g500 read
    # "activeFaces=56369 limitedFaces=10111 lambdaMin=0 lambdaFluxMean=0.99982924806
    # negAfter=0"). Step 1 is idle (activeFaces=0, lambdaFluxMean=1), as that log's was.
    fct: tuple | None = None,
    # BATCH 79 (the Y gate's child only): options for scripts/y_gate/y_synth.py build_case, each planting ONE defect (split=, q0_scale=, last_k=, content=, ...)
    y_options: dict | None = None,
) -> None:
    if spec.get("series") in ("y_mm", "y_mca", "y_mcu", "ax_ret"):      # ax_ret (release 1: AX_STEADY, ax_role steady) takes the stock foamRun log of the steady child, as MM_STEADY; y_mcu as y_mca; y_mca (design 2026-11-12): the same chain on the measured-angle Y, the same log forms
        assert not y_options, f"{spec['child_id']}: y_options is read only by the Y child"
        return synthesise_ymm_child(case, spec, exit_code=exit_code, short=short)
    if spec.get("series") == "s262_wideclot":
        assert not y_options, f"{spec['child_id']}: y_options is read only by the Y child"
        return synthesise_s262_child(case, spec, exit_code=exit_code, short=short)
    if spec.get("y_gate") and spec["y_gate"].get("kind") == "plug":
        return synthesise_y_plug_child(case, spec, exit_code=exit_code, short=short, **(y_options or {}))
    if spec.get("y_gate"):
        return synthesise_y_child(case, spec, exit_code=exit_code, short=short, **(y_options or {}))
    assert not y_options, f"{spec['child_id']}: y_options is read only by the Y child"
    dt = spec["delta_t_s"]

    nx_cells = spec["geometry"]["nx"]

    def in_core(idx: int) -> bool:
        if core_rows is None:
            return False
        row, col = idx // nx_cells, idx % nx_cells
        return (core_rows[0] <= row <= core_rows[1]
                and core_cols[0] <= col < core_cols[1])

    def damage_field(frac: float) -> list[float]:
        """Dg at a fraction `frac` through the run."""
        dg = [0.0, dg_peak * 0.5, dg_peak] + [0.0] * (N_CELLS - 3)
        if tear_rows is not None and frac >= tear_from_step:
            lo, hi = tear_rows
            for row in range(lo, hi + 1):
                for i in range(*tear_cols):
                    idx = row * nx_cells + i
                    if idx < N_CELLS:
                        dg[idx] = 0.99
        return dg

    # The last step lands ON end_time, as foamRun's adjustable step does (the seeded
    # child's 9.5238e-5 s is 19.05 steps of 5e-6 s: its 20th step is short).
    n_steps = int(math.ceil(spec["end_time_s"] / dt - 1e-9))
    # S25 B76-RT: a child with stop_after_step ends by the step-count stop (stopAfterStep), not at end_time_s (only its backstop). Its
    # log therefore runs exactly stop_after_step steps, each with the solver's PHASE_CLOT_DT record (what assess_case reads the stop
    # from), and `short` still cuts it below that stop, which is the negative: a log that stops early must not come out COMPLETE.
    stop_step = spec.get("stop_after_step")
    if stop_step is not None:
        n_steps = int(stop_step)
    if short:
        n_steps = max(1, n_steps // 3)
    area = spec["geometry"]["injury_length_m"] * spec["geometry"]["depth_m"]
    if peak_traction is None:
        peak_traction = PEAK_TRACTION * spec["wall_shear_rate_1_s"] / 200.0
    if vn is None:
        vn = VN_AT_200 * (spec["wall_shear_rate_1_s"] / 200.0) ** (1.0 / 3.0)

    lines, debonded = [], 0
    footprint, reformed = BONDED_FACES, 0
    for k in range(1, n_steps + 1):
        t = min(k * dt, spec["end_time_s"])
        lines.append(f"Time = {t:.10g}s\n")
        if stop_step is not None:
            lines.append(f"PHASE_CLOT_DT step={k} time={t:.10g} deltaT={dt:.17g} dtFluidCo=1 dtWave=1\n")
        # A skeleton at its iteration cap with a residual four orders worse:
        # the fixed point ran out of budget rather than converging. This is
        # what the finite-strain gate saw under 3x load, and the deformation
        # series runs at up to 40x, so the report has to survive it.
        lines.append(
            f"PHASE_CLOT_FSI_SWEEP time={t:.10g} sweep=1 "
            f"skelIters={SKEL_CAP if skeleton_at_cap else 9} "
            f"skelResidual={'1.7e-04' if skeleton_at_cap else '8.7e-08'}\n"
        )
        lines.append(
            f"PHASE_CLOT_FSI time={t:.10g} iterations=8 residual0=9.8e-04 "
            f"residual=4.1e-05 contraction=0.37 omega=0.5 converged=true\n"
        )
        # A diverging child stops EARLY. It writes the guard line, keeps the
        # fields it had reached, and does not run to the end -- which is the
        # whole point: run 20260811-051109 lost three children to SIGFPE and
        # returned nothing at all about the arterial regime.
        if skeleton_diverges and k == 3:
            lines.append(
                f"PHASE_CLOT_SKELETON_DIVERGED time={t:.10g} corrector=7 "
                f"reason=residualGrowing residual=3.4e-02 "
                f"consecutiveIncreases=5 UsPeak=8.1e-06\n"
            )
        if spec.get("advect_released"):
            # This line MUST track the solver's real format. When it did not,
            # the positional regex in assess_case silently matched nothing and
            # run 20260813-084207 reported a null body velocity on a run that
            # moved 49 cells. The parser is key-based now, and this fixture
            # carries the fields the solver actually prints.
            fields = [
                f"time={t:.10g}",
                f"Ux={body_velocity:.6g}",
                "Uy=0",
                "UyDiscarded=-9.1e-05",
                "crossFraction=0.054",
                "axisTilt=0.031",
                "bandCells=1144",
                "freeStreamUx=2.456e-03",
                f"ratioToFreeStream={abs(body_velocity)/2.456e-3:.6g}",
            ]
            if spec.get("body_velocity_field_dropped"):
                fields = [
                    f for f in fields
                    if not f.startswith(spec["body_velocity_field_dropped"] + "=")
                ]
            lines.append("PHASE_CLOT_BODY_VELOCITY " + " ".join(fields) + "\n")
        if spec["growth"]:
            lines.append(
                f"PHASE_CLOT_DIAGNOSTIC time={t:.10g} inventory=1.63e-14 "
                f"surfaceLoss=2.48e-15 outerFlux=-1.4e-16 "
                f"balanceResidual=-1.4e-16 "
                f"clotVolume={V0 + vn * area * t:.12g} "
                f"outletMinUx=0.000166 outletMeanUx=0.002 outletCells=40\n"
            )
        if spec["wall_condition"] == "clotWallAdhesion":
            new = (
                debond_schedule[k - 1]
                if debond_schedule and k - 1 < len(debond_schedule) else 0
            )
            debonded += new
            # THE RATCHET, reproducible on demand. footprint_growth models the
            # pre-fix solver: growth extends the adhesive footprint onto virgin
            # wall faces, each arriving fully bonded, so the total climbs past
            # BONDED_FACES and one new bond re-anchors the whole body. The
            # injury latch is supposed to make this impossible; the harness can
            # still generate it so the assessor is tested against a log that
            # shows it rather than only against logs that do not.
            grown = (
                footprint_growth[k - 1]
                if footprint_growth and k - 1 < len(footprint_growth) else 0
            )
            footprint += grown
            reformed += grown
            bonded = max(0, footprint - debonded)
            strength = spec["adhesive_strength_pa"]
            lines.append(
                f"PHASE_CLOT_DEBOND time={t:.10g} newFaces={new} "
                f"reformedFaces={grown} "
                f"debondedFaces={debonded} bondedClotFaces={bonded} "
                f"injuryFaces={footprint} "
                f"wallFaces=160 debondedArea={debonded * 2.25e-12:.6g} "
                f"peakTraction={peak_traction if bonded else 0.0:.6g} "
                f"peakTractionAny={peak_traction:.6g} strength={strength:.6g} "
                f"utilisation={peak_traction / strength:.6g}\n"
            )
        # A fixedValue patch emits NOTHING. PHASE_CLOT_DEBOND belongs to the
        # clotWallAdhesion condition, and the solver skips every other patch
        # type outright. An earlier version of this harness synthesised the
        # line for welded children anyway, with a comment asserting that they
        # report -- my assumption about the solver, written into the test, so
        # the test confirmed the assumption rather than the behaviour. All nine
        # required-strength children of run 20260810-212211 came back null.
        if cohesive_cells and k == n_steps:
            lines.append(
                f"PHASE_CLOT_DETACHMENT time={t:.10g} cells={cohesive_cells} "
                "volume=3.9e-18 maxDamage=0.97\n"
            )
        # THE TEAR, as the solver would log it: damaged cells are erased
        # (PHASE_CLOT_DETACHMENT), and the piece they cut off loses its path
        # to the wall and is flagged released (PHASE_CLOT_RELEASED) with no
        # face having debonded.
        h_bulk = 2.6e-02
        driver = (
            f"PHASE_CLOT_DAMAGE_DRIVER time={t:.10g} Hbulk={h_bulk:.6g} "
            f"Hinterface={h_bulk * interface_driver_ratio:.6g} "
            f"Hblood=2.5e-06"
        )
        if core_rows is not None:
            # The core is ten times stiffer, and psi+ goes as tau^2/G, so it
            # stores about a tenth of the shell's driving energy. That ratio
            # is the design; a fixture that inverted it would let the report
            # pass on a clot whose core was the weaker material.
            driver += f" Hcore={h_bulk * 0.1:.6g} Hshell={h_bulk:.6g}"
            driver += " DgCore=0 DgShell=0.99"
        lines.append(driver + f" maxDg={dg_peak:.6g}\n")
        # The realised clot permeability, from the solver rather than from
        # k0p. Two decades apart under kozenyCarman, and the difference was
        # invisible until run 20260814-055141 was measured cell by cell.
        k_floor = 2.22e-16
        if permeability_floored:
            k_min = k_max = k_floor
            floored = 324
        else:
            k_min = spec.get("k0p_core_m2") or spec["k0p_m2"]
            k_max = spec["k0p_m2"]
            floored = 0
        lines.append(
            f"PHASE_CLOT_PERMEABILITY time={t:.10g} "
            f"model={spec.get('permeability_model', 'kozenyCarman')} "
            f"clotCells=324 kClotMin={k_min:.6g} kClotMax={k_max:.6g} "
            f"flooredCells={floored} floor={k_floor:.6g}\n"
        )

        # A HEALTHY SYNTHETIC RUN MUST CARRY THE INSTRUMENTS A HEALTHY REAL
        # RUN CARRIES. The solver emits PHASE_CLOT_PHASE_BOUNDS and
        # PHASE_CLOT_PLATELET on EVERY timestep -- Batch 25 logged 20,099 of
        # each for 20,099 steps -- and this fixture emitted neither. That was
        # invisible while both gates were fail-open, and it broke the build
        # the moment they were made fail-closed on 2026-09-08: the "healthy"
        # scenario was asserting exit 0 from a log that a correct assessor
        # must reject as unassessable. The fixture was wrong, not the gate.
        #
        # Derived from c_extreme so it stays consistent with the c field
        # written below, which means the out-of-bounds scenarios keep
        # discriminating: c_extreme 0.999 gives cUnder = cOver = 0, while a
        # scenario driving c_extreme past 1 produces a real overshoot here.
        c_lo, c_hi = -abs(c_extreme), abs(c_extreme)
        q_min_syn = 0.5*(c_lo + 1.0)
        # S6c-2: EMITTED IN q, AS THE SOLVER NOW DOES. Derived from the same
        # c_lo/c_hi so the scenarios keep discriminating exactly as before:
        # q = 0.5*(c + 1), and assess_case converts back on read.
        q_hi_syn = 0.5*(c_hi + 1.0)
        lines.append(
            f"PHASE_CLOT_PHASE_BOUNDS time={t:.10g} "
            f"qMin={q_min_syn:.12g} qMax={q_hi_syn:.12g} "
            f"qUnder={max(0.0, -q_min_syn):.12g} "
            f"qOver={max(0.0, q_hi_syn - 1.0):.12g} "
            f"qNegCells={0 if q_min_syn >= 0 else 1} "
            f"qNegMin={min(0.0, q_min_syn):.12g} "
            f"qNegAmpMax={0.0 if q_min_syn >= 0 else 1.0/max(abs(q_min_syn), 1e-6):.12g} "
            f"qNegVolume={0.0 if q_min_syn >= 0 else 5e-19:.12g} "
            f"qNegContent={0.0 if q_min_syn >= 0 else 5e-19*abs(q_min_syn):.12g}\n"
        )
        lines.append(
            f"PHASE_CLOT_PLATELET time={t:.10g} wMax=1 wMin=0.3 "
            f"VnMagMax=3.75e-05 wOverBound=0 WpDevMax=0.05 qMin=1e-06 "
            f"wDevBlood=0.1\n"
        )
        if fct is not None:
            lam, rule = fct
            act, lim, lam_k = (0, 0, 1) if k == 1 else (56369, 10111, lam)
            lines.append(
                f"PHASE_CLOT_CONTENT_FCT time={t:.10g} activeFaces={act} "
                f"limitedFaces={lim} lambdaMin={0 if act else 1} lambdaFluxMean={lam_k} "
                f"negAfter=0"
                + ("" if rule is None else f" zeroFluxRule={rule} partitionSumDevMax=0")
                + "\n")
        if tear_rows is not None and k >= max(1, int(tear_from_step * n_steps)):
            if k == max(1, int(tear_from_step * n_steps)):
                lines.append(
                    f"PHASE_CLOT_DETACHMENT time={t:.10g} cells=61 "
                    "volume=1.0e-16 maxDamage=0.99\n"
                )
            lines.append(
                f"PHASE_CLOT_RELEASED time={t:.10g} cells=180 volume=3.0e-16\n"
            )
    lines.append(
        "ExecutionTime = 500 s  ClockTime = 510 s\n\nEnd\n"
        if exit_code == 0 else "Foam::sigFpe::sigHandler(int) at ??:?\n"
    )
    (case / "log.phaseClotAxisymmetricFluid").write_text("".join(lines))
    (case / "run-exit-code.txt").write_text(f"{exit_code}\n")
    (case / "log.wallTime").write_text("WALL_SECONDS=510\n")

    # theta_ref for the reconstruction. Fixed rather than read: the gate
    # children carry no skeletonVolumeFraction, so the fixture has to supply
    # one, and it must be the same number the assessor will read back.
    theta_ref = 0.45

    def write_phase(d: Path, c_field: list[float]) -> None:
        """The phase field, in whichever convention this child writes."""
        if not theta_native:
            write_scalar(d / "c", c_field)
            return
        q = [(v + 1.0) / 2.0 for v in c_field]
        write_scalar(d / "q", q)
        write_scalar(d / "thetaC", [theta_ref * (1.0 - v) for v in q])
        write_scalar(d / "thetaH", [0.0] * len(q))

    def make_theta_native() -> None:
        """Convert 0/ and the dictionary, once the time dirs are written.

        0/c stays, exactly as create_cases.py leaves it, and 0/thetaC and
        0/thetaH are derived FROM it so the two conventions agree at t = 0 --
        which is what run 20260920-060033 measured on the real solver
        (6.7e-16). A fixture that seeded them independently would hide a
        convention error behind a plausible initial condition.
        """
        if not theta_native:
            return
        props = case / "constant" / "phaseClotProperties"
        text = props.read_text() if props.exists() else ""
        if "skeletonVolumeFraction" not in text:
            props.parent.mkdir(parents=True, exist_ok=True)
            props.write_text(text + f"\nskeletonVolumeFraction {theta_ref};\n")
        zero_c = case / "0" / "c"
        if not zero_c.is_file():
            raise AssertionError(
                "theta_native fixture: 0/c is absent, so 0/thetaC cannot be "
                "derived from it and the t=0 measurements would test nothing"
            )
        import re as _re
        m = _re.search(
            r"(?ms)internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*"
            r"\(\s*(.*?)\s*\)\s*;",
            zero_c.read_text(),
        )
        if m:
            c0 = [float(v) for v in m.group(2).split()]
        else:
            u = _re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;",
                           zero_c.read_text())
            if not u:
                raise AssertionError("theta_native fixture: cannot parse 0/c")
            c0 = [float(u.group(1))] * N_CELLS
        q0 = [(v + 1.0) / 2.0 for v in c0]
        write_scalar(case / "0" / "thetaC", [theta_ref * (1.0 - v) for v in q0])
        write_scalar(case / "0" / "thetaH", [0.0] * len(q0))

    if omit_fields:
        make_theta_native()
        return
    value = spec["write_interval_s"]
    write_times = []
    if stop_step is not None:
        # write_every_step: a full time directory at EVERY step, of which controlDict's purgeWrite keeps the last K (create_cases.py
        # S25_RT1_PURGE_WRITE = 10, so steps stop-9..stop: N0 = stop-5 survives). K is read from the case's own controlDict, not restated.
        pw = re.search(r"^\s*purgeWrite\s+(\d+)\s*;", (case / "system" / "controlDict").read_text(), re.M)
        assert pw and spec.get("write_every_step"), "a stop_after_step child must carry write_every_step and a purgeWrite"
        first = max(1, n_steps - int(pw.group(1)) + 1)
        write_times = [round(min(k * dt, spec["end_time_s"]), 10) for k in range(first, n_steps + 1)]
    else:
        while value <= spec["end_time_s"] + 1e-12:
            write_times.append(value)
            value = round(value + spec["write_interval_s"], 10)
    for value in write_times:
        d = case / f"{value:.10g}"
        d.mkdir(parents=True, exist_ok=True)
        c = [c_extreme, -c_extreme] + [0.5] * (N_CELLS - 2)
        write_phase(d, c)
        write_scalar(d / "Dg", damage_field(value / spec["end_time_s"]))
        write_scalar(d / "poroPerm", [spec["k0p_m2"]] * N_CELLS)
        write_scalar(d / "shearRate", [spec["wall_shear_rate_1_s"]] * N_CELLS)
        # Us SCALES WITH THE SHEAR RATE. A constant here would let the
        # deformation table report the same strain at 1000/s and 8000/s and
        # still pass, which is precisely the kind of fixture that let the
        # transport test pass on a clot that never moved.
        load = spec["wall_shear_rate_1_s"] / 200.0
        us = [(US_MAX_AT_200 * load * us_scale, 1e-8, 0.0)] * N_CELLS
        if nan_field:
            us[0] = (float("nan"), 0.0, 0.0)
        write_vector(d / "Us", us)

    # The clot, as a block of cells, so a centroid can be computed and a shift
    # can be seen. NX matches the mural mesh the case actually uses.
    nx, h = spec["geometry"]["nx"], spec["geometry"]["h_m"]
    write_scalar(case / "0" / "Ccx",
                 [((i % nx) + 0.5) * h for i in range(N_CELLS)])
    # Ccy too, or the HEIGHT metrics silently return None and `translating`
    # degrades to a length-only check -- which is exactly the blind spot that
    # let run 20260812-200349's 70% vertical stretch read as a clean
    # translation.
    write_scalar(case / "0" / "Ccy",
                 [((i // nx) + 0.5) * h for i in range(N_CELLS)])

    # THE MATERIAL INDICATOR, written only for a core/shell child, exactly as
    # the initialiser does. Absent otherwise, which is what the solver's
    # single-material path expects and what every existing scenario gets.
    #
    # It is written at EVERY time, not only at 0, because the solver now
    # advects it: the label is a property of the material, so when the shell
    # is carried downstream the label goes with it. A fixture that kept it
    # fixed would let a report pass that had silently swapped the two
    # materials' moduli as the clot moved.
    def core_shell_fields(shell_dx: int, core_dx: int, extra_rows: int):
        """c and shell at one time, with the two regions moved separately."""
        c_field = [c_extreme] * N_CELLS
        shell_field = [1.0] * N_CELLS
        rows_total = 13 + extra_rows
        # Shell first, then core over the top of it, so the core wins where
        # they overlap -- which is what a buried core means.
        for row in range(rows_total):
            for col in range(50 + shell_dx, min(110 + shell_dx, nx)):
                c_field[row * nx + col] = -c_extreme
        for row in range(core_rows[0], core_rows[1] + 1):
            for col in range(core_cols[0] + core_dx,
                             min(core_cols[1] + core_dx, nx)):
                idx = row * nx + col
                c_field[idx] = -c_extreme
                shell_field[idx] = 0.0
        return c_field, shell_field

    if core_rows is not None:
        c0f, s0f = core_shell_fields(0, 0, 0)
        write_scalar(case / "0" / "shell", s0f)
        write_scalar(case / "0" / "c", c0f)
        if theta_native:
            q0 = [(v + 1.0) / 2.0 for v in c0f]
            write_scalar(case / "0" / "thetaC",
                         [theta_ref * (1.0 - v) for v in q0])
            write_scalar(case / "0" / "thetaH", [0.0] * len(q0))

    def clot_at(offset_cells: int, dissolve: bool = False,
                depth: float | None = None,
                trailing_extra: int = 0, extra_rows: int = 0) -> list[float]:
        # trailing_extra advances the UPSTREAM edge further than the
        # downstream one, which is erosion from behind rather than
        # translation -- the failure mode of run 20260812-041322, where the
        # trailing edge ran 17 cells and the leading edge only 9.
        lo, hi = 50 + offset_cells + trailing_extra, 110 + offset_cells
        rows = 1 if dissolve else 13 + extra_rows
        # `depth` weakens c towards zero while KEEPING the footprint, which is
        # what advecting at Courant 16.2 actually did in run 20260811-195034:
        # c_min -0.997 -> -0.145 with the cell count unchanged at ~721. The
        # `dissolve` flag above shrinks the body instead, so the cell count
        # moves and volume_change_fraction sees it. Only this mode reproduces
        # the failure that got past the report.
        # c_extreme must survive into these fields: the out-of-bounds
        # scenario injects it, and an earlier version of this block overwrote
        # it with a hard-coded 0.9, silently disarming that test.
        inside = -(depth if depth is not None else c_extreme)
        field = [c_extreme] * N_CELLS
        for row in range(rows):
            for i in range(lo, min(hi, nx)):
                field[row * nx + i] = inside
        return field

    # ONE CONTINUOUS TIME SERIES. There is no transport stage any more: the
    # timestep is adaptive and the clot peels, deforms and travels in the same
    # run, so the fixture writes one series in which the body moves.
    #
    # THE SYNTHETIC DATA MUST OBEY THE SOLVER'S COUPLING, not the scenario's
    # wishes. Advection is gated on `released`, which the connectivity sweep
    # sets to zero for the WHOLE clot while any face remains bonded. A body
    # that never fully debonds therefore cannot move, and synthesising motion
    # for one would let a scenario "prove" transport the solver could never
    # produce -- the same defect as synthesising PHASE_CLOT_DEBOND lines for
    # welded children, which is why run 20260810-212211 shipped nine nulls
    # against a passing test.
    fully_released = sum(debond_schedule or []) >= BONDED_FACES
    # A COHESIVE TEAR RELEASES A FRAGMENT WITH NO DEBONDING AT ALL. That is
    # the whole mechanism of the tear series: updateReleasedIndicator() asks
    # whether a clot cell still has a path through clot material to an intact
    # bond, and the tear cuts that path. So `moves` must not require the bond
    # to have failed, or the fixture would assert that a welded clot can never
    # shed anything -- the opposite of what this series is testing.
    torn_free = tear_rows is not None and spec.get("advect_released")
    moves = (
        spec.get("advect_released")
        and (fully_released or torn_free)
        and transport_shift_cells is not None
    )
    total_shift = transport_shift_cells if moves else 0

    # Motion starts only once the bond has actually gone, which for the real
    # schedules is partway through the series.
    release_step = 0
    if torn_free:
        # Motion starts when the tear opens, not when the bond goes.
        release_step = int(tear_from_step * len(
            [1 for _ in range(int(round(spec["end_time_s"]
                                       / spec["write_interval_s"])))]
        ))
    if debond_schedule:
        run = 0
        for i, n in enumerate(debond_schedule):
            run += n
            if run >= BONDED_FACES:
                release_step = i + 1
                break

    # The transport fixtures re-write the material fields at the same directories the fields above were written at; for a
    # stop_after_step child those are its every-step directories (write_times), not the write_interval_s ones.
    times = []
    value = spec["write_interval_s"]
    if stop_step is not None:
        times = list(write_times)
    else:
        while value <= spec["end_time_s"] + 1e-12:
            times.append(round(value, 10))
            value = round(value + spec["write_interval_s"], 10)


    for k, t_now in enumerate(times, start=1):
        d = case / f"{t_now:.10g}"
        d.mkdir(parents=True, exist_ok=True)
        frac = 0.0
        if moves and len(times) > release_step:
            frac = max(0.0, (k - release_step) / (len(times) - release_step))
        depth = None
        if transport_smears_to is not None:
            depth = c_extreme + (transport_smears_to - c_extreme)*min(1.0, k/len(times))
        # Dissolution has to be PROGRESSIVE, or the first frame is already
        # dissolved and there is nothing to compare the last one against --
        # the metric would report a conserved body that was never there.
        shrinking = transport_dissolves and k > len(times) // 2
        # Growth adds rows through the run, on the same mechanism as the
        # stretch defect but for the opposite reason: one is the clot gaining
        # material, the other is the phase field being pulled into a wall.
        # Separate knobs so the scenario that pins the stretch cannot be
        # satisfied by a fixture that grew instead.
        c_field = clot_at(int(round(total_shift*frac)), shrinking, depth,
                          int(round(transport_erodes_cells*frac)),
                          int(round(transport_stretches_rows*frac))
                          + int(round(growth_rows*k/len(times))))
        if final_state is not None and k == len(times):
            # The core is gone either way; what differs is the MATERIAL.
            c_field = [c_extreme] * N_CELLS
            if final_state == "stranded":
                # The trail the body left along its whole path: same 13 rows
                # and same upstream edge as clot_at uses, running all the way
                # to the outlet the core departed through.
                for row in range(13):
                    for i in range(50, nx):
                        c_field[row * nx + i] = 0.4
            elif final_state != "clean_exit":
                raise ValueError(f"unknown final_state {final_state!r}")
        load = spec["wall_shear_rate_1_s"] / 200.0
        us = [(US_MAX_AT_200*load*us_scale, 1e-8, 0.0)] * N_CELLS
        if core_rows is not None:
            # The two regions move independently, and Us follows the material
            # contrast: strain goes as 1/G, so the 4 Pa shell reaches ten
            # times the 40 Pa core. A fixture with one uniform Us would let a
            # report pass on a solve in which the moduli never differed.
            progress = k / len(times)
            c_field, shell_field = core_shell_fields(
                int(round(shell_shift_cells * progress)),
                int(round(core_shift_cells * progress)),
                int(round(growth_rows * progress)),
            )
            write_scalar(d / "shell", shell_field)
            us = [
                (US_MAX_AT_200 * load * us_scale * (1.0 if s < 0.5 else 10.0),
                 1e-8, 0.0)
                for s in shell_field
            ]
        write_phase(d, c_field)
        write_scalar(d / "Dg", damage_field(k / len(times)))
        write_scalar(d / "poroPerm", [spec["k0p_m2"]] * N_CELLS)
        write_scalar(d / "shearRate", [spec["wall_shear_rate_1_s"]] * N_CELLS)
        if nan_field:
            us[0] = (float("nan"), 0.0, 0.0)
        write_vector(d / "Us", us)

    make_theta_native()


def synthesise_child(case: Path, spec: dict, *args, **kwargs) -> None:
    """_synthesise_child_body, then the step watcher's log (probe design 2026-11-19-probe-held-clot-fixed-dt.md rev. 3, R3.3): a stop_after_step child is stopped by scripts/step_stop_watcher.py, whose stdout Allrun
    redirects to log.stepWatcher, and the assessor marks a stop_after_step child INADMISSIBLE without that log's `start` line (assess_case.step_watcher_defect). The fixture carries what the new watcher prints: the
    start line and, unless the log is cut short (`short`, the INCOMPLETE negative), the touch. Every other child is as before."""
    _synthesise_child_body(case, spec, *args, **kwargs)
    stop = spec.get("stop_after_step")
    if stop is None:
        return
    stop = stop["leg2"] if isinstance(stop, dict) and (case / "restart.json").is_file() else stop["leg1"] if isinstance(stop, dict) else stop
    text = f"step_stop_watcher: start case=runs/{spec.get('child_id')} stop_after_step={stop} deadline=3600 s (stopTime 3000 from system/controlDict + margin 600 s)\n"
    if not kwargs.get("short"):
        text += f"step_stop_watcher: touched stopAfterStep at PHASE_CLOT_DT step={int(stop) - 1}\n"
    (case / "log.stepWatcher").write_text(text)


def generate_whole(root: Path):
    """The case's WHOLE matrix, as the old unfiltered generation wrote it: the 8 GiB output cap of a wide series is per launch set (S33 case design 2026-11-18 section 4 item 6) and an unfiltered
    generation of the real controls is refused (y_mca, 11.7 GiB), so scripts/generate_whole_matrix.py generates it in launch sets and merges runs/. Returns a CompletedProcess-like (returncode, stdout, stderr)."""
    import importlib.util
    import types
    sp = importlib.util.spec_from_file_location("generate_whole_matrix", Path(__file__).resolve().parents[3] / "scripts" / "generate_whole_matrix.py")
    mod = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(mod)
    rc, text, _sets = mod.generate_whole(root)
    return types.SimpleNamespace(returncode=rc, stdout=text, stderr="")


def build_case(tmp: Path, generate: bool = True) -> Path:
    cases = tmp / "cases"
    cases.mkdir()
    root = cases / CASE.name
    ignore = shutil.ignore_patterns(
        "__pycache__", "*.pyc", "runs", "postProcessing", "log.*"
    )
    shutil.copytree(CASE, root, ignore=ignore)
    for name in ("AM2020_straight_tube_growth_mechanics_smoke",
                 "AM2020_mural_geometry_gate"):
        shutil.copytree(CASE.parent / name, cases / name, ignore=ignore)
    if generate:
        done = generate_whole(root)
        if done.returncode != 0:
            raise subprocess.CalledProcessError(done.returncode, "create_cases.py", done.stdout, done.stderr)
    return root


def run_assessor(root: Path) -> tuple[int, dict]:
    done = subprocess.run(
        [sys.executable, str(root / "scripts" / "assess_case.py"), str(root)],
        text=True, capture_output=True,
    )
    path = root / "postProcessing" / "mainCase" / "result.json"
    if not path.is_file():
        raise AssertionError(
            f"no result.json\nstdout:{done.stdout}\nstderr:{done.stderr}"
        )
    return done.returncode, json.loads(path.read_text())


GOOD_BUILD = "'libphaseClotAxisymmetricFluid.so' is up to date.\n"
BAD_BUILD = (
    "phaseClotAxisymmetricFluid.C:718:31: error: no match for 'operator&'\n"
    "make: *** [phaseClotAxisymmetricFluid.o] Error 1\n"
)

# A peel that advances: the shape the demonstration children must produce.
PEEL_FULL = [0, 0, 2, 5, 7, 6, 6, 5, 5, 4, 4, 4, 3, 3, 2, 2, 1, 1]

# 59 of 60, one face surviving.  This is what run 20260811-004647 actually did
# at 1.2 Pa: the peel arrests because the traction relaxes below the strength
# once the clot hangs by a single face.  It is a distinct outcome from a full
# release and the report must not blur the two, so the schedules differ by one
# face and the expectations below check the consequence -- released_cells and
# transport are zero here and non-zero for the 0.8 Pa child.
PEEL_ARREST = PEEL_FULL[:-1] + [0]
PEEL_PARTIAL = [0] * 8 + [1, 1, 2, 2, 1, 1, 1]

# Above this the bond is 'unbreakable' by the controls file's own
# definition; mainCaseControls sets adhesive_strength.upper_bound_pa.
COHESIVE_BOUND_PA = 15600.0


def peel_schedule(strength_pa: float, shear_rate_1_s: float) -> list:
    """Route a demonstration child to the outcome its strength produces.

    Routed on strength RELATIVE TO THE FLOW, not on absolute Pa. The bond
    traction is set by the flow, so 6.0 Pa at 1500 1/s is the same operating
    point as 0.8 Pa at 200 1/s -- the venous rate the three regimes were
    measured at. Keying on absolute Pa sent the arteriolar demonstration child
    to PEEL_PARTIAL, i.e. the fixture quietly asserted it would stall, which is
    the opposite of what it is for.
    """
    # AN UNBREAKABLE BOND NEVER DEBONDS. The required-strength and
    # cohesive-tear children run at 1e9 Pa precisely so the wall cannot fail,
    # and routing them to PEEL_PARTIAL made the fixture assert nine faces came
    # off a bond that by construction cannot break. For the tear series that
    # is not cosmetic: `wall_held` is the control on the whole experiment, and
    # a fixture that breaks the wall would fail it for a reason the solver
    # will never produce.
    if strength_pa >= COHESIVE_BOUND_PA:
        return []
    equivalent = strength_pa * REFERENCE_SHEAR_1_S / shear_rate_1_s
    if equivalent < 1.0:
        return PEEL_FULL
    if equivalent < 1.5:
        return PEEL_ARREST
    return PEEL_PARTIAL


def variant(**overrides) -> dict:
    merged = {}
    for child_id, changes in overrides.items():
        merged[child_id] = dict(changes)
    return merged



def report_differences(a, b, path: str = "", out: list | None = None) -> list:
    """Every place two assessor reports disagree, as readable paths.

    Timings and absolute paths are excluded by name: they differ between two
    temporary directories for reasons that are not the report.
    """
    if out is None:
        out = []
    volatile = ("wall_seconds", "execution_time_s", "clock_time_s",
                "generated_at", "case_dir", "root", "path")
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in volatile:
                continue
            if k not in a or k not in b:
                out.append(f"{path}.{k}: {'missing in base' if k not in a else 'missing in new'}")
                continue
            report_differences(a[k], b[k], f"{path}.{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: length {len(a)} vs {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                report_differences(x, y, f"{path}[{i}]", out)
    elif isinstance(a, float) and isinstance(b, float):
        # The reconstruction is exact in exact arithmetic and 2q-1 costs one
        # rounding, so a last-digit difference is the float, not the report.
        if not (a == b or abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b))):
            out.append(f"{path}: {a!r} vs {b!r}")
    elif a != b:
        out.append(f"{path}: {a!r} vs {b!r}")
    return out

def exercise(name: str, per_child: dict, expectations, build_log=GOOD_BUILD,
             every_child: dict | None = None, after=None):
    with tempfile.TemporaryDirectory(prefix="am2020-main-") as tmp:
        root = build_case(Path(tmp))
        if build_log is not None:        # None = a local run, which has no build log
            (root / "log.Allwmake").write_text(build_log)
        matrix = json.loads((root / "runs" / "matrix.json").read_text())
        for spec in matrix:
            kwargs = per_child.get(spec["child_id"], {})
            if kwargs.get("_skip"):
                continue
            if every_child:
                kwargs = {**every_child, **kwargs}
            if spec.get("wall_condition") == "clotWallAdhesion" and "debond_schedule" not in kwargs:      # .get: MM_STEADY is a stock-solver child with no wall condition
                kwargs = dict(kwargs)
                kwargs["debond_schedule"] = peel_schedule(
                    spec["adhesive_strength_pa"], spec["wall_shear_rate_1_s"]
                )
            synthesise_child(root / "runs" / spec["child_id"], spec, **kwargs)
        if after is not None:            # files the runner, not the solver, leaves behind
            after(root)
        code, result = run_assessor(root)
        try:
            expectations(result, code)
        except AssertionError as error:
            raise AssertionError(f"{name}: {error}\n{json.dumps(result, indent=1)[:3000]}")
        print(f"{name:<38} -> {result['children_admissible']}/"
              f"{result['children_total']} admissible")
        return result


def _s16(controls: dict, child_id: str, **changes) -> None:
    """S16 negatives: set (or, with None, delete) keys on ONE named child.
    Refuses a child id that is not in the controls, so a renamed child
    cannot turn a negative into a test of nothing."""
    hits = [c for c in controls["children"] if c["child_id"] == child_id]
    if len(hits) != 1:
        raise AssertionError(f"S16 negative names {child_id!r}: {len(hits)} match")
    for key, value in changes.items():
        if value is None:
            hits[0].pop(key, None)
        else:
            hits[0][key] = value


# ---- S19, THE BLOCK-COUPLED STEP (batch 65; design 2026-10-03-S19-block-
# coupled-step rev. 4, APPROVED 2026-10-04) ----
#
# One negative per generator refusal, module-level so each can be run alone
# (each was run once, directly, by the solver-engineer, docket 20261003-0205
# report 09). (label, mutate(controls), the refusal's own words).
S19_REFUSALS = (
    ("a misspelt network_viscosity",
     lambda c: _s16(c, "fsb_ctl_r3", network_viscosity="kv"),
     "network_viscosity 'kv' is not one of none, kelvinVoigt."),
    ("a non-positive tau_v_s",
     lambda c: _s16(c, "fsb_ctl_r3", tau_v_s=0.0),
     "tau_v_s 0.0 must be a positive number of seconds"),
    ("R3 under segregated",
     lambda c: _s16(c, "fsb_ctl_r3", momentum_pressure_coupling=None),
     "network_viscosity kelvinVoigt needs momentum_pressure_coupling blockCoupled"),
    ("R3 with the content weight",
     lambda c: _s16(c, "fsb_ctl_r3", network_pressure_weight="contentRatio"),
     "network_viscosity kelvinVoigt with network_pressure_weight contentRatio"),
)


# ---- S22, THE BLOCK STEP'S LINEAR SOLVER (batch 71; design 2026-10-07-S22-pardiso-
# block-solver rev. 2.1 sections 4 and 7) ----
#
# One negative per generator refusal (create_cases.py s22_key_refusal), module-level so
# each runs alone: `python3 -B -c "import dry_run; dry_run.s22_generator_negatives('<label>')"`
# from the scripts directory. (label, mutate(controls), the refusal's own words).
S22_REFUSALS = (
    ("a misspelt block_linear_solver",
     lambda c: _s16(c, "S22v_G40_C", block_linear_solver="mkl"),
     "block_linear_solver 'mkl' is not one of pardiso, umfpack (S22 section 4)."),
    ("a non-string block_linear_solver",
     lambda c: _s16(c, "S22v_G40_C", block_linear_solver=True),
     "block_linear_solver True is not one of pardiso, umfpack (S22 section 4)."),
    ("a negative block_solver_threads",
     lambda c: _s16(c, "S22v_G40_E", block_solver_threads=-1),
     "block_solver_threads -1 must be an integer >= 0"),
    ("a fractional block_solver_threads",
     lambda c: _s16(c, "S22v_G40_E", block_solver_threads=1.5),
     "block_solver_threads 1.5 must be an integer >= 0"),
    ("a boolean block_solver_threads",
     lambda c: _s16(c, "S22v_G40_E", block_solver_threads=True),
     "block_solver_threads True must be an integer >= 0"),
    ("a non-bool block_solver_reproducible",
     lambda c: _s16(c, "S22v_G40_C", block_solver_reproducible="yes"),
     "block_solver_reproducible 'yes' must be true or false (S22 section 4)."),
    ("a label block_solver_reproducible",
     lambda c: _s16(c, "S22v_G40_C", block_solver_reproducible=1),
     "block_solver_reproducible 1 must be true or false (S22 section 4)."),
    ("block_solver_reproducible under umfpack",
     lambda c: _s16(c, "S22v_G40_A", block_solver_reproducible=True),
     "block_solver_reproducible is MKL's conditional-numerical-reproducibility switch; under "
     "block_linear_solver umfpack it would be silently inert"),
    ("block_linear_solver without blockCoupled",
     lambda c: _s16(c, "S22v_G40_C", momentum_pressure_coupling=None, network_viscosity=None, tau_v_s=None,
                    _tau_v_s_status=None),
     "block_linear_solver is read only under momentum_pressure_coupling blockCoupled"),
    ("block_solver_threads without blockCoupled",
     lambda c: _s16(c, "em78_G4_s18p_ctl", block_solver_threads=2),
     "block_solver_threads is read only under momentum_pressure_coupling blockCoupled"),
    ("block_solver_reproducible without blockCoupled",
     lambda c: _s16(c, "em78_G4_s18p_ctl", block_solver_reproducible=False),
     "block_solver_reproducible is read only under momentum_pressure_coupling blockCoupled"),
    ("an unknown solver_library",
     lambda c: _s16(c, "S22v_G40_A0", solver_library="p1"),
     "solver_library 'p1' is not one of p2prime, s22, baseline, s26, s36 (S22 section 7)."),
    ("solver_library p2prime without block_linear_solver umfpack",
     lambda c: _s16(c, "S22v_G40_A0", block_linear_solver="pardiso"),
     "solver_library p2prime runs the P2-prime solver, which has only UMFPACK"),
    ("solver_library p2prime with a thread count P2' ignores",
     lambda c: _s16(c, "S22v_G40_A0", block_solver_threads=1),
     "solver_library p2prime runs the P2-prime solver, which has only UMFPACK"),
    ("S22v_G40_E drifting from its parent",
     lambda c: _s16(c, "S22v_G40_E", k0p_m2=2e-15),
     "FSF parent check: S22v_G40_E differs from S22v_G40_A in k0p_m2"),
    ("S22v_G40_C without its named key",
     lambda c: _s16(c, "S22v_G40_C", block_linear_solver="umfpack"),
     "FSF parent check: S22v_G40_C does not differ from S22v_G40_A in its named key block_linear_solver"),
)


def s22_generator_negatives(only: str | None = None) -> None:
    """Each S22 generator refusal, seen to fire for its stated reason on a fresh copy
    (all of them, or the one whose label contains `only`)."""
    import copy
    ran = 0
    with tempfile.TemporaryDirectory(prefix="am2020-s22-neg-") as tmp:
        root = build_case(Path(tmp))
        shutil.rmtree(root / "runs")
        controls_path = root / "constant" / "mainCaseControls.json"
        pristine = controls_path.read_text()
        for label, mutate, expected in S22_REFUSALS:
            if only is not None and only not in label:
                continue
            broken = copy.deepcopy(json.loads(pristine))
            mutate(broken)
            controls_path.write_text(json.dumps(broken, indent=1))
            done = generate_whole(root)        # S33: the whole matrix, in launch sets (an unfiltered launch is over the per-launch-set cap before it reaches a per-child refusal); the refusal returned is the first that is not the cap
            said = (done.stdout + done.stderr).strip().splitlines()
            last = said[-1] if said else ""
            if done.returncode == 0:
                raise AssertionError(f"the generator ACCEPTED {label}; it must refuse")
            if expected not in last:
                raise AssertionError(f"the generator refused {label} for the WRONG reason: {last}")
            print(f"generator refuses: {label:<58} -> {last[:96]}")
            shutil.rmtree(root / "runs", ignore_errors=True)
            ran += 1
        controls_path.write_text(pristine)
        # the pristine controls still generate (a negative that always fails proves nothing)
        done = generate_whole(root)
        assert done.returncode == 0, f"the pristine controls were refused: {(done.stdout + done.stderr)[-300:]}"
        # S22 keys are written to the dictionary only for a child that names them, with the exact words
        # the solver reads (S22 sections 2.4-2.6), and never to any of the 18 earlier children.
        props = lambda cid: (root / "runs" / cid / "constant" / "phaseClotProperties").read_text()
        assert "blockLinearSolver umfpack;" in props("S22v_G40_A")
        assert "blockLinearSolver pardiso;" in props("S22v_G40_C") and "blockSolverThreads" not in props("S22v_G40_C")
        assert "blockSolverThreads 1;" in props("S22v_G40_E") and "blockSolverThreads 1;" in props("S22v_G40_B")
        assert not any(k in props(c) for c in ("fsf_G40_klo_v250", "fsf_G4_kxu_r3_40", "em76_G4_s18")
                       for k in ("blockLinearSolver", "blockSolverThreads", "blockSolverReproducible"))
        assert (root / "runs" / "S22v_G40_A0" / "child.env").is_file()
        assert not any((root / "runs" / c / "child.env").exists() for c in ("S22v_G40_A", "fsf_G40_klo_v250"))
        shutil.rmtree(root / "runs", ignore_errors=True)
    assert ran > 0, f"no S22 negative matches {only!r}"
    print(f"   {ran} S22 generator negatives refused; the written keys are exactly the named ones")



# ---- S23, THE TORN-NETWORK FIX (batch 72; design 2026-10-07-S23-torn-network-debris
# rev. 3 sections 4 and 7) ----
#
# One negative per generator refusal (create_cases.py s23_key_refusal, and the BATCH 72
# parent pairs), module-level so each runs alone:
#   python3 -B -c "import dry_run; dry_run.s23_generator_negatives('<label>')"
# from the scripts directory. (label, mutate(controls), the refusal's own words).
# The children pinned to the S22 library by rev. 4.1 (design section 13.2 item 5: the 12 R3-off children),
# plus fsb_ctl_r3 (kelvinVoigt at the solver default tau_v 2.5e-4 s, below the 5e-4 s floor; CE report 25).
S23_PINNED_S22 = (
    "em76_G4_s18", "em78_G4_s18p_ctl", "em79_G4_s18p_Cnp", "em78_id", "xu5_g250", "xu5_g500",
    "xu5_g1000", "xu5_g2000", "xu5_id", "fsb_G40_klo_rest", "fs_G40_klo_rest_seg",
    "fsf_G4_kxu_nor3_40", "fsb_ctl_r3")
S23_REFUSALS = (
    ("volumetric_tear_ratio = 1 (the boundary: R_c <= 1 is refused)",
     lambda c: _s16(c, "S23v_G40", volumetric_tear_ratio=1.0),
     "volumetric_tear_ratio 1.0 must be finite and exceed 1"),
    ("volumetric_tear_ratio below 1",
     lambda c: _s16(c, "S23v_G40", volumetric_tear_ratio=0.5),
     "volumetric_tear_ratio 0.5 must be finite and exceed 1"),
    ("a negative volumetric_tear_ratio",
     lambda c: _s16(c, "S23v_G40", volumetric_tear_ratio=-21.95),
     "volumetric_tear_ratio -21.95 must be finite and exceed 1"),
    ("a NaN volumetric_tear_ratio",
     lambda c: _s16(c, "S23v_G40", volumetric_tear_ratio=float("nan")),
     "volumetric_tear_ratio nan must be finite and exceed 1"),
    ("an infinite volumetric_tear_ratio",
     lambda c: _s16(c, "S23v_G40", volumetric_tear_ratio=float("inf")),
     "volumetric_tear_ratio inf must be finite and exceed 1"),
    ("a boolean volumetric_tear_ratio",
     lambda c: _s16(c, "S23v_G40", volumetric_tear_ratio=True),
     "volumetric_tear_ratio True must be a number"),
    ("a string volumetric_tear_ratio",
     lambda c: _s16(c, "S23v_G40", volumetric_tear_ratio="21.95"),
     "volumetric_tear_ratio '21.95' must be a number"),
    ("volumetric_tear_ratio on a child that runs the S22 library",
     lambda c: _s16(c, "S23v_G4_r3_S22", volumetric_tear_ratio=21.95),
     "volumetric_tear_ratio is read only by the S23 solver; solver_library s22 runs the S22 reference library"),
    ("volumetric_tear_ratio on an old child too (every child is checked)",
     lambda c: _s16(c, "fsf_G40_klo_v250", volumetric_tear_ratio=0.0),
     "volumetric_tear_ratio 0.0 must be finite and exceed 1"),
    ("S23v_G40 drifting from its parent",
     lambda c: _s16(c, "S23v_G40", k0p_m2=2e-15),
     "FSF parent check: S23v_G40 differs from fsf_G40_klo_v250 in k0p_m2"),
    ("S23v_G4_r3 drifting from its parent (a physics switch)",
     lambda c: _s16(c, "S23v_G4_r3", tau_v_s=0.001),
     "FSF parent check: S23v_G4_r3 differs from fsf_G4_kxu_r3_40 in tau_v_s"),
    # BATCH 73 (production): P73_G4_r3_40 is S23v_G4_r3 with NO named key; P73_G40_40 is S23v_G40 with end_time_s and wall_budget_h
    ("P73_G4_r3_40 drifting from S23v_G4_r3 in a run control",
     lambda c: _s16(c, "P73_G4_r3_40", wall_budget_h=12.0),
     "FSF parent check: P73_G4_r3_40 differs from S23v_G4_r3 in wall_budget_h"),
    ("P73_G4_r3_40 drifting from S23v_G4_r3 in a physics key",
     lambda c: _s16(c, "P73_G4_r3_40", k0p_m2=5e-13),
     "FSF parent check: P73_G4_r3_40 differs from S23v_G4_r3 in k0p_m2"),
    ("P73_G40_40 drifting from S23v_G40 in a physics key",
     lambda c: _s16(c, "P73_G40_40", tau_v_s=0.001),
     "FSF parent check: P73_G40_40 differs from S23v_G40 in tau_v_s"),
    ("P73_G40_40 not extended (no end_time_s difference)",
     lambda c: _s16(c, "P73_G40_40", end_time_s=0.025),
     "FSF parent check: P73_G40_40 does not differ from S23v_G40 in its named key end_time_s"),
    ("P73_G40_40 keeping S23v_G40's cap (no wall_budget_h difference)",
     lambda c: _s16(c, "P73_G40_40", wall_budget_h=11.0),
     "FSF parent check: P73_G40_40 does not differ from S23v_G40 in its named key wall_budget_h"),
    ("P73_G40_40 with a frame key dropped (beyond its named keys)",
     lambda c: _s16(c, "P73_G40_40", frame_interval_s=None),
     "frame_interval_s"),
    # BATCH 74 (D74, the passive intact-network reference): D74_refI is S23v_G4_r3 with NO named key. The passive field is a
    # property of the BUILD, so a dictionary difference of any kind (a run control, a physics key, a library pin) is refused.
    ("D74_refI drifting from S23v_G4_r3 in a run control",
     lambda c: _s16(c, "D74_refI", wall_budget_h=12.0),
     "FSF parent check: D74_refI differs from S23v_G4_r3 in wall_budget_h"),
    ("D74_refI drifting from S23v_G4_r3 in the end time",
     lambda c: _s16(c, "D74_refI", end_time_s=0.03),
     "FSF parent check: D74_refI differs from S23v_G4_r3 in end_time_s"),
    ("D74_refI drifting from S23v_G4_r3 in a physics key",
     lambda c: _s16(c, "D74_refI", k0p_m2=5e-13),
     "FSF parent check: D74_refI differs from S23v_G4_r3 in k0p_m2"),
    ("D74_refI pinned to a reference library (it would run without the passive field)",
     lambda c: _s16(c, "D74_refI", solver_library="s22"),
     "FSF parent check: D74_refI differs from S23v_G4_r3 in solver_library"),
    ("D74_refI with a frame key dropped (beyond its named keys)",
     lambda c: _s16(c, "D74_refI", frame_interval_s=None),
     "frame_interval_s"),
    # BATCH 75 (D75, the re-run of the D74 measurement on rev. 3.1): D75_refI is S23v_G4_r3 with NO named key, exactly as D74_refI.
    # The rev. 3.1 changes are in the BUILD, so a dictionary difference of any kind is refused.
    ("D75_refI drifting from S23v_G4_r3 in a run control",
     lambda c: _s16(c, "D75_refI", wall_budget_h=12.0),
     "FSF parent check: D75_refI differs from S23v_G4_r3 in wall_budget_h"),
    ("D75_refI drifting from S23v_G4_r3 in the end time",
     lambda c: _s16(c, "D75_refI", end_time_s=0.03),
     "FSF parent check: D75_refI differs from S23v_G4_r3 in end_time_s"),
    ("D75_refI drifting from S23v_G4_r3 in a physics key",
     lambda c: _s16(c, "D75_refI", k0p_m2=5e-13),
     "FSF parent check: D75_refI differs from S23v_G4_r3 in k0p_m2"),
    ("D75_refI pinned to a reference library (it would run without the passive field)",
     lambda c: _s16(c, "D75_refI", solver_library="s22"),
     "FSF parent check: D75_refI differs from S23v_G4_r3 in solver_library"),
    ("D75_refI with a frame key dropped (beyond its named keys)",
     lambda c: _s16(c, "D75_refI", frame_interval_s=None),
     "frame_interval_s"),
    ("S23v_G4_r3_S22 without its named key solver_library",
     lambda c: _s16(c, "S23v_G4_r3_S22", solver_library=None),
     "FSF parent check: S23v_G4_r3_S22 does not differ from S23v_G4_r3 in its named key solver_library"),
    ("S23v_G4_r3_S22 not ending at 30 ms (no end_time_s difference)",
     lambda c: _s16(c, "S23v_G4_r3_S22", end_time_s=0.04),
     "FSF parent check: S23v_G4_r3_S22 does not differ from S23v_G4_r3 in its named key end_time_s"),
    ("an unknown solver_library on the S23 reference child",
     lambda c: _s16(c, "S23v_G4_r3_S22", solver_library="s21"),
     "solver_library 's21' is not one of p2prime, s22, baseline, s26, s36 (S22 section 7)."),
    # ---- rev. 4.1 (design section 13.2 items 4 and 5): R3 required on the S23 build ----
    # R1 (solver report 24): the marker's only value is tanDelta0.
    ("R1: a marker value other than tanDelta0 (sensitivityLimit tanDelta1)",
     lambda c: _s16(c, "S23v_G4_nor3", sensitivity_limit="tanDelta1"),
     "sensitivity_limit 'tanDelta1' is not one of tanDelta0"),
    ("R1: the marker value none (the solver refuses a PRESENT key that is not tanDelta0)",
     lambda c: _s16(c, "S23v_G4_nor3", sensitivity_limit="none"),
     "sensitivity_limit 'none' is not one of tanDelta0"),
    ("R1: a non-string marker",
     lambda c: _s16(c, "S23v_G4_nor3", sensitivity_limit=True),
     "sensitivity_limit True is not one of tanDelta0"),
    # R2: networkViscosity none (or absent) and not marked.
    ("R2: network_viscosity absent on the S23 build (the dictionary default is none)",
     lambda c: _s16(c, "S23v_G40", network_viscosity=None, tau_v_s=None, _tau_v_s_status=None),
     "network_viscosity none (or absent: the default is none) is refused on the S23 build"),
    ("R2: network_viscosity none, explicit, on a child other than S23v_G4_nor3",
     lambda c: _s16(c, "S23v_G40", network_viscosity="none", tau_v_s=None, _tau_v_s_status=None),
     "network_viscosity none (or absent: the default is none) is refused on the S23 build"),
    ("WHITELIST: the labelled sensitivity child without its marker",
     lambda c: _s16(c, "S23v_G4_nor3", sensitivity_limit=None),
     "S23v_G4_nor3: network_viscosity none on the S23 build needs the explicit marker"),
    ("WHITELIST: the marker on an R3-on child of the S23 build",
     lambda c: _s16(c, "S23v_G40", sensitivity_limit="tanDelta0"),
     "S23v_G40: sensitivity_limit is allowed only on S23v_G4_nor3"),
    ("WHITELIST: the marker on an R3-off child pinned to the S22 library",
     lambda c: _s16(c, "fsf_G4_kxu_nor3_40", sensitivity_limit="tanDelta0"),
     "fsf_G4_kxu_nor3_40: sensitivity_limit is allowed only on S23v_G4_nor3"),
    ("WHITELIST: the marker on the labelled child once it is pinned to another library (inert there)",
     lambda c: _s16(c, "S23v_G4_nor3", solver_library="s22"),
     "S23v_G4_nor3: sensitivity_limit is read only by the S23 solver"),
    # the CE's tightening: the marker labels the R3-off limit only, so it cannot waive the tau_v floor.
    ("MARKER + kelvinVoigt (tau_v 1.5 ms)",
     lambda c: _s16(c, "S23v_G4_nor3", network_viscosity="kelvinVoigt", tau_v_s=0.0015),
     "sensitivity_limit together with network_viscosity kelvinVoigt is refused"),
    ("MARKER + kelvinVoigt with a tiny tau_v (the floor must not be waived by the marker)",
     lambda c: _s16(c, "S23v_G4_nor3", network_viscosity="kelvinVoigt", tau_v_s=1e-9),
     "sensitivity_limit together with network_viscosity kelvinVoigt is refused"),
    # R3: kelvinVoigt without an explicit tau_v (the solver default 2.5e-4 s is below the floor).
    ("R3: kelvinVoigt without an explicit tau_v_s",
     lambda c: _s16(c, "S23v_G40", tau_v_s=None),
     "network_viscosity kelvinVoigt on the S23 build needs an explicit tau_v_s"),
    # R4: tau_v >= 5e-4 s. fsb_ctl_r3 has no BATCH parent pair, so it carries every tau_v here; it is
    # unpinned (solver_library None) because the floor applies to the S23 build only.
    ("R4: tau_v 4.99e-4 s (just below the floor)",
     lambda c: _s16(c, "fsb_ctl_r3", solver_library=None, tau_v_s=4.99e-4),
     "tau_v_s 0.000499 is below the 0.0005 s floor"),
    ("R4: the double just below 5e-4 (the comparison is >=, to the last bit)",
     lambda c: _s16(c, "fsb_ctl_r3", solver_library=None, tau_v_s=math.nextafter(5e-4, 0.0)),
     "is below the 0.0005 s floor"),
    ("R4: the solver default 2.5e-4 s written explicitly",
     lambda c: _s16(c, "fsb_ctl_r3", solver_library=None, tau_v_s=2.5e-4),
     "tau_v_s 0.00025 is below the 0.0005 s floor"),
    ("R4: tau_v 1e-6 s",
     lambda c: _s16(c, "fsb_ctl_r3", solver_library=None, tau_v_s=1e-6),
     "tau_v_s 1e-06 is below the 0.0005 s floor"),
    # S25 section 2F (time-unit scaling): time_scale is REQUIRED on every child, and the floor is the
    # solver's own timeScale x 5e-4 on the WRITTEN value. One negative per refusal.
    ("S25: a child without time_scale",
     lambda c: _s16(c, "P73_G4_r3_40", time_scale=None),
     "P73_G4_r3_40: time_scale is missing"),
    ("S25: time_scale 0",
     lambda c: _s16(c, "P73_G4_r3_40", time_scale=0),
     "time_scale 0 must be a finite number > 0"),
    ("S25: time_scale negative",
     lambda c: _s16(c, "P73_G4_r3_40", time_scale=-8.33),
     "time_scale -8.33 must be a finite number > 0"),
    ("S25: time_scale NaN",
     lambda c: _s16(c, "P73_G4_r3_40", time_scale=float("nan")),
     "time_scale nan must be a finite number > 0"),
    ("S25: time_scale a string",
     lambda c: _s16(c, "P73_G4_r3_40", time_scale="8.33"),
     "time_scale '8.33' must be a finite number > 0"),
    ("S25: time_scale true (a bool is not a number)",
     lambda c: _s16(c, "P73_G4_r3_40", time_scale=True),
     "time_scale True must be a finite number > 0"),
    ("S25: a non-unit time_scale on a child pinned to the s22 library (silently inert)",
     lambda c: _s16(c, "fsb_ctl_r3", time_scale=8.33),
     "that library predates S25 and never reads timeScale"),
    ("S25: tau_v 4.99e-4 s physical at time_scale 8.33 (the floor scales)",
     lambda c: _s16(c, "fsb_ctl_r3", solver_library=None, tau_v_s=4.99e-4, time_scale=8.33),
     "At time_scale 8.33 the written networkViscosityTau"),
    # nOuterCorrectors 1 (the end-of-step partition rule, section 13.6 hand-off)
    ("nOuterCorrectors 2 on an S23-build arm",
     lambda c: _s16(c, "S23v_G4_r3", n_outer_correctors=2),
     "n_outer_correctors 2 is refused on the S23 build"),
) + tuple(
    # item 5: each of the 13 pinned children, unpinned ALONE, is refused on the S23 build (the pin is
    # what lets it generate; fsb_ctl_r3 is the 13th, see its _why_solver_library)
    (f"PIN: {cid} without solver_library s22 is refused on the S23 build",
     (lambda cid_: (lambda c: _s16(c, cid_, solver_library=None)))(cid),
     ("network_viscosity kelvinVoigt on the S23 build needs an explicit tau_v_s" if cid == "fsb_ctl_r3"
      else "is refused on the S23 build: R3 is required"))
    for cid in S23_PINNED_S22
)


S23_SOLVER_C = Path(__file__).resolve().parents[3] / "user-applications" / "phaseClotAxisymmetricFluid" / "phaseClotAxisymmetricFluid.C"


# ---- THE Y-BIFURCATION GATE (BATCH 79; design 2026-10-14-case-y-bifurcation-gate.md rev. 2.2; case-engineer 12 and 13) ----
#
# One negative per generator refusal of the Y series' keys, module-level so each can be run alone
# (y_gate_generator_negatives(only=<label part>)): `y_gate` and `non_orthogonal_correctors` are read ONLY for the Y series, the mesh files are
# pinned by sha256, the keys that mean nothing on an unstructured mesh must be null, the write schedule is runTime tau1 with endTime 18 tau1 + [3 dt_est, 0.1 tau1]
# (rev. 2.2), `write_every_n_steps` (rev. 2.1) is read by nothing, and a Y child carries no run-control key of its own.
def _y_series(c: dict) -> dict:
    return c["series"]["s25_ygate"]


def _y_edit(c: dict, path: tuple, value) -> None:
    d = _y_series(c)
    for k in path[:-1]:
        d = d[k]
    if value is None:
        d.pop(path[-1], None)
    else:
        d[path[-1]] = value


Y_GATE_REFUSALS = (
    ("y_gate block on another series", lambda c: c["series"]["s25_5a"].update({"y_gate": _y_series(c)["y_gate"]}),
     "y_gate is read only for the Y series s25_ygate, s25_ys794, s25_ys850, s25_ys794_plug, s25_ys850_plug, s262_wideclot, y_mm, y_mca, y_mcu; here it would be silently inert"),
    ("non_orthogonal_correctors on another series", lambda c: c["series"]["s25_5a"].update({"non_orthogonal_correctors": 2}),
     "non_orthogonal_correctors is read only for the Y series s25_ygate, s25_ys794, s25_ys850, s25_ys794_plug, s25_ys850_plug, s262_wideclot, y_mm, y_mca, y_mcu; here it would be silently inert"),
    ("the Y series without non_orthogonal_correctors", lambda c: _y_edit(c, ("non_orthogonal_correctors",), None),
     "non_orthogonal_correctors is required by the Y series"),
    ("write_every_n_steps (the rev. 2.1 step schedule) on the Y child", lambda c: _s16(c, "B79_Y_GATE", write_every_n_steps=163),
     "write_every_n_steps is read by nothing"),
    ("write_every_n_steps on a non-Y child", lambda c: _s16(c, "S25_5a_tan", write_every_n_steps=163),
     "write_every_n_steps is read by nothing"),
    ("write_every_n_steps left in the gate-6 block", lambda c: _y_edit(c, ("y_gate", "gate6", "write_every_n_steps"), 163),
     "gate6.write_every_n_steps was the rev. 2.1 step schedule"),
    ("write_interval_s the rev. 2.1 time equivalent (163 dt_est) instead of tau1", lambda c: _y_edit(c, ("write_interval_s",), 0.0005083644),
     "write_interval_s 0.0005083644 != gate6.tau1_s 0.00050976"),
    ("end_time_s exactly 18 tau1 (no margin for the 18th write)", lambda c: _y_edit(c, ("end_time_s",), 0.00917568),
     "must be in [3 dt_est"),
    ("end_time_s the rev. 2.1 value 9.176e-3 (0.5 dt_est past 18 tau1)", lambda c: _y_edit(c, ("end_time_s",), 0.009176),
     "must be in [3 dt_est"),
    ("end_time_s 19 tau1 (a 19th write, a tail that buys nothing)", lambda c: _y_edit(c, ("end_time_s",), 0.00968544 + 2e-5),
     "must be in [3 dt_est"),
    ("a Y child with its own end_time_s", lambda c: _s16(c, "B79_Y_GATE", end_time_s=0.0092),
     "end_time_s is not a Y-child key"),
    ("a Y child with its own write_interval_s", lambda c: _s16(c, "B79_Y_GATE", write_interval_s=0.0005),
     "write_interval_s is not a Y-child key"),
    ("a Y child with a wall budget above one session", lambda c: _s16(c, "B79_Y_GATE", wall_budget_h=12.0),
     "needs wall_budget_h in (0, 11] h"),
    ("the dictionary is not the pinned file", lambda c: _y_edit(c, ("y_gate", "mesh", "blockMeshDict_sha256"), "0" * 64),
     "is not the pinned file"),
    ("a stale geometry key (nx) on an unstructured mesh", lambda c: _y_edit(c, ("geometry_override", "nx"), 448),
     "have no meaning on an unstructured mesh"),
    ("the expected cell count is not the dictionary's", lambda c: _y_edit(c, ("geometry_override", "expected_cell_count"), 78913),
     "expected_cell_count 78913 != the mesh's 78912"),
    ("the step-1 watcher on a clot-free run", lambda c: _y_edit(c, ("step1_watcher",), True),
     "step1_watcher must be off"),
    ("a velocity drive instead of the pressure drive", lambda c: _y_edit(c, ("pressure_driven",), False),
     "pressure_driven must be True"),
    ("a clot on the Y mesh", lambda c: _y_edit(c, ("clot_override", "shape"), "semisphere"),
     "clot_override.shape must be 'none'"),
    ("the outlet split does not add up", lambda c: _y_edit(c, ("y_gate", "mesh", "outlet_faces", "d1_y_positive"), 89),
     "does not add up to the outlet patch"),
    ("the cells across the daughters are not 100, 88, 60", lambda c: _y_edit(c, ("y_gate", "geometry_sim", "N"), [100, 88, 59]),
     "geometry_sim.N"),
    ("d2 at sqrt(0.3815) D0 instead of the pinned 0.618 D0", lambda c: _y_edit(c, ("y_gate", "geometry_sim", "widths_m"), [5.833333333333333e-05, 5.833333333333333e-05, 0.6177 * 5.833333333333333e-05]),
     "are not D0, d1 x D0, d2 x D0"),
    ("the drive's mean velocity is not centreline / 1.5 / (S_t / S_L)", lambda c: _y_edit(c, ("y_gate", "gate5", "u_mean_sim_m_s"), 0.00125),
     "the drive's u_mean_sim_m_s 0.00125 != centreline/1.5/(S_t/S_L)"),
    ("tau1 is not D0^2 / (pi^2 nu)", lambda c: _y_edit(c, ("y_gate", "gate6", "tau1_s"), 0.0005),
     "gate6.tau1_s 0.0005 != D0^2/(pi^2 nu)"),
    # case-engineer 41b: the output guard prices a Y child from its MEASURED write (22.694452 MB per 19,728 cells); 400 writes = 9.1 GB > 8.0. The channel constant (19.5 MB / 31,360 cells x 1.274)
    # priced the same run at 6.1 GB and ACCEPTED it, so this negative can only fire on the repriced guard.
    ("the Y plug series run to 400 ms (400 writes x 22.7 MB = 9.1 GB against the 8 GB budget)", lambda c: c["series"]["s25_ys794_plug"].update({"end_time_s": 0.40005}),
     "GB returned if this child SURVIVES"),
    ("a Y81 child with a blank role text", lambda c: _s16(c, "Y81_YS794_PLUG", role="  "),
     "must be a non-empty string"),
)


def y_gate_generator_negatives(only: str | None = None) -> None:
    """Each Y-series generator refusal, seen to fire for its stated reason on a fresh copy (all of them, or the one whose label contains `only`); then the positive
    side: the pristine controls generate, and the Y child's controlDict, fvSolution and child.json carry exactly the schedule the refusals protect."""
    import copy
    ran = 0
    with tempfile.TemporaryDirectory(prefix="am2020-y-neg-") as tmp:
        root = build_case(Path(tmp))
        shutil.rmtree(root / "runs")
        controls_path = root / "constant" / "mainCaseControls.json"
        pristine = controls_path.read_text()
        for label, mutate, expected in Y_GATE_REFUSALS:
            if only is not None and only not in label:
                continue
            broken = copy.deepcopy(json.loads(pristine))
            mutate(broken)
            assert broken != json.loads(pristine), f"{label}: the mutation changed nothing"
            controls_path.write_text(json.dumps(broken, indent=1))
            done = generate_whole(root)        # S33: see s22_generator_negatives
            said = (done.stdout + done.stderr).strip().splitlines()
            last = said[-1] if said else ""
            if done.returncode == 0:
                raise AssertionError(f"the generator ACCEPTED {label}; it must refuse")
            if expected not in last:
                raise AssertionError(f"the generator refused {label} for the WRONG reason: {last}")
            print(f"generator refuses: {label:<66} -> {last[:96]}")
            shutil.rmtree(root / "runs", ignore_errors=True)
            ran += 1
        controls_path.write_text(pristine)
        done = generate_whole(root)
        assert done.returncode == 0, f"the pristine controls were refused: {(done.stdout + done.stderr)[-300:]}"
        y = root / "runs" / "B79_Y_GATE"
        cd = (y / "system" / "controlDict").read_text()
        top = cd.split("functions", 1)[0]
        assert re.findall(r"(?m)^writeControl\s+(\S+);", top) == ["runTime"] and re.findall(r"(?m)^writeInterval\s+(\S+);", top) == ["0.00050976"], top
        assert re.findall(r"(?m)^endTime\s+(\S+);", top) == ["0.009196"] and "adjustableRunTime" not in cd
        j = json.loads((y / "child.json").read_text())
        assert j["write_interval_s"] == 0.00050976 and j["end_time_s"] == 0.009196 and "write_every_n_steps" not in j and j["non_orthogonal_correctors"] == 2
        shutil.rmtree(root / "runs", ignore_errors=True)
    assert ran > 0, f"no Y-gate negative matches {only!r}"
    print(f"   {ran} Y-gate generator negatives refused; the pristine controls write runTime / tau1 / endTime 9.196e-3")


def s23_solver_would_refuse(props_text: str):
    """The constructor's R1-R4 and marker-with-kelvinVoigt FatalErrors, read off phaseClotProperties text the way
    lookupOrDefault reads it (solver-engineer report 24; phaseClotAxisymmetricFluid.C, 'S23 rev. 4.1 section 13.2
    item 4'). Returns None (accepted) or 'R1' (marker not tanDelta0), 'MK' (marker with a non-none networkViscosity),
    'R2' (none, unmarked), 'R3' (kelvinVoigt without networkViscosityTau), 'R4' (tau_v < timeScale*5e-4 or not a number),
    'TS' (S25: timeScale absent, not a number or not > 0), 'CAP' (S25 G: depositionContentCap, or phiSMax when it is
    not named, not finite or not in (0, 1))."""
    text = re.sub(r"//[^\n]*", "", props_text)

    def entry(key):
        m = re.search(rf"(?m)^\s*{key}\s+([^;\s]+)\s*;", text)
        return None if m is None else m.group(1)
    marker, nv, tau = entry("sensitivityLimit"), entry("networkViscosity") or "none", entry("networkViscosityTau")
    # S25 section 2F: timeScale has NO default and the solver FatalErrors without it wherever a physical-time
    # consumer is active; networkRupture fibreRelease is built in, so on every dictionary. The floor is
    # timeScale x 5e-4 (the solver's own comparison, formed the way the generator forms the written value).
    ts_text = entry("timeScale")
    try:
        ts = float(ts_text) if ts_text is not None else None
    except ValueError:
        ts = None
    if ts is None or not (ts > 0 and ts < float("inf")):
        return "TS"
    if marker is not None and marker != "tanDelta0":
        return "R1"
    marked = marker == "tanDelta0"
    if marked and nv != "none":
        return "MK"
    if nv == "none" and not marked:
        return "R2"
    if nv == "kelvinVoigt" and not marked:
        if tau is None:
            return "R3"
        if not (float(tau) >= ts * 5e-4):
            return "R4"
    # S25 build 1 part G (solver .C, after the S23 refusals): the acceptance cap is a packing fraction. It follows
    # phiSMax (default 0.6) unless named, and must be finite and in (0, 1). A value the solver cannot even parse is
    # refused too (by the dictionary reader, earlier): the mirror reports it as CAP.
    cap_text = entry("depositionContentCap")
    try:
        cap = float(cap_text if cap_text is not None else (entry("phiSMax") or "0.6"))
    except ValueError:
        return "CAP"
    if not (math.isfinite(cap) and 0 < cap < 1):
        return "CAP"
    return None


def s23_solver_mirror_checks() -> None:
    """(a) The mirror above is pinned to the solver's SOURCE (the floor literal, the comparison, the marker word and key,
    the default); (b) report 24's negative dictionaries, one each, and the accepted ones, run through the mirror."""
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    src = S23_SOLVER_C.read_text()
    # S25 section 2F: the floor is timeScale_*5e-4, and timeScale has no default (required on every dictionary:
    # networkRupture fibreRelease is built in), finite and > 0.
    pins = ('const scalar s23TauVFloor = timeScale_*5e-4;', '!(networkViscosityTau_ >= s23TauVFloor)',
            '!props.found("timeScale")', '!(std::isfinite(ts) && ts > 0)',
            'sensitivityLimit_ != "tanDelta0"', 'lookupOrDefault<word>("sensitivityLimit", "none")',
            'lookupOrDefault<word>("networkViscosity", "none")', '!phaseClotProperties_.found("networkViscosityTau")',
            'if (s23Marked && networkViscosity_ != "none")', 'if (networkViscosity_ == "none" && !s23Marked)')
    stale = lambda s: [pin for pin in pins if s.count(pin) != 1]
    assert not stale(src), f"the solver source no longer has exactly one of {stale(src)}: the dry-run mirror is stale"
    # the pin check can fail: each drift of the solver the mirror would not follow is seen (a scratch copy of the text)
    for what, drifted in (("the floor 4.99e-4", src.replace('s23TauVFloor = timeScale_*5e-4;', 's23TauVFloor = timeScale_*4.99e-4;')),
                          ("the floor no longer scaled", src.replace('s23TauVFloor = timeScale_*5e-4;', 's23TauVFloor = 5e-4;')),
                          ("timeScale given a default", src.replace('!props.found("timeScale")', 'false')),
                          ("timeScale allowed to be <= 0", src.replace('!(std::isfinite(ts) && ts > 0)', 'false')),
                          ("> instead of >=", src.replace('networkViscosityTau_ >= s23TauVFloor', 'networkViscosityTau_ > s23TauVFloor')),
                          ("a second marker value", src.replace('sensitivityLimit_ != "tanDelta0"', 'sensitivityLimit_ != "tanDelta1"')),
                          ("the marker allowed with kelvinVoigt", src.replace('if (s23Marked && networkViscosity_ != "none")', 'if (false)')),
                          ("the R3-required refusal removed", src.replace('if (networkViscosity_ == "none" && !s23Marked)', 'if (false)'))):
        assert drifted != src and stale(drifted), f"the pin check did not see {what}"
    gen = (CASE / "scripts" / "create_cases.py").read_text()
    assert "S23_TAU_V_FLOOR_S = 5e-4" in gen and 'S23_SENSITIVITY_VALUES = ("tanDelta0",)' in gen
    base = ("networkViscosity kelvinVoigt;\nnetworkViscosityTau 0.0015;\n")
    cases_ts1 = (
        ("accepted: kelvinVoigt 1.5e-3", base, None),
        ("accepted: kelvinVoigt exactly 5e-4", "networkViscosity kelvinVoigt;\nnetworkViscosityTau 5e-4;\n", None),
        ("accepted: kelvinVoigt exactly 0.0005", "networkViscosity kelvinVoigt;\nnetworkViscosityTau 0.0005;\n", None),
        ("accepted: none with the marker", "networkViscosity none;\nsensitivityLimit tanDelta0;\n", None),
        ("accepted: the marker with networkViscosity ABSENT (the default is none)", "sensitivityLimit tanDelta0;\n", None),
        ("R1: sensitivityLimit tanDelta1", "networkViscosity none;\nsensitivityLimit tanDelta1;\n", "R1"),
        ("R1: sensitivityLimit none (present)", "networkViscosity none;\nsensitivityLimit none;\n", "R1"),
        ("R2: the key absent", "", "R2"),
        ("R2: networkViscosity none, unmarked", "networkViscosity none;\n", "R2"),
        ("R3: kelvinVoigt only", "networkViscosity kelvinVoigt;\n", "R3"),
        ("R4: tau 4.99e-4", "networkViscosity kelvinVoigt;\nnetworkViscosityTau 4.99e-4;\n", "R4"),
        ("R4: tau 2.5e-4 (the default, written)", "networkViscosity kelvinVoigt;\nnetworkViscosityTau 2.5e-4;\n", "R4"),
        ("R4: tau NaN", "networkViscosity kelvinVoigt;\nnetworkViscosityTau nan;\n", "R4"),
        ("MK: the marker with kelvinVoigt 1.5e-3", base + "sensitivityLimit tanDelta0;\n", "MK"),
        ("MK: the marker with kelvinVoigt and a tiny tau (must not waive the floor)",
         "networkViscosity kelvinVoigt;\nnetworkViscosityTau 1e-9;\nsensitivityLimit tanDelta0;\n", "MK"),
    )
    # report 24's dictionaries all state timeScale 1.0 (the legacy value); the S25 cases follow
    cases = tuple((label, "timeScale 1.0;\n" + text, want) for label, text, want in cases_ts1) + (
        ("accepted: timeScale 8.33, tau = 8.33 x 5e-4 exactly (the floor, to the last bit)",
         f"timeScale 8.33;\nnetworkViscosity kelvinVoigt;\nnetworkViscosityTau {8.33 * 5e-4!r};\n", None),
        ("accepted: timeScale 8.33, tau = 8.33 x 1.5e-3",
         f"timeScale 8.33;\nnetworkViscosity kelvinVoigt;\nnetworkViscosityTau {8.33 * 1.5e-3!r};\n", None),
        ("R4: timeScale 8.33, tau 5e-4 (the PHYSICAL floor value, unscaled)",
         "timeScale 8.33;\nnetworkViscosity kelvinVoigt;\nnetworkViscosityTau 5e-4;\n", "R4"),
        ("R4: timeScale 8.33, tau 8.33 x 4.99e-4",
         f"timeScale 8.33;\nnetworkViscosity kelvinVoigt;\nnetworkViscosityTau {8.33 * 4.99e-4!r};\n", "R4"),
        ("TS: timeScale absent", base, "TS"),
        ("TS: timeScale 0", "timeScale 0;\n" + base, "TS"),
        ("TS: timeScale -1", "timeScale -1;\n" + base, "TS"),
        ("TS: timeScale nan", "timeScale nan;\n" + base, "TS"),
    )
    for label, text, want in cases:
        got = s23_solver_would_refuse(text)
        assert got == want, f"{label}: the mirror says {got!r}, report 24 / S25 2F says {want!r}"
    print(f"   the solver's R1-R4, TS and marker+kelvinVoigt mirror is pinned to its source ({len(cases)} dictionaries, both sides, "
          f"5e-4 and 0.0005 accepted, 4.99e-4 refused, the floor scaled by timeScale)")


# ---------------------------------------------------------------------------------------------------------------------
# S25 BUILD 1 (solver-engineer report 05; case-engineer report 08): the dry-run side of the new solver refusals, the
# gammaLow/gammaHigh scaling of design section 12 item 3, and the assessor's report-only S25 readers.
#
# There is no OpenFOAM here, so a solver refusal is shown the way s23_solver_mirror_checks shows the S23 ones: a Python
# MIRROR of the predicate, PINNED to the solver's source text (each pin occurs exactly once in the whitespace-squashed
# source), the pin check seen to FAIL when the guard is deleted from a scratch copy of the text, and the mirror run
# over dictionaries / directories on both sides of every boundary. Each section runs alone:
#   python3 -B -c "import dry_run; dry_run.s25_build1_checks('<section>')"   (sections: cap, state, dbound, gamma, assess)
# ---------------------------------------------------------------------------------------------------------------------
def _squash(text: str) -> str:
    return re.sub(r"\s+", " ", text)


def _s25_drift(src: str, pins, drifts, what: str) -> None:
    """The pins hold on `src`, and each drift (a scratch copy with ONE guard changed or deleted) breaks at least the
    pin it changed: a pin check that cannot fail would be a mirror pinned to nothing."""
    sq = _squash(src)
    stale = lambda t: [pin for pin in pins if t.count(pin) != 1]
    assert not stale(sq), f"{what}: the solver source no longer has exactly one of {stale(sq)}: the mirror is stale"
    for label, old, new in drifts:
        assert sq.count(old) == 1, f"{what}: the drift {label!r} anchors on text that is not unique: {old[:60]!r}"
        drifted = sq.replace(old, new)
        assert drifted != sq and stale(drifted), f"{what}: the pin check did not see: {label}"


def s25_state_keys(src: str) -> dict:
    """The keys of uniform/phaseClotState DERIVED from the solver (the three tables restoreRestartState checks, the
    d.set() keys storeRestartState writes and the d.lookup<>() keys it reads): nothing restated here."""
    tables = []
    for name in ("s25StateScalars", "s25StateFields", "s25StateLabels"):
        m = re.search(rf"{name}\[\]\s*=\s*\{{(.*?)\}};", src, re.S)
        assert m, f"the solver has no {name} table"
        tables.append(re.findall(r'"([^"]+)"', m.group(1)))

    def body(fn: str) -> str:
        m = re.search(rf"void Foam::solvers::phaseClotAxisymmetricFluid::{fn}\(\)\n\{{(.*?)\n\}}\n", src, re.S)
        assert m, f"no {fn} body"
        return m.group(1)
    return {"tables": [k for t in tables for k in t],
            "written": re.findall(r'\bd\.set\("([^"]+)"', body("storeRestartState")),
            "read": re.findall(r'\bd\.lookup<[^>]+>\("([^"]+)"\)', body("restoreRestartState"))}


def s25_state_would_refuse(state_text, keys):
    """restoreRestartState on the text of `<time>/uniform/phaseClotState` (None = no file). None = a cold seed or a full
    restore; else the sorted keys the all-or-none refusal names. An IOdictionary with only its FoamFile header is empty()."""
    if state_text is None:
        return None
    body = re.sub(r"FoamFile\s*\{.*?\}", "", re.sub(r"//[^\n]*", "", state_text), flags=re.S)
    present = set(re.findall(r"(?m)^([A-Za-z_]\w*)\s", body)) - {"nan", "inf"}   # list continuation lines are numbers
    if not present:
        return None
    missing = sorted(k for k in keys if k not in present)
    return missing or None


def s25_restart_dir_would_refuse(files, state_text, keys):
    """The constructor's pending-contents all-or-none (thetaPendingB xor thetaPendingP), then restoreRestartState."""
    if ("thetaPendingB" in files) != ("thetaPendingP" in files):
        return "PENDING"
    missing = s25_state_would_refuse(state_text, keys)
    return None if missing is None else "STATE:" + ",".join(missing)


def _s25_state_text(keys, drop=()):
    lines = ["FoamFile", "{", "    format ascii;", "    class dictionary;", f'    location "0.04/uniform";',
             "    object phaseClotState;", "}", ""]
    for i, k in enumerate(keys):
        if k in drop:
            continue
        lines.append(f"{k}  List<scalar> \n3\n(\n1.5\n-nan\n{i}\n)\n;" if k.startswith("s17") and "Steps" not in k
                     else f"{k}  {i + 1};")
    return "\n".join(lines) + "\n"


def _s25_cap_section(src: str) -> None:
    pins = ('phaseClotProperties_.lookupOrDefault<scalar>("phiSMax", 0.6)',
            'depositionContentCap_ ( phaseClotProperties_.lookupOrDefault<scalar> ( "depositionContentCap", phiSMax_ ) ),',
            'if ( !( std::isfinite(depositionContentCap_) && depositionContentCap_ > 0 && depositionContentCap_ < 1 ) )')
    guard = pins[2]
    drifts = (
        ("the guard deleted", guard, "if ( false )"),
        ("the upper bound allowed to reach 1", "depositionContentCap_ < 1 )", "depositionContentCap_ <= 1 )"),
        ("the lower bound allowed to reach 0", "depositionContentCap_ > 0 &&", "depositionContentCap_ >= 0 &&"),
        ("the finiteness test dropped", "std::isfinite(depositionContentCap_) &&", "true &&"),
        ("the default no longer follows phiSMax", '"depositionContentCap", phiSMax_', '"depositionContentCap", 0.5'),
        ("phiSMax's own default moved", '("phiSMax", 0.6)', '("phiSMax", 0.65)'))
    _s25_drift(src, pins, drifts, "part G")
    base = "timeScale 1.0;\nnetworkViscosity kelvinVoigt;\nnetworkViscosityTau 0.0015;\n"
    cases = (
        ("accepted: the key absent (follows phiSMax's default 0.6)", "", None),
        ("accepted: 0.6 (the shipped value)", "depositionContentCap 0.6;\n", None),
        ("accepted: 0.999999", "depositionContentCap 0.999999;\n", None),
        ("accepted: 1e-6", "depositionContentCap 1e-6;\n", None),
        ("accepted: phiSMax 0.7 alone (the cap follows it)", "phiSMax 0.7;\n", None),
        ("accepted: phiSMax 1.2 with a cap of 0.5 (this predicate judges the cap)", "phiSMax 1.2;\ndepositionContentCap 0.5;\n", None),
        ("CAP: 0", "depositionContentCap 0;\n", "CAP"),
        ("CAP: 1 (the pole of a packing fraction)", "depositionContentCap 1;\n", "CAP"),
        ("CAP: 1.0000001", "depositionContentCap 1.0000001;\n", "CAP"),
        ("CAP: -0.1", "depositionContentCap -0.1;\n", "CAP"),
        ("CAP: nan", "depositionContentCap nan;\n", "CAP"),
        ("CAP: inf", "depositionContentCap inf;\n", "CAP"),
        ("CAP: not a number", "depositionContentCap abc;\n", "CAP"),
        ("CAP: phiSMax 1.2 and the key absent (the default follows phiSMax out of range)", "phiSMax 1.2;\n", "CAP"),
        ("CAP: phiSMax 0 and the key absent", "phiSMax 0;\n", "CAP"),
    )
    for label, text, want in cases:
        got = s23_solver_would_refuse(base + text)
        assert got == want, f"{label}: the mirror says {got!r}, S25 G says {want!r}"
    # TS is the first refusal in the solver (member initialiser), so a missing timeScale wins over a bad cap
    assert s23_solver_would_refuse(base.replace("timeScale 1.0;\n", "") + "depositionContentCap 2;\n") == "TS"
    print(f"   cap: the mirror is pinned to the solver ({len(drifts)} drifts seen, {len(cases)} dictionaries, both sides of 0 and 1)")


def _s25_state_section(src: str) -> None:
    k = s25_state_keys(src)
    keys = k["tables"]
    # the restart-state schema BY NAME, read from the solver's tables: a key the solver adds or loses must be named here.
    # S26 (design 2026-10-17 rev. 2) added s26ElasticRate, the lagged elastic stability rate; a spelt count of 16 went stale on it.
    # S26.1 (design 2026-10-18 F1) added s261TransientRate, the lagged C1 transient rate (all-or-none with s26ElasticRate).
    schema = ("explicitDiffusionRate", "s26ElasticRate", "s261TransientRate", "s23ContentV0", "s23ContentResInt", "s23OutfluxInt",
              "s17OutletPhi1", "s17OutletPhi2", "s17OutletPhi3", "s17SurfPhi1", "s17SurfPhi2", "s17SurfPhi3", "s17SecondDiffSteps",
              "s18pPresentDumped", "s18pWindow0", "s18pWindow1", "s18pWindowDumped0", "s18pWindowDumped1")
    assert sorted(keys) == sorted(schema) and len(set(keys)) == len(keys), (sorted(set(keys) ^ set(schema)), keys)
    # the WRITER and the READER agree with the checked tables: a drift between them would make every restart fatal
    assert sorted(k["written"]) == sorted(keys), (sorted(set(k["written"]) ^ set(keys)))
    assert sorted(k["read"]) == sorted(keys), (sorted(set(k["read"]) ^ set(keys)))
    pins = ("if (d.empty())", "if (missing.size())", "if (hasPB != hasPP)",
            "for (const char* k : s25StateScalars)", "for (const char* k : s25StateFields)",
            "for (const char* k : s25StateLabels)")
    drifts = (
        ("the all-or-none refusal deleted", "if (missing.size())", "if (false)"),
        ("a seed taken from an EMPTY file removed", "if (d.empty())", "if (false)"),
        ("the scalars not checked", "for (const char* k : s25StateScalars)", "for (const char* k : s25StateLabels)"),
        ("the fields not checked", "for (const char* k : s25StateFields)", "for (const char* k : s25StateScalars)"),
        ("the labels not checked", "for (const char* k : s25StateLabels)", "for (const char* k : s25StateFields)"),
        ("the pending-contents refusal deleted", "if (hasPB != hasPP)", "if (false)"))
    _s25_drift(src, pins, drifts, "part C")
    # writer/reader drift is seen too: rename one written key in a scratch copy of the text
    bad = src.replace('d.set("s23ContentV0", s23ContentV0_);', 'd.set("s23ContentV1", s23ContentV0_);')
    assert bad != src and sorted(s25_state_keys(bad)["written"]) != sorted(s25_state_keys(bad)["tables"]), \
        "a renamed writer key was not seen"
    full = _s25_state_text(keys)
    assert s25_state_would_refuse(full, keys) is None
    assert s25_state_would_refuse(None, keys) is None
    assert s25_state_would_refuse(_s25_state_text(keys, drop=keys), keys) is None, "a header-only file is a cold seed"
    for key in keys:
        got = s25_state_would_refuse(_s25_state_text(keys, drop=(key,)), keys)
        assert got == [key], (key, got)
    half = _s25_state_text(keys, drop=keys[8:])
    assert s25_state_would_refuse(half, keys) == sorted(keys[8:]), "a half-written file"
    assert s25_state_would_refuse(_s25_state_text(["someOtherKey"]), keys) == sorted(keys), "an unknown schema is not empty"
    both, one_b, one_p, none_ = {"thetaPendingB", "thetaPendingP"}, {"thetaPendingB"}, {"thetaPendingP"}, set()
    assert s25_restart_dir_would_refuse(both, full, keys) is None
    assert s25_restart_dir_would_refuse(none_, None, keys) is None
    assert s25_restart_dir_would_refuse(one_b, full, keys) == "PENDING"
    assert s25_restart_dir_would_refuse(one_p, None, keys) == "PENDING"
    assert s25_restart_dir_would_refuse(both, _s25_state_text(keys, drop=("s18pWindow1",)), keys) == "STATE:s18pWindow1"
    print(f"   state: {len(keys)} keys derived from the solver (tables == written == read); {len(keys)} single-key drops, a "
          f"half file, an unknown schema, thetaPendingB xor P (both ways) refused; {len(drifts)} drifts seen; empty/absent seed")


def s25_cell_det_ra(AU, AV, Kd, Kres, r3, phiF, phiS):
    """The block bound's cell algebra (solver .C, 'S25 D'): the 2x2 [[AU+Kd, -Kd], [-(Kd+Kres), AV+Kd+Kres+r3]], its
    determinant and the projected mixture mobility rA. (det, rA) with rA None when det <= 0 (the first refusal)."""
    A, B, C, D = AU + Kd, -Kd, -(Kd + Kres), AV + Kd + Kres + r3
    det = A * D - B * C
    if not det > 0:
        return det, None
    i00, i01, i10, i11 = D / det, -B / det, -C / det, A / det
    aS = i10 * phiF + i11 * phiS
    return det, phiF * (i00 * phiF + i01 * phiS) + phiS * aS


def _s25_dbound_section(src: str, root: Path = None) -> None:
    import random
    _s25_drift(src, ("if (!(detS25 > 0))", "if (!(rAS25 > 0))"),
               (("the det guard deleted", "if (!(detS25 > 0))", "if (false)"),
                ("the rA guard deleted", "if (!(rAS25 > 0))", "if (false)"),
                ("the det guard let a zero through", "if (!(detS25 > 0))", "if (!(detS25 >= 0))"),
                ("the rA guard let a zero through", "if (!(rAS25 > 0))", "if (!(rAS25 >= 0))")), "part D")
    rnd = random.Random(2510)
    pos = neg = fired = 0
    for _ in range(20000):
        AU, AV = 10 ** rnd.uniform(-3, 6), 10 ** rnd.uniform(-3, 6)
        Kd, Kres, r3 = (rnd.choice((0.0, 10 ** rnd.uniform(-6, 8))) for _ in range(3))
        phiS = rnd.uniform(1e-9, 1.0)
        phiF = rnd.choice((0.0, 1.0 - phiS, rnd.uniform(0, 1)))
        det, rA = s25_cell_det_ra(AU, AV, Kd, Kres, r3, phiF, phiS)
        # the closed forms: det = AU*(AV+Kd+Kres+r3) + Kd*(AV+r3);  rA*det = phiF^2 D + phiF phiS (2Kd+Kres) + phiS^2 A
        D, A = AV + Kd + Kres + r3, AU + Kd
        # the direct A*D - B*C cancels: its absolute error is a few ulp of A*D, not a fraction of det
        assert det > 0 and abs(det - (AU * D + Kd * (AV + r3))) <= 8 * 2.2e-16 * A * D, (det, AU, AV, Kd, Kres, r3)
        want = (phiF ** 2 * D + phiF * phiS * (2 * Kd + Kres) + phiS ** 2 * A) / det
        assert rA is not None and rA > 0 and abs(rA - want) <= 1e-6 * want, (rA, want)
        pos += 1
    # the guard can fire: a NEGATIVE drag (what a sign-flipped k0p, nu or etaRes would make) or a non-positive diagonal
    for _ in range(20000):
        AU, AV = 10 ** rnd.uniform(-3, 6), 10 ** rnd.uniform(-3, 6)
        Kd = -10 ** rnd.uniform(-3, 8)
        det, rA = s25_cell_det_ra(AU, AV, Kd, 0.0, 0.0, 0.5, 0.5)
        neg += 1
        fired += (rA is None)
    assert fired > 0, "no negative-drag cell reached det <= 0: the guard would be unreachable and the negative vacuous"
    assert s25_cell_det_ra(-1.0, 1.0, 0.0, 0.0, 0.0, 0.5, 0.5)[1] is None, "a non-positive U diagonal must trip it"
    # A GENERATED dictionary cannot take the drag negative: nu, k0p and etaRes (the three the drag is built from) are positive
    own = root is None
    tmp = tempfile.TemporaryDirectory(prefix="am2020-s25-dbound-") if own else None
    try:
        root = Path(tmp.name) / "r" if own else root
        if own:
            root = build_case(Path(tmp.name))
        n = 0
        for props in sorted((root / "runs").glob("*/constant/phaseClotProperties")):
            text = re.sub(r"//[^\n]*", "", props.read_text())
            for key in ("nu", "k0p", "etaRes", "k0pcore"):
                m = re.search(rf"(?m)^\s*{key}\s+(?:\[[^\]]*\]\s*)?([^;\s]+)\s*;", text)
                if m is not None:
                    assert float(m.group(1)) > 0, (props.parent.parent.name, key, m.group(1))
            # S33 F4: nuPore is REQUIRED by the solver (no default) and is the drag's viscosity: present in every dictionary, positive (an absent key is not a positive one)
            m = re.search(r"(?m)^\s*nuPore\s+(?:\[[^\]]*\]\s*)?([^;\s]+)\s*;", text)
            assert m is not None and float(m.group(1)) > 0, (props.parent.parent.name, "nuPore", m and m.group(1))
            n += 1
        assert n == KEPT_CHILDREN - len(YMM_STOCK_CHILDREN), n       # the stock-solver MM_STEADY has no phaseClotProperties
    finally:
        if tmp is not None:
            tmp.cleanup()
    print(f"   dbound: {pos} positive-drag cells all have det > 0 and rA > 0 (closed forms agree to the cancellation of A*D - B*C); {fired} of {neg} "
          f"negative-drag cells reach det <= 0 (the guard fires); nu/k0p/etaRes > 0 and nuPore present and > 0 in all {n} generated dictionaries, so a "
          f"generated dictionary cannot reach it")


def _s25_generate(patches=(), time_scale=None, child="fsb_ctl_r3"):
    """Generate ONE child in a scratch copy of the case, optionally with its source patched (old -> new, each anchor
    unique) and at time_scale; returns (returncode, last line, dictionary text or None)."""
    with tempfile.TemporaryDirectory(prefix="am2020-s25-gamma-") as tmp:
        root = build_case(Path(tmp))
        shutil.rmtree(root / "runs")
        if time_scale is not None:
            cp = root / "constant" / "mainCaseControls.json"
            c = json.loads(cp.read_text())
            _s16(c, child, solver_library=None, tau_v_s=5e-4, time_scale=time_scale)
            cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        gp = root / "scripts" / "create_cases.py"
        g = gp.read_text()
        for old, new in patches:
            assert g.count(old) == 1, f"generator patch anchor is not unique: {old[:70]!r}"
            g = g.replace(old, new)
        gp.write_text(g)
        done = subprocess.run([sys.executable, "-B", str(gp), child], capture_output=True, text=True)
        lines = (done.stdout + done.stderr).strip().splitlines()
        pf = root / "runs" / child / "constant" / "phaseClotProperties"
        return done.returncode, (lines[-1] if lines else ""), (pf.read_text() if pf.is_file() else None)


def _s25_gamma_section() -> None:
    low_scaled = '"gammaLow": s25_gamma_written(growth["gammaLow_1_s"], _time_scale),'
    high_scaled = '"gammaHigh": s25_gamma_written(growth["gammaHigh_1_s"], _time_scale),'
    guard_call = 's25_gamma_refusal(props, child["child_id"], growth, _time_scale)'
    ST = 8.33
    # the positive side: written as phys/S_t, to the last bit; S_t = 1 leaves the controls value untouched
    rc, last, props = _s25_generate(time_scale=ST)
    assert rc == 0, last
    ctl = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())["growth_parameters"]
    lo, hi = ctl["gammaLow_1_s"], ctl["gammaHigh_1_s"]
    for line in (f"gammaLow {lo / ST!r};", f"gammaHigh {hi / ST!r};"):
        assert re.search(rf"(?m)^{re.escape(line)}$", props), f"{line!r} not written at time_scale {ST}"
    rc, last, props = _s25_generate()
    assert rc == 0, last
    for line in (f"gammaLow {lo!r};", f"gammaHigh {hi!r};"):
        assert re.search(rf"(?m)^{re.escape(line)}$", props), f"{line!r} not written at time_scale 1.0"
    # the refusal: a writer that leaves either unscaled (or scales only one) is refused, for ITS reason
    for label, patches, want in (
            ("gammaLow written unscaled at S_t 8.33", ((low_scaled, '"gammaLow": growth["gammaLow_1_s"],'),), "gammaLow"),
            ("gammaHigh written unscaled at S_t 8.33", ((high_scaled, '"gammaHigh": growth["gammaHigh_1_s"],'),), "gammaHigh"),
            ("gammaLow multiplied by S_t instead of divided",
             ((low_scaled, '"gammaLow": growth["gammaLow_1_s"] * _time_scale,'),), "gammaLow")):
        rc, last, _ = _s25_generate(patches=patches, time_scale=ST)
        assert rc != 0, f"the generator ACCEPTED {label}"
        assert want in last and "divided by time_scale 8.33" in last, f"{label}: refused for the wrong reason: {last}"
        print(f"generator refuses: {label:<52} -> {last[:100]}")
    # the same defect with the GUARD REMOVED is accepted: the refusal above is the guard's, not a side effect
    rc, last, props = _s25_generate(patches=((low_scaled, '"gammaLow": growth["gammaLow_1_s"],'), (guard_call, "pass")),
                                    time_scale=ST)
    assert rc == 0 and re.search(rf"(?m)^gammaLow {lo!r};$", props), (rc, last)
    # and at S_t = 1 the unscaled writer is the right one (x/1.0 == x), so it is not a refusal
    rc, last, _ = _s25_generate(patches=((low_scaled, '"gammaLow": growth["gammaLow_1_s"],'),))
    assert rc == 0, last
    print(f"   gamma: phys/S_t written exactly at S_t {ST} and unchanged at 1.0; 3 unscaled writers refused; the same writer "
          f"accepted once the guard call is removed")


S25_ASSESS_SAMPLE = (
    "PHASE_CLOT_S25_CONFIG timeScale=1 networkReleaseTime=0.00033 networkViscosityTau=0.00025 tauVFloor=0.0005 "
    "depositionContentCap=0.6 plateletTransport=deviationR1 restartState=persisted\n"
    "PHASE_CLOT_FREEPLATELET_CONFIG Deff=1e-10 Y=0.5 vP=0.5 yieldModel=independent-Y depositionContentCap=0.6\n"
    "PHASE_CLOT_S25_RESTART state=seeded\n"
    "PHASE_CLOT_S25_R1 seed=eFromW eAbsMax=0\n"
    "Time = 1e-06s\n"
    "PHASE_CLOT_DT step=1 time=1e-06 deltaT=1e-06 dtFluidCo=2e-06 dtWave=1e+300 dtKV=1e+300 dtCarrier=1.5e-06 "
    "dtNetDiff=1e-06 netDiffForm=block dtMax=1e-05 dtGrowth=1e+300 binder=netDiff threads=1 netDiffCell=17 "
    "netDiffIAS=0.25 netDiffR3As=3 netDiffW=0.5 netDiffA=0.62\n"
    "PHASE_CLOT_LAMBDA time=1e-06 step=1 G=1000 clotCells=40 lambdaClot=0.5 lambdaDom=1.5\n"
    "PHASE_CLOT_S25_R1 time=1e-06 eAbsMax=0.01 depositBooked=1e-12\n"
    "PHASE_CLOT_FREEPLATELET time=1e-06 step=1 contentOverCapCells=0 contentOverCapMax=-0.1 Y=0.5\n"
    "Time = 2e-06s\n"
    "PHASE_CLOT_DT step=2 time=2e-06 deltaT=5e-07 dtFluidCo=2e-06 dtWave=1e+300 dtKV=1e+300 dtCarrier=1.5e-06 "
    "dtNetDiff=1e+300 netDiffForm=block dtMax=1e-05 dtGrowth=1e+300 binder=writeAlign threads=1 netDiffCell=-1 "
    "netDiffIAS=0 netDiffR3As=0 netDiffW=0 netDiffA=0\n"
    "PHASE_CLOT_LAMBDA time=2e-06 step=2 G=1000 clotCells=0 lambdaClot=none lambdaDom=none\n"
    "PHASE_CLOT_S25_R1 time=2e-06 eAbsMax=0.03 depositBooked=4e-12\n"
    "PHASE_CLOT_FREEPLATELET time=2e-06 step=2 contentOverCapCells=7 contentOverCapMax=0.02 Y=0.5\n"
)


def _s25_assess_section(src: str) -> None:
    import importlib.util
    spec = importlib.util.spec_from_file_location("assess_case_s25", Path(__file__).resolve().parent / "assess_case.py")
    ac = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ac)
    # the sample's keys are the solver's: each key the reader needs is printed by the solver's Info<< (a renamed key
    # would turn every field None, which the report would show as "no data" rather than as a failure)
    sq = _squash(src)
    for needle in ('"PHASE_CLOT_DT step="', '" dtFluidCo="', '" dtWave="', '" dtKV="', '" dtCarrier="', '" dtNetDiff="',
                   '" dtMax="', '" dtGrowth="', '" netDiffForm="', '" binder="', '" threads="',
                   '"PHASE_CLOT_LAMBDA time="', '" lambdaClot="', '" lambdaDom="', '" clotCells="', '" G="',
                   '"PHASE_CLOT_S25_R1 seed="', '"PHASE_CLOT_S25_R1 time="', '" eAbsMax="', '" depositBooked="',
                   '" contentOverCapCells="', '" contentOverCapMax="', '" depositionContentCap="',
                   '"PHASE_CLOT_S25_CONFIG"', '"PHASE_CLOT_S25_RESTART state=seeded"'):
        assert sq.count(needle) >= 1, f"the solver no longer prints {needle}: the assessor's S25 reader is stale"
    r = ac.s25_report(S25_ASSESS_SAMPLE)
    assert r["config"]["timeScale"] == "1" and r["config"]["depositionContentCap"] == "0.6", r["config"]
    assert r["restart_state"] == "seeded"
    d = r["dt"]
    assert d["records"] == 2 and d["binder_counts"] == {"netDiff": 1, "writeAlign": 1}, d
    assert d["net_diff_forms"] == ["block"] and d["threads"] == [1] and d["net_diff_binds_steps"] == 1
    assert d["min"]["deltaT"] == 5e-07 and d["min"]["dtFluidCo"] == 2e-06 and d["min"]["dtNetDiff"] == 1e-06, d["min"]
    assert d["min"]["dtWave"] is None and d["min"]["dtKV"] is None and d["min"]["dtGrowth"] is None, "great is no limit"
    lam = r["lambda"]
    assert lam["records"] == 2 and lam["clot_max"] == 0.5 and lam["dom_max"] == 1.5 and lam["G_last"] == 1000.0, lam
    assert lam["clot_none_records"] == 1 and lam["dom_none_records"] == 1 and lam["clot_last"] == 0.5, lam
    r1 = r["r1"]
    assert r1["seed"] == "eFromW" and r1["seed_e_abs_max"] == 0.0 and r1["records"] == 2, r1
    assert r1["e_abs_max_max"] == 0.03 and r1["e_abs_max_last"] == 0.03 and r1["deposit_booked_last"] == 4e-12, r1
    cc = r["content_over_cap"]
    assert cc == {"records": 2, "deposition_content_cap": 0.6, "cells_max": 7.0, "records_with_cells": 1,
                  "excess_max": 0.02}, cc
    # an older binary: the same shape, with nothing in it
    old = ac.s25_report("Time = 1s\nPHASE_CLOT_FREEPLATELET time=1 step=1 Y=0.5\n")
    assert old["config"] is None and old["dt"]["records"] == 0 and old["lambda"]["records"] == 0
    assert old["r1"]["seed"] is None and old["content_over_cap"]["records"] == 0 and old["content_over_cap"]["cells_max"] is None
    # a truncated token is not a number (the _numeric_kv rule): the field is skipped, not read as a prefix
    trunc = ac.s25_report("PHASE_CLOT_S25_R1 time=1 eAbsMax=0oops depositBooked=1e-12\n")
    assert trunc["r1"]["records"] == 1 and trunc["r1"]["e_abs_max_max"] is None and trunc["r1"]["deposit_booked_last"] == 1e-12
    # REPORT-ONLY: the reader is called once and nothing else in the assessor reads its result
    asr = Path(ac.__file__).read_text()
    # S25 build 2 added the F3 gate and the paired-CPU status, which read the report: exactly three lines carry the key
    # (the report's own insertion into the child, the pair report, the gate summary) and none touches `admissible`.
    assert asr.count("s25_report(") == 2 and not any('"s25"' in ln and "admissible" in ln for ln in asr.splitlines()) \
        and len([ln for ln in asr.splitlines() if '"s25"' in ln and "def " not in ln]) == 3 and "['s25']" not in asr, \
        "something else reads the S25 report, or a gate reads it into `admissible`"
    # the old FREEPLATELET reader still accepts the line with the new keys
    recs, _conv = ac.parse_freeplatelet(
        "PHASE_CLOT_FREEPLATELET time=1 step=1 attempt=1 outer=1 phase=1 nMin=0 nMax=1 NMin=0 NMax=1 NNeg=0 NVolume=1 "
        "NChange=0 NStarVolume=1 transportResidual=0 boundaryOut=0 dBSum=0 pairMax=0 volResMax=0 volResL1=0 epsMin=1 "
        "availClamped=0 capClamped=0 contentOverCapCells=3 contentOverCapMax=0.01 Y=0.5 Deff=1e-10 convention=intrinsic\n")
    assert len(recs) == 1 and recs[0]["contentOverCapCells"] == 3.0, recs
    print("   assess: the four lines + CONFIG/RESTART parse to report-only fields (great skipped, none counted, a truncated "
          "token skipped); the solver prints every key read; an old log has the same shape; nothing else reads s25")


def s25_build1_checks(only: str | None = None) -> None:
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    src = S23_SOLVER_C.read_text()
    sections = (("cap", lambda: _s25_cap_section(src)), ("state", lambda: _s25_state_section(src)),
                ("dbound", lambda: _s25_dbound_section(src)), ("gamma", _s25_gamma_section),
                ("assess", lambda: _s25_assess_section(src)))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S25 section named {only!r}"


# ---------------------------------------------------------------------------------------------------------------------
# S25.1 A (solver-engineer 04, docket 20261013-1405-run023502-b76-s25-verification; design 2026-10-13-S25.1 rev. 2
# section A, OI-77): the constructor stores the phase weights' old time on a restart and REFUSES a restart (start time
# > 0) whose directory holds no phiSkel. Same mechanism as S25 build 1: a Python MIRROR of the refusal, PINNED to the
# whitespace-squashed solver text, each pin seen to break when its guard is deleted or loosened in a scratch copy, and
# the mirror run on both sides of the boundary. Runs alone:
#   python3 -B -c "import dry_run; dry_run.s251_checks()"
# ---------------------------------------------------------------------------------------------------------------------
def s251_restart_would_refuse(start_time: float, files) -> str | None:
    """The constructor's S25.1 A refusal: a restart (runTime.value() > 0 at construction) with no <time>/phiSkel.
    None = accepted (a cold start, with or without phiSkel; a restart that has it)."""
    return "PHISKEL" if (start_time > 0 and "phiSkel" not in files) else None


def s251_checks() -> None:
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    src = S23_SOLVER_C.read_text()
    pins = ("const bool restartS251 = runTime.value() > 0;",
            "if (restartS251 && !phiSkel_.headerOk())",
            "<< \"file (\" << phiSkel_.objectPath() << \"): the phase weights' \"",
            "if (phiSkel_.headerOk()) { phiFluid_ = 1.0 - phiSkel_; phiSkel_.oldTime(); phiFluid_.oldTime(); }",
            "if (restartS251) { Wp_.oldTime(); }",
            # S26.1 F1 primes Vs.oldTime() after the S25.1 seeds and BEFORE the restore, which stays LAST (S25 C)
            "Vs_.oldTime(); // S25 C: LAST, after every seed above, so a restored value is the one // the first step reads. restoreRestartState()")
    drifts = (
        ("the refusal deleted", "if (restartS251 && !phiSkel_.headerOk())", "if (false)"),
        ("a cold start counted as a restart", "runTime.value() > 0;", "runTime.value() >= 0;"),
        ("the file not named", "phiSkel_.objectPath()", "phiSkel_.name()"),
        ("phiFluid_ left at 1 (its assignment dropped)", "{ phiFluid_ = 1.0 - phiSkel_; phiSkel_.oldTime();",
         "{ phiSkel_.oldTime();"),
        ("the phiFluid_ old time not stored", "phiSkel_.oldTime(); phiFluid_.oldTime(); }", "phiSkel_.oldTime(); }"),
        ("the Wp_ prime taken on a cold start too", "if (restartS251) { Wp_.oldTime(); }", "{ Wp_.oldTime(); }"),
        ("the S26.1 Vs_ prime dropped (step 1 would read no change)", "Vs_.oldTime(); // S25 C: LAST", "// S25 C: LAST"))
    _s25_drift(src, pins, drifts, "S25.1 A")
    t42 = 0.0002003173603    # RT_P73's restart level (docket 20261013-1405, 01)
    cases = (
        ("accepted: a cold start, no phiSkel (every generated child's 0/)", 0.0, {"w", "U", "p"}, None),
        ("accepted: a cold start with a phiSkel file", 0.0, {"w", "U", "p", "phiSkel"}, None),
        ("accepted: a restart from an S25 write", t42, {"w", "U", "p", "phiSkel", "uniform/time"}, None),
        ("PHISKEL: a restart from a pre-S25 write (no phiSkel)", t42, {"w", "U", "p", "uniform/time"}, "PHISKEL"),
        ("PHISKEL: the smallest positive start time", 5e-324, {"w"}, "PHISKEL"),
    )
    for label, t0, files, want in cases:
        got = s251_restart_would_refuse(t0, files)
        assert got == want, f"{label}: the mirror says {got!r}, S25.1 A says {want!r}"
    print(f"   s251: the restart refusal and the old-time primes are pinned to the solver ({len(drifts)} drifts seen); "
          f"{len(cases)} directories judged: a pre-S25 restart refused (PHISKEL), cold starts and S25 restarts accepted")


# ---------------------------------------------------------------------------------------------------------------------
# S25 BUILD 2 (solver-engineer report 07; design 2026-10-10-S25 sections 2A, 3A, 5, 12): the LT keys' config refusals, the
# generator that writes them, and the assessor's F3 / dtKVTangent / paired-CPU readers. Same mechanism as build 1: a Python
# MIRROR of each solver predicate, PINNED to the whitespace-squashed solver text (each pin occurs exactly once), the pin check
# seen to FAIL when the guard is deleted or loosened in a scratch copy of the text, and the mirror run on both sides of every
# boundary. NEW here: the mirror takes `off`, a set of disabled guards, and every refusing dictionary is ALSO run with exactly
# its own guard off -- the refusal must disappear (or become a later one only if the dictionary breaks two), so each
# negative is the guard's and not a side effect of another. Each section runs alone:
#   python3 -B -c "import dry_run; dry_run.s25_build2_checks('<section>')"   (sections: ltsolver, ltgen, ltpairs, ltassess, 5agen, oi76, b76off)
# ---------------------------------------------------------------------------------------------------------------------
S25_LT_BASE = (
    "skeletonLaw valanisLandelTrilinear;\n"
    "skeletonLawCoeffs\n{\n    E1 234.0;\n    E2 5820.0;\n    D1 0.107;\n    D2 0.574;\n    kappa 0.98;\n}\n"
    "coreShell no;\nG 117.0;\nnetworkPressureCoeff 0.98;\nskeletonVolumeFraction 0.45;\n")
# the code each guard returns, in the solver's own order: law -> coeffs -> elasticCourantModulus (member initialisers, .H
# order) -> constructor body (coreShell, G, networkPressureCoeff, phi0)
S25_LT_GUARDS = ("SL", "CM", "CK", "CF", "CE", "CD", "CN", "KP", "EM", "ET", "CS", "G", "NP", "P0")


def s25_lt_solver_would_refuse(props_text: str, off=frozenset()):
    """The build-2 config FatalErrors, read off phaseClotProperties text the way lookupOrDefault / lookup read it
    (phaseClotAxisymmetricFluid.C s25SkeletonLaw / s25SkeletonLawCoeffs / s25ElasticCourantModulus and the constructor body
    after `G`/`networkPressureCoeff`). Returns None (accepted) or the first guard that fires: SL law not shipped/LT; CM
    skeletonLawCoeffs missing; CK a coefficient missing; CF a coefficient not finite; CE E1 or E2 not > 0; CD D1 >= D2; CN D1
    < 0; KP kappa not > 0 (S25b3); EM elasticCourantModulus not constant/tangent; ET tangent under shipped; CS LT + coreShell; G absent or != E1/2;
    NP networkPressureCoeff absent or != kappa; P0 phi0 >= 1. `off` disables guards by code (used to show each negative is its
    own guard's)."""
    text = re.sub(r"//[^\n]*", "", props_text)
    sub = re.search(r"(?m)^\s*skeletonLawCoeffs\s*\{([^}]*)\}", text)
    top = re.sub(r"(?m)^\s*skeletonLawCoeffs\s*\{[^}]*\}", "", text)

    def entry(key, src=None):
        m = re.search(rf"(?m)^\s*{key}\s+([^;\s]+)\s*;", top if src is None else src)
        return None if m is None else m.group(1)

    def num(tok):
        try:
            return float(tok)
        except (TypeError, ValueError):
            return float("nan")
    law = entry("skeletonLaw") or "shipped"
    if "SL" not in off and law not in ("shipped", "valanisLandelTrilinear"):
        return "SL"
    lt = law == "valanisLandelTrilinear"
    v = {}
    if lt:
        if sub is None:
            if "CM" not in off:
                return "CM"
        else:
            for k in ("E1", "E2", "D1", "D2", "kappa"):
                tok = entry(k, sub.group(1))
                if tok is None and "CK" not in off:
                    return "CK"
                v[k] = num(tok)
                if not math.isfinite(v[k]) and "CF" not in off:
                    return "CF"
            if "CE" not in off and not (v["E1"] > 0 and v["E2"] > 0):
                return "CE"
            if "CD" not in off and not (v["D1"] < v["D2"]):
                return "CD"
            if "CN" not in off and not (v["D1"] >= 0):
                return "CN"
            if "KP" not in off and not (v["kappa"] > 0):
                return "KP"
    m = entry("elasticCourantModulus") or ("tangent" if lt else "constant")
    if "EM" not in off and m not in ("constant", "tangent"):
        return "EM"
    if "ET" not in off and m == "tangent" and not lt:
        return "ET"
    if lt:
        if "CS" not in off and (entry("coreShell") or "no") in ("yes", "true", "on", "1", "y", "t"):
            return "CS"
        if "G" not in off and (entry("G") is None or not num(entry("G")) == 0.5 * v.get("E1", float("nan"))):
            return "G"
        if "NP" not in off and (entry("networkPressureCoeff") is None
                                or not num(entry("networkPressureCoeff")) == v.get("kappa", float("nan"))):
            return "NP"
        phi0 = num(entry("skeletonVolumeFraction") or "0.01")
        if "P0" not in off and not (phi0 < 1):
            return "P0"
    return None


def _s25_lt_dict(**changes) -> str:
    """S25_LT_BASE with edits: a key -> new value (None deletes it); `coeff_<K>` edits inside skeletonLawCoeffs; `raw` appends."""
    text = S25_LT_BASE
    for key, val in changes.items():
        if key == "raw":
            text += val
        elif key.startswith("coeff_"):
            k = key[6:]
            text = re.sub(rf"(?m)^    {k} [^;]*;\n", "" if val is None else f"    {k} {val};\n", text)
        elif key == "nocoeffs":
            text = re.sub(r"skeletonLawCoeffs\n\{[^}]*\}\n", "", text)
        else:
            text = re.sub(rf"(?m)^{key} [^;]*;\n", "" if val is None else f"{key} {val};\n", text)
    return text


def _s25_lt_solver_section(src: str) -> None:
    pins = (
        'if (law != "shipped" && law != "valanisLandelTrilinear")',
        'if (!props.isDict("skeletonLawCoeffs"))',
        'if (!d.found(names[k]))',
        'if (!std::isfinite(v[k]))',
        'if (!(v[0] > 0) || !(v[1] > 0))',
        'if (!(v[2] < v[3]))',
        'if (!(v[2] >= 0))',
        'if (m != "constant" && m != "tangent")',
        'if (m == "tangent" && !lt)',
        '"elasticCourantModulus", lt ? "tangent" : "constant"',
        'if (skeletonLawLT_) { if (coreShell_) {',
        '!phaseClotProperties_.found("G") || G_.value() != 0.5*skeletonLawCoeffs_.E1',
        '!phaseClotProperties_.found("networkPressureCoeff") || networkPressureCoeff_ != skeletonLawCoeffs_.kappa',
        'if (!(skeletonVolumeFraction_ < networkPole()))',
        'lookupOrDefault<scalar> ( "skeletonVolumeFraction", 0.01 )',
        'lookupOrDefault<Switch>("coreShell", false)',
        'v[k] = d.lookup<scalar>(names[k]);',
        'const char* const names[5] = {"E1", "E2", "D1", "D2", "kappa"};',
        'if (!(v[4] > 0))',
    )
    sq = _squash(src)
    # (label, anchor, replacement): one guard deleted or loosened per drift; the pin that anchors it must stop matching
    drifts = (
        ("SL: the guard deleted", pins[0], "if (false)"),
        ("SL: `shipped` no longer accepted", 'law != "shipped" && law', "law"),
        ("CM: the guard deleted", pins[1], "if (false)"),
        ("CK: the guard deleted", pins[2], "if (false)"),
        ("CF: the guard deleted", pins[3], "if (false)"),
        ("CE: the guard deleted", pins[4], "if (false)"),
        ("CE: > 0 loosened to >= 0 (E1 = 0 would pass)", "!(v[0] > 0) ||", "!(v[0] >= 0) ||"),
        ("CE: E2 not tested", "|| !(v[1] > 0)", "|| false"),
        ("CD: the guard deleted", pins[5], "if (false)"),
        ("CD: < loosened to <= (D1 = D2 would pass)", "!(v[2] < v[3])", "!(v[2] <= v[3])"),
        ("CN: the guard deleted", pins[6], "if (false)"),
        ("CN: >= tightened to > (D1 = 0 refused)", "!(v[2] >= 0)", "!(v[2] > 0)"),
        ("KP: the guard deleted", pins[18], "if (false)"),
        ("KP: > 0 loosened to >= 0 (kappa = 0 would pass)", "!(v[4] > 0)", "!(v[4] >= 0)"),
        ("EM: the guard deleted", pins[7], "if (false)"),
        ("ET: the guard deleted", pins[8], "if (false)"),
        ("ET: the default under LT no longer tangent", '"elasticCourantModulus", lt ? "tangent" : "constant"',
         '"elasticCourantModulus", "constant"'),
        ("CS: the guard deleted", pins[10], "if (skeletonLawLT_) { if (false) {"),
        ("G: the comparison deleted", "|| G_.value() != 0.5*skeletonLawCoeffs_.E1", "|| false"),
        ("G: 0.5*E1 changed", "G_.value() != 0.5*skeletonLawCoeffs_.E1", "G_.value() != 0.4*skeletonLawCoeffs_.E1"),
        ("G: absent no longer refused", '!phaseClotProperties_.found("G") ||', "false ||"),
        ("NP: the comparison deleted", "|| networkPressureCoeff_ != skeletonLawCoeffs_.kappa", "|| false"),
        ("NP: absent no longer refused", '!phaseClotProperties_.found("networkPressureCoeff") ||', "false ||"),
        ("P0: the guard deleted", pins[13], "if (false)"),
        ("P0: < loosened to <= (phi0 = 1 would pass)", "skeletonVolumeFraction_ < networkPole()", "skeletonVolumeFraction_ <= networkPole()"),
    )
    _s25_drift(src, pins, drifts, "LT config")
    # the mirror's boundaries, both sides: (label, dictionary text, the guard that must fire or None)
    cases = [
        ("accepted: the base LT dictionary (WB-human numbers, as test input)", _s25_lt_dict(), None),
        ("accepted: shipped, nothing named", "G 4.0;\nnetworkPressureCoeff 1.0;\n", None),
        ("accepted: shipped named explicitly", "skeletonLaw shipped;\n", None),
        ("accepted: shipped + elasticCourantModulus constant", "elasticCourantModulus constant;\n", None),
        ("accepted: LT + constant (the paired control)", _s25_lt_dict(raw="elasticCourantModulus constant;\n"), None),
        ("accepted: LT + tangent stated", _s25_lt_dict(raw="elasticCourantModulus tangent;\n"), None),
        ("accepted: coreShell yes under the SHIPPED law", "coreShell yes;\nG 4.0;\n", None),
        ("accepted: D1 = 0 (0 >= 0)", _s25_lt_dict(coeff_D1="0"), None),
        ("accepted: skeletonVolumeFraction 0.999999", _s25_lt_dict(skeletonVolumeFraction="0.999999"), None),
        ("accepted: G 1.17e2 (the same double as 117.0)", _s25_lt_dict(G="1.17e2"), None),
        ("accepted: E1 0.1 with G 0.05 (halving is exact)", _s25_lt_dict(coeff_E1="0.1", G="0.05"), None),
        ("accepted: skeletonVolumeFraction absent (default 0.01)", _s25_lt_dict(skeletonVolumeFraction=None), None),
        ("SL: skeletonLaw foo", "skeletonLaw foo;\n", "SL"),
        ("SL: skeletonLaw Shipped (case matters)", "skeletonLaw Shipped;\n", "SL"),
        ("SL wins over a missing coeffs block", "skeletonLaw foo;\n", "SL"),
        ("CM: LT with no skeletonLawCoeffs", _s25_lt_dict(nocoeffs=True), "CM"),
        ("CM: LT with a skeletonLawCoeffs that is an entry, not a dictionary",
         _s25_lt_dict(nocoeffs=True, raw="skeletonLawCoeffs 1.0;\n"), "CM"),
        ("CK: E1 missing", _s25_lt_dict(coeff_E1=None), "CK"),
        ("CK: E2 missing", _s25_lt_dict(coeff_E2=None), "CK"),
        ("CK: D1 missing", _s25_lt_dict(coeff_D1=None), "CK"),
        ("CK: D2 missing", _s25_lt_dict(coeff_D2=None), "CK"),
        ("CK: kappa missing", _s25_lt_dict(coeff_kappa=None), "CK"),
        ("CF: E1 nan", _s25_lt_dict(coeff_E1="nan"), "CF"),
        ("CF: E2 inf", _s25_lt_dict(coeff_E2="inf"), "CF"),
        ("CF: D2 -inf", _s25_lt_dict(coeff_D2="-inf"), "CF"),
        ("CF: kappa nan", _s25_lt_dict(coeff_kappa="nan"), "CF"),
        ("CE: E1 = 0", _s25_lt_dict(coeff_E1="0", G="0.0"), "CE"),
        ("CE: E1 < 0", _s25_lt_dict(coeff_E1="-1.0", G="-0.5"), "CE"),
        ("CE: E2 = 0", _s25_lt_dict(coeff_E2="0"), "CE"),
        ("CE: E2 < 0", _s25_lt_dict(coeff_E2="-5.0"), "CE"),
        ("CD: D1 = D2", _s25_lt_dict(coeff_D1="0.574"), "CD"),
        ("CD: D1 > D2", _s25_lt_dict(coeff_D1="0.6"), "CD"),
        ("CN: D1 < 0", _s25_lt_dict(coeff_D1="-0.1"), "CN"),
        ("KP: kappa = 0 (networkPressureCoeff equal, so NP is silent)", _s25_lt_dict(coeff_kappa="0", networkPressureCoeff="0"), "KP"),
        ("KP: kappa < 0", _s25_lt_dict(coeff_kappa="-0.98", networkPressureCoeff="-0.98"), "KP"),
        ("accepted: kappa the smallest positive double", _s25_lt_dict(coeff_kappa="5e-324", networkPressureCoeff="5e-324"), None),
        ("EM: elasticCourantModulus foo", "elasticCourantModulus foo;\n", "EM"),
        ("EM: elasticCourantModulus Tangent (case matters)", _s25_lt_dict(raw="elasticCourantModulus Tangent;\n"), "EM"),
        ("ET: tangent under the shipped law (nothing else named)", "elasticCourantModulus tangent;\n", "ET"),
        ("ET: tangent under skeletonLaw shipped named", "skeletonLaw shipped;\nelasticCourantModulus tangent;\n", "ET"),
        ("CS: LT + coreShell yes", _s25_lt_dict(coreShell="yes"), "CS"),
        ("CS: LT + coreShell true", _s25_lt_dict(coreShell="true"), "CS"),
        ("G: absent (G would default 58.6)", _s25_lt_dict(G=None), "G"),
        ("G: 118 against E1/2 = 117", _s25_lt_dict(G="118.0"), "G"),
        ("G: one ulp below E1/2", _s25_lt_dict(G=repr(math.nextafter(117.0, 0.0))), "G"),
        ("NP: absent (networkPressureCoeff would default 1.0)", _s25_lt_dict(networkPressureCoeff=None), "NP"),
        ("NP: 1.0 against kappa 0.98", _s25_lt_dict(networkPressureCoeff="1.0"), "NP"),
        ("NP: one ulp above kappa", _s25_lt_dict(networkPressureCoeff=repr(math.nextafter(0.98, 1.0))), "NP"),
        ("P0: skeletonVolumeFraction 1.0", _s25_lt_dict(skeletonVolumeFraction="1.0"), "P0"),
        ("P0: skeletonVolumeFraction 1.5", _s25_lt_dict(skeletonVolumeFraction="1.5"), "P0"),
    ]
    seen_guards = set()
    for label, text, want in cases:
        got = s25_lt_solver_would_refuse(text)
        assert got == want, f"{label}: the mirror says {got!r}, the solver text says {want!r}"
        if want is not None:
            seen_guards.add(want)
            # the refusal is THIS guard's: with it off the (single-defect) dictionary is accepted
            off = s25_lt_solver_would_refuse(text, off=frozenset({want}))
            if want in ("CM", "CK", "CF"):
                # a missing dictionary / key / non-finite value, with its guard off, is a lookup error or a NaN that the
                # NEXT guard catches (CE), never an accepted dictionary: assert only that this guard is not what fires
                assert off != want, f"{label}: with guard {want} off the mirror still says {off!r}"
            else:
                assert off is None, f"{label}: with guard {want} off the mirror still says {off!r}"
    assert seen_guards == set(S25_LT_GUARDS), sorted(set(S25_LT_GUARDS) - seen_guards)
    # order: the first refusal wins (law before coeffs; CK before CF; CE before CD; CS before G before NP before P0)
    assert s25_lt_solver_would_refuse("skeletonLaw foo;\n" + S25_LT_BASE.replace("skeletonLaw valanisLandelTrilinear;\n", "")) == "SL"
    assert s25_lt_solver_would_refuse(_s25_lt_dict(coeff_E1=None, coeff_E2="nan")) == "CK"
    assert s25_lt_solver_would_refuse(_s25_lt_dict(coeff_E1="0", coeff_D1="0.6", G="0.0")) == "CE"
    assert s25_lt_solver_would_refuse(_s25_lt_dict(coeff_D1="-0.1", coeff_kappa="0", networkPressureCoeff="0")) == "CN"
    assert s25_lt_solver_would_refuse(_s25_lt_dict(coeff_kappa="0")) == "KP"   # KP (coeffs) before NP (constructor body)
    assert s25_lt_solver_would_refuse(_s25_lt_dict(coreShell="yes", G=None, networkPressureCoeff=None)) == "CS"
    assert s25_lt_solver_would_refuse(_s25_lt_dict(G=None, networkPressureCoeff=None, skeletonVolumeFraction="2")) == "G"
    assert s25_lt_solver_would_refuse(_s25_lt_dict(networkPressureCoeff=None, skeletonVolumeFraction="2")) == "NP"
    print(f"   ltsolver: {len(cases)} dictionaries, all {len(S25_LT_GUARDS)} guards fire; with its own guard off a dictionary is accepted "
          f"(11 guards) or caught only by a later one (CM, CK, CF); {len(drifts)} drifts of the solver text seen by the pins; "
          f"first-refusal order checked")


S25_LT_OK = {"E1_pa": 234.0, "E2_pa": 5820.0, "D1": 0.107, "D2": 0.574, "kappa": 0.98}
# A throat_free_shell child that no parent pair (FSF_PARENT_PAIRS, S18P_PARENT_PAIRS, XU_PARENT) names as a child to compare, so
# a new key on it is not a "beyond its named keys" refusal. It is pinned to the S22 library in the controls and states no
# tau_v_s: the bench moves it onto the package solver (solver_library removed, tau_v_s 5e-4, the S23 floor) as _s25_generate does.
S25_LT_CHILD = "fsb_ctl_r3"
S25_LT_BASE_EDITS = {"solver_library": None, "tau_v_s": 5e-4}


class _S25Bench:
    """ONE scratch copy of the case; each trial rewrites one child's controls entry, optionally patches the generator source
    (each anchor unique), generates that child alone and returns (rc, last line, dictionary text or None)."""
    def __init__(self):
        self._tmp = tempfile.TemporaryDirectory(prefix="am2020-s25-lt-")
        self.root = build_case(Path(self._tmp.name))
        shutil.rmtree(self.root / "runs")
        self.cp = self.root / "constant" / "mainCaseControls.json"
        self.gp = self.root / "scripts" / "create_cases.py"
        self.controls0 = self.cp.read_text()
        self.gen0 = self.gp.read_text()

    def close(self):
        self._tmp.cleanup()

    def run(self, edits=None, child=S25_LT_CHILD, patches=(), top=None, series=None):
        c = json.loads(self.controls0)
        _s16(c, child, **{**S25_LT_BASE_EDITS, **(edits or {})})
        if top:
            c.update(top)
        for name, changes in (series or {}).items():
            c["series"][name].update(changes)
        self.cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        g = self.gen0
        for old, new in patches:
            assert g.count(old) == 1, f"generator patch anchor is not unique: {old[:70]!r}"
            g = g.replace(old, new)
        self.gp.write_text(g)
        if (self.root / "runs").exists():
            shutil.rmtree(self.root / "runs")
        done = subprocess.run([sys.executable, "-B", str(self.gp), child], capture_output=True, text=True)
        lines = (done.stdout + done.stderr).strip().splitlines()
        pf = self.root / "runs" / child / "constant" / "phaseClotProperties"
        return done.returncode, (lines[-1] if lines else ""), (pf.read_text() if pf.is_file() else None)


def _s25_lt_edits(**changes):
    """LT on the child: the base keys (G_pa dropped: derived), then edits; `coeff_<K>` edits a coefficient (None deletes)."""
    e = {"skeleton_law": "valanisLandelTrilinear", "skeleton_law_coeffs": dict(S25_LT_OK), "G_pa": None}
    for k, v in changes.items():
        if k.startswith("coeff_"):
            if v is None:
                e["skeleton_law_coeffs"].pop(k[6:])
            else:
                e["skeleton_law_coeffs"][k[6:]] = v
        else:
            e[k] = v
    return e


def _s25_lt_gen_section() -> None:
    bench = _S25Bench()
    try:
        call = "        s25_skeleton_law_refusal(child, spec)\n"
        # --- positive: what is written, to the last bit
        rc, last, props = bench.run(_s25_lt_edits())
        assert rc == 0, last
        mir = s25_lt_solver_would_refuse(props)
        assert mir is None, f"the generated LT dictionary is refused by the solver mirror: {mir}"
        for line in ("skeletonLaw valanisLandelTrilinear;", "elasticCourantModulus tangent;", "G 117.0;",
                     "networkPressureCoeff 0.98;", "    E1 234.0;", "    E2 5820.0;", "    D1 0.107;", "    D2 0.574;", "    kappa 0.98;"):
            assert re.search(rf"(?m)^{re.escape(line)}$", props), f"{line!r} not written"
        assert len(re.findall(r"(?m)^G ", props)) == 1 and len(re.findall(r"(?m)^networkPressureCoeff ", props)) == 1
        rc, last, props = bench.run(_s25_lt_edits(elastic_courant_modulus="constant"))
        assert rc == 0 and re.search(r"(?m)^elasticCourantModulus constant;$", props), (rc, last)
        rc, last, props = bench.run(_s25_lt_edits(G_pa=117.0, network_pressure_coeff=0.98))
        assert rc == 0 and s25_lt_solver_would_refuse(props) is None, (rc, last)   # a second copy of the same float is accepted
        # a non-trivial E1: G is exactly half, and the solver's `!=` sees the same double
        for e1 in (234.0, 0.1, 3.0e-3 + 1e-17, 7.3, 1e9 / 3):
            rc, last, props = bench.run(_s25_lt_edits(coeff_E1_pa=e1))
            assert rc == 0 and s25_lt_solver_would_refuse(props) is None, (e1, rc, last)
            assert float(re.search(r"(?m)^G (\S+);$", props).group(1)) == 0.5 * e1
        rc, last, props = bench.run({"skeleton_law": "shipped", "elastic_courant_modulus": "constant"})
        assert rc == 0 and re.search(r"(?m)^skeletonLaw shipped;$", props) and "skeletonLawCoeffs" not in props, (rc, last)
        assert s25_lt_solver_would_refuse(props) is None
        # --- negatives: the generator refuses each for ITS reason; the SAME defect with the guard call removed does not
        # produce that refusal (it is accepted, or fails some other way)
        C = lambda **k: _s25_lt_edits(**k)
        negatives = (
            ("skeleton_law misspelt", {"skeleton_law": "valanisLandel"}, "is not one of shipped, valanisLandelTrilinear"),
            ("skeleton_law_coeffs under the shipped law (key absent)", {"skeleton_law_coeffs": dict(S25_LT_OK)}, "silently inert"),
            ("skeleton_law_coeffs under skeleton_law shipped", {"skeleton_law": "shipped", "skeleton_law_coeffs": dict(S25_LT_OK)},
             "silently inert"),
            ("LT without skeleton_law_coeffs", {"skeleton_law": "valanisLandelTrilinear"}, "skeleton_law_coeffs {E1_pa"),
            ("LT with E1_pa missing", C(coeff_E1_pa=None), "must hold exactly"),
            ("LT with D2 missing", C(coeff_D2=None), "must hold exactly"),
            ("LT with an extra coefficient", C(coeff_E3_pa=1.0), "must hold exactly"),
            ("LT with E1_pa nan", C(coeff_E1_pa=float("nan")), "is not a finite number"),
            ("LT with kappa inf", C(coeff_kappa=float("inf")), "is not a finite number"),
            ("LT with D2 a string", C(coeff_D2="0.574"), "is not a finite number"),
            ("LT with E1_pa 0", C(coeff_E1_pa=0.0), "both moduli must be > 0"),
            ("LT with E2_pa negative", C(coeff_E2_pa=-1.0), "both moduli must be > 0"),
            ("LT with D1 = D2", C(coeff_D1=0.574), "D1 < D2 is required"),
            ("LT with D1 > D2", C(coeff_D1=0.6), "D1 < D2 is required"),
            ("LT with D1 < 0", C(coeff_D1=-0.1), "breaks 1 -+ D1 would invert"),
            ("LT with kappa 0", C(coeff_kappa=0.0), "kappa 0.0 must be > 0"),
            ("LT with skeleton_volume_fraction 1.0", C(skeleton_volume_fraction=1.0), "must be < 1 under"),
            ("LT with elastic_courant_modulus misspelt", C(elastic_courant_modulus="tangential"), "is not one of constant, tangent"),
            ("tangent under the shipped law", {"elastic_courant_modulus": "tangent"}, "refused under the shipped law"),
            ("tangent under skeleton_law shipped", {"skeleton_law": "shipped", "elastic_courant_modulus": "tangent"},
             "refused under the shipped law"),
            ("LT with G_pa disagreeing with E1/2", C(G_pa=118.0), "disagrees with 0.5*E1_pa"),
            ("LT with network_pressure_coeff disagreeing with kappa", C(network_pressure_coeff=1.0), "disagrees with kappa"),
            ("LT on solver_library s22", C(solver_library="s22"), "predates S25 build 2"),
            ("elastic_courant_modulus on solver_library p2prime", {"elastic_courant_modulus": "constant", "solver_library": "p2prime",
                                                                  "block_linear_solver": "umfpack"}, "predates S25 build 2"),
        )
        removed = 0
        for label, edits, want in negatives:
            rc, last, _ = bench.run(edits)
            assert rc != 0, f"the generator ACCEPTED {label}"
            assert want in last, f"{label}: refused for the wrong reason: {last}"
            rc2, last2, _ = bench.run(edits, patches=((call, "        pass\n"),))
            assert rc2 == 0 or want not in last2, f"{label}: the refusal survives the removal of the guard call: {last2}"
            removed += rc2 == 0
            print(f"generator refuses: {label:<58} -> {want!r}; guard call removed: {'ACCEPTED' if rc2 == 0 else 'fails otherwise'}")
        # LT + coreShell. The only core_shell series are throat_embolus and xu2017_fig5, whose children every parent check
        # pins to em76_G4_s18; so the SERIES is flipped instead (throat_free_shell core_shell true) and free_shell_series_refusal,
        # which would refuse that first for its own reason, is patched out in BOTH runs below.
        free_call = '        if child["series"] in FREE_SHELL_SERIES:\n            free_shell_series_refusal(child, spec)\n'
        flip = {"throat_free_shell": {"core_shell": True}}
        rc, last, _ = bench.run(_s25_lt_edits(), patches=((free_call, ""),), series=flip)
        assert rc != 0 and "with coreShell is refused" in last and "throat_free_shell" in last, (rc, last)
        rc2, last2, _ = bench.run(_s25_lt_edits(), patches=((free_call, ""), (call, "        pass\n")), series=flip)
        assert rc2 == 0 or "with coreShell is refused" not in last2, last2   # no longer this guard's refusal
        # and without the flip the same child is not refused for coreShell: the guard reads the series, not the key
        rc3, last3, _ = bench.run(_s25_lt_edits())
        assert rc3 == 0, last3
        print(f"generator refuses: LT on a core_shell series{'':<37} -> 'with coreShell is refused'; guard call removed: "
              f"{'ACCEPTED' if rc2 == 0 else 'fails otherwise: ' + last2[:70]}")
        # --- the read-back guard: a writer that disagrees with the child is refused for ITS reason; with the read-back removed it is not
        read_call = "        s25_skeleton_law_readback(props, child)\n"
        writers = (
            ("G written from the child's G_pa instead of 0.5*E1", (('"G": s25_g_pa(child),', '"G": child.get("G_pa", 4.0),'),),
             "G written as"),
            ("networkPressureCoeff left at the default 1.0", (('repr(s25_network_pressure_coeff(child)),', 'repr(1.0),'),),
             "networkPressureCoeff written as"),
            ("a coefficient written wrong (D1 the D2 value)", (('body = "".join(f"    {dk} {k[dk]!r};\\n" for _ck, dk in S25_LT_COEFFS)',
                                                                 'body = "".join(f"    {dk} {k[dk]!r};\\n" for _ck, dk in S25_LT_COEFFS).replace("D1 0.107", "D1 0.574")'),),
             "skeletonLawCoeffs D1 written as"),
            ("elasticCourantModulus written constant when the default is tangent",
             (('child.get("elastic_courant_modulus", "tangent"))\n\n\ndef s25_skeleton_law_readback',
               'child.get("elastic_courant_modulus", "constant"))\n\n\ndef s25_skeleton_law_readback'),),
             "elasticCourantModulus written as"),
        )
        for label, patches, want in writers:
            rc, last, _ = bench.run(_s25_lt_edits(), patches=patches)
            assert rc != 0 and want in last, f"{label}: {rc} {last}"
            rc2, last2, props2 = bench.run(_s25_lt_edits(), patches=patches + ((read_call, "        pass\n"),))
            assert rc2 == 0, (label, rc2, last2)
            print(f"read-back refuses: {label:<66} -> {want!r}; read-back removed: ACCEPTED (the solver mirror says "
                  f"{s25_lt_solver_would_refuse(props2)!r})")
        print(f"   ltgen: LT written to the last bit (5 E1 values), {len(negatives) + 1} config refusals each for their own reason "
              f"and {removed} accepted with the guard call removed, 4 writer defects seen by the read-back")
    finally:
        bench.close()


def _s25_lt_pairs_section() -> None:
    bench = _S25Bench()
    try:
        ok = [{"pair_id": "B76-OFF", "arms": ["D74_refI", "D75_refI"]}]
        rc, last, _ = bench.run(top={"s25_paired_comparisons": ok})
        assert rc == 0, last
        call = "    s25_pairs_refusal(controls)\n"
        for label, val, want in (
                ("not a list", {"pair_id": "x"}, "must be a list"),
                ("an entry with an extra key", [{"pair_id": "p", "arms": ["D74_refI", "D75_refI"], "bitwise": True}], "exactly pair_id and arms"),
                ("an entry missing arms", [{"pair_id": "p"}], "exactly pair_id and arms"),
                ("a repeated pair_id", ok + ok, "non-empty string, unique"),
                ("one arm", [{"pair_id": "p", "arms": ["D75_refI"]}], "at least two distinct"),
                ("a repeated arm", [{"pair_id": "p", "arms": ["D75_refI", "D75_refI"]}], "at least two distinct"),
                ("an arm that is not a child", [{"pair_id": "p", "arms": ["D75_refI", "D75_refX"]}], "not child_ids")):
            rc, last, _ = bench.run(top={"s25_paired_comparisons": val})
            assert rc != 0 and want in last, f"{label}: {rc} {last}"
            rc2, last2, _ = bench.run(top={"s25_paired_comparisons": val}, patches=((call, ""),))
            assert rc2 == 0 or want not in last2, f"{label}: the refusal survives the removal of the guard: {last2}"
            print(f"generator refuses s25_paired_comparisons: {label:<28} -> {want!r}; guard removed: {'ACCEPTED' if rc2 == 0 else 'fails otherwise'}")
        print("   ltpairs: 7 malformed pair lists refused, each by the guard (gone with it); the well-formed list accepted")
    finally:
        bench.close()


S25_B2_SAMPLE = (
    "PHASE_CLOT_S19_CONFIG momentumPressureCoupling=blockCoupled networkViscosity=kelvinVoigt blockLinearSolver=pardiso "
    "mklVersion=2024.0 mklLibrary=libmkl_rt.so mklCbwrBranch=4 mklCbwrAutoBranch=4 cpuModel=Intel(R)_Xeon(R)_CPU_@_2.20GHz "
    "cpuFlags=fpu,vme,avx2,avx512f\n"
    "PHASE_CLOT_DT step=1 time=1e-06 deltaT=5e-06 dtFluidCo=2e-06 dtWave=4.35e-06 dtKV=1e+300 dtKVTangent=3.95e-06 dtCarrier=1.5e-06 "
    "dtNetDiff=1e-06 netDiffForm=block dtMax=1e-05 dtGrowth=1e+300 binder=netDiff threads=1\n"
    "PHASE_CLOT_S25_F3 time=1e-06 cells=40 stiffNonPositive=0 rMax=1.71 rCell=17 kc=2.3 stiffGamma=1.34\n"
    "PHASE_CLOT_DT step=2 time=2e-06 deltaT=5e-06 dtFluidCo=2e-06 dtWave=4.35e-06 dtKV=1e+300 dtKVTangent=1e+300 dtCarrier=1.5e-06 "
    "dtNetDiff=1e+300 netDiffForm=block dtMax=1e-05 dtGrowth=1e+300 binder=writeAlign threads=1\n"
    "PHASE_CLOT_S25_F3 time=2e-06 cells=0 stiffNonPositive=0 rMax=none\n"
    "PHASE_CLOT_S25_F3 time=3e-06 cells=41 stiffNonPositive=0 rMax=3.5 rCell=3 kc=4.7 stiffGamma=1.34\n"
)


def _s25_lt_assess_section(src: str) -> None:
    import importlib.util
    spec = importlib.util.spec_from_file_location("assess_case_s25b2", Path(__file__).resolve().parent / "assess_case.py")
    ac = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ac)
    sq = _squash(src)
    for needle in ('" dtKVTangent="', '"PHASE_CLOT_S25_F3"', '" cells="', '" stiffNonPositive="', '" rMax="', '" rCell="',
                   '" mklCbwrBranch="', '" mklCbwrAutoBranch="', '" cpuModel="', '" cpuFlags="', 'Info<< "PHASE_CLOT_S19_CONFIG"'):
        assert sq.count(needle) >= 1, f"the solver no longer prints {needle}: the assessor's build-2 reader is stale"
    r = ac.s25_report(S25_B2_SAMPLE)
    # --- dtKVTangent: reported, great skipped, NOT one of the 7 limits
    kt = r["dt"]["dt_kv_tangent"]
    assert kt == {"records": 2, "min": 3.95e-06, "steps_delta_t_above": 1}, kt   # step 1: deltaT 5e-6 > 3.95e-6; step 2 is great
    assert "dtKVTangent" not in r["dt"]["min"] and r["dt"]["min"]["dtWave"] == 4.35e-06 and r["dt"]["binder_counts"] == {"netDiff": 1, "writeAlign": 1}
    # --- F3: the boundary of the gate, both sides
    f3 = r["f3"]
    assert f3["records"] == 3 and f3["r_max_max"] == 3.5 and f3["records_r_none"] == 1 and f3["verdict"] == "PASS", f3
    assert f3["cells_max"] == 41.0 and f3["stiff_non_positive_max"] == 0.0 and f3["population_complete"] is True and r["gates"] == {"F3": "PASS"}
    sample = lambda *rows: "".join(f"PHASE_CLOT_S25_F3 time=1e-06 cells=5 stiffNonPositive={b} rMax={m}\n" for m, b in rows)
    for rmax, bad, want in (("4", 0, "PASS"), ("4.0", 0, "PASS"), ("3.99999", 0, "PASS"), ("4.00001", 0, "FAIL"), ("14.1", 0, "FAIL"),
                            ("0", 0, "PASS"), ("nan", 0, "FAIL"), ("inf", 0, "FAIL"), ("-nan", 0, "FAIL"), ("4oops", 0, "UNASSESSABLE"),
                            ("none", 0, None)):
        got = ac.s25_report(sample((rmax, bad)))["f3"]["verdict"]
        assert got == want, f"rMax={rmax}: verdict {got!r}, expected {want!r}"
    # a FAIL anywhere fails the run (the last record may be fine), and a FAIL is not hidden by an unparseable record
    assert ac.s25_report(sample(("5.0", 0), ("1.0", 0)))["f3"]["verdict"] == "FAIL"
    assert ac.s25_report(sample(("5.0", 0), ("4oops", 0)))["f3"]["verdict"] == "FAIL"
    assert ac.s25_report(sample(("1.0", 0), ("4oops", 0)))["f3"]["verdict"] == "UNASSESSABLE"
    # the population: a cell whose stiff was not > 0 is in `cells` but cannot be in rMax, and the report says so
    assert ac.s25_report(sample(("1.0", 2)))["f3"]["population_complete"] is False
    # CE RULING (2026-10-10, 09a's hand-off, applied in 09b): stiffNonPositive > 0 is itself a FAIL, whatever rMax over the
    # survivors says, and also when no cell has a positive stiff (rMax=none)
    for rmax, bad, want in (("1.0", 2, "FAIL"), ("1.0", 1, "FAIL"), ("none", 5, "FAIL"), ("1.0", 0, "PASS"), ("none", 0, None),
                            ("4.00001", 3, "FAIL"), ("4oops", 2, "FAIL"), ("4oops", 0, "UNASSESSABLE")):
        got = ac.s25_report(sample((rmax, bad)))["f3"]["verdict"]
        assert got == want, f"rMax={rmax} stiffNonPositive={bad}: verdict {got!r}, expected {want!r}"
    # a FAIL anywhere fails the run: a clean last record does not hide an earlier cell with stiff <= 0
    assert ac.s25_report(sample(("1.0", 1), ("1.0", 0)))["f3"]["verdict"] == "FAIL"
    # a record with no stiffNonPositive token (or a truncated one) is not read as 0
    assert ac.s25_report("PHASE_CLOT_S25_F3 time=1e-06 cells=5 rMax=1.0\n")["f3"]["verdict"] == "UNASSESSABLE"
    assert ac.s25_report("PHASE_CLOT_S25_F3 time=1e-06 cells=5 stiffNonPositive=2oops rMax=1.0\n")["f3"]["verdict"] == "UNASSESSABLE"
    # the gated clause is exactly the new one: the same input with the clause removed would PASS (mutation, seen)
    _src = Path(ac.__file__).read_text()
    _clause = " or (bad and max(bad) > 0)"
    assert _src.count(_clause) == 1
    _ns = {}
    exec(compile(_src.replace(_clause, ""), "assess_case_nostiffgate", "exec"), _ns)
    assert _ns["s25_report"](sample(("1.0", 2)))["f3"]["verdict"] == "PASS", "the mutation is not seen"
    assert ac.s25_report("Time = 1s\n")["f3"]["verdict"] is None and ac.s25_report("Time = 1s\n")["f3"]["records"] == 0
    # a mutation of the gate is seen: the threshold moved to 5 would pass rMax=4.5 (the test above catches it at 4.00001)
    saved = ac.S25_F3_R_MAX
    ac.S25_F3_R_MAX = 5.0
    try:
        assert ac.s25_report(sample(("4.5", 0)))["f3"]["verdict"] == "PASS"
    finally:
        ac.S25_F3_R_MAX = saved
    assert ac.s25_report(sample(("4.5", 0)))["f3"]["verdict"] == "FAIL"
    # --- the CPU identity, parsed from PHASE_CLOT_S19_CONFIG
    assert r["cpu"] == {"mklCbwrBranch": "4", "mklCbwrAutoBranch": "4", "cpuModel": "Intel(R)_Xeon(R)_CPU_@_2.20GHz",
                        "cpuFlags": "fpu,vme,avx2,avx512f"}, r["cpu"]
    assert ac.s25_report("Time = 1s\n")["cpu"] == {k: None for k in ac.S25_CPU_KEYS}   # an old binary: the same shape, nothing in it
    # --- the paired comparison: VOID when the arms' cpuModel or flags (or the MKL branch) differ
    A = dict(r["cpu"])
    base = lambda **ch: {**A, **ch}
    cases = (
        ("same CPU, same flags, same branch", {"a": A, "b": base()}, "SAME_CPU", []),
        ("a different cpuModel", {"a": A, "b": base(cpuModel="AMD_EPYC_7B13")}, "VOID", ["cpuModel"]),
        ("the same model, one flag fewer", {"a": A, "b": base(cpuFlags="fpu,vme,avx2")}, "VOID", ["cpuFlags"]),
        ("the same model and flags, a different CBWR branch", {"a": A, "b": base(mklCbwrBranch="3")}, "VOID", ["mklCbwrBranch"]),
        ("the auto branch differs", {"a": A, "b": base(mklCbwrAutoBranch="3")}, "VOID", ["mklCbwrAutoBranch"]),
        ("a differing model AND flags", {"a": A, "b": base(cpuModel="x", cpuFlags="y")}, "VOID", ["cpuModel", "cpuFlags"]),
        ("three arms, one differs", {"a": A, "b": base(), "c": base(cpuModel="x")}, "VOID", ["cpuModel"]),
        ("an arm with no identity (an old binary)", {"a": A, "b": {k: None for k in ("mklCbwrBranch", "mklCbwrAutoBranch", "cpuModel", "cpuFlags")}},
         "UNVERIFIED", []),
        ("an arm with cpuModel none (not Linux)", {"a": A, "b": base(cpuModel="none", cpuFlags="none")}, "UNVERIFIED", []),
        ("an arm with no report at all", {"a": A, "b": None}, "UNVERIFIED", []),
        ("both arms unidentified", {"a": None, "b": None}, "UNVERIFIED", []),
        ("one identified arm differs while a third has none", {"a": A, "b": base(cpuModel="x"), "c": None}, "VOID", ["cpuModel"]),
        ("umfpack arms (the MKL keys are none, equal)", {"a": base(mklCbwrBranch="none", mklCbwrAutoBranch="none"),
                                                         "b": base(mklCbwrBranch="none", mklCbwrAutoBranch="none")}, "SAME_CPU", []),
    )
    for label, ids, want, differ in cases:
        got = ac.s25_pair_status(ids)
        assert got["status"] == want and got["differing_keys"] == differ, f"{label}: {got}"
    # mutation: a status function that ignores the flags is seen
    assert ac.s25_pair_status({"a": A, "b": base(cpuFlags="fpu")})["status"] == "VOID"
    # --- the report over children: two children, from their logs; an unknown arm is an error
    kids = {"a": {"s25": ac.s25_report(S25_B2_SAMPLE)}, "b": {"s25": ac.s25_report(S25_B2_SAMPLE.replace("avx512f", "avx512f,amx"))}}
    pr = ac.s25_pair_report(kids, {"s25_paired_comparisons": [{"pair_id": "P", "arms": ["a", "b"]}]})
    assert [p["status"] for p in pr] == ["VOID"] and pr[0]["pair_id"] == "P" and pr[0]["differing_keys"] == ["cpuFlags"], pr
    assert ac.s25_pair_report(kids, {}) == []
    # an arm that is not a child of THIS assessment (arms run one per session; an unrelated batch holds none) is reported, not an error:
    # a registered pair must not stop the assessment of a session that does not hold all of its arms (the assessor would write no result.json)
    ab = ac.s25_pair_report(kids, {"s25_paired_comparisons": [{"pair_id": "P", "arms": ["a", "zz"]}, {"pair_id": "Q", "arms": ["zz", "yy"]}]})
    assert [(p["pair_id"], p["status"], p["arms_absent"]) for p in ab] == [("P", "ARMS_NOT_IN_THIS_RUN", ["zz"]), ("Q", "ARMS_NOT_IN_THIS_RUN", ["yy", "zz"])], ab
    # ... and that is NOT a verdict on the CPU: with every arm present the status is still computed
    assert ac.s25_pair_report({"a": kids["a"], "zz": kids["b"]}, {"s25_paired_comparisons": [{"pair_id": "P", "arms": ["a", "zz"]}]})[0]["status"] == "VOID"
    # --- wiring: report-only for `admissible`; the readers of the "s25" key are the pair report and the gate summary only
    asr = Path(ac.__file__).read_text()
    readers = [ln for ln in asr.splitlines() if '"s25"' in ln and "def " not in ln]
    assert len(readers) == 3 and not any("admissible" in ln for ln in readers), readers
    assert "s25_f3_failures" in asr and "s25_paired" in asr
    print(f"   ltassess: dtKVTangent reported (great skipped, outside the 7 limits); F3 boundary checked both sides "
          f"(4.0 PASS, 4.00001 FAIL, nan/inf FAIL, truncated UNASSESSABLE, none N/A), stiffNonPositive > 0 FAILS even at rMax 1.0 or none "
          f"(clause removed: PASS, seen) and a moved threshold is seen; "
          f"CPU identity parsed; {len(cases)} pair cases (VOID on model, flags, branch)")


# B76-5a (case-engineer 09b; design rev. 2.2 section 7). The generator's 5a-only refusals and writers, seen on the bench: each negative is
# refused for ITS reason, and with its guard removed the same defect is accepted or fails otherwise; the positives are what is written.
S25_5A_CHILD = "S25_5a_tan"
S25_5A_HALF = "S25_5a_tan_half"


def _s25_5a_gen_section() -> None:
    import importlib.util
    bench = _S25Bench()
    try:
        def gen(mutate=None, child=S25_5A_CHILD, patches=()):
            c = json.loads(bench.controls0)
            if mutate:
                mutate(c)
            bench.cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
            g = bench.gen0
            for old, new in patches:
                assert g.count(old) == 1, f"generator patch anchor is not unique: {old[:70]!r}"
                g = g.replace(old, new)
            bench.gp.write_text(g)
            if (bench.root / "runs").exists():
                shutil.rmtree(bench.root / "runs")
            done = subprocess.run([sys.executable, "-B", str(bench.gp), child], capture_output=True, text=True)
            lines = (done.stdout + done.stderr).strip().splitlines()
            return done.returncode, (lines[-1] if lines else ""), bench.root / "runs" / child

        def kid(c, cid):
            return next(x for x in c["children"] if x["child_id"] == cid)

        def edit(cid=S25_5A_CHILD, **ch):
            def m(c):
                k = kid(c, cid)
                for key, v in ch.items():
                    if v is None:
                        k.pop(key, None)
                    else:
                        k[key] = v
            return m

        def clot(**ch):
            def m(c):
                c["series"]["s25_5a"]["clot_override"].update(ch)
            return m

        def drop_series(key):
            def m(c):
                c["series"]["s25_5a"].pop(key)
            return m

        def both(*ms):
            def m(c):
                for f in ms:
                    f(c)
            return m
        rd = lambda d, rel: (d / rel).read_text()
        # --- positives: what is written, in both children
        rc, last, d = gen()
        assert rc == 0, last
        props, phys = rd(d, "constant/phaseClotProperties"), rd(d, "constant/physicalProperties")
        assert re.search(r"(?m)^elasticCourant 0\.5;$", props) and re.search(r"(?m)^nu \[0 2 -1 0 0 0 0\] 6\.7636023629e-07;$", phys), (props[-300:], phys)
        assert re.search(r"(?m)^nu \[0 2 -1 0 0 0 0\] 6\.7636023629e-07;$", props) and "timeScale 8.333333333333334;" in props
        assert s25_lt_solver_would_refuse(props) is None, s25_lt_solver_would_refuse(props)   # the solver mirror accepts the 5a dictionary
        rc, last, d2 = gen(child=S25_5A_HALF)
        assert rc == 0 and re.search(r"(?m)^elasticCourant 0\.25;$", rd(d2, "constant/phaseClotProperties")), last
        # the floor's boundary, both sides: 9.2 um below the disc is accepted here, 8.8 um is refused below (3 x 3 um = 9 um)
        rc, last, _ = gen(clot(centre_y_m=2.42e-05))
        assert rc == 0, last
        # --- negatives
        refusal_call = "        s25_5a_refusal(child, spec)\n"
        floor_bot, floor_top = "elif _bot / _eps < 3.0:", "if _top / _eps < 3.0:"
        gc_guard = 'if child.get("Gc_j_m2") is not None and child["series"] not in ("cohesive_tear",) + S25_5A_SERIES + Y_GATE_SERIES:'
        gamma_guard = 'if child.get("wall_shear_rate_1_s") != _want_gamma:'
        pair_row = '    ("S25_5a_tan_half", "S25_5a_tan", {"elastic_courant"}, set()),\n'
        negatives = (
            # (label, mutate, child, want, patches that remove ONLY this guard)
            ("elastic_courant on a child outside the 5a series", edit("fsb_ctl_r3", elastic_courant=0.5, solver_library=None, tau_v_s=5e-4),
             "fsb_ctl_r3", "is read only for the series s25_5a", ((refusal_call, "        pass\n"),)),
            ("5a child without elastic_courant", edit(elastic_courant=None), S25_5A_CHILD, "must state elastic_courant",
             ((refusal_call, "        pass\n"),)),
            ("elastic_courant 0 (the wave CFL off)", edit(elastic_courant=0.0), S25_5A_CHILD, "must be a number in (0, 1]",
             ((refusal_call, "        pass\n"),)),
            ("elastic_courant 1.5", edit(elastic_courant=1.5), S25_5A_CHILD, "must be a number in (0, 1]", ((refusal_call, "        pass\n"),)),
            ("elastic_courant true", edit(elastic_courant=True), S25_5A_CHILD, "must be a number in (0, 1]", ((refusal_call, "        pass\n"),)),
            ("elastic_courant a string", edit(elastic_courant="0.5"), S25_5A_CHILD, "must be a number in (0, 1]", ((refusal_call, "        pass\n"),)),
            ("a 5a child on the shipped law", edit(skeleton_law=None, skeleton_law_coeffs=None, elastic_courant_modulus=None, G_pa=4.68),
             S25_5A_CHILD, "is the LT series", ((refusal_call, "        pass\n"),)),
            ("the 5a series without its plasma", both(drop_series("rho_kg_m3"), drop_series("nu_m2_s"), drop_series("nu_pore_m2_s")), S25_5A_CHILD,
             "must declare rho_kg_m3 and nu_m2_s", ((refusal_call, "        pass\n"),)),
            ("end_time_s not a whole number of write intervals (no frames)", edit(end_time_s=0.0021, frame_interval_s=None, frame_fields=None),
             S25_5A_CHILD, "OpenFOAM-13 would end the run without a full write", ((refusal_call, "        pass\n"),)),
            ("end_time_s not a whole number of write intervals (frames: the older guard)", edit(end_time_s=0.0021), S25_5A_CHILD,
             "the run would end without a full write", ()),
            ("Gc override outside the cohesive and 5a series", edit("fsb_ctl_r3", Gc_j_m2=0.3698, solver_library=None, tau_v_s=5e-4), "fsb_ctl_r3",
             "only the cohesive_tear series and the S25 5a series", ((gc_guard, "if False:"),)),
            ("disc bottom gap 8.8 um (< 3 epsilonC = 9 um)", clot(centre_y_m=2.38e-05), S25_5A_CHILD, "below the 3.0 floor, and rests_on_wall is not declared",
             ((floor_bot, "elif False:"),)),
            ("lumen above the disc 7.5 um", clot(centre_y_m=2.75e-05), S25_5A_CHILD, "the lumen above the disc is", ((floor_top, "if False:"),)),
            ("a wall-resting disc with a gap", clot(rests_on_wall=True), S25_5A_CHILD, "rests_on_wall is declared but the disc's bottom gap", ()),
            ("disc outside the channel", clot(centre_x_m=0.00315), S25_5A_CHILD, "outside the", ()),
            ("5a child at the venous 250 1/s", edit(wall_shear_rate_1_s=250.0, mean_velocity_m_s=250.0 * 5e-05 / 6.0), S25_5A_CHILD,
             "wall_shear_rate_1_s must be 3200.0", ((gamma_guard, "if False:"),)),
            ("the pair differing in a second key (Gc)", edit(S25_5A_HALF, Gc_j_m2=0.3699), S25_5A_HALF,
             "FSF parent check: S25_5a_tan_half differs from S25_5a_tan in Gc_j_m2", ((pair_row, ""),)),
            ("the pair not differing in elastic_courant", edit(S25_5A_HALF, elastic_courant=0.5), S25_5A_HALF,
             "does not differ from S25_5a_tan in its named key elastic_courant", ((pair_row, ""),)),
        )
        removed = 0
        for label, mutate, child, want, patches in negatives:
            rc, last, _ = gen(mutate, child)
            assert rc != 0, f"the generator ACCEPTED {label}"
            assert want in last, f"{label}: refused for the wrong reason: {last}"
            how = "no removable guard line (an inline raise)"
            if patches:
                rc2, last2, _ = gen(mutate, child, patches)
                assert rc2 == 0 or want not in last2, f"{label}: the refusal survives the removal of its guard: {last2}"
                removed += rc2 == 0
                how = "ACCEPTED" if rc2 == 0 else "fails otherwise"
            print(f"generator refuses: {label:<54} -> {want[:58]!r}; guard removed: {how}")
        # --- the writers' read-back: a defect is refused for ITS reason; with the read-back removed it is ACCEPTED and the file shows it
        rb_call = "        s25_5a_readback(case, props, child, series)\n"
        # (the physicalProperties nu defect moved with its writer to OI-76's general writer: the 'oi76' section refuses it for the 5a child as well)
        defects = (
            ("elasticCourant written 0.5 for the dt/2 child", S25_5A_HALF,
             (('add_or_replace_entry(props, "elasticCourant", repr(float(child["elastic_courant"])))',
               'add_or_replace_entry(props, "elasticCourant", repr(0.5))'),), "elasticCourant written as",
             ("constant/phaseClotProperties", r"(?m)^elasticCourant 0\.5;$")),
        )
        for label, child, patches, want, (rel, shown) in defects:
            rc, last, _ = gen(None, child, patches)
            assert rc != 0 and want in last, f"{label}: {rc} {last}"
            rc2, last2, d3 = gen(None, child, patches + ((rb_call, "        pass\n"),))
            assert rc2 == 0, (label, last2)
            assert re.search(shown, rd(d3, rel)), f"{label}: the defective file does not show it"
            print(f"read-back refuses: {label:<54} -> {want!r}; read-back removed: ACCEPTED (the file holds the defect)")
        # --- the table checker on a full generation, and its own mutations
        spec = importlib.util.spec_from_file_location("check_s25_5a_table", CASE.parents[1] / "scripts" / "check_s25_5a_table.py")
        chk = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(chk)
        with tempfile.TemporaryDirectory(prefix="am2020-s25-5a-") as tmp:
            root = build_case(Path(tmp))
            assert chk.check(root / "runs") == [], chk.check(root / "runs")
            assert chk.self_test(root / "runs") == 0
        print(f"   5agen: both 5a children written to the table (46 numeric keys, 9 words, 12 patch rows); {len(negatives)} generator refusals each for "
              f"their own reason, {removed} accepted with the guard removed; 1 writer defect seen by the read-back and accepted without it (the nu defect: section oi76); "
              f"the independent table checker passes and catches its 20 mutations")
    finally:
        bench.close()


# ---- case-engineer 09c: OI-76 (S25 section 12.8) and the B76-OFF baseline arm -------------------------------------------------------------
# Run alone: python3 -B -c "import dry_run; dry_run.s25_build2_checks('oi76')"  /  ('b76off')
def _gen_bench_section(label: str):
    """A scratch copy of the case and a `gen(mutate, child, patches)` that rewrites the controls entry, patches the generator source (each anchor
    unique), generates that child alone and returns (rc, last line, the child's run dir)."""
    bench = _S25Bench()

    def gen(mutate=None, child="xu5_g250", patches=()):
        c = json.loads(bench.controls0)
        if mutate:
            mutate(c)
        bench.cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        g = bench.gen0
        for old, new in patches:
            assert g.count(old) == 1, f"{label}: generator patch anchor is not unique: {old[:70]!r}"
            g = g.replace(old, new)
        bench.gp.write_text(g)
        if (bench.root / "runs").exists():
            shutil.rmtree(bench.root / "runs")
        done = subprocess.run([sys.executable, "-B", str(bench.gp), child], capture_output=True, text=True)
        lines = (done.stdout + done.stderr).strip().splitlines()
        return done.returncode, (lines[-1] if lines else ""), bench.root / "runs" / child
    return bench, gen


def _s25_oi76_section() -> None:
    """OI-76: the generator writes the series' declared nu into constant/physicalProperties (the momentum equation's) as well as
    phaseClotProperties (the drag's), reads both back, and touches no series that declares none. Each defect is refused for its own reason by the
    read-back and, with the read-back removed, ACCEPTED with the defective file on disk (so the read-back is what refuses it)."""
    bench, gen = _gen_bench_section("oi76")
    try:
        rd = lambda d, rel: (d / rel).read_text()
        xu_nu, xu_rho = "3.902439024390244e-06", "1025.0"
        # --- positives: Xu carries its nu in BOTH files; a series that declares no plasma keeps the template's physicalProperties bytes
        rc, last, d = gen()
        assert rc == 0, last
        assert re.search(rf"(?m)^nu \[0 2 -1 0 0 0 0\] {re.escape(xu_nu)};$", rd(d, "constant/physicalProperties")), rd(d, "constant/physicalProperties")
        assert re.search(rf"(?m)^nu \[0 2 -1 0 0 0 0\] {re.escape(xu_nu)};$", rd(d, "constant/phaseClotProperties"))
        assert re.search(rf"(?m)^rho \[1 -3 0 0 0 0 0\] {re.escape(xu_rho)};$", rd(d, "constant/phaseClotProperties"))
        tmpl = (bench.root.parent / "AM2020_straight_tube_growth_mechanics_smoke" / "template" / "constant" / "physicalProperties").read_text()
        rc, last, d2 = gen(child="P73_G4_r3_40")
        assert rc == 0, last
        assert rd(d2, "constant/physicalProperties") == tmpl, "a series that declares no nu_m2_s had its physicalProperties changed"
        # --- the read-back, with each writer defect (patches replace ONE expression)
        write = '    replace_entry(case / "constant" / "physicalProperties", "nu", repr(float(series["nu_m2_s"])))\n'
        props_nu = '"nu": series.get("nu_m2_s", fixed["nu_m2_s"]),\n'
        props_rho = '"rho": series.get("rho_kg_m3", fixed["rho_kg_m3"]),\n'
        rb = "        series_plasma_readback(case, props, child, series, fixed)\n"
        defects = (
            # (label, child, patches, the refusal's words, (file, regex of the defect the file then shows))
            ("a writer that skips physicalProperties (the OI-76 defect)", "xu5_g250", ((write, "    pass\n"),), "in physicalProperties and",
             ("constant/physicalProperties", r"(?m)^nu \[0 2 -1 0 0 0 0\] 3\.3333333333e-6;$")),
            ("a writer that rounds the physicalProperties nu", "xu5_g250",
             ((write, '    replace_entry(case / "constant" / "physicalProperties", "nu", repr(round(float(series["nu_m2_s"]), 7)))\n'),),
             "in physicalProperties and", ("constant/physicalProperties", r"(?m)^nu \[0 2 -1 0 0 0 0\] 3\.9e-06;$")),
            ("a writer that writes phaseClotProperties' nu at the main case's", "xu5_g250",
             ((props_nu, '"nu": fixed["nu_m2_s"],\n'),), "in physicalProperties and",
             ("constant/phaseClotProperties", r"(?m)^nu \[0 2 -1 0 0 0 0\] 3\.3333333333e-06;$")),
            ("a writer that writes phaseClotProperties' rho at the main case's", "xu5_g250",
             ((props_rho, '"rho": fixed["rho_kg_m3"],\n'),), "in phaseClotProperties; the series says",
             ("constant/phaseClotProperties", r"(?m)^rho \[1 -3 0 0 0 0 0\] 1050\.0;$")),
            ("the 5a series' physicalProperties nu skipped", "S25_5a_tan", ((write, "    pass\n"),), "in physicalProperties and",
             ("constant/physicalProperties", r"(?m)^nu \[0 2 -1 0 0 0 0\] 3\.3333333333e-6;$")),
        )
        for label, child, patches, want, (rel, shown) in defects:
            rc, last, _ = gen(None, child, patches)
            assert rc != 0 and want in last, f"{label}: {rc} {last}"
            rc2, last2, d3 = gen(None, child, patches + ((rb, "        pass\n"),))
            assert rc2 == 0, (label, last2)
            assert re.search(shown, rd(d3, rel)), f"{label}: the defective file does not show it"
            print(f"read-back refuses: {label:<62} -> {want!r}; read-back removed: ACCEPTED (the file holds the defect)")
        # a series that declares a nu but whose child is generated from a series with NO declaration is out of the fix's reach by design: the
        # main case's own children are read back against material_fixed, so a template drift in physicalProperties is refused too
        rc, last, _ = gen(None, "P73_G4_r3_40", ((write, "    pass\n"),))
        assert rc == 0, last   # nothing to write for this series: the skip is not a defect there
        print(f"   oi76: Xu nu {xu_nu} in both files, rho {xu_rho}; P73_G4_r3_40's physicalProperties is the template's bytes; "
              f"{len(defects)} writer defects each refused by the read-back for its own reason and accepted without it")
    finally:
        bench.close()


def _s25_b76off_section() -> None:
    """B76-OFF-A on the baseline library: the generator knows `baseline`, treats it as the S23 build that predates S25, and the pair differs in the
    binary alone."""
    bench, gen = _gen_bench_section("b76off")
    try:
        A, B = "B76_OFF_A", "B76_OFF_B"
        kid = lambda c, cid: next(x for x in c["children"] if x["child_id"] == cid)

        def edit(cid=A, **ch):
            def m(c):
                k = kid(c, cid)
                for key, v in ch.items():
                    if v is None:
                        k.pop(key, None)
                    else:
                        k[key] = v
            return m
        units = 'S25_TIME_SCALE_UNIT_LIBRARIES = ("s22", "p2prime", "baseline")'
        unread = 'S25_LT_UNREAD_LIBRARIES = ("s22", "p2prime", "baseline")'
        build = "S23_BUILD_LIBRARIES = (None, \"baseline\", \"s26\", \"s36\")"   # S26.1: s26 joined (BATCH 85's control library; BATCH 85 is retired, release cc301b39, and the generator's library table is kept)
        pair_row = '    ("B76_OFF_A", "B76_OFF_B", {"solver_library"}, set()),\n'
        pair_row_b = '    ("B76_OFF_B", "P73_G4_r3_40", set(), {"end_time_s"}),\n'
        lt = {"skeleton_law": "valanisLandelTrilinear", "skeleton_law_coeffs": {"E1_pa": 234.0, "E2_pa": 5820.0, "D1": 0.107, "D2": 0.574, "kappa": 0.98}}
        rc, last, d = gen(None, A)
        assert rc == 0, last
        env = (d / "child.env").read_text()
        assert "PHASE_CLOT_BASELINE_LIBBIN" in env and "return 97" in env and "return 98" in env and 'export LD_LIBRARY_PATH="${PHASE_CLOT_BASELINE_LIBBIN}' in env
        assert json.loads((d / "child.json").read_text())["solver_library"] == "baseline"
        negatives = (
            # (label, mutate, child, want, patches that remove ONLY this guard; the first three also drop the pair row, because the pair check
            # (B76_OFF_A differs from B76_OFF_B in solver_library ALONE) is a second guard that would refuse the same child)
            ("baseline with time_scale 8.33 (the library never reads timeScale)", edit(time_scale=8.33), A, "that library predates S25", ((units, 'S25_TIME_SCALE_UNIT_LIBRARIES = ("s22", "p2prime")'), (pair_row, ""))),
            ("baseline with the LT law (the library never reads it)", edit(G_pa=None, **lt), A, "that library predates S25 build 2", ((unread, 'S25_LT_UNREAD_LIBRARIES = ("s22", "p2prime")'), (pair_row, ""))),
            ("baseline without R3 (it IS the S23 build: R3 is required)", edit(network_viscosity=None, tau_v_s=None), A, "network_viscosity none (or absent",
             ((build, "S23_BUILD_LIBRARIES = (None, \"s26\", \"s36\")"), (pair_row, ""))),
            ("an unknown library name", edit(solver_library="baseline2"), A, "is not one of p2prime, s22, baseline", ()),
            ("the pair differing in a second key (k0p_m2)", edit(A, k0p_m2=5e-13), A, "FSF parent check: B76_OFF_A differs from B76_OFF_B in k0p_m2", ((pair_row, ""),)),
            ("the pair not differing in solver_library", edit(A, solver_library=None), A, "does not differ from B76_OFF_B in its named key solver_library", ((pair_row, ""),)),
            ("B76_OFF_B drifting from P73_G4_r3_40 in a run control", edit(B, wall_budget_h=12.0), B, "FSF parent check: B76_OFF_B differs from P73_G4_r3_40 in wall_budget_h",
             ((pair_row_b, ""), (pair_row, ""))),
            ("B76_OFF_B with the end time of its parent (no difference)", edit(B, end_time_s=0.04), B, "does not differ from P73_G4_r3_40 in its named key end_time_s", ((pair_row_b, ""), (pair_row, ""))),
        )
        removed = 0
        for label, mutate, child, want, patches in negatives:
            rc, last, _ = gen(mutate, child)
            assert rc != 0, f"the generator ACCEPTED {label}"
            assert want in last, f"{label}: refused for the wrong reason: {last}"
            how = "no removable guard line (an inline raise)"
            if patches:
                rc2, last2, _ = gen(mutate, child, patches)
                assert rc2 == 0 or want not in last2, f"{label}: the refusal survives the removal of its guard: {last2}"
                removed += rc2 == 0
                how = "ACCEPTED" if rc2 == 0 else f"fails otherwise ({last2[:90]})"
            print(f"generator refuses: {label:<66} -> {want[:52]!r}; guard removed: {how}")
        # --- the runner side, offline: the library table, the flag and the start-of-session check know `baseline`
        runner_src = (CASE / "scripts" / "run_main_case_colab.py").read_text()
        assert '"baseline": ("PHASE_CLOT_BASELINE_LIBBIN", "baseline_libbin"' in runner_src and '"--baseline-solver"' in runner_src
        print(f"   b76off: child.env for baseline (97/98/prefix); {len(negatives)} generator refusals each for its own reason, {removed} accepted with the guard removed")
    finally:
        bench.close()


def _s25_b78_section() -> None:
    """BATCH 78 (S25.1 re-check; case-engineer 06): the six children generate alone, the parent-pair rows are the guard that refuses a drift (each negative seen to be refused
    for its stated reason and, with ONLY that guard removed from a scratch generator, ACCEPTED), the RT pair is scored by an s25_rt1_pairs entry, and an 18 ms end on a 5 ms write
    interval is refused. Run alone: python3 -B -c "import dry_run; dry_run.s25_build2_checks('b78')"."""
    bench, gen = _gen_bench_section("b78")
    try:
        A, B, C1, C2, RA, RB = "B78_OFF_A", "B78_OFF_B", "B78_CTL_1", "B78_CTL_2", "B78_RT_5a_A", "B78_RT_5a_B"
        kid = lambda c, cid: next(x for x in c["children"] if x["child_id"] == cid)

        def edit(cid, **ch):
            def m(c):
                k = kid(c, cid)
                for key, v in ch.items():
                    if v is None:
                        k.pop(key, None)
                    else:
                        k[key] = v
            return m
        row_b = '    ("B78_OFF_B", "P73_G4_r3_40", set(), {"end_time_s", "write_interval_s"}),\n'
        row_a = '    ("B78_OFF_A", "B78_OFF_B", {"solver_library"}, set()),\n'
        row_c1 = '    ("B78_CTL_1", "B78_OFF_B", set(), {"end_time_s", "write_interval_s"}),\n'
        row_c2 = '    ("B78_CTL_2", "B78_CTL_1", set(), set()),\n'
        row_rb = '    ("B78_RT_5a_B", "B78_RT_5a_A", set(), {"restart_from_child", "restart_index"}),\n'
        call_rt1 = "    s25_rt1_pairs_refusal(controls)\n"
        # --- positives: every B78 child generates alone, A on the baseline pin, the others on the package build
        for cid in (A, B, C1, C2, RA, RB):
            rc, last, d = gen(None, cid)
            assert rc == 0, (cid, last)
            j = json.loads((d / "child.json").read_text())
            assert j["child_id"] == cid and (d / "child.env").exists() == (cid == A), cid
        negatives = (
            ("B78_OFF_B drifting from P73_G4_r3_40 in a run control", edit(B, wall_budget_h=12.0), B, "FSF parent check: B78_OFF_B differs from P73_G4_r3_40 in wall_budget_h", ((row_b, ""), (row_a, ""), (row_c1, ""))),
            ("B78_OFF_B with its parent's end time and write interval (no difference)", edit(B, end_time_s=0.04, write_interval_s=0.005), B,
             "does not differ from P73_G4_r3_40 in its named key end_time_s, write_interval_s", ((row_b, ""), (row_a, ""), (row_c1, ""))),
            ("B78_OFF_A differing from B78_OFF_B in a second key (k0p_m2)", edit(A, k0p_m2=5e-13), A, "FSF parent check: B78_OFF_A differs from B78_OFF_B in k0p_m2", ((row_a, ""),)),
            ("B78_CTL_2 drifting from B78_CTL_1 (k0p_m2)", edit(C2, k0p_m2=5e-13), C2, "FSF parent check: B78_CTL_2 differs from B78_CTL_1 in k0p_m2", ((row_c2, ""),)),
            ("B78_RT_5a_B restarting from BATCH 76's RT_5a_A", edit(RB, restart_from_child="RT_5a_A"), RB, "must restart from B78_RT_5a_A (restart_from_child)", ((call_rt1, ""), (row_rb, ""))),
            ("an end time that is not a whole number of write intervals (18 ms on 5 ms)", edit(B, write_interval_s=0.005), B, "is not a whole number of write intervals", ()),
        )
        removed = 0
        for label, mutate, child, want, patches in negatives:
            rc, last, _ = gen(mutate, child)
            assert rc != 0, f"the generator ACCEPTED {label}"
            assert want in last, f"{label}: refused for the wrong reason: {last}"
            how = "no removable guard line (an inline raise)"
            if patches:
                rc2, last2, _ = gen(mutate, child, patches)
                assert rc2 == 0 or want not in last2, f"{label}: the refusal survives the removal of its guard: {last2}"
                removed += rc2 == 0
                how = "ACCEPTED" if rc2 == 0 else f"fails otherwise ({last2[:90]})"
            print(f"generator refuses: {label:<72} -> {want[:52]!r}; guard removed: {how}")

        def drop_pair(c):
            c["s25_rt1_pairs"] = [e for e in c["s25_rt1_pairs"] if e["pair_id"] != "B78_RT_5a"]
        label, want = "the B78_RT_5a pair without its s25_rt1_pairs entry (nothing would score it)", "every RT-1 child is in exactly one s25_rt1_pairs entry; unscored ['B78_RT_5a_A', 'B78_RT_5a_B']"
        rc, last, _ = gen(drop_pair, RA)
        assert rc != 0 and want in last, (label, rc, last)
        rc2, last2, _ = gen(drop_pair, RA, ((call_rt1, ""),))
        assert rc2 == 0, (label, last2)
        removed += 1
        print(f"generator refuses: {label:<72} -> {want[:52]!r}; guard removed: ACCEPTED")
        print(f"   b78: the six children generate alone; {len(negatives) + 1} generator refusals each for its own reason, {removed} accepted with only their guard removed")
    finally:
        bench.close()


# ---- case-engineer 09d: B76-RT (RT-1, the restart pairs) ---------------------------------------------------------------------------------
# Run alone: python3 -B -c "import dry_run; dry_run.s25_build2_checks('rt1')"   (about a minute; the sections below are rt1gen, rt1watch, rt1allrun, rt1gates; "stab", the S25.1 odd-even gate, runs alone as s25_build2_checks("stab"))
_RT1_FIELDS = (("thetaC", "scalar"), ("thetaH", "scalar"), ("w", "scalar"), ("q", "scalar"), ("Vs", "vector"),
               ("thetaPendingB", "symmTensor"), ("thetaPendingP", "scalar"))
_RT1_COMP = {"scalar": 1, "vector": 3, "symmTensor": 6}
_RT1_CLASS = {"scalar": "volScalarField", "vector": "volVectorField", "symmTensor": "volSymmTensorField"}


def _rt1_write_field(path: Path, kind: str, rows) -> None:
    body = "\n".join(("(" + " ".join(f"{x:.17g}" for x in r) + ")") if isinstance(r, (list, tuple)) else f"{r:.17g}" for r in rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class {_RT1_CLASS[kind]};\n    object {path.name};\n}}\n\n"
                    f"dimensions [0 0 0 0 0 0 0];\n\ninternalField nonuniform List<{kind}> \n{len(rows)}\n(\n{body}\n)\n;\n\nboundaryField\n{{\n}}\n\n"
                    "// ************************************************************************* //\n")


def _rt1_state(step: int, n: int = 30, seed: int = 7) -> dict:
    """Deterministic per-step fields: theta = thetaC + thetaH moves by 1e-4..1e-3 per step, Vs by a percent, the rest is smooth."""
    import random
    rng = random.Random(seed)
    base = {name: [[rng.uniform(0.1, 1.0) for _ in range(_RT1_COMP[kind])] for _ in range(n)] for name, kind in _RT1_FIELDS}
    rate = [rng.uniform(1e-4, 1e-3) for _ in range(n)]
    out = {}
    for name, kind in _RT1_FIELDS:
        rows = []
        for i in range(n):
            v = list(base[name][i])
            if name == "thetaC":
                v = [v[0] * 0.4 + step * rate[i]]
            elif name == "Vs":
                v = [x * (1.0 + 0.01 * step) for x in v]
            elif name in ("thetaPendingB", "thetaPendingP"):
                v = [x * 1e-3 * (1 + 0.001 * step) for x in v]
            rows.append(v if kind != "scalar" else v[0])
        out[name] = (kind, rows)
    return out


def _rt1_write_uniform(path: Path, value: float) -> None:
    """A scalar field the way the solver writes one whose cells are all equal: `internalField uniform v;` (thetaH before any deposit)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class volScalarField;\n    object {path.name};\n}}\n\n"
                    f"dimensions [0 0 0 0 0 0 0];\n\ninternalField uniform {value:.17g};\n\nboundaryField\n{{\n}}\n\n"
                    "// ************************************************************************* //\n")


def _rt1_dirs(root: Path, *, n0: int = 42, mutate=None, dt_text: str = "4.7619047619047618e-06", n: int = 30,
              fields=tuple(f for f, _ in _RT1_FIELDS), state_a: str = "seeded", state_b: str = "restored", vs_zero: bool = False,
              void_den: bool = False, write_precision: int | None = 17, theta_h_uniform: bool = False) -> tuple:
    """runs/A: full writes at steps n0-4 .. n0+5 and a log; runs/B: full writes at n0 .. n0+5 and a log. A perfect restart: B's values ARE A's."""
    a, b = root / "A", root / "B"
    s_end = n0 + 5
    for case, steps in ((a, range(n0 - 4, s_end + 1)), (b, range(n0, s_end + 1))):
        for k in steps:
            st = _rt1_state(k, n)
            if vs_zero:
                st["Vs"] = ("vector", [[0.0, 0.0, 0.0] for _ in range(n)])
            if void_den and k >= n0:
                st["thetaC"] = ("scalar", [r + 1e-12 * (k - n0) for r in _rt1_state(n0, n)["thetaC"][1]])    # theta moves by 1e-12 per step
            d = case / f"0.{k:04d}"
            for f in fields:
                if f == "thetaH" and theta_h_uniform:
                    _rt1_write_uniform(d / f, 0.0)      # as the solver writes thetaH before a platelet has deposited
                else:
                    _rt1_write_field(d / f, *st[f])
            (d / "uniform").mkdir(exist_ok=True)
            (d / "uniform" / "time").write_text(f"FoamFile\n{{\n    format ascii;\n}}\nvalue 0.{k:04d};\nname \"0.{k:04d}\";\nindex {k};\ndeltaT 4.7619047619047618e-06;\n")
            (d / "uniform" / "phaseClotState").write_text("FoamFile\n{\n    format ascii;\n}\nexplicitDiffusionRate 0;\n")
    if write_precision is not None:
        for case in (a, b):
            (case / "system").mkdir(exist_ok=True)
            (case / "system" / "controlDict").write_text(f"FoamFile\n{{\n    format ascii;\n}}\nwriteFormat ascii;\nwritePrecision {write_precision};\ntimePrecision 10;\n")
    for case, first, state in ((a, 1, state_a), (b, n0 + 1, state_b)):
        last = s_end
        lines = [f"PHASE_CLOT_S25_RESTART state={state}"]
        for k in range(first, last + 1):
            lines.append(f"PHASE_CLOT_DT step={k} time=0.{k:04d} deltaT={dt_text} dtFluidCo=1 dtWave=1")
        (case / "log.phaseClotAxisymmetricFluid").write_text("\n".join(lines) + "\n")
    if mutate:
        mutate(a, b)
    return a, b


def _rt1_rewrite(d: Path, field: str, fn) -> None:
    kind = dict(_RT1_FIELDS)[field]
    n = int(re.search(r"List<\w+>\s*\n(\d+)\n", (d / field).read_text()).group(1))
    rows = []
    for ln in (d / field).read_text().split("(\n", 1)[1].split("\n)\n;", 1)[0].splitlines():
        nums = [float(x) for x in re.findall(r"[-+0-9.eE]+", ln)]
        rows.append(nums if kind != "scalar" else nums[0])
    assert len(rows) == n
    _rt1_write_field(d / field, kind, fn(rows))


def _rt1_entry(**kw) -> dict:
    e = {"pair_id": "RT_test", "a": "A", "b": "B", "n0": 42, "required_fields": [], "needs_vs_nonzero": False}
    e.update(kw)
    return e


def _s25_rt1_gates_section() -> None:
    """RT-1a/b/c, each seen to FAIL on a synthetic restart (A and B written to disk the way the solver writes them), then each guard removed from a
    scratch copy of the assessor and its negative seen to PASS."""
    import importlib.util
    path = Path(__file__).resolve().parent / "assess_case.py"
    src = path.read_text()

    def load(text: str, tag: str):
        with tempfile.TemporaryDirectory(prefix="am2020-rt1-mod-") as t:
            p = Path(t) / f"assess_case_{tag}.py"
            p.write_text(text)
            spec = importlib.util.spec_from_file_location(f"assess_case_rt1_{tag}", p)
            mod = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = mod
            spec.loader.exec_module(mod)
            return mod
    ac = load(src, "real")

    def verdict(mod, entry=None, **kw):
        with tempfile.TemporaryDirectory(prefix="am2020-rt1-") as t:
            a, b = _rt1_dirs(Path(t), **{k: v for k, v in kw.items() if k != "entry"})
            return mod.rt1_pair(a, b, entry or kw.get("entry") or _rt1_entry())

    def gates(r):
        return {k: v["status"] for k, v in r["gates"].items()}
    # ---- the positive: a perfect restart passes all three gates, m is exactly 0, 5 steps compared
    r = verdict(ac)
    assert r["status"] == "PASS" and gates(r) == {"RT-1a": "PASS", "RT-1b": "PASS", "RT-1c": "PASS"}, r
    assert r["gates"]["RT-1a"]["m"] == 0.0 and r["gates"]["RT-1a"]["denominator"] > 1e-4, r["gates"]["RT-1a"]
    assert r["gates"]["RT-1c"]["fields"] == 7 and r["gates"]["RT-1b"]["digits_printed"] == 17, r["gates"]
    entry5a = _rt1_entry(required_fields=["thetaPendingB", "thetaPendingP"], needs_vs_nonzero=True)
    assert verdict(ac, entry=entry5a)["status"] == "PASS"
    r5 = verdict(ac, entry=entry5a)
    assert r5["vs_max_abs_at_n0"] > 0 and r5["pending_persistence_exercised"] is True and r["pending_max_abs_at_n0"]["thetaPendingP"] > 0
    shown = ["a perfect restart (5a entry, required thetaPendingB/P, Vs != 0): PASS 1a 1b 1c, m = 0; pending contents nonzero at N0 -> persistence exercised"]
    def zero_pending(a, b):
        for d in (a, b):
            for k in range(30, 50):
                for f in ("thetaPendingB", "thetaPendingP"):
                    if (d / f"0.{k:04d}" / f).is_file():
                        _rt1_rewrite(d / f"0.{k:04d}", f, lambda rows: [([0.0] * len(x) if isinstance(x, list) else 0.0) for x in rows])
    rz = verdict(ac, entry=entry5a, mutate=zero_pending)
    assert rz["status"] == "PASS" and rz["pending_persistence_exercised"] is False, rz
    shown.append("pending contents all 0 at N0: PASS but pending_persistence_exercised false (reported, not gated)")

    def neg(label, want_status, want_gate=None, want_gate_status=None, text=None, entry=None, **kw):
        r = verdict(ac, entry=entry, **kw)
        assert r["status"] == want_status, f"{label}: status {r['status']} (wanted {want_status}): {json.dumps(r)[:600]}"
        if want_gate:
            assert r["gates"][want_gate]["status"] == want_gate_status, f"{label}: {want_gate} is {r['gates'][want_gate]}"
        if text:
            blob = json.dumps(r)
            assert text in blob, f"{label}: {text!r} not in the report: {blob[:600]}"
        shown.append(f"{label}: {want_status}" + (f" ({want_gate} {want_gate_status})" if want_gate else ""))
        return r
    # ---- RT-1a
    def zero_carrier(a, b):          # B's step N0+1 theta did not move from N0 (the carrier-0 failure, m = 1)
        for f in ("thetaC",):
            src_rows = _rt1_state(42)[f][1]
            _rt1_rewrite(b / "0.0043", f, lambda rows: src_rows)
    r = neg("a restart whose first step does not move theta (m = 1)", "FAIL", "RT-1a", "FAIL", text="RT-1a", mutate=zero_carrier)
    assert 0.99 < r["gates"]["RT-1a"]["m"] < 1.01, r["gates"]["RT-1a"]

    def off_by(frac):                # B's theta at N0+1 off by frac x the step change, in one cell
        def m(a, b):
            t1 = _rt1_state(43)["thetaC"][1]
            t0 = _rt1_state(42)["thetaC"][1]
            den = max(abs(y - x) for x, y in zip(t0, t1))
            _rt1_rewrite(b / "0.0043", "thetaC", lambda rows: [rows[0] + frac * den] + rows[1:])
        return m
    r = neg("m = 0.99e-4 (B76's gate passed it; S25.1 passes only exactly 0)", "FAIL", "RT-1a", "FAIL", mutate=off_by(0.99e-4))
    assert 0.98e-4 < r["gates"]["RT-1a"]["m"] < 1.0e-4
    import math as _m

    def one_ulp(a, b):               # B's theta at N0+1 is ONE ulp off in one cell
        _rt1_rewrite(b / "0.0043", "thetaC", lambda rows: [_m.nextafter(rows[0], 2.0)] + rows[1:])
    r = neg("RT-1a: B's theta one ulp off in one cell", "FAIL", "RT-1a", "FAIL", mutate=one_ulp)
    assert r["gates"]["RT-1a"]["numerator_thetaC"] > 0.0 and r["gates"]["RT-1a"]["m"] < 1e-12, r["gates"]["RT-1a"]
    r = neg("m = 1.01e-4", "FAIL", "RT-1a", "FAIL", mutate=off_by(1.01e-4))
    assert 1.0e-4 < r["gates"]["RT-1a"]["m"] < 1.02e-4
    r = neg("the denominator is 1e-12 (< 1e-8): the test cannot discriminate", "VOID", "RT-1a", "VOID", text="cannot discriminate", void_den=True)
    assert r["gates"]["RT-1a"]["denominator"] < 1e-8
    # ---- RT-1b
    def dt_off(rel):
        def m(a, b):
            lg = b / "log.phaseClotAxisymmetricFluid"
            bad = f"{4.7619047619047618e-06 * (1 + rel):.17g}"
            lg.write_text(lg.read_text().replace("step=45 time=0.0045 deltaT=4.7619047619047618e-06", f"step=45 time=0.0045 deltaT={bad}"))
        return m
    r = neg("dt of step 45 off by 1e-10 relative", "FAIL", "RT-1b", "FAIL", mutate=dt_off(1e-10))
    assert r["gates"]["RT-1b"]["worst_step"] == 45 and 0.9e-10 < r["gates"]["RT-1b"]["worst_rel"] < 1.1e-10
    r = neg("dt of step 45 off by 1e-13 relative (B76's gate passed it)", "FAIL", "RT-1b", "FAIL", mutate=dt_off(1e-13))
    assert r["gates"]["RT-1b"]["worst_step"] == 45 and r["gates"]["RT-1b"]["worst_rel"] > 0.0
    neg("the logs print 12 digits: an exact equality is not resolvable", "VOID", "RT-1b", "VOID", text="below its resolution", dt_text="4.76190476190e-06")

    def drop_dt(a, b):
        lg = b / "log.phaseClotAxisymmetricFluid"
        lg.write_text("\n".join(x for x in lg.read_text().splitlines() if "step=44 " not in x) + "\n")
    neg("B's log lacks the step-44 record", "VOID", "RT-1b", "VOID", text="no PHASE_CLOT_DT record", mutate=drop_dt)
    # ---- RT-1c
    neg("B drops thetaPendingP at N0+5", "FAIL", "RT-1c", "FAIL", text="thetaPendingP: dropped", mutate=lambda a, b: (b / "0.0047" / "thetaPendingP").unlink())
    neg("B drops a field A has (q)", "FAIL", "RT-1c", "FAIL", text="q: dropped", mutate=lambda a, b: (b / "0.0047" / "q").unlink())

    def field_off(field, frac, cell=3):
        def m(a, b):
            _rt1_rewrite(b / "0.0047", field, lambda rows: [(r * (1 + frac) if i == cell else r) for i, r in enumerate(rows)])
        return m
    r = neg("thetaH off by 1e-6 relative at N0+5", "FAIL", "RT-1c", "FAIL", text="thetaH", mutate=field_off("thetaH", 1e-6))
    neg("thetaH off by 1e-9 relative (B76's gate passed it)", "FAIL", "RT-1c", "FAIL", text="thetaH", mutate=field_off("thetaH", 1e-9))

    def w_one_ulp(a, b):
        _rt1_rewrite(b / "0.0047", "w", lambda rows: [rows[0]] + [_m.nextafter(rows[1], 2.0)] + rows[2:])
    r = neg("RT-1c: w one ulp off in one cell at N0+5", "FAIL", "RT-1c", "FAIL", text="w: max|B-A|", mutate=w_one_ulp)
    neg("w off by 1e-7 relative", "FAIL", "RT-1c", "FAIL", text="w:", mutate=field_off("w", 1e-7))
    neg("a required field is absent from BOTH (thetaPendingB)", "FAIL", "RT-1c", "FAIL", text="required field thetaPendingB is absent",
        entry=entry5a, fields=("thetaC", "thetaH", "w", "q", "Vs", "thetaPendingP"))
    neg("the same fields absent from both, field not required (the P73 pair)", "PASS", "RT-1c", "PASS",
        fields=("thetaC", "thetaH", "w", "q", "Vs", "thetaPendingP"))
    neg("a NaN in B's field", "FAIL", "RT-1c", "FAIL", text="not finite",
        mutate=lambda a, b: _rt1_rewrite(b / "0.0047", "q", lambda rows: [float("nan")] + rows[1:]))
    neg("B's field has another size", "FAIL", "RT-1c", "FAIL", text="not the same kind and size",
        mutate=lambda a, b: _rt1_rewrite(b / "0.0047", "q", lambda rows: rows[:-1]))

    def zero_vs_b(a, b):             # A's field is exactly 0 and B's is 1e-20: rel = inf, not 0/0
        _rt1_rewrite(a / "0.0047", "thetaH", lambda rows: [0.0] * len(rows))
        _rt1_rewrite(b / "0.0047", "thetaH", lambda rows: [0.0] * (len(rows) - 1) + [1e-20])
    neg("a field that is 0 in A and 1e-20 in B", "FAIL", "RT-1c", "FAIL", text="thetaH", mutate=zero_vs_b)
    # ---- preconditions
    neg("the 5a pair with Vs = 0 at N0 (the skeleton has not moved)", "VOID", None, None, text="skeleton has not moved", entry=entry5a, vs_zero=True)
    neg("a P73-type pair with Vs = 0 is not void for it", "PASS", entry=_rt1_entry(needs_vs_nonzero=False), vs_zero=True)
    neg("A says state=restored (not a cold start)", "VOID", text="not a cold start", state_a="restored")
    neg("B says state=seeded (the restart did not restore)", "FAIL", text="did not read uniform/phaseClotState", state_b="seeded")
    neg("A's step-N0 directory purged (a late stop)", "VOID", text="purged", mutate=lambda a, b: shutil.rmtree(a / "0.0042"))
    neg("B's log missing", "VOID", mutate=lambda a, b: (b / "log.phaseClotAxisymmetricFluid").unlink())
    # ---- S25.1 C(a): a uniform-written field is broadcast, never a parse defect
    r = neg("thetaH written `uniform` in every directory (the solver's early form): RT-1a is judged, not VOID", "PASS", "RT-1a", "PASS", theta_h_uniform=True)
    assert r["gates"]["RT-1a"]["m"] == 0.0 and r["gates"]["RT-1a"]["denominator"] > 1e-4 and r["gates"]["RT-1c"]["status"] == "PASS", r["gates"]

    def uniform_differs(a, b):       # B's thetaH at N0+1 is uniform 1e-3, A's uniform 0: the broadcast must SEE it
        _rt1_write_uniform(b / "0.0043" / "thetaH", 1e-3)
    r = neg("thetaH uniform 0 in A and uniform 1e-3 in B at N0+1: broadcast sees it", "FAIL", "RT-1a", "FAIL", theta_h_uniform=True, mutate=uniform_differs)
    assert r["gates"]["RT-1a"]["numerator"] > 0.0, r["gates"]["RT-1a"]
    neg("thetaH uniform in A and nonuniform in B at N0+5: RT-1c names the kind", "FAIL", "RT-1c", "FAIL", text="not the same kind and size",
        theta_h_uniform=True, mutate=lambda a, b: _rt1_write_field(b / "0.0047" / "thetaH", "scalar", [0.0] * 30))
    # ---- S25.1 D3: the bitwise claim needs a file written at 17 digits
    neg("controlDict writePrecision 6: a bitwise comparison is below the resolution of the files", "VOID", text="writePrecision", write_precision=6)
    neg("no controlDict: the precision cannot be read", "VOID", text="writePrecision", write_precision=None)
    # ---- the registry: a pair whose arms are not in the assessed run is not an error
    rep = ac.s25_rt1_report(Path("/nonexistent"), {"x": {}}, {"s25_rt1_pairs": [_rt1_entry(pair_id="p")]})
    assert rep == [{"pair_id": "p", "status": "ARMS_NOT_IN_THIS_RUN", "arms_absent": ["A", "B"]}], rep
    shown.append("arms not in this run: ARMS_NOT_IN_THIS_RUN")
    # ---- each guard, deleted from a scratch copy of the assessor, lets its negative PASS (the gate can fail BECAUSE of it)
    def mutated(old: str, new: str, tag: str):
        # y_rt_pair (the symmetric Y's restart pair, case-engineer 27) repeats several of rt1_pair's guard lines VERBATIM, after it: a count of 2 is accepted when the FIRST copy lies
        # before `def y_rt_pair(` and the second after it, and then only rt1_pair's copy (the first) is mutated, so this section still judges rt1_pair alone. check_y_symmetric.py
        # deletes y_rt_pair's copies one at a time.
        n = src.count(old)
        assert n in (1, 2), f"the assessor text for {tag} moved: {old[:80]!r} ({n} copies)"
        if n == 2:
            cut = src.index("def y_rt_pair(")
            assert src.index(old) < cut < src.rindex(old), f"the two copies of the text for {tag} are not rt1_pair's then y_rt_pair's"
        return load(src.replace(old, new, 1), tag)
    removed = []
    m_gate = mutated('g["status"] = "PASS" if (num == 0.0 and num_c == 0.0 and num_h == 0.0) else "FAIL"', 'g["status"] = "PASS"', "mgate")
    assert verdict(m_gate, mutate=zero_carrier)["gates"]["RT-1a"]["status"] == "PASS"
    removed.append("RT-1a exact-zero test -> m = 1 PASSES")
    m_gate2 = mutated('g["status"] = "PASS" if (num == 0.0 and num_c == 0.0 and num_h == 0.0) else "FAIL"', 'g["status"] = "PASS" if num / den < 1e-4 else "FAIL"', "mgate2")
    assert verdict(m_gate2, mutate=one_ulp)["gates"]["RT-1a"]["status"] == "PASS" and verdict(ac, mutate=one_ulp)["gates"]["RT-1a"]["status"] == "FAIL"
    removed.append("RT-1a back to B76's m < 1e-4 -> the one-ulp difference PASSES")
    m_bc = mutated("""    return rt1_broadcast(c, n, f"{d.name}/thetaC"), rt1_broadcast(h, n, f"{d.name}/thetaH")""",
                   """    if len(c[2]) != len(h[2]):
        raise ValueError(f"{d.name}: thetaC and thetaH differ in size ({len(c[2])} against {len(h[2])})")
    return c[2], h[2]""", "bcast")
    r_old = verdict(m_bc, theta_h_uniform=True)
    assert r_old["gates"]["RT-1a"]["status"] == "VOID" and "differ in size" in r_old["gates"]["RT-1a"]["reason"], r_old["gates"]["RT-1a"]
    removed.append("RT-1a broadcast -> thetaH uniform (1 number) against thetaC (30) is VOID again, B76's parse defect")
    m_den = mutated('if not (math.isfinite(den) and math.isfinite(num)) or not den >= RT1_DENOMINATOR_MIN:', 'if False:', "den")
    assert verdict(m_den, void_den=True)["gates"]["RT-1a"]["status"] == "PASS"
    removed.append("RT-1a denominator floor -> the 1e-12 denominator PASSES")
    m_dt = mutated('g["status"] = "PASS" if g["worst_rel"] == 0.0 else "FAIL"', 'g["status"] = "PASS"', "dtgate")
    assert verdict(m_dt, mutate=dt_off(1e-10))["gates"]["RT-1b"]["status"] == "PASS"
    removed.append("RT-1b exact-equality test -> dt off by 1e-10 PASSES")
    m_dt2 = mutated('g["status"] = "PASS" if g["worst_rel"] == 0.0 else "FAIL"', 'g["status"] = "PASS" if g["worst_rel"] <= 1e-12 else "FAIL"', "dtgate2")
    assert verdict(m_dt2, mutate=dt_off(1e-13))["gates"]["RT-1b"]["status"] == "PASS"
    removed.append("RT-1b back to B76's 1e-12 -> dt off by 1e-13 PASSES")
    m_dig = mutated('if g["digits_printed"] < RT1_DT_MIN_DIGITS and g["status"] == "PASS":', 'if False:', "digits")
    assert verdict(m_dig, dt_text="4.76190476190e-06")["gates"]["RT-1b"]["status"] == "PASS"
    removed.append("RT-1b resolution rule -> the 12-digit log PASSES")
    m_drop = mutated('''                problems.append(f"{rel_name}: dropped (A has it at step {s_end}, B has not)")
                continue''', '                continue', "drop")
    assert verdict(m_drop, mutate=lambda a, b: (b / "0.0047" / "thetaPendingP").unlink())["gates"]["RT-1c"]["status"] == "PASS"
    removed.append("RT-1c dropped-field test -> the dropped thetaPendingP PASSES")
    m_req = mutated('''                if not (dd / rq).is_file():
                    problems.append''', '''                if False:
                    problems.append''', "req")
    assert verdict(m_req, entry=entry5a, fields=("thetaC", "thetaH", "w", "q", "Vs", "thetaPendingP"))["gates"]["RT-1c"]["status"] == "PASS"
    removed.append("RT-1c required-field test -> a field absent from both PASSES")
    m_rel = mutated("if diff != 0.0:", "if False:", "rel")
    assert verdict(m_rel, mutate=field_off("w", 1e-7))["gates"]["RT-1c"]["status"] == "PASS"
    removed.append("RT-1c exact-equality test -> w off by 1e-7 PASSES")
    m_rel2 = mutated("if diff != 0.0:", "if rel_err > 1e-8:", "rel2")
    assert verdict(m_rel2, mutate=field_off("thetaH", 1e-9))["gates"]["RT-1c"]["status"] == "PASS" and verdict(m_rel2, mutate=w_one_ulp)["gates"]["RT-1c"]["status"] == "PASS"
    removed.append("RT-1c back to B76's 1e-8 relative -> thetaH off by 1e-9 and w one ulp off PASS")
    m_wp = mutated("if v is None or v < RT1_WRITE_PRECISION_MIN:", "if False:", "wp")
    assert verdict(m_wp, write_precision=6)["status"] == "PASS"
    removed.append("RT-1 writePrecision rule -> files written at 6 digits PASS a bitwise claim")
    m_vs = mutated('if entry.get("needs_vs_nonzero") and vs is not None and not vs > 0.0:', 'if False:', "vs")
    assert verdict(m_vs, entry=entry5a, vs_zero=True)["status"] == "PASS"
    removed.append("Vs != 0 precondition -> Vs = 0 PASSES")
    for s in shown:
        print("   rt1 gate:", s)
    for s in removed:
        print("   rt1 guard removed:", s)
    print(f"   rt1gates: {len(shown)} synthetic restarts judged as expected; {len(removed)} guards deleted one at a time, each lets its negative pass")


def _s25_rt1_watch_section() -> None:
    """scripts/step_stop_watcher.py: touches stopAfterStep at PHASE_CLOT_DT step S-1 and not before; reads complete lines only; each guard deleted."""
    import importlib.util
    wp = CASE / "scripts" / "step_stop_watcher.py"
    wsrc = wp.read_text()

    def load(text: str, tag: str, dirp: Path):
        p = dirp / f"watch_{tag}.py"
        p.write_text(text)
        spec = importlib.util.spec_from_file_location(f"step_stop_watcher_{tag}", p)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
        return mod
    with tempfile.TemporaryDirectory(prefix="am2020-rt1-watch-") as t:
        tmp = Path(t)
        w = load(wsrc, "real", tmp)
        rec = lambda k: f"PHASE_CLOT_DT step={k} time=1e-05 deltaT=4.7619047619047618e-06 dtFluidCo=1\n"
        # ---- the line reader: complete lines only, the step number of PHASE_CLOT_DT records only
        tl = w.Tail()
        assert tl.feed("Time = 1e-05s\n" + rec(1) + rec(2)[:30]) == [1]
        assert tl.feed(rec(2)[30:] + "PHASE_CLOT_DTX step=9 \n" + "deltaT = 4e-06\n" + rec(3)) == [2, 3]
        assert tl.feed("PHASE_CLOT_DT step=46") == [] and tl.feed(" time=1e-05 deltaT=1\n") == [46]
        # ---- end to end: a case dir, a growing log, the watcher in a subprocess
        import subprocess, time as _t

        def run_case(name: str, lines_then_wait, stop: int = 47, script: Path = wp, child_json: str | None = None):
            case = tmp / name
            case.mkdir()
            (case / "child.json").write_text(child_json if child_json is not None else json.dumps({"child_id": "x", "stop_after_step": stop}))
            log = case / w.LOG_NAME
            proc = subprocess.Popen([sys.executable, "-B", str(script), str(case), "--poll-s", "0.02", "--max-wait-s", "20"],
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            try:
                with log.open("w") as fh:
                    for chunk, wait in lines_then_wait:
                        fh.write(chunk)
                        fh.flush()
                        _t.sleep(wait)
                    touched_mid = (case / "stopAfterStep").exists()
                    _t.sleep(0.4)
                return case, proc, touched_mid
            finally:
                pass
        # steps 1..45 logged: no touch; the record of step 46 (= S-1) touches; the touch names step 46
        case, proc, mid = run_case("ontime", [("".join(rec(k) for k in range(1, 46)), 0.4)], 47)
        assert not (case / "stopAfterStep").exists() and proc.poll() is None, "touched before step S-1"
        with (case / w.LOG_NAME).open("a") as fh:
            fh.write(rec(46))
        proc.wait(timeout=10)
        assert proc.returncode == 0 and (case / "stopAfterStep").exists()
        assert "step=46" in (case / "step-stop.txt").read_text() and "LATE" not in (case / "step-stop.txt").read_text()
        # a partial record of step 46 does not touch; its completion does
        case2, proc2, mid2 = run_case("partial", [("".join(rec(k) for k in range(1, 46)) + "PHASE_CLOT_DT step=46", 0.4)], 47)
        assert not (case2 / "stopAfterStep").exists(), "touched on a partial line"
        with (case2 / w.LOG_NAME).open("a") as fh:
            fh.write(" time=1e-05 deltaT=1\n")
        proc2.wait(timeout=10)
        assert (case2 / "stopAfterStep").exists()
        # started late: the first record seen is already past the trigger -> touched, noted LATE
        case3, proc3, _ = run_case("late", [(rec(49), 0.3)], 47)
        proc3.wait(timeout=10)
        assert (case3 / "stopAfterStep").exists() and "LATE" in (case3 / "step-stop.txt").read_text()
        # a restart: B's log starts at step 43 and stops at 46 for S = 47 (absolute index)
        case4, proc4, _ = run_case("restart", [(rec(43) + rec(44) + rec(45), 0.3)], 47)
        assert not (case4 / "stopAfterStep").exists()
        with (case4 / w.LOG_NAME).open("a") as fh:
            fh.write(rec(46))
        proc4.wait(timeout=10)
        assert (case4 / "stopAfterStep").exists()
        # malformed child.json: exit non-zero, no touch
        for label, cj in (("no stop_after_step", json.dumps({"child_id": "x"})), ("a boolean", json.dumps({"stop_after_step": True})),
                          ("1", json.dumps({"stop_after_step": 1})), ("a string", json.dumps({"stop_after_step": "47"})), ("not json", "{")):
            c = tmp / f"bad_{label.replace(' ', '_')}"
            c.mkdir()
            (c / "child.json").write_text(cj)
            done = subprocess.run([sys.executable, "-B", str(wp), str(c), "--max-wait-s", "1"], capture_output=True, text=True)
            assert done.returncode != 0 and not (c / "stopAfterStep").exists(), (label, done.returncode, done.stderr)
        print("   rt1watch: touches at step S-1 and not before; complete lines only; a late start is noted; a restart's absolute steps; 5 malformed child.json refused")
        # ---- each guard deleted from a scratch copy: the matching negative is then wrong
        def mutated(old, new, tag):
            assert wsrc.count(old) == 1, (tag, old)
            p = tmp / f"mut_{tag}.py"
            p.write_text(wsrc.replace(old, new))
            return p
        removed = []
        # (1) trigger one step early (>= stop - 2): touches at step 45 -> A would stop at 46
        p1 = mutated("if step >= stop - 1:", "if step >= stop - 2:", "early")
        c5, pr5, _ = run_case("m_early", [("".join(rec(k) for k in range(1, 46)), 0.5)], 47, script=p1)
        assert (c5 / "stopAfterStep").exists(), "the early-trigger mutation did not touch at step 45"
        removed.append("trigger at >= S-2 touches at step 45 (A would stop a step short)")
        # (2) partial lines accepted (no complete-line split): a partial 'step=46' record is read
        p2 = mutated('''        *lines, self.partial = self.partial.split("\\n")''', '''        lines, self.partial = self.partial.split("\\n"), ""''', "partial")
        c6, pr6, _ = run_case("m_partial", [("".join(rec(k) for k in range(1, 46)) + "PHASE_CLOT_DT step=46 ", 0.5)], 47, script=p2)
        assert (c6 / "stopAfterStep").exists(), "the partial-line mutation did not touch on a partial record"
        removed.append("accepting the unterminated last line touches on a partial record")
        # (3) the stop_after_step type check
        p3 = mutated("if isinstance(s, bool) or not isinstance(s, int) or s < 2:", "if False:", "type")
        c7 = tmp / "m_type"
        c7.mkdir()
        (c7 / "child.json").write_text(json.dumps({"stop_after_step": True}))
        (c7 / w.LOG_NAME).write_text(rec(1))
        done = subprocess.run([sys.executable, "-B", str(p3), str(c7), "--max-wait-s", "2", "--poll-s", "0.02"], capture_output=True, text=True)
        assert (c7 / "stopAfterStep").exists(), "the type-check mutation did not accept stop_after_step true"
        removed.append("no type check: stop_after_step true is accepted and touches at once")
        # ---- REV. 3 (probe design 2026-11-19-probe-held-clot-fixed-dt.md R3.3, R3.5 rows 1-3): the deadline is the case's OWN clock budget + a margin, the watcher says so on start, touch and give-up, and it refuses to guess
        def wbudget(t: int) -> str:
            return ("functions\n{\n    wallBudget\n    {\n        type            stopAtClockTime;\n        libs            (\"libutilityFunctionObjects.so\");\n"
                    f"        stopTime        {t:d};\n        action          writeNow;\n    }}\n}}\n")

        def deadline_case(name: str, controldict: str | None, child_json: str, args: list, script: Path = wp, log_text: str = ""):
            c = tmp / name
            (c / "system").mkdir(parents=True)
            (c / "child.json").write_text(child_json)
            if controldict is not None:
                (c / "system" / "controlDict").write_text(controldict)
            if log_text:
                (c / w.LOG_NAME).write_text(log_text)
            done = subprocess.run([sys.executable, "-B", str(script), str(c), "--poll-s", "0.02"] + args, capture_output=True, text=True, timeout=60)
            return c, done
        at_trigger = rec(46)                       # S = 47: the first record is already at the trigger, the watcher touches at once
        cj = json.dumps({"child_id": "x", "stop_after_step": 47})
        # (1) a controlDict budget of 5400 s prints deadline=6000 (= 5400 + the default margin 600) and the touch
        c, d = deadline_case("dl_cd", wbudget(5400), cj, [], log_text=at_trigger)
        assert d.returncode == 0 and "deadline=6000 s" in d.stdout and "stopTime 5400 from system/controlDict + margin 600 s" in d.stdout and "touched stopAfterStep at PHASE_CLOT_DT step=46" in d.stdout and (c / "stopAfterStep").exists(), (d.returncode, d.stdout, d.stderr)
        # (2) with no controlDict block, child.json wall_budget_h 1.5 (5400 s) gives the same; where both exist and differ by more than 1 s the controlDict wins and the start line says so
        c, d = deadline_case("dl_cj", None, json.dumps({"child_id": "x", "stop_after_step": 47, "wall_budget_h": 1.5}), [], log_text=at_trigger)
        assert d.returncode == 0 and "deadline=6000 s" in d.stdout and "wall_budget_h x 3600 = 5400 from child.json" in d.stdout, (d.stdout, d.stderr)
        c, d = deadline_case("dl_both", wbudget(2700), json.dumps({"child_id": "x", "stop_after_step": 47, "wall_budget_h": 1.5}), ["--margin-s", "10"], log_text=at_trigger)
        assert d.returncode == 0 and "deadline=2710 s" in d.stdout and "NOT used" in d.stdout, (d.stdout, d.stderr)
        # (3) a deadline shorter than the run reads GAVE UP, on stdout, and exit 3 with no stopAfterStep (the silent give-up of run 20261120-205355's FD_W is gone)
        t0 = _t.monotonic()
        c, d = deadline_case("dl_gaveup", wbudget(3), cj, ["--margin-s", "1"], log_text="".join(rec(k) for k in range(1, 10)))
        took = _t.monotonic() - t0
        assert d.returncode == 3 and "deadline=4 s" in d.stdout and "GAVE UP after" in d.stdout and "last PHASE_CLOT_DT step=9" in d.stdout and "NOT touched" in d.stdout and not (c / "stopAfterStep").exists() and took < 15, (d.returncode, d.stdout, took)
        # (4) no budget anywhere and no --max-wait-s: exit 2, the message names both sources, nothing touched even with a log at the trigger
        c, d = deadline_case("dl_none", None, cj, [], log_text=at_trigger)
        assert d.returncode == 2 and "wallBudget stopTime" in d.stderr and "wall_budget_h" in d.stderr and "--max-wait-s" in d.stderr and not (c / "stopAfterStep").exists(), (d.returncode, d.stderr)
        # (5) non-positive or non-finite --max-wait-s / --margin-s: exit 2
        for flag, val in (("--max-wait-s", "0"), ("--max-wait-s", "-1"), ("--max-wait-s", "nan"), ("--max-wait-s", "inf"), ("--margin-s", "-1"), ("--margin-s", "0"), ("--margin-s", "nan")):
            c, d = deadline_case(f"dl_bad{flag}{val}", wbudget(5400), cj, [flag, val], log_text=at_trigger)
            assert d.returncode == 2 and not (c / "stopAfterStep").exists(), (flag, val, d.returncode, d.stderr)
        print("   rt1watch rev. 3: deadline = controlDict stopTime (or child.json wall_budget_h) + margin, printed on start (5400 -> 6000); the controlDict wins a disagreement; GAVE UP printed with exit 3 and no touch; no budget source -> exit 2 naming both; 7 bad values -> exit 2")
        # ---- each rev. 3 guard deleted from a scratch copy: the matching negative is then wrong
        m = mutated("wait, source = b[0] + margin, f\"{b[1]} + margin {margin:g} s\"", "wait, source = 3600.0, 'the old default'", "default3600")
        c, d = deadline_case("m_dl", wbudget(5400), cj, [], script=m, log_text=at_trigger)
        assert "deadline=6000 s" not in d.stdout and "deadline=3600 s" in d.stdout, "the 3600 s default mutation must print the old deadline"
        removed.append("the deadline from the case's budget replaced by the fixed 3600 s: a case with budget 5400 prints deadline=3600, not 6000")
        m = mutated("print(f\"step_stop_watcher: GAVE UP after", "(lambda *a, **k: None)(f\"step_stop_watcher: GAVE UP after", "silent")
        c, d = deadline_case("m_silent", wbudget(3), cj, ["--margin-s", "1"], script=m, log_text=rec(1))
        assert d.returncode == 3 and "GAVE UP" not in d.stdout and d.stdout.count("\n") == 1, "the silent mutation must give up without a word"
        removed.append("the GAVE UP line removed: the watcher exits 3 with only its start line (the silent give-up)")
        m = mutated("        if b is None:\n", "        if b is None:\n            b = (3600.0, 'the old default')\n        if False:\n", "nosource")
        c, d = deadline_case("m_none", None, cj, [], script=m, log_text=at_trigger)
        assert d.returncode == 0 and (c / "stopAfterStep").exists() and "deadline=4200 s" in d.stdout, "the no-source mutation must guess a deadline and touch"
        removed.append("no budget source falls back to a guessed 3600 s: it starts with deadline=4200 instead of exiting 2")
        m = mutated("margin = positive_finite(\"--margin-s\", args.margin_s)", "margin = args.margin_s", "margin")
        c, d = deadline_case("m_margin", wbudget(5400), cj, ["--margin-s", "-1"], script=m, log_text=at_trigger)
        assert d.returncode == 0 and "deadline=5399 s" in d.stdout, "the margin-check mutation must accept --margin-s -1"
        removed.append("the --margin-s check removed: --margin-s -1 is accepted and the deadline is 5399 s")
        for s in removed:
            print("   rt1watch guard removed:", s)
        for pr in (proc, proc2, proc3, proc4, pr5, pr6):
            if pr.poll() is None:
                pr.kill()


def _s25_rt1_allrun_section() -> None:
    """Allrun's two RT-1 hooks, extracted from the file and run in bash against fixtures: B's sibling restart (and its refusals) and the watcher launch."""
    import subprocess
    text = (CASE / "Allrun").read_text()
    a0 = text.index('    if [ "$setup_code" -eq 0 ] && [ -f "$case/child.json" ] && grep -q \'"restart_from_child"\' "$case/child.json"; then')
    a1 = text.index("\n    fi\n", text.index("setup_code=$?\n        fi", a0)) + len("\n    fi\n")
    restart_snip = text[a0:a1]
    assert "fixed_dt_reader" not in text, "the sibling-reader role of fixed_dt is deleted from Allrun (probe design rev. 3): no variable, no reader-only concurrency refusal"
    # the tarball restart (every child, the fixed_dt readers included, since rev. 3): the AM2020_RESTART_FROM block, run for any child with a source
    t0 = text.index('    if [ "$setup_code" -eq 0 ] && [ -n "${AM2020_RESTART_FROM:-}" ]; then')
    t1 = text.index("\n    fi\n", t0) + len("\n    fi\n")
    tarball_snip = text[t0:t1]
    b0 = text.index('    step_watcher_pid=""')
    b1 = text.index('        step_watcher_pid=$!\n    fi\n', b0) + len('        step_watcher_pid=$!\n    fi\n')
    watch_snip = text[b0:b1]
    assert subprocess.run(["bash", "-n", str(CASE / "Allrun")]).returncode == 0
    drv = CASE / "scripts" / "restart_driver.py"
    wat = CASE / "scripts" / "step_stop_watcher.py"
    with tempfile.TemporaryDirectory(prefix="am2020-rt1-allrun-") as t:
        def fixture(name: str, *, finished: str | None = "0", with_key: bool = True):
            gate = Path(t) / name
            (gate / "scripts").mkdir(parents=True)
            shutil.copy(drv, gate / "scripts" / "restart_driver.py")
            shutil.copy(wat, gate / "scripts" / "step_stop_watcher.py")
            a = gate / "runs" / "A"
            b = gate / "runs" / "B"
            for cid in ("A", "B"):
                c = gate / "runs" / cid
                (c / "system").mkdir(parents=True)
                (c / "constant").mkdir()
                (c / "system" / "controlDict").write_text("FoamFile\n{\n    format ascii;\n}\nstartFrom startTime;\nstartTime 0;\nendTime 0.5;\nwritePrecision 17;\n")
                (c / "constant" / "phaseClotProperties").write_text("timeScale 1.0;\n")
                _rt1_write_field(c / "0" / "w", "scalar", [0.0])
            for k in range(38, 48):
                d = a / f"0.{k:04d}"
                for f in ("w", "U", "p", "phiSkel"):
                    _rt1_write_field(d / f, "scalar", [float(k)])
                (d / "uniform").mkdir()
                (d / "uniform" / "time").write_text(f"FoamFile\n{{\n    format ascii;\n}}\nvalue 0.{k:04d};\nname \"0.{k:04d}\";\nindex {k};\ndeltaT 1e-06;\n\n"
                                                    "// ************************************************************************* //\n")
                for f in sorted(d.rglob("*")):
                    if f.is_file() and "// ****" not in f.read_text():
                        f.write_text(f.read_text() + "\n// ************************************************************************* //\n")
            if finished is not None:
                (a / "run-exit-code.txt").write_text(finished + "\n")
            cj = {"child_id": "B", "stop_after_step": 47}
            if with_key:
                cj.update(restart_from_child="A", restart_index=42)
            (b / "child.json").write_text(json.dumps(cj))
            return gate

        def run(snippet: str, gate: Path, env_extra: str = "") -> tuple:
            script = f'set -u\ngate="{gate}"\ncase="$gate/runs/B"\nchild_id=B\nsetup_code=0\n{env_extra}\n{snippet}\necho "setup_code=$setup_code"\n'
            done = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
            code = int(re.search(r"setup_code=(\d+)", done.stdout).group(1))
            return code, (gate / "runs" / "B")
        g = fixture("ok")
        code, b = run(restart_snip, g)
        ctl = (b / "system" / "controlDict").read_text()
        assert code == 0 and "startTime 0.0042;" in ctl and (b / "0.0042" / "w").is_file() and "chosen_index" in (b / "restart.json").read_text(), (code, ctl)
        assert not (b / "0.0047").exists()
        g = fixture("unfinished", finished=None)
        code, b = run(restart_snip, g)
        assert code == 4 and "startTime 0;" in (b / "system" / "controlDict").read_text() and "has not finished normally" in (b / "log.restartDriver").read_text()
        g = fixture("noindex")
        shutil.rmtree(g / "runs" / "A" / "0.0042")
        code, b = run(restart_snip, g)
        assert code == 2, code
        g = fixture("twosources")
        code, b = run(restart_snip, g, 'export AM2020_RESTART_FROM=/somewhere')
        assert code == 4 and "two restart sources" in (b / "log.restartDriver").read_text()
        g = fixture("nokey", with_key=False)
        code, b = run(restart_snip, g)
        assert code == 0 and not (b / "log.restartDriver").exists() and "startTime 0;" in (b / "system" / "controlDict").read_text()
        # the tarball restart (AM2020_RESTART_FROM) runs for EVERY child with no further condition (the fixed_dt readers are tarball children since rev. 3): the latest full write of <RESTART_FROM>/B is staged
        g = fixture("tarball", with_key=False)
        shutil.copytree(g / "runs" / "A", g / "tarball_src" / "B")
        (g / "tarball_src" / "B" / "state_release.json").write_text(json.dumps({"log": "log.phaseClotAxisymmetricFluid", "s34_marker": True}) + "\n")      # what extract_from_tarball writes next to an S34 state (restart_driver.state_release)
        code, b = run(tarball_snip, g, f'export AM2020_RESTART_FROM="{g / "tarball_src"}"')
        assert code == 0 and "startTime 0.0047;" in (b / "system" / "controlDict").read_text() and (b / "0.0047" / "w").is_file(), (code, (b / "log.restartDriver").read_text())
        g = fixture("tarball_none", with_key=False)
        code, b = run(tarball_snip, g)
        assert code == 0 and not (b / "log.restartDriver").exists() and "startTime 0;" in (b / "system" / "controlDict").read_text(), "no AM2020_RESTART_FROM: a no-op"
        # the exit status must survive: delete the `|| setup_code=$?` and the refused restart is read as success
        lost = restart_snip.replace("--apply > log.restartDriver 2>&1 ) || setup_code=$?", "--apply > log.restartDriver 2>&1 )")
        assert lost != restart_snip
        g = fixture("lost", finished=None)
        code, b = run(lost, g)
        assert code == 0, "without `|| setup_code=$?` the failure should be lost"
        # the watcher launch
        g = fixture("watch")
        b = g / "runs" / "B"
        # rev. 3 (probe design R3.3, R3.5 row 1b): the watcher takes its deadline from the case's own clock budget, so the fixture carries a budget source (a wallBudget block, as the generator writes it); the Allrun call has no --max-wait-s
        budget_block = "    wallBudget\n    {\n        type            stopAtClockTime;\n        libs            (\"libutilityFunctionObjects.so\");\n        stopTime        2700;\n        action          writeNow;\n    }\n"
        (b / "system" / "controlDict").write_text("functions\n{\n" + budget_block + "    stopAfterStep\n    {\n        type stopAtFile;\n    }\n}\n")
        (b / "log.phaseClotAxisymmetricFluid").write_text("PHASE_CLOT_DT step=46 time=1 deltaT=1 dtFluidCo=1\n")
        script = f'set -u\ngate="{g}"\ncase="$gate/runs/B"\n{watch_snip}\nsleep 1.5\nkill "$step_watcher_pid" 2>/dev/null\nls "$case"\n'
        done = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
        assert "stopAfterStep" in done.stdout.split() and "log.stepWatcher" in done.stdout.split(), done.stdout + done.stderr
        wlog = (b / "log.stepWatcher").read_text()
        assert "step_stop_watcher: start" in wlog and "deadline=3300 s" in wlog and "touched stopAfterStep" in wlog, wlog      # 2700 + 600: the log Allrun redirects shows the deadline and the touch
        # THE ALLRUN-PATH NEGATIVE (R3.5 row 1b): the same fixture with NEITHER budget source leaves log.stepWatcher with the exit-2 message (naming both sources) and no stopAfterStep
        g = fixture("watch_nosource")
        b = g / "runs" / "B"
        (b / "system" / "controlDict").write_text("functions\n{\n    stopAfterStep\n    {\n        type stopAtFile;\n    }\n}\n")
        (b / "log.phaseClotAxisymmetricFluid").write_text("PHASE_CLOT_DT step=46 time=1 deltaT=1 dtFluidCo=1\n")
        script = f'set -u\ngate="{g}"\ncase="$gate/runs/B"\n{watch_snip}\nsleep 1.5\nkill "$step_watcher_pid" 2>/dev/null\nls "$case"\n'
        done = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
        nlog = (b / "log.stepWatcher").read_text()
        assert "stopAfterStep" not in done.stdout.split() and "wallBudget stopTime" in nlog and "wall_budget_h" in nlog and "no deadline" in nlog, (done.stdout, nlog)
        # it can fail: the same fixture under a watcher that guesses a deadline when it has no budget (the pre-fix behaviour) touches stopAfterStep and prints no refusal
        guess_src = wat.read_text()
        old_guard = "        if b is None:\n"
        assert guess_src.count(old_guard) == 1
        g = fixture("watch_nosource_guess")
        (g / "scripts" / "step_stop_watcher.py").write_text(guess_src.replace(old_guard, "        if b is None:\n            b = (3600.0, 'the old default')\n        if False:\n"))
        b = g / "runs" / "B"
        (b / "system" / "controlDict").write_text("functions\n{\n    stopAfterStep\n    {\n        type stopAtFile;\n    }\n}\n")
        (b / "log.phaseClotAxisymmetricFluid").write_text("PHASE_CLOT_DT step=46 time=1 deltaT=1 dtFluidCo=1\n")
        script = f'set -u\ngate="{g}"\ncase="$gate/runs/B"\n{watch_snip}\nsleep 1.5\nkill "$step_watcher_pid" 2>/dev/null\nls "$case"\n'
        done = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
        assert "stopAfterStep" in done.stdout.split() and "no deadline" not in (b / "log.stepWatcher").read_text(), (done.stdout, (b / "log.stepWatcher").read_text())
        g = fixture("nowatch")
        b = g / "runs" / "B"
        (b / "system" / "controlDict").write_text("functions\n{\n    stopWatcher\n    {\n        type stopAtFile;\n    }\n}\n")
        script = f'set -u\ngate="{g}"\ncase="$gate/runs/B"\n{watch_snip}\nprintf "pid=[%s]\\n" "$step_watcher_pid"\nls "$case"\n'
        done = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
        assert "pid=[]" in done.stdout and "log.stepWatcher" not in done.stdout.split(), done.stdout
        assert 'grep -q "stopWatcher"' in text and "stopWatcher" not in watch_snip, "the step watcher block must not name the step-1 watcher's file"
    print("   rt1allrun: B's sibling restart (ok; sibling unfinished -> 4; no step-42 write -> 2; two restart sources -> 4; no key -> no-op; "
          "`|| setup_code=$?` deleted -> the failure is lost); the step watcher launches for stopAfterStep only and not for stopWatcher, with its deadline (3300 s) in log.stepWatcher; "
          "with no budget source the Allrun call leaves the exit-2 message and no stopAfterStep (a guessing watcher touches it: the negative can fail); the sibling-reader variable and its concurrency refusal are gone from Allrun")


def _s25_rt1_gen_section() -> None:
    """The generator side of RT-1: the four children generate; A and B are the same case but for child.json; the controlDict writes every step,
    purgeWrite and the stopAfterStep function object; every refusal fires for its own reason and (where a guard line exists) is ACCEPTED with the
    guard removed; the three controlDict writer defects are refused by the read-back and accepted without it."""
    bench, gen = _gen_bench_section("rt1gen")
    try:
        kid = lambda c, cid: next(x for x in c["children"] if x["child_id"] == cid)

        def edit(cid, **ch):
            def m(c):
                k = kid(c, cid)
                for key, v in ch.items():
                    if v is None:
                        k.pop(key, None)
                    else:
                        k[key] = v
            return m
        PA, PB, QA, QB = "RT_P73_A", "RT_P73_B", "RT_5a_A", "RT_5a_B"
        # ---- positives: all four generate; A and B differ in child.json alone
        dirs = {}
        stash = Path(tempfile.mkdtemp(prefix="am2020-rt1gen-stash-"))
        for cid in (PA, PB, QA, QB):
            rc, last, d = gen(None, cid)
            assert rc == 0, (cid, last)
            shutil.copytree(d, stash / cid)          # gen() clears runs/ on the next call
            d = dirs[cid] = stash / cid
            ctl = (d / "system" / "controlDict").read_text()
            top = ctl.split("functions", 1)[0]
            assert re.search(r"(?m)^writeControl timeStep;$", top) and re.search(r"(?m)^writeInterval 1;$", top) and re.search(r"(?m)^purgeWrite 10;$", top), top
            assert re.search(r"(?m)^writePrecision 17;$", top) and "startFrom startTime;" in top and "adjustableRunTime" not in ctl
            assert "stopAfterStep" in ctl and ctl.count("stopAtFile") == (2 if "stopWatcher" in ctl else 1), ctl
            spec = json.loads((d / "child.json").read_text())
            assert spec["write_every_step"] is True and spec["stop_after_step"] == 47, spec
        import filecmp

        def walk(c, rel=""):
            out = [rel + n for n in c.diff_files + c.left_only + c.right_only]
            for sub, sd in c.subdirs.items():
                out += walk(sd, rel + sub + "/")
            return out
        for x, y in ((PA, PB), (QA, QB)):
            assert walk(filecmp.dircmp(dirs[x], dirs[y])) == ["child.json"], walk(filecmp.dircmp(dirs[x], dirs[y]))
        sb = json.loads((dirs[PB] / "child.json").read_text())
        assert sb["restart_from_child"] == PA and sb["restart_index"] == 42 and "restart_from_child" not in json.loads((dirs[PA] / "child.json").read_text())
        props = lambda c: (dirs[c] / "constant" / "phaseClotProperties").read_text()
        for c in (PA, QA):                         # fibreRelease is built in: the pending-content solvers are in EVERY child's fvSolution
            assert "thetaPendingB" in (dirs[c] / "system" / "fvSolution").read_text() and "networkRupture" not in props(c), c
        # ---- negatives
        pair_p = '    ("RT_P73_B", "RT_P73_A", set(), {"restart_from_child", "restart_index"}),\n'
        pair_pa = ('    ("RT_P73_A", "P73_G4_r3_40", set(), {"end_time_s", "wall_budget_h", "frame_interval_s", "frame_fields",\n'
                   '                                         "write_every_step", "stop_after_step"}),\n')
        frames = {"frame_interval_s": 1e-4, "frame_fields": ["q", "p", "U", "Vs", "clotDrag", "poroPerm", "Gfield", "Us"]}

        def top(**kw):
            def m(c):
                for k, v in kw.items():
                    c[k] = v
            return m

        def drop_pair(c):
            c["s25_rt1_pairs"] = [p for p in c["s25_rt1_pairs"] if p["pair_id"] != "RT_5a"]

        def pairs_edit(**kw):
            # by pair_id, not by position: S26.1's S261_RT (retired with BATCH 85, release cc301b39) was spliced in at the head of s25_rt1_pairs, and [0] then edited
            # the wrong pair (refused for another reason); these negatives were written against RT_P73
            def m(c):
                [p for p in c["s25_rt1_pairs"] if p["pair_id"] == "RT_P73"][0].update(kw)
            return m
        no_pairs = lambda c: c.pop("s25_rt1_pairs")
        negatives = (
            # (label, mutate, child, want, patches that remove ONLY this guard)
            ("write_every_step false", edit(PA, write_every_step=False), PA, "write_every_step must be true", ()),
            ("stop_after_step without write_every_step", edit(PA, write_every_step=None), PA, "go together", ()),
            ("write_every_step without stop_after_step", edit(PA, stop_after_step=None), PA, "go together", ()),
            ("stop_after_step 5 (no room for N0 >= 1 and 5 steps)", edit(PA, stop_after_step=5), PA, "must be an integer of at least 6", ()),
            ("stop_after_step 47.0 (a float)", edit(PA, stop_after_step=47.0), PA, "must be an integer of at least 6", ()),
            ("stop_after_step true", edit(PA, stop_after_step=True), PA, "must be an integer of at least 6", ()),
            ("wall_budget_h 2.0 (the backstop may not be hours)", edit(PA, wall_budget_h=2.0), PA, "needs wall_budget_h in (0, 0.5]", ()),
            ("no end_time_s of its own", edit(PA, end_time_s=None), PA, "names its own end_time_s", ()),
            ("frames on an RT child", edit(QA, **frames), QA, "frames are written at adjustableRunTime", ()),
            ("restart_index without restart_from_child", edit(PB, restart_from_child=None), PB, "go together", ()),
            ("restart_from_child naming a child that is not there", edit(PB, restart_from_child="RT_nope"), PB, "must be another child_id", ()),
            ("restart_from_child naming itself", edit(PB, restart_from_child=PB), PB, "must be another child_id", ()),
            ("restart_index 41 (stop 47 - 41 = 6 steps)", edit(PB, restart_index=41), PB, "- restart_index == 5", ()),
            ("restart_index 0", edit(PB, restart_index=0), PB, "must be an integer >= 1", ()),
            ("B stopping at another step than A", edit(PB, stop_after_step=48, restart_index=43), PB, "its source RT_P73_A has stop_after_step 47", ()),
            ("A that is itself a restart", edit(PA, restart_from_child=PB, restart_index=42), PB, "is itself a restart", ()),
            ("B whose source is in another series", edit(PB, restart_from_child=QA), PB, "is in series", ()),
            ("B differing from A in a second key (k0p_m2)", edit(PB, k0p_m2=5e-13), PB, "FSF parent check: RT_P73_B differs from RT_P73_A in k0p_m2", ((pair_p, ""),)),
            ("A differing from its parent in a second key (G_pa)", edit(PA, G_pa=5.0), PA, "FSF parent check: RT_P73_A differs from P73_G4_r3_40 in G_pa", ((pair_pa, ""),)),
            ("no s25_rt1_pairs at all", no_pairs, PA, "hold no s25_rt1_pairs", ()),
            ("an RT child left out of the pairs", drop_pair, QA, "every RT-1 child is in exactly one", ()),
            ("a pair n0 that is not B's restart_index", pairs_edit(n0=43), PA, "must equal RT_P73_B's restart_index", ()),
            ("an unknown required field", pairs_edit(required_fields=["thetaX"]), PA, "must be a list of distinct names", ()),
            ("needs_vs_nonzero as a string", pairs_edit(needs_vs_nonzero="yes"), PA, "needs_vs_nonzero must be true or false", ()),
            ("an extra key in a pair", pairs_edit(extra=1), PA, "must hold exactly", ()),
        )
        for label, mutate, child, want, patches in negatives:
            rc, last, _ = gen(mutate, child)
            assert rc != 0, f"the generator ACCEPTED {label}"
            assert want in last, f"{label}: refused for the wrong reason: {last}"
            how = "no removable guard line (an inline raise)"
            if patches:
                rc2, last2, _ = gen(mutate, child, patches)
                assert rc2 == 0 or want not in last2, f"{label}: the refusal survives the removal of its guard: {last2}"
                how = "ACCEPTED" if rc2 == 0 else f"fails otherwise ({last2[:80]})"
            print(f"generator refuses: {label:<58} -> {want[:50]!r}; guard removed: {how}")
        # ---- the controlDict writer defects: refused by rt1_controldict_apply's read-back; accepted with the read-back cut off
        rb = '    purge = re.findall(r"(?m)^\\s*purgeWrite\\s+([^;\\s]+)\\s*;", top)\n'
        fo_old = '            if "stop_after_step" in child:\n                functions_body += (\n                    "    stopAfterStep'
        fo_new = '            if False:\n                functions_body += (\n                    "    stopAfterStep'
        defects = (
            ("purgeWrite left at 0", (('    replace_entry(control, "purgeWrite", S25_RT1_PURGE_WRITE)\n', ""),), "purgeWrite ['0']", r"(?m)^purgeWrite 0;$"),
            ("writeInterval left at the series' value", (('    replace_entry(control, "writeInterval", 1)\n', ""),), "not a full write at every step", r"(?m)^writeInterval 0\.\d+;$"),
            ("the stopAfterStep function object not written", ((fo_old, fo_new),), "exactly one stopAfterStep function object", r"\A(?:(?!stopAfterStep).)*\Z"),
        )
        for label, patches, want, shown in defects:
            rc, last, _ = gen(None, PA, patches)
            assert rc != 0 and want in last, f"{label}: {rc} {last}"
            rc2, last2, d2 = gen(None, PA, patches + ((rb, "    return\n" + rb),))
            assert rc2 == 0, (label, last2)
            ctl = (d2 / "system" / "controlDict").read_text()
            assert re.search(shown, ctl, re.S), f"{label}: the defective file does not show it"
            print(f"read-back refuses: {label:<54} -> {want!r}; read-back removed: ACCEPTED (the file holds the defect)")
        shutil.rmtree(stash)
        print(f"   rt1gen: 4 children generate, A and B differ in child.json alone, controlDict writes every step (purgeWrite 10, stopAfterStep); "
              f"{len(negatives)} generator refusals each for its own reason; 3 writer defects seen by the read-back and accepted without it")
    finally:
        bench.close()


# ---- case-engineer 05 (S25.1 C(b)): the odd-even stability gate on the clot phase ------------------------------------------------------
_STAB_NX, _STAB_NY = 40, 12


def _stab_child(root: Path, name: str, vs_fn, *, steps=tuple(range(70, 2100, 70)), clot=lambda i, j: 10 <= i < 30 and 3 <= j < 9,
                blocks: str = "hex (0 1 2 3 4 5 6 7) (40 12 1) simpleGrading (1 1 1)", drop_q: bool = False) -> Path:
    """A child directory with frames at `steps`: Vs = (vs_fn(step, i, j), 0, 0), q = 0.01 in the clot cells and 1 elsewhere."""
    case = root / name
    (case / "system").mkdir(parents=True)
    (case / "system" / "blockMeshDict").write_text(f"FoamFile\n{{\n    format ascii;\n}}\nblocks\n(\n    {blocks}\n);\n")
    for k in steps:
        d = case / f"{k * 1e-6:.6g}"
        _rt1_write_field(d / "Vs", "vector", [[vs_fn(k, i, j), 0.0, 0.0] for j in range(_STAB_NY) for i in range(_STAB_NX)])
        if not drop_q:
            _rt1_write_field(d / "q", "scalar", [0.01 if clot(i, j) else 1.0 for j in range(_STAB_NY) for i in range(_STAB_NX)])
        (d / "uniform").mkdir(exist_ok=True)
        (d / "uniform" / "time").write_text(f"FoamFile\n{{\n    format ascii;\n}}\nindex {k};\n")
    return case


def _s25_stability_section() -> None:
    """The S25.1 C(b) gate: the detector scores 0 on a tanh; the gate is on the clot phase only; it FAILS on a growing clot mode, at
    the registered bound; each guard deleted from a scratch assessor copy lets its negative pass."""
    import importlib.util, math as _m
    path = Path(__file__).resolve().parent / "assess_case.py"
    src = path.read_text()

    def load(text: str, tag: str):
        with tempfile.TemporaryDirectory(prefix="am2020-stab-mod-") as t:
            p = Path(t) / f"assess_case_{tag}.py"
            p.write_text(text)
            spec = importlib.util.spec_from_file_location(f"assess_case_stab_{tag}", p)
            mod = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = mod
            spec.loader.exec_module(mod)
            return mod
    ac = load(src, "real")
    nx, ny = _STAB_NX, _STAB_NY
    shown, removed = [], []
    # ---- the detector alone: zero on a tanh of any width, nonzero on a tanh plus an odd-even mode
    for w in (0.3, 0.5, 1.0, 3.0, 10.0):
        f = [_m.tanh((i - 20) / w) for _ in range(ny) for i in range(nx)]
        f2 = [v + 1e-6 * (-1.0) ** i for v, i in zip(f, [i for _ in range(ny) for i in range(nx)])]
        a0, a1 = ac.s25_zigzag_amplitude(f, nx, ny)[0], ac.s25_zigzag_amplitude(f2, nx, ny)[0]
        assert a0 == 0.0, (w, a0)
        # the mode is seen where the profile is flatter than the mode (3 alternating differences are needed): in the tails of a narrow tanh
        assert (a1 > 0.0) == (w <= 1.0), (w, a1)
    f = [_m.tanh((i - 20) / 1.0) + 1e-6 * (-1.0) ** i for _ in range(ny) for i in range(nx)]
    assert 1e-6 < ac.s25_zigzag_amplitude(f, nx, ny)[0] < 3e-6
    shown.append("detector: 0.0 on a tanh of width 0.3, 0.5, 1, 3, 10; a width-1 tanh plus a 1e-6 odd-even mode scores 1e-6 .. 3e-6 (seen in the flat tails)")

    def mode(step, i, j, e0=1e-3, g=0.0):         # odd-even amplitude e0 (1+g)^step
        return e0 * (1.0 + g) ** step * (-1.0) ** i

    def smooth(step, i, j, w=3.0):
        return 0.1 * _m.tanh((i - 20) / w)

    def judge(mod, fn, **kw):
        with tempfile.TemporaryDirectory(prefix="am2020-stab-") as t:
            return mod.s25_stability_report(_stab_child(Path(t), "c", fn, **kw))

    def case(label, want, fn, mod=None, **kw):
        r = judge(mod or ac, fn, **kw)
        assert r["verdict"] == want, f"{label}: {r['verdict']} (wanted {want}): {json.dumps(r)[:700]}"
        shown.append(f"{label}: {want}")
        return r
    inclot = lambda i, j: 10 <= i < 30 and 3 <= j < 9
    # ---- PASS
    r = case("a smooth tanh in the clot, nothing else", "PASS", smooth)
    assert max(r["amp_clot"]) == 0.0 and max(r["amp_whole_field"]) == 0.0 and r["frames"] == 29 and r["grid"] == [40, 12]
    r = case("a tanh that steepens from width 10 to 0.3 over the run (a front sharpening)", "PASS",
             lambda k, i, j: 0.1 * _m.tanh((i - 20) / (10.0 - 9.7 * k / 2030.0)))
    assert max(r["amp_clot"]) == 0.0, r["amp_clot"]
    r = case("a clot odd-even mode that is constant (1e-3, seen by the detector)", "PASS", lambda k, i, j: smooth(k, i, j) + (mode(k, i, j) if inclot(i, j) else 0.0))
    assert min(r["amp_clot"]) > 1e-4 and r["clot_worst_window"]["ratio"] == 1.0 or abs(r["clot_worst_window"]["ratio"] - 1.0) < 1e-9, r["clot_worst_window"]
    r = case("a clot mode growing at 0.5e-5 per step (inside the bound)", "PASS",
             lambda k, i, j: smooth(k, i, j) + (mode(k, i, j, g=0.5e-5) if inclot(i, j) else 0.0))
    assert min(r["amp_clot"]) > 1e-4 and 0.5 < r["clot_worst_window"]["over_bound"] < 1.0, r["clot_worst_window"]
    r = case("a clot mode of 1e-8 of max|Vs| that appears at two frames and goes (below the floor, as in the returned 5a children)", "PASS",
             lambda k, i, j: 0.1 + (1e-9 * (-1.0) ** i if inclot(i, j) and k in (700, 1400) else 0.0))
    assert 0.0 < max(r["amp_clot"]) < r["floor"], (r["amp_clot"], r["floor"])
    rb = case("odd-even growth x1.001 per step in the BLOOD phase only: clot gate PASSES, the whole field is REPORTED over the bound", "PASS",
              lambda k, i, j: smooth(k, i, j) + (0.0 if inclot(i, j) else mode(k, i, j, e0=1e-5, g=1e-3)))
    assert rb["clot_worst_window"]["over_bound"] < 1.0 and rb["whole_field_worst_window_reported_not_gated"]["over_bound"] > 1.0, rb
    assert all(a == 0.0 for a in rb["amp_clot"]), rb["amp_clot"]
    # ---- FAIL
    r = case("a clot mode growing at 1.5e-5 per step (outside the bound)", "FAIL",
             lambda k, i, j: smooth(k, i, j) + (mode(k, i, j, g=1.5e-5) if inclot(i, j) else 0.0))
    assert 1.0 < r["clot_worst_window"]["over_bound"] < 1.1, r["clot_worst_window"]
    r = case("a clot mode growing at 1e-3 per step", "FAIL", lambda k, i, j: smooth(k, i, j) + (mode(k, i, j, g=1e-3) if inclot(i, j) else 0.0))
    case("a clot mode absent for 1400 steps, then 1e-3 of max|Vs| (growth from zero)", "FAIL",
         lambda k, i, j: smooth(k, i, j) + (1e-3 * (-1.0) ** i if inclot(i, j) and k >= 1500 else 0.0))
    # ---- VOID, never PASS
    case("no frame holds a clot cell (q = 1 everywhere)", "VOID", smooth, clot=lambda i, j: False)
    r = case("frames span only 600 steps (no 1000-step window)", "VOID", smooth, steps=tuple(range(60, 660, 60)))
    assert "1000 steps apart" in r["reason"], r
    case("q missing from the frames", "VOID", smooth, drop_q=True)
    case("two blocks in the blockMeshDict", "VOID", smooth, blocks="hex (0 1 2 3 4 5 6 7) (40 12 1) simpleGrading (1 1 1)\n    hex (0 1 2 3 4 5 6 7) (4 4 1) simpleGrading (1 1 1)")
    r = case("Vs is 0 in every frame (the skeleton never moved)", "VOID", lambda k, i, j: 0.0)
    assert "never moved" in r["reason"], r
    # ---- each guard deleted from a scratch copy lets its negative pass
    def mutated(old: str, new: str, tag: str):
        assert src.count(old) == 1, f"the assessor text for {tag} moved: {old[:80]!r}"
        return load(src.replace(old, new), tag)
    m_mask = mutated("ac = max(s25_zigzag_amplitude(c, nx, ny, mask)[0] for c in comps)", "ac = max(s25_zigzag_amplitude(c, nx, ny)[0] for c in comps)", "mask")
    blood = lambda k, i, j: smooth(k, i, j) + (0.0 if inclot(i, j) else mode(k, i, j, e0=1e-5, g=1e-3))
    assert judge(m_mask, blood)["verdict"] == "FAIL" and judge(ac, blood)["verdict"] == "PASS"
    removed.append("clot mask -> the blood-phase growth FAILS the gate (the whole-field form B76 read)")
    m_alt = mutated("if d0 * d1 < 0.0 and d1 * d2 < 0.0:", "if True:", "alt")
    steep = lambda k, i, j: 0.1 * _m.tanh((i - 20) / (10.0 - 9.7 * k / 2030.0))
    assert judge(m_alt, steep)["verdict"] == "FAIL" and judge(ac, steep)["verdict"] == "PASS"
    removed.append("alternation test -> a steepening tanh scores > 0 and FAILS")
    m_gate = mutated('res["verdict"] = "FAIL" if wc["over_bound"] > 1.0 else "PASS"', 'res["verdict"] = "PASS"', "bound")
    grow = lambda k, i, j: smooth(k, i, j) + (mode(k, i, j, g=1e-3) if inclot(i, j) else 0.0)
    assert judge(m_gate, grow)["verdict"] == "PASS"
    removed.append("growth bound -> a clot mode growing 1e-3 per step PASSES")
    m_floor = mutated("floor = S25_STAB_FLOOR_REL * vmax", "floor = 1e-300 * vmax", "floor")
    tiny = lambda k, i, j: 0.1 + (1e-9 * (-1.0) ** i if inclot(i, j) and k in (700, 1400) else 0.0)
    assert judge(m_floor, tiny)["verdict"] == "FAIL" and judge(ac, tiny)["verdict"] == "PASS"
    removed.append("resolution floor -> a 1e-8 relative mode appearing from zero FAILS")
    m_win = mutated("if ds < S25_STAB_WINDOW_STEPS:", "if ds < 1:", "window")
    assert judge(m_win, grow, steps=tuple(range(60, 660, 60)))["verdict"] == "FAIL" and judge(ac, grow, steps=tuple(range(60, 660, 60)))["verdict"] == "VOID"
    removed.append("1000-step window -> a 600-step run is judged instead of VOID")
    m_clot = mutated("if not any(n_clot_cells):", "if False:", "noclot")
    assert judge(m_clot, smooth, clot=lambda i, j: False)["verdict"] == "PASS"
    removed.append("no-clot-cell test -> a run without a clot PASSES")
    for x in shown:
        print("   stability:", x)
    for x in removed:
        print("   stability guard removed:", x)
    print(f"   stab: {len(shown)} judgements as expected; {len(removed)} guards deleted one at a time, each lets its negative pass")


def s25_build2_checks(only: str | None = None) -> None:
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    src = S23_SOLVER_C.read_text()
    sections = (("ltsolver", lambda: _s25_lt_solver_section(src)), ("ltgen", _s25_lt_gen_section),
                ("ltpairs", _s25_lt_pairs_section), ("ltassess", lambda: _s25_lt_assess_section(src)),
                ("5agen", _s25_5a_gen_section), ("oi76", _s25_oi76_section), ("b76off", _s25_b76off_section), ("b78", _s25_b78_section),
                ("rt1gen", _s25_rt1_gen_section), ("rt1watch", _s25_rt1_watch_section), ("rt1allrun", _s25_rt1_allrun_section),
                ("rt1gates", _s25_rt1_gates_section), ("stab", _s25_stability_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name and not (only == "rt1" and name.startswith("rt1")):
            continue
        fn()
        ran += 1
    assert ran, f"no S25 build-2 section named {only!r}"


# ---- S26 (research/designs/2026-10-17-S26-remove-redundant-elastic-dt-bounds.md rev. 2 + rev. 2.1; solver-engineer 08) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s26_checks('<section>')"   (sections: gen, assess, compare)
#   gen      every generator refusal of the S26 keys (be_accuracy_epsilon; the plug arm's s26_smoke_arm / end_time_s), each
#            refused for ITS reason, and the positive: the arms build and beAccuracyEpsilon is written only where named.
#   assess   assess_case.s26_report on a synthetic S26 log: every gate PASSes on it, and each FAILs on its planted defect.
#   compare  scripts/s26_smoke_compare.py --self-test (the paired gates and their NOT-MEASURED rules).
def _s26_line(step, dt, *, binder="max", lims=None, rate=0.0, er=0.0, eps_bound=1e300, eps=0.01):
    l = {"dtFluidCo": 1e300, "dtElastic": 1e300, "dtBe": 1e300, "dtBeAcc": eps_bound, "dtCarrier": 1e300, "dtNetDiff": 1e300,
         "dtMax": 5e-05, "dtGrowth": 1e300}
    l.update(lims or {})
    return (f"PHASE_CLOT_DT step={step} time={step * dt!r} deltaT={dt!r} dtFluidCo={l['dtFluidCo']!r} dtWave=4e-06 dtKV=3e-05 "
            f"dtKVTangent=3e-05 dtCarrier={l['dtCarrier']!r} dtNetDiff={l['dtNetDiff']!r} netDiffForm=block dtMax={l['dtMax']!r} "
            f"dtGrowth={l['dtGrowth']!r} binder={binder} threads=1 netDiffCell=-1 netDiffIAS=0 netDiffR3As=0 netDiffW=0 netDiffA=0 "
            f"dtElastic={l['dtElastic']!r} elasticRateMax={rate!r} elasticCell={-1 if rate == 0 else 7} elasticR={er!r} "
            f"elasticA={(0.4 if rate else 0)!r} elasticMu={(0.01 if rate else 0)!r} dtBe={l['dtBe']!r} beRateMax=0 beRateCell=-1 "
            f"dtBeAcc={l['dtBeAcc']!r} beAccCell=3 beAccTwoSigma={2 * eps / l['dtBeAcc']!r} beAccPhiSG=0.5 beAccRTau=0\n")


def _s26_log(*, eps="0.01", dt_over=False, rate=0.0, er=0.0, r_max=1.3, minor=0.8):
    t = f"PHASE_CLOT_S26_CONFIG beAccuracyEpsilon={eps} appliedElasticBounds=elastic,be,beAccuracy loggedNotApplied=dtWave,dtKV,dtKVTangent\n"
    for k in range(1, 4):
        t += _s26_line(k, 5e-05 if not (dt_over and k == 2) else 6e-05, rate=rate, er=er,
                       eps_bound=5.5e-05, binder="max", eps=float(eps))
        t += f"PHASE_CLOT_S25_F3 time={k * 5e-5!r} cells=4 stiffNonPositive=0 rMax={r_max} rCell=1 kc=1 stiffGamma=1\n"
        t += f"PHASE_CLOT_EULERIAN time={k * 5e-5!r} beMinMinor={minor} beMaxStretch=2 beDetError=0.1 beDetErrorPost=0 beSweepChange=1e-5\n"
    return t


def _s26_assess_section(src: str) -> None:
    import importlib.util
    spec = importlib.util.spec_from_file_location("assess_case_s26", Path(__file__).resolve().parent / "assess_case.py")
    ac = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ac)
    sq = _squash(src)
    # S26.1 (solver-engineer 09): the four max-form argmax keys (beAccCell, beAccTwoSigma, beAccPhiSG, beAccRTau) are no longer printed; PHASE_CLOT_DT now ends with the weighted
    # beAccuracy inputs, the transport bound and the transient bound (the keys assess_case.s26_report reads on an S26.1 log), and the binder array holds ten names.
    for needle in ('"PHASE_CLOT_S26_CONFIG"', '"PHASE_CLOT_S261_CONFIG"', '" beAccuracyEpsilon="', '" dtElastic="', '" elasticRateMax="', '" elasticCell="',
                   '" elasticR="', '" elasticA="', '" elasticMu="', '" dtBe="', '" beRateMax="', '" beRateCell="', '" dtBeAcc="',
                   '" dtBeAccMax="', '" sigmaW="', '" traceShareW="', '" bodyFactorW="', '" beAccShare0="', '" beAccShare1="', '" beAccShare2="',
                   '" dtTransport="', '" transportRate="', '" transportShare0="', '" transportShare1="', '" transportShare2="',
                   '" dtTransient="', '" transientRate="', '" transientNum="', '" transientD="', '" transientVsNorm="', '" transientVsOldNorm="',
                   '" transientUNorm="', '" transientDt="',
                   '"fluidCo", "elastic", "be", "beAccuracy", "transient", "transport", "carrier", "netDiff", "max", "growth"'):
        assert sq.count(needle) >= 1, f"the solver no longer prints {needle}: the assessor's S26 reader is stale"
    for gone in ('"wave", "KV"', '" beAccCell="', '" beAccTwoSigma="', '" beAccPhiSG="', '" beAccRTau="'):
        assert sq.count(gone) == 0, f"the solver still prints/names {gone} (S26 removed wave/KV from the applied minimum; S26.1 removed the max-form argmax keys)"
    r = ac.s26_report(_s26_log(), {})
    assert r["gates"] == {"S26-EPS": "PASS", "S26-DT": "PASS", "S26-EL": "PASS", "S26-SPD": "PASS"}, r["gates"]
    assert r["records"] == 3 and r["min"]["dtBeAcc"] == 5.5e-05 and r["binder_counts"] == {"max": 3}, r
    assert r["logged_not_applied_min"] == {"dtWave": 4e-06, "dtKV": 3e-05, "dtKVTangent": 3e-05}, r["logged_not_applied_min"]
    # each gate FAILs on its own planted defect, and only that gate moves
    for label, kw, spec_, gate in (
            ("logged eps differs from child.json's", {"eps": "0.005"}, {}, "S26-EPS"),
            ("child.json's eps differs from the logged one", {}, {"s26": {"beAccuracyEpsilon": 0.005}}, "S26-EPS"),
            ("a step above an applied limit (deltaT 6e-5 > dtBeAcc 5.5e-5)", {"dt_over": True}, {}, "S26-DT"),
            ("an elastic rate while every F3 rMax <= 4", {"rate": 3.0, "er": 3.5}, {}, "S26-EL"),
            ("beMinMinor 0", {"minor": 0.0}, {}, "S26-SPD")):
        g = ac.s26_report(_s26_log(**kw), spec_)["gates"]
        assert g[gate] == "FAIL", (label, g)
        assert all(v == "PASS" for k, v in g.items() if k != gate), (label, g)
    # a logged bound that disagrees with its own argmax record FAILs: dtBeAcc vs 2 eps/(2 sigma - 2 eps rTau); a positive
    # elastic rate with a' = 0; a positive be rate whose dtBe is not its inverse
    base = _s26_log()
    assert ac.s26_report(base.replace("beAccRTau=0", "beAccRTau=100"), {})["gates"]["S26-DT"] == "FAIL"
    assert ac.s26_report(_s26_log(rate=3.0, er=5.0).replace("elasticA=0.4", "elasticA=0"), {})["gates"]["S26-EL"] == "FAIL"
    assert ac.s26_report(base.replace("beRateMax=0 beRateCell=-1", "beRateMax=10 beRateCell=4"), {})["gates"]["S26-DT"] == "FAIL"
    assert ac.s26_report(base.replace("dtBe=1e+300 beRateMax=0 beRateCell=-1", "dtBe=0.1 beRateMax=10 beRateCell=4"),
                         {})["gates"]["S26-DT"] == "PASS"
    # a matching non-default eps passes; an elastic rate where F3 saw r > 4 is not judged by S26-EL (F3 FAILs)
    assert ac.s26_report(_s26_log(eps="0.005"), {"s26": {"beAccuracyEpsilon": 0.005}})["gates"]["S26-EPS"] == "PASS"
    g = ac.s26_report(_s26_log(rate=3.0, er=5.0, r_max=5.0), {})["gates"]
    assert g["S26-EL"] is None, g
    # an older binary: the same shape, nothing gated
    old = ac.s26_report("Time = 1s\nPHASE_CLOT_DT step=1 time=1 deltaT=1 dtWave=1 binder=wave\n", {})
    assert old["gates"] == {"S26-EPS": None, "S26-DT": None, "S26-EL": None, "S26-SPD": None}, old["gates"]
    print("   s26 assess: S26-EPS / S26-DT / S26-EL / S26-SPD PASS on the sample and each FAILs alone on its defect; "
          "an older binary reports None")


def _s26_gen_section() -> None:
    import copy

    def edit(cid, **kv):
        def m(c):
            for x in c["children"]:
                if x["child_id"] == cid:
                    for k, v in kv.items():
                        if v is None:
                            x.pop(k, None)
                        else:
                            x[k] = v
        return m
    # positives: the four arms build; eps written only where named, to the last bit
    rc, built, last = filtered_generation(["S26_Y81_FULL", "S26_Y81_HALF", "S26_5a_B", "S26_5a_C"])
    assert rc == 0 and sorted(built) == ["S26_5a_B", "S26_5a_C", "S26_Y81_FULL", "S26_Y81_HALF"], (rc, built, last)
    negatives = (
        ("eps 0", edit("S26_5a_C", be_accuracy_epsilon=0.0), "must be a number in (0, 0.05]"),
        ("eps 0.06 (above the priced 5e-2)", edit("S26_5a_C", be_accuracy_epsilon=0.06), "must be a number in (0, 0.05]"),
        ("eps negative", edit("S26_5a_C", be_accuracy_epsilon=-1e-3), "must be a number in (0, 0.05]"),
        ("eps a string", edit("S26_5a_C", be_accuracy_epsilon="0.005"), "must be a number in (0, 0.05]"),
        ("eps a bool", edit("S26_5a_C", be_accuracy_epsilon=True), "must be a number in (0, 0.05]"),
        ("eps nan", edit("S26_5a_C", be_accuracy_epsilon=float("nan")), "must be a number in (0, 0.05]"),
        ("eps on a library that predates S26", edit("em76_G4_s18", be_accuracy_epsilon=0.01), "never reads beAccuracyEpsilon"),
        ("s26_smoke_arm on a non-Y child", edit("S26_5a_C", s26_smoke_arm="full"), "s26_smoke_arm is read only on a PLUG-series child"),
        ("s26_smoke_arm misspelt", edit("S26_Y81_FULL", s26_smoke_arm="quarter"), "must be 'full' or 'half'"),
        ("s26_smoke_arm without end_time_s", edit("S26_Y81_FULL", end_time_s=None), "names its own end_time_s"),
        ("s26 arm end_time_s past the series horizon", edit("S26_Y81_FULL", end_time_s=0.2), "names its own end_time_s"),
        ("s26 arm end_time_s on the write grid (no margin)", edit("S26_Y81_FULL", end_time_s=0.012), "plus a margin r"),
        ("s26 arm end_time_s with too big a margin", edit("S26_Y81_FULL", end_time_s=0.0122), "plus a margin r"),
        ("end_time_s on a plug child that is not an S26 arm", edit("S26_Y81_FULL", s26_smoke_arm=None), "end_time_s is not a Y-child key"),
    )
    for label, mut, why in negatives:
        rc, _b, last = filtered_generation(["S26_Y81_FULL", "S26_5a_C", "em76_G4_s18"], mutate_controls=mut)
        assert rc != 0 and why in last, (label, rc, last)
        print(f"   s26 gen: refused, {label}: ...{last[-110:]}")


def s26_solver_would_refuse(props_text: str):
    """S26 (CE ruling 2026-10-17; solver-engineer 08b): the constructor's coupling FatalError read off phaseClotProperties text the
    way lookupOrDefault reads it: momentumPressureCoupling (default segregated) other than blockCoupled -> 'SEG', else None."""
    text = re.sub(r"//[^\n]*", "", props_text)
    m = re.search(r"(?m)^\s*momentumPressureCoupling\s+([^;\s]+)\s*;", text)
    return None if (m.group(1) if m else "segregated") == "blockCoupled" else "SEG"


def _s26b_load(name: str, path: Path):
    import importlib.util
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _s26b_coupling_section(src: str) -> None:
    # the mirror pins the source: the default, the predicate, and ONE refusal in the constructor's S26 block
    flat = re.sub(r"\s+", "", re.sub(r"//[^\n]*", "", src))
    assert '"momentumPressureCoupling","segregated"' in flat, "the solver's coupling default moved: the mirror is stale"
    assert 'returnmomentumPressureCoupling_=="blockCoupled";' in flat, "s19BlockCoupled() changed: the mirror is stale"
    assert flat.count('if(!s19BlockCoupled()){FatalErrorInFunction<<"phaseClotPropertieskey`momentumPressureCoupling`="') == 1, \
        "the S26 coupling refusal is not in the solver exactly once"
    # every dictionary the generator writes for the LIVE library is accepted; the segregated ones are all on another library
    with tempfile.TemporaryDirectory(prefix="am2020-s26b-") as tmp:
        root = build_case(Path(tmp))
        live, seg_other = [], []
        for e in json.loads((root / "runs" / "matrix.json").read_text()):
            case = root / "runs" / e["child_id"]
            if e["child_id"] in YMM_STOCK_CHILDREN:      # the stock foamRun child has no phaseClotProperties: the S26 coupling key is the clot solver's
                continue
            props = (case / "constant" / "phaseClotProperties").read_text()
            if (case / "child.env").is_file():
                if s26_solver_would_refuse(props) == "SEG":
                    seg_other.append(e["child_id"])
                continue
            live.append(e["child_id"])
            assert s26_solver_would_refuse(props) is None, f"{e['child_id']}: a live child the S26 solver would refuse (segregated)"
        p = (root / "runs" / live[0] / "constant" / "phaseClotProperties").read_text()
        seg = re.sub(r"(?m)^(\s*momentumPressureCoupling\s+)blockCoupled", r"\1segregated", p)
        gone = re.sub(r"(?m)^\s*momentumPressureCoupling\s+[^;]+;[ \t]*\n", "", p)
        assert seg != p and gone != p, "the negatives did not edit the dictionary"
        assert s26_solver_would_refuse(seg) == "SEG", "a segregated live dictionary is not refused"
        assert s26_solver_would_refuse(gone) == "SEG", "a live dictionary without the key (the default, segregated) is not refused"
        print(f"   s26 solver: {len(live)} live children's dictionaries accepted; {len(seg_other)} segregated children, all on "
              f"another library (child.env); segregated and absent refused (SEG)")
    # the generator's twin, called directly: no controls edit reaches it (a live child without R3 is refused by S23, and R3
    # without blockCoupled by S19, first), so its negatives are the function's own
    cc = _s26b_load("create_cases_s26b", Path(__file__).resolve().parent / "create_cases.py")
    for label, child, why in (
            ("segregated on the live library", {"child_id": "x", "momentum_pressure_coupling": "segregated"}, "'segregated' on the live library"),
            ("the key absent on the live library", {"child_id": "x"}, "(absent: the default)"),
            ("segregated on the baseline library", {"child_id": "x", "solver_library": "baseline", "momentum_pressure_coupling": "x"}, None),
            ("segregated on s22", {"child_id": "x", "solver_library": "s22"}, None),
            ("blockCoupled on the live library", {"child_id": "x", "momentum_pressure_coupling": "blockCoupled"}, None)):
        try:
            cc.s26_coupling_refusal(child)
            got = None
        except ValueError as error:
            got = str(error)
        assert (got is None) == (why is None) and (why is None or why in got), (label, got)
        print(f"   s26 gen coupling: {label}: {'accepted' if why is None else 'refused: ...' + got[-90:]}")
    # a segregated child on the s22 library still generates (fsb_ctl_r3 is pinned to s22)
    def seg_s22(c):
        for x in c["children"]:
            if x["child_id"] == "fsb_ctl_r3":
                assert x.get("solver_library") == "s22"
                x["momentum_pressure_coupling"] = "segregated"
                for k in ("network_viscosity", "tau_v_s", "block_linear_solver", "block_solver_threads", "block_solver_reproducible"):
                    x.pop(k, None)
    rc, built, last = filtered_generation(["fsb_ctl_r3"], mutate_controls=seg_s22)
    assert rc == 0 and built == ["fsb_ctl_r3"], (rc, built, last)


def _s26b_colab_gen_section() -> None:
    def edit(cid, **kv):
        def m(c):
            for x in c["children"]:
                if x["child_id"] == cid:
                    for k, v in kv.items():
                        if v is None:
                            x.pop(k, None)
                        else:
                            x[k] = v
        return m

    def repair(pair_b):
        def m(c):
            for e in c["s25_rt1_pairs"]:
                if e["pair_id"] == "S26_RT_5a":
                    e["b"] = pair_b
        return m
    new = ["S26_RT_5a_A", "S26_RT_5a_B", "S26_RT_5a_INJ", "S26_DN_B79"]
    rc, built, last = filtered_generation(new)
    assert rc == 0 and built == new, (rc, built, last)
    negatives = (
        ("an unknown check", edit("S26_DN_B79", s26_colab_check="dry_run"), "must be one of do_nothing, restart_inject"),
        ("the factor without the check", edit("S26_RT_5a_B", s26_inject_rate_factor=2.0), "must be one of do_nothing, restart_inject"),
        ("a check on solver_library s22", edit("S26_DN_B79", solver_library="s22"), "tests the S26 build"),
        ("do_nothing with the injection factor", edit("S26_DN_B79", s26_inject_rate_factor=2.0), "is read only with s26_colab_check restart_inject"),
        ("do_nothing on the 5a series", edit("S26_RT_5a_A", s26_colab_check="do_nothing"), "is not one"),
        ("do_nothing on a plug series", edit("S26_Y81_FULL", s26_colab_check="do_nothing"), "is not one"),
        ("do_nothing with write_every_step", edit("S26_DN_B79", write_every_step=True), "write_every_step is not read by the S26 do-nothing child"),
        ("do_nothing stopping after 14 steps", edit("S26_DN_B79", stop_after_step=14), "must be 15"),
        ("do_nothing stopping after 15.0 (not an integer)", edit("S26_DN_B79", stop_after_step=15.0), "must be 15"),
        ("do_nothing whose backstop could end it first", edit("S26_DN_B79", end_time_s=0.0005), "backstop"),
        ("do_nothing without a backstop", edit("S26_DN_B79", end_time_s=None), "backstop"),
        ("do_nothing past the series horizon", edit("S26_DN_B79", end_time_s=0.01), "backstop"),
        ("do_nothing with a 1 h wall budget", edit("S26_DN_B79", wall_budget_h=1.0), "wall_budget_h in (0, 0.5]"),
        ("restart_inject without a restart", edit("S26_RT_5a_INJ", restart_from_child=None, restart_index=None), "is an RT-1 B child"),
        ("restart_inject factor 1", edit("S26_RT_5a_INJ", s26_inject_rate_factor=1.0), "must be a number > 1"),
        ("restart_inject factor 0.5", edit("S26_RT_5a_INJ", s26_inject_rate_factor=0.5), "must be a number > 1"),
        ("restart_inject factor a bool", edit("S26_RT_5a_INJ", s26_inject_rate_factor=True), "must be a number > 1"),
        ("restart_inject factor a string", edit("S26_RT_5a_INJ", s26_inject_rate_factor="2"), "must be a number > 1"),
        ("restart_inject factor nan", edit("S26_RT_5a_INJ", s26_inject_rate_factor=float("nan")), "must be a number > 1"),
        ("restart_inject from a check child", edit("S26_RT_5a_INJ", restart_from_child="S26_DN_B79"), "is itself an S26 check child"),
        ("the injection child scored as RT-1", repair("S26_RT_5a_INJ"), "is an S26 injection child"),
        ("the plain pair's B left unscored", lambda c: [c["s25_rt1_pairs"].remove(e) for e in list(c["s25_rt1_pairs"]) if e["pair_id"] == "S26_RT_5a"],
         "unscored ['S26_RT_5a_A', 'S26_RT_5a_B']"),
        ("the do-nothing child drifting from B79 (FSF parent check)", edit("S26_DN_B79", platelet_bind_rate=6.0), "differs from B79_Y_GATE"),
        ("the injection child drifting from its B", edit("S26_RT_5a_INJ", n_correctors=5), "differs from S26_RT_5a_B"),
    )
    for label, mut, why in negatives:
        rc, _b, last = filtered_generation(["S26_DN_B79"], mutate_controls=mut)
        assert rc != 0 and why in last, (label, rc, last)
        print(f"   s26 colab gen: refused, {label}: ...{last[-100:]}")


def _s26b_restart_section() -> None:
    """restart_driver.py's injection on a synthetic sibling (a full intact write at index 42), run as Allrun runs it."""
    rd = Path(__file__).resolve().parent / "restart_driver.py"
    foot = "// ************************************************************************* //\n"
    dt0 = 8.4632115533960961e-07

    def build(tmp: Path, state: str | None, spec_extra: dict, time_extra: str = "") -> Path:
        runs = tmp / "runs"
        a, b = runs / "S26_RT_5a_A", runs / "S26_RT_5a_INJ"
        for case in (a, b):
            for rel, txt in (("system/controlDict", "startFrom startTime;\nstartTime 0;\nendTime 0.0005;\n"),
                             ("constant/phaseClotProperties", "momentumPressureCoupling blockCoupled;\n")):
                (case / rel).parent.mkdir(parents=True, exist_ok=True)
                (case / rel).write_text(txt + foot)
        w = a / "3.6e-05"
        (w / "uniform").mkdir(parents=True)
        for f in ("w", "U", "p", "phiSkel"):
            (w / f).write_text("x\n" + foot)
        (w / "uniform" / "time").write_text(f"value 3.6e-05;\nname \"3.6e-05\";\nindex 42;\ndeltaT {dt0!r};\ndeltaT0 8.5e-07;\n{time_extra}" + foot)
        if state is not None:
            (w / "uniform" / "phaseClotState").write_text(state + foot)
        (a / "run-exit-code.txt").write_text("0\n")
        spec = {"child_id": b.name, "restart_from_child": a.name, "restart_index": 42, "stop_after_step": 47, "write_every_step": True}
        spec.update(spec_extra)
        (b / "child.json").write_text(json.dumps(spec))
        return b

    def run(state, spec_extra, time_extra=""):
        with tempfile.TemporaryDirectory(prefix="am2020-s26b-rd-") as td:
            b = build(Path(td), state, spec_extra, time_extra)
            r = subprocess.run([sys.executable, "-B", str(rd), "restart", str(b), "--from-child-json", str(b / "child.json"),
                                "--runs-dir", str(b.parent), "--apply"], capture_output=True, text=True)
            rec = json.loads((b / "restart.json").read_text()) if (b / "restart.json").is_file() else None
            st = (b / "3.6e-05" / "uniform" / "phaseClotState")
            return r.returncode, (r.stdout + r.stderr).strip(), rec, (st.read_text() if st.is_file() else None)
    good = "explicitDiffusionRate 24.141072359323079;\ns26ElasticRate  0;\ns23ContentV0    7.1654894978724048e-15;\n"
    inj = {"s26_colab_check": "restart_inject", "s26_inject_rate_factor": 2.0}
    code, out, rec, st = run(good, inj)
    assert code == 0 and rec and rec["s26_injected"]["factor"] == 2.0 and rec["s26_injected"]["was"] == 0.0, (code, out, rec)
    rate = 2.0 / dt0
    assert rec["s26_injected"]["rate"] == rate and rec["s26_injected"]["deltaT_N0"] == dt0, rec
    tok = re.findall(r"(?m)^\s*s26ElasticRate\s+(\S+);", st)
    assert tok == [f"{rate:.17g}"] and float(tok[0]) == rate, (tok, rate)
    assert re.findall(r"(?m)^explicitDiffusionRate\s+(\S+);", st) == ["24.141072359323079"], "the injection touched another key"
    print(f"   s26 restart: injected s26ElasticRate {tok[0]} = 2 / deltaT_42 (round-trips exactly); restart.json records it; nothing else edited")
    code, out, rec, st = run(good, {})
    assert code == 0 and "s26_injected" not in rec and re.findall(r"(?m)^\s*s26ElasticRate\s+(\S+);", st) == ["0"], (code, out)
    for label, state, extra, t_extra, why in (
            ("an S25.1 state (no s26ElasticRate)", "explicitDiffusionRate 1;\n", inj, "", "holds s26ElasticRate 0 times"),
            ("the key twice", good + "s26ElasticRate 0;\n", inj, "", "holds s26ElasticRate 2 times"),
            ("no state dictionary", None, inj, "", "is absent"),
            ("factor 1", good, {**inj, "s26_inject_rate_factor": 1.0}, "", "must be a number > 1"),
            ("factor a bool", good, {**inj, "s26_inject_rate_factor": True}, "", "must be a number > 1"),
            ("the factor without the check", good, {"s26_inject_rate_factor": 2.0}, "", "go together"),
            ("the check without the factor", good, {"s26_colab_check": "restart_inject"}, "", "go together"),
            ("a non-finite replaced value", good.replace("s26ElasticRate  0;", "s26ElasticRate  nan;"), inj, "", "is not finite")):
        code, out, rec, st = run(state, extra, t_extra)
        assert code == 4 and why in out and rec is None, (label, code, out)
        print(f"   s26 restart: refused (exit 4), {label}: ...{out[-80:]}")


def _s26b_launch_section() -> None:
    import importlib.util
    root_repo = Path(__file__).resolve().parents[3]
    nbs = importlib.util.spec_from_file_location("nbsel_s26b", root_repo / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(nbs)
    nbs.loader.exec_module(nbsel)
    cell = nbsel.launch_cell(root_repo / "notebooks" / "AM2020_main_case_colab.ipynb")
    names, fn = nbsel.notebook_names(cell), nbsel.launch_functions(cell)
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    args = (names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"])
    want = {1: ["S26_5a_B", "S26_RT_5a_A", "S26_RT_5a_B", "S26_RT_5a_INJ", "S26_DN_B79", "S26_Y81_FULL", "S26_Y81_HALF"], 2: ["S26_5a_C"]}
    for n in (1, 2):
        plan = fn["launch_plan"](84, n, *args, 1, say=lambda *_a: None, one_core=one_core)
        assert plan["only"].split() == want[n] and plan["runner_args"] == ["--mkl-threads", "1"] and plan["library"] is None, (n, plan)
    assert sorted(want[1] + want[2]) == sorted(names["BATCHES"][84][0].split()), "the two launches do not partition BATCHES[84]"
    for label, call, why in (
            ("LAUNCH 3", lambda: fn["launch_plan"](84, 3, *args, 1, say=lambda *_a: None, one_core=one_core), "has launches [1, 2]"),
            ("launch 1 with RESTART_FROM", lambda: fn["launch_plan"](84, 1, *args, 1, say=lambda *_a: None, one_core=one_core,
                                                                    restart_from="case-after-run.tar.gz"), "is a cold start"),
            ("launch 2 with RESTART_FROM", lambda: fn["launch_plan"](84, 2, *args, 1, say=lambda *_a: None, one_core=one_core,
                                                                    restart_from="case-after-run.tar.gz"), "is a cold start"),
            ("CONCURRENCY 2", lambda: fn["launch_plan"](84, 1, *args, 2, say=lambda *_a: None, one_core=one_core), "CONCURRENCY must be 1")):
        try:
            call()
            got = None
        except ValueError as error:
            got = str(error)
        assert got is not None and why in got, (label, got)
        print(f"   s26 launch: refused, {label}: ...{got[-90:]}")
    launch_filters_generate(nbsel, 84, filtered_generation)


def _s26b_great_section() -> None:
    """The S26 reader's inactive value is OpenFOAM's great (2^52), as the solver prints it, not 1e300."""
    ac = _s26b_load("assess_case_s26b", Path(__file__).resolve().parent / "assess_case.py")
    head = "PHASE_CLOT_S26_CONFIG beAccuracyEpsilon=0.01 appliedElasticBounds=elastic,be,beAccuracy loggedNotApplied=dtWave,dtKV,dtKVTangent\n"
    G = "4503599627370496"

    def line(acc, cell):
        return (f"PHASE_CLOT_DT step=1 time=6e-06 deltaT=6e-06 dtFluidCo={G} dtWave=5e-06 dtKV=3e-05 dtKVTangent=3e-05 dtCarrier={G} "
                f"dtNetDiff={G} netDiffForm=block dtMax=5e-05 dtGrowth=7.2e-06 binder=growth threads=1 dtElastic={G} elasticRateMax=0 "
                f"elasticCell=-1 elasticR=0 elasticA=0 elasticMu=0 dtBe={G} beRateMax=0 beRateCell=-1 dtBeAcc={acc} beAccCell={cell} "
                f"beAccTwoSigma=0 beAccPhiSG=0 beAccRTau=0\n")
    ok = ac.s26_report(head + line(G, -1), {})
    assert ac.S26_GREAT == float(G) and ok["gates"]["S26-DT"] == "PASS", ok
    bad = ac.s26_report(head + line("1e-05", -1), {})
    assert bad["gates"]["S26-DT"] == "FAIL", bad
    assert ok["min"]["dtBeAcc"] is None and ok["min"]["dtElastic"] is None, ok["min"]
    print("   s26 great: an inactive dtBeAcc printed as great (2^52, cell -1) PASSES S26-DT; an active one with cell -1 FAILS")


def s26_checks(only: str | None = None) -> None:
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    src = S23_SOLVER_C.read_text()
    sections = (("gen", _s26_gen_section), ("assess", lambda: _s26_assess_section(src)),
                ("compare", lambda: subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / "s26_smoke_compare.py"),
                                                    "--self-test"], check=True, stdout=subprocess.DEVNULL)),
                # solver-engineer 08b (CE rulings 2026-10-17): the coupling refusal, the Colab-only checks, the launch split
                ("coupling", lambda: _s26b_coupling_section(src)), ("colab", _s26b_colab_gen_section),
                ("restart", _s26b_restart_section), ("launch", _s26b_launch_section), ("great", _s26b_great_section),
                ("checks", lambda: subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / "s26_do_nothing_check.py"),
                                                   "--self-test"], check=True, stdout=subprocess.DEVNULL)))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S26 section named {only!r}"


ROOT_SCRIPTS_S26 = Path(__file__).resolve().parents[3] / "scripts"


# ---- S26.1 (research/designs/2026-10-18-S26.1-transient-transport-weighted-accuracy.md rev. 2 + 2.1-2.3; BATCH 85, RETIRED 2026-10-19, release cc301b39 / tag digest-0a76d996ba50) ----
# BATCH 85's children (series s261_smoke, the 7 S261_* ids) and the pair S261_RT left the live controls (DECISIONS 2026-10-19, B86); this file's checks of them are dispositioned as follows
# (case-engineer C2, docket 20261018-2300-case-y-wide-clot-nofriction/13-case-engineer.md): compare = KEEP (the S26.1 scorer and its self-test stay, run alone below); mesh, gen, settimestep =
# REDIRECTED to the s262_wideclot children (s262_checks); restart = RETIRED (the RT pair's sibling restart; the W chains restart from a tarball, s262_checks "restart").
# Run alone: python3 -B -c "import dry_run; dry_run.s261_checks('compare')"
def _s261_sub(script: str, *argv: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / script), *argv], capture_output=True, text=True)


def _s261_compare_section() -> None:
    r = _s261_sub("s261_smoke_compare.py", "--self-test")
    assert r.returncode == 0, f"s261_smoke_compare.py --self-test exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    print(f"   s261 compare: s261_smoke_compare.py --self-test exit 0 ({(r.stdout.strip().splitlines() or [''])[-1][:100]})")


def s261_checks(only: str | None = None) -> None:
    sections = (("compare", _s261_compare_section),)
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S26.1 section named {only!r}"


# ---- BATCH 86 (design research/designs/2026-10-18-case-y-wide-clot-nofriction.md rev. 2 + amendment 2.1; DECISIONS R1-R8; case-engineer C2) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s262_checks('<section>')"   (sections: compare, mesh, gen, settimestep, restart, r5pin, batch86, launch, probe, soft)
#   compare      scripts/s262_wideclot_compare.py --self-test --b85 <the returned B85 runs> (the scorer's gates and its plants), exit 0; a --b85 that does not exist is refused (the input is read).
#   mesh         scripts/check_saddle_mesh.py --series s262_wideclot on the shipped controls (replica, Euler, signed areas, centroids, the MEASURED fluid rows) with its own negatives, exit 0; the
#                "2 fluid rows" negative (the stadium shifted +0.26 um) must have been run and REFUSED (it replaces BATCH 85's gap_D0 0.145).
#   gen          the five W children generate in matrix order by the notebook's filter; the row rule (a +0.26 um shift is refused, +0.20 um generates), the interval rule (W_281's movie interval at 19 dtMax
#                refused; a legacy child copied under a NEW id at 19 dtMax refused, at 20 dtMax generates) each for ITS reason.
#   settimestep  design 4 F4: a setTimeStep function object planted in W_GATE_35's controlDict by a PATCHED copy of the generator is refused (the same patch minus the object generates); no generated
#                controlDict declares one; the solver's constructor refusal is in its source.
#   restart      the W chain's restart path, as the runner stages it: a synthetic session-1 tarball of W_281 (a full write, a movie frame, a later full write), restart_driver.extract_from_tarball +
#                choose + restart: the LATEST full write is chosen, frames are skipped, startTime is written; four refusals.
#   r5pin        CE ruling R5 held INDEPENDENTLY of the generator: the legacy map's count (44) and canonical sha (51abe88f...) recomputed from the generator's table and compared with the literals here;
#                every pinned sha equals the written controlDict; the table/count/sha edited CONSISTENTLY in a patched generator copy is REFUSED by this check (and, for a same-count edit, ACCEPTED by the generator).
#   batch86      the newest batch is 86; the five W children carry their pre-registration (design section 8, amendment 2.1, ruling R1) and the failing-run and source keys, with negatives.
#   launch       the notebook's own filter of launches 1, 3, 4 and 6 generates by itself in the notebook's order; each launch's exact argv (the notebook's launch_plan) is pinned.
#   probe        S28 R5 (launch 4, W_RS_281), on the REAL S27 tarball (preflight/20261020-190936; -190942, W_35's, is the wrong tarball of a negative): the probe equals its source in every generated file but the controlDict's step stop and wall
#                budget (and child.json); restart_driver.extract_from_tarball stages the source child under the probe's name; the restart's chosen write is at restart_source_index = the source log's last step. The S27 tarball is the
#                OLD release's: restart probes of the old release belong to tag digest-bef320a93a61 and are not launchable on this one, so the dictionary comparison is a NEGATIVE: the driver refuses W_RS_281 on EXACTLY
#                ['constant/phaseClotProperties', 'system/fvSolution'] (S33's nuPore line and H/HFinal solver entries) and on nothing else (any other differing file fails the section); with those two ACCEPTED explicitly the restart applies on a
#                copy and the step watcher reads stop_after_step = index + 50; each planted defect (a physics key, a physics function object, the index, the wrong tarball) is refused with its own exit code, a dictionary defect ADDING its file to the two.
#                The parts that read the returned runs print "SKIPPED (returned run absent): <name>" when the run is absent (counted; main() prints the count and the names).
#   soft         design 2026-10-21-case-w281-soft.md (rev. 2 + 2.1), the 10x softer W_281_SOFT (launch 6): it equals W_281 in every generated file but child.json and phaseClotProperties, which differ in exactly G, E1, E2
#                (4.16, 8.32, 8.32 against 41.6, 83.2, 83.2); the series prices at 6.436 GiB (cap 8.0) and the child at 2.726 GiB (cap 3.0); its expectation holds section 4 and amendment 2.1 VERBATIM from the
#                design; each wide_soft_parent_check refusal fires on its own reason (a drive, a rupture key, a missing key, E1 alone, E1 = E2 not a tenth, a price_basis below the parent's, a copy that breaks the 8.0 GiB cap),
#                and each guard is shown to fail when disabled in a patched generator copy.
B85_RUNS_REL = "20261018-194830-am2020-main-case/case-after-run-AM2020_planar_mural_detachment/runs"      # under PREFLIGHT_ROOT
S262_REPO = ROOT_SCRIPTS_S26.parent
# Returned runs (read-only evidence) live under PREFLIGHT_ROOT. A sub-section that needs a REAL returned run which is absent does not fail: it prints one
# `SKIPPED (returned run absent): <name>` line and is counted in RETURNED_RUN_SKIPPED (main() prints the count and the names at its end); what it can check
# without the run still runs. The convention of scripts/check_restart_driver.py (its D75 tarball). A run that IS present is checked exactly as before.
PREFLIGHT_ROOT = S262_REPO / "preflight"
RETURNED_RUN_SKIPPED: list = []


def returned_run_absent(name: str, *paths: Path) -> bool:
    """True, with the one SKIPPED line printed and `name` counted, when any of the returned-run `paths` a sub-section reads is absent."""
    if all(p.exists() for p in paths):
        return False
    RETURNED_RUN_SKIPPED.append(name)
    print(f"SKIPPED (returned run absent): {name}")
    return True


# The restart probes of the OLD release (S27 W_RS_281, S29 MCA_RS_A/B) belong to tag digest-bef320a93a61 and are NOT launchable on this one: release S33 added the nuPore line to
# constant/phaseClotProperties and the H and HFinal solver entries to system/fvSolution, and restart_driver.compare_dictionaries refuses a regenerated case that differs from the
# session that wrote the source. Their comparison with the REAL pre-S33 tarball is therefore a NEGATIVE: exactly these two files differ, and no other.
OLD_RELEASE_PROBE_DIFF = ["constant/phaseClotProperties", "system/fvSolution"]
OLD_RELEASE_NOTE = "restart probes of the old release belong to tag digest-bef320a93a61 and are not launchable on this one"
S262_CHILDREN = ["W_GATE_35", "W_GATE_281", "W_DRY_35", "W_DRY_281", "W_281"]      # W_35 (launch 2) was removed from the controls 2026-10-21 (design 2026-10-21-case-w281-soft.md C1)
S262_PROBES = ["W_RS_281"]           # S28 R5: the restart probe (BATCH 86 launch 4), after the five; its pre-registration is the S28 design's, checked by _s262_probe_section (W_RS_35, launch 5, was removed 2026-10-21)
S262_SOFT = ["W_281_SOFT"]           # design 2026-10-21-case-w281-soft.md: the 10x softer W_281 (launch 6), last in the matrix; its pre-registration is that design's section 4 + amendment 2.1, checked by _s262_soft_section
SOFT_DESIGN = "research/designs/2026-10-21-case-w281-soft.md"
# R5, held here independently of create_cases.py (the generator's own constants could be edited together with its table and its sha): the closed set of 44 legacy ids and the sha256 of their canonical map.
R5_LEGACY_COUNT = 44
R5_LEGACY_MAP_SHA256 = "51abe88fdb6b6333180ab9403c6f9672d1ebd367c8fb8821f53ea2b3704a3971"
R5_NAMES = ("INTERVAL_LEGACY_CONTROLDICT_SHA256", "INTERVAL_LEGACY_COUNT", "INTERVAL_LEGACY_MAP_SHA256")


def r5_pin_defects(generator_text: str) -> list:
    """The defects of a generator's R5 legacy map against the pin held in THIS file: the table is read from the source with ast.literal_eval (never executed), its count and its canonical-json sha256
    (sorted keys, compact separators) are RECOMPUTED, and the generator's own COUNT and MAP_SHA256 constants must equal this file's. [] = the generator holds exactly the ruled closed set."""
    import ast
    import hashlib
    found, defects = {}, []
    for node in ast.parse(generator_text).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) and node.targets[0].id in R5_NAMES:
            try:
                found[node.targets[0].id] = ast.literal_eval(node.value)
            except ValueError:
                defects.append(f"{node.targets[0].id} is not a literal")
    for name in R5_NAMES:
        if name not in found:
            defects.append(f"{name} is absent or not a literal")
    if defects:
        return defects
    table = found[R5_NAMES[0]]
    if len(table) != R5_LEGACY_COUNT:
        defects.append(f"the table holds {len(table)} ids, the ruled closed set holds {R5_LEGACY_COUNT}")
    got = hashlib.sha256(json.dumps(table, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if got != R5_LEGACY_MAP_SHA256:
        defects.append(f"the table's canonical sha256 {got} != the ruled {R5_LEGACY_MAP_SHA256}")
    if found[R5_NAMES[1]] != R5_LEGACY_COUNT:
        defects.append(f"INTERVAL_LEGACY_COUNT is {found[R5_NAMES[1]]!r}, the ruled count is {R5_LEGACY_COUNT}")
    if found[R5_NAMES[2]] != R5_LEGACY_MAP_SHA256:
        defects.append(f"INTERVAL_LEGACY_MAP_SHA256 is {found[R5_NAMES[2]]!r}, the ruled sha is {R5_LEGACY_MAP_SHA256}")
    return defects


def _s262_compare_section() -> None:
    b85 = PREFLIGHT_ROOT / B85_RUNS_REL
    last = "not run: the B85 runs are absent"
    if not returned_run_absent("s262 compare: scorer self-test on the returned B85 runs (run 20261018-194830)", b85 / "S261_S1"):
        r = _s261_sub("s262_wideclot_compare.py", "--self-test", "--b85", str(b85))
        assert r.returncode == 0, f"s262_wideclot_compare.py --self-test exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
        last = (r.stdout.strip().splitlines() or [""])[-1]
        assert last == "SELF-TEST: PASS", f"s262_wideclot_compare.py --self-test did not end PASS: {last!r}"
    # the --b85 input is read: a directory that holds no B85 runs must not pass
    with tempfile.TemporaryDirectory(prefix="am2020-s262-b85-") as tmp:
        bad = _s261_sub("s262_wideclot_compare.py", "--self-test", "--b85", tmp)
    assert bad.returncode != 0 and "pass --b85 RUNS" in bad.stdout, f"s262_wideclot_compare.py --self-test did not fail on the missing B85 logs with an empty --b85 directory: {bad.stdout[-200:]}"
    print(f"   s262 compare: s262_wideclot_compare.py --self-test --b85 <B85 runs> {'exit 0 (' + last + ')' if last == 'SELF-TEST: PASS' else last}; an empty --b85 directory exits {bad.returncode}")


def _s262_mesh_section() -> None:
    r = _s261_sub("check_saddle_mesh.py", "--series", "s262_wideclot")
    assert r.returncode == 0, f"check_saddle_mesh.py --series s262_wideclot exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    neg = [ln for ln in r.stdout.splitlines() if ln.strip().startswith("NEGATIVE")]
    assert len(neg) >= 5 and all("REFUSED" in ln and "ACCEPTED" not in ln for ln in neg), f"a negative of check_saddle_mesh.py was not REFUSED: {neg}"
    # the row rule is a gate that can fail: the script's own 2-fluid-rows negative must have been run and refused
    two = [ln for ln in neg if "2 fluid rows" in ln]
    assert len(two) == 1 and "REFUSED" in two[0], f"check_saddle_mesh.py ran no '2 fluid rows' negative that was REFUSED: {neg}"
    # the retired default series is refused, not silently run
    old = _s261_sub("check_saddle_mesh.py")
    assert old.returncode == 2, f"check_saddle_mesh.py with its default series exits {old.returncode}, expected 2 (s261_smoke is retired)"
    print(f"   s262 mesh: check_saddle_mesh.py --series s262_wideclot exit 0, {len(neg)} negatives REFUSED, '2 fluid rows' among them ({(r.stdout.strip().splitlines() or [''])[-1][:40]}); the retired default series exits 2")


def _s262_gen_section() -> None:
    D0 = 5.833333333333333e-05          # y_gate.geometry_sim.D0_m of the series (read back below)

    def shift_um(um):
        def m(c):
            s_ = c["series"]["s262_wideclot"]
            assert abs(s_["y_gate"]["geometry_sim"]["D0_m"] - D0) < 1e-12, s_["y_gate"]["geometry_sim"]["D0_m"]
            s_["clot_override"]["shift_D0"] += um * 1e-6 / D0
        return m

    def w281_movie_interval(k):
        def m(c):
            w = next(x for x in c["children"] if x["child_id"] == "W_281")
            w["write_schedule"]["movie"][0][2] = k * 5e-5
            w["write_schedule"]["movie"][0][1] = 0.038                  # the window edges stay on the new grid
            w["write_schedule"]["movie"][1][0] = 0.038
        return m

    def legacy_copy(k):
        def m(c):
            import copy
            src = next(x for x in c["children"] if x["child_id"] == "em76_G4_s18")
            n = copy.deepcopy(src)
            n["child_id"], n["write_interval_s"] = "NEG_R3_COPY", k * 5e-5
            c["children"].append(n)
            c["series"][n["series"]]["children"] += 1
        return m
    rc, built, last = filtered_generation(S262_CHILDREN)
    assert rc == 0 and built == S262_CHILDREN, (rc, built, last)
    print(f"   s262 gen: the 5 W children generate in matrix order ({last[:60]})")
    rc, built, last = filtered_generation(["W_DRY_35"], mutate_controls=shift_um(0.20))
    assert rc == 0 and built == ["W_DRY_35"], ("the clot shifted +0.20 um still leaves 3 fluid rows", rc, built, last)
    print(f"   s262 gen: the stadium shifted +0.20 um (3 rows kept, below the +0.2534 um threshold) generates ({last[:50]})")
    for label, flt, mut, why in (
            ("the stadium shifted +0.26 um toward the upper wall (2 fluid rows: the contour gap leaves no room for 3)", ["W_DRY_35"], shift_um(0.26), "leaves no room for 3 fluid rows"),
            ("W_281's movie interval at 19 dtMax (R3, on a real entry)", ["W_281"], w281_movie_interval(19), "movieSet0 writes every 0.00095 s = 19.000 dtMax"),
            ("a legacy child (em76_G4_s18) copied under a NEW id at 19 dtMax (R3: the exemption is the id AND the bytes)", ["NEG_R3_COPY"], legacy_copy(19),
             "NEG_R3_COPY: main writer writeInterval writes every 0.00095 s = 19.000 dtMax")):
        rc, _b, last = filtered_generation(flt, mutate_controls=mut)
        assert rc != 0 and why in last, (label, rc, last)
        print(f"   s262 gen: refused, {label}: ...{last[-90:]}")
    rc, built, last = filtered_generation(["NEG_R3_COPY"], mutate_controls=legacy_copy(20))
    assert rc == 0 and built == ["NEG_R3_COPY"], ("the same copy at 20 dtMax generates (the refusal above is the interval, not the copy)", rc, built, last)
    print(f"   s262 gen: the same legacy copy at 20 dtMax generates ({last[:50]})")
    # verification 14 (low defect): a negative just below the floor, so a widened INTERVAL_TOL_S cannot pass unseen
    rc, _b, last = filtered_generation(["NEG_R3_COPY"], mutate_controls=legacy_copy(19.99))
    assert rc != 0 and "19.990 dtMax" in last, ("19.99 dtMax must be refused by the floor", rc, last)
    print(f"   s262 gen: refused, a legacy copy at 19.99 dtMax: ...{last[-70:]}")
    rc, built, last = filtered_generation(["NEG_R3_COPY"], mutate_controls=legacy_copy(19.99),
                                          patch_generator=("INTERVAL_TOL_S = 1e-9", "INTERVAL_TOL_S = 2e-5"))
    assert rc == 0 and built == ["NEG_R3_COPY"], ("with the tolerance widened to 2e-5 s the 19.99 copy must generate, else this negative tests nothing", rc, built, last)
    print("   s262 gen: can fail: with INTERVAL_TOL_S widened to 2e-5 s, the 19.99 dtMax copy is ACCEPTED")

    # rev. 2.2 (CE 2026-10-19): the per-child output cap is 3.0 GiB; both cap refusals are exercised, each for its reason
    def cap(v):
        def m(c):
            c["series"]["s262_wideclot"]["y_gate"]["wide"]["output"]["child_cap_gib"] = v
        return m
    for label, v, why in (("a configured per-child cap of 3.1 GiB (above the CE's 3.0)", 3.1, "exceed the CE's 3.0 per child"),
                          ("a per-child cap of 2.0 GiB, below the priced output of W_281 (2.431) and W_281_SOFT (2.726); the first refused is named", 2.0, "GiB per-child")):
        rc, _b, last = filtered_generation(["W_281"], mutate_controls=cap(v))
        assert rc != 0 and why in last, (label, rc, last)
        print(f"   s262 gen: refused, {label}: ...{last[-80:]}")

    # docket 20261019-1345 (B86 launches 2-3 died at start-up): stopAtClockTime's stopTime is an INTEGER in OpenFOAM 13, so a
    # wall budget that is not a whole number of seconds is refused at generation, and a whole one is written as an integer
    def budget(h):
        def m(c):
            # W_281_SOFT is W_281 with one variable (wide_soft_parent_check): the parent's budget is edited together with the soft child's,
            # so the refusal that fires is the whole-second one, not the parent-equality one
            for cid in ("W_281", "W_281_SOFT"):
                next(x for x in c["children"] if x["child_id"] == cid)["wall_budget_h"] = h
        return m
    rc, _b, last = filtered_generation(["W_281"], mutate_controls=budget(9.7222))
    assert rc != 0 and "not a whole number of seconds" in last, ("9.7222 h = 34999.92 s must be refused", rc, last)
    print(f"   s262 gen: refused, W_281 at wall_budget_h 9.7222 (34999.92 s): ...{last[-90:]}")

    # the same class: a corrector count is an OpenFOAM label, and int() used to truncate a fraction (1.5 -> 1) unseen
    def count(v):
        def m(c):
            next(x for x in c["children"] if x["child_id"] == "W_DRY_35")["n_correctors"] = v
        return m
    rc, _b, last = filtered_generation(["W_DRY_35"], mutate_controls=count(1.5))
    assert rc != 0 and "n_correctors 1.5 must be a whole number" in last, ("n_correctors 1.5 must be refused, not truncated", rc, last)
    print(f"   s262 gen: refused, W_DRY_35 at n_correctors 1.5 (no silent truncation): ...{last[-70:]}")


def _s262_settimestep_section() -> None:
    anchor = '''    replace_entry(control, "writeControl", want_wc)
    replace_entry(control, "writeInterval", 1 if every else wi)
    replace_entry(control, "endTime", et)
    replace_entry(control, "purgeWrite", want_pw)
'''
    plant = '''    control.write_text(control.read_text().replace("functions\\n{\\n", "functions\\n{\\n    stepSetter\\n    {\\n        type            setTimeStep;\\n    }\\n", 1))
'''
    noop = '''    control.write_text(control.read_text().replace("functions\\n{\\n", "functions\\n{\\n", 1))
'''
    rc, built, last = filtered_generation(["W_GATE_35"], patch_generator=(anchor, anchor + noop))
    assert rc == 0 and built == ["W_GATE_35"], ("the patched generator WITHOUT the object must still generate", rc, built, last)
    rc, _b, last = filtered_generation(["W_GATE_35"], patch_generator=(anchor, anchor + plant))
    assert rc != 0 and "declares a setTimeStep function object" in last and "design 4, F4" in last, (rc, last)
    print(f"   s262 settimestep: refused, a setTimeStep function object planted in W_GATE_35's controlDict: ...{last[-110:]}; the same patch minus the object generates")
    # no generated controlDict of the 70 children declares one, and the solver refuses one in its constructor (the source pin; the C++ is not run here)
    with tempfile.TemporaryDirectory(prefix="am2020-s262-st-") as tmp:
        root = build_case(Path(tmp))
        bad = [p.parent.parent.name for p in (root / "runs").glob("*/system/controlDict") if "setTimeStep" in p.read_text()]
        assert not bad, f"controlDicts declare a setTimeStep function object: {bad}"
    flat = re.sub(r"\s+", "", re.sub(r"//[^\n]*", "", S23_SOLVER_C.read_text()))
    assert flat.count("if(dtBoundKernel::timeStepSetter(typeS261)){FatalErrorInFunction<<") == 1, "the solver's setTimeStep refusal is not in its constructor exactly once"
    assert flat.count("S26.1:itsetsdeltaTdirectlyandbypassesthedt") == 1, "the solver's setTimeStep refusal text moved"
    print("   s262 settimestep: no generated controlDict declares one; the solver constructor refuses the type exactly once")


def _s262_restart_section(driver: Path | None = None) -> None:
    """The W chains' restart (RESTART_OPTIONAL 86: launches 3 and 6): session 2 is `--restart-from <session 1's case-after-run tarball>`, which the runner stages with restart_driver.extract_from_tarball +
    choose (run_main_case_colab.stage_restart) and Allrun applies with restart_driver.restart on the REGENERATED case. The session-1 write is synthetic (a full write at 0.05, a movie FRAME at 0.054 -
    the movieSet0 objects, no w and no uniform/time -, a later full write at 0.0612 = the wall-budget writeNow); the dictionaries are the generator's real W_281. Replaces BATCH 85's sibling restart of the RT pair."""
    import importlib.util
    import tarfile
    rd_path = driver or Path(__file__).resolve().parent / "restart_driver.py"       # `driver`: a docket probe runs the section against a patched copy
    spec_ = importlib.util.spec_from_file_location("restart_driver_c2", rd_path)
    rd = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(rd)
    foot = "// ************************************************************************* //\n"

    def write_time(root: Path, name: str, files, index=None) -> None:
        d = root / name
        d.mkdir(parents=True)
        for f in files:
            (d / f).write_text("x\n" + foot)
        if index is not None:
            (d / "uniform").mkdir()
            (d / "uniform" / "time").write_text(f"value {name};\nname \"{name}\";\nindex {index};\ndeltaT 5e-05;\ndeltaT0 5e-05;\n" + foot)
    with tempfile.TemporaryDirectory(prefix="am2020-s262-rt-") as tmp:
        pristine = build_case(Path(tmp))
        movie = ["U", "p", "q", "thetaC", "thetaH", "Vs", "clotDrag", "poroPerm", "Gfield"]       # the movieSet0 objects of W_281 (read back below)
        ctl = (pristine / "runs" / "W_281" / "system" / "controlDict").read_text()
        assert re.search(r"objects\s+\(q thetaC thetaH Vs U p clotDrag poroPerm Gfield\);", ctl), "W_281's movieSet0 objects changed"
        full = ["w", "U", "p", "phiSkel"]

        def session1(*, full_dirs=((("0.05"), 1000), ("0.0612", 1224)), frames=("0.054",), edit=None, end_over=None):
            s1 = Path(tempfile.mkdtemp(prefix="s1-", dir=tmp))
            case = s1 / "runs" / "W_281"
            shutil.copytree(pristine / "runs" / "W_281", case)
            for name, index in full_dirs:
                write_time(case, name, full, index)
            for name in frames:
                write_time(case, name, movie)
            (case / "log.phaseClotAxisymmetricFluid").write_text("PHASE_CLOT_S34_CONFIG synthetic session-1 log: the state is of this release\n")      # restart_driver.s34_state_refusal reads the release of a state from the log it was written under; no log = undecided = refused
            if edit:
                edit(case)
            tar = s1 / "case-after-run-AM2020_planar_mural_detachment.tar.gz"
            with tarfile.open(tar, "w:gz") as tf:
                tf.add(s1 / "runs", arcname="case-after-run-AM2020_planar_mural_detachment/runs")
            return tar, case

        def stage_and_restart(tar, *, regenerated_edit=None):
            dest = Path(tempfile.mkdtemp(prefix="dest-", dir=tmp))
            ex = rd.extract_from_tarball(tar, ["W_281"], dest)
            chosen = rd.choose(dest / "W_281")[0].name
            regen = Path(tempfile.mkdtemp(prefix="regen-", dir=tmp)) / "W_281"
            shutil.copytree(pristine / "runs" / "W_281", regen)
            if regenerated_edit:
                regenerated_edit(regen)
            rec = rd.restart(regen, dest / "W_281", apply=True)
            return ex, chosen, rec, regen
        tar, _case = session1()
        ex, chosen, rec, regen = stage_and_restart(tar)
        assert ex["children"] == {"W_281": ["0.05", "0.0612"]}, ex["children"]      # the frame 0.054 holds no w: not extracted
        assert chosen == "0.0612" and rec["chosen"] == "0.0612" and rec["chosen_index"] == 1224 and rec["in_place"] is False and rec["sha256"], (chosen, rec)
        c2 = (regen / "system" / "controlDict").read_text()
        assert re.search(r"(?m)^startFrom\s+startTime;", c2) and re.search(r"(?m)^startTime\s+0\.0612;", c2), "session 2's controlDict does not start from the last full write"
        assert (regen / "0.0612" / "w").is_file() and not (regen / "0.054").exists(), "the restart copied the wrong directory"
        print(f"   s262 restart: W_281 session 2 restarts from the LATEST full write 0.0612 (the frame 0.054 skipped, not extracted), startTime 0.0612, restart.json sha256 recorded")
        # the full write BEFORE a later frame is the choice when the frame is the last directory (a session that stopped between writes)
        tar, _case = session1(full_dirs=((("0.05"), 1000),), frames=("0.054", "0.057"))
        _ex, chosen, _rec, _regen = stage_and_restart(tar)
        assert chosen == "0.05", chosen
        print("   s262 restart: with frames after the last full write, the restart point is still the last full write 0.05")
        for label, kw, regen_edit, want_code, why in (
                ("a session that left only frames (no full write)", dict(full_dirs=()), None, 2, "holds no full write"),
                ("the full write is cut off (no closing footer)", dict(full_dirs=((("0.05"), 1000),), frames=(),
                                                                       edit=lambda c: (c / "0.05" / "U").write_text("x\n")), None, 2, "no full intact write"),
                ("the last full write is not before endTime (nothing to run)", dict(full_dirs=((("0.12005"), 2401),), frames=()), None, 4, "is not before endTime"),
                ("the regenerated case differs from the session that wrote the write (other dictionaries)", dict(), lambda r: (r / "constant" / "phaseClotProperties").write_text(
                    (r / "constant" / "phaseClotProperties").read_text() + "\n// edited\nsessionEdited 1;\n"), 3, "another experiment")):
            tar, _case = session1(**kw)
            try:
                stage_and_restart(tar, regenerated_edit=regen_edit)
            except rd.RestartError as error:
                assert error.code == want_code and why in str(error), (label, error.code, str(error)[:200])
                print(f"   s262 restart: refused (code {error.code}), {label}: ...{str(error)[-70:]}")
                continue
            raise AssertionError(f"accepted: {label}")


def _s262_r5pin_section() -> None:
    gen_path = Path(__file__).resolve().parent / "create_cases.py"
    gtext = gen_path.read_text()
    assert r5_pin_defects(gtext) == [], r5_pin_defects(gtext)
    import ast
    import hashlib
    table_node = [n for n in ast.parse(gtext).body if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) and n.targets[0].id == R5_NAMES[0]][0]
    table = ast.literal_eval(table_node.value)
    # the pin is of WRITTEN bytes: every pinned id's generated controlDict hashes to its entry
    with tempfile.TemporaryDirectory(prefix="am2020-r5-") as tmp:
        root = build_case(Path(tmp))
        bad = [i for i, s in table.items() if hashlib.sha256((root / "runs" / i / "system" / "controlDict").read_bytes()).hexdigest() != s]
        assert not bad, f"pinned ids whose written controlDict differs from the pin: {bad}"
        unpinned_adaptive = [c for c in sorted(p.name for p in (root / "runs").iterdir() if (p / "child.json").is_file())
                             if c not in table and not c.startswith("W_") and
                             re.search(r"\badjustableRunTime\b", re.sub(r"//[^\n]*", "", (root / "runs" / c / "system" / "controlDict").read_text())) and
                             c not in ("B76_OFF_A",)]
    print(f"   s262 r5pin: the generator's table holds {len(table)} ids, canonical sha256 {R5_LEGACY_MAP_SHA256[:12]}... recomputed here; every pinned id's written controlDict hashes to its pin")

    def with_edit(text, old, new, n=1):
        assert text.count(old) == n, (old[:60], text.count(old))
        return text.replace(old, new)
    first_id = next(iter(table))
    some_sha = "a" * 64
    plain = [
        ("the count edited alone (45), table and sha unchanged", with_edit(gtext, "INTERVAL_LEGACY_COUNT = 44\n", "INTERVAL_LEGACY_COUNT = 45\n"), "INTERVAL_LEGACY_COUNT is 45"),
        ("one hex digit of one pin edited (table only)", with_edit(gtext, f'"{first_id}": "{table[first_id]}"', f'"{first_id}": "{table[first_id][:-1]}{"0" if table[first_id][-1] != "0" else "1"}"', 1), "canonical sha256"),
        ("the generator's own map sha edited alone", with_edit(gtext, f'INTERVAL_LEGACY_MAP_SHA256 = "{R5_LEGACY_MAP_SHA256}"', 'INTERVAL_LEGACY_MAP_SHA256 = "' + "0" * 64 + '"'), "INTERVAL_LEGACY_MAP_SHA256 is"),
    ]
    for label, text, why in plain:
        d = r5_pin_defects(text)
        assert d and any(why in x for x in d), (label, d)
        print(f"   s262 r5pin: refused, {label}: {d[0][:100]}")

    def consistent(new_table):
        """the tuple, the count and the generator's OWN sha all edited consistently (what a single edit of create_cases.py can do)"""
        body = "INTERVAL_LEGACY_CONTROLDICT_SHA256 = {\n" + "".join(f'    "{i}": "{s}",\n' for i, s in new_table.items()) + "}\n"
        a = gtext.index("INTERVAL_LEGACY_CONTROLDICT_SHA256 = {")
        b = gtext.index("}\n", a) + 2
        t = gtext[:a] + body + gtext[b:]
        t = with_edit(t, "INTERVAL_LEGACY_COUNT = 44\n", f"INTERVAL_LEGACY_COUNT = {len(new_table)}\n")
        newsha = hashlib.sha256(json.dumps(new_table, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        return with_edit(t, f'INTERVAL_LEGACY_MAP_SHA256 = "{R5_LEGACY_MAP_SHA256}"', f'INTERVAL_LEGACY_MAP_SHA256 = "{newsha}"')
    # the generator's own pin check accepts a consistent edit: prove the premise, then that THIS check refuses it
    import copy
    grown = dict(table)
    grown["RT_5a_A"] = some_sha
    shrunk = {i: s for i, s in table.items() if i != first_id}
    renamed = {("em76_G4_s18x" if i == first_id else i): s for i, s in table.items()}
    for label, new in (("a 45th id (RT_5a_A) with the count 45 and the sha recomputed", grown),
                       (f"{first_id} taken away with the count 43 and the sha recomputed", shrunk),
                       (f"{first_id} renamed with the count and the sha recomputed", renamed)):
        patched = consistent(new)
        d = r5_pin_defects(patched)
        assert d, (label, "a consistent edit of the tuple, the count and the sha was ACCEPTED")
        print(f"   s262 r5pin: refused, {label}: {d[0][:100]}")
    # the strongest case: a same-count edit that the GENERATOR ACCEPTS. em78_id's end_time_s is edited in the controls (a different historical configuration), its new written-controlDict sha is
    # read from the generator's own refusal, and that sha is written into the pin with the sha recomputed: create_cases.py generates it, this check refuses the patched copy.
    leaf_id = "em78_id"           # a child no sibling or parent check of the generator ties to its neighbours on end_time_s
    assert leaf_id in table, leaf_id
    def edit_interval(c):
        x = next(x for x in c["children"] if x["child_id"] == leaf_id)
        x["end_time_s"] = x.get("end_time_s", c["series"][x["series"]]["end_time_s"]) * 0.99       # a key the parent checks name as free (end_time_s), shortened (a child may shorten its run); the written endTime changes
    rc, _b, last = filtered_generation([leaf_id], mutate_controls=edit_interval)
    m = re.search(r"written controlDict sha256 ([0-9a-f]{64}) != the pinned ([0-9a-f]{64})", last)
    assert rc != 0 and m and m.group(2) == table[leaf_id], (rc, last)
    new_table = dict(table)
    new_table[leaf_id] = m.group(1)
    patched = consistent(new_table)
    assert len(new_table) == R5_LEGACY_COUNT, "same count"
    rc, built, last = filtered_generation([leaf_id], mutate_controls=edit_interval, patch_generator=(gtext, patched))
    assert rc == 0 and built == [leaf_id], ("premise: the generator ACCEPTS the consistently edited pin", rc, built, last)
    d = r5_pin_defects(patched)
    assert d and any("canonical sha256" in x for x in d) and any("INTERVAL_LEGACY_MAP_SHA256 is" in x for x in d), d
    print(f"   s262 r5pin: a same-count consistent edit (the pin of {leaf_id} replaced by its edited dictionary's sha, the generator's own sha recomputed) is ACCEPTED by create_cases.py "
          f"({last[:44]}) and REFUSED by this check: {d[0][:80]}")


def b86_expectation_defects(controls: dict, decisions_text: str | None = None) -> list:
    """The six W children of the controls against the pre-registration they must carry (BATCH 86 rev. 2 + 2.1): in series order, each with the three verbatim blocks of its `expectation` (design section 8,
    amendment 2.1, ruling R1 - the headers and R1's own sentences), a non-empty `_what_a_failing_run_looks_like` and `_every_number_and_its_source`. When the docket's DECISIONS text is given, the ruling R1
    block of it must be a substring of every expectation (verbatim)."""
    defects = []
    kids = {c["child_id"]: c for c in controls["children"] if c.get("series") == "s262_wideclot" and "restart_source_child" not in c and c["child_id"] not in S262_SOFT}      # the restart probes carry the S28 design's pre-registration (_s262_probe_section), the soft child the soft design's (_s262_soft_section)
    if list(kids) != S262_CHILDREN:
        defects.append(f"the s262_wideclot children are {list(kids)}, expected {S262_CHILDREN} in this order")
    heads = ("===== DESIGN SECTION 8 (verbatim) =====", "===== AMENDMENT REV. 2.1 (verbatim) =====", "===== CE RULING R1 (verbatim, DECISIONS 2026-10-19) =====")
    r1_pins = ("**R1. Classes 1, 2 and 1c presume contact.**", "the scorer's `seated` now requires `ever_contact`", "physics 04 L46", "nocontact_parent_clog_is_5")
    r1_block = None
    if decisions_text:
        a = decisions_text.index("**R1. Classes 1, 2 and 1c presume contact.**")
        b = decisions_text.index("**R2.", a)
        r1_block = decisions_text[a:b].strip()
    for cid, c in kids.items():
        e = c.get("expectation", "")
        for h in heads:
            if h not in e:
                defects.append(f"{cid}: expectation lacks the block {h!r}")
        for p in r1_pins:
            if p not in e:
                defects.append(f"{cid}: expectation lacks the R1 text {p!r}")
        if r1_block and r1_block not in e:
            defects.append(f"{cid}: expectation does not hold ruling R1 verbatim from DECISIONS")
        for k in ("_what_a_failing_run_looks_like", "_every_number_and_its_source"):
            if not c.get(k):
                defects.append(f"{cid}: {k} is empty or absent")
    return defects


def _s262_batch86_section() -> None:
    import importlib.util
    import copy
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    sp = importlib.util.spec_from_file_location("nbsel_b86", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    batch, batches = nbsel.parse(nbsel.source_of(nbp))
    assert batch == max(batches) and 91 in batches and 86 in batches, (batch, max(batches))      # BATCH 91 (the flat-fork tip-tear series) is read by its number, not as the newest (92, the fixed-dt probe, is; 90, 89, 88, 87 before 91); BATCH 86 stays in the notebook and its checks run unchanged
    assert 85 not in nbsel.notebook_names(nbsel.launch_cell(nbp))["LAUNCHES"], "BATCH 85 is retired: it must not be launchable"
    assert batches[86].split() == S262_CHILDREN + S262_PROBES + S262_SOFT, batches[86]
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    dec = S262_REPO / "research" / "investigations" / "20261018-2300-case-y-wide-clot-nofriction" / "DECISIONS.md"
    dtext = dec.read_text() if dec.is_file() else None
    assert dtext is not None, f"the docket DECISIONS is absent: {dec}"
    assert b86_expectation_defects(controls, dtext) == [], b86_expectation_defects(controls, dtext)
    assert not any(c["child_id"].startswith("S261_") for c in controls["children"]) and "s261_smoke" not in controls["series"], "a retired S261 child or series is back in the controls"
    print(f"   s262 batch86: the newest batch is {batch}; BATCH 85 is not launchable; the five W children carry design section 8, amendment 2.1 and ruling R1 (verbatim against DECISIONS), "
          f"the failing-run and source keys")
    w = [c for c in controls["children"] if c["child_id"] == "W_281"][0]

    def mutated(fn):
        c = copy.deepcopy(controls)
        fn(c)
        return c
    for label, fn, why in (
            ("R1 removed from W_281's expectation", lambda c: [x.update(expectation=x["expectation"].replace("**R1. Classes 1, 2 and 1c presume contact.**", "**R1.**")) for x in c["children"] if x["child_id"] == "W_281"], "W_281: expectation lacks the R1 text"),
            ("the amendment block removed from W_DRY_35", lambda c: [x.update(expectation=x["expectation"].replace("===== AMENDMENT REV. 2.1 (verbatim) =====", "")) for x in c["children"] if x["child_id"] == "W_DRY_35"], "W_DRY_35: expectation lacks the block"),
            ("W_GATE_281's failing-run key emptied", lambda c: [x.update(_what_a_failing_run_looks_like="") for x in c["children"] if x["child_id"] == "W_GATE_281"], "W_GATE_281: _what_a_failing_run_looks_like is empty"),
            ("W_DRY_281's source key removed", lambda c: [x.pop("_every_number_and_its_source") for x in c["children"] if x["child_id"] == "W_DRY_281"], "W_DRY_281: _every_number_and_its_source is empty"),
            ("W_GATE_35 removed", lambda c: c.update(children=[x for x in c["children"] if x["child_id"] != "W_GATE_35"]), "the s262_wideclot children are"),
            ("R1's text altered by one word in W_DRY_281 (verbatim check against DECISIONS)", lambda c: [x.update(expectation=x["expectation"].replace("What changed", "What was changed")) for x in c["children"] if x["child_id"] == "W_DRY_281"], "W_DRY_281: expectation does not hold ruling R1 verbatim")):
        d = b86_expectation_defects(mutated(fn), dtext)
        assert any(why in x for x in d), (label, d)
        print(f"   s262 batch86: refused, {label}: {d[0][:90]}")
    assert w["series"] == "s262_wideclot"


def _s262_launch_section() -> None:
    import importlib.util
    sp = importlib.util.spec_from_file_location("nbsel_launch", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    controls = CASE / "constant" / "mainCaseControls.json"
    # the notebook's OWN filter of each launch generates by itself, in the notebook's order (Allrun runs a launch in matrix order)
    launch_filters_generate(nbsel, 86, filtered_generation)
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    assert names["LAUNCHES"][86] == {1: ("W_GATE_35 W_GATE_281 W_DRY_35 W_DRY_281", 2.6), 3: ("W_281", 9.7), 4: ("W_RS_281", 0.2), 6: ("W_281_SOFT", 9.7)}, names["LAUNCHES"][86]
    assert 86 in names["ONE_CORE_BATCHES"], "BATCH 86 must run on the 1-core runtime"
    # the EXACT launch commands (the notebook's launch_plan executed from its source), parsed by the runner's own argparse inside check_launches
    records = nbsel.check_launches(nbsel.launch_cell(nbp), controls, 72)
    cold = {r["launch"]: r for r in records if r["batch"] == 86 and r.get("variant", "cold") == "cold"}
    rest = {r["launch"]: r for r in records if r["batch"] == 86 and r.get("variant") == "restart"}
    probe = {r["launch"]: r for r in records if r["batch"] == 86 and r.get("variant") == "probe"}
    assert sorted(cold) == [1, 3, 6] and sorted(rest) == [3, 6] and sorted(probe) == [4], (sorted(cold), sorted(rest), sorted(probe))
    want = {1: ["W_GATE_35", "W_GATE_281", "W_DRY_35", "W_DRY_281"], 3: ["W_281"], 4: ["W_RS_281"], 6: ["W_281_SOFT"]}
    for n in (1, 3, 4, 6):
        for rec, restarted in ((cold.get(n), False), (rest.get(n), True), (probe.get(n), True)):
            if rec is None:
                continue
            a = rec["argv"]
            assert rec["children"] == want[n] and a[a.index("--only") + 1].split() == want[n], (n, rec["children"], a)
            assert "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1" and rec["library_passed"] == [], (n, a)
            assert not any(f in a for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver", "--s26-solver")), (n, a)
            assert ("--restart-from" in a) == restarted, (n, restarted, a)
    assert all(any("ONLY AFTER THE CE READS" in ln.upper() for ln in cold[n]["printed"]) for n in (3, 6)), "launches 3 and 6 do not print that they start after the CE reads launch 1"
    assert any("R8" in ln and "A4" in ln for ln in rest[3]["printed"]), "W_281 session 2 does not print the R8 / A4 hold"
    assert any("A4s" in ln and "SCORE THE PREVIOUS SESSION" in ln for ln in rest[6]["printed"]) and any("RE-PRICED" in ln and "PASSES AND THE CE HAS READ IT" in ln for ln in cold[6]["printed"]), "the soft launch does not print its holds"
    print("   s262 launch: launches 1, 3, 4 and 6 generate by their notebook filter in the notebook's order (2 and 5 are retired numbers); argv: --mkl-threads 1, no --mkl-cbwr, no library flag, --only = the launch's children; "
          "launches 3 and 6 also as restarted sessions (--restart-from), launch 3 session 2 prints the R8 / A4 hold, launch 6 prints the A4s hold and its re-pricing; launch 4 (the S28 restart probe) carries --restart-from and is refused cold")


# S28 R5: the restart probe (BATCH 86 launch 4). Per probe: (its source child, the S27 cold run whose case-after-run tarball is RESTART_FROM, the source's last full write, that write's uniform/time index).
S262_PROBE_RUNS = {"W_RS_281": ("W_281", "20261020-190936", "0.04827924333", 2771)}
# the REMOVED W_RS_35 probe (launch 5) is kept as DATA for two negatives only: W_35's S27 run (a real tarball of the other child, still in preflight/) and the restart index of its write
S262_RETIRED_PROBE = {"run": "20261020-190942", "index": 2787}


def _s262_probe_section(driver: Path | None = None) -> None:
    """S28 R5, on the REAL S27 tarballs (preflight/<run>-am2020-main-case/case-after-run-*.tar.gz; their absence is a counted SKIP of the parts that read them, the rest runs): see the `probe` entry of the BATCH 86 header.
    The S27 run is of the OLD release: its probe W_RS_281 is a NEGATIVE here, refused on exactly OLD_RELEASE_PROBE_DIFF
    (constant/phaseClotProperties and system/fvSolution): restart probes of the old release belong to tag digest-bef320a93a61 and are not launchable on this one."""
    import difflib
    import importlib.util
    import math
    rd_path = driver or Path(__file__).resolve().parent / "restart_driver.py"
    spec_ = importlib.util.spec_from_file_location("restart_driver_probe", rd_path)
    rd = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(rd)
    sw_spec = importlib.util.spec_from_file_location("step_stop_watcher_probe", Path(__file__).resolve().parent / "step_stop_watcher.py")
    sw = importlib.util.module_from_spec(sw_spec)
    sw_spec.loader.exec_module(sw)
    controls_path = CASE / "constant" / "mainCaseControls.json"
    kids = {c["child_id"]: c for c in json.loads(controls_path.read_text())["children"]}

    def tarball(run: str) -> Path:
        return PREFLIGHT_ROOT / f"{run}-am2020-main-case" / "case-after-run-AM2020_planar_mural_detachment.tar.gz"

    with tempfile.TemporaryDirectory(prefix="am2020-s262-probe-") as tmp_:
        tmp = Path(tmp_)
        pristine = build_case(tmp)
        staged = {}
        for pid, (src, run, wdir, idx) in S262_PROBE_RUNS.items():
            k = kids[pid]
            assert (k["restart_source_child"], k["restart_source_index"], k["stop_after_step"], k["restart_probe_steps"]) == (src, idx, idx + 50, 50), (pid, k["restart_source_child"], k["restart_source_index"], k["stop_after_step"])
            # (1) the source run's own log: its last logged step IS restart_source_index (the stop step is derived from it)
            log = PREFLIGHT_ROOT / f"{run}-am2020-main-case" / "case-after-run-AM2020_planar_mural_detachment" / "runs" / src / "log.phaseClotAxisymmetricFluid"
            have_run = not returned_run_absent(f"s262 probe {pid}: log, staging and restart negative on the REAL S27 run {run}", tarball(run), log)
            if have_run:
                with open(log, "rb") as fh:
                    fh.seek(max(0, log.stat().st_size - 600000))
                    steps = re.findall(rb"(?m)^PHASE_CLOT_DT step=(\d+) ", fh.read())
                assert steps and int(steps[-1]) == idx, (pid, steps[-1:] if steps else None, idx)
            # (2) the generated probe equals its source in every file but the controlDict and child.json, and the controlDict differs by exactly the wall budget and the step stop
            a, b = pristine / "runs" / src, pristine / "runs" / pid
            fa = sorted(p.relative_to(a).as_posix() for p in a.rglob("*") if p.is_file())
            fb = sorted(p.relative_to(b).as_posix() for p in b.rglob("*") if p.is_file())
            assert fa == fb, (pid, set(fa) ^ set(fb))
            diff = [f for f in fa if (a / f).read_bytes() != (b / f).read_bytes()]
            assert diff == ["child.json", "system/controlDict"], (pid, diff)
            changes = [l for l in difflib.unified_diff((a / "system/controlDict").read_text().splitlines(), (b / "system/controlDict").read_text().splitlines(), n=0, lineterm="")
                       if l[:1] in "+-" and l[:3] not in ("+++", "---")]
            want = [f"-        stopTime        {round(kids[src]['wall_budget_h'] * 3600)};", f"+        stopTime        {round(k['wall_budget_h'] * 3600)};",
                    "+    stopAfterStep", "+    {", "+        type            stopAtFile;", '+        libs            ("libutilityFunctionObjects.so");', "+        action          writeNow;", "+    }"]
            import collections
            assert collections.Counter(changes) == collections.Counter(want) and len(changes) == len(want), (pid, changes)      # a multiset: the order difflib lists added lines in is not the file's, but a duplicated or missing line fails
            if not have_run:
                print(f"   s262 probe: {pid} = {src} but for the step stop and the wall budget; the part on the REAL tarball of {run} was skipped")
                continue
            # (3) the REAL tarball: the source child is staged under the probe's name; the restart point is the source's last full write at the derived index
            dest = tmp / f"dest_{pid}"
            ex = rd.extract_from_tarball(tarball(run), [pid], dest, controls_path)
            assert ex["restart_sources"] == {pid: src} and ex["children"][pid][-1] == wdir and not (dest / src).exists(), (pid, ex)
            chosen, _v = rd.choose(dest / pid)
            assert chosen.name == wdir and int(rd._read_uniform_time(chosen / "uniform" / "time")["index"]) == idx, (pid, chosen.name)
            # (4) NEGATIVE: the S27 tarball is the OLD release's. The driver's comparison must refuse the probe on EXACTLY OLD_RELEASE_PROBE_DIFF (S33's nuPore line and H/HFinal entries) and on nothing else:
            # any other differing file (system/controlDict included) fails the section.
            def fresh(pid=pid, b=b) -> Path:       # bound now: the planted defects below call it after the loop
                c = tmp / f"case_{pid}_{len(list(tmp.glob(f'case_{pid}_*')))}"
                shutil.copytree(b, c)
                return c
            case = fresh()
            differing = rd.compare_dictionaries(case, dest / pid)
            assert differing == OLD_RELEASE_PROBE_DIFF, (pid, differing, OLD_RELEASE_NOTE)
            # S34 (restart_driver.s34_state_refusal): the REAL S27 state is refused FIRST for its release (its log has neither S34 marker), exit 4; the comparisons and the apply path below are this
            # section's subject, so the record extract_from_tarball wrote is then stamped S34 (a fixture, said here: the state is not S34's)
            rel_file = dest / pid / rd.STATE_RELEASE_FILE
            rel = json.loads(rel_file.read_text())
            assert rel["s34_marker"] is False, (pid, rel)
            try:
                rd.restart(case, dest / pid, apply=False)
            except rd.RestartError as error:
                assert error.code == 4 and "a release before S34" in str(error), (pid, error.code, str(error)[:300])
                print(f"   s262 probe: {pid}: the REAL S27 state is refused first, exit 4: ...{str(error)[-150:]}")
            else:
                raise AssertionError(f"{pid}: the restart driver ACCEPTED the real pre-S34 state as a step_halved probe")
            rel_file.write_text(json.dumps({**rel, "s34_marker": True, "dry_run_fixture": "stamped S34 so that the dictionary comparison and the apply path below are reached"}))
            try:
                rd.restart(case, dest / pid, apply=False)
            except rd.RestartError as error:
                assert error.code == 3 and f"in {', '.join(OLD_RELEASE_PROBE_DIFF)}; a restart under other dictionaries is another experiment" in str(error), (pid, error.code, str(error)[:300])
            else:
                raise AssertionError(f"{pid}: the restart driver ACCEPTED a probe of the new release against the old release's tarball")
            fixed_ctl = (case / "system/controlDict").read_text()
            # (5) the apply path on the real data, with the two known differences ACCEPTED explicitly (the driver's own flag, which records them): the write, the uniform/time index, the restart's controlDict and the watcher's stop step
            rec = rd.restart(case, dest / pid, apply=True, accept_differences=True)
            assert rec["chosen"] == wdir and rec["chosen_index"] == idx and rec["in_place"] is False and rec["sha256"], (pid, rec["chosen"], rec["chosen_index"])
            assert rec["dictionaries_differ_and_were_accepted"] == OLD_RELEASE_PROBE_DIFF, (pid, rec["dictionaries_differ_and_were_accepted"])
            text = (case / "system/controlDict").read_text()
            assert re.search(r"(?m)^startFrom\s+startTime;", text) and re.search(rf"(?m)^startTime\s+{re.escape(wdir)};", text) and (case / wdir / "w").is_file() and (case / "restart.json").is_file(), pid
            assert sw.stop_step_of(case) == k["stop_after_step"] == idx + 50, (pid, sw.stop_step_of(case))
            staged[pid] = (dest, fixed_ctl, fresh)
            print(f"   s262 probe: {pid} = {src} but for the step stop and the wall budget ({k['wall_budget_h']} h) - every other generated file byte-equal; the REAL tarball of {run} stages {src} as {pid}, "
                  f"the restart point {wdir} is at uniform/time index {idx} = the log's last step; the dictionaries differ in EXACTLY {OLD_RELEASE_PROBE_DIFF} and the driver refuses (exit 3): {OLD_RELEASE_NOTE}; "
                  f"accepted explicitly, the watcher stops at step {idx + 50}")

        # (6) planted defects on the real data, each refused with its own code and reason. The old release's two differences are the BASE state, so a dictionary defect (code 3) must ADD its file to them.
        def refused(label: str, pid: str, code: int, why: str, edit=None, spec_edit=None) -> None:
            if pid not in staged:
                return
            dest, fixed_ctl, fresh = staged[pid]
            case = fresh()
            (case / "system/controlDict").write_text(fixed_ctl)
            if edit:
                edit(case)
            if spec_edit:
                cj = json.loads((case / "child.json").read_text())
                spec_edit(cj)
                (case / "child.json").write_text(json.dumps(cj))
            if code == 3:
                assert sorted(rd.compare_dictionaries(case, dest / pid)) == sorted(set(OLD_RELEASE_PROBE_DIFF) | {why}), (label, rd.compare_dictionaries(case, dest / pid))
            try:
                rd.restart(case, dest / pid, apply=False)
            except rd.RestartError as error:
                assert error.code == code and why in str(error), (label, error.code, str(error)[:240])
                print(f"   s262 probe: refused (exit {error.code}), {label}")
                return
            raise AssertionError(f"accepted: {label}")
        sub = lambda f, old, new: (lambda c: (c / f).write_text((c / f).read_text().replace(old, new, 1)))
        refused("a physics key of the controlDict differs (maxDeltaT)", "W_RS_281", 3, "system/controlDict", edit=sub("system/controlDict", "maxDeltaT 5e-05;", "maxDeltaT 4e-05;"))
        refused("the top-level endTime differs", "W_RS_281", 3, "system/controlDict", edit=sub("system/controlDict", "endTime 0.12005;", "endTime 0.2;"))
        refused("a physics function object differs (inletFlux writeInterval)", "W_RS_281", 3, "system/controlDict", edit=sub("system/controlDict", "writeInterval   1;", "writeInterval   2;"))
        refused("the wall budget's action differs", "W_RS_281", 3, "system/controlDict", edit=sub("system/controlDict", "action          writeNow;", "action          noWriteNow;"))
        # (the phase-clot dictionary planted defect is now the base state of (4): constant/phaseClotProperties differs by S33's nuPore line)
        refused("restart_source_index one below the real write's index", "W_RS_281", 4, "restart_source_index 2770", spec_edit=lambda cj: cj.update(restart_source_index=S262_PROBE_RUNS["W_RS_281"][3] - 1))
        refused("restart_source_index of the REMOVED probe of W_35", "W_RS_281", 4, "restart_source_index 2787", spec_edit=lambda cj: cj.update(restart_source_index=S262_RETIRED_PROBE["index"]))
        if not returned_run_absent(f"s262 probe: W_RS_281 staged from W_35's REAL tarball (run {S262_RETIRED_PROBE['run']})", tarball(S262_RETIRED_PROBE["run"])):
            try:
                rd.extract_from_tarball(tarball(S262_RETIRED_PROBE["run"]), ["W_RS_281"], tmp / "wrong_tar", controls_path)
            except rd.RestartError as error:
                assert error.code == 2 and "W_RS_281 (as W_281)" in str(error), str(error)[:200]
                print(f"   s262 probe: refused (exit {error.code}), W_RS_281 staged from W_35's tarball (the S27 run of the other child): ...{str(error)[-60:]}")
            else:
                raise AssertionError("W_RS_281 was staged from the W_35 tarball")

    # (7) the generator's refusals, each on its own reason, and the one that proves the equality test can fail
    def edit(pid, **kw):
        def m(c):
            next(x for x in c["children"] if x["child_id"] == pid).update(kw)
        return m

    def both(f, g):
        def m(c):
            f(c)
            g(c)
        return m
    def drop(pid, key):
        def m(c):
            del next(x for x in c["children"] if x["child_id"] == pid)[key]
        return m
    for label, fn, why in (
            ("stop_after_step one above restart_source_index + 50", edit("W_RS_281", stop_after_step=2822), "is not restart_source_index 2771 + restart_probe_steps 50"),
            ("restart_probe_steps 49 (no second window)", edit("W_RS_281", restart_probe_steps=49, stop_after_step=2820), "restart_probe_steps 49 is below 50"),
            ("one of the three probe keys missing", drop("W_RS_281", "restart_probe_steps"), "go together"),
            ("a source that is a dry-run child", edit("W_RS_281", restart_source_child="W_DRY_35"), "is itself a dry-run, gate or probe child"),
            ("a source that is not a child", edit("W_RS_281", restart_source_child="W_NO_SUCH"), "must be another child_id of the same series"),
            ("a physics key that differs from the source's (the drive)", edit("W_RS_281", inlet_pressure_m2_s2=1.4e-3), "differs from its source W_281 in ['inlet_pressure_m2_s2']"),
            ("the source's physics edited alone (n_correctors)", edit("W_281", n_correctors=5), "differs from its source W_281 in ['n_correctors']"),
            ("a backstop above the restart probe's 1.0 h (S32: the probe cap, 0.5 h before)", edit("W_RS_281", wall_budget_h=1.1), "wall_budget_h in (0, 1.0]"),
            ("a probe key on a child of another series", edit("em76_G4_s18", restart_source_child="W_281"), "is read only by the wide series")):
        rc, _built, last = filtered_generation(["W_RS_281"], mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:300])
        print(f"   s262 probe: generator refuses {label}: ...{last[-80:]}")
    rc, built, last = filtered_generation(["W_RS_281"], mutate_controls=edit("W_RS_281", inlet_pressure_m2_s2=1.4e-3),
                                          patch_generator=("    if diff:\n        raise ValueError(f\"{cid}: differs from its source", "    if False:\n        raise ValueError(f\"{cid}: differs from its source"))
    assert rc == 0 and built == ["W_RS_281"], ("with the equality refusal disabled the planted drive difference must be ACCEPTED", rc, last)
    print("   s262 probe: can fail: with the equality-to-the-source refusal disabled in a patched generator copy, a probe at another drive is ACCEPTED")
    rc, built, last = filtered_generation(S262_CHILDREN + S262_PROBES + S262_SOFT)
    assert rc == 0 and built == S262_CHILDREN + S262_PROBES + S262_SOFT, (rc, built, last)
    print(f"   s262 probe: the seven W children generate in matrix order, the probe and the soft child last ({last[:60]})")


def b86_soft_expectation_defects(controls: dict, design_text: str) -> list:
    """The soft child's `expectation` against the approved design: section 4 and amendment 2.1 must be substrings of it VERBATIM (design 2026-10-21-case-w281-soft.md), and its `role`, `_what_a_failing_run_looks_like` and
    `_every_number_and_its_source` must be present. [] = it carries the pre-registration the design approved."""
    defects = []
    kids = {c["child_id"]: c for c in controls["children"]}
    if "W_281_SOFT" not in kids:
        return ["W_281_SOFT is absent from the controls"]
    c = kids["W_281_SOFT"]
    lines = design_text.split("\n")
    sec4 = "\n".join(lines[lines.index("## 4. The pre-registration"):lines.index("## 5. The build (case-engineer), then the release")]).rstrip()
    # amendment 2.1 runs from its heading to the NEXT "## " heading (or the end of the file): the design gained a "## Built" record after the release, and that record is not part of the pre-registration
    _a0 = next(k for k, l in enumerate(lines) if l.startswith("## Amendment 2.1 (CE, 2026-10-21"))
    _a1 = next((k for k in range(_a0 + 1, len(lines)) if lines[k].startswith("## ")), len(lines))
    am21 = "\n".join(lines[_a0:_a1]).rstrip()
    fail4 = "\n".join(lines[lines.index("**A FAILING run** (numerical, as against a scientific outcome):"):lines.index("**The comparison (C4).**")]).rstrip()
    e = c.get("expectation", "")
    for name, block in (("section 4", sec4), ("amendment 2.1", am21)):
        if block not in e:
            defects.append(f"W_281_SOFT: expectation does not hold the design's {name} verbatim")
    if c.get("_what_a_failing_run_looks_like") != fail4:
        defects.append("W_281_SOFT: _what_a_failing_run_looks_like is not the design's A FAILING run block verbatim")
    for k in ("role", "_every_number_and_its_source"):
        if not c.get(k):
            defects.append(f"W_281_SOFT: {k} is empty or absent")
    for p in ("AGENTS rule 1", "K_n", "CRUSHING", "UPPER BOUND"):
        if p not in c.get("role", ""):
            defects.append(f"W_281_SOFT: role lacks the disclosure {p!r} (C14, red team #3)")
    return defects


def _s262_soft_section() -> None:
    import copy
    import difflib
    import importlib.util
    controls_path = CASE / "constant" / "mainCaseControls.json"
    controls = json.loads(controls_path.read_text())
    kids = {c["child_id"]: c for c in controls["children"]}
    assert "W_35" not in kids and "W_RS_35" not in kids, "W_35 / W_RS_35 are back in the controls: the series cap of 8.0 GiB counts every child (C1)"
    # (1) the child equals W_281 in every generated file but child.json and phaseClotProperties, which differ in exactly G, E1, E2
    with tempfile.TemporaryDirectory(prefix="am2020-s262-soft-") as tmp:
        pristine = build_case(Path(tmp))
        a, b = pristine / "runs" / "W_281", pristine / "runs" / "W_281_SOFT"
        fa = sorted(p.relative_to(a).as_posix() for p in a.rglob("*") if p.is_file())
        fb = sorted(p.relative_to(b).as_posix() for p in b.rglob("*") if p.is_file())
        assert fa == fb, set(fa) ^ set(fb)
        diff = [f for f in fa if (a / f).read_bytes() != (b / f).read_bytes()]
        assert diff == ["child.json", "constant/phaseClotProperties"], diff
        ch = [l for l in difflib.unified_diff((a / "constant/phaseClotProperties").read_text().splitlines(), (b / "constant/phaseClotProperties").read_text().splitlines(), n=0, lineterm="")
              if l[:1] in "+-" and l[:3] not in ("+++", "---")]
        want = ["-G 41.6;", "+G 4.16;", "-    E1 83.2;", "-    E2 83.2;", "+    E1 8.32;", "+    E2 8.32;"]   # unified_diff puts a hunk's removals before its additions
        assert ch == want, ch
        ja, jb = json.loads((a / "child.json").read_text()), json.loads((b / "child.json").read_text())
        assert sorted(k for k in set(ja) | set(jb) if ja.get(k) != jb.get(k)) == ["G_pa", "child_id", "role", "write_plan"], sorted(k for k in set(ja) | set(jb) if ja.get(k) != jb.get(k))
    print(f"   s262 soft: W_281_SOFT equals W_281 in every generated file but child.json and constant/phaseClotProperties; the dictionary differs in exactly G 41.6 -> 4.16, E1 and E2 83.2 -> 8.32")
    # (2) the price: the series total against the batch cap (C1) and the child against the child cap (C2), by the generator's own y_wide_price
    spec = importlib.util.spec_from_file_location("create_cases_soft_price", CASE / "scripts" / "create_cases.py")
    cc = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(CASE / "scripts"))
    try:
        spec.loader.exec_module(cc)
    finally:
        sys.path.remove(str(CASE / "scripts"))
    ser = controls["series"]["s262_wideclot"]
    o, cells = ser["y_gate"]["wide"]["output"], ser["y_gate"]["mesh"]["counts"]["nCells"]
    price = {c["child_id"]: cc.y_wide_price(c, ser, cells)["bytes"] / cc.GIB for c in controls["children"] if c["series"] == "s262_wideclot"}
    total = sum(price.values())
    assert abs(price["W_281_SOFT"] - 2.726) < 5e-4 and price["W_281_SOFT"] <= o["child_cap_gib"], price
    assert abs(total - 6.436) < 5e-4 and total <= o["batch_cap_gib"], (total, price)
    print(f"   s262 soft: the child prices at {price['W_281_SOFT']:.3f} GiB (cap {o['child_cap_gib']}), the s262_wideclot series at {total:.3f} GiB (cap {o['batch_cap_gib']}; the 35 Pa children left, 9.117 with them)")
    # (3) the pre-registration is the design's, verbatim, and the check can fail
    design = (S262_REPO / SOFT_DESIGN).read_text()
    assert b86_soft_expectation_defects(controls, design) == [], b86_soft_expectation_defects(controls, design)
    for label, fn, why in (
            ("one word of section 4 altered in the child's expectation", lambda k: k.update(expectation=k["expectation"].replace("Every λ1 clause is a CONTENT-WEIGHTED MEAN", "Every λ1 clause is a CONTENT-WEIGHTED MAX")), "section 4"),
            ("amendment 2.1's Rw line altered", lambda k: k.update(expectation=k["expectation"].replace("Rw ≥ 0.5", "Rw ≥ 0.4")), "amendment 2.1"),
            ("the failing-run block altered", lambda k: k.update(_what_a_failing_run_looks_like=k["_what_a_failing_run_looks_like"].replace("5e-6", "6e-6")), "A FAILING run"),
            ("the rule-1 departure removed from the role", lambda k: k.update(role=k["role"].replace("AGENTS rule 1", "the rule")), "AGENTS rule 1")):
        c2 = copy.deepcopy(controls)
        fn(next(x for x in c2["children"] if x["child_id"] == "W_281_SOFT"))
        d = b86_soft_expectation_defects(c2, design)
        assert any(why in x for x in d), (label, d)
        print(f"   s262 soft: refused, {label}: {d[0][:90]}")
    # (4) the generator's refusals, each run on its own, and each guard shown to fail when disabled
    def edit(pid, **kw):
        def m(c):
            next(x for x in c["children"] if x["child_id"] == pid).update(kw)
        return m

    def coeffs(**kw):
        def m(c):
            next(x for x in c["children"] if x["child_id"] == "W_281_SOFT")["skeleton_law_coeffs"].update(kw)
        return m

    def basis(**kw):
        def m(c):
            next(x for x in c["children"] if x["child_id"] == "W_281_SOFT")["price_basis"].update(kw)
        return m

    def drop(pid, key):
        def m(c):
            del next(x for x in c["children"] if x["child_id"] == pid)[key]
        return m

    def second_soft(c):                  # a copy of the soft child under another id: a 4th big child in the series
        n = copy.deepcopy(next(x for x in c["children"] if x["child_id"] == "W_281_SOFT"))
        n["child_id"] = "W_281_SOFT2"
        c["children"].append(n)
        c["series"]["s262_wideclot"]["children"] += 1
    p_in = kids["W_281_SOFT"]["inlet_pressure_m2_s2"]
    for label, fn, why in (
            ("the drive differs from W_281's", edit("W_281_SOFT", inlet_pressure_m2_s2=p_in * 1.0001), "differs from its parent W_281 in inlet_pressure_m2_s2"),
            ("the rupture stretch differs (G-free key)", edit("W_281_SOFT", network_critical_stretch=1.6), "differs from its parent W_281 in network_critical_stretch"),
            ("a solver switch differs (bond_hold_dilation)", edit("W_281_SOFT", bond_hold_dilation=5), "differs from its parent W_281 in bond_hold_dilation"),
            ("kappa differs inside skeleton_law_coeffs", coeffs(kappa=0.9), "differs from its parent W_281 in skeleton_law_coeffs.kappa"),
            ("a key missing (n_correctors)", drop("W_281_SOFT", "n_correctors"), "differs from its parent W_281 in n_correctors"),
            ("E1 alone is softened (E2 stays W_281's)", coeffs(E1_pa=8.32, E2_pa=83.2), "must both be 0.1 x W_281's E1"),
            ("E1 = E2 = 8.0 (not a tenth)", coeffs(E1_pa=8.0, E2_pa=8.0), "must both be 0.1 x W_281's E1"),
            ("E1 = E2 = W_281's (not softened at all)", coeffs(E1_pa=83.2, E2_pa=83.2), "must both be 0.1 x W_281's E1"),
            ("price_basis clock_stop_sets below the parent's", basis(clock_stop_sets=1), "price_basis"),
            ("price_basis steps_upper below the parent's", basis(steps_upper=6000), "price_basis"),
            ("a second soft-sized child breaks the series cap of 8.0 GiB (C1: why W_35 and W_RS_35 had to leave)", second_soft, "over the 8.0 GiB batch cap")):
        whole = fn is second_soft            # the cap is per launch set (S33): the row's launch set is the whole series (its filter word), which the copy brings to 9.16 GiB
        rc, _b, last = filtered_generation(["s262_wideclot"] if whole else ["W_281_SOFT"], mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:300])
        print(f"   s262 soft: generator refuses {label}: ...{last[-90:]}")
    rc, built, last = filtered_generation(["W_281_SOFT"], mutate_controls=edit("W_281_SOFT", inlet_pressure_m2_s2=p_in * 1.0001),
                                          patch_generator=("        if extra:\n            raise ValueError(f\"{cid}: differs from its parent", "        if False:\n            raise ValueError(f\"{cid}: differs from its parent"))
    assert rc == 0 and built == ["W_281_SOFT"], ("with the parent-equality refusal disabled the planted drive difference must be ACCEPTED", rc, last)
    print("   s262 soft: can fail: with the parent-equality refusal disabled in a patched generator copy, a soft child at another drive is ACCEPTED")
    rc, built, last = filtered_generation(["W_281_SOFT"], mutate_controls=coeffs(E1_pa=8.0, E2_pa=8.0),
                                          patch_generator=("        if not (_is_number(e1) and _is_number(e2) and math.isclose(e1, want, rel_tol=1e-12) and math.isclose(e2, want, rel_tol=1e-12)):",
                                                           "        if False:"))
    assert rc == 0 and built == ["W_281_SOFT"], ("with the modulus refusal disabled E1 = E2 = 8.0 must be ACCEPTED", rc, last)
    print("   s262 soft: can fail: with the modulus refusal disabled in a patched generator copy, E1 = E2 = 8.0 is ACCEPTED")
    rc, built, last = filtered_generation(["W_281_SOFT"], mutate_controls=basis(clock_stop_sets=1),
                                          patch_generator=("        if child[\"price_basis\"][\"clock_stop_sets\"] < parent[\"price_basis\"][\"clock_stop_sets\"] or child[\"price_basis\"][\"steps_upper\"] < parent[\"price_basis\"][\"steps_upper\"]:",
                                                           "        if False:"))
    assert rc == 0 and built == ["W_281_SOFT"], ("with the price_basis refusal disabled a clock_stop_sets of 1 must be ACCEPTED", rc, last)
    print("   s262 soft: can fail: with the price_basis refusal disabled in a patched generator copy, a chain priced at 1 restart set is ACCEPTED")
    rc, built, last = filtered_generation(["s262_wideclot"], mutate_controls=second_soft,
                                          patch_generator=(Y_LAUNCH_CAP_HEAD + Y_LAUNCH_CAP_TEST, Y_LAUNCH_CAP_HEAD + "        if False:"))
    assert rc == 0 and "W_281_SOFT2" in built, ("with the batch cap disabled the second soft child must be ACCEPTED", rc, last)
    print("   s262 soft: can fail: with the launch cap disabled in a patched generator copy, the series with a second soft-sized child is ACCEPTED")
    rc, built, last = filtered_generation(["W_281_SOFT"], mutate_controls=second_soft)
    assert rc == 0 and built == ["W_281_SOFT"], ("the second soft child in the series but not in the launch set: the cap is per launch set, so it is ACCEPTED", rc, last)
    print("   s262 soft: the cap is per launch set: the same controls with W_281_SOFT2 in the series and NOT in the filter are accepted")


def s262_checks(only: str | None = None) -> None:
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    sections = (("compare", _s262_compare_section), ("mesh", _s262_mesh_section), ("gen", _s262_gen_section), ("settimestep", _s262_settimestep_section),
                ("restart", _s262_restart_section), ("r5pin", _s262_r5pin_section), ("batch86", _s262_batch86_section), ("launch", _s262_launch_section),
                ("probe", _s262_probe_section), ("soft", _s262_soft_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no BATCH 86 section named {only!r}"


# ---- S32 restart probes (design research/designs/2026-11-16-S32-conservative-network-force.md section 7.1; docket research/investigations/20261116-2150-case-s32-restart-probes/, DECISIONS rulings 1-5; BATCH 90) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s32_probe_checks('<section>')"   (sections: gen, real)
#   gen    the two probes MCA_RS_A (index 1380, stop 1455) and MCA_RS_B (index 2222, stop 2297) of MCA_S29 generate by the notebook's BATCH 90 filters; each equals MCA_S29 in every generated file but child.json and the
#          controlDict, which differs by exactly the 1.0 h stopTime and the stopAfterStep object; each generator refusal fires on its own reason (a backstop above the probe cap 1.0 h, a non-probe dry-run child at 1.0 h, a stop step
#          that is not index + 75, a physics key, the source (with its gate) edited and the probe not, a second lt child of the series, a third probe over the series' 8.0 GiB cap), and two guards are shown to fail when disabled in a patched generator copy.
#   real   on the REAL session-1 tarball of the old run (preflight/20261112-220330; its absence is a counted SKIP, "SKIPPED (returned run absent)"): restart_driver.extract_from_tarball stages MCA_S29 under both probe names; the driver's restart
#          picks the write 0.0242 (index 1380) for A and 0.04196454448 (index 2222) for B although the latest is the second; the watcher stops at 1455 / 2297; an index the source lacks and a probe pinned to the other probe's write...
#          are refused (exit 4). That tarball is the OLD release's (S29, before S33): restart probes of the old release belong to tag digest-bef320a93a61 and are not launchable on this one, so the dictionary comparison is a NEGATIVE:
#          the driver refuses MCA_RS_A and MCA_RS_B on EXACTLY ['constant/phaseClotProperties', 'system/fvSolution'] (S33's nuPore line and H/HFinal solver entries) and on nothing else; any other differing file fails the section.
S32_PROBES = ["MCA_RS_A", "MCA_RS_B"]
# per probe: (its source child, the old run whose case-after-run tarball is RESTART_FROM, the write's directory, its uniform/time index)
S32_PROBE_RUNS = {"MCA_RS_A": ("MCA_S29", "20261112-220330", "0.0242", 1380), "MCA_RS_B": ("MCA_S29", "20261112-220330", "0.04196454448", 2222)}


def _s32_gen_section() -> None:
    import collections
    import copy
    import difflib
    import importlib.util
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    kids = {c["child_id"]: c for c in controls["children"]}
    sp = importlib.util.spec_from_file_location("nbsel_s32", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    assert names["LAUNCHES"][90] == {1: ("MCA_RS_A", 1.0), 2: ("MCA_RS_B", 1.0)} and 90 in names["ONE_CORE_BATCHES"] and names["LAUNCH_CONCURRENCY"][90] == 1, names["LAUNCHES"][90]
    assert nbsel.launch_functions(nbsel.launch_cell(nbp))["PROBE_LAUNCHES"][90] == (1, 2) == nbsel.PROBE_LAUNCHES[90]
    launch_filters_generate(nbsel, 90, filtered_generation)
    for pid, (src, run, wdir, idx) in S32_PROBE_RUNS.items():
        k = kids[pid]
        assert (k["restart_source_child"], k["restart_source_index"], k["restart_probe_steps"], k["stop_after_step"], k["wall_budget_h"]) == (src, idx, 75, idx + 75, 1.0), pid
    series = controls["series"]["y_mca"]
    assert series["children"] == 29 == sum(1 for c in controls["children"] if c["series"] == "y_mca") and "_why_children_29" in series and "_why_children_23" not in series and "_why_children_13" not in series and "_why_children_9" not in series and "_why_children_6" not in series      # 6 + the three children of the flat-fork tip-tear series (BATCH 91) + the four of the fixed-dt probe (BATCH 92) + the ten of S37 run 1 (BATCH 95) + the six of the late-slide probe (BATCH 96)

    def equal_to_source(root: Path) -> None:
        for pid in S32_PROBES:
            a, b = root / "runs" / "MCA_S29", root / "runs" / pid
            fa = sorted(p.relative_to(a).as_posix() for p in a.rglob("*") if p.is_file())
            fb = sorted(p.relative_to(b).as_posix() for p in b.rglob("*") if p.is_file())
            assert fa == fb, (pid, set(fa) ^ set(fb))
            assert [f for f in fa if (a / f).read_bytes() != (b / f).read_bytes()] == ["child.json", "system/controlDict"], pid
            changes = [l for l in difflib.unified_diff((a / "system/controlDict").read_text().splitlines(), (b / "system/controlDict").read_text().splitlines(), n=0, lineterm="")
                       if l[:1] in "+-" and l[:3] not in ("+++", "---")]
            want = ["-        stopTime        34992;", "+        stopTime        3600;", "+    stopAfterStep", "+    {", "+        type            stopAtFile;",
                    '+        libs            ("libutilityFunctionObjects.so");', "+        action          writeNow;", "+    }"]
            assert collections.Counter(changes) == collections.Counter(want), (pid, changes)
    rc, built, last = filtered_generation(["MCA_S29"] + S32_PROBES, inspect=equal_to_source)
    assert rc == 0 and built == S32_PROBES + ["MCA_S29"], (rc, built, last)      # the matrix is in child_id order: MCA_RS_A, MCA_RS_B, MCA_S29
    print("   s32 gen: MCA_RS_A and MCA_RS_B generate by their notebook filters (BATCH 90 launches 1 and 2) and equal MCA_S29 in every generated file but child.json and the controlDict (stopTime 34992 -> 3600 and the stopAfterStep object)")

    def edit(pid, **kw):          # pid: one child id, or a tuple of ids edited alike
        def m(c):
            for x in c["children"]:
                if x["child_id"] in ((pid,) if isinstance(pid, str) else pid):
                    x.update(kw)
        return m

    def add(src_id, new_id, lift_cap=False):          # a copy of a child under a new id, the series' child count raised (and, for the pairs rule, its batch cap lifted so that the rule under test is the one that fires)
        def m(c):
            n = copy.deepcopy(next(x for x in c["children"] if x["child_id"] == src_id))
            n["child_id"] = new_id
            c["children"].append(n)
            c["series"]["y_mca"]["children"] += 1
            if lift_cap:
                c["series"]["y_mca"]["y_gate"]["wide"]["output"]["batch_cap_gib"] = 40.0
        return m
    for label, filt, fn, why in (
            ("a probe backstop above the probe cap (1.1 h)", ["MCA_RS_A"], edit("MCA_RS_A", wall_budget_h=1.1), "wall_budget_h in (0, 1.0]"),
            ("a NON-probe dry-run child at 1.0 h (the dry-run cap stays 0.5 h)", ["W_DRY_281"], edit("W_DRY_281", wall_budget_h=1.0), "a dry-run wide child needs wall_budget_h in (0, 0.5]"),
            ("probe A's stop step one above index + 75", ["MCA_RS_A"], edit("MCA_RS_A", stop_after_step=1456), "is not restart_source_index 1380 + restart_probe_steps 75"),
            ("a physics key of probe B (n_correctors)", ["MCA_RS_B"], edit("MCA_RS_B", n_correctors=5), "differs from its source MCA_S29 in ['n_correctors']"),
            ("the source edited, the probe not (n_correctors on MCA_S29, on its gate MCA_GATE and on every other clot child, MCA_NT, the three flat-fork children and the S37 start-up pair, which the clot-child rule holds equal to the gate)", ["MCA_RS_A"], edit(("MCA_S29", "MCA_GATE", "MCA_NT", "MCA_TT_S29_R18", "MCA_TT_S36_R155", "MCA_TT_S36_R18", "START_S37", "START_B"), n_correctors=5), "differs from its source MCA_S29 in ['n_correctors']"),
            ("a probe that names price_basis (a step-stop child is priced from its steps)", ["MCA_RS_A"], edit("MCA_RS_A", price_basis={"steps_upper": 75, "clock_stop_sets": 0}), "price_basis is not a dry-run key"),
            ("a probe whose child cap differs from MCA_S29's (4.4 GiB)", ["MCA_RS_A"], edit("MCA_RS_A", child_cap_gib=3.5), "differs from its source MCA_S29 in ['child_cap_gib']"),
            ("a SECOND lt child that differs from its gate in a physics key (S33: a second clot child is allowed, but only in the rupture stretches and the toughness)", ["MCA_S29X"],
             lambda c: (add("MCA_S29", "MCA_S29X")(c), edit("MCA_S29X", n_correctors=5)(c)), "differs from its gate MCA_GATE in ['n_correctors']"),
            ("a THIRD probe: the launch set of the whole series y_mca is over the 8.0 GiB batch cap (11.725 + 3 x 4.321 + 0.935 GiB; S33: the cap is per launch set, so the filter is the series)", ["y_mca"], add("MCA_RS_A", "MCA_RS_C"), "over the 8.0 GiB batch cap")):
        rc, _built, last = filtered_generation(filt, mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:400])
        print(f"   s32 gen: generator refuses {label}: ...{last[-90:]}")
    # the two rules that let the probes through, each shown to be what lets them through
    rc, built, last = filtered_generation(["MCA_RS_A"], patch_generator=('if c["series"] == name and "restart_source_child" not in c]', 'if c["series"] == name]'))
    assert rc != 0 and "differs from its gate MCA_GATE in" in last and "restart_source_child" in last, ("with the probe skip of y_mm_pairs_refusal disabled the probe must be refused as a second lt child that differs from its gate", rc, last[:300])
    print("   s32 gen: can fail: with the restart-probe skip of y_mm_pairs_refusal disabled in a patched generator copy, MCA_RS_A is refused as a second lt child that differs from its gate (its restart keys)")
    rc, built, last = filtered_generation(["MCA_RS_A"], patch_generator=("RESTART_PROBE_WALL_BUDGET_MAX_H = 1.0  #", "RESTART_PROBE_WALL_BUDGET_MAX_H = 0.5  #"))
    assert rc != 0 and "wall_budget_h in (0, 0.5]" in last, ("with the probe cap at 0.5 h MCA_RS_A (1.0 h) must be refused", rc, last[:300])
    print("   s32 gen: can fail: with the probe cap held at the dry-run 0.5 h in a patched generator copy, MCA_RS_A at 1.0 h is refused")


def _s32_real_section() -> None:
    import importlib.util
    import math
    rd_path = Path(__file__).resolve().parent / "restart_driver.py"
    spec_ = importlib.util.spec_from_file_location("restart_driver_s32", rd_path)
    rd = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(rd)
    sw_spec = importlib.util.spec_from_file_location("step_stop_watcher_s32", Path(__file__).resolve().parent / "step_stop_watcher.py")
    sw = importlib.util.module_from_spec(sw_spec)
    sw_spec.loader.exec_module(sw)
    controls_path = CASE / "constant" / "mainCaseControls.json"
    kids = {c["child_id"]: c for c in json.loads(controls_path.read_text())["children"]}
    run = S32_PROBE_RUNS["MCA_RS_A"][1]
    tar = PREFLIGHT_ROOT / f"{run}-am2020-main-case" / "case-after-run-AM2020_planar_mural_detachment.tar.gz"
    # the old release's tarball: restart probes of the old release belong to tag digest-bef320a93a61 and are not launchable on this one (a NEGATIVE below)
    if returned_run_absent(f"s32 real: MCA_RS_A/B restart negative on the REAL S29 tarball (run {run})", tar):
        return
    with tempfile.TemporaryDirectory(prefix="am2020-s32-real-") as tmp_:
        tmp = Path(tmp_)
        dest = tmp / "dest"
        ex = rd.extract_from_tarball(tar, S32_PROBES, dest, controls_path)
        assert ex["restart_sources"] == {"MCA_RS_A": "MCA_S29", "MCA_RS_B": "MCA_S29"} and not (dest / "MCA_S29").exists(), ex["restart_sources"]
        pristine = build_case(tmp)
        for pid, (src, _run, wdir, idx) in S32_PROBE_RUNS.items():
            assert {"0.0242", "0.04196454448"} <= set(ex["children"][pid]), (pid, ex["children"][pid])
            latest, _v = rd.choose(dest / pid)
            assert latest.name == "0.04196454448", ("the LATEST full write of the old run is the second one", latest.name)
            def fresh(pid=pid) -> Path:
                c = tmp / f"case_{pid}_{len(list(tmp.glob(f'case_{pid}_*')))}"
                shutil.copytree(pristine / "runs" / pid, c)
                return c
            case = fresh()
            # NEGATIVE: the S29 tarball is the OLD release's (tag digest-bef320a93a61). The driver's comparison must refuse the probe on EXACTLY OLD_RELEASE_PROBE_DIFF and on nothing else.
            differing = rd.compare_dictionaries(case, dest / pid)
            assert differing == OLD_RELEASE_PROBE_DIFF, (pid, differing, OLD_RELEASE_NOTE)
            # S34 (design 2026-11-19-S34-content-passengers section 5; restart_driver.s34_state_refusal): the REAL S29 state, as it is, is refused FIRST for its release (its log has neither S34 marker), exit 4, before the
            # dictionaries are compared. The rest of this section is about those comparisons and the index pin, so the record extract_from_tarball wrote is then stamped S34 (a fixture, said here: the state is not S34's)
            rel_file = dest / pid / rd.STATE_RELEASE_FILE
            rel = json.loads(rel_file.read_text())
            assert rel["s34_marker"] is False, (pid, rel)
            try:
                rd.restart(case, dest / pid, apply=False)
            except rd.RestartError as error:
                assert error.code == 4 and "a release before S34" in str(error), (pid, error.code, str(error)[:300])
                print(f"   s32 real: {pid}: the REAL S29 state is refused first, exit 4: ...{str(error)[-150:]}")
            else:
                raise AssertionError(f"{pid}: the restart driver ACCEPTED the real pre-S34 state of {run} as a step_halved probe")
            rel_file.write_text(json.dumps({**rel, "s34_marker": True, "dry_run_fixture": "stamped S34 so that the dictionary comparison and the index pin below are reached"}))
            try:
                rd.restart(case, dest / pid, apply=False)
            except rd.RestartError as error:
                assert error.code == 3 and f"in {', '.join(OLD_RELEASE_PROBE_DIFF)}; a restart under other dictionaries is another experiment" in str(error), (pid, error.code, str(error)[:300])
            else:
                raise AssertionError(f"{pid}: the restart driver ACCEPTED a probe of the new release against the old release's tarball")
            ctl = (case / "system/controlDict").read_text()
            fixed = ctl
            rec = rd.restart(case, dest / pid, apply=True, accept_differences=True)       # no --index: the child's own restart_source_index picks the write; the two known differences ACCEPTED explicitly (recorded)
            assert rec["chosen"] == wdir and rec["chosen_index"] == idx and rec["in_place"] is False and rec["requested_index"] is None, (pid, rec["chosen"], rec["chosen_index"])
            assert rec["dictionaries_differ_and_were_accepted"] == OLD_RELEASE_PROBE_DIFF, (pid, rec["dictionaries_differ_and_were_accepted"])
            text = (case / "system/controlDict").read_text()
            assert re.search(r"(?m)^startFrom\s+startTime;", text) and re.search(rf"(?m)^startTime\s+{re.escape(wdir)};", text) and (case / wdir / "w").is_file() and (case / wdir / "uniform" / "phaseClotState").is_file(), pid
            assert sw.stop_step_of(case) == kids[pid]["stop_after_step"] == idx + 75, (pid, sw.stop_step_of(case))
            print(f"   s32 real: {pid} on the REAL tarball of {run}: the dictionaries differ in EXACTLY {OLD_RELEASE_PROBE_DIFF} and the driver refuses (exit 3): {OLD_RELEASE_NOTE}; accepted explicitly it restarts MCA_S29 from {wdir} "
                  f"(uniform/time index {idx}; the latest full write is {latest.name}), the watcher stops at step {idx + 75}")
            for label, edit_, code, why in (
                    ("restart_source_index one above the write's index", lambda cj, idx=idx: cj.update(restart_source_index=idx + 1), 4, f"restart_source_index {idx + 1}"),
                    ("restart_source_index of the OTHER probe's write", lambda cj, pid=pid: cj.update(restart_source_index=2222 if pid == "MCA_RS_A" else 1380), None, None)):
                c2 = fresh()
                (c2 / "system/controlDict").write_text(fixed)
                cj = json.loads((c2 / "child.json").read_text())
                edit_(cj)
                (c2 / "child.json").write_text(json.dumps(cj))
                if code is None:       # the other probe's index is a real write of the source: the driver restarts from IT (the pin is the child's) and the stop step is then the child's problem, which the generator holds (stop = index + 75)
                    other = rd.restart(c2, dest / pid, apply=False, accept_differences=True)
                    assert other["chosen_index"] == cj["restart_source_index"] and other["chosen"] != wdir, (pid, other["chosen"])
                    print(f"   s32 real: {pid} with child.json pinned to the other probe's index {cj['restart_source_index']} restarts from {other['chosen']} (the generator's stop = index + 75 rule is what ties the stop step to the pin)")
                    continue
                try:
                    rd.restart(c2, dest / pid, apply=False)
                except rd.RestartError as error:
                    assert error.code == code and why in str(error) and "no full intact write with uniform/time index" in str(error), (label, error.code, str(error)[:300])
                    print(f"   s32 real: refused (exit {error.code}), {pid}: {label}: ...{str(error)[-170:-60]}")
                else:
                    raise AssertionError(f"accepted: {pid} {label}")


def s32_probe_checks(only: str | None = None) -> None:
    sections = (("gen", _s32_gen_section), ("real", _s32_real_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S32 probe section named {only!r}"


# ---- S33 tooling A (case design 2026-11-18-case-mca-no-tearing section 4 item 1, S33 design 2.2; docket 20261118-0535-S33-rupture-total-stretch report 10) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s33_tooling_checks('<section>')"   (sections: hentry, oi123, nt, cap; about 30 s per generation, a few minutes in all)
#   hentry  the template's fvSolution without `H`, and without `HFinal`, is refused by verify_linear_solvers_exist, each naming only the missing entry; the unmutated template names neither.
#   oi123   the rupture stretches follow the solver's own rule (1 < onset < critical, finite): onset at or above critical, a stretch at or below 1, a 1e300 stretch are each refused; a lt child's own
#           Gc_phys_j_m2: below the series' refused, a Gc_j_m2 that is not its derivation refused (with or without the key), on the gate refused, the WRITTEN Gc read back against it; each rule shown to be what
#           refuses (a patched generator copy without it accepts the same child); a second lt child (MCA_NT) that differs from its gate in platelet_bind_rate is refused here, and generates when Y_MM_LT_CLOT_KEYS is widened by that key (the s32 gen section tests only n_correctors).
#   cap     the 8 GiB output cap is per LAUNCH SET: no filter / y_mca / MCA_S29 + MCA_NT refused, every launch of BATCH 88 and 90 generates, each shown to be what decides it, the per-child cap kept.
#   nt      MCA_NT alone generates; its dictionaries carry stretches 100 / 100.25 and Gc 100 times MCA_S29's, and every other generated file equals MCA_S29's but child.json, phaseClotProperties and the controlDict.
S34TT_CHILDREN = ("MCA_TT_S29_R18", "MCA_TT_S36_R155", "MCA_TT_S36_R18")      # the flat-fork tip-tear series (BATCH 91), y_mca's other clot children: held equal to the gate but for the keys of Y_MM_LT_CLOT_KEYS
FD_CHILDREN = ("FD_W", "FD_8", "FD_7", "FD_6")      # the fixed-dt probe (BATCH 92 = FD_W, BATCH 94 = the readers), series y_mca: restart_source_child MCA_NT (FD_W) and FD_W (the readers: tarball restarts of its returned write), so each needs MCA_NT in the scratch series: a section that drops MCA_NT drops these too
S37_CHILDREN = ("S37_8", "S37_7", "S37_2", "S37_6", "S37_FREE", "B_FREE", "S37_FREE_3373", "B_FREE_3373", "START_S37", "START_B")      # S37 run 1 (BATCH 95), series y_mca: restarts of FD_W's returned writes and the seeded start-up pair, so each needs its source in the scratch series
PROBE96_CHILDREN = ("CTRL37_G", "A_FT0_G", "CTRL37", "A_FT0", "B_TV2", "CTRL36")      # the late-slide probe (BATCH 96), series y_mca: probe_arm tarball restarts of MCA_TT_S36_R18's write 1370, so each needs that source in the scratch series (design 2026-11-24-probe-late-slide.md)
S34_OTHER_Y_MCA = S34TT_CHILDREN + FD_CHILDREN + S37_CHILDREN + PROBE96_CHILDREN      # every y_mca child a scratch series drops beside MCA_NT, MCA_RS_A/B and the clot child under test


def _s33_generate(filt, mutate_controls=None, patch_generator=None, inspect=None, drop=("MCA_NT",) + S34_OTHER_Y_MCA):
    """filtered_generation's contract (rc, built, last line), on a copy whose y_mca series holds only the children it is not told to drop (the series' child count follows): the rule under test is then the only
    one that can fire. Written before the 8 GiB cap became a cap per launch set (case design 2026-11-18 section 4 item 6; `cap` section); the sections that use it still name the sets they mean."""
    with tempfile.TemporaryDirectory(prefix="am2020-s33-") as tmp:
        cases = Path(tmp) / "cases"
        cases.mkdir()
        root = cases / CASE.name
        ignore = shutil.ignore_patterns("__pycache__", "*.pyc", "runs", "postProcessing", "log.*")
        shutil.copytree(CASE, root, ignore=ignore)
        for name in ("AM2020_straight_tube_growth_mechanics_smoke", "AM2020_mural_geometry_gate"):
            shutil.copytree(CASE.parent / name, cases / name, ignore=ignore)
        cp = root / "constant" / "mainCaseControls.json"
        c = json.loads(cp.read_text())
        n0 = len(c["children"])
        c["children"] = [k for k in c["children"] if k["child_id"] not in drop]
        c["series"]["y_mca"]["children"] -= n0 - len(c["children"])
        if mutate_controls:
            mutate_controls(c)
        cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        if patch_generator:
            gp = root / "scripts" / "create_cases.py"
            g = gp.read_text()
            for old, rep in (patch_generator if isinstance(patch_generator, list) else [patch_generator]):      # S34: a list of (old, new) pairs patches several rules in one copy
                assert g.count(old) == 1, f"generator patch anchor {old!r} found {g.count(old)} times"
                g = g.replace(old, rep)
            gp.write_text(g)
        done = subprocess.run([sys.executable, "-B", str(root / "scripts" / "create_cases.py")] + list(filt), capture_output=True, text=True)
        built = [e["child_id"] for e in json.loads((root / "runs" / "matrix.json").read_text())] if done.returncode == 0 else None
        lines = (done.stdout + done.stderr).strip().splitlines()
        if inspect is not None and done.returncode == 0:
            inspect(root)
        return done.returncode, built, (lines[-1] if lines else "")


def _s33_hentry_section() -> None:
    import importlib.util
    sp = importlib.util.spec_from_file_location("create_cases_s33_h", CASE / "scripts" / "create_cases.py")
    cc = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(cc)
    real = (CASE / "template" / "system" / "fvSolution").read_text()

    def missing(text: str) -> list:
        with tempfile.TemporaryDirectory(prefix="am2020-s33-h-") as tmp:
            sol = Path(tmp) / "fvSolution"
            sol.write_text(text)
            try:
                cc.verify_linear_solvers_exist(sol, False, True, rupture=True, partition=True, fibre=True, implicit_tangent=True)
            except (SystemExit, ValueError) as error:
                return re.search(r"declared for (.*?)\. The solver", str(error)).group(1).split(", ")
            return []
    base = missing(real)
    assert "H" not in base and "HFinal" not in base, base      # the template carries both (the other names are the generator's own additions for the flags)
    no_h, no_hf = real.replace("    H { $c; }\n", ""), real.replace("    HFinal { $c; relTol 0; }\n", "")
    assert no_h != real and no_hf != real and no_h != no_hf, "the template's H / HFinal lines were not found: the negative would test nothing"
    m1, m2 = missing(no_h), missing(no_hf)
    assert "H" in m1 and "HFinal" not in m1 and "HFinal" in m2 and "H" not in m2, (m1, m2)
    print("   s33 hentry: the template names H and HFinal; without H the generator's check refuses (naming H only), without HFinal it refuses (naming HFinal only)")


def _s33_oi123_section() -> None:
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    s29 = next(c for c in controls["children"] if c["child_id"] == "MCA_S29")
    ratio = s29["Gc_j_m2"] / 5.547      # the series' Gc_phys_j_m2 5.547 J/m2 times its stress and length ratios

    def edit(pid, **kw):
        def m(c):
            for x in c["children"]:
                if x["child_id"] == pid:
                    x.update(kw)
        return m
    own = lambda phys: dict(Gc_phys_j_m2=phys, Gc_j_m2=phys * ratio)
    for label, fn, why in (
            ("a Gc_phys_j_m2 below the series' 5.547 (5.0, its own derivation given)", edit("MCA_S29", **own(5.0)), "not below the series' 5.547"),
            ("a Gc_phys_j_m2 of 0", edit("MCA_S29", **own(0.0)), "not below the series' 5.547"),
            ("a Gc_phys_j_m2 that is not a number", edit("MCA_S29", Gc_phys_j_m2="554.7", Gc_j_m2=554.7 * ratio), "not below the series' 5.547"),
            ("a Gc_j_m2 100 times the series' with no Gc_phys_j_m2", edit("MCA_S29", Gc_j_m2=100 * s29["Gc_j_m2"]), "the derivation says"),
            ("a Gc_phys_j_m2 of 554.7 with the series' Gc_j_m2 left (the written Gc would not be the child's own)", edit("MCA_S29", Gc_phys_j_m2=554.7), "the derivation says"),
            ("a Gc_phys_j_m2 of 554.7 with a Gc_j_m2 one percent off its derivation", edit("MCA_S29", Gc_phys_j_m2=554.7, Gc_j_m2=554.7 * ratio * 1.01), "the derivation says"),
            ("Gc_phys_j_m2 on the gate (it has no clot)", edit("MCA_GATE", **own(554.7)), "read only for an lt (clot) child"),
            ("an onset above the critical stretch (1.6 / 1.55)", edit("MCA_S29", network_damage_onset_stretch=1.6), "must exceed network_damage_onset_stretch"),
            ("an onset equal to the critical stretch (1.55 / 1.55)", edit("MCA_S29", network_damage_onset_stretch=1.55), "must exceed network_damage_onset_stretch"),
            ("an onset at 1.0 (the solver refuses lf <= 1)", edit("MCA_S29", network_damage_onset_stretch=1.0), "must be a finite number above 1"),
            ("an onset below 1 (0.9)", edit("MCA_S29", network_damage_onset_stretch=0.9), "must be a finite number above 1"),
            ("a critical stretch of 1e300 (its cube overflows)", edit("MCA_S29", network_damage_onset_stretch=100.0, network_critical_stretch=1e300), "is not representable"),
            ("a critical stretch that is a string", edit("MCA_S29", network_critical_stretch="1.55"), "must be a finite number above 1"),
            ("the GATE at an onset above its critical stretch (the rule holds for the gate too)", edit("MCA_GATE", network_damage_onset_stretch=1.6), "must exceed network_damage_onset_stretch")):
        rc, _built, last = _s33_generate(["MCA_S29"], mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:400])
        print(f"   s33 oi123: refused {label}: ...{last[-100:]}")
    # the same child is ACCEPTED when its rule is removed from a patched generator copy: each refusal above is that rule's, not another's
    for label, fn, anchor in (
            ("the Gc floor", edit("MCA_S29", **own(5.0)), ("or g < base:", "or False:")),
            ("onset below critical", edit("MCA_S29", network_damage_onset_stretch=1.6), ("if not critical > onset:", "if False:")),
            ("the stretch above 1", edit("MCA_S29", network_damage_onset_stretch=1.0), ("or not v > 1:", "or False:")),
            ("the cube's representability", edit("MCA_S29", network_damage_onset_stretch=100.0, network_critical_stretch=1e300), ("        critical ** 3\n", "        critical * 1\n"))):
        rc, built, last = _s33_generate(["MCA_S29"], mutate_controls=fn, patch_generator=anchor, drop=("MCA_NT", "MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA)
        assert rc == 0 and built == ["MCA_S29"], (label, rc, last[:300])
        print(f"   s33 oi123: can fail: with {label} removed from a patched generator copy the refused child generates")
    # the readback: a generator that writes the series' Gc for a child that derived its own is refused when it reads the file back
    rc, built, last = _s33_generate(["MCA_S29"], mutate_controls=edit("MCA_S29", **own(554.7)), patch_generator=('"Gc": child.get("Gc_j_m2") or fixed["Gc_j_m2"],', '"Gc": fixed["Gc_j_m2"],'), drop=("MCA_NT", "MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA)
    assert rc != 0 and "phaseClotProperties Gc is" in last, (rc, last[:400])
    print(f"   s33 oi123: the written Gc is read back against the child's own derivation: a writer that keeps the series' value is refused: ...{last[-100:]}")
    # a SECOND clot child (MCA_NT) that differs from its gate in a physics key that is NOT one of the free or the three clot keys (platelet_bind_rate, x1.1) is refused for the clot-child rule's own words,
    # and the same child generates when Y_MM_LT_CLOT_KEYS is widened by that key in a patched generator copy (S33 verification 15: that widening survived every section)
    nt_bind = lambda c: next(x for x in c["children"] if x["child_id"] == "MCA_NT").update(platelet_bind_rate=1.1 * next(x for x in c["children"] if x["child_id"] == "MCA_NT")["platelet_bind_rate"])
    rc, _built, last = _s33_generate(["MCA_NT"], mutate_controls=nt_bind, drop=("MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA)
    assert rc != 0 and "MCA_NT differs from its gate MCA_GATE in ['platelet_bind_rate']" in last, (rc, last[:400])
    print(f"   s33 oi123: refused a second clot child (MCA_NT) that differs from its gate in platelet_bind_rate: ...{last[-100:]}")
    rc, built, last = _s33_generate(["MCA_NT"], mutate_controls=nt_bind, drop=("MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA,
                                    patch_generator=('Y_MM_LT_CLOT_KEYS = frozenset({"network_critical_stretch",', 'Y_MM_LT_CLOT_KEYS = frozenset({"platelet_bind_rate", "network_critical_stretch",'))
    assert rc == 0 and built == ["MCA_NT"], (rc, built, last[:300])
    print("   s33 oi123: can fail: with Y_MM_LT_CLOT_KEYS widened by platelet_bind_rate in a patched generator copy the same child generates")


def _s33_nt_section() -> None:
    import difflib
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    kids = {c["child_id"]: c for c in controls["children"]}
    assert "MCA_NT" in kids, "MCA_NT is not in the controls"
    nt, s29 = kids["MCA_NT"], kids["MCA_S29"]
    assert nt["series"] == "y_mca" and nt["mm_role"] == "lt" and nt["mm_seed_child"] == "MCA_GATE" and nt["end_time_s"] == s29["end_time_s"], nt["child_id"]
    assert (nt["network_damage_onset_stretch"], nt["network_critical_stretch"], nt["Gc_phys_j_m2"]) == (100, 100.25, 554.7), nt
    assert abs(nt["Gc_j_m2"] / (100 * s29["Gc_j_m2"]) - 1) < 1e-12, (nt["Gc_j_m2"], s29["Gc_j_m2"])
    only_keys = {k for k in set(nt) | set(s29) if nt.get(k) != s29.get(k)}
    assert only_keys == {"child_id", "network_damage_onset_stretch", "network_critical_stretch", "Gc_j_m2", "Gc_phys_j_m2", "role", "expectation", "_what_a_failing_run_looks_like", "_every_number_and_its_source"}, only_keys
    tree = {}

    def keep(root: Path) -> None:
        for p in (root / "runs" / "MCA_NT").rglob("*"):
            if p.is_file():
                tree[p.relative_to(root / "runs" / "MCA_NT").as_posix()] = p.read_bytes()
    rc, built, last = _s33_generate(["MCA_NT"], inspect=keep, drop=("MCA_S29", "MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA)
    assert rc == 0 and built == ["MCA_NT"] and tree, (rc, built, last)

    def compare(root: Path) -> None:
        a = {p.relative_to(root / "runs" / "MCA_S29").as_posix(): p.read_bytes() for p in (root / "runs" / "MCA_S29").rglob("*") if p.is_file()}
        assert sorted(a) == sorted(tree), set(a) ^ set(tree)
        differ = sorted(f for f in a if a[f] != tree[f])
        assert set(differ) <= {"child.json", "constant/phaseClotProperties", "system/controlDict"}, differ
        ch = [l for l in difflib.unified_diff(a["constant/phaseClotProperties"].decode().splitlines(), tree["constant/phaseClotProperties"].decode().splitlines(), n=0, lineterm="")
              if l[:1] in "+-" and l[:3] not in ("+++", "---")]
        got = {}
        for l in ch:
            if l[0] == "+":
                k, v = l[1:].replace(";", "").split()[:2]
                got[k] = v
        want = {"networkDamageOnsetStretch": "100.0", "networkCriticalStretch": "100.25", "Gc": repr(nt["Gc_j_m2"])}
        assert len(ch) == 6 and got == want, (got, want, ch)
        print(f"   s33 nt: MCA_NT generates alone; its phaseClotProperties differ from MCA_S29's in exactly {want}; files that differ at all: {differ}")
    rc, built, last = _s33_generate(["MCA_S29"], inspect=compare, drop=("MCA_NT", "MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA)
    assert rc == 0 and built == ["MCA_S29"], (rc, built, last)
    # the series holds TWO clot children (MCA_S29 and MCA_NT): accepted by the pairs rule; the launch set of both is 8.642 GiB, over the cap, so the cap is switched off in
    # the patched copy so that the pairs rule is the one under test; and the rule shown to be what lets it through (the old "once per series" restored: refused)
    rc, built, last = _s33_generate(["MCA_S29", "MCA_NT"], drop=("MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA, patch_generator=(Y_LAUNCH_CAP_HEAD + Y_LAUNCH_CAP_TEST, Y_LAUNCH_CAP_HEAD + "        if False:"))
    assert rc == 0 and built == ["MCA_NT", "MCA_S29"], (rc, built, last)
    rc, built, last = _s33_generate(["MCA_S29", "MCA_NT"], drop=("MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA, patch_generator=('(r in by_role and r != "lt")', "r in by_role"))
    assert rc != 0 and "once per series" in last, (rc, last[:300])
    print("   s33 nt: MCA_S29 and MCA_NT generate together under the pairs rule (cap switched off in the copy); with the old once-per-series rule restored the same controls are refused")


def _s33_cap_section() -> None:
    """The 8 GiB output cap per LAUNCH SET (case design 2026-11-18 section 4 item 6, ruling D3), on the REAL controls: y_mca holds MCA_STEADY, MCA_GATE, MCA_S29, MCA_NT, MCA_RS_A, MCA_RS_B (11.725 GiB
    together). Refused: no filter, the series name, a launch set above 8 GiB (MCA_S29 + MCA_NT, 8.642 GiB), each for the batch cap and nothing else. Accepted: every set of the notebook's LAUNCHES[88] and
    [90]. The per-child cap still binds a child alone. Each is shown to be what decides it: with the check removed in a patched generator copy the refused sets are accepted; with the check counting the whole
    series whatever the filter (the old rule), the accepted launch set is refused."""
    import importlib.util
    root_repo = Path(__file__).resolve().parents[3]
    nbs = importlib.util.spec_from_file_location("nbsel_cap", root_repo / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(nbs)
    nbs.loader.exec_module(nbsel)
    names = nbsel.notebook_names(nbsel.launch_cell(root_repo / "notebooks" / "AM2020_main_case_colab.ipynb"))
    anchor = Y_LAUNCH_CAP_HEAD + Y_LAUNCH_CAP_TEST
    for label, filt in (("no filter (the whole series)", []), ("the series name y_mca", ["y_mca"]), ("MCA_S29 and MCA_NT together (8.642 GiB)", ["MCA_S29", "MCA_NT"])):
        rc, built, last = filtered_generation(filt)
        assert rc != 0 and "series y_mca" in last and "over the 8.0 GiB batch cap" in last and "GiB together" in last, (label, rc, last[:300])
        print(f"   s33 cap: refused {label}: ...{last[-150:]}")
    rc, built, last = filtered_generation(["MCA_S29", "MCA_NT"])
    assert "8.642 GiB" in last, last[:300]
    for batch in (88, 90, 91):
        for lnum, (only, _h) in sorted(names["LAUNCHES"][batch].items()):
            filt = only.split()
            rc, built, last = filtered_generation(filt)
            assert rc == 0 and sorted(built) == sorted(filt), (batch, lnum, rc, built, last[:300])
            print(f"   s33 cap: BATCH {batch} launch {lnum} {filt}: generates, exactly its children")
    rc, built, last = filtered_generation(["MCA_S29", "MCA_NT"], patch_generator=(anchor, Y_LAUNCH_CAP_HEAD + "        if False:"))
    assert rc == 0 and sorted(built) == ["MCA_NT", "MCA_S29"], ("without the cap the 8.642 GiB set must be ACCEPTED", rc, last[:300])
    rc, built, last = filtered_generation(["MCA_NT"], patch_generator=(Y_LAUNCH_CAP_HEAD, Y_LAUNCH_CAP_HEAD.replace('for c in selected if', 'for c in controls["children"] if')))
    assert rc != 0 and "over the 8.0 GiB batch cap" in last, ("counting the whole series whatever the filter must REFUSE the one-child launch", rc, last[:300])
    print("   s33 cap: can fail: with the cap removed the 8.642 GiB set is ACCEPTED; with the cap counting the whole series whatever the filter, MCA_NT alone is REFUSED (the filter words are what decide it)")

    def child_cap(c):                      # MCA_NT's own child_cap_gib (4.45, copied from MCA_S29) dropped and the series' per-child cap lowered under its price (4.32 GiB): the child alone is refused, whatever the launch set
        nt = next(k for k in c["children"] if k["child_id"] == "MCA_NT")
        assert nt.pop("child_cap_gib", None) is not None, "MCA_NT names no child_cap_gib: the mutation would change nothing"
        c["series"]["y_mca"]["y_gate"]["wide"]["output"]["child_cap_gib"] = 3.0
    rc, built, last = filtered_generation(["MCA_NT"], mutate_controls=child_cap)
    assert rc != 0 and "per-child cap" in last, ("the per-child cap", rc, last[:300])
    print(f"   s33 cap: a child above its own cap is still refused, in a launch set of one: ...{last[-130:]}")


def _s33_pore_generate(child, mutate=None, patches=()):
    """ONE child generated alone in a scratch copy of the case (controls mutated, generator source patched, each anchor unique); (rc, last line, {file: text} of its constant/ dictionaries or None)."""
    with tempfile.TemporaryDirectory(prefix="am2020-s33-pore-") as tmp:
        root = build_case(Path(tmp), generate=False)
        cp = root / "constant" / "mainCaseControls.json"
        c = json.loads(cp.read_text())
        if mutate:
            mutate(c)
        cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        gp = root / "scripts" / "create_cases.py"
        g = gp.read_text()
        for old, new in patches:
            assert g.count(old) == 1, f"generator patch anchor {old[:70]!r} found {g.count(old)} times"
            g = g.replace(old, new)
        gp.write_text(g)
        done = subprocess.run([sys.executable, "-B", str(gp), child], capture_output=True, text=True)
        lines = (done.stdout + done.stderr).strip().splitlines()
        files = None
        if done.returncode == 0:
            files = {n: (root / "runs" / child / "constant" / n).read_text() for n in ("phaseClotProperties", "physicalProperties")}
        return done.returncode, (lines[-1] if lines else ""), files


def _s33_pore_section(only: str | None = None) -> None:
    """S33 F4 (design 2026-11-18-S33-fixes-release section 2.5, case-engineer 13): the solver's REQUIRED `nuPore` (the Darcy drag's viscosity) written by the generator. Positives: a Y child's nuPore is the units
    derivation's 7.026270456503014e-10 (not its nu); the Xu child's and a material_fixed child's equal their nu. Each negative is refused for its own words, and shown to be what refuses it: with that guard
    removed in a patched copy of the generator (anchors unique) the defective card is ACCEPTED, or caught by the NEXT layer, and the written file holds the defect. Run one alone: s33_tooling_checks('pore')
    runs all; _s33_pore_section('<key>') runs one (keys: positives, y_eq_nu, y_mu_blood, xu_plasma, key_missing_y, y_material_keys, fixed_bad, writer_skipped, key_in_physical, wrong_dims)."""
    NU_Y, NU_XU, NU_FX, PORE_Y = "2.0754521963824288e-09", "3.902439024390244e-06", "3.3333333333e-06", "7.026270456503014e-10"
    rd_pore = lambda files: re.findall(r"(?m)^nuPore \[0 2 -1 0 0 0 0\] (\S+);$", files["phaseClotProperties"])
    ser_chk = '_y_mm_close(series.get("nu_pore_m2_s"), d["nu_pore_sim_m2_s"], f"series {name}: nu_pore_m2_s")'
    props_rb = ', ("nuPore", d["nu_pore_sim_m2_s"])'
    pin = "y_mm_units.check_design(d, y_mm_units.SERIES_DESIGN[name])"
    non_y = 'if "y_mm" not in series and series["nu_pore_m2_s"] != series["nu_m2_s"]:'
    triple = "    if len(keys) != 3:"
    wr_call = "props_write_pore_viscosity(props, series, fixed)"
    rb = "        series_plasma_readback(case, props, child, series, fixed)\n"
    fixed_rule = '    fixed_pore_refusal(controls["material_fixed"])\n'
    dims = 'PORE_DIMS = "[0 2 -1 0 0 0 0]"\n'
    phys_write = '    replace_entry(case / "constant" / "physicalProperties", "nu", repr(float(series["nu_m2_s"])))\n'
    mat_keys = 'Y_MM_MATERIAL_KEYS = ("G0_phys_pa", "E1_phys_pa", "E2_phys_pa", "k_phys_m2", "Gc_phys_j_m2", "tau_v_phys_s", "network_release_phys_s", "mu_pore_phys_pa_s")'
    ran = []

    def want(key):
        if only is not None and only != key:
            return False
        ran.append(key)
        return True

    def refused(label, child, mutate, patches, words):
        rc, last, _ = _s33_pore_generate(child, mutate, patches)
        assert rc != 0 and words in last, f"{label}: {rc} {last[:300]}"
        return last

    if want("positives"):
        rc, last, f = _s33_pore_generate("MCA_S29")
        assert rc == 0, last
        assert rd_pore(f) == [PORE_Y] and PORE_Y != NU_Y, rd_pore(f)
        assert abs(float(PORE_Y) / float(NU_Y) - 1.30 / 3.84) < 1e-12 and "nuPore" not in f["physicalProperties"]
        rc, last, f = _s33_pore_generate("xu5_g250")
        assert rc == 0 and rd_pore(f) == [NU_XU] and f"nu [0 2 -1 0 0 0 0] {NU_XU};" in f["phaseClotProperties"], (rc, last)
        rc, last, f = _s33_pore_generate("P73_G4_r3_40")
        assert rc == 0 and rd_pore(f) == [NU_FX], (rc, last)
        print(f"   s33 pore: MCA_S29 nuPore {PORE_Y} (nu {NU_Y}, ratio 1.30/3.84); xu5_g250 nuPore = nu {NU_XU} (an Xu card with nuPore equal to nu PASSES); P73_G4_r3_40 nuPore = material_fixed nu {NU_FX}; physicalProperties holds none")

    if want("y_eq_nu"):
        eq = lambda c: c["series"]["y_mca"].__setitem__("nu_pore_m2_s", c["series"]["y_mca"]["nu_m2_s"])
        refused("a Y card with nuPore equal to nu", "MCA_S29", eq, (), "series y_mca: nu_pore_m2_s")
        refused("the series check removed: the written-file read-back", "MCA_S29", eq, ((ser_chk, "pass"),), "phaseClotProperties nuPore")
        rc, last, f = _s33_pore_generate("MCA_S29", eq, ((ser_chk, "pass"), (props_rb, "")))
        assert rc == 0 and rd_pore(f) == [NU_Y], (rc, last)
        print("   s33 pore: a Y card with nuPore equal to nu is REFUSED by the series check; with it removed the written-file read-back refuses; with both removed it is ACCEPTED and the file holds nuPore = nu")

    if want("y_mu_blood"):
        blood = lambda c: (c["series"]["y_mca"]["y_mm"]["material_phys"].__setitem__("mu_pore_phys_pa_s", 3.84e-3), c["series"]["y_mca"].__setitem__("nu_pore_m2_s", c["series"]["y_mca"]["nu_m2_s"]))
        refused("a Y card whose mu_pore is the blood's, nu_pore consistent with it", "MCA_S29", blood, (), "nu_pore_sim_m2_s derives to")
        rc, last, f = _s33_pore_generate("MCA_S29", blood, ((pin, "pass"),))
        assert rc == 0 and rd_pore(f) == [NU_Y], (rc, last)
        print("   s33 pore: a Y card with the blood's 3.84 mPa s as its pore viscosity (both keys consistent) is REFUSED by the units pin 7.0262e-10; with the pin removed it is ACCEPTED")

    if want("xu_plasma"):
        plasma = lambda c: c["series"]["xu2017_fig5"].__setitem__("nu_pore_m2_s", 1.268e-06)
        refused("an Xu card with a plasma pore value", "xu5_g250", plasma, (), "only a Y series")
        rc, last, f = _s33_pore_generate("xu5_g250", plasma, ((non_y, "if False:"),))
        assert rc == 0 and rd_pore(f) == ["1.268e-06"], (rc, last)
        print("   s33 pore: a non-Y series whose nu_pore_m2_s differs from its nu is REFUSED (only a Y series has a pore viscosity of its own); with the rule removed it is ACCEPTED and written")

    if want("key_missing_y"):
        drop = lambda c: c["series"]["y_mca"].pop("nu_pore_m2_s")
        refused("a Y card with the key missing", "MCA_S29", drop, (), "declares rho_kg_m3 without its pair")
        refused("the pair rule removed: the units check", "MCA_S29", drop, ((triple, "    if False:"),), "series y_mca: nu_pore_m2_s")
        refused("both removed: the written-file read-back", "MCA_S29", drop, ((triple, "    if False:"), (ser_chk, "pass")), "phaseClotProperties nuPore")
        drop_x = lambda c: c["series"]["xu2017_fig5"].pop("nu_pore_m2_s")
        refused("an Xu card with the key missing", "xu5_g250", drop_x, (), "declares rho_kg_m3 without its pair")
        print("   s33 pore: a Y or Xu card with nu_pore_m2_s missing is REFUSED by the plasma-triple rule; the Y card with that rule removed is refused by the units check, and with both removed by the read-back (three layers, each seen to fire)")

    if want("y_material_keys"):
        mat = lambda c: c["series"]["y_mca"]["y_mm"]["material_phys"]
        refused("a Y card without mu_pore_phys_pa_s", "MCA_S29", lambda c: mat(c).pop("mu_pore_phys_pa_s"), (), "y_mm.material_phys holds")
        refused("a Y card with mu_pore_phys_pa_s 0", "MCA_S29", lambda c: mat(c).__setitem__("mu_pore_phys_pa_s", 0.0), (), "must be a positive number")
        refused("the key list without mu_pore (the old tuple): a key nobody reads", "MCA_S29", None, ((mat_keys, mat_keys.replace(', "mu_pore_phys_pa_s")', ")")),), "y_mm.material_phys holds")
        print("   s33 pore: a Y card without mu_pore_phys_pa_s, or with 0, is REFUSED by the closed key list; with the key dropped from Y_MM_MATERIAL_KEYS the card that carries it is REFUSED as holding an extra key (the key is read, not inert)")

    if want("fixed_bad"):
        for label, value, words in (("missing", None, "must be a positive number"), ("zero", 0.0, "must be a positive number"), ("not its nu", 1.0e-06, "differs from nu_m2_s")):
            def mut(c, value=value):
                if value is None:
                    c["material_fixed"].pop("nu_pore_m2_s")
                else:
                    c["material_fixed"]["nu_pore_m2_s"] = value
            refused(f"material_fixed nu_pore_m2_s {label}", "P73_G4_r3_40", mut, (), words)
        rc, last, f = _s33_pore_generate("P73_G4_r3_40", lambda c: c["material_fixed"].__setitem__("nu_pore_m2_s", 1.0e-06), ((fixed_rule, "    pass\n"),))
        assert rc == 0 and rd_pore(f) == ["1e-06"], (rc, last)
        print("   s33 pore: material_fixed nu_pore_m2_s missing / zero / not its nu is REFUSED; the 'not its nu' case with the rule removed is ACCEPTED and written (the rule is what refuses it)")

    if want("writer_skipped"):
        refused("a writer that skips nuPore (the template carries none)", "xu5_g250", None, ((wr_call, "pass"),), "holds nuPore 0 times")
        rc, last, f = _s33_pore_generate("xu5_g250", None, ((wr_call, "pass"), (rb, "        pass\n")))
        assert rc == 0 and rd_pore(f) == [] and "nuPore" not in f["phaseClotProperties"], (rc, last)
        print("   s33 pore: a writer that skips nuPore is REFUSED by the read-back (zero entries); with the read-back removed the file has no nuPore (the solver would stop at construction)")

    if want("key_in_physical"):
        put = (phys_write, phys_write + '    _pp = case / "constant" / "physicalProperties"\n    _pp.write_text(_pp.read_text() + "nuPore [0 2 -1 0 0 0 0] 7.0262e-10;\\n")\n')
        refused("nuPore written into physicalProperties", "xu5_g250", None, (put,), "physicalProperties holds nuPore")
        rc, last, f = _s33_pore_generate("xu5_g250", None, (put, (rb, "        pass\n")))
        assert rc == 0 and "nuPore [0 2 -1 0 0 0 0] 7.0262e-10;" in f["physicalProperties"], (rc, last)
        print("   s33 pore: nuPore written into physicalProperties (silently inert there) is REFUSED by the read-back; with it removed the file holds the key and the run would not see it")

    if want("wrong_dims"):
        bad = (dims, 'PORE_DIMS = "[0 0 0 0 0 0 0]"\n')
        refused("nuPore written dimensionless", "xu5_g250", None, (bad,), "not written as a dimensioned scalar")
        rc, last, f = _s33_pore_generate("xu5_g250", None, (bad, (rb, "        pass\n")))
        assert rc == 0 and "nuPore [0 0 0 0 0 0 0] " in f["phaseClotProperties"], (rc, last)
        print("   s33 pore: nuPore written with other dimensions is REFUSED by the read-back (it checks a literal, not the writer's constant); with it removed the file holds the wrong dimensions")
    assert ran, f"no S33 pore section named {only!r}"


def s33_tooling_checks(only: str | None = None) -> None:
    sections = (("hentry", _s33_hentry_section), ("oi123", _s33_oi123_section), ("nt", _s33_nt_section), ("cap", _s33_cap_section), ("pore", _s33_pore_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S33 tooling section named {only!r}"


# ---- S34 flat-fork tip-tear series (design research/designs/2026-11-19-case-fork-tip-tear.md rev. 3, section 3, 5, 10; docket research/investigations/20261119-1411-case-fork-tip-tear/; BATCH 91) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s34tt_checks('<section>')"   (sections: gen, expect, refusals, patched, units, preempt, batch91; about 30 s per generation)
#   gen       each new child generates alone; its controls entry differs from MCA_S29's only in the keys its cell names; its generated files differ from MCA_S29's in child.json and constant/phaseClotProperties only,
#             and the dictionary differs in exactly the lines its cell names (G, E1, E2 for 36.5 kPa; the two stretches for 1.50 / 1.80); the clot block and the write plan (4.321 GiB) are MCA_S29's.
#   expect    B, C and D carry design section 8 verbatim in `expectation`, BATCH 91's text carries it for A; every key a failing-run and source key; each plant (a line removed, a word altered) is refused.
#   refusals  R1-R7, R9 and the non-Y series: each one-key negative in a scratch controls is refused for its own words (see the table in design section 5).
#   patched   R8 and R10: the writer that keeps the series' G is refused by the readback and, with the readback removed, writes the defect; the exemption's key set too narrow is refused as "differs from its gate".
#   units     R11: y_gate/y_mm_units.py exits 0; four defects planted in a copy (E1 = G0, a child_material that ignores G0, the table at 29.3 kPa, the E2 ratio dropped) each make it exit 1.
#   preempt   the s32 negative "the source edited, the probe not" with the three ids absent from its tuple is pre-empted by the pairs rule ("differs from its gate"), and with them present it fails on "differs from its source".
#   batch91   the notebook's BATCH 91: BATCHES / LAUNCHES / seeds / restarts / launch_plan refusals; every launch's filter generates by itself, one child, 4.321 GiB.
S34TT_DESIGN = "research/designs/2026-11-19-case-fork-tip-tear.md"
S34TT_SOURCES = {"MCA_TT_S29_R18": ("B", False, True), "MCA_TT_S36_R155": ("C", True, False), "MCA_TT_S36_R18": ("D", True, True)}      # id: (cell, stiffer, more cohesive)


def _s34tt_edit(pid, **kw):
    """a controls mutation: the child (or each of a tuple of children) updated with kw; a value of KeyError removes the key"""
    def m(c):
        for x in c["children"]:
            if x["child_id"] in ((pid,) if isinstance(pid, str) else pid):
                for k, v in kw.items():
                    if v is KeyError:
                        x.pop(k)
                    else:
                        x[k] = v
    return m


def _s34tt_tree(cid):
    """{relative path: bytes} of the generated child `cid`, generated alone (every other y_mca clot child and probe dropped from the scratch controls)"""
    tree = {}

    def keep(root):
        for p in (root / "runs" / cid).rglob("*"):
            if p.is_file():
                tree[p.relative_to(root / "runs" / cid).as_posix()] = p.read_bytes()
    drop = tuple(k for k in ("MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29") + S34_OTHER_Y_MCA if k != cid)
    rc, built, last = _s33_generate([cid], inspect=keep, drop=drop)
    assert rc == 0 and built == [cid] and tree, (cid, rc, built, last[:300])
    return tree


def _s34tt_gen_section() -> None:
    import difflib
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    kids = {c["child_id"]: c for c in controls["children"]}
    s29 = kids["MCA_S29"]
    always = {"child_id", "role", "expectation", "_what_a_failing_run_looks_like", "_every_number_and_its_source"}
    trees = {cid: _s34tt_tree(cid) for cid in ("MCA_S29",) + S34TT_CHILDREN}
    for cid, (cell, stiff, coh) in S34TT_SOURCES.items():
        k = kids[cid]
        assert k["series"] == "y_mca" and k["mm_role"] == "lt" and k["mm_seed_child"] == "MCA_GATE", cid
        want = set(always) | ({"G0_phys_pa", "skeleton_law_coeffs"} if stiff else set()) | ({"network_damage_onset_stretch", "network_critical_stretch"} if coh else set())
        got = {x for x in set(k) | set(s29) if k.get(x) != s29.get(x)}
        assert got == want, (cid, got ^ want)
        assert (k["network_damage_onset_stretch"], k["network_critical_stretch"]) == ((1.5, 1.8) if coh else (1.3, 1.55)), cid
        assert (k.get("G0_phys_pa") == 36500.0) == stiff, cid
        a, b = trees["MCA_S29"], trees[cid]
        assert sorted(a) == sorted(b), (cid, set(a) ^ set(b))
        differ = sorted(f for f in a if a[f] != b[f])
        assert differ == ["child.json", "constant/phaseClotProperties"], (cid, differ)
        ch = {l[1:].replace(";", "").split()[0]: l[1:].replace(";", "").split()[1] for l in difflib.unified_diff(a["constant/phaseClotProperties"].decode().splitlines(), b["constant/phaseClotProperties"].decode().splitlines(), n=0, lineterm="")
              if l[:1] == "+" and l[:3] != "+++"}
        want_p = {**({"networkCriticalStretch": "1.8", "networkDamageOnsetStretch": "1.5"} if coh else {}),
                  **({"G": repr(k["skeleton_law_coeffs"]["E1_pa"] * 0.5), "E1": repr(k["skeleton_law_coeffs"]["E1_pa"]), "E2": repr(k["skeleton_law_coeffs"]["E2_pa"])} if stiff else {})}
        assert ch == want_p, (cid, ch, want_p)
        ja, jb = json.loads(a["child.json"]), json.loads(b["child.json"])
        dj = {x for x in set(ja) | set(jb) if ja.get(x) != jb.get(x)}
        assert dj <= {"child_id", "role", "G_pa", "s16"} and ja["clot"] == jb["clot"] and ja["write_plan"] == jb["write_plan"] and ja["y_gate"] == jb["y_gate"], (cid, dj)
        assert abs(jb["write_plan"]["gib"] - 4.321) < 5e-4 and jb["write_plan"]["gib"] <= 4.4, jb["write_plan"]["gib"]
        print(f"   s34tt gen: {cid} (cell {cell}) generates alone; controls differ from MCA_S29 in {sorted(got - always)} (+ the five text keys); files differ in child.json and phaseClotProperties only: {ch}; clot block, y_gate and write plan "
              f"({jb['write_plan']['gib']:.3f} GiB) are MCA_S29's")


def _s34tt_expect_section() -> None:
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    kids = {c["child_id"]: c for c in controls["children"]}
    d = (S262_REPO / S34TT_DESIGN).read_text()
    sec8 = d[d.index("## 8. Pre-registration"):d.index("## 9. What the series will not claim")].rstrip("\n")
    assert len(sec8) > 15000 and "P4b" in sec8 and "W5 stall and progress" in sec8, len(sec8)
    lines8 = [l for l in sec8.split("\n") if l.strip()]
    import importlib.util
    nbs = importlib.util.spec_from_file_location("nbsel_s34tt_e", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(nbs)
    nbs.loader.exec_module(nbsel)
    names = nbsel.notebook_names(nbsel.launch_cell(S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"))
    text91 = names["BATCHES"][91][2]

    def defects(texts: dict) -> list:
        out = []
        for who, t in texts.items():
            missing = [l for l in lines8 if l not in t]
            if missing:
                out.append(f"{who}: {len(missing)} lines of design section 8 are not verbatim ({missing[0][:60]!r}...)")
        return out
    good = {cid: kids[cid]["expectation"] for cid in S34TT_CHILDREN}
    good["BATCH 91 text (cell A)"] = text91
    assert defects(good) == [], defects(good)
    for cid in S34TT_CHILDREN:
        k = kids[cid]
        for key in ("role", "_what_a_failing_run_looks_like"):
            assert isinstance(k[key], str) and len(k[key]) > 200, (cid, key)
        assert set(k["_every_number_and_its_source"]) >= {"inherited", "launch", "price_basis, child_cap_gib, wall_budget_h, end_time_s, write_schedule"}, cid
        banner = "31.091623850730134" if S34TT_SOURCES[cid][1] else "24.958481611681997"
        assert banner in k["_what_a_failing_run_looks_like"], (cid, "the failing-run text names the child's own banner G")
    assert kids["MCA_S29"]["expectation"] != sec8 and "G0_phys_pa" not in kids["MCA_S29"], "MCA_S29's entry is untouched"
    for label, texts in (("a line removed from MCA_TT_S29_R18", {"x": good["MCA_TT_S29_R18"].replace(lines8[5], "")}), ("a word altered in MCA_TT_S36_R18", {"x": good["MCA_TT_S36_R18"].replace("Predicted before the run", "Predicted after the run")}),
                         ("the BATCH 91 text without P4b", {"x": text91.replace("P4b", "P4c")}), ("an empty expectation", {"x": ""})):
        assert defects(texts), label
    print(f"   s34tt expect: MCA_TT_S29_R18, MCA_TT_S36_R155 and MCA_TT_S36_R18 carry the {len(lines8)} non-blank lines of design section 8 verbatim, so does BATCH 91's text (cell A); each failing-run key names the child's own banner; 4 plants refused")


def _s34tt_refusals_section() -> None:
    C, B = "MCA_TT_S36_R155", "MCA_TT_S29_R18"
    kids = {c["child_id"]: c for c in json.loads((CASE / "constant" / "mainCaseControls.json").read_text())["children"]}
    s29c, cc = kids["MCA_S29"]["skeleton_law_coeffs"], kids[C]["skeleton_law_coeffs"]
    keep_c = tuple(k for k in ("MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29") + S34_OTHER_Y_MCA if k != C)
    keep_b = tuple(k for k in ("MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29") + S34_OTHER_Y_MCA if k != B)
    ratio = kids["MCA_S29"]["skeleton_law_coeffs"]["E2_pa"] / kids["MCA_S29"]["skeleton_law_coeffs"]["E1_pa"]
    cases = (
        ("R1 G0_phys_pa on the gate (it has no clot: the key would be inert)", ["MCA_S29"], _s34tt_edit("MCA_GATE", G0_phys_pa=36500.0), ("MCA_NT", "MCA_RS_A", "MCA_RS_B") + S34_OTHER_Y_MCA, "MCA_GATE: G0_phys_pa is read only for an lt (clot) child"),
        ("R2 G0_phys_pa NaN", [C], _s34tt_edit(C, G0_phys_pa=float("nan")), keep_c, "G0_phys_pa nan must be a finite number above 0"),
        ("R2 G0_phys_pa 0", [C], _s34tt_edit(C, G0_phys_pa=0), keep_c, "G0_phys_pa 0 must be a finite number above 0"),
        ("R2 G0_phys_pa -1", [C], _s34tt_edit(C, G0_phys_pa=-1), keep_c, "G0_phys_pa -1 must be a finite number above 0"),
        ("R2 G0_phys_pa True (a bool is not a number)", [C], _s34tt_edit(C, G0_phys_pa=True), keep_c, "G0_phys_pa True must be a finite number above 0"),
        ("R2 G0_phys_pa as a string", [C], _s34tt_edit(C, G0_phys_pa="36500"), keep_c, "G0_phys_pa '36500' must be a finite number above 0"),
        ("R3 G0_phys_pa 36500 with MCA_S29's coefficients", [C], _s34tt_edit(C, skeleton_law_coeffs=dict(s29c)), keep_c, "skeleton_law_coeffs.E1_pa (the child's own G0_phys_pa) is 49.91696322336399, the derivation says 62.18324770146027"),
        ("R4 the 36.5 coefficients with no G0_phys_pa", [C], _s34tt_edit(C, G0_phys_pa=KeyError), keep_c, "skeleton_law_coeffs.E1_pa (the series' derivation (a child that wants another stiffness names G0_phys_pa)) is 62.18324770146027, the derivation says 49.91696322336399"),
        ("R5 E2 = E1 (off the series' ratio, E1 right)", [C], _s34tt_edit(C, skeleton_law_coeffs=dict(cc, E2_pa=cc["E1_pa"])), keep_c, "skeleton_law_coeffs.E2_pa (the child's own G0_phys_pa)"),
        ("R5 E2 at the 29.3 kPa value on the 36.5 kPa child", [C], _s34tt_edit(C, skeleton_law_coeffs=dict(cc, E2_pa=s29c["E2_pa"])), keep_c, "skeleton_law_coeffs.E2_pa (the child's own G0_phys_pa)"),
        ("R6 G_pa 24.958 (the series' G) on C and its gate, E1 62.18", [C], _s34tt_edit((C, "MCA_GATE"), G_pa=24.958481611681997), keep_c, f"{C}: G_pa 24.958481611681997 disagrees with 0.5*E1_pa = 31.091623850730134"),
        ("R7 D1 0.2 on C", [C], _s34tt_edit(C, skeleton_law_coeffs=dict(cc, D1=0.2)), keep_c, "skeleton_law_coeffs.D1"),
        ("R7 kappa 1.0 on C", [C], _s34tt_edit(C, skeleton_law_coeffs=dict(cc, kappa=1.0)), keep_c, "skeleton_law_coeffs.kappa"),
        ("R9 platelet_bind_rate x1.1 on C (the exemption does not widen)", [C], _s34tt_edit(C, platelet_bind_rate=1.1 * kids[C]["platelet_bind_rate"]), keep_c, f"{C} differs from its gate MCA_GATE in ['platelet_bind_rate']"),
        ("R9 n_correctors 5 on B", [B], _s34tt_edit(B, n_correctors=5), keep_b, f"{B} differs from its gate MCA_GATE in ['n_correctors']"),
        ("the rupture pair on B: onset 1.9 above critical 1.8 (the existing rule holds for the new children)", [B], _s34tt_edit(B, network_damage_onset_stretch=1.9), keep_b, "must exceed network_damage_onset_stretch"),
        ("G0_phys_pa on a non-Y series child (it would be silently inert)", ["xu5_g250"], _s34tt_edit("xu5_g250", G0_phys_pa=36500.0), (), "xu5_g250: G0_phys_pa is read only by the series y_mm, y_mca, y_mcu"),
    )
    for label, filt, fn, drop, why in cases:
        rc, _built, last = _s33_generate(filt, mutate_controls=fn, drop=drop)
        assert rc != 0 and why in last, (label, rc, last[:500], why)
        print(f"   s34tt refusals: refused {label}: ...{last[-120:]}")
    # the SAME controls, valid (no mutation): C and B generate (the negatives above are the mutation's, not the child's)
    for cid, drop in ((C, keep_c), (B, keep_b)):
        rc, built, last = _s33_generate([cid], drop=drop)
        assert rc == 0 and built == [cid], (cid, rc, last[:300])
    print("   s34tt refusals: the unmutated children MCA_TT_S36_R155 and MCA_TT_S29_R18 generate (each refusal above is its mutation's)")


def _s34tt_patched_section() -> None:
    C, B = "MCA_TT_S36_R155", "MCA_TT_S29_R18"
    drop_c = tuple(k for k in ("MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29") + S34_OTHER_Y_MCA if k != C)
    drop_b = tuple(k for k in ("MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29") + S34_OTHER_Y_MCA if k != B)
    series_g = ('"G": s25_g_pa(child),', '"G": y_mm_derived(series)["G0_sim_pa"],')                  # R8: the writer uses the SERIES' G (24.958) for a child whose own is 31.0916
    s25_rb = ("        if len(w) != 1 or float(w[0]) != value:", "        if False:")                                  # the S25 read-back of G == E1/2 (the first layer) removed
    y_rb = ('("G", d["G0_sim_pa"]), ', "")                                                              # y_mm_props_readback's G removed (the second layer)
    rc, built, last = _s33_generate([C], drop=drop_c, patch_generator=series_g)
    assert rc != 0 and "G written as ['24.958481611681997']; under valanisLandelTrilinear it must be exactly E1/2 = 31.091623850730134" in last, (rc, last[:400])
    print(f"   s34tt patched: R8 a writer that keeps the series' G for MCA_TT_S36_R155 is refused by the first layer, the S25 read-back of the WRITTEN G against E1/2: ...{last[-110:]}")
    rc, built, last = _s33_generate([C], drop=drop_c, patch_generator=[series_g, s25_rb])
    assert rc != 0 and "phaseClotProperties G is 24.958481611681997, the derivation says 31.091623850730134" in last, (rc, last[:400])
    print(f"   s34tt patched: R8 with the S25 layer removed the same writer is refused by y_mm_props_readback against the child's own derivation: ...{last[-110:]}")
    written = {}

    def keep(root):
        written["props"] = (root / "runs" / C / "constant" / "phaseClotProperties").read_text()
    rc, built, last = _s33_generate([C], drop=drop_c, patch_generator=[series_g, s25_rb, y_rb], inspect=keep)
    assert rc == 0 and built == [C] and re.search(r"(?m)^G 24\.958481611681997;", written["props"]) and "G 31.09" not in written["props"], (rc, last[:300])
    print("   s34tt patched: can fail: with both read-backs removed the same writer ACCEPTS and the written phaseClotProperties holds G 24.958481611681997 (the defect the two layers catch)")
    keys = 'Y_MM_LT_CLOT_KEYS = frozenset({"network_critical_stretch", "network_damage_onset_stretch", "Gc_phys_j_m2", "Gc_j_m2", "G0_phys_pa", "skeleton_law_coeffs"})'
    for label, cid, drop, new, frag in (
            ("skeleton_law_coeffs out of the exempt keys: C", C, drop_c, keys.replace(', "skeleton_law_coeffs"', ""), f"{C} differs from its gate MCA_GATE in ['skeleton_law_coeffs']"),
            ("G0_phys_pa out of the exempt keys: C", C, drop_c, keys.replace(', "G0_phys_pa"', ""), f"{C} differs from its gate MCA_GATE in ['G0_phys_pa']"),
            ("network_critical_stretch out of the exempt keys: B", B, drop_b, keys.replace('"network_critical_stretch", ', ""), f"{B} differs from its gate MCA_GATE in ['network_critical_stretch']")):
        rc, _b, last = _s33_generate([cid], drop=drop, patch_generator=(keys, new))
        assert rc != 0 and frag in last, (label, rc, last[:400])
        print(f"   s34tt patched: R10 {label} is refused as a physics difference from its gate: ...{last[-110:]}")
    rc, built, last = _s33_generate([C], drop=drop_c, patch_generator=(keys, keys.replace('"G0_phys_pa", "skeleton_law_coeffs"', '"G0_phys_pa", "skeleton_law_coeffs", "platelet_bind_rate"')), mutate_controls=_s34tt_edit(C, platelet_bind_rate=1.1 * 5.04))
    assert rc == 0 and built == [C], (rc, last[:300])
    print("   s34tt patched: R10 can fail the other way: with the exempt set widened by platelet_bind_rate the 10% change on C generates (the key set, not the child, is what holds it)")


def _s34tt_units_section() -> None:
    src = (YMM_SCRIPTS / "y_gate" / "y_mm_units.py")
    ok = subprocess.run([sys.executable, "-B", str(src)], capture_output=True, text=True)
    assert ok.returncode == 0 and "y_mm_units self-test ok" in ok.stdout, (ok.returncode, ok.stdout, ok.stderr[-300:])
    text = src.read_text()
    plants = (("E1 = G0 (the factor 2 dropped)", "    e1 = 2.0 * g0_phys * s_r\n", "    e1 = g0_phys * s_r\n", "E1_sim_pa"),
              ("a child_material that ignores the child's G0", '    return {"G0_sim_pa": g0_phys * s_r,', '    g0_phys = material_phys["G0_phys_pa"]\n    return {"G0_sim_pa": g0_phys * s_r,', "36.5 kPa"),
              ("the 36.5 kPa table written at the 29.3 kPa values", "DESIGN_Y_MCA_G365 = dict(DESIGN, G0_sim_pa=(31.09, 1e-3), E1_sim_pa=(62.18, 1e-3), E2_sim_pa=(37.13, 1e-3))", "DESIGN_Y_MCA_G365 = dict(DESIGN, G0_sim_pa=(24.96, 1e-3), E1_sim_pa=(49.92, 1e-3), E2_sim_pa=(29.80, 1e-3))", "G0_sim_pa"),
              ("E2 left at the series' E2 (the ratio dropped)", '"E2_sim_pa": e1 * (material_phys["E2_phys_pa"] / material_phys["E1_phys_pa"])}', '"E2_sim_pa": material_phys["E2_phys_pa"] * s_r}', "E2_sim_pa"))
    for label, old, new, frag in plants:
        assert text.count(old) == 1, (label, text.count(old))
        with tempfile.TemporaryDirectory(prefix="am2020-s34tt-units-") as tmp:
            q = Path(tmp) / "y_mm_units.py"
            q.write_text(text.replace(old, new))
            bad = subprocess.run([sys.executable, "-B", str(q)], capture_output=True, text=True)
        assert bad.returncode != 0 and "y_mm_units:" in bad.stderr, (label, bad.returncode, bad.stderr[-300:])
        print(f"   s34tt units: exit 0 on the real file; with {label} planted in a copy it exits {bad.returncode}: {bad.stderr.strip().splitlines()[-1][:150]}")


def _s34tt_preempt_section() -> None:
    old3 = ("MCA_S29", "MCA_GATE", "MCA_NT")
    rc, _b, last = filtered_generation(["MCA_RS_A"], mutate_controls=_s34tt_edit(old3, n_correctors=5))
    assert rc != 0 and "differs from its gate MCA_GATE in ['n_correctors']" in last and "differs from its source" not in last and last.split()[1] in S34TT_CHILDREN, (rc, last[:300])
    print(f"   s34tt preempt: with the three ids ABSENT from the s32 negative's tuple the pairs rule pre-empts it ('differs from its gate'; the first child named is {last.split()[1]}): ...{last[-90:]}")
    rc, _b, last = filtered_generation(["MCA_RS_A"], mutate_controls=_s34tt_edit(old3 + S34TT_CHILDREN + ("START_S37", "START_B"), n_correctors=5))      # the S37 start-up pair are clot children of the same gate
    assert rc != 0 and "differs from its source MCA_S29 in ['n_correctors']" in last, (rc, last[:300])
    print(f"   s34tt preempt: with the three ids in the tuple the negative fails for its own reason: ...{last[-90:]}")


def _s34tt_batch91_section() -> None:
    import importlib.util
    sp = importlib.util.spec_from_file_location("nbsel_s34tt", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    batch, batches = nbsel.parse(nbsel.source_of(nbp))
    assert batch == max(batches) and 91 in batches, (batch, max(batches))      # BATCH 91 by its number: 92 (the fixed-dt probe) is the newest
    assert batches[91].split() == ["MCA_S29", "MCA_TT_S29_R18", "MCA_TT_S36_R155", "MCA_TT_S36_R18"], batches[91]
    assert names["LAUNCHES"][91] == {1: ("MCA_S29", 9.7), 2: ("MCA_TT_S36_R18", 9.7), 3: ("MCA_TT_S29_R18", 9.7), 4: ("MCA_TT_S36_R155", 9.7)}, names["LAUNCHES"][91]      # launch order: A, D, B, C
    assert 91 in names["ONE_CORE_BATCHES"] and names["LAUNCH_CONCURRENCY"][91] == 1 and not names["REFERENCE_LIBRARY_BY_BATCH"].get(91), "BATCH 91 runs on the 1-core runtime, no reference library"
    fn = nbsel.launch_functions(nbsel.launch_cell(nbp))
    assert fn["SEED_LAUNCHES"][91] == (1, 2, 3, 4) == nbsel.SEED_LAUNCHES[91] and fn["RESTART_OPTIONAL"][91] == (1, 2, 3, 4) == nbsel.RESTART_OPTIONAL[91]
    launch_filters_generate(nbsel, 91, filtered_generation)       # each launch's filter generates by itself, exactly its one child (the whole batch is over the 8 GiB cap as one set)
    records = nbsel.check_launches(nbsel.launch_cell(nbp), CASE / "constant" / "mainCaseControls.json", 72)
    by = {(r["launch"], r.get("variant", "cold")): r for r in records if r["batch"] == 91}
    assert sorted(by) == [(n, v) for n in (1, 2, 3, 4) for v in ("cold", "restart")], sorted(by)
    want = {1: "MCA_S29", 2: "MCA_TT_S36_R18", 3: "MCA_TT_S29_R18", 4: "MCA_TT_S36_R155"}
    for (n, v), rec in by.items():
        a = rec["argv"]
        assert rec["children"] == [want[n]] and a[a.index("--only") + 1] == want[n] and "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1" and rec["library_passed"] == [], (n, v, a)
        assert ("--seed-from" in a and "--restart-from" not in a) if v == "cold" else ("--restart-from" in a and "--seed-from" not in a), (n, v, a)
    assert any("HELD" in ln or "ONLY AFTER A, B AND D" in ln for ln in by[(4, "cold")]["printed"]) and not any("STARTS ONLY AFTER A, B AND D" in ln for ln in by[(1, "cold")]["printed"]), "launch 4 prints that it is held"
    plan = lambda lnum, restart="", seed="": fn["launch_plan"](91, lnum, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"], 1, say=lambda _l: None,
                                                               one_core={"batches": names["ONE_CORE_BATCHES"], "threads": 1}, restart_from=restart, seed_from=seed)
    for label, args, frag in (("launch 1 with neither", (1, "", ""), "EXACTLY ONE of SEED_FROM"), ("launch 4 with both", (4, "r.tar.gz", "s.tar.gz"), "EXACTLY ONE of SEED_FROM"), ("launch 5", (5, "", "s.tar.gz"), "has launches [1, 2, 3, 4]")):
        try:
            plan(*args)
        except ValueError as error:
            assert frag in str(error), (label, str(error))
        else:
            raise AssertionError(f"BATCH 91 {label}: launch_plan accepted it")
    try:
        fn["launch_plan"](90, 1, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"], 1, say=lambda _l: None, one_core={"batches": names["ONE_CORE_BATCHES"], "threads": 1},
                          restart_from="r.tar.gz", seed_from="s.tar.gz")
    except ValueError as error:
        assert "SEED_FROM is read only by BATCH 87, 88 and 89" in str(error) and "BATCH 91" in str(error), str(error)[:300]
    else:
        raise AssertionError("BATCH 90 with a SEED_FROM: launch_plan accepted it")
    print("   s34tt batch91: BATCH 91 read by its number; launches {1: MCA_S29, 2: MCA_TT_S36_R18, 3: MCA_TT_S29_R18, 4: MCA_TT_S36_R155} 9.7 h each on the 1-core runtime, every launch seeded (session 1) or restarted (later), "
          "launch 4 printed as held; 3 launch_plan refusals and the BATCH 90 seed refusal shown; each launch's filter generates by itself (one child, 4.321 GiB)")


def s34tt_checks(only: str | None = None) -> None:
    sections = (("gen", _s34tt_gen_section), ("expect", _s34tt_expect_section), ("refusals", _s34tt_refusals_section), ("patched", _s34tt_patched_section), ("units", _s34tt_units_section),
                ("preempt", _s34tt_preempt_section), ("batch91", _s34tt_batch91_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S34 flat-fork section named {only!r}"


# ---- S34 fixed-dt probe of the held MCA_NT clot (BATCH 92 = FD_W alone, BATCH 94 = the three readers; design research/designs/2026-11-19-probe-held-clot-fixed-dt.md rev. 3, DECISIONS D5/D6 of
#      research/investigations/20261121-0135-b91-b92-s34-first-return/; build report PROBE-REV3-BUILD.md there; rev. 2's build reports research/investigations/20261119-1808-b88l3-mca-nt-stall/07, 08) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s34fd_checks('<section>')"   (sections: refusals, batches; about 8 min and 2 min)
#   refusals  the generator's fixed_dt refusals (create_cases.py fixed_dt_refusal, restart_probe_refusal and the kind's other readers), each one controls edit generated alone and refused for its stated words: the sibling-reader role deleted
#             (restart_from_child / restart_index refused), write_every_step marks a reader and is refused on the warm-up, restart_state_release s34 required of a reader and refused elsewhere, the reader's restart_price measured on the
#             returned run, restart_source_index above the warm-up's own (3873 accepted: the generator cannot see the tarball); the unmutated probe set FD_W FD_8 FD_7 FD_6 generates in matrix order; five of the rules each shown to be
#             what decides (a patched generator copy without it generates the same child).
#   batches   the notebook's BATCH 92 (FD_W alone) and BATCH 94 (FD_8 FD_7 FD_6, tarball restarts of FD_W's returned write): BATCHES / LAUNCHES / PROBE_LAUNCHES / PROBE_RUNS / ONE_CORE_BATCHES / LAUNCH_CONCURRENCY, each launch's filter
#             generates by itself (0.40 GiB; 5.95 GiB under the 8 GiB cap; the filters of BATCH 91 and 93 generate too), the exact runner argv (restart-from, no seed-from, --mkl-threads 1), launch_plan's refusals and the selector's check_fd_probe
#             refusing a reordered or merged launch.
FD_PROBE_DROP = ("MCA_S29", "MCA_RS_A", "MCA_RS_B") + S34TT_CHILDREN + S37_CHILDREN + PROBE96_CHILDREN       # (the S37 children repeat the readers, so a reader mutated alone would be refused by THEIR rule first) MCA_NT stays: FD_W restarts its state (restart_source_child); every other y_mca child is dropped so that the rule under test is the only one that can fire
FD_READERS = ("FD_8", "FD_7", "FD_6")


def _s34fd_refusals_section() -> None:
    edit = _s34tt_edit
    ws = "needs fixed_delta_t_s a finite number in (0, 1e-05]"
    fdw_price = {}

    def old_price(c):                 # a reader that keeps the WARM-UP's own price (MCA_NT's 189,927,388 B), not the returned write's
        for x in c["children"]:
            if x["child_id"] == "FD_W":
                fdw_price.update(x["restart_price"])
        for x in c["children"]:
            if x["child_id"] == "FD_8":
                x["restart_price"] = dict(fdw_price)
    cases = (
        ("fixed_dt FD_W without fixed_delta_t_s", edit("FD_W", fixed_delta_t_s=KeyError), ws),
        ("fixed_delta_t_s 0", edit("FD_W", fixed_delta_t_s=0), ws),
        ("fixed_delta_t_s 1e-4", edit("FD_W", fixed_delta_t_s=1e-4), ws),
        ("fixed_delta_t_s NaN", edit("FD_W", fixed_delta_t_s=float("nan")), ws),
        ("fixed_delta_t_s True", edit("FD_8", fixed_delta_t_s=True), ws),
        # the sibling-reader role is DELETED (rev. 3): a fixed_dt child is one role, a tarball restart
        ("FD_8 with restart_from_child (the deleted sibling-reader role)", edit("FD_8", restart_from_child="FD_W"), "are refused under restart_kind fixed_dt"),
        ("FD_8 with restart_index (the deleted sibling-reader role)", edit("FD_8", restart_index=3948), "are refused under restart_kind fixed_dt"),
        ("FD_W with restart_from_child", edit("FD_W", restart_from_child="FD_8"), "are refused under restart_kind fixed_dt"),
        ("FD_8 without its probe keys (neither source)", edit("FD_8", restart_source_child=KeyError, restart_source_index=KeyError, restart_probe_steps=KeyError), "the kind would be silently inert"),
        # the role follows the source
        ("FD_8 reads MCA_NT (a production source, so write_every_step would mark the warm-up)", edit("FD_8", restart_source_child="MCA_NT", restart_source_index=3373, stop_after_step=3423), "write_every_step marks a fixed_dt READING child"),
        ("FD_W with write_every_step", edit("FD_W", write_every_step=True), "write_every_step marks a fixed_dt READING child"),
        ("FD_8 without write_every_step (a reading child writes every step)", edit("FD_8", write_every_step=KeyError), "writes a full directory every step"),
        ("FD_8 reads FD_7 (another reader, not a warm-up)", edit("FD_8", restart_source_child="FD_7"), "is not a fixed_dt warm-up"),
        # restart_state_release: read by the generator and restart_driver
        ("FD_8 without restart_state_release", edit("FD_8", restart_state_release=KeyError), "must declare restart_state_release 's34'"),
        ("FD_8 restart_state_release s33", edit("FD_8", restart_state_release="s33"), "must declare restart_state_release 's34'"),
        ("FD_W with restart_state_release (its S33 state has no S34 markers)", edit("FD_W", restart_state_release="s34"), "on a fixed_dt warm-up"),
        # the write named by restart_source_index
        ("FD_8 restart_source_index 3373 (the warm-up's own copied start, not its run)", edit("FD_8", restart_source_index=3373, stop_after_step=3423), "must exceed its warm-up FD_W's own restart_source_index 3373"),
        ("FD_8 stop_after_step 3999 with 50 steps from 3948", edit("FD_8", stop_after_step=3999), "is not restart_source_index 3948 + restart_probe_steps 50"),
        ("FD_8 physics differs (n_correctors 5)", edit("FD_8", n_correctors=5), "differs from its warm-up FD_W in ['n_correctors']"),
        ("FD_7 at the same dt as FD_8", edit("FD_7", fixed_delta_t_s=5e-8), "at fixed_delta_t_s 5e-08: the readers of one warm-up differ in the step"),
        ("FD_6 with 40 steps", edit("FD_6", stop_after_step=3988, restart_probe_steps=40), "at least 50"),
        ("FD_W wall 3 h", edit("FD_W", wall_budget_h=3.0), "wall_budget_h"),
        ("FD_8 wall 3 h", edit("FD_8", wall_budget_h=3.0), "needs wall_budget_h in (0, 2.0]"),
        ("FD_6 wall 2.1 h (the reader cap is 2.0)", edit("FD_6", wall_budget_h=2.1), "needs wall_budget_h in (0, 2.0]"),
        ("FD_W restart_price removed", edit("FD_W", restart_price=KeyError), "restart_price must hold exactly"),
        ("FD_8 priced on MCA_NT's write (the warm-up's restart_price), not the returned run's", old_price, "a reading child's restart_price is measured on the returned run of its warm-up's write (run 20261120-205355"),
        ("the four fixed_dt children differ from MCA_NT alike (n_correctors 5: the readers equal the warm-up, the warm-up differs from its source)", edit(FD_CHILDREN, n_correctors=5), "FD_W: differs from its source MCA_NT in ['n_correctors']"),
    )
    ALL = list(FD_CHILDREN)
    for label, fn, want in cases:
        rc, _built, last = _s33_generate(ALL, mutate_controls=fn, drop=FD_PROBE_DROP)
        assert rc != 0 and want in last, (label, rc, want, last[:400])
        print(f"   s34fd refusals: refused {label}: ...{last[-110:]}")
    # restart_state_release on a child that is not a fixed_dt child: refused (the key would be silently inert). W_GATE_35, not a clot child of the y_mca gate (MCA_S29 is refused FIRST by the series rule "differs from its
    # gate": that shows the rule, not this guard) and not a restart probe (MCA_RS_A is refused by the probe's source-diff rule, xu5_g250 by the FSF parent check, each with the guard removed too): in the s262_wideclot
    # series nothing but the guard under test refuses the key, so the same child generates without it.
    rc, _built, last = _s33_generate(["W_GATE_35"], mutate_controls=edit("W_GATE_35", restart_state_release="s34"), drop=())
    assert rc != 0 and "restart_state_release is read only by a fixed_dt or adaptive_dt child" in last and "W_GATE_35" in last, (rc, last[:300])
    print(f"   s34fd refusals: refused restart_state_release on a child that is not fixed_dt (W_GATE_35): ...{last[-110:]}")
    rc, built, last = _s33_generate(["W_GATE_35"], mutate_controls=edit("W_GATE_35", restart_state_release="s34"), drop=(),
                                    patch_generator=('    if STATE_RELEASE_KEY in child and child.get(RESTART_KIND_KEY) not in ("fixed_dt", "adaptive_dt", PROBE_ARM_KIND):\n', "    if False:\n"))
    assert rc == 0 and built == ["W_GATE_35"], ("can fail: without the guard the same child must be ACCEPTED (silently inert)", rc, last[:300])
    print("   s34fd refusals: can fail: without the restart_state_release guard W_GATE_35 with the key generates (nothing would read the key)")
    # the kind on a child outside the wide series (xu5_g250, a Xu-2017 channel child): refused, alone in its own scratch series
    rc, _built, last = _s33_generate(["xu5_g250"], mutate_controls=edit("xu5_g250", restart_kind="fixed_dt", fixed_delta_t_s=5e-8), drop=())
    assert rc != 0 and "restart_kind" in last and "xu5_g250" in last, (rc, last[:300])
    print(f"   s34fd refusals: refused restart_kind fixed_dt on a child outside the wide series: ...{last[-110:]}")
    # the generator cannot see the tarball: index 3873 (no such write in run 20261120-205355) generates; restart_driver refuses it with exit 4 (check_restart_driver.py B-REAL)
    rc, built, last = _s33_generate(ALL, mutate_controls=edit("FD_8", restart_source_index=3873, stop_after_step=3923), drop=FD_PROBE_DROP)
    assert rc == 0 and built == ALL, ("index 3873 is accepted by the generator (it cannot see the tarball)", rc, last[:300])
    print("   s34fd refusals: restart_source_index 3873 on FD_8 is ACCEPTED by the generator (the tarball holds no such write; restart_driver exits 4)")
    rc, built, last = _s33_generate(ALL, drop=FD_PROBE_DROP)
    assert rc == 0 and built == ALL, ("the unmutated probe set must generate in matrix order", rc, built, last[:300])
    print(f"   s34fd refusals: the unmutated probe set generates in matrix order {built}")
    # each of five rules shown to be what refuses: the same child, the rule's line made inert in a patched generator copy, generates
    for label, fn, patch in (
            ("the fixed_delta_t_s range (1e-4 on FD_W, the cap raised to 1e-3)", edit("FD_W", fixed_delta_t_s=1e-4), ("FIXED_DT_MAX_S = 1e-5  ", "FIXED_DT_MAX_S = 1e-3  ")),
            ("the twin test (FD_7 at FD_8's dt)", edit("FD_7", fixed_delta_t_s=5e-8), ("    if twin:\n", "    if False:\n")),
            ("the reader's restart_state_release (FD_8 without it)", edit("FD_8", restart_state_release=KeyError), ("    if rel != STATE_RELEASE_VALUES[0]:\n", "    if False:\n")),
            ("the reader's index above the warm-up's own (FD_8 at 3373)", edit("FD_8", restart_source_index=3373, stop_after_step=3423), ('        if idx <= src["restart_source_index"]:\n', "        if False:\n")),
            ("the reader's own price (FD_8 on the warm-up's restart_price)", old_price, ('    if rp == src.get("restart_price") or FIXED_DT_READER_PRICE_RUN not in rp["source"]:\n', "    if False:\n"))):
        rc, built, last = _s33_generate(ALL, mutate_controls=fn, drop=FD_PROBE_DROP, patch_generator=patch)
        assert rc == 0 and built == ALL, (f"can fail: without {label} the child must be ACCEPTED", rc, last[:300])
        print(f"   s34fd refusals: can fail: without {label} the same controls generate")


def _s34fd_batches_section() -> None:
    import copy
    import importlib.util
    sp = importlib.util.spec_from_file_location("nbsel_s34fd", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    fn = nbsel.launch_functions(nbsel.launch_cell(nbp))
    batch, batches = nbsel.parse(nbsel.source_of(nbp))
    assert batch == max(batches) == 96 and 92 in batches and 94 in batches and 95 in batches, (batch, max(batches))      # BATCH 96 (the late-slide probe) is the newest; 92, 94 and 95 stay launchable
    assert batches[92].split() == ["FD_W"] and batches[94].split() == list(FD_READERS), (batches[92], batches[94])
    assert names["LAUNCHES"][92] == {1: ("FD_W", 2.5)} and names["LAUNCHES"][94] == {1: (" ".join(FD_READERS), 3.5)}, (names["LAUNCHES"][92], names["LAUNCHES"][94])      # 2.5 h; 0.75 + 0.75 + 2.0 h, the wall backstops
    for b in (92, 94):
        assert b in names["ONE_CORE_BATCHES"] and names["LAUNCH_CONCURRENCY"][b] == 1 and not names["REFERENCE_LIBRARY_BY_BATCH"].get(b), f"BATCH {b} runs on the 1-core runtime at concurrency 1, no reference library"
        assert fn["PROBE_LAUNCHES"][b] == (1,) == nbsel.PROBE_LAUNCHES[b] and b not in fn["RESTART_OPTIONAL"] and b not in fn["SEED_LAUNCHES"], f"BATCH {b} launch 1 is a restart probe with no cold form and no seed"
    assert fn["PROBE_RUNS"][(92, 1)][:2] == ("FD_W", "MCA_NT") and fn["PROBE_RUNS"][(92, 1)][5] == 3873, fn["PROBE_RUNS"][(92, 1)]
    assert fn["PROBE_RUNS"][(94, 1)] == ("FD_8", "FD_W", "20261120-205355", "10.4025408", 3948, 3998), fn["PROBE_RUNS"][(94, 1)]
    # the notebook's exact filtered commands: each launch's filter generates by itself, exactly its children in the notebook's order (the readers: 5.95 GiB under the 8 GiB cap), for the batches this release carries
    for bt in (91, 92, 93, 94):
        launch_filters_generate(nbsel, bt, filtered_generation)
    records = nbsel.check_launches(nbsel.launch_cell(nbp), CASE / "constant" / "mainCaseControls.json", 72)
    ctl = CASE / "constant" / "mainCaseControls.json"
    for b, kids, hours in ((92, ["FD_W"], 2.5), (94, list(FD_READERS), 3.5)):
        mine = [r for r in records if r["batch"] == b]
        assert len(mine) == 1 and mine[0]["variant"] == "probe" and mine[0]["children"] == kids and abs(mine[0]["hours"] - hours) < 1e-9, mine
        a = mine[0]["argv"]
        assert a[a.index("--only") + 1] == " ".join(kids) and "--restart-from" in a and "--seed-from" not in a and "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1", a
        text = "\n".join(mine[0]["printed"])
        assert (f"S34 run 20261120-205355" in text) == (b == 94) and ("S33 run 20261119-114818" in text) == (b == 92), (b, text[:300])
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": 1}
    nplan = lambda launch=1, concurrency=1, restart="tarball.tar.gz", seed="", oc=one_core, bat=92: fn["launch_plan"](bat, launch, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"],
                                                                                                                    concurrency, say=lambda _l: None, one_core=oc, restart_from=restart, seed_from=seed)
    for bat, kids in ((92, ["FD_W"]), (94, list(FD_READERS))):
        assert nplan(bat=bat)["only"] == " ".join(kids), f"the unmutated launch_plan({bat}, 1) must be accepted"
        for label, kw, frag in (("cold (RESTART_FROM empty)", dict(restart=""), "RESTART PROBE"),
                                ("concurrency 2 on the one-core branch", dict(concurrency=2), "CONCURRENCY"),
                                ("concurrency 2 with the one-core table bypassed (one_core=None): launch_plan's own refusal", dict(concurrency=2, oc=None), "CONCURRENCY must be 1"),
                                ("a SEED_FROM (silently inert)", dict(seed="seed.tar.gz"), "SEED_FROM"),
                                ("launch 2 (the batch has launch 1 only)", dict(launch=2), "has launches [1]")):
            try:
                nplan(bat=bat, **kw)
            except ValueError as error:
                assert frag in str(error), (bat, label, frag, str(error)[:300])
                print(f"   s34fd batches: BATCH {bat} launch_plan refused {label}: ...{str(error)[:110]}")
            else:
                raise AssertionError(f"BATCH {bat} {label}: launch_plan accepted it")
    # the selector's own check on each launch's order and numbers: a reordered reader launch, a warm-up merged into the readers, a reader merged into the warm-up's
    for b, mutate, frag in ((94, lambda ch: ch[::-1], "in the controls' order"), (94, lambda ch: ["FD_W"] + ch, "in the controls' order"), (92, lambda ch: ch + ["FD_8"], "in the controls' order")):
        bad = copy.deepcopy(records)
        for r in bad:
            if r["batch"] == b:
                r["children"] = mutate(r["children"])
        try:
            nbsel.check_fd_probe(bad, ctl, names["BATCHES"], names["LAUNCHES"])
        except nbsel.LaunchError as error:
            assert frag in str(error), str(error)[:300]
            print(f"   s34fd batches: check_fd_probe refused a BATCH {b} launch of {[r['children'] for r in bad if r['batch'] == b][0]}: ...{str(error)[:110]}")
        else:
            raise AssertionError(f"check_fd_probe accepted BATCH {b} with children changed")
    nbsel.check_fd_probe(records, ctl, names["BATCHES"], names["LAUNCHES"])
    print("   s34fd batches: BATCH 92 is one probe launch of FD_W (2.5 h) and BATCH 94 one of FD_8 FD_7 FD_6 (3.5 h), both on the 1-core runtime at concurrency 1, restart-from the S33 / S34 tarball, no seed; the filters of "
          "BATCH 91, 92, 93 and 94 generate by themselves; 10 launch_plan refusals and 3 reorder/merge negatives shown")


def s34fd_checks(only: str | None = None) -> None:
    sections = (("refusals", _s34fd_refusals_section), ("batches", _s34fd_batches_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S34 fixed-dt probe section named {only!r}"


# ---- THE LATE-SLIDE PROBE (BATCH 96; design research/designs/2026-11-24-probe-late-slide.md rev. 1 + rev. 1a; DECISIONS D2 of docket research/investigations/20261124-0419-late-slide-common-root/; build report 32a) ----
# Run alone: python3 -B -c "import dry_run; dry_run.probe96_checks('<section>')"   (sections: refusals, gen, batch, driver, real)
#   refusals  design section 8 rows 1-6 and rev. 1a item 1, each on a scratch series that holds only the child and its source MCA_TT_S36_R18: a probe_arm child without restart_state_release and one with "s33", the measuring key on a child that is
#             not probe_arm (and movie_extra_fields likewise), a tear value of 0.3 / 1.0 / 0 / nan / True, a second arm key, the s36 library with the tear key, another library, tau x3, another physics key, another write index or source, a wall
#             backstop over 3.5 h, an unpriced / duplicate / known / absent movie field, a stop step that is not index + steps; and for each guard the child generates when the guard is disabled in a patched generator copy.
#   gen       the six children generate and each differs from MCA_TT_S36_R18 in EXACTLY the declared files and lines (controlDict: wall stop, stopAfterStep, movieSet0 objects + Dg ruptured be; A: + one `tearIndicatorMin 0.5;` line; B: networkViscosityTau x2.00; CTRL36: child.env).
#   batch     BATCH 96's four launches generate by their own filters, in the notebook's order, and the selector's own late-slide checks (records, gate exit file) pass: imported, not transcribed.
#   driver    restart_driver on a SYNTHETIC source (MCA_TT_S36_R18's generated dictionaries + a full write at index 1370 with the S34 record): the six children's declared differences are exactly G0's, restart without --apply
#             accepts each, and each driver refusal fires (rev. 1a item 2: a probe_arm child with no movie_extra_fields and no arm key exits 3).
#   real      the same driver checks on D's REAL tarball (preflight/20261120-205849-am2020-main-case; its absence is a counted SKIP): extract_from_tarball for the six children, choose returns 0.0242 at index 1370, the S34 state check passes on D's
#             real log, compare_dictionaries(kind="probe_arm") returns exactly the declared set (rev. 1a item 4: G0 on the real dictionaries).
PROBE96_SOURCE = "MCA_TT_S36_R18"
PROBE96_RUN = "20261120-205849"
PROBE96_INDEX, PROBE96_WRITE = 1370, "0.0242"
# per child: the dictionary entries the driver records as declared differences (G0's declared set, design section 5)
PROBE96_DECLARED = {"CTRL37_G": {"system/controlDict": ["functions/movieSet0/objects"]}, "CTRL37": {"system/controlDict": ["functions/movieSet0/objects"]}, "CTRL36": {"system/controlDict": ["functions/movieSet0/objects"]},
                    "A_FT0_G": {"system/controlDict": ["functions/movieSet0/objects"], "constant/phaseClotProperties": ["tearIndicatorMin"]},
                    "A_FT0": {"system/controlDict": ["functions/movieSet0/objects"], "constant/phaseClotProperties": ["tearIndicatorMin"]},
                    "B_TV2": {"system/controlDict": ["functions/movieSet0/objects"], "constant/phaseClotProperties": ["networkViscosityTau"]}}
# per child: the generated files that differ from the source child's (measured on the generated tree 2026-11-24, then pinned)
PROBE96_FILE_DIFF = {c: ["child.json", "system/controlDict"] + (["constant/phaseClotProperties"] if "constant/phaseClotProperties" in d else []) for c, d in PROBE96_DECLARED.items()}
PROBE96_FILE_DIFF["CTRL36"] = ["child.env", "child.json", "system/controlDict"]
PROBE96_FILE_DIFF = {c: sorted(v) for c, v in PROBE96_FILE_DIFF.items()}


def _probe96_drop(cid, also_keep=()) -> tuple:
    """the scratch series for one probe child: every y_mca child dropped but the child under test and its source (a probe_arm child is diffed against it)"""
    return tuple(k for k in ("MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29") + S34_OTHER_Y_MCA if k != cid and k != PROBE96_SOURCE and k not in also_keep)


def _probe96_copies(dest: Path) -> dict:
    """{child id: the generated runs/<id> directory copied under dest}, for the six children and their source, each generated alone on its own scratch series"""
    out = {}
    for cid in (PROBE96_SOURCE,) + PROBE96_CHILDREN:
        def keep(root, cid=cid):
            shutil.copytree(root / "runs" / cid, dest / cid)
        rc, built, last = _s33_generate([cid], inspect=keep, drop=_probe96_drop(cid) if cid != PROBE96_SOURCE else ("MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29") + tuple(k for k in S34_OTHER_Y_MCA if k != PROBE96_SOURCE))
        assert rc == 0 and built == [cid], (cid, rc, last[:300])
        out[cid] = dest / cid
    return out


def _probe96_refusals_section() -> None:
    edit = _s34tt_edit
    nan = float("nan")
    stray_off = ("    stray = [k for k in PROBE_ARM_ONLY_KEYS if k in child and child.get(RESTART_KIND_KEY) != PROBE_ARM_KIND]\n", "    stray = []\n")
    off = lambda line: (line, "    if False:\n")
    drop = _probe96_drop
    def row(label, cid, fn, want, also_keep=()):
        return (label, [cid], drop(cid, also_keep), fn, want)
    rows = (
        row("a probe_arm child without restart_state_release (rev. 1a item 1)", "CTRL37", edit("CTRL37", restart_state_release=KeyError), "must declare restart_state_release 's34'"),
        row("a probe_arm child with restart_state_release s33 (rev. 1a item 1)", "CTRL37", edit("CTRL37", restart_state_release="s33"), "got 's33'"),
        ("tear_indicator_min on a child that is not probe_arm (W_GATE_35, a production wide child)", ["W_GATE_35"], (), edit("W_GATE_35", tear_indicator_min=0.5), "tear_indicator_min is read only by a restart_kind probe_arm child"),
        ("movie_extra_fields on a child that is not probe_arm (W_GATE_35)", ["W_GATE_35"], (), edit("W_GATE_35", movie_extra_fields=["Dg"]), "movie_extra_fields is read only by a restart_kind probe_arm child"),
        row("tear_indicator_min 0.3", "A_FT0", edit("A_FT0", tear_indicator_min=0.3), "tear_indicator_min 0.3 must be exactly 0.5"),
        row("tear_indicator_min 1.0", "A_FT0", edit("A_FT0", tear_indicator_min=1.0), "tear_indicator_min 1.0 must be exactly 0.5"),
        row("tear_indicator_min 0", "A_FT0", edit("A_FT0", tear_indicator_min=0), "tear_indicator_min 0 must be exactly 0.5"),
        row("tear_indicator_min nan", "A_FT0", edit("A_FT0", tear_indicator_min=nan), "tear_indicator_min nan must be exactly 0.5"),
        row("tear_indicator_min True", "A_FT0", edit("A_FT0", tear_indicator_min=True), "tear_indicator_min True must be exactly 0.5"),
        row("B_TV2 with the tear key (two arm keys)", "B_TV2", edit("B_TV2", tear_indicator_min=0.5), "names more than one arm key (tau_v_s, tear_indicator_min)"),
        row("CTRL36 with the tear key (ee3551ab has no reader)", "CTRL36", edit("CTRL36", tear_indicator_min=0.5), "has no reader for the key"),
        row("CTRL36 on another library (s22)", "CTRL36", edit("CTRL36", solver_library="s22"), "solver_library is not a wide-series key"),
        row("B_TV2 at tau x3", "B_TV2", edit("B_TV2", tau_v_s=0.004422), "the derivation says 0.002948"),
        row("another physics key (be_div_scheme Gauss limitedLinear 1)", "CTRL37", edit("CTRL37", be_div_scheme="Gauss limitedLinear 1"), "differs from its source MCA_TT_S36_R18 in ['be_div_scheme']"),
        row("restart_source_index 1371", "CTRL37", edit("CTRL37", restart_source_index=1371, stop_after_step=1991), "write at uniform/time index 1370"),
        row("another source child (MCA_TT_S36_R155)", "CTRL37", edit("CTRL37", restart_source_child="MCA_TT_S36_R155"), "a probe_arm child restarts MCA_TT_S36_R18's write", also_keep=("MCA_TT_S36_R155",)),
        row("wall_budget_h 3.6", "CTRL37", edit("CTRL37", wall_budget_h=3.6), "needs wall_budget_h in (0, 3.5]"),
        row("stop_after_step 1991 (index 1370 + 620 = 1990)", "CTRL37", edit("CTRL37", stop_after_step=1991), "is not restart_source_index 1370 + restart_probe_steps 620 = 1990"),
        row("movie_extra_fields ['Dgg'] (a field the solver never writes)", "CTRL37", edit("CTRL37", movie_extra_fields=["Dgg"]), "movie_extra_fields ['Dgg'] must be a non-empty list"),
        row("movie_extra_fields ['U'] (already in the series' movie set)", "CTRL37", edit("CTRL37", movie_extra_fields=["U"]), "movie_extra_fields ['U'] must be a non-empty list"),
        row("movie_extra_fields ['Dg', 'Dg'] (a duplicate)", "CTRL37", edit("CTRL37", movie_extra_fields=["Dg", "Dg"]), "must be a non-empty list of distinct"),
        row("movie_extra_fields []", "CTRL37", edit("CTRL37", movie_extra_fields=[]), "must be a non-empty list"),
        row("movie_extra_fields absent", "CTRL37", edit("CTRL37", movie_extra_fields=KeyError), "must be a non-empty list"),
    )
    for label, filt, dropped, fn, want in rows:
        rc, _built, last = _s33_generate(filt, mutate_controls=fn, drop=dropped)
        assert rc != 0 and want in last and filt[0] in last, (label, rc, want, last[:400])
        print(f"   probe96 refusals: refused {label}: ...{last[-100:]}")
    # each guard shown to be what refuses: the same child generates with the guard disabled in a patched generator copy (a pair of guards for the two that overlap)
    release_off = off("    if child.get(STATE_RELEASE_KEY) != PROBE_ARM_RELEASE:\n")
    cans = (
        ("the release guard (CTRL37 without restart_state_release)", ["CTRL37"], drop("CTRL37"), edit("CTRL37", restart_state_release=KeyError), release_off),
        ("the release guard (CTRL37 with s33)", ["CTRL37"], drop("CTRL37"), edit("CTRL37", restart_state_release="s33"), release_off),
        ("the stray-key guard (tear_indicator_min on W_GATE_35)", ["W_GATE_35"], (), edit("W_GATE_35", tear_indicator_min=0.5), stray_off),
        ("the stray-key guard (movie_extra_fields on W_GATE_35)", ["W_GATE_35"], (), edit("W_GATE_35", movie_extra_fields=["Dg"]), stray_off),
        ("the tear value guard (0.3)", ["A_FT0"], drop("A_FT0"), edit("A_FT0", tear_indicator_min=0.3), ("        if isinstance(v, bool) or not _is_number(v) or not math.isfinite(v) or v != PROBE_ARM_TEAR_VALUE:\n", "        if False:\n")),
        ("the one-arm-key guard (B_TV2 with the tear key)", ["B_TV2"], drop("B_TV2"), edit("B_TV2", tear_indicator_min=0.5), off("    if len(arms) > 1:\n")),
        ("the s36-with-tear guard and the one-arm-key guard, which both refuse it (CTRL36 with the tear key)", ["CTRL36"], drop("CTRL36"), edit("CTRL36", tear_indicator_min=0.5),
         [off('    if "solver_library" in child and "tear_indicator_min" in child:\n'), off("    if len(arms) > 1:\n")]),
        ("the source and index guard (index 1371)", ["CTRL37"], drop("CTRL37"), edit("CTRL37", restart_source_index=1371, stop_after_step=1991), off('    if (child["restart_source_child"], child["restart_source_index"]) != PROBE_ARM_SOURCE:\n')),
    )
    for label, filt, dropped, fn, patch in cans:
        rc, built, last = _s33_generate(filt, mutate_controls=fn, drop=dropped, patch_generator=patch)
        assert rc == 0 and built == filt, (f"can fail: without {label} the child must be ACCEPTED", rc, last[:300])
        print(f"   probe96 refusals: can fail: without {label} the same controls generate")


def _probe96_gen_section() -> None:
    import collections
    import difflib
    ctl = CASE / "constant" / "mainCaseControls.json"
    controls = json.loads(ctl.read_text())
    kids = {c["child_id"]: c for c in controls["children"]}
    with tempfile.TemporaryDirectory(prefix="am2020-probe96-gen-") as tmp_:
        copies = _probe96_copies(Path(tmp_))
        a = copies[PROBE96_SOURCE]
        movie = re.search(r"(?s)movieSet0\s*\{.*?\n\s*objects\s+\(([^)]*)\);", (a / "system/controlDict").read_text()).group(1).split()      # the series' movie set, as the source child writes it
        assert movie[:3] == ["q", "thetaC", "thetaH"] and "Dg" not in movie, movie
        wall_src = round(kids[PROBE96_SOURCE]["wall_budget_h"] * 3600)
        for cid in PROBE96_CHILDREN:
            b = copies[cid]
            k = kids[cid]
            fa = sorted(p.relative_to(a).as_posix() for p in a.rglob("*") if p.is_file())
            fb = sorted(p.relative_to(b).as_posix() for p in b.rglob("*") if p.is_file())
            assert set(fb) - set(fa) == ({"child.env"} if cid == "CTRL36" else set()) and set(fa) <= set(fb), (cid, set(fa) ^ set(fb))
            diff = sorted(f for f in fb if not (a / f).exists() or (a / f).read_bytes() != (b / f).read_bytes())
            assert diff == PROBE96_FILE_DIFF[cid], (cid, diff, PROBE96_FILE_DIFF[cid])
            changes = lambda f: [l for l in difflib.unified_diff((a / f).read_text().splitlines(), (b / f).read_text().splitlines(), n=0, lineterm="") if l[:1] in "+-" and l[:3] not in ("+++", "---")]
            objs = lambda names: "        objects         (" + " ".join(names) + ");"
            want = [f"-        stopTime        {wall_src};", f"+        stopTime        {round(k['wall_budget_h'] * 3600)};", "+        action          writeNow;", "+    }", "+    stopAfterStep", "+    {", "+        type            stopAtFile;",
                    '+        libs            ("libutilityFunctionObjects.so");', "-" + objs(movie), "+" + objs(movie + k["movie_extra_fields"])]
            got = changes("system/controlDict")
            assert collections.Counter(got) == collections.Counter(want) and len(got) == len(want), (cid, got)
            if "constant/phaseClotProperties" in diff:
                pc = [l for l in changes("constant/phaseClotProperties") if l[1:].strip()]
                if "tear_indicator_min" in k:
                    assert pc == ["+tearIndicatorMin 0.5;"], (cid, pc)
                else:
                    num = lambda l: float(l.split()[1].rstrip(";"))
                    assert len(pc) == 2 and pc[0].startswith("-networkViscosityTau ") and pc[1].startswith("+networkViscosityTau ") and math.isclose(num(pc[1]), 2.0 * num(pc[0]), rel_tol=1e-12), (cid, pc)
            else:
                assert "tear_indicator_min" not in k and k["tau_v_s"] == kids[PROBE96_SOURCE]["tau_v_s"], cid
            assert len(re.findall(r"(?m)^tearIndicatorMin\b", (b / "constant/phaseClotProperties").read_text())) == (1 if "tear_indicator_min" in k else 0), (cid, "tearIndicatorMin")
            print(f"   probe96 gen: {cid} differs from {PROBE96_SOURCE} in exactly {diff}: wall stop {wall_src} -> {round(k['wall_budget_h'] * 3600)} s, stopAfterStep, movieSet0 objects + {k['movie_extra_fields']}"
                  + (", tearIndicatorMin 0.5 (one line)" if "tear_indicator_min" in k else "") + (", networkViscosityTau x2.00" if k["tau_v_s"] != kids[PROBE96_SOURCE]["tau_v_s"] else "") + (", child.env (s36 library)" if cid == "CTRL36" else ""))


def _probe96_batch_section() -> None:
    import importlib.util
    root = Path(__file__).resolve().parents[3]
    sp = importlib.util.spec_from_file_location("nbsel_probe96", root / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = root / "notebooks" / "AM2020_main_case_colab.ipynb"
    cell = nbsel.launch_cell(nbp)
    names = nbsel.notebook_names(cell)
    ctl = CASE / "constant" / "mainCaseControls.json"
    batch, batches = nbsel.parse(nbsel.source_of(nbp))
    assert batch == max(batches) == 96 and batches[96].split() == list(PROBE96_CHILDREN), (batch, batches[96])
    assert names["LAUNCHES"][96] == {1: ("CTRL37_G A_FT0_G", 1.0), 2: ("CTRL37 A_FT0", 7.0), 3: ("B_TV2", 3.5), 4: ("CTRL36", 3.5)} and 96 in names["ONE_CORE_BATCHES"] and names["LAUNCH_CONCURRENCY"][96] == 1, names["LAUNCHES"][96]
    launch_filters_generate(nbsel, 96, filtered_generation)       # each launch's filter generates by itself, exactly its children in the notebook's order (the whole batch is over the 8 GiB cap as one set)
    records = nbsel.check_launches(cell, ctl, 72)
    mine = {r["launch"]: r for r in records if r["batch"] == 96}
    assert sorted(mine) == [1, 2, 3, 4] and all(r["variant"] == "probe" and "--restart-from" in r["argv"] and "--seed-from" not in r["argv"] for r in mine.values()), mine
    assert [r["library_passed"] for r in (mine[l] for l in (1, 2, 3, 4))] == [[], [], [], ["s36"]], [mine[l]["library_passed"] for l in mine]
    nbsel.check_late_slide(records, ctl, names["BATCHES"], names["LAUNCHES"])
    lines = nbsel.check_late_slide_gate(cell)
    print(f"   probe96 batch: BATCH 96 is the newest and names the six children in order; launches 1-4 = {[names['LAUNCHES'][96][l][0] for l in (1, 2, 3, 4)]} ({[names['LAUNCHES'][96][l][1] for l in (1, 2, 3, 4)]} h), the s36 library on launch 4 only; the selector's late-slide checks pass ({len(lines)} gate-file lines)")


def _probe96_light_source(src: Path, dest: Path, constant_edit=None, release=None) -> Path:
    """a copy of the source child directory that is cheap: constant/ and system/ copied (constant_edit(path of phaseClotProperties) may change it), the time directories symlinked, state_release.json copied (release: replacement record)"""
    dest.mkdir(parents=True)
    for d in ("constant", "system"):
        shutil.copytree(src / d, dest / d)
    for t in src.iterdir():
        if t.is_dir() and t.name not in ("constant", "system"):
            (dest / t.name).symlink_to(t.resolve(), target_is_directory=True)
    rel = src / "state_release.json"
    (dest / "state_release.json").write_text(json.dumps(release) + "\n" if release is not None else rel.read_text())
    if constant_edit is not None:
        constant_edit(dest / "constant" / "phaseClotProperties")
    return dest


def _probe96_driver_checks(rd, tag: str, srcs: dict, copies: dict, tmp: Path) -> None:
    """G0 and the driver's refusals on `srcs` (child id -> its extracted/synthetic source directory) and `copies` (child id -> its generated case): the same body for the synthetic source and for D's real tarball."""
    counter = [0]

    def fresh(cid) -> Path:
        counter[0] += 1
        c = tmp / f"case_{tag}_{cid}_{counter[0]}"
        shutil.copytree(copies[cid], c)
        return c

    def spec_edit(case: Path, **kw) -> None:
        cj = json.loads((case / "child.json").read_text())
        for k, v in kw.items():
            if v is KeyError:
                cj.pop(k, None)
            else:
                cj[k] = v
        (case / "child.json").write_text(json.dumps(cj))
    for cid in PROBE96_CHILDREN:
        case = fresh(cid)
        spec = json.loads((case / "child.json").read_text())
        declared = {}
        differing = rd.compare_dictionaries(case, srcs[cid], "probe_arm", declared, probe=spec)
        assert differing == [] and {rel: sorted(v) for rel, v in declared.items()} == PROBE96_DECLARED[cid], (cid, differing, declared)
        assert sorted(rd.compare_dictionaries(case, srcs[cid])) == sorted(PROBE96_DECLARED[cid]), (cid, "unmasked", rd.compare_dictionaries(case, srcs[cid]))
        objs = declared["system/controlDict"]["functions/movieSet0/objects"]
        assert objs[0].split() == objs[1].split() + spec["movie_extra_fields"], (cid, objs)
        rec = rd.restart(case, srcs[cid], apply=False)
        assert rec["chosen"] == PROBE96_WRITE and rec["chosen_index"] == PROBE96_INDEX and rec["in_place"] is False and rec["dictionaries_differ_and_were_accepted"] == [], (cid, rec["chosen"], rec["chosen_index"])
        print(f"   probe96 {tag}: {cid}: restart without --apply accepts write {rec['chosen']} (index {rec['chosen_index']}); declared differences exactly {PROBE96_DECLARED[cid]}; unmasked, the dictionaries differ in exactly {sorted(PROBE96_DECLARED[cid])}")

    def refused(label, cid, code, frag, src=None, case_edit=None, **spec_kw) -> None:
        case = fresh(cid)
        if spec_kw:
            spec_edit(case, **spec_kw)
        if case_edit is not None:
            case_edit(case)
        try:
            rd.restart(case, src or srcs[cid], apply=False)
        except rd.RestartError as error:
            assert error.code == code and frag in str(error), (label, error.code, code, frag, str(error)[:400])
            print(f"   probe96 {tag}: refused (exit {error.code}) {label}: ...{str(error)[-130:].replace(chr(10), ' ')}")
        else:
            raise AssertionError(f"accepted: {cid} {label}")

    def props_edit(fn):
        return lambda case: (case / "constant/phaseClotProperties").write_text(fn((case / "constant/phaseClotProperties").read_text()))

    def ctl_edit(fn):
        return lambda case: (case / "system/controlDict").write_text(fn((case / "system/controlDict").read_text()))
    # rev. 1a item 2: nothing declared and nothing different (a probe_arm child with no movie_extra_fields and no arm key) is the kind silently inert
    refused("CTRL37 with no movie_extra_fields in child.json and no arm key", "CTRL37", 3, "the kind would be silently inert", movie_extra_fields=KeyError)
    refused("CTRL37 with no movie_extra_fields in child.json, no arm key and a case that writes the source's movie set (nothing differs at all)", "CTRL37", 3, "the kind would be silently inert", movie_extra_fields=KeyError,
            case_edit=ctl_edit(lambda t: t.replace(" Gfield Dg ruptured be);", " Gfield);")))
    refused("CTRL36 with no movie_extra_fields in child.json and no arm key", "CTRL36", 3, "the kind would be silently inert", movie_extra_fields=KeyError)
    refused("CTRL37_G with no movie_extra_fields in child.json and no arm key", "CTRL37_G", 3, "the kind would be silently inert", movie_extra_fields=KeyError)
    refused("A_FT0 with the arm key but no movie_extra_fields (the objects differ undeclared)", "A_FT0", 3, "the regenerated case differs from the session that wrote 0.0242 in system/controlDict", movie_extra_fields=KeyError)
    refused("movie_extra_fields ['Dg'] while the case writes Dg ruptured be (an undeclared extra)", "CTRL37", 3, "are not the source's", movie_extra_fields=["Dg"])
    refused("a source field missing from the case's movieSet0 objects (Gfield)", "CTRL37", 3, "are not the source's", case_edit=ctl_edit(lambda t: t.replace(" Gfield Dg ruptured be);", " Dg ruptured be);")))
    refused("an undeclared extra field in the case's movieSet0 objects (Gfoo)", "CTRL37", 3, "are not the source's", case_edit=ctl_edit(lambda t: t.replace(" Dg ruptured be);", " Dg ruptured be Gfoo);")))
    refused("CTRL37 whose networkViscosityTau differs from the source's without tau_v_s", "CTRL37", 3, "differs from the session that wrote 0.0242 in constant/phaseClotProperties",
            case_edit=props_edit(lambda t: re.sub(r"(?m)^(networkViscosityTau\s+)(\S+);", lambda m: f"{m.group(1)}{float(m.group(2)) * 2.0!r};", t)))
    refused("B_TV2 whose child.json tau_v_s is the source's own (the case holds x2.00)", "B_TV2", 3, "must differ from the source's", tau_v_s=1.474e-3)
    refused("CTRL37 whose child.json names tear_indicator_min 0.5 but whose case lacks the line", "CTRL37", 3, "the measuring key is the case's alone", tear_indicator_min=0.5)
    refused("A_FT0 whose child.json says tear_indicator_min 0.3", "A_FT0", 3, "the measuring key is the case's alone", tear_indicator_min=0.3)
    with_tear = _probe96_light_source(srcs["A_FT0"], tmp / f"src_tear_{tag}", constant_edit=lambda p: p.write_text(p.read_text() + "\ntearIndicatorMin 0.5;\n"))
    refused("A_FT0 whose SOURCE already holds tearIndicatorMin", "A_FT0", 3, "the measuring key is the case's alone", src=with_tear)
    refused("restart_source_index 1371 (not D's write)", "CTRL37", 4, "restart_source_index 1371", restart_source_index=1371)
    stripped = _probe96_light_source(srcs["CTRL37"], tmp / f"src_stripped_{tag}", release={"log": "log.phaseClotAxisymmetricFluid", "s34_marker": False, "markers": [], "bytes_scanned": 0})
    refused("a state whose log carries no S34 marker, declared s34", "CTRL37", 4, "a release before S34", src=stripped)
    refused("restart_state_release s33 on a probe_arm child", "CTRL37", 4, "read only under restart_kind adaptive_dt", restart_state_release="s33")


def _probe96_driver_section() -> None:
    import importlib.util
    rd_path = Path(__file__).resolve().parent / "restart_driver.py"
    spec_ = importlib.util.spec_from_file_location("restart_driver_probe96", rd_path)
    rd = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(rd)
    with tempfile.TemporaryDirectory(prefix="am2020-probe96-drv-") as tmp_:
        tmp = Path(tmp_)
        copies = _probe96_copies(tmp / "gen")
        srcs = {}
        for cid in PROBE96_CHILDREN:       # a synthetic source: the source child's generated dictionaries, a full write at D's index and the S34 record extract_from_tarball writes
            s = tmp / "src" / cid
            s.mkdir(parents=True)
            for d in ("constant", "system"):
                shutil.copytree(copies[PROBE96_SOURCE] / d, s / d)
            _ymca_full_write(s / PROBE96_WRITE, PROBE96_WRITE, PROBE96_INDEX, 4, "[0 1 -1 0 0 0 0]", "[0 2 -2 0 0 0 0]")
            (s / "state_release.json").write_text(json.dumps({"log": "log.phaseClotAxisymmetricFluid", "s34_marker": True, "markers": ["S34"], "bytes_scanned": 1}) + "\n")
            srcs[cid] = s
        _probe96_driver_checks(rd, "driver", srcs, copies, tmp)
        # can fail: the nothing-differs refusal (rev. 1a item 2) is what exits 3: with that guard disabled in a patched driver copy the same child (no movie_extra_fields, no arm key, the source's movie set) is ACCEPTED
        anchor = "        if kind is not None and not any(any(a != b for a, b in v.values()) for v in declared.values()):\n"
        text = rd_path.read_text()
        assert text.count(anchor) == 1, "restart_driver's silently-inert guard moved"
        (tmp / "restart_driver_noinert.py").write_text(text.replace(anchor, "        if False:\n"))
        sp2 = importlib.util.spec_from_file_location("restart_driver_noinert", tmp / "restart_driver_noinert.py")
        rd2 = importlib.util.module_from_spec(sp2)
        sp2.loader.exec_module(rd2)
        case = tmp / "case_noinert"
        shutil.copytree(copies["CTRL37"], case)
        cj = json.loads((case / "child.json").read_text())
        cj.pop("movie_extra_fields")
        (case / "child.json").write_text(json.dumps(cj))
        ctl_text = (case / "system/controlDict").read_text()
        assert " Gfield Dg ruptured be);" in ctl_text
        (case / "system/controlDict").write_text(ctl_text.replace(" Gfield Dg ruptured be);", " Gfield);"))
        rec = rd2.restart(case, srcs["CTRL37"], apply=False)
        assert rec["chosen"] == PROBE96_WRITE and rec["dictionaries_differ_and_were_accepted"] == [], rec["chosen"]
        print("   probe96 driver: can fail: without the silently-inert guard in a patched driver copy, CTRL37 with no movie_extra_fields and no arm key is ACCEPTED (the real driver exits 3)")


def _probe96_real_section() -> None:
    import importlib.util
    rd_path = Path(__file__).resolve().parent / "restart_driver.py"
    spec_ = importlib.util.spec_from_file_location("restart_driver_probe96r", rd_path)
    rd = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(rd)
    controls_path = CASE / "constant" / "mainCaseControls.json"
    tar = PREFLIGHT_ROOT / f"{PROBE96_RUN}-am2020-main-case" / "case-after-run-AM2020_planar_mural_detachment.tar.gz"
    if returned_run_absent(f"probe96 real: G0, choose, the S34 state check and the driver on the REAL tarball of fork run D ({PROBE96_RUN})", tar):
        return
    with tempfile.TemporaryDirectory(prefix="am2020-probe96-real-") as tmp_:
        tmp = Path(tmp_)
        dest = tmp / "dest"
        ex = rd.extract_from_tarball(tar, list(PROBE96_CHILDREN), dest, controls_path)
        assert ex["restart_sources"] == {c: PROBE96_SOURCE for c in PROBE96_CHILDREN} and not (dest / PROBE96_SOURCE).exists(), ex["restart_sources"]
        assert ex["state_release"] == {c: True for c in PROBE96_CHILDREN}, ex["state_release"]      # D's log carries the S34 markers (design 13 F1)
        copies = _probe96_copies(tmp / "gen")
        srcs = {c: dest / c for c in PROBE96_CHILDREN}
        for cid in PROBE96_CHILDREN:
            assert PROBE96_WRITE in ex["children"][cid], (cid, ex["children"][cid])
            chosen, _v = rd.choose(srcs[cid], PROBE96_INDEX)
            assert chosen.name == PROBE96_WRITE and int(rd._read_uniform_time(chosen / "uniform" / "time")["index"]) == PROBE96_INDEX, (cid, chosen.name)
            rel = rd.s34_state_refusal(srcs[cid], "probe_arm", "s34", PROBE96_INDEX)
            assert rel is not None and rel["s34_marker"] is True, (cid, rel)
        latest, _v = rd.choose(srcs["CTRL37"])
        print(f"   probe96 real: extract_from_tarball staged {PROBE96_SOURCE} under the six children ({ex['members_extracted']} members; writes {ex['children']['CTRL37']}); choose(index {PROBE96_INDEX}) returns {PROBE96_WRITE} for each "
              f"(the latest write is {latest.name}); the S34 state check passes on D's real log (marker True, {rel.get('bytes_scanned')} bytes scanned)")
        _probe96_driver_checks(rd, "real", srcs, copies, tmp)


def probe96_checks(only: str | None = None) -> None:
    sections = (("refusals", _probe96_refusals_section), ("gen", _probe96_gen_section), ("batch", _probe96_batch_section), ("driver", _probe96_driver_section), ("real", _probe96_real_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no late-slide probe section named {only!r}"


# ---- BATCH 87, THE Y_MM SERIES (design research/designs/2026-11-09-case-y-mm-clot.md rev. 2 + Amendments 2.1, 2.2; docket research/investigations/20261109-1436-case-y-mm-clot/; case-engineer 11, 13) ----
# Run alone: python3 -B -c "import dry_run; dry_run.ymm_checks('<section>')"   (sections: units, scoring, mesh, start, gen, inlet, cap, expect, batch87, runner)
#   inlet     Amendment 3.1 C5: the WRITTEN MM_STEADY inlet is U fixedValue uniform (v_bar 0 0) along the parent axis and p zeroGradient, child.json mm.inlet "fixedValue", and the blockMeshDict's inlet faces give a
#             predicted iteration-1 orientedSum(phi) = -v_bar A_in; five planted defects in the written files and a flipped inlet face are each refused.
#   units     scripts/y_gate/y_mm_units.py (the design's own table reproduced, five negatives each refused), exit 0.
#   scoring   y_gate/y_mm_gates.py --self-test and scripts/check_y_mm_scoring.py, each exit 0 (G1-G5 and the MM_LT verdict on mutated inputs; the stock steady child read from log.foamRun).
#   mesh      scripts/check_saddle_mesh.py --series y_mm: exit 0, every NEGATIVE REFUSED, the "2 fluid rows" one among them.
#   start     y_gate/y_mm_start.py --self-test, exit 0, at least 15 negatives each refused (the STEADY -> GATE and GATE -> LT field copy).
#   gen       the three children generate in matrix order by the notebook's filter; each generator negative is refused for ITS reason and shown (+0.26 um refused, +0.20 um generates; P* x1.005; time_scale
#             0.6662; a permeability floor of 1e-15; an lt seed that is the steady child; an lt that differs from its gate; inlet_pressure_m2_s2 on a child; y_mm on s262; a clot key on the steady child; a 2.0 GiB cap);
#             four defects planted in a PATCHED generator copy are refused by the read-back (a fixedValue fan entry, no limitedLinearV, no permeabilityFloor, no magSqrU / inletU2).
#   expect    the three children carry design section 4 and Amendment 2.1 VERBATIM (every non-blank line of the quoted ranges), the failing-run and source keys; each plant (a line removed, a word altered, an
#             empty key, a missing key, a missing child) is refused.
#   batch87   the newest batch is 87 and BATCH 86 stays launchable; the launches {1: MM_STEADY MM_GATE 9.5 h, 2: MM_LT 9.7 h} on the 1-core runtime; each launch's notebook filter generates by itself in the notebook's
#             order; the exact argv (launch 1 cold, no seed; launch 2 --seed-from, or --restart-from, never both).
#   runner    scripts/check_runner_staging.py (run, and its own self-test) exit 0: foamRun + incompressibleFluid needs no phaseClotProperties.
YMM_DESIGN = "research/designs/2026-11-09-case-y-mm-clot.md"
# Amendments 3 and 3.1 (lines 151-193, appended at the end: lines <= 149 are unchanged) are carried by MM_STEADY (its inlet, G1, the seed guard) and MM_GATE (C1 the 3 t_tr hold, C2 G3 at matched flow); MM_LT is byte-identical.
YMM_LINES = {"MM_STEADY": ((63, 63), (65, 65), (121, 128), (151, 193)), "MM_GATE": ((63, 63), (67, 71), (121, 128), (151, 193)), "MM_LT": ((63, 63), (73, 89), (121, 128))}
YMM_CHILDREN = ["MM_STEADY", "MM_GATE", "MM_LT"]
YMM_STOCK_CHILDREN = ["MM_STEADY", "MCA_STEADY", "MCU_STEADY", "AX_STEADY"]           # runs the stock foamRun: no phaseClotProperties, no clot dictionaries (MCA_STEADY: series y_mca, the same steady child; AX_STEADY: series ax_ret, release 1)
YMM_SCRIPTS = Path(__file__).resolve().parent


def ymm_expectation_defects(controls: dict, design_text: str) -> list:
    """The three y_mm children against the pre-registration they must carry: every non-blank line of the design's quoted ranges (YMM_LINES, 1-based) inside the child's `expectation`, and the
    failing-run and source keys non-empty. [] = as designed."""
    lines = design_text.split("\n")
    kids = {c["child_id"]: c for c in controls["children"] if c.get("series") == "y_mm"}
    defects = []
    if list(kids) != YMM_CHILDREN:
        defects.append(f"the y_mm children are {list(kids)}, expected {YMM_CHILDREN} in this order")
    for cid, ranges in YMM_LINES.items():
        c = kids.get(cid)
        if c is None:
            continue
        e = c.get("expectation") or ""
        for a, b in ranges:
            for n in range(a, b + 1):
                line = lines[n - 1].strip()
                if line and line not in e:
                    defects.append(f"{cid}: expectation does not hold design line {n} verbatim ({line[:50]!r}...)")
        for key in ("_what_a_failing_run_looks_like", "_every_number_and_its_source"):
            if not c.get(key):
                defects.append(f"{cid}: {key} is empty")
    return defects


def _ymm_units_section() -> None:
    r = subprocess.run([sys.executable, "-B", str(YMM_SCRIPTS / "y_gate" / "y_mm_units.py")], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip().endswith("y_mm_units self-test ok"), f"y_mm_units.py exit {r.returncode}: {(r.stdout + r.stderr)[-300:]}"
    print("   ymm units: y_mm_units.py exit 0 (the design's table reproduced, five negatives refused)")


def _ymm_scoring_section() -> None:
    import os
    # check_y_mm_scoring.py FAILS without numpy (V-09), so it runs under the build's exported PY_NUMPY; outside the build it fails loudly.
    for py, argv in ((sys.executable, (str(YMM_SCRIPTS / "y_gate" / "y_mm_gates.py"), "--self-test")), (os.environ.get("PY_NUMPY", sys.executable), (str(ROOT_SCRIPTS_S26 / "check_y_mm_scoring.py"),))):
        r = subprocess.run([py, "-B", *argv], capture_output=True, text=True)
        assert r.returncode == 0, f"{Path(argv[0]).name} exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
        print(f"   ymm scoring: {Path(argv[0]).name} exit 0 ({(r.stdout.strip().splitlines() or [''])[-1][:70]})")


def _ymm_mesh_section() -> None:
    r = _s261_sub("check_saddle_mesh.py", "--series", "y_mm")
    assert r.returncode == 0, f"check_saddle_mesh.py --series y_mm exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    neg = [ln for ln in r.stdout.splitlines() if ln.strip().startswith("NEGATIVE")]
    assert len(neg) >= 4 and all("REFUSED" in ln and "ACCEPTED" not in ln for ln in neg), f"a negative of check_saddle_mesh.py --series y_mm was not REFUSED: {neg}"
    assert sum("2 fluid rows" in ln for ln in neg) == 1, f"no '2 fluid rows' negative among {neg}"
    print(f"   ymm mesh: check_saddle_mesh.py --series y_mm exit 0, {len(neg)} negatives REFUSED, '2 fluid rows' among them")


def _ymm_start_section() -> None:
    r = subprocess.run([sys.executable, "-B", str(YMM_SCRIPTS / "y_gate" / "y_mm_start.py"), "--self-test"], capture_output=True, text=True)
    assert r.returncode == 0, f"y_mm_start.py --self-test exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    refused = [ln for ln in r.stdout.splitlines() if ln.startswith("negative refused")]
    assert len(refused) >= 15, f"y_mm_start.py --self-test refused {len(refused)} negatives, expected at least 15"
    c4 = [ln for ln in refused if "C4:" in ln or "unconverged steady seed" in ln]
    assert len(c4) >= 7 and any("residuals of 0.1" in ln and "exited 0 but its G1 is FAIL" in ln for ln in c4), f"the C4 seed-guard negatives are missing or do not name the exit-0 unconverged seed: {c4}"
    print(f"   ymm start: y_mm_start.py --self-test exit 0, {len(refused)} negatives refused, {len(c4)} of them the C4 seed guard (exit 136, no exit file, exit 0 unconverged, p_in or split still moving, no tables, 50 iterations)")


def _ymm_gen_section() -> None:
    D0 = 5.833333333333333e-05          # y_mm.units.D0_sim_m of the series (the stadium shift is in D0 units)

    def ser(c):
        return c["series"]["y_mm"]

    def child(c, cid):
        return next(x for x in c["children"] if x["child_id"] == cid)

    def shift_um(um):
        def m(c):
            assert abs(ser(c)["y_mm"]["units"]["D0_sim_m"] - D0) < 1e-12, ser(c)["y_mm"]["units"]["D0_sim_m"]
            ser(c)["clot_override"]["shift_D0"] += um * 1e-6 / D0
        return m

    def both(key, value):
        def m(c):
            for cid in ("MM_GATE", "MM_LT"):          # the pair rule (the lt is the gate with a clot) would otherwise fire first
                child(c, cid)[key] = value
        return m

    def setser(path, value):
        def m(c):
            t = ser(c)
            for k in path[:-1]:
                t = t[k]
            t[path[-1]] = value
        return m
    rc, built, last = filtered_generation(YMM_CHILDREN)
    assert rc == 0 and built == YMM_CHILDREN, (rc, built, last)
    print(f"   ymm gen: the 3 y_mm children generate in matrix order ({last[:50]})")
    rc, built, last = filtered_generation(["MM_LT"], mutate_controls=shift_um(0.20))
    assert rc == 0 and built == ["MM_LT"], ("the clot shifted +0.20 um still leaves 3 fluid rows", rc, built, last)
    print(f"   ymm gen: the stadium shifted +0.20 um (3 rows kept, below the +0.2534 um threshold) generates ({last[:50]})")
    for label, flt, mut, why in (
            ("the stadium shifted +0.26 um toward the upper wall (2 fluid rows)", ["MM_LT"], shift_um(0.26), "leaves no room for 3 fluid rows"),
            ("P* x 1.005 (the printed P_sim 6.738 no longer reproduced)", ["MM_LT"], setser(("y_mm", "drive", "P_star_phys_pa"), 7910.0 * 1.005), "the design prints 6.738"),
            ("time_scale 0.6662 on the gate and the lt (the derived value is 0.6662239929)", ["MM_GATE"], both("time_scale", 0.6662), "time_scale is 0.6662, the derivation says 0.6662239929172198"),
            ("a permeability floor of 1e-15 (it would bind in the clot)", ["MM_GATE"], setser(("y_mm", "permeability_floor_m2"), 1e-15), "must lie in (0, 1e-2 x k_sim"),
            ("the lt's seed is MM_STEADY, not the gate", ["MM_LT"], lambda c: child(c, "MM_LT").__setitem__("mm_seed_child", "MM_STEADY"), "must be the gate child 'MM_GATE'"),
            ("the lt differs from its gate in elastic_courant", ["MM_LT"], lambda c: child(c, "MM_LT").__setitem__("elastic_courant", 0.4), "differs from its gate MM_GATE in ['elastic_courant']"),
            ("inlet_pressure_m2_s2 on the gate and the lt (the inlet is the series' fanPressure)", ["MM_GATE"], both("inlet_pressure_m2_s2", 1.0), "inlet_pressure_m2_s2 / steady are not keys of a clot-solver child"),
            ("a y_mm block on s262_wideclot", ["W_281"], lambda c: c["series"]["s262_wideclot"].__setitem__("y_mm", ser(c)["y_mm"]), "y_mm is read only for the series y_mm"),
            ("a clot key (clot_override) on the steady child", ["MM_STEADY"], lambda c: child(c, "MM_STEADY").__setitem__("clot_override", {"shape": "none"}), "(stray ['clot_override'], missing [])"),
            ("a per-child cap of 2.0 GiB below the priced MM_LT output (3.586; MM_LT's own 4.0 removed)", ["MM_LT"], lambda c: (ser(c)["y_gate"]["wide"]["output"].__setitem__("child_cap_gib", 2.0), child(c, "MM_LT").pop("child_cap_gib")), "over the 2.0 GiB per-child cap")):
        rc, _b, last = filtered_generation(flt, mutate_controls=mut)
        assert rc != 0 and why in last, (label, rc, last)
        print(f"   ymm gen: refused, {label}: ...{last[-90:]}")
    # defects planted in a PATCHED generator copy: the read-back must refuse each (the writers are replaced, the read-backs are untouched)
    for label, flt, old, new, why in (
            ("the fan entry written as a fixedValue (the table says fanPressure)", ["MM_GATE"], '        p_inlet = y_mm.fan_entry(*spec["mm_fan"]) + "\\n"',
             '        p_inlet = "    inlet { type fixedValue; value uniform 6.4e-3; }\\n"', "0/p patch inlet is 'fixedValue', the table says 'fanPressure'"),
            ("limitedLinearV not written", ["MM_GATE"], "            schemes.write_text(y_mm.apply_schemes(schemes.read_text()))", "            pass", "not 'bounded Gauss limitedLinearV 1'"),
            ("permeabilityFloor not written", ["MM_GATE"], '            add_or_replace_entry(props, "permeabilityFloor", repr(float(series["y_mm"]["permeability_floor_m2"])))', "            pass",
             "writes permeabilityFloor 0 times, not once"),
            ("magSqrU / inletU2 not written (the gate)", ["MM_GATE"], "                    functions_body += y_mm.function_objects()", "                    pass", "wide controlDict must hold exactly one magSqrU function object"),
            ("the steady U inlet written along y, (0 v_bar 0), not along the parent axis", ["MM_STEADY"], '    u_inlet = f"    inlet {{ type fixedValue; value uniform ({float(v_bar)!r} 0 0); }}\\n"',
             '    u_inlet = f"    inlet {{ type fixedValue; value uniform (0 {float(v_bar)!r} 0); }}\\n"', "0/U inlet value is"),
            ("the steady U inlet left zeroGradient (the launch-1 form)", ["MM_STEADY"], '    u_inlet = f"    inlet {{ type fixedValue; value uniform ({float(v_bar)!r} 0 0); }}\\n"',
             '    u_inlet = "    inlet { type zeroGradient; }\\n"', "0/U patch inlet is 'zeroGradient', the table says 'fixedValue'"),
            ("the steady p inlet written as a fixedValue (the table says zeroGradient)", ["MM_STEADY"], '    p_inlet = "    inlet { type zeroGradient; }\\n"',
             '    p_inlet = "    inlet { type fixedValue; value uniform 6.4e-3; }\\n"', "0/p patch inlet is 'fixedValue', the table says 'zeroGradient'"),
            ("magSqrU / inletU2 not written (the steady child)", ["MM_STEADY"], "    fo = y_gate_function_objects() + y_wide_plane_flux_objects(ext) + y_mm.function_objects()",
             "    fo = y_gate_function_objects() + y_wide_plane_flux_objects(ext)", "the steady controlDict declares the function objects")):
        rc, _b, last = filtered_generation(flt, patch_generator=(old, new))
        assert rc != 0 and why in last, (label, rc, last)
        print(f"   ymm gen: refused, a patched generator that omits {label}: ...{last[-90:]}")


def ymm_steady_inlet_defects(runs: Path, controls: dict, mesh_text: str) -> list:
    """Amendment 3.1 C5: the WRITTEN MM_STEADY inlet. 0/U inlet = fixedValue uniform (v_bar 0 0) with v_bar the series' v_bar_sim (controls y_mm.units), along the parent axis (+x); 0/p inlet zeroGradient;
    child.json mm.inlet "fixedValue" and mm.v_bar_sim_m_s the same number; and the predicted iteration-1 orientedSum(phi) at the inlet = v_bar x (sum of the inlet faces' outward area vectors . x), from the
    blockMeshDict's own inlet faces (right-hand rule on the listed vertices), equal to -v_bar A_in with A_in = D0 x depth to 1e-9 relative (an axis, sign or area error shows here, before Colab). [] = as designed."""
    out = []
    vbar = controls["series"]["y_mm"]["y_mm"]["units"]["v_bar_sim_m_s"]
    u = (runs / "MM_STEADY" / "0" / "U").read_text()
    p = (runs / "MM_STEADY" / "0" / "p").read_text()
    spec = json.loads((runs / "MM_STEADY" / "child.json").read_text())
    want_u = f"inlet {{ type fixedValue; value uniform ({vbar!r} 0 0); }}"
    if want_u not in u:
        out.append(f"0/U does not carry `{want_u}`")
    if "inlet { type zeroGradient; }" not in p or "fanPressure" in p:
        out.append("0/p inlet is not a plain zeroGradient (or a fanPressure is still written)")
    if spec["mm"]["inlet"] != "fixedValue" or spec["mm"]["v_bar_sim_m_s"] != vbar:
        out.append(f"child.json mm.inlet {spec['mm']['inlet']!r} / v_bar {spec['mm']['v_bar_sim_m_s']!r}, wanted 'fixedValue' / {vbar!r}")
    verts = [tuple(float(x) for x in m) for m in re.findall(r"\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)\s*//\s*\d+\s+\w+", mesh_text)]
    blk = re.search(r"(?s)\binlet\s*\{\s*type\s+patch;\s*faces\s*\((.*?)\)\s*;\s*\}", mesh_text)
    faces = [tuple(int(i) for i in f.split()) for f in re.findall(r"\(([\d\s]+)\)", blk.group(1))]
    ax = ay = az = 0.0
    for f in faces:
        v = [verts[i] for i in f]
        for k in range(1, len(v) - 1):          # fan triangulation of the (planar) quad: the area vector is 1/2 of the cross product
            a = tuple(v[k][j] - v[0][j] for j in range(3))
            b = tuple(v[k + 1][j] - v[0][j] for j in range(3))
            ax += 0.5 * (a[1] * b[2] - a[2] * b[1])
            ay += 0.5 * (a[2] * b[0] - a[0] * b[2])
            az += 0.5 * (a[0] * b[1] - a[1] * b[0])
    ext = spec["y_gate"]["geometry_sim"]
    a_in = ext["D0_m"] * ext["depth_m"]
    q1 = vbar * ax                              # sum(phi) over the inlet at iteration 1 for U = (v_bar 0 0): U . S summed
    if abs(ay) > 1e-9 * abs(ax) or abs(az) > 1e-9 * abs(ax) or abs(q1 + vbar * a_in) > 1e-9 * vbar * a_in:
        out.append(f"the inlet faces' area vector is ({ax:.6g} {ay:.6g} {az:.6g}) against A_in {a_in:.6g}: the predicted orientedSum(phi) {q1:.6g} is not -v_bar A_in {-vbar * a_in:.6g}")
    return out


def _ymm_inlet_section() -> None:
    """The written MM_STEADY inlet (Amendment 3.1 C5), then each defect planted in the written files or the mesh, each REFUSED."""
    import copy
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    mesh_text = (CASE / "constant" / "yGate" / "mm_blockMeshDict_YS794_L914").read_text()
    seen = {}

    def inspect(root):
        runs = root / "runs"
        assert ymm_steady_inlet_defects(runs, controls, mesh_text) == [], ymm_steady_inlet_defects(runs, controls, mesh_text)
        vbar = controls["series"]["y_mm"]["y_mm"]["units"]["v_bar_sim_m_s"]
        seen["u"], seen["p"] = (runs / "MM_STEADY" / "0" / "U").read_text(), (runs / "MM_STEADY" / "0" / "p").read_text()
        seen["spec"] = (runs / "MM_STEADY" / "child.json").read_text()
        seen["vbar"] = vbar
        # plants: each on a COPY of the written case
        for label, fn, why in (
                ("U along y", lambda r: (r / "MM_STEADY" / "0" / "U").write_text(seen["u"].replace(f"({vbar!r} 0 0)", f"(0 {vbar!r} 0)")), "0/U does not carry"),
                ("U reversed", lambda r: (r / "MM_STEADY" / "0" / "U").write_text(seen["u"].replace(f"({vbar!r} 0 0)", f"({-vbar!r} 0 0)")), "0/U does not carry"),
                ("U 1% off", lambda r: (r / "MM_STEADY" / "0" / "U").write_text(seen["u"].replace(f"({vbar!r} 0 0)", f"({vbar * 1.01!r} 0 0)")), "0/U does not carry"),
                ("p back to fanPressure", lambda r: (r / "MM_STEADY" / "0" / "p").write_text(seen["p"].replace("inlet { type zeroGradient; }", "inlet { type fanPressure; }")), "0/p inlet is not a plain zeroGradient"),
                ("child.json mm.inlet stale (fanPressure)", lambda r: (r / "MM_STEADY" / "child.json").write_text(seen["spec"].replace('"inlet": "fixedValue"', '"inlet": "fanPressure"')), "child.json mm.inlet")):
            cp = Path(tempfile.mkdtemp(prefix="ymm-inlet-", dir=root))
            shutil.copytree(runs / "MM_STEADY", cp / "MM_STEADY")
            fn(cp)
            d = ymm_steady_inlet_defects(cp, controls, mesh_text)
            assert any(why in x for x in d), (label, d)
            print(f"   ymm inlet: refused, {label}: {d[0][:100]}")
    rc, built, last = filtered_generation(["MM_STEADY"], inspect=inspect)
    assert rc == 0 and built == ["MM_STEADY"], (rc, built, last)
    print(f"   ymm inlet: the written MM_STEADY inlet is U fixedValue uniform ({seen['vbar']!r} 0 0), p zeroGradient, child.json mm.inlet fixedValue; the blockMeshDict's inlet faces give a predicted iteration-1 Q_in = -v_bar A_in to 1e-9")
    # the mesh: an inlet face listed the other way round flips the normal (U would point out of the domain): refused
    flipped = re.sub(r"\(0 2 28 26\)", "(0 26 28 2)", mesh_text, count=1)
    assert flipped != mesh_text

    def inspect2(root):
        d = ymm_steady_inlet_defects(root / "runs", controls, flipped)
        assert any("not -v_bar A_in" in x for x in d), d
        print(f"   ymm inlet: refused, an inlet face listed the other way round (its normal +x: the inflow would be an outflow): {d[0][:100]}")
    rc, _b, last = filtered_generation(["MM_STEADY"], inspect=inspect2)
    assert rc == 0, last


def _ymm_cap_section() -> None:
    """The output caps of the Y_MM series, each refusal on its own (DECISIONS D3: MM_LT alone carries 4.0 GiB, the others 3.0, the batch 8.0; the full writes are priced at the 24 B per component
    bound, 146.5 / 104.6 x the measured size, verification 14 A2). Prices at this cadence: MM_LT 3.586 GiB (11 full sets), MM_GATE 0.623 (3 t_tr hold, 1350 steps upper; 0.612 before Amendment 3.1), MM_STEADY 0.577; one clock-stop set is 0.248 GiB."""
    def ser(c):
        return c["series"]["y_mm"]

    def child(c, cid):
        return next(x for x in c["children"] if x["child_id"] == cid)

    def setc(cid, key, value):
        return lambda c: child(c, cid).__setitem__(key, value)

    def sets(cid, n):
        return lambda c: child(c, cid)["price_basis"].__setitem__("clock_stop_sets", n)

    def purge(n):
        return lambda c: child(c, "MM_STEADY")["steady"].__setitem__("purge_write", n)

    def both(*fns):
        def m(c):
            for f in fns:
                f(c)
        return m

    def dropc(cid, key):
        return lambda c: child(c, cid).pop(key)

    def dropo(key):
        return lambda c: ser(c)["y_gate"]["wide"]["output"].pop(key)

    def seto(key, value):
        return lambda c: ser(c)["y_gate"]["wide"]["output"].__setitem__(key, value)
    rc, built, last = filtered_generation(["MM_LT"])
    assert rc == 0 and built == ["MM_LT"], ("MM_LT at 4.0 GiB generates", rc, built, last)
    print(f"   ymm cap: MM_LT generates under its own 4.0 GiB cap ({last[:50]})")
    # 9 clock-stop sets (3 main + 9 = 12 full writes) is 3.83 GiB: under 4.0; 10 is 4.08: over
    rc, built, last = filtered_generation(["MM_LT"], mutate_controls=sets("MM_LT", 9))
    assert rc == 0 and built == ["MM_LT"], ("MM_LT with 9 restart sets (3.83 GiB) is under 4.0", rc, built, last)
    print(f"   ymm cap: MM_LT with 9 restart sets (3.83 GiB, one set under the cap's room) generates ({last[:50]})")
    for label, flt, mut, why in (
            ("MM_LT at the current cadence under the series' 3.0 GiB cap (no child_cap_gib): 3.586 GiB", ["MM_LT"], dropc("MM_LT", "child_cap_gib"), "MM_LT: writes 3.586 GiB"),
            ("MM_LT priced above its 4.0 GiB (10 restart sets: 4.08 GiB)", ["MM_LT"], sets("MM_LT", 10), "over the 4.0 GiB per-child cap"),
            ("MM_LT's child_cap_gib 4.01", ["MM_LT"], setc("MM_LT", "child_cap_gib", 4.01), "must lie in (3.0, 4.0] GiB"),
            ("MM_LT's child_cap_gib 3.0 (not above the series')", ["MM_LT"], setc("MM_LT", "child_cap_gib", 3.0), "must lie in (3.0, 4.0] GiB"),
            ("MM_GATE carrying child_cap_gib 4.0", ["MM_GATE"], setc("MM_GATE", "child_cap_gib", 4.0), "is read only for the lt child"),
            ("MM_STEADY carrying child_cap_gib 4.0", ["MM_STEADY"], setc("MM_STEADY", "child_cap_gib", 4.0), "stray ['child_cap_gib']"),
            ("MM_GATE priced above 3.0 GiB (10 restart sets: 3.103 GiB at the 3 t_tr hold, Amendment 3.1 C1)", ["MM_GATE"], sets("MM_GATE", 10), "MM_GATE: writes 3.103"),
            ("MM_STEADY priced above 3.0 GiB (purge_write 16: 17 kept directories, 3.01 GiB)", ["MM_STEADY"], purge(16), "over the 3.0 GiB per-child cap"),
            ("the batch above 8 GiB with every child under its own cap (LT 3.586 + GATE 9 sets 2.84 + STEADY purge 15 2.83 = 9.26 GiB; S33: the launch set is the whole series, its filter word)", ["y_mm"],
             both(sets("MM_GATE", 9), purge(15)), "over the 8.0 GiB batch cap"),
            ("the series' output.full_bytes_bound_ratio dropped", ["MM_LT"], dropo("full_bytes_bound_ratio"), "full_bytes_bound_ratio is required"),
            ("the series' output.full_bytes_bound_ratio 1.0 (the measured size)", ["MM_LT"], seto("full_bytes_bound_ratio", 1.0), "must be 146.5 / 104.6")):
        rc, _b, last = filtered_generation(flt, mutate_controls=mut)
        assert rc != 0 and why in last, (label, rc, last)
        print(f"   ymm cap: refused, {label}: ...{last[-100:]}")
    # the bracket of the batch negative: the batch total just under 8 GiB generates (GATE 5 sets 1.85 + STEADY purge 6 1.26 + LT 3.59 = 6.7)
    rc, built, last = filtered_generation(["y_mm"], mutate_controls=both(sets("MM_GATE", 5), purge(6)))
    assert rc == 0 and sorted(built) == sorted(YMM_CHILDREN), ("the batch under 8 GiB generates", rc, built, last)
    print(f"   ymm cap: the batch at about 6.7 GiB (GATE 5 sets, STEADY purge 6) generates ({last[:50]})")


def _ymm_expect_section() -> None:
    import copy
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    design = S262_REPO / YMM_DESIGN
    assert design.is_file(), f"the design is absent: {design}"
    text = design.read_text()
    base = ymm_expectation_defects(controls, text)
    assert base == [], base
    lines = text.split("\n")
    print(f"   ymm expect: the three children hold design lines 63, 65, 67-71, 73-89 and Amendment 2.1's 121-128 verbatim (MM_STEADY and MM_GATE also Amendments 3 and 3.1, 151-193), and the failing-run and source keys")

    def edit(cid, fn):
        c = copy.deepcopy(controls)
        fn(next(x for x in c["children"] if x["child_id"] == cid))
        return c
    line_73 = lines[72].strip()
    for label, c, why in (
            ("a line of section 4 removed from MM_LT", edit("MM_LT", lambda x: x.update(expectation=x["expectation"].replace(line_73, ""))), "MM_LT: expectation does not hold design line 73 verbatim"),
            ("one word altered in MM_GATE's expectation (line 67)", edit("MM_GATE", lambda x: x.update(expectation=x["expectation"].replace(lines[66].strip(), lines[66].strip().replace("above", "below", 1)))), "MM_GATE: expectation does not hold design line 67"),
            ("Amendment 2.1 removed from MM_STEADY", edit("MM_STEADY", lambda x: x.update(expectation=x["expectation"].replace(lines[120].strip(), ""))), "MM_STEADY: expectation does not hold design line 121"),
            ("Amendment 3.1 C4 (the seed guard) removed from MM_STEADY", edit("MM_STEADY", lambda x: x.update(expectation=x["expectation"].replace(lines[189].strip(), ""))), "MM_STEADY: expectation does not hold design line 190"),
            ("one word altered in MM_GATE's C2 (line 187: matched flow)", edit("MM_GATE", lambda x: x.update(expectation=x["expectation"].replace(lines[186].strip(), lines[186].strip().replace("matched flow", "equal flow", 1)))), "MM_GATE: expectation does not hold design line 187"),
            ("Amendment 3 (line 151) removed from MM_GATE", edit("MM_GATE", lambda x: x.update(expectation=x["expectation"].replace(lines[150].strip(), ""))), "MM_GATE: expectation does not hold design line 151"),
            ("MM_GATE's failing-run key emptied", edit("MM_GATE", lambda x: x.update(_what_a_failing_run_looks_like="")), "MM_GATE: _what_a_failing_run_looks_like is empty"),
            ("MM_LT's source key removed", edit("MM_LT", lambda x: x.pop("_every_number_and_its_source")), "MM_LT: _every_number_and_its_source is empty"),
            ("MM_STEADY removed", (lambda c: (c.update(children=[x for x in c["children"] if x["child_id"] != "MM_STEADY"]), c)[1])(copy.deepcopy(controls)), "the y_mm children are")):
        d = ymm_expectation_defects(c, text)
        assert any(why in x for x in d), (label, d)
        print(f"   ymm expect: refused, {label}: {d[0][:90]}")


def _ymm_batch87_section() -> None:
    import importlib.util
    sp = importlib.util.spec_from_file_location("nbsel_ymm", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    batch, batches = nbsel.parse(nbsel.source_of(nbp))
    assert batch == max(batches) and 91 in batches and 88 in batches and 87 in batches and 86 in batches, (batch, max(batches))      # BATCH 91 (the flat-fork tip-tear series) is read by its number, 92 is the newest; BATCH 87 stays launchable
    assert batches[87].split() == YMM_CHILDREN, batches[87]
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    assert names["LAUNCHES"][87] == {1: ("MM_STEADY MM_GATE", 9.5), 2: ("MM_LT", 9.7)}, names["LAUNCHES"][87]    # launch 1 = 4.6 + 4.86 = 9.46 h of child wall time at the caps (Amendment 3.1 C1)
    assert 87 in names["ONE_CORE_BATCHES"], "BATCH 87 must run on the 1-core runtime"
    launch_filters_generate(nbsel, 87, filtered_generation)
    records = nbsel.check_launches(nbsel.launch_cell(nbp), CASE / "constant" / "mainCaseControls.json", 72)
    mine = [r for r in records if r["batch"] == 87]
    by = {(r["launch"], r.get("variant", "cold")): r for r in mine}
    assert sorted(by) == [(1, "cold"), (2, "cold"), (2, "restart")], sorted(by)
    want = {1: ["MM_STEADY", "MM_GATE"], 2: ["MM_LT"]}
    for (n, variant_), rec in by.items():
        a = rec["argv"]
        assert rec["children"] == want[n] and a[a.index("--only") + 1].split() == want[n], (n, variant_, rec["children"], a)
        assert "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1" and rec["library_passed"] == [], (n, a)
        assert not any(f in a for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver", "--s26-solver")), (n, a)
    a1, a2c, a2r = by[(1, "cold")]["argv"], by[(2, "cold")]["argv"], by[(2, "restart")]["argv"]
    assert "--seed-from" not in a1 and "--restart-from" not in a1, ("launch 1 is a cold start with no seed", a1)
    assert "--seed-from" in a2c and "--restart-from" not in a2c, ("launch 2 session 1 is seeded from launch 1's tarball", a2c)
    assert "--restart-from" in a2r and "--seed-from" not in a2r, ("launch 2 later sessions are restarted, never seeded", a2r)
    assert any("ONLY AFTER" in ln.upper() and "READY ON LAUNCH 1" in ln.upper() for ln in by[(2, "cold")]["printed"]), "launch 2 does not print that it starts only after launch 1 is READY"
    print(f"   ymm batch87: the newest batch is {batch}, BATCH 87 and BATCH 86 stay launchable; launches {{1: MM_STEADY MM_GATE 9.5 h, 2: MM_LT 9.7 h}} on the 1-core runtime; launch 1 cold with no seed, launch 2 session 1 --seed-from, "
          "later sessions --restart-from (never both); the notebook's filters generate by themselves in the notebook's order")


def _ymm_runner_section() -> None:
    for argv in (("AM2020_planar_mural_detachment",), ("--self-test",)):
        r = subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / "check_runner_staging.py"), *argv], capture_output=True, text=True)
        assert r.returncode == 0, f"check_runner_staging.py {' '.join(argv)} exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    print("   ymm runner: check_runner_staging.py exit 0, and its --self-test exit 0 (foamRun + incompressibleFluid needs no phaseClotProperties)")


def ymm_checks(only: str | None = None) -> None:
    sections = (("units", _ymm_units_section), ("scoring", _ymm_scoring_section), ("mesh", _ymm_mesh_section), ("start", _ymm_start_section), ("gen", _ymm_gen_section), ("inlet", _ymm_inlet_section), ("cap", _ymm_cap_section),
                ("expect", _ymm_expect_section), ("batch87", _ymm_batch87_section), ("runner", _ymm_runner_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no BATCH 87 section named {only!r}"


# ---- Y_MCA (design research/designs/2026-11-12-case-y-mca-stiff-clot.md + Amendment 1; case-engineer 05 and 07) ----
# Run alone: python3 -B -c "import dry_run; dry_run.ymca_checks('<section>')"   (sections: batch88, frames, seed, restart)
#   batch88   the newest batch is 88; launches {1: MCA_STEADY MCA_GATE 9.5 h, 2: MCA_S29 9.7 h} on the 1-core runtime; launch 1 cold with no seed, launch 2 session 1 --seed-from, later sessions
#             --restart-from (never both), each refusal of launch_plan's BATCH 88 branch shown; each launch's filter generates by itself.
#   frames    MCA_S29's WRITTEN controlDict writes a frame at every MM_LT frame time 0.0022 k, k = 1..12 (MM_LT stands at 4.58 t_tr = 26.6 ms, DECISIONS 2026-11-12: the matched times), and
#             the planted cadences 0.0033 s and an early movie end are refused.
#   seed      the runner's --seed-from (stage_seed) on a launch-1 tarball, then Allrun's y_mm_start.py on the generated MCA_S29, up to the solver invocation; a y_mm tarball, a 138,770-cell gate
#             and no seed are each refused.
#   restart   the runner's --restart-from (stage_restart) on a session-1 tarball of MCA_S29 (frames + full writes), then Allrun's restart_driver.py on the regenerated case, up to the solver
#             invocation; a session written at the old 0.0022 s cadence (other dictionaries) and a session with frames only are each refused.
YMCA_CHILDREN = ["MCA_STEADY", "MCA_GATE", "MCA_S29"]
YMCA_MM_LT_FRAMES = 12          # MM_LT's frames 0.0022 k reached by its session 1 (4.58 t_tr x 5.81 ms = 26.6 ms >= 12 x 2.2 ms)
YMCA_MM_LT_FRAME_S = 0.0022     # MM_LT's movie interval (its controls write_schedule)
YMCA_FOOTER = "\n// ************************************************************************* //\n"


def ymca_frame_defects(control_text: str, k_max: int = YMCA_MM_LT_FRAMES) -> list:
    """The MM_LT frame times 0.0022 k (k = 1..k_max) that the controlDict's frame writer (the writeObjects block that writes U, adjustableRunTime) does NOT write. A time is written when it
    lies in [startTime, min(endTime, the run's endTime)] and is a whole multiple of the block's writeInterval (to 1e-9 of the interval)."""
    end = float(re.search(r"(?m)^endTime\s+([^;\s]+)\s*;", control_text).group(1))
    blocks = []
    for m in re.finditer(r"(?m)^\s*type\s+writeObjects\s*;", control_text):
        body = control_text[m.end():control_text.index("\n    }", m.end())]
        get = lambda k: re.search(rf"(?m)^\s*{k}\s+([^;\n]+?)\s*;", body)
        if get("objects") and re.search(r"\bU\b", get("objects").group(1)) and get("writeControl").group(1) == "adjustableRunTime":
            blocks.append((float(get("writeInterval").group(1)), float(get("startTime").group(1)), min(float(get("endTime").group(1)), end)))
    if not blocks:
        return ["no writeObjects block writes U on adjustableRunTime"]
    missing = []
    for k in range(1, k_max + 1):
        t = round(YMCA_MM_LT_FRAME_S * k, 12)
        if not any(t0 <= t <= t1 and abs(t / iv - round(t / iv)) < 1e-9 for iv, t0, t1 in blocks):
            missing.append(t)
    return missing


def _ymca_generated(cid: str, dest: Path) -> Path:
    """The generated child `cid` (create_cases.py filtered to it, on a fresh copy), copied to dest/<cid>; the controls copied to dest/mainCaseControls.json."""
    def keep(root):
        shutil.copytree(root / "runs" / cid, dest / cid)
        shutil.copy2(root / "constant" / "mainCaseControls.json", dest / "mainCaseControls.json")
    rc, built, last = filtered_generation([cid], inspect=keep)
    assert rc == 0 and built == [cid], (cid, rc, built, last)
    return dest / cid


def _ymca_field(dims: str, kind: str, n: int, value: str, cls: str, name: str) -> str:
    return (f"FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {name};\n}}\ndimensions {dims};\ninternalField nonuniform List<{kind}>\n{n}\n(\n"
            + (value + "\n") * n + ")\n;\nboundaryField\n{\n}\n" + YMCA_FOOTER)


def _ymca_full_write(d: Path, t: str, index: int, n: int, dims_u: str, dims_p: str) -> None:
    """A full write of the clot solver (restart_driver.FULL_WRITE_REQUIRED: w, U, p, phiSkel, uniform/time; every file closed by the footer)."""
    d.mkdir(parents=True)
    (d / "U").write_text(_ymca_field(dims_u, "vector", n, "(0.25 0.0125 0)", "volVectorField", "U"))
    (d / "p").write_text(_ymca_field(dims_p, "scalar", n, "0.003", "volScalarField", "p"))
    for f in ("w", "phiSkel"):
        (d / f).write_text(f"FoamFile\n{{\n    object {f};\n}}\ninternalField uniform 0;\n" + YMCA_FOOTER)
    (d / "uniform").mkdir()
    (d / "uniform" / "time").write_text(f"FoamFile\n{{\n    object time;\n}}\nvalue {t};\nname \"{t}\";\nindex {index};\ndeltaT 5e-06;\n" + YMCA_FOOTER)


def _ymca_tar(tarball: Path, top: str, tree: Path, child: str) -> None:
    import tarfile
    with tarfile.open(tarball, "w:gz") as tf:
        tf.add(str(tree), arcname=f"{top}/runs/{child}")


def _ymca_runner():
    import importlib.util
    sp = importlib.util.spec_from_file_location("runner_ymca", YMM_SCRIPTS / "run_main_case_colab.py")
    mod = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(mod)
    return mod


def _ymca_batch88_section(B: int = 88, kids: list = YMCA_CHILDREN) -> None:
    """BATCH 88 (y_mca) or, with B 89 and YMCU_CHILDREN, BATCH 89 (y_mcu): the same two launches."""
    import importlib.util
    sp = importlib.util.spec_from_file_location("nbsel_ymca", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    batch, batches = nbsel.parse(nbsel.source_of(nbp))
    assert batch == max(batches) and 91 in batches and 88 in batches and 87 in batches, (batch, max(batches))      # 91 by its number, 92 is the newest
    nt = ["MCA_NT"] if B == 88 else []      # S33: BATCH 88 has a third launch, the no-tearing clot, a chain like launch 2
    assert batches[B].split() == kids + nt, batches[B]
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    assert names["LAUNCHES"][B] == {1: (" ".join(kids[:2]), 9.5), 2: (kids[2], 9.7), **({3: (nt[0], 9.7)} if nt else {})}, names["LAUNCHES"][B]    # launch 1 = 4.6 + 4.86 = 9.46 h; launches 2 and 3 = wall_budget_h 9.72
    assert B in names["ONE_CORE_BATCHES"] and names["LAUNCH_CONCURRENCY"][B] == 1, f"BATCH {B} must run on the 1-core runtime"
    launch_filters_generate(nbsel, B, filtered_generation)
    records = nbsel.check_launches(nbsel.launch_cell(nbp), CASE / "constant" / "mainCaseControls.json", 72)
    by = {(r["launch"], r.get("variant", "cold")): r for r in records if r["batch"] == B}
    assert sorted(by) == [(1, "cold"), (2, "cold"), (2, "restart")] + ([(3, "cold"), (3, "restart")] if nt else []), sorted(by)
    want = {1: kids[:2], 2: kids[2:], **({3: nt} if nt else {})}
    for (n, variant_), rec in by.items():
        a = rec["argv"]
        assert rec["children"] == want[n] and a[a.index("--only") + 1].split() == want[n], (n, variant_, rec["children"], a)
        assert "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1" and rec["library_passed"] == [], (n, a)
    a1, a2c, a2r = by[(1, "cold")]["argv"], by[(2, "cold")]["argv"], by[(2, "restart")]["argv"]
    assert "--seed-from" not in a1 and "--restart-from" not in a1, ("launch 1 is a cold start with no seed", a1)
    assert "--seed-from" in a2c and "--restart-from" not in a2c, ("launch 2 session 1 is seeded from launch 1's tarball", a2c)
    assert "--restart-from" in a2r and "--seed-from" not in a2r, ("launch 2 later sessions are restarted, never seeded", a2r)
    assert any("ONLY AFTER" in ln.upper() and "READY ON LAUNCH 1" in ln.upper() for ln in by[(2, "cold")]["printed"]), "launch 2 does not print that it starts only after launch 1 is READY"
    if nt:
        a3c, a3r = by[(3, "cold")]["argv"], by[(3, "restart")]["argv"]
        assert "--seed-from" in a3c and "--restart-from" not in a3c and "--restart-from" in a3r and "--seed-from" not in a3r, ("launch 3 is a chain like launch 2", a3c, a3r)
        assert any("ONLY AFTER MCA_S29" in ln for ln in by[(3, "cold")]["printed"]), "launch 3 does not print that it starts only after MCA_S29 has run on the fixed build"
    # the BATCH 88 branch of the notebook's own launch_plan, each refusal on its own
    fn = nbsel.launch_functions(nbsel.launch_cell(nbp))
    plan = lambda lnum, restart="", seed="": fn["launch_plan"](B, lnum, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"], 1, say=lambda _l: None,
                                                               one_core={"batches": names["ONE_CORE_BATCHES"], "threads": 1}, restart_from=restart, seed_from=seed)
    for label, args, frag in (("launch 1 with a seed", (1, "", "s.tar.gz"), "launch 1 is a cold start"), ("launch 1 restarted", (1, "r.tar.gz", ""), "launch 1 is a cold start"),
                              ("launch 2 with neither", (2, "", ""), "EXACTLY ONE of SEED_FROM"), ("launch 2 with both", (2, "r.tar.gz", "s.tar.gz"), "EXACTLY ONE of SEED_FROM"),
                              ("launch 3 with neither" if nt else "launch 3", (3, "", ""), "EXACTLY ONE of SEED_FROM" if nt else ""), ("launch 4", (4, "", ""), "")):
        try:
            plan(*args)
        except ValueError as error:
            assert frag in str(error), (label, str(error))
        else:
            raise AssertionError(f"BATCH {B} {label}: launch_plan accepted it")
    print(f"   batch{B}: the newest batch is 89 (87, 88 stay launchable); launches {{1: {kids[0]} {kids[1]} 9.5 h, 2: {kids[2]} 9.7 h}} on the 1-core runtime; launch 1 cold, launch 2 session 1 "
          "--seed-from, later sessions --restart-from; 5 launch_plan refusals shown; each filter generates by itself")


def _ymca_frames_section(cid: str = "MCA_S29") -> None:
    with tempfile.TemporaryDirectory(prefix="ymca-frames-") as tmp:
        case = _ymca_generated(cid, Path(tmp))
        text = (case / "system" / "controlDict").read_text()
    assert ymca_frame_defects(text) == [], ymca_frame_defects(text)
    assert "writeInterval   0.0011;" in text, "MCA_S29's movie interval is not Amendment 1.1's 1.1e-3 s"
    for label, bad, want in (("a 0.0033 s movie interval", text.replace("writeInterval   0.0011;", "writeInterval   0.0033;"), [0.0022, 0.0044, 0.0088, 0.011, 0.0154, 0.0176, 0.022, 0.0242]),
                             ("the movie ending at 0.02 s", text.replace("endTime         0.048400001;", "endTime         0.02;"), [0.022, 0.0242, 0.0264]),
                             ("the movie starting at 0.005 s", text.replace("startTime       0;\n        endTime         0.048400001;", "startTime       0.005;\n        endTime         0.048400001;"), [0.0022, 0.0044])):
        got = ymca_frame_defects(bad)
        assert got == want, (label, got)
    print(f"   frames: {cid}'s written controlDict writes U at every MM_LT frame time 0.0022 k, k = 1..{YMCA_MM_LT_FRAMES}; 3 planted schedules refused")


def _ymca_seed_section(kids: list = YMCA_CHILDREN, n_want: int = 140250) -> None:
    """y_mca's seed replay or, with YMCU_CHILDREN and 142,860, y_mcu's; both also refuse a gate that exited 136 (OI-108)."""
    import os
    runner = _ymca_runner()
    starter = YMM_SCRIPTS / "y_gate" / "y_mm_start.py"
    saved = os.environ.pop("AM2020_SEED_FROM", None)
    try:
        with tempfile.TemporaryDirectory(prefix="ymca-seed-") as tmp:
            tmp = Path(tmp)
            case = _ymca_generated(kids[2], tmp / "gen")
            controls = tmp / "gen" / "mainCaseControls.json"
            n = int(json.loads((case / "constant" / "yGate.json").read_text())["mesh"]["counts"]["nCells"])
            assert n == n_want, n
            dims = {f: re.search(r"(?m)^\s*dimensions\s+(\[[^\]]*\])\s*;", (case / "0" / f).read_text()).group(1) for f in ("U", "p")}
            # what the initialiser writes before y_mm_start in Allrun: 0/c (c < 0 in the clot) and its summary
            solid = 17
            (case / "0" / "c").write_text("FoamFile\n{\n    class volScalarField;\n    object c;\n}\ndimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar>\n"
                                          f"{n}\n(\n" + "-1\n" * solid + "1\n" * (n - solid) + ")\n;\nboundaryField\n{\n}\n")
            (case / "postProcessing" / "initialisation").mkdir(parents=True)
            (case / "postProcessing" / "initialisation" / "summary.json").write_text(json.dumps({"solid_cells": solid}))

            def gate_tarball(name: str, child: str, cells: int, code: str = "0") -> Path:
                tree = tmp / name / child
                _ymca_full_write(tree / "0.0174", "0.0174", 1350, cells, dims["U"], dims["p"])
                (tree / "log.phaseClotAxisymmetricFluid").write_text("End\n")
                (tree / "run-exit-code.txt").write_text(code + "\n")                 # OI-108: y_mm_start refuses a gate seed that did not exit 0
                tb = tmp / f"case-after-run-{name}.tar.gz"
                _ymca_tar(tb, f"case-after-run-{name}", tree, child)
                return tb
            good = gate_tarball("L1", kids[1], n)
            assert runner.stage_seed("", False, list(kids), controls, starter, tmp / "none") is None, "launch 1 needs no external seed"
            rec = runner.stage_seed(str(good), False, [kids[2]], controls, starter, tmp / "seed")
            assert rec is not None and os.environ["AM2020_SEED_FROM"] == str(tmp / "seed"), rec
            r = subprocess.run([sys.executable, "-B", str(starter), str(case), "--source", os.environ["AM2020_SEED_FROM"]], capture_output=True, text=True)
            assert r.returncode == 0, f"y_mm_start.py on MCA_S29 exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
            out = json.loads((case / "postProcessing" / "mmStart.json").read_text())
            assert out["seed_child"] == kids[1] and out["source_time"] == "0.0174" and out["nCells"] == n and out["Vs"]["clot_cells_c_lt_0"] == solid, out
            assert f"List<vector>\n{n_want}\n(\n(0.25 0.0125 0)\n" in (case / "0" / "U").read_text(), "0/U does not hold the gate's statement"
            os.environ.pop("AM2020_SEED_FROM", None)
            # negatives, each on its own
            for label, call, frag in (
                    ("no seed for MCA_S29 alone", lambda: runner.stage_seed("", False, [kids[2]], controls, starter, tmp / "n1"), f"seeded from ['{kids[1]}']"),
                    ("a y_mm launch-1 tarball (MM_GATE, not MCA_GATE)", lambda: runner.stage_seed(str(gate_tarball("YMM", "MM_GATE", 138770)), False, [kids[2]], controls, starter, tmp / "n2"), "Y_MM seed"),
                    ("a seed together with a restart", lambda: runner.stage_seed(str(good), True, [kids[2]], controls, starter, tmp / "n3"), "--seed-from together with --restart-from")):
                try:
                    call()
                except RuntimeError as error:
                    assert frag in str(error), (label, str(error))
                else:
                    raise AssertionError(f"stage_seed accepted {label}")
            os.environ.pop("AM2020_SEED_FROM", None)
            runner.stage_seed(str(gate_tarball("SMALL", kids[1], 138770)), False, [kids[2]], controls, starter, tmp / "n4")
            r = subprocess.run([sys.executable, "-B", str(starter), str(case), "--source", str(tmp / "n4")], capture_output=True, text=True)
            assert r.returncode == 3 and f"List<vector> 138770, the case needs List<vector> {n_want}" in r.stdout, (r.returncode, r.stdout[-300:])
            runner.stage_seed(str(gate_tarball("E136", kids[1], n, code="136")), False, [kids[2]], controls, starter, tmp / "n5")      # OI-108: an intact full write of a gate that exited 136
            r = subprocess.run([sys.executable, "-B", str(starter), str(case), "--source", str(tmp / "n5")], capture_output=True, text=True)
            assert r.returncode == 2 and "exited with code '136'" in r.stdout, ("a gate seed that exited 136 is not refused (OI-108)", r.returncode, r.stdout[-300:])
    finally:
        os.environ.pop("AM2020_SEED_FROM", None)
        if saved is not None:
            os.environ["AM2020_SEED_FROM"] = saved
    print(f"   seed: stage_seed + y_mm_start.py seed {kids[2]} from {kids[1]}'s 0.0174 full write ({n_want:,} cells, Vs in the 17 clot cells) up to the solver; "
          "no seed, a y_mm tarball, seed + restart, a 138,770-cell gate and a gate that exited 136 are each refused")


def _ymca_restart_section() -> None:
    import os
    runner = _ymca_runner()
    driver = YMM_SCRIPTS / "restart_driver.py"
    saved = os.environ.pop("AM2020_RESTART_FROM", None)
    try:
        with tempfile.TemporaryDirectory(prefix="ymca-restart-") as tmp:
            tmp = Path(tmp)
            case = _ymca_generated("MCA_S29", tmp / "gen")
            dims = {f: re.search(r"(?m)^\s*dimensions\s+(\[[^\]]*\])\s*;", (case / "0" / f).read_text()).group(1) for f in ("U", "p")}

            def session1(name: str, cadence: str | None = None, full: bool = True) -> Path:
                tree = tmp / name / "MCA_S29"
                shutil.copytree(case / "constant", tree / "constant")
                shutil.copytree(case / "system", tree / "system")
                if cadence:
                    cd = tree / "system" / "controlDict"
                    cd.write_text(cd.read_text().replace("writeInterval   0.0011;", f"writeInterval   {cadence};"))
                for k in range(1, 24):                              # the frames to 25.3 ms: U, p, q (no w): never a restart point
                    t = f"{0.0011 * k:.10g}"
                    if full and t == "0.0242":
                        continue                                    # the main write (writeInterval 0.0242) is the full write below
                    (tree / t).mkdir()
                    for f in ("U", "p", "q"):
                        (tree / t / f).write_text("frame" + YMCA_FOOTER)
                if full:
                    _ymca_full_write(tree / "0.0242", "0.0242", 4400, 3, dims["U"], dims["p"])
                    _ymca_full_write(tree / "0.0253078", "0.0253078", 4601, 3, dims["U"], dims["p"])   # the clock-stop writeNow at the wall budget
                (tree / "log.phaseClotAxisymmetricFluid").write_text("PHASE_CLOT_S34_CONFIG synthetic session-1 log: the state is of this release\n")      # restart_driver.s34_state_refusal reads the release of a state from the log it was written under; no log = undecided = refused
                tb = tmp / f"case-after-run-{name}.tar.gz"
                _ymca_tar(tb, f"case-after-run-{name}", tree, "MCA_S29")
                return tb
            rec = runner.stage_restart(str(session1("S1")), ["MCA_S29"], driver, tmp / "rs")
            assert rec["chosen"] == {"MCA_S29": "0.0253078"} and os.environ["AM2020_RESTART_FROM"] == str(tmp / "rs"), rec
            r = subprocess.run([sys.executable, "-B", str(driver), "restart", str(case), "--source", os.environ["AM2020_RESTART_FROM"] + "/MCA_S29", "--apply"], capture_output=True, text=True)
            assert r.returncode == 0, f"restart_driver.py on MCA_S29 exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
            done = json.loads((case / "restart.json").read_text())
            ctl = (case / "system" / "controlDict").read_text()
            assert done["chosen"] == "0.0253078" and done["chosen_index"] == 4601 and (case / "0.0253078" / "w").is_file(), done
            assert re.search(r"(?m)^startTime\s+0.0253078;", ctl) and "writeInterval   0.0011;" in ctl and "startTime       0;" in ctl, "the restart point or the frame window was not staged as written"
            os.environ.pop("AM2020_RESTART_FROM", None)
            # negatives, each on its own: the old cadence (another experiment's dictionaries) is refused by the driver (exit 3); a session with frames only by the runner
            fresh = _ymca_generated("MCA_S29", tmp / "gen2")
            runner.stage_restart(str(session1("OLD", cadence="0.0022")), ["MCA_S29"], driver, tmp / "rs_old")
            r = subprocess.run([sys.executable, "-B", str(driver), "restart", str(fresh), "--source", os.environ["AM2020_RESTART_FROM"] + "/MCA_S29", "--apply"], capture_output=True, text=True)
            assert r.returncode == 3 and "system/controlDict" in r.stdout + r.stderr, (r.returncode, (r.stdout + r.stderr)[-300:])
            os.environ.pop("AM2020_RESTART_FROM", None)
            try:
                runner.stage_restart(str(session1("FRAMES", full=False)), ["MCA_S29"], driver, tmp / "rs_fr")
            except RuntimeError as error:
                assert "holds no full write" in str(error), str(error)
            else:
                raise AssertionError("stage_restart accepted a session with frames only")
    finally:
        os.environ.pop("AM2020_RESTART_FROM", None)
        if saved is not None:
            os.environ["AM2020_RESTART_FROM"] = saved
    print("   ymca restart: stage_restart + restart_driver.py restart MCA_S29 from session 1's clock-stop write 0.0253078 (index 4601; 22 frames skipped) up to the solver; "
          "the 0.0022 s session (other dictionaries, exit 3) and a frames-only session are each refused")


def ymca_checks(only: str | None = None) -> None:
    sections = (("batch88", _ymca_batch88_section), ("frames", _ymca_frames_section), ("seed", _ymca_seed_section), ("restart", _ymca_restart_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no BATCH 88 section named {only!r}"


# Run alone: python3 -B -c "import dry_run; dry_run.ymcu_checks('<section>')"   (sections: batch89, frames, seed)
# Y_MCU (design 2026-11-12-case-y-mcu-unequal-daughters.md + Amendment 1; docket 20261112-1500 case-engineer 05): BATCH 88's sections on BATCH 89 (MCU_STEADY, MCU_GATE, MCU_S29;
# 142,860 cells); the seed replay also refuses a gate that exited 136 (OI-108). The restart replay is y_mca's (the same restart_driver path, schedule and dictionaries but the mesh).
YMCU_CHILDREN = ["MCU_STEADY", "MCU_GATE", "MCU_S29"]


def ymcu_checks(only: str | None = None) -> None:
    sections = (("batch89", lambda: _ymca_batch88_section(89, YMCU_CHILDREN)), ("frames", lambda: _ymca_frames_section("MCU_S29")), ("seed", lambda: _ymca_seed_section(YMCU_CHILDREN, 142860)))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no BATCH 89 section named {only!r}"


# ---- S27 (research/designs/2026-10-20-S27-ghost-network.md rev. 2 + 2.1 + the CE's E ruling R-E1..R-E3, APPROVED by Alireza 2026-10-20;
# docket research/investigations/20261020-0606-20261019-b86-l23-session1/, solver-engineer 06 and 07) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s27_checks('<section>')"   (sections: kernel, keys, refuse, s37ctor)
#   kernel   scripts/s27_kernel_tests.py (K1-D, K1-B, K2-C against UMFPACK, E under FE traps, every planted negative FAILS), exit 0 with
#            "S27 KERNEL TESTS: N of N".
#   keys     the solver prints E's five keys after transientDt and S37's five (transientF2, transientF7, transientNum2Ramp, transientNum2S1,
#            nRampCells) LAST on PHASE_CLOT_DT; on a real eefa7263 line (W_281 step 2000) with the five keys appended, and with S37's five
#            appended after them (numeric, `none`, mixed), every PHASE_CLOT_DT reader returns what it returns on the line without them (the keys
#            are appended, never positional), the key=value readers carry the keys verbatim, and G3's reader
#            (s27_continuation_gates.is_ghost, R-E3) reads a ghost, a theta <= 0 cell (-1) and a cell-less binder (-1) as designed.
#   refuse   each of the four keys G3 reads, removed from the line, is REFUSED by is_ghost with the key named.
#   s37ctor  the solver's constructor refuses a skeleton ramp that has no positive x0 (residualChi and residualPhiS both not positive), naming both keys;
#            the same check on the source with the refusal planted away FAILS.
S27_E_KEYS = ("carrierCell", "minBoundCell", "minBoundQ", "minBoundThetaIRC", "minBoundRefTheta")
# verbatim: preflight/20261019-210948-am2020-main-case/case-after-run-AM2020_planar_mural_detachment/runs/W_281/log.phaseClotAxisymmetricFluid,
# the PHASE_CLOT_DT record of step 2000 (release eefa7263: no E keys)
S27_EEFA_LINE = (
    "PHASE_CLOT_DT step=2000 time=0.025988783259775213 deltaT=2.8041850561974503e-06 dtFluidCo=0.00048189555209762904 "
    "dtWave=1.4338331133404519e-06 dtKV=3.4143185005024039e-06 dtKVTangent=2.5335384035424454e-06 dtCarrier=3.3891811306185535e-06 "
    "dtNetDiff=7.5401886240864393e-06 netDiffForm=block dtMax=5.0000000000000002e-05 dtGrowth=8.4125551685923502e-06 binder=writeAlign "
    "threads=1 netDiffCell=32893 netDiffIAS=0.00068671449208688453 netDiffR3As=889.7441656773982 netDiffW=7.5783465700996689e-08 "
    "netDiffA=0.4482462328389078 dtElastic=4503599627370496 elasticRateMax=0 elasticCell=-1 elasticR=0 elasticA=0 elasticMu=0 "
    "dtBe=3.4035068152175637e-05 beRateMax=29381.460190673268 beRateCell=36269 dtBeAcc=0.00093126725039287359 "
    "dtBeAccMax=3.5177810630827514e-08 sigmaW=10.738056122752413 traceShareW=3.0140889466124895e-06 bodyFactorW=1.0236526834927808 "
    "beAccShare0=0.0018585945797924648 beAccShare1=0.44398814923350283 beAccShare2=0.55415325618670241 dtTransport=0.0013446049010959274 "
    "transportRate=14.874257846077233 transportShare0=0.0059275764970223889 transportShare1=0.39645998144038985 "
    "transportShare2=0.59761244206259734 dtTransient=6.7995644851521575e-05 transientRate=147.06824270637424 "
    "transientNum=1.6786992114899376e-14 transientD=1.6281983265652477e-11 transientVsNorm=1.4815082176729039e-11 "
    "transientVsOldNorm=1.4827857385272356e-11 transientUNorm=1.6281983265652477e-11 transientDt=7.0104626404936254e-06")
# the S27 form of that record: writeAlign has no cell (R-E1), so minBoundCell and its three values are -1; carrierCell is the carrier's argmax
S37_KEYS = ("transientF2", "transientF7", "transientNum2Ramp", "transientNum2S1", "nRampCells")
# S37's five keys as the solver prints them (updateTransientRate's F2, F7 and the split of transientNum^2 by the ramp weight; `none` before a block solve has run, F2 where sum w = 0, F7 on the first step after a start)
S37_TAILS = (" transientF2=1.2345678901234567e-05 transientF7=3.4567890123456789e-07 transientNum2Ramp=0 transientNum2S1=1.6786992114899376e-28 nRampCells=693",
             " transientF2=none transientF7=none transientNum2Ramp=none transientNum2S1=none nRampCells=none",
             " transientF2=none transientF7=3.4567890123456789e-07 transientNum2Ramp=2.5e-30 transientNum2S1=0 nRampCells=0")
S27_E_TAIL = " carrierCell=36269 minBoundCell=-1 minBoundQ=-1 minBoundThetaIRC=-1 minBoundRefTheta=-1"
# a ghost-bound record (binder carrier; R-E3: q >= 0.999, thetaI < RC, theta > 0, ref >= 10 theta; 1e+300 is R-E2's cap, a ghost)
S27_GHOST_TAIL = " carrierCell=36269 minBoundCell=36269 minBoundQ=0.99987 minBoundThetaIRC=0.00080000000000000004 minBoundRefTheta=1e+300"
S27_THETA0_TAIL = " carrierCell=36269 minBoundCell=36269 minBoundQ=0.99987 minBoundThetaIRC=0.00080000000000000004 minBoundRefTheta=-1"


def _s27_gates():
    return _s26b_load("s27_continuation_gates_dry", ROOT_SCRIPTS_S26 / "s27_continuation_gates.py")


def _s27_kernel_section() -> None:
    import os
    env = dict(os.environ)
    env.setdefault("SUITESPARSE_ROOT", str(Path.home() / ".cache/openfoam_blood/suitesparse"))
    r = subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / "s27_kernel_tests.py")], capture_output=True, text=True, env=env)
    m = re.search(r"^S27 KERNEL TESTS: (\d+) of (\d+) expectations met$", r.stdout, re.M)
    assert r.returncode == 0 and m and m.group(1) == m.group(2), \
        f"s27_kernel_tests.py exit {r.returncode}: {(r.stdout + r.stderr)[-1500:]}"
    print(f"   s27 kernel: s27_kernel_tests.py exit 0, {m.group(1)} of {m.group(2)} expectations met (every planted negative FAILS)")


def _s27_keys_section(src: str) -> None:
    sq = _squash(src)
    pr = ('Info<< " carrierCell=" << s27CarrierCell_ << " minBoundCell=" << minCellS27 << " minBoundQ=" << minQS27 '
          '<< " minBoundThetaIRC=" << minThIRCS27 << " minBoundRefTheta=" << minRefThS27;')
    assert sq.count(pr) == 1, "the solver no longer prints S27 E's five keys in this order: the S27 readers are stale"
    i = sq.find(pr)
    # S37 appends its five keys after E's: nothing is printed between E's five and S37's block, and S37's block (both branches: the numbers, and `none`) is the whole of what follows before endl
    j = sq.find('Info<< endl;', i + len(pr))
    seg = sq[i + len(pr):j]
    s37_keys = re.findall(r"(\w+)=", " ".join(re.findall(r'"([^"]*)"', seg)))
    assert sq.rfind('" transientDt="', 0, i) >= 0 and j > 0 and sq.find('Info<<', i + len(pr)) == sq.find('Info<< " transientF2="', i + len(pr)) > 0, \
        "S27 E's keys are not followed directly by S37's keys (after transientDt, E's five, then S37's block)"
    assert tuple(s37_keys[:len(S37_KEYS)]) == S37_KEYS and set(s37_keys) == set(S37_KEYS), \
        f"S37's keys are not the LAST keys of PHASE_CLOT_DT, in the order {S37_KEYS}: the solver prints {s37_keys}"
    ac = _s26b_load("assess_case_s27", Path(__file__).resolve().parent / "assess_case.py")
    s26sc = _s26b_load("s26_smoke_compare_s27", ROOT_SCRIPTS_S26 / "s26_smoke_compare.py")
    s261 = _s26b_load("s261_smoke_compare_s27", ROOT_SCRIPTS_S26 / "s261_smoke_compare.py")
    s262 = _s26b_load("s262_wideclot_compare_s27", ROOT_SCRIPTS_S26 / "s262_wideclot_compare.py")
    dn = _s26b_load("s26_do_nothing_check_s27", ROOT_SCRIPTS_S26 / "s26_do_nothing_check.py")
    ssw = _s26b_load("step_stop_watcher_s27", Path(__file__).resolve().parent / "step_stop_watcher.py")
    yp = _s26b_load("y_plug_assess_s27", Path(__file__).resolve().parent / "y_gate" / "y_plug_assess.py")
    head = ("PHASE_CLOT_S26_CONFIG beAccuracyEpsilon=0.01 appliedElasticBounds=elastic,be,beAccuracy "
            "loggedNotApplied=dtWave,dtKV,dtKVTangent\nTime = 0.025988783259775213\n")
    old = head + S27_EEFA_LINE + "\n"
    new = head + S27_EEFA_LINE + S27_E_TAIL + "\n"
    yparams = {"tail_rt_min": 1.0, "tail_q_outside_min": 0.99, "approach_start_s": 0.0}
    readers = (
        ("assess_case.s25_report", lambda t: ac.s25_report(t)),
        ("assess_case.s26_report", lambda t: ac.s26_report(t, {})),
        ("assess_case._RT1_DT", lambda t: ac._RT1_DT.findall(t)),
        ("s26_smoke_compare.parse_log", lambda t: s26sc.parse_log(t)),
        ("s261_smoke_compare.parse_log", lambda t: s261.parse_log(t)),
        ("s262_wideclot_compare.parse_log", lambda t: s262.parse_log(t)),
        ("s26_do_nothing_check.dt_lines", lambda t: dn.dt_lines(t)),
        ("step_stop_watcher.RECORD", lambda t: ssw.RECORD.findall(t)),
        ("y_plug_assess.log_reports", lambda t: yp.log_reports([t], None, yparams)),
    )

    def strip_e(x):
        """A reader's output with the five E keys and the five S37 keys taken out of every key=value row it carries."""
        if isinstance(x, dict):
            return {k: strip_e(v) for k, v in x.items() if k not in S27_E_KEYS and k not in S37_KEYS}
        if isinstance(x, (list, tuple)):
            return type(x)(strip_e(v) for v in x)
        return x
    for name, fn in readers:
        a, b = fn(old), fn(new)
        assert a == strip_e(b), f"{name}: the S27 E keys change what it reads from PHASE_CLOT_DT"
    for s37_tail in S37_TAILS:      # S37: the five keys after E's, numeric, none and mixed
        new37 = head + S27_EEFA_LINE + S27_E_TAIL + s37_tail + "\n"
        for name, fn in readers:
            assert fn(old) == strip_e(fn(new37)), f"{name}: the S37 keys ({s37_tail.split()[0]}...) change what it reads from PHASE_CLOT_DT"
        s37_vals = dict(kv.split("=") for kv in s37_tail.split())
        for name, rows in (("s262_wideclot_compare.parse_log", s262.parse_log(new37)["dt"]), ("s26_do_nothing_check.dt_lines", dn.dt_lines(new37)),
                           ("s261_smoke_compare.parse_log", s261.parse_log(new37)["dt"]), ("s26_smoke_compare._pairs", [s26sc._pairs(S27_EEFA_LINE + S27_E_TAIL + s37_tail)])):
            assert len(rows) == 1 and {k: rows[0].get(k) for k in S37_KEYS} == s37_vals, (name, rows)
    e_tail = dict(kv.split("=") for kv in S27_E_TAIL.split())
    for name, rows in (("s262_wideclot_compare.parse_log", s262.parse_log(new)["dt"]), ("s26_do_nothing_check.dt_lines", dn.dt_lines(new)),
                       ("s261_smoke_compare.parse_log", s261.parse_log(new)["dt"]), ("s26_smoke_compare._pairs", [s26sc._pairs(S27_EEFA_LINE + S27_E_TAIL)])):
        assert len(rows) == 1 and {k: rows[0].get(k) for k in S27_E_KEYS} == e_tail, (name, rows)
    g = _s27_gates()
    row = lambda tail: s262._kv(S27_EEFA_LINE + tail)
    assert g.is_ghost(row(S27_GHOST_TAIL)) is True, "R-E3: a lumen cell with thetaI < RC and ref/theta 1e+300 (the cap) is a ghost"
    assert g.is_ghost(row(S27_THETA0_TAIL)) is False, "R-E3: minBoundRefTheta -1 (theta <= 0) is NOT a ghost"
    assert g.is_ghost(row(S27_E_TAIL)) is False, "R-E1: minBoundCell -1 (writeAlign: no cell) is NOT a ghost"
    print(f"   s27 keys: the five E keys print before S37's five, which print last; {len(readers)} PHASE_CLOT_DT readers read the eefa7263 line the same with E's and S37's ({len(S37_TAILS)} tails) appended, "
          "the key=value readers carry them verbatim; is_ghost: ghost True, theta <= 0 False, no cell False")


def _s27_refuse_section() -> None:
    g = _s27_gates()
    s262 = _s26b_load("s262_wideclot_compare_s27r", ROOT_SCRIPTS_S26 / "s262_wideclot_compare.py")
    assert tuple(g.E_KEYS) == S27_E_KEYS[1:], f"G3 reads {g.E_KEYS}, not {S27_E_KEYS[1:]}"
    for key in g.E_KEYS:
        r = s262._kv(S27_EEFA_LINE + S27_GHOST_TAIL)
        del r[key]
        try:
            g.is_ghost(r)
        except g.Refused as e:
            assert key in str(e) and "predates S27" in str(e), (key, str(e))
        else:
            raise AssertionError(f"is_ghost read a PHASE_CLOT_DT row without {key} (it must refuse: the log predates S27's E keys)")
    print(f"   s27 refuse: each of {', '.join(g.E_KEYS)} missing -> is_ghost REFUSES, naming the key")


def _s37_ctor_refusal_present(src: str) -> None:
    """The solver constructor refuses a skeleton ramp with no positive x0 (S37: x0 = residualChi/2, or residualPhiS/2 where residualChi is not positive; x0 divides the ramp weight): both keys not positive is FatalError, naming both."""
    sq = _squash(src)
    guard = "if (!(residualChi_ > 0) && !(residualPhiS_ > 0)) { FatalErrorInFunction"
    assert sq.count(guard) == 1, "the solver no longer refuses residualChi and residualPhiS both not positive (the S37 ramp's x0 would be 0 and divide the weight)"
    k = sq.find(guard)
    body = sq[k:sq.find("exit(FatalError);", k)]
    assert "residualPhiS is" in body and "residualChi is" in body and "Set residualPhiS > 0" in body, "the S37 ramp refusal no longer names residualPhiS and residualChi"


def _s37_ctor_section(src: str) -> None:
    _s37_ctor_refusal_present(src)
    for what, old, new in (("the refusal planted away", "if (!(residualChi_ > 0) && !(residualPhiS_ > 0))", "if (false)"),
                           ("the refusal weakened to `or`", "if (!(residualChi_ > 0) && !(residualPhiS_ > 0))", "if (!(residualChi_ > 0) || !(residualPhiS_ > 0))")):
        assert src.count(old) == 1, f"the S37 ctor guard text moved: {old!r}"
        try:
            _s37_ctor_refusal_present(src.replace(old, new))
        except AssertionError:
            continue
        raise AssertionError(f"the S37 ctor refusal check still passed with {what}")
    print("   s37ctor: the constructor refuses residualChi and residualPhiS both not positive, naming both; planted away FAILS the check")


def s27_checks(only: str | None = None) -> None:
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    src = S23_SOLVER_C.read_text()
    sections = (("kernel", _s27_kernel_section), ("keys", lambda: _s27_keys_section(src)), ("refuse", _s27_refuse_section), ("s37ctor", lambda: _s37_ctor_section(src)))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S27 section named {only!r}"


def s23_generator_negatives(only: str | None = None) -> None:
    """Each S23 generator refusal, seen to fire for its stated reason on a fresh copy (all of
    them, or the one whose label contains `only`); then the positive side: the key is written
    only when named, the BATCH 72 children have the settings of their parents, and each
    child.env refuses an unset, an empty and a library-less path when SOURCED."""
    import copy
    ran = 0
    with tempfile.TemporaryDirectory(prefix="am2020-s23-neg-") as tmp:
        root = build_case(Path(tmp))
        shutil.rmtree(root / "runs")
        controls_path = root / "constant" / "mainCaseControls.json"
        pristine = controls_path.read_text()
        for label, mutate, expected in S23_REFUSALS:
            if only is not None and only not in label:
                continue
            broken = copy.deepcopy(json.loads(pristine))
            mutate(broken)
            controls_path.write_text(json.dumps(broken, indent=1))
            done = generate_whole(root)        # S33: see s22_generator_negatives
            said = (done.stdout + done.stderr).strip().splitlines()
            last = said[-1] if said else ""
            if done.returncode == 0:
                raise AssertionError(f"the generator ACCEPTED {label}; it must refuse")
            if expected not in last:
                raise AssertionError(f"the generator refused {label} for the WRONG reason: {last}")
            print(f"generator refuses: {label:<64} -> {last[:96]}")
            shutil.rmtree(root / "runs", ignore_errors=True)
            ran += 1
        controls_path.write_text(pristine)
        if only is None:
            # the pristine controls still generate, and a NAMED R_c is written exactly (a refusal
            # that always fires proves nothing: 1.0000001 is accepted, 1.5 is written). fsb_ctl_r3 is
            # used because it has no parent pair: no BATCH 72 child names the key, and a twin that did
            # would be refused by the parent check
            named = json.loads(pristine)
            # fsb_ctl_r3 is pinned to the S22 library (which does not read R_c, so the key is refused there) and has no
            # tau_v_s (refused on the S23 build): the twin carries both here
            _s16(named, "fsb_ctl_r3", volumetric_tear_ratio=1.5, solver_library=None, tau_v_s=0.0015)
            controls_path.write_text(json.dumps(named, indent=1))
            done = generate_whole(root)
            assert done.returncode == 0, f"a named R_c = 1.5 was refused: {(done.stdout + done.stderr)[-300:]}"
            props = lambda cid: (root / "runs" / cid / "constant" / "phaseClotProperties").read_text()
            assert "volumetricTearRatio 1.5;" in props("fsb_ctl_r3")
            assert json.loads((root / "runs" / "fsb_ctl_r3" / "child.json").read_text())["s23"] == {"volumetric_tear_ratio": 1.5}
            shutil.rmtree(root / "runs", ignore_errors=True)
            named = json.loads(pristine)
            _s16(named, "fsb_ctl_r3", volumetric_tear_ratio=1.0000001, solver_library=None, tau_v_s=0.0015)
            controls_path.write_text(json.dumps(named, indent=1))
            done = generate_whole(root)
            assert done.returncode == 0, f"R_c = 1.0000001 (just above the boundary) was refused: {(done.stdout + done.stderr)[-300:]}"
            shutil.rmtree(root / "runs", ignore_errors=True)
            # S25 section 2F, the positive side: a NON-UNIT time_scale is accepted at the scaled floor
            # (tau_v_s 5e-4 physical, exactly on the floor) and every physical time is written at S_t x its
            # physical value: the refusals above could all be a generator that refuses everything.
            named = json.loads(pristine)
            _s16(named, "fsb_ctl_r3", solver_library=None, tau_v_s=5e-4, time_scale=8.33)
            controls_path.write_text(json.dumps(named, indent=1))
            done = generate_whole(root)
            assert done.returncode == 0, f"time_scale 8.33 at the scaled floor was refused: {(done.stdout + done.stderr)[-300:]}"
            _p = (root / "runs" / "fsb_ctl_r3" / "constant" / "phaseClotProperties").read_text()
            for _line in ("timeScale 8.33;", f"networkViscosityTau {8.33 * 5e-4!r};",
                          f"networkReleaseTime {3.3e-4 * 8.33!r};"):
                assert _line in _p, f"{_line!r} not written for time_scale 8.33"
            _j = json.loads((root / "runs" / "fsb_ctl_r3" / "child.json").read_text())
            assert _j["time_scale"] == 8.33 and _j["s16"]["networkReleaseTime"] == 3.3e-4 * 8.33
            assert _j["s19"]["networkViscosityTau"] == 8.33 * 5e-4
            assert s23_solver_would_refuse(_p) != "TS" and s23_solver_would_refuse(_p) != "R4", _p
            shutil.rmtree(root / "runs", ignore_errors=True)
            controls_path.write_text(pristine)
        done = generate_whole(root)
        assert done.returncode == 0, f"the pristine controls were refused: {(done.stdout + done.stderr)[-300:]}"
        # MM_STEADY (series y_mm) is a stock-solver child: it has no phaseClotProperties (no clot solver reads one), so its text is empty here; every other child must have the file
        props = lambda cid: "" if cid in YMM_STOCK_CHILDREN else (root / "runs" / cid / "constant" / "phaseClotProperties").read_text()
        # the key is written for NO child that does not name it (all four BATCH 72 children and every earlier one)
        every = sorted(p.name for p in (root / "runs").iterdir() if (p / "child.json").is_file())
        assert len(every) == KEPT_CHILDREN, (len(every), KEPT_CHILDREN)
        assert not [c for c in every if "volumetricTearRatio" in props(c)], "volumetricTearRatio written for a child that does not name it"
        # S25: every legacy child states S_t = 1.0, writes it, and writes 17 digits (the grid is not a filter: all of them)
        # the legacy children (every child outside the S25 5a series, whose six children (two smoke, the RT-1 pair, BATCH 78's RT-1 pair) state S_t = 25/3 on purpose)
        # (B79_Y_GATE is the 49th child: series s25_ygate, the 5a dictionary at S_t = 25/3 on the Y mesh, so it is outside "legacy" too)
        # (the 6 symmetric-Y children, series s25_ys794 / s25_ys850 / s25_ys794_plug / s25_ys850_plug, are likewise the 5a dictionary at S_t = 25/3 on the f = 2 Y meshes)
        legacy = [c for c in every if json.loads((root / "runs" / c / "child.json").read_text())["series"] not in ("s25_5a", "s25_ygate", "s25_ys794", "s25_ys850", "s25_ys794_plug", "s25_ys850_plug", "s262_wideclot", "y_mm", "y_mca", "y_mcu", "ax_ret")]
        # (the 3 BATCH 87 children, series y_mm: MM_STEADY (stock foamRun, no phaseClotProperties), MM_GATE and MM_LT (the clot solver at the derived time_scale 0.6662239929), 71 + 3 = 74, are outside "legacy" too)
        # (the 8 S26 smoke children, BATCH 84, are the same 5a and Y dictionaries at S_t = 25/3: the count is the list's, never a spelt number,
        # which went stale at "- 14" when they were added and stopped the S26 release's dry run)
        # (the 6 BATCH 86 wide-clot children, series s262_wideclot, are likewise the 5a dictionary at S_t = 25/3 on the f = 1 YS794 mesh; they sort between "S26_..." and "Y80_..." ('W' < 'Y'). S28's 2 restart probes
        # W_RS_281 is the same series and sorts after W_GATE_35 ('R' > 'G'); W_281_SOFT sorts after W_281 ('_' > end of string). W_35 and W_RS_35 were removed 2026-10-21. BATCH 85's 7 S261_* children,
        # series s261_smoke, were retired from this list with the controls, release cc301b39)
        non_legacy = ["AX_STEADY", "A_FT0", "A_FT0_G", "B78_RT_5a_A", "B78_RT_5a_B", "B79_Y_GATE", "B_FREE", "B_FREE_3373", "B_TV2", "CTRL36", "CTRL37", "CTRL37_G", "FD_6", "FD_7", "FD_8", "FD_W", "MCA_GATE", "MCA_NT", "MCA_RS_A", "MCA_RS_B", "MCA_S29", "MCA_STEADY", "MCA_TT_S29_R18", "MCA_TT_S36_R155", "MCA_TT_S36_R18", "MCU_GATE", "MCU_S29", "MCU_STEADY", "MM_GATE", "MM_LT", "MM_STEADY", "RT_5a_A", "RT_5a_B", "S25_5a_tan", "S25_5a_tan_half",
                      "S26_5a_B", "S26_5a_C", "S26_DN_B79", "S26_RT_5a_A", "S26_RT_5a_B", "S26_RT_5a_INJ", "S26_Y81_FULL", "S26_Y81_HALF",
                      "S37_2", "S37_6", "S37_7", "S37_8", "S37_FREE", "S37_FREE_3373", "START_B", "START_S37",      # S37 run 1 (BATCH 95), series y_mca (A_FT0, A_FT0_G, B_TV2, CTRL36, CTRL37, CTRL37_G above: the late-slide probe, BATCH 96)
                      "W_281", "W_281_SOFT", "W_DRY_281", "W_DRY_35", "W_GATE_281", "W_GATE_35", "W_RS_281",
                      "Y80_RT86_B", "Y80_RT_A", "Y80_RT_B", "Y80_YS794_FLOW", "Y80_YS850_FLOW", "Y81_YS794_PLUG", "Y81_YS850_PLUG"]
        assert len(legacy) == KEPT_CHILDREN - len(non_legacy), (len(legacy), KEPT_CHILDREN, len(non_legacy))
        assert all("\ntimeScale 1.0;\n" in props(c) for c in legacy), "a child's dictionary lacks timeScale 1.0"
        assert all(json.loads((root / "runs" / c / "child.json").read_text())["time_scale"] == 1.0 for c in legacy)
        assert [c for c in every if c not in legacy] == non_legacy
        assert all("\ntimeScale 8.333333333333334;\n" in props(c) for c in non_legacy if c not in YMM_CHILDREN + YMCA_CHILDREN + YMCU_CHILDREN + S32_PROBES + ["MCA_NT"] + list(S34TT_CHILDREN) + list(FD_CHILDREN) + list(S37_CHILDREN) + list(PROBE96_CHILDREN) + [AX_CHILD])      # S33: MCA_NT (the second clot child of y_mca), the three flat-fork children (BATCH 91) and the four fixed-dt children (BATCH 92) are the same 0.6662239929 dictionary as MCA_S29
        assert all("\ntimeScale 0.6662239929172198;\n" in props(c) for c in ("MM_GATE", "MM_LT", "MCA_GATE", "MCA_S29", "MCA_NT", "MCU_GATE", "MCU_S29") + tuple(S32_PROBES) + S34TT_CHILDREN + FD_CHILDREN + S37_CHILDREN + PROBE96_CHILDREN) and not any((root / "runs" / c / "constant" / "phaseClotProperties").exists() for c in YMM_STOCK_CHILDREN), "the y_mm / y_mca children's time_scale / the steady children's missing dictionary"
        # THE SYMMETRIC Y (design 2026-10-14-case-symmetric-y-plug.md rev. 2.1; case-engineer 27 and 27b): the schedule and the shared dictionaries, read off the generated files
        _ys = lambda cid, f: (root / "runs" / cid / f).read_text()
        _top = lambda cid: re.sub(r"(?s)functions.*", "", _ys(cid, "system/controlDict"))
        for _g in ("Y80_YS794_FLOW", "Y80_YS850_FLOW"):                       # the flow gates: runTime tau1, 18 tau1 + 2e-5 s
            for _pat in (r"(?m)^writeControl\s+runTime;", r"(?m)^writeInterval\s+0\.00050976;", r"(?m)^endTime\s+0\.00919568;", r"(?m)^purgeWrite\s+0;"):
                assert re.search(_pat, _top(_g)), (_g, _pat)
        # the plug child: 100 ms + 5e-5 s (design rev. 2.2 A2; was 185 ms), NOT a multiple of the 1 ms write interval (CE ruling, DECISIONS 2026-10-14): the 100th write cannot tie with the stop
        for _g in ("Y81_YS794_PLUG", "Y81_YS850_PLUG"):
            for _pat in (r"(?m)^writeControl\s+runTime;", r"(?m)^writeInterval\s+0\.001;", r"(?m)^endTime\s+0\.10005;", r"(?m)^purgeWrite\s+0;"):
                assert re.search(_pat, _top(_g)), (_g, _pat)
        # the YS850 plug is the YS794 plug's dictionaries on the other mesh (BATCH 81, case-engineer 28): the same controlDict, fvSchemes, fvSolution, phaseClotProperties, physicalProperties and momentumTransport
        for _f in ("constant/phaseClotProperties", "constant/physicalProperties", "constant/momentumTransport", "system/controlDict", "system/fvSchemes", "system/fvSolution"):
            assert (root / "runs" / "Y81_YS794_PLUG" / _f).read_bytes() == (root / "runs" / "Y81_YS850_PLUG" / _f).read_bytes(), ("YS850 plug", _f)
        # RT_B and the plug child share every file byte for byte except the controlDict, and the controlDict differs in endTime, the wallBudget stopTime and the stopAfterStep object ONLY
        for _f in ("constant/phaseClotProperties", "constant/physicalProperties", "constant/momentumTransport", "system/fvSchemes", "system/fvSolution", "system/blockMeshDict"):
            assert (root / "runs" / "Y81_YS794_PLUG" / _f).read_bytes() == (root / "runs" / "Y80_RT_B" / _f).read_bytes(), _f
        _y81, _rtb = _ys("Y81_YS794_PLUG", "system/controlDict"), _ys("Y80_RT_B", "system/controlDict")
        _blk = re.findall(r"\n    stopAfterStep\n    \{[^}]*\}", _rtb)
        assert len(_blk) == 1 and "type            stopAtFile;" in _blk[0] and "action          writeNow;" in _blk[0], _blk
        _back = _rtb.replace(_blk[0], "")
        for _was, _is in (("endTime 0.003;", "endTime 0.10005;"), ("stopTime        1800;", "stopTime        36000;")):
            assert _back.count(_was) == 1, _was
            _back = _back.replace(_was, _is)
        assert _back == _y81, "RT_B's controlDict differs from the plug child's by more than endTime, the wallBudget stopTime and the stopAfterStep object"
        # RT_A writes every step (timeStep 1, purgeWrite 10) and stops after step 105 through the same object
        for _pat in (r"(?m)^writeControl\s+timeStep;", r"(?m)^writeInterval\s+1;", r"(?m)^purgeWrite\s+10;", r"stopAfterStep"):
            assert re.search(_pat, _ys("Y80_RT_A", "system/controlDict")), ("Y80_RT_A", _pat)
        # Y80_RT86_B (BATCH 82, case-engineer 33) is Y80_RT_B with ONE number moved, the leg-1 stop: EVERY file of the generated child is byte-identical to Y80_RT_B's except child.json, whose
        # only differences are child_id and stop_after_step.leg1 (86 for 100); the file lists are equal, so no file appears or disappears with the stop
        _rb, _r86 = root / "runs" / "Y80_RT_B", root / "runs" / "Y80_RT86_B"
        _fb = sorted(str(p_.relative_to(_rb)) for p_ in _rb.rglob("*") if p_.is_file())
        assert _fb == sorted(str(p_.relative_to(_r86)) for p_ in _r86.rglob("*") if p_.is_file()) and len(_fb) > 10, "Y80_RT86_B and Y80_RT_B do not hold the same files"
        assert [f for f in _fb if (_rb / f).read_bytes() != (_r86 / f).read_bytes()] == ["child.json"], "Y80_RT86_B differs from Y80_RT_B in more than child.json"
        _jb, _j86 = json.loads(_ys("Y80_RT_B", "child.json")), json.loads(_ys("Y80_RT86_B", "child.json"))
        assert sorted(k_ for k_ in set(_jb) | set(_j86) if _jb.get(k_) != _j86.get(k_)) == ["child_id", "stop_after_step"], "Y80_RT86_B's child.json differs from Y80_RT_B's in more than child_id and the stop"
        assert _jb["stop_after_step"] == {"leg1": 100, "leg2": 105} and _j86["stop_after_step"] == {"leg1": 86, "leg2": 105}, (_jb["stop_after_step"], _j86["stop_after_step"])
        for _c in ("Y80_YS794_FLOW", "Y80_YS850_FLOW", "Y80_RT_A", "Y80_RT_B", "Y80_RT86_B", "Y81_YS794_PLUG", "Y81_YS850_PLUG"):
            assert not (root / "runs" / _c / "child.env").exists() and "solver_library" not in json.loads(_ys(_c, "child.json")), _c
            assert re.findall(r"(?m)^\s*nNonOrthogonalCorrectors\s+(\S+);", _ys(_c, "system/fvSolution")) == ["2"], _c
        # BATCH 79 (design 2026-10-14-case-y-bifurcation-gate.md rev. 2.2): the Y child writes at runTime tau1 and stops at 18 tau1 + 2e-5 s, with 2 non-orthogonal correctors,
        # no child.env and no solver_library; the dictionary is S25_5a_tan's (the clot children inherit it)
        _y = root / "runs" / "B79_Y_GATE"
        _cd = (_y / "system" / "controlDict").read_text()
        for _pat in (r"(?m)^writeControl\s+runTime;", r"(?m)^writeInterval\s+0\.00050976;", r"(?m)^endTime\s+0\.009196;", r"(?m)^purgeWrite\s+0;"):
            assert re.search(_pat, _cd), ("B79_Y_GATE controlDict", _pat)
        assert "timeStep" not in re.sub(r"(?s)functions.*", "", _cd), "B79_Y_GATE writes by timeStep outside its function objects"
        assert re.findall(r"(?m)^\s*nNonOrthogonalCorrectors\s+(\S+);", (_y / "system" / "fvSolution").read_text()) == ["2"]
        assert not (_y / "child.env").exists() and "solver_library" not in json.loads((_y / "child.json").read_text())
        assert "write_every_n_steps" not in json.loads((_y / "child.json").read_text())
        # B76-RT (case-engineer 09d): the RT-1 children carry their parents' phaseClotProperties exactly (only the run controls differ), A = B, no library pin
        assert props("RT_P73_A") == props("RT_P73_B") == props("P73_G4_r3_40"), "an RT_P73 child's phaseClotProperties drifted from its parent"
        assert props("RT_5a_A") == props("RT_5a_B") == props("S25_5a_tan"), "an RT_5a child's phaseClotProperties drifted from its parent"
        # BATCH 78 (S25.1, case-engineer 06): the RT_5a pair is RT_5a_A / RT_5a_B's dictionary under new ids; the OFF/CTL children are P73_G4_r3_40's dictionary exactly (end time and write
        # interval are controlDict keys, not phaseClotProperties); only B78_OFF_A carries the baseline pin, so the library is the ONLY difference between the OFF arms' children
        assert props("B78_RT_5a_A") == props("B78_RT_5a_B") == props("RT_5a_A"), "a BATCH 78 RT_5a child's phaseClotProperties drifted from its parent"
        assert props("B78_OFF_A") == props("B78_OFF_B") == props("B78_CTL_1") == props("B78_CTL_2") == props("P73_G4_r3_40"), "a BATCH 78 OFF/CTL child's phaseClotProperties drifted from P73_G4_r3_40"
        assert json.loads((root / "runs" / "B78_OFF_A" / "child.json").read_text())["solver_library"] == "baseline"
        for _f in ("system/controlDict", "system/fvSolution", "system/fvSchemes", "constant/physicalProperties", "constant/momentumTransport"):
            assert (root / "runs" / "B78_OFF_A" / _f).read_bytes() == (root / "runs" / "B78_OFF_B" / _f).read_bytes(), _f
            assert (root / "runs" / "B78_CTL_1" / _f).read_bytes() == (root / "runs" / "B78_CTL_2" / _f).read_bytes(), _f
        assert (root / "runs" / "B78_CTL_1" / "child.json").read_text().replace("B78_CTL_1", "B78_CTL_2") == (root / "runs" / "B78_CTL_2" / "child.json").read_text()
        for c in ("RT_P73_A", "RT_P73_B", "RT_5a_A", "RT_5a_B", "B78_RT_5a_A", "B78_RT_5a_B", "B79_Y_GATE"):
            assert not (root / "runs" / c / "child.env").exists() and "solver_library" not in json.loads((root / "runs" / c / "child.json").read_text()), c
        assert all(re.search(r"(?m)^writePrecision\s+17;", (root / "runs" / c / "system" / "controlDict").read_text())
                   for c in every), "a controlDict is not at writePrecision 17"
        # rev. 4.1: the only child.json with an "s23" block is the labelled twin, and it carries the marker only
        assert [c for c in every if "s23" in json.loads((root / "runs" / c / "child.json").read_text())] == ["S23v_G4_nor3"]
        assert json.loads((root / "runs" / "S23v_G4_nor3" / "child.json").read_text())["s23"] == {"sensitivity_limit": "tanDelta0"}
        # (1) and (1') are the same dictionary
        assert props("S23v_G4_r3") == props("S23v_G4_r3_S22") == props("fsf_G4_kxu_r3_40")
        # the twin is its (pinned) parent's dictionary plus the marker, written exactly as the solver reads it
        assert props("S23v_G4_nor3") == props("fsf_G4_kxu_nor3_40").rstrip("\n") + "\n\nsensitivityLimit tanDelta0;\n"
        assert props("S23v_G40") == props("fsf_G40_klo_v250")
        # BATCH 73: the production pair has its parents' dictionaries, and no S23 block, no marker, no library pin
        assert props("P73_G4_r3_40") == props("S23v_G4_r3") and props("P73_G40_40") == props("S23v_G40")
        # BATCH 74: the diagnostic child has its parent's dictionary exactly (the passive field is the build's), no library pin, no S23 block
        assert props("D74_refI") == props("S23v_G4_r3")
        # BATCH 75: the re-run child has the same parent's dictionary, no library pin, no S23 block
        assert props("D75_refI") == props("S23v_G4_r3")
        for c in ("P73_G4_r3_40", "P73_G40_40", "D74_refI", "D75_refI", "B76_OFF_B", "B78_OFF_B", "B78_CTL_1", "B78_CTL_2"):
            assert not (root / "runs" / c / "child.env").exists(), c
            assert "solver_library" not in json.loads((root / "runs" / c / "child.json").read_text()), c
        # B76-OFF (S25 section 7): both arms have P73_G4_r3_40's dictionary exactly (timeScale 1.0 included: the baseline source ignores it) and
        # differ in the binary alone; A (and only A) carries the baseline pin, so the library is the ONLY difference between the arms' children
        assert props("B76_OFF_A") == props("B76_OFF_B") == props("P73_G4_r3_40")
        assert json.loads((root / "runs" / "B76_OFF_A" / "child.json").read_text())["solver_library"] == "baseline"
        for _f in ("system/controlDict", "system/fvSolution", "system/fvSchemes", "constant/physicalProperties", "constant/momentumTransport"):
            assert (root / "runs" / "B76_OFF_A" / _f).read_bytes() == (root / "runs" / "B76_OFF_B" / _f).read_bytes(), _f
        # the marker is written for ONE child of the 30 (the whitelist), as a word, with nothing else near it
        assert [c for c in every if "sensitivityLimit" in props(c)] == ["S23v_G4_nor3"]
        assert len(re.findall(r"(?m)^\s*sensitivityLimit\s+tanDelta0;\s*$", props("S23v_G4_nor3"))) == 1
        # child.env: the 2 earlier library children, the 13 pinned ones (item 5), nothing else. BATCH 85's two S26 controls (S261_S3, S261_S3_DRY: the release-126d7e91 library) were RETIRED with
        # the batch (release cc301b39): no child names the s26 library now, and none of the six BATCH 86 W children carries a child.env or a solver_library (asserted below).
        pinned = sorted(S23_PINNED_S22)
        s26_controls = []
        s36_arms = ["B_FREE", "B_FREE_3373", "CTRL36", "START_B"]      # S37 run 1 (BATCH 95): the shipped arms, on the s36 library (release ee3551ab); their S37 partners carry no pin; CTRL36 (BATCH 96 launch 4) is the probe's attribution control on the same library
        assert sorted(c for c in every if (root / "runs" / c / "child.env").exists()) == sorted(["S22v_G40_A0", "S23v_G4_r3_S22", "B76_OFF_A", "B78_OFF_A"] + pinned + s26_controls + s36_arms)
        assert [c for c in every if json.loads((root / "runs" / c / "child.json").read_text()).get("solver_library") == "s36"] == s36_arms
        assert len({(root / "runs" / c / "child.env").read_bytes() for c in s36_arms}) == 1, "the s36 children's child.env differ (CTRL36 is sourced exactly as BATCH 95's _B arms)"      # BATCH 96: CTRL36 shares the library, so the sourcing test below (B_FREE's file) is its own
        for c in S262_CHILDREN + S262_SOFT:          # REDIRECTED from the S26 controls: the BATCH 86 children run this package's own build, so none carries a library pin or a child.env
            assert not (root / "runs" / c / "child.env").exists() and "solver_library" not in json.loads((root / "runs" / c / "child.json").read_text()), c
        assert [c for c in every if json.loads((root / "runs" / c / "child.json").read_text()).get("solver_library") == "s26"] == s26_controls == []
        for c in ["S23v_G4_r3_S22"] + pinned:
            assert json.loads((root / "runs" / c / "child.json").read_text())["solver_library"] == "s22", c
        assert [c for c in every if json.loads((root / "runs" / c / "child.json").read_text()).get("solver_library") == "s22"] == sorted(["S23v_G4_r3_S22"] + pinned)
        # nOuterCorrectors is 1 on the four arms (the end-of-step partition rule of the log; section 13.6 hand-off)
        for c in ("S23v_G4_r3", "S23v_G4_r3_S22", "S23v_G4_nor3", "S23v_G40", "P73_G4_r3_40", "P73_G40_40", "D74_refI", "D75_refI"):
            fvs = (root / "runs" / c / "system" / "fvSolution").read_text()
            assert re.findall(r"(?m)^\s*nOuterCorrectors\s+(\S+);", fvs) == ["1"], (c, re.findall(r"nOuterCorrectors\s+\S+;", fvs))
        # the solver's own R1-R4 + marker/kelvinVoigt predicate (mirrored from its source text, below), applied to
        # every generated dictionary: a child on the S23 build is accepted, a pinned child is exactly the kind the
        # build would refuse (so the pin is necessary), and no child is both on the build and refused
        for c in [x for x in every if x not in YMM_STOCK_CHILDREN]:      # MM_STEADY / MCA_STEADY are the stock solver's: it reads no phaseClotProperties, so the clot solver's predicate has nothing to apply to
            lib = json.loads((root / "runs" / c / "child.json").read_text()).get("solver_library")
            why = s23_solver_would_refuse(props(c))
            if lib in (None, "baseline", "s36"):   # s36 (release ee3551ab) reads the same dictionary as its S37 partner; the baseline IS the S23 build (release-e2a57db1): its dictionary is accepted by the S23 predicate
                assert why is None, (c, why)
            elif c in pinned:
                assert why in ("R2", "R3"), (c, why)
        assert {c: s23_solver_would_refuse(props(c)) for c in pinned}.get("fsb_ctl_r3") == "R3"
        assert sum(s23_solver_would_refuse(props(c)) == "R2" for c in pinned) == 12
        s23_solver_mirror_checks()
        # production write settings on all four (5 ms full writes, 0.2 ms frames)
        ends = {"S23v_G4_r3": 0.04, "S23v_G4_r3_S22": 0.03, "S23v_G4_nor3": 0.04, "S23v_G40": 0.025, "D74_refI": 0.04, "D75_refI": 0.04, "B76_OFF_A": 0.03, "B76_OFF_B": 0.03}
        for cid, end in ends.items():
            j = json.loads((root / "runs" / cid / "child.json").read_text())
            cd = (root / "runs" / cid / "system" / "controlDict").read_text()
            assert f"endTime         {end};" in cd or re.search(rf"endTime\s+{end};", cd), (cid, "endTime")
            assert re.search(r"writeInterval\s+0\.005;", cd), (cid, "writeInterval")
        # BATCH 78: 18 ms with full writes at 6 ms (18 is not a whole number of 5 ms), and the 84-step control with its one full write at 0.4 ms
        for cid, (end, wi) in {"B78_OFF_A": (0.018, 0.006), "B78_OFF_B": (0.018, 0.006), "B78_CTL_1": (0.0004, 0.0004), "B78_CTL_2": (0.0004, 0.0004)}.items():
            cd = (root / "runs" / cid / "system" / "controlDict").read_text()
            assert re.search(rf"(?m)^endTime\s+{end};", cd) and re.search(rf"(?m)^writeInterval\s+{wi};", cd), (cid, "B78 endTime / writeInterval")
            assert re.search(r"(?m)^writeControl\s+adjustableRunTime;", cd), (cid, "B78 writeControl")
        # child.env, SOURCED the way Allrun does (bash, `.`), each refusal seen to fire
        envs = {"s22": (root / "runs" / "S23v_G4_r3_S22" / "child.env", "PHASE_CLOT_S22_LIBBIN", "PHASE_CLOT_P2PRIME_LIBBIN"),
                "p2prime": (root / "runs" / "S22v_G40_A0" / "child.env", "PHASE_CLOT_P2PRIME_LIBBIN", "PHASE_CLOT_S22_LIBBIN"),
                "baseline": (root / "runs" / "B76_OFF_A" / "child.env", "PHASE_CLOT_BASELINE_LIBBIN", "PHASE_CLOT_S22_LIBBIN"),
                "s36": (root / "runs" / "B_FREE" / "child.env", "PHASE_CLOT_S36_LIBBIN", "PHASE_CLOT_BASELINE_LIBBIN")}
        good = Path(tmp) / "libbin_good"
        good.mkdir()
        (good / "libphaseClotAxisymmetricFluid.so").write_bytes(b"x")
        bare = Path(tmp) / "libbin_empty"
        bare.mkdir()

        def source(envfile, setting, ld="/opt/foam/lib"):
            cmd = f'unset PHASE_CLOT_S22_LIBBIN PHASE_CLOT_P2PRIME_LIBBIN PHASE_CLOT_BASELINE_LIBBIN PHASE_CLOT_S36_LIBBIN; {setting} LD_LIBRARY_PATH={ld}; ' \
                  f'. {envfile}; rc=$?; echo "rc=$rc"; echo "LD=$LD_LIBRARY_PATH"'
            r = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
            out = dict(l.split("=", 1) for l in r.stdout.splitlines() if "=" in l)
            return int(out["rc"]), out.get("LD", ""), r.stderr
        for name, (envfile, var, other) in envs.items():
            rc, ld, err = source(envfile, "")
            assert rc == 97 and ld == "/opt/foam/lib" and var in err, (name, "unset", rc, ld, err)
            rc, ld, err = source(envfile, f"export {var}='';")
            assert rc == 97 and ld == "/opt/foam/lib", (name, "empty", rc, ld)
            rc, ld, err = source(envfile, f"export {other}='{good}';")
            assert rc == 97 and ld == "/opt/foam/lib", (name, "the OTHER library's variable must not satisfy it", rc, ld)
            if name in ("s22", "baseline", "s36"):
                rc, ld, err = source(envfile, f"export {var}='{Path(tmp) / 'nonexistent'}';")
                assert rc == 98 and ld == "/opt/foam/lib", (name, "nonexistent dir", rc, ld)
                rc, ld, err = source(envfile, f"export {var}='{bare}';")
                assert rc == 98 and ld == "/opt/foam/lib", (name, "dir without the library", rc, ld)
            rc, ld, err = source(envfile, f"export {var}='{good}';")
            assert rc == 0 and ld == f"{good}:/opt/foam/lib", (name, "valid", rc, ld)
            print(f"child.env ({name}): unset -> 97, empty -> 97, the other library's variable -> 97"
                  + (", missing dir -> 98, library-less dir -> 98" if name in ("s22", "baseline", "s36") else "") + ", valid -> 0 with LD_LIBRARY_PATH prefixed")
        shutil.rmtree(root / "runs", ignore_errors=True)
    assert ran > 0, f"no S23 negative matches {only!r}"
    print(f"   {ran} S23 generator negatives refused; the key is written only when named; "
          f"the BATCH 72 children carry the production write settings; "
          f"the marker is written for S23v_G4_nor3 only; 13 children pinned to s22; nOuterCorrectors 1 on the four arms")



# ---- AX_RET, RELEASE 1: the round vessel's geometry gate (design research/designs/2026-11-19-case-ax-retention.md rev. 3 section 10 pieces 0 and 9; case-engineer reports 11-15) ----
# Run alone: python3 -B -c "import dry_run; dry_run.ax_checks('<section>')"      (sections: units, mesh, gen, cap, expect, batch, runner, scoring)
#            python3 -B -c "import dry_run; dry_run.ax_negative('<name>')"       (ONE generator negative of the gen or cap section: its names are the keys of _ax_negatives())
#            python3 -B -c "import dry_run; dry_run.ax_solver_gate_checks('<fixture>')"   (ONE fixture of the three-site solver gate; no name = all)
#   units    scripts/ax_units.py exit 0 (the design's round-area table reproduced, its derive and drive negatives refused); the same file with check_design made blind exits non-zero ("cannot fail").
#   mesh     scripts/check_ax_mesh.py exit 0, and each of its nine negatives run ALONE (--negative NAME exits 0 iff the validator FAILS that mesh for the stated check); the validator with its wedge-plane tolerance
#            (PLANE_TOL_M) or its n_x bound (AX_NX_MAX) opened to 1.0 no longer fails n1_y_only / n7a_rotated_1e6 (the instrument can fail).
#   gen      the series and child refusals of create_cases.py (roles, keys, floors, pins, units, output block) and the seven written-field read-back negatives, each its own generation, matched on the stated reason.
#   cap      the output caps, the dispatch (an ax child is never sent to y_wide_child_refusal) in the release-2 state (AX_ROLES_ADMITTED widened in a scratch generator), and the steady child's price form.
#   expect   AX_STEADY carries section 11 of the design VERBATIM (every non-blank line from the line after "### 11.1" to the line before "## 12."), the failing-run and source keys; each plant is refused.
#   batch    BATCH 93 (AX_STEADY, cold, 1-core): its launch filter generates, the exact argv, the selector's own self-test (its 15 BATCH 93 refusals, each named).
#   runner   Allrun's ax branches read as TEXT (taper after blockMesh and before checkMesh, the gate after checkMesh, each keyed on constant/axGate.json and each a setup failure on exit; the steady
#            detection; the initialiser refusal) with six planted defects; scripts/check_runner_staging.py (and its self-test) exit 0.
#   scoring  scripts/check_ax_scoring.py exit 0 (35 scenarios) and eight scorer mutants of assess_case.py, each in a scratch copy, each KILLED by a clean `FAIL <scenario>` line.
AX_SCRIPTS = Path(__file__).resolve().parent
# create_cases.y_wide_launch_refusal now holds the cap test TWICE (the Y loop and, after report 12, the ax loop): a patch anchor of the bare `if total > o["batch_cap_gib"] * GIB:` matches both. The Y loop's
# four lines above it are unique, so the s262 soft, s33 nt and s33 cap sections (which switch the Y cap off, or count the whole series, in a patched copy) anchor on them.
Y_LAUNCH_CAP_HEAD = ('        o = series["y_gate"]["wide"]["output"]\n        cells = series["y_gate"]["mesh"]["counts"]["nCells"]\n'
                     '        ids = [c["child_id"] for c in selected if c["series"] == name]\n        total = sum(prices[i] for i in ids)\n')
Y_LAUNCH_CAP_TEST = '        if total > o["batch_cap_gib"] * GIB:'
AX_DESIGN = "research/designs/2026-11-19-case-ax-retention.md"
AX_CHILD = "AX_STEADY"
AX_WIDEN = ('AX_ROLES_ADMITTED = ("steady",)', 'AX_ROLES_ADMITTED = ("steady", "gate", "seed", "rest", "lt")')   # release 2's state, applied to a SCRATCH generator only
AX_FAILING_DISPATCH = ('    ax_child_refusal(child, series)\n    ax_schedule_refusal(child, view)\n    return y_wide_price(child, view, cells)["bytes"]',
                       '    y_wide_child_refusal(child, view)\n    return y_wide_price(child, view, cells)["bytes"]')
AX_CLOT_FORM_PRICE = ('        b = y_mm_steady_price(child, view, cells)["bytes"]\n',
                      '        b = child["steady"]["iteration_cap"] * (view["y_gate"]["wide"]["output"]["log_bytes_per_step"] + view["y_gate"]["wide"]["output"]["fo_dat_bytes_per_step"])\n')


def _ax_negatives() -> dict:
    """name -> spec of every generator negative: sec (gen | cap), mut (a controls mutation), widen (release-2 state), patch (old, new in the scratch generator), argv (the generator's filter), expect (a substring
    of the refusal), forbid (a substring it must NOT carry), field (file, damage: the written file is damaged and the generator's own read-back called), why."""
    def clot(cid, role="lt", **kw):
        c = {"series": "ax_ret", "child_id": cid, "ax_role": role, "G0_phys_pa": 29300.0, "network_damage_onset_stretch": 1.5, "network_critical_stretch": 1.8,
             "wall_budget_h": 6.0, "end_time_s": 0.0581, "price_basis": {"steps_upper": 2800, "clock_stop_sets": 2},
             "write_schedule": {"movie": [[0.0, 0.058, 0.00145]], "be": [[0.0, 0.058, 0.0029]]},
             "role": "negative fixture", "expectation": "x", "_what_a_failing_run_looks_like": "x"}
        c.update(kw)
        return c

    def add_children(*kids):
        def f(d):
            d["children"].extend(kids)
            d["series"]["ax_ret"]["children"] += len(kids)
        return f

    def ser(path, value):
        def f(d):
            o = d["series"]["ax_ret"]
            keys = path.split(".")
            for k in keys[:-1]:
                o = o[k]
            o[keys[-1]] = value
        return f

    def steady(key, value):
        return lambda d: next(c for c in d["children"] if c["child_id"] == AX_CHILD).__setitem__(key, value)

    def steady_sub(key, sub, value):
        return lambda d: next(c for c in d["children"] if c["child_id"] == AX_CHILD)[key].__setitem__(sub, value)

    def dropkey(key):
        return lambda d: next(c for c in d["children"] if c["child_id"] == AX_CHILD).pop(key)

    def chain(*fs):
        def f(d):
            for g in fs:
                g(d)
        return f

    def y_child(key, value):
        return lambda d: next(c for c in d["children"] if c["child_id"] == "MCA_S29").__setitem__(key, value)
    N = {}
    for r in ("lt", "gate", "seed", "rest"):
        N[f"n_role_{r}_refused"] = dict(sec="gen", mut=add_children(clot("AX_" + r.upper(), r)), expect="is not admitted", why=f"ax_role {r!r} is not in AX_ROLES_ADMITTED = ('steady',) (piece 0)")
    N["n_role_unknown"] = dict(sec="gen", mut=add_children(clot("AX_FOO", "foo")), expect="must be one of", why="an ax_role outside the five")
    N["n_role_missing"] = dict(sec="gen", mut=dropkey("ax_role"), expect="must be one of", why="a child of the ax series without ax_role is refused by the role gate, never routed to y_wide_child_refusal")
    N["n_child_cap_inert"] = dict(sec="cap", mut=steady("child_cap_gib", 1.0), expect="child_cap_gib is not a child key", why="an ax child carrying child_cap_gib (read by nothing) is refused as inert")
    N["n_steady_stray_key"] = dict(sec="gen", mut=steady("clot_override", {}), expect="stray ['clot_override']", why="a stock solver reads no clot key")
    N["n_steady_block_cap"] = dict(sec="gen", mut=steady_sub("steady", "iteration_cap", 50), expect="iteration_cap", why="the Y steady child's block value rules (steady_block_refusal), moved")
    N["n_ax_role_in_y_child"] = dict(sec="gen", mut=y_child("ax_role", "steady"), expect="ax_role is read only by the series", why="ax_role in a Y child would be silently inert")
    N["n_two_steady"] = dict(sec="gen", mut=add_children({"series": "ax_ret", "child_id": "AX_STEADY2", "ax_role": "steady"}), expect="steady children; the series holds one", why="one steady child per series")
    N["n_floor_gap"] = dict(sec="gen", mut=ser("ax_gate.d1_over_D0", 0.25), expect="resolution floor", why="R1 0.25 R0 = 7.3 um = 2.43 epsilonC < 3 epsilonC")
    N["n_floor_nx_pin"] = dict(sec="gen", mut=ser("ax_gate.nx", 800), expect="the design pins", why="a blocking other than 853 x 50")
    N["n_unread_ax_gate_key"] = dict(sec="gen", mut=ser("ax_gate.mystery", 1.0), expect="unread", why="no silently inert key")
    N["n_planar_drive_keys"] = dict(sec="gen", mut=chain(ser("ax.drive.dP_dom_phys_pa", 106.0), ser("ax.drive.dynamic_head_phys_pa", 75.0)), expect="ax.drive holds", why="the planar 106 Pa and 75 Pa are refused")
    N["n_planar_depth"] = dict(sec="gen", mut=ser("ax.units.depth_sim_m", 1e-6), expect="ax.units holds", why="a depth is a planar number")
    N["n_series_rho"] = dict(sec="gen", mut=chain(ser("rho_kg_m3", 1050.0), ser("nu_m2_s", 2.0754521963824288e-09), ser("nu_pore_m2_s", 2.0754521963824288e-09)), expect="second copy", why="a series-level plasma key would be a second copy of ax_units' numbers")
    N["n_rho_1000_pin"] = dict(sec="gen", mut=ser("ax.units.rho_sim_kg_m3", 1000.0), expect="derives to", why="rho_sim 1000 moves a pinned number (nu_pore / R_fan)")
    N["n_vbar_pin"] = dict(sec="gen", mut=ser("ax.units.v_bar_sim_m_s", 0.01), expect="derives to", why="v_bar_sim 1.0e-2 moves a pinned number")
    N["n_pore_viscosity_pin"] = dict(sec="gen", mut=ser("ax.material_phys.mu_pore_phys_pa_s", 0.00384), expect="derives to", why="whole-blood pore viscosity (S33 F4)")
    N["n_material_g0_pin"] = dict(sec="gen", mut=ser("ax.material_phys.G0_phys_pa", 25200.0), expect="derives to", why="a 29.3 kPa series that carries 25.2")
    N["n_output_extra_key"] = dict(sec="cap", mut=ser("output.full_bytes_bound_ratio", 1.4), expect="output holds", why="an extra output key is silently inert")
    N["n_output_ref_cells"] = dict(sec="cap", mut=ser("output.ref_cells", 140250), expect="ref_cells", why="the sizes are stated for this mesh")
    N["n_ax_gate_in_y_series"] = dict(sec="gen", mut=lambda d: d["series"]["y_mca"].__setitem__("ax_gate", {}), expect="read only for the series ax_ret", why="ax_gate elsewhere is silently inert")
    N["n_cap_child_series"] = dict(sec="cap", mut=ser("output.child_cap_gib", 4.0), expect="exceed the CE's 3.0", why="the series' per-child cap above 3.0 GiB")
    # the release-2 state (AX_ROLES_ADMITTED widened in the scratch generator): the dispatch for a clot child
    N["n_wide_cap_child"] = dict(sec="cap", widen=True, mut=add_children(clot("AX_DENSE", "lt", write_interval_s=0.001)), expect="per-child cap", why="a dense write schedule (58 full writes, 3.2 GiB) over the series' 1.5 GiB per-child cap")
    N["n_wide_cap_launch"] = dict(sec="cap", widen=True, argv=["ax_ret"], mut=add_children(*[clot(f"AX_L{i}", "lt") for i in range(10)]), expect="batch cap", why="ten ladder children named together over the 8 GiB launch cap")
    N["n_wide_dispatch_ok"] = dict(sec="cap", widen=True, argv=["ax_ret"], mut=add_children(clot("AX_A29", "lt")), expect="has no builder in this release", forbid="inlet_pressure_m2_s2",
                                   why="AX_A29 through the loops is NOT refused for a missing inlet_pressure_m2_s2 (the dispatch avoids y_wide_child_refusal): it reaches the build loop, which has no clot builder")
    N["n_wide_dispatch_failing_form"] = dict(sec="cap", widen=True, patch=AX_FAILING_DISPATCH, mut=add_children(clot("AX_A29", "lt")), expect="inlet_pressure_m2_s2",
                                             why="the failing form: a loop that calls y_wide_child_refusal on an ax child is refused for exactly that key (so n_wide_dispatch_ok can fail)")
    N["n_steady_price_clot_form"] = dict(sec="cap", patch=AX_CLOT_FORM_PRICE, expect="AX_STEADY_PRICE_MAX_GIB", why="AX_STEADY priced as a clot child (the log term alone: 0.4826 GiB) is caught")
    for name, kw, exp in (("mm_role", {"mm_role": "lt"}, "is not a key of an ax clot child"), ("throatProfile", {"throatProfile": {}}, "is not a key of an ax clot child"),
                          ("inlet_pressure", {"inlet_pressure_m2_s2": 0.006}, "is not a key of an ax clot child"), ("steady", {"steady": {}}, "is not a key of an ax clot child"),
                          ("seed_state_on_lt", {"seed_state": {}}, "seed_state is read only by the seed role"), ("geometry_nx", {"geometry_override": {"nx": 100}}, "the ax block owns the blocking"),
                          ("clot_shape", {"clot_override": {"shape": "stadium"}}, "must be 'axial plug' or 'none'"), ("g0_range", {"G0_phys_pa": 17900.0}, "must lie in"),
                          ("stretch_pair", {"network_damage_onset_stretch": 1.4}, "the stretch pair")):
        N[f"n_clot_{name}"] = dict(sec="gen", widen=True, mut=add_children(clot("AX_K", "lt", **kw)), expect=exp, why=f"release-2 clot child key {name!r} is refused, never silently inert")
    # field negatives: generate AX_STEADY, damage the written file, call the generator's own read-back
    for k, (f, fn, exp, why) in {
            "n_field_front_empty": ("U", lambda t: t.replace("front { type wedge; }", "front { type empty; }"), "is 'empty'", "the planar `front { type empty; }` on a wedge patch"),
            "n_field_missing_axis": ("p", lambda t: t.replace("    axis { type empty; }\n", ""), "names the patches", "a field that does not name the axis patch"),
            "n_field_p_outlet_type": ("p", lambda t: t.replace("outlet { type fixedValue; value uniform 0; }", "outlet { type zeroGradient; }"), "patch outlet is", "p outlet not fixedValue"),
            "n_field_wall_slip": ("U", lambda t: t.replace("wall { type noSlip; }", "wall { type slip; }"), "patch wall is", "U wall not noSlip"),
            "n_field_profile_coeff": ("U", lambda t: re.sub(r"\(\(([-0-9.e]+) 0 0\)", lambda m: "((" + repr(float(m.group(1)) * 1.01) + " 0 0)", t, count=1), "profile reads back", "a profile 1% off the Poiseuille centreline"),
            "n_field_profile_R0": ("U", lambda t: re.sub(r"\(-([0-9.e+]+) 0 0\)\)", lambda m: "(-" + repr(float(m.group(1)) * (1 - 0.0019)) + " 0 0))", t, count=1), "profile reads back", "a profile written for Rw = R0 (the 0.19% slip at the wall face)"),
            "n_field_direction": ("U", lambda t: t.replace("direction (0 1 0)", "direction (0 0 1)"), "profile reads back", "the profile along z, not y")}.items():
        N[k] = dict(sec="gen", field=(f, fn), expect=exp, why=why)
    return N


def ax_negative(name: str) -> str:
    """ONE generator negative, in its own scratch copy: the generator must REFUSE it (exit non-zero) with the stated reason (and not the forbidden one). Returns the refusal's last 120 characters."""
    spec = _ax_negatives()[name]
    with tempfile.TemporaryDirectory(prefix="am2020-axneg-") as tmp:
        root = build_case(Path(tmp), generate=False)
        ctl, gen = root / "constant" / "mainCaseControls.json", root / "scripts" / "create_cases.py"
        if spec.get("mut"):
            c = json.loads(ctl.read_text())
            spec["mut"](c)
            ctl.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        src = gen.read_text()
        for key, pair in (("widen", AX_WIDEN), ("patch", spec.get("patch"))):
            if spec.get(key):
                assert src.count(pair[0]) == 1, f"{name}: the scratch-generator anchor {pair[0][:60]!r} occurs {src.count(pair[0])} times"
                src = src.replace(*pair)
        gen.write_text(src)
        done = subprocess.run([sys.executable, "-B", str(gen)] + spec.get("argv", [AX_CHILD]), capture_output=True, text=True, cwd=root)
        out = (done.stdout + done.stderr).strip()
        if "field" in spec:
            assert done.returncode == 0, f"{name}: the undamaged generation itself failed: {out[-300:]}"
            f, damage = spec["field"]
            path = root / "runs" / AX_CHILD / "0" / f
            before = path.read_text()
            path.write_text(damage(before))
            assert path.read_text() != before, f"{name}: the damage changed nothing"
            code = ("import json, sys; from pathlib import Path; sys.path.insert(0, %r); import create_cases as cc; series = json.load(open(%r))['series']['ax_ret']; "
                    "cc.ax_readback_fields(Path(%r), %r, series); print('read-back passed')" % (str(root / "scripts"), str(ctl), str(root / "runs" / AX_CHILD), AX_CHILD))
            done = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True, cwd=root)
            out = (done.stdout + done.stderr).strip()
        assert done.returncode != 0, f"{name}: ACCEPTED ({spec['why']}): {out[-200:]}"
        assert spec["expect"] in out, f"{name}: refused for the WRONG reason (want {spec['expect']!r}): {out[-300:]}"
        assert not (spec.get("forbid") and spec["forbid"] in out), f"{name}: the refusal names {spec['forbid']!r}: {out[-300:]}"
        return out[-120:].replace("\n", " ")


def _ax_neg_section(sec: str) -> None:
    rc, built, last = filtered_generation([AX_CHILD])
    assert rc == 0 and built == [AX_CHILD], (f"{AX_CHILD} (the positive control) must generate", rc, built, last)
    print(f"   ax {sec}: the positive control generates {AX_CHILD} ({last[:50]})")
    n = 0
    for name, spec in _ax_negatives().items():
        if spec["sec"] != sec:
            continue
        tail = ax_negative(name)
        n += 1
        print(f"   ax {sec}: refused as stated, {name} ({spec['why'][:70]}): ...{tail[-60:]}")
    assert n, f"no ax {sec} negative"
    print(f"   ax {sec}: {n} negatives, each its own generation, each refused for the stated reason")


def _ax_units_section() -> None:
    r = subprocess.run([sys.executable, "-B", str(AX_SCRIPTS / "ax_units.py")], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip().endswith("ax_units self-test OK"), f"ax_units.py exit {r.returncode}: {(r.stdout + r.stderr)[-300:]}"
    with tempfile.TemporaryDirectory(prefix="am2020-axunits-") as tmp:
        t = Path(tmp)
        src = (AX_SCRIPTS / "ax_units.py").read_text()
        tail = 'if __name__ == "__main__":'
        assert src.count(tail) == 1
        (t / "ax_units.py").write_text(src.replace(tail, "def check_design(got, design=None):\n    return None      # the planted defect: the design check is blind\n\n\n" + tail))
        (t / "y_gate").symlink_to(AX_SCRIPTS / "y_gate")
        r2 = subprocess.run([sys.executable, "-B", str(t / "ax_units.py")], capture_output=True, text=True)
        assert r2.returncode != 0 and "was not refused (the self-test cannot fail)" in r2.stderr, f"a blind check_design must make the self-test fail, got exit {r2.returncode}: {r2.stderr[-300:]}"
    print("   ax units: ax_units.py exit 0 (the design's round-area table reproduced, five derive and four drive negatives refused); with check_design made blind the self-test exits non-zero (it can fail)")


def _ax_scratch(tmp: Path) -> Path:
    """A scratch tree laid out as the check scripts expect (ROOT/cases/<case>/{scripts,constant}, ROOT/scripts/check_ax_*.py); returns the scratch case, whose scripts a mutant edits."""
    case = tmp / "cases" / CASE.name
    shutil.copytree(CASE / "scripts", case / "scripts", ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    shutil.copytree(CASE / "constant", case / "constant")
    (tmp / "scripts").mkdir()
    for f in ("check_ax_mesh.py", "check_ax_scoring.py"):
        shutil.copy2(ROOT_SCRIPTS_S26 / f, tmp / "scripts" / f)
    return case


def _ax_mesh_section() -> None:
    script = ROOT_SCRIPTS_S26 / "check_ax_mesh.py"
    r = subprocess.run([sys.executable, "-B", str(script)], capture_output=True, text=True)
    assert r.returncode == 0 and "AX MESH CHECK OK" in r.stdout, f"check_ax_mesh.py exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    names = re.findall(r'"(n\d\w*)"', re.search(r"(?m)^NEGATIVES = \(([^)]*)\)", script.read_text()).group(1))
    assert len(names) == 9, names                    # design s10 row 1: the nine negatives
    for n in names:
        r = subprocess.run([sys.executable, "-B", str(script), "--negative", n], capture_output=True, text=True)
        assert r.returncode == 0 and "SEEN TO FAIL AS STATED" in r.stdout, f"check_ax_mesh.py --negative {n} exit {r.returncode}: {(r.stdout + r.stderr)[-300:]}"
    for label, old, new, neg in (("the wedge-plane tolerance opened to 1.0 m", "PLANE_TOL_M = 1e-9", "PLANE_TOL_M = 1.0", "n1_y_only"), ("the n_x bound opened to 1.0", "AX_NX_MAX = 1e-8", "AX_NX_MAX = 1.0", "n7a_rotated_1e6")):
        with tempfile.TemporaryDirectory(prefix="am2020-axmesh-") as tmp:
            case = _ax_scratch(Path(tmp))
            p = case / "scripts" / "ax_mesh.py"
            assert p.read_text().count(old) == 1, old
            p.write_text(p.read_text().replace(old, new))
            r = subprocess.run([sys.executable, "-B", str(Path(tmp) / "scripts" / "check_ax_mesh.py"), "--negative", neg], capture_output=True, text=True)
            assert r.returncode == 1 and "NOT AS STATED" in r.stdout, f"{label}: the validator must stop failing {neg} (exit 1, NOT AS STATED), got exit {r.returncode}: {(r.stdout + r.stderr)[-300:]}"
    print(f"   ax mesh: check_ax_mesh.py exit 0; its {len(names)} negatives each seen to fail as stated ({', '.join(names)}); with PLANE_TOL_M or AX_NX_MAX opened the validator no longer fails n1_y_only / n7a_rotated_1e6")


def ax_expectation_defects(controls: dict, design_text: str) -> list:
    """AX_STEADY against the pre-registration it must carry: every non-blank line of the design's section 11 (from the line after '### 11.1' to the line before '## 12.') inside its `expectation`, the
    failing-run and source keys non-empty, and the series' children in order. [] = as designed."""
    lines = design_text.split("\n")
    a = next(i for i, ln in enumerate(lines) if ln.startswith("### 11.1")) + 1
    b = next(i for i, ln in enumerate(lines) if ln.startswith("## 12."))
    kids = [c for c in controls["children"] if c.get("series") == "ax_ret"]
    defects = []
    if [c["child_id"] for c in kids] != [AX_CHILD]:
        defects.append(f"the ax_ret children are {[c['child_id'] for c in kids]}, release 1 carries [{AX_CHILD!r}]")
        return defects
    c = kids[0]
    e = c.get("expectation") or ""
    for n in range(a, b):
        line = lines[n].strip()
        if line and line not in e:
            defects.append(f"{AX_CHILD}: expectation does not hold design line {n + 1} verbatim ({line[:50]!r}...)")
    for key in ("_what_a_failing_run_looks_like", "_every_number_and_its_source", "role"):
        if not c.get(key):
            defects.append(f"{AX_CHILD}: {key} is empty")
    return defects


def _ax_expect_section() -> None:
    import copy
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    design = S262_REPO / AX_DESIGN
    assert design.is_file(), f"the design is absent: {design}"
    text = design.read_text()
    base = ax_expectation_defects(controls, text)
    assert base == [], base
    lines = text.split("\n")
    a = next(i for i, ln in enumerate(lines) if ln.startswith("### 11.1")) + 1
    b = next(i for i, ln in enumerate(lines) if ln.startswith("## 12."))
    assert b - a >= 40 and sum(1 for ln in lines[a:b] if ln.strip()) >= 35, (a, b)
    print(f"   ax expect: AX_STEADY holds design lines {a + 1}-{b} (section 11, {sum(1 for ln in lines[a:b] if ln.strip())} non-blank lines) verbatim, and the failing-run, source and role keys")

    def edit(fn):
        c = copy.deepcopy(controls)
        fn(next(x for x in c["children"] if x["child_id"] == AX_CHILD))
        return c
    first = next(n for n in range(a, b) if lines[n].startswith("**Mesh verdicts"))
    conv = next(n for n in range(a, b) if lines[n].startswith("| converged |"))
    table = next(n for n in range(a, b) if lines[n].startswith("| mass |"))
    for label, c, why in (
            ("the mesh-verdict paragraph removed", edit(lambda x: x.update(expectation=x["expectation"].replace(lines[first].strip(), ""))), f"expectation does not hold design line {first + 1}"),
            ("the mass row of the flow table removed", edit(lambda x: x.update(expectation=x["expectation"].replace(lines[table].strip(), ""))), f"expectation does not hold design line {table + 1}"),
            ("one word altered in the mass row (1e-4 -> 1e-3)", edit(lambda x: x.update(expectation=x["expectation"].replace(lines[table].strip(), lines[table].strip().replace("**1e-4**", "**1e-3**", 1)))), f"expectation does not hold design line {table + 1}"),
            ("one word altered in the converged row (p_in settled < 1e-5 -> 1e-4)", edit(lambda x: x.update(expectation=x["expectation"].replace(lines[conv].strip(), lines[conv].strip().replace("< 1e-5", "< 1e-4", 1)))), f"expectation does not hold design line {conv + 1}"),
            ("the failing-run key emptied", edit(lambda x: x.update(_what_a_failing_run_looks_like="")), "_what_a_failing_run_looks_like is empty"),
            ("the source key removed", edit(lambda x: x.pop("_every_number_and_its_source")), "_every_number_and_its_source is empty"),
            ("AX_STEADY removed", (lambda c: (c.update(children=[x for x in c["children"] if x["child_id"] != AX_CHILD]), c)[1])(copy.deepcopy(controls)), "the ax_ret children are")):
        d = ax_expectation_defects(c, text)
        assert any(why in x for x in d), (label, d)
        print(f"   ax expect: refused, {label}: {d[0][:90]}")


def _ax_batch_section() -> None:
    import importlib.util
    sp = importlib.util.spec_from_file_location("nbsel_ax", S262_REPO / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(nbsel)
    nbp = S262_REPO / "notebooks" / "AM2020_main_case_colab.ipynb"
    batch, batches = nbsel.parse(nbsel.source_of(nbp))
    assert 93 in batches and 92 in batches and 91 in batches and 87 in batches, sorted(batches)[-6:]       # BATCH 93 (AX_STEADY) is read by its number; 91 and 92 stay launchable
    assert batches[93].split() == [AX_CHILD], batches[93]
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    assert names["LAUNCHES"][93] == {1: (AX_CHILD, 2.0)}, names["LAUNCHES"][93]            # hours 2.0 = the child's wall budget (steady.wall_budget_h)
    assert 93 in names["ONE_CORE_BATCHES"] and names["LAUNCH_CONCURRENCY"][93] == 1, "BATCH 93 must run on the 1-core runtime at concurrency 1"
    launch_filters_generate(nbsel, 93, filtered_generation)
    records = nbsel.check_launches(nbsel.launch_cell(nbp), CASE / "constant" / "mainCaseControls.json", 72)
    by = {(r["launch"], r.get("variant", "cold")): r for r in records if r["batch"] == 93}
    assert sorted(by) == [(1, "cold")], sorted(by)                                          # a cold single launch: no restart variant, no seed
    rec = by[(1, "cold")]
    a = rec["argv"]
    assert rec["children"] == [AX_CHILD] and a[a.index("--only") + 1].split() == [AX_CHILD], (rec["children"], a)
    assert "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1" and rec["library_passed"] == [], a
    assert not any(f in a for f in ("--seed-from", "--restart-from", "--baseline-solver", "--s22-solver", "--p2prime-solver", "--s26-solver")), a
    printed = " ".join(rec["printed"])
    for token in ("BEFORE foamRun", "at most 20,000 SIMPLE iterations", "log.axMeshGate", "gate1.json", "ONE launch on the 1-core runtime"):
        assert token in printed, f"BATCH 93 does not print {token!r}"
    r = subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / "check_notebook_batch_selector.py"), "--self-test"], capture_output=True, text=True)
    assert r.returncode == 0 and "notebook batch selector self-test OK" in r.stdout, f"the selector's self-test exit {r.returncode}: {(r.stdout + r.stderr)[-300:]}"
    refused = [ln for ln in r.stdout.splitlines() if ln.strip().startswith("refused: BATCH 93") or "ax_ret child" in ln]
    assert len(refused) >= 13, f"the selector's self-test names {len(refused)} BATCH 93 refusals, expected at least 13: {refused}"
    for reason in ("BATCH 93 is a COLD start", "SEED_FROM is read only by", "has launches [1]", "ONE child on the 1-core runtime", "lacks it", "hours 3.0 is not the child's wall budget",
                   "the series ax_ret has the one child AX_STEADY", "does not print 'at most 15,000 SIMPLE iterations'", "does not print 'BEFORE foamRun'", "a second ax_ret child"):
        assert any(reason in ln for ln in refused), f"the selector's self-test has no BATCH 93 refusal for {reason!r}"
    print(f"   ax batch: BATCH 93 = {{1: {AX_CHILD} 2.0 h}} on the 1-core runtime, cold (no seed, no restart), argv --mkl-threads 1 --only {AX_CHILD}; the launch filter generates; the selector's self-test exit 0 with {len(refused)} BATCH 93 refusals "
          "(restart, seed, launch 2, concurrency 2, out of ONE_CORE_BATCHES, hours 3.0, a planar child, a changed cap, the gate sentence, a second ax_ret child) each named")


def ax_allrun_defects(text: str) -> list:
    """Allrun's ax branches, read as TEXT (comment lines dropped): taper after blockMesh and before checkMesh, the mesh gate after checkMesh, each keyed on constant/axGate.json and each a setup failure on exit,
    the steady detection, the initialiser refusal. [] = as built (report 14: the 'taper + gate removed' state runs the solver on the straight wedge, exit 0)."""
    code = "\n".join(ln for ln in text.split("\n") if not ln.lstrip().startswith("#"))
    d = []

    def at(pat):
        m = re.search(pat, code)
        return m.start() if m else -1
    i_bm, i_cm = at(r"blockMesh > log\.blockMesh"), at(r"checkMesh > log\.checkMesh")
    block = lambda script: re.search(r'if \[ "\$setup_code" -eq 0 \] && \[ -f "\$case/constant/axGate\.json" \]; then\n\s*\( cd "\$case" && python3 "\$gate/scripts/' + script + r'\.py" [^\n]*\) \|\| setup_code=\$\?\n\s*fi', code)
    tp, gt = block("ax_taper"), block("ax_mesh_gate")
    if min(i_bm, i_cm) < 0:
        d.append("blockMesh or checkMesh line not found")
    if tp is None:
        d.append("no ax_taper.py branch keyed on constant/axGate.json that sets setup_code on failure (the solver would run on the straight wedge)")
    elif not i_bm < tp.start() < i_cm:
        d.append("ax_taper.py does not run after blockMesh and before checkMesh")
    if gt is None:
        d.append("no ax_mesh_gate.py branch keyed on constant/axGate.json that sets setup_code on failure (a wrong mesh would reach foamRun)")
    elif not gt.start() > i_cm:
        d.append("ax_mesh_gate.py does not run after checkMesh (it reads log.checkMesh)")
    if not re.search(r"""grep -q '"ax_role": "steady"' "\$case/child\.json"[^\n]*; then mm_steady=1; fi""", code):
        d.append('the steady detection does not read "ax_role": "steady" (the ax child would get the clot initialiser)')
    if not re.search(r'if \[ -f "\$case/constant/axGate\.json" \]; then\n\s*case_initialiser="\$gate/scripts/ax_initialise\.py"\n\s*if \[ ! -f "\$case_initialiser" \]; then\n\s*echo [^\n]*\n\s*setup_code=4\n\s*fi\n', code):
        d.append("no initialiser branch for a child with constant/axGate.json that refuses a missing ax_initialise.py (setup_code=4)")
    return d


def _ax_runner_section() -> None:
    allrun = (CASE / "Allrun").read_text()
    base = ax_allrun_defects(allrun)
    assert base == [], base

    def cut(pat, n=1):
        assert len(re.findall(pat, allrun)) == n, pat
        return re.sub(pat, "", allrun)
    taper = re.search(r'    if \[ "\$setup_code" -eq 0 \] && \[ -f "\$case/constant/axGate\.json" \]; then\n[^\n]*ax_taper\.py[^\n]*\n    fi\n', allrun)
    assert taper
    cm = "    [ \"$setup_code\" -eq 0 ] && ( cd \"$case\" && checkMesh > log.checkMesh 2>&1 ) || setup_code=$?\n"
    assert allrun.count(cm) == 1
    for label, text, why in (
            ("the taper branch removed", allrun.replace(taper.group(0), ""), "no ax_taper.py branch"),
            ("the taper moved after checkMesh", allrun.replace(taper.group(0), "").replace(cm, cm + taper.group(0)), "ax_taper.py does not run after blockMesh and before checkMesh"),
            ("the taper's failure not a setup failure", allrun.replace(taper.group(0), taper.group(0).replace(" || setup_code=$?", "")), "no ax_taper.py branch"),
            ("the taper not keyed on axGate.json (it would run on every child)", allrun.replace(taper.group(0), taper.group(0).replace('[ -f "$case/constant/axGate.json" ]', "true")), "no ax_taper.py branch"),
            ("the mesh gate removed", cut(r'    if \[ "\$setup_code" -eq 0 \] && \[ -f "\$case/constant/axGate\.json" \]; then\n[^\n]*ax_mesh_gate\.py[^\n]*\n    fi\n'), "no ax_mesh_gate.py branch"),
            ("the steady detection removed", cut(r"""    if grep -q '"ax_role": "steady"'[^\n]*\n"""), 'the steady detection does not read "ax_role"'),
            ("the initialiser refusal removed", allrun.replace("            setup_code=4\n", "            setup_code=0\n"), "no initialiser branch")):
        assert text != allrun, label
        got = ax_allrun_defects(text)
        assert any(why in x for x in got), (label, got)
        print(f"   ax runner: refused, {label}: {got[0][:90]}")
    for argv in (("AM2020_planar_mural_detachment",), ("--self-test",)):
        r = subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / "check_runner_staging.py"), *argv], capture_output=True, text=True)
        assert r.returncode == 0, f"check_runner_staging.py {' '.join(argv)} exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    print("   ax runner: Allrun's ax branches as built (taper after blockMesh and before checkMesh, gate after checkMesh, each keyed on axGate.json and a setup failure on exit, the steady detection, the initialiser refusal); "
          "check_runner_staging.py exit 0, and its --self-test exit 0")


AX_SCORER_MUTANTS = {'tol_dpdx_5pct': ('"dpdx_rel": 0.01,', '"dpdx_rel": 0.05,', ['neg_dpdx_plus_1p5', 'edges_dpdx']), 'nan_passes': ('ok = bool(lo <= x <= hi)', 'ok = not (x < lo or x > hi)', ['neg_no_inflow', 'drop_bracket']), 'mass_sign_ignored': ('ok = bool(m["mass_rel"] <= pin["mass_rel"] and m["flux_signs_opposite"])', 'ok = bool(m["mass_rel"] <= pin["mass_rel"])', ['neg_mass_same_sign']), 'gate_absent_is_pass': ('"verdict": "INCOMPLETE", "why": "postProcessing/axGate/gate1.json is absent', '"verdict": "PASS", "why": "postProcessing/axGate/gate1.json is absent', ['file_neg_gate_absent']), 'matched_time_dropped': ('elif not math.isclose(last[0], t_last, rel_tol=1e-9, abs_tol=1e-9):', 'elif False:', ['file_neg_stale_fields']), 'route_swapped': ('    if is_ax_child(spec):      # BEFORE is_y_mm_child: an ax child is never read as a Y child\n', '    if False:\n', ['route_before_y_mm']), 'clot_role_scored': ('if role not in AX_ROLES_SCORED:', 'if role not in AX_ROLES:', ['route_clot_roles_refused', 'file_neg_role']), 'drop_bracket_wide': ('"drop_lo_pa": 0.85 * 302.9, "drop_hi_pa": 1.15 * 397.3,', '"drop_lo_pa": 0.0, "drop_hi_pa": 1e9,', ['drop_bracket', 'file_neg_drop', 'pins_derived'])}


def _ax_scoring_section() -> None:
    r = subprocess.run([sys.executable, "-B", str(ROOT_SCRIPTS_S26 / "check_ax_scoring.py")], capture_output=True, text=True)
    m = re.search(r"check_ax_scoring: (\d+)/(\d+) scenarios behave as stated", r.stdout)
    assert r.returncode == 0 and m and m.group(1) == m.group(2) and int(m.group(2)) >= 35, f"check_ax_scoring.py exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
    print(f"   ax scoring: check_ax_scoring.py exit 0 ({m.group(1)}/{m.group(2)} scenarios: the fixtures that pass, the planted defects that fail)")
    for name, (old, new, scenarios) in AX_SCORER_MUTANTS.items():
        with tempfile.TemporaryDirectory(prefix="am2020-axscore-") as tmp:
            case = _ax_scratch(Path(tmp))
            p = case / "scripts" / "assess_case.py"
            t = p.read_text()
            assert t.count(old) == 1, f"mutant {name}: its anchor {old[:60]!r} occurs {t.count(old)} times in assess_case.py"
            p.write_text(t.replace(old, new))
            res = [(s, subprocess.run([sys.executable, "-B", str(Path(tmp) / "scripts" / "check_ax_scoring.py"), "--only", s], capture_output=True, text=True)) for s in scenarios]
            clean = [s for s, x in res if x.returncode == 1 and (x.stdout.strip().splitlines() or [""])[-1].startswith("FAIL ") and "RAISED" not in x.stdout and "Traceback" not in x.stderr]
            assert clean, f"scorer mutant {name} SURVIVED: {[(s, x.returncode, (x.stdout.strip().splitlines() or [x.stderr[-100:]])[-1][:100]) for s, x in res]}"
        print(f"   ax scoring: mutant {name} killed by {clean[0]} (a clean FAIL line)")


def ax_checks(only: str | None = None) -> None:
    sections = (("units", _ax_units_section), ("mesh", _ax_mesh_section), ("gen", lambda: _ax_neg_section("gen")), ("cap", lambda: _ax_neg_section("cap")), ("expect", _ax_expect_section),
                ("batch", _ax_batch_section), ("runner", _ax_runner_section), ("scoring", _ax_scoring_section))
    if only in _ax_negatives():
        print(f"   ax negative {only}: refused as stated: ...{ax_negative(only)[-80:]}")
        return
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no ax section named {only!r}"


# ---- AX_SOLVER_GATE (design section 1 and section 10 row 0): the clot solver refuses a wedge mesh at THREE sites; a clot role may be admitted only when all three are lifted ----
# The gate keys on the three statements, by their text and not by line number (the design's L2689 / L14626 / L14635 were re-read on 2026-11-20: site 1 is still L2689, sites 2 and 3 moved to L14988 / L14997 with S34's
# insertions), on comment-stripped text, in the patch loop that holds them:
#   site 1  `mesh.nSolutionD() != 2` (a FatalError on any mesh that is not planar 2-D): admitted state = the literal ABSENT and S35 R1's clause `mesh.nGeometricD() == 2` PRESENT
#   site 2  `!isA<fixedValueFvPatchScalarField>(pp)` (a p patch that is neither fixedValue nor zeroGradient is a FatalError; a wedge p is neither): admitted = a wedge token (`wedgeFvPatch` or `type() == "wedge"`) in the
#           patch loop at or before THIS statement, or the statement absent
#   site 3  `Up.assignable() &&` (an assignable U that is not zeroGradient / pressureInletOutletVelocity is a FatalError; a wedge U is assignable): the same; site 2's own statement is blanked from site 3's window, so
#           a guard written inside site 2's condition does not lift site 3
#   marker  S35's `s35WedgeStressDev` (its log token) and `wedgeR3Coefficient` (its kernel function) both present
# shortcut: it reads a TOKEN in the loop, not the control flow (a wedge guard that is declared and never used passes); S35's kernel tests own the semantics, this gate owns "the refusals are not still there".
# Two states are failures: a clot role admitted while a site still refuses or the marker is absent; NO clot role admitted while all three sites are lifted (the solver admits the wedge and the generator still refuses
# every clot child: release 2's commit widens AX_ROLES_ADMITTED in the same commit as the S35 source). A site-1 statement that is neither the refusal nor the clause is a lost anchor: a failure in both states.
AX_SITE1 = re.compile(r"mesh\s*\.\s*nSolutionD\s*\(\s*\)\s*!=\s*2")
AX_SITE1_CLAUSE = re.compile(r"mesh\s*\.\s*nGeometricD\s*\(\s*\)\s*==\s*2")
AX_SITE2 = re.compile(r"!\s*isA<\s*fixedValueFvPatchScalarField\s*>\s*\(\s*pp\s*\)")
AX_SITE3 = re.compile(r"\bUp\s*\.\s*assignable\s*\(\s*\)\s*&&")
AX_WEDGE_TOKEN = re.compile(r'wedgeFvPatch|type\s*\(\s*\)\s*==\s*"wedge"')
AX_PATCH_LOOP = re.compile(r"forAll\s*\(\s*mesh\s*\.\s*boundary\s*\(\s*\)\s*,\s*patchi\s*\)")
AX_EXIT = re.compile(r"exit\s*\(\s*FatalError\s*\)")
AX_MARKERS = ("s35WedgeStressDev", "wedgeR3Coefficient")


def ax_strip_comments(src: str) -> str:
    """Comments blanked, string literals kept, every offset and every newline preserved (a line number read from the result is the file's)."""
    return re.sub(r'"(?:\\.|[^"\\\n])*"|//[^\n]*|/\*.*?\*/', lambda m: m.group(0) if m.group(0)[0] == '"' else re.sub(r"[^\n]", " ", m.group(0)), src, flags=re.S)


def ax_solver_sites(src: str) -> dict:
    """site number -> {state: refuses | fixed | lost, line}, and 'markers' -> the tokens present."""
    flat = ax_strip_comments(src)
    line = lambda i: flat.count("\n", 0, i) + 1
    sites = {}
    m1 = AX_SITE1.search(flat)
    if m1:
        sites[1] = {"state": "refuses", "line": line(m1.start())}
    else:
        c = AX_SITE1_CLAUSE.search(flat)
        sites[1] = {"state": "fixed", "line": line(c.start())} if c else {"state": "lost", "line": 0}

    def span(m):
        """the whole statement: from the `if` that owns the match (a guard written inside its condition precedes the match) to the statement's `exit(FatalError)`"""
        e = AX_EXIT.search(flat, m.start())
        ifs = [x.start() for x in re.finditer(r"\bif\b", flat[max(0, m.start() - 400):m.start()])]
        return (max(0, m.start() - 400) + ifs[-1] if ifs else m.start()), (e.end() if e else len(flat))
    s2 = [(m, span(m)) for m in AX_SITE2.finditer(flat)]
    s3 = [(m, span(m)) for m in AX_SITE3.finditer(flat)]
    for n, hits in ((2, s2), (3, s3)):
        state, ln = "fixed", 0
        for m, (a, b) in hits:
            loops = [x.start() for x in AX_PATCH_LOOP.finditer(flat, 0, a)]
            win = flat[loops[-1]:b] if loops else ""
            if n == 3:                                   # site 2's own statement is not a guard for site 3
                for m2, (a2, b2) in s2:
                    if loops and loops[-1] <= a2 and b2 <= a:
                        win = win[:a2 - loops[-1]] + " " * (b2 - a2) + win[b2 - loops[-1]:]
            if not AX_WEDGE_TOKEN.search(win):
                state, ln = "refuses", line(a)
                break
            ln = line(a)
        sites[n] = {"state": state, "line": ln}
    sites["markers"] = [t for t in AX_MARKERS if t in flat]
    return sites


def ax_solver_gate_defects(src: str, admitted: tuple) -> list:
    """[(tag, message)]: [] = the solver and the generator agree. `admitted` = create_cases.AX_ROLES_ADMITTED."""
    s = ax_solver_sites(src)
    clot = [r for r in admitted if r != "steady"]
    d = []
    if s[1]["state"] == "lost":
        d.append(("site1", "site 1 has neither `mesh.nSolutionD() != 2` nor S35 R1's `mesh.nGeometricD() == 2`: the anchor is lost (the refusal was removed or rewritten, extend the gate)"))
    if clot:
        for n in (1, 2, 3):
            if s[n]["state"] == "refuses":
                d.append((f"site{n}", f"site {n} (L{s[n]['line']}) still refuses a wedge mesh while the clot roles {clot} are admitted"))
        for t in AX_MARKERS:
            if t not in s["markers"]:
                d.append(("marker", f"S35's marker {t} is absent from the solver while the clot roles {clot} are admitted"))
    elif all(s[n]["state"] == "fixed" for n in (1, 2, 3)):
        d.append(("stale", "the solver lifts all three wedge refusals but AX_ROLES_ADMITTED admits no clot role: widen it in the same commit as the S35 source (design section 1)"))
    return d


AX_SITE1_TODAY = r'''        if (mesh.nSolutionD() != 2 || mesh.solutionD()[vector::Z] != -1)
        {
            FatalErrorInFunction
                << "momentumPressureCoupling blockCoupled solves the 2-D (x, "
                << "y) block, z empty; this mesh has " << mesh.nSolutionD()
                << " solution directions (S19 section 2)." << exit(FatalError);
        }
'''
AX_LOOP_TODAY = r'''    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& fp = mesh.boundary()[patchi];
        if (!fp.size())
        {
            continue;
        }
        const fvPatchScalarField& pp = p.boundaryField()[patchi];
        const fvPatchVectorField& Up = U.boundaryField()[patchi];
        const fvPatchVectorField& Vsp = Vs_.boundaryField()[patchi];
        if (fp.coupled())
        {
            FatalErrorInFunction
                << "momentumPressureCoupling blockCoupled: patch "
                << fp.name() << " is coupled; the block is serial over this "
                << "series' patches (S19 section 2)." << exit(FatalError);
        }
        // Any fixedValue-derived p (fanPressure included) has fixedValue's coefficients, which are all the block reads.
        if (!isA<fixedValueFvPatchScalarField>(pp) && pp.type() != "zeroGradient")
        {
            FatalErrorInFunction
                << "momentumPressureCoupling blockCoupled: p on patch "
                << fp.name() << " is " << pp.type() << "; the block's "
                << "continuity face takes p derived from fixedValue, or "
                << "zeroGradient p, only (S19 section 2 boundary table)."
                << exit(FatalError);
        }
        if
        (
            Up.assignable()
         && (
                (
                    Up.type() != "zeroGradient"
                 && Up.type() != "pressureInletOutletVelocity"
                )
             || Vsp.type() != "zeroGradient"
            )
        )
        {
            FatalErrorInFunction
                << "momentumPressureCoupling blockCoupled: open patch "
                << fp.name() << " has U " << Up.type() << " and Vs "
                << Vsp.type() << "; its continuity face takes U and Vs from "
                << "the interior (zeroGradient or pressureInletOutletVelocity "
                << "U, zeroGradient Vs; S19 section 2 boundary table)."
                << exit(FatalError);
        }
        forAll(fp, facei)
        {
            bPatch.push_back(patchi);
            bFace.push_back(facei);
        }
    }
'''


def ax_solver_fixtures() -> dict:
    """name -> (source, admitted, expected tags). The sources are TODAY's text of the three sites (.C L2689-2695 and the patch loop L14970-15022, copied verbatim on 2026-11-20, before S35) with single-site
    edits, so the fixtures do not move when the live .C does; the live file is judged on its own by ax_solver_gate_checks."""
    admitted = ("steady", "gate", "seed", "rest", "lt")
    steady = ("steady",)

    def sub(text, old, new):
        assert text.count(old) == 1, f"fixture anchor {old[:50]!r} occurs {text.count(old)} times"
        return text.replace(old, new)
    site1_old = "if (mesh.nSolutionD() != 2 || mesh.solutionD()[vector::Z] != -1)"
    site1_new = "if (!(mesh.nGeometricD() == 2 && mesh.geometricD()[vector::Z] == -1))"
    cond2_old = 'if (!isA<fixedValueFvPatchScalarField>(pp) && pp.type() != "zeroGradient")'
    cond2_new = 'if (!isA<wedgeFvPatch>(fp) && !isA<fixedValueFvPatchScalarField>(pp) && pp.type() != "zeroGradient")'
    cond3_old = "            Up.assignable()\n         && ("
    cond3_new = "            !isA<wedgeFvPatch>(fp)\n         && Up.assignable()\n         && ("
    marker = '    Info << "s35WedgeStressDev " << 0 << endl;\n    const scalar a35 = blockCoupled::wedgeR3Coefficient(1.0, 1.0, 1.0);\n'

    site1_lifted = sub(AX_SITE1_TODAY, site1_old, site1_new)

    def make(s1, loop, mark):
        return "void setup()\n{\n" + (site1_lifted if s1 else AX_SITE1_TODAY) + "\n}\n\nvoid block()\n{\n" + loop + "\n" + (marker if mark else "") + "}\n"
    loop2 = sub(AX_LOOP_TODAY, cond2_old, cond2_new)
    loop3 = sub(AX_LOOP_TODAY, cond3_old, cond3_new)
    loop23 = sub(loop2, cond3_old, cond3_new)
    guard = "        const bool wedgeF = isA<wedgeFvPatch>(fp);\n"
    top = "        const fvPatch& fp = mesh.boundary()[patchi];\n"
    loop_top = sub(AX_LOOP_TODAY, top, top + guard)                      # S35's form: a loop-level declaration above both sites
    loop_none = re.sub(r"        if\n        \(\n            Up\.assignable\(\)[\s\S]*?exit\(FatalError\);\n        \}\n", "", sub(AX_LOOP_TODAY, cond2_old, "if (false)"), count=1)
    assert loop_none != AX_LOOP_TODAY and "Up.assignable()" not in loop_none
    comment_only = sub(AX_LOOP_TODAY, top, top + "        // const bool wedgeF = isA<wedgeFvPatch>(fp);   (S35 will add this)\n")
    return {
        "today_admitted": (make(False, AX_LOOP_TODAY, False), admitted, {"site1", "site2", "site3", "marker"}),
        "only_site1_lifted": (make(True, AX_LOOP_TODAY, False), admitted, {"site2", "site3", "marker"}),
        "only_site2_lifted": (make(False, loop2, False), admitted, {"site1", "site3", "marker"}),
        "only_site3_lifted": (make(False, loop3, False), admitted, {"site1", "site2", "marker"}),
        "all_three_lifted_no_marker": (make(True, loop23, False), admitted, {"marker"}),
        "markers_only": (make(False, AX_LOOP_TODAY, True), admitted, {"site1", "site2", "site3"}),
        "wedge_token_in_a_comment_only": (make(True, comment_only, True), admitted, {"site2", "site3"}),
        "site1_anchor_lost": (make(False, loop_top, True).replace(AX_SITE1_TODAY, ""), admitted, {"site1"}),
        "all_lifted_but_not_admitted": (make(True, loop_top, True), steady, {"stale"}),
        "today_not_admitted_PASSES": (make(False, AX_LOOP_TODAY, False), steady, set()),
        "all_three_lifted_PASSES": (make(True, loop_top, True), admitted, set()),
        "sites_2_and_3_in_the_condition_PASSES": (make(True, loop23, True), admitted, set()),
        "sites_2_and_3_absent_PASSES": (make(True, loop_none, True), admitted, set()),
    }


def ax_solver_gate_checks(only: str | None = None) -> None:
    assert S23_SOLVER_C.is_file(), f"the solver source is absent: {S23_SOLVER_C}"
    live = S23_SOLVER_C.read_text()
    cc = _s26b_load("create_cases_ax_gate", AX_SCRIPTS / "create_cases.py")
    admitted = tuple(cc.AX_ROLES_ADMITTED)
    sites = ax_solver_sites(live)
    got = ax_solver_gate_defects(live, admitted)
    assert got == [], f"the live solver and AX_ROLES_ADMITTED = {admitted} disagree: {got}"
    flat = lambda t: re.sub(r"\s+", "", t)
    if all(sites[n]["state"] == "refuses" for n in (1, 2, 3)):              # today's solver: the fixtures must be faithful to it, verbatim
        assert flat(AX_SITE1_TODAY) in flat(live) and flat(AX_LOOP_TODAY) in flat(live), "the fixtures' text is no longer today's solver text: the three sites changed in part (re-read them and extend the table)"
    print(f"   ax_solver_gate: the live .C: site 1 {sites[1]['state']} (L{sites[1]['line']}), site 2 {sites[2]['state']} (L{sites[2]['line']}), site 3 {sites[3]['state']} (L{sites[3]['line']}), markers {sites['markers']}; "
          f"AX_ROLES_ADMITTED = {admitted}: no defect")
    ran = 0
    for name, (src, adm, want) in ax_solver_fixtures().items():
        if only is not None and only != name:
            continue
        tags = {t for t, _m in ax_solver_gate_defects(src, adm)}
        assert tags == want, f"fixture {name}: the gate reports {sorted(tags)}, expected {sorted(want)}: {ax_solver_gate_defects(src, adm)}"
        print(f"   ax_solver_gate: {name}: {'PASSES' if not want else 'FAILS on ' + ', '.join(sorted(want))}, as stated")
        ran += 1
    assert ran, f"no ax_solver_gate fixture named {only!r}"
    if only in (None, "only_site1_lifted"):
        # the rev. 1 gate keyed on site 1 alone would PASS this fixture (the one that is missing sites 2 and 3): the fixture is what makes the three-site key necessary
        src, adm, _w = ax_solver_fixtures()["only_site1_lifted"]
        assert [x for x in ax_solver_gate_defects(src, adm) if x[0] == "site1"] == [], "the site-1-only fixture trips site 1: it no longer shows the rev. 1 gap"
        print("   ax_solver_gate: the site-1-only fixture is clean on site 1 (the rev. 1 key would pass it) and fails on sites 2 and 3 (the three-site key)")


def filtered_generation(filt, mutate_controls=None, patch_generator=None, inspect=None):
    with tempfile.TemporaryDirectory(prefix="am2020-launch-") as tmp:
        root = build_case(Path(tmp), generate=False)       # the copy only: the launch set below is the one generation (an unfiltered one is refused by the per-launch-set cap)
        if mutate_controls:
            cp = root / "constant" / "mainCaseControls.json"
            c = json.loads(cp.read_text())
            mutate_controls(c)
            cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        if patch_generator:
            gp = root / "scripts" / "create_cases.py"
            old, rep = patch_generator
            g = gp.read_text()
            assert g.count(old) == 1, "generator patch anchor"
            gp.write_text(g.replace(old, rep))
        done = subprocess.run(
            [sys.executable, "-B", str(root / "scripts" / "create_cases.py")] + list(filt),
            capture_output=True, text=True)
        built = ([e["child_id"] for e in json.loads((root / "runs" / "matrix.json").read_text())]
                 if done.returncode == 0 else None)
        lines = (done.stdout + done.stderr).strip().splitlines()
        if inspect is not None and done.returncode == 0:
            inspect(root)                       # the written case, before the temporary copy is removed
        return done.returncode, built, (lines[-1] if lines else "")


def launch_filters_generate(nbsel, batch: int, generate) -> None:
    """BATCH 72 is two Colab sessions: each launch runs create_cases.py with ITS OWN filter, so each
    filter must generate by itself (exactly its children) on a fresh copy. BATCH 73 is ONE session (no
    LAUNCHES entry): its single filter is the batch's children. `generate` is filtered_generation (or a
    stand-in); nbsel is check_notebook_batch_selector."""
    nb = Path(__file__).resolve().parents[3] / "notebooks" / "AM2020_main_case_colab.ipynb"
    names = nbsel.notebook_names(nbsel.launch_cell(nb))
    parts = names["LAUNCHES"].get(batch)
    if not parts:
        assert batch in names["BATCHES"], f"batch {batch} is not in BATCHES"
        parts = {1: (names["BATCHES"][batch][0], names["BATCHES"][batch][1])}
    for lnum, (only, _hours) in sorted(parts.items()):
        filt = only.split()
        rc, built, last = generate(filt)
        assert rc == 0, f"batch {batch} launch {lnum}'s filter was refused: {last}"
        assert sorted(built) == sorted(filt), (lnum, built, filt)
        if batch in names["ONE_CORE_BATCHES"]:
            # S25: Allrun runs a launch's children in MATRIX order (runs/matrix.json), never in the order BATCHES names them, and a restart pair must run A then B
            # (B restarts from its sibling and is refused unless A exited 0): the matrix order of each launch IS its run order, so it must equal the notebook's order
            assert built == filt, f"batch {batch} launch {lnum}: Allrun would run {built}, the notebook's session is {filt}"
        print(f"   batch {batch} launch {lnum}: {len(filt)} children built, exactly the launch's filter"
              f"{', in the notebook order' if batch in names['ONE_CORE_BATCHES'] else ''} ({last})")


def y_gate_only_matrix() -> None:
    """BATCH 79 AS THE NOTEBOOK LAUNCHES IT: create_cases.py with the batch's own filter builds ONE child, the clot-free Y gate, and assess_case.main runs
    on that one-child matrix (docket 20261013-2314 report 14: the Y child became the clot reference, deformation_table read its clot height, the
    assessor exited 1 after the 9 h run and wrote no result.json; every earlier Y scenario ran the full 49-child matrix, whose reference is a clot child).
    Clean y_synth data must give result.json, exit 0, READY; a planted wrong split (the rejected network's 0.809042) must give NOT_READY by gate 2 alone.
    The reference rule itself is exercised on literal matrices: a clot child is the reference even when the Y child sorts first, no clot child means
    no reference, and a growth or deformation child with no clot is refused by name."""
    import importlib.util
    root_repo = Path(__file__).resolve().parents[3]
    nb = root_repo / "notebooks" / "AM2020_main_case_colab.ipynb"
    nbs = importlib.util.spec_from_file_location("nbsel_yonly", root_repo / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(nbs)
    nbs.loader.exec_module(nbsel)
    filt = nbsel.notebook_names(nbsel.launch_cell(nb))["BATCHES"][79][0].split()
    assert filt == ["B79_Y_GATE"], filt
    for label, y_options, verdict, failing in (
            ("clean", {}, "READY", []),
            ("wrong split 0.809042", dict(split=0.809042), "NOT_READY", ["g2"])):
        with tempfile.TemporaryDirectory(prefix="am2020-yonly-") as tmp:
            root = build_case(Path(tmp))
            shutil.rmtree(root / "runs")
            done = subprocess.run([sys.executable, "-B", str(root / "scripts" / "create_cases.py")] + filt, capture_output=True, text=True)
            assert done.returncode == 0, (done.stdout + done.stderr)[-600:]
            matrix = json.loads((root / "runs" / "matrix.json").read_text())
            assert [m["child_id"] for m in matrix] == filt, [m["child_id"] for m in matrix]
            assert matrix[0]["clot"].get("shape") == "none" and "height_m" not in matrix[0]["clot"], matrix[0]["clot"]
            (root / "log.Allwmake").write_text(GOOD_BUILD)
            synthesise_child(root / "runs" / filt[0], matrix[0], y_options=y_options)
            code, result = run_assessor(root)             # raises when no result.json: the pre-fix failure
            assert code == 0, f"{label}: assess_case exited {code}"
            assert result["children_total"] == 1 and result["children_admissible"] == 1 and not result["inadmissible"], (label, result["inadmissible"])
            y = result["children"][filt[0]]
            assert y["y_gate_verdict"] == verdict and y["y_gate"]["failing"] == failing, (label, y["y_gate_verdict"], y["y_gate"]["failing"])
            assert result["y_gate"] == {filt[0]: {"verdict": verdict, "failing": failing}}, result["y_gate"]
            d = result["deformation"]                     # the notebook's report cell reads these keys: the schema stays, with no clot height
            assert d["rows"] == [] and d["excluded"] == [] and d["clot_height_m"] is None and d["deforms_visibly"] is False, d
            assert result["growth_vs_flow"]["rows"] == [] and result["growth_vs_flow"]["flow_dependence"]["exponent"] is None
            print(f"   batch 79's one-child matrix, {label}: result.json written, exit 0, {filt[0]} {verdict} {failing}")
    sp = importlib.util.spec_from_file_location("assess_case_yonly", Path(__file__).resolve().parent / "assess_case.py")
    ac = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(ac)
    y = {"child_id": "Y", "series": "s25_ygate", "geometry": {"h_m": 1e-6}, "clot": {"shape": "none"}}
    d1 = {"child_id": "D1", "series": "deformation", "geometry": {"h_m": 2e-6}, "clot": {"shape": "disc", "height_m": 3e-5}}
    g1 = {"child_id": "G1", "series": "growth", "geometry": {"h_m": 2e-6}, "clot": {"shape": "disc", "height_m": 3e-5}}
    assert ac.clot_reference([y], set()) is None
    assert ac.clot_reference([y, d1], set()) is d1, "a clot child must be the reference even when the clot-free child sorts first"
    assert ac.clot_reference([d1, y], set()) is d1
    assert ac.clot_reference([y, d1, g1], {"deformation"}) is g1 and ac.clot_reference([y, g1, d1], {"growth"}) is d1, "own-geometry series are skipped"
    assert ac.clot_reference([y, d1], {"deformation"}) is d1, "only own-geometry clot children: the first clot child"
    for bad_matrix, why in (([y, dict(d1, clot={"shape": "none"})], "deformation child with no clot"),
                            ([g1, dict(d1, geometry={"h_m": 9e-6})], "geometry differs")):
        try:
            ac.clot_reference_refusal(bad_matrix, ac.clot_reference(bad_matrix, set()))
        except ValueError as error:
            print(f"   refused ({why}): {str(error)[:110]}")
        else:
            raise AssertionError(f"{why}: ACCEPTED")
    ac.clot_reference_refusal([y, d1, g1], ac.clot_reference([y, d1, g1], set()))
    # BATCH 80 (verification 29, F1): the free occlusive plug is a clot WITHOUT a height (y_plug.PLUG_KEYS), so it is never the reference, whatever sorts first
    plug = {"child_id": "P", "series": "s25_ys794_plug", "geometry": {"h_m": 1.5e-6}, "clot": {"shape": "occlusive plug", "width_parent_D0": 1.0}}
    assert not ac.carries_reference_clot(plug) and not ac.carries_reference_clot(y) and ac.carries_reference_clot(d1)
    assert ac.clot_reference([plug], set()) is None and ac.clot_reference([plug, y], set()) is None, "a plug-only matrix has no reference"
    assert ac.clot_reference([plug, d1], set()) is d1 and ac.clot_reference([plug, y, d1, g1], set()) is d1, "a plug that sorts first is never the reference"
    try:
        ac.clot_reference_refusal([plug, dict(d1, clot={"shape": "occlusive plug"})], ac.clot_reference([plug], set()))
    except ValueError as error:
        print(f"   refused (a deformation child whose clot is a plug): {str(error)[:110]}")
    else:
        raise AssertionError("a deformation child with a plug clot: ACCEPTED")
    ac.clot_reference_refusal([plug, y], None)


def s19_source_errors_are_case_relative() -> None:
    """THE REPORT NAMES THE CHILD, NOT WHERE IT WAS UNPACKED (case-engineer 31).

    s19_report writes the exception a reader raised (g4_source_error, n_cells_source_error). free_shell_timeseries.read_surface_field_value puts the case path it was
    given into the message, so, when numpy imports, the same returned run reported twice differed in the temporary directory's name (the release of BATCH 80 stopped
    there: theta_native_grades_identically, 38 children). Without numpy the text is `No module named 'numpy'` and nothing shows. The reader is stubbed here with the same
    message so the test does not depend on the interpreter; the same case is reported from two different directories and the two reports must be equal, with no
    directory of the run in either."""
    import importlib.util
    import types
    sp = importlib.util.spec_from_file_location("assess_case_relerr", Path(__file__).resolve().parent / "assess_case.py")
    ac = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(ac)
    stub = types.ModuleType("free_shell_timeseries")
    stub.Q0_REF_M3_S, stub.Q0_REF_DP = 1.0, 1.0

    def read_surface_field_value(case, name, column):
        raise FileNotFoundError(f"{case}: no postProcessing/{name}/<t>/surfaceFieldValue.dat")
    stub.read_surface_field_value = read_surface_field_value
    kept = sys.modules.get("free_shell_timeseries")
    sys.modules["free_shell_timeseries"] = stub
    try:
        seen = []
        for _ in range(2):
            with tempfile.TemporaryDirectory(prefix="am2020-main-") as t:
                case = Path(t) / "runs" / "C1"
                (case / "0").mkdir(parents=True)
                (case / "0" / "p").write_text("inlet\n{\n    type fixedValue;\n    value uniform 10;\n}\n")
                report = ac.s19_report("", {"s19": {}}, case)
                err = report["g4_source_error"]
                assert t not in err and str(case) not in err, f"the report carries the run's directory: {err}"
                seen.append(err)
                # any exception that names a file under the case (the n_cells reader's open), by the path as given and as resolved
                for named in (case / "constant" / "polyMesh" / "owner", case.resolve() / "constant" / "polyMesh" / "owner"):
                    text = ac.case_relative_error(OSError(f"cannot read {named}"), case)
                    assert text == "OSError('cannot read C1/constant/polyMesh/owner')", text
                assert ac.case_relative_error(ValueError("no path here"), case) == repr(ValueError("no path here"))
                assert ac.case_relative_error(ValueError(f"under {case.resolve()}/x"), None) == repr(ValueError(f"under {case.resolve()}/x")), "case None: the text is unchanged"
        assert seen[0] == seen[1] == "FileNotFoundError('C1: no postProcessing/inletFlux/<t>/surfaceFieldValue.dat')", seen
    finally:
        if kept is None:
            sys.modules.pop("free_shell_timeseries", None)
        else:
            sys.modules["free_shell_timeseries"] = kept


def y_launch_trees() -> None:
    """THE LAUNCH TREES AS THE NOTEBOOK BUILDS THEM (verification 29, F1): each Colab launch runs create_cases.py with ITS OWN filter and Allrun ends with assess_case.py on that
    tree, not on the full 55-child matrix the other scenarios score (whose clot reference is an earlier channel disc). BATCH 80 launch 1 and launch 2, BATCH 81 launch 1 and launch 2
    (the two plug chains, STAGED), BATCH 82 launch 1 and launch 2 (the confirming restart test, VOID) and BATCH 83 launch 1 and launch 2 (its corrected retest, the default) are read from the notebook with the selector's parser. Each tree gets every child synthesised as a clean returned run,
    and assess_case.main must exit 0, write result.json, and carry the y_gate and y_rt blocks; a plug child that wrote no full write adds NO y_plug summary (status NO_WRITES). Before the fix a plug became the clot reference and deformation_table read its
    missing height_m: KeyError, no result.json, INVALID / NO_ASSESSOR_RESULT."""
    import importlib.util
    root_repo = Path(__file__).resolve().parents[3]
    nbs = importlib.util.spec_from_file_location("nbsel_launch", root_repo / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(nbs)
    nbs.loader.exec_module(nbsel)
    names = nbsel.notebook_names(nbsel.launch_cell(root_repo / "notebooks" / "AM2020_main_case_colab.ipynb"))
    trees = {"BATCH 80 launch 1": names["LAUNCHES"][80][1][0].split(), "BATCH 80 launch 2": names["LAUNCHES"][80][2][0].split(), "BATCH 81 launch 1": names["LAUNCHES"][81][1][0].split(), "BATCH 81 launch 2": names["LAUNCHES"][81][2][0].split(),
             "BATCH 82 launch 1": names["LAUNCHES"][82][1][0].split(), "BATCH 82 launch 2": names["LAUNCHES"][82][2][0].split(),
             "BATCH 83 launch 1": names["LAUNCHES"][83][1][0].split(), "BATCH 83 launch 2": names["LAUNCHES"][83][2][0].split()}
    assert trees["BATCH 80 launch 1"] == ["Y80_YS794_FLOW", "Y80_YS850_FLOW", "Y80_RT_A", "Y80_RT_B"] and trees["BATCH 80 launch 2"] == ["Y80_RT_B"], trees
    assert trees["BATCH 81 launch 1"] == ["Y81_YS794_PLUG"] and trees["BATCH 81 launch 2"] == ["Y81_YS850_PLUG"], trees
    assert trees["BATCH 82 launch 1"] == ["Y80_RT86_B"] and trees["BATCH 82 launch 2"] == ["Y80_RT86_B"], trees
    assert trees["BATCH 83 launch 1"] == ["Y80_RT86_B", "Y80_RT_A"] and trees["BATCH 83 launch 2"] == ["Y80_RT86_B"], trees       # the continuous arm and leg 1 in ONE launch, in the generator's matrix order
    for label, filt in trees.items():
        with tempfile.TemporaryDirectory(prefix="am2020-ylaunch-") as tmp:
            root = build_case(Path(tmp))
            shutil.rmtree(root / "runs")
            done = subprocess.run([sys.executable, "-B", str(root / "scripts" / "create_cases.py")] + filt, capture_output=True, text=True)
            assert done.returncode == 0, (done.stdout + done.stderr)[-600:]
            matrix = json.loads((root / "runs" / "matrix.json").read_text())
            assert sorted(m["child_id"] for m in matrix) == sorted(filt), (label, [m["child_id"] for m in matrix])
            (root / "log.Allwmake").write_text(GOOD_BUILD)
            for spec in matrix:
                synthesise_child(root / "runs" / spec["child_id"], spec)
            code, result = run_assessor(root)            # raises when no result.json: the pre-fix failure
            assert code == 0, f"{label}: assess_case exited {code}"
            assert "y_gate" in result and "y_rt" in result, (label, sorted(result)[:40])
            assert result["children_total"] == len(filt), (label, result["children_total"])
            gates = {c: v["verdict"] for c, v in result["y_gate"].items()}
            assert all(c.endswith("_FLOW") for c in gates) and sorted(gates) == sorted(f for f in filt if f.endswith("_FLOW")), (label, gates)
            assert all(v == "READY" for v in gates.values()), (label, result["y_gate"])
            assert "y_plug" not in result, (label, "a plug child with no full write must not add a y_plug summary", result.get("y_plug"))
            rt = [(e["pair_id"], e["status"]) for e in result["y_rt"]]
            assert result["deformation"]["rows"] == [] and result["deformation"]["clot_height_m"] is None, result["deformation"]
            print(f"   {label}: {filt} -> exit 0, result.json, y_gate {gates}, y_rt {rt}, {result['children_admissible']}/{result['children_total']} admissible")


def y_plug_chain_scenarios() -> None:
    """BATCH 81'S TWO CHAINS, each of two Colab sessions, END TO END ON RETURNED CASES (case-engineer 28b; the plug assessor, scripts/y_gate/y_plug_assess.py, and its CLI scripts/y_plug_chain.py).
    For each plug child (Y81_YS794_PLUG, then Y81_YS850_PLUG), generated by the notebook's own launch filter, a returned case of SESSION 1 (0/ and full writes 1..30 ms, then a
    writeNow at 30.41 ms: not write-aligned) and of SESSION 2 (restart.json, the restart point, then the writes to 4 ms past t_c + 2 tau_A) is laid out from physics 24's STUCK law on the
    real f = 2 mesh (y_plug_synth: a rigid shift of the C1 plug; the written fields as the solver writes them). Expected, each seen:
      session 1 alone                  y_plug_chain.py exit 3 (NOT_READABLE_YET: the 2 tau_A read lies past the session), and assess_case.y_plug_session says so
      session 2 alone                  assess_case.y_plug_session CHAIN_NEEDED (a fragment gives no verdict)
      the 2-session chain              exit 0, VERDICT STUCK (the model's R = exp(-tau_A/tau) = 0.37 <= 0.5), final, sessions 2, a merged series on the 1 ms grid with the restart point once
      a cold second session            exit 1, CHAIN_REFUSED (it repeats the chain from t = 0)
      the chain with a write removed   exit 1, CHAIN_REFUSED (a gap)
      the chain in swapped order       exit 1, CHAIN_REFUSED
    Pure python (no numpy): the same under both interpreters."""
    import importlib.util
    here = Path(__file__).resolve().parent
    sys.path.insert(0, str(here / "y_gate"))
    sys.path.insert(0, str(here))
    import y_plug_assess as PA
    import y_plug_synth as PS
    controls_path = here.parent / "constant" / "mainCaseControls.json"
    params = json.loads(controls_path.read_text())["y_plug_verdict"]
    chain_cli = here / "y_plug_chain.py"

    def cli(*dirs):
        done = subprocess.run([sys.executable, "-B", str(chain_cli), *map(str, dirs), "--controls", str(controls_path)], capture_output=True, text=True)
        try:
            out = json.loads(done.stdout)
        except ValueError:
            raise AssertionError(f"y_plug_chain.py printed no JSON: {(done.stdout + done.stderr)[-400:]}")
        return done.returncode, out
    for tag, child in (("YS794", "Y81_YS794_PLUG"), ("YS850", "Y81_YS850_PLUG")):
        with tempfile.TemporaryDirectory(prefix="am2020-ychain-") as tmp:
            tmp = Path(tmp)
            root = build_case(tmp)
            shutil.rmtree(root / "runs")
            done = subprocess.run([sys.executable, "-B", str(root / "scripts" / "create_cases.py"), child], capture_output=True, text=True)
            assert done.returncode == 0, (done.stdout + done.stderr)[-600:]
            tpl = root / "runs" / child
            spec = json.loads((tpl / "child.json").read_text())
            mesh = PS.Mesh(tag, spec)
            facts = PS.facts_for(tag)
            m = PS.model_numbers(tag, "mesh", "p35_75", 1.0)               # physics 35's lumped model of the 75% plug (design rev. 2.2 A1), mesh film
            tau_a = facts["lam"] * facts["D0"] / m["V0"] + facts["tau_v"]
            k_end = int(math.ceil((m["t_c"] + 2.0 * tau_a + 0.004) / 1e-3))
            disp_at = PS.model_displacement(m)
            rate_at = PS.model_rate(m)
            r_zero = PS.plug_r(mesh, 0.0)
            join_k, join_dt = 30, 4.1e-4
            # FAIL 6 (rev. 2.2.2): the section S read from the case's own polyMesh, and the fluxes PLANTED on it (a correct STUCK: the plug's relative flux is the Darcy seepage f = 3.4e-3 Q0,
            # the skeleton moves at the model rate; no gap). The gap variant drains the -y wall row and lets a 0.02 Q0 flux through it from the restart point on.
            _stub = tmp / "stub"
            PS.place_polymesh(_stub, mesh)
            sec = PA.read_poly_section(_stub, mesh.D0, mesh.depth, mesh.xt * mesh.D0, mesh.x, mesh.y)

            def write_for(t, idx, gap=False):
                r = PS.plug_r(mesh, disp_at(t) / mesh.D0)
                if gap:
                    for cc in (sec["own"][0], sec["nei"][0]):
                        r[cc] = 0.0
                phi, sown = PS.planted_section(sec, sec["n_internal"], 3.4e-3 * facts["q0"], vs_ms=rate_at(t), wall_rows=8, vs_wall_ms=rate_at(t), gap={0: 0.02 * facts["q0"]} if gap else None)
                return {"t": t, "r": r, "index": idx, "phi": phi, "phi_skel_own": sown}
            w1 = [write_for(k * 1e-3, k) for k in range(1, join_k + 1)]
            t_join = join_k * 1e-3 + join_dt
            w1.append(write_for(t_join, join_k + 1))
            s1 = PS.write_session(tmp / "s1", tpl, mesh, w1, zero_r=r_zero)
            jname = PS.time_name(t_join)
            w2 = [dict(w1[-1])] + [write_for(k * 1e-3, k + 2) for k in range(join_k + 1, k_end + 1)]
            s2 = PS.write_session(tmp / "s2", tpl, mesh, w2, zero_r=r_zero, restart=PS.restart_record(s1, jname, w1[-1]["index"]))
            w2g = [dict(w1[-1])] + [write_for(k * 1e-3, k + 2, gap=True) for k in range(join_k + 1, k_end + 1)]
            s2g = PS.write_session(tmp / "s2_gapflux", tpl, mesh, w2g, zero_r=r_zero, restart=PS.restart_record(s1, jname, w1[-1]["index"]))
            # session 1 alone: not yet readable
            rc, out = cli(s1)
            assert rc == 3 and out["status"] == "NOT_READABLE_YET", (tag, "session 1 alone", rc, out.get("status"), out.get("why"))
            sess = PA.assess_case_dirs([s1], spec, params, texts=[""], labels=["s1"])
            assert sess["status"] == "NOT_READABLE_YET", (tag, sess["status"])
            # session 2 alone: assess_case says it needs the chain
            spec_ac = importlib.util.spec_from_file_location("assess_case_ychain", here / "assess_case.py")
            ac = importlib.util.module_from_spec(spec_ac)
            spec_ac.loader.exec_module(ac)
            frag = ac.y_plug_session(s2, spec, json.loads(controls_path.read_text()), "")
            assert frag["status"] == "CHAIN_NEEDED" and frag["verdict"] is None, (tag, frag)
            # the chain
            rc, out = cli(s1, s2)
            assert rc == 0 and out["status"] == "VERDICT" and out["verdict"] == "STUCK" and out["final"] and out["sessions"] == 2, (tag, rc, out.get("status"), out.get("verdict"), out.get("why"))
            # the STUCK law is laid on BOTH meshes; the YS794 chain is predicted STUCK (agrees), the YS850 chain SQUEEZE (a STUCK there DISAGREES with its prediction and the record says so)
            assert out["predicted"] == {"YS794": "STUCK", "YS850": "SQUEEZE"}[tag] and out["agrees_with_prediction"] is (tag == "YS794"), (tag, out.get("agrees_with_prediction"), out.get("predicted"))
            # FAIL 6 on the planted section: silent at every valid post-contact write (Q_np/Q0 = the planted wall-row fluxes only), and the reading names it
            f6 = out["fail"]["F6_bypass"]
            assert f6["fired"] is False and f6["evaluated"] > 40 and f6["invalid_writes"] == 0 and f6["max_bypass"] < 5e-4 and "F6_bypass" not in out["fired"], (tag, out["fired"], f6)       # (F3 fires on this fixture: a rigid shift does not conserve the content; the assessor check conserves it)
            assert out["film_branch"] == "mesh film" and out["record_complete"] is False, (tag, out.get("film_branch"), out.get("record_complete"))
            if tag == "YS794":
                assert out["reading"].startswith("STUCK as predicted; FAIL 6 silent at"), out["reading"]
            else:
                assert out["reading"].startswith("STUCK against the prediction SQUEEZE: FALSIFIES physics 19") and "Q_np <= 0.005 Q0" in out["reading"], out["reading"]
            # the SAME chain with a 0.02 Q0 flux through a drained wall row from the restart point on: FAIL 6 FIRES, the verdict does not change, the reading says the run is not a clean test
            rc, outg = cli(s1, s2g)
            assert rc == 0 and outg["verdict"] == "STUCK" and outg["fail"]["F6_bypass"]["fired"] is True and outg["fail"]["F6_bypass"]["at_t"] > t_join, (tag, rc, outg["fail"]["F6_bypass"])
            assert "F6_bypass" in outg["fired"] and "BUT FAIL 6 FIRED" in outg["reading"] and "as predicted" not in outg["reading"] and "FALSIFIES" not in outg["reading"], outg["reading"]
            assert 0.02 < outg["fail"]["F6_bypass"]["max_bypass"] < 0.026, outg["fail"]["F6_bypass"]
            res = PA.assess_case_dirs([s1, s2], spec, params)
            ts = res["series_columns"]["t"]
            assert all(abs((b - a) - 1e-3) < 1e-9 for a, b in zip(ts, ts[1:])) and ts[0] == 0.0 and len(ts) == len(set(ts)), (tag, ts[28:34])
            R = out["reads"][0]["R"]
            assert abs(R - math.exp(-tau_a / m["tau"])) < 0.05, (tag, R, math.exp(-tau_a / m["tau"]))
            # refusals
            shutil.copytree(s2, tmp / "s2_cold")
            (tmp / "s2_cold" / "restart.json").unlink()
            rc, out = cli(s1, tmp / "s2_cold")
            assert rc == 1 and out["status"] == "CHAIN_REFUSED" and "cold start" in out["why"], (tag, rc, out.get("status"), out.get("why"))
            shutil.copytree(s2, tmp / "s2_gap")
            shutil.rmtree(tmp / "s2_gap" / PS.time_name(0.034))
            rc, out = cli(s1, tmp / "s2_gap")
            assert rc == 1 and out["status"] == "CHAIN_REFUSED" and "gap" in out["why"], (tag, rc, out.get("status"), out.get("why"))
            rc, out = cli(s2, s1)
            assert rc == 1 and out["status"] == "CHAIN_REFUSED", (tag, rc, out.get("status"))
            print(f"   {child}: 2-session chain of the 75% plug ({len(w1)} + {len(w2)} writes, join at {t_join:.5f} s) -> exit 0, VERDICT STUCK final, R {R:.3f} (model {math.exp(-tau_a / m['tau']):.3f}), FAIL 6 silent at {f6['evaluated']} writes "
                  f"(a 0.02 Q0 drained-row gap fires it: Q_np/Q0 {outg['fail']['F6_bypass']['max_bypass']:.4f}); session 1 alone exit 3, session 2 alone CHAIN_NEEDED, a cold second session / a gap / swapped sessions exit 1 CHAIN_REFUSED")


def reference_library_wiring() -> None:
    """The reference-library arm (S22 arm A0 and S23 arm (1')), offline: the notebook's pins and
    batch table agree with the generator's solver_library children, the build script's two release
    pins are still unique, and the runner's start-of-session check refuses what child.env would
    refuse after a whole session (each case seen both ways)."""
    import ast
    import importlib.util
    root = Path(__file__).resolve().parents[3]
    spec = importlib.util.spec_from_file_location("nbsel", root / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(nbsel)
    text = nbsel.source_of(root / "notebooks" / "AM2020_main_case_colab.ipynb")
    batch, batches = nbsel.parse(text)
    # the default is the newest entry (BATCH 86, the wide clot, at this release; BATCH 85 is RETIRED, release cc301b39), read from the notebook, never spelt: a spelt 83 went stale
    # when BATCH 84 was added and stopped the S26 release. BATCH 81 (the plug chains) stays STAGED: built and checked, but never selectable
    # as the default (check_notebook_batch_selector.STAGED)
    assert batch == max(batches) == max(b for b in batches if b not in nbsel.STAGED) and nbsel.STAGED == (81,), (batch, max(batches), nbsel.STAGED)
    assert nbsel.check_default_batch(text) == (batch, batches)
    # the build script re-pins by exactly these two patterns; a second match would break the release
    assert len(re.findall(r"EXPECTED_REPO_DIGEST = '[0-9a-f]{64}'", text)) == 1
    assert len(re.findall(r"EXPECTED_TAG = 'digest-[0-9a-f]{12}'", text)) == 1
    pins = dict(re.findall(r"^(P2PRIME_TAG|P2PRIME_REPO_DIGEST|S22REF_TAG|S22REF_REPO_DIGEST|BASELINE_TAG|BASELINE_REPO_DIGEST|S26REF_TAG|S26REF_REPO_DIGEST|S36REF_TAG|S36REF_REPO_DIGEST) = '([^']+)'", text, re.M))
    assert set(pins) == {"P2PRIME_TAG", "P2PRIME_REPO_DIGEST", "S22REF_TAG", "S22REF_REPO_DIGEST", "BASELINE_TAG", "BASELINE_REPO_DIGEST", "S26REF_TAG", "S26REF_REPO_DIGEST", "S36REF_TAG", "S36REF_REPO_DIGEST"}, pins
    for t, d in (("P2PRIME_TAG", "P2PRIME_REPO_DIGEST"), ("S22REF_TAG", "S22REF_REPO_DIGEST"), ("BASELINE_TAG", "BASELINE_REPO_DIGEST"), ("S26REF_TAG", "S26REF_REPO_DIGEST"), ("S36REF_TAG", "S36REF_REPO_DIGEST")):
        assert re.fullmatch(r"[0-9a-f]{64}", pins[d]) and pins[t] == "digest-" + pins[d][:12], (t, pins[t], pins[d])
    assert pins["S22REF_TAG"] == "digest-442b95afaec8", "BATCH 72's reference is the S22 release (design section 7)"
    # BATCH 76 launch 1's reference is the release BEFORE S25, release-e2a57db1 (RESEARCH_STATE: tags digest-6758ccf99eb4 and release-e2a57db1); the release build re-pins EXPECTED_* only
    assert pins["BASELINE_TAG"] == "digest-6758ccf99eb4", "BATCH 76's baseline is release-e2a57db1 (S25 design section 7)"
    # the S26 release pin (release-126d7e91, tag digest-63ebce1105e6; BATCH 85's S3 control, design 2026-10-18-S26.1 rev. 2.2) stays in the notebook as an INERT constant after BATCH 85's retirement
    # (release cc301b39; case-engineer C1 choice 2): no live batch names it (REFERENCE_LIBRARY_BY_BATCH below has no 85), the release build re-pins EXPECTED_* only
    assert pins["S26REF_TAG"] == "digest-63ebce1105e6" and pins["S26REF_REPO_DIGEST"] == "63ebce1105e65344d1cb586c9e494678c14776916bb10e2368795449ebe30271", "the s26 library pin is release-126d7e91"
    # BATCH 95 (S37 run 1): the shipped arms run release ee3551ab (the S36 release, tag digest-432d150d213f), design 2026-11-21-S37 rev. 2 section 7; the release build re-pins EXPECTED_* only
    assert pins["S36REF_TAG"] == "digest-432d150d213f" and pins["S36REF_REPO_DIGEST"] == "432d150d213ff5f7d1deb4cca922353a4b5461eb0d2463ba6191815bd5a33e44", "the s36 library pin is release ee3551ab"
    table = re.search(r"(?s)REFERENCE_LIBRARY_BY_BATCH = (\{.*?\n\})", text).group(1)
    assert "P2PRIME_TAG" in table and "S22REF_TAG" in table and "BASELINE_TAG" in table and "S36REF_TAG" in table and "S26REF_TAG" not in table, "the s26 library is named by no live batch (BATCH 85 is retired)"
    flags = dict(re.findall(r"(\d+): \('(\w+)', \w+, \w+, '(--[\w-]+)'", table) and
                 [(b, f"{n}|{fl}") for b, n, fl in re.findall(r"(\d+): \('(\w+)', \w+, \w+, '(--[\w-]+)'", table)])
    assert flags == {"71": "p2prime|--p2prime-solver", "72": "s22|--s22-solver", "76": "baseline|--baseline-solver", "78": "baseline|--baseline-solver", "95": "s36|--s36-solver", "96": "s36|--s36-solver"}, flags
    # the runner's functions, executed from source
    runner_src = (CASE / "scripts" / "run_main_case_colab.py").read_text()
    ns = {"json": json, "Path": Path}
    want = {"REFERENCE_LIBRARIES", "reference_libraries_needed", "check_reference_libraries"}
    for node in ast.parse(runner_src).body:
        name = getattr(node, "name", None) or (
            node.targets[0].id if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) else None)
        if name in want:
            exec(compile(ast.Module([node], []), "runner", "exec"), ns)
    assert set(ns) >= want | {"json", "Path"}
    controls = CASE / "constant" / "mainCaseControls.json"
    need, check = ns["reference_libraries_needed"], ns["check_reference_libraries"]
    for b, (name, flag) in {71: ("p2prime", "--p2prime-solver"), 72: ("s22", "--s22-solver")}.items():
        assert need(batches[b], controls) == {name}, (b, need(batches[b], controls))
        assert ns["REFERENCE_LIBRARIES"][name][4] == flag.lstrip("-").replace("-", "_")
    # rev. 4.1: BATCH 69 selects em78_id, xu5_id and fsf_G4_kxu_nor3_40, which are pinned to the S22 library, so a
    # session of it needs --s22-solver (the runner refuses it at the START otherwise); BATCH 72's selection is
    # unchanged. The notebook's table gives the library to BATCH 71 and 72 only.
    assert need(batches[69], controls) == {"s22"}, need(batches[69], controls)
    # the generator's child.env library and the runner's variable are one name
    var_of = {n: v[0] for n, v in ns["REFERENCE_LIBRARIES"].items()}
    gsrc = (CASE / "scripts" / "create_cases.py").read_text()
    for n, v in var_of.items():
        assert f'"{n}": ("{v}",' in gsrc, (n, v)

    def refused(needed, given, why):
        try:
            check(needed, given)
        except RuntimeError as error:
            assert why in str(error), (why, str(error))
            return
        raise AssertionError(f"accepted: {needed} {given}")
    check(need(batches[72], controls), {"p2prime": "", "s22": "/x"})
    check(need(batches[71], controls), {"p2prime": "/x", "s22": ""})
    refused(need(batches[72], controls), {"p2prime": "", "s22": ""}, "--s22-solver was not passed")
    refused(need(batches[71], controls), {"p2prime": "", "s22": ""}, "--p2prime-solver was not passed")
    refused(need(batches[72], controls), {"p2prime": "/x", "s22": "/y"}, "built for nothing")
    refused(need(batches[71], controls), {"p2prime": "/x", "s22": "/y"}, "built for nothing")
    refused({"p3"}, {"p3": "/x"}, "cannot build")
    # BATCH 72 is TWO sessions (2026-10-08): launch 1 = (1)+(1') names solver_library s22 and clones the S22
    # library; launch 2 = (2)+(3) names none and must pass nothing (the runner refuses a library built for
    # nothing). The rule is the notebook's REFERENCE_LIBRARY_BY_LAUNCH, keyed by (batch, launch); here each
    # launch's children are read against the controls, and EACH launch's exact runner argv (built by the
    # notebook's own launch_plan / library_args / runner_argv, executed from its source) is parsed by the
    # runner's own argparse and accepted by its own start-of-session check.
    cell = nbsel.launch_cell(root / "notebooks" / "AM2020_main_case_colab.ipynb")
    records = nbsel.check_launches(cell, controls, 72)
    by = {(r["batch"], r["launch"]): r for r in records if r.get("variant", "cold") == "cold"}
    by_restart = {(r["batch"], r["launch"]): r for r in records if r.get("variant") == "restart"}
    assert {(71, 1), (72, 1), (72, 2)} <= set(by), sorted(by)
    assert by[(72, 1)]["children"] == ["S23v_G4_r3", "S23v_G4_r3_S22"], by[(72, 1)]["children"]
    assert by[(72, 2)]["children"] == ["S23v_G4_nor3", "S23v_G40"], by[(72, 2)]["children"]
    assert need(" ".join(by[(72, 1)]["children"]), controls) == {"s22"}
    assert need(" ".join(by[(72, 2)]["children"]), controls) == set(), need(" ".join(by[(72, 2)]["children"]), controls)
    assert by[(72, 1)]["library_passed"] == ["s22"] and by[(72, 2)]["library_passed"] == [], (by[(72, 1)], by[(72, 2)])
    assert by[(71, 1)]["library_passed"] == ["p2prime"], by[(71, 1)]
    # BATCH 73 is ONE session (no launch 2): it names no solver_library, so it clones nothing and passes no flag
    assert [k for k in by if k[0] == 73] == [(73, 1)], sorted(by)
    assert by[(73, 1)]["children"] == ["P73_G4_r3_40", "P73_G40_40"], by[(73, 1)]["children"]
    assert need(" ".join(by[(73, 1)]["children"]), controls) == set(), need(" ".join(by[(73, 1)]["children"]), controls)
    assert by[(73, 1)]["library_passed"] == [] and "--s22-solver" not in by[(73, 1)]["argv"] and "--p2prime-solver" not in by[(73, 1)]["argv"]
    refused(need(" ".join(by[(73, 1)]["children"]), controls), {"p2prime": "", "s22": "/x"}, "built for nothing")
    check(need(" ".join(by[(73, 1)]["children"]), controls), {"p2prime": "", "s22": ""})
    # BATCH 74 (D74) is ONE session of ONE child (no launch 2): it names no solver_library, so it clones nothing and passes no flag
    assert [k for k in by if k[0] == 74] == [(74, 1)], sorted(by)
    assert by[(74, 1)]["children"] == ["D74_refI"], by[(74, 1)]["children"]
    assert need("D74_refI", controls) == set(), need("D74_refI", controls)
    assert by[(74, 1)]["library_passed"] == [] and "--s22-solver" not in by[(74, 1)]["argv"] and "--p2prime-solver" not in by[(74, 1)]["argv"]
    refused(need("D74_refI", controls), {"p2prime": "", "s22": "/x"}, "built for nothing")
    check(need("D74_refI", controls), {"p2prime": "", "s22": ""})
    # BATCH 75 (D75) is likewise ONE session of ONE child: no solver_library, nothing cloned, no flag passed
    assert [k for k in by if k[0] == 75] == [(75, 1)], sorted(by)
    assert by[(75, 1)]["children"] == ["D75_refI"], by[(75, 1)]["children"]
    assert need("D75_refI", controls) == set(), need("D75_refI", controls)
    assert by[(75, 1)]["library_passed"] == [] and "--s22-solver" not in by[(75, 1)]["argv"] and "--p2prime-solver" not in by[(75, 1)]["argv"]
    refused(need("D75_refI", controls), {"p2prime": "", "s22": "/x"}, "built for nothing")
    check(need("D75_refI", controls), {"p2prime": "", "s22": ""})
    # BATCH 76 (S25 verification) is THREE sessions on the 1-core runtime: only launch 1 (B76_OFF_A, solver_library baseline) clones the baseline release and passes --baseline-solver;
    # none passes --mkl-cbwr (design section 12.1: no CNR pin), each passes --mkl-threads 1
    assert [k for k in by if k[0] == 76] == [(76, 1), (76, 2), (76, 3)], sorted(by)
    assert by[(76, 1)]["children"] == ["B76_OFF_A"] and by[(76, 2)]["children"] == ["B76_OFF_B"], (by[(76, 1)]["children"], by[(76, 2)]["children"])
    assert by[(76, 3)]["children"] == ["RT_P73_A", "RT_P73_B", "RT_5a_A", "RT_5a_B", "S25_5a_tan", "S25_5a_tan_half"], by[(76, 3)]["children"]
    assert need("B76_OFF_A", controls) == {"baseline"} and need("B76_OFF_B", controls) == set() and need(" ".join(by[(76, 3)]["children"]), controls) == set()
    assert [by[(76, n)]["library_passed"] for n in (1, 2, 3)] == [["baseline"], [], []]
    for n in (1, 2, 3):
        a = by[(76, n)]["argv"]
        assert "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1", (n, a)
        assert ("--baseline-solver" in a) == (n == 1) and "--s22-solver" not in a and "--p2prime-solver" not in a, (n, a)
    refused(need("B76_OFF_A", controls), {"p2prime": "", "s22": "", "baseline": ""}, "--baseline-solver was not passed")
    refused(need("B76_OFF_B", controls), {"p2prime": "", "s22": "", "baseline": "/x"}, "built for nothing")
    check(need("B76_OFF_A", controls), {"p2prime": "", "s22": "", "baseline": "/x"})
    # BATCH 78 (S25.1 re-check) is ONE session on the 1-core runtime (no launch 2): B78_OFF_A names solver_library baseline, so the one launch clones the baseline release and passes --baseline-solver;
    # it passes --mkl-threads 1 and no --mkl-cbwr; its children are the notebook's session in the generator's matrix order (both arms of every pair in it)
    assert [k for k in by if k[0] == 78] == [(78, 1)], sorted(by)
    assert by[(78, 1)]["children"] == ["B78_OFF_A", "B78_OFF_B", "B78_CTL_1", "B78_CTL_2", "B78_RT_5a_A", "B78_RT_5a_B"], by[(78, 1)]["children"]
    assert need(" ".join(by[(78, 1)]["children"]), controls) == {"baseline"} and need("B78_OFF_B B78_CTL_1 B78_CTL_2 B78_RT_5a_A B78_RT_5a_B", controls) == set()
    assert by[(78, 1)]["library_passed"] == ["baseline"]
    a78 = by[(78, 1)]["argv"]
    assert "--mkl-cbwr" not in a78 and a78[a78.index("--mkl-threads") + 1] == "1" and "--baseline-solver" in a78 and "--s22-solver" not in a78 and "--p2prime-solver" not in a78, a78
    refused(need(" ".join(by[(78, 1)]["children"]), controls), {"p2prime": "", "s22": "", "baseline": ""}, "--baseline-solver was not passed")
    check(need(" ".join(by[(78, 1)]["children"]), controls), {"p2prime": "", "s22": "", "baseline": "/x"})
    # BATCH 79 (the Y-bifurcation gate) is ONE session, ONE child, on the 1-core runtime, and clones NO reference library (it runs on the package's S25.1 build): --mkl-threads 1, no --mkl-cbwr, no library flag
    assert [k for k in by if k[0] == 79] == [(79, 1)], sorted(by)
    assert by[(79, 1)]["children"] == ["B79_Y_GATE"], by[(79, 1)]["children"]
    assert need("B79_Y_GATE", controls) == set() and by[(79, 1)]["library_passed"] == []
    a79 = by[(79, 1)]["argv"]
    assert "--mkl-cbwr" not in a79 and a79[a79.index("--mkl-threads") + 1] == "1" and not any(f in a79 for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver")), a79
    refused(need("B79_Y_GATE", controls), {"p2prime": "", "s22": "", "baseline": "/x"}, "built for nothing")
    # BATCH 80 (the symmetric Y: two flow gates and the restart pair) is ONE session of 4 children (launch 1) and a SECOND runner invocation (launch 2: Y80_RT_B's leg 2 alone, restarted
    # from launch 1's tarball). Both are on the 1-core runtime and clone NO reference library: --mkl-threads 1, no --mkl-cbwr, no library flag. Y80_RT_B is the one child in two launches by
    # design (RESTART_LAUNCHES); the matrix order of launch 1 is the run order (A before B).
    assert [k for k in by if k[0] == 80] == [(80, 1), (80, 2)], sorted(by)
    assert by[(80, 1)]["children"] == ["Y80_YS794_FLOW", "Y80_YS850_FLOW", "Y80_RT_A", "Y80_RT_B"], by[(80, 1)]["children"]
    assert by[(80, 2)]["children"] == ["Y80_RT_B"], by[(80, 2)]["children"]
    for _n in (1, 2):
        assert need(" ".join(by[(80, _n)]["children"]), controls) == set() and by[(80, _n)]["library_passed"] == [], _n
        _a80 = by[(80, _n)]["argv"]
        assert "--mkl-cbwr" not in _a80 and _a80[_a80.index("--mkl-threads") + 1] == "1" and not any(f in _a80 for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver")), (_n, _a80)
        assert ("Y80_RT_B" in _a80[_a80.index("--only") + 1].split()) and (_n == 1 or _a80[_a80.index("--only") + 1] == "Y80_RT_B"), (_n, _a80)
    assert any("restarted from" in _l and "--restart-from" in _l for _l in by[(80, 2)]["printed"]) and not any("restarted from" in _l for _l in by[(80, 1)]["printed"]), "launch 2 is the restart, launch 1 a cold start"
    refused(need("Y80_RT_B", controls), {"p2prime": "", "s22": "", "baseline": "/x"}, "built for nothing")
    check(need("Y80_RT_B", controls), {"p2prime": "", "s22": "", "baseline": ""})
    # BATCH 82 (the confirming restart test, case-engineer 33): the same two-launch shape as BATCH 80 for ONE child. Launch 1 is a cold start (leg 1 stops after step 86), launch 2 a SECOND runner invocation
    # restarted from launch 1's tarball (leg 2, stops after step 105); both on the 1-core runtime, no reference library, --mkl-threads 1, no --mkl-cbwr; Y80_RT86_B is the one child in two launches by design (RESTART_LAUNCHES)
    assert [k for k in by if k[0] == 82] == [(82, 1), (82, 2)], sorted(by)
    assert by[(82, 1)]["children"] == ["Y80_RT86_B"] and by[(82, 2)]["children"] == ["Y80_RT86_B"], (by[(82, 1)]["children"], by[(82, 2)]["children"])
    for _n in (1, 2):
        assert need("Y80_RT86_B", controls) == set() and by[(82, _n)]["library_passed"] == [], _n
        _a82 = by[(82, _n)]["argv"]
        assert "--mkl-cbwr" not in _a82 and _a82[_a82.index("--mkl-threads") + 1] == "1" and not any(f in _a82 for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver")), (_n, _a82)
        assert _a82[_a82.index("--only") + 1] == "Y80_RT86_B", (_n, _a82)
    assert any("restarted from" in _l and "--restart-from" in _l for _l in by[(82, 2)]["printed"]) and not any("restarted from" in _l for _l in by[(82, 1)]["printed"]), "BATCH 82 launch 2 is the restart, launch 1 a cold start"
    assert any("stops after step 86" in _l for _l in by[(82, 1)]["printed"]) and any("stops after step 105" in _l for _l in by[(82, 2)]["printed"]), "BATCH 82 prints the two stops"
    refused(need("Y80_RT86_B", controls), {"p2prime": "", "s22": "", "baseline": "/x"}, "built for nothing")
    check(need("Y80_RT86_B", controls), {"p2prime": "", "s22": "", "baseline": ""})
    # BATCH 83 (the corrected restart retest, case-engineer 36): launch 1 = the continuous arm Y80_RT_A AND Y80_RT86_B's leg 1 in ONE cold session (the matrix order: Y80_RT86_B first), launch 2 = Y80_RT86_B's leg 2 (a second
    # runner invocation restarted from launch 1's tarball); 1-core runtime, no reference library, --mkl-threads 1, no --mkl-cbwr. Y80_RT86_B is the one child in two launches by design (RESTART_LAUNCHES).
    assert [k for k in by if k[0] == 83] == [(83, 1), (83, 2)], sorted(by)
    assert by[(83, 1)]["children"] == ["Y80_RT86_B", "Y80_RT_A"] and by[(83, 2)]["children"] == ["Y80_RT86_B"], (by[(83, 1)]["children"], by[(83, 2)]["children"])
    for _n in (1, 2):
        assert need(" ".join(by[(83, _n)]["children"]), controls) == set() and by[(83, _n)]["library_passed"] == [], _n
        _a83 = by[(83, _n)]["argv"]
        assert "--mkl-cbwr" not in _a83 and _a83[_a83.index("--mkl-threads") + 1] == "1" and not any(f in _a83 for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver")), (_n, _a83)
        assert _a83[_a83.index("--only") + 1].split() == by[(83, _n)]["children"], (_n, _a83)
    assert any("restarted from" in _l and "--restart-from" in _l for _l in by[(83, 2)]["printed"]) and not any("restarted from" in _l for _l in by[(83, 1)]["printed"]), "BATCH 83 launch 2 is the restart, launch 1 a cold start"
    assert any("stops after step 86" in _l and "ONE session" in _l for _l in by[(83, 1)]["printed"]) and any("stops after step 105" in _l and "--run-b1" in _l for _l in by[(83, 2)]["printed"]), "BATCH 83 prints the two stops and the three-session scoring"
    refused(need("Y80_RT86_B Y80_RT_A", controls), {"p2prime": "", "s22": "", "baseline": "/x"}, "built for nothing")
    check(need("Y80_RT86_B Y80_RT_A", controls), {"p2prime": "", "s22": "", "baseline": ""})
    # BATCH 85 (the S26.1 smoke) is RETIRED (release cc301b39): it has no launch record in the notebook's check (nbsel.check_launches) and its s26 library flag is named by no batch.
    assert not [k for k in by if k[0] == 85] and not [k for k in by_restart if k[0] == 85], sorted(by)
    # BATCH 86 (the wide clot without friction, case-engineer C1/C2): FOUR launches (1, 3, 4, 6) on the 1-core runtime, no reference library, --mkl-threads 1, no --mkl-cbwr. Launch 1 = the gates then the dry runs (matrix order),
    # launch 3 = W_281 and launch 6 = W_281_SOFT, each a restart chain (RESTART_OPTIONAL 86: (3, 6)): built twice, cold (session 1) and as a later session (RESTART_FROM set -> --restart-from).
    assert [k for k in by if k[0] == 86] == [(86, 1), (86, 3), (86, 6)] and sorted(k for k in by_restart if k[0] == 86) == [(86, 3), (86, 6)], (sorted(by), sorted(by_restart))
    assert by[(86, 1)]["children"] == ["W_GATE_35", "W_GATE_281", "W_DRY_35", "W_DRY_281"] and by[(86, 3)]["children"] == ["W_281"] and by[(86, 6)]["children"] == ["W_281_SOFT"], [by[(86, n)]["children"] for n in (1, 3, 6)]
    for _n in (1, 3, 6):
        assert need(" ".join(by[(86, _n)]["children"]), controls) == set() and by[(86, _n)]["library_passed"] == [], _n
        for _rec, _restarted in ((by[(86, _n)], False), (by_restart.get((86, _n)), True)):
            if _rec is None:
                continue
            _a86 = _rec["argv"]
            assert "--mkl-cbwr" not in _a86 and _a86[_a86.index("--mkl-threads") + 1] == "1" and not any(f in _a86 for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver", "--s26-solver")), (_n, _a86)
            assert _a86[_a86.index("--only") + 1].split() == by[(86, _n)]["children"] and ("--restart-from" in _a86) == _restarted, (_n, _restarted, _a86)
    refused(need("W_GATE_35 W_281", controls), {"p2prime": "", "s22": "", "baseline": "", "s26": "/x"}, "built for nothing")
    check(need(" ".join(by[(86, 1)]["children"]), controls), {"p2prime": "", "s22": "", "baseline": "", "s26": ""})

    # BATCH 81 (the plug chains, STAGED): TWO launches, one chain each, on the 1-core runtime, no reference library. Each launch is built twice: cold (session 1, RESTART_FROM empty) and as a later session of its chain
    # (RESTART_FROM = the previous session's tarball): the restarted argv carries --restart-from and says RESTARTED, the cold one neither; both pass --mkl-threads 1 and no --mkl-cbwr.
    assert [k for k in by if k[0] == 81] == [(81, 1), (81, 2)] and sorted(k for k in by_restart if k[0] == 81) == [(81, 1), (81, 2)], (sorted(by), sorted(by_restart))
    assert by[(81, 1)]["children"] == ["Y81_YS794_PLUG"] and by[(81, 2)]["children"] == ["Y81_YS850_PLUG"], (by[(81, 1)]["children"], by[(81, 2)]["children"])
    for _n in (1, 2):
        assert need(" ".join(by[(81, _n)]["children"]), controls) == set() and by[(81, _n)]["library_passed"] == [] and by_restart[(81, _n)]["library_passed"] == [], _n
        for _rec, _restarted in ((by[(81, _n)], False), (by_restart[(81, _n)], True)):
            _a81 = _rec["argv"]
            assert "--mkl-cbwr" not in _a81 and _a81[_a81.index("--mkl-threads") + 1] == "1" and not any(f in _a81 for f in ("--baseline-solver", "--s22-solver", "--p2prime-solver")), (_n, _a81)
            assert _a81[_a81.index("--only") + 1] == by[(81, _n)]["children"][0], (_n, _a81)
            assert ("--restart-from" in _a81) == _restarted, (_n, _restarted, _a81)
            assert any(("RESTARTED" in _l) == _restarted and ("COLD" in _l) != _restarted for _l in _rec["printed"] if "session" in _l and "BATCH 81" in _l), (_n, _restarted, _rec["printed"])
    refused(need("Y81_YS794_PLUG", controls), {"p2prime": "", "s22": "", "baseline": "/x"}, "built for nothing")
    check(need("Y81_YS850_PLUG", controls), {"p2prime": "", "s22": "", "baseline": ""})
    assert "--s22-solver" in by[(72, 1)]["argv"] and "--s22-solver" not in by[(72, 2)]["argv"]
    # the same two negatives on this function's own exec'd runner functions
    check(need(" ".join(by[(72, 1)]["children"]), controls), {"p2prime": "", "s22": "/x"})
    check(need(" ".join(by[(72, 2)]["children"]), controls), {"p2prime": "", "s22": ""})
    refused(need(" ".join(by[(72, 2)]["children"]), controls), {"p2prime": "", "s22": "/x"}, "built for nothing")
    refused(need(" ".join(by[(72, 1)]["children"]), controls), {"p2prime": "", "s22": ""}, "--s22-solver was not passed")
    seen = nbsel.negatives(cell, controls, 72)
    print("   the reference-library wiring agrees: notebook pins, batch table, generator children, runner flags; "
          f"7 start-of-session cases seen both ways; {len(records)} launch argvs accepted by the runner's own parser "
          f"(BATCH 72 launch 1 passes --s22-solver, launch 2 does not; BATCH 73, BATCH 74 and BATCH 75, one session each, pass none; BATCH 76 launch 1 passes --baseline-solver, launches 2 and 3 do not, BATCH 78 (one session) passes --baseline-solver, BATCH 85 is retired and BATCH 86's three launches pass no library flag, and none passes --mkl-cbwr); {len(seen)} launch negatives each refused "
          "for its stated reason")


# ---- XU 2017 FIGURE 5 (batch 61; design 2026-09-29-case-xu2017-fig5 rev. 4) ----
#
# Module-level, so the docket probe (research/investigations/20260929-1430-
# case-xu2017-.../probes/case-engineer-07-xu-dry.py) runs EXACTLY these
# functions rather than a copy of them.
XU_REFUSALS = (
    # (label, mutate(controls), filter, the refusal's own words)
    ("pressure_driven true on the Xu series",
     lambda c: c["series"]["xu2017_fig5"].__setitem__("pressure_driven", True),
     ["xu2017_fig5"], "must declare pressure_driven false"),
    ("pressure_driven omitted (inheritance)",
     lambda c: c["series"]["xu2017_fig5"].pop("pressure_driven"),
     ["xu2017_fig5"], "must declare pressure_driven false"),
    ("a missing per-child velocity (xu5_g500)",
     lambda c: _xu_child(c, "xu5_g500").pop("mean_velocity_m_s"),
     ["xu2017_fig5"], "so each child must declare its mean_velocity_m_s"),
    ("250 1/s not on the series axis",
     lambda c: _xu_drop_rate(c, 250.0), ["xu2017_fig5"],
     "xu5_g250: wall shear rate 250.0 1/s is not on series 'xu2017_fig5''s flow_axis"),
    ("500 1/s not on the series axis",
     lambda c: _xu_drop_rate(c, 500.0), ["xu2017_fig5"],
     "xu5_g500: wall shear rate 500.0 1/s is not on series 'xu2017_fig5''s flow_axis"),
    ("2000 1/s not on the series axis",
     lambda c: _xu_drop_rate(c, 2000.0), ["xu2017_fig5"],
     "xu5_g2000: wall shear rate 2000.0 1/s is not on series 'xu2017_fig5''s flow_axis"),
    ("a child velocity off the axis value",
     lambda c: _xu_child(c, "xu5_g500").__setitem__("mean_velocity_m_s", 4.2e-3),
     ["xu2017_fig5"], "is not the flow_axis value"),
    ("an axis velocity that is not gammaDot H / 6",
     lambda c: (c["series"]["xu2017_fig5"]["flow_axis"]["mean_velocity_m_s"].__setitem__(1, 5e-3),
                _xu_child(c, "xu5_g500").__setitem__("mean_velocity_m_s", 5e-3)),
     ["xu2017_fig5"], "xu5_g500: U_mean 0.004166666666666667 does not match the declared 0.005"),
    ("a series-level velocity beside the axis",
     lambda c: c["series"]["xu2017_fig5"]["geometry_override"].__setitem__("mean_velocity_m_s", 8.333e-3),
     ["xu2017_fig5"], "declares a flow_axis AND a series-level mean_velocity_m_s"),
    ("releaseCoreExempt on",
     lambda c: _xu_child(c, "xu5_g250").__setitem__("release_core_exempt", True),
     ["xu2017_fig5"], "release_core_exempt must be declared false"),
    ("growth kinetics left on",
     lambda c: _xu_child(c, "xu5_g250").pop("platelet_transport_only"),
     ["xu2017_fig5"], "platelet_transport_only must be true"),
    ("platelet inflow left on",
     lambda c: _xu_child(c, "xu5_g250").__setitem__("platelet_inlet_density_m3", 2.5e14),
     ["xu2017_fig5"], "platelet_inlet_density_m3 must be declared 0.0"),
    ("growth on",
     lambda c: c["series"]["xu2017_fig5"].__setitem__("growth", True),
     ["xu2017_fig5"], "growth must be declared false"),
    ("the label width left to its default",
     lambda c: c["series"]["xu2017_fig5"]["clot_override"].pop("material_width_m"),
     ["xu2017_fig5"], "material_width_m must be declared"),
    ("half a plasma",
     lambda c: c["series"]["xu2017_fig5"].pop("nu_m2_s"),
     ["xu2017_fig5"], "series xu2017_fig5: declares rho_kg_m3 without its pair"),
    ("the held layer tapered",
     lambda c: _xu_child(c, "xu5_g250").__setitem__("bond_hold_taper", True),
     # S21: bondHoldTaper is built in (no); the key is refused by name.
     ["xu2017_fig5"], "names the built-in option bondHoldTaper"),
    ("an inlet pressure on the velocity series",
     lambda c: c["series"]["xu2017_fig5"].__setitem__("inlet_pressure_m2_s2", 0.3),
     ["xu2017_fig5"], "inlet_pressure_m2_s2 is read only by a pressure-driven inlet"),
    ("a solver switch drifting from em76",
     lambda c: _xu_child(c, "xu5_g1000").__setitem__("residual_chi", 1e-3),
     ["xu2017_fig5"], "Xu parent check: xu5_g1000 differs from em76_G4_s18 in residual_chi"),
    ("a sibling drifting in a non-rate key",
     lambda c: _xu_child(c, "xu5_g2000").__setitem__("end_time_s", 0.005),
     ["xu2017_fig5"], "Xu parent check: xu5_g2000 differs from xu5_g1000 in end_time_s"),
    ("a core too tall to be buried",
     lambda c: c["series"]["xu2017_fig5"]["clot_override"].__setitem__("core_height_m", 3.0e-5),
     ["xu2017_fig5"], "the core's nearest point is"),
    ("a dome that closes the lumen floor",
     lambda c: c["series"]["xu2017_fig5"]["clot_override"].__setitem__("height_m", 4.3e-5),
     ["xu2017_fig5"], "the lumen above the dome is"),
    ("a per-child velocity where the series has no axis",
     lambda c: _xu_child(c, "em76_G4_s18").__setitem__("mean_velocity_m_s", 8.333e-3),
     ["em76_G4_s18"], "mean_velocity_m_s is read only when the series declares its own flow_axis"),
)


def _xu_child(c: dict, cid: str) -> dict:
    hits = [x for x in c["children"] if x["child_id"] == cid]
    if len(hits) != 1:
        raise AssertionError(f"Xu negative names {cid!r}: {len(hits)} match")
    return hits[0]


def _xu_drop_rate(c: dict, rate: float) -> None:
    ax = c["series"]["xu2017_fig5"]["flow_axis"]
    k = ax["wall_shear_rate_1_s"].index(rate)
    ax["wall_shear_rate_1_s"].pop(k)
    ax["mean_velocity_m_s"].pop(k)


def xu_generator_negatives() -> None:
    """Each Xu refusal, seen to fire for its stated reason on a fresh copy."""
    for label, mutate, filt, expected in XU_REFUSALS:
        with tempfile.TemporaryDirectory(prefix="am2020-xu-neg-") as tmp:
            root = build_case(Path(tmp))
            shutil.rmtree(root / "runs")
            cp = root / "constant" / "mainCaseControls.json"
            c = json.loads(cp.read_text())
            mutate(c)
            cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
            done = subprocess.run(
                [sys.executable, "-B", str(root / "scripts" / "create_cases.py")] + filt,
                capture_output=True, text=True)
            last = ((done.stdout + done.stderr).strip().splitlines() or [""])[-1]
            if done.returncode == 0:
                raise AssertionError(f"{label}: ACCEPTED; it must be refused")
            if expected not in last:
                raise AssertionError(f"{label}: refused for the WRONG reason: {last}")
            print(f"   refused: {label} -> {last[:160]}")


XU_SHIM = """
import sys
from pathlib import Path
src = Path(sys.argv[1])
ns = {"__name__": "initialise_cases_shim", "__file__": str(src)}
exec(compile(src.read_text(), str(src), "exec"), ns)
_read = ns["read_vectors"]
ns["read_vectors"] = lambda path, n: _read(path.with_name("Ccentres") if path.name == "C" else path, n)
sys.argv = [str(src), sys.argv[2]]
raise SystemExit(ns["main"]())
"""


def _xu_load_assessor():
    import importlib.util
    p = Path(__file__).resolve().parent / "assess_case.py"
    spec = importlib.util.spec_from_file_location("assess_case_xu_dry", p)
    mod = importlib.util.module_from_spec(spec)
    exec(compile(p.read_text(), str(p), "exec"), mod.__dict__)
    return mod


def xu_fixture(tmp: Path) -> tuple:
    """A HEALTHY synthetic xu5_g250 on the real 29 400-cell mesh.

    0/ is the REAL initial state: create_cases.py, then the real initialiser
    and content seeding. (The cell centres are written as 0/Ccentres and read
    through a one-call shim, because this Mac's filesystem is case-insensitive
    and 0/C would overwrite 0/c; the seeding needs 0/c, after which 0/C is
    written for the assessor.) The time directories carry a static clot with
    the design's predicted behaviour: shell damage d* 0.05 from 6.0 ms, no
    bulk-core damage, bulk lambda1 1 + 0.044 t/ms, the core zone displaced
    0.372 um/ms, a 36-row wall tail past 131.9 um reaching +2.6 um at 2.5 ms
    and +20.3 um at 10 ms (the P6 marks), a
    parabolic flow with the clot's top rows at 1.15 x. The log carries every
    line the Xu rows read, healthy, for 3840 steps at the dt cap."""
    root = build_case(tmp)
    case = root / "runs" / "xu5_g250"
    spec = json.loads((case / "child.json").read_text())
    g = spec["geometry"]
    nx, ny, h, H = g["nx"], g["ny"], g["h_m"], g["channel_height_m"]
    n = nx*ny
    xs = [((k % nx) + 0.5)*h for k in range(n)]
    ys = [((k // nx) + 0.5)*h for k in range(n)]
    cent = "\n".join(f"({x!r} {y!r} 0)" for x, y in zip(xs, ys))
    head = "FoamFile\n{\n    format ascii;\n    class volVectorField;\n    object C;\n}\n" \
           "dimensions [0 1 0 0 0 0 0];\n"
    (case / "0" / "Ccentres").write_text(
        head + f"internalField nonuniform List<vector>\n{n}\n(\n{cent}\n)\n;\n")
    mural = root.parent / "AM2020_mural_geometry_gate" / "scripts" / "initialise_cases.py"
    for argv in ([sys.executable, "-B", "-c", XU_SHIM, str(mural), str(case)],
                 [sys.executable, "-B", str(root / "scripts" / "seed_stage2_content.py"), str(case)]):
        r = subprocess.run(argv, capture_output=True, text=True)
        if r.returncode:
            raise AssertionError(f"Xu fixture initialisation failed: {r.stdout}{r.stderr}")
    (case / "0" / "c").unlink()
    (case / "0" / "Ccentres").rename(case / "0" / "C")

    def rd(name):
        t = (case / "0" / name).read_text()
        a = t.index("(", t.index("internalField"))
        return [float(v) for v in t[a + 1:t.index(")", a)].split()]
    tC0, tH0, sh0 = rd("thetaC"), rd("thetaH"), rd("shell")
    th0 = [a + b for a, b in zip(tC0, tH0)]
    G, Gc, U = spec["G_pa"], spec["G_core_pa"], spec["mean_velocity_m_s"]
    held_top = (spec["bond_hold_dilation"] + 1)*h
    for t_ms in (0.25, 0.5, 1.0, 2.5, 2.75, 3.5, 5.0, 6.0, 7.5, 10.0):
        d = case / f"{t_ms*1e-3:.10g}"
        d.mkdir()
        # the design's P6 marks: +2.6 um at 2.5 ms, +20.3 um at 10 ms (250 1/s)
        grow = 2.6*t_ms/2.5 if t_ms <= 2.5 else 2.6 + (20.3 - 2.6)*(t_ms - 2.5)/7.5
        tail = 131.9e-6 + grow*1e-6
        th, lab = list(th0), list(sh0)
        for k in range(n):
            if k // nx < 36 and xs[k] <= tail and th[k] < 0.405:
                th[k], lab[k] = 0.405, 1.0
        ind = [v/0.45 for v in th]
        ds = [0.05 if (t_ms >= 6.0 and ind[k] >= 1e-2 and lab[k] >= 0.5) else 0.0 for k in range(n)]
        gf = [Gc*math.exp(s*math.log(G/Gc)) for s in lab]
        write_scalar(d / "thetaC", [v*(1 - s) for v, s in zip(th, lab)])
        write_scalar(d / "thetaH", [v*s for v, s in zip(th, lab)])
        write_scalar(d / "thetaIntact", [v*(1 - q) for v, q in zip(th, ds)])
        write_scalar(d / "thetaPending", [v*q for v, q in zip(th, ds)])
        write_scalar(d / "thetaBroken", [0.0]*n)
        write_scalar(d / "thetaNetRef", th0)
        write_scalar(d / "shell", lab)
        write_scalar(d / "Gfield", gf)
        write_scalar(d / "released", [0.0]*n)
        write_vector(d / "Us", [(0.372e-6*t_ms, 0.0, 0.0)]*n)
        prof = [6*U*y*(H - y)/H**2 for y in ys]
        for k in range(n):
            if k // nx >= ny - 2 and 50e-6 < xs[k] < 135e-6:
                prof[k] *= 1.15
        write_vector(d / "U", [(u, 0.0, 0.0) for u in prof])
        if t_ms in (6.0, 10.0):
            lam = 1.0 + 0.044*t_ms
            bulk = [ind[k] >= 1e-2 and gf[k] >= 20.0 and ys[k] - held_top >= 2e-6 for k in range(n)]
            be = [(lam*lam if b else 1.0, 0.0, 0.0, 1.0/(lam*lam) if b else 1.0, 0.0, 1.0)
                  for b in bulk]
            (d / "be").write_text(
                "FoamFile\n{\n    format ascii;\n    class volSymmTensorField;\n    object be;\n}\n"
                "dimensions [0 0 0 0 0 0 0];\n"
                f"internalField nonuniform List<symmTensor>\n{n}\n(\n"
                + "\n".join("(" + " ".join(repr(v) for v in b) + ")" for b in be) + "\n)\n;\n")
    dt = 2.5e-4/96
    # S21: the solver's own CONFIG lines (fluxConvention, frozenPendingPressure,
    # wallPatchSplit and cplusOrder are built in and no longer printed).
    lines = ["PHASE_CLOT_FREEPLATELET_CONFIG transportOnly=1\n",
             "PHASE_CLOT_S18_CONFIG networkPressureWeight=contentRatio\n"]
    for k in range(1, 3841):
        t = k*dt
        lines.append(f"Time = {t:.12g}\n")
        lines.append(f"deltaT = {dt:.12g}\n")
        lines.append(f"PHASE_CLOT_RELEASED time={t:.12g} cells=0 volume=0\n")
        lines.append(f"PHASE_CLOT_CONTENT_BALANCE time={t:.12g} contentVolume=1e-15 contentDVdt=0 "
                     f"contentOuterFlux=0 contentTransferRate=0 contentRemoved=0 "
                     f"detachedContentRate=0 contentResidual=0 thetaRef=0.45\n")
        lines.append(f"PHASE_CLOT_DEBOND time={t:.12g} newFaces=0 debondedFaces=0 bondedClotFaces=113\n")
        lines.append(f"PHASE_CLOT_BONDHOLD time={t:.12g} seeds=113 heldCells=600 heldWeight=600 "
                     f"taper=0 dilation=4 penalty=10000000 carrier=1\n")
        lines.append(f"PHASE_CLOT_DIAGNOSTIC time={t:.12g} inventory=1 outletMeanUx={U!r} outletCells=70\n")
        lines.append(f"PHASE_CLOT_VS_SPLIT time={t:.12g} slip=0.001\n")
        lines.append(f"PHASE_CLOT_S17 time={t:.12g} nuNetMax=0.01\n")
    lines.append(f"ExecutionTime = 15000 s  ClockTime = {4.3*3840:.0f} s\n\nEnd\n")
    text = "".join(lines)
    healthy = {"s18": {"conformance_ok": True, "config_matches_child": True, "conformance": {}},
               "s17b": {"no_fibre_invalid_fatal": True, "slack_dd": True, "taut_le_pending": True,
                        "w2": True, "p2": True, "startup_alternation": {"passes": True}},
               "s17": {"g_proj": True, "g_rot": True, "g_eig": True, "g_uni": True, "s17split": True},
               "s16": {"g12r": True, "s16w": True, "s16m": True},
               "s14": {"g13_elastic_number_bounded": True}}
    return case, spec, text, healthy


def xu_gates() -> None:
    """The Xu report on a healthy synthetic run: every row PASS. Then one
    negative per row, each seen to FAIL that row (and the structural flag
    where the row is structural)."""
    ac = _xu_load_assessor()
    with tempfile.TemporaryDirectory(prefix="am2020-xu-gates-") as tmp:
        case, spec, text, res = xu_fixture(Path(tmp))
        r = ac.xu2017_report(case, text, spec, res)
        v = {k: w.get("verdict") for k, w in r["rows"].items() if isinstance(w, dict) and "verdict" in w}
        want_pass = ("A0", "A1", "A2", "A3", "A4", "A6", "A7", "P0", "P1", "N1", "N2", "N3",
                     "N5", "N6", "N7", "P3", "P4_N4", "P5", "P6", "P8", "P9")
        bad = {k: v.get(k) for k in want_pass if v.get(k) != "PASS"}
        assert not bad and r["structural_ok"] is True, (bad, {k: r["rows"][k] for k in bad})
        assert v["A5"] == "NOT-EVALUABLE", v["A5"]
        print(f"   healthy: {len(want_pass)} rows PASS; A5 NOT-EVALUABLE (offline); "
              f"P1 {r['rows']['P1']['ratio']:.4f}, D {r['rows']['P5']['D_um_at_mark']:.3f} um")

        def expect(label, row, t=text, results=res, structural=None):
            rr = ac.xu2017_report(case, t, spec, results)
            got = rr["rows"][row]["verdict"]
            assert str(got).startswith("FAIL"), f"{label}: {row} {got} -- the row cannot see it"
            if structural is not None:
                assert rr["structural_ok"] is structural, f"{label}: structural_ok {rr['structural_ok']}"
            print(f"   {label}: {row} {got}")

        def with_file(path, edit, label, row, structural=None):
            old = path.read_bytes()
            try:
                path.write_text(edit(old.decode()))
                expect(label, row, structural=structural)
            finally:
                path.write_bytes(old)

        first = sorted((p for p in case.iterdir() if p.is_dir() and p.name[0].isdigit()
                        and float(p.name) > 0), key=lambda p: float(p.name))
        w_first, w5, w10 = first[0], next(p for p in first if abs(float(p.name) - 5e-3) < 1e-9), first[-1]
        with_file(case / "0" / "U", lambda s: s.replace("(0.00208333333333 0 0)", "(0.00833333333333 0 0)"),
                  "A0: the inlet at the 1000 1/s velocity", "A0", structural=False)
        with_file(case / "constant" / "phaseClotProperties",
                  lambda s: s.replace("releaseCoreExempt no;", "releaseCoreExempt yes;"),
                  "A0: releaseCoreExempt on in the dictionary", "A0", structural=False)
        with_file(case / "constant" / "phaseClotProperties",
                  lambda s: s.replace("epsilonC [0 1 0 0 0 0 0] 3e-06;", "epsilonC [0 1 0 0 0 0 0] 2.9e-06;"),
                  "A0: epsilonC 2.9e-6 in the dictionary", "A0", structural=False)
        def nudge(s):
            a = s.index("(", s.index("internalField")) + 1
            b = s.index("\n", a + 1)
            v = float(s[a:b])
            return s[:a] + "\n" + repr(v + 2e-6) + s[b:]
        with_file(case / "0" / "shell", nudge, "A1: 0/shell off by 2e-6 in one cell", "A1", structural=False)
        with_file(w_first / "Gfield", nudge, "A1: Gfield off the blend by 2e-6 Pa", "A1", structural=False)
        expect("A2: a conformance breach", "A2", results={**res, "s18": {**res["s18"], "conformance_ok": False}},
               structural=False)
        expect("A3: W2 fails", "A3", results={**res, "s17b": {**res["s17b"], "w2": False}}, structural=False)
        expect("A4: one nonzero transfer", "A4",
               t=text.replace("contentTransferRate=0 ", "contentTransferRate=1e-30 ", 1), structural=False)
        expect("A4: one step without its release line", "A4",
               t=text.replace("PHASE_CLOT_RELEASED time=", "PHASE_CLOT_RELEASEX time=", 1), structural=False)
        # A6 RE-RULED (DECISIONS 2026-09-30): pass iff |res| <= 1e-6|F| + R_abs. The genuine
        # violation: a residual of 1e-15 on F 1e-14 (1e-1 relative, far above R_abs). The old
        # "F 1e-18 / residual 1e-20 fails" negative is WITHDRAWN: that residual is round-off.
        expect("A6: a residual of 1e-15 on F 1e-14", "A6",
               t=text.replace(XU_ZERO_BAL, _xu_bal(1e-14, 1e-15), 1), structural=False)
        # A6's HEALTHY cases (DECISIONS 2026-09-30, A6 RE-RULED), each must PASS:
        #  (i) a 1e-28 round-off trace (residual 1e-24) on 7 steps;
        #  (ii) a large crossing at round-off: the last 400 steps F 1e-14, residual 1.995e-22
        #       (em72's max |contentResidual|, run 20260928-210844);
        #  (iii) an ARRIVING crossing: the last 400 steps F rising log-uniformly 1e-20 -> 1e-13
        #       with the residual at em72's round-off (1.995e-22) -- verification 08's -a6-fixture C5.
        for label, tt in (
                ("(i) a 1e-28 trace on 7 steps", text.replace(XU_ZERO_BAL, _xu_bal(1e-28, 1e-24), 7)),
                ("(ii) a large crossing at round-off", _xu_last_n(text, 400, lambda k: _xu_bal(1e-14, 1.995e-22))),
                ("(iii) an arriving crossing 1e-20 -> 1e-13", _xu_last_n(
                    text, 400, lambda k: _xu_bal(10 ** (-20 + 7*k/399), 1.995e-22)))):
            a6 = ac.xu2017_report(case, tt, spec, res)["rows"]["A6"]
            assert a6["verdict"] == "PASS", (label, a6)
            print(f"   A6 healthy {label}: PASS (scored {a6['records_scored']}, crossings "
                  f"{a6['records_with_outer_flux']}, R_abs {a6['r_abs_m3_s']:.3e} m3/s)")
        expect("A7: a debonded face", "A7", t=text.replace("debondedFaces=0", "debondedFaces=1", 1),
               structural=False)
        expect("A7: a bond-hold seed lost", "A7", t=text.replace("seeds=113", "seeds=112", 1), structural=False)
        expect("P0: the flow 1% high", "P0",
               t=text.replace(f"outletMeanUx={spec['mean_velocity_m_s']!r}",
                              f"outletMeanUx={spec['mean_velocity_m_s']*1.01!r}", 1))
        expect("N1: 11 steps below half the cap", "N1",
               t=text.replace(f"deltaT = {2.5e-4/96:.12g}\n", "deltaT = 1e-06\n", 11))
        expect("N2: 8 s a step", "N2", t=text.replace(f"ClockTime = {4.3*3840:.0f} s",
                                                      f"ClockTime = {8.0*3840:.0f} s"))
        expect("N3: three slips above 4 u_max", "N3", t=text.replace("slip=0.001", "slip=0.02", 3))
        expect("N7: nuNet 0.2", "N7", t=text.replace("nuNetMax=0.01", "nuNetMax=0.2"))
        # field negatives on the written times
        def zero_pending(s):
            a = s.index("(", s.index("internalField")) + 1
            b = s.index(")", a)
            k = len(s[a:b].split())
            return s[:a] + "\n" + "\n".join(["0.0"]*k) + "\n" + s[b:]
        olds = {p: (p / "thetaPending").read_bytes() for p in first}
        try:
            for p in first:
                (p / "thetaPending").write_text(zero_pending(olds[p].decode()))
            expect("P3: no shell damage by 10 ms", "P3")
        finally:
            for p, o in olds.items():
                (p / "thetaPending").write_bytes(o)
        # bulk-core damage at 5 ms (early at 250): pending content in one bulk cell
        n = spec["geometry"]["nx"]*spec["geometry"]["ny"]
        gf = [float(x) for x in (w5 / "Gfield").read_text().split("(", 1)[1].split(")", 1)[0].split()]
        # a BULK core cell: Gfield >= 20 Pa and row 10 (y 7.5 um, >= 2 um above the held top)
        k0 = max((k for k in range(n) if (k // spec["geometry"]["nx"]) == 10), key=lambda k: gf[k])
        assert gf[k0] >= 20.0, gf[k0]
        def one_pending(s, k=k0):
            a = s.index("(", s.index("internalField")) + 1
            b = s.index(")", a)
            vals = s[a:b].split()
            vals[k] = repr(0.02)
            return s[:a] + "\n" + "\n".join(vals) + "\n" + s[b:]
        with_file(w5 / "thetaPending", one_pending, "P4: bulk-core damage at 5 ms", "P4_N4")
        with_file(w10 / "be", lambda s: s.replace(f"({(1.0 + 0.044*10.0)**2!r} ", "(2.9241 "),
                  "P4: bulk lambda1 1.71 at 10 ms", "P4_N4")
        with_file(w5 / "released",
                  lambda s: one_pending(s).replace(repr(0.02), "1.0"),
                  "P8: a released core cell at 5 ms", "P8")
        # P9: the clot's top rows at 10 ms narrow the gap like Xu's (x 5)
        U10 = (w10 / "U").read_text()
        a = U10.index("(", U10.index("internalField")) + 1
        b = U10.rindex(")\n;")
        rowsU = U10[a:b].strip().split("\n")
        nx_ = spec["geometry"]["nx"]; ny_ = spec["geometry"]["ny"]; h_ = spec["geometry"]["h_m"]
        for k in range((ny_ - 2)*nx_, ny_*nx_):
            if 50e-6 < ((k % nx_) + 0.5)*h_ < 135e-6:
                u = float(rowsU[k].strip("()").split()[0])
                rowsU[k] = f"({u*5.0!r} 0.0 0.0)"
        with_file(w10 / "U", lambda s: U10[:a] + "\n" + "\n".join(rowsU) + "\n" + U10[b:],
                  "P9: the gap narrowed like Xu's", "P9")
        # P1: the clot hydraulically absent at the first write (no bump)
        with_file(w_first / "U", lambda s: _xu_flat_top(s, spec), "P1: no gap hydraulics", "P1")
        # P5: the core zone three times further at 2.5 ms
        w25 = next(p for p in first if abs(float(p.name) - 2.5e-3) < 1e-9)
        with_file(w25 / "Us", lambda s: s.replace(f"({0.372e-6*2.5!r} ", f"({3*0.372e-6*2.5!r} "),
                  "P5: D x3 at 2.5 ms", "P5")
        # P6: no extrusion by 2.5 ms (the first write's contents there)
        oldC, oldH = (w25 / "thetaC").read_bytes(), (w25 / "thetaH").read_bytes()
        try:
            (w25 / "thetaC").write_bytes((w_first / "thetaC").read_bytes())
            (w25 / "thetaH").write_bytes((w_first / "thetaH").read_bytes())
            expect("P6: no extrusion by 2.5 ms", "P6")
        finally:
            (w25 / "thetaC").write_bytes(oldC)
            (w25 / "thetaH").write_bytes(oldH)
        # N5: six cells drained after 5 ms (theta/ref < 0.1 on network cells)
        w75 = next(p for p in first if abs(float(p.name) - 7.5e-3) < 1e-9)
        def drain(s, cells=6):
            a2 = s.index("(", s.index("internalField")) + 1
            b2 = s.index(")", a2)
            vals = s[a2:b2].split()
            hit = 0
            for k in range(len(vals)):
                if float(vals[k]) > 0.3 and hit < cells:
                    vals[k] = repr(float(vals[k])*20.0)
                    hit += 1
            return s[:a2] + "\n" + "\n".join(vals) + "\n" + s[b2:]
        with_file(w75 / "thetaNetRef", drain, "N5: six cells drained at 7.5 ms", "N5")
        # N6 (250 1/s): the extrusion stops -- the 10 ms contents equal 7.5 ms's
        oldC, oldH = (w10 / "thetaC").read_bytes(), (w10 / "thetaH").read_bytes()
        try:
            (w10 / "thetaC").write_bytes((w75 / "thetaC").read_bytes())
            (w10 / "thetaH").write_bytes((w75 / "thetaH").read_bytes())
            expect("N6: the extrusion stops after 7.5 ms", "N6")
        finally:
            (w10 / "thetaC").write_bytes(oldC)
            (w10 / "thetaH").write_bytes(oldH)


XU_ZERO_BAL = ("contentOuterFlux=0 contentTransferRate=0 contentRemoved=0 "
               "detachedContentRate=0 contentResidual=0")


def _xu_bal(f: float, r: float) -> str:
    return (f"contentOuterFlux={f!r} contentTransferRate=0 contentRemoved=0 "
            f"detachedContentRate=0 contentResidual={r!r}")


def _xu_last_n(text: str, n: int, fn) -> str:
    """The fixture's log with its LAST n content-balance records replaced by fn(k)."""
    idx = [m.start() for m in re.finditer(re.escape(XU_ZERO_BAL), text)]
    assert len(idx) >= n, len(idx)
    out, prev = [], 0
    for k, i in enumerate(idx[-n:]):
        out.append(text[prev:i])
        out.append(fn(k))
        prev = i + len(XU_ZERO_BAL)
    out.append(text[prev:])
    return "".join(out)


def _xu_flat_top(s: str, spec: dict) -> str:
    """The first write's U with the clot's 1.15 x top-row bump removed."""
    g = spec["geometry"]
    nx, ny, h = g["nx"], g["ny"], g["h_m"]
    a = s.index("(", s.index("internalField")) + 1
    b = s.rindex(")\n;")
    rows = s[a:b].strip().split("\n")
    for k in range((ny - 2)*nx, ny*nx):
        if 50e-6 < ((k % nx) + 0.5)*h < 135e-6:
            u = float(rows[k].strip("()").split()[0])
            rows[k] = f"({u/1.15!r} 0.0 0.0)"
    return s[:a] + "\n" + "\n".join(rows) + "\n" + s[b:]


def run_direct(name: str, check) -> None:
    """A scenario that tests a function directly, with no synthesised case.

    Some contracts are not expressible as a fixture: the debond parser has to
    cope with a log format that does not exist yet, and no generated log can
    contain a future field. Those are checked against the function itself.
    """
    try:
        check()
    except AssertionError as error:
        raise AssertionError(f"{name}: {error}")
    print(f"{name:<38} -> ok")


# THE STEP-1 WATCHER'S FIRING AND SILENT FIXTURES (design
# 2026-10-02-case-free-shell-throat, rev. 3, S7.3b, last bullet). The firing
# log carries em79's OWN first three V1 records, verbatim from
# preflight/20261002-090520-am2020-main-case/.../em79_G4_s18p_Cnp/
# log.phaseClotAxisymmetricFluid lines 81, 82, 148 (em79 is bonded, so they
# are non-zero); the silent log is the same three lines with every V1 key 0.
# The real clot_free_watcher.py runs as a subprocess, as Allrun launches it,
# and run_digest.py's child_facts reads what it left behind.
EM79_V1_LINES = (
    "PHASE_CLOT_RELEASED time=4.16666666667e-06 cells=0 volume=0 clotCells=2618 "
    "supported=2934 bondSeeds=62 releasedOnBond=0 coreExempted=0 supportLimit=0.5 "
    "indSupportLimit=0.25 indBasis=content",
    "PHASE_CLOT_BONDHOLD time=4.16666666667e-06 seeds=56 heldCells=286 heldWeight=286 "
    "taper=0 dilation=4 penalty=10000000 carrier=0",
    "PHASE_CLOT_DEBOND time=4.16666666667e-06 sigmaFound=1 sigmaField=sigmaElastic "
    "newFaces=0 reformedFaces=0 debondedFaces=0 bondedClotFaces=56 injuryFaces=56 "
    "wallFaces=448 debondedArea=0 peakTraction=4.93432948821e-16",
)


def free_shell_watcher_fixtures() -> None:
    import importlib.util
    watcher = Path(__file__).resolve().parent / "clot_free_watcher.py"
    digest_path = CASE.parents[1] / "scripts" / "run_digest.py"
    spec = importlib.util.spec_from_file_location("run_digest_fs_dry", digest_path)
    digest = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(digest)
    silent_lines = tuple(
        re.sub(r"\b(bondedClotFaces|injuryFaces|supported|bondSeeds|seeds)=\S+",
               r"\1=0", ln) for ln in EM79_V1_LINES)
    assert silent_lines != EM79_V1_LINES and all("=56" not in ln for ln in silent_lines)
    with tempfile.TemporaryDirectory() as tmp:
        for label, lines in (("firing", EM79_V1_LINES), ("silent", silent_lines)):
            d = Path(tmp) / label
            (d / "system").mkdir(parents=True)
            (d / "system" / "controlDict").write_text(
                "functions\n{\n    stopWatcher\n    {\n        type stopAtFile;\n    }\n}\n")
            (d / "child.json").write_text(json.dumps(
                {"child_id": f"fs_{label}", "series": "throat_free_shell", "end_time_s": 0.03}))
            (d / "log.phaseClotAxisymmetricFluid").write_text(
                "Time = 4.166666667e-06s\n\n" + "\n".join(lines) + "\n\nEnd\n")
            # the solver's own exit after a stopAtFile writeNow is 0: the
            # watcher's verdict must not depend on it
            (d / "run-exit-code.txt").write_text("0\n")
            r = subprocess.run([sys.executable, "-B", str(watcher), str(d)],
                               capture_output=True, text=True, timeout=60)
            assert r.returncode == 0, f"{label}: watcher exit {r.returncode}: {r.stderr[-400:]}"
            stop, why = d / "stopWatcher", d / "watcher-stop.txt"
            facts = digest.child_facts(str(d))
            if label == "firing":
                assert stop.is_file(), "firing: the stopAtFile watch file was not touched"
                assert why.is_file(), "firing: no watcher-stop.txt"
                first = why.read_text().splitlines()[0]
                assert first.startswith("WATCHER-STOPPED: PHASE_CLOT_RELEASED: "
                                        "supported=2934, bondSeeds=62"), first
                assert str(facts.get("stop", "")).startswith("WATCHER-STOPPED"), facts
            else:
                assert not stop.exists(), "silent: the watch file was touched on a clean log"
                assert not why.exists(), "silent: watcher-stop.txt written on a clean log"
                assert not str(facts.get("stop", "")).startswith("WATCHER"), facts
            print(f"   {label}: watch file {stop.exists()}, digest stop "
                  f"{str(facts.get('stop'))[:70]!r}")


# ---- S21 (docket 20261005-1621, pipeline pass 2b) ---------------------------------
# The generator must refuse a dictionary carrying a built-in option or a deleted
# parameter (the solver refuses both by name at construction: s21BuiltInKeys,
# s21DeletedKeys), and a control key naming either. Each negative is run on its own,
# on a pristine copy, and must fail with its own message; the pristine copy must
# generate.
S21_GENERATOR_NEGATIVES = (
    ("template phaseClotProperties carries a built-in option",
     "template", "fsiAitken no;", "built-in option(s) ['fsiAitken']"),
    ("template phaseClotProperties carries a deleted parameter",
     "template", "phi0 0.5;", "deleted parameter(s) ['phi0']"),
    ("growth_parameters carries the deleted k1",
     "controls", ("growth_parameters", None, "k1", 0.0), "names the deleted parameter k1"),
    ("a child carries nFSICorrectors (camel case)",
     "controls", ("child", "fsf_G4_kxu_v250", "nFSICorrectors", 60),
     "names the deleted parameter nFSICorrectors"),
    ("a child carries skeleton_us_bound (snake case)",
     "controls", ("child", "fsf_G4_kxu_v250", "skeleton_us_bound", 1.0),
     "names the deleted parameter skeletonUsBound"),
    ("a child carries operator_audit_every (a pre-S21 control key)",
     "controls", ("child", "xu5_g250", "operator_audit_every", 20),
     "names the deleted parameter operatorAuditEvery"),
    ("a series carries skeleton_implicit_factor",
     "controls", ("series", "throat_embolus", "skeleton_implicit_factor", {"1000": 8}),
     "names the deleted parameter skeletonImplicitFactor"),
    ("a child carries material_courant",
     "controls", ("child", "em76_G4_s18", "material_courant", 0.5),
     "names the deleted parameter materialCourant"),
    ("a child carries fibre_slack (a built-in option)",
     "controls", ("child", "em76_G4_s18", "fibre_slack", "v1"),
     "names the built-in option fibreSlack"),
)


# The number of children the generator emits: the 18 kept + the 8 S22 validation
# twins of BATCH 71 + the 4 S23 twins of BATCH 72 + the 2 production children of BATCH 73 + the 1 diagnostic child of BATCH 74
# (D74_refI, the passive intact-network reference) + the 1 re-run child of BATCH 75 (D75_refI, the same measurement on rev. 3.1) + the 2 B76-5a
# smoke children (S25_5a_tan, S25_5a_tan_half; case-engineer 09b) + the 2 B76-OFF children (B76_OFF_A on the baseline binary, B76_OFF_B on the S25 build; case-engineer 09c) + the 4 B76-RT children (RT_P73_A/B, RT_5a_A/B) + the 6 BATCH 78 children (B78_OFF_A/B, B78_CTL_1/2, B78_RT_5a_A/B; case-engineer 06) + the 1 BATCH 79 child (B79_Y_GATE, the Y-bifurcation geometry gate; case-engineer 12 and 13) + the 7 symmetric-Y children (Y80_YS794_FLOW, Y80_YS850_FLOW, Y80_RT_A, Y80_RT_B of BATCH 80, Y80_RT86_B of BATCH 82 and the plug children Y81_YS794_PLUG and Y81_YS850_PLUG of BATCH 81; case-engineer 27, 27b, 28 and 33). ONE pin, read by
# s21_generator_negatives, s23_generator_negatives and main(): BATCH 72 updated main's copy and left this
# function's at 26, and release 2026-10-07 died on it ten minutes into the build.
# S26 (solver-engineer 08 and 08b): + the 4 BATCH 84 smoke arms (S26_Y81_FULL/HALF, S26_5a_B/C) + the 4 Colab-only checks
# (S26_DN_B79, S26_RT_5a_A/B/INJ): 56 -> 64. 08 added its 4 children and left this at 56, which the healthy scenario would have failed on.
# S26.1 (case-engineer 13, controls entry; piece C of BATCH 85): + the 7 s261_smoke children (S261_S1_DRY, S261_S3_DRY, S261_S1_RT_A/B, S261_S1, S261_S2, S261_S3): 64 -> 71
# (generate_cases: "generated 71 main-case children", research/investigations/20261018-0100-S26.1-transient-accuracy/13-case-engineer.md).
# BATCH 86 (case-engineer B1 / C2, DECISIONS 2026-10-19): the 7 S261 children RETIRED (release cc301b39) and the 6 s262_wideclot children added (W_GATE_35, W_GATE_281, W_DRY_35, W_DRY_281, W_35, W_281):
# 71 - 7 + 6 = 70 ("generated 70 main-case children", 09-case-engineer.md).
# S28 R5 (BATCH 86 launches 4 and 5; docket 20261021-0504-20261020-b86-l23-session2, verification 19 D2): + the 2 restart probes
# W_RS_281 and W_RS_35 (series s262_wideclot, S262_PROBES): 70 + 2 = 72. S2 added them and left this at 70 (s21 and dbound died on 72).
# design 2026-10-21-case-w281-soft.md (case-engineer 05): W_35 and W_RS_35 REMOVED from the controls (C1: the series cap of 8.0 GiB counts every child) and W_281_SOFT added: 72 - 2 + 1 = 71.
# Y_MM (case-engineer 11/13, design 2026-11-09-case-y-mm-clot.md): + MM_STEADY, MM_GATE, MM_LT (series y_mm): 71 + 3 = 74 (generate_cases: "generated 74 main-case children").
# Y_MCA (case-engineer 05/07, design 2026-11-12-case-y-mca-stiff-clot.md): + MCA_STEADY, MCA_GATE, MCA_S29 (series y_mca): 74 + 3 = 77 ("generated 77 main-case children").
# Y_MCU (docket 20261112-1500 case-engineer 05): + MCU_STEADY, MCU_GATE, MCU_S29 (series y_mcu): 77 + 3 = 80.
# S32 restart probes (docket 20261116-2150-case-s32-restart-probes): + MCA_RS_A, MCA_RS_B (series y_mca): 80 + 2 = 82.
KEPT_CHILDREN = 107      # the late-slide probe (BATCH 96, series y_mca): + the six children CTRL37_G, A_FT0_G, CTRL37, A_FT0, B_TV2, CTRL36 (101 before them); S37 run 1 (BATCH 95, series y_mca): + the ten children S37_8, S37_7, S37_2, S37_6, S37_FREE, B_FREE, S37_FREE_3373, B_FREE_3373, START_S37, START_B (91 before them); the round vessel geometry gate (BATCH 93, series ax_ret, release 1): + AX_STEADY (the stock foamRun child; 90 before it); the fixed-dt probe (BATCH 92, series y_mca): + FD_W, FD_8, FD_7, FD_6 (86 before them); S33: + MCA_NT (the no-tearing clot, series y_mca; 82 before it); the flat-fork tip-tear series (BATCH 91): + MCA_TT_S29_R18, MCA_TT_S36_R155, MCA_TT_S36_R18 (83 before them)


def s21_generator_negatives() -> None:
    with tempfile.TemporaryDirectory(prefix="am2020-s21-gen-") as tmp:
        root = build_case(Path(tmp))
        n = len(json.loads((root / "runs" / "matrix.json").read_text()))
        assert n == KEPT_CHILDREN, f"the pristine copy generated {n} children, expected {KEPT_CHILDREN}"
        shutil.rmtree(root / "runs")
        controls_path = root / "constant" / "mainCaseControls.json"
        props_path = root / "template" / "constant" / "phaseClotProperties"
        pristine_c, pristine_p = controls_path.read_text(), props_path.read_text()
        for label, where, what, expected in S21_GENERATOR_NEGATIVES:
            controls_path.write_text(pristine_c)
            props_path.write_text(pristine_p)
            if where == "template":
                props_path.write_text(pristine_p.rstrip("\n") + f"\n{what}\n")
            else:
                c = json.loads(pristine_c)
                level, name, key, value = what
                if level == "child":
                    block = next(x for x in c["children"] if x["child_id"] == name)
                elif level == "series":
                    block = c["series"][name]
                else:
                    block = c[level]
                assert key not in block, f"{label}: {key} already present"
                block[key] = value
                controls_path.write_text(json.dumps(c, indent=1) + "\n")
            done = generate_whole(root)        # S33: see s22_generator_negatives (the template and controls negatives here are per-child refusals, after the per-launch-set cap)
            said = done.stdout + done.stderr
            assert done.returncode != 0, f"{label}: the generator accepted it"
            assert expected in said, f"{label}: refused for another reason: {said[-400:]}"
            shutil.rmtree(root / "runs", ignore_errors=True)
            print(f"generator refuses: {label:<54} -> {expected}")


# G3'lambda (S20 section 2.3), on the assessor's own s10_report: N/A on a pre-S20 log,
# FAIL on batch 68's lambdaFluxMean 0, PASS on the loose replay's 0.99, and the 0.1
# threshold seen from both sides.
def _fct(lines):
    return "".join(
        f"PHASE_CLOT_CONTENT_FCT time={1e-6*(i+1):.6g} activeFaces={a} limitedFaces=0 "
        f"lambdaMin=0 lambdaFluxMean={lam}" + ("" if rule is None else f" zeroFluxRule={rule}")
        + " negAfter=0\n" for i, (a, lam, rule) in enumerate(lines))


def g3_lambda_contract() -> None:
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "assess_case_g3l", Path(__file__).resolve().parent / "assess_case.py")
    ac = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ac)
    cases = (
        ("pre-S20 log, lambda 0", [(40, 0, None)] * 5, None),
        ("S20 log, lambda 0 on every active step (batch 68)", [(40, 0, "exactZero")] * 5, False),
        ("S20 log, loose replay 0.99", [(40, 0.99, "exactZero")] * 5, True),
        ("S20 log, median exactly 0.1", [(40, 0.05, "exactZero"), (40, 0.1, "exactZero"),
                                         (40, 0.2, "exactZero")], True),
        ("S20 log, median 0.0999", [(40, 0.05, "exactZero"), (40, 0.0999, "exactZero"),
                                    (40, 0.2, "exactZero")], False),
        ("S20 log, idle steps do not count", [(0, 0, "exactZero")] * 9 + [(40, 0.99, "exactZero")],
         True),
        ("S20 log, one line not exactZero", [(40, 0.99, "exactZero")] * 4 + [(40, 0.99, "legacy")],
         False),
        ("S20 log, no active face", [(0, 1.0, "exactZero")] * 3, None),
    )
    for label, lines, want in cases:
        got = ac.s10_report(_fct(lines), 4.0)
        assert got["g3_lambda"] is want, f"{label}: g3_lambda {got['g3_lambda']!r}, want {want!r} ({got})"
        if want is None and lines[0][2] is None:
            assert str(got["g3_lambda_note"]).startswith("N/A"), got["g3_lambda_note"]
        print(f"   G3'lambda {label:<52} -> {got['g3_lambda']} (median {got['g3_lambda_median']})")


# S34 CHOICE B, THE DAMAGE SCENARIOS (design 2026-11-19-S34 rev. 3 sections 2.3 and 7; DECISIONS D5; report 17), on the assessor's own s34_report and assess_child's
# Y path: G-S34-WC (the config echo against w_c from the dictionary, NH and LT), G-S34-TEAR (no stretch-branch event below the rupture stretch, volumetric
# counted apart), the event-key sort reported. The fixtures are scripts/check_s34_damage_threshold.py's (one source). Run alone:
#   python3 -B -c "import dry_run; dry_run.s34b_damage_contract()"
def s34b_damage_contract() -> None:
    import importlib.util
    chk_spec = importlib.util.spec_from_file_location("check_s34_dt", CASE.parents[1] / "scripts" / "check_s34_damage_threshold.py")
    chk = importlib.util.module_from_spec(chk_spec)
    chk_spec.loader.exec_module(chk)
    ac = chk.load_assess(chk.ASSESS.read_text(encoding="utf-8"))
    for label, ok in chk.assess_cases(ac) + chk.y_path_cases(ac):
        assert ok, f"S34 choice B: {label}"
        print(f"   S34 choice B {label}")


# THE 5 ms WATCHER'S RECORD (pass 2a): runs/<child>/watcher-verdict.json. The child is
# synthesised COMPLETE (exit 0, "End", the last time at end_time) so the verdict file
# alone must decide: FAIL, WATCHER_ERROR and an unreadable file are STOPPED_BY_WATCHER
# and inadmissible; PASS and NOT_REACHED leave a complete child complete.
WATCHER_RECORDS = {
    "fsf_G4_kxu_r3_40": {"verdict": "FAIL", "clauses": [
        {"clause": "width", "status": "FAIL", "value": 4.54},
        {"clause": "lambda_median", "status": "FAIL", "value": 0.0}],
        "stop": {"touched": True, "acknowledged": "stopAtFile(timeIndex=1053): stopping now after writing"}},
    "fsf_G4_kxu_nor3_40": {"verdict": "PASS", "clauses": [
        {"clause": "width", "status": "REPORTED", "value": 4.54}]},
    "fsf_id": {"verdict": "WATCHER_ERROR", "reason": "no 0.005 frame", "clauses": []},
    "em78_id": "{ not json",
    "xu5_id": {"verdict": "NOT_REACHED", "reason": "the child ended first"},
}


def _write_watcher_records(root: Path) -> None:
    for cid, rec in WATCHER_RECORDS.items():
        (root / "runs" / cid / "watcher-verdict.json").write_text(
            rec if isinstance(rec, str) else json.dumps(rec))


def watcher_stopped(r, code):
    stopped = {"fsf_G4_kxu_r3_40", "fsf_id", "em78_id"}
    for cid in WATCHER_RECORDS:
        c = r["children"][cid]
        if cid in stopped:
            assert c["status"] == "STOPPED_BY_WATCHER", (cid, c["status"])
            assert not c["completed"] and not c["admissible"], (cid, c["completed"], c["admissible"])
        else:
            assert c["status"] == "COMPLETE" and c["admissible"], (cid, c["status"], c["admissible"])
    why = {e["child_id"]: e for e in r["inadmissible"]}
    assert set(why) == stopped, sorted(why)
    assert all(e["status"] == "STOPPED_BY_WATCHER" and e["why"].startswith("STOPPED_BY_WATCHER")
               for e in why.values()), why
    assert why["fsf_G4_kxu_r3_40"]["why"].endswith("['width', 'lambda_median'])"), why
    assert r["children"]["em78_id"]["watcher_verdict"]["verdict"] == "UNREADABLE"
    assert r["children"]["fsf_G4_kxu_r3_40"]["watcher_verdict"]["stop"]["touched"] is True



def main() -> int:
    # S21 (docket 20261005-1621, pipeline pass 2b): the kept set only. Every
    # scenario below runs on the 18 kept children (+ the 8 S22 twins) of throat_embolus, xu2017_fig5
    # and throat_free_shell; the scenarios of the retired series (growth,
    # required strength, demonstration, transport, tear, source 33, deformation)
    # and the generator negatives of the deleted refusals are cut (the pre-S21
    # file: release-4198bb17).
    KEPT = KEPT_CHILDREN   # the 18 kept children + the 8 S22 validation twins of BATCH 71 + the 4 S23 twins of BATCH 72 + the 2 production children of BATCH 73 + the 1 diagnostic child of BATCH 74 + the 1 re-run child of BATCH 75

    def healthy(r, code):
        assert code == 0, f"exit {code}"
        assert r["children_total"] == KEPT, r["children_total"]
        assert r["children_admissible"] == r["children_total"], r["inadmissible"]
        assert r["library_compiled"]
        assert all(c["status"] == "COMPLETE" for c in r["children"].values()), sorted(
            (k, c["status"]) for k, c in r["children"].items() if c["status"] != "COMPLETE")
        assert r["xu2017_fig5"], "no Xu report"
        assert [(e["pair_id"], e["status"]) for e in r["y_rt"]] == [("Y80_RT", "PASS"), ("Y80_RT86", "PASS")], ("the symmetric Y's two restart pairs (100 -> 105 and the confirming 86 -> 105, on the same A) on an exact synthetic restart", r.get("y_rt"))
    exercise("healthy", variant(), healthy)

    def compile_failed(r, code):
        assert code == 1 and not r["library_compiled"]
    exercise("compile_failed", variant(), compile_failed, build_log=BAD_BUILD)

    # A LOCAL RUN HAS NO log.Allwmake (OI-102): the compile check is NOT CHECKED, said so, and the exit status
    # follows the children alone. On Colab the log always exists, so a missing-then-empty or error log is still
    # a FAIL: the empty log below must fail exactly like the error log above.
    def local_no_build_log(r, code):
        assert code == 0, f"exit {code}"
        assert r["library_compiled"] is None, r["library_compiled"]
        assert r["library_compile_check"].startswith("NOT_CHECKED"), r["library_compile_check"]
        assert r["children_admissible"] == r["children_total"], r["inadmissible"]
    exercise("local_no_build_log", variant(), local_no_build_log, build_log=None)

    def empty_build_log(r, code):
        assert code == 1 and r["library_compiled"] is False, (code, r["library_compiled"])
        assert r["library_compile_check"].startswith("CHECKED"), r["library_compile_check"]
    exercise("empty_build_log", variant(), empty_build_log, build_log="")

    # AN INADMISSIBLE CHILD MUST BE NAMED AND EXCLUDED, never averaged in.
    def only(cid, reason=None):
        def check(r, code):
            bad = [e["child_id"] for e in r["inadmissible"]]
            assert bad == [cid], bad
            if reason:
                assert reason in r["children"][cid]["bounds_reason"], r["children"][cid]["bounds_reason"]
        return check
    exercise("crashed_child_is_excluded_and_named",
             variant(fsf_G4_kxu_v250=dict(exit_code=136)), only("fsf_G4_kxu_v250"))
    exercise("incomplete_child_is_excluded",
             variant(em76_G4_s18=dict(short=True)), only("em76_G4_s18"))
    exercise("nan_field_is_inadmissible",
             variant(xu5_g500=dict(nan_field=True)), only("xu5_g500", "non-finite"))

    # THE PHASE FIELD AFTER S6c-2 (q, thetaC, thetaH; no c): the reconstruction
    # c = 2q - 1 must give exactly the same report as the legacy fixture.
    def theta_native_matches(base):
        def check(r, code):
            assert code == 0, f"exit {code}"
            diffs = report_differences(base, r)
            assert not diffs, "theta-native report differs:\n  " + "\n  ".join(diffs[:12])
        return check
    baseline = exercise("healthy_baseline_for_theta_native", variant(), healthy)
    exercise("theta_native_grades_identically", variant(),
             theta_native_matches(baseline), every_child={"theta_native": True})
    exercise("out_of_bounds_phase_is_seen_in_theta",
             variant(fsb_ctl_r3=dict(c_extreme=1.5)), only("fsb_ctl_r3", "phase out of bounds"),
             every_child={"theta_native": True})
    exercise("out_of_bounds_phase_is_excluded",
             variant(fsb_ctl_r3=dict(c_extreme=1.5)), only("fsb_ctl_r3", "phase out of bounds"))
    # BATCH 79, the Y gate's child, end to end through assess_case.main on the synthetic returned case (y_synth on the replica's real cells): READY when clean (the healthy
    # scenario above), a run that stopped early is INCOMPLETE and named, a planted defect makes the child NOT_READY by the gate it names (never inadmissible: the measurement exists).
    exercise("y_gate_child_stopped_early_is_excluded_and_named",
             variant(B79_Y_GATE=dict(short=True)), only("B79_Y_GATE", "did not complete"))

    def y_not_ready(gate):
        def check(r, code):
            assert code == 0 and not r["inadmissible"], (code, r["inadmissible"])
            y = r["children"]["B79_Y_GATE"]
            assert y["y_gate_verdict"] == "NOT_READY" and y["y_gate"]["failing"] == [gate], (y["y_gate_verdict"], y["y_gate"]["failing"])
        return check
    exercise("y_gate_child_with_a_wrong_split_is_not_ready_by_gate_2",
             variant(B79_Y_GATE=dict(y_options=dict(split=0.809042))), y_not_ready("g2"))
    exercise("y_gate_child_with_a_misset_drive_is_not_ready_by_gate_5",
             variant(B79_Y_GATE=dict(y_options=dict(q0_scale=1.01))), y_not_ready("g5"))
    exercise("y_gate_child_with_a_step_3pct_high_is_still_ready",
             variant(B79_Y_GATE=dict(y_options=dict(dt=1.03 * 3.1188e-06))), healthy)
    run_direct("y_gate_one_child_matrix_is_assessed_ready_and_a_wrong_split_not_ready", y_gate_only_matrix)
    run_direct("y_launch_trees_are_assessed_exit_0_with_y_gate_and_y_rt", y_launch_trees)
    run_direct("y_plug_chains_of_two_sessions_merge_and_score_both_chains", y_plug_chain_scenarios)
    run_direct("s19_source_errors_are_case_relative_not_the_temporary_directory", s19_source_errors_are_case_relative)
    # THE SYMMETRIC Y (BATCH 80/81; case-engineer 27b), end to end through assess_case.main on y_synth / y_rt_synth cases. The symmetric gates read gate 2 as |q1/q0 - 0.5| <= 1e-7:
    # a 3e-5 split error (the size of a 1e-9 m mirror defect, design 6 A item 2) and one outlet face's flux on the wrong daughter (about 2e-2) are NOT_READY by gate 2.
    def ys_not_ready(cid, gate):
        def check(r, code):
            assert code == 0 and not r["inadmissible"], (code, r["inadmissible"])
            y = r["children"][cid]
            assert y["y_gate_verdict"] == "NOT_READY" and gate in y["y_gate"]["failing"], (cid, y["y_gate_verdict"], y["y_gate"]["failing"])
            assert y["y_gate"]["g2"]["verdict"] == "FAIL", y["y_gate"]["g2"]["verdict"]
        return check
    exercise("ys794_gate_child_with_a_3e-5_asymmetry_is_not_ready_by_gate_2",
             variant(Y80_YS794_FLOW=dict(y_options=dict(split=0.5 + 3e-5))), ys_not_ready("Y80_YS794_FLOW", "g2"))
    exercise("ys850_gate_child_with_a_swapped_outlet_face_flux_is_not_ready_by_gate_2",
             variant(Y80_YS850_FLOW=dict(y_options=dict(swap_faces=(54, 0)))), ys_not_ready("Y80_YS850_FLOW", "g2"))
    exercise("ys_gate_child_stopped_early_is_excluded_and_named", variant(Y80_YS850_FLOW=dict(short=True)), only("Y80_YS850_FLOW", "did not complete"))
    # the restart pair: an exact restart PASSES (the healthy scenario); one unit in the last place of one field of RT_B's step-105 directory, or of one logged deltaT, is FAIL
    # (the children are COMPLETE: the measurement exists), and a leg 2 that stopped early is INCOMPLETE and named.
    def y_rt_status(want, want86="PASS"):
        def check(r, code):
            assert code == 0 and not r["inadmissible"], (code, r["inadmissible"])
            assert [(e["pair_id"], e["status"]) for e in r["y_rt"]] == [("Y80_RT", want), ("Y80_RT86", want86)], r.get("y_rt")
        return check
    exercise("y_rt_one_ulp_in_a_field_is_fail", variant(Y80_RT_B=dict(y_options=dict(ulp="q"))), y_rt_status("FAIL"))
    exercise("y_rt_one_ulp_in_a_logged_dt_is_fail", variant(Y80_RT_B=dict(y_options=dict(dt_ulp=True))), y_rt_status("FAIL"))
    exercise("y_rt_a_cold_leg_2_is_void_not_pass", variant(Y80_RT_B=dict(y_options=dict(cold_b=True))), y_rt_status("VOID"))
    exercise("y_rt_leg_2_stopped_early_is_excluded_and_named", variant(Y80_RT_B=dict(short=True)), only("Y80_RT_B", "did not reach step"))
    # the confirming pair Y80_RT86 (BATCH 82; A = the same Y80_RT_A): the same planted defects on Y80_RT86_B move ONLY its own pair (the other stays PASS)
    exercise("y_rt86_one_ulp_in_a_field_is_fail", variant(Y80_RT86_B=dict(y_options=dict(ulp="q"))), y_rt_status("PASS", "FAIL"))
    exercise("y_rt86_one_ulp_in_a_logged_dt_is_fail", variant(Y80_RT86_B=dict(y_options=dict(dt_ulp=True))), y_rt_status("PASS", "FAIL"))
    exercise("y_rt86_a_cold_leg_2_is_void_not_pass", variant(Y80_RT86_B=dict(y_options=dict(cold_b=True))), y_rt_status("PASS", "VOID"))
    exercise("y_rt86_a_b_built_for_another_leg_1_stop_is_void", variant(Y80_RT86_B=dict(y_options=dict(child_json_leg1=90))), y_rt_status("PASS", "VOID"))
    exercise("y_rt86_leg_2_stopped_early_is_excluded_and_named", variant(Y80_RT86_B=dict(short=True)), only("Y80_RT86_B", "did not reach step"))
    exercise("y_plug_child_stopped_early_is_excluded_and_named", variant(Y81_YS794_PLUG=dict(short=True)), only("Y81_YS794_PLUG", "did not reach the end time"))
    exercise("y_plug_ys850_child_stopped_early_is_excluded_and_named", variant(Y81_YS850_PLUG=dict(short=True)), only("Y81_YS850_PLUG", "did not reach the end time"))
    # MISSING FIELDS MUST NOT PASS VACUOUSLY.
    exercise("missing_fields_are_inadmissible",
             variant(em79_G4_s18p_Cnp=dict(omit_fields=True)), only("em79_G4_s18p_Cnp"))

    # THE 5 ms WATCHER'S RECORD: a stopped child is STOPPED_BY_WATCHER, never complete.
    exercise("a_watcher_stopped_child_is_never_complete", variant(), watcher_stopped,
             after=_write_watcher_records)
    run_direct("g3_lambda_is_na_before_s20_and_fails_on_lambda_0", g3_lambda_contract)
    run_direct("s34b_wc_echo_and_no_tear_below_rupture", s34b_damage_contract)
    # G3'lambda IS AN ADMISSIBILITY GATE (S20 section 2.3; docket 20261005-1621 report 21):
    # an otherwise healthy child whose S20-format FCT lines read lambdaFluxMean 0 is
    # inadmissible and named for it; its S20 twin at 0.99 and a pre-S20 log at 0 (N/A)
    # stay admissible.
    exercise("g3_lambda_0_on_s20_log_is_inadmissible",
             variant(fsf_G4_kxu_v250=dict(fct=(0, "exactZero"))),
             only("fsf_G4_kxu_v250", "G3'lambda: the median lambdaFluxMean"))
    for g3l_label, g3l_fct in (("g3_lambda_0p99_on_s20_log_is_admissible", (0.99, "exactZero")),
                               ("g3_lambda_0_on_pre_s20_log_is_na", (0, None))):
        def g3l_kept(r, code, _fct=g3l_fct):
            healthy(r, code)
            s10 = r["children"]["fsf_G4_kxu_v250"]["s10"]
            want = None if _fct[1] is None else True
            assert s10["g3_lambda"] is want, (s10["g3_lambda"], s10["g3_lambda_note"])
            assert s10["fct_records"] > 1, s10["fct_records"]
        exercise(g3l_label, variant(fsf_G4_kxu_v250=dict(fct=g3l_fct)), g3l_kept)
    run_direct("s21_generator_refuses_built_in_and_deleted_keys", s21_generator_negatives)
    run_direct("s22_generator_refuses_bad_solver_keys", s22_generator_negatives)
    run_direct("y_gate_generator_refuses_bad_y_keys_and_schedule", y_gate_generator_negatives)
    run_direct("s23_generator_refuses_bad_tear_ratio", s23_generator_negatives)
    run_direct("s25_build1_refusals_gamma_scaling_and_assessor_fields", s25_build1_checks)
    run_direct("s25_build2_lt_refusals_generator_and_assessor_gates", s25_build2_checks)
    run_direct("s251_restart_phiskel_refusal_and_old_time_primes", s251_checks)
    run_direct("s26_dt_bound_refusals_assessor_gates_and_paired_compare", s26_checks)
    run_direct("s261_scorer_self_test_kept", s261_checks)
    run_direct("s262_wideclot_scorer_mesh_rows_generator_pins_restart_and_launches", s262_checks)
    run_direct("ymm_units_scoring_mesh_start_generator_negatives_expectation_batch87_and_runner", ymm_checks)
    run_direct("ymca_batch88_frames_seed_and_restart_replays", ymca_checks)
    run_direct("ymcu_batch89_frames_and_seed_replays", ymcu_checks)
    run_direct("s32_restart_probes_generation_negatives_and_real_tarball_restart", s32_probe_checks)
    run_direct("s33_tooling_a_h_entry_oi123_and_mca_nt", s33_tooling_checks)
    run_direct("s34_flat_fork_tip_tear_children_refusals_and_batch_91", s34tt_checks)
    run_direct("s34fd_fixed_dt_probe_refusals_and_batches_92_and_94", s34fd_checks)
    run_direct("probe96_late_slide_generator_refusals_and_can_fail", lambda: probe96_checks("refusals"))
    run_direct("probe96_late_slide_children_files_and_batch_96", lambda: (probe96_checks("gen"), probe96_checks("batch")))
    run_direct("probe96_late_slide_driver_on_a_synthetic_source", lambda: probe96_checks("driver"))
    run_direct("probe96_late_slide_g0_and_driver_on_run_d_real_tarball", lambda: probe96_checks("real"))
    run_direct("ax_solver_gate_three_wedge_refusals_marker_and_single_site_fixtures", ax_solver_gate_checks)
    run_direct("ax_checks_units_mesh_generator_caps_expectation_batch_93_runner_and_scoring", ax_checks)
    run_direct("s27_kernel_tests_e_keys_parse_and_g3_refusals", s27_checks)


    # --- THE PARSER ITSELF --------------------------------------------------
    #
    # The debond line was matched by one long positional regex. Adding
    # reformedFaces and injuryFaces to the solver stopped it matching at all,
    # and the symptom is indistinguishable from a run that never debonded:
    # silence. Key-based parsing tolerates new fields; a REMOVED field must
    # raise. Checked directly, because no fixture can cover a format that does
    # not exist yet.
    def parser_contract():
        from assess_case import parse_debond
        base = (
            "PHASE_CLOT_DEBOND time=0.5 newFaces=1 debondedFaces=3 "
            "bondedClotFaces=57 wallFaces=160 debondedArea=6.75e-12 "
            "peakTraction=0.79 peakTractionAny=0.79 strength=0.8 "
            "utilisation=0.99"
        )
        # An OLD log, from before the change, must still parse -- and must
        # read as "no re-adhesion", which is the truth for those runs.
        old = parse_debond(base)
        assert len(old) == 1 and old[0]["reformed_faces"] == 0, old
        assert old[0]["injury_faces"] == 160, old

        # A NEW log, and a FUTURE one with a field nobody has written yet.
        new = parse_debond(
            base.replace("newFaces=1", "newFaces=1 reformedFaces=2")
                .replace("wallFaces=160", "injuryFaces=60 wallFaces=160")
            + " someFieldFromNextYear=7"
        )
        assert new[0]["reformed_faces"] == 2, new
        assert new[0]["injury_faces"] == 60, new

        # A field REMOVED must be loud, not silent.
        try:
            parse_debond(base.replace("peakTraction=0.79 ", ""))
        except ValueError as e:
            assert "peakTraction" in str(e), e
        else:
            raise AssertionError("a missing required field parsed silently")
    run_direct("debond_parser_tolerates_new_fields_and_refuses_missing_ones",
               parser_contract)

    # The SAME defect, in the body-velocity line, found the hard way. It went
    # unnoticed for three runs because this dry run's fixture emitted the old
    # format, so the fixture and the regex agreed with each other and both
    # disagreed with the solver. Run 20260813-084207 came back with
    # body_velocity_m_s = null on a run that translated 49 cells.
    def body_velocity_contract():
        from assess_case import parse_body_velocity
        base = (
            "PHASE_CLOT_BODY_VELOCITY time=0.05 Ux=1.67e-03 Uy=0 "
            "UyDiscarded=-9.1e-05 crossFraction=0.054 axisTilt=0.031 "
            "bandCells=1016 freeStreamUx=3.21e-03 ratioToFreeStream=0.521"
        )
        rows = parse_body_velocity(base + " someFieldFromNextYear=7\n")
        assert len(rows) == 1, rows
        assert rows[0]["Ux"] == 1.67e-03, rows
        assert rows[0]["ratioToFreeStream"] == 0.521, rows
        assert rows[0]["axisTilt"] == 0.031, rows

        # The zero-body branch prints a shorter line; it must still parse.
        assert parse_body_velocity(
            "PHASE_CLOT_BODY_VELOCITY time=0.01 Ux=0 Uy=0 bandCells=0 "
            "freeStreamUx=3.2e-03 ratioToFreeStream=0\n"
        )[0]["Ux"] == 0.0

        for gone in ("Ux", "ratioToFreeStream", "freeStreamUx"):
            try:
                parse_body_velocity(re.sub(rf"\b{gone}=\S+ ?", "", base))
            except ValueError as e:
                assert gone in str(e), e
            else:
                raise AssertionError(f"{gone} vanished silently")
    run_direct("body_velocity_parser_refuses_a_changed_log_format",
               body_velocity_contract)

    # --- COHESIVE TEAR: the redirect -------------------------------------
    #
    # "We want to see the detachment of the blood clot FROM THE CLOT BODY.
    # Right now I see the entire clot is sliding away, which is not realistic
    # and it is not observed from any experiments." The series answers that by
    # welding the wall and weakening the body. Three things can quietly undo
    # it, and each has a scenario.

    # 5. A MISSING SHELL FIELD MUST BE NAMED. The solver refuses it outright,
    #    but a log from before that refusal, or a child whose initialiser was
    #    skipped, would otherwise report a core of None and read as a clean
    #    single-material run.
    def missing_shell_field():
        import assess_case as A
        with tempfile.TemporaryDirectory(prefix="am2020-cs-") as tmp:
            case = Path(tmp) / "c"
            (case / "0").mkdir(parents=True)
            (case / "0.01").mkdir()
            write_scalar(case / "0" / "Ccy", [0.5e-6] * 10)
            write_scalar(case / "0.01" / "Dg", [0.99] * 10)
            spec = {"series": "source33_replication", "DgDetach": 0.95,
                    "core_shell": True,
                    "geometry": {"h_m": 7.5e-07},
                    "clot": {"height_m": 1.275e-05}}
            out = A.tear_measurement(case, spec)
            assert out["core_shell"] is True, out
            assert "0/shell is missing" in out["reason_core_shell"], out
            assert out["core_survived"] is None, out
    run_direct("a_core_shell_child_without_a_shell_field_says_so",
               missing_shell_field)

    # THE GENERATOR MUST REFUSE the configuration that produced nine nulls.
    # A reporting test cannot catch this: by the time the assessor runs, the
    # measurement is already missing and "no PHASE_CLOT_DEBOND lines" is the
    # honest thing for it to say. The refusal has to happen at generation.
    import copy
    with tempfile.TemporaryDirectory(prefix="am2020-main-gen-") as tmp:
        root = build_case(Path(tmp))
        shutil.rmtree(root / "runs")
        controls_path = root / "constant" / "mainCaseControls.json"
        # Snapshot ONCE. Re-reading the file each time would mutate an
        # already-mutated control set, and the second case would fail for the
        # first one's reason -- a test that passes while checking nothing.
        pristine = controls_path.read_text()
        for label, mutate, expected in (
            ("a misspelt network_pressure_weight",
             lambda c: _s16(c, "em76_G4_s18", network_pressure_weight="contentratio"),
             "network_pressure_weight 'contentratio' is not one of"),
            ("the content weight with no residual ramp",
             lambda c: _s16(c, "em76_G4_s18", residual_chi=0.0),
             "network_pressure_weight contentRatio ramps to zero below residual_chi"),
            ("a misspelt proj_site_log",
             lambda c: _s16(c, "em78_G4_s18p_ctl", proj_site_log="on"),
             "proj_site_log 'on' is not one of no, yes."),
            ("em78 drifting from em76",
             lambda c: _s16(c, "em78_G4_s18p_ctl", k0p_m2=2e-13),
             "S18p parent check: em78_G4_s18p_ctl differs from em76_G4_s18 in k0p_m2"),
            ("em79 without its reverted switch",
             lambda c: _s16(c, "em79_G4_s18p_Cnp", network_pressure_weight="contentRatio"),
             "S18p parent check: em79_G4_s18p_Cnp does not differ from em76_G4_s18 "
             "in its named key network_pressure_weight"),
            *S19_REFUSALS,
        ):
            broken = copy.deepcopy(json.loads(pristine))
            mutate(broken)
            controls_path.write_text(json.dumps(broken, indent=2))
            done = generate_whole(root)        # S33: see s22_generator_negatives
            if done.returncode == 0:
                raise AssertionError(
                    f"the generator ACCEPTED {label}; it must refuse"
                )
            message = (done.stdout + done.stderr).strip().splitlines()[-1]
            if expected not in message:
                raise AssertionError(
                    f"the generator refused {label} for the WRONG reason: "
                    f"{message}"
                )
            print(f"generator refuses: {label:<42} -> {message[:78]}")
            if (root / "runs").exists():
                shutil.rmtree(root / "runs")

        controls_path.write_text(pristine)

    # ---- THE TWO-VELOCITY GATE: FIRES, DOES NOT FIRE SPURIOUSLY, AND IS
    #      NOT SET BELOW THE PHYSICS ----
    #
    # Written at the same time as the guard, not after. The last two guards
    # added to this case read correctly, reviewed correctly, and did nothing:
    # one sat inside the block it was guarding, and one was piped through
    # `tail` so the shell reported the pipe's exit code. A guard that cannot
    # fail has not passed -- and a guard that cannot PASS is just as useless,
    # which this project has now produced four times.
    import assess_case as ac

    line = (
        "PHASE_CLOT_SKELETON_VELOCITY time=0.0095 clotCells=9577 "
        "meanVsOverU={mean} maxVsOverU={mx} exceedFraction={bare} "
        "exceedFractionMargin={marg} vsMargin=1.1 "
        "maxVs=1.2e-02 maxU=1.1e-02 maxPhiS=0.0099"
    )

    def kv(**kw):
        got = ac.parse_skeleton_velocity(line.format(**kw))
        if not got:
            raise AssertionError(
                "parse_skeleton_velocity found NOTHING in a well-formed line; "
                "the gate would silently pass on every run"
            )
        return got[-1]

    # 1. It fires on the measured pathology of run 20260904-214345.
    bad = kv(mean=1.4, mx=3.2, bare=0.883, marg=0.62)
    if abs(bad["exceedFraction"] - 0.883) > 1e-12:
        raise AssertionError(f"misread exceedFraction: {bad}")
    if not (bad["exceedFractionMargin"] > ac.VS_EXCEED_LIMIT):
        raise AssertionError(
            f"VS_EXCEED_LIMIT is {ac.VS_EXCEED_LIMIT}, which PASSES the "
            f"pathology measured in run 20260904-214345. The gate is inert."
        )
    print(f"gate fires:   the pathology (mean 1.4, max 3.2) exceeds the "
          f"{100 * ac.VS_EXCEED_LIMIT:.0f}% margin limit")

    # 2. IT DOES NOT FIRE ON THE GENUINE FREE-ELEMENT SLIP. This is the test
    #    that would have caught the gate as first written. Solving the 2x2 for
    #    an unsupported element gives u - v -> phi_s*grad(p)/K = 5.2e-05 m/s,
    #    about 0.5% of |U| -- so a correct run can have most clot cells barely
    #    above 1.0 while none is above 1.1. A gate on the BARE count fails it.
    fine = kv(mean=1.004, mx=1.02, bare=0.71, marg=0.0)
    if fine["exceedFractionMargin"] > ac.VS_EXCEED_LIMIT:
        raise AssertionError(
            "the gate rejects a run whose only excess is the genuine "
            "phi_s*grad(p)/K free-element slip (bare count 71%, margin count "
            "0%). It is set below the physics and no correct run could pass."
        )
    print("gate passes:  a 71% BARE count that is entirely the genuine 0.5% "
          "free-element slip")

    # 2b. THE WHOLE-FIELD BOUND, which is a DIFFERENT quantity from the three
    #     above. Those are clot cells only; maxVs is gMax over everything.
    #     Run 20260905-191135 diverged with maxVs/maxU = 237.7 while its
    #     clot-cell metrics were indistinguishable from the run before it --
    #     the runaway was in the LUMEN and no clot-cell gate could see it.
    wf = kv(mean=0.9387, mx=1.489, bare=0.20, marg=0.0133)
    if wf["maxVs"] / wf["maxU"] > ac.VS_WHOLE_FIELD_LIMIT:
        raise AssertionError(
            "the synthetic line's own maxVs/maxU already trips the bound; "
            "this test cannot demonstrate anything"
        )
    ratio_bad = 237.7
    if not (ratio_bad > ac.VS_WHOLE_FIELD_LIMIT):
        raise AssertionError(
            f"VS_WHOLE_FIELD_LIMIT is {ac.VS_WHOLE_FIELD_LIMIT}, which PASSES "
            f"the 237.7 measured on run 20260905-191135. The gate is inert."
        )
    ratio_survivor = 6.357
    if ratio_survivor > ac.VS_WHOLE_FIELD_LIMIT:
        raise AssertionError(
            f"the bound rejects run 20260905-113709 at {ratio_survivor}, the "
            f"longest-surviving two-velocity run. No clean run exists to "
            f"calibrate against, so the bound must not be set below the best "
            f"behaviour yet observed."
        )
    print(f"gate fires:   whole-field maxVs/maxU {ratio_bad} "
          f"(20260905-191135, runaway in the LUMEN)")
    print(f"gate passes:  {ratio_survivor} (20260905-113709, best so far); "
          f"clot-cell metrics alone would have passed BOTH")

    # 3. A missing key must RAISE, not quietly yield a passing dict.
    try:
        ac.parse_skeleton_velocity(
            "PHASE_CLOT_SKELETON_VELOCITY time=0.0095 clotCells=9577 "
            "meanVsOverU=1.4 maxVsOverU=3.2 exceedFraction=0.883 "
            "maxVs=1.2e-02 maxU=1.1e-02"
        )
    except ValueError as error:
        if "exceedFractionMargin" not in str(error):
            raise AssertionError(
                f"a line missing exceedFractionMargin raised for the wrong "
                f"reason: {error}"
            ) from error
        print("gate refuses: a line with no exceedFractionMargin is an error, "
              "not a pass")
    else:
        raise AssertionError(
            "parse_skeleton_velocity ACCEPTED a line with no "
            "exceedFractionMargin; the gate would report nothing exceeded on "
            "a run where the solver never printed the number"
        )

    # ---- THE CONSERVATION GATE: FIRES ON THE 4x, PASSES THE CLEAN RUNS,
    #      AND IS NOT GATED ON A QUANTITY THAT CHANGES SIGN ----
    #
    # Every number below is measured from logs on disk, not invented. The
    # gate this replaces did not exist: PHASE_CLOT_MASS had been printing a
    # closed budget every step for weeks and assess_case.py never parsed it,
    # so run 20260905-054441 grew the clot 4.0x with 98% of the growth in the
    # residual and was reported as a CFL crash.

    # S6c-2: THE TAG AND THE CURRENCY CHANGED, THE MEASUREMENT DID NOT.
    #
    # The numbers below are the measured em_2vel volumes and residuals in c
    # currency. The drift gate is a RATIO -- drift/V0 and V_final/V0 -- so it
    # is invariant to the constant theta_ref between the two currencies, and
    # the fixture keeps reproducing the measured +3.21 and 4.0x without
    # rescaling. That invariance is the reason this fixture is still valid
    # evidence and not a number carried across a definition change.
    def mass_line(t, vol, res, dvdt):
        return (
            f"PHASE_CLOT_CONTENT_BALANCE time={t} contentVolume={vol} "
            f"contentOuterFlux=0 contentTransferRate=0 "
            f"detachedContentRate=0 contentRemoved=0 thetaRef=0.45 "
            f"contentResidual={res} contentDVdt={dvdt}\n"
        )

    # 1. IT FIRES on run 20260905-054441 child em_2vel. Two samples whose
    #    trapezoid reproduces the measured driftFraction of +3.21.
    #    residual 3.05e-13 held over 0.01418 s against V0 = 1.348e-15.
    bad_text = (
        mass_line("1.506024096e-06", "1.348e-15", "8.38e-21", "3.58e-15")
        + mass_line("0.01417629179", "5.386e-15", "3.0567e-13", "1.49e-13")
    )
    bad_rows = ac.parse_clot_mass(bad_text)
    if len(bad_rows) != 2:
        raise AssertionError(
            f"parse_clot_mass found {len(bad_rows)} of 2 well-formed lines; "
            f"the conservation gate would silently pass on every run"
        )
    bad_drift = ac.clot_volume_drift(bad_rows)
    if not (abs(bad_drift["drift_fraction"]) > ac.CLOT_DRIFT_LIMIT):
        raise AssertionError(
            f"CLOT_DRIFT_LIMIT is {ac.CLOT_DRIFT_LIMIT}, which PASSES the "
            f"+3.21 drift measured on em_2vel, a run that grew the clot 4x. "
            f"The gate is inert. Got {bad_drift['drift_fraction']:+.4f}"
        )
    if not (3.0 < bad_drift["drift_fraction"] < 3.4):
        raise AssertionError(
            f"the drift integral does not reproduce the measured +3.21: "
            f"got {bad_drift['drift_fraction']:+.4f}"
        )
    if not (3.9 < bad_drift["volume_ratio"] < 4.1):
        raise AssertionError(
            f"volume_ratio should be the measured 4.0x, got "
            f"{bad_drift['volume_ratio']:.3f}"
        )
    print(f"gate fires:   em_2vel drift {bad_drift['drift_fraction']:+.2f} of "
          f"V0, clot at {bad_drift['volume_ratio']:.2f}x initial volume")

    # 2. IT DOES NOT FIRE on the five g-children, which conserve to the
    #    discretisation floor of -1e-05 under the corrected budget. Their
    #    carrier is solenoidal, and for a solenoidal carrier the bounded and
    #    conservative operators are identical, so this is the floor of the
    #    closure actually in use. A limit set anywhere near it would be
    #    unpassable, which this project has now produced four times.
    ok_text = (
        mass_line("1.5e-06", "1.348e-15", "-1e-21", "3.5e-15")
        + mass_line("0.03", "1.483e-15", "-4.4933e-19", "2.8e-15")
    )
    ok_drift = ac.clot_volume_drift(ac.parse_clot_mass(ok_text))
    if abs(ok_drift["drift_fraction"]) > ac.CLOT_DRIFT_LIMIT:
        raise AssertionError(
            f"the gate rejects the g-sweep, which conserves clot volume to "
            f"the 3e-4 discretisation floor. It is set below the numerics "
            f"and no correct run could pass. Got "
            f"{ok_drift['drift_fraction']:+.6f}"
        )
    if not (-1.5e-5 < ok_drift["drift_fraction"] < -0.7e-5):
        raise AssertionError(
            f"the synthetic does not reproduce the MEASURED -0.00001 floor, "
            f"so 'passes' here would be demonstrating nothing: got "
            f"{ok_drift['drift_fraction']:+.6f}"
        )
    print(f"gate passes:  the g-sweep floor "
          f"{ok_drift['drift_fraction']:+.5f} of V0 "
          f"({abs(ac.CLOT_DRIFT_LIMIT / ok_drift['drift_fraction']):.0f}x "
          f"margin)")

    # 3. IT DOES NOT FIRE on em_free's bondHold-carrier error (+0.00478).
    #    That is 480x the floor and a real defect, but its final volume ratio
    #    is 1.10 -- indistinguishable from the clean runs -- so failing it
    #    would discard a scientifically usable run. The fix for em_free is the
    #    carrier, not the threshold.
    ef_text = (
        mass_line("1.5e-06", "1.348e-15", "1e-19", "3.5e-15")
        + mass_line("0.03", "1.480e-15", "2.1477e-16", "-2.6e-15")
    )
    ef_drift = ac.clot_volume_drift(ac.parse_clot_mass(ef_text))
    if abs(ef_drift["drift_fraction"]) > ac.CLOT_DRIFT_LIMIT:
        raise AssertionError(
            f"the gate rejects em_free, whose 0.5% drift leaves the final "
            f"volume ratio at 1.10, the same as the clean runs. Got "
            f"{ef_drift['drift_fraction']:+.5f}"
        )
    print(f"gate passes:  em_free's bondHold error "
          f"{ef_drift['drift_fraction']:+.5f} of V0 (real, but harmless)")

    # 4. THE INSTANTANEOUS RATIO IS NOT THE GATE, and this is why. On the
    #    g-children |residual|/|dVdt| reaches 58.2 and on em_free 974, both
    #    while conserving volume -- dV/dt passes through zero and the ratio is
    #    evaluated on a sign change. That is the identical defect that made
    #    the first exceedFraction gate flaky.
    sign_change = ac.clot_volume_drift(ac.parse_clot_mass(
        mass_line("1e-06", "1.348e-15", "5.82e-18", "1e-19")
    ))
    if abs(sign_change["drift_fraction"]) > ac.CLOT_DRIFT_LIMIT:
        raise AssertionError(
            "a single step with |residual|/|dVdt| = 58 -- a sign change in "
            "dV/dt, not a conservation failure -- trips the gate. The gate "
            "has been written on the instantaneous ratio after all."
        )
    print("gate passes:  a step at |res|/|dVdt| = 58 (a dV/dt sign change)")

    # 5. A missing key must RAISE, not quietly yield a passing dict.
    try:
        ac.parse_clot_mass(
            "PHASE_CLOT_CONTENT_BALANCE time=0.03 contentVolume=1.48e-15 "
            "contentOuterFlux=0 contentTransferRate=0 "
            "detachedContentRate=0 thetaRef=0.45 contentDVdt=2.8e-15"
        )
    except ValueError as error:
        if "contentResidual" not in str(error):
            raise AssertionError(
                f"a line missing contentResidual raised for the wrong "
                f"reason: {error}"
            ) from error
        print("gate refuses: a line with no contentResidual is an error, "
              "not a pass")
    else:
        raise AssertionError(
            "parse_clot_mass ACCEPTED a line with no contentResidual; the "
            "would report perfect conservation on a run where the solver "
            "never printed the number"
        )

    # ---- THE Wp-q ENVELOPE GUARD ----
    #
    # An envelope, not a conservation law: WpDevMax = max|Wp - q| is exactly
    # zero only in the zero-diffusivity gate_a_exact test. Every number below
    # is measured from logs on disk.

    def plate_line(t, dev):
        return (
            f"PHASE_CLOT_PLATELET time={t} wMax=1 wMin=0.3 VnMagMax=3.75e-05 "
            f"wOverBound=0 WpDevMax={dev} qMin=1e-06 wDevBlood=0.1\n"
        )

    # 1. IT FIRES on run 20260904-214345 em_2vel, which reached 0.9926 -- w
    #    driven to ~0, total local platelet depletion.
    pk_bad = max(r["WpDevMax"] for r in ac.parse_platelet(
        plate_line("0.001", "0.0021") + plate_line("0.02", "0.9926")))
    if not (pk_bad > ac.WP_DEV_LIMIT):
        raise AssertionError(
            f"WP_DEV_LIMIT is {ac.WP_DEV_LIMIT}, which PASSES the 0.9926 "
            f"measured on run 20260904-214345. The guard is inert."
        )
    print(f"gate fires:   Wp-q peak {pk_bad:.4f} (20260904-214345 em_2vel)")

    # 2. IT DOES NOT FIRE on the widest one-velocity run measured, th_break /
    #    em_free at 0.1114. A limit below that would reject every main-case
    #    child ever run, since D > 0 and growth are both on by design.
    pk_ok = max(r["WpDevMax"] for r in ac.parse_platelet(
        plate_line("0.001", "0.0021") + plate_line("0.03", "0.1114")))
    if pk_ok > ac.WP_DEV_LIMIT:
        raise AssertionError(
            f"the guard rejects th_break/em_free at {pk_ok}, the widest "
            f"one-velocity value ever measured. It is set inside the normal "
            f"operating envelope and no main-case child could pass."
        )
    print(f"gate passes:  Wp-q peak {pk_ok:.4f} (widest one-velocity run, "
          f"{ac.WP_DEV_LIMIT / pk_ok:.1f}x margin)")

    # 3. A missing key must RAISE.
    try:
        ac.parse_platelet(
            "PHASE_CLOT_PLATELET time=0.03 wMax=1 wMin=0.3 VnMagMax=3.75e-05 "
            "wOverBound=0 qMin=1e-06 wDevBlood=0.1"
        )
    except ValueError as error:
        if "WpDevMax" not in str(error):
            raise AssertionError(
                f"a line missing WpDevMax raised for the wrong reason: {error}"
            ) from error
        print("gate refuses: a line with no WpDevMax is an error, not a pass")
    else:
        raise AssertionError(
            "parse_platelet ACCEPTED a line with no WpDevMax; the guard would "
            "report perfect agreement on a run that never printed it"
        )

    # ---- THE PHASE-BOUND GATE ----
    #
    # Every number measured from logs on disk. This gate is the direct guard
    # on the failure of run 20260905-113709, whose cUnder the solver printed
    # 1855 times while nothing read it.

    # S6c-2: the fixture still speaks in c, because that is the scale the
    # 1.7788 measurement and C_BOUND_LIMIT live on. It converts to q on the
    # way out, exactly as the solver now emits, and assess_case converts
    # back on the way in. If either conversion were dropped the gate would
    # silently change by a factor of two, which is what this round trip
    # exists to prevent.
    def pb_line(t, cmin, cmax=1.0):
        qmin = 0.5*(cmin + 1.0)
        qmax = 0.5*(cmax + 1.0)
        return (
            f"PHASE_CLOT_PHASE_BOUNDS time={t} qMin={qmin} qMax={qmax} "
            f"qUnder={max(0.0, -qmin)} qOver={max(0.0, qmax - 1.0)}\n"
        )

    # 1. IT FIRES on run 20260905-113709: cMin -2.7788, cUnder 1.7788.
    bad_pb = ac.parse_phase_bounds(
        pb_line("1.5e-06", -0.9999994) + pb_line("0.00279", -2.7788))
    worst_bad = max(max(r["cUnder"], r["cOver"]) for r in bad_pb)
    if not (worst_bad > ac.C_BOUND_LIMIT):
        raise AssertionError(
            f"C_BOUND_LIMIT is {ac.C_BOUND_LIMIT}, which PASSES the 1.7788 "
            f"cUnder measured on run 20260905-113709. The gate is inert."
        )
    print(f"gate fires:   cUnder {worst_bad:.4f} (20260905-113709 em_2vel)")

    # 2. IT DOES NOT FIRE on the round-off every healthy run carries. The
    #    worst cOver ever measured is 1.09e-13 (g30); cUnder is EXACTLY 0 on
    #    all eleven other children.
    ok_pb = ac.parse_phase_bounds(
        pb_line("1.5e-06", -0.9999994) + pb_line("0.03", -1.0, 1.000000000000109))
    worst_ok = max(max(r["cUnder"], r["cOver"]) for r in ok_pb)
    if worst_ok > ac.C_BOUND_LIMIT:
        raise AssertionError(
            f"the gate rejects the 1.09e-13 round-off every healthy run "
            f"carries. Got {worst_ok:.3e}"
        )
    print(f"gate passes:  round-off {worst_ok:.3e} "
          f"({ac.C_BOUND_LIMIT / max(worst_ok, 1e-300):.1e}x margin)")

    # 3. IT DOES NOT FIRE at a physically negligible overshoot. c = -1.02 is
    #    chi = 1.01, i.e. phi_s 1% above nominal. c is now transported by a
    #    CONSERVATIVE scheme with no boundedness guarantee, so a gate at
    #    machine zero would be unpassable by construction.
    small_pb = ac.parse_phase_bounds(pb_line("0.03", -1.02))
    if max(r["cUnder"] for r in small_pb) > ac.C_BOUND_LIMIT:
        raise AssertionError(
            "the gate rejects c = -1.02, a 1% density error, on a scheme that "
            "carries no boundedness guarantee. It is set below the numerics."
        )
    print("gate passes:  c = -1.02 (chi 1.01, a 1% density error)")

    # 4. A missing key must RAISE.
    try:
        ac.parse_phase_bounds(
            "PHASE_CLOT_PHASE_BOUNDS time=0.03 qMin=0.0 qMax=1.0 qOver=0"
        )
    except ValueError as error:
        if "qUnder" not in str(error):
            raise AssertionError(
                f"a line missing qUnder raised for the wrong reason: {error}"
            ) from error
        print("gate refuses: a line with no qUnder is an error, not a pass")
    else:
        raise AssertionError(
            "parse_phase_bounds ACCEPTED a line with no qUnder; the gate would "
            "report c in bounds on a run that never printed it"
        )

    # ---- S17: THE Vs SOLVER REFUSAL AND THE S17 GATES, DIRECTLY ----
    #
    # implicitTangent without a Vs entry cannot be produced from the controls
    # (the generator writes Vs whenever it writes implicitTangent), so the
    # check that stands between a template change and a fatal first solve is
    # exercised on the function itself. The S17 assessor gates each FAIL on
    # their negative line and PASS on the control (the full set, with a
    # mutation per gate, is scripts/check_s17_fibre_release.py).
    # Loaded under its own name: create_cases imports the mural gate's
    # create_cases as mural_gen, and a plain `import create_cases` here would
    # hand it itself.
    import importlib.util
    _spec = importlib.util.spec_from_file_location(
        "create_cases_s17_dry", Path(__file__).resolve().parent / "create_cases.py")
    cc = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(cc)

    def s17_vs_entry_refused():
        with tempfile.TemporaryDirectory(prefix="am2020-s17-vs-") as tmp:
            sol = Path(tmp) / "fvSolution"
            names = ["p", "U", "c", "w", "Wp", "Dg", "Us", "be", "thetaC",
                     "thetaH", "thetaNetRef", "H", "ruptured", "thetaIntact",
                     "thetaPending", "thetaBroken", "thetaPendingB",
                     "thetaPendingP"]
            sol.write_text("solvers\n{\n" + "".join(
                f"    {n} {{ solver PCG; }}\n    {n}Final {{ solver PCG; }}\n"
                for n in names) + "}\n")
            try:
                cc.verify_linear_solvers_exist(
                    sol, False, True, rupture=True, partition=True,
                    fibre=True, implicit_tangent=True)
            except (SystemExit, ValueError) as error:
                # verify_linear_solvers_exist refuses with ValueError, which
                # main() turns into the generator's SystemExit.
                assert "no linear solver declared for Vs, VsFinal" in str(error), str(error)
                return
            raise AssertionError("an fvSolution without Vs was ACCEPTED "
                                 "under implicitTangent")
    run_direct("s17_implicit_tangent_without_a_Vs_entry_is_refused",
               s17_vs_entry_refused)

    # S33 F2: the damage history's solver entry. A template that loses H or HFinal
    # (either one: fvMatrix::solve() appends "Final" on the last outer corrector)
    # is refused at generation, not at the first H solve on Colab.
    def s33_h_entry_refused():
        # The complete set is DERIVED, not written out (a hand-written list went stale when S17b
        # added thetaTaut): the template's own solver entries, then each name the generator's own
        # refusal says it still needs (it injects thetaPendingB/P, Vs and thetaTaut into the
        # template text at generation).
        tmpl = (cc.TEMPLATE / "system" / "fvSolution").read_text()
        block = tmpl.split("solvers", 1)[1].split("\n}", 1)[0]
        template_entries = re.findall(r"(?m)^    (\w+)\s*\{", block)
        assert "H" in template_entries and "HFinal" in template_entries, "the template's fvSolution lost H or HFinal"
        def verdict(entries):
            with tempfile.TemporaryDirectory(prefix="am2020-s33-h-") as tmp:
                sol = Path(tmp) / "fvSolution"
                sol.write_text("solvers\n{\n" + "".join(
                    f"    {n} {{ solver PCG; }}\n" for n in entries) + "}\n")
                try:
                    cc.verify_linear_solvers_exist(
                        sol, False, True, rupture=True, partition=True,
                        fibre=True, implicit_tangent=True)
                except (SystemExit, ValueError) as error:
                    return str(error)
                return None
        full = list(template_entries)
        for _ in range(5):
            msg = verdict(full)
            if msg is None:
                break
            said = re.search(r"no linear solver declared for (.*?)\. ", msg)
            assert said, f"the generator's refusal names no entry: {msg}"
            assert not {"H", "HFinal"} & set(said.group(1).split(", ")), f"H comes from the template, not the generator: {msg}"
            full += said.group(1).split(", ")
        assert verdict(full) is None, "the complete entry set was refused"
        for gone in ("H", "HFinal"):
            msg = verdict([n for n in full if n != gone])
            assert msg is not None and f"no linear solver declared for {gone}. " in msg, (gone, msg)
    run_direct("s33_fvsolution_without_the_H_entry_is_refused", s33_h_entry_refused)

    def s17_gates():
        good = "PHASE_CLOT_S17_CONFIG pendingForm=fibre\n"   # S21: .C:2341
        row = ("PHASE_CLOT_S17 time=1.5e-03 step=10 deltaT=4e-07 "
               "transferB1Max={tr} transfers=3 resetCells=1 "
               "rotRatioMedian={rot} rotCells=5 rotLdtMedian=4e-4 "
               "rotCandidates=6 eigRelMax={eig} uniUp={uni} "
               "projCount=8 projRaised={proj} projExcessMax=0 projTies=0 "
               "splitDevMax0={sp} splitDevMax1=0 splitDevMax2=0 splitSites=7 "
               "pendingCells=4 p2Max={p2} w2Max=0.9 mixedCells=1 "
               "w1MaxDeg=0.3 w1Over5=0 w1Over10=0 pendingPressureMax=0 "
               "elasticCoupling=implicitTangent nuElMax=3 nuNetMax=0.1\n")
        spec = {"child_id": "em66_G400_s17",
                "s17": {"pendingForm": "fibre", "nCorrectors": 6}}
        base = dict(tr=1.004, rot=1.00003, eig=4e-16, uni=0, proj=0, sp=0,
                    p2=0.97)
        r = ac.s17_report(good + row.format(**base), spec)
        for g in ("g_tr", "g_rot", "g_eig", "g_uni", "g_proj", "s17split",
                  "p2", "config_matches_child"):
            assert r[g] is True, (g, r[g])
        for key, bad, gate in (("tr", 1.2, "g_tr"), ("rot", 2.0, "g_rot"),
                               ("eig", 1e-9, "g_eig"), ("uni", 1, "g_uni"),
                               ("proj", 2, "g_proj"), ("sp", 0.3, "s17split"),
                               ("p2", 1.3, "p2")):
            r = ac.s17_report(good + row.format(**{**base, key: bad}), spec)
            assert r[gate] is False, (gate, r[gate])
        r = ac.s17_report(good.replace("pendingForm=fibre", "pendingForm=none")
                          + row.format(**base), spec)
        assert r["config_matches_child"] is False, r["config_mismatched_keys"]
    run_direct("s17_gates_fail_on_their_negatives", s17_gates)

    # ---- S17b: THE TAUT SHARE'S SOLVER ENTRY AND THE S17b GATES ----
    # fibre_slack v1 without a thetaTaut entry cannot be produced from the
    # controls (the generator writes it with v1), so the check is exercised
    # on the function. The S17b gates each FAIL on their negative and PASS
    # on the control (the full set: scripts/check_s17b_slack_fibre.py).
    def s17b_taut_entry_refused():
        with tempfile.TemporaryDirectory(prefix="am2020-s17b-tt-") as tmp:
            sol = Path(tmp) / "fvSolution"
            names = ["p", "U", "c", "w", "Wp", "Dg", "Us", "be", "thetaC",
                     "thetaH", "thetaNetRef", "H", "ruptured", "thetaIntact",
                     "thetaPending", "thetaBroken", "thetaPendingB",
                     "thetaPendingP", "Vs"]
            sol.write_text("solvers\n{\n" + "".join(
                f"    {n} {{ solver PBiCGStab; }}\n    {n}Final {{ solver PBiCGStab; }}\n"
                for n in names) + "}\n")
            try:
                cc.verify_linear_solvers_exist(
                    sol, False, True, rupture=True, partition=True,
                    fibre=True, implicit_tangent=True, slack_v1=True)
            except (SystemExit, ValueError) as error:
                assert "no linear solver declared for thetaTaut, thetaTautFinal" in str(error), str(error)
                return
            raise AssertionError("an fvSolution without thetaTaut was ACCEPTED "
                                 "under fibre_slack v1")
    run_direct("s17b_v1_without_a_thetaTaut_entry_is_refused",
               s17b_taut_entry_refused)

    def s17b_gates():
        cfg = ""        # S21: no S17B_CONFIG line; fibreSlack v1 is built in
        row = ("PHASE_CLOT_S17B time=1.5e-03 step=10 slackEvents=2 "
               "slackDdMax={dd} slackMuMax={mu} slackAtRest=0 "
               "slackQpMax={qp} slackPreTRatioMax=0.5 slackPreQpRatioMax=0.2 "
               "tautAboveCells={above}\n"
               "PHASE_CLOT_S17 time=1.5e-03 step=10 transferB1Max=1.3 "
               "transfers=3 p2Max={p2} w2Max={w2}\n"
               "PHASE_CLOT_VS_SPLIT time=1.5e-03 slip={slip}\n"
               "PHASE_CLOT_FACE_SKELETON time=1.5e-03 maxFaceVs=0.01\n")
        spec = {"child_id": "em76_G4_s18"}       # S21: child.json has no s17b block
        base = dict(dd=0, mu=0.99, qp=0, above=0, p2=0.97, w2=0.97, slip=0.05)
        r = ac.s17b_report(cfg + row.format(**base), spec)
        assert r["config_matches_child"] is None, r["config_matches_child"]
        for g in ("slack_dd", "taut_le_pending", "w2", "p2", "g8"):
            assert r[g] is True, (g, r[g])
        # design section 8 d: |dd| is the gate; the rest are conformance
        for key, bad, gate in (("dd", 1e-300, "slack_dd"),
                               ("above", 1, "taut_le_pending"),
                               ("w2", 0.98, "w2"), ("p2", 0.98, "p2"),
                               ("slip", 0.11, "g8")):
            r = ac.s17b_report(cfg + row.format(**{**base, key: bad}), spec)
            assert r[gate] is False, (gate, r[gate])
        r = ac.s17b_report(cfg + row.format(**{**base, "qp": 5e-324, "mu": 1.0}), spec)
        assert r["slack_dd"] is True and r["conformance_slack"] == {
            "qP_zero_after": False, "mu_below_1_or_at_rest": False}, r["conformance_slack"]
        # G-tr is a watch under S17b: a transfer b1/lc^2 of 1.3 is reported
        assert r["watch_g_tr_max"] == 1.3, r["watch_g_tr_max"]
    run_direct("s17b_gates_fail_on_their_negatives", s17b_gates)

    # ---- S18: THE em76 CLAUSES, DIRECTLY (design section 5) ----
    # The scored clauses FAIL on their negatives and PASS on the control;
    # the em72-referenced ones are NOT-EVALUABLE, never PASS; frozenPower
    # nonzero under A is a conformance breach (the full set, with a mutation
    # per switch: scripts/check_s18_soft.py).
    def s18_gates():
        spec = {"child_id": "em76_G4_s18", "s17": {"nCorrectors": 6},
                "s18": {"networkPressureWeight": "contentRatio"}}

        def log(slip=0.001, fp=0.0, ws=0.0, x2=16e-6, dtlim=1.0):
            out = ["PHASE_CLOT_S18_CONFIG networkPressureWeight=contentRatio\n",
                   "PHASE_CLOT_MOMENTUM time=0 clotXbar=0\n"]
            for k, x in ((1, 7e-6), (2, x2)):
                t = k*1e-3
                out.append(f"PHASE_CLOT_VS_SPLIT time={t} slip={slip}\n"
                           f"PHASE_CLOT_S17 time={t} projRaised=0\n"
                           f"PHASE_CLOT_S18 time={t} deltaT=4.17e-6 carrierDtLimit={dtlim} "
                           f"coSkel=0.01 wallSplitDevMax={ws} netCells=10 sNegCells=0 "
                           f"frozenPower={fp}\n"
                           f"PHASE_CLOT_MOMENTUM time={t} clotXbar={x}\n")
            return "".join(out)
        r = ac.s18_report(log(), spec)
        assert r["scored_ok"] is True and r["conformance_ok"] is True, r
        for k in ("onset_window", "tearing_vs_em72", "debond_watch_vs_em72"):
            assert r[k] == ac.NOT_EVALUABLE, (k, r[k])
        for kw, key in ((dict(slip=0.1000001), "g8"), (dict(x2=1e-6), "moved_gate"),
                        (dict(dtlim=4.17e-6), "dt_no_carrier_bound")):
            r = ac.s18_report(log(**kw), spec)
            assert r[key] is False and r["scored_ok"] is False, (key, r[key])
        r = ac.s18_report(log(fp=1e-15), spec)
        assert r["conformance"]["frozenPower_zero"] is False, r["conformance"]
        r = ac.s18_report(log(ws=1e-12), spec)
        assert r["conformance"]["wall_patch_split_holds"] is False, r["conformance"]
    run_direct("s18_gates_fail_on_their_negatives", s18_gates)

    # ---- S18p: V2 DIRECTLY (design section 5; report-only) ----
    # One record per step and T + P = S17's totals PASS on the control and
    # FAIL on a missing, a duplicated or a mis-summed record; em78's
    # non-empty clause FAILS on an instrument that never fires after 1.2 ms.
    def s18p_v2():
        spec = {"child_id": "em78_G4_s18p_ctl", "s18p": {"projSiteLog": "yes"}}

        def log(n=4, drop=None, dup=None, bump=None, raised=3):
            out = ["PHASE_CLOT_S18P_CONFIG projSiteLog=yes\n"]
            for k in range(1, n + 1):
                t = k*0.5e-3
                rT = raised if t > 1.2e-3 else 0
                out.append(f"PHASE_CLOT_S17 time={t} step={k} projCount={10 + rT} "
                           f"projRaised={rT + 1}\n")
                if k == drop:
                    continue
                cP = 4 + (1 if k == bump else 0)
                line = (f"PHASE_CLOT_S18P time={t} step={k} projCountT={6 + rT} "
                        f"projRaisedT={rT} projRaisedPresentT=0 projRaisedAbsentT={rT} "
                        f"projExcessMaxT=0 projCountP={cP} projRaisedP=1 "
                        f"projRaisedPresentP=0 projRaisedAbsentP=1 projExcessMaxP=0 "
                        f"networkCells=100 drainedCells=2\n")
                out.append(line + (line if k == dup else ""))
            out.append("PHASE_CLOT_S18P_CELL time=0.002 step=4 site=P cell=7 present=0 "
                       "th=1 kernel=passengersShared kept=1 inB=0 Bdiv=1e-301 "
                       "PkAfterC=1 PkNew=1\n")
            return "".join(out)
        r = ac.s18p_report(log(), spec)
        assert r["v2"] is True and r["config_matches_child"] is True, r
        assert r["ab_route"] == "supported" and r["dumped_cells"] == {"T": 0, "P": 1}, r
        for kw, key in ((dict(drop=2), "one_record_per_step"),
                        (dict(dup=3), "one_record_per_step"),
                        (dict(bump=4), "t_plus_p_equals_totals")):
            r = ac.s18p_report(log(**kw), spec)
            assert r[key] is False and r["v2"] is False, (kw, key, r[key], r["v2"])
        r = ac.s18p_report(log(raised=0).replace("projRaisedP=1", "projRaisedP=0")
                           .replace("projRaised=1", "projRaised=0"), spec)
        assert r["non_empty_after_1p2ms"] is False and r["v2"] is False, r
        print("   S18p V2 fails on a missing, a duplicated, a mis-summed and an empty record")
    run_direct("s18p_v2_fails_on_its_negatives", s18p_v2)

    # ---- XU 2017 FIGURE 5 (batch 61): the generator's refusals, each for
    # its stated reason, and the assessor's section 4 rows on a healthy
    # synthetic run with one negative per row (module-level functions above).
    run_direct("xu_generator_negatives_are_refused", xu_generator_negatives)
    run_direct("xu_report_rows_fail_on_their_negatives", xu_gates)

    # ---- THE LAUNCH COMMAND ITSELF (fix round 13c, docket 19) ----
    #
    # Batch 59 died in create_cases.py before any child ran (Colab run
    # 20260928-120134): the notebook's batch filter built 4 children, and
    # the S17 control check indexed the FILTERED child.json set by a batch-58
    # child id (KeyError 'em69_G400_s17_noimpl'). Every check here generated
    # the FULL matrix, so nothing ran the command the notebook runs. This
    # reads the CURRENT batch's filter out of the notebook (parsed with
    # check_notebook_batch_selector's own parser, never copied) and runs
    # create_cases.py with exactly that filter on a fresh copy; then batch
    # 58's filter; then three negatives, each refused for its stated reason.
    _nbs = importlib.util.spec_from_file_location(
        "nb_selector_dry",
        Path(__file__).resolve().parents[3] / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(_nbs)
    _nbs.loader.exec_module(nbsel)
    _batch, _batches = nbsel.parse(nbsel.source_of(
        Path(__file__).resolve().parents[3] / "notebooks" / "AM2020_main_case_colab.ipynb"))

    _filtered_generation = filtered_generation   # module level: a docket probe calls it directly

    def launch_current_batch():
        filt = _batches[_batch].split()
        rc, built, last = _filtered_generation(filt)
        _names = nbsel.notebook_names(nbsel.launch_cell(Path(__file__).resolve().parents[3] / "notebooks" / "AM2020_main_case_colab.ipynb"))
        if rc != 0 and len(_names["LAUNCHES"].get(_batch, {})) > 1 and "over the 8.0 GiB batch cap" in last:
            # BATCH 91 (the flat-fork tip-tear series): four 4.321 GiB children are 17.3 GiB as ONE launch set, over the 8 GiB cap, which is per launch set; the notebook never hands the whole batch to the generator,
            # each launch runs its own filter (the next run_direct generates every one of them); the refusal must be the cap's and nothing else
            print(f"   batch {_batch}: the whole-batch filter is refused by the per-launch-set cap alone (the notebook runs {len(_names['LAUNCHES'][_batch])} launches, each generated below): ...{last[-110:]}")
            return
        assert rc == 0, f"batch {_batch}'s launch filter was refused: {last}"
        assert sorted(built) == sorted(filt), (built, filt)
        if _batch in _names["ONE_CORE_BATCHES"]:
            assert built == filt, f"batch {_batch}: Allrun would run {built} (matrix order), BATCHES names {filt}"
        print(f"   batch {_batch}: {len(filt)} children built, exactly the filter ({last})")
    run_direct("the_notebook_batch_filter_generates", launch_current_batch)

    run_direct("the_notebook_launch_filters_generate", lambda: launch_filters_generate(nbsel, _batch, _filtered_generation))
    if _batch != 95:
        # BATCH 95's three launches (S37 run 1; launches 2 and 3 on the s36 library) stay exercised while a later batch is the default
        run_direct("batch_95_launch_filters_generate", lambda: launch_filters_generate(nbsel, 95, _filtered_generation))
    if _batch != 72:
        # BATCH 72's two launches stay exercised while a later batch is the default
        run_direct("batch_72_launch_filters_generate", lambda: launch_filters_generate(nbsel, 72, _filtered_generation))
    if _batch != 73:
        # BATCH 73's one-session filter stays exercised while a later batch is the default
        run_direct("batch_73_launch_filters_generate", lambda: launch_filters_generate(nbsel, 73, _filtered_generation))
    if _batch != 74:
        # BATCH 74's one-session filter (BATCH 74's record) stays exercised while a later batch is the default
        run_direct("batch_74_launch_filters_generate", lambda: launch_filters_generate(nbsel, 74, _filtered_generation))
    if _batch != 75:
        # BATCH 75's one-session filter stays exercised while a later batch is the default
        run_direct("batch_75_launch_filters_generate", lambda: launch_filters_generate(nbsel, 75, _filtered_generation))
    if _batch != 76:
        # BATCH 76's three launches (1-core: each filter generates by itself and in the notebook's order) stay exercised while a later batch is the default
        run_direct("batch_76_launch_filters_generate", lambda: launch_filters_generate(nbsel, 76, _filtered_generation))

    if _batch != 78:
        # BATCH 78's one-session filter (1-core, the baseline library) stays exercised while a later batch is the default
        run_direct("batch_78_launch_filters_generate", lambda: launch_filters_generate(nbsel, 78, _filtered_generation))

    if _batch != 79:
        # BATCH 79's one-child filter (the Y gate, 1-core) stays exercised while a later batch is the default
        run_direct("batch_79_launch_filters_generate", lambda: launch_filters_generate(nbsel, 79, _filtered_generation))
    if _batch != 80:
        # BATCH 80's two launches (the flow gates and the restart pair) stay exercised while a later batch is the default
        run_direct("batch_80_launch_filters_generate", lambda: launch_filters_generate(nbsel, 80, _filtered_generation))
    if _batch != 82:
        # BATCH 82's two launches (the confirming restart test, VOID: leg 1, then leg 2, the same child) stay exercised while a later batch is the default
        run_direct("batch_82_launch_filters_generate", lambda: launch_filters_generate(nbsel, 82, _filtered_generation))
    if _batch != 83:
        # BATCH 83's two launches (the corrected retest: the continuous arm and leg 1 in one launch, then leg 2) stay exercised while a later batch is the default
        run_direct("batch_83_launch_filters_generate", lambda: launch_filters_generate(nbsel, 83, _filtered_generation))
    if _batch != 84:
        # BATCH 84's two launches (the S26 smoke: arm B, the restart pairs, the checks and arm 1; then arm C) stay exercised while a later batch is the default
        run_direct("batch_84_launch_filters_generate", lambda: launch_filters_generate(nbsel, 84, _filtered_generation))
    if _batch != 87:
        # BATCH 87's two launches (y_mm: MM_STEADY + MM_GATE, then the MM_LT chain) stay exercised while a later batch is the default
        run_direct("batch_87_launch_filters_generate", lambda: launch_filters_generate(nbsel, 87, _filtered_generation))
    # BATCH 81 (the plug chains, STAGED: never the default): each chain's filter generates by itself and in the notebook's order, whichever batch BATCH selects
    run_direct("batch_81_launch_filters_generate", lambda: launch_filters_generate(nbsel, 81, _filtered_generation))

    def one_core_launch():
        # S25 (the 1-core runtime batches 76/77): BATCHES[77] has no entry until its children are written, so the
        # notebook's own launch_plan runs on a synthetic one-child entry for each (the runner's argparse parses the exact argv, which
        # carries --mkl-threads 1 and NO --mkl-cbwr, design section 12.1), and that filter generates by itself, as the cell hands it to Allrun.
        argvs = nbsel.check_one_core(nbsel.launch_cell(
            Path(__file__).resolve().parents[3] / "notebooks" / "AM2020_main_case_colab.ipynb"), nbsel.CONTROLS)
        assert sorted(argvs) == [76, 77, 78, 79, 80, 81, 82, 83, 84, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96], sorted(argvs)   # 96: the late-slide probe (four launches, launch 4 with the s36 reference library); 95: S37 run 1 (three launches, launch 2 with the s36 reference library); 94: the fixed-dt probe's readers (probe rev. 3); 93: the round vessel's geometry gate AX_STEADY (ax_ret, release 1); 92: the fixed-dt probe; 91: the flat-fork tip-tear series; 84: the S26 smoke (solver-engineer 08 added it to ONE_CORE_BATCHES); 85: the S26.1 smoke, RETIRED (release cc301b39); 86: the wide clot; 90: the S32 restart probes; 87: the mm-scale Y
        filt = ["P73_G4_r3_40"]
        rc, built, last = _filtered_generation(filt)
        assert rc == 0, f"the 1-core stand-in filter was refused: {last}"
        assert sorted(built) == filt, (built, filt)
        print(f"   1-core batches {sorted(argvs)}: argv carries --mkl-threads 1 and no MKL_CBWR pin; the filter builds exactly {filt} ({last})")
    run_direct("one_core_launch_filter_generates", one_core_launch)

    def launch_batch_60():
        filt = _batches[60].split()
        rc, built, last = _filtered_generation(filt)
        assert rc == 0, f"batch 60's filter was refused: {last}"
        assert filt == ["em76_G4_s18"] and built == filt, (built, filt)
        print(f"   batch 60: {len(filt)} child built ({last})")
    run_direct("batch_60_filter_generates", launch_batch_60)
    run_direct("reference_library_wiring", reference_library_wiring)

    # S21: batches 58 and 59 and their S17 control pairs are retired children, so
    # their filter tests are cut; a filter naming a retired child is refused.
    def launch_negatives():
        rc, _built, last = _filtered_generation(filt=["em72_G4_s17b"])
        assert rc != 0, "a filter naming a retired child was ACCEPTED"
        assert "matched no child" in last, f"refused for the WRONG reason: {last}"
        print(f"   refused: a retired child in the filter -> {last[:120]}")
    run_direct("launch_filter_negatives_are_refused", launch_negatives)
    run_direct("free_shell_watcher_fires_and_stays_silent",
               free_shell_watcher_fixtures)

    print(f"Returned-run sub-sections SKIPPED (returned run absent): {len(RETURNED_RUN_SKIPPED)}" + "".join(f"\n   - {n}" for n in RETURNED_RUN_SKIPPED))
    print("All main-case reporting paths passed offline.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
