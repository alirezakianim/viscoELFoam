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
BOUNDARY = (
    "    inlet { type zeroGradient; }\n"
    "    outlet { type zeroGradient; }\n"
    "    bottom { type zeroGradient; }\n"
    "    top { type zeroGradient; }\n"
    "    front { type empty; }\n"
    "    back { type empty; }\n"
)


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


def _synthesise_child_body(case: Path, spec: dict, exit_code: int = 0, short: bool = False) -> None:
    """The output of an ACTIVE child as the assessor reads it: the series y_mca (the gate and its clot children) and ax_ret (the stock-solver steady child) are routed to synthesise_ymm_child, which
    lays the log, the exit code and the wall time (the fields and instruments are scored by y_gate/y_mm_gates.py and the ax scorers, not here). The throat, Xu, wide-clot and Y fixtures were cut with
    their series (docket 20261125-0435): a child of any other series has no synthesiser, and a scenario that names one stops here instead of passing on a fixture nobody reads."""
    if spec.get("series") not in ("y_mca", "ax_ret"):
        raise AssertionError(f"{spec.get('child_id')}: series {spec.get('series')!r} has no synthesiser in this dry run; its fixtures were cut with its series")
    return synthesise_ymm_child(case, spec, exit_code=exit_code, short=short)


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


import time as _time
_STAMP_LAST = [_time.time()]      # the previous stamp (the import, for the first)
_WHOLE_GENERATIONS = [0]          # calls of generate_whole in THIS process; printed once at the end of main()


def stamp(name: str) -> None:
    """ONE standalone line, `# t=<unix s> <name> dt=<s since the previous stamp>`, so a release log shows where its time goes (docket 20261125-0435, report 06 C7: never part of a '-> ok' line, never a wrapper)."""
    now = _time.time()
    print(f"# t={int(now)} {name} dt={now - _STAMP_LAST[0]:.1f}", flush=True)
    _STAMP_LAST[0] = now


def generate_whole(root: Path):
    """The case's WHOLE matrix, as the old unfiltered generation wrote it: the 8 GiB output cap of a wide series is per launch set (S33 case design 2026-11-18 section 4 item 6) and an unfiltered
    generation of the real controls is refused (y_mca, 11.7 GiB), so scripts/generate_whole_matrix.py generates it in launch sets and merges runs/. Returns a CompletedProcess-like (returncode, stdout, stderr)."""
    import importlib.util
    import types
    _WHOLE_GENERATIONS[0] += 1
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


def variant(**overrides) -> dict:
    merged = {}
    for child_id, changes in overrides.items():
        merged[child_id] = dict(changes)
    return merged

def exercise(name: str, per_child: dict, expectations, build_log=GOOD_BUILD,
             after=None):
    with tempfile.TemporaryDirectory(prefix="am2020-main-") as tmp:
        root = build_case(Path(tmp))
        if build_log is not None:        # None = a local run, which has no build log
            (root / "log.Allwmake").write_text(build_log)
        matrix = json.loads((root / "runs" / "matrix.json").read_text())
        absent = sorted(set(per_child) - {spec["child_id"] for spec in matrix})
        if absent:       # a variant for a child the matrix does not hold was never applied: a scenario that tests nothing
            raise AssertionError(f"{name}: the variant names {absent}, which the generated matrix does not hold")
        for spec in matrix:
            kwargs = per_child.get(spec["child_id"], {})
            if kwargs.get("_skip"):
                continue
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
        stamp(name)
        return result
# ---- THE ACTIVE SET (docket 20261125-0435, design 2026-11-25-active-set-release.md): scripts/active_set.py is the ONE place that computes it ----
# This file spells no retired id. A section that needs a child takes one BY ROLE from the controls (role_child), every whole-matrix count derives from active_ids() or the controls,
# and a negative asserts that the key it mutates exists on its fixture (_s16, _series_edit; report 12 C8). The sections of the retired series were cut with them. retiredChildren.json holds the
# retired children, series and batches only (no `sections` key): the cut sections' text lives in the laptop archive folder ../OpenFoam_blood_archive/build_20261125_task16_pre (and, for the
# late-slide probe, build_20261125_case_w86_pre); revive brings a child back, not its sections.
_ACTIVE_CACHE: dict = {}


def active_set_result() -> dict:
    """scripts/active_set.py compute() on this workspace (cached): pending batches, hold, active ids in controls order."""
    if "r" not in _ACTIVE_CACHE:
        import importlib.util
        ws = CASE.parents[1]
        sp = importlib.util.spec_from_file_location("active_set_for_dry_run", ws / "scripts" / "active_set.py")
        mod = importlib.util.module_from_spec(sp)
        sp.loader.exec_module(mod)
        _ACTIVE_CACHE["r"] = mod.compute(ws)
    return _ACTIVE_CACHE["r"]


def active_ids() -> list:
    return list(active_set_result()["active"])


def controls_children() -> list:
    return json.loads((CASE / "constant" / "mainCaseControls.json").read_text())["children"]


def kept_children() -> int:
    """The number of children one generation of the live controls emits: the controls' children, which must be exactly the ACTIVE set (a retired child left in the controls, or an active one missing, stops here)."""
    ids = [c["child_id"] for c in controls_children()]
    assert sorted(ids) == sorted(active_ids()), sorted(set(ids) ^ set(active_ids()))
    return len(ids)


def role_child(series: str, mm_role: str | None = None, ax_role: str | None = None, has: tuple = (), lacks: tuple = (), index: int = 0) -> str:
    """The id of the index-th child (controls order) of `series` with that role, that carries every key of `has` and none of `lacks`: a fixture chosen BY ROLE, never by spelling an id. RAISES when no such child exists."""
    hits = [c["child_id"] for c in controls_children()
            if c["series"] == series and (mm_role is None or c.get("mm_role") == mm_role) and (ax_role is None or c.get("ax_role") == ax_role)
            and all(k in c for k in has) and all(k not in c for k in lacks)]
    assert len(hits) > index, f"no child of series {series} with mm_role={mm_role} ax_role={ax_role} has={has} lacks={lacks} at index {index} (found {hits})"
    return hits[index]


# the y_mca gate and its clot children: a rule that compares a clot child with its gate and source can only reach its own words when the SAME bad value is on all of them
Y_REFUSAL_ROLES = ("gate", "lt")


def archived_child_id(series: str, mm_role: str) -> str:
    """The id of an ARCHIVED child of `series` with that mm_role, read from the archive: a fixture that is, by construction, no longer in the controls."""
    a = json.loads((CASE / "archive" / "retiredChildren.json").read_text())
    hits = [c["child_id"] for c in a["children"] if c["series"] == series and json.loads(c["text"]).get("mm_role") == mm_role]
    assert hits, f"the archive holds no {series} child with mm_role {mm_role}"
    return hits[0]


def ymca_children() -> list:
    """the y_mca steady child, its gate and the clot child seeded from that gate, by role"""
    return [role_child("y_mca", mm_role="steady"), role_child("y_mca", mm_role="gate"), role_child("y_mca", mm_role="lt", lacks=("restart_source_child",))]


def y_family_key() -> str:
    """The name of the family block inside the y_mca series (its units and material card), read from the controls' structure, never spelt."""
    s = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())["series"]["y_mca"]
    keys = [k for k, v in s.items() if isinstance(v, dict) and "material_phys" in v]
    assert len(keys) == 1, keys
    return keys[0]


def _series_edit(controls: dict, series: str, _add: tuple = (), roles: tuple = Y_REFUSAL_ROLES, _warmups: bool = True, **changes) -> list:
    """_s16 on EVERY child of `series` whose mm_role is in `roles` (the gate and its clot children): the same bad value everywhere, so the rules that compare a child with its gate and its source stay silent
    and the key's own refusal speaks. A key not in _add must exist on at least one of them (12 C8), and is set only where it exists; a key in _add is introduced on all of them. Returns the ids edited.
    _warmups False leaves the fixed_dt warm-ups out: for a key they hold under their OWN rule (create_cases.py fixed_dt_refusal, run in rt1_refusal before the wide-child rules), which would answer first."""
    kids = [c for c in controls["children"] if c["series"] == series and c.get("mm_role") in roles
            and (_warmups or not (c.get("restart_kind") == "fixed_dt" and "write_every_step" not in c))]
    assert kids, f"series {series} has no child with mm_role in {roles}"
    for key, value in changes.items():
        carriers = [c for c in kids if key in c]
        if not carriers and key not in _add:
            raise AssertionError(f"key absent: no {series} child of role {roles} has {key!r}; the mutation would test nothing")
        for c in (kids if key in _add else carriers):
            if value is None:
                c.pop(key, None)
            else:
                c[key] = value
    return [c["child_id"] for c in kids]
# ---- THE GENERATOR'S KEY REFUSALS, ON THE ACTIVE SERIES (S19, S22, S23, S25 time_scale; docket 20261125-0435 step 3) ----
# One negative per refusal that REACHES the active series (y_mca: its gate and clot children), module-level so each runs alone:
#   python3 -B -c "import dry_run; dry_run.s22_generator_negatives('<label>')"
# (label, changes, _add, the refusal's own words). Each is applied to the gate AND every clot child of the series at once (_series_edit), so the comparisons with the gate and the source
# are silent and the refusal that answers is the key's own; the generator is then run on the whole matrix and must refuse with exactly those words, which a generator without the refusal
# cannot (it ACCEPTS, and the negative raises). The refusals that the series' derivation rules shadow (R4's tau_v floor, the S22 parent pairs, the pinned-library rows) are not reachable
# on it and their negatives were cut with their series.
S19_REFUSALS = (
    ("a misspelt network_viscosity", dict(network_viscosity="kv"), (), "network_viscosity 'kv' is not one of none, kelvinVoigt."),
    ("a non-positive tau_v_s", dict(tau_v_s=0.0), (), "tau_v_s (physical seconds; the dictionary carries tau x time_scale) is 0.0, the derivation says"),
    ("R3 under segregated", dict(momentum_pressure_coupling=None), (), "network_viscosity kelvinVoigt needs momentum_pressure_coupling blockCoupled"),
    ("R3 with the content weight", dict(network_pressure_weight="contentRatio"), (), "network_viscosity kelvinVoigt with network_pressure_weight contentRatio is refused"),
    ("a misspelt network_pressure_weight", dict(network_pressure_weight="contentratio"), (), "network_pressure_weight 'contentratio' is not one of"),
    ("the content weight with no residual ramp", dict(network_pressure_weight="contentRatio", residual_chi=0.0), (),
     "network_pressure_weight contentRatio ramps to zero below residual_chi"),
    ("a misspelt proj_site_log", dict(proj_site_log="on"), (), "proj_site_log 'on' is not one of no, yes."),
)
S22_ADD = ("block_linear_solver", "block_solver_threads", "block_solver_reproducible")
S22_REFUSALS = (
    ("a misspelt block_linear_solver", dict(block_linear_solver="mkl"), S22_ADD, "block_linear_solver 'mkl' is not one of pardiso, umfpack (S22 section 4)."),
    ("a non-string block_linear_solver", dict(block_linear_solver=True), S22_ADD, "block_linear_solver True is not one of pardiso, umfpack (S22 section 4)."),
    ("a negative block_solver_threads", dict(block_linear_solver="pardiso", block_solver_threads=-1), S22_ADD, "block_solver_threads -1 must be an integer >= 0"),
    ("a fractional block_solver_threads", dict(block_linear_solver="pardiso", block_solver_threads=1.5), S22_ADD, "block_solver_threads 1.5 must be an integer >= 0"),
    ("a boolean block_solver_threads", dict(block_linear_solver="pardiso", block_solver_threads=True), S22_ADD, "block_solver_threads True must be an integer >= 0"),
    ("a non-bool block_solver_reproducible", dict(block_linear_solver="pardiso", block_solver_reproducible="yes"), S22_ADD, "block_solver_reproducible 'yes' must be true or false (S22 section 4)."),
    ("a label block_solver_reproducible", dict(block_linear_solver="pardiso", block_solver_reproducible=1), S22_ADD, "block_solver_reproducible 1 must be true or false (S22 section 4)."),
    ("block_solver_reproducible under umfpack", dict(block_linear_solver="umfpack", block_solver_reproducible=True), S22_ADD,
     "block_solver_reproducible is MKL's conditional-numerical-reproducibility switch; under block_linear_solver umfpack it would be silently inert"),
)
S23_REFUSALS = (
    ("volumetric_tear_ratio = 1 (the boundary: R_c <= 1 is refused)", dict(volumetric_tear_ratio=1.0), ("volumetric_tear_ratio",), "volumetric_tear_ratio 1.0 must be finite and exceed 1"),
    ("volumetric_tear_ratio below 1", dict(volumetric_tear_ratio=0.5), ("volumetric_tear_ratio",), "volumetric_tear_ratio 0.5 must be finite and exceed 1"),
    ("a negative volumetric_tear_ratio", dict(volumetric_tear_ratio=-21.95), ("volumetric_tear_ratio",), "volumetric_tear_ratio -21.95 must be finite and exceed 1"),
    ("an infinite volumetric_tear_ratio", dict(volumetric_tear_ratio=float("inf")), ("volumetric_tear_ratio",), "volumetric_tear_ratio inf must be finite and exceed 1"),
    ("a boolean volumetric_tear_ratio", dict(volumetric_tear_ratio=True), ("volumetric_tear_ratio",), "volumetric_tear_ratio True must be a number"),
    ("a string volumetric_tear_ratio", dict(volumetric_tear_ratio="21.95"), ("volumetric_tear_ratio",), "volumetric_tear_ratio '21.95' must be a number"),
    ("a marker value other than tanDelta0 (sensitivityLimit tanDelta1)", dict(sensitivity_limit="tanDelta1"), ("sensitivity_limit",), "sensitivity_limit 'tanDelta1' is not one of tanDelta0"),
    ("nOuterCorrectors 2 on the S23 build", dict(n_outer_correctors=2), ("n_outer_correctors",), "n_outer_correctors 2 is refused on the S23 build"),
    # a continuation may name solver_library s37 under its own rule (create_cases.py continuation_refusal and the exemption in y_wide_child_refusal; no active child does, the negatives are in _halftol_refusals_section), so the warm-ups and continuations are left out here
    ("a solver_library on a wide-series child (silently inert or overriding)", dict(solver_library="s22", _warmups=False), ("solver_library",), "solver_library is not a wide-series key"),
    ("S25: a child without time_scale", dict(time_scale=None), (), "time_scale is None, the derivation says"),
    ("S25: time_scale 0", dict(time_scale=0), (), "time_scale is 0, the derivation says"),
    ("S25: time_scale negative", dict(time_scale=-8.33), (), "time_scale is -8.33, the derivation says"),
    ("S25: time_scale a string", dict(time_scale="8.33"), (), "time_scale is '8.33', the derivation says"),
    ("S25: time_scale true (a bool is not a number)", dict(time_scale=True), (), "time_scale is True, the derivation says"),
)


def series_generator_negatives(rows, tag: str, only: str | None = None) -> None:
    """Each refusal of `rows` seen to fire for its stated reason on a fresh copy of the live controls (all of them, or those whose label contains `only`), on the whole matrix; then the pristine controls
    still generate the clot child (a negative that always fails proves nothing). The child that must generate is taken BY ROLE."""
    import copy
    series = "y_mca"
    ran = 0
    with tempfile.TemporaryDirectory(prefix=f"am2020-{tag}-neg-") as tmp:
        root = build_case(Path(tmp), generate=False)
        controls_path = root / "constant" / "mainCaseControls.json"
        pristine = controls_path.read_text()
        for label, changes, add, expected in rows:
            if only is not None and only not in label:
                continue
            broken = copy.deepcopy(json.loads(pristine))
            edited = _series_edit(broken, series, _add=add, **changes)          # raises "key absent" when the fixture lacks a key the negative says it mutates
            assert edited, label
            controls_path.write_text(json.dumps(broken, indent=1))
            done = generate_whole(root)
            said = (done.stdout + done.stderr).strip().splitlines()
            last = said[-1] if said else ""
            if done.returncode == 0:
                raise AssertionError(f"the generator ACCEPTED {label}; it must refuse")
            if expected not in last:
                raise AssertionError(f"the generator refused {label} for the WRONG reason: {last}")
            print(f"generator refuses: {label:<64} -> {last[:96]}")
            shutil.rmtree(root / "runs", ignore_errors=True)
            ran += 1
        assert ran > 0, f"no {tag} negative matches {only!r}"
        controls_path.write_text(pristine)
    rc, built, last = filtered_generation([role_child(series, mm_role="lt", lacks=("restart_source_child",))])
    assert rc == 0, f"the pristine controls were refused: {last}"
    print(f"   {ran} {tag} generator negatives refused on the {series} gate and clot children; the pristine controls generate {built}")


def s22_generator_negatives(only: str | None = None) -> None:
    series_generator_negatives(S22_REFUSALS, "S22", only)


def s23_generator_negatives(only: str | None = None) -> None:
    series_generator_negatives(S23_REFUSALS, "S23", only)


def s46_generator_negatives(only: str | None = None) -> None:
    """S46 stage 1 (design research/designs/2026-12-04-S46-fibre-network-volume-law.md section 9 G2, G10; report 26 D4): each refusal of the Gate 3 arm S46_A seen to fire for its stated reason on a fresh
    copy of the live case (a filter of S46_A alone, through filtered_generation: no new build_case site), then the pristine copy generates it (a negative that always fails proves nothing). A cell-list
    defect is planted by a one-line patch of the COPY's generator that rewrites the copy's list before it is read."""
    arm = "S46_A"
    read = '    src = CASE / "constant" / S46_PROBE_SOURCE\n'

    def kid(c):
        return next(x for x in c["children"] if x["child_id"] == arm)

    def plant(expr):
        return (read, read + f"    src.write_text({expr})\n")
    rows = [("S46_A without skeleton_law_coeffs.kappa (the packing stiffness under fibreNetwork)", lambda c: kid(c)["skeleton_law_coeffs"].pop("kappa"), None, "skeleton_law_coeffs must hold the source's keys"),
            ("S46_A with an unknown law fibreNetworkX", lambda c: kid(c).__setitem__("skeleton_law", "fibreNetworkX"), None, "skeleton_law 'fibreNetworkX' must be"),
            ("the Gate 3 cell list with the header of another mesh (# nCells 140249)", None, plant("src.read_text().replace('# nCells 140250', '# nCells 140249')"), "the series' mesh has 140250 cells"),
            ("the Gate 3 cell list with the index 140250 (one past the mesh)", None, plant("src.read_text() + '140250 0\\n'"), "out of range [0, 140250)"),
            ("the Gate 3 cell list with the index -1", None, plant("src.read_text() + '-1 1\\n'"), "out of range [0, 140250)")]
    ran = 0
    for label, controls_edit, patch, expected in rows:
        if only is not None and only not in label:
            continue
        rc, _built, last = filtered_generation([arm], mutate_controls=controls_edit, patch_generator=patch)
        if rc == 0:
            raise AssertionError(f"the generator ACCEPTED {label}; it must refuse")
        if expected not in last:
            raise AssertionError(f"the generator refused {label} for the WRONG reason: {last}")
        print(f"generator refuses: {label:<72} -> {last[:110]}")
        ran += 1
    assert ran > 0, f"no S46 negative matches {only!r}"
    rc, built, last = filtered_generation([arm])
    assert rc == 0 and built == [arm], f"the pristine copy did not generate {arm}: {last}"
    print(f"   {ran} S46 generator negatives refused; the pristine copy generates {built}")


def s19_generator_negatives(only: str | None = None) -> None:
    series_generator_negatives(S19_REFUSALS, "S19", only)


# ---- THE LT CHILD'S clot_override, THE STRAY ARM KEYS, THE Y SERIES' OWN REFUSALS (docket 20261125-1730 build 08; designs 2026-11-25-case-smaller-clot section 6, 2026-11-24-probe-late-slide) ----
# One scratch copy of the case per section; each row writes the mutated controls, runs the generator on the rows' own child(ren) (or, with filt None, on the whole matrix in launch sets) and must see it REFUSE with
# the row's own words. Run alone:  python3 -B -c "import dry_run; dry_run.clot_override_checks()"   /  dry_run.ymca_series_refusal_checks()
class _Scratch:
    """a scratch copy of the case with the live controls: `refuse` runs one mutated generation, `generate` one pristine child; the pristine controls are restored after each"""
    def __init__(self, tag: str):
        self._tmp = tempfile.TemporaryDirectory(prefix=f"am2020-{tag}-")
        self.root = build_case(Path(self._tmp.name), generate=False)
        self.cp = self.root / "constant" / "mainCaseControls.json"
        self.pristine = self.cp.read_text()
        self.refused = 0

    def controls(self) -> dict:
        return json.loads(self.pristine)

    def _run(self, c: dict, filt):
        self.cp.write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n")
        if filt is None:
            done = generate_whole(self.root)
            said = (done.stdout + done.stderr).strip().splitlines()
        else:
            done = subprocess.run([sys.executable, "-B", str(self.root / "scripts" / "create_cases.py")] + list(filt), capture_output=True, text=True)
            said = (done.stdout + done.stderr).strip().splitlines()
        self.cp.write_text(self.pristine)
        return done.returncode, (said[-1] if said else "")

    def refuse(self, label: str, mutate, filt, want: str, tag: str) -> None:
        c = self.controls()
        mutate(c)
        assert c != self.controls(), f"{label}: the mutation changed nothing"
        shutil.rmtree(self.root / "runs", ignore_errors=True)
        rc, last = self._run(c, filt)
        shutil.rmtree(self.root / "runs", ignore_errors=True)
        assert rc != 0, f"{label}: the generator ACCEPTED it; it must refuse ({last[:200]})"
        assert want in last, f"{label}: refused for the WRONG reason (wanted {want!r}): {last[:400]}"
        self.refused += 1
        print(f"   {tag}: refused {label}: ...{last[-96:]}")

    def generate(self, filt):
        shutil.rmtree(self.root / "runs", ignore_errors=True)
        rc, last = self._run(self.controls(), filt)
        assert rc == 0, f"the pristine controls were refused for {filt}: {last[:300]}"
        return self.root / "runs"

    def close(self) -> None:
        self._tmp.cleanup()


def _ov_edit(cid: str, pin="derive", **co):
    """a controls mutation on child `cid`: its clot_override updated with `co` (KeyError removes a key); its clot_length_phys_m follows the edited length_D0 x D0 (pin "derive": only the rule under test is
    violated), is removed (KeyError) or is set to `pin`. The edit carries to every child restarting from `cid` (and from those): a restart carries its source's clot unchanged (create_cases.py
    restart_probe_refusal / the continuation rule), so a rule that runs after those (the row rule) is reached only when the source's restarts carry the same clot."""
    def m(c):
        d0 = c["series"]["y_mca"][y_family_key()]["units"]["D0_phys_m"]
        family = [cid]
        for k in c["children"]:              # controls order: a restart is listed after its source
            if k.get("restart_source_child") in family:
                family.append(k["child_id"])
        for x in (k for k in c["children"] if k["child_id"] in family):
            for k, v in co.items():
                x["clot_override"].pop(k) if v is KeyError else x["clot_override"].__setitem__(k, v)
            ln = x["clot_override"].get("length_D0")
            if pin == "derive":
                if _is_plain_number(ln):
                    x["clot_length_phys_m"] = ln * d0
            elif pin is KeyError:
                x.pop("clot_length_phys_m")
            else:
                x["clot_length_phys_m"] = pin
    return m


def _is_plain_number(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def clot_override_checks(only: str | None = None) -> None:
    """EVERY refusal of an lt child's clot_override (create_cases.py y_mm_lt_clot_refusal and the row rule under it), each asserted on its message on the active clot children (every y_mca lt child of the controls carries the override), and each
    generating with the stadium it declares: the width range, length above width, the key set (a stray and a missing key), the numbers, the row rule, the length pin (wrong, missing, a string), and the pin
    key with no override or on the gate. The width bounds and the pin come from the controls (the widest daughter, D0), never from a number typed here."""
    lts = [c["child_id"] for c in controls_children() if c["series"] == "y_mca" and c.get("mm_role") == "lt"]
    gate = role_child("y_mca", mm_role="gate")
    assert len(lts) >= 1 and all("clot_override" in c for c in controls_children() if c["child_id"] in lts), lts
    W, R = lts[0], lts[1] if len(lts) > 1 else lts[0]   # S43 / S44 (BATCHES 102, 103) stage one clot child: each row is its own mutation, so one child carries both roles
    sc = _Scratch("ov")
    try:
        c0 = sc.controls()
        gs = c0["series"]["y_mca"]["y_gate"]["geometry_sim"]
        daughter = max(gs["d1_over_D0"], gs["d2_over_D0"])
        co = {k["child_id"]: dict(k["clot_override"]) for k in c0["children"] if k["child_id"] in lts}
        # the positive side first: each clot child generates ALONE (two together are over the 8 GiB launch cap) and its generated plug is the stadium it declares, with the floors met
        for cid in lts:
            runs = sc.generate([cid])
            plug = json.loads((runs / cid / "constant" / "yGate.json").read_text())["plug"]
            assert plug["shape"] == "stadium" and plug["width_D0"] == co[cid]["width_D0"] and plug["length_D0"] == co[cid]["length_D0"], (cid, plug["width_D0"], plug["length_D0"], co[cid])
            rep = plug["wall_gap_replica"]
            assert rep["n_clot_cells"] > 0 and min(rep["n_fluid_upper"], rep["n_fluid_lower"]) >= plug["fluid_rows_floor"], (cid, rep["n_fluid_upper"], rep["n_fluid_lower"], plug["fluid_rows_floor"])
            print(f"   clot_override: {cid} generates a stadium {plug['width_D0']} x {plug['length_D0']} D0, {rep['n_clot_cells']} clot cells, fluid rows {rep['n_fluid_upper']} / {rep['n_fluid_lower']} (floor {plug['fluid_rows_floor']})")
        w, ln = co[W]["width_D0"], co[W]["length_D0"]
        bad_w = lambda v: f"clot_override.width_D0 {v} must lie in ({daughter}, 1) D0"
        rows = (
            ("width at the widest daughter", _ov_edit(W, width_D0=daughter), [W], bad_w(daughter)),
            ("width below the widest daughter", _ov_edit(W, width_D0=daughter - 0.01), [W], bad_w(daughter - 0.01)),
            ("width equal to the parent (1 D0)", _ov_edit(W, width_D0=1.0), [W], bad_w(1.0)),
            ("width above the parent", _ov_edit(W, width_D0=1.2), [W], bad_w(1.2)),
            ("length equal to the width", _ov_edit(W, length_D0=w), [W], f"clot_override.length_D0 {w} must exceed width_D0 {w}"),
            ("length below the width", _ov_edit(W, length_D0=w - 0.06), [W], f"clot_override.length_D0 {w - 0.06} must exceed width_D0 {w}"),
            ("a stray key in the override (gap_D0)", _ov_edit(W, gap_D0=1.0), [W], "an lt child's clot_override holds ['gap_D0', 'length_D0', 'width_D0'], it must hold exactly ['width_D0', 'length_D0']"),
            ("the length key missing from the override", _ov_edit(W, pin=KeyError, length_D0=KeyError), [W], "an lt child's clot_override holds ['width_D0'], it must hold exactly ['width_D0', 'length_D0']"),
            ("the width key missing from the override", _ov_edit(W, width_D0=KeyError), [W], "an lt child's clot_override holds ['length_D0'], it must hold exactly ['width_D0', 'length_D0']"),
            ("a string width", _ov_edit(W, width_D0=str(w)), [W], f"clot_override.width_D0 {str(w)!r} must be a finite number"),
            ("a string length", _ov_edit(W, length_D0=str(ln), pin=KeyError), [W], f"clot_override.length_D0 {str(ln)!r} must be a finite number"),
            ("the override is not an object", lambda c: next(k for k in c["children"] if k["child_id"] == W).update(clot_override=[w, ln]), [W], "must be an object holding exactly ['width_D0', 'length_D0']"),
            ("width 0.97 passes the width rule and fails the row rule (1 fluid row to a wall)", _ov_edit(W, width_D0=0.97), [W], "fluid rows (q > 0.5) between the q = 0.5 contour and the"),
            ("the length pin wrong (1.5 x the clot_length_phys_m the gate children share)", _ov_edit(R, pin=1.5 * co_pin(c0, W)), [R], f"clot_override.length_D0 (clot_length_phys_m / D0) is {co[R]['length_D0']}, the derivation says"),
            ("the length pin missing", _ov_edit(W, pin=KeyError), [W], "a clot_override needs clot_length_phys_m beside it"),
            ("the length pin a string", _ov_edit(W, pin="0.008"), [W], "clot_length_phys_m '0.008' must be a positive number (m)"),
            ("the length pin zero", _ov_edit(W, pin=0), [W], "clot_length_phys_m 0 must be a positive number (m)"),
            ("the pin key on a clot child with no override", lambda c: (lambda x: (x.pop("clot_override"), x.__setitem__("clot_length_phys_m", co_pin(c, W))))(next(k for k in c["children"] if k["child_id"] == W)), [W],
             "clot_length_phys_m is read only beside a clot_override"),
            ("the pin key on the gate", lambda c: next(k for k in c["children"] if k["child_id"] == gate).update(clot_length_phys_m=co_pin(c, W)), [gate], "clot_length_phys_m is read only for an lt child"),
        )
        ran = 0
        for label, mutate, filt, want in rows:
            if only is not None and only not in label:
                continue
            sc.refuse(label, mutate, filt, want, "clot_override")
            ran += 1
        assert ran > 0 and (only is not None or ran == len(rows) == sc.refused), (ran, len(rows), sc.refused)
        print(f"   clot_override: {ran} refusals seen on {lts}; each generates alone")
    finally:
        sc.close()


def co_pin(c: dict, cid: str):
    """the clot_length_phys_m of child `cid` in controls `c`"""
    return next(k for k in c["children"] if k["child_id"] == cid)["clot_length_phys_m"]


def _edit_children(cids, **kw):
    """a controls mutation: every child in `cids` updated with kw (KeyError removes the key)"""
    def m(c):
        hit = [k for k in c["children"] if k["child_id"] in cids]
        assert len(hit) == len(cids), (cids, [k["child_id"] for k in hit])
        for k in hit:
            for key, v in kw.items():
                k.pop(key) if v is KeyError else k.__setitem__(key, v)
    return m


def _variant_child(src_cid: str, **kw):
    """a controls mutation: a COPY of child `src_cid` joins the children as "<src_cid>_VARIANT" with kw applied (KeyError removes a key; the value SELF names the copy). The original stays as it is, so the
    series keeps the clot child its role pairing needs: a restart key on the only cold clot child would take it out of the pairing (y_mm_pairs_refusal skips a child with a restart_source_child) and that
    rule would answer before the one under test."""
    import copy

    def m(c):
        k = copy.deepcopy(next(x for x in c["children"] if x["child_id"] == src_cid))
        k["child_id"] = f"{src_cid}_VARIANT"
        for key, v in kw.items():
            k.pop(key) if v is KeyError else k.__setitem__(key, k["child_id"] if v == "SELF" else v)
        c["children"].append(k)
        c["series"][k["series"]]["children"] += 1      # the series declares its child count (the generator refuses a mismatch before any other rule)
    return m


def _end_edit(cids, et: float):
    """a controls mutation: every child in `cids` ends at `et`, except a fixed_dt warm-up, whose end lies in its own window past its source's end (create_cases.py fixed_dt_end_refusal, run in rt1_refusal
    before the wide-child rules): it moves with its source's end, so that window stays met and the end rule under test is what answers"""
    def m(c):
        by = {k["child_id"]: k for k in c["children"]}
        old = {i: by[i]["end_time_s"] for i in cids}
        for i in cids:
            k = by[i]
            warm = k.get("restart_kind") == "fixed_dt" and "write_every_step" not in k
            k["end_time_s"] = old[i] + et - old[k["restart_source_child"]] if warm else et
    return m


def _y_series_edit(path: tuple, v):
    """a mutation of the y_mca series block at `path` (v None removes the key)"""
    def m(c):
        t = c["series"]["y_mca"]
        for k in path[:-1]:
            t = t[k]
        t.pop(path[-1]) if v is None else t.__setitem__(path[-1], v)
    return m


def ymca_series_refusal_checks(only: str | None = None) -> None:
    """The cut Y_GATE_REFUSALS rows that apply to the ACTIVE y_mca series, each seen to fire for its stated reason on the whole matrix of a scratch copy (docket 20261125-0435 report 19b D1; old text in
    ../OpenFoam_blood_archive/build_20261125_task16_pre/case_scripts/dry_run.py L1432-1520): the Y-only series keys on another series, the required correctors, the schedule keys a Y child may not carry, the
    wall budget, the pinned mesh dictionary, the expected cell count, a blank role; D2: `restart_source_child must be another child_id of the same series` (create_cases.py restart_probe_refusal and
    fixed_dt_refusal), which no active child reaches with a bad source (the continuations name a real one), so its rows are on a SCRATCH COPY of the cold clot child (added to the children) that gains the probe keys; and the stray arm keys (a probe_arm-only
    key on a child that is not a probe_arm child), whose guard is shown to be what refuses (the same controls generate with the guard off in a patched generator copy)."""
    lts = [c["child_id"] for c in controls_children() if c["series"] == "y_mca" and c.get("mm_role") == "lt"]
    gate = role_child("y_mca", mm_role="gate")
    W = lts[0]
    clot = (gate,) + tuple(lts)                      # the gate and every clot child at once: the rules that compare a child with its gate stay silent and the key's own refusal speaks
    sc = _Scratch("yser")
    try:
        c0 = sc.controls()
        assert "ax_ret" in c0["series"] and "y_gate" in c0["series"]["y_mca"], list(c0["series"])
        # a restart probe is a dry-run child: a short wall budget and no price_basis ("price_basis is not a dry-run key"); W, a production clot child, carries one, so the variant drops it (KeyError removes)
        # S44 (BATCH 103): W (W86_FS) also carries movie_extra_fields, which a restart may not name (movie_extra_refusal answers before the restart rules), so the variant drops it as well; its own row names it again
        probe = dict(restart_source_index=10, restart_probe_steps=60, stop_after_step=70, wall_budget_h=0.5, price_basis=KeyError, movie_extra_fields=KeyError)
        fixed = dict(restart_kind="fixed_dt", fixed_delta_t_s=1e-5, restart_price={"full_bytes": 1000, "constant_bytes": 100, "source": "scratch variant"})
        same_series = "must be another child_id of the same series"
        rows = (
            ("the y_gate block on another series (ax_ret)", lambda c: c["series"]["ax_ret"].update({"y_gate": c["series"]["y_mca"]["y_gate"]}), None, "y_gate is read only for the Y series"),
            ("non_orthogonal_correctors on another series (ax_ret)", lambda c: c["series"]["ax_ret"].update({"non_orthogonal_correctors": 2}), None, "non_orthogonal_correctors is read only for the Y series"),
            ("y_mca without non_orthogonal_correctors", _y_series_edit(("non_orthogonal_correctors",), None), None, "non_orthogonal_correctors is required by the Y series"),
            ("write_every_n_steps on the gate and the clot children", _edit_children(clot, write_every_n_steps=163), None, "write_every_n_steps is read by nothing"),
            # the old Y-child key refusals "end_time_s / write_interval_s is not a Y-child key" do not reach y_mca (a per-child end_time_s and write_interval_s are read keys of a wide child: create_cases.py
            # y_wide_price, the movie windows), so the two rows below are what answers an own end_time_s there; an own write_interval_s is ACCEPTED by design and has no row
            ("an end_time_s of its own (0.0092 s) on the gate and the clot children: the movie windows must end by the child's end time", _end_edit(clot, 0.0092), None, "and end by the child end time"),
            ("an end_time_s of its own equal to the series' (0.04845 s): past the last movie mark", lambda c: _end_edit(clot, c["series"]["y_mca"]["end_time_s"])(c), None, "s past the last movie mark"),
            ("a wall budget above one session (12 h) on the gate and the clot children", _edit_children(clot, wall_budget_h=12.0), None, "needs wall_budget_h in (0, 11] h"),
            ("the mesh dictionary is not the pinned file", _y_series_edit(("y_gate", "mesh", "blockMeshDict_sha256"), "0" * 64), None, "is not the pinned file"),
            ("the expected cell count is not the dictionary's (1)", _y_series_edit(("geometry_override", "expected_cell_count"), 1), None, "expected_cell_count 1 != the mesh's"),
            ("a blank role text on the gate and the clot children", _edit_children(clot, role="  "), None, "must be a non-empty string"),
            ("D2: restart_source_child of ANOTHER series (a clot child restarting from AX_STEADY's id), scratch variant", _variant_child(W, restart_source_child=ax_id(c0), **probe), None, same_series),
            ("D2: restart_source_child the child itself, scratch variant", _variant_child(W, restart_source_child="SELF", **probe), None, same_series),
            ("D2: restart_source_child no child at all, scratch variant", _variant_child(W, restart_source_child="NO_SUCH_CHILD", **probe), None, same_series),
            ("D2: a fixed_dt child whose restart_source_child is of ANOTHER series (fixed_dt_refusal), scratch variant", _variant_child(W, restart_source_child=ax_id(c0), **probe, **fixed), None, same_series),
            ("a stray tear_indicator_min (the probe arm's key) on the gate and the clot children", _edit_children(clot, tear_indicator_min=0.5), None, "tear_indicator_min is read only by a restart_kind probe_arm child"),
            # S44 (BATCH 103): movie_extra_fields is read by a cold-start wide child too (W86_FS: thetaNetRef in every movie frame; create_cases.py movie_extra_refusal), so the probe arm's stray-key row is replaced by the four rules of the key
            ("movie_extra_fields naming a field the series' movie set already writes (q) on the gate and the clot children", _edit_children(clot, movie_extra_fields=["q"]), None, "movie_extra_fields ['q'] must be a non-empty list of distinct field names"),
            ("movie_extra_fields naming a field with no measured size (Gcfield) on the gate and the clot children", _edit_children(clot, movie_extra_fields=["Gcfield"]), None, "movie_extra_fields ['Gcfield'] must be a non-empty list of distinct field names"),
            ("movie_extra_fields naming a field twice on the gate (the clot child's cap would answer first)", _edit_children((gate,), movie_extra_fields=["thetaNetRef", "thetaNetRef"]), None, "movie_extra_fields ['thetaNetRef', 'thetaNetRef'] must be a non-empty list of distinct field names"),
            ("movie_extra_fields on a restart probe that is not a probe_arm child (a restart's movie set is its source's), scratch variant", _variant_child(W, restart_source_child=gate, **{**probe, "movie_extra_fields": ["thetaNetRef"]}), None, "a restart's movie set is its source's"),
        )
        ran = 0
        for label, mutate, filt, want in rows:
            if only is not None and only not in label:
                continue
            sc.refuse(label, mutate, filt, want, "y_mca series")
            ran += 1
        assert ran > 0 and (only is not None or ran == len(rows) == sc.refused), (ran, len(rows), sc.refused)
        # each guard shown to be what refuses: the same controls generate with the guard off in a patched generator copy
        gp = sc.root / "scripts" / "create_cases.py"
        text = gp.read_text()
        cans = (
            ("the stray-key guard (tear_indicator_min on the gate and the clot children)", _edit_children(clot, tear_indicator_min=0.5),
             (("    stray = [k for k in PROBE_ARM_ONLY_KEYS if k in child and child.get(RESTART_KIND_KEY) != PROBE_ARM_KIND]\n", "    stray = []\n"),)),
            ("the movie_extra_fields list guard (q on the gate and the clot children)", _edit_children(clot, movie_extra_fields=["q"]),
             (("    movie_extra_list_refusal(child, series)\n\n\ndef probe_arm_extra_bytes", "    pass\n\n\ndef probe_arm_extra_bytes"),
              # BATCH 105: a clock-stop continuation (W86_CAX) names its source's list and passes it through the same list rule at a second site
              ('        if "movie_extra_fields" in child:\n            movie_extra_list_refusal(child, series)\n', '        if "movie_extra_fields" in child:\n            pass\n'))),
        )
        ran_cans = 0
        for label, mutate, patches in cans:
            if only is not None and only not in label:
                continue
            ran_cans += 1
            c = sc.controls()
            mutate(c)
            g = text
            for old, new in patches:
                assert g.count(old) == 1, f"generator patch anchor {old[:70]!r} found {g.count(old)} times"
                g = g.replace(old, new)
            gp.write_text(g)
            try:
                shutil.rmtree(sc.root / "runs", ignore_errors=True)
                rc, last = sc._run(c, [W])
            finally:
                gp.write_text(text)
            assert rc == 0, f"can fail: without {label} the controls must be ACCEPTED: {last[:300]}"
            print(f"   y_mca series: can fail: without {label} the same controls generate")
        assert ran_cans > 0 or only is not None, "no can-fail row ran"
        print(f"   y_mca series: {ran} refusals seen on the whole matrix of a scratch copy, {ran_cans} guard shown to be what refuses")
    finally:
        sc.close()


def ax_id(controls: dict) -> str:
    """the id of the round vessel's steady child (a child of ANOTHER series than y_mca), by role"""
    ids = [k["child_id"] for k in controls["children"] if k["series"] != "y_mca"]
    assert ids, "no child of another series"
    return ids[0]


# ---- S21 (docket 20261005-1621, pipeline pass 2b) ---------------------------------
# The generator must refuse a dictionary carrying a built-in option or a deleted
# parameter (the solver refuses both by name at construction: s21BuiltInKeys,
# s21DeletedKeys), and a control key naming either. Each negative is run on its own,
# on a pristine copy, and must fail with its own message; the pristine copy must
# generate. A child row names no id: `None` is the clot child chosen by role, and a series row `None` is that child's series.
S21_GENERATOR_NEGATIVES = (
    ("template phaseClotProperties carries a built-in option",
     "template", "fsiAitken no;", "built-in option(s) ['fsiAitken']"),
    ("template phaseClotProperties carries a deleted parameter",
     "template", "phi0 0.5;", "deleted parameter(s) ['phi0']"),
    ("growth_parameters carries the deleted k1",
     "controls", ("growth_parameters", None, "k1", 0.0), "names the deleted parameter k1"),
    ("a child carries nFSICorrectors (camel case)",
     "controls", ("child", None, "nFSICorrectors", 60),
     "names the deleted parameter nFSICorrectors"),
    ("a child carries skeleton_us_bound (snake case)",
     "controls", ("child", None, "skeleton_us_bound", 1.0),
     "names the deleted parameter skeletonUsBound"),
    ("a child carries operator_audit_every (a pre-S21 control key)",
     "controls", ("child", None, "operator_audit_every", 20),
     "names the deleted parameter operatorAuditEvery"),
    ("a series carries skeleton_implicit_factor",
     "controls", ("series", None, "skeleton_implicit_factor", {"1000": 8}),
     "names the deleted parameter skeletonImplicitFactor"),
    ("a child carries material_courant",
     "controls", ("child", None, "material_courant", 0.5),
     "names the deleted parameter materialCourant"),
    ("a child carries fibre_slack (a built-in option)",
     "controls", ("child", None, "fibre_slack", "v1"),
     "names the built-in option fibreSlack"),
)


def s21_generator_negatives() -> None:
    fixture = role_child("y_mca", mm_role="lt", lacks=("restart_source_child",))
    with tempfile.TemporaryDirectory(prefix="am2020-s21-gen-") as tmp:
        root = build_case(Path(tmp))
        n = len(json.loads((root / "runs" / "matrix.json").read_text()))
        assert n == kept_children(), f"the pristine copy generated {n} children, expected {kept_children()}"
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
                    block = next(x for x in c["children"] if x["child_id"] == (name or fixture))
                elif level == "series":
                    block = c["series"][name or next(x for x in c["children"] if x["child_id"] == fixture)["series"]]
                else:
                    block = c[level]
                assert key not in block, f"{label}: {key} already present"
                block[key] = value
                controls_path.write_text(json.dumps(c, indent=1) + "\n")
            done = generate_whole(root)        # S33: the whole matrix in launch sets (the template and controls negatives here are per-child refusals, after the per-launch-set cap)
            said = done.stdout + done.stderr
            assert done.returncode != 0, f"{label}: the generator accepted it"
            assert expected in said, f"{label}: refused for another reason: {said[-400:]}"
            shutil.rmtree(root / "runs", ignore_errors=True)
            print(f"generator refuses: {label:<54} -> {expected}")


S23_SOLVER_C = Path(__file__).resolve().parents[3] / "user-applications" / "phaseClotAxisymmetricFluid" / "phaseClotAxisymmetricFluid.C"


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


# ---- case-engineer 05 (S25.1 C(b)): the odd-even stability gate on the clot phase ------------------------------------------------------
_STAB_NX, _STAB_NY = 40, 12


def _s26b_load(name: str, path: Path):
    import importlib.util
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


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
S262_REPO = ROOT_SCRIPTS_S26.parent


def _s33_generate(filt, mutate_controls=None, patch_generator=None, inspect=None):
    """filtered_generation's contract (rc, built, last line), on a copy whose y_mca series holds every clot child that is not filtered out dropped (the series' child count follows): the rule under test is then the only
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
        # every clot child but the filtered ones is dropped: the steady child, the gate and the child under test are what the rule under test needs
        drop = tuple(k["child_id"] for k in c["children"] if k["series"] == "y_mca" and k.get("mm_role") == "lt" and k["child_id"] not in filt)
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
    lt, gate = role_child("y_mca", mm_role="lt", lacks=("restart_source_child",)), role_child("y_mca", mm_role="gate")
    own_child = next(c for c in controls["children"] if c["child_id"] == lt)
    ratio = own_child["Gc_j_m2"] / 5.547      # the series' Gc_phys_j_m2 5.547 J/m2 times its stress and length ratios

    def edit(pid, _add=(), **kw):
        def m(c):
            hit = [x for x in c["children"] if x["child_id"] == pid]
            assert len(hit) == 1, pid
            for k in kw:
                assert k in hit[0] or k in _add, f"key absent: {pid} has no {k!r}; the mutation would test nothing"
            hit[0].update(kw)
        return m
    own = lambda phys: dict(Gc_phys_j_m2=phys, Gc_j_m2=phys * ratio)
    NEW = ("Gc_phys_j_m2",)          # the clot children carry no Gc_phys_j_m2 of their own: the negatives that give one introduce it
    for label, fn, why in (
            ("a Gc_phys_j_m2 below the series' 5.547 (5.0, its own derivation given)", edit(lt, NEW, **own(5.0)), "not below the series' 5.547"),
            ("a Gc_phys_j_m2 of 0", edit(lt, NEW, **own(0.0)), "not below the series' 5.547"),
            ("a Gc_phys_j_m2 that is not a number", edit(lt, NEW, Gc_phys_j_m2="554.7", Gc_j_m2=554.7 * ratio), "not below the series' 5.547"),
            ("a Gc_j_m2 100 times the series' with no Gc_phys_j_m2", edit(lt, Gc_j_m2=100 * own_child["Gc_j_m2"]), "the derivation says"),
            ("a Gc_phys_j_m2 of 554.7 with the series' Gc_j_m2 left (the written Gc would not be the child's own)", edit(lt, NEW, Gc_phys_j_m2=554.7), "the derivation says"),
            ("a Gc_phys_j_m2 of 554.7 with a Gc_j_m2 one percent off its derivation", edit(lt, NEW, Gc_phys_j_m2=554.7, Gc_j_m2=554.7 * ratio * 1.01), "the derivation says"),
            ("Gc_phys_j_m2 on the gate (it has no clot)", edit(gate, NEW, **own(554.7)), "read only for an lt (clot) child"),
            ("an onset above the critical stretch (1.6 / 1.55)", edit(lt, network_damage_onset_stretch=1.6, network_critical_stretch=1.55), "must exceed network_damage_onset_stretch"),
            ("an onset equal to the critical stretch (1.55 / 1.55)", edit(lt, network_damage_onset_stretch=1.55, network_critical_stretch=1.55), "must exceed network_damage_onset_stretch"),
            ("an onset at 1.0 (the solver refuses lf <= 1)", edit(lt, network_damage_onset_stretch=1.0), "must be a finite number above 1"),
            ("an onset below 1 (0.9)", edit(lt, network_damage_onset_stretch=0.9), "must be a finite number above 1"),
            ("a critical stretch of 1e300 (its cube overflows)", edit(lt, network_damage_onset_stretch=100.0, network_critical_stretch=1e300), "is not representable"),
            ("a critical stretch that is a string", edit(lt, network_critical_stretch="1.55"), "must be a finite number above 1"),
            ("the GATE at an onset above its critical stretch (the rule holds for the gate too)", edit(gate, network_damage_onset_stretch=1.6), "must exceed network_damage_onset_stretch")):
        rc, _built, last = _s33_generate([lt], mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:400])
        print(f"   s33 oi123: refused {label}: ...{last[-100:]}")
    # the same child is ACCEPTED when its rule is removed from a patched generator copy: each refusal above is that rule's, not another's
    for label, fn, anchor in (
            ("the Gc floor", edit(lt, NEW, **own(5.0)), ("or g < base:", "or False:")),
            ("onset below critical", edit(lt, network_damage_onset_stretch=1.6, network_critical_stretch=1.55), ("if not critical > onset:", "if False:")),
            ("the stretch above 1", edit(lt, network_damage_onset_stretch=1.0), ("or not v > 1:", "or False:")),
            ("the cube's representability", edit(lt, network_damage_onset_stretch=100.0, network_critical_stretch=1e300), ("        critical ** 3\n", "        critical * 1\n"))):
        rc, built, last = _s33_generate([lt], mutate_controls=fn, patch_generator=anchor)
        assert rc == 0 and built == [lt], (label, rc, last[:300])
        print(f"   s33 oi123: can fail: with {label} removed from a patched generator copy the refused child generates")
    # the readback: a generator that writes the series' Gc for a child that derived its own is refused when it reads the file back
    rc, built, last = _s33_generate([lt], mutate_controls=edit(lt, NEW, **own(554.7)), patch_generator=('"Gc": child.get("Gc_j_m2") or fixed["Gc_j_m2"],', '"Gc": fixed["Gc_j_m2"],'))
    assert rc != 0 and "phaseClotProperties Gc is" in last, (rc, last[:400])
    print(f"   s33 oi123: the written Gc is read back against the child's own derivation: a writer that keeps the series' value is refused: ...{last[-100:]}")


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
    NU_Y, PORE_Y = "2.0754521963824288e-09", "7.026270456503014e-10"
    lt = role_child("y_mca", mm_role="lt", lacks=("restart_source_child",))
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
        rc, last, f = _s33_pore_generate(lt)
        assert rc == 0, last
        assert rd_pore(f) == [PORE_Y] and PORE_Y != NU_Y, rd_pore(f)
        assert abs(float(PORE_Y) / float(NU_Y) - 1.30 / 3.84) < 1e-12 and "nuPore" not in f["physicalProperties"]
        print(f"   s33 pore: {lt} nuPore {PORE_Y} (nu {NU_Y}, ratio 1.30/3.84); physicalProperties holds none")

    if want("y_eq_nu"):
        eq = lambda c: c["series"]["y_mca"].__setitem__("nu_pore_m2_s", c["series"]["y_mca"]["nu_m2_s"])
        refused("a Y card with nuPore equal to nu", lt, eq, (), "series y_mca: nu_pore_m2_s")
        refused("the series check removed: the written-file read-back", lt, eq, ((ser_chk, "pass"),), "phaseClotProperties nuPore")
        rc, last, f = _s33_pore_generate(lt, eq, ((ser_chk, "pass"), (props_rb, "")))
        assert rc == 0 and rd_pore(f) == [NU_Y], (rc, last)
        print("   s33 pore: a Y card with nuPore equal to nu is REFUSED by the series check; with it removed the written-file read-back refuses; with both removed it is ACCEPTED and the file holds nuPore = nu")

    if want("y_mu_blood"):
        blood = lambda c: (c["series"]["y_mca"][y_family_key()]["material_phys"].__setitem__("mu_pore_phys_pa_s", 3.84e-3), c["series"]["y_mca"].__setitem__("nu_pore_m2_s", c["series"]["y_mca"]["nu_m2_s"]))
        refused("a Y card whose mu_pore is the blood's, nu_pore consistent with it", lt, blood, (), "nu_pore_sim_m2_s derives to")
        rc, last, f = _s33_pore_generate(lt, blood, ((pin, "pass"),))
        assert rc == 0 and rd_pore(f) == [NU_Y], (rc, last)
        print("   s33 pore: a Y card with the blood's 3.84 mPa s as its pore viscosity (both keys consistent) is REFUSED by the units pin 7.0262e-10; with the pin removed it is ACCEPTED")

    if want("key_missing_y"):
        drop = lambda c: c["series"]["y_mca"].pop("nu_pore_m2_s")
        refused("a Y card with the key missing", lt, drop, (), "declares rho_kg_m3 without its pair")
        refused("the pair rule removed: the units check", lt, drop, ((triple, "    if False:"),), "series y_mca: nu_pore_m2_s")
        refused("both removed: the written-file read-back", lt, drop, ((triple, "    if False:"), (ser_chk, "pass")), "phaseClotProperties nuPore")
        print("   s33 pore: a Y card with nu_pore_m2_s missing is REFUSED by the plasma-triple rule; the Y card with that rule removed is refused by the units check, and with both removed by the read-back (three layers, each seen to fire)")

    if want("y_material_keys"):
        mat = lambda c: c["series"]["y_mca"][y_family_key()]["material_phys"]
        refused("a Y card without mu_pore_phys_pa_s", lt, lambda c: mat(c).pop("mu_pore_phys_pa_s"), (), "y_mm.material_phys holds")
        refused("a Y card with mu_pore_phys_pa_s 0", lt, lambda c: mat(c).__setitem__("mu_pore_phys_pa_s", 0.0), (), "must be a positive number")
        refused("the key list without mu_pore (the old tuple): a key nobody reads", lt, None, ((mat_keys, mat_keys.replace(', "mu_pore_phys_pa_s")', ")")),), "y_mm.material_phys holds")
        print("   s33 pore: a Y card without mu_pore_phys_pa_s, or with 0, is REFUSED by the closed key list; with the key dropped from Y_MM_MATERIAL_KEYS the card that carries it is REFUSED as holding an extra key (the key is read, not inert)")

    if want("writer_skipped"):
        refused("a writer that skips nuPore (the template carries none)", lt, None, ((wr_call, "pass"),), "holds nuPore 0 times")
        refused("the plasma read-back removed: the Y units read-back of the written file", lt, None, ((wr_call, "pass"), (rb, "        pass\n")), "phaseClotProperties writes nuPore 0 times")      # a Y child has a second layer (y_mm_props_readback); the non-Y child this was written on had none
        rc, last, f = _s33_pore_generate(lt, None, ((wr_call, "pass"), (rb, "        pass\n"), (props_rb, "")))
        assert rc == 0 and rd_pore(f) == [] and "nuPore" not in f["phaseClotProperties"], (rc, last)
        print("   s33 pore: a writer that skips nuPore is REFUSED by the read-back (zero entries); with it removed the Y units read-back refuses; with both removed the file has no nuPore (the solver would stop at construction)")

    if want("key_in_physical"):
        put = (phys_write, phys_write + '    _pp = case / "constant" / "physicalProperties"\n    _pp.write_text(_pp.read_text() + "nuPore [0 2 -1 0 0 0 0] 7.0262e-10;\\n")\n')
        refused("nuPore written into physicalProperties", lt, None, (put,), "physicalProperties holds nuPore")
        rc, last, f = _s33_pore_generate(lt, None, (put, (rb, "        pass\n")))
        assert rc == 0 and "nuPore [0 2 -1 0 0 0 0] 7.0262e-10;" in f["physicalProperties"], (rc, last)
        print("   s33 pore: nuPore written into physicalProperties (silently inert there) is REFUSED by the read-back; with it removed the file holds the key and the run would not see it")

    if want("wrong_dims"):
        bad = (dims, 'PORE_DIMS = "[0 0 0 0 0 0 0]"\n')
        refused("nuPore written dimensionless", lt, None, (bad,), "not written as a dimensioned scalar")
        rc, last, f = _s33_pore_generate(lt, None, (bad, (rb, "        pass\n")))
        assert rc == 0 and "nuPore [0 0 0 0 0 0 0] " in f["phaseClotProperties"], (rc, last)
        print("   s33 pore: nuPore written with other dimensions is REFUSED by the read-back (it checks a literal, not the writer's constant); with it removed the file holds the wrong dimensions")
    assert ran, f"no S33 pore section named {only!r}"


def s33_tooling_checks(only: str | None = None) -> None:
    sections = (("hentry", _s33_hentry_section), ("oi123", _s33_oi123_section), ("pore", _s33_pore_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S33 tooling section named {only!r}"


# ---- S34 flat-fork tip-tear series (design research/designs/2026-11-19-case-fork-tip-tear.md rev. 3, section 3, 5, 10; docket research/investigations/20261119-1411-case-fork-tip-tear/; BATCH 91) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s34tt_checks('<section>')"   (sections: expect, refusals, patched, units, s42, b105, cax, halftol, bm21; about 30 s per generation)
#   gen       each new child generates alone; its controls entry differs from MCA_S29's only in the keys its cell names; its generated files differ from MCA_S29's in child.json and constant/phaseClotProperties only,
#             and the dictionary differs in exactly the lines its cell names (G, E1, E2 for 36.5 kPa; the two stretches for 1.50 / 1.80); the clot block and the write plan (4.321 GiB) are MCA_S29's.
#   expect    (re-aimed, BATCH 103) W86_FS carries the S44 design 2026-12-01-S44-fibre-stress-rupture-and-packing-only-driver.md sec. 9 verbatim at the end of `expectation`; three plants (a line removed, the P1 band [0.05, 0.60] -> [0.05, 0.61], a clause added) are refused.
#   halftol   (RESTORED, BATCH 105, OI-147) the continuation rules W86_CAX reaches beyond the clock-stop negatives of `cax`: it passes on the real controls and nine plants (tolerance / physics key / library / source a restart / source end off a write / probe keys) are refused for their words, the entry rule's library plants too; the fixed_dt, adaptive_dt and probe_arm rows stay retired (no active child reaches them)
#   refusals  R1-R7, R9 and the non-Y series: each one-key negative in a scratch controls is refused for its own words (see the table in design section 5).
#   patched   R8 and R10: the writer that keeps the series' G is refused by the readback and, with the readback removed, writes the defect; the exemption's key set too narrow is refused as "differs from its gate".
#   units     R11: y_gate/y_mm_units.py exits 0; four defects planted in a copy (E1 = G0, a child_material that ignores G0, the table at 29.3 kPa, the E2 ratio dropped) each make it exit 1.
#   preempt   the s32 negative "the source edited, the probe not" with the three ids absent from its tuple is pre-empted by the pairs rule ("differs from its gate"), and with them present it fails on "differs from its source".
#   batch91   the notebook's BATCH 91: BATCHES / LAUNCHES / seeds / restarts / launch_plan refusals; every launch's filter generates by itself, one child, 4.321 GiB.
TENSION_DESIGN = "research/designs/2026-12-02-case-b105-w86-followups.md"     # (re-aimed at the BATCH 105 build: the modulus-rule design 2026-12-01-modulus-rule-for-the-tension-side-law.md is on file, its children retired; before, at the BATCH 103 build: the S43 design 2026-11-30-S43-tension-only-damage-driver.md, W86_DT; the S42 design 2026-11-29-S42-skeleton-law-tension-branch.md, W86_TK / W86_LC; the half-tolerance design 2026-11-28-S41-revert-and-W86-half-tolerance.md)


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


def s34tt_child() -> str:
    """The flat-fork tip-tear series' clot child that is still active, by role: a clot child that starts from its gate and carries its own stiffness G0_phys_pa."""
    return role_child("y_mca", mm_role="lt", has=("G0_phys_pa",), lacks=("restart_source_child",))


def _s34tt_expect_section() -> None:
    """Each BATCH 105 child (W86_CA_DC, W86_M22, W86_CAX, W86_BM, W86_BM21) carries its pre-registration of TENSION_DESIGN verbatim after one heading and one feeds line: the expectation ENDS with the paragraph 'All three' of sec. 5, a blank line and the child's own
    text (sec. 5's paragraph and table for W86_CA_DC and W86_M22; sec. 5's two paragraphs of W86_CAX, restart checks (a)-(c), readings and its clock-stop reading; sec. 9's Pre-registration and Risk bullets for W86_BM; sec. 10's Pre-registration, no-prediction and Depends-on bullets for W86_BM21), character for character. Three plants per child must each be refused; a controls text that is not an exact slice of the
    design makes THIS section fail (it never edits either)."""
    # RE-AIMED at the BATCH 105 build (2026-12-02): the follow-up design's sec. 5 and 9; (before: the modulus-rule design's sec. 6 for W86_TK44 and W86_CA; the S43 design's for W86_DT; and so on).
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    kids = {c["child_id"]: c for c in controls["children"]}
    d = (S262_REPO / TENSION_DESIGN).read_text()
    cut = lambda a, b: d[d.index(a):d.index(b)].rstrip("\n")
    all3 = cut("**All three:**", "**W86_CA_DC (does")
    stage = {"W86_CA_DC": cut("**W86_CA_DC (does", "**W86_M22 (where"), "W86_M22": cut("**W86_M22 (where", "**W86_CAX ("), "W86_CAX": cut("**W86_CAX (", "## 6."), "W86_BM": cut("- **Pre-registration.** G1-G4 as section 5", "- **Will not claim:**"), "W86_BM21": cut("- **Pre-registration.** G1-G4 as section 5, with W86_BM's G.", "- **Will not claim:** a clot type")}
    word = {"W86_CA_DC": ("ratio <= 1.03", "ratio <= 1.04"), "W86_M22": ("at most 6.3 um", "at most 6.4 um"), "W86_CAX": ("within 0.3 %", "within 0.4 %"), "W86_BM": ("16 % or more", "17 % or more"), "W86_BM21": ("0.85 or below", "0.80 or below")}
    assert set(stage) <= set(kids) and "G4 (cold starts)" in all3 and "Instrument check first" in stage["W86_CA_DC"] and "No prediction is written" in stage["W86_M22"] and "Restart checks, each able to fail" in stage["W86_CAX"] and "If it stops on the clock before 48.444 ms" in stage["W86_CAX"] and "Risk, stated" in stage["W86_BM"] and "Depends on W86_BM" in stage["W86_BM21"] and "Risk, stated" not in stage["W86_BM21"] and len(all3) > 400 and all(len(v) > 600 for v in stage.values()), {k: len(v) for k, v in stage.items()}
    assert all(word[k][0] in stage[k] for k in stage), "a plant's word is not in the design"

    def defects(texts: dict) -> list:
        out = []
        for who, t in texts.items():
            reg = all3 + "\n\n" + stage[who]
            head = t[:-len(reg)] if t.endswith(reg) else None
            if head is None or head.count("\n") != 3 or "**This child feeds:**" not in head:
                lines = [l for l in reg.split("\n") if l.strip()]
                missing = [l for l in lines if l not in t]
                out.append(f"{who}: the expectation does not end with the follow-up design's sec. 5 / 9 verbatim after one heading and one feeds line ({len(missing)} lines missing" + (f", first {missing[0][:60]!r}" if missing else ", or text added") + ")")
        return out
    good = {cid: kids[cid]["expectation"] for cid in stage}
    assert defects(good) == [], defects(good)
    for cid in stage:
        for key in ("role", "_what_a_failing_run_looks_like"):
            assert isinstance(kids[cid][key], str) and len(kids[cid][key]) > 200, (cid, key)
    for N in stage:
        lines = [l for l in (all3 + "\n\n" + stage[N]).split("\n") if l.strip()]
        line2 = lines[min(4, len(lines) - 1)]
        altered = good[N].replace(word[N][0], word[N][1])
        for label, texts in ((f"a line removed from {N}", {N: good[N].replace(line2, "")}), (f"a word altered in {N} ({word[N][0]!r} -> {word[N][1]!r})", {N: altered}),
                             (f"a clause added to {N}", {N: good[N] + " (the band may be widened after the run.)"})):
            assert good[N] != texts[N] and defects(texts), label
    print(f"   B105 expect: {sorted(stage)} carry the follow-up design's sec. 5 ('All three', {len(all3)} characters) and their own text ({', '.join(f'{k} {len(v)}' for k, v in stage.items())}) verbatim; 3 plants refused on each")



def _s34tt_refusals_section() -> None:
    D, gate = s34tt_child(), role_child("y_mca", mm_role="gate")
    kids = {c["child_id"]: c for c in json.loads((CASE / "constant" / "mainCaseControls.json").read_text())["children"]}
    gate_c, cc = kids[gate]["skeleton_law_coeffs"], kids[D]["skeleton_law_coeffs"]
    cases = (
        ("R1 G0_phys_pa on the gate (it has no clot: the key would be inert)", _s34tt_edit(gate, G0_phys_pa=36500.0), f"{gate}: G0_phys_pa is read only for an lt (clot) child"),
        ("R2 G0_phys_pa NaN", _s34tt_edit(D, G0_phys_pa=float("nan")), "G0_phys_pa nan must be a finite number above 0"),
        ("R2 G0_phys_pa 0", _s34tt_edit(D, G0_phys_pa=0), "G0_phys_pa 0 must be a finite number above 0"),
        ("R2 G0_phys_pa -1", _s34tt_edit(D, G0_phys_pa=-1), "G0_phys_pa -1 must be a finite number above 0"),
        ("R2 G0_phys_pa True (a bool is not a number)", _s34tt_edit(D, G0_phys_pa=True), "G0_phys_pa True must be a finite number above 0"),
        ("R2 G0_phys_pa as a string", _s34tt_edit(D, G0_phys_pa="36500"), "G0_phys_pa '36500' must be a finite number above 0"),
        ("R3 G0_phys_pa 36500 with the gate's coefficients", _s34tt_edit(D, skeleton_law_coeffs=dict(gate_c)), "skeleton_law_coeffs.E1_pa (the child's own G0_phys_pa) is "),
        ("R4 the 36.5 coefficients with no G0_phys_pa", _s34tt_edit(D, G0_phys_pa=KeyError), "skeleton_law_coeffs.E1_pa (the series' derivation (a child that wants another stiffness names G0_phys_pa)) is "),
        ("R5 E2 = E1 (off the series' ratio, E1 right)", _s34tt_edit(D, skeleton_law_coeffs=dict(cc, E2_pa=cc["E1_pa"])), "skeleton_law_coeffs.E2_pa (the child's own G0_phys_pa)"),
        ("R5 E2 at the gate's value on the 36.5 kPa child", _s34tt_edit(D, skeleton_law_coeffs=dict(cc, E2_pa=gate_c["E2_pa"])), "skeleton_law_coeffs.E2_pa (the child's own G0_phys_pa)"),
        ("R6 G_pa the series' G on D and its gate", _s34tt_edit((D, gate), G_pa=24.958481611681997), f"{D}: G_pa 24.958481611681997 disagrees with 0.5*E1_pa = {0.5 * cc['E1_pa']!r}"),
        ("R7 D1 0.2 on D", _s34tt_edit(D, skeleton_law_coeffs=dict(cc, D1=0.2)), "skeleton_law_coeffs.D1"),
        ("R7 kappa 1.0 on D", _s34tt_edit(D, skeleton_law_coeffs=dict(cc, kappa=1.0)), "skeleton_law_coeffs.kappa"),
        ("R9 platelet_bind_rate x1.1 on D (the exemption does not widen)", _s34tt_edit(D, platelet_bind_rate=1.1 * kids[D]["platelet_bind_rate"]), f"{D} differs from its gate {gate} in ['platelet_bind_rate']"),
        ("R9 n_correctors 5 on D", _s34tt_edit(D, n_correctors=5), f"{D} differs from its gate {gate} in ['n_correctors']"),
        ("the rupture pair on D: onset 1.9 above critical 1.8 (the existing rule holds for the clot children)", _s34tt_edit(D, network_damage_onset_stretch=1.9), "must exceed network_damage_onset_stretch"),
    )
    for label, fn, why in cases:
        rc, _built, last = _s33_generate([D], mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:500], why)
        print(f"   s34tt refusals: refused {label}: ...{last[-120:]}")
    # the SAME controls, valid (no mutation): D generates (the negatives above are the mutation's, not the child's)
    rc, built, last = _s33_generate([D])
    assert rc == 0 and built == [D], (D, rc, last[:300])
    print(f"   s34tt refusals: the unmutated child {D} generates (each refusal above is its mutation's)")


def _s34tt_patched_section() -> None:
    D, gate = s34tt_child(), role_child("y_mca", mm_role="gate")
    g_d = repr(0.5 * next(c for c in controls_children() if c["child_id"] == D)["skeleton_law_coeffs"]["E1_pa"])      # the child's own G (E1 / 2), whatever its G0 (BATCH 105: W86_CA_DC's 11.133356814494324)
    series_g = ('"G": s25_g_pa(child),', '"G": y_mm_derived(series)["G0_sim_pa"],')                  # R8: the writer uses the SERIES' G (24.958) for a child whose own is 31.0916
    s25_rb = ("        if len(w) != 1 or float(w[0]) != value:", "        if False:")                                  # the S25 read-back of G == E1/2 (the first layer) removed
    y_rb = ('("G", d["G0_sim_pa"]), ', "")                                                              # y_mm_props_readback's G removed (the second layer)
    rc, built, last = _s33_generate([D], patch_generator=series_g)
    assert rc != 0 and f"G written as ['24.958481611681997']; under valanisLandelTrilinear it must be exactly E1/2 = {g_d}" in last, (rc, last[:400])
    print(f"   s34tt patched: R8 a writer that keeps the series' G for {D} is refused by the first layer, the S25 read-back of the WRITTEN G against E1/2: ...{last[-110:]}")
    rc, built, last = _s33_generate([D], patch_generator=[series_g, s25_rb])
    assert rc != 0 and f"phaseClotProperties G is 24.958481611681997, the derivation says {g_d}" in last, (rc, last[:400])
    print(f"   s34tt patched: R8 with the S25 layer removed the same writer is refused by y_mm_props_readback against the child's own derivation: ...{last[-110:]}")
    written = {}

    def keep(root):
        written["props"] = (root / "runs" / D / "constant" / "phaseClotProperties").read_text()
    rc, built, last = _s33_generate([D], patch_generator=[series_g, s25_rb, y_rb], inspect=keep)
    assert rc == 0 and built == [D] and re.search(r"(?m)^G 24\.958481611681997;", written["props"]) and "G 31.09" not in written["props"], (rc, last[:300])
    print("   s34tt patched: can fail: with both read-backs removed the same writer ACCEPTS and the written phaseClotProperties holds G 24.958481611681997 (the defect the two layers catch)")
    keys = 'Y_MM_LT_CLOT_KEYS = frozenset({"network_critical_stretch", "network_damage_onset_stretch", "Gc_phys_j_m2", "Gc_j_m2", "G0_phys_pa", "skeleton_law_coeffs"})'
    for label, new, frag in (
            ("skeleton_law_coeffs out of the exempt keys", keys.replace(', "skeleton_law_coeffs"', ""), f"{D} differs from its gate {gate} in ['skeleton_law_coeffs']"),
            ("G0_phys_pa out of the exempt keys", keys.replace(', "G0_phys_pa"', ""), f"{D} differs from its gate {gate} in ['G0_phys_pa']"),
            ("network_critical_stretch out of the exempt keys", keys.replace('"network_critical_stretch", ', ""), f"{D} differs from its gate {gate} in ['network_critical_stretch']")):
        rc, _b, last = _s33_generate([D], patch_generator=(keys, new))
        assert rc != 0 and frag in last, (label, rc, last[:400])
        print(f"   s34tt patched: R10 {label} is refused as a physics difference from its gate: ...{last[-110:]}")
    own_bind = next(c for c in controls_children() if c["child_id"] == D)["platelet_bind_rate"]
    rc, built, last = _s33_generate([D], patch_generator=(keys, keys.replace('"G0_phys_pa", "skeleton_law_coeffs"', '"G0_phys_pa", "skeleton_law_coeffs", "platelet_bind_rate"')), mutate_controls=_s34tt_edit(D, platelet_bind_rate=1.1 * own_bind))
    assert rc == 0 and built == [D], (rc, last[:300])
    print("   s34tt patched: R10 can fail the other way: with the exempt set widened by platelet_bind_rate the 10% change on D generates (the key set, not the child, is what holds it)")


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
    # BATCH 105: the modulus rule as a fit per row (y_mm_units.modulus_from_75pct): each defect planted in a copy must fail the self-test for the rule's own words
    rule_plants = (("an unfitted row answered with the first row (no refusal)", '    raise ValueError(f"y_mm_units modulus rule: no fitted row for target', '    return next(iter(MODULUS_FIT.items()))\n    raise ValueError(f"y_mm_units modulus rule: no fitted row for target'),
                   ("the first two rows' G0 swapped", "(1849.2, 1.30, 1.0): (11.306, 163.6,", "(1849.2, 1.30, 1.0): (13.071, 163.6,"),
                   ("the rounded N 163.6 used instead of the fit's G0", "    return key[0] / val[0]\n", "    return val[1]\n"),
                   ("no rounding to the approved digits", 'return float(f"{g0:.{MODULUS_RULE_DIGITS - 1}e}")', "return g0"),
                   ("a bool accepted as a number", "isinstance(value, bool) or ", ""),
                   ("the onset stretch and the width not in the key (the BATCH 104 rule's single factor by target)", "zip(got, (key[0] * 1e3, key[1], key[2]))", "zip(got[:1], (key[0] * 1e3,))"),
                   ("the onset width not in the key", "zip(got, (key[0] * 1e3, key[1], key[2]))", "zip(got[:2], (key[0] * 1e3, key[1]))"),
                   ("the tear stretch not checked", "    if not lc > key[1] or lc < val[3] * (1.0 - 1e-9):", "    if False:"))
    for label, old, new in rule_plants:
        assert text.count(old) == 1, (label, text.count(old))
        with tempfile.TemporaryDirectory(prefix="am2020-b105-units-") as tmp:
            q = Path(tmp) / "y_mm_units.py"
            q.write_text(text.replace(old, new))
            bad = subprocess.run([sys.executable, "-B", str(q)], capture_output=True, text=True)
        assert bad.returncode != 0 and "y_mm_units modulus rule:" in bad.stderr, (label, bad.returncode, bad.stderr[-300:])
        print(f"   b105 units: the modulus rule with {label} planted in a copy exits {bad.returncode}: {bad.stderr.strip().splitlines()[-1][:150]}")



def _s42_tension_section() -> None:
    """S42 (design 2026-11-29-S42 rev. 2 sections 7, 9; V8): the tension branch on the active clot child D. Eight keys at the pin generate and write E2t D1t D2t
    (read back from the written dictionary); each generator refusal fires on its own mutation for its own words: three of the keys only (item 1), D1t >= D2t (item 2),
    a non-finite E2t_pa (item 2), a soft tension slope that fails admissibility (item 3), and D1t off the series' pin (y_mm_child_refusal)."""
    import importlib.util
    sp = importlib.util.spec_from_file_location("create_cases_s42", CASE / "scripts" / "create_cases.py")
    gen = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(gen)
    D = s34tt_child()
    kids = {c["child_id"]: c for c in json.loads((CASE / "constant" / "mainCaseControls.json").read_text())["children"]}
    tension = {k for k, _dk in gen.S42_LT_TENSION}
    cc = {k: v for k, v in kids[D]["skeleton_law_coeffs"].items() if k not in tension}     # the five-key base: the first active lt child (W86_FS, since BATCH 103; W86_DT before) carries none of the three (W86_TK, which did, is retired); the section builds the eight-key and the refused variants itself
    assert len(cc) == 5 and not (tension & set(cc)), (D, sorted(cc))
    c8 = dict(cc, E2t_pa=gen.Y_MM_TENSION["e2t"] * 0.5 * cc["E1_pa"], D1t=gen.Y_MM_TENSION["D1t"], D2t=gen.Y_MM_TENSION["D2t"])
    seen = {}

    def grab(root):
        seen["pcp"] = (root / "runs" / D / "constant" / "phaseClotProperties").read_text()
    rc, built, last = _s33_generate([D], mutate_controls=_s34tt_edit(D, skeleton_law_coeffs=c8), inspect=grab)
    assert rc == 0 and built == [D], (rc, built, last[:400])
    blk = re.search(r"(?m)^skeletonLawCoeffs\n\{\n([^}]*)\}", seen["pcp"]).group(1)
    got = dict(re.findall(r"(?m)^\s*(\w+)\s+([^;\s]+);", blk))
    assert sorted(got) == sorted(["E1", "E2", "D1", "D2", "kappa", "E2t", "D1t", "D2t"]) and float(got["E2t"]) == c8["E2t_pa"] and float(got["D2t"]) == 0.3251, got
    print(f"   s42 tension: the eight-key {D} generates and writes E2t {got['E2t']} D1t {got['D1t']} D2t {got['D2t']}")
    cases = (
        ("item 1: E2t_pa alone", dict(cc, E2t_pa=c8["E2t_pa"]), "or those and all three of E2t_pa, D1t, D2t (S42 section 9 item 1)"),
        ("item 2: D1t 0.4 >= D2t", dict(c8, D1t=0.4), "the tension branch needs E2t_pa > 0 and 0 < D1t < D2t (S42 section 9 item 2"),
        ("item 2: E2t_pa NaN", dict(c8, E2t_pa=float("nan")), "skeleton_law_coeffs E2t_pa nan is not a finite number"),
        ("item 3: E2t_pa = 0.025 E1 (e2t 0.05)", dict(c8, E2t_pa=0.025 * cc["E1_pa"]), "the law is not admissible: l tauHat' - tauHat"),
        ("the pin: D1t 0.09", dict(c8, D1t=0.09), "skeleton_law_coeffs.D1t (S42 option A) is 0.09"),
    )
    # items 2 and 3 run with the series' pin patched out of the scratch generator (on D the pin would fire first): the rule under test is the only one that can fire
    unpin = ("    if all(ck in c for ck, _dk in S42_LT_TENSION):\n        _y_mm_close(", "    if False:\n        _y_mm_close(")
    for label, coeffs, why in cases:
        patch = unpin if label.startswith("item 2") or label.startswith("item 3") else None
        rc, _built, last = _s33_generate([D], mutate_controls=_s34tt_edit(D, skeleton_law_coeffs=coeffs), patch_generator=patch)
        assert rc != 0 and why in last, (label, rc, last[:500], why)
        print(f"   s42 tension: refused {label}{' (pin patched out)' if patch else ''}: ...{last[-140:]}")


# ---- BATCH 105 (design research/designs/2026-12-02-case-b105-w86-followups.md rev. 2; docket research/investigations/20261202-1004-case-b105-w86-followups/): W86_CA_DC, W86_M22, W86_BM (the three cold starts; the continuation is a later part) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s34tt_checks('b105')"   (about 3 min: one generation per refusal)
B105_SEED_SHA = {"U": "e2bcdc3d09f4246fac37c0346314c2894bb49a0fd868f76af2b07c370a723ce2", "p": "1b3e6ea0e0c38252bbd8de76205d6c39e1572ead47a4a069391df3f8f2e9f947"}     # log.mmStart fields U / p sha256 of the seed's copied statements (y_mm_start.py L224); read in the returned BATCH 104 children (runs 20261202-044825 and 20261202-045706) and in W86_FS, W86_DT, W86_TK, W86_LC
B105_G0 = {"W86_CA_DC": 13070.0, "W86_M22": 21840.0, "W86_BM": 3060.0}      # the rule's rows 13.07 kPa (2303.6 kPa, onset 1.50) and 3.06 kPa (560.0 kPa, onset 1.50); 21840 is a SENSITIVITY value, not a rule row
B105_DC_DECLARED = {"max_delta_t_s": 0.0011 / 155, "end_time_s": 0.0078, "write_interval_s": 0.0066, "write_schedule": {"movie": [[0.0, 0.0077, 0.0011]], "be": [[0.0, 0.0066, 0.0066]]}, "price_basis": {"steps_upper": 1150, "clock_stop_sets": 1}}
B105_TEXT_KEYS = {"child_id", "role", "expectation", "_what_a_failing_run_looks_like", "_every_number_and_its_source"}
B105_LAW_G = {"W86_CA_DC": "11.133356814494324", "W86_M22": "18.603864791779344", "W86_BM": "2.606585451595458"}      # the generator's own G (y_mm_child_material at the child's G0); the child's feeds line and failing text print it


def _b105_section() -> None:
    """BATCH 105. (1) Each child is the BATCH 104 baseline child's archived card in every key but the declared ones (W86_CA_DC: the step cap, the end, the write plan, the price basis; W86_M22 and W86_BM: G0_phys_pa and the
    coefficients that follow it, E1 = 2 G0 x the stress ratio, E2t = 6.5256 G, D1t, D2t and the compression side as the baseline's); (2) the modulus rule: the rows give 13070 Pa (W86_CA_DC) and 3060 Pa (W86_BM) from the child's own onset,
    width and tear stretch, an unfitted row is refused, and 21840 (W86_M22) and 36500 are labelled sensitivity values that no row gives; (3) the seed hashes the children record are the pipeline's (log.mmStart of the returned
    BATCH 104 runs, on disk or not); (4) the cap and the end rules: a step cap that does not divide the write intervals (9.4e-6), an end time past the last movie mark by more than a tenth of an interval (0.008), a cap above the series' are
    refused for their own words, the 13.07 kPa coefficients on W86_M22 and the 36.5 kPa tension slope on W86_BM are refused, each unmutated child generates alone, and two of the clot children in ONE launch set are refused by the 8 GiB
    cap (the launches are separate sessions); (5) the price of each child against its cap."""
    import importlib.util
    sys.path.insert(0, str(YMM_SCRIPTS / "y_gate"))
    import y_mm_units
    sp = importlib.util.spec_from_file_location("create_cases_b105", CASE / "scripts" / "create_cases.py")
    gen = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(gen)
    kids = {c["child_id"]: c for c in controls_children()}
    arch = json.loads((CASE / "archive" / "retiredChildren.json").read_text())
    # the reference cards are the ARCHIVED clot children of BATCH 104 (the archive's record of that batch names them; found by batch number and by G0, never spelt: a retired id as a string constant is a guard finding)
    cards = {cid: json.loads(next((c["text"] for c in arch["children"] if c["child_id"] == cid), None) or json.dumps(kids[cid])) for cid in arch["batches"]["104"]["children"]}      # W86_CA is ACTIVE since BATCH 105's W86_CAX restarts it (the archive holds the other)
    base = next(c for c in cards.values() if c["G0_phys_pa"] == 13070.0)
    t36 = next(c for c in cards.values() if c["G0_phys_pa"] == 36500.0)
    base_id = base["child_id"]
    assert len(cards) == 2 and base["series"] == "y_mca" and base["mm_role"] == "lt" and base["skeleton_law_coeffs"]["E2t_pa"] == gen.Y_MM_TENSION["e2t"] * 0.5 * base["skeleton_law_coeffs"]["E1_pa"] and base["movie_extra_fields"] == ["thetaNetRef"], base_id
    s_r = 8.518253109789077e-4      # the series' stress ratio (y_mm_units.derive; W86_CA's G 11.133356814494324 = 13070 x s_r)

    def card_ok(cid, c, g0):
        diff = {k for k in set(c) | set(base) if c.get(k) != base.get(k)}
        want = B105_TEXT_KEYS | (set(B105_DC_DECLARED) if cid == "W86_CA_DC" else {"G0_phys_pa", "skeleton_law_coeffs"})
        assert diff <= want and B105_TEXT_KEYS <= diff, (cid, sorted(diff - want), sorted(B105_TEXT_KEYS - diff))
        assert c["G0_phys_pa"] == g0, (cid, "G0_phys_pa is not", g0, "but", c["G0_phys_pa"])
        if cid == "W86_CA_DC":
            for k, v in B105_DC_DECLARED.items():
                assert c[k] == v, (cid, k, c[k], v)
            assert c["skeleton_law_coeffs"] == base["skeleton_law_coeffs"], (cid, "the law is not the baseline's")
        k = c["skeleton_law_coeffs"]
        assert all(x in k for x in ("E2t_pa", "D1t", "D2t")), (cid, "the tension-side law is not on the card")
        assert k["E2t_pa"] == gen.Y_MM_TENSION["e2t"] * 0.5 * k["E1_pa"] and (k["D1t"], k["D2t"]) == (0.0883, 0.3251), (cid, "E2t is not 6.5256 G, or D1t / D2t are not the baseline's")
        assert math.isclose(k["E1_pa"], 2.0 * g0 * s_r, rel_tol=1e-12) and math.isclose(k["E1_pa"], t36["skeleton_law_coeffs"]["E1_pa"] * g0 / 36500.0, rel_tol=1e-12) and math.isclose(k["E2_pa"], t36["skeleton_law_coeffs"]["E2_pa"] * g0 / 36500.0, rel_tol=1e-12), (cid, "E1 / E2 are not 2 G0 x the stress ratio / the 36.5 kPa child's times G0 / 36500")
        assert (k["D1"], k["D2"], k["kappa"]) == (base["skeleton_law_coeffs"]["D1"], base["skeleton_law_coeffs"]["D2"], base["skeleton_law_coeffs"]["kappa"]), (cid, "the compression side moved")
        assert B105_LAW_G[cid] in c["expectation"] and B105_LAW_G[cid] in c["_what_a_failing_run_looks_like"], (cid, "G2's G of the child is not in its feeds line and its failing text")
        for key in ("U", "p"):
            assert B105_SEED_SHA[key] in c["_every_number_and_its_source"]["seed"] and B105_SEED_SHA[key] in c["_what_a_failing_run_looks_like"] and B105_SEED_SHA[key] in c["expectation"], (cid, "the seed hash", key)
        return sorted(diff - B105_TEXT_KEYS)
    for cid, g0 in B105_G0.items():
        print(f"   b105 card: {cid} equals the BATCH 104 baseline's archived card but for the text keys and {card_ok(cid, kids[cid], g0)}; G0 {g0:g}, E2t = 6.5256 G, D1t 0.0883, D2t 0.3251, E1 = 2 G0 x {s_r}; the seed hashes and G2's G are in its record")
    plants = (("DC: the step cap 0.0011/117 (the looser one)", "W86_CA_DC", lambda c: c.__setitem__("max_delta_t_s", 0.0011 / 117)),
              ("DC: end_time_s 0.008", "W86_CA_DC", lambda c: c.__setitem__("end_time_s", 0.008)),
              ("DC: price_basis steps_upper 900 (the looser cap's)", "W86_CA_DC", lambda c: c["price_basis"].__setitem__("steps_upper", 900)),
              ("M22: the tension keys dropped (a five-key law)", "W86_M22", lambda c: c["skeleton_law_coeffs"].pop("E2t_pa") and None),
              ("M22: E2t_pa 1 % off 6.5256 G", "W86_M22", lambda c: c["skeleton_law_coeffs"].__setitem__("E2t_pa", c["skeleton_law_coeffs"]["E2t_pa"] * 1.01)),
              ("M22: a seed hash altered in the record", "W86_M22", lambda c: c["_every_number_and_its_source"].__setitem__("seed", c["_every_number_and_its_source"]["seed"].replace(B105_SEED_SHA["U"], "0" + B105_SEED_SHA["U"][1:]))),
              ("BM: a key outside the declared difference (platelet_bind_rate x1.1)", "W86_BM", lambda c: c.__setitem__("platelet_bind_rate", 1.1 * c["platelet_bind_rate"])),
              ("BM: G0_phys_pa 3061 (a digit off the rule's row)", "W86_BM", lambda c: c.__setitem__("G0_phys_pa", 3061.0)),
              ("BM: G0 21840 on BM's coefficients", "W86_BM", lambda c: c.__setitem__("G0_phys_pa", 21840.0)),
              ("BM: the feeds line without BM's G", "W86_BM", lambda c: c.__setitem__("expectation", c["expectation"].replace(B105_LAW_G["W86_BM"], "2.6"))))
    for label, cid, mut in plants:
        bad = json.loads(json.dumps(kids[cid]))
        mut(bad)
        try:
            card_ok(cid, bad, B105_G0[cid])
        except (AssertionError, KeyError) as error:
            print(f"   b105 card: the plant {label!r} is refused: {str(error)[:90]}")
            continue
        raise AssertionError(f"b105: the plant {label!r} was not refused (the card row cannot fail)")
    # the rule: the rows, from the child's own onset, width and tear stretch; an unfitted row refused; the sensitivity values are no row
    for cid, target in (("W86_CA_DC", 2303.6e3), ("W86_BM", 560.0e3)):
        c = kids[cid]
        got = y_mm_units.modulus_from_75pct(target, c["network_damage_onset_stretch"], c.get("network_damage_stretch_scale", 1.0), c["network_critical_stretch"])
        assert got == B105_G0[cid] == c["G0_phys_pa"], (cid, got)
        print(f"   b105 rule: {cid}'s G0 {got:g} Pa = y_mm_units.modulus_from_75pct({target:g}, onset {c['network_damage_onset_stretch']}, width {c.get('network_damage_stretch_scale', 1.0)}, tear {c['network_critical_stretch']})")
    assert y_mm_units.modulus_from_75pct(1849.2e3, 1.30, 1.0, 1.55) == 11310.0
    rows = {y_mm_units.modulus_from_75pct(k[0] * 1e3, k[1], k[2], v[3]) for k, v in y_mm_units.MODULUS_FIT.items()}
    assert rows == {11310.0, 13070.0, 3060.0} and kids["W86_M22"]["G0_phys_pa"] not in rows and 36500.0 not in rows and "SENSITIVITY" in kids["W86_M22"]["_every_number_and_its_source"]["G0_phys_pa"], rows
    for label, args in (("a target in no row (2000 kPa at 1.50)", (2.0e6, 1.50, 1.0, 1.80)), ("W86_M22's 21840 Pa as if it were a target", (21840.0, 1.50, 1.0, 1.80)), ("the 29.3 target at the 36.5 onset", (1849.2e3, 1.50, 1.0, 1.80)),
                        ("half the onset width", (2303.6e3, 1.50, 0.5, 1.80)), ("a tear stretch below the row's minimum", (560.0e3, 1.50, 1.0, 1.50))):
        try:
            y_mm_units.modulus_from_75pct(*args)
        except ValueError as error:
            assert "y_mm_units modulus rule:" in str(error), error
            print(f"   b105 rule: refused {label}: {str(error)[:110]}")
            continue
        raise AssertionError(f"b105: the rule accepted {label}")
    print(f"   b105 rule: W86_M22's 21840 Pa and W86_TK44's 36500 Pa are labelled sensitivity values; the rows give {sorted(rows)}")
    # the pipeline's own record of the seed, when a returned BATCH 104 run is on disk (it is not in a release package)
    mm = CASE.parents[1] / "preflight" / "20261202-044825-am2020-main-case" / "case-after-run-AM2020_planar_mural_detachment" / "runs" / base_id / "log.mmStart"
    if mm.is_file():
        rec = json.loads(mm.read_text())
        assert {k: v["sha256"] for k, v in rec["fields"].items()} == B105_SEED_SHA and rec["nCells"] == 140250 and rec["Vs"]["clot_cells_c_lt_0"] == 16920, rec["fields"]
        print("   b105 seed: the returned BATCH 104 baseline's log.mmStart carries U / p sha256 equal to the recorded ones, 140250 cells, 16920 clot cells")
    else:
        print("   b105 seed: the returned BATCH 104 run is not on this disk; the recorded hashes are the literals above (read by b105_read.py G4 at the return)")
    # the price of each child against its cap (probes/cb02_price.py): the generator's own y_wide_price on the real controls entry
    ctl = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    for cid, lim in (("W86_CA_DC", 1.1), ("W86_M22", 4.4528), ("W86_BM", 4.4528)):
        pr = gen.y_wide_price(kids[cid], ctl["series"]["y_mca"], 140250)
        assert pr["gib"] < lim + 1e-4 and pr["gib"] < pr["child_cap_gib"] <= 4.5 and pr["gib_measured"] < pr["gib"], (cid, pr["gib"])
        print(f"   b105 price: {cid} prices {pr['gib']:.4f} GiB upper, {pr['gib_measured']:.4f} measured, {pr['steps']} steps, {pr['n_full_writes']} full + {pr['n_movie_writes']} movie writes, {pr['clock_stop_sets']} clock-stop sets, under the child cap {pr['child_cap_gib']} GiB")
    D, M, B = "W86_CA_DC", "W86_M22", "W86_BM"
    cc_m, cc_b = kids[M]["skeleton_law_coeffs"], kids[B]["skeleton_law_coeffs"]
    cases = (
        ("R1 W86_CA_DC with max_delta_t_s 9.4e-6 (the cap that does not divide the write intervals)", D, _s34tt_edit(D, max_delta_t_s=9.4e-6), "not an integer multiple of dtMax"),
        ("R2 W86_CA_DC with end_time_s 0.008 (past the last movie mark by 3e-4, over a tenth of an interval)", D, _s34tt_edit(D, end_time_s=0.008), "s past the last movie mark 0.0077; it must be in (max_delta_t_s/2, 0.1 x the movie interval]"),
        ("R3 W86_CA_DC with a cap above the series' 5e-05", D, _s34tt_edit(D, max_delta_t_s=6e-5), "must be a positive number not above the series'"),
        ("R4 W86_M22 with W86_BM's coefficients (3.06 kPa on 21.84 kPa)", M, _s34tt_edit(M, skeleton_law_coeffs=dict(cc_b)), "skeleton_law_coeffs.E1_pa (the child's own G0_phys_pa) is "),
        ("R5 W86_BM with W86_M22's absolute E2t_pa (the 21.84 kPa tension slope on 3.06 kPa)", B, _s34tt_edit(B, skeleton_law_coeffs=dict(cc_b, E2t_pa=cc_m["E2t_pa"])), "skeleton_law_coeffs.E2t_pa (S42: 6.5256 x G0_sim; the child's own G0_phys_pa)"),
        ("R6 W86_BM with only E2t_pa (a partial tension set)", B, _s34tt_edit(B, skeleton_law_coeffs={k: v for k, v in cc_b.items() if k not in ("D1t", "D2t")}), "or those and all three of E2t_pa, D1t, D2t (S42 section 9 item 1)"),
        ("R7 W86_BM with G0_phys_pa 21840 (the modulus moved, the coefficients at 3.06 kPa)", B, _s34tt_edit(B, G0_phys_pa=21840.0), "skeleton_law_coeffs.E1_pa (the child's own G0_phys_pa) is "),
    )
    for label, cid, fn, why in cases:
        rc, _built, last = _s33_generate([cid], mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:500], why)
        print(f"   b105 refusals: refused {label}: ...{last[-110:]}")
    for cid in (D, M, B):
        rc, built, last = _s33_generate([cid])
        assert rc == 0 and built == [cid], (cid, rc, last[:300])
    print("   b105 refusals: the unmutated W86_CA_DC, W86_M22 and W86_BM each generate alone (each refusal above is its mutation's)")
    rc, _built, last = _s33_generate([M, B])
    assert rc != 0 and "GiB batch cap" in last, (rc, last[:400])
    print(f"   b105 refusals: W86_M22 and W86_BM in ONE launch set are refused by the generator's cap (separate sessions are the design): ...{last[-130:]}")



# ---- BATCH 105 launch 5, W86_BM21: W86_BM's twin at tear stretch 2.10 (design sec. 10, rev. 3) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s34tt_checks('bm21')"   (about 2 min: three generations)
BM21_TEAR = 2.1
BM21_G2 = {"sc": "4.5291658708378", "wT": "1.7419357267993", "spot07": "0.49928306660775", "spot10": "0.60306942912771", "spot13": "0.60306942912771", "spotEdge": "0.49928306660775"}      # 14 digits of the kernel's and the port's numbers (probes/ce07_g2_bm21.out.txt)


def _b105_g2_port(coeffs: dict, lc: float) -> dict:
    """WAY 2 of G2 for a tension-side law at tear stretch lc: a Python port of skeletonLawKernel.H makeLaw / tauHat / energy1 (l >= 1) / tensileCriticalStress / tensileThresholdEnergy / tensileState / tensileDriverRatio and of the uniaxial bisection;
    the numbers the log echoes (PHASE_CLOT_S44: sc, wT, the four spots, Luniaxial). WAY 1 (written into the expectation) is ce06_g2_kernel.cpp compiled against the solver's own header (probes/ce07_g2_bm21.py); the two agree to 1.3e-15."""
    E1, E2, D1, D2, kap, E2t, D1t, D2t = (coeffs[k] for k in ("E1_pa", "E2_pa", "D1", "D2", "kappa", "E2t_pa", "D1t", "D2t"))
    e1 = 2.0; e2 = 2.0 * E2 / E1; e2t = 2.0 * E2t / E1
    pq = (e2 - e1) / (2.0 * (D2 - D1)); qq = e1 - 2.0 * D1 * pq; rq = e1 * D1 - qq * D1 - pq * D1 * D1; gD2 = pq * D2 * D2 + qq * D2 + rq
    pt = (e2t - e1) / (2.0 * (D2t - D1t)); qt = e1 - 2.0 * D1t * pt; rt = e1 * D1t - qt * D1t - pt * D1t * D1t; gD2t = pt * D2t * D2t + qt * D2t + rt
    hi = [1.0 - D2, 1.0 - D1, 1.0 + D1t, 1.0 + D2t]
    A = [-e2 * (1.0 - D2) - gD2, -(pq + qq + rq), -e1, pt - qt + rt, gD2t - e2t * (1.0 + D2t)]; B = [e2, 2.0 * pq + qq, e1, qt - 2.0 * pt, e2t]; C = [0.0, -pq, 0.0, pt, 0.0]

    def tau(l):
        k = next((i for i in range(4) if l < hi[i]), 4)
        return A[k] + B[k] * l + C[k] * l * l

    def w(l):
        acc, x0 = 0.0, 1.0
        for k in range(5):
            lo_k = -math.inf if k == 0 else hi[k - 1]; hi_k = math.inf if k == 4 else hi[k]
            if not (hi_k > x0) or not (lo_k < l):
                continue
            x1 = min(hi_k, l); acc += A[k] * math.log(x1 / x0) + B[k] * (x1 - x0) + C[k] * (x1 * x1 - x0 * x0) / 2.0; x0 = x1
            if not x0 < l:
                break
        return acc
    f = lambda x: (2.0 / 3.0) * (tau(x) - tau(1.0 / math.sqrt(x)))
    sc, chi, phi0 = f(lc), 0.00022222, 0.45
    ev = sorted([1.9 * 1.9, 1.05 * 1.05, 1.0 / (1.995 * 1.995)]); s3 = (ev[0] * ev[1] * ev[2]) ** (-1.0 / 3.0)
    t = [tau(math.sqrt(v * s3)) for v in ev]; mean = sum(t) / 3.0
    out = {"sc": sc, "wT": w(lc)}
    for key, Ja, ref in (("spot07", 0.7, phi0), ("spot10", 1.0, phi0), ("spot13", 1.3, phi0), ("spotEdge", 0.7, chi * phi0)):
        a = phi0 / Ja; pnU = kap * (1.0 - phi0) * (a - phi0) / (a * (1.0 - a)); X = Ja * min(ref / (chi * phi0), 1.0) * pnU
        out[key] = (max(ti - mean for ti in t) - max(X, 0.0)) ** 2 / sc ** 2 if max(ti - mean for ti in t) - max(X, 0.0) > 0 else 0.0
    lo, hi_ = 1.0, 4.0
    for _ in range(200):
        mid = 0.5 * (lo + hi_); lo, hi_ = (mid, hi_) if f(mid) < sc else (lo, mid)
    out["Luniaxial"] = hi_
    return out


def _b105_bm21_section() -> None:
    """BATCH 105 launch 5 (design sec. 10): W86_BM21 is W86_BM's card in the tear stretch, the text keys and nothing else (key by key); its modulus is the rule's row of W86_BM (tear 2.10 passes the row's check); G2's numbers at 2.10 written
    in its expectation and failing text are the port's (way 2) to 14 digits, with W86_BM's law at 1.80 as the control reproducing BATCH 104's echoes and each plant (a digit, the 1.80 numbers) refused; the seed hashes and W86_BM's G are in its
    record; its price equals W86_BM's; the child generates alone, its dictionaries equal W86_BM's in networkCriticalStretch only, and it and W86_BM in ONE launch set are refused by the cap (separate sessions)."""
    sys.path.insert(0, str(YMM_SCRIPTS / "y_gate"))
    import y_mm_units
    gen = _b105cx_load("create_cases_bm21", CASE / "scripts" / "create_cases.py")
    kids = {c["child_id"]: c for c in controls_children()}
    B, T = kids["W86_BM"], kids["W86_BM21"]
    def card(t: dict) -> set:
        diff = {k for k in set(B) | set(t) if B.get(k) != t.get(k)}
        assert diff == B105_TEXT_KEYS | {"network_critical_stretch"} and B["network_critical_stretch"] == 1.8 and t["network_critical_stretch"] == BM21_TEAR, (sorted(diff), B["network_critical_stretch"], t["network_critical_stretch"])
        assert t["G0_phys_pa"] == B["G0_phys_pa"] == 3060.0 and t["skeleton_law_coeffs"] == B["skeleton_law_coeffs"] and t["price_basis"] == B["price_basis"] and t["wall_budget_h"] == B["wall_budget_h"] == 9.72, "the twin's modulus, law or price basis is not W86_BM's"
        return diff
    diff = card(T)
    for label, mut in (("a key outside the declared difference (platelet_bind_rate x1.1)", lambda t: t.__setitem__("platelet_bind_rate", 1.1 * t["platelet_bind_rate"])), ("the tear stretch 2.2", lambda t: t.__setitem__("network_critical_stretch", 2.2)),
                       ("the tear stretch left at W86_BM's 1.80", lambda t: t.__setitem__("network_critical_stretch", 1.8)), ("G0_phys_pa 3061", lambda t: t.__setitem__("G0_phys_pa", 3061.0)), ("the onset moved to 1.55", lambda t: t.__setitem__("network_damage_onset_stretch", 1.55))):
        bad = json.loads(json.dumps(T))
        mut(bad)
        try:
            card(bad)
        except AssertionError as error:
            print(f"   bm21 card: the plant {label!r} is refused: {str(error)[:80]}")
            continue
        raise AssertionError(f"bm21: the plant {label!r} was not refused (the card row cannot fail)")
    print(f"   bm21 card: W86_BM21 equals W86_BM key by key but for {sorted(diff - B105_TEXT_KEYS)} (1.8 -> {T['network_critical_stretch']}) and the text keys {sorted(B105_TEXT_KEYS)}; G0 3060, the coefficients and the price basis are W86_BM's")
    got = y_mm_units.modulus_from_75pct(560.0e3, T["network_damage_onset_stretch"], T.get("network_damage_stretch_scale", 1.0), T["network_critical_stretch"])
    assert got == T["G0_phys_pa"] == 3060.0, got
    print(f"   bm21 rule: y_mm_units.modulus_from_75pct(560000, onset {T['network_damage_onset_stretch']}, width {T.get('network_damage_stretch_scale', 1.0)}, tear {T['network_critical_stretch']}) = {got:g} Pa: W86_BM's row (560.0 kPa, 1.50); the tear stretch is checked, not fitted")
    # the numbers: the port at 2.10, at 1.80 (control), and the text of the card
    port = {lc: _b105_g2_port(T["skeleton_law_coeffs"], lc) for lc in (1.8, BM21_TEAR)}
    for key, txt in {"sc": "3.1798767299439", "wT": "0.93438034932666", "spot07": "1.0128910180117", "spot10": "1.2234414680857", "spot13": "1.2234414680857", "spotEdge": "1.0128910180117"}.items():
        assert abs(port[1.8][key] - float(txt)) <= 1e-12 * abs(float(txt)) + 1e-13, (key, port[1.8][key], txt)      # the control: BATCH 104's echoes
    assert abs(port[1.8]["Luniaxial"] - 1.8) < 1e-12 and abs(port[BM21_TEAR]["Luniaxial"] - BM21_TEAR) < 1e-12, (port[1.8]["Luniaxial"], port[BM21_TEAR]["Luniaxial"])
    for key, txt in BM21_G2.items():
        assert abs(port[BM21_TEAR][key] - float(txt)) <= 0.5001 * 10.0 ** -len(txt.split(".")[1]), (key, port[BM21_TEAR][key], txt)      # the text is the port's number rounded to its last digit
    assert "Luniaxial 2.1 (to 1e-12)" in T["expectation"] and "Luniaxial 2.1 (to 1e-12)" in T["_what_a_failing_run_looks_like"] and "networkCriticalStretch 2.1" in T["expectation"] and "criticalStretch=2.1" in T["expectation"], "G2's tear-stretch echoes"
    feeds = T["expectation"].split("\n")[1]      # the design's 'All three' paragraph (verbatim, below it) still names BATCH 104's echoes; the twin's own numbers are in the feeds line and the failing text's G2 bullet
    g2b = next(l for l in T["_what_a_failing_run_looks_like"].split("\n") if l.startswith("- G2:"))
    assert all(txt not in feeds + g2b for txt in ("sc 3.1798767299439,", "spot07 1.0128910180117", "spot10 1.2234414680857")) and all(f"{k} {v}" in feeds and f"{k} {v}" in g2b for k, v in BM21_G2.items()), "G2's line of the twin: W86_BM's 1.80 numbers present, or its own absent"
    print(f"   bm21 G2: the card's numbers at 2.10 equal the port's to 14 digits: " + ", ".join(f"{k} {port[BM21_TEAR][k]:.14g}" for k in BM21_G2) + f", Luniaxial {port[BM21_TEAR]['Luniaxial']:.12g}; the control at 1.80 reproduces BATCH 104's echoes (sc {port[1.8]['sc']:.14g}, wT {port[1.8]['wT']:.14g})")
    for label, mut in (("a digit off sc", lambda t: t.replace("sc 4.5291658708378", "sc 4.5291658708379")), ("W86_BM's 1.80 sc", lambda t: t.replace("sc 4.5291658708378", "sc 3.1798767299439")),
                       ("the wT of 1.80", lambda t: t.replace("wT 1.7419357267993", "wT 0.93438034932666")), ("spot10 off by 1e-9", lambda t: t.replace("spot10 0.60306942912771", "spot10 0.60306943012771"))):
        bad = mut(T["expectation"])
        assert bad != T["expectation"], label
        try:
            for key, txt in BM21_G2.items():
                m = re.search(rf"{key} ([0-9.]+)", bad)
                assert m and abs(port[BM21_TEAR][key] - float(m.group(1))) <= 0.5001 * 10.0 ** -len(m.group(1).split(".")[1]), (key, m and m.group(1))
        except AssertionError as error:
            print(f"   bm21 G2: the plant {label!r} is refused: {str(error)[:70]}")
            continue
        raise AssertionError(f"bm21: the plant {label!r} was not refused (the G2 row cannot fail)")
    for key in ("U", "p"):
        assert B105_SEED_SHA[key] in T["_every_number_and_its_source"]["seed"] and B105_SEED_SHA[key] in T["_what_a_failing_run_looks_like"] and B105_SEED_SHA[key] in T["expectation"], ("the seed hash", key)
    assert B105_LAW_G["W86_BM"] in T["expectation"] and B105_LAW_G["W86_BM"] in T["_what_a_failing_run_looks_like"], "W86_BM's G (the twin's) is not in its record"
    ctl = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    pr, pb = (gen.y_wide_price(kids[c], ctl["series"]["y_mca"], 140250) for c in ("W86_BM21", "W86_BM"))
    assert pr == pb and pr["gib"] < 4.4528 + 1e-4 and pr["gib"] < pr["child_cap_gib"] <= 4.5, (pr["gib"], pb["gib"])
    print(f"   bm21 price: W86_BM21 prices {pr['gib']:.4f} GiB upper, {pr['gib_measured']:.4f} measured, {pr['steps']} steps (= W86_BM's, the same write plan), under the child cap {pr['child_cap_gib']} GiB")
    # the dictionaries: generated alone, the twin's differ from W86_BM's in networkCriticalStretch only
    out = {}

    def keep(cid):
        def inspect(root: Path) -> None:
            out[cid] = {f.relative_to(root / "runs" / cid).as_posix(): f.read_bytes() for f in (root / "runs" / cid).rglob("*") if f.is_file() and not f.name.startswith("log.") and f.name != "child.json"}
        return inspect
    for cid in ("W86_BM", "W86_BM21"):
        rc, built, last = _s33_generate([cid], inspect=keep(cid))
        assert rc == 0 and built == [cid], (cid, rc, last[:300])
    assert sorted(out["W86_BM"]) == sorted(out["W86_BM21"]), "the twin writes other files"
    changed = sorted(f for f in out["W86_BM"] if out["W86_BM"][f] != out["W86_BM21"][f])
    assert changed == ["constant/phaseClotProperties"], changed
    a, b = (out[c]["constant/phaseClotProperties"].decode().splitlines() for c in ("W86_BM", "W86_BM21"))
    dl = [(x, y) for x, y in zip(a, b) if x != y]
    assert len(a) == len(b) and all("networkCriticalStretch" in x and "networkCriticalStretch" in y for x, y in dl) and {y.strip().rstrip(";").split()[-1].rstrip(",") for _x, y in dl} == {"2.1"} and len(dl) == 1, dl
    print(f"   bm21 dictionaries: W86_BM21 generates alone; against W86_BM {len(out['W86_BM'])} files are equal but constant/phaseClotProperties, whose {len(dl)} line differs, networkCriticalStretch (1.8 -> 2.1)")
    rc, _b, last = _s33_generate(["W86_BM", "W86_BM21"])
    assert rc != 0 and "GiB batch cap" in last, (rc, last[:300])
    print(f"   bm21 refusals: W86_BM and W86_BM21 in ONE launch set are refused by the generator's cap (separate sessions are the design): ...{last[-110:]}")
    for label, fn, why in (("the twin's tear stretch back at 1.80 beside the 2.10 text", _s34tt_edit("W86_BM21", network_critical_stretch=1.8), None), ("the tear stretch at or below the onset (1.5)", _s34tt_edit("W86_BM21", network_critical_stretch=1.5), "must exceed network_damage_onset_stretch")):
        rc, _b, last = _s33_generate(["W86_BM21"], mutate_controls=fn)
        if why is None:      # 1.80 generates (it is W86_BM's value): the row that refuses it is the card's key-by-key equality of 2.1 and the G2 text, above; shown here so the reader sees the generator is no judge of it
            assert rc == 0, (label, rc, last[:300])
            print(f"   bm21 refusals: {label}: GENERATES (the generator cannot tell; the card row above and the G2 echoes at run time are the guards)")
            continue
        assert rc != 0 and why in last, (label, rc, last[:400])
        print(f"   bm21 refusals: refused {label}: ...{last[-110:]}")


# ---- BATCH 105 launch 3, W86_CAX: the continuation of W86_CA's clock-stop write (design sec. 4 items 1, 2, 4, 6, 7) ----
# Run alone: python3 -B -c "import dry_run; dry_run.s34tt_checks('cax')"   (about 6 min: one generation per refusal; the real-tarball row reads the 718 MB tarball of run 20261202-044825 when it is on this disk)
CAX_SOURCE_RUN = "20261202-044825"
CAX_STOP, CAX_INDEX = "0.04350573652", 1952
CAX_DECLARED = {"child_id", "role", "expectation", "_what_a_failing_run_looks_like", "_every_number_and_its_source", "restart_kind", "restart_source_child", "restart_source_clock_stop", "price_basis"}


def _b105cx_load(name: str, path: Path):
    import importlib.util
    sp = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(sp)
    sys.modules[name] = mod
    sp.loader.exec_module(mod)
    return mod


def _b105cx_source(rd, crd, gen_root: Path, X: str, A: str, dest: Path, *, log: str | None = None, full=((CAX_STOP, CAX_INDEX),)) -> Path:
    """The source state W86_CAX restarts, built from the GENERATED W86_CA (its real dictionaries) plus a full write at the stop and a log of the shape of run 20261202-044825's end (check_restart_driver.cs_log)."""
    shutil.copytree(gen_root / "runs" / A, dest, ignore=shutil.ignore_patterns("0", "child.json", "log.*", "postProcessing"))
    for name, idx in full:
        crd.make_full(dest, name, idx)
    (dest / "log.phaseClotAxisymmetricFluid").write_text(crd.cs_log() if log is None else log)
    return dest


def _b105cx_generated(root: Path, X: str, A: str) -> None:
    """Run on the generated tree of W86_CA and W86_CAX: child.json, the dictionaries against W86_CA's, and the driver on the REAL generated dictionaries (accepts the stop write on the log's evidence; refuses it without)."""
    rd = _b105cx_load("restart_driver_b105cx", CASE / "scripts" / "restart_driver.py")
    crd = _b105cx_load("check_restart_driver_b105cx", S262_REPO / "scripts" / "check_restart_driver.py")
    cx, ca = root / "runs" / X, root / "runs" / A
    spec = json.loads((cx / "child.json").read_text())
    assert spec["restart_kind"] == "continuation" and spec["restart_source_clock_stop"] is True and spec["restart_source_child"] == A and spec["movie_extra_fields"] == ["thetaNetRef"], spec.get("restart_kind")
    assert spec["write_plan"]["start_time_s"] == float(CAX_STOP) and spec["write_plan"]["restart_copy_sets"] == 1 and "restart_source_clock_stop" not in json.loads((ca / "child.json").read_text()), spec["write_plan"]
    assert rd.compare_dictionaries(cx, ca, "continuation") == [] and rd.compare_dictionaries(cx, ca) == [], "W86_CAX's regenerated dictionaries are not W86_CA's"
    same = sorted(f.relative_to(ca).as_posix() for f in ca.rglob("*") if f.is_file() and f.name != "child.json" and not f.name.startswith("log.") and (cx / f.relative_to(ca)).read_bytes() == f.read_bytes())
    only = sorted(f.relative_to(ca).as_posix() for f in ca.rglob("*") if f.is_file() and f.name != "child.json" and not f.name.startswith("log.")) 
    assert same == only, sorted(set(only) - set(same))
    with tempfile.TemporaryDirectory(prefix="am2020-b105cx-") as t:
        t = Path(t)
        rec = rd.restart(cx, _b105cx_source(rd, crd, root, X, A, t / "ok"), False)
        assert rec["chosen"] == CAX_STOP and rec["chosen_index"] == CAX_INDEX and rec["clock_stop"]["steps_after_stop"] == 1 and rec["dictionaries_differ_and_were_accepted"] == [], rec
        for label, kw, code, text in (("no stopAtClockTime line", dict(log=crd.cs_log(stop_line=False, steps_after=0)), 4, "no `stopAtClockTime(...): stopping now after writing` line"),
                                      ("a write that is not the log's last step", dict(full=(("0.0242", 957),)), 4, "not the log's last step")):
            try:
                rd.restart(cx, _b105cx_source(rd, crd, root, X, A, t / label.replace(" ", "_"), **kw), False)
            except rd.RestartError as error:
                assert error.code == code and text in str(error), (label, error)
                print(f"   b105 cax driver: {label} on W86_CA's real generated dictionaries: exit {error.code}: {str(error)[:100]}")
            else:
                raise AssertionError(f"b105 cax driver: {label} was ACCEPTED")
    print(f"   b105 cax driver: restart() of the generated W86_CAX from W86_CA's real generated dictionaries and a write {CAX_STOP} (index {CAX_INDEX}) accepted; the dictionaries compare equal with and without the kind")


def _b105cx_section() -> None:
    """BATCH 105 launch 3. (1) W86_CAX is W86_CA's card in every key but the declared ones; (2) it prices from the stop, far below the price from t = 0; (3) it generates beside its source, child.json carries the key and the
    start time, the dictionaries are W86_CA's, and restart_driver accepts it on W86_CA's real generated dictionaries; (4) each generator negative of design sec. 4 item 4 (the key on a cold start, false, an end that is not the source's,
    a movie set that differs, no start time, a start time outside the horizon, a physics key moved, the key dropped (the unchanged rules of every other continuation)) is refused for its own words, and the three guards that stand alone
    generate the child when deleted in a patched copy; (5) the same on the REAL tarball of run 20261202-044825: extract, the stop evidence, the restart accepted with the real dictionaries, when that run is on this disk."""
    gen = _b105cx_load("create_cases_b105cx", CASE / "scripts" / "create_cases.py")
    kids = {c["child_id"]: c for c in controls_children()}
    X = next(cid for cid, c in kids.items() if c.get("restart_source_clock_stop") is True)
    A = kids[X]["restart_source_child"]
    assert [cid for cid, c in kids.items() if "restart_source_clock_stop" in c] == [X] and X == "W86_CAX" and A == "W86_CA" and kids[X]["restart_kind"] == "continuation", (X, A)
    diff = {k for k in set(kids[X]) | set(kids[A]) if kids[X].get(k) != kids[A].get(k)}
    assert diff == CAX_DECLARED, (sorted(diff - CAX_DECLARED), sorted(CAX_DECLARED - diff))
    assert kids[X]["end_time_s"] == kids[A]["end_time_s"] == 0.04845 and kids[X]["movie_extra_fields"] == kids[A]["movie_extra_fields"] == ["thetaNetRef"] and kids[X]["price_basis"]["start_time_s"] == float(CAX_STOP)
    print(f"   b105 cax card: {X} equals {A}'s card but for {sorted(diff - {'role', 'expectation', '_what_a_failing_run_looks_like', '_every_number_and_its_source'})} and the text keys; end 0.04845 and movie_extra_fields equal the source's")
    ctl = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    pr = gen.y_wide_price(kids[X], ctl["series"]["y_mca"], 140250)
    cold = gen.y_wide_price({k: v for k, v in kids[X].items() if k != "restart_source_clock_stop"}, ctl["series"]["y_mca"], 140250)
    assert pr["gib"] < 1.3 and pr["gib"] < 0.5 * cold["gib"] and pr["gib"] < pr["child_cap_gib"] and pr["n_full_writes"] == 2 and pr["n_movie_writes"] == 4 and pr["restart_copy_sets"] == 1 and cold["gib"] > 2.0, (pr, cold["gib"])
    print(f"   b105 cax price: {X} prices {pr['gib']:.4f} GiB upper, {pr['gib_measured']:.4f} measured from its stop write ({pr['n_full_writes']} full + {pr['n_movie_writes']} movie writes after it, {pr['restart_copy_sets']} copied stop write, {pr['clock_stop_sets']} clock-stop set, {pr['steps']} steps); from t = 0 the same child prices {cold['gib']:.3f} GiB (the returned run is about 0.6 GB)")

    def inspected(root: Path) -> None:
        _b105cx_generated(root, X, A)
    rc, built, last = _s33_generate([A, X], inspect=inspected)
    assert rc == 0 and sorted(built) == sorted([A, X]), (rc, built, last[:400])
    edit = _s34tt_edit
    D = role_child("y_mca", mm_role="lt", lacks=("restart_source_child",), index=1)
    assert D not in (A, X), D
    G = role_child("y_mca", mm_role="gate")
    pb = dict(kids[X]["price_basis"])
    neg = (
        # N1: the clot child must equal its gate in every physics key (y_mm_pairs_refusal runs first), so the SAME key and start time go on the gate too; the refusal is the generic one (restart_probe_refusal), and it names the first cold-start child it meets
        ("N1 the key on cold-start children (the gate and its clot child; not a continuation)", [D], lambda c: [edit(i, restart_source_clock_stop=True, price_basis=dict(kids[i]["price_basis"], start_time_s=0.0035))(c) for i in (G, D)] and None, "is read only by a restart_kind continuation child"),
        ("N2 the key on a child whose restart_kind is dropped", [A, X], edit(X, restart_kind=KeyError), "is read only by a restart_kind continuation child"),
        ("N3 the key false", [A, X], edit(X, restart_source_clock_stop=False), "must be true"),
        ("N4 end_time_s 0.04844 (not the source's own horizon)", [A, X], edit(X, end_time_s=0.04844), "must EQUAL its source's"),
        ("N5 movie_extra_fields [Dg] (the source's set is [thetaNetRef])", [A, X], edit(X, movie_extra_fields=["Dg"]), "differs from its source W86_CA's"),
        ("N6 movie_extra_fields dropped (a source that wrote a field, a child that does not)", [A, X], edit(X, movie_extra_fields=KeyError), "differs from its source W86_CA's"),
        ("N7 price_basis without start_time_s", [A, X], edit(X, price_basis={k: v for k, v in pb.items() if k != "start_time_s"}), "price_basis must hold exactly"),
        ("N8 price_basis.start_time_s past the source's end", [A, X], edit(X, price_basis=dict(pb, start_time_s=0.05)), "must be a number inside (0, the source's end"),
        ("N9 a physics key moved (platelet_bind_rate x1.1): every other key stays equal", [A, X], edit(X, platelet_bind_rate=1.1 * kids[X]["platelet_bind_rate"]), "differs from its source W86_CA in ['platelet_bind_rate']"),
        # N10: the price basis goes back to the source's as well (without start_time_s it would be refused first, by price_basis must hold exactly), so only the movie rule is left to refuse the plain continuation
        ("N10 the key dropped and the price basis back to the source's (a plain continuation names no movie fields)", [A, X], edit(X, restart_source_clock_stop=KeyError, price_basis=dict(kids[A]["price_basis"])), "a restart's movie set is its source's"),
        ("N11 the key dropped and the fields dropped: its end must still be LATER than its source's", [A, X], edit(X, restart_source_clock_stop=KeyError, movie_extra_fields=KeyError, price_basis=dict(kids[A]["price_basis"])), "must be later than its source's"),
    )
    for label, filt, fn, why in neg:
        rc, _b, last = _s33_generate(filt, mutate_controls=fn)
        assert rc != 0 and why in last, (label, rc, last[:600], why)
        print(f"   b105 cax refusals: refused {label}: ...{last[-120:]}")
    # the guards that stand alone: deleted in a patched copy, the negative's controls then generate (the negative can fail)
    patched = (
        ("N4's end guard", "        if not _is_number(et) or et != se:\n", "        if False:\n", [A, X], edit(X, end_time_s=0.04844)),
        ("N3's true guard", "        if clock is not True:\n", "        if False:\n", [A, X], edit(X, restart_source_clock_stop=False)),
        ("N8's start-time guard", "        if not _is_number(t0) or not 0.0 < t0 < se:\n", "        if False:\n", [A, X], edit(X, price_basis=dict(pb, start_time_s=0.05))),
    )
    for label, old, new, filt, fn in patched:
        rc, built, last = _s33_generate(filt, mutate_controls=fn, patch_generator=(old, new))
        assert rc == 0 and sorted(built) == sorted(filt), (label, rc, last[:400])
        print(f"   b105 cax refusals: with {label} deleted in a copy of the generator the negative's child GENERATES (the refusal is what stops it)")
    # the real tarball of the source run, when it is on this disk
    tar = S262_REPO / "preflight" / f"{CAX_SOURCE_RUN}-am2020-main-case" / "case-after-run-AM2020_planar_mural_detachment.tar.gz"
    if not tar.is_file():
        print(f"   b105 cax real: SKIPPED (the returned run {CAX_SOURCE_RUN} is not on this disk); the same rule is run on its log and dictionaries by check_restart_driver and above")
        return
    rd = _b105cx_load("restart_driver_b105cxr", CASE / "scripts" / "restart_driver.py")

    def real(root: Path) -> None:
        with tempfile.TemporaryDirectory(prefix="am2020-b105cx-real-") as t:
            dest = Path(t) / "dest"
            ex = rd.extract_from_tarball(tar, [X], dest, CASE / "constant" / "mainCaseControls.json")
            assert ex["restart_sources"] == {X: A} and ex["state_release"] == {X: True} and CAX_STOP in ex["children"][X], ex
            assert ex["clock_stop"][X]["stop_line"] is True and ex["clock_stop"][X]["steps_after_stop"] == 1 and ex["clock_stop"][X]["last_time"] == float(CAX_STOP), ex["clock_stop"]
            rec = rd.restart(root / "runs" / X, dest / X, False)
            assert rec["chosen"] == CAX_STOP and rec["chosen_index"] == CAX_INDEX and rec["dictionaries_differ_and_were_accepted"] == [], rec
            ut = rd._read_uniform_time(dest / X / CAX_STOP / "uniform" / "time")
            assert float(ut["deltaT"]) == 3.4563879715847519e-06 and int(ut["index"]) == CAX_INDEX, ut
            print(f"   b105 cax real: extract_from_tarball staged {A}'s real state under {X} ({ex['members_extracted']} members, writes {ex['children'][X]}); the stop evidence on the real log: {ex['clock_stop'][X]}; restart() of the regenerated {X} accepted from {rec['chosen']} "
                  f"(uniform/time index {ut['index']}, deltaT {ut['deltaT']}) and the REAL returned dictionaries equal the regenerated ones")
    rc, built, last = _s33_generate([A, X], inspect=real)
    assert rc == 0, (rc, last[:400])


def _halftol_refusals_section() -> None:
    """RESTORED for BATCH 105 (OI-147; the section of BATCH 100's W86_H / W86_HC, aimed at W86_CAX, the continuation that is active again). The rules of create_cases' continuation kind that W86_CAX reaches but the clock-stop negatives of `cax`
    (N1-N11) do not: the continuation passes the restart refusals on the REAL controls, and each planted defect is refused for its own words (the tolerance or a physics key off its source's, a library outside GATE_LIBRARIES or on a source that
    names one, a source that is itself a restart, a source whose end is not on a write, a probe key). The pairs rule's be_accuracy_epsilon exemption (W86_H was a clot child under the pairs rule) is NOT restored: a continuation is outside that
    rule (y_mm_pairs_refusal drops every child with restart_source_child) and no active continuation carries a tolerance of its own; the fixed_dt and adaptive_dt plants stay retired with their children (no active child reaches them)."""
    import copy
    cc = _b105cx_load("cc_halftol", CASE / "scripts" / "create_cases.py")
    controls = json.loads((CASE / "constant" / "mainCaseControls.json").read_text())
    by = {c["child_id"]: c for c in controls["children"]}
    ser = controls["series"]["y_mca"]
    X = next(cid for cid, c in by.items() if c.get("restart_source_clock_stop") is True)
    A = by[X]["restart_source_child"]
    assert X == "W86_CAX" and A == "W86_CA" and "solver_library" not in by[X] and "solver_library" not in by[A], (X, A)

    def run(cid, mutate=None):
        b = copy.deepcopy(by)
        if mutate:
            mutate(b)
        cc.rt1_refusal(b[cid], ser, b)
        cc.restart_probe_refusal(b[cid], ser, b)
    run(X)
    plants = [(lambda b: b[X].update(tau_v_s=0.003), "differs from its source"),
              (lambda b: b[A].update(be_accuracy_epsilon=0.02), "differs from its source"),      # the step tolerance is the source's: a continuation carries it
              (lambda b: b[X].update(solver_library="s36"), "a continuation may name solver_library only in"),
              (lambda b: (b[A].update(solver_library="s37"), b[X].update(solver_library="s37")), "a continuation may name solver_library only in"),
              (lambda b: b[A].update(solver_library="s37"), "differs from its source"),
              (lambda b: b[A].update(write_interval_s=0.0100), "whole number of its write_interval_s"),
              (lambda b: b[A].update(restart_kind="fixed_dt"), "is itself a restart"),
              (lambda b: b[X].update(restart_probe_steps=60, restart_source_index=10, stop_after_step=70), "would make it a probe"),
              (lambda b: b[X].update(restart_source_index=1952), "would make it a probe")]
    for mut, words in plants:
        try:
            run(X, mut)
        except ValueError as error:
            assert words in str(error), (words, str(error)[:300])
        else:
            raise AssertionError(f"{X}: a planted defect was accepted (expected {words!r})")
    cc.y_wide_child_refusal(copy.deepcopy(by[X]), ser)
    libs = [(f"{X} without restart_kind continuation, naming s37", X, lambda c: c.update(solver_library="s37") or c.pop("restart_kind")), (f"{X} naming s36 (a step-count child's library, not a continuation's)", X, lambda c: c.update(solver_library="s36")),
            (f"{A} (a production child) naming s37", A, lambda c: c.update(solver_library="s37"))]
    for label, cid, mut in libs:
        c = copy.deepcopy(by[cid])
        mut(c)
        try:
            cc.y_wide_child_refusal(c, ser)
        except ValueError as error:
            assert "solver_library is not a wide-series key" in str(error), (label, str(error)[:300])
        else:
            raise AssertionError(f"{label}: accepted by y_wide_child_refusal")
    print(f"   halftol refusals (restored for {X}): the continuation passes on the real controls; {len(plants)} plants refused for their own words; the library rule of the entry check refuses {len(libs)} plants")


def s34tt_checks(only: str | None = None) -> None:
    sections = (("expect", _s34tt_expect_section), ("refusals", _s34tt_refusals_section), ("patched", _s34tt_patched_section), ("units", _s34tt_units_section), ("s42", _s42_tension_section), ("b105", _b105_section), ("cax", _b105cx_section), ("halftol", _halftol_refusals_section), ("bm21", _b105_bm21_section))
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no S34 flat-fork section named {only!r}"


YMM_SCRIPTS = Path(__file__).resolve().parent
YMCA_FOOTER = "\n// ************************************************************************* //\n"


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


def _ymca_seed_section(kids: list | None = None) -> None:
    """y_mca's seed replay on the clot child that starts from its gate (chosen by role), which also refuses a gate that exited 136 (OI-108)."""
    kids = kids or ymca_children()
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
            gate_case = _ymca_generated(kids[1], tmp / "gen_gate")
            n_gate = int(json.loads((gate_case / "constant" / "yGate.json").read_text())["mesh"]["counts"]["nCells"])
            assert n == n_gate, ("the clot child and its gate are on one mesh", n, n_gate)
            n_want, n_small = n, n - 1000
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
            assert r.returncode == 0, f"y_mm_start.py on {kids[2]} exit {r.returncode}: {(r.stdout + r.stderr)[-400:]}"
            out = json.loads((case / "postProcessing" / "mmStart.json").read_text())
            assert out["seed_child"] == kids[1] and out["source_time"] == "0.0174" and out["nCells"] == n and out["Vs"]["clot_cells_c_lt_0"] == solid, out
            assert f"List<vector>\n{n_want}\n(\n(0.25 0.0125 0)\n" in (case / "0" / "U").read_text(), "0/U does not hold the gate's statement"
            os.environ.pop("AM2020_SEED_FROM", None)
            # negatives, each on its own
            for label, call, frag in (
                    (f"no seed for {kids[2]} alone", lambda: runner.stage_seed("", False, [kids[2]], controls, starter, tmp / "n1"), f"seeded from ['{kids[1]}']"),
                    ("a launch-1 tarball of the retired y_mm series' gate (not this series' gate)", lambda: runner.stage_seed(str(gate_tarball("YMM", archived_child_id(y_family_key(), "gate"), n_small)), False, [kids[2]], controls, starter, tmp / "n2"), "Y_MM seed"),
                    ("a seed together with a restart", lambda: runner.stage_seed(str(good), True, [kids[2]], controls, starter, tmp / "n3"), "--seed-from together with --restart-from")):
                try:
                    call()
                except RuntimeError as error:
                    assert frag in str(error), (label, str(error))
                else:
                    raise AssertionError(f"stage_seed accepted {label}")
            os.environ.pop("AM2020_SEED_FROM", None)
            runner.stage_seed(str(gate_tarball("SMALL", kids[1], n_small)), False, [kids[2]], controls, starter, tmp / "n4")
            r = subprocess.run([sys.executable, "-B", str(starter), str(case), "--source", str(tmp / "n4")], capture_output=True, text=True)
            assert r.returncode == 3 and f"List<vector> {n_small}, the case needs List<vector> {n_want}" in r.stdout, (r.returncode, r.stdout[-300:])
            runner.stage_seed(str(gate_tarball("E136", kids[1], n, code="136")), False, [kids[2]], controls, starter, tmp / "n5")      # OI-108: an intact full write of a gate that exited 136
            r = subprocess.run([sys.executable, "-B", str(starter), str(case), "--source", str(tmp / "n5")], capture_output=True, text=True)
            assert r.returncode == 2 and "exited with code '136'" in r.stdout, ("a gate seed that exited 136 is not refused (OI-108)", r.returncode, r.stdout[-300:])
    finally:
        os.environ.pop("AM2020_SEED_FROM", None)
        if saved is not None:
            os.environ["AM2020_SEED_FROM"] = saved
    print(f"   seed: stage_seed + y_mm_start.py seed {kids[2]} from {kids[1]}'s 0.0174 full write ({n_want:,} cells, Vs in the 17 clot cells) up to the solver; "
          "no seed, a y_mm tarball, seed + restart, a gate of another size and a gate that exited 136 are each refused")


def ymca_checks(only: str | None = None) -> None:
    sections = (("seed", _ymca_seed_section),)
    ran = 0
    for name, fn in sections:
        if only is not None and only != name:
            continue
        fn()
        ran += 1
    assert ran, f"no y_mca section named {only!r}"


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
# S44's three keys (design 2026-12-01-S44 rev. 1 section 8, OI-157): the transient bound's argmax cell and the split of its numerator by thetaIntact/theta, after S37's five; `none` where transientNum is
S44_DT_KEYS = ("transientCell", "transientNum2Intact", "transientNum2NotIntact")
S44_DT_TAILS = (" transientCell=80256 transientNum2Intact=1.2e-28 transientNum2NotIntact=3.4e-30", " transientCell=none transientNum2Intact=none transientNum2NotIntact=none")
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
    # S37 appends its five keys after E's and S44 its three after S37's: nothing is printed between E's five and S37's block, and S37's block then S44's (each in both branches: the numbers, and `none`) are the
    # whole of what follows before endl
    j = sq.find('Info<< endl;', i + len(pr))
    seg = sq[i + len(pr):j]
    s37_keys = re.findall(r"(\w+)=", " ".join(re.findall(r'"([^"]*)"', seg)))
    assert sq.rfind('" transientDt="', 0, i) >= 0 and j > 0 and sq.find('Info<<', i + len(pr)) == sq.find('Info<< " transientF2="', i + len(pr)) > 0, \
        "S27 E's keys are not followed directly by S37's keys (after transientDt, E's five, then S37's block)"
    assert s37_keys == list(S37_KEYS) * 2 + list(S44_DT_KEYS) * 2, \
        f"PHASE_CLOT_DT does not end with S37's keys {S37_KEYS} and then S44's {S44_DT_KEYS}, each block in both its branches and S44's LAST: the solver prints {s37_keys}"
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
        """A reader's output with the five E keys, the five S37 keys and the three S44 keys taken out of every key=value row it carries."""
        if isinstance(x, dict):
            return {k: strip_e(v) for k, v in x.items() if k not in S27_E_KEYS and k not in S37_KEYS and k not in S44_DT_KEYS}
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
        for s44_tail in S44_DT_TAILS:      # S44: the three keys after S37's, numeric and none, on every S37 tail
            new44 = head + S27_EEFA_LINE + S27_E_TAIL + s37_tail + s44_tail + "\n"
            for name, fn in readers:
                assert fn(old) == strip_e(fn(new44)), f"{name}: the S44 keys ({s44_tail.split()[0]}...) change what it reads from PHASE_CLOT_DT"
            s44_vals = dict(kv.split("=") for kv in (s37_tail + s44_tail).split())
            for name, rows in (("s262_wideclot_compare.parse_log", s262.parse_log(new44)["dt"]), ("s26_do_nothing_check.dt_lines", dn.dt_lines(new44)),
                               ("s261_smoke_compare.parse_log", s261.parse_log(new44)["dt"]), ("s26_smoke_compare._pairs", [s26sc._pairs(S27_EEFA_LINE + S27_E_TAIL + s37_tail + s44_tail)])):
                assert len(rows) == 1 and {k: rows[0].get(k) for k in S37_KEYS + S44_DT_KEYS} == s44_vals, (name, rows)
    e_tail = dict(kv.split("=") for kv in S27_E_TAIL.split())
    for name, rows in (("s262_wideclot_compare.parse_log", s262.parse_log(new)["dt"]), ("s26_do_nothing_check.dt_lines", dn.dt_lines(new)),
                       ("s261_smoke_compare.parse_log", s261.parse_log(new)["dt"]), ("s26_smoke_compare._pairs", [s26sc._pairs(S27_EEFA_LINE + S27_E_TAIL)])):
        assert len(rows) == 1 and {k: rows[0].get(k) for k in S27_E_KEYS} == e_tail, (name, rows)
    g = _s27_gates()
    row = lambda tail: s262._kv(S27_EEFA_LINE + tail)
    assert g.is_ghost(row(S27_GHOST_TAIL)) is True, "R-E3: a lumen cell with thetaI < RC and ref/theta 1e+300 (the cap) is a ghost"
    assert g.is_ghost(row(S27_THETA0_TAIL)) is False, "R-E3: minBoundRefTheta -1 (theta <= 0) is NOT a ghost"
    assert g.is_ghost(row(S27_E_TAIL)) is False, "R-E1: minBoundCell -1 (writeAlign: no cell) is NOT a ghost"
    print(f"   s27 keys: the five E keys print before S37's five, then S44's three, which print last; {len(readers)} PHASE_CLOT_DT readers read the eefa7263 line the same with E's, S37's ({len(S37_TAILS)} tails) and S44's "
          f"({len(S44_DT_TAILS)} tails on each) appended, "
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
        return lambda d: next(c for c in d["children"] if c["child_id"] == role_child("y_mca", mm_role="lt", lacks=("restart_source_child",))).__setitem__(key, value)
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
    assert 93 in batches and batches, sorted(batches)       # BATCH 93 (AX_STEADY) is read by its number; the notebook holds the active batches only
    assert batches[93].split() == [AX_CHILD], batches[93]
    names = nbsel.notebook_names(nbsel.launch_cell(nbp))
    assert names["LAUNCHES"][93] == {1: (AX_CHILD, 2.0)}, names["LAUNCHES"][93]            # hours 2.0 = the child's wall budget (steady.wall_budget_h)
    assert 93 in names["ONE_CORE_BATCHES"] and names["LAUNCH_CONCURRENCY"][93] == 1, "BATCH 93 must run on the 1-core runtime at concurrency 1"
    launch_filters_generate(nbsel, 93, filtered_generation)
    records = nbsel.check_launches(nbsel.launch_cell(nbp), CASE / "constant" / "mainCaseControls.json", batch)      # the notebook's own selected batch (72 is not in the notebook any more)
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
    for reason in ("BATCH 93 is a COLD start", "SEED_FROM is read only by a SEEDED launch", "has launches [1]", "ONE child on the 1-core runtime", "lacks it", "hours 3.0 is not the child's wall budget",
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


# S40.3 (design 2026-11-26-S40 section 3): the `if (s19BlockCoupled())` wrapper went, so site 1 sits at the constructor's indent
AX_SITE1_TODAY = r'''    if (mesh.nSolutionD() != 2 || mesh.solutionD()[vector::Z] != -1)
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


def reference_library_wiring() -> None:
    """The reference-library arm, offline, for the PENDING batches: the notebook's pins and batch table agree with the generator's solver_library children, the build script's two release pins are still unique,
    and the runner's start-of-session check refuses what child.env would refuse after a whole session (each case seen both ways)."""
    import ast
    import importlib.util
    root = Path(__file__).resolve().parents[3]
    spec = importlib.util.spec_from_file_location("nbsel", root / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(nbsel)
    text = nbsel.source_of(root / "notebooks" / "AM2020_main_case_colab.ipynb")
    batch, batches = nbsel.parse(text)
    res = active_set_result()
    # the default is the newest entry, read from the notebook, never spelt; the selectable batches are exactly the pending ones (BATCH, STAGED, HOLD)
    assert batch == max(batches) and sorted(batches) == sorted(res["pending"]) and tuple(nbsel.STAGED) == tuple(res["staged"]), (batch, sorted(batches), res["pending"], nbsel.STAGED)
    assert nbsel.check_default_batch(text) == (batch, batches)
    # the build script re-pins by exactly these two patterns; a second match would break the release
    assert len(re.findall(r"EXPECTED_REPO_DIGEST = '[0-9a-f]{64}'", text)) == 1
    assert len(re.findall(r"EXPECTED_TAG = 'digest-[0-9a-f]{12}'", text)) == 1
    pins = dict(re.findall(r"^(P2PRIME_TAG|P2PRIME_REPO_DIGEST|S22REF_TAG|S22REF_REPO_DIGEST|BASELINE_TAG|BASELINE_REPO_DIGEST|S26REF_TAG|S26REF_REPO_DIGEST|S36REF_TAG|S36REF_REPO_DIGEST|S37REF_TAG|S37REF_REPO_DIGEST) = '([^']+)'", text, re.M))
    assert set(pins) == {"P2PRIME_TAG", "P2PRIME_REPO_DIGEST", "S22REF_TAG", "S22REF_REPO_DIGEST", "BASELINE_TAG", "BASELINE_REPO_DIGEST", "S26REF_TAG", "S26REF_REPO_DIGEST", "S36REF_TAG", "S36REF_REPO_DIGEST", "S37REF_TAG", "S37REF_REPO_DIGEST"}, pins
    for t, d in (("P2PRIME_TAG", "P2PRIME_REPO_DIGEST"), ("S22REF_TAG", "S22REF_REPO_DIGEST"), ("BASELINE_TAG", "BASELINE_REPO_DIGEST"), ("S26REF_TAG", "S26REF_REPO_DIGEST"), ("S36REF_TAG", "S36REF_REPO_DIGEST"), ("S37REF_TAG", "S37REF_REPO_DIGEST")):
        assert re.fullmatch(r"[0-9a-f]{64}", pins[d]) and pins[t] == "digest-" + pins[d][:12], (t, pins[t], pins[d])
    # the s36 pin stays as it was released (release ee3551ab, tag digest-432d150d213f, design 2026-11-21-S37 rev. 2 section 7; the release build re-pins EXPECTED_* only); the s37 pin is release ce33af99's own and FIXED
    # (tag digest-2d2108224161, the build BATCH 97 ran, S40 design Amendment 1): the reference arm of the digit gate. The batch table names it for the gate batch alone (the default, the newest entry) and no other.
    assert pins["S36REF_TAG"] == "digest-432d150d213f" and pins["S36REF_REPO_DIGEST"] == "432d150d213ff5f7d1deb4cca922353a4b5461eb0d2463ba6191815bd5a33e44", "the s36 library pin is release ee3551ab"
    assert pins["S37REF_TAG"] == "digest-2d2108224161" and pins["S37REF_REPO_DIGEST"] == "2d2108224161f0a9febf5e5a084387c8edb7e8c5fc3e4aac3646d51673e70427", "the s37 library pin is release ce33af99"
    table = re.search(r"(?s)REFERENCE_LIBRARY_BY_BATCH = (\{.*?\n?\})", text).group(1)
    assert eval(table, {"__builtins__": {}}, dict(pins)) == {}, f"the batch table names a reference library: BATCH {batch} builds none (no active child names solver_library; the S37REF pin stays as a mechanism): {table}"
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
    assert need(batches[batch], controls) == set(), need(batches[batch], controls)
    assert ns["REFERENCE_LIBRARIES"]["s36"][4] == "s36_solver" and ns["REFERENCE_LIBRARIES"]["s37"][4] == "s37_solver"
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
    check(need(batches[batch], controls), {})
    check({"s37"}, {"s37": "/x"})
    check({"s36"}, {"s36": "/x"})
    check(set(), {"s37": ""})
    refused({"s37"}, {}, "--s37-solver was not passed")
    refused({"s36"}, {"s36": ""}, "--s36-solver was not passed")
    refused(set(), {"s37": "/x"}, "built for nothing")
    refused({"p3"}, {"p3": "/x"}, "cannot build")
    # each pending launch's exact runner argv (built by the notebook's own launch_plan / library_args / runner_argv, executed from its source) is parsed by the runner's own argparse and
    # accepted by its own start-of-session check: only the launch whose children are pinned to a library passes its flag
    cell = nbsel.launch_cell(root / "notebooks" / "AM2020_main_case_colab.ipynb")
    records = nbsel.check_launches(cell, controls, batch)
    assert records and {r["batch"] for r in records} == set(res["pending"]), (sorted({r["batch"] for r in records}), res["pending"])
    kids = {c["child_id"]: c for c in controls_children()}
    pinned = {i for i, c in kids.items() if c.get("solver_library")}
    assert library_shape_defects(kids, records, batch) == [], library_shape_defects(kids, records, batch)
    assert not pinned, f"{sorted(pinned)} name solver_library: no active child may (BATCH {batch} builds no reference library)"
    for r in records:
        a = r["argv"]
        assert "--mkl-cbwr" not in a and a[a.index("--mkl-threads") + 1] == "1", (r["batch"], r["launch"], a)       # the 1-core runtime: no CNR pin, one MKL thread
        assert a[a.index("--only") + 1].split() == r["children"], (r["batch"], r["launch"], a)
        assert not any(f.endswith("-solver") for f in a) and r["library_passed"] == [], (r["batch"], r["launch"], r["library_passed"], a)
        assert need(" ".join(r["children"]), controls) == set(), (r["batch"], r["launch"])
    # the shape rule can fail: each plant on a copy of the real controls / records is a defect
    import copy
    live_r = next(r for r in records if r["batch"] == batch)

    def plant(edit_kids, edit_records):
        k, rs = copy.deepcopy(kids), copy.deepcopy(records)
        edit_kids(k)
        edit_records(rs)
        return library_shape_defects(k, rs, batch)
    same = lambda x: None
    plants = (
        (f"{live_r['children'][0]} names s37 (no reference library is built for this batch)", lambda k: k[live_r["children"][0]].update(solver_library="s37"), same),
        (f"launch {live_r['launch']} passes s37 (built for nothing)", same, lambda rs: [r.update(library_passed=["s37"]) for r in rs if r["batch"] == batch and r["launch"] == live_r["launch"]]),
    )
    for label, ek, er in plants:
        assert plant(ek, er), f"the library shape rule MISSED: {label}"
    seen = nbsel.negatives(cell, controls, batch)
    print("   the reference-library wiring agrees: notebook pins, batch table, generator children, runner flags; "
          f"8 start-of-session cases seen both ways; {len(records)} launch argvs accepted by the runner's own parser "
          f"(none passes a library flag or --mkl-cbwr); {len(seen)} launch negatives each refused "
          "for its stated reason")


def library_shape_defects(kids: dict, records: list, batch: int) -> list:
    """The reference-library shape of the default batch (BATCH 100: no reference library is built, design 2026-11-28-S41-revert-and-W86-half-tolerance.md sec. 2.2) against the controls `kids` (child_id -> child) and the
    notebook's launch records (check_notebook_batch_selector.check_launches): no child names a solver_library and no launch of the batch passes a library flag. The S41 reference arm (W86_TC, the s37 library, the
    twin rule) retired with its children; the batch that brings a library child back brings its shape rule back (OPEN_ITEMS OI-147; `retire_children.py revive`). [] = none."""
    pinned = sorted(i for i, c in kids.items() if c.get("solver_library"))
    out = [f"{i}: names solver_library {kids[i]['solver_library']!r}, but BATCH {batch} builds no reference library (its child.env would refuse after a whole session)" for i in pinned]
    out += [f"BATCH {batch} launch {r['launch']} passes the library flag(s) {r['library_passed']}: no child names one, it would be built for nothing" for r in records if r["batch"] == batch and r["library_passed"]]
    return out


# ---- R5, the interval-pin closed set (docket 20261125-0435, report 16 L35 / L51): the 44 legacy children retired, so the generator's exemption table is EMPTY ----
# Held here independently of create_cases.py (an edit of its table, count and sha together would otherwise pass): the table is read with ast.literal_eval (never executed) and must be {}, its canonical-json
# sha256 is RECOMPUTED and must equal the pin below (the sha of `{}`), and INTERVAL_LEGACY_COUNT must stay DERIVED (len of the table, never a literal that can drift). A revived legacy child puts its pin back in
# create_cases.py and the sha here in one edit (retire_children.py revive says so).
R5_NAMES = ("INTERVAL_LEGACY_CONTROLDICT_SHA256", "INTERVAL_LEGACY_COUNT", "INTERVAL_LEGACY_MAP_SHA256")
R5_EMPTY_MAP_SHA256 = "44136fa355b3678a1146ad16f7e8649e94fb4fc21fe77e8310c060f61caaff8a"


def r5_pin_defects(generator_text: str) -> list:
    """The defects of a generator's R5 map against the ruled EMPTY closed set. [] = the table is {}, the sha is the pin and the recomputed one, the count is len(table)."""
    import ast
    import hashlib
    nodes, defects = {}, []
    for node in ast.parse(generator_text).body:
        target = node.targets[0] if isinstance(node, ast.Assign) and len(node.targets) == 1 else getattr(node, "target", None) if isinstance(node, ast.AnnAssign) else None
        if isinstance(target, ast.Name) and target.id in R5_NAMES:
            nodes[target.id] = node.value
    for name in R5_NAMES:
        if name not in nodes:
            defects.append(f"{name} is absent")
    if defects:
        return defects
    try:
        table, sha = ast.literal_eval(nodes[R5_NAMES[0]]), ast.literal_eval(nodes[R5_NAMES[2]])
    except ValueError:
        return [f"{R5_NAMES[0]} or {R5_NAMES[2]} is not a literal"]
    if table != {}:
        defects.append(f"the table holds {len(table)} ids, the ruled closed set is empty")
    got = hashlib.sha256(json.dumps(table, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if got != R5_EMPTY_MAP_SHA256:
        defects.append(f"the table's canonical sha256 {got} != the ruled {R5_EMPTY_MAP_SHA256}")
    if sha != R5_EMPTY_MAP_SHA256:
        defects.append(f"INTERVAL_LEGACY_MAP_SHA256 is {sha!r}, the ruled sha is {R5_EMPTY_MAP_SHA256}")
    if ast.unparse(nodes[R5_NAMES[1]]) != f"len({R5_NAMES[0]})":
        defects.append(f"INTERVAL_LEGACY_COUNT is {ast.unparse(nodes[R5_NAMES[1]])!r}, not len({R5_NAMES[0]}) (a literal count can drift)")
    return defects


def r5_pin_checks() -> None:
    gtext = (Path(__file__).resolve().parent / "create_cases.py").read_text()
    assert r5_pin_defects(gtext) == [], r5_pin_defects(gtext)

    def with_edit(text, old, new):
        assert text.count(old) == 1, (old[:60], text.count(old))
        return text.replace(old, new)
    some = "a" * 64
    sha_edit = with_edit(gtext, f'INTERVAL_LEGACY_MAP_SHA256 = "{R5_EMPTY_MAP_SHA256}"', 'INTERVAL_LEGACY_MAP_SHA256 = "' + "0" * 64 + '"')
    grown = with_edit(gtext, "INTERVAL_LEGACY_CONTROLDICT_SHA256: dict = {}", 'INTERVAL_LEGACY_CONTROLDICT_SHA256: dict = {"X_1": "' + some + '"}')
    import hashlib
    grown_sha = hashlib.sha256(json.dumps({"X_1": some}, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    consistent = with_edit(grown, f'INTERVAL_LEGACY_MAP_SHA256 = "{R5_EMPTY_MAP_SHA256}"', f'INTERVAL_LEGACY_MAP_SHA256 = "{grown_sha}"')    # table, count (derived) and the generator's own sha all edited
    literal_count = with_edit(gtext, "INTERVAL_LEGACY_COUNT = len(INTERVAL_LEGACY_CONTROLDICT_SHA256)", "INTERVAL_LEGACY_COUNT = 0")
    absent = with_edit(gtext, "INTERVAL_LEGACY_COUNT = len(INTERVAL_LEGACY_CONTROLDICT_SHA256)", "")
    for label, text, why in (("the sha edited alone", sha_edit, "INTERVAL_LEGACY_MAP_SHA256 is"),
                             ("one id added with the sha recomputed (what one edit of create_cases.py can do)", consistent, "the ruled closed set is empty"),
                             ("one id added, sha unchanged", grown, "canonical sha256"),
                             ("the count turned into a literal", literal_count, "not len("),
                             ("the count constant removed", absent, "is absent")):
        d = r5_pin_defects(text)
        assert d and any(why in x for x in d), (label, d)
        print(f"   r5pin: refused, {label}: {d[0][:100]}")
    print(f"   r5pin: the generator's interval-pin table is EMPTY (sha256 {R5_EMPTY_MAP_SHA256[:12]}... recomputed here), its count is derived")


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
    stamp(name)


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
                {"child_id": f"fs_{label}", "series": "watcher_fixture", "end_time_s": 0.03}))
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
# The 5 ms watcher's records, written to the clot-solver children (the clot children, then the gate; controls order) of the y_mca series; a child whose record is anything but PASS or NOT_REACHED is stopped, an
# unreadable record included. The Y_MM route reports such a child INCOMPLETE and inadmissible (it never reaches its stop); PASS and NOT_REACHED leave a complete child complete. Five record kinds, and the active
# series holds three clot-solver children, so the kinds run in two waves of one scenario each (each kind written to a child, each seen to give its verdict).
WATCHER_KINDS = (({"verdict": "FAIL", "clauses": [
                       {"clause": "width", "status": "FAIL", "value": 4.54},
                       {"clause": "lambda_median", "status": "FAIL", "value": 0.0}],
                   "stop": {"touched": True, "acknowledged": "stopAtFile(timeIndex=1053): stopping now after writing"}}, True),
                 ({"verdict": "PASS", "clauses": [{"clause": "width", "status": "REPORTED", "value": 4.54}]}, False),
                 ({"verdict": "WATCHER_ERROR", "reason": "no 0.005 frame", "clauses": []}, True),
                 ("{ not json", True),
                 ({"verdict": "NOT_REACHED", "reason": "the child ended first"}, False))
def _watcher_ids() -> list:
    return [c["child_id"] for role in ("lt", "gate") for c in controls_children() if c["series"] == "y_mca" and c.get("mm_role") == role]


# Three clot-solver children: two waves. Two (S43 / S44, BATCHES 102, 103: one clot child and the gate): three waves of a stopped and an unstopped kind each, the PASS kind (1) used twice.
WATCHER_WAVES = ((0, 1, 2), (3, 4)) if len(_watcher_ids()) >= 3 else ((0, 1), (2, 4), (3, 1))


def watcher_records(wave: int) -> dict:
    ids = _watcher_ids()
    kinds = WATCHER_WAVES[wave]
    assert len(ids) >= len(kinds) and {k for w in WATCHER_WAVES for k in w} == set(range(len(WATCHER_KINDS))), (ids, WATCHER_WAVES)
    return {cid: k for cid, k in zip(ids, kinds)}


def _write_watcher_records(root: Path, wave: int) -> None:
    for cid, k in watcher_records(wave).items():
        rec = WATCHER_KINDS[k][0]
        (root / "runs" / cid / "watcher-verdict.json").write_text(rec if isinstance(rec, str) else json.dumps(rec))


def watcher_stopped(r, code, wave: int):
    recs = watcher_records(wave)
    stopped = {cid for cid, k in recs.items() if WATCHER_KINDS[k][1]}
    assert stopped and len(stopped) < len(recs), (wave, stopped, list(recs))      # each wave holds a stopped and an unstopped record
    for cid in recs:
        c = r["children"][cid]
        if cid in stopped:
            assert c["status"] == "INCOMPLETE", (cid, c["status"])
            assert not c["completed"] and not c["admissible"], (cid, c["completed"], c["admissible"])
        else:
            assert c["status"] == "COMPLETE" and c["admissible"], (cid, c["status"], c["admissible"])
    why = {e["child_id"]: e for e in r["inadmissible"]}
    assert set(why) == stopped, sorted(why)
    assert all(e["status"] == "INCOMPLETE" for e in why.values()), why


def main() -> int:
    # Docket 20261125-0435 (the active-set release): every scenario below runs on the ACTIVE set only (scripts/active_set.py: BATCH, STAGED and HOLD of the notebook, closed over the links). The
    # children, series and batches that retired are named nowhere in this file; the scenarios that only they could run were cut with them (their text is in the laptop archive folder ../OpenFoam_blood_archive/build_20261125_task16_pre; retiredChildren.json holds no sections).
    # A fixture is a child chosen BY ROLE from the controls (role_child); every count derives from active_ids().
    KEPT = kept_children()
    ACTIVE = active_ids()
    lt_cold = role_child("y_mca", mm_role="lt")                                        # the first clot child (it starts from its gate)
    n_lt = sum(1 for c in controls_children() if c["series"] == "y_mca" and c.get("mm_role") == "lt")
    # S43 / S44 (BATCHES 102, 103) stage ONE clot child; the crash and incomplete scenarios below are separate variants, so one child can carry both.
    lt_second = role_child("y_mca", mm_role="lt", index=1) if n_lt > 1 else lt_cold  # a second clot child when there is one
    ax_steady = role_child("ax_ret", ax_role="steady")                                 # the round vessel's stock-solver child
    assert len(set(ACTIVE)) == len(ACTIVE) == KEPT and {lt_cold, lt_second, ax_steady} <= set(ACTIVE) and (lt_cold != lt_second or n_lt == 1), (ACTIVE, lt_cold, lt_second, ax_steady)

    def healthy(r, code):
        assert code == 0, f"exit {code}"
        assert r["children_total"] == KEPT, r["children_total"]
        assert sorted(r["children"]) == sorted(ACTIVE), ("the report names exactly the active set", sorted(set(r["children"]) ^ set(ACTIVE)))
        assert r["children_admissible"] == r["children_total"], r["inadmissible"]
        assert r["library_compiled"]
        assert all(c["status"] == "COMPLETE" for c in r["children"].values()), sorted(
            (k, c["status"]) for k, c in r["children"].items() if c["status"] != "COMPLETE")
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
                assert reason in r["inadmissible"][0]["why"], r["inadmissible"][0]["why"]
        return check
    exercise("crashed_child_is_excluded_and_named",
             variant(**{lt_second: dict(exit_code=136)}), only(lt_second, "exit code 136"))
    exercise("incomplete_child_is_excluded",
             variant(**{lt_cold: dict(short=True)}), only(lt_cold, "did not reach"))
    exercise("round_vessel_steady_child_that_crashed_is_excluded_and_named",
             variant(**{ax_steady: dict(exit_code=136)}), only(ax_steady, "did not finish"))

    # THE 5 ms WATCHER'S RECORD: a child it stopped is never complete. The y_mca children are read by the Y_MM route, which reports a watcher-stopped child INCOMPLETE (not STOPPED_BY_WATCHER).
    for wave in range(len(WATCHER_WAVES)):
        exercise(f"a_watcher_stopped_child_is_never_complete_wave_{wave + 1}", variant(), lambda r, code, wave=wave: watcher_stopped(r, code, wave),
                 after=lambda root, wave=wave: _write_watcher_records(root, wave))

    run_direct("s19_source_errors_are_case_relative_not_the_temporary_directory", s19_source_errors_are_case_relative)
    run_direct("g3_lambda_is_na_before_s20_and_fails_on_lambda_0", g3_lambda_contract)
    run_direct("s34b_wc_echo_and_no_tear_below_rupture", s34b_damage_contract)
    run_direct("s21_generator_refuses_built_in_and_deleted_keys", s21_generator_negatives)
    run_direct("s19_generator_refuses_bad_keys_on_the_active_series", s19_generator_negatives)
    run_direct("s22_generator_refuses_bad_solver_keys", s22_generator_negatives)
    run_direct("s23_generator_refuses_bad_tear_ratio", s23_generator_negatives)
    run_direct("s46_generator_refuses_bad_gate3_arm", s46_generator_negatives)
    run_direct("clot_override_refusals_and_the_three_gate_children", clot_override_checks)
    run_direct("ymca_series_refusals_restart_source_rule_and_stray_arm_keys", ymca_series_refusal_checks)
    run_direct("r5_interval_pin_map_is_empty_and_closed", r5_pin_checks)
    run_direct("s251_restart_phiskel_refusal_and_old_time_primes", s251_checks)
    run_direct("s261_scorer_self_test_kept", s261_checks)
    run_direct("ymca_seed_replay_on_the_active_gate", ymca_checks)
    run_direct("s33_tooling_a_h_entry_and_oi123_on_the_clot_child", s33_tooling_checks)
    run_direct("s34_flat_fork_tip_tear_refusals_and_the_s40_gate_children_expectation", s34tt_checks)
    run_direct("ax_solver_gate_three_wedge_refusals_marker_and_single_site_fixtures", ax_solver_gate_checks)
    run_direct("ax_checks_units_mesh_generator_caps_expectation_pending_batch_runner_and_scoring", ax_checks)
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
        spec = {"child_id": "fixture"}       # S21: child.json has no s17b block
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
        spec = {"child_id": "fixture", "s17": {"nCorrectors": 6},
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
    # FAIL on a missing, a duplicated or a mis-summed record.
    def s18p_v2():
        spec = {"child_id": "fixture", "s18p": {"projSiteLog": "yes"}}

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
        # V2 is one record per step and T + P = the totals for every child; an empty instrument is REPORTED (non_empty False), not required
        assert r["non_empty_after_1p2ms"] is False and r["v2"] is True, r
        print("   S18p V2 fails on a missing, a duplicated and a mis-summed record; an empty instrument is REPORTED (non_empty False) and does not bind V2")
    run_direct("s18p_v2_fails_on_its_negatives", s18p_v2)
    # ---- THE LAUNCH COMMAND ITSELF (fix round 13c, docket 19) ----
    #
    # Batch 59 died in create_cases.py before any child ran (Colab run
    # 20260928-120134): the notebook's batch filter built 4 children, and
    # the S17 control check indexed the FILTERED child.json set by a batch-58
    # child id (KeyError 'em69_G400_s17_noimpl'). Every check here generated
    # the FULL matrix, so nothing ran the command the notebook runs. This
    # reads the CURRENT batch's filter out of the notebook (parsed with
    # check_notebook_batch_selector's own parser, never copied) and runs
    # create_cases.py with exactly that filter on a fresh copy; then the filter
    # of every HELD batch; then the negatives, each refused for its stated reason.
    _nbs = importlib.util.spec_from_file_location(
        "nb_selector_dry",
        Path(__file__).resolve().parents[3] / "scripts" / "check_notebook_batch_selector.py")
    nbsel = importlib.util.module_from_spec(_nbs)
    _nbs.loader.exec_module(nbsel)
    _batch, _batches = nbsel.parse(nbsel.source_of(
        Path(__file__).resolve().parents[3] / "notebooks" / "AM2020_main_case_colab.ipynb"))
    _pending = list(active_set_result()["pending"])      # BATCH, STAGED and HOLD of the notebook
    assert _batch in _pending and sorted(_batches) == sorted(_pending), ("the notebook's BATCHES holds exactly the pending batches", sorted(_batches), _pending)

    _filtered_generation = filtered_generation   # module level: a docket probe calls it directly

    def launch_current_batch():
        filt = _batches[_batch].split()
        rc, built, last = _filtered_generation(filt)
        _names = nbsel.notebook_names(nbsel.launch_cell(Path(__file__).resolve().parents[3] / "notebooks" / "AM2020_main_case_colab.ipynb"))
        if rc != 0 and len(_names["LAUNCHES"].get(_batch, {})) > 1 and "over the 8.0 GiB batch cap" in last:
            # a batch whose children are over the 8 GiB cap as ONE launch set: the cap is per launch set; the notebook never hands the whole batch to the generator,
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
    # a HELD batch (HOLD_BATCHES) is not the default but stays launchable: each of its launch filters generates by itself and in the notebook's order
    run_direct("the_held_batches_launch_filters_generate",
               lambda: [launch_filters_generate(nbsel, b, _filtered_generation) for b in _pending if b != _batch])

    def one_core_launch():
        # the 1-core runtime batches (ONE_CORE_BATCHES): the notebook's own launch_plan runs on each pending one (the runner's argparse parses the exact argv, which
        # carries --mkl-threads 1 and NO --mkl-cbwr, design section 12.1), and a filter generates by itself, as the cell hands it to Allrun.
        argvs = nbsel.check_one_core(nbsel.launch_cell(
            Path(__file__).resolve().parents[3] / "notebooks" / "AM2020_main_case_colab.ipynb"), nbsel.CONTROLS)
        assert sorted(argvs) == sorted(_pending), (sorted(argvs), _pending)
        filt = [lt_cold]
        rc, built, last = _filtered_generation(filt)
        assert rc == 0, f"the 1-core stand-in filter was refused: {last}"
        assert sorted(built) == filt, (built, filt)
        print(f"   1-core batches {sorted(argvs)}: argv carries --mkl-threads 1 and no MKL_CBWR pin; the filter builds exactly {filt} ({last})")
    run_direct("one_core_launch_filter_generates", one_core_launch)
    run_direct("reference_library_wiring", reference_library_wiring)

    # a filter naming a retired child is refused: the id is read from the archive, never spelt
    def launch_negatives():
        retired = json.loads((CASE / "archive" / "retiredChildren.json").read_text())["children"][0]["child_id"]
        assert retired not in ACTIVE, retired
        rc, _built, last = _filtered_generation(filt=[retired])
        assert rc != 0, "a filter naming a retired child was ACCEPTED"
        assert "matched no child" in last, f"refused for the WRONG reason: {last}"
        print(f"   refused: a retired child in the filter -> {last[:120]}")
    run_direct("launch_filter_negatives_are_refused", launch_negatives)
    run_direct("free_shell_watcher_fires_and_stays_silent",
               free_shell_watcher_fixtures)

    print(f"WHOLE GENERATIONS: {_WHOLE_GENERATIONS[0]}")
    print("All main-case reporting paths passed offline.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
