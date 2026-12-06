#!/usr/bin/env python3
"""RETIRED 2026-12-06 (BATCH 108 returned and retired): left on disk for the record, NOT run by the build (its arm ids are retired controls children; check_active_set clause (c) scans only what the build runs). A revive of S47_AB0..3 brings it back: re-add its build call and dry_run call then.

S47: the four arms of BATCH 108 (cores test and benchmark) construct, and restart_driver.py accepts exactly the declared differences. (BATCH 107's six digit-gate arms G0 GA GB GC GD GX returned and are retired; their checks went with them: the
generator's S47_ARM_ROWS still carries their rows, so a revive generates them again, but nothing here reads them.)

Offline, no OpenFOAM. In a TEMP COPY of the three case directories (the real tree is never written) it
  1. generates W86_M22 and the four S47 children (create_cases.py with the launch's filter words: a launch set is capped at 8 GiB);
  2. checks each arm's dictionaries against W86_M22's: ONLY the lines of its row differ (cellSetProbeFile, blockSolverThreads, deltaT/adjustTimeStep);
  3. lays out a stub SOURCE (W86_M22's generated constant/ and system/ with the source's own two phase passes and no solver threads, a full write 0.0242 at uniform/time index 1034, a log with the S34 marker)
     and runs restart_driver.restart(...) for each arm (exit 0) and for NEGATIVES (each must raise RestartError with the stated code): the declared number of passes is the case's, the declared threads are
     the case's, an undeclared difference, the fixed step left adaptive, the source without the S34 marker, the wrong write index;
  4. the generator's own refusals for the rows, on the controls (each must fail generation): AB1 at 2 passes or none, AB2 at 6 threads, AB1 at 2 threads, a dump key off AB0, AB0's dump step outside its steps,
     a stray S47 key on W86_M22, an unknown arm, a step count the row does not have, a reference library the row does not name.
Run: python3 -I -B scripts/check_s47_arm_children.py [--self-test]      exit 0 = every check passed.
"""
from __future__ import annotations

import argparse
import difflib
import importlib.util
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASES = ("AM2020_planar_mural_detachment", "AM2020_mural_geometry_gate", "AM2020_straight_tube_growth_mechanics_smoke")
CORES = ("AB0", "AB1", "AB2", "AB3")
P = "constant/phaseClotProperties"
# what each arm may differ in from the regenerated W86_M22 (one shipped pass, no declared threads, no cell-set file)
WANT = {"AB0": {"cellSetProbeFile", "blockSolverThreads"}, "AB1": {"cellSetProbeFile", "blockSolverThreads"}, "AB2": {"cellSetProbeFile"}, "AB3": {"cellSetProbeFile", "blockSolverThreads"}}
FAILS: list[str] = []


def check(ok: bool, what: str) -> None:
    print(("PASS  " if ok else "FAIL  ") + what)
    if not ok:
        FAILS.append(what)


def load_driver(case: Path):
    spec = importlib.util.spec_from_file_location("restart_driver_s47", case / "scripts" / "restart_driver.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def generate(tmp: Path, sets: list) -> Path:
    """One temp copy; each filter-word set generated in turn (a launch set is capped at 8 GiB: the generator prices the SET) and its children merged into runs/."""
    for c in CASES:
        shutil.copytree(ROOT / "cases" / c, tmp / "cases" / c, ignore=shutil.ignore_patterns("runs", "__pycache__", "postProcessing", "log.*"))
    case = tmp / "cases" / CASES[0]
    merged = tmp / "merged_runs"
    merged.mkdir()
    for words in sets:
        done = subprocess.run([sys.executable, "-I", "-B", str(case / "scripts" / "create_cases.py")] + words, capture_output=True, text=True, cwd=case)
        check(done.returncode == 0, f"create_cases.py {' '.join(words)} exit {done.returncode}" + ("" if done.returncode == 0 else "\n" + done.stdout[-800:] + done.stderr[-1500:]))
        if done.returncode == 0:
            for d in (case / "runs").iterdir():
                if d.is_dir():
                    shutil.move(str(d), str(merged / d.name))
            shutil.rmtree(case / "runs")
    shutil.move(str(merged), str(case / "runs"))
    return case


def diff_lines(a: Path, b: Path) -> list:
    return [l for l in difflib.unified_diff(a.read_text().splitlines(), b.read_text().splitlines(), lineterm="", n=0) if l[:1] in "+-" and l[:3] not in ("+++", "---")]


def stub_source(case: Path, child: str, dest: Path, index: int = 1034, marker: bool = True) -> Path:
    """A restart source laid out like an extraction of run 20261202-215401's W86_M22: its constant/ and system/ AS THAT RUN WROTE THEM (two phase passes, no declared solver threads), a full write 0.0242, the S34 log."""
    src = case / "runs" / child
    dest.mkdir(parents=True)
    for sub in ("constant", "system"):
        shutil.copytree(src / sub, dest / sub)
    props = dest / P
    text = props.read_text()
    text = re.sub(r"(?m)^nPhaseCorrectors\s+[^;]*;", "nPhaseCorrectors 2;", text)
    text = re.sub(r"(?m)^blockSolverThreads\s+[^;]*;\n", "", text)
    props.write_text(text)
    w = dest / "0.0242"
    (w / "uniform").mkdir(parents=True)
    for f in ("w", "U", "p", "phiSkel"):
        (w / f).write_text("FoamFile {}\nvalue 1;\n// ************************************************************************* //\n")
    (w / "uniform" / "time").write_text(f'FoamFile {{}}\nvalue 0.0242;\nname "0.0242";\nindex {index};\ndeltaT 4.8e-05;\n// ************************************************************************* //\n')
    (dest / "log.phaseClotAxisymmetricFluid").write_text(("PHASE_CLOT_S34_CONFIG x=1\n" if marker else "nothing\n") + "End\n")
    return dest


def arm_case(case: Path, arm: str, into: Path) -> Path:
    dst = into / f"S47_{arm}"
    shutil.copytree(case / "runs" / f"S47_{arm}", dst)
    return dst


def must_refuse(driver, case_dir: Path, source: Path, code: int, label: str) -> None:
    try:
        driver.restart(case_dir, source, apply=False)
    except driver.RestartError as error:
        check(error.code == code, f"NEGATIVE {label}: refused with exit {error.code} (expected {code}): {str(error)[:150]}")
        return
    check(False, f"NEGATIVE {label}: NOT refused (expected exit {code})")


def run_checks() -> None:
    with tempfile.TemporaryDirectory(prefix="s47arms_") as t:
        tmp = Path(t)
        case = generate(tmp, [["W86_M22"], [f"S47_{a}" for a in CORES]])
        runs = case / "runs"
        if not (runs / "S47_AB1").is_dir():
            check(False, "generation left no S47_AB1 directory: nothing below can be read")
            return
        driver = load_driver(case)
        m22 = runs / "W86_M22"
        # ---- 2. dictionaries against the parent
        for arm in CORES:
            d = runs / f"S47_{arm}"
            got = set()
            for rel in (P, "constant/physicalProperties", "constant/momentumTransport", "system/fvSchemes", "system/fvSolution", "system/controlDict", "system/blockMeshDict"):
                if not (m22 / rel).is_file():
                    continue
                for l in diff_lines(m22 / rel, d / rel):
                    k = l[1:].split()
                    if rel == "system/controlDict" and (k and k[0] in ("stopTime", "action", "type", "libs", "stopAfterStep", "deltaT", "adjustTimeStep", "}", "{", "") or "stopAfterStep" in l):
                        continue      # the fixed step and the wall-clock / step stops: run control the driver exempts (RUN_CONTROL_FOS, the kind's declared pair)
                    if k:
                        got.add(k[0])
            got.discard("}")
            got.discard("{")
            check(got == WANT[arm], f"S47_{arm} differs from W86_M22 in exactly {sorted(WANT[arm])} (got {sorted(got)})")
        # ---- 3. restart_driver on the stub source
        src = stub_source(case, "W86_M22", tmp / "src")
        work = tmp / "restart"
        work.mkdir()
        for arm in CORES:
            c = arm_case(case, arm, work)
            try:
                rec = driver.restart(c, src, apply=False)
                check(rec["chosen_index"] == 1034 and rec["restart_kind"] == "s47_arm", f"restart_driver accepts S47_{arm}: index {rec['chosen_index']}, declared {sorted(k for v in rec['declared_differences'].values() for k in v)}")
            except driver.RestartError as error:
                check(False, f"restart_driver refused S47_{arm}: exit {error.code}: {str(error)[:300]}")

        def neg(label: str, arm: str, code: int, edit=None, spec=None, source_edit=None, marker=True):
            slug = re.sub(r"[^A-Za-z0-9]", "_", label)
            c = arm_case(case, arm, work / f"n_{slug}")
            for rel, fn in (edit or {}).items():
                (c / rel).write_text(fn((c / rel).read_text()))
            if spec:
                j = json.loads((c / "child.json").read_text())
                spec(j)
                (c / "child.json").write_text(json.dumps(j, indent=1) + "\n")
            s2 = stub_source(case, "W86_M22", work / f"s_{slug}", marker=marker)
            for rel, fn in (source_edit or {}).items():
                (s2 / rel).write_text(fn((s2 / rel).read_text()))
            must_refuse(driver, c, s2, code, label)
        passes = lambda n: (lambda t: re.sub(r"(?m)^nPhaseCorrectors\s+[^;]*;", f"nPhaseCorrectors {n};", t))
        neg("AB1: the case keeps the source's 2 passes while child.json declares 1", "AB1", 3, edit={P: passes(2)})
        neg("AB1: child.json declares 2 passes against the case's 1", "AB1", 3, spec=lambda j: j.__setitem__("n_phase_corrector_count", 2))
        neg("AB1: the blockSolverThreads line is absent from the case", "AB1", 3, edit={P: lambda t: re.sub(r"(?m)^blockSolverThreads[^\n]*\n", "", t)})
        neg("AB1: blockSolverThreads 4 against the declared 1", "AB1", 3, edit={P: lambda t: re.sub(r"(?m)^blockSolverThreads\s+[^;]*;", "blockSolverThreads 4;", t)})
        neg("AB2: a blockSolverThreads line nothing declares", "AB2", 3, edit={P: lambda t: t.replace("nPhaseCorrectors 1;", "nPhaseCorrectors 1;\nblockSolverThreads 6;")})
        neg("AB1: cellSetProbeFile names another file", "AB1", 3, edit={P: lambda t: re.sub(r'(?m)^(cellSetProbeFile\s+)"?[^";]*"?;', r'\1"other.txt";', t)})
        neg("AB1: an undeclared dictionary difference (G changed)", "AB1", 3, edit={P: lambda t: re.sub(r"(?m)^G (\S+);", lambda m: "G 99;", t)})
        neg("AB1: fixed step left adaptive (adjustTimeStep yes)", "AB1", 3, edit={"system/controlDict": lambda t: t.replace("adjustTimeStep no;", "adjustTimeStep yes;")})
        neg("AB1: the source's log has no S34 marker", "AB1", 4, marker=False)
        neg("AB1: the write's index is not 1034", "AB1", 4, source_edit={"0.0242/uniform/time": lambda t: t.replace("index 1034;", "index 1033;")})
        neg("AB1: no restart_source_index in child.json", "AB1", 4, spec=lambda j: j.pop("restart_source_index"))
        # ---- 4. the generator's own refusals for the rows, on the CONTROLS (each must fail generation)
        base = json.loads((case / "constant" / "mainCaseControls.json").read_text())

        def gen_negative(label: str, mutate, words):
            d = json.loads(json.dumps(base))
            mutate({c["child_id"]: c for c in d["children"]})
            sub = tmp / f"g_{re.sub(r'[^A-Za-z0-9]', '_', label)}"
            for cname in CASES:
                shutil.copytree(ROOT / "cases" / cname, sub / "cases" / cname, ignore=shutil.ignore_patterns("runs", "__pycache__", "postProcessing", "log.*"))
            k = sub / "cases" / CASES[0]
            (k / "constant" / "mainCaseControls.json").write_text(json.dumps(d, indent=1) + "\n")
            done = subprocess.run([sys.executable, "-I", "-B", str(k / "scripts" / "create_cases.py")] + words, capture_output=True, text=True, cwd=k)
            shutil.rmtree(sub)      # three case copies per negative: kept, 15 of them filled the build machine's disk (release of 2026-12-05)
            check(done.returncode != 0, f"NEGATIVE (generator) {label}: refused (exit {done.returncode}): {(done.stderr.strip().splitlines() or [''])[-1][:170]}")
        cwords = [f"S47_{a}" for a in CORES]
        gen_negative("AB1 at 2 phase passes (a declaration the savings binary's arm does not run)", lambda k: k["S47_AB1"].__setitem__("n_phase_corrector_count", 2), cwords)
        gen_negative("AB1 without n_phase_corrector_count", lambda k: k["S47_AB1"].pop("n_phase_corrector_count"), cwords)
        gen_negative("AB2 at 6 solver threads (the cores arm takes MKL_NUM_THREADS)", lambda k: k["S47_AB2"].__setitem__("block_solver_threads", 6), cwords)
        gen_negative("AB1 at 2 solver threads (the one-thread arm)", lambda k: k["S47_AB1"].__setitem__("block_solver_threads", 2), cwords)
        gen_negative("AB1 on the s46 library (no row of BATCH 108 names a reference library)", lambda k: k["S47_AB1"].__setitem__("solver_library", "s46"), cwords)
        gen_negative("a dump key on AB1 (only AB0 writes the system)", lambda k: k["S47_AB1"].__setitem__("linear_system_steps", [1036]), cwords)
        gen_negative("AB0's dump step outside its steps", lambda k: k["S47_AB0"].__setitem__("linear_system_steps", [1036, 1099]), cwords)
        gen_negative("an unknown arm name", lambda k: k["S47_AB1"].__setitem__("s47_arm", "GZ"), cwords)
        gen_negative("AB1 at 41 steps", lambda k: k["S47_AB1"].__setitem__("restart_probe_steps", 41), cwords)
        gen_negative("W86_M22 naming n_phase_corrector_count (a key nothing reads there)", lambda k: k["W86_M22"].__setitem__("n_phase_corrector_count", 1), ["W86_M22"])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true", help="accepted for symmetry with the other checks: the negatives always run")
    ap.parse_args()
    run_checks()
    print(f"{len(FAILS)} failed" if FAILS else "S47 ARM CHILDREN: ALL PASS")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
