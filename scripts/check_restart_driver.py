#!/usr/bin/env python3
"""S25 section 2C: the restart driver picks the last FULL, INTACT write, and nothing else.

Offline, no OpenFOAM. Synthetic fixtures built to the shape of D75's returned run
(preflight/20261009-171539: a frame directory holds U p Vs ... and uniform/time but NO w; a full
write holds w and 50 fields), then every refusal, each run on its own and each seen to fire for
its stated reason. When the D75 tarball is present the driver is also run on the real archive.

A gate that cannot fail proves nothing, so the last section deletes each guard in a scratch copy of
the driver and requires the matching test to fail.

Exit 0 when every check passes. Run: python3 -B scripts/check_restart_driver.py
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import os
import re
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CASE_SCRIPTS = ROOT / "cases" / "AM2020_planar_mural_detachment" / "scripts"
DRIVER = CASE_SCRIPTS / "restart_driver.py"
D75 = ROOT / "preflight" / "20261009-171539-am2020-main-case" / "case-after-run-AM2020_planar_mural_detachment.tar.gz"

FOOTER = "\n\n// ************************************************************************* //\n"


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def field(path: Path, body: str = "internalField uniform 0;") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("FoamFile\n{\n    format ascii;\n}\n" + body + FOOTER)


def uniform_time(d: Path, value: str, index: int) -> None:
    field(d / "uniform" / "time", f'value {value};\nname "{d.name}";\nindex {index};\ndeltaT 1e-06;')


def make_full(case: Path, name: str, index: int) -> Path:
    d = case / name
    for f in ("w", "U", "p", "phiSkel", "thetaC", "thetaH", "nP", "Wp", "phiSkelOwn"):
        field(d / f)
    uniform_time(d, name, index)
    # S34 section 5 (B6): a source state is refused unless the release it carries is decided; a state built here is an S34 state (the constructor's config echo in its log), as a returned run's `runs/<child>` is.
    log = case / "log.phaseClotAxisymmetricFluid"
    if not log.exists():
        log.write_text("PHASE_CLOT_S34_CONFIG damageThresholdStretch=1.5 damageThresholdLaw=valanisLandelTrilinear\n")
    return d


def make_frame(case: Path, name: str, with_uniform_time: bool = True) -> Path:
    d = case / name
    for f in ("Gfield", "U", "Us", "Vs", "clotDrag", "p", "poroPerm", "q"):
        field(d / f)
    if with_uniform_time:
        uniform_time(d, name, 7)
    return d


CONTROL = """FoamFile
{
    format ascii;
    object controlDict;
}
startFrom startTime;
startTime 0;
endTime 0.04;
writePrecision 17;
"""

# BATCH 86 (CE F1, 2026-10-19): functionObject time windows also spell `startTime`. Only the TOP-LEVEL entry is the
# restart point; a window line must be neither rewritten nor normalised away (W_35 carries 2 such lines, W_281 3).
CONTROL_WINDOWED = CONTROL + """functions
{
    movieSet0
    {
        type writeObjects;
        writeControl adjustableRunTime;
        writeInterval 0.003;
        startTime 0;
        endTime 0.04;
    }
    beSet0
    {
        type writeObjects;
        startTime 0;
    }
}
"""
# one window and NO top-level startTime: the old driver rewrote the window line here
CONTROL_WINDOW_ONLY = CONTROL.replace("\nstartTime 0;\n", "\n") + """functions
{
    movieSet0
    {
        type writeObjects;
        startTime 0;
    }
}
"""
# the mutants' stand-in for _top_level_lines: every line, at any depth
ALL_LINES = '''

def _all_lines(text):
    out, off = [], 0
    for line in text.splitlines(keepends=True):
        out.append((off, line))
        off += len(line)
    return out
'''


def make_case(root: Path, *, control: str = CONTROL) -> Path:
    case = root / "case"
    (case / "system").mkdir(parents=True)
    (case / "constant").mkdir()
    (case / "system" / "controlDict").write_text(control)
    (case / "constant" / "phaseClotProperties").write_text("timeScale 1.0;\n")
    field(case / "0" / "w")
    return case


def expect(label: str, driver, want_code: int, want_text: str, case: Path, *, source: Path | None = None, apply: bool = False):
    try:
        rec = driver.restart(case, source, apply)
    except driver.RestartError as error:
        assert error.code == want_code, f"{label}: exit {error.code}, wanted {want_code}: {error}"
        assert want_text in str(error), f"{label}: refused for the WRONG reason: {error}"
        print(f"  refuses  {label:<64} exit {error.code}")
        return None
    raise AssertionError(f"{label}: the driver ACCEPTED (chose {rec['chosen']}); it must refuse")


def run_all(driver, tmp: Path) -> None:
    n = [0]

    def fresh() -> Path:
        n[0] += 1
        d = tmp / f"t{n[0]}"
        d.mkdir()
        return make_case(d)

    # 1. the D75 shape: frames between full writes, a frame NEWEST (the latestTime trap), a cut-off full write
    case = fresh()
    make_frame(case, "0.0002")
    make_frame(case, "0.0004", with_uniform_time=False)
    make_full(case, "0.01", 3000)
    make_frame(case, "0.0102")
    make_full(case, "0.02", 6000)
    make_frame(case, "0.0202")
    bad = make_full(case, "0.03", 9000)
    w = bad / "w"
    w.write_text(w.read_text()[:-90])                      # the footer cut off: killed mid-write
    make_frame(case, "0.0302")                              # the NEWEST directory is a frame
    chosen, verdicts = driver.choose(case)
    kinds = {v["name"]: v["kind"] for v in verdicts}
    assert chosen.name == "0.02", chosen.name
    assert kinds == {"0.0002": "frame", "0.0004": "frame", "0.01": "full", "0.0102": "frame", "0.02": "full",
                     "0.0202": "frame", "0.03": "damaged", "0.0302": "frame"}, kinds
    # a frame WITH uniform/time is still a frame: w is what discriminates (D75's 0.0002 has uniform/time)
    assert (case / "0.0002" / "uniform" / "time").is_file() and kinds["0.0002"] == "frame"
    print(f"  picks    {chosen.name} over a newer frame (0.0302) and a cut-off full write (0.03)")
    rec = driver.restart(case, None, True)
    ctl = (case / "system" / "controlDict").read_text()
    assert re.search(r"(?m)^startFrom\s+startTime;", ctl) and re.search(r"(?m)^startTime\s+0\.02;", ctl), ctl
    assert "latestTime" not in ctl
    assert sorted(rec["moved_aside"]) == ["0.0202", "0.03", "0.0302"], rec["moved_aside"]
    assert (case / "restart_discarded" / "0.03" / "w").is_file() and not (case / "0.03").exists()
    saved = json.loads((case / "restart.json").read_text())
    assert saved["chosen"] == "0.02" and set(saved["sha256"]) >= {"w", "U", "p", "phiSkel", "uniform/time"}
    print("  applies  startFrom startTime; startTime 0.02; newer directories moved aside, none deleted; restart.json written")

    # 2. refusals, each on its own
    case = fresh()
    make_frame(case, "0.0002")
    make_frame(case, "0.0004", with_uniform_time=False)
    expect("only frames, no full write", driver, 2, "no full intact write", case)

    case = fresh()
    make_full(case, "0.01", 1)
    (case / "0.01" / "w").unlink()
    expect("a full write without w", driver, 2, "no w", case)

    case = fresh()
    make_full(case, "0.01", 1)
    (case / "0.01" / "phiSkel").unlink()
    expect("a full write without phiSkel (S25.1: the constructor refuses a restart without it)", driver, 2, "no phiSkel", case)

    case = fresh()
    make_full(case, "0.01", 1)
    (case / "0.01" / "U").unlink()
    expect("a full write without U (MUST_READ in incompressibleFluid)", driver, 2, "no U", case)

    case = fresh()
    d = make_full(case, "0.01", 1)
    (d / "uniform" / "time").unlink()
    expect("a full write without uniform/time", driver, 2, "no uniform/time", case)

    case = fresh()
    d = make_full(case, "0.01", 1)
    (d / "thetaC").write_text("")
    expect("an empty field file", driver, 2, "thetaC is empty", case)

    case = fresh()
    d = make_full(case, "0.01", 1)
    t = (d / "p").read_text()
    (d / "p").write_text(t[: len(t) // 2])
    expect("a field cut off mid-file", driver, 2, "p has no closing footer line", case)

    case = fresh()
    d = make_full(case, "0.01", 1)
    uniform_time(d, "0.5", 1)
    expect("uniform/time value disagrees with the directory name", driver, 2, "uniform/time says value 0.5", case)

    case = fresh()
    d = make_full(case, "0.01", 0)
    expect("uniform/time index 0", driver, 2, "index 0", case)

    case = fresh()
    make_full(case, "0.01", 1)
    (case / "system" / "controlDict").write_text(CONTROL.replace("startFrom startTime;", "startFrom latestTime;"))
    expect("controlDict says startFrom latestTime", driver, 4, "startFrom latestTime", case)

    case = fresh()
    make_full(case, "0.05", 1)
    expect("the last full write is not before endTime", driver, 4, "nothing to run", case)

    case = fresh()                                  # the REGENERATED case: 0/ only, no time directory
    src = tmp / f"src{n[0]}"                        # the previous session's tree: dictionaries + a full write
    shutil.copytree(case, src)
    make_full(src, "0.01", 1)
    (src / "constant" / "phaseClotProperties").write_text("timeScale 8.33;\n")
    expect("regenerated phaseClotProperties differs from the writing session's", driver, 3, "constant/phaseClotProperties", case, source=src)
    rec = driver.restart(case, src, False, accept_differences=True)
    assert rec["dictionaries_differ_and_were_accepted"] == ["constant/phaseClotProperties"], rec
    print("  accepts  differing dictionaries ONLY with the manual flag, and records which")
    # a controlDict that differs only in startFrom/startTime (a second restart session) is accepted
    (src / "constant" / "phaseClotProperties").write_text("timeScale 1.0;\n")
    (src / "system" / "controlDict").write_text(CONTROL.replace("startTime 0;", "startTime 0.005;"))
    rec = driver.restart(case, src, True)
    assert rec["chosen"] == "0.01" and (case / "0.01" / "w").is_file()
    assert re.search(r"(?m)^startTime\s+0\.01;", (case / "system" / "controlDict").read_text())
    print("  accepts  a second restart session (controlDict differs only in startFrom/startTime); copies 0.01 in")
    expect("a second apply onto a directory that already exists", driver, 4, "already exists", case, source=src, apply=True)

    # 3. the tarball extractor writes full writes and dictionaries only, one member at a time, inside dest
    tar = tmp / "case-after-run-X.tar.gz"
    pack = tmp / "pack" / "case-after-run-X" / "runs" / "childA"
    (pack / "system").mkdir(parents=True)
    (pack / "constant").mkdir()
    (pack / "system" / "controlDict").write_text(CONTROL)
    (pack / "constant" / "phaseClotProperties").write_text("timeScale 1.0;\n")
    field(pack / "0" / "w")
    make_frame(pack, "0.0002")
    make_full(pack, "0.01", 1)
    import tarfile
    with tarfile.open(tar, "w:gz") as tf:
        tf.add(tmp / "pack" / "case-after-run-X", arcname="case-after-run-X")
    out = tmp / "extracted"
    info = driver.extract_from_tarball(tar, ["childA"], out)
    got = sorted(str(p.relative_to(out / "childA")).split("/")[0] for p in (out / "childA").iterdir())
    assert got == ["0.01", "constant", "state_release.json", "system"], got        # state_release.json: the release read from the tarball's log (S34 section 5)
    assert json.loads((out / "childA" / "state_release.json").read_text())["s34_marker"] is True
    assert info["children"] == {"childA": ["0.01"]}
    try:
        driver.extract_from_tarball(tar, ["childB"], tmp / "e2")
        raise AssertionError("an archive without the child was accepted")
    except driver.RestartError as error:
        assert error.code == 2 and "childB" in str(error)
    print("  extracts full writes + dictionaries only (frames and 0/ stay in the archive); a missing child is refused")


def make_child(runs: Path, cid: str, control: str = CONTROL) -> Path:
    c = runs / cid
    (c / "system").mkdir(parents=True)
    (c / "constant").mkdir()
    (c / "system" / "controlDict").write_text(control)
    (c / "constant" / "phaseClotProperties").write_text("timeScale 1.0;\n")
    field(c / "0" / "w")
    return c


def rt1_fixture(tmp: Path, label: str, *, finished: str | None = "0", control_b: str | None = None, stop: int = 47, idx: int = 42):
    """runs/A: a cold start that wrote a full directory at every step 38..47 (names 0.0038 .. 0.0047) and exited; runs/B: its regenerated
    twin with child.json naming A and index `idx`. Returns (runs, A, B)."""
    runs = tmp / f"rt1_{label}"
    runs.mkdir()
    a = make_child(runs, "A")
    for k in range(38, 48):
        make_full(a, f"0.{k:04d}", k)
    if finished is not None:
        (a / "run-exit-code.txt").write_text(finished + "\n")
    b = make_child(runs, "B", control_b or CONTROL)
    (b / "child.json").write_text(json.dumps({"child_id": "B", "restart_from_child": "A", "restart_index": idx, "stop_after_step": stop}))
    return runs, a, b


def sibling_restart(driver, tmp: Path) -> None:
    """S25 B76-RT: RT-1's B restarts from its sibling A at A's step N0, not at A's latest step."""
    def cli(runs: Path, b: Path, *extra: str) -> int:
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            return driver.main(["restart", str(b), "--from-child-json", str(b / "child.json"), "--runs-dir", str(runs), "--apply", *extra])

    # the accepted case: index 42 is chosen although 0.0047 (step 47) is the latest full write
    runs, a, b = rt1_fixture(tmp, "ok")
    assert driver.choose(a)[0].name == "0.0047"
    chosen, verdicts = driver.choose(a, 42)
    assert chosen.name == "0.0042" and [v["index"] for v in verdicts] == list(range(38, 48)), verdicts
    assert cli(runs, b) == 0
    rec = json.loads((b / "restart.json").read_text())
    ctl = (b / "system" / "controlDict").read_text()
    assert rec["chosen"] == "0.0042" and rec["chosen_index"] == 42 and rec["sibling"] == "A" and rec["requested_index"] == 42, rec
    assert re.search(r"(?m)^startTime\s+0\.0042;", ctl) and (b / "0.0042" / "w").is_file() and not (b / "0.0047").exists()
    print("  restarts B from A's step 42 (not the latest 47); restart.json names the sibling and the index")

    def refuses(label: str, want_code: int, want_text: str, **kw):
        runs_, a_, b_ = rt1_fixture(tmp, label.replace(" ", "_")[:40] + str(len(list(tmp.iterdir()))), **{k: v for k, v in kw.items() if k in ("finished", "control_b", "stop", "idx")})
        mut = kw.get("mutate")
        if mut:
            mut(runs_, a_, b_)
        import contextlib, io
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            rc = driver.main(["restart", str(b_), "--from-child-json", str(b_ / "child.json"), "--runs-dir", str(runs_), "--apply"])
        assert rc == want_code, f"{label}: exit {rc}, wanted {want_code}: {err.getvalue()}"
        assert want_text in err.getvalue(), f"{label}: refused for the WRONG reason: {err.getvalue()}"
        assert not (b_ / "restart.json").exists() and "startTime 0;" in (b_ / "system" / "controlDict").read_text(), f"{label}: B was edited"
        print(f"  refuses  {label:<64} exit {rc}")

    refuses("the sibling has not finished (no run-exit-code.txt)", 4, "has not finished normally", finished=None)
    refuses("the sibling exited 1", 4, "has not finished normally", finished="1")
    refuses("the sibling directory is absent", 4, "does not exist", mutate=lambda r, a_, b_: shutil.rmtree(a_))
    refuses("no step-42 write (purged)", 2, "index 42", mutate=lambda r, a_, b_: shutil.rmtree(a_ / "0.0042"))
    refuses("step 42 is a cut-off write", 2, "index 42",
            mutate=lambda r, a_, b_: (a_ / "0.0042" / "w").write_text((a_ / "0.0042" / "w").read_text()[:-90]))
    refuses("step 42 is a frame (no w)", 2, "index 42", mutate=lambda r, a_, b_: (a_ / "0.0042" / "w").unlink())
    refuses("B's dictionaries differ from A's", 3, "differs from the session that wrote",
            mutate=lambda r, a_, b_: (b_ / "constant" / "phaseClotProperties").write_text("timeScale 8.0;\n"))
    refuses("restart_index not before stop_after_step", 4, "must be an integer in [1, stop_after_step", idx=47)
    refuses("child.json without restart_from_child", 4, "needs restart_from_child",
            mutate=lambda r, a_, b_: (b_ / "child.json").write_text(json.dumps({"child_id": "B", "stop_after_step": 47})))
    refuses("restart_from_child naming a path", 4, "is not a child id",
            mutate=lambda r, a_, b_: (b_ / "child.json").write_text(json.dumps({"child_id": "B", "restart_from_child": "../A", "restart_index": 42, "stop_after_step": 47})))
    refuses("a boolean restart_index", 4, "must be an integer in [1, stop_after_step",
            mutate=lambda r, a_, b_: (b_ / "child.json").write_text(json.dumps({"child_id": "B", "restart_from_child": "A", "restart_index": True, "stop_after_step": 47})))
    runs, a, b = rt1_fixture(tmp, "args")
    for label, argv, text in (
        ("--runs-dir without --from-child-json", ["restart", str(b), "--runs-dir", str(runs)], "silently inert"),
        ("--from-child-json with --index", ["restart", str(b), "--from-child-json", str(b / "child.json"), "--runs-dir", str(runs), "--index", "42"], "takes neither"),
        ("--from-child-json without --runs-dir", ["restart", str(b), "--from-child-json", str(b / "child.json")], "needs --runs-dir"),
    ):
        import contextlib, io
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            rc = driver.main(argv)
        assert rc == 4 and text in err.getvalue(), (label, rc, err.getvalue())
        print(f"  refuses  {label:<64} exit {rc}")
    # --index alone (no sibling): the plain restart of a case from its own directory at a named step
    c = make_case(tmp / "idxalone") if (tmp / "idxalone").mkdir() is None else None
    for k in (5, 6, 7):
        make_full(c, f"0.00{k}", k)
    expect_fail = None
    try:
        driver.restart(c, None, False, False, 9)
    except driver.RestartError as error:
        expect_fail = error
    assert expect_fail is not None and expect_fail.code == 2 and "index 9" in str(expect_fail)
    assert driver.restart(c, None, False, False, 6)["chosen"] == "0.006"
    print("  --index: a named step is chosen; a step that was never written is refused (exit 2), with no fallback to the latest")


def real_data(driver, tmp: Path) -> str:
    if not D75.is_file():
        return "SKIPPED (the D75 tarball is absent here; the synthetic fixtures above carry the checks)"
    import tarfile
    with tarfile.open(D75, "r:gz") as tf:        # the returned run's own child name is read from its members (one `*_refI` child), not spelt here: preflight/ is evidence, not the active set
        refi = sorted({m.name.split("/")[2] for m in tf if m.name.count("/") >= 2 and m.name.split("/")[1] == "runs" and m.name.split("/")[2].endswith("_refI")})
    assert len(refi) == 1, refi
    refi = refi[0]
    info = driver.extract_from_tarball(D75, [refi], tmp / "d75")
    assert "0.0002" not in info["children"][refi], info
    # measured on the tarball's member list: 8 full writes (every 5 ms) among 216 time directories, the rest frames
    assert info["children"][refi] == ["0.005", "0.01", "0.015", "0.02", "0.025", "0.03", "0.035", "0.04"], info["children"]
    # the real 0.0002 frame was not extracted (no w), but is it a frame to the driver? classify it from the tarball
    frame = tmp / "d75frame" / "0.0002"
    pre = f"case-after-run-AM2020_planar_mural_detachment/runs/{refi}/0.0002/"
    with tarfile.open(D75, "r:gz") as tf:
        for m in tf:
            if m.isfile() and m.name.startswith(pre):
                dst = frame / m.name[len(pre):]
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_bytes(tf.extractfile(m).read())
    kind, why = driver.classify(frame)
    assert kind == "frame" and (frame / "uniform" / "time").is_file(), (kind, why)
    chosen, verdicts = driver.choose(tmp / "d75" / refi)
    assert chosen.name == "0.04" and verdicts[-1]["kind"] == "full", verdicts
    return f"{refi}: real frame 0.0002 is a {kind} although it holds uniform/time ({why[:60]}...); real 0.04 is full and intact"


def windowed_restart(driver, tmp: Path) -> None:
    root = tmp / "win_apply"
    root.mkdir()
    case = make_case(root, control=CONTROL_WINDOWED)
    make_full(case, "0.01", 1)
    driver.restart(case, None, True)
    ctl = (case / "system" / "controlDict").read_text()
    assert re.search(r"(?m)^startTime\s+0\.01;", ctl), ctl
    assert ctl.count("        startTime 0;") == 2, ctl
    print("  applies  a windowed controlDict (movieSet0/beSet0 carry startTime): only the top-level startTime moves")
    root = tmp / "win_cmp"
    root.mkdir()
    case = make_case(root, control=CONTROL_WINDOWED)
    src = tmp / "win_cmp_src"
    shutil.copytree(case, src)
    make_full(src, "0.01", 1)
    (src / "system" / "controlDict").write_text(CONTROL_WINDOWED.replace("        startTime 0;\n        endTime 0.04;",
                                                                         "        startTime 0.003;\n        endTime 0.04;"))
    expect("a functionObject window differs from the writing session's", driver, 3, "system/controlDict", case, source=src)
    (src / "system" / "controlDict").write_text(CONTROL_WINDOWED.replace("\nstartTime 0;\n", "\nstartTime 0.005;\n"))
    assert driver.restart(case, src, False)["chosen"] == "0.01"
    print("  accepts  a windowed second session that differs only in the top-level startTime")
    root = tmp / "win_only"
    root.mkdir()
    case = make_case(root, control=CONTROL_WINDOW_ONLY)
    make_full(case, "0.01", 1)
    expect("a controlDict whose only startTime is a functionObject window", driver, 4, "top-level startTime", case, apply=True)


# ---------------------------------------------------------------------------------------------------------------------------
# S28 R5 (the restart probes): run-control-only function objects, and a probe that restarts from ANOTHER session's tarball child.
# The wall budget and the step stop are the generator's exact shapes (create_cases: wallBudget stopAtClockTime / writeNow; stopAfterStep stopAtFile / writeNow).
LIBS = '("libutilityFunctionObjects.so")'


def wall_fo(stop: str = "34992", *, action: str = "writeNow", typ: str = "stopAtClockTime", libs: str = LIBS) -> str:
    return (f"    wallBudget\n    {{\n        type            {typ};\n        libs            {libs};\n        stopTime        {stop};\n"
            f"        action          {action};\n    }}\n")


def step_fo(*, action: str = "writeNow", typ: str = "stopAtFile", libs: str = LIBS, extra: str = "") -> str:
    return f"    stopAfterStep\n    {{\n        type            {typ};\n        libs            {libs};\n{extra}        action          {action};\n    }}\n"


FLUX_FO = ("    inletFlux\n    {\n        type            surfaceFieldValue;\n        writeControl    timeStep;\n        writeInterval   1;\n"
           "        patch           inlet;\n        fields          (phi);\n    }\n"
           "    movieSet0\n    {\n        type            writeObjects;\n        writeInterval   0.003;\n        startTime       0;\n        endTime         0.04;\n    }\n")


def fo_control(*, wall: str | None = None, step: str = "", flux: str = FLUX_FO, tail: str = "maxDeltaT 5e-05;\n", head: str = CONTROL) -> str:
    """A controlDict in the generator's shape: top-level entries, the functions dictionary (wallBudget first, then the physics function objects), maxDeltaT after it."""
    return head + "functions\n{\n" + (wall if wall is not None else wall_fo()) + step + flux + "}\n\n" + tail


def rc_pair(tmp: Path, name: str, session: str, regenerated: str) -> tuple[Path, Path]:
    """(the regenerated case, the writing session's tree): the regenerated case holds `regenerated`, the session's tree `session`."""
    root = tmp / f"rc_{name}"
    root.mkdir()
    case = make_case(root, control=regenerated)
    src = root / "src"
    shutil.copytree(case, src)
    make_full(src, "0.01", 1)
    (src / "system" / "controlDict").write_text(session)
    return case, src


def run_control_fos(driver, tmp: Path) -> None:
    pair = lambda name, session, regenerated: rc_pair(tmp, name, session, regenerated)
    base = fo_control()
    probe = fo_control(wall=wall_fo("1800"), step=step_fo())
    # the probe differs from its source in run control only: the step stop is present, the wall budget is shorter
    case, src = pair("accept", base, probe)
    assert driver.restart(case, src, False)["chosen"] == "0.01"
    print("  accepts  a probe whose controlDict adds the step stop and shortens the wall budget (and nothing else)")
    case, src = pair("accept_rev", probe, base)
    assert driver.restart(case, src, False)["chosen"] == "0.01"
    print("  accepts  the same pair the other way round (the source carries the step stop)")
    case, src = pair("accept_chain", probe, probe.replace("1800", "900"))
    assert driver.restart(case, src, False)["chosen"] == "0.01"
    print("  accepts  two probes that differ only in the wall budget")
    # every other difference stays a refusal. Each row: (label, the regenerated controlDict); the writing session's is the plain base.
    rows = (
        ("a physics function object differs (inletFlux writeInterval)", fo_control(wall=wall_fo("1800"), step=step_fo(), flux=FLUX_FO.replace("writeInterval   1;", "writeInterval   2;"))),
        ("a physics function object is added", fo_control(wall=wall_fo("1800"), step=step_fo(), flux=FLUX_FO + FLUX_FO.replace("inletFlux", "outletFlux"))),
        ("a physics function object is removed", fo_control(wall=wall_fo("1800"), step=step_fo(), flux="")),
        ("a top-level physics key differs (maxDeltaT)", fo_control(wall=wall_fo("1800"), step=step_fo(), tail="maxDeltaT 4e-05;\n")),
        ("a top-level run key differs (endTime)", fo_control(wall=wall_fo("1800"), step=step_fo(), head=CONTROL.replace("endTime 0.04;", "endTime 0.05;"))),
        ("the wall budget's action differs (noWriteNow)", fo_control(wall=wall_fo("1800", action="noWriteNow"), step=step_fo())),
        ("the wall budget's type differs (not stopAtClockTime)", fo_control(wall=wall_fo("1800", typ="stopAtCpuTime"), step=step_fo())),
        ("the wall budget's library differs", fo_control(wall=wall_fo("1800", libs='("libfieldFunctionObjects.so")'), step=step_fo())),
        ("the wall budget gains a key", fo_control(wall=wall_fo("1800").replace("        action", "        timeFactor      2;\n        action"), step=step_fo())),
        ("the step stop's action differs (noWriteNow)", fo_control(wall=wall_fo("1800"), step=step_fo(action="noWriteNow"))),
        ("a physics function object borrows the step stop's name (surfaceFieldValue)", fo_control(wall=wall_fo("1800"), step=step_fo(typ="surfaceFieldValue"))),
        ("the step stop gains a key (writeFields)", fo_control(wall=wall_fo("1800"), step=step_fo(extra="        writeFields     no;\n"))),
        ("the step stop's library differs", fo_control(wall=wall_fo("1800"), step=step_fo(libs='("libfieldFunctionObjects.so")'))),
        ("the step stop appears twice", fo_control(wall=wall_fo("1800"), step=step_fo() + step_fo())),
        ("the step stop is nested inside another function object", fo_control(wall=wall_fo("1800"), flux=FLUX_FO.replace("        patch           inlet;\n", "        patch           inlet;\n" + step_fo().replace("\n", "\n    ").replace("    stopAfterStep", "        stopAfterStep", 1).rstrip(" ")))),
        ("an unrelated function object is named like the stop (stopAfterStep2)", fo_control(wall=wall_fo("1800"), step=step_fo().replace("stopAfterStep", "stopAfterStep2"))),
        ("a function-object window differs (movieSet0 startTime)", fo_control(wall=wall_fo("1800"), step=step_fo(), flux=FLUX_FO.replace("startTime       0;", "startTime       0.003;"))),
    )
    for label, regenerated in rows:
        case, src = pair(re.sub(r"\W+", "_", label)[:40], base, regenerated)
        expect(label, driver, 3, "system/controlDict", case, source=src)


def probe_fixture(tmp: Path, label: str, *, controls_extra: dict | None = None, index: int = 7):
    """A tarball of a finished session (runs/W_35 with constant, system and the full write 0.01 at `index`), and a controls file naming the probe."""
    root = tmp / f"probe_{label}"
    root.mkdir()
    runs = root / "case-after-run-X" / "runs"
    child = make_case(root / "w35", control=fo_control())
    make_full(child, "0.01", index)
    make_frame(child, "0.0102")
    shutil.copytree(child, runs / "W_35", dirs_exist_ok=True)
    tar = root / "case-after-run.tar.gz"
    with tarfile.open(tar, "w:gz") as tf:
        tf.add(root / "case-after-run-X", arcname="case-after-run-X")
    children = [{"child_id": "W_35"}, {"child_id": "W_RS_35", "restart_source_child": "W_35", **(controls_extra or {})}]
    controls = root / "controls.json"
    controls.write_text(json.dumps({"children": children}))
    return root, tar, controls


OLD_COPY_LOOP = """            for child in (c for c in children if source_of[c] == src_child):
                out = (dest / child / rel).resolve()
                if dest.resolve() not in out.parents:
                    raise RestartError(4, f"archive member {m.name} would leave {dest}")
                out.parent.mkdir(parents=True, exist_ok=True)
                with tf.extractfile(m) as src, open(out, "wb") as dst:
                    shutil.copyfileobj(src, dst)
                wanted += 1
"""        # the released inner loop (one extractfile per child), restored in a scratch copy below


def shared_source_single_read(driver, tmp: Path) -> None:
    """OI-143: two children that share one source are staged from ONE read of each member. A second extractfile() on a gzip stream
    rewinds it and decompresses from the start (138 s against 6.9 s on the real tarball). The tarball is synthetic (incompressible
    members, so a rewind is a real decompress); the gzip stream's seeks are recorded and none may go backwards."""
    import gzip
    root = tmp / "shared_src"
    root.mkdir()
    child = make_case(root / "w35", control=fo_control())
    make_full(child, "0.01", 1)
    for name in ("w", "U", "p"):
        with open(child / "0.01" / name, "ab") as fh:
            fh.write(os.urandom(300_000))                  # past one 64 KiB / 1 MiB chunk: a member is read in several pieces
    make_frame(child, "0.0102")
    runs = root / "case-after-run-X" / "runs"
    shutil.copytree(child, runs / "W_35", dirs_exist_ok=True)
    tar = root / "case-after-run.tar.gz"
    with tarfile.open(tar, "w:gz") as tf:
        tf.add(root / "case-after-run-X", arcname="case-after-run-X")
    controls = root / "controls.json"
    controls.write_text(json.dumps({"children": [{"child_id": "W_35"}, {"child_id": "P1", "restart_source_child": "W_35"}, {"child_id": "P2", "restart_source_child": "W_35"}]}))

    def run(mod, children, dest):
        backward, orig = [], gzip.GzipFile.seek

        def seek(self, offset, whence=0):
            if whence == 0 and offset < self.tell():
                backward.append((self.tell(), offset))
            return orig(self, offset, whence)
        gzip.GzipFile.seek = seek
        try:
            rec = mod.extract_from_tarball(tar, children, dest, controls)
        finally:
            gzip.GzipFile.seek = orig
        return rec, backward

    def files(d):
        return {str(f.relative_to(d)): f.read_bytes() for f in sorted(d.rglob("*")) if f.is_file()}
    one, b1 = run(driver, ["P1"], root / "one")
    two, b2 = run(driver, ["P1", "P2"], root / "two")
    assert b1 == [] and b2 == [], (b1, b2)
    f1, f2a, f2b = files(root / "one" / "P1"), files(root / "two" / "P1"), files(root / "two" / "P2")
    assert f1 and "0.01/w" in f1 and len(f1["0.01/w"]) > 300_000 and not any(k.startswith("0.0102") for k in f1), sorted(f1)
    assert f2a == f1 and f2b == f1, "two children sharing a source must each get exactly what one child gets"
    assert two["members_extracted"] == 2 * one["members_extracted"] and two["children"] == {"P1": ["0.01"], "P2": ["0.01"]}, (one, two)
    print(f"  stages two children of one source from one read of each member: byte-equal to the one-child result ({len(f1)} files), no backward seek on the gzip stream")
    # the guard can fail: the released inner loop, restored in a scratch copy, must rewind and the test above must see it
    text = DRIVER.read_text()
    first, last = text.index("            outs = []\n"), text.index("            wanted += len(outs)\n") + len("            wanted += len(outs)\n")
    scratch_text = text[:first] + OLD_COPY_LOOP + text[last:]
    scratch = tmp / "driver_old_copy_loop.py"
    scratch.write_text(scratch_text)
    old = load(scratch, "restart_driver_old_copy_loop")
    rec, bad = run(old, ["P1", "P2"], root / "old")
    assert bad, "the released loop was expected to rewind the gzip stream; the test cannot fail"
    assert files(root / "old" / "P1") == f1                  # the old loop's bytes were right; only its cost was wrong
    print(f"  the released loop (scratch copy) rewinds the stream {len(bad)} times on the same fixture: the test above fails on it")


def probe_alias(driver, tmp: Path) -> None:
    root, tar, controls = probe_fixture(tmp, "ok")
    dest = root / "dest"
    rec = driver.extract_from_tarball(tar, ["W_RS_35"], dest, controls)
    assert rec["restart_sources"] == {"W_RS_35": "W_35"} and rec["children"] == {"W_RS_35": ["0.01"]}, rec
    assert (dest / "W_RS_35" / "0.01" / "w").is_file() and (dest / "W_RS_35" / "system" / "controlDict").is_file() and not (dest / "W_35").exists(), sorted(p.name for p in dest.iterdir())
    assert not (dest / "W_RS_35" / "0.0102").exists()        # the frame is not extracted
    print("  extracts a probe's source child under the probe's own name (W_35 -> W_RS_35), full writes and dictionaries only")
    both = driver.extract_from_tarball(tar, ["W_35", "W_RS_35"], root / "dest_both", controls)
    assert both["children"] == {"W_35": ["0.01"], "W_RS_35": ["0.01"]} and (root / "dest_both" / "W_35" / "0.01" / "w").is_file() and (root / "dest_both" / "W_RS_35" / "0.01" / "w").is_file(), both
    print("  extracts a child and its probe from one tarball (both names present)")
    plain = driver.extract_from_tarball(tar, ["W_35"], root / "dest_plain", controls)
    assert "restart_sources" not in plain and plain["children"] == {"W_35": ["0.01"]}, plain
    print("  a child with no restart_source_child extracts as before (no alias recorded)")
    # refusals
    for label, call, code, text in (
        ("a probe whose controls entry is missing (the tarball holds no W_RS_35)", lambda: driver.extract_from_tarball(tar, ["W_RS_35"], root / "d1", root / "no_such_controls.json"), 2, "W_RS_35"),
        ("a source child the tarball does not hold", lambda: driver.extract_from_tarball(tar, ["W_RS_35"], root / "d2", probe_fixture(tmp, "other", controls_extra={"restart_source_child": "SRC_ABSENT"})[2]), 2, "W_RS_35 (as SRC_ABSENT)"),
        ("a source child that is a path", lambda: driver.extract_from_tarball(tar, ["W_RS_35"], root / "d3", probe_fixture(tmp, "path", controls_extra={"restart_source_child": "../W_35"})[2]), 4, "not a child id"),
    ):
        try:
            call()
        except driver.RestartError as error:
            assert error.code == code and text in str(error), (label, error.code, str(error))
            print(f"  refuses  {label:<64} exit {error.code}")
        else:
            raise AssertionError(f"{label}: accepted")
    # restart_source_index: the stop step was derived from one write; another is refused
    def staged(label: str, want):
        r = tmp / f"idx_{label}"
        r.mkdir()
        case = make_case(r, control=fo_control(wall=wall_fo("1800"), step=step_fo()))
        (case / "child.json").write_text(json.dumps({"child_id": "W_RS_35", "restart_source_index": want}))
        return case
    srcdir = root / "dest" / "W_RS_35"
    assert driver.restart(staged("ok", 7), srcdir, False)["chosen"] == "0.01"
    print("  accepts  a probe whose restart_source_index equals the chosen write's uniform/time index")
    expect("restart_source_index 6 against a write at index 7", driver, 4, "restart_source_index 6", staged("lo", 6), source=srcdir)
    expect("restart_source_index True (a bool)", driver, 4, "restart_source_index True", staged("bool", True), source=srcdir)
    case = staged("inplace", 7)
    make_full(case, "0.01", 7)
    expect("a restart probe restarted in place", driver, 4, "in-place restart cannot be a restart probe", case)
    # S32 probes: a source that holds SEVERAL full writes (the old run's 0.0242 s and 0.04196 s) is restarted from the one the probe names, not from the latest
    two = tmp / "idx_two"
    two.mkdir()
    make_full(two, "0.006", 6)
    make_full(two, "0.01", 7)
    assert driver.restart(staged("two6", 6), two, False)["chosen"] == "0.006"
    assert driver.restart(staged("two7", 7), two, False)["chosen"] == "0.01"
    print("  accepts  a probe pinned to the EARLIER of two full writes (restart_source_index 6 -> 0.006) and to the later (7 -> 0.01)")
    expect("restart_source_index 8, no write at that index in a two-write source", driver, 4, "no full intact write with uniform/time index 8", staged("two8", 8), source=two)
    try:
        driver.restart(staged("twocli", 6), two, False, index=7)
    except driver.RestartError as error:
        assert error.code == 4 and "restart_source_index 6" in str(error) and "0.01" in str(error), error
        print(f"  refuses  {'--index 7 against a probe pinned to 6':<64} exit {error.code}")
    else:
        raise AssertionError("--index 7 against restart_source_index 6 was accepted")
    nokey = tmp / "idx_nokey"
    nokey.mkdir()
    case = make_case(nokey, control=fo_control(wall=wall_fo("1800"), step=step_fo()))
    (case / "child.json").write_text(json.dumps({"child_id": "W_RS_35"}))
    assert driver.restart(case, two, False)["chosen"] == "0.01"
    print("  accepts  a child that names no restart_source_index: the latest full write, as before")
    cut = tmp / "idx_cut"
    cut.mkdir()
    make_full(cut, "0.006", 6)
    make_full(cut, "0.01", 7)
    t6 = (cut / "0.006" / "p").read_text()
    (cut / "0.006" / "p").write_text(t6[: len(t6) // 2])
    expect("the pinned write (index 6) is cut off", driver, 4, "no full intact write with uniform/time index 6", staged("cut6", 6), source=cut)


def roundoff_pair(tmp: Path, name: str, session: str, regenerated: str, *, control: tuple[str, str] | None = None) -> tuple[Path, Path]:
    """(the regenerated case, the session's tree), differing in constant/phaseClotProperties (and, if given, in controlDict)."""
    case, src = rc_pair(tmp, f"ro_{name}", control[1] if control else CONTROL, control[0] if control else CONTROL)
    (case / "constant" / "phaseClotProperties").write_text(regenerated)
    (src / "constant" / "phaseClotProperties").write_text(session)
    return case, src


NORMAL = "FoamFile\n{\n    object phaseClotProperties;\n}\nnCorrectors2 2;\nlibs (\"libfoo2.so\");\ndaughterNormal (0.6626199 {cos});\nrate 5e-05;\n"


def roundoff_tolerance(driver_path: Path, tmp: Path) -> None:
    """OI-93 option (b): float tokens equal to 1e-14 relative are the same dictionary; every structural difference and every larger number is not."""
    def run(mod, label, session, regenerated, **kw):
        case, src = roundoff_pair(tmp, re.sub(r"\W+", "_", label)[:30], session, regenerated, **kw)
        try:
            rec = mod.restart(case, src, False)
        except mod.RestartError as error:
            assert error.code == 3 and "phaseClotProperties" in str(error), f"{label}: refused for the WRONG reason: {error}"
            return "refused"
        assert rec["dictionaries_differ_and_were_accepted"] == []
        return "accepted"

    ulp = 0.7489557207890021
    rows = (                                                    # (label, session text, regenerated text, accepted)
        ("OI-93: cos 41.5 deg ...21 vs ...22", NORMAL.replace("{cos}", "0.7489557207890022"), NORMAL.replace("{cos}", "0.7489557207890021"), True),
        ("OI-93, the other way round", NORMAL.replace("{cos}", "0.7489557207890021"), NORMAL.replace("{cos}", "0.7489557207890022"), True),
        ("1 ulp in an exponent form (5e-05)", NORMAL, NORMAL.replace("5e-05", "5.000000000000001e-05"), True),
        ("1e-12 relative on cos 41.5 deg", NORMAL.replace("{cos}", repr(ulp)), NORMAL.replace("{cos}", repr(ulp * (1 + 1e-12))), False),
        ("1e-13 relative (above the 1e-14 bound)", NORMAL.replace("{cos}", repr(ulp)), NORMAL.replace("{cos}", repr(ulp * (1 + 1e-13))), False),
        ("a changed keyword (daughterNormal)", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0.5").replace("daughterNormal", "daughterNormalX"), False),
        ("a digit inside an identifier (nCorrectors2 -> nCorrectors3)", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0.5").replace("nCorrectors2", "nCorrectors3"), False),
        ("a float-like tail of an identifier (kEps1.5 vs kEps1.5000000000000002)", NORMAL.replace("{cos}", "0.5") + "kEps1.5 1;\n", NORMAL.replace("{cos}", "0.5") + "kEps1.5000000000000002 1;\n", False),
        ("a digit inside a library name (libfoo2.so -> libfoo3.so)", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0.5").replace("libfoo2", "libfoo3"), False),
        ("an extra token", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0.5") + "sessionEdited 1;\n", False),
        ("zero against non-zero (rate 0 vs 1e-300)", NORMAL.replace("{cos}", "0.5").replace("5e-05", "0.0"), NORMAL.replace("{cos}", "0.5").replace("5e-05", "1e-300"), False),
        ("an integer differing in its last digit", NORMAL.replace("{cos}", "0.5") + "seed 12345678901234567;\n", NORMAL.replace("{cos}", "0.5") + "seed 12345678901234568;\n", False),
        ("a number against a word", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0.5").replace("5e-05", "off"), False),
        ("one number split in two (0.5 vs 0 5)", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0 5"), False),
    )
    driver_mod = load(driver_path, "restart_driver_ro")
    for label, session, regenerated, accept in rows:
        got = run(driver_mod, label, session, regenerated)
        assert got == ("accepted" if accept else "refused"), f"{label}: {got}, wanted {'accepted' if accept else 'refused'}"
        print(f"  {got:<8} {label}")
    case, src = roundoff_pair(tmp, "control", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0.5"),
                              control=(CONTROL.replace("endTime 0.04", "endTime 0.0400000000000000008"), CONTROL))
    assert driver_mod.restart(case, src, False)["chosen"] == "0.01"
    print("  accepted 1 ulp in controlDict endTime (0.04 vs 0.0400000000000000008)")
    case, src = roundoff_pair(tmp, "control_big", NORMAL.replace("{cos}", "0.5"), NORMAL.replace("{cos}", "0.5"),
                              control=(CONTROL.replace("endTime 0.04", "endTime 0.04000000000004"), CONTROL))
    expect("1e-12 relative in controlDict endTime", driver_mod, 3, "system/controlDict", case, source=src)
    # each guard deleted in a scratch copy: the matching fixture must then go the wrong way
    text = driver_path.read_text()
    for what, old, new, label in (
        ("the tolerance", "if not same_up_to_roundoff(ta, tb):", "if ta != tb:", "OI-93: cos 41.5 deg ...21 vs ...22"),
        ("the 1e-14 bound", "NUMBER_RTOL = 1e-14", "NUMBER_RTOL = 1e-11", "1e-12 relative on cos 41.5 deg"),
        ("the strict structure", "if ra != rb or len(na) != len(nb):", "if len(na) != len(nb):", "a changed keyword (daughterNormal)"),
        ("the identifier boundary", r"(?<![\w.])", "", "a float-like tail of an identifier (kEps1.5 vs kEps1.5000000000000002)"),
        ("the integer exactness", "if not any(c in x or c in y for c in \".eE\"):", "if False:", "an integer differing in its last digit"),
    ):
        assert text.count(old) == (2 if "boundary" in what else 1), f"the guard text for {what} moved: {old!r}"
        scratch = tmp / f"driver_ro_no_{what.replace(' ', '_')}.py"
        scratch.write_text(text.replace(old, new))
        mod = load(scratch, f"restart_driver_ro_no_{what.replace(' ', '_')}")
        (_l, session, regenerated, accept), = [r for r in rows if r[0] == label]
        got = run(mod, f"mutant {what}", session, regenerated)
        assert got == ("refused" if accept else "accepted"), f"without {what} the fixture went the right way ({got}): the test cannot fail"
        print(f"  can fail: without {what}, '{label}' goes the wrong way")


# S33 (case design 2026-11-18 section 4 item 2): a restart with a DECLARED difference, kind step_halved: exactly maxCo and maxDeltaT (controlDict, top level) and beAccuracyEpsilon
# (phaseClotProperties), none larger than the source's. With no kind, today's path.
HALVED_PROPS = "timeScale 1.0;\nbeAccuracyEpsilon 0.01;\n"
HALVED_TAIL = "maxCo 0.5;\nmaxDeltaT 5e-05;\n"


def halved_pair(tmp: Path, name: str, *, case_tail: str = HALVED_TAIL, case_props: str = HALVED_PROPS, src_tail: str = HALVED_TAIL, src_props: str = HALVED_PROPS,
                case_head: str = CONTROL, case_flux: str = FLUX_FO, spec: dict | None = None) -> tuple[Path, Path]:
    """(the regenerated case, the writing session's tree). The case's child.json is a restart probe of index 1, with `spec` added (restart_kind...)."""
    case, src = rc_pair(tmp, f"hv_{name}", fo_control(tail=src_tail), fo_control(tail=case_tail, head=case_head, flux=case_flux))
    (case / "constant" / "phaseClotProperties").write_text(case_props)
    (src / "constant" / "phaseClotProperties").write_text(src_props)
    (case / "child.json").write_text(json.dumps({"child_id": "X", "restart_source_index": 1, **(spec if spec is not None else {"restart_kind": "step_halved"})}))
    return case, src


def step_halved(driver, tmp: Path) -> None:
    ok_tail, ok_props = "maxCo 0.25;\nmaxDeltaT 2.5e-05;\n", "timeScale 1.0;\nbeAccuracyEpsilon 0.005;\n"
    case, src = halved_pair(tmp, "ok", case_tail=ok_tail, case_props=ok_props)
    rec = driver.restart(case, src, False)
    assert rec["chosen"] == "0.01" and rec["restart_kind"] == "step_halved" and rec["declared_differences"] == {
        "system/controlDict": {"maxCo": ["0.25", "0.5"], "maxDeltaT": ["2.5e-05", "5e-05"]}, "constant/phaseClotProperties": {"beAccuracyEpsilon": ["0.005", "0.01"]}}, rec
    print("  accepts  a step_halved restart that lowers exactly maxCo, maxDeltaT and beAccuracyEpsilon (the declared values are recorded)")
    for label, kw in (("maxDeltaT alone", dict(case_tail="maxCo 0.5;\nmaxDeltaT 2.5e-05;\n", case_props=HALVED_PROPS)),
                      ("beAccuracyEpsilon alone", dict(case_tail=HALVED_TAIL, case_props=ok_props)),
                      ("maxCo alone", dict(case_tail="maxCo 0.25;\nmaxDeltaT 5e-05;\n", case_props=HALVED_PROPS))):
        case, src = halved_pair(tmp, "one_" + label.split()[0], **kw)
        assert driver.restart(case, src, False)["chosen"] == "0.01", label
        print(f"  accepts  a step_halved restart that lowers {label}")
    fo_maxco = FLUX_FO.replace("fields          (phi);", "fields          (phi);\n        maxCo           0.1;")
    case, src = halved_pair(tmp, "fo_maxco", case_tail=ok_tail, case_props=ok_props, case_flux=fo_maxco)
    (src / "system" / "controlDict").write_text(fo_control(tail=HALVED_TAIL, flux=fo_maxco))
    assert driver.restart(case, src, False)["chosen"] == "0.01"
    print("  accepts  a step_halved restart whose function object also holds a maxCo (equal in both): only the top-level entry is the declared one")
    # the same pair with NO kind is today's path: refused
    case, src = halved_pair(tmp, "nokind", case_tail=ok_tail, case_props=ok_props, spec={})
    expect("the same lowered values with no restart_kind (today's path)", driver, 3, "system/controlDict", case, source=src)
    rows = (
        ("maxCo larger than the source's", dict(case_tail="maxCo 0.6;\nmaxDeltaT 2.5e-05;\n", case_props=ok_props), 3, "maxCo 0.6 of the restarted case is larger"),
        ("maxDeltaT larger than the source's", dict(case_tail="maxCo 0.25;\nmaxDeltaT 6e-05;\n", case_props=ok_props), 3, "maxDeltaT 6e-05 of the restarted case is larger"),
        ("beAccuracyEpsilon larger than the source's", dict(case_tail=ok_tail, case_props="timeScale 1.0;\nbeAccuracyEpsilon 0.02;\n"), 3, "beAccuracyEpsilon 0.02 of the restarted case is larger"),
        ("a fourth key differs (timeScale)", dict(case_tail=ok_tail, case_props="timeScale 0.5;\nbeAccuracyEpsilon 0.005;\n"), 3, "constant/phaseClotProperties"),
        ("a fourth key differs (controlDict endTime)", dict(case_tail=ok_tail, case_props=ok_props, case_head=CONTROL.replace("endTime 0.04;", "endTime 0.05;")), 3, "system/controlDict"),
        ("a fourth key differs (controlDict deltaT, LOWERED in both files)", dict(src_tail=HALVED_TAIL + "deltaT 5e-06;\n", case_tail=ok_tail + "deltaT 2.5e-06;\n", case_props=ok_props), 3, "system/controlDict"),
        # S33 fix round 16: the two rows below LOWER the value (a raised one would also be refused by the larger-value check, so a mask widened to the key would still be caught for the wrong reason)
        ("a fourth key differs (controlDict TOP-LEVEL writeInterval, LOWERED in the case)", dict(src_tail=HALVED_TAIL + "writeInterval 0.003;\n", case_tail=ok_tail + "writeInterval 0.0015;\n", case_props=ok_props), 3, "system/controlDict"),
        ("a fourth key differs (controlDict endTime, LOWERED in the case)", dict(case_tail=ok_tail, case_props=ok_props, case_head=CONTROL.replace("endTime 0.04;", "endTime 0.03;")), 3, "system/controlDict"),
        ("a window's interval differs (writeInterval)", dict(case_tail=ok_tail, case_props=ok_props, case_flux=FLUX_FO.replace("writeInterval   0.003;", "writeInterval   0.006;")), 3, "system/controlDict"),
        ("a window's start differs", dict(case_tail=ok_tail, case_props=ok_props, case_flux=FLUX_FO.replace("startTime       0;", "startTime       0.003;")), 3, "system/controlDict"),
        ("a maxCo inside a function object differs (not masked)", dict(case_tail=ok_tail, case_props=ok_props, case_flux=FLUX_FO.replace("fields          (phi);", "fields          (phi);\n        maxCo           0.1;")), 3, "system/controlDict"),
        ("the kind declares no difference", dict(), 3, "silently inert"),
        ("beAccuracyEpsilon is absent from the case (an entry present in one file only is not excused)", dict(case_tail=ok_tail, case_props="timeScale 1.0;\n"), 3, "constant/phaseClotProperties"),
    )
    for n_, (label, kw, code, text) in enumerate(rows):
        case, src = halved_pair(tmp, f"neg{n_}", **kw)
        expect(label, driver, code, text, case, source=src)
    for label, spec, code, text in (("an unknown kind", {"restart_kind": "double_halved"}, 4, "restart_kind 'double_halved'"),
                                    ("a kind with no restart_source_index", {"restart_kind": "step_halved", "restart_source_index": None}, 4, "silently inert")):
        case, src = halved_pair(tmp, "neg_" + label.split()[1], case_tail=ok_tail, case_props=ok_props, spec=spec)
        if spec.get("restart_source_index", 1) is None:
            (case / "child.json").write_text(json.dumps({"child_id": "X", "restart_kind": "step_halved"}))
        expect(label, driver, code, text, case, source=src)
    case, src = halved_pair(tmp, "inplace", case_tail=ok_tail, case_props=ok_props)
    make_full(case, "0.01", 1)
    expect("a kind restarted in place", driver, 4, "silently inert", case)


def guards_can_fail(tmp: Path) -> None:
    """Delete each guard in a scratch copy of the driver; the matching fixture must then be ACCEPTED."""
    text = DRIVER.read_text()
    edits = (
        ("the w requirement", 'FULL_WRITE_REQUIRED = ("w", "U", "p", "phiSkel", "uniform/time")', 'FULL_WRITE_REQUIRED = ("U", "p", "phiSkel", "uniform/time")'),
        ("the phiSkel requirement", 'FULL_WRITE_REQUIRED = ("w", "U", "p", "phiSkel", "uniform/time")', 'FULL_WRITE_REQUIRED = ("w", "U", "p", "uniform/time")'),
        ("the footer test", "if not tail or not FOOTER.match(tail[-1]):", "if False:"),
        ("the latestTime refusal", 'if re.search(r"(?m)^\\s*startFrom\\s+latestTime\\s*;", ctl):', "if False:"),
        ("the index match", "if kind == \"full\" and (index is None or step == index):", "if kind == \"full\":"),
        ("the sibling finished test", 'if not code.is_file() or code.read_text().strip() != "0":', "if False:"),
        ("the top-level start entry", "hits = [(off, line) for off, line in _top_level_lines(text)", "hits = [(off, line) for off, line in _all_lines(text)"),
        ("the top-level normalisation", "top = _top_level_lines(text)", "top = _all_lines(text)"),
        ("the run-control fixed-value test", ' or any(entries.get(k) != v for k, v in rule["fixed"].items())', ""),
        ("the run-control key-set test", 'not set(entries) <= set(rule["keys"]) or ', ""),
        ("the wall-budget stopTime exemption", 'edits.append((b["open"] + m.start(2), b["open"] + m.end(2), FREE_VALUE))', "pass"),
        ("the step-stop exemption", 'edits.append((start, end, ""))', "pass"),
        ("the function-object depth", 'fos = [b for b in blocks if b["depth"] == 1 and f["open"] < b["open"] < f["close"]]', 'fos = [b for b in blocks if f["open"] < b["open"] < f["close"]]'),
        ("the restart_source_index test", "if src == case or isinstance(want_index, bool) or not isinstance(want_index, int) or got_index != want_index:", "if False:"),
        ("the restart_source_index pin", "chosen, verdicts = choose(src, want_index if pinned else index)", "chosen, verdicts = choose(src, index)"),
        ("the restart_source_child alias", "src = named.get(c, c)", "src = c"),
        ("the step_halved larger-value check", "or va > vb:", "or False:"),
        ("the step_halved top-level mask", 'cand = [(off, line) for off, line in _top_level_lines(text)', 'cand = [(off, line) for off, line in _all_lines(text)'),
        ("the step_halved masking", "        ta = ta[:ea[0]] + KIND_FREE_VALUE + ta[ea[1]:]\n", "        pass\n"),
        ("the step_halved key list (widened to writeInterval)", '"system/controlDict": ("maxCo", "maxDeltaT")', '"system/controlDict": ("maxCo", "maxDeltaT", "deltaT")'),
        ("the step_halved inert-kind refusal", "if kind is not None and kind != BC_CHANGE_KIND and not clock_stop and not any(any(a != b for a, b in v.values()) for v in declared.values()):", "if False:"),
        ("the step_halved kind check", "if kind is not None and (kind not in RESTART_KINDS or src == case or (type(want_index) is not int and kind != \"continuation\")):", "if False:"),
    )
    for what, old, new in edits:
        assert text.count(old) == 1, f"the guard text for {what} moved: {old!r}"
        scratch = tmp / f"driver_no_{what.replace(' ', '_')}.py"
        scratch.write_text(text.replace(old, new) + (ALL_LINES if "_all_lines" in new else ""))
        mod = load(scratch, f"restart_driver_no_{what.replace(' ', '_')}")
        root = tmp / f"neg_{what.replace(' ', '_')}"
        root.mkdir()
        c = make_case(root)
        if what == "the w requirement":
            field(make_frame(c, "0.0002") / "phiSkel")            # a frame that holds everything but w (and uniform/time)
            rec = mod.choose(c)[0]
            assert rec.name == "0.0002"
        elif what == "the phiSkel requirement":
            d = make_full(c, "0.01", 1)
            (d / "phiSkel").unlink()                              # a write from a build before S25: no phiSkel
            assert mod.choose(c)[0].name == "0.01"
        elif what == "the footer test":
            d = make_full(c, "0.01", 1)
            t = (d / "p").read_text()
            (d / "p").write_text(t[: len(t) // 2])
            assert mod.choose(c)[0].name == "0.01"
        elif what == "the index match":
            for k in (5, 6, 7):
                make_full(c, f"0.00{k}", k)
            assert mod.choose(c, 6)[0].name == "0.007"          # asked for step 6, got the latest
        elif what == "the sibling finished test":
            runs, a_, b_ = rt1_fixture(root, "unfinished", finished=None)
            src, idx, sib = mod.sibling_source(b_, b_ / "child.json", runs)
            assert sib == "A" and idx == 42                      # an unfinished A is accepted as the source
        elif what == "the top-level start entry":
            (c / "system" / "controlDict").write_text(CONTROL_WINDOW_ONLY)
            make_full(c, "0.01", 1)
            mod.restart(c, None, True)                           # accepted: the window line was rewritten
            assert re.search(r"(?m)^\s+startTime\s+0\.01;", (c / "system" / "controlDict").read_text())
        elif what == "the top-level normalisation":
            (c / "system" / "controlDict").write_text(CONTROL_WINDOWED)
            src = root / "src"
            shutil.copytree(c, src)
            make_full(src, "0.01", 1)
            (src / "system" / "controlDict").write_text(CONTROL_WINDOWED.replace("        startTime 0;\n        endTime 0.04;",
                                                                                 "        startTime 0.003;\n        endTime 0.04;"))
            assert mod.restart(c, src, False)["chosen"] == "0.01"   # accepted: the window difference was normalised away
        elif what in ("the run-control fixed-value test", "the run-control key-set test", "the function-object depth"):
            base = fo_control()
            bad = {"the run-control fixed-value test": fo_control(wall=wall_fo("1800"), step=step_fo(action="noWriteNow")),
                   "the run-control key-set test": fo_control(wall=wall_fo("1800"), step=step_fo(extra="        writeFields     no;\n")),
                   "the function-object depth": fo_control(wall=wall_fo("1800"), flux=FLUX_FO.replace("        patch           inlet;\n", "        patch           inlet;\n" + step_fo().replace("\n", "\n    ").replace("    stopAfterStep", "        stopAfterStep", 1).rstrip(" ")))}[what]
            case, src = rc_pair(root, "mut", base, bad)
            assert mod.restart(case, src, False)["chosen"] == "0.01"     # accepted: a physics difference was treated as run control
        elif what in ("the wall-budget stopTime exemption", "the step-stop exemption"):
            case, src = rc_pair(root, "mut", fo_control(), fo_control(wall=wall_fo("1800"), step=step_fo()))
            try:
                mod.restart(case, src, False)
            except mod.RestartError as error:
                assert error.code == 3                     # the legitimate probe pair is refused: the exemption is what accepts it
            else:
                raise AssertionError("the probe pair was accepted without the stopTime exemption")
        elif what == "the restart_source_index test":
            r2, tar, controls = probe_fixture(root, "mut")
            mod.extract_from_tarball(tar, ["W_RS_35"], r2 / "dest", controls)
            case = make_case(r2 / "case", control=fo_control())
            (case / "child.json").write_text(json.dumps({"restart_source_index": True}))
            assert mod.restart(case, r2 / "dest" / "W_RS_35", False)["chosen"] == "0.01"     # accepted: a boolean index (the pin ignores it; only the guard refuses it)
        elif what == "the restart_source_index pin":
            two = root / "two"
            two.mkdir()
            make_full(two, "0.006", 6)
            make_full(two, "0.01", 7)
            (root / "pcase").mkdir()
            case = make_case(root / "pcase", control=fo_control(wall=wall_fo("1800"), step=step_fo()))
            (case / "child.json").write_text(json.dumps({"restart_source_index": 6}))
            try:
                mod.restart(case, two, False)
            except mod.RestartError:
                pass
            else:
                raise AssertionError("the probe pinned to the earlier write was accepted without the pin")                # the positive fixture must FAIL under this mutant
        elif what == "the restart_source_child alias":
            r2, tar, controls = probe_fixture(root, "mut")
            try:
                mod.extract_from_tarball(tar, ["W_RS_35"], r2 / "dest", controls)
            except mod.RestartError:
                pass
            else:
                raise AssertionError("the probe staged without the alias")                # the positive fixture must FAIL under this mutant
        elif what.startswith("the step_halved"):
            ok_tail, ok_props = "maxCo 0.25;\nmaxDeltaT 2.5e-05;\n", "timeScale 1.0;\nbeAccuracyEpsilon 0.005;\n"
            try:
                if what == "the step_halved larger-value check":
                    case, src = halved_pair(root, "big", case_tail="maxCo 0.6;\nmaxDeltaT 2.5e-05;\n", case_props=ok_props)
                    assert mod.restart(case, src, False)["chosen"] == "0.01"          # accepted: a LARGER maxCo
                elif what == "the step_halved top-level mask":
                    fo = FLUX_FO.replace("fields          (phi);", "fields          (phi);\n        maxCo           0.1;")
                    case, src = halved_pair(root, "fo", case_tail=ok_tail, case_props=ok_props, case_flux=fo)
                    (src / "system" / "controlDict").write_text(fo_control(tail=HALVED_TAIL, flux=fo))
                    mod.restart(case, src, False)                                      # the positive fixture must be REFUSED under this mutant
                elif what == "the step_halved masking":
                    case, src = halved_pair(root, "ok", case_tail=ok_tail, case_props=ok_props)
                    mod.restart(case, src, False)                                      # the positive fixture must be REFUSED under this mutant
                elif what == "the step_halved key list (widened to writeInterval)":
                    case, src = halved_pair(root, "wide", src_tail=HALVED_TAIL + "deltaT 5e-06;\n", case_tail=ok_tail + "deltaT 2.5e-06;\n", case_props=ok_props)
                    assert mod.restart(case, src, False)["chosen"] == "0.01"          # accepted: a fourth key (deltaT) was masked
                elif what == "the step_halved inert-kind refusal":
                    case, src = halved_pair(root, "inert")
                    assert mod.restart(case, src, False)["chosen"] == "0.01"          # accepted: a kind that lowers nothing
                else:
                    case, src = halved_pair(root, "noindex", case_tail=ok_tail, case_props=ok_props)
                    (case / "child.json").write_text(json.dumps({"child_id": "X", "restart_kind": "step_halved"}))
                    assert mod.restart(case, src, False)["chosen"] == "0.01"          # accepted: a kind with no restart_source_index
            except mod.RestartError:
                if what not in ("the step_halved top-level mask", "the step_halved masking"):
                    raise
            else:
                if what in ("the step_halved top-level mask", "the step_halved masking"):
                    raise AssertionError("the positive step_halved fixture was accepted without its guard")
        else:
            make_full(c, "0.01", 1)
            (c / "system" / "controlDict").write_text(CONTROL.replace("startFrom startTime;", "startFrom latestTime;"))
            assert mod.restart(c, None, False)["chosen"] == "0.01"
        print(f"  can fail: without {what}, the matching bad fixture is ACCEPTED")


def kind_guard_cases(gen) -> int:
    """S33: the generator's restart_kind rules (create_cases.restart_probe_refusal), each negative refused for ITS reason; returns how many were checked."""
    series = {"max_co": 0.5, "max_delta_t_s": 5e-05}
    src = {"child_id": "SRC", "series": "y_mca", "adhesive_strength_pa": 0.468, "be_accuracy_epsilon": 0.01, "max_delta_t_s": 5e-05, "end_time_s": 0.04845, "wall_budget_h": 9.72}
    good = {**src, "child_id": "B", "restart_source_child": "SRC", "restart_source_index": 1173, "restart_probe_steps": 220, "stop_after_step": 1393, "wall_budget_h": 1.5,
            "restart_kind": "step_halved", "be_accuracy_epsilon": 0.005, "max_co": 0.25, "max_delta_t_s": 2.5e-05}
    by_id = {"SRC": src, "B": good}

    def verdict(**kw):
        child = {**good, **kw}
        child = {k: v for k, v in child.items() if v is not None}
        try:
            gen.restart_probe_refusal(child, series, {**by_id, "B": child})
        except ValueError as error:
            return str(error)
        return None
    assert verdict() is None, verdict()
    print("  generator accepts a step_halved probe (be_accuracy_epsilon 0.005, max_co 0.25, max_delta_t_s 2.5e-05, 1.5 h)")
    rows = (("max_co larger than the source's", dict(max_co=0.6), "larger than its source's"),
            ("max_delta_t_s larger than the source's", dict(max_delta_t_s=6e-05), "larger than its source's"),
            ("be_accuracy_epsilon larger than the source's", dict(be_accuracy_epsilon=0.02), "larger than its source's"),
            ("a fourth key differs (adhesive_strength_pa)", dict(adhesive_strength_pa=0.4), "differs from its source SRC in ['adhesive_strength_pa']"),
            ("a fourth key differs (end_time_s)", dict(end_time_s=0.05), "differs from its source SRC in ['end_time_s']"),
            ("the kind lowers nothing", dict(be_accuracy_epsilon=0.01, max_co=None, max_delta_t_s=5e-05), "silently inert"),
            ("a wall backstop of 1.6 h", dict(wall_budget_h=1.6), "wall_budget_h in (0, 1.5]"),
            ("an unknown kind", dict(restart_kind="double_halved"), "restart_kind 'double_halved'"),
            ("max_co not positive", dict(max_co=0.0), "must be a positive number"),
            ("be_accuracy_epsilon named by the child only", dict(**{"be_accuracy_epsilon": 0.005}), None))
    n = 1
    for label, kw, want in rows:
        if want is None:
            continue
        msg = verdict(**kw)
        assert msg is not None and want in msg, (label, msg)
        print(f"  generator refuses {label}")
        n += 1
    no_kind = verdict(restart_kind=None, wall_budget_h=1.0)
    assert no_kind is not None and "max_co is read by a restart probe only under restart_kind" in no_kind, no_kind
    print("  generator refuses max_co on a probe with no restart_kind (today's rule)")
    nokind_wall = verdict(restart_kind=None, max_co=None, max_delta_t_s=5e-05, be_accuracy_epsilon=0.01)
    assert nokind_wall is not None and "wall_budget_h in (0, 1.0]" in nokind_wall, nokind_wall
    print("  generator keeps the 1.0 h backstop for a probe with no kind")
    lone = {**src, "child_id": "L", "restart_kind": "step_halved"}
    try:
        gen.restart_probe_refusal(lone, series, {"SRC": src, "L": lone})
    except ValueError as error:
        assert "read only by a restart probe" in str(error), error
    else:
        raise AssertionError("restart_kind on a child that is no restart probe was accepted")
    print("  generator refuses restart_kind on a child that is no restart probe")
    src_nokey = {k: v for k, v in src.items() if k != "be_accuracy_epsilon"}
    child = {**good}
    try:
        gen.restart_probe_refusal(child, series, {"SRC": src_nokey, "B": child})
    except ValueError as error:
        assert "named by the child or by its source" in str(error), error
    else:
        raise AssertionError("be_accuracy_epsilon named by the child only was accepted")
    print("  generator refuses be_accuracy_epsilon named by the child and not by its source")
    return n + 4


def generator_kind_mutants(tmp: Path) -> None:
    """Each guard of the kind deleted in an in-memory copy of the generator: its negative must then be ACCEPTED (the guard test fails)."""
    path = CASE_SCRIPTS / "create_cases.py"
    text = path.read_text()
    edits = (("the larger-than-source refusal", "        if mine > theirs:", "        if False:"),
             ("the inert-kind refusal", "    if not lower:\n        raise ValueError(f\"{cid}: restart_kind {kind} names no step key", "    if False:\n        raise ValueError(f\"{cid}: restart_kind {kind} names no step key"),
             ("the 1.5 h cap", 'return RESTART_KINDS.get(child.get(RESTART_KIND_KEY), {}).get("wall_budget_max_h", RESTART_PROBE_WALL_BUDGET_MAX_H)', "return 99.0"),
             ("the fourth-key refusal", "free = free | set(RESTART_KINDS[child[RESTART_KIND_KEY]][\"keys\"])", "free = free | set(child)"),
             ("the max_co-without-kind refusal", '    elif any(k in child for k in ("max_co",)):', "    elif False:"),
             ("the lone-kind refusal", "        if RESTART_KIND_KEY in child:\n            raise ValueError(f\"{child['child_id']}: {RESTART_KIND_KEY} is read only", "        if False:\n            raise ValueError(f\"{child['child_id']}: {RESTART_KIND_KEY} is read only"))
    for what, old, new in edits:
        assert text.count(old) == 1, f"the generator text for {what} moved: {old!r}"
        ns = {"__file__": str(path), "__name__": "create_cases_kind_mutant"}
        exec(compile(text.replace(old, new), str(path), "exec"), ns)
        class Ns:                                                  # attribute access on the exec'd namespace
            def __getattr__(self, k):
                return ns[k]
        try:
            kind_guard_cases(Ns())
        except AssertionError:
            print(f"  can fail: without {what}, the generator's negative is ACCEPTED")
        else:
            raise AssertionError(f"the generator's step_halved checks still passed without {what}")


def generator_guard(tmp: Path) -> None:
    gen = load(CASE_SCRIPTS / "create_cases.py", "create_cases_for_restart_check")
    ok = tmp / "ok_controlDict"
    ok.write_text(CONTROL)
    gen.restart_contract_refusal(ok, "x")
    for label, text, want in (
        ("startFrom latestTime", CONTROL.replace("startFrom startTime;", "startFrom latestTime;"), "startFrom ['latestTime']"),
        ("writePrecision 12", CONTROL.replace("writePrecision 17;", "writePrecision 12;"), "writePrecision ['12']"),
        ("no writePrecision", CONTROL.replace("writePrecision 17;\n", ""), "writePrecision []"),
    ):
        bad = tmp / "bad_controlDict"
        bad.write_text(text)
        try:
            gen.restart_contract_refusal(bad, "x")
        except ValueError as error:
            assert want in str(error), (label, str(error))
            print(f"  generator refuses a controlDict with {label}")
        else:
            raise AssertionError(f"the generator accepted a controlDict with {label}")


PRE_S34_LOG = "PHASE_CLOT_CONTENT_FCT time=0.001 activeFaces=3 limitedFaces=1 lambdaMin=0.5 negAfter=0 zeroFluxRule=exactZero partitionSumDevMax=0\n"      # an FCT line of a build before S34: no refHullOut
S34_FCT_LOG = PRE_S34_LOG.replace("exactZero", "exactZero refHullOut=0")                                                                              # the same line from an S34 build
FD_CONTROL = CONTROL + "adjustTimeStep no;\ndeltaT 5e-08;\n"


def s34_pair(root: Path, log: str | None, *, state_release: str | None = None, control: str = CONTROL) -> tuple[Path, Path]:
    """(the regenerated case, a source state with one full write whose log is `log`; None = no log; `state_release` = the text of a state_release.json)."""
    case = make_case(root / "a", control=control)
    src = make_case(root / "b")
    make_full(src, "0.01", 1)
    (src / "log.phaseClotAxisymmetricFluid").unlink()
    if log is not None:
        (src / "log.phaseClotAxisymmetricFluid").write_text(log)
    if state_release is not None:
        (src / "state_release.json").write_text(state_release)
    return case, src


def s34_expect(mod, label: str, want_code: int | None, want_text: str, case: Path, src: Path, **kw):
    """restart() of `case` from `src` under the module `mod`: refused with `want_code` for `want_text`, or (want_code None) accepted."""
    try:
        rec = mod.restart(case, src, False, **kw)
    except mod.RestartError as error:
        assert want_code is not None, f"{label}: refused ({error}) but must be accepted"
        assert error.code == want_code and want_text in str(error), f"{label}: exit {error.code} for the WRONG reason: {error}"
        return None
    assert want_code is None, f"{label}: ACCEPTED, must be refused (exit {want_code}, {want_text!r})"
    return rec


def s34_cases(mod, tmp: Path) -> None:
    """S34 design section 5 on every route a state can arrive by (verification 14 B6): the release is decided from the log the state carries; an undecided state is refused like a pre-S34 one; fixed_dt is the one exception;
    a sibling of this session is exempt. Each refusal is asserted for its own words, so a refusal for another reason fails here."""
    import io
    import tarfile
    n = [0]

    def root(name):
        n[0] += 1
        r = tmp / f"s34_{name}_{n[0]}"
        r.mkdir()
        return r
    # the directory path: a log with the marker decides S34 (accepted); a pre-S34 log refuses; no evidence refuses as undecided
    case, src = s34_pair(root("dir_s34"), S34_FCT_LOG)
    rec = s34_expect(mod, "directory, log with refHullOut=", None, "", case, src)
    assert rec["state_release"]["s34_marker"] is True, rec
    case, src = s34_pair(root("dir_cfg"), "PHASE_CLOT_S34_CONFIG damageThresholdStretch=1.5\n")
    s34_expect(mod, "directory, log with the constructor's config echo only (a clot-free run)", None, "", case, src)
    case, src = s34_pair(root("dir_pre"), PRE_S34_LOG)
    s34_expect(mod, "directory, a pre-S34 log", 4, "a release before S34", case, src)
    case, src = s34_pair(root("dir_none"), None)
    s34_expect(mod, "directory, no log and no record", 4, "cannot be decided", case, src)
    case, src = s34_pair(root("dir_badrec"), None, state_release='{"s34_marker": "yes"}')
    s34_expect(mod, "directory, a state_release.json with no boolean", 4, "holds no boolean s34_marker", case, src)
    case, src = s34_pair(root("dir_rec_true"), None, state_release='{"s34_marker": true}')
    s34_expect(mod, "directory, a state_release.json recording an S34 log", None, "", case, src)
    # a marker split by the scan's block boundary is found (1 MiB blocks)
    pad = b"x" * ((1 << 20) - 5)
    assert mod.scan_release(io.BytesIO(pad + b"PHASE_CLOT_S34_CONFIG a=1\n"))[0] is True, "a marker split across two blocks was missed"
    assert mod.scan_release(io.BytesIO(pad + b"PHASE_CLOT_S34_CONFI"))[0] is False
    # a state from the tarball path: with the log (marker or none) and WITHOUT the child's log
    for name, log, want_code, want_text in (("tar_s34", S34_FCT_LOG, None, ""), ("tar_pre", PRE_S34_LOG, 4, "a release before S34"), ("tar_nolog", None, 4, "cannot be decided")):
        r = root(name)
        case, src = s34_pair(r, log)
        pack = r / "pack" / "case-after-run-X" / "runs" / "childA"
        shutil.copytree(src, pack)
        tar = r / "case-after-run-X.tar.gz"
        with tarfile.open(tar, "w:gz") as tf:
            tf.add(r / "pack" / "case-after-run-X", arcname="case-after-run-X")
        mod.extract_from_tarball(tar, ["childA"], r / "out")
        assert (r / "out" / "childA" / "state_release.json").is_file() == (log is not None), name
        s34_expect(mod, f"tarball child, {name}", want_code, want_text, case, r / "out" / "childA")
    # fixed_dt, the one exception: admitted from a pre-S34 log and from a state of unknown release; a lone kind is not
    for name, log in (("fd_pre", PRE_S34_LOG), ("fd_none", None)):
        case, src = s34_pair(root(name), log, control=FD_CONTROL)
        (src / "system" / "controlDict").write_text(CONTROL + "adjustTimeStep yes;\ndeltaT 1e-06;\n")
        (case / "child.json").write_text(json.dumps({"child_id": "SYN_FD", "restart_kind": "fixed_dt", "fixed_delta_t_s": 5e-08, "restart_source_index": 1}))
        s34_expect(mod, f"fixed_dt from {name}", None, "", case, src)
        (case / "child.json").write_text(json.dumps({"child_id": "X", "restart_kind": "step_halved", "restart_source_index": 1}))
        s34_expect(mod, f"step_halved from {name}", 4, "restart_kind fixed_dt", case, src)
    # a fixed_dt child that DECLARES restart_state_release "s34" (SYN_RD / SYN_RD2 / SYN_RD3, readers of SYN_FD's returned S34 write) has no exemption: the markers are required (probe rev. 3, R3.5 row 12)
    declared = {"child_id": "SYN_RD", "restart_kind": "fixed_dt", "fixed_delta_t_s": 5e-08, "restart_source_index": 1, "restart_state_release": "s34"}
    for name, log, code, text, over in (("fd_decl_s34", S34_FCT_LOG, None, "", {}), ("fd_decl_pre", PRE_S34_LOG, 4, "child.json declares restart_state_release 's34'", {}),
                                        ("fd_decl_none", None, 4, "child.json declares restart_state_release 's34'", {}), ("fd_decl_bad", S34_FCT_LOG, 4, "must be one of ['s34', 's33']", {"restart_state_release": "s35"})):
        case, src = s34_pair(root(name), log, control=FD_CONTROL)
        (src / "system" / "controlDict").write_text(CONTROL + "adjustTimeStep yes;\ndeltaT 1e-06;\n")
        (case / "child.json").write_text(json.dumps({**declared, **over}))
        s34_expect(mod, f"fixed_dt declaring s34, {name}", code, text, case, src)
    # restart_state_release "s33" (S37 run 1, the 3373 pair): the copied start of the source session, admitted only under adaptive_dt and only on the proof of the source session's restart.json (PROVENANCE_FILE)
    ADAPTIVE = CONTROL + "adjustTimeStep yes;\ndeltaT 5e-07;\n"      # the child's own initial step; the source's differs (1e-06), so the kind is not inert
    s33_child = {"child_id": "SYN_FREE_3373", "restart_kind": "adaptive_dt", "restart_source_index": 1, "restart_state_release": "s33"}

    def s33_fixture(name, *, record=None, child=None, edit=None):
        case, src = s34_pair(root(name), PRE_S34_LOG, control=ADAPTIVE)
        (src / "system" / "controlDict").write_text(CONTROL + "adjustTimeStep yes;\ndeltaT 1e-06;\n")
        chosen = src / "0.01"
        sha = {str(f.relative_to(chosen)): mod._hash_file(f) for f in sorted(chosen.rglob("*")) if f.is_file()}
        rec = {"chosen": "0.01", "chosen_index": 1, "state_release": {"s34_marker": False}, "sha256": sha, **(record or {})}
        (src / mod.PROVENANCE_FILE).write_text(json.dumps({k: v for k, v in rec.items() if v is not ...}))
        (case / "child.json").write_text(json.dumps({**s33_child, **(child or {})}))
        if edit:
            edit(src, chosen)
        return case, src
    case, src = s33_fixture("s33_ok")
    rec = s34_expect(mod, "s33: the copied start, proven by the source's restart.json", None, "", case, src)
    assert rec["state_release"]["s33_proof"]["files_equal"] == rec["state_release"]["s33_proof"]["files_hashed"] > 0, rec
    case, src = s33_fixture("s33_magSqrU", edit=lambda s, c: field(c / "magSqrU"))
    s34_expect(mod, "s33: the stock magSqrU extra is allowed", None, "", case, src)
    case, src = s33_fixture("s33_fixed", child={"restart_kind": "fixed_dt", "fixed_delta_t_s": 5e-08})
    (case / "system" / "controlDict").write_text(FD_CONTROL)
    s34_expect(mod, "s33 under fixed_dt", 4, "read only under restart_kind adaptive_dt", case, src)
    case, src = s33_fixture("s33_noprov", edit=lambda s, c: (s / mod.PROVENANCE_FILE).unlink())
    s34_expect(mod, "s33 without the source session's record", 4, "cannot be proven", case, src)
    case, src = s33_fixture("s33_index", record={"chosen_index": 2})
    s34_expect(mod, "s33 on another write than the source session restarted from", 4, "not its copied start", case, src)
    case, src = s33_fixture("s33_marker", record={"state_release": {"s34_marker": True}})
    s34_expect(mod, "s33 on a state the record shows S34-written", 4, "not s34_marker false", case, src)
    case, src = s33_fixture("s33_nosha", record={"sha256": {}})
    s34_expect(mod, "s33 with no digests", 4, "holds no sha256 digests", case, src)
    case, src = s33_fixture("s33_flip", edit=lambda s, c: field(c / "w", "internalField uniform 1;"))
    s34_expect(mod, "s33 with a byte of the copy changed", 4, "w differs", case, src)
    case, src = s33_fixture("s33_stray", edit=lambda s, c: field(c / "stray"))
    s34_expect(mod, "s33 with a file the record does not hash", 4, "files its record does not hash: ['stray']", case, src)
    case, src = s33_fixture("s33_s34decl", child={"restart_state_release": "s34"})
    s34_expect(mod, "s34 declared on the source session's copied start", 4, "declare s33 under restart_kind adaptive_dt", case, src)
    # a sibling of this session (RT-1's B) is its own package's run: no log is not undecided there
    runs, a_, b_ = rt1_fixture(root("sib"), "nolog")
    (a_ / "log.phaseClotAxisymmetricFluid").unlink()
    src_, idx, sib = mod.sibling_source(b_, b_ / "child.json", runs)
    assert mod.restart(b_, src_, False, index=idx, sibling=sib)["chosen"] == "0.0042"


def s34_release(driver, tmp: Path) -> None:
    s34_cases(driver, tmp)
    print("  directory: a log with refHullOut= or the config echo restarts; a pre-S34 log is refused (exit 4); NO log and no record is refused as undecided (exit 4); a malformed record is refused")
    print("  tarball: with an S34 log restarts; with a pre-S34 log refused; WITHOUT the child's log refused as undecided; a marker split across scan blocks is found")
    print("  restart_state_release s33 (the copied start): admitted only under adaptive_dt, on the source session's restart.json (chosen write, s34_marker false, every digest equal, no unhashed file); each of those refused (exit 4); s34 declared on that copied start is refused")
    print("  fixed_dt restarts from a pre-S34 log and from an undecided state; step_halved does not; a fixed_dt child declaring restart_state_release s34 needs the markers (pre-S34, undecided and a bad value are exit 4); a sibling of this session needs no log")


def s34_mutants(tmp: Path) -> None:
    """Each S34 guard deleted in a scratch copy of the driver: s34_cases must then FAIL (the negatives are ACCEPTED, or the positive refused)."""
    text = DRIVER.read_text()
    edits = (("the undecided-state refusal", "    if rel is None:\n        raise RestartError(4, f\"{src}: the release of this state cannot be decided", "    if rel is None:\n        return None\n    if rel is None:\n        raise RestartError(4, f\"{src}: the release of this state cannot be decided"),
             ("the pre-S34 refusal", "    if rel.get(\"s34_marker\") is not True:", "    if False:"),
             ("the fixed_dt exemption", "    if kind in S34_ALLOWED_KINDS and declared is None:\n        return rel", "    if False:\n        return rel"),
             ("the log read", "    log = src / STATE_LOG\n", "    log = src / 'no-such-log'\n"),
             ("the sibling exemption", "release = s34_state_refusal(src, kind, declared_release, want_index) if sibling is None else None", "release = s34_state_refusal(src, kind, declared_release, want_index)"),
             ("the declared-release lift of the exemption", "    if kind in S34_ALLOWED_KINDS and declared is None:\n        return rel", "    if kind in S34_ALLOWED_KINDS:\n        return rel"),
             ("the declared-value check", "    if declared is not None and declared not in STATE_RELEASE_VALUES:", "    if False:"),
             ("the block-boundary overlap", "        tail = buf[-keep:]", "        tail = b\"\""),
             ("the record's boolean test", "not isinstance(rel.get(\"s34_marker\"), bool)", "False"),
             ("the s33 kind check", '    if kind != "adaptive_dt":\n        raise RestartError(4, f"{src}: restart_state_release s33 is read', '    if False:\n        raise RestartError(4, f"{src}: restart_state_release s33 is read'),
             ("the s33 unmarked-state test", 'rel.get("s34_marker") is not False', 'False'),
             ("the s33 digest comparison", "elif _hash_file(f) != digest:", "elif False:"),
             ("the s33 stray-file refusal", "    if bad or stray:", "    if bad:"),
             ("the s33 chosen-write test", 'if rec.get("chosen") != chosen.name or rec.get("chosen_index") != index:', "if False:"),
             ("the s34-on-a-copied-start refusal", '    if declared == "s34" and type(index) is int:', "    if False:"),
             ("the second marker", 'S34_LOG_MARKERS = (b"PHASE_CLOT_S34_CONFIG", b"refHullOut=")', 'S34_LOG_MARKERS = (b"refHullOut=",)'))
    for what, old, new in edits:
        assert text.count(old) == 1, f"the S34 guard text for {what} moved: {old!r}"
        scratch = tmp / f"driver_s34_no_{what.replace(' ', '_')}.py"
        scratch.write_text(text.replace(old, new))
        mod = load(scratch, f"restart_driver_s34_no_{what.replace(' ', '_')}")
        scratch_root = tmp / f"m_{what.replace(' ', '_')}"
        scratch_root.mkdir()
        try:
            s34_cases(mod, scratch_root)
        except (AssertionError, mod.RestartError) as failure:          # a refused positive fixture raises RestartError, an accepted negative AssertionError
            print(f"  can fail: without {what}, the S34 release cases fail: {str(failure)[:110]!r}")
        else:
            raise AssertionError(f"the S34 release cases still passed without {what}")


# F3 of research/investigations/20261119-1411-case-fork-tip-tear/16-verification-fork-probe-close.md: the fixed_dt rules by BEHAVIOUR. A fixed_dt child (the shape the generator writes: `adjustTimeStep no; deltaT <dt>`
# below an adaptive-dt block of maxCo / maxDeltaT / a write schedule) is restarted from a minimal synthetic source; each rule is one accepted fixture and the refused fixture that differs from it in that one thing.
FDR_DIFFERS = "in system/controlDict"      # the refusal's own words for a dictionary that differs from the source's


def fdr_tail(*, ats: str | None = "no", dt: str | None = "5e-08", **over: str) -> str:
    """The adaptive-dt block of a child, in the generator's order: the declaration (ats/dt; None drops the entry) between the step bounds and the write schedule; `over` replaces any other key's value."""
    k = {"maxCo": "0.3", "maxDeltaT": "5e-05", "writeControl": "adjustableRunTime", "writeInterval": "0.001", "purgeWrite": "0", **over}
    decl = (f"adjustTimeStep {ats};\n" if ats is not None else "") + (f"deltaT {dt};\n" if dt is not None else "")
    return f"maxCo {k['maxCo']};\nmaxDeltaT {k['maxDeltaT']};\n{decl}writeControl {k['writeControl']};\nwriteInterval {k['writeInterval']};\npurgeWrite {k['purgeWrite']};\n"


FDR_SRC_TAIL = fdr_tail(ats="yes", dt="1e-06")      # the source's own free step


def fdr_warmup(mod, label: str, tmp: Path, want_code: int | None, want_text: str, tail: str, *, dt=5e-08, head: str = CONTROL):
    """The WARM-UP: a restart probe of another session's write (source index 1); `head` is the case's controlDict head (the source's is CONTROL). Returns the record when accepted."""
    root = tmp / f"fdr_w_{len(list(tmp.iterdir()))}"
    root.mkdir()
    case, src = make_case(root / "a", control=head + tail), make_case(root / "b", control=CONTROL + FDR_SRC_TAIL)
    make_full(src, "0.01", 1)
    (case / "child.json").write_text(json.dumps({"child_id": "SYN_FD", "restart_kind": "fixed_dt", "fixed_delta_t_s": dt, "restart_source_index": 1}))
    return s34_expect(mod, f"fixed_dt warm-up, {label}", want_code, want_text, case, src)


def fdr_reader(mod, label: str, tmp: Path, want_code: int | None, want_text: str, tail: str, *, dt=2e-08):
    """A READING child (probe rev. 3): a tarball restart of the warm-up's returned write (restart_source_index 1), child.json write_every_step true and restart_state_release s34, so the source carries the S34 markers.
    The source's own controlDict is the warm-up's (fdr_tail(): `adjustTimeStep no`, deltaT 5e-08). Returns the record when accepted."""
    root = tmp / f"fdr_r_{len(list(tmp.iterdir()))}"
    root.mkdir()
    case, src = s34_pair(root, S34_FCT_LOG, control=CONTROL + tail)
    (src / "system" / "controlDict").write_text(CONTROL + fdr_tail())
    (case / "child.json").write_text(json.dumps({"child_id": "SYN_RD", "restart_kind": "fixed_dt", "fixed_delta_t_s": dt, "restart_source_index": 1, "write_every_step": True, "restart_state_release": "s34"}))
    return s34_expect(mod, f"fixed_dt reader, {label}", want_code, want_text, case, src)


def fixed_dt_cases(mod, tmp: Path) -> None:
    """Each fixed_dt rule of restart(): the declaration (adjustTimeStep no, deltaT = child.json), the keys the kind frees (the declaration only; the write schedule too for a reader, told by child.json write_every_step), and nothing else."""
    # the declaration: the free step, a missing entry, a wrong or missing deltaT
    rec = fdr_warmup(mod, "declared", tmp, None, "", fdr_tail())
    assert rec["restart_kind"] == "fixed_dt" and "fixed_dt_reading" not in rec, rec
    assert set(rec["declared_differences"]["system/controlDict"]) == {"adjustTimeStep", "deltaT", "endTime"}, rec["declared_differences"]       # the warm-up frees these three keys and no others
    # S41 Stage 0 (report 07): a warm-up's endTime lies (steps + 1..2) dt past its source's, so endTime is freed (create_cases fixed_dt_end_refusal holds its value)
    rec = fdr_warmup(mod, "endTime 0.0400256 against the source's 0.04", tmp, None, "", fdr_tail(), head=CONTROL.replace("endTime 0.04;", "endTime 0.0400256;"))
    assert rec["declared_differences"]["system/controlDict"]["endTime"] == ["0.0400256", "0.04"], rec["declared_differences"]
    fdr_warmup(mod, "adjustTimeStep yes", tmp, 3, "needs `adjustTimeStep no`", fdr_tail(ats="yes"))
    fdr_warmup(mod, "no adjustTimeStep entry", tmp, 3, "needs `adjustTimeStep no`", fdr_tail(ats=None))
    fdr_warmup(mod, "deltaT 5e-07 for child.json 5e-08", tmp, 3, "needs deltaT = child.json fixed_delta_t_s", fdr_tail(dt="5e-07"))
    fdr_warmup(mod, "no deltaT entry", tmp, 3, "needs deltaT = child.json fixed_delta_t_s", fdr_tail(dt=None))
    fdr_warmup(mod, "child.json 5e-07 for deltaT 5e-08", tmp, 3, "needs deltaT = child.json fixed_delta_t_s", fdr_tail(), dt=5e-07)
    # the warm-up frees the declaration only: every other key, the write schedule and the step bounds included, is a difference from the source
    for key, val in (("maxCo", "0.15"), ("maxDeltaT", "2.5e-05"), ("writeInterval", "1"), ("writeControl", "timeStep"), ("purgeWrite", "10")):
        fdr_warmup(mod, f"{key} {val} differs from the source", tmp, 3, FDR_DIFFERS, fdr_tail(**{key: val}))
    # a reader frees the write schedule too, and still nothing else (its own step 2e-08 against the warm-up's 5e-08)
    rtail = lambda **kw: fdr_tail(**{"dt": "2e-08", **kw})
    rec = fdr_reader(mod, "write schedule and step differ", tmp, None, "", rtail(writeControl="timeStep", writeInterval="1", purgeWrite="10"))
    assert rec["fixed_dt_reading"] is True and set(rec["declared_differences"]["system/controlDict"]) == {"adjustTimeStep", "deltaT", "endTime", "writeControl", "writeInterval", "purgeWrite"}, rec
    for key, val in (("writeControl", "timeStep"), ("writeInterval", "1"), ("purgeWrite", "10")):          # each schedule key alone is freed
        fdr_reader(mod, f"only {key} differs", tmp, None, "", rtail(**{key: val}))
    for key, val in (("maxCo", "0.15"), ("maxDeltaT", "2.5e-05")):
        fdr_reader(mod, f"{key} {val} differs from the warm-up", tmp, 3, FDR_DIFFERS, rtail(writeInterval="1", **{key: val}))
    fdr_reader(mod, "adjustTimeStep yes", tmp, 3, "needs `adjustTimeStep no`", rtail(ats="yes"))
    fdr_reader(mod, "deltaT 5e-07 for child.json 2e-08", tmp, 3, "needs deltaT = child.json fixed_delta_t_s", rtail(dt="5e-07"))
    # a reader at the warm-up's own dt (SYN_RD): the write keys alone are what the kind masks
    rec = fdr_reader(mod, "SYN_RD at the warm-up's dt", tmp, None, "", fdr_tail(writeControl="timeStep", writeInterval="1", purgeWrite="10"), dt=5e-08)
    assert set(k for k, v in rec["declared_differences"]["system/controlDict"].items() if v[0] != v[1]) == {"writeControl", "writeInterval", "purgeWrite"}, rec["declared_differences"]


def fixed_dt_mutants(tmp: Path) -> None:
    """Each fixed_dt rule deleted in a scratch copy of the driver (the anchors are unique): fixed_dt_cases must then FAIL."""
    text = DRIVER.read_text()
    edits = (("the adjustTimeStep no requirement", '    if ats is None or ats[2] != "no":', "    if False:"),
             ("the deltaT = child.json requirement", "    if got is None or got != float(dt):", "    if False:"),
             ("the maxCo difference (reader masks it)", '("writeControl", "writeInterval", "purgeWrite")}}', '("writeControl", "writeInterval", "purgeWrite", "maxCo")}}'),
             ("the maxDeltaT difference (fixed_dt masks it)", '"fixed_dt": {"system/controlDict": ("adjustTimeStep", "deltaT", "endTime")},', '"fixed_dt": {"system/controlDict": ("adjustTimeStep", "deltaT", "endTime", "maxDeltaT")},'),
             ("the endTime mask (S41 Stage 0)", '"fixed_dt": {"system/controlDict": ("adjustTimeStep", "deltaT", "endTime")},', '"fixed_dt": {"system/controlDict": ("adjustTimeStep", "deltaT")},'),
             ("the warm-up/reader split", 'reading = kind == "fixed_dt" and reading_child', 'reading = kind == "fixed_dt"'))
    for what, old, new in edits:
        assert text.count(old) == 1, f"the fixed_dt rule text for {what} moved: {old!r}"
        name = what.replace(" ", "_").replace("/", "_").replace("=", "")
        scratch = tmp / f"driver_fd_no_{name}.py"
        scratch.write_text(text.replace(old, new))
        mod = load(scratch, f"restart_driver_fd_no_{name}")
        scratch_root = tmp / f"mfd_{name}"
        scratch_root.mkdir()
        try:
            fixed_dt_cases(mod, scratch_root)
        except (AssertionError, mod.RestartError) as failure:
            print(f"  can fail: without {what}, the fixed_dt cases fail: {str(failure)[:110]!r}")
        else:
            raise AssertionError(f"the fixed_dt cases still passed without {what}")


# S41 W86_S41C (report 07b): restart_kind continuation restarts another session's END write and runs on to a later endTime, under its own writeInterval and its own movieSet*/beSet* windows.
def cont_control(end: str, wi: str, windows: dict, *, extra_obj: str = "", top: str = "") -> str:
    """A wide child's controlDict: endTime, writeInterval and the write sets {prefix: [(start, end, interval), ...]} in create_cases' writeObjects shape."""
    fo = "".join(f"    {p}Set{k}\n    {{\n        type writeObjects;\n        libs {LIBS};\n        objects (w U{extra_obj if p == 'movie' else ''});\n        writeOption autoWrite;\n"
                 f"        writeControl adjustableRunTime;\n        writeInterval {iv};\n        startTime {a};\n        endTime {b};\n    }}\n"
                 for p, wins in windows.items() for k, (a, b, iv) in enumerate(wins))
    return CONTROL.replace("endTime 0.04;", f"endTime {end};") + f"writeInterval {wi};\n{top}functions\n{{\n{fo}}}\n"


CONT_SRC = cont_control("0.02155", "0.0215", {"movie": [("0", "0.0187", "0.0011"), ("0.01935", "0.0215", "0.00215")], "be": [("0", "0.0121", "0.0121")]})     # W86_S41
CONT_CASE_WINDOWS = {"movie": [("0", "0.0484", "0.0011")], "be": [("0", "0.0484", "0.0121")]}                                                                    # W86_S41C = MCA_W86's


def cont_pair(mod, label: str, tmp: Path, want_code: int | None, want_text: str, *, case_control: str | None = None, write: str = "0.0215", child: dict | None = None):
    root = tmp / f"cont_{len(list(tmp.iterdir()))}"
    root.mkdir()
    case, src = make_case(root / "a", control=case_control or cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS)), make_case(root / "b", control=CONT_SRC)
    make_full(src, write, 1)
    if child is not False:
        (case / "child.json").write_text(json.dumps(child or {"child_id": "SYN_C", "restart_kind": "continuation"}))
    return s34_expect(mod, f"continuation, {label}", want_code, want_text, case, src)


def continuation_cases(mod, tmp: Path) -> None:
    rec = cont_pair(mod, "W86_S41C from W86_S41's 0.0215 write", tmp, None, "")
    got = rec["declared_differences"]["system/controlDict"]
    assert rec["chosen"] == "0.0215" and set(got) == {"endTime", "writeInterval", "functions/(movie|be)Set*"}, got
    assert got["functions/(movie|be)Set*"][0] == "be [0, 0.0484, 0.0121]; movie [0, 0.0484, 0.0011]", got
    cont_pair(mod, "a movie set writes one field more", tmp, 3, "differ beyond their windows", case_control=cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS, extra_obj=" p"))
    cont_pair(mod, "no be set", tmp, 3, "differ beyond their windows", case_control=cont_control("0.04845", "0.0242", {"movie": CONT_CASE_WINDOWS["movie"]}))
    cont_pair(mod, "another top-level key (maxCo)", tmp, 3, "in system/controlDict", case_control=cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS, top="maxCo 0.15;\n"))
    cont_pair(mod, "the source stopped at 0.0121 (not its last scheduled write 0.0215)", tmp, 4, "not the source session's last scheduled write", write="0.0121")
    cont_pair(mod, "naming restart_source_index", tmp, 4, "names restart_source_index", child={"child_id": "SYN_C", "restart_kind": "continuation", "restart_source_index": 1})
    cont_pair(mod, "no kind: the windows stay a difference", tmp, 3, "in system/controlDict", child=False)
    print("  continuation: W86_S41C's shape is accepted (endTime, writeInterval, windows declared); an extra or missing write set, another key, a source short of its end, an index, and the same windows with no kind are refused")


def continuation_mutants(tmp: Path) -> None:
    """Each continuation rule deleted in a scratch copy of the driver: continuation_cases must then FAIL."""
    text = DRIVER.read_text()
    edits = (("the window mask", '    if kind in ("continuation", BC_CHANGE_KIND) and rel == "system/controlDict":\n        ta, tb, more = _mask_write_windows(ta, tb)', '    if False:\n        ta, tb, more = _mask_write_windows(ta, tb)'),
             ("the equal-objects rule", "    if set(fa) != set(fb) or any(len(fa[p] | fb[p]) != 1 for p in fa):", "    if False:"),
             ("the last-scheduled-write rule", "        if _last is None or not math.isclose(float(chosen.name), _last, rel_tol=CONTINUATION_TIME_RTOL, abs_tol=0.0):", "        if _last is None:"))
    for what, old, new in edits:
        assert text.count(old) == 1, f"the continuation rule text for {what} moved: {old!r}"
        name = what.replace(" ", "_").replace("-", "_")
        scratch = tmp / f"driver_cont_no_{name}.py"
        scratch.write_text(text.replace(old, new))
        mod = load(scratch, f"restart_driver_cont_no_{name}")
        root = tmp / f"mcont_{name}"
        root.mkdir()
        try:
            continuation_cases(mod, root)
        except (AssertionError, mod.RestartError) as failure:
            print(f"  can fail: without {what}, the continuation cases fail: {str(failure)[:110]!r}")
        else:
            raise AssertionError(f"the continuation cases still passed without {what}")


# S50 restart probe (design 2026-12-15-S50 rev. 2.2 D-b (0); OI-160 D10): restart_kind tear_layer, an INDEXED restart that frees the run control (as a continuation) and, on the option arm only, a case-only
# `tearLayerWidth` equal to child.json tear_layer_width_m. Fixture: CONT_SRC's 0.0215 write at index 1, a later end and the case's own windows.
def tl_pair(mod, label: str, tmp: Path, want_code: int | None, want_text: str, *, child: dict | None = None, case_props: str = "timeScale 1.0;\n", src_props: str = "timeScale 1.0;\n"):
    root = tmp / f"tl_{len(list(tmp.iterdir()))}"
    root.mkdir()
    case, src = make_case(root / "a", control=cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS)), make_case(root / "b", control=CONT_SRC)
    (case / "constant" / "phaseClotProperties").write_text(case_props)
    (src / "constant" / "phaseClotProperties").write_text(src_props)
    make_full(src, "0.0215", 1)
    (case / "child.json").write_text(json.dumps(child or {"child_id": "SYN_TL", "restart_kind": "tear_layer", "restart_source_index": 1}))
    return s34_expect(mod, f"tear_layer, {label}", want_code, want_text, case, src)


def tear_layer_cases(mod, tmp: Path) -> None:
    opt = {"child_id": "SYN_TLW", "restart_kind": "tear_layer", "restart_source_index": 1, "tear_layer_width_m": 4.2e-07}
    w = "timeScale 1.0;\ntearLayerWidth 4.2e-07;\n"
    rec = tl_pair(mod, "the control arm: run control only", tmp, None, "")
    got = rec["declared_differences"]
    assert set(got) == {"system/controlDict"} and set(got["system/controlDict"]) == {"endTime", "writeInterval", "functions/(movie|be)Set*"}, got
    rec = tl_pair(mod, "the option arm: tearLayerWidth case-only, equal to child.json", tmp, None, "", child=opt, case_props=w)
    assert rec["declared_differences"]["constant/phaseClotProperties"] == {"tearLayerWidth": ["4.2e-07", "<absent>"]}, rec["declared_differences"]
    tl_pair(mod, "a width in the case, none in child.json", tmp, 3, "names no tear_layer_width_m", case_props=w)
    tl_pair(mod, "child.json names a width the case lacks", tmp, 3, "needs exactly one `tearLayerWidth", child=opt)
    tl_pair(mod, "the case's width is not child.json's", tmp, 3, "needs exactly one `tearLayerWidth", child={**opt, "tear_layer_width_m": 4.47e-07}, case_props=w)
    tl_pair(mod, "a width in the source too", tmp, 3, "tearLayerWidth in the source", child=opt, case_props=w, src_props=w)
    tl_pair(mod, "another phaseClotProperties entry", tmp, 3, "constant/phaseClotProperties", child=opt, case_props=w + "networkViscosityTau 2;\n")
    tl_pair(mod, "no index (the kind is an indexed restart)", tmp, 4, "must be one of", child={"child_id": "SYN_TL", "restart_kind": "tear_layer"})
    print("  tear_layer: the control arm (run control only) and the option arm (case-only tearLayerWidth = child.json's) are accepted; a width in the case only, a missing or different case width, "
          "a width in the source, another entry and a missing index are refused")


def tear_layer_mutants(tmp: Path) -> None:
    """Each tear_layer rule deleted in a scratch copy of the driver: tear_layer_cases must then FAIL."""
    text = DRIVER.read_text()
    edits = (("the width mask", "    if kind == TEAR_LAYER_KIND:\n        ta, tb, more = _mask_tear_layer(rel, ta, tb, probe or {})", "    if False:\n        ta, tb, more = _mask_tear_layer(rel, ta, tb, probe or {})"),
             ("the source/no-key refusal", "    if re.search(r\"\\btearLayerWidth\\b\", tb) or (w is None and re.search(r\"\\btearLayerWidth\\b\", ta)):", "    if False:"),
             ("the value tie", "        ok = type(w) is float and math.isfinite(w) and w > 0 and ea is not None and float(ea[2]) == w", "        ok = ea is not None"),
             ("the probe hand-on", '"s48_arm", TEAR_LAYER_KIND) or', '"s48_arm") or'))
    for what, old, new in edits:
        assert text.count(old) == 1, f"the tear_layer rule text for {what} moved: {old!r}"
        name = what.replace(" ", "_").replace("/", "_").replace("-", "_")
        scratch = tmp / f"driver_tl_no_{name}.py"
        scratch.write_text(text.replace(old, new))
        mod = load(scratch, f"restart_driver_tl_no_{name}")
        root = tmp / f"mtl_{name}"
        root.mkdir()
        try:
            tear_layer_cases(mod, root)
        except (AssertionError, mod.RestartError) as failure:
            print(f"  can fail: without {what}, the tear_layer cases fail: {str(failure)[:110]!r}")
        else:
            raise AssertionError(f"the tear_layer cases still passed without {what}")


# BATCH 105 W86_CAX (design research/designs/2026-12-02-case-b105-w86-followups.md sec. 4 items 1-2 and 4): a continuation of a source that stopped on its WALL CLOCK. The fixture's log has the shape of the end of run 20261202-044825's
# (log lines 235269-235272: `stopAtClockTime(timeIndex=1951): stopping now after writing`, the Courant and deltaT lines, then ONE step `Time = 0.04350573652s`, which is the write the stop made).
CS_STOP, CS_INDEX = "0.04350573652", 1952


def cs_log(*, stop_line: bool = True, steps_after: int = 1, last: str = CS_STOP, filler: int = 0, stop_text: str = "stopAtClockTime(timeIndex=1951): stopping now after writing") -> str:
    """The end of a clock-stopped log; `filler` bytes of step rows before it (a real log is 61 MB, the driver reads its last MiB); steps_after Time rows follow the stop line, the last at `last`."""
    rows = "".join(f"Time = {t}s\nPHASE_CLOT_DT step={k} time={t}\n\n" for k, t in ((1950, "0.04349882374"), (1951, "0.04350228013")))
    after = "".join(f"Courant Number mean: 0.0152078 max: 0.4967705\ndeltaT = 3.4563879715847519e-06\nTime = {t}s\nPHASE_CLOT_DT step={1952 + k} time={t}\n\n" for k, t in enumerate(([f"0.0435{k}" for k in range(steps_after - 1)] + [last]) if steps_after else []))
    return ("PHASE_CLOT_S34_CONFIG damageThresholdStretch=1.5 damageThresholdLaw=valanisLandelTrilinear\n" + ("PHASE_CLOT_DT step=0 time=0 pad\n" * (filler // 33)) + rows
            + (stop_text + "\n" if stop_line else "") + after + "ExecutionTime = 34498.018706 s  ClockTime = 35024 s\n\nEnd\n")


CS_CHILD = {"child_id": "SYN_CX", "restart_kind": "continuation", "restart_source_clock_stop": True, "write_plan": {"start_time_s": float(CS_STOP)}}


def cs_pair(tmp: Path, label: str, *, log: str | None = None, child: dict | None = None, full=((CS_STOP, CS_INDEX),), case_control: str | None = None, evidence_file: bool = False):
    """(the regenerated case, the source): the source's dictionaries ARE the case's (the continuation finishes its source's own horizon), its full writes `full`, its log `log` (or clock_stop.json + state_release.json when evidence_file)."""
    root = tmp / f"cs_{len(list(tmp.iterdir()))}_{label}"
    root.mkdir()
    control = cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS)
    case, src = make_case(root / "a", control=case_control or control), make_case(root / "b", control=control)
    for name, idx in full:
        make_full(src, name, idx)
    text = cs_log() if log is None else log
    if evidence_file:
        (src / "log.phaseClotAxisymmetricFluid").unlink()
        mod = load(DRIVER, "restart_driver_cs_evidence")
        (src / "clock_stop.json").write_text(json.dumps(mod.clock_stop_evidence(text.encode())))
        (src / "state_release.json").write_text(json.dumps({"log": "log.phaseClotAxisymmetricFluid", "s34_marker": True, "markers": [], "bytes_scanned": 0}))
    else:
        (src / "log.phaseClotAxisymmetricFluid").write_text(text)
    if child is not False:
        (case / "child.json").write_text(json.dumps(CS_CHILD if child is None else child))
    return case, src


def clock_stop_cases(mod, tmp: Path) -> None:
    case, src = cs_pair(tmp, "ok")
    rec = s34_expect(mod, "clock stop, the stop write on the log's own evidence", None, "", case, src)
    assert rec["chosen"] == CS_STOP and rec["chosen_index"] == CS_INDEX and rec["restart_kind"] == "continuation", rec
    assert rec["clock_stop"] == {"stop_line": True, "steps_after_stop": 1, "last_time": float(CS_STOP), "tail_bytes": rec["clock_stop"]["tail_bytes"]}, rec["clock_stop"]
    assert {k: v for k, v in rec["declared_differences"]["system/controlDict"].items() if k in ("endTime", "writeInterval")} == {"endTime": ["0.04845", "0.04845"], "writeInterval": ["0.0242", "0.0242"]}, "the child finishes its source's own horizon: nothing is declared different"
    print(f"  clock stop: accepted from {rec['chosen']} (index {rec['chosen_index']}): the log's stop line, one step after it at {CS_STOP}, nothing later, the write the child is priced from; no dictionary differs")
    case, src = cs_pair(tmp, "file", evidence_file=True)
    s34_expect(mod, "clock stop, the evidence read from the extraction's clock_stop.json", None, "", case, src)
    case, src = cs_pair(tmp, "filler", log=cs_log(filler=3 << 20))
    rec = s34_expect(mod, "clock stop, a log of 3 MiB (only its last MiB is read)", None, "", case, src)
    assert rec["clock_stop"]["tail_bytes"] <= mod.CLOCK_STOP_TAIL_BYTES, rec["clock_stop"]
    # the negatives: each fires for its own words
    case, src = cs_pair(tmp, "nokey", child={"child_id": "SYN_CX", "restart_kind": "continuation"})
    s34_expect(mod, "continuation WITHOUT the key: a stop write is not a scheduled write", 4, "not the source session's last scheduled write", case, src)
    case, src = cs_pair(tmp, "nostop", log=cs_log(stop_line=False, steps_after=0))
    s34_expect(mod, "the key on a source whose log has no stopAtClockTime line", 4, "no `stopAtClockTime(...): stopping now after writing` line", case, src)
    case, src = cs_pair(tmp, "notstop", log=cs_log(stop_text="stopAtClockTime(timeIndex=1951): wall clock limit armed, not stopping"))
    s34_expect(mod, "the key on a log whose stopAtClockTime line is not 'stopping now after writing' (a line that begins like the stop is not the stop)", 4, "no `stopAtClockTime(...): stopping now after writing` line", case, src)
    case, src = cs_pair(tmp, "stoptail", log=cs_log(stop_text="stopAtClockTime(timeIndex=1951): stopping now after writing nothing"))
    s34_expect(mod, "the key on a stop line with text after 'writing' (the line is matched whole)", 4, "no `stopAtClockTime(...): stopping now after writing` line", case, src)
    case, src = cs_pair(tmp, "twosteps", log=cs_log(steps_after=2))
    s34_expect(mod, "the key on a log with two steps after the stop line", 4, "2 steps after its stopAtClockTime line", case, src)
    case, src = cs_pair(tmp, "notlast", full=(("0.0242", 957),))
    s34_expect(mod, "the key on a write that is not the log's last step (the stop write is absent)", 4, "not the log's last step", case, src)
    case, src = cs_pair(tmp, "later", full=((CS_STOP, CS_INDEX), ("0.0484", 2300)))
    s34_expect(mod, "the key with a LATER full write present, the stop write pinned by its index", 4, "a later full write exists", case, src, index=CS_INDEX)
    case, src = cs_pair(tmp, "notkind", child={"child_id": "SYN_CX", "restart_source_clock_stop": True, "write_plan": {"start_time_s": float(CS_STOP)}})
    s34_expect(mod, "the key on a child that is not a continuation", 4, "silently inert", case, src)
    case, src = cs_pair(tmp, "movie", case_control=cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS, extra_obj=" thetaNetRef"))
    s34_expect(mod, "the key on a source whose movie set differs (a field the source did not write)", 3, "differ beyond their windows", case, src)
    case, src = cs_pair(tmp, "priced", child={**CS_CHILD, "write_plan": {"start_time_s": 0.0242}})
    s34_expect(mod, "the key on a write other than the one the child is priced from", 4, "not the write the child is priced from", case, src)
    case, src = cs_pair(tmp, "noevidence")
    (src / "log.phaseClotAxisymmetricFluid").unlink()
    s34_expect(mod, "the key on a source carrying neither the log nor clock_stop.json", 4, "carries neither", case, src)
    print("  clock stop: the key without the stop line, with two steps after it, on a write that is not the log's last, with a later full write, on a non-continuation, on a source with another movie set, on a write other than the priced one, and with no evidence is each refused for its own words")


def clock_stop_extract(driver, tmp: Path) -> None:
    """extract_from_tarball keeps the last MiB of a source's log for a child that names the key, and only for it: the record next to the extracted child is clock_stop_evidence of that tail, and restart() accepts from it."""
    root = tmp / "cs_extract"
    root.mkdir()
    src = make_case(root / "src", control=cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS))
    make_full(src, CS_STOP, CS_INDEX)
    (src / "log.phaseClotAxisymmetricFluid").write_text(cs_log(filler=2 << 20))
    shutil.copytree(src, root / "tar" / "case-after-run-X" / "runs" / "SRC", dirs_exist_ok=True)
    tar = root / "case-after-run.tar.gz"
    with tarfile.open(tar, "w:gz") as tf:
        tf.add(root / "tar" / "case-after-run-X", arcname="case-after-run-X")
    controls = root / "controls.json"
    controls.write_text(json.dumps({"children": [{"child_id": "SRC"}, {"child_id": "CX", "restart_source_child": "SRC", "restart_kind": "continuation", "restart_source_clock_stop": True},
                                                 {"child_id": "CY", "restart_source_child": "SRC", "restart_kind": "continuation"}]}))
    rec = driver.extract_from_tarball(tar, ["CX", "CY"], root / "dest", controls)
    ev = json.loads((root / "dest" / "CX" / driver.CLOCK_STOP_FILE).read_text())
    assert ev["stop_line"] is True and ev["steps_after_stop"] == 1 and ev["last_time"] == float(CS_STOP) and not (root / "dest" / "CY" / driver.CLOCK_STOP_FILE).exists(), (ev, rec.get("clock_stop"))
    assert (root / "dest" / "CX" / "state_release.json").is_file() and sorted(rec["clock_stop"]) == ["CX"], rec
    case = make_case(root / "case", control=cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS))
    (case / "child.json").write_text(json.dumps(CS_CHILD))
    out = s34_expect(driver, "clock stop, extracted from a tarball whose log is 2 MiB", None, "", case, root / "dest" / "CX")
    assert out["chosen"] == CS_STOP, out
    print(f"  clock stop: extract_from_tarball wrote {driver.CLOCK_STOP_FILE} for the child that names the key only ({ev}); restart() accepted from it")


def clock_stop_mutants(tmp: Path) -> None:
    """Each clock-stop rule deleted in a scratch copy of the driver: clock_stop_cases (or the extraction test) must then FAIL."""
    text = DRIVER.read_text()
    edits = (("the stop-line rule", '    if not ev["stop_line"]:', "    if False:"),
             ("the one-step rule", '    if ev["steps_after_stop"] != 1 or ev["last_time"] is None:', "    if False:"),
             ("the log's-last-step rule", '    if not math.isclose(float(chosen.name), ev["last_time"], rel_tol=CONTINUATION_TIME_RTOL, abs_tol=0.0):', "    if False:"),
             ("the later-write rule", "    if later:\n", "    if False:\n"),
             ("the priced-write rule", "    if not isinstance(start_time, (int, float)) or isinstance(start_time, bool) or not math.isclose(", "    if False and not math.isclose("),
             ("the no-evidence rule", "    if ev is None:\n", "    if False:\n"),
             ("the inert-key rule", "    if clock_stop is not None and (clock_stop is not True or kind != \"continuation\" or src == case):", "    if False:"),
             ("the switch to the stop-write rule", "    if kind == \"continuation\" and clock_stop:\n", "    if False:\n"),
             ("the exemption from the inert-kind rule", "        if kind is not None and kind != BC_CHANGE_KIND and not clock_stop and not any(", "        if kind is not None and kind != BC_CHANGE_KIND and not any("),
             # Sapelo2: the clock alternative of CLOCK_STOP_LINE; the sigStopAtWriteNow alternative follows its `|`.
             ("the stop line's wording (only its first word matched)", 'rb"(?m)^stopAtClockTime\\(timeIndex=\\d+\\): stopping now after writing[ \\t]*\\r?$|', 'rb"(?m)^stopAtClockTime|'),
             ("the stop line's end (anything may follow 'writing')", ' stopping now after writing[ \\t]*\\r?$|', ' stopping now after writing|'),
             ("the tail kept at extraction", "                if hit.group(1) in clock_src:\n", "                if False:\n"))
    for what, old, new in edits:
        assert text.count(old) == 1, f"the clock-stop rule text for {what} moved: {old!r}"
        name = what.replace(" ", "_").replace("-", "_").replace("'", "")
        scratch = tmp / f"driver_cs_no_{name}.py"
        scratch.write_text(text.replace(old, new))
        mod = load(scratch, f"restart_driver_cs_no_{name}")
        root = tmp / f"mcs_{name}"
        root.mkdir()
        try:
            clock_stop_cases(mod, root)
            clock_stop_extract(mod, root)
        except (AssertionError, mod.RestartError, KeyError, FileNotFoundError, TypeError) as failure:
            print(f"  can fail: without {what}, the clock-stop cases fail: {str(failure)[:110]!r}")
        else:
            raise AssertionError(f"the clock-stop cases still passed without {what}")


def stage_restart_s34(tmp: Path) -> None:
    """The runner's stage_restart (the session's start, minute 3) applies S34 section 5 per child before Allrun does (verification 14 B6): a source whose release is pre-S34 or cannot be decided from what it carries is refused unless the child's
    restart_kind is fixed_dt. Run through the runner's own function and SYNTHETIC controls by role (SYN_FD is a fixed_dt child restarting SYN_BASE; SYN_BASE has no kind; SYN_RD is a fixed_dt reader declaring s34). Each negative asserts its own words; the guard is then deleted in a scratch copy of the runner."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import check_notebook_batch_selector as nbsel
    runner_text = nbsel.RUNNER.read_text()
    guard = "            driver.s34_state_refusal(source / child, kinds[child], declared[child], indexes[child])"
    assert runner_text.count(guard) == 1, "the runner's S34 line moved"
    # the controls are SYNTHETIC, by role (no live child needs these kinds): a copy of the driver beside its own constant/mainCaseControls.json, which is where the driver reads them
    sc = tmp / "s34_roles"
    (sc / "scripts").mkdir(parents=True)
    (sc / "constant").mkdir()
    driver_path = sc / "scripts" / "restart_driver.py"
    shutil.copyfile(CASE_SCRIPTS / "restart_driver.py", driver_path)
    (sc / "constant" / "mainCaseControls.json").write_text(json.dumps({"children": [
        {"child_id": "SYN_BASE"},
        {"child_id": "SYN_FD", "restart_kind": "fixed_dt", "restart_source_child": "SYN_BASE", "restart_source_index": 3373},
        {"child_id": "SYN_RD", "restart_kind": "fixed_dt", "restart_source_child": "SYN_FD", "restart_source_index": 3948, "restart_state_release": "s34"}]}))
    ns = nbsel.runner_namespace()
    mutant = {"__name__": "runner_without_s34", "__file__": str(nbsel.RUNNER)}
    exec(compile(runner_text.replace(guard, "            pass"), str(nbsel.RUNNER), "exec"), mutant)
    mutant_decl = {"__name__": "runner_without_declared", "__file__": str(nbsel.RUNNER)}          # the declaration of the release is not passed on: the reader's exemption returns
    exec(compile(runner_text.replace(guard, "            driver.s34_state_refusal(source / child, kinds[child])"), str(nbsel.RUNNER), "exec"), mutant_decl)
    n = [0]

    def source(log: str | None, as_tarball: bool, child: str = "SYN_BASE", index: int = 1):
        """a source of `child` with one full write at 0.01 and the log `log` (None: no log); a directory <d>/<child> or a case-after-run tarball of it."""
        n[0] += 1
        r = tmp / f"stage34_{n[0]}"
        pack = r / "case-after-run-X" / "runs" / child
        pack.mkdir(parents=True)
        make_full(pack, "0.01", index)
        (pack / "log.phaseClotAxisymmetricFluid").unlink()
        if log is not None:
            (pack / "log.phaseClotAxisymmetricFluid").write_text(log)
        if not as_tarball:
            return r / "case-after-run-X" / "runs", r / "dest"
        tar = r / "case-after-run-X.tar.gz"
        with tarfile.open(tar, "w:gz") as tf:
            tf.add(r / "case-after-run-X", arcname="case-after-run-X")
        return tar, r / "dest"

    def stage(namespace, restart_from, dest, children):
        return namespace["stage_restart"](str(restart_from), children, driver_path, dest)

    def refused(namespace, label, restart_from, dest, children, want):
        try:
            stage(namespace, restart_from, dest, children)
        except RuntimeError as error:
            assert want in str(error), f"{label}: refused for the WRONG reason: {error}"
            return
        raise AssertionError(f"{label}: ACCEPTED, must be refused ({want!r})")
    drv = load(driver_path, "restart_driver_kinds")
    assert drv.restart_kinds(["SYN_FD", "SYN_RD", "SYN_BASE"]) == {"SYN_FD": "fixed_dt", "SYN_RD": "fixed_dt", "SYN_BASE": None}, drv.restart_kinds(["SYN_FD", "SYN_RD", "SYN_BASE"])
    broken = tmp / "controls_broken.json"
    broken.write_text("{not json")
    assert drv.restart_kinds(["SYN_FD"], broken) == {"SYN_FD": None}      # an unreadable controls file is the strictest reading: no exempt kind
    saved = os.environ.get("AM2020_RESTART_FROM")
    try:
        for as_tar, where in ((False, "directory"), (True, "tarball")):
            src_, dest = source(S34_FCT_LOG, as_tar)
            assert stage(ns, src_, dest, ["SYN_BASE"])["chosen"] == {"SYN_BASE": "0.01"}, where
            src_, dest = source(PRE_S34_LOG, as_tar)
            refused(ns, f"{where}, a pre-S34 log, SYN_BASE (no kind)", src_, dest, ["SYN_BASE"], "a release before S34")
            src_, dest = source(None, as_tar)
            refused(ns, f"{where}, NO log, SYN_BASE (no kind)", src_, dest, ["SYN_BASE"], "cannot be decided")
            fd_child = "SYN_BASE" if as_tar else "SYN_FD"        # a tarball is read under the child's restart_source_child (SYN_BASE); a directory is laid out by the REQUESTED child
            src_, dest = source(PRE_S34_LOG, as_tar, fd_child, 3373)
            assert stage(ns, src_, dest, ["SYN_FD"])["chosen"] == {"SYN_FD": "0.01"}, where                # fixed_dt, no declaration: the exception
            src_, dest = source(None, as_tar, fd_child, 3373)
            assert stage(ns, src_, dest, ["SYN_FD"])["chosen"] == {"SYN_FD": "0.01"}, where                # fixed_dt from a state of unknown release
            rd_child = "SYN_FD" if as_tar else "SYN_RD"          # the reader SYN_RD restarts from the tarball's SYN_FD write (restart_source_child); a directory is laid out by the requested child
            src_, dest = source(S34_FCT_LOG, as_tar, rd_child, 3948)
            assert stage(ns, src_, dest, ["SYN_RD"])["chosen"] == {"SYN_RD": "0.01"}, where                 # SYN_RD declares restart_state_release s34: an S34 state is admitted
            src_, dest = source(PRE_S34_LOG, as_tar, rd_child, 3948)
            refused(ns, f"{where}, a pre-S34 log, SYN_RD (declares s34)", src_, dest, ["SYN_RD"], "declares restart_state_release 's34'")
            src_, dest = source(None, as_tar, rd_child, 3948)
            refused(ns, f"{where}, NO log, SYN_RD (declares s34)", src_, dest, ["SYN_RD"], "declares restart_state_release 's34'")
        # the guard deleted in a scratch copy of the runner: the undecided and the pre-S34 state are then ACCEPTED at the session's start
        for log, label in ((None, "undecided"), (PRE_S34_LOG, "pre-S34")):
            src_, dest = source(log, False)
            assert stage(mutant, src_, dest, ["SYN_BASE"])["chosen"] == {"SYN_BASE": "0.01"}, label
            print(f"  can fail: without the runner's S34 line a {label} directory is ACCEPTED at the session's start")
        for log, label in ((None, "undecided"), (PRE_S34_LOG, "pre-S34")):
            src_, dest = source(log, False, "SYN_RD", 3948)
            assert stage(mutant_decl, src_, dest, ["SYN_RD"])["chosen"] == {"SYN_RD": "0.01"}, label
            print(f"  can fail: without the declaration passed on, a {label} state is ACCEPTED for SYN_RD at the session's start")
    finally:
        if saved is None:
            os.environ.pop("AM2020_RESTART_FROM", None)
        else:
            os.environ["AM2020_RESTART_FROM"] = saved
    print("  stage_restart (the session's start): a directory or a tarball whose log is pre-S34, or that carries no log, is refused for SYN_BASE (no kind); the fixed_dt warm-up SYN_FD is admitted from both, and its reader SYN_RD (declares restart_state_release s34) is admitted only from a state whose log carries the S34 markers")


# BATCH 111 (docket 20261210-1008-he-three-outcomes DESIGN section 4): a CONTINUATION's later session is the S45 resume of its OWN earlier session. extract_from_tarball reads a tarball that holds runs/<child> (and not the source's run) as that resume and marks
# the extracted directory RESUME_FILE; restart() then drops the kind and restarts from the newest full write under EQUAL dictionaries.
RS_WRITE = "0.0300"      # a backup's write: not a multiple of the 0.0242 writeInterval, so the scheduled-write rule would refuse it


def resume_cases(mod, tmp: Path) -> None:
    ctl = cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS)
    child = {"child_id": "SYN_C", "restart_kind": "continuation"}

    def pair(label, mark, want_code, want_text, src_control=None, write=RS_WRITE):
        root = tmp / f"rs_{len(list(tmp.iterdir()))}"
        root.mkdir()
        case, src = make_case(root / "a", control=ctl), make_case(root / "b", control=src_control or ctl)
        make_full(src, write, 7)
        (case / "child.json").write_text(json.dumps(child))
        if mark:
            (src / mod.RESUME_FILE).write_text("{}\n")
        (src / "log.phaseClotAxisymmetricFluid").write_text(cs_log())
        return s34_expect(mod, f"resume of a continuation, {label}", want_code, want_text, case, src)

    rec = pair("marked, equal dictionaries, an off-schedule write", True, None, "")
    assert rec["chosen"] == RS_WRITE and rec["resume_of_continuation"] is True and "restart_kind" not in rec, rec
    pair("NOT marked: the same off-schedule write is not the source's last scheduled write", False, 4, "not the source session's last scheduled write")
    pair("marked, a dictionary differs (maxCo)", True, 3, "in system/controlDict", src_control=cont_control("0.04845", "0.0242", CONT_CASE_WINDOWS, top="maxCo 0.15;\n"))
    pair("marked, the write is at the end (nothing to run)", True, 4, "not before endTime", write="0.04845")
    root = tmp / "rs_extract"
    root.mkdir()
    for name, run in (("own", "CX"), ("source", "SRC")):
        src = make_case(root / f"src_{name}", control=ctl)
        make_full(src, RS_WRITE, 7)
        (src / "log.phaseClotAxisymmetricFluid").write_text(cs_log())
        shutil.copytree(src, root / name / "case-after-run-X" / "runs" / run)
        tar = root / f"{name}.tar.gz"
        with tarfile.open(tar, "w:gz") as tf:
            tf.add(root / name / "case-after-run-X", arcname="case-after-run-X")
    shutil.copytree(root / "own" / "case-after-run-X" / "runs" / "CX", root / "source" / "case-after-run-X" / "runs" / "CX")      # a tarball that holds BOTH runs: the source's wins (a stray own run is not a resume)
    with tarfile.open(root / "both.tar.gz", "w:gz") as tf:
        tf.add(root / "source" / "case-after-run-X", arcname="case-after-run-X")
    controls = root / "controls.json"
    controls.write_text(json.dumps({"children": [{"child_id": "SRC"}, {"child_id": "CX", "restart_source_child": "SRC", "restart_kind": "continuation"}]}))
    both = mod.extract_from_tarball(root / "both.tar.gz", ["CX"], root / "d_both", controls)
    assert not (root / "d_both" / "CX" / mod.RESUME_FILE).exists() and both["restart_sources"] == {"CX": "SRC"}, both
    own = mod.extract_from_tarball(root / "own.tar.gz", ["CX"], root / "d_own", controls)
    assert (root / "d_own" / "CX" / mod.RESUME_FILE).is_file() and "restart_sources" not in own, own
    first = mod.extract_from_tarball(root / "source.tar.gz", ["CX"], root / "d_first", controls)
    assert not (root / "d_first" / "CX" / mod.RESUME_FILE).exists() and first["restart_sources"] == {"CX": "SRC"}, first
    print("  resume of a continuation: a marked own-run source restarts from an off-schedule write under equal dictionaries; unmarked, with a differing dictionary or at the end it is refused; extraction marks only a tarball that holds the child's OWN run")


def branch_resume_cases(mod, tmp: Path) -> None:
    """Exercise both the runner's checkpoint reader and Allrun's restart driver."""
    runner = load(CASE_SCRIPTS / "run_main_case_colab.py", "branch_runner")
    key = {"source": "zip", "package_sha256": "branch-test"}
    control = cont_control("0.0968", "0.0242", CONT_CASE_WINDOWS)
    name = "W86_M22_F"
    root = tmp / "branch_resume"
    src = make_case(root / "previous", control=control).rename(root / "previous" / name)
    write = make_full(src, "0.0726", 4128)
    checkpoint = root / "checkpoint"
    checkpoint.mkdir()
    (checkpoint / "checkpoint.json").write_text(json.dumps({"build_key": key}))
    tar = checkpoint / "state-1.tar.gz"
    runner.pack_state(src, CASE_SCRIPTS.parent.name, write, tar)
    (checkpoint / (tar.name + ".sha256")).write_text(runner.sha256(tar) + "\n")
    dest = root / "staged"
    previous = os.environ.get("AM2020_RESTART_FROM")
    try:
        stage = runner.stage_restart(str(checkpoint), [name], DRIVER, dest, build_key=key, resume=True)
    finally:
        if previous is None:
            os.environ.pop("AM2020_RESTART_FROM", None)
        else:
            os.environ["AM2020_RESTART_FROM"] = previous
    assert stage["chosen"] == {name: "0.0726"}, stage
    case = make_case(root / "next", control=control)
    spec = {"child_id": name, "restart_kind": "bc_change", "restart_source_index": 1560,
            "restart_state_release": "s34", "resistance_arm": {"Rd1": 2., "Rd2": 2., "inlet_R": 0.}}
    (case / "child.json").write_text(json.dumps(spec))
    rec = mod.restart(case, dest / name, True)
    assert rec["resume_of_branch"] and rec["chosen_index"] == 4128 and "bc_change" not in rec, rec
    assert mod.sha256_tree(write) == mod.sha256_tree(case / "0.0726")
    (case / "child.json").write_text(json.dumps({**spec, "stop_after_step": 1580}))
    s34_expect(mod, "step probe on an own-run checkpoint", 4, "only the long F branch", case, dest / name)
    print("  F checkpoint: selected 4128, no repeated splice, step-counted gate refused")


def resume_mutants(tmp: Path) -> None:
    text = DRIVER.read_text()
    edits = (("the marker read", " and (src / RESUME_FILE).is_file()\n", "\n"),
             ("the own-run switch", "    source_of = {c: (c if source_of[c] != c and full_src.get(c) and not full_src.get(source_of[c]) else source_of[c]) for c in children}\n", ""),
             ("the marker write", "        (dest / child / RESUME_FILE).write_text(", "        (dest / child / 'x').write_text("),
             ("the 'source holds no run' condition", "and full_src.get(c) and not full_src.get(source_of[c])", "and full_src.get(c)"),
             ("the kind drop", "    if resume:\n        kind, probe = None, None\n", "    if resume:\n        pass\n"))
    for what, old, new in edits:
        assert text.count(old) == 1, f"the resume rule text for {what} moved: {old!r}"
        name = what.replace(" ", "_").replace("'", "")
        scratch = tmp / f"driver_rs_no_{name}.py"
        scratch.write_text(text.replace(old, new))
        mod = load(scratch, f"restart_driver_rs_no_{name}")
        root = tmp / f"mrs_{name}"
        root.mkdir()
        try:
            resume_cases(mod, root)
        except (AssertionError, mod.RestartError, KeyError, FileNotFoundError, TypeError) as failure:
            print(f"  can fail: without {what}, the resume cases fail: {str(failure)[:110]!r}")
        else:
            raise AssertionError(f"the resume cases still passed without {what}")


S39_FVS = "FoamFile\n{\n    object fvSchemes;\n}\ndivSchemes\n{\n    default none;\n    div(phi,U)      Gauss linear;\n%s}\n"
S39_UP = "    div(phi,be)     Gauss upwind;\n"


def s39_be_line_cases(driver, tmp: Path) -> None:
    """S39 (design 2026-11-24-S39 sec. 3, rev. 2a #1): an S39 case (no div(phi,be) line) restarts from a pre-S39 source
    holding exactly `Gauss upwind`; that line alone is masked, recorded as s39_inert_masked and never as a declared
    difference. Any other value, count or direction is a difference."""
    rows = (  # (label, case line(s), source line(s), differs)
        ("masked: S39 case, pre-S39 upwind source", "", S39_UP, False),
        ("source limitedLinear 1", "", "    div(phi,be)     Gauss limitedLinear 1;\n", True),
        ("source holds two lines", "", S39_UP + S39_UP, True),
        ("case holds the line, source not", S39_UP, "", True),
    )
    for i, (label, ca, sa, differs) in enumerate(rows):
        case, src = rc_pair(tmp, f"s39_{i}", CONTROL, CONTROL)
        (case / "system" / "fvSchemes").write_text(S39_FVS % ca)
        (src / "system" / "fvSchemes").write_text(S39_FVS % sa)
        masked = []
        got = driver.compare_dictionaries(case, src, s39_masked=masked)
        assert (got == ["system/fvSchemes"]) == differs and (masked == ["system/fvSchemes"]) == (not differs), f"{label}: {got} {masked}"
        if not differs:
            rec = driver.restart(case, src, False)
            assert "s39_inert_masked" in rec and rec["dictionaries_differ_and_were_accepted"] == [], f"{label}: record {sorted(rec)}"
            declared = {}
            driver.compare_dictionaries(case, src, "fixed_dt", declared, s39_masked=[])
            assert "system/fvSchemes" not in declared, f"{label}: the mask leaked into declared: {declared}"
        print(f"  ok  {label}: {'differs' if differs else 'masked, recorded as s39_inert_masked, not declared'}")
    saved = driver.s39_mask_be_line
    driver.s39_mask_be_line = lambda ta, tb: (ta, tb, False)
    try:
        case, src = rc_pair(tmp, "s39_mut", CONTROL, CONTROL)
        (case / "system" / "fvSchemes").write_text(S39_FVS % "")
        (src / "system" / "fvSchemes").write_text(S39_FVS % S39_UP)
        assert driver.compare_dictionaries(case, src) == ["system/fvSchemes"], "mutant: with no mask the S39 pair must differ"
        print("  ok  mutant (mask removed): the S39 pair differs, so the masked row can fail")
    finally:
        driver.s39_mask_be_line = saved


def main() -> int:
    driver = load(DRIVER, "restart_driver")
    with tempfile.TemporaryDirectory(prefix="restart-driver-check-") as t:
        tmp = Path(t)
        print("fixtures and refusals:")
        run_all(driver, tmp)
        print("RT-1's sibling restart (--index, --from-child-json):")
        sibling_restart(driver, tmp)
        print("functionObject time windows (BATCH 86, CE F1):")
        windowed_restart(driver, tmp)
        print("run-control-only function objects (S28 R5):")
        run_control_fos(driver, tmp)
        print("a restart probe restarts from another session's tarball child (S28 R5):")
        probe_alias(driver, tmp)
        print("two children that share one source are staged from one read of each member (OI-143):")
        shared_source_single_read(driver, tmp)
        print("a restart with a declared difference, kind step_halved (S33):")
        step_halved(driver, tmp)
        print("a numeric round-off of 1e-14 is not another experiment (OI-93):")
        roundoff_tolerance(DRIVER, tmp)
        print("the generator's controlDict guard:")
        generator_guard(tmp)
        print("the generator's restart_kind rules (S33):")
        kind_guard_cases(load(CASE_SCRIPTS / "create_cases.py", "create_cases_for_restart_kind"))
        generator_kind_mutants(tmp)
        print("a state's release is decided from the log it carries; an undecided one is refused (S34 section 5, verification 14 B6):")
        s34_release(driver, tmp)
        s34_mutants(tmp)
        print("the fixed_dt rules, by behaviour (F3 of the fork-probe verification): the declaration, the keys the kind frees, a reader's write schedule:")
        fixed_dt_cases(driver, tmp)
        fixed_dt_mutants(tmp)
        print("restart_kind continuation (S41 W86_S41C): the end write, the run control and the write windows it frees:")
        continuation_cases(driver, tmp)
        continuation_mutants(tmp)
        print("restart_kind tear_layer (S50 probe, D10): an indexed restart, run control and the option's case-only tearLayerWidth:")
        tear_layer_cases(driver, tmp)
        tear_layer_mutants(tmp)
        print("restart_kind continuation of a source that stopped on its wall clock (BATCH 105, W86_CAX): the stop write on the log's own evidence:")
        clock_stop_cases(driver, tmp)
        clock_stop_extract(driver, tmp)
        clock_stop_mutants(tmp)
        print("a continuation's later session is the S45 resume of its own earlier session (BATCH 111):")
        resume_cases(driver, tmp)
        branch_resume_cases(driver, tmp)
        resume_mutants(tmp)
        print("the runner's stage_restart applies the same rule at the session's start:")
        stage_restart_s34(tmp)
        print("S39: a pre-S39 source's `div(phi,be) Gauss upwind` is the only masked be line (design rev. 2a #1):")
        s39_be_line_cases(driver, tmp)
        print("the guards can fail:")
        guards_can_fail(tmp)
        print("real data: " + real_data(driver, tmp))
    print("RESTART DRIVER OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
