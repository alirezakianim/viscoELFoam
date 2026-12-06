#!/usr/bin/env python3
"""Repair R (research/designs/2026-12-03-S45-checkpoint-and-resume.md, "Repair R, rev. 1", R.6 T1-T6): the step size of a fixed-step child, no mid-run request in a
step-counted arm, and the one-shot pack of a finished child. T7 (the Allrun call sites) is in scripts/check_s45_hook.py.

  T1  fixed-step log (PHASE_CLOT_DT deltaT= rows, no `deltaT = ` line), no stop_after_step: a request at 200 s and the step size read.   mutant anchor A1 (R1 removed)
  T2  adaptive log whose `deltaT = ` differs from the PHASE_CLOT_DT field: the `deltaT = ` value is the step size.                      mutant anchor A1 (made unconditional)
  T3  child.json with stop_after_step (int, and the Y restart-test's dict; both log kinds): no request at 200, 400, 2100, 4000 s;
      `"stop_after_step": null` is not a step-counted arm.                                                                              mutant anchor A2 (R2 removed)
  T4  pack_finished.py on a finished fixture child: one tarball, its .sha256 and .json right, the solver log byte-equal, run-exit-code.txt inside, the latest
      full write inside and no other time directory, no .partial and no temp directory left, the case unchanged.                         mutant anchors A3 (every time dir), A4 (case removed), A5 (no rename)
  T5  a child with no `Time =` row, a steady child (log.foamRun), a child with no time directory: a pack of the non-time files, "no state" printed, no exception.   mutant anchor A6
  T6  an unwritable Drive directory, Drive free space below the floor: the line is printed, exit 0, nothing left behind, no traceback.      mutant anchor A7
  Each mutant is a one-line edit of the anchor named in the report; REPAIR_R_DIR names a directory that holds (copies of) run_main_case_colab.py, restart_driver.py and
  pack_finished.py, so a mutant is applied to a copy and the live tree stays untouched.

  T9  --run on fixture run folders: each of C7 (pack missing, sha256 wrong, log cut, too big, packed after the next arm's header), C8 (a PHASE_CLOT_CHECKPOINT line in a
      step-counted arm) and C9 (one byte of the end-of-run log differs) seen to FAIL, and PASS on the intact folder.

  python3 -B scripts/check_repair_r.py --self-test       exit 0 = every test holds
  python3 -B scripts/check_repair_r.py --run RUN_DIR     C7-C9 of the design ("On Colab") on a returned run folder (checkpoint/finished/, case-after-run-*/runs/<child>/):
                                                         exit 0 = all PASS, 1 = a FAIL, 2 = NOT READ
"""
from __future__ import annotations

import contextlib
import hashlib
import importlib.util
import io
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
import types
from datetime import datetime
from unittest import mock
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = Path(os.environ.get("REPAIR_R_DIR") or ROOT / "cases" / "AM2020_planar_mural_detachment" / "scripts")
FOOTER = "// ************************************************************************* //\n"
CD = "startTime 0.0242;\nendTime 0.04845;\nwriteControl adjustableRunTime;\nwriteInterval 0.0242;\nfunctions { f { writeControl adjustableRunTime; writeInterval 0.0011; } }\n"
failures = []


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


runner = load("run_main_case_colab")
restart_driver = load("restart_driver")
pack_finished = load("pack_finished")


def expect(ok: bool, what: str) -> None:
    print(("PASS " if ok else "FAIL ") + what)
    if not ok:
        failures.append(what)


class Clock:
    t = 0.0

    def __call__(self):
        return self.t


def trial(root: Path, name: str, adaptive: bool, child_json: str | None):
    """A running child: eight rows of the solver's own spelling. -> (the Checkpointer, [a request seen at 200, 400, 2100, 4000 s], what it printed)."""
    c = root / name
    (c / "system").mkdir(parents=True)
    (c / "system" / "controlDict").write_text(CD)
    if child_json is not None:
        (c / "child.json").write_text(child_json)
    rows = []
    for i in range(1, 9):
        if adaptive:
            rows.append("deltaT = 1e-05")
        rows += [f"Time = {0.0242 + 4.8e-5 * i:.10g}s", "", f"PHASE_CLOT_DT step={1034 + i} time={0.0242 + 4.8e-5 * i:.10g} deltaT=4.8e-05 dtFluidCo=1"]
    (c / runner.WATCHER_LOG).write_text("\n".join(rows) + "\n")
    clk, seen, out = Clock(), [], io.StringIO()
    ck = runner.Checkpointer(c, "gate", store=None, interval_s=1800.0, clock=clk)
    with contextlib.redirect_stdout(out):
        ck.tick()
        for t in (200.0, 400.0, 2100.0, 4000.0):
            clk.t = t
            ck.tick()
            seen.append((c / runner.CHECKPOINT_REQUEST).exists() or ck.pending is not None)
    return ck, seen, out.getvalue()


def t1_t2_t3() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        ck, seen, _ = trial(root, "t1", False, None)
        expect(seen[0] is True and ck.dt == 4.8e-05, f"T1 fixed-step child (no `deltaT = ` line): step size {ck.dt} read, request at 200 s: {seen}")
        ck, seen, _ = trial(root, "t2", True, None)
        expect(ck.dt == 1e-05 and seen[0] is True, f"T2 adaptive child (`deltaT = 1e-05`, PHASE_CLOT_DT deltaT=4.8e-05): the step size is {ck.dt}, wanted 1e-05")
        for adaptive in (False, True):
            for spec in ('{"stop_after_step": 1109}', '{"stop_after_step": {"leg1": 1100, "leg2": 1109}}'):
                ck, seen, out = trial(root, f"t3_{adaptive}_{len(spec)}", adaptive, spec)
                expect(not any(seen) and out.count("is a step-counted arm: no mid-run backup, one pack at its end") == 1,
                       f"T3 step-counted ({'adaptive' if adaptive else 'fixed'} log, {spec}): requests {seen}, notice printed {out.count('step-counted')}x")
        ck, seen, out = trial(root, "t3_null", False, '{"stop_after_step": null}')
        expect(seen[0] is True and "step-counted" not in out, f"T3 control: stop_after_step null is not an arm: requests {seen}")


def fixture_child(root: Path, name: str = "S_FX", times=(("0.0242", "full", 1034), ("0.0243", "full", 1043), ("0.02425", "frame", None)), rows: bool = True, steady: bool = False,
                  solver_log: bytes | None = None) -> Path:
    case = root / "gate_fx" / "runs" / name
    (case / "system").mkdir(parents=True)
    (case / "constant").mkdir()
    (case / "system" / "controlDict").write_text(CD)
    (case / "constant" / "physicalProperties").write_text("nu 3.3e-06;\n")
    (case / "child.json").write_text('{"child_id": "%s"}\n' % name)
    (case / "log.blockMesh").write_text("blockMesh ok\n")
    (case / "postProcessing" / "f" / "0").mkdir(parents=True)
    (case / "postProcessing" / "f" / "0" / "x.dat").write_text("1 2 3\n")
    log = "log.foamRun" if steady else runner.WATCHER_LOG
    body = solver_log if solver_log is not None else (b"Time = 0.0243s\n\nPHASE_CLOT_DT step=1043 time=0.0243 deltaT=4.8e-05\nEnd\n" if rows else b"Create mesh\nEnd\n")
    (case / log).write_bytes(body)
    (case / "run-exit-code.txt").write_text("0\n")
    (case / "0").mkdir()
    (case / "0" / "p").write_text("p\n" + FOOTER)
    for tname, kind, index in times:
        d = case / tname
        (d / "uniform").mkdir(parents=True)
        for f in ("U", "p") + (("w", "phiSkel") if kind == "full" else ()):
            (d / f).write_text(f"{f} {tname}\n" + FOOTER)
        if kind == "full":
            (d / "uniform" / "time").write_text(f'FoamFile {{ version 2.0; }}\nvalue {tname};\nname "{tname}";\nindex {index};\ndeltaT 4.8e-05;\n' + FOOTER)
    return case


def snapshot(case: Path) -> list:
    return sorted((str(p.relative_to(case)), p.stat().st_size, p.stat().st_mtime_ns) for p in case.rglob("*"))


# The build machine's own free disk must not decide a pack test (release of 2026-12-05 stopped at 3.65 GiB free against the 4 GiB floor): the child process sees
# 1 TiB free; the floor itself is tested in T6.
_PLENTY_FREE = ("import runpy, shutil, sys, types; shutil.disk_usage = lambda path: types.SimpleNamespace(total=1 << 40, used=0, free=1 << 40); "
                "sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')")


def run_cli(case: Path, finished: Path, tmpdir: Path):
    env = dict(os.environ, TMPDIR=str(tmpdir))
    p = subprocess.run([sys.executable, "-B", "-c", _PLENTY_FREE, str(SCRIPTS / "pack_finished.py"), str(case), str(finished)], capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def members(tarball: Path) -> dict:
    with tarfile.open(tarball) as tf:
        return {m.name: tf.extractfile(m).read() for m in tf if m.isfile()}


def t4() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        scratch = root / "tmpdir"
        scratch.mkdir()
        case, finished = fixture_child(root), root / "drive" / "checkpoint" / "finished"
        before = snapshot(case)
        log_bytes = (case / runner.WATCHER_LOG).read_bytes()
        code, out = run_cli(case, finished, scratch)
        tar = finished / "S_FX.tar.gz"
        names = sorted(p.name for p in finished.iterdir()) if finished.is_dir() else []
        expect(code == 0 and names == ["S_FX.json", "S_FX.tar.gz", "S_FX.tar.gz.sha256"], f"T4 exit {code}; finished/ holds {names}")
        if not tar.is_file():
            expect(False, f"T4 no tarball; output: {out[:300]}")
            return
        digest = hashlib.sha256(tar.read_bytes()).hexdigest()
        rec = json.loads((finished / "S_FX.json").read_text())
        expect((finished / "S_FX.tar.gz.sha256").read_text() == f"{digest}  S_FX.tar.gz\n", "T4 the .sha256 is the tarball's")
        expect(rec["sha256"] == digest and rec["bytes"] == tar.stat().st_size and rec["child"] == "S_FX" and rec["time"] == "0.0243" and rec["step"] == 1043
               and rec["exit_code"] == "0" and rec["wall_clock"], f"T4 the .json is right: {rec}")
        inside = members(tar)
        top = "case-after-run-gate_fx/runs/S_FX/"
        expect(inside.get(top + runner.WATCHER_LOG) == log_bytes, "T4 the solver log inside is byte-equal to the case's")
        expect(inside.get(top + "run-exit-code.txt") == b"0\n", "T4 run-exit-code.txt is inside")
        dirs = sorted({n[len(top):].split("/")[0] for n in inside if n.startswith(top) and n[len(top):].split("/")[0].replace(".", "").isdigit()})
        expect(dirs == ["0.0243"] and top + "0.0243/w" in inside and top + "0.0243/uniform/time" in inside, f"T4 time directories inside: {dirs} (wanted only 0.0243, with w and uniform/time)")
        expect(top + "log.blockMesh" in inside and top + "postProcessing/f/0/x.dat" in inside and top + "constant/physicalProperties" in inside and top + "child.json" in inside,
               "T4 the non-time files are inside")
        expect(snapshot(case) == before, "T4 the case is unchanged (every path, size and mtime)")
        expect(not list(finished.glob("*.partial")) and not list(scratch.iterdir()), f"T4 nothing left behind: {list(finished.glob('*.partial'))} {list(scratch.iterdir())}")
        expect(f"CHECKPOINT FINISHED S_FX t=24.3000 step=1043 bytes={rec['bytes']} " in out and "beside other children" not in out, f"T4 the line: {out.strip()[:200]}")
        sib = fixture_child(root, "S_SIB")          # a sibling that is running: a solver log and no run-exit-code.txt
        (sib / "run-exit-code.txt").unlink()
        code, out = run_cli(case, finished, scratch)
        expect(code == 0 and "CHECKPOINT: finished pack ran beside other children" in out, "T4 beside a running sibling the line says so")


def t5() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        scratch = root / "tmpdir"
        scratch.mkdir()
        cases = {"no_time_row": fixture_child(root, "S_NOROW", rows=False, times=(("0.0242", "full", 1034),)),
                 "steady": fixture_child(root, "S_STEADY", steady=True, times=(("1", "frame", None),), solver_log=b"Time = 1s\n\nEnd\n"),
                 "no_time_dir": fixture_child(root, "S_NODIR", times=(), rows=False)}
        for what, case in cases.items():
            finished = root / "drive" / what
            code, out = run_cli(case, finished, scratch)
            tar = finished / f"{case.name}.tar.gz"
            inside = members(tar) if tar.is_file() else {}
            top = f"case-after-run-gate_fx/runs/{case.name}/"
            timed = [n for n in inside if n[len(top):].split("/")[0].replace(".", "").isdigit()]
            rec = json.loads((finished / f"{case.name}.json").read_text()) if (finished / f"{case.name}.json").is_file() else {}
            expect(code == 0 and tar.is_file() and not timed and top + "run-exit-code.txt" in inside and "no state" in out and rec.get("time") is None and "Traceback" not in out,
                   f"T5 {what}: exit {code}, pack {tar.is_file()}, time directories inside {timed}, line: {out.strip()[:140]}")


def t6() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        scratch = root / "tmpdir"
        scratch.mkdir()
        case = fixture_child(root)
        (root / "afile").write_text("not a directory\n")
        code, out = run_cli(case, root / "afile" / "finished", scratch)
        expect(code == 0 and "CHECKPOINT FAILED (finished pack:" in out and "Traceback" not in out and not list(scratch.iterdir()), f"T6 unwritable Drive directory: exit {code}: {out.strip()[:160]}")
        finished, buf = root / "drive" / "finished", io.StringIO()
        with mock.patch("shutil.disk_usage", lambda path: types.SimpleNamespace(free=1 << 30)), contextlib.redirect_stdout(buf):       # 1 GiB free, floor 4 GiB
            code = pack_finished.main(["pack_finished.py", str(case), str(finished)])
        expect(code == 0 and "CHECKPOINT SKIPPED (Drive free 1.00 GiB is below 4 GiB" in buf.getvalue() and not list(finished.iterdir()), f"T6 Drive below the floor: exit {code}: {buf.getvalue().strip()[:160]}")


# ---------------------------------------------------------------------------------------- --run: C7-C9 on a returned run
PACK_MAX_BYTES = 0.2e9      # C7: "its bytes are below 0.2 GB"
_HEADER = re.compile(rb"^Date\s*:\s*(\w{3} \d{2} \d{4})\s*\nTime\s*:\s*(\d{2}:\d{2}:\d{2})", re.M)
_TIME_ROW = re.compile(rb"(?m)^Time = ")


def header_time(log: bytes):
    """The solver-log header's session clock (`Date   : Dec 05 2026` / `Time   : 10:42:09`), None when absent."""
    m = _HEADER.search(log[:8192])
    return datetime.strptime(f"{m.group(1).decode()} {m.group(2).decode()}", "%b %d %Y %H:%M:%S") if m else None


def c7_c9(run: Path) -> list:
    """-> [(gate, status, text)]. Every child of the end-of-run tree with a run-exit-code.txt has ended; the next arm is the one whose log header comes next."""
    cases = sorted(p.parent for p in run.glob("case-after-run-*/runs/*/run-exit-code.txt"))
    if not cases:
        return [(g, "NOT READ", f"no ended child under {run}/case-after-run-*/runs/") for g in ("C7", "C8", "C9")]
    finished = run / "checkpoint" / "finished"
    logs = {c.name: (c / runner.WATCHER_LOG).read_bytes() if (c / runner.WATCHER_LOG).is_file() else b"" for c in cases}
    order = sorted((t, n) for n in logs if (t := header_time(logs[n])) is not None)
    nxt = {order[i][1]: order[i + 1] for i in range(len(order) - 1)}
    c7, c8, c9 = [], [], []
    for c in cases:
        n = c.name
        if json.loads((c / "child.json").read_text()).get("stop_after_step") is not None and re.search(rb"(?m)^PHASE_CLOT_CHECKPOINT", logs[n]):
            c8.append(f"{n}: a PHASE_CLOT_CHECKPOINT line in a step-counted arm")
        tar, sha, js = finished / f"{n}.tar.gz", finished / f"{n}.tar.gz.sha256", finished / f"{n}.json"
        if not (tar.is_file() and sha.is_file() and js.is_file()):
            c7.append(f"{n}: the pack is missing ({[q.name for q in (tar, sha, js) if not q.is_file()]})")
            c9.append(f"{n}: no pack")
            continue
        digest, size, rec = hashlib.sha256(tar.read_bytes()).hexdigest(), tar.stat().st_size, json.loads(js.read_text())
        inside = members(tar)
        log_in = next((v for k, v in inside.items() if k.endswith(f"/runs/{n}/{runner.WATCHER_LOG}")), None)
        bad = []
        if sha.read_text() != f"{digest}  {tar.name}\n" or rec.get("sha256") != digest or rec.get("bytes") != size:
            bad.append(f"sha256 {digest[:12]} / bytes {size} against .sha256 {sha.read_text()[:12]!r} and .json {str(rec.get('sha256'))[:12]} / {rec.get('bytes')}")
        if log_in is None or len(_TIME_ROW.findall(log_in)) != len(_TIME_ROW.findall(logs[n])):
            bad.append(f"the log inside holds {None if log_in is None else len(_TIME_ROW.findall(log_in))} `Time = ` rows, the end-of-run log {len(_TIME_ROW.findall(logs[n]))}")
        if not any(k.endswith(f"/runs/{n}/run-exit-code.txt") for k in inside):
            bad.append("no run-exit-code.txt inside")
        if not size < PACK_MAX_BYTES:
            bad.append(f"{size} bytes (not below {PACK_MAX_BYTES:.0f})")
        if n in nxt and not datetime.fromisoformat(rec.get("wall_clock") or "9999-01-01") < nxt[n][0]:
            bad.append(f"packed at {rec.get('wall_clock')}, not before {nxt[n][1]}'s header {nxt[n][0].isoformat()}")
        if bad:
            c7.append(f"{n}: " + "; ".join(bad))
        if log_in != logs[n]:
            c9.append(f"{n}: the pack's solver log ({None if log_in is None else len(log_in)} bytes) is not byte-equal to the end-of-run log ({len(logs[n])} bytes)")
    names = ", ".join(c.name for c in cases)
    return [("C7", "FAIL" if c7 else "PASS", "; ".join(c7) or f"{len(cases)} packs whole, below 0.2 GB, each before the next arm's header ({names})"),
            ("C8", "FAIL" if c8 else "PASS", "; ".join(c8) or "no PHASE_CLOT_CHECKPOINT line in a step-counted arm"),
            ("C9", "FAIL" if c9 else "PASS", "; ".join(c9) or "each pack's solver log is byte-equal to the end-of-run tarball's")]


def run_fixture(tmp: Path, logs: dict, counted=()) -> Path:
    """A returned run folder: children packed by pack_finished.py into checkpoint/finished/, then the tree moved to case-after-run-gate_fx/runs/."""
    root, run = tmp / "r", tmp / "run"
    (tmp / "tmpdir").mkdir()
    for name, log in logs.items():
        case = fixture_child(root, name, solver_log=log)
        (case / "child.json").write_text(json.dumps({"child_id": name, "stop_after_step": 40 if name in counted else None}) + "\n")
    for name in logs:
        code, out = run_cli(root / "gate_fx" / "runs" / name, run / "checkpoint" / "finished", tmp / "tmpdir")
        assert code == 0, out
    (root / "gate_fx").rename(run / "case-after-run-gate_fx")
    return run


def t9() -> None:
    global PACK_MAX_BYTES
    head = lambda day: b"Exec   : foamRun\nDate   : %s\nTime   : 10:00:00\n" % day
    body = b"Time = 0.0243s\n\nPHASE_CLOT_DT step=1043 time=0.0243 deltaT=4.8e-05\nEnd\n"
    good = {"S_A": head(b"Dec 05 2026") + body, "S_B": head(b"Dec 31 2099") + body}
    gate = lambda rows, g: next(s for k, s, _t in rows if k == g)

    def trial(what, want, logs=good, counted=("S_A", "S_B"), after=None):
        with tempfile.TemporaryDirectory() as t:
            run = run_fixture(Path(t), logs, counted)
            if after:
                after(run)
            rows = c7_c9(run)
            got = {g: gate(rows, g) for g in want}
            expect(got == want, f"T9 {what}: {got} (wanted {want}) " + " | ".join(x[2][:120] for x in rows if x[0] in want and got[x[0]] != want[x[0]]))
    log_of = lambda run, n: run / "case-after-run-gate_fx" / "runs" / n / runner.WATCHER_LOG
    fin = lambda run, f: run / "checkpoint" / "finished" / f
    trial("the intact folder", {"C7": "PASS", "C8": "PASS", "C9": "PASS"})
    trial("NEGATIVE C7 a pack missing (S_B's .json)", {"C7": "FAIL", "C9": "FAIL"}, after=lambda run: fin(run, "S_B.json").unlink())
    trial("NEGATIVE C7 the .sha256 is another file's", {"C7": "FAIL"}, after=lambda run: fin(run, "S_A.tar.gz.sha256").write_text("0" * 64 + "  S_A.tar.gz\n"))
    trial("NEGATIVE C7 the pack cut (the end-of-run log has one more step)", {"C7": "FAIL", "C9": "FAIL"}, after=lambda run: log_of(run, "S_A").write_bytes(log_of(run, "S_A").read_bytes() + b"Time = 0.02435s\n"))
    trial("NEGATIVE C7 S_A packed after S_B's header (late)", {"C7": "FAIL"}, logs={"S_A": head(b"Jan 01 1999") + body, "S_B": head(b"Jan 01 2000") + body})
    trial("NEGATIVE C9 one byte of the end-of-run log differs, step count kept", {"C7": "PASS", "C9": "FAIL"}, after=lambda run: log_of(run, "S_B").write_bytes(log_of(run, "S_B").read_bytes().replace(b"End", b"Enx")))
    ck = dict(good, S_A=good["S_A"] + b"PHASE_CLOT_CHECKPOINT request t=200\n")
    trial("NEGATIVE C8 a PHASE_CLOT_CHECKPOINT line in a step-counted arm", {"C8": "FAIL", "C9": "PASS"}, logs=ck)
    trial("C8 the same line in a child that is not step-counted", {"C8": "PASS"}, logs=ck, counted=("S_B",))
    PACK_MAX_BYTES, keep = 100, PACK_MAX_BYTES
    try:
        trial("NEGATIVE C7 a pack above the bound (bound set to 100 bytes)", {"C7": "FAIL"})
    finally:
        PACK_MAX_BYTES = keep


def main() -> int:
    if "--run" in sys.argv:
        rows = c7_c9(Path(sys.argv[sys.argv.index("--run") + 1]))
        for g, st, text in rows:
            print(f"{g} {st:8} {text}")
        states = [st for _g, st, _t in rows]
        return 1 if "FAIL" in states else 2 if "NOT READ" in states else 0
    if "--self-test" not in sys.argv:
        print(__doc__)
        return 2
    t1_t2_t3()
    t4()
    t5()
    t6()
    t9()
    print("check_repair_r:", f"{len(failures)} FAILED" if failures else "every test holds")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
