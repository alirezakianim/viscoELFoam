#!/usr/bin/env python3
"""S45 gate C2 (research/designs/2026-12-03-S45-checkpoint-and-resume.md section 5): the runner's backup thread, the Allrun wait and the resume staging, against a STUB solver.

Offline, no OpenFOAM. The stub is a python child process that appends OpenFOAM-shaped rows to log.phaseClotAxisymmetricFluid (`deltaT =`, `Time = <t>s`,
`PHASE_CLOT_DT step=<n>`), writes a frame at every grid step, obeys the request file <case>/writeCheckpoint exactly as the solver hook does (remove it, write a full
write with the closing footer lines scripts/check_restart_driver.py builds, print `PHASE_CLOT_CHECKPOINT time=<name> index=<n>`), and can misbehave in each way the
design's C2 table lists. The thread is the runner's own (executed from source: check_notebook_batch_selector.runner_namespace); its clock, poll interval and timeouts are
parameters, so it runs here in seconds. The Allrun wait is the text between the `S45 checkpoint wait` markers of the case's Allrun, run by bash.

A negative must be able to fail: where a guard can be switched off by one patch (the grid rule, the validation, the late-acknowledgement drop, the Allrun wait, the
first-row rule) the same scenario is run with the guard off and must then be seen to fail.

  python3 -B scripts/check_checkpoint.py      exit 0 = every case holds (one line per case), 1 = a case fails
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tarfile
import tempfile
import threading
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import check_notebook_batch_selector as nbsel  # noqa: E402
import check_restart_driver as chk  # noqa: E402

CASE_DIR = ROOT / "cases" / "AM2020_planar_mural_detachment"
DRIVER_PATH = CASE_DIR / "scripts" / "restart_driver.py"
ALLRUN = CASE_DIR / "Allrun"
NS = nbsel.runner_namespace()          # the runner, executed from source
DRIVER = chk.load(DRIVER_PATH, "restart_driver_for_checkpoint_check")
CHILD = "MCA_STEADY"                   # a child id of the controls (stage_restart reads its restart_kind from them)
KEY = {"source": "github", "repo_digest": "d" * 64}
GIB = 2 ** 30
TIMING = dict(first_delay_s=0.4, poll_s=0.02, ack_timeout_s=1.0)
INTERVAL_S = 0.8

CONTROL_DICT = """FoamFile
{
    format ascii;
    object controlDict;
}
startFrom startTime;
startTime 0;
endTime 0.04845;
writeControl adjustableRunTime;
writeInterval 0.0242;
functions
{
    movieSet0
    {
        type writeObjects;
        writeControl adjustableRunTime;
        writeInterval 0.001;
        startTime 0;
    }
}
"""

STUB = r'''
import json, sys, time
from pathlib import Path
cfg = json.loads(sys.argv[1])
sys.path.insert(0, cfg["scripts"])
import check_restart_driver as chk
case = Path(cfg["case"])
log = open(case / "log.phaseClotAxisymmetricFluid", "a", buffering=1)
log.write("PHASE_CLOT_S34_CONFIG damageThresholdStretch=1.5\n")
time.sleep(cfg.get("pre_s", 0))
ack_step, first = None, True
for i in range(1, cfg["steps"] + 1):
    t = i * cfg["dt"]
    name = format(t, ".10g")
    log.write(f"deltaT = {cfg['dt']!r}\n")
    log.write(f"Time = {name}s\n")
    log.write(f"PHASE_CLOT_DT step={i} time={t!r} deltaT={cfg['dt']!r}\n")
    if i % 10 == 0:
        d = chk.make_frame(case, name)
        if i in cfg.get("bad_frames", []):
            (d / "U").write_text("FoamFile\n{\n}\ninternalField uniform 0;\n")          # no closing footer: cut off
    if cfg.get("stuck_step") == i:
        time.sleep(cfg["stuck_s"])
        (case / "stuck_saw_request.txt").write_text("1" if (case / "writeCheckpoint").exists() else "0")
    time.sleep(cfg["step_s"])
    req = case / "writeCheckpoint"
    if not cfg.get("ignore_request") and req.exists():
        req.unlink()
        if first and cfg.get("ack_delay_first"):
            time.sleep(cfg["ack_delay_first"])
        first = False
        time.sleep(cfg.get("write_s", 0))
        d = chk.make_full(case, name, i)
        if not cfg.get("no_phase_state"):
            chk.field(d / "uniform" / "phaseClotState")
        if cfg.get("cut_off"):
            (d / "w").write_text("FoamFile\n{\n}\ninternalField uniform 0;\n")
        log.write(f"PHASE_CLOT_CHECKPOINT time={name} index={i}\n")
        ack_step = i
        if cfg.get("end_on_ack"):
            log.write("End\n")
            sys.exit(0)
    if ack_step is not None and cfg.get("end_after_next_row") and i > ack_step:
        break
log.write("End\n")
'''


def stub_cfg(case: Path, **kw) -> dict:
    cfg = dict(case=str(case), scripts=str(ROOT / "scripts"), steps=100, dt=1e-4, step_s=0.03)
    cfg.update(kw)
    return cfg


def build_case(root: Path):
    gate = root / "AM2020_planar_mural_detachment"
    case = gate / "runs" / CHILD
    (case / "system").mkdir(parents=True)
    (case / "system" / "controlDict").write_text(CONTROL_DICT)
    (case / "constant" / "polyMesh").mkdir(parents=True)
    (case / "constant" / "polyMesh" / "points").write_text("points\n")
    (case / "postProcessing" / "inletFlux" / "0").mkdir(parents=True)
    (case / "postProcessing" / "inletFlux" / "0" / "surfaceFieldValue.dat").write_text("# t sum\n")
    (case / "child.json").write_text("{}\n")
    (case / "log.mmStart").write_text("start\n")
    chk.make_frame(case, "0")
    return gate, case


def allrun_wait_snippet(seconds: int = 5) -> str:
    text = ALLRUN.read_text()
    m = re.search(r"# >>> S45 checkpoint wait\n(.*?)# <<< S45 checkpoint wait\n", text, re.S)
    assert m, "the Allrun holds no `S45 checkpoint wait` block"
    body = m.group(1)
    assert body.count("seq 1 600") == 1, "the wait is not 600 one-second tests"
    return body.replace("seq 1 600", f"seq 1 {seconds}")


def listing(case: Path) -> list:
    return sorted(str(p.relative_to(case)) for p in case.rglob("*") if p.is_file())


class Patches:
    """Replace attributes for one block and restore them: (object, name, value)."""

    def __init__(self, *items):
        self.items, self.saved = items, []

    def __enter__(self):
        for obj, name, value in self.items:
            self.saved.append((obj, name, obj[name] if isinstance(obj, dict) else getattr(obj, name)))
            if isinstance(obj, dict):
                obj[name] = value
            else:
                setattr(obj, name, value)

    def __exit__(self, *exc):
        for obj, name, value in reversed(self.saved):
            if isinstance(obj, dict):
                obj[name] = value
            else:
                setattr(obj, name, value)


class Run:
    pass


def run_stub(root: Path, thread: bool = True, allrun_wait: bool = True, interval_s: float = INTERVAL_S, free_gib: float = 100.0, wait_s: int = 5, **kw) -> Run:
    """One session: the thread (or not) beside the stub, then what Allrun does after foamRun, then the stop event."""
    gate, case = build_case(root)
    r = Run()
    r.gate, r.case, r.drive, r.requests = gate, case, root / "drive" / "checkpoint", []
    store = NS["CheckpointStore"](r.drive, root / "local", KEY, DRIVER, free_fn=lambda _p: free_gib * GIB)
    orig = NS["Checkpointer"]._request

    def counted(self, now):
        r.requests.append(self.t)
        return orig(self, now)

    stop, buf = threading.Event(), io.StringIO()
    stub_py = root / "stub.py"
    stub_py.write_text(STUB)
    with Patches((NS["Checkpointer"], "_request", counted)), contextlib.redirect_stdout(buf):
        if thread:
            sup, kids = NS["start_checkpointers"](gate, stop, store, interval_s, **TIMING)
        proc = subprocess.Popen([sys.executable, str(stub_py), json.dumps(stub_cfg(case, **kw))])
        proc.wait(timeout=120)
        r.busy_at_exit = (case / "writeCheckpoint.busy").exists()
        r.nongrid_at_exit = [p.name for p in case.iterdir() if re.fullmatch(r"[0-9.]+", p.name) and abs(float(p.name) / 0.001 - round(float(p.name) / 0.001)) > 1e-6]
        t0 = time.monotonic()
        if allrun_wait:
            subprocess.run(["bash", "-c", allrun_wait_snippet(wait_s)], cwd=case, check=True, timeout=60)
        r.wait_s = time.monotonic() - t0
        r.listing_after_wait = listing(case)
        stop.set()
        if thread:
            sup.join(timeout=30)
            for k in kids:
                k.join(timeout=30)
    r.out, r.store = buf.getvalue(), store
    r.ok_lines = [ln for ln in r.out.splitlines() if ln.startswith("CHECKPOINT OK")]
    r.states = sorted(p.name for p in r.drive.glob("state-*.tar.gz")) if r.drive.is_dir() else []
    return r


def members(tarpath: Path) -> list:
    with tarfile.open(tarpath, "r:gz") as tf:
        return [m.name for m in tf if m.isfile()]


def stage(drive: Path, dest: Path, key=KEY):
    os.environ.pop("AM2020_RESTART_FROM", None)
    return NS["stage_restart"](str(drive), [CHILD], DRIVER_PATH, dest, key)


RESULTS: list = []


def case(name):
    def deco(fn):
        def wrapped():
            try:
                detail = fn()
                RESULTS.append((True, name, detail or ""))
            except BaseException as e:      # a failed assertion or a crash is a failed case
                RESULTS.append((False, name, f"{type(e).__name__}: {e}\n" + "".join(traceback.format_exc().splitlines(True)[-4:])))
            line = RESULTS[-1]
            print(f"{'PASS' if line[0] else 'FAIL'}  {line[1]}" + (f": {line[2]}" if line[2] else ""), flush=True)
        wrapped.__name__ = fn.__name__
        CASES.append(wrapped)
        return wrapped
    return deco


CASES: list = []
_SHARED: dict = {}      # the positive run, reused by the cases that damage its Drive directory


def must_fail(name, scenario, *mutations):
    """The scenario with a guard switched off must raise AssertionError: the negative can fail."""
    with Patches(*mutations):
        try:
            scenario()
        except AssertionError:
            return f"{name}: the same case with the guard off fails, as required"
    raise AssertionError(f"{name}: the case still passed with its guard switched off (it cannot fail)")


def tmp():
    return Path(tempfile.mkdtemp(prefix="check-checkpoint-"))


# ------------------------------------------------------------------------------------------------------------------------------------------------------
@case("positive: requests, states, frames, one-per-backup bookkeeping, newest two kept, backup directories gone, resume from the Drive directory")
def positive():
    root = tmp()
    r = run_stub(root)
    _SHARED["root"], _SHARED["run"] = root, r
    n = len(r.ok_lines)
    assert n >= 3, f"{n} OK lines\n{r.out}"
    assert "CHECKPOINT FAILED" not in r.out and "CHECKPOINT ERROR" not in r.out, r.out
    assert re.fullmatch(r"CHECKPOINT OK #1 t=\S+ step=\d+ pack=\S+ write=\S+ driveFree=100.0 -> RESUME_FROM = '.*/drive/checkpoint'", r.ok_lines[0]), r.ok_lines[0]
    assert r.states == [f"state-{n - 1:04d}.tar.gz", f"state-{n:04d}.tar.gz"], (r.states, n)
    names = sorted(p.name for p in r.drive.iterdir() if p.is_file())
    assert names == sorted(r.states + [s + ".sha256" for s in r.states] + ["checkpoint.json"]), names
    rec = json.loads((r.drive / "checkpoint.json").read_text())
    assert rec["build_key"] == KEY and rec["child"] == CHILD and [s["name"] for s in rec["states"]] == r.states and rec["index"] == rec["states"][-1]["index"], rec
    newest = r.drive / r.states[-1]
    assert NS["sha256"](newest) == rec["states"][-1]["sha256"] == (r.drive / (r.states[-1] + ".sha256")).read_text().split()[0]
    top = f"case-after-run-{r.gate.name}/runs/{CHILD}/"
    got = members(newest)
    time_dirs = {m[len(top):].split("/")[0] for m in got if m[len(top):].split("/")[0].replace(".", "").isdigit()}
    assert time_dirs == {rec["time"]}, (time_dirs, rec["time"])
    for need in ("log.phaseClotAxisymmetricFluid", "system/controlDict", "constant/polyMesh/points", "child.json", "log.mmStart",
                 "postProcessing/inletFlux/0/surfaceFieldValue.dat", f"{rec['time']}/w", f"{rec['time']}/uniform/phaseClotState", f"{rec['time']}/uniform/time"):
        assert top + need in got, need
    assert not [m for m in got if "writeCheckpoint" in m]
    left = [p for p in r.case.iterdir() if p.name not in ("0",) and p.is_dir() and re.fullmatch(r"[0-9.]+", p.name)]
    frames = sorted(p.name for p in left)
    assert all(abs(float(f) / 0.001 - round(float(f) / 0.001)) < 1e-6 for f in frames) and frames, f"a non-grid directory is left in the case: {frames}"
    assert not (r.case / "writeCheckpoint").exists() and not (r.case / "writeCheckpoint.busy").exists()
    times = r.drive / "times" / CHILD
    packed = sorted(p.name for p in times.glob("*.tar.gz"))
    assert "0.tar.gz" in packed and len(packed) == len(set(packed)) and len(packed) >= 5, packed
    assert not list(r.drive.rglob("*.partial"))
    rec2 = stage(r.drive, root / "dest")
    assert rec2["chosen"] == {CHILD: rec["time"]} and rec2["checkpoint_state"].endswith(r.states[-1]) and os.environ["AM2020_RESTART_FROM"] == rec2["source"]
    return f"{n} backups, drive keeps {r.states}, {len(packed)} frame tars, resume picks {rec['time']} (step {rec['index']})"


@case("mutation: no acknowledgement -> no state, the banner, the request file removed")
def no_ack():
    r = run_stub(tmp(), ignore_request=True, steps=60)
    assert "CHECKPOINT FAILED (no acknowledgement)" in r.out, r.out
    assert not r.ok_lines and not r.states and not (r.drive / "checkpoint.json").exists()
    assert not (r.case / "writeCheckpoint").exists() and not (r.case / "writeCheckpoint.busy").exists()
    return f"{r.out.count('CHECKPOINT FAILED (no acknowledgement)')} banner(s), nothing on Drive"


def late_ack_scenario():
    r = run_stub(tmp(), steps=140, ack_delay_first=1.6)
    first_fail = r.out.find("CHECKPOINT FAILED (no acknowledgement)")
    assert first_fail >= 0, r.out
    removed = re.findall(r"CHECKPOINT: removed (\S+) \(acknowledgement index=(\d+) was not taken\)", r.out)
    assert len(removed) == 1, (removed, r.out)
    late_name, late_index = removed[0]
    assert not (r.case / late_name).exists(), f"the late acknowledgement's directory {late_name} is still in the case"
    assert r.ok_lines, r.out
    for ln in r.ok_lines:
        assert int(re.search(r"step=(\d+)", ln).group(1)) > int(late_index), f"{ln}: taken for the late acknowledgement (index {late_index})"
    rec = json.loads((r.drive / "checkpoint.json").read_text())
    assert rec["index"] > int(late_index)
    return f"late ack index {late_index} ({late_name}) removed, {len(r.ok_lines)} later backups all newer"


@case("mutation: an acknowledgement after the timeout -> its directory removed, not taken for the next request")
def late_ack():
    detail = late_ack_scenario()
    mutant = must_fail("late-acknowledgement drop switched off", late_ack_scenario, (NS["Checkpointer"], "_drop", lambda self, ack: True))
    return detail + "; " + mutant


def no_phase_scenario():
    r = run_stub(tmp(), no_phase_state=True, steps=60)
    assert "state rejected: no uniform/phaseClotState" in r.out and "CHECKPOINT FAILED" in r.out, r.out
    assert not r.ok_lines and not r.states
    left = [p.name for p in r.case.iterdir() if re.fullmatch(r"[0-9.]+", p.name) and abs(float(p.name) / 0.001 - round(float(p.name) / 0.001)) > 1e-6]
    assert not left, f"the rejected write is still in the case: {left}"
    return "rejected, nothing on Drive, its directory removed"


@case("mutation: a write without uniform/phaseClotState -> rejected")
def no_phase():
    detail = no_phase_scenario()
    return detail + "; " + must_fail("validation switched off", no_phase_scenario, (NS["Checkpointer"], "_invalid", lambda self, d: ""))


@case("mutation: a damaged (cut-off) write in the case -> rejected by restart_driver.classify")
def damaged_write():
    r = run_stub(tmp(), cut_off=True, steps=60)
    assert "state rejected: damaged" in r.out and not r.states, r.out
    return "rejected as damaged"


@case("mutation: a state cut off on Drive (sha mismatch) -> the resume takes the older one")
def cut_off_state():
    root, r = _SHARED["root"], _SHARED["run"]
    drive = root / "drive_cut"
    shutil.copytree(r.drive, drive)
    newest, older = drive / r.states[-1], drive / r.states[-2]
    newest.write_bytes(newest.read_bytes()[: newest.stat().st_size // 2])
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rec = stage(drive, root / "dest_cut")
    older_time = next(s for s in json.loads((r.drive / "checkpoint.json").read_text())["states"] if s["name"] == older.name)["time"]
    assert rec["chosen"] == {CHILD: older_time} and rec["checkpoint_state"].endswith(older.name), rec
    assert f"{newest.name} fails its sha256" in out.getvalue(), out.getvalue()
    assert NS["sha256"](Path(rec["checkpoint_state"])) == (drive / (older.name + ".sha256")).read_text().split()[0]
    return f"{newest.name} refused on its copy, {older.name} taken (write {older_time})"


@case("mutation: both states bad -> the resume is refused")
def both_bad():
    root, r = _SHARED["root"], _SHARED["run"]
    drive = root / "drive_bad"
    shutil.copytree(r.drive, drive)
    for s in r.states:
        (drive / s).write_bytes((drive / s).read_bytes()[:100])
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            stage(drive, root / "dest_bad")
    except RuntimeError as e:
        assert "no state" in str(e) and "sha256" in str(e), e
        return f"refused: {e}"
    raise AssertionError("two bad states were accepted")


@case("mutation: a missing .sha256 is a bad state, and a .partial is never a candidate")
def missing_sha_and_partial():
    root, r = _SHARED["root"], _SHARED["run"]
    drive = root / "drive_sha"
    shutil.copytree(r.drive, drive)
    (drive / (r.states[-1] + ".sha256")).unlink()
    shutil.copy(drive / r.states[-1], drive / "state-9999.tar.gz.partial")
    with contextlib.redirect_stdout(io.StringIO()) as out:
        rec = stage(drive, root / "dest_sha")
    assert rec["checkpoint_state"].endswith(r.states[-2]), rec
    return f"{r.states[-1]} without its sha skipped, state-9999.tar.gz.partial ignored, {r.states[-2]} taken"


@case("mutation: a stub killed with SIGKILL during a copy -> the .partial is ignored")
def killed_copy():
    root, r = _SHARED["root"], _SHARED["run"]
    drive = root / "drive_kill"
    drive.mkdir()
    older = r.states[-2]
    for f in (older, older + ".sha256", "checkpoint.json"):
        shutil.copy(r.drive / f, drive / f)
    child = root / "killed_copy.py"
    child.write_text(
        "import sys, time, shutil\nfrom pathlib import Path\n"
        f"ns = {{'__name__': 'runner_killed', '__file__': {str(nbsel.RUNNER)!r}}}\n"
        f"exec(compile(open({str(nbsel.RUNNER)!r}).read(), {str(nbsel.RUNNER)!r}, 'exec'), ns)\n"
        "def slow(src, dst):\n"
        "    data = Path(src).read_bytes()\n"
        "    Path(dst).write_bytes(data[: len(data) // 2])\n"
        "    print('COPYING', flush=True); time.sleep(60)\n"
        "shutil.copyfile = slow\n"
        f"ns['_copy_partial_then_rename'](Path({str(r.drive / r.states[-1])!r}), Path({str(drive / 'state-0099.tar.gz')!r}))\n")
    proc = subprocess.Popen([sys.executable, str(child)], stdout=subprocess.PIPE, text=True)
    assert proc.stdout.readline().strip() == "COPYING"
    proc.send_signal(signal.SIGKILL)
    proc.wait(timeout=30)
    assert proc.returncode == -signal.SIGKILL
    assert (drive / "state-0099.tar.gz.partial").is_file() and not (drive / "state-0099.tar.gz").exists()
    with contextlib.redirect_stdout(io.StringIO()):
        rec = stage(drive, root / "dest_kill")
    assert rec["checkpoint_state"].endswith(older), rec
    return f"killed mid-copy: state-0099.tar.gz.partial left, {older} taken"


@case("mutation: a request before the first step is never sent")
def before_first_step():
    def scenario():
        root = tmp()
        gate, case_ = build_case(root)
        store = NS["CheckpointStore"](root / "drive", root / "local", KEY, DRIVER, free_fn=lambda _p: 100 * GIB)
        stop, buf, calls = threading.Event(), io.StringIO(), []
        orig = NS["Checkpointer"]._request
        stub_py = root / "stub.py"
        stub_py.write_text(STUB)
        with Patches((NS["Checkpointer"], "_request", lambda self, now: (calls.append(1), orig(self, now))[1])), contextlib.redirect_stdout(buf):
            sup, kids = NS["start_checkpointers"](gate, stop, store, INTERVAL_S, **{**TIMING, "first_delay_s": 0.1})
            proc = subprocess.Popen([sys.executable, str(stub_py), json.dumps(stub_cfg(case_, steps=0, pre_s=1.2))])
            proc.wait(timeout=60)
            stop.set()
            sup.join(timeout=30)
            for k in kids:
                k.join(timeout=30)
        assert not calls and not (case_ / "writeCheckpoint").exists(), f"{len(calls)} request(s) before the first Time row"
        return "log header only for 1.2 s, 12 first-delays long: no request"

    detail = scenario()

    def mutant_init(self, *a, **k):
        NS["Checkpointer"].__orig_init__(self, *a, **k)
        self.first_row_at, self.next_due = self.clock(), self.clock()

    NS["Checkpointer"].__orig_init__ = NS["Checkpointer"].__init__
    try:
        mutant = must_fail("first-row rule switched off", scenario, (NS["Checkpointer"], "__init__", mutant_init), (NS["Checkpointer"], "_due", lambda self, now: True))
    finally:
        del NS["Checkpointer"].__orig_init__
    return detail + "; " + mutant


@case("mutation: a request within two steps of a grid time is not sent")
def near_grid():
    def scenario():
        r = run_stub(tmp(), steps=30, stuck_step=8, stuck_s=0.8)  # shorter than ack_timeout_s (1.0) - first_delay: a request sent in the stall must still stand at its end
        saw = (r.case / "stuck_saw_request.txt").read_text()
        assert saw == "0", "a request was sent while the last row was within two steps of the next frame time (t + 2 deltaT = 0.001)"
        assert r.ok_lines, "no backup was made after the stuck step passed: the guard blocks for ever\n" + r.out
        return f"step 8 (t=0.0008, dt=1e-4, frame 0.001) held 0.8 s with the first request due: none sent; {len(r.ok_lines)} backup(s) after"

    detail = scenario()
    mutant = must_fail("grid rule switched off", scenario, (NS, "checkpoint_grid_blocked", lambda t, dt, grids: False))
    return detail + "; " + mutant


@case("the grid rule itself: on a grid time, one step before, three steps before")
def grid_rule():
    f, grids = NS["checkpoint_grid_blocked"], [0.001, 0.0242]
    assert f(0.001, 1e-4, grids) and f(0.0009, 1e-4, grids) and f(0.0008, 1e-4, grids)
    assert not f(0.0007, 1e-4, grids) and not f(0.0015, 1e-4, grids)
    assert f(0.0242, 1e-6, [0.0242]) and f(0.0242 - 1e-6, 1e-6, [0.0242]) and not f(0.0242 - 3e-6, 1e-6, [0.0242])
    assert NS["checkpoint_grids"](_SHARED["run"].case) == [0.001, 0.0242]
    return "blocked at t=1.0, 0.9, 0.8 ms (dt 0.1 ms), open at 0.7 ms; grids read from the controlDict: [0.001, 0.0242]"


@case("mutation: the solver ends on the backup step -> the directory is kept (and removed when a later row exists)")
def ends_on_backup():
    r = run_stub(tmp(), end_on_ack=True, steps=100)
    assert len(r.ok_lines) == 1 and len(r.states) == 1, (r.ok_lines, r.out)
    name = json.loads((r.drive / "checkpoint.json").read_text())["time"]
    assert (r.case / name / "w").is_file() and (r.case / name / "uniform" / "phaseClotState").is_file(), "the last state was removed"
    assert not (r.case / "writeCheckpoint.busy").exists()
    ctrl = run_stub(tmp(), steps=100, end_after_next_row=True)
    cname = json.loads((ctrl.drive / "checkpoint.json").read_text())["time"]
    assert not (ctrl.case / cname).exists(), "with a later row the directory must go"
    return f"{name} kept after the solver's End; the same run with one more row removed its directory"


@case("mutation: the stub ends during a pack -> the case's member list equals the same run with the thread off; without the Allrun wait it does not")
def ends_during_pack():
    slow_orig = NS["pack_state"]

    def slow(*a, **k):
        time.sleep(1.2)
        return slow_orig(*a, **k)

    with Patches((NS, "pack_state", slow)):
        r = run_stub(tmp(), steps=60, end_after_next_row=True)
        assert r.ok_lines, r.out
        assert r.busy_at_exit and r.nongrid_at_exit, "the solver exited with no backup in flight: the case does not test the wait"
        r_nowait = run_stub(tmp(), steps=60, end_after_next_row=True, allrun_wait=False)
    last = json.loads((r.drive / "checkpoint.json").read_text())["index"] + 1      # the stub stopped one row after the acknowledged step: the control stops there too
    ctrl = run_stub(tmp(), thread=False, steps=last)
    assert r.listing_after_wait == ctrl.listing_after_wait, (set(r.listing_after_wait) ^ set(ctrl.listing_after_wait))
    assert r_nowait.listing_after_wait != ctrl.listing_after_wait, "without the Allrun wait the listing is the same: the case cannot fail"
    return f"{len(r.listing_after_wait)} members equal to the --checkpoint-minutes 0 run; wait took {r.wait_s:.1f} s; without the wait the listing differs by {sorted(set(r_nowait.listing_after_wait) ^ set(ctrl.listing_after_wait))[:2]}"


@case("Allrun: the wait ends when the busy file goes, is capped, removes a leftover request; it sits after foamRun and before run-exit-code.txt and the assessor")
def allrun_wait():
    d = tmp()
    (d / "writeCheckpoint").write_text("")
    (d / "writeCheckpoint.busy").write_text("")
    subprocess.Popen(["bash", "-c", f"sleep 1; rm -f {d}/writeCheckpoint.busy"])
    t0 = time.monotonic()
    subprocess.run(["bash", "-c", allrun_wait_snippet(30)], cwd=d, check=True, timeout=60)
    quick = time.monotonic() - t0
    assert 0.8 < quick < 5 and not (d / "writeCheckpoint").exists(), quick
    (d / "writeCheckpoint.busy").write_text("")
    t0 = time.monotonic()
    subprocess.run(["bash", "-c", allrun_wait_snippet(3)], cwd=d, check=True, timeout=60)
    capped = time.monotonic() - t0
    assert 2.5 < capped < 8, capped
    text = ALLRUN.read_text()
    a, b, c, e = (text.index(x) for x in ("code=${PIPESTATUS[0]}", "# >>> S45 checkpoint wait", 'echo "$code" > run-exit-code.txt', "python3 scripts/assess_case.py"))
    assert a < b < c < e
    assert "PHASE_CLOT_CHECKPOINT" in text
    return f"returns {quick:.1f} s after the busy file goes; capped at the loop bound ({capped:.1f} s for 3 tests); a leftover request removed; ordered foamRun < wait < run-exit-code.txt < assessor"


@case("Drive free space below the floor -> the copy is skipped and said so (the backup directory is still removed)")
def drive_floor():
    r = run_stub(tmp(), free_gib=1.0, steps=60)
    assert "CHECKPOINT SKIPPED (Drive free 1.00 GiB is below 4 GiB" in r.out and not r.ok_lines and not r.states, r.out
    assert not [p for p in r.case.iterdir() if re.fullmatch(r"[0-9.]+", p.name) and abs(float(p.name) / 0.001 - round(float(p.name) / 0.001)) > 1e-6]
    return "skipped and printed, no state on Drive, no backup directory left"


@case("a frame without its closing footer is not packed (printed once); a good one is packed once")
def bad_frame():
    r = run_stub(tmp(), steps=100, bad_frames=[30])
    assert "CHECKPOINT: frame 0.003 not packed" in r.out and r.out.count("frame 0.003 not packed") == 1, r.out
    packed = sorted(p.name for p in (r.drive / "times" / CHILD).glob("*.tar.gz"))
    assert "0.003.tar.gz" not in packed and "0.002.tar.gz" in packed, packed
    return f"0.003 refused, {len(packed)} others packed"


@case("a frame at the latest Time row (the solver may still be writing it) is not packed; an earlier one is; a backup on a grid time is kept, an off-grid one removed")
def frame_latest_and_grid_keep():
    root = tmp()
    gate, case_ = build_case(root)
    for name in ("0.001", "0.002", "0.003"):
        chk.make_frame(case_, name)
    store = NS["CheckpointStore"](root / "drive", root / "local", KEY, DRIVER, free_fn=lambda _p: 100 * GIB)
    cp = NS["Checkpointer"](case_, gate.name, store, 1.0)
    cp.t, cp.grids = 0.002, [0.001, 0.0242]
    with contextlib.redirect_stdout(io.StringIO()):
        cp._frames()
    got = sorted(p.name for p in (root / "drive" / "times" / CHILD).glob("*.tar.gz"))
    assert got == ["0.001.tar.gz", "0.tar.gz"], f"packed {got}: the frame at the latest row (0.002) and the later one (0.003) must wait"
    # _finish on an acknowledgement whose directory is on a grid time (0.001: a frame shares the name) and one that is not (0.0015): a later Time row exists in both
    outcomes = {}
    for name, idx in (("0.001", 10), ("0.0015", 15)):
        chk.make_full(case_, name, idx)
        chk.field(case_ / name / "uniform" / "phaseClotState")
        cp.rows, cp.pending = 6, {"t0": 0.0, "floor": idx, "ack": {"name": name, "index": idx, "rows": 5}, "ack_at": 1.0}
        with contextlib.redirect_stdout(io.StringIO()):
            cp._finish()
        outcomes[name] = (case_ / name).is_dir()
    assert outcomes == {"0.001": True, "0.0015": False}, f"directory kept after its backup: {outcomes} (on a grid it is shared with a frame: kept; off it: removed at once)"
    return "0.002 (latest row) and 0.003 not packed, 0 and 0.001 packed; the backup directory on grid time 0.001 kept, the one at 0.0015 removed"


@case("the first request waits first_delay after the FIRST Time row, not after the log appeared")
def first_delay_from_first_row():
    def scenario():
        r = run_stub(tmp(), steps=60, pre_s=1.0)        # 1.0 s of header before step 1; first_delay 0.4 s; steps 0.03 s apart (13 steps)
        assert r.requests, r.out
        assert r.requests[0] >= 8e-4, f"first request at t={r.requests[0]:.5g} s: the delay was counted from the thread start, not from the first Time row"
        return f"first request at t={r.requests[0]:.5g} s (step {round(r.requests[0] / 1e-4)}) although the header alone lasted 1.0 s > first_delay 0.4 s"

    detail = scenario()
    orig_init = NS["Checkpointer"].__init__

    def mutant_init(self, *a, **k):
        orig_init(self, *a, **k)
        self.first_row_at, self.next_due = self.clock(), self.clock() + self.first_delay_s

    return detail + "; " + must_fail("timer from the thread start", scenario, (NS["Checkpointer"], "__init__", mutant_init))


@case("an exception in the backup thread is printed and the thread goes on; the backup directory of the failed pack is not left for the assessor")
def thread_survives_exception():
    calls, failed = [], []
    real = NS["pack_state"]

    def flaky(case_, gate_name, backup, out):
        calls.append(1)
        if len(calls) == 1:
            failed.append(backup)
            raise OSError("disk full (injected)")
        return real(case_, gate_name, backup, out)

    with Patches((NS, "pack_state", flaky)):
        r = run_stub(tmp(), steps=100)
    assert "CHECKPOINT ERROR" in r.out and "disk full (injected)" in r.out, r.out
    assert len(calls) >= 2 and r.ok_lines, (len(calls), r.out)
    assert failed and not failed[0].exists(), f"{failed[0].name if failed else None} is still in the case: the assessor (inside Allrun) would read it as a write time"
    assert not [n for n in listing(r.case) if n.startswith("writeCheckpoint")], listing(r.case)
    return f"pack failed once (injected OSError): printed, {len(r.ok_lines)} later backup(s) made, the failed backup directory removed, no request or busy file left"


@case("main(): --checkpoint-minutes 0 builds no store and passes checkpoint=None (source pin; main() itself needs Colab)")
def minutes_zero_pin():
    src = nbsel.RUNNER.read_text()
    pin = "checkpoint = None\n            if args.checkpoint_minutes > 0:\n                checkpoint = {"
    assert src.count(pin) == 1, "main() no longer builds the store only for --checkpoint-minutes > 0"
    assert src.count('"na03_width.py", checkpoint=checkpoint)') == 1, "run_children_and_archive is no longer given `checkpoint`"
    assert src.replace("if args.checkpoint_minutes > 0:", "if args.checkpoint_minutes >= 0:").count(pin) == 0
    return "`checkpoint = None; if args.checkpoint_minutes > 0: checkpoint = {...}` once, passed to run_children_and_archive; a `>= 0` mutant breaks the pin"


@case("RESUME_FROM: with RESTART_FROM, on a probe launch, and on BATCH 93 refused; accepted on a seeded launch; no seed passed")
def notebook_refusals():
    cell = nbsel.launch_cell()
    names, fn = nbsel.notebook_names(cell), nbsel.launch_functions(cell)
    plan = fn["launch_plan"]
    args = (names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"], 1)
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    seeded = [(b, l) for b, ls in fn["SEED_LAUNCHES"].items() for l in ls if l in names["LAUNCHES"].get(b, ())]      # every live seeded launch, not the first of each batch
    probes = [(b, l) for b, ls in fn["PROBE_LAUNCHES"].items() for l in ls]
    res = "/content/drive/MyDrive/OpenFOAM_Blood/runs/20261203-080956-am2020-main-case/checkpoint"
    kw = dict(say=lambda _l: None, one_core=one_core)
    # every live launch is tested: a probe launch and BATCH 93 refuse RESUME_FROM, only a seeded launch accepts it
    live = {(b, l) for b, ls in names["LAUNCHES"].items() for l in ls}
    assert live <= set(probes) | set(seeded) | {(93, 1)}, f"live launches with no RESUME_FROM case here: {sorted(live - set(probes) - set(seeded) - {(93, 1)})}"
    rows = [(f"probe launch {b}/{l}", (lambda b=b, l=l: plan(b, l, *args, resume_from=res, **kw)), "PROBE") for b, l in probes if (b, l) in live and b != 111]
    # BATCH 111 (a continuation's later session is the S45 resume of its own earlier session): a probe launch ACCEPTS RESUME_FROM of its own run, and REFUSES one that names the SOURCE run (57a item 2)
    for b, l in probes:
        if b == 111 and (b, l) in live:
            source = fn["PROBE_RUNS"][(b, l)][2]
            rows.append((f"{b}/{l} resumed from its SOURCE run {source}", lambda b=b, l=l, source=source: plan(b, l, *args, resume_from=f"/content/drive/MyDrive/x/{source}-am2020-main-case/case-after-run-AM2020_planar_mural_detachment.tar.gz", **kw), "names the SOURCE run"))
    rows.append(("BATCH 93", lambda: plan(93, 1, *args, resume_from=res, **kw), "RESUME_FROM must be empty"))
    for seeded_batch, seeded_launch in seeded:
        rows.append((f"RESTART_FROM {seeded_batch}/{seeded_launch}", lambda b=seeded_batch, l=seeded_launch: plan(b, l, *args, restart_from="/x/case-after-run-a.tar.gz", resume_from=res, **kw), "RESUME_FROM and RESTART_FROM"))
    refusals = {}
    for label, call, word in rows:
        try:
            call()
        except ValueError as e:
            assert word in str(e), (label, e)
            refusals[label] = True
        else:
            raise AssertionError(f"RESUME_FROM was accepted with {label}")
    for b, l in probes:      # the own-run resume of a BATCH 111 continuation: accepted, the same child, and (cell lines below) --restart-from RESUME_FROM
        if b == 111 and (b, l) in live:
            own = "/content/drive/MyDrive/x/20261211-010101-am2020-main-case/checkpoint"      # a session-1 run id of its own, not the source's
            assert plan(b, l, *args, resume_from=own, **kw)["only"] == names["LAUNCHES"][b][l][0], (b, l)
    for seeded_batch, seeded_launch in seeded:
        got = plan(seeded_batch, seeded_launch, *args, resume_from=res, seed_from="", **kw)
        got2 = plan(seeded_batch, seeded_launch, *args, resume_from=res, seed_from="/c/20261112-121136-am2020-main-case/case-after-run-G.tar.gz", **kw)
        assert got["only"] == got2["only"], (seeded_batch, seeded_launch)
    lines = [ln for ln in cell.splitlines() if ln.startswith("runner_args = runner_args + _plan") or ln.startswith("SEED_FROM = '' if RESUME_FROM")]
    assert len(lines) == 2, lines
    ns = {"_plan": {"runner_args": ["--mkl-threads", "1"]}, "RESTART_FROM": "", "RESUME_FROM": res, "SEED_FROM": "/seed.tar.gz", "CHECKPOINT_MINUTES": 30, "runner_args": []}
    for ln in lines if lines[0].startswith("SEED_FROM") else lines[::-1]:
        exec(ln, ns)
    assert ns["runner_args"] == ["--mkl-threads", "1", "--restart-from", res, "--resume", "--checkpoint-minutes", "30"], ns["runner_args"]
    ns.update(RESUME_FROM="", SEED_FROM="/seed.tar.gz", runner_args=[])
    for ln in lines if lines[0].startswith("SEED_FROM") else lines[::-1]:
        exec(ln, ns)
    assert ns["runner_args"][-4:] == ["--seed-from", "/seed.tar.gz", "--checkpoint-minutes", "30"] and "--restart-from" not in ns["runner_args"], ns["runner_args"]
    acc = f"accepted on every live seeded launch {sorted(seeded)} with and without SEED_FROM" if seeded else "no seeded launch is live, so no live launch accepts it"
    return f"refused on {', '.join(sorted(refusals))}; {acc}; argv has --restart-from <RESUME_FROM> --resume and no --seed-from"


@case("RESUME_FROM under another build key is refused; the same repo_digest with a different zip sha is accepted")
def build_key():
    root, r = _SHARED["root"], _SHARED["run"]
    key = NS["checkpoint_build_key"]
    gh1 = key({"source": "github", "repo_digest": "d" * 64, "package_sha256": "zip-one"})
    gh2 = key({"source": "github", "repo_digest": "d" * 64, "package_sha256": "zip-two"})
    assert gh1 == gh2 == KEY, (gh1, gh2)
    stage(r.drive, root / "dest_k1", gh2)
    for other in ({"source": "github", "repo_digest": "e" * 64}, {"source": "zip", "package_sha256": "zip-one"}):
        try:
            stage(r.drive, root / "dest_k2", other)
        except RuntimeError as e:
            assert "does not span builds" in str(e), e
        else:
            raise AssertionError(f"a resume under {other} was accepted")
    zipdir = root / "drive_zip"
    shutil.copytree(r.drive, zipdir)
    rec = json.loads((zipdir / "checkpoint.json").read_text())
    rec["build_key"] = {"source": "zip", "package_sha256": "zip-one"}
    (zipdir / "checkpoint.json").write_text(json.dumps(rec))
    stage(zipdir, root / "dest_k3", {"source": "zip", "package_sha256": "zip-one"})
    for bad in ({"source": "zip", "package_sha256": "zip-two"}, None):
        try:
            stage(zipdir, root / "dest_k4", bad)
        except RuntimeError:
            pass
        else:
            raise AssertionError(f"a resume under {bad} was accepted")
    return "github: same digest accepted whatever the zip sha, another digest refused, a zip key refused; zip: same sha accepted, another refused, no key refused"


def _renamed_tarball(src_state: Path, out: Path, child: str) -> Path:
    """A copy of a backup state with runs/<CHILD> renamed to runs/<child>: the layout of a returned run's case-after-run tarball for that child."""
    out.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(src_state, "r:gz") as tin, tarfile.open(out, "w:gz") as tout:
        for m in tin:
            m.name = m.name.replace(f"/runs/{CHILD}", f"/runs/{child}", 1)
            tout.addfile(m, tin.extractfile(m) if m.isfile() else None)
    return out


@case("BATCH 111 --resume: a tarball is build-checked from its run folder's runner_result.json; a continuation resumes its OWN run, never its source's; a first restart refuses an own-run tarball")
def resume_flag():
    root, r = _SHARED["root"], _SHARED["run"]
    state = r.drive / r.states[-1]
    cont, source = "W86_TK44_E", "W86_TK44"      # a continuation (restart_source_child W86_TK44 in the controls)
    assert DRIVER.restart_sources([cont], nbsel.CONTROLS)[cont] == source, "the fixture child is not a continuation"

    def run_folder(name, child, key):
        folder = root / "runs" / name
        tar = _renamed_tarball(state, folder / "case-after-run-AM2020_planar_mural_detachment.tar.gz", child)
        if key is not None:
            (folder / "artifacts" / "main_case_v1").mkdir(parents=True, exist_ok=True)
            (folder / "artifacts" / "main_case_v1" / "runner_result.json").write_text(json.dumps(key))
        return tar

    def go(tar, child, resume, key=KEY, label=""):
        os.environ.pop("AM2020_RESTART_FROM", None)
        return NS["stage_restart"](str(tar), [child], DRIVER_PATH, root / f"dest_res_{label}", key, resume=resume)

    def refused(call, word, label):
        try:
            call()
        except RuntimeError as e:
            assert word in str(e), (label, str(e)[:300])
            return
        raise AssertionError(f"{label}: accepted")
    github = {"source": "github", "repo_digest": "d" * 64, "package_sha256": "z"}
    own = run_folder("own", cont, github)
    rec = go(own, cont, True, label="own")
    assert rec["chosen"] == {cont: rec["chosen"][cont]} and (root / "dest_res_own" / cont / DRIVER.RESUME_FILE).is_file(), rec
    refused(lambda: go(own, cont, False, label="own_noflag"), "needs --resume", "an own-run tarball without --resume")
    refused(lambda: go(run_folder("other_build", cont, {"source": "github", "repo_digest": "e" * 64}), cont, True, label="ob"), "does not span builds", "a tarball written under another build")
    refused(lambda: go(run_folder("no_result", cont, None), cont, True, label="nr"), "cannot be read", "a tarball whose run folder has no runner_result.json")
    src_tar = run_folder("source", source, github)
    go(src_tar, cont, False, label="src_first")      # a FIRST session restarts the source's run: accepted, as before
    refused(lambda: go(src_tar, cont, True, label="src_resume"), "SOURCE run", "RESUME of the source run's tarball")
    # a child with no source (MCA_STEADY, a seeded cold start's session 2): the build check alone
    cold = run_folder("cold", CHILD, github)
    go(cold, CHILD, True, label="cold_ok")
    refused(lambda: go(run_folder("cold_other", CHILD, {"source": "github", "repo_digest": "f" * 64}), CHILD, True, label="co"), "does not span builds", "a cold child's tarball under another build")
    go(cold, CHILD, False, label="cold_first")      # without the flag, as before
    # the marker of an earlier call must not be read by the next one (57a item 2, stale marker)
    shared = root / "dest_stale"
    NS["stage_restart"](str(own), [cont], DRIVER_PATH, shared, KEY, resume=True)
    assert (shared / cont / DRIVER.RESUME_FILE).is_file()
    NS["stage_restart"](str(src_tar), [cont], DRIVER_PATH, shared, KEY, resume=False)
    assert not (shared / cont / DRIVER.RESUME_FILE).exists(), "the stale RESUME_FILE survived a second staging into the same folder"
    return "own-run tarball: accepted with --resume, refused without; another build / no runner_result.json refused; the source's tarball refused with --resume, accepted without; a cold child checked by build only; no stale marker"


@case("--checkpoint-minutes: parsed (30 default, 0 off), negative refused; run_children_and_archive starts the threads only when given a store, and ends them")
def runner_wiring():
    # the unfiltered selection runs every active child, so it must pass each reference library those children name (S48_A0, S48_B0P: s47)
    libs = NS["reference_libraries_needed"]("", nbsel.CONTROLS)
    lib_flags = [x for n in sorted(libs) for x in ("--" + NS["REFERENCE_LIBRARIES"][n][4].replace("_", "-"), "/content/openfoam-blood-ref/user-applications/phaseClotAxisymmetricFluid")]
    for argv, ok in (([], True), (["--checkpoint-minutes", "0"], True), (["--checkpoint-minutes", "30"], True), (["--checkpoint-minutes", "-1"], False), (["--checkpoint-minutes", "x"], False)):
        try:
            got = nbsel.runner_accepts(["python3", "run_main_case_colab.py"] + lib_flags + argv)
            assert ok and got.checkpoint_minutes == (float(argv[1]) if argv else 30.0), argv
        except nbsel.LaunchError:
            assert not ok, argv
    root = tmp()
    gate, case_ = build_case(root)
    (case_ / "log.phaseClotAxisymmetricFluid").write_text("Time = 1e-05s\n")
    store = NS["CheckpointStore"](root / "drive", root / "local", KEY, DRIVER)
    seen = []

    def fake_stream(cmd):
        time.sleep(0.5)
        seen.append(sorted(t.name for t in threading.enumerate() if t.name.startswith("checkpoint-")))
        return 0

    with Patches((NS, "stream", fake_stream)), contextlib.redirect_stdout(io.StringIO()):
        NS["run_children_and_archive"](gate, "true", "", Path("/nonexistent"), root / "art", "", Path("/nonexistent"), watched={}, poll_s=0.05,
                                       checkpoint={"store": store, "interval_s": 60.0, **TIMING})
        after = [t.name for t in threading.enumerate() if t.name.startswith("checkpoint-")]
        NS["run_children_and_archive"](gate, "true", "", Path("/nonexistent"), root / "art", "", Path("/nonexistent"), watched={}, poll_s=0.05)
    assert seen[0] == ["checkpoint-MCA_STEADY", "checkpoint-spawner"], seen
    assert seen[1] == [], seen
    assert after == [], f"threads left after the stop event: {after}"
    return "threads {spawner, MCA_STEADY} live during Allrun, joined after it; none without a store"


@case("a stop on the wall clock is recognised in the solver log tail")
def clock_stop():
    d = tmp()
    (d / "a").write_text("x\n" * 10 + "stopAtClockTime(timeIndex=2): stopping now after writing\nTime = 1s\nEnd\n")
    (d / "b").write_text("x\n" * 10 + "End\n")
    assert NS["stopped_on_clock"](d / "a") and not NS["stopped_on_clock"](d / "b")
    return "stopAtClockTime ... stopping now after writing seen; a plain End is not"


def main() -> int:
    t0 = time.monotonic()
    for fn in CASES:
        fn()
    bad = [r for r in RESULTS if not r[0]]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} cases hold in {time.monotonic() - t0:.0f} s")
    for ok, name, detail in bad:
        print(f"FAILED: {name}\n{detail}")
    os.environ.pop("AM2020_RESTART_FROM", None)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
