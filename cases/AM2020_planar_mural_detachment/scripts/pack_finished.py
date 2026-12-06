#!/usr/bin/env python3
"""Repair R, R3 (research/designs/2026-12-03-S45-checkpoint-and-resume.md, "Repair R, rev. 1"): one pack of a FINISHED child, made by Allrun itself.

Allrun calls it right after a child's run-exit-code.txt is written, under `timeout 600`, only when the runner exported AM2020_FINISHED_DIR (the Drive
directory <run_drive>/checkpoint/finished). It packs, with the runner's own pack_state, every file of the child outside a time directory (dictionaries, every log,
postProcessing, child.json, run-exit-code.txt) plus the child's latest FULL intact write (restart_driver.choose; none, or no `Time =` row in the solver log: no
time directory), then writes <child>.tar.gz, <child>.tar.gz.sha256 and <child>.json to the Drive directory (each as .partial, then renamed; the .json last).
Nothing in the case is removed or changed. It never fails a child: every failure is a printed CHECKPOINT line and the exit status is 0.

  python3 -B pack_finished.py <runs/child> [<finished dir>]     (the directory defaults to $AM2020_FINISHED_DIR)
"""
from __future__ import annotations

import json
import os
import shutil
import signal
import sys
import tempfile
import time
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOLVER_LOGS = ("log.phaseClotAxisymmetricFluid", "log.foamRun")


def has_time_row(case: Path) -> bool:
    for name in SOLVER_LOGS:
        log = case / name
        if log.is_file():
            with log.open("rb") as fh:
                if any(line.startswith(b"Time = ") for line in fh):
                    return True
    return False


def beside_others(case: Path) -> bool:
    """Another child of the same launch is running: it has a solver log and no run-exit-code.txt."""
    return any(d != case and d.is_dir() and not (d / "run-exit-code.txt").exists() and any((d / n).is_file() for n in SOLVER_LOGS) for d in case.parent.iterdir())


def pack(case: Path, finished: Path, free_fn=None) -> str:
    """-> the line to print (a CHECKPOINT line). Raises on any failure; main() turns it into a CHECKPOINT FAILED line."""
    sys.path.insert(0, str(HERE))      # inside the try of main(): an import error is a CHECKPOINT FAILED line, not a traceback
    import restart_driver
    import run_main_case_colab as runner      # pack_state, sha256, _copy_partial_then_rename, CHECKPOINT_MIN_FREE_GIB: reused, not copied
    started, name, beside = time.monotonic(), f"{case.name}.tar.gz", beside_others(case)
    finished.mkdir(parents=True, exist_ok=True)
    free = (free_fn or (lambda path: shutil.disk_usage(path).free))(finished) / 2**30
    if free < runner.CHECKPOINT_MIN_FREE_GIB:
        return f"CHECKPOINT SKIPPED (Drive free {free:.2f} GiB is below {runner.CHECKPOINT_MIN_FREE_GIB:g} GiB; finished pack of {case.name} not copied)"
    state, index = None, None
    if has_time_row(case):
        try:
            state, verdicts = restart_driver.choose(case)
            index = next(v["index"] for v in verdicts if v["name"] == state.name)
        except restart_driver.RestartError:
            state = None
    tmp = Path(tempfile.mkdtemp(prefix="pack-finished-"))
    try:
        local = tmp / name
        runner.pack_state(case, case.parent.parent.name, state, local)
        digest = runner.sha256(local)
        local.with_name(name + ".sha256").write_text(f"{digest}  {name}\n")
        pack_s = time.monotonic() - started
        code = (case / "run-exit-code.txt").read_text().strip() if (case / "run-exit-code.txt").is_file() else None
        record = {"child": case.name, "time": state.name if state else None, "step": index, "bytes": local.stat().st_size, "sha256": digest,
                  "exit_code": code, "wall_clock": datetime.now().isoformat(timespec="seconds"), "beside_other_children": beside}
        (tmp / (case.name + ".json")).write_text(json.dumps(record, indent=1) + "\n")
        for member in (name, name + ".sha256", case.name + ".json"):       # the .json last: it marks the set complete
            runner._copy_partial_then_rename(tmp / member, finished / member)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
        for member in (name, name + ".sha256", case.name + ".json"):
            (finished / (member + ".partial")).unlink(missing_ok=True)
    where = f"t={float(state.name) * 1e3:.4f} step={index}" if state else "t=none step=none (no state: no `Time =` row, or no full intact write)"
    line = f"CHECKPOINT FINISHED {case.name} {where} bytes={record['bytes']} pack={time.monotonic() - started:.1f} driveFree={free:.1f} -> {finished / name}"
    return line + ("\nCHECKPOINT: finished pack ran beside other children" if beside or beside_others(case) else "")


def _terminated(*_):
    raise TimeoutError("terminated (the 600 s limit)")


def main(argv: list) -> int:
    signal.signal(signal.SIGTERM, _terminated)
    try:
        finished = argv[2] if len(argv) > 2 else os.environ.get("AM2020_FINISHED_DIR", "")
        if len(argv) < 2 or not finished:
            print("CHECKPOINT SKIPPED (finished pack: usage pack_finished.py <child dir> [<finished dir>], or AM2020_FINISHED_DIR)", flush=True)
        else:
            print(pack(Path(argv[1]).resolve(), Path(finished)), flush=True)
    except BaseException as error:     # never fails a child (the status is ignored by Allrun as well)
        print(f"CHECKPOINT FAILED (finished pack: {type(error).__name__}: {error})", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
