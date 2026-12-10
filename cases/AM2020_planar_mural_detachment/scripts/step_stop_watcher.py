#!/usr/bin/env python3
"""S25 B76-RT (RT-1): stop a child after a given solver step, by touching the file its `stopAfterStep` function object watches.

WHY A WATCHER. RT-1's A and B must run to step S = N0 + 5 exactly, and dt is adaptive (that is what RT-1b tests), so no endTime
reaches step S reliably. OF-13's stopAtFile function object (the route clot_free_watcher.py uses, proven in returned runs) stops a
run when <case>/<its own name> exists; its action writeNow makes the NEXT step the last, and that step is written
(Time.C L898-920, L1252-1256; measured on fs_G4_kxu_v250: "stopAtFile ... stopping now" logged at timeIndex 7865, step 7866 ran and was
written).

WHAT IT DOES. `step_stop_watcher.py CASE`
  * reads CASE/child.json `stop_after_step` = S (an integer >= 2; or {leg1, leg2} of the Y restart test: leg 2 when CASE/restart.json exists);
  * tails CASE/log.phaseClotAxisymmetricFluid, complete lines only. PHASE_CLOT_DT is printed at the START of each step with the ABSOLUTE
    time index (solver .C L13170: `step=` runTime.timeIndex(), after runTime++), so a restart's first record is step N0 + 1;
  * at the first record with step >= S - 1 it creates CASE/stopAfterStep and writes CASE/step-stop.txt. The solver is then inside step
    S - 1, which takes seconds; the function object runs at the start of the next iteration, so step S is the last and is written;
  * a record with step > S - 1 on its first sight (the watcher started late) is touched all the same and noted `late`;
  * exits 0 after the touch; exits 2 on a malformed child.json; gives up at its DEADLINE so it cannot outlive its case. The deadline is the case's OWN clock budget plus a margin
    (probe design 2026-11-19-probe-held-clot-fixed-dt.md rev. 3, R3.3): --max-wait-s if given (dry runs, manual use); else `stopTime` of the `wallBudget` function object of CASE/system/controlDict
    + --margin-s (default 600 s); else child.json `wall_budget_h` x 3600 + the margin; else it REFUSES (exit 2, the message names both sources). The old fixed 3600 s default is gone: it ended
    FD_W's watcher at 3600 s of a 9000 s run, silently (run 20261120-205355: empty log.stepWatcher, the stop never touched). It now prints (stdout, flushed; Allrun redirects it to log.stepWatcher):
    a `start` line with the deadline and where it came from, a line on the touch, and `GAVE UP` (exit 3) when the deadline passes. Allrun kills it when the solver ends, so GAVE UP is the backstop only.
A late watcher costs steps beyond S, never steps before it: every RT-1 gate reads steps by index, and purgeWrite keeps the last 10 writes.

Standard library only (it runs under Allrun's plain python3).
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from pathlib import Path

LOG_NAME = "log.phaseClotAxisymmetricFluid"
STOP_FILE = "stopAfterStep"      # the function object's own name: stopAtFile.C L81
REASON_FILE = "step-stop.txt"
RECORD = re.compile(r"^PHASE_CLOT_DT step=(\d+) ")


class Tail:
    """Feed it text as it arrives; it returns the step numbers of the COMPLETE PHASE_CLOT_DT lines only."""

    def __init__(self) -> None:
        self.partial = ""

    def feed(self, text: str) -> list[int]:
        self.partial += text
        *lines, self.partial = self.partial.split("\n")
        return [int(m.group(1)) for m in (RECORD.match(ln) for ln in lines) if m]


# THE bound of a step stop, ONE constant (BATCH 111, carried over from docket 20261207-0910-b109-b110-first-return report 03 section 2): stopAtFile acts one step late and the first PHASE_CLOT_DT record is step 1, so a stop after step 1
# cannot be armed. create_cases.py (wide_schedule_refusal), assess_case.py (step_watcher_defect) and dry_run.py (synthesise_child) read THIS name; they carry no number of their own.
MIN_STOP_AFTER_STEP = 2


def stop_step_of(case: Path) -> int:
    try:
        spec = json.loads((case / "child.json").read_text())
        s = spec["stop_after_step"]
    except (OSError, ValueError, KeyError) as error:
        raise SystemExit(f"step_stop_watcher: {case / 'child.json'} needs stop_after_step ({error!r})") from error
    if isinstance(s, dict):
        # THE Y RESTART TEST (design 2026-10-14-case-symmetric-y-plug.md section 5 item 2): S PER LEG, {leg1, leg2}. restart_driver compares the dictionaries but not child.json, so
        # the two legs run under identical dictionaries and differ only here. Leg 2 is the case that holds restart.json (restart_driver --apply writes it before this watcher starts).
        if set(s) != {"leg1", "leg2"}:
            raise SystemExit(f"step_stop_watcher: stop_after_step {s!r} must be an integer or exactly {{leg1, leg2}}")
        s = s["leg2"] if (case / "restart.json").is_file() else s["leg1"]
    if isinstance(s, bool) or not isinstance(s, int) or s < MIN_STOP_AFTER_STEP:
        raise SystemExit(f"step_stop_watcher: stop_after_step {s!r} must be an integer >= {MIN_STOP_AFTER_STEP}")
    return s


def touch(case: Path, stop: int, step: int, first_sight: bool) -> None:
    (case / REASON_FILE).write_text(
        f"STEP-STOP: touched {STOP_FILE} at PHASE_CLOT_DT step={step} (stop_after_step {stop}; the last step run is {stop} when this "
        f"is on time){' [LATE: the first record seen was already at or past the trigger]' if first_sight and step > stop - 1 else ''}\n")
    (case / STOP_FILE).touch()


WALL_BUDGET = re.compile(r"\bwallBudget\s*\{[^{}]*?\bstopTime\s+([0-9]+)\s*;")      # the generator writes the block without nested braces (create_cases.py functions_body)


def budget_of(case: Path) -> tuple[float, str] | None:
    """The case's own clock budget in seconds and where it came from: the controlDict's wallBudget stopTime first (what the solver obeys), else child.json wall_budget_h x 3600; None if neither is readable.
    Where both exist and differ by more than 1 s the controlDict wins and the text says so."""
    cd = None
    try:
        m = WALL_BUDGET.search((case / "system" / "controlDict").read_text(errors="replace"))
        cd = float(m.group(1)) if m else None
    except OSError:
        pass
    cj = None
    try:
        v = json.loads((case / "child.json").read_text()).get("wall_budget_h")
        if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and v > 0:
            cj = v * 3600.0
    except (OSError, ValueError, AttributeError):
        pass
    if cd is not None:
        note = f"stopTime {cd:g} from system/controlDict"
        if cj is not None and abs(cj - cd) > 1.0:
            note += f"; child.json wall_budget_h gives {cj:g} s and is NOT used"
        return cd, note
    if cj is not None:
        return cj, f"wall_budget_h x 3600 = {cj:g} from child.json"
    return None


def refuse(message: str) -> None:
    """Exit 2 with the message on stderr (Allrun's `2>&1` puts it in log.stepWatcher)."""
    print(f"step_stop_watcher: {message}", file=sys.stderr, flush=True)
    raise SystemExit(2)


def positive_finite(name: str, value: float) -> float:
    if not math.isfinite(value) or value <= 0:
        refuse(f"{name} {value!r} must be a positive finite number of seconds")
    return value


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", type=Path)
    ap.add_argument("--poll-s", type=float, default=0.05)
    ap.add_argument("--max-wait-s", type=float, default=None, help="the deadline in seconds; default: the case's clock budget + --margin-s")
    ap.add_argument("--margin-s", type=float, default=600.0, help="added to the case's clock budget (covers the clock stop's overshoot and its write); default 600")
    args = ap.parse_args(sys.argv[1:] if argv is None else argv)
    case = args.case.resolve()
    stop = stop_step_of(case)
    margin = positive_finite("--margin-s", args.margin_s)
    if args.max_wait_s is not None:
        wait, source = positive_finite("--max-wait-s", args.max_wait_s), "--max-wait-s"
    else:
        b = budget_of(case)
        if b is None:
            refuse(f"no deadline: {case / 'system' / 'controlDict'} has no wallBudget stopTime, {case / 'child.json'} has no wall_budget_h, and --max-wait-s was not given; "
                   f"a watcher must live as long as its solver, so it will not guess")
        wait, source = b[0] + margin, f"{b[1]} + margin {margin:g} s"
    log = case / LOG_NAME
    tail, pos, seen_any, last = Tail(), 0, False, None
    t0 = time.monotonic()
    deadline = t0 + wait
    print(f"step_stop_watcher: start case={case} stop_after_step={stop} deadline={wait:g} s ({source})", flush=True)
    while time.monotonic() < deadline:
        if log.is_file() and log.stat().st_size > pos:
            with log.open("r", errors="replace") as fh:
                fh.seek(pos)
                chunk = fh.read()
                pos = fh.tell()
            for step in tail.feed(chunk):
                last = step
                if step >= stop - 1:
                    touch(case, stop, step, not seen_any)
                    print(f"step_stop_watcher: touched stopAfterStep at PHASE_CLOT_DT step={step}", flush=True)
                    return 0
                seen_any = True
        time.sleep(args.poll_s)
    print(f"step_stop_watcher: GAVE UP after {time.monotonic() - t0:.1f} s (deadline {wait:g} s): last PHASE_CLOT_DT step={'none' if last is None else last}, "
          f"stop_after_step {stop}; stopAfterStep NOT touched", flush=True)
    return 3


if __name__ == "__main__":
    raise SystemExit(main())
