#!/usr/bin/env python3
"""S46 Gate 2b: the byte test of an existing child on the new binary (design research/designs/2026-12-04-S46-fibre-network-volume-law.md section 9, "Gate 2b, made concrete").

The new binary runs the unchanged child W86_BM from t = 0 for 20 steps (child S46_G2B). Every PHASE_CLOT_* line of those steps must be byte-equal to the OLD
binary's log of W86_BM, clock fields apart. FAILS on any difference: a changed byte, a line in one log and not in the other, a different number of steps.

THE REFERENCE FILE it needs from the old run (run 20261204-062647, W86_BM, Drive MyDrive/OpenFOAM_Blood/runs/20261204-062647-am2020-main-case/checkpoint/):
  state-0015.tar.gz (or state-0016.tar.gz), member
  case-after-run-AM2020_planar_mural_detachment/runs/W86_BM/log.phaseClotAxisymmetricFluid
Extract that one member to any path and pass it as --reference (the log starts at step 1 and holds 1538 steps; only its first 20 are read).
The NEW log is S46_G2B's runs/S46_G2B/log.phaseClotAxisymmetricFluid from the returned run.

What is compared: from the start of the log to the line `Time = ` of step STEPS+1 (reference) / to the end of the log (new: it stops after step 20), every line that begins
`PHASE_CLOT_`, in order, as bytes, except the clock fields: the whole of PHASE_CLOT_COST (wall seconds of each part of the step) and PHASE_CLOT_CHECKPOINT (the wall-clock
checkpoint index), and the VALUES of the wall-clock keys of CLOCK_KEYS (PHASE_CLOT_S19 tSolve, tNumeric, tSymbolic: seconds of the direct solve), which are masked; the rest of
those lines is compared. Nothing else is compared (the fields at step 20 cannot be: the old run wrote none there).

AMENDED 2026-12-05 after the first return (run 20261205-092506). The form above returned 1 on two differences. A verdict from this file belongs to the AMENDED gate
(design section 12; red team report 41 of docket 20261204-1015-np-tension-volume-loss: PASS WITH LIMITS).
  - PHASE_CLOT_S19 rssGB is getrusage's peak resident set of the process (.C 16866-16910): memory as the operating system measured it. It depends on the machine and on the
    binary (a new binary has another footprint by construction), so it is not byte-compared; it must agree within RSS_TOL_GB. Seen: new minus reference -0.08 to -0.37 MB over
    the 20 steps, no growth; the one same-build pair on record (W86_CA_DC, W86_M22: different cards) differs by 0.50 to 0.76 MB. That it varies between two runs of ONE build on
    ONE card is SUSPECTED, not measured.
  - The lines of WRITE_TAGS print only at a write time (.C 21561: `if (runTime.writeTime()) reportContentMoments();`). The new run's stop writes its last step. Such a line is
    left out ONLY in the last step read of the NEW log, ONLY when the reference has none in that step, and at most one per tag. Its content has no reference: NOT checked.
BLIND TO (stated, not hidden): the content of that write-time line and the fields written at the stop; a memory change under RSS_TOL_GB; a log cut off after the last step (the
run's exit code covers it); every code path the compared steps do not run (from t = 0: torn faces, rupture, restart).

Usage:  check_s46_gate2b.py --reference OLD_LOG --new NEW_LOG [--steps 20]      exit 0 = byte-equal, 1 = a difference (printed), 2 = unreadable input
        check_s46_gate2b.py --self-test                                          exit 0 = the comparison passes the identity and every mutation is killed
Standard library only.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

CLOCK_TAGS = (b"PHASE_CLOT_COST", b"PHASE_CLOT_CHECKPOINT")     # wall-clock fields; a tag is the first token of the line
CLOCK_KEYS = {b"PHASE_CLOT_S19": (b"tSolve", b"tNumeric", b"tSymbolic", b"rssGB")}     # machine-measured VALUES (wall clock; rssGB = peak resident set, getrusage) inside a compared line (.C PHASE_CLOT_S19: st.tSolve, st.tNum, st.tSym); masked, the key stays
_CLOCK_RE = {tag: re.compile(rb" (" + b"|".join(keys) + rb")=[^ ]*") for tag, keys in CLOCK_KEYS.items()}
WRITE_TAGS = (b"PHASE_CLOT_S261_CONTENT",)     # printed only at a write time; the stop of the new run writes its last step
RSS_TOL_GB = 0.002     # shortcut: 2 MB is 1.8x the largest difference between any two logs on record (1.10 MB) and 2.6x the one same-build pair (0.76 MB); set it from a same-card pair (S47_GA, S47_GC) when one exists
_RSS_RE = re.compile(rb" rssGB=([^ ]*)")
TIME_LINE = b"Time = "
REAL_LOG = Path(__file__).resolve().parents[1] / "preflight/20261202-215401-am2020-main-case/case-after-run-AM2020_planar_mural_detachment/runs/W86_M22/log.phaseClotAxisymmetricFluid"      # a real log of this solver (W86_M22), for the self-test replay


def phase_lines(data: bytes, steps: int | None) -> tuple[list[bytes], int, int]:
    """(the PHASE_CLOT_* lines in order, clock lines left out; the number of `Time = ` lines seen; the index in the list where the last step read starts), reading up to the line of step steps+1 (exclusive) when steps is given."""
    out, n, last = [], 0, 0
    for line in data.split(b"\n"):
        if line.startswith(TIME_LINE):
            n += 1
            if steps is not None and n > steps:
                break
            last = len(out)
        elif line.startswith(b"PHASE_CLOT_") and line.split(b" ", 1)[0] not in CLOCK_TAGS:
            tag = line.split(b" ", 1)[0]
            out.append(_CLOCK_RE[tag].sub(rb" \1=<clock>", line) if tag in _CLOCK_RE else line)
    return out, n, last


def rss_values(data: bytes, steps: int) -> list[float]:
    """rssGB of each PHASE_CLOT_S19 line up to step `steps`; an unreadable value is nan (and then fails the tolerance)."""
    out, n = [], 0
    for line in data.split(b"\n"):
        if line.startswith(TIME_LINE):
            n += 1
            if n > steps:
                break
        elif line.startswith(b"PHASE_CLOT_S19 "):
            m = _RSS_RE.search(line)
            try:
                out.append(float(m.group(1)) if m else float("nan"))
            except ValueError:
                out.append(float("nan"))
    return out


def compare(ref: bytes, new: bytes, steps: int) -> list[str]:
    """The differences, as words; [] = byte-equal. The new log is read whole up to its step steps+1 (it stops at `steps`)."""
    a, na, la = phase_lines(ref, steps)
    b, nb, lb = phase_lines(new, steps)
    is_w = lambda x: x.split(b" ", 1)[0] in WRITE_TAGS
    # the write of the stop: a write-time line in the new log's last step, only when the reference did not write there, at most one per tag
    if not any(is_w(x) for x in a[la:]) and sum(is_w(x) for x in b[lb:]) <= len(WRITE_TAGS):
        b = b[:lb] + [x for x in b[lb:] if not is_w(x)]
    problems = []
    ra, rb = rss_values(ref, steps), rss_values(new, steps)
    bad = [i for i, (x, y) in enumerate(zip(ra, rb)) if not abs(x - y) <= RSS_TOL_GB]
    if bad:
        problems.append(f"rssGB (peak memory) differs by more than {RSS_TOL_GB} GB at S19 line {bad[0] + 1} ({len(bad)} lines in all): reference {ra[bad[0]]} new {rb[bad[0]]}")
    if na < steps:
        problems.append(f"the reference log holds {na} steps, fewer than {steps}")
    if nb < steps:
        problems.append(f"the new log holds {nb} steps (`Time = ` lines up to the stop), fewer than {steps}")
    if len(a) != len(b):
        problems.append(f"{len(a)} PHASE_CLOT lines in the reference against {len(b)} in the new log")
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            k = next((j for j in range(min(len(x), len(y))) if x[j] != y[j]), min(len(x), len(y)))
            problems.append(f"PHASE_CLOT line {i + 1} ({x.split(b' ', 1)[0].decode()}) differs at byte {k}: reference ...{x[max(0, k - 20):k + 30]!r} new ...{y[max(0, k - 20):k + 30]!r}")
            if len(problems) >= 6:
                break
    return problems


def _fixture(steps: int = 22, drop_clock: bool = False) -> bytes:
    """A small log in the shape of the real one: construction lines, then per step a Time line, PHASE_CLOT lines (one clock line each) and solver lines."""
    L = [b"/*---*/", b"PHASE_CLOT_CONFIG alpha=1 beta=2", b"PHASE_CLOT_S34_CONFIG hull=1", b"PHASE_CLOT_CHECKPOINT time=1e-05 index=13"]
    for s in range(1, steps + 1):
        L += [b"Time = %de-06s" % s, b"Courant Number mean: 0.0%d" % s]
        L.append(b"PHASE_CLOT_S19 time=%de-06 step=%d mode=blockCoupled tSolve=2.%d33371826 tNumeric=10.5167 tSymbolic=4.8368 symbolicCount=1 linRes=1.5e-12 rssGB=3.0428 rowSumMin=5.5" % (s, s, s))
        L += [b"PHASE_CLOT_S23 time=%de-06 step=%d vol=1.2500000000000000" % (s, s),
              b"PHASE_CLOT_NETWORK time=%de-06 lc=3.1798767299439 x=%d.0000000000000001" % (s, s)]
        if not drop_clock:
            L.append(b"PHASE_CLOT_COST time=%de-06 step=%d.123456 skeleton=0.4" % (s, 14 + s))
        L.append(b"ExecutionTime = %d s  ClockTime = %d s" % (s * 15, s * 15))
    return b"\n".join(L) + b"\n"


def self_test() -> int:
    base = _fixture()
    new = _fixture(steps=20)          # the new run stops after 20 steps; the reference has more
    fails = []

    def expect(label: str, ref: bytes, newer: bytes, want_equal: bool, steps: int = 20):
        got = compare(ref, newer, steps)
        ok = (got == []) == want_equal
        print(("ok    " if ok else "FAIL  ") + f"{label}: " + ("byte-equal" if not got else got[0][:110]))
        if not ok:
            fails.append(label)

    expect("identity (reference holds 22 steps, new 20)", base, new, True)
    expect("clock fields differ (every PHASE_CLOT_COST value and the CHECKPOINT index changed)", base, new.replace(b"step=15.123456", b"step=99.5").replace(b"index=13", b"index=14"), True)
    expect("S19 wall-clock values differ (tSolve, tNumeric, tSymbolic of every step)", base, new.replace(b"tNumeric=10.5167", b"tNumeric=11.2529").replace(b"tSymbolic=4.8368", b"tSymbolic=5.1754").replace(b"tSolve=2.7", b"tSolve=9.9"), True)
    expect("MUTATION a non-clock value of a PHASE_CLOT_S19 line changed (step 9 linRes)", base, new.replace(b"tSolve=2.933371826 tNumeric=10.5167 tSymbolic=4.8368 symbolicCount=1 linRes=1.5e-12", b"tSolve=2.933371826 tNumeric=10.5167 tSymbolic=4.8368 symbolicCount=1 linRes=1.6e-12"), False)
    expect("rssGB differs in every step (peak resident set: a machine measurement)", base, new.replace(b"rssGB=3.0428", b"rssGB=3.0426039999999999"), True)
    expect("MUTATION the value NEXT to rssGB changed (rowSumMin, step 9)", base, new.replace(b"linRes=1.5e-12 rssGB=3.0428 rowSumMin=5.5\nPHASE_CLOT_S23 time=9e-06", b"linRes=1.5e-12 rssGB=3.0428 rowSumMin=5.6\nPHASE_CLOT_S23 time=9e-06"), False)
    expect("MUTATION the rssGB KEY renamed (the mask keeps the key)", base, new.replace(b"linRes=1.5e-12 rssGB=3.0428 rowSumMin=5.5\nPHASE_CLOT_S23 time=9e-06", b"linRes=1.5e-12 rssGBX=3.0428 rowSumMin=5.5\nPHASE_CLOT_S23 time=9e-06"), False)
    expect("the stop's write: a WRITE_TAGS line in the LAST step of the new log", base, new + b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\n", True)
    expect("MUTATION a write-time line three times in the last step", base, new + b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\n" * 3, False)
    both = base.replace(b"Time = 21e-06s\n", b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\n" + b"Time = 21e-06s\n")
    expect("the reference ALSO wrote at step 20 (both carry the line: it is compared)", both, new + b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\n", True)
    expect("MUTATION both wrote at step 20 and one digit of the line differs", both, new + b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\n".replace(b"3.2e-15", b"3.3e-15"), False)
    expect("MUTATION the reference wrote at step 20 and the new log did not", both, new, False)
    expect("MUTATION rssGB 30 GB higher at every step (a leak)", base, new.replace(b"rssGB=3.0428", b"rssGB=33.0428"), False)
    expect("MUTATION rssGB 3 MB higher at every step (above the 2 MB tolerance)", base, new.replace(b"rssGB=3.0428", b"rssGB=3.0458"), False)
    expect("MUTATION rssGB unreadable", base, new.replace(b"rssGB=3.0428", b"rssGB=abc"), False)
    expect("MUTATION a WRITE_TAGS line in a step that is NOT the last (step 7)", base, new.replace(b"Time = 8e-06s\n", b"PHASE_CLOT_S261_CONTENT step=7 time=7e-06 content=3.2e-15\nTime = 8e-06s\n"), False)
    expect("MUTATION another tag added in the last step (not a write-time tag)", base, new + b"PHASE_CLOT_S46_STEP memoHits=0\n", False)
    expect("MUTATION a clock KEY renamed in an S19 line (the mask keeps the key)", base, new.replace(b"step=9 mode=blockCoupled tSolve=", b"step=9 mode=blockCoupled tSolveX="), False)
    # the real log (the defect of report 26 D2): the same log against itself, only the S19 wall-clock values x1.07 and stopped after step 20, must be byte-equal; one non-clock S19 digit must not
    if not REAL_LOG.is_file():
        print(f"FAIL  the real-log replay needs {REAL_LOG} (absent)")
        fails.append("real log absent")
    else:
        real = REAL_LOG.read_bytes()
        cut = real[:real.index(b"\n" + TIME_LINE, max(0, [m.start() for m in re.finditer(rb"(?m)^Time = ", real)][20] - 1))]      # up to step 21's Time line: a run stopped after step 20
        scaled = re.sub(rb"(?m)^(PHASE_CLOT_S19 .*)$", lambda m: _CLOCK_RE[b"PHASE_CLOT_S19"].sub(lambda k: b" " + k.group(1) + b"=" + repr(float(k.group(0).split(b"=")[1]) + 0.0004 if k.group(1) == b"rssGB" else float(k.group(0).split(b"=")[1]) * 1.07).encode(), m.group(1)), cut)
        n19 = len(re.findall(rb"(?m)^PHASE_CLOT_S19 ", cut))
        assert n19 >= 20 and scaled != cut, (n19, "the replay changed nothing")
        expect(f"real W86_M22 log, first 20 steps ({n19} PHASE_CLOT_S19 lines), S19 wall-clock values x1.07 and rssGB +0.0004 GB", real, scaled, True)
        k = scaled.index(b" linRes=", scaled.index(b"\nPHASE_CLOT_S19 ")) + len(b" linRes=")
        expect("MUTATION real log: the first digit of the first S19 linRes changed", real, scaled[:k] + (b"1" if scaled[k:k + 1] != b"1" else b"2") + scaled[k + 1:], False)
    expect("a line that is not PHASE_CLOT_ differs (ExecutionTime, Courant)", base, new.replace(b"ClockTime = 30 s", b"ClockTime = 31 s").replace(b"mean: 0.05", b"mean: 0.06"), True)
    expect("MUTATION one digit of one physics value changed (step 7 vol)", base, new.replace(b"step=7 vol=1.2500000000000000", b"step=7 vol=1.2500000000000002"), False)
    expect("MUTATION the last printed digit of a long value at the LAST step (step 20)", base, new.replace(b"x=20.0000000000000001", b"x=20.0000000000000002"), False)
    expect("MUTATION a PHASE_CLOT line dropped", base, new.replace(b"PHASE_CLOT_NETWORK time=3e-06 lc=3.1798767299439 x=3.0000000000000001\n", b""), False)
    expect("MUTATION a PHASE_CLOT line added (a new tag: what a new print under today's law would be)", base, new.replace(b"Time = 5e-06s\n", b"Time = 5e-06s\nPHASE_CLOT_S46_CONFIG kappa=0.98\n"), False)
    expect("MUTATION two lines swapped (order)", base, new.replace(b"PHASE_CLOT_S23 time=4e-06 step=4 vol=1.2500000000000000\nPHASE_CLOT_NETWORK time=4e-06 lc=3.1798767299439 x=4.0000000000000001\n",
                                                                  b"PHASE_CLOT_NETWORK time=4e-06 lc=3.1798767299439 x=4.0000000000000001\nPHASE_CLOT_S23 time=4e-06 step=4 vol=1.2500000000000000\n"), False)
    expect("MUTATION the new run stopped after 19 steps", base, _fixture(steps=19), False)
    expect("a new run that stopped a step late (21 steps; only the first 20 are compared, as the stop watcher polls)", base, _fixture(steps=21), True)
    expect("MUTATION a construction line (before step 1) differs", base, new.replace(b"alpha=1", b"alpha=2"), False)
    expect("MUTATION a trailing space on a line", base, new.replace(b"hull=1\n", b"hull=1 \n"), False)
    expect("MUTATION the LAST PHASE_CLOT line of step 20 dropped (only the line count sees it)", base, new.replace(b"PHASE_CLOT_NETWORK time=20e-06 lc=3.1798767299439 x=20.0000000000000001\n", b""), False)
    expect("MUTATION the `Time = ` line of step 20 missing, its PHASE_CLOT lines present (only the step count sees it)", base, new.replace(b"Time = 20e-06s\n", b""), False)
    expect("MUTATION the reference too short (19 steps)", _fixture(steps=19), new, False)
    # the comparison itself, mutated in its source: each edit must make a mutation above pass or an identity fail
    src = Path(__file__).read_text()
    edits = [("CLOCK_TAGS = (b\"PHASE_CLOT_COST\", b\"PHASE_CLOT_CHECKPOINT\")", "CLOCK_TAGS = ()", "no clock exemption: the clock fixture must then FAIL"),
             ("CLOCK_KEYS = {b\"PHASE_CLOT_S19\": (b\"tSolve\", b\"tNumeric\", b\"tSymbolic\", b\"rssGB\")}", "CLOCK_KEYS = {}", "no S19 clock mask: the S19 clock fixture must then FAIL"),
             ("WRITE_TAGS = (b\"PHASE_CLOT_S261_CONTENT\",)", "WRITE_TAGS = ()", "no write-time exemption: the stop's write must then FAIL"),
             ("b = b[:lb] " "+ [x for x in b[lb:] if", "b = [x for x " "in b if", "the exemption in every step: a write-time line at step 7 must then pass"),
             ("RSS_TOL_GB " "= 0.002", "RSS_TOL_GB " "= 1e9", "no memory tolerance: the 30 GB leak must then pass"),
             ("if not any(is_w(x) for x in a[la:]) " "and", "if True " "and", "the exemption although the reference wrote there: two equal logs that both wrote must then differ"),
             ("if x " "!= y:", "if x[:20] " "!= y[:20]:", "a prefix compare: the last-digit mutation must then pass"),
             ("if len(a) " "!= len(b):", "if False:", "no line-count check: the dropped / added line mutations must then pass"),
             ("if nb " "< steps:", "if False:", "no step-count check: the 19-step mutation must then pass")]
    for old, new_src, why in edits:
        assert src.count(old) == 1, old
        ns = {"__name__": "mutant", "__file__": __file__}
        exec(compile(src.replace(old, new_src), "<mutant>", "exec"), ns)
        cmp_ = ns["compare"]
        outcomes = [(cmp_(base, new, 20) == []),                                                                                                   # identity (want equal)
                    (cmp_(base, new.replace(b"step=15.123456", b"step=99.5"), 20) == []),                                                         # clock-only change (want equal)
                    (cmp_(base, new.replace(b"tNumeric=10.5167", b"tNumeric=11.2529"), 20) == []),                                                 # S19 clock-only change (want equal)
                    (cmp_(base, new.replace(b"x=20.0000000000000001", b"x=20.0000000000000002"), 20) == []),                                     # last-digit (want different)
                    (cmp_(base, new.replace(b"PHASE_CLOT_NETWORK time=3e-06 lc=3.1798767299439 x=3.0000000000000001\n", b""), 20) == []),        # dropped line (want different)
                    (cmp_(base, _fixture(steps=19), 20) == []),                                                                                  # short run (want different)
                    (cmp_(base, new.replace(b"PHASE_CLOT_NETWORK time=20e-06 lc=3.1798767299439 x=20.0000000000000001\n", b""), 20) == []),     # the last line dropped (want different)
                    (cmp_(base, new.replace(b"Time = 20e-06s\n", b""), 20) == []),                                                             # step 20's Time line missing (want different)
                    (cmp_(base, new + b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\n", 20) == []),                             # the stop's write (want equal)
                    (cmp_(base, new.replace(b"Time = 8e-06s\n", b"PHASE_CLOT_S261_CONTENT step=7 time=7e-06 content=3.2e-15\nTime = 8e-06s\n"), 20) == []),  # a write-time line at step 7 (want different)
                    (cmp_(base, new.replace(b"rssGB=3.0428", b"rssGB=33.0428"), 20) == []),                                                      # a 30 GB leak (want different)
                    (cmp_(base.replace(b"Time = 21e-06s\n", b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\nTime = 21e-06s\n"), new + b"PHASE_CLOT_S261_CONTENT step=20 time=20e-06 content=3.2e-15\n", 20) == [])]  # both wrote at step 20 (want equal)
        survived = outcomes == [True, True, True, False, False, False, False, False, True, False, False, True]
        print(("FAIL  " if survived else "ok    ") + f"SOURCE MUTANT ({why}): " + ("SURVIVED" if survived else "killed"))
        if survived:
            fails.append("source mutant " + why)
    print(f"{len(fails)} failed" if fails else "S46 GATE 2b COMPARISON SELF-TEST PASSED")
    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reference", help="the OLD binary's log of W86_BM (run 20261204-062647), log.phaseClotAxisymmetricFluid")
    ap.add_argument("--new", help="S46_G2B's log.phaseClotAxisymmetricFluid")
    ap.add_argument("--steps", type=int, default=20)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.reference or not a.new:
        print("--reference and --new are required (or --self-test)", file=sys.stderr)
        return 2
    try:
        ref, new = Path(a.reference).read_bytes(), Path(a.new).read_bytes()
    except OSError as error:
        print(f"unreadable: {error}", file=sys.stderr)
        return 2
    problems = compare(ref, new, a.steps)
    for p in problems:
        print("DIFFERENT: " + p)
    if not problems:
        na = phase_lines(ref, a.steps)
        print(f"BYTE-EQUAL: {len(na[0])} PHASE_CLOT lines over {a.steps} steps (apart: the clock lines {', '.join(t.decode() for t in CLOCK_TAGS)}; the S19 values {', '.join(k.decode() for k in CLOCK_KEYS[b'PHASE_CLOT_S19'])}, with rssGB within {RSS_TOL_GB} GB; a {', '.join(t.decode() for t in WRITE_TAGS)} line in the new log's last step)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
