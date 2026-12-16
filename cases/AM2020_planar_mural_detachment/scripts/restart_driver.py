#!/usr/bin/env python3
"""S25 section 2C: the restart driver. Restart a child from its last FULL write, never from latestTime.

WHY (numerics 01 finding 6, S25 design section 2C). A child's time directories are of two kinds:
  * a FULL write (writeControl runTime): every AUTO_WRITE field, including w, and uniform/time;
  * a FRAME (the function-object frames the long children write between full writes): a handful of
    fields (D75: Gfield U Us Vs clotDrag p poroPerm q) and NO w. w is the solver's MUST_READ field
    (phaseClotAxisymmetricFluid.C L201), so `startFrom latestTime` after an unclean stop that left a
    frame as the newest directory dies at construction. A frame is NOT identified by a missing
    uniform/time: D75's 0.0002/ frame carries uniform/time (preflight/20261009-171539, tar listing).
    The discriminating member is w.
A session killed mid-write can also leave a FULL-looking directory whose last field is cut off, so a
directory is accepted only when it is INTACT: every file non-empty and ending in OpenFOAM's footer line.

WHAT IT DOES. `restart_driver.py CASE [--source DIR] [--apply]`
  * lists the numeric time directories of DIR (default CASE), classifies each (full / frame-or-partial /
    damaged), and picks the LATEST one that is full and intact. None -> exit 2, naming every directory and
    why it was refused. There is no fallback to latestTime, to a frame, or to a cold start.
  * --apply sets `startFrom startTime; startTime <that directory name>;` in CASE/system/controlDict (the
    generator writes startFrom startTime, and the driver never writes latestTime), copies the directory into
    CASE when DIR is another tree, or moves every NEWER directory of CASE aside to restart_discarded/ (never
    deletes), and writes CASE/restart.json (the choice, every skipped directory with its reason, and the
    sha256 of every file of the chosen directory).
  * when DIR also carries the previous session's constant/ and system/, the regenerated dictionaries must
    match them (controlDict up to its startFrom/startTime lines AND its run-control-only function objects, see
    RUN_CONTROL_FOS): a restart under another package's physics is a different experiment and is refused (exit 3).

  * `--index N` (S25 B76-RT, RT-1): instead of the LATEST full write, the full intact write whose uniform/time index is N.
    RT-1's A writes a full directory at every step, so "the latest" is step N0+5 and the restart must name N0. The index is
    read from the directory's own uniform/time, not from its name. None -> exit 2, naming every directory and its index.
  * `--from-child-json child.json --runs-dir RUNS` (RT-1's B): the source is the SIBLING child runs/<restart_from_child> of
    the same session and the index is child.json's restart_index. The sibling must have finished (run-exit-code.txt is 0);
    otherwise exit 4 and the child is not solved. restart.json records the sibling, the index and the chosen directory.

  * S28 R5 (the restart probes, docket 20261021-0504-20261020-b86-l23-session2): a child that names `restart_source_child`
    (constant/mainCaseControls.json) restarts from ANOTHER session's tarball child of that name: `extract` writes the source child's
    full writes and dictionaries under the REQUESTED child's name, which is where Allrun looks (`$AM2020_RESTART_FROM/$child_id`).
    The source child's physics and the probe's are equal by the generator's refusal (create_cases.restart_probe_refusal); the probe differs in
    run control only (its step stop and its wall budget), which the dictionary comparison therefore ignores and nothing else.
    `restart_source_index` in the case's child.json is the uniform/time index the probe's stop step was derived from; the write with that index
    is chosen (a source holding several full writes is not restarted from its latest, unless `--index` is given), and a source without it,
    or a different chosen write, is refused (exit 4), so a wrong tarball cannot silently move the step window.

Standard library only (it runs under Allrun's plain python3).
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import math
import re
import shutil
import sys
import tarfile
from pathlib import Path

# The members a full write must hold. w: MUST_READ in phaseClotAxisymmetricFluid.C L201. U and p: MUST_READ
# in OpenFOAM-13 incompressibleFluid.C L60-92. uniform/time: the index, time and deltaT the restart resumes
# from (Time.C L214-262). A frame has U and p and (D75) uniform/time, but no w. phiSkel (S25.1, OI-77): the constructor reads it on
# a restart to rebuild the stored old time of the phase weights, and REFUSES a restart whose directory lacks it (docket
# 20261013-1405, 04); a write that lacks it (a build before S25) is therefore not restartable and is refused HERE, naming it.
FULL_WRITE_REQUIRED = ("w", "U", "p", "phiSkel", "uniform/time")
FOOTER = re.compile(rb"^// \*+ //\s*$")
# The dictionaries that must be identical between the session that wrote the state and the one resuming it.
DICTIONARIES = ("constant/phaseClotProperties", "constant/physicalProperties", "constant/momentumTransport",
                "system/fvSchemes", "system/fvSolution", "system/controlDict", "system/blockMeshDict")
# Only the TOP-LEVEL startFrom/startTime are the run's restart point. A functionObject's time window also spells
# `startTime` (BATCH 86's movieSet0/beSet0), and that one is physics-side output scheduling the restart must neither
# rewrite nor hide from the dictionary comparison.
START_LINE = re.compile(r"\s*(startFrom|startTime)\s+[^;\n]+;[ \t]*\n")


class RestartError(Exception):
    """Carries the exit code: 2 = nothing restartable, 3 = the dictionaries differ, 4 = bad input."""

    def __init__(self, code: int, message: str):
        super().__init__(message)
        self.code = code


def time_dirs(root: Path) -> list[Path]:
    """Numeric-named directories of root, ascending by value. 0 is the cold start and is not a restart."""
    out = []
    for d in root.iterdir():
        if not d.is_dir():
            continue
        try:
            value = float(d.name)
        except ValueError:
            continue
        if value > 0:
            out.append((value, d))
    return [d for _v, d in sorted(out)]


def _read_uniform_time(path: Path) -> dict:
    text = re.sub(r"//[^\n]*", "", path.read_text(errors="replace"))
    found = {}
    for key in ("value", "name", "index", "deltaT"):
        m = re.search(rf'(?m)^\s*{key}\s+"?([^;"\s]+)"?\s*;', text)
        if m:
            found[key] = m.group(1)
    return found


def classify(d: Path) -> tuple[str, str]:
    """('full' | 'frame' | 'damaged', the reason). 'frame' covers every directory without the full
    write's members; 'damaged' is a directory that has them but is cut off or inconsistent."""
    missing = [m for m in FULL_WRITE_REQUIRED if not (d / m).is_file()]
    if missing:
        have = sorted(p.name for p in d.iterdir() if p.is_file())
        return "frame", f"no {', '.join(missing)} (holds {len(have)} fields: {' '.join(have[:10])}{' ...' if len(have) > 10 else ''})"
    bad = []
    for f in sorted(p for p in d.rglob("*") if p.is_file()):
        size = f.stat().st_size
        if size == 0:
            bad.append(f"{f.relative_to(d)} is empty")
            continue
        with open(f, "rb") as fh:
            fh.seek(max(0, size - 256))
            tail = [ln for ln in fh.read().splitlines() if ln.strip()]
        if not tail or not FOOTER.match(tail[-1]):
            bad.append(f"{f.relative_to(d)} has no closing footer line (cut off)")
    if bad:
        return "damaged", "; ".join(bad[:4]) + (f"; and {len(bad) - 4} more" if len(bad) > 4 else "")
    ut = _read_uniform_time(d / "uniform" / "time")
    try:
        value, index = float(ut["value"]), int(ut["index"])
    except (KeyError, ValueError):
        return "damaged", f"uniform/time has no readable value and index (found {ut})"
    if abs(value - float(d.name)) > 1e-9 * max(abs(value), 1e-300) or index < 1:
        return "damaged", f"uniform/time says value {ut['value']} index {ut['index']} for directory {d.name}"
    return "full", f"{len(list(d.rglob('*')))} entries, index {index}"


def choose(root: Path, index: int | None = None) -> tuple[Path, list[dict]]:
    """The latest FULL, INTACT directory of root (or, with `index`, the full intact one whose uniform/time index is `index`),
    and the verdict on every directory (ascending). With an index there is no fallback to another step."""
    verdicts, chosen = [], None
    for d in time_dirs(root):
        kind, why = classify(d)
        step = None
        if kind == "full":
            step = int(_read_uniform_time(d / "uniform" / "time")["index"])
        verdicts.append({"name": d.name, "kind": kind, "why": why, "index": step})
        if kind == "full" and (index is None or step == index):
            chosen = d
    if chosen is None:
        lines = "\n".join(f"  {v['name']}: {v['kind']} (index {v['index']}) -- {v['why']}" for v in verdicts) or "  (no time directory > 0)"
        want = "no full intact write to restart from" if index is None else f"no full intact write with uniform/time index {index}"
        raise RestartError(2, f"{root}: {want} (a full write holds {', '.join(FULL_WRITE_REQUIRED)}); there is no "
                              f"fallback to latestTime, a frame or another step:\n{lines}")
    return chosen, verdicts


def _top_level_lines(text: str) -> list[tuple[int, str]]:
    """(offset, line) for every line that begins at brace depth 0, i.e. outside FoamFile, functions and every other
    sub-dictionary. Braces inside // and /* */ comments and inside double-quoted strings do not count."""
    out, depth, off, in_block = [], 0, 0, False
    for line in text.splitlines(keepends=True):
        if depth == 0 and not in_block:
            out.append((off, line))
        j, in_quote = 0, False
        while j < len(line):
            if in_block:
                k = line.find("*/", j)
                if k < 0:
                    break
                in_block, j = False, k + 2
                continue
            ch = line[j]
            if in_quote:
                in_quote = ch != '"'
            elif ch == '"':
                in_quote = True
            elif line.startswith("//", j):
                break
            elif line.startswith("/*", j):
                in_block, j = True, j + 2
                continue
            elif ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth < 0:
                    raise RestartError(4, f"unbalanced braces in a dictionary at offset {off + j}")
            j += 1
        off += len(line)
    return out


# RUN-CONTROL-ONLY FUNCTION OBJECTS (S28 R5). A function object that only decides WHEN a session stops cannot change the state a restart resumes from, so two sessions
# that differ in it are the same experiment: the step stop (`stopAfterStep`, a stopAtFile that writes now) and the wall budget's `stopTime` (a stopAtClockTime that writes now). Each
# entry names the exact shape that is exempt: the keys it may hold, the values that must match, and the one key (if any) whose VALUE is not compared. A block of that name with any other
# type, action or key is NOT exempt and is compared as written (a physics function object that merely borrows the name is refused). A name that occurs twice is not exempt.
RUN_CONTROL_FOS = {
    "stopAfterStep": {"keys": ("type", "libs", "action"), "fixed": {"type": "stopAtFile", "libs": '("libutilityFunctionObjects.so")', "action": "writeNow"}, "free": None},
    "wallBudget": {"keys": ("type", "libs", "stopTime", "action"), "fixed": {"type": "stopAtClockTime", "libs": '("libutilityFunctionObjects.so")', "action": "writeNow"}, "free": "stopTime"},
}
FREE_VALUE = "<run-control>"


def _blocks(text: str) -> list[dict]:
    """Every `name { ... }` block of a dictionary: name, depth (0 = top level), the offsets of its `{` and `}`. Braces inside // and /* */ comments and double-quoted strings do not count."""
    out, stack, i, n = [], [], 0, len(text)
    while i < n:
        two, ch = text[i:i + 2], text[i]
        if two == "//":
            j = text.find("\n", i)
            i = n if j < 0 else j
        elif two == "/*":
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
        elif ch == '"':
            j = text.find('"', i + 1)
            i = n if j < 0 else j + 1
        elif ch == "{":
            m = re.search(r'([A-Za-z_][\w.]*|"[^"]*")\s*$', text[:i])
            stack.append({"name": m.group(1).strip('"') if m else "", "name_at": m.start(1) if m else i, "depth": len(stack), "open": i})
            i += 1
        elif ch == "}":
            if not stack:
                raise RestartError(4, f"unbalanced braces in a dictionary at offset {i}")
            b = stack.pop()
            b["close"] = i
            out.append(b)
            i += 1
        else:
            i += 1
    if stack:
        raise RestartError(4, "unbalanced braces in a dictionary (a block is never closed)")
    return sorted(out, key=lambda b: b["open"])


def _block_entries(body: str) -> dict | None:
    """key -> value for a flat block body (None if it nests a dictionary or an entry is not `key value;`)."""
    body = re.sub(r"/\*.*?\*/", "", re.sub(r"//[^\n]*", "", body), flags=re.S)
    if "{" in body or "}" in body:
        return None
    if not body.strip().endswith(";"):
        return None
    entries = {}
    for raw in body.split(";")[:-1]:
        m = re.fullmatch(r"\s*(\w+)\s+(.+?)\s*", raw, flags=re.S)
        if m is None or m.group(1) in entries:
            return None
        entries[m.group(1)] = m.group(2)
    return entries


def _run_control_edits(text: str) -> list[tuple[int, int, str]]:
    """(start, end, replacement) for each run-control-only function object of the top-level `functions` dictionary that is exempt as RUN_CONTROL_FOS says."""
    blocks = _blocks(text)
    funcs = [b for b in blocks if b["depth"] == 0 and b["name"] == "functions"]
    if len(funcs) != 1:
        return []
    f = funcs[0]
    fos = [b for b in blocks if b["depth"] == 1 and f["open"] < b["open"] < f["close"]]
    edits = []
    for name, rule in RUN_CONTROL_FOS.items():
        mine = [b for b in fos if b["name"] == name]
        if len(mine) != 1:
            continue
        b = mine[0]
        entries = _block_entries(text[b["open"] + 1:b["close"]])
        if entries is None or not set(entries) <= set(rule["keys"]) or any(entries.get(k) != v for k, v in rule["fixed"].items()):
            continue
        if rule["free"] is None:
            start = text.rfind("\n", 0, b["name_at"]) + 1
            end = text.find("\n", b["close"]) + 1 or len(text)
            edits.append((start, end, ""))
        else:
            key = rule["free"]
            if key not in entries:
                continue
            m = re.search(rf"(?m)^(\s*{key}\s+)([^;\n]+)(;)", text[b["open"]:b["close"]])
            if m is None:
                continue
            edits.append((b["open"] + m.start(2), b["open"] + m.end(2), FREE_VALUE))
    return edits


def _normalised_controldict(text: str) -> str:
    for start, end, repl in sorted(_run_control_edits(text), reverse=True):
        text = text[:start] + repl + text[end:]
    # Drop each top-level start line and the blank lines directly above it: the earlier `(?m)^\s*(startFrom|...)`
    # form swallowed those too, and the normal form must stay identical on every controlDict without FO windows.
    top = _top_level_lines(text)
    drop = set()
    for i, (off, line) in enumerate(top):
        if START_LINE.fullmatch(line):
            drop.add(off)
            k = i - 1
            while k >= 0 and not top[k][1].strip() and top[k][0] + len(top[k][1]) == top[k + 1][0]:
                drop.add(top[k][0])
                k -= 1
    out, off = [], 0
    for line in text.splitlines(keepends=True):
        if off not in drop:
            out.append(line)
        off += len(line)
    return "".join(out)


# OI-93 option (b): a libm-derived constant (cos 41.5 deg) differs by 1 ulp between macOS and glibc. A float token (has a `.` or an exponent,
# standing alone: not inside an identifier, a lib name or a version string) is compared at a relative 1e-14; integers and everything else stay exact text.
NUMBER_TOKEN = re.compile(r"(?<![\w.])[-+]?(?:\d+\.\d*|\.\d+|\d+(?=[eE]))(?:[eE][-+]?\d+)?(?![\w.])|(?<![\w.])[-+]?\d+(?![\w.])")
NUMBER_RTOL = 1e-14


def same_up_to_roundoff(ta: str, tb: str) -> bool:
    """True when two dictionaries are equal in structure (every non-number character) and in every float token to NUMBER_RTOL."""
    if ta == tb:
        return True
    ra, rb = NUMBER_TOKEN.split(ta), NUMBER_TOKEN.split(tb)
    na, nb = NUMBER_TOKEN.findall(ta), NUMBER_TOKEN.findall(tb)
    if ra != rb or len(na) != len(nb):
        return False
    for x, y in zip(na, nb):
        if x == y:
            continue
        if not any(c in x or c in y for c in ".eE"):          # an integer (index, count, seed): exact text only
            return False
        fx, fy = float(x), float(y)
        if not (math.isfinite(fx) and math.isfinite(fy)) or abs(fx - fy) > NUMBER_RTOL * max(abs(fx), abs(fy)):
            return False
    return True


# S33 (case design 2026-11-18 section 4 item 2): a restart that differs from its source in a DECLARED way. child.json names a kind (`restart_kind`); with none, compare_dictionaries is
# today's, byte for byte. step_halved: exactly these top-level entries are masked in the two dictionaries (a key inside a function-object block, or any other key, is compared as written),
# after checking that none is larger than the source's. The mask is applied to a key only where it appears exactly once at the top level of BOTH files: an entry present in one only stays a difference.
RESTART_KINDS = {"step_halved": {"system/controlDict": ("maxCo", "maxDeltaT"), "constant/phaseClotProperties": ("beAccuracyEpsilon",)},
                 # fixed_dt (probe design 2026-11-19-probe-held-clot-fixed-dt.md section 6): `adjustTimeStep no; deltaT <dt>` in controlDict and nothing else; nothing may be larger or smaller than the source's
                 # (the values are the case's own declaration, checked by fixed_dt_declaration), so no numeric ordering applies (LOWER_ONLY).
                 "fixed_dt": {"system/controlDict": ("adjustTimeStep", "deltaT", "endTime")},      # endTime: S41 Stage 0, a warm-up's end lies (steps + 1..2) dt past its source's (create_cases fixed_dt_end_refusal)
                 # continuation (S41 W86_S41C, design 2026-11-27-S41-two-part-transient-bound.md rev. 2.1 sec. 7): another child's END write run on to this child's later endTime; only the run control differs
                 # (endTime, writeInterval, and the movieSet*/beSet* write windows: _mask_write_windows, whose objects must stay equal). No index: the write is the source's last full write, and restart() refuses
                 # it unless its time is the source session's last scheduled write (CONTINUATION_TIME_RTOL).
                 "continuation": {"system/controlDict": ("endTime", "writeInterval")},
                 # adaptive_dt (S37 run 1, design 2026-11-21-S37-continuous-skeleton-lumen-transition.md rev. 2 section 7): a restart of a fixed_dt warm-up's write at the series' OWN adaptive step. The same two controlDict
                 # entries differ from the warm-up's (`adjustTimeStep yes` against its `no`); adaptive_dt_declaration checks that the case says yes.
                 "adaptive_dt": {"system/controlDict": ("adjustTimeStep", "deltaT")},
                 # probe_arm (BATCH 96, design 2026-11-24-probe-late-slide.md rev. 1a items 1-2): the declared differences are NESTED or ADDED entries a flat top-level mask cannot hold, so _mask_probe_arm
                 # declares them (PROBE_ARM_DECLARED), each tied to a key of child.json: movieSet0 objects = the source's list + child.json movie_extra_fields EXACTLY; tearIndicatorMin present in the case
                 # only, 0.5, with child.json tear_indicator_min; networkViscosityTau = child.json tau_v_s x time_scale, with child.json tau_v_s (written by the generator only for the arm whose tau differs).
                 "probe_arm": {},
                 # s46_arm (S46 stage 1 Gate 3, design research/designs/2026-12-04-S46-fibre-network-volume-law.md section 5 and 9 G10): a restart of W86_M22's write 1034 that differs in the step control (adjustTimeStep, deltaT: the
                 # fixed 48 us step of arms B B2 A C; fixed_dt_declaration / adaptive_dt_declaration read the case back) and in the DECLARED entries of _mask_s46_arm, each tied to a key of child.json.
                 "s46_arm": {"system/controlDict": ("adjustTimeStep", "deltaT")},
                 # s47_arm (S47 digit gate and cores test, design research/designs/2026-12-05-S47-step-cost-savings-and-benchmark.md sections 5 and 6): a sibling of s46_arm for the ten S47 arms. Every arm runs the fixed 48 us step
                 # (adjustTimeStep, deltaT), and differs further only in the DECLARED entries of _mask_s47_arm (S47_ARM_DECLARED), each tied to a key of child.json.
                 "s47_arm": {"system/controlDict": ("adjustTimeStep", "deltaT")},
                 # s48_arm (S46 stage 2 cost gate, BATCH 109 launch 1, design research/designs/2026-12-06-S46-stage2-fibre-network-production.md section 10.1): a sibling of s47_arm for the five arms B1 AP B2 A0 B0P. Every arm runs the fixed 48 us step
                 # (adjustTimeStep, deltaT) and differs further only in the DECLARED entries of _mask_s47_arm (which includes _mask_s46_arm's law and kappa): the phase passes, the law, kappa and networkPressureCoeff; none carries a cell-set file.
                 "s48_arm": {"system/controlDict": ("adjustTimeStep", "deltaT")},
                 # bc_change (BATCH 113, design 2026-12-11-case-resistance-outlet-arm.md Rev 4 sec. 3; EXT-06): an INDEXED restart of another run's full write whose ONLY physics difference is declared in
                 # boundaryField entries (bc_change_compare: the p `outlet` entry and the inlet fanCurve R), spliced into the copied write's p (bc_change_splice: a restart reads the time directory, never 0/).
                 # The run control masked is a continuation's (endTime, writeInterval and the movieSet*/beSet* windows); the stopAfterStep function object of S0/S0' is run control (RUN_CONTROL_FOS).
                 "bc_change": {"system/controlDict": ("endTime", "writeInterval")},
                 # tear_layer (S50 restart probe, design research/designs/2026-12-15-S50-intact-flank-layer.md rev. 2.2 D-b (0); OI-160 D10): an INDEXED restart of another production child's full write run on to this
                 # child's endTime on the S50 build. Run control as a continuation's (endTime, writeInterval and the movieSet*/beSet* windows); its one physics difference, if any, is the case-only
                 # `tearLayerWidth <w>;` of phaseClotProperties tied to child.json tear_layer_width_m (_mask_tear_layer). The control arm names no width and differs in the run control only.
                 "tear_layer": {"system/controlDict": ("endTime", "writeInterval")}}
BC_CHANGE_KIND = "bc_change"
TEAR_LAYER_KIND = "tear_layer"
TEAR_LAYER_KEY = "tear_layer_width_m"          # child.json, simulation metres (create_cases.s50_tear_layer_refusal); written as phaseClotProperties tearLayerWidth
RESISTANCE_ARM_KEY = "resistance_arm"          # child.json {"Rd1", "Rd2", "inlet_R"}: kinematic sim per m3/s, each a finite float >= 0 (create_cases.bc_change_refusal holds the arm table)
RESISTANCE_ARM_FIELDS = ("Rd1", "Rd2", "inlet_R")
# The p outlet entry of a resistance arm (arm design Rev 3 sec. 2 with the OF-13 name: Time::timeName() is static in OF-13 (Time.H L371), the instance's is name()). The generator writes it
# (create_cases.y_gate_configure_fields) and bc_change_compare requires it byte for byte but for the two constants, so the code that runs is the code that was reviewed.
RESISTANCE_OUTLET_TEMPLATE = (
    "    outlet\n    {{\n        type codedFixedValue;\n        value uniform 0;\n        name resistanceOutletHalves;\n        code\n        #{{\n"
    "            const scalar Rd1 = {rd1!r}, Rd2 = {rd2!r};\n"
    "            const scalarField& phip = this->patch().lookupPatchField<surfaceScalarField, scalar>(\"phi\");\n"
    "            const scalarField up(pos0(this->patch().Cf().component(vector::Y)));\n"
    "            if (returnReduce(phip.size(), sumOp<label>()) != 140 || mag(gSum(up) - 70) > 0.5) FatalErrorInFunction << \"outlet is not the 70/70 two-daughter patch\" << exit(FatalError);\n"
    "            const scalar Q1 = gSum(up*phip), Q2 = gSum((1 - up)*phip);\n"
    "            operator==(up*Rd1*Q1 + (1 - up)*Rd2*Q2);\n"
    "            Info<< \"RESISTANCE_OUTLET time=\" << this->db().time().name() << \" Q1=\" << Q1 << \" Q2=\" << Q2 << \" p1=\" << Rd1*Q1 << \" p2=\" << Rd2*Q2 << endl;\n"
    "        #}};\n    }}")
RESISTANCE_OUTLET_RD = re.compile(r"const scalar Rd1 = ([^,;\s]+), Rd2 = ([^,;\s]+);")


def resistance_outlet_entry(rd1: float, rd2: float) -> str:
    """the p outlet entry of a resistance arm, exactly as bc_change_compare requires it"""
    return RESISTANCE_OUTLET_TEMPLATE.format(rd1=float(rd1), rd2=float(rd2))


def resistance_arm(spec) -> dict:
    """child.json resistance_arm -> {Rd1, Rd2, inlet_R} as floats; RestartError(4) on any other form (the kind would be silently inert or undefined)"""
    if not isinstance(spec, dict) or set(spec) != set(RESISTANCE_ARM_FIELDS) or any(type(spec[k]) not in (int, float) or isinstance(spec[k], bool) or not math.isfinite(spec[k]) or spec[k] < 0 for k in spec):
        raise RestartError(4, f"restart_kind {BC_CHANGE_KIND}: {RESISTANCE_ARM_KEY} {spec!r} must be {{{', '.join(RESISTANCE_ARM_FIELDS)}}}, each a finite number >= 0")
    return {k: float(spec[k]) for k in RESISTANCE_ARM_FIELDS}


def _bc_patches(text: str) -> dict:
    """the boundaryField of a field file -> {patch: its entry body, whitespace-normalised}; a #{ ... #} verbatim block is kept as one token run (its braces are code)"""
    i = text.find("boundaryField")
    if i < 0:
        raise RestartError(3, "a field file has no boundaryField")
    j = text.find("{", i)
    out, k, depth, name_at = {}, j + 1, 0, None
    while k < len(text):
        if text.startswith("#{", k):
            z = text.find("#}", k)
            if z < 0:
                raise RestartError(3, "an unterminated #{ verbatim block")
            k = z + 2
            continue
        ch = text[k]
        if ch == "{":
            if depth == 0:
                m = re.search(r"(\w+)\s*$", text[:k])
                name_at = (m.group(1), k)
            depth += 1
        elif ch == "}":
            if depth == 0:
                return out
            depth -= 1
            if depth == 0:
                out[name_at[0]] = " ".join(text[name_at[1] + 1:k].split())
        k += 1
    raise RestartError(3, "an unterminated boundaryField")


def _bc_type(body: str) -> str | None:
    m = re.match(r"type\s+(\w+)\s*;", body)
    return m.group(1) if m else None


def _bc_comparable(body: str) -> str:
    """a patch body as compared: the `value` entry of a type other than fixedValue / codedFixedValue is state (the solver's last evaluation), never a declaration"""
    if _bc_type(body) in ("fixedValue", "codedFixedValue"):
        return body
    return re.sub(r"(^| )value [^;]*;", r"\1", body).strip()


FAN_COEFFS = re.compile(r"fanCurve polynomial \(([^\s()]+) ([^\s()]+)\);")


def bc_change_compare(case: Path, src: Path, arm: dict) -> dict:
    """bc_change (arm design Rev 4 sec. 3): every field file of the regenerated case's 0/ against the SOURCE run's 0/ (both written by the generator; the source's comes from the tarball, extract_from_tarball),
    patch by patch. Allowed differences, exactly: (1) p/outlet: the source's `type fixedValue; value uniform 0;`, the case's resistance_outlet_entry(Rd1, Rd2) byte for byte; (2) p/inlet: the fanCurve R
    (second coefficient) = -inlet_R (rel 1e-12), a0 and every other keyword unchanged. Anything else: exit 3; no allowed entry differing: exit 3 (inert). -> the record of both entries."""
    ca, sa = case / "0", src / "0"
    if not sa.is_dir() or not (sa / "p").is_file():
        raise RestartError(4, f"restart_kind {BC_CHANGE_KIND}: the source {src} holds no 0/p: the declared boundaryField difference has nothing to be compared with")
    fields = sorted(f.name for f in ca.iterdir() if f.is_file()) if ca.is_dir() else []
    if "p" not in fields:
        raise RestartError(4, f"restart_kind {BC_CHANGE_KIND}: the regenerated case {case} holds no 0/p")
    missing = [f for f in fields if not (sa / f).is_file()]
    if missing:
        raise RestartError(3, f"restart_kind {BC_CHANGE_KIND}: the regenerated 0/ holds {missing}, which the source's 0/ does not: another field set is another experiment")
    other, changed = [], {}
    for f in fields:
        pa, pb = _bc_patches((ca / f).read_text()), _bc_patches((sa / f).read_text())
        if set(pa) != set(pb):
            other.append(f"{f}: patches {sorted(pa)} against {sorted(pb)}")
            continue
        for patch in sorted(pa):
            a, b = pa[patch], pb[patch]
            if (f, patch) == ("p", "outlet"):
                want = " ".join(resistance_outlet_entry(arm["Rd1"], arm["Rd2"]).split("{", 1)[1].rsplit("}", 1)[0].split())
                if b != "type fixedValue; value uniform 0;":
                    other.append(f"p/outlet of the source is {b!r}, not the reservoir `type fixedValue; value uniform 0;`")
                elif a == b:
                    continue
                elif a != want:
                    other.append(f"p/outlet of the case is not the resistance entry for Rd1 {arm['Rd1']!r}, Rd2 {arm['Rd2']!r} (byte for byte but for the two constants)")
                else:
                    changed["p/outlet"] = (a, b)
                continue
            if (f, patch) == ("p", "inlet"):
                ma, mb = FAN_COEFFS.search(a), FAN_COEFFS.search(b)
                if not (ma and mb and _bc_type(a) == _bc_type(b) == "fanPressure"):
                    other.append("p/inlet is not a fanPressure with a two-coefficient polynomial fanCurve on both sides")
                    continue
                if ma.group(1) != mb.group(1):
                    other.append(f"p/inlet fanCurve a0 {ma.group(1)} differs from the source's {mb.group(1)}: the drive P is not a declared difference")
                    continue
                if FAN_COEFFS.sub("", _bc_comparable(a)) != FAN_COEFFS.sub("", _bc_comparable(b)):
                    other.append("p/inlet differs beyond the fanCurve R")
                    continue
                r = -float(ma.group(2))
                if not math.isclose(r, arm["inlet_R"], rel_tol=1e-12, abs_tol=0.0):
                    other.append(f"p/inlet fanCurve R {r!r} of the case is not the declared inlet_R {arm['inlet_R']!r}")
                elif ma.group(2) != mb.group(2):
                    changed["p/inlet fanCurve R"] = (ma.group(2), mb.group(2))
                continue
            if _bc_comparable(a) != _bc_comparable(b):
                other.append(f"{f}/{patch}")
    if other:
        raise RestartError(3, f"restart_kind {BC_CHANGE_KIND}: the regenerated 0/ differs from the source's beyond the declared p outlet entry and inlet fanCurve R: {'; '.join(other)}")
    if not changed:
        raise RestartError(3, f"restart_kind {BC_CHANGE_KIND}: neither the p outlet entry nor the inlet fanCurve R differs from the source's: the kind would be silently inert")
    return {"arm": arm, "source_p_inlet_coeffs": FAN_COEFFS.search(_bc_patches((sa / "p").read_text())["inlet"]).groups(), "changed": sorted(changed),
            "case_p_inlet_R": -float(FAN_COEFFS.search(_bc_patches((ca / "p").read_text())["inlet"]).group(2)), "case_p_outlet": resistance_outlet_entry(arm["Rd1"], arm["Rd2"])}


def check_branch_write(write: Path) -> str:
    """Pin all 58 members of M22_E at 0.0484 before the pressure splice.

    OpenFOAM serialises runtime patches differently from the generated 0/
    (e.g. Vs/wall is slip at the write). Never normalise away such changes.
    See arm F design section 3 and run 20261211-142224.
    """
    files = sha256_tree(write)
    rows = "".join(f"{name} {sha}\n" for name, sha in sorted(files.items()))
    digest = hashlib.sha256(rows.encode()).hexdigest()
    if digest != "6b47f9f63bf3de3b61a6c6bc483e56fe91fdd8f67de12cbdc3729a40d0bbc200":
        raise RestartError(3, f"{write}: branch state differs from M22_E index 1560 ({len(files)} files, {digest})")
    return digest


def bc_change_splice(p_file: Path, bc: dict) -> dict:
    """the copied write's p (written by OpenFOAM, which is what the restart reads): its `outlet` block -> the resistance entry, the inlet fanCurve's second coefficient -> -inlet_R. The write's own entries are
    first checked against the source's 0/p (outlet fixedValue uniform 0; coeffs a0 and R equal as numbers): exit 3 otherwise. The inlet's `value nonuniform` list (state) is kept. -> before/after and sha256."""
    text = p_file.read_text()
    patches = _bc_patches(text)
    if patches.get("outlet") != "type fixedValue; value uniform 0;":
        raise RestartError(3, f"{p_file}: the written outlet entry is {patches.get('outlet')!r}, not the source's reservoir `type fixedValue; value uniform 0;`")
    co = re.findall(r"coeffs\s+List<scalar>\s+2\(([^\s()]+)\s+([^\s()]+)\)\s*;", text)
    a0, r0 = bc["source_p_inlet_coeffs"]
    if len(co) != 1 or float(co[0][0]) != float(a0) or float(co[0][1]) != float(r0):
        raise RestartError(3, f"{p_file}: the written fanCurve coeffs {co!r} are not exactly one pair equal to the source's 0/p ({a0}, {r0})")
    before = hashlib.sha256(text.encode()).hexdigest()
    m = re.search(r"(?m)^    outlet\s*\n    \{\n.*?\n    \}\n", text, re.S)
    if m is None:
        raise RestartError(3, f"{p_file}: the outlet block is not in OpenFOAM's written form (`    outlet` / `    {{` / `    }}`)")
    text = text[:m.start()] + bc["case_p_outlet"] + "\n" + text[m.end():]
    new_r = repr(-bc["arm"]["inlet_R"])
    text = re.sub(r"(coeffs\s+List<scalar>\s+2\([^\s()]+\s+)[^\s()]+(\)\s*;)", lambda g: g.group(1) + new_r + g.group(2), text, count=1)
    after = _bc_patches(text)
    if " ".join(after["outlet"].split()) != " ".join(bc["case_p_outlet"].split("{", 1)[1].rsplit("}", 1)[0].split()) or set(after) != set(patches):
        raise RestartError(3, f"{p_file}: the splice did not leave exactly the declared outlet entry")
    p_file.write_text(text)
    return {"p_outlet_before": patches["outlet"], "p_outlet_after": after["outlet"], "p_inlet_coeffs_before": list(co[0]), "p_inlet_coeffs_after": [co[0][0], new_r],
            "p_sha256_before": before, "p_sha256_after": hashlib.sha256(text.encode()).hexdigest()}
S46_ARM_DECLARED = ("cellSetProbeFile", "skeletonLaw", "networkPressureCoeff", "skeletonLawCoeffs/kappa")
S47_ARM_DECLARED = ("cellSetProbeFile", "nPhaseCorrectors", "blockSolverThreads")
PROBE_ARM_DECLARED = ("functions/movieSet0/objects", "networkViscosityTau", "tearIndicatorMin")
PROBE_ARM_TEAR_VALUE = 0.5
# a READING child of fixed_dt (a tarball restart of the warm-up's returned write, child.json write_every_step true) differs from the warm-up in its write schedule too: a full write every step, purgeWrite 10.
KIND_READER_KEYS = {"fixed_dt": {"system/controlDict": ("writeControl", "writeInterval", "purgeWrite")}}
RESUME_FILE = "resume_own_run.json"      # BATCH 111: written by extract_from_tarball into dest/<child> when a continuation's tarball holds the child's OWN run (a resume), read by restart()
CONTINUATION_TIME_RTOL = 1e-9       # the chosen write's time against the source controlDict's endTime: the time name has timePrecision 10 digits, so a write at endTime reads back within 1e-10 relative
LOWER_ONLY = ("step_halved",)      # (fixed_dt and adaptive_dt: no numeric ordering, the values are the case's own declaration)
KIND_FREE_VALUE = "<declared-step-key>"
# S34 design 2026-11-19-S34-content-passengers-and-realistic-damage.md section 5: a run must start from t = 0 (a restart from an earlier release's write imports its fringe ratios). The ONE deliberate
# exception is restart_kind fixed_dt (the probe tests S34's operator on a held S33 state). The release of a state is read from EVIDENCE THE STATE CARRIES: the log of the session that wrote it. An S34 log has
# the constructor's PHASE_CLOT_S34_CONFIG echo (printed by every run, clot or not) and/or refHullOut= on its PHASE_CLOT_CONTENT_FCT lines (phaseClotAxisymmetricFluid.C; assess_case G-S34-hull reads the same
# key); a pre-S34 log has neither. Where the state carries no such evidence its release is UNDECIDED, and that is refused like a pre-S34 state (s34_state_refusal), never admitted.
S34_LOG_MARKERS = (b"PHASE_CLOT_S34_CONFIG", b"refHullOut=")
S34_LOG_MARKER = b" and no ".join(S34_LOG_MARKERS)       # the words the refusals print: "has no A and no B"
S34_ALLOWED_KINDS = ("fixed_dt",)
# probe design 2026-11-19-probe-held-clot-fixed-dt.md rev. 3, R3.5 row 12: a fixed_dt child whose source state was WRITTEN BY S34 (the three readers of FD_W's returned write) declares it in the controls
# (`restart_state_release "s34"`, copied to child.json by the generator); the fixed_dt exemption above is then NOT applied to it, and a state without the markers (or of undecided release) is exit 4.
STATE_RELEASE_KEY = "restart_state_release"
STATE_RELEASE_VALUES = ("s34", "s33")      # s34: markers required; s33: the copied start of the source session, admitted only on the proof of s33_state_proof (restart_kind adaptive_dt)
PROVENANCE_FILE = "source_restart.json"     # written by extract_from_tarball next to the extracted source child: the source SESSION's own restart.json (what it restarted from, the release of that state, the digests of the copy)
S33_PROOF_EXTRAS = ("magSqrU",)             # files a copied start may hold that its record does not hash: the stock function object magSqrU writes at the start time (4 other writes; no solver read)
STATE_RELEASE_FILE = "state_release.json"      # written by extract_from_tarball next to the extracted source child, only when the tarball carries that child's log
STATE_LOG = "log.phaseClotAxisymmetricFluid"   # the writing session's solver log, where a state is a case directory (a case-after-run `runs/<child>`) rather than an extraction


def scan_release(fh) -> tuple[bool, int]:
    """(an S34 marker is in the stream, the bytes scanned). Streams in 1 MiB blocks (a log is ~90 MB) and stops at the first marker; a marker split across two blocks is found."""
    keep, n, tail = max(map(len, S34_LOG_MARKERS)) - 1, 0, b""
    for block in iter(lambda: fh.read(1 << 20), b""):
        n += len(block)
        buf = tail + block
        if any(m in buf for m in S34_LOG_MARKERS):
            return True, n
        tail = buf[-keep:]
    return False, n


def state_release(src: Path) -> dict | None:
    """The release evidence of the state at `src` (a source child directory): the log it holds (STATE_LOG, scanned now), else the record extract_from_tarball wrote from the tarball's log (STATE_RELEASE_FILE).
    None: the state carries neither, so its release cannot be decided."""
    log = src / STATE_LOG
    if log.is_file():
        with open(log, "rb") as fh:
            found, n = scan_release(fh)
        return {"log": STATE_LOG, "s34_marker": found, "markers": [m.decode() for m in S34_LOG_MARKERS], "bytes_scanned": n}
    f = src / STATE_RELEASE_FILE
    if not f.is_file():
        return None
    try:
        rel = json.loads(f.read_text())
    except (OSError, ValueError) as error:
        raise RestartError(4, f"{f} cannot be read ({error!r})") from error
    if not isinstance(rel, dict) or not isinstance(rel.get("s34_marker"), bool):
        raise RestartError(4, f"{f} holds no boolean s34_marker ({rel!r}): the release of {src} cannot be decided")
    return rel


# BATCH 105 (W86_CAX; design research/designs/2026-12-02-case-b105-w86-followups.md sec. 4 items 1-2): a continuation whose child.json carries `restart_source_clock_stop` restarts a source that STOPPED ON ITS WALL CLOCK: OpenFOAM's stopAtClockTime
# (writeNow) writes the step after the one that saw the clock, then stops, so the source's last full write is at the stop and not at a scheduled time (the rule below, CONTINUATION_TIME_RTOL, would refuse it: the source did not reach its end).
# The write is accepted only on the log's own evidence: the line `stopAtClockTime(timeIndex=N): stopping now after writing`, exactly ONE step (`Time = <t>s`) after it, that step's time equal to the chosen write's, and no later full write.
# Under the key only; every other continuation keeps the scheduled-write rule.
CLOCK_STOP_KEY = "restart_source_clock_stop"
CLOCK_STOP_FILE = "clock_stop.json"             # written by extract_from_tarball next to the extracted source child (only for a child that names the key): clock_stop_evidence of its log's tail
CLOCK_STOP_TAIL_BYTES = 1 << 20                 # a step prints about 31 kB of log: the stop line and the one step after it lie far inside the last MiB
# Sapelo2: OpenFOAM's signal write-and-stop (sigStopAtWriteNow.C L65-66) is the same writeNow stop, accepted unanchored (a signal handler can print inside another line).
CLOCK_STOP_LINE = re.compile(rb"(?m)^stopAtClockTime\(timeIndex=\d+\): stopping now after writing[ \t]*\r?$|sigStopAtWriteNow : setting up write and stop")
TIME_ROW = re.compile(rb"(?m)^Time = ([-+0-9.eE]+)s?[ \t]*\r?$")


def clock_stop_evidence(tail: bytes) -> dict:
    """What the end of a solver log says of its stop: whether the LAST stopAtClockTime line is there, how many steps (`Time = t`) follow it, and the time of the last one (None: none)."""
    stops = list(CLOCK_STOP_LINE.finditer(tail))
    if not stops:
        return {"stop_line": False, "steps_after_stop": 0, "last_time": None, "tail_bytes": len(tail)}
    after = TIME_ROW.findall(tail[stops[-1].end():])
    return {"stop_line": True, "steps_after_stop": len(after), "last_time": float(after[-1]) if after else None, "tail_bytes": len(tail)}


def scan_release_and_tail(fh, keep: int = CLOCK_STOP_TAIL_BYTES) -> tuple[bool, int, bytes]:
    """scan_release over the WHOLE stream (it does not stop at the first marker) that also keeps the last `keep` bytes: one read of the member, since a second extractfile() of a gzip member decompresses from the start."""
    found, n, tail, mark = False, 0, b"", max(map(len, S34_LOG_MARKERS)) - 1
    for block in iter(lambda: fh.read(1 << 20), b""):
        n += len(block)
        buf = tail[-mark:] + block if mark else block
        found = found or any(m in buf for m in S34_LOG_MARKERS)
        tail = (tail + block)[-keep:]
    return found, n, tail


def clock_stop_source_evidence(src: Path) -> dict | None:
    """The clock-stop evidence of the state at `src`: the log it holds (its tail, now), else the record extract_from_tarball wrote. None: neither."""
    path = src / STATE_LOG
    if path.is_file():
        with open(path, "rb") as fh:
            fh.seek(max(0, path.stat().st_size - CLOCK_STOP_TAIL_BYTES))
            return clock_stop_evidence(fh.read())
    f = src / CLOCK_STOP_FILE
    if not f.is_file():
        return None
    try:
        rec = json.loads(f.read_text())
    except (OSError, ValueError) as error:
        raise RestartError(4, f"{f} cannot be read ({error!r})") from error
    if not isinstance(rec, dict) or not isinstance(rec.get("stop_line"), bool) or not isinstance(rec.get("steps_after_stop"), int):
        raise RestartError(4, f"{f} holds no stop_line / steps_after_stop ({rec!r}): the stop of {src} cannot be decided")
    return rec


def clock_stop_refusal(src: Path, chosen: Path, verdicts: list, start_time) -> dict:
    """restart_kind continuation under CLOCK_STOP_KEY: exit 4 unless the chosen write IS the source's clock-stop write on the source log's own evidence (see above) and is the write the child is priced from (`start_time`, child.json write_plan.start_time_s)."""
    ev = clock_stop_source_evidence(src)
    if ev is None:
        raise RestartError(4, f"{CLOCK_STOP_KEY}: {src} carries neither {STATE_LOG} nor {CLOCK_STOP_FILE}: the source's stop cannot be decided, so its last write is not accepted as a clock-stop write")
    if not ev["stop_line"]:
        raise RestartError(4, f"{CLOCK_STOP_KEY}: the log of {src} has no `stopAtClockTime(...): stopping now after writing` line (nor the sigStopAtWriteNow line) in its last {CLOCK_STOP_TAIL_BYTES} bytes: the source did not stop on its wall clock, so {chosen.name} is not a clock-stop write")
    if ev["steps_after_stop"] != 1 or ev["last_time"] is None:
        raise RestartError(4, f"{CLOCK_STOP_KEY}: the log of {src} shows {ev['steps_after_stop']} steps after its stopAtClockTime line (a clock stop writes the next step and ends: exactly one): the source's last write is not a clock-stop write")
    if not math.isclose(float(chosen.name), ev["last_time"], rel_tol=CONTINUATION_TIME_RTOL, abs_tol=0.0):
        raise RestartError(4, f"{CLOCK_STOP_KEY}: the last full write of {src} is {chosen.name}, not the log's last step {ev['last_time']!r} (the clock-stop write): the write the source stopped at is absent or damaged")
    later = [v["name"] for v in verdicts if v["kind"] == "full" and float(v["name"]) > float(chosen.name)]
    if later:
        raise RestartError(4, f"{CLOCK_STOP_KEY}: a later full write exists in {src} ({', '.join(later)}): {chosen.name} is not the source's last write")
    if not isinstance(start_time, (int, float)) or isinstance(start_time, bool) or not math.isclose(float(chosen.name), float(start_time), rel_tol=CONTINUATION_TIME_RTOL, abs_tol=0.0):
        raise RestartError(4, f"{CLOCK_STOP_KEY}: the chosen write {chosen.name} is not the write the child is priced from (child.json write_plan.start_time_s {start_time!r})")
    return ev


def _top_level_entry(text: str, key: str):
    """(start, end, value text) of the single top-level `key value;` line's value, or None (absent, repeated, or not one line)."""
    cand = [(off, line) for off, line in _top_level_lines(text) if re.match(rf"\s*{re.escape(key)}\s", line)]
    if len(cand) != 1:
        return None
    m = re.match(rf"(\s*{re.escape(key)}\s+)([^;\n]+);", cand[0][1])
    return None if m is None else (cand[0][0] + m.start(2), cand[0][0] + m.end(2), m.group(2).strip())


def _movie_objects(text: str):
    """(start, end, names) of the `objects ( ... );` list of the depth-1 block movieSet0 of the top-level `functions` dictionary, or None (absent, repeated, or not one list)."""
    blocks = _blocks(text)
    funcs = [b for b in blocks if b["depth"] == 0 and b["name"] == "functions"]
    if len(funcs) != 1:
        return None
    mine = [b for b in blocks if b["depth"] == 1 and b["name"] == "movieSet0" and funcs[0]["open"] < b["open"] < funcs[0]["close"]]
    if len(mine) != 1:
        return None
    body = text[mine[0]["open"] + 1:mine[0]["close"]]
    hits = list(re.finditer(r"(?m)^\s*objects\s*\(([^)]*)\)\s*;", body))
    if len(hits) != 1:
        return None
    base = mine[0]["open"] + 1
    return base + hits[0].start(1), base + hits[0].end(1), hits[0].group(1).split()


def _drop_line(text: str, entry) -> str:
    """`text` without the line that holds a _top_level_entry, and without the one blank line after it (else before it): the dictionary the entry was added to."""
    a = text.rfind("\n", 0, entry[0]) + 1
    b = text.find("\n", entry[1]) + 1 or len(text)
    if text[b:b + 1] == "\n":
        return text[:a] + text[b + 1:]
    return text[:a].rstrip("\n") + "\n" + text[b:] if text[:a].endswith("\n\n") else text[:a] + text[b:]


def _free_value(text: str, start: int, end: int) -> str:
    """`text` with the value at [start, end) replaced by KIND_FREE_VALUE (a declared difference is compared as that placeholder on both sides)."""
    return text[:start] + KIND_FREE_VALUE + text[end:]


def _mask_probe_arm(rel: str, ta: str, tb: str, probe: dict) -> tuple[str, str, dict]:
    """The declared differences of restart_kind probe_arm (PROBE_ARM_DECLARED), each tied to its child.json key (`probe`): a declaration whose dictionary does not bear it out is exit 3 (a child that names the
    key and a case that lacks it would be silently inert), and a difference with no declaration is left in place, so compare_dictionaries reports the file. -> (case text, source text, {key: (case value, source value)})."""
    seen = {}
    if rel == "system/controlDict":
        extras = probe.get("movie_extra_fields")
        if extras is not None:
            if not (isinstance(extras, list) and extras and all(isinstance(f, str) and re.fullmatch(r"[A-Za-z]\w*", f) for f in extras)):
                raise RestartError(3, f"child.json movie_extra_fields {extras!r} must be a non-empty list of field names")
            ea, eb = _movie_objects(ta), _movie_objects(tb)
            if ea is None or eb is None or ea[2] != eb[2] + extras:
                raise RestartError(3, f"{rel}: the movieSet0 objects of the restarted case {None if ea is None else ea[2]} are not the source's {None if eb is None else eb[2]} followed by child.json movie_extra_fields {extras}: "
                                      f"a missing source field or an undeclared extra would change what the probe writes")
            seen["functions/movieSet0/objects"] = (" ".join(ea[2]), " ".join(eb[2]))
            ta = _free_value(ta, ea[0], ea[1])
            tb = _free_value(tb, eb[0], eb[1])
    elif rel == "constant/phaseClotProperties":
        tear, tau, scale = probe.get("tear_indicator_min"), probe.get("tau_v_s"), probe.get("time_scale")
        if tear is not None:
            ea, eb = _top_level_entry(ta, "tearIndicatorMin"), _top_level_entry(tb, "tearIndicatorMin")
            if isinstance(tear, bool) or tear != PROBE_ARM_TEAR_VALUE or ea is None or eb is not None or ea[2] != repr(PROBE_ARM_TEAR_VALUE):
                raise RestartError(3, f"{rel}: child.json tear_indicator_min {tear!r} needs exactly one `tearIndicatorMin {PROBE_ARM_TEAR_VALUE!r};` in the restarted case and none in the source's "
                                      f"(case {None if ea is None else ea[2]}, source {None if eb is None else eb[2]}): the measuring key is the case's alone")
            seen["tearIndicatorMin"] = (ea[2], "<absent>")
            ta = _drop_line(ta, ea)
        if tau is not None:
            ea, eb = _top_level_entry(ta, "networkViscosityTau"), _top_level_entry(tb, "networkViscosityTau")
            try:
                want, got, was = float(tau) * float(scale), float(ea[2]), float(eb[2])
            except (TypeError, ValueError, IndexError) as error:
                raise RestartError(3, f"{rel}: child.json tau_v_s {tau!r} and time_scale {scale!r} need one networkViscosityTau in the case and in the source ({error!r})") from error
            if isinstance(tau, bool) or not all(math.isfinite(x) for x in (want, got, was)) or abs(got - want) > 1e-12 * abs(want) or got == was:
                raise RestartError(3, f"{rel}: child.json tau_v_s {tau!r} x time_scale {scale!r} = {want!r}: the restarted case holds networkViscosityTau {ea[2]} and the source {eb[2]}; "
                                      f"the declared arm must be the case's value and must differ from the source's")
            seen["networkViscosityTau"] = (ea[2], eb[2])
            ta = _free_value(ta, ea[0], ea[1])
            tb = _free_value(tb, eb[0], eb[1])
    return ta, tb, seen


def _mask_tear_layer(rel: str, ta: str, tb: str, probe: dict) -> tuple[str, str, dict]:
    """The declared differences of restart_kind tear_layer: the movieSet*/beSet* windows (as a continuation's) and, for an option arm only, `tearLayerWidth` in the restarted case and not in the source, equal
    to child.json tear_layer_width_m (`probe`). A width the case holds and child.json does not name, a width in the source, or a case value that is not the child's is exit 3 (another experiment, or a
    measuring key that would be silently inert). -> (case text, source text, {key: (case value, source value)})."""
    if rel == "system/controlDict":
        return _mask_write_windows(ta, tb)
    if rel != "constant/phaseClotProperties":
        return ta, tb, {}
    ea, eb = _top_level_entry(ta, "tearLayerWidth"), _top_level_entry(tb, "tearLayerWidth")
    w = probe.get(TEAR_LAYER_KEY)
    if re.search(r"\btearLayerWidth\b", tb) or (w is None and re.search(r"\btearLayerWidth\b", ta)):
        raise RestartError(3, f"{rel}: restart_kind {TEAR_LAYER_KIND}: tearLayerWidth in the source ({eb and eb[2]}) or in a case whose child.json names no {TEAR_LAYER_KEY} ({ea and ea[2]}): the state was written "
                              f"under today's rule and only an option arm declares the width")
    if w is None:
        return ta, tb, {}
    try:
        ok = type(w) is float and math.isfinite(w) and w > 0 and ea is not None and float(ea[2]) == w
    except ValueError:
        ok = False
    if not ok:
        raise RestartError(3, f"{rel}: child.json {TEAR_LAYER_KEY} {w!r} needs exactly one `tearLayerWidth {w!r};` in the restarted case (found {ea and ea[2]}): the declared width must be the case's")
    return _drop_line(ta, ea), tb, {"tearLayerWidth": (ea[2], "<absent>")}


def _kappa_entry(text: str):
    """(start, end, value text) of the single `kappa v;` of the top-level skeletonLawCoeffs block, or None (absent, repeated, or no such block)."""
    blocks = [b for b in _blocks(text) if b["depth"] == 0 and b["name"] == "skeletonLawCoeffs"]
    if len(blocks) != 1:
        return None
    b = blocks[0]
    hits = list(re.finditer(r"(?m)^(\s*kappa\s+)([^;\n]+);", text[b["open"] + 1:b["close"]]))
    if len(hits) != 1:
        return None
    base = b["open"] + 1
    return base + hits[0].start(2), base + hits[0].end(2), hits[0].group(2).strip()


def _mask_s46_arm(rel: str, ta: str, tb: str, probe: dict) -> tuple[str, str, dict]:
    """The declared differences of restart_kind s46_arm (S46_ARM_DECLARED), each tied to its child.json key (`probe`): a declaration the dictionary does not bear out is exit 3 (a child that names the key and a
    case that lacks it would be silently inert), and a difference with no declaration is left in place, so compare_dictionaries reports the file. cellSetProbeFile is in the case only (child.json cell_set_probe_file);
    skeletonLaw is child.json skeleton_law where it differs from the source's; kappa AND networkPressureCoeff (the solver refuses one without the other) are child.json skeleton_law_coeffs.kappa where it differs.
    -> (case text, source text, {key: (case value, source value)})."""
    seen = {}
    if rel != "constant/phaseClotProperties":
        return ta, tb, seen
    want_file = probe.get("cell_set_probe_file")
    ea, eb = _top_level_entry(ta, "cellSetProbeFile"), _top_level_entry(tb, "cellSetProbeFile")
    if want_file is not None:
        if ea is None or eb is not None or ea[2] != '"' + str(want_file) + '"':
            raise RestartError(3, f"{rel}: child.json cell_set_probe_file {want_file!r} needs exactly one `cellSetProbeFile \"{want_file}\";` in the restarted case and none in the source's (case {None if ea is None else ea[2]}, source {None if eb is None else eb[2]})")
        seen["cellSetProbeFile"] = (ea[2], "<absent>")
        ta = _drop_line(ta, ea)
    law = probe.get("skeleton_law")
    la, lb = _top_level_entry(ta, "skeletonLaw"), _top_level_entry(tb, "skeletonLaw")
    if law is not None and la is not None and lb is not None and la[2] != lb[2]:
        if la[2] != law:
            raise RestartError(3, f"{rel}: child.json skeleton_law {law!r}: the restarted case holds skeletonLaw {la[2]} and the source {lb[2]}; the declared law must be the case's")
        seen["skeletonLaw"] = (la[2], lb[2])
        ta, tb = _free_value(ta, la[0], la[1]), _free_value(tb, lb[0], lb[1])
    kappa = (probe.get("skeleton_law_coeffs") or {}).get("kappa")
    ka, kb = _kappa_entry(ta), _kappa_entry(tb)
    pa, pb = _top_level_entry(ta, "networkPressureCoeff"), _top_level_entry(tb, "networkPressureCoeff")
    if kappa is not None and None not in (ka, kb, pa, pb) and float(ka[2]) != float(kb[2]):
        try:
            ok = isinstance(kappa, (int, float)) and not isinstance(kappa, bool) and float(ka[2]) == float(kappa) and float(pa[2]) == float(kappa) and float(pb[2]) == float(kb[2])
        except ValueError:
            ok = False
        if not ok:
            raise RestartError(3, f"{rel}: child.json skeleton_law_coeffs.kappa {kappa!r}: the restarted case holds kappa {ka[2]} and networkPressureCoeff {pa[2]}, the source {kb[2]} and {pb[2]}; both must be the declared kappa in the case and the source's pair must be equal")
        seen["skeletonLawCoeffs/kappa"], seen["networkPressureCoeff"] = (ka[2], kb[2]), (pa[2], pb[2])
        # the later entry first, so the earlier offsets stay valid
        for (ca, cb) in sorted(((ka, kb), (pa, pb)), key=lambda t: -t[0][0]):
            ta, tb = _free_value(ta, ca[0], ca[1]), _free_value(tb, cb[0], cb[1])
    return ta, tb, seen


def _mask_s47_arm(rel: str, ta: str, tb: str, probe: dict) -> tuple[str, str, dict]:
    """The declared differences of restart_kind s47_arm (S47_ARM_DECLARED), each tied to its child.json key (`probe`): the cell-set file (as s46_arm: case only), the number of phase passes (child.json
    n_phase_corrector_count: the case's `nPhaseCorrectors` must be that number, and it is masked only where it differs from the source's) and the solver threads (child.json s22.block_solver_threads: the case's `blockSolverThreads`
    must be that number; masked where the source has none or another). A declaration the dictionary does not bear out is exit 3 (silently inert); a difference with no declaration stays, and compare_dictionaries reports the file."""
    ta, tb, seen = _mask_s46_arm(rel, ta, tb, probe)
    if rel != "constant/phaseClotProperties":
        return ta, tb, seen
    count = probe.get("n_phase_corrector_count")
    ea, eb = _top_level_entry(ta, "nPhaseCorrectors"), _top_level_entry(tb, "nPhaseCorrectors")
    if count is not None:
        try:
            ok = type(count) is int and ea is not None and eb is not None and float(ea[2]) == count
        except ValueError:
            ok = False
        if not ok:
            raise RestartError(3, f"{rel}: child.json n_phase_corrector_count {count!r}: the restarted case holds nPhaseCorrectors {None if ea is None else ea[2]} and the source {None if eb is None else eb[2]}; "
                                  f"the declared number must be the case's, and the source must name one")
        if float(ea[2]) != float(eb[2]):
            seen["nPhaseCorrectors"] = (ea[2], eb[2])
            ta, tb = _free_value(ta, ea[0], ea[1]), _free_value(tb, eb[0], eb[1])
    want_tear = probe.get("tear_stretch_measure")      # S48_AT (S46 stage 2 design 4.3): the case alone holds `tearStretchMeasure total;`, the source none
    ma, mb = _top_level_entry(ta, "tearStretchMeasure"), _top_level_entry(tb, "tearStretchMeasure")
    if want_tear is not None:
        if ma is None or mb is not None or ma[2] != want_tear:
            raise RestartError(3, f"{rel}: child.json tear_stretch_measure {want_tear!r} needs exactly one `tearStretchMeasure {want_tear};` in the restarted case and none in the source's (case {None if ma is None else ma[2]}, source {None if mb is None else mb[2]})")
        seen["tearStretchMeasure"] = (ma[2], "<absent>")
        ta = _drop_line(ta, ma)
    threads = (probe.get("s22") or {}).get("block_solver_threads")
    ca, cb = _top_level_entry(ta, "blockSolverThreads"), _top_level_entry(tb, "blockSolverThreads")
    if threads is not None:
        try:
            ok = type(threads) is int and ca is not None and float(ca[2]) == threads
        except ValueError:
            ok = False
        if not ok:
            raise RestartError(3, f"{rel}: child.json block_solver_threads {threads!r}: the restarted case holds blockSolverThreads {None if ca is None else ca[2]}; the declared number must be the case's")
        if cb is None:
            seen["blockSolverThreads"] = (ca[2], "<absent>")
            ta = _drop_line(ta, ca)
        elif float(cb[2]) != float(ca[2]):
            seen["blockSolverThreads"] = (ca[2], cb[2])
            ta, tb = _free_value(ta, ca[0], ca[1]), _free_value(tb, cb[0], cb[1])
    return ta, tb, seen


WINDOW_SET_NAME = r"(movie|be)Set\d+"                  # the wide series' write sets (create_cases y_wide_function_objects)
WINDOW_KEYS = ("writeInterval", "startTime", "endTime")    # a write window; every other entry of a set block (type, libs, objects, writeOption, writeControl) is compared


def _window_sets(text: str):
    """{set prefix: [(line start, line end, entries)]} of the depth-1 movieSet<k>/beSet<k> blocks of the top-level `functions` dictionary, or None (functions absent or repeated, or a set block not flat)."""
    blocks = _blocks(text)
    funcs = [b for b in blocks if b["depth"] == 0 and b["name"] == "functions"]
    if len(funcs) != 1:
        return None
    out = {}
    for b in blocks:
        if b["depth"] == 1 and funcs[0]["open"] < b["open"] < funcs[0]["close"] and re.fullmatch(WINDOW_SET_NAME, b["name"]):
            entries = _block_entries(text[b["open"] + 1:b["close"]])
            if entries is None:
                return None
            out.setdefault(b["name"].split("Set")[0], []).append((text.rfind("\n", 0, b["name_at"]) + 1, text.find("\n", b["close"]) + 1 or len(text), entries))
    return out


def _mask_write_windows(ta: str, tb: str) -> tuple[str, str, dict]:
    """restart_kind continuation (S41 W86_S41C, report 07b): the case and its source may differ in the NUMBER and the windows (WINDOW_KEYS) of their movieSet*/beSet* blocks, as create_cases CONTINUATION_FREE frees
    write_schedule. Every other entry of every set block must be the same on both sides, and both must hold the same sets; else exit 3 (a continuation would write other fields). Without a functions dictionary
    on either side, nothing is masked (a difference stays a difference). -> (case text, source text without those blocks, {"functions/(movie|be)Set*": (case windows, source windows)})."""
    wa, wb = _window_sets(ta), _window_sets(tb)
    if wa is None or wb is None:
        return ta, tb, {}
    fixed = lambda sets: {p: {json.dumps({k: v for k, v in e.items() if k not in WINDOW_KEYS}, sort_keys=True) for _a, _z, e in w} for p, w in sets.items()}
    fa, fb = fixed(wa), fixed(wb)
    if set(fa) != set(fb) or any(len(fa[p] | fb[p]) != 1 for p in fa):
        raise RestartError(3, f"system/controlDict: the write sets of the restarted case {fa} and of its source {fb} differ beyond their windows ({', '.join(WINDOW_KEYS)}): a continuation writes the source's fields")
    shown = lambda sets: "; ".join(f"{p} " + " ".join(f"[{e.get('startTime')}, {e.get('endTime')}, {e.get('writeInterval')}]" for _a, _z, e in w) for p, w in sorted(sets.items()))
    def cut(text, sets):
        for a, z in sorted(((a, z) for w in sets.values() for a, z, _e in w), reverse=True):
            text = text[:a] + text[z:]
        return text
    return cut(ta, wa), cut(tb, wb), {"functions/(movie|be)Set*": (shown(wa), shown(wb))}


def mask_declared(rel: str, ta: str, tb: str, kind: str, reading: bool = False, probe: dict | None = None) -> tuple[str, str, dict]:
    """Mask the kind's entries of dictionary `rel` in both texts (case ta, source tb) -> (ta', tb', {key: (case value, source value)}); RestartError(3) when a case value exceeds the source's (the kinds
    in LOWER_ONLY). `reading`: a fixed_dt reading child, whose write schedule is masked too (KIND_READER_KEYS)."""
    seen = {}
    for key in RESTART_KINDS[kind].get(rel, ()) + (KIND_READER_KEYS.get(kind, {}).get(rel, ()) if reading else ()):
        ea, eb = _top_level_entry(ta, key), _top_level_entry(tb, key)
        if ea is None or eb is None:
            continue
        if kind in LOWER_ONLY:
            try:
                va, vb = float(ea[2]), float(eb[2])
            except ValueError as error:
                raise RestartError(3, f"{rel}: {key} is not a number ({ea[2]!r} / {eb[2]!r}): {error}") from error
            if not (math.isfinite(va) and math.isfinite(vb)) or va > vb:
                raise RestartError(3, f"{rel}: {key} {ea[2]} of the restarted case is larger than the source's {eb[2]}: a {kind} restart may only lower it")
        seen[key] = (ea[2], eb[2])
        ta = ta[:ea[0]] + KIND_FREE_VALUE + ta[ea[1]:]
        tb = tb[:eb[0]] + KIND_FREE_VALUE + tb[eb[1]:]
    if kind == "probe_arm":
        ta, tb, more = _mask_probe_arm(rel, ta, tb, probe or {})
        seen.update(more)
    if kind == "s46_arm":
        ta, tb, more = _mask_s46_arm(rel, ta, tb, probe or {})
        seen.update(more)
    if kind in ("s47_arm", "s48_arm"):
        ta, tb, more = _mask_s47_arm(rel, ta, tb, probe or {})
        seen.update(more)
    if kind == TEAR_LAYER_KIND:
        ta, tb, more = _mask_tear_layer(rel, ta, tb, probe or {})
        seen.update(more)
    if kind in ("continuation", BC_CHANGE_KIND) and rel == "system/controlDict":
        ta, tb, more = _mask_write_windows(ta, tb)
        seen.update(more)
    if kind == "continuation" and probe and "n_phase_corrector_count" in probe:
        # BATCH 111 (OI-181): a continuation of a PRE-S47 source declares the pass count it runs (child.json n_phase_corrector_count, written by the generator only for the sources of create_cases.PRE_S47_SOURCES); _mask_s47_arm
        # ties it to the case (`nPhaseCorrectors` must be that number: exit 3 otherwise) and masks it only where the source's differs. Nothing else of the s47_arm kind is read: the probe handed on holds this one key.
        ta, tb, more = _mask_s47_arm(rel, ta, tb, {"n_phase_corrector_count": probe["n_phase_corrector_count"]})
        seen.update(more)
    return ta, tb, seen


S39_BE_LINE = re.compile(r"(?m)^[ \t]*div\(phi,be\)[ \t]+([^;\n]+);[ \t]*\n")


def s39_mask_be_line(ta: str, tb: str) -> tuple[str, str, bool]:
    """S39 (design 2026-11-24-S39 sec. 3, rev. 2a #1): an S39 case has no div(phi,be) line (the solver builds the be
    convection in code); a pre-S39 source holds exactly `div(phi,be) Gauss upwind;`, the scheme it ran. Only that pair is
    masked (the source's line removed); any other value, count or direction stays a difference."""
    hb = S39_BE_LINE.findall(tb)
    if S39_BE_LINE.search(ta) or [h.split() for h in hb] != [["Gauss", "upwind"]]:
        return ta, tb, False
    return ta, S39_BE_LINE.sub("", tb, count=1), True


def compare_dictionaries(case: Path, source: Path, kind: str | None = None, declared: dict | None = None, reading: bool = False, probe: dict | None = None, s39_masked: list | None = None) -> list[str]:
    """The dictionaries in both trees that differ. Only those the source holds are compared. `kind` (RESTART_KINDS) masks that kind's declared entries (each recorded in `declared`, if given).
    The S39 be line (s39_mask_be_line) is masked for every kind and recorded in `s39_masked`, never in `declared`, so it cannot satisfy a kind's declaration."""
    differing = []
    for rel in DICTIONARIES:
        a, b = case / rel, source / rel
        if not b.is_file():
            continue
        if not a.is_file():
            differing.append(f"{rel} (absent from the regenerated case)")
            continue
        ta, tb = a.read_text(), b.read_text()
        if kind is not None:
            ta, tb, seen = mask_declared(rel, ta, tb, kind, reading, probe)
            if declared is not None and seen:
                declared[rel] = seen
        if rel == "system/controlDict":
            ta, tb = _normalised_controldict(ta), _normalised_controldict(tb)
        if rel == "system/fvSchemes":
            ta, tb, masked = s39_mask_be_line(ta, tb)
            if masked and s39_masked is not None:
                s39_masked.append(rel)
        if not same_up_to_roundoff(ta, tb):
            differing.append(rel)
    return differing


def _set_entry(path: Path, key: str, value: str) -> None:
    text = path.read_text()
    hits = [(off, line) for off, line in _top_level_lines(text) if re.match(rf"\s*{re.escape(key)}\s", line)]
    if len(hits) != 1:
        raise RestartError(4, f"{path}: expected exactly one top-level {key} entry, found {len(hits)}")
    off, line = hits[0]
    new_line, count = re.subn(rf"^(\s*{re.escape(key)}\s+)[^;\n]+;", lambda m: f"{m.group(1)}{value};", line, count=1)
    if count != 1:
        raise RestartError(4, f"{path}: the top-level {key} entry is not a one-line `{key} <value>;`")
    path.write_text(text[:off] + new_line + text[off + len(line):])


def sha256_tree(d: Path) -> dict:
    out = {}
    for f in sorted(p for p in d.rglob("*") if p.is_file()):
        h = hashlib.sha256()
        with open(f, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 20), b""):
                h.update(block)
        out[str(f.relative_to(d))] = h.hexdigest()
    return out


def s26_inject_elastic_rate(time_dir: Path, factor: float) -> dict:
    """S26 (CE ruling 2026-10-17 point 3; solver-engineer 08b): the nearest live test of a persisted elastic rate > 0. In the
    COPIED restart directory, set uniform/phaseClotState's s26ElasticRate to factor / deltaT_N0 (deltaT of uniform/time, the
    step the restart resumes from), written at 17 significant digits, so that the S26 solver's first restarted step is bounded
    by dt <= 1/rate = deltaT_N0 / factor. Refused (exit 4) unless the key appears exactly once with a finite value, deltaT_N0 is
    finite and > 0, and factor > 1 (otherwise the bound need not bind and the test would be silently inert)."""
    if isinstance(factor, bool) or not isinstance(factor, (int, float)) or not math.isfinite(float(factor)) or not float(factor) > 1.0:
        raise RestartError(4, f"s26_inject_rate_factor {factor!r} must be a number > 1")
    ut = _read_uniform_time(time_dir / "uniform" / "time")
    try:
        dt0 = float(ut["deltaT"])
    except (KeyError, ValueError) as error:
        raise RestartError(4, f"{time_dir}/uniform/time has no readable deltaT ({error!r}): the injected rate is factor / deltaT_N0") from error
    if not (math.isfinite(dt0) and dt0 > 0):
        raise RestartError(4, f"{time_dir}/uniform/time deltaT {dt0!r} is not a finite positive number")
    state = time_dir / "uniform" / "phaseClotState"
    if not state.is_file():
        raise RestartError(4, f"{state} is absent: the restart directory holds no S25/S26 state dictionary to inject into")
    text = state.read_text()
    hits = list(re.finditer(r"(?m)^(\s*s26ElasticRate\s+)([^;\s]+)(\s*;)", text))
    if len(hits) != 1:
        raise RestartError(4, f"{state} holds s26ElasticRate {len(hits)} times, not once: the source predates S26 or the file is damaged")
    try:
        was = float(hits[0].group(2))
    except ValueError as error:
        raise RestartError(4, f"{state} s26ElasticRate {hits[0].group(2)!r} is not a number") from error
    if not math.isfinite(was):
        raise RestartError(4, f"{state} s26ElasticRate {was!r} is not finite")
    rate = float(factor) / dt0
    m = hits[0]
    state.write_text(text[:m.start(2)] + f"{rate:.17g}" + text[m.end(2):])
    return {"factor": float(factor), "deltaT_N0": dt0, "rate": rate, "rate_written": f"{rate:.17g}", "was": was}


def fixed_dt_declaration(control: Path, dt) -> None:
    """restart_kind fixed_dt: the case's own controlDict must say what the kind declares: exactly one top-level `adjustTimeStep no` and a `deltaT` equal to child.json's fixed_delta_t_s (the generator wrote and
    read both back). The mask of compare_dictionaries lets any value of these two keys through, so a regenerated case that kept the free step would otherwise restart as 'fixed_dt' and test nothing."""
    text = control.read_text()
    ats, dts = _top_level_entry(text, "adjustTimeStep"), _top_level_entry(text, "deltaT")
    if isinstance(dt, bool) or not isinstance(dt, (int, float)) or not math.isfinite(dt) or not dt > 0:
        raise RestartError(3, f"{control}: restart_kind fixed_dt needs child.json fixed_delta_t_s a finite number > 0 (got {dt!r})")
    if ats is None or ats[2] != "no":
        raise RestartError(3, f"{control}: restart_kind fixed_dt needs `adjustTimeStep no` (found {None if ats is None else ats[2]!r}): the free step would run and the probe would test nothing")
    try:
        got = float(dts[2]) if dts is not None else None
    except ValueError:
        got = None
    if got is None or got != float(dt):
        raise RestartError(3, f"{control}: restart_kind fixed_dt needs deltaT = child.json fixed_delta_t_s {dt!r} (found {None if dts is None else dts[2]!r})")


def _provenance(src: Path) -> dict | None:
    """The source session's restart.json as extract_from_tarball wrote it (PROVENANCE_FILE), or None when the extraction carries none (a directory laid out by hand, a source that was a cold start)."""
    f = src / PROVENANCE_FILE
    if not f.is_file():
        return None
    try:
        rec = json.loads(f.read_text())
    except (OSError, ValueError) as error:
        raise RestartError(4, f"{f} cannot be read ({error!r})") from error
    return rec if isinstance(rec, dict) else None


def _hash_file(f: Path) -> str:
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def s33_state_proof(src: Path, kind: str | None, index) -> dict:
    """restart_state_release "s33" (S37 run 1: a child that restarts the COPIED START of a warm-up's session, MCA_NT's stall state written by S33, from a tarball whose session log is S34's). The log cannot decide this
    write's release (it is the log of the session that COPIED it), so the evidence is the source session's own restart.json (PROVENANCE_FILE): the directory it restarted from must be THIS directory (chosen name and
    index), its recorded state_release.s34_marker must be false (a state written before S34), and every file it hashed must be in this directory with the same sha256 (the copy has not been touched); a further file is
    allowed only if it is in S33_PROOF_EXTRAS. Admitted only under restart_kind adaptive_dt. Anything else is exit 4. Returns the evidence."""
    if kind != "adaptive_dt":
        raise RestartError(4, f"{src}: restart_state_release s33 is read only under restart_kind adaptive_dt (child.json restart_kind is {kind!r}); anywhere else it would be silently inert")
    if type(index) is not int:
        raise RestartError(4, f"{src}: restart_state_release s33 needs child.json restart_source_index (an integer; got {index!r}): the proof is about that write")
    rec = _provenance(src)
    if rec is None:
        raise RestartError(4, f"{src}: restart_state_release s33 cannot be proven: the extraction carries no {PROVENANCE_FILE} (the source session's restart.json) beside the state; the log of the session cannot decide a copied write's release, so an undecided state is refused")
    chosen, _ = choose(src, index)
    rel, sha = rec.get("state_release"), rec.get("sha256")
    if rec.get("chosen") != chosen.name or rec.get("chosen_index") != index:
        raise RestartError(4, f"{src}: the source session's restart.json says it restarted from {rec.get('chosen')!r} (index {rec.get('chosen_index')!r}); the write chosen is {chosen.name} (index {index}): it is the session's own write, not its copied start (declare s34)")
    if not isinstance(rel, dict) or rel.get("s34_marker") is not False:
        raise RestartError(4, f"{src}: the source session's restart.json records state_release {rel!r}, not s34_marker false: the state it copied was not shown to be written before S34, so s33 is not borne out")
    if not isinstance(sha, dict) or not sha:
        raise RestartError(4, f"{src}: the source session's restart.json holds no sha256 digests of the copy: the state cannot be shown untouched")
    bad = []
    for name, digest in sorted(sha.items()):
        f = chosen / name
        if not f.is_file():
            bad.append(f"{name} missing")
        elif _hash_file(f) != digest:
            bad.append(f"{name} differs")
    extra = sorted(str(f.relative_to(chosen)) for f in chosen.rglob("*") if f.is_file() and str(f.relative_to(chosen)) not in sha)
    stray = [e for e in extra if e not in S33_PROOF_EXTRAS]
    if bad or stray:
        raise RestartError(4, f"{src}/{chosen.name}: the copied start is not the bytes the source session copied: {'; '.join(bad[:4]) or 'no file differs'}; files its record does not hash: {stray[:4] or 'none beyond ' + str(list(S33_PROOF_EXTRAS))}")
    return {"proof": "source session restart.json", "chosen": chosen.name, "chosen_index": index, "files_hashed": len(sha), "files_equal": len(sha), "extras_allowed": extra}


def adaptive_dt_declaration(control: Path) -> None:
    """restart_kind adaptive_dt: the case's own controlDict must say exactly one top-level `adjustTimeStep yes` (the generator wrote and read it back). The mask of compare_dictionaries lets any value of adjustTimeStep and
    deltaT through, so a regenerated case that kept the warm-up's `adjustTimeStep no` would otherwise restart as 'adaptive_dt' and run a fixed step."""
    ats = _top_level_entry(control.read_text(), "adjustTimeStep")
    if ats is None or ats[2] != "yes":
        raise RestartError(3, f"{control}: restart_kind adaptive_dt needs `adjustTimeStep yes` (found {None if ats is None else ats[2]!r}): a fixed step would run and the child would measure nothing")


def s34_state_refusal(src: Path, kind: str | None, declared: str | None = None, index=None) -> dict | None:
    """S34 design section 5 ("a run must start from t = 0"): a state written before S34 is restarted ONLY under a kind in S34_ALLOWED_KINDS (fixed_dt, the probe's deliberate exception); every other restart of
    it, with no kind or another, is refused (exit 4). The release is decided from state_release(src), the log the state carries. A state with NO such evidence (a directory laid out by hand, a tarball
    without that child's log) is UNDECIDED and is refused the same way: only the allowed kinds may restart from a state of unknown release. Returns the evidence (None when there is none and the kind is allowed).
    `declared` (child.json restart_state_release, "s34"): the child says its state was written by S34, so the exemption is NOT applied: the markers must be there (FD_8 / FD_7 / FD_6 read FD_W's returned write)."""
    rel = state_release(src)
    if declared is not None and declared not in STATE_RELEASE_VALUES:
        raise RestartError(4, f"{src}: restart_state_release {declared!r} must be one of {list(STATE_RELEASE_VALUES)}")
    if declared == "s33":
        # S37 run 1: the one admission of a pre-S34 write outside restart_kind fixed_dt's exemption, on the PROOF of s33_state_proof (exit 4 when the evidence does not bear it out). Nothing below is relaxed for any other state.
        return {**(rel or {}), "declared": "s33", "s33_proof": s33_state_proof(src, kind, index)}
    if declared == "s34" and type(index) is int:
        # the copied start of the source session is NOT a write of that session's S34 run, whatever the session's log says: a state declared s34 whose directory is the one the source session restarted from, and that session
        # recorded as written before S34, is refused (it would pass on the log alone, which is the log of the session that copied it).
        prov = _provenance(src)
        if prov is not None and prov.get("chosen_index") == index and isinstance(prov.get("state_release"), dict) and prov["state_release"].get("s34_marker") is False:
            raise RestartError(4, f"{src}: index {index} is the write the source session restarted from ({prov.get('chosen')!r}), which its own restart.json records as written before S34; restart_state_release s34 does not bear out (declare s33 under restart_kind adaptive_dt)")
    if kind in S34_ALLOWED_KINDS and declared is None:
        return rel
    why = (f"child.json declares {STATE_RELEASE_KEY} {declared!r} (the state is S34's, so the fixed_dt exemption does not apply)" if declared is not None
           else f"S34 design section 5 says a run starts from t = 0, and the one deliberate exception is restart_kind {'/'.join(S34_ALLOWED_KINDS)} (child.json restart_kind is {kind!r})")
    if rel is None:
        raise RestartError(4, f"{src}: the release of this state cannot be decided: it carries neither {STATE_LOG} nor {STATE_RELEASE_FILE} (the extraction of a tarball that holds that child's log); {why}; "
                              f"an undecided state is refused like a pre-S34 one")
    if rel.get("s34_marker") is not True:
        raise RestartError(4, f"{src}: the state was written by a session whose log has no {S34_LOG_MARKER.decode()} ({rel.get('log')}, {rel.get('bytes_scanned')} bytes scanned): a release before S34; {why}")
    return rel


def restart(case: Path, source: Path | None, apply: bool, accept_differences: bool = False,
            index: int | None = None, sibling: str | None = None, inject_rate_factor: float | None = None) -> dict:
    case = case.resolve()
    src = (source or case).resolve()
    if not src.is_dir():
        raise RestartError(4, f"restart source {src} is not a directory")
    control = case / "system" / "controlDict"
    if not control.is_file():
        raise RestartError(4, f"{control} is absent")
    ctl = control.read_text()
    if re.search(r"(?m)^\s*startFrom\s+latestTime\s*;", ctl):
        raise RestartError(4, f"{control} says startFrom latestTime: the restart names its time explicitly")
    # S28 R5: a restart probe's stop step was derived from the uniform/time index of the write it restarts from (child.json restart_source_index). Any other write moves the window.
    spec_path = case / "child.json"
    want_index = None
    kind = None
    fixed_dt = None
    reading_child = False
    declared_release = None
    probe = None
    clock_stop = None
    start_time = None
    arm_spec = None
    if spec_path.is_file():
        try:
            _spec = json.loads(spec_path.read_text())
            want_index = _spec.get("restart_source_index")
            kind = _spec.get("restart_kind")           # S33: a declared difference from the source (RESTART_KINDS); none = today's path
            fixed_dt = _spec.get("fixed_delta_t_s")
            reading_child = _spec.get("write_every_step") is True
            declared_release = _spec.get(STATE_RELEASE_KEY)
            probe = _spec if kind in ("probe_arm", "s46_arm", "s47_arm", "s48_arm", TEAR_LAYER_KIND) or (kind == "continuation" and "n_phase_corrector_count" in _spec) else None      # the declarations _mask_probe_arm ties the dictionary differences to (a continuation: OI-181's pass count)
            clock_stop = _spec.get(CLOCK_STOP_KEY)
            start_time = (_spec.get("write_plan") or {}).get("start_time_s")
            arm_spec = _spec.get(RESISTANCE_ARM_KEY, None)
        except (OSError, ValueError, AttributeError) as error:
            raise RestartError(4, f"{spec_path} cannot be read ({error!r})") from error
    # a fixed_dt READING child is told by child.json `write_every_step` (the generator refuses it on a warm-up and demands it on a reader), NOT by a sibling source: the sibling-reader role is deleted, every
    # fixed_dt child restarts from a tarball write named by restart_source_index (rev. 3, R3.5 row 10).
    reading = kind == "fixed_dt" and reading_child
    # BATCH 111 (the S45 resume of a CONTINUATION, DESIGN section 4: a run's later sessions): a source that extract_from_tarball marked RESUME_FILE is the child's OWN earlier session (its tarball held runs/<child>, not the source child's run), not another run's
    # end write. It is then a plain in-run restart: the kind and its masks are dropped, the dictionaries must be EQUAL, and the write is the newest full intact one (not the source's last scheduled write). A clock-stop continuation is excluded.
    resume = kind == "continuation" and not clock_stop and src != case and want_index is None and (src / RESUME_FILE).is_file()
    if resume:
        kind, probe = None, None
    resume_branch = kind == BC_CHANGE_KIND and src != case and (src / RESUME_FILE).exists()
    if resume_branch:
        if (_spec.get("child_id") != "W86_M22_F" or _spec.get("stop_after_step") is not None
                or type(want_index) is not int or want_index != 1560 or index is not None):
            raise RestartError(4, "only the long F branch can resume, from its own latest write")
        resistance_arm(arm_spec)
        # A new F session is an ordinary restart under equal dictionaries.
        # Do not look for E's initial index or splice the pressure a second time.
        kind, want_index, arm_spec = None, None, None
    if kind == "continuation" and want_index is not None:
        raise RestartError(4, f"{spec_path} restart_kind continuation names restart_source_index {want_index!r}: a continuation restarts the source's END write, not an indexed probe write")
    if clock_stop is not None and (clock_stop is not True or kind != "continuation" or src == case):
        raise RestartError(4, f"{spec_path} {CLOCK_STOP_KEY} {clock_stop!r} with restart_kind {kind!r}: it is read only as true by a continuation of ANOTHER session's write; here it would be silently inert")
    if kind is not None and (kind not in RESTART_KINDS or src == case or (type(want_index) is not int and kind != "continuation")):
        raise RestartError(4, f"{spec_path} restart_kind {kind!r}: it must be one of {sorted(RESTART_KINDS)} and names a restart probe of ANOTHER session's write (restart_source_index); "
                              f"in place, or without the index, the kind would be silently inert")
    if (kind == BC_CHANGE_KIND) != (arm_spec is not None):
        raise RestartError(4, f"{spec_path} restart_kind {kind!r} with {RESISTANCE_ARM_KEY} {arm_spec!r}: the arm is read only by, and required by, restart_kind {BC_CHANGE_KIND}")
    arm = resistance_arm(arm_spec) if kind == BC_CHANGE_KIND else None
    if kind == "fixed_dt" or (kind in ("s46_arm", "s47_arm", "s48_arm") and fixed_dt is not None):
        fixed_dt_declaration(control, fixed_dt)      # s46_arm B B2 A C and every s47_arm and s48_arm: the fixed 48 us step
    if kind == "s46_arm" and fixed_dt is None:
        adaptive_dt_declaration(control)             # s46_arm B0: the ORIGINAL adaptive controlDict (the case must say adjustTimeStep yes)
    if kind == "adaptive_dt":
        adaptive_dt_declaration(control)
    # S32 probes: a probe whose source holds several full writes (the old run's 0.0242 s and 0.04196 s) restarts from the one it names, not from the latest; an index given on the command line wins (the guard below then compares).
    pinned = index is None and src != case and type(want_index) is int
    try:
        chosen, verdicts = choose(src, want_index if pinned else index)
    except RestartError as error:
        if not pinned:
            raise
        raise RestartError(4, f"{spec_path} restart_source_index {want_index!r}: {error}") from error
    if spec_path.is_file():
        if want_index is not None:
            got_index = int(_read_uniform_time(chosen / "uniform" / "time")["index"])
            if src == case or isinstance(want_index, bool) or not isinstance(want_index, int) or got_index != want_index:
                raise RestartError(4, f"{spec_path} restart_source_index {want_index!r}: the write chosen from {src} is {chosen.name} at uniform/time index {got_index}"
                                      f"{' (an in-place restart cannot be a restart probe)' if src == case else ''}; the stop step was derived from index {want_index}")
    end = re.search(r"(?m)^\s*endTime\s+([^;\s]+)\s*;", ctl)
    if end is None:
        raise RestartError(4, f"{control} has no endTime")
    if kind == "continuation" and clock_stop:
        record_clock_stop = clock_stop_refusal(src, chosen, verdicts, start_time)      # the clock-stop write replaces the scheduled-write rule below
    elif kind == "continuation":
        _sc = src / "system" / "controlDict"
        _st = _sc.read_text() if _sc.is_file() else ""
        _se, _sw = re.search(r"(?m)^\s*endTime\s+([^;\s]+)\s*;", _st), re.search(r"(?m)^writeInterval\s+([^;\s]+)\s*;", _st)
        _last = math.floor(float(_se.group(1)) / float(_sw.group(1)) + 1e-9) * float(_sw.group(1)) if _se and _sw else None      # the source's last SCHEDULED write before its endTime
        if _last is None or not math.isclose(float(chosen.name), _last, rel_tol=CONTINUATION_TIME_RTOL, abs_tol=0.0):
            raise RestartError(4, f"restart_kind continuation: the last full write of {src} is {chosen.name}, not the source session's last scheduled write before its endTime "
                                  f"{_se.group(1) if _se else '(no system/controlDict endTime in the source)'}: the source did not reach its end, so this is not its continuation")
    if not float(chosen.name) < float(end.group(1)):
        raise RestartError(4, f"the last full write {chosen.name} is not before endTime {end.group(1)}: nothing to run")
    declared = {}
    s39_masked = []
    release = None
    if src != case:
        # a SIBLING (RT-1's B) is the same session's own run, written by the package that is restarting from it: its release is this one. Every other source is a state from outside and is
        # refused unless its release is decided (s34_state_refusal).
        release = s34_state_refusal(src, kind, declared_release, want_index) if sibling is None else None
        differing = compare_dictionaries(case, src, kind, declared, reading, probe, s39_masked) if kind is not None else compare_dictionaries(case, src, s39_masked=s39_masked)
        # "the kind would be silently inert": at least one masked key must differ. A fixed_dt READER at the warm-up's own dt (FD_8, 5e-8 = FD_W's) differs from it in the WRITE keys only (writeControl,
        # writeInterval, purgeWrite), not in deltaT: the check is passed by the schedule keys, and it still fails for a reader whose child.json lost write_every_step (then nothing is masked, exit 3).
        bc = bc_change_compare(case, src, arm) if kind == BC_CHANGE_KIND else None      # the declared difference lives in 0/, not in the dictionaries: its own inert check (exit 3)
        if kind is not None and kind != BC_CHANGE_KIND and not clock_stop and not any(any(a != b for a, b in v.values()) for v in declared.values()):      # a clock-stop continuation finishes its source's own horizon: it declares no run-control difference, its declaration is the chosen write (clock_stop_refusal)
            raise RestartError(3, f"restart_kind {kind}: none of {sorted([k for v in RESTART_KINDS[kind].values() for k in v] + (list(PROBE_ARM_DECLARED) if kind == 'probe_arm' else list(S46_ARM_DECLARED) if kind == 's46_arm' else list(S47_ARM_DECLARED) if kind in ('s47_arm', 's48_arm') else []))} differs from the source's: the kind would be silently inert")
        if differing and not accept_differences:
            raise RestartError(3, f"the regenerated case differs from the session that wrote {chosen.name} in "
                                  f"{', '.join(differing)}; a restart under other dictionaries is another experiment")
    record = {"resume_of_continuation": resume, "chosen": chosen.name, "chosen_index": int(_read_uniform_time(chosen / "uniform" / "time")["index"]),
              "requested_index": index, "sibling": sibling, "source": str(src), "in_place": src == case,
              "end_time": end.group(1), "directories": verdicts, "applied": apply,
              "dictionaries_differ_and_were_accepted": differing if src != case and accept_differences else []}
    if resume_branch:
        if record["chosen_index"] <= 1560 or differing:
            raise RestartError(4, "F resume requires an advanced write under the same dictionaries")
        record["resume_of_branch"] = True
    if release is not None:
        record["state_release"] = release
    if s39_masked:
        record["s39_inert_masked"] = {"system/fvSchemes": "div(phi,be) Gauss upwind (pre-S39 source; built in code under S39)"}
    if src != case and kind == BC_CHANGE_KIND:
        record["bc_change"] = {k: v for k, v in bc.items() if k != "case_p_outlet"}
        if not apply:
            record["bc_change"]["write_sha256"] = check_branch_write(chosen)
    if kind is not None:
        record["restart_kind"], record["declared_differences"] = kind, {rel: {k: list(v) for k, v in d.items()} for rel, d in declared.items()}
        if reading:
            record["fixed_dt_reading"] = True
        if clock_stop:
            record["clock_stop"] = record_clock_stop
    if not apply:
        return record
    moved = []
    if src == case:
        aside = case / "restart_discarded"
        for d in time_dirs(case):
            if float(d.name) > float(chosen.name):
                aside.mkdir(exist_ok=True)
                target = aside / d.name
                if target.exists():
                    raise RestartError(4, f"{target} already exists; refusing to overwrite discarded evidence")
                shutil.move(str(d), str(target))
                moved.append(d.name)
    else:
        target = case / chosen.name
        if target.exists():
            raise RestartError(4, f"{target} already exists in the regenerated case; refusing to overwrite")
        shutil.copytree(chosen, target)
        if kind == BC_CHANGE_KIND:
            record["bc_change"]["write_sha256"] = check_branch_write(target)
            record["bc_change"]["splice"] = bc_change_splice(target / "p", bc)
    _set_entry(control, "startFrom", "startTime")
    _set_entry(control, "startTime", chosen.name)
    record["moved_aside"] = moved
    if inject_rate_factor is not None:
        if src == case:
            raise RestartError(4, "s26_inject_rate_factor is read only on a restart from a SIBLING (a copied directory); an in-place "
                                  "restart would overwrite the session's own evidence")
        record["s26_injected"] = s26_inject_elastic_rate(case / chosen.name, inject_rate_factor)
    record["sha256"] = sha256_tree(case / chosen.name)
    (case / "restart.json").write_text(json.dumps(record, indent=1) + "\n")
    return record


def sibling_source(case: Path, child_json: Path, runs_dir: Path) -> tuple[Path, int, str]:
    """RT-1's B: (the sibling case directory, restart_index, the sibling's id) from child.json, after checking the sibling
    exists and exited 0 (run-exit-code.txt), and that this child's stop step is after the restart index."""
    try:
        spec = json.loads(child_json.read_text())
        sib, idx, stop = spec["restart_from_child"], spec["restart_index"], spec["stop_after_step"]
    except (OSError, ValueError, KeyError) as error:
        raise RestartError(4, f"{child_json}: needs restart_from_child, restart_index and stop_after_step ({error!r})") from error
    if isinstance(idx, bool) or not isinstance(idx, int) or isinstance(stop, bool) or not isinstance(stop, int) or not 1 <= idx < stop:
        raise RestartError(4, f"{child_json}: restart_index {idx!r} must be an integer in [1, stop_after_step {stop!r})")
    if not isinstance(sib, str) or "/" in sib or sib in ("", ".", ".."):
        raise RestartError(4, f"{child_json}: restart_from_child {sib!r} is not a child id")
    src = runs_dir / sib
    if not src.is_dir():
        raise RestartError(4, f"the sibling {src} does not exist: {sib} must run before {spec.get('child_id')} in the same session")
    code = src / "run-exit-code.txt"
    if not code.is_file() or code.read_text().strip() != "0":
        raise RestartError(4, f"the sibling {sib} has not finished normally ({code} is "
                              f"{'absent' if not code.is_file() else repr(code.read_text().strip())}, not 0): it must run to its stop first")
    return src, idx, sib


def _positive(name: str) -> bool:
    try:
        return float(name) > 0
    except ValueError:
        return False


CONTROLS = Path(__file__).resolve().parent.parent / "constant" / "mainCaseControls.json"


def restart_sources(children: list[str], controls: Path | None = None) -> dict[str, str]:
    """requested child -> the tarball child it restarts from. A child restarts from itself unless the controls give it `restart_source_child` (S28 R5: a restart
    probe restarts from ANOTHER session's child of that name). The controls are read only when one is present; a child the controls do not name restarts from itself."""
    path = CONTROLS if controls is None else controls
    named = {}
    if path.is_file():
        try:
            named = {c["child_id"]: c["restart_source_child"] for c in json.loads(path.read_text())["children"] if "restart_source_child" in c}
        except (ValueError, KeyError, TypeError) as error:
            raise RestartError(4, f"{path} cannot be read for restart_source_child ({error!r})") from error
    out = {}
    for c in children:
        src = named.get(c, c)
        if not isinstance(src, str) or "/" in src or src in ("", ".", ".."):
            raise RestartError(4, f"{path}: {c} names restart_source_child {src!r}, which is not a child id")
        out[c] = src
    return out


def tarball_children(children: list[str], controls: Path | None = None) -> list[str]:
    """The selected children whose state comes from the --restart-from tarball: EVERY selected child (probe design rev. 3: the fixed_dt readers restart from FD_W's returned write in a tarball, the sibling-reader
    role and its carve-out are deleted). Kept as the one place the runner asks, so a future child that restarts from elsewhere has a single seam."""
    return list(children)


def restart_state_releases(children: list[str], controls: Path | None = None) -> dict[str, str | None]:
    """requested child -> its `restart_state_release` in the controls (None: not declared, or a controls file that cannot be read). The runner passes it to s34_state_refusal at the start of a session."""
    path = CONTROLS if controls is None else controls
    rel = {}
    if path.is_file():
        try:
            rel = {c["child_id"]: c.get(STATE_RELEASE_KEY) for c in json.loads(path.read_text())["children"]}
        except (ValueError, KeyError, TypeError):
            rel = {}
    return {c: rel.get(c) for c in children}


def restart_source_indexes(children: list[str], controls: Path | None = None) -> dict[str, int | None]:
    """requested child -> its restart_source_index in the controls (None: none, or a controls file that cannot be read). The runner passes it to s34_state_refusal, which needs the write a state declaration is about."""
    path = CONTROLS if controls is None else controls
    idx = {}
    if path.is_file():
        try:
            idx = {c["child_id"]: c.get("restart_source_index") for c in json.loads(path.read_text())["children"]}
        except (ValueError, KeyError, TypeError):
            idx = {}
    return {c: idx.get(c) for c in children}


def restart_kinds(children: list[str], controls: Path | None = None) -> dict[str, str | None]:
    """requested child -> its restart_kind in the controls (None: no kind, or a controls file that cannot be read: the strictest reading, under which no S34-exempt kind applies). The runner reads it at the
    start of a session to apply s34_state_refusal to every tarball child (Allrun applies it again, per child, from child.json)."""
    path = CONTROLS if controls is None else controls
    kinds = {}
    if path.is_file():
        try:
            kinds = {c["child_id"]: c.get("restart_kind") for c in json.loads(path.read_text())["children"]}
        except (ValueError, KeyError, TypeError):
            kinds = {}
    return {c: kinds.get(c) for c in children}


def clock_stop_children(children: list[str], controls: Path | None = None) -> dict[str, bool]:
    """requested child -> whether its controls entry names CLOCK_STOP_KEY (false: not named, or a controls file that cannot be read). extract_from_tarball keeps the tail of the source's log for exactly these."""
    path = CONTROLS if controls is None else controls
    named = {}
    if path.is_file():
        try:
            named = {c["child_id"]: c.get(CLOCK_STOP_KEY) is True for c in json.loads(path.read_text())["children"]}
        except (ValueError, KeyError, TypeError):
            named = {}
    return {c: named.get(c, False) for c in children}


def extract_from_tarball(tarball: Path, children: list[str], dest: Path, controls: Path | None = None) -> dict:
    """Extract, for each child, runs/<source>/{constant,system} and every time directory that holds a `w`
    (the full writes; frames are not extracted) from a case-after-run-*.tar.gz into dest/<child>/, where <source> is the
    child itself or, for a restart probe, its `restart_source_child` (restart_sources). Two passes over the archive (the first
    reads names only). Members are written one at a time to explicit paths; no member may leave dest."""
    pat = re.compile(r"^[^/]+/runs/([^/]+)/(.+)$")
    source_of = restart_sources(children, controls)
    seen: dict[str, dict[str, set]] = {src: {} for src in set(source_of.values()) | set(source_of)}      # BATCH 111: the child itself too (a RESUMED continuation: below)
    with tarfile.open(tarball, "r:*") as tf:
        for m in tf:
            hit = pat.match(m.name)
            if m.isfile() and hit and hit.group(1) in seen:
                parts = hit.group(2).split("/")
                if parts[-1] in ("w", "time") and (parts[1:] in (["w"], ["uniform", "time"])):
                    seen[hit.group(1)].setdefault(parts[0], set()).add("/".join(parts[1:]))
    # a restartable directory holds BOTH w and uniform/time: 0/ has w only, a frame has uniform/time only
    full_src: dict[str, set] = {}
    for c, dirs in seen.items():
        full_src[c] = {d for d, have in dirs.items() if have == {"w", "uniform/time"} and _positive(d)}
    # BATCH 111 (the S45 resume of a CONTINUATION): a continuation's later session restarts from its OWN earlier session, whose tarball (or backup state) holds runs/<child>, not runs/<restart_source_child>. Own run present and the source's absent = a resume; a
    # first session's tarball is the source's run and holds no run of the continuation, so it is read as before.
    source_of = {c: (c if source_of[c] != c and full_src.get(c) and not full_src.get(source_of[c]) else source_of[c]) for c in children}
    resumed = [c for c in children if source_of[c] == c and restart_sources([c], controls)[c] != c]
    full = {c: full_src[source_of[c]] for c in children}
    missing = [f"{c}" + (f" (as {source_of[c]})" if source_of[c] != c else "") for c, s in full.items() if not s]
    if missing:
        raise RestartError(2, f"{tarball} holds no full write (a directory with w) for {', '.join(missing)}")
    wanted = 0
    bc_src = {source_of[c] for c, k in restart_kinds(children, controls).items() if k == BC_CHANGE_KIND}      # BATCH 113: a bc_change child compares its regenerated 0/ with its source's (bc_change_compare)
    dest.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tarball, "r:*") as tf:
        for m in tf:
            hit = pat.match(m.name)
            if not (m.isfile() and hit and hit.group(1) in full_src):
                continue
            src_child, rel = hit.group(1), hit.group(2)
            top = rel.split("/")[0]
            if top not in ("constant", "system") and top not in full_src[src_child] and not (top == "0" and src_child in bc_src):
                continue
            outs = []
            for child in (c for c in children if source_of[c] == src_child):
                out = (dest / child / rel).resolve()
                if dest.resolve() not in out.parents:
                    raise RestartError(4, f"archive member {m.name} would leave {dest}")
                out.parent.mkdir(parents=True, exist_ok=True)
                outs.append(out)
            # one read of the member for every child that shares the source: a second extractfile() on a gzip stream rewinds and decompresses from the start (OI-143: 138 s against 6.9 s)
            with contextlib.ExitStack() as stack:
                dsts = [stack.enter_context(open(out, "wb")) for out in outs]
                src = stack.enter_context(tf.extractfile(m))
                while chunk := src.read(1 << 20):
                    for dst in dsts:
                        dst.write(chunk)
            wanted += len(outs)
    # S34 section 5: the release of each source state, from the writing session's own log (a state written by S34 has S34_LOG_MARKER on its FCT lines). Read by streaming, never extracted (92 MB).
    releases, provenance, stops = {}, {}, {}
    clock_on = clock_stop_children(children, controls)
    clock_src = {source_of[c] for c, on in clock_on.items() if on}      # the sources whose log's tail the clock-stop rule reads
    with tarfile.open(tarball, "r:*") as tf:
        for m in tf:
            hit = re.match(r"^[^/]+/runs/([^/]+)/(log\.phaseClotAxisymmetricFluid|restart\.json)$", m.name)
            if not (m.isfile() and hit and hit.group(1) in full_src):
                continue
            if hit.group(2) == "restart.json":      # the source SESSION's own record of what it restarted from (s33_state_proof reads it; a cold start has none)
                with tf.extractfile(m) as fh:
                    provenance[hit.group(1)] = fh.read()
                continue
            with tf.extractfile(m) as fh:
                if hit.group(1) in clock_src:
                    found, n, tail = scan_release_and_tail(fh)
                    stops[hit.group(1)] = clock_stop_evidence(tail)
                else:
                    found, n = scan_release(fh)
            releases[hit.group(1)] = {"log": hit.group(2), "s34_marker": found, "markers": [m_.decode() for m_ in S34_LOG_MARKERS], "bytes_scanned": n}
    for child in resumed:
        (dest / child / RESUME_FILE).write_text(json.dumps({"resume_of": child, "tarball": str(tarball)}) + "\n")
    for child in children:
        if source_of[child] in releases:
            (dest / child / STATE_RELEASE_FILE).write_text(json.dumps(releases[source_of[child]], indent=1) + "\n")
        if source_of[child] in provenance:
            (dest / child / PROVENANCE_FILE).write_bytes(provenance[source_of[child]])
        if clock_on[child] and source_of[child] in stops:
            (dest / child / CLOCK_STOP_FILE).write_text(json.dumps(stops[source_of[child]], indent=1) + "\n")
    rec = {"tarball": str(tarball), "children": {c: sorted(s, key=float) for c, s in full.items()},
           "members_extracted": wanted}
    if releases:
        rec["state_release"] = {c: releases[source_of[c]]["s34_marker"] for c in children if source_of[c] in releases}
    if stops:
        rec["clock_stop"] = {c: stops[source_of[c]] for c in children if clock_on[c] and source_of[c] in stops}
    if any(source_of[c] != c for c in children):
        rec["restart_sources"] = {c: source_of[c] for c in children if source_of[c] != c}
    return rec


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    r = sub.add_parser("restart", help="choose and stage the restart of one case (the default command)")
    r.add_argument("case", type=Path)
    r.add_argument("--source", type=Path, default=None, help="a directory of time directories (default: the case)")
    r.add_argument("--apply", action="store_true", help="edit controlDict and stage the directory (default: report)")
    r.add_argument("--index", type=int, default=None,
                   help="restart from the full write whose uniform/time index is N, not the latest (S25 B76-RT, RT-1)")
    r.add_argument("--from-child-json", type=Path, default=None,
                   help="RT-1's B: read restart_from_child / restart_index from this child.json; the source is RUNS/<that child> (needs --runs-dir)")
    r.add_argument("--runs-dir", type=Path, default=None, help="the directory holding the sibling child's case (with --from-child-json)")
    r.add_argument("--accept-dictionary-differences", action="store_true",
                   help="MANUAL ONLY (Allrun never passes it): restart under dictionaries that differ from the "
                        "writing session's, e.g. a state written by an older package; the files are recorded in restart.json")
    e = sub.add_parser("extract", help="extract the full writes and dictionaries of children from a case-after-run tarball")
    e.add_argument("tarball", type=Path)
    e.add_argument("dest", type=Path)
    e.add_argument("children", nargs="+")
    args = ap.parse_args(sys.argv[1:] if argv is None else argv)
    try:
        if args.cmd == "extract":
            print(json.dumps(extract_from_tarball(args.tarball, args.children, args.dest), indent=1))
            return 0
        if args.cmd != "restart":
            ap.error("a command is required: restart or extract")
        index, sibling, source, inject = args.index, None, args.source, None
        if args.from_child_json is not None:
            if args.runs_dir is None or args.source is not None or args.index is not None:
                raise RestartError(4, "--from-child-json needs --runs-dir and takes neither --source nor --index")
            source, index, sibling = sibling_source(args.case, args.from_child_json, args.runs_dir)
            # S26 (solver-engineer 08b): an injection child (s26_colab_check restart_inject) names the factor in child.json.
            _spec = json.loads(args.from_child_json.read_text())
            if (_spec.get("s26_colab_check") == "restart_inject") != ("s26_inject_rate_factor" in _spec):
                raise RestartError(4, f"{args.from_child_json}: s26_colab_check restart_inject and s26_inject_rate_factor go together")
            inject = _spec.get("s26_inject_rate_factor")
        elif args.runs_dir is not None:
            raise RestartError(4, "--runs-dir is read only with --from-child-json (it would be silently inert)")
        rec = restart(args.case, source, args.apply, args.accept_dictionary_differences, index, sibling, inject)
    except RestartError as error:
        print(f"restart_driver: {error}", file=sys.stderr)
        return error.code
    print(f"restart_driver: {'restarting' if rec['applied'] else 'would restart'} from {rec['chosen']} "
          f"(of {len(rec['directories'])} time directories; end {rec['end_time']})")
    for v in rec["directories"]:
        print(f"  {v['name']:<14} {v['kind']:<8} index {v['index']}  {v['why']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
