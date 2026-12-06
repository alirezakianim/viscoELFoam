#!/usr/bin/env python3
"""S45 design 2.1 (research/designs/2026-12-03-S45-checkpoint-and-resume.md): the solver's write-on-request hook, pinned in the SOURCE.

typecheck_solver.sh (gate C1) shows the hook compiles; it does not show that it is the hook the design names, nor that its acknowledgement is the line the runner
reads. Nothing else in the suite reads this text: scripts/check_checkpoint.py drives a python stub, not the solver. Pins (comments stripped, postSolve cut by symbol):

  H1  one hook, in postSolve: `if (isFile(runTime.path()/"writeCheckpoint"))`, and the file name is the runner's CHECKPOINT_REQUEST
  H2  its place: after `blockPattern_.afterWrite = runTime.writeTime();` and after `storeRestartState();`, both at the top level of postSolve
  H3  the request file is removed BEFORE anything is written (the runner's acknowledgement rule needs it gone)
  H4  the write is the two direct calls of Time::writeObject, in its order: `runTime.writeTimeDict();` then
      `runTime.objectRegistry::writeObject(runTime.writeFormat(), IOstream::currentVersion, runTime.writeCompression(), true);`
  H5  nothing in the hook sets the write flag or ends the run: no writeNow, writeOnce, writeAndEnd, const_cast, endTime, stopAt, `++`
  H6  the acknowledgement `Info<< "PHASE_CLOT_CHECKPOINT time=" << runTime.name() << " index=" << runTime.timeIndex() << endl;` comes after both writes, and the line it
      prints matches the runner's _CK_ACK regular expression (the same spelling and fields)
  H7  the hook is the last thing before the `Diagnostic only` comment that was there before it (nothing is moved or deleted around it)
  H8  `#include "OSspecific.H"` (isFile, rm)

Repair R, T7 (design "Repair R, rev. 1", R.6): Allrun and the runner, pinned in their text (comments stripped), the same self-test with its own mutants:
  R7a  Allrun defines `pack_finished()`: gated on `${AM2020_FINISHED_DIR:-}` being non-empty, `timeout 600 python3 "$gate/scripts/pack_finished.py"`, then `return 0` (the status is ignored)
  R7b  every write of run-exit-code.txt (3 sites) is followed at once by `pack_finished "$case"`, and there is no other call
  R7c  the runner exports and clears the same variable: `os.environ["AM2020_FINISHED_DIR"] = ` once, `os.environ.pop("AM2020_FINISHED_DIR"` once

  python3 -B scripts/check_s45_hook.py              live tree: exit 0 / 1
  python3 -B scripts/check_s45_hook.py --self-test  each mutant must fail its pin; the no-op control must pass
"""
from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOLVER = ROOT / "user-applications" / "phaseClotAxisymmetricFluid" / "phaseClotAxisymmetricFluid.C"
RUNNER = ROOT / "cases" / "AM2020_planar_mural_detachment" / "scripts" / "run_main_case_colab.py"
ALLRUN = ROOT / "cases" / "AM2020_planar_mural_detachment" / "Allrun"
SYMBOL = "void Foam::solvers::phaseClotAxisymmetricFluid::postSolve()"

CALL_A = "runTime.writeTimeDict();"
CALL_B = "runTime.objectRegistry::writeObject(runTime.writeFormat(),IOstream::currentVersion,runTime.writeCompression(),true);"
ACK = 'Info<<"PHASE_CLOT_CHECKPOINT time="<<runTime.name()<<" index="<<runTime.timeIndex()<<endl;'
FORBIDDEN = ("writeNow", "writeOnce", "writeAndEnd", "const_cast", "endTime", "stopAt", "++", "writeTime_")


def strip_comments(t: str) -> str:
    t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
    return re.sub(r"//[^\n]*", "", t)


def squash(t: str) -> str:
    """Whitespace outside string literals removed, so a re-wrapped statement is the same statement."""
    parts = re.split(r'("(?:[^"\\]|\\.)*")', t)
    return "".join(p if p.startswith('"') else re.sub(r"\s+", "", p) for p in parts)


def function_body(text: str, symbol: str):
    i = text.find(symbol)
    if i < 0 or text.count(symbol) != 1:
        return None
    j = text.index("{", i)
    depth = 0
    for k in range(j, len(text)):
        depth += (text[k] == "{") - (text[k] == "}")
        if depth == 0:
            return text[j + 1:k]
    return None


def top_level_statements(body: str):
    """-> [(statement text squashed, brace depth at its start)]: a cheap tokenizer, enough to tell a top-level statement from one under an if."""
    out, depth, cur = [], 0, []
    for ch in body:
        if ch == "{":
            depth += 1
            cur.append(ch)
        elif ch == "}":
            depth -= 1
            cur.append(ch)
        elif ch == ";":
            cur.append(ch)
            out.append((squash("".join(cur)), depth))
            cur = []
        else:
            cur.append(ch)
    return out


def runner_constants(src: str) -> dict:
    found = {}
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name == "CHECKPOINT_REQUEST":
                found[name] = ast.literal_eval(node.value)
            elif name == "_CK_ACK" and isinstance(node.value, ast.Call) and node.value.args:
                found[name] = ast.literal_eval(node.value.args[0])
    return found


def check(solver_text: str, runner_src: str) -> list:
    bad = []
    if '#include "OSspecific.H"' not in solver_text:
        bad.append('H8: the solver does not include "OSspecific.H" (isFile, rm)')
    code = strip_comments(solver_text)
    body = function_body(code, SYMBOL)
    if body is None:
        return bad + [f"the symbol `{SYMBOL}` is not found exactly once: re-read the pins"]
    consts = runner_constants(runner_src)
    if set(consts) != {"CHECKPOINT_REQUEST", "_CK_ACK"}:
        return bad + [f"the runner no longer holds CHECKPOINT_REQUEST and _CK_ACK as module constants (found {sorted(consts)})"]
    flat = squash(body)
    cond = f'if(isFile(runTime.path()/"{consts["CHECKPOINT_REQUEST"]}"))'
    if flat.count(cond) != 1:
        return bad + [f"H1: the hook condition `{cond}` is not in postSolve exactly once ({flat.count(cond)}); the runner's request file is {consts['CHECKPOINT_REQUEST']!r}"]
    if code.count('"writeCheckpoint"') != 2:      # the isFile test and the rm
        bad.append(f"H1: the name \"writeCheckpoint\" is in the solver {code.count(chr(34) + 'writeCheckpoint' + chr(34))} times, wanted 2 (the test and the rm)")
    at = flat.index(cond)
    after_cond = flat[at + len(cond):]
    if not after_cond.startswith("{"):
        return bad + ["H1: the hook is not a braced block"]
    depth, end = 0, None
    for k, ch in enumerate(after_cond):
        depth += (ch == "{") - (ch == "}")
        if depth == 0:
            end = k
            break
    hook = after_cond[1:end]
    before = flat[:at]
    # H2: place, at the top level of postSolve
    stmts = top_level_statements(body)
    seq = [s for s, d in stmts if d == 0]
    try:
        i_aw = next(i for i, s in enumerate(seq) if s.endswith("blockPattern_.afterWrite=runTime.writeTime();"))
        i_st = next(i for i, s in enumerate(seq) if s.endswith("storeRestartState();"))
    except StopIteration:
        return bad + ["H2: `blockPattern_.afterWrite = runTime.writeTime();` or `storeRestartState();` is not a top-level statement of postSolve"]
    hook_pos = flat.index(cond)
    pos_aw, pos_st = flat.index("blockPattern_.afterWrite=runTime.writeTime();"), flat.index("storeRestartState();")
    if not (pos_aw < pos_st < hook_pos):
        bad.append("H2: the hook is not after both `blockPattern_.afterWrite = ...` and `storeRestartState();`")
    if before.count("{") != before.count("}"):
        bad.append("H2: the hook is not at the top level of postSolve (an enclosing brace is open before it)")
    if flat.count("storeRestartState();") != 1:
        bad.append("H2: storeRestartState(); is not called exactly once in postSolve")
    # H3 / H4 / H6: order inside the hook
    rm = f'rm(runTime.path()/"{consts["CHECKPOINT_REQUEST"]}");'
    for name, piece in (("H3 the rm", rm), ("H4 writeTimeDict", CALL_A), ("H4 objectRegistry::writeObject", CALL_B), ("H6 the acknowledgement", ACK)):
        if hook.count(piece) != 1:
            bad.append(f"{name}: `{piece}` is not in the hook exactly once")
    if all(hook.count(p) == 1 for p in (rm, CALL_A, CALL_B, ACK)) and not (hook.index(rm) < hook.index(CALL_A) < hook.index(CALL_B) < hook.index(ACK)):
        bad.append("H3/H4/H6: the order is not rm, writeTimeDict, objectRegistry::writeObject, acknowledgement")
    if hook != rm + CALL_A + CALL_B + ACK:
        bad.append("H4/H5: the hook holds something besides rm, the two writes and the acknowledgement")
    for token in FORBIDDEN:
        if token in hook:
            bad.append(f"H5: `{token}` in the hook")
    # H6: the printed line is what the runner reads
    lits = re.findall(r'"([^"]*)"', ACK)       # the two literals the hook prints around the time name and the index
    printed = lits[0] + "0.04350573652" + lits[1] + "1952"
    if re.match(consts["_CK_ACK"], printed) is None or re.match(consts["_CK_ACK"], printed.replace("index=", "idx=")) is not None:
        bad.append("H6: the runner's _CK_ACK does not match the acknowledgement line the hook prints (or it matches a misspelling)")
    elif "PHASE_CLOT_CHECKPOINT time=" not in ACK or ' index=' not in ACK:
        bad.append("H6: the pinned acknowledgement text lost a field")
    # H7: nothing is moved or deleted around it: the comment the hook was inserted above is still the next thing in the raw source
    raw = solver_text
    k = raw.find("// Diagnostic only, and only when asked for.")
    j = raw.find("// S45 2.1: after afterWrite")
    if k < 0 or j < 0 or not (raw.find("storeRestartState();", raw.find(SYMBOL)) < j < k):
        bad.append("H7: the hook is no longer between storeRestartState(); and the `Diagnostic only` comment")
    return bad


def allrun_check(allrun: str, runner_src: str) -> list:
    """Repair R, T7: the call sites in Allrun and the variable the runner exports."""
    bad = []
    lines = [ln for ln in allrun.splitlines() if not ln.lstrip().startswith("#")]
    text = "\n".join(lines)
    func = re.search(r"(?m)^pack_finished\(\) \{\n(.*?)^\}", text, re.S)
    if func is None:
        return [f"R7a: Allrun does not define pack_finished()"]
    body = func.group(1)
    if '[ -n "${AM2020_FINISHED_DIR:-}" ] &&' not in body:
        bad.append("R7a: pack_finished() is not gated on a non-empty ${AM2020_FINISHED_DIR:-}")
    if 'timeout 600 python3 "$gate/scripts/pack_finished.py" "$1" "$AM2020_FINISHED_DIR"' not in body:
        bad.append("R7a: pack_finished() does not run `timeout 600 python3 \"$gate/scripts/pack_finished.py\" \"$1\" \"$AM2020_FINISHED_DIR\"`")
    if body.strip().splitlines()[-1].strip() != "return 0":
        bad.append("R7a: pack_finished() does not end in `return 0` (its status must be ignored)")
    writes = [i for i, ln in enumerate(lines) if re.search(r">\s*\"?(\$case/)?run-exit-code\.txt", ln)]
    calls = [i for i, ln in enumerate(lines) if ln.strip() == 'pack_finished "$case"']
    if len(writes) != 3:
        bad.append(f"R7b: Allrun writes run-exit-code.txt at {len(writes)} sites, the pins were written for 3: re-read them")
    for i in writes:
        if i + 1 not in calls:
            bad.append(f"R7b: the write of run-exit-code.txt `{lines[i].strip()}` is not followed at once by pack_finished \"$case\"")
    if len(calls) != len(writes):
        bad.append(f"R7b: {len(calls)} calls of pack_finished \"$case\" for {len(writes)} writes")
    for key, want in (('os.environ["AM2020_FINISHED_DIR"] = ', 1), ('os.environ.pop("AM2020_FINISHED_DIR"', 1)):
        if runner_src.count(key) != want:
            bad.append(f"R7c: the runner holds `{key}` {runner_src.count(key)} times, wanted {want}")
    return bad


def allrun_mutants(allrun: str) -> list:
    def sub(old, new, count=1):
        assert allrun.count(old) == count, f"anchor count {allrun.count(old)} != {count}: {old[:60]!r}"
        return allrun.replace(old, new)

    return [
        ("R7b the call is removed at the setup-failure site", sub('        echo "$setup_code" > "$case/run-exit-code.txt"\n        pack_finished "$case"\n', '        echo "$setup_code" > "$case/run-exit-code.txt"\n')),
        ("R7b the call is removed at the child.env site", sub('          echo "$env_code" > run-exit-code.txt\n          pack_finished "$case"\n', '          echo "$env_code" > run-exit-code.txt\n')),
        ("R7b the call is removed at the solver-exit site", sub('      echo "$code" > run-exit-code.txt\n      pack_finished "$case"\n', '      echo "$code" > run-exit-code.txt\n')),
        ("R7b the call comes before the write", sub('      echo "$code" > run-exit-code.txt\n      pack_finished "$case"\n', '      pack_finished "$case"\n      echo "$code" > run-exit-code.txt\n')),
        ("R7a the gate is removed", sub('[ -n "${AM2020_FINISHED_DIR:-}" ] && timeout 600', "timeout 600")),
        ("R7a the timeout is removed", sub("&& timeout 600 python3", "&& python3")),
        ("R7a the status is not ignored", sub("    return 0\n}\n# <<< Repair R pack", "}\n# <<< Repair R pack")),
    ]


def mutants(solver: str) -> list:
    def sub(old, new, count=1):
        assert solver.count(old) == count, f"anchor count {solver.count(old)} != {count}: {old[:60]!r}"
        return solver.replace(old, new)

    hook_start = solver.index("    // S45 2.1: after afterWrite")
    hook_end = solver.index("    // Diagnostic only, and only when asked for.")
    hook = solver[hook_start:hook_end]
    store = "    // S25 C: LAST, after every writer of the persisted scalars this step.\n    storeRestartState();\n\n"
    assert solver.count(store) == 1
    moved = solver.replace(hook, "").replace(store, hook + store)
    return [
        ("H2 hook moved above storeRestartState", moved),
        ("H4/H5 write flag set: writeNow instead of the direct calls", sub("runTime.writeTimeDict();", "const_cast<Time&>(runTime).writeNow();")),
        ("H3 the request file is not removed", sub('        rm(runTime.path()/"writeCheckpoint");\n', "")),
        ("H3 rm after the writes", sub('        rm(runTime.path()/"writeCheckpoint");\n        runTime.writeTimeDict();', '        runTime.writeTimeDict();\n        rm(runTime.path()/"writeCheckpoint");')),
        ("H4 the time dictionary is not written", sub("        runTime.writeTimeDict();\n", "")),
        ("H4 the registry write loses its `true`", sub("            runTime.writeCompression(),\n            true\n", "            runTime.writeCompression()\n")),
        ("H4 the registry is written ASCII always (writeFormat dropped)", sub("            runTime.writeFormat(),\n            IOstream::currentVersion,\n            runTime.writeCompression(),\n            true\n", "            IOstream::ASCII,\n            IOstream::currentVersion,\n            runTime.writeCompression(),\n            true\n")),
        ("H6 acknowledgement spelling: idx=", sub('" index=" << runTime.timeIndex() << endl;', '" idx=" << runTime.timeIndex() << endl;')),
        ("H6 acknowledgement field: time name replaced by the index", sub("CHECKPOINT time=\" << runTime.name()\n            << \" index=\"", "CHECKPOINT time=\" << runTime.timeIndex()\n            << \" index=\"")),
        ("H3/H4/H6 acknowledgement printed before the writes", sub('        Info<< "PHASE_CLOT_CHECKPOINT time=" << runTime.name()\n            << " index=" << runTime.timeIndex() << endl;\n', "").replace("        runTime.writeTimeDict();", '        Info<< "PHASE_CLOT_CHECKPOINT time=" << runTime.name()\n            << " index=" << runTime.timeIndex() << endl;\n        runTime.writeTimeDict();')),
        ("H1 another request file name", sub('isFile(runTime.path()/"writeCheckpoint")', 'isFile(runTime.path()/"writeCheckpoints")')),
        ("H8 the include is dropped", sub('#include "OSspecific.H"             // S45: isFile, rm (the write on request)\n', "")),
        ("H1 the hook is under another condition", sub('    if (isFile(runTime.path()/"writeCheckpoint"))\n    {', '    if (runTime.writeTime() && isFile(runTime.path()/"writeCheckpoint"))\n    {')),
        ("H4/H5 an extra statement in the hook", sub("        runTime.writeTimeDict();", "        runTime.setDeltaT(runTime.deltaTValue());\n        runTime.writeTimeDict();")),
        ("H2 hook inside an enclosing block", solver.replace(hook, "    if (true)\n    {\n" + hook + "    }\n\n")),
    ]


def main() -> int:
    solver, runner = SOLVER.read_text(), RUNNER.read_text()
    if "--self-test" not in sys.argv:
        bad = check(solver, runner) + allrun_check(ALLRUN.read_text(), runner)
        for b in bad:
            print("FAIL", b)
        print("S45 hook pins:", "FAILED" if bad else "all hold (H1-H8, R7a-R7c)")
        return 1 if bad else 0
    problems = check(solver, runner)
    print(("PASS " if not problems else "FAIL ") + "control (the live source holds every pin)" + ("" if not problems else f": {problems}"))
    fails = 1 if problems else 0
    for name, text in mutants(solver):
        pins = name.split(" ", 1)[0].split("/")
        got = check(text, runner)
        right = [g for g in got if any(g.startswith(p) for p in pins)]      # refused by the pin it is aimed at, not by an unrelated one
        print(("PASS " if right else "FAIL ") + f"mutant `{name}` is refused" + (f": {right[0][:110]}" if right else f": NOT REFUSED by {pins} (got {[g[:40] for g in got]})"))
        fails += 0 if right else 1
    allrun = ALLRUN.read_text()
    problems = allrun_check(allrun, runner)
    print(("PASS " if not problems else "FAIL ") + "control (the live Allrun and runner hold R7a-R7c)" + ("" if not problems else f": {problems}"))
    fails += 1 if problems else 0
    for name, text in allrun_mutants(allrun):
        got = [g for g in allrun_check(text, runner) if g.startswith(name.split(" ", 1)[0])]
        print(("PASS " if got else "FAIL ") + f"mutant `{name}` is refused" + (f": {got[0][:110]}" if got else ": NOT REFUSED"))
        fails += 0 if got else 1
    runner_bad = runner.replace('os.environ["AM2020_FINISHED_DIR"] = ', 'os.environ["AM2020_FINISHED"] = ')
    got = [g for g in allrun_check(allrun, runner_bad) if g.startswith("R7c")] if runner_bad != runner else []
    print(("PASS " if got else "FAIL ") + "mutant `the runner exports another name` is refused (R7c)" + (f": {got[0][:110]}" if got else ": NOT REFUSED"))
    fails += 0 if got else 1
    runner_bad = runner.replace('r"^PHASE_CLOT_CHECKPOINT time=(\\S+) index=(\\d+)\\s*$"', 'r"^PHASE_CLOT_CHECKPOINT time=(\\S+) idx=(\\d+)\\s*$"')
    got = check(solver, runner_bad) if runner_bad != runner else []
    got = [g for g in got if g.startswith("H6")]
    print(("PASS " if got else "FAIL ") + "mutant `the runner's regex spells idx=` is refused (H6)" + (f": {got[0][:110]}" if got else ": NOT REFUSED"))
    fails += 0 if got else 1
    runner_bad = runner.replace('CHECKPOINT_REQUEST = "writeCheckpoint"', 'CHECKPOINT_REQUEST = "writeCheckpoint2"')
    got = check(solver, runner_bad) if runner_bad != runner else []
    got = [g for g in got if g.startswith("H1")]
    print(("PASS " if got else "FAIL ") + "mutant `the runner asks for another file name` is refused (H1)" + (f": {got[0][:110]}" if got else ": NOT REFUSED"))
    fails += 0 if got else 1
    print("self-test:", "FAILED" if fails else "every mutant refused, control passes")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
