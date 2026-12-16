#!/usr/bin/env python3
"""Quick facts of a returned run, in one call: the first thing /debug-run reads.

Per child: exit status and its meaning, end time reached or not, why it
stopped (completed / the stopAtClockTime budget / a signal / FatalError /
unexplained), steps, wall time, the assessor's admissibility and its reason,
and the head of any crash stack. Per run: the package sha the runner saw, its
verdict and the batch filter. Reads only the tail of each solver log.

It answers "did it finish, and if not, why did it stop?" -- not "why did the
physics do that". Everything it prints is read from a file it names.

Usage: python3 -B scripts/run_digest.py preflight/<stamp>-<name> [--json]
       python3 -B scripts/run_digest.py --self-test
"""
import glob
import json
import os
import re
import sys
import tempfile

SIGNALS = {4: "SIGILL", 6: "SIGABRT", 7: "SIGBUS", 8: "SIGFPE", 9: "SIGKILL",
           11: "SIGSEGV", 15: "SIGTERM"}
TAIL = 512 * 1024
CLOCK_SLACK_S = 120.0       # one step of the slowest child is far below this


def tail(path, n=TAIL):
    with open(path, "rb") as f:
        f.seek(0, 2)
        size = f.tell()
        f.seek(max(0, size - n))
        return f.read().decode(errors="replace")


def read(path, default=None):
    try:
        return open(path, errors="replace").read()
    except OSError:
        return default


def child_facts(d):
    f = {"dir": d}
    spec = json.loads(read(os.path.join(d, "child.json"), "{}") or "{}")
    f["child"] = spec.get("child_id", os.path.basename(d))
    f["series"] = spec.get("series")
    f["end_time_s"] = spec.get("end_time_s")
    rc = (read(os.path.join(d, "run-exit-code.txt"), "") or "").strip()
    f["exit"] = int(rc) if rc.lstrip("-").isdigit() else None
    w = re.search(r"WALL_SECONDS=(\d+)", read(os.path.join(d, "log.wallTime"), "") or "")
    f["wall_s"] = int(w.group(1)) if w else None
    cd = read(os.path.join(d, "system", "controlDict"), "") or ""
    m = re.search(r"type\s+stopAtClockTime;.*?stopTime\s+([0-9.eE+-]+);", cd, re.S)
    f["clock_budget_s"] = float(m.group(1)) if m else None
    # log order as assess_case.py assess_child: the clot log first; a stock-solver
    # (steady, Y_MM) child writes log.foamRun instead
    log = next((p for p in (os.path.join(d, n) for n in ("log.phaseClotAxisymmetricFluid", "log.foamRun"))
                if os.path.isfile(p)), None)
    if log is None:
        f["stop"] = "NOT STARTED (no solver log)"
        return f
    t = tail(log)
    times = re.findall(r"^Time = ([0-9.eE+-]+)", t, re.M)
    f["final_time_s"] = float(times[-1]) if times else None
    clk = re.findall(r"ClockTime = ([0-9.]+) s", t)
    f["clock_s"] = float(clk[-1]) if clk else None
    f["ended"] = bool(re.search(r"^End\s*$", t, re.M))
    # a steady child (end_time_s None) is finished only by residualControl: End alone
    # is also what its iteration cap prints
    steady = spec.get("mm_role") == "steady" or spec.get("ax_role") == "steady"
    f["converged"] = bool(re.search(r"^SIMPLE solution converged in \d+ iterations", t, re.M))
    stack = []
    if "sigHandler" in t:
        seg = t[t.index("sigHandler"):].splitlines()[1:12]
        stack = [ln.strip() for ln in seg if ln.strip().startswith("#")][:6]
    fatal = re.search(r"--> FOAM FATAL (?:IO )?ERROR.*?\n\n", t, re.S)
    f["stack"] = stack
    f["fatal"] = " ".join(fatal.group(0).split())[:300] if fatal else None
    end, fin, ex = f["end_time_s"], f["final_time_s"], f["exit"]
    reached = end is not None and fin is not None and fin >= end * (1 - 1e-6)
    if steady:
        reached = f["converged"] and f["ended"]
    # OpenFOAM ends a run once the time is within half a step of endTime
    # (Time::running). Run 20261113-033044's MCU_GATE ended 0.27 of a step
    # short, with End and exit 0, and read as STOPPED EARLY.
    dts = re.findall(r"^deltaT = ([0-9.eE+-]+)", t, re.M)
    if not steady and not reached and f["ended"] and dts and end is not None and fin is not None:
        reached = end - fin < 0.5 * float(dts[-1])
    # THE STEP-1 WATCHER (design 2026-10-02-case-free-shell-throat, rev. 3,
    # S7.3b/04 #2). watcher-stop.txt is written by clot_free_watcher.py, not
    # by Allrun, so it survives run-exit-code.txt and is checked BEFORE the
    # clock-budget/crash logic below: a watcher stop is never a clean
    # finish, whatever exit code and "End" line the solver itself left.
    watcher_stop = read(os.path.join(d, "watcher-stop.txt"), None)
    step_stop = read(os.path.join(d, "step-stop.txt"), None)
    if watcher_stop is not None:
        f["watcher_stop"] = watcher_stop.strip()
        f["stop"] = f"WATCHER-STOPPED: {watcher_stop.strip().splitlines()[0]}"
    elif ex is not None and ex > 128:
        f["stop"] = f"CRASHED {SIGNALS.get(ex - 128, 'signal %d' % (ex - 128))} (exit {ex})"
    elif ex not in (0, None):
        f["stop"] = f"FAILED exit {ex}" + (" (FOAM FatalError)" if fatal else "")
    elif step_stop is not None and ex == 0 and not reached:
        # step_stop_watcher.py touches stopAfterStep: an intended stop, exit 0 and
        # no endTime; "[LATE ...]" in the watcher's line stays visible
        f["step_stop"] = step_stop.strip()
        f["stop"] = f"STEP-STOPPED by design: {(step_stop.strip().splitlines() or [''])[0]}"
    elif reached:
        f["stop"] = "COMPLETED" + (" (SIMPLE converged)" if steady else "")
    elif steady and f["ended"] and ex == 0:
        cap = (spec.get("steady") or {}).get("iteration_cap")
        f["stop"] = f"ITERATION CAP: End without 'SIMPLE solution converged' (iteration_cap {cap}, last iteration {f['final_time_s']})"
    elif (f["clock_budget_s"] and f["clock_s"] is not None
          and f["clock_s"] >= f["clock_budget_s"] - CLOCK_SLACK_S):
        f["stop"] = (f"CLOCK BUDGET: stopAtClockTime {f['clock_budget_s']:.0f} s reached "
                     f"(ClockTime {f['clock_s']:.0f} s) before endTime")
    elif ex is None:
        f["stop"] = "UNKNOWN (no run-exit-code.txt)"
    else:
        f["stop"] = "STOPPED EARLY, UNEXPLAINED (exit 0, endTime not reached, no clock budget hit)"
    if end and fin is not None:
        f["done_pct"] = round(100.0 * fin / end, 1)
    return f


def cpu_model(run):
    """The CPU the session ran on: environment.json's s22.cpu_model, at the run root or in artifacts/*/ (runs before S22 have no s22 block: None, never a raise)."""
    for path in [os.path.join(run, "environment.json")] + sorted(glob.glob(os.path.join(run, "artifacts", "*", "environment.json"))):
        try:
            model = (json.loads(read(path, "{}") or "{}").get("s22") or {}).get("cpu_model")
        except (ValueError, AttributeError):
            continue
        if model:
            return model
    return None


def s39_limiter_line(children):
    """The S39-LIMITER verdict of one result.json: the assessor's own function (assess_case.py s39_limiter_line),
    copied because this script reads returned runs without the case's scripts. A result whose assessor predates the
    gate holds no verdict and reads unscored."""
    got = {cid: (c.get("s26") or {}) for cid, c in children.items()}
    verdict = {cid: (s.get("gates") or {}).get("S39-LIMITER") for cid, s in got.items()}
    scored = [cid for cid, v in verdict.items() if v is not None]
    if not scored:
        return "S39-LIMITER unscored"
    fail = "; ".join(f"{cid}: {got[cid].get('s39_limiter_reason')}" for cid in scored if verdict[cid] == "FAIL")
    rest = len(verdict) - len(scored)
    return "S39-LIMITER " + (f"FAIL {fail}" if fail else "PASS") + (f" ({rest} of {len(verdict)} children unscored)" if rest else "")


def digest_run(run):
    out = {"run": os.path.basename(os.path.normpath(run)), "cpu_model": cpu_model(run), "cases": []}
    rr = glob.glob(os.path.join(run, "artifacts", "*", "runner_result.json"))
    if rr:
        r = json.loads(read(rr[0]))
        out["runner"] = {k: r.get(k) for k in ("package_sha256", "source", "tag", "repo_digest",
                                               "repo_digest_recomputed", "verdict", "series_filter",
                                               "compile_exit_code", "runner_exit_code")}
    for case in sorted(glob.glob(os.path.join(run, "case-after-run-*"))):
        if not os.path.isdir(case):
            continue
        res = json.loads(read(os.path.join(case, "postProcessing", "mainCase", "result.json"), "{}") or "{}")
        why = {e.get("child_id"): e.get("why") for e in res.get("inadmissible", []) or []}
        rows = []
        for d in sorted(glob.glob(os.path.join(case, "runs", "*"))):
            if not os.path.isfile(os.path.join(d, "child.json")):
                continue
            f = child_facts(d)
            if res:
                f["admissible"] = f["child"] not in why
                f["why"] = why.get(f["child"])
            rows.append(f)
        out["cases"].append({"case": os.path.basename(case),
                             "admissible": f"{res.get('children_admissible')}/{res.get('children_total')}" if res else None,
                             "s39_limiter": s39_limiter_line(res.get("children") or {}),
                             "children": rows})
    return out


def source_line(r):
    """L1: where the code came from. A github package's sha is built in the
    notebook and is no release id; the tag and the recomputed digest are."""
    if r.get("source") != "github":
        return f"{r.get('source') or 'zip (no source recorded)'}  package {r.get('package_sha256')}"
    d, rc = r.get("repo_digest"), r.get("repo_digest_recomputed")
    return (f"github  tag {r.get('tag')}  repo_digest {d}  recomputed {rc}  "
            + ("MATCH" if d and d == rc else "MISMATCH"))


def show(dg):
    r = dg.get("runner", {})
    print(f"RUN {dg['run']}  package {str(r.get('package_sha256'))[:12]}  verdict {r.get('verdict')}  "
          f"compile {r.get('compile_exit_code')}  filter: {r.get('series_filter')}")
    print(f"SOURCE {source_line(r)}")
    print(f"CPU {dg.get('cpu_model')}")
    for c in dg["cases"]:
        print(f"CASE {c['case']}  assessor admissible {c['admissible']}")
        for f in c["children"]:
            print(f"  {f['child']:<28} {f['stop']}")
            print(f"  {'':<28} t {f.get('final_time_s')} / {f.get('end_time_s')} s ({f.get('done_pct')}%)"
                  f"  wall {f.get('wall_s')} s  clock budget {f.get('clock_budget_s')}")
            if "admissible" in f:
                print(f"  {'':<28} assessor: {'admissible' if f['admissible'] else 'INADMISSIBLE: ' + str(f.get('why'))[:220]}")
            if f.get("fatal"):
                print(f"  {'':<28} fatal: {f['fatal']}")
            for s in f.get("stack", []):
                print(f"  {'':<28} {s[:150]}")
        print(c["s39_limiter"])


def self_test():
    ok = []
    with tempfile.TemporaryDirectory() as t:
        def child(name, exit_code, times, clock, budget, end=0.005, extra="", logname="log.phaseClotAxisymmetricFluid",
                  spec=None, files=None):
            d = f"{t}/run/case-after-run-X/runs/{name}"
            os.makedirs(f"{d}/system")
            json.dump({"child_id": name, "end_time_s": end, **(spec or {})}, open(f"{d}/child.json", "w"))
            open(f"{d}/run-exit-code.txt", "w").write(f"{exit_code}\n")
            open(f"{d}/system/controlDict", "w").write(
                "functions { wallBudget { type stopAtClockTime; stopTime %d; } }\n" % budget)
            for fn, txt in (files or {}).items():
                open(f"{d}/{fn}", "w").write(txt)
            open(f"{d}/{logname}", "w").write(
                "".join(f"Time = {x}\n\nExecutionTime = 1 s  ClockTime = {clock} s\n" for x in times) + extra)
        child("done", 0, [0.0025, 0.005], 100, 50400)
        child("clock", 0, [0.001, 0.00278], 50410, 50400)
        child("early", 0, [0.001, 0.00278], 3000, 50400)
        child("fpe", 136, [4.16e-06], 6, 50400, extra="#0  Foam::error::printStack(Foam::Ostream&)\n#1  Foam::sigFpe::sigHandler(int)\n#2  ? in libc\n#3  Foam::phaseClot::solve()\n")
        # the solver's end rule: under half a step short of endTime, with End, is a finished run;
        # a whole step short, or no End line, is not
        child("halfstep", 0, [0.00498, 0.004996], 100, 50400, extra="deltaT = 1e-05\nEnd\n")
        child("fullstep", 0, [0.00498, 0.00499], 100, 50400, extra="deltaT = 1e-05\nEnd\n")
        child("noend", 0, [0.00498, 0.004996], 100, 50400, extra="deltaT = 1e-05\n")
        # V-01 + T3-01: a stock-solver steady child is read from log.foamRun and is COMPLETED
        # only on its converged line (End alone is also what the iteration cap prints)
        st = dict(logname="log.foamRun", end=None, spec={"mm_role": "steady", "steady": {"iteration_cap": 20000}})
        child("st_conv", 0, [1938, 1939], 100, 50400, extra="SIMPLE solution converged in 1939 iterations\n\nEnd\n", **st)
        child("st_cap", 0, [19999, 20000], 100, 50400, extra="End\n", **st)
        child("st_fpe", 136, [10], 6, 50400, **st)
        child("st_noend", 0, [10], 100, 50400, extra="SIMPLE solution converged in 10 iterations\n", **st)
        # T3-06 (c): step-stop.txt is a by-design stop at exit 0, and never hides a crash
        ss = {"step-stop.txt": "STEP-STOP: touched stopAfterStep at PHASE_CLOT_DT step=19 [LATE 1 step]\n"}
        child("stepstop", 0, [0.001, 0.00278], 3000, 50400, files=ss)
        child("stepstop_crash", 136, [0.001], 3000, 50400, files=ss)
        dg = digest_run(f"{t}/run")
        # S33: the CPU model, from environment.json at the run root or in artifacts/*/; a run without one (or without an s22 block, or with a broken file) reads None and does not raise
        for label, files, want_cpu in (("none", {}, None),
                                       ("root", {"environment.json": json.dumps({"s22": {"cpu_model": "Intel(R) Xeon(R) CPU @ 2.20GHz"}})}, "Intel(R) Xeon(R) CPU @ 2.20GHz"),
                                       ("artifacts", {"artifacts/main_case_v1/environment.json": json.dumps({"s22": {"cpu_model": "AMD EPYC 7B12"}})}, "AMD EPYC 7B12"),
                                       ("no_s22", {"environment.json": json.dumps({"machine": "x"})}, None),
                                       ("broken", {"environment.json": "{not json"}, None),
                                       ("not_a_dict", {"environment.json": "[1]"}, None),
                                       ("s22_null", {"environment.json": json.dumps({"s22": None})}, None)):
            rd = f"{t}/cpu_{label}"
            os.makedirs(f"{rd}/case-after-run-X", exist_ok=True)
            for rel, txt in files.items():
                os.makedirs(os.path.dirname(f"{rd}/{rel}"), exist_ok=True)
                open(f"{rd}/{rel}", "w").write(txt)
            got_cpu = digest_run(rd)["cpu_model"]
            good = got_cpu == want_cpu
            ok.append(good)
            print(f"{'ok  ' if good else 'FAIL'} cpu_model {label}: {got_cpu!r} (want {want_cpu!r})")
        got = {f["child"]: f["stop"].split()[0] for f in dg["cases"][0]["children"]}
        want = {"done": "COMPLETED", "clock": "CLOCK", "early": "STOPPED", "fpe": "CRASHED",
                "halfstep": "COMPLETED", "fullstep": "STOPPED", "noend": "STOPPED",
                "st_conv": "COMPLETED", "st_cap": "ITERATION", "st_fpe": "CRASHED", "st_noend": "STOPPED",
                "stepstop": "STEP-STOPPED", "stepstop_crash": "CRASHED"}
        for k, v in want.items():
            good = got.get(k) == v
            ok.append(good)
            print(f"{'ok  ' if good else 'FAIL'} {k}: {got.get(k)} (want {v})")
        ss_stop = [f for f in dg["cases"][0]["children"] if f["child"] == "stepstop"][0]["stop"]
        good = "[LATE 1 step]" in ss_stop
        ok.append(good)
        print(f"{'ok  ' if good else 'FAIL'} step-stop keeps the watcher's LATE suffix")
        fpe = [f for f in dg["cases"][0]["children"] if f["child"] == "fpe"][0]
        good = "SIGFPE" in fpe["stop"] and fpe["stack"] and "phaseClot::solve" in fpe["stack"][-1]
        ok.append(bool(good))
        print(f"{'ok  ' if good else 'FAIL'} fpe names SIGFPE and keeps the frames after sigHandler")
    kid = lambda v, why=None: {"s26": {"gates": {"S39-LIMITER": v}, "s39_limiter_reason": why}}
    for children, want in (({}, "S39-LIMITER unscored"), ({"a": {"s26": {"gates": {"S26-SPD": "PASS"}}}}, "S39-LIMITER unscored"),
                           ({"a": kid("PASS"), "b": kid(None)}, "S39-LIMITER PASS (1 of 2 children unscored)"),
                           ({"a": kid("PASS"), "b": kid("FAIL", "row 3")}, "S39-LIMITER FAIL b: row 3")):
        good = s39_limiter_line(children) == want
        ok.append(good)
        print(f"{'ok  ' if good else 'FAIL'} {s39_limiter_line(children)!r} (want {want!r})")
    print("SELF-TEST", "PASS" if all(ok) else "FAIL")
    return 0 if all(ok) else 1


def main(argv):
    if argv[:1] == ["--self-test"]:
        return self_test()
    if not argv:
        print(__doc__)
        return 2
    dg = digest_run(argv[0])
    if "--json" in argv:
        print(json.dumps(dg, indent=1, default=str))
    else:
        show(dg)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
