#!/usr/bin/env python3
"""S46 stage 2 / S5-2: every S48_* child and S5_2 (BATCH 109 and 110) constructs through create_cases.py in a TEMP COPY, its cards read against the designs, G4S and G4P write `be` at the movie marks, and each refusal is seen to fire.

Offline, no OpenFOAM. Designs read (the literals below are theirs, not the controls'; the real tree is never written):
  research/designs/2026-12-06-S46-stage2-fibre-network-production.md rev. 2: 4.3 (tearStretchMeasure `total`: fibreNetwork only, the arm AT and the Gate 4 children G4S G4P AR carry it, A' B1 B2 B0' A0 G4C do not),
    10.1 (launch 1: arms B1 AP B2 A0 B0P AT, W86_M22 write 1034, fixed 48 us, ONE phase pass, probe off; 40 / 10 steps), 10.2 (G4S: G0 3.06 kPa, kappa 0.33, lc 2.10, k = sqrt(0.5 x 3.5) e-15 m2; G4C = BM21's card, kappa 0.98;
    G4P = G4S with deltaT x (1 - 1e-9); AR = G4S, one step), rule 4.10 and "Write schedule (rev. 2)": `be` at 19.8 20.9 22.0 23.1 ms and the full writes 12.1 and 24.2 ms, in the time directories of the 1.1 ms movie.
  research/designs/2026-12-02-step4-clot-type-link.md rev. 3 (S5-2, R11): W86_BM's card with G0 6331 Pa, lc 2.27, lf 1.50, today's law, 24.2 ms, no `be` frames beyond the full writes.
What it checks
  1. each child generates (launch sets as the notebook runs them: launch 1 with W86_M22, then G4S G4C G4P AR, then S5_2);
  2. the dictionaries carry the design's card (law, kappa, lc, lf, G ratio 6331 : 3060, k, tearStretchMeasure, steps, library, fixed step, no cell-set probe);
  3. rule 4.10: the write times the controlDict gives `be` (its writeObjects windows and the main writeInterval, read as OpenFOAM's timeControl does: startTime + n x interval, to endTime) contain 19.8 20.9 22.0 23.1 24.2 ms
     in G4S and G4P, each is a time of the movie set (which writes thetaNetRef), and G4C, AR and S5_2 carry no extra frames;
  4. restart_driver accepts the six launch-1 arms on a stub source;
  5. NEGATIVES, each run on its own on a mutated copy of the controls and each refused for its stated reason: `total` under today's law, an unknown word, `total` missing on AT and on G4S and G4P, `total` present on A' (AP) and on B1 and on G4C,
     `total` on an older release's library, G4P's step, and (the generator accepts them: this check refuses) a 2-frame `be` schedule, the chain without the 23.1 ms window, a window off the movie marks, a movie without thetaNetRef.
Run: python3 -I -B scripts/check_s48_arm_children.py [--self-test]      exit 0 = every check passed.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASES = ("AM2020_planar_mural_detachment", "AM2020_mural_geometry_gate", "AM2020_straight_tube_growth_mechanics_smoke")
P = "constant/phaseClotProperties"
LAUNCH1 = ("S48_B1", "S48_AP", "S48_B2", "S48_A0", "S48_B0P", "S48_AT")      # the design's interleave (10.1): the matrix order of the launch
GATE4 = ("S48_G4S", "S48_G4C", "S48_G4P", "S48_AR")
FAILS: list[str] = []

# design 10.1: arm -> (skeletonLaw, kappa, steps, solver library, tearStretchMeasure)
FN, VL = "fibreNetwork", "valanisLandelTrilinear"
ARMS = {"S48_B1": (VL, 0.98, 40, None, None), "S48_AP": (FN, 0.33, 40, None, None), "S48_B2": (VL, 0.98, 40, None, None),
        "S48_A0": (FN, 0.33, 10, "s47", None), "S48_B0P": (VL, 0.98, 40, "s47", None), "S48_AT": (FN, 0.33, 10, None, "total")}
# design 10.2 and step4 R11: child -> (skeletonLaw, kappa, lc, tearStretchMeasure, G0 Pa)
COLD = {"S48_G4S": (FN, 0.33, 2.1, "total", 3060.0), "S48_G4C": (VL, 0.98, 2.1, None, 3060.0), "S48_G4P": (FN, 0.33, 2.1, "total", 3060.0),
        "S48_AR": (FN, 0.33, 2.1, "total", 3060.0), "S5_2": (VL, 0.98, 2.27, None, 6331.0)}
K_PHYS = math.sqrt(0.5 * 3.5) * 1e-15      # design decision 8.3 (10.2): k = sqrt(0.5 x 3.5) e-15 m2
MARKS = [Fraction(n, 10000) for n in (198, 209, 220, 231, 242)]      # rule 4.10: 19.8 20.9 22.0 23.1 24.2 ms, exact


def check(ok: bool, what: str) -> None:
    print(("PASS  " if ok else "FAIL  ") + what)
    if not ok:
        FAILS.append(what)


def load_driver(case: Path):
    spec = importlib.util.spec_from_file_location("restart_driver_s48", case / "scripts" / "restart_driver.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def copy_cases(dst: Path) -> Path:
    for c in CASES:
        shutil.copytree(ROOT / "cases" / c, dst / "cases" / c, ignore=shutil.ignore_patterns("runs", "__pycache__", "postProcessing", "log.*"))
    return dst / "cases" / CASES[0]


def gen(case: Path, words: list) -> tuple[int, str]:
    done = subprocess.run([sys.executable, "-I", "-B", str(case / "scripts" / "create_cases.py")] + words, capture_output=True, text=True, cwd=case)
    said = (done.stdout + done.stderr).strip().splitlines()
    return done.returncode, (said[-1] if said else "")


def generate(tmp: Path, sets: list) -> Path:
    """One temp copy; each launch's filter words generated in turn (a launch set is capped at 8 GiB: the generator prices the SET) and merged into runs/. matrix order of each set is kept in ORDER."""
    case = copy_cases(tmp)
    merged = tmp / "merged_runs"
    merged.mkdir()
    for words in sets:
        rc, last = gen(case, words)
        check(rc == 0, f"create_cases.py {' '.join(words)} exit {rc}" + ("" if rc == 0 else ": " + last[:600]))
        if rc == 0:
            order = [c["child_id"] for c in json.loads((case / "runs" / "matrix.json").read_text())]
            ORDER.append(order)
            for d in (case / "runs").iterdir():
                if d.is_dir():
                    shutil.move(str(d), str(merged / d.name))
            shutil.rmtree(case / "runs")
    shutil.move(str(merged), str(case / "runs"))
    return case


ORDER: list = []


# ---- reading the dictionaries -------------------------------------------------------------------------------------------------------------------------
def dict_text(run: Path, rel: str) -> str:
    return re.sub(r"//[^\n]*", "", (run / rel).read_text())


def entry(text: str, key: str):
    m = re.findall(rf"(?m)^\s*{key}\s+([^;{{}}\s]+)\s*;", text)
    return m[0] if len(m) == 1 else (None if not m else m)


def _blocks(ctl: str) -> dict:
    return {m.group(1): m.group(2) for m in re.finditer(r"(?ms)^    ((?:movieSet|beSet)\d+)\s*\n\s*\{(.*?)\n    \}", ctl)}


def _num(block: str, key: str):
    m = re.search(rf"(?m)^\s*{key}\s+(\S+)\s*;", block)
    return Fraction(m.group(1)) if m else None


def write_times(ctl: str, prefix: str) -> set:
    """The times the writeObjects windows named `prefix*` write, exactly (timeControl.C 136-158, 284-300 of OpenFOAM-13: startTime + n x writeInterval, from startTime, to endTime), and, for `be`, the main writeInterval's full writes."""
    out = set()
    for name, b in _blocks(ctl).items():
        if not name.startswith(prefix):
            continue
        s, e, iv = _num(b, "startTime"), _num(b, "endTime"), _num(b, "writeInterval")
        if None in (s, e, iv) or iv <= 0:
            continue
        n = 0
        while s + n * iv <= e:
            out.add(s + n * iv)
            n += 1
    return out


def be_problems(ctl: str) -> list:
    """Rule 4.10's offline half for G4S and G4P: be at the five marks, in the movie's time directories, the movie writing thetaNetRef."""
    problems = []
    end, iv = _num(ctl, "endTime"), _num(ctl, "writeInterval")
    full = {n * iv for n in range(int(end / iv) + 1)} if iv else set()
    be, movie = write_times(ctl, "beSet") | full, write_times(ctl, "movieSet")
    missing = [m for m in MARKS if m not in be]
    if missing:
        problems.append("be is not written at " + ", ".join(f"{float(m) * 1e3:.1f} ms" for m in missing))
    off = sorted(t for t in be if t not in movie and t not in full)
    if off:
        problems.append("be is written at a time that is not a movie time: " + ", ".join(f"{float(t) * 1e3:.4g} ms" for t in off))
    notmovie = [m for m in MARKS if m in be and m not in movie]
    if notmovie:
        problems.append("a be mark is not a time of the movie set: " + ", ".join(f"{float(m) * 1e3:.1f} ms" for m in notmovie))
    if not any("thetaNetRef" in b and "theta" in b for n, b in _blocks(ctl).items() if n.startswith("movieSet")):
        problems.append("the movie set does not write thetaNetRef")
    return problems


def extra_be_frames(ctl: str) -> set:
    end, iv = _num(ctl, "endTime"), _num(ctl, "writeInterval")
    full = {n * iv for n in range(int(end / iv) + 1)}
    return write_times(ctl, "beSet") - full


# ---- stub source for restart_driver (the s47 check's: W86_M22's write 1034 as run 20261202-215401 wrote it) -----------------------------------------------
def stub_source(case: Path, dest: Path) -> Path:
    src = case / "runs" / "W86_M22"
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
    (w / "uniform" / "time").write_text('FoamFile {}\nvalue 0.0242;\nname "0.0242";\nindex 1034;\ndeltaT 4.8e-05;\n// ************************************************************************* //\n')
    (dest / "log.phaseClotAxisymmetricFluid").write_text("PHASE_CLOT_S34_CONFIG x=1\nEnd\n")
    return dest


# ---- the checks ---------------------------------------------------------------------------------------------------------------------------------------
def card_checks(case: Path) -> None:
    runs = case / "runs"
    m22 = dict_text(runs / "W86_M22", P)
    for cid, (law, kappa, steps, lib, tear) in ARMS.items():
        r = runs / cid
        t, j = dict_text(r, P), json.loads((r / "child.json").read_text())
        ctl = dict_text(r, "system/controlDict")
        got = (entry(t, "skeletonLaw"), float(re.search(r"kappa\s+([^;]+);", t).group(1)), j.get("restart_probe_steps"), j.get("solver_library"), entry(t, "tearStretchMeasure"))
        check(got == (law, kappa, steps, lib, tear), f"{cid} card (law, kappa, steps, library, tearStretchMeasure) = {(law, kappa, steps, lib, tear)} (got {got})")
        check((j.get("restart_kind"), j.get("restart_source_child"), j.get("restart_source_index"), j.get("n_phase_corrector_count")) == ("s48_arm", "W86_M22", 1034, 1)
              and entry(t, "nPhaseCorrectors") == "1" and entry(ctl, "deltaT") == "4.8e-05" and entry(ctl, "adjustTimeStep") == "no" and "cellSetProbeFile" not in t,
              f"{cid}: restart of W86_M22 write 1034, ONE phase pass, fixed 48 us, no cell-set probe (design 10.1)")
        check(entry(t, "networkCriticalStretch") == entry(m22, "networkCriticalStretch") and entry(t, "G") != "0", f"{cid}: lc is the source's {entry(m22, 'networkCriticalStretch')}")
    g0 = {}
    for cid, (law, kappa, lc, tear, G0) in COLD.items():
        r = runs / cid
        t, j = dict_text(r, P), json.loads((r / "child.json").read_text())
        got = (entry(t, "skeletonLaw"), float(re.search(r"kappa\s+([^;]+);", t).group(1)), float(entry(t, "networkCriticalStretch")), entry(t, "tearStretchMeasure"), float(entry(t, "networkDamageOnsetStretch")))
        check(got == (law, kappa, lc, tear, 1.5), f"{cid} card (law, kappa, lc, tearStretchMeasure, lf) = {(law, kappa, lc, tear, 1.5)} (got {got})")
        check("restart_kind" not in j and (j["end_time_s"] == 0.0242 if cid == "S48_AR" else 0.0242 < j["end_time_s"] < 0.0243), f"{cid}: a cold start (no restart key) to the 24.2 ms write (end {j['end_time_s']})")
        g0[cid] = float(entry(t, "G")) / G0
    check(max(g0[c] for c in ("S48_G4S", "S48_G4C", "S48_G4P", "S48_AR")) / min(g0[c] for c in ("S48_G4S", "S48_G4C", "S48_G4P", "S48_AR")) - 1 < 1e-12,
          "G4S G4C G4P AR carry one G0 (3060 Pa: G / 3060 equal)")
    check(abs(g0["S5_2"] / g0["S48_G4S"] - 1) < 1e-12, f"S5_2's G is 6331 Pa on G4S's 3060 Pa scale (G / G0: S5_2 {g0['S5_2']!r}, G4S {g0['S48_G4S']!r})")
    k = {c: float(entry(dict_text(runs / c, P), "k0p")) for c in GATE4}
    check(len({k[c] for c in GATE4}) == 1, f"G4S G4C G4P AR carry one permeability k0p {k['S48_G4S']!r}")
    kp = json.loads((ROOT / "cases" / CASES[0] / "constant" / "mainCaseControls.json").read_text())
    kc = {c["child_id"]: c for c in kp["children"]}
    check(all(abs(kc[c]["k_phys_m2"] / K_PHYS - 1) < 1e-12 for c in GATE4), f"k_phys_m2 of G4S G4C G4P AR = sqrt(0.5 x 3.5) e-15 = {K_PHYS!r} (design 8.3)")
    dt = json.loads((runs / "S48_G4P" / "child.json").read_text())["delta_t_s"]
    check(dt == 5e-06 * (1 - 1e-9), f"G4P's first step is 5e-06 x (1 - 1e-9) = {5e-06 * (1 - 1e-9)!r} (got {dt!r}; the generator's ceiling forbids x (1 + 1e-9): create_cases.py S48_G4P_DT_FACTOR)")
    check(json.loads((runs / "S48_AR" / "child.json").read_text()).get("stop_after_step") == 1 or "stopAfterStep" in dict_text(runs / "S48_AR", "system/controlDict"), "AR stops after ONE step (rule 4.2)")
    check([c for c in ORDER[1] if c in LAUNCH1] == list(LAUNCH1), f"launch 1's matrix order is the design's interleave B1 AP B2 A0 B0P AT (got {ORDER[1]})")


def be_checks(case: Path) -> None:
    runs = case / "runs"
    for cid in ("S48_G4S", "S48_G4P"):
        ctl = (runs / cid / "system" / "controlDict").read_text()
        p = be_problems(ctl)
        check(not p, f"{cid}: be at 19.8 20.9 22.0 23.1 24.2 ms, in the movie's time directories (rule 4.10)" + ("" if not p else ": " + "; ".join(p)))
    for cid in ("S48_G4C", "S5_2"):      # AR stops after one step: its schedule is the card's and writes nothing
        ex = extra_be_frames((runs / cid / "system" / "controlDict").read_text())
        check(not ex, f"{cid}: no `be` frame beyond the full writes (design: G4C needs no extra frames; 4.10 reads G4S only)" + ("" if not ex else f": {sorted(float(t) * 1e3 for t in ex)} ms"))


def restart_checks(case: Path, tmp: Path) -> None:
    driver = load_driver(case)
    src = stub_source(case, tmp / "src")
    for cid in LAUNCH1:
        c = tmp / "restart" / cid
        shutil.copytree(case / "runs" / cid, c)
        try:
            rec = driver.restart(c, src, apply=False)
            check(rec["chosen_index"] == 1034 and rec["restart_kind"] == "s48_arm", f"restart_driver accepts {cid}: index {rec['chosen_index']}, declared {sorted(k for v in rec['declared_differences'].values() for k in v)}")
        except driver.RestartError as error:
            check(False, f"restart_driver refused {cid}: exit {error.code}: {str(error)[:300]}")


def negatives(tmp: Path) -> None:
    case = copy_cases(tmp / "neg")
    cp = case / "constant" / "mainCaseControls.json"
    base = json.loads(cp.read_text())

    def mutated(mutate, words):
        d = json.loads(json.dumps(base))
        mutate({c["child_id"]: c for c in d["children"]})
        cp.write_text(json.dumps(d, indent=1) + "\n")
        shutil.rmtree(case / "runs", ignore_errors=True)
        return gen(case, words)

    def refused(label, mutate, words, reason):
        rc, last = mutated(mutate, words)
        check(rc != 0 and reason in last, f"NEGATIVE {label}: refused (exit {rc}) for the stated reason {reason!r}: {last[-230:]}")

    def pop(c, k):
        c.pop(k)

    # the generator's own refusals of the key
    refused("G4S with an unknown tear word (both)", lambda k: k["S48_G4S"].__setitem__("tear_stretch_measure", "both"), ["S48_G4S"], "tear_stretch_measure total; got kappa 0.33, tear_stretch_measure 'both'")
    refused("AT with an unknown tear word (Total)", lambda k: k["S48_AT"].__setitem__("tear_stretch_measure", "Total"), ["S48_AT"], "must be one of isochoric, total")
    refused("`total` missing on AT", lambda k: pop(k["S48_AT"], "tear_stretch_measure"), ["S48_AT"], "carried by arm AT alone")
    refused("`total` missing on G4S", lambda k: pop(k["S48_G4S"], "tear_stretch_measure"), ["S48_G4S"], "tear_stretch_measure total; got kappa 0.33, tear_stretch_measure None")
    refused("`total` missing on G4P", lambda k: pop(k["S48_G4P"], "tear_stretch_measure"), ["S48_G4P"], "tear_stretch_measure total; got kappa 0.33, tear_stretch_measure None")
    refused("`total` present on A' (AP)", lambda k: k["S48_AP"].__setitem__("tear_stretch_measure", "total"), ["S48_AP"], "carried by arm AT alone")
    refused("`total` under today's law (B1, skeleton_law valanisLandelTrilinear)", lambda k: k["S48_B1"].__setitem__("tear_stretch_measure", "total"), ["S48_B1"], "tearStretchMeasure total requires skeletonLaw fibreNetwork")
    refused("`total` present on G4C (today's law control)", lambda k: k["S48_G4C"].__setitem__("tear_stretch_measure", "total"), ["S48_G4C"], "tear_stretch_measure")      # the series' gate comparison names the key in its diff list
    refused("`total` on a child of an older release's library (AT with solver_library s47)", lambda k: k["S48_AT"].__setitem__("solver_library", "s47"), ["S48_AT"], "solver_library")
    refused("G4P's first step not G4S's x (1 - 1e-9)", lambda k: k["S48_G4P"].__setitem__("delta_t_s", 5e-06), ["S48_G4P"], "must be S48_G4S's")

    # the schedule the generator ACCEPTS: this check refuses it (the verifier's N9b, N10b of report 12)
    def schedule(be):
        def f(k):
            for cid in ("S48_G4S", "S48_G4P"):      # the pair check holds G4P's card to G4S's
                k[cid]["write_schedule"] = {"movie": [[0.0, 0.0242, 0.0011]], "be": be}
        return f

    def generate_and_read(label, mutate, reason):
        rc, last = mutated(mutate, ["S48_G4S", "S48_G4P"])
        if rc != 0:
            check(False, f"NEGATIVE {label}: the generator refused it ({last[-160:]}); the schedule check was not reached")
            return
        for cid in ("S48_G4S", "S48_G4P"):
            p = be_problems((case / "runs" / cid / "system" / "controlDict").read_text())
            check(any(reason in x for x in p), f"NEGATIVE {label}, {cid}: the generator accepts, rule 4.10's check refuses for {reason!r}: {p}")

    two_frames = [[0.0, 0.0242, 0.0121]]      # rev. 1's schedule: 12.1 and 24.2 ms only
    no_231 = [[0.0, 0.0121, 0.0121], [0.0198, 0.022, 0.0011]]
    generate_and_read("the 2-frame be schedule (rev. 1: 12.1 and 24.2 ms)", schedule(two_frames), "be is not written at 19.8")
    generate_and_read("the be chain without the 23.1 ms window", schedule(no_231), "be is not written at 23.1")
    refused("a be window off the movie grid (start 19.9 ms, interval 1.1 ms): the generator's own refusal", schedule([[0.0, 0.0121, 0.0121], [0.0199, 0.0221, 0.0011], [0.0231, 0.0242, 0.0011]]), ["S48_G4S", "S48_G4P"], "is off its own grid")
    cp.write_text(json.dumps(base, indent=1) + "\n")
    # a movie that does not write thetaNetRef, and a movie interval that is not the marks' (text mutations of a generated controlDict)
    rc, last = mutated(lambda k: None, ["S48_G4S"])
    ctl = (case / "runs" / "S48_G4S" / "system" / "controlDict").read_text() if rc == 0 else ""
    check(rc == 0 and not be_problems(ctl), "the pristine G4S controlDict passes the be check (a negative that always fails proves nothing)")
    check(any("not a movie time" in x for x in be_problems(ctl.replace("startTime       0.0198;", "startTime       0.0199;"))), "NEGATIVE a be window start at 19.9 ms (the generator's grid rule bypassed: text edit) is refused as not a movie time")
    check(any("thetaNetRef" in x for x in be_problems(ctl.replace(" Gfield thetaNetRef);", " Gfield);"))), "NEGATIVE a movie set without thetaNetRef is refused (the reader needs theta and thetaNetRef at the marks)")
    check(any("not a time of the movie" in x or "not written" in x for x in be_problems(ctl.replace("writeInterval   0.0011;\n        startTime       0;", "writeInterval   0.0012;\n        startTime       0;", 1))),
          "NEGATIVE a movie interval of 1.2 ms (the marks are no longer its times) is refused")
    shutil.rmtree(case / "runs", ignore_errors=True)


def run_checks() -> None:
    with tempfile.TemporaryDirectory(prefix="s48arms_") as t:
        tmp = Path(t)
        case = generate(tmp, [["W86_M22"], list(LAUNCH1), ["S48_G4S"], ["S48_G4C"], ["S48_G4P"], ["S48_AR"], ["S5_2"]])
        if not (case / "runs" / "S48_G4S").is_dir() or not (case / "runs" / "S48_AT").is_dir():
            check(False, "generation left no S48_G4S or S48_AT directory: nothing below can be read")
            return
        card_checks(case)
        be_checks(case)
        restart_checks(case, tmp)
        negatives(tmp)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true", help="accepted for symmetry with the other checks: the negatives always run")
    ap.parse_args()
    run_checks()
    print(f"{len(FAILS)} failed" if FAILS else "S48 ARM CHILDREN: ALL PASS")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
