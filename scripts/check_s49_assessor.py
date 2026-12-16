#!/usr/bin/env python3
"""S49 F-C assessor guard (design 2026-12-15-S49-planar-pending-fibre.md sections 5, 9; docket 20261214-1228-q-oi157-stability
report 19): assess_case.s49_report, the reader of the solver's PHASE_CLOT_S49 records, through s26_report. Each gate is shown to
pass, to fail on the design's own failing number (stock W86_TK44_E G-glob 1.0232), and to stay unscored where it cannot judge.
  python3 -B scripts/check_s49_assessor.py        exit 0 pass, 1 fail. S49_ASSESS=<file>: a mutated copy, for negatives."""
import importlib.util, os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIVE = Path(os.environ.get("S49_ASSESS") or ROOT / "cases/AM2020_planar_mural_detachment/scripts/assess_case.py")
sys.path.insert(0, str(LIVE.parent))
spec = importlib.util.spec_from_file_location("assess_s49", LIVE)
A = importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)
fails = []


def check(ok, what):
    print(("PASS  " if ok else "FAIL  ") + what)
    if not ok:
        fails.append(what)


def rec(step, ev="1.9059000000000001", n=10, lf="1.9058999999999999", glob="none", before="none", after="none", tilt="none"):
    return (f"PHASE_CLOT_S49 step={step} time={step * 1e-6:g} eventStretchMax={ev} carrierCells={n} maxLfCarrier={lf if n else 'none'} "
            f"contentCells={n} maxLfContent={lf if n else 'none'} momentPerTaut={'2.5779999999999998' if n else 'none'} "
            f"tiltCells={tilt} tiltMaxBefore={before} tiltMaxAfter={after} gGlob={glob}\n")


def gates(text):
    r = A.s26_report(text, {})
    return r["gates"].get("S49-GLOB"), r["gates"].get("S49-LF"), r.get("s49")


COLD = rec(1, ev="none", n=0)
TILT = dict(before="6.9469000000000001e+56", after="6.9468722124000003e+56", tilt="107541")
g, lf, s = gates("no record here\n")
check((g, lf, s) == (None, None, None), "a log without PHASE_CLOT_S49: both gates None, no s49 block")
g, lf, s = gates(COLD + rec(2) + rec(3))
check((g, lf) == (None, "PASS"), f"planar cold start, lf below the event bound: S49-GLOB None (not exercised), S49-LF PASS; got {g}, {lf}")
for what, text in (("no event either", COLD + rec(2, ev="none", n=0) + rec(3, ev="none", n=0)), ("events seen", COLD + rec(2, n=0) + rec(3, n=0))):
    g, lf, s = gates(text)      # verification 20 D2: an empty population is not a PASS
    check(lf is None and s["carrier_steps"] == 0 and "population is empty" in (s["lf_reason"] or ""),
          f"cold start, 0 carrier cells in every record ({what}): S49-LF None with its reason, not PASS; got {lf}, {s['lf_reason']!r}")
g, lf, s = gates(COLD + rec(2, lf="1.9059000019060001"))
check(lf == "FAIL" and s["lf_above_bound_count"] == 1, f"lf = (1 + 1e-9 + 1e-12) x bound: S49-LF FAIL; got {lf}")
g, lf, s = gates(COLD + rec(2, lf="1.9059000019050001"))
check(lf == "PASS", f"lf just inside (1 + 1e-9) x bound: S49-LF PASS; got {lf}")
g, lf, s = gates(COLD + rec(2, ev="none"))
check(lf == "FAIL", f"carrier cells while eventStretchMax=none on a cold start: S49-LF FAIL; got {lf}")
g, lf, s = gates(rec(1) + rec(2, lf="801.39999999999998"))
check(lf is None and "first record" in s["lf_reason"], f"carrier cells at the first record: S49-LF None with its reason; got {lf}")
g, lf, s = gates("PHASE_CLOT_S25_RESTART state=restored explicitDiffusionRate=0\n" + COLD + rec(2, lf="801.39999999999998"))
check(lf is None and "restart" in s["lf_reason"], f"a restart: S49-LF None with its reason; got {lf}")
g, lf, s = gates(COLD + rec(2, glob="0.99999600000000002", **TILT))
check(g == "PASS" and s["g_glob_steps"] == 1, f"G-glob 0.999996 (the (a') replay): S49-GLOB PASS; got {g}")
g, lf, s = gates(COLD + rec(2, glob="1.0232000000000001", **TILT))
check(g == "FAIL", f"G-glob 1.0232 (stock W86_TK44_E, design section 6): S49-GLOB FAIL; got {g}")
g, lf, s = gates(COLD + rec(2, glob="1.0000000020000002", **TILT))
check(g == "FAIL", f"G-glob 1 + 2e-9: S49-GLOB FAIL; got {g}")
g, lf, s = gates(COLD + rec(2, glob="1.0000000005000001", **TILT))
check(g == "PASS", f"G-glob 1 + 5e-10: S49-GLOB PASS; got {g}")
g, lf, s = gates(COLD + rec(2, glob="unbounded", before="0", after="1.4999999999999999e-19", tilt="5"))
check(g == "FAIL" and s["g_glob_unbounded_steps"] == ["2"], f"gGlob=unbounded (a tilt from none): S49-GLOB FAIL; got {g}")
g, lf, s = gates(rec(1, ev="none", n=0) + rec(2, ev="1.9059", lf="1.9058", glob="1.0232", before="6.9e+56", after="7.1e+56", tilt="9"))
check((g, lf) == (None, None) and not s["resolved"], f"a 6-digit log: both gates None (1e-9 is below its resolution); got {g}, {lf}")
text = COLD + rec(2) + ("PHASE_CLOT_S49_MESH internalFaces=278694 sfzNonZeroFaces=140015 maxSfzOverSf=1.6000000000000001e-13\n"
                        "PHASE_CLOT_S49_DISCARDED step=2 time=2e-06 discardedComponents=4 gradVsXZ=2.2999999999999998e-13 gradVsYZ=0 gradVsZX=0 gradVsZY=0\n")
g, lf, s = gates(text)
check(s["mesh"]["maxSfzOverSf"] == "1.6000000000000001e-13" and s["discarded_last"]["gradVsXZ"] == "2.2999999999999998e-13"
      and s["event_stretch_max"] == 1.9059000000000001 and s["moment_per_taut_max"] == 2.5779999999999998,
      "the mesh row, the last discarded row and the maxima are reported")
print(f"check_s49_assessor: {'FAIL (' + str(len(fails)) + ')' if fails else 'PASS'}")
sys.exit(1 if fails else 0)
