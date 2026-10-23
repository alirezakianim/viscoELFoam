#!/usr/bin/env python3
"""S26 Colab-only checks (design research/designs/2026-10-17-S26-remove-redundant-elastic-dt-bounds.md section 5 A.2 as
amended by rev. 2.1 D6, and A.3; solver-engineer 08 and 08b; CE ruling 2026-10-17 point 3). Reads returned runs; runs nothing.

  python3 -B scripts/s26_do_nothing_check.py vs0  S26_LOG S25_LOG   (i)  a case with Vs == 0 (G = 0, no clot motion)
  python3 -B scripts/s26_do_nothing_check.py b79  S26_LOG S25_LOG   (ii) S26_DN_B79 against B79_Y_GATE, the first 15 steps
  python3 -B scripts/s26_do_nothing_check.py inject CASE_DIR        A.3 live: S26_RT_5a_INJ (a persisted rate > 0 injected)
  python3 -B scripts/s26_do_nothing_check.py --self-test
exit 0 = every check holds, 1 = one fails, 2 = an input is unreadable.

INACTIVE: an S26 bound that does not bind prints OpenFOAM's `great` = 1/DBL_EPSILON = 2^52 = 4503599627370496 (doubleScalar.H
L62-63; .C s26DtElastic_/s26DtBe_/s26DtBeAcc_ = great), NOT 1e+300.
(i)  PRE-STATED (D6): with Vs == 0 the be bounds are inactive -- dtBe and dtBeAcc are great on every S26 step and elasticRateMax
     is 0 -- and the deltaT series (the printed tokens) is byte-equal to S25.1's.
(ii) the first 15 steps: deltaT_n = min(deltaT_1 1.2^(n-1), dtMax) to the printed precision (relative 1e-5), the binder `max`
     on every step whose deltaT equals dtMax and `growth` before it, elasticRateMax 0 on every step, `beAccuracy` and `be`
     never the binder, and the step-1 PHASE_CLOT_DT line equal to S25.1's on every key S25.1 prints EXCEPT binder, deltaT,
     dtGrowth and time. THE STEP-1 EXCEPTION (CE ruling 2026-10-17 point 2, accepted): foamRun's setDeltaT (OpenFOAM-13
     applications/solvers/foamRun/setDeltaT.C L30-48) starts from min(controlDict deltaT, maxDeltaT()), so S25.1's step 1 sits
     at dtWave (4.98996e-6 on B79) and S26's at 1.2 x 5e-6 = 6e-6: deltaT, dtGrowth = 1.2 deltaT and time (= deltaT at step 1,
     solver-engineer 08b) differ by construction. They are PRINTED, and time = deltaT is required at step 1.
S26.1 (design 2026-10-18-S26.1 section 5 "Do-nothing" and amendment R7; solver-engineer 09): on a log of the S26.1 build (its
     PHASE_CLOT_DT carries dtTransient), b79 and vs0 also require, on every step, F1-F3 INACTIVE: dtTransient, dtTransport and
     dtBeAcc = great, transientRate = transportRate = sigmaW = 0 (B79 is clot-free, theta = 0, so every content weight is 0), and
     the binder never `transient` or `transport` (b79's max/growth rule already says so). A BATCH 84 (S26) log is read as before.
inject: the restart from the sibling's step N0 with s26ElasticRate = F/deltaT_N0 written into the copied state (restart_driver.py,
     restart.json `s26_injected`). (1) the replaced value was 0 and the written one is F/deltaT_N0 to 17 digits; (2) the log's
     PHASE_CLOT_S25_RESTART line restored that rate; (3) step N0+1: elasticRateMax = the rate, dtElastic = 1/rate, binder elastic,
     deltaT = deltaT_N0/F (relative 1e-12); (4) steps N0+2..S: elasticRateMax 0 and binder not elastic (the block re-priced the
     rate; r_max <= 4); (5) steps N0+1..S all logged, exit 0 and End; (6) the step-S write's uniform/phaseClotState holds
     s26ElasticRate 0.
"""
from __future__ import annotations

import json
import re
import sys
import tempfile
from pathlib import Path

GREAT = 2.0 ** 52          # OpenFOAM great (the S26 bounds' inactive value)
RAMP = 1.2
REL = 1e-5
REL_EXACT = 1e-15          # a 17-digit print of one double, read back
REL_DT = 1e-12             # adjustDeltaT forms deltaT_N0/F as (maxDeltaT/deltaT) deltaT


def dt_lines(text: str) -> list:
    return [dict(re.findall(r"(\w+)=(\S+)", m)) for m in re.findall(r"^PHASE_CLOT_DT (.*)$", text, re.M)]


def _close(a: float, b: float, rel: float) -> bool:
    return abs(a - b) <= rel * max(abs(a), abs(b))


def check_s261_inactive(s26: list) -> list:
    """S26.1: with theta = 0 the transient, transport and weighted beAccuracy bounds are inactive on every step."""
    bad = []
    for r in s26:
        if "dtTransient" not in r:
            continue
        for key in ("dtTransient", "dtTransport", "dtBeAcc"):
            v = float(r.get(key, "nan"))
            if not v >= GREAT:
                bad.append(f"step {r.get('step')}: {key} {r.get(key)} is active (theta = 0: pre-stated inactive)")
        for key in ("transientRate", "transportRate", "sigmaW"):
            if float(r.get(key, "nan")) != 0.0:
                bad.append(f"step {r.get('step')}: {key} {r.get(key)} != 0 (theta = 0)")
        if r.get("binder") in ("transient", "transport"):
            bad.append(f"step {r.get('step')}: binder {r.get('binder')} on a clot-free case")
    return bad


def check_vs0(s26: list, s25: list) -> list:
    bad = []
    if not s26 or not s25:
        return ["no PHASE_CLOT_DT line in one of the logs"]
    a = [r.get("deltaT") for r in s26]
    b = [r.get("deltaT") for r in s25]
    if a[:len(b)] != b[:len(a)] or len(a) != len(b):
        k = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        bad.append(f"deltaT series differs from step {k + 1} ({a[k] if k < len(a) else None} vs {b[k] if k < len(b) else None})")
    for r in s26:
        for key in ("dtBe", "dtBeAcc"):
            v = float(r.get(key, "nan"))
            if not v >= GREAT:
                bad.append(f"step {r.get('step')}: {key} {r.get(key)} is active (pre-stated inactive with Vs == 0)")
        if float(r.get("elasticRateMax", "nan")) != 0.0:
            bad.append(f"step {r.get('step')}: elasticRateMax {r.get('elasticRateMax')} != 0")
    return bad


def check_b79(s26: list, s25: list, n: int = 15) -> list:
    bad = []
    if len(s26) < n or not s25:
        return [f"need {n} S26 PHASE_CLOT_DT lines and one S25.1 line; got {len(s26)} and {len(s25)}"]
    d1 = float(s26[0]["deltaT"])
    for k, r in enumerate(s26[:n]):
        dmax = float(r["dtMax"])
        want = min(d1 * RAMP ** k, dmax)
        got = float(r["deltaT"])
        if abs(got - want) > REL * want:
            bad.append(f"step {r.get('step')}: deltaT {got} != min(deltaT_1 1.2^{k}, dtMax) = {want:.6g}")
        at_max = abs(got - dmax) <= REL * dmax
        if r.get("binder") != ("max" if at_max else "growth"):
            bad.append(f"step {r.get('step')}: binder {r.get('binder')}, expected {'max' if at_max else 'growth'}")
        if float(r.get("elasticRateMax", "nan")) != 0.0:
            bad.append(f"step {r.get('step')}: elasticRateMax {r.get('elasticRateMax')} != 0")
    a, b = s26[0], s25[0]
    excluded = ("binder", "deltaT", "dtGrowth", "time")
    for key, v in b.items():
        if key in excluded:
            continue
        if a.get(key) != v:
            bad.append(f"step 1: {key} = {a.get(key)} (S26) vs {v} (S25.1)")
    if a.get("time") != a.get("deltaT"):
        bad.append(f"step 1: time {a.get('time')} != deltaT {a.get('deltaT')} (the run starts at t = 0)")
    print("   step 1, excluded keys (S26 vs S25.1): " + ", ".join(f"{k} {a.get(k)} vs {b.get(k)}" for k in excluded))
    acc = [float(r["dtBeAcc"]) for r in s26[:n] if "dtBeAcc" in r and float(r["dtBeAcc"]) < GREAT]
    print(f"   reported: dtBeAcc active on {len(acc)} of {n} steps" + (f", min {min(acc):.6g}" if acc else ""))
    return bad


def _uniform(path: Path, key: str):
    m = re.search(rf'(?m)^\s*{key}\s+"?([^;"\s]+)"?\s*;', re.sub(r"//[^\n]*", "", path.read_text()))
    return None if m is None else m.group(1)


def check_inject(case: Path) -> list:
    bad = []
    spec = json.loads((case / "child.json").read_text())
    rec = json.loads((case / "restart.json").read_text())
    n0, stop, factor = spec["restart_index"], spec["stop_after_step"], spec.get("s26_inject_rate_factor")
    if spec.get("s26_colab_check") != "restart_inject" or factor is None:
        return [f"{case.name}: child.json is not an S26 injection child (s26_colab_check {spec.get('s26_colab_check')!r})"]
    inj = rec.get("s26_injected")
    if not isinstance(inj, dict):
        return ["restart.json holds no s26_injected record: the rate was not injected"]
    rate = float(inj["rate"])
    if rec.get("chosen_index") != n0:
        bad.append(f"restart.json chosen_index {rec.get('chosen_index')} != restart_index {n0}")
    if float(inj["factor"]) != float(factor) or rate != float(factor) / float(inj["deltaT_N0"]) or float(inj["rate_written"]) != rate:
        bad.append(f"(1) restart.json s26_injected {inj} is not factor {factor} / deltaT_N0 written at 17 digits")
    if float(inj["was"]) != 0.0:
        bad.append(f"(1) the replaced s26ElasticRate was {inj['was']}, not 0 (the sibling's live rate; r_max <= 4 predicted)")
    text = (case / "log.phaseClotAxisymmetricFluid").read_text(errors="replace")
    rs = re.findall(r"^PHASE_CLOT_S25_RESTART (.*)$", text, re.M)
    rd = dict(re.findall(r"(\w+)=(\S+)", rs[0])) if len(rs) == 1 else {}
    if rd.get("state") != "restored" or "s26ElasticRate" not in rd or not _close(float(rd["s26ElasticRate"]), rate, REL_EXACT):
        bad.append(f"(2) PHASE_CLOT_S25_RESTART {rs!r} did not restore s26ElasticRate {rate!r}")
    rows = {int(r["step"]): r for r in dt_lines(text) if "step" in r}
    missing = [k for k in range(n0 + 1, stop + 1) if k not in rows]
    if missing:
        bad.append(f"(5) PHASE_CLOT_DT missing for steps {missing}")
    code = (case / "run-exit-code.txt").read_text().strip() if (case / "run-exit-code.txt").is_file() else None
    if code != "0" or not re.search(r"^End\s*$", text, re.M):
        bad.append(f"(5) exit code {code!r} / End line {'present' if re.search(r'^End', text, re.M) else 'absent'}")
    dt0 = float(inj["deltaT_N0"])
    r1 = rows.get(n0 + 1)
    if r1 is not None:
        if not _close(float(r1.get("elasticRateMax", "nan")), rate, REL_EXACT):
            bad.append(f"(3) step {n0 + 1}: elasticRateMax {r1.get('elasticRateMax')} != the injected rate {rate!r}")
        if not _close(float(r1.get("dtElastic", "nan")), 1.0 / rate, REL_EXACT):
            bad.append(f"(3) step {n0 + 1}: dtElastic {r1.get('dtElastic')} != 1/rate {1.0 / rate!r}")
        if r1.get("binder") != "elastic":
            bad.append(f"(3) step {n0 + 1}: binder {r1.get('binder')}, not elastic")
        # S26.1 F4: the elastic bound enters the minimum as dt_b/strictBoundMargin (PHASE_CLOT_S261_CONFIG; 1 on an S26 log)
        mcfg = re.search(r"^PHASE_CLOT_S261_CONFIG .*?strictBoundMargin=(\S+)", text, re.M)
        margin = float(mcfg.group(1)) if mcfg else 1.0
        want = dt0 / float(factor) / margin
        if not _close(float(r1.get("deltaT", "nan")), want, REL_DT):
            bad.append(f"(3) step {n0 + 1}: deltaT {r1.get('deltaT')} != deltaT_N0/(F margin) {want!r} (the restored rate is not applied)")
    for k in range(n0 + 2, stop + 1):
        r = rows.get(k)
        if r is None:
            continue
        if float(r.get("elasticRateMax", "nan")) != 0.0 or r.get("binder") == "elastic":
            bad.append(f"(4) step {k}: elasticRateMax {r.get('elasticRateMax')} binder {r.get('binder')} (predicted 0, not elastic)")
    last = None
    for d in case.iterdir():
        try:
            float(d.name)
        except ValueError:
            continue
        ut = d / "uniform" / "time"
        if ut.is_file() and _uniform(ut, "index") == str(stop):
            last = d
    if last is None or not (last / "uniform" / "phaseClotState").is_file():
        bad.append(f"(6) no step-{stop} write with uniform/phaseClotState")
    else:
        v = _uniform(last / "uniform" / "phaseClotState", "s26ElasticRate")
        if v is None or float(v) != 0.0:
            bad.append(f"(6) the step-{stop} write holds s26ElasticRate {v!r}, not 0")
    print(f"   injected rate {rate!r} (factor {factor}, deltaT_N0 {dt0!r}); step {n0 + 1}: "
          + (f"deltaT {r1.get('deltaT')} binder {r1.get('binder')} dtElastic {r1.get('dtElastic')}" if r1 else "absent"))
    return bad


def self_test() -> int:
    ok = True

    def expect(what, cond):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + what)
        ok &= bool(cond)

    G = "4503599627370496"

    def s25line(k, dt, t, binder="wave"):
        return (f"PHASE_CLOT_DT step={k} time={t!r} deltaT={dt!r} dtFluidCo={G} dtWave=4.9899643031227396e-06 dtKV=3.0349497782243597e-05 "
                f"dtKVTangent=3.0349497782243593e-05 dtCarrier={G} dtNetDiff={G} netDiffForm=block dtMax=5.0000000000000002e-05 "
                f"dtGrowth={1.2 * dt!r} binder={binder} threads=1 netDiffCell=-1 netDiffIAS=0 netDiffR3As=0 netDiffW=0 netDiffA=0")

    def s26line(k, dt, t, binder, rate="0", be=G, acc=G, elastic=G):
        return (f"PHASE_CLOT_DT step={k} time={t!r} deltaT={dt!r} dtFluidCo={G} dtWave=4.9899643031227396e-06 dtKV=3.0349497782243597e-05 "
                f"dtKVTangent=3.0349497782243593e-05 dtCarrier={G} dtNetDiff={G} netDiffForm=block dtMax=5.0000000000000002e-05 "
                f"dtGrowth={1.2 * dt!r} binder={binder} threads=1 netDiffCell=-1 netDiffIAS=0 netDiffR3As=0 netDiffW=0 netDiffA=0 "
                f"dtElastic={elastic} elasticRateMax={rate} elasticCell=-1 elasticR=0 elasticA=0 elasticMu=0 dtBe={be} beRateMax=0 "
                f"beRateCell=-1 dtBeAcc={acc} beAccCell=-1 beAccTwoSigma=0 beAccPhiSG=0 beAccRTau=0")
    s25 = dt_lines(s25line(1, 4.9899643031227396e-06, 4.9899643031227396e-06) + "\n")
    good, t = [], 0.0
    for k in range(15):
        d = min(6e-06 * 1.2 ** k, 5.0000000000000002e-05)
        t += d
        good.append(s26line(k + 1, d, t, "max" if abs(d - 5e-05) < 1e-12 else "growth"))
    # S26.1: the same ramp printed by the S26.1 build (its extra keys), F1-F3 inactive; each planted activity fails
    s261x = (" dtBeAccMax=" + G + " sigmaW=0 traceShareW=none bodyFactorW=none beAccShare0=none beAccShare1=none beAccShare2=none"
             " dtTransport=" + G + " transportRate=0 transportShare0=none transportShare1=none transportShare2=none dtTransient=" + G +
             " transientRate=0 transientNum=0 transientD=0 transientVsNorm=0 transientVsOldNorm=0 transientUNorm=0 transientDt=6e-06")
    good261, t1 = [], 0.0
    for k in range(15):
        d = min(6e-06 * 1.2 ** k, 5.0000000000000002e-05)
        t1 += d
        good261.append(s26line(k + 1, d, t1, "max" if abs(d - 5e-05) < 1e-12 else "growth") + s261x)
    l261 = dt_lines("\n".join(good261))
    expect("S26.1 B79: the ramp with F1-F3 inactive passes", not check_b79(l261, s25) and not check_s261_inactive(l261))
    for label, a, b in (("transientRate > 0", "transientRate=0", "transientRate=3.5"),
                        ("dtTransport active", "dtTransport=" + G, "dtTransport=1e-05"),
                        ("sigmaW > 0", "sigmaW=0", "sigmaW=10")):
        badl = list(good261)
        badl[5] = badl[5].replace(a, b, 1)
        expect(f"S26.1 B79: {label} on step 6 fails", any("step 6" in x for x in check_s261_inactive(dt_lines("\n".join(badl)))))
    badl = list(good261)
    badl[3] = badl[3].replace("binder=growth", "binder=transient")
    expect("S26.1 B79: binder transient fails", check_s261_inactive(dt_lines("\n".join(badl))) and check_b79(dt_lines("\n".join(badl)), s25))
    expect("S26 (BATCH 84) lines carry no dtTransient: the S26.1 check is silent", not check_s261_inactive(dt_lines("\n".join(good))))
    expect("B79: the ramp to dtMax with binder growth then max passes (time, deltaT, dtGrowth differ at step 1)",
           check_b79(dt_lines("\n".join(good)), s25) == [])
    expect("B79: the step where the ramp reaches dtMax is 13", [i + 1 for i, l in enumerate(good) if "binder=max" in l][0] == 13)
    bad = list(good)
    bad[5] = bad[5].replace("elasticRateMax=0", "elasticRateMax=12")
    expect("B79: a non-zero elastic rate fails", any("elasticRateMax" in x for x in check_b79(dt_lines("\n".join(bad)), s25)))
    bad = list(good)
    bad[13] = bad[13].replace("binder=max", "binder=beAccuracy")
    expect("B79: beAccuracy as the binder fails", any("binder beAccuracy" in x for x in check_b79(dt_lines("\n".join(bad)), s25)))
    bad = list(good)
    bad[0] = bad[0].replace("dtWave=4.9899643031227396e-06", "dtWave=4.9899643031227390e-06")
    expect("B79: a step-1 logged key that differs from S25.1 fails", any("dtWave" in x for x in check_b79(dt_lines("\n".join(bad)), s25)))
    bad = list(good)
    bad[0] = s26line(1, 6e-06, 7e-06, "growth")
    expect("B79: a step-1 time that is not deltaT fails", any("time 7e-06 != deltaT" in x for x in check_b79(dt_lines("\n".join(bad)), s25)))
    bad = list(good)
    bad[8] = s26line(9, 2e-05, 1e-4, "growth")
    expect("B79: a deltaT off the ramp fails", any("deltaT" in x for x in check_b79(dt_lines("\n".join(bad)), s25)))
    # solver-engineer 10 (verification 09: REL 1e-5 -> 1e-1 passed every check above). The ramp tolerance REL is 1e-5;
    # a step-8 deltaT 2e-5 relative off the ramp fails, 2e-6 off passes (the line is between them, not at 10%).
    d8 = min(6e-06 * 1.2 ** 7, 5.0000000000000002e-05)
    for f, fails in ((1 + 2e-5, True), (1 - 2e-5, True), (1 + 2e-6, False)):
        bad = list(good)
        bad[7] = bad[7].replace(f"deltaT={d8!r}", f"deltaT={d8 * f!r}", 1)
        got = [x for x in check_b79(dt_lines("\n".join(bad)), s25) if x.startswith("step 8: deltaT")]
        expect(f"B79: a step-8 deltaT x {f!r} " + ("fails (REL 1e-5)" if fails else "passes (within REL 1e-5)"),
               bad[7] != good[7] and bool(got) == fails)
    v25 = dt_lines("\n".join(s25line(k, 5e-06, 5e-06 * k, "max") for k in range(1, 6)))
    v26 = dt_lines("\n".join(s26line(k, 5e-06, 5e-06 * k, "max") for k in range(1, 6)))
    expect("Vs == 0: equal deltaT tokens and inactive (great) be bounds pass", check_vs0(v26, v25) == [])
    v26b = dt_lines("\n".join(s26line(k, 5e-06, 5e-06 * k, "max", acc="1e-05") for k in range(1, 6)))
    expect("Vs == 0: an active dtBeAcc fails (pre-stated inactive)", any("dtBeAcc" in x for x in check_vs0(v26b, v25)))
    v26d = dt_lines("\n".join(s26line(k, 5e-06, 5e-06 * k, "max", acc="1e+14") for k in range(1, 6)))
    expect("Vs == 0: a dtBeAcc just below great (1e14) fails", any("dtBeAcc" in x for x in check_vs0(v26d, v25)))
    v26c = dt_lines("\n".join(s26line(k, 5e-06 if k != 3 else 4e-06, 5e-06 * k, "max") for k in range(1, 6)))
    expect("Vs == 0: a deltaT token that differs fails", any("deltaT series differs from step 3" in x for x in check_vs0(v26c, v25)))
    # solver-engineer 10 (verification 09: the vs0 elasticRateMax test was removable): a non-zero rate on one step fails
    v26e = dt_lines("\n".join(s26line(k, 5e-06, 5e-06 * k, "max", rate=("1e-03" if k == 3 else "0")) for k in range(1, 6)))
    expect("Vs == 0: elasticRateMax 1e-3 on step 3 fails (pre-stated 0)",
           [x for x in check_vs0(v26e, v25) if "elasticRateMax" in x] == ["step 3: elasticRateMax 1e-03 != 0"])

    def inj_case(root: Path, **plant) -> Path:
        n0, stop, f, dt0 = 42, 47, 2.0, 8.4632115533960961e-07
        rate = plant.get("rate", f / dt0)
        c = root / "S26_RT_5a_INJ"
        c.mkdir()
        (c / "child.json").write_text(json.dumps({"child_id": c.name, "restart_index": n0, "stop_after_step": stop,
                                                  "restart_from_child": "S26_RT_5a_A", "write_every_step": True,
                                                  "s26_colab_check": "restart_inject", "s26_inject_rate_factor": f}))
        (c / "restart.json").write_text(json.dumps({"chosen_index": n0, "s26_injected": {
            "factor": f, "deltaT_N0": dt0, "rate": rate, "rate_written": f"{rate:.17g}", "was": plant.get("was", 0.0)}}))
        lines = [f"PHASE_CLOT_S25_RESTART state=restored explicitDiffusionRate=1 s26ElasticRate={plant.get('restored', rate)!r} "
                 "s23ContentV0=1 s17SecondDiffSteps=0"]
        d, tt = dt0 / f, 1e-4
        for k in range(n0 + 1, stop + 1):
            if k == plant.get("drop"):
                continue
            first = k == n0 + 1
            if first and plant.get("not_applied"):
                d = dt0
            tt += d
            sticky = plant.get("sticky") and k == n0 + 2
            lines.append(s26line(k, d, tt, "elastic" if first or sticky else "beAccuracy", rate=(repr(rate) if first or sticky else "0"),
                                 acc="1e-06", elastic=(repr(1.0 / rate) if first or sticky else G)))
            d = min(1.2 * d, 1e-6)
        lines.append("End")
        (c / "log.phaseClotAxisymmetricFluid").write_text("\n".join(lines) + "\n")
        (c / "run-exit-code.txt").write_text(plant.get("code", "0") + "\n")
        w = c / "0.000104"
        (w / "uniform").mkdir(parents=True)
        (w / "uniform" / "time").write_text(f"value 0.000104;\nindex {stop};\ndeltaT 1e-06;\n")
        (w / "uniform" / "phaseClotState").write_text(f"explicitDiffusionRate 1;\ns26ElasticRate  {plant.get('stop_rate', '0')};\n")
        return c

    def run_inj(**plant):
        with tempfile.TemporaryDirectory() as td:
            return check_inject(inj_case(Path(td), **plant))
    expect("inject: the pre-registered restart passes", run_inj() == [])
    expect("inject: a restored rate that is not the injected one fails (2)", any(x.startswith("(2)") for x in run_inj(restored=1.0)))
    expect("inject: a first restarted step at deltaT_N0 fails (3: not applied)", any("not applied" in x for x in run_inj(not_applied=True)))
    expect("inject: an elastic binder at N0+2 fails (4: sticky)", any(x.startswith("(4)") for x in run_inj(sticky=True)))
    expect("inject: a replaced value that is not 0 fails (1)", any("replaced" in x for x in run_inj(was=3.0)))
    expect("inject: a missing step fails (5)", any("missing for steps [45]" in x for x in run_inj(drop=45)))
    expect("inject: a non-zero exit fails (5)", any(x.startswith("(5) exit code") for x in run_inj(code="1")))
    expect("inject: a non-zero rate in the stop write fails (6)", any(x.startswith("(6)") for x in run_inj(stop_rate="5")))
    print("S26 DO-NOTHING SELF-TEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


def main() -> int:
    if sys.argv[1:] == ["--self-test"]:
        return self_test()
    if len(sys.argv) == 3 and sys.argv[1] == "inject":
        try:
            bad = check_inject(Path(sys.argv[2]))
        except (OSError, ValueError, KeyError) as e:
            print(f"s26_do_nothing_check: {e!r}")
            return 2
        for x in bad:
            print("FAIL " + x)
        print("S26 RESTART INJECT: " + ("PASS" if not bad else f"FAIL ({len(bad)})"))
        return 1 if bad else 0
    if len(sys.argv) != 4 or sys.argv[1] not in ("vs0", "b79"):
        print(__doc__)
        return 2
    try:
        a = dt_lines(Path(sys.argv[2]).read_text(errors="replace"))
        b = dt_lines(Path(sys.argv[3]).read_text(errors="replace"))
    except OSError as e:
        print(f"s26_do_nothing_check: {e}")
        return 2
    bad = (check_vs0(a, b) if sys.argv[1] == "vs0" else check_b79(a, b)) + check_s261_inactive(a)
    if any("dtTransient" in r for r in a):
        print("   S26.1 log: F1-F3 inactive checked on every step")
    for x in bad:
        print("FAIL " + x)
    print(f"S26 DO-NOTHING {sys.argv[1]}: " + ("PASS" if not bad else f"FAIL ({len(bad)})"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
