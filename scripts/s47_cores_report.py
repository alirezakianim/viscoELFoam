#!/usr/bin/env python3
"""RETIRED 2026-12-06 (BATCH 108 returned and retired): left on disk for the record, NOT run by the build (its arm ids are retired controls children; check_active_set clause (c) scans only what the build runs). A revive of S47_AB0..3 brings it back: re-add its build call and dry_run call then.

S47 cores report (BATCH 108): reads the four arms of a returned run against the pre-registration (design research/designs/2026-12-05-S47-step-cost-savings-and-benchmark.md section 5).

Arms (each a restart of W86_M22's write at 24.2 ms, fixed 48 us step): AB0 1 thread, 6 steps, writes the matrix at solves 2 and 6; AB1 1 thread, 31 steps; AB2 the physical cores, 31; AB3 1 thread, 31 (the in-session floor).

Rows (a status each):
  T1        FAIL when AB2's logged thread count (PHASE_CLOT_S19_CONFIG and every PHASE_CLOT_S19 solverThreads=) is not environment.json s22.physical_cores.
  LS1       the dump indices come from AB0's PHASE_CLOT_LINEAR_SYSTEM lines (which solve is dumped depends on timing). FAIL unless there are exactly 2 lines, none with status=FAILED, each
            directory present (<run>/linear_system/S47_AB0/<dir>) with record.json naming the same index, n and nnz, its `files` sizes (the log's bytes= leaves record.json out; solver
            report 17) equal to the sizes n, nnz and nFull give AND to the files on disk AND summing to bytes=, and a recomputed ||A x - b||_2 / ||b||_2 within 0.5 to 2 times the logged
            linRes and at most 1e-11.
  USELESS   (not a pass, not a fail) when AB2 logs solverThreads = 1; or AB1 and AB3 differ by more than 15 % on the step; or an arm of AB1-AB3 has fewer than 20 steps without a symbolic
            analysis (tSymbolic = 0). Per part: the part's reading is USELESS when its cores effect is under 3 times its floor.
  PART      per part, the median over the steps without a symbolic analysis: step (COST step), factorisation (S19 tNumeric), solve (S19 tSolve), assembly (COST blockAssemble), field
            preparation (COST block - tNumeric - tSymbolic - tSolve - blockAssemble; design section 1's split of block), phaseField (COST). floor = |m1 - m3| / m1; cores effect =
            |m2 - (m1 + m3)/2| / ((m1 + m3)/2); speed-up = ((m1 + m3)/2) / m2, printed against the prediction (step 1.5-1.8, factorisation 3.5-5, field preparation and phaseField unchanged).
  CALIB     --standalone-numeric S (the benchmark's 1-thread factorisation, seconds) against the median of AB1's and AB3's tNumeric (pooled, steps without a symbolic analysis): LOST
            (the standalone program is not the solver) if |S - median| / median > 2 x |m1 - m3| / m1 of the factorisation, else HELD; NOT MEASURED without S.

Usage:  s47_cores_report.py RUN_DIR [--standalone-numeric S]     RUN_DIR = a returned run folder (case-after-run-*/runs/S47_AB<k>/, environment.json, linear_system/S47_AB0/)
        s47_cores_report.py --self-test
Exit 0 = T1 and LS1 PASS and the run is not USELESS, 1 = a FAIL, 2 = USELESS or NOT READ (and no FAIL). Standard library only; not in the launch path.
"""
from __future__ import annotations

import argparse
import array
import json
import math
import re
import statistics
import sys
import tempfile
from pathlib import Path

ARMS = ("AB0", "AB1", "AB2", "AB3")
LOG = "log.phaseClotAxisymmetricFluid"
N_DUMPS = 2
LS_BAND, LS_MAX = (0.5, 2.0), 1e-11
STEP_FLOOR, MIN_STEPS, EFFECT_X, CALIB_X = 0.15, 20, 3.0, 2.0
PREDICTED = {"step": (1.5, 1.8), "factorisation": (3.5, 5.0), "fieldPreparation": (1.0, 1.0), "phaseField": (1.0, 1.0)}
PARTS = ("step", "factorisation", "solve", "assembly", "fieldPreparation", "phaseField")
KV = re.compile(rb"(\w+)=(\S+)")
LS_LINE = re.compile(rb"^PHASE_CLOT_LINEAR_SYSTEM time=(\S+) index=(\d+) dir=(\S+) n=(\d+) nnz=(\d+) linRes=(\S+) bytes=(\d+) tWrite=(\S+)(.*)$", re.M)
FILES = {"A_rowptr.int32": ("i", lambda r: r["n"] + 1), "A_col.int32": ("i", lambda r: r["nnz"]), "A_val.float64": ("d", lambda r: r["nnz"]), "b.float64": ("d", lambda r: r["n"]),
         "x.float64": ("d", lambda r: r["n"]), "x0.float64": ("d", lambda r: r["n"]), "layout_row.int32": ("i", lambda r: r["nFull"]), "layout_col.int32": ("i", lambda r: r["nFull"])}
SIZE = {"i": 4, "d": 8}


def kv(line: bytes) -> dict:
    out = {}
    for k, v in KV.findall(line):
        try:
            out[k.decode()] = float(v)
        except ValueError:
            out[k.decode()] = v.decode(errors="replace")
    return out


def parse(data: bytes) -> tuple:
    """-> (the S19_CONFIG key-values, one dict per step: the S19 and COST key-values of that `Time = ` block)."""
    config, steps, cur = {}, [], None
    for line in data.split(b"\n"):
        if line.startswith(b"Time = "):
            cur = {}
            steps.append(cur)
        elif line.startswith(b"PHASE_CLOT_S19_CONFIG ") and not config:
            config = kv(line)
        elif cur is not None and line.startswith((b"PHASE_CLOT_S19 ", b"PHASE_CLOT_COST ")):
            cur.setdefault("s19" if line.startswith(b"PHASE_CLOT_S19 ") else "cost", kv(line))
    return config, steps


def num(d: dict, key: str) -> float:
    v = d.get(key)
    return v if isinstance(v, float) else float("nan")


def parts_of(step: dict) -> dict:
    s, c = step.get("s19", {}), step.get("cost", {})
    tn, ts, tl, ba = num(s, "tNumeric"), num(s, "tSymbolic"), num(s, "tSolve"), num(c, "blockAssemble")
    return {"step": num(c, "step"), "factorisation": tn, "solve": tl, "assembly": ba, "fieldPreparation": num(c, "block") - tn - ts - tl - ba, "phaseField": num(c, "phaseField")}


def plain(steps: list) -> list:
    """The steps without a symbolic analysis (tSymbolic = 0)."""
    return [s for s in steps if num(s.get("s19", {}), "tSymbolic") == 0]


def medians(steps: list) -> dict:
    out = {}
    for p in PARTS:
        v = [x for x in (parts_of(s)[p] for s in plain(steps)) if x == x]
        out[p] = statistics.median(v) if v else float("nan")
    return out


def read_floats(path: Path, code: str, little: bool) -> array.array:
    a = array.array(code)
    a.frombytes(path.read_bytes())
    if little != (sys.byteorder == "little"):
        a.byteswap()
    return a


def residual(d: Path, rec: dict) -> float:
    """||A x - b||_2 / ||b||_2 in the kernel's own order (blockCoupledKernel.H residualNorms: CSR, row by row)."""
    little = rec.get("endianness") == "little"
    p, col, val = (read_floats(d / f, FILES[f][0], little) for f in ("A_rowptr.int32", "A_col.int32", "A_val.float64"))
    b, x = read_floats(d / "b.float64", "d", little), read_floats(d / "x.float64", "d", little)
    r2 = b2 = 0.0
    for k in range(rec["n"]):
        s = -b[k]
        for j in range(p[k], p[k + 1]):
            s += val[j] * x[col[j]]
        r2 += s * s
        b2 += b[k] * b[k]
    return math.sqrt(r2) / math.sqrt(b2) if b2 > 0 else math.sqrt(r2)


def ls1(log0: bytes, dumps: Path) -> tuple:
    lines = LS_LINE.findall(log0)
    if len(lines) != N_DUMPS:
        return "FAIL", f"{len(lines)} PHASE_CLOT_LINEAR_SYSTEM lines in AB0's log, exactly {N_DUMPS} wanted"
    bad, said = [], []
    for t, idx, dname, n, nnz, lin, nbytes, _tw, tail in lines:
        dname, idx, logged = dname.decode(), int(idx), float(lin)
        if b"status=FAILED" in tail:
            bad.append(f"{dname}: the solver logged status=FAILED")
            continue
        d = dumps / dname
        if not (d / "record.json").is_file():
            bad.append(f"{dname}: no {d}/record.json")
            continue
        rec = json.loads((d / "record.json").read_text())
        if (rec.get("timeIndex"), rec.get("n"), rec.get("nnz")) != (idx, int(n), int(nnz)):
            bad.append(f"{dname}: record.json timeIndex/n/nnz {rec.get('timeIndex')}/{rec.get('n')}/{rec.get('nnz')} against the log's {idx}/{int(n)}/{int(nnz)}")
            continue
        files = rec.get("files") or {}
        if set(files) != set(FILES):
            bad.append(f"{dname}: record.json files {sorted(files)} are not the 8 of the writer")
            continue
        wrong = [f"{f} record {files[f]} want {SIZE[c] * want(rec)}" for f, (c, want) in FILES.items() if files[f] != SIZE[c] * want(rec)]
        wrong += [f"{f} on disk {(d / f).stat().st_size if (d / f).is_file() else 'absent'} record {files[f]}" for f in FILES if not ((d / f).is_file() and (d / f).stat().st_size == files[f])]
        if sum(files.values()) != int(nbytes):
            wrong.append(f"record.json files sum to {sum(files.values())}, the log's bytes= is {int(nbytes)}")
        if wrong:
            bad.append(f"{dname}: " + "; ".join(wrong))
            continue
        r = residual(d, rec)
        if not (LS_BAND[0] * logged <= r <= LS_BAND[1] * logged and r <= LS_MAX):
            bad.append(f"{dname}: recomputed residual {r:.4e} against the logged linRes {logged:.6g} (band {LS_BAND[0]} to {LS_BAND[1]} times, at most {LS_MAX:g})")
            continue
        said.append(f"index {idx} ({dname}, n {rec['n']}, nnz {rec['nnz']}, residual {r:.3e} / logged {logged:.6g})")
    if bad:
        return "FAIL", "; ".join(bad)
    return "PASS", f"{N_DUMPS} dumps, every file at its size: " + "; ".join(said)


def read_rows(logs: dict, env: dict, dumps: Path, standalone: float | None) -> list:
    """-> [(row, status, text)]. `logs` arm -> bytes; `env` the run's environment.json ({} when none); `dumps` the folder that holds AB0's linearSystem_<i> directories."""
    rows = []
    add = lambda g, s, t: rows.append((g, s, t))
    missing = [a for a in ARMS if not logs.get(a)]
    if missing:
        return [(g, "NOT READ", f"no log for {', '.join(missing)}") for g in ("T1", "LS1", "USELESS", "CALIB")]
    P = {a: parse(logs[a]) for a in ARMS}
    phys = (env.get("s22") or {}).get("physical_cores")
    cfg2, st2 = P["AB2"]
    t2 = [num(cfg2, "solverThreads")] + [num(s.get("s19", {}), "solverThreads") for s in st2]
    if not isinstance(phys, int):
        add("T1", "NOT READ", f"environment.json s22.physical_cores is {phys!r}")
    else:
        off = sorted({v for v in t2 if v != phys}, key=str)
        add("T1", "FAIL" if off else "PASS", f"AB2 logs solverThreads {off} where the runtime has {phys} physical cores" if off else f"AB2 logs solverThreads = {phys} = the physical cores in the S19_CONFIG line and {len(st2)} S19 lines")
    add(*("LS1",) + ls1(logs["AB0"], dumps))
    m = {a: medians(P[a][1]) for a in ("AB1", "AB2", "AB3")}
    why = []
    if 1.0 in t2:
        why.append("AB2 logs solverThreads = 1")
    floor_step = abs(m["AB1"]["step"] - m["AB3"]["step"]) / m["AB1"]["step"]
    if not floor_step <= STEP_FLOOR:
        why.append(f"AB1 and AB3 differ by {floor_step:.3f} on the step (> {STEP_FLOOR})")
    for a in ("AB1", "AB2", "AB3"):
        k = len(plain(P[a][1]))
        if k < MIN_STEPS:
            why.append(f"{a} has {k} steps without a symbolic analysis (< {MIN_STEPS})")
    add("USELESS", "USELESS" if why else "PASS", "; ".join(why) if why else f"AB2 on {t2[0]:.0f} threads; AB1 - AB3 {floor_step:.3f} on the step; at least {MIN_STEPS} plain steps in each arm")
    for p in PARTS:
        m1, m2, m3 = m["AB1"][p], m["AB2"][p], m["AB3"][p]
        ref = (m1 + m3) / 2
        floor, effect = abs(m1 - m3) / m1, abs(m2 - ref) / ref
        pr = PREDICTED.get(p)
        add("PART " + p, "USELESS" if not effect >= EFFECT_X * floor else "REPORTED",
            f"AB1 {m1:.4g} s, AB2 {m2:.4g} s, AB3 {m3:.4g} s; speed-up {ref / m2:.3f}" + (f" (predicted {pr[0]:g} to {pr[1]:g})" if pr else "") + f"; cores effect {effect:.3f} against {EFFECT_X:g} x floor {floor:.3f}")
    if standalone is None:
        add("CALIB", "NOT MEASURED", "no --standalone-numeric")
    else:
        pooled = [parts_of(s)["factorisation"] for a in ("AB1", "AB3") for s in plain(P[a][1])]
        med = statistics.median(pooled)
        band = CALIB_X * abs(m["AB1"]["factorisation"] - m["AB3"]["factorisation"]) / m["AB1"]["factorisation"]
        dev = abs(standalone - med) / med
        add("CALIB", "LOST" if dev > band else "HELD", f"standalone {standalone:.4g} s against the in-solver median tNumeric {med:.4g} s of AB1 and AB3: {dev:.3f} (band {band:.3f} = {CALIB_X:g} x |AB1 - AB3| / AB1)")
    return rows


def verdict(rows: list) -> int:
    st = [s for g, s, _t in rows if not g.startswith("PART ")]
    return 1 if "FAIL" in st else 2 if ("USELESS" in st or "NOT READ" in st) else 0


def run_dir_inputs(run: Path):
    logs = {}
    for arm in ARMS:
        hits = sorted(run.glob(f"case-after-run-*/runs/S47_{arm}/{LOG}"))
        if hits:
            logs[arm] = hits[0].read_bytes()
    env_f = run / "environment.json"
    return logs, (json.loads(env_f.read_text()) if env_f.is_file() else {}), run / "linear_system" / "S47_AB0"


# ---------------------------------------------------------------------------------------- self-test
def synth(n: int = 31, threads: int = 1, tnum: float = 8.1, step0: int = 1034, symbolic_at=(1,), dumps=(), step_scale: float = 1.0, ph: float = 1.55) -> bytes:
    """A log in the shape of the real one (S46_B, run 20261205-094134), n steps; `dumps` = [(step, the LINEAR_SYSTEM line's tail after time=)]."""
    L = [b"PHASE_CLOT_S19_CONFIG blockLinearSolver=pardiso solverThreads=%d solverThreadsSource=MKL_NUM_THREADS" % threads]
    for s in range(1, n + 1):
        t = 0.0242 + 4.8e-5 * s
        tsym = 6.4 if s in symbolic_at else 0.0
        tn = tnum * (1 + 0.01 * (s % 3))
        L.append(b"Time = %.6gs" % t)
        L.append(b"PHASE_CLOT_S19 time=%.17g step=%d tSolve=1.63 tNumeric=%.9g tSymbolic=%.9g symbolicCount=1 solverThreads=%d rssGB=2.6" % (t, step0 + s, tn, tsym, threads))
        block = tn + tsym + 1.63 + 1.92 + 2.9
        L.append(b"PHASE_CLOT_COST time=%.6g step=%.9g phaseField=%.4f block=%.9g blockAssemble=1.92" % (t, (block + 4.0) * step_scale, ph * (1 + 0.01 * (s % 4)), block))
        for ds, tail in dumps:
            if ds == s:
                L.append(b"PHASE_CLOT_LINEAR_SYSTEM time=%.6g " % t + tail)
    return b"\n".join(L) + b"\n"


def write_dump(root: Path, index: int, x_shift: float = 0.0, cut: str = "", record_edit=None) -> bytes:
    """A 4-unknown system in the writer's format (.C 16690-16815); b = A x0 with a 1e-13 relative offset, x = x0 (+ x_shift). -> the LINEAR_SYSTEM line's tail."""
    d = root / f"linearSystem_{index}"
    d.mkdir(parents=True)
    rowptr, col = [0, 2, 5, 8, 10], [0, 1, 0, 1, 2, 1, 2, 3, 2, 3]
    val = [4.0, -1.0, -1.0, 4.0, -1.0, -1.0, 4.0, -1.0, -1.0, 4.0]
    x0 = [1.0, 2.0, 3.0, 4.0]
    b = [sum(val[j] * x0[col[j]] for j in range(rowptr[k], rowptr[k + 1])) * (1 + 1e-13 * (k + 1)) for k in range(4)]
    x = [v + x_shift for v in x0]
    data = {"A_rowptr.int32": array.array("i", rowptr), "A_col.int32": array.array("i", col), "A_val.float64": array.array("d", val), "b.float64": array.array("d", b),
            "x.float64": array.array("d", x), "x0.float64": array.array("d", x0), "layout_row.int32": array.array("i", list(range(4)) + [-1]), "layout_col.int32": array.array("i", list(range(4)) + [3])}
    for f, a in data.items():
        (d / f).write_bytes(a.tobytes())
    rec = {"n": 4, "nnz": 10, "nFull": 5, "endianness": sys.byteorder, "files": {f: len(a.tobytes()) for f, a in data.items()}, "timeIndex": index}
    if record_edit:
        record_edit(rec)
    (d / "record.json").write_text(json.dumps(rec, indent=1))
    r = residual(d, dict(rec, n=4))
    if cut:
        (d / cut).write_bytes((d / cut).read_bytes()[:-8])
    return b"index=%d dir=linearSystem_%d n=4 nnz=10 linRes=%.6g bytes=%d tWrite=0.4" % (index, index, r, sum(rec["files"].values()))


ENV = {"s22": {"physical_cores": 4}}


def self_test() -> int:
    fails = []

    def expect(label, rows, row, want):
        got = next((s for g, s, _t in rows if g == row), "absent")
        ok = got == want
        print(("ok    " if ok else "FAIL  ") + f"{label}: {row} {got}" + ("" if ok else f" (wanted {want}): " + next((t for g, _s, t in rows if g == row), "")[:240]))
        if not ok:
            fails.append(label)

    def case(tmp: Path, ab0_tail=None, logs=None, dump_kw=({}, {}), standalone=None, env=ENV, src_ns=None):
        """Two dumps at indices 1036 and 1040 (solves 2 and 6), AB0's log naming them; `ab0_tail(lines)` may rewrite the list of LINEAR_SYSTEM tails."""
        root = Path(tempfile.mkdtemp(dir=tmp))
        tails = [write_dump(root, 1036, **dump_kw[0]), write_dump(root, 1040, **dump_kw[1])]
        tails = ab0_tail(tails) if ab0_tail else tails
        base = {"AB0": synth(6, dumps=list(zip((2, 6) if len(tails) <= 2 else (2, 4, 6), tails))), "AB1": synth(), "AB2": synth(threads=4, tnum=2.0), "AB3": synth(tnum=8.2, ph=1.57)}
        base.update(logs or {})
        return (src_ns or globals())["read_rows"](base, env, root, standalone)

    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        rows = case(tmp, standalone=8.15)
        for r, w in (("T1", "PASS"), ("LS1", "PASS"), ("USELESS", "PASS"), ("PART step", "REPORTED"), ("PART factorisation", "REPORTED"), ("PART phaseField", "USELESS"), ("CALIB", "HELD")):
            expect("positive control (phaseField unchanged reads USELESS, as predicted)", rows, r, w)
        if verdict(rows) != 0:
            fails.append("positive verdict")
        # T1 / USELESS
        expect("NEGATIVE T1: AB2 on 2 threads, 4 physical cores", case(tmp, logs={"AB2": synth(threads=2, tnum=4.0)}), "T1", "FAIL")
        expect("NEGATIVE USELESS: AB2 logs solverThreads = 1 (a 1-core runtime)", case(tmp, logs={"AB2": synth(threads=1, tnum=2.0)}, env={"s22": {"physical_cores": 1}}), "USELESS", "USELESS")
        expect("T1 NOT READ without physical_cores", case(tmp, env={}), "T1", "NOT READ")
        expect("NEGATIVE USELESS: AB3's step 1.2 times AB1's", case(tmp, logs={"AB3": synth(tnum=8.2, step_scale=1.2)}), "USELESS", "USELESS")
        expect("NEGATIVE USELESS: AB1 has 19 steps without a symbolic analysis", case(tmp, logs={"AB1": synth(symbolic_at=tuple(range(1, 13)))}), "USELESS", "USELESS")
        expect("NEGATIVE PART: factorisation of AB2 equal to AB1's (no cores effect)", case(tmp, logs={"AB2": synth(threads=4, tnum=8.1)}), "PART factorisation", "USELESS")
        # LS1
        expect("NEGATIVE LS1: one dump line", case(tmp, ab0_tail=lambda tl: tl[:1]), "LS1", "FAIL")
        expect("NEGATIVE LS1: three dump lines", case(tmp, ab0_tail=lambda tl: tl + [tl[1]]), "LS1", "FAIL")
        expect("NEGATIVE LS1: status=FAILED on a line", case(tmp, ab0_tail=lambda tl: [tl[0], tl[1] + b" status=FAILED"]), "LS1", "FAIL")
        expect("NEGATIVE LS1: the directory a line names is absent", case(tmp, ab0_tail=lambda tl: [tl[0], tl[1].replace(b"dir=linearSystem_1040", b"dir=linearSystem_1041")]), "LS1", "FAIL")
        expect("NEGATIVE LS1: A_val.float64 cut by 8 bytes on disk", case(tmp, dump_kw=({}, {"cut": "A_val.float64"})), "LS1", "FAIL")
        expect("NEGATIVE LS1: record.json sizes for nFull 6 (not the writer's)", case(tmp, dump_kw=({"record_edit": lambda r: r.update(nFull=6)}, {})), "LS1", "FAIL")
        expect("NEGATIVE LS1: bytes= counts record.json too", case(tmp, ab0_tail=lambda tl: [tl[0], re.sub(rb"bytes=(\d+)", lambda m: b"bytes=%d" % (int(m.group(1)) + 300), tl[1])]), "LS1", "FAIL")
        expect("NEGATIVE LS1: the index in record.json is another solve's", case(tmp, dump_kw=({"record_edit": lambda r: r.update(timeIndex=1037)}, {})), "LS1", "FAIL")
        expect("NEGATIVE LS1: logged linRes 3 times the recomputed one", case(tmp, ab0_tail=lambda tl: [tl[0], re.sub(rb"linRes=(\S+)", lambda m: b"linRes=%.6g" % (3 * float(m.group(1))), tl[1])]), "LS1", "FAIL")
        expect("NEGATIVE LS1: x off by 1e-9 (residual above 1e-11, logged as it is)", case(tmp, dump_kw=({}, {"x_shift": 1e-9})), "LS1", "FAIL")
        # CALIB
        expect("NEGATIVE CALIB: standalone 9.5 s against an in-solver 8.2 s (band 0.025)", case(tmp, standalone=9.5), "CALIB", "LOST")
        expect("CALIB without a standalone time", case(tmp), "CALIB", "NOT MEASURED")
        # source mutants: a threshold weakened must flip a negative above
        src = Path(__file__).read_text()
        mutants = [("\nSTEP_FLOOR, MIN_STEPS, EFFECT_X, CALIB_X = 0.15, 20, 3.0, 2.0", "\nSTEP_FLOOR, MIN_STEPS, EFFECT_X, CALIB_X = 9.0, 0, 0.0, 99.0",
                    [("USELESS", {"logs": {"AB3": synth(tnum=8.2, step_scale=1.2)}}, "PASS"), ("CALIB", {"standalone": 9.5}, "HELD"), ("PART factorisation", {"logs": {"AB2": synth(threads=4, tnum=8.1)}}, "REPORTED")]),
                   ("\nLS_BAND, LS_MAX = (0.5, 2.0), 1e-11", "\nLS_BAND, LS_MAX = (0.0, 1e99), 1.0", [("LS1", {"dump_kw": ({}, {"x_shift": 1e-9})}, "PASS")]),
                   ("\nN_DUMPS = 2", "\nN_DUMPS = 1", [("LS1", {"ab0_tail": lambda tl: tl[:1]}, "PASS")]),
                   ("        if sum(files.values()) != int(nbytes):\n", "        if False:\n", [("LS1", {"ab0_tail": lambda tl: [tl[0], re.sub(rb"bytes=(\d+)", lambda m: b"bytes=%d" % (int(m.group(1)) + 300), tl[1])]}, "PASS")])]
        for old, new, checks in mutants:
            assert src.count(old) == 1, old
            ns = {"__name__": "mutant", "__file__": __file__}
            exec(compile(src.replace(old, new), "<mutant>", "exec"), ns)
            for row, kw, want in checks:
                got = next(s for g, s, _t in case(tmp, src_ns=ns, **kw) if g == row)
                ok = got == want
                print(("ok    " if ok else "FAIL  ") + f"SOURCE MUTANT ({old.strip()[:50]!r}): the {row} negative now reads {got}: " + ("killed" if ok else "SURVIVED"))
                if not ok:
                    fails.append("mutant " + old[:30])
    print(f"{len(fails)} failed" if fails else "S47 CORES REPORT SELF-TEST PASSED")
    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run", nargs="?", help="a returned run folder")
    ap.add_argument("--standalone-numeric", type=float, default=None, help="the benchmark's standalone 1-thread factorisation time, seconds")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.run:
        print("a run folder or --self-test is required", file=sys.stderr)
        return 2
    logs, env, dumps = run_dir_inputs(Path(a.run))
    rows = read_rows(logs, env, dumps, a.standalone_numeric)
    for g, s, t in rows:
        print(f"{g:24} {s:12} {t}")
    code = verdict(rows)
    print({0: "S47 CORES REPORT: READ", 1: "S47 CORES REPORT: FAIL", 2: "S47 CORES REPORT: USELESS OR NOT READ"}[code])
    return code


if __name__ == "__main__":
    sys.exit(main())
