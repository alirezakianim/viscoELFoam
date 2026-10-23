#!/usr/bin/env python3
"""S28 kernel tests K-Dt and their planted negatives (design research/designs/
2026-10-21-S28-torn-bound.md rev. 2 + amendment 2.1, section 6 "Offline", R1,
R2, R5, R7; docket research/investigations/20261021-0504-20261020-b86-l23-
session2/, numerics 12, re-check 13 changes 1-2).

Runs, against the LIVE dtBoundKernel.H in user-applications/
phaseClotAxisymmetricFluid/:
  scripts/s28_dt_kernel_test.cpp   K-Dt-1..4, R7, R5 (and with FE traps on);
then plants every negative -- a mutated COPY of dtBoundKernel.H -- and requires
each to FAIL (exit 1 with a FAIL line; the FE negative dies by signal).

The SHARED-sf wiring (K-Dt-4's solver half) is checked on the solver text:
  W1  correctTornFaces takes T and sX from tornNetworkCells(torn, sX) and
      applies sf = min(sX[o], sX[n]) (internal) and sX[o] (boundary): the
      lines the bound shares (pinned text, sha dbf3bae03360);
  W2  in solveBlockCoupledStep the bound passes the torn set and sX that ONE
      tornNetworkCells(...) call returns, unmodified, to
      dtBoundKernel::tornFaceAggregates; the kernel's face sf is Foam::min's
      form (s1 < s2) ? s1 : s2 on that sX;
  W3  the rate is the S27 rate times facS28 as the LAST factor, and facS28 is
      tornBoundFactor on those aggregates with the appliedNetworkSlope call's
      own wPi, dpda, a, phi0, iS;
  W4  the R7 refusal (tornBoundRefusesWeight) precedes the factor;
  W5  the R5 member s28APrev_ and the 2.3 member s28TornPrev_ are not in storeRestartState/restoreRestartState;
  W6  (amendment 2.3) the churn: ONE tornChurn call fed the bound's own T (the aggregates' torn), the kept
      s28TornPrev_, this step's per-cell rate (a local scalarField whose only write is `[celli] = <the rate x fac>`
      inside the rate loop) and runTime.deltaTValue(); its prevDefined is tornPrevDefined(s28TornPrevIndex_,
      runTime.timeIndex(), s28TornPrev_.size(), mesh.nCells()); the fill, the check and the call all precede the
      two stores (compute before the store).
Each W check has a planted solver-text negative (a mutated copy of the .C),
including "sf re-derived with a (1 - d*) form" and "correctTornFaces' sf line
edited (min -> max)".

Optional: --cxx runs scripts/cxx_query.py callers tornNetworkCells and
requires a solveBlockCoupledStep site at the bound's call line.

Exit 0: every expectation met. 1: one is not. 2: setup (no compiler).
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KDIR = ROOT / "user-applications/phaseClotAxisymmetricFluid"
SOLVER = KDIR / "phaseClotAxisymmetricFluid.C"
TEST = ROOT / "scripts/s28_dt_kernel_test.cpp"
MARK = "S28 DT KERNEL TEST PASSED"


def trap_flags() -> list[str]:
    ver = subprocess.run(["c++", "--version"], capture_output=True, text=True).stdout
    return ["-ffp-exception-behavior=maytrap"] if "clang" in ver else []


def mutate(text: str, edits: list[tuple[str, str]], what: str) -> str:
    for anchor, repl in edits:
        n = text.count(anchor)
        if n != 1:
            raise SystemExit(f"anchor in {what} occurs {n} times, not 1: {anchor!r}")
        text = text.replace(anchor, repl, 1)
    return text


def build_run(sub: Path, edits: list[tuple[str, str]], flags: list[str], defines: list[str]) -> tuple[int | None, str]:
    sub.mkdir()
    (sub / "dtBoundKernel.H").write_text(mutate((KDIR / "dtBoundKernel.H").read_text(), edits, "dtBoundKernel.H"))
    exe = sub / "t"
    cmd = (["c++", "-std=c++14"] + flags + ["-ffp-contract=off"] + [f"-D{d}" for d in defines]
           + ["-I", str(sub), str(TEST), "-o", str(exe)])
    b = subprocess.run(cmd, capture_output=True, text=True)
    if b.returncode != 0:
        return None, b.stdout + b.stderr
    r = subprocess.run([str(exe)], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


# ---- solver-text helpers -------------------------------------------------------------------------------------------
def ns(s: str) -> str:
    s = re.sub(r"//[^\n]*", "", s)
    return re.sub(r"\s+", "", s)


def function_body(code: str, name: str) -> str:
    m = re.search(r"Foam::solvers::phaseClotAxisymmetricFluid::" + name + r"\s*\(", code)
    if not m:
        raise AssertionError(f"{name} not found")
    i = code.index("{", code.index(")", m.end()))
    depth = 0
    for j in range(i, len(code)):
        depth += {"{": 1, "}": -1}.get(code[j], 0)
        if depth == 0:
            return code[i:j + 1]
    raise AssertionError(f"{name}: unbalanced braces")


def call_args(body_ns: str, fn: str) -> list[list[str]]:
    out = []
    for m in re.finditer(re.escape(fn) + r"\(", body_ns):
        depth, j, cur, args = 1, m.end(), "", []
        while depth:
            ch = body_ns[j]
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
                if depth == 0:
                    break
            if ch == "," and depth == 1:
                args.append(cur)
                cur = ""
            else:
                cur += ch
            j += 1
        args.append(cur)
        out.append(args)
    return out


CTF_LINES = ["constlabelnT=tornNetworkCells(torn,sX);", "constscalarsf=min(sX[o],sX[n]);",
             "-sf*(gPn[facei]-dc[facei]*(PtI[n]-PtI[o]))*magS[facei]/rho;",
             "-sX[o]*(gp[facei]-dcp[facei]*(Ptp[facei]-PtI[o]))"]
KERNEL_SF = "const double sfF = sX[fo] < sX[fn] ? sX[fo] : sX[fn];"


def wiring(code: str, kernel: str) -> list[str]:
    f = []
    ctf = ns(function_body(code, "correctTornFaces"))
    for ln in CTF_LINES:
        if ln not in ctf:
            f.append(f"W1: correctTornFaces no longer holds '{ln}'")
    if ctf.count("sX") != 5:
        f.append(f"W1: correctTornFaces mentions sX {ctf.count('sX')} times (expected 5: decl, call, min x2, boundary)")
    if KERNEL_SF not in kernel:
        f.append("W2: the kernel's face sf is not Foam::min's form on the sX passed")
    b = ns(function_body(code, "solveBlockCoupledStep"))
    agg = call_args(b, "dtBoundKernel::tornFaceAggregates")
    if len(agg) != 1 or len(agg[0]) != 9:
        return f + [f"W2: {len(agg)} tornFaceAggregates calls (expected 1 with 9 arguments)"]
    tornV, sXV = agg[0][4], agg[0][5]
    tnc = [a for a in call_args(b, "tornNetworkCells") if len(a) >= 2 and a[0] == tornV and a[1] == sXV]
    if len(tnc) != 1 or len(tnc[0]) != 2:
        f.append(f"W2: the aggregates' torn/sX ({tornV}, {sXV}) are not the two outputs of one tornNetworkCells call")
    if not re.search(r"scalarField" + re.escape(sXV) + r";", b) or not re.search(r"boolList" + re.escape(tornV) + r";", b):
        f.append("W2: the torn/sX locals are not plain declarations")
    w = re.findall(r"\b" + re.escape(sXV) + r"(?:\[[^\]]*\])?(?:=(?!=)|\+=|-=|\*=|/=)", b)
    w += re.findall(r"\b" + re.escape(tornV) + r"(?:\[[^\]]*\])?(?:=(?!=)|\|=|&=)", b)
    w += re.findall(r"\b(?:" + re.escape(sXV) + "|" + re.escape(tornV) + r")\.(?:setSize|resize|clear|transfer|ref)\(", b)
    if w:
        f.append(f"W2: the bound's torn/sX are written outside tornNetworkCells: {w}")
    ip = b.find("dtBoundKernel::tornFaceAggregates(")
    it = b.find(f"tornNetworkCells({tornV},{sXV}")
    if not (0 <= it < ip):
        f.append("W2: tornNetworkCells is not called before the aggregates")
    # W3
    slope = call_args(b, "dtBoundKernel::appliedNetworkSlope")
    fac = call_args(b, "dtBoundKernel::tornBoundFactor")
    if len(slope) != 1 or len(fac) != 1:
        return f + [f"W3: {len(slope)} appliedNetworkSlope / {len(fac)} tornBoundFactor calls (expected 1 / 1)"]
    want = [agg[0][6] + "[celli]", agg[0][7] + "[celli]", agg[0][8] + "[celli]"] + slope[0]
    if fac[0] != want:
        f.append(f"W3: tornBoundFactor args {fac[0]} != {want}")
    m = re.search(r"constscalar(\w+)=dtBoundKernel::tornBoundFactor\(", b)
    if not m or f"constscalarrateS25=phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25*{m.group(1)};" not in b:
        f.append("W3: rateS25 is not the S27 rate times the factor as the last factor")
    # W4
    ir = b.find("dtBoundKernel::tornBoundRefusesWeight(networkPressureWeight_)")
    i_fac = b.find("dtBoundKernel::tornBoundFactor(")
    if not (0 <= ir < i_fac) or "FatalErrorInFunction" not in b[ir:ir + 400]:
        f.append("W4: the R7 refusal does not precede the factor with a FatalError")
    # W5
    for fn in ("storeRestartState", "restoreRestartState"):
        for mem in ("s28APrev", "s28TornPrev"):
            if mem in ns(function_body(code, fn)):
                f.append(f"W5: {mem}* appears in {fn} (it must never be persisted)")
    # W6 (amendment 2.3): the churn's inputs are this step's, and the compute precedes the store
    ch = call_args(b, "dtBoundKernel::tornChurn")
    if len(ch) != 1 or len(ch[0]) != 9:
        return f + [f"W6: {len(ch)} tornChurn calls (expected 1 with 9 arguments)"]
    n_, ok_, was_, is_, rt_, dt_ = ch[0][:6]
    if (n_, was_, is_, dt_) != ("mesh.nCells()", "s28TornPrev_", tornV, "runTime.deltaTValue()"):
        f.append(f"W6: tornChurn (nCells, wasT, isT, deltaT) = {(n_, was_, is_, dt_)}, not (mesh.nCells(), s28TornPrev_, "
                 f"{tornV}, runTime.deltaTValue())")
    okdecl = f"constbool{ok_}=dtBoundKernel::tornPrevDefined(s28TornPrevIndex_,runTime.timeIndex(),s28TornPrev_.size(),mesh.nCells());"
    if okdecl not in b:
        f.append(f"W6: prevDefined {ok_} is not tornPrevDefined(s28TornPrevIndex_, runTime.timeIndex(), s28TornPrev_.size(), mesh.nCells())")
    fill = f"{rt_}[celli]=rateS25;"
    decl = f"scalarField{rt_}(mesh.nCells(),0.0);"
    if not (re.fullmatch(r"\w+", rt_) and b.count(decl) == 1 and b.count(fill) == 1 and b.count(rt_) == 3):
        f.append(f"W6: the churn rate {rt_} is not a local declared 0 and filled ONLY by `{fill}` (this step's rate x fac; "
                 f"{b.count(rt_)} mentions, decl {b.count(decl)}, fill {b.count(fill)})")
    i_fill, i_ok, i_call = b.find(fill), b.find(okdecl), b.find("dtBoundKernel::tornChurn(")
    i_st1, i_st2 = b.find(f"s28TornPrev_={tornV};"), b.find("s28TornPrevIndex_=runTime.timeIndex();")
    if not (0 <= i_fill < i_call and 0 <= i_ok < i_call < i_st1 and i_call < i_st2):
        f.append(f"W6: the churn is not computed before the store (fill {i_fill}, check {i_ok}, call {i_call}, stores {i_st1}, {i_st2})")
    return f


SF_LINE = "        const scalar sf = min(sX[o], sX[n]);"
TNC_BOUND = "        const label nTornS28 = tornNetworkCells(tornS28, sXS28);"
RATE = "                phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25*facS28;"
SOLVER_NEGS = {
    "sf re-derived with a (1 - d*) form at the bound": [
        (TNC_BOUND, "        scalarField sXOwnS28, dStarS28;\n"
                    "        const label nTornS28 = tornNetworkCells(tornS28, sXOwnS28, &dStarS28);\n"
                    "        sXS28 = 1.0 - dStarS28;")],
    "sf scaled after the shared call": [(TNC_BOUND, TNC_BOUND + "\n        sXS28 *= 0.5;")],
    "correctTornFaces' sf line edited (min -> max)": [(SF_LINE, "        const scalar sf = max(sX[o], sX[n]);")],
    "sf omitted at the rate (S27 form)": [(RATE, "                phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25;")],
    "R7 refusal removed": [("         && dtBoundKernel::tornBoundRefusesWeight(networkPressureWeight_)\n",
                            "         && false\n")],
    # amendment 2.3
    "2.3 the churn store before the compute (T(n-1) := T(n) first: exits read 0 forever)": [
        ("        s28TornPrev_ = tornS28;\n", ""),
        ("        const bool tornPrevOkS28 = dtBoundKernel::tornPrevDefined\n",
         "        s28TornPrev_ = tornS28;\n        const bool tornPrevOkS28 = dtBoundKernel::tornPrevDefined\n")],
    "2.3 the churn ratio on the previous step's fac (a kept factor in place of this step's)": [
        ("            rateNowS28[celli] = rateS25;\n",
         "            rateNowS28[celli] =\n                phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25*s28FacPrev_[celli];\n")],
    "2.3 the kept torn set persisted (restart)": [
        ("    d.set(\"explicitDiffusionRate\", explicitDiffusionRate_);\n",
         "    d.set(\"explicitDiffusionRate\", explicitDiffusionRate_);\n    d.set(\"s28TornPrev\", s28TornPrev_);\n")],
}

# ---- the kernel's planted negatives (design section 6 + R1) ---------------------------------------------------------
K_FACE = "        const bool faceTorn = torn[fo] || torn[fn];"
K_MAX = "            if (!anyTorn[c] || sfF > maxTornSf[c])"
K_PHI = "    const double phiTorn = maxTornSf*rSC;"
K_RET = "    return anyUntorn ? (phiTorn > 1.0 ? phiTorn : 1.0) : phiTorn;"
K_SC = "    const double sC = appliedNetworkSlope(wPi, dpda, a, phi0, 0.0);"
K_GUARD = "    const double rSC = sC/(hasSA ? sA : 1.0);"
K_NOT = "    if (!anyTorn)\n    {\n        return 1.0;\n    }"
K_IN = "        if (!in[i])\n        {\n            continue;\n        }"
K_ABS = "        const double dA = std::fabs(now[i] - prev[i]);"
K_CNT = "    exits = nOut;\n    entries = nIn;"
K_EXR = "        if (leaves && rateNow[c] > exitRateMax)"
K_UND = "        exits = Label(-1);\n        entries = Label(-1);\n        exitMaxDtRatio = -1.0;"
K_DEF = "    return prevIndex == timeIndex - 1 && prevSize == nCells;"
KERNEL_NEGS = {
    "sf omitted (the S27 form)": [(K_PHI, "    const double phiTorn = rSC; (void)maxTornSf;")],
    "sf applied on non-torn cells (every face torn)": [(K_FACE, "        const bool faceTorn = true; (void)torn;")],
    "sf applied on cells with no torn face (fac = maxTornSf)": [(K_NOT, "    if (!anyTorn)\n    {\n        return maxTornSf;\n    }")],
    "min over faces in place of max": [(K_MAX, "            if (!anyTorn[c] || sfF < maxTornSf[c])")],
    "the untorn faces' phi_f = 1 dropped (no max(1, .))": [(K_RET, "    (void)anyUntorn;\n    return phiTorn;")],
    "sf re-derived (a different face form: the product)": [(KERNEL_SF.join(["        ", ""]),
                                                            "        const double sfF = sX[fo]*sX[fn];")],
    "iS applied twice (the tension branch keeps iS in fac)": [(K_SC, "    const double sC = appliedNetworkSlope(wPi, dpda, a, phi0, iS*iS);")],
    "R7 refusal predicate disabled": [("    return networkPressureWeight == \"contentRatio\";",
                                       "    return networkPressureWeight == \"contentRatio \";")],
    "R5 non-members counted": [(K_IN, "        (void)in;")],
    "R5 signed delta (no fabs)": [(K_ABS, "        const double dA = now[i] - prev[i];")],
    # amendment 2.3 (the churn)
    "2.3 NET counts in place of the gross counts": [(K_CNT, "    exits = nOut > nIn ? nOut - nIn : Label(0);\n"
                                                            "    entries = nIn > nOut ? nIn - nOut : Label(0);")],
    "2.3 the ratio over T(n) in place of the exits": [(K_EXR, "        if (isT[c] && rateNow[c] > exitRateMax)")],
    "2.3 0 in place of -1 on an undefined previous T": [(K_UND, "        exits = Label(0);\n        entries = Label(0);\n"
                                                                "        exitMaxDtRatio = 0.0;")],
    "2.3 the index check dropped (a restart's or a skipped step's T read as T(n-1))": [
        (K_DEF, "    return prevSize == nCells && (prevIndex == prevIndex || timeIndex == timeIndex);")],
    "2.3 the size check dropped": [(K_DEF, "    return prevIndex == timeIndex - 1 && (prevSize == prevSize || nCells == nCells);")],
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cxx", action="store_true", help="also run cxx_query callers tornNetworkCells")
    args = ap.parse_args()
    rows: list[tuple[str, bool, str]] = []

    def expect_pass(tag, rc, out):
        ok = rc == 0 and MARK in out and "FAIL" not in out
        rows.append((tag, ok, f"exit {rc}"))
        if not ok:
            print(out[-3000:])

    def expect_fail(tag, rc, out):
        fl = [l for l in out.splitlines() if l.startswith("FAIL")]
        ok = rc == 1 and MARK not in out and len(fl) > 0
        rows.append((tag, ok, f"exit {rc}; {len(fl)} FAIL: " + (fl[0][:110] if fl else out[-300:])))

    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        n = [0]

        def run(edits, flags=("-O2",), defines=()):
            n[0] += 1
            return build_run(tmp / f"r{n[0]}", edits, list(flags), list(defines))

        rc, out = run([])
        if rc is None:
            print(out)
            return 2
        expect_pass("live: K-Dt-1..4, R7, R5, 2.3 churn (-O2)", rc, out)
        for fl in (["-O0"] + trap_flags(), ["-O2"] + trap_flags()):
            rc, out = run([], fl, ["S28_FE_TRAPS"])
            ok = rc == 0 and "FE traps enabled" in out and MARK in out
            rows.append((f"live with FE traps {' '.join(fl)}: no trap (sA = 0 guarded)", ok, f"exit {rc}"))
        rc, out = run([(K_GUARD, "    const double rSC = sC/sA; (void)hasSA;")], ["-O0"] + trap_flags(), ["S28_FE_TRAPS"])
        rows.append(("NEG guard removed (sC/sA), FE traps on: dies by signal", rc is not None and rc < 0,
                     f"exit {rc} (negative = signal)"))
        for tag, edits in KERNEL_NEGS.items():
            rc, out = run(edits)
            expect_fail(f"NEG {tag}", rc, out)

    code = SOLVER.read_text()
    kernel = (KDIR / "dtBoundKernel.H").read_text()
    live = wiring(code, kernel)
    rows.append(("W1-W6 shared sf / rate x fac / refusal / not persisted / 2.3 churn wiring on the live solver", not live, "; ".join(live)[:300]))
    for tag, edits in SOLVER_NEGS.items():
        res = [r for r in wiring(mutate(code, edits, "phaseClotAxisymmetricFluid.C"), kernel) if r not in live]
        rows.append((f"NEG solver text: {tag}", bool(res), (res[0][:110] if res else "NOT caught")))

    if args.cxx:
        r = subprocess.run([sys.executable, "-B", str(ROOT / "scripts/cxx_query.py"), "callers", "tornNetworkCells"],
                           capture_output=True, text=True)
        line = code[:code.index("const label nTornS28 = tornNetworkCells(")].count("\n") + 1
        m = re.search(r"^solveBlockCoupledStep\s+([\d, ]+)$", r.stdout, re.M)
        lines = [int(x) for x in m.group(1).replace(" ", "").split(",")] if m else []
        rows.append((f"cxx_query callers tornNetworkCells: solveBlockCoupledStep at the bound (L{line})",
                     r.returncode == 0 and line in lines, f"exit {r.returncode}; sites {lines}"))

    for tag, ok, note in rows:
        print(f"{'OK  ' if ok else 'BAD '} {tag} -- {note}")
    bad = sum(1 for _, ok, _ in rows if not ok)
    print(f"S28 KERNEL TESTS: {len(rows) - bad} of {len(rows)} expectations met")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
