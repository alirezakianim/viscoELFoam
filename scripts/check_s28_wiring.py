#!/usr/bin/env python3
"""S28 .C wiring guard (design research/designs/2026-10-21-S28-torn-bound.md rev. 2 + amendment 2.1 R1/R2/R5/R7 +
amendment 2.2, APPROVED by Alireza 2026-10-21; docket research/investigations/20261021-0504-20261020-b86-l23-session2/,
solver-engineer 14 F1-F8 and its hand-offs; modelled on check_s27_wiring.py, whose source utilities it imports).

check_s27_wiring cannot fail on D-torn (solver-engineer 14 F6: its D checks only the appliedNetworkSlope call). This guard
reads the solver's .C, .H and dtBoundKernel.H, derives every S28 site from the code (each name is taken from a call's
arguments, never from a line number) and compares STATEMENT SETS and SITES, not names or counts:

  D-torn  the S25 rate at the bound is the pre-S28 (S27) rate expression times F, F being the local declared from the ONE
          dtBoundKernel::tornBoundFactor call, as the LAST factor (the rate's initialiser == <S27 rate>*F, the S27 rate
          taken from the pre-S28 backup); F is read by exactly {its declaration, the rate}; the rate is read by exactly the
          statements that read it before S28. tornBoundFactor's (wPi, dpda, a, phi0, iS) are the appliedNetworkSlope
          call's own arguments and its (anyTorn, anyUntorn, maxTornSf) are the ONE tornFaceAggregates call's outputs at the
          slope's own cell index. The aggregates' (torn, sX) are the two outputs of ONE two-argument tornNetworkCells call
          in the same function, before it: the statements mentioning torn or sX are exactly {the two plain declarations,
          that call, the aggregates call}, and those mentioning the aggregates' outputs exactly {their declarations, the
          aggregates call, the factor} (no re-derivation, rescaling or post-processing of sf at the bound).
  NO A    (R2) correctTornFaces and tornNetworkCells, each WHOLE (definition line to closing brace, comments included), are
          identical after whitespace removal to ../OpenFoam_blood_archive/solver_backups/2026-10-21_pre_S28/
          phaseClotAxisymmetricFluid.C. The digests are recorded below and re-derived from the backup when it is present.
  R5      s28APrev_ and s28APrevIndex_ are mentioned by exactly the statements solver-engineer 14 F5 lists (the
          constructor's clear / -1, and in solveBlockCoupledStep the guard, the tornMaxAbsDelta call and the two stores)
          and the .H's two declarations; every solveBlockCoupledStep mention lies in the PHASE_CLOT_S23 logging block, so
          no physics function reads them; tornMaxAbsDelta's `now` is the bound's a field (the appliedNetworkSlope a's
          field) and its `in` the S23 block's own torn set; the PHASE_CLOT_S23 statement prints tornMaxDeltaA= and
          tornMaxDeltaACell= with the call's value and cell.
  R5-ORDER (verification 19 G1) inside the PHASE_CLOT_S23 block the tornMaxAbsDelta call precedes `s28APrev_ = aNowS28;`
          (R5 compares statement SETS, which a store moved before the call leaves equal while the delta reads 0 forever).
  R7      (verification 19 G2) the refusal's condition is pinned whole: `if (nTornS28 > 0 && dtBoundKernel::
          tornBoundRefusesWeight(networkPressureWeight_))`, in solveBlockCoupledStep.
  CHURN   (amendment 2.3, the torn-set churn, LOG-ONLY) s28TornPrev_ and s28TornPrevIndex_ are mentioned by exactly the
          constructor's clear / -1 and, in solveBlockCoupledStep, the tornPrevDefined declaration, the ONE tornChurn call and
          the two stores, plus the .H's two declarations (never persisted, read by no physics). tornChurn is fed
          (mesh.nCells(), that check, s28TornPrev_, the bound's own T = the aggregates' torn, R, runTime.deltaTValue(), E,
          N, X): R a local `scalarField R(mesh.nCells(), 0.0)` written ONLY by `R[celli] = <the rate>` (this step's rate x
          fac, D-torn's rate); E, N, X function-scope `= -1` declarations read only by the call and the PHASE_CLOT_S23
          statement, which prints tornExits=, tornEntries=, tornExitMaxDtRatio= with them. D-torn admits exactly the call
          and the store `s28TornPrev_ = T;` among T's statements, and `R[celli] = <rate>` among the rate's readers.
  CHURN-ORDER (compute before the store) the fill lies inside the rate loop and the call after that loop; the check and
          the call precede both stores (a store first makes T(n-1) == T(n): exits read 0 forever).

usage:
  python3 -B scripts/check_s28_wiring.py               the guard on the live tree (exit 0 = pass, 1 = fail)
  python3 -B scripts/check_s28_wiring.py --self-test   the S3a, fix-1 and 2.3 .C mutants, each on a scratch copy, must each FAIL in the
                                                       clause they break; the no-op must pass
  python3 -B scripts/check_s28_wiring.py --app DIR     the guard on DIR's copies of the solver files (used by --self-test)
"""
from __future__ import annotations

import hashlib
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_s27_wiring as w27  # noqa: E402  (the shared source utilities: Src, member_functions, calls, statement, ...)

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "user-applications" / "phaseClotAxisymmetricFluid"
BACKUP = ROOT.parent / "OpenFoam_blood_archive" / "solver_backups" / "2026-10-21_pre_S28"
NAMES = w27.NAMES
Src, ns, digest = w27.Src, w27.ns, w27.digest
CTOR = "phaseClotAxisymmetricFluid"
BOUND_FN = "solveBlockCoupledStep"


def mentions(c: Src, a: int, b: int, var: str) -> set[tuple[int, int]]:
    """the statements (code spans) in code[a:b] that mention the identifier var."""
    return {w27.statement(c, a + m.start()) for m in re.finditer(r"(?<![\w.])" + re.escape(var) + r"\b", c.code[a:b])}


def texts(c: Src, spans) -> set[str]:
    return {c.ns(x, y) for x, y in spans}


def one_call(c: Src, callee: str) -> tuple[int, int, list[str]]:
    v = w27.calls(c, 0, len(c.code), callee)
    if len(v) != 1:
        raise AssertionError(f"{len(v)} calls of {callee} in the .C (expected 1)")
    return v[0]


def bound_rate(c: Src) -> tuple[str, str]:
    """(R, init) of the S25 rate: the unique `const scalar R = ...;` in the bound's function whose initialiser reads the
    slope variable the appliedNetworkSlope call assigns and a sqr(...) (the squared deltaCoeff)."""
    fns = w27.member_functions(c)
    fa, fb = w27.one_fn(c, fns, BOUND_FN)
    st, _, _ = one_call(c, "dtBoundKernel::appliedNetworkSlope")
    s0, s1 = w27.statement(c, st)
    m = re.match(r"(?:const)?(?:scalar)?(\w+)=", c.ns(s0, s1))
    if not m:
        raise AssertionError(f"the appliedNetworkSlope call's statement does not assign a slope: {c.ns(s0, s1)[:80]}")
    slope = m.group(1)
    found = []
    for x, y in mentions(c, fa, fb, slope):
        t = c.ns(x, y)
        mm = re.fullmatch(r"constscalar(\w+)=(.*" + re.escape(slope) + r".*);", t)
        if mm and "sqr(" in mm.group(2):
            found.append((mm.group(1), mm.group(2)))
    if len(found) != 1:
        raise AssertionError(f"{len(found)} rate declarations reading {slope} with a sqr(deltaCoeff) (expected 1)")
    return found[0]


def rate_uses(c: Src, rate: str) -> set[str]:
    fa, fb = w27.one_fn(c, w27.member_functions(c), BOUND_FN)
    return {t for t in texts(c, mentions(c, fa, fb, rate)) if not t.startswith("constscalar" + rate + "=")}


def whole(c: Src, name: str) -> str:
    v = w27.member_functions(c).get(name, [])
    if len(v) != 1:
        raise AssertionError(f"{name}: {len(v)} definitions (expected 1)")
    a, _, b = v[0]
    return re.sub(r"\s+", "", c.text[a:b])


# S32 2.2-2.3 (2026-11-17): correctTornFaces' delta output is deleted (its only caller, skeletonElasticForceCell's
# parity block, goes). Its arithmetic is unchanged: the backup's text, with exactly these deletions, must equal live.
S32_CTF_EDITS = [("surfaceScalarField&fSigE,surfaceScalarField*delta)", "surfaceScalarField&fSigE)"),
                 ("if(delta){delta->primitiveFieldRef()[facei]=fNew-f[facei];}", ""),
                 ("if(delta){delta->boundaryFieldRef()[patchi][facei]=fNew-fp[facei];}", "")]


def s32_ctf(txt: str) -> str:
    for a, b in S32_CTF_EDITS:
        if txt.count(a) != 1:
            raise AssertionError(f"S32 edit anchor occurs {txt.count(a)} times in the backup's correctTornFaces: {a}")
        txt = txt.replace(a, b)
    return txt


# S46 rev. 4 K5 (design 2026-12-04-S46 section 10.2; docket 20261204-1015 report 37): under fibreNetwork the tension a torn
# face loses is the fibre's P_f (owned and pinned by scripts/check_s46_fibre_network.py P8b). Every other law's Pt and the
# rest of correctTornFaces are unchanged: the backup's text, with S32_CTF_EDITS and then exactly this edit, must equal live.
S46_CTF_EDITS = [('constvolScalarFieldPt("tensionBranch",intactShare()*min(pnU,dimensionedScalar(pnU.dimensions(),0)));',
                  '//S46rev.4K5(designsection10.2):underfibreNetworkthetension//atornfacelosesisthefibre\'sP_f(networkPressure()ispacking//alone,soaImin(pnU,0)=0there).constvolScalarFieldPt("tensionBranch",skeletonLawFN_?fibrePartialPressure():intactShare()*min(pnU,dimensionedScalar(pnU.dimensions(),0)));')]


def s46_ctf(txt: str) -> str:
    for a, b in S46_CTF_EDITS:
        if txt.count(a) != 1:
            raise AssertionError(f"S46 edit anchor occurs {txt.count(a)} times in the backup's correctTornFaces: {a}")
        txt = txt.replace(a, b)
    return txt


# S50 (design 2026-12-15-S50-intact-flank-layer.md rev. 2.2 section 5, membership rule (iii); report 42): tornNetworkCells reads the per-cell threshold
# thr min(1, w/h_P) (tearLayerThreshold, thr itself bit for bit with the option off). The rest of the function is unchanged: the backup's text with
# exactly this edit must equal live.
S50_TNC_EDITS = [("torn[celli]=damagePartitionKernel::tornMember(isSkelC,ds,thrT);",
                  "torn[celli]=damagePartitionKernel::tornMember(isSkelC,ds,tearLayerThreshold(celli,thrT));")]


def s50_tnc(txt: str) -> str:
    for a, b in S50_TNC_EDITS:
        if txt.count(a) != 1:
            raise AssertionError(f"S50 edit anchor occurs {txt.count(a)} times in the backup's tornNetworkCells: {a}")
        txt = txt.replace(a, b)
    return txt


def derived_pins(c: Src) -> dict[str, str]:
    """the pre-S28 facts this guard compares against, derived from a (backup) .C."""
    r, init = bound_rate(c)
    return {"rate27": init, "rate27Uses": digest("\n".join(sorted(rate_uses(c, r)))),
            "whole:correctTornFaces": digest(s46_ctf(s32_ctf(whole(c, "correctTornFaces")))),
            "whole:tornNetworkCells": digest(s50_tnc(whole(c, "tornNetworkCells")))}


# Recorded from ../OpenFoam_blood_archive/solver_backups/2026-10-21_pre_S28/phaseClotAxisymmetricFluid.C (sha256
# dbf3bae03360..., SHA256SUMS OK 2026-10-21) by derived_pins(); main() re-derives them from that file whenever present.
PINS = {
    "rate27": "phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25",
    "rate27Uses": "93d1e48ff6f4ccf5",
    "whole:correctTornFaces": "5b4fde9ceea76889",   # S32 + S46 rev. 4: the backup's text with S32_CTF_EDITS, S46_CTF_EDITS (was 6e67b037c4565dbf)
    "whole:tornNetworkCells": "3071ad056a78f402",   # S50: the backup's text with S50_TNC_EDITS (was c79eb9a0674b3d89)
}


# ----------------------------------------------------------------------------------------------------------------------
def p_Dtorn(S) -> list[str]:
    f = []
    c, dt = S["C"], S["DT"]
    fns = w27.member_functions(c)
    fa, fb = w27.one_fn(c, fns, BOUND_FN)
    pf = w27.kernel_params(dt, "tornBoundFactor")
    pa = w27.kernel_params(dt, "tornFaceAggregates")
    ps = w27.kernel_params(dt, "appliedNetworkSlope")
    if pf != ["anyTorn", "anyUntorn", "maxTornSf"] + ps:
        return [f"D-torn: kernel tornBoundFactor parameters {pf}"]
    if pa != ["nCells", "nInternalFaces", "own", "nei", "torn", "sX", "anyTorn", "anyUntorn", "maxTornSf"]:
        return [f"D-torn: kernel tornFaceAggregates parameters {pa}"]
    fst, fen, fargs = one_call(c, "dtBoundKernel::tornBoundFactor")
    gst, gen, gargs = one_call(c, "dtBoundKernel::tornFaceAggregates")
    sst, _, sargs = one_call(c, "dtBoundKernel::appliedNetworkSlope")
    if not (fa < gst < fst < fb and fa < sst < fb):
        f.append("D-torn: the slope, aggregates and factor calls are not all in solveBlockCoupledStep, aggregates first")
    F = dict(zip(pf, fargs))
    G = dict(zip(pa, gargs))
    # the factor's slope arguments are the slope call's own
    if fargs[3:] != sargs:
        f.append(f"D-torn: tornBoundFactor (wPi, dpda, a, phi0, iS) {fargs[3:]} != appliedNetworkSlope's {sargs}")
    m = re.fullmatch(r"(\w+)\[(\w+)\]", w27.decl_init(c, fa, fb, sargs[2], sst))
    if not m:
        return f + ["D-torn: the slope's a is not a cell value of a field"]
    a_fld, idx = m.groups()
    for k in ("anyTorn", "anyUntorn", "maxTornSf"):
        if F[k] != f"{G[k]}[{idx}]":
            f.append(f"D-torn: tornBoundFactor {k} = {F[k]}, not the aggregates' output {G[k]}[{idx}]")
    for k, want in (("nCells", "mesh.nCells()"), ("nInternalFaces", "mesh.nInternalFaces()"), ("own", "mesh.owner()"),
                    ("nei", "mesh.neighbour()")):
        if G[k] != want:
            f.append(f"D-torn: tornFaceAggregates {k} = {G[k]} (expected {want})")
    T, X = G["torn"], G["sX"]
    if not (re.fullmatch(r"\w+", T) and re.fullmatch(r"\w+", X)):
        return f + [f"D-torn: the aggregates' torn/sX ({T}, {X}) are not plain locals"]
    # T and sX: the two outputs of ONE two-argument tornNetworkCells call before the aggregates; nothing else touches them
    tnc = [x for x in w27.calls(c, fa, fb, "tornNetworkCells") if x[2] == [T, X]]
    if len(tnc) != 1 or not tnc[0][0] < gst:
        f.append(f"D-torn: {len(tnc)} calls tornNetworkCells({T}, {X}) before the aggregates (expected 1)")
        return f
    agg_txt = c.ns(*w27.statement(c, gst))
    tnc_txt = c.ns(*w27.statement(c, tnc[0][0]))
    if not re.fullmatch(r"(?:constlabel\w+=)?tornNetworkCells\(" + T + "," + X + r"\);", tnc_txt):
        f.append(f"D-torn: the shared call is not a plain tornNetworkCells({T}, {X}): {tnc_txt[:80]}")
    got = texts(c, mentions(c, fa, fb, T) | mentions(c, fa, fb, X))
    want = {f"boolList{T};", f"scalarField{X};", tnc_txt, agg_txt} | churn_t_statements(c, T)
    if got != want:
        f.append(f"D-torn: the statements touching the bound's torn/sX are not exactly {{declarations, "
                 f"tornNetworkCells, aggregates}}: extra {sorted(got - want)} missing {sorted(want - got)}")
    fac_txt = c.ns(*w27.statement(c, fst))
    mf = re.fullmatch(r"constscalar(\w+)=dtBoundKernel::tornBoundFactor\(.*\);", fac_txt)
    if not mf:
        return f + [f"D-torn: the factor is not a const scalar declaration: {fac_txt[:80]}"]
    FAC = mf.group(1)
    for k in ("anyTorn", "anyUntorn", "maxTornSf"):
        got = texts(c, mentions(c, fa, fb, G[k]))
        decl = [t for t in got if re.fullmatch(r"(?:boolList|scalarField)" + G[k] + r"\(mesh\.nCells\(\),(?:false|0\.0)\);", t)]
        want = set(decl[:1]) | {agg_txt, fac_txt}
        if len(decl) != 1 or got != want:
            f.append(f"D-torn: the statements touching {G[k]} are not exactly {{declaration, aggregates, factor}}: "
                     f"{sorted(got - want) or sorted(want - got)}")
    # the rate: the S27 rate times FAC, FAC the LAST factor; FAC feeds nothing else; the rate's readers are S27's
    try:
        R, init = bound_rate(c)
    except AssertionError as e:
        return f + [f"D-torn: {e}"]
    if init != PINS["rate27"] + "*" + FAC:
        f.append(f"D-torn: the rate {R} = {init}, not the S27 rate times {FAC} as the last factor "
                 f"({PINS['rate27']}*{FAC})")
    fac_uses = texts(c, mentions(c, fa, fb, FAC))
    if fac_uses != {fac_txt, f"constscalar{R}={init};"}:
        f.append(f"D-torn: {FAC} is read by {sorted(fac_uses - {fac_txt})} (expected the rate {R} only)")
    uses = rate_uses(c, R) - churn_fill(c, R)
    if digest("\n".join(sorted(uses))) != PINS["rate27Uses"]:
        f.append(f"D-torn: the rate {R}'s readers {sorted(uses)} differ from the pre-S28 set (plus the 2.3 churn fill)")
    return f


def churn_call(c: Src) -> tuple[int, int, dict] | None:
    """(start, end, {param: arg}) of the ONE dtBoundKernel::tornChurn call, or None when there is not exactly one."""
    v = w27.calls(c, 0, len(c.code), "dtBoundKernel::tornChurn")
    if len(v) != 1:
        return None
    return v[0][0], v[0][1], dict(zip(CHURN_PARAMS, v[0][2]))


def churn_t_statements(c: Src, T: str) -> set[str]:
    """amendment 2.3: the two statements D-torn admits among T's: the churn call reading T as isT, and the store."""
    cc = churn_call(c)
    if cc is None or cc[2].get("isT") != T:
        return set()
    return {c.ns(*w27.statement(c, cc[0])), f"s28TornPrev_={T};"}


def churn_fill(c: Src, R: str) -> set[str]:
    """amendment 2.3: the one rate reader D-torn admits beyond the pre-S28 set, `<churn rate>[celli] = R;`."""
    cc = churn_call(c)
    if cc is None or not re.fullmatch(r"\w+", cc[2].get("rateNow", "")):
        return set()
    return {f"{cc[2]['rateNow']}[celli]={R};"}


def p_noA(S) -> list[str]:
    c = S["C"]
    f = []
    for k in ("whole:correctTornFaces", "whole:tornNetworkCells"):
        live = digest(whole(c, k.split(":")[1]))
        if live != PINS[k]:
            f.append(f"NO A: {k} differs from the pre-S28 backup (live {live}, pinned {PINS[k]})")
    return f


R5_MEMBERS = ("s28APrev_", "s28APrevIndex_")
# solver-engineer 14 F5: s28APrev_ .C 2528, 16897/16902/16905; s28APrevIndex_ 2529, 16896/16906 (sha 9b48691bd08c)
R5_SITES = {
    (CTOR, "s28APrev_.clear();"),
    (CTOR, "s28APrevIndex_=-1;"),
    (BOUND_FN, "if(nTornL>0&&s28APrevIndex_==runTime.timeIndex()-1&&s28APrev_.size()==aNowS28.size())"),
    (BOUND_FN, "tornMaxDACellS28=dtBoundKernel::tornMaxAbsDelta(aNowS28.size(),tornL,aNowS28,s28APrev_,tornMaxDAS28);"),
    (BOUND_FN, "s28APrev_=aNowS28;"),
    (BOUND_FN, "s28APrevIndex_=runTime.timeIndex();"),
}
R5_DECLS = {"scalarFields28APrev_;", "labels28APrevIndex_;"}
S23_LIT = '"PHASE_CLOT_S23 time="'


def enclosing(fns, pos: int) -> str:
    for name, defs in fns.items():
        for _, a, b in defs:
            if a < pos < b:
                return name
    return "<outside any member function>"


def block_of(c: Src, pos: int) -> tuple[int, int]:
    """the innermost { } block of the code text containing pos."""
    d = 0
    for j in range(pos, -1, -1):
        ch = c.code[j]
        if ch == "}":
            d += 1
        elif ch == "{":
            if d == 0:
                return j, c.match_close(j)
            d -= 1
    raise ValueError("no enclosing block")


def p_R5(S) -> list[str]:
    c, h = S["C"], S["H"]
    f = []
    fns = w27.member_functions(c)
    sites, where = set(), []
    for m in R5_MEMBERS:
        for x in re.finditer(r"(?<![\w.])" + re.escape(m) + r"\b", c.code):
            fn = enclosing(fns, x.start())
            sites.add((fn, c.ns(*w27.statement(c, x.start()))))
            where.append((m, fn, c.line(x.start()), x.start()))
    if sites != R5_SITES:
        f.append(f"R5: the s28APrev_/s28APrevIndex_ sites differ from solver-engineer 14 F5: extra "
                 f"{sorted(sites - R5_SITES)} missing {sorted(R5_SITES - sites)}")
    hs = texts(h, {w27.statement(h, x.start()) for m in R5_MEMBERS
                   for x in re.finditer(r"(?<![\w.])" + re.escape(m) + r"\b", h.code)})
    if hs != R5_DECLS:
        f.append(f"R5: the .H mentions {sorted(hs)} (expected the two declarations only)")
    i23 = c.nocomm.find(S23_LIT)
    if i23 < 0 or c.nocomm.count(S23_LIT) != 1:
        return f + ["R5: no unique PHASE_CLOT_S23 statement"]
    ba, bb = block_of(c, i23)
    stray = [(m, fn, ln) for m, fn, ln, p in where if fn == BOUND_FN and not ba < p < bb]
    if stray:
        f.append(f"R5: s28APrev* is read in {BOUND_FN} outside the PHASE_CLOT_S23 logging block: {stray}")
    # tornMaxAbsDelta: in = the S23 block's own torn set, now = the bound's a field, prev = s28APrev_
    try:
        st, _, args = one_call(c, "dtBoundKernel::tornMaxAbsDelta")
    except AssertionError as e:
        return f + [f"R5: {e}"]
    P = dict(zip(w27.kernel_params(S["DT"], "tornMaxAbsDelta"), args))
    blk_tnc = [x for x in w27.calls(c, ba, bb, "tornNetworkCells") if x[2] and x[2][0] == P.get("in")]
    if not (ba < st < bb) or len(blk_tnc) != 1:
        f.append(f"R5: tornMaxAbsDelta's in = {P.get('in')} is not the PHASE_CLOT_S23 block's tornNetworkCells set")
    if P.get("prev") != "s28APrev_":
        f.append(f"R5: tornMaxAbsDelta's prev = {P.get('prev')} (expected s28APrev_)")
    sst, _, sargs = one_call(c, "dtBoundKernel::appliedNetworkSlope")
    fa, fb = w27.one_fn(c, fns, BOUND_FN)
    m = re.fullmatch(r"(\w+)\[\w+\]", w27.decl_init(c, fa, fb, sargs[2], sst))
    now = P.get("now", "")
    if not m or f"{now}={m.group(1)};" not in texts(c, mentions(c, fa, fb, now)):
        f.append(f"R5: tornMaxAbsDelta's now = {now} is not assigned the bound's a field "
                 f"({m.group(1) if m else '?'}, appliedNetworkSlope's a)")
    call_txt = c.ns(*w27.statement(c, st))
    mc = re.fullmatch(r"(\w+)=dtBoundKernel::tornMaxAbsDelta\(.*\);", call_txt)
    line23 = ns(c.nocomm[w27.statement(c, i23)[0]:w27.statement(c, i23)[1]])
    for key, var in (("tornMaxDeltaA", P.get("maxOut")), ("tornMaxDeltaACell", mc.group(1) if mc else None)):
        if not var or f'<<"{key}="<<{var}<<' not in line23:
            f.append(f"R5: the PHASE_CLOT_S23 statement does not print {key}= {var}")
    return f


R5_STORE = "s28APrev_=aNowS28;"


def p_R5order(S) -> list[str]:
    """G1 (verification 19): inside the PHASE_CLOT_S23 block, the tornMaxAbsDelta call precedes the store `s28APrev_ = aNowS28;`
    (a store before the call makes prev == now, so the delta reads 0 on every step: a dead instrument that p_R5's site SET cannot
    see)."""
    c = S["C"]
    i23 = c.nocomm.find(S23_LIT)
    if i23 < 0 or c.nocomm.count(S23_LIT) != 1:
        return ["R5-ORDER: no unique PHASE_CLOT_S23 statement"]
    ba, bb = block_of(c, i23)
    try:
        st, _, _ = one_call(c, "dtBoundKernel::tornMaxAbsDelta")
    except AssertionError as e:
        return [f"R5-ORDER: {e}"]
    stores = sorted(x for x, y in mentions(c, ba, bb, "s28APrev_") if c.ns(x, y) == R5_STORE)
    if len(stores) != 1:
        return [f"R5-ORDER: {len(stores)} statements `{R5_STORE}` in the PHASE_CLOT_S23 block (expected 1)"]
    if not ba < st < stores[0]:
        return [f"R5-ORDER: the tornMaxAbsDelta call (line {c.line(st)}) is not before the store {R5_STORE} (line "
                f"{c.line(stores[0])}) inside the PHASE_CLOT_S23 block (lines {c.line(ba)}-{c.line(bb)}): prev would equal now"]
    return []


# G2 (verification 19): the R7 refusal's condition, pinned whole (its path is unreachable while contentRatio is refused at
# construction, .C L2654, so no run can exercise it).
R7_COND = "if(nTornS28>0&&dtBoundKernel::tornBoundRefusesWeight(networkPressureWeight_))"


def p_R7(S) -> list[str]:
    c = S["C"]
    try:
        st, _, _ = one_call(c, "dtBoundKernel::tornBoundRefusesWeight")
    except AssertionError as e:
        return [f"R7: {e}"]
    f = []
    fn = enclosing(w27.member_functions(c), st)
    if fn != BOUND_FN:
        f.append(f"R7: the tornBoundRefusesWeight call is in {fn}, not {BOUND_FN}")
    got = c.ns(*w27.statement(c, st))
    if got != R7_COND:
        f.append(f"R7: the refusal's condition is {got!r} (expected {R7_COND!r})")
    return f


# ---- amendment 2.3: the torn-set churn (LOG-ONLY) -----------------------------------------------------------------------
CHURN_PARAMS = ["nCells", "prevDefined", "wasT", "isT", "rateNow", "deltaT", "exits", "entries", "exitMaxDtRatio"]
CHURN_MEMBERS = ("s28TornPrev_", "s28TornPrevIndex_")
CHURN_CHECK = "dtBoundKernel::tornPrevDefined(s28TornPrevIndex_,runTime.timeIndex(),s28TornPrev_.size(),mesh.nCells());"
CHURN_DECLS = {"boolLists28TornPrev_;", "labels28TornPrevIndex_;"}
CHURN_KEYS = (("tornExits", "exits", "label"), ("tornEntries", "entries", "label"), ("tornExitMaxDtRatio", "exitMaxDtRatio", "scalar"))


def p_churn(S) -> list[str]:
    c, h = S["C"], S["H"]
    f = []
    if w27.kernel_params(S["DT"], "tornChurn") != CHURN_PARAMS:
        return [f"CHURN: kernel tornChurn parameters {w27.kernel_params(S['DT'], 'tornChurn')} (expected {CHURN_PARAMS})"]
    if w27.kernel_params(S["DT"], "tornPrevDefined") != ["prevIndex", "timeIndex", "prevSize", "nCells"]:
        return ["CHURN: kernel tornPrevDefined parameters changed"]
    # the ratio's 0.2 is the bound's own: maxDeltaT applies dt <= 0.2/rate, and the kernel divides by the same literal
    if c.nocomm.count("0.2/explicitDiffusionRate_") != 2 or "dt=min(dt,0.2/explicitDiffusionRate_);" not in ns(c.nocomm) \
            or "exitMaxDtRatio=deltaT*exitRateMax/0.2;" not in ns(S["DT"].nocomm):
        f.append("CHURN: the ratio's 0.2 is not the netDiff bound's (maxDeltaT dt = min(dt, 0.2/explicitDiffusionRate_) and the kernel's /0.2)")
    cc = churn_call(c)
    if cc is None:
        return [f"CHURN: {len(w27.calls(c, 0, len(c.code), 'dtBoundKernel::tornChurn'))} tornChurn calls in the .C (expected 1)"]
    st, _, P = cc
    fns = w27.member_functions(c)
    fa, fb = w27.one_fn(c, fns, BOUND_FN)
    if not fa < st < fb:
        f.append(f"CHURN: the tornChurn call is in {enclosing(fns, st)}, not {BOUND_FN}")
    call_txt = c.ns(*w27.statement(c, st))
    _, _, gargs = one_call(c, "dtBoundKernel::tornFaceAggregates")
    T = gargs[4]
    for k, want in (("nCells", "mesh.nCells()"), ("wasT", "s28TornPrev_"), ("isT", T), ("deltaT", "runTime.deltaTValue()")):
        if P.get(k) != want:
            f.append(f"CHURN: tornChurn {k} = {P.get(k)} (expected {want}{': the bound aggregates torn set' if k == 'isT' else ''})")
    OK = P.get("prevDefined", "")
    ok_decl = f"constbool{OK}={CHURN_CHECK}"
    if texts(c, mentions(c, fa, fb, OK)) != {ok_decl, call_txt}:
        f.append(f"CHURN: prevDefined {OK} is not `const bool {OK} = {CHURN_CHECK}` read only by the call: "
                 f"{sorted(texts(c, mentions(c, fa, fb, OK)))}")
    # the rate: a fresh local, written only by `R[celli] = <D-torn's rate>`
    RN = P.get("rateNow", "")
    try:
        R, _ = bound_rate(c)
    except AssertionError as e:
        return f + [f"CHURN: {e}"]
    want = {f"scalarField{RN}(mesh.nCells(),0.0);", f"{RN}[celli]={R};", call_txt}
    if not re.fullmatch(r"\w+", RN) or texts(c, mentions(c, fa, fb, RN)) != want:
        f.append(f"CHURN: the churn rate {RN} is not a local declared 0 written only by `{RN}[celli] = {R}` (this step's rate x fac): "
                 f"{sorted(texts(c, mentions(c, fa, fb, RN)) ^ want)}")
    # the members: the exact statement sites, and the .H declarations
    sites = set()
    for m in CHURN_MEMBERS:
        for x in re.finditer(r"(?<![\w.])" + re.escape(m) + r"\b", c.code):
            sites.add((enclosing(fns, x.start()), c.ns(*w27.statement(c, x.start()))))
    want_sites = {(CTOR, "s28TornPrev_.clear();"), (CTOR, "s28TornPrevIndex_=-1;"), (BOUND_FN, ok_decl), (BOUND_FN, call_txt),
                  (BOUND_FN, f"s28TornPrev_={T};"), (BOUND_FN, "s28TornPrevIndex_=runTime.timeIndex();")}
    if sites != want_sites:
        f.append(f"CHURN: the s28TornPrev_/s28TornPrevIndex_ sites: extra {sorted(sites - want_sites)} missing {sorted(want_sites - sites)}")
    hs = texts(h, {w27.statement(h, x.start()) for m in CHURN_MEMBERS for x in re.finditer(r"(?<![\w.])" + re.escape(m) + r"\b", h.code)})
    if hs != CHURN_DECLS:
        f.append(f"CHURN: the .H mentions {sorted(hs)} (expected the two declarations only)")
    # the outputs: function-scope -1 declarations, read by the call and the PHASE_CLOT_S23 statement, printed under their keys
    i23 = c.nocomm.find(S23_LIT)
    if i23 < 0 or c.nocomm.count(S23_LIT) != 1:
        return f + ["CHURN: no unique PHASE_CLOT_S23 statement"]
    s23 = w27.statement(c, i23)
    line23 = c.ns(*s23)
    for key, par, typ in CHURN_KEYS:
        v = P.get(par, "")
        got = texts(c, mentions(c, fa, fb, v))
        if not re.fullmatch(r"\w+", v) or got != {f"{typ}{v}=-1;", call_txt, line23}:
            f.append(f"CHURN: the {par} output {v} is not a `{typ} {v} = -1` read only by the call and PHASE_CLOT_S23: {sorted(got)}")
        if f'<<"{key}="<<{v}<<' not in line23:
            f.append(f"CHURN: the PHASE_CLOT_S23 statement does not print {key}= {v}")
    return f


def p_churn_order(S) -> list[str]:
    """compute before the store: the fill inside the rate loop, the call after that loop, the check and the call before both stores."""
    c = S["C"]
    cc = churn_call(c)
    if cc is None:
        return ["CHURN-ORDER: not exactly one tornChurn call"]
    st, _, P = cc
    fns = w27.member_functions(c)
    fa, fb = w27.one_fn(c, fns, BOUND_FN)
    RN, OK = P.get("rateNow", ""), P.get("prevDefined", "")
    _, _, gargs = one_call(c, "dtBoundKernel::tornFaceAggregates")
    T = gargs[4]

    def at(var, txt):
        v = sorted(x for x, y in mentions(c, fa, fb, var) if c.ns(x, y) == txt)
        return v[0] if len(v) == 1 else None
    R = bound_rate(c)[0]
    fill = at(RN, f"{RN}[celli]={R};")
    chk = at(OK, f"constbool{OK}={CHURN_CHECK}")
    s1, s2 = at("s28TornPrev_", f"s28TornPrev_={T};"), at("s28TornPrevIndex_", "s28TornPrevIndex_=runTime.timeIndex();")
    if None in (fill, chk, s1, s2):
        return [f"CHURN-ORDER: a site is missing or repeated (fill {fill}, check {chk}, stores {s1}, {s2})"]
    lb, le = block_of(c, fill)
    if not (lb < fill < le < st):
        return [f"CHURN-ORDER: the fill (line {c.line(fill)}) is not inside a loop block that closes (line {c.line(le)}) before the call "
                f"(line {c.line(st)})"]
    if not re.search(r"forAll\(\w+,celli\)$", ns(c.code[max(fa, lb - 80):lb])):
        return [f"CHURN-ORDER: the fill's block (line {c.line(lb)}) is not the rate's forAll(..., celli) loop"]
    if not (chk < st < s1 and st < s2):
        return [f"CHURN-ORDER: the store comes before the compute (check line {c.line(chk)}, call line {c.line(st)}, stores lines "
                f"{c.line(s1)}, {c.line(s2)}): T(n-1) would equal T(n)"]
    return []


PREDICATES = [("D-torn", p_Dtorn), ("NO A", p_noA), ("R5", p_R5), ("R5-ORDER", p_R5order), ("R7", p_R7), ("CHURN", p_churn),
              ("CHURN-ORDER", p_churn_order)]


def load(app: Path) -> dict[str, Src]:
    return {k: Src((app / v).read_text()) for k, v in NAMES.items() if k in ("C", "H", "DT")}


def run(app: Path) -> int:
    S = load(app)
    bad = 0
    for name, p in PREDICATES:
        try:
            fails = p(S)
        except (AssertionError, ValueError, KeyError, IndexError, AttributeError) as e:
            fails = [f"{name}: could not derive the site ({type(e).__name__}: {e})"]
        for x in fails:
            print("FAIL", x)
        print(f"PREDICATE {name}: {'PASS' if not fails else 'FAIL'}")
        bad += bool(fails)
    return 1 if bad else 0


def check_pins() -> list[str]:
    bc = BACKUP / NAMES["C"]
    if not bc.is_file():
        print(f"NOTE: {BACKUP} is not present here (a clean room): the pins are used as recorded")
        return []
    sums = (BACKUP / "SHA256SUMS").read_text()
    want = re.search(r"^([0-9a-f]{64})\s+\*?" + re.escape(NAMES["C"]) + r"$", sums, re.M)
    if not want or want.group(1) != hashlib.sha256(bc.read_bytes()).hexdigest():
        return [f"the backup {bc} does not match its SHA256SUMS"]
    d = derived_pins(Src(bc.read_text()))
    bad = [f"pin {k}: recorded {PINS.get(k)}, the backup gives {d.get(k)}"
           for k in sorted(set(d) | set(PINS)) if d.get(k) != PINS.get(k)]
    if not bad:
        print(f"pins: {len(PINS)} re-derived from {bc} (SHA256SUMS OK): all equal")
    return bad


# ----------------------------------------------------------------------------------------------------------------------
# --self-test: (name, the predicate it must FAIL in ("" = the no-op), 'after' anchor or None, old, new) on the .C
# ----------------------------------------------------------------------------------------------------------------------
RATE = "                phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25*facS28;"
TNC_BOUND = "        const label nTornS28 = tornNetworkCells(tornS28, sXS28);"
# M8's anchor: the R5 block from the delta's declaration to the store (.C L16891-16905)
R5_BLOCK = """        scalar tornMaxDAS28 = -1;
        label tornMaxDACellS28 = -1;
        if
        (
            nTornL > 0
         && s28APrevIndex_ == runTime.timeIndex() - 1
         && s28APrev_.size() == aNowS28.size()
        )
        {
            tornMaxDACellS28 = dtBoundKernel::tornMaxAbsDelta
            (
                aNowS28.size(), tornL, aNowS28, s28APrev_, tornMaxDAS28
            );
        }
        s28APrev_ = aNowS28;
"""
# M10's and M18's anchor: the churn block from the check to the first store
CHURN_BLOCK = """        const bool tornPrevOkS28 = dtBoundKernel::tornPrevDefined
        (
            s28TornPrevIndex_, runTime.timeIndex(), s28TornPrev_.size(),
            mesh.nCells()
        );
        dtBoundKernel::tornChurn
        (
            mesh.nCells(), tornPrevOkS28, s28TornPrev_, tornS28, rateNowS28,
            runTime.deltaTValue(), tornExitsS28, tornEntriesS28,
            tornExitMaxDtRatioS28
        );
        s28TornPrev_ = tornS28;
"""
MUTANTS = [
    ("M0 no-op", "", None, RATE, RATE),
    ("M1 the rate without fac (the S27 rate)", "D-torn", None, RATE,
     "                phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25;"),
    ("M2 fac not the last factor", "D-torn", None, RATE,
     "                phiSc*iASS25*facS28*slopeS25*sqr(maxDCS25[celli])/rhoS25;"),
    ("M3 sf re-derived at the bound ((1 - d*) from a ds output)", "D-torn", None, TNC_BOUND,
     "        scalarField sXOwnS28, dStarS28;\n"
     "        const label nTornS28 = tornNetworkCells(tornS28, sXOwnS28, &dStarS28);\n"
     "        sXS28 = 1.0 - dStarS28;"),
    ("M3b sf rescaled after the shared call", "D-torn", None, TNC_BOUND, TNC_BOUND + "\n        sXS28 *= 0.5;"),
    ("M3c the factor's a and phi0 swapped", "D-torn", "dtBoundKernel::tornBoundFactor",
     "wPiS25, dpdaS25, aC, phi0S25, iSS27I[celli]", "wPiS25, dpdaS25, phi0S25, aC, iSS27I[celli]"),
    ("M4 correctTornFaces' sf min -> max", "NO A", None, "        const scalar sf = min(sX[o], sX[n]);",
     "        const scalar sf = max(sX[o], sX[n]);"),
    ("M5 one added statement in tornNetworkCells", "NO A", None,
     "        sTorn[celli] = (1.0 - ds) + ds*ind[celli];\n",
     "        sTorn[celli] = (1.0 - ds) + ds*ind[celli];\n        sTorn[celli] = min(sTorn[celli], 1.0);\n"),
    ("M6 s28APrev_ read in a force function (skeletonElasticForceCell)", "R5", None,
     # S32 (2026-11-17): the parity block this anchored on is deleted; the read is planted in the new cell force
     "    tmp<surfaceScalarField> tPfCell;\n",
     "    tmp<surfaceScalarField> tPfCell;\n    if (s28APrev_.size() >= 0) {}\n"),
    ("M7 the R5 key tornMaxDeltaACell dropped", "R5", None, '            << " tornMaxDeltaACell=" << tornMaxDACellS28\n',
     ""),
    ("M7b the R5 key tornMaxDeltaA dropped", "R5", None, '            << " tornMaxDeltaA=" << tornMaxDAS28\n', ""),
    ("M8 the R5 store s28APrev_ = aNowS28 moved before the tornMaxAbsDelta call (delta always 0)", "R5-ORDER", None, R5_BLOCK,
     "        s28APrev_ = aNowS28;\n" + R5_BLOCK.replace("        s28APrev_ = aNowS28;\n", "")),
    ("M9 the R7 condition nTornS28 > 0 -> nTornS28 < 0", "R7", None, "            nTornS28 > 0\n", "            nTornS28 < 0\n"),
    # amendment 2.3 (the torn-set churn)
    ("M10 the churn store s28TornPrev_ = tornS28 moved before the compute (exits always 0)", "CHURN-ORDER", None, CHURN_BLOCK,
     "        s28TornPrev_ = tornS28;\n" + CHURN_BLOCK.replace("        s28TornPrev_ = tornS28;\n", "")),
    ("M11 the churn rate on the previous step's fac (a kept factor)", "CHURN", None, "            rateNowS28[celli] = rateS25;\n",
     "            rateNowS28[celli] =\n                phiSc*iASS25*slopeS25*sqr(maxDCS25[celli])/rhoS25*s28FacPrev_[celli];\n"),
    ("M12 the churn fed another set than the bound's T (anyTornS28)", "CHURN", None,
     "            mesh.nCells(), tornPrevOkS28, s28TornPrev_, tornS28, rateNowS28,\n",
     "            mesh.nCells(), tornPrevOkS28, s28TornPrev_, anyTornS28, rateNowS28,\n"),
    ("M13 the 2.3 key tornExitMaxDtRatio dropped", "CHURN", None, '            << " tornExitMaxDtRatio=" << tornExitMaxDtRatioS28\n', ""),
    ("M13b the 2.3 key tornEntries dropped", "CHURN", None, '            << " tornEntries=" << tornEntriesS28\n', ""),
    ("M14 s28TornPrev_ read in a force function (skeletonElasticForceCell)", "CHURN", None,
     "    tmp<surfaceScalarField> tPfCell;\n", "    tmp<surfaceScalarField> tPfCell;\n    if (s28TornPrev_.size() >= 0) {}\n"),
    ("M15 the kept torn set persisted in storeRestartState", "CHURN", None,
     '    d.set("explicitDiffusionRate", explicitDiffusionRate_);\n',
     '    d.set("explicitDiffusionRate", explicitDiffusionRate_);\n    d.set("s28TornPrevIndex", s28TornPrevIndex_);\n'),
    ("M16 the index check dropped (the stored index replaced by timeIndex - 1)", "CHURN", None,
     "            s28TornPrevIndex_, runTime.timeIndex(), s28TornPrev_.size(),\n",
     "            runTime.timeIndex() - 1, runTime.timeIndex(), s28TornPrev_.size(),\n"),
    ("M17 the previous step's deltaT (deltaT0Value)", "CHURN", None, "            runTime.deltaTValue(), tornExitsS28, tornEntriesS28,\n",
     "            runTime.deltaT0Value(), tornExitsS28, tornEntriesS28,\n"),
    ("M19 the netDiff bound's constant changed (0.2 -> 0.25) under the churn ratio's 0.2", "CHURN", None,
     "                dt = min(dt, 0.2/explicitDiffusionRate_);\n", "                dt = min(dt, 0.25/explicitDiffusionRate_);\n"),
    ("M18 the churn computed before the rate loop fills its rate (ratio always 0)", "CHURN-ORDER", "MULTI",
     [(CHURN_BLOCK.replace("        s28TornPrev_ = tornS28;\n", ""), ""),
      ("        scalar netRateS25 = 0;\n", CHURN_BLOCK.replace("        s28TornPrev_ = tornS28;\n", "") + "        scalar netRateS25 = 0;\n")], None),
]


def self_test() -> int:
    live = (APP / NAMES["C"]).read_text()
    bad = 0
    with tempfile.TemporaryDirectory(prefix="s28_wiring_") as td:
        scratch = Path(td)
        for v in NAMES.values():
            shutil.copyfile(APP / v, scratch / v)
        for name, pred, after, old, new in MUTANTS:
            if after == "MULTI":
                txt = live
                for o, n in old:
                    txt = w27.mutate(txt, None, o, n)
            else:
                txt = w27.mutate(live, after, old, new)
            (scratch / NAMES["C"]).write_text(txt)
            r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--app", str(scratch)],
                               capture_output=True, text=True)
            want = 0 if not pred else 1
            fails = [ln for ln in r.stdout.splitlines() if ln.startswith("FAIL ")]
            ok = r.returncode == want and (want == 0 or f"PREDICATE {pred}: FAIL" in r.stdout)
            why = fails[0][5:] if fails else (r.stderr.strip().splitlines() or ["(no output)"])[-1]
            print(f"{'CAUGHT' if want and ok else 'PASSED' if ok else 'MISSED'}  exit {r.returncode}  {name}"
                  + (f"  <- {why[:160]}" if want else ""))
            bad += not ok
    print("S28 WIRING SELF-TEST " + ("PASSED" if not bad else f"FAILED ({bad})"))
    return 1 if bad else 0


def main(argv: list[str]) -> int:
    if argv[:1] == ["--self-test"]:
        return self_test()
    if argv[:1] == ["--app"] and len(argv) == 2:
        return run(Path(argv[1]))
    if argv[:1] == ["--derive"]:
        for k, v in derived_pins(Src((BACKUP / NAMES["C"]).read_text())).items():
            print(f"{k}: {v}")
        return 0
    if argv:
        print(__doc__)
        return 2
    pin_fails = check_pins()
    for x in pin_fails:
        print("FAIL", x)
    rc = run(APP)
    rc = 1 if pin_fails else rc
    print("S28 WIRING GUARD " + ("PASSED" if rc == 0 else "FAILED"))
    return rc


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
