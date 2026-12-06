#!/usr/bin/env python3
"""S27 .C wiring guard (OI-94; design research/designs/2026-10-20-S27-ghost-network.md rev. 2 + 2.1, APPROVED by
Alireza 2026-10-20; finding F1 of verification 10, docket research/investigations/20261020-0606-20261019-b86-l23-session1/;
solver-engineer 01, docket research/investigations/20261021-0504-20261020-b86-l23-session2/).

The S27 kernel tests (s27_kernel_tests.py, check_s19, check_s26) prove the KERNELS; verification 10 showed that seven
mutants of the .C ITSELF passed every gate. This guard reads the solver's .C, .H and the two kernel headers, derives each
S27 call site from the code (anchored on the code, never on a line number) and asserts:

  D   the S25 network-diffusion bound calls dtBoundKernel::appliedNetworkSlope with its arguments bound to the kernel's
      parameters BY NAME: a = the cell's networkPressureArgument(), phi0 = skeletonVolumeFraction_, iS = the cell's value
      of a field built from the SAME expression networkPressureDamaged() weights min(p, 0) with (intactShare()), all on
      the loop's own cell index; exactly one call.
  B   the last beRelax_ writer's noMemory and beRelaxRateNow() both carry min(thetaIntact_, thetaNetRef_*intactShare()),
      the same gate expression operator for operator.
  C   the kernel predicate skeletonFaceCorrected is isSkel[o] && isSkel[n] (S37, design 2026-11-21 rev. 2 section 3:
      and neither side at ramp weight s = 0), called at exactly four sites: assemble's
      interior (o, n) and boundary (P, P) face terms (the fSigE / bFSigE term inside the guard) and solveStep's interior
      and boundary El / bEl, zeroed right after their formation and before the flux uses them. In the .C, FelB is
      fvc::reconstruct of the const fSigmaEB = skeletonElasticForceFlux() (UNMASKED); coef.fSigE / coef.bFSigE copy that
      same field; FelB, the copies and coef.isSkel are all filled before blockCoupled::solveStep, where the mask applies.
  E   minBoundRefTheta = refThetaRatio(thetaNetRef_[c], thetaC_[c] + thetaH_[c]) and minBoundThetaIRC =
      logRatioOrNone(thetaIntact_[c], residualChi_*skeletonVolumeFraction_), read only where c >= 0, with no raw division
      in the block; both kernel bodies divide only by a guarded divisor; cellsS27[k] is the argmax cell OF bound k (the
      binder order of limS25 / limNameS25 equals the kernel's minBoundCell order, and each cell member's writer sits by
      its bound's rate source); none of the five S27 cell members is persisted (no phaseClotState_ statement, no
      storeRestartState / restoreRestartState mention, no key string).
  NO A  networkPresence(), the force-forming functions and every statement that calls them are unchanged from the
      pre-S27 backup (../OpenFoam_blood_archive/solver_backups/2026-10-20_pre_S27/): pinned by sha256 below, and, where
      the archive is present, the pins are re-derived from the backup and must equal it.

usage:
  python3 -B scripts/check_s27_wiring.py               the guard on the live tree (exit 0 = pass, 1 = fail)
  python3 -B scripts/check_s27_wiring.py --self-test   verification 10's seven .C mutants, each applied to a scratch
                                                       copy of the .C, must each FAIL the guard; the no-op must pass
  python3 -B scripts/check_s27_wiring.py --app DIR     the guard on DIR's copies of the four files (used by --self-test)
"""
from __future__ import annotations

import hashlib
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "user-applications" / "phaseClotAxisymmetricFluid"
BACKUP = ROOT.parent / "OpenFoam_blood_archive" / "solver_backups" / "2026-10-20_pre_S27"
NAMES = {
    "C": "phaseClotAxisymmetricFluid.C",
    "H": "phaseClotAxisymmetricFluid.H",
    "DT": "dtBoundKernel.H",
    "BK": "blockCoupledKernel.H",
}
CLS = "Foam::solvers::phaseClotAxisymmetricFluid::"


# ----------------------------------------------------------------------------------------------------------------------
# Source utilities. blank() replaces comments and string/char literal contents by spaces (offsets and newlines kept), so
# braces, parentheses and identifiers are found in CODE only; nocomm() blanks comments only (strings kept, for digests).
# ----------------------------------------------------------------------------------------------------------------------
def _blank(src: str, strings: bool) -> str:
    out = []
    i, n = 0, len(src)
    while i < n:
        c = src[i]
        if src.startswith("//", i):
            j = src.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
        elif src.startswith("/*", i):
            j = src.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append(re.sub(r"[^\n]", " ", src[i:j]))
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and src[j] != c:
                j += 2 if src[j] == "\\" else 1
            out.append(c + (" " * (j - i - 1) if strings else src[i + 1:j]) + c)
            i = j + 1
        else:
            out.append(c)
            i += 1
    return "".join(out)


class Src:
    def __init__(self, text: str):
        self.text = text
        self.code = _blank(text, True)
        self.nocomm = _blank(text, False)

    def line(self, pos: int) -> int:
        return self.text.count("\n", 0, pos) + 1

    def match_close(self, i: int) -> int:
        """index just past the bracket closing the one at i (code text)."""
        o = self.code[i]
        cl = {"(": ")", "{": "}", "[": "]"}[o]
        d = 0
        for j in range(i, len(self.code)):
            if self.code[j] == o:
                d += 1
            elif self.code[j] == cl:
                d -= 1
                if d == 0:
                    return j + 1
        raise ValueError("unbalanced bracket")

    def ns(self, a: int, b: int) -> str:
        return re.sub(r"\s+", "", self.nocomm[a:b])


def ns(s: str) -> str:
    return re.sub(r"\s+", "", s)


def digest(s: str) -> str:
    return hashlib.sha256(s.encode()).hexdigest()[:16]


def member_functions(s: Src) -> dict[str, list[tuple[int, int, int]]]:
    """name -> [(def start, body '{', body end)] for every out-of-class member definition in the .C."""
    out: dict[str, list[tuple[int, int, int]]] = {}
    for m in re.finditer(r"^(?:[A-Za-z_][^\n;{}()]*?\s)?" + re.escape(CLS) + r"(~?\w+)\s*\(", s.code, re.M):
        p_close = s.match_close(m.end() - 1)
        k = p_close
        while s.code[k] not in "{;":
            k += 1
        if s.code[k] == ";":
            continue
        out.setdefault(m.group(1), []).append((m.start(), k, s.match_close(k)))
    return out


def one_fn(s: Src, fns, name: str) -> tuple[int, int]:
    v = fns.get(name, [])
    if len(v) != 1:
        raise AssertionError(f"{name}: {len(v)} definitions in the .C (expected 1)")
    return v[0][1], v[0][2]


def kernel_fn(s: Src, name: str) -> tuple[int, int]:
    """(body '{', body end) of the unique free function `name` defined in a kernel header."""
    ms = [m for m in re.finditer(r"\b" + re.escape(name) + r"\s*\(", s.code)
          if re.search(r"\b(inline|template|static)\b[^;{}]*$", s.code[max(0, m.start() - 200):m.start()])]
    defs = []
    for m in ms:
        p_close = s.match_close(m.end() - 1)
        k = p_close
        while s.code[k].isspace() or s.code.startswith("const", k):
            k += 5 if s.code.startswith("const", k) else 1
        if s.code[k] == "{":
            defs.append((k, s.match_close(k), m.end() - 1, p_close))
    if len(defs) != 1:
        raise AssertionError(f"kernel {name}: {len(defs)} definitions (expected 1)")
    return defs[0][0], defs[0][1]


def kernel_params(s: Src, name: str) -> list[str]:
    b0, _ = kernel_fn(s, name)
    p_open = s.code.rindex(name, 0, b0) + len(name)
    p_open = s.code.index("(", p_open)
    plist = s.code[p_open + 1:s.match_close(p_open) - 1]
    return [re.findall(r"\w+", a)[-1] for a in split_args(plist)]


def split_args(argtext: str) -> list[str]:
    out, d, cur = [], 0, []
    for ch in argtext:
        if ch in "([{<" and ch != "<":
            d += 1
        elif ch in ")]}":
            d -= 1
        if ch == "," and d == 0:
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    if "".join(cur).strip():
        out.append("".join(cur).strip())
    return out


def calls(s: Src, a: int, b: int, callee: str) -> list[tuple[int, int, list[str]]]:
    """[(call start, end, [args ns])] of callee( in code[a:b]."""
    out = []
    for m in re.finditer(r"(?<![\w.:>])" + callee + r"\s*\(", s.code[a:b]) if "::" not in callee else \
            re.finditer(re.escape(callee) + r"\s*\(", s.code[a:b]):
        p = a + m.end() - 1
        e = s.match_close(p)
        out.append((a + m.start(), e, [ns(x) for x in split_args(s.nocomm[p + 1:e - 1])]))
    return out


def statement(s: Src, pos: int) -> tuple[int, int]:
    """the statement containing pos: from after the previous ; { } to the next ; at depth <= 0, or to a block's { at
    depth 0 / its enclosing block's } (a statement header or a member-initialiser list), in the code text."""
    a = max(s.code.rfind(";", 0, pos), s.code.rfind("{", 0, pos), s.code.rfind("}", 0, pos)) + 1
    d = 0
    for j in range(pos, len(s.code)):
        ch = s.code[j]
        if ch == "{" and d <= 0:
            return a, j
        if ch in "([{":
            d += 1
        elif ch in ")]}":
            d -= 1
            if ch == "}" and d < 0:
                return a, j
        elif ch == ";" and d <= 0:
            return a, j + 1
    raise ValueError("no statement end")


def decl_init(s: Src, a: int, b: int, var: str, before: int) -> str:
    """ns of the initialiser of the LAST declaration `... var(init);` or `... var = init;` in code[a:before]."""
    best = None
    for m in re.finditer(r"\b(?:const\s+)?[\w:<>]+\s*&?\s+" + re.escape(var) + r"\s*(\(|=)", s.code[a:before]):
        best = m
    if best is None:
        raise AssertionError(f"no declaration of {var}")
    st, en = statement(s, a + best.end() - 1)
    raw = s.nocomm[st:en]
    head = r"(?<![\w.])" + re.escape(var) + r"\s*"
    m2 = re.search(head + r"\((.*)\)\s*;\s*$", raw, re.S) or re.search(head + r"=(.*);\s*$", raw, re.S)
    if not m2:
        raise AssertionError(f"declaration of {var} not parsed: {ns(raw)[:80]}")
    return ns(m2.group(1))


# ----------------------------------------------------------------------------------------------------------------------
# The predicates. Each takes the loaded sources and returns a list of failure strings (empty = pass).
# ----------------------------------------------------------------------------------------------------------------------
def p_D(S) -> list[str]:
    f = []
    c, dt = S["C"], S["DT"]
    fns = member_functions(c)
    params = kernel_params(dt, "appliedNetworkSlope")
    if params != ["wPi", "dpda", "a", "phi0", "iS"]:
        f.append(f"D: kernel appliedNetworkSlope parameters {params} (expected wPi, dpda, a, phi0, iS)")
        return f
    allc = calls(c, 0, len(c.code), "dtBoundKernel::appliedNetworkSlope")
    if len(allc) != 1:
        return f + [f"D: {len(allc)} calls of dtBoundKernel::appliedNetworkSlope in the .C (expected 1, the S25 bound)"]
    st, en, args = allc[0]
    if len(args) != 5:
        return f + [f"D: the call has {len(args)} arguments"]
    A = dict(zip(params, args))
    fa, fb = one_fn(c, fns, "solveBlockCoupledStep")
    if not (fa < st < fb):
        f.append("D: the call is not in solveBlockCoupledStep (the S25 bound)")
    # a: X = aField[i]; aField = Y.primitiveField(); Y(networkPressureArgument())
    m = re.fullmatch(r"(\w+)", A["a"])
    if not m:
        return f + [f"D: argument a is '{A['a']}', not a local"]
    a_init = decl_init(c, fa, fb, A["a"], st)
    m = re.fullmatch(r"(\w+)\[(\w+)\]", a_init)
    if not m:
        return f + [f"D: a = {A['a']} = '{a_init}', not a cell value of a field"]
    a_fld, idx = m.group(1), m.group(2)
    a_src = decl_init(c, fa, fb, a_fld, st)
    m = re.fullmatch(r"(\w+)\.primitiveField\(\)", a_src)
    if not m or decl_init(c, fa, fb, m.group(1), st) != "networkPressureArgument()":
        f.append(f"D: argument a ({A['a']}) is not the cell's networkPressureArgument() (got {a_src})")
    # phi0
    if not re.fullmatch(r"\w+", A["phi0"]) or decl_init(c, fa, fb, A["phi0"], st) != "skeletonVolumeFraction_":
        f.append(f"D: argument phi0 is '{A['phi0']}', not a local equal to skeletonVolumeFraction_")
    # iS: Z[idx]; Z = W.primitiveField(); W(<the force's intact-share expression>)
    m = re.fullmatch(r"(\w+)\[(\w+)\]", A["iS"])
    if not m:
        return f + [f"D: argument iS is '{A['iS']}', not a cell value of a field (intactShare() dropped?)"]
    if m.group(2) != idx:
        f.append(f"D: iS is indexed by {m.group(2)}, a by {idx}")
    z_src = decl_init(c, fa, fb, m.group(1), st)
    m2 = re.fullmatch(r"(\w+)\.primitiveField\(\)", z_src)
    w_src = decl_init(c, fa, fb, m2.group(1), st) if m2 else z_src
    na, nb = one_fn(c, fns, "networkPressureDamaged")
    mf = re.search(r"max\(p,zero\)\+(.+?)\*min\(p,zero\)", c.ns(na, nb))
    if not mf:
        f.append("D: networkPressureDamaged() no longer forms max(p, zero) + iS*min(p, zero)")
    elif w_src != mf.group(1):
        f.append(f"D: iS field is built from '{w_src}', the force weights min(p, 0) with '{mf.group(1)}'")
    # the dpda passed is formed from the same a and phi0
    if re.fullmatch(r"\w+", A["dpda"]):
        dp = decl_init(c, fa, fb, A["dpda"], st)
        if not (re.search(r"\b" + re.escape(A["a"]) + r"\b", dp) and re.search(r"\b" + re.escape(A["phi0"]) + r"\b", dp)):
            f.append(f"D: dpda ({A['dpda']}) is not formed from a ({A['a']}) and phi0 ({A['phi0']})")
    else:
        f.append(f"D: argument dpda is '{A['dpda']}', not a local")
    return f


GATE = "min(thetaIntact_,thetaNetRef_*intactShare())"


def p_B(S) -> list[str]:
    f = []
    c = S["C"]
    fns = member_functions(c)
    writers = [m.start() for m in re.finditer(r"(?<![\w.])beRelax_\s*=(?!=)", c.code)]
    if not writers:
        return ["B: no beRelax_ writer"]
    last = writers[-1]
    prev = writers[-2] if len(writers) > 1 else 0
    st, en = statement(c, last)
    m = re.fullmatch(r"beRelax_=sqr\((\w+)\)\*dimensionedScalar\(.*\);", c.ns(st, en))
    if not m:
        return [f"B: the last beRelax_ writer is not sqr(<noMemory>)*rate: {c.ns(st, en)[:80]}"]
    nm = m.group(1)
    ws = [x.start() for x in re.finditer(r"(?<![\w.])" + nm + r"\s*=(?!=)", c.code[prev:last])]
    if not ws:
        return [f"B: no assignment of {nm} between the last two beRelax_ writers"]
    a, b = statement(c, prev + ws[-1])
    rhs = c.ns(a, b)[len(nm) + 1:-1]
    want = 'max(1.0-' + GATE + '/dimensionedScalar("residualContent",dimless,residualChi_*skeletonVolumeFraction_),' \
           'dimensionedScalar("zero",dimless,0))'
    if rhs != want:
        f.append(f"B: the last beRelax_ writer's {nm} is '{rhs[:110]}', not the S27 gate")
    ra, rb = one_fn(c, fns, "beRelaxRateNow")
    if want not in c.ns(ra, rb):
        f.append("B: beRelaxRateNow() does not carry the last writer's gate operator for operator")
    return f


def p_C(S) -> list[str]:
    f = []
    k, c = S["BK"], S["C"]
    pa, pb = kernel_fn(k, "skeletonFaceCorrected")
    if k.ns(pa, pb) != "{if(!(rampWeight(c,o)>0&&rampWeight(c,n)>0)){returnfalse;}returnc.isSkel[o]&&c.isSkel[n];}":
        f.append(f"C: skeletonFaceCorrected body is {k.ns(pa, pb)}")
    sites = [m for m in re.finditer(r"skeletonFaceCorrected\s*\(", k.code) if not (pa - 200 < m.start() < pa)]
    if len(sites) != 4:
        f.append(f"C: {len(sites)} calls of skeletonFaceCorrected (expected 4)")
    aa, ab = kernel_fn(k, "assemble")
    sa, sb = kernel_fn(k, "solveStep")

    def guarded(fa, fb, args, neg):
        out = []
        for m in re.finditer(r"if\s*\(\s*(!?)\s*skeletonFaceCorrected\s*\(", k.code[fa:fb]):
            p = fa + m.end() - 1
            e = k.match_close(p)
            if ns(k.code[p + 1:e - 1]) != args or (m.group(1) == "!") != neg:
                continue
            q = e
            while k.code[q].isspace() or k.code[q] == ")":
                q += 1
            if k.code[q] != "{":
                continue
            out.append((fa + m.start(), q, k.match_close(q)))
        return out
    # assemble: interior (o, n) guards the fSigE term; boundary (P, P) the bFSigE term
    for args, term in (("c,o,n", "c.fSigE[f]"), ("c,P,P", "c.bFSigE[bf]")):
        g = guarded(aa, ab, args, False)
        if len(g) != 1 or term not in ns(k.code[g[0][1]:g[0][2]]):
            f.append(f"C: assemble has no single skeletonFaceCorrected({args}) guard around the {term} term")
        uses = [m.start() for m in re.finditer(re.escape(term), k.code[aa:ab])]
        if g and any(not (g[0][1] < aa + u < g[0][2]) for u in uses):
            f.append(f"C: assemble reads {term} outside its skeletonFaceCorrected guard")
    # solveStep: El / bEl formed, then zeroed where !skeletonFaceCorrected, then the flux reads it
    for args, el, flux in (("c,o,n", "s.El[f]", "s.F[f]"), ("c,P,P", "s.bEl[bf]", "s.bF[bf]")):
        g = guarded(sa, sb, args, True)
        if len(g) != 1 or ns(k.code[g[0][1]:g[0][2]]) != "{" + el + "=0;}":
            f.append(f"C: solveStep has no single `if (!skeletonFaceCorrected({args})) {{ {el} = 0; }}`")
            continue
        body = k.code[sa:sb]
        form = [sa + m.start() for m in re.finditer(re.escape(el) + r"\s*=(?!=)", body)
                if "fSigE" in ns(k.code[sa + m.start():statement(k, sa + m.start())[1]]).replace("bFSigE", "fSigE")]
        reads = [sa + m.start() for m in re.finditer(re.escape(flux) + r"\s*=(?!=)", body)
                 if el in ns(k.code[sa + m.start():statement(k, sa + m.start())[1]])]
        if len(form) != 1 or len(reads) != 1 or not (form[0] < g[0][0] < reads[0]):
            f.append(f"C: solveStep's {el} is not formed from fSigE, masked, then read by {flux}, in that order")
    # the .C: S32 2.2 (2026-11-17): FelB is the cell force of every site, skeletonElasticForceCell() (the Gauss sum of
    # the one face traction; S32's W1/W2 in scripts/s32_pressure_face_tests.py), no longer reconstruct(fSigmaEB). The
    # coef face force copies the UNMASKED skeletonElasticForceFlux() field; all before solveStep. S47 2.1 (design
    # 2026-12-05-S47 rev. 2): both are built from the block step's one stress evaluation, sigS31 (and its P_f, tPfS31).
    fns = member_functions(c)
    fa, fb = one_fn(c, fns, "solveBlockCoupledStep")
    felb = [(fa + m.start(), None, None) for m in re.finditer(
        r"\bconst\s+volVectorField\s+FelB\s*\(\s*\"FelB\"\s*,\s*skeletonElasticForceCell\s*\(\s*sigS31\s*,\s*tPfS31\s*\(\s*\)\s*\)\s*\)\s*;",
        c.nocomm[fa:fb])]
    if len(felb) != 1 or len(re.findall(r"\bFelB\s*\(\s*\"FelB\"", c.nocomm[fa:fb])) != 1:
        return f + ["C: FelB is not declared once as FelB(\"FelB\", skeletonElasticForceCell(sigS31, tPfS31()))"]
    src = "fSigmaEB"
    decls = [m for m in re.finditer(r"\b(const\s+)?surfaceScalarField\s+" + src + r"\s*\(", c.code[fa:fb])]
    if len(decls) != 1 or not decls[0].group(1):
        f.append(f"C: the face force {src} is not one const surfaceScalarField")
    elif decl_init(c, fa, fb, src, fb) != "skeletonElasticForceFlux(sigS31)":
        f.append(f"C: {src} = {decl_init(c, fa, fb, src, fb)}, not the unmasked skeletonElasticForceFlux(sigS31)")
    body = c.code[fa:fb]
    fsig = [fa + m.start() for m in re.finditer(r"coef\.fSigE\s*\[[^\]]*\]\s*=(?!=)", body)]
    bfsig = [fa + m.start() for m in re.finditer(r"coef\.bFSigE\s*\[[^\]]*\]\s*=(?!=)", body)]
    if not fsig or not bfsig:
        f.append("C: coef.fSigE / coef.bFSigE are not filled in solveBlockCoupledStep")
    for p in fsig + bfsig:
        rhs = c.ns(*statement(c, p)).split("=", 1)[1]
        if not re.match(re.escape(src) + r"(\[|\.boundaryField\(\))", rhs):
            f.append(f"C: coef face force filled from '{rhs[:60]}', not {src}")
    isk = [fa + m.start() for m in re.finditer(r"coef\.isSkel\s*\[[^\]]*\]\s*=(?!=)", body)]
    felx = [fa + m.start() for m in re.finditer(r"coef\.Fel[XY]\s*\[[^\]]*\]\s*=\s*FelB\b", body)]
    solves = [fa + m.start() for m in re.finditer(r"blockCoupled::solveStep\s*\(", body)]
    if not solves or not isk or len(felx) != 2:
        f.append("C: coef.isSkel / coef.FelX,Y=FelB / blockCoupled::solveStep not found")
    elif max(fsig + bfsig + isk + felx + [felb[0][0]]) > min(solves):
        f.append("C: FelB, coef.fSigE/bFSigE or coef.isSkel is filled after blockCoupled::solveStep")
    # rest-tooling 14b D3 (2026-11-17): component for component; a swap or a duplicate keeps two `= FelB` fills.
    for cmpt, get in (("X", "x"), ("Y", "y")):
        if len(re.findall(r"coef\.Fel" + cmpt + r"\s*\[\s*(\w+)\s*\]\s*=\s*FelB\s*\[\s*\1\s*\]\s*\.\s*" + get
                          + r"\s*\(\s*\)\s*;", body)) != 1:
            f.append(f"C: coef.Fel{cmpt} is not FelB's {get} component, cell for cell")
    if len(re.findall(r"coef\.Fel[XY]\s*\[[^\]]*\]\s*=(?!=)", body)) != 2:   # 14d: no later overwrite
        f.append("C: coef.FelX / coef.FelY are assigned more than once in solveBlockCoupledStep")
    return f


PAIR = {
    # bound name (limNameS25) -> its argmax-cell member (design R-E1); corroborated from the code by p_E's rate check
    "fluidCo": "s27FluidCoCell_", "elastic": "s26ElasticCell_", "be": "s26BeRateCell_",
    "beAccuracy": "s27BeAccCell_", "transient": "s27TransientCell_", "transport": "s27TransportCell_",
    "carrier": "s27CarrierCell_", "netDiff": "s25NetDiffCell_",
}
STOP = {"vSmall", "small", "great", "vGreat", "runTime", "deltaTValue", "dtBoundKernel", "beAccuracyWeightedDt",
        "transportDt", "transientDt", "transientEpsilon", "beAccuracyEpsilon_", "strictBoundPresented"}
KERNEL_E = {
    "logRatioOrNone": "{constboolhas=den>0;constdoubled=has?den:1.0;constdoublev=num/d;returnhas?v:-1.0;}",
    "refThetaRatio": "{constboolhas=theta>0;constdoublet=has?theta:1.0;constboolfits=ref<t*1e300;"
                     "constdoubled=fits?t:1.0;constdoublev=ref/d;returnhas?(fits?v:1e300):-1.0;}",
}


def init_list(s: Src, a: int, b: int, var: str) -> tuple[int, list[str]]:
    m = re.search(r"\b" + re.escape(var) + r"\s*\[\s*\d+\s*\]\s*=\s*\{", s.code[a:b])
    if not m:
        raise AssertionError(f"no array {var}")
    o = a + m.end() - 1
    return a + m.start(), split_args(s.nocomm[o + 1:s.match_close(o) - 1])


def p_E(S) -> list[str]:
    f = []
    c, h, dt = S["C"], S["H"], S["DT"]
    fns = member_functions(c)
    # the five members
    mem = re.findall(r"\blabel\s+(s27\w*Cell_)\s*;", h.code)
    if len(mem) != 5:
        f.append(f"E: {len(mem)} S27 cell members in the .H (expected 5): {mem}")
    # kernel bodies: the divisor is guarded
    for name, want in KERNEL_E.items():
        a, b = kernel_fn(dt, name)
        if dt.ns(a, b) != want:
            f.append(f"E: dtBoundKernel::{name} is not the guarded-divisor form: {dt.ns(a, b)}")
    # the print block: the member function that holds the cellsS27 array (PHASE_CLOT_DT)
    hold = [(a, b) for v in fns.values() for (_, a, b) in v if re.search(r"\bcellsS27\s*\[", c.code[a:b])]
    if len(hold) != 1:
        return f + [f"E: {len(hold)} functions hold a cellsS27 array (expected 1)"]
    ma, mb = hold[0]
    try:
        cpos, cells = init_list(c, ma, mb, "cellsS27")
        _, lims = init_list(c, ma, mb, "limS25")
        _, names = init_list(c, ma, mb, "limNameS25")
    except AssertionError as e:
        return f + [f"E: {e}"]
    cells = [ns(x) for x in cells]
    lims = [ns(x) for x in lims]
    names = [ns(x).strip('"') for x in names]
    km = re.search(r"binder indexes(.*?)dtMax", dt.text, re.S)
    korder = re.findall(r"(\d+)\s+(\w+)", re.sub(r"//", " ", km.group(1))) if km else []
    if [n for _, n in korder] != names or [int(i) for i, _ in korder] != list(range(10)):
        f.append(f"E: limNameS25 {names} differs from dtBoundKernel::minBoundCell's binder order {korder}")
    a, b = kernel_fn(dt, "minBoundCell")
    mk = re.search(r"binder>(\d+)", dt.ns(a, b))
    ncell = int(mk.group(1)) + 1 if mk else -1
    if len(cells) != 10 or len(lims) != 10:
        return f + [f"E: cellsS27 has {len(cells)} entries, limS25 {len(lims)} (expected 10)"]
    for k in range(10):
        if k >= ncell:
            if cells[k] != "label(-1)":
                f.append(f"E: cellsS27[{k}] ({names[k]}) is {cells[k]}, the kernel gives it no cell (-1)")
            continue
        want = PAIR.get(names[k])
        if cells[k] != want:
            f.append(f"E: cellsS27[{k}] is {cells[k]}, the {names[k]} bound's cell is {want}")
            continue
        # corroborate: the bound's rate source is written by the cell member's (non-constructor) writer
        lim = re.sub(r"^dtBoundKernel::strictBoundPresented\((\w+)\)$", r"\1", lims[k])
        if not re.fullmatch(r"\w+", lim):
            f.append(f"E: limS25[{k}] '{lims[k]}' not parsed")
            continue
        if not lim.endswith("_"):
            lim = decl_init(c, ma, mb, lim, cpos)
        ctor_a, ctor_b = fns["phaseClotAxisymmetricFluid"][0][1:]
        lw = [m.start() for m in re.finditer(r"(?<![\w.])" + re.escape(lim) + r"\s*=(?!=)", c.code)
              if not ctor_a < m.start() < ctor_b]
        if not lw:
            f.append(f"E: {names[k]}: no (non-constructor) writer of {lim}")
            continue
        rhs = c.ns(*statement(c, lw[-1])).split("=", 1)[1]
        rate = {t for t in re.findall(r"[A-Za-z_]\w*", re.sub(r'"[^"]*"', "", rhs))
                if t not in STOP and not t.startswith("dt")}
        cw = [m.start() for m in re.finditer(r"(?<![\w.])" + re.escape(want) + r"\s*=(?!=)", c.code)]
        cw = [p for p in cw if not ctor_a < p < ctor_b]
        ok = False
        for p in cw:
            ln = c.line(p)
            win = "\n".join(c.code.split("\n")[ln - 13:ln + 12])
            if any(re.search(r"\b" + re.escape(t) + r"\b", win) for t in rate):
                ok = True
        if not cw or not ok:
            f.append(f"E: {want} is not written beside the {names[k]} bound's rate source {sorted(rate)}")
    # minBoundCell call and the guarded reads
    mc = calls(c, ma, mb, "dtBoundKernel::minBoundCell")
    # S33 F3 (design 2026-11-18-S33 section 2.3): the label names the argmin, but minBoundCell still receives the trim
    # condition writeAlignS25 (ruling R-E1), carried in its own variable.
    if len(mc) != 1 or len(mc[0][2]) != 3 or mc[0][2][2] != "cellsS27" or mc[0][2][1] != "writeAlignS25":
        return f + ["E: dtBoundKernel::minBoundCell(binder, writeAlign, cellsS27) not found once"]
    st, en = statement(c, mc[0][0])
    mv = re.match(r"constlabel(\w+)=", c.ns(st, en))
    if not mv:
        return f + ["E: the minBoundCell result is not a const label"]
    cell = mv.group(1)
    blk_a = c.code.rfind("{", 0, cpos)
    blk_b = c.match_close(blk_a)
    rr = calls(c, blk_a, blk_b, "dtBoundKernel::refThetaRatio")
    lr = calls(c, blk_a, blk_b, "dtBoundKernel::logRatioOrNone")
    if len(rr) != 1 or rr[0][2] != [f"thetaNetRef_[{cell}]", f"thetaC_[{cell}]+thetaH_[{cell}]"]:
        f.append(f"E: minBoundRefTheta is not refThetaRatio(thetaNetRef_[{cell}], thetaC_[{cell}] + thetaH_[{cell}])")
    if len(lr) != 1 or lr[0][2] != [f"thetaIntact_[{cell}]", "residualChi_*skeletonVolumeFraction_"]:
        f.append(f"E: minBoundThetaIRC is not logRatioOrNone(thetaIntact_[{cell}], residualChi_*skeletonVolumeFraction_)")
    blk = c.code[blk_a:blk_b]
    if re.search(r"[\w\)\]]\s*/\s*[\w\(]", blk):
        f.append("E: a raw division in the PHASE_CLOT_DT S27 block (the divisor must be the kernel's guarded one)")
    gi = re.search(r"if\s*\(\s*" + cell + r"\s*>=\s*0\s*\)\s*\{", blk)
    if not gi:
        f.append(f"E: no `if ({cell} >= 0)` guard on the field reads")
    else:
        ga = blk_a + gi.end() - 1
        gb = c.match_close(ga)
        for m in re.finditer(r"\[\s*" + cell + r"\s*\]", blk):
            if not ga < blk_a + m.start() < gb:
                f.append(f"E: a field is read at [{cell}] outside the {cell} >= 0 guard")
                break
    # not persisted
    stems = [m[:-1] for m in mem]
    for m, stem in zip(mem, stems):
        if re.search(r'"' + re.escape(stem) + r'"', c.text + h.text):
            f.append(f'E: the key string "{stem}" appears in the solver (a persisted/read key)')
        for fn in ("storeRestartState", "restoreRestartState"):
            a, b = one_fn(c, fns, fn)
            if re.search(r"\b" + re.escape(m) + r"\b", c.code[a:b]):
                f.append(f"E: {m} appears in {fn}()")
        for x in re.finditer(r"\bphaseClotState_\b", c.code):
            sa, sb = statement(c, x.start())
            if re.search(r"\b" + re.escape(m) + r"\b", c.code[sa:sb]):
                f.append(f"E: {m} appears in a phaseClotState_ statement")
    for name in ("s25StateScalars", "s25StateFields"):
        for x in re.finditer(r"\b" + name + r"\s*\[\s*\]\s*=\s*\{", c.code):
            o = x.end() - 1
            keys = re.findall(r'"(\w+)"', c.nocomm[o:c.match_close(o)])
            bad = [k for k in keys if k in stems]
            if bad:
                f.append(f"E: {name} lists {bad}")
    return f


# ----------------------------------------------------------------------------------------------------------------------
# NO A: the force sites, pinned against the pre-S27 backup. The force-forming functions are pinned whole; every other
# function's statements that call one of them are pinned as a sorted list. In the three functions S27 changed by design
# (B: solveElasticStrain, beRelaxRateNow; D: solveBlockCoupledStep) the statements B and D own are excluded on both sides
# (they are checked by p_B and p_D); everything else must equal the backup.
# ----------------------------------------------------------------------------------------------------------------------
FORCE_FNS = ["networkPresence", "networkPartialPressureUndamaged", "networkPressureDamaged", "networkPartialPressure",
             "intactShare"]
# the force consumers pinned whole too: the face force fSigmaEB is formed in skeletonElasticForceFlux (a mask inside it
# would be "C before reconstruct" by another road), its cell twin and the elastic stress
WHOLE_FNS = FORCE_FNS + ["elasticStress"]
# S32 (2026-11-17): the face force and the cell force are S32's by design (the Gauss sum of one face traction; the torn
# correction on the compact pressure flux alone). Owned and checked by scripts/s32_pressure_face_tests.py W1-W4, they
# are left out here on BOTH sides (live and the pre-S27 backup).
S32_FNS = {"skeletonElasticForceFlux", "skeletonElasticForceCell"}
S27_FNS = {"solveElasticStrain", "beRelaxRateNow", "solveBlockCoupledStep"}


# S46 rev. 4 K3/K5 (design 2026-12-04-S46 section 10.2; docket 20261204-1015 report 37): under fibreNetwork the fibre's
# isotropic part P_f joins networkPartialPressure() after the damage mapping, and is the tension a torn face loses in
# correctTornFaces(). Both are owned and pinned by scripts/check_s46_fibre_network.py (P7b, P8b); these exact texts are
# removed on BOTH sides (absent in the backup), so every other law's text must still equal the pre-S27 backup.
S46_STRIP = {"whole:networkPartialPressure": 'if(skeletonLawFN_){returnvolScalarField::New("networkPartialPressure",'
                                             'networkPressureDamaged(networkPartialPressureUndamaged())'
                                             '+fibrePartialPressure());}',
             "sites:correctTornFaces": "skeletonLawFN_?fibrePartialPressure():"}


def force_sites(c: Src) -> dict[str, str]:
    fns = member_functions(c)
    out: dict[str, str] = {}
    for name in WHOLE_FNS:
        a, b = one_fn(c, fns, name)
        out["whole:" + name] = digest(c.ns(a, b).replace(S46_STRIP.get("whole:" + name, ""), ""))
    pat = re.compile(r"(?<![\w.:>])(" + "|".join(FORCE_FNS) + r")\s*\(")
    for name, defs in sorted(fns.items()):
        if name in WHOLE_FNS or name in S32_FNS:
            continue
        for i, (_, a, b) in enumerate(defs):
            sts = set()
            for m in pat.finditer(c.code, a, b):
                sts.add(statement(c, m.start()))
            txt = sorted(c.ns(x, y) for x, y in sts)
            if name in S27_FNS:
                # S27-owned: D's iS field (fed to appliedNetworkSlope) and B's noMemory gates, live and shipped forms
                txt = [t for t in txt if not re.fullmatch(r"constvolScalarField\w+\(intactShare\(\)\);", t)
                       or not _feeds_slope(c, t)]
                txt = [t for t in txt if "1.0-" + GATE + "/" not in t and "1.0-thetaNetRef_*intactShare()/" not in t]
            # S31 2.1 (F1): the wall rule's Pi_b, owned and checked by scripts/s31_patch_rule_tests.py W1
            txt = [t for t in txt if (name, t) != ("skeletonFaceStress", "constvolScalarFieldPi(networkPartialPressure());")]
            # S32 2.6: PHASE_CLOT_S31's wallPiJump reads Pi (log only; scripts/s32_pressure_face_tests.py)
            txt = [t for t in txt
                   if (name, t) != ("solveBlockCoupledStep", "constvolScalarFieldPiS31(networkPartialPressure());")]
            # S46 E11 (design 2026-12-04-S46 rev. 3 section 9 G10; rev. 4 section 10.4): the Gate 3 probe's applied edge
            # pressure (log only, printed only when cellSetProbeFile is set; pinned by scripts/check_s46_fibre_network.py P13)
            txt = [t for t in txt if (name, t) not in (
                ("writeGate3Probe", "constvolScalarFieldpNetG3(networkPartialPressure());"),)]
            txt = [t.replace(S46_STRIP.get("sites:" + name, ""), "") for t in txt]
            if txt:
                out[f"sites:{name}#{i}"] = digest("\n".join(txt))
    return out


def _feeds_slope(c: Src, decl: str) -> bool:
    v = re.match(r"constvolScalarField(\w+)\(", decl).group(1)
    cs = calls(c, 0, len(c.code), "dtBoundKernel::appliedNetworkSlope")
    if not cs:
        return False
    iS = cs[0][2][-1] if cs[0][2] else ""
    m = re.fullmatch(r"(\w+)\[\w+\]", iS)
    if not m:
        return True   # the call no longer takes a field value: p_D reports it; the declaration is still S27's own
    z = m.group(1)
    return re.search(r"\b" + re.escape(z) + r"=" + re.escape(v) + r"\.primitiveField\(\)", ns(c.code)) is not None


# Pinned from ../OpenFoam_blood_archive/solver_backups/2026-10-20_pre_S27/phaseClotAxisymmetricFluid.C (SHA256SUMS OK
# 2026-10-21) by force_sites(); main() re-derives them from that file whenever it is present.
NO_A_PINS = {
    "sites:correctPressureTwoVelocity#0": "6b5b8621e98d3130",
    "sites:correctTornFaces#0": "b8dffb26cdb5cfa8",
    "sites:recordTornWeight#0": "67317ff6410d7d73",
    "sites:ruptureOverstretchedNetwork#0": "9ebd3dbb73a92809",
    "sites:s17bForceParts#0": "8f6dc95672b69d41",
    "sites:solveBlockCoupledStep#0": "97adae4d0a5e8674",
    "sites:solvePlateletContent#0": "61d1f089ab58a832",
    "sites:writeBalanceDiagnostic#0": "a798c95b34ca3c7b",
    "whole:elasticStress": "92131b2e148d53c1",
    "whole:intactShare": "a7f06bd413943ac1",
    "whole:networkPartialPressure": "44aa894a5cb2331c",
    "whole:networkPartialPressureUndamaged": "fc3c5702791a5d25",
    "whole:networkPresence": "71a1ef7f8f77ab7f",
    "whole:networkPressureDamaged": "664253c430338e67",
}


# S-01 (deletion build 2026-11-17, docket 20261116-2040-rest-tooling 13): correctPressureTwoVelocity and s17bForceParts
# (the segregated path; momentumPressureCoupling segregated is refused in the constructor) were deleted with their
# sites. Their pins stay in NO_A_PINS, which check_pins() still re-derives from the pre-S27 backup; the live tree must
# NOT carry them (a site re-added under either name fails here as "live <digest>, pinned None").
S01_DELETED = ("sites:correctPressureTwoVelocity#0", "sites:s17bForceParts#0")


def p_noA(S) -> list[str]:
    live = force_sites(S["C"])
    pins = {k: v for k, v in NO_A_PINS.items() if k not in S01_DELETED}
    f = []
    for k in sorted(set(live) | set(pins)):
        if live.get(k) != pins.get(k):
            f.append(f"NO A: {k} differs from the pre-S27 backup (live {live.get(k)}, pinned {pins.get(k)})")
    return f


PREDICATES = [("D", p_D), ("B", p_B), ("C", p_C), ("E", p_E), ("NO A", p_noA)]


def load(app: Path) -> dict[str, Src]:
    return {k: Src((app / v).read_text()) for k, v in NAMES.items()}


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
    """the NO A pins against the backup itself (where the archive is present)."""
    bc = BACKUP / NAMES["C"]
    if not bc.is_file():
        print(f"NOTE: {BACKUP} is not present here (a clean room): the NO A pins are used as recorded")
        return []
    sums = (BACKUP / "SHA256SUMS").read_text()
    want = re.search(r"^([0-9a-f]{64})\s+\*?" + re.escape(NAMES["C"]) + r"$", sums, re.M)
    got = hashlib.sha256(bc.read_bytes()).hexdigest()
    if not want or want.group(1) != got:
        return [f"the backup {bc} does not match its SHA256SUMS"]
    derived = force_sites(Src(bc.read_text()))
    bad = [f"NO A pin {k}: recorded {NO_A_PINS.get(k)}, the backup gives {derived.get(k)}"
           for k in sorted(set(derived) | set(NO_A_PINS)) if derived.get(k) != NO_A_PINS.get(k)]
    if not bad:
        print(f"NO A pins: {len(NO_A_PINS)} re-derived from {bc} (SHA256SUMS OK): all equal")
    return bad


# ----------------------------------------------------------------------------------------------------------------------
# --self-test: verification 10's seven .C mutants (probes/ve10_mutants.py, the same replacement text), each applied once
# at a unique anchor to a scratch copy of the .C; the guard is run on the scratch copy in a subprocess and must exit 1.
# The no-op (an anchor replaced by itself) must exit 0. Each mutant must fail IN the clause it breaks (its PREDICATE line).
# ----------------------------------------------------------------------------------------------------------------------
# The anchor of M0, M7 and M7b: the appliedNetworkSlope call WITH its callee (S28's tornBoundFactor call, .C L16241,
# repeats the argument text `wPiS25, dpdaS25, aC, phi0S25, iSS27I[celli]`, so the bare arguments are not unique; fix 1 of
# S28 verification 19 D1). mutate() asserts it occurs once.
SLOPE_CALL = "appliedNetworkSlope\n            (\n                wPiS25, dpdaS25, aC, phi0S25, iSS27I[celli]"
MUTANTS = [
    ("M0 no-op", "", None, SLOPE_CALL, SLOPE_CALL),
    ("M4 C applied BEFORE reconstruct (fSigmaEB masked ahead of FelB)", "C", None,
     'const volVectorField FelB("FelB", skeletonElasticForceCell(sigS31, tPfS31()));',
     '''surfaceScalarField fSigmaEMaskedV("fSigmaEMaskedV", fSigmaEB);
    {
        scalarField& fmV = fSigmaEMaskedV.primitiveFieldRef();
        const scalarField indMV(max(thetaC_.primitiveField() + thetaH_.primitiveField(), 0.0)/skeletonVolumeFraction_);
        const labelUList& oMV = mesh.owner();
        const labelUList& nMV = mesh.neighbour();
        forAll(fmV, fV)
        {
            if (indMV[oMV[fV]] < 0.5*residualChi_ || indMV[nMV[fV]] < 0.5*residualChi_) { fmV[fV] = 0; }
        }
    }
    const volVectorField FelB("FelB", fvc::reconstruct(fSigmaEMaskedV));'''),
    ("M4b C: FelX filled from FelB's y component (rest-tooling 14b D3)", "C", None,
     "coef.FelX[i] = FelB[i].x();", "coef.FelX[i] = FelB[i].y();"),
    ("M4d C: FelX overwritten with zero after the fill (14d)", "C", None,
     "coef.FelY[i] = FelB[i].y();", "coef.FelY[i] = FelB[i].y();\n        coef.FelX[i] = 0.0;"),
    ("M4c C: FelY filled twice from FelB's x component", "C", None,
     "coef.FelY[i] = FelB[i].y();", "coef.FelY[i] = FelB[i].x();"),
    ("M6 A planted at the force (networkPresence on min(thetaIntact_, thetaNetRef_))", "NO A", "::networkPresence() const",
     """        min
        (
            thetaNetRef_
           /dimensionedScalar
            (
                "residualContent", dimless,
                residualChi_*skeletonVolumeFraction_
            ),
            dimensionedScalar("one", dimless, 1)
        )""",
     """        min
        (
            min(thetaIntact_, thetaNetRef_)
           /dimensionedScalar
            (
                "residualContent", dimless,
                residualChi_*skeletonVolumeFraction_
            ),
            dimensionedScalar("one", dimless, 1)
        )"""),
    ("M7 D: the call passes iS = 1.0", "D", None, SLOPE_CALL, SLOPE_CALL.replace("aC, phi0S25, iSS27I[celli]", "aC, phi0S25, 1.0")),
    ("M7b D: the call swaps aC and phi0S25", "D", None, SLOPE_CALL,
     SLOPE_CALL.replace("aC, phi0S25, iSS27I[celli]", "phi0S25, aC, iSS27I[celli]")),
    ("M5b E: ref/theta divided raw", "E", None,
     """dtBoundKernel::refThetaRatio
                    (
                        thetaNetRef_[minCellS27],
                        thetaC_[minCellS27] + thetaH_[minCellS27]
                    );""",
     """thetaNetRef_[minCellS27]
                      /(thetaC_[minCellS27] + thetaH_[minCellS27]);"""),
    ("M8 E: the elastic and be cells swapped in cellsS27", "E", None,
     "s27FluidCoCell_, s26ElasticCell_, s26BeRateCell_,", "s27FluidCoCell_, s26BeRateCell_, s26ElasticCell_,"),
    ("M10 E: minBoundCell loses the trim condition (S33 F3, R-E1)", "E", None,
     "int(argS25), writeAlignS25, cellsS27", "int(argS25), false, cellsS27"),
    ("M9 E: the constructor adds a persisted key", "E", None,
     "    s27TransientCell_ = -1;\n",
     "    s27TransientCell_ = -1; phaseClotState_.add(\"s27TransientCell\", 0, true);\n"),
]


def mutate(text: str, after, old: str, new: str) -> str:
    if after is None:
        if text.count(old) != 1:
            raise SystemExit(f"self-test: anchor not unique ({text.count(old)}): {old[:60]!r}")
        i = 0
    else:
        if text.count(after) != 1:
            raise SystemExit(f"self-test: 'after' anchor not unique: {after!r}")
        i = text.index(after)
        if old not in text[i:]:
            raise SystemExit(f"self-test: anchor missing after {after!r}: {old[:60]!r}")
    j = text.index(old, i)
    return text[:j] + new + text[j + len(old):]


def self_test() -> int:
    live = (APP / NAMES["C"]).read_text()
    bad = 0
    with tempfile.TemporaryDirectory(prefix="s27_wiring_") as td:
        scratch = Path(td)
        for v in NAMES.values():
            shutil.copyfile(APP / v, scratch / v)
        for name, pred, after, old, new in MUTANTS:
            (scratch / NAMES["C"]).write_text(mutate(live, after, old, new))
            r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--app", str(scratch)],
                               capture_output=True, text=True)
            want = 0 if not pred else 1
            fails = [ln for ln in r.stdout.splitlines() if ln.startswith("FAIL ")]
            # a mutant must fail, and fail in the clause it breaks (not by a parse accident elsewhere)
            ok = r.returncode == want and (want == 0 or f"PREDICATE {pred}: FAIL" in r.stdout)
            why = fails[0][5:] if fails else (r.stderr.strip().splitlines() or ["(no output)"])[-1]
            print(f"{'CAUGHT' if want and ok else 'PASSED' if ok else 'MISSED'}  exit {r.returncode}  {name}"
                  + (f"  <- {why}" if want else ""))
            bad += not ok
    print("S27 WIRING SELF-TEST " + ("PASSED" if not bad else f"FAILED ({bad})"))
    return 1 if bad else 0


def main(argv: list[str]) -> int:
    if argv[:1] == ["--self-test"]:
        return self_test()
    if argv[:1] == ["--app"] and len(argv) == 2:
        return run(Path(argv[1]))
    if argv:
        print(__doc__)
        return 2
    pin_fails = check_pins()
    for x in pin_fails:
        print("FAIL", x)
    rc = run(APP)
    rc = 1 if pin_fails else rc
    print("S27 WIRING GUARD " + ("PASSED" if rc == 0 else "FAILED"))
    return rc


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
