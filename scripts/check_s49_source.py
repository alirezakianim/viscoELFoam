#!/usr/bin/env python3
"""S49 source guard (design 2026-12-15-S49-planar-pending-fibre.md sections 5, 8, 11; docket 20261214-1228-q-oi157-stability, verification
report 20 defect D3, adopted from its scratch guard_s49_source.py): the design's properties of F-A, F-B and F-C asserted on the solver TEXT.
check_solver_source_pin.py pins the bytes and is re-pinned with every edit, and no kernel test reads the .C; this guard says WHAT must survive
an edit. Seven properties, each a list of failures:
  1 F-A call: once, after the scaled tensor solve, with thetaPendingB's own solver entry
  2 F-A header: lower/upper/diag/source/internalCoeffs/boundaryCoeffs of column c copied, solved, written back to column c
    (internalCoeffs is the operator: the cluster bit gate pendingFibreBitGate cannot see a twin-column read of it, only this text pin can)
  3 F-B: the planar rule at the rotation's gradient read, by validComponents, zeroing the entry
  4 F-B only there: the gradient construction and its pinned copy carry no rule and are the pre-S49 text (GRAD_PINS)
  5 no new dictionary / fvSolution key: the .C's dictionary-access lines are the pre-S49 ones (KEY_CENSUS); none in the header
  6 F-C: the log keys, the call in postSolve, the running maximum of lE
  7 F-C: every new quotient is guarded on its denominator
GRAD_PINS and KEY_CENSUS replace the scratch guard's diff against ../OpenFoam_blood_archive/s49_pre_build_20261215/ (the archive is not shipped):
they were taken from the live .C and are equal on that pre-build .C (sha256 aaea5a50...; docket report 21). A later stage that adds a key or
edits near the gradient construction re-pins them here, after showing its own lines are the only change.

  python3 -B scripts/check_s49_source.py [--root R]   exit 0 = every property holds, 1 = one fails (R holds user-applications/)
  python3 -B scripts/check_s49_source.py --self-test  the no-op control passes; each of 21 mutants (one anchor each; verification 20's 20 and the twin-column internalCoeffs read) is refused by its own property"""
import hashlib, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
UA = "user-applications/phaseClotAxisymmetricFluid"
GRAD_HEADS = ("tGradVs = fv::gaussGrad<vector>::gradf(VsfFlux", "return fv::gaussGrad<vector>::gradf(vsFaceFluxS26")
GRAD_PINS = ("ea634013e734372b2f86399320b68f6ede32bb2cd64eb7a894a4a6ee7bad3273", "77a3dcbc0c870a313bcbfee4c4bd0f25edcbb2758b0c0c698b53b3123880ff35")      # sha256 of the 900 characters before each head and the 400 from it
KEY_RE = r"lookup|readIfPresent|\.found\(|subDict|solverDict\(\""
KEY_CENSUS = (151, "6a634ce35a7f76112d15ad00d3798c1e3881a9e92d20abdfcd457a00fb06a9c1")      # S50 re-pin (design 2026-12-15-S50 section 11; report 42): +2 lines, tearLayer_ = ...found("tearLayerWidth") and its lookup<scalar>; was (149, e312fbc09cf4...)            # (lines of the .C that match KEY_RE, sha256 of them stripped and joined by newlines)
sha = lambda s: hashlib.sha256(s.encode()).hexdigest()


def grad_pins(C):
    return tuple(sha(C[C.index(h) - 900:C.index(h) + 400]) for h in GRAD_HEADS)


def key_census(C):
    lines = [l.strip() for l in C.splitlines() if re.search(KEY_RE, l)]
    return (len(lines), sha("\n".join(lines)))


def uniq(text, anchor, what):
    n = text.count(anchor)
    return [] if n == 1 else [f"{what}: anchor count {n} != 1: {anchor[:60]!r}"]


def func_body(C, head):
    i = C.index(head)
    j = C.index("\n}\n", i)
    return C[i:j]


def props(C, H):
    out = {}
    # ---- F-A in the solver
    f = []
    a = "thetaPendingBEqn.solve();\n            thetaPendingB_.correctBoundaryConditions();\n            // S49 F-A"
    f += uniq(C, a, "F-A call follows thetaPendingBEqn.solve()+correctBC")
    f += uniq(C, "skippedComponentSolve::solve", "F-A: exactly one call site")
    k = C.find("skippedComponentSolve::solve")
    seg = C[k:k + 520]
    for need in ("thetaPendingBEqn,", "thetaPendingB_,", "mesh_.solution().solverDict",
                 "thetaPendingB_.select", "!mesh_.schemes().steady()", "solutionControl::finalIteration(mesh_)"):
        if need not in seg: f.append(f"F-A call lacks {need}")
    i_scale = C.find("scaleToFieldUnits(thetaPendingBEqn);"); i_solve = C.find("thetaPendingBEqn.solve();")
    if not (0 < i_scale < i_solve < k): f.append("F-A order: scale < tensor solve < skipped solve violated")
    out["F-A call: once, after the scaled tensor solve, thetaPendingB's own solver entry"] = f
    # ---- F-A header
    f = []
    for need, what in (
        ("if (solved[c] != -1)\n        {\n            continue;", "skips the components the tensor solve solved"),
        ("skippedEqn.lower() = ceqn.lower();", "lower"), ("skippedEqn.upper() = ceqn.upper();", "upper"),
        ("skippedEqn.diag() = ceqn.diag();", "diag"),
        ("skippedEqn.source() = ceqn.source().component(c);", "source column c"),
        ("skippedEqn.internalCoeffs()[patchi] =\n                eqn.internalCoeffs()[patchi].component(c);", "internalCoeffs column c"),
        ("skippedEqn.boundaryCoeffs()[patchi] =\n                eqn.boundaryCoeffs()[patchi].component(c);", "boundaryCoeffs column c"),
        ("skippedEqn.solve(controls);", "the extra solve"),
        ("psi.primitiveFieldRef().replace(c, psiC.primitiveField());", "write back to column c"),
        ("psi.component(c)", "start value is psi's column c"),
        ("mesh.validComponents<symmTensor>()", "mesh's own validComponents"),
    ):
        f += uniq(H, need, "header: " + what)
    out["F-A header: copy lower/upper/diag/source/internalCoeffs/boundaryCoeffs of column c, solve, replace column c"] = f
    # ---- F-B
    f = []
    body = func_body(C, "void Foam::solvers::phaseClotAxisymmetricFluid::rotatePendingFibres")
    f += uniq(body, "mesh_.validComponents<tensor>()", "F-B: validComponents in rotation")
    f += uniq(body, "if (solvedL[c] == -1)", "F-B: rule condition")
    f += uniq(body, "g[c] = 0;", "F-B: zeroing")
    f += uniq(body, "tensor g(gI[celli]);", "F-B: copy of the gradient")
    if "const tensor& g = gI[celli];" in body: f.append("F-B: old by-reference g still present")
    if not re.search(r"\{g\.xx\(\), g\.yx\(\), g\.zx\(\)\}", body): f.append("F-B: L initialiser changed")
    out["F-B: planar rule at the rotation's gradient read, by validComponents, zeroing the entry"] = f
    f = []
    for head in GRAD_HEADS:
        i = C.index(head)
        win = C[i - 600:i + 600]
        if "validComponents" in win or "solvedL" in win: f.append(f"F-B leaked into the gradient construction near {head[:30]}")
    for head, got, want in zip(GRAD_HEADS, grad_pins(C), GRAD_PINS):
        if got != want: f.append(f"gradient construction text differs from the pre-S49 text near {head[:30]}: sha256 {got[:12]} != pinned {want[:12]}")
    out["F-B only there: the gradient construction and its pinned copy are unchanged"] = f
    # ---- no new dictionary keys
    f = []
    if key_census(C) != KEY_CENSUS:
        f.append(f"dictionary-access lines of the .C: {key_census(C)[0]} lines, sha256 {key_census(C)[1][:12]}; pinned {KEY_CENSUS[0]}, {KEY_CENSUS[1][:12]} "
                 "(a key was added, removed or edited)")
    for l in H.splitlines():
        if re.search(r"lookup|readIfPresent|\.found\(|subDict", l): f.append("header dictionary access: " + l.strip()[:80])
    out["no new dictionary / fvSolution key"] = f
    # ---- F-C keys
    f = []
    for need in ('"PHASE_CLOT_S49 step="', '" eventStretchMax="', '" carrierCells="', '" maxLfCarrier="', '" contentCells="',
                 '" maxLfContent="', '" momentPerTaut="', '" tiltCells="', '" tiltMaxBefore="', '" tiltMaxAfter="', '" gGlob="',
                 '"PHASE_CLOT_S49_MESH internalFaces="', '" sfzNonZeroFaces="', '" maxSfzOverSf="',
                 '"PHASE_CLOT_S49_DISCARDED step="', '" discardedComponents="', '" gradVsXZ="', '" gradVsYZ="', '" gradVsZX="', '" gradVsZY="'):
        if need not in C: f.append("missing log literal " + need)
    f += uniq(C, "    reportPendingFibreBound();\n", "F-C: call in postSolve")
    f += uniq(C, "s49EventStretchMax_ = max(s49EventStretchMax_, eventLES49);", "F-C: running maximum of lE")
    f += uniq(C, "eventLES49 = max(eventLES49, lE);", "F-C: lE at the transfer")
    out["F-C: the log keys, the call in postSolve, the running maximum of lE"] = f
    # ---- G-glob guards on the quotients
    f = []
    f += uniq(C, "if (t0 >= readMinS49 && t1 >= readMinS49)", "G-glob population guard on the denominators")
    f += uniq(C, "if (taut > 0) { Info<< moment/taut; }", "momentPerTaut denominator guard")
    f += uniq(C, "if (!(s49TiltBefore_ > 0))", "gGlob zero-denominator guard")
    f += uniq(C, "s49TiltBefore_ >= 1 || s49TiltAfter_ <= vGreat*s49TiltBefore_", "gGlob overflow guard")
    out["F-C: every new quotient is guarded on its denominator"] = f
    return out


# (name, file, the anchor (exactly once in that file), its replacement, the head of the property that must refuse it): verification 20's mutants
MUTANTS = [
 ("F-A call removed", "C", "            skippedComponentSolve::solve\n            (\n                thetaPendingBEqn,", "            // (\n            //skippedComponentSolve:: solve\n            (\n                thetaPendingBEqn,", "F-A call"),
 ("F-A wrong dictionary (Final fixed)", "C", "                thetaPendingB_,\n                mesh_.solution().solverDict\n                (\n                    thetaPendingB_.select\n                    (\n                        !mesh_.schemes().steady()\n                     && solutionControl::finalIteration(mesh_)\n                    )\n                )", "                thetaPendingB_,\n                mesh_.solution().solverDict(\"thetaPendingBFinal\")", "F-A call"),
 ("F-A header: extra solves removed", "H", "skippedEqn.solve(controls);", "(void)controls;", "F-A header"),
 ("F-A header: source from the wrong column", "H", "ceqn.source().component(c);", "ceqn.source().component(0);", "F-A header"),
 ("F-A header: replace into the wrong column", "H", "replace(c, psiC.primitiveField())", "replace(0, psiC.primitiveField())", "F-A header"),
 ("F-A header: start value from the wrong column", "H", "psi.component(c)", "psi.component(0)", "F-A header"),
 ("F-A header: lower copied from upper", "H", "skippedEqn.lower() = ceqn.lower();", "skippedEqn.lower() = ceqn.upper();", "F-A header"),
 ("F-A header: diag not copied", "H", "        skippedEqn.diag() = ceqn.diag();\n", "", "F-A header"),
 ("F-A header: internalCoeffs from the twin's column", "H", "eqn.internalCoeffs()[patchi].component(c);", "eqn.internalCoeffs()[patchi].component(c == 2 ? 0 : 3);", "F-A header"),
 ("F-A header: boundaryCoeffs from col 0", "H", "eqn.boundaryCoeffs()[patchi].component(c);", "eqn.boundaryCoeffs()[patchi].component(0);", "F-A header"),
 ("F-A header: solves the components the tensor solve already solved", "H", "if (solved[c] != -1)", "if (solved[c] == -1)", "F-A header"),
 ("F-B zeroing removed", "C", "                g[c] = 0;\n", "", "F-B: planar rule"),
 ("F-B condition inverted", "C", "if (solvedL[c] == -1)\n            {\n                discardedL", "if (solvedL[c] != -1)\n            {\n                discardedL", "F-B: planar rule"),
 ("F-B gradient copy back to reference", "C", "        tensor g(gI[celli]);", "        const tensor& g = gI[celli];", "F-B: planar rule"),
 ("F-B moved into the gradient construction", "C", "            tGradVs = fv::gaussGrad<vector>::gradf(VsfFlux, \"gradVsflux\");", "            tGradVs = fv::gaussGrad<vector>::gradf(VsfFlux, \"gradVsflux\");\n            { const pTraits<tensor>::labelType solvedL(mesh_.validComponents<tensor>()); }", "F-B only there"),
 ("new dictionary key read", "C", "            skippedComponentSolve::solve\n", "            (void) mesh_.solution().solverDict(\"x\").lookupOrDefault<scalar>(\"k\", 1);\n            skippedComponentSolve::solve\n", "no new dictionary"),
 ("F-C key renamed", "C", "\" eventStretchMax=\"", "\" eventStretchMx=\"", "F-C: the log keys"),
 ("F-C running max reset each step", "C", "s49EventStretchMax_ = max(s49EventStretchMax_, eventLES49);", "s49EventStretchMax_ = eventLES49;", "F-C: the log keys"),
 ("F-C G-glob denominator guard removed", "C", "if (t0 >= readMinS49 && t1 >= readMinS49)", "if (true)", "F-C: every new quotient"),
 ("F-C momentPerTaut guard removed", "C", "if (taut > 0) { Info<< moment/taut; }", "{ Info<< moment/taut; }", "F-C: every new quotient"),
 ("F-C call removed from postSolve", "C", "    reportPendingFibreBound();\n", "", "F-C: the log keys"),
]


def self_test(C, H):
    bad = 0
    got = [k for k, f in props(C.replace("// S49 F-B (design", "// S49 F-B  (design"), H).items() if f]
    ok = C.count("// S49 F-B (design") == 1 and not got
    print(("PASS " if ok else "FAIL ") + f"control (a no-op comment edit holds every property){'' if ok else ': ' + str(got)}")
    bad += not ok
    for name, which, old, new, target in MUTANTS:
        src = C if which == "C" else H
        n = src.count(old)
        mut = src.replace(old, new)
        hit = [f[0] for k, f in props(mut if which == "C" else C, mut if which == "H" else H).items() if f and k.startswith(target)]
        ok = n == 1 and bool(hit)
        print(("PASS " if ok else "FAIL ") + f"mutant `{name}` is refused by `{target}`" + (f": {hit[0][:90]}" if ok else f": anchors {n}, NOT REFUSED there"))
        bad += not ok
    print("check_s49_source self-test:", f"FAILED ({bad})" if bad else f"the control passes, {len(MUTANTS)} mutants refused, each by its own property")
    return 1 if bad else 0


def main():
    args = sys.argv[1:]
    root = Path(args[args.index("--root") + 1]) if "--root" in args else ROOT
    C = (root / UA / "phaseClotAxisymmetricFluid.C").read_text(); H = (root / UA / "skippedComponentSolve.H").read_text()
    if "--self-test" in args:
        return self_test(C, H)
    bad = 0
    for name, f in props(C, H).items():
        print(("FAIL " if f else "ok   ") + name)
        for x in f: print("      " + x)
        bad += bool(f)
    print("GUARD S49 SOURCE", "FAILED" if bad else "PASSED (7 properties)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
