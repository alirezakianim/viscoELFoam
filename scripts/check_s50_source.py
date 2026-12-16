#!/usr/bin/env python3
"""S50 source guard (design research/designs/2026-12-15-S50-intact-flank-layer.md rev. 2.2 sections 5, 7, 8, 11; OI-160 D10): form G,
membership rule (iii) and the R6 convention asserted on the solver TEXT, modelled on check_s49_source.py. check_solver_source_pin.py pins the
bytes; this guard says WHAT must survive an edit. Eight properties, each a list of failures:
  1 the key: tearLayerWidth read once, by presence (no default), only in readTearLayer(), which the constructor calls once after tearGate_
  2 the refusals of section 8, all fatal at start: w finite and > 0; tearIndicatorMin; tearStretchMeasure total; no empty front/back pair
    (or a zero h_P); rule (iii)'s thr w/h_P > d_p in the exact form
  3 form G: s = w/h_P (1 with the option off); at a stretch tear only (not volumetric, not gated) the target 1 - (1 - ds)(1 - s) ONLY if
    s < 1, else today's dsLaw; today's max(ds, .) and the convex update; pendingAfter reads the same target
  4 R6: be := I at a layer event, under s < 1 and stretchTear, after the fibre was frozen (projectLS) and after the event line read e1;
    today's pI == 0 reset untouched
  5 membership (iii): tornNetworkCells and class M read the per-cell threshold; it is thr x s only under s < 1, thr itself otherwise
  6 no state: h_P and the wall flag are plain members computed once in readTearLayer(); no IOobject, no phaseClotState key
  7 the log keys: PHASE_CLOT_S50_CONFIG and the event keys s50S s50HP s50Wall s50TornAfter s50E1x s50E1y, printed only with the option on
  8 every new quotient is guarded on its denominator (w/h_P: h_P > 0 refused at start; thr/d_p: d_p > 0 by the S16 lc > lf refusal)

  python3 -B scripts/check_s50_source.py [--root R]   exit 0 = every property holds, 1 = one fails (R holds user-applications/)
  python3 -B scripts/check_s50_source.py --self-test  the no-op control passes; each mutant is refused by its own property"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
UA = "user-applications/phaseClotAxisymmetricFluid"
CLS = "Foam::solvers::phaseClotAxisymmetricFluid::"


def uniq(text, anchor, what):
    n = text.count(anchor)
    return [] if n == 1 else [f"{what}: anchor count {n} != 1: {anchor[:70]!r}"]


def func_body(C, head):
    i = C.find(head)
    if i < 0:
        return ""
    j = C.find("\n}\n", i)
    return C[i:j]


def props(C, H):
    out = {}
    rd = func_body(C, "void " + CLS + "readTearLayer()")
    # ---- 1 the key
    f = []
    if not rd: f.append("readTearLayer() not defined")
    f += uniq(C, 'found("tearLayerWidth")', "the key read by presence, once")
    f += uniq(C, 'lookup<scalar>("tearLayerWidth")', "the key's value read once (no lookupOrDefault: no default)")
    if 'lookupOrDefault<scalar>("tearLayerWidth"' in C or "lookupOrDefault<scalar>\n" in rd: f.append("tearLayerWidth has a default")
    for need in ('tearLayer_ = phaseClotProperties_.found("tearLayerWidth");', 'tearLayerWidth_ = phaseClotProperties_.lookup<scalar>("tearLayerWidth");'):
        if need not in rd: f.append("readTearLayer lacks " + need[:60])
    if "    if (!tearLayer_)\n    {\n        return;\n    }" not in rd: f.append("readTearLayer does not return at once with the key absent")
    f += uniq(C, "    readTearLayer();\n", "the constructor call")
    i_gate, i_call = C.find('tearGate_ = phaseClotProperties_.found("tearIndicatorMin");'), C.find("    readTearLayer();\n")
    if not 0 < i_gate < i_call: f.append("readTearLayer() is not called after tearGate_ is set")
    out["1 the key: read once by presence, no default, in readTearLayer()"] = f
    # ---- 2 refusals
    f = []
    for need, what in (("if (!std::isfinite(tearLayerWidth_) || !(tearLayerWidth_ > 0))", "w finite and > 0"),
                       ("    if (tearGate_)\n    {\n        FatalErrorInFunction", "tearIndicatorMin"),
                       ("    if (tearTotal_)\n    {\n        FatalErrorInFunction", "tearStretchMeasure total"),
                       ("if (!isA<emptyPolyPatch>(pp))", "the empty patches only"),
                       ("if (nEmptyS50[celli] != 2 || !(hP > 0))", "one empty front/back pair of non-zero area"),
                       ("if (s < 1 && !(thrS50*s > dpS50))", "rule (iii): thr w/h_P > d_p, exact form"),
                       ("const scalar thrS50 = damagePartitionKernel::tornThreshold(dpS50);", "the threshold the torn set uses"),
                       ("const scalar dpS50 = progressiveDamageCeiling();", "d_p from the law")):
        if need not in rd: f.append("refusal missing: " + what)
    if rd.count("exit(FatalError)") != 5: f.append(f"readTearLayer holds {rd.count('exit(FatalError)')} fatal exits, the design 5")
    out["2 the refusals of section 8, fatal at start"] = f
    # ---- 3 form G
    f = []
    for need, what in (("const scalar sLayer =\n                tl.stretchTear && !volTear && !tearGated\n              ? tearLayerShare(celli) : 1.0;", "s at a stretch tear only"),
                       ("const scalar dsLawL =\n                sLayer < 1 ? 1.0 - (1.0 - ds)*(1.0 - sLayer) : dsLaw;", "the target 1 - (1 - ds)(1 - s) under s < 1"),
                       ("const scalar dsNew = tearGated ? ds : max(ds, dsLawL);", "today's max(ds, .)"),
                       ("pendingAfter = max(pendingAfter, max(ds, dsLawL) - dAfter);", "pendingAfter on the same target"),
                       ("const scalar dsLaw = tl.dsLaw;", "today's dsLaw untouched")):
        f += uniq(C, need, "form G: " + what)
    sh = func_body(C, "Foam::scalar " + CLS + "tearLayerShare(")
    if "return tearLayer_ ? tearLayerWidth_/tearLayerHP_[celli] : 1.0;" not in sh: f.append("tearLayerShare is not w/h_P with 1 off")
    if "dsNew = tearGated ? ds : max(ds, dsLaw);" in C: f.append("today's dsNew line still present beside the layer law")
    out["3 form G: s = w/h_P, the convex target only if s < 1"] = f
    # ---- 4 R6
    f = []
    rp = func_body(C, "void " + CLS + "ruptureOverstretchedNetwork()")
    a = "                    if (sLayer < 1 && stretchTear)\n                    {\n                        bI[celli] = symmTensor::I;\n                    }\n"
    f += uniq(rp, a, "R6: be := I at a layer event")
    f += uniq(rp, "                    if (pI[celli] == 0)\n                    {\n                        bI[celli] = symmTensor::I;\n                        ++nReset;\n                    }\n", "today's empty-cell reset")
    i_pls, i_ev, i_e1, i_r6 = rp.find("fibreReleaseKernel::projectLS(BmixA, nPrev);"), rp.find('"PHASE_CLOT_S23_EVENT time="'), rp.find('" s50E1x="'), rp.find(a)
    if not 0 < i_pls < i_ev < i_e1 < i_r6: f.append("R6 order: fibre frozen < event line < e1 read < be := I violated")
    if "NAMED" not in rp[max(0, i_r6 - 700):i_r6] or "CONVENTION" not in rp[max(0, i_r6 - 700):i_r6]: f.append("R6 is not stated as a named convention in its comment")
    out["4 R6: be := I after the fibre is frozen, a named convention"] = f
    # ---- 5 membership (iii)
    f = []
    th = func_body(C, "Foam::scalar " + CLS + "tearLayerThreshold(")
    for need in ("const scalar s = tearLayerShare(celli);", "if (s < 1)\n        {\n            return thr*s;\n        }", "    return thr;"):
        if need not in th: f.append("tearLayerThreshold lacks " + need[:40].replace("\n", " "))
    tn = func_body(C, "Foam::label " + CLS + "tornNetworkCells(")
    if "isSkelC, ds, tearLayerThreshold(celli, thrT)" not in tn: f.append("tornNetworkCells does not read the per-cell threshold")
    f += uniq(C, "dsL[i] > dpL && dsL[i] < tearLayerThreshold(i, thrL)", "class M reads the per-cell threshold")
    if "tornMember(isSkelC, ds, thrT)" in C: f.append("today's global threshold still read in tornNetworkCells")
    out["5 membership (iii): the per-cell threshold in tornNetworkCells and class M"] = f
    # ---- 6 no state
    f = []
    for m in ("bool tearLayer_;", "scalar tearLayerWidth_;", "scalarField tearLayerHP_;", "boolList tearLayerWall_;"):
        f += uniq(H, m, "member")
    if C.count("tearLayerHP_[celli] = hP;") != 1 or C.count("tearLayerHP_.setSize(nC);") != 1: f.append("h_P is not written once, in readTearLayer")
    # report 43/45 F1: the VALUE of h_P = sqrt(A_P), A_P the mean of the cell's two empty-face areas (design sec. 5; report 42 F2). sqrt(aSum) (x 1.414) or the area itself would move s = w/h_P silently
    for need, what in (("            aSumS50[fcS50[i]] += magAf[pp.start() + i];\n", "A summed over the empty faces of the cell, from the patch's own face index"),
                       ("        const scalar hP = std::sqrt(0.5*aSumS50[celli]);\n", "h_P = sqrt(the mean of the pair's areas)")):
        if rd.count(need) != 1: f.append("h_P value: " + what + " not found exactly once")
    if "tearLayerHP_[" in C.replace(rd, "").replace("tearLayerHP_[celli]", "", 2): f.append("h_P written or read outside readTearLayer/tearLayerShare/the event line")
    rs = func_body(C, "void " + CLS + "restoreRestartState()")
    if "tearLayer" in rs or 'IOobject\n        (\n            "tearLayer' in C: f.append("a tearLayer state key or field")
    out["6 no state: h_P computed once, no field, no state key"] = f
    # ---- 7 log keys
    f = []
    for need in ('"PHASE_CLOT_S50_CONFIG tearLayerWidth="', '" form=G membership=iii beAtLayerEvent=identityConvention"', '" cellsShareBelowOne="',
                 '" hPMin="', '" hPMax="', '" sMin="', '" sMax="', '" tornThresholdMin="', '"todayInEveryCell"',
                 '" s50S="', '" s50HP="', '" s50Wall="', '" s50TornAfter="', '" s50E1x="', '" s50E1y="'):
        if need not in C: f.append("missing log literal " + need)
    i_on = rp.find("                        if (tearLayer_)\n                        {\n                            const symmTensor& beS50 = bI[celli];")
    if not 0 < i_on < i_e1: f.append("the event keys are not printed under `if (tearLayer_)`")
    out["7 the log keys, option on only"] = f
    # ---- 8 quotients
    f = []
    if "!(hP > 0)" not in rd: f.append("h_P > 0 not refused before w/h_P is formed")
    i_hp, i_use = rd.find("if (nEmptyS50[celli] != 2 || !(hP > 0))"), rd.find("const scalar s = tearLayerShare(celli);")
    if not 0 < i_hp < i_use: f.append("w/h_P formed before h_P > 0 is refused")
    out["8 every new quotient is guarded on its denominator"] = f
    return out


# (name, file, anchor (exactly once), replacement, the head of the property that must refuse it)
MUTANTS = [
 ("key given a default", "C", 'tearLayerWidth_ = phaseClotProperties_.lookup<scalar>("tearLayerWidth");', 'tearLayerWidth_ = phaseClotProperties_.lookupOrDefault<scalar>("tearLayerWidth", 4.2e-7);', "1 "),
 ("constructor call removed", "C", "    readTearLayer();\n", "\n", "1 "),
 ("w <= 0 accepted", "C", "if (!std::isfinite(tearLayerWidth_) || !(tearLayerWidth_ > 0))", "if (!std::isfinite(tearLayerWidth_))", "2 "),
 ("wedge accepted", "C", "if (nEmptyS50[celli] != 2 || !(hP > 0))", "if (!(hP > 0))", "2 "),
 ("rule (iii) refusal rounded to a floor", "C", "if (s < 1 && !(thrS50*s > dpS50))", "if (s < 1 && s < 0.2445)", "2 "),
 ("additive form d* + s", "C", "sLayer < 1 ? 1.0 - (1.0 - ds)*(1.0 - sLayer) : dsLaw;", "sLayer < 1 ? min(1.0, ds + sLayer) : dsLaw;", "3 "),
 ("layer law on volumetric events too", "C", "                tl.stretchTear && !volTear && !tearGated\n", "                !tearGated\n", "3 "),
 ("share not w/h_P", "C", "return tearLayer_ ? tearLayerWidth_/tearLayerHP_[celli] : 1.0;", "return tearLayer_ ? tearLayerWidth_/sqr(tearLayerHP_[celli]) : 1.0;", "3 "),
 ("R6 removed (be kept: a per-step re-fire)", "C", "                    if (sLayer < 1 && stretchTear)\n                    {\n                        bI[celli] = symmTensor::I;\n                    }\n", "", "4 "),
 ("R6 before the fibre is frozen", "C", "                    if (pI[celli] == 0)\n                    {\n                        bI[celli] = symmTensor::I;\n                        ++nReset;\n                    }\n", "                    if (pI[celli] == 0 || (sLayer < 1 && stretchTear))\n                    {\n                        bI[celli] = symmTensor::I;\n                        ++nReset;\n                    }\n", "4 "),
 ("membership (i) kept under the option", "C", "isSkelC, ds, tearLayerThreshold(celli, thrT)", "isSkelC, ds, thrT", "5 "),
 ("class M on the global threshold", "C", "dsL[i] > dpL && dsL[i] < tearLayerThreshold(i, thrL)", "dsL[i] > dpL && dsL[i] < thrL", "5 "),
 ("threshold scaled where s >= 1", "C", "        if (s < 1)\n        {\n            return thr*s;\n        }", "        {\n            return thr*min(s, scalar(1));\n        }", "5 "),
 ("h_P stored as a state field", "H", "scalarField tearLayerHP_;", "volScalarField tearLayerHP_;", "6 "),
 ("event key renamed", "C", '" s50TornAfter="', '" s50Member="', "7 "),
 ("event keys printed with the option off", "C", "                        if (tearLayer_)\n                        {\n                            const symmTensor& beS50 = bI[celli];", "                        {\n                            const symmTensor& beS50 = bI[celli];", "7 "),
 ("h_P > 0 not refused", "C", "if (nEmptyS50[celli] != 2 || !(hP > 0))", "if (nEmptyS50[celli] != 2)", "2 "),
 ("h_P from the pair's sum, not its mean (x 1.414)", "C", "const scalar hP = std::sqrt(0.5*aSumS50[celli]);", "const scalar hP = std::sqrt(aSumS50[celli]);", "6 "),
 ("h_P the area, not its root", "C", "const scalar hP = std::sqrt(0.5*aSumS50[celli]);", "const scalar hP = 0.5*aSumS50[celli];", "6 "),
 ("h_P from the wrong face's area", "C", "aSumS50[fcS50[i]] += magAf[pp.start() + i];", "aSumS50[fcS50[i]] += magAf[i];", "6 "),
]


def self_test(C, H):
    bad = 0
    ctl = C.replace("// S50 form G (design 2026-12-15-S50 section 5; D10): at a", "// S50 form G  (design 2026-12-15-S50 section 5; D10): at a")
    got = [k for k, f in props(ctl, H).items() if f]
    ok = ctl != C and not got
    print(("PASS " if ok else "FAIL ") + f"control (a no-op comment edit holds every property){'' if ok else ': ' + str(got)}")
    bad += not ok
    for name, which, old, new, target in MUTANTS:
        src = C if which == "C" else H
        n = src.count(old)
        mut = src.replace(old, new)
        hit = [f[0] for k, f in props(mut if which == "C" else C, mut if which == "H" else H).items() if f and k.startswith(target)]
        ok = n == 1 and bool(hit)
        print(("PASS " if ok else "FAIL ") + f"mutant `{name}` is refused by property {target.strip()}" + (f": {hit[0][:90]}" if ok else f": anchors {n}, NOT REFUSED there"))
        bad += not ok
    print("check_s50_source self-test:", f"FAILED ({bad})" if bad else f"the control passes, {len(MUTANTS)} mutants refused, each by its own property")
    return 1 if bad else 0


def main():
    args = sys.argv[1:]
    root = Path(args[args.index("--root") + 1]) if "--root" in args else ROOT
    C = (root / UA / "phaseClotAxisymmetricFluid.C").read_text(); H = (root / UA / "phaseClotAxisymmetricFluid.H").read_text()
    if "--self-test" in args:
        return self_test(C, H)
    bad = 0
    for name, f in props(C, H).items():
        print(("FAIL " if f else "ok   ") + name)
        for x in f: print("      " + x)
        bad += bool(f)
    print("GUARD S50 SOURCE", "FAILED" if bad else "PASSED (8 properties)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
