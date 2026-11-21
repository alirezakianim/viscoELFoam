#!/usr/bin/env python3
"""S34 choice B (design research/designs/2026-11-19-S34-content-passengers-and-realistic-damage.md rev. 3, sections
2.3 and 6 item 3; docket 20261119-1256-realistic-cohesion-series DECISIONS D1 and D5; report 16): the phase field's
driver is Hc = max(H - chi G w_c, 0). Pins the solver text that the kernel test (check_s34_kernel_tests.py, which
tests skeletonLawKernel::damageEnergy and thresholdedDriver with their mutations H6-H9) cannot see:

  D1 solveDamage's Dg equation reads Hc in BOTH places (coefficient and source), never H; Hc is built cell by cell
     and patch by patch by thresholdedDriver(H, chi G, w_c) with w_c = damageThresholdEnergy();
  D2 the driver's isochoric energy goes through ONE function, damageIsochoricEnergy, for both laws (no second
     neo-Hookean field formula, no law branch left in solveDamage), into psiPlusRaw = vol + G Wiso;
  D3 damageThresholdEnergy calls that function at the incompressible uniaxial be = diag(lc^2, 1/lc, 1/lc) of the
     rupture stretch lc = networkCriticalStretch_, with the driver's J = sqrt(det be);
  D4 damageIsochoricEnergy calls skeletonLawKernel::damageEnergy with the active law's flag and table and refuses
     a non-SPD be under LT (FatalError);
  D5 PHASE_CLOT_S34_CONFIG prints the stretch and w_c;
  D6 (DECISIONS D6, report 19) the Hc = 0 instrument: the Dg solve takes fvMatrix::solve()'s own dictionary, held as
     dgSolverDict; after the solve and before the clip, Dg_P - max over face neighbours (internal faces, coupled
     patches' other side, fixed values; never a zeroGradient/wedge/empty face) is tested in each Hc = 0 cell by
     skeletonLawKernel::hcZeroAboveNeighbours at that dictionary's tolerance; PHASE_CLOT_S34_HC_DG prints
     hcZeroCells, hcZeroDgAbove, hcZeroDgMaxExcess, dgTolerance.
     S36 form (design 2026-11-21-S36 sections 3, 7, 8; DECISIONS D5, D6): the Dg equation's Laplacian is the uncorrected
     Gauss call fvmLaplacianUncorrected(linear(Gc ell) magSf, nonOrthDeltaCoeffs, Dg) (no fvm::laplacian, no dictionary
     entry); the instrument's tolerance is the cell's own tau_P = skeletonLawKernel::hcGateTolerance(|r_P|, D_P, maxN,
     Gc V_P/ell) from the solved matrix's residual and diagonal (never the dictionary, never the source), and the line
     appends hcGateTolerance = max tau_P and hcZeroSourceMax = max |source| over the Hc = 0 cells;
  D7 (S36, D6) the Dg solver dictionary's tolerance above 1e-12 or a nonzero relTol is a FatalError, read before the solve;
  D5 also pins the S36 echo token damageLaplacian=GaussLinearUncorrected.

  A  assess_case's S34 choice-B gates (report 17), on synthesised logs (the fixtures dry_run.py's s34b_damage_contract runs):
     G-S34-WC the config echo against w_c recomputed from the case's dictionary (NH closed form, LT by Simpson), G-S34-TEAR no
     stretch-branch event below the rupture stretch (volumetric events counted apart), the event-key sort reported and not gated,
     both ANDed into admissible (assess_child and the Y path through s262_child). Planted defects in assess_case.py SEEN to fail.

Each predicate holds on the live text and fails on its planted defect. Exit 0 iff all hold.
"""
import importlib.util
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOLVER = ROOT / "user-applications/phaseClotAxisymmetricFluid/phaseClotAxisymmetricFluid.C"
ASSESS = ROOT / "cases/AM2020_planar_mural_detachment/scripts/assess_case.py"


def flat(t: str) -> str:
    return re.sub(r"\s+", "", re.sub(r"//[^\n]*|/\*.*?\*/", "", t, flags=re.S))


def body(src: str, name: str) -> str:
    m = re.search(r"^(?:void )?Foam::solvers::phaseClotAxisymmetricFluid::" + name + r"\b", src, re.M)
    if not m:
        return ""
    j = src.find("\n}\n", m.start())
    return flat(src[m.start():j])


WC = "constscalarwcS34=damageThresholdEnergy();"
HC_ALIAS = ("scalarField&hcI=Hc.primitiveFieldRef();constscalarField&hI=H_.primitiveField();"
            "constscalarField&cI=chiDamage.primitiveField();constscalarField&gI=GField_.primitiveField();")
HC_CELL = "hcI[celli]=skeletonLawKernel::thresholdedDriver(hI[celli],cI[celli]*gI[celli],wcS34);"
HC_PATCH = ("constscalarField&hP=H_.boundaryField()[patchi];constscalarField&cP=chiDamage.boundaryField()[patchi];"
            "constscalarField&gP=GField_.boundaryField()[patchi];forAll(hcB[patchi],facei){hcB[patchi][facei]="
            "skeletonLawKernel::thresholdedDriver(hP[facei],cP[facei]*gP[facei],wcS34);")
COEFF = "constvolScalarFieldcoeff(GcField_/ell_+2.0*Hc);"
EQN = ('constsurfaceScalarFielddgGammaMagSf("dgGammaMagSf",linear<scalar>(mesh_).interpolate(GcField_*ell_)*mesh_.magSf());'
       "fvScalarMatrixDgEqn(fvm::Sp(coeff,Dg_)-fv::gaussLaplacianScheme<scalar,scalar>::fvmLaplacianUncorrected"
       "(dgGammaMagSf,mesh_.nonOrthDeltaCoeffs(),Dg_)==2.0*Hc);")
W_CELL = "WI[celli]=damageIsochoricEnergy(beW[celli],JW[celli]);"
W_PATCH = "WB[patchi][facei]=damageIsochoricEnergy(beP[facei],JP[facei]);"
PSI = "psiPlusRaw=0.5*bulkK*sqr(lnJPos)+GField_*Wiso;"
THR = ("constscalarlc=networkCriticalStretch_;constsymmTensorbeU(sqr(lc),0,0,1/lc,0,1/lc);"
       "returndamageIsochoricEnergy(beU,sqrt(det(beU)));")
ISO_BE = "constdoublebeA[6]={beV.xx(),beV.xy(),beV.xz(),beV.yy(),beV.yz(),beV.zz()};"
ISO_CALL = ("if(!skeletonLawKernel::damageEnergy(skeletonLawLT_,skeletonLawTable_,beA,eE,JV,WV)){FatalErrorInFunction"
            "<<\"skeletonLawvalanisLandelTrilinear:be=\"<<beV")
ISO_EV = "if(skeletonLawLT_){evE=eigenValues(beV);eE[0]=evE.x();eE[1]=evE.y();eE[2]=evE.z();}"
ECHO = ('Info<<"PHASE_CLOT_S34_CONFIG"<<"damageThresholdStretch="<<networkCriticalStretch_'
        '<<"damageThresholdEnergy="<<damageThresholdEnergy()<<"damageThresholdLaw="<<skeletonLaw_'
        '<<"damageLaplacian="<<"GaussLinearUncorrected"<<endl;')

HD_DICT = ("constdictionary&dgSolverDict=mesh_.solution().solverDict(Dg_.select(!mesh_.schemes().steady()"
           "&&solutionControl::finalIteration(mesh_)));")
HD_SOLVE = "DgEqn.solve(dgSolverDict);"
HD_TOL = 'constscalardgTol=dgSolverDict.lookupOrDefault<scalar>("tolerance",1e-6);'
HD_REFUSE = ('constscalardgRelTol=dgSolverDict.lookupOrDefault<scalar>("relTol",0.0);if(dgTol>1e-12||dgRelTol!=0)'
             '{FatalErrorInFunction<<"S36:theDgsolverdictionary"<<dgSolverDict.name()')
HD_ROW = ("constscalarFielddgRes(DgEqn.residual());constscalarField&dgDiag=DgEqn.diag();"
          "constscalarField&dgSrc=DgEqn.source();constscalarField&gcC=GcField_.primitiveField();"
          "constscalarField&volC=mesh_.V();")
HD_DG = "constscalarField&dgI=Dg_.primitiveField();scalarFielddgNbrMax(dgI.size(),-vGreat);"
HD_INT = ("dgNbrMax[own[facei]]=max(dgNbrMax[own[facei]],dgI[nei[facei]]);"
          "dgNbrMax[nei[facei]]=max(dgNbrMax[nei[facei]],dgI[own[facei]]);")
HD_PATCH = ("if(!dgPf.coupled()&&!dgPf.fixesValue()){continue;}constscalarFielddgN(dgPf.coupled()?"
            "dgPf.patchNeighbourField()():dgPf);constlabelUList&fc=dgPf.patch().faceCells();forAll(fc,facei)"
            "{dgNbrMax[fc[facei]]=max(dgNbrMax[fc[facei]],dgN[facei]);}")
HD_CELL = ("constscalarField&hcC=Hc.primitiveField();")
HD_TEST = ("scalarhcGateTol=-vGreat,hcZeroSrcMax=0;forAll(dgI,celli){"
           "if(hcC[celli]!=0){continue;}constscalarexcess=dgI[celli]-dgNbrMax[celli];"
           "constscalartauP=skeletonLawKernel::hcGateTolerance(mag(dgRes[celli]),dgDiag[celli],dgNbrMax[celli],"
           "gcC[celli]*volC[celli]/ell_.value());++hcZeroCells;"
           "hcZeroDgMaxExcess=max(hcZeroDgMaxExcess,excess);hcGateTol=max(hcGateTol,tauP);"
           "hcZeroSrcMax=max(hcZeroSrcMax,mag(dgSrc[celli]));if(skeletonLawKernel::hcZeroAboveNeighbours"
           "(hcC[celli],excess,tauP)){++hcZeroDgAbove;}")
HD_PRINT = ('Info<<"PHASE_CLOT_S34_HC_DGtime="<<runTime.userTimeValue()<<"hcZeroCells="<<returnReduce(hcZeroCells,'
            'sumOp<label>())<<"hcZeroDgAbove="<<returnReduce(hcZeroDgAbove,sumOp<label>())<<"hcZeroDgMaxExcess="'
            '<<returnReduce(hcZeroDgMaxExcess,maxOp<scalar>())<<"dgTolerance="<<dgTol'
            '<<"hcGateTolerance="<<returnReduce(hcGateTol,maxOp<scalar>())'
            '<<"hcZeroSourceMax="<<returnReduce(hcZeroSrcMax,maxOp<scalar>())<<endl;')
HD_CLIP = "Dg_=min(max(Dg_,"


def p_equation(src):
    b = body(src, "solveDamage")
    i = [b.find(x) for x in (WC, HC_ALIAS, HC_CELL, HC_PATCH, COEFF, EQN)]
    return (all(b.count(x) == 1 for x in (WC, HC_ALIAS, HC_CELL, HC_PATCH, COEFF, EQN)) and i == sorted(i)
            and i[0] >= 0 and "2.0*H_" not in b and "volScalarFieldHc(\"Hc\",H_);" in b and "fvm::laplacian(" not in b)


def p_one_energy(src):
    b = body(src, "solveDamage")
    return (all(b.count(x) == 1 for x in (W_CELL, W_PATCH, PSI)) and b.find(W_CELL) < b.find(W_PATCH) < b.find(PSI)
            and b.count("psiPlusRaw=") == 1 and "I1bar" not in b and "skeletonLawLT_" not in b
            and "skeletonLawKernel::energy" not in b and "eigenValues" not in b)


def p_threshold(src):
    return body(src, "damageThresholdEnergy").count(THR) == 1


def p_iso(src):
    b = body(src, "damageIsochoricEnergy")
    return all(b.count(x) == 1 for x in (ISO_BE, ISO_EV, ISO_CALL)) and b.find(ISO_BE) < b.find(ISO_CALL)


def p_echo(src):
    return flat(src).count(ECHO) == 1


def p_hc_instrument(src):
    b = body(src, "solveDamage")
    seq = (EQN, HD_DICT, HD_TOL, HD_SOLVE, HD_ROW, HD_DG, HD_INT, HD_PATCH, HD_CELL, HD_TEST, HD_PRINT, HD_CLIP)
    i = [b.find(x) for x in seq]
    return (all(b.count(x) == 1 for x in seq) and i[0] >= 0 and i == sorted(i) and b.count("DgEqn.solve(") == 1
            and flat(src).count('"PHASE_CLOT_S34_HC_DG') == 1)


def p_s36_refusal(src):
    b = body(src, "solveDamage")
    seq = (HD_DICT, HD_TOL, HD_REFUSE, "fvConstraints().constrain(DgEqn);", HD_SOLVE)
    i = [b.find(x) for x in seq]
    return all(b.count(x) == 1 for x in seq) and i[0] >= 0 and i == sorted(i) and "<<exit(FatalError);}fvConstraints()" in b


PREDICATES = (
    ("D1 the Dg equation reads Hc = thresholdedDriver(H, chi G, w_c) in coefficient and source", p_equation),
    ("D2 one isochoric energy function for both laws feeds psiPlusRaw", p_one_energy),
    ("D3 w_c = that function at diag(lc^2, 1/lc, 1/lc), lc = networkCriticalStretch_, J = sqrt(det)", p_threshold),
    ("D4 damageIsochoricEnergy calls damageEnergy with the active law, refuses a non-SPD be", p_iso),
    ("D5 PHASE_CLOT_S34_CONFIG prints the stretch and w_c", p_echo),
    ("D6 the Hc = 0 instrument: solve's own dict and tolerance, face neighbours, before the clip, printed", p_hc_instrument),
    ("D7 S36: a Dg solver tolerance above 1e-12 or a nonzero relTol is a FatalError before the solve", p_s36_refusal),
)
MUTATIONS = (
    ("the driver left as H in the coefficient (do-nothing)", "coeff(GcField_/ell_ + 2.0*Hc);", "coeff(GcField_/ell_ + 2.0*H_);", 0),
    ("the driver left as H in the source (do-nothing)", "     ==\n        2.0*Hc\n    );", "     ==\n        2.0*H_\n    );", 0),
    ("Hc's threshold without chi", "hI[celli], cI[celli]*gI[celli], wcS34", "hI[celli], gI[celli], wcS34", 0),
    ("w_c by a second (neo-Hookean) formula", "const scalar wcS34 = damageThresholdEnergy();",
     "const scalar wcS34 = 0.5*(sqr(networkCriticalStretch_) + 2/networkCriticalStretch_ - 3);", 0),
    ("the neo-Hookean field formula restored beside the function",
     "psiPlusRaw = 0.5*bulkK*sqr(lnJPos) + GField_*Wiso;",
     "psiPlusRaw = 0.5*bulkK*sqr(lnJPos) + 0.5*GField_*(pow(J, -2.0/3.0)*tr(be_) - 3);", 1),
    ("w_c at a compressible uniaxial state", "const symmTensor beU(sqr(lc), 0, 0, 1/lc, 0, 1/lc);",
     "const symmTensor beU(sqr(lc), 0, 0, 1, 0, 1);", 2),
    ("w_c at the onset stretch (choice A)", "    const scalar lc = networkCriticalStretch_;\n    const symmTensor beU",
     "    const scalar lc = networkDamageOnsetStretch_;\n    const symmTensor beU", 2),
    ("the law flag dropped (LT energy under neo-Hookean)", "skeletonLawLT_, skeletonLawTable_, beA, eE, JV, WV",
     "true, skeletonLawTable_, beA, eE, JV, WV", 3),
    ("w_c dropped from the config echo", '        << " damageThresholdEnergy=" << damageThresholdEnergy()\n', "", 4),
    ("the Dg solve back on its implicit dictionary", "DgEqn.solve(dgSolverDict);", "DgEqn.solve();", 5),
    ("the instrument's tolerance a constant, not the solve's", 'dgSolverDict.lookupOrDefault<scalar>("tolerance", 1e-6);',
     "1e-6;", 5),
    ("a coupled patch's other side not a neighbour", "if (!dgPf.coupled() && !dgPf.fixesValue())",
     "if (!dgPf.fixesValue())", 5),
    ("zeroGradient/wedge faces read as neighbours (masks every boundary cell)",
     "if (!dgPf.coupled() && !dgPf.fixesValue())", "if (false)", 5),
    ("Hc > 0 cells counted", "            if (hcC[celli] != 0)\n            {\n                continue;\n            }\n", "", 5),
    ("the kernel predicate bypassed", "skeletonLawKernel::hcZeroAboveNeighbours\n                (\n"
     "                    hcC[celli], excess, tauP\n                )", "excess > tauP", 5),
    ("S36: the correction restored (fvm::laplacian, Gauss linear corrected from fvSchemes)",
     "fv::gaussLaplacianScheme<scalar, scalar>::fvmLaplacianUncorrected\n        (\n            dgGammaMagSf,\n"
     "            mesh_.nonOrthDeltaCoeffs(),\n            Dg_\n        )", "fvm::laplacian(GcField_*ell_, Dg_)", 0),
    ("S36: the orthogonal deltaCoeffs (not the operator OF assembles)", "            mesh_.nonOrthDeltaCoeffs(),\n",
     "            mesh_.deltaCoeffs(),\n", 0),
    ("S36: tau read from the dictionary", "const scalar tauP = skeletonLawKernel::hcGateTolerance\n            (\n"
     "                mag(dgRes[celli]), dgDiag[celli], dgNbrMax[celli],\n                gcC[celli]*volC[celli]/ell_.value()\n"
     "            );", "const scalar tauP = dgTol;", 5),
    ("S36: tau built from the source (red team 04's identity)", "                mag(dgRes[celli]), dgDiag[celli], dgNbrMax[celli],\n",
     "                mag(dgSrc[celli]), dgDiag[celli], dgNbrMax[celli],\n", 5),
    ("S36: hcZeroSourceMax dropped from the line", '            << " hcZeroSourceMax="\n            << returnReduce(hcZeroSrcMax, maxOp<scalar>())\n', "", 5),
    ("S36: hcGateTolerance dropped from the line", '            << " hcGateTolerance=" << returnReduce(hcGateTol, maxOp<scalar>())\n', "", 5),
    ("S36: the echo token dropped", '        << " damageLaplacian=" << "GaussLinearUncorrected"\n', "", 4),
    ("S36: the tolerance refusal deleted", "    if (dgTol > 1e-12 || dgRelTol != 0)\n", "    if (false)\n", 6),
    ("S36: relTol not refused", "    if (dgTol > 1e-12 || dgRelTol != 0)\n", "    if (dgTol > 1e-12)\n", 6),
    ("S36: the refusal at the default 1e-6 (loose)", "    if (dgTol > 1e-12 || dgRelTol != 0)\n", "    if (dgTol > 1e-6 || dgRelTol != 0)\n", 6),
    ("the count dropped from the line", '            << " hcZeroDgAbove=" << returnReduce(hcZeroDgAbove, sumOp<label>())\n',
     "", 5),
    ("the clip dropped (the instrument's place before it unpinned)", "    // Damage is bounded and monotone by construction; clip against round-off.\n"
     "    Dg_ = min\n    (\n        max(Dg_, dimensionedScalar(\"z\", dimless, 0)),\n        dimensionedScalar(\"o\", dimless, 1)\n    );\n",
     "", 5),
)


# ---- A: the assessor gates (report 17) ----
LT_PROPS = ("networkCriticalStretch 1.55;\nskeletonLaw valanisLandelTrilinear;\n\nskeletonLawCoeffs\n{\n    E1 49.91696322336399;\n"
            "    E2 29.80673838452597;\n    D1 0.188;\n    D2 0.261;\n    kappa 0.98;\n}\n")      # MCA_S29's dictionary (run 20261119-114840)
NH_PROPS = "networkCriticalStretch 1.55;\n"
CFG = ("PHASE_CLOT_S34_CONFIG damageThresholdStretch={s} damageThresholdEnergy={w} damageThresholdLaw={law}\n"
       "PHASE_CLOT_S34_HC_DG time=1e-06 hcZeroCells=30 hcZeroDgAbove=0 hcZeroDgMaxExcess=-2.1e-04 dgTolerance=1e-12\n")    # an S34 log prints the D6 Hc line; G-S34-HC refuses one without it
CFG_LT = CFG.format(s=1.55, w="0.28303", law="valanisLandelTrilinear")      # report 16's kernel value 0.283030, at OpenFOAM's 6 digits
CFG_NH = CFG.format(s=1.55, w="0.34641129032258083", law="shipped")
FCT_S34 = "PHASE_CLOT_CONTENT_FCT time=1e-06 activeFaces=10 lambdaFluxMean=0.9 negAfter=0 zeroFluxRule=exactZero refHullOut=0\n"


def ev(b="stretch", lt=1.56, l1=1.3, ind=0.5, rl=1.0, rs=1.1, keys=True):
    t = (f"PHASE_CLOT_S23_EVENT time=1e-06 step=1 cell=7 x=0 y=0 branch={b} R=1 theta=0.2 ref=0.2 ind={ind} dStarBefore=0 d=1 "
         f"lambda1={l1} lambdaTotal={lt} lambdaF={l1} refReset=true")
    return t + (f" Rold=1 Rlow={rl} RstencilD={rs}\n" if keys else "\n")


def s34(mod, props, log):
    with tempfile.TemporaryDirectory() as td:
        case = Path(td)
        (case / "constant").mkdir()
        (case / "constant" / "phaseClotProperties").write_text(props)
        return mod.s34_report(log, case)


def assess_cases(mod):
    good = ev() + ev("both", 1.6) + ev("volumetric", lt=1.10)
    r1 = s34(mod, LT_PROPS, CFG_LT + good)
    r15 = s34(mod, NH_PROPS, CFG_NH + ev(rl=1.2, rs=1.3) + ev(rl=1.4, rs=1.3, ind=1e-4))
    return [
        ("LT: w_c 0.28303 against the control's dictionary passes; volumetric 1.10 counted, not gated",
         r1["ok"] is True and r1["tear"]["volumetric_events"] == 1 and r1["tear"]["volumetric_below_rupture"] == 1 and r1["tear"]["stretch_events"] == 2
         and abs(r1["wc"]["expected"] - 0.283030) < 5e-7),
        ("NH: w_c 0.346411 passes", s34(mod, NH_PROPS, CFG_NH + ev())["ok"] is True),
        ("WC: an LT log printing the neo-Hookean 0.346411 fails", s34(mod, LT_PROPS, CFG.format(s=1.55, w="0.346411", law="valanisLandelTrilinear") + ev())["wc"]["ok"] is False),
        ("WC: w_c at the onset 1.30 (0.114219) on a 1.55 child fails", s34(mod, NH_PROPS, CFG.format(s=1.55, w="0.114219", law="shipped") + ev())["ok"] is False),
        ("WC: stretch 1.3 printed on a 1.55 child fails", s34(mod, NH_PROPS, CFG.format(s=1.3, w="0.34641129032258083", law="shipped") + ev())["ok"] is False),
        ("WC: law shipped printed on an LT child fails", s34(mod, LT_PROPS, CFG.format(s=1.55, w="0.28303", law="shipped") + ev())["ok"] is False),
        ("WC: an S34 log (refHullOut) without the config line fails", s34(mod, NH_PROPS, FCT_S34 + ev())["wc"]["ok"] is False),
        ("WC: no networkCriticalStretch in the dictionary fails (not measured)", s34(mod, "skeletonLaw shipped;\n", CFG_NH + ev())["ok"] is False),
        ("a pre-S34 log (no config, refHullOut, RstencilD) is N/A", s34(mod, NH_PROPS, ev(lt=1.2, keys=False))["ok"] is None),
        ("TEAR: a stretch event at 1.549 fails", s34(mod, NH_PROPS, CFG_NH + ev(lt=1.549))["tear"]["ok"] is False),
        ("TEAR: a 'both' event at 1.50 fails", s34(mod, NH_PROPS, CFG_NH + ev("both", 1.50))["tear"]["ok"] is False),
        ("TEAR: a non-skeleton stretch event (lambdaTotal -1) at lambda1 1.40 fails", s34(mod, NH_PROPS, CFG_NH + ev(lt=-1, l1=1.40))["tear"]["ok"] is False),
        ("TEAR: a non-skeleton stretch event at lambda1 1.56 passes", s34(mod, NH_PROPS, CFG_NH + ev(lt=-1, l1=1.56))["ok"] is True),
        ("TEAR: an event 1e-15 below lc (round-off of the test) passes", s34(mod, NH_PROPS, CFG_NH + ev(lt=repr(1.55 * (1 - 1e-15))))["ok"] is True),
        ("TEAR: an event line without lambdaTotal and lambda1 fails (unreadable)", s34(mod, NH_PROPS, CFG_NH + "PHASE_CLOT_S23_EVENT time=1 branch=stretch Rlow=1 RstencilD=1\n")["tear"]["ok"] is False),
        ("SORT: Rlow 1.2 <= 1.3 dilation, 1.4 > 1.3 defect (fringe), reported: ok stays True",
         r15["ok"] is True and r15["event_sort"]["dilation"] == 1 and r15["event_sort"]["defect"] == 1 and r15["event_sort"]["fringe_defect"] == 1
         and r15["event_sort"]["gated"] is False),
    ]


def y_path_cases(mod):
    """The Y path: a synthetic y_mca child (assess_child -> y_mm_child -> s262_child), complete, good log admissible, a sub-lc stretch event not."""
    out = []
    for label, events, want in (("good S34 log admissible", ev(), True), ("a stretch event at 1.50 is inadmissible, reason G-S34-TEAR", ev(lt=1.50), False)):
        with tempfile.TemporaryDirectory() as td:
            case = Path(td) / "MCA_X"
            (case / "constant").mkdir(parents=True)
            (case / "constant" / "phaseClotProperties").write_text(NH_PROPS)
            (case / "log.phaseClotAxisymmetricFluid").write_text("Time = 1e-06\n" + CFG_NH + events + "Time = 2e-06\nExecutionTime = 1 s\nEnd\n")
            (case / "run-exit-code.txt").write_text("0\n")
            c = mod.assess_child(case, {"child_id": "MCA_X", "series": "y_mca", "mm_role": "lt", "end_time_s": 2e-06}, {})
            out.append((label, c["completed"] is True and c["admissible"] is want and c["s34"]["ok"] is want
                        and (want or str(c["bounds_reason"]).startswith("G-S34-TEAR"))))
    return out


ADMIT_S34 = "and wp_ok and dry_ok and result[\"s34\"][\"ok\"] is not False\n"
A_MUTATIONS = (
    ("w_c tolerance widened to 30%", "abs(wc - want) > S34_PRINT_REL * abs(want)", "abs(wc - want) > 0.3 * abs(want)"),
    ("LT w_c by the neo-Hookean formula", '    if law != "valanisLandelTrilinear":\n        return 0.5', "    if True:\n        return 0.5"),
    ("the law echo not compared", 'if c.get("damageThresholdLaw") != d["law"]:', "if False:"),
    ("an S34 log without the config line read as a pass", 'why_wc = "an S34 log without PHASE_CLOT_S34_CONFIG"', "why_wc = None"),
    ("volumetric events gated", '        elif br == "volumetric":\n', "        elif False:\n"),
    ("'both' events not gated", '        elif br == "volumetric":\n', '        elif br in ("volumetric", "both"):\n'),
    ("lambdaTotal -1 read as the stretch", "m = lt if lt is not None and lt > 0 else l1", "m = lt if lt is not None else l1"),
    ("unreadable event lines skipped", 'without a readable branch and stretch" if unread', 'without a readable branch and stretch" if False'),
    ("tear tolerance widened to 1e-2", "below += m < lc * (1.0 - S34_TEAR_REL)", "below += m < lc * (1.0 - 1e-2)"),
    ("the event sort gated", 'out["ok"] = why_wc is None and why_t is None', 'out["ok"] = why_wc is None and why_t is None and srt["defect"] == 0'),
    ("the gate left out of the Y path's admissible", '"admissible": completed_s34,', '"admissible": completed,'),
    ("the gate left out of assess_child's admissible", ADMIT_S34, "and wp_ok and dry_ok\n"),
)


def load_assess(text):
    spec = importlib.util.spec_from_file_location("assess_case_s34b", ASSESS)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(ASSESS.parent))
    exec(compile(text, str(ASSESS), "exec"), mod.__dict__)
    return mod


def check_assessor() -> bool:
    at = ASSESS.read_text(encoding="utf-8")
    ok = at.count(ADMIT_S34) == 1
    print(("PASS " if ok else "FAIL ") + "A G-S34-WC/TEAR is ANDed into assess_child's admissible")
    mod = load_assess(at)
    for name, r in assess_cases(mod) + y_path_cases(mod):
        print(("PASS " if r else "FAIL ") + "A " + name)
        ok &= bool(r)
    for label, old, new in A_MUTATIONS:
        if at.count(old) != 1:
            print(f"FAIL (A: {label}) anchor occurs {at.count(old)} times (must be 1)")
            ok = False
            continue
        mt = at.replace(old, new, 1)
        if old == ADMIT_S34:
            caught = ADMIT_S34 not in mt
        else:
            m = load_assess(mt)
            caught = not all(r for _, r in assess_cases(m) + y_path_cases(m))
        print(("CAUGHT " if caught else "MISSED ") + f"(A: {label})")
        ok &= caught
    return ok



def main() -> int:
    src = SOLVER.read_text(encoding="utf-8")
    ok = True
    for name, p in PREDICATES:
        r = bool(p(src))
        print(("PASS " if r else "FAIL ") + name)
        ok &= r
    covered = set()
    for label, old, new, idx in MUTATIONS:
        n = src.count(old)
        if n != 1:
            print(f"FAIL ({label}) mutation anchor occurs {n} times (must be 1): {old.strip()[:60]!r}")
            ok = False
            continue
        caught = not PREDICATES[idx][1](src.replace(old, new, 1))
        print(("CAUGHT " if caught else "MISSED ") + f"({label}) -> {PREDICATES[idx][0][:50]}")
        ok &= caught
        covered.add(idx)
    if covered != set(range(len(PREDICATES))):
        print(f"FAIL predicates without a planted defect: {sorted(set(range(len(PREDICATES))) - covered)}")
        ok = False
    ok &= check_assessor()
    print("S34 DAMAGE THRESHOLD CHECK PASSED" if ok else "S34 DAMAGE THRESHOLD CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
