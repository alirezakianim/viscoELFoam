#!/usr/bin/env python3
"""S34 choice B (design research/designs/2026-11-19-S34-content-passengers-and-realistic-damage.md rev. 3, sections
2.3 and 6 item 3; docket 20261119-1256-realistic-cohesion-series DECISIONS D1 and D5; report 16): the phase field's
driver is Hc = max(H - chi G w_c, 0). Pins the solver text that the kernel test (check_s34_kernel_tests.py, which
tests skeletonLawKernel::damageEnergy and thresholdedDriver with their mutations H6-H9) cannot see:

  D1 solveDamage's Dg equation reads Hc in BOTH places (coefficient and source), never H; Hc is built cell by cell
     and patch by patch by thresholdedDriver(H, chi G, w_c) with w_c = damageThresholdEnergy();
  S43 (design research/designs/2026-11-30-S43-tension-only-damage-driver.md rev. 3, sections 7, 8, 10; the kernel arithmetic
  is check_s34_kernel_tests.py's V1/V2):
  D2 psiPlusRaw = G wT share, share from skeletonLawKernel::tensileDriverRatio in the cell loop and the boundary loop with
     networkPressureArgument()'s a, thetaNetRef_, phi0, networkPole(), networkPressureCoeff_, residualChi_ and sc (no content
     weight, no Wiso, no volumetric half), each refusing (FatalError) where the kernel does;
  D3 damageThresholdEnergy returns tensileThresholdEnergy(law, table, lc) = wT;
  D4 the start-up refusals: sc or wT not > 0, residualChi not > 0 (FatalError);
  D5 PHASE_CLOT_S34_CONFIG prints the stretch, w_c (= wT), damageDriver=tensileStressPackingOnly (S44) and damageCriticalStress;
  D8 the PHASE_CLOT_S43 spot line: tensileDriverRatio at lbar (1.9, 1.05, 1/1.995), J_a 0.7/1.0/1.3 and the edge cell;
  D9 the reseed: damageDriver written with every state; S44 (design 2026-12-01-S44 rev. 1 section 7): checked FIRST, a state
     without it or with any other word (S43's tensileStress) refused naming a cold start; H := chi psi+ on the first
     solveDamage only without a restored state, logged once;
  D10 the per-step counts on PHASE_CLOT_DAMAGE_DRIVER (nOnset, Tail, VolumetricDriven, VolumetricDrivenEdge, Packed, maxSigRatio);
  D11 (rev. 3.1, DECISIONS D1a; S44 section 8) the watch: rA kept per cell from the same kernel call (E ships), A against E,
     PHASE_CLOT_S43_WATCH every step, the field damageDilationExcess at a write; assess_case.s43_watch gates T1/T2 (fixtures below);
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
S43_SETUP = ("constscalarsc=skeletonLawKernel::tensileCriticalStress(skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,networkCriticalStretch_);"
             "constscalarwT=damageThresholdEnergy();constscalarphi0=skeletonVolumeFraction_;constscalarpole=networkPole();"
             "constvolScalarFieldaS43(networkPressureArgument());")
S43_ALIAS_C = "constscalarField&aI=aS43.primitiveField();constscalarField&refI=thetaNetRef_.primitiveField();"
S43_EV_C = "constvectorevV(eigenValues(beI[celli]));constdoubleevA[3]={evV.x(),evV.y(),evV.z()};"
S43_CELL = ("if(!skeletonLawKernel::tensileDriverRatio(skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,evA,aI[celli],refI[celli],phi0,pole,"
            "networkPressureCoeff_,residualChi_,sc,ratio,shI[celli],devAbove,ratioA,ratioDev)){FatalErrorInFunction")
S43_KEEP = "s43Ratio[celli]=ratio;s43DevAbove[celli]=devAbove;s43Ja[celli]=phi0/aI[celli];s43RatioA[celli]=ratioA;"
S43_ALIAS_P = "constscalarField&aP=aS43.boundaryField()[patchi];constscalarField&refP=thetaNetRef_.boundaryField()[patchi];"
S43_EV_P = "constvectorevV(eigenValues(beP[facei]));constdoubleevA[3]={evV.x(),evV.y(),evV.z()};"
S43_PATCH = ("if(!skeletonLawKernel::tensileDriverRatio(skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,evA,aP[facei],refP[facei],phi0,pole,"
             "networkPressureCoeff_,residualChi_,sc,ratio,shB[patchi][facei],devAbove,ratioA,ratioDev)){FatalErrorInFunction")
PSI = "psiPlusRaw=GField_*wT*shareS43;"
THR = "returnskeletonLawKernel::tensileThresholdEnergy(skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,networkCriticalStretch_);"
REF_SC = ("constscalars43Sc=skeletonLawKernel::tensileCriticalStress(skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,networkCriticalStretch_);"
          "constscalars43WT=damageThresholdEnergy();if(!(s43Sc>0)||!(s43WT>0)){FatalErrorInFunction")
REF_CHI = 'if(!(residualChi_>0)){FatalErrorInFunction<<"S43:residualChiis"'
ECHO = ('Info<<"PHASE_CLOT_S34_CONFIG"<<"damageThresholdStretch="<<networkCriticalStretch_'
        '<<"damageThresholdEnergy="<<damageThresholdEnergy()<<"damageThresholdLaw="<<skeletonLaw_'
        '<<"damageLaplacian="<<"GaussLinearUncorrected"<<"damageDriver="<<"tensileStressPackingOnly"'
        '<<"damageCriticalStress="<<os.str().c_str()<<endl;')
SPOT_STATE = ("constdoubleevS[3]={1.9*1.9,1.05*1.05,1.0/(1.995*1.995)};constdoubleJaS[4]={0.7,1.0,1.3,0.7};"
              "constdoublerefS[4]={phi0,phi0,phi0,residualChi_*skeletonVolumeFraction_};"
              'constchar*constkeyS[4]={"spot07","spot10","spot13","spotEdge"};')
SPOT_HEAD = 'os<<"sc="<<s43Sc<<"wT="<<s43WT;'
SPOT_CALL = ("if(skeletonLawKernel::tensileDriverRatio(skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,evS,phi0/JaS[k],refS[k],phi0,"
             'networkPole(),networkPressureCoeff_,residualChi_,s43Sc,ratioS,shareS,devS,ratioAS,ratioDevS)){os<<shareS;}else{os<<"none";}}'
             'Info<<"PHASE_CLOT_S43"<<os.str().c_str()<<endl;')
# S44 (design 2026-12-01-S44 rev. 1 sections 7, 8, 9 G2): the state word, the same spots and the kernel's unit value L(uniaxial lc)
SPOT_S44 = ('o44<<"PHASE_CLOT_S44damageDriver="<<"tensileStressPackingOnly"<<os.str()<<"Luniaxial=";if(skeletonLawKernel::tensileState('
            'skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,evU,phi0,phi0,phi0,networkPole(),networkPressureCoeff_,residualChi_,stU)){o44<<'
            'skeletonLawKernel::uniaxialStretch(skeletonLawLT_||skeletonLawFN_,skeletonLawTable_,stU.sigE,stU.sigE<s43Sc?1.0:lcU,stU.sigE<s43Sc?lcU:stU.l[2]);}'
            'else{o44<<"none";}Info<<o44.str().c_str()<<endl;')
RS_TABLE = 'constchar*consts43StateWords[]={"damageDriver"};'
RS_STORE = 'd.set("damageDriver",word("tensileStressPackingOnly"));'
RS_MISSING = "for(constchar*k:s43StateWords){if(!d.found(k)){missing.append(word(k));}}if(missing.size())"
RS_VALUE = ('constworddamageDriver(d.found("damageDriver")?d.lookup<word>("damageDriver"):word("absent"));'
            'if(damageDriver!="tensileStressPackingOnly"){FatalErrorInFunction')
RS_COLD = '"word)cannotcontinuehere.Starttheruncoldfromaseed"<<"(norestart)."<<exit(FatalError);}'
RS_RESTORED = 's18pWindowDumped_[1]=d.lookup<label>("s18pWindowDumped1");s43ReseedH_=false;Info<<'
RS_LOG = ('Info<<"PHASE_CLOT_S43reseedH="<<(s43ReseedH_?1:0)<<"nReseeded="<<returnReduce(nReseeded,sumOp<label>())<<endl;}')
RS_H = "if(s43ReseedH_){H_=psiPlus;s43ReseedH_=false;}else{H_=max(H_,psiPlus);}s43ReseedLogged_=true;"
RS_INIT = "HrawMax_(0),s43ReseedH_(true),s43ReseedLogged_(false),"
DG_COUNT = ("if(chiC>=0.01){++nSigCells;maxSigRatio=max(maxSigRatio,s43Ratio[celli]);}if(!(chiC*rawIn[celli]>chiC*gIn[celli]*wTD))"
            "{continue;}++nOnset;nOnsetTail+=chiC<0.01;nOnsetPacked+=s43Ja[celli]<1;if(!s43DevAbove[celli]){++nOnsetVol;"
            "nOnsetVolEdge+=chiC<0.25;}")
DG_PRINT = ('<<"DgShell="<<returnReduce(dgShell,maxOp<scalar>())<<"nOnset="<<nOnset<<"nOnsetTail="<<nOnsetTail'
            '<<"nOnsetVolumetricDriven="<<nOnsetVol<<"nOnsetVolumetricDrivenEdge="<<nOnsetVolEdge<<"nOnsetPacked="<<nOnsetPacked'
            '<<"maxSigRatio=";if(nSigCells>0){Info<<maxSigRatio;}else{Info<<"none";}Info<<"maxDg="<<gMax(Dg_)')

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
    seq = (S43_SETUP, S43_ALIAS_C, S43_EV_C, S43_CELL, S43_KEEP, S43_ALIAS_P, S43_EV_P, S43_PATCH, PSI)
    i = [b.find(x) for x in seq]
    return (all(b.count(x) == 1 for x in seq) and i[0] >= 0 and i == sorted(i) and b.count("psiPlusRaw=") == 1
            and b.count("tensileDriverRatio(") == 2 and "Wiso" not in b and "lnJPos" not in b and "damageEnergy" not in b
            and "damageIsochoricEnergy" not in flat(src) and "chiDamage" not in b[b.find(S43_SETUP):b.find(PSI) + len(PSI)])


def p_threshold(src):
    return body(src, "damageThresholdEnergy") == flat("Foam::solvers::phaseClotAxisymmetricFluid::damageThresholdEnergy()const{") + THR


def p_iso(src):
    f = flat(src)
    return f.count(REF_SC) == 1 and f.count(REF_CHI) == 1 and f.find(REF_SC) < f.find(REF_CHI) < f.find(ECHO)


def p_echo(src):
    return flat(src).count(ECHO) == 1


def p_spot(src):
    f = flat(src)
    seq = (ECHO, SPOT_STATE, SPOT_HEAD, SPOT_CALL, SPOT_S44)
    i = [f.find(x) for x in seq]
    return all(f.count(x) == 1 for x in seq) and i[0] >= 0 and i == sorted(i) and f.count("tensileDriverRatio(") == 3


def p_reseed(src):
    f = flat(src)
    b = body(src, "solveDamage")
    rs = body(src, "restoreRestartState")
    return (all(f.count(x) == 1 for x in (RS_TABLE, RS_STORE, RS_INIT)) and all(rs.count(x) == 1 for x in (RS_MISSING, RS_VALUE, RS_RESTORED))
            and 0 <= rs.find(RS_VALUE) < rs.find(RS_MISSING) < rs.find(RS_RESTORED) and RS_COLD in rs
            and rs.count("damageDriver!=") == 1 and all(b.count(x) == 1 for x in (RS_LOG, RS_H))
            and b.find(RS_LOG) < b.find(RS_H) and f.count("s43ReseedH_=") == 2 and f.count("s43ReseedH_(true)") == 1)


def p_counts(src):
    b = body(src, "solveDamage")
    return all(b.count(x) == 1 for x in (DG_COUNT, DG_PRINT)) and 0 <= b.find(DG_COUNT) < b.find(DG_PRINT)


# D11 (design rev. 3.1 sections 7 item 1, 10, 12a; DECISIONS D1a): the expansion watch, rE kept per cell from the same kernel call,
# psi E formed in psiPlusRaw's own order (so the excess is exactly 0 where A = E), the WATCH line every step, the field at a write.
W_LOOP = ("constscalarrA=s43RatioA[celli];constscalarrAp=rA<0?0.0:rA;constscalarpsiA=chiC*(gIn[celli]*wTW*(rAp*rAp));"
          "constscalarpsiE=chiC*rawIn[celli];constboolonA=psiA>chiG*wTW;constboolonE=psiE>chiG*wTW;nOnA+=onA;nOnE+=onE;"
          "if(onA&&!onE){++nDil;nDilEdge+=chiC<0.25;}constscalarhA=skeletonLawKernel::thresholdedDriver(psiA,chiG,wTW);"
          "constscalarhE=skeletonLawKernel::thresholdedDriver(psiE,chiG,wTW);hcA+=hA;hcE+=hE;dilExcess[celli]=hA-hE;"
          "constscalardil=rA-s43Ratio[celli];if(chiC>=0.01&&dil>maxDil)")
W_PRINT = ('Info<<"PHASE_CLOT_S43_WATCHtime="<<runTime.userTimeValue()<<"nOnsetA="<<nOnA<<"nOnsetE="<<nOnE<<"nOnsetDilationOnly="<<nDil'
           '<<"nOnsetDilationOnlyEdge="<<nDilEdge<<"HcA="<<hcA<<"HcE="<<hcE<<"HcDilationExcess="<<hcA-hcE<<"maxDilationRatio=";'
           'if(nSigCells>0){Info<<gMaxDil<<"cellMaxDil="<<cellMaxDil<<"chiMaxDil="<<chiMaxDil<<"JaMaxDil="<<jaMaxDil'
           '<<"refRatioMaxDil="<<refMaxDil;}')
W_FIELD = ('if(runTime.writeTime()){volScalarFielddamageDilationExcess(IOobject("damageDilationExcess",runTime.name(),mesh_,'
           'IOobject::NO_READ,IOobject::NO_WRITE),mesh_,dimensionedScalar("zero",H_.dimensions(),0),'
           'extrapolatedCalculatedFvPatchScalarField::typeName);damageDilationExcess.primitiveFieldRef()=dilExcess;'
           'damageDilationExcess.correctBoundaryConditions();damageDilationExcess.write();}')


def p_watch(src):
    b = body(src, "solveDamage")
    seq = (S43_KEEP, DG_PRINT, W_LOOP, W_PRINT, W_FIELD)
    i = [b.find(x) for x in seq]
    return all(b.count(x) == 1 for x in seq) and i[0] >= 0 and i == sorted(i) and flat(src).count('"PHASE_CLOT_S43_WATCH') == 1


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
    ("D2 S43: psiPlusRaw = G wT share, share = tensileDriverRatio in the cell and boundary loops, refused where the kernel is", p_one_energy),
    ("D3 S43: damageThresholdEnergy returns wT = tensileThresholdEnergy(law, table, lc)", p_threshold),
    ("D4 S43: sc / wT not > 0 and residualChi not > 0 refused at start-up", p_iso),
    ("D5 PHASE_CLOT_S34_CONFIG prints the stretch, w_c, damageDriver and damageCriticalStress", p_echo),
    ("D6 the Hc = 0 instrument: solve's own dict and tolerance, face neighbours, before the clip, printed", p_hc_instrument),
    ("D7 S36: a Dg solver tolerance above 1e-12 or a nonzero relTol is a FatalError before the solve", p_s36_refusal),
    ("D8 S43: the PHASE_CLOT_S43 spot line by tensileDriverRatio (the third and last caller)", p_spot),
    ("D9 S43: damageDriver persisted, a state without it or with another value refused, the first-step reseed logged", p_reseed),
    ("D10 S43: the per-step onset counts and maxSigRatio on PHASE_CLOT_DAMAGE_DRIVER", p_counts),
    ("D11 S43 watch (D1a): rE per cell, A against E on the same state, PHASE_CLOT_S43_WATCH every step, damageDilationExcess at a write", p_watch),
)
MUTATIONS = (
    ("the driver left as H in the coefficient (do-nothing)", "coeff(GcField_/ell_ + 2.0*Hc);", "coeff(GcField_/ell_ + 2.0*H_);", 0),
    ("the driver left as H in the source (do-nothing)", "     ==\n        2.0*Hc\n    );", "     ==\n        2.0*H_\n    );", 0),
    ("Hc's threshold without chi", "hI[celli], cI[celli]*gI[celli], wcS34", "hI[celli], gI[celli], wcS34", 0),
    ("w_c by a second (neo-Hookean) formula", "const scalar wcS34 = damageThresholdEnergy();",
     "const scalar wcS34 = 0.5*(sqr(networkCriticalStretch_) + 2/networkCriticalStretch_ - 3);", 0),
    ("S43: the content weight on the driver (B / E')", "psiPlusRaw = GField_*wT*shareS43;",
     "psiPlusRaw = GField_*wT*shareS43/max(chiDamage, dimensionedScalar(dimless, 1e-4));", 1),
    ("S43: the shipped pole under LT in the cell loop", "refI[celli], phi0, pole, networkPressureCoeff_,",
     "refI[celli], phi0, phiSMax_, networkPressureCoeff_,", 1),
    ("S43: the boundary loop on the cell's reference", "aP[facei],\n                            refP[facei], phi0,",
     "aP[facei],\n                            refI[facei], phi0,", 1),
    ("S43: the cell refusal inverted", "!skeletonLawKernel::tensileDriverRatio\n                    (",
     "skeletonLawKernel::tensileDriverRatio\n                    (", 1),
    ("S43: the volumetric half restored", "psiPlusRaw = GField_*wT*shareS43;",
     "psiPlusRaw = GField_*wT*shareS43 + 0.5*bulkK*sqr(trPos);", 1),
    ("S43: today's w_c as the threshold", "    return skeletonLawKernel::tensileThresholdEnergy\n",
     "    return 0.5*(sqr(networkCriticalStretch_) - 1) + 0*skeletonLawKernel::tensileThresholdEnergy\n", 2),
    ("S43: the sc / wT refusal deleted", "    if (!(s43Sc > 0) || !(s43WT > 0))\n", "    if (false)\n", 3),
    ("S43: the residualChi refusal deleted", "    if (!(residualChi_ > 0))\n    {\n        FatalErrorInFunction\n            << \"S43",
     "    if (false)\n    {\n        FatalErrorInFunction\n            << \"S43", 3),
    ("S43: damageDriver dropped from the config echo", '            << " damageDriver=" << "tensileStressPackingOnly"\n', "", 4),
    ("S43: the edge spot at a full network (occ 1 everywhere: blind to B / E')", "{phi0, phi0, phi0, residualChi_*skeletonVolumeFraction_};",
     "{phi0, phi0, phi0, phi0};", 7),
    ("S43: the spot prints the ratio, not psi/thr", "                os << shareS;", "                os << ratioS;", 7),
    ("S43: damageDriver not written with the state", '    d.set("damageDriver", word("tensileStressPackingOnly"));\n', "", 8),
    ("S44: a state without damageDriver accepted", '      : word("absent")\n', '      : word("tensileStressPackingOnly")\n', 8),
    ("S44: an S43 parent (tensileStress, driver A) accepted", '    if (damageDriver != "tensileStressPackingOnly")\n',
     '    if (damageDriver != "tensileStressPackingOnly" && damageDriver != "tensileStress")\n', 8),
    ("S44: the refusal without its cold-start reason", '            << "(no restart)." << exit(FatalError);\n', '            << "." << exit(FatalError);\n', 8),
    ("S44: the word checked after the all-or-none loop (a pre-S43 state refused without the cold-start reason)",
     "    for (const char* k : s43StateWords)\n    {\n        if (!d.found(k)) { missing.append(word(k)); }\n    }\n",
     "    for (const char* k : s43StateWords)\n    {\n        if (!d.found(k)) { missing.append(word(k)); }\n    }\n"
     '    if (!d.found("damageDriver")) { FatalErrorInFunction << exit(FatalError); }\n', 8),
    ("S43: a restored state reseeded (H's history dropped on every restart)",
     "    // S43: a restored S43 state keeps H's running maximum (no reseed).\n    s43ReseedH_ = false;\n", "", 8),
    ("S43: the reseed on every step", "    if (s43ReseedH_)\n    {\n        H_ = psiPlus;", "    if (true)\n    {\n        H_ = psiPlus;", 8),
    ("S43: the edge count at the tail's chi", "                    nOnsetVolEdge += chiC < 0.25;", "                    nOnsetVolEdge += chiC < 0.01;", 9),
    ("S43: the edge count dropped from the line", '            << " nOnsetVolumetricDrivenEdge=" << nOnsetVolEdge\n', "", 9),
    ("S43 watch: A formed from rE (the watch blind: excess 0 always)", "                const scalar rA = s43RatioA[celli];",
     "                const scalar rA = s43Ratio[celli];", 10),
    ("S43 watch: rA not kept from the kernel call", "                s43RatioA[celli] = ratioA;\n", "", 10),
    ("S43 watch: the edge at the tail's chi", "                    nDilEdge += chiC < 0.25;", "                    nDilEdge += chiC < 0.01;", 10),
    ("S43 watch: maxDilationRatio over every chi (the lumen's thetaNetRef/theta)", "if (chiC >= 0.01 && dil > maxDil)", "if (dil > maxDil)", 10),
    ("S43 watch: HcDilationExcess dropped from the line", '                << " HcDilationExcess=" << hcA - hcE\n', "", 10),
    ("S43 watch: the field not written", "                damageDilationExcess.write();\n", "", 10),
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


# S43 (design 2026-11-30-S43 sections 10, 12 G2/G3c): W86_LC's dictionary (run 20261130-070055) and an S43 log whose values are the
# kernel test's %.17g output (s34_kernel_test.cpp S43_SPOTS LT; sc and wT from its PASS line).
S43_PROPS = LT_PROPS.replace("1.55", "1.8").replace("49.91696322336399", "62.18324770146027").replace("29.80673838452597", "37.13126112748116") + (
    "skeletonVolumeFraction 0.45;\nnetworkPressureCoeff 0.98;\nphiSMax 0.6;\nresidualChi 0.00022222;\n")
S43_SPOTS = dict(sc="1.0807127624343336", wT="0.34067913245440334", spot07="0.47613589239460463", spot10="0.96685533286953562",
                 spot13="0.96685533286953562", spotEdge="0.47613589239460463")      # S44: E (dilation dropped); driver A's 1.6403838244665758 is the S43 value


S43_WATCH_OK = dict(nOnsetA=1, nOnsetE=1, nOnsetDilationOnly=0, nOnsetDilationOnlyEdge=0, HcA=0.215897, HcE=0.215897, HcDilationExcess=0,
                    maxDilationRatio=0.249163, cellMaxDil=80117, chiMaxDil=0.6437, JaMaxDil=1.25531, refRatioMaxDil=1.316)    # se13_v5_replay W86_LC t=0.0242


def s43_log(wc="0.34067913245440334", drv="tensileStressPackingOnly", crit="1.0807127624343336", reseed="PHASE_CLOT_S43 reseedH=1 nReseeded=3\n", edge=0,
            drop_key=None, watch=None, n_watch=2, s44_n=1, s44_word="tensileStressPackingOnly", luni="1.8", s44_spots=None, **spots):
    sp = {**S43_SPOTS, **spots}
    s44line = (f"PHASE_CLOT_S44 damageDriver={s44_word} " + " ".join(f"{k}={v}" for k, v in {**sp, **(s44_spots or {})}.items()) + f" Luniaxial={luni}\n") * s44_n
    wl = "PHASE_CLOT_S43_WATCH time=1e-06 " + " ".join(f"{k}={v}" for k, v in {**S43_WATCH_OK, **(watch or {})}.items()) + "\n"
    line = (f"PHASE_CLOT_DAMAGE_DRIVER time=1e-06 Hbulk=0 Hinterface=0 Hblood=0 Hcore=0 Hshell=0 DgCore=0 DgShell=0 nOnset=1 nOnsetTail=0 "
            f"nOnsetVolumetricDriven={edge} nOnsetVolumetricDrivenEdge={edge} nOnsetPacked=1 maxSigRatio=1.0275 maxDg=0 HoverRaw=0 HrawMax=0\n")
    if drop_key:
        line = re.sub(r" " + drop_key + r"=\S+", "", line)
    return (f"PHASE_CLOT_S34_CONFIG damageThresholdStretch=1.8 damageThresholdEnergy={wc} damageThresholdLaw=valanisLandelTrilinear"
            + (f" damageDriver={drv} damageCriticalStress={crit}" if drv else "") + "\n"
            + CFG.split("\n", 1)[1] + "PHASE_CLOT_S43 " + " ".join(f"{k}={v}" for k, v in sp.items()) + "\n" + s44line + reseed + line * 2 + wl * n_watch)


def ev(b="stretch", lt=1.56, l1=1.3, ind=0.5, rl=1.0, rs=1.1, keys=True, lbar1=None):
    t = (f"PHASE_CLOT_S23_EVENT time=1e-06 step=1 cell=7 x=0 y=0 branch={b} R=1 theta=0.2 ref=0.2 ind={ind} dStarBefore=0 d=1 "
         f"lambda1={l1} lambdaTotal={lt} lambdaF={l1} refReset=true")
    return t + (f" Rold=1 Rlow={rl} RstencilD={rs}" if keys else "") + (f" L=1.9 ratioE=1.2 lbar1={lbar1}" if lbar1 is not None else "") + "\n"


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
        ("S44: a good S44 log (W86_LC's dictionary, the kernel test's values, E's spots, the unit line) passes; reseedH 1, 3 cells reported",
         (lambda r: r["ok"] is True and r["s43"]["ok"] is True and r["s43"]["reseedH"] == 1 and r["s43"]["nReseeded"] == 3)(s34(mod, S43_PROPS, s43_log() + ev(lt=1.81)))),
        ("S43 G-S34-WC: an S43 log printing today's w_c 0.496247 fails", s34(mod, S43_PROPS, s43_log(wc="0.49624689279197504") + ev(lt=1.81))["wc"]["ok"] is False),
        ("S43 G-S34-WC: a log WITHOUT damageDriver printing wT 0.340679 fails (absent = today's driver: w_c expected)",
         s34(mod, S43_PROPS, s43_log(drv=None) + ev(lt=1.81))["wc"]["ok"] is False),
        ("S43 G2: damageCriticalStress without the 2/3 (1.62107) fails", s34(mod, S43_PROPS, s43_log(crit="1.6210691436515003") + ev(lt=1.81))["s43"]["ok"] is False),
        ("S43 G2: damageDriver=energy fails", s34(mod, S43_PROPS, s43_log(drv="energy") + ev(lt=1.81))["s43"]["ok"] is False),
        ("S44 G2: spot13 of driver A (dilation kept, 1.640384) on the S43 line fails", s34(mod, S43_PROPS, s43_log(spot13="1.6403838244665758") + ev(lt=1.81))["ok"] is False),
        ("S44 G2: damageDriver=tensileStress (S43's word, driver A) fails", s34(mod, S43_PROPS, s43_log(drv="tensileStress") + ev(lt=1.81))["s43"]["ok"] is False),
        ("S44 G2: no PHASE_CLOT_S44 line fails; two lines fail", s34(mod, S43_PROPS, s43_log(s44_n=0) + ev(lt=1.81))["ok"] is False and s34(mod, S43_PROPS, s43_log(s44_n=2) + ev(lt=1.81))["ok"] is False),
        ("S44 G2: the S44 line's word tensileStress fails", s34(mod, S43_PROPS, s43_log(s44_word="tensileStress") + ev(lt=1.81))["ok"] is False),
        ("S44 G2: spot13 1.640384 on the S44 line only (the S43 line right) fails", s34(mod, S43_PROPS, s43_log(s44_spots=dict(spot13="1.6403838244665758")) + ev(lt=1.81))["ok"] is False),
        ("S44 G2: Luniaxial 1.79 fails; 1.8 + 5e-12 fails; none fails; 1.8 + 5e-13 passes",
         all(s34(mod, S43_PROPS, s43_log(luni=u) + ev(lt=1.81))["ok"] is False for u in ("1.79", "1.800000000005", "none"))
         and s34(mod, S43_PROPS, s43_log(luni="1.8000000000005") + ev(lt=1.81))["ok"] is True),
        ("S44 TEAR: a stretch event with lambdaTotal 1.70 (R0's measure, a packed cell) and lbar1 1.9 passes; the same log read by R0 would fail",
         s34(mod, S43_PROPS, s43_log() + ev(lt=1.70, lbar1=1.9))["ok"] is True and s34(mod, S43_PROPS, s43_log() + ev(lt=1.70))["tear"]["ok"] is False),
        ("S44 TEAR: a stretch event with lbar1 1.7 (below lc 1.8) fails, however large lambdaTotal is", s34(mod, S43_PROPS, s43_log() + ev(lt=2.5, lbar1=1.7))["tear"]["ok"] is False),
        ("S44 TEAR: lbar1=none (a non-skeleton event) keeps the old reading: lambda1 1.40 fails, 1.85 passes",
         s34(mod, S43_PROPS, s43_log() + ev(lt=-1, l1=1.40, lbar1="none"))["tear"]["ok"] is False and s34(mod, S43_PROPS, s43_log() + ev(lt=-1, l1=1.85, lbar1="none"))["ok"] is True),
        ("S43 G2: spotEdge of E' (0) fails", s34(mod, S43_PROPS, s43_log(spotEdge="0") + ev(lt=1.81))["ok"] is False),
        ("S43 G2: spot07 with (1 + etaRes) kept (0.4761354877) fails", s34(mod, S43_PROPS, s43_log(spot07="0.47613548767845") + ev(lt=1.81))["ok"] is False),
        ("S43 G2: no PHASE_CLOT_S43 spot line fails", s34(mod, S43_PROPS, re.sub(r"PHASE_CLOT_S43 sc=.*\n", "", s43_log()) + ev(lt=1.81))["ok"] is False),
        ("S43 G3c: nOnsetVolumetricDrivenEdge 1 fails", s34(mod, S43_PROPS, s43_log(edge=1) + ev(lt=1.81))["ok"] is False),
        ("S43 G3c: a DAMAGE_DRIVER line without nOnsetVolumetricDrivenEdge fails (not measured)",
         s34(mod, S43_PROPS, s43_log(drop_key="nOnsetVolumetricDrivenEdge") + ev(lt=1.81))["ok"] is False),
        ("S43: no reseed line fails; reseedH=0 with nReseeded 3 fails", s34(mod, S43_PROPS, s43_log(reseed="") + ev(lt=1.81))["ok"] is False
         and s34(mod, S43_PROPS, s43_log(reseed="PHASE_CLOT_S43 reseedH=0 nReseeded=3\n") + ev(lt=1.81))["ok"] is False),
        ("S43 watch: the good log is cleared (HcDilationExcess 0 every step), T3 0, the max dilation 0.249163 at cell 80117 reported",
         (lambda w: w["cleared"] is True and w["t3_bulk_lines"] == 0 and w["max_dilation"]["cellMaxDil"] == "80117" and w["t4_dilation_steps"] == 0)(
             s34(mod, S43_PROPS, s43_log() + ev(lt=1.81))["s43"]["watch"])),
        ("S43 watch: no PHASE_CLOT_S43_WATCH line fails; one line for two steps fails", s34(mod, S43_PROPS, s43_log(n_watch=0) + ev(lt=1.81))["ok"] is False
         and s34(mod, S43_PROPS, s43_log(n_watch=1) + ev(lt=1.81))["ok"] is False),
        ("S44 watch T1: nOnsetDilationOnlyEdge 1 (what A would have done at the edge) is REPORTED, not gated: ok stays True, t1_lines 2",
         (lambda r: r["ok"] is True and r["s43"]["watch"]["t1_lines"] == 2)(s34(mod, S43_PROPS, s43_log(watch=dict(nOnsetE=0, nOnsetDilationOnly=1, nOnsetDilationOnlyEdge=1)) + ev(lt=1.81)))),
        ("S44 watch T2: HcDilationExcess 0.12 of HcA 0.215897 (> 0.5) is REPORTED, not gated: ok True, t2_share 0.556, not cleared",
         (lambda r: r["ok"] is True and r["s43"]["watch"]["cleared"] is False and abs(r["s43"]["watch"]["t2_share"] - 0.12 / 0.215897) < 1e-12)(
             s34(mod, S43_PROPS, s43_log(watch=dict(HcE=0.095897, HcDilationExcess=0.12)) + ev(lt=1.81)))),
        ("S43 watch T3: a bulk dilation-only onset passes and is reported (2 lines, worst 1); T4 input: maxDilationRatio 0.6 counted",
         (lambda r: r["ok"] is True and r["s43"]["watch"]["t3_bulk_lines"] == 2 and r["s43"]["watch"]["t3_worst"] == 1
          and r["s43"]["watch"]["t4_dilation_steps"] == 2)(s34(mod, S43_PROPS, s43_log(watch=dict(nOnsetA=2, nOnsetDilationOnly=1, maxDilationRatio=0.6)) + ev(lt=1.81)))),
        ("S43 watch: a negative HcDilationExcess fails; a line without HcDilationExcess fails (not measured)",
         s34(mod, S43_PROPS, s43_log(watch=dict(HcDilationExcess=-1e-9)) + ev(lt=1.81))["ok"] is False
         and s34(mod, S43_PROPS, re.sub(r" HcDilationExcess=\S+", "", s43_log()) + ev(lt=1.81))["ok"] is False),
        ("S43: the dictionary without skeletonVolumeFraction fails (not measured)",
         s34(mod, S43_PROPS.replace("skeletonVolumeFraction 0.45;\n", ""), s43_log() + ev(lt=1.81))["ok"] is False),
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
    ("LT w_c by the neo-Hookean formula", '    if law not in TABLED_LAWS:\n        return 0.5', "    if True:\n        return 0.5"),   # S46: TABLED_LAWS = (LT, fibreNetwork)
    ("the law echo not compared", 'if c.get("damageThresholdLaw") != d["law"]:', "if False:"),
    ("an S34 log without the config line read as a pass", 'why_wc = "an S34 log without PHASE_CLOT_S34_CONFIG"', "why_wc = None"),
    ("volumetric events gated", '        elif br == "volumetric":\n', "        elif False:\n"),
    ("'both' events not gated", '        elif br == "volumetric":\n', '        elif br in ("volumetric", "both"):\n'),
    ("lambdaTotal -1 read as the stretch", "m = lt if lt is not None and lt > 0 else l1", "m = lt if lt is not None else l1"),
    ("unreadable event lines skipped", 'without a readable branch and stretch" if unread', 'without a readable branch and stretch" if False'),
    ("tear tolerance widened to 1e-2", "below += m < lc * (1.0 - (S44_LBAR1_REL if lb is not None else S34_TEAR_REL))", "below += m < lc * (1.0 - 1e-2)"),
    ("the event sort gated", 'out["ok"] = why_wc is None and why_t is None', 'out["ok"] = why_wc is None and why_t is None and srt["defect"] == 0'),
    ("the gate left out of the Y path's admissible", '"admissible": completed_s34,', '"admissible": completed,'),
    ("the gate left out of assess_child's admissible", ADMIT_S34, "and wp_ok and dry_ok\n"),
    ("S43: the driver branch ignored (w_c expected on an S44 log)", '    elif (out["config"] or {}).get("damageDriver") is not None:\n', "    elif False:\n"),
    ("S44: S43's word accepted by the config check", '    if cfg.get("damageDriver") != S44_DRIVER:\n', '    if cfg.get("damageDriver") not in (S44_DRIVER, "tensileStress"):\n'),
    ("S44: the PHASE_CLOT_S44 line not required", "    if len(s44) != 1:\n", "    if len(s44) > 1:\n"),
    ("S44: the S44 line's spots not read", '    for tag, line in (("PHASE_CLOT_S43", spot[0]), ("PHASE_CLOT_S44", s44[0])):\n', '    for tag, line in (("PHASE_CLOT_S43", spot[0]),):\n'),
    ("S44: Luniaxial not compared with lc", '    if lu is None or abs(lu - d["lc"]) > S44_LUNI_ABS:\n', "    if lu is None:\n"),
    ("S44: the tear gate reads lambdaTotal again (R0's measure)", "        if lb is not None:\n            m = lb\n", "        if False:\n            m = lb\n"),
    ("S44: the lbar1 tolerance 0.2 (blind to an event at 1.7)", "below += m < lc * (1.0 - (S44_LBAR1_REL if lb is not None else S34_TEAR_REL))", "below += m < lc * (1.0 - (0.2 if lb is not None else S34_TEAR_REL))"),
    ("S43: G3c blind", "    if edge_lines:\n", "    if False:\n"),
    ("S43: the spot tolerance at 1e-6 (blind to (1 + etaRes))", "abs(num(v) - w) > S43_REL * max(abs(w), 1.0)", "abs(num(v) - w) > 1e-6 * max(abs(w), 1.0)"),
    ("S43: G-S43 left out of ok", "and why_lt is None and why_s43 is None", "and why_lt is None"),
    ("S43: the reseed line not required", "    if drv and len(rs) != 1:\n", "    if drv and len(rs) > 1:\n"),
    ("S43 watch: the WATCH lines not required", "    if len(ws) != n_drv:\n", "    if len(ws) > n_drv:\n"),
    ("S44 watch: T1 gated again (S43's revert trigger on a driver that no longer carries the expansion)", "    if gated and t1:\n", "    if t1:\n"),
    ("S44 watch: T2 gated again", 'if gated and sums["HcDilationExcess"] > S43_T2_SHARE * sums["HcA"]:', 'if sums["HcDilationExcess"] > S43_T2_SHARE * sums["HcA"]:'),
    ("S44 watch: the watch left out of G-S43", "num, gated=False)      # S44: the watch reports what driver A would have added; T1 / T2 were S43's revert triggers and gate nothing here\n    return why_w, rep\n",
     "num, gated=False)      # S44: the watch reports what driver A would have added; T1 / T2 were S43's revert triggers and gate nothing here\n    return None, rep\n"),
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
            try:
                caught = not all(r for _, r in assess_cases(m) + y_path_cases(m))
            except Exception:      # a mutated assessor that crashes on a fixture is caught by it (the S44 line read without a guard)
                caught = True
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
