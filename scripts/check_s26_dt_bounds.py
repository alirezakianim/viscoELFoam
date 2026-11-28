#!/usr/bin/env python3
"""S26 source guard (design research/designs/2026-10-17-S26-remove-redundant-elastic-dt-bounds.md rev. 2 + rev. 2.1;
solver-engineer 08, docket research/investigations/20261017-0525-S26-elastic-dt-bound/).

Pins each property of S26 in the solver source and proves each pin has teeth: every predicate is re-run on an in-memory
copy with ONE planted defect (a unique anchor, replaced once) and must then FAIL, while a no-op control edit leaves every
predicate passing. Two predicates are BEHAVIOURAL: scripts/s26_dt_kernel_test.cpp compiled against the in-memory
dtBoundKernel.H (`c++ -std=c++14 -O2 -ffp-contract=off`) and run, and the same test compiled with the floating-point traps
on (-DS26_FE_TRAPS, trapping-math semantics: clang -ffp-exception-behavior=maytrap = gcc's default on the VM) at -O0 and -O3,
which must exit 0 -- every refusal returns before it divides -- while a kernel with the r <= 4 early return removed must
CRASH (the traps are live).

What it pins:
  1  the kernel test passes (the three bounds' closed forms, the maps they bound, the refusals, iA_S bit-for-bit)
  2  the kernel test passes with FE traps on, and the traps are live
  3  dtWave is LOGGED and not applied (no dt = min(dt, ...cShear))
  4  dtKV is LOGGED and not applied (no dt = min(dt, elasticRelaxCourant_*tauKelvinVoigt))
  5  maxDeltaT applies the lagged elastic bound 1/s26ElasticRate_ (vSmall-guarded), dtBe and dtBeAcc
  6  the be bounds read skeletonStretchGradient() and beRelaxRateNow(), NOT the member beRelax_ (restart: not written)
  7  skeletonStretchGradient() is solveElasticStrain()'s tGradVs construction, operator for operator
  8  beRelaxRateNow() is solveElasticStrain()'s last beRelax_ assignment (S17 A), operator for operator
  9  the binder array is the APPLIED limits: elastic, be, beAccuracy in; wave and KV out
 10  the block loop skips r <= 4 BEFORE any division and refuses a bad denominator
 11  r and g per cell are written in momentumPredictor (r zeroed first; g = -A() of the pair's implicit half)
 12  s26ElasticRate is persisted, all-or-none, and restored, and its value round-trips at writePrecision 17
 13  beAccuracyEpsilon: default 1e-2, refused outside (0, 5e-2], echoed on PHASE_CLOT_S26_CONFIG
 14  the rescale comment no longer says NOT A DEFAULT
 15  segregated coupling refused (FatalError naming the key and the reason)
 16  maxDeltaT's S26 block and 17 the block path's S26 elastic block, each pinned WHOLE by the sha256 of its comment-free,
     whitespace-free text (solver-engineer 10: a floor, a mask and a x0.5 factor passed every predicate above)
 18  the four S26 members written only at their nine sites (a scale or floor outside the pinned blocks)
 19  the Jacobi rotation tangent branch-free and theta-free (hypot(D, 2 apq), D = m_qq - m_pp; T3-12, OI-84: theta
     overflowed at apq = 1e-310); predicate 2 also runs the trapped test at -O2 in the compiler's default FP semantics,
     where clang executed the old 0.5/theta at theta = 0
S26.1 (design research/designs/2026-10-18-S26.1-transient-transport-weighted-accuracy.md rev. 2 + amendment rev. 2.1;
solver-engineer 09, docket research/investigations/20261018-0100-S26.1-transient-accuracy/):
 20  F1: updateTransientRate forms |dVs|_w, |Vs^n|_w, |Vs^(n-1)|_w, |U|_w on w = (thetaC + thetaH) V, calls the kernel and
     refuses its bad status; postSolve calls it before storeRestartState; Vs_.oldTime() is primed before the restore;
     maxDeltaT applies 2 eps_C1/rate through transientDt
 21  F2: the weighted sums s = theta G |dev be|, w = V s^2, w sigma^2 feed beAccuracyWeightedDt, which sets s26DtBeAcc_;
     the max form is LOGGED only (dtBeAccMax, never in a min)
 22  F3: s = (thetaC + thetaH) G dev(be), the Gauss-linear face loop (linear weights inside, coupled neighbour, patch value)
     and transportDt
 23  F4: the elastic and be bounds enter the minimum (and the binder table) as strictBoundPresented(dt_b); the accuracy
     bounds take no margin; a setTimeStep functionObject is refused (FatalError naming the entry and the reason)
 24  F5: PHASE_CLOT_S261_CONFIG echoes eps, eps_C1 and the margin; PHASE_CLOT_S261_CONTENT is printed at a main write;
     the stale "adjustDeltaT only lowers it" comment is gone

usage: python3 -B scripts/check_s26_dt_bounds.py      (exit 0 = pass, 1 = fail)
"""
from __future__ import annotations

import hashlib
import re
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "user-applications" / "phaseClotAxisymmetricFluid"
FILES = {
    "C": APP / "phaseClotAxisymmetricFluid.C",
    "H": APP / "phaseClotAxisymmetricFluid.H",
    "K": APP / "dtBoundKernel.H",
    "T": ROOT / "scripts" / "s26_dt_kernel_test.cpp",
}


def strip_comments(text: str) -> str:
    return re.sub(r"//[^\n]*", "", text)


def ns(text: str) -> str:
    return re.sub(r"\s+", "", strip_comments(text))


def fn_body(src: str, sig: str) -> str:
    s = strip_comments(src)
    i = s.index(sig)
    j = s.index("{", i)
    depth = 0
    for k in range(j, len(s)):
        depth += s[k] == "{"
        depth -= s[k] == "}"
        if depth == 0:
            return s[j:k + 1]
    raise ValueError(sig)


def body(t, sig):
    try:
        return ns(fn_body(t["C"], sig))
    except ValueError:
        return ""


_KT = {}


def _kernel_run(t, flags, define=None):
    key = hashlib.sha256((t["K"] + "\0" + t["T"] + "\0" + " ".join(flags) + str(define)).encode()).hexdigest()
    if key not in _KT:
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "dtBoundKernel.H").write_text(t["K"])
            (d / "kt.cpp").write_text(t["T"])
            cmd = ["c++", "-std=c++14"] + flags + ["-ffp-contract=off", "-I", str(d), str(d / "kt.cpp"), "-o", str(d / "kt")]
            if define:
                cmd.insert(2, f"-D{define}")
            b = subprocess.run(cmd, capture_output=True, text=True)
            if b.returncode != 0:
                _KT[key] = (None, b.stdout + b.stderr)
            else:
                r = subprocess.run([str(d / "kt")], capture_output=True, text=True)
                _KT[key] = (r.returncode, r.stdout)
    return _KT[key]


def _trap_flags():
    ver = subprocess.run(["c++", "--version"], capture_output=True, text=True).stdout
    return ["-ffp-exception-behavior=maytrap"] if "clang" in ver else []


def p_kernel(t):
    rc, out = _kernel_run(t, ["-O2"])
    return rc == 0 and "S26 KERNEL TEST PASSED" in out


def p_kernel_traps(t):
    # -O0 and -O3 in trapping-math semantics, and -O2 in the compiler's DEFAULT semantics (solver-engineer 10: Apple clang
    # -O2 without maytrap if-converted the Jacobi's 0.5/theta branch and executed it at theta = 0; a kernel that is safe
    # by construction passes there too; on gcc the default already is trapping-math)
    for flags in (["-O0"] + _trap_flags(), ["-O3"] + _trap_flags(), ["-O2"]):
        rc, out = _kernel_run(t, flags, "S26_FE_TRAPS")
        if not (rc == 0 and "FE TRAPS ON" in out and "S26 KERNEL TEST PASSED" in out):
            return False
    # the traps are live: the r <= 4 early return removed, the r <= 4 / dt 0 case divides by zero
    anchor = "    if (!(ratio > 4.0))\n    {\n        return elasticOk;\n    }\n    if (!(mobility > 0))"
    if t["K"].count(anchor) != 1:
        return False
    live = dict(t)
    live["K"] = t["K"].replace(anchor, "    if (!(mobility > 0))", 1)
    live["K"] = live["K"].replace("    if (!(dt > 0))\n    {\n        return elasticBadDenominator;\n    }\n", "", 1)
    live["K"] = live["K"].replace("    if (!(mobility > 0))\n    {\n        return elasticBadMobility;\n    }\n", "", 1)
    live["K"] = live["K"].replace("    if (!(twiceDenDt > 1e-300))\n    {\n        return elasticBadDenominator;\n    }\n", "", 1)
    rc, out = _kernel_run(live, ["-O0"] + _trap_flags(), "S26_FE_TRAPS")
    return rc is not None and rc != 0 and "S26 KERNEL TEST PASSED" not in out


def p_wave_logged(t):
    b = body(t, "phaseClotAxisymmetricFluid::maxDeltaT() const")
    return ("s25DtWave_=elasticCourant_*hMinElastic/cShear;" in b and "dt=min(dt,elasticCourant_*hMinElastic/cShear);" not in b
            and "dt=min(dt,s25DtWave_);" not in b)


def p_kv_logged(t):
    b = body(t, "phaseClotAxisymmetricFluid::maxDeltaT() const")
    return ("s25DtKV_=elasticRelaxCourant_*tauKelvinVoigt;" in b and "dt=min(dt,elasticRelaxCourant_*tauKelvinVoigt);" not in b
            and "dt=min(dt,s25DtKV_);" not in b)


def p_applied(t):
    b = body(t, "phaseClotAxisymmetricFluid::maxDeltaT() const")
    return all(x in b for x in (
        "s26DtElastic_=s26ElasticRate_>vSmall?1.0/s26ElasticRate_:great;"
        "dt=min(dt,dtBoundKernel::strictBoundPresented(s26DtElastic_));",
        "s26DtBe_=rateMaxS26>vSmall?1.0/rateMaxS26:great;",
        "dt=min(dt,dtBoundKernel::strictBoundPresented(s26DtBe_));dt=min(dt,s26DtBeAcc_);",
        "dt=min(dt,s261DtTransport_);",
        "dt=min(dt,s261DtTransient_);}returndt;",
        "dtBoundKernel::beAccuracyDt(twoSigmaC,rTauS26[celli],beAccuracyEpsilon_,dtC)&&dtC<accDtS26",
        "constdoublesigmaC=dtBoundKernel::sigmaMax3(gC);constdoubletwoSigmaC=2.0*sigmaC;",
        "reduce(rateMaxS26,maxOp<scalar>());reduce(accDtS26,minOp<scalar>());"))


def p_inputs(t):
    b = body(t, "phaseClotAxisymmetricFluid::maxDeltaT() const")
    return ("consttmp<volTensorField>tGradS26(skeletonStretchGradient());" in b
            and "consttmp<volScalarField>tRTauS26(beRelaxRateNow());" in b and "beRelax_" not in b
            and "!dtBoundKernel::bePositivityRate(bC,gC,rTauS26[celli],rateC)" in b)


def p_gradient_same(t):
    h = body(t, "phaseClotAxisymmetricFluid::skeletonStretchGradient() const")
    s = body(t, "phaseClotAxisymmetricFluid::solveElasticStrain()")
    ship = ('constsurfaceVectorFieldVsf(fvc::interpolate(Vs_));constsurfaceVectorFieldVsfFlux("VsfFlux",Vsf+mesh.Sf()*(phiS-'
            '(Vsf&mesh.Sf()))/magSqr(mesh.Sf()));tGradVs=fv::gaussGrad<vector>::gradf(VsfFlux,"gradVsflux");')
    mine = ('constsurfaceScalarFieldphiSkS26(skeletonFlux());constsurfaceVectorFieldvsFaceS26(fvc::interpolate(Vs_));'
            'constsurfaceVectorFieldvsFaceFluxS26("VsfFlux",vsFaceS26+mesh.Sf()*(phiSkS26-(vsFaceS26&mesh.Sf()))/magSqr(mesh.Sf()));'
            'returnfv::gaussGrad<vector>::gradf(vsFaceFluxS26,"gradVsflux");')
    return ship in s and "constsurfaceScalarFieldphiS(skeletonFlux());" in s and mine in h


def p_rtau_same(t):
    # S27 B (research/designs/2026-10-20-S27-ghost-network.md rev. 2 + 2.1, APPROVED 2026-10-20, section 3 B): the gate's
    # content is the INTACT network's, min(thetaIntact, thetaNetRef thI/S), at the last beRelax_ writer AND in
    # beRelaxRateNow(), operator for operator. The pre-S27 form (thetaNetRef thI/S alone) must FAIL here (mutations 7).
    h = body(t, "phaseClotAxisymmetricFluid::beRelaxRateNow() const")
    s = body(t, "phaseClotAxisymmetricFluid::solveElasticStrain()")
    last = ('noMemory=max(1.0-min(thetaIntact_,thetaNetRef_*intactShare())/dimensionedScalar("residualContent",dimless,'
            'residualChi_*skeletonVolumeFraction_),dimensionedScalar("zero",dimless,0));beRelax_=sqr(noMemory)*'
            'dimensionedScalar("rate",dimless/dimTime,beRelaxRate_);}}')
    mine = ('max(1.0-min(thetaIntact_,thetaNetRef_*intactShare())/dimensionedScalar("residualContent",dimless,'
            'residualChi_*skeletonVolumeFraction_),'
            'dimensionedScalar("zero",dimless,0)));returnvolScalarField::New("beRelaxS26",sqr(noMemoryS26)*dimensionedScalar('
            '"rate",dimless/dimTime,beRelaxRate_));')
    # the S17 A block must be the LAST assignment of beRelax_ in solveElasticStrain (nothing after it reassigns it)
    tail = s.split(last, 1)[1] if last in s else "beRelax_="
    return last in s and mine in h and "beRelax_=" not in tail and "beRelax_*=" not in tail


def p_binders(t):
    b = body(t, "phaseClotAxisymmetricFluid::prePredictor()")
    return ('constscalarlimS25[10]={s25DtFluidCo_,dtBoundKernel::strictBoundPresented(s26DtElastic_),'
            'dtBoundKernel::strictBoundPresented(s26DtBe_),s26DtBeAcc_,s261DtTransient_,s261DtTransport_,dtCarrierS25,'
            's25DtNetDiff_,s25DtMax_,s25DtGrowth_};' in b
            and 'constchar*constlimNameS25[10]={"fluidCo","elastic","be","beAccuracy","transient","transport","carrier",'
                '"netDiff","max","growth"};' in b
            and "for(labelk=1;k<10;++k)" in b and '"wave"' not in b and '"KV"' not in b
            and all(f'<<"{k}="' in b for k in ("dtWave", "dtKV", "dtKVTangent", "dtElastic", "elasticRateMax", "dtBe", "beRateMax",
                                               "dtBeAcc", "dtBeAccMax", "sigmaW", "traceShareW", "bodyFactorW", "beAccShare0",
                                               "beAccShare1", "beAccShare2", "dtTransport", "transportRate", "transportShare0",
                                               "transportShare1", "transportShare2", "dtTransient", "transientRate",
                                               "transientNum", "transientD", "transientVsNorm", "transientVsOldNorm",
                                               "transientUNorm", "transientDt", "transientDPeak", "transientCoh",
                                               "transientRateF0"))
            and "beAccPhiSG" not in b and "beAccTwoSigma" not in b)


def p_block_loop(t):
    b = body(t, "phaseClotAxisymmetricFluid::solveBlockCoupledStep()")
    i = b.find("forAll(s26F3Ratio_,celli){if(!(s26F3Ratio_[celli]>4.0)){continue;}")
    j = b.find("dtBoundKernel::projectedSkeletonMobility(aBS26[celli],bBS26[celli],cBS26[celli],dBS26[celli],fracFS26[celli],"
               "fracSS26[celli],mobS26);")
    k = b.find("if(stR!=dtBoundKernel::elasticOk){FatalErrorInFunction")
    return 0 <= i < j < k and "s26ElasticRate_=rateMaxS26;" in b and "constscalardtS26=runTime.deltaTValue();" in b


def p_f3_fill(t):
    b = body(t, "phaseClotAxisymmetricFluid::momentumPredictor()")
    return ("s26F3Ratio_=0;forAll(gamF3,celli){" in b and "s26F3Ratio_[celli]=kT/kU;if(kT/kU>rMaxF3)" in b
            and "s26PairDiag_=-fvm::laplacian(GammaBSDf,Vs_)().A()().primitiveField();" in b)


def _keys(block, how):
    return set(re.findall(how, block))


def p_persist(t):
    c = strip_comments(t["C"])
    arr = c.split("const char* const s25StateScalars[]", 1)[1].split("};", 1)[0] if "s25StateScalars[]" in c else ""
    st = body(t, "phaseClotAxisymmetricFluid::storeRestartState()")
    rs = body(t, "phaseClotAxisymmetricFluid::restoreRestartState()")
    ok = ('"s26ElasticRate"' in arr and 'd.set("s26ElasticRate",s26ElasticRate_);' in st
          and 's26ElasticRate_=d.lookup<scalar>("s26ElasticRate");' in rs
          # S26.1 F1: the lagged transient rate, in the same all-or-none table
          and '"s261TransientRate"' in arr and 'd.set("s261TransientRate",s261TransientRate_);' in st
          and 's261TransientRate_=d.lookup<scalar>("s261TransientRate");' in rs
          # S41 (design 2026-11-27-S41 section 6): the running peak DPeak, in the same all-or-none table
          and '"s41TransientDPeak"' in arr and 'd.set("s41TransientDPeak",s41TransientDPeak_);' in st
          and 's41TransientDPeak_=d.lookup<scalar>("s41TransientDPeak");' in rs
          and '<<"s41TransientDPeak="<<s41TransientDPeak_' in rs)
    # the round trip of a kernel-produced rate > 0 at writePrecision 17 (what d.set writes and d.lookup reads)
    rc, out = _kernel_run(t, ["-O2"])
    m = re.search(r"RESTART_RATE (\S+) (\S+)", out or "")
    if not (ok and m):
        return False
    m2 = re.search(r"RESTART_TRANSIENT_RATE (\S+) (\S+)", out or "")
    if not m2:
        return False
    for printed, hexed in (m.groups(), m2.groups()):
        v = float(printed)
        if not (v > 0 and float.fromhex(hexed) == v and struct.pack("<d", float(f"{v:.17g}")) == struct.pack("<d", v)):
            return False
    return True


def p_epsilon(t):
    c = ns(t["C"])
    return ('beAccuracyEpsilon_=phaseClotProperties_.lookupOrDefault<scalar>("beAccuracyEpsilon",1e-2);' in c
            and "std::isfinite(beAccuracyEpsilon_)&&beAccuracyEpsilon_>0&&beAccuracyEpsilon_<=5e-2" in c
            and 'Info<<"PHASE_CLOT_S26_CONFIG"<<"beAccuracyEpsilon="<<beAccuracyEpsilon_' in c)


def p_comment(t):
    return "// NOT A DEFAULT. If it were on by default" not in t["C"] and "// UNCONDITIONAL: it runs on every step" in t["C"]


def p_segregated(t):
    """S26 (CE ruling 2026-10-17, solver-engineer 08b), re-aimed by S40.3 (design 2026-11-26-S40 section 3, RT03 C6):
    the constructor refuses every coupling but blockCoupled, an absent key included (the key has no default), before
    the S19 CONFIG line, with ONE FatalError that names the key and the reason; no s19BlockCoupled() predicate remains."""
    c = ns(t["C"])
    k = c.find('lookupOrDefault<word>("momentumPressureCoupling",word::null)')
    i = c.find('if(momentumPressureCoupling_!="blockCoupled"){FatalErrorInFunction<<"phaseClotPropertieskey`momentumPressureCoupling`=\'"')
    e = c.find("<<exit(FatalError);}", i)
    j = c.find('Info<<"PHASE_CLOT_S19_CONFIG"')
    refusal = c[i:e]
    return (0 <= k < i < e < j and c.count('momentumPressureCoupling_!="blockCoupled"') == 1
            and "anabsent" in refusal and "keyisrefusedtoo" in refusal
            and "s19BlockCoupled" not in c and "s19BlockCoupled" not in ns(t["H"]))


# solver-engineer 10 (verification 09: a floor `dt = max(dt, 1e-7)`, a mask `phiS < 1e-3` in the be loop and a factor
# `rateC *= 0.5` all passed the guard). The two S26 blocks are pinned WHOLE, comments stripped and whitespace removed, by
# the sha256 of that text: any inserted floor, mask, factor or cap changes it. An intended edit re-pins it (the failure
# prints the new digest) and must be reviewed as a design change.
S26_BLOCKS = {
    # maxDeltaT(): from the netDiff log assignment that precedes the S26 block through `return dt;`
    "be": ("phaseClotAxisymmetricFluid::maxDeltaT() const",
           "s25DtNetDiff_=explicitDiffusionRate_>vSmall?0.2/explicitDiffusionRate_:great;}",
           "dt=min(dt,s261DtTransient_);}returndt;",
           # S27 E (design 2026-10-20-S27 section 3 E, CE ruling R-E1): the block gains ONLY the log-only largest-term
           # cells of dtBeAcc and dtTransport (beAccTermMaxS27/beAccCellS27 -> s27BeAccCell_, advTermMaxS27/advCellS27 ->
           # s27TransportCell_); no dt arithmetic changed. Pre-S27 digest 32470b6082726fe220b62723b5ec802afb01fd547fc037c8acba264e7e212a24.
           "e1880d54b091bdf2d81485d7ec682509c74d09448d4617ee808be35988a8242c"),
    # solveBlockCoupledStep(): the S26 elastic-rate block, brace to brace
    "elastic": ("phaseClotAxisymmetricFluid::solveBlockCoupledStep()",
                "{constscalarField&aBS26=AblkB.primitiveField();",
                "s26ElasticMu_=muCellS26;}",
                "96ba6136cefb3dd1062587a5b0935e5d353bb64ed01c4d04dc72aaa5453896c5"),
}


def _block(t, key):
    sig, a, b, _ = S26_BLOCKS[key]
    s = body(t, sig)
    i = s.find(a)
    j = s.find(b, i) if i >= 0 else -1
    if i < 0 or j < 0 or s.count(a) != 1 or s.count(b) != 1:
        return None
    return s[i:j + len(b)]


def _pinned(t, key):
    blk = _block(t, key)
    if blk is None:
        return False
    return hashlib.sha256(blk.encode()).hexdigest() == S26_BLOCKS[key][3]


def p_be_block_pinned(t):
    return _pinned(t, "be")


def p_elastic_block_pinned(t):
    return _pinned(t, "elastic")


# Every write of the four S26 members, in source order: the constructor's primes, maxDeltaT's three, the block's store and
# the restore. A scale or floor written anywhere else (outside the pinned blocks) changes this list. S41 (verification 09
# V5): DPeak's cold seed 0, restore and running max are in it too, so a dropped seed (an uninitialised peak) FAILs.
S26_WRITES = (
    "s26ElasticRate_=0;", "s26DtElastic_=great;", "s26DtBe_=great;", "s26DtBeAcc_=great;", "s261TransientRate_=0;",
    "s41TransientDPeak_=0;", "s261DtTransient_=great;", "s261DtTransport_=great;",
    "s26DtElastic_=s26ElasticRate_>vSmall?1.0/s26ElasticRate_:great;", "s26DtBe_=rateMaxS26>vSmall?1.0/rateMaxS26:great;",
    "s26DtBeAcc_=dtBoundKernel::beAccuracyWeightedDt(sumWS261,sumWSigS261,beAccuracyEpsilon_,dtWS261,sigmaWS261)?dtWS261:great;",
    "s261DtTransport_=dtBoundKernel::transportDt(sumAdvS261,sumSS261,beAccuracyEpsilon_,dtTS261,rateTS261)?dtTS261:great;",
    "s261DtTransient_=dtBoundKernel::transientDt(s261TransientRate_,dtBoundKernel::transientEpsilon(beAccuracyEpsilon_),"
    "dtCS261)?dtCS261:great;",
    "s26ElasticRate_=rateMaxS26;", 's26ElasticRate_=d.lookup<scalar>("s26ElasticRate");',
    's261TransientRate_=d.lookup<scalar>("s261TransientRate");', 's41TransientDPeak_=d.lookup<scalar>("s41TransientDPeak");',
    "s41TransientDPeak_=max(s41TransientDPeak_,denT);", "s261TransientRate_=rateS41;",
)


def p_writers(t):
    c = ns(t["C"])
    names = (r"(?<![\w.])(?:s26ElasticRate_|s26DtElastic_|s26DtBe_|s26DtBeAcc_|s261TransientRate_|s261DtTransient_|s261DtTransport_"
             r"|s41TransientDPeak_)")
    writes = tuple(m.group(0) for m in re.finditer(names + r"=(?!=)[^;]*;", c))
    compound = re.findall(names + r"(?:[-+*/]=|\+\+|--)", c) + re.findall(r"(?:\+\+|--)" + names, c)
    return writes == S26_WRITES and not compound


def p_jacobi(t):
    """solver-engineer 10 + T3-12 (OI-84): the Jacobi rotation tangent has no branch and never forms theta =
    D/(2 apq), which overflowed at a subnormal apq; its divisor |D| + hypot(D, 2 apq) is > 0 wherever apq != 0."""
    k = ns(t["K"])
    return ("constdoubleD=m[q][q]-m[p][p];constdoublet=(D>=0?2.0:-2.0)*apq/(std::fabs(D)+std::hypot(D,2.0*apq));" in k
            and "(m[q][q]-m[p][p])/" not in k and "/theta" not in k and "theta*theta" not in k
            and k.count("std::hypot(") == 1)


PREDICATES = (
    ("kernel host test: closed forms, maps, refusals, iA_S bit-for-bit", p_kernel),
    ("kernel host test with FE traps on (-O0, -O3 trapping-math; -O2 default) exits 0; traps live", p_kernel_traps),
    ("dtWave logged, not applied", p_wave_logged),
    ("dtKV logged, not applied", p_kv_logged),
    ("maxDeltaT applies elastic (lagged, guarded), be and beAccuracy", p_applied),
    ("the be bounds read the stretch gradient and rTau rebuilt now, not beRelax_", p_inputs),
    ("skeletonStretchGradient == solveElasticStrain's tGradVs", p_gradient_same),
    ("beRelaxRateNow == solveElasticStrain's last beRelax_ assignment", p_rtau_same),
    ("binder array: applied limits only; logged keys printed", p_binders),
    ("block loop: r <= 4 skipped before any division; bad denominator refused", p_block_loop),
    ("momentumPredictor writes r (zeroed) and g", p_f3_fill),
    ("s26ElasticRate persisted all-or-none and round-trips at 17 digits", p_persist),
    ("beAccuracyEpsilon default, refusal and echo", p_epsilon),
    ("rescale comment corrected", p_comment),
    ("every coupling but blockCoupled refused, absent included (S26, S40.3; FatalError, key and reason)", p_segregated),
    ("maxDeltaT's S26 block pinned whole (no floor, mask, factor or cap)", p_be_block_pinned),
    ("solveBlockCoupledStep's S26 elastic block pinned whole", p_elastic_block_pinned),
    ("the S26 members are written only at their nine sites (no scale or floor elsewhere)", p_writers),
    ("Jacobi tangent branch-free and theta-free: hypot(D, 2 apq)", p_jacobi),
)

MUTATIONS = (
    ("K", "    rate = aPrime*(ratio - 4.0)/twiceDenDt;", "    rate = aPrime*(ratio - 2.0)/twiceDenDt;", 0),
    ("K", "            xs[i][j] = x[i][j] + x[j][i] + (i == j ? relaxRate : 0.0);",
     "            xs[i][j] = x[i][j] + x[j][i];", 0),
    ("K", "    const double den = twoSigma - twoEps*relaxRate;", "    const double den = 0.5*twoSigma - twoEps*relaxRate;", 0),
    ("K", "    if (!(twiceDenDt > 1e-300))\n    {\n        return elasticBadDenominator;\n    }\n", "", 1),
    ("C", "                s25DtWave_ = elasticCourant_*hMinElastic/cShear;\n",
     "                s25DtWave_ = elasticCourant_*hMinElastic/cShear;\n                dt = min(dt, s25DtWave_);\n", 2),
    ("C", "                s25DtKV_ = elasticRelaxCourant_*tauKelvinVoigt;\n",
     "                s25DtKV_ = elasticRelaxCourant_*tauKelvinVoigt;\n                dt = min(dt, s25DtKV_);\n", 3),
    ("C", "            dt = min(dt, s26DtBeAcc_);\n", "", 4),
    ("C", "            const scalarField& rTauS26 = tRTauS26().primitiveField();\n",
     "            const scalarField& rTauS26 = beRelax_.primitiveField();\n", 5),
    ("C", "      + mesh.Sf()*(phiSkS26 - (vsFaceS26 & mesh.Sf()))/magSqr(mesh.Sf())\n", "      + 0*mesh.Sf()\n", 6),
    # S27 B: beRelaxRateNow() loses intactShare inside the min (the S17 A rule)
    ("C", "          - min(thetaIntact_, thetaNetRef_*intactShare())\n           /dimensionedScalar\n            (\n"
          "                \"residualContent\", dimless,\n"
          "                residualChi_*skeletonVolumeFraction_\n            ),\n            dimensionedScalar(\"zero\", dimless, 0)\n        )\n    );\n"
          "    return volScalarField::New",
     "          - min(thetaIntact_, thetaNetRef_)\n           /dimensionedScalar\n            (\n"
     "                \"residualContent\", dimless,\n"
     "                residualChi_*skeletonVolumeFraction_\n            ),\n            dimensionedScalar(\"zero\", dimless, 0)\n        )\n    );\n"
     "    return volScalarField::New", 7),
    # S27 B: beRelaxRateNow() reverted to the pre-S27 gate (thetaNetRef thI/S, no thetaIntact)
    ("C", "          - min(thetaIntact_, thetaNetRef_*intactShare())\n           /dimensionedScalar\n            (\n"
          "                \"residualContent\", dimless,\n"
          "                residualChi_*skeletonVolumeFraction_\n            ),\n            dimensionedScalar(\"zero\", dimless, 0)\n        )\n    );\n"
          "    return volScalarField::New",
     "          - thetaNetRef_*intactShare()\n           /dimensionedScalar\n            (\n"
     "                \"residualContent\", dimless,\n"
     "                residualChi_*skeletonVolumeFraction_\n            ),\n            dimensionedScalar(\"zero\", dimless, 0)\n        )\n    );\n"
     "    return volScalarField::New", 7),
    # S27 B: the last beRelax_ writer (solveElasticStrain) reverted to the pre-S27 gate
    ("C", "              - min(thetaIntact_, thetaNetRef_*intactShare())\n               /dimensionedScalar\n",
     "              - thetaNetRef_*intactShare()\n               /dimensionedScalar\n", 7),
    ("C", '                "fluidCo", "elastic", "be", "beAccuracy", "transient",',
     '                "fluidCo", "wave", "be", "beAccuracy", "transient",', 8),
    ("C", "            if (!(s26F3Ratio_[celli] > 4.0))\n", "            if (!(s26F3Ratio_[celli] > 2.0))\n", 9),
    ("C", "                            s26F3Ratio_ = 0;\n", "", 10),
    ("C", '    d.set("s26ElasticRate", s26ElasticRate_);\n', "", 11),
    ("C", "         && beAccuracyEpsilon_ <= 5e-2\n", "         && beAccuracyEpsilon_ <= 1e9\n", 12),
    ("C", "    // UNCONDITIONAL: it runs on every step", "    // NOT A DEFAULT. If it were on by default", 13),
    # S40.3: the one mode refusal disabled
    ("C", '    if (momentumPressureCoupling_ != "blockCoupled")\n', "    if (false)\n", 14),
    # solver-engineer 10: verification 09's survivors, each now CAUGHT
    ("C", "            dt = min(dt, dtBoundKernel::strictBoundPresented(s26DtElastic_));\n",
     "            dt = min(dt, dtBoundKernel::strictBoundPresented(s26DtElastic_));\n            dt = max(dt, 1e-7);\n", 15),
    ("C", "                const tensor& gT = gradS26[celli];\n",
     "                if (phiSkS26[celli] < 1e-3) { continue; }\n                const tensor& gT = gradS26[celli];\n", 15),
    ("C", "                if (rateC > rateMaxS26)\n", "                rateC *= 0.5;\n                if (rateC > rateMaxS26)\n", 15),
    ("C", '                        << "S26 be positivity bound: be is not SPD in cell "', '                        << "x "', 15),
    ("C", "        return dt;\n    }\n", "        dt = max(dt, 1e-7);\n        return dt;\n    }\n", 15),
    ("C", "            if (rateS26 > rateMaxS26)\n", "            rateS26 *= 0.5;\n            if (rateS26 > rateMaxS26)\n", 16),
    ("C", "        s26ElasticRate_ = rateMaxS26;\n", "        s26ElasticRate_ = min(rateMaxS26, 1e4);\n", 16),
    ("C", "    const surfaceScalarField AfB(fvc::interpolate(AblkB));\n",
     "    s26ElasticRate_ *= 0.5;\n    const surfaceScalarField AfB(fvc::interpolate(AblkB));\n", 17),
    ("C", "    const surfaceScalarField AfB(fvc::interpolate(AblkB));\n",
     "    s26ElasticRate_ = max(s26ElasticRate_, 0.0);\n    const surfaceScalarField AfB(fvc::interpolate(AblkB));\n", 17),
    ("K", "    const double twiceDenDt = 2.0*(1.0 - aPrime + muPrime)*dt;", "    const double twiceDenDt = 2.0*(1.0 - aPrime)*dt;", 0),
    ("K", "    muPrime = mobility*fracS/dt;", "    muPrime = mobility*fracS*dt;", 0),
    ("K", "    if (!(ratio > 4.0))\n    {\n        return elasticOk;\n    }\n    if (!(mobility > 0))",
     "    if (!(ratio > 5.0))\n    {\n        return elasticOk;\n    }\n    if (!(mobility > 0))", 0),
    # T3-12: the theta form shipped until 2026-11-16 (it overflows at apq = 1e-310)
    ("K", "                const double D = m[q][q] - m[p][p];\n                const double t =\n"
     "                    (D >= 0 ? 2.0 : -2.0)*apq\n                   /(std::fabs(D) + std::hypot(D, 2.0*apq));",
     "                const double theta = (m[q][q] - m[p][p])/(2.0*apq);\n                const double t =\n"
     "                    (theta >= 0 ? 1.0 : -1.0)\n                   /(std::fabs(theta) + std::hypot(theta, 1.0));", 18),
)


# ---- S26.1 (solver-engineer 09) -----------------------------------------------------------------------------------------
def p_s261_transient(t):
    u = body(t, "phaseClotAxisymmetricFluid::updateTransientRate()")
    post = body(t, "phaseClotAxisymmetricFluid::postSolve()")
    c = ns(t["C"])
    ctor_tail = c.split("Vs_.oldTime();", 1)
    return (all(x in u for x in (
        "constvectorField&vsOldT=Vs_.oldTime().primitiveField();",
        "constscalarwT=(thCT[celli]+thHT[celli])*volT[celli];",
        "sumDiffT+=wT*magSqr(vsNewT[celli]-vsOldT[celli]);sumNewT+=wT*magSqr(vsNewT[celli]);"
        "sumOldT+=wT*magSqr(vsOldT[celli]);sumUT+=wT*magSqr(uT[celli]);",
        "s261TransientDt_=runTime.deltaTValue();",
        "constintstT=dtBoundKernel::transientRate(s261TransientNum_,s261TransientVsNorm_,s261TransientVsOldNorm_,"
        "s261TransientUNorm_,s261TransientDt_,rateT,denT);",
        "if(stT!=dtBoundKernel::transientOk){FatalErrorInFunction",
        # S41 (design 2026-11-27-S41 section 3): DPeak = running max of D, S37's F2, the two-part kernel, its refusal
        "constvectordVsS41=vsNewT[celli]-vsOldT[celli];sumWS41+=wT;sumWdS41+=wT*dVsS41;",
        "reduce(sumWS41,sumOp<scalar>());reduce(sumWdS41,sumOp<vector>());",
        "s261TransientD_=denT;s41TransientDPeak_=max(s41TransientDPeak_,denT);"
        "s41TransientF2_=sumWS41>0?mag(sumWdS41)/std::sqrt(sumWS41):scalar(0);s41TransientRateF0_=rateT;",
        "constintstS41=dtBoundKernel::transientRateTwoPart(s261TransientNum_,s41TransientF2_,denT,s41TransientDPeak_,"
        "s261TransientDt_,rateS41);",
        "if(stS41!=dtBoundKernel::transientOk){FatalErrorInFunction",
        "s261TransientRate_=rateS41;s261TransientInputsKnown_=true;"))
        and "updateTransientRate();" in post and post.index("updateTransientRate();") < post.index("storeRestartState();")
        and c.count("Vs_.oldTime();") == 1 and len(ctor_tail) == 2 and ctor_tail[1].startswith("restoreRestartState();}"))


def p_s261_weighted(t):
    b = body(t, "phaseClotAxisymmetricFluid::maxDeltaT() const")
    return (all(x in b for x in (
        "constscalarthS261=thCS261[celli]+thHS261[celli];constscalarsS261=thS261*GS26[celli]*mag(dev(bT));"
        "constscalarwS261=volS261[celli]*sqr(sS261);constscalarwSigS261=wS261*sqr(sigmaC);",
        "sumWS261+=wS261;sumWSigS261+=wSigS261;",
        "reduce(sumWS261,sumOp<scalar>());reduce(sumWSigS261,sumOp<scalar>());",
        "s261DtBeAccMax_=accDtS26;"))
        and "dt=min(dt,s261DtBeAccMax_)" not in b and "dt=min(dt,accDtS26)" not in b and "phiSkS26" not in b)


def p_s261_transport(t):
    b = body(t, "phaseClotAxisymmetricFluid::maxDeltaT() const")
    return all(x in b for x in (
        'constvolSymmTensorFieldsS261("s261TransportContent",(thetaC_+thetaH_)*GField_*dev(be_));',
        "constsymmTensorsf=wfIS261[facei]*sIS261[o]+(1.0-wfIS261[facei])*sIS261[nb];"
        "advS261[o]+=(VsIS261[o]&SfIS261[facei])*sf;advS261[nb]-=(VsIS261[nb]&SfIS261[facei])*sf;",
        "spS261.coupled()?symmTensorField(fpS261.weights()*spS261.patchInternalField()+(1.0-fpS261.weights())"
        "*spS261.patchNeighbourField()):symmTensorField(spS261)",
        "advS261[o]+=(VsIS261[o]&SfpS261[facei])*sfpS261[facei];",
        "constscalara2S261=magSqr(advS261[celli])/volS261[celli];",
        "sumSS261+=volS261[celli]*magSqr(sIS261[celli]);",
        "reduce(sumAdvS261,sumOp<scalar>());reduce(sumSS261,sumOp<scalar>());"))


def p_s261_margin(t):
    b = body(t, "phaseClotAxisymmetricFluid::maxDeltaT() const")
    c = ns(t["C"])
    i = c.find('if(dtBoundKernel::timeStepSetter(typeS261)){FatalErrorInFunction<<"controlDictfunctionsentry`"')
    j = c.find("<<exit(FatalError);", i)
    return (b.count("dtBoundKernel::strictBoundPresented(") == 2
            and "strictBoundPresented(s26DtBeAcc_)" not in c and "strictBoundPresented(s261Dt" not in c
            and 0 <= i < j and "whichisrefusedunder" in c[i:j] and "S26.1:itsetsdeltaTdirectly" in c[i:j]
            and 'constwordtypeS261=iterS261().dict().lookupOrDefault<word>("type",word::null);' in c)


def p_s261_log(t):
    c = ns(t["C"])
    post = body(t, "phaseClotAxisymmetricFluid::postSolve()")
    raw = t["C"]
    k = raw.find("void Foam::solvers::phaseClotAxisymmetricFluid::prePredictor()")
    pre = raw[k:raw.find("\nvoid Foam::solvers", k + 10)] if k >= 0 else ""   # comments kept: the corrected comment
    return ('Info<<"PHASE_CLOT_S261_CONFIG"<<"beAccuracyEpsilon="<<beAccuracyEpsilon_<<"transientEpsilon="'
            '<<dtBoundKernel::transientEpsilon(beAccuracyEpsilon_)' in c
            and '<<"strictBoundMargin="<<dtBoundKernel::strictBoundMargin' in c
            and "if(runTime.writeTime()){reportContentMoments();}" in post
            and '"PHASE_CLOT_S261_CONTENTstep="' in c
            and "Time::adjustDeltaT only lowers it" not in pre and "RAISES it by < 1%/k" in pre)


PREDICATES = PREDICATES + (
    ("S26.1 F1 + S41: the transient rate's sums, kernels and refusals; postSolve order; Vs.oldTime primed", p_s261_transient),
    ("S26.1 F2: the content-weighted beAccuracy sums; the max form logged only", p_s261_weighted),
    ("S26.1 F3: s = theta G dev(be) and its Gauss-linear advection face loop", p_s261_transport),
    ("S26.1 F4: the strict bounds /1.01 only; setTimeStep refused", p_s261_margin),
    ("S26.1 F5: the config and content lines; the stale adjustDeltaT comment corrected", p_s261_log),
)

MUTATIONS = MUTATIONS + (
    # F4: OpenFOAM's literal mutated in the kernel's replay (design section 5: "a mutated 0.98 literal must FAIL"), and
    # the margin loosened: the kernel test FAILs on each
    ("K", "const double adjustDeltaTRoundUp = 0.99;", "const double adjustDeltaTRoundUp = 0.98;", 0),
    ("K", "const double strictBoundMargin = 1.01;", "const double strictBoundMargin = 1.005;", 0),
    # F1's guard deleted: the numerator-0 / D-0 cases divide (traps live) or the status is lost
    ("K", "    if (!(denominator > 0) || !(dt > 0))\n    {\n        return transientBadDenominator;\n    }\n", "", 1),
    ("K", "    return 0.5*eps;\n", "    return eps;\n", 0),
    # F2: the root form's factor; F3: the 2 eps
    ("K", "    dt = eps/sigmaW;\n", "    dt = 2.0*eps/sigmaW;\n", 0),
    ("K", "    rate = std::sqrt(sumAdvection2)/normS;\n", "    rate = sumAdvection2/normS;\n", 0),
    # solver: each S26.1 site
    ("C", "        sumDiffT += wT*magSqr(vsNewT[celli] - vsOldT[celli]);\n",
     "        sumDiffT += magSqr(vsNewT[celli] - vsOldT[celli]);\n", 19),
    ("C", "    updateTransientRate();\n", "", 19),
    ("C", "    Vs_.oldTime();\n\n    // S25 C: LAST", "\n    // S25 C: LAST", 19),
    ("C", "                const scalar wS261 = volS261[celli]*sqr(sS261);\n",
     "                const scalar wS261 = volS261[celli]*sS261;\n", 20),
    ("C", "            s261DtBeAccMax_ = accDtS26;\n", "            s261DtBeAccMax_ = accDtS26;\n            dt = min(dt, accDtS26);\n", 20),
    ("C", "                advS261[nb] -= (VsIS261[nb] & SfIS261[facei])*sf;\n",
     "                advS261[nb] += (VsIS261[nb] & SfIS261[facei])*sf;\n", 21),
    ("C", "            dt = min(dt, dtBoundKernel::strictBoundPresented(s26DtBe_));\n", "            dt = min(dt, s26DtBe_);\n", 22),
    ("C", "            if (dtBoundKernel::timeStepSetter(typeS261))\n", "            if (false)\n", 22),
    ("C", "    if (runTime.writeTime())\n    {\n        reportContentMoments();\n    }\n", "", 23),
    ("C", "        // set this limit). S26.1 (design F5): Time::adjustDeltaT (OpenFOAM-13\n",
     "        // set this limit). Time::adjustDeltaT only lowers it (OpenFOAM-13\n", 23),
    ("C", '    d.set("s261TransientRate", s261TransientRate_);\n', "", 11),
    # S41 (design 2026-11-27-S41 sections 3, 6, 7): the kernel's refusal and terms (the kernel test FAILs), the running
    # peak replaced by the current D, the coherent sum unweighted, the DPeak store dropped
    ("K", "    if (!(D > 0) || !(dPeak >= D) || !(dt > 0))\n", "    if (!(D > 0) || !(dt > 0))\n", 0),
    ("K", "    rate = std::fmax(num/dPeak, f2/D)/dt;\n", "    rate = std::fmax(num/D, f2/D)/dt;\n", 0),
    ("K", "    rate = std::fmax(num/dPeak, f2/D)/dt;\n", "    rate = std::fmax(num/dPeak, 2.0*f2/D)/dt;\n", 0),
    ("C", "    s41TransientDPeak_ = max(s41TransientDPeak_, denT);\n", "    s41TransientDPeak_ = denT;\n", 19),
    ("C", "        sumWdS41 += wT*dVsS41;\n", "        sumWdS41 += dVsS41;\n", 19),
    ("C", '    d.set("s41TransientDPeak", s41TransientDPeak_);\n', "", 11),
    ("C", "            dt = min(dt, s261DtTransient_);\n", "", 4),
    # verification 09 V5: the DPeak cold seed dropped (an uninitialised peak), its RESTART print dropped
    ("C", "    s41TransientDPeak_ = 0;\n", "", 17),
    ("C", '        << " s41TransientDPeak=" << s41TransientDPeak_\n', "", 11),
)


def p_s33_binder(t):
    # S33 F3 (design 2026-11-18-S33 section 2.3): binder names the argmin on every step, trim= (deltaT over it) right
    # after it, and minBoundCell still receives the trim condition in its own variable (ruling R-E1).
    b = body(t, "phaseClotAxisymmetricFluid::prePredictor()")
    # verification 14 F3a: the argmin loop itself ('<' over all 10 applied bounds), and argS25 set nowhere else
    return ('constscalarlimS25[10]=' in b and 'constchar*constlimNameS25[10]=' in b
            and 'labelargS25=0;for(labelk=1;k<10;++k){if(limS25[k]<limS25[argS25]){argS25=k;}}' in b
            and b.count('argS25=') == 2
            and 'constboolwriteAlignS25=dtS25<limS25[argS25]*(1.0-1e-12);' in b
            and 'constscalartrimS25=limS25[argS25]>0?dtS25/limS25[argS25]:scalar(-1);' in b
            and '<<"binder="<<limNameS25[argS25]<<"trim="<<trimS25<<"threads="' in b
            and '"writeAlign"' not in b
            and 'dtBoundKernel::minBoundCell(int(argS25),writeAlignS25,cellsS27)' in b)


PREDICATES = PREDICATES + (
    ("S33 F3: binder is the argmin, trim= after it; minBoundCell keeps the trim condition", p_s33_binder),
)
_S33 = len(PREDICATES) - 1

MUTATIONS = MUTATIONS + (
    ("C", '                << " binder=" << limNameS25[argS25]\n',
     '                << " binder="\n                << (writeAlignS25 ? "writeAlign" : limNameS25[argS25])\n', _S33),
    ("C", '                << " trim=" << trimS25\n', "", _S33),
    ("C", "                limS25[argS25] > 0 ? dtS25/limS25[argS25] : scalar(-1);\n",
     "                dtS25/limS25[argS25];\n", _S33),
    ("C", "                    int(argS25), writeAlignS25, cellsS27\n", "                    int(argS25), false, cellsS27\n", _S33),
    # F3a (verification 14): binder = argmax; the loop skips the last bound; argS25 reset after the loop
    ("C", "                if (limS25[k] < limS25[argS25]) { argS25 = k; }\n",
     "                if (limS25[k] > limS25[argS25]) { argS25 = k; }\n", _S33),
    ("C", "            label argS25 = 0;\n            for (label k = 1; k < 10; ++k)\n",
     "            label argS25 = 0;\n            for (label k = 1; k < 9; ++k)\n", _S33),
    ("C", "            const bool writeAlignS25 =\n",
     "            argS25 = 0;\n            const bool writeAlignS25 =\n", _S33),
)


def run(texts) -> list[bool]:
    return [bool(p(texts)) for _, p in PREDICATES]


def main() -> int:
    texts = {k: p.read_text() for k, p in FILES.items()}
    ok = True
    live = run(texts)
    for (name, _), r in zip(PREDICATES, live):
        print(("PASS " if r else "FAIL ") + name)
        ok &= r
    for key in S26_BLOCKS:
        blk = _block(texts, key)
        d = hashlib.sha256(blk.encode()).hexdigest() if blk is not None else None
        if d != S26_BLOCKS[key][3]:
            print(f"     the {key} block's digest is {d} (pinned {S26_BLOCKS[key][3]}): review the edit as a design change")
    ctl = dict(texts)
    ctl["C"] = ctl["C"] + "\n// control edit\n"
    if run(ctl) != live:
        print("FAIL the no-op control edit changed a predicate")
        ok = False
    covered = set()
    for f, old, new, idx in MUTATIONS:
        n = texts[f].count(old)
        if n != 1:
            print(f"FAIL mutation anchor for predicate {idx} occurs {n} times (must be 1): {old[:60]!r}")
            ok = False
            continue
        mut = dict(texts)
        mut[f] = texts[f].replace(old, new, 1)
        caught = not run(mut)[idx]
        print(("CAUGHT " if caught else "MISSED ") + f"planted defect -> {PREDICATES[idx][0]}")
        ok &= caught
        covered.add(idx)
    if covered != set(range(len(PREDICATES))):
        print(f"FAIL predicates without a planted defect: {sorted(set(range(len(PREDICATES))) - covered)}")
        ok = False
    print("S26 GUARD PASSED" if ok else "S26 GUARD FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
