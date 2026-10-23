// S27 host kernel test, part 1 (design research/designs/2026-10-20-S27-ghost-
// network.md rev. 2 + amendment 2.1, APPROVED by Alireza 2026-10-20, section 6
// "Offline" and R2/R4b; docket research/investigations/20261020-0606-
// 20261019-b86-l23-session1/):
//
//   K1-D  dtBoundKernel::appliedNetworkSlope, the S25 bound's slope the solver
//         calls (.C solveBlockCoupledStep, S25 D block): iS = 1 is shipped;
//         the debris fixture keeps the shipped slope and the applied network
//         pressure bitwise; the tension fixture is iS x shipped; the exact tie
//         a = phi0 is shipped; the slope equals the one-sided finite
//         difference of the applied pressure on each branch.
//   K1-B  the be memory gate rTau = rate max(1 - min(thI, ref iS)/RC, 0)^2,
//         .C solveElasticStrain (the last beRelax_ writer) and beRelaxRateNow(),
//         replicated operator for operator: g_B >= g_ship on a grid; thI = 0
//         gives rTau = rate; shipped bitwise where thI >= ref iS; a ghost
//         relaxes.
//   E     dtBoundKernel::logRatioOrNone (thetaIntact/RC) and refThetaRatio
//         (CE ruling R-E2) on a lumen fixture with theta = 0 (-1, no division
//         by 0) and a denormal theta = 4e-320 with ref 0.06 (1e300, no
//         overflow); argmaxPositive and minBoundCell (R-E1). With -DS27_FE_TRAPS the whole run executes
//         with divide-by-zero, invalid and overflow TRAPPED (as FOAM_SIGFPE
//         does on the VM); the driver runs it in a child and reads the signal.
//
// Compiled by scripts/s27_kernel_tests.py with
// `c++ -std=c++14 -O2 -ffp-contract=off -I <kernel dir>`; prints
// "S27 DT KERNEL TEST PASSED" on success and exits 1 on any FAIL.
// The driver PLANTS each negative (a mutated copy of dtBoundKernel.H, or one
// of the -D switches below) and requires the run to FAIL:
//   -DS27_PLANT_A          the network weight on thetaIntact at the FORCE
//                          (rev. 1's A, min(1, min(thI, ref)/RC)): the debris
//                          fixture's pressure must stop being shipped.
//   -DS27_K1B_SHIPPED      the gate on ref iS (the shipped S17 form).
//   -DS27_K1B_MAX          the gate on max(thI, ref iS) (stiffer than shipped).
#include "dtBoundKernel.H"
#include "fibreReleaseKernel.H"
#include "networkPressureKernel.H"

#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#if defined(__APPLE__) && (defined(__x86_64__) || defined(__i386__))
#include <xmmintrin.h>
#endif

#ifdef S27_FE_TRAPS
static void enableTraps()
{
#if defined(__linux__)
    feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
#elif defined(__APPLE__) && defined(__aarch64__)
    fenv_t env;
    fegetenv(&env);
    env.__fpcr |= __fpcr_trap_divbyzero | __fpcr_trap_invalid | __fpcr_trap_overflow;
    fesetenv(&env);
#elif defined(__APPLE__)
    _MM_SET_EXCEPTION_MASK(_MM_GET_EXCEPTION_MASK()
        & ~(_MM_MASK_DIV_ZERO | _MM_MASK_INVALID | _MM_MASK_OVERFLOW));
#else
#error "no FP-trap mechanism for this platform"
#endif
}
#endif

static int fails = 0;

static void expect(const char* what, bool ok, double a = 0, double b = 0)
{
    std::printf("%s %s (%.17g, %.17g)\n", ok ? "PASS" : "FAIL", what, a, b);
    if (!ok) { ++fails; }
}

static bool rel(double a, double b, double tol)
{
    return std::fabs(a - b) <= tol*std::fabs(b);
}

// ---- the solver's own constants and expressions, operator for operator ----
// phi0 = skeletonVolumeFraction, pm = networkPole() (1 under LT), RC =
// residualChi*phi0, Kn = networkPressureCoeff*gD*G.
static const double phi0 = 0.25, pm = 1.0, residualChi = 1e-3;
static const double RC = residualChi*phi0;
static const double Kn = 500.0;
static const double beRate = 1e6;   // beRelaxRate_

// .C S25 D block: dpdaS25 (sqr = x*x)
static inline double sq(double x) { return x*x; }
static double dpdaOf(double a)
{
    return Kn*(pm - phi0)*(sq(a - phi0) + phi0*(pm - phi0))/sq(a*(pm - a));
}

// .C S25 D block: wPiS25 under networkPresence, min(1.0, ref/RC)
static double wPiOf(double ref)
{
    return std::fmin(1.0, ref/RC);
}

// intactShare() cellwise: fibreReleaseKernel::shares' aI
static double iSOf(double thI, double thP, double thB)
{
    double aI, aP, omd;
    fibreReleaseKernel::shares(thI, thP, thB, aI, aP, omd);
    return aI;
}

// The applied network pressure, networkPartialPressure() =
// networkPressureDamaged(networkPresence()*networkPressure()) cellwise, with
// qByS = frozenPressureShare(qP, S, false) = 0: w p -> max(w p, 0) +
// iS min(w p, 0). The force sites are NOT changed by S27; this is their
// cellwise form, the operator the bound must price.
static double appliedPressure(double thI, double ref, double iS, double a)
{
#ifdef S27_PLANT_A
    // rev. 1's A: the weight on the INTACT network at the force
    const double w = std::fmin(1.0, std::fmin(thI, ref)/RC);
#else
    (void)thI;
    const double w = wPiOf(ref);
#endif
    const double p = w*networkPressureKernel::convexExcessPressure(Kn, pm, phi0, a);
    return std::fmax(p, 0.0) + iS*std::fmin(p, 0.0);
}
// the shipped expression of the same force (S16 D / S17 A), for the
// bitwise comparison
static double shippedPressure(double ref, double iS, double a)
{
    const double p = wPiOf(ref)*networkPressureKernel::convexExcessPressure(Kn, pm, phi0, a);
    return std::fmax(p, 0.0) + iS*std::fmin(p, 0.0);
}

static double slopeOf(double ref, double iS, double a)
{
    return dtBoundKernel::appliedNetworkSlope(wPiOf(ref), dpdaOf(a), a, phi0, iS);
}

// ---- K1-B: .C L8463 / beRelaxRateNow(), operator for operator ----
static double fmin2(double x, double y) { return x < y ? x : y; }   // Foam::min
static double fmax2(double x, double y) { return x > y ? x : y; }   // Foam::max
static double rTauShipped(double thI, double ref, double iS)
{
    (void)thI;
    const double noMemory = fmax2(1.0 - ref*iS/RC, 0.0);
    return sq(noMemory)*beRate;
}
static double rTauS27(double thI, double ref, double iS)
{
#if defined(S27_K1B_SHIPPED)
    return rTauShipped(thI, ref, iS);
#elif defined(S27_K1B_MAX)
    const double noMemory = fmax2(1.0 - fmax2(thI, ref*iS)/RC, 0.0);
    return sq(noMemory)*beRate;
#else
    const double noMemory = fmax2(1.0 - fmin2(thI, ref*iS)/RC, 0.0);
    return sq(noMemory)*beRate;
#endif
}

int main()
{
    setvbuf(stdout, 0, _IONBF, 0);
#ifdef S27_FE_TRAPS
    enableTraps();
    std::printf("FE traps enabled (divbyzero, invalid, overflow)\n");
#endif

    // ================= K1-D =================
    // the slope at iS = 1 is the shipped wPi*dpda, bitwise, on both branches
    // and at the tie
    {
        bool ok = true; double worst = 0;
        const double as[] = {0.05, 0.2, 0.25, 0.2500000001, 0.3, 0.6, 0.95};
        const double refs[] = {1e-5, RC, 0.05, 0.25};
        for (double a : as) for (double ref : refs)
        {
            const double s = slopeOf(ref, 1.0, a);
            const double ship = wPiOf(ref)*dpdaOf(a);
            if (s != ship) { ok = false; worst = s - ship; }
        }
        expect("K1-D iS = 1: slope == shipped wPi*dpda bitwise (7 a x 4 ref)", ok, worst, 0);
    }
    // debris fixture: thI = 0, theta = 0.27 (all broken: thB = 0.27, so S > 0
    // and iS = 0 is real), ref = 0.05, a > phi0
    {
        const double thI = 0, thP = 0, thB = 0.27, ref = 0.05, a = 0.31;
        const double iS = iSOf(thI, thP, thB);
        expect("K1-D debris: iS == 0 (S > 0)", iS == 0.0, iS, 0);
        const double s = slopeOf(ref, iS, a);
        const double ship = wPiOf(ref)*dpdaOf(a);
        expect("K1-D debris (a > phi0): slope == shipped bitwise", s == ship, s, ship);
        const double pA = appliedPressure(thI, ref, iS, a);
        const double pS = shippedPressure(ref, iS, a);
        expect("K1-D debris: applied network pressure == shipped bitwise, > 0 (packing)",
            pA == pS && pS > 0, pA, pS);
    }
    // tension fixture: a < phi0, thI = 0.01, thB = 0.09, so iS = 0.1, S > 0
    {
        const double thI = 0.01, thP = 0, thB = 0.09, ref = 0.08, a = 0.2;
        const double iS = iSOf(thI, thP, thB);
        expect("K1-D tension: iS == 0.1 (to 1 ulp-scale)", rel(iS, 0.1, 1e-15), iS, 0.1);
        const double s = slopeOf(ref, iS, a);
        const double ship = wPiOf(ref)*dpdaOf(a);
        expect("K1-D tension (a < phi0): slope == 0.1 x shipped", rel(s, 0.1*ship, 1e-14), s, 0.1*ship);
    }
    // the exact tie a = phi0 with iS = 0 (W_281's D binders: cells 32485 and
    // 32807, a - phi0 = 0, iS = 0): the packing branch, factor 1
    {
        const double iS = iSOf(0.0, 0.0, 0.05), ref = 0.05, a = phi0;
        const double s = slopeOf(ref, iS, a);
        const double ship = wPiOf(ref)*dpdaOf(a);
        expect("K1-D tie (a == phi0, iS = 0): slope == shipped bitwise, > 0", s == ship && s > 0, s, ship);
    }
    // the slope against the one-sided finite difference of the APPLIED
    // pressure (appliedPressure: the force's cellwise form), each branch,
    // including the tie from above (packing side)
    {
        const double h = 1e-8;
        struct Fx { double thI, thB, ref, a; int side; const char* tag; };
        const Fx fx[] =
        {
            {0.01, 0.09, 0.08, 0.20, -1, "tension iS 0.1, a 0.20 (backward)"},
            {0.01, 0.09, 0.08, 0.31, +1, "packing iS 0.1, a 0.31 (forward)"},
            {0.01, 0.09, 0.08, phi0, +1, "tie iS 0.1, a = phi0 (forward)"},
            {0.00, 0.27, 0.05, 0.31, +1, "debris iS 0, a 0.31 (forward)"},
            {0.00, 0.27, 0.05, 0.12, -1, "ghost iS 0, a 0.12 (backward)"},
            {0.20, 0.05, 1e-4, 0.15, -1, "tension iS 0.8, wPi 0.4, a 0.15 (backward)"},
            {0.20, 0.05, 1e-4, 0.70, +1, "packing iS 0.8, wPi 0.4, a 0.70 (forward)"},
        };
        for (const Fx& f : fx)
        {
            const double iS = iSOf(f.thI, 0.0, f.thB);
            const double p0 = appliedPressure(f.thI, f.ref, iS, f.a);
            const double p1 = appliedPressure(f.thI, f.ref, iS, f.a + f.side*h);
            const double fd = (p1 - p0)/(f.side*h);
            const double s = slopeOf(f.ref, iS, f.a);
            char what[160];
            std::snprintf(what, sizeof what, "K1-D FD: slope == d p_used/da to 1e-6, %s", f.tag);
            const bool ok = fd == 0 ? s == 0 : rel(s, fd, 1e-6);
            expect(what, ok, s, fd);
        }
    }

    // ================= K1-B =================
    {
        const double thIs[] = {0, 1e-12, 1e-9, 1e-7, 0.5*RC, RC, 2*RC, 1e-2, 0.25};
        const double refs[] = {0, 1e-9, 0.5*RC, RC, 2*RC, 0.05, 0.25, 10.0};
        const double iSs[] = {0, 1e-6, 1e-3, 0.1, 0.5, 1.0};
        int n = 0, nGe = 0, nZero = 0, nZeroOk = 0, nBit = 0, nBitOk = 0, nBoth = 0, nBothOk = 0;
        double worstGe = 0;
        for (double thI : thIs) for (double ref : refs) for (double iS : iSs)
        {
            ++n;
            const double gB = rTauS27(thI, ref, iS), gS = rTauShipped(thI, ref, iS);
            if (gB >= gS) { ++nGe; } else if (gS - gB > worstGe) { worstGe = gS - gB; }
            if (thI == 0) { ++nZero; if (gB == beRate) { ++nZeroOk; } }
            if (thI >= ref*iS) { ++nBit; if (gB == gS) { ++nBitOk; } }
            if (thI >= RC && ref*iS >= RC) { ++nBoth; if (gB == gS && gB == 0) { ++nBothOk; } }
        }
        char what[200];
        std::snprintf(what, sizeof what, "K1-B g_B >= g_ship on the (thI, ref, iS) grid: %d of %d", nGe, n);
        expect(what, nGe == n, worstGe, 0);
        std::snprintf(what, sizeof what, "K1-B thI = 0 gives rTau == 1e6 exactly: %d of %d", nZeroOk, nZero);
        expect(what, nZeroOk == nZero && nZero > 0, nZeroOk, nZero);
        std::snprintf(what, sizeof what, "K1-B thI >= ref iS: rTau == shipped bitwise: %d of %d", nBitOk, nBit);
        expect(what, nBitOk == nBit && nBit > 0, nBitOk, nBit);
        std::snprintf(what, sizeof what, "K1-B thI, ref iS >= RC: rTau == shipped == 0: %d of %d", nBothOk, nBoth);
        expect(what, nBothOk == nBoth && nBoth > 0, nBothOk, nBoth);
    }
    // a ghost (section 2: no intact network, ref >> theta), from the
    // partition: thI 2e-7 (thI/RC 8e-4), theta = S = 2e-5 (iS 0.01), ref
    // 0.05 (ref/theta 2500), so ref iS = 5e-4 = 2 RC: the shipped gate reads
    // a network that is not intact.
    {
        const double thI = 2e-7, thB = 2e-5 - thI, ref = 0.05;
        const double iS = iSOf(thI, 0.0, thB);
        const double gS = rTauShipped(thI, ref, iS), gB = rTauS27(thI, ref, iS);
        std::printf("K1-B ghost: thI/RC %.3e, ref*iS/RC %.3e\n", thI/RC, ref*iS/RC);
        expect("K1-B ghost: shipped gate closed (rTau 0) and S27 relaxes (rTau >= 0.99e6)",
            gS == 0 && gB >= 0.99*beRate, gB, gS);
    }

    // ================= E =================
    // lumen fixture: theta = thetaC + thetaH = 0 exactly, ref > 0
    {
        const double thC = 0, thH = 0, ref = 0.05, thI = 0;
        const double th = thC + thH;
        const double r = dtBoundKernel::logRatioOrNone(ref, th);
        expect("E lumen theta = 0: minBoundRefTheta == -1 (no division by 0)", r == -1.0, r, -1);
        const double r0 = dtBoundKernel::logRatioOrNone(0.0, th);
        expect("E lumen theta = 0, ref = 0: -1", r0 == -1.0, r0, -1);
        const double q = dtBoundKernel::logRatioOrNone(thI, RC);
        expect("E thetaI/RC at thetaI = 0: 0", q == 0.0, q, 0);
        const double rn = dtBoundKernel::logRatioOrNone(ref, -1e-300);
        expect("E theta < 0: -1", rn == -1.0, rn, -1);
        const double rp = dtBoundKernel::logRatioOrNone(ref, 2e-5);
        expect("E theta > 0: ref/theta exactly", rp == ref/2e-5, rp, ref/2e-5);
    }
    // R-E2: minBoundRefTheta = theta > 0 ? (ref < theta 1e300 ? ref/theta :
    // 1e300) : -1, the form the .C logs
    {
        const double r0 = dtBoundKernel::refThetaRatio(0.05, 0.0 + 0.0);
        expect("E R-E2 lumen theta = 0: minBoundRefTheta == -1", r0 == -1.0, r0, -1);
        const double rd = dtBoundKernel::refThetaRatio(0.06, 4e-320);
        std::printf("E R-E2 denormal theta 4e-320, ref 0.06: minBoundRefTheta = %.17g\n", rd);
        expect("E R-E2 denormal theta (4e-320, ref 0.06): 1e300, no overflow", rd == 1e300, rd, 1e300);
        const double rn = dtBoundKernel::refThetaRatio(0.05, 2e-5);
        expect("E R-E2 theta 2e-5, ref 0.05: ref/theta exactly (2500)", rn == 0.05/2e-5, rn, 2500);
        const double rz = dtBoundKernel::refThetaRatio(0.0, 4e-320);
        expect("E R-E2 ref 0, denormal theta: 0", rz == 0.0, rz, 0);
        const double rneg = dtBoundKernel::refThetaRatio(0.05, -1e-300);
        expect("E R-E2 theta < 0: -1", rneg == -1.0, rneg, -1);
    }
    // R-E1: the argmax helper and the binder -> cell map
    {
        const double v0[5] = {0, 0, 0, 0, 0};
        const double v1[5] = {0.1, 3.0, 0.2, 3.0, -7.0};
        expect("E argmaxPositive: all 0 -> -1", dtBoundKernel::argmaxPositive(v0, 5) == -1,
            double(dtBoundKernel::argmaxPositive(v0, 5)), -1);
        expect("E argmaxPositive: first of a tie (index 1)", dtBoundKernel::argmaxPositive(v1, 5) == 1,
            double(dtBoundKernel::argmaxPositive(v1, 5)), 1);
        const long cells[10] = {100, 101, 102, 103, 104, 105, 106, 107, 108, 109};
        bool ok = true;
        for (int k = 0; k < 8; ++k) { ok = ok && dtBoundKernel::minBoundCell(k, false, cells) == 100 + k; }
        expect("E minBoundCell: binders 0-7 (fluidCo elastic be beAccuracy transient transport carrier netDiff) report their cell", ok, 0, 0);
        const bool none =
            dtBoundKernel::minBoundCell(8, false, cells) == -1
         && dtBoundKernel::minBoundCell(9, false, cells) == -1;
        expect("E minBoundCell: dtMax (8) and dtGrowth (9) -> -1", none, 0, 0);
        bool wa = true;
        for (int k = 0; k < 10; ++k) { wa = wa && dtBoundKernel::minBoundCell(k, true, cells) == -1; }
        expect("E minBoundCell: writeAlign -> -1 for every argmin", wa, 0, 0);
    }

    if (fails == 0)
    {
        std::printf("S27 DT KERNEL TEST PASSED\n");
        return 0;
    }
    std::printf("S27 DT KERNEL TEST FAILED: %d\n", fails);
    return 1;
}
