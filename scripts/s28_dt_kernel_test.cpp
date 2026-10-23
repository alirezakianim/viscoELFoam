// S28 host kernel test K-Dt (design research/designs/2026-10-21-S28-torn-
// bound.md rev. 2 + amendment 2.1, APPROVED by Alireza 2026-10-21, section 6
// "Offline", R1, R2, R5, R7; docket research/investigations/20261021-0504-
// 20261020-b86-l23-session2/, numerics 12 "the discrete form", re-check 13
// changes 1-2):
//
//   K-Dt-1  fac = 1 BITWISE on every cell with no torn face, and the bound is
//           then the S27 rate bit for bit; a mixed cell (not in T, one torn
//           and one untorn face, sX <= 1) also gives fac = 1 bitwise, at
//           a >= phi0 and at a < phi0 (re-check 13 change 1).
//   K-Dt-2  on the torn fixture fac = max_f phi_f (phi_f = 1 untorn,
//           sf_f sC/sA torn) EXACTLY, against literal expected values and an
//           independent per-face reference, and bound = rate x fac exactly.
//   K-Dt-3  over-bound: on every internal face and side P of the fixture,
//           the applied coefficient phiS iA_S dc^2 slope_f/rho (slope_f =
//           sf sC on a torn face, sA on an untorn one) <= bound_P (1 + 1e-12).
//           The fixture holds the a = phi0 kink, a torn face with sf = 1, a
//           mixed cell at a >= phi0 (sf 1e-3) and at a < phi0, a cell with
//           two torn faces of different sf, a non-T cell whose faces are all
//           torn, a tension-branch T cell (fac = 0) and sX > 1 (ind > 1).
//   K-Dt-4  the sf is correctTornFaces' own: per cell, maxTornSf equals the
//           maximum over its torn faces of Foam::min(sX[o], sX[n]) in OF-13's
//           form ((s1 < s2) ? s1 : s2, int.H MAXMIN) on the sX given.
//   R7      tornBoundRefusesWeight: contentRatio refused, networkPresence and
//           depositedOccupancy accepted.
//   R5      tornMaxAbsDelta: max over the set of |now - prev| and its cell;
//           -1/-1 on an empty set; non-members ignored.
//   2.3     tornChurn / tornPrevDefined (amendment 2.3, the torn-set churn):
//           GROSS exits and entries, dt x max over the EXITS of this step's
//           rate / 0.2 (0 with no exit), -1/-1/-1 with no previous T, and
//           the index + size check.
// With -DS28_FE_TRAPS the whole run executes with divide-by-zero, invalid and
// overflow TRAPPED (as FOAM_SIGFPE on the VM), including a torn cell with
// sA = 0 (the factor's guarded denominator).
//
// Compiled by scripts/s28_kernel_tests.py with
// `c++ -std=c++14 -O2 -ffp-contract=off -I <kernel dir>`; prints
// "S28 DT KERNEL TEST PASSED" on success and exits 1 on any FAIL. The driver
// plants each negative in a mutated COPY of dtBoundKernel.H.
#include "dtBoundKernel.H"

#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#if defined(__APPLE__) && (defined(__x86_64__) || defined(__i386__))
#include <xmmintrin.h>
#endif

#ifdef S28_FE_TRAPS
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
    if (!ok)
    {
        ++fails;
    }
}

static bool sameBits(double x, double y)
{
    return std::memcmp(&x, &y, sizeof(double)) == 0;
}

// OF-13 Foam::min for scalars (primitives/ints/int/int.H MAXMIN), the form
// correctTornFaces' `min(sX[o], sX[n])` resolves to.
static double foamMin(double s1, double s2)
{
    return (s1 < s2) ? s1 : s2;
}

struct Cell
{
    const char* name;
    bool torn;
    double sX, a, iS, dpda, phiS;
};

int main()
{
    setvbuf(stdout, 0, _IONBF, 0);
#ifdef S28_FE_TRAPS
    enableTraps();
    std::printf("FE traps enabled\n");
#endif
    const double phi0 = 0.3, rho = 1060.0, wPi = 1.0, iAS = 0.01;

    //            name  torn   sX      a     iS    dpda  phiS
    const std::vector<Cell> C = {
        {"U0",  false, 0.9,    0.35, 0.7,  50.0, 0.2},   // 0  untorn
        {"U1",  false, 0.95,   0.25, 0.6,  40.0, 0.2},   // 1  untorn, tension
        {"U2",  false, 0.9,    0.4,  0.8,  60.0, 0.2},   // 2  untorn
        {"M1",  false, 0.92,   0.35, 0.7,  55.0, 0.2},   // 3  mixed, packing, sf 1e-3
        {"M2",  false, 0.92,   0.25, 0.5,  45.0, 0.2},   // 4  mixed, tension, sf 1e-3
        {"T1",  true,  0.5,    0.4,  0.3,  70.0, 0.2},   // 5  two torn faces sf 0.5 / 3.3e-3 / 1e-3
        {"T2",  true,  1e-3,   0.25, 0.4,  30.0, 0.2},   // 6  tension: fac = 0
        {"T3",  true,  3.3e-3, 0.3,  0.6,  65.0, 0.2},   // 7  the a = phi0 kink
        {"T4",  true,  1e-3,   0.45, 0.5,  80.0, 0.2},   // 8
        {"T5",  true,  1.0,    0.38, 0.9,  75.0, 0.2},   // 9  sf = 1
        {"T6",  true,  1.0,    0.5,  0.9,  90.0, 0.2},   // 10 sf = 1
        {"A1",  false, 0.8,    0.33, 0.7,  52.0, 0.2},   // 11 not in T, all faces torn
        {"M3",  false, 1.3,    0.36, 0.7,  58.0, 0.2},   // 12 mixed, sX > 1 (ind > 1)
        {"T7",  true,  1.2,    0.37, 0.7,  62.0, 0.2},   // 13 sX > 1
        {"L0",  false, 1.0,    0.3,  1.0,  10.0, 0.0},   // 14 lumen (phiS = 0: skipped)
    };
    const long nC = static_cast<long>(C.size());
    const std::vector<long> own = {0, 1, 0, 2, 3, 1, 4, 5, 5, 6, 5, 11, 9, 12, 12, 13};
    const std::vector<long> nei = {1, 2, 14, 3, 8, 4, 6, 7, 8, 7, 11, 10, 10, 0, 13, 9};
    const std::vector<double> dc = {120, 100, 80, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100};
    const long nF = static_cast<long>(own.size());

    std::vector<char> torn(nC);
    std::vector<double> sX(nC);
    for (long c = 0; c < nC; ++c)
    {
        torn[c] = C[c].torn;
        sX[c] = C[c].sX;
    }
    std::vector<char> anyT(nC), anyU(nC);
    std::vector<double> maxSf(nC);
    dtBoundKernel::tornFaceAggregates(nC, nF, own, nei, torn, sX, anyT, anyU, maxSf);

    // the S25/S27 rate exactly as the .C forms it, and the S28 bound
    std::vector<double> maxDC(nC, 0.0), sA(nC), sC(nC), rate27(nC), fac(nC), bound(nC);
    for (long f = 0; f < nF; ++f)
    {
        maxDC[own[f]] = std::fmax(maxDC[own[f]], dc[f]);
        maxDC[nei[f]] = std::fmax(maxDC[nei[f]], dc[f]);
    }
    for (long c = 0; c < nC; ++c)
    {
        sA[c] = dtBoundKernel::appliedNetworkSlope(wPi, C[c].dpda, C[c].a, phi0, C[c].iS);
        sC[c] = C[c].a >= phi0 ? wPi*C[c].dpda : 0.0;      // numerics 12: wPi dPi/da on a >= phi0, else 0
        rate27[c] = C[c].phiS*iAS*sA[c]*(maxDC[c]*maxDC[c])/rho;
        fac[c] = dtBoundKernel::tornBoundFactor
        (
            anyT[c], anyU[c], maxSf[c], wPi, C[c].dpda, C[c].a, phi0, C[c].iS
        );
        bound[c] = C[c].phiS*iAS*sA[c]*(maxDC[c]*maxDC[c])/rho*fac[c];
    }

    // ---- an independent per-face reference (amendment R1, literally) ----
    std::vector<double> facRef(nC), sfRef(nC);
    std::vector<int> nTornFaces(nC, 0);
    for (long c = 0; c < nC; ++c)
    {
        bool any = false;
        bool anySf = false;
        double m = 0, ms = 0;
        for (long f = 0; f < nF; ++f)
        {
            if (own[f] != c && nei[f] != c)
            {
                continue;
            }
            const bool tf = C[own[f]].torn || C[nei[f]].torn;
            const double sf = foamMin(C[own[f]].sX, C[nei[f]].sX);
            const double phi = tf ? sf*(sC[c]/sA[c]) : 1.0;
            m = any ? (phi > m ? phi : m) : phi;
            any = true;
            if (tf)
            {
                ms = anySf ? (sf > ms ? sf : ms) : sf;
                anySf = true;
                ++nTornFaces[c];
            }
        }
        facRef[c] = nTornFaces[c] == 0 ? 1.0 : m;
        sfRef[c] = ms;
    }

    // ---- K-Dt-1: fac = 1 bitwise off the torn set ----
    for (long c = 0; c < nC; ++c)
    {
        if (nTornFaces[c] == 0)
        {
            char w[160];
            std::snprintf(w, sizeof w, "K-Dt-1 %s (no torn face): fac == 1.0 and bound == S27 rate, bitwise", C[c].name);
            expect(w, sameBits(fac[c], 1.0) && sameBits(bound[c], rate27[c]) && !anyT[c], fac[c], bound[c] - rate27[c]);
        }
    }
    expect("K-Dt-1 the fixture has 4 cells with no torn face", (nTornFaces[0] == 0) + (nTornFaces[1] == 0) + (nTornFaces[2] == 0) + (nTornFaces[14] == 0) == 4);
    expect("K-Dt-1 mixed M1 (a >= phi0, torn face sf 1e-3 + untorn face): fac == 1.0 bitwise",
           sameBits(fac[3], 1.0) && anyT[3] && anyU[3] && sameBits(maxSf[3], 1e-3), fac[3], maxSf[3]);
    expect("K-Dt-1 mixed M2 (a < phi0, torn face sf 1e-3 + untorn face): fac == 1.0 bitwise",
           sameBits(fac[4], 1.0) && anyT[4] && anyU[4] && sameBits(maxSf[4], 1e-3), fac[4], maxSf[4]);

    // ---- K-Dt-2: the torn fixture, exactly ----
    struct Want { long c; double fac; };
    const Want want[] = {
        {5, 0.5}, {6, 0.0}, {7, 3.3e-3}, {8, 1e-3}, {9, 1.0}, {10, 1.0}, {11, 0.8}, {12, 1.2}, {13, 1.2}
    };
    for (const Want& w : want)
    {
        char s[160];
        std::snprintf(s, sizeof s, "K-Dt-2 %s: fac == %.17g exactly (literal) and == the per-face reference", C[w.c].name, w.fac);
        expect(s, sameBits(fac[w.c], w.fac) && sameBits(fac[w.c], facRef[w.c]), fac[w.c], facRef[w.c]);
    }
    for (long c = 0; c < nC; ++c)
    {
        char s[160];
        std::snprintf(s, sizeof s, "K-Dt-2 %s: bound == rate x fac exactly (fac from the reference)", C[c].name);
        expect(s, sameBits(bound[c], rate27[c]*facRef[c]), bound[c], rate27[c]*facRef[c]);
    }
    expect("K-Dt-2 the fix loosens: T1's bound is 0.5 x S27 (not the S27 form)", bound[5] < 0.75*rate27[5], bound[5], rate27[5]);

    // ---- K-Dt-3: over-bound on every internal face and side ----
    int nChecked = 0;
    for (long f = 0; f < nF; ++f)
    {
        const bool tf = C[own[f]].torn || C[nei[f]].torn;
        const double sf = foamMin(C[own[f]].sX, C[nei[f]].sX);
        const long side[2] = {own[f], nei[f]};
        for (int k = 0; k < 2; ++k)
        {
            const long P = side[k];
            if (!(C[P].phiS > 0) || !(sA[P] > 0))
            {
                continue;     // not in the bound's population (the solver skips it)
            }
            const double slopeF = tf ? sf*sC[P] : sA[P];
            const double applied = C[P].phiS*iAS*(dc[f]*dc[f])*slopeF/rho;
            const bool ok = applied <= bound[P]*(1.0 + 1e-12);
            ++nChecked;
            if (!ok)
            {
                char s[160];
                std::snprintf(s, sizeof s, "K-Dt-3 face %ld side %s: applied <= bound (1 + 1e-12)", f, C[P].name);
                expect(s, false, applied, bound[P]);
            }
        }
    }
    expect("K-Dt-3 over-bound held on every face side of the fixture", nChecked == 2*nF - 1, nChecked, 2*nF - 1);

    // ---- K-Dt-4: the sf is correctTornFaces' Foam::min(sX[o], sX[n]) ----
    for (long c = 0; c < nC; ++c)
    {
        if (nTornFaces[c] > 0)
        {
            char s[160];
            std::snprintf(s, sizeof s, "K-Dt-4 %s: maxTornSf == max_f Foam::min(sX[o], sX[n]) bitwise", C[c].name);
            expect(s, sameBits(maxSf[c], sfRef[c]), maxSf[c], sfRef[c]);
        }
    }

    // ---- the guarded denominator: a torn cell with sA = 0 (wPi = 0) ----
    {
        const double f0 = dtBoundKernel::tornBoundFactor(true, false, 0.5, 0.0, 50.0, 0.4, phi0, 0.7);
        const double f1 = dtBoundKernel::tornBoundFactor(true, false, 0.5, 0.0, 50.0, 0.2, phi0, 0.0);
        expect("guard: sA = 0 gives a finite factor, no trap", std::isfinite(f0) && std::isfinite(f1), f0, f1);
    }

    // ---- R7: the refusal predicate ----
    expect("R7 contentRatio is refused", dtBoundKernel::tornBoundRefusesWeight("contentRatio"));
    expect("R7 networkPresence is accepted", !dtBoundKernel::tornBoundRefusesWeight("networkPresence"));
    expect("R7 depositedOccupancy is accepted", !dtBoundKernel::tornBoundRefusesWeight("depositedOccupancy"));

    // ---- R5: tornMaxDeltaA ----
    {
        const std::vector<char> in = {0, 1, 0, 1, 1, 0};
        const std::vector<double> now = {0.9, 0.31, 0.5, 0.29, 0.33, 0.1};
        const std::vector<double> prev = {0.1, 0.30, 0.5, 0.32, 0.33, 0.1};   // cell 0 (not in T) moves most
        double m = 0;
        const long cell = dtBoundKernel::tornMaxAbsDelta(6L, in, now, prev, m);
        const double want3 = std::fabs(0.29 - 0.32);
        expect("R5 tornMaxDeltaA: cell 3, |0.29 - 0.32| (abs, members only)", cell == 3 && sameBits(m, want3), cell, m);
        const std::vector<char> none(6, 0);
        double m0 = 0;
        const long c0 = dtBoundKernel::tornMaxAbsDelta(6L, none, now, prev, m0);
        expect("R5 tornMaxDeltaA: empty set -> -1 and cell -1", c0 == -1 && sameBits(m0, -1.0), c0, m0);
        const std::vector<double> tie = {0.31, 0.31, 0.5, 0.31, 0.31, 0.1};
        const std::vector<double> tiep = {0.30, 0.30, 0.5, 0.30, 0.30, 0.1};
        double mt = 0;
        const long ct = dtBoundKernel::tornMaxAbsDelta(6L, in, tie, tiep, mt);
        expect("R5 tornMaxDeltaA: a tie reports the first member cell", ct == 1, ct, mt);
    }

    // ---- amendment 2.3: the torn-set churn (tornExits, tornEntries, tornExitMaxDtRatio) ----
    {
        // T(n-1) = {0, 1, 2, 5, 7} (5 cells), T(n) = {1, 3, 4, 5} (4 cells): exits {0, 2, 7} = 3, entries {3, 4} = 2
        // (the NET change would be 1 exit and 0 entries). Rates (this step's rate x fac): the exits' max is cell 2's 4000;
        // T(n)'s max is cell 1's 9000; cell 6 (in neither set) holds the overall max 9500.
        const std::vector<char> wasT = {1, 1, 1, 0, 0, 1, 0, 1};
        const std::vector<char> isT = {0, 1, 0, 1, 1, 1, 0, 0};
        const std::vector<double> rate = {120.0, 9000.0, 4000.0, 8000.0, 50.0, 7000.0, 9500.0, 0.0};
        const double dt = std::ldexp(1.0, -17);
        long ex = 0, en = 0;
        double ratio = 0;
        dtBoundKernel::tornChurn(8L, true, wasT, isT, rate, dt, ex, en, ratio);
        expect("2.3 churn: GROSS exits |T(n-1) \\ T(n)| = 3", ex == 3, ex, 3);
        expect("2.3 churn: GROSS entries |T(n) \\ T(n-1)| = 2", en == 2, en, 2);
        const double want = dt*4000.0/0.2;
        expect("2.3 churn: ratio = dt x max over the EXITS of rate / 0.2 (cell 2's 4000, not T(n)'s 9000)", sameBits(ratio, want), ratio, want);

        // no exit (T unchanged, not empty): 0, 0 and a ratio of exactly 0, never -1
        dtBoundKernel::tornChurn(8L, true, isT, isT, rate, dt, ex, en, ratio);
        expect("2.3 churn: no exit -> exits 0, entries 0", ex == 0 && en == 0, ex, en);
        expect("2.3 churn: no exit -> ratio 0 exactly", sameBits(ratio, 0.0), ratio, 0.0);

        // entries only: exits 0, ratio 0
        const std::vector<char> grow = {1, 1, 1, 1, 1, 1, 0, 1};
        dtBoundKernel::tornChurn(8L, true, wasT, grow, rate, dt, ex, en, ratio);
        expect("2.3 churn: entries only -> exits 0, entries 2, ratio 0", ex == 0 && en == 2 && sameBits(ratio, 0.0), ex, ratio);

        // an exit to a cell the bound skips (rate 0): counted, ratio 0
        const std::vector<char> drop7 = {1, 1, 1, 0, 0, 1, 0, 0};
        dtBoundKernel::tornChurn(8L, true, wasT, drop7, rate, dt, ex, en, ratio);
        expect("2.3 churn: one exit to a rate-0 cell -> exits 1, ratio 0", ex == 1 && en == 0 && sameBits(ratio, 0.0), ex, ratio);

        // the previous T undefined (a first step after a start or restart, an index mismatch): -1, -1, -1, and the
        // stored set is not read (it is empty here, as after construction)
        const std::vector<char> emptyT;
        ex = 7; en = 7; ratio = 7.0;
        dtBoundKernel::tornChurn(8L, false, emptyT, isT, rate, dt, ex, en, ratio);
        expect("2.3 churn: undefined previous T -> exits -1 (not 0)", ex == -1, ex, -1);
        expect("2.3 churn: undefined previous T -> entries -1 (not 0)", en == -1, en, -1);
        expect("2.3 churn: undefined previous T -> ratio -1 (not 0)", sameBits(ratio, -1.0), ratio, -1.0);

        // the index check: defined iff stored at timeIndex - 1 over the same cell count
        expect("2.3 prev defined: stored at index 9, now 10, same size", dtBoundKernel::tornPrevDefined(9L, 10L, 8L, 8L));
        expect("2.3 prev defined: after construction (index -1, empty) -> undefined", !dtBoundKernel::tornPrevDefined(-1L, 10L, 0L, 8L));
        expect("2.3 prev defined: a skipped index (8 vs 10) -> undefined", !dtBoundKernel::tornPrevDefined(8L, 10L, 8L, 8L));
        expect("2.3 prev defined: a repeated index (10 vs 10) -> undefined", !dtBoundKernel::tornPrevDefined(10L, 10L, 8L, 8L));
        expect("2.3 prev defined: a size mismatch -> undefined", !dtBoundKernel::tornPrevDefined(9L, 10L, 7L, 8L));
    }

    if (fails == 0)
    {
        std::printf("S28 DT KERNEL TEST PASSED\n");
        return 0;
    }
    std::printf("%d FAIL\n", fails);
    return 1;
}
