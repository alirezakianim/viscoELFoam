// S26 host kernel test (design 2026-10-17-S26 rev. 2 + rev. 2.1, section 5 A.1 and D2):
// dtBoundKernel.H's three bounds against their closed forms and against the
// maps they bound. S26.1 (design 2026-10-18-S26.1 rev. 2 + rev. 2.1, section
// 5 "Offline"): section 4 below -- F1's guard at numerator 0 and D 0 and its
// floor eps_C1 dt; F2 = the exact root of E(dt) = eps; F3 inactive at s = 0
// and r_a of a translating Gaussian; F4 against the adjustDeltaT replay (a
// 0.98 literal makes it FAIL: check_s26_dt_bounds.py plants it); the
// setTimeStep refusal's predicate; the eigenvectors of item 9. Compiled by scripts/check_s26_dt_bounds.py with
// `c++ -std=c++14 -O2 -ffp-contract=off`; prints "S26 KERNEL TEST PASSED" on success.
//
// -DS26_FE_TRAPS: the same cases with divide-by-zero, invalid and overflow
// TRAPPED (glibc feenableexcept on Linux, the FPCR trap bits on Darwin arm64,
// where a trap arrives as SIGILL; MXCSR on Darwin x86-64), as FOAM_SIGFPE
// traps them on the VM: every refusal must return its status BEFORE any
// division, so the trapped run must finish exactly as the plain one.
#include "dtBoundKernel.H"

#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#if defined(__APPLE__) && (defined(__x86_64__) || defined(__i386__))
#include <xmmintrin.h>
#endif

#ifdef S26_FE_TRAPS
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
    std::printf("%s %s (%.10e, %.10e)\n", ok ? "PASS" : "FAIL", what, a, b);
    if (!ok) { ++fails; }
}

static bool rel(double a, double b, double tol)
{
    return std::fabs(a - b) <= tol*std::fabs(b);
}

// numerics 03 Part A's single mode, skeleton row with the fluid row
// decoupled (K = 0): (v, s) -> (v', s'),
//   D v' = (phiS/dt + P - E) v - s,  D = phiS/dt + eta3 L + P,
//   s' = s + E v,  P = dt g kU,  E = dt g kT.
// Returns max |z| of the 2x2 map.
static double modeRadius(double dt, double phiS, double e3L, double g, double kU, double kT)
{
    const double P = dt*g*kU, E = dt*g*kT, D = phiS/dt + e3L + P;
    const double m00 = (phiS/dt + P - E)/D, m01 = -1.0/D, m10 = E, m11 = 1.0;
    const double tr = m00 + m11, det = m00*m11 - m01*m10;
    const double disc = 0.25*tr*tr - det;
    // Both roots' arguments go through fabs, which is the identity on the
    // branch that uses each (disc >= 0 there; disc < 0 implies det > 0):
    // clang -O2 without maytrap if-converts this branch and executes both
    // square roots, and sqrt(det) at det < 0 trapped with FE traps on once
    // section 4's cases changed the inlining (solver-engineer 09).
    const double sDisc = std::sqrt(std::fabs(disc));
    const double sDet = std::sqrt(std::fabs(det));
    if (disc >= 0)
    {
        return std::fmax(std::fabs(0.5*tr + sDisc), std::fabs(0.5*tr - sDisc));
    }
    return sDet;
}

// the same mode's kernel inputs: mobility alpha' = 1/D (pair included),
// pair diagonal P, r = kT/kU
static double modeRate(double dt, double phiS, double e3L, double g, double kU, double r)
{
    const double P = dt*g*kU, D = phiS/dt + e3L + P;
    double rate, a, mu;
    const int st = dtBoundKernel::elasticStabilityRate(1.0/D, P, phiS, dt, r, rate, a, mu);
    if (st != dtBoundKernel::elasticOk) { std::printf("status %d\n", st); ++fails; }
    return rate;
}

// The shipped S25 network-diffusion loop's iA_S, operator for operator
// (.C solveBlockCoupledStep, S25 D), for the bit-for-bit comparison.
static double shippedIAS(double A, double B, double C, double D, double phiFc, double phiSc)
{
    const double detS25 = A*D - B*C;
    const double i00S25 = D/detS25;
    const double i01S25 = -B/detS25;
    const double i10S25 = -C/detS25;
    const double i11S25 = A/detS25;
    const double aSS25 = i10S25*phiFc + i11S25*phiSc;
    const double cES25 = phiFc*i01S25 + phiSc*i11S25;
    const double rAS25 = phiFc*(i00S25*phiFc + i01S25*phiSc) + phiSc*aSS25;
    return i11S25 - aSS25*cES25/rAS25;
}

static double minEigOf(const double s[6])
{
    double ev[3];
    dtBoundKernel::symmEigenvalues3(s, ev);
    return ev[0];
}

// be(1) = B + dt (twoSymm(B & G) + rTau I): the first sweep's numerator,
// formed directly (no Cholesky), so the edge is checked independently.
static double firstSweepMinEig(const double b[6], const double g[9], double rTau, double dt)
{
    const double bf[3][3] = {{b[0], b[1], b[2]}, {b[1], b[3], b[4]}, {b[2], b[4], b[5]}};
    double p[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            p[i][j] = bf[i][0]*g[j] + bf[i][1]*g[3 + j] + bf[i][2]*g[6 + j];
    double m[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            m[i][j] = bf[i][j] + dt*(p[i][j] + p[j][i] + (i == j ? rTau : 0.0));
    const double s[6] = {m[0][0], m[0][1], m[0][2], m[1][1], m[1][2], m[2][2]};
    return minEigOf(s);
}

int main()
{
    std::setvbuf(stdout, 0, _IONBF, 0);
#ifdef S26_FE_TRAPS
    enableTraps();
    std::printf("FE TRAPS ON\n");
#endif

    // ---- 1. the elastic stability rate (03 section 4 negative 1; A2) -----
    // KV limit: eta 0.01, g' 1, kU 1, L 1e9, phiS 1e-3, K 0.
    const double L = 1e9, eta = 1e-2, phiS = 1e-3, kU = 1.0;
    {
        const double r = 6.0, dt0 = 1e-2;
        const double rate = modeRate(dt0, phiS, eta*L, 1.0*L, kU, r);
        expect("r 6: dt* = 1/rate = 1.000e-2 (03 A2)", rel(1.0/rate, 1.0e-2, 1e-6), 1.0/rate, 1.0e-2);
        const double dtStar = 1.0/rate;
        const double zIn = modeRadius(0.999*dtStar, phiS, eta*L, L, kU, r*kU);
        const double zOut = modeRadius(1.5*dtStar, phiS, eta*L, L, kU, r*kU);
        expect("r 6: the mode map is stable at 0.999 dt*", zIn <= 1.0, zIn, 1.0);
        expect("r 6: the mode map is unstable at 1.5 dt*", zOut > 1.0, zOut, 1.0);
        // C7: the persisted rate round-trips at writePrecision 17
        // (check_s26_dt_bounds.py parses these two and compares the bits)
        std::printf("RESTART_RATE %.17g %a\n", rate, rate);
    }
    {
        const double r = 10.0;
        const double rate = modeRate(1e-3, phiS, eta*L, L, kU, r);
        expect("r 10: dt* = 3.333e-3 (03 A2)", rel(1.0/rate, 1.0e-2/3.0, 1e-5), 1.0/rate, 1.0e-2/3.0);
    }
    {
        // solver-engineer 10 (verification 09's survivors: the r threshold
        // moved to 5, mu' dropped, mu' = iA_S phiS dt). The cases above have
        // r >= 6 and mu' ~ 1e-8, so none of the three moved them. Here
        // r = 4.6 (in (4, 5]) and mu' ~ 0.13 at the edge: phiS 0.05,
        // eta3 L 1e-3, g 1, kU 1. dt rate(dt) = dt g kU (r - 4)/
        // (2 (2 phiS/dt + eta3 L)), so the edge solves 0.6 dt^2 - 0.002 dt
        // - 0.2 = 0: dt* = 0.579019 (with mu' dropped it would be 0.40992).
        // The edge is found by bisection ON THE KERNEL and checked on the
        // map, which knows nothing of a', mu' or the threshold.
        const double phiS2 = 0.05, e3L2 = 1e-3, g2 = 1.0, kU2 = 1.0, r2 = 4.6;
        double lo = 1e-2, hi = 1e2;
        const double fLo = lo*modeRate(lo, phiS2, e3L2, g2, kU2, r2) - 1.0;
        const double fHi = hi*modeRate(hi, phiS2, e3L2, g2, kU2, r2) - 1.0;
        const bool bracket = fLo < 0 && fHi > 0;
        expect("r 4.6: dt rate(dt) crosses 1 in [1e-2, 1e2] (the bound is active in (4, 5])", bracket, fLo, fHi);
        if (bracket)
        {
            for (int it = 0; it < 200; ++it)
            {
                const double mid = 0.5*(lo + hi);
                (mid*modeRate(mid, phiS2, e3L2, g2, kU2, r2) - 1.0 < 0 ? lo : hi) = mid;
            }
            const double dtStar = 0.5*(lo + hi);
            expect("r 4.6: the kernel's edge dt* = 0.579019 (closed form)", rel(dtStar, 0.5790193414774024, 1e-9), dtStar, 0.5790193414774024);
            const double P = dtStar*g2*kU2, D = phiS2/dtStar + e3L2 + P;
            double rate, a, mu;
            dtBoundKernel::elasticStabilityRate(1.0/D, P, phiS2, dtStar, r2, rate, a, mu);
            expect("r 4.6: mu' at the edge = phiS/(dt D) = 0.1296 (mu' is load-bearing)", rel(mu, phiS2/(dtStar*D), 1e-14) && mu > 0.1, mu, phiS2/(dtStar*D));
            const double zIn = modeRadius(0.999*dtStar, phiS2, e3L2, g2, kU2, r2*kU2);
            const double zOut = modeRadius(1.001*dtStar, phiS2, e3L2, g2, kU2, r2*kU2);
            expect("r 4.6: the mode map is stable at 0.999 dt*", zIn <= 1.0, zIn, 1.0);
            expect("r 4.6: the mode map is unstable at 1.001 dt*", zOut > 1.0, zOut, 1.0);
        }
    }
    {
        // the closed form at hand-chosen inputs, every term O(1):
        // iA_S 0.5, g 1, phiS 0.3, dt 0.1, r 4.5 -> a' 0.5, mu' 1.5,
        // rate = 0.5 x 0.5/(2 (1 - 0.5 + 1.5) 0.1) = 0.625
        double rate = -1, a = -1, mu = -1;
        const int st = dtBoundKernel::elasticStabilityRate(0.5, 1.0, 0.3, 0.1, 4.5, rate, a, mu);
        expect("closed form: a' 0.5, mu' 1.5, rate 0.625 at r 4.5",
               st == 0 && rel(a, 0.5, 1e-15) && rel(mu, 1.5, 1e-14) && rel(rate, 0.625, 1e-14), rate, 0.625);
    }
    {
        // r <= 4: exactly 0, with no division -- dt 0 and mobility 0 are
        // accepted because nothing is divided by them
        const double rs[4] = {0.0, 0.75, 3.999, 4.0};
        for (double r : rs)
        {
            double rate = -1, a = -1, mu = -1;
            const int st = dtBoundKernel::elasticStabilityRate(0.0, 1.0, phiS, 0.0, r, rate, a, mu);
            expect("r <= 4: rate exactly 0, status ok, no division", st == 0 && rate == 0 && a == 0 && mu == 0, r, rate);
        }
        double rate, a, mu;
        expect("r > 4, dt 0: refused (denominator)",
               dtBoundKernel::elasticStabilityRate(1.0, 1.0, phiS, 0.0, 6.0, rate, a, mu)
            == dtBoundKernel::elasticBadDenominator);
        expect("r > 4, mobility 0: refused",
               dtBoundKernel::elasticStabilityRate(0.0, 1.0, phiS, 1e-3, 6.0, rate, a, mu)
            == dtBoundKernel::elasticBadMobility);
        expect("r > 4, a' = 1 + mu' (denominator 0): refused",
               dtBoundKernel::elasticStabilityRate(1.0, 1.0, 0.0, 1e-3, 6.0, rate, a, mu)
            == dtBoundKernel::elasticBadDenominator);
    }
    {
        // iA_S: bit-for-bit the shipped loop's expression
        std::srand(26);
        bool same = true;
        for (int k = 0; k < 2000; ++k)
        {
            const double u = std::rand()/double(RAND_MAX);
            const double v = std::rand()/double(RAND_MAX);
            const double w = std::rand()/double(RAND_MAX);
            const double A = 1e2 + 1e6*u, Kd = 1e5*v, Kr = 1e3*w, Dd = 1e2 + 1e6*v*w;
            const double ps = 1e-3 + 0.5*u*w, pf = 1.0 - ps;
            double m;
            const int st = dtBoundKernel::projectedSkeletonMobility(A + Kd, -Kd, -(Kd + Kr), Dd + Kd + Kr, pf, ps, m);
            same &= st == 0 && m == shippedIAS(A + Kd, -Kd, -(Kd + Kr), Dd + Kd + Kr, pf, ps);
        }
        expect("iA_S bit-for-bit the S25 loop's (2000 random cells)", same);
        double m;
        expect("det not > 0: refused", dtBoundKernel::projectedSkeletonMobility(1, 2, 2, 1, 0.5, 0.5, m) == dtBoundKernel::elasticBadBlock);
    }

    // ---- 2. the be accuracy bound (rev. 2.1 D2) ---------------------------
    {
        const double g[9] = {5e3, 0, 0, 0, 0, 0, 0, 0, 0};
        const double twoSigma = 2.0*dtBoundKernel::sigmaMax3(g);
        double dt = -1;
        const bool on = dtBoundKernel::beAccuracyDt(twoSigma, 4e5, 1e-2, dt);
        expect("2 sigma 1e4, rTau 4e5, eps 1e-2: dt 1e-5", on && rel(dt, 1e-5, 1e-12), dt, 1e-5);
        double dt2 = -1;
        expect("2 sigma 7e3, rTau 4e5, eps 1e-2: inactive", !dtBoundKernel::beAccuracyDt(7e3, 4e5, 1e-2, dt2) && dt2 == -1);
        expect("G = 0, rTau 0: inactive (no division)", !dtBoundKernel::beAccuracyDt(0.0, 0.0, 1e-2, dt2) && dt2 == -1);
    }
    {
        // pure shear G = gamma e1 e2^T, B = I, rTau 0 (red team 07 D1/D2)
        const double gam = 1e4;
        const double g[9] = {0, gam, 0, 0, 0, 0, 0, 0, 0};
        const double b[6] = {1, 0, 0, 1, 0, 1};
        double rate = -1;
        const bool spd = dtBoundKernel::bePositivityRate(b, g, 0.0, rate);
        expect("pure shear: dt_be = 1/rate = 1/gamma", spd && rel(1.0/rate, 1.0/gam, 1e-12), 1.0/rate, 1.0/gam);
        double dt = -1;
        const bool on = dtBoundKernel::beAccuracyDt(2.0*dtBoundKernel::sigmaMax3(g), 0.0, 1e-2, dt);
        expect("pure shear: beAccuracy gives dt gamma = eps", on && rel(dt*gam, 1e-2, 1e-12), dt*gam, 1e-2);
        expect("pure shear: rho(T) = max|li + lj| would be 0 (the rev. 2 form was blind; sigma is not)",
               dtBoundKernel::sigmaMax3(g) == gam, dtBoundKernel::sigmaMax3(g), gam);
    }
    {
        // sigma_max of a symmetric G is max |eig|
        const double g[9] = {3, 0, 0, 0, -7, 0, 0, 0, 2};
        expect("sigma_max diag(3, -7, 2) = 7", rel(dtBoundKernel::sigmaMax3(g), 7.0, 1e-14), dtBoundKernel::sigmaMax3(g), 7.0);
    }

    // ---- 3. the be positivity bound (05 rows 3-4, 8; hand-off) -------------
    {
        // 1-D compaction, B = I: be(1) = 1 - 2 c dt per sweep numerator
        const double c = 3e3;
        const double g[9] = {-c, 0, 0, 0, 0, 0, 0, 0, 0};
        const double b[6] = {1, 0, 0, 1, 0, 1};
        double rate;
        dtBoundKernel::bePositivityRate(b, g, 0.0, rate);
        expect("1-D compaction: rate = 2c", rel(rate, 2*c, 1e-14), rate, 2*c);
        expect("1-D compaction: be(1) SPD at 0.999/rate", firstSweepMinEig(b, g, 0.0, 0.999/rate) > 0);
        expect("1-D compaction: be(1) not SPD at 1.5/rate", firstSweepMinEig(b, g, 0.0, 1.5/rate) < 0);
        double r2;
        dtBoundKernel::bePositivityRate(b, g, 1e4, r2);
        expect("relaxation 1e4 lowers the rate by rTau/B (2c - 1e4)", rel(r2, 2*c - 1e4, 1e-12) || (2*c < 1e4 && r2 == 0), r2, 2*c - 1e4);
    }
    {
        // anisotropic B with a rotated G: the edge of be(1) SPD is 1/rate,
        // checked on B + dt X formed directly
        std::srand(7);
        int edges = 0, misses = 0;
        for (int k = 0; k < 500; ++k)
        {
            double q[9];
            for (double& x : q) { x = 2.0*std::rand()/double(RAND_MAX) - 1.0; }
            // B = Q Q^T + 0.05 I (SPD, condition up to ~1e2)
            double b[6];
            const int ij[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
            for (int n = 0; n < 6; ++n)
            {
                const int i = ij[n][0], j = ij[n][1];
                b[n] = q[3*i]*q[3*j] + q[3*i + 1]*q[3*j + 1] + q[3*i + 2]*q[3*j + 2] + (i == j ? 0.05 : 0.0);
            }
            double g[9];
            for (double& x : g) { x = 1e3*(2.0*std::rand()/double(RAND_MAX) - 1.0); }
            const double rTau = (k % 3 == 0) ? 0.0 : 50.0*(std::rand()/double(RAND_MAX));
            double rate;
            if (!dtBoundKernel::bePositivityRate(b, g, rTau, rate)) { ++misses; continue; }
            if (!(rate > 0)) { continue; }
            ++edges;
            const bool inside = firstSweepMinEig(b, g, rTau, 0.999/rate) > 0;
            const bool outside = firstSweepMinEig(b, g, rTau, 1.001/rate) < 0;
            if (!(inside && outside)) { ++misses; }
        }
        expect("random anisotropic B, G, rTau: be(1) SPD at 0.999/rate and not at 1.001/rate", misses == 0 && edges > 100, edges, misses);
        const double bad[6] = {1, 2, 0, 1, 0, 1};
        const double g0[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        double rate;
        expect("B not SPD: refused", !dtBoundKernel::bePositivityRate(bad, g0, 0.0, rate));
    }
    {
        // Jacobi eigenvalues of a rotated diagonal
        const double c = std::cos(0.3), s = std::sin(0.3);
        const double l[3] = {-2.5, 1e-3, 4.0};
        // R = rotation about z then about x
        const double R[3][3] = {{c, -s, 0}, {s*c, c*c, -s}, {s*s, c*s, c}};
        double m[6];
        const int ij[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
        for (int n = 0; n < 6; ++n)
        {
            const int i = ij[n][0], j = ij[n][1];
            m[n] = R[i][0]*l[0]*R[j][0] + R[i][1]*l[1]*R[j][1] + R[i][2]*l[2]*R[j][2];
        }
        double ev[3];
        dtBoundKernel::symmEigenvalues3(m, ev);
        // R is not exactly orthogonal; compare with the characteristic invariants instead
        const double tr = m[0] + m[3] + m[5];
        const double det = m[0]*(m[3]*m[5] - m[4]*m[4]) - m[1]*(m[1]*m[5] - m[4]*m[2]) + m[2]*(m[1]*m[4] - m[3]*m[2]);
        expect("Jacobi: trace preserved", rel(ev[0] + ev[1] + ev[2], tr, 1e-13), ev[0] + ev[1] + ev[2], tr);
        expect("Jacobi: determinant preserved", rel(ev[0]*ev[1]*ev[2], det, 1e-10), ev[0]*ev[1]*ev[2], det);
        expect("Jacobi: ordered", ev[0] <= ev[1] && ev[1] <= ev[2]);
    }
    {
        // solver-engineer 10: the two ends of the rotation angle. theta = 0
        // (equal diagonal, apq != 0), where the pre-fix 0.5/theta was
        // executed by clang -O2's if-conversion and trapped; and
        // |theta| = 5e159, where theta^2 overflows. Under -DS26_FE_TRAPS
        // either one would kill this run.
        const double s0[6] = {1, 1, 0, 1, 0, 2};
        double ev[3];
        dtBoundKernel::symmEigenvalues3(s0, ev);
        expect("Jacobi theta = 0: eigenvalues {0, 2, 2}", std::fabs(ev[0]) < 1e-15 && rel(ev[1], 2.0, 1e-15) && rel(ev[2], 2.0, 1e-15), ev[0], ev[2]);
        const double s1[6] = {0, 1e-160, 0, 1, 1, 2};
        dtBoundKernel::symmEigenvalues3(s1, ev);
        const double lm = 0.5*(3.0 - std::sqrt(5.0)), lp = 0.5*(3.0 + std::sqrt(5.0));
        expect("Jacobi |theta| = 5e159: eigenvalues {0, (3 - sqrt5)/2, (3 + sqrt5)/2}",
               std::fabs(ev[0]) < 1e-15 && rel(ev[1], lm, 1e-14) && rel(ev[2], lp, 1e-14), ev[1], lm);
        // OI-84 (T3-12): a subnormal apq = 1e-310 beside a second non-zero
        // off-diagonal. The theta form divided D = 1 by 2e-310 and overflowed
        // (killed under -DS26_FE_TRAPS); the D form never forms theta.
        const double s2[6] = {0, 1e-310, 0, 1, 1, 2};
        dtBoundKernel::symmEigenvalues3(s2, ev);
        expect("Jacobi apq = 1e-310: eigenvalues {0, (3 - sqrt5)/2, (3 + sqrt5)/2}",
               std::fabs(ev[0]) < 1e-15 && rel(ev[1], lm, 1e-14) && rel(ev[2], lp, 1e-14), ev[1], lm);
    }

    // ---- 4. S26.1 (design 2026-10-18-S26.1 F1-F5) -------------------------
    {
        // F1: eps_C1 = eps/2
        expect("F1: transientEpsilon(1e-2) = 5e-3", dtBoundKernel::transientEpsilon(1e-2) == 5e-3,
               dtBoundKernel::transientEpsilon(1e-2), 5e-3);
        // F1's guard at numerator 0: inactive, D formed but never divided by
        // (D = 0 and dt = 0 here, so a division would trap under S26_FE_TRAPS)
        double rate = -1, den = -1, dt = -1;
        int st = dtBoundKernel::transientRate(0.0, 0.0, 0.0, 0.0, 0.0, rate, den);
        expect("F1 numerator 0, D 0, dt 0: ok, rate exactly 0, no division", st == 0 && rate == 0 && den == 0, rate, den);
        st = dtBoundKernel::transientRate(0.0, 2.0, 1.0, 3.0, 1e-6, rate, den);
        expect("F1 numerator 0, D > 0: rate exactly 0, D = max = 3 logged", st == 0 && rate == 0 && den == 3.0, rate, den);
        expect("F1 rate 0: the bound is inactive", !dtBoundKernel::transientDt(0.0, 5e-3, dt) && dt == -1);
        // F1's guard at D 0 (and dt 0) with a numerator > 0: refused, no division
        expect("F1 numerator > 0, D 0: refused (status 5)",
               dtBoundKernel::transientRate(1.0, 0.0, 0.0, 0.0, 1e-6, rate, den) == dtBoundKernel::transientBadDenominator && rate == 0);
        expect("F1 numerator > 0, dt 0: refused (status 5)",
               dtBoundKernel::transientRate(1.0, 1.0, 0.0, 0.0, 0.0, rate, den) == dtBoundKernel::transientBadDenominator && rate == 0);
        // from rest: Vs^0 = 0, |Vs^1|_w = a >= |U^1|_w -> r = 1/dt1, dt2 = 2 eps_C1 dt1 (design F1)
        const double a = 3.7e-9, dt1 = 6e-6;
        st = dtBoundKernel::transientRate(a, a, 0.0, 0.5*a, dt1, rate, den);
        const bool on = dtBoundKernel::transientDt(rate, dtBoundKernel::transientEpsilon(1e-2), dt);
        expect("F1 from rest: r = 1/dt1", st == 0 && rel(rate, 1.0/dt1, 1e-15), rate, 1.0/dt1);
        expect("F1 from rest: dt2 = 2 eps_C1 dt1 = 6e-8", on && rel(dt, 1e-2*dt1, 1e-14), dt, 1e-2*dt1);
        // closed form at hand-chosen inputs: num 0.2, D = max(1, 0.9, 1.1) = 1.1, dt 1e-5
        st = dtBoundKernel::transientRate(0.2, 1.0, 0.9, 1.1, 1e-5, rate, den);
        expect("F1 closed form: r = 0.2/(1.1 1e-5) = 18181.8", st == 0 && den == 1.1 && rel(rate, 0.2/1.1/1e-5, 1e-15), rate, 0.2/1.1/1e-5);
        // the guard's floor: |dVs| <= |Vs^n| + |Vs^(n-1)| <= 2D gives dt^(n+1) >= eps_C1 dt^n
        std::srand(261);
        double worst = 1e300;
        for (int k = 0; k < 20000; ++k)
        {
            const double nn = std::rand()/double(RAND_MAX), no = std::rand()/double(RAND_MAX), nu = 2.0*std::rand()/double(RAND_MAX);
            const double num = (nn + no)*(std::rand()/double(RAND_MAX));
            const double dtn = 1e-7 + 1e-4*std::rand()/double(RAND_MAX);
            double r, d, b = 0;
            if (dtBoundKernel::transientRate(num, nn, no, nu, dtn, r, d) != 0) { worst = -1; break; }
            if (dtBoundKernel::transientDt(r, 5e-3, b)) { worst = std::fmin(worst, b/(5e-3*dtn)); }
        }
        expect("F1 floor: dt^(n+1)/(eps_C1 dt^n) >= 1 over 20000 random triangles", worst >= 1.0 - 1e-14 && worst < 1e300, worst, 1.0);
        // a lodged clot in flow: Vs jitter against D = |U|_w -> tiny rate, a large (inactive-scale) bound
        st = dtBoundKernel::transientRate(1e-15, 1e-12, 1e-12, 1e-3, 5e-5, rate, den);
        expect("F1 lodged: D = |U|_w, r = 2e-8 1/s, bound 2 eps_C1/r = 5e5 s", st == 0 && den == 1e-3 && dtBoundKernel::transientDt(rate, 5e-3, dt) && rel(dt, 5e5, 1e-12), dt, 5e5);
        // C7-style round trip of a kernel-produced rate at writePrecision 17
        dtBoundKernel::transientRate(0.2, 1.0, 0.9, 1.1, 1e-5, rate, den);
        std::printf("RESTART_TRANSIENT_RATE %.17g %a\n", rate, rate);
    }
    {
        // S41 (design 2026-11-27-S41 rev. 2.1, section 7): transientRateTwoPart
        double r2 = -1;
        // Num = 0: inactive, rate exactly 0, nothing divided (D, DPeak, dt 0: a division traps under S26_FE_TRAPS)
        int st = dtBoundKernel::transientRateTwoPart(0.0, 0.0, 0.0, 0.0, 0.0, r2);
        expect("S41 Num 0, D 0, DPeak 0, dt 0: ok, rate exactly 0", st == dtBoundKernel::transientOk && r2 == 0, r2, 0);
        // refusals with Num > 0, before any division
        expect("S41 Num > 0, D 0: refused (status 5)",
               dtBoundKernel::transientRateTwoPart(1.0, 0.5, 0.0, 1.0, 1e-6, r2) == dtBoundKernel::transientBadDenominator && r2 == 0);
        expect("S41 Num > 0, DPeak < D: refused (status 5)",
               dtBoundKernel::transientRateTwoPart(1.0, 0.5, 2.0, 1.0, 1e-6, r2) == dtBoundKernel::transientBadDenominator && r2 == 0);
        expect("S41 Num > 0, dt 0: refused (status 5)",
               dtBoundKernel::transientRateTwoPart(1.0, 0.5, 1.0, 1.0, 0.0, r2) == dtBoundKernel::transientBadDenominator && r2 == 0);
        // DPeak = D: today's rate bitwise; F2 <= Num, DPeak >= D: rate <= today's (1e4 random inputs each)
        std::srand(41);
        int notBitwise = 0, above = 0, bad = 0;
        for (int k = 0; k < 10000; ++k)
        {
            const double nn = std::rand()/double(RAND_MAX), no = std::rand()/double(RAND_MAX), nu = 2.0*std::rand()/double(RAND_MAX);
            const double num = (nn + no)*(1e-6 + std::rand()/double(RAND_MAX));
            const double f2 = num*(std::rand()/double(RAND_MAX));
            const double dtn = 1e-7 + 1e-4*std::rand()/double(RAND_MAX);
            double r, d, rs = -1, rp = -1;
            if (dtBoundKernel::transientRate(num, nn, no, nu, dtn, r, d) != 0 || !(d > 0)) { ++bad; continue; }
            const double dPeak = d*(1.0 + 1e3*std::rand()/double(RAND_MAX));
            if (dtBoundKernel::transientRateTwoPart(num, f2, d, d, dtn, rs) != 0
             || dtBoundKernel::transientRateTwoPart(num, f2, d, dPeak, dtn, rp) != 0) { ++bad; continue; }
            if (rs != r) { ++notBitwise; }
            if (rp > r) { ++above; }
        }
        expect("S41 DPeak = D: rate == today's num/(D dt) bitwise on 1e4 random inputs (mismatches)", bad == 0 && notBitwise == 0, notBitwise, bad);
        expect("S41 F2 <= Num, DPeak >= D: rate <= today's on 1e4 random inputs (rows above)", bad == 0 && above == 0, above, bad);
        // W86 row 800 (design section 7): r = max(2.273e-4, 3.274e-3)/dt, the coherent term binds
        const double nW = 1.3712e-13, dW = 2.7558e-11, fW = 9.0218e-14, dtW = 4.8610e-5, pW = 6.0334e-10;
        st = dtBoundKernel::transientRateTwoPart(nW, fW, dW, pW, dtW, r2);
        expect("S41 W86 row 800: Num/DPeak = 2.273e-4", rel(nW/pW, 2.273e-4, 5e-4), nW/pW, 2.273e-4);
        expect("S41 W86 row 800: F2/D = 3.274e-3", rel(fW/dW, 3.274e-3, 5e-4), fW/dW, 3.274e-3);
        expect("S41 W86 row 800: rate = max(2.273e-4, 3.274e-3)/dt = 3.274e-3/dt",
               st == dtBoundKernel::transientOk && rel(r2*dtW, 3.274e-3, 5e-4) && r2 == std::fmax(nW/pW, fW/dW)/dtW, r2*dtW, 3.274e-3);
    }
    {
        // F2 = the exact root: E(dt)^2 = sum w (dt sigma)^2/sum w, dt = eps/sigma_w
        std::srand(2612);
        const int n = 500;
        double w[n], sg[n], sw = 0, sws = 0;
        for (int k = 0; k < n; ++k)
        {
            const double th = std::pow(10.0, -6.0*std::rand()/double(RAND_MAX));
            const double s = th*1e3*(std::rand()/double(RAND_MAX));
            w[k] = 1e-16*s*s;
            sg[k] = 1e4*std::rand()/double(RAND_MAX);
            sw += w[k];
            sws += w[k]*sg[k]*sg[k];
        }
        double dt = -1, sigW = -1;
        const bool on = dtBoundKernel::beAccuracyWeightedDt(sw, sws, 1e-2, dt, sigW);
        auto E = [&](double d) { double e = 0; for (int k = 0; k < n; ++k) { e += w[k]*(d*sg[k])*(d*sg[k]); } return std::sqrt(e/sw); };
        expect("F2: E(dt_beAcc) = eps (the closed form is the root)", on && rel(E(dt), 1e-2, 1e-13), E(dt), 1e-2);
        double lo = 0, hi = 1.0;
        for (int it = 0; it < 200; ++it) { const double mid = 0.5*(lo + hi); (E(mid) < 1e-2 ? lo : hi) = mid; }
        expect("F2: bisection root of E(dt) = eps equals eps sqrt(sum w/sum w sigma^2)", rel(0.5*(lo + hi), dt, 1e-13), 0.5*(lo + hi), dt);
        expect("F2: dt = eps sqrt(sum w/sum w sigma^2)", rel(dt, 1e-2*std::sqrt(sw/sws), 1e-14), dt, 1e-2*std::sqrt(sw/sws));
        // inactive: all-blood (sum w 0) and from rest (sigma 0); no division (traps)
        double d2 = -1, s2 = -1;
        expect("F2: sum w 0 (theta 0 or be = I): inactive, sigma_w 0", !dtBoundKernel::beAccuracyWeightedDt(0.0, 0.0, 1e-2, d2, s2) && d2 == -1 && s2 == 0);
        expect("F2: sum w > 0, sum w sigma^2 0: inactive", !dtBoundKernel::beAccuracyWeightedDt(1e-12, 0.0, 1e-2, d2, s2) && d2 == -1 && s2 == 0);
        // OI-88: a trace cell (theta 1e-4, sigma 1e5) sets the max form; it moves the weighted form by theta^2
        const double body = 1e-16*2.1*2.1, trace = 1e-16*(1e-4*4.68)*(1e-4*4.68);
        double dtMaxForm = 0, dtB = 0;
        dtBoundKernel::beAccuracyDt(2.0*1e5, 0.0, 1e-2, dtMaxForm);
        double dW = 0, sW = 0, dW0 = 0, sW0 = 0;
        dtBoundKernel::beAccuracyWeightedDt(100*body, 100*body*1e2*1e2, 1e-2, dW0, sW0);
        dtBoundKernel::beAccuracyWeightedDt(100*body + trace, 100*body*1e2*1e2 + trace*1e10, 1e-2, dW, sW);
        dtBoundKernel::beAccuracyDt(2.0*1e2, 0.0, 1e-2, dtB);
        expect("F2 OI-88: the trace cell sets the max form at 1e-7 s", rel(dtMaxForm, 1e-7, 1e-14), dtMaxForm, 1e-7);
        expect("F2 OI-88: the weighted form stays within 0.1% of the body's eps/sigma = 1e-4 s", rel(dW0, dtB, 1e-14) && dW > 0.999*dW0 && dW < dW0, dW, dW0);
    }
    {
        // F3 inactive at s = 0 (and at advection 0): no division (traps)
        double dt = -1, ra = -1;
        expect("F3: s = 0: inactive, r_a 0", !dtBoundKernel::transportDt(0.0, 0.0, 1e-2, dt, ra) && dt == -1 && ra == 0);
        expect("F3: s != 0, Vs = 0: inactive, r_a 0", !dtBoundKernel::transportDt(0.0, 1e-20, 1e-2, dt, ra) && dt == -1 && ra == 0);
        // F3 with BOTH refusals gone (solver-engineer 16; verification 15: each alone is an equivalent mutant, the other covers):
        // at advection 0 AND s 0 (and their signed zeros) the kernel would form sqrt(0)/sqrt(0) = 0/0 -- FE_INVALID, a trap under
        // S26_FE_TRAPS, a NaN r_a without it. The refusal must return before it, leaving r_a exactly 0 and dt untouched.
        {
            const double zs[2] = {0.0, -0.0};
            bool allOff = true;
            for (double za : zs)
            {
                for (double zc : zs)
                {
                    double dtZ = -1, raZ = -1;
                    const bool onZ = dtBoundKernel::transportDt(za, zc, 1e-2, dtZ, raZ);
                    allOff = allOff && !onZ && dtZ == -1 && raZ == 0 && std::isfinite(raZ);
                }
            }
            expect("F3 double guard: advection 0 and s 0 (all signed zeros): refused before 0/0, r_a 0, dt untouched", allOff);
        }
        // a Gaussian s(x) = exp(-x^2/(2 sig^2)) translating at V: r_a = V/(sqrt2 sig), so V dt = 2 eps l_s, l_s = sqrt2 sig
        const double sig = 8.19e-6, V = 2.87e-2, h = sig/400;
        double sa = 0, ss = 0;
        for (int k = -8000; k <= 8000; ++k)
        {
            const double x = k*h;
            const double s = std::exp(-x*x/(2*sig*sig));
            const double sp = (std::exp(-(x + h)*(x + h)/(2*sig*sig)) - std::exp(-(x - h)*(x - h)/(2*sig*sig)))/(2*h);
            sa += h*(V*sp)*(V*sp);
            ss += h*s*s;
        }
        const bool on = dtBoundKernel::transportDt(sa, ss, 1e-2, dt, ra);
        expect("F3: translating Gaussian, r_a = V/(sqrt2 sigma)", on && rel(ra, V/(std::sqrt(2.0)*sig), 1e-5), ra, V/(std::sqrt(2.0)*sig));
        expect("F3: V dt = 2 eps l_s (l_s = sqrt2 sigma)", rel(V*dt, 2e-2*std::sqrt(2.0)*sig, 1e-5), V*dt, 2e-2*std::sqrt(2.0)*sig);
    }
    {
        // F4: the margin is OpenFOAM's literal's supremum
        expect("F4: strictBoundMargin = 1 + (1 - 0.99)", rel(dtBoundKernel::strictBoundMargin, 1.0 + (1.0 - dtBoundKernel::adjustDeltaTRoundUp), 1e-15),
               dtBoundKernel::strictBoundMargin, 1.0 + (1.0 - dtBoundKernel::adjustDeltaTRoundUp));
        // the replay at hand-checked points (Time.C L82-94)
        expect("F4 replay: T 1e-4, dt 3.3e-5 -> N 4, 2.5e-5", rel(dtBoundKernel::adjustDeltaTReplay(1e-4, 3.3e-5), 2.5e-5, 1e-15));
        expect("F4 replay: T/dt 1.005 -> N 1, dt' = T (raised 0.5%)", rel(dtBoundKernel::adjustDeltaTReplay(1.005e-5, 1e-5), 1.005e-5, 1e-15));
        expect("F4 replay: T 0 -> N 0, dt unchanged", dtBoundKernel::adjustDeltaTReplay(0.0, 7e-6) == 7e-6);
        expect("F4 replay: T/dt 0.5 -> N label(1.49) 1, dt' = T", rel(dtBoundKernel::adjustDeltaTReplay(5e-6, 1e-5), 5e-6, 1e-15));
        // every k and every fraction f of T/dt = k + f: OpenFOAM's step from dt_b/1.01 is < dt_b,
        // and sup dt'/dt -> 1.01 (the margin is not slack)
        int crossings = 0, tried = 0;
        double supRatio = 0;
        const double fr[11] = {0.0, 1e-9, 1e-4, 3e-3, 0.0099, 0.00999999, 0.01, 0.015, 0.0199, 0.5, 0.999};
        for (int k = 1; k <= 3000; ++k)
        {
            for (double f : fr)
            {
                const double dtb = 1e-6*(1.0 + 0.37*(k % 7));
                const double dtp = dtBoundKernel::strictBoundPresented(dtb);
                const double T = (k + f)*dtp;
                const double dtq = dtBoundKernel::adjustDeltaTReplay(T, dtp);
                ++tried;
                crossings += !(dtq < dtb);
                supRatio = std::fmax(supRatio, dtq/dtp);
            }
        }
        expect("F4: OpenFOAM's adjusted step from dt_b/1.01 is < dt_b at every k <= 3000 and f", crossings == 0 && tried == 33000, crossings, tried);
        expect("F4: sup dt'/dt over the sweep is in (1.0099, 1.01): the margin is tight", supRatio > 1.0099 && supRatio < 1.01, supRatio, 1.01);
        // without the margin the strict bound IS crossed (k = 1, f just under 0.01)
        const double dtb = 1e-6;
        expect("F4: unmargined, T/dt 1.00999999 -> dt' > dt_b (the defect OI-87)", dtBoundKernel::adjustDeltaTReplay(1.00999999*dtb, dtb) > dtb);
        // the setTimeStep refusal's predicate
        expect("F4: functionObject type setTimeStep is refused", dtBoundKernel::timeStepSetter("setTimeStep"));
        expect("F4: writeObjects / coded / empty types are not", !dtBoundKernel::timeStepSetter("writeObjects")
               && !dtBoundKernel::timeStepSetter("coded") && !dtBoundKernel::timeStepSetter(""));
    }
    {
        // item 9: eigenvectors; eigenvalues bit-for-bit those of symmEigenvalues3
        std::srand(2619);
        bool same = true;
        double worstRes = 0, worstOrth = 0;
        for (int k = 0; k < 500; ++k)
        {
            double m[6];
            for (double& x : m) { x = 2.0*std::rand()/double(RAND_MAX) - 1.0; }
            if (k % 5 == 0) { m[2] = 0; m[4] = 0; m[5] = 0; }   // a 2-D content: zero extent along z
            double e1[3], e2[3], v[9];
            dtBoundKernel::symmEigenvalues3(m, e1);
            dtBoundKernel::symmEigen3(m, e2, v);
            same &= e1[0] == e2[0] && e1[1] == e2[1] && e1[2] == e2[2];
            const double M[3][3] = {{m[0], m[1], m[2]}, {m[1], m[3], m[4]}, {m[2], m[4], m[5]}};
            for (int j = 0; j < 3; ++j)
            {
                for (int i = 0; i < 3; ++i)
                {
                    const double mv = M[i][0]*v[j] + M[i][1]*v[3 + j] + M[i][2]*v[6 + j];
                    worstRes = std::fmax(worstRes, std::fabs(mv - e2[j]*v[3*i + j]));
                }
                for (int l = 0; l < 3; ++l)
                {
                    const double dot = v[j]*v[l] + v[3 + j]*v[3 + l] + v[6 + j]*v[6 + l];
                    worstOrth = std::fmax(worstOrth, std::fabs(dot - (j == l ? 1.0 : 0.0)));
                }
            }
        }
        expect("item 9: symmEigen3's eigenvalues equal symmEigenvalues3's bit for bit (500 random, 100 2-D)", same);
        expect("item 9: |M v - lambda v| < 1e-12 for every eigenpair", worstRes < 1e-12, worstRes, 1e-12);
        expect("item 9: the eigenvectors are orthonormal to 1e-12", worstOrth < 1e-12, worstOrth, 1e-12);
    }

    std::printf(fails ? "S26 KERNEL TEST FAILED (%d)\n" : "S26 KERNEL TEST PASSED\n", fails);
    return fails ? 1 : 0;
}
