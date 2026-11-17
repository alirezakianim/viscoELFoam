// S27 host kernel test, part 2: K2-C (design research/designs/2026-10-20-S27-
// ghost-network.md rev. 2 + amendment 2.1, APPROVED by Alireza 2026-10-20,
// section 3 C, section 6 "Offline" K2-C, R3; docket research/investigations/
// 20261020-0606-20261019-b86-l23-session1/, numerics 03 Q1, red team 04 C2).
//
// blockCoupledKernel.H's solveStep, the very text the solver includes, on
//   F1  the two-cell fixture (isSkel 1 | 0), open inlet on the skeleton cell,
//       open outlet on the lumen cell, walls: the masked internal face's El
//       (sigma AND Pi parts, both nonzero in the shipped form) is 0, and so is
//       the lumen cell's open boundary face's; the unmasked open face keeps
//       the shipped El bitwise; the post-solve cell sums of F_f (continuity:
//       the matrix and the write-back agree) are at round-off; FelB in the
//       isSkel = 1 cell, the solver's reconstruct of the UNMASKED face force,
//       is shipped bitwise;
//   F2  a skewed 7 x 5 mesh with 40% lumen cells, 2 non-orthogonal
//       back-substitutions: El == 0 on every face with an isSkel = 0 side,
//       shipped bitwise on every other face, cell sums at round-off;
//   F3  the same mesh with every cell isSkel = 1: a digest of x, F and bF is
//       printed (`DIGEST allSkel <hex>`); the driver compares it with the same
//       test built on the pre-S27 kernel (bitwise: no body face changes).
//       S30 (design 2026-11-16-S30-kept-analysis.md section 2.6): F3 is the
//       orthogonal solve (k = 0), whose one back-substitution is refined as
//       before; at k = 2 S30's unrefined first solve moves x at round-off.
// Each in both lumen modes (eliminate, the children's; identityRows).
//
// Compiled by scripts/s27_kernel_tests.py like check_s19_block_coupled.py
// (`c++ -std=c++14 -O2 -ffp-contract=off`, -lumfpack); prints
// "S27 BLOCK KERNEL TEST PASSED" and exits 0, or exits 1 on any FAIL. The
// driver PLANTS the negatives (a mutated kernel copy and/or one switch):
//   -DS27_NEG_ZERO_FSIGE   (on an unmasked kernel) zero coef.fSigE on masked
//                          faces in place of El: El = -S.interp(Fel) != 0.
//   -DS27_NEG_PI_ONLY      (on an unmasked kernel) remove only the Pi part of
//                          El on masked faces: El = El_sigma != 0.
//   -DS27_NEG_MASK_BEFORE_RECONSTRUCT  zero the masked faces' force BEFORE
//                          the reconstruct: FelB in the skeleton cell moves.
#include "blockCoupledKernel.H"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

using namespace blockCoupled;
typedef std::vector<double> Vec;

// S30: solveStep takes the R3 stencil and the pattern state; built on the
// pre-S27 kernel (the pre-S30 call) with -DS27_PRE_S30_KERNEL.
template<class LU>
static void runStep(const Mesh& m, const Coeffs& c, const int k, const Vec& x0, LU& lu, Step& s)
{
#ifdef S27_PRE_S30_KERNEL
    solveStep(m, c, k, x0, lu, s);
#else
    std::vector<LsqRow> L;
    if (c.r3) lsqRows(m, L);
    Pattern pat;
    solveStep(m, c, k, x0, lu, s, L, pat);
#endif
}

static int fails = 0;
static void check(const bool ok, const char* tag, const char* what, const double v)
{
    std::printf("%s %s %s (%.6e)\n", ok ? "PASS" : "FAIL", tag, what, v);
    if (!ok) { ++fails; }
}

// ---- the fixture's face forces: sigma and Pi parts, per face ----
struct Forces
{
    Vec sig, pi, bSig, bPi;   // internal and boundary faces
};

// fvc::reconstruct (OF-13 fvcReconstruct.C): inv(sum_f S S/|S|) & sum_f
// S ssf/|S|, both sums unsigned over every face of the cell (surfaceSum).
static void reconstruct(const Mesh& m, const Vec& f, const Vec& bf, Vec& FX, Vec& FY)
{
    const int N = m.nCells;
    Vec Mxx(N, 0.0), Mxy(N, 0.0), Myy(N, 0.0), rx(N, 0.0), ry(N, 0.0);
    auto add = [&](int P, double Sx, double Sy, double magS, double v)
    {
        Mxx[P] += Sx*Sx/magS; Mxy[P] += Sx*Sy/magS; Myy[P] += Sy*Sy/magS;
        rx[P] += Sx*v/magS; ry[P] += Sy*v/magS;
    };
    for (std::size_t i = 0; i < m.own.size(); ++i)
    {
        add(m.own[i], m.Sx[i], m.Sy[i], m.magS[i], f[i]);
        add(m.nei[i], m.Sx[i], m.Sy[i], m.magS[i], f[i]);
    }
    for (std::size_t b = 0; b < m.bCell.size(); ++b)
    {
        add(m.bCell[b], m.bSx[b], m.bSy[b], m.bMagS[b], bf[b]);
    }
    FX.assign(N, 0.0); FY.assign(N, 0.0);
    for (int P = 0; P < N; ++P)
    {
        const double det = Mxx[P]*Myy[P] - Mxy[P]*Mxy[P];
        FX[P] = (Myy[P]*rx[P] - Mxy[P]*ry[P])/det;
        FY[P] = (Mxx[P]*ry[P] - Mxy[P]*rx[P])/det;
    }
}

static bool faceMasked(const Coeffs& c, int o, int n) { return !(c.isSkel[o] && c.isSkel[n]); }

// The SHIPPED El expressions (blockCoupledKernel.H solveStep, pre-S27),
// operator for operator.
static double shippedEl(const Mesh& m, const Coeffs& c, std::size_t f)
{
    const int o = m.own[f], n = m.nei[f]; const double wf = m.w[f];
    return c.fSigE[f]
      - m.Sx[f]*(wf*c.FelX[o] + (1 - wf)*c.FelX[n])
      - m.Sy[f]*(wf*c.FelY[o] + (1 - wf)*c.FelY[n]);
}
static double shippedBEl(const Mesh& m, const Coeffs& c, std::size_t bf)
{
    const int P = m.bCell[bf];
    return c.bFSigE[bf] - m.bSx[bf]*c.FelX[P] - m.bSy[bf]*c.FelY[P];
}

// The .C order (solveBlockCoupledStep): FelB = reconstruct(fSigmaEB) from the
// UNMASKED face force, then coef.fSigE = fSigmaEB. The negatives replace the
// solver-side step a wrong C would have taken.
static void setForces(const Mesh& m, Coeffs& c, const Forces& F, Vec& FelSigX, Vec& FelSigY, Vec& FelPiX, Vec& FelPiY)
{
    const std::size_t nF = m.own.size(), nB = m.bCell.size();
    Vec f(nF), bf(nB);
    for (std::size_t i = 0; i < nF; ++i) f[i] = F.sig[i] + F.pi[i];
    for (std::size_t b = 0; b < nB; ++b) bf[b] = F.bSig[b] + F.bPi[b];
    reconstruct(m, F.sig, F.bSig, FelSigX, FelSigY);
    reconstruct(m, F.pi, F.bPi, FelPiX, FelPiY);
#ifdef S27_NEG_MASK_BEFORE_RECONSTRUCT
    {
        Vec fm(f), bfm(bf);
        for (std::size_t i = 0; i < nF; ++i) if (faceMasked(c, m.own[i], m.nei[i])) fm[i] = 0;
        for (std::size_t b = 0; b < nB; ++b) if (m.bOpen[b] && !c.isSkel[m.bCell[b]]) bfm[b] = 0;
        reconstruct(m, fm, bfm, c.FelX, c.FelY);
    }
#else
    reconstruct(m, f, bf, c.FelX, c.FelY);
#endif
    c.fSigE = f;
    c.bFSigE = bf;
#ifdef S27_NEG_ZERO_FSIGE
    for (std::size_t i = 0; i < nF; ++i) if (faceMasked(c, m.own[i], m.nei[i])) c.fSigE[i] = 0;
    for (std::size_t b = 0; b < nB; ++b) if (!c.isSkel[m.bCell[b]]) c.bFSigE[b] = 0;
#endif
#ifdef S27_NEG_PI_ONLY
    // El_Pi := 0 only: fSigE_f -> sig_f + S.interp(FelPi)_f on masked faces
    for (std::size_t i = 0; i < nF; ++i)
    {
        const int o = m.own[i], n = m.nei[i]; const double wf = m.w[i];
        if (faceMasked(c, o, n))
        {
            c.fSigE[i] = F.sig[i]
              + m.Sx[i]*(wf*FelPiX[o] + (1 - wf)*FelPiX[n])
              + m.Sy[i]*(wf*FelPiY[o] + (1 - wf)*FelPiY[n]);
        }
    }
    for (std::size_t b = 0; b < nB; ++b)
    {
        const int P = m.bCell[b];
        if (!c.isSkel[P])
        {
            c.bFSigE[b] = F.bSig[b] + m.bSx[b]*FelPiX[P] + m.bSy[b]*FelPiY[P];
        }
    }
#endif
}

// ---- the coefficients (the s19 test's makeCoeffs pattern) ----
static Coeffs makeCoeffs(const Mesh& m, const std::vector<int>& bPatch, std::mt19937& rng, const std::vector<char>& isSkel)
{
    std::uniform_real_distribution<double> U01(0.0, 1.0), Upm(-1.0, 1.0);
    const int N = m.nCells; const std::size_t nF = m.own.size(), nB = m.bCell.size();
    Coeffs c;
    for (int k = 0; k < 2; ++k)
    {
        c.dU[k].resize(N); c.sU[k].resize(N); c.dVs[k].resize(N); c.sVs[k].resize(N);
    }
    c.upU.resize(nF); c.loU.resize(nF); c.upVs.resize(nF); c.loVs.resize(nF);
    Vec offU(N, 0.0), offV(N, 0.0);
    for (std::size_t f = 0; f < nF; ++f)
    {
        c.upU[f] = -0.5*(1 + U01(rng)); c.loU[f] = -0.5*(1 + U01(rng));
        c.upVs[f] = -0.3*(1 + U01(rng)); c.loVs[f] = -0.3*(1 + U01(rng));
        offU[m.own[f]] += std::fabs(c.upU[f]); offU[m.nei[f]] += std::fabs(c.loU[f]);
        offV[m.own[f]] += std::fabs(c.upVs[f]); offV[m.nei[f]] += std::fabs(c.loVs[f]);
    }
    c.K.resize(N); c.Kres.resize(N); c.phiF.resize(N); c.phiS.resize(N);
    c.isSkel = isSkel;
    for (int P = 0; P < N; ++P)
    {
        for (int k = 0; k < 2; ++k)
        {
            c.dU[k][P] = offU[P] + m.V[P]*(5 + U01(rng));
            c.dVs[k][P] = offV[P] + m.V[P]*(3 + U01(rng));
            c.sU[k][P] = m.V[P]*Upm(rng);
            c.sVs[k][P] = m.V[P]*Upm(rng);
        }
        c.K[P] = 1 + 40*U01(rng);
        c.Kres[P] = 3*U01(rng);
        c.phiS[P] = c.isSkel[P] ? 0.05 + 0.4*U01(rng) : 1e-4*U01(rng);
        c.phiF[P] = 1 - c.phiS[P];
    }
    c.phiFf.resize(nF); c.phiSf.resize(nF); c.rAf.resize(nF); c.cEf.resize(nF);
    for (std::size_t f = 0; f < nF; ++f)
    {
        const int o = m.own[f], n = m.nei[f];
        c.phiFf[f] = m.w[f]*c.phiF[o] + (1 - m.w[f])*c.phiF[n];
        c.phiSf[f] = 1 - c.phiFf[f];
        c.rAf[f] = 0.05*(1 + U01(rng));
        c.cEf[f] = 0.02*(0.5 + U01(rng))*(U01(rng) < 0.5 ? -1 : 1);
    }
    c.bPhiF.resize(nB); c.bPhiS.resize(nB); c.bRAf.resize(nB); c.bCE.resize(nB);
    c.bWallFlux.assign(nB, 0.0);
    c.pvIC.resize(nB); c.pvBC.resize(nB); c.pgIC.resize(nB); c.pgBC.resize(nB);
    for (std::size_t b = 0; b < nB; ++b)
    {
        const int P = m.bCell[b];
        c.bPhiF[b] = c.phiF[P]; c.bPhiS[b] = c.phiS[P];
        c.bRAf[b] = 0.05*(1 + U01(rng));
        c.bCE[b] = 0.02*(0.5 + U01(rng))*(U01(rng) < 0.5 ? -1 : 1);
        if (bPatch[b] == 2)
        {
            c.pvIC[b] = 1; c.pvBC[b] = 0; c.pgIC[b] = 0; c.pgBC[b] = 0;
        }
        else
        {
            const double pb = bPatch[b] == 0 ? 0.0737066 : 0.0;
            const double dcb = 2.0*m.bMagS[b]/m.V[P];
            c.pvIC[b] = 0; c.pvBC[b] = pb; c.pgIC[b] = -dcb; c.pgBC[b] = dcb*pb;
        }
    }
    c.r3 = false;
    c.nu3w.assign(nF, 0.0);
    c.bNu3w.assign(nB, 0.0);
    return c;
}

// ---- meshes ----
struct Geo { Mesh m; std::vector<int> bPatch; };   // 0 inlet 1 outlet 2 wall

static Geo makeMesh(const int nx, const int ny, const double s)
{
    Geo g; Mesh& m = g.m;
    const double Lx = 1.0*nx/4.0, Ly = 0.6;
    Vec xs(nx + 1), ys(ny + 1);
    for (int i = 0; i <= nx; ++i) xs[i] = Lx*i/nx;
    for (int j = 0; j <= ny; ++j) ys[j] = Ly*std::pow(double(j)/ny, 1.2);
    auto vx = [&](int i, int j) { return xs[i] + s*ys[j]; };
    auto vy = [&](int, int j) { return ys[j]; };
    const int N = nx*ny; m.nCells = N;
    m.V.resize(N); m.Cx.resize(N); m.Cy.resize(N);
    auto cid = [&](int i, int j) { return j*nx + i; };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const int c = cid(i, j);
            m.V[c] = (xs[i + 1] - xs[i])*(ys[j + 1] - ys[j]);
            m.Cx[c] = 0.25*(vx(i, j) + vx(i + 1, j) + vx(i, j + 1) + vx(i + 1, j + 1));
            m.Cy[c] = 0.5*(ys[j] + ys[j + 1]);
        }
    auto addFace = [&](int o, int n, double ax, double ay, double bx, double by)
    {
        double Sx = by - ay, Sy = -(bx - ax);
        const double dxo = m.Cx[n] - m.Cx[o], dyo = m.Cy[n] - m.Cy[o];
        if (Sx*dxo + Sy*dyo < 0) { Sx = -Sx; Sy = -Sy; }
        const double fx = 0.5*(ax + bx), fy = 0.5*(ay + by);
        const double magS = std::sqrt(Sx*Sx + Sy*Sy);
        const double so = std::fabs(Sx*(fx - m.Cx[o]) + Sy*(fy - m.Cy[o]));
        const double sn = std::fabs(Sx*(m.Cx[n] - fx) + Sy*(m.Cy[n] - fy));
        const double nxv = Sx/magS, nyv = Sy/magS;
        const double ndot = nxv*dxo + nyv*dyo, dmag = std::sqrt(dxo*dxo + dyo*dyo);
        const double ndc = 1.0/std::max(ndot, 0.05*dmag);
        m.own.push_back(o); m.nei.push_back(n);
        m.Sx.push_back(Sx); m.Sy.push_back(Sy); m.magS.push_back(magS);
        m.w.push_back(sn/(so + sn)); m.ndc.push_back(ndc);
        m.kx.push_back(nxv - dxo*ndc); m.ky.push_back(nyv - dyo*ndc);
    };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            if (i + 1 < nx) addFace(cid(i, j), cid(i + 1, j), vx(i + 1, j), vy(i + 1, j), vx(i + 1, j + 1), vy(i + 1, j + 1));
            if (j + 1 < ny) addFace(cid(i, j), cid(i, j + 1), vx(i, j + 1), vy(i, j + 1), vx(i + 1, j + 1), vy(i + 1, j + 1));
        }
    auto addB = [&](int c, double Sx, double Sy, int patch)
    {
        m.bCell.push_back(c); m.bSx.push_back(Sx); m.bSy.push_back(Sy);
        m.bMagS.push_back(std::sqrt(Sx*Sx + Sy*Sy)); m.bOpen.push_back(patch < 2 ? 1 : 0);
        g.bPatch.push_back(patch);
    };
    for (int j = 0; j < ny; ++j)
    {
        const double dy = ys[j + 1] - ys[j];
        addB(cid(0, j), -dy, s*dy, 0);
        addB(cid(nx - 1, j), dy, -s*dy, 1);
    }
    for (int i = 0; i < nx; ++i)
    {
        const double dx = xs[i + 1] - xs[i];
        addB(cid(i, 0), 0.0, -dx, 2);
        addB(cid(i, ny - 1), 0.0, dx, 2);
    }
    return g;
}

static Forces makeForces(const Mesh& m, std::mt19937& rng)
{
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    Forces F;
    auto v = [&](double magS) { return magS*(0.3 + U01(rng))*(U01(rng) < 0.5 ? -1 : 1); };
    for (std::size_t i = 0; i < m.own.size(); ++i) { F.sig.push_back(v(m.magS[i])); F.pi.push_back(v(m.magS[i])); }
    for (std::size_t b = 0; b < m.bCell.size(); ++b) { F.bSig.push_back(v(m.bMagS[b])); F.bPi.push_back(v(m.bMagS[b])); }
    return F;
}

static double maxRelCellSum(const Mesh& m, const Step& s)
{
    Vec scale(m.nCells, 0.0);
    for (std::size_t f = 0; f < m.own.size(); ++f) { scale[m.own[f]] += std::fabs(s.F[f]); scale[m.nei[f]] += std::fabs(s.F[f]); }
    for (std::size_t b = 0; b < m.bCell.size(); ++b) scale[m.bCell[b]] += std::fabs(s.bF[b]);
    double r = 0;
    for (int P = 0; P < m.nCells; ++P) r = std::max(r, std::fabs(s.cellSum[P])/scale[P]);
    return r;
}

static std::uint64_t fnv(std::uint64_t h, const Vec& v)
{
    for (double d : v)
    {
        unsigned char b[8]; std::memcpy(b, &d, 8);
        for (int k = 0; k < 8; ++k) { h ^= b[k]; h *= 1099511628211ull; }
    }
    return h;
}

// El checks shared by F1 and F2: masked -> exactly 0; unmasked -> shipped bitwise
static void checkEl(const Mesh& m, const Coeffs& c, const Step& s, const char* tag, int& nMasked, int& nBMasked)
{
    int badM = 0, badU = 0; nMasked = 0; nBMasked = 0; double worst = 0;
    for (std::size_t f = 0; f < m.own.size(); ++f)
    {
        if (faceMasked(c, m.own[f], m.nei[f]))
        {
            ++nMasked; if (s.El[f] != 0) { ++badM; worst = std::max(worst, std::fabs(s.El[f])); }
        }
        else if (s.El[f] != shippedEl(m, c, f)) { ++badU; }
    }
    for (std::size_t b = 0; b < m.bCell.size(); ++b)
    {
        if (!m.bOpen[b]) continue;
        if (!c.isSkel[m.bCell[b]])
        {
            ++nBMasked; if (s.bEl[b] != 0) { ++badM; worst = std::max(worst, std::fabs(s.bEl[b])); }
        }
        else if (s.bEl[b] != shippedBEl(m, c, b)) { ++badU; }
    }
    char w[200];
    std::snprintf(w, sizeof w, "El == 0 on every face with an isSkel = 0 side (%d internal, %d open boundary)", nMasked, nBMasked);
    check(badM == 0 && nMasked + nBMasked > 0, tag, w, worst);
    check(badU == 0, tag, "El == shipped bitwise on every other face", double(badU));
}

int main()
{
    setvbuf(stdout, 0, _IONBF, 0);
    for (int mode = 0; mode < 2; ++mode)
    {
        const bool elim = mode == 0;
        const char* T1 = elim ? "K2-C F1 eliminate" : "K2-C F1 identityRows";
        const char* T2 = elim ? "K2-C F2 eliminate" : "K2-C F2 identityRows";

        // ---------------- F1: two cells, isSkel 1 | 0 ----------------
        {
            Geo g = makeMesh(2, 1, 0.0);
            const Mesh& m = g.m;
            std::mt19937 rng(2027);
            Coeffs c = makeCoeffs(m, g.bPatch, rng, std::vector<char>{1, 0});
            c.eliminateLumen = elim;
            const Forces F = makeForces(m, rng);
            Vec fsx, fsy, fpx, fpy;
            setForces(m, c, F, fsx, fsy, fpx, fpy);

            // the shipped El of the masked face and its two parts (the
            // premise of the Pi-only and zero-fSigE negatives)
            {
                Vec fx, fy; Vec f(F.sig.size()), bf(F.bSig.size());
                for (std::size_t i = 0; i < f.size(); ++i) f[i] = F.sig[i] + F.pi[i];
                for (std::size_t b = 0; b < bf.size(); ++b) bf[b] = F.bSig[b] + F.bPi[b];
                reconstruct(m, f, bf, fx, fy);
                const double wf = m.w[0];
                const double elSig = F.sig[0] - m.Sx[0]*(wf*fsx[0] + (1 - wf)*fsx[1]) - m.Sy[0]*(wf*fsy[0] + (1 - wf)*fsy[1]);
                const double elPi = F.pi[0] - m.Sx[0]*(wf*fpx[0] + (1 - wf)*fpx[1]) - m.Sy[0]*(wf*fpy[0] + (1 - wf)*fpy[1]);
                std::printf("%s shipped masked-face El_sigma %.6e El_Pi %.6e\n", T1, elSig, elPi);
                check(std::fabs(elSig) > 1e-3*m.magS[0] && std::fabs(elPi) > 1e-3*m.magS[0], T1,
                    "fixture: the masked face's shipped El_sigma and El_Pi are both nonzero", std::fabs(elSig));
                // FelB in the isSkel = 1 cell: the solver's reconstruct of the
                // UNMASKED face force, bitwise
                check(c.FelX[0] == fx[0] && c.FelY[0] == fy[0], T1,
                    "FelB in the isSkel = 1 cell == reconstruct(unmasked fSigmaEB) bitwise", c.FelX[0] - fx[0]);
            }

            Vec x0(5*m.nCells, 0.0);
            UmfpackLU lu; Step s;
            runStep(m, c, 0, x0, lu, s);
            check(s.status == 0, T1, "step status OK", double(s.status));
            int nM, nBM;
            checkEl(m, c, s, T1, nM, nBM);
            check(nM == 1 && nBM == 1, T1, "fixture masks the internal face and the lumen outlet face", double(nM + nBM));
            const double cs = maxRelCellSum(m, s);
            check(cs <= 1e-10, T1, "continuity: max |cellSum|/sum|F| at round-off (matrix and write-back agree)", cs);
        }

        // ---------------- F2: 7 x 5 skewed, 40% lumen ----------------
        {
            Geo g = makeMesh(7, 5, 0.3);
            const Mesh& m = g.m;
            std::mt19937 rng(20261020);
            std::uniform_real_distribution<double> U01(0.0, 1.0);
            std::vector<char> sk(m.nCells);
            for (int P = 0; P < m.nCells; ++P) sk[P] = U01(rng) < 0.4 ? 0 : 1;
            Coeffs c = makeCoeffs(m, g.bPatch, rng, sk);
            c.eliminateLumen = elim;
            const Forces F = makeForces(m, rng);
            Vec fsx, fsy, fpx, fpy;
            setForces(m, c, F, fsx, fsy, fpx, fpy);
            Vec x0(5*m.nCells); for (auto& v : x0) v = 0.05*(2*U01(rng) - 1);
            UmfpackLU lu; Step s;
            runStep(m, c, 2, x0, lu, s);
            check(s.status == 0, T2, "step status OK", double(s.status));
            int nM, nBM;
            checkEl(m, c, s, T2, nM, nBM);
            const double cs = maxRelCellSum(m, s);
            check(cs <= 1e-10, T2, "continuity: max |cellSum|/sum|F| at round-off", cs);
        }

        // ---------------- F3: all isSkel = 1, the digest ----------------
        {
            Geo g = makeMesh(7, 5, 0.3);
            const Mesh& m = g.m;
            std::mt19937 rng(777);
            Coeffs c = makeCoeffs(m, g.bPatch, rng, std::vector<char>(m.nCells, 1));
            c.eliminateLumen = elim;
            const Forces F = makeForces(m, rng);
            Vec fsx, fsy, fpx, fpy;
            setForces(m, c, F, fsx, fsy, fpx, fpy);
            Vec x0(5*m.nCells, 0.01);
            UmfpackLU lu; Step s;
            runStep(m, c, 0, x0, lu, s);
            std::uint64_t h = 1469598103934665603ull;
            h = fnv(h, s.x); h = fnv(h, s.F); h = fnv(h, s.bF); h = fnv(h, s.El); h = fnv(h, s.bEl);
            std::printf("DIGEST allSkel%s %016llx\n", elim ? "Elim" : "Ident", (unsigned long long)h);
        }
    }
    if (fails == 0)
    {
        std::printf("S27 BLOCK KERNEL TEST PASSED\n");
        return 0;
    }
    std::printf("S27 BLOCK KERNEL TEST FAILED: %d\n", fails);
    return 1;
}
