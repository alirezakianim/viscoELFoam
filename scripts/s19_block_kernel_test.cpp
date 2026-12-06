// S19 kernel test (research/designs/2026-10-03-S19-block-coupled-step.md
// rev. 4, sections 5 and 12). Compiled against the solver's OWN
// blockCoupledKernel.H and SuiteSparse by scripts/check_s19_block_coupled.py,
// which also mutates a temporary copy of the header and requires each
// mutation to FAIL.
//
// The reference is an INDEPENDENT dense assembly written here with operator
// products (FI, Dv, G), in the block layout [Ux | Uy | Vsx | Vsy | p], solved
// by Gaussian elimination -- the structure of the replay probe
// probes/numerics-analyst-06-g1.py, not the kernel's face loops.
//
//   K1  known solution: x* random, b* = A_ref x*; the kernel's CSR + UMFPACK
//       return x* (rel. 1e-10) with ||A x - b*||/||b*|| <= 1e-12
//   K2  the kernel's right-hand side equals the reference's (rel. 1e-12)
//   K3  k = 2 back-substitutions equal the reference chain x2 (rel. 1e-9),
//       the final cell sums of F_f vanish (<= 1e-12 of the flux scale), and
//       the lagged chain x1 differs from x2 by more than 1e-6
//   K4  (restated by S30, design 2026-11-16-S30-kept-analysis.md rev. 2,
//       section 6 check 3) under eliminate: rule 1 (the first step) builds
//       S = dilate(isSkel, blockPatternBand) and analyses; a mask change
//       inside S keeps the analysis (solution correct); a skeleton cell
//       outside S (rule 2) and the step after a write time (rule 3) rebuild
//       S and analyse; and the LU itself redoes its analysis on a pattern
//       change (count +1, solution correct)
//   K5  R3: rigid translation and rigid rotation on a theta ramp give zero
//       force (<= 1e-12 relative), on a skewed mesh
//   K6  R3: -sum Vs.R3(Vs) >= 0 on 100 random fields over a random
//       theta(1 - d) map
//   K7  R3: eta_n spot values 2.22e-3, 2.22e-2, 0.222 (G 4, 40, 400)
//   K8  R3: every boundary weight is 0 after r3ZeroBoundaryWeights, and the
//       step runs with R3 on
//   K10 R3: the diagonal added to A_s for the face inverse (CE F16) equals
//       the probed dense reference (rel. 1e-12)
//   K9  R3: the assembled block applies exactly -R3 force to the skeleton
//       rows; on a uniform orthogonal grid v = (x y, 0) gives the exact
//       div(nu (grad v + grad v^T)) = nu (0, 1) in interior cells
//   K11 R3 (fix round 12): the applied face coefficient r3FaceCoefficient
//       equals tau_v/rho times the elastic face coefficient series(w)_f
//       interp(gD G)_f built here from cell values (rel. 1e-12, Dg > 0
//       included), and on uniform cells it is theta(1 - d) eta_n gD
//       (G 4, 40, 400; Dg 0 and 0.5)
//   K12 S19a (research/designs/2026-10-04-S19a-umfpack-row-equilibration.md
//       section 3): on a small production-scale block with lumen identity
//       rows, UMFPACK's row scale factors applied to A's own CSR rows leave
//       row abs-sums within a factor 10; NOFF_DIAG == 0; linRes and
//       linResScaled <= 1e-12
//   K13 S19a: the 448 x 70 production-scale block, and its R3 variant,
//       factor and solve OK with NOFF_DIAG == 0, numericPeakGB <= 1 GB and
//       within x3 of the peak RSS, factor + solve <= 10 s, both residuals
//       <= 1e-12; G6 fails (> 1e-10, both norms) on a 1e-6 error in any one
//       class and passes on the exact solve. Run only when all else passed.
//
// S22 (research/designs/2026-10-07-S22-pardiso-block-solver.md rev. 2,
// APPROVED by Alireza 2026-10-07): K1-K15 run the templated solveStep on
// UmfpackLU, whose stats() holds P2's Info reads; K12 also requires the
// PARDISO-only figures to stay -1 on the UMFPACK step. MKL has no macOS
// build, so what runs here without it is K16:
//   K16 PardisoLU::load on a library that does not exist is refused, naming
//       the path and "set blockLinearSolver umfpack or install
//       mkl==2026.1.0", and leaves no analysis to release; resolveThreads
//       takes blockSolverThreads > 0 as given, refuses a negative count and
//       a malformed MKL_NUM_THREADS, reads a valid one, and otherwise
//       takes the physical cores, the distinct (package, core) pairs of
//       the online cpus of a sysfs tree written here (rev. 2.1), and
//       hardware_concurrency() only where that tree is unreadable or
//       absent; mklVersionPinned accepts "Version 2026.1-"
//       and refuses 2026.10, 2025.3 and an empty string.
//
// S19b (research/designs/2026-10-04-S19b-lumen-elimination.md rev. 2,
// APPROVED by Alireza 2026-10-04, section 3). K1-K13 run identityRows (the
// Coeffs default, eliminateLumen false); K12 and K13 are PINNED to it (F6)
// and say so. G6's perturbation test is kept for identityRows and rewritten
// for eliminate, which has no lumen-Vs class (K13-G6e).
//   K14 under identityRows the Layout is the identity map, and the CSR
//       arrays, right-hand side and solution are BYTE-IDENTICAL to S19a's
//       own kernel (s19a_block_kernel_reference.H) on K12's and K13's
//       systems (K13's R3 variant included). S27 C (design 2026-10-20-S27-
//       ghost-network.md section 3 C, R3): S19a's kernel is fed cE = 0 on
//       every face with an isSkel = 0 side, which is C exactly (cE
//       multiplies only El in that kernel); the dense reference masks El
//       the same way.
//   K15 a full-size K13-type system (and its R3 variant) in which every
//       remapped class is asserted NONZERO first (lumen drag, upVs/loVs
//       across skeleton-lumen faces, R3 interface terms, p-row lumen-Vs
//       references, an open boundary face on a lumen cell); eliminate then
//       equals identityRows to max|d|/max|x| <= 1e-12 for U, p, skeleton Vs
//       and lumen Vs (= U), and the eliminated matrix factors in BOTH
//       orientations with NOFF_DIAG 0. Run only when all else passed.
//
// S30 (research/designs/2026-11-16-S30-kept-analysis.md rev. 2, section 6;
// docket research/investigations/20261116-1630-S30-kept-analysis/). Every
// solveStep takes the R3 stencil and the Pattern; K14's reference carries
// S30's two identityRows-visible changes; K15's n is 5N - 2 (lumen - band).
//   K17 (check 1) on a moving front with R3 on: the solution with S equals
//       the solution with S = isSkel (1e-10 per variable) and Vs == U
//       exactly in every cell that is not isSkel; (S31 D1) a band cell's Vs
//       row carries the diagonal the same cell carries when flagged isSkel,
//       dVs + (K + Kres) V, and -that on its U column
//   K18 (check 2) A.p and A.i identical across a mask change inside S and a
//       change of the nu3w zero set
//   K19 (check 4) a test LU (PlantLU) plants, on a kept analysis, a phase-22
//       error, a perturbed pivot, the singular warning, linRes 1e-10 and
//       linResScaled 1e-11: each is redone once with a fresh analysis, the
//       cause named, tSymbolic/tNumeric/tSolve summed; the same failure
//       after the fresh analysis, or on a fresh analysis, passes through.
//       S31 D3: an error returned by backSolve (stage 3) on a kept analysis
//       is redone too. S31 D2: the two lines, 1e-11 on linRes and 1e-13 on
//       linResScaled, pinned from both sides: no redo at today's production
//       maxima (3.3e-13, 3.5e-15) or at 0.9 of either line, a redo at 1.1
////   K20 (check 5; S47 section 2.2) irFirst = 0 and irFinal = 0 on every
//       step (two kept steps in a row): the unrefined final solve is
//       accepted; refining every solve moves the final solution by at most
//       1e-12 per variable. A final solve spoiled above the stale-redo lines
//       is repeated once, refined (irFinal > 0), and gives today's x, F and
//       rNorm (the last back-substitution refined) bit for bit
//   K21 (check 6) the cached stencil gives x and F bit for bit
//   K23 (S47 section 2.4) the matrix switch's hook changes no output bit; it
//       runs once, with the final right-hand side (its residual is s.rNorm
//       bit for bit; the assembled b0 is not that right-hand side)
//
// S37 (research/designs/2026-11-21-S37-continuous-skeleton-lumen-transition.md
// rev. 2, section 7), on the front30 fixture with R3 on; the reference is the
// shipped kernel, scripts/s37_block_kernel_reference.H (namespace
// blockCoupledS36):
//   K22a s = 1 on every cell: CSR p, i, x, b, then x, F, Fv, El after the step,
//       memcmp-identical to the shipped kernel; plant: s = 1 - 2^-52 in one
//       cell must make the comparison fail
//   K22b s = 0 on 18 isSkel cells (12 next to the band, 6 on the inlet): CSR and b memcmp-equal to
//       the shipped kernel with those cells flagged band in the same S; Vs == U
//       bitwise there, El_f == +0 bitwise on faces with an s = 0 side, x and F
//       memcmp-equal to the shipped band solution
//   K22c continuity: max|Vs - U| over those cells at s = 2^-39 over s = 2^-40
//       in [1.999, 2.001]; |x(2^-40) - x(0)|inf <= 1e-9 |x(0)|inf
//   K22d lambda_min(Sym Z_R) > 0 (Z_R: the slip W = Vs - U response over the
//       ramp rows to loads on them, from the s = 1 matrix, dense); the
//       kernel's rows equal s A(1) + (1 - s) A(0); 200 random s plus {2^-40,
//       1e-3, 0.1, 0.5, 0.9, 1 - 2^-40}: status OK, linRes <= 1e-12, x equal
//       to the dense solve to 1e-10, the final cell sums of F vanish (1e-12
//       of the flux scale), min dense pivot >= 1e-12 of its s = 1
//       value, det sign unchanged
//   K22e plant: one ramp row negated before blending (dense model): K22d's
//       lines flag it (lambda_min < 0 and a det sign change)
#include "blockCoupledKernel.H"
#include "s19a_block_kernel_reference.H"
#include "s37_block_kernel_reference.H"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <sys/stat.h>
#include <unistd.h>

#include <sys/resource.h>

using namespace blockCoupled;

static int failures = 0;
static void check(const bool ok, const char* tag, const char* what, const double v)
{
    std::printf("%s %s %s (%.3e)\n", ok ? "PASS" : "FAIL", tag, what, v);
    if (!ok) ++failures;
}

// ---------------------------------------------------------------------------
// A skewed, stretched nx x ny mesh: vertices (x_i + s y_j, y_j), y_j graded.
// Left patch open (inlet), right open (outlet), bottom/top walls.
// ---------------------------------------------------------------------------
struct Geo
{
    Mesh m;
    int nx, ny;
    std::vector<int> bPatch;  // 0 inlet 1 outlet 2 wall
};

static Geo makeMesh(const int nx, const int ny, const double s, const double grade)
{
    Geo g;
    g.nx = nx; g.ny = ny;
    Mesh& m = g.m;
    const double Lx = 1.0, Ly = 0.6;
    std::vector<double> xs(nx + 1), ys(ny + 1);
    for (int i = 0; i <= nx; ++i) xs[i] = Lx*i/nx;
    for (int j = 0; j <= ny; ++j) ys[j] = Ly*std::pow(double(j)/ny, grade);
    auto vx = [&](int i, int j) { return xs[i] + s*ys[j]; };
    auto vy = [&](int, int j) { return ys[j]; };
    const int N = nx*ny;
    m.nCells = N;
    m.V.resize(N); m.Cx.resize(N); m.Cy.resize(N);
    auto cid = [&](int i, int j) { return j*nx + i; };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const int c = cid(i, j);
            const double dx = xs[i + 1] - xs[i], dy = ys[j + 1] - ys[j];
            m.V[c] = dx*dy;
            m.Cx[c] = 0.25*(vx(i, j) + vx(i + 1, j) + vx(i, j + 1) + vx(i + 1, j + 1));
            m.Cy[c] = 0.5*(ys[j] + ys[j + 1]);
        }
    auto addFace = [&](int o, int n, double ax, double ay, double bx, double by)
    {
        // face from vertex a to b; S = (by - ay, -(bx - ax)) points to the
        // right of a->b; orient it from o to n.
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
        addB(cid(0, j), -dy, s*dy, 0);            // inlet, outward -x
        addB(cid(nx - 1, j), dy, -s*dy, 1);       // outlet, outward +x
    }
    for (int i = 0; i < nx; ++i)
    {
        const double dx = xs[i + 1] - xs[i];
        addB(cid(i, 0), 0.0, -dx, 2);
        addB(cid(i, ny - 1), 0.0, dx, 2);
    }
    return g;
}

static Coeffs makeCoeffs(const Geo& g, std::mt19937& rng, const double lumenShare)
{
    const Mesh& m = g.m;
    std::uniform_real_distribution<double> U01(0.0, 1.0), Upm(-1.0, 1.0);
    const int N = m.nCells; const std::size_t nF = m.own.size(), nB = m.bCell.size();
    Coeffs c;
    for (int k = 0; k < 2; ++k)
    {
        c.dU[k].resize(N); c.sU[k].resize(N); c.dVs[k].resize(N); c.sVs[k].resize(N);
    }
    c.upU.resize(nF); c.loU.resize(nF); c.upVs.resize(nF); c.loVs.resize(nF);
    std::vector<double> offU(N, 0.0), offV(N, 0.0);
    for (std::size_t f = 0; f < nF; ++f)
    {
        c.upU[f] = -0.5*(1 + U01(rng)); c.loU[f] = -0.5*(1 + U01(rng));
        c.upVs[f] = -0.3*(1 + U01(rng)); c.loVs[f] = -0.3*(1 + U01(rng));
        offU[m.own[f]] += std::fabs(c.upU[f]); offU[m.nei[f]] += std::fabs(c.loU[f]);
        offV[m.own[f]] += std::fabs(c.upVs[f]); offV[m.nei[f]] += std::fabs(c.loVs[f]);
    }
    c.K.resize(N); c.Kres.resize(N); c.phiF.resize(N); c.phiS.resize(N);
    c.FelX.resize(N); c.FelY.resize(N); c.isSkel.resize(N);
    for (int P = 0; P < N; ++P)
    {
        for (int k = 0; k < 2; ++k)
        {
            c.dU[k][P] = offU[P] + m.V[P]*(5 + U01(rng));
            c.dVs[k][P] = offV[P] + m.V[P]*(3 + U01(rng));
            c.sU[k][P] = m.V[P]*Upm(rng);
            c.sVs[k][P] = m.V[P]*Upm(rng);
        }
        c.K[P] = U01(rng) < 0.2 ? 0.0 : 40*U01(rng);
        c.Kres[P] = 3*U01(rng);
        c.phiS[P] = 0.45*U01(rng);
        c.phiF[P] = 1 - c.phiS[P];
        c.FelX[P] = Upm(rng); c.FelY[P] = Upm(rng);
        c.isSkel[P] = U01(rng) < lumenShare ? 0 : 1;
    }
    c.phiFf.resize(nF); c.phiSf.resize(nF); c.rAf.resize(nF); c.cEf.resize(nF); c.fSigE.resize(nF);
    for (std::size_t f = 0; f < nF; ++f)
    {
        const int o = m.own[f], n = m.nei[f];
        c.phiFf[f] = m.w[f]*c.phiF[o] + (1 - m.w[f])*c.phiF[n];
        c.phiSf[f] = 1 - c.phiFf[f];
        c.rAf[f] = 0.05*(1 + U01(rng));
        c.cEf[f] = 0.02*Upm(rng);
        c.fSigE[f] = m.magS[f]*Upm(rng);
    }
    c.bPhiF.resize(nB); c.bPhiS.resize(nB); c.bRAf.resize(nB); c.bCE.resize(nB);
    c.bFSigE.resize(nB); c.bWallFlux.assign(nB, 0.0);
    c.pvIC.resize(nB); c.pvBC.resize(nB); c.pgIC.resize(nB); c.pgBC.resize(nB);
    for (std::size_t b = 0; b < nB; ++b)
    {
        const int P = m.bCell[b];
        c.bPhiF[b] = c.phiF[P]; c.bPhiS[b] = c.phiS[P];
        c.bRAf[b] = 0.05*(1 + U01(rng)); c.bCE[b] = 0.02*Upm(rng);
        c.bFSigE[b] = m.bMagS[b]*Upm(rng);
        if (g.bPatch[b] == 2)
        {
            c.pvIC[b] = 1; c.pvBC[b] = 0; c.pgIC[b] = 0; c.pgBC[b] = 0;
            c.bWallFlux[b] = 0.0;
        }
        else
        {
            const double pb = g.bPatch[b] == 0 ? 0.0737066 : 0.0;
            // boundary deltaCoeffs: 1/(n.(Cf - C_P)), here from the cell size
            const double dcb = 2.0*m.bMagS[b]/m.V[P];
            c.pvIC[b] = 0; c.pvBC[b] = pb; c.pgIC[b] = -dcb; c.pgBC[b] = dcb*pb;
        }
    }
    c.r3 = false;
    c.nu3w.assign(nF, 0.0);
    c.bNu3w.assign(nB, 0.0);
    return c;
}

// ---------------------------------------------------------------------------
// S19a (research/designs/2026-10-04-S19a-umfpack-row-equilibration.md
// section 3): a PRODUCTION-SCALE block. The skewed unit mesh is scaled to
// cell sizes of microns (Ls) with a wedge depth dz, so V ~ 1e-19 m^3, and
// the momentum rows are volume-integrated fvMatrix rows (kinematic: ddt
// V/dt, viscous nu |S| ndc, drag K V up to 1e8 V) beside the lumen
// identity rows Vs - U = 0 (+-1): the unit spread batch 65 died of.
// ---------------------------------------------------------------------------
static void scaleGeo(Geo& g, const double Ls, const double dz)
{
    Mesh& m = g.m;
    for (auto& v : m.V) v *= Ls*Ls*dz;
    for (auto& v : m.Cx) v *= Ls;
    for (auto& v : m.Cy) v *= Ls;
    for (auto& v : m.Sx) v *= Ls*dz;
    for (auto& v : m.Sy) v *= Ls*dz;
    for (auto& v : m.magS) v *= Ls*dz;
    for (auto& v : m.ndc) v /= Ls;
    for (auto& v : m.bSx) v *= Ls*dz;
    for (auto& v : m.bSy) v *= Ls*dz;
    for (auto& v : m.bMagS) v *= Ls*dz;
}

static Coeffs makeProdCoeffs(const Geo& g, std::mt19937& rng, const int skelRows)
{
    const Mesh& m = g.m;
    std::uniform_real_distribution<double> U01(0.0, 1.0), Upm(-1.0, 1.0);
    const int N = m.nCells; const std::size_t nF = m.own.size(), nB = m.bCell.size();
    const double nu = 3.3e-6, dt = 4.76e-6;
    Coeffs c;
    c.isSkel.resize(N);
    for (int P = 0; P < N; ++P) c.isSkel[P] = (P/g.nx >= g.ny - skelRows) ? 1 : 0;
    for (int k = 0; k < 2; ++k)
    {
        c.dU[k].resize(N); c.sU[k].resize(N); c.dVs[k].resize(N); c.sVs[k].resize(N);
    }
    c.upU.resize(nF); c.loU.resize(nF); c.upVs.resize(nF); c.loVs.resize(nF);
    std::vector<double> offU(N, 0.0), offV(N, 0.0);
    for (std::size_t f = 0; f < nF; ++f)
    {
        const double vis = nu*m.magS[f]*m.ndc[f];
        c.upU[f] = -vis*(1 + 0.2*U01(rng)); c.loU[f] = -vis*(1 + 0.2*U01(rng));
        c.upVs[f] = -0.5*vis*(1 + 0.2*U01(rng)); c.loVs[f] = -0.5*vis*(1 + 0.2*U01(rng));
        offU[m.own[f]] += std::fabs(c.upU[f]); offU[m.nei[f]] += std::fabs(c.loU[f]);
        offV[m.own[f]] += std::fabs(c.upVs[f]); offV[m.nei[f]] += std::fabs(c.loVs[f]);
    }
    c.K.resize(N); c.Kres.resize(N); c.phiF.resize(N); c.phiS.resize(N);
    c.FelX.resize(N); c.FelY.resize(N);
    for (int P = 0; P < N; ++P)
    {
        for (int k = 0; k < 2; ++k)
        {
            c.dU[k][P] = offU[P] + m.V[P]/dt*(1 + 0.1*U01(rng));
            c.dVs[k][P] = offV[P] + m.V[P]/dt*(1 + 0.1*U01(rng));
            c.sU[k][P] = m.V[P]/dt*0.05*Upm(rng);
            c.sVs[k][P] = m.V[P]/dt*0.01*Upm(rng);
        }
        c.K[P] = U01(rng) < 0.2 ? 0.0 : std::pow(10.0, 2 + 6*U01(rng));
        c.Kres[P] = 1e3*U01(rng);
        c.phiS[P] = c.isSkel[P] ? 0.2 + 0.25*U01(rng) : 0.0;
        c.phiF[P] = 1 - c.phiS[P];
        c.FelX[P] = c.isSkel[P] ? 1e3*Upm(rng) : 0.0;
        c.FelY[P] = c.isSkel[P] ? 1e3*Upm(rng) : 0.0;
    }
    c.phiFf.resize(nF); c.phiSf.resize(nF); c.rAf.resize(nF); c.cEf.resize(nF); c.fSigE.resize(nF);
    for (std::size_t f = 0; f < nF; ++f)
    {
        const int o = m.own[f], n = m.nei[f];
        c.phiFf[f] = m.w[f]*c.phiF[o] + (1 - m.w[f])*c.phiF[n];
        c.phiSf[f] = 1 - c.phiFf[f];
        c.rAf[f] = 1.0/(1.0/dt + 0.5*(c.K[o] + c.K[n]));
        c.cEf[f] = 0.02*c.rAf[f]*Upm(rng);
        c.fSigE[f] = m.magS[f]*Upm(rng);
    }
    c.bPhiF.resize(nB); c.bPhiS.resize(nB); c.bRAf.resize(nB); c.bCE.resize(nB);
    c.bFSigE.resize(nB); c.bWallFlux.assign(nB, 0.0);
    c.pvIC.resize(nB); c.pvBC.resize(nB); c.pgIC.resize(nB); c.pgBC.resize(nB);
    for (std::size_t b = 0; b < nB; ++b)
    {
        const int P = m.bCell[b];
        c.bPhiF[b] = c.phiF[P]; c.bPhiS[b] = c.phiS[P];
        c.bRAf[b] = 1.0/(1.0/dt + c.K[P]); c.bCE[b] = 0.0;
        c.bFSigE[b] = m.bMagS[b]*Upm(rng);
        if (g.bPatch[b] == 2)
        {
            c.pvIC[b] = 1; c.pvBC[b] = 0; c.pgIC[b] = 0; c.pgBC[b] = 0;
        }
        else
        {
            const double pb = g.bPatch[b] == 0 ? 0.0737066 : 0.0;
            const double dcb = 2.0*m.bMagS[b]/m.V[P];
            c.pvIC[b] = 0; c.pvBC[b] = pb; c.pgIC[b] = -dcb; c.pgBC[b] = dcb*pb;
        }
    }
    c.r3 = false;
    c.nu3w.assign(nF, 0.0);
    c.bNu3w.assign(nB, 0.0);
    return c;
}

//- R3 on a production block: tau_v times the elastic face coefficient at
//  G 40 on faces between two skeleton cells (fsb_ctl_r3's rows), 0 elsewhere
//  and on every boundary face.
static Coeffs withR3(const Mesh& m, Coeffs c)
{
    c.r3 = true;
    for (std::size_t f = 0; f < m.own.size(); ++f)
    {
        c.nu3w[f] = (c.isSkel[m.own[f]] && c.isSkel[m.nei[f]])
            ? r3FaceCoefficient(0.45, 40.0, 2.5e-4, 1060.0) : 0.0;
    }
    return c;
}

//- The process's peak resident set (GB): getrusage's ru_maxrss is bytes on
//  macOS and kilobytes on Linux.
static double maxRssGB()
{
    struct rusage u;
    getrusage(RUSAGE_SELF, &u);
#ifdef __APPLE__
    return double(u.ru_maxrss)/1e9;
#else
    return double(u.ru_maxrss)*1024.0/1e9;
#endif
}

//- linResScaled exactly as the solver logs it.
static double linResScaledOf(const Step& s) { return s.bsNorm > 0 ? s.rsNorm/s.bsNorm : s.rsNorm; }
static double linResOf(const Step& s) { return s.bNorm > 0 ? s.rNorm/s.bNorm : s.rNorm; }

//- S30: the R3 stencil of a step with no history (the solver computes it
//  once and keeps it, design section 2.8); empty with R3 off.
static std::vector<LsqRow> stencil(const Mesh& m, const Coeffs& c)
{
    std::vector<LsqRow> L;
    if (c.r3) lsqRows(m, L);
    return L;
}

//- S30 (design section 6 check 4): a test LU over UmfpackLU that plants, on
//  a kept analysis (or on every analysis when `always`), a phase-22 error
//  (-4; mode 6: the same error from backSolve), a perturbed pivot, UMFPACK's singular warning, or a residual r in
//  the final back-substitution; it reports fixed seconds (tSymFix on an
//  analysis, tNumFix every factor) and sleeps sleepS per back-substitution.
//  refineAll: every back-substitution refined (K20's comparison). S47: the
//  residual plants (modes 4, 5) go into every back-substitution, the final
//  unrefined one and its refined repeat; refineAt refines the back-
//  substitution of that index after each factor (today's final solve when
//  it is nNonOrth - 1); spoilAt moves x[0] after the unrefined back-
//  substitution of that index (a final solve above the stale-redo lines).
struct PlantLU
{
    static const int statusOk = UMFPACK_OK;
    // S40.2: the wrapped LU's stale-redo lines (the solver contract).
    static constexpr double staleRedoLinRes = UmfpackLU::staleRedoLinRes;
    static constexpr double staleRedoLinResScaled = UmfpackLU::staleRedoLinResScaled;
    UmfpackLU in;
    int mode = 0;
    bool always = false, kept = false, refineAll = false;
    int perturbed = 0, refineAt = -1, spoilAt = -1, nBs = 0;
    double tSymFix = -1, tNumFix = -1, sleepS = 0;
    std::vector<double> r;
    long symbolicCount() const { return in.symbolicCount(); }
    int factor(const Csr& A, double& ts, double& tn, int& stage, const bool fresh)
    {
        const long c0 = in.symbolicCount();
        const int st = in.factor(A, ts, tn, stage, fresh);
        kept = in.symbolicCount() == c0;
        nBs = 0;
        if (tNumFix >= 0) { ts = kept ? 0.0 : tSymFix; tn = tNumFix; }
        perturbed = 0;
        if (st != statusOk || !(kept || always)) return st;
        if (mode == 1) { stage = 2; return -4; }
        if (mode == 2) { stage = 2; perturbed = 3; return 1; }
        if (mode == 3) { stage = 2; return UMFPACK_WARNING_singular_matrix; }
        return st;
    }
    void stats(Step& s) const { in.stats(s); s.perturbedPivots = perturbed; }
    void solveStats(Step& s) const { in.solveStats(s); }
    int irTaken() const { return in.irTaken(); }
    int backSolve(const Csr& A, const std::vector<double>& b, std::vector<double>& x, const bool refine)
    {
        const int call = nBs++;
        if (sleepS > 0) std::this_thread::sleep_for(std::chrono::duration<double>(sleepS));
        if (mode == 6 && (kept || always)) return -4;   // S31 D3: the error comes from the solve (stage 3), factor() is OK
        if ((mode == 4 || mode == 5) && (kept || always))
        {
            std::vector<double> bb(b);
            for (std::size_t i = 0; i < bb.size(); ++i) bb[i] += r[i];
            return in.backSolve(A, bb, x, refine);
        }
        const int st = in.backSolve(A, b, x, refine || refineAll || call == refineAt);
        if (call == spoilAt && !refine && st == statusOk && !x.empty())
        {
            double mx = 0; for (const double v : x) mx = std::max(mx, std::fabs(v));
            x[0] += 1e-6*(mx > 0 ? mx : 1.0);
        }
        return st;
    }
};

// ---------------------------------------------------------------------------
// The independent dense reference, block layout [Ux|Uy|Vsx|Vsy|p].
// ---------------------------------------------------------------------------
typedef std::vector<double> Vec;
struct Dense { int r, c; Vec a; Dense(int r_, int c_) : r(r_), c(c_), a(std::size_t(r_)*c_, 0.0) {}
    double& operator()(int i, int j) { return a[std::size_t(i)*c + j]; }
    double operator()(int i, int j) const { return a[std::size_t(i)*c + j]; } };

static Dense mul(const Dense& A, const Dense& B)
{
    Dense C(A.r, B.c);
    for (int i = 0; i < A.r; ++i)
        for (int k = 0; k < A.c; ++k)
        {
            const double v = A(i, k);
            if (v == 0) continue;
            for (int j = 0; j < B.c; ++j) C(i, j) += v*B(k, j);
        }
    return C;
}
static Dense diag(const Vec& d) { Dense D(int(d.size()), int(d.size())); for (std::size_t i = 0; i < d.size(); ++i) D(int(i), int(i)) = d[i]; return D; }
static Vec mv(const Dense& A, const Vec& x) { Vec y(A.r, 0.0); for (int i = 0; i < A.r; ++i) { double s = 0; for (int j = 0; j < A.c; ++j) s += A(i, j)*x[j]; y[i] = s; } return y; }

static Vec gaussSolve(Dense A, Vec b)
{
    const int n = A.r;
    for (int k = 0; k < n; ++k)
    {
        int piv = k; double best = std::fabs(A(k, k));
        for (int i = k + 1; i < n; ++i) if (std::fabs(A(i, k)) > best) { best = std::fabs(A(i, k)); piv = i; }
        if (piv != k) { for (int j = 0; j < n; ++j) std::swap(A(k, j), A(piv, j)); std::swap(b[k], b[piv]); }
        for (int i = k + 1; i < n; ++i)
        {
            const double f = A(i, k)/A(k, k);
            if (f == 0) continue;
            for (int j = k; j < n; ++j) A(i, j) -= f*A(k, j);
            b[i] -= f*b[k];
        }
    }
    Vec x(n);
    for (int i = n - 1; i >= 0; --i) { double s = b[i]; for (int j = i + 1; j < n; ++j) s -= A(i, j)*x[j]; x[i] = s/A(i, i); }
    return x;
}

struct Ref
{
    Dense A; Vec b0; Dense Ek; Vec ekc;   // b = b0 - (Ek p + ekc) in p rows
    Ref(int n, int N) : A(n, n), b0(n, 0.0), Ek(N, N) {}
};

static Ref reference(const Mesh& m, const Coeffs& c)
{
    const int N = m.nCells, nF = int(m.own.size()), nB = int(m.bCell.size());
    Ref R(5*N, N);
    Dense FI(nF, N), Dv(N, nF), Ed(nF, N);
    for (int f = 0; f < nF; ++f)
    {
        FI(f, m.own[f]) = m.w[f]; FI(f, m.nei[f]) = 1 - m.w[f];
        Dv(m.own[f], f) = 1; Dv(m.nei[f], f) = -1;
        Ed(f, m.own[f]) = -1; Ed(f, m.nei[f]) = 1;
    }
    Vec iV(N); for (int P = 0; P < N; ++P) iV[P] = 1.0/m.V[P];
    Dense Gk[2] = {Dense(N, N), Dense(N, N)}; Vec gc[2] = {Vec(N, 0.0), Vec(N, 0.0)};
    for (int k = 0; k < 2; ++k)
    {
        Vec Sk(nF); for (int f = 0; f < nF; ++f) Sk[f] = k == 0 ? m.Sx[f] : m.Sy[f];
        Gk[k] = mul(Dv, mul(diag(Sk), FI));
        for (int b = 0; b < nB; ++b)
        {
            const int P = m.bCell[b]; const double bs = k == 0 ? m.bSx[b] : m.bSy[b];
            Gk[k](P, P) += bs*c.pvIC[b]; gc[k][P] += bs*c.pvBC[b];
        }
        Gk[k] = mul(diag(iV), Gk[k]);
        for (int P = 0; P < N; ++P) gc[k][P] *= iV[P];
    }
    auto put = [&](int bi, int bj, const Dense& D) { for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) R.A(bi*N + i, bj*N + j) += D(i, j); };
    Dense OffU(N, N), OffV(N, N);
    for (int f = 0; f < nF; ++f)
    {
        OffU(m.own[f], m.nei[f]) += c.upU[f]; OffU(m.nei[f], m.own[f]) += c.loU[f];
        OffV(m.own[f], m.nei[f]) += c.upVs[f]; OffV(m.nei[f], m.own[f]) += c.loVs[f];
    }
    Vec KV(N), KsV(N), sk(N), lu(N), pFV(N), pSV(N);
    for (int P = 0; P < N; ++P)
    {
        KV[P] = c.K[P]*m.V[P]; KsV[P] = (c.K[P] + c.Kres[P])*m.V[P];
        sk[P] = c.isSkel[P] ? 1 : 0; lu[P] = 1 - sk[P];
        pFV[P] = c.phiF[P]*m.V[P]; pSV[P] = c.phiS[P]*m.V[P];
    }
    for (int k = 0; k < 2; ++k)
    {
        Vec dU(N), dV(N), mKV(N), mKsV(N); for (int P = 0; P < N; ++P) { dU[P] = c.dU[k][P] + KV[P]; dV[P] = c.dVs[k][P] + KsV[P]; mKV[P] = -KV[P]; mKsV[P] = -KsV[P]; }
        put(k, k, diag(dU)); put(k, k, OffU); put(k, 2 + k, diag(mKV)); put(k, 4, mul(diag(pFV), Gk[k]));
        put(2 + k, 2 + k, mul(diag(sk), mul(Dense(diag(dV)), Dense(diag(Vec(N, 1.0)))))); put(2 + k, 2 + k, mul(diag(sk), OffV)); put(2 + k, 2 + k, diag(lu));
        Vec mlu(N); for (int P = 0; P < N; ++P) mlu[P] = -lu[P];
        put(2 + k, k, mul(diag(sk), diag(mKsV))); put(2 + k, k, diag(mlu));
        put(2 + k, 4, mul(diag(sk), mul(diag(pSV), Gk[k])));
        for (int P = 0; P < N; ++P)
        {
            R.b0[k*N + P] = c.sU[k][P] - pFV[P]*gc[k][P];
            R.b0[(2 + k)*N + P] = sk[P]*(c.sVs[k][P] + m.V[P]*(k == 0 ? c.FelX[P] : c.FelY[P]) - pSV[P]*gc[k][P]);
        }
    }
    // p rows: Dv F + boundary.
    for (int k = 0; k < 2; ++k)
    {
        Vec aF(nF), aS(nF); for (int f = 0; f < nF; ++f) { const double Sk = k == 0 ? m.Sx[f] : m.Sy[f]; aF[f] = c.phiFf[f]*Sk; aS[f] = c.phiSf[f]*Sk; }
        put(4, k, mul(Dv, mul(diag(aF), FI))); put(4, 2 + k, mul(Dv, mul(diag(aS), FI)));
    }
    Vec cp(nF), rS[2] = {Vec(nF), Vec(nF)};
    for (int f = 0; f < nF; ++f) { cp[f] = -c.rAf[f]*m.magS[f]*m.ndc[f]; rS[0][f] = c.rAf[f]*m.Sx[f]; rS[1][f] = c.rAf[f]*m.Sy[f]; }
    put(4, 4, mul(Dv, mul(diag(cp), Ed)));
    for (int k = 0; k < 2; ++k) put(4, 4, mul(Dv, mul(diag(rS[k]), mul(FI, Gk[k]))));
    Vec cF(nF, 0.0);
    for (int f = 0; f < nF; ++f)
    {
        const int o = m.own[f], n = m.nei[f]; const double w = m.w[f];
        // S27 C (research/designs/2026-10-20-S27-ghost-network.md rev. 2 +
        // 2.1, section 3 C and R3): the elastic face correction El (its sigma
        // AND Pi parts, both in fSigE) is 0 on a face with an isSkel = 0 side.
        const bool refElOn = c.isSkel[o] && c.isSkel[n];
        cF[f] = c.rAf[f]*(m.Sx[f]*(w*gc[0][o] + (1 - w)*gc[0][n]) + m.Sy[f]*(w*gc[1][o] + (1 - w)*gc[1][n]))
              + (refElOn ? c.cEf[f]*(c.fSigE[f] - m.Sx[f]*(w*c.FelX[o] + (1 - w)*c.FelX[n]) - m.Sy[f]*(w*c.FelY[o] + (1 - w)*c.FelY[n])) : 0.0);
    }
    Vec pc = mv(Dv, cF);
    for (int b = 0; b < nB; ++b)
    {
        const int P = m.bCell[b];
        if (!m.bOpen[b]) { pc[P] += c.bWallFlux[b]; continue; }
        R.A(4*N + P, 0*N + P) += c.bPhiF[b]*m.bSx[b]; R.A(4*N + P, 1*N + P) += c.bPhiF[b]*m.bSy[b];
        R.A(4*N + P, 2*N + P) += c.bPhiS[b]*m.bSx[b]; R.A(4*N + P, 3*N + P) += c.bPhiS[b]*m.bSy[b];
        R.A(4*N + P, 4*N + P) += -c.bRAf[b]*m.bMagS[b]*c.pgIC[b];
        for (int j = 0; j < N; ++j) R.A(4*N + P, 4*N + j) += c.bRAf[b]*(m.bSx[b]*Gk[0](P, j) + m.bSy[b]*Gk[1](P, j));
        // S27 C: a boundary face takes its cell's isSkel.
        const bool refBElOn = c.isSkel[P] != 0;
        pc[P] += -c.bRAf[b]*m.bMagS[b]*c.pgBC[b] + c.bRAf[b]*(m.bSx[b]*gc[0][P] + m.bSy[b]*gc[1][P])
               + (refBElOn ? c.bCE[b]*(c.bFSigE[b] - m.bSx[b]*c.FelX[P] - m.bSy[b]*c.FelY[P]) : 0.0);
    }
    for (int P = 0; P < N; ++P) R.b0[4*N + P] = -pc[P];
    // explicit non-orthogonal part: Ek p + ekc, per cell (p rows)
    Vec kk[2] = {Vec(nF), Vec(nF)};
    for (int f = 0; f < nF; ++f) { kk[0][f] = -c.rAf[f]*m.magS[f]*m.kx[f]; kk[1][f] = -c.rAf[f]*m.magS[f]*m.ky[f]; }
    R.Ek = Dense(N, N); R.ekc = Vec(N, 0.0);
    for (int k = 0; k < 2; ++k)
    {
        Dense T = mul(Dv, mul(diag(kk[k]), mul(FI, Gk[k])));
        for (std::size_t q = 0; q < T.a.size(); ++q) R.Ek.a[q] += T.a[q];
        Vec cf(nF); for (int f = 0; f < nF; ++f) cf[f] = kk[k][f]*(m.w[f]*gc[k][m.own[f]] + (1 - m.w[f])*gc[k][m.nei[f]]);
        Vec t = mv(Dv, cf); for (int P = 0; P < N; ++P) R.ekc[P] += t[P];
    }
    return R;
}

static Vec toBlock(const Vec& xi, int N) { Vec y(5*N); for (int P = 0; P < N; ++P) for (int k = 0; k < 5; ++k) y[k*N + P] = xi[idx(P, k)]; return y; }
static Vec toInter(const Vec& yb, int N) { Vec x(5*N); for (int P = 0; P < N; ++P) for (int k = 0; k < 5; ++k) x[idx(P, k)] = yb[k*N + P]; return x; }
static double relmax(const Vec& a, const Vec& b) { double d = 0, s = 0; for (std::size_t i = 0; i < a.size(); ++i) { d = std::max(d, std::fabs(a[i] - b[i])); s = std::max(s, std::fabs(b[i])); } return s > 0 ? d/s : d; }

// ---- S37 K22 helpers ----
template<class T>
static bool bytesEq(const std::vector<T>& a, const std::vector<T>& b)
{
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size()*sizeof(T)) == 0);
}
// The shipped kernel takes its own types: copy the inputs field by field (Coeffs::s has no counterpart).
static blockCoupledS36::Mesh toS36(const Mesh& mm)
{
    blockCoupledS36::Mesh mo;
    mo.nCells = mm.nCells; mo.V = mm.V; mo.Cx = mm.Cx; mo.Cy = mm.Cy; mo.own = mm.own; mo.nei = mm.nei;
    mo.Sx = mm.Sx; mo.Sy = mm.Sy; mo.magS = mm.magS; mo.w = mm.w; mo.ndc = mm.ndc; mo.kx = mm.kx; mo.ky = mm.ky;
    mo.bCell = mm.bCell; mo.bSx = mm.bSx; mo.bSy = mm.bSy; mo.bMagS = mm.bMagS; mo.bOpen = mm.bOpen;
    return mo;
}
static blockCoupledS36::Coeffs toS36(const Coeffs& c)
{
    blockCoupledS36::Coeffs co;
    for (int k = 0; k < 2; ++k) { co.dU[k] = c.dU[k]; co.sU[k] = c.sU[k]; co.dVs[k] = c.dVs[k]; co.sVs[k] = c.sVs[k]; }
    co.upU = c.upU; co.loU = c.loU; co.upVs = c.upVs; co.loVs = c.loVs;
    co.K = c.K; co.Kres = c.Kres; co.phiF = c.phiF; co.phiS = c.phiS;
    co.FelX = c.FelX; co.FelY = c.FelY; co.isSkel = c.isSkel;
    co.phiFf = c.phiFf; co.phiSf = c.phiSf; co.rAf = c.rAf; co.cEf = c.cEf; co.fSigE = c.fSigE;
    co.bPhiF = c.bPhiF; co.bPhiS = c.bPhiS; co.bRAf = c.bRAf; co.bCE = c.bCE; co.bFSigE = c.bFSigE;
    co.bWallFlux = c.bWallFlux; co.pvIC = c.pvIC; co.pvBC = c.pvBC; co.pgIC = c.pgIC; co.pgBC = c.pgBC;
    co.r3 = c.r3; co.nu3w = c.nu3w; co.bNu3w = c.bNu3w; co.eliminateLumen = c.eliminateLumen;
    return co;
}
static Dense denseOf(const Csr& A)
{
    Dense D(A.n, A.n);
    for (int r = 0; r < A.n; ++r) for (int q = A.p[r]; q < A.p[r + 1]; ++q) D(r, A.i[q]) += A.x[q];
    return D;
}
// Partial-pivoting elimination: the smallest |pivot| and the sign of det A.
static void pivotInfo(Dense A, double& minPiv, int& sign)
{
    const int n = A.r; minPiv = 1e300; sign = 1;
    for (int k = 0; k < n; ++k)
    {
        int piv = k; double best = std::fabs(A(k, k));
        for (int i = k + 1; i < n; ++i) if (std::fabs(A(i, k)) > best) { best = std::fabs(A(i, k)); piv = i; }
        if (piv != k) { for (int j = 0; j < n; ++j) std::swap(A(k, j), A(piv, j)); sign = -sign; }
        minPiv = std::min(minPiv, std::fabs(A(k, k)));
        if (A(k, k) == 0) { sign = 0; return; }
        if (A(k, k) < 0) sign = -sign;
        for (int i = k + 1; i < n; ++i)
        {
            const double f = A(i, k)/A(k, k);
            if (f == 0) continue;
            for (int j = k; j < n; ++j) A(i, j) -= f*A(k, j);
        }
    }
}
// Cyclic Jacobi: the smallest eigenvalue of a symmetric matrix.
static double symMinEig(Dense A)
{
    const int n = A.r;
    for (int sweep = 0; sweep < 100; ++sweep)
    {
        double off = 0, diag = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) (i == j ? diag : off) += A(i, j)*A(i, j);
        if (off <= 1e-30*diag) break;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q)
        {
            if (A(p, q) == 0) continue;
            const double th = 0.5*(A(q, q) - A(p, p))/A(p, q);
            const double t = (th >= 0 ? 1.0 : -1.0)/(std::fabs(th) + std::sqrt(th*th + 1.0));
            const double cs = 1.0/std::sqrt(t*t + 1.0), sn = t*cs;
            for (int k = 0; k < n; ++k) { const double a = A(k, p), b = A(k, q); A(k, p) = cs*a - sn*b; A(k, q) = sn*a + cs*b; }
            for (int k = 0; k < n; ++k) { const double a = A(p, k), b = A(q, k); A(p, k) = cs*a - sn*b; A(q, k) = sn*a + cs*b; }
        }
    }
    double lo = 1e300; for (int i = 0; i < n; ++i) lo = std::min(lo, A(i, i));
    return lo;
}

static Vec refStep(const Ref& R, const Vec& xb0, int N, int k)
{
    Vec p(xb0.begin() + 4*N, xb0.end()), x;
    const int ns = k > 0 ? k : 1;
    for (int it = 0; it < ns; ++it)
    {
        Vec b = R.b0;
        if (k > 0) { Vec e = mv(R.Ek, p); for (int P = 0; P < N; ++P) b[4*N + P] -= e[P] + R.ekc[P]; }
        x = gaussSolve(R.A, b);
        p.assign(x.begin() + 4*N, x.end());
    }
    return x;
}

int main()
{
    setvbuf(stdout, 0, _IONBF, 0);
    std::mt19937 rng(19);
    std::uniform_real_distribution<double> Upm(-1.0, 1.0), U01(0.0, 1.0);

    // ---------------- K1-K3 on the skewed mesh ----------------
    Geo g = makeMesh(8, 6, 0.3, 1.3);
    const Mesh& m = g.m; const int N = m.nCells;
    Coeffs c = makeCoeffs(g, rng, 0.3);
    Ref R = reference(m, c);
    std::vector<GradRow> G = gaussGradRows(m, c); std::vector<LsqRow> L;
    Csr A; Vec b0; Layout lay;
    assemble(m, c, G, L, A, b0, lay, c.isSkel);
    {
        Vec xs(5*N); for (auto& v : xs) v = Upm(rng);
        Vec bs = mv(R.A, xs);
        UmfpackLU lu; double ts, tn; int stage;
        const int st = lu.factor(A, ts, tn, stage, true);
        Vec bi = toInter(bs, N), x;
        const int st2 = lu.backSolve(A, bi, x, true);
        double rn, bn; residualNorms(A, x, bi, rn, bn);
        check(st == UMFPACK_OK && st2 == UMFPACK_OK, "K1", "UMFPACK status OK", double(st));
        check(relmax(toBlock(x, N), xs) <= 1e-10, "K1", "known solution recovered", relmax(toBlock(x, N), xs));
        check(rn/bn <= 1e-12, "K1", "||Ax-b||/||b|| <= 1e-12", rn/bn);
    }
    check(relmax(toBlock(b0, N), R.b0) <= 1e-12, "K2", "right-hand side equals the reference", relmax(toBlock(b0, N), R.b0));
    {
        Vec x0(5*N); for (auto& v : x0) v = 0.05*Upm(rng);
        UmfpackLU lu; Step s; Pattern pat;
        solveStep(m, c, 2, x0, lu, s, stencil(m, c), pat);
        const Vec x2 = refStep(R, toBlock(x0, N), N, 2), x1 = refStep(R, toBlock(x0, N), N, 1);
        double fs = 0, cs = 0; for (std::size_t f = 0; f < s.F.size(); ++f) fs = std::max(fs, std::fabs(s.F[f]));
        for (double v : s.cellSum) cs = std::max(cs, std::fabs(v));
        check(s.status == UMFPACK_OK, "K3", "step status OK", double(s.status));
        check(relmax(toBlock(s.x, N), x2) <= 1e-9, "K3", "k=2 back-substitutions equal the reference chain", relmax(toBlock(s.x, N), x2));
        check(cs <= 1e-12*fs, "K3", "final cell sums of F_f vanish", fs > 0 ? cs/fs : cs);
        check(s.rNorm <= 1e-12*s.bNorm, "K3", "linRes of the final system", s.bNorm > 0 ? s.rNorm/s.bNorm : s.rNorm);
        check(relmax(x1, x2) > 1e-6, "K3", "the lagged chain (k=1) differs from k=2", relmax(x1, x2));
    }

    // ---------------- K4 (S30 section 2.4; design section 6 check 3, K4 restated) ----------------
    // A front: isSkel = the first fr columns of a 12 x 6 mesh, eliminate. S =
    // dilate(isSkel, blockPatternBand) is the first fr + 2 columns. The
    // analysis is kept across a mask change inside S and redone on rule 1 (no
    // S yet), rule 2 (a skeleton cell outside S) and rule 3 (after a write).
    {
        Geo g4 = makeMesh(12, 6, 0.3, 1.3); const Mesh& m4 = g4.m; const int N4 = m4.nCells;
        std::mt19937 r4(30);
        Coeffs c4 = makeCoeffs(g4, r4, 0.0); c4.eliminateLumen = true;
        auto front = [&](Coeffs& cc, int fr) { for (int P = 0; P < N4; ++P) cc.isSkel[P] = (P % 12) < fr ? 1 : 0; };
        front(c4, 4);
        const std::vector<LsqRow> L4;
        UmfpackLU lu; Pattern pat; Step s; Vec x0(5*N4, 0.0);
        auto ref0 = [&](const Coeffs& cc) { return refStep(reference(m4, cc), toBlock(x0, N4), N4, 0); };
        auto err = [&](const Coeffs& cc) { return s.status == UMFPACK_OK ? relmax(toBlock(s.x, N4), ref0(cc)) : 1.0; };
        solveStep(m4, c4, 0, x0, lu, s, L4, pat);
        const long n1 = lu.symbolicCount();
        check(s.status == UMFPACK_OK && n1 == 1 && pat.rebuilds == 1 && s.analysed, "K4", "rule 1: the first step builds S and analyses", double(n1));
        check(std::strcmp(s.patternRebuildCause, "noPattern") == 0, "K4", "S33: patternRebuildCause names the rule that rebuilt S (none on a kept step)", 0.0);
        std::printf("K4 S: patternCells %d patternBand %d patternEliminated %d lumenEliminated %d n %d\n",
                    s.patternCells, s.patternBand, s.patternEliminated, s.nEliminated, s.n);
        check(s.patternCells == 36 && s.patternBand == 12 && s.patternEliminated == 36 && s.nEliminated == 48 && s.n == 5*N4 - 2*36,
              "K4", "S = isSkel dilated by blockPatternBand: |S| 36, band 12, N - |S| 36, lumenEliminated 48", double(s.patternCells));
        Coeffs c5 = c4; front(c5, 5); for (int P = 0; P < N4; ++P) c5.K[P] *= 1.7;
        solveStep(m4, c5, 0, x0, lu, s, L4, pat);
        check(lu.symbolicCount() == n1 && pat.rebuilds == 1 && !s.analysed && pat.staleRedos == 0, "K4",
              "symbolic kept on a mask change inside S (values changed too)", double(lu.symbolicCount() - n1));
        check(std::strcmp(s.patternRebuildCause, "none") == 0, "K4", "S33: patternRebuildCause names the rule that rebuilt S (none on a kept step)", 0.0);
        check(err(c5) <= 1e-9, "K4", "solution correct on the kept symbolic", err(c5));
        Coeffs c7 = c5; front(c7, 7);
        solveStep(m4, c7, 0, x0, lu, s, L4, pat);
        check(lu.symbolicCount() == n1 + 1 && pat.rebuilds == 2 && s.analysed && s.patternCells == 54, "K4",
              "rule 2: a skeleton cell outside S rebuilds S and analyses", double(lu.symbolicCount() - n1));
        check(std::strcmp(s.patternRebuildCause, "outside") == 0, "K4", "S33: patternRebuildCause names the rule that rebuilt S (none on a kept step)", 0.0);
        check(err(c7) <= 1e-9, "K4", "solution correct after the rebuild", err(c7));
        pat.afterWrite = true;
        solveStep(m4, c7, 0, x0, lu, s, L4, pat);
        check(lu.symbolicCount() == n1 + 2 && pat.rebuilds == 3 && s.analysed && !pat.afterWrite, "K4",
              "rule 3: the step after a write time rebuilds S and analyses (the flag is consumed)", double(lu.symbolicCount() - n1));
        check(std::strcmp(s.patternRebuildCause, "afterWrite") == 0, "K4", "S33: patternRebuildCause names the rule that rebuilt S (none on a kept step)", 0.0);
        Coeffs c6 = c7; front(c6, 6);
        solveStep(m4, c6, 0, x0, lu, s, L4, pat);
        check(lu.symbolicCount() == n1 + 2 && pat.rebuilds == 3 && !s.analysed, "K4",
              "no rule: the next step and a mask shrinking inside S keep the analysis", double(lu.symbolicCount() - n1));
        check(std::strcmp(s.patternRebuildCause, "none") == 0, "K4", "S33: patternRebuildCause names the rule that rebuilt S (none on a kept step)", 0.0);
        check(err(c6) <= 1e-9, "K4", "solution correct on the kept symbolic after the shrink", err(c6));
        // The LU keys its analysis to the CSR pattern (S19) with no forced
        // rebuild: two patterns in a row.
        UmfpackLU lu2; double ts, tn; int stg;
        Csr A1, A2; Vec b1, b2; Layout l1, l2;
        assemble(m4, c4, gaussGradRows(m4, c4), L4, A1, b1, l1, c4.isSkel);
        assemble(m4, c7, gaussGradRows(m4, c7), L4, A2, b2, l2, c7.isSkel);
        lu2.factor(A1, ts, tn, stg, false);
        const long k1 = lu2.symbolicCount();
        const int st2 = lu2.factor(A2, ts, tn, stg, false);
        Vec x2; const int sb = st2 == UMFPACK_OK ? lu2.backSolve(A2, b2, x2, true) : st2;
        double rn = 1, bn = 1; if (sb == UMFPACK_OK) residualNorms(A2, x2, b2, rn, bn);
        check(st2 == UMFPACK_OK && lu2.symbolicCount() == k1 + 1, "K4", "symbolic redone on a pattern change", double(lu2.symbolicCount() - k1));
        check(sb == UMFPACK_OK && rn <= 1e-12*bn, "K4", "solution correct after the pattern change", bn > 0 ? rn/bn : rn);
    }

    // ---------------- K5-K9: R3 ----------------
    std::vector<LsqRow> Lq;
    check(lsqRows(m, Lq), "K5", "least-squares rows built", 0.0);
    const double nu3 = 2.2222e-3/1025.0;
    auto seriesW = [&](const Vec& wc, Vec& wf) { wf.assign(m.own.size(), 0.0); for (std::size_t f = 0; f < m.own.size(); ++f) { const double a = wc[m.own[f]], b = wc[m.nei[f]]; wf[f] = (a > 0 && b > 0) ? 2*a*b/(a + b) : 0.0; } };
    Coeffs cr = c; cr.r3 = true;
    {
        Vec wc(N); for (int P = 0; P < N; ++P) wc[P] = 0.2 + 0.6*m.Cx[P];
        Vec wf; seriesW(wc, wf); for (std::size_t f = 0; f < wf.size(); ++f) cr.nu3w[f] = nu3*wf[f];
        double scale = 0; for (std::size_t f = 0; f < wf.size(); ++f) scale = std::max(scale, cr.nu3w[f]*m.magS[f]);
        Vec vx(N), vy(N), fx, fy; double mx = 0;
        for (int P = 0; P < N; ++P) { vx[P] = 1.3; vy[P] = -0.4; }
        r3Force(m, cr, Lq, vx, vy, fx, fy); mx = 0; for (int P = 0; P < N; ++P) mx = std::max(mx, std::hypot(fx[P], fy[P]));
        check(mx <= 1e-12*scale*1.3, "K5", "rigid translation gives zero R3 force", mx/(scale*1.3));
        const double om = 2.7;
        for (int P = 0; P < N; ++P) { vx[P] = -om*(m.Cy[P] - 0.3); vy[P] = om*(m.Cx[P] - 0.5); }
        r3Force(m, cr, Lq, vx, vy, fx, fy); mx = 0; for (int P = 0; P < N; ++P) mx = std::max(mx, std::hypot(fx[P], fy[P]));
        check(mx <= 1e-12*scale*om, "K5", "rigid rotation gives zero R3 force", mx/(scale*om));
    }
    {
        int bad = 0; double worst = -1e300;
        for (int t = 0; t < 100; ++t)
        {
            Vec wc(N); for (int P = 0; P < N; ++P) wc[P] = U01(rng) < 0.15 ? 0.0 : U01(rng);
            Vec wf; seriesW(wc, wf); Coeffs cd = cr; for (std::size_t f = 0; f < wf.size(); ++f) cd.nu3w[f] = nu3*wf[f];
            Vec vx(N), vy(N), fx, fy; for (int P = 0; P < N; ++P) { vx[P] = Upm(rng); vy[P] = Upm(rng); }
            r3Force(m, cd, Lq, vx, vy, fx, fy);
            double pw = 0, sc = 0; for (int P = 0; P < N; ++P) { pw += vx[P]*fx[P] + vy[P]*fy[P]; sc += std::fabs(vx[P]*fx[P]) + std::fabs(vy[P]*fy[P]); }
            if (pw > 1e-14*sc) ++bad;
            worst = std::max(worst, sc > 0 ? pw/sc : 0.0);
        }
        check(bad == 0, "K6", "-sum Vs.R3(Vs) >= 0 on 100 random fields (worst power/scale)", worst);
    }
    {
        const double e4 = etaN(4, 2.5e-4, 0.45), e40 = etaN(40, 2.5e-4, 0.45), e400 = etaN(400, 2.5e-4, 0.45);
        // the design quotes three significant figures: half a unit in the last place
        check(std::fabs(e4 - 2.22e-3) <= 0.5e-5 && std::fabs(e40 - 2.22e-2) <= 0.5e-4 && std::fabs(e400 - 0.222) <= 0.5e-3,
              "K7", "eta_n spot values 2.22e-3 / 2.22e-2 / 0.222", e4);
    }
    {
        Vec bw(m.bCell.size(), 0.7); r3ZeroBoundaryWeights(bw);
        double mxb = 0; for (double v : bw) mxb = std::max(mxb, std::fabs(v));
        Coeffs cw = cr; cw.bNu3w = bw;
        UmfpackLU lu; Step s; Pattern pat; Vec x0(5*N, 0.0); solveStep(m, cw, 2, x0, lu, s, stencil(m, cw), pat);
        check(mxb == 0.0, "K8", "every boundary R3 weight is 0", mxb);
        check(s.status == UMFPACK_OK, "K8", "the step runs with R3 on", double(s.status));
    }
    {
        // R3 at O(1) weight here so it dominates the row and the comparison is
        // not limited by the round-off of the other terms.
        Coeffs ca = cr; for (int P = 0; P < N; ++P) ca.isSkel[P] = 1;
        for (std::size_t f = 0; f < ca.nu3w.size(); ++f) ca.nu3w[f] = 0.2 + 0.6*U01(rng);
        Coeffs cb = ca; cb.r3 = false;
        Csr Aa, Ab; Vec ba, bb; std::vector<GradRow> Ga = gaussGradRows(m, ca); Layout la, lb;
        assemble(m, ca, Ga, Lq, Aa, ba, la, ca.isSkel); assemble(m, cb, Ga, Lq, Ab, bb, lb, cb.isSkel);
        Vec x(5*N); for (auto& v : x) v = Upm(rng);
        auto apply = [&](const Csr& M, const Vec& v) { Vec y(M.n, 0.0); for (int r = 0; r < M.n; ++r) for (int j = M.p[r]; j < M.p[r + 1]; ++j) y[r] += M.x[j]*v[M.i[j]]; return y; };
        Vec ya = apply(Aa, x), yb = apply(Ab, x), vx(N), vy(N), fx, fy;
        for (int P = 0; P < N; ++P) { vx[P] = x[idx(P, 2)]; vy[P] = x[idx(P, 3)]; }
        r3Force(m, ca, Lq, vx, vy, fx, fy);
        double d = 0, s = 0; for (int P = 0; P < N; ++P) { d = std::max(d, std::fabs(ya[idx(P, 2)] - yb[idx(P, 2)] + fx[P])); d = std::max(d, std::fabs(ya[idx(P, 3)] - yb[idx(P, 3)] + fy[P])); s = std::max(s, std::max(std::fabs(fx[P]), std::fabs(fy[P]))); }
        check(d <= 1e-12*s, "K9", "assembled R3 block equals -R3 force on skeleton rows", s > 0 ? d/s : d);

        Geo go = makeMesh(10, 8, 0.0, 1.0); const Mesh& mo = go.m; const int No = mo.nCells;
        std::vector<LsqRow> Lo; lsqRows(mo, Lo);
        Coeffs co = makeCoeffs(go, rng, 0.0); co.r3 = true; for (std::size_t f = 0; f < mo.own.size(); ++f) co.nu3w[f] = nu3;
        Vec ux(No), uy(No, 0.0), gx, gy; for (int P = 0; P < No; ++P) ux[P] = mo.Cx[P]*mo.Cy[P];
        r3Force(mo, co, Lo, ux, uy, gx, gy);
        double e = 0; int cnt = 0;
        for (int j = 2; j < 8 - 2; ++j) for (int i = 2; i < 10 - 2; ++i) { const int P = j*10 + i; e = std::max(e, std::fabs(gx[P]/(nu3*mo.V[P]))); e = std::max(e, std::fabs(gy[P]/(nu3*mo.V[P]) - 1.0)); ++cnt; }
        check(cnt > 0 && e <= 1e-9, "K9", "v=(xy,0): div(nu(grad v+grad v^T)) = nu(0,1) in interior cells", e);
    }

    // ---------------- K10: R3's diagonal for the face inverse (F16) ----------------
    {
        // Reference: probe r3Force with unit vectors e_(P,k); minus the force
        // on (P,k) is the row's own coefficient. Mean over k, per volume.
        Coeffs cg = cr;
        for (std::size_t f = 0; f < cg.nu3w.size(); ++f) cg.nu3w[f] = 0.2 + 0.6*U01(rng);
        std::vector<double> dAs; r3AsDiagonal(m, cg, Lq, dAs);
        double d = 0, s = 0;
        for (int P = 0; P < N; ++P)
        {
            double ref = 0;
            for (int k = 0; k < 2; ++k)
            {
                Vec vx(N, 0.0), vy(N, 0.0), fx, fy;
                (k == 0 ? vx : vy)[P] = 1.0;
                r3Force(m, cg, Lq, vx, vy, fx, fy);
                ref += -(k == 0 ? fx[P] : fy[P]);
            }
            ref *= 0.5/m.V[P];
            d = std::max(d, std::fabs(dAs[P] - ref)); s = std::max(s, std::fabs(ref));
        }
        check(s > 0 && d <= 1e-12*s, "K10", "R3 diagonal in A_s equals the dense reference", s > 0 ? d/s : 1.0);
    }

    {
        // K11: random faces, the elastic coefficient built from cell values
        // exactly as the solver's elastic site does (series weight, linear
        // interpolation of gD*G), independently of the kernel's helpers.
        const double tauV = 2.5e-4, rho = 1060.0, etaR = 1e-6, fl = 1e-4;
        std::mt19937 rk(1105);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        double d = 0, s = 0;
        for (int f = 0; f < 4000; ++f)
        {
            double wC[2], gG[2];
            for (int k = 0; k < 2; ++k)
            {
                const double ind = 1.2*u(rk), dmg = u(rk), Dgk = u(rk), Gk = 4 + 396*u(rk);
                wC[k] = std::max(ind, fl)*(1 - dmg);
                gG[k] = ((1 - Dgk)*(1 - Dgk) + etaR)*Gk;
            }
            const double l = 0.2 + 0.6*u(rk);
            const double den = l*wC[1] + (1 - l)*wC[0];
            const double sWf = den > 0 ? wC[0]*wC[1]/den : 0.0;
            const double eF = sWf*(l*gG[0] + (1 - l)*gG[1]);
            const double nu = r3FaceCoefficient(sWf, l*gG[0] + (1 - l)*gG[1], tauV, rho);
            d = std::max(d, std::fabs(nu*rho - tauV*eF)); s = std::max(s, tauV*eF);
        }
        check(s > 0 && d <= 1e-12*s, "K11", "applied R3 face coefficient = tau_v x the elastic face coefficient", s > 0 ? d/s : 1.0);
        double worst = 0;
        for (const double Dg : {0.0, 0.5})
        {
            for (const double G : {4.0, 40.0, 400.0})
            {
                // uniform cells: theta = 0.45 (ind 1), d = 0, so series(w) = 1
                const double theta = 0.45, gD = (1 - Dg)*(1 - Dg) + etaR;
                const double code = r3FaceCoefficient(1.0, gD*G, tauV, rho)*rho;
                const double design = theta*etaN(G, tauV, 0.45)*gD;
                std::printf("K11 spot G=%g Dg=%g: design series(theta(1-d)) eta_n gD = %.6e Pa s, code nu3w*rho = %.6e Pa s, tau_KV = %.6e s\n",
                            G, Dg, design, code, code/(gD*G));
                worst = std::max(worst, std::fabs(code - design)/design);
            }
        }
        check(worst <= 1e-12, "K11", "uniform-cell face coefficient = theta(1 - d) eta_n gD at G 4/40/400", worst);
    }

    // ---------------- S30 (research/designs/2026-11-16-S30-kept-analysis.md rev. 2, section 6) ----------------
    // A moving front on a 12 x 6 skewed mesh, eliminate, R3 on at O(1)
    // weight on every face (so R3 reaches every row it can).
    Geo g30 = makeMesh(12, 6, 0.3, 1.3); const Mesh& m30 = g30.m; const int N30 = m30.nCells;
    std::mt19937 r30(3017);
    Coeffs c30 = makeCoeffs(g30, r30, 0.0); c30.eliminateLumen = true; c30.r3 = true;
    for (std::size_t f = 0; f < c30.nu3w.size(); ++f) c30.nu3w[f] = 0.2 + 0.6*U01(r30);
    std::vector<LsqRow> L30; lsqRows(m30, L30);
    Vec x30(5*N30); for (auto& v : x30) v = 0.05*Upm(r30);
    auto front30 = [&](int fr, int stp) { Coeffs cc = c30; for (int P = 0; P < N30; ++P) { cc.isSkel[P] = (P % 12) < fr ? 1 : 0; cc.K[P] *= 1 + 0.1*stp; } return cc; };
    auto relByVar = [&](const Vec& a, const Vec& b, int N) { double w = 0; for (int k = 0; k < 5; ++k) { double d = 0, sc = 0; for (int P = 0; P < N; ++P) { d = std::max(d, std::fabs(a[idx(P, k)] - b[idx(P, k)])); sc = std::max(sc, std::fabs(b[idx(P, k)])); } w = std::max(w, sc > 0 ? d/sc : d); } return w; };

    // K17 (check 1): the solution with S equals the solution with S = isSkel.
    {
        UmfpackLU lu; Pattern pat; Step s;
        const int fronts[3] = {4, 5, 4};
        double worst = 0, worstVs = 0; int kept = 0, band = 0, refBand = -1;
        for (int stp = 0; stp < 3; ++stp)
        {
            const Coeffs cs = front30(fronts[stp], stp);
            solveStep(m30, cs, 2, x30, lu, s, L30, pat);
            UmfpackLU luR; Pattern pR; pR.S = cs.isSkel; Step sR;   // S = isSkel: no rule fires
            solveStep(m30, cs, 2, x30, luR, sR, L30, pR);
            if (s.status != UMFPACK_OK || sR.status != UMFPACK_OK) { worst = 1; break; }
            worst = std::max(worst, relByVar(s.x, sR.x, N30));
            kept += s.analysed ? 0 : 1; band = std::max(band, s.patternBand); refBand = std::max(refBand, sR.patternBand);
            for (int P = 0; P < N30; ++P) if (!cs.isSkel[P]) for (int k = 0; k < 2; ++k) worstVs = std::max(worstVs, std::fabs(s.x[idx(P, 2 + k)] - s.x[idx(P, k)]));
        }
        std::printf("K17: band %d, kept analyses %d of 3, reference band %d, worst rel. %.3e\n", band, kept, refBand, worst);
        check(band > 0 && kept == 2 && refBand == 0, "K17", "fixture: a band, two kept analyses, a reference with S = isSkel", double(kept));
        check(worst <= 1e-10, "K17", "the solution with S equals the solution with S = isSkel (every unknown, rel. per variable)", worst);
        check(worstVs == 0, "K17", "Vs == U exactly in every cell that is not isSkel", worstVs);
    }

    // K17 (S31 D1): design 2.2, a band row D (Vs - U) = 0 has D = the diagonal
    // the cell's skeleton row carries (dVs + (K + Kres) V), so a cell
    // entering isSkel changes no decade of its row. The reference is the same
    // cell assembled flagged isSkel in the same S (R3 off: it adds to a
    // skeleton row's diagonal, D has none). Kres is set large on the band so
    // that D without Kres is a visible 5 % off, and D is far from 1 and 2 D.
    {
        Coeffs cb = front30(4, 0); cb.r3 = false;
        std::vector<char> Sb; dilatePattern(m30, cb.isSkel, blockPatternBand, Sb);
        for (int P = 0; P < N30; ++P) if (Sb[P] && !cb.isSkel[P]) cb.Kres[P] = 300.0;
        Coeffs cr30 = cb; cr30.isSkel = Sb;
        Csr Ab, Ar; Vec bb, br; Layout lb, lr;
        assemble(m30, cb, gaussGradRows(m30, cb), L30, Ab, bb, lb, Sb);
        assemble(m30, cr30, gaussGradRows(m30, cr30), L30, Ar, br, lr, Sb);
        auto entryOf = [](const Csr& A, const int r, const int c) { for (int q = A.p[r]; q < A.p[r + 1]; ++q) if (A.i[q] == c) return A.x[q]; return std::nan(""); };
        int nBand = 0, bad = 0, badSkel = 0, farFromUnit = 0, kresShare = 0; double worst = 0, dMin = 1e300, shareMin = 1e300;
        for (int P = 0; P < N30; ++P)
        {
            if (!Sb[P] || cb.isSkel[P]) continue;
            for (int k = 0; k < 2; ++k)
            {
                ++nBand;
                const int rS = lb.row[idx(P, 2 + k)], cS = lb.col[idx(P, 2 + k)], cU = lb.col[idx(P, k)];
                const double dBand = entryOf(Ab, rS, cS), dRef = entryOf(Ar, lr.row[idx(P, 2 + k)], lr.col[idx(P, 2 + k)]);
                const double dDef = cb.dVs[k][P] + (cb.K[P] + cb.Kres[P])*m30.V[P];   // the design's D, from the coefficients
                const double kresPart = cb.Kres[P]*m30.V[P];
                if (!(std::fabs(dBand - dRef) <= 1e-12*dRef) || !(std::fabs(entryOf(Ab, rS, cU) + dBand) <= 1e-12*dRef)) ++bad;
                if (!(std::fabs(dRef - dDef) <= 1e-12*dDef)) ++badSkel;
                worst = std::max(worst, std::fabs(dBand - dRef)/dRef);
                dMin = std::min(dMin, dRef); shareMin = std::min(shareMin, kresPart/dRef);
                farFromUnit += dRef > 1.5 ? 1 : 0;
                kresShare += kresPart/dRef > 0.05 ? 1 : 0;
            }
        }
        std::printf("K17 band diagonal: %d band rows, min D %.3e, min Kres share %.3e, worst rel. |band - skeleton| %.3e\n", nBand, dMin, shareMin, worst);
        check(nBand > 0 && farFromUnit == nBand && kresShare == nBand, "K17", "fixture: every band D is above 1.5 and Kres V is above 5 % of it", double(nBand - std::min(farFromUnit, kresShare)));
        check(badSkel == 0, "K17", "fixture: the flagged-isSkel diagonal is dVs + (K + Kres) V from the coefficients", double(badSkel));
        check(bad == 0, "K17", "a band cell's Vs row carries the diagonal the same cell carries when flagged isSkel, and minus it on its U column", double(bad));
    }

    // K18 (check 2): A.p and A.i depend on S, not on isSkel inside S or on nu3w's zero set.
    {
        std::vector<char> S; dilatePattern(m30, front30(4, 0).isSkel, blockPatternBand, S);
        Coeffs ca = front30(4, 0), cb = front30(5, 1), cc = front30(4, 0), cd = front30(3, 2);
        int zeroTouch = 0;
        for (std::size_t f = 0; f < cc.nu3w.size(); ++f)
        {
            if (U01(r30) < 0.3) { cc.nu3w[f] = 0.0; cd.nu3w[f] = 0.0; if (S[m30.own[f]] || S[m30.nei[f]]) ++zeroTouch; }
        }
        const Coeffs* cs[4] = {&ca, &cb, &cc, &cd};
        Csr A[4]; Vec b[4]; Layout l[4];
        for (int q = 0; q < 4; ++q) assemble(m30, *cs[q], gaussGradRows(m30, *cs[q]), L30, A[q], b[q], l[q], S);
        bool same = true;
        for (int q = 1; q < 4; ++q) same = same && A[q].n == A[0].n && A[q].p == A[0].p && A[q].i == A[0].i;
        std::printf("K18: n %d nnz %d; faces touching S with nu3w = 0: %d\n", A[0].n, A[0].p[A[0].n], zeroTouch);
        check(zeroTouch > 0, "K18", "fixture: nu3w = 0 on faces that touch S", double(zeroTouch));
        check(same, "K18", "A.p and A.i identical across a mask change inside S and a change of the nu3w zero set", 0.0);
    }

    // K19 (check 4): a kept analysis that does not hold is redone once. The
    // front, with one skeleton cell's U rows 1e6 times stiffer: a planted
    // linRes of 1e-10 there stays representable in x and leaves linResScaled
    // far below 1e-13 (on the production block the unit identity rows put
    // it below double resolution).
    {
        Coeffs cq = front30(4, 0);
        for (int k = 0; k < 2; ++k) cq.dU[k][0] *= 1e6;
        const Mesh& mq = m30; const Vec& xq = x30; const std::vector<LsqRow>& Lq0 = L30;
        std::vector<char> Sq; dilatePattern(mq, cq.isSkel, blockPatternBand, Sq);
        Csr Aq; Vec bq; Layout lq; assemble(mq, cq, gaussGradRows(mq, cq), Lq0, Aq, bq, lq, Sq);
        Vec zero(Aq.n, 0.0); double bN, bN2, bsN, bsN2; residualNorms(Aq, zero, bq, bN, bN2); scaledResidualNorms(Aq, zero, bq, bsN, bsN2);
        int kMax = 0, kMin = 0; for (int k = 0; k < Aq.n; ++k) { if (rowAbsSum(Aq, k) > rowAbsSum(Aq, kMax)) kMax = k; if (rowAbsSum(Aq, k) < rowAbsSum(Aq, kMin)) kMin = k; }
        Vec rRes(Aq.n, 0.0), rScaled(Aq.n, 0.0);
        rRes[kMax] = 1e-10*bN;                                  // linRes 1e-10
        rScaled[kMin] = 1e-11*rowAbsSum(Aq, kMin)*bsN;          // linResScaled 1e-11
        const double predScaled = rRes[kMax]/rowAbsSum(Aq, kMax)/bsN, predRes = rScaled[kMin]/bN;
        std::printf("K19 plants: linRes 1e-10 at row %d gives linResScaled %.3e; linResScaled 1e-11 at row %d gives linRes %.3e\n", kMax, predScaled, kMin, predRes);
        check(predScaled < 1e-13 && predRes < 1e-11, "K19", "fixture: each plant crosses only its own line", std::max(predScaled/1e-13, predRes/1e-11));
        struct Case { const char* name; int mode; bool always; bool firstStep; };
        const Case cases[8] = {
            {"a phase-22 error", 1, false, false}, {"a perturbed pivot", 2, false, false},
            {"UMFPACK's singular warning", 3, false, false}, {"linRes 1e-10 (linResScaled below its line)", 4, false, false},
            {"linResScaled 1e-11 (linRes below its line)", 5, false, false},
            {"a phase-22 error after the fresh analysis too", 1, true, false}, {"a phase-22 error on a fresh analysis", 1, true, true},
            {"a phase-33 error from backSolve (S31 D3)", 6, false, false}};
        for (const Case& k : cases)
        {
            PlantLU lu; Pattern pat; Step s; char what[200];
            lu.r = k.mode == 4 ? rRes : rScaled;
            lu.tSymFix = 10.0; lu.tNumFix = 1.0; lu.sleepS = k.mode == 4 ? 0.05 : 0.0;
            if (!k.firstStep) { solveStep(mq, cq, 0, xq, lu, s, Lq0, pat); }
            const long n0 = lu.symbolicCount();
            lu.mode = k.mode; lu.always = k.always;
            solveStep(mq, cq, 0, xq, lu, s, Lq0, pat);
            const long dn = lu.symbolicCount() - n0;
            std::printf("K19 %s: status %d staleRedo %ld cause %s analyses +%ld keptPerturbed %d perturbedPivots %d tSym %g tNum %g tSolve %.3f linRes %.3e linResScaled %.3e\n",
                        k.name, s.status, pat.staleRedos, s.staleRedoCause, dn, s.keptPerturbed, s.perturbedPivots, s.tSym, s.tNum, s.tSolve, linResOf(s), linResScaledOf(s));
            if (k.firstStep)
            {
                std::snprintf(what, sizeof what, "%s: nothing redone, the status passed through", k.name);
                check(pat.staleRedos == 0 && dn == 1 && s.status == -4 && std::strcmp(s.staleRedoCause, "none") == 0, "K19", what, double(pat.staleRedos));
                continue;
            }
            std::snprintf(what, sizeof what, "%s on a kept analysis: redone once with a fresh analysis", k.name);
            check(pat.staleRedos == 1 && dn == 1 && s.analysed, "K19", what, double(pat.staleRedos));
            std::snprintf(what, sizeof what, "%s: staleRedoCause names the trigger", k.name);
            check(std::strcmp(s.staleRedoCause, (k.mode <= 3 || k.mode == 6) ? "status" : "residual") == 0, "K19", what, 0.0);
            if (k.always)
            {
                check(s.status == -4, "K19", "the same status after the fresh analysis is passed through", double(s.status));
                continue;
            }
            std::snprintf(what, sizeof what, "%s: the accepted attempt is OK with linRes and linResScaled <= 1e-12", k.name);
            check(s.status == UMFPACK_OK && linResOf(s) <= 1e-12 && linResScaledOf(s) <= 1e-12, "K19", what, linResOf(s));
            std::snprintf(what, sizeof what, "%s: tSymbolic and tNumeric summed over both attempts (10 and 2)", k.name);
            check(s.tSym == 10.0 && s.tNum == 2.0, "K19", what, s.tNum);
            if (k.mode == 2) check(s.keptPerturbed == 3 && s.perturbedPivots == 0, "K19", "keptPerturbed holds the kept attempt's count; perturbedPivots the accepted one's", double(s.keptPerturbed));
            if (k.mode == 4) check(s.tSolve >= 0.1, "K19", "tSolve summed over both attempts (2 x 0.05 s planted)", s.tSolve);
        }

        // S31 D2: the two lines pinned from both sides, with the design's
        // literals (1e-11 and 1e-13: 30 x the largest of 3.3e-13 and 3.5e-15
        // on the two production chains, design section 1), not the kernel's
        // constants. A plant is one residual entry per line (rRes at the row of
        // largest abs-sum, rScaled at the smallest, as above). A plant that
        // is not redone is also measured: the unplanted solve alone gives
        // linRes 2.5e-15 and linResScaled 1.6e-15 (the redo rows above; S47:
        // the final solve unrefined, 1.2e-15 and 6.7e-16 refined), under 2 %
        // of the 1e-13 line; the measured planted values agree to 2 %.
        {
            struct Plant { const char* name; double linRes, linResScaled; bool redo; };
            const Plant plants[5] = {
                {"today's production maxima (linRes 3.3e-13, linResScaled 3.5e-15)", 3.3e-13, 3.5e-15, false},
                {"linRes 9e-12 (0.9 of its line)", 9e-12, 0, false},
                {"linResScaled 9e-14 (0.9 of its line)", 0, 9e-14, false},
                {"linRes 1.1e-11 (1.1 of its line)", 1.1e-11, 0, true},
                {"linResScaled 1.1e-13 (1.1 of its line)", 0, 1.1e-13, true}};
            for (const Plant& pl : plants)
            {
                Vec rPl(Aq.n, 0.0);
                if (pl.linRes > 0) rPl[kMax] = pl.linRes*bN;
                if (pl.linResScaled > 0) rPl[kMin] = pl.linResScaled*rowAbsSum(Aq, kMin)*bsN;
                double predRes = 0, predSc = 0;
                for (int k = 0; k < Aq.n; ++k) { predRes = std::max(predRes, std::fabs(rPl[k])/bN); predSc = std::max(predSc, std::fabs(rPl[k])/rowAbsSum(Aq, k)/bsN); }
                char what[200];
                std::snprintf(what, sizeof what, "fixture: %s is %s the lines 1e-11 / 1e-13", pl.name, pl.redo ? "above one of" : "below both");
                check((predRes > 1e-11 || predSc > 1e-13) == pl.redo, "K19", what, std::max(predRes/1e-11, predSc/1e-13));
                PlantLU lu; Pattern pat; Step s;
                lu.r = rPl; lu.tSymFix = 10.0; lu.tNumFix = 1.0;
                solveStep(mq, cq, 0, xq, lu, s, Lq0, pat);
                const long n0 = lu.symbolicCount();
                lu.mode = 4;
                solveStep(mq, cq, 0, xq, lu, s, Lq0, pat);
                const long dn = lu.symbolicCount() - n0;
                std::printf("K19 %s: status %d staleRedo %ld cause %s analyses +%ld predicted linRes %.3e linResScaled %.3e, accepted attempt linRes %.3e linResScaled %.3e\n",
                            pl.name, s.status, pat.staleRedos, s.staleRedoCause, dn, predRes, predSc, linResOf(s), linResScaledOf(s));
                std::snprintf(what, sizeof what, "%s: %s", pl.name, pl.redo ? "redone once with a fresh analysis, cause residual" : "no redo, the kept analysis is kept");
                check(s.status == UMFPACK_OK && pat.staleRedos == (pl.redo ? 1 : 0) && dn == (pl.redo ? 1 : 0) && s.analysed == pl.redo
                      && std::strcmp(s.staleRedoCause, pl.redo ? "residual" : "none") == 0, "K19", what, double(pat.staleRedos));
                if (!pl.redo)
                {
                    std::snprintf(what, sizeof what, "%s: measured at the planted value (+-30 %%, plus the unplanted solve's 3e-15)", pl.name);
                    check(std::fabs(linResOf(s) - predRes) <= 0.3*predRes + 3e-15 && std::fabs(linResScaledOf(s) - predSc) <= 0.3*predSc + 3e-15, "K19", what, linResScaledOf(s));
                }
            }
        }
    }

    // K20 (check 5; S47 section 2.2): no refinement on any back-substitution
    // when the final one passes the stale-redo lines; its solution matches
    // refining every solve. A final solve spoiled above the lines is repeated
    // once, refined, and gives today's step (refineAt = 1) bit for bit.
    {
        Geo gq = makeMesh(12, 8, 0.3, 1.3);
        scaleGeo(gq, 12*4.5e-6, 5e-9);
        const Mesh& mq = gq.m; const int Nq = mq.nCells;
        std::mt19937 rq(2006);
        Coeffs cq = makeProdCoeffs(gq, rq, 3); cq.eliminateLumen = true;
        Vec xq(5*Nq, 0.0);
        for (int P = 0; P < Nq; ++P) { xq[idx(P, 0)] = xq[idx(P, 2)] = 0.05*Upm(rq); }
        const std::vector<LsqRow> Lq0;
        UmfpackLU lu; Pattern pat; Step s;
        PlantLU luAll; luAll.refineAll = true; Pattern patAll; Step sAll;
        PlantLU luSp; luSp.spoilAt = 1; Pattern patSp; Step sSp;
        PlantLU luToday; luToday.refineAt = 1; Pattern patToday; Step sToday;
        int bad = 0, kept = 0, badCount = 0, badRep = 0, badBits = 0; double worst = 0;
        for (int stp = 0; stp < 3; ++stp)
        {
            Coeffs cs = cq; for (int P = 0; P < Nq; ++P) cs.K[P] *= 1 + 0.05*stp;
            solveStep(mq, cs, 2, xq, lu, s, Lq0, pat);
            solveStep(mq, cs, 2, xq, luAll, sAll, Lq0, patAll);
            solveStep(mq, cs, 2, xq, luSp, sSp, Lq0, patSp);
            solveStep(mq, cs, 2, xq, luToday, sToday, Lq0, patToday);
            std::printf("K20 step %d: analysed %d irFirst %d irFinal %d | refining every solve: irFirst %d irFinal %d | spoiled final: back-substitutions %d staleRedo %ld irFinal %d | today: irFinal %d\n",
                        stp, int(s.analysed), s.irFirst, s.irFinal, sAll.irFirst, sAll.irFinal, luSp.nBs, patSp.staleRedos, sSp.irFinal, sToday.irFinal);
            if (s.status != UMFPACK_OK || sAll.status != UMFPACK_OK || s.irFirst != 0 || s.irFinal != 0) ++bad;
            kept += s.analysed ? 0 : 1;
            if (s.status == UMFPACK_OK && sAll.status == UMFPACK_OK) worst = std::max(worst, relByVar(s.x, sAll.x, Nq));
            if (luSp.nBs != 3 || patSp.staleRedos != 0) ++badCount;
            if (sSp.status != UMFPACK_OK || sToday.status != UMFPACK_OK || sSp.irFirst != 0 || !(sSp.irFinal > 0) || sSp.irFinal != sToday.irFinal) ++badRep;
            if (!(bytesEq(sSp.x, sToday.x) && bytesEq(sSp.F, sToday.F) && sSp.rNorm == sToday.rNorm && sSp.rsNorm == sToday.rsNorm)) ++badBits;
        }
        check(kept == 2, "K20", "fixture: two kept steps in a row", double(kept));
        check(bad == 0, "K20", "irFirst = 0 and irFinal = 0 on every step (the unrefined final solve accepted)", double(bad));
        check(worst <= 1e-12, "K20", "the unrefined final solution and refining every solve agree (rel. per variable)", worst);
        check(badCount == 0, "K20", "a final solve spoiled above the lines is repeated once (3 back-substitutions, no stale redo)", double(badCount));
        check(badRep == 0, "K20", "the repeat is refined: irFinal > 0, as today's refined final solve", double(badRep));
        check(badBits == 0, "K20", "the repeat gives today's x, F, rNorm and rsNorm bit for bit", double(badBits));
    }

    // K21 (check 6): the cached stencil gives today's solution bit for bit.
    {
        UmfpackLU luA, luB; Pattern pA, pB; Step sA, sB; bool same = true;
        for (int stp = 0; stp < 2; ++stp)
        {
            const Coeffs cs = front30(4, stp);
            solveStep(m30, cs, 2, x30, luA, sA, L30, pA);
            std::vector<LsqRow> Lnew; lsqRows(m30, Lnew);
            solveStep(m30, cs, 2, x30, luB, sB, Lnew, pB);
            same = same && sA.status == UMFPACK_OK && sB.status == UMFPACK_OK && sA.x.size() == sB.x.size()
                && std::memcmp(sA.x.data(), sB.x.data(), sA.x.size()*sizeof(double)) == 0
                && std::memcmp(sA.F.data(), sB.F.data(), sA.F.size()*sizeof(double)) == 0;
        }
        check(same, "K21", "the cached stencil gives x and F bit-identical to a stencil computed each step", 0.0);
    }

    // K23 (S47 section 2.4): the matrix switch's hook changes no output bit,
    // runs once, and is handed the FINAL right-hand side (k = 2 on this
    // non-orthogonal mesh, so the assembled b0 is not it).
    {
        const Coeffs cc = front30(4, 0);
        std::vector<char> S; dilatePattern(m30, cc.isSkel, blockPatternBand, S);
        Csr A0; Vec b0v; Layout l0; assemble(m30, cc, gaussGradRows(m30, cc), L30, A0, b0v, l0, S);
        UmfpackLU luA, luB; Pattern pA, pB; pA.S = S; pB.S = S; Step sA, sB;
        int calls = 0; bool isB0 = true; double rIn = -1, bIn = -1;
        const SystemDumpFn hook = [&](const Csr& Ah, const Vec& bh, const Vec& xh, const Layout&, const Step&)
        {
            ++calls; isB0 = bytesEq(bh, b0v); residualNorms(Ah, xh, bh, rIn, bIn);
        };
        solveStep(m30, cc, 2, x30, luA, sA, L30, pA);
        solveStep(m30, cc, 2, x30, luB, sB, L30, pB, &hook);
        const bool ok = sA.status == UMFPACK_OK && sB.status == UMFPACK_OK;
        std::printf("K23: hook calls %d, b == b0 %d, residual in the hook %.17g, s.rNorm %.17g\n", calls, int(isB0), rIn, sB.rNorm);
        check(ok && bytesEq(sA.x, sB.x) && bytesEq(sA.F, sB.F) && bytesEq(sA.Fu, sB.Fu) && bytesEq(sA.Fv, sB.Fv) && bytesEq(sA.Xp, sB.Xp)
              && bytesEq(sA.El, sB.El) && bytesEq(sA.bF, sB.bF) && bytesEq(sA.bEl, sB.bEl) && sA.rNorm == sB.rNorm && sA.rsNorm == sB.rsNorm,
              "K23", "the same step with and without the hook: x, F, Fu, Fv, Xp, El and rNorm bit for bit", 0.0);
        check(calls == 1, "K23", "the hook runs once per step", double(calls));
        check(rIn == sB.rNorm && bIn == sB.bNorm, "K23", "the hook's residual ||A x - b|| is s.rNorm bit for bit (b is the final right-hand side)", rIn);
        check(!isB0, "K23", "fixture: the final right-hand side is not the assembled b0", 0.0);
    }

    // ---------------- S37 (design 2026-11-21 rev. 2, section 7): K22 ----------------
    // front30(4, .): isSkel = columns 0-3, the band columns 4-5. The ramp
    // cells are the isSkel cells of columns 2-3 (12, next to the band) and of
    // column 0 (6, on the open inlet, so the boundary El weight is reached).
    {
        const blockCoupledS36::Mesh m36 = toS36(m30);
        std::vector<blockCoupledS36::LsqRow> L36; blockCoupledS36::lsqRows(m36, L36);
        std::vector<int> ramp; for (int P = 0; P < N30; ++P) if (P % 12 == 0 || P % 12 == 2 || P % 12 == 3) ramp.push_back(P);
        const Coeffs base = front30(4, 0);
        std::vector<char> S; dilatePattern(m30, base.isSkel, blockPatternBand, S);
        // the solver's s: 1 on isSkel, 0 off it, sv on the ramp cells
        auto withS = [&](const double sv) { Coeffs cc = base; cc.s.assign(N30, 0.0); for (int P = 0; P < N30; ++P) if (cc.isSkel[P]) cc.s[P] = 1.0; for (int P : ramp) cc.s[P] = sv; return cc; };
        auto stepOf = [&](const Coeffs& cc, const int nNonOrth) { UmfpackLU lu; Pattern pat; pat.S = S; Step s; solveStep(m30, cc, nNonOrth, x30, lu, s, L30, pat); return s; };
        // S47 section 2.2: the shipped kernel refines its final back-substitution; refineAt does so here.
        auto stepToday = [&](const Coeffs& cc, const int nNonOrth) { PlantLU lu; lu.refineAt = nNonOrth - 1; Pattern pat; pat.S = S; Step s; solveStep(m30, cc, nNonOrth, x30, lu, s, L30, pat); return s; };
        struct Same { bool A = false, b = false, x = false, F = false, Fv = false, El = false; };
        auto compare = [&](const Coeffs& cn, const blockCoupledS36::Coeffs& co)
        {
            Same r;
            Csr An; Vec bn; Layout ln; assemble(m30, cn, gaussGradRows(m30, cn), L30, An, bn, ln, S);
            blockCoupledS36::Csr Ao; Vec bo; blockCoupledS36::Layout lo;
            blockCoupledS36::assemble(m36, co, blockCoupledS36::gaussGradRows(m36, co), L36, Ao, bo, lo, S);
            r.A = An.n == Ao.n && An.p == Ao.p && An.i == Ao.i && bytesEq(An.x, Ao.x);
            r.b = bytesEq(bn, bo);
            const Step sn = stepToday(cn, 2);
            blockCoupledS36::UmfpackLU luo; blockCoupledS36::Pattern po; po.S = S; blockCoupledS36::Step so;
            blockCoupledS36::solveStep(m36, co, 2, x30, luo, so, L36, po);
            const bool ok = sn.status == UMFPACK_OK && so.status == UMFPACK_OK;
            r.x = ok && bytesEq(sn.x, so.x);
            r.F = ok && bytesEq(sn.F, so.F) && bytesEq(sn.bF, so.bF);
            r.Fv = ok && bytesEq(sn.Fv, so.Fv) && bytesEq(sn.bFv, so.bFv);
            r.El = ok && bytesEq(sn.El, so.El) && bytesEq(sn.bEl, so.bEl);
            return r;
        };

        // K22a: s = 1 is the shipped kernel byte for byte (the solver's s, and s = 1 in every cell).
        for (int lit = 0; lit < 2; ++lit)
        {
            Coeffs cn = withS(1.0); if (lit) cn.s.assign(N30, 1.0);
            const Same r = compare(cn, toS36(cn));
            check(r.A && r.b, "K22a", lit ? "s = 1 in every cell: CSR p, i, x and b memcmp-identical to the shipped kernel"
                                          : "s = 1 on isSkel, 0 off it: CSR p, i, x and b memcmp-identical to the shipped kernel", 0.0);
            check(r.x && r.F && r.Fv && r.El, "K22a", lit ? "s = 1 in every cell: x, F, Fv, El memcmp-identical to the shipped kernel"
                                                          : "s = 1 on isSkel, 0 off it: x, F, Fv, El memcmp-identical to the shipped kernel", 0.0);
        }
        {
            Coeffs cp = withS(1.0); cp.s[ramp[0]] = 1.0 - std::ldexp(1.0, -52);
            const Same r = compare(cp, toS36(cp));
            std::printf("K22a plant s = 1 - 2^-52 in cell %d: A %d b %d x %d F %d Fv %d El %d (1 = identical)\n", ramp[0], r.A, r.b, r.x, r.F, r.Fv, r.El);
            check(!(r.A && r.b && r.x && r.F && r.Fv && r.El), "K22a", "plant: s = 1 - 2^-52 in one cell makes the memcmp comparison fail", 0.0);
        }

        // K22b: s = 0 on the ramp cells is the shipped band, byte for byte.
        {
            const Coeffs cn = withS(0.0);
            Coeffs cb = cn; for (int P : ramp) cb.isSkel[P] = 0;
            int nAdj = 0; for (int P : ramp) nAdj += (cn.isSkel[P] && P % 12 >= 2) ? 1 : 0;
            check(nAdj >= 10, "K22b", "fixture: >= 10 isSkel cells at s = 0 next to the band", double(nAdj));
            const Same r = compare(cn, toS36(cb));
            check(r.A && r.b, "K22b", "s = 0 rows and b memcmp-equal to the shipped band rows (the cells flagged band in the same S)", 0.0);
            check(r.x && r.F, "K22b", "x and F memcmp-equal to the shipped band solution", 0.0);
            const Step s = stepOf(cn, 2);
            bool vsU = s.status == UMFPACK_OK;
            for (int P : ramp) for (int k = 0; k < 2; ++k) vsU = vsU && std::memcmp(&s.x[idx(P, 2 + k)], &s.x[idx(P, k)], sizeof(double)) == 0;
            check(vsU, "K22b", "Vs == U bitwise in every s = 0 cell", 0.0);
            const double z = 0.0; int nF = 0; bool el0 = s.status == UMFPACK_OK;
            std::vector<char> isRamp(N30, 0); for (int P : ramp) isRamp[P] = 1;
            for (std::size_t f = 0; f < m30.own.size(); ++f) if (isRamp[m30.own[f]] || isRamp[m30.nei[f]]) { ++nF; el0 = el0 && std::memcmp(&s.El[f], &z, sizeof z) == 0; }
            for (std::size_t bf = 0; bf < m30.bCell.size(); ++bf) if (isRamp[m30.bCell[bf]]) { ++nF; el0 = el0 && std::memcmp(&s.bEl[bf], &z, sizeof z) == 0; }
            check(nF > 0 && el0, "K22b", "El_f == +0 bitwise on every face with an s = 0 side", double(nF));
        }

        // K22c: continuity at s -> 0.
        {
            const Step s39 = stepOf(withS(std::ldexp(1.0, -39)), 2), s40 = stepOf(withS(std::ldexp(1.0, -40)), 2), s0 = stepOf(withS(0.0), 2);
            const bool ok = s39.status == UMFPACK_OK && s40.status == UMFPACK_OK && s0.status == UMFPACK_OK;
            double w39 = 0, w40 = 0;
            for (int P : ramp) for (int k = 0; k < 2; ++k)
            {
                w39 = std::max(w39, std::fabs(s39.x[idx(P, 2 + k)] - s39.x[idx(P, k)]));
                w40 = std::max(w40, std::fabs(s40.x[idx(P, 2 + k)] - s40.x[idx(P, k)]));
            }
            const double ratio = w40 > 0 ? w39/w40 : 0.0;
            double dx = 0, xs = 0; for (std::size_t i = 0; i < s0.x.size(); ++i) { dx = std::max(dx, std::fabs(s40.x[i] - s0.x[i])); xs = std::max(xs, std::fabs(s0.x[i])); }
            std::printf("K22c: max|Vs - U| over the ramp cells %.6e at 2^-39, %.6e at 2^-40; |x(2^-40) - x(0)|inf %.3e, |x(0)|inf %.3e\n", w39, w40, dx, xs);
            check(ok && ratio >= 1.999 && ratio <= 2.001, "K22c", "(Vs - U)(2^-39)/(Vs - U)(2^-40) in [1.999, 2.001]", ratio);
            check(ok && dx <= 1e-9*xs, "K22c", "|x(2^-40) - x(0)|inf <= 1e-9 |x(0)|inf", xs > 0 ? dx/xs : dx);
        }

        // K22d / K22e: non-singularity on the ramp rows, dense.
        {
            check(std::fabs(symMinEig([] { Dense D(2, 2); D(0, 0) = 2; D(0, 1) = 1; D(1, 0) = 1; D(1, 1) = 2; return D; }()) - 1.0) <= 1e-14,
                  "K22d", "fixture: the eigen routine gives 1 for [[2, 1], [1, 2]]", 0.0);
            Csr A1c, A0c; Vec b1, b0v; Layout l1, l0;
            const Coeffs c1 = withS(1.0), c0 = withS(0.0);
            assemble(m30, c1, gaussGradRows(m30, c1), L30, A1c, b1, l1, S);
            assemble(m30, c0, gaussGradRows(m30, c0), L30, A0c, b0v, l0, S);
            const Dense A1 = denseOf(A1c), A0 = denseOf(A0c);
            const int n = A1.r;
            std::vector<int> rows, wS, wU, rowCell;   // the ramp rows; W = x[wS] - x[wU]
            for (int P : ramp) for (int k = 0; k < 2; ++k) { rows.push_back(l1.row[idx(P, 2 + k)]); wS.push_back(l1.col[idx(P, 2 + k)]); wU.push_back(l1.col[idx(P, k)]); rowCell.push_back(P); }
            const int mR = int(rows.size());
            std::vector<char> isRampRow(n, 0); for (int r : rows) isRampRow[r] = 1;
            double offRamp = 0; for (int i = 0; i < n; ++i) if (!isRampRow[i]) for (int j = 0; j < n; ++j) offRamp = std::max(offRamp, std::fabs(A1(i, j) - A0(i, j)));
            check(offRamp == 0, "K22d", "fixture: A(1) and A(0) differ only on the ramp rows", offRamp);
            auto blend = [&](const Dense& Ahi, const std::vector<double>& sc)   // sc per ramp cell index
            {
                Dense D = Ahi;
                for (int q = 0; q < mR; ++q) { const double sv = sc[q/2]; for (int j = 0; j < n; ++j) D(rows[q], j) = sv*Ahi(rows[q], j) + (1 - sv)*A0(rows[q], j); }
                return D;
            };
            auto zr = [&](const Dense& Ahi)
            {
                Dense Z(mR, mR);
                for (int j = 0; j < mR; ++j)
                {
                    Vec e(n, 0.0); e[rows[j]] = 1.0;
                    const Vec y = gaussSolve(Ahi, e);
                    for (int i = 0; i < mR; ++i) Z(i, j) = y[wS[i]] - y[wU[i]];
                }
                Dense Sy(mR, mR); for (int i = 0; i < mR; ++i) for (int j = 0; j < mR; ++j) Sy(i, j) = 0.5*(Z(i, j) + Z(j, i));
                return symMinEig(Sy);
            };
            double piv1; int sign1; pivotInfo(A1, piv1, sign1);
            const double lam = zr(A1);
            std::printf("K22d: n %d, %d ramp rows, lambda_min(Sym Z_R) = %.6e, min pivot at s = 1 %.6e, det sign %d\n", n, mR, lam, piv1, sign1);
            check(lam > 0, "K22d", "lambda_min(Sym Z_R) > 0 on the ramp rows", lam);
            std::mt19937 r22(3722);
            std::vector<std::vector<double>> sets;
            for (int t = 0; t < 200; ++t) { std::vector<double> v(ramp.size()); for (auto& x : v) { do { x = U01(r22); } while (!(x > 0 && x < 1)); } sets.push_back(v); }
            for (double sv : {std::ldexp(1.0, -40), 1e-3, 0.1, 0.5, 0.9, 1.0 - std::ldexp(1.0, -40)}) sets.push_back(std::vector<double>(ramp.size(), sv));
            int bad = 0, nOk = 0; double worstRes = 0, worstX = 0, worstRow = 0, worstSum = 0, minPivRatio = 1e300; bool signSame = true;
            { double p0; int sg0; pivotInfo(A0, p0, sg0); signSame = sg0 == sign1; minPivRatio = p0/piv1; }
            // El_f at s against El_f at s = 1: the weight s_o s_n (internal), s_P (open boundary)
            const Step st1 = stepOf(c1, 0); double worstEl = st1.status == UMFPACK_OK ? 0.0 : 1.0; int nElW = 0;
            std::vector<double> sCell(N30, 0.0);
            for (const auto& v : sets)
            {
                Coeffs cc = withS(1.0); for (std::size_t q = 0; q < ramp.size(); ++q) cc.s[ramp[q]] = v[q];
                for (int P = 0; P < N30; ++P) sCell[P] = cc.isSkel[P] ? cc.s[P] : 0.0;
                Csr Ak; Vec bk; Layout lk; assemble(m30, cc, gaussGradRows(m30, cc), L30, Ak, bk, lk, S);
                const Dense Ad = blend(A1, v), Akd = denseOf(Ak);
                for (int i = 0; i < n; ++i) { double rm = 0, dm = 0; for (int j = 0; j < n; ++j) { rm = std::max(rm, std::fabs(Ad(i, j))); dm = std::max(dm, std::fabs(Akd(i, j) - Ad(i, j))); } worstRow = std::max(worstRow, rm > 0 ? dm/rm : dm); }
                const Step s = stepOf(cc, 0);
                if (s.status != UMFPACK_OK) { ++bad; continue; }
                ++nOk;
                for (std::size_t f = 0; f < m30.own.size(); ++f)
                {
                    const double want = sCell[m30.own[f]]*sCell[m30.nei[f]]*st1.El[f];
                    if (want != 0 && want != st1.El[f]) ++nElW;
                    worstEl = std::max(worstEl, std::fabs(s.El[f] - want)/std::max(std::fabs(st1.El[f]), 1e-300));
                }
                for (std::size_t bf = 0; bf < m30.bCell.size(); ++bf)
                {
                    const double want = sCell[m30.bCell[bf]]*st1.bEl[bf];
                    if (want != 0 && want != st1.bEl[bf]) ++nElW;
                    worstEl = std::max(worstEl, std::fabs(s.bEl[bf] - want)/std::max(std::fabs(st1.bEl[bf]), 1e-300));
                }
                worstRes = std::max(worstRes, linResOf(s));
                double fs = 0, cs = 0; for (double v : s.F) fs = std::max(fs, std::fabs(v)); for (double v : s.bF) fs = std::max(fs, std::fabs(v));
                for (double v : s.cellSum) cs = std::max(cs, std::fabs(v));
                worstSum = std::max(worstSum, fs > 0 ? cs/fs : cs);
                const Vec xd = gaussSolve(Akd, bk);
                double dmax = 0, xmax = 0; for (int i = 0; i < lk.nFull; ++i) { dmax = std::max(dmax, std::fabs(s.x[i] - xd[lk.col[i]])); xmax = std::max(xmax, std::fabs(xd[lk.col[i]])); }
                worstX = std::max(worstX, xmax > 0 ? dmax/xmax : dmax);
                double pv; int sg; pivotInfo(Akd, pv, sg);
                minPivRatio = std::min(minPivRatio, pv/piv1); signSame = signSame && sg == sign1;
            }
            std::printf("K22d: %d s sets, %d status OK; worst linRes %.3e, worst rel |x - dense| %.3e, worst rel row |kernel - s A(1) - (1 - s) A(0)| %.3e, min pivot / s = 1 pivot %.3e, det sign constant %d\n",
                        int(sets.size()), nOk, worstRes, worstX, worstRow, minPivRatio, int(signSame));
            check(bad == 0, "K22d", "status OK on every s set", double(bad));
            check(worstRow <= 1e-14, "K22d", "the kernel's rows equal s A(1) + (1 - s) A(0) (rel. 1e-14 per row)", worstRow);
            check(worstRes <= 1e-12, "K22d", "linRes <= 1e-12 on every s set", worstRes);
            check(nElW > 0 && worstEl <= 1e-15, "K22d", "El_f = s_o s_n El_f(s = 1) on internal faces and s_P El_f(s = 1) on open boundary faces (rel. 1e-15) on every s set", worstEl);
            check(worstSum <= 1e-12, "K22d", "the final cell sums of F vanish (<= 1e-12 of the flux scale; El weighted alike in the p row and the fluxes) on every s set", worstSum);
            check(worstX <= 1e-10, "K22d", "x equals the dense solve to 1e-10 on every s set", worstX);
            check(minPivRatio >= 1e-12, "K22d", "min dense pivot >= 1e-12 of its s = 1 value", minPivRatio);
            check(signSame, "K22d", "det A(s) keeps the sign of det A(1) (s = 0 and every s set)", 0.0);

            // K22e: the plant. One ramp row negated before blending.
            Dense A1p = A1; for (int j = 0; j < n; ++j) A1p(rows[0], j) = -A1(rows[0], j);
            const double lamP = zr(A1p);
            std::vector<double> sHi(ramp.size(), 1.0), sLo(ramp.size(), 1.0); sLo[0] = 0.0;
            double pHi, pLo; int gHi, gLo; pivotInfo(blend(A1p, sHi), pHi, gHi); pivotInfo(blend(A1p, sLo), pLo, gLo);
            std::printf("K22e plant (row of cell %d negated): lambda_min(Sym Z_R) = %.6e, det sign at s = 1 %d, at s = 0 in that cell %d\n", rowCell[0], lamP, gHi, gLo);
            check(lamP < 0 && gHi != gLo, "K22e", "plant: K22d's lines flag it (lambda_min < 0 and a det sign change)", lamP);
        }
    }

    // ---------------- K12 (S19a): UMFPACK equilibrates A's ROWS ----------------
    // A small production-scale block (V ~ 1e-19 m^3, lumen identity rows).
    // R is read from the numeric factorisation (do_recip honoured) and applied
    // to the kernel's OWN CSR rows; on the arrays UMFPACK was handed the
    // spread is 1 in either orientation, so that check could not fail.
    {
        Geo gp = makeMesh(12, 8, 0.3, 1.3);
        scaleGeo(gp, 12*4.5e-6, 5e-9);
        const Mesh& mp = gp.m; const int Np = mp.nCells;
        std::mt19937 rp(1912);
        const Coeffs cp = makeProdCoeffs(gp, rp, 2);
        Vec x0(5*Np, 0.0);
        for (int P = 0; P < Np; ++P) { x0[idx(P, 0)] = x0[idx(P, 2)] = 0.05*Upm(rp); }
        UmfpackLU lu; Step s; Pattern pat;
        solveStep(mp, cp, 2, x0, lu, s, stencil(mp, cp), pat);
        int recip = -1; Vec Rs;
        const int gst = lu.rowScale(Rs, recip);
        std::vector<GradRow> Gp = gaussGradRows(mp, cp); std::vector<LsqRow> Lp; Csr Ap; Vec bp; Layout lp;
        assemble(mp, cp, Gp, Lp, Ap, bp, lp, cp.isSkel);
        double lo = 0, hi = 0;
        for (int r = 0; gst == UMFPACK_OK && r < Ap.n; ++r)
        {
            const double a = rowAbsSum(Ap, r);
            const double ra = recip == 1 ? a*Rs[r] : a/Rs[r];
            lo = r == 0 ? ra : std::min(lo, ra);
            hi = r == 0 ? ra : std::max(hi, ra);
        }
        const double spread = (gst == UMFPACK_OK && lo > 0) ? hi/lo : 1e300;
        std::printf("K12 block: n %d nnz %d identity rows %d eliminated %d | A row abs-sum min %.3e max %.3e | do_recip %d | R.A row abs-sum min %.3e max %.3e | noffdiag %g | numericPeakGB %.4f\n",
                    s.n, s.nnz, s.nIdentity, s.nEliminated, s.rowSumMin, s.rowSumMax, recip, lo, hi, s.noffdiag, s.numericPeakGB);
        check(!cp.eliminateLumen && s.nIdentity > 0 && s.nEliminated == 0 && s.n == 5*Np, "K12",
              "pinned to identityRows (S19b F6): identity rows > 0, none eliminated, n = 5N", double(s.nEliminated));
        check(s.status == UMFPACK_OK, "K12", "status OK", double(s.status));
        check(spread <= 10, "K12", "row abs-sums of R.A on A's CSR rows within a factor 10", spread);
        check(s.noffdiag == 0, "K12", "NOFF_DIAG == 0", s.noffdiag);
        check(linResOf(s) <= 1e-12, "K12", "linRes <= 1e-12", linResOf(s));
        check(linResScaledOf(s) <= 1e-12, "K12", "linResScaled <= 1e-12", linResScaledOf(s));
        check(s.perturbedPivots == -1 && s.irSteps == -1 && s.mklPeakGB == -1
              && s.iparm15KB == -1 && s.iparm16KB == -1 && s.iparm17KB == -1, "K12",
              "S22: the UMFPACK step leaves the PARDISO-only figures at -1", double(s.perturbedPivots));
    }

    // ---------------- K13 (S19a): the full-size block, the fixed path only ----------------
    // 448 x 70 at production scale through the kernel's own assemble, then
    // R3 on (fsb_ctl_r3's rows), then G6's power to fail. Run ONLY when every
    // earlier check passed: a mutated kernel (the old A^T orientation above
    // all, 30 s and 2 GB) is never factored at full size.
    if (failures != 0)
    {
        check(false, "K13", "not run: an earlier check failed (no full-size factorisation of a failed kernel)", double(failures));
    }
    else
    {
        Geo gf = makeMesh(448, 70, 0.3, 1.3);
        scaleGeo(gf, 448*4.5e-6, 5e-9);
        const Mesh& mf = gf.m; const int Nf = mf.nCells;
        std::mt19937 rf(1913);
        const Coeffs cf = makeProdCoeffs(gf, rf, 14);
        Vec x0(5*Nf, 0.0);
        for (int P = 0; P < Nf; ++P)
        {
            x0[idx(P, 0)] = x0[idx(P, 2)] = 0.05*Upm(rf);
            x0[idx(P, 1)] = x0[idx(P, 3)] = 0.01*Upm(rf);
        }
        for (int variant = 0; variant < 2; ++variant)
        {
            const char* tag = variant ? "K13-R3" : "K13";
            const Coeffs cv = variant ? withR3(mf, cf) : cf;
            UmfpackLU lu; Step s; Pattern pat;
            solveStep(mf, cv, 2, x0, lu, s, stencil(mf, cv), pat);
            const double rss = maxRssGB(), tAll = s.tSym + s.tNum + s.tSolve;
            std::printf("%s block: n %d nnz %d identity rows %d eliminated %d | A row abs-sum min %.3e max %.3e | strategy %g ordering %g | lunz %.4g (estimate %.4g) | numericPeakGB %.4f (estimate %.3f) | peak RSS %.3f GB | noffdiag %g | tSym %.2f tNum %.2f tSolve %.2f s | rcond %.3g\n",
                        tag, s.n, s.nnz, s.nIdentity, s.nEliminated, s.rowSumMin, s.rowSumMax, s.strategyUsed, s.orderingUsed,
                        s.lunz, s.lunzEstimate, s.numericPeakGB, s.peakMemoryEstimateGB, rss, s.noffdiag,
                        s.tSym, s.tNum, s.tSolve, s.rcond);
            check(!cv.eliminateLumen && s.nIdentity > 0 && s.nEliminated == 0 && s.n == 5*Nf, tag,
                  "pinned to identityRows (S19b F6): identity rows > 0, none eliminated, n = 5N", double(s.nEliminated));
            check(s.status == UMFPACK_OK, tag, "factor and solve status OK", double(s.status));
            check(s.noffdiag == 0, tag, "NOFF_DIAG == 0", s.noffdiag);
            check(s.numericPeakGB > 0 && s.numericPeakGB <= 1.0, tag, "numericPeakGB <= 1 GB", s.numericPeakGB);
            check(s.numericPeakGB > 0 && rss <= 3*s.numericPeakGB && s.numericPeakGB <= 3*rss, tag,
                  "numericPeakGB within x3 of the peak RSS (ratio RSS/peak)", s.numericPeakGB > 0 ? rss/s.numericPeakGB : 0.0);
            check(tAll <= 10, tag, "factor + solve <= 10 s", tAll);
            check(linResOf(s) <= 1e-12, tag, "linRes <= 1e-12", linResOf(s));
            check(linResScaledOf(s) <= 1e-12, tag, "linResScaled <= 1e-12", linResScaledOf(s));
        }
        // G6 must fail on an inexact solution and pass on the exact one, in
        // both norms: the orthogonal solve, then x + 1e-6 max|x_class|
        // cos(t) in ONE class (U, Vs, p; lumen or skeleton) at a time.
        {
            UmfpackLU lu; Step s; Pattern pat;
            solveStep(mf, cf, 0, x0, lu, s, stencil(mf, cf), pat);
            std::vector<GradRow> Gf = gaussGradRows(mf, cf); std::vector<LsqRow> Lf; Csr Af; Vec bf; Layout lf;
            assemble(mf, cf, Gf, Lf, Af, bf, lf, cf.isSkel);
            double rn, bn, rsn, bsn;
            residualNorms(Af, s.x, bf, rn, bn); scaledResidualNorms(Af, s.x, bf, rsn, bsn);
            check(s.status == UMFPACK_OK && rn/bn <= 1e-12 && rsn/bsn <= 1e-12, "K13-G6",
                  "the exact solve: linRes and linResScaled <= 1e-12 (the larger)", std::max(rn/bn, rsn/bsn));
            const int k0[3] = {0, 2, 4}, k1[3] = {1, 3, 4};
            const char* cls[3] = {"U", "Vs", "p"};
            for (int q = 0; q < 3; ++q)
            {
                for (int skel = 0; skel < 2; ++skel)
                {
                    std::vector<int> at;
                    for (int P = 0; P < Nf; ++P)
                    {
                        if (cf.isSkel[P] != skel) continue;
                        for (int k = k0[q]; k <= k1[q]; ++k) at.push_back(idx(P, k));
                    }
                    double sc = 0; for (int i : at) sc = std::max(sc, std::fabs(s.x[i]));
                    Vec xe = s.x;
                    for (std::size_t t = 0; t < at.size(); ++t) xe[at[t]] += 1e-6*sc*std::cos(double(t));
                    residualNorms(Af, xe, bf, rn, bn); scaledResidualNorms(Af, xe, bf, rsn, bsn);
                    std::printf("K13-G6 perturb %s in %s cells by 1e-6 x max: linRes %.3e linResScaled %.3e\n",
                                cls[q], skel ? "skeleton" : "lumen", rn/bn, rsn/bsn);
                    check(rn/bn > 1e-10 && rsn/bsn > 1e-10, "K13-G6",
                          skel ? "a 1e-6 error in one skeleton class fails G6 in both norms (the smaller)"
                               : "a 1e-6 error in one lumen class fails G6 in both norms (the smaller)",
                          std::min(rn/bn, rsn/bsn));
                }
            }
        }
        // S19b F6: G6 under eliminate, on the compressed system and its
        // unknowns; there is no lumen-Vs class (Vs = U is not an unknown).
        {
            Coeffs ce = cf; ce.eliminateLumen = true;
            UmfpackLU lu; Step s; Pattern pat;
            solveStep(mf, ce, 0, x0, lu, s, stencil(mf, ce), pat);
            std::vector<GradRow> Gf = gaussGradRows(mf, ce); std::vector<LsqRow> Lf; Csr Af; Vec bf; Layout lf;
            assemble(mf, ce, Gf, Lf, Af, bf, lf, ce.isSkel);
            Vec xc(lf.n, 0.0);
            for (int i = 0; s.status == UMFPACK_OK && i < lf.nFull; ++i) if (lf.row[i] >= 0) xc[lf.row[i]] = s.x[i];
            double rn, bn, rsn, bsn;
            residualNorms(Af, xc, bf, rn, bn); scaledResidualNorms(Af, xc, bf, rsn, bsn);
            check(s.status == UMFPACK_OK && lf.n < 5*Nf && rn/bn <= 1e-12 && rsn/bsn <= 1e-12, "K13-G6e",
                  "eliminate, the exact solve: linRes and linResScaled <= 1e-12 (the larger)", std::max(rn/bn, rsn/bsn));
            const int k0[3] = {0, 2, 4}, k1[3] = {1, 3, 4};
            const char* cls[3] = {"U", "Vs", "p"};
            for (int q = 0; q < 3; ++q)
            {
                for (int skel = 0; skel < 2; ++skel)
                {
                    if (q == 1 && !skel) continue;   // no lumen-Vs unknowns under eliminate
                    std::vector<int> at;
                    for (int P = 0; P < Nf; ++P)
                    {
                        if (ce.isSkel[P] != skel) continue;
                        for (int k = k0[q]; k <= k1[q]; ++k) at.push_back(lf.row[idx(P, k)]);
                    }
                    double sc = 0; for (int i : at) sc = std::max(sc, std::fabs(xc[i]));
                    Vec xe = xc;
                    for (std::size_t t = 0; t < at.size(); ++t) xe[at[t]] += 1e-6*sc*std::cos(double(t));
                    residualNorms(Af, xe, bf, rn, bn); scaledResidualNorms(Af, xe, bf, rsn, bsn);
                    std::printf("K13-G6e perturb %s in %s cells by 1e-6 x max: linRes %.3e linResScaled %.3e\n",
                                cls[q], skel ? "skeleton" : "lumen", rn/bn, rsn/bsn);
                    check(rn/bn > 1e-10 && rsn/bsn > 1e-10, "K13-G6e",
                          skel ? "eliminate: a 1e-6 error in one skeleton class fails G6 in both norms (the smaller)"
                               : "eliminate: a 1e-6 error in one lumen class fails G6 in both norms (the smaller)",
                          std::min(rn/bn, rsn/bsn));
                }
            }
        }

        // ---------------- K14 (S19b): identityRows is S19a, byte for byte ----------------
        {
            Geo gp = makeMesh(12, 8, 0.3, 1.3);
            scaleGeo(gp, 12*4.5e-6, 5e-9);
            std::mt19937 rp(1912);
            const Coeffs cp = makeProdCoeffs(gp, rp, 2);
            Vec xp0(5*gp.m.nCells, 0.0);
            for (int P = 0; P < gp.m.nCells; ++P) { xp0[idx(P, 0)] = xp0[idx(P, 2)] = 0.05*Upm(rp); }
            struct Sys { const char* name; const Mesh* m; Coeffs c; const Vec* x0; };
            const Sys sys[3] = {{"K12", &gp.m, cp, &xp0}, {"K13", &mf, cf, &x0}, {"K13-R3", &mf, withR3(mf, cf), &x0}};
            for (const Sys& y : sys)
            {
                const Mesh& mm = *y.m; const int Nm = mm.nCells;
                std::vector<LsqRow> Ly; if (y.c.r3) lsqRows(mm, Ly);
                const std::vector<GradRow> Gy = gaussGradRows(mm, y.c);
                Csr An; Vec bn; Layout ly;
                assemble(mm, y.c, Gy, Ly, An, bn, ly, y.c.isSkel);
                bool ident = !ly.eliminate && ly.n == 5*Nm && ly.nFull == 5*Nm && ly.nEliminated == 0;
                for (int i = 0; ident && i < ly.nFull; ++i) ident = ly.row[i] == i && ly.col[i] == i;
                char what[160];
                std::snprintf(what, sizeof what, "%s: under identityRows the Layout is the identity map", y.name);
                check(ident, "K14", what, double(ly.n - 5*Nm));
                blockCoupledS19a::Csr Ao; Vec bo;
                // The S19a kernel takes its own types: copy the inputs field by field.
                blockCoupledS19a::Mesh mo;
                mo.nCells = mm.nCells; mo.V = mm.V; mo.Cx = mm.Cx; mo.Cy = mm.Cy; mo.own = mm.own; mo.nei = mm.nei;
                mo.Sx = mm.Sx; mo.Sy = mm.Sy; mo.magS = mm.magS; mo.w = mm.w; mo.ndc = mm.ndc; mo.kx = mm.kx; mo.ky = mm.ky;
                mo.bCell = mm.bCell; mo.bSx = mm.bSx; mo.bSy = mm.bSy; mo.bMagS = mm.bMagS; mo.bOpen = mm.bOpen;
                blockCoupledS19a::Coeffs co;
                for (int k = 0; k < 2; ++k) { co.dU[k] = y.c.dU[k]; co.sU[k] = y.c.sU[k]; co.dVs[k] = y.c.dVs[k]; co.sVs[k] = y.c.sVs[k]; }
                co.upU = y.c.upU; co.loU = y.c.loU; co.upVs = y.c.upVs; co.loVs = y.c.loVs;
                co.K = y.c.K; co.Kres = y.c.Kres; co.phiF = y.c.phiF; co.phiS = y.c.phiS;
                co.FelX = y.c.FelX; co.FelY = y.c.FelY; co.isSkel = y.c.isSkel;
                co.phiFf = y.c.phiFf; co.phiSf = y.c.phiSf; co.rAf = y.c.rAf; co.cEf = y.c.cEf; co.fSigE = y.c.fSigE;
                co.bPhiF = y.c.bPhiF; co.bPhiS = y.c.bPhiS; co.bRAf = y.c.bRAf; co.bCE = y.c.bCE; co.bFSigE = y.c.bFSigE;
                co.bWallFlux = y.c.bWallFlux; co.pvIC = y.c.pvIC; co.pvBC = y.c.pvBC; co.pgIC = y.c.pgIC; co.pgBC = y.c.pgBC;
                co.r3 = y.c.r3; co.nu3w = y.c.nu3w; co.bNu3w = y.c.bNu3w;
                // S27 C: S19a with C's mask. cE multiplies only El in S19a's
                // kernel (its assemble and solveStep), so cE = 0 on a face
                // with an isSkel = 0 side removes exactly C's term there.
                for (std::size_t f = 0; f < co.cEf.size(); ++f) { if (!(co.isSkel[mo.own[f]] && co.isSkel[mo.nei[f]])) { co.cEf[f] = 0.0; } }
                for (std::size_t b = 0; b < co.bCE.size(); ++b) { if (!co.isSkel[mo.bCell[b]]) { co.bCE[b] = 0.0; } }
                std::vector<blockCoupledS19a::LsqRow> Lo; if (co.r3) blockCoupledS19a::lsqRows(mo, Lo);
                blockCoupledS19a::assemble(mo, co, blockCoupledS19a::gaussGradRows(mo, co), Lo, Ao, bo);
                const bool sameA = An.n == Ao.n && An.p == Ao.p && An.i == Ao.i && An.x.size() == Ao.x.size()
                    && std::memcmp(An.x.data(), Ao.x.data(), An.x.size()*sizeof(double)) == 0;
                const bool sameB = bn.size() == bo.size() && std::memcmp(bn.data(), bo.data(), bn.size()*sizeof(double)) == 0;
                std::snprintf(what, sizeof what, "%s: CSR arrays (p, i, x) byte-identical to S19a's", y.name);
                check(sameA, "K14", what, double(An.p.empty() ? 0 : An.p.back()));
                std::snprintf(what, sizeof what, "%s: right-hand side byte-identical to S19a's", y.name);
                check(sameB, "K14", what, double(bn.size()));
                // S47 section 2.2: S19a refines its final back-substitution; refineAt does so here.
                PlantLU lu; lu.refineAt = 1; Step s; Pattern pat; solveStep(mm, y.c, 2, *y.x0, lu, s, stencil(mm, y.c), pat);
                blockCoupledS19a::UmfpackLU luo; blockCoupledS19a::Step so; blockCoupledS19a::solveStep(mo, co, 2, *y.x0, luo, so);
                const bool sameX = s.status == UMFPACK_OK && so.status == UMFPACK_OK && s.x.size() == so.x.size()
                    && std::memcmp(s.x.data(), so.x.data(), s.x.size()*sizeof(double)) == 0
                    && s.F.size() == so.F.size() && std::memcmp(s.F.data(), so.F.data(), s.F.size()*sizeof(double)) == 0;
                std::snprintf(what, sizeof what, "%s: solution x and face fluxes F byte-identical to S19a's (k = 2)", y.name);
                check(sameX, "K14", what, s.x.empty() || so.x.empty() ? 1.0 : relmax(s.x, so.x));
            }
        }

        // ---------------- K15 (S19b): the elimination is exact where it does work ----------------
        {
            // K13's block with every remapped class switched on: lumen K is
            // already 0 in only 20% of cells and upVs/loVs live on every face;
            // here the open faces of lumen cells also carry a skeleton
            // fraction, and lumen Vs starts away from U (so the expansion's
            // source shows).
            Coeffs cb = cf;
            for (std::size_t b = 0; b < mf.bCell.size(); ++b)
                if (mf.bOpen[b] && !cb.isSkel[mf.bCell[b]]) { cb.bPhiS[b] = 0.1; cb.bPhiF[b] = 0.9; }
            Vec x0e = x0;
            for (int P = 0; P < Nf; ++P)
                if (!cb.isSkel[P]) { x0e[idx(P, 2)] = 0.03*Upm(rf); x0e[idx(P, 3)] = 0.02*Upm(rf); }
            int nLumen = 0; for (int P = 0; P < Nf; ++P) nLumen += cb.isSkel[P] ? 0 : 1;
            std::vector<LsqRow> Lr; lsqRows(mf, Lr);
            for (int variant = 0; variant < 2; ++variant)
            {
                const char* tag = variant ? "K15-R3" : "K15";
                const Coeffs cI = variant ? withR3(mf, cb) : cb;
                Coeffs cE = cI; cE.eliminateLumen = true;
                // Presence, from the coefficients (not from the assembly).
                long nDrag = 0, nIface = 0, nR3 = 0, nProw = 0, nBnd = 0;
                for (int P = 0; P < Nf; ++P) if (!cI.isSkel[P] && cI.K[P]*mf.V[P] != 0) ++nDrag;
                for (std::size_t f = 0; f < mf.own.size(); ++f)
                {
                    const int o = mf.own[f], n = mf.nei[f];
                    if (cI.isSkel[o] && !cI.isSkel[n] && cI.upVs[f] != 0) ++nIface;
                    if (cI.isSkel[n] && !cI.isSkel[o] && cI.loVs[f] != 0) ++nIface;
                    if ((!cI.isSkel[o] && mf.w[f] != 0) || (!cI.isSkel[n] && mf.w[f] != 1))
                        if (cI.phiSf[f] != 0 && (mf.Sx[f] != 0 || mf.Sy[f] != 0)) ++nProw;
                    if (cI.r3 && cI.nu3w[f] != 0)
                    {
                        FaceForm F; r3FaceForm(mf, Lr, f, cI.nu3w[f], F);
                        for (std::size_t t = 0; t < F.cell.size(); ++t)
                            if (!cI.isSkel[F.cell[t]] && (F.coef[0][t] != 0 || F.coef[1][t] != 0)) ++nR3;
                    }
                }
                for (std::size_t b = 0; b < mf.bCell.size(); ++b)
                    if (mf.bOpen[b] && !cI.isSkel[mf.bCell[b]] && cI.bPhiS[b] != 0) ++nBnd;
                std::printf("%s classes: lumen drag %ld | upVs/loVs interface %ld | R3 interface %ld | p-row lumen-Vs %ld | open boundary on lumen %ld\n",
                            tag, nDrag, nIface, nR3, nProw, nBnd);
                check(nDrag > 0, tag, "class present: lumen drag (K V != 0 in lumen U rows)", double(nDrag));
                check(nIface > 0, tag, "class present: upVs/loVs across skeleton-lumen faces", double(nIface));
                if (variant) check(nR3 > 0, tag, "class present: R3 interface terms on lumen Vs", double(nR3));
                check(nProw > 0, tag, "class present: p-row lumen-Vs references", double(nProw));
                check(nBnd > 0, tag, "class present: an open boundary face on a lumen cell", double(nBnd));

                UmfpackLU luI, luE; Step sI, sE; Pattern pI, pE;
                solveStep(mf, cI, 2, x0e, luI, sI, Lr, pI);
                solveStep(mf, cE, 2, x0e, luE, sE, Lr, pE);
                std::printf("%s identityRows: n %d identity rows %d eliminated %d status %d | eliminate: n %d identity rows %d eliminated %d status %d noffdiag %g\n",
                            tag, sI.n, sI.nIdentity, sI.nEliminated, sI.status, sE.n, sE.nIdentity, sE.nEliminated, sE.status, sE.noffdiag);
                check(sI.status == UMFPACK_OK && sE.status == UMFPACK_OK, tag, "both modes factor and solve OK", double(sE.status));
                check(sI.nIdentity == nLumen && sI.nEliminated == 0 && sI.n == 5*Nf, tag,
                      "identityRows: identity rows = lumen cells, none eliminated, n = 5N", double(sI.n));
                // S30 sections 2.1, 2.9: the band keeps its Vs unknowns; lumenEliminated keeps its meaning.
                check(sE.nIdentity == 0 && sE.nEliminated == nLumen && sE.patternBand > 0
                      && sE.patternEliminated == nLumen - sE.patternBand && sE.n == 5*Nf - 2*sE.patternEliminated, tag,
                      "eliminate: no identity rows, lumenEliminated = lumen cells, n = 5N - 2 x (lumen - band)", double(sE.n));
                if (sI.status != UMFPACK_OK || sE.status != UMFPACK_OK) continue;
                const char* cls[4] = {"U", "p", "skeleton Vs", "lumen Vs (= U)"};
                for (int q = 0; q < 4; ++q)
                {
                    double d = 0, sc = 0;
                    for (int P = 0; P < Nf; ++P)
                    {
                        for (int k = 0; k < 5; ++k)
                        {
                            const bool in = q == 0 ? k < 2 : q == 1 ? k == 4
                                          : q == 2 ? (k == 2 || k == 3) && cI.isSkel[P]
                                          : (k == 2 || k == 3) && !cI.isSkel[P];
                            if (!in) continue;
                            d = std::max(d, std::fabs(sE.x[idx(P, k)] - sI.x[idx(P, k)]));
                            sc = std::max(sc, std::fabs(sI.x[idx(P, k)]));
                        }
                    }
                    char what[120];
                    std::snprintf(what, sizeof what, "eliminate = identityRows, max|d|/max|x| <= 1e-12: %s", cls[q]);
                    check(sc > 0 && d <= 1e-12*sc, tag, what, sc > 0 ? d/sc : d);
                }
                double dl = 0;
                for (int P = 0; P < Nf; ++P)
                    if (!cI.isSkel[P]) for (int k = 0; k < 2; ++k) dl = std::max(dl, std::fabs(sE.x[idx(P, 2 + k)] - sE.x[idx(P, k)]));
                check(dl == 0, tag, "eliminate: lumen Vs is expanded from U exactly", dl);
                // Both orientations of the eliminated matrix: A (the kernel's
                // own call) and A^T (batch 65's, the CSR handed over as CSC).
                check(sE.noffdiag == 0, tag, "eliminated A factors with NOFF_DIAG 0", sE.noffdiag);
                {
                    std::vector<GradRow> Ge = gaussGradRows(mf, cE); Csr Ae; Vec be; Layout le;
                    assemble(mf, cE, Ge, Lr, Ae, be, le, cE.isSkel);
                    void* sym = nullptr; void* num = nullptr;
                    double ctl[UMFPACK_CONTROL], inf[UMFPACK_INFO];
                    umfpack_di_defaults(ctl); ctl[UMFPACK_PRL] = 0;
                    int st = umfpack_di_symbolic(Ae.n, Ae.n, Ae.p.data(), Ae.i.data(), Ae.x.data(), &sym, ctl, inf);
                    if (st == UMFPACK_OK) st = umfpack_di_numeric(Ae.p.data(), Ae.i.data(), Ae.x.data(), sym, &num, ctl, inf);
                    const double noff = st == UMFPACK_OK ? inf[UMFPACK_NOFF_DIAG] : -1;
                    if (num) umfpack_di_free_numeric(&num);
                    if (sym) umfpack_di_free_symbolic(&sym);
                    std::printf("%s eliminated A^T: status %d noffdiag %g\n", tag, st, noff);
                    check(st == UMFPACK_OK && noff == 0, tag, "eliminated A^T factors with NOFF_DIAG 0", noff);
                }
            }
        }
    }

    // ---- K16: S22 without MKL (design sections 2.3, 2.5, 4) ----
    {
        const std::string missing = "/nonexistent/s22_k16/libmkl_rt.so.3";
        std::string err;
        bool loaded = true;
        {
            PardisoLU plu;
            loaded = plu.load(missing, 1, false, err);
            check(!loaded && plu.symbolicCount() == 0, "K16", "load of a missing library is refused", double(loaded));
        }
        std::printf("K16 load refusal: %s\n", err.c_str());
        check(err.find(missing) != std::string::npos, "K16", "the refusal names the path", 0.0);
        check(err.find("Set blockLinearSolver umfpack or install mkl==2026.1.0") != std::string::npos,
              "K16", "the refusal names the remedy", 0.0);
        int n = -7;
        std::string src;
        bool ok = resolveThreads(3, n, src, err);
        check(ok && n == 3 && src == "blockSolverThreads", "K16", "resolveThreads: blockSolverThreads 3 is used as given", double(n));
        ok = resolveThreads(-1, n, src, err);
        check(!ok, "K16", "resolveThreads: a negative count is refused", double(n));
        setenv("MKL_NUM_THREADS", "2", 1);
        ok = resolveThreads(0, n, src, err);
        check(ok && n == 2 && src == "MKL_NUM_THREADS", "K16", "resolveThreads: 0 reads MKL_NUM_THREADS 2", double(n));
        const char* bad[] = {"2x", "0", "-3", ""};
        for (const char* b : bad)
        {
            setenv("MKL_NUM_THREADS", b, 1);
            ok = resolveThreads(0, n, src, err);
            char what[96];
            std::snprintf(what, sizeof what, "resolveThreads: MKL_NUM_THREADS \"%s\" is refused", b);
            check(!ok, "K16", what, double(n));
        }
        unsetenv("MKL_NUM_THREADS");
        // rev. 2.1: the physical cores from a sysfs tree (written here), and
        // hardware_concurrency() only when it is unreadable.
        char tmpl[] = "/tmp/s22_k16_sysfsXXXXXX";
        const char* root = mkdtemp(tmpl);
        auto put = [&](const std::string& rel, const char* text)
        {
            const std::string path = std::string(root) + rel;
            for (std::size_t q = 1; q < path.size(); ++q)
                if (path[q] == '/') { mkdir(path.substr(0, q).c_str(), 0700); }
            FILE* f = std::fopen(path.c_str(), "w");
            if (f) { std::fputs(text, f); std::fclose(f); }
        };
        // cpus 0, 2, 3 online: (package, core) (0, 0) (0, 0) (1, 0) -> 2; cpu 1 offline, unwritten
        put("/devices/system/cpu/online", "0,2-3\n");
        put("/devices/system/cpu/cpu0/topology/physical_package_id", "0\n");
        put("/devices/system/cpu/cpu0/topology/core_id", "0\n");
        put("/devices/system/cpu/cpu2/topology/physical_package_id", "0\n");
        put("/devices/system/cpu/cpu2/topology/core_id", "0\n");
        put("/devices/system/cpu/cpu3/topology/physical_package_id", "1\n");
        put("/devices/system/cpu/cpu3/topology/core_id", "0\n");
        ok = root && resolveThreads(0, n, src, err, root);
        check(ok && n == 2 && src == "physicalCores", "K16",
              "resolveThreads: 0 without MKL_NUM_THREADS is the distinct (package, core) pairs of the online cpus", double(n));
        const int hw = int(std::thread::hardware_concurrency());
        put("/devices/system/cpu/online", "0-3\n");   // cpu1's topology is absent: unreadable
        ok = root && resolveThreads(0, n, src, err, root);
        check(hw > 0 ? (ok && n == hw && src == "hardwareConcurrency") : !ok, "K16",
              "resolveThreads: an unreadable sysfs falls back to hardware_concurrency()", double(n));
        ok = resolveThreads(0, n, src, err, "/nonexistent/s22_k16");
        check(hw > 0 ? (ok && n == hw && src == "hardwareConcurrency") : !ok, "K16",
              "resolveThreads: no sysfs falls back to hardware_concurrency()", double(n));
        const char* good = "Intel(R) oneAPI Math Kernel Library Version 2026.1-Product Build 20260301 for Intel(R) 64 architecture applications";
        check(mklVersionPinned(good), "K16", "mklVersionPinned accepts Version 2026.1-", 0.0);
        check(!mklVersionPinned("Intel(R) oneAPI Math Kernel Library Version 2026.10-Product Build"), "K16",
              "mklVersionPinned refuses 2026.10", 0.0);
        check(!mklVersionPinned("Intel(R) oneAPI Math Kernel Library Version 2025.3-Product Build"), "K16",
              "mklVersionPinned refuses 2025.3", 0.0);
        check(!mklVersionPinned(""), "K16", "mklVersionPinned refuses an empty string", 0.0);
    }

    std::printf("%s: %d failure(s)\n", failures ? "KERNEL TEST FAILED" : "KERNEL TEST PASSED", failures);
    return failures ? 1 : 0;
}
