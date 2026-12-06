// bench_pardiso_sp.cpp -- Intel oneMKL PARDISO factored in SINGLE precision, refined in DOUBLE, on an October capture
// (S47 BATCH 108, program P2; design 2026-12-05-S47 section 5, step-cost docket report 15 row 43, DECISIONS R3).
//
//   bench_pardiso_sp <prefix> <nthreads> [reps=3] [tol=1e-14] [maxit=30]
//   bench_pardiso_sp --control <nthreads>
//
// The capture is read by bench_common.h (CSC .Ap/.Ai/.Ax, .b, optional .x; the CSR once, outside any timing), as
// bench_pardiso.cpp reads it, with the same settings: mtype 11, pardisoinit, iparm[34] = 1 (zero-based), iparm[17] = -1
// (factor nnz), plus iparm[27] = 1 (1-based iparm 28: single precision; a, b and x handed to PARDISO are float).
// Per rep: phase 11, phase 22 on the float values, then x = 0, r = b and the refinement loop, its residual in DOUBLE:
//     d = solve(float factor, float(r))    (phase 33 on float arrays: one "solve")
//     x += d;  r = b - A x                  (the double CSR, every row summed as the kernel's residualNorms)
// until ||r||_2/||b||_2 <= tol, or maxit solves. Counted per rep: k = the solves to tol (the first included),
// k_accept = the solves until the kernel's accept pair held (linRes <= 1e-11 and linResScaled <= 1e-13,
// blockCoupledKernel.H staleRedoLinRes / staleRedoLinResScaled), and PARDISO's own refinement steps inside the solves
// (iparm[6], summed; iparm[7] stays pardisoinit's). Timed: phase 11, phase 22, each solve, each residual.
// --control: a 2-D convection-diffusion matrix (m = 64, n = 4096, 5-point, unsymmetric) with a known x; exit 0 only if
// the loop reaches tol and max|x - x_true|/max|x_true| <= 1e-8. It runs before the capture, so a broken program is seen
// on a system whose answer is known.
// Output: one RESULT_JSON line (bench_common.h emit), as the October programs.
#include "bench_common.h"
#include <mkl_pardiso.h>
#include <mkl_service.h>
#include <mkl_types.h>

static_assert(sizeof(MKL_INT) == sizeof(int32_t), "bench_pardiso_sp is LP64: MKL_INT must be 32-bit");

static const double acceptLinRes = 1e-11, acceptLinResScaled = 1e-13;   // the kernel's accept pair
static const double controlXerr = 1e-8;

// r = b - A x on the CSR (row order as residualNorms), and both relative norms the kernel judges by.
static void residual(const bk::Capture& c, const std::vector<double>& x, std::vector<double>& r,
                     double& linRes, double& linResScaled)
{
    double r2 = 0, b2 = 0, rs2 = 0, bs2 = 0;
    for (int k = 0; k < c.n; ++k)
    {
        double s = -c.b[size_t(k)], a = 0;
        for (int32_t j = c.Rp[size_t(k)]; j < c.Rp[size_t(k) + 1]; ++j)
        {
            s += c.Rx[size_t(j)]*x[size_t(c.Rj[size_t(j)])];
            a += std::fabs(c.Rx[size_t(j)]);
        }
        r[size_t(k)] = -s;
        const double rs = a > 0 ? s/a : s, bs = a > 0 ? c.b[size_t(k)]/a : c.b[size_t(k)];
        r2 += s*s;
        b2 += c.b[size_t(k)]*c.b[size_t(k)];
        rs2 += rs*rs;
        bs2 += bs*bs;
    }
    linRes = b2 > 0 ? std::sqrt(r2/b2) : std::sqrt(r2);
    linResScaled = bs2 > 0 ? std::sqrt(rs2/bs2) : std::sqrt(rs2);
}

static int runSp(const bk::Capture& c, int nthr, int reps, double tol, int maxit, bk::Json& j, std::vector<double>& x)
{
    const MKL_INT n = c.n, mtype = 11, maxfct = 1, mnum = 1, nrhs = 1, msglvl = 0;
    mkl_set_dynamic(0);
    mkl_set_num_threads(nthr);
    mkl_peak_mem_usage(MKL_PEAK_MEM_ENABLE);
    char ver[256] = {0};
    mkl_get_version_string(ver, int(sizeof ver));
    j.str("mkl_version", ver).integer("mkl_max_threads", mkl_get_max_threads());

    void* pt[64];
    MKL_INT iparm[64], iparmIn[64];
    std::memset(pt, 0, sizeof pt);
    for (int k = 0; k < 64; ++k) iparm[k] = 0;
    pardisoinit(pt, &mtype, iparm);
    iparm[34] = 1;   // zero-based ia/ja
    iparm[17] = -1;  // report nnz in the factors
    iparm[27] = 1;   // 1-based iparm 28: single precision
    std::memcpy(iparmIn, iparm, sizeof iparm);

    const MKL_INT* ia = reinterpret_cast<const MKL_INT*>(c.Rp.data());
    const MKL_INT* ja = reinterpret_cast<const MKL_INT*>(c.Rj.data());
    const std::vector<float> af(c.Rx.begin(), c.Rx.end());
    std::vector<float> rf(static_cast<size_t>(n)), df(static_cast<size_t>(n));
    std::vector<double> r(static_cast<size_t>(n));
    auto phase = [&](MKL_INT ph) -> MKL_INT
    {
        MKL_INT error = 0;
        pardiso(pt, &maxfct, &mnum, &mtype, &ph, &n, af.data(), ia, ja, nullptr, &nrhs, iparm, &msglvl,
                rf.data(), df.data(), &error);
        return error;
    };

    std::vector<double> tA, tF, tS, tR;
    long long factorNnz = -1, pert = -1, irInner = 0, memPeakSym = -1, memPerm = -1, memNum = -1;
    int k = -1, kAccept = -1, kMin = maxit + 1, kMax = -1;
    double linRes = NAN, linResScaled = NAN;
    std::vector<double> hist;
    MKL_INT worst = 0;
    bool live = false;
    for (int rep = 0; rep < reps && worst == 0; ++rep)
    {
        if (live) { phase(-1); std::memset(pt, 0, sizeof pt); live = false; }
        std::memcpy(iparm, iparmIn, sizeof iparm);
        double a = bk::now();
        MKL_INT e = phase(11);
        tA.push_back(bk::now() - a);
        live = true;
        if (e) { worst = e; break; }
        factorNnz = iparm[17]; memPeakSym = iparm[14]; memPerm = iparm[15];
        a = bk::now();
        e = phase(22);
        tF.push_back(bk::now() - a);
        if (e) { worst = e; break; }
        pert = iparm[13]; memNum = iparm[16];
        std::fill(x.begin(), x.end(), 0.0);
        r = c.b;
        k = kAccept = -1;
        irInner = 0;
        hist.clear();
        for (int it = 1; it <= maxit; ++it)
        {
            for (MKL_INT i = 0; i < n; ++i) rf[size_t(i)] = float(r[size_t(i)]);
            std::fill(df.begin(), df.end(), 0.0f);
            a = bk::now();
            e = phase(33);
            tS.push_back(bk::now() - a);
            if (e) { worst = e; break; }
            irInner += iparm[6];
            for (MKL_INT i = 0; i < n; ++i) x[size_t(i)] += double(df[size_t(i)]);
            a = bk::now();
            residual(c, x, r, linRes, linResScaled);
            tR.push_back(bk::now() - a);
            hist.push_back(linRes);
            if (kAccept < 0 && linRes <= acceptLinRes && linResScaled <= acceptLinResScaled) kAccept = it;
            if (linRes <= tol) { k = it; break; }
        }
        kMin = std::min(kMin, k < 0 ? maxit + 1 : k);
        kMax = std::max(kMax, k < 0 ? maxit + 1 : k);
    }
    std::vector<double> iparmOut(iparm, iparm + 64), iparmInD(iparmIn, iparmIn + 64);
    if (live) phase(-1);
    const bk::Accuracy acc = bk::accuracy(c, x);
    const bk::Stats sA = bk::stats(tA), sF = bk::stats(tF), sS = bk::stats(tS), sR = bk::stats(tR);
    const long long totPeakKB = std::max(memPeakSym, memPerm + memNum);
    std::printf("RESULT pardiso_sp %s n %d thr %d | analysis(11) med %.3f | factor(22, single) med %.3f [%.3f,%.3f] | "
                "solve(33, single) med %.4f | residual (double) med %.4f | k to %.0e: %d (reps %d..%d) | k to the accept pair: %d | "
                "inner IR steps %lld | perturbed pivots %lld | relres2 %.3e xdiff %.3e | error %d | maxrss %.3f GB\n",
                c.prefix.c_str(), int(n), nthr, sA.med, sF.med, sF.min, sF.max, sS.med, sR.med, tol, k, kMin, kMax, kAccept,
                irInner, pert, acc.relres2, acc.xdiff, int(worst), bk::maxrssBytes() / 1e9);
    j.num("tol", tol).integer("maxit", maxit)
        .stats("analysis_s", sA).stats("factor_s", sF).stats("solve_s", sS).stats("residual_s", sR)
        .integer("k_tol", k).integer("k_tol_min", kMin).integer("k_tol_max", kMax).integer("k_accept", kAccept)
        .integer("ir_steps_inner", irInner).arr("linres_history", hist)
        .num("lu_nnz", double(factorNnz)).integer("perturbed_pivots", pert)
        .num("solver_peak_bytes", totPeakKB * 1024.0).integer("mkl_peak_bytes", mkl_peak_mem_usage(MKL_PEAK_MEM))
        .num("relres2", acc.relres2).num("relresInf", acc.relresInf).num("xdiff", acc.xdiff)
        .num("linResScaled", linResScaled).boolean("accept_pair_held", kAccept > 0)
        .integer("status", worst).num("maxrss_bytes", bk::maxrssBytes())
        .arr("iparm_in", iparmInD).arr("iparm_out", iparmOut);
    return worst != 0 ? 1 : (k < 0 ? 1 : 0);
}

// 5-point convection-diffusion on an m x m grid, Dirichlet, sorted CSR; b = A x_true.
static void control(bk::Capture& c, int m)
{
    c.prefix = "control-m" + std::to_string(m);
    c.n = m*m;
    c.Rp.assign(1, 0);
    for (int iy = 0; iy < m; ++iy)
    {
        for (int ix = 0; ix < m; ++ix)
        {
            const int p = iy*m + ix;
            if (iy > 0) { c.Rj.push_back(p - m); c.Rx.push_back(-1.0); }
            if (ix > 0) { c.Rj.push_back(p - 1); c.Rx.push_back(-1.3); }
            c.Rj.push_back(p); c.Rx.push_back(4.0);
            if (ix < m - 1) { c.Rj.push_back(p + 1); c.Rx.push_back(-0.7); }
            if (iy < m - 1) { c.Rj.push_back(p + m); c.Rx.push_back(-1.0); }
            c.Rp.push_back(int32_t(c.Rj.size()));
        }
    }
    c.xs.resize(size_t(c.n));
    for (int i = 0; i < c.n; ++i) c.xs[size_t(i)] = 1.0 + 0.5*std::sin(0.37*i);
    c.b.assign(size_t(c.n), 0.0);
    for (int i = 0; i < c.n; ++i)
        for (int32_t q = c.Rp[size_t(i)]; q < c.Rp[size_t(i) + 1]; ++q) c.b[size_t(i)] += c.Rx[size_t(q)]*c.xs[size_t(c.Rj[size_t(q)])];
    c.hasXs = true;
    c.sorted = true;
}

int main(int argc, char** argv)
{
    if (argc < 3)
    {
        std::fprintf(stderr, "usage: bench_pardiso_sp <prefix> <nthreads> [reps=3] [tol=1e-14] [maxit=30]\n"
                             "       bench_pardiso_sp --control <nthreads>\n");
        return 2;
    }
    const bool isControl = std::strcmp(argv[1], "--control") == 0;
    const int nthr = std::max(1, std::atoi(argv[2]));
    const int reps = argc > 3 ? std::max(1, std::atoi(argv[3])) : (isControl ? 1 : 3);
    const double tol = argc > 4 ? std::atof(argv[4]) : 1e-14;
    const int maxit = argc > 5 ? std::max(1, std::atoi(argv[5])) : 30;
    bk::Json j;
    j.str("solver", "pardiso_sp").integer("threads", nthr).integer("reps", reps).boolean("control", isControl);
    bk::Capture c;
    if (isControl)
    {
        control(c, 64);
    }
    else
    {
        const std::string err = bk::loadCapture(argv[1], c);
        if (!err.empty())
        {
            std::fprintf(stderr, "bench_pardiso_sp: %s\n", err.c_str());
            j.str("capture", argv[1]).str("error", err);
            bk::emit(j);
            return 2;
        }
    }
    j.str("capture", c.prefix).integer("n", c.n).integer("nnz", c.Rp[size_t(c.n)]).boolean("csc_sorted", c.sorted);
    std::vector<double> x(size_t(c.n), 0.0);
    int rc = runSp(c, nthr, reps, tol, maxit, j, x);
    if (isControl)
    {
        const double xerr = bk::xdiff(c.n, x.data(), c.xs.data());
        const bool pass = rc == 0 && xerr <= controlXerr;
        j.num("control_xerr", xerr).num("control_xerr_max", controlXerr).boolean("control_pass", pass);
        std::printf("CONTROL %s: xerr %.3e (max %.0e), loop exit %d\n", pass ? "PASS" : "FAIL", xerr, controlXerr, rc);
        rc = pass ? 0 : 1;
    }
    bk::emit(j);
    return rc;
}
