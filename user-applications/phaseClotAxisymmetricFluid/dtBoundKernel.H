/*---------------------------------------------------------------------------*\
    S26: the derived dt bounds that replace the explicit-elastic wave CFL
    (dtWave) and the Kelvin-Voigt guard (dtKV) in the applied minimum.

    research/designs/2026-10-17-S26-remove-redundant-elastic-dt-bounds.md,
    rev. 2 + amendment rev. 2.1 (APPROVED by Alireza 2026-10-17, "Approve as
    designed"); docket research/investigations/20261017-0525-S26-elastic-dt-
    bound/ (numerics 01-03, 05; physics 06; red team 04, 07).

    Header-only, no OpenFOAM dependency, so that the arithmetic is tested on
    the host (scripts/check_s26_dt_bounds.py compiles a driver against it).
    Every division is behind a test of the quantity actually divided by; a
    status other than ok is a refusal the caller turns into a FatalError.

    1. elasticStabilityRate: the as-solved elastic stability bound (design
       section 2 item 2; numerics 02 row 20, 03 row 3). Per cell,
           rate = a'(r - 4)+ / (2 (1 - a' + mu') dt),
           a' = iA_S g,  mu' = iA_S phiS/dt,
       iA_S the block's pressure-projected skeleton mobility (it includes the
       Gamma_t pair's diagonal and R3's), g the pair's own diagonal per unit
       volume, r = k_true/k_used (F3). Identically 0 while r <= 4, with no
       division. Applied with the one-step lag of the network-pressure bound.

    2. bePositivityRate: the explicit be stretch's positivity requirement
       dt rate_be < 1 (numerics 05 rows 3, 8; rev. 2.1 D1):
           rate_be = max(0, -lambda_min(L^-1 X L^-T)),
           X = twoSymm(B & G) + rTau I,  B = L L^T,
       the smallest generalised eigenvalue of the pencil (X, B). G is the
       OpenFOAM velocity gradient (G_kj = d v_j / d x_k), so twoSymm(B & G)
       is beTransport::stretch's B.L^T + L.B. UNLAGGED.

    3. beAccuracyDt: the be accuracy bound (physics 06; rev. 2.1 D1(a), D2):
           dt_P = 2 eps / (2 sigma_max(G) - 2 eps rTau)
       where that denominator is > 0, and inactive otherwise. eps is the
       declared per-step tolerance on the be stress shape. UNLAGGED.
       S26.1: LOGGED ONLY (dtBeAccMax); item 5 is the applied form.

    S26.1 (research/designs/2026-10-18-S26.1-transient-transport-weighted-
    accuracy.md rev. 2 + amendment rev. 2.1, APPROVED by Alireza 2026-10-18;
    docket research/investigations/20261018-0100-S26.1-transient-accuracy/,
    numerics 01, 03, 04, 05, 07):

    4. transientRate / transientDt (F1, C1): with the content weights
       w_P = theta_P V_P and |v|_w^2 = sum w_P |v_P|^2,
           r^n = |Vs^n - Vs^(n-1)|_w / (dt^n D^n),
           D^n = max(|Vs^n|_w, |Vs^(n-1)|_w, |U^n|_w),
           dt^(n+1) <= 2 eps_C1/r^n,  eps_C1 = eps/2 (transientEpsilon).
       Inactive exactly when the numerator is 0. Otherwise D > 0 by the
       triangle inequality (|dVs| <= 2D), so r <= 2/dt^n and the bound is
       >= eps_C1 dt^n: no division by 0 and no constant. LAGGED one step.

    5. beAccuracyWeightedDt (F2): s_P = theta_P G_P |dev be_P|,
       w_P = V_P s_P^2, sigma_P = sigma_max(grad Vs^n):
           dt = eps sqrt(sum w/sum w sigma^2) = eps/sigma_w,
       inactive when sum w sigma^2 is not > 0. It is the root of
       E(dt) = eps for E(dt)^2 = sum w (dt sigma)^2/sum w (rTau >= 0 only
       lowers the true error). UNLAGGED, no state.

    6. transportDt (F3, T-local): s = theta G dev(be),
           r_a = |(Vs^n . grad) s^n|_V/|s^n|_V,  dt <= 2 eps/r_a,
       inactive when the numerator is not > 0. UNLAGGED, no state.

    7. strictBoundPresented / adjustDeltaTReplay (F4): OpenFOAM-13
       Time::adjustDeltaT (Time.C L70-96) sets N = label(T/dt + 0.99) and
       dt' = T/N if N > 0, so dt'/dt < 1 + (1 - 0.99) = 1.01 for every
       k = floor(T/dt), write and function-object action, and the bound is
       never attained. The STRICT bounds (elastic stability, be
       positivity) are presented to the minimum as dt_b/1.01, so the step
       OpenFOAM takes is < dt_b. The accuracy bounds take no margin.

    8. timeStepSetter (F4): a functionObject of type setTimeStep sets dt
       directly (setTimeStepFunctionObject.C L95), bypassing the minimum
       and the margin; the solver refuses a case that declares one.

    9. symmEigen3: the item-2 Jacobi with the eigenvectors accumulated (the
       per-write content second-moment tensor of F5).
\*---------------------------------------------------------------------------*/

#ifndef dtBoundKernel_H
#define dtBoundKernel_H

#include <cmath>
#include <string>

namespace dtBoundKernel
{

enum elasticStatus
{
    elasticOk = 0,
    elasticBadBlock = 1,        // cell 2x2 det not > 0
    elasticBadProjection = 2,   // projected mixture mobility rA not > 0
    elasticBadMobility = 3,     // iA_S not > 0 (the derivation needs alpha' > 0)
    elasticBadDenominator = 4   // 2 (1 - a' + mu') dt not > 1e-300
};


//- iA_S = i11 - aS cE/rA from the cell 2x2 block [A B; C D] and the phase
//  fractions (the cell form of the block path's projected mobility; the
//  S25 network-diffusion loop forms the same expression). Returns a status.
inline int projectedSkeletonMobility
(
    const double blkA,
    const double blkB,
    const double blkC,
    const double blkD,
    const double fracF,
    const double fracS,
    double& mobility
)
{
    mobility = 0;
    const double detBlk = blkA*blkD - blkB*blkC;
    if (!(detBlk > 0))
    {
        return elasticBadBlock;
    }
    const double j00 = blkD/detBlk;
    const double j01 = -blkB/detBlk;
    const double j10 = -blkC/detBlk;
    const double j11 = blkA/detBlk;
    const double sRow = j10*fracF + j11*fracS;
    const double cRow = fracF*j01 + fracS*j11;
    const double rMix = fracF*(j00*fracF + j01*fracS) + fracS*sRow;
    if (!(rMix > 0))
    {
        return elasticBadProjection;
    }
    mobility = j11 - sRow*cRow/rMix;
    return elasticOk;
}


//- The elastic stability rate of one cell (item 1). rate, aPrime and
//  muPrime are 0 unless r > 4. Returns a status.
inline int elasticStabilityRate
(
    const double mobility,
    const double pairDiag,
    const double fracS,
    const double dt,
    const double ratio,
    double& rate,
    double& aPrime,
    double& muPrime
)
{
    rate = 0;
    aPrime = 0;
    muPrime = 0;
    if (!(ratio > 4.0))
    {
        return elasticOk;
    }
    if (!(mobility > 0))
    {
        return elasticBadMobility;
    }
    if (!(dt > 0))
    {
        return elasticBadDenominator;
    }
    aPrime = mobility*pairDiag;
    muPrime = mobility*fracS/dt;
    const double twiceDenDt = 2.0*(1.0 - aPrime + muPrime)*dt;
    if (!(twiceDenDt > 1e-300))
    {
        return elasticBadDenominator;
    }
    rate = aPrime*(ratio - 4.0)/twiceDenDt;
    return elasticOk;
}


//- Eigenvalues of a symmetric 3x3 (xx xy xz yy yz zz), cyclic Jacobi.
//  ev[0] <= ev[1] <= ev[2]. S26.1 (item 9): when vec is not null, the
//  rotations are also accumulated, V <- V J, so column j of V (vec[3 i + j]
//  = V_ij) is the unit eigenvector of ev[j]. The rotations applied to m are
//  the same with or without vec, so the eigenvalues are bit-for-bit those
//  of the eigenvalue-only call.
inline void symmEigen3(const double s[6], double ev[3], double* vec)
{
    double m[3][3] =
    {
        {s[0], s[1], s[2]},
        {s[1], s[3], s[4]},
        {s[2], s[4], s[5]}
    };
    double v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int sweep = 0; sweep < 64; ++sweep)
    {
        const double off =
            m[0][1]*m[0][1] + m[0][2]*m[0][2] + m[1][2]*m[1][2];
        const double dia =
            m[0][0]*m[0][0] + m[1][1]*m[1][1] + m[2][2]*m[2][2];
        if (!(off > 1e-36*dia) || !(off > 0))
        {
            break;
        }
        for (int p = 0; p < 2; ++p)
        {
            for (int q = p + 1; q < 3; ++q)
            {
                const double apq = m[p][q];
                if (apq == 0)
                {
                    continue;
                }
                // t = sgn(D) 2 apq/(|D| + hypot(D, 2 apq)), D = m_qq - m_pp:
                // the tangent sgn(theta)/(|theta| + sqrt(theta^2 + 1)) of
                // theta = D/(2 apq) multiplied through by |2 apq|, so theta
                // is never formed. theta overflowed at a subnormal apq
                // (1e-310: OI-84); here the divisor is >= hypot(D, 2 apq) > 0
                // (apq != 0), no square is formed and there is no branch to
                // if-convert (solver-engineer 10: clang -O2 executed a
                // branched 0.5/theta at theta = 0). At D = 0 this turns by
                // sgn(apq) where the theta form turned by +1: same
                // eigenvalues, eigenvectors of opposite sign.
                const double D = m[q][q] - m[p][p];
                const double t =
                    (D >= 0 ? 2.0 : -2.0)*apq
                   /(std::fabs(D) + std::hypot(D, 2.0*apq));
                const double c = 1.0/std::sqrt(t*t + 1.0);
                const double sn = t*c;
                for (int k = 0; k < 3; ++k)
                {
                    const double mkp = m[k][p];
                    const double mkq = m[k][q];
                    m[k][p] = c*mkp - sn*mkq;
                    m[k][q] = sn*mkp + c*mkq;
                }
                for (int k = 0; k < 3; ++k)
                {
                    const double mpk = m[p][k];
                    const double mqk = m[q][k];
                    m[p][k] = c*mpk - sn*mqk;
                    m[q][k] = sn*mpk + c*mqk;
                }
                m[p][q] = 0;
                m[q][p] = 0;
                if (vec)
                {
                    for (int k = 0; k < 3; ++k)
                    {
                        const double vkp = v[k][p];
                        const double vkq = v[k][q];
                        v[k][p] = c*vkp - sn*vkq;
                        v[k][q] = sn*vkp + c*vkq;
                    }
                }
            }
        }
    }
    // ascending, carrying the column index (the same three compare-swaps
    // as before, so ev is unchanged)
    double a = m[0][0], b = m[1][1], c = m[2][2], t;
    int ia = 0, ib = 1, ic = 2, it;
    if (a > b) { t = a; a = b; b = t; it = ia; ia = ib; ib = it; }
    if (b > c) { t = b; b = c; c = t; it = ib; ib = ic; ic = it; }
    if (a > b) { t = a; a = b; b = t; it = ia; ia = ib; ib = it; }
    ev[0] = a;
    ev[1] = b;
    ev[2] = c;
    if (vec)
    {
        const int col[3] = {ia, ib, ic};
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                vec[3*i + j] = v[i][col[j]];
            }
        }
    }
}


//- Eigenvalues only (items 2 and 3).
inline void symmEigenvalues3(const double s[6], double ev[3])
{
    symmEigen3(s, ev, nullptr);
}


//- Largest singular value of G (row-major xx xy xz yx yy yz zx zy zz):
//  sqrt(lambda_max(G^T G)). lambda_max >= |G|_F^2/3 > 0 for G != 0, and
//  is 0 for G = 0, so the root's argument is tested, not clipped.
inline double sigmaMax3(const double g[9])
{
    double gtg[6];
    // (G^T G)_ij = sum_k G_ki G_kj
    gtg[0] = g[0]*g[0] + g[3]*g[3] + g[6]*g[6];
    gtg[1] = g[0]*g[1] + g[3]*g[4] + g[6]*g[7];
    gtg[2] = g[0]*g[2] + g[3]*g[5] + g[6]*g[8];
    gtg[3] = g[1]*g[1] + g[4]*g[4] + g[7]*g[7];
    gtg[4] = g[1]*g[2] + g[4]*g[5] + g[7]*g[8];
    gtg[5] = g[2]*g[2] + g[5]*g[5] + g[8]*g[8];
    double ev[3];
    symmEigenvalues3(gtg, ev);
    return ev[2] > 0 ? std::sqrt(ev[2]) : 0.0;
}


//- The positivity rate of the explicit be stretch (item 2). Returns false
//  when B is not SPD (a Cholesky pivot not > 0): the caller refuses.
inline bool bePositivityRate
(
    const double b[6],
    const double g[9],
    const double relaxRate,
    double& rate
)
{
    rate = 0;
    // B = L L^T
    const double l00sq = b[0];
    if (!(l00sq > 0)) { return false; }
    const double l00 = std::sqrt(l00sq);
    const double l10 = b[1]/l00;
    const double l20 = b[2]/l00;
    const double l11sq = b[3] - l10*l10;
    if (!(l11sq > 0)) { return false; }
    const double l11 = std::sqrt(l11sq);
    const double l21 = (b[4] - l20*l10)/l11;
    const double l22sq = b[5] - l20*l20 - l21*l21;
    if (!(l22sq > 0)) { return false; }
    const double l22 = std::sqrt(l22sq);

    // P = B & G (full), X = P + P^T + relaxRate I
    const double bf[3][3] =
    {
        {b[0], b[1], b[2]},
        {b[1], b[3], b[4]},
        {b[2], b[4], b[5]}
    };
    double x[3][3];
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            x[i][j] =
                bf[i][0]*g[0*3 + j] + bf[i][1]*g[1*3 + j]
              + bf[i][2]*g[2*3 + j];
        }
    }
    double xs[3][3];
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            xs[i][j] = x[i][j] + x[j][i] + (i == j ? relaxRate : 0.0);
        }
    }

    // W = L^-1 X (forward substitution, column by column)
    double w[3][3];
    for (int j = 0; j < 3; ++j)
    {
        w[0][j] = xs[0][j]/l00;
        w[1][j] = (xs[1][j] - l10*w[0][j])/l11;
        w[2][j] = (xs[2][j] - l20*w[0][j] - l21*w[1][j])/l22;
    }
    // Y = W L^-T = (L^-1 W^T)^T
    double y[3][3];
    for (int j = 0; j < 3; ++j)
    {
        // column j of L^-1 W^T is L^-1 applied to row j of W
        const double r0 = w[j][0]/l00;
        const double r1 = (w[j][1] - l10*r0)/l11;
        const double r2 = (w[j][2] - l20*r0 - l21*r1)/l22;
        y[j][0] = r0;
        y[j][1] = r1;
        y[j][2] = r2;
    }
    const double ys[6] =
    {
        y[0][0],
        0.5*(y[0][1] + y[1][0]),
        0.5*(y[0][2] + y[2][0]),
        y[1][1],
        0.5*(y[1][2] + y[2][1]),
        y[2][2]
    };
    double ev[3];
    symmEigenvalues3(ys, ev);
    rate = ev[0] < 0 ? -ev[0] : 0.0;
    return true;
}


//- The be accuracy bound of one cell (item 3): true and dt when active,
//  false (dt untouched) when 2 sigma - 2 eps rTau is not > 2 eps 1e-300,
//  i.e. when the cell's bound would exceed 1e300 (the house's `great`,
//  no limit).
inline bool beAccuracyDt
(
    const double twoSigma,
    const double relaxRate,
    const double eps,
    double& dt
)
{
    const double twoEps = 2.0*eps;
    const double den = twoSigma - twoEps*relaxRate;
    if (!(den > twoEps*1e-300))
    {
        return false;
    }
    dt = twoEps/den;
    return true;
}

// ---- S26.1 (design 2026-10-18-S26.1 rev. 2 + rev. 2.1) -------------------

enum transientStatus
{
    transientOk = 0,
    transientBadDenominator = 5     // numerator > 0 but D or dt not > 0
                                    // (S41: or dPeak < D)
};


//- F1: eps_C1 = eps/2 (design section 2 F1; numerics 05: while C1 binds
//  the centroid error per distance travelled lies in [eps_C1, 2 eps_C1]).
inline double transientEpsilon(const double eps)
{
    return 0.5*eps;
}


//- F1 (item 4): the content-weighted relative rate of Vs over step n.
//  denominator = D^n is formed always (it is a max, no division) and
//  logged; rate = 0 (inactive) when the numerator is not > 0, and D is then
//  not divided by. A numerator > 0 with D or dt not > 0 contradicts the
//  triangle inequality |dVs|_w <= |Vs^n|_w + |Vs^(n-1)|_w <= 2D: the status
//  is a refusal the caller turns into a FatalError. num/D is <= 2 (to
//  rounding), so the quotient cannot overflow before the division by dt.
inline int transientRate
(
    const double numerator,
    const double normNew,
    const double normOld,
    const double normU,
    const double dt,
    double& rate,
    double& denominator
)
{
    rate = 0;
    denominator = std::fmax(normNew, std::fmax(normOld, normU));
    if (!(numerator > 0))
    {
        return transientOk;
    }
    if (!(denominator > 0) || !(dt > 0))
    {
        return transientBadDenominator;
    }
    rate = (numerator/denominator)/dt;
    return transientOk;
}


//- S41 (design 2026-11-27-S41 rev. 2.1, section 3): the two-part rate
//  max(num/dPeak, f2/D)/dt -- the total change num against the run's peak
//  speed dPeak = max over steps of D, and the coherent change f2 = |sum w
//  dVs|/sqrt(sum w) <= num against the current speed D. rate = 0 (inactive)
//  when num is not > 0. With num > 0 the status is a refusal unless D > 0,
//  dPeak >= D and dt > 0, all tested before any division. Then f2 <= num and
//  dPeak >= D give rate <= transientRate's num/(D dt), equal (bitwise) iff
//  dPeak = D: S41 never tightens the step on the same inputs.
inline int transientRateTwoPart
(
    const double num,
    const double f2,
    const double D,
    const double dPeak,
    const double dt,
    double& rate
)
{
    rate = 0;
    if (!(num > 0))
    {
        return transientOk;
    }
    if (!(D > 0) || !(dPeak >= D) || !(dt > 0))
    {
        return transientBadDenominator;
    }
    rate = std::fmax(num/dPeak, f2/D)/dt;
    return transientOk;
}


//- F1: the bound of the lagged rate, dt <= 2 eps_C1/rate. True and dt
//  when active; false (dt untouched) when the rate is not > 2 eps_C1 1e-300,
//  i.e. the bound would exceed 1e300 (no limit), as beAccuracyDt.
inline bool transientDt(const double rate, const double epsC1, double& dt)
{
    const double twoEps = 2.0*epsC1;
    if (!(rate > twoEps*1e-300))
    {
        return false;
    }
    dt = twoEps/rate;
    return true;
}


//- F2 (item 5): the content-weighted be accuracy bound from the two sums.
//  sigmaW = sqrt(sum w sigma^2/sum w) (<= max sigma: no overflow) is set
//  whenever sum w > 0; the bound is active when sigmaW > eps 1e-300.
inline bool beAccuracyWeightedDt
(
    const double sumW,
    const double sumWSigma2,
    const double eps,
    double& dt,
    double& sigmaW
)
{
    sigmaW = 0;
    if (!(sumW > 0))
    {
        return false;
    }
    sigmaW = std::sqrt(sumWSigma2/sumW);
    if (!(sumWSigma2 > 0) || !(sigmaW > eps*1e-300))
    {
        return false;
    }
    dt = eps/sigmaW;
    return true;
}


//- F3 (item 6): the transport rate r_a = sqrt(sum V |(Vs.grad)s|^2)/
//  sqrt(sum V |s|^2) and its bound dt <= 2 eps/r_a. rate is 0 and false is
//  returned when the numerator is not > 0; a numerator > 0 implies s != 0
//  somewhere, and the divisor sqrt(sum V |s|^2) is tested itself.
inline bool transportDt
(
    const double sumAdvection2,
    const double sumContent2,
    const double eps,
    double& dt,
    double& rate
)
{
    rate = 0;
    if (!(sumAdvection2 > 0))
    {
        return false;
    }
    const double normS = std::sqrt(sumContent2);
    if (!(normS > 0))
    {
        return false;
    }
    rate = std::sqrt(sumAdvection2)/normS;
    const double twoEps = 2.0*eps;
    if (!(rate > twoEps*1e-300))
    {
        return false;
    }
    dt = twoEps/rate;
    return true;
}


//- F4 (item 7): the literal of OpenFOAM-13 Time::adjustDeltaT
//  (`label(nSteps + 0.99)`, Time.C L88) and the supremum of dt'/dt it
//  implies, 1 + (1 - 0.99).
const double adjustDeltaTRoundUp = 0.99;
const double strictBoundMargin = 1.01;


//- F4: the strict bound as presented to the minimum.
inline double strictBoundPresented(const double dtBound)
{
    return dtBound/strictBoundMargin;
}


//- F4: OpenFOAM-13 Time::adjustDeltaT replayed (Time.C L70-96): T the time
//  to the next write or function-object action (>= 0), dt the step foamRun
//  proposes. labelMax is the 32-bit label's.
inline double adjustDeltaTReplay(const double timeToNextAction, const double dt)
{
    if (!(dt > 0))
    {
        return dt;
    }
    const double nSteps = timeToNextAction/dt;
    if (nSteps < 2147483647.0)
    {
        const long long nStepsToNextAction =
            static_cast<long long>(nSteps + adjustDeltaTRoundUp);
        if (nStepsToNextAction > 0)
        {
            return timeToNextAction/double(nStepsToNextAction);
        }
    }
    return dt;
}


//- F4 (item 8): a functionObject type that sets dt directly.
inline bool timeStepSetter(const std::string& functionObjectType)
{
    return functionObjectType == "setTimeStep";
}


//- S27 D (research/designs/2026-10-20-S27-ghost-network.md rev. 2 +
//  amendment 2.1, APPROVED by Alireza 2026-10-20, section 3 D and R2; docket
//  research/investigations/20261020-0606-20261019-b86-l23-session1/, red
//  team 04 finding 3, re-check 05 C1): the S25 network-diffusion bound's
//  slope is the a-derivative of the force it bounds. The applied network
//  pressure is wPi [max(p, 0) + iS min(p, 0)] (networkPressureDamaged(),
//  .C "max(p, zero) + intactShare()*min(p, zero) + qByS"; qByS has no
//  a-slope: frozenPressureShare(qP, S, false)), with p = 0 exactly at
//  a = phi0, p > 0 above it (packing: the shipped presence weight, debris
//  resists packing) and p < 0 below it (tension: intact-weighted). wPi and
//  iS do not depend on a, so the slope is wPi dp/da on the packing branch
//  (a >= phi0, the larger one-sided slope at the kink) and wPi dp/da iS on
//  the tension branch. iS = 1 gives the shipped slope bit for bit.
inline double appliedNetworkSlope
(
    const double wPi, const double dpda, const double a, const double phi0,
    const double iS
)
{
    return wPi*dpda*(a >= phi0 ? 1.0 : iS);
}


//- S28 D-torn (research/designs/2026-10-21-S28-torn-bound.md rev. 2 +
//  amendment 2.1, APPROVED by Alireza 2026-10-21, section 3 and R1/R2/R6;
//  docket research/investigations/20261021-0504-20261020-b86-l23-session2/,
//  numerics 12 "the discrete form", re-check 13 changes 1-2). The per-cell
//  face data of the torn-face factor, over the INTERNAL faces only (the
//  bound's maxDC is internal-only, R6; boundary torn faces are an inherited
//  blind spot). A face is torn iff it has a T side, torn[o] || torn[n], the
//  test correctTornFaces() applies; its packing scale is correctTornFaces'
//  own sf = min(sX[o], sX[n]) in Foam::min's form (s1 < s2 ? s1 : s2), on
//  the torn set and sX that tornNetworkCells() returns -- the caller passes
//  that function's outputs; nothing here re-derives s_X. Out, per cell:
//  anyTorn (the cell has a torn face), anyUntorn (it has an untorn face)
//  and maxTornSf (the maximum of sf over its torn faces; 0 where anyTorn is
//  false, and then never read).
template<class LabelList, class BoolList, class ScalarList, class FlagOut,
         class ScalarOut>
inline void tornFaceAggregates
(
    const long nCells, const long nInternalFaces,
    const LabelList& own, const LabelList& nei,
    const BoolList& torn, const ScalarList& sX,
    FlagOut& anyTorn, FlagOut& anyUntorn, ScalarOut& maxTornSf
)
{
    for (long c = 0; c < nCells; ++c)
    {
        anyTorn[c] = false;
        anyUntorn[c] = false;
        maxTornSf[c] = 0.0;
    }
    for (long f = 0; f < nInternalFaces; ++f)
    {
        const long fo = own[f];
        const long fn = nei[f];
        const bool faceTorn = torn[fo] || torn[fn];
        if (!faceTorn)
        {
            anyUntorn[fo] = true;
            anyUntorn[fn] = true;
            continue;
        }
        const double sfF = sX[fo] < sX[fn] ? sX[fo] : sX[fn];
        const long side[2] = {fo, fn};
        for (int k = 0; k < 2; ++k)
        {
            const long c = side[k];
            if (!anyTorn[c] || sfF > maxTornSf[c])
            {
                maxTornSf[c] = sfF;
            }
            anyTorn[c] = true;
        }
    }
}


//- S28 D-torn: the factor fac_P on the S25 bound's per-cell rate,
//  rate_P x fac_P, with fac_P = max over the faces f of P of phi_f, where
//  phi_f = 1 on an untorn face and phi_f = sf_f (sC_P/sA_P) on a torn face
//  (amendment R1). sA is the applied slope (appliedNetworkSlope, the slope
//  the rate carries) and sC the compressive one: a torn face's force is
//  -sf dc (Pn - Pt)|S|/rho with Pn - Pt = wPi max(p, 0) (correctTornFaces
//  removes the tension branch; qByS has no a-slope), i.e. the applied slope
//  with iS -> 0. So sC/sA is 1 on the packing branch (a >= phi0, x/x = 1
//  exactly) and 0 on the tension branch (a torn cell below phi0 drops out).
//  A cell with no torn face returns 1.0 bit for bit (the S27 rate). The
//  maximum over the torn faces of sf_f r equals (max_f sf_f) r since r >= 0
//  (rounding is monotone). The denominator sA is guarded on its own: the
//  caller's population (slope > 0, the sibling netDiff skip) never reaches
//  here with sA <= 0, and the division runs by sA or 1 (FOAM_SIGFPE traps a
//  division by 0 even when its result is discarded).
inline double tornBoundFactor
(
    const bool anyTorn, const bool anyUntorn, const double maxTornSf,
    const double wPi, const double dpda, const double a, const double phi0,
    const double iS
)
{
    if (!anyTorn)
    {
        return 1.0;
    }
    const double sA = appliedNetworkSlope(wPi, dpda, a, phi0, iS);
    const double sC = appliedNetworkSlope(wPi, dpda, a, phi0, 0.0);
    const bool hasSA = sA > 0;
    const double rSC = sC/(hasSA ? sA : 1.0);
    const double phiTorn = maxTornSf*rSC;
    return anyUntorn ? (phiTorn > 1.0 ? phiTorn : 1.0) : phiTorn;
}


//- S28 R7: the torn-face factor is defined for the weights whose applied
//  slope is appliedNetworkSlope (networkPresence, depositedOccupancy). The
//  contentRatio branch replaces the slope (contentRatioSlope), so sC/sA is
//  undefined there: the solver REFUSES contentRatio wherever the torn set
//  is not empty on the bound's path (already refused with blockCoupled at
//  construction, S19 section 2; this is the bound's own refusal).
inline bool tornBoundRefusesWeight(const std::string& networkPressureWeight)
{
    return networkPressureWeight == "contentRatio";
}


//- S28 R5 (the in-vivo restart probes): the log-only tornMaxDeltaA, the
//  maximum over the cells with in[i] of |now[i] - prev[i]|, and the cell
//  where it occurs (the first, in cell order, on a tie). Returns -1 with
//  maxOut = -1 when no cell is in the set. No division; the one subtraction
//  is of two network-pressure arguments a = phi0 + theta - thetaNetRef, all
//  three contents in [0, 1], so it cannot overflow.
template<class BoolList, class ScalarList>
inline long tornMaxAbsDelta
(
    const long n, const BoolList& in, const ScalarList& now,
    const ScalarList& prev, double& maxOut
)
{
    long cellOut = -1;
    maxOut = -1.0;
    for (long i = 0; i < n; ++i)
    {
        if (!in[i])
        {
            continue;
        }
        const double dA = std::fabs(now[i] - prev[i]);
        if (cellOut < 0 || dA > maxOut)
        {
            maxOut = dA;
            cellOut = i;
        }
    }
    return cellOut;
}


//- S28 amendment 2.3 (the torn-set churn, LOG-ONLY; design
//  research/designs/2026-10-21-S28-torn-bound.md, docket
//  research/investigations/20261021-0504-20261020-b86-l23-session2/,
//  numerics 21 Q4): whether the torn set kept from the previous call is
//  T(n - 1) of THIS step. It is iff it was stored at time index
//  timeIndex - 1 and over the same number of cells. After construction
//  (a start or a restart) the stored index is -1 and the set empty, so the
//  first step reads "undefined"; so does a skipped or repeated index.
template<class Label>
inline bool tornPrevDefined
(
    const Label prevIndex, const Label timeIndex, const Label prevSize,
    const Label nCells
)
{
    return prevIndex == timeIndex - 1 && prevSize == nCells;
}


//- S28 amendment 2.3: the churn of the torn set between T(n - 1) = wasT and
//  T(n) = isT over cells [0, nCells), GROSS counts:
//      exits   = |T(n - 1) \ T(n)|,  entries = |T(n) \ T(n - 1)|,
//      exitMaxDtRatio = deltaT max over the exiting cells of rateNow / 0.2,
//  rateNow being THIS step's per-cell S25 bound rate, rate x fac with the
//  torn factor of T(n) (the operator applied at this step), and 0 on a cell
//  the bound skips (no network term there, no limit to run past). 0.2 is
//  the bound's own constant (maxDeltaT: dt <= 0.2/rate), so the ratio is
//  how far this step's dt ran past an exiting cell's own limit; it is 0
//  when no cell exits. With prevDefined false all three are -1 (the log's
//  "undefined"). Pure: it reads wasT and stores nothing; no division but by
//  the constant 0.2.
template<class BoolList, class ScalarList, class Label>
inline void tornChurn
(
    const Label nCells, const bool prevDefined, const BoolList& wasT,
    const BoolList& isT, const ScalarList& rateNow, const double deltaT,
    Label& exits, Label& entries, double& exitMaxDtRatio
)
{
    if (!prevDefined)
    {
        exits = Label(-1);
        entries = Label(-1);
        exitMaxDtRatio = -1.0;
        return;
    }
    Label nOut = 0;
    Label nIn = 0;
    double exitRateMax = 0.0;
    for (Label c = 0; c < nCells; ++c)
    {
        const bool leaves = wasT[c] && !isT[c];
        const bool joins = isT[c] && !wasT[c];
        nOut += leaves ? 1 : 0;
        nIn += joins ? 1 : 0;
        if (leaves && rateNow[c] > exitRateMax)
        {
            exitRateMax = rateNow[c];
        }
    }
    exits = nOut;
    entries = nIn;
    exitMaxDtRatio = deltaT*exitRateMax/0.2;
}


//- S27 E (design section 3 E, amendment R4b): the PHASE_CLOT_DT ratio
//  num/den where den > 0, and -1 (the log's "not defined") where den <= 0,
//  e.g. ref/theta in a lumen cell with theta = thetaC + thetaH = 0 (5900 of
//  76330 cells at W_281 20 ms, re-check 05). The denominator is guarded, not
//  the quotient: the division runs UNCONDITIONALLY by den or by 1, then the
//  guard selects (the networkPressureKernel::totalStretch form; FOAM_SIGFPE
//  traps a division by 0 even when its result is discarded).
inline double logRatioOrNone(const double num, const double den)
{
    const bool has = den > 0;
    const double d = has ? den : 1.0;
    const double v = num/d;
    return has ? v : -1.0;
}


//- S27 E (CE ruling R-E2, 2026-10-20): minBoundRefTheta =
//  theta > 0 ? (ref < theta 1e300 ? ref/theta : 1e300) : -1. theta =
//  thetaC + thetaH <= phi0 < 1, so theta 1e300 cannot overflow, and a
//  denormal theta times 1e300 is normal: ref/theta is formed only where it
//  is below 1e300, and every divisor is the guarded theta or 1 (the
//  division runs unconditionally, then the guards select).
inline double refThetaRatio(const double ref, const double theta)
{
    const bool has = theta > 0;
    const double t = has ? theta : 1.0;
    const bool fits = ref < t*1e300;
    const double d = fits ? t : 1.0;
    const double v = ref/d;
    return has ? (fits ? v : 1e300) : -1.0;
}


//- S27 E (R-E1): the index of the largest term of v[0..n), the first one
//  on a tie, or -1 where no term is > 0 (no cell carries the bound).
template<class Container>
inline long argmaxPositive(const Container& v, const long n)
{
    long cell = -1;
    double best = 0;
    for (long i = 0; i < n; ++i)
    {
        if (v[i] > best)
        {
            best = v[i];
            cell = i;
        }
    }
    return cell;
}


//- S27 E (R-E1): the cell of the step's binding bound. binder indexes
//  PHASE_CLOT_DT's applied limits in their order: 0 fluidCo, 1 elastic,
//  2 be, 3 beAccuracy, 4 transient, 5 transport, 6 carrier, 7 netDiff,
//  8 max, 9 growth; cells[k] is bound k's argmax cell (-1: none). dtMax,
//  dtGrowth and writeAlign have no cell: -1.
template<class Label>
inline Label minBoundCell
(
    const int binder, const bool writeAlign, const Label cells[10]
)
{
    if (writeAlign || binder < 0 || binder > 7)
    {
        return Label(-1);
    }
    return cells[binder];
}

} // End namespace dtBoundKernel

#endif
