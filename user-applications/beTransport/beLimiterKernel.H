/*---------------------------------------------------------------------------*\
    beLimiterKernel.H -- S39 (design 2026-11-24-S39-be-transport-strict-bounds
    rev. 2a + rev. 2b, docket 20261124-0419 report 42): the per-cell
    arithmetic of the strict local bounds on the be correction, with no
    OpenFOAM dependency so the kernel suite (beTransportKernelTest/) compiles
    and runs it on any host. beTransport::solve() gathers the fields and calls
    these functions; nothing here reads a dictionary.

    A symmetric tensor is 6 doubles in OpenFOAM's symmTensor order
    (xx xy xz yy yz zz); a tensor is 9 doubles (xx xy xz yx yy yz zx zy zz).
\*---------------------------------------------------------------------------*/

#ifndef beLimiterKernel_H
#define beLimiterKernel_H

#include <cfloat>
#include <cmath>

namespace beLimiterKernel
{

//- Bounds that no candidate has set yet: finite, so min/max with them never
//  meets an inf, and never used in arithmetic.
const double noLo = DBL_MAX;
const double noHi = -DBL_MAX;

//- (lo, hi) enclosing (lambda_min, lambda_max) of t (design sec. 1 step 4):
//  s = |t| (OpenFOAM mag), Smith's closed form on t/s, times s. Where the
//  off-diagonal part is below OpenFOAM's `small` (= DBL_EPSILON) the diagonal
//  extremes are widened by sqrt(2 p1): Weyl, |offdiag|_2 <= |offdiag|_F.
//  The zero tensor gives (0, 0) with no division.
inline void enclosure(const double* t, double& lo, double& hi)
{
    const double s = std::sqrt
    (
        t[0]*t[0] + 2.0*t[1]*t[1] + 2.0*t[2]*t[2]
      + t[3]*t[3] + 2.0*t[4]*t[4] + t[5]*t[5]
    );
    if (!(s > 0))
    {
        lo = 0;
        hi = 0;
        return;
    }
    const double xx = t[0]/s, xy = t[1]/s, xz = t[2]/s;
    const double yy = t[3]/s, yz = t[4]/s, zz = t[5]/s;
    const double p1 = xy*xy + xz*xz + yz*yz;
    if (p1 < DBL_EPSILON)
    {
        const double w = std::sqrt(2.0*p1);
        lo = (std::fmin(xx, std::fmin(yy, zz)) - w)*s;
        hi = (std::fmax(xx, std::fmax(yy, zz)) + w)*s;
        return;
    }
    const double q = (xx + yy + zz)/3.0;
    const double p = std::sqrt
    (
        ((xx - q)*(xx - q) + (yy - q)*(yy - q) + (zz - q)*(zz - q) + 2.0*p1)
       /6.0
    );
    const double bxx = (xx - q)/p, bxy = xy/p, bxz = xz/p;
    const double byy = (yy - q)/p, byz = yz/p, bzz = (zz - q)/p;
    const double detB =
        bxx*(byy*bzz - byz*byz) - bxy*(bxy*bzz - byz*bxz)
      + bxz*(bxy*byz - byy*bxz);
    const double r = std::fmin(std::fmax(detB/2.0, -1.0), 1.0);
    const double ph = std::acos(r)/3.0;
    hi = (q + 2.0*p*std::cos(ph))*s;
    lo = (q + 2.0*p*std::cos(ph + 2.0*M_PI/3.0))*s;
}


//- Widen (Lmin, Lmax) by one candidate's enclosure.
inline void include(const double* t, double& Lmin, double& Lmax)
{
    double lo, hi;
    enclosure(t, lo, hi);
    Lmin = std::fmin(Lmin, lo);
    Lmax = std::fmax(Lmax, hi);
}


//- The congruence candidate T b T^T, T = I + dt L, L = G^T with G in
//  OpenFOAM's orientation (G_kj = d_k U_j). Returns false, and leaves out
//  untouched, where det T <= 0: such a T is not a deformation and its
//  candidate is dropped (design sec. 1 step 3). Upper triangle only, so the
//  result is exactly symmetric.
inline bool congruence(const double* G, const double dt, const double* b, double* out)
{
    double T[3][3];
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            T[i][j] = (i == j ? 1.0 : 0.0) + dt*G[3*j + i];
        }
    }
    const double detT =
        T[0][0]*(T[1][1]*T[2][2] - T[1][2]*T[2][1])
      - T[0][1]*(T[1][0]*T[2][2] - T[1][2]*T[2][0])
      + T[0][2]*(T[1][0]*T[2][1] - T[1][1]*T[2][0]);
    if (!(detT > 0))
    {
        return false;
    }
    const double B[3][3] =
        {{b[0], b[1], b[2]}, {b[1], b[3], b[4]}, {b[2], b[4], b[5]}};
    double M[3][3];
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            M[i][j] = T[i][0]*B[0][j] + T[i][1]*B[1][j] + T[i][2]*B[2][j];
        }
    }
    const int I[6] = {0, 0, 0, 1, 1, 2};
    const int J[6] = {0, 1, 2, 1, 2, 2};
    for (int k = 0; k < 6; ++k)
    {
        out[k] =
            M[I[k]][0]*T[J[k]][0] + M[I[k]][1]*T[J[k]][1]
          + M[I[k]][2]*T[J[k]][2];
    }
    return true;
}


//- One cell's correction (design sec. 1 steps 2, 5, 6; rev. 2b am. 1).
//  In: beL (the upwind solve's value, overwritten with the result), c (the
//  correction rate per volume), diagRate = rDtEff + rTau (> 0: the ddt
//  diagonal per volume plus the relaxation), and (Lmin, Lmax) holding every
//  OTHER candidate (be^L of the upwind neighbours and the admitted congruence
//  candidates). be^L itself is added here, so Qp >= 0 and Qm >= 0 by
//  construction and every quotient below has denominator > numerator >= 0.
//  D = c/diagRate; alpha = 1, cut by Weyl so the eigenvalues of be^L + alpha D
//  stay inside [Lmin, Lmax]; be = be^L + alpha D only where D != 0.
//  rate = alpha c (the rate the solve applied, rev. 2b am. 3). Returns alpha;
//  active is true where D != 0.
inline double correct
(
    double* be, const double* c, const double diagRate,
    double Lmin, double Lmax, double* rate, bool& active
)
{
    double D[6];
    active = false;
    for (int k = 0; k < 6; ++k)
    {
        D[k] = c[k]/diagRate;
        active = active || D[k] != 0;
    }
    double alpha = 1.0;
    if (active)
    {
        double lL, hL, lD, hD;
        enclosure(be, lL, hL);
        enclosure(D, lD, hD);
        Lmin = std::fmin(Lmin, lL);
        Lmax = std::fmax(Lmax, hL);
        const double Qp = Lmax - hL;
        const double Qm = lL - Lmin;
        const double pp = std::fmax(hD, 0.0);
        const double pm = std::fmax(-lD, 0.0);
        if (pp > Qp)
        {
            alpha = Qp/pp;
        }
        if (pm > Qm)
        {
            alpha = std::fmin(alpha, Qm/pm);
        }
        for (int k = 0; k < 6; ++k)
        {
            be[k] += alpha*D[k];
        }
    }
    for (int k = 0; k < 6; ++k)
    {
        rate[k] = alpha*c[k];
    }
    return alpha;
}

//- Once a step (design sec. 1 step 3): per cell, the hull of its admitted
//  congruence candidates T_P b0_X T_P^T, X = P and its upwind neighbours over
//  internal faces (phi > 0: the owner is upwind of the neighbour). okT is
//  false where det T_P <= 0, and then neither candidate of P is admitted.
//  Coupled faces are the caller's (beTransport::solve).
template<class Label>
inline void congruenceBounds
(
    const Label nCells, const Label nFaces,
    const Label* own, const Label* nei, const double* phi,
    const double* G, const double* b0, const double dt,
    double* cLo, double* cHi, bool* okT
)
{
    double cand[6];
    for (Label i = 0; i < nCells; ++i)
    {
        cLo[i] = noLo;
        cHi[i] = noHi;
        okT[i] = congruence(G + 9*i, dt, b0 + 6*i, cand);
        if (okT[i])
        {
            include(cand, cLo[i], cHi[i]);
        }
    }
    for (Label f = 0; f < nFaces; ++f)
    {
        if (phi[f] == 0)
        {
            continue;
        }
        const Label tgt = phi[f] > 0 ? nei[f] : own[f];
        const Label src = phi[f] > 0 ? own[f] : nei[f];
        if (okT[tgt] && congruence(G + 9*tgt, dt, b0 + 6*src, cand))
        {
            include(cand, cLo[tgt], cHi[tgt]);
        }
    }
}


//- Per sweep: widen each cell's hull by be^L of its upwind neighbours over
//  internal faces. Reads bL only; call it before correctCells writes bL.
template<class Label>
inline void upwindBounds
(
    const Label nFaces, const Label* own, const Label* nei, const double* phi,
    const double* bL, double* Lmin, double* Lmax
)
{
    for (Label f = 0; f < nFaces; ++f)
    {
        if (phi[f] == 0)
        {
            continue;
        }
        const Label tgt = phi[f] > 0 ? nei[f] : own[f];
        const Label src = phi[f] > 0 ? own[f] : nei[f];
        include(bL + 6*src, Lmin[tgt], Lmax[tgt]);
    }
}


//- Per sweep: correct() in every cell; counts of limited (alpha < 1) and
//  active (D != 0) cells.
template<class Label>
inline void correctCells
(
    const Label n, double* be, const double* c, const double* diagRate,
    const double* Lmin, const double* Lmax, double* rate,
    Label& nLimited, Label& nActive
)
{
    nLimited = 0;
    nActive = 0;
    for (Label i = 0; i < n; ++i)
    {
        bool active = false;
        const double alpha = correct
        (
            be + 6*i, c + 6*i, diagRate[i], Lmin[i], Lmax[i], rate + 6*i,
            active
        );
        nActive += active ? 1 : 0;
        nLimited += alpha < 1 ? 1 : 0;
    }
}

} // End namespace beLimiterKernel

#endif
