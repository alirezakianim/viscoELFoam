/*---------------------------------------------------------------------------*\
    networkPressureKernel.H -- the convexExcess network pressure's per-cell
    arithmetic that S18 C (R2b) added, as OpenFOAM-free inline functions, so
    the solver and an executable FP-trapping test run the SAME expressions.

    research/designs/2026-09-29-S18-no-frozen-pressure-content-weight-network-
    viscosity.md, rev. 10, section 2 C; fix round 25d (docket
    research/investigations/20261001-1800-run023222-s18-step1-sigfpe/):
    batch 60's em76 died of SIGFPE on step 1 because the dt bound divided by
    thetaNetRef in lumen cells (thetaNetRef = 0). Every division here is
    guarded BY CONSTRUCTION, by the zero set of the weight it serves:

    - the content weight w = theta/ref is defined where ref > 0; where
      ref = 0 no network was deposited, networkPresence() = 0 and the force
      presence w p is IDENTICALLY 0 for every theta, so w and every
      derivative of presence w p are exactly 0 there. Returning 0 is the
      value of the force's derivative, not a clamp of a large one.
    - the convexExcess pressure divides by a (pm - a), the denominator of
      the dt bound's dp/da since S10; the solver's checkNetworkArgument()
      refuses any a outside (0, pm).

    THE GUARD MUST NOT BE A TERNARY AROUND THE DIVISION ALONE. Without
    trapping-math semantics an optimiser may evaluate both arms of
    `ref > 0 ? theta/ref : 0` and select (clang -O2 does by default; the FP-
    trap test caught it), so the division runs at ref = 0 even though its
    result is discarded. (gcc's default -ftrapping-math, the VM's compiler,
    forbids that; the test is compiled with clang's equivalent,
    -ffp-exception-behavior=maytrap.) Each guarded division here divides,
    UNCONDITIONALLY, by a denominator that is never 0 -- the guarded value,
    or 1 where the guard fails -- and only then does the guard select.

    Tested by scripts/s18_fpe_kernel_test.cpp with FP traps enabled.
\*---------------------------------------------------------------------------*/

#ifndef networkPressureKernel_H
#define networkPressureKernel_H

#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

namespace networkPressureKernel
{

//- p(a) of the convexExcess law, per unit (coefficient gD G): Kn (pm - phi0)
//  (a - phi0)/(a (pm - a)) -- networkPressure()'s expression, cellwise.
inline double convexExcessPressure
(
    const double Kn, const double pm, const double phi0, const double a
)
{
    return Kn*(pm - phi0)*(a - phi0)/(a*(pm - a));
}


//- S34 D1 (design 2026-11-19-S34 section 2.2; sources 115 eq.35, 116
//  eq.23): the phase field degrades the TENSILE branch only. pD is today's
//  degraded pressure (gD G), pU the same expression at Dg = 0 (gU G); the
//  sign of either is the sign of a - phi0, so the packing branch is pU and
//  the tension branch pD bit for bit, and both are 0 at a = phi0.
inline double tensionDegradedPressure(const double pU, const double pD)
{
    // std::max/min, not fmax/fmin: a NaN propagates, it is not hidden.
    return std::max(pU, 0.0) + std::min(pD, 0.0);
}


//- S34 D1: the degradation factor of the packing slope dp/da, by the same
//  branch: undegraded (gU) where a >= phi0, gD in tension.
inline double packingSlopeDegradation
(
    const double a, const double phi0, const double gD, const double gU
)
{
    return a >= phi0 ? gU : gD;
}


//- S18 C (R2b): the content weight theta/ref, 0 where ref = 0 (no network
//  deposited: the force presence w p is identically 0 there).
inline double contentRatio(const double theta, const double ref)
{
    const bool has = ref > 0;
    const double r = has ? ref : 1.0;
    const double q = theta/r;
    return has ? q : 0.0;
}


//- S18 C (R2b): d(w p)/da with w = theta/ref and da = dtheta, i.e.
//  (theta/ref) dp/da + p/ref (numerics 10's "w dp + p dw"). Exactly 0 where
//  ref = 0: there w p = 0 identically (see the header). The dt bound and the
//  anti-restoring (S < 0) watch both take it, each times its presence.
inline double contentRatioSlope
(
    const double theta, const double ref, const double dpda, const double pa
)
{
    const bool has = ref > 0;
    const double r = has ? ref : 1.0;
    const double v = (theta/r)*dpda + pa/r;
    return has ? v : 0.0;
}


//- S18 F: source 32's TOTAL stretch at a damage event, (ref/theta)^(1/3)
//  lambda1 with lambda1 = sqrt(b1) (04's convention); -1 where theta <= 0
//  (no content to stretch: the log's "not defined" value).
inline double totalStretch(const double ref, const double theta, const double b1)
{
    const bool has = theta > 0;
    const double t = has ? theta : 1.0;
    const double v = std::cbrt(ref/t)*std::sqrt(b1);
    return has ? v : -1.0;
}


//- S23 section 2.1 / S44 R3: the volumetric override, isSkel and ref >= Rc
//  theta (a product: no division). The rupture loop evaluates it FIRST and
//  reads no stress there (design 2026-12-01-S44 rev. 1 section 3, R3).
inline bool volumetricTear
(
    const bool isSkel, const double ref, const double theta, const double Rc
)
{
    return isSkel && ref >= Rc*theta;
}


//- S33 2.1 (design 2026-11-18-S33-fixes-release rev. 4) and S44 (design
//  2026-12-01-S44 rev. 1 section 3, R1-R4): THE TEAR LAW, one call for both
//  the damage target and the stretch-tear test of
//  ruptureOverstretchedNetwork(), so the two cannot read different measures.
//  R3: the volumetric override (volumetricTear) is evaluated first; where it
//  fires d* = 1 and nothing else is read. R1: elsewhere a skeleton cell tears
//  iff sigE >= sc (the network's largest stress per fibre with packing
//  relief only, skeletonLawKernel::tensileState, at the critical stress sc
//  = f(lc)): no inverse, no division. R2: for f(lf) = sigLf < sigE < sc the
//  ramp d* = 1 - exp(-(L - lf)/(2 dlf)) on L = f^-1(sigE), the caller's
//  stretchOf(sigE) (a bracketed solve on [lf, lc], called only here), and L
//  is returned (-1 where the ramp did not run). R4: in a present cell that
//  is not skeleton the content is not real (ref/theta is a quotient of two
//  near-zero fields) and the law reads the isochoric sqrt(b1), unchanged.
//  sigE is read only in a present skeleton cell outside the override.
struct TearLaw
{
    double dsLaw;       //- d*_law: 0, the progressive value, or 1
    bool stretchTear;   //- the stretch criterion reached (sc, or lc)
    bool volTear;       //- the volumetric override fired
    double L;           //- the ramp's L = f^-1(sigE); -1 elsewhere
};

template<class StretchOf>
inline TearLaw tearLaw
(
    const bool present, const bool isSkel,
    const double ref, const double theta, const double b1,
    const double sigE, const double sc, const double sigLf,
    const StretchOf& stretchOf,
    const double lc, const double lf, const double dlf, const double Rc
)
{
    TearLaw t = {0.0, false, false, -1.0};
    if (!present)
    {
        return t;
    }
    t.volTear = volumetricTear(isSkel, ref, theta, Rc);
    if (t.volTear)
    {
        t.dsLaw = 1.0;
        return t;
    }
    if (isSkel)
    {
        if (sigE >= sc)
        {
            t.stretchTear = true;
        }
        else if (sigE > sigLf)
        {
            t.L = stretchOf(sigE);
            t.dsLaw = 1.0 - std::exp(-(t.L - lf)/(2.0*dlf));
        }
    }
    else
    {
        const double l1 = std::sqrt(b1);
        if (l1 >= lc)
        {
            t.stretchTear = true;
        }
        else if (l1 > lf)
        {
            t.dsLaw = 1.0 - std::exp(-(l1 - lf)/(2.0*dlf));
        }
    }
    if (t.stretchTear)
    {
        t.dsLaw = 1.0;
    }
    return t;
}


//- S46 stage 2 (design 2026-12-06-S46-stage2 rev. 2 section 4.3; T/DECISIONS
//  D6): THE TEAR LAW under tearStretchMeasure `total`. In a present skeleton
//  cell outside the override the measure is the caller's lT = cbrt(phi0/a)
//  sqrt(b1) (J_a = phi0/a, skeletonLawKernel's own): a tear iff lT >= lc,
//  the ramp d* = 1 - exp(-(lT - lf)/(2 dlf)) with L = lT for lf < lT < lc,
//  no packing relief (cJ is the compaction effect). R3 (the override first)
//  and R4 (a present non-skeleton cell, sqrt(b1)) are tearLaw's own branches,
//  which read no stress: tearLaw is called there with no stress at all.
inline TearLaw tearLawTotal
(
    const bool present, const bool isSkel,
    const double ref, const double theta, const double b1,
    const double lT,
    const double lc, const double lf, const double dlf, const double Rc
)
{
    if (!present || !isSkel || volumetricTear(isSkel, ref, theta, Rc))
    {
        return tearLaw
        (
            present, isSkel, ref, theta, b1, 0.0, 0.0, 0.0,
            [](const double) { return -1.0; }, lc, lf, dlf, Rc
        );
    }
    TearLaw tt = {0.0, false, false, -1.0};
    if (lT >= lc)
    {
        tt.stretchTear = true;
        tt.dsLaw = 1.0;
    }
    else if (lT > lf)
    {
        tt.L = lT;
        tt.dsLaw = 1.0 - std::exp(-(lT - lf)/(2.0*dlf));
    }
    return tt;
}


//- S33 2.1 (Alireza's ruling D2): the reference reset. Where the cell holds
//  no intact content after this step's partition rewrite (pI == 0) and its
//  reference is at or above its content (a dilated cell), ref <- theta at
//  the emptying (pIOld > 0: a tear that emptied it, or the D74 emptying
//  without a damage increase) and at a volumetric firing (S23 A1, verbatim).
//  A compacted torn cell (ref < theta) keeps its reference.
inline bool referenceResets
(
    const bool volTear, const double pIOld, const double pI,
    const double ref, const double theta
)
{
    return pI == 0 && ref >= theta && (volTear || pIOld > 0);
}


//- S31 2.0 (design 2026-11-16-S31, amendment 2.1.4): the class of a patch
//  for the skeleton face stress. isWall is the solver's isA<wallFvPatch>;
//  type is the polyPatch type name. "patch" (the generic type: the inlet and
//  outlet of every Y case) is open; the six constraint types keep today's
//  value; any other type (mappedPatch, ...) is refused, never guessed.
enum PatchClass { wallPatch, openPatch, constraintPatch, refusedPatch };

inline PatchClass skeletonPatchClass(const bool isWall, const char* type)
{
    if (isWall)
    {
        return wallPatch;
    }
    if (std::strcmp(type, "patch") == 0)
    {
        return openPatch;
    }
    static const char* const constraints[] =
        {"wedge", "symmetry", "symmetryPlane", "empty", "cyclic", "processor"};
    for (const char* c : constraints)
    {
        if (std::strcmp(type, c) == 0)
        {
            return constraintPatch;
        }
    }
    return refusedPatch;
}


//- S31 F1 (design 2.1; numerics 07 "For the design"): a slip wall without
//  adhesion pushes and does nothing else. From the face value sig of the
//  deviatoric stress (symmTensor order xx xy xz yy yz zz), the unit normal n
//  and the network pressure's face value Pi, writes out = s n(x)n with
//  s = min(n.sig.n, Pi) (Foam::min's form) and returns s. No shear (only
//  n(x)n), and the normal traction against the wall's isotropic reaction,
//  s - Pi = min(n.sig.n - Pi, 0), is never positive: no pull.
inline double wallContactStress
(
    const double sig[6], const double n[3], const double Pi, double out[6]
)
{
    const double sn =
        n[0]*(sig[0]*n[0] + sig[1]*n[1] + sig[2]*n[2])
      + n[1]*(sig[1]*n[0] + sig[3]*n[1] + sig[4]*n[2])
      + n[2]*(sig[2]*n[0] + sig[4]*n[1] + sig[5]*n[2]);
    const double s = (sn < Pi) ? sn : Pi;
    out[0] = s*n[0]*n[0];
    out[1] = s*n[0]*n[1];
    out[2] = s*n[0]*n[2];
    out[3] = s*n[1]*n[1];
    out[4] = s*n[1]*n[2];
    out[5] = s*n[2]*n[2];
    return s;
}


// ---- S32 (design 2026-11-16-S32 rev. 2, sections 2.1-2.4 and 2.6) ----
// One face value of the network pressure, P_f, shared by both cells of the
// face, so that the Gauss sum of S_f P_f telescopes. Every division is
// guarded on its own denominator, in the form this header's preamble
// requires (divide by the guarded value or 1, then select).

//- S32 2.1: the network pressure per unit weight, Pi/w; 0 where w = 0 (a
//  cell with no load-bearing weight carries no pressure per unit weight).
inline double pressurePerWeight(const double Pi, const double w)
{
    const bool has = w > 0;
    const double d = has ? w : 1.0;
    const double q = Pi/d;
    return has ? q : 0.0;
}


//- S32 2.1 row A (no torn side): Wf interp(Pi/w)_f, with Wf the series
//  weight the deviatoric face stress uses and the interpolation in OpenFOAM's
//  linear form, l (qP - qN) + qN (surfaceInterpolationScheme::dotInterpolate),
//  so that the pressure crosses the face with the deviatoric part's weight.
inline double intactFacePressure
(
    const double Wf, const double l, const double qP, const double qN
)
{
    return Wf*(l*(qP - qN) + qN);
}


//- S32 2.1 row B (a torn side): the contact value C(a, b) = 2ab/(a + b) of
//  the packing pressures a = max(Pi_P, 0), b = max(Pi_N, 0); 0 where
//  a + b = 0. Tension does not cross a tear; compression crosses as far as
//  the side with less of it carries it. The debris pressure enters once.
inline double contactFacePressure(const double PiP, const double PiN)
{
    const double a = PiP > 0 ? PiP : 0.0;
    const double b = PiN > 0 ? PiN : 0.0;
    const double s = a + b;
    const bool has = s > 0;
    const double d = has ? s : 1.0;
    const double c = 2.0*a*b/d;
    return has ? c : 0.0;
}


//- S32 2.1 row C: a wall face's pressure value P_b: the patch value Pi_b,
//  or max(Pi_b, 0) when the face's cell is torn (a torn cell in tension does
//  not pull on the wall).
inline double wallFacePressure(const double Pib, const bool tornCell)
{
    return (tornCell && !(Pib > 0)) ? 0.0 : Pib;
}


//- S32 2.4: a wall face is closed (in contact) when its total normal
//  traction s_b - P_b is negative; an exact tie reads open.
inline bool wallFaceClosed(const double gap)
{
    return gap < 0;
}


//- S32 2.4 / 2.6 wallTensileClosed: the normal reaction at the end of the
//  step of a face closed at the old level, gap - rho Gamma dc (dVs.n), is
//  tensile (> 0). Gamma is the pair's wall coefficient (m^2/s), dc the
//  patch delta coefficient, dVsn the face cell's change in Vs.n over the
//  step, rho the density that makes Gamma dc dVsn a stress.
inline bool wallReactionTensile
(
    const double gap, const double rho, const double Gamma, const double dc,
    const double dVsn
)
{
    return gap - rho*Gamma*dc*dVsn > 0;
}


//- S32 2.6: a residual R against the load Fp: along = R.Fp/|Fp|^2 (the
//  projection on Fp's direction over |Fp|) and magR = |R|/|Fp|. Returns
//  false, with both 0, where |Fp| = 0: the record prints "skip".
inline bool residualOverLoad
(
    const double R[3], const double Fp[3], double& along, double& magR
)
{
    const double n =
        std::sqrt(Fp[0]*Fp[0] + Fp[1]*Fp[1] + Fp[2]*Fp[2]);
    const bool has = n > 0;
    const double d = has ? n : 1.0;
    const double a = (R[0]*Fp[0] + R[1]*Fp[1] + R[2]*Fp[2])/(d*d);
    const double m = std::sqrt(R[0]*R[0] + R[1]*R[1] + R[2]*R[2])/d;
    along = has ? a : 0.0;
    magR = has ? m : 0.0;
    return has;
}


//- S32 2.6: a force as a slip, |F|/K; false (and 0) where K is not > 0:
//  the record counts that cell (tornLeakZeroK), never divides by it.
inline bool forceOverDrag(const double magF, const double K, double& slip)
{
    const bool has = K > 0;
    const double d = has ? K : 1.0;
    const double v = magF/d;
    slip = has ? v : 0.0;
    return has;
}


//- S31 2.4 / S32 2.6 devZigzagBody: the line triples of the zigzag score
//  (S31 probe na_s31_price.py's `pairs`). Per cell, its internal faces are
//  listed owner faces first then neighbour faces, each in face order, with
//  the outward unit normal (nh for the owner, -nh for the neighbour); among
//  the first four, every pair (k < j) whose normals are opposite
//  (nk.nj < -0.7) gives the triple (cell, neighbour across k, neighbour
//  across j). nh is the internal faces' unit normal, 3 per face.
inline void zigzagTriples
(
    const int nCells, const int nFaces, const int* own, const int* nei,
    const double* nh, std::vector<int>& PC, std::vector<int>& PL,
    std::vector<int>& PR
)
{
    std::vector<int> cnt(nCells, 0);
    std::vector<int> nbr(4*nCells, -1);
    std::vector<double> nrm(12*nCells, 0.0);
    for (int pass = 0; pass < 2; ++pass)
    {
        for (int f = 0; f < nFaces; ++f)
        {
            const int c = pass == 0 ? own[f] : nei[f];
            const int q = pass == 0 ? nei[f] : own[f];
            const double sg = pass == 0 ? 1.0 : -1.0;
            if (cnt[c] < 4)
            {
                const int k = cnt[c];
                nbr[4*c + k] = q;
                for (int i = 0; i < 3; ++i)
                {
                    nrm[12*c + 3*k + i] = sg*nh[3*f + i];
                }
            }
            ++cnt[c];
        }
    }
    PC.clear();
    PL.clear();
    PR.clear();
    for (int k = 0; k < 4; ++k)
    {
        for (int j = k + 1; j < 4; ++j)
        {
            for (int c = 0; c < nCells; ++c)
            {
                if (cnt[c] <= j)
                {
                    continue;
                }
                const double* a = &nrm[12*c + 3*k];
                const double* b = &nrm[12*c + 3*j];
                if (a[0]*b[0] + a[1]*b[1] + a[2]*b[2] < -0.7)
                {
                    PC.push_back(c);
                    PL.push_back(nbr[4*c + k]);
                    PR.push_back(nbr[4*c + j]);
                }
            }
        }
    }
}


//- The zigzag score of a cell vector field F (3 per cell) over the cells
//  with sel != 0: the sum over sel of V min(|dL|, |dR|) per component where
//  the two one-sided differences along a line change sign, over the sum
//  over sel of V |F|_1. 0 on a monotone field. Returns false (score 0)
//  where the denominator is 0: the record prints "skip".
inline bool zigzagScore
(
    const std::vector<int>& PC, const std::vector<int>& PL,
    const std::vector<int>& PR, const int nCells, const double* F,
    const double* V, const char* sel, double& score
)
{
    std::vector<double> num(nCells, 0.0);
    for (std::size_t p = 0; p < PC.size(); ++p)
    {
        const int c = PC[p];
        if (!sel[c])
        {
            continue;
        }
        double z = 0;
        for (int i = 0; i < 3; ++i)
        {
            const double d1 = F[3*c + i] - F[3*PL[p] + i];
            const double d2 = F[3*PR[p] + i] - F[3*c + i];
            if (d1*d2 < 0)
            {
                z += std::fabs(d1) < std::fabs(d2) ? std::fabs(d1) : std::fabs(d2);
            }
        }
        num[c] += z;
    }
    double top = 0, den = 0;
    for (int c = 0; c < nCells; ++c)
    {
        if (sel[c])
        {
            top += V[c]*num[c];
            den += V[c]*
                (std::fabs(F[3*c]) + std::fabs(F[3*c + 1]) + std::fabs(F[3*c + 2]));
        }
    }
    const bool has = den > 0;
    const double d = has ? den : 1.0;
    const double s = top/d;
    score = has ? s : 0.0;
    return has;
}

} // End namespace networkPressureKernel

#endif
