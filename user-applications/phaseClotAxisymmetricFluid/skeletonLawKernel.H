/*---------------------------------------------------------------------------*\
    skeletonLawKernel.H -- S25 A: the Valanis-Landel trilinear (LT) skeleton
    law, header-only, no OpenFOAM dependencies (unit-testable on the host).

    Design: research/designs/2026-10-10-S25-arteriole-bundle.md, sections 2A
    and 3A. The discrete form is numerics 07's (docket 20261009-2327, report
    07 findings 1-4, probes/na07_lt_form.py), translated one to one:

    - tauHat(l) = tau(l)/G0, G0 = E1/2, is quadratic in l on 5 segments
      (E2 linear / blend / E1 toe / blend / E2t linear), C1 at the 4 breaks
      1 - D2, 1 - D1, 1 + D1t, 1 + D2t. S42 (design 2026-11-29-S42 rev. 2
      sections 4, 7): with E2t D1t D2t absent (D2t == 0, the sentinel) the
      tensile branch is the compressive one's odd extension (E2t = E2, D1t =
      D1, D2t = D2), today's table bit for bit; with all three present the
      tensile blend and slope are their own (asymmetric Valanis-Landel, C-A),
      the toe slope 2 shared and the compressive branch unchanged.
    - The stress per unit G0 is M = [c1 dev Vbar + c2 dev bbar]/J, bbar =
      det(be)^(-1/3) be, J = sqrt(det be), with c2 = tauHat[l1,l2,l3] and
      c1 = tauHat[l1,l2] - c2 (l1 + l2) (Newton divided differences, closed
      form per segment, convex combinations across breaks) and Vbar from
      bbar and the invariants of l by Hoger-Carlson. NOTHING DIVIDES BY AN
      EIGENVALUE GAP and NO EIGENVECTOR IS TAKEN (OF-13's eigenVectors loses
      orthogonality near a double root: rel. err 0.75 at gap 1e-15).
    - The tangent per unit G0: stiff = [(4/9) t1 + (1/9)(t2 + t3)]/J,
      t_i = l_i tauHat'(l_i), axis 1 the largest (4/3 at I, as NH).
    - The largest principal shear-wave c^2 rho/G0:
      max_{i != j} tauHat[l_i,l_j] l_i^2/(l_i + l_j), over J.
    - The isochoric energy per unit G0: W = sum_i w(l_i), w(l) = int_1^l
      tauHat(x)/x dx = A ln x + B x + C x^2/2 per segment.

    Every function returns false (and writes nothing meaningful) when det or
    an eigenvalue is not finite and > 0: the caller refuses, never clamps.
\*---------------------------------------------------------------------------*/

#ifndef skeletonLawKernel_H
#define skeletonLawKernel_H

#include <cmath>
#include <limits>

namespace skeletonLawKernel
{

//- The dictionary's skeletonLawCoeffs: E1, E2 (Pa), D1, D2 (strain), kappa
//  (K0/G0; the solver holds it as networkPressureCoeff); S42: the optional
//  tensile set E2t (Pa), D1t, D2t, appended so a five-value initialiser keeps
//  its meaning and leaves them 0 (D2t == 0: the odd extension).
struct Coeffs
{
    double E1, E2, D1, D2, kappa;
    double E2t, D1t, D2t;
};

//- tauHat = A[k] + B[k] l + C[k] l^2 on segment k; segment k is
//  l < hi[k] (k = 0..3), and segment 4 is l >= hi[3].
struct Law
{
    double hi[4];
    double A[5], B[5], C[5];
};

inline Law makeLaw(const Coeffs& c)
{
    const double e1 = 2.0;
    const double e2 = 2.0*c.E2/c.E1;
    const double pq = (e2 - e1)/(2.0*(c.D2 - c.D1));
    const double qq = e1 - 2.0*c.D1*pq;
    const double rq = e1*c.D1 - qq*c.D1 - pq*c.D1*c.D1;
    const double gD2 = pq*c.D2*c.D2 + qq*c.D2 + rq;

    // S42: the tensile set; D2t == 0 (keys absent) takes the compressive
    // set's own numbers, so segments 2-4 are today's to the bit.
    const bool asym = c.D2t != 0;
    const double D1t = asym ? c.D1t : c.D1;
    const double D2t = asym ? c.D2t : c.D2;
    const double e2t = asym ? 2.0*c.E2t/c.E1 : e2;
    const double pt = asym ? (e2t - e1)/(2.0*(D2t - D1t)) : pq;
    const double qt = asym ? e1 - 2.0*D1t*pt : qq;
    const double rt = asym ? e1*D1t - qt*D1t - pt*D1t*D1t : rq;
    const double gD2t = asym ? pt*D2t*D2t + qt*D2t + rt : gD2;

    Law L;
    L.hi[0] = 1.0 - c.D2;
    L.hi[1] = 1.0 - c.D1;
    L.hi[2] = 1.0 + D1t;
    L.hi[3] = 1.0 + D2t;

    L.A[0] = -e2*(1.0 - c.D2) - gD2;  L.B[0] = e2;            L.C[0] = 0.0;
    L.A[1] = -(pq + qq + rq);         L.B[1] = 2.0*pq + qq;   L.C[1] = -pq;
    L.A[2] = -e1;                     L.B[2] = e1;            L.C[2] = 0.0;
    L.A[3] = pt - qt + rt;            L.B[3] = qt - 2.0*pt;   L.C[3] = pt;
    L.A[4] = gD2t - e2t*(1.0 + D2t);  L.B[4] = e2t;           L.C[4] = 0.0;
    return L;
}

inline int segOf(const Law& L, const double l)
{
    for (int k = 0; k < 4; ++k)
    {
        if (l < L.hi[k])
        {
            return k;
        }
    }
    return 4;
}

inline double tauHat(const Law& L, const double l)
{
    const int k = segOf(L, l);
    return L.A[k] + L.B[k]*l + L.C[k]*l*l;
}

inline double tauHatPrime(const Law& L, const double l)
{
    const int k = segOf(L, l);
    return L.B[k] + 2.0*L.C[k]*l;
}

//- tauHat[a, b]: within a segment B + C (a + b) (the confluent limit at
//  a = b); across breaks the length-weighted mean over the pieces.
inline double divDiff1(const Law& L, double a, double b)
{
    if (a > b)
    {
        const double t = a; a = b; b = t;
    }
    const int ka = segOf(L, a);
    const int kb = segOf(L, b);
    if (ka == kb)
    {
        return L.B[ka] + L.C[ka]*(a + b);
    }
    double tot = 0.0;
    double x0 = a;
    for (int k = ka; k < kb; ++k)
    {
        const double x1 = L.hi[k];
        tot += (x1 - x0)*(L.B[k] + L.C[k]*(x0 + x1));
        x0 = x1;
    }
    tot += (b - x0)*(L.B[kb] + L.C[kb]*(x0 + b));
    return tot/(b - a);
}

//- tauHat[a, b, c]: C of the segment when all three share it; otherwise
//  (tauHat[b,c] - tauHat[a,b])/(c - a) on the sorted triple (c > a there).
inline double divDiff2(const Law& L, double a, double b, double c)
{
    double t;
    if (a > b) { t = a; a = b; b = t; }
    if (b > c) { t = b; b = c; c = t; }
    if (a > b) { t = a; a = b; b = t; }
    const int ka = segOf(L, a);
    if (ka == segOf(L, b) && ka == segOf(L, c))
    {
        return L.C[ka];
    }
    return (divDiff1(L, b, c) - divDiff1(L, a, b))/(c - a);
}

//- l_i = sqrt(ev_i*scale), ascending; false unless every value is finite
//  and > 0.
inline bool stretches(const double ev[3], const double scale, double l[3])
{
    double v[3] = {ev[0], ev[1], ev[2]};
    double t;
    if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
    if (v[1] > v[2]) { t = v[1]; v[1] = v[2]; v[2] = t; }
    if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
    for (int i = 0; i < 3; ++i)
    {
        const double s = v[i]*scale;
        if (!(std::isfinite(s) && s > 0))
        {
            return false;
        }
        l[i] = std::sqrt(s);
    }
    return true;
}

//- The stress per unit G0 at be (xx xy xz yy yz zz), its eigenvalues ev and
//  det(be): M = [c1 dev Vbar + c2 dev bbar]/J.
inline bool deviator
(
    const Law& L, const double be[6], const double ev[3], const double detBe,
    double M[6]
)
{
    if (!(std::isfinite(detBe) && detBe > 0))
    {
        return false;
    }
    const double s = std::pow(detBe, -1.0/3.0);
    const double J = std::sqrt(detBe);
    double l[3];
    if (!stretches(ev, s, l))
    {
        return false;
    }
    const double c2 = divDiff2(L, l[0], l[1], l[2]);
    const double c1 = divDiff1(L, l[0], l[1]) - c2*(l[0] + l[1]);

    // bbar and bbar^2 (symmetric: xx xy xz yy yz zz)
    const double b[6] =
        {be[0]*s, be[1]*s, be[2]*s, be[3]*s, be[4]*s, be[5]*s};
    const double b2[6] =
    {
        b[0]*b[0] + b[1]*b[1] + b[2]*b[2],
        b[0]*b[1] + b[1]*b[3] + b[2]*b[4],
        b[0]*b[2] + b[1]*b[4] + b[2]*b[5],
        b[1]*b[1] + b[3]*b[3] + b[4]*b[4],
        b[1]*b[2] + b[3]*b[4] + b[4]*b[5],
        b[2]*b[2] + b[4]*b[4] + b[5]*b[5]
    };
    // Hoger-Carlson: Vbar = [-bbar^2 + (I^2 - II) bbar + I III 1]/(I II -
    // III), I, II, III the invariants of l; the denominator is
    // (l1 + l2)(l2 + l3)(l3 + l1) > 0.
    const double I1 = l[0] + l[1] + l[2];
    const double I2 = l[0]*l[1] + l[1]*l[2] + l[2]*l[0];
    const double I3 = l[0]*l[1]*l[2];
    const double den = I1*I2 - I3;
    const double cb = I1*I1 - I2;
    const double ci = I1*I3;
    double V[6];
    for (int k = 0; k < 6; ++k)
    {
        V[k] = -b2[k] + cb*b[k];
    }
    V[0] += ci;
    V[3] += ci;
    V[5] += ci;
    for (int k = 0; k < 6; ++k)
    {
        V[k] /= den;
    }
    const double trV = (V[0] + V[3] + V[5])/3.0;
    const double trB = (b[0] + b[3] + b[5])/3.0;
    for (int k = 0; k < 6; ++k)
    {
        const bool diag = (k == 0 || k == 3 || k == 5);
        M[k] =
            (
                c1*(V[k] - (diag ? trV : 0.0))
              + c2*(b[k] - (diag ? trB : 0.0))
            )/J;
    }
    return true;
}

//- The tangent per unit G0 (the STRIPES measure along the largest stretch):
//  [(4/9) t1 + (1/9)(t2 + t3)]/J, t_i = l_i tauHat'(l_i).
inline bool tangentStiffness
(
    const Law& L, const double ev[3], const double detBe, double& stiff
)
{
    if (!(std::isfinite(detBe) && detBe > 0))
    {
        return false;
    }
    double l[3];
    if (!stretches(ev, std::pow(detBe, -1.0/3.0), l))
    {
        return false;
    }
    const double t1 = l[2]*tauHatPrime(L, l[2]);
    const double t2 = l[1]*tauHatPrime(L, l[1]);
    const double t3 = l[0]*tauHatPrime(L, l[0]);
    stiff = ((4.0/9.0)*t1 + (1.0/9.0)*(t2 + t3))/std::sqrt(detBe);
    return true;
}

//- k_c: the largest principal shear-wave c^2 rho/G0,
//  max_{i != j} tauHat[l_i,l_j] l_i^2/(l_i + l_j), over J.
inline bool waveTangent
(
    const Law& L, const double ev[3], const double detBe, double& kc
)
{
    if (!(std::isfinite(detBe) && detBe > 0))
    {
        return false;
    }
    double l[3];
    if (!stretches(ev, std::pow(detBe, -1.0/3.0), l))
    {
        return false;
    }
    double best = 0.0;
    bool first = true;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            if (i == j)
            {
                continue;
            }
            const double c = divDiff1(L, l[i], l[j])*l[i]*l[i]/(l[i] + l[j]);
            if (first || c > best)
            {
                best = c;
                first = false;
            }
        }
    }
    kc = best/std::sqrt(detBe);
    return true;
}

//- w(l) = int_1^l tauHat(x)/x dx, piecewise closed form.
inline double energy1(const Law& L, const double l)
{
    const double a0 = l >= 1.0 ? 1.0 : l;
    const double a1 = l >= 1.0 ? l : 1.0;
    double acc = 0.0;
    double x0 = a0;
    for (int k = 0; k <= 4; ++k)
    {
        const double lo = (k == 0) ? -HUGE_VAL : L.hi[k - 1];
        const double hi = (k == 4) ? HUGE_VAL : L.hi[k];
        if (!(hi > x0) || !(lo < a1))
        {
            continue;
        }
        const double x1 = hi < a1 ? hi : a1;
        acc +=
            L.A[k]*std::log(x1/x0)
          + L.B[k]*(x1 - x0)
          + L.C[k]*(x1*x1 - x0*x0)/2.0;
        x0 = x1;
        if (!(x0 < a1))
        {
            break;
        }
    }
    return l >= 1.0 ? acc : -acc;
}

//- The isochoric energy per unit G0, sum_i w(l_i), l_i = sqrt(ev_i J^(-2/3))
//  with the J the caller's volumetric split uses.
inline bool energy
(
    const Law& L, const double ev[3], const double J, double& W
)
{
    if (!(std::isfinite(J) && J > 0))
    {
        return false;
    }
    double l[3];
    if (!stretches(ev, std::pow(J, -2.0/3.0), l))
    {
        return false;
    }
    W = energy1(L, l[0]) + energy1(L, l[1]) + energy1(L, l[2]);
    return true;
}

//- S42 (design 2026-11-29-S42 section 9 item 3): admissibility on l in
//  [0.02, 3], step 1e-3. Returns 0, or the first failing quantity with its l:
//  1 tauHat' <= 0; 2 l tauHat' - tauHat (= l^2 w'') <= 0; 3 a principal
//  shear-wave c^2 rho/G0 = tauHat[l_i,l_j] l_i^2/(l_i + l_j) (waveTangent's
//  terms, every i != j) <= 0 at the incompressible uniaxial state (l, l^-1/2,
//  l^-1/2). A NaN fails (every test is !(x > 0)).
inline int admissibility(const Law& L, double& lFail)
{
    for (int n = 0; n <= 2980; ++n)
    {
        const double l = 0.02 + 1e-3*n;
        lFail = l;
        if (!(tauHatPrime(L, l) > 0))
        {
            return 1;
        }
        if (!(l*tauHatPrime(L, l) - tauHat(L, l) > 0))
        {
            return 2;
        }
        const double s[3] = {l, 1.0/std::sqrt(l), 1.0/std::sqrt(l)};
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                if
                (
                    i != j
                 && !(divDiff1(L, s[i], s[j])*s[i]*s[i]/(s[i] + s[j]) > 0)
                )
                {
                    return 3;
                }
            }
        }
    }
    return 0;
}

//- S34 B (design 2026-11-19-S34 rev. 3 section 2.3; DECISIONS D5): the
//  isochoric energy per unit G that the phase-field driver H stores
//  (solveDamage), at be (xx xy xz yy yz zz) with eigenvalues ev and the
//  driver's J: LT's W under LT, else neo-Hookean 0.5 (J^(-2/3) tr be - 3).
//  ev is read only under LT. False where LT's energy() is.
inline bool damageEnergy
(
    const bool lt, const Law& L, const double be[6], const double ev[3],
    const double J, double& W
)
{
    if (!lt)
    {
        W = 0.5*(std::pow(J, -2.0/3.0)*(be[0] + be[3] + be[5]) - 3.0);
        return true;
    }
    return energy(L, ev, J, W);
}

//- S34 B: the phase field's driver Hc = max(H - chiG wc, 0) (source 67
//  eq. 126's form): wc is damageEnergy at the incompressible uniaxial state
//  of the rupture stretch, chiG the cell's chi G, so the phase field acts
//  only past the energy the fibre law tears at.
inline double thresholdedDriver
(
    const double H, const double chiG, const double wc
)
{
    const double e = H - chiG*wc;
    return e < 0 ? 0.0 : e;    // a NaN passes through, never becomes 0
}

//- S34 B instrument, S36 form (design 2026-11-21-S36 section 7): a cell where
//  Hc = 0 has no source and, with the damage Laplacian uncorrected, its row is
//  an M-matrix row, so its Dg lies below its largest face neighbour's; excess
//  = Dg_P - max_N Dg_N above the cell's own tol (hcGateTolerance) is a defect.
inline bool hcZeroAboveNeighbours
(
    const double Hc, const double excess, const double tol
)
{
    return Hc == 0 && excess > tol;
}

//- S36 (design 2026-11-21-S36 section 7; DECISIONS D6): the gate's tolerance
//  tau_P at an Hc = 0 cell, from its own row. There b_P = 0, so the solved row
//  reads D_P Dg_P - sum_f a_f Dg_N = -r_P with D_P = Gc V_P/ell + sum_f a_f,
//  hence Dg_P - maxN <= (|r_P| + max(-maxN, 0) Gc V_P/ell)/D_P; 8 eps is the
//  round-off of an O(1) variable. b enters only through r. D_P >= Gc V_P/ell
//  > 0: the damage solve's DIC already divides by it.
inline double hcGateTolerance
(
    const double absR, const double D, const double maxN, const double GcVoverEll
)
{
    const double below = maxN < 0 ? -maxN : 0.0;
    return (absR + below*GcVoverEll)/D + 8.0*std::numeric_limits<double>::epsilon();
}

//- S43 (design 2026-11-30-S43 rev. 3 sections 4, 7 item 1): sc, the critical
//  stress per unit G, (2/3)(tauHat(lc) - tauHat(lc^-1/2)): the largest
//  principal deviator at the incompressible uniaxial state of lc (source 193
//  eq (60) as a calibration). Neo-Hookean (lt false): tauHat = l^2.
//  S44: at any stretch x it is f(x), the uniaxial stress the rupture ramp
//  inverts (uniaxialStretch) and f(lf), the ramp's lower edge.
inline double tensileCriticalStress(const bool lt, const Law& L, const double lc)
{
    const double q = 1.0/std::sqrt(lc);
    return (2.0/3.0)*((lt ? tauHat(L, lc) : lc*lc) - (lt ? tauHat(L, q) : q*q));
}

//- S43: wT = w(lc) = int_1^lc tauHat(x)/x dx per unit G, the threshold the
//  driver psi+ = G wT <max sig'/sc>^2 reaches at sc. Neo-Hookean: (lc^2 - 1)/2.
inline double tensileThresholdEnergy(const bool lt, const Law& L, const double lc)
{
    return lt ? energy1(L, lc) : 0.5*(lc*lc - 1.0);
}

//- S44 (design 2026-12-01-S44 rev. 1 section 3, E1-E4): THE NETWORK'S
//  STRESS PER FIBRE at one state, per unit G, the one assembly both rules
//  read (the damage driver, tensileDriverRatio below, and the rupture loop,
//  R1-R3 and R5). With lbar_i the isochoric stretches of be (eigenvalues ev):
//      dev_i = tauHat(lbar_i) - mean_j tauHat(lbar_j),  dev = max_i dev_i
//      J_a = phi0/a,  occ = min(1, thetaNetRef/(residualChi phi0)),
//      pnU = coeff (phiSMax - phi0)(a - phi0)/(a (phiSMax - a)),
//      X = J_a occ pnU,  XE = max(X, 0)  (E3: packing relieves, dilation
//      adds nothing),  sigE = max_i dev_i - XE  (E4),
//  networkPressure()'s intrinsic undegraded pressure over (1 + etaRes) G and
//  networkPresence()'s occupancy at the same arguments. sigA = max_i dev_i -
//  X is S43's driver A, kept for the watch only. l: the stretches, ascending
//  (l[2] = lbar1). False (nothing meaningful written) where be has no real
//  stretches, a lies outside (0, phiSMax) or residualChi phi0 is not > 0:
//  the caller refuses, never clamps.
struct TensileState
{
    double l[3];
    double dev, X, XE, sigE, sigA;
};

inline bool tensileState
(
    const bool lt, const Law& L, const double ev[3],
    const double a, const double thetaNetRef, const double phi0,
    const double phiSMax, const double coeff, const double residualChi,
    TensileState& st
)
{
    const double det = ev[0]*ev[1]*ev[2];
    if
    (
        !(std::isfinite(det) && det > 0)
     || !(a > 0 && a < phiSMax)
     || !(residualChi*phi0 > 0)
    )
    {
        return false;
    }
    double* const l = st.l;
    if (!stretches(ev, std::pow(det, -1.0/3.0), l))
    {
        return false;
    }
    double t[3];
    for (int i = 0; i < 3; ++i)
    {
        t[i] = lt ? tauHat(L, l[i]) : l[i]*l[i];
    }
    const double mean = (t[0] + t[1] + t[2])/3.0;
    const double Ja = phi0/a;
    const double pnU = coeff*(phiSMax - phi0)*(a - phi0)/(a*(phiSMax - a));
    const double occR = thetaNetRef/(residualChi*phi0);
    const double occ = occR < 1.0 ? occR : 1.0;
    const double X = Ja*occ*pnU;
    const double XE = X > 0 ? X : 0.0;    // E3: packing only
    double dev = -HUGE_VAL;
    double sig = -HUGE_VAL;
    double sigE = -HUGE_VAL;
    for (int i = 0; i < 3; ++i)
    {
        const double d = t[i] - mean;
        const double s = d - X;
        const double sE = d - XE;
        dev = d > dev ? d : dev;
        sig = s > sig ? s : sig;
        sigE = sE > sigE ? sE : sigE;
    }
    st.dev = dev;
    st.X = X;
    st.XE = XE;
    st.sigE = sigE;
    st.sigA = sig;
    return true;
}

//- S43 (design sections 4, 7 item 1) and S44 (design 2026-12-01-S44 rev. 1
//  section 3 E3, E5; W86_DT docket DECISIONS D1): THE WHOLE driver, so the
//  assembly the host test checks is the one the solver runs. ratio = sigE/sc
//  (rE, the shipped driver: packing relieves, dilation adds nothing); share
//  = <ratio>^2 = psi+/(G wT) (a NaN passes, never becomes 0); devAbove: the
//  deviator alone reaches sc. The watch (S43 rev. 3.1 sec. 7 item 1, kept by
//  S44 section 8), on the same state: ratioA (rA) S43's driver A, the
//  pressure term with its dilation part, and ratioDev (rDev) the deviator
//  alone. rA >= rE, equal wherever the cell is packed; rE = rDev where
//  dilated; rA - rE = J_a occ max(-pnU, 0)/sc, what A would have added.
//  False (nothing meaningful written) where tensileState is, or sc is not
//  > 0: the caller refuses, never clamps.
inline bool tensileDriverRatio
(
    const bool lt, const Law& L, const double ev[3],
    const double a, const double thetaNetRef, const double phi0,
    const double phiSMax, const double coeff, const double residualChi,
    const double sc,
    double& ratio, double& share, bool& devAbove,
    double& ratioA, double& ratioDev
)
{
    TensileState st;
    if
    (
        !(sc > 0)
     || !tensileState
        (
            lt, L, ev, a, thetaNetRef, phi0, phiSMax, coeff, residualChi, st
        )
    )
    {
        return false;
    }
    ratio = st.sigE/sc;
    const double rp = ratio < 0 ? 0.0 : ratio;
    share = rp*rp;
    devAbove = !(st.dev/sc < 1.0);
    ratioA = st.sigA/sc;
    ratioDev = st.dev/sc;
    return true;
}

//- S44 R2 (design 2026-12-01-S44 rev. 1 section 3): L = f^-1(sig), the
//  undrained uniaxial stretch carrying the stress sig, with f(x) =
//  tensileCriticalStress(lt, L, x) = (2/3)(tauHat(x) - tauHat(x^-1/2)) (the
//  same expression sc = f(lc) is, so f(lc) == sc to the bit). f is strictly
//  increasing (report 03: min f' > 0 on [1, 4], both laws), so the root on
//  the caller's bracket [lo, hi], f(lo) <= sig <= f(hi), is unique; bisected
//  until the bracket is two adjacent doubles, returning its upper end (f(hi)
//  >= sig). No division.
inline double uniaxialStretch
(
    const bool lt, const Law& L, const double sig, double lo, double hi
)
{
    for (;;)
    {
        const double mid = lo + 0.5*(hi - lo);
        if (!(mid > lo && mid < hi))
        {
            return hi;
        }
        if (tensileCriticalStress(lt, L, mid) < sig)
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }
}

//- S44 R5 (design 2026-12-01-S44 rev. 1 section 3; red team 07 C1): THE
//  EVENT VALUE AT A TEAR. On the log-ray lbar_i(s) = lbar_i^s (be's own axes,
//  XE held), sigE(s) = max_i tauHat(lbar_i^s) - mean_j tauHat(lbar_j^s) - XE
//  runs from -XE < sc at s = 0 (lbar = 1) to sigE(1) >= sc (the tear: the
//  caller's precondition). s* is its root on [0, 1], bisected until the
//  bracket is two adjacent doubles (sigE(lo) < sc <= sigE(hi)), and the
//  content freezes at lE = lbar1^s*. sigE(s) was monotone on this ray in
//  every state tested (red team 07: 0 non-monotone of 2249 LT and 1316 C-A
//  tear states; lE >= 1.8002 at lc 1.8), so the root is the smallest. In an
//  undrained uniaxial state the ray stays uniaxial and lE = lc to round-off.
//  l: tensileState's stretches, ascending.
inline double tearRayStretch
(
    const bool lt, const Law& L, const double l[3], const double XE,
    const double sc
)
{
    double lo = 0.0;
    double hi = 1.0;
    for (;;)
    {
        const double s = lo + 0.5*(hi - lo);
        if (!(s > lo && s < hi))
        {
            return std::pow(l[2], hi);
        }
        double t[3];
        for (int i = 0; i < 3; ++i)
        {
            const double li = std::pow(l[i], s);
            t[i] = lt ? tauHat(L, li) : li*li;
        }
        const double mean = (t[0] + t[1] + t[2])/3.0;
        double dev = -HUGE_VAL;
        for (int i = 0; i < 3; ++i)
        {
            const double d = t[i] - mean;
            dev = d > dev ? d : dev;
        }
        if (dev - XE < sc)
        {
            lo = s;
        }
        else
        {
            hi = s;
        }
    }
}

} // End namespace skeletonLawKernel

#endif
