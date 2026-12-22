/*---------------------------------------------------------------------------*\
    sqCfdem - superquadric extension for CFDEMcoupling-PUBLIC   (GPLv3)

    lubricationMath.H
    Pure math (no OpenFOAM): gap and leading-order squeeze lubrication between
    two spheroids, and the rotational crowding factor.

    Gap. For two disjoint convex bodies the gap is the largest separation of
    parallel supporting planes,
        g(n) = n.(c2 - c1) - h1(n) - h2(n),   h_i(n) = |A_i n| (support function),
    and the closest points are the support points at the maximising n. Newton's
    method on the unit sphere uses the Hessian  -(W1 + W2 + g I) in the tangent
    plane, W_i the matrix of radii of curvature of body i at its support point.

    Force. Near the closest points the film is H = h + (k1 s^2 + k2 t^2)/2, with
    k1, k2 the principal values of W1^-1 + W2^-1. Reynolds' equation for approach
    speed U has the exact solution p = 6 mu U/((k1 + k2) H^2), whose integral is
        F = 12 pi mu U / ((k1 + k2) sqrt(k1 k2) h).
    For equal spheres of radius R it is 3/2 pi mu R^2 U/h. Only this 1/h term is
    kept: the log(1/h) terms of sliding, rolling and spinning are left out.
\*---------------------------------------------------------------------------*/
#ifndef lubricationMath_H
#define lubricationMath_H

#include <cmath>
#include <algorithm>

namespace sqLub
{

struct V
{
    double x, y, z;
};
inline V operator+(const V& a, const V& b) { return V{a.x+b.x, a.y+b.y, a.z+b.z}; }
inline V operator-(const V& a, const V& b) { return V{a.x-b.x, a.y-b.y, a.z-b.z}; }
inline V operator*(double s, const V& a)   { return V{s*a.x, s*a.y, s*a.z}; }
inline double dot(const V& a, const V& b)  { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline V cross(const V& a, const V& b)
{ return V{a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
inline double norm(const V& a) { return std::sqrt(dot(a, a)); }

//- Spheroid: centre, unit symmetry axis, semi-axes a (equatorial) and c (polar)
struct Spheroid
{
    V x, k;
    double a, c;
    V M(const V& n) const                       // (A^T A) n
    { return a*a*n + ((c*c - a*a)*dot(k, n))*k; }
    double h(const V& n) const { return std::sqrt(dot(n, M(n))); }
    V support(const V& n) const { return x + (1.0/h(n))*M(n); }
};

//- Radii-of-curvature matrix at the support point of n, in the tangent basis (e,f)
inline void radii(const Spheroid& s, const V& n, const V& e, const V& f, double W[3])
{
    const V Mn = s.M(n), Me = s.M(e), Mf = s.M(f);
    const double h = s.h(n), h3 = h*h*h, pe = dot(e, Mn), pf = dot(f, Mn);
    W[0] = dot(e, Me)/h - pe*pe/h3;             // ee
    W[1] = dot(e, Mf)/h - pe*pf/h3;             // ef
    W[2] = dot(f, Mf)/h - pf*pf/h3;             // ff
}

struct Gap
{
    double g;           // gap (negative if the bodies overlap)
    V n, p1, p2;        // normal from 1 to 2, closest points
    double k1k2, ksum;  // product and sum of the relative principal curvatures
    bool ok;            // converged
};

inline Gap gap(const Spheroid& s1, const Spheroid& s2)
{
    Gap r;
    const V d0 = s2.x - s1.x;
    V n = (1.0/norm(d0))*d0;
    // better start: normal of a body with the summed shape matrices
    {
        const double A1 = 1/(s1.a*s1.a), C1 = 1/(s1.c*s1.c), A2 = 1/(s2.a*s2.a), C2 = 1/(s2.c*s2.c);
        const V u1 = A1*n + ((C1 - A1)*dot(s1.k, n))*s1.k, u2 = A2*n + ((C2 - A2)*dot(s2.k, n))*s2.k;
        const V m = (1/norm(u1))*u1 + (1/norm(u2))*u2;
        const V mh = (1/norm(m))*m;
        auto G = [&](const V& q){ return dot(q, d0) - s1.h(q) - s2.h(q); };
        if (G(mh) > G(n)) n = mh;
    }
    auto G = [&](const V& q){ return dot(q, d0) - s1.h(q) - s2.h(q); };
    double g = G(n);
    V e{0,0,0}, f{0,0,0}; double W1[3], W2[3];
    r.ok = false;
    const double scale = std::min(s1.a, s2.a);
    for (int it = 0; it < 60; it++)
    {
        const V t = std::fabs(n.x) < 0.6 ? V{1,0,0} : V{0,1,0};
        e = t - dot(t, n)*n; e = (1/norm(e))*e; f = cross(n, e);
        const V D = (s2.x - (1/s2.h(n))*s2.M(n)) - s1.support(n);   // p2 - p1
        const double de = dot(D, e), df = dot(D, f);
        radii(s1, n, e, f, W1); radii(s2, n, e, f, W2);
        if (std::sqrt(de*de + df*df) < 1e-10*scale) { r.ok = true; break; }
        double a11 = W1[0]+W2[0]+g, a12 = W1[1]+W2[1], a22 = W1[2]+W2[2]+g;
        double det = a11*a22 - a12*a12;
        double se, sf;
        if (a11 > 0 && det > 1e-14*a11*a22) { se = (a22*de - a12*df)/det; sf = (a11*df - a12*de)/det; }
        else { const double w = 1/(W1[0]+W2[0]+W1[2]+W2[2]); se = w*de; sf = w*df; }
        const double len = std::sqrt(se*se + sf*sf);
        double step = len > 0.7 ? 0.7/len : 1.0;
        bool moved = false;
        for (int ls = 0; ls < 30; ls++, step *= 0.5)
        {
            V m = n + (step*se)*e + (step*sf)*f; m = (1/norm(m))*m;
            const double gm = G(m);
            if (gm >= g - 1e-15*scale) { moved = true; n = m; g = gm; break; }
        }
        if (!moved) { r.ok = std::sqrt(de*de + df*df) < 1e-6*scale; break; }
    }
    r.g = g; r.n = n; r.p1 = s1.support(n); r.p2 = s2.x - (1/s2.h(n))*s2.M(n);
    const double d1 = W1[0]*W1[2] - W1[1]*W1[1], d2 = W2[0]*W2[2] - W2[1]*W2[1];
    const double Kee = W1[2]/d1 + W2[2]/d2, Kff = W1[0]/d1 + W2[0]/d2, Kef = -W1[1]/d1 - W2[1]/d2;
    r.ksum = Kee + Kff; r.k1k2 = Kee*Kff - Kef*Kef;
    return r;
}

//- Resistance C in F = C U (1/h - 1/hOuter), per unit viscosity
inline double squeezeCoeff(const Gap& r)
{ return 12.0*M_PI/(r.ksum*std::sqrt(r.k1k2)); }

//- Resistance to approach at gap h, for a squeeze coefficient C = mu*squeezeCoeff.
//  Zero beyond hOuter, where the drag closure already holds; saturated below hMin
//  (surface roughness, or the mean free path of a gas).
inline double squeezeResistance(double h, double C, double hMin, double hOuter)
{ return h >= hOuter ? 0.0 : C*(1.0/std::max(h, hMin) - 1.0/hOuter); }

//- Mean film force over an interval dt on a pair of reduced mass m that starts at
//  gap h with approach speed U. The coupling holds forces constant for many contact
//  steps, during which a thin film can close or open several-fold, so the motion of
//  the pair in its own film is followed here in sub-steps (U decays exponentially in
//  each). The mean force is the momentum the film takes, m (U - Uend)/dt: it cannot
//  reverse the motion, and for dt -> 0 it is K U.
inline double filmForce(double h, double U, double C, double m, double hMin, double hOuter, double dt)
{
    double u = U, t = 0;
    for (int it = 0; it < 400 && t < dt; it++)
    {
        const double K = squeezeResistance(h, C, hMin, hOuter);
        double s = dt - t;
        if (std::fabs(u) > 0) s = std::min(s, 0.1*std::max(std::fabs(h), hMin)/std::fabs(u));
        if (it == 399) s = dt - t;
        // midpoint gap
        const double hm = h - 0.5*s*u;
        const double Km = 0.5*(K + squeezeResistance(hm, C, hMin, hOuter));
        const double un = u*std::exp(-Km*s/m);
        h -= 0.5*(u + un)*s; u = un; t += s;
    }
    return m*(U - u)/dt;
}

//- Rotational drag in a crowded bed relative to an isolated sphere: rotation in a
//  Brinkman medium, T = 8 pi mu R^3 W [1 + s^2/(3(1+s))], s = R/sqrt(k).
inline double brinkmanRotation(double s) { return 1.0 + s*s/(3.0*(1.0 + s)); }

//- Permeability of the bed implied by the drag closure used for the translation:
//  n particles per volume, each with resistance beta to the interstitial slip:
//  -grad p = n beta u/eps and u_sup = eps u, so k = mu eps^2/(n beta).
inline double permeability(double mu, double eps, double n, double beta)
{ return mu*eps*eps/(n*beta); }

} // namespace sqLub

#endif
