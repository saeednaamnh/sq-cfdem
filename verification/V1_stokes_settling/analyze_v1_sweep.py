#!/usr/bin/env python3
"""
analyze_v1_sweep.py -- fixed-spheroid drag: measured force against
  (1) Hoelzer & Sommerfeld (2008), with C_D referred to the volume-equivalent
      sphere and the lengthwise sphericity from the mean longitudinal projected
      area (the corrected convention, identical to the patched solver), and
  (2) the exact Stokes solution for a prolate spheroid (Oberbeck/Perrin):
      drag F_par cos^2 a + F_perp sin^2 a and lateral force (F_perp-F_par) sin a cos a.
F0/H-S: first-step force (fluid not yet disturbed) -- the implementation check.
Mesh series: deficit fitted against d_eq/dx, extrapolated residual with 95 % CI.

  python3 analyze_v1_sweep.py <sweep dir> [--rho 10]
"""
import argparse, glob, json, math, os, sys
import numpy as np

def dEq(a, c): return 2.0*(a*a*c)**(1/3)
def surface(a, c):
    if c <= a*(1+1e-12): return 4*math.pi*a*a
    e = math.sqrt(1 - (a/c)**2); return 2*math.pi*a*a*(1 + c/(a*e)*math.asin(e))
def Aproj(a, c, ca): return math.pi*a*math.sqrt(a*a*ca*ca + c*c*(1 - ca*ca))
def Along(a, c, ca, n=64):
    sa = math.sqrt(max(0.0, 1 - ca*ca))
    return sum(Aproj(a, c, sa*math.cos((i+0.5)*0.5*math.pi/n)) for i in range(n))/n
def F_hs(rho, nu, U, a, c, alpha):
    ca = abs(math.cos(alpha)); d = dEq(a, c); Aeq = math.pi*d*d/4; Re = U*d/nu
    Phi = math.pi*d*d/surface(a, c); PhiP = Aeq/Aproj(a, c, ca)
    PhiL = Aeq/max(0.5*surface(a, c) - Along(a, c, ca), 1e-30)
    Cd = (8/(Re*math.sqrt(PhiL)) + 16/(Re*math.sqrt(Phi)) + 3/(math.sqrt(Re)*Phi**0.75)
          + 0.42*10**(0.4*max(0.0, -math.log10(Phi))**0.2)/PhiP)
    return 0.5*rho*Cd*Aeq*U*U, Re
def F_stokes(mu, U, a, c, alpha):
    if c <= a*(1+1e-9):
        F = 6*math.pi*mu*a*U; return F, 0.0
    e = math.sqrt(1 - (a/c)**2); Lg = math.log((1+e)/(1-e))
    Fpar = 16*math.pi*mu*c*e**3*U/((1+e*e)*Lg - 2*e)
    Fper = 32*math.pi*mu*c*e**3*U/(2*e + (3*e*e-1)*Lg)
    s, co = math.sin(alpha), math.cos(alpha)
    return Fpar*co*co + Fper*s*s, (Fper - Fpar)*s*co

def read_forces(f):
    d = np.loadtxt(f, comments="#", ndmin=2)
    n = len(d); tail = d[int(0.8*n):]
    F0 = d[0, 3]                                 # first sample: fluid still undisturbed
    m = tail[:, 1:4].mean(axis=0)
    h = len(tail)//2
    drift = (tail[h:, 3].mean() - tail[:h, 3].mean())/max(abs(m[2]), 1e-300) if h > 0 else float("nan")
    return m, drift, n, F0

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("sweep"); ap.add_argument("--rho", type=float, default=10.0)
    a_ = ap.parse_args(); rows = []
    for pj in sorted(glob.glob(os.path.join(a_.sweep, "*", "params.json"))):
        P = json.load(open(pj)); D = os.path.dirname(pj); ff = os.path.join(D, "DEM/post/forces_v1.txt")
        if not os.path.isfile(ff): print(f"  {P['name']}: no forces file yet"); continue
        (Fx, Fy, Fz), drift, n, F0 = read_forces(ff)
        al = math.radians(P["alpha"]); mu = a_.rho*P["nu"]
        Fh, Re = F_hs(a_.rho, P["nu"], P["U"], P["a"], P["c"], al)
        Fs, Flat = F_stokes(mu, P["U"], P["a"], P["c"], al)
        d = dEq(P["a"], P["c"]); dx = P["L"]/P["N"]
        rows.append(dict(name=P["name"], N=P["N"], dxd=dx/d, alpha=P["alpha"], lam=P["lam"], Re=Re,
                         F=Fz, Flat_meas=math.hypot(Fx, Fy), F_hs=Fh, F_stokes=Fs, Flat_stokes=abs(Flat),
                         r_hs=Fz/Fh, r_st=Fz/Fs, r0_hs=F0/Fh, drift=drift, samples=n))
    if not rows: sys.exit("no completed runs found")
    print(f"{'run':<12}{'dx/deq':>7}{'alpha':>6}{'lam':>5}{'Re':>8}{'F_meas':>11}{'/H-S':>7}{'/Stokes':>8}"
          f"{'F0/H-S':>8}{'lat meas':>10}{'lat Stokes':>11}{'drift':>8}")
    for r in rows:
        print(f"{r['name']:<12}{r['dxd']:>7.2f}{r['alpha']:>6.0f}{r['lam']:>5.0f}{r['Re']:>8.3f}{r['F']:>11.3e}"
              f"{r['r_hs']:>7.3f}{r['r_st']:>8.3f}{r['r0_hs']:>8.4f}{r['Flat_meas']:>10.2e}{r['Flat_stokes']:>11.2e}{100*r['drift']:>7.2f}%")
    # mesh series: ratio = r_inf - beta*(d/dx)  (self-induced velocity scales as d/dx)
    ms = [r for r in rows if r["name"].startswith("mesh_")]
    ms = list({round(r["dxd"], 3): r for r in ms}.values())
    if len(ms) >= 3:
        x = np.array([1/r["dxd"] for r in ms]); y = np.array([r["r_hs"] for r in ms])
        X = np.vstack([np.ones_like(x), x]).T; coef, res, *_ = np.linalg.lstsq(X, y, rcond=None)
        dof = len(x) - 2; s2 = float(((y - X@coef)**2).sum())/max(dof, 1)
        cov = s2*np.linalg.inv(X.T@X); from scipy.stats import t as tdist
        tq = tdist.ppf(0.975, max(dof, 1)); ci = tq*math.sqrt(cov[0, 0])
        print(f"\nmesh series ({len(ms)} meshes): F/F_H-S = {coef[0]:.4f} - {-coef[1]:.4f} (d_eq/dx)"
              f"   extrapolated residual {100*(coef[0]-1):+.2f} % (95 % CI +/- {100*ci:.2f} %)")
        if len(x) >= 4:
            q = np.polyfit(x, y, 2); print(f"  quadratic in d_eq/dx: extrapolated residual {100*(q[-1]-1):+.2f} %"
                                           f"  (difference = model-form uncertainty)")
    # in-cell position band at the coarsest mesh: particle moved from cell centre to cell face
    band = [r for r in rows if r["name"].startswith("off_")] + [r for r in rows if r["name"] == "mesh_N3"]
    if len(band) >= 2:
        v = np.array([r["r_hs"] for r in band])
        print(f"\nin-cell position (dx/deq = {band[0]['dxd']:.2f}, {len(band)} positions centre->face): "
              f"F/F_H-S from {v.min():.3f} to {v.max():.3f}, mean {v.mean():.3f}  "
              f"(position-dependent spread {100*(v.max()-v.min()):.1f} points)")
    json.dump(rows, open(os.path.join(a_.sweep, "summary.json"), "w"), indent=1)
    print(f"\nsummary written to {os.path.join(a_.sweep, 'summary.json')}")

if __name__ == "__main__":
    main()
