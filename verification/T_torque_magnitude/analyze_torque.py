#!/usr/bin/env python3
"""
analyze_torque.py -- torque on a fixed spheroid at the centre of simple shear, against the
exact resistance functions of a prolate spheroid (Kim & Karrila 1991):
   axis along y:  T_y = 8 pi mu c^3 X^C        (gamma/2)
   axis along z:  T_y = 8 pi mu c^3 (Y^C+Y^H)  (gamma/2)
   axis along x:  T_y = 8 pi mu c^3 (Y^C-Y^H)  (gamma/2)
Shear rate, viscosity and density are read from each case's own files.

  python3 analyze_torque.py <torque dir>
"""
import glob, json, math, os, re, sys
import numpy as np

def resist(lam):
    e = math.sqrt(1 - 1/lam**2); L = math.log((1+e)/(1-e))
    XC = (4/3)*e**3*(1-e*e)/(2*e-(1-e*e)*L); YC = (4/3)*e**3*(2-e*e)/(-2*e+(1+e*e)*L)
    YH = (4/3)*e**5/(-2*e+(1+e*e)*L)
    return XC, YC, YH

def read_torque(f):
    d = np.loadtxt(f, comments="#", ndmin=2)        # t Tx Ty Tz, from f_hdtorque
    return d[:, 0], d[:, 1:4]

def case_props(D):
    s = open(os.path.join(D, "CFD/0/U")).read()
    ut = float(re.search(r"wallTop\s*\{[^}]*uniform\s*\(\s*(\S+)", s).group(1))
    ub = float(re.search(r"wallBottom\s*\{[^}]*uniform\s*\(\s*(\S+)", s).group(1))
    zs = [float(m) for m in re.findall(r"\(\s*\S+\s+\S+\s+(\S+)\s*\)", open(os.path.join(D, "CFD/system/blockMeshDict")).read().split("vertices")[1].split(");")[0])]
    nu = float(re.search(r"nu\s+nu\s*\[[^\]]*\]\s*(\S+);", open(os.path.join(D, "CFD/constant/transportProperties")).read()).group(1))
    rho = float(re.search(r"internalField\s+uniform\s+(\S+);", open(os.path.join(D, "CFD/0/rho")).read()).group(1))
    return (ut-ub)/(max(zs)-min(zs)), rho*nu

def main():
    if len(sys.argv) != 2: sys.exit(__doc__)
    rows = []
    XC, YC, YH = resist(1.0001); assert abs(XC-1) < 1e-3 and abs(YC-1) < 1e-3   # sphere limit
    for pj in sorted(glob.glob(os.path.join(sys.argv[1], "*", "params.json"))):
        P = json.load(open(pj)); D = os.path.dirname(pj); f = os.path.join(D, "DEM/post/torque_v3.txt")
        if not os.path.isfile(f): print(f"  {P['name']}: no torque_v3.txt yet"); continue
        t, T = read_torque(f); n = len(t); tail = T[int(0.8*n):]
        Ty = tail[:, 1].mean(); h = len(tail)//2
        if Ty == 0.0: print(f"  {P['name']}: torque is exactly zero -- not transferred; check the run"); continue
        drift = (tail[h:, 1].mean()-tail[:h, 1].mean())/abs(Ty) if h else float("nan")
        g, mu = case_props(D); XC, YC, YH = resist(P["lam"])
        coef = {"y": XC, "z": YC+YH, "x": YC-YH}[P["axis"]]
        Tex = 8*math.pi*mu*P["c"]**3*coef*g/2
        rows.append(dict(name=P["name"], lam=P["lam"], axis=P["axis"], tests={"y": "X^C", "z": "Y^C+Y^H", "x": "Y^C-Y^H"}[P["axis"]],
                         Ty=Ty, T_exact=Tex, ratio=Ty/Tex, off_axis=float(np.hypot(tail[:, 0].mean(), tail[:, 2].mean())/abs(Ty)),
                         drift=drift, gdot=g, mu=mu, samples=n))
    print(f"{'run':<10}{'lam':>4}{'axis':>5}{'tests':>10}{'T_y meas':>12}{'T_y exact':>12}{'ratio':>8}{'off-axis':>9}{'drift':>8}")
    for r in rows:
        print(f"{r['name']:<10}{r['lam']:>4.0f}{r['axis']:>5}{r['tests']:>10}{r['Ty']:>12.4e}{r['T_exact']:>12.4e}"
              f"{r['ratio']:>8.4f}{r['off_axis']:>9.1e}{100*r['drift']:>7.2f}%")
    if rows: print(f"\nshear rate {rows[0]['gdot']:.4f} 1/s, viscosity {rows[0]['mu']:.4e} Pa s (read from the case)")
    json.dump(rows, open(os.path.join(sys.argv[1], "torque_summary.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
