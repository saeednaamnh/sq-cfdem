#!/usr/bin/env python3
"""
fit_jeffery_v3.py - V3: fit Jeffery's solution to the orientation of a free spheroid in shear.

This is the analysis used for the REM 2026 paper (+0.25 %). It replaces the swept-angle
period estimate of analyze_v3.py, which is biased when the window holds a non-integer number
of half-tumbles (Jeffery's rotation rate is strongly non-uniform; that estimate gives -1.8 %).

Model: in the flow-gradient plane the in-plane angle of the symmetry axis follows
    theta(t) = s * F(2 pi t / T + kappa) + c,   F(psi) = unwrapped atan(r tan psi),
with r = lambda or 1/lambda (depends on the angle reference) and s = +-1 the sense of rotation.
The SHAPE of the orbit is fixed by lambda; the period T, the phase kappa and a constant angle
offset c (the branch of the unwrapped angle plus any small offset left by the start-up) are fitted.

Usage: python3 fit_jeffery_v3.py [--dump DEM/post/quat_v3.txt] [--gdot 2.0] [--lam 2.0]
                                 [--dt-per-step 1e-5] [--discard 1.0]
Reference data of the paper run: reference/quat_v3_REM2026.txt
Needs numpy and scipy.
"""
import argparse, math, os, sys
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_v3 import frames, axis


def F(psi, r):
    """atan(r tan psi), continuous in psi."""
    return psi + np.arctan2((r - 1.0) * np.sin(psi) * np.cos(psi),
                            np.cos(psi) ** 2 + r * np.sin(psi) ** 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", default="DEM/post/quat_v3.txt")
    ap.add_argument("--gdot", type=float, default=2.0)
    ap.add_argument("--lam", type=float, default=2.0)
    ap.add_argument("--dt-per-step", type=float, default=1e-5)
    ap.add_argument("--discard", type=float, default=1.0,
                    help="seconds discarded while the shear flow develops")
    a = ap.parse_args()

    fr = frames(a.dump)
    t = np.array([s * a.dt_per_step for s, _ in fr])
    k = np.array([axis(q) for _, q in fr])
    th = np.unwrap(np.arctan2(k[:, 0], k[:, 2]))
    m = t >= a.discard
    t, th = t[m], th[m]
    if len(t) < 20:
        sys.exit("not enough samples after the discarded start-up")

    T_j = 2 * math.pi / a.gdot * (a.lam + 1.0 / a.lam)
    n_half = abs(th[-1] - th[0]) / math.pi
    T0 = (t[-1] - t[0]) / max(n_half / 2.0, 1e-9)          # swept-angle estimate, start value

    best = None
    for r in (a.lam, 1.0 / a.lam):
        for s in (1.0, -1.0):
            def resid(p):
                T, kap, c = p
                return th - (s * F(2 * math.pi * t / T + kap, r) + c)
            for kap0 in np.linspace(0, 2 * math.pi, 24, endpoint=False):
                c0 = float(np.mean(th - s * F(2 * math.pi * t / T0 + kap0, r)))
                res = least_squares(resid, [T0, kap0, c0])
                rms = math.sqrt(float(np.mean(res.fun ** 2)))
                if best is None or rms < best[0]:
                    best = (rms, res.x[0], res.x[1], r, s)

    rms, T, kap, r, s = best
    dev = (T / T_j - 1) * 100
    print(f"samples {len(t)} after t >= {a.discard} s, {n_half:.2f} half-tumbles")
    print(f"swept-angle estimate   T = {T0:.4f} s ({(T0 / T_j - 1) * 100:+.2f} %, biased)")
    print(f"Jeffery fit            T = {T:.4f} s   rms {math.degrees(rms):.3f} deg"
          f"   (r = {r:g}, sense {s:+.0f})")
    print(f"Jeffery exact          T = {T_j:.4f} s   (gdot {a.gdot}, lambda {a.lam})")
    print(f"deviation {dev:+.2f} %   [pass gate |dev| <= 1 % with rms <= 0.5 deg]")
    print("VERDICT:", "PASS" if abs(dev) <= 1.0 and math.degrees(rms) <= 0.5 else "FAIL")


if __name__ == "__main__":
    main()
