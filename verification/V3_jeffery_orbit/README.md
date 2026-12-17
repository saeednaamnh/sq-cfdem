# V3 — Jeffery orbit of a free spheroid

**Purpose.** End-to-end check of the torque path (model → `hdtorque` → LIGGGHTS integrator) for a
freely rotating particle.

**Case** (`caseV3/`). One spheroid, λ = 2 (a = 0.6785 mm, c = 1.357 mm), released at 45° in
simple shear, γ̇ = 2 s⁻¹, in a 20 mm periodic cube (cyclic in x and y, moving walls in z),
4 × 4 × 4 cells, 12 s. Exact Jeffery period T = 2π(λ + 1/λ)/γ̇ = 7.854 s.

    cd caseV3 && bash runV3.sh
    python3 fit_jeffery_v3.py                 # the analysis used for the paper
    python3 analyze_v3.py                     # quick swept-angle estimate (biased, see below)

**Analysis.** `fit_jeffery_v3.py` fits Jeffery's solution with its shape fixed by λ and the
period, phase and a constant angle offset free, after discarding the first second while the
shear flow develops. The swept-angle estimate of `analyze_v3.py` is biased when the window holds
a non-integer number of half-tumbles, because the rotation rate is strongly non-uniform.

**Results.**

| | period | deviation | r.m.s. |
|---|---|---|---|
| REM 2026 paper | 7.874 s | +0.25 % | 0.06° |
| `fit_jeffery_v3.py` on `reference/quat_v3_REM2026.txt` (the paper run, 2.85 half-tumbles) | 7.871 s | +0.22 % | 0.07° |
| swept-angle estimate, same data | 7.716 s | −1.75 % | — |

The axis stays in the shear plane (k_y = 0 throughout).

**Pass gate:** |deviation| ≤ 1 % with r.m.s. ≤ 0.5°.
