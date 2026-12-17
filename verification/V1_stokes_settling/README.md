# V1 — drag on a fixed spheroid

(The folder name is historical: the particle is held fixed in a uniform stream, it does not settle.)

**Purpose.** Check the drag model and its coupling: the force the solver applies must equal the
Hölzer–Sommerfeld closure, and the steady drag deficit of unresolved CFD–DEM must be quantified.

**Case** (`caseV1/`). One spheroid, volume-equivalent radius 0.855 mm, held fixed (no integrator)
at a cell centre of a 51 mm square duct with slip walls, uniform inflow along z.
ρ_f = 10 kg m⁻³, ν = 1.5 × 10⁻³ m² s⁻¹, Δt_CFD = 5 × 10⁻⁴ s, Δt_DEM = 10⁻⁵ s.
The force is read from the coupling property `dragforce` (`DEM/post/forces_v1.txt`).

**Sweep** (`run_v1_sweep.sh`, 24 runs, one coupled run at a time):

| set | what varies |
|---|---|
| mesh | N = 3–19 cells across, Δx/d_eq = 9.9 … 1.6, α = 0 |
| offset | particle moved from the cell centre to the cell face |
| alpha | α = 30, 45, 60, 90° (λ = 2) |
| lam | λ = 3, 5 at α = 0, 90° |
| re | Re_p = 1, 10 at α = 0, 90° |
| sphere | λ = 1 control |

    bash run_v1_sweep.sh caseV1 runs all      # finished runs are skipped on a re-run
    python3 analyze_v1_sweep.py runs          # table, mesh-series fit, runs/summary.json

**References.** The closure, evaluated independently in `analyze_v1_sweep.py`, and the exact
Stokes drag and lateral force of a prolate spheroid (Oberbeck/Perrin; Happel & Brenner).

**Results (REM 2026).**

- *Implementation:* first-step force (undisturbed fluid) equals the closure to better than
  10⁻⁶ in all 24 runs (`F0/H-S` column).
- *Self-disturbance:* steady F/F_HS = 1/(1 + β d_eq/Δx), β = 1.62 ± 0.13, all seven meshes
  within 0.02. Deficit 12 % at Δx/d_eq = 9.9 and Re_p = 0.057, the same within about 2 points for
  all orientations, aspect ratios and in-cell positions; 7 % at Re_p = 1 and 2 % at Re_p = 10.
- *Closure vs exact Stokes (a property of the closure, not of the code):* +9 to +11 % with the
  axis along the flow; −1, −4 and −11 % broadside for λ = 2, 3, 5; no lateral force, whereas the
  exact lateral force reaches 7 % of the drag at 45° for λ = 2.

**Pass gates for a re-run:** `F0/H-S` = 1.0000 ± 10⁻⁴ in every run; steady ratios within 0.02 of
the β = 1.62 model.
