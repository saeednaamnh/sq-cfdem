# Known issues and limitations (v1.0.0)

## Limitations of the models

- **Shapes.** Only prolate spheroids and spheres (blockiness n₁ = n₂ = 2, semi-axes a = b ≤ c).
  Anything else, including oblate spheroids, stops the run at start-up with the reason.
- **Drag closure in the Stokes regime.** Hölzer–Sommerfeld (2008) differs from the exact Stokes
  drag of a spheroid by up to about 11 % and under-predicts the orientation dependence (broadside
  to axial ratio 1.07 at λ = 5 against an exact 1.33). It has no lateral force; for λ = 2 at 45°
  the exact lateral force is about 7 % of the drag.
- **Self-disturbance is not corrected.** The steady drag falls below the closure because the
  particle slows the fluid in its own cell: F/F_HS = 1/(1 + β d_eq/Δx) with β = 1.62 ± 0.13
  (Re_p ≈ 0.06; smaller at higher Re). The deficit is 12 % at Δx/d_eq = 9.9 and grows as the mesh
  is refined. A self-induced velocity correction (Balachandar et al. 2019) is not implemented.
- **Lift and pitching torque** (`spheroidLiftTorque`) use placeholder coefficients and are not
  verified. The model refuses to start unless `experimental true;` is set in its dictionary.
- **No dense-flow verification.** A packed or fluidised bed of spheroids with significant fluid
  forces (V4, V5) has not been run. The void fraction and the voidage-corrected drag have so far
  been tested only through unit tests and in the dry limit.
- **Results depend on the fluid mesh near walls and at strong coupling.** The fluid velocity is
  interpolated linearly between cells about 3 particle diameters wide. Where drag is strong the
  fluid follows the mean particle velocity, and gradients sharper than a cell (the layer next to a
  wall) are not resolved. Repeat strongly coupled runs on a second mesh (`sqfoam new --cells`).
- **Lubrication is the leading squeeze term only** (`spheroidLubrication`). The 1/h force of approach and
  separation is exact for the gap and curvatures of two spheroids; the log(1/h) terms of sliding, rolling
  and spinning are left out, the fluid viscosity is taken as uniform, and there is no lubrication between
  grains and excluded particles (wall spheres). Its forces do not appear in LIGGGHTS `stress/atom`.
  Report the sensitivity to `minGap`: with outerGap 0.1 and minGap 0.001 two equal spheres stop
  rebounding at a pair impact Stokes number of 9.3, close to the value of about 10 seen in experiments with
  spheres on walls (Joseph et al. 2001).
- **Torque in a crowded bed is an estimate.** `crowding Brinkman` multiplies the isolated-spheroid torque by
  the factor of a sphere rotating in a Brinkman medium, with the permeability implied by the drag closure.
  It has not been compared with resolved simulations of dense spheroid beds.
- **Lift reaction.** The experimental lift model acts on the particles only; the fluid does not
  receive its reaction.
- **Void fraction in parallel runs.** Satellite points that fall in cells of another processor are
  deposited in the particle's own centre cell, so no volume is lost but its location near processor
  boundaries is approximate. The log reports how many points this affects (`on another
  processor`). Serial runs and points away from processor boundaries are exact.
- **λ = 5 torque magnitude** was not tested (the particle did not fit the small test cell).

## Practical issues

- **The DEM script must not run its own time loop.** Under CFDEM the CFD solver owns the time
  loop and issues `run <couplingInterval>` to LIGGGHTS. A `run N` (N > 0) in the DEM input script
  executes the whole simulation while the cloud is being constructed: the fluid is never solved,
  no force is exchanged, and the run still finishes without an error, with plausible output.
  End the DEM script with `run 0`. `sqfoam new` writes cases this way and `sqfoam check` (A4)
  refuses an active `run N`.
- **Check that a run was coupled.** The absence of an error is not evidence of coupling. Compare
  the granular temperature of the coupled run with a dry run of the same case at the same step:
  identical values mean the fluid does no work. `sqfoam check` does this. Checksums of dump files
  are not reliable mid-run.
- **Gravity on one side only.** Gravity in `constant/g` but not in the DEM script (or the reverse)
  gives a one-sided buoyancy that restructures a bed at strong coupling. `sqfoam check` (A2) flags it.
- **Rebuild library and solver together.** The solver constructs the cloud, so a library rebuilt
  alone can corrupt memory at start-up. Use `./Allwmake`.
- **Required dictionary entries have no defaults:** `couplingFlag`, `periodicDirections`
  (must match the mesh's cyclic patches; `sqfoam check` A9), `voidageCorrection` and
  `fluidInterpolation` (in both the drag and the torque dictionary; `sqfoam check` A12) and `crowding`
  (torque; A13).
- **Angular velocity cannot be set** on superquadric particles in LIGGGHTS 3.8.0, so spin-down
  tests are not possible.
- **One coupled run at a time** on a 4-core machine.

## Resolved

- *Particles locked into blocks by the fluid mesh* (December 2026). Drag and torque used one fluid
  velocity and gradient per cell. In a sheared bed the grains then feel a staircase; in runs of the
  shear cell with five cells across the gap at St = 1 and 3 they moved as rigid blocks, one per
  layer of cells, with nearly all the shear at the cell faces. At St = 10 an effect cannot be
  excluded. Coupled shear runs made before this fix at St of about 10 and below should be repeated.
  Single-particle checks in uniform flow or uniform shear (V1, V3) are not affected. Fixed by
  `fluidInterpolation cellPoint;`.
- *Reaction of the drag on the fluid* (December 2026). CFDEMcoupling's `implicitCouple` returns
  |ΣF|/|U − Us| · (Us − U): the size of the drag, but the direction of Us − U. The solver now uses the
  particle-by-particle sum, which equals minus the drag; the balance is checked at every call.

- *CFD fields not written in coupled runs* (July 2026). This was a symptom of the `run N` problem
  above, root-caused in 73a82e8: with the DEM script owning the time loop the CFD loop never ran.
  Fixed by ending the DEM script with `run 0`.
