# V6 — dry-limit regression in a sheared spheroid assembly

**Purpose.** The complete coupled path, running live for 10⁵ fluid iterations, must not perturb
the particle dynamics when the interphase force vanishes.

**Case** (`caseV6/`). 3804 prolate spheroids, λ = 3, between two layers of wall spheres moving
at ±1 (cyclic in x and y), the configuration of the dry DEM study in Naamnh (2026). The fluid
density is reduced by three orders of magnitude, so fluid forces are about 10⁻⁶ of the contact
forces while the fluid solver stays active.

    cd caseV6 && bash runV6.sh                # placement (dry), then the coupled shear run
    bash runV6_resume.sh                      # resume from the last shear checkpoint

Outputs go to `DEM/results/shear/` in the format of the dry pipeline.

**Reference.** A pure-DEM run of the identical configuration, analysed with the same pipeline.

**Result (REM 2026).** Flow–orientation coupling coefficient 1.1778 (coupled) against 1.1782
(pure DEM), −0.03 %; orientation-tensor components within 0.1 %.

**Changes since the paper run (v1.0).**
- The wall spheres are excluded from the coupling through `couplingFlag cfdCoupled` (they take no
  volume, drag or torque), as `sqfoam new` now does for every shear case. In the dry limit this
  makes no measurable difference; re-run before quoting new numbers.
- Fluid gravity is set to zero to match the DEM script (`sqfoam check` A2).
- The DEM script's `run ${N_STEPS}` is disabled: under CFDEM the CFD solver owns the time loop.
  The previously committed script still had it, so a run from the repository would have been
  silently uncoupled (see KNOWN_ISSUES.md).
