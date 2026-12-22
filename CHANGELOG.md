# Changelog

All notable changes to sq-cfdem. Versions follow [Semantic Versioning](https://semver.org/).

## [1.0.0] — 2026-12

First release. It accompanies the REM 2026 paper (see README, Citing). The release packages the
code state of 11 October 2026 with documentation, verification scripts and repaired cases.

### Fixed (found by the verification of the REM 2026 paper)
- **Drag reference area** (a3924ec). `HolzerSommerfeldDrag` multiplied C_D by the particle's
  projected area instead of the cross-section of the volume-equivalent sphere, so the orientation
  was counted twice. The lengthwise sphericity used the area normal to the flow instead of the mean
  longitudinal projected area. For λ = 2 the drag was 31 % too low along the flow and 20 % too
  high broadside. Spheres were not affected. Wet results from before this fix must be recomputed.
- **Torque prefactor** (e700ebd). `spheroidRotationTorque` used 8πμa²c instead of 8πμc³ with the
  resistance functions normalised by c, so every torque was too small by λ². The Jeffery period
  test could not see it, because the factor cancels in Yᴴ/Yᶜ.

### Fixed after the paper (do not affect the REM 2026 results)
- **Di Felice voidage correction** (a7fd939) in its standard form: the single-particle drag is
  evaluated with the superficial slip velocity, Reynolds number included, and multiplied by
  ε^−χ, as in CFDEMcoupling's `DiFeliceDrag`. At ε = 0.47 the old form over-predicted the drag
  correction about twofold (16.2 against 7.57). The REM 2026 cases ran with `voidageCorrection off`.
- **Void-fraction markers** (a7fd939): antipodal satellite points with exact centroid and volume
  conservation. The previous set tied radius to direction and shifted each particle's volume by
  about 11 % of c along its axis.
- **Periodic and walled domains** (698ca5c): markers are wrapped across periodic boundaries; the
  parts of particles outside the fluid domain (wall spheres) are left out; the global volume
  budget is written to the log.
- **Coupling exclusion** (688bb1f, 55fc54d): particles can be excluded from the fluid coupling
  (no volume, drag or torque) through a per-atom DEM property named by `couplingFlag`.
- **Unsupported shapes are refused** at start-up instead of silently using closures that do not
  apply (a7fd939).

### Added: dense-bed hydrodynamics
- `spheroidLubrication`: squeeze lubrication between spheroids, with the exact gap and film curvatures, and
  the film followed within each coupling interval. Unit-tested against sphere-sphere theory, Reynolds'
  equation and the exact speed at contact.
- `crowding Brinkman | none` (required) in `spheroidRotationTorqueProps`: torque in a crowded bed, the
  counterpart of the drag's voidage correction.
- `sqfoam new --lubrication on|off` (required), `--min-gap`, `--outer-gap`, `--crowding`; audits A13, A14.

### Fixed: fluid velocity at the particles
- Drag and torque take the fluid velocity, voidage and velocity gradient at each particle
  (`fluidInterpolation cellPoint;`, required, no default) instead of one value per cell, which
  locked sheared beds into blocks at low Stokes number.
- The fluid receives exactly minus the drag, in size and direction. `cfdemSolverPisoSQ` no longer uses
  the Ksl of `implicitCouple`.
- `sqfoam new --cells NX NY NZ`; audit A12; generated runs resume the fluid from its latest time.

### Added
- `cfdemSolverPisoSQ` solver and `Allwmake` building library and solver together.
- `sqfoam` command-line tool: case generator that builds consistent cases by construction, static
  audit (`sqfoam check`, A1–A11), coupling-liveness check, resumable runner, extraction and
  ParaView export. The liveness check reports output older than the case set-up as stale, and
  is not trusted while A1 or A4 fails. `install_sqfoam.sh` links the command to the repository's
  code, so `git pull` updates it.
- Unit tests of the closures, markers, periodic placement and case audit (`tests/`), with no
  OpenFOAM needed.
- Verification: V1 drag sweep (`run_v1_sweep.sh`, `analyze_v1_sweep.py`), torque-magnitude test
  (`verification/T_torque_magnitude/`), Jeffery-orbit fit (`fit_jeffery_v3.py`) with the
  reference orientation series of the paper run, and a README per test with its result.
- Documentation: README, `docs/INSTALL.md`, `KNOWN_ISSUES.md`, this changelog, `CITATION.cff`.

### Changed in this release
- Breaking: `couplingFlag` (in `couplingProperties`), `periodicDirections`
  (in `dividedSuperquadricProps`) and `voidageCorrection` (in `HolzerSommerfeldDragProps`) are
  required. The V1, V3 and V6 cases now state them.
- `spheroidLiftTorque` starts only with `experimental true;` (placeholder coefficients).
- V6 case repaired: its DEM script still contained `run ${N_STEPS}`, which would have made a run
  from the repository silently uncoupled; fluid gravity now matches the DEM script (zero); the wall
  spheres are excluded from the coupling; it starts from the placement restart.
- `install/04_build.sh` builds the LIGGGHTS shared library and the solver.
- Repository cleaned of build products, logs, dumps and restart files. The superseded smoke case
  `V1_stokes_settling/case1`, copies of the CFDEM Ergun tutorial and the V6 result file from the
  earlier comparison against the published table were removed (all remain in the git history).
- `CITATION.cff`: author name spelled Naamnh, as in the publications.

## Before 1.0.0

Development history from July 2026: first superquadric CFD–DEM run (49dee79), V1 and V3 first
passes, V6 dry limit, `sqfoam`, and the root cause of silent decoupling (73a82e8). See `git log`.
