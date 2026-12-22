# sq-cfdem — superquadric (spheroid) particles for CFDEMcoupling

sq-cfdem adds non-spherical particles to unresolved CFD–DEM in the OpenFOAM/LIGGGHTS ecosystem.
It is an add-on library and solver for **CFDEMcoupling-PUBLIC** (OpenFOAM-6 branch) and
**LIGGGHTS-PUBLIC 3.8.0** with superquadrics. OpenFOAM, CFDEMcoupling and LIGGGHTS are used
unmodified.

CFDEMcoupling-PUBLIC contains the interfaces for superquadric coupling (the `quat()`,
`shapeArray()` and `blockiness()` accessors, the `<model>Superquadric` dispatch and the
`registerFieldsToDEM()` exchange), but not the models behind them. sq-cfdem provides them under
GPLv3:

| Component | Selection keyword | What it does |
|---|---|---|
| `cfdemCloudRotationSuperquadric` | `particleShapeType superquadric;` | Particle cloud carrying orientation (quaternion), shape and angular velocity; pushes the hydrodynamic torque to LIGGGHTS |
| `HolzerSommerfeldDrag` | force model | Orientation-dependent drag of Hölzer & Sommerfeld (2008), referred to the volume-equivalent sphere; optional Di Felice (1994) voidage correction |
| `spheroidRotationTorque` | force model | Hydrodynamic torque from the exact rotational resistance functions of a prolate spheroid (Kim & Karrila): rotation relative to the fluid plus the strain-rate (Jeffery) term |
| `dividedSuperquadric` | `voidFractionModel divided;` (with `particleShapeType superquadric`) | Void fraction from satellite points filling the spheroid; periodic wrapping; parts outside the fluid domain excluded |
| `engineSuperquadric` | locate model | Shape-aware cell location |
| `spheroidLiftTorque` | force model | Lift and pitching torque. **Experimental**: placeholder coefficients, off unless explicitly enabled |
| `cfdemSolverPisoSQ` | solver | `cfdemSolverPiso` built against the superquadric cloud |
| `sqfoam` | command-line tool | Case generator, static case audit, coupling-liveness check, runner and post-processing |

## Scope and status (v1.0.0)

**Supported particles:** prolate spheroids and spheres, i.e. superquadrics with blockiness
n₁ = n₂ = 2 and semi-axes a = b ≤ c. Other shapes, including oblate spheroids, are refused at
start-up, because the closures are not valid for them.

**Verified:** the implementation is checked against exact single-particle solutions and a
dry-limit regression (see [Verification](#verification)).

**Not yet done:**
- A dense, many-particle case with significant fluid forces, such as a packed or fluidised bed of
  spheroids compared with a non-spherical Ergun correlation. This is the most important next test.
- Lift is not verified (see the table above).
- The self-disturbance correction is not in the code. The drag deficit it would remove is
  quantified below.

See [KNOWN_ISSUES.md](KNOWN_ISSUES.md) for the rest.

## Verification

All results are from the REM 2026 paper (see [Citing](#citing)). The cases and analysis scripts
are in [`verification/`](verification/).

| Test | Reference | Result |
|---|---|---|
| V0 packed bed of spheres | Ergun | within scatter |
| V1 drag on a fixed spheroid, first coupling step | Hölzer–Sommerfeld closure | < 10⁻⁶ in all 24 runs (α = 0–90°, λ = 1, 2, 3, 5, Re_p = 0.057–10) |
| V1 steady drag deficit (self-disturbance) | F/F_HS = 1/(1 + β d_eq/Δx) | β = 1.62 ± 0.13, all 7 meshes within 0.02 |
| T torque magnitude, Xᶜ | exact (Kim & Karrila) | +0.01 % |
| T torque magnitude, Yᶜ ± Yᴴ | exact (Kim & Karrila) | +0.3 % / −2.3 % (λ = 2, 3) |
| V3 Jeffery orbit, free spheroid (λ = 2) | Jeffery (1922) | period +0.25 %, 0.06° r.m.s. |
| V6 dry limit, 3804 spheroids (λ = 3) | pure-DEM run, same configuration | −0.03 % in the flow–orientation coefficient |

Two properties of the closures, not of the code, are worth knowing before you use it:
- **Stokes regime.** At Re_p = 0.057 the Hölzer–Sommerfeld drag differs from the exact Stokes
  drag of a spheroid by up to about 11 %. It also has no lateral force; for λ = 2 at 45° the exact
  lateral force is about 7 % of the drag.
- **Self-disturbance.** The steady drag falls below the closure because the particle slows the
  fluid in its own cell. The deficit is 12 % at Δx/d_eq = 9.9 and Re_p ≈ 0.06, and it falls with
  Reynolds number (7 % at Re_p = 1, 2 % at Re_p = 10). Refining the mesh makes it larger.

Closure-level unit tests (geometry, sphericities, drag, resistance functions, Di Felice exponent,
void-fraction markers, periodic placement, case audit) need only a C++14 compiler and Python 3:

    bash tests/run_unit_tests.sh

## Requirements

- Linux (tested on Ubuntu 18.04 with 4 cores), GCC, OpenMPI
- OpenFOAM-6 (openfoam.org)
- CFDEMcoupling-PUBLIC, OpenFOAM-6 branch
- LIGGGHTS-PUBLIC 3.8.0, built as a shared library with `USE_SUPERQUADRICS = "ON"`
- Python ≥ 3.6 for `sqfoam`; numpy and scipy for some analysis scripts

## Installation

Step-by-step instructions, including the fixes needed during the original bring-up, are in
[docs/INSTALL.md](docs/INSTALL.md). In short, once OpenFOAM-6, LIGGGHTS (superquadrics on,
shared library) and CFDEMcoupling are built and their environment is loaded:

    git clone https://github.com/saeednaamnh/sq-cfdem.git
    cd sq-cfdem
    ./Allwmake                         # library libsqCfdem.so and solver cfdemSolverPisoSQ
    bash tests/run_unit_tests.sh
    (cd sqfoam_tool && ./install_sqfoam.sh) && sqfoam doctor

Rebuild **both** the library and the solver after any change under `src/`. `Allwmake` does this.
The solver constructs the cloud itself, so a stale solver can corrupt memory at start-up.

## Using it in a case

Run the case with `cfdemSolverPisoSQ`, which links `libsqCfdem.so`. In
`constant/couplingProperties`:

    particleShapeType   superquadric;
    voidFractionModel   divided;          // dispatched to dividedSuperquadric
    locateModel         engine;
    couplingFlag        none;             // or the name of a DEM per-atom property (1 coupled, 0 excluded)

    forceModels ( HolzerSommerfeldDrag spheroidRotationTorque gradPForce viscForce );

    dividedSuperquadricProps
    {
        alphaMin            0.10;
        nSatellites         64;
        maxCellsPerParticle 30;
        periodicDirections  (1 1 0);      // 1 for each cyclic direction of the mesh; must match it
    }
    HolzerSommerfeldDragProps { velFieldName "U"; voidfractionFieldName "voidfraction"; voidageCorrection off; fluidInterpolation cellPoint; }
    spheroidRotationTorqueProps { velFieldName "U"; fluidInterpolation cellPoint; crowding none; }
    // optional, add spheroidLubrication to forceModels (gaps in volume-equivalent diameters):
    spheroidLubricationProps { minGap 0.001; outerGap 0.1; rhoParticle 1; }

`couplingFlag`, `periodicDirections`, `voidageCorrection`, `fluidInterpolation` and `crowding` have no defaults. Leaving one out
stops the run at start-up, so a case cannot silently use the wrong setting.

In the LIGGGHTS input script:

    atom_style  superquadric
    fix  cfd  all        couple/cfd couple_every 100 mpi
    fix  cfd2 <group>    couple/cfd/force/implicit transfer_torque yes
    fix  integrate <group> nve/superquadric integration_scheme 1
    ...
    run 0                                 # never "run N" with N > 0: the CFD solver drives the time loop

Put the coupling fix on the same group as the integrator. A `run N` left in the DEM script runs
the whole simulation while the cloud is being built, so the fluid is never solved and no error is
raised. See [KNOWN_ISSUES.md](KNOWN_ISSUES.md) and `sqfoam check` below.

Working examples are the verification cases in [`verification/`](verification/).

## sqfoam

`sqfoam` builds coupled cases that are consistent by construction and checks them before and
during a run:

    sqfoam doctor                 # is the stack in place?
    sqfoam new   --shape prolate_3 --St 100
    sqfoam check <case>           # static audit (A1-A11) and, while running, the coupling-liveness test
    sqfoam run   <case>           # resumable background run
    sqfoam status | extract | viz <case>

`sqfoam new` was written for the sheared-spheroid study that this code accompanies. It builds a
case from a *dry DEM baseline* (a LIGGGHTS shear-cell script and its placement restart), which you
supply through `~/.sqfoam.conf`. `sqfoam check` works on any case. Full reference:
[sqfoam_tool/README_sqfoam.md](sqfoam_tool/README_sqfoam.md).

**Coupling-liveness check.** Run the same case without fluid and compare the granular
temperature at the same step. Identical values mean that the fluid does no work, whatever the
logs say. `sqfoam check` does this.

## Repository layout

    src/sqCfdem/                  the library (models above; closures in common/spheroidGeometry.H)
    applications/cfdemSolverPisoSQ/   the coupled solver
    sqfoam_tool/                  case generator and checks
    tests/                        unit tests (no OpenFOAM needed)
    verification/                 V0, V1, T, V3, V6 cases and analysis; V2, V4, V5, V7 planned
    install/                      scripts for the stack (see docs/INSTALL.md)
    docs/                         installation guide, original design document
    patches/                      notes on the LIGGGHTS side (no patch needed)

## Citing

If you use sq-cfdem, please cite the paper and the software (see [CITATION.cff](CITATION.cff)):

> S. Naamnh and R. Alwardat, "An Open-Source Superquadric CFD–DEM Solver for Non-Spherical
> Particle–Fluid Systems: Code Verification and a Diagnostic for Silent Decoupling,"
> International Conference on Research and Education in Mechatronics (REM), 2026.

## License

GPLv3 (see [COPYING](COPYING)), as CFDEMcoupling and LIGGGHTS.

## Acknowledgement

Computational resources: Jordan Design and Development Bureau (JODDB), Amman, Jordan.
