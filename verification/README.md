# Verification

Each test isolates one part of the implementation and compares it with an exact or
independently known answer. Results are those of the REM 2026 paper unless stated.

| Test | Folder | Checks | Reference | Result |
|---|---|---|---|---|
| V0 | `V0_sphere_regression` | spheres unchanged | Ergun | within scatter |
| V1 | `V1_stokes_settling` | drag model and its coupling; self-disturbance | Hölzer–Sommerfeld; exact Stokes | first step < 10⁻⁶; β = 1.62 ± 0.13 |
| T | `T_torque_magnitude` | torque magnitudes Xᶜ, Yᶜ ± Yᴴ | Kim & Karrila | +0.01 %, +0.3 %, −2.3 % |
| V3 | `V3_jeffery_orbit` | free rotation, torque path end to end | Jeffery (1922) | period +0.25 % |
| V6 | `V6_dry_limit_shear_cell` | full coupled path in the dry limit | pure-DEM run | −0.03 % |
| V2 | `V2_fixed_spheroid_ReSweep` | drag, lift, torque at Re up to 100 | DNS fits | planned |
| V4 | `V4_packed_bed_rods` | dense bed of spheroids | non-spherical Ergun | planned (most important next test) |
| V5 | `V5_fluidized_bed_rods` | fluidised elongated particles | experiments | planned |
| V7 | `V7_convergence_study` | satellite count, smoothing length | plateau | planned |

Unit tests of the closures themselves (no OpenFOAM needed): `bash tests/run_unit_tests.sh`.

Rules for every coupled case:
- One coupled run at a time on a 4-core machine; two runs starve each other.
- The DEM script must end with `run 0` (never `run N`, N > 0).
- After a coupled run, confirm it was coupled: `sqfoam check <case>`, or compare a bulk quantity
  with a dry run of the same case at the same step.
- The cases need their `CFD/0/` initial fields (U, p, voidfraction, Ksl, Us, rho, ...).
