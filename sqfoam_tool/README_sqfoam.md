# sqfoam — one-command driver for sq-cfdem

After the stack is built (docs/INSTALL.md in the repository root) and `./install_sqfoam.sh` run:

    sqfoam doctor                          # check everything is in place
    sqfoam new --shape prolate_3 --St 100  # generate a case
    sqfoam run  prolate_3_St100            # launch (resumable, background)
    sqfoam status prolate_3_St100          # alive? how far? how many frames?
    sqfoam extract prolate_3_St100         # phi, psi, i1... vs Table I
    sqfoam viz  prolate_3_St100            # ParaView ellipsoid VTK/PVD
    sqfoam grid --full                     # generate all 24 St x aspect cases

Config: ~/.sqfoam.conf (paths to LIGGGHTS, dry restarts, extraction pipeline,
postprocess_shear.py). `sqfoam doctor` creates it; edit if your paths differ.

What each case contains: a coupling-transformed copy of your in_shear.lmp,
a matched OpenFOAM case (mesh, fields, dictionaries), a symlinked placement
restart (particle-for-particle with Table I), and a resumable run.sh.

Runs survive interruption: `sqfoam run <case>` resumes from the last shear
checkpoint automatically. One coupled job per 4 cores — don't run two at once.

## Scope

`sqfoam new`, `grid` and `extract` were written for the sheared-spheroid study this code
accompanies: they build a coupled case from a dry DEM baseline (a LIGGGHTS shear-cell script and
its placement restart, per shape) and compare against the dry results. Point `DRY_RESTARTS`,
`EXTRACT_PIPELINE` and `POSTPROCESS_PY` in `~/.sqfoam.conf` at your own baseline. `doctor`,
`check`, `run`, `status`, `viz` and `viz-cfd` work on any case.

## sqfoam check

Static audit before launch (each line OK, WARN or FAIL):

| id | checks |
|---|---|
| A1 | coupling fix present and on the integrator's group |
| A2 | fluid and DEM gravity identical |
| A3 | fluid wall velocities match the DEM walls |
| A4 | no active `run N` in the DEM script |
| A5 | `voidageCorrection` stated |
| A6 | `spheroidRotationTorque` present |
| A7 | lift model off, or explicitly experimental |
| A8 | DEM semi-axes match the requested shape |
| A9 | `periodicDirections` match the mesh's cyclic patches |
| A10 | wall groups excluded through `couplingFlag` |
| A11 | starting restart copied, not linked |
| A12 | fluid velocity and gradient interpolated to the particles (`fluidInterpolation cellPoint`) |
| A13 | torque `crowding` stated and consistent with the drag voidage correction |
| A14 | lubrication present (warning if not) |

During or after a run it also performs the coupling-liveness test against the dry baseline at the
same step. The checks are written for shear-cell cases; for single-particle cases (V1, T, V3)
A1–A3 report FAIL or WARN by design, because those particles are fixed and there are no walls.

Full command reference: `docs/sqfoam_commands_reference.txt`.
