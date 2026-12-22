# Installing the sq-cfdem stack

Tested on Ubuntu 18.04 (GCC 7, OpenMPI, 4 cores). The scripts in `install/` follow the same
steps. Expect about two hours for a first build, most of it OpenFOAM.

| Component | Version | Notes |
|---|---|---|
| OpenFOAM | 6 (openfoam.org) | Not 5.x, not the ESI v-releases |
| CFDEMcoupling-PUBLIC | OpenFOAM-6 branch | |
| LIGGGHTS-PUBLIC | 3.8.0 | `USE_SUPERQUADRICS = "ON"`, built as executable **and** shared library |
| sq-cfdem | this repository | library `libsqCfdem.so` and solver `cfdemSolverPisoSQ` |

## 1. System packages

    sudo apt-get install -y build-essential flex bison zlib1g-dev \
      libboost-system-dev libboost-thread-dev libopenmpi-dev openmpi-bin \
      gnuplot libreadline-dev libncurses-dev libxt-dev cmake git python3

`bash install/00_check_prereqs.sh` lists anything missing.

## 2. OpenFOAM-6

Ubuntu 18.04, packaged (fast):

    sudo sh -c "wget -O - https://dl.openfoam.org/gpg.key | apt-key add -"
    sudo add-apt-repository http://dl.openfoam.org/ubuntu
    sudo apt-get update && sudo apt-get install -y openfoam6

Other systems: build from source with `install/01_install_openfoam6.sh`. On GCC ≥ 10, use
g++-9 (`export WM_CC=gcc-9 WM_CXX=g++-9`) or an Ubuntu 20.04 container.

## 3. LIGGGHTS-PUBLIC and CFDEMcoupling-PUBLIC

    bash install/02_get_cfdem.sh        # clones both into ~/CFDEM and ~/LIGGGHTS

If you already run LIGGGHTS from a source tree, point `CFDEM_LIGGGHTS_SRC_DIR` at that tree
instead, so that the DEM executable and the coupled library are the same build.

Add the environment block printed by `bash install/03_env.sh` to `~/.bashrc`, adjust the paths,
and open a new shell. It sets the CFDEM variables and `SQCFDEM_DIR` (the path of this
repository). `cfdemSysTest` should then report the environment.

## 4. Build

    bash install/04_build.sh

The steps, in order:

1. **LIGGGHTS.** In `$CFDEM_LIGGGHTS_SRC_DIR/MAKE/Makefile.user` set
   `USE_SUPERQUADRICS = "ON"`. This defines the flags that the CFDEM superquadric dispatch and
   sq-cfdem depend on. Then build both targets:

       make auto -j$(nproc)
       make makeshlib && make -f Makefile.shlib auto -j$(nproc)

   CFDEMcoupling links against the shared library (`-llmp_auto`), so the executable alone is
   not enough.

2. **CFDEMcoupling.**

       cfdemCompCFDEMsrc && cfdemCompCFDEMsol

3. **sq-cfdem.**

       cd $SQCFDEM_DIR && ./Allwmake

   This builds `libsqCfdem.so` into `$FOAM_USER_LIBBIN` and `cfdemSolverPisoSQ` into
   `$FOAM_USER_APPBIN`. Always rebuild both after a change under `src/`. The solver constructs
   the cloud itself, so a solver built against an older class layout can corrupt memory at
   start-up. The solver's `Make/options` compiles with `-DMS -Dsuperquadrics_flag`.

4. **Checks.**

       bash tests/run_unit_tests.sh     # closures; needs only g++ and python3
       cfdemSysTest

## 5. The sqfoam driver (optional)

    cd sqfoam_tool && ./install_sqfoam.sh
    sqfoam doctor

`sqfoam doctor` writes `~/.sqfoam.conf` on first use. Edit the paths there if your layout
differs. The entries `DRY_RESTARTS`, `EXTRACT_PIPELINE` and `POSTPROCESS_PY` are only needed
by `sqfoam new` and `sqfoam extract` for the sheared-spheroid study (see the main README).

## 6. First run

Run the V3 case (a single free spheroid in shear, the shortest coupled case) and check it against
Jeffery's solution:

    cd $SQCFDEM_DIR/verification/V3_jeffery_orbit/caseV3
    bash runV3.sh
    python3 fit_jeffery_v3.py          # expect PASS, period within 1 % of 7.854 s

## Troubleshooting

| Symptom | Cause |
|---|---|
| Coupled results identical to a dry run; no `Time =` lines | `run N` with N > 0 in the DEM script (see KNOWN_ISSUES.md) |
| Fatal error at start-up naming `couplingFlag`, `periodicDirections`, `voidageCorrection` or `fluidInterpolation` | Required entry missing in `couplingProperties` (no defaults, on purpose) |
| Fatal error: blockiness / semi-axes / oblate | Shape outside the supported range (prolate spheroids and spheres only) |
| Crash or garbage at start-up after a library change | Solver not rebuilt: run `./Allwmake` |
| `cannot find -llmp_auto` | LIGGGHTS shared library not built (step 4.1) |
