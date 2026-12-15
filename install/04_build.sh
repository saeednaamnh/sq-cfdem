#!/bin/bash
# Build order matters: LIGGGHTS (superquadrics ON, executable AND shared library)
# -> CFDEMcoupling -> sq-cfdem library + solver. Load the environment of 03_env.sh first.
set -e
: "${SQCFDEM_DIR:?set SQCFDEM_DIR (see install/03_env.sh)}"
# 1) LIGGGHTS with superquadrics: executable and the shared library CFDEM links against
cd "$CFDEM_LIGGGHTS_SRC_DIR"
grep -q 'USE_SUPERQUADRICS *= *"ON"' MAKE/Makefile.user 2>/dev/null || \
  { echo '>>> EDIT MAKE/Makefile.user: USE_SUPERQUADRICS = "ON" -- then rerun'; exit 1; }
make auto -j "$(nproc)"
make makeshlib && make -f Makefile.shlib auto -j "$(nproc)"
# 2) CFDEMcoupling libraries and solvers (also compiles the LIGGGHTS coupling fix)
cfdemCompCFDEMsrc
cfdemCompCFDEMsol
# 3) sq-cfdem: library and solver together (the solver embeds the cloud class layout)
"$SQCFDEM_DIR/Allwmake"
# 4) checks
bash "$SQCFDEM_DIR/tests/run_unit_tests.sh"
cfdemSysTest
