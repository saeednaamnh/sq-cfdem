# V0 — packed bed of spheres (regression)

**Purpose.** The library must not change anything for spheres: with λ = 1 the drag,
void-fraction and torque models reduce to the standard closures.

**Case.** The stock CFDEMcoupling tutorial `cfdemSolverPiso/ErgunTestMPI` (monodisperse spheres
in upward flow), run unchanged from `$CFDEM_TUT_DIR`. It is not copied here.

**Reference.** Ergun (1952) pressure drop.

**Result (REM 2026).** Pressure drop within the scatter of the Ergun correlation;
`cfdemSolverPiso_ErgunTestMPI.png` is the tutorial's own comparison plot from that run.

**Re-run.**

    cp -r $CFDEM_TUT_DIR/cfdemSolverPiso/ErgunTestMPI ~/run_V0 && cd ~/run_V0 && ./Allrun.sh

Since v1.0 the Di Felice voidage correction in `HolzerSommerfeldDrag` uses the standard form
(see CHANGELOG). V0 uses the stock CFDEM models and is not affected.
