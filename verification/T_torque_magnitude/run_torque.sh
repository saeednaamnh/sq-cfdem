#!/bin/bash
# run_torque.sh -- torque-magnitude test: a FIXED spheroid at the centre of simple shear.
#
#   bash run_torque.sh <path to caseV3> <output dir> [--prepare-only]
#
# Torque on a fixed spheroid (Kim & Karrila), shear rate g, fluid rotation g/2 about y:
#   axis along y (vorticity)  T_y = 8 pi mu c^3 X^C        g/2   -> tests X^C
#   axis along z (gradient)   T_y = 8 pi mu c^3 (Y^C+Y^H) g/2   -> tests Y^C + Y^H
#   axis along x (flow)       T_y = 8 pi mu c^3 (Y^C-Y^H) g/2   -> tests Y^C - Y^H
# Built from caseV3: particle held fixed (no integrator) at the centre, where the fluid
# velocity is zero (no drag, no self-disturbance); 5x5x5 mesh so the centre is a cell
# centre; fluid gravity off. lambda = 2, 3, 5 at the same volume. One coupled run at a time.
# The fluid torque is read from the coupling property hdtorque (as V1 reads dragforce).
# Afterwards:  python3 analyze_torque.py <output dir>
set -e
SRC=$(readlink -f "$1"); OUT=$(readlink -m "$2"); PREP=0; [ "$3" = "--prepare-only" ] && PREP=1
[ -f "$SRC/runV3.sh" ] || { echo "not a caseV3 directory: $SRC"; exit 1; }
mkdir -p "$OUT"
REQ=0.85476e-3; ENDT=1.5

subst() {
    python3 - "$1" "$2" "$3" << 'PY'
import re, sys
f, pat, rep = sys.argv[1:4]; s = open(f).read()
s2, n = re.subn(pat, rep, s, flags=re.M)
if n == 0: sys.exit(f"  PREPARE ERROR: pattern {pat!r} not found in {f}")
open(f, "w").write(s2)
PY
}

RUNS="tq_y_l2 y 2
tq_z_l2 z 2
tq_x_l2 x 2
tq_y_l3 y 3
tq_z_l3 z 3
tq_x_l3 x 3
tq_y_l5 y 5
tq_z_l5 z 5
tq_x_l5 x 5"

while read -r NAME AX LAM <&3; do
    [ -z "$NAME" ] && continue
    D=$OUT/$NAME
    if [ -f "$D/done" ]; then echo "== $NAME: done already, skipped"; continue; fi
    rm -rf "$D"; mkdir -p "$D"
    cp -r "$SRC/CFD" "$SRC/DEM" "$D/"; cp "$SRC"/*.sh "$D/" 2>/dev/null || true
    rm -rf "$D"/CFD/processor* "$D"/CFD/[1-9]* "$D"/DEM/post/*.txt "$D"/DEM/post/restart/*
    mkdir -p "$D/DEM/post/restart"
    read A C <<< $(python3 -c "print($REQ*$LAM**(-1/3), $REQ*$LAM**(2/3))")
    case $AX in
        y) QUAT="set group free quat 1 0 0 -90" ;;     # body z -> lab +y
        x) QUAT="set group free quat 0 1 0 90" ;;      # body z -> lab +x
        z) QUAT="# axis along z: identity orientation" ;;
    esac
    subst "$D/CFD/system/blockMeshDict" '\(\s*4\s+4\s+4\s*\)\s*simpleGrading' "(5 5 5) simpleGrading"
    subst "$D/CFD/constant/g" 'value\s*\([^)]*\)' 'value           ( 0 0 0 )'
    subst "$D/CFD/system/controlDict" '^endTime\s+\S+;' "endTime         $ENDT;"
    subst "$D/DEM/in.liggghts_init" 'shape constant \S+ \S+ \S+' "shape constant $A $A $C"
    subst "$D/DEM/in.liggghts_init" '^set group free quat .*$' "set group free x 0.0 y 0.0 z 0.0
$QUAT"
    subst "$D/DEM/in.liggghts_run" '^(fix\s+integrate\s+free\s+nve/superquadric.*)$' '# \1   (torque test: particle held fixed)'
    subst "$D/DEM/in.liggghts_run" '^(dump_modify dq first yes)$' '\1
compute  trq all reduce update_on_run_end yes sum f_hdtorque[1] f_hdtorque[2] f_hdtorque[3]
variable ttq equal step*dt
variable Tqx equal c_trq[1]
variable Tqy equal c_trq[2]
variable Tqz equal c_trq[3]
fix prt all print 100 "${ttq} ${Tqx} ${Tqy} ${Tqz}" file ../DEM/post/torque_v3.txt title "# t Tx Ty Tz"'
    python3 -c "import json;json.dump(dict(name='$NAME',axis='$AX',lam=$LAM,a=$A,c=$C),open('$D/params.json','w'))"
    echo "== $NAME: lambda=$LAM, symmetry axis along $AX"
    [ $PREP = 1 ] && continue
    t0=$(date +%s)
    (cd "$D" && bash runV3.sh > run.log 2>&1 < /dev/null) || true
    if [ -s "$D/DEM/post/torque_v3.txt" ] && [ $(grep -vc "^#" "$D/DEM/post/torque_v3.txt") -gt 10 ]; then touch "$D/done"; echo "   finished in $(( $(date +%s) - t0 )) s"
    else echo "   no torque_v3.txt -- see: grep -n -i error $D/DEM/log.liggghts $D/run.log"; fi
done 3<<< "$RUNS"
echo "now:  python3 analyze_torque.py $OUT"
