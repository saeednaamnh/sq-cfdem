#!/bin/bash
# run_v1_sweep.sh -- fixed-spheroid drag sweeps for the REM 2026 final version.
#
#   bash run_v1_sweep.sh <path to caseV1> <output dir> [set] [--prepare-only]
#
# The particle is PLACED explicitly (not inserted at a random point): unresolved CFD-DEM
# drag depends on where the particle sits inside its cell, so every run states it.
# Domain 51 x 51 mm, an odd number N of cells across, so the domain centre is a cell centre.
# sets: mesh   (cell centre, alpha=0, N = 3..19 -> Dx/deq 9.9 ... 1.6; 7 runs)
#       offset (Dx/deq 9.9, particle moved from the cell centre to the cell face; 4 runs)
#       alpha  (Dx/deq 9.9, centre, alpha 30,45,60,90; 4 runs)
#       lam    (lambda 3 and 5 at alpha 0, 90; 4 runs)
#       re     (Re 1 and 10 at alpha 0, 90; 4 runs)
#       sphere (sphere control at Dx/deq 9.9, centre; 1 run)
#       all    (everything above)
# Runs execute one after another (one coupled run at a time on the laptop).
# Each run writes <out>/<name>/params.json and DEM/post/forces_v1.txt;
# afterwards:  python3 analyze_v1_sweep.py <output dir>
set -e
SRC=$(readlink -f "$1"); OUT=$(readlink -m "$2"); SET=${3:-mesh}; PREP=0
[ "$4" = "--prepare-only" ] || [ "$3" = "--prepare-only" ] && PREP=1
[ "$3" = "--prepare-only" ] && SET=mesh
[ -f "$SRC/runV1.sh" ] || { echo "not a caseV1 directory: $SRC"; exit 1; }
mkdir -p "$OUT"

REQ=0.85476e-3          # volume-equivalent radius of the V1 particle (lambda=2: a=0.6785, c=1.357 mm)
NU=1.5e-3               # kinematic viscosity of caseV1
W=0.051                 # domain width (m); height = (2N+1) cells, cubic cells

# name  N  alpha  lambda  U  offset(fraction of Dx from the cell centre, along x)
runs_mesh=""; for n in 3 5 7 9 11 15 19; do runs_mesh="$runs_mesh
mesh_N$n $n 0 2 0.05 0"; done
runs_offset="off_0125 3 0 2 0.05 0.125
off_0250 3 0 2 0.05 0.25
off_0375 3 0 2 0.05 0.375
off_0500 3 0 2 0.05 0.5"
runs_alpha=""; for a in 30 45 60 90; do runs_alpha="$runs_alpha
alpha$a 3 $a 2 0.05 0"; done
runs_lam="lam3_a0 3 0 3 0.05 0
lam3_a90 3 90 3 0.05 0
lam5_a0 3 0 5 0.05 0
lam5_a90 3 90 5 0.05 0"
U1=$(python3 -c "print(1.0*$NU/(2*$REQ))"); U10=$(python3 -c "print(10.0*$NU/(2*$REQ))")
runs_re="re1_a0 3 0 2 $U1 0
re1_a90 3 90 2 $U1 0
re10_a0 3 0 2 $U10 0
re10_a90 3 90 2 $U10 0"
runs_sphere="sphere_c 3 0 1 0.05 0"
case $SET in
  mesh) RUNS="$runs_mesh";; offset) RUNS="$runs_offset";; alpha) RUNS="$runs_alpha";;
  lam) RUNS="$runs_lam";; re) RUNS="$runs_re";; sphere) RUNS="$runs_sphere";;
  all) RUNS="$runs_sphere$runs_mesh
$runs_offset$runs_alpha
$runs_lam
$runs_re";;
  *) echo "unknown set $SET"; exit 1;;
esac

subst() {   # subst <file> <python-regex> <replacement>   -- fails loudly if nothing matched
    python3 - "$1" "$2" "$3" << 'PY'
import re, sys
f, pat, rep = sys.argv[1:4]; s = open(f).read()
s2, n = re.subn(pat, rep, s, flags=re.M)
if n == 0: sys.exit(f"  PREPARE ERROR: pattern {pat!r} not found in {f}")
open(f, "w").write(s2)
PY
}

while read -r NAME N ALPHA LAM U OFF <&3; do
    [ -z "$NAME" ] && continue
    D=$OUT/$NAME
    if [ -f "$D/DEM/post/forces_v1.txt" ] && [ -f "$D/done" ]; then echo "== $NAME: done already, skipped"; continue; fi
    rm -rf "$D"; mkdir -p "$D"
    cp -r "$SRC/CFD" "$SRC/DEM" "$D/"; cp "$SRC"/*.sh "$D/" 2>/dev/null || true
    rm -rf "$D"/CFD/processor* "$D"/DEM/post/*.txt "$D"/DEM/post/dump* "$D"/DEM/post/restart/*
    mkdir -p "$D/DEM/post/restart"
    A=$(python3 -c "print($REQ*$LAM**(-1/3))"); C=$(python3 -c "print($REQ*$LAM**(2/3))")
    subst "$D/DEM/in.liggghts_init" '^variable ALPHA equal .*$' "variable ALPHA equal $ALPHA"
    subst "$D/DEM/in.liggghts_init" 'shape constant \S+ \S+ \S+' "shape constant $A $A $C"
    read W2 H NZ PX PZ DX <<< $(python3 -c "W=$W;N=$N;dx=W/N;nz=2*N+1;H=nz*dx;print(W/2,H,nz,$OFF*dx,H/2,dx)")
    subst "$D/CFD/system/blockMeshDict" '\(\s*\d+\s+\d+\s+\d+\s*\)\s*simpleGrading' "($N $N $NZ) simpleGrading"
    subst "$D/CFD/system/blockMeshDict" '(?<![0-9.])0\.017(?![0-9])' "$W2"
    subst "$D/CFD/system/blockMeshDict" '(?<![0-9.])0\.102(?![0-9])' "$H"
    subst "$D/DEM/in.liggghts_init" '^(region\s+reg\s+block\s+)\S+ \S+ \S+ \S+ \S+ \S+' "\1-$W2 $W2 -$W2 $W2 0.0 $H"
    subst "$D/DEM/in.liggghts_init" '^(group free type 1)$' "\1
set group free x $PX y 0.0 z $PZ"
    subst "$D/CFD/0/U" 'uniform \(0 0 [0-9.eE+-]+\)' "uniform (0 0 $U)"
    python3 -c "import json;json.dump(dict(name='$NAME',N=$N,alpha=$ALPHA,lam=$LAM,U=$U,a=$A,c=$C,nu=$NU,L=$W,offset=$OFF),open('$D/params.json','w'))"
    echo "== $NAME: N=$N (Dx/deq=$(python3 -c "print(round($W/$N/(2*$REQ),2))")) offset=${OFF}Dx alpha=$ALPHA lambda=$LAM U=$U"
    if [ $PREP = 1 ]; then continue; fi
    t0=$(date +%s)
    (cd "$D" && bash runV1.sh > run.log 2>&1 < /dev/null) || { echo "   RUN FAILED -- see $D/run.log"; continue; }
    echo "   finished in $(( $(date +%s) - t0 )) s"; touch "$D/done"
done 3<<< "$RUNS"
echo "all requested runs processed; now:  python3 analyze_v1_sweep.py $OUT"
