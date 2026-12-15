#!/bin/bash
# The 1D model (DWPC) for the same cases as the MuMax3 inputs of this folder: no notches (A2 = A4 = 0), 0 K,
# parameters of cluster/rc/physics.sh.
#   two_free_gNNN : two wires, edge-to-edge separation g = NNN nm, head-to-head walls at x = -52.5 nm (wire 1)
#                   and +52.5 nm (wire 2), no field, no current: the walls move only because of the coupling
#   mobility_BNN  : one wire, constant field B along x (B05 = 0.5 mT, B10 = 1 mT, ...): velocity of a free wall
# Usage:  bash run_1d.sh          (a few seconds)  -> folder 1d/, the parameters of the paper
#         bash run_1d.sh 0.748    -> folder 1d_matched/: the wall width (and so the mobility) of the 1D model times
#                                    0.748 (exchange A times 0.748^2; A enters the 1D model only through the wall
#                                    width), 0.748 = velocity MuMax3 / 1D at 0.5 mT (summary.txt); the coupling is
#                                    unchanged, so this tests the coupling alone
# Output: 1d/two_free_gNNN.dat  (time (ns), x1 (nm), x2 (nm), mean outward displacement d (nm))
#         d = ((x2 - x2(0)) - (x1 - x1(0))) / 2
#         1d/mobility_BNN.dat   (time (ns), x (nm))
HERE=$(cd $(dirname $0) && pwd)
DWPC_DIR=$(cd $HERE/../.. && pwd)
DWPC=${DWPC:-$DWPC_DIR/DWPC}
source $DWPC_DIR/cluster/rc/physics.sh
OUT=1d
if [ -n "$1" ]; then
  AEX=$(awk -v a=$AEX -v s=$1 'BEGIN {print a * s * s}')
  OUT=1d_matched
fi
mkdir -p $HERE/$OUT/tmp
cd $HERE/$OUT/tmp

# $1 = number of wires, $2 = coupling (0/1), $3 = separation (m), $4 = constant field (A/m), $5 = program, $6 = run time (s)
write_input () {
cat > input <<EOT
Ms=$MS
L=$L
Ly=$LY
Lz=$LZ
Aex=$AEX
alpha=$ALPHA
Nwires=$1
rng_seed=1
a0=0
a1=0
a2=0
a3=0
a4=0
a5=0
a6=0
a7=0
a8=0
H=0
H_const=$4
f=$FREQ
use_DW_coupling=$2
rij=$3
DW_my=$MY
use_edge_roughness=0
Dt=1e-13
totaltime=$6
out_time=1e-11
integrator=RK4
Temperature=0
use_Ms_T=0
use_T_pulse=0
use_TTM=0
P=$P_SPIN
beta=$BETA
j=0
program=$5
DW_x0_0=-52.5e-9
DW_phi0_0=0
DW_x0_1=52.5e-9
DW_phi0_1=0
EOT
}

for G in 10 20 50 100 200 500; do
  NAME=two_free_g$(printf "%03d" $G)
  write_input 2 1 ${G}e-9 0 Benchmark3 10e-9
  $DWPC > log 2>&1
  awk '!/^#/ {if (n++ == 0) {a = $2; b = $4}
             printf "%s %s %s %.4f\n", $1, $2, $4, (($4 - b) - ($2 - a)) / 2}' Benchmark3.data > ../$NAME.dat
  echo "$NAME: $(wc -l < ../$NAME.dat) lines"
done

for B in 05 10 20 30; do
  NAME=mobility_B$B
  H=$(awk -v b=$B 'BEGIN {printf "%.6g", b / 10 * 1e-3 / (4e-7 * 3.14159265358979)}')
  write_input 1 0 50e-9 $H Benchmark2 2e-9
  $DWPC > log 2>&1
  echo "0 0" > ../$NAME.dat
  awk '!/^#/ {print $1, $2}' output >> ../$NAME.dat
  echo "$NAME: H = $H A/m, $(wc -l < ../$NAME.dat) lines"
done
