#!/bin/bash
# More wires, up to 120, at the working point (wires coupled at g = 50 nm or uncoupled), 0-300 K:
#   series "V12": task 1 (sine/square), 12 nodes per wire (6 ns per sample), N = 24 ... 120
#   series "V4":  task 1, 4 nodes per wire (2 ns per sample), N = 32 ... 120
#   series "memv4": random input (memory capacity, KR, GR, D_eff), 4 nodes per wire, N = 24 ... 120
# Together with scan_nwires.sh and scan_memory.sh (N up to 16 or 24) these give the curves up to 120 wires.
# For more than 200 nodes the random input has one sequence per node (see run_one.sh), so those
# runs are longer. Runs already done are skipped.
#
# Usage:  bash scan_wires120.sh J0 DJ          (working point in A/m^2, e.g. 2e12 3e12)
#         -> writes wires120.txt; then: nohup bash run_local.sh wires120.txt > wires120.log 2>&1 &

if [ -z "$2" ]; then echo "usage: bash scan_wires120.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=wires120.txt
rm -f $OUT
NSEEDS=${NSEEDS:-10}     # masks (seeds)
SEP=50e-9                # nanowire separation (m)

for T in 0 100 200 300; do                          # temperature (K)
  for C in 1 0; do                                  # coupling on / off
    for N in 24 32 48 64 96 120; do                 # series V12
      for SEED in $(seq 1 $NSEEDS); do
        echo "V12_T${T}_N${N}_c${C}_s${SEED} sine $N 12 $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
    for N in 32 48 64 96 120; do                    # series V4 (N = 24 is in scan_nwires.sh)
      for SEED in $(seq 1 $NSEEDS); do
        echo "V4_T${T}_N${N}_c${C}_s${SEED} sine $N 4 $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
    for N in 24 32 48 64 96 120; do                 # series memv4
      for SEED in $(seq 1 $NSEEDS); do
        echo "memv4_T${T}_N${N}_c${C}_s${SEED} random $N 4 $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
