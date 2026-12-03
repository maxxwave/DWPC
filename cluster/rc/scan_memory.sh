#!/bin/bash
# Memory capacity, kernel rank and generalisation rank (random input, analysis/make_random_input.py).
#   series "sep":   4 wires x 8 nodes vs nanowire separation
#   series "wires": 40 features as 1 x 40, 2 x 20, 5 x 8, 10 x 4 (sample of 20, 10, 4, 2 ns), coupled / uncoupled
#   series "memv4": 4 nodes per wire (2 ns per sample), 1-16 wires, coupled / uncoupled
# These runs have 4050 inputs and take about 3 times longer than a sine/square run.
#
# Usage:  bash scan_memory.sh J0 DJ          (working point in A/m^2)
#         -> writes memory.txt; then: bash run_local.sh memory.txt

if [ -z "$2" ]; then echo "usage: bash scan_memory.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=memory.txt
rm -f $OUT
NSEEDS=${NSEEDS:-5}      # masks (seeds); NSEEDS=10 adds seeds 6-10 (runs already done are skipped)

for T in 0 100 200 300; do                                                   # temperature (K)
  for G in 10 20 40 60 80 100 120 150 200 300 500; do                       # separation (nm)
    for SEED in $(seq 1 $NSEEDS); do
      echo "mem_T${T}_g${G}_s${SEED} random 4 8 $T ${G}e-9 1 $J0 $DJ $SEED binary" >> $OUT
    done
  done
  for NNV in "1 40" "2 20" "5 8" "10 4"; do                                   # wires and nodes per wire
    set -- $NNV
    for C in 1 0; do
      for SEED in $(seq 1 $NSEEDS); do
        echo "memw_T${T}_N$1_c${C}_s${SEED} random $1 $2 $T 50e-9 $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
  for N in 1 2 4 8 12 16; do                                                 # series "memv4": 4 nodes per wire
    for C in 1 0; do
      for SEED in $(seq 1 $NSEEDS); do
        echo "memv4_T${T}_N${N}_c${C}_s${SEED} random $N 4 $T 50e-9 $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
