#!/bin/bash
# One wire = one neuron: 1 node per wire of 2 ns (one period of the drive), 8 to 1000 wires,
# uniform and binary masks, coupled and uncoupled, 0 and 300 K.
# TASK = sine (sine/square classification) or random (memory capacity and ranks).
# The cost grows with the number of wires: with 1000 wires a run takes several hours.
#
# Usage:  bash scan_spatial.sh J0 DJ TASK    (e.g. bash scan_spatial.sh 2e13 2e13 sine)
#         -> writes spatial_sine.txt or spatial_random.txt; then: bash run_local.sh spatial_sine.txt

if [ -z "$3" ]; then echo "usage: bash scan_spatial.sh J0 DJ sine|random"; exit 1; fi
J0=$1
DJ=$2
TASK=$3
OUT=spatial_${TASK}.txt
rm -f $OUT
THETA=2e-9                                                   # one node = one period of the drive (s)

for T in 0 300; do                                           # temperature (K)
  for N in 8 16 32 64 128 256 512 1000; do                   # number of wires
    for M in uniform binary; do                              # mask
      for C in 1 0; do                                       # coupling on / off
        for SEED in 1 2 3 4 5; do
          echo "sp_${TASK}_T${T}_N${N}_${M}_c${C}_s${SEED} $TASK $N 1 $T 50e-9 $C $J0 $DJ $SEED $M $THETA" >> $OUT
        done
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
