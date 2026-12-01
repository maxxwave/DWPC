#!/bin/bash
# Writes the list of runs of one scan to <scan>.txt, one run per line:
#   name task Nwires Nv Temp gap coupling J0 dJ seed mask [theta]
# (theta is optional; without it run_one.sh uses THETA from physics.sh)
# Usage: bash make_table.sh map|map300|nwires|gap|memory|spatial|spatialmem
# The (J0, dJ) working point of the scans nwires, gap and memory is set with
#   J0=5e11 dJ=1e12 bash make_table.sh gap
set -e
SCAN=$1
J0=${J0:-5e11}
DJ=${DJ:-1e12}
NSEED=${NSEED:-10}
THETA_SPATIAL=${THETA_SPATIAL:-2e-9}
OUT=$SCAN.txt
rm -f $OUT

if [ "$SCAN" = "map" ]; then
  # (J0, dJ) accuracy maps: 1 wire (40 nodes) and 4 coupled wires (10 nodes each), 0 K and 300 K
  NSEED=${NSEED_MAP:-5}
  for T in 0 300; do
  for NW in 1 4; do
    NV=$((40 / NW))
    for j0 in 0 1 2 3 4 5 6 7 8 9 10; do
    for dj in 1 2 3 4 5 6 8 10 12 14 16 20; do
    for s in $(seq 1 $NSEED); do
      echo "map_T${T}_nw${NW}_J${j0}_dJ${dj}_s$s sine $NW $NV $T 50e-9 1 ${j0}e11 ${dj}e11 $s binary" >> $OUT
    done; done; done
  done; done
fi

if [ "$SCAN" = "map300" ]; then
  # room temperature only, larger currents than 'map': in case 300 K needs a stronger drive
  NSEED=${NSEED_MAP:-5}
  T=300
  for NW in 1 4; do
    NV=$((40 / NW))
    for j0 in 0 2 4 6 8 10 15 20 25 30; do
    for dj in 5 10 15 20 25 30 40 50; do
    for s in $(seq 1 $NSEED); do
      echo "map300_nw${NW}_J${j0}_dJ${dj}_s$s sine $NW $NV $T 50e-9 1 ${j0}e11 ${dj}e11 $s binary" >> $OUT
    done; done; done
  done
fi

if [ "$SCAN" = "nwires" ]; then
  # accuracy vs number of wires, coupled and uncoupled
  #  fixed N = 48 features (time per input drops as 1/Nwires) and fixed Nv = 12 (more features)
  for T in 0 100 200 300; do
  for NW in 1 2 3 4 6 8 12 16; do
  for C in 1 0; do
    for s in $(seq 1 $NSEED); do
      echo "nwN_T${T}_nw${NW}_c${C}_s$s sine $NW $((48 / NW)) $T 50e-9 $C $J0 $DJ $s binary" >> $OUT
      echo "nwV_T${T}_nw${NW}_c${C}_s$s sine $NW 12 $T 50e-9 $C $J0 $DJ $s binary" >> $OUT
    done
  done; done; done
fi

if [ "$SCAN" = "gap" ]; then
  # accuracy vs edge-to-edge gap and temperature, 4 wires x 10 nodes; coupling off as reference
  for T in 0 50 100 150 200 250 300; do
    for g in 10 20 30 40 50 60 70 80 90 100 110 120 150 200 300 500; do
    for s in $(seq 1 $NSEED); do
      echo "gap_T${T}_g${g}_s$s sine 4 10 $T ${g}e-9 1 $J0 $DJ $s binary" >> $OUT
    done; done
    for s in $(seq 1 $NSEED); do
      echo "gap_T${T}_off_s$s sine 4 10 $T 50e-9 0 $J0 $DJ $s binary" >> $OUT
    done
  done
fi

if [ "$SCAN" = "memory" ]; then
  # memory capacity and kernel rank with a random input, same grid as 'gap' plus number of wires
  for T in 0 100 200 300; do
    for g in 10 20 40 60 80 100 120 150 200 300 500; do
    for s in $(seq 1 $NSEED); do
      echo "mem_T${T}_g${g}_s$s random 4 10 $T ${g}e-9 1 $J0 $DJ $s binary" >> $OUT
    done; done
    for NW in 1 2 4 8; do
    for C in 1 0; do
    for s in $(seq 1 $NSEED); do
      echo "memnw_T${T}_nw${NW}_c${C}_s$s random $NW $((40 / NW)) $T 50e-9 $C $J0 $DJ $s binary" >> $OUT
    done; done; done
  done
fi

if [ "$SCAN" = "spatial" ] || [ "$SCAN" = "spatialmem" ]; then
  # one wire = one neuron: Nv = 1, no time multiplexing. theta = one period of the 500 MHz
  # drive (2 ns), so that every input sees a whole cycle and is sampled at the same phase.
  # Binary and uniform masks,
  # coupled and uncoupled, 0 K and 300 K. 'spatial' = sine/square, 'spatialmem' = random input.
  TASK=sine; [ "$SCAN" = "spatialmem" ] && TASK=random
  for T in 0 300; do
  for NW in 8 16 32 64 128 256 512 1000; do
  for M in uniform binary; do
  for C in 1 0; do
    for s in $(seq 1 $NSEED); do
      echo "${SCAN}_T${T}_nw${NW}_${M}_c${C}_s$s $TASK $NW 1 $T 50e-9 $C $J0 $DJ $s $M $THETA_SPATIAL" >> $OUT
    done
  done; done; done; done
fi

echo "$OUT: $(wc -l < $OUT) runs"
