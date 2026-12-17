#!/bin/bash
# Matt's two tests (table matt.txt):
#  a) readout only at the end of each utterance, or every 8 time steps: no new runs are needed for this,
#     every spoken run now also writes spoken_readout_subsets.data (same states, read out at steps 8 and 16,
#     and at step 16 only). The runs with input in all wires (series mtall) give it.
#  b) input only into the first wire; the other wires get only the bare drive J0 and feel the input
#     only through the coupling (series mt1 and mts1). The uncoupled runs (c0) are the control:
#     there the other wires carry no information.
#
#  spoken digits: 4 and 16 wires x 16 nodes, 300 and 0 K, coupled and uncoupled,
#                 input in all wires / in wire 1, 5 masks  -> 80 runs
#  sine/square:   4 wires x 8 nodes, 300 and 0 K, coupled and uncoupled,
#                 input in all wires / in wire 1, 10 masks -> 80 runs (short)
#
# Usage:  bash scan_matt.sh J0 DJ          (working point in A/m^2, e.g. 2e12 3e12)
#         -> writes matt.txt; then: nohup bash run_local.sh matt.txt > matt.log 2>&1 &
# Afterwards: bash collect_rc.sh matt; bash mean_rc.sh matt_results.tsv > matt_mean.txt
#             bash collect_subsets.sh matt > matt_subsets.txt

if [ -z "$2" ]; then echo "usage: bash scan_matt.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=matt.txt
rm -f $OUT
source $(dirname $0)/physics.sh       # for THETA (column 12 has to be written to reach column 14)

# spoken digits (the long runs first)
for N in 16 4; do
  for T in 300 0; do
    for C in 1 0; do
      for SEED in 1 2 3 4 5; do
        echo "mtall_T${T}_N${N}_c${C}_s${SEED} spoken $N 16 $T 50e-9 $C $J0 $DJ $SEED binary $THETA on 0" >> $OUT
        echo "mt1_T${T}_N${N}_c${C}_s${SEED} spoken $N 16 $T 50e-9 $C $J0 $DJ $SEED binary $THETA on 1" >> $OUT
      done
    done
  done
done

# sine/square
for T in 300 0; do
  for C in 1 0; do
    for SEED in $(seq 1 10); do
      echo "mtsall_T${T}_c${C}_s${SEED} sine 4 8 $T 50e-9 $C $J0 $DJ $SEED binary $THETA on 0" >> $OUT
      echo "mts1_T${T}_c${C}_s${SEED} sine 4 8 $T 50e-9 $C $J0 $DJ $SEED binary $THETA on 1" >> $OUT
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
