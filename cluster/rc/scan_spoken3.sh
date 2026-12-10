#!/bin/bash
# Third scan of spoken digits: 64 wires with 16 nodes each (1024 nodes per time step, 16385 features), the next
# point of the series spkw of scan_spoken2.sh, at 300 and 0 K, coupled and uncoupled, 5 masks: 20 runs.
# An utterance still takes 128 ns; one run takes about 16 times as long as a run of the first scan.
# The 20 runs fit at once on the 64 cores, so the scan takes as long as one run.
# Same table name (spoken.txt), so the results go to ~/dwpc_rc/spoken/ with the earlier runs.
#
# Usage:  bash scan_spoken3.sh J0 DJ          (working point in A/m^2, e.g. 2e12 3e12)
#         -> writes spoken.txt; then: nohup bash run_local.sh spoken.txt > spoken3.log 2>&1 &
# Afterwards: bash collect_rc.sh spoken; bash mean_rc.sh spoken_results.tsv > spoken_mean.txt

if [ -z "$2" ]; then echo "usage: bash scan_spoken3.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=spoken.txt
rm -f $OUT

N=64
for T in 300 0; do
  for C in 1 0; do
    for SEED in 1 2 3 4 5; do
      echo "spkw_T${T}_N${N}_c${C}_s${SEED} spoken $N 16 $T 50e-9 $C $J0 $DJ $SEED binary" >> $OUT
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
