#!/bin/bash
# Spoken digits vs the amplitude of the input current dJ: 4 coupled wires with 16 nodes each (64 nodes),
# J0 = 2e12 A/m^2, dJ = 1.5, 3, 4.5, 6 and 8 x 10^12 A/m^2, at 0 and 300 K, 4 masks: 40 runs.
# Question: does a larger input current (larger DW response against the same thermal noise) raise the
# accuracy at 300 K? dJ = 3e12 is the working point of the article (same runs as spk_T*_N4_c1_s1-4).
# The amplitude is in the series name (dj15 = 1.5e12, ..., dj80 = 8e12), so that mean_rc.sh keeps the values apart.
# Own table (spokendj.txt, results in ~/dwpc_rc/spokendj/), so it can run next to scan_spoken3.sh:
# 20 + 40 runs fit on the 64 cores. One run takes as long as one of the first spoken scan (25-50 min).
#
# Usage:  bash scan_spoken_dj.sh
#         nohup bash run_local.sh spokendj.txt > spokendj.log 2>&1 &
# Afterwards: bash collect_rc.sh spokendj; bash mean_rc.sh spokendj_results.tsv > spokendj_mean.txt

OUT=spokendj.txt
rm -f $OUT
J0=2e12
for DJ in 1.5e12 3e12 4.5e12 6e12 8e12; do
  S=dj$(echo $DJ | awk '{ printf "%02d", $1 / 1e11 }')      # 1.5e12 -> dj15, 8e12 -> dj80
  for T in 300 0; do
    for SEED in 1 2 3 4; do
      echo "${S}_T${T}_N4_c1_s${SEED} spoken 4 16 $T 50e-9 1 $J0 $DJ $SEED binary" >> $OUT
    done
  done
done
echo "$OUT: $(wc -l < $OUT) runs"
