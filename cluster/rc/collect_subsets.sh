#!/bin/bash
# Test accuracy of the spoken-digit runs read out only at some time steps (spoken_readout_subsets.data):
# every 8 steps (steps 8 and 16) and only at the end (step 16), next to the full readout (all 16 steps).
# Mean and standard deviation over the masks (the _s1, _s2, ... at the end of the run name).
# Usage: bash collect_subsets.sh matt > matt_subsets.txt
SCAN=$1
DIR=$HOME/dwpc_rc_all/$SCAN
[ -d $DIR ] || DIR=$HOME/dwpc_rc/$SCAN
echo "# run nmasks all_mean all_std every8_mean every8_std end_mean end_std"
for R in $DIR/*/; do
  [ -s $R/spoken_readout_subsets.data ] || continue
  N=$(basename $R)
  ALL=$(tail -1 $R/spoken_result.data | awk '{print $11}')
  E8=$(awk '$1 == 8 {print $5}' $R/spoken_readout_subsets.data)
  END=$(awk 'NR > 1 && $1 != 8 {print $5}' $R/spoken_readout_subsets.data)
  echo "${N%_s*} $ALL $E8 $END"
done | awk '
  function sd(x, x2, c) { return c > 1 ? sqrt((x2 - x*x/c) / (c - 1) + 1e-12) : 0 }
  { n[$1]++; for (i = 2; i <= 4; i++) { s[$1, i] += $i; s2[$1, i] += $i*$i } }
  END { for (k in n) { line = k" "n[k]; for (i = 2; i <= 4; i++) line = line" "s[k, i]/n[k]" "sd(s[k, i], s2[k, i], n[k]); print line } }' | sort
