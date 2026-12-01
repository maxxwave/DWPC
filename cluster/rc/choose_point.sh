#!/bin/bash
# Working point from a (J0, dJ) map, chosen by the cross-validation accuracy (not the test accuracy).
# Averages over seeds, writes <scan>_mean.txt and prints the best (J0, dJ) for each T and Nwires.
# Usage: bash choose_point.sh map_results.tsv
IN=$1
OUT=$(basename $IN _results.tsv)_mean.txt

# columns of the results file: 2 Nwires, 8 J0, 9 dJ, 10 T, 17 accuracy_test, 19 cv_accuracy
echo "# T Nwires J0 dJ cv_accuracy test_accuracy nseeds" > $OUT
awk -F'\t' 'NR > 1 {k = $10" "$2" "$8" "$9; cv[k] += $19; te[k] += $17; n[k]++}
            END {for (k in cv) print k, cv[k]/n[k], te[k]/n[k], n[k]}' $IN | sort -k1,1g -k2,2n -k3,3g -k4,4g >> $OUT
echo "$OUT written (mean over seeds)"

echo "best working point (highest mean cv_accuracy) for each T and Nwires:"
echo "T Nwires J0 dJ cv_accuracy test_accuracy nseeds"
grep -v "#" $OUT | sort -k1,1g -k2,2n -k5,5gr | awk '!seen[$1" "$2]++'
