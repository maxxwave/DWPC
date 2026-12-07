#!/bin/bash
# Working point from a (J0, dJ) map, chosen by the cross-validation accuracy (not the test accuracy).
# Writes <scan>_mean.txt (mean and standard deviation over seeds, used by plot_map.gp) and
# <scan>_best.txt (highest mean cv_accuracy for each T and Nwires), and prints the latter.
# Usage: bash choose_point.sh map_results.tsv
IN=$1
NAME=$(basename $IN _results.tsv)
OUT=${NAME}_mean.txt
BEST=${NAME}_best.txt
HEADER="# T Nwires J0 dJ cv_mean cv_std test_mean test_std nseeds iJ0 idJ"

# 1) mean and standard deviation over seeds
#    columns of the results file: 2 Nwires, 8 J0, 9 dJ, 10 T, 17 accuracy_test, 19 cv_accuracy
awk -F'\t' 'NR > 1 {k = $10" "$2" "$8" "$9; n[k]++
                    c[k] += $19; c2[k] += $19*$19; t[k] += $17; t2[k] += $17*$17}
     END {for (k in n) {
            mc = c[k]/n[k]; mt = t[k]/n[k]; sc = 0; st = 0
            if (n[k] > 1) {sc = sqrt((c2[k] - n[k]*mc*mc) / (n[k]-1) + 1e-12)
                           st = sqrt((t2[k] - n[k]*mt*mt) / (n[k]-1) + 1e-12)}
            print k, mc, sc, mt, st, n[k]}}' $IN | sort -k1,1g -k2,2n -k3,3g -k4,4g > tmp_mean.txt

# 2) iJ0, idJ: position of J0 and dJ in the list of their values (1, 2, 3, ...), the cells of the maps
echo "$HEADER" > $OUT
awk 'NR == FNR {if (!($3 in a)) {a[$3]; na++; va[na] = $3}
                if (!($4 in b)) {b[$4]; nb++; vb[nb] = $4}; next}
     {i = 1; for (k = 1; k <= na; k++) if (va[k] + 0 < $3 + 0) i++
      j = 1; for (k = 1; k <= nb; k++) if (vb[k] + 0 < $4 + 0) j++
      print $0, i, j}' tmp_mean.txt tmp_mean.txt >> $OUT
rm tmp_mean.txt
echo "$OUT written (mean and std over seeds)"

# 3) best working point for each T and Nwires
echo "$HEADER" > $BEST
grep -v "#" $OUT | sort -k1,1g -k2,2n -k5,5gr | awk '!seen[$1" "$2]++' >> $BEST
echo "best working point (highest mean cv_accuracy) for each T and Nwires, also in $BEST:"
cat $BEST
