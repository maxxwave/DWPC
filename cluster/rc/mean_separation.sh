#!/bin/bash
# Mean and standard deviation over seeds for each temperature, nanowire separation and coupling,
# from the results of scan_separation.sh (collected with collect_rc.sh).
# Usage: bash mean_separation.sh sep_low_results.tsv > sep_low_mean.txt
#
# columns of the results file: 10 T, 11 separation (m), 12 coupling, 17 accuracy_test, 19 cv_accuracy
echo "# T separation_nm coupling test_mean test_std cv_mean nseeds"
awk -F'\t' 'NR > 1 {k = $10" "$11*1e9" "$12; n[k]++; s[k] += $17; s2[k] += $17*$17; c[k] += $19}
     END {for (k in n) {m = s[k]/n[k]; sd = 0
                        if (n[k] > 1) sd = sqrt((s2[k] - n[k]*m*m) / (n[k]-1) + 1e-12)
                        print k, m, sd, c[k]/n[k], n[k]}}' $1 | sort -k1,1g -k3,3nr -k2,2g
