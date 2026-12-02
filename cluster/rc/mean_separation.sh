#!/bin/bash
# Mean and standard deviation over seeds for each temperature, nanowire separation and coupling,
# from the results of scan_separation.sh (collected with collect_rc.sh).
# It also gives the effect of the coupling, seed by seed: for every run, the difference between its
# test accuracy and that of the uncoupled run ("off") with the same temperature and seed (same mask),
# then the mean and standard deviation of these differences over the seeds.
# Usage: bash mean_separation.sh sep_low_results.tsv > sep_low_mean.txt
#
# columns of the results file: 10 T, 11 separation (m), 12 coupling, 14 seed, 17 accuracy_test, 19 cv_accuracy
echo "# T separation_nm coupling test_mean test_std cv_mean nseeds diff_mean diff_std"
awk -F'\t' 'NR > 1 {T = $10; s = $14; a = $17; k = T" "$11*1e9" "$12
                    if ($12 == 0) off[T" "s] = a
                    n[k]++; sum[k] += a; sum2[k] += a*a; cv[k] += $19
                    key[NR] = k; temp[NR] = T; seed[NR] = s; acc[NR] = a}
     END {for (i in key) if ((temp[i]" "seed[i]) in off) {
            d = acc[i] - off[temp[i]" "seed[i]]; k = key[i]; dn[k]++; ds[k] += d; ds2[k] += d*d}
          for (k in n) {
            m = sum[k]/n[k]; sd = 0
            if (n[k] > 1) sd = sqrt((sum2[k] - n[k]*m*m) / (n[k]-1) + 1e-12)
            dm = 0; dsd = 0
            if (dn[k] > 0) dm = ds[k]/dn[k]
            if (dn[k] > 1) dsd = sqrt((ds2[k] - dn[k]*dm*dm) / (dn[k]-1) + 1e-12)
            print k, m, sd, cv[k]/n[k], n[k], dm, dsd}}' $1 | sort -k1,1g -k3,3nr -k2,2g
