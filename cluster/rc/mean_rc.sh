#!/bin/bash
# Mean and standard deviation over seeds for any scan (nwires, memory, spatial_sine, ...):
# one line per series, temperature, number of wires, nodes per wire, separation, coupling and mask.
# The series is the start of the run name, before the first "_" (N48, V12, mem, memw, sp, ...).
# MC, KR, GR and Deff exist only for the runs with random input (the others give nan).
#
# Usage:  bash collect_rc.sh nwires
#         bash mean_rc.sh nwires_results.tsv > nwires_mean.txt
#         bash mean_rc.sh nwires_results.tsv wires120_results.tsv > nwires_mean.txt   (several files)
#
# columns of the results file: 1 name  2 Nwires  3 Nv  10 T  11 separation (m)  12 coupling  13 mask
#                              17 accuracy_test  19 cv_accuracy  20 MC  21 KR  22 GR  23 Deff
echo "# series T Nwires Nv separation_nm coupling mask nseeds test_mean test_std cv_mean MC_mean MC_std KR_mean KR_std GR_mean GR_std Deff_mean Deff_std"
awk -F'\t' '
  function sd(x, x2, c) { return c > 1 ? sqrt((x2 - x*x/c) / (c - 1) + 1e-12) : 0 }
  FNR > 1 {
    split($1, p, "_")
    k = p[1]" "$10" "$2" "$3" "$11*1e9" "$12" "$13
    n[k]++; a[k] += $17; a2[k] += $17*$17; cv[k] += $19
    if ($20 != "nan") { m[k]++; for (i = 20; i <= 23; i++) { s[k, i] += $i; s2[k, i] += $i*$i } }
  }
  END {
    for (k in n) {
      line = k" "n[k]" "a[k]/n[k]" "sd(a[k], a2[k], n[k])" "cv[k]/n[k]
      for (i = 20; i <= 23; i++) line = line" "(m[k] ? s[k, i]/m[k]" "sd(s[k, i], s2[k, i], m[k]) : "nan nan")
      print line
    }
  }' "$@" | sort -k1,1 -k2,2g -k3,3n -k4,4n -k5,5g -k6,6nr -k7,7
