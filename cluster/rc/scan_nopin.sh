#!/bin/bash
# The separation scan without pinning (A2 = A4 = 0), for the supplementary material:
# 4 wires x 8 nodes, 0 K and 300 K, the same seeds (masks) and working point as sep_low,
# so that every run can be compared with the pinned run of the same name in sep_low.
# "off" = the same 4 wires without coupling.
#
# Usage:  bash scan_nopin.sh J0 DJ      (the working point of sep_low, e.g. 2e12 3e12)
#         -> writes nopin.txt (70 runs); then: bash run_local.sh nopin.txt

if [ -z "$2" ]; then echo "usage: bash scan_nopin.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=nopin.txt
rm -f $OUT

for T in 0 300; do                                  # temperature (K)
  for G in 10 20 50 100 200 500; do                 # separation (nm)
    for SEED in 1 2 3 4 5; do
      echo "sep_T${T}_g${G}_s${SEED} sine 4 8 $T ${G}e-9 1 $J0 $DJ $SEED binary 0.5e-9 off" >> $OUT
    done
  done
  for SEED in 1 2 3 4 5; do
    echo "sep_T${T}_off_s${SEED} sine 4 8 $T 50e-9 0 $J0 $DJ $SEED binary 0.5e-9 off" >> $OUT
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
