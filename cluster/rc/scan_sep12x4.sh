#!/bin/bash
# Accuracy vs nanowire separation for 12 wires x 4 nodes (2 ns per sample), the configuration in which
# the coupling at 50 nm lowered the accuracy (nwires scan); "off" = the same wires without coupling.
#
# Usage:  bash scan_sep12x4.sh J0 DJ      (working point in A/m^2, e.g. 2e12 3e12)
#         -> writes sep12.txt; then: bash run_local.sh sep12.txt
# Afterwards: bash collect_rc.sh sep12; bash mean_separation.sh sep12_results.tsv > sep12_mean.txt

if [ -z "$2" ]; then echo "usage: bash scan_sep12x4.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=sep12.txt
rm -f $OUT
NSEEDS=${NSEEDS:-10}     # masks (seeds)

for T in 0 100 200 300; do                                                   # temperature (K)
  for G in 10 20 30 50 70 100 150 200 300 500; do                            # separation (nm)
    for SEED in $(seq 1 $NSEEDS); do
      echo "sep12_T${T}_g${G}_s${SEED} sine 12 4 $T ${G}e-9 1 $J0 $DJ $SEED binary" >> $OUT
    done
  done
  for SEED in $(seq 1 $NSEEDS); do
    echo "sep12_T${T}_off_s${SEED} sine 12 4 $T 50e-9 0 $J0 $DJ $SEED binary" >> $OUT
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
