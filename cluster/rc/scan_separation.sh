#!/bin/bash
# Accuracy vs nanowire separation (edge to edge) and temperature, 4 wires x 8 nodes;
# "off" = the same 4 wires without coupling, as reference.
#
# Usage:  bash scan_separation.sh J0 DJ      (working point in A/m^2)
#         -> writes separation.txt; then: bash run_local.sh separation.txt

if [ -z "$2" ]; then echo "usage: bash scan_separation.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=separation.txt
rm -f $OUT
NSEEDS=${NSEEDS:-5}      # masks (seeds); NSEEDS=10 adds seeds 6-10 (runs already done are skipped)

for T in 0 50 100 150 200 250 300; do                                        # temperature (K)
  for G in 10 20 30 40 50 60 70 80 90 100 110 120 150 200 300 500; do        # separation (nm)
    for SEED in $(seq 1 $NSEEDS); do
      echo "sep_T${T}_g${G}_s${SEED} sine 4 8 $T ${G}e-9 1 $J0 $DJ $SEED binary" >> $OUT
    done
  done
  for SEED in $(seq 1 $NSEEDS); do
    echo "sep_T${T}_off_s${SEED} sine 4 8 $T 50e-9 0 $J0 $DJ $SEED binary" >> $OUT
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
