#!/bin/bash
# Accuracy vs number of wires, with and without coupling, at 0, 100, 200 and 300 K.
#   series "N48": 48 features in total, Nv = 48 / N nodes per wire (a sample gets shorter as N grows)
#   series "V12": 12 nodes per wire, 12 N features
#   series "V4":  4 nodes per wire (2 ns per sample), 1-24 wires
# Every sample lasts a whole number of periods of the drive (Nv multiple of 4).
#
# Usage:  bash scan_nwires.sh J0 DJ          (working point in A/m^2, e.g. 2e13 2e13)
#         -> writes nwires.txt; then: bash run_local.sh nwires.txt

if [ -z "$2" ]; then echo "usage: bash scan_nwires.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=nwires.txt
rm -f $OUT
NSEEDS=${NSEEDS:-5}      # masks (seeds); NSEEDS=10 adds seeds 6-10 (runs already done are skipped)
SEP=50e-9                                                     # nanowire separation (m)

for T in 0 100 200 300; do                                    # temperature (K)
  for C in 1 0; do                                            # coupling on / off
    for N in 1 2 3 4 6 12; do                                 # series N48
      for SEED in $(seq 1 $NSEEDS); do
        echo "N48_T${T}_N${N}_c${C}_s${SEED} sine $N $((48 / N)) $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
    for N in 1 2 3 4 6 8 12 16; do                            # series V12
      for SEED in $(seq 1 $NSEEDS); do
        echo "V12_T${T}_N${N}_c${C}_s${SEED} sine $N 12 $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
    for N in 1 2 4 8 12 16 24; do                             # series V4 (2 ns per sample)
      for SEED in $(seq 1 $NSEEDS); do
        echo "V4_T${T}_N${N}_c${C}_s${SEED} sine $N 4 $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
