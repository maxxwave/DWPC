#!/bin/bash
# Extension of the (J0, dJ) map to large currents, to see where the chaotic stripe ends.
#
# Same set-up as the first map: 1 wire x 40 nodes and 4 wires x 10 nodes, 0 K and 300 K,
# 5 seeds. The new points complete the grid of the first map to a 13 x 13 grid:
#   - three new columns J0 = 1.5, 2, 3 x 10^13 A/m^2, with all dJ values
#   - one new row dJ = 3 x 10^13 A/m^2, with the J0 values of the first map
# 49 points x 2 temperatures x 2 wire numbers x 5 seeds = 980 runs.
#
# One line of the table = one run:
#   name  task  Nwires  Nv  T  separation  coupling  J0  dJ  seed  mask
#
# Usage:  bash scan_map_high.sh             -> writes map_high.txt
# then:   bash run_local.sh map_high.txt    (results in ~/dwpc_rc/map_high/)

OUT=map_high.txt
rm -f $OUT

SEP=50e-9                                                        # nanowire separation (m)
J0_OLD="0 5e11 1e12 2e12 3e12 4e12 5e12 6e12 8e12 1e13"           # J0 of the first map (A/m^2)
DJ_OLD="5e11 1e12 1.5e12 2e12 2.5e12 3e12 4e12 5e12 7e12 1e13 1.5e13 2e13"   # dJ of the first map

for T in 0 300; do                                               # temperature (K)
  for N in 1 4; do                                               # number of wires
    NV=$((40 / N))                                               # nodes per wire: 40 features in total

    # new columns: large J0, every dJ (old values and 3e13)
    for J0 in 1.5e13 2e13 3e13; do
      for DJ in $DJ_OLD 3e13; do
        for SEED in 1 2 3 4 5; do
          echo "high_T${T}_nw${N}_J${J0}_dJ${DJ}_s${SEED} sine $N $NV $T $SEP 1 $J0 $DJ $SEED binary" >> $OUT
        done
      done
    done

    # new row: dJ = 3e13 for the J0 of the first map
    for J0 in $J0_OLD; do
      for SEED in 1 2 3 4 5; do
        echo "high_T${T}_nw${N}_J${J0}_dJ3e13_s${SEED} sine $N $NV $T $SEP 1 $J0 3e13 $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
