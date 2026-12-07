#!/bin/bash
# (J0, dJ) map for 4 wires x 8 nodes, on the same 13 x 13 grid as the map of 1 wire x 40 nodes
# (map + map_high). It replaces the 4-wire half of the first map, which used 10 nodes:
# 10 x 0.5 ns = 2.5 periods of the drive, so consecutive samples were driven with opposite phases.
# Here one sample lasts 8 x 0.5 ns = 4 ns = 2 periods.
# 169 points x 2 temperatures x 5 seeds = 1690 runs.
#
# One line of the table = one run:
#   name  task  Nwires  Nv  T  separation  coupling  J0  dJ  seed  mask
#
# Usage:  bash scan_map_4wires.sh            -> writes map_4wires.txt
# then:   bash run_local.sh map_4wires.txt   (results in ~/dwpc_rc/map_4wires/)

OUT=map_4wires.txt
rm -f $OUT

N=4              # number of wires
NV=8             # nodes per wire
SEP=50e-9        # nanowire separation, edge to edge (m)

for T in 0 300; do                                                                       # temperature (K)
  for J0 in 0 5e11 1e12 2e12 3e12 4e12 5e12 6e12 8e12 1e13 1.5e13 2e13 3e13; do          # A/m^2
    for DJ in 5e11 1e12 1.5e12 2e12 2.5e12 3e12 4e12 5e12 7e12 1e13 1.5e13 2e13 3e13; do  # A/m^2
      for SEED in 1 2 3 4 5; do
        echo "map4_T${T}_J${J0}_dJ${DJ}_s${SEED} sine $N $NV $T $SEP 1 $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
