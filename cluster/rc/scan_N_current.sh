#!/bin/bash
# Table for the scan "number of wires N vs current", at 300 K.
#
# Every wire has 4 nodes of 0.5 ns, so one input sample lasts 2 ns, one period of the
# 500 MHz current. For every N and every pair of currents (J0, dJ) there are 5 runs (seeds).
#
# One line of the table = one run:
#   name  task  Nwires  Nv  T  separation  coupling  J0  dJ  seed  mask
#
# Usage:  bash scan_N_current.sh            -> writes N_current.txt
# then:   bash run_local.sh N_current.txt   (results in ~/dwpc_rc/N_current/)

OUT=N_current.txt
rm -f $OUT

T=300            # temperature (K)
NV=4             # nodes per wire
SEP=50e-9        # nanowire separation, edge to edge (m)

for N in 1 2 4 8 16 32 64; do                                           # number of wires
  for J0 in 0 1e12 2e12 3e12; do                                        # constant part of the current (A/m^2)
    for DJ in 1e12 1.5e12 2e12 2.5e12 3e12 4e12 5e12 7e12 1e13; do       # input part of the current (A/m^2)
      for SEED in 1 2 3 4 5; do                                         # mask (and noise) realisation
        echo "N${N}_J${J0}_dJ${DJ}_s${SEED} sine $N $NV $T $SEP 1 $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
