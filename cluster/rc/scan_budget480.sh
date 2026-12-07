#!/bin/bash
# A fixed budget of 480 virtual nodes divided among 1 to 120 wires (480/N nodes per wire), at the
# working point, coupled (g = 50 nm) and uncoupled, 0-300 K, 10 masks:
#   series "N480":    task 1 (sine/square), the analogue of series N48 (Fig. 4(a)) for 10 times more nodes
#   series "memw480": random input (MC, KR, GR, D_eff), the analogue of series memw (Fig. 4(d))
# One input sample lasts 480*0.5 ns/N: 240 ns for one wire, 2 ns for 120 wires. N is chosen so that
# 480/N is a multiple of 4 (a whole number of drive periods per sample).
# Runs already done are skipped.
#
# Usage:  bash scan_budget480.sh J0 DJ          (working point in A/m^2, e.g. 2e12 3e12)
#         -> writes budget480.txt; then: nohup bash run_local.sh budget480.txt > budget480.log 2>&1 &
# Afterwards: bash collect_rc.sh budget480; bash mean_rc.sh budget480_results.tsv > budget480_mean.txt

if [ -z "$2" ]; then echo "usage: bash scan_budget480.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=budget480.txt
rm -f $OUT
NSEEDS=${NSEEDS:-10}     # masks (seeds)
SEP=50e-9                # nanowire separation (m)

for T in 0 100 200 300; do                                   # temperature (K)
  for C in 1 0; do                                           # coupling on / off
    for N in 1 2 4 6 10 12 20 24 30 40 60 120; do            # wires; 480/N nodes per wire
      for SEED in $(seq 1 $NSEEDS); do
        echo "N480_T${T}_N${N}_c${C}_s${SEED} sine $N $((480 / N)) $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
        echo "memw480_T${T}_N${N}_c${C}_s${SEED} random $N $((480 / N)) $T $SEP $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
