#!/bin/bash
# Second scan of spoken digits (same protocol as scan_spoken.sh, same table spoken.txt, so the runs that are
# already done are skipped). Two parts, the long runs first so that all cores stay busy:
#  1) spkw: 16 nodes per wire and more wires, 1, 2, 4, 8, 16 and 32 (16 to 512 nodes per time step,
#     257 to 8193 features), at 0 and 300 K, coupled and uncoupled, NSEEDS_W masks (default 5).
#     One utterance always takes 16 x 16 x 0.5 ns = 128 ns; a run takes about N/4 times as long as one of
#     the first scan (32 wires: about 8 times). With more than 2 x 800 features the readout uses the dual
#     form of the ridge regression (same weights, much faster; needs the DWPC version of 7 Dec 2026).
#  2) spk: the first scan with 10 masks instead of 3, and also at 25 and 50 K.
#
# Usage:  bash scan_spoken2.sh J0 DJ          (working point in A/m^2, e.g. 2e12 3e12)
#         -> writes spoken.txt; then: nohup bash run_local.sh spoken.txt > spoken.log 2>&1 &
# Afterwards: bash collect_rc.sh spoken; bash mean_rc.sh spoken_results.tsv > spoken_mean.txt

if [ -z "$2" ]; then echo "usage: bash scan_spoken2.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=spoken.txt
rm -f $OUT
NSEEDS_W=${NSEEDS_W:-5}

# 1) 16 nodes per wire, more wires (largest first)
for N in 32 16 8 4 2 1; do
  for T in 300 0; do
    for C in 1 0; do
      if [ $N -eq 1 ] && [ $C -eq 0 ]; then continue; fi
      for SEED in $(seq 1 $NSEEDS_W); do
        echo "spkw_T${T}_N${N}_c${C}_s${SEED} spoken $N 16 $T 50e-9 $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

# 2) 64 nodes in total (as in the first scan), 10 masks, two more temperatures
for T in 0 25 50 100 200 300; do
  for N in 1 2 4 8 16; do
    for C in 1 0; do
      if [ $N -eq 1 ] && [ $C -eq 0 ]; then continue; fi
      for SEED in $(seq 1 10); do
        echo "spk_T${T}_N${N}_c${C}_s${SEED} spoken $N $((64 / N)) $T 50e-9 $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs ($(grep -c '^spkw' $OUT) new spkw; of the spk runs, those of the first scan are skipped)"
