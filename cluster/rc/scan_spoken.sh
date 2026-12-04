#!/bin/bash
# Spoken digits (FSDD: Jackson, Nicolas, Theo, Yweweler; 50 utterances of each digit, 2000 in total)
# with several wires and current input (program spoken_multi of DWPC), masked input (MASK=binary):
# MFCC with 13 coefficients x 16 time steps (spoken_digit_files/fsdd4_mfcc13x16.data, made by
# spoken_digit_files/make_mfcc.py from the FSDD recordings). At every time step the 13 coefficients are
# mixed by a random binary mask into 64 node inputs, NV = 64/NW nodes per wire, each held for 0.5 ns;
# the features are the DW positions at the end of every node (16 x 64 = 1024 per utterance).
# Half of the utterances of every digit and speaker train the readout, the other half test it.
# The seed sets the mask (and the thermal noise): NSEEDS masks (default 3) at every temperature.
# One run takes about 30 min on one core (2000 utterances x 16 steps x 64 nodes x 0.5 ns).
#
# Usage:  bash scan_spoken.sh J0 DJ          (working point in A/m^2, e.g. 2e12 3e12)
#         -> writes spoken.txt; then: nohup bash run_local.sh spoken.txt > spoken.log 2>&1 &
# Afterwards: bash collect_rc.sh spoken; bash mean_rc.sh spoken_results.tsv > spoken_mean.txt
# (SAVE_STATES=1 bash run_local.sh spoken.txt also writes all reservoir states, about 20 MB per run.)

if [ -z "$2" ]; then echo "usage: bash scan_spoken.sh J0 DJ"; exit 1; fi
J0=$1
DJ=$2
OUT=spoken.txt
rm -f $OUT
NSEEDS=${NSEEDS:-3}

for T in 0 100 200 300; do                          # temperature (K)
  for N in 1 2 4 8 16; do                           # wires; 64/N nodes per wire per time step
    for C in 1 0; do                                # coupling on / off (one wire: only once)
      if [ $N -eq 1 ] && [ $C -eq 0 ]; then continue; fi
      for SEED in $(seq 1 $NSEEDS); do
        echo "spk_T${T}_N${N}_c${C}_s${SEED} spoken $N $((64 / N)) $T 50e-9 $C $J0 $DJ $SEED binary" >> $OUT
      done
    done
  done
done

echo "$OUT: $(wc -l < $OUT) runs"
