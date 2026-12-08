#!/bin/bash
# Data for Fig. 5 (spoken digits), from the files of the spoken scan (see README):
#   spoken_predictions_all.tsv, example_mfcc.txt, example_inputs.txt, example_states_T0.txt, example_states_T300.txt
# and the full MFCC file (for the mean and standard deviation of every coefficient).
# Writes (one row per coefficient or node, one column per time step):
#   fig5_mfcc.dat              13 x 16  MFCC of the example utterance, each coefficient standardised over the training utterances
#   fig5_inputs.dat            64 x 16  node inputs u' after the mask (0 to 1)
#   fig5_dx_T0.dat, _T300.dat  64 x 16  DW displacement from the bottom of its well, x - (+-x*), in nm (4 wires x 16 nodes)
# and the confusion matrices (row: true digit 0-9, column: predicted digit 0-9, in % of the row), 4 wires coupled, all masks of the scan together:
#   fig5_conf_T0.dat, fig5_conf_T300.dat
# and fig5_info.gp (the digit of the example and the test accuracy of the two confusion matrices, read by plot_fig5.gp)
# Usage:  bash prep_fig5.sh [digit]      (digit of the example utterance, default 6; Jackson, test utterance 26)

D=${1:-6}
LINE=$((D + 1))                 # line of the example files (lines 1-10 = digits 0-9)
XSTAR=52.81                     # bottom of the wells of the pinning potential (nm)
MFCC=../../spoken_digit_files/fsdd4_mfcc13x16.data

for f in spoken_predictions_all.tsv example_mfcc.txt example_inputs.txt example_states_T0.txt example_states_T300.txt $MFCC; do
  if [ ! -s $f ]; then echo "$f not found"; exit 1; fi
done

# MFCC: the first file gives the mean and standard deviation of every coefficient over the training utterances
# (as in the code: of every digit and speaker, the first 25 of the 50 lines are training, the last 25 test)
awk -v L=$LINE 'NR == FNR { if ((FNR - 1) % 50 >= 25) next
                            for (b = 0; b < 13; b++) for (t = 1; t <= 16; t++) { x = $(b*16 + t); s[b] += x; q[b] += x*x }; n += 16; next }
  FNR == L { for (b = 0; b < 13; b++) { m = s[b]/n; sd = sqrt(q[b]/n - m*m)
                                        for (t = 1; t <= 16; t++) printf "%g ", ($(b*16 + t) - m)/sd
                                        print "" } }' $MFCC example_mfcc.txt > fig5_mfcc.dat

# node inputs: column t*64 + q + 1 holds node q at time step t
awk -v L=$LINE 'NR == L { for (q = 0; q < 64; q++) { for (t = 0; t < 16; t++) printf "%g ", $(t*64 + q + 1); print "" } }' \
    example_inputs.txt > fig5_inputs.dat

# DW displacement from the bottom of the well in which the DW sits
for T in 0 300; do
  awk -v L=$LINE -v xs=$XSTAR 'NR == L { for (q = 0; q < 64; q++) { for (t = 0; t < 16; t++) { x = $(t*64 + q + 1)
                                          printf "%g ", (x > 0) ? x - xs : x + xs }; print "" } }' \
      example_states_T$T.txt > fig5_dx_T$T.dat
done

# confusion matrices, 4 wires coupled at 50 nm, the 3 masks together
for T in 0 300; do
  awk -v r="^spk_T${T}_N4_c1_s" '$1 ~ r { c[$3, $4]++; n[$3]++ }
     END { for (d = 0; d < 10; d++) { for (p = 0; p < 10; p++) printf "%g ", 100*c[d, p]/n[d]; print "" } }' \
      spoken_predictions_all.tsv > fig5_conf_T$T.dat
done

# test accuracy of the two confusion matrices (mean of the diagonal, every row has the same number of utterances)
A0=$(awk '{ s += $NR } END { printf "%.1f", s/NR }' fig5_conf_T0.dat)
A300=$(awk '{ s += $NR } END { printf "%.1f", s/NR }' fig5_conf_T300.dat)
echo "D = $D; acc0 = \"$A0\"; acc300 = \"$A300\"" > fig5_info.gp

echo "digit $D, accuracy $A0 % (0 K) and $A300 % (300 K): fig5_mfcc.dat fig5_inputs.dat fig5_dx_T0.dat fig5_dx_T300.dat fig5_conf_T0.dat fig5_conf_T300.dat fig5_info.gp"
