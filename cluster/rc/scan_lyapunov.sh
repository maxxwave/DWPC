#!/bin/bash
# Largest Lyapunov exponent of the driven DWs vs the amplitude of the drive (program Lyapunov_multi), to check
# whether the band of low accuracy around J0 = 8-10e12 A/m^2 (Fig. S2) is the chaotic regime of the driven
# double-well oscillator. Constant drive j(t) = J0 sin(2 pi f t), no input, T = 0.
# J0 = 0.25e12 ... 30e12 A/m^2 in steps of 0.25e12, for one wire and for 4 wires coupled at g = 50 nm:
# 240 runs of a few seconds each (1000 periods after 200 periods of transient).
# Names: ly1_J0250 = 1 wire, J0 = 2.50e12 (J0 in units of 1e10 A/m^2); ly4_... = 4 wires.
#
# Usage:  bash scan_lyapunov.sh
#         nohup bash run_local.sh lyapunov.txt > lyapunov.log 2>&1 &
# Afterwards: bash collect_lyapunov.sh; gnuplot plot_lyapunov.gp

OUT=lyapunov.txt
rm -f $OUT
for NW in 1 4; do
  C=1; [ $NW -eq 1 ] && C=0
  for K in $(seq 1 120); do
    J0=$(awk -v k=$K 'BEGIN { printf "%.4g", k * 0.25e12 }')
    echo "ly${NW}_J$(printf %04d $((K * 25))) lyapunov $NW 1 0 50e-9 $C $J0 0 1" >> $OUT
  done
done
echo "$OUT: $(wc -l < $OUT) runs"
