#!/bin/bash
# Best accuracy as a function of the largest current density allowed, from map_mean.txt
# (written by choose_point.sh). For each T, Nwires and limit Jmax, the working point is the (J0, dJ)
# with J0 + dJ <= Jmax (the peak current amplitude) that has the highest mean cv accuracy;
# its mean and std test accuracy are reported. Ties: the smallest J0, then the smallest dJ.
# Usage: bash best_vs_current.sh map_mean.txt > map_best_vs_current.txt
IN=$1
JMAX="0.5e12 1e12 1.5e12 2e12 3e12 4e12 5e12 7e12 1e13 1.5e13 2e13 3e13 4e13 6e13"
echo "# T Nwires Jmax J0 dJ cv_mean test_mean test_std"
for T in $(grep -v "#" $IN | awk '{print $1}' | sort -g -u); do
for NW in $(grep -v "#" $IN | awk '{print $2}' | sort -n -u); do
for JM in $JMAX; do
  grep -v "#" $IN | awk -v T=$T -v NW=$NW -v JM=$JM '$1 == T && $2 == NW && $3 + $4 <= JM * (1 + 1e-9)' \
    | sort -s -k5,5gr | head -1 | awk -v JM=$JM '{print $1, $2, JM, $3, $4, $5, $7, $8}'
done; done; done
