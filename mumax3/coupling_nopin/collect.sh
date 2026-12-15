#!/bin/bash
# Wall positions from the MuMax3 tables (folders *.out of this folder), in the format of the 1D files of run_1d.sh:
#   mumax/two_free_gNNN.dat : time (ns, from the release of the walls), x1 (nm), x2 (nm),
#                             mean outward displacement d = ((x2 - x2(0)) - (x1 - x1(0))) / 2 (nm)
#   mumax/mobility_BNN.dat  : time (ns), x (nm)
# A head-to-head wall at x in a wire of length L gives <mx> = 2 x / L, so x = <mx> L / 2. In the two-wire runs the
# frozen columns (regions 3, 4: 2 of the 4096 columns of a wire) are added to the average of their wire.
# Then summary.txt: mean outward displacement of the two walls after 1, 2, 5 and 10 ns, and the velocity of the free
# wall (slope between 1 and 2 ns), for the 1D model (1d/), MuMax3 (mumax/) and the 1D model with the mobility
# matched to MuMax3 (1d_matched/, bash run_1d.sh 0.748).
cd $(dirname $0)
mkdir -p mumax
for d in two_free_g*.out; do
  [ -s $d/table.txt ] || continue
  awk -v L=10.24e-6 -v f=0.00048828125 '!/^#/ {
        x1 = ((1 - f) * $5 + f * $11) * L / 2 * 1e9
        x2 = ((1 - f) * $8 + f * $14) * L / 2 * 1e9
        if (t0 == "") {t0 = $1; a = x1; b = x2}
        printf "%.4f %.3f %.3f %.3f\n", ($1 - t0) * 1e9, x1, x2, ((x2 - b) - (x1 - a)) / 2 }' $d/table.txt > mumax/${d%.out}.dat
done
for d in mobility_B*.out; do
  [ -s $d/table.txt ] || continue
  awk -v L=5.12e-6 '!/^#/ { if (t0 == "") t0 = $1
        printf "%.4f %.3f\n", ($1 - t0) * 1e9, $2 * L / 2 * 1e9 }' $d/table.txt > mumax/${d%.out}.dat
done

# mean outward displacement (column 4) at the times 1, 2, 5, 10 ns
disp () {
  awk '{for (k = 1; k <= 4; k++) if (!(k in v) && $1 >= T[k] - 1e-6) v[k] = $4}
       BEGIN {T[1] = 1; T[2] = 2; T[3] = 5; T[4] = 10}
       END {for (k = 1; k <= 4; k++) printf " %7s", (k in v) ? sprintf("%.1f", v[k]) : "-"}' $1
}
# velocity: slope of x(t) between 1 and 2 ns (least squares)
slope () {
  awk '$1 >= 1 && $1 <= 2 {n++; sx += $1; sy += $2; sxx += $1 * $1; sxy += $1 * $2}
       END {if (n > 1) printf " %7.1f", (n * sxy - sx * sy) / (n * sxx - sx * sx); else printf " %7s", "-"}' $1
}

{
echo "# Two free walls: mean outward displacement (nm) after 1, 2, 5, 10 ns"
echo "# g(nm)   1D: 1ns    2ns    5ns   10ns   MuMax3: 1ns    2ns    5ns   10ns   1D matched: 1ns  2ns   5ns   10ns"
for G in 10 20 50 100 200 500; do
  N=two_free_g$(printf "%03d" $G).dat
  printf "%5d   " $G
  for D in 1d mumax 1d_matched; do
    if [ -s $D/$N ]; then disp $D/$N; else printf " %7s %7s %7s %7s" - - - -; fi
    printf "    "
  done
  echo
done
echo
echo "# One free wall: velocity (m/s) at the field B"
echo "# B(mT)    1D  MuMax3  1D matched"
for B in 05 10 20 30; do
  N=mobility_B$B.dat
  printf "%5s " $(awk -v b=$B 'BEGIN {print b / 10}')
  for D in 1d mumax 1d_matched; do
    if [ -s $D/$N ]; then slope $D/$N; else printf " %7s" -; fi
  done
  echo
done
} > summary.txt
cat summary.txt
