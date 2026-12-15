# Trajectories of the two walls, x1(t) (wire 1, moves to -x) and x2(t) (wire 2, moves to +x), for four separations:
# MuMax3 (open circles, every 0.25 ns) against the 1D model with the parameters of the paper (dashed) and with the
# mobility matched to MuMax3 (solid, bash run_1d.sh 0.748).
# Input (this folder): mumax/, 1d/, 1d_matched/ (two_free_gNNN.dat: time (ns), x1 (nm), x2 (nm), d (nm))
# Usage:  gnuplot plot_trajectories.gp   ->  fig_trajectories.pdf and .png (600 dpi), 15 cm wide

out = "fig_trajectories"
array G[4] = [10, 50, 200, 500]
f(dir, g) = sprintf("%s/two_free_g%03d.dat", dir, g)
has(file) = system("test -s ".file." && echo 1 || echo 0") + 0
CM = "#222222"; CP = "#888888"; CF = "#1b64be"

W = 5.91
H = 3.82
X(x) = x / W
Y(y) = y / H
set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1 enhanced; psf = 1 }
  if (fmt eq "png") { set terminal pngcairo size int(W*600), int(H*600) font "Helvetica,48" lw 6 enhanced; psf = 6 }
  set output out.".".fmt
  set multiplot
  set tics out nomirror scale 0.5
  set minussign
  set xrange [0:10]; set xtics 0, 2, 10; set mxtics 2
  set yrange [-650:650]; set ytics -600, 200, 600; set mytics 2
  set grid ytics lc rgb "#dddddd" lw 0.5
  do for [k=1:4] {
    col = (k - 1) % 2; row = (k - 1) / 2
    x0 = 0.68 + col * 2.68; y0 = 2.22 - row * 1.80
    set lmargin at screen X(x0); set rmargin at screen X(x0 + 2.40)
    set bmargin at screen Y(y0); set tmargin at screen Y(y0 + 1.50)
    set xlabel (row == 1 ? "time (ns)" : "") offset 0, 0.4
    set format x (row == 1 ? "%g" : "")
    set ylabel (col == 0 ? "wall position x (nm)" : "") offset 0.3, 0
    set format y (col == 0 ? "%g" : "")
    set label 1 sprintf("(%s) g = %d nm", word("a b c d", k), G[k]) at graph 0.03, graph 0.92 left
    if (k == 4) { set key at graph 0.98, graph 0.97 right top Left reverse samplen 1.6 spacing 0.95 width -2 } else { unset key }
    mf = f("mumax", G[k]); pf = f("1d", G[k]); qf = f("1d_matched", G[k])
    plot (has(pf) ? pf : "/dev/null") using 1:3 with lines lw 1.0 dt 2 lc rgb CP title "1D, paper", \
         (has(pf) ? pf : "/dev/null") using 1:2 with lines lw 1.0 dt 2 lc rgb CP notitle, \
         (has(qf) ? qf : "/dev/null") using 1:3 with lines lw 1.2 lc rgb CF title "1D, matched mobility", \
         (has(qf) ? qf : "/dev/null") using 1:2 with lines lw 1.2 lc rgb CF notitle, \
         (has(mf) ? mf : "/dev/null") every 25 using 1:3 with points pt 6 ps 0.32*psf lc rgb CM title "MuMax3", \
         (has(mf) ? mf : "/dev/null") every 25 using 1:2 with points pt 6 ps 0.32*psf lc rgb CM notitle
    unset label
  }
  unset multiplot
  set output
}
