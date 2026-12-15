# Coupling of two domain walls without notches: MuMax3 (open circles, run_all.sh + collect.sh) against the 1D model
# with the parameters of the paper (dashed, bash run_1d.sh) and with its wall width scaled so that its mobility
# matches MuMax3 (solid, bash run_1d.sh 0.748). Full width, three panels:
#   (a) mean outward displacement of the two walls vs time, for every separation g (lines: 1D with matched mobility,
#       or 1D as in the paper when 1d_matched/ does not exist)
#   (b) the displacement after 2 ns and after 10 ns vs g
#   (c) velocity of one free wall vs field (mobility), which turns the coupling field into a velocity
# Input (this folder): 1d/*.dat, 1d_matched/*.dat, mumax/*.dat, summary.txt (bash collect.sh)
# Usage:  gnuplot plot_coupling_nopin.gp   ->  fig_coupling_nopin.pdf and .png (600 dpi)
# IOP rules for figures: final width 15 cm (5.91 in), text 8-12 pt at the final size (here Helvetica 8 pt).

if (system("test -s summary.txt && echo yes") ne "yes") { print "summary.txt not found (run bash collect.sh first)"; exit }
out = "fig_coupling_nopin"
array G[6] = [10, 20, 50, 100, 200, 500]
array C[6] = ["#1b2f6e", "#1b64be", "#2a9d8f", "#7fa34a", "#e09a2b", "#c44e2b"]
hasmatch = system("ls 1d_matched/two_free_g*.dat 2>/dev/null | wc -l") + 0
D1 = hasmatch ? "1d_matched" : "1d"
f1(i) = sprintf("%s/two_free_g%03d.dat", D1, G[i])
fm(i) = sprintf("mumax/two_free_g%03d.dat", G[i])
hm(i) = system("test -s ".fm(i)." && echo 1 || echo 0") + 0
hasmob = system("ls mumax/mobility_B*.dat 2>/dev/null | wc -l") + 0
set datafile missing "-"

W = 5.91
H = 2.30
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
  set bmargin at screen Y(0.42); set tmargin at screen Y(1.98)

  # ---------------- (a) displacement vs time ----------------
  set lmargin at screen X(0.50); set rmargin at screen X(2.15)
  set xrange [0:10]; set xtics 0, 2, 10; set mxtics 2
  set yrange [0:*]; set ytics auto
  set xlabel "time (ns)" offset 0, 0.4
  set ylabel "outward displacement (nm)" offset 1.2, 0
  set label 1 "(a) two free walls" at graph 0, graph 1.07 left
  if (hm(1) + hm(3) + hm(6) > 0) { set label 2 (hasmatch ? "lines: 1D, matched mobility; circles: MuMax3" : "lines: 1D model; circles: MuMax3") at graph 0.97, graph 0.04 right font ",".(7*psf) }
  set offsets 0, 0, graph 0.35, 0                 # room for the key above the curves
  set key at graph 0.03, graph 0.98 top left Left reverse maxrows 3 samplen 1.2 spacing 1.0 width -1 title "g (nm)"
  plot for [i=1:6] f1(i) using 1:4 with lines lw 1.0 lc rgb C[i] title sprintf("%d", G[i]), \
       for [i=1:6] (hm(i) ? fm(i) : "/dev/null") every 25 using 1:4 with points pt 6 ps 0.28*psf lc rgb C[i] notitle
  unset label; unset key; set offsets 0, 0, 0, 0

  # ---------------- (b) displacement after 2 and 10 ns vs separation ----------------
  set lmargin at screen X(2.68); set rmargin at screen X(4.10)
  set logscale x; set xrange [7:700]; set xtics ("10" 10, "100" 100); set mxtics 10
  set xlabel "separation g (nm)"
  set ylabel "displacement (nm)" offset 1.2, 0
  set label 1 "(b) after 2 and 10 ns" at graph 0, graph 1.07 left
  set key default
  set key inside bottom left Left reverse samplen 1.2 spacing 1.0 width -2 title ""
  plot "summary.txt" every :::0::0 using 1:(hasmatch ? $13 : $5) with linespoints lw 1.0 pt 7 ps 0.25*psf lc rgb "#1b64be" title "10 ns", \
       "" every :::0::0 using 1:(hasmatch ? $11 : $3) with linespoints lw 1.0 pt 7 ps 0.25*psf lc rgb "#d1662a" title "2 ns", \
       "" every :::0::0 using 1:(hasmatch ? $5 : 1/0) with lines lw 0.8 dt 2 lc rgb "#1b64be" notitle, \
       "" every :::0::0 using 1:(hasmatch ? $3 : 1/0) with lines lw 0.8 dt 2 lc rgb "#d1662a" notitle, \
       "" every :::0::0 using 1:9 with points pt 6 ps 0.45*psf lc rgb "#1b64be" notitle, \
       "" every :::0::0 using 1:7 with points pt 6 ps 0.45*psf lc rgb "#d1662a" notitle
  unset label; unset key; unset logscale x; set mxtics

  # ---------------- (c) mobility ----------------
  set lmargin at screen X(4.62); set rmargin at screen X(5.82)
  set xrange [0:3.3]; set xtics 0, 1, 3; set mxtics 2
  set yrange [0:*]
  set xlabel "field B (mT)"
  set ylabel "wall velocity (m s^{−1})" offset 1.2, 0
  set label 1 "(c) one free wall" at graph 0, graph 1.07 left
  set offsets 0, 0, graph 0.08, 0
  set key default
  set key inside top left Left reverse samplen 1.2 spacing 1.0 width -2 title ""
  plot "summary.txt" every :::1::1 using 1:2 with linespoints lw 0.8 dt 2 pt 7 ps 0.2*psf lc rgb "#444444" title "1D model", \
       "" every :::1::1 using 1:(hasmatch ? $4 : 1/0) with linespoints lw 1.0 pt 7 ps 0.25*psf lc rgb "#1b64be" title (hasmatch ? "1D, matched" : ""), \
       "" every :::1::1 using 1:3 with points pt 6 ps 0.45*psf lc rgb "#444444" title (hasmob ? "MuMax3" : "")
  unset label; unset key; set offsets 0, 0, 0, 0
  unset multiplot
  set output
}
