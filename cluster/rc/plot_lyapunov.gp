# Chaos of the driven DWs vs the amplitude J0 of the drive (constant drive j(t) = J0 sin(2 pi f t), no input, T = 0),
# from scan_lyapunov.sh (program Lyapunov_multi). Full width, two panels with a common J0 axis:
#   (a) bifurcation diagram: position of the DW of one wire at the start of each of the last 200 periods of the drive
#   (b) largest Lyapunov exponent: one wire (filled symbols, solid line) and 4 wires coupled at g = 50 nm (open, dashed)
# The grey band marks J0 = 8-10e12 A/m^2, the band of low accuracy of the maps of task 1 (Fig. S2).
#
# Input (all in this folder, from bash collect_lyapunov.sh): lyapunov_all.txt, strobe_1.txt
# Usage:  gnuplot plot_lyapunov.gp     ->  fig_lyapunov.pdf and fig_lyapunov.png (600 dpi)
# IOP rules for figures: final width 15 cm (5.91 in), text 8-12 pt at the final size (here Helvetica 8 pt).

ly = "lyapunov_all.txt"
st = "strobe_1.txt"
out = "fig_lyapunov"
do for [f in ly." ".st] {
  if (system("test -s ".f." && echo yes") ne "yes") { print f." not found (run bash collect_lyapunov.sh first)"; exit }
}
xs = 52.81                                   # pinning minimum x* (nm)
c1 = "#1b64be"                               # one wire
c4 = "#d1662a"                               # 4 coupled wires

W = 5.91
H = 3.70
X(x) = x / W
Y(y) = y / H
pl = 0.62; pw = 5.10                         # left edge and width of both panels
set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1 enhanced; psf = 1 }
  if (fmt eq "png") { set terminal pngcairo size int(W*600), int(H*600) font "Helvetica,48" lw 6 enhanced; psf = 6 }
  set output out.".".fmt
  set multiplot
  set tics out nomirror scale 0.5
  set minussign
  set xrange [0:30.5]
  set xtics 0, 5, 30
  set mxtics 5
  set object 1 rect from 8, graph 0 to 10, graph 1 behind fc rgb "#e8e8e8" fs solid 1.0 noborder

  # ---------------- (a) bifurcation diagram, one wire ----------------
  set lmargin at screen X(pl); set rmargin at screen X(pl + pw)
  set bmargin at screen Y(2.05); set tmargin at screen Y(3.50)
  set format x ""
  set yrange [-200:200]
  set ytics -200, 100, 200
  set ylabel "DW position x (nm)" offset 0.6, 0
  set label 1 "(a) one wire: DW position once per period of the drive" at graph 0, graph 1.07 left
  set label 2 "+x*" at 30.3, xs + 14 right tc rgb "#777777"
  set label 3 "−x*" at 30.3, -xs - 14 right tc rgb "#777777"
  set arrow 1 from 0, xs to 30.5, xs nohead dt 2 lc rgb "#999999" lw 0.8
  set arrow 2 from 0, -xs to 30.5, -xs nohead dt 2 lc rgb "#999999" lw 0.8
  plot st using ($1/1e12):3 with points pt 7 ps 0.08*psf lc rgb c1 notitle
  unset label; unset arrow

  # ---------------- (b) largest Lyapunov exponent ----------------
  set bmargin at screen Y(0.42); set tmargin at screen Y(1.80)
  set format x "%g"
  set xlabel "drive amplitude J_0 (10^{12} A m^{−2})" offset 0, 0.3
  set yrange [*:*]
  set autoscale y
  set ytics auto
  set ylabel "λ_{max} (ns^{−1})" offset 0.6, 0
  set label 1 "(b) largest Lyapunov exponent" at graph 0, graph 1.07 left
  set label 2 "low-accuracy band (Fig. S2)" at 9, graph 0.92 center font ",".(7*psf)
  set arrow 1 from 0, 0 to 30.5, 0 nohead lc rgb "#999999" lw 0.8
  set key at graph 0.98, graph 0.06 bottom right reverse Left samplen 2.5 spacing 1.1
  plot ly using ($1 == 1 ? $2/1e12 : 1/0):3 with linespoints lw 1.2 dt 1 pt 7 ps 0.30*psf lc rgb c1 title "1 wire", \
       ly using ($1 == 4 ? $2/1e12 : 1/0):3 with linespoints lw 1.2 dt 2 pt 6 ps 0.35*psf lc rgb c4 title "4 wires, coupled at 50 nm"
  unset label; unset arrow; unset key; unset xlabel
  unset multiplot
  set output
}
print "written ".out.".pdf and ".out.".png"
