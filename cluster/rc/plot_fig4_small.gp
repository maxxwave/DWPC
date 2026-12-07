# Former Fig. 4 of the article (kept for the supplementary if needed): small budgets, 48 and 40 nodes in total
# (J0 = 2e12, dJ = 3e12; wires coupled at g = 50 nm unless said otherwise).
#  (a) test accuracy vs number of wires, 48 nodes in total (48/N nodes per wire)     [nwires, series N48]
#  (b) test accuracy vs number of wires, 12 nodes per wire (1-120 wires)              [nwires, series V12]
#  (c) memory capacity vs nanowire separation, 4 wires x 8 nodes (coupled)            [memory, series mem]
#  (d) memory capacity vs number of wires, 40 nodes in total (1x40, 2x20, 5x8, 10x4)   [memory, series memw]
# Coupled = filled symbol and solid line, uncoupled = open symbol and dashed line; error bars
# (standard deviation over the 10 masks) for the coupled wires at 300 K.
#
# Input (both in this folder):
#   nwires_mean.txt   (bash collect_rc.sh nwires; bash collect_rc.sh wires120;
#                      bash mean_rc.sh nwires_results.tsv wires120_results.tsv > nwires_mean.txt)
#   memory_mean.txt   (bash collect_rc.sh memory; bash mean_rc.sh memory_results.tsv wires120_results.tsv > memory_mean.txt)
# Usage:  gnuplot plot_fig4_small.gp     ->  fig4_small.pdf and fig4_small.png (600 dpi)
# Rules of IOP Publishing for figures: final width 15 cm (5.91 in) for a full-width figure, text 8-12 pt
# at the final size. Layout: 2 x 2 panels, (a) (b) on top, (c) (d) below; Helvetica 8 pt, lines >= 0.5 pt.

nw  = "nwires_mean.txt"
mem = "memory_mean.txt"
out = "fig4_small"

do for [f in nw." ".mem] {
  if (system("test -s ".f." && echo yes") ne "yes") { print f." not found (see the comments at the top)"; exit }
}

# columns of <scan>_mean.txt: 1 series  2 T  3 Nwires  4 Nv  5 separation_nm  6 coupling  7 mask  8 nseeds
#   9 test_mean  10 test_std  11 cv_mean  12 MC_mean  13 MC_std  14 KR_mean  15 KR_std  16 GR_mean  17 GR_std
#   18 Deff_mean  19 Deff_std
sel(f, s, T, C) = sprintf("< awk '$1 == \"%s\" && $2 == %s && $6 == %s' %s", s, T, C, f)
Tlist = "0 100 200 300"
colour(i) = word("#9dc8f7 #338ced #1b64be #0f4a96", i)
cref = "#888888"

# page geometry in inches (15 cm wide, 2 x 2 panels; the same as Fig. 3)
W = 5.91
H = 4.95
X(x) = x / W
Y(y) = y / H
pl(k) = ((k - 1) % 2 == 0) ? 0.52 : 3.42   # left edge of panel k: (a), (c) left; (b), (d) right
pw = 2.36                                  # width of a panel
pb(k) = (k <= 2) ? 2.80 : 0.42             # bottom edge of panel k: (a), (b) top row; (c), (d) bottom row
ph = 1.62                                  # height of a panel
panel(k) = sprintf("set lmargin at screen %f; set rmargin at screen %f; set bmargin at screen %f; set tmargin at screen %f", \
                   X(pl(k)), X(pl(k) + pw), Y(pb(k)), Y(pb(k) + ph))
yl = 4.80                                  # height of the legend row

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1; psf = 1 }
  if (fmt eq "png") { set terminal pngcairo size int(W*600), int(H*600) font "Helvetica,48" lw 6; psf = 6 }   # 600 dpi
  set output out.".".fmt
  set multiplot
  set logscale x
  set tics out nomirror scale 0.5
  set grid ytics lc rgb "#e0e0e0" lw 1
  unset key

  # legend, one row above the panels: temperatures, then coupled / uncoupled
  do for [i=1:4] {
    set label 10+i word(Tlist, i)." K" at screen X(0.52 + 0.60*(i-1)), screen Y(yl) left offset 0.8,0 \
        point pt 7 ps 0.6*psf lc rgb colour(i)
  }
  set arrow 21 from screen X(3.00), screen Y(yl) to screen X(3.22), screen Y(yl) nohead lw 2 dt 1 lc rgb "#555555"
  set label 21 "" at screen X(3.11), screen Y(yl) point pt 7 ps 0.6*psf lc rgb "#555555"
  set label 22 "coupled (g = 50 nm)" at screen X(3.28), screen Y(yl) left
  set arrow 22 from screen X(4.60), screen Y(yl) to screen X(4.82), screen Y(yl) nohead lw 2 dt 2 lc rgb "#555555"
  set label 23 "" at screen X(4.71), screen Y(yl) point pt 6 ps 0.7*psf lc rgb "#555555"
  set label 24 "uncoupled" at screen X(4.88), screen Y(yl) left

  # ---------------- (a): accuracy, 48 nodes in total ----------------
  eval panel(1)
  set xrange [0.8:15]
  set xtics ("1" 1, "2" 2, "3" 3, "4" 4, "6" 6, "12" 12)
  set yrange [80:101]
  set ytics 5
  set xlabel "number of wires" offset 0,0.3
  set ylabel "test accuracy (%)" offset 1.4,0
  set label 1 "(a) 48 nodes in total" at graph 0, graph 1.05 left
  set arrow 1 from 0.8, 94.7 to 15, 94.7 nohead dt 2 lc rgb cref lw 1
  plot sel(nw, "N48", "300", "1") using 3:(100*$9):(100*$10) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(nw, "N48", word(Tlist, i), "1") using 3:(100*$9) with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
       for [i=1:4] sel(nw, "N48", word(Tlist, i), "0") using 3:(100*$9) with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
  unset arrow
  unset label

  # ---------------- (b): accuracy, 12 nodes per wire ----------------
  eval panel(2)
  set xrange [0.8:150]
  set xtics ("1" 1, "4" 4, "16" 16, "64" 64)
  set xtics add ("" 2 1, "" 8 1, "" 32 1, "" 120 1)
  set yrange [65:101]
  set ytics 5
  set label 1 "(b) 12 nodes per wire" at graph 0, graph 1.05 left
  set arrow 1 from 0.8, 94.7 to 150, 94.7 nohead dt 2 lc rgb cref lw 1
  plot sel(nw, "V12", "300", "1") using 3:(100*$9):(100*$10) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(nw, "V12", word(Tlist, i), "1") using 3:(100*$9) with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
       for [i=1:4] sel(nw, "V12", word(Tlist, i), "0") using 3:(100*$9) with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
  unset arrow
  unset label

  # ---------------- (c): memory capacity vs separation ----------------
  eval panel(3)
  set xrange [7:700]
  set xtics ("10" 10, "30" 30, "100" 100, "300" 300)
  set yrange [0:1.3]
  set ytics 0.2
  set xlabel "nanowire separation g (nm)" offset 0,0.3
  set ylabel "memory capacity" offset 1.4,0
  set label 1 "(c) 4 wires × 8 nodes" at graph 0, graph 1.05 left
  plot sel(mem, "mem", "300", "1") using 5:12:13 with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(mem, "mem", word(Tlist, i), "1") using 5:12 with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i)
  unset label

  # ---------------- (d): memory capacity, 40 nodes in total ----------------
  eval panel(4)
  set xrange [0.8:13]
  set xtics ("1" 1, "2" 2, "5" 5, "10" 10)
  set yrange [0:2]
  set ytics 0.5
  set xlabel "number of wires" offset 0,0.3
  set label 1 "(d) 40 nodes in total" at graph 0, graph 1.05 left
  plot sel(mem, "memw", "300", "1") using 3:12:13 with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(mem, "memw", word(Tlist, i), "1") using 3:12 with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
       for [i=1:4] sel(mem, "memw", word(Tlist, i), "0") using 3:12 with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
  unset label
  unset logscale x
  unset grid
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
