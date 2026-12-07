# Figure 4 of the article (full width, 2 x 3 panels): number of wires, memory and effective dimension at the
# working point (J0 = 2e12, dJ = 3e12; wires coupled at g = 50 nm unless said otherwise), 1 to 120 wires.
#  top row, task 1 (sine/square), test accuracy vs number of wires:
#   (a) 480 nodes in total (480/N per wire; one input sample lasts 240 ns for 1 wire, 2 ns for 120)  [budget480, N480]
#   (b) 12 nodes per wire (6 ns per sample)                                                          [nwires, V12]
#   (c) 4 nodes per wire (2 ns per sample, one period of the drive)                                  [nwires, V4]
#  bottom row, random input:
#   (d) memory capacity vs nanowire separation, 4 wires x 8 nodes (coupled)                         [memory, mem]
#   (e) memory capacity vs number of wires, 480 nodes in total                                      [budget480, memw480]
#   (f) effective dimension D_eff vs number of wires, 480 nodes in total                            [budget480, memw480]
# Coupled = filled symbol and solid line, uncoupled = open symbol and dashed line; error bars (standard
# deviation over the 10 masks) for the coupled wires at 300 K. One wire is stored as coupled and uncoupled.
#
# Input (all in this folder):
#   nwires_mean.txt     (bash mean_rc.sh nwires_results.tsv wires120_results.tsv > nwires_mean.txt)
#   memory_mean.txt     (bash mean_rc.sh memory_results.tsv wires120_results.tsv > memory_mean.txt)
#   budget480_mean.txt  (bash collect_rc.sh budget480; bash mean_rc.sh budget480_results.tsv > budget480_mean.txt)
# Usage:  gnuplot plot_fig4.gp     ->  fig4.pdf and fig4.png (600 dpi)
# IOP rules for figures: final width 15 cm (5.91 in), text 8-12 pt at the final size (here Helvetica 8 pt).

nw  = "nwires_mean.txt"
mem = "memory_mean.txt"
bud = "budget480_mean.txt"
out = "fig4"

do for [f in nw." ".mem." ".bud] {
  if (system("test -s ".f." && echo yes") ne "yes") { print f." not found (see the comments at the top)"; exit }
}

# columns of <scan>_mean.txt: 1 series  2 T  3 Nwires  4 Nv  5 separation_nm  6 coupling  7 mask  8 nseeds
#   9 test_mean  10 test_std  11 cv_mean  12 MC_mean  13 MC_std  14 KR_mean  15 KR_std  16 GR_mean  17 GR_std
#   18 Deff_mean  19 Deff_std
sel(f, s, T, C) = sprintf("< awk '$1 == \"%s\" && $2 == %s && $6 == %s' %s", s, T, C, f)
Tlist = "0 100 200 300"
colour(i) = word("#9dc8f7 #338ced #1b64be #0f4a96", i)
cref = "#888888"

# page geometry in inches (15 cm wide, 2 rows x 3 columns)
W = 5.91
H = 4.45
X(x) = x / W
Y(y) = y / H
pl(k) = word("0.47 2.42 4.37", (k - 1) % 3 + 1) + 0    # left edge of panel k (a-c top row, d-f bottom row)
pw = 1.50                                              # width of a panel
pb(k) = (k <= 3) ? 2.58 : 0.42                         # bottom edge
ph = 1.40                                              # height of a panel
panel(k) = sprintf("set lmargin at screen %f; set rmargin at screen %f; set bmargin at screen %f; set tmargin at screen %f", \
                   X(pl(k)), X(pl(k) + pw), Y(pb(k)), Y(pb(k) + ph))
yl = 4.32                                              # height of the legend row

# the three curves of a panel: error bars (coupled, 300 K), coupled (solid), uncoupled (dashed)
set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1; psf = 1 }
  if (fmt eq "png") { set terminal pngcairo size int(W*600), int(H*600) font "Helvetica,48" lw 6; psf = 6 }   # 600 dpi
  set output out.".".fmt
  set multiplot
  set tics out nomirror scale 0.5
  set grid ytics lc rgb "#e0e0e0" lw 1
  set minussign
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

  # ---------------- top row: test accuracy, task 1 ----------------
  set logscale x
  set xrange [0.8:150]
  set xtics ("1" 1, "4" 4, "16" 16, "64" 64)
  set xtics add ("" 2 1, "" 8 1, "" 32 1, "" 120 1)
  set xlabel "number of wires" offset 0,0.3
  set ylabel "test accuracy (%)" offset 1.4,0
  do for [k=1:3] {
    eval panel(k)
    f = word(bud." ".nw." ".nw, k)
    s = word("N480 V12 V4", k)
    if (k == 1) { set yrange [85:101]; set ytics 5 }
    if (k == 2) { set yrange [65:101]; set ytics 10 }
    if (k == 3) { set yrange [45:101]; set ytics 10 }
    set label 1 ((k == 1) ? "(a) 480 nodes in total" : (k == 2) ? "(b) 12 nodes per wire" : "(c) 4 nodes per wire") at graph 0, graph 1.06 left
    set arrow 1 from 0.8, 94.7 to 150, 94.7 nohead dt 2 lc rgb cref lw 1
    plot sel(f, s, "300", "1") using 3:(100*$9):(100*$10) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
         for [i=1:4] sel(f, s, word(Tlist, i), "1") using 3:(100*$9) with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
         for [i=1:4] sel(f, s, word(Tlist, i), "0") using 3:(100*$9) with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
    unset arrow 1
    unset label 1
  }

  # ---------------- (d): memory capacity vs separation ----------------
  eval panel(4)
  set xrange [7:700]
  set xtics ("10" 10, "30" 30, "100" 100, "300" 300)
  set yrange [0:1.3]
  set ytics 0.2
  set xlabel "nanowire separation g (nm)" offset 0,0.3
  set ylabel "memory capacity" offset 1.4,0
  set label 1 "(d) 4 wires × 8 nodes" at graph 0, graph 1.06 left
  plot sel(mem, "mem", "300", "1") using 5:12:13 with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(mem, "mem", word(Tlist, i), "1") using 5:12 with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i)
  unset label 1

  # ---------------- (e), (f): memory capacity and effective dimension, 480 nodes in total ----------------
  set xrange [0.8:150]
  set xtics ("1" 1, "4" 4, "16" 16, "64" 64)
  set xtics add ("" 2 1, "" 8 1, "" 32 1, "" 120 1)
  set xlabel "number of wires" offset 0,0.3
  do for [k=5:6] {
    eval panel(k)
    c = (k == 5) ? 12 : 18             # column of the mean (the standard deviation is the next one)
    if (k == 5) { set yrange [0:2.8]; set ytics 0.5; set ylabel "memory capacity" offset 1.4,0 }
    if (k == 6) { set yrange [0:7]; set ytics 1; set ylabel "effective dimension D_{eff}" offset 1.4,0 }
    set label 1 ((k == 5) ? "(e) 480 nodes in total" : "(f) 480 nodes in total") at graph 0, graph 1.06 left
    plot sel(bud, "memw480", "300", "1") using 3:c:c+1 with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
         for [i=1:4] sel(bud, "memw480", word(Tlist, i), "1") using 3:c with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
         for [i=1:4] sel(bud, "memw480", word(Tlist, i), "0") using 3:c with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
    unset label 1
  }
  unset logscale x
  unset grid
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
