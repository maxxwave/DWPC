# Figure S3 of the supplementary material (full width): 4 virtual nodes per wire, 1 to 120 wires,
# at the working point (J0 = 2e12, dJ = 3e12; coupled wires at g = 50 nm).
#  (a) test accuracy, task 1                    [nwires, series V4]
#  (b) memory capacity, random input            [memory, series memv4]
#  (c) effective dimension D_eff, random input  [memory, series memv4]
# Coupled = filled symbol and solid line, uncoupled = open symbol and dashed line; error bars
# (standard deviation over the 10 masks) for the coupled and the uncoupled wires at 300 K.
#
# Input (both in this folder, the same files as for Fig. 4):
#   nwires_mean.txt   (bash mean_rc.sh nwires_results.tsv wires120_results.tsv > nwires_mean.txt)
#   memory_mean.txt   (bash mean_rc.sh memory_results.tsv wires120_results.tsv > memory_mean.txt)
# Usage:  gnuplot plot_s3.gp     ->  figS3.pdf and figS3.png (600 dpi)
# Rules of IOP Publishing for figures: final width 15 cm (5.91 in) for a full-width figure, text 8-12 pt
# at the final size. Three panels in a row; Helvetica 8 pt, lines >= 0.5 pt.

nw  = "nwires_mean.txt"
mem = "memory_mean.txt"
out = "figS3"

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
sh = 1.04             # the uncoupled points are shifted a little to the right, so the error bars do not overlap

# page geometry in inches (15 cm wide, three panels in a row)
W = 5.91
H = 2.80
X(x) = x / W
Y(y) = y / H
yb = 0.45             # bottom of the plots
yt = 2.20             # top of the plots
pl(k) = 0.50 + 1.90*(k - 1)    # left edge of panel k
pw = 1.42                      # width of a panel
yl = 2.62                      # height of the legend row

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1; psf = 1 }
  if (fmt eq "png") { set terminal pngcairo size int(W*600), int(H*600) font "Helvetica,48" lw 6; psf = 6 }   # 600 dpi
  set output out.".".fmt
  set multiplot
  set bmargin at screen Y(yb)
  set tmargin at screen Y(yt)
  set logscale x
  set xrange [0.8:150]
  set xtics ("1" 1, "4" 4, "16" 16, "64" 64)
  set xtics add ("" 2 1, "" 8 1, "" 32 1, "" 120 1)
  set tics out nomirror scale 0.5
  set grid ytics lc rgb "#e0e0e0" lw 1
  set xlabel "number of wires" offset 0,0.3
  unset key

  # legend, one row above the panels: temperatures, then coupled / uncoupled
  do for [i=1:4] {
    set label 10+i word(Tlist, i)." K" at screen X(0.50 + 0.58*(i-1)), screen Y(yl) left offset 0.8,0 \
        point pt 7 ps 0.6*psf lc rgb colour(i)
  }
  set arrow 21 from screen X(2.95), screen Y(yl) to screen X(3.17), screen Y(yl) nohead lw 2 dt 1 lc rgb "#555555"
  set label 21 "" at screen X(3.06), screen Y(yl) point pt 7 ps 0.6*psf lc rgb "#555555"
  set label 22 "coupled (g = 50 nm)" at screen X(3.23), screen Y(yl) left
  set arrow 22 from screen X(4.55), screen Y(yl) to screen X(4.77), screen Y(yl) nohead lw 2 dt 2 lc rgb "#555555"
  set label 23 "" at screen X(4.66), screen Y(yl) point pt 6 ps 0.7*psf lc rgb "#555555"
  set label 24 "uncoupled" at screen X(4.83), screen Y(yl) left

  # ---------------- (a): accuracy, 4 nodes per wire ----------------
  set lmargin at screen X(pl(1))
  set rmargin at screen X(pl(1) + pw)
  set yrange [40:101]
  set ytics 10
  set ylabel "test accuracy (%)" offset 1.4,0
  set label 1 "(a) task 1" at graph 0, graph 1.05 left
  set arrow 1 from 0.8, 94.7 to 150, 94.7 nohead dt 2 lc rgb cref lw 1
  plot sel(nw, "V4", "300", "1") using 3:(100*$9):(100*$10) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       sel(nw, "V4", "300", "0") using ($3*sh):(100*$9):(100*$10) with yerrorbars lw 1 pt 6 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(nw, "V4", word(Tlist, i), "1") using 3:(100*$9) with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
       for [i=1:4] sel(nw, "V4", word(Tlist, i), "0") using ($3*sh):(100*$9) with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
  unset arrow
  unset label

  # ---------------- (b): memory capacity ----------------
  set lmargin at screen X(pl(2))
  set rmargin at screen X(pl(2) + pw)
  set yrange [0:2.8]
  set ytics 0.5
  set ylabel "memory capacity" offset 1.4,0
  set label 1 "(b) random input" at graph 0, graph 1.05 left
  plot sel(mem, "memv4", "300", "1") using 3:12:13 with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       sel(mem, "memv4", "300", "0") using ($3*sh):12:13 with yerrorbars lw 1 pt 6 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(mem, "memv4", word(Tlist, i), "1") using 3:12 with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
       for [i=1:4] sel(mem, "memv4", word(Tlist, i), "0") using ($3*sh):12 with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
  unset label

  # ---------------- (c): effective dimension ----------------
  set lmargin at screen X(pl(3))
  set rmargin at screen X(pl(3) + pw)
  set yrange [0:9]
  set ytics 2
  set ylabel "effective dimension D_{eff}" offset 1.4,0
  set label 1 "(c) random input" at graph 0, graph 1.05 left
  plot sel(mem, "memv4", "300", "1") using 3:18:19 with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       sel(mem, "memv4", "300", "0") using ($3*sh):18:19 with yerrorbars lw 1 pt 6 ps 0 lc rgb colour(4), \
       for [i=1:4] sel(mem, "memv4", word(Tlist, i), "1") using 3:18 with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
       for [i=1:4] sel(mem, "memv4", word(Tlist, i), "0") using ($3*sh):18 with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
  unset label
  unset logscale x
  unset grid
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
