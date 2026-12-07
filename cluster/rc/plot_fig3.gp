# Figure 3 of the article (two columns): working point and nanowire separation.
#  (a) best test accuracy vs the largest current density allowed, J0 + dJ (from the maps, Fig. S2)
#  (b) test accuracy vs nanowire separation at the working point, 0-300 K; "off" = uncoupled wires
#  (c) effect of the coupling, 4 wires x 8 nodes: accuracy minus that of the uncoupled wires with the
#      same mask
#  (d) the same for 12 wires x 4 nodes
# Error bars: in (a) standard deviation over the 5 masks of the maps, for 4 wires at 300 K; in (b)
# standard deviation over the 10 masks, for 0 and 300 K; in (c) and (d) standard error of the mean
# paired difference (standard deviation / sqrt(10)). (c) and (d) show 100, 200 and 300 K, the points
# of each temperature shifted a little sideways.
#
# Input (both in this folder):
#   map_v2_best_vs_current.txt   (bash best_vs_current.sh map_v2_mean.txt > map_v2_best_vs_current.txt)
#   sep_low_mean.txt             (bash mean_separation.sh sep_low_results.tsv > sep_low_mean.txt)
#   sep12_mean.txt               (bash mean_separation.sh sep12_results.tsv > sep12_mean.txt)
# Usage:  gnuplot plot_fig3.gp     ->  fig3.pdf and fig3.png (600 dpi)
#
# Rules of IOP Publishing for figures: final width 15 cm (5.91 in) for a full-width figure and 8.5 cm
# for a small one, text 8-12 pt at the final size. Layout: 2 x 2 panels, (a) (b) on top, (c) (d) below.
# Style of all figures of the article: final size (no scaling in LaTeX), Helvetica 8 pt, lines >= 0.5 pt, temperature from light blue (0 K) to dark blue (300 K), coupled = filled
# symbol and solid line, uncoupled = open symbol and dashed line, grey reference lines: 94.7 % dashed,
# 42.5 % dash-dot.

cur = "map_v2_best_vs_current.txt"
sep = "sep_low_mean.txt"
s12 = "sep12_mean.txt"
out = "fig3"

do for [f in cur." ".sep." ".s12] {
  if (system("test -s ".f." && echo yes") ne "yes") { print f." not found (see the comments at the top)"; exit }
}

# columns of map_v2_best_vs_current.txt: 1 T  2 Nwires  3 Jmax  4 J0  5 dJ  6 cv_mean  7 test_mean  8 test_std
# columns of sep_low_mean.txt and sep12_mean.txt:           1 T  2 separation_nm  3 coupling  4 test_mean  5 test_std  6 cv_mean
#                                        7 nseeds  8 diff_mean  9 diff_std
selc(T, NW) = sprintf("< awk '$1 == %s && $2 == %s' %s", T, NW, cur)
sels(T, C)  = sprintf("< awk '$1 == %s && $3 == %s' %s", T, C, sep)
sel12(T, C) = sprintf("< awk '$1 == %s && $3 == %s' %s", T, C, s12)
nse = sqrt(10)        # number of masks in the separation scans: error bars of (c), (d) = std / sqrt(10)
Tlist  = "0 50 100 150 200 250 300"
nT     = words(Tlist)
colour(i) = word("#9dc8f7 #6aabf1 #338ced #2370cd #1b64be #1757ac #0f4a96", i)
cT0   = colour(1)
cT300 = colour(nT)
cref  = "#888888"
xoff  = 1000          # x position of the uncoupled point ("off") in (b)
Tc = "100 200 300"            # temperatures shown in (c)
shift(k) = 1.07**(k - 2)      # small sideways shift of the points of the k-th temperature in (c)
ic(k) = 1 + int(word(Tc, k))/50   # its colour index

# page geometry in inches (15 cm wide, 2 x 2 panels)
W = 5.91
H = 5.02
X(x) = x / W
Y(y) = y / H
pl(k) = ((k - 1) % 2 == 0) ? 0.52 : 3.42   # left edge of panel k: (a), (c) left; (b), (d) right
pw = 2.36                                  # width of a panel
pb(k) = (k <= 2) ? 2.80 : 0.42             # bottom edge of panel k: (a), (b) top row; (c), (d) bottom row
ph = 1.62                                  # height of a panel
panel(k) = sprintf("set lmargin at screen %f; set rmargin at screen %f; set bmargin at screen %f; set tmargin at screen %f", \
                   X(pl(k)), X(pl(k) + pw), Y(pb(k)), Y(pb(k) + ph))

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1; psf = 1 }
  if (fmt eq "png") { set terminal pngcairo size int(W*600), int(H*600) font "Helvetica,48" lw 6; psf = 6 }   # 600 dpi
  set output out.".".fmt
  set multiplot
  set logscale x
  set tics out nomirror scale 0.5
  set mytics 2
  set grid ytics lc rgb "#e0e0e0" lw 1

  # ---------------- (a): best accuracy vs the largest current ----------------
  eval panel(1)
  set xrange [0.4:70]
  set yrange [30:105]
  set xtics ("1" 1, "2" 2, "5" 5, "10" 10, "20" 20, "50" 50)
  set ytics 10
  set xlabel "largest J_0 + {/Symbol d}J (10^{12} A m^{-2})" offset 0,0.3
  set ylabel "best test accuracy (%)" offset 1.2,0
  unset key
  # legend of (a), drawn by hand in two columns above the panel
  do for [e=1:4] {
    ex = (e <= 2) ? 0.52 : 1.70
    ey = (e % 2 == 1) ? 4.90 : 4.74
    ec = (e % 2 == 1) ? cT0 : cT300
    edt = (e <= 2) ? 1 : 2                  # 4 wires: solid line, filled square; 1 wire: dashed, open circle
    ept = (e <= 2) ? 5 : 6
    eps = ((e <= 2) ? 0.5 : 0.6) * psf
    set arrow 20+e from screen X(ex), screen Y(ey) to screen X(ex + 0.22), screen Y(ey) nohead lw 2 dt edt lc rgb ec
    set label 20+e "" at screen X(ex + 0.11), screen Y(ey) point pt ept ps eps lc rgb ec
    et = (e == 1 ? "4 wires, 0 K" : e == 2 ? "4 wires, 300 K" : e == 3 ? "1 wire, 0 K" : "1 wire, 300 K")
    set label 30+e et at screen X(ex + 0.28), screen Y(ey) left
  }
  set label 1 "(a)" at graph 0, graph 1.05 left
  set arrow 1 from 0.4, 94.7 to 70, 94.7 nohead dt 2 lc rgb cref lw 1
  set arrow 2 from 0.4, 42.5 to 70, 42.5 nohead dt 4 lc rgb cref lw 1
  set arrow 3 from 5, graph 0 to 5, graph 1 nohead dt 3 lc rgb cref lw 1
  set label 2 "working point" at 5, 45 rotate by 90 left offset 0.7,0 tc rgb "#555555"
  set label 3 "no memory" at 1.15, 90.5 left tc rgb "#555555"
  set label 4 "constant output" at 2.2, 38.5 left tc rgb "#555555"
  plot selc("0", "4")   using ($3/1e12):(100*$7)          with linespoints lw 2 dt 1 pt 5 ps 0.5*psf lc rgb cT0   title "4 wires, 0 K", \
       selc("300", "4") using ($3/1e12):(100*$7):(100*$8) with yerrorlines lw 2 dt 1 pt 5 ps 0.5*psf lc rgb cT300 title "4 wires, 300 K", \
       selc("0", "1")   using ($3/1e12):(100*$7)          with linespoints lw 2 dt 2 pt 6 ps 0.6*psf lc rgb cT0   title "1 wire, 0 K", \
       selc("300", "1") using ($3/1e12):(100*$7)          with linespoints lw 2 dt 2 pt 6 ps 0.6*psf lc rgb cT300 title "1 wire, 300 K"
  unset arrow
  unset label

  # ---------------- (b): accuracy vs nanowire separation ----------------
  eval panel(2)
  set xrange [7:1500]
  set yrange [70:102]
  set xtics ("10" 10, "30" 30, "100" 100, "300" 300, "off" xoff)
  set ytics 5
  set mytics 1
  set xlabel "nanowire separation g (nm)" offset 0,0.3
  set ylabel "test accuracy (%)" offset 1.2,0
  set label 1 "(b) 4 wires × 8 nodes" at graph 0, graph 1.05 left
  set arrow 1 from 7, 94.7 to 1500, 94.7 nohead dt 2 lc rgb cref lw 1
  set arrow 2 from 750, graph 0 to 750, graph 1 nohead lc rgb "#bbbbbb" lw 1
  set label 3 "no memory" at 9, 96.0 left tc rgb "#555555"
  # legend of the temperatures, two rows above (b)
  do for [i=1:nT] {
    set label 10+i word(Tlist, i)." K" at screen X(3.42 + 0.60*((i-1) % 4)), screen Y(i <= 4 ? 4.90 : 4.74) left offset 0.8,0 \
        point pt 7 ps 0.6*psf lc rgb colour(i)
  }
  plot for [i=1:nT] sels(word(Tlist, i), "1") using 2:(100*$4) with linespoints lw 2 pt 7 ps 0.45*psf lc rgb colour(i) notitle, \
       for [i=1:nT:nT-1] sels(word(Tlist, i), "1") using 2:(100*$4):(100*$5) with yerrorbars lw 1 pt 7 ps 0.45*psf lc rgb colour(i) notitle, \
       for [i=1:nT] sels(word(Tlist, i), "0") using (xoff):(100*$4):((i == 1 || i == nT) ? 100*$5 : 0) with yerrorbars lw 1 pt 6 ps 0.55*psf lc rgb colour(i) notitle
  unset arrow
  unset label 1
  unset label 3
  unset key

  # ---------------- (c): effect of the coupling, mask by mask, 4 wires x 8 nodes ----------------
  eval panel(3)
  set xrange [7:700]
  set yrange [-6:3]
  set xtics ("10" 10, "30" 30, "100" 100, "300" 300)
  set ytics 1
  set mytics 1
  set xlabel "nanowire separation g (nm)" offset 0,0.3
  set ylabel "Δ test accuracy (points)" offset 0.3,0   # coupled minus uncoupled, same mask
  set label 1 "(c) 4 wires × 8 nodes" at graph 0, graph 1.05 left
  set arrow 1 from 7, 0 to 700, 0 nohead lc rgb cref lw 1
  plot for [k=1:3] sels(word(Tc, k), "1") using ($2*shift(k)):(100*$8) with lines lw 1.5 lc rgb colour(ic(k)) notitle, \
       for [k=1:3] sels(word(Tc, k), "1") using ($2*shift(k)):(100*$8):(100*$9/nse) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(ic(k)) notitle, \
       for [k=1:3] sels(word(Tc, k), "1") using ($2*shift(k)):(100*$8) with points pt 7 ps 0.5*psf lc rgb colour(ic(k)) notitle
  unset label 1

  # ---------------- (d): effect of the coupling, 12 wires x 4 nodes ----------------
  eval panel(4)
  set ylabel "Δ test accuracy (points)" offset 0.3,0   # same quantity as (c)
  set label 1 "(d) 12 wires × 4 nodes" at graph 0, graph 1.05 left
  plot for [k=1:3] sel12(word(Tc, k), "1") using ($2*shift(k)):(100*$8) with lines lw 1.5 lc rgb colour(ic(k)) notitle, \
       for [k=1:3] sel12(word(Tc, k), "1") using ($2*shift(k)):(100*$8):(100*$9/nse) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(ic(k)) notitle, \
       for [k=1:3] sel12(word(Tc, k), "1") using ($2*shift(k)):(100*$8) with points pt 7 ps 0.5*psf lc rgb colour(ic(k)) notitle
  unset arrow
  unset label
  unset logscale x
  unset grid
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
