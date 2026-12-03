# Figure 3 of the article (two columns, 7 in wide): the drive current.
#  (a)-(d) test accuracy over the (J0, dJ) plane: 1 wire x 40 nodes and 4 wires x 8 nodes, 0 and 300 K
#  (e)     best test accuracy vs the largest current density allowed, J0 + dJ
# Red frame: point with the highest mean CV accuracy of the panel; white frame: the working point
# used in the rest of the article (J0 = 2e12, dJ = 3e12, 4 wires).
#
# Input (all three in this folder):
#   map_v2_mean.txt and map_v2_best.txt   (bash choose_point.sh map_v2_results.tsv)
#   map_v2_best_vs_current.txt            (bash best_vs_current.sh map_v2_mean.txt > map_v2_best_vs_current.txt)
# Usage:  gnuplot plot_fig3.gp     ->  fig3_current.pdf (for the article) and fig3_current.png
#
# Style of all figures of the article: final size (no scaling in LaTeX), Helvetica 8 pt,
# temperature from light blue (0 K) to dark blue (300 K), coupled = solid line and filled symbol,
# uncoupled = dashed line and open symbol, grey reference lines: 94.7 % dashed, 42.5 % dash-dot.

if (!exists("scan")) scan = "map_v2"
mean = scan."_mean.txt"
best = scan."_best.txt"
cur  = scan."_best_vs_current.txt"
out  = "fig3_current"
J0w  = 2e12          # working point of the article
dJw  = 3e12
lab  = 85            # write the value in the cells at or above this accuracy (%)

do for [f in mean." ".best." ".cur] {
  if (system("test -s ".f." && echo yes") ne "yes") { print f." not found (see the comments at the top)"; exit }
}

# columns of map_v2_mean.txt / map_v2_best.txt: 1 T  2 Nwires  3 J0  4 dJ  5 cv_mean  6 cv_std
#                                                7 test_mean  8 test_std  9 nseeds  10 iJ0  11 idJ
# columns of map_v2_best_vs_current.txt:        1 T  2 Nwires  3 Jmax  4 J0  5 dJ  6 cv_mean  7 test_mean  8 test_std
sel(f, T, NW) = sprintf("< awk '$1 == %s && $2 == %s' %s", T, NW, f)
stats mean using 10:11 nooutput
nx = STATS_max_x
ny = STATS_max_y
# cell of the working point (4 wires)
wpi = real(system(sprintf("awk '$2 == 4 && $3 == %g && $4 == %g {print $10; exit}' %s", J0w, dJw, mean)))
wpj = real(system(sprintf("awk '$2 == 4 && $3 == %g && $4 == %g {print $11; exit}' %s", J0w, dJw, mean)))
# tic labels of the maps: the J0 and dJ values (10^12 A/m^2) at the cell indices iJ0 and idJ
xt = system("grep -v '#' ".mean." | awk '{print $10, $3/1e12}' | sort -n -u | awk '{printf \"%s\\\"%g\\\" %d\", (NR > 1 ? \", \" : \"\"), $2, $1}'")
yt = system("grep -v '#' ".mean." | awk '{print $11, $4/1e12}' | sort -n -u | awk '{printf \"%s\\\"%g\\\" %d\", (NR > 1 ? \", \" : \"\"), $2, $1}'")

# page geometry in inches (figure 7 x 4.95 in)
W = 7.0
H = 4.95
X(x) = x / W
Y(y) = y / H
Tlist  = "0 0 300 300"
NWlist = "1 4 1 4"
NVlist = "40 8 40 8"
mxl(p) = (p % 2 == 1) ? 0.45 : 2.35          # left edge of map p (in)
myb(p) = (p <= 2) ? 2.50 : 0.45              # bottom edge of map p (in)
mw = 1.80                                    # width and height of a map (in)
mh = 1.70

cT0   = "#9dc8f7"    # 0 K
cT300 = "#0f4a96"    # 300 K
cref  = "#888888"

set encoding utf8
set palette defined (0 "#440154", 1 "#482878", 2 "#3e4a89", 3 "#31688e", 4 "#26828e", \
                     5 "#1f9e89", 6 "#35b779", 7 "#6ece58", 8 "#b5de2b", 9 "#fde725")
set palette maxcolors 12
set cbrange [40:100]

do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1; fs = 1 }
  if (fmt eq "png") { set terminal pngcairo size 4200, 2970 font "Helvetica,48" lw 6; fs = 6 }   # 600 dpi
  F(s) = sprintf(",%g", s * fs)
  f55 = F(5.5)      # fonts (older gnuplot takes only a string or a variable after "font")
  f6  = F(6)
  f65 = F(6.5)
  f7  = F(7)
  f8  = F(8)
  set output out.".".fmt
  set multiplot

  # ---------------- (a)-(d): maps ----------------
  set xrange [0.5:nx + 0.5]
  set yrange [0.5:ny + 0.5]
  set tics out nomirror scale 0.4 font f6
  unset key
  set style textbox opaque noborder margins 0.3,0.3
  do for [p = 1:4] {
    T  = word(Tlist, p)
    NW = word(NWlist, p)
    bottom = (p > 2)
    left   = (p % 2 == 1)
    set lmargin at screen X(mxl(p))
    set rmargin at screen X(mxl(p) + mw)
    set bmargin at screen Y(myb(p))
    set tmargin at screen Y(myb(p) + mh)
    if (p == 1) {
      set colorbox horizontal user origin screen X(1.70), screen Y(4.74) size screen X(2.45), screen Y(0.08)
      set cbtics 10 scale 0.4 font f7
      set label 9 "test accuracy (%)" at screen X(1.60), screen Y(4.78) right font f8
    } else {
      unset colorbox
      unset label 9
    }
    if (bottom) { eval "set xtics (".xt.")"; set xlabel "J_0 (10^{12} A m^{-2})" font f8 offset 0,0.4 } \
    else        { set xtics 1,1,nx; set format x ""; unset xlabel }
    if (left)   { eval "set ytics (".yt.")"; set ylabel "{/Symbol d}J (10^{12} A m^{-2})" font f8 offset 1.2,0 } \
    else        { set ytics 1,1,ny; set format y ""; unset ylabel }
    if (NW eq "4") { set object 5 rect center wpi, wpj size 0.92, 0.92 front fs empty border lc rgb "white" lw 2 } else { unset object 5 }
    set label 1 sprintf("(%s)  %s K,  %s wire%s × %s nodes", word("a b c d", p), T, NW, (NW eq "1" ? "" : "s"), word(NVlist, p)) \
        at graph 0, graph 1.05 left font f8
    plot sel(mean, T, NW) using 10:11:(0.5):(0.5):(100*$7) with boxxyerror fs solid 1.0 noborder lc palette, \
         sel(mean, T, NW) using 10:11:(100*$7 >= lab ? sprintf("%.0f", 100*$7) : "") with labels font f55 tc rgb "black", \
         sel(best, T, NW) using 10:11:(0.46):(0.46) with boxxyerror fs empty lw 2 lc rgb "#d62728"
    unset label 1
  }
  unset label 9
  unset object 5
  unset colorbox
  unset xtics
  unset ytics

  # ---------------- (e): best accuracy vs the largest current ----------------
  set lmargin at screen X(4.70)
  set rmargin at screen X(6.92)
  set bmargin at screen Y(0.45)
  set tmargin at screen Y(3.90)
  set logscale x
  set xrange [0.4:70]
  set yrange [30:105]
  set xtics ("0.5" 0.5, "1" 1, "2" 2, "5" 5, "10" 10, "20" 20, "50" 50) out nomirror scale 0.5 font f7
  set ytics 10 out nomirror scale 0.5 font f7
  set format x "%g"
  set format y "%g"
  set mytics 2
  set grid ytics lc rgb "#dddddd" lw 0.5
  set xlabel "largest J_0 + {/Symbol d}J (10^{12} A m^{-2})" font f8 offset 0,0.3
  set ylabel "best test accuracy (%)" font f8 offset 1.0,0
  set key at screen X(6.92), screen Y(4.88) right top vertical Left reverse samplen 2.2 spacing 1.0 font f7 width -2
  set label 1 "(e)" at graph 0, graph 1.03 left font f8
  set arrow 1 from 0.4, 94.7 to 70, 94.7 nohead dt 2 lc rgb cref lw 0.8
  set arrow 2 from 0.4, 42.5 to 70, 42.5 nohead dt 4 lc rgb cref lw 0.8
  set arrow 3 from 5, graph 0 to 5, graph 1 nohead dt 3 lc rgb cref lw 0.8
  set label 2 "working point" at 5.6, 33 left rotate by 90 font f65 tc rgb "#555555" boxed
  ps0 = 0.45 * fs
  plot sel(cur, "0", "4")   using ($3/1e12):(100*$7)          with linespoints dt 1 pt 5 ps ps0 lc rgb cT0   title "4 wires × 8 nodes, 0 K", \
       sel(cur, "300", "4") using ($3/1e12):(100*$7):(100*$8) with yerrorlines dt 1 pt 5 ps ps0 lc rgb cT300 title "4 wires × 8 nodes, 300 K", \
       sel(cur, "0", "1")   using ($3/1e12):(100*$7)          with linespoints dt 2 pt 6 ps ps0 lc rgb cT0   title "1 wire × 40 nodes, 0 K", \
       sel(cur, "300", "1") using ($3/1e12):(100*$7):(100*$8) with yerrorlines dt 2 pt 6 ps ps0 lc rgb cT300 title "1 wire × 40 nodes, 300 K", \
       NaN with lines dt 2 lc rgb cref lw 0.8 title "no memory (94.7 %)", \
       NaN with lines dt 4 lc rgb cref lw 0.8 title "constant output (42.5 %)", \
       sel(cur, "300", "4") using ($3/1e12):(100*$7):(sprintf("%.0f", 100*$7)) with labels boxed offset 0,-0.9 font f6 tc rgb cT300 notitle
  unset arrow
  unset label
  unset logscale x
  unset grid
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
