# Accuracy maps of the (J0, dJ) scan, four panels: T = 0 and 300 K, 1 and 4 wires.
# Input: map_mean.txt and map_best.txt, written by   bash choose_point.sh map_results.tsv
# Usage: gnuplot plot_map.gp     ->  map_accuracy.pdf (for the manuscript) and map_accuracy.png
# Works while the scan is still running: cells without results stay white.
#
# columns of map_mean.txt and map_best.txt:
#  1 T  2 Nwires  3 J0  4 dJ  5 cv_mean  6 cv_std  7 test_mean  8 test_std  9 nseeds  10 iJ0  11 idJ

col  = 7            # quantity shown: 7 test accuracy, 5 cross-validation accuracy, 8 or 6 their std
amin = 50           # colour scale (%) for the accuracies; 50 % = chance level for sine/square
amax = 100
mean = "map_mean.txt"
best = "map_best.txt"
out  = "map_accuracy"

Tlist  = "0 0 300 300"      # temperature (K) of panels a, b, c, d
NWlist = "1 4 1 4"          # number of wires of panels a, b, c, d (N_v = 40 / Nwires)

# rows of one panel: lines of the file with the given T and Nwires
sel(f, T, NW) = sprintf("< awk '$1 == %s && $2 == %s' %s", T, NW, f)

# size of the grid (number of J0 and dJ values)
stats mean using 10:11 nooutput
nx = STATS_max_x
ny = STATS_max_y

if (col == 5) { cblab = "cross-validation accuracy (%)" }
if (col == 7) { cblab = "test accuracy (%)" }
if (col == 6) { cblab = "std of the cross-validation accuracy (%)" }
if (col == 8) { cblab = "std of the test accuracy (%)" }

set encoding utf8

# one-hue sequential palette, light = low, dark = high
set palette defined (0 "#cce3fd", 1 "#84b9f3", 2 "#338ced", 3 "#1b64be", 4 "#0e3d7e")

do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size 7in,5.4in font "Helvetica,10" lw 1; psz = 1.0 }
  if (fmt eq "png") { set terminal pngcairo size 2100,1620 font "Helvetica,30" lw 3; psz = 3.0 }
  set output out.".".fmt

  set multiplot layout 2,2 margins 0.08,0.86,0.09,0.95 spacing 0.08,0.12
  set colorbox user origin screen 0.885, screen 0.25 size screen 0.022, screen 0.5
  set cblabel cblab
  if (col == 6 || col == 8) { set cbrange [0:*] } else { set cbrange [amin:amax] }
  set xrange [0.5:nx+0.5]
  set yrange [0.5:ny+0.5]
  set tics out nomirror scale 0.5
  set format x ""      # tick labels come from the data (xtic, ytic below)
  set format y ""
  unset key

  do for [p=1:4] {
    T  = word(Tlist, p)
    NW = word(NWlist, p)
    set title sprintf("(%s)  T = %s K,  %s wire%s × %d nodes", word("a b c d", p), T, NW, (NW eq "1" ? "" : "s"), 40/NW)
    if (p > 2)        { set xlabel "J_0 (10^{12} A m^{-2})" }  else { unset xlabel }
    if (p % 2 == 1)   { set ylabel "{/Symbol d}J (10^{12} A m^{-2})" } else { unset ylabel }
    plot sel(mean, T, NW) using 10:11:(0.5):(0.5):(100*column(col)):xtic(sprintf("%g", $3/1e12)):ytic(sprintf("%g", $4/1e12)) \
           with boxxyerror fs solid 1.0 noborder lc palette, \
         sel(best, T, NW) using 10:11 with points pt 7 ps psz lc rgb "white", \
         sel(best, T, NW) using 10:11 with points pt 6 ps psz lc rgb "black"
  }
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png  (circle: working point with the highest mean cv accuracy)"
