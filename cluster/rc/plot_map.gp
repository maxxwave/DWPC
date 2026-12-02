# Accuracy maps of the (J0, dJ) scan, four panels: T = 0 and 300 K, 1 and 4 wires.
# Input: map_mean.txt and map_best.txt, written by   bash choose_point.sh map_results.tsv
# (for another scan, e.g. map_all:   gnuplot -e "scan='map_all'" plot_map.gp)
# Usage: gnuplot plot_map.gp     ->  map_accuracy.pdf (for the manuscript) and map_accuracy.png
# Works while the scan is still running: cells without results stay white.
# Cells at or above 'lab' show their value (%); the red frame marks the working point.
#
# columns of map_mean.txt and map_best.txt:
#  1 T  2 Nwires  3 J0  4 dJ  5 cv_mean  6 cv_std  7 test_mean  8 test_std  9 nseeds  10 iJ0  11 idJ

col  = 7            # quantity shown: 7 test accuracy, 5 cross-validation accuracy, 8 or 6 their std
amin = 40           # colour scale (%); 42.5 % = constant output on the sine/square test set
amax = 100
step = 5            # width of one colour band (%)
lab  = 85           # write the value in every cell at or above this accuracy (%); 101 = no values
if (!exists("scan")) scan = "map"   # files of another scan: gnuplot -e "scan='map_all'" plot_map.gp
mean = scan."_mean.txt"
best = scan."_best.txt"
out  = scan."_accuracy"

Tlist  = "0 0 300 300"      # temperature (K) of panels a, b, c, d
NWlist = "1 4 1 4"          # number of wires of panels a, b, c, d
if (!exists("NVlist")) NVlist = "40 8 40 8"   # nodes per wire of panels a, b, c, d (first map: "40 10 40 10")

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

# perceptually uniform palette (viridis): dark = low, bright = high, in bands of 'step' %
set palette defined (0 "#440154", 1 "#482878", 2 "#3e4a89", 3 "#31688e", 4 "#26828e", \
                     5 "#1f9e89", 6 "#35b779", 7 "#6ece58", 8 "#b5de2b", 9 "#fde725")
set palette maxcolors int((amax - amin) / step)
isacc = (col == 5 || col == 7)

do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size 7in,5.4in font "Helvetica,10" lw 1; lfont = ",6.5" }
  if (fmt eq "png") { set terminal pngcairo size 2100,1620 font "Helvetica,30" lw 3; lfont = ",19" }
  set output out.".".fmt

  set multiplot layout 2,2 margins 0.08,0.86,0.09,0.95 spacing 0.08,0.12
  set colorbox user origin screen 0.885, screen 0.25 size screen 0.022, screen 0.5
  set cblabel cblab
  if (isacc) { set cbrange [amin:amax]; set cbtics step } else { set cbrange [0:*]; set cbtics autofreq }
  set xrange [0.5:nx+0.5]
  set yrange [0.5:ny+0.5]
  set tics out nomirror scale 0.5
  set format x ""      # tick labels come from the data (xtic, ytic below)
  set format y ""
  unset key

  do for [p=1:4] {
    T  = word(Tlist, p)
    NW = word(NWlist, p)
    set title sprintf("(%s)  T = %s K,  %s wire%s × %s nodes", word("a b c d", p), T, NW, (NW eq "1" ? "" : "s"), word(NVlist, p))
    if (p > 2)        { set xlabel "J_0 (10^{12} A m^{-2})" }  else { unset xlabel }
    if (p % 2 == 1)   { set ylabel "{/Symbol d}J (10^{12} A m^{-2})" } else { unset ylabel }
    plot sel(mean, T, NW) using 10:11:(0.5):(0.5):(100*column(col)):xtic(sprintf("%g", $3/1e12)):ytic(sprintf("%g", $4/1e12)) \
           with boxxyerror fs solid 1.0 noborder lc palette, \
         sel(mean, T, NW) using 10:11:((isacc && 100*column(col) >= lab) ? sprintf("%.0f", 100*column(col)) : "") \
           with labels font lfont tc rgb "black", \
         sel(best, T, NW) using 10:11:(0.47):(0.47) with boxxyerror fs empty lw 2.5 lc rgb "#d62728"
  }
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png  (red frame: working point with the highest mean cv accuracy)"
