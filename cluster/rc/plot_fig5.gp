# Figure 5 of the article (full width): spoken digits (FSDD, 4 speakers, MFCC 13 x 16 with a random binary mask).
#  top row, one test utterance (Jackson) through the reservoir of 4 coupled wires x 16 nodes (mask 1):
#   (a) its MFCC, every coefficient standardised over the training utterances
#   (b) the masked node inputs u' (0 to 1, amplitude of the current pulse), 64 nodes = 4 wires x 16 nodes, one row per node
#   (c), (d) DW displacement Delta x from the bottom of its well at the end of every node (nm), at 0 K and 300 K
#  bottom row:
#   (e) confusion matrix at 300 K, 4 wires coupled, the 10 masks together (1000 test utterances per digit)
#   (f) test accuracy vs number of wires, 64 nodes in total (series spk, 10 masks); time per utterance on the top axis
#   (g) test accuracy vs 1-64 wires, 16 nodes per wire (series spkw, 5 masks, 0 and 300 K); nodes per time step on
#       the top axis (one utterance always takes 16 x 16 x 0.5 ns = 128 ns)
#
# Input (all in this folder):
#   fig5_*.dat, fig5_info.gp   (bash prep_fig5.sh)
#   spoken_mean.txt            (bash collect_rc.sh spoken; bash mean_rc.sh spoken_results.tsv > spoken_mean.txt)
# Usage:  gnuplot plot_fig5.gp     ->  fig5.pdf and fig5.png (600 dpi)
# IOP rules for figures: final width 15 cm (5.91 in), text 8-12 pt at the final size (here Helvetica 8 pt).

mean = "spoken_mean.txt"
out  = "fig5"

do for [f in "fig5_mfcc.dat fig5_inputs.dat fig5_dx_T0.dat fig5_dx_T300.dat fig5_conf_T0.dat fig5_conf_T300.dat fig5_info.gp ".mean] {
  if (system("test -s ".f." && echo yes") ne "yes") { print f." not found (see the comments at the top)"; exit }
}
load "fig5_info.gp"      # D (digit of the example utterance), acc0, acc300 (accuracy of the confusion matrices, %)

# MFCC-only readout (ridge on the 208 MFCC values, the same protocol), test accuracy in %, see the Methods
ctrl_lin = 92.0
ctrl_sq  = 93.5

# columns of spoken_mean.txt: 1 series  2 T  3 Nwires  4 Nv  5 separation_nm  6 coupling  7 mask  8 nseeds  9 test_mean  10 test_std
# (one wire is stored as coupled; it is also the first point of the uncoupled line)
sel(S, T, C) = sprintf("< awk '$1 == \"%s\" && $2 == %s && ($6 == %s || $3 == 1)' %s", S, T, C, mean)
Tlist = "0 100 200 300"
colour(i) = word("#9dc8f7 #338ced #1b64be #0f4a96", i)
cref = "#777777"

# page geometry in inches
W = 5.91
H = 4.05
X(x) = x / W
Y(y) = y / H
margins(l, w, b, h) = sprintf("set lmargin at screen %f; set rmargin at screen %f; set bmargin at screen %f; set tmargin at screen %f", \
                              X(l), X(l + w), Y(b), Y(b + h))
cbox(l, b, h) = sprintf("set colorbox user origin screen %f, screen %f size screen %f, screen %f", X(l), Y(b), X(0.06), Y(h))
yt = 2.55; ht = 1.25          # top row: bottom edge and height
yb = 0.40; hb = 1.25          # bottom row
pw = 0.88                     # width of the heat maps of the top row

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size W*1in, H*1in font "Helvetica,8" lw 1; psf = 1 }
  if (fmt eq "png") { set terminal pngcairo size int(W*600), int(H*600) font "Helvetica,48" lw 6; psf = 6 }   # 600 dpi
  set output out.".".fmt
  set multiplot
  set tics out nomirror scale 0.5
  set cbtics out scale 0.5
  set minussign
  unset key

  # ---------------- (a) MFCC of the example utterance ----------------
  eval margins(0.42, pw, yt, ht)
  eval cbox(0.42 + pw + 0.05, yt, ht)
  set palette defined (-3 "#2166ac", 0 "#f7f7f7", 3 "#b2182b")
  set cbrange [-3:3]
  set cbtics 1
  set cblabel "z-score" offset 0.9,0
  set xrange [0.5:16.5]
  set yrange [0.5:13.5]
  set xtics (1, 8, 16)
  set ytics (1, 4, 7, 10, 13)
  set xlabel "time step" offset 0,0.4
  set ylabel "MFCC coefficient" offset 0.2,0
  set label 1 sprintf("(a) MFCC, digit %d", D) at graph 0, graph 1.07 left
  plot "fig5_mfcc.dat" matrix using ($1 + 1):($2 + 1):3 with image
  unset label

  # ---------------- (b) masked node inputs ----------------
  eval margins(2.10, pw, yt, ht)
  eval cbox(2.10 + pw + 0.05, yt, ht)
  set palette defined (0 "#ffffff", 1 "#0f4a96")
  set cbrange [0:1]
  set cbtics 0.5
  unset cblabel
  set label 2 "u′" at screen X(2.10 + pw + 0.08), screen Y(yt + ht + 0.0875) center   # colour bar title
  set yrange [0.5:64.5]
  set ytics ("1" 8.5, "2" 24.5, "3" 40.5, "4" 56.5) scale 0
  set ylabel "wire" offset 0.2,0
  do for [k=1:3] { set arrow k from 0.5, 16*k + 0.5 to 16.5, 16*k + 0.5 nohead lw 0.75 lc rgb "#444444" front }
  set label 1 "(b) node inputs" at graph 0, graph 1.07 left
  plot "fig5_inputs.dat" matrix using ($1 + 1):($2 + 1):3 with image
  unset label

  # ---------------- (c), (d) DW displacement from the bottom of the well ----------------
  set palette defined (-5 "#5e3c99", 0 "#f7f7f7", 5 "#e66101")
  set cbrange [-5:5]
  set cbtics 2
  set ytics ("" 8.5, "" 24.5, "" 40.5, "" 56.5) scale 0
  unset ylabel
  eval margins(3.45, pw, yt, ht)
  unset colorbox
  set label 1 "(c) DW, 0 K" at graph 0, graph 1.07 left
  plot "fig5_dx_T0.dat" matrix using ($1 + 1):($2 + 1):3 with image
  eval margins(4.50, pw, yt, ht)
  eval cbox(4.50 + pw + 0.05, yt, ht)
  set label 1 "(d) DW, 300 K" at graph 0, graph 1.07 left
  set label 2 "Δx (nm)" at screen X(4.50 + pw + 0.02), screen Y(yt + ht + 0.0875) left   # colour bar title
  plot "fig5_dx_T300.dat" matrix using ($1 + 1):($2 + 1):3 with image
  unset label
  unset arrow

  # ---------------- (e) confusion matrix at 300 K (logarithmic colour scale; a blank cell = no utterance) ----------------
  set palette defined (0 "#d4e5f7", 1 "#6fa8dc", 2 "#1b64be", 3 "#08306b")
  set logscale cb
  set cbrange [0.1:100]
  set cbtics ("0.1" 0.1, "1" 1, "10" 10, "100" 100)
  set cblabel "% of the true digit" offset -0.6,0
  set xrange [-0.5:9.5]
  set yrange [9.5:-0.5]
  set xtics 0, 1, 9 scale 0
  set ytics 0, 1, 9 scale 0
  set xlabel "predicted digit" offset 0,0.4
  set ylabel "true digit" offset 0.2,0
  eval margins(0.42, 1.25, yb, hb)
  eval cbox(0.42 + 1.25 + 0.05, yb, hb)
  set label 1 "(e) 300 K, ".acc300." %" at graph 0, graph 1.07 left
  plot "fig5_conf_T300.dat" matrix using 1:2:($3 > 0 ? $3 : NaN) with image
  unset label
  unset logscale cb
  unset cblabel
  unset colorbox

  # ---------------- (f) accuracy vs number of wires, 64 nodes in total ----------------
  eval margins(2.62, 1.45, yb, hb)
  set logscale x
  set xrange [0.8:70]
  set xtics ("1" 1, "2" 2, "4" 4, "8" 8, "16" 16) scale 0.5
  set x2range [0.8:70]
  set logscale x2
  set x2tics ("512" 1, "256" 2, "128" 4, "64" 8, "32" 16) out scale 0.5
  set x2label "time per utterance (ns)" offset 0,-0.4
  set yrange [78:98]
  set ytics 80, 5, 95 scale 0.5
  set xlabel "number of wires" offset 0,0.4
  set ylabel "test accuracy (%)" offset 0.2,0
  set grid ytics lc rgb "#e0e0e0" lw 1
  set label 1 "(f) 64 nodes in total" at graph 0, graph 1.30 left
  set arrow 1 from 0.8, ctrl_lin to 70, ctrl_lin nohead dt 2 lw 1 lc rgb cref
  set arrow 2 from 0.8, ctrl_sq  to 70, ctrl_sq  nohead dt 3 lw 1 lc rgb cref
  set label 2 "MFCC + squares" at 0.9, ctrl_sq + 1.0 left tc rgb cref
  set label 3 "MFCC" at 0.9, ctrl_lin - 0.9 left tc rgb cref
  do for [i=1:4] {      # temperature at the end of every curve (mean of coupled and uncoupled at 16 wires)
    yi = real(system(sprintf("awk '$1 == \"spk\" && $2 == %s && $3 == 16 { s += $9; n++ } END { print 100*s/n }' %s", word(Tlist, i), mean)))
    set label 10+i word(Tlist, i)." K" at 19, yi left tc rgb colour(i)
  }
  # key: coupled / uncoupled
  set arrow 3 from 1.0, 79.6 to 1.4, 79.6 nohead lw 1.5 dt 1 lc rgb "#555555"
  set label 4 "" at 1.2, 79.6 point pt 7 ps 0.45*psf lc rgb "#555555"
  set label 5 "coupled" at 1.5, 79.6 left
  set arrow 4 from 6.5, 79.6 to 9.0, 79.6 nohead lw 1.5 dt 2 lc rgb "#555555"
  set label 6 "" at 7.65, 79.6 point pt 6 ps 0.55*psf lc rgb "#555555"
  set label 7 "uncoupled" at 9.8, 79.6 left
  plot sel("spk", "300", "1") using 3:(100*$9):(100*$10) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       for [i=1:4] sel("spk", word(Tlist, i), "1") using 3:(100*$9) with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(i), \
       for [i=1:4] sel("spk", word(Tlist, i), "0") using 3:(100*$9) with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(i)
  unset label
  unset arrow

  # ---------------- (g) accuracy vs number of wires, 16 nodes per wire (one utterance always takes 128 ns) ----------------
  eval margins(4.40, 1.45, yb, hb)
  set xrange [0.8:100]
  set xtics ("1" 1, "2" 2, "4" 4, "8" 8, "16" 16, "32" 32, "64" 64) scale 0.5
  set x2range [0.8:100]
  set x2tics ("16" 1, "64" 4, "256" 16, "1024" 64) out scale 0.5
  set x2label "nodes per time step" offset 0,-0.4
  set yrange [55:100]
  set ytics 60, 10, 100 scale 0.5
  unset ylabel
  set label 1 "(g) 16 nodes per wire" at graph 0, graph 1.30 left
  set arrow 1 from 0.8, ctrl_lin to 70, ctrl_lin nohead dt 2 lw 1 lc rgb cref
  set arrow 2 from 0.8, ctrl_sq  to 70, ctrl_sq  nohead dt 3 lw 1 lc rgb cref
  set label 11 "0 K" at 1.5, 97.5 center tc rgb colour(1)    # labels above the 0 K curve and below the 300 K curve
  set label 14 "300 K" at 6, 76 left tc rgb colour(4)
  plot sel("spkw", "300", "1") using 3:(100*$9):(100*$10) with yerrorbars lw 1 pt 7 ps 0 lc rgb colour(4), \
       for [k in "1 4"] sel("spkw", word(Tlist, int(k)), "1") using 3:(100*$9) with linespoints lw 1.5 dt 1 pt 7 ps 0.45*psf lc rgb colour(int(k)), \
       for [k in "1 4"] sel("spkw", word(Tlist, int(k)), "0") using 3:(100*$9) with linespoints lw 1.5 dt 2 pt 6 ps 0.55*psf lc rgb colour(int(k))
  unset label
  unset arrow
  unset logscale x
  unset logscale x2
  unset x2tics
  unset x2label
  unset grid
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
