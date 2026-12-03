# Nanowire-separation scan (scan_separation.sh), one curve per temperature:
#  (a) test accuracy vs separation; "off" = the same 4 wires without coupling
#  (b) effect of the coupling: accuracy minus that of the uncoupled wires with the same seed (mask)
# Bars: standard deviation over the 5 seeds (shown for 0 K and 300 K in (a), for all in (b)).
# Before:  bash collect_rc.sh sep_low
#          bash mean_separation.sh sep_low_results.tsv > sep_low_mean.txt
# Usage:   gnuplot -e "scan='sep_low'" plot_separation.gp   ->  sep_low_separation.pdf and .png
#
# columns of <scan>_mean.txt:
#  1 T  2 separation_nm  3 coupling  4 test_mean  5 test_std  6 cv_mean  7 nseeds  8 diff_mean  9 diff_std

if (!exists("scan")) scan = "sep_low"
data  = scan."_mean.txt"
out   = scan."_separation"
Tlist = "0 50 100 150 200 250 300"
xoff  = 1000                                    # x position of the uncoupled point ("off")

if (system("test -s ".data." && echo yes") ne "yes") {
  print data." not found: first run   bash mean_separation.sh ".scan."_results.tsv > ".data
  exit
}

coupled(T)   = sprintf("< awk '$1 == %s && $3 == 1' %s", T, data)
uncoupled(T) = sprintf("< awk '$1 == %s && $3 == 0' %s", T, data)
colour(i)    = word("#9dc8f7 #6aabf1 #338ced #2370cd #1b64be #1757ac #0f4a96", i)
nT = words(Tlist)
bars(i) = (i == 1 || i == nT)                   # error bars in (a) only for the lowest and highest T

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size 3.37in,5.2in font "Helvetica,8" lw 1; lfont = ",6.5"; ps0 = 0.5 }
  if (fmt eq "png") { set terminal pngcairo size 2022,3120 font "Helvetica,48" lw 6; lfont = ",38"; ps0 = 3.0 }   # 600 dpi
  set output out.".".fmt
  set multiplot layout 2,1 margins 0.14,0.97,0.08,0.90 spacing 0,0.08
  set logscale x
  set xtics out nomirror
  set ytics out nomirror
  set grid ytics lc rgb "#dddddd" lw 0.5

  # (a) accuracy vs separation
  set xrange [7:1500]
  set xtics ("10" 10, "20" 20, "50" 50, "100" 100, "200" 200, "500" 500, "off" xoff)
  set yrange [*:101.5]
  set xlabel "nanowire separation g (nm)"
  set ylabel "test accuracy (%)"
  set key at screen 0.55, screen 0.985 center top horizontal maxcols 4 samplen 1.5 spacing 1.0 width 1.5 title "T (K)"
  set arrow 1 from 7,94.7 to 1500,94.7 nohead dt 2 lc rgb "#888888" lw 0.8
  set arrow 2 from 750, graph 0 to 750, graph 1 nohead lc rgb "#bbbbbb" lw 0.5
  set label 1 "(a)" at graph 0.03, graph 0.07
  set label 2 "limit without memory" at 12,95.6 font lfont tc rgb "#888888"
  plot for [i=1:nT] coupled(word(Tlist, i)) using 2:(100*$4) with linespoints lc rgb colour(i) pt 7 ps ps0 title word(Tlist, i), \
       for [i=1:nT] (bars(i) ? coupled(word(Tlist, i)) : "< true") using 2:(100*$4):(100*$5) with yerrorbars lc rgb colour(i) pt 7 ps ps0 notitle, \
       for [i=1:nT] uncoupled(word(Tlist, i)) using (xoff):(100*$4):(bars(i) ? 100*$5 : 0) with yerrorbars lc rgb colour(i) pt 6 ps ps0 notitle

  # (b) effect of the coupling, seed by seed
  unset arrow 1
  unset arrow 2
  unset label 2
  unset key
  set xrange [7:700]
  set xtics ("10" 10, "20" 20, "50" 50, "100" 100, "200" 200, "500" 500)
  set yrange [*:*]
  set ylabel "accuracy - uncoupled (%)"
  set label 1 "(b)" at graph 0.03, graph 0.07
  set arrow 3 from 7,0 to 700,0 nohead lc rgb "#888888" lw 0.8
  plot for [i=2:nT] coupled(word(Tlist, i)) using 2:(100*$8):(100*$9) with yerrorlines lc rgb colour(i) pt 7 ps ps0 notitle
  unset arrow 3
  unset label 1
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
