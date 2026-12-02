# Test accuracy vs nanowire separation, one curve per temperature (scan_separation.sh).
# The point "off" at the right is the same 4 wires without coupling (infinite separation).
# Before:  bash collect_rc.sh sep_low
#          bash mean_separation.sh sep_low_results.tsv > sep_low_mean.txt
# Usage:   gnuplot -e "scan='sep_low'" plot_separation.gp   ->  sep_low_separation.pdf and .png
#
# columns of <scan>_mean.txt: 1 T  2 separation_nm  3 coupling  4 test_mean  5 test_std  6 cv_mean  7 nseeds

if (!exists("scan")) scan = "sep_low"
data  = scan."_mean.txt"
out   = scan."_separation"
Tlist = "0 50 100 150 200 250 300"
xoff  = 1000                                    # x position of the uncoupled point ("off")

if (system("test -s ".data." && echo yes") ne "yes") {
  print data." not found: first run   bash mean_separation.sh ".scan."_results.tsv > ".data
  exit
}

# one temperature: coupled points vs separation, then the uncoupled point at x = xoff
coupled(T)   = sprintf("< awk '$1 == %s && $3 == 1' %s", T, data)
uncoupled(T) = sprintf("< awk '$1 == %s && $3 == 0' %s", T, data)
colour(i)    = word("#9dc8f7 #6aabf1 #338ced #2370cd #1b64be #1757ac #0f4a96", i)

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size 3.37in,2.8in font "Helvetica,8" lw 1; lfont = ",6.5"; ps0 = 0.6 }
  if (fmt eq "png") { set terminal pngcairo size 1011,840 font "Helvetica,24" lw 3; lfont = ",19"; ps0 = 1.8 }
  set output out.".".fmt
  set logscale x
  set xrange [7:1500]
  set xtics ("10" 10, "20" 20, "50" 50, "100" 100, "200" 200, "500" 500, "off" xoff) out nomirror
  set yrange [30:105]
  set ytics 10 out nomirror
  set grid ytics lc rgb "#dddddd" lw 0.5
  set xlabel "nanowire separation g (nm)"
  set ylabel "test accuracy (%)"
  set key bottom left opaque samplen 2 spacing 1.0 title "T (K)" maxrows 4
  set arrow 1 from 7,42.5 to 1500,42.5 nohead dt 2 lc rgb "#888888" lw 0.8
  set arrow 2 from 7,94.7 to 1500,94.7 nohead dt 2 lc rgb "#888888" lw 0.8
  set arrow 3 from 750, graph 0 to 750, graph 1 nohead lc rgb "#bbbbbb" lw 0.5
  set label 2 "limit without memory" at 12,96.8 font lfont tc rgb "#888888"
  plot for [i=1:words(Tlist)] coupled(word(Tlist, i)) using 2:(100*$4):(100*$5) \
         with yerrorlines lc rgb colour(i) pt 7 ps ps0 title word(Tlist, i), \
       for [i=1:words(Tlist)] uncoupled(word(Tlist, i)) using (xoff):(100*$4):(100*$5) \
         with yerrorbars lc rgb colour(i) pt 6 ps ps0 notitle
  unset output
}
print "written ".out.".pdf and ".out.".png"
