# Results of the scan "number of wires N vs current" (scan_N_current.sh), at 300 K.
#  (a) best test accuracy vs the largest current density allowed, one curve per N
#  (b) best test accuracy vs N, for currents up to Jcap
# In both, the working point is chosen by the cross-validation accuracy.
#
# Before:  bash collect_rc.sh N_current
#          bash choose_point.sh N_current_results.tsv
#          bash best_vs_current.sh N_current_mean.txt > N_current_best_vs_current.txt
# Usage:   gnuplot plot_N_current.gp     ->  N_current.pdf and N_current.png
#
# columns of N_current_best_vs_current.txt:
#  1 T  2 Nwires  3 Jmax  4 J0  5 dJ  6 cv_mean  7 test_mean  8 test_std

data  = "N_current_best_vs_current.txt"
out   = "N_current"
Nlist = "1 2 4 8 16 32 64"                 # numbers of wires to draw
Jcap  = 5e12                               # current limit of panel (b) (A/m^2)
T     = 300

if (system("test -s ".data." && echo yes") ne "yes") {
  print data." not found: first run   bash best_vs_current.sh N_current_mean.txt > ".data
  exit
}

# rows of one N, and the row of each N at the current limit Jcap
oneN(N)  = sprintf("< awk '$1 == %g && $2 == %s' %s", T, N, data)
atcap    = sprintf("< awk '$1 == %g && $3 == %g' %s | sort -n -k2,2", T, Jcap, data)

# one colour per N, light (few wires) to dark (many wires)
colour(i) = word("#6aabf1 #519ced #338ced #2370cd #1b64be #1757ac #0f4a96", i)

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size 7in,2.9in font "Helvetica,9" lw 1; lfont = ",7"; ps0 = 0.6 }
  if (fmt eq "png") { set terminal pngcairo size 2100,870 font "Helvetica,27" lw 3; lfont = ",21"; ps0 = 1.8 }
  set output out.".".fmt
  set multiplot layout 1,2 margins 0.085,0.98,0.16,0.95 spacing 0.07,0

  # reference lines: constant output (42.5 %) and limit without memory (94.7 %)
  set arrow 1 from graph 0, first 42.5 to graph 1, first 42.5 nohead dt 2 lc rgb "#888888" lw 0.8
  set arrow 2 from graph 0, first 94.7 to graph 1, first 94.7 nohead dt 2 lc rgb "#888888" lw 0.8
  set yrange [30:105]
  set ytics 10 out nomirror
  set ylabel "best test accuracy (%), 300 K"
  set grid ytics lc rgb "#dddddd" lw 0.5

  # (a)
  set logscale x
  set xrange [0.8:15]
  set xtics ("1" 1, "2" 2, "3" 3, "5" 5, "10" 10) out nomirror
  set xlabel "largest current density J_0 + {/Symbol d}J (10^{12} A m^{-2})"
  set key bottom right opaque samplen 2 spacing 1.0 title "wires"
  set label 1 "(a)" at graph 0.03, graph 0.93
  set label 2 "limit without memory" at graph 0.45, first 96.8 font lfont tc rgb "#888888"
  set label 3 "constant output" at graph 0.03, first 39.5 font lfont tc rgb "#888888"
  plot for [i=1:words(Nlist)] oneN(word(Nlist, i)) using ($3/1e12):(100*$7) \
         with linespoints lc rgb colour(i) pt (4 + 2*(i%4)) ps ps0 title word(Nlist, i)

  # (b)
  unset logscale x
  unset label 2
  unset label 3
  set logscale x 2
  set xrange [0.7:90]
  set xtics ("1" 1, "2" 2, "4" 4, "8" 8, "16" 16, "32" 32, "64" 64) out nomirror
  set xlabel "number of wires N (4 nodes each)"
  unset ylabel
  set label 1 "(b)" at graph 0.03, graph 0.93
  unset key
  set label 4 sprintf("J_0 + {/Symbol d}J ≤ %g × 10^{12} A m^{-2}", Jcap/1e12) at graph 0.97, graph 0.08 right font lfont
  set style textbox opaque noborder margins 0.5,0.5
  plot atcap using 2:(100*$7):(100*$8) with yerrorlines lc rgb "#1b64be" pt 7 ps ps0 notitle, \
       atcap using 2:(100*$7):(sprintf("%.0f", 100*$7)) with labels boxed offset 0,1.0 font lfont tc rgb "#1b64be" notitle
  unset multiplot
  unset output
  unset label 4
}
print "written ".out.".pdf and ".out.".png"
