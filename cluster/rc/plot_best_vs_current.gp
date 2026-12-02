# Best test accuracy vs the largest current density allowed (peak amplitude J0 + dJ <= Jmax).
# Input: map_best_vs_current.txt, written by
#   bash best_vs_current.sh map_mean.txt > map_best_vs_current.txt
# Usage: gnuplot plot_best_vs_current.gp  ->  best_vs_current.pdf and best_vs_current.png
# columns: 1 T  2 Nwires  3 Jmax  4 J0  5 dJ  6 cv_mean  7 test_mean  8 test_std
# The values (%) are written next to the 300 K points.
# Reference lines for the sine/square test set (computed from sine_square_init):
#   42.5 %: constant output (the test half has 42.5 % / 57.5 % of the two classes)
#   94.7 %: best possible accuracy from the current input alone, i.e. without memory

if (!exists("scan")) scan = "map"   # another scan: gnuplot -e "scan='map_all'" plot_best_vs_current.gp
data = scan."_best_vs_current.txt"
out  = scan."_best_vs_current"
if (!exists("nv4")) nv4 = 8   # nodes per wire of the 4-wire curves (first map: 10)
c1 = "#257de0"      # 1 wire
c4 = "#f47230"      # 4 wires

if (system("test -s ".data." && echo yes") ne "yes") {
  print data." not found: first run   bash best_vs_current.sh ".scan."_mean.txt > ".data
  exit
}

sel(T, NW) = sprintf("< awk '$1 == %g && $2 == %g' %s", T, NW, data)

do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size 3.37in,2.8in font "Helvetica,8" lw 1; lfont = ",6.5"; ps0 = 0.6 }
  if (fmt eq "png") { set terminal pngcairo size 1011,840 font "Helvetica,24" lw 3; lfont = ",19"; ps0 = 1.8 }
  set output out.".".fmt
  set logscale x
  set xrange [0.4:70]
  set yrange [30:105]      # room below the chance line for the key
  set xtics ("0.5" 0.5, "1" 1, "2" 2, "5" 5, "10" 10, "20" 20, "50" 50) out nomirror
  set ytics 10 out nomirror
  set mytics 2
  set grid ytics lc rgb "#dddddd" lw 0.5
  set xlabel "largest current density J_0 + {/Symbol d}J (10^{12} A m^{-2})"
  set ylabel "best test accuracy (%)"
  set key bottom right spacing 1.1 samplen 2.5 opaque
  set arrow 1 from 0.4,42.5 to 70,42.5 nohead dt 2 lc rgb "#888888" lw 0.8
  set label 1 "constant output (42.5 %)" at 0.45,39.5 font lfont tc rgb "#888888"
  set arrow 2 from 0.4,94.7 to 70,94.7 nohead dt 2 lc rgb "#888888" lw 0.8
  set label 2 "limit without memory (94.7 %)" at 4,96.6 font lfont tc rgb "#888888"
  set style textbox opaque noborder margins 0.5,0.5

  plot sel(300, 1) using ($3/1e12):(100*$7):(100*$8) with yerrorlines lc rgb c1 pt 7 ps ps0 title "1 wire × 40 nodes, 300 K", \
       sel(300, 4) using ($3/1e12):(100*$7):(100*$8) with yerrorlines lc rgb c4 pt 5 ps ps0 title sprintf("4 wires × %d nodes, 300 K", nv4), \
       sel(0, 1)   using ($3/1e12):(100*$7) with linespoints dt 2 lc rgb c1 pt 6 ps ps0 title "1 wire × 40 nodes, 0 K", \
       sel(0, 4)   using ($3/1e12):(100*$7) with linespoints dt 2 lc rgb c4 pt 4 ps ps0 title sprintf("4 wires × %d nodes, 0 K", nv4), \
       sel(300, 1) using ($3/1e12):(100*$7):(sprintf("%.0f", 100*$7)) with labels boxed offset 0,0.9 font lfont tc rgb c1 notitle, \
       sel(300, 4) using ($3/1e12):(100*$7):(sprintf("%.0f", 100*$7)) with labels boxed offset 0,-0.9 font lfont tc rgb c4 notitle
  unset output
}
print "written ".out.".pdf and ".out.".png"
