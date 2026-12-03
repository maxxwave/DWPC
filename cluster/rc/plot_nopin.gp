# Supplementary figure: the reservoir without pinning (scan_nopin.sh) compared with the
# separation scan with pinning (sep_low), same working point, seeds and run names.
#  (a) DW positions of the 4 wires vs time, with pinning     (run sep_T<T>_g<g>_s<seed> of sep_low)
#  (b) the same run without pinning                          (the same run name in nopin)
#  (c) test accuracy vs nanowire separation, with and without pinning, at 0 K and 300 K
# Before:  bash collect_rc.sh nopin
#          bash mean_separation.sh nopin_results.tsv > nopin_mean.txt
#          (sep_low_mean.txt is the one of the separation scan)
# Usage:   gnuplot plot_nopin.gp                        ->  nopin_supp.pdf and .png
#          gnuplot -e "T=0; g=20; seed=2" plot_nopin.gp  (another run in (a) and (b))
#
# Signal_multi_dw.out (training, 640 samples) and Valid_Signal_multi_dw.out (test, 640 samples):
# one line per input sample: index, input, then the 32 node states, i.e. the DW positions in
# units of 100 nm in the order node 1 of wires 1-4, node 2 of wires 1-4, ... (one node = 0.5 ns).

if (!exists("T"))    T = 300
if (!exists("g"))    g = 50
if (!exists("seed")) seed = 1
pinned = "sep_low"
nopin  = "nopin"
out    = "nopin_supp"
nv = 8; nw = 4                       # nodes per wire, wires
theta = 0.5                          # node duration (ns)
xoff = 1000                          # x position of the uncoupled point ("off") in (c)
run = sprintf("sep_T%d_g%d_s%d", T, g, seed)
dir(scan) = sprintf("$HOME/dwpc_rc/%s/%s", scan, run)

do for [f in pinned."_mean.txt ".nopin."_mean.txt ".dir(pinned)."/Signal_multi_dw.out ".dir(nopin)."/Signal_multi_dw.out"] {
  if (system("test -s ".f." && echo yes") ne "yes") { print f." not found (see the comments at the top)"; exit }
}

# DW position of wire w (0-3) vs time (us), training then test; s = 100 for nm, 0.1 for um
trace(scan, w, s) = sprintf("< awk 'FNR == 1 && NR > 1 {off = n} {n = off + FNR; for (k = 0; k < %d; k++) print ((n-1)*%d + k + 1)*%g/1000, %g*$(3 + k*%d + %d)}' %s/Signal_multi_dw.out %s/Valid_Signal_multi_dw.out", nv, nv, theta, s, nw, w, dir(scan), dir(scan))
tsplit = 640*nv*theta/1000           # end of the training sequence (us)
x0 = 52.8                            # well minima with pinning (nm)
wcol(i) = word("#1b64be #cc7510 #c0306a #2aa198", i)

# rows of <scan>_mean.txt: 1 T  2 separation_nm  3 coupling  4 test_mean  5 test_std
sel(scan, t, c) = sprintf("< awk '$1 == %d && $3 == %d' %s_mean.txt", t, c, scan)
cpin = "#1b64be"; cnopin = "#cc7510"

set encoding utf8
do for [fmt in "pdf png"] {
  if (fmt eq "pdf") { set terminal pdfcairo size 3.37in,6.3in font "Helvetica,8" lw 1; lfont = ",6.5"; ps0 = 0.5 }
  if (fmt eq "png") { set terminal pngcairo size 1011,1890 font "Helvetica,24" lw 3; lfont = ",19"; ps0 = 1.5 }
  set output out.".".fmt
  set multiplot
  set lmargin at screen 0.15
  set rmargin at screen 0.97
  set xtics out nomirror autofreq
  set ytics out nomirror autofreq
  set grid ytics lc rgb "#dddddd" lw 0.5

  # (a) with pinning
  set tmargin at screen 0.935
  set bmargin at screen 0.725
  set xrange [0:2*tsplit]
  set format x ""
  unset xlabel
  set ylabel "DW position (nm)"
  set yrange [-75:75]
  set key at screen 0.56, screen 0.997 center top horizontal samplen 1.5 width 1 font lfont
  set arrow 1 from tsplit, graph 0 to tsplit, graph 1 nohead lc rgb "#555555" lw 0.8 front
  set arrow 2 from 0, x0 to 2*tsplit, x0 nohead dt 3 lc rgb "#555555" lw 0.8 front
  set arrow 3 from 0, -x0 to 2*tsplit, -x0 nohead dt 3 lc rgb "#555555" lw 0.8 front
  set label 1 "(a) with pinning" at graph 0, graph 1.05
  set label 2 sprintf("T = %d K, g = %d nm", T, g) at graph 1, graph 1.05 right font lfont
  plot for [w=0:nw-1] trace(pinned, w, 100) using 1:2 with lines lw 0.5 lc rgb wcol(w+1) title sprintf("wire %d", w+1)

  # (b) without pinning
  unset key
  unset arrow 2
  unset arrow 3
  unset label 2
  set tmargin at screen 0.665
  set bmargin at screen 0.455
  set format x "%g"
  set xlabel "time (μs)" offset 0,0.3
  set ylabel "DW position (μm)"
  set yrange [*:*]
  set label 1 "(b) without pinning"
  set label 2 "training" at first tsplit, graph 1.05 right offset -0.5,0 font lfont tc rgb "#555555"
  set label 3 "test" at first tsplit, graph 1.05 offset 0.5,0 font lfont tc rgb "#555555"
  set arrow 2 from 0, 0.25 to 2*tsplit, 0.25 nohead dt 2 lc rgb "#555555" lw 0.8 front
  set arrow 3 from 0, -0.25 to 2*tsplit, -0.25 nohead dt 2 lc rgb "#555555" lw 0.8 front
  set style textbox opaque noborder
  set label 4 "wire ends (±250 nm)" at graph 0.99, first 0.25 right offset 0,0.8 font lfont tc rgb "#555555" boxed front
  plot for [w=0:nw-1] trace(nopin, w, 0.1) using 1:2 with lines lw 0.5 lc rgb wcol(w+1) notitle

  # (c) accuracy vs separation
  unset arrow
  unset label
  set tmargin at screen 0.36
  set bmargin at screen 0.065
  set logscale x
  set xrange [7:1500]
  set xtics ("10" 10, "20" 20, "50" 50, "100" 100, "200" 200, "500" 500, "off" xoff)
  set yrange [50:117]
  set ytics 50,10,100
  set xlabel "nanowire separation g (nm)" offset 0,0
  set ylabel "test accuracy (%)"
  set key at graph 0.5, graph 0.985 center top horizontal maxcols 2 samplen 2 width 1 font lfont
  set arrow 1 from 7,94.7 to 1500,94.7 nohead dt 2 lc rgb "#888888" lw 0.8
  set arrow 2 from 7,57.5 to 1500,57.5 nohead dt 2 lc rgb "#888888" lw 0.8
  set arrow 3 from 750, graph 0 to 750, graph 0.8 nohead lc rgb "#bbbbbb" lw 0.5
  set label 1 "(c)" at graph 0, graph 1.03
  set label 2 "no memory (94.7 %)" at 9,92.5 font lfont tc rgb "#888888"
  set label 3 "majority class (57.5 %)" at 9,55.3 font lfont tc rgb "#888888"
  plot sel(pinned, 0, 1)   using 2:(100*$4):(100*$5) with yerrorlines dt 2 pt 6 ps ps0 lc rgb cpin   title "with pinning, 0 K", \
       sel(pinned, 300, 1) using 2:(100*$4):(100*$5) with yerrorlines dt 1 pt 7 ps ps0 lc rgb cpin   title "with pinning, 300 K", \
       sel(nopin, 0, 1)    using 2:(100*$4):(100*$5) with yerrorlines dt 2 pt 4 ps ps0 lc rgb cnopin title "without pinning, 0 K", \
       sel(nopin, 300, 1)  using 2:(100*$4):(100*$5) with yerrorlines dt 1 pt 5 ps ps0 lc rgb cnopin title "without pinning, 300 K", \
       sel(pinned, 0, 0)   using (xoff):(100*$4):(100*$5) with yerrorbars pt 6 ps ps0 lc rgb cpin   notitle, \
       sel(pinned, 300, 0) using (xoff):(100*$4):(100*$5) with yerrorbars pt 7 ps ps0 lc rgb cpin   notitle, \
       sel(nopin, 0, 0)    using (xoff):(100*$4):(100*$5) with yerrorbars pt 4 ps ps0 lc rgb cnopin notitle, \
       sel(nopin, 300, 0)  using (xoff):(100*$4):(100*$5) with yerrorbars pt 5 ps ps0 lc rgb cnopin notitle
  unset arrow
  unset label
  unset logscale x
  unset multiplot
  unset output
}
print "written ".out.".pdf and ".out.".png"
