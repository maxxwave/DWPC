#!/bin/bash
# Gathers the results of scan_lyapunov.sh (in ~/dwpc_rc/lyapunov/) into three files for plot_lyapunov.gp:
#   lyapunov_all.txt   Nwires J0 lambda(1/ns) lambda_first_half lambda_second_half   (one line per run)
#   strobe_1.txt       J0 period x(nm)             (one wire: DW position at the start of each of the last 200 periods)
#   strobe_4.txt       J0 period x_1 ... x_4 (nm)  (4 coupled wires)
# Usage: bash collect_lyapunov.sh
D=$HOME/dwpc_rc/lyapunov
cat $D/ly*/lyapunov.data | grep -v "^#" | sort -k1,1n -k2,2g > lyapunov_all.txt
cat $D/ly1_*/strobe.data | grep -v "^#" > strobe_1.txt
cat $D/ly4_*/strobe.data | grep -v "^#" > strobe_4.txt
echo "lyapunov_all.txt: $(wc -l < lyapunov_all.txt) runs (expected 240)"
