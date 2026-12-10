#!/bin/bash
# Why is spokendj_mean.txt empty? Prints what the dJ scan (scan_spoken_dj.sh) left behind.
# Usage (in cluster/rc):  bash check_spokendj.sh
D=$HOME/dwpc_rc/spokendj
echo "DWPC processes running now: $(pgrep -c -x DWPC)"
echo "table spokendj.txt: $(cat spokendj.txt 2>/dev/null | wc -l) lines (should be 40)"
if [ ! -d $D ]; then
  echo "no folder $D: the scan was never started. Start it with:"
  echo "  bash scan_spoken_dj.sh; nohup bash run_local.sh spokendj.txt > spokendj.log 2>&1 &"
  exit
fi
echo "run folders in $D: $(ls $D | wc -l)"
echo "runs with a result (rc_multi_result.data): $(ls $D/*/rc_multi_result.data 2>/dev/null | wc -l)"
R=$(ls -d $D/*/ | head -1)
echo "--- first run folder: $R"
ls -la $R
echo "--- last lines of its err:"
tail -3 $R/err
echo "--- last lines of its log:"
tail -3 $R/log
echo "--- last lines of spokendj.log:"
tail -5 spokendj.log
