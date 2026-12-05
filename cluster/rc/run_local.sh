#!/bin/bash
# Runs a whole table on one machine (e.g. the 64-core server), NJOBS runs at a time
# (default: one per core). Usage: bash run_local.sh separation.txt   or   NJOBS=40 bash run_local.sh separation.txt
TABLE=$1
if [ ! -s "$TABLE" ]; then echo "table $TABLE not found (run the scan_*.sh script first)"; exit 1; fi
NJOBS=${NJOBS:-$(nproc)}
HERE=$(cd $(dirname $0) && pwd)
N=$(wc -l < $TABLE)
echo "running $N runs of $TABLE, $NJOBS at a time"
seq 1 $N | xargs -P $NJOBS -I{} bash $HERE/run_one.sh {} $TABLE
