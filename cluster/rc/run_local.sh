#!/bin/bash
# Runs a whole table on one machine (e.g. the 64-core server), NJOBS runs at a time.
# Usage: NJOBS=60 bash run_local.sh gap.txt
TABLE=$1
NJOBS=${NJOBS:-60}
HERE=$(cd $(dirname $0) && pwd)
N=$(wc -l < $TABLE)
echo "running $N runs of $TABLE, $NJOBS at a time"
seq 1 $N | xargs -P $NJOBS -I{} bash $HERE/run_one.sh {} $TABLE
