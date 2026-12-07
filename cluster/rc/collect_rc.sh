#!/bin/bash
# Gathers the results of one table into a single file <table>_results.tsv
# (on the Slurm cluster, first copy the run folders from the nodes:
#  SRC=dwpc_rc bash cluster/collect.sh)
# Usage: bash collect_rc.sh separation        (reads ~/dwpc_rc/separation or ~/dwpc_rc_all/separation)
SCAN=$1
DIR=$HOME/dwpc_rc_all/$SCAN
[ -d $DIR ] || DIR=$HOME/dwpc_rc/$SCAN
OUT=${SCAN}_results.tsv
echo -e "name\tNwires\tNv\ttheta\tinput_mode\tH0\tdH\tJ0\tdJ\tT\tseparation\tcoupling\tmask\tseed\tNcorrect_test\tNtest\taccuracy_test\tcv_mse\tcv_accuracy\tMC\tKR\tGR\tDeff" > $OUT
for R in $DIR/*/; do
  N=$(basename $R)
  [ -s $R/rc_multi_result.data ] || continue
  M="nan\tnan\tnan\tnan"
  [ -s $R/metrics.data ] && M=$(awk '{printf "%s\t%s\t%s\t%s", $1, $2, $3, $4}' $R/metrics.data)
  echo -e "$N\t$(tail -1 $R/rc_multi_result.data)\t$M" >> $OUT
done
echo "$OUT: $(($(wc -l < $OUT) - 1)) runs"
