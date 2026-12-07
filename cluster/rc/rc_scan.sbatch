#!/bin/bash
# Runs a table on the Slurm cluster, one array task per run:
#   N=$(wc -l < separation.txt); sbatch --array=1-$N cluster/rc/rc_scan.sbatch cluster/rc/separation.txt
# (add %200 to the array to limit the number of simultaneous tasks, e.g. --array=1-$N%200)
#SBATCH --job-name=dwpc_rc
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=dwpc_rc_%A_%a.log
bash $HOME/DWPC/cluster/rc/run_one.sh $SLURM_ARRAY_TASK_ID $HOME/DWPC/$1
