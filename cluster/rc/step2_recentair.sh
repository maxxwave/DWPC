#!/bin/bash
# Step 2 on the RECENT AIR Slurm cluster, on node 104 as uaic:
# room-temperature map with larger currents (map300), in parallel with the map on sim.
#   bash ~/DWPC/cluster/rc/step2_recentair.sh
set -e
cd ~/DWPC
git fetch origin
git checkout multi-dw-rc
git pull

cd cluster/rc
bash check_physics.sh
bash make_table.sh map300

# copy DWPC (with the table) to all nodes and build it there
touch src/*.cpp
cd ~/DWPC
bash cluster/deploy.sh

# one array task per run, at most 200 at a time
N=$(wc -l < cluster/rc/map300.txt)
sbatch --array=1-${N}%200 cluster/rc/rc_scan.sbatch cluster/rc/map300.txt
echo "submitted $N runs: follow with  squeue | wc -l"
echo "when squeue is empty:  SRC=dwpc_rc bash ~/DWPC/cluster/collect.sh"
echo "                       bash ~/DWPC/cluster/rc/collect_rc.sh map300"
