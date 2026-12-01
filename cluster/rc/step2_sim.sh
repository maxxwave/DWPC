#!/bin/bash
# Step 2 on the 64-core server (sim): (J0, dJ) maps at 0 K and 300 K.
# Run from anywhere:  bash ~/DWPC/cluster/rc/step2_sim.sh
set -e
cd ~/DWPC
git fetch origin
git checkout multi-dw-rc
git pull
touch src/*.cpp   # force a rebuild with the new sources
make

cd cluster/rc
bash check_physics.sh
bash make_table.sh map

# time one run before starting the rest
echo "timing one run ..."
time bash run_one.sh 1 map.txt

# all runs, 60 at a time, in the background (finished runs are skipped)
nohup bash run_local.sh map.txt > map_run.log 2>&1 &
echo "started: follow with  ls ~/dwpc_rc/map | wc -l   (2400 runs in total)"
echo "when done:            bash ~/DWPC/cluster/rc/collect_rc.sh map"
