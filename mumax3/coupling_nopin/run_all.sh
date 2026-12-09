#!/bin/bash
# Runs every MuMax3 input of this folder that has not finished yet (in WSL: bash run_all.sh).
# The mobility runs are short (one small wire, 2 ns); the two-wire runs take longer, the most for g = 500 nm.
cd $(dirname $0)
for f in mobility_B*.mx3 two_free_g*.mx3; do
  if [ -e ${f%.mx3}.out/done ]; then continue; fi
  echo "$(date +%H:%M) $f"
  mumax3 $f && touch ${f%.mx3}.out/done
done
echo "Send:  tar czf coupling_nopin.tar.gz *.out/table.txt"
