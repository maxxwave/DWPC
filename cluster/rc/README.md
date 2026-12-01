# Reservoir-computing scans (multi-wire, current input)

All runs use `program=RC_multi` with `input_mode=current`: every wire receives its own
AC spin-polarised current, j_i(t) = [J0 + dJ (0.001 + u) m_ik] sin(2 pi f t), with a binary
mask m_ik = +-1, and the ridge parameter is chosen by 5-fold cross-validation on the
training half. Physical parameters are in `physics.sh` (one place for all scans).

1. Make a table of runs (one line per run):

       cd ~/DWPC/cluster/rc
       bash make_table.sh map                      # (J0, dJ) maps, 1 and 4 wires, 0 and 300 K
       J0=5e11 dJ=1e12 bash make_table.sh nwires   # accuracy vs number of wires
       J0=5e11 dJ=1e12 bash make_table.sh gap      # accuracy vs gap and temperature
       J0=5e11 dJ=1e12 bash make_table.sh memory   # memory capacity and kernel rank

   Run `map` first and choose the working point (J0, dJ) for the other scans from it.

2. Run it, either on the 64-core server:

       NJOBS=60 bash run_local.sh map.txt

   or on the Slurm cluster (after `bash cluster/deploy.sh`):

       N=$(wc -l < map.txt); sbatch --array=1-$N cluster/rc/rc_scan.sbatch cluster/rc/map.txt

   Runs already finished are skipped, so a table can be restarted at any time.

3. Collect (Slurm: first `SRC=dwpc_rc bash cluster/collect.sh`):

       bash collect_rc.sh map        # -> map_results.tsv, one line per run

Each run folder `~/dwpc_rc/<table>/<run>/` keeps `input`, `rc_input`, `log`,
`rc_multi_result.data`, `cv_lambda_multi_dw.data` and, for the memory scan, `metrics.data`
(memory capacity, kernel rank, effective dimension) and `memory_curve.data`.
