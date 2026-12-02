# Reservoir-computing scans (multi-wire, current input)

All runs use `program=RC_multi` with `input_mode=current`: every wire receives its own
AC spin-polarised current, j_i(t) = [J0 + dJ (0.001 + u) m_ik] sin(2 pi f t), with a binary
mask m_ik = +-1 (or uniform in [-1,1], last column of the table, mask_type in rc_input),
and the ridge parameter is chosen by 5-fold cross-validation on the
training half. Physical parameters are in `physics.sh` (one place for all scans).

1. Make a table of runs (one line per run):

       cd ~/DWPC/cluster/rc
       bash make_table.sh map                      # (J0, dJ) maps, 1 and 4 wires, 0 and 300 K
       J0=5e11 dJ=1e12 bash make_table.sh nwires   # accuracy vs number of wires
       J0=5e11 dJ=1e12 bash make_table.sh separation   # accuracy vs nanowire separation and temperature
       J0=5e11 dJ=1e12 bash make_table.sh memory   # memory capacity, kernel and generalisation rank
       J0=5e11 dJ=1e12 bash make_table.sh spatial     # one wire = one neuron (Nv = 1), up to 1000 wires
       J0=5e11 dJ=1e12 bash make_table.sh spatialmem  # the same, memory capacity, kernel and generalisation rank

   Run `map` first and choose the working point (J0, dJ) for the other scans from it.

2. Run it, either on the 64-core server:

       bash run_local.sh map.txt                  # one run per core (NJOBS=40 for fewer)

   or on the Slurm cluster (after `bash cluster/deploy.sh`):

       N=$(wc -l < map.txt); sbatch --array=1-$N cluster/rc/rc_scan.sbatch cluster/rc/map.txt

   Runs already finished are skipped, so a table can be restarted at any time.

3. Collect (Slurm: first `SRC=dwpc_rc bash cluster/collect.sh`):

       bash collect_rc.sh map        # -> map_results.tsv, one line per run

Each run folder `~/dwpc_rc/<table>/<run>/` keeps `input`, `rc_input`, `log`,
`rc_multi_result.data`, `cv_lambda_multi_dw.data` and, for the memory scan, `metrics.data`
(memory capacity, kernel rank, generalisation rank, effective dimension) and `memory_curve.data`.
The random input (`analysis/make_random_input.py`) follows Vidamour et al., Nanotechnology 33, 485203
(2022): 50 washout inputs, 200 i.i.d. sequences of 10 inputs (kernel rank and memory capacity) and
200 sequences of 10 inputs sharing their last 3 (generalisation rank), 4050 inputs in total, so
these runs take about 3 times longer than a sine/square run.

## Cost of the spatial scans

The spatial scans use theta = 2 ns, one period of the 500 MHz drive, so that each input sees
a whole cycle and is sampled at the same phase. The cost of a run grows with the number of
wires: with Nv = 1, theta = 2 ns and Dt = 0.1 ps a run with 1000 wires takes about four hours
on one core, and one with 8 wires a few minutes.
Use NSEED=5 for a first pass (NSEED=5 J0=... dJ=... bash make_table.sh spatial).

## Choosing a working point without using the test set

Each line of `<table>_results.tsv` holds the test accuracy and the cross-validation scores
(`cv_mse`, `cv_accuracy`) of the selected ridge parameter, which use the training half only.
Choose working points (J0, dJ, nanowire separation, ...) by `cv_accuracy`, averaged over seeds, and report the
test accuracy at the chosen point; taking the maximum of the test accuracy over a map would
again select on the test set and overestimate the accuracy.

## Step 2: the (J0, dJ) maps

1. `physics.sh` holds the geometry, material and double-notch pinning of Ababei,
   J. Magn. Magn. Mater. 655, 174399 (2026) (notch separation 150 nm). `check_physics.sh` stops
   the step-2 script if `PINNING_SOURCE` is not `JMMM2026`. The DW starting positions are
   computed from `A2` and `A4`.
2. On the 64-core server: `bash ~/DWPC/cluster/rc/step2_sim.sh`
   (map at 0 K and 300 K, 1 and 4 wires, J0 = 0-1e13 A/m^2, dJ = 5e11-2e13 A/m^2, 5 seeds: 2400 runs,
   about 2-3 min each, so about 2 h with one run per core on 64 cores).
3. When the runs are done: `bash collect_rc.sh map`, then `bash choose_point.sh map_results.tsv`.
   It writes `map_mean.txt` (mean and std over seeds) and `map_best.txt` (the (J0, dJ) with the
   highest mean `cv_accuracy` for each T and Nwires).
4. `gnuplot plot_map.gp` draws the four accuracy maps (T = 0 and 300 K, 1 and 4 wires) into
   `map_accuracy.pdf` and `map_accuracy.png`; the circle marks the working point. The quantity shown
   (test or CV accuracy, or their std) is set by `col` at the top of the script. Cells at or above
   `lab` (85 %) show their value; the red frame marks the working point. It also works on a scan
   that is still running: cells without results stay white.
5. Best accuracy vs the largest current density allowed (J0 + dJ <= Jmax), working point chosen by
   the CV accuracy under that limit:
       bash best_vs_current.sh map_mean.txt > map_best_vs_current.txt
       gnuplot plot_best_vs_current.gp          # best_vs_current.pdf and .png

## Scan: number of wires N vs current (300 K)

4 nodes per wire (one input sample = 2 ns = one period of the drive), N = 1-64 wires,
J0 = 0-3e12, dJ = 1e12-1e13 A/m^2, 5 seeds: 1260 runs, about 2 h on the 64-core server
with the default time step of 0.5 ps.

    bash scan_N_current.sh                     # writes N_current.txt
    nohup bash run_local.sh N_current.txt > N_current.log 2>&1 &
    # when all runs are done (pgrep -c -x DWPC gives 0):
    bash collect_rc.sh N_current
    bash choose_point.sh N_current_results.tsv
    bash best_vs_current.sh N_current_mean.txt > N_current_best_vs_current.txt
    gnuplot plot_N_current.gp                  # N_current.pdf and .png

## Scan: extension of the map to large currents (map_high)

Completes the first map to a 13 x 13 grid (J0 up to 3e13, dJ up to 3e13 A/m^2), to see where the
chaotic stripe ends: 980 runs, about 45 min on the 64-core server with the 0.5 ps time step.

    bash scan_map_high.sh                      # writes map_high.txt
    nohup bash run_local.sh map_high.txt > map_high.log 2>&1 &
    # when all runs are done, join both maps into map_all:
    bash collect_rc.sh map_high
    head -1 map_high_results.tsv > map_all_results.tsv
    tail -n +2 map_results.tsv >> map_all_results.tsv
    tail -n +2 map_high_results.tsv >> map_all_results.tsv
    bash choose_point.sh map_all_results.tsv
    gnuplot -e "scan='map_all'" plot_map.gp                    # map_all_accuracy.pdf and .png
    bash best_vs_current.sh map_all_mean.txt > map_all_best_vs_current.txt
    gnuplot -e "scan='map_all'" plot_best_vs_current.gp        # map_all_best_vs_current.pdf and .png

The first map was run with a 0.1 ps time step and the extension with 0.5 ps; the time-step test
(physics.sh) shows that both give the same accuracies.
