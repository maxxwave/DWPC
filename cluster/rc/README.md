# Reservoir-computing scans (multi-wire, current input)

Every run is one complete reservoir-computing experiment (`program=RC_multi`, `input_mode=current`):
each wire receives its own AC spin-polarised current, j_i(t) = [J0 + dJ (0.001 + u) m_ik] sin(2 pi f t),
with a mask m_ik (binary +-1 or uniform in [-1,1]); the DW positions at the end of each node are the
features, and a ridge readout is trained on the first half of the input, with the ridge parameter
chosen by 5-fold cross-validation on that half, and tested on the second half.

All physical parameters are in `physics.sh` (JMMM double-notch Ni wire, time step 0.5 ps).
One input sample (Nv nodes x 0.5 ns) must last a whole number of periods of the 500 MHz drive
(Nv a multiple of 4): otherwise consecutive samples are driven with opposite phases.
`run_one.sh` prints a warning if this is not the case.

## Files

| file | what it does |
|---|---|
| `physics.sh` | physical parameters, used by every run |
| `scan_*.sh` | write the table of one scan, one line per run |
| `run_one.sh` | runs one line of a table (input files, DWPC, metrics) |
| `run_local.sh` | runs a whole table on one machine, one run per core |
| `rc_scan.sbatch` | the same on the Slurm cluster (one array task per run) |
| `collect_rc.sh` | gathers the runs of a table into `<table>_results.tsv` |
| `mean_rc.sh` | means over seeds for any scan (`nwires`, `memory`, `spatial_sine`): accuracy, MC, KR, GR, Deff |
| `choose_point.sh` | means over seeds (`<table>_mean.txt`) and working points (`<table>_best.txt`) |
| `best_vs_current.sh` | best accuracy for each limit of the current density |
| `plot_map.gp`, `plot_best_vs_current.gp`, `plot_N_current.gp`, `plot_separation.gp`, `plot_nopin.gp` | figures (pdf and png) |
| `plot_fig3.gp` | Fig. 3 of the article: best accuracy vs current, accuracy vs separation, effect of the coupling for 4x8 and 12x4 wires |
| `plot_fig4.gp` | Fig. 4 of the article (2 x 3): accuracy vs number of wires for 480 nodes in total (N480), 12 (V12) and 4 (V4) nodes per wire; memory capacity vs separation; memory capacity and D_eff for 480 nodes in total (memw480) |
| `plot_fig4_small.gp` | the former Fig. 4: 48 and 40 nodes in total (N48, memw), kept for the supplementary |
| `plot_s3.gp` | Fig. S3 of the supplementary: 4 nodes per wire (V4, memv4), accuracy, memory capacity and D_eff vs number of wires |
| `prep_fig5.sh`, `plot_fig5.gp` | Fig. 5 of the article: spoken digits, one utterance through the reservoir, confusion matrices, accuracy vs number of wires |

## The three steps of every scan

    cd ~/Multi_DW_RESERVOIR/DWPC/cluster/rc
    bash scan_separation.sh 2e13 2e13                         # 1. table: separation.txt
    nohup bash run_local.sh separation.txt > separation.log 2>&1 &   # 2. runs: ~/dwpc_rc/separation/
    bash collect_rc.sh separation                             # 3. when pgrep -c -x DWPC gives 0

Finished runs are skipped, so a table can be restarted at any time. On the Slurm cluster, step 2 is
`N=$(wc -l < separation.txt); sbatch --array=1-$N cluster/rc/rc_scan.sbatch cluster/rc/separation.txt`
(after `bash cluster/deploy.sh`), and step 3 starts with `SRC=dwpc_rc bash cluster/collect.sh`.

## Scans

| script | runs | what |
|---|---|---|
| `scan_map_high.sh` | 980 | extends the first map (1 wire x 40 nodes) to J0, dJ up to 3e13 |
| `scan_map_4wires.sh` | 1690 | the same 13 x 13 map for 4 wires x 8 nodes |
| `scan_N_current.sh` | 1260 | 1-64 wires x 4 nodes vs current, 300 K |
| `scan_nwires.sh J0 DJ` | 560 | accuracy vs number of wires, coupled and uncoupled, 0-300 K |
| `scan_separation.sh J0 DJ` | 595 | accuracy vs nanowire separation and temperature, 4 wires x 8 nodes |
| `scan_memory.sh J0 DJ` | 380 | memory capacity, kernel and generalisation rank |
| `scan_spatial.sh J0 DJ TASK` | 320 | one node per wire (2 ns), 8-1000 wires, TASK = sine or random |
| `scan_nopin.sh J0 DJ` | 70 | separation scan without pinning (A2 = A4 = 0), 0 and 300 K |

The first map (`map`, done on 1-2 Dec 2026 with the old `make_table.sh`) had J0 = 0-1e13 and
dJ = 5e11-2e13 A/m^2, 1 wire x 40 nodes and 4 wires x 10 nodes, 0 and 300 K, 5 seeds, time step 0.1 ps.
Its 4-wire half (2.5 periods per sample) is replaced by `scan_map_4wires.sh`.

## The complete map (map_v2)

1 wire x 40 nodes from `map` and `map_high`, 4 wires x 8 nodes from `map_4wires`:

    bash collect_rc.sh map_4wires
    awk -F'\t' 'NR == 1 || $2 == 1' map_all_results.tsv > map_v2_results.tsv
    tail -n +2 map_4wires_results.tsv >> map_v2_results.tsv
    bash choose_point.sh map_v2_results.tsv
    gnuplot -e "scan='map_v2'" plot_map.gp                               # map_v2_accuracy.pdf/png
    bash best_vs_current.sh map_v2_mean.txt > map_v2_best_vs_current.txt
    gnuplot -e "scan='map_v2'" plot_best_vs_current.gp                   # map_v2_best_vs_current.pdf/png
    gnuplot plot_fig3.gp                     # Fig. 3 of the article (needs sep_low_mean.txt and sep12_mean.txt too): fig3.pdf/png

(`map_all_results.tsv` = `map` + `map_high`, see the commands of 2 Dec 2026:
`head -1 map_high_results.tsv > map_all_results.tsv`, then `tail -n +2` of both files.)
The maps show the test accuracy (col = 7 in plot_map.gp; 5 for the CV accuracy), with the value
written in cells at or above 85 % and a red frame at the working point.

## Number of wires vs current

    bash collect_rc.sh N_current
    bash choose_point.sh N_current_results.tsv
    bash best_vs_current.sh N_current_mean.txt > N_current_best_vs_current.txt
    gnuplot plot_N_current.gp                                            # N_current.pdf/png

## Choosing a working point without using the test set

Each line of `<table>_results.tsv` holds the test accuracy and the cross-validation scores
(`cv_mse`, `cv_accuracy`), which use the training half only. Working points are chosen by the mean
`cv_accuracy` over seeds (`choose_point.sh`), and the test accuracy is reported at that point.
Reference values of the sine/square test half: 42.5 % for a constant output, 94.7 % for the best
rule that uses the current input only (no memory).

## Memory runs

The random input (`analysis/make_random_input.py`) follows Vidamour et al., Nanotechnology 33, 485203
(2022): 50 washout inputs, 200 i.i.d. sequences of 10 inputs (kernel rank and memory capacity) and
200 sequences of 10 inputs sharing their last 3 (generalisation rank), 4050 inputs in total, so
these runs take about 3 times longer than a sine/square run. Each run folder then also has
`metrics.data` (MC, KR, GR, Deff) and `memory_curve.data`.

## Nanowire separation (two working points)

The results folder is named after the table, so each working point gets its own table name:

    bash scan_separation.sh 2e12 3e12 && mv separation.txt sep_low.txt     # moderate current
    bash scan_separation.sh 2e13 2e13 && mv separation.txt sep_high.txt    # beyond the chaotic stripe
    nohup bash -c "bash run_local.sh sep_low.txt; bash run_local.sh sep_high.txt" > sep.log 2>&1 &
    # when all runs are done:
    bash collect_rc.sh sep_low
    bash mean_separation.sh sep_low_results.tsv > sep_low_mean.txt
    gnuplot -e "scan='sep_low'" plot_separation.gp       # sep_low_separation.pdf and .png
    # the same with sep_high

The figure shows the test accuracy vs separation, one curve per temperature; the point "off" is
the same 4 wires without coupling.

## Without pinning (supplementary material)

The separation scan at the working point of sep_low, with A2 = A4 = 0 (column 13 of the table,
PINNING = off) and the same starting positions, seeds and run names as sep_low; 0 K and 300 K,
70 runs (a few minutes on 64 cores):

    bash scan_nopin.sh 2e12 3e12                          # nopin.txt
    nohup bash run_local.sh nopin.txt > nopin.log 2>&1 &
    # when all runs are done (sep_low_mean.txt must also be in this folder):
    bash collect_rc.sh nopin
    bash mean_separation.sh nopin_results.tsv > nopin_mean.txt
    gnuplot plot_nopin.gp                                 # nopin_supp.pdf and .png

(a) and (b): DW positions of the 4 wires vs time, training then test, for the run
sep_T300_g50_s1 with and without pinning (another run: gnuplot -e "T=0; g=20; seed=2" plot_nopin.gp);
(c): test accuracy vs separation with and without pinning, at 0 K and 300 K.

## Number of wires, memory and one node per wire (at the working point)

    bash scan_nwires.sh 2e12 3e12
    bash scan_memory.sh 2e12 3e12
    bash scan_spatial.sh 2e12 3e12 sine
    nohup bash -c "bash run_local.sh nwires.txt; bash run_local.sh memory.txt; bash run_local.sh spatial_sine.txt" > scans.log 2>&1 &
    # when a table is done, e.g. nwires:
    bash collect_rc.sh nwires
    bash mean_rc.sh nwires_results.tsv > nwires_mean.txt

Fig. 4 of the article (needs nwires_mean.txt and memory_mean.txt): `gnuplot plot_fig4.gp` -> fig4.pdf/png.
Fig. S3 of the supplementary (same two files): `gnuplot plot_s3.gp` -> figS3.pdf/png.

`<table>_mean.txt` has one line per series (start of the run name: N48, V12, mem, memw, sp), T, Nwires,
Nv, separation, coupling and mask, with the mean and standard deviation over seeds of the test accuracy
and, for the runs with random input, of MC, KR, GR and Deff.

## Ten masks instead of five, 4 nodes per wire, and 12 x 4 vs separation (night of 3-4 Dec 2026)

NSEEDS=10 adds seeds 6-10 to a scan; the runs already done are skipped, and the new ones go to the same
results folder, so collect_rc.sh and the mean scripts then average over 10 masks.

    NSEEDS=10 bash scan_separation.sh 2e12 3e12 && mv separation.txt sep_low.txt   # +595 runs
    NSEEDS=10 bash scan_nwires.sh 2e12 3e12          # +560 runs (seeds 6-10) + 560 runs of the new series V4
    NSEEDS=10 bash scan_memory.sh 2e12 3e12          # +380 runs (seeds 6-10) + 480 runs of the new series memv4
    bash scan_sep12x4.sh 2e12 3e12                    # 440 runs: 12 wires x 4 nodes vs separation, 10 masks
    nohup bash -c "bash run_local.sh sep_low.txt; bash run_local.sh nwires.txt; bash run_local.sh memory.txt; bash run_local.sh sep12.txt" > night.log 2>&1 &

## Up to 120 wires (scan_wires120.sh)

Task 1 with 12 nodes per wire (V12) and 4 nodes per wire (V4), and the random input with 4 nodes per
wire (memv4), for 24 to 120 wires, coupled (g = 50 nm) and uncoupled, 0-300 K, 10 masks (1360 runs).
For more than 200 nodes the random input has one sequence of 10 inputs per node instead of 200
sequences (run_one.sh), so that the kernel and generalisation ranks are not limited by the number of
sequences and the memory capacity is trained on enough samples.

    bash scan_wires120.sh 2e12 3e12                      # -> wires120.txt
    nohup bash run_local.sh wires120.txt > wires120.log 2>&1 &
    # afterwards, with the earlier scans:
    bash collect_rc.sh nwires; bash collect_rc.sh memory; bash collect_rc.sh wires120
    bash mean_rc.sh nwires_results.tsv wires120_results.tsv > nwires_mean.txt
    bash mean_rc.sh memory_results.tsv wires120_results.tsv > memory_mean.txt
    gnuplot plot_fig4.gp; gnuplot plot_s3.gp             # number-of-wires axes now go to 120

mean_rc.sh accepts several results files.

## Spoken digits (scan_spoken.sh)

Program spoken_multi, masked input (mask column binary): the MFCC of each utterance (13 coefficients x
16 time steps, spoken_digit_files/fsdd4_mfcc13x16.data, made by spoken_digit_files/make_mfcc.py from the
FSDD recordings, https://github.com/Jakobovski/free-spoken-digit-dataset) enter time step by time step;
at every step a random binary mask mixes the 13 coefficients into 64 node inputs (64/NW nodes per wire,
0.5 ns each), and the features are the DW positions at the end of every node (1024 per utterance). The
features are standardised on the training set before the ridge readout; 50:50 split per digit and speaker.
With mask none the older sequential input of the 64 x 16 spectrogram is used instead.

    bash scan_spoken.sh 2e12 3e12                        # 108 runs: 1-16 wires, coupled/uncoupled, 0-300 K, 3 masks
    bash scan_spoken2.sh 2e12 3e12                       # same table: + 16 nodes per wire with 1-32 wires (spkw, 0 and 300 K, 5 masks)
                                                         #   and the first scan with 10 masks, also at 25 and 50 K (542 new runs)
    bash scan_spoken3.sh 2e12 3e12                       # 64 wires x 16 nodes (spkw), 0 and 300 K, coupled and uncoupled, 5 masks (20 runs)
    bash scan_spoken_dj.sh                               # own table spokendj: 4 coupled wires x 16 nodes, dJ = 1.5-8e12, 0 and 300 K, 4 masks (40 runs)
    nohup bash run_local.sh spoken.txt > spoken.log 2>&1 &
    bash collect_rc.sh spoken; bash mean_rc.sh spoken_results.tsv > spoken_mean.txt

Every run also writes spoken_predictions.data: for each test utterance its line in the input file, the
digit and the predicted digit (for the confusion matrix). Lines 1-500 of the input file are Jackson,
501-1000 Nicolas, 1001-1500 Theo, 1501-2000 Yweweler.

For the figure of one utterance through the reservoir, the same configuration as two runs of the scan
(4 wires x 16 nodes, coupled at 50 nm, mask 1, 0 and 300 K; same seed, so the same results), with all
node inputs (Spoken_inputs.out) and DW positions (Spoken_states.out) saved, about 40 MB per run:

    echo "spk_states_T0_N4_c1_s1 spoken 4 16 0 50e-9 1 2e12 3e12 1 binary" > spoken_states.txt
    echo "spk_states_T300_N4_c1_s1 spoken 4 16 300 50e-9 1 2e12 3e12 1 binary" >> spoken_states.txt
    SAVE_STATES=1 nohup bash run_local.sh spoken_states.txt > spoken_states.log 2>&1 &

Fig. 5 of the article. First the input files of prep_fig5.sh, in this folder: the predictions of all 108
runs (run name in the first column) and, for the example, the first test utterance of Jackson for every
digit (lines 26, 76, ..., 476; line 1 of the example files = digit 0):

    for d in ~/dwpc_rc/spoken/spk*; do awk -v r=$(basename $d) 'NR > 1 { print r "\t" $0 }' $d/spoken_predictions.data; done > spoken_predictions_all.tsv
    awk 'NR <= 500 && NR % 50 == 26' ../../spoken_digit_files/fsdd4_mfcc13x16.data > example_mfcc.txt
    awk 'NR <= 500 && NR % 50 == 26' ~/dwpc_rc/spoken_states/spk_states_T0_N4_c1_s1/Spoken_inputs.out > example_inputs.txt
    awk 'NR <= 500 && NR % 50 == 26' ~/dwpc_rc/spoken_states/spk_states_T0_N4_c1_s1/Spoken_states.out > example_states_T0.txt
    awk 'NR <= 500 && NR % 50 == 26' ~/dwpc_rc/spoken_states/spk_states_T300_N4_c1_s1/Spoken_states.out > example_states_T300.txt

then (digit of the example as argument, default 6):

    bash prep_fig5.sh 6                                  # -> fig5_*.dat and fig5_info.gp
    gnuplot plot_fig5.gp                                 # -> fig5.pdf and fig5.png (needs spoken_mean.txt too)

Checked on the data of the scans (scan_spoken.sh + scan_spoken2.sh): 4 wires coupled, 10 masks, 95.5 % at 0 K
and 83.8 % at 300 K; the most frequent error is 6 -> 8 (12.4 % of the sixes at 0 K, 28.6 % at 300 K).
Panel (g) uses the series spkw (16 nodes per wire, 1-64 wires).

Local tests on 400 utterances (first 10 per digit and speaker, 200 for testing), 4 wires x 16 nodes,
0 K: 98.0 % (300 K: 85.0 %); the readout on the MFCC alone gives 94.5 %. With the 64 x 16 spectrogram
the reservoir stayed below the readout on the spectrogram alone (81.5 % against 85.5 %).

## Fixed budget of 480 nodes (scan_budget480.sh)

480 virtual nodes divided among 1 to 120 wires (480/N nodes per wire, a multiple of 4), task 1 (series
N480) and random input (series memw480), coupled and uncoupled, 0-300 K, 10 masks (1920 runs). This is
the analogue of Fig. 4(a) and (d) (48 and 40 nodes in total) at the size of the 120-wire reservoirs.

    bash scan_budget480.sh 2e12 3e12                     # -> budget480.txt
    nohup bash run_local.sh budget480.txt > budget480.log 2>&1 &
    bash collect_rc.sh budget480; bash mean_rc.sh budget480_results.tsv > budget480_mean.txt
    gnuplot plot_fig4.gp                                 # Fig. 4 (needs nwires_mean.txt and memory_mean.txt too)

## Chaotic regime of the driven DW (scan_lyapunov.sh)

Largest Lyapunov exponent of the DWs driven by a constant AC current j(t) = J0 sin(2 pi f t) (no input, T = 0),
J0 = 0.25-30e12 A/m^2 in steps of 0.25e12, one wire and 4 wires coupled at 50 nm (240 runs of a few seconds).
Program Lyapunov_multi (src/lyapunov_multi.cpp, Benettin method, the same noise-free RK4 as RC_multi), so DWPC
has to be rebuilt once after git pull:

    cd ~/Multi_DW_RESERVOIR/DWPC && make && cd cluster/rc
    bash scan_lyapunov.sh                                # -> lyapunov.txt (240 runs)
    nohup bash run_local.sh lyapunov.txt > lyapunov.log 2>&1 &
    bash collect_lyapunov.sh                             # -> lyapunov_all.txt, strobe_1.txt, strobe_4.txt
    gnuplot plot_lyapunov.gp                             # -> fig_lyapunov.pdf and fig_lyapunov.png

Test of 9 Dec 2026 (300 periods): lambda = -1/ns (DW in its well) up to J0 = 10.25e12, 4-8/ns above
J0 = 10.5e12 (DW driven out of the well), with a few periodic windows.

## Matt's tests (scan_matt.sh)

a) Readout only at the end of each utterance, or every 8 time steps: every spoken run now also writes
`spoken_readout_subsets.data`, the same reservoir states read out at steps 8 and 16 (every 8) and at step 16
only (end), next to the full readout of `spoken_result.data`. No extra simulation is needed.
b) Input only into the first wire (14th column of the table, INPUTW = 1, rc_input key `input_wires`): the other
wires keep the bare drive J0 and feel the input only through the coupling; the uncoupled runs are the control.

    cd ~/DWPC && git pull && make                        # needs the DWPC version of 17 Dec 2026
    cd cluster/rc
    bash scan_matt.sh 2e12 3e12                          # 160 runs: 80 spoken (4 and 16 wires), 80 sine/square
    nohup bash run_local.sh matt.txt > matt.log 2>&1 &
    bash collect_rc.sh matt; bash mean_rc.sh matt_results.tsv > matt_mean.txt
    bash collect_subsets.sh matt > matt_subsets.txt      # readout at all steps / every 8 / end, per series
