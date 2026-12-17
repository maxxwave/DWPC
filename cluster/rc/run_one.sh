#!/bin/bash
# Runs line number $1 of the table $2 (e.g. bash run_one.sh 17 separation.txt).
# Results go to ~/dwpc_rc/<table name>/<run name>/
# Columns of a table line: NAME TASK NW NV TEMP SEP COUPLING J0 DJ SEED [MASK] [THETA] [PINNING] [INPUTW]
# (the last four are optional: binary, THETA of physics.sh, on, 0)
# INPUTW: number of wires that receive the input (0 = all; 1 = only the first wire, the others only through the coupling)
LINE=$1
TABLE=$2
HERE=$(cd $(dirname $0) && pwd)
DWPC_DIR=$(cd $HERE/../.. && pwd)
source $HERE/physics.sh

read NAME TASK NW NV TEMP SEP COUPLING J0 DJ SEED MASK THETA_RUN PINNING INPUTW <<< "$(sed -n "${LINE}p" $TABLE)"
[ -z "$MASK" ] && MASK=binary
[ -z "$THETA_RUN" ] && THETA_RUN=$THETA
[ -z "$PINNING" ] && PINNING=on
[ -z "$INPUTW" ] && INPUTW=0

# One input sample (NV nodes of THETA_RUN) must last a whole number of periods of the drive,
# so that every sample starts at the same phase of the current. With 2.5 periods per sample
# (4 wires x 10 nodes) consecutive samples are driven with opposite phases and the accuracy
# at large currents drops to chance (test of 2 Dec 2026).
PERIODS=$(awk -v n=$NV -v t=$THETA_RUN -v f=$FREQ 'BEGIN {printf "%.3f", n * t * f}')
if [ "$TASK" != "lyapunov" ] && [ "$(awk -v p=$PERIODS 'BEGIN {print (p == int(p)) ? "ok" : "no"}')" = "no" ]; then
  echo "WARNING: $NAME: one sample lasts $PERIODS periods of the drive (not a whole number)" >&2
fi
RUN=$HOME/dwpc_rc/$(basename $TABLE .txt)/$NAME
if [ -s $RUN/lyapunov.data ]; then exit 0; fi           # already done (TASK=lyapunov)
if [ -s $RUN/rc_multi_result.data ]; then                 # already done
  if [ "$TASK" != "random" ] || [ -s $RUN/metrics.data ]; then exit 0; fi
fi
mkdir -p $RUN
cd $RUN

# TASK=spoken: multi-wire spoken digits (program spoken_multi)
#   MASK=none:   sequential input, Nv = 1024/NW values per wire, no mask
#   MASK=binary: masked input time step by time step (input=mask), NV nodes per wire per time step
PROGRAM=RC_multi
# TASK=lyapunov: largest Lyapunov exponent at a constant drive amplitude J0 (program Lyapunov_multi,
#   T = 0, no input; DJ, NV and SEED are not used); see scan_lyapunov.sh
if [ "$TASK" = "lyapunov" ]; then PROGRAM=Lyapunov_multi; fi
if [ "$TASK" = "spoken" ]; then
  PROGRAM=spoken_multi
  SAVE_STATES=${SAVE_STATES:-0}       # SAVE_STATES=1 writes all reservoir states (Spoken_states.out, large)
  if [ "$MASK" = "binary" ]; then
    # masked input: MFCC, 13 coefficients x 16 time steps (spoken_digit_files/make_mfcc.py), position at the end of each node
    SPOKEN_INPUT=mask; SPOKEN_BANDS=13; SPOKEN_STEPS=16; SPOKEN_FEATURE=end_position
    SPOKEN_DATA=${SPOKEN_DATA:-$DWPC_DIR/spoken_digit_files/fsdd4_mfcc13x16.data}
  else
    # sequential input: 64 x 16 spectrogram, 1024/NW values per wire, rms displacement
    SPOKEN_INPUT=sequential; SPOKEN_BANDS=64; SPOKEN_STEPS=16; SPOKEN_FEATURE=rms_displacement; NV=$((1024 / NW))
    SPOKEN_DATA=${SPOKEN_DATA:-$DWPC_DIR/spoken_digit_files/fsdd_4speakers.data}   # made by scan_spoken.sh
  fi
  SPLIT_BLOCK=${SPLIT_BLOCK:-50}
fi

# DW starting positions: alternately in the right and left well, x0 = sqrt(-A2/(2 A4))
X0=$(awk -v a2=$A2 -v a4=$A4 'BEGIN {printf "%.4e", sqrt(-a2 / (2 * a4))}')
# PINNING=off: no pinning potential (A2 = A4 = 0), same starting positions (scan_nopin.sh)
if [ "$PINNING" = "off" ]; then A2=0; A4=0; fi
cat > input <<EOT
Ms=$MS
L=$L
Ly=$LY
Lz=$LZ
Aex=$AEX
alpha=$ALPHA
Nwires=$NW
rng_seed=$SEED
a0=0
a1=0
a2=$A2
a3=0
a4=$A4
a5=0
a6=0
a7=0
a8=0
H=0
f=$FREQ
use_DW_coupling=$COUPLING
rij=$SEP
DW_my=$MY
use_edge_roughness=0
H_edge_max=0
edge_scale=0.5e-9
edge_seed=0
Dt=$DT
totaltime=1e-9
out_time=1e-10
integrator=RK4
pin=1
Temperature=$TEMP
use_Ms_T=0
Tc=0
Ms_exponent=0
Ms_rescaling_exponent=1
Aex_exponent=0
pinning_exponent=0
use_T_pulse=0
T_pulse_peak=0
T_pulse_t0=0
T_pulse_sigma=0
use_TTM=0
TTM_gamma_e=0
TTM_C_l=0
TTM_G=0
TTM_fluence=0
TTM_t0=0
TTM_sigma=0
TTM_tau_cool=0
TTM_tau_m=0
TTM_spin_temperature=electron
TTM_dt_max=1e-14
P=$P_SPIN
beta=$BETA
j=1
program=$PROGRAM
EOT
for ((i=0; i<NW; i++)); do
  if [ $((i % 2)) -eq 0 ]; then echo "DW_x0_$i=$X0" >> input; else echo "DW_x0_$i=-$X0" >> input; fi
  echo "DW_phi0_$i=0" >> input
done

if [ "$TASK" = "random" ]; then
  NSEQ=200                                    # 200 sequences of 10 inputs (4050 inputs) ...
  if [ $((NW * NV)) -gt 200 ]; then NSEQ=$((NW * NV)); fi   # ... or one per node for more than 200 nodes
  python3 $DWPC_DIR/analysis/make_random_input.py $NSEQ $SEED > task_input
  if [ ! -s task_input ]; then
    echo "ERROR: $NAME: make_random_input.py gave no input (is numpy installed? python3 -c 'import numpy')" >&2
    cd $HOME; rm -rf $RUN; exit 1
  fi
elif [ "$TASK" != "spoken" ] && [ "$TASK" != "lyapunov" ]; then
  cp $DWPC_DIR/sine_square_init task_input
fi

TAU=$(awk -v n=$NV -v t=$THETA_RUN 'BEGIN{printf "%g", n*t}')
if [ "$TASK" = "lyapunov" ]; then
cat > rc_input <<EOT
J0=$J0
transient=${LYAP_TRANSIENT:-200}
periods=${LYAP_PERIODS:-1000}
d0=1e-8
strobe=200
EOT
elif [ "$TASK" = "spoken" ]; then
cat > rc_input <<EOT
file=$SPOKEN_DATA
input=$SPOKEN_INPUT
Nv=$NV
bands=$SPOKEN_BANDS
steps=$SPOKEN_STEPS
feature=$SPOKEN_FEATURE
standardize=1
save_states=$SAVE_STATES
theta=$THETA_RUN
H0=0
J0=$J0
dJ=$DJ
seed=$SEED
split_block=$SPLIT_BLOCK
input_wires=$INPUTW
readout_subsets=1
cv_folds=5
lambda_min=1e-4
lambda_max=1e3
lambda_steps=15
EOT
else
cat > rc_input <<EOT
file=task_input
input_mode=current
T=$TAU
Nv=$NV
H0=0
J0=$J0
dJ=$DJ
seed=$SEED
mask_type=$MASK
input_wires=$INPUTW
cv_folds=5
lambda_min=1e-4
lambda_max=1e3
lambda_steps=15
EOT
fi

$DWPC_DIR/DWPC > log 2> err
if [ "$TASK" = "random" ]; then
  NSEQ=200
  if [ $((NW * NV)) -gt 200 ]; then NSEQ=$((NW * NV)); fi
  python3 $DWPC_DIR/analysis/rc_metrics.py . $NSEQ 20 0.1 > metrics.data
  if [ ! -s metrics.data ]; then echo "ERROR: $NAME: rc_metrics.py failed" >&2; exit 1; fi
  rm -f Signal_multi_dw.out Valid_Signal_multi_dw.out
fi
rm -f task_input accuracy_valid.data
