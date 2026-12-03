#!/bin/bash
# Runs line number $1 of the table $2 (e.g. bash run_one.sh 17 separation.txt).
# Results go to ~/dwpc_rc/<table name>/<run name>/
# Columns of a table line: NAME TASK NW NV TEMP SEP COUPLING J0 DJ SEED [MASK] [THETA] [PINNING]
# (the last three are optional: binary, THETA of physics.sh, on)
LINE=$1
TABLE=$2
HERE=$(cd $(dirname $0) && pwd)
DWPC_DIR=$(cd $HERE/../.. && pwd)
source $HERE/physics.sh

read NAME TASK NW NV TEMP SEP COUPLING J0 DJ SEED MASK THETA_RUN PINNING <<< "$(sed -n "${LINE}p" $TABLE)"
[ -z "$MASK" ] && MASK=binary
[ -z "$THETA_RUN" ] && THETA_RUN=$THETA
[ -z "$PINNING" ] && PINNING=on

# One input sample (NV nodes of THETA_RUN) must last a whole number of periods of the drive,
# so that every sample starts at the same phase of the current. With 2.5 periods per sample
# (4 wires x 10 nodes) consecutive samples are driven with opposite phases and the accuracy
# at large currents drops to chance (test of 2 Dec 2026).
PERIODS=$(awk -v n=$NV -v t=$THETA_RUN -v f=$FREQ 'BEGIN {printf "%.3f", n * t * f}')
if [ "$(awk -v p=$PERIODS 'BEGIN {print (p == int(p)) ? "ok" : "no"}')" = "no" ]; then
  echo "WARNING: $NAME: one sample lasts $PERIODS periods of the drive (not a whole number)" >&2
fi
RUN=$HOME/dwpc_rc/$(basename $TABLE .txt)/$NAME
if [ -s $RUN/rc_multi_result.data ]; then                 # already done
  if [ "$TASK" != "random" ] || [ -s $RUN/metrics.data ]; then exit 0; fi
fi
mkdir -p $RUN
cd $RUN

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
program=RC_multi
EOT
for ((i=0; i<NW; i++)); do
  if [ $((i % 2)) -eq 0 ]; then echo "DW_x0_$i=$X0" >> input; else echo "DW_x0_$i=-$X0" >> input; fi
  echo "DW_phi0_$i=0" >> input
done

if [ "$TASK" = "random" ]; then
  python3 $DWPC_DIR/analysis/make_random_input.py 200 $SEED > task_input   # 200 sequences, 4050 inputs
  if [ ! -s task_input ]; then
    echo "ERROR: $NAME: make_random_input.py gave no input (is numpy installed? python3 -c 'import numpy')" >&2
    cd $HOME; rm -rf $RUN; exit 1
  fi
else
  cp $DWPC_DIR/sine_square_init task_input
fi

TAU=$(awk -v n=$NV -v t=$THETA_RUN 'BEGIN{printf "%g", n*t}')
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
cv_folds=5
lambda_min=1e-4
lambda_max=1e3
lambda_steps=15
EOT

$DWPC_DIR/DWPC > log 2> err
if [ "$TASK" = "random" ]; then
  python3 $DWPC_DIR/analysis/rc_metrics.py . 200 20 0.1 > metrics.data
  if [ ! -s metrics.data ]; then echo "ERROR: $NAME: rc_metrics.py failed" >&2; exit 1; fi
  rm -f Signal_multi_dw.out Valid_Signal_multi_dw.out
fi
rm -f task_input accuracy_valid.data
