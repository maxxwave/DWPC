#!/bin/bash
# Physical parameters shared by all RC scans (sourced by run_one.sh).
# Change them here once; every scan uses the same values.

# Geometry, material and pinning potential: double-notched Ni nanowire of
# R.-V. Ababei, J. Magn. Magn. Mater. 655, 174399 (2026): 500 x 60 x 10 nm, notch pairs of
# 20 x 20 x 10 nm, Ms = 470 kA/m, A = 1.1e-11 J/m, alpha = 0.02.
# A2, A4: fourth-order fit to the micromagnetic pinning profile for a notch separation
# d = 150 nm (Fig. 4 of that paper, values checked against the original fit); with these
# values x* = +-52.8 nm and the barrier is 1.06e-18 J (255 kT at 300 K).
#   d = 100 nm would be A2=-1.0667e-3, A4=4.0555e11 (x* = +-36.3 nm, 7.0e-19 J).
# check_physics.sh refuses to start the scans unless PINNING_SOURCE=JMMM2026.
PINNING_SOURCE=JMMM2026

MS=470e3          # saturation magnetisation (A/m)
L=500e-9          # wire length (m)
LY=60e-9          # wire width (m)
LZ=10e-9          # wire thickness (m)
AEX=1.1e-11       # exchange stiffness (J/m)
ALPHA=0.02        # Gilbert damping
A2=-7.5803e-4     # pinning E(x) = A2 x^2 + A4 x^4   (J/m^2, J/m^4), notch separation 150 nm
A4=1.3588e11
MY=1.88e-17       # transverse moment of the DW in the dipolar coupling (A m^2): 7.1e-18 of the
                  # 50 x 5 nm wire scaled by Ms*S*Delta to 60 x 10 nm (replace by a MuMax3 value if available)
FREQ=500e6        # frequency of the AC drive (Hz)
P_SPIN=0.7        # spin polarisation
BETA=0.04         # non-adiabatic STT parameter
DT=${DT:-5e-13}   # time step (s). Test of 2 Dec 2026, 4 wires x 4 nodes: at 0 K, 0.1-1 ps give identical
                  # results in the regular regime (they differ only where the dynamics is chaotic);
                  # at 300 K the mean accuracy over 5 seeds is the same for 0.1, 0.5 and 1 ps.
                  # Override for one run with:  DT=1e-13 bash run_one.sh ...
THETA=0.5e-9      # duration of one virtual node (s); the spatial scans (Nv = 1) use 2 ns, see make_table.sh
