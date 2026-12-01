#!/bin/bash
# Physical parameters shared by all RC scans (sourced by run_one.sh).
# Change them here once; every scan uses the same values.

MS=477e3          # saturation magnetisation (A/m)
L=400e-9          # wire length (m)
LY=50e-9          # wire width (m)
LZ=5e-9           # wire thickness (m)
AEX=1.05e-11      # exchange stiffness (J/m)
ALPHA=0.02        # Gilbert damping
A2=-1.2866e-6     # pinning E(x) = A2 x^2 + A4 x^4   (J/m^2, J/m^4)
A4=1.632e8        # TODO: replace A2, A4 by the MuMax3 fit for the NOTCH geometry
FREQ=500e6        # frequency of the AC drive (Hz)
P_SPIN=0.7        # spin polarisation
BETA=0.04         # non-adiabatic STT parameter
DT=1e-13          # time step (s)
THETA=0.5e-9      # duration of one virtual node (s); the spatial scans (Nv = 1) use 2 ns, see make_table.sh
