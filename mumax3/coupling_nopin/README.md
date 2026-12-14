# Coupling of two domain walls without notches: 1D model vs MuMax3 (0 K)

Without notches nothing holds the walls, so the coupling alone moves them. Two head-to-head walls in parallel
wires repel each other along the wires (both carry the same magnetic charge), so walls released at
x = -52.5 nm (wire 1) and +52.5 nm (wire 2) move apart. How fast and how far they go, as a function of the
separation g, tests the coupling of the 1D model (field of the charge of the neighbouring wall plus the dipolar
term of its transverse moment) directly, without the pinning potential.

The velocity of a wall is its mobility times the field it feels. The single-wire runs measure the mobility in
both models, so that a difference in the two-wire runs can be traced either to the coupling field or to the
mobility.

| input | what it gives |
|---|---|
| `two_free_gNNN.mx3` | two wires 10.24 um long, separation g = 10-500 nm, walls released at -52.5 / +52.5 nm (the centre columns of the walls are frozen while they relax), 10 ns, no field, no current |
| `mobility_BNN.mx3` | one wire 5.12 um long with the end charges removed, constant field B = 0.5, 1, 2, 3 mT, 2 ns |

Material and cross-section as in the 1D model (`cluster/rc/physics.sh`): Ms = 470 kA/m, A = 11 pJ/m,
alpha = 0.02, 60 x 10 nm; cells 2.5 x 2.5 x 5 nm. The wires are long so that the charges at their ends, which the
1D model does not have, act on the walls with about 1 A/m or less, against a coupling field of 30-2000 A/m.

## Running

MuMax3, on the computer with the GPU, either in WSL:

    bash run_all.sh
    tar czf coupling_nopin.tar.gz *.out/table.txt

or in Windows (double-click `run_all.bat`, or run it in a command window in this folder); it copies every
table to `tables\<name>.txt`, so that only the folder `tables` needs to be zipped and sent.

1D model (where DWPC is built, e.g. RaaS after `git pull` and `make`; a few seconds):

    bash run_1d.sh

Then, with the tables unpacked in this folder:

    bash collect.sh                  # -> mumax/*.dat and summary.txt
    gnuplot plot_coupling_nopin.gp   # -> fig_coupling_nopin.pdf / .png

Pictures of the magnetization (`.png`, colour = direction of m in the plane) are in the `.out` folders: the central
2 um of the two wires every 0.2 ns (51 per run), the whole wire every 0.1 ns in the mobility runs.

`summary.txt` gives, for both models, the mean outward displacement of the two walls after 1, 2, 5 and 10 ns
for every g, and the velocity of the free wall at every field. `make_inputs.sh` writes the `.mx3` files.
