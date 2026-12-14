#!/bin/bash
# Writes the MuMax3 inputs of this folder (they are in the repository already; run again only after a change).
#   two_free_gNNN.mx3 : two wires without notches, separation g = NNN nm, walls released at -52.5 / +52.5 nm
#   mobility_BNN.mx3  : one wire without notches, constant field B (B05 = 0.5 mT, B10 = 1 mT, ...)
# Material and wire cross-section as in the 1D model (cluster/rc/physics.sh); cells 2.5 x 2.5 x 5 nm.

# separation (nm) and number of cells across (2 x 60 nm of wire + g, rounded up to a size good for the FFT)
for P in "10 56" "20 56" "50 72" "100 96" "200 128" "500 256"; do
  read G NY <<< "$P"
  F=two_free_g$(printf "%03d" $G).mx3
  cat > $F <<EOT
// Coupling of two domain walls without notches (MuMax3, 0 K, no field, no current): the walls move only
// because of their coupling. Ni as in the 1D model (cluster/rc/physics.sh): Ms = 470 kA/m, A = 11 pJ/m,
// alpha = 0.02; wires 60 x 10 nm and 10.24 um long, so that the charges at their ends act on the walls with
// about 1 A/m or less (the coupling field is 30-2000 A/m). Edge-to-edge separation g = $G nm.
// Head-to-head walls with the transverse core along +y, at x = -52.5 nm (wire 1, y < 0) and x = +52.5 nm
// (wire 2, y > 0), as in the 1D runs (run_1d.sh). The two cell columns at the centre of each wall (regions 3, 4)
// are frozen while the walls relax, so that the walls start at these positions, and then released.
// Output: table.txt, average m of each wire (regions 1, 2) and of the frozen columns (regions 3, 4), every 10 ps
// for 10 ns (collect.sh turns it into wall positions); m of the central 2 um at the start and at the end (.ovf),
// and a picture of m of the central 2 um every 0.2 ns (.png, colour = direction of m in the plane).
g := ${G}e-9
L := 10.24e-6
SetGridSize(4096, $NY, 2)
SetCellSize(2.5e-9, 2.5e-9, 5e-9)
yc := g/2 + 30e-9
w1 := Rect(L, 60e-9).Transl(0, -yc, 0)
w2 := Rect(L, 60e-9).Transl(0, yc, 0)
c1 := Rect(5e-9, 60e-9).Transl(-52.5e-9, -yc, 0)
c2 := Rect(5e-9, 60e-9).Transl(52.5e-9, yc, 0)
SetGeom(w1.Add(w2))
DefRegion(1, w1)
DefRegion(2, w2)
DefRegion(3, c1)
DefRegion(4, c2)
Msat = 470e3
Aex = 1.1e-11
alpha = 0.02
m.SetRegion(1, TwoDomain(1, 0, 0, 0, 1, 0, -1, 0, 0).Transl(-52.5e-9, 0, 0))
m.SetRegion(2, TwoDomain(1, 0, 0, 0, 1, 0, -1, 0, 0).Transl(52.5e-9, 0, 0))
m.SetRegion(3, Uniform(0, 1, 0))
m.SetRegion(4, Uniform(0, 1, 0))
frozenspins.SetRegion(3, 1)
frozenspins.SetRegion(4, 1)
relax()
frozenspins.SetRegion(3, 0)
frozenspins.SetRegion(4, 0)
TableAdd(m.Region(1))
TableAdd(m.Region(2))
TableAdd(m.Region(3))
TableAdd(m.Region(4))
save(CropX(m, 1648, 2448))
SnapshotFormat = "png"
AutoSnapshot(CropX(m, 1648, 2448), 0.2e-9)
tablesave()
TableAutosave(10e-12)
run(10e-9)
save(CropX(m, 1648, 2448))
EOT
done

for B in 05 10 20 30; do
  F=mobility_B$B.mx3
  BT=$(awk -v b=$B 'BEGIN {printf "%g", b / 10 * 1e-3}')
  cat > $F <<EOT
// Velocity of a free wall in one wire without notches (MuMax3, 0 K), field B = $BT T along x: the mobility
// that turns a coupling field into a velocity, to compare with the 1D model (run_1d.sh).
// Ni wire 60 x 10 nm as in the 1D model, 5.12 um long; the charges at the two ends are removed
// (RemoveLRSurfaceCharge), so that the wire behaves as an infinite one. Head-to-head wall at x = -1.5 um.
// Output: table.txt, average m every 10 ps for 2 ns (position of the wall x = <mx> L/2), and a picture of m
// of the whole wire every 0.1 ns (.png, colour = direction of m in the plane).
SetGridSize(2048, 24, 2)
SetCellSize(2.5e-9, 2.5e-9, 5e-9)
Msat = 470e3
Aex = 1.1e-11
alpha = 0.02
m = TwoDomain(1, 0, 0, 0, 1, 0, -1, 0, 0).Transl(-1.5e-6, 0, 0)
RemoveLRSurfaceCharge(0, 1, -1)
relax()
B_ext = vector($BT, 0, 0)
SnapshotFormat = "png"
AutoSnapshot(m, 0.1e-9)
tablesave()
TableAutosave(10e-12)
run(2e-9)
EOT
done
ls *.mx3
