#!/bin/bash
# Writes the MuMax3 inputs of the validation of the coupling model (two notched wires, static, 0 K) and run_all.bat.
# Usage: bash make_inputs.sh       (already done; the .mx3 files are in this folder)

XS=52.81e-9     # x* of the 1D model (minimum of A2 x^2 + A4 x^4, physics.sh)

wire_shape='Rect(500e-9, 60e-9).Sub(Rect(20e-9, 20e-9).Transl(-75e-9, 20e-9, 0)).Sub(Rect(20e-9, 20e-9).Transl(75e-9, 20e-9, 0)).Sub(Rect(20e-9, 20e-9).Transl(75e-9, -20e-9, 0)).Sub(Rect(20e-9, 20e-9).Transl(-75e-9, -20e-9, 0))'

header() {
cat <<EOT
// Validation of the coupling model of the article with MuMax3 (static, no current, 0 K).
// Ni wire as in the 1D model (DWPC, cluster/rc/physics.sh): 500 x 60 x 10 nm, notch pairs of 20 x 20 nm at
// x = +-75 nm (constriction 20 nm wide), Ms = 470 kA/m, A = 11 pJ/m, alpha = 0.02.
// Cells 2.5 x 1 x 5 nm (finer than 5 nm along x, so that shifts well below 1 nm are not pinned by the grid).
EOT
}

# single wire, DW relaxed in the right well: reference for the positions and the transverse moment m_y
{
header
cat <<EOT
// Single wire (reference). Output: table.txt (average m), m and B_demag after relaxation.
SetGridSize(200, 60, 2)
SetCellSize(2.5e-9, 1e-9, 5e-9)
w := $wire_shape
SetGeom(w)
DefRegion(1, w)
Msat = 470e3
Aex = 1.1e-11
alpha = 0.02
m.SetRegion(1, TwoDomain(1, 0, 0, 0, 1, 0, -1, 0, 0).Transl($XS, 0, 0))
TableAdd(m.Region(1))
MinimizerStop = 1e-7
relax()
minimize()
tablesave()
save(m)
save(B_demag)
EOT
} > single_wire_ref.mx3

echo "@echo off" > run_all.bat
echo "REM Runs all validation inputs one after the other. mumax3 must be in the PATH (or write its full path below)." >> run_all.bat
echo "mumax3 pinning_profile_Ms470.mx3" >> run_all.bat
echo "mumax3 single_wire_ref.mx3" >> run_all.bat

# two wires, edge-to-edge separation g, anti-aligned (+x*, -x*) and aligned (+x*, +x*)
for G in 5 10 20 50 100 200 500; do
  NY=$((120 + G))
  for CFG in anti aligned; do
    if [ $CFG = anti ]; then X2="-$XS"; else X2="$XS"; fi
    F=$(printf "two_wires_%s_g%03d.mx3" $CFG $G)
    {
    header
    cat <<EOT
// Two wires, edge-to-edge separation g = $G nm, configuration $CFG: DW of wire 1 at +x*, DW of wire 2 at $X2
// (x* = 52.81 nm), both head-to-head with the transverse core along +y. Wire 1 = region 1, wire 2 = region 2.
// Output: table.txt (average m of each wire), m and B_demag after relaxation.
g := ${G}e-9
SetGridSize(200, $NY, 2)
SetCellSize(2.5e-9, 1e-9, 5e-9)
yc := g/2 + 30e-9
w := $wire_shape
w1 := w.Transl(0, -yc, 0)
w2 := w.Transl(0, yc, 0)
SetGeom(w1.Add(w2))
DefRegion(1, w1)
DefRegion(2, w2)
Msat = 470e3
Aex = 1.1e-11
alpha = 0.02
m.SetRegion(1, TwoDomain(1, 0, 0, 0, 1, 0, -1, 0, 0).Transl($XS, 0, 0))
m.SetRegion(2, TwoDomain(1, 0, 0, 0, 1, 0, -1, 0, 0).Transl($X2, 0, 0))
TableAdd(m.Region(1))
TableAdd(m.Region(2))
MinimizerStop = 1e-7
relax()
minimize()
tablesave()
save(m)
save(B_demag)
EOT
    } > $F
    echo "mumax3 $F" >> run_all.bat
  done
done
echo "echo All done. Zip the folders *.out and send them." >> run_all.bat
