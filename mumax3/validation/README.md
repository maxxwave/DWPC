# MuMax3 validation of the 1D model (static, 0 K)

Run on a computer with an NVIDIA GPU (MuMax3 3.11 or later): copy this folder, then in it

    run_all.bat          (Windows; or run the mumax3 lines of the file one by one)

and zip the folders `*.out`.

All inputs use the parameters of the 1D model of the article (Ms = 470 kA/m, A = 11 pJ/m, alpha = 0.02,
beta = 0.04, 500 x 60 x 10 nm, notch pairs 20 x 20 nm at +-75 nm). The results go into Fig. 2 of the article:
MuMax3 points on the pinning profile (a) and on the outward shift vs separation (b).

| input | what it gives |
|---|---|
| `pinning_profile_Ms470.mx3` | the JMMM 2026 field sweep with Ms = 470 kA/m: DW position vs field, i.e. the pinning profile, to compare with A2, A4 and x* = 52.81 nm of the 1D model; m of the relaxed wall (transverse moment m_y) |
| `single_wire_ref.mx3` | one wire, DW relaxed in the right well: reference position for the two-wire runs |
| `two_wires_anti_gNNN.mx3` | two wires at separation g = 5-500 nm, DWs in opposite wells (+x*, -x*): outward shift vs g, Fig. 2(b) of the article |
| `two_wires_aligned_gNNN.mx3` | the same with both DWs in the same well: no DW-DW force along x, so any shift is due to the charges at the ends of the neighbouring wire (not in the 1D model) |

`make_inputs.sh` writes the two-wire inputs and `run_all.bat`.
