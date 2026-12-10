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

## Second round (8 Dec 2026)

The first sweep (`pinning_profile_Ms470.mx3`) started with the DW at the centre (x = 0), so it gave only the outer side
of the right well: the wall depinned towards the end of the wire at 21.5-22 mT and the negative sweep then found a
saturated wire. The two inputs below start with the DW in the right notch and save the middle layer of m at every
step, so that the position of the wall is known at every field:

| input | what it gives |
|---|---|
| `pinning_inner_Ms470.mx3` | field towards the centre (0 to -30 mT): inner side of the well, barrier, field that pushes the DW into the other well |
| `pinning_outer_Ms470.mx3` | field towards the end of the wire (0 to +25 mT): outer side of the well, depinning field |

Run them in WSL with `mumax3 pinning_inner_Ms470.mx3` and `mumax3 pinning_outer_Ms470.mx3`, then send
`tar czf pinning_round2.tar.gz pinning_inner_Ms470.out pinning_outer_Ms470.out`.
