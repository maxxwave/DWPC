@echo off
REM Runs all validation inputs one after the other. mumax3 must be in the PATH (or write its full path below).
mumax3 pinning_profile_Ms470.mx3
mumax3 single_wire_ref.mx3
mumax3 two_wires_anti_g005.mx3
mumax3 two_wires_aligned_g005.mx3
mumax3 two_wires_anti_g010.mx3
mumax3 two_wires_aligned_g010.mx3
mumax3 two_wires_anti_g020.mx3
mumax3 two_wires_aligned_g020.mx3
mumax3 two_wires_anti_g050.mx3
mumax3 two_wires_aligned_g050.mx3
mumax3 two_wires_anti_g100.mx3
mumax3 two_wires_aligned_g100.mx3
mumax3 two_wires_anti_g200.mx3
mumax3 two_wires_aligned_g200.mx3
mumax3 two_wires_anti_g500.mx3
mumax3 two_wires_aligned_g500.mx3
echo All done. Zip the folders *.out and send them.
