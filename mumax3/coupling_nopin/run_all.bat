@echo off
REM Runs all MuMax3 inputs of this folder one after the other (Windows; mumax3 must be in the PATH).
REM The mobility runs are short; the two-wire runs take longer, the most for g = 500 nm.
REM Every table is also copied to tables\<name>.txt: when all runs are done, zip the folder "tables" and send it.
if not exist tables mkdir tables
for %%f in (mobility_B05 mobility_B10 mobility_B20 mobility_B30 two_free_g010 two_free_g020 two_free_g050 two_free_g100 two_free_g200 two_free_g500) do (
  echo %%f
  mumax3 %%f.mx3
  copy /Y %%f.out\table.txt tables\%%f.txt > nul
)
echo Done. Zip the folder "tables" and send it.
