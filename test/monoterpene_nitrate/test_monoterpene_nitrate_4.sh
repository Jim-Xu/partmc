#!/bin/bash

# exit on error
set -e
# turn on command echoing
set -v
# make sure that the current directory is the one where this script is
cd ${0%/*}
# make the output directory if it doesn't exist
mkdir -p out

../../partmc run_part_hydrolysis.spec
../../extract_aero_time out/monoterpene_nitrate_hydrolysis_0001
../../extract_gas out/monoterpene_nitrate_hydrolysis_0001

# particles with the second-generation nitrate in the dark for 1 h; the
# tolerance covers the Monte Carlo sampling of 5000 particles
# AHONIT (column 31) hydrolyzes at 9.26e-5 s-1 (28% of it in this time)
../../numeric_diff --by col --min-col 31 --max-col 31 --rel-tol 0.05 ref_monoterpene_nitrate_hydrolysis_aero.txt out/monoterpene_nitrate_hydrolysis_0001_aero_time.txt
# to the highly oxygenated molecules AHOM (column 9)
../../numeric_diff --by col --min-col 9 --max-col 9 --rel-tol 0.05 ref_monoterpene_nitrate_hydrolysis_aero.txt out/monoterpene_nitrate_hydrolysis_0001_aero_time.txt
# and nitric acid (column 3), which stays in the gas phase
../../numeric_diff --by col --min-col 3 --max-col 3 --rel-tol 0.05 ref_monoterpene_nitrate_hydrolysis_gas.txt out/monoterpene_nitrate_hydrolysis_0001_gas.txt
