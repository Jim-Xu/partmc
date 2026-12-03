#!/bin/bash

# exit on error
set -e
# turn on command echoing
set -v
# make sure that the current directory is the one where this script is
cd ${0%/*}
# make the output directory if it doesn't exist
mkdir -p out

../../partmc run_part_ho2.spec
../../extract_gas out/monoterpene_nitrate_ho2_0001

# the peroxy radical TRPNP with the HO2 from the photolysis of H2O2 (0.23 ppb
# of HO2). From 120 s on (rows 3 to 6) all TRPNP (column 94) has reacted
../../numeric_diff --by col --min-col 94 --max-col 94 --min-row 3 --abs-tol 1e-8 ref_monoterpene_nitrate_ho2_gas.txt out/monoterpene_nitrate_ho2_0001_gas.txt
# the second-generation nitrate VHONIT (column 56): 0.9 of the initial TRPNP;
# its reaction with OH takes less than 0.1% of it in this time
../../numeric_diff --by col --min-col 56 --max-col 56 --min-row 3 --rel-tol 2e-3 ref_monoterpene_nitrate_ho2_gas.txt out/monoterpene_nitrate_ho2_0001_gas.txt
