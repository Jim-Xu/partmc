#!/bin/bash

# exit on error
set -e
# turn on command echoing
set -v
# make sure that the current directory is the one where this script is
cd ${0%/*}
# make the output directory if it doesn't exist
mkdir -p out

../../partmc run_part_ozone.spec
../../extract_gas out/monoterpene_nitrate_ozone_0001

# the first-generation nitrate VTRPN (column 55) with O3 in excess in the dark,
# against the analytic solution: 70% of it reacts
../../numeric_diff --by col --min-col 55 --max-col 55 --rel-tol 1e-3 ref_monoterpene_nitrate_ozone_gas.txt out/monoterpene_nitrate_ozone_0001_gas.txt
# the peroxy radical TRPNP (column 94), which nothing reacts with here: 0.33
# of the VTRPN that has reacted
../../numeric_diff --by col --min-col 94 --max-col 94 --rel-tol 1e-3 ref_monoterpene_nitrate_ozone_gas.txt out/monoterpene_nitrate_ozone_0001_gas.txt
# pinonaldehyde PINAL (column 64): 0.27 of the VTRPN that has reacted
../../numeric_diff --by col --min-col 64 --max-col 64 --rel-tol 1e-3 ref_monoterpene_nitrate_ozone_gas.txt out/monoterpene_nitrate_ozone_0001_gas.txt
# the second-generation nitrate VHONIT (column 56): none without a reaction
# partner of TRPNP (the reaction of CRACMM3 would form 2e-4 ppb)
../../numeric_diff --by col --min-col 56 --max-col 56 --abs-tol 1e-9 ref_monoterpene_nitrate_ozone_gas.txt out/monoterpene_nitrate_ozone_0001_gas.txt
