#!/bin/bash

# exit on error
set -e
# turn on command echoing
set -v
# make sure that the current directory is the one where this script is
cd ${0%/*}
# make the output directory if it doesn't exist
mkdir -p out

../../partmc run_part.spec
../../extract_gas out/limonene_ozonolysis_0001

# limonene LIM (column 161) with O3 in excess in the dark, against the
# analytic solution: 77% of it reacts
../../numeric_diff --by col --min-col 161 --max-col 161 --rel-tol 1e-3 ref_limonene_ozonolysis_gas.txt out/limonene_ozonolysis_0001_gas.txt
# the semivolatile products SVMT4 and SVMT5 (columns 59 and 60): 0.26 and
# 0.19 of the limonene that has reacted (the reaction of CRACMM3 forms none)
../../numeric_diff --by col --min-col 59 --max-col 60 --rel-tol 1e-3 ref_limonene_ozonolysis_gas.txt out/limonene_ozonolysis_0001_gas.txt
