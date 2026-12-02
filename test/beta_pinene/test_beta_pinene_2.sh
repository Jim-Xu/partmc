#!/bin/bash

# exit on error
set -e
# turn on command echoing
set -v
# make sure that the current directory is the one where this script is
cd ${0%/*}
# make the output directory if it doesn't exist
mkdir -p out

../../partmc run_part_products.spec
../../extract_gas out/beta_pinene_products_0001

# the species of the organic aerosol that BPIN + O3 forms, in the first 30 s,
# against their molar yields times the analytic amount of BPIN that has reacted

# the semivolatile products SVMT3 to SVMT6 (columns 58 to 61) in the first
# 20 s (rows 1 to 3): the peroxy radical APIP1 forms them as well when it
# reacts with HO2, which adds up to 0.4% (SVMT4) in this time
../../numeric_diff --by col --min-col 58 --max-col 61 --max-row 3 --rel-tol 1e-2 ref_beta_pinene_products_gas.txt out/beta_pinene_products_0001_gas.txt
# the peroxy radical APIP1 (column 85), of which 0.4% has reacted after 30 s
../../numeric_diff --by col --min-col 85 --max-col 85 --rel-tol 1e-2 ref_beta_pinene_products_gas.txt out/beta_pinene_products_0001_gas.txt
# the peroxy radical APIP2 (column 86), which forms the highly oxygenated
# molecules; 1% of it has reacted after 20 s (rows 1 to 3)
../../numeric_diff --by col --min-col 86 --max-col 86 --max-row 3 --rel-tol 2e-2 ref_beta_pinene_products_gas.txt out/beta_pinene_products_0001_gas.txt
# pinonaldehyde PINAL (column 64): BPIN + O3 forms none; the reactions of
# APIP1 have formed 5e-7 ppb after 30 s (the reaction of alpha-pinene with
# O3 would form 4e-4 ppb)
../../numeric_diff --by col --min-col 64 --max-col 64 --abs-tol 5e-6 ref_beta_pinene_products_gas.txt out/beta_pinene_products_0001_gas.txt
