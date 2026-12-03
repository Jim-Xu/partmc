# Second-generation nitrate of the monoterpenes test case (MOSAIC)

This tests the ninth departure from the organic aerosol of CRACMM3 (CMAQ 6.0) in `scenarios/8_organics/0_README.md`. In CRACMM3 every reaction of the first-generation nitrate of the monoterpenes (`TRPN`; with OH, O3 or NO3) forms 0.33 of a second-generation nitrate of low volatility (`HONIT`, C* 0.04 ug/m3). Here the 0.33 forms the peroxy radical `TRPNP`, whose reaction partner decides how much of the nitrate there is: 0.3 with NO and 0.9 with HO2, with the rate constants of MOZART-TS2 (Schwantes et al., 2020, Atmos. Chem. Phys. 20, 3739), and none with NO3. The part of `TRPNP` that does not form the nitrate gives the products of the saturated nitrates of CRACMM3 (0.403 pinonaldehyde, `PINAL`). As in CRACMM3, all of the nitrate in the particles (`AHONIT`) hydrolyzes to the highly oxygenated molecules `AHOM` and nitric acid with a lifetime of 3 h.

`compute_reference.py` writes the references in the column layouts of `extract_gas` and `extract_aero_time`, with zeros for all other species. The gas-phase runs are at 298 K with particles of ammonium sulfate, on which nothing condenses at these mixing ratios.

Test 1 (`run_part_ozone.spec`): 1 ppt of the first-generation nitrate (gas species `VTRPN`) with 1000 ppb O3 in the dark for 300 s. `VTRPN` follows the analytic solution for the rate constant of CRACMM3, 1.67e-16 cm3 molecule-1 s-1 (70% reacts); `TRPNP`, which has no reaction partner here, is 0.33 and `PINAL` 0.27 of the `VTRPN` that has reacted (all within 2e-4, tolerance 1e-3), and no second-generation nitrate (gas species `VHONIT`) is formed.

Test 2 (`run_part_no.spec`): 0.1 ppt `TRPNP` with 0.1 ppb NO in the dark for 120 s. `TRPNP` follows the analytic solution for 2.70e-12 exp(360/T) cm3 molecule-1 s-1 (93% reacts), and `VHONIT` and `PINAL` are 0.3 and 0.282 of the `TRPNP` that has reacted (all within 3e-4, tolerance 1e-3).

Test 3 (`run_part_ho2.spec`): 0.1 ppt `TRPNP` with 1000 ppb H2O2 and a fixed photolysis frequency of H2O2 of 1e-5 s-1 (`rates.dat`), which gives 0.23 ppb HO2, for 300 s. From 120 s on all `TRPNP` has reacted, and `VHONIT` is 0.9 of the initial `TRPNP` (within 5e-4, tolerance 2e-3; its reaction with OH takes less than 0.1% in this time).

Test 4 (`run_part_hydrolysis.spec`): particles of ammonium sulfate and `AHONIT` in the dark for 1 h at 270 K and 30% relative humidity, where the nitrate stays in the particles. `AHONIT` follows M0 exp(-k t) with k = 9.26e-5 s-1 (28% hydrolyzes), `AHOM` is formed with a mass yield of 250 / 265, and one molecule of nitric acid per molecule hydrolyzed goes to the gas phase. The tolerance of 5% covers the Monte Carlo sampling of the initial particles.

The rate constants and products of all reactions of the block are checked term by term by the rate test of the generator (vbs_work/cracmm/lib_rate_test.py).
