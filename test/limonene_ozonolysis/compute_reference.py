#!/usr/bin/env python3
"""Reference solution for the test of the ozonolysis of limonene.

In the organic aerosol of CRACMM3 (CMAQ 6.0; Skipper et al., 2024, Atmos.
Chem. Phys. 24, 12903) the ozonolysis of limonene (gas species LIM) forms
no semivolatile products. Here (the tenth departure from CRACMM3 in
scenarios/8_organics/0_README.md) it forms the more volatile of the two
products that Saathoff et al. (2009, Atmos. Chem. Phys. 9, 1551, Table 2)
fit to their chamber experiments: a mass yield of 0.59 with a saturation
concentration of 24 ug m-3 at 293 K, which is put on the two volatility
bins next to it, those of the species SVMT4 and SVMT5 (10 and 100 ug m-3
at 298 K), in the ratio 0.6 to 0.4:

    LIM + O3 -> ... + 0.26 SVMT4 + 0.19 SVMT5

(molar yields: mass yield times the molecular weight of limonene over that
of the product). The rate constant is that of the gas-phase mechanism of
MOSAIC (CBM-Z), 2.0e-16 cm3 molecule-1 s-1.

Writes ref_limonene_ozonolysis_gas.txt in the column layout of extract_gas
(time and one column per gas species of gas_data.dat), with zeros for all
other species: limonene with O3 in excess in the dark, and with CO in
excess to take the OH that the reaction forms, LIM(t) = LIM_0 exp(-k [O3]
t), and SVMT4 and SVMT5 as their yields times the limonene that has
reacted. The two products have no reactions in the gas phase and do not
condense on the particles of ammonium sulfate at these mixing ratios.
"""
import math

T, P = 298.0, 1e5                     # K, Pa (temp.dat, pressure.dat)
K_BOLTZMANN = 1.380649e-23            # J K-1
T_MAX, T_OUT = 300.0, 60.0            # s (run_part.spec)
O3_0, LIM_0 = 1000.0, 1e-3            # ppb (gas_init.dat)
K_LIM_O3 = 2.0e-16                    # cm3 molecule-1 s-1
# the departure (vbs_work/cracmm/local_mods.py): mass yield of the product,
# its shares on the two bins, and the molecular weights (g mol-1)
MASS_YIELD = 0.59
SPLIT = {'SVMT4': 0.6, 'SVMT5': 0.4}
SV_MW = {'SVMT4': 184.0, 'SVMT5': 170.0}
MW_LIMONENE = 136.24
YIELD = {s: round(MASS_YIELD * SPLIT[s] * MW_LIMONENE / SV_MW[s], 2) for s in SPLIT}
assert YIELD == {'SVMT4': 0.26, 'SVMT5': 0.19}


def main():
    species = [l.split()[0] for l in open('gas_data.dat') if l.strip() and not l.startswith('#')]
    assert all(s in species for s in list(YIELD) + ['LIM', 'O3', 'CO'])
    air = P / (K_BOLTZMANN * T) * 1e-6                # molecules cm-3
    k = K_LIM_O3 * O3_0 * 1e-9 * air                  # s-1
    with open('ref_limonene_ozonolysis_gas.txt', 'w') as f:
        for i in range(int(round(T_MAX / T_OUT)) + 1):
            t = i * T_OUT
            lim = LIM_0 * math.exp(-k * t)
            c = {'O3': O3_0, 'LIM': lim}
            c.update({s: y * (LIM_0 - lim) for s, y in YIELD.items()})
            f.write(''.join('%30.15e' % x for x in [t] + [c.get(s, 0.0) for s in species]) + '\n')
    print('lifetime of LIM %.1f s, reacted after %g s: %.1f%%' % (1 / k, T_MAX, 100 * (1 - math.exp(-k * T_MAX))))
    print('columns: ' + ', '.join('%s %d' % (s, 2 + species.index(s)) for s in ('O3', 'LIM', 'SVMT4', 'SVMT5')))


if __name__ == '__main__':
    main()
