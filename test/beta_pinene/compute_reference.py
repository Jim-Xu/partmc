#!/usr/bin/env python3
"""Reference solution for the beta-pinene test case.

Writes ref_beta_pinene_gas.txt in the column layout of extract_gas (time and
one column per gas species of gas_data.dat), with the analytic mixing ratios
of O3 and BPIN and zeros in all other columns. In the dark, and with CO in
excess to take the OH that the reaction forms, BPIN is lost only by

    BPIN + O3 -> products,    k = 1.39e-15 exp(-1280 / T) cm3 molecule-1 s-1

(IUPAC preferred value, datasheet Ox_VOC19; Cox et al., 2020, Atmos. Chem.
Phys. 20, 13497), which consumes one O3 per BPIN, so that with the constant
difference D = [O3] - [BPIN] and E = exp(-k D t):

    [BPIN](t) = [BPIN]_0 D E / ([O3]_0 - [BPIN]_0 E),   [O3] = [BPIN] + D.

Also writes ref_beta_pinene_products_gas.txt for test 2, the first 30 s of the
same case: the species of the organic aerosol that the reaction forms, each as
its molar yield times the BPIN that has reacted. In this time the peroxy
radicals APIP1 and APIP2 have hardly reacted on (less than 0.5% and 3%), so
that the products are those of BPIN + O3 alone. The yields are those of the
organic aerosol of CRACMM3 with the departures of
scenarios/8_organics/0_README.md: the beta-pinene part of the reaction
API + O3 of CRACMM3 (Skipper et al., 2024, Atmos. Chem. Phys. 24, 12903,
Table S1), which forms 0.30 peroxy radicals and no pinonaldehyde; 0.0012 of
them as the radical APIP2 that forms the highly oxygenated molecules (Jokinen
et al., 2015, Proc. Natl. Acad. Sci. USA 112, 7123); and the semivolatile
products SVMT3 to SVMT6 after Pathak et al. (2008, Environ. Sci. Technol. 42,
5081). That paper gives mass yields of four products with saturation
concentrations of 1, 10, 100 and 1000 ug m-3, those of SVMT3 to SVMT6, for
an aerosol density of 1 g cm-3; they are multiplied by the density of the
organic species here, 1.4 g cm-3. Its experiments had an OH scavenger that
forms HO2, and APIP1 + HO2 forms the semivolatile products of alpha-pinene
+ O3 (Saha and Grieshop, 2016, Environ. Sci. Technol. 50, 5740), so the
reaction itself forms the difference.
"""
import math

T, P = 298.0, 1e5                     # K, Pa (temp.dat, pressure.dat)
T_MAX, T_OUT = 3600.0, 600.0          # s (run_part.spec)
O3_0, BPIN_0 = 100.0, 1.0             # ppb (gas_init.dat)
K_BOLTZMANN = 1.380649e-23            # J K-1
T_MAX_2, T_OUT_2 = 30.0, 10.0         # s (run_part_products.spec)
# mass yields of the semivolatile products of beta-pinene + O3 for an aerosol
# density of 1 g cm-3 (Pathak et al., 2008, Table 2), the density of the
# organic species (g cm-3), the molecular weights of the species and of the
# pinenes (g mol-1), and the molar yields of the semivolatile products of
# alpha-pinene + O3, which APIP1 + HO2 forms as well
SV_BETA = {'SVMT3': 0.045, 'SVMT4': 0.034, 'SVMT5': 0.090, 'SVMT6': 0.300}
DENSITY = 1.4
SV_MW = {'SVMT3': 186.0, 'SVMT4': 184.0, 'SVMT5': 170.0, 'SVMT6': 168.0}
MW_PINENE = 136.24
SV_ALPHA = {'SVMT3': 0.0234, 'SVMT4': 0.0763, 'SVMT5': 0.1146, 'SVMT6': 0.2311}
APIP1, APIP2 = 0.2988, 0.0012
YIELD = {s: round(DENSITY * SV_BETA[s] * MW_PINENE / SV_MW[s] - APIP1 * SV_ALPHA[s], 4) for s in SV_BETA}
assert YIELD == {'SVMT3': 0.0392, 'SVMT4': 0.0124, 'SVMT5': 0.0667, 'SVMT6': 0.2715}
YIELD.update({'APIP1': APIP1, 'APIP2': APIP2})

def main():
    species = [l.split()[0] for l in open('gas_data.dat') if l.strip() and not l.startswith('#')]
    air = P / (K_BOLTZMANN * T) * 1e-6                # molecules cm-3
    k = 1.39e-15 * math.exp(-1280.0 / T)              # cm3 molecule-1 s-1
    d = (O3_0 - BPIN_0) * 1e-9 * air                  # molecules cm-3
    with open('ref_beta_pinene_gas.txt', 'w') as f:
        for i in range(int(round(T_MAX / T_OUT)) + 1):
            t = i * T_OUT
            e = math.exp(-k * d * t)
            bpin = BPIN_0 * (O3_0 - BPIN_0) * e / (O3_0 - BPIN_0 * e)
            c = {'BPIN': bpin, 'O3': bpin + O3_0 - BPIN_0}
            f.write(''.join('%30.15e' % x for x in [t] + [c.get(s, 0.0) for s in species]) + '\n')
    assert all(s in species for s in YIELD)
    with open('ref_beta_pinene_products_gas.txt', 'w') as f:
        for i in range(int(round(T_MAX_2 / T_OUT_2)) + 1):
            t = i * T_OUT_2
            e = math.exp(-k * d * t)
            bpin = BPIN_0 * (O3_0 - BPIN_0) * e / (O3_0 - BPIN_0 * e)
            c = {'BPIN': bpin, 'O3': bpin + O3_0 - BPIN_0}
            c.update({s: y * (BPIN_0 - bpin) for s, y in YIELD.items()})
            f.write(''.join('%30.15e' % x for x in [t] + [c.get(s, 0.0) for s in species]) + '\n')

if __name__ == '__main__':
    main()
