#!/usr/bin/env python3
"""Reference solutions for the test of the second-generation nitrate of the
monoterpenes.

In the organic aerosol of CRACMM3 (CMAQ 6.0; Skipper et al., 2024, Atmos.
Chem. Phys. 24, 12903) every reaction of the first-generation nitrate TRPN
(with OH, O3 or NO3) forms 0.33 of the second-generation nitrate HONIT.
Here (the ninth departure from CRACMM3 in scenarios/8_organics/0_README.md)
the 0.33 forms the peroxy radical TRPNP, and the reaction partner of TRPNP
decides how much HONIT there is, after MOZART-TS2 (Schwantes et al., 2020,
Atmos. Chem. Phys. 20, 3739), with its rate constants:

    TRPN + O3   -> 0.33 TRPNP + 0.27 PINAL          k = 1.67e-16
    TRPNP + NO  -> 0.3 HONIT + 0.7 x 0.403 PINAL    k = 2.70e-12 exp(360 / T)
    TRPNP + HO2 -> 0.9 HONIT + 0.1 x 0.403 PINAL    k = 2.75e-13 exp(1300 / T)

(cm3 molecule-1 s-1; 0.403 = 0.27 / 0.67 is the pinonaldehyde of the part
that does not form HONIT). As in CRACMM3, all HONIT in the particles (the
aerosol species AHONIT) hydrolyzes to the highly oxygenated molecules AHOM
and nitric acid at 9.26e-5 s-1.

Five files, in the column layouts of extract_gas (time and one column per gas
species of gas_data.dat) and extract_aero_time (time, number and mass
concentration and one column per aerosol species of aero_data.dat), with
zeros for all other species:

1. ref_monoterpene_nitrate_ozone_gas.txt: TRPN (the gas species VTRPN) with
   O3 in excess in the dark, TRPN(t) = TRPN_0 exp(-k [O3] t); nothing reacts
   with TRPNP, which is 0.33 and PINAL 0.27 of the TRPN that has reacted.
2. ref_monoterpene_nitrate_no_gas.txt: TRPNP with NO in excess in the dark,
   TRPNP(t) = TRPNP_0 exp(-k [NO] t), and HONIT (the gas species VHONIT) and
   PINAL as their yields times the TRPNP that has reacted.
3. ref_monoterpene_nitrate_ho2_gas.txt: TRPNP with the HO2 from the
   photolysis of H2O2. The mixing ratio of HO2 is not known analytically, so
   the file has in all rows the values after all TRPNP has reacted: VHONIT
   and PINAL as their yields times the initial TRPNP.
4. ref_monoterpene_nitrate_hydrolysis_aero.txt: particles with the mass
   concentration M0 of AHONIT in the dark: AHONIT(t) = M0 exp(-k t),
   AHOM(t) = (250 / 265) M0 (1 - exp(-k t)). At 270 K both species stay in
   the particles (less than 0.1% in the gas phase).
   ref_monoterpene_nitrate_hydrolysis_gas.txt has the nitric acid that the
   hydrolysis releases, one molecule per molecule of AHONIT, which stays in
   the gas phase over the dry particles of ammonium sulfate.
"""
import math

P = 1e5                               # Pa (pressure.dat)
K_BOLTZMANN = 1.380649e-23            # J K-1
T_GAS, T_HYD = 298.0, 270.0           # K (temp.dat, temp_hydrolysis.dat)
R_GAS = 8.314472                      # J mol-1 K-1
# the departure (vbs_work/cracmm/local_mods.py)
TRPNP_PER_TRPN, PINAL_PER_TRPN = 0.33, 0.27
HONIT_PER_TRPNP = {'NO': 0.3, 'HO2': 0.9}
K_TRPN_O3 = 1.67e-16                  # cm3 molecule-1 s-1
K_TRPNP_NO = 2.70e-12 * math.exp(360.0 / T_GAS)
K_HYDROLYSIS = 9.26e-5                # s-1
MW_AHOM, MW_AHONIT = 250.0, 265.0     # g mol-1 (aero_data.dat)
# runs: total time and output interval (s; run_part_*.spec) and initial
# mixing ratios (ppb; gas_init_*.dat)
OZONE = dict(t_max=300.0, t_out=60.0, O3=1000.0, VTRPN=1e-3)
NO = dict(t_max=120.0, t_out=20.0, NO=0.1, TRPNP=1e-4)
HO2 = dict(t_max=300.0, t_out=60.0, H2O2=1000.0, TRPNP=1e-4)
HYD = dict(t_max=3600.0, t_out=600.0)
NUM_CONC, DIAM = 1e9, 2e-7            # m-3, m (aero_init_dist_hydrolysis.dat)
MASS_FRAC = dict(SO4=0.364, NH4=0.136, AHONIT=0.5)     # aero_init_comp_hydrolysis.dat


def products(partner, reacted):
    """Mixing ratios of the products of TRPNP + partner for the amount of TRPNP that has reacted."""
    y = HONIT_PER_TRPNP[partner]
    return {'VHONIT': y * reacted, 'PINAL': (1.0 - y) * PINAL_PER_TRPN / (1.0 - TRPNP_PER_TRPN) * reacted}


def main():
    gas = [l.split()[0] for l in open('gas_data.dat') if l.strip() and not l.startswith('#')]
    aero = [l.split() for l in open('aero_data.dat') if l.strip() and not l.startswith('#')]
    names = [a[0] for a in aero]
    dens = {a[0]: float(a[1]) for a in aero}
    mw = {a[0]: float(a[3].replace('d', 'e')) for a in aero}
    assert abs(mw['AHOM'] - 1e-3 * MW_AHOM) < 1e-9 and abs(mw['AHONIT'] - 1e-3 * MW_AHONIT) < 1e-9
    air = P / (K_BOLTZMANN * T_GAS) * 1e-6            # molecules cm-3
    fmt = lambda v: ''.join('%30.15e' % x for x in v) + '\n'
    times = lambda run: [i * run['t_out'] for i in range(int(round(run['t_max'] / run['t_out'])) + 1)]
    gas_row = lambda t, c: fmt([t] + [c.get(s, 0.0) for s in gas])

    with open('ref_monoterpene_nitrate_ozone_gas.txt', 'w') as f:
        k = K_TRPN_O3 * OZONE['O3'] * 1e-9 * air      # s-1
        for t in times(OZONE):
            trpn = OZONE['VTRPN'] * math.exp(-k * t)
            reacted = OZONE['VTRPN'] - trpn
            f.write(gas_row(t, {'O3': OZONE['O3'], 'VTRPN': trpn, 'TRPNP': TRPNP_PER_TRPN * reacted, 'PINAL': PINAL_PER_TRPN * reacted}))
    print('test 1: lifetime of TRPN %.1f s, reacted after %g s: %.1f%%' % (1 / k, OZONE['t_max'], 100 * (1 - math.exp(-k * OZONE['t_max']))))

    with open('ref_monoterpene_nitrate_no_gas.txt', 'w') as f:
        k = K_TRPNP_NO * NO['NO'] * 1e-9 * air        # s-1
        for t in times(NO):
            trpnp = NO['TRPNP'] * math.exp(-k * t)
            c = {'NO': NO['NO'], 'TRPNP': trpnp}; c.update(products('NO', NO['TRPNP'] - trpnp))
            f.write(gas_row(t, c))
    print('test 2: lifetime of TRPNP %.1f s, reacted after %g s: %.1f%%' % (1 / k, NO['t_max'], 100 * (1 - math.exp(-k * NO['t_max']))))

    with open('ref_monoterpene_nitrate_ho2_gas.txt', 'w') as f:
        for t in times(HO2):
            f.write(gas_row(t, products('HO2', HO2['TRPNP'])))

    # mass of the nitrate in the particles of the given diameter and mass fractions
    vol = math.pi / 6.0 * DIAM**3
    m0 = NUM_CONC * vol * MASS_FRAC['AHONIT'] / sum(x / dens[s] for s, x in MASS_FRAC.items())
    air_hyd = P / (R_GAS * T_HYD)                     # mol m-3
    with open('ref_monoterpene_nitrate_hydrolysis_aero.txt', 'w') as f, open('ref_monoterpene_nitrate_hydrolysis_gas.txt', 'w') as fg:
        for t in times(HYD):
            gone = 1.0 - math.exp(-K_HYDROLYSIS * t)
            row = [t, 0.0, 0.0] + [0.0] * len(names)
            row[3 + names.index('AHONIT')] = m0 * (1.0 - gone)
            row[3 + names.index('AHOM')] = MW_AHOM / MW_AHONIT * m0 * gone
            f.write(fmt(row))
            fg.write(gas_row(t, {'HNO3': m0 * gone / mw['AHONIT'] / air_hyd * 1e9}))
    print('test 4: AHONIT at the start %.4e kg m-3; hydrolyzed after %g s: %.1f%%' % (m0, HYD['t_max'], 100 * (1 - math.exp(-K_HYDROLYSIS * HYD['t_max']))))
    print('columns (gas): ' + ', '.join('%s %d' % (s, 2 + gas.index(s)) for s in ('NO', 'HNO3', 'O3', 'VTRPN', 'VHONIT', 'PINAL', 'TRPNP')))
    print('columns (aerosol): ' + ', '.join('%s %d' % (s, 4 + names.index(s)) for s in ('AHOM', 'AHONIT')))


if __name__ == '__main__':
    main()
