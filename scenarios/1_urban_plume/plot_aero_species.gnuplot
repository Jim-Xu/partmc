# run from inside gnuplot with:
# load "<filename>.gnuplot"
# or from the commandline with:
# gnuplot -persist <filename>.gnuplot

set key top left

set title "Aerosol bulk mass concentrations (with coag)"

set xrange [0:24]
set xtics 3

set xlabel "time / h"
set ylabel "mass concentration / (ug/m^3)"

#    column  1: time (s)
#    column  2: aerosol number concentration (#/m^3)
#    column  3: aerosol mass concentration (kg/m^3)
#    column  4: aerosol SO4 concentration (kg/m^3)
#    column  5: aerosol NO3 concentration (kg/m^3)
#    column  6: aerosol Cl concentration (kg/m^3)
#    column  7: aerosol NH4 concentration (kg/m^3)
#    column  8: aerosol MSA concentration (kg/m^3)
#    column  9: aerosol AHOM concentration (kg/m^3)
#    column 10: aerosol AELHOM concentration (kg/m^3)
#    column 11: aerosol AOP3 concentration (kg/m^3)
#    column 12: aerosol AROCN2ALK concentration (kg/m^3)
#    column 13: aerosol AROCN1ALK concentration (kg/m^3)
#    column 14: aerosol AROCP0ALK concentration (kg/m^3)
#    column 15: aerosol AROCP1ALK concentration (kg/m^3)
#    column 16: aerosol AROCP2ALK concentration (kg/m^3)
#    column 17: aerosol AROCP3ALK concentration (kg/m^3)
#    column 18: aerosol AROCN2OXY2 concentration (kg/m^3)
#    column 19: aerosol AROCN2OXY4 concentration (kg/m^3)
#    column 20: aerosol AROCN2OXY8 concentration (kg/m^3)
#    column 21: aerosol AROCN1OXY1 concentration (kg/m^3)
#    column 22: aerosol AROCN1OXY3 concentration (kg/m^3)
#    column 23: aerosol AROCN1OXY6 concentration (kg/m^3)
#    column 24: aerosol AROCP0OXY2 concentration (kg/m^3)
#    column 25: aerosol AROCP0OXY4 concentration (kg/m^3)
#    column 26: aerosol AROCP1OXY1 concentration (kg/m^3)
#    column 27: aerosol AROCP1OXY3 concentration (kg/m^3)
#    column 28: aerosol AROCP2OXY2 concentration (kg/m^3)
#    column 29: aerosol AROCP3OXY2 concentration (kg/m^3)
#    column 30: aerosol ATRPN concentration (kg/m^3)
#    column 31: aerosol AHONIT concentration (kg/m^3)
#    column 32: aerosol AMTN1 concentration (kg/m^3)
#    column 33: aerosol AMT3 concentration (kg/m^3)
#    column 34: aerosol AMT4 concentration (kg/m^3)
#    column 35: aerosol AMT5 concentration (kg/m^3)
#    column 36: aerosol AMT6 concentration (kg/m^3)
#    column 37: aerosol AMTNO3 concentration (kg/m^3)
#    column 38: aerosol AMTNO3H concentration (kg/m^3)
#    column 39: aerosol CO3 concentration (kg/m^3)
#    column 40: aerosol Na concentration (kg/m^3)
#    column 41: aerosol Ca concentration (kg/m^3)
#    column 42: aerosol OIN concentration (kg/m^3)
#    column 43: aerosol OC concentration (kg/m^3)
#    column 44: aerosol BC concentration (kg/m^3)
#    column 45: aerosol AISO3NOS concentration (kg/m^3)
#    column 46: aerosol AISO3OS concentration (kg/m^3)
#    column 47: aerosol AORGC concentration (kg/m^3)
#    column 48: aerosol ASOAT concentration (kg/m^3)
#    column 49: aerosol AISO4 concentration (kg/m^3)
#    column 50: aerosol AISO5 concentration (kg/m^3)
#    column 51: aerosol AGLYOLIG concentration (kg/m^3)
#    column 52: aerosol AMTHYD concentration (kg/m^3)
#    column 53: aerosol H2O concentration (kg/m^3)

set ytics nomirror
set y2tics

set multiplot layout 2,1

plot "out/urban_plume_0001_aero_time.txt" using ($1/3600):($5*1e9) axes x1y1 with lines title "NO3", \
     "out/urban_plume_0001_aero_time.txt" using ($1/3600):((sum [i=12:17] column(i) + $43)*1e9) axes x1y1 with lines title "POA", \
     "out/urban_plume_0001_aero_time.txt" using ($1/3600):($7*1e9) axes x1y1 with lines title "NH4"

plot "out/urban_plume_0001_aero_time.txt" using ($1/3600):($4*1e9) axes x1y1 with lines title "SO4", \
     "out/urban_plume_0001_aero_time.txt" using ($1/3600):($44*1e9) axes x1y1 with lines title "BC", \
     "out/urban_plume_0001_aero_time.txt" using ($1/3600):((sum [i=9:11] column(i) + sum [i=18:38] column(i) + sum [i=45:52] column(i))*1e9) axes x1y1 with lines title "SOA"
# POA: the alkane-like reactive organic carbon AROCN2ALK to AROCP3ALK (columns 12 to 17) and OC;
# SOA: all other organic species, AHOM to AOP3, AROCN2OXY2 to AMTNO3H and AISO3NOS to AMTHYD (as in
# CMAQ, this counts the oxygenated primary organic matter of cooking and the regional AORGC as SOA)

unset multiplot
