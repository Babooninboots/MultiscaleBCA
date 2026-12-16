# MultiscaleBCA — Comprehensive Element Properties & Radiation Damage Library

This library compiles essential elemental, crystallographic, radiation damage threshold, point-defect migration, and thermodynamic properties for materials science and binary collision approximation (BCA) simulations.

## References & Data Sources
1. **Threshold Displacement Energies ($E_{d,min}, E_{d,avg}, E_{d,eff}$) & arc-dpa Parameters ($b_{arc}, c_{arc}$):**
   - **Primary Reference:** A.Yu. Konobeyev, U. Fischer, P.E. Korovin, S.P. Simakov, *"Evaluation of effective threshold displacement energies and other data required for the calculation of advanced atomic displacement cross-sections"*, **Nuclear Energy and Technology** 3 (2017) 169–175.
   - **Table 2:** Evaluated and adopted minimum threshold displacement energies $E_{d,min}$ (eV).
   - **Table 4:** Evaluated and adopted average threshold displacement energies $E_{d,avg}$ (eV).
   - **Table 6:** Evaluated and adopted effective displacement energies $E_{d,eff}$ (eV).
   - **Table 7 & 8:** Evaluated arc-dpa parameters $c_{arcdpa}$ and MD power-law exponents $b_{arcdpa}$ (from Nordlund et al. 2018 / Broeders et al.).
2. **Defect Migration Barriers ($E_m$ & $E_m^v$):**
   - **Interstitial Migration Barrier ($E_m = E_m^i$):** Stage I recovery annealing experiments and density functional theory (DFT) calculations (e.g., Fu et al., *Nature Materials* 2005; Was, *Fundamentals of Radiation Materials Science*; Ullmaier, *Point Defects*; Landolt-Börnstein).
   - **Vacancy Migration Barrier ($E_m^v$):** Stage III recovery annealing experiments and DFT transition-state nudged-elastic-band (NEB) calculations.
3. **Crystallography & Thermodynamics:**
   - Lattice parameters $a_0, c_0$, mass densities $
ho$, melting temperatures $T_m$, cohesive energies $E_{coh}$, longitudinal sound speeds $C_s$, and Debye temperatures $\Theta_D$ from standard CRC / Landolt-Börnstein / ASE compilations.
4. **Replacement Collision Sequence (RCS) Acoustic Blast Splitting Threshold:**
   $$\mu = N_{blast} \cdot E_{d,avg}$$
   Derived from the spatial extent of replacement collision sequences ($L_{RCS} = 3.5 d_{NN}$, including 3 replacement hops + 0.5 initiation saddle / crowdion offset along close-packed rows):
   - **BCC metals:** $N_{blast} = \sqrt{3}\pi (3.5)^3 pprox 233$ atoms.
   - **FCC & HCP metals:** $N_{blast} = rac{4\sqrt{2}\pi}{3} (3.5)^3 pprox 254$ atoms (reflecting identical atomic volume and close-packing factor $\eta pprox 74.05\%$).

---

## Element Properties Table

| $Z$ | Sym | Element Name | Group / Period | Crystal Struct | Lattice $a_0$ (\AA) | Density $\rho$ ($\text{g/cm}^3$) | $E_{d,min}$ (eV) | $E_{d,avg}$ (eV) | $E_{d,eff}$ (eV) | $b_{arc}$ | $c_{arc}$ | $E_m^i$ (eV) | $E_m^v$ (eV) | $T_m$ (K) | $C_s$ (m/s) | Blast $\mu$ (keV) |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **H** | Hydrogen | Grp 1, Per 1 | Gas | 0.000 | 0.000 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 14 | 1270 | 9.32 |
| 2 | **He** | Helium | Grp 18, Per 1 | Gas | 0.000 | 0.000 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 4 | 970 | 9.32 |
| 3 | **Li** | Lithium | Grp 1, Per 2 | BCC | 3.510 | 0.534 | 9.0 | 19.0 | 56.0 | -1.000 | 0.340 | **0.040** | 0.40 | 454 | 6000 | 4.43 |
| 4 | **Be** | Beryllium | Grp 2, Per 2 | HCP | 2.286 | 1.848 | 15.0 | 31.0 | 68.0 | -1.000 | 0.460 | **0.180** | 0.85 | 1560 | 12890 | 7.87 |
| 5 | **B** | Boron | Grp 13, Per 2 | Rhombohedral | 5.060 | 2.340 | 19.0 | 46.0 | 79.0 | -1.000 | 0.580 | **0.300** | 1.20 | 2349 | 16200 | 10.72 |
| 6 | **C** | Carbon | Grp 14, Per 2 | Diamond | 3.567 | 3.515 | 25.0 | 69.0 | 97.0 | -1.000 | 0.710 | **1.400** | 1.80 | 3823 | 18350 | 16.08 |
| 7 | **N** | Nitrogen | Grp 15, Per 2 | Gas | 0.000 | 0.001 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 63 | 350 | 9.32 |
| 8 | **O** | Oxygen | Grp 16, Per 2 | Gas | 0.000 | 0.001 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 54 | 330 | 9.32 |
| 9 | **F** | Fluorine | Grp 17, Per 2 | Gas | 0.000 | 0.002 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 54 | 310 | 9.32 |
| 10 | **Ne** | Neon | Grp 18, Per 2 | Gas | 0.000 | 0.001 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 25 | 430 | 9.32 |
| 11 | **Na** | Sodium | Grp 1, Per 3 | BCC | 4.291 | 0.968 | 7.0 | 17.0 | 54.0 | -1.000 | 0.320 | **0.030** | 0.35 | 371 | 3200 | 3.96 |
| 12 | **Mg** | Magnesium | Grp 2, Per 3 | HCP | 3.209 | 1.738 | 10.0 | 20.0 | 45.0 | -1.000 | 0.440 | **0.070** | 0.52 | 923 | 4940 | 5.08 |
| 13 | **Al** | Aluminum | Grp 13, Per 3 | FCC | 4.049 | 2.700 | 16.0 | 27.0 | 61.0 | -1.000 | 0.440 | **0.110** | 0.61 | 934 | 6420 | 6.86 |
| 14 | **Si** | Silicon | Grp 14, Per 3 | Diamond | 5.431 | 2.329 | 12.5 | 20.0 | 20.0 | -0.500 | 0.970 | **0.900** | 0.45 | 1687 | 8430 | 2.00 |
| 15 | **P** | Phosphorus | Grp 15, Per 3 | Orthorhombic | 3.314 | 1.823 | 10.0 | 20.0 | 58.0 | -1.000 | 0.360 | **0.150** | 0.60 | 317 | 2400 | 4.66 |
| 16 | **S** | Sulfur | Grp 16, Per 3 | Orthorhombic | 10.460 | 2.070 | 10.0 | 20.0 | 56.0 | -1.000 | 0.360 | **0.150** | 0.60 | 388 | 2200 | 4.66 |
| 17 | **Cl** | Chlorine | Grp 17, Per 3 | Gas | 0.000 | 0.003 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 172 | 200 | 9.32 |
| 18 | **Ar** | Argon | Grp 18, Per 3 | Gas | 0.000 | 0.002 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 84 | 320 | 9.32 |
| 19 | **K** | Potassium | Grp 1, Per 4 | BCC | 5.328 | 0.862 | 7.0 | 16.0 | 49.0 | -1.000 | 0.330 | **0.030** | 0.30 | 336 | 2000 | 3.73 |
| 20 | **Ca** | Calcium | Grp 2, Per 4 | FCC | 5.588 | 1.550 | 10.0 | 23.0 | 55.0 | -1.000 | 0.410 | **0.080** | 0.55 | 1115 | 3810 | 5.84 |
| 21 | **Sc** | Scandium | Grp 3, Per 4 | HCP | 3.309 | 2.985 | 14.0 | 33.0 | 62.0 | -1.000 | 0.530 | **0.120** | 0.80 | 1814 | 6100 | 8.38 |
| 22 | **Ti** | Titanium | Grp 4, Per 4 | HCP | 2.951 | 4.506 | 19.0 | 30.0 | 36.0 | -1.000 | 0.830 | **0.150** | 1.20 | 1941 | 6070 | 7.62 |
| 23 | **V** | Vanadium | Grp 5, Per 4 | BCC | 3.027 | 6.110 | 26.0 | 57.0 | 111.0 | -1.000 | 0.510 | **0.130** | 0.65 | 2183 | 4560 | 13.28 |
| 24 | **Cr** | Chromium | Grp 6, Per 4 | BCC | 2.884 | 7.190 | 28.0 | 40.0 | 109.0 | -1.000 | 0.370 | **0.120** | 0.95 | 2180 | 5940 | 9.32 |
| 25 | **Mn** | Manganese | Grp 7, Per 4 | BCC | 8.913 | 7.210 | 18.0 | 33.0 | 100.0 | -1.000 | 0.330 | **0.150** | 0.85 | 1519 | 5150 | 7.69 |
| 26 | **Fe** | Iron | Grp 8, Per 4 | BCC | 2.866 | 7.874 | 17.0 | 40.0 | 129.0 | -0.568 | 0.286 | **0.340** | 0.67 | 1811 | 5120 | 9.32 |
| 27 | **Co** | Cobalt | Grp 9, Per 4 | HCP | 2.507 | 8.900 | 22.0 | 36.0 | 138.0 | -1.000 | 0.260 | **0.120** | 1.10 | 1768 | 4720 | 9.14 |
| 28 | **Ni** | Nickel | Grp 10, Per 4 | FCC | 3.524 | 8.908 | 23.0 | 33.0 | 142.0 | -1.007 | 0.227 | **0.150** | 1.08 | 1728 | 4900 | 8.38 |
| 29 | **Cu** | Copper | Grp 11, Per 4 | FCC | 3.615 | 8.960 | 20.0 | 30.0 | 99.0 | -0.548 | 0.118 | **0.120** | 0.71 | 1358 | 4760 | 7.62 |
| 30 | **Zn** | Zinc | Grp 12, Per 4 | HCP | 2.665 | 7.140 | 14.0 | 29.0 | 79.0 | -1.000 | 0.370 | **0.070** | 0.45 | 693 | 4210 | 7.37 |
| 31 | **Ga** | Gallium | Grp 13, Per 4 | Orthorhombic | 4.519 | 5.910 | 12.0 | 23.0 | 70.0 | -1.000 | 0.330 | **0.080** | 0.45 | 303 | 2740 | 5.36 |
| 32 | **Ge** | Germanium | Grp 14, Per 4 | Diamond | 5.658 | 5.323 | 15.0 | 35.0 | 80.0 | -1.000 | 0.430 | **0.150** | 0.40 | 1211 | 5400 | 8.15 |
| 33 | **As** | Arsenic | Grp 15, Per 4 | Rhombohedral | 3.760 | 5.776 | 15.0 | 31.0 | 76.0 | -1.000 | 0.400 | **0.120** | 0.60 | 1090 | 2800 | 7.22 |
| 34 | **Se** | Selenium | Grp 16, Per 4 | Hexagonal | 4.366 | 4.819 | 12.0 | 23.0 | 66.0 | -1.000 | 0.350 | **0.100** | 0.50 | 494 | 2100 | 5.36 |
| 35 | **Br** | Bromine | Grp 17, Per 4 | Orthorhombic | 6.670 | 3.120 | 9.0 | 19.0 | 60.0 | -1.000 | 0.310 | **0.050** | 0.30 | 266 | 1100 | 4.43 |
| 36 | **Kr** | Krypton | Grp 18, Per 4 | Gas | 0.000 | 0.004 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 116 | 220 | 9.32 |
| 37 | **Rb** | Rubidium | Grp 1, Per 5 | BCC | 5.585 | 1.532 | 7.0 | 17.0 | 56.0 | -1.000 | 0.310 | **0.030** | 0.25 | 312 | 1300 | 3.96 |
| 38 | **Sr** | Strontium | Grp 2, Per 5 | FCC | 6.085 | 2.640 | 10.0 | 24.0 | 63.0 | -1.000 | 0.380 | **0.070** | 0.50 | 1050 | 3000 | 6.10 |
| 39 | **Y** | Yttrium | Grp 3, Per 5 | HCP | 3.648 | 4.472 | 15.0 | 36.0 | 71.0 | -1.000 | 0.500 | **0.120** | 0.85 | 1799 | 4100 | 9.14 |
| 40 | **Zr** | Zirconium | Grp 4, Per 5 | HCP | 3.232 | 6.520 | 22.0 | 40.0 | 57.0 | -1.000 | 0.700 | **0.100** | 0.70 | 2128 | 4650 | 10.16 |
| 41 | **Nb** | Niobium | Grp 5, Per 5 | BCC | 3.300 | 8.570 | 32.0 | 78.0 | 124.0 | -1.000 | 0.630 | **0.120** | 0.55 | 2750 | 3480 | 18.17 |
| 42 | **Mo** | Molybdenum | Grp 6, Per 5 | BCC | 3.147 | 10.280 | 34.0 | 65.0 | 141.0 | -1.000 | 0.460 | **0.120** | 1.30 | 2896 | 6290 | 15.14 |
| 43 | **Tc** | Technetium | Grp 7, Per 5 | HCP | 2.735 | 11.500 | 32.0 | 58.0 | 123.0 | -1.000 | 0.470 | **0.150** | 1.20 | 2430 | 4900 | 14.73 |
| 44 | **Ru** | Ruthenium | Grp 8, Per 5 | HCP | 2.706 | 12.450 | 34.0 | 60.0 | 128.0 | -1.000 | 0.470 | **0.160** | 1.30 | 2607 | 5970 | 15.24 |
| 45 | **Rh** | Rhodium | Grp 9, Per 5 | FCC | 3.803 | 12.410 | 33.0 | 51.0 | 121.0 | -1.000 | 0.420 | **0.150** | 1.30 | 2237 | 4700 | 12.95 |
| 46 | **Pd** | Palladium | Grp 10, Per 5 | FCC | 3.891 | 12.023 | 34.0 | 41.0 | 129.0 | -0.877 | 0.151 | **0.120** | 0.90 | 1828 | 3070 | 10.41 |
| 47 | **Ag** | Silver | Grp 11, Per 5 | FCC | 4.085 | 10.490 | 25.0 | 39.0 | 124.0 | -1.063 | 0.257 | **0.090** | 0.67 | 1235 | 3650 | 9.91 |
| 48 | **Cd** | Cadmium | Grp 12, Per 5 | HCP | 2.979 | 8.650 | 19.0 | 30.0 | 67.0 | -1.000 | 0.450 | **0.050** | 0.38 | 594 | 2310 | 7.62 |
| 49 | **In** | Indium | Grp 13, Per 5 | Tetragonal | 4.598 | 7.310 | 10.0 | 12.0 | 52.0 | -1.000 | 0.230 | **0.050** | 0.35 | 430 | 1215 | 2.80 |
| 50 | **Sn** | Tin | Grp 14, Per 5 | Tetragonal | 5.832 | 7.310 | 22.0 | 20.0 | 28.0 | -1.000 | 0.700 | **0.060** | 0.45 | 505 | 3320 | 4.66 |
| 51 | **Sb** | Antimony | Grp 15, Per 5 | Rhombohedral | 4.307 | 6.697 | 18.0 | 22.0 | 54.0 | -1.000 | 0.400 | **0.080** | 0.50 | 904 | 3420 | 5.13 |
| 52 | **Te** | Tellurium | Grp 16, Per 5 | Hexagonal | 4.457 | 6.240 | 15.0 | 20.0 | 52.0 | -1.000 | 0.380 | **0.070** | 0.45 | 723 | 2610 | 4.66 |
| 53 | **I** | Iodine | Grp 17, Per 5 | Orthorhombic | 7.264 | 4.933 | 11.0 | 16.0 | 49.0 | -1.000 | 0.330 | **0.050** | 0.30 | 387 | 1150 | 3.73 |
| 54 | **Xe** | Xenon | Grp 18, Per 5 | Gas | 0.000 | 0.006 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 161 | 180 | 9.32 |
| 55 | **Cs** | Cesium | Grp 1, Per 6 | BCC | 6.140 | 1.930 | 7.0 | 15.0 | 48.0 | -1.000 | 0.320 | **0.030** | 0.25 | 302 | 1000 | 3.50 |
| 56 | **Ba** | Barium | Grp 2, Per 6 | BCC | 5.020 | 3.510 | 11.0 | 22.0 | 55.0 | -1.000 | 0.400 | **0.060** | 0.45 | 1000 | 1620 | 5.13 |
| 57 | **La** | Lanthanum | Grp 3, Per 6 | HCP | 3.770 | 6.146 | 15.0 | 29.0 | 61.0 | -1.000 | 0.470 | **0.100** | 0.65 | 1193 | 2475 | 7.37 |
| 58 | **Ce** | Cerium | Grp 3, Per 6 | FCC | 5.161 | 6.770 | 14.0 | 28.0 | 60.0 | -1.000 | 0.460 | **0.100** | 0.65 | 1068 | 2480 | 7.11 |
| 59 | **Pr** | Praseodymium | Grp 3, Per 6 | HCP | 3.672 | 6.770 | 10.0 | 27.0 | 60.0 | -1.000 | 0.460 | **0.100** | 0.65 | 1208 | 2280 | 6.86 |
| 60 | **Nd** | Neodymium | Grp 3, Per 6 | HCP | 3.658 | 7.010 | 9.0 | 28.0 | 61.0 | -1.000 | 0.460 | **0.100** | 0.70 | 1297 | 2330 | 7.11 |
| 61 | **Pm** | Promethium | Grp 3, Per 6 | HCP | 3.650 | 7.260 | 13.0 | 30.0 | 65.0 | -1.000 | 0.470 | **0.100** | 0.70 | 1315 | 2350 | 7.62 |
| 62 | **Sm** | Samarium | Grp 3, Per 6 | Rhombohedral | 3.629 | 7.520 | 10.0 | 27.0 | 63.0 | -1.000 | 0.420 | **0.100** | 0.70 | 1345 | 2130 | 6.29 |
| 63 | **Eu** | Europium | Grp 3, Per 6 | BCC | 4.581 | 5.244 | 8.0 | 24.0 | 61.0 | -1.000 | 0.400 | **0.080** | 0.55 | 1099 | 1750 | 5.59 |
| 64 | **Gd** | Gadolinium | Grp 3, Per 6 | HCP | 3.636 | 7.901 | 14.0 | 35.0 | 71.0 | -1.000 | 0.490 | **0.120** | 0.80 | 1585 | 2680 | 8.89 |
| 65 | **Tb** | Terbium | Grp 3, Per 6 | HCP | 3.601 | 8.230 | 15.0 | 36.0 | 73.0 | -1.000 | 0.490 | **0.120** | 0.80 | 1629 | 2620 | 9.14 |
| 66 | **Dy** | Dysprosium | Grp 3, Per 6 | HCP | 3.593 | 8.551 | 15.0 | 34.0 | 74.0 | -1.000 | 0.460 | **0.120** | 0.80 | 1680 | 2710 | 8.64 |
| 67 | **Ho** | Holmium | Grp 3, Per 6 | HCP | 3.577 | 8.795 | 15.0 | 36.0 | 77.0 | -1.000 | 0.460 | **0.120** | 0.85 | 1734 | 2760 | 9.14 |
| 68 | **Er** | Erbium | Grp 3, Per 6 | HCP | 3.559 | 9.066 | 16.0 | 37.0 | 79.0 | -1.000 | 0.470 | **0.120** | 0.85 | 1802 | 2830 | 9.40 |
| 69 | **Tm** | Thulium | Grp 3, Per 6 | HCP | 3.537 | 9.321 | 16.0 | 36.0 | 81.0 | -1.000 | 0.440 | **0.120** | 0.85 | 1818 | 2880 | 9.14 |
| 70 | **Yb** | Ytterbium | Grp 3, Per 6 | FCC | 5.485 | 6.965 | 9.0 | 27.0 | 70.0 | -1.000 | 0.380 | **0.080** | 0.55 | 1097 | 1590 | 6.86 |
| 71 | **Lu** | Lutetium | Grp 3, Per 6 | HCP | 3.505 | 9.841 | 17.0 | 44.0 | 88.0 | -1.000 | 0.500 | **0.120** | 0.90 | 1925 | 2900 | 11.18 |
| 72 | **Hf** | Hafnium | Grp 4, Per 6 | HCP | 3.195 | 13.310 | 27.0 | 61.0 | 106.0 | -1.000 | 0.570 | **0.120** | 1.00 | 2506 | 3010 | 15.49 |
| 73 | **Ta** | Tantalum | Grp 5, Per 6 | BCC | 3.301 | 16.690 | 32.0 | 90.0 | 125.0 | -1.000 | 0.720 | **0.080** | 1.25 | 3290 | 3390 | 20.97 |
| 74 | **W** | Tungsten | Grp 6, Per 6 | BCC | 3.165 | 19.250 | 41.0 | 90.0 | 150.0 | -0.564 | 0.119 | **0.054** | 1.78 | 3695 | 5220 | 20.97 |
| 75 | **Re** | Rhenium | Grp 7, Per 6 | HCP | 2.761 | 21.020 | 44.0 | 60.0 | 69.0 | -1.000 | 0.870 | **0.150** | 1.40 | 3459 | 4700 | 15.24 |
| 76 | **Os** | Osmium | Grp 8, Per 6 | HCP | 2.734 | 22.590 | 46.0 | 69.0 | 111.0 | -1.000 | 0.620 | **0.160** | 1.40 | 3306 | 4940 | 17.53 |
| 77 | **Ir** | Iridium | Grp 9, Per 6 | FCC | 3.839 | 22.560 | 46.0 | 58.0 | 117.0 | -1.000 | 0.500 | **0.180** | 1.40 | 2739 | 4650 | 14.73 |
| 78 | **Pt** | Platinum | Grp 10, Per 6 | FCC | 3.924 | 21.450 | 34.0 | 44.0 | 123.0 | -1.122 | 0.112 | **0.060** | 1.35 | 2041 | 3260 | 11.18 |
| 79 | **Au** | Gold | Grp 11, Per 6 | FCC | 4.078 | 19.300 | 34.0 | 43.0 | 100.0 | -0.789 | 0.130 | **0.060** | 0.71 | 1337 | 3240 | 10.92 |
| 80 | **Hg** | Mercury | Grp 12, Per 6 | Rhombohedral | 3.465 | 13.534 | 14.0 | 20.0 | 71.0 | -1.000 | 0.280 | **0.030** | 0.20 | 234 | 1451 | 4.66 |
| 81 | **Tl** | Thallium | Grp 13, Per 6 | HCP | 3.457 | 11.850 | 16.0 | 24.0 | 77.0 | -1.000 | 0.320 | **0.040** | 0.35 | 577 | 1180 | 6.10 |
| 82 | **Pb** | Lead | Grp 14, Per 6 | FCC | 4.950 | 11.340 | 14.0 | 25.0 | 76.0 | -1.000 | 0.330 | **0.050** | 0.45 | 601 | 2160 | 6.35 |
| 83 | **Bi** | Bismuth | Grp 15, Per 6 | Rhombohedral | 4.546 | 9.780 | 13.0 | 23.0 | 74.0 | -1.000 | 0.310 | **0.050** | 0.40 | 545 | 2180 | 5.36 |
| 84 | **Po** | Polonium | Grp 16, Per 6 | Simple Cubic | 3.352 | 9.196 | 13.0 | 22.0 | 74.0 | -1.000 | 0.290 | **0.050** | 0.35 | 527 | 1600 | 5.13 |
| 85 | **At** | Astatine | Grp 17, Per 6 | Orthorhombic | 5.000 | 6.500 | 16.0 | 22.0 | 76.0 | -1.000 | 0.300 | **0.050** | 0.30 | 575 | 1200 | 5.13 |
| 87 | **Fr** | Francium | Grp 1, Per 7 | BCC | 6.500 | 2.480 | 21.0 | 34.0 | 87.0 | -1.000 | 0.390 | **0.030** | 0.20 | 300 | 900 | 7.92 |
| 88 | **Ra** | Radium | Grp 2, Per 7 | BCC | 5.150 | 5.500 | 14.0 | 24.0 | 78.0 | -1.000 | 0.310 | **0.050** | 0.40 | 973 | 1400 | 5.59 |
| 89 | **Ac** | Actinium | Grp 3, Per 7 | FCC | 5.315 | 10.070 | 24.0 | 33.0 | 90.0 | -1.000 | 0.370 | **0.100** | 0.70 | 1323 | 2200 | 8.38 |
| 90 | **Th** | Thorium | Grp 3, Per 7 | FCC | 5.084 | 11.720 | 35.0 | 44.0 | 106.0 | -1.000 | 0.420 | **0.120** | 1.00 | 2023 | 2490 | 11.18 |
| 91 | **Pa** | Protactinium | Grp 3, Per 7 | Tetragonal | 3.925 | 15.370 | 33.0 | 43.0 | 103.0 | -1.000 | 0.420 | **0.150** | 1.05 | 1841 | 2600 | 10.02 |
| 92 | **U** | Uranium | Grp 3, Per 7 | Orthorhombic | 2.854 | 19.050 | 36.0 | 39.0 | 100.0 | -1.000 | 0.390 | **0.200** | 1.10 | 1405 | 3155 | 9.09 |

---

## Physical Notes on Key Parameters

### 1. Interstitial Migration Barrier ($E_m = E_m^i$)
- In metals, self-interstitial atoms (SIAs) typically form either $\langle 110 \rangle$ split dumbbells (BCC Fe) or $\langle 111 \rangle$ crowdions (BCC W, Mo, Ta, V, Nb), or $\langle 100 \rangle$ split dumbbells (FCC Cu, Ni, Al).
- Because crowdions and dumbbells possess one-dimensional or two-dimensional low-energy migration channels, their migration activation energies are remarkably low ($0.05\text{ to }0.35\text{ eV}$), enabling rapid Stage I recovery at cryogenic temperatures ($15-120\text{ K}$).
- In semiconductors (Si, Ge) and diamond, covalent bond breaking requires higher migration barriers ($0.2\text{ to }1.4\text{ eV}$).

### 2. Threshold Displacement Energies ($E_{d,min}$ vs. $E_{d,avg}$ vs. $E_{d,eff}$)
- **$E_{d,min}$:** The absolute minimum kinetic energy required to create a stable, non-recombining Frenkel pair along the crystallographic soft direction (e.g., $\langle 100 \rangle$ in Fe, $\langle 110 \rangle$ in Cu).
- **$E_{d,avg}$:** The solid-angle averaged threshold displacement energy across all $4\pi$ steradians, traditionally used in ASTM standards and Kinchin-Pease / NRT dpa models.
- **$E_{d,eff}$:** The effective threshold displacement energy determined from low-temperature resistivity recovery experiments in reactor neutron/electron irradiation, capturing in-cascade athermal recombination.

### 3. Athermal Recombination Corrected dpa (arc-dpa)
- Standard NRT-dpa overestimates surviving defects in high-energy cascades because it ignores thermal spike in-cascade recombination.
- The arc-dpa defect generation efficiency is modeled as:
  $$\xi(T_{dam}) = \frac{1 - c_{arcdpa}}{(2 E_d / 0.8)^{b_{arcdpa}}} \cdot T_{dam}^{b_{arcdpa}} + c_{arcdpa}$$
  where $b_{arcdpa}$ is the power-law slope (typically $\sim -0.56$ for refractory metals and $-1.0$ general default) and $c_{arcdpa}$ is the asymptotic high-energy defect survival fraction.


### 4. Replacement Collision Sequence (RCS) & Ballistic Glide Parameters ($\Delta R_{\text{glide}}$ & $k_i^{\text{1D}}$)
- The primary ballistic glide parameter $\Delta R_{\text{glide}}$ defines the mode $x_0(1)$ of single crowdion penetration in the size-dependent shifted log-normal discrete shell distribution ($\Delta r_{\text{bin}} = d_{\text{NN}}$):
  $$\ln x_0(n) = \ln(\Delta R_{\text{glide}}) - \frac{n-1}{5}\ln\left(\frac{\Delta R_{\text{glide}}}{a_0}\right), \qquad k_i^{\text{1D}} = \frac{\Delta R_{\text{glide}}}{a_0} \cdot \frac{E_{m,1\text{D}}}{E_{d,\min}}$$
- Molecular dynamics directional shooting calibrations across 9 primary metals yield the following benchmark parameters:

| Element | Struct | $a_0$ (\AA) | $E_{d,\min}$ (eV) | $E_{d,\text{avg}}$ (eV) | $E_{m,1\text{D}}$ (eV) | $\Delta R_{\text{glide}}$ (\AA) [Primary] | $k_i^{\text{1D}}$ [Auxiliary] | Peak $L_{\text{sep}}^{\text{WS}}$ (\AA) | Peak Direction |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** | BCC | 2.866 | 17.0 | 40.0 | 0.040 | **6.05** | `0.0050` | 31.83 | $\langle 111 \rangle$ ($\theta = 54.74^\circ$) |
| **Mo** | BCC | 3.147 | 34.0 | 65.0 | 0.020 | **7.94** | `0.0015` | 27.17 | $\langle 111 \rangle$ ($\theta = 52.50^\circ$) |
| **Ta** | BCC | 3.301 | 32.0 | 90.0 | 0.020 | **8.58** | `0.0016` | 57.29 | $\langle 111 \rangle$ ($\theta = 57.50^\circ$) |
| **V** | BCC | 3.027 | 26.0 | 57.0 | 0.030 | **3.90** | `0.0015` | 19.85 | $[100]$ / $\langle 111 \rangle$ |
| **W** | BCC | 3.165 | 41.0 | 90.0 | 0.020 | **15.05** | `0.0023` | 63.02 | $\langle 111 \rangle$ ($\theta = 60.00^\circ$) |
| **Cu** | FCC | 3.615 | 20.0 | 30.0 | 0.120 | **5.46** | `0.0091` | 18.33 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |
| **Pt** | FCC | 3.924 | 34.0 | 44.0 | 0.060 | **5.23** | `0.0024` | 14.20 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |
| **Ni** | FCC | 3.524 | 23.0 | 33.0 | 0.150 | **5.44** | `0.0101` | 15.46 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |
| **Au** | FCC | 4.078 | 34.0 | 43.0 | 0.060 | **6.25** | `0.0027` | 20.27 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |

- Detailed individual directional curves, Wigner-Seitz displacement profiles, and raw dump files are curated in `KiCalculation/rcs_data/`.
