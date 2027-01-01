# Comprehensive Element Properties & Radiation Damage Library

This library compiles the built-in elemental, crystallographic, radiation damage threshold, point-defect migration, stacking fault, elastic, thermal, liquid-viscosity, and helium-kinetics parameters used by `MaterialDatabase` (`src/core/MaterialDatabase.cpp`, `src/core/elements_database.json`, and `elements_db.py`) across **91 elements** ($Z=1\text{--}85, 87\text{--}92$; radioactive noble gas $Z=86$ Rn is omitted).

## References & Audited Data Sources
1. **Threshold Displacement Energies ($E_{d,\min}, E_{d,\text{avg}}, E_{d,\text{eff}}$) & arc-dpa Parameters ($b_{\text{arc}}, c_{\text{arc}}$):**
   - **Primary Reference:** A.Yu. Konobeyev, U. Fischer, P.E. Korovin, S.P. Simakov, *"Evaluation of effective threshold displacement energies and other data required for the calculation of advanced atomic displacement cross-sections"*, **Nuclear Energy and Technology** 3 (2017) 169–175 (Tables 2, 4, 6, 7, 8, and 10). The 8 MD-evaluated metals (Fe, Ni, Cu, Pd, Ag, W, Pt, Au) follow Konobeyev (2017) Table 8 (`NEA/NSC/DOC(2015)9`) self-consistently paired with Konobeyev $E_{d,\text{avg}}$ (noting Nordlund et al., *Nat. Commun.* 9, 1084, 2018 Table 1 fits Cu at $E_d=33\text{ eV}$ and W at $E_d=70\text{ eV}$); non-MD solids use $b_{\text{arc}} = -1.0$ per Konobeyev Table 10.
   - **Silicon ($Z=14$) calibrated override:** $E_{d,\min} = 12.5\text{ eV}$ matches Holmström et al., *Phys. Rev. B* 78, 045202 (2008) and Konobeyev Table 2 ($13\pm 3\text{ eV}$); $E_{d,\text{avg}} = 20.0\text{ eV}$, $E_{d,\text{eff}} = 40.0\text{ eV}$, and $(b_{\text{arc}}, c_{\text{arc}}) = (-0.50, 0.97)$ are internally calibrated to the 121-point $T_d$ displacement tensor and low-energy amorphization benchmarks (versus full-$4\pi$ averages of $36\text{--}37\text{ eV}$ in Holmström 2008 / Konobeyev Table 4).
2. **Point-Defect Formation, Migration Barriers ($E_f^V, E_m^i, E_m^v$) & Frenkel-Pair Resistivity ($\rho_F$):**
   - P. Jung, P. Ehrhart, H. Schultz & H. Ullmaier (eds.), *Atomic Defects in Metals*, **Landolt-Börnstein** New Series Group III, Vol. 25, Springer (1991) (§1.7.1 Table 4–5, §2.2 Table 0, §2.3–2.4, §3.3 Table 7–14); W.G. Wolfer, *Comprehensive Nuclear Materials*, Vol. 1, Ch. 1.01, Elsevier (2012/2020) (Tables 1, 2, 8).
   - Targeted DFT/experimental benchmarks: C.-C. Fu & F. Willaime, *Phys. Rev. B* 72, 064117 (2005) (Fe); L. Scotti, Univ. of Birmingham PhD Thesis (2016) (Ti $E_f^V = 1.97\text{ eV}$, $E_m^v = 0.41\text{--}0.49\text{ eV}$); D.R. Mason et al., *Phys. Rev. Materials* 5, 125407 (2021) (W $\rho_F = 27.0\;\mu\Omega\cdot\text{cm/at\%}$); J.C.A. Prentice et al. (2017) (Diamond C).
3. **Stacking Fault Energies ($\gamma_{\text{SFE}}$):**
   - FCC intrinsic SFE: Su et al., *J. Appl. Phys.* 126 (2019) Table III (Ni, Pd, Pt, Rh); Jin et al., *Scr. Mater.* 64, 605 (2011) Table 1 (Pb); Ag/Au/Cu/Al/Ir benchmarks.
   - HCP $I_1$ basal SFE: Hu & Yang, *Acta Mater.* 61, 1136 (2013) Table 3 (Be $I_1=240$, Hf $I_1=190\text{ mJ/m}^2$); Yin, Wu & Curtin, *Acta Mater.* 123, 223 (2017) (Zn $I_1=48\text{ mJ/m}^2$); Benoit et al. (2012) & Clouet et al. (2015) (Ti/Zr); Korner & Karnthaler (1983) (Co).
   - Diamond-cubic $\{111\}$ SFE: Gottschalk et al. (1978) & Bartók et al., *Phys. Rev. X* 8, 041048 (2018).
4. **Crystallography, Thermodynamics, Sound Speeds, Elastic Constants & Liquid-Metal Viscosities:**
   - *CRC Handbook of Chemistry and Physics*, 85th Ed. (2004–2005) & 97th Ed. (2016) (ITS-90 melting points $T_m$, bulk longitudinal sound speeds $v_l = C_s$ [Sec. 14, p. 14-41], 298 K single-crystal $C_{ij}$ [Sec. 12], 300 K thermal diffusivities $D_{\text{th}}$ [Sec. 12], liquid Ni viscosity [Sec. 6, p. 6-192], Si fusion latent heat $0.520\text{ eV/atom}$).
   - Liquid-metal viscosities: Assael et al., *J. Phys. Chem. Ref. Data* 35 (2006) (Fe); Ishikawa et al., *J. Chem. Thermodyn.* (2013) & Paradis et al., *J. Appl. Phys.* 97, 106101 (2005) (W).
   - Amorphous Si thermal diffusivity & radiation viscosity: Cahill et al., *Phys. Rev. B* 50, 6077 (1994); Zink et al., *Phys. Rev. Lett.* 96, 055902 (2006); Braun et al., *Phys. Rev. B* 93, 140201(R) (2016); Vauth & Mayr, *Phys. Rev. B* 75, 224107 (2007); George et al., *J. Appl. Phys.* 108, 014310 (2010); Volkert, *J. Appl. Phys.* 70, 3521 (1991).
5. **Helium Kinetics & Surface Energies:**
   - Si: van Wieringen & Warmoltz, *Physica* 22, 849 (1956); Estreicher et al., *Phys. Rev. B* 55, 5037 (1997); Tran et al., *Sci. Data* 3, 160080 (2016).
   - W: Becquart & Domain, *PRL* 97, 196402 (2006) / *NIMB* 255, 23 (2007) / *JNM* 385, 223 (2009); Boisse et al. (2014); Perez et al. (2014); Hu et al. (2014a, 2015); Yang et al., *JAP* 123, 225104 (2018); Zhou et al., *NIMB* 267, 3189 (2009).
   - Fe: Fu & Willaime, *PRB* 72, 064117 (2005); Gao et al., *JNM* 418, 115 (2011); Deng et al., *JNM* 442, S667 (2013).
   - Cu: González & Iglesias, *J. Mater. Sci.* 49, 8127 (2014); González et al., *MSMSE* 22, 035019 (2014); Li et al., *NIMB* 463, 30 (2020).
   - Ni: *Landolt-Börnstein* III/25 §3.3 Table 11 (`83 W 1`, Wilson et al.) & Adams & Wolfer, *JNM* 158, 25 (1988).
   - Ti: Y.-l. Wang et al., *J. Nucl. Mater.* 402, 55 (2010); Kuksin et al., *Phys. Solid State* 55, 367 (2013); Y. Lu et al., `arXiv:1306.1903` (2013); Bachurin et al., *J. Nucl. Mater.* 606, 155646 (2025).
   - Surface energies: Tyson & Miller, *Surf. Sci.* 62, 267 (1977) (0 K values for W/Fe/Cu/Ti; $0.5\,T_m$ value for Ni per Wolfer Table 2).
6. **Replacement Collision Sequence (RCS) Acoustic Blast Splitting Threshold (Internal Geometric Derivation):**
   $$\mu = N_{\text{blast}} \cdot E_{d,\text{avg}}$$
   Derived from the spatial reach of replacement collision sequences ($L_{\text{RCS}} = 3.5\,d_{\text{NN}}$, 3 replacement hops + 0.5 initiation saddle / crowdion offset along close-packed rows):
   - **BCC metals:** $N_{\text{blast}} = \sqrt{3}\pi (3.5)^3 \approx 233$ atoms.
   - **FCC & HCP metals:** $N_{\text{blast}} = \frac{4\sqrt{2}\pi}{3} (3.5)^3 \approx 254$ atoms (reflecting identical close-packing factor $\eta \approx 74.05\%$).
   - **Silicon ($Z=14$):** Overridden to $\mu = 2.00\text{ keV}$ for covalent cascade sub-fragmentation.

---

## 1. Complete 91-Element Properties Table (`Z = 1..85, 87..92`)

> **Notes:** (1) He ($Z=2$) does not solidify at 1 atm; $T_m = 0.95\text{ K}$ denotes the pressurized melting point at $2.5\text{ MPa}$ (CRC 85th Ed., p. 4-121). (2) C ($Z=6$), Si ($Z=14$), and Ge ($Z=32$) all use `LatticeType::DIAMOND`. (3) $C_s$ denotes bulk longitudinal sound speed $v_l$ (CRC 85th Ed., p. 14-41; Fe $5950$, Mg $5770$, Ni $6040\text{ m/s}$). (4) Gas entries ($Z=1,2,7,8,9,10,17,18,36,54$) carry placeholder irradiation parameters ($E_d=25/40/50\text{ eV}, c_{\text{arc}}=0.30$).

| $Z$ | Sym | Element Name | Group / Period | Crystal Struct | Lattice $a_0$ (\AA) | Density $\rho$ ($\text{g/cm}^3$) | $E_{d,\min}$ (eV) | $E_{d,\text{avg}}$ (eV) | $E_{d,\text{eff}}$ (eV) | $b_{\text{arc}}$ | $c_{\text{arc}}$ | $E_m^i$ (eV) | $E_m^v$ (eV) | $T_m$ (K) | $C_s$ (m/s) | Blast $\mu$ (keV) |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **H** | Hydrogen | Grp 1, Per 1 | Gas | 0.000 | 0.000 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 14 | 1270 | 9.32 |
| 2 | **He** | Helium | Grp 18, Per 1 | Gas | 0.000 | 0.000 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 0.95 | 970 | 9.32 |
| 3 | **Li** | Lithium | Grp 1, Per 2 | BCC | 3.510 | 0.534 | 9.0 | 19.0 | 56.0 | -1.000 | 0.340 | **0.040** | 0.40 | 453.7 | 6000 | 4.43 |
| 4 | **Be** | Beryllium | Grp 2, Per 2 | HCP | 2.286 | 1.848 | 15.0 | 31.0 | 68.0 | -1.000 | 0.460 | **0.180** | 0.85 | 1560 | 12890 | 7.87 |
| 5 | **B** | Boron | Grp 13, Per 2 | Rhombohedral | 5.060 | 2.340 | 19.0 | 46.0 | 79.0 | -1.000 | 0.580 | **0.300** | 1.20 | 2349 | 16200 | 10.72 |
| 6 | **C** | Carbon | Grp 14, Per 2 | Diamond | 3.567 | 3.515 | 25.0 | 69.0 | 97.0 | -1.000 | 0.710 | **1.400** | 1.80 | 3823 | 18350 | 16.08 |
| 7 | **N** | Nitrogen | Grp 15, Per 2 | Gas | 0.000 | 0.001 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 63.2 | 350 | 9.32 |
| 8 | **O** | Oxygen | Grp 16, Per 2 | Gas | 0.000 | 0.001 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 54.4 | 330 | 9.32 |
| 9 | **F** | Fluorine | Grp 17, Per 2 | Gas | 0.000 | 0.002 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 53.5 | 310 | 9.32 |
| 10 | **Ne** | Neon | Grp 18, Per 2 | Gas | 0.000 | 0.001 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 24.6 | 430 | 9.32 |
| 11 | **Na** | Sodium | Grp 1, Per 3 | BCC | 4.291 | 0.968 | 7.0 | 17.0 | 54.0 | -1.000 | 0.320 | **0.030** | 0.35 | 371 | 3200 | 3.96 |
| 12 | **Mg** | Magnesium | Grp 2, Per 3 | HCP | 3.209 | 1.738 | 10.0 | 20.0 | 45.0 | -1.000 | 0.440 | **0.029** | 0.52 | 923 | 5770 | 5.08 |
| 13 | **Al** | Aluminum | Grp 13, Per 3 | FCC | 4.049 | 2.700 | 16.0 | 27.0 | 61.0 | -1.000 | 0.440 | **0.110** | 0.61 | 933.5 | 6420 | 6.86 |
| 14 | **Si** | Silicon | Grp 14, Per 3 | Diamond | 5.431 | 2.329 | 12.5 | 20.0 | 40.0 | -0.500 | 0.970 | **0.900** | 0.45 | 1687 | 8430 | 2.00 |
| 15 | **P** | Phosphorus | Grp 15, Per 3 | Orthorhombic | 3.314 | 1.823 | 10.0 | 20.0 | 58.0 | -1.000 | 0.360 | **0.150** | 0.60 | 317.3 | 2400 | 4.66 |
| 16 | **S** | Sulfur | Grp 16, Per 3 | Orthorhombic | 10.460 | 2.070 | 10.0 | 20.0 | 56.0 | -1.000 | 0.360 | **0.150** | 0.60 | 388.4 | 2200 | 4.66 |
| 17 | **Cl** | Chlorine | Grp 17, Per 3 | Gas | 0.000 | 0.003 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 171.6 | 200 | 9.32 |
| 18 | **Ar** | Argon | Grp 18, Per 3 | Gas | 0.000 | 0.002 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 83.8 | 320 | 9.32 |
| 19 | **K** | Potassium | Grp 1, Per 4 | BCC | 5.328 | 0.862 | 7.0 | 16.0 | 49.0 | -1.000 | 0.330 | **0.030** | 0.30 | 336.5 | 2000 | 3.73 |
| 20 | **Ca** | Calcium | Grp 2, Per 4 | FCC | 5.588 | 1.550 | 10.0 | 23.0 | 55.0 | -1.000 | 0.410 | **0.080** | 0.55 | 1115 | 3810 | 5.84 |
| 21 | **Sc** | Scandium | Grp 3, Per 4 | HCP | 3.309 | 2.985 | 14.0 | 33.0 | 62.0 | -1.000 | 0.530 | **0.120** | 0.80 | 1814 | 6100 | 8.38 |
| 22 | **Ti** | Titanium | Grp 4, Per 4 | HCP | 2.951 | 4.506 | 19.0 | 30.0 | 36.0 | -0.560 | 0.243 | **0.150** | 0.48 | 1941 | 6070 | 7.62 |
| 23 | **V** | Vanadium | Grp 5, Per 4 | BCC | 3.027 | 6.110 | 26.0 | 57.0 | 111.0 | -1.000 | 0.510 | **0.030** | 0.50 | 2183 | 4560 | 13.28 |
| 24 | **Cr** | Chromium | Grp 6, Per 4 | BCC | 2.884 | 7.190 | 28.0 | 40.0 | 109.0 | -1.000 | 0.370 | **0.120** | 0.95 | 2180 | 5940 | 9.32 |
| 25 | **Mn** | Manganese | Grp 7, Per 4 | BCC | 8.913 | 7.210 | 18.0 | 33.0 | 100.0 | -1.000 | 0.330 | **0.150** | 0.85 | 1519 | 5150 | 7.69 |
| 26 | **Fe** | Iron | Grp 8, Per 4 | BCC | 2.866 | 7.874 | 17.0 | 40.0 | 129.0 | -0.568 | 0.286 | **0.340** | 0.67 | 1811 | 5950 | 9.32 |
| 27 | **Co** | Cobalt | Grp 9, Per 4 | HCP | 2.507 | 8.900 | 22.0 | 36.0 | 138.0 | -1.000 | 0.260 | **0.120** | 0.72 | 1768 | 4720 | 9.14 |
| 28 | **Ni** | Nickel | Grp 10, Per 4 | FCC | 3.524 | 8.908 | 23.0 | 33.0 | 142.0 | -1.007 | 0.227 | **0.150** | 1.08 | 1728 | 6040 | 8.38 |
| 29 | **Cu** | Copper | Grp 11, Per 4 | FCC | 3.615 | 8.960 | 20.0 | 30.0 | 99.0 | -0.548 | 0.118 | **0.120** | 0.71 | 1358 | 4760 | 7.62 |
| 30 | **Zn** | Zinc | Grp 12, Per 4 | HCP | 2.665 | 7.140 | 14.0 | 29.0 | 79.0 | -1.000 | 0.370 | **0.015** | 0.45 | 692.7 | 4210 | 7.37 |
| 31 | **Ga** | Gallium | Grp 13, Per 4 | Orthorhombic | 4.519 | 5.910 | 12.0 | 23.0 | 70.0 | -1.000 | 0.330 | **0.080** | 0.45 | 302.9 | 2740 | 5.36 |
| 32 | **Ge** | Germanium | Grp 14, Per 4 | Diamond | 5.658 | 5.323 | 15.0 | 35.0 | 80.0 | -1.000 | 0.430 | **0.150** | 0.40 | 1211.4 | 5400 | 8.15 |
| 33 | **As** | Arsenic | Grp 15, Per 4 | Rhombohedral | 3.760 | 5.776 | 15.0 | 31.0 | 76.0 | -1.000 | 0.400 | **0.120** | 0.60 | 1090 | 2800 | 7.22 |
| 34 | **Se** | Selenium | Grp 16, Per 4 | Hexagonal | 4.366 | 4.819 | 12.0 | 23.0 | 66.0 | -1.000 | 0.350 | **0.100** | 0.50 | 494 | 2100 | 5.36 |
| 35 | **Br** | Bromine | Grp 17, Per 4 | Orthorhombic | 6.670 | 3.120 | 9.0 | 19.0 | 60.0 | -1.000 | 0.310 | **0.050** | 0.30 | 265.8 | 1100 | 4.43 |
| 36 | **Kr** | Krypton | Grp 18, Per 4 | Gas | 0.000 | 0.004 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 115.8 | 220 | 9.32 |
| 37 | **Rb** | Rubidium | Grp 1, Per 5 | BCC | 5.585 | 1.532 | 7.0 | 17.0 | 56.0 | -1.000 | 0.310 | **0.030** | 0.25 | 312.5 | 1300 | 3.96 |
| 38 | **Sr** | Strontium | Grp 2, Per 5 | FCC | 6.085 | 2.640 | 10.0 | 24.0 | 63.0 | -1.000 | 0.380 | **0.070** | 0.50 | 1050 | 3000 | 6.10 |
| 39 | **Y** | Yttrium | Grp 3, Per 5 | HCP | 3.648 | 4.472 | 15.0 | 36.0 | 71.0 | -1.000 | 0.500 | **0.120** | 0.85 | 1799 | 4100 | 9.14 |
| 40 | **Zr** | Zirconium | Grp 4, Per 5 | HCP | 3.232 | 6.520 | 22.0 | 40.0 | 57.0 | -1.000 | 0.700 | **0.260** | 0.58 | 2128 | 4650 | 10.16 |
| 41 | **Nb** | Niobium | Grp 5, Per 5 | BCC | 3.300 | 8.570 | 32.0 | 78.0 | 124.0 | -1.000 | 0.630 | **0.020** | 0.55 | 2750 | 3480 | 18.17 |
| 42 | **Mo** | Molybdenum | Grp 6, Per 5 | BCC | 3.147 | 10.280 | 34.0 | 65.0 | 141.0 | -1.000 | 0.460 | **0.083** | 1.30 | 2896 | 6290 | 15.14 |
| 43 | **Tc** | Technetium | Grp 7, Per 5 | HCP | 2.735 | 11.500 | 32.0 | 58.0 | 123.0 | -1.000 | 0.470 | **0.150** | 1.20 | 2430 | 4900 | 14.73 |
| 44 | **Ru** | Ruthenium | Grp 8, Per 5 | HCP | 2.706 | 12.450 | 34.0 | 60.0 | 128.0 | -1.000 | 0.470 | **0.160** | 1.30 | 2607 | 5970 | 15.24 |
| 45 | **Rh** | Rhodium | Grp 9, Per 5 | FCC | 3.803 | 12.410 | 33.0 | 51.0 | 121.0 | -1.000 | 0.420 | **0.150** | 1.30 | 2237 | 4700 | 12.95 |
| 46 | **Pd** | Palladium | Grp 10, Per 5 | FCC | 3.891 | 12.023 | 34.0 | 41.0 | 129.0 | -0.877 | 0.151 | **0.120** | 0.90 | 1828 | 3070 | 10.41 |
| 47 | **Ag** | Silver | Grp 11, Per 5 | FCC | 4.085 | 10.490 | 25.0 | 39.0 | 124.0 | -1.063 | 0.257 | **0.090** | 0.67 | 1234.9 | 3650 | 9.91 |
| 48 | **Cd** | Cadmium | Grp 12, Per 5 | HCP | 2.979 | 8.650 | 19.0 | 30.0 | 67.0 | -1.000 | 0.450 | **0.050** | 0.38 | 594.2 | 2310 | 7.62 |
| 49 | **In** | Indium | Grp 13, Per 5 | Tetragonal | 4.598 | 7.310 | 10.0 | 12.0 | 52.0 | -1.000 | 0.230 | **0.050** | 0.35 | 429.8 | 1215 | 2.80 |
| 50 | **Sn** | Tin | Grp 14, Per 5 | Tetragonal | 5.832 | 7.310 | 22.0 | 20.0 | 28.0 | -1.000 | 0.700 | **0.060** | 0.45 | 505.1 | 3320 | 4.66 |
| 51 | **Sb** | Antimony | Grp 15, Per 5 | Rhombohedral | 4.307 | 6.697 | 18.0 | 22.0 | 54.0 | -1.000 | 0.400 | **0.080** | 0.50 | 903.8 | 3420 | 5.13 |
| 52 | **Te** | Tellurium | Grp 16, Per 5 | Hexagonal | 4.457 | 6.240 | 15.0 | 20.0 | 52.0 | -1.000 | 0.380 | **0.070** | 0.45 | 722.7 | 2610 | 4.66 |
| 53 | **I** | Iodine | Grp 17, Per 5 | Orthorhombic | 7.264 | 4.933 | 11.0 | 16.0 | 49.0 | -1.000 | 0.330 | **0.050** | 0.30 | 386.9 | 1150 | 3.73 |
| 54 | **Xe** | Xenon | Grp 18, Per 5 | Gas | 0.000 | 0.006 | 25.0 | 40.0 | 50.0 | -1.000 | 0.300 | **0.000** | 0.00 | 161.4 | 180 | 9.32 |
| 55 | **Cs** | Cesium | Grp 1, Per 6 | BCC | 6.140 | 1.930 | 7.0 | 15.0 | 48.0 | -1.000 | 0.320 | **0.030** | 0.25 | 301.6 | 1000 | 3.50 |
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
| 67 | **Ho** | Holmium | Grp 3, Per 6 | HCP | 3.577 | 8.795 | 15.0 | 36.0 | 77.0 | -1.000 | 0.460 | **0.120** | 0.85 | 1747.2 | 2760 | 9.14 |
| 68 | **Er** | Erbium | Grp 3, Per 6 | HCP | 3.559 | 9.066 | 16.0 | 37.0 | 79.0 | -1.000 | 0.470 | **0.120** | 0.85 | 1802 | 2830 | 9.40 |
| 69 | **Tm** | Thulium | Grp 3, Per 6 | HCP | 3.537 | 9.321 | 16.0 | 36.0 | 81.0 | -1.000 | 0.440 | **0.120** | 0.85 | 1818 | 2880 | 9.14 |
| 70 | **Yb** | Ytterbium | Grp 3, Per 6 | FCC | 5.485 | 6.965 | 9.0 | 27.0 | 70.0 | -1.000 | 0.380 | **0.080** | 0.55 | 1097 | 1590 | 6.86 |
| 71 | **Lu** | Lutetium | Grp 3, Per 6 | HCP | 3.505 | 9.841 | 17.0 | 44.0 | 88.0 | -1.000 | 0.500 | **0.120** | 0.90 | 1936.2 | 2900 | 11.18 |
| 72 | **Hf** | Hafnium | Grp 4, Per 6 | HCP | 3.195 | 13.310 | 27.0 | 61.0 | 106.0 | -1.000 | 0.570 | **0.120** | 1.00 | 2506 | 3010 | 15.49 |
| 73 | **Ta** | Tantalum | Grp 5, Per 6 | BCC | 3.301 | 16.690 | 32.0 | 90.0 | 125.0 | -1.000 | 0.720 | **0.020** | 0.70 | 3290 | 3390 | 20.97 |
| 74 | **W** | Tungsten | Grp 6, Per 6 | BCC | 3.165 | 19.250 | 41.0 | 90.0 | 150.0 | -0.564 | 0.119 | **0.054** | 1.78 | 3695 | 5220 | 20.97 |
| 75 | **Re** | Rhenium | Grp 7, Per 6 | HCP | 2.761 | 21.020 | 44.0 | 60.0 | 69.0 | -1.000 | 0.870 | **0.150** | 2.20 | 3459 | 4700 | 15.24 |
| 76 | **Os** | Osmium | Grp 8, Per 6 | HCP | 2.734 | 22.590 | 46.0 | 69.0 | 111.0 | -1.000 | 0.620 | **0.160** | 1.40 | 3306 | 4940 | 17.53 |
| 77 | **Ir** | Iridium | Grp 9, Per 6 | FCC | 3.839 | 22.560 | 46.0 | 58.0 | 117.0 | -1.000 | 0.500 | **0.180** | 1.40 | 2719.2 | 4650 | 14.73 |
| 78 | **Pt** | Platinum | Grp 10, Per 6 | FCC | 3.924 | 21.450 | 34.0 | 44.0 | 123.0 | -1.122 | 0.112 | **0.060** | 1.35 | 2041.4 | 3260 | 11.18 |
| 79 | **Au** | Gold | Grp 11, Per 6 | FCC | 4.078 | 19.300 | 34.0 | 43.0 | 100.0 | -0.789 | 0.130 | **0.010** | 0.71 | 1337.3 | 3240 | 10.92 |
| 80 | **Hg** | Mercury | Grp 12, Per 6 | Rhombohedral | 3.465 | 13.534 | 14.0 | 20.0 | 71.0 | -1.000 | 0.280 | **0.030** | 0.20 | 234.3 | 1451 | 4.66 |
| 81 | **Tl** | Thallium | Grp 13, Per 6 | HCP | 3.457 | 11.850 | 16.0 | 24.0 | 77.0 | -1.000 | 0.320 | **0.040** | 0.35 | 577 | 1180 | 6.10 |
| 82 | **Pb** | Lead | Grp 14, Per 6 | FCC | 4.950 | 11.340 | 14.0 | 25.0 | 76.0 | -1.000 | 0.330 | **0.010** | 0.45 | 600.6 | 2160 | 6.35 |
| 83 | **Bi** | Bismuth | Grp 15, Per 6 | Rhombohedral | 4.546 | 9.780 | 13.0 | 23.0 | 74.0 | -1.000 | 0.310 | **0.050** | 0.40 | 544.7 | 2180 | 5.36 |
| 84 | **Po** | Polonium | Grp 16, Per 6 | Simple Cubic | 3.352 | 9.196 | 13.0 | 22.0 | 74.0 | -1.000 | 0.290 | **0.050** | 0.35 | 527 | 1600 | 5.13 |
| 85 | **At** | Astatine | Grp 17, Per 6 | Orthorhombic | 5.000 | 6.500 | 16.0 | 22.0 | 76.0 | -1.000 | 0.300 | **0.050** | 0.30 | 575 | 1200 | 5.13 |
| 87 | **Fr** | Francium | Grp 1, Per 7 | BCC | 6.500 | 2.480 | 21.0 | 34.0 | 87.0 | -1.000 | 0.390 | **0.030** | 0.20 | 300 | 900 | 7.92 |
| 88 | **Ra** | Radium | Grp 2, Per 7 | BCC | 5.150 | 5.500 | 14.0 | 24.0 | 78.0 | -1.000 | 0.310 | **0.050** | 0.40 | 973 | 1400 | 5.59 |
| 89 | **Ac** | Actinium | Grp 3, Per 7 | FCC | 5.315 | 10.070 | 24.0 | 33.0 | 90.0 | -1.000 | 0.370 | **0.100** | 0.70 | 1323 | 2200 | 8.38 |
| 90 | **Th** | Thorium | Grp 3, Per 7 | FCC | 5.084 | 11.720 | 35.0 | 44.0 | 106.0 | -1.000 | 0.420 | **0.120** | 1.00 | 2023 | 2490 | 11.18 |
| 91 | **Pa** | Protactinium | Grp 3, Per 7 | Tetragonal | 3.925 | 15.370 | 33.0 | 43.0 | 103.0 | -1.000 | 0.420 | **0.150** | 1.05 | 1841 | 2600 | 10.02 |
| 92 | **U** | Uranium | Grp 3, Per 7 | Orthorhombic | 2.854 | 19.050 | 36.0 | 39.0 | 100.0 | -1.000 | 0.390 | **0.200** | 1.10 | 1405.3 | 3155 | 9.09 |

---

## 2. Specialized Point-Defect, Stacking-Fault & Resistivity Tables (`MaterialDatabase.cpp`)

| Element ($Z$) | Struct | $\gamma_{\text{SFE}}$ ($\text{mJ/m}^2$) | $E_f^V$ (eV) | $\rho_F$ ($\mu\Omega\cdot\text{cm/at\%}$) | Primary Audit Basis |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Be (4)** | HCP | 240.0 ($I_1$) | 1.06 | 20.0 | Hu & Yang 2013 ($I_1=240$, $I_2=557\text{--}560$); *LB* III/25 |
| **C (6)** | Diamond | 280.0 | 7.18 | — | Prentice 2017 static LDA $7.176\text{ eV}$ (300 K anharm. $8.17\text{ eV}$) |
| **Mg (12)** | HCP | 18.0 ($I_1$) | 0.79 | 2.0 | *LB* III/25 Table 5 (`82 E 1`: $\rho_F=2$); Wolfer Table 2 |
| **Al (13)** | FCC | 166.0 | 0.67 | 4.0 | *LB* III/25 §1.7.1 & §2.2 |
| **Si (14)** | Diamond | 55.0 | 3.50 | — | Gottschalk 1978 ($50\text{--}60$); Bartók 2018 ($47\text{--}52$); neutral $V^0$ |
| **Ti (22)** | HCP | 150.0 ($I_1$) | 1.97 | 18.0 | Benoit 2012; Scotti 2016 ($E_f^V=1.97\text{ eV}$); *LB* III/25 `72 S 1` ($\rho_F=18$) |
| **V (23)** | BCC | 1000 (fallback) | 2.20 | 25.0 | *LB* III/25 Table 5 & Wolfer Table 2 |
| **Cr (24)** | BCC | 1000 (fallback) | 2.27 | 40.0 | *LB* III/25 Table 5 |
| **Fe (26)** | BCC | 1000 (fallback) | 2.07 | 29.0 | Fu & Willaime 2005; *LB* III/25 Table 5 |
| **Co (27)** | HCP | 25.0 ($I_1/I_2$) | 1.93 | 16.0 | Korner 1983 ($27\pm 4$); Angsten FM DFT ($E_f^V=1.93\text{ eV}$); *LB* III/25 |
| **Ni (28)** | FCC | 152.0 | 1.60 | 7.1 | Su et al. 2019 FM ($152.13$); *LB* III/25 Table 5 |
| **Cu (29)** | FCC | 45.0 | 1.27 | 2.5 | *LB* III/25 Table 5 recommended `86 e` ($\rho_F=2.5\pm 0.3$) |
| **Zn (30)** | HCP | 48.0 ($I_1$) | 0.54 | 15.0 | Yin et al. 2017 ($I_1=48$); *LB* III/25 |
| **Ge (32)** | Diamond | 60.0 | 2.60 | — | Diamond-cubic $\{111\}$ intrinsic SFE & $E_f^V$ |
| **Zr (40)** | HCP | 135.0 ($I_1$) | 2.05 | 40.0 | Clouet 2012; *LB* III/25 |
| **Nb (41)** | BCC | 1000 (fallback) | 2.75 | 15.0 | *LB* III/25 Table 5 |
| **Mo (42)** | BCC | 1000 (fallback) | 3.00 | 15.0 | *LB* III/25 Table 5 |
| **Rh (45)** | FCC | 209.0 | — | — | Su et al. 2019 ($208.67$) |
| **Pd (46)** | FCC | 136.0 | 1.54 | 9.0 | Su et al. 2019 ($135.54$); *LB* III/25 |
| **Ag (47)** | FCC | 16.0 | 1.11 | 2.1 | *LB* III/25 |
| **Hf (72)** | HCP | 190.0 ($I_1$) | 2.20 | 35.0* | Hu & Yang 2013 PBE ($I_1=190$); *Hf $\rho_F$ is a Zr-analog estimate (not in *LB* Table 5) |
| **Ta (73)** | BCC | 1000 (fallback) | 2.95 | 17.0 | *LB* III/25 Table 5 |
| **W (74)** | BCC | 1000 (fallback) | 3.60 | 27.0 | *LB* III/25 Table 0 ($E_f^V=3.60\text{ eV}$); *LB* `85 D 3` & Mason 2021 ($\rho_F=27.0$) |
| **Ir (77)** | FCC | 420.0 | — | — | FCC high-SFE benchmark |
| **Pt (78)** | FCC | 281.0 | 1.35 | 9.5 | Su et al. 2019 ($280.87$); *LB* III/25 |
| **Au (79)** | FCC | 32.0 | 0.93 | 2.5 | *LB* III/25 |
| **Pb (82)** | FCC | 48.0 | 0.58 | 1.0 | Jin et al. 2011 ($48$); *LB* III/25 Table 5 (`74 B 2`: $\le 1$; alt. `75 L 1`: $20$) |

---

## 3. Elastic Constants, 300 K Thermal Diffusivity, Liquid-Spike Viscosity & Helium Kinetics

### 3.1 Single-Crystal Elastic Constants (298 K, CRC 85th Ed. Sec. 12), $D_{\text{th}}$ (300 K) & Liquid-Spike Viscosity $\eta_{\text{spike}}$

| Element ($Z$) | $C_{11}$ (GPa) | $C_{12}$ (GPa) | $C_{44}$ (GPa) | $C_{33}/C_{13}$ (GPa) | $A_Z$ | $\mu_{\text{VRH}}$ (GPa) | $D_{\text{th}}$ ($\text{cm}^2/\text{s}$) | $\eta_{\text{spike}}$ ($\text{Pa}\cdot\text{s}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Si (14)** | 166.0 | 64.0 | 79.6 | — | 1.56 | 68.0 | 0.88 (c-Si) / 0.015 (a-Si*) | 1.0 (viscoplastic a-Si) |
| **Ti (22)** | 162.0 | 92.0 | 47.0 | 181.0 / 69.0 | 1.34 | 43.4 | 0.09 | $4.5\times 10^{-3}$ |
| **Fe (26)** | 231.0 | 135.0 | 116.0 | — | 2.42 | 81.4 | 0.23 | $6.0\times 10^{-3}$ |
| **Ni (28)** | 248.1 | 154.9 | 124.2 | — | 2.66 | 84.1 | 0.23 | $4.6\times 10^{-3}$ |
| **Cu (29)** | 168.0 | 121.0 | 75.4 | — | 3.21 | 47.3 | 1.17 | $4.0\times 10^{-3}$ |
| **W (74)** | 523.0 | 202.0 | 161.0 | — | 1.00 | 160.8 | 0.68 | $8.0\times 10^{-3}$ |

*Note on a-Si $D_{\text{th}}$:* `0.015 cm^2/s` represents a thick-film upper bound (Cahill et al. 1994; Zink et al. 2006), yielding a conservative lower bound on $t_{\text{spike}}$ relative to the nanoscale ($d < 100\text{ nm}$) pure a-Si diffuson limit ($\sim 0.007\text{ cm}^2/\text{s}$, Braun et al. 2016). Additional 300 K metallic $D_{\text{th}}$ entries: Al `0.97`, Au `1.27`, Mo `0.54`, Ag `1.74`, Ge `0.36 cm^2/s` (CRC Sec. 12); liquid Au $\eta_{\text{spike}} = 5.0\times 10^{-3}\text{ Pa}\cdot\text{s}$.

### 3.2 Element-Specific Helium Kinetics Parameters (`get_helium_params`)

| Element ($Z$) | $E_m^{\text{He}}$ (eV) | $D_0$ ($\text{\AA}^2/\text{s}$) | $S_0$ | $E_{\text{sol}}$ (eV) | $E_b(\text{HeV}_1)$ (eV) | $E_b(\text{He}_2)$ (eV) | $E_b(\text{He}_{k\ge 3})$ (eV) | $n_{\text{TM}}^{\text{bulk/surf/GB}}$ | $E_{\text{seg}}^{\text{GB}}$ (eV) | $\gamma_s$ ($\text{J/m}^2$) | $\alpha_{\text{He}}$ / $k_e^{\text{He}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Si (14)** | 1.26 | $1.1\times 10^{15}$ | $2.0\times 10^{-4}$ | 0.48 | 0.48* | 0.00 | 0.00 | 0 / 0 / 0 | 0.30 | 1.36 | 1.00 / 1.12 |
| **Ti (22)** | 0.30 | $3.5\times 10^{12}$ | 0.02 | 2.67 | 1.10 | 0.66 | 0.95 | 5 / 3 / 2 | 1.05 | 2.00 | 0.92 / 1.10 |
| **Fe (26)** | 0.06 | $4.0\times 10^{12}$ | 0.02 | 4.37 | 2.30 | 0.43 | 0.95 | 5 / 3 / 2 | 1.60 | 2.42 | 0.92 / 1.08 |
| **Ni (28)** | 0.14 | $3.0\times 10^{12}$ | 0.02 | 4.50 | 2.60 | 0.22 | 1.00 | 6 / 3 / 2 | 1.50 | 2.38** | 0.92 / 1.08 |
| **Cu (29)** | 0.08 | $3.0\times 10^{12}$ | 0.02 | 3.95 | 2.49 | 0.69 | 1.14 | 3 / 3 / 2 | 1.10 | 1.80 | 0.93 / 1.06 |
| **W (74)** | 0.06 | $5.0\times 10^{12}$ | 0.02 | 6.16 | 4.57 | 1.03 | 1.45 | 6 / 3 / 2 | 2.20 | 3.25 | 0.90 / 1.05 |

*Notes:* `*` For c-Si, `he_eb_hev1_eV = 0.48 eV` sets the flat nanocavity solution enthalpy $H_S$ (`curv = 0.0 eV`, van Wieringen & Warmoltz 1956) rather than monovacancy binding (Estreicher 1997 shows neutral Si monovacancies repel He while divacancies trap without barrier). `**` Ni $\gamma_s = 2.38\text{ J/m}^2$ corresponds to $0.5\,T_m$ (Wolfer Table 2 / Tyson & Miller 1977), whereas W/Fe/Cu/Ti use 0 K Tyson & Miller (1977) surface energies. W $E_{\text{seg}}^{\text{GB}} = 2.20\text{ eV}$ represents an effective polycrystalline average between substitutional ($1.37\text{ eV}$) and interstitial ($2.53\text{--}2.86\text{ eV}$) segregation in Zhou et al., *NIMB* 267, 3189 (2009).

---

## 4. Physical Notes & Model-Calibration Disclosures

### 1. Interstitial Migration Barrier ($E_m = E_m^i$) & Cryogenic Stage I Recovery
- In metals, self-interstitial atoms (SIAs) form $\langle 110 \rangle$ split dumbbells (BCC Fe), $\langle 111 \rangle$ crowdions (BCC W, Mo, Ta, V, Nb), or $\langle 100 \rangle$ split dumbbells (FCC Cu, Ni, Al), enabling rapid Stage I recovery at cryogenic temperatures ($< 0.3\text{ K}$ in Au; $< 6\text{ K}$ in Nb, Ta, V; $15\text{--}120\text{ K}$ in most other metals).
- In Silicon ($Z=14$), `E_m = 0.90 eV` represents the macroscopic effective neutral split-$\langle 110\rangle$ barrier that maintains $D_V > D_I$ ($E_m^v = 0.45\text{ eV}$) for symmetric Strang splitting (note that the charge-dependent hexagonal-to-hexagonal pathway in DFT is lower, $\sim 0.18\text{ eV}$, Leung et al. 1999).

### 2. Threshold Displacement Energies ($E_{d,\min}$ vs. $E_{d,\text{avg}}$ vs. $E_{d,\text{eff}}$)
- **$E_{d,\min}$:** Absolute minimum kinetic energy required to form a stable Frenkel pair along the softest crystallographic direction (e.g., $\langle 100 \rangle$ in Fe/W, $\langle 110 \rangle$ in Cu, $-[111]$ in Si).
- **$E_{d,\text{avg}}$:** Solid-angle averaged threshold displacement energy across $4\pi$ steradians (Konobeyev et al. 2017 Table 4; ASTM/NRT baseline).
- **$E_{d,\text{eff}}$:** Effective displacement energy from low-temperature resistivity recovery experiments capturing in-cascade athermal recombination (Konobeyev et al. 2017 Table 6).

### 3. Athermal Recombination Corrected dpa (arc-dpa)
- The arc-dpa defect generation efficiency is modeled as:
  $$\xi(T_{\text{dam}}) = \frac{1 - c_{\text{arcdpa}}}{(2 E_d / 0.8)^{b_{\text{arcdpa}}}} \cdot T_{\text{dam}}^{b_{\text{arcdpa}}} + c_{\text{arcdpa}}$$
  where $b_{\text{arcdpa}}$ and $c_{\text{arcdpa}}$ for Fe, Ni, Cu, Pd, Ag, W, Pt, and Au match Konobeyev (2017) Table 8; non-MD solids use $b_{\text{arcdpa}} = -1.0$ (Konobeyev Table 10), while Si (`-0.50, 0.97`) and Ti (`-0.56, 0.2427`) are internal model calibrations.

### 4. Replacement Collision Sequence (RCS) & Ballistic Glide Parameters ($\Delta R_{\text{glide}}$ & $k_i^{\text{1D}}$)
- The primary ballistic glide parameter $\Delta R_{\text{glide}}$ defines the mode $x_0(1)$ of single-crowdion penetration in the size-dependent shifted log-normal discrete shell distribution ($\Delta r_{\text{bin}} = d_{\text{NN}}$):
  $$\ln x_0(n) = \ln(\Delta R_{\text{glide}}) - \frac{n-1}{5}\ln\left(\frac{\Delta R_{\text{glide}}}{a_0}\right), \qquad k_i^{\text{1D}} = \frac{\Delta R_{\text{glide}}}{a_0} \cdot \frac{E_{m,\text{1D}}}{E_{d,\min}}$$
- Note that $E_{m,\text{1D}}$ ($0.02\text{--}0.04\text{ eV}$ in BCC metals) acts as the rigid-body $\langle 111\rangle$ glide calibration scale coupled to $k_i^{\text{1D}}$ (whereas continuum double-sine-Gordon Peierls barriers in Fitzgerald 2018 are $10^{-5}\text{--}10^{-2}\text{ eV}$).
- Molecular dynamics directional shooting calibrations across 10 primary metals yield the following internal benchmark parameters:

| Element | Struct | $a_0$ (\AA) | $E_{d,\min}$ (eV) | $E_{d,\text{avg}}$ (eV) | $E_{m,\text{1D}}$ (eV) | $\Delta R_{\text{glide}}$ (\AA) [Primary] | $k_i^{\text{1D}}$ [Auxiliary] | Peak $L_{\text{sep}}^{\text{WS}}$ (\AA) | Peak Direction |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Fe** | BCC | 2.866 | 17.0 | 40.0 | 0.040 | **6.05** | `0.0050` | 31.83 | $\langle 111 \rangle$ ($\theta = 54.74^\circ$) |
| **Mo** | BCC | 3.147 | 34.0 | 65.0 | 0.020 | **7.94** | `0.0015` | 27.17 | $\langle 111 \rangle$ ($\theta = 52.50^\circ$) |
| **Ta** | BCC | 3.301 | 32.0 | 90.0 | 0.020 | **8.58** | `0.0016` | 57.29 | $\langle 111 \rangle$ ($\theta = 57.50^\circ$) |
| **V** | BCC | 3.027 | 26.0 | 57.0 | 0.030 | **3.90** | `0.0015` | 19.85 | $[100]$ / $\langle 111 \rangle$ |
| **W** | BCC | 3.165 | 41.0 | 90.0 | 0.020 | **15.05** | `0.0023` | 63.02 | $\langle 111 \rangle$ ($\theta = 60.00^\circ$) |
| **Cu** | FCC | 3.615 | 20.0 | 30.0 | 0.120 | **5.46** | `0.0091` | 18.33 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |
| **Pt** | FCC | 3.924 | 34.0 | 44.0 | 0.060 | **5.23** | `0.0024` | 14.20 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |
| **Ni** | FCC | 3.524 | 23.0 | 33.0 | 0.150 | **5.44** | `0.0101` | 15.46 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |
| **Au** | FCC | 4.078 | 34.0 | 43.0 | 0.060 | **6.25** | `0.0027` | 20.27 | $\langle 100 \rangle$ / $\langle 110 \rangle$ |
| **Ti** | HCP | 2.951 | 19.0 | 30.0 | 0.150 | **5.68** | `0.0152` | — | 3-plane HCP weighted (`1:3:6`) |

- Detailed individual directional curves, Wigner-Seitz displacement profiles, and raw dump files are curated in `KiCalculation/rcs_data/`.

### 5. Internal Calibrated / Model-Empirical Parameters (Non-Universal Constants)
The following parameters represent internal geometric derivations or effective model calibrations rather than single universal literature constants:
- **Cascade morphology & coupling:** $N_{\text{blast}}$ (`233` BCC, `254` FCC/HCP; Si override `2.00 keV`), `ki_default`, `delta_R_glide_default`, `overlap_scalar` (`0.25` metals, `0.0` covalent/amorphous), `eta_eph` (`0.92` metals, `0.60` Si), and Si/Ti `b_arcdpa`/`c_arcdpa`.
- **Auxiliary He & low-energy stopping parameters:** metallic Ostwald prefactor `he_s0_ostwald = 0.02`, diffusivity prefactors `he_d0_A2_s = 3–5e12 A^2/s`, polycrystalline average `he_gb_seg_eV`, `he_gb_dihedral_ratio` (`0.35–0.42`), thin-cap fracture strength `he_cap_fracture_GPa` (`3.5–12.0 GPa`), low-energy ZBL screening scale `he_zbl_screen_alpha` (`0.90–0.93`, physically motivated by Wolf et al. *PRA* 111, 042812, 2025 & Nordlund et al. *PRA* 111, 032818, 2025), and electronic stopping scale `he_elec_stop_scale` (`1.05–1.12`).
