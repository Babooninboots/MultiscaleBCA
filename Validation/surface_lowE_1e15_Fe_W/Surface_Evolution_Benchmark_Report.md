# Low-Energy High-Fluence Surface Evolution & Damage Accumulation Benchmark Report

- **Elements (Single Crystal):** Fe, W
- **Elements (Polycrystal GB Phase 0–4B):** Fe, W
- **Low-Energy ($100\text{–}200\times E_d$) Conditions:** `Fe`: 6 keV (150×$E_{d,\mathrm{avg}}$), `W`: 13.5 keV (150×$E_{d,\mathrm{avg}}$); Flux $\Phi = 1.00e+13\text{ ions/(cm}^2\cdot\text{s)}$, Max Fluence $= 1.00e+15\text{ ions/cm}^2$ (`1000` ions on `100 × 100 Å²` lateral PBC box).
- **Evolution & Depth Sampling:** `20` evolution frames per cell (`--evo-interval`) + continuous per-ion telemetry; end-state volumetric ($\mathrm{m}^{-3}$) and areal ($\mathrm{cm}^{-2}$) densities normalized over **20 uniform depth slabs of physical unit length $\Delta x = D_{\max} / 20$** (explicitly tabulated in $\text{Å}$ and $\mathrm{nm}$ below).
- **Conservation & Integrity Scorecard:** `12/12` cells PASS, `240/240` snapshots PASS (`all_audits_pass = True`).

## 1. End-State Dose (Fluence & DPA), Resistivity & Point-Defect Counts / Densities

| Elem | Micro | $T$ (K) | $D_{\max}$ (nm) | Unit Slab $\Delta x = D_{\max}/20$ | NRT dpa (avg / peak) | Surv Vac dpa (avg / peak) | $\Delta\rho$ ($\mu\Omega\cdot\mathrm{cm}$) | $N_V$ / $N_I$ | Vac Vol Dens avg / peak ($\mathrm{m}^{-3}$) | Vac Areal Dens ($\mathrm{cm}^{-2}$) | Audit |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** (BCC) | `single` | 300 K | 7.5 | `0.37 nm` (3.7 Å) | 0.7290 / 2.0693 | 0.0330 / 0.0754 | 66.955 | 2092 / 771 | `2.80e+27` / `6.40e+27` | `2.09e+15` | **PASS** |
| **Fe** (BCC) | `single` | 996 K (0.55 Tm) | 10.2 | `0.51 nm` (5.1 Å) | 0.5363 / 1.8115 | 0.0000 / 0.0000 | 0.690 | 0 / 28 | `0.00e+00` / `0.00e+00` | `0.00e+00` | **PASS** |
| **Fe** (BCC) | `single` | 1268 K (0.70 Tm) | 10.3 | `0.51 nm` (5.1 Å) | 0.5341 / 1.7799 | 0.0000 / 0.0000 | 0.120 | 0 / 2 | `0.00e+00` / `0.00e+00` | `0.00e+00` | **PASS** |
| **Fe** (BCC) | `poly` | 300 K | 13.7 | `0.69 nm` (6.8 Å) | 0.3633 / 1.0338 | 0.0725 / 0.1683 | 129.442 | 8441 / 2265 | `6.16e+27` / `1.43e+28` | `8.44e+15` | **PASS** |
| **Fe** (BCC) | `poly` | 996 K (0.55 Tm) | 8.9 | `0.45 nm` (4.5 Å) | 0.5930 / 1.3806 | 0.0000 / 0.0000 | 0.909 | 0 / 23 | `0.00e+00` / `0.00e+00` | `0.00e+00` | **PASS** |
| **Fe** (BCC) | `poly` | 1268 K (0.70 Tm) | 8.9 | `0.44 nm` (4.4 Å) | 0.5989 / 1.4304 | 0.0000 / 0.0000 | 0.000 | 0 / 0 | `0.00e+00` / `0.00e+00` | `0.00e+00` | **PASS** |
| **W** (BCC) | `single` | 300 K | 7.3 | `0.36 nm` (3.6 Å) | 1.0257 / 3.2141 | 0.0391 / 0.1341 | 70.442 | 1789 / 484 | `2.46e+27` / `8.46e+27` | `1.79e+15` | **PASS** |
| **W** (BCC) | `single` | 1848 K (0.50 Tm) | 10.2 | `0.51 nm` (5.1 Å) | 0.7409 / 2.1458 | 0.0000 / 0.0000 | 1.017 | 0 / 34 | `0.00e+00` / `0.00e+00` | `0.00e+00` | **PASS** |
| **W** (BCC) | `single` | 2586 K (0.70 Tm) | 10.5 | `0.53 nm` (5.3 Å) | 0.7151 / 1.9880 | 0.0000 / 0.0000 | 0.000 | 0 / 0 | `0.00e+00` / `0.00e+00` | `0.00e+00` | **PASS** |
| **W** (BCC) | `poly` | 300 K | 13.7 | `0.69 nm` (6.8 Å) | 0.4982 / 1.5980 | 0.0884 / 0.1838 | 136.413 | 7638 / 1406 | `5.57e+27` / `1.16e+28` | `7.64e+15` | **PASS** |
| **W** (BCC) | `poly` | 1848 K (0.50 Tm) | 8.3 | `0.42 nm` (4.2 Å) | 0.8811 / 2.5257 | 0.0003 / 0.0011 | 0.521 | 14 / 0 | `1.68e+25` / `7.21e+25` | `1.40e+13` | **PASS** |
| **W** (BCC) | `poly` | 2586 K (0.70 Tm) | 8.0 | `0.40 nm` (4.0 Å) | 0.9172 / 2.7508 | 0.0000 / 0.0000 | 0.000 | 0 / 0 | `0.00e+00` / `0.00e+00` | `0.00e+00` | **PASS** |

## 2. End-State Clusters & Dislocation Loops (Counts, Densities, Line Density & Families)

| Elem | Micro | $T$ (K) | Clus V / I | TEM Clus ($\ge 1.5\text{nm}$) | SIA Loops ($n\ge 4$ / $n>6$) | Vac Loops (SFT) | SIA Loop>6 Vol / Areal Dens | Total $\rho_d$ ($\mathrm{m}^{-2}$) | Mean / Max $d_L$ (nm) | Loop Family Split |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Fe** | `single` | 300K | 175 / 87 | 9 | 27 / **17** | 29 (0) | `2.28e+25` / `1.70e+13` | `2.44e+17` | 1.04 / 3.56 | 1/2<111> `36` / <100> `20` ($f_{100}=0.36$) |
| **Fe** | `single` | 0.55Tm | 0 / 9 | 0 | 2 / **1** | 0 (0) | `9.79e+23` / `1.00e+12` | `3.85e+15` | 0.63 / 0.65 | 1/2<111> `2` / <100> `0` ($f_{100}=0.00$) |
| **Fe** | `single` | 0.70Tm | 0 / 0 | 0 | 0 / **0** | 0 (0) | `0.00e+00` / `0.00e+00` | `0.00e+00` | 0.00 / 0.00 | 1/2<111> `0` / <100> `0` ($f_{100}=0.00$) |
| **Fe** | `poly` | 300K | 431 / 168 | 60 | 124 / **79** | 28 (0) | `5.76e+25` / `7.90e+13` | `4.10e+17` | 1.18 / 9.15 | 1/2<111> `111` / <100> `41` ($f_{100}=0.27$) |
| **Fe** | `poly` | 0.55Tm | 0 / 5 | 0 | 3 / **1** | 0 (0) | `1.12e+24` / `1.00e+12` | `5.95e+15` | 0.56 / 0.65 | 1/2<111> `3` / <100> `0` ($f_{100}=0.00$) |
| **Fe** | `poly` | 0.70Tm | 0 / 0 | 0 | 0 / **0** | 0 (0) | `0.00e+00` / `0.00e+00` | `0.00e+00` | 0.00 / 0.00 | 1/2<111> `0` / <100> `0` ($f_{100}=0.00$) |
| **W** | `single` | 300K | 132 / 73 | 21 | 23 / **12** | 19 (0) | `1.65e+25` / `1.20e+13` | `2.28e+17` | 1.25 / 3.67 | 1/2<111> `18` / <100> `24` ($f_{100}=0.57$) |
| **W** | `single` | 0.50Tm | 0 / 12 | 0 | 1 / **0** | 0 (0) | `0.00e+00` / `0.00e+00` | `1.68e+15` | 0.54 / 0.54 | 1/2<111> `1` / <100> `0` ($f_{100}=0.00$) |
| **W** | `single` | 0.70Tm | 0 / 0 | 0 | 0 / **0** | 0 (0) | `0.00e+00` / `0.00e+00` | `0.00e+00` | 0.00 / 0.00 | 1/2<111> `0` / <100> `0` ($f_{100}=0.00$) |
| **W** | `poly` | 300K | 341 / 125 | 71 | 87 / **46** | 29 (0) | `3.36e+25` / `4.60e+13` | `3.61e+17` | 1.36 / 9.19 | 1/2<111> `86` / <100> `30` ($f_{100}=0.26$) |
| **W** | `poly` | 0.50Tm | 0 / 0 | 0 | 0 / **0** | 0 (0) | `0.00e+00` / `0.00e+00` | `0.00e+00` | 0.00 / 0.00 | 1/2<111> `0` / <100> `0` ($f_{100}=0.00$) |
| **W** | `poly` | 0.70Tm | 0 / 0 | 0 | 0 / **0** | 0 (0) | `0.00e+00` / `0.00e+00` | `0.00e+00` | 0.00 / 0.00 | 1/2<111> `0` / <100> `0` ($f_{100}=0.00$) |

## 3. Kinetics Scaling & Multi-Temperature (`300K`, `0.55Tm`, `0.50Tm`, `0.70Tm`) Summary

| Elem | Micro | $T$ (K) | SN $\Delta\rho_{\mathrm{sat}}$ ($\mu\Omega\cdot\mathrm{cm}$) | SN $V_{\mathrm{rec}}$ (at. vol) | SN $R^2$ | Loop Dens $\alpha$ | Loop Diam $\beta$ | Vac Clust % | Retention $\eta_{\mathrm{surv}}$ | Surf I / V Escape |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** | `single` | 300 K | 54.995 | 9.6 | 0.812 | `+0.14` | `+0.13` | 91.6% | 0.045 | 1709 / 1564 |
| **Fe** | `single` | 996 K (0.55 Tm) | — (non-SN) | — | -0.000 | `-0.09` | `+0.03` | 0.0% | 0.000 | 6247 / 7180 |
| **Fe** | `single` | 1268 K (0.70 Tm) | — (annealed) | — | — | `+0.00` | `+0.00` | 0.0% | 0.000 | 9980 / 10902 |
| **Fe** | `poly` | 300 K | 128.722 | 12.0 | 0.975 | `+0.61` | `+0.18` | 93.4% | 0.200 | 1587 / 609 |
| **Fe** | `poly` | 996 K (0.55 Tm) | — (annealed) | — | — | `-0.24` | `-0.12` | 0.0% | 0.000 | 1198 / 1431 |
| **Fe** | `poly` | 1268 K (0.70 Tm) | — (annealed) | — | — | `+0.00` | `+0.00` | 0.0% | 0.000 | 775 / 1376 |
| **W** | `single` | 300 K | 78.843 | 1.8 | 0.948 | `+0.26` | `+0.18` | 92.4% | 0.038 | 1423 / 1537 |
| **W** | `single` | 1848 K (0.50 Tm) | — (non-SN) | — | 0.033 | `+0.00` | `-0.04` | 0.0% | 0.000 | 4301 / 5621 |
| **W** | `single` | 2586 K (0.70 Tm) | — (annealed) | — | — | `+0.00` | `+0.00` | 0.0% | 0.000 | 6782 / 8041 |
| **W** | `poly` | 300 K | 129.170 | 11.3 | 0.927 | `+0.53` | `+0.10` | 94.8% | 0.177 | 1650 / 842 |
| **W** | `poly` | 1848 K (0.50 Tm) | — (annealed) | — | — | `-0.06` | `+0.02` | 0.0% | 0.000 | 1134 / 1673 |
| **W** | `poly` | 2586 K (0.70 Tm) | — (annealed) | — | — | `+0.00` | `+0.00` | 0.0% | 0.000 | 991 / 1708 |

## 4. Polycrystal Grain Boundary vs. Single-Crystal Comparison (`Fe` & `W`)

| Elem | $T$ (K) | Bulk Vac Ratio (Poly/Single) | SIA Loop>6 Ratio (Poly/Single) | GB Absorbed V / I | GB SIA Sink Share | Max $\lvert\rho_{\mathrm{ex}}\rvert$ ($\mathrm{at/\AA^2}$) | Active / Dissolved Grains | Phase 4B $\lvert\Delta r\rvert_{\max}$ (Å) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** | 300 K | `2.198×` | `2.531×` | 805 / 4984 | **56.4%** | 5.5039 | 239 / 5 | 1.057 |
| **Fe** | 996 K (0.55 Tm) | `0.000×` | `1.143×` | 2363 / 1366 | **52.8%** | 1.0000 | 240 / 4 | 1.065 |
| **Fe** | 1268 K (0.70 Tm) | `0.000×` | `0.000×` | 2229 / 1686 | **68.5%** | 1.0000 | 240 / 4 | 0.795 |
| **W** | 300 K | `2.262×` | `2.031×` | 842 / 4905 | **61.6%** | 3.0000 | 232 / 12 | 1.295 |
| **W** | 1848 K (0.50 Tm) | `0.000×` | `0.000×` | 2213 / 1269 | **52.8%** | 1.4926 | 237 / 7 | 1.445 |
| **W** | 2586 K (0.70 Tm) | `0.000×` | `0.000×` | 2013 / 1224 | **55.3%** | 3.7315 | 233 / 11 | 0.974 |

## 5. Generated 300-DPI Figures

- `figures/figA1_defect_kinetics_fe.png`
- `figures/figA2_cluster_evolution_fe.png`
- `figures/figA3_loop_kinetics_fe.png`
- `figures/figA4_endstate_20slabs_fe.png`
- `figures/figA1_defect_kinetics_w.png`
- `figures/figA2_cluster_evolution_w.png`
- `figures/figA3_loop_kinetics_w.png`
- `figures/figA4_endstate_20slabs_w.png`
- `figures/figA5_cross_metal_accumulation.png`
- `figures/figA6_poly_vs_single_fe_w.png`

---

## 6. Dynamic Surface Morphology Evolution, Sputtering & Roughening Kinetics (All Cells)

- **Dynamic 2D Height-Field Model:** Periodic spectral PDE + Gaussian boundary splats on `32×32` grid (`Δy = Δz ≈ 4 Å`, splat $\sigma = 3.5\text{ Å}$, Mullins $Q_s/E_{\mathrm{coh}} = 0.38$, ballistic $\nu_{\mathrm{bal}} = 0.5\text{ Å}^2$); convention $+h$ = crater/recession, $-h$ = adatom hillock/outgrowth.
- **Surface Volume Conservation Audit:** `12/12` cells PASS, `240/240` snapshots PASS (discrete sink balance $\int h\,\mathrm{d}y\,\mathrm{d}z = \Omega_a (N_{V,\mathrm{surf}} - N_{I,\mathrm{surf}})$).

| Elem | Micro | $T$ (K) | $E_0$ (keV) | $N_{\mathrm{sput}}$ ($Y_{\mathrm{sput}}$) | Surf $I$ / $V$ | $\langle h\rangle$ (Å) | $R_q$ (Å) | $R_z$ (Å) | $h_{\min} / h_{\max}$ (Å) | Max $\lvert\nabla h\rvert$ | $\beta_R$ ($R^2$) | Max $\lvert\Delta N\rvert$ | Vol Audit |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** | `single` | 300 K | 6 | 1176 (1.176) | 1709 / 1564 | `-0.171` | **1.183** | 12.172 | -9.13 / +3.04 | 1.091 | `0.17` (0.35) | 0.24 | **PASS** |
| **Fe** | `single` | 996 K (0.55 Tm) | 6 | 905 (0.905) | 6247 / 7180 | `+1.098` | **0.009** | 0.138 | +0.96 / +1.10 | 0.020 | `0.00` (0.00) | 0.52 | **PASS** |
| **Fe** | `single` | 1268 K (0.70 Tm) | 6 | 920 (0.920) | 9980 / 10902 | `+1.085` | **0.000** | 0.000 | +1.09 / +1.09 | 0.000 | `0.00` (0.00) | 0.52 | **PASS** |
| **Fe** | `poly` | 300 K | 6 | 1019 (1.019) | 1587 / 609 | `-1.151` | **1.349** | 6.806 | -5.87 / +0.94 | 0.603 | `0.46` (0.92) | 0.55 | **PASS** |
| **Fe** | `poly` | 996 K (0.55 Tm) | 6 | 1207 (1.207) | 1198 / 1431 | `+0.274` | **0.000** | 0.000 | +0.27 / +0.27 | 0.000 | `0.00` (0.00) | 0.13 | **PASS** |
| **Fe** | `poly` | 1268 K (0.70 Tm) | 6 | 1144 (1.144) | 775 / 1376 | `+0.707` | **0.000** | 0.000 | +0.71 / +0.71 | 0.000 | `0.00` (0.00) | 0.34 | **PASS** |
| **W** | `single` | 300 K | 13.5 | 1419 (1.419) | 1423 / 1537 | `+0.181` | **0.744** | 4.123 | -1.91 / +2.21 | 0.339 | `0.43` (0.64) | 0.06 | **PASS** |
| **W** | `single` | 1848 K (0.50 Tm) | 13.5 | 1286 (1.286) | 4301 / 5621 | `+2.092` | **0.000** | 0.000 | +2.09 / +2.09 | 0.000 | `0.08` (0.00) | 0.47 | **PASS** |
| **W** | `single` | 2586 K (0.70 Tm) | 13.5 | 1259 (1.259) | 6782 / 8041 | `+1.996` | **0.000** | 0.000 | +2.00 / +2.00 | 0.000 | `0.00` (0.00) | 0.45 | **PASS** |
| **W** | `poly` | 300 K | 13.5 | 1361 (1.361) | 1650 / 842 | `-1.281` | **2.048** | 9.967 | -7.98 / +1.99 | 0.652 | `0.45` (0.99) | 0.29 | **PASS** |
| **W** | `poly` | 1848 K (0.50 Tm) | 13.5 | 1497 (1.497) | 1134 / 1673 | `+0.854` | **0.000** | 0.000 | +0.85 / +0.85 | 0.000 | `-0.00` (0.00) | 0.19 | **PASS** |
| **W** | `poly` | 2586 K (0.70 Tm) | 13.5 | 1506 (1.506) | 991 / 1708 | `+1.137` | **0.000** | 0.000 | +1.14 / +1.14 | 0.000 | `0.00` (0.00) | 0.26 | **PASS** |

## 7. Polycrystal vs. Single-Crystal Surface Evolution Comparison (`Fe` & `W`)

| Elem | $T$ (K) | $R_q$ Single / Poly (Å) | $R_q$ Ratio (Poly/Single) | $R_z$ Single / Poly (Å) | $\langle h\rangle$ Single / Poly (Å) | $Y_{\mathrm{sput}}$ Single / Poly | Surf SIA Single / Poly |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** | 300 K | 1.183 / 1.349 | `1.141×` | 12.172 / 6.806 | `-0.171` / `-1.151` | 1.176 / 1.019 | 1709 / 1587 |
| **Fe** | 996 K (0.55 Tm) | 0.009 / 0.000 | `0.000×` | 0.138 / 0.000 | `+1.098` / `+0.274` | 0.905 / 1.207 | 6247 / 1198 |
| **Fe** | 1268 K (0.70 Tm) | 0.000 / 0.000 | `0.000×` | 0.000 / 0.000 | `+1.085` / `+0.707` | 0.920 / 1.144 | 9980 / 775 |
| **W** | 300 K | 0.744 / 2.048 | `2.752×` | 4.123 / 9.967 | `+0.181` / `-1.281` | 1.419 / 1.361 | 1423 / 1650 |
| **W** | 1848 K (0.50 Tm) | 0.000 / 0.000 | `0.000×` | 0.000 / 0.000 | `+2.092` / `+0.854` | 1.286 / 1.497 | 4301 / 1134 |
| **W** | 2586 K (0.70 Tm) | 0.000 / 0.000 | `0.000×` | 0.000 / 0.000 | `+1.996` / `+1.137` | 1.259 / 1.506 | 6782 / 991 |

## 8. Surface Evolution Figures & 20-Snapshot Per-Cell Heightfield Gallery

- **Cross-Cell Surface Summary Figure:** `figures/figS1_surface_morphology_evolution.png`
- **Total Individual Snapshot Heightfield PNGs Saved:** `240/240`

| Elem | Micro | $T$ (K) | 20-Snapshot Montage (4×5 Grid) | Snapshot Frames Directory (`F01..F20`) | F01 ($5\times 10^{13}$) | F10 ($5\times 10^{14}$) | F20 ($1\times 10^{15}$) |
| :---: | :---: | :---: | :--- | :--- | :--- | :--- | :--- |
| **Fe** | `single` | 300 K | `figures/figS2_surface_20frames_Fe_single_default_inter_intra_300K.png` | `surface_frames/Fe_single_default_inter_intra_300K/` | `surface_frames/Fe_single_default_inter_intra_300K/surf_F01_ion_0050.png` | `surface_frames/Fe_single_default_inter_intra_300K/surf_F10_ion_0500.png` | `surface_frames/Fe_single_default_inter_intra_300K/surf_F20_ion_1000.png` |
| **Fe** | `single` | 996 K (0.55 Tm) | `figures/figS2_surface_20frames_Fe_single_default_inter_intra_0.55Tm.png` | `surface_frames/Fe_single_default_inter_intra_0.55Tm/` | `surface_frames/Fe_single_default_inter_intra_0.55Tm/surf_F01_ion_0050.png` | `surface_frames/Fe_single_default_inter_intra_0.55Tm/surf_F10_ion_0500.png` | `surface_frames/Fe_single_default_inter_intra_0.55Tm/surf_F20_ion_1000.png` |
| **Fe** | `single` | 1268 K (0.70 Tm) | `figures/figS2_surface_20frames_Fe_single_default_inter_intra_0.70Tm.png` | `surface_frames/Fe_single_default_inter_intra_0.70Tm/` | `surface_frames/Fe_single_default_inter_intra_0.70Tm/surf_F01_ion_0050.png` | `surface_frames/Fe_single_default_inter_intra_0.70Tm/surf_F10_ion_0500.png` | `surface_frames/Fe_single_default_inter_intra_0.70Tm/surf_F20_ion_1000.png` |
| **Fe** | `poly` | 300 K | `figures/figS2_surface_20frames_Fe_poly_default_inter_intra_300K.png` | `surface_frames/Fe_poly_default_inter_intra_300K/` | `surface_frames/Fe_poly_default_inter_intra_300K/surf_F01_ion_0050.png` | `surface_frames/Fe_poly_default_inter_intra_300K/surf_F10_ion_0500.png` | `surface_frames/Fe_poly_default_inter_intra_300K/surf_F20_ion_1000.png` |
| **Fe** | `poly` | 996 K (0.55 Tm) | `figures/figS2_surface_20frames_Fe_poly_default_inter_intra_0.55Tm.png` | `surface_frames/Fe_poly_default_inter_intra_0.55Tm/` | `surface_frames/Fe_poly_default_inter_intra_0.55Tm/surf_F01_ion_0050.png` | `surface_frames/Fe_poly_default_inter_intra_0.55Tm/surf_F10_ion_0500.png` | `surface_frames/Fe_poly_default_inter_intra_0.55Tm/surf_F20_ion_1000.png` |
| **Fe** | `poly` | 1268 K (0.70 Tm) | `figures/figS2_surface_20frames_Fe_poly_default_inter_intra_0.70Tm.png` | `surface_frames/Fe_poly_default_inter_intra_0.70Tm/` | `surface_frames/Fe_poly_default_inter_intra_0.70Tm/surf_F01_ion_0050.png` | `surface_frames/Fe_poly_default_inter_intra_0.70Tm/surf_F10_ion_0500.png` | `surface_frames/Fe_poly_default_inter_intra_0.70Tm/surf_F20_ion_1000.png` |
| **W** | `single` | 300 K | `figures/figS2_surface_20frames_W_single_default_inter_intra_300K.png` | `surface_frames/W_single_default_inter_intra_300K/` | `surface_frames/W_single_default_inter_intra_300K/surf_F01_ion_0050.png` | `surface_frames/W_single_default_inter_intra_300K/surf_F10_ion_0500.png` | `surface_frames/W_single_default_inter_intra_300K/surf_F20_ion_1000.png` |
| **W** | `single` | 1848 K (0.50 Tm) | `figures/figS2_surface_20frames_W_single_default_inter_intra_0.50Tm.png` | `surface_frames/W_single_default_inter_intra_0.50Tm/` | `surface_frames/W_single_default_inter_intra_0.50Tm/surf_F01_ion_0050.png` | `surface_frames/W_single_default_inter_intra_0.50Tm/surf_F10_ion_0500.png` | `surface_frames/W_single_default_inter_intra_0.50Tm/surf_F20_ion_1000.png` |
| **W** | `single` | 2586 K (0.70 Tm) | `figures/figS2_surface_20frames_W_single_default_inter_intra_0.70Tm.png` | `surface_frames/W_single_default_inter_intra_0.70Tm/` | `surface_frames/W_single_default_inter_intra_0.70Tm/surf_F01_ion_0050.png` | `surface_frames/W_single_default_inter_intra_0.70Tm/surf_F10_ion_0500.png` | `surface_frames/W_single_default_inter_intra_0.70Tm/surf_F20_ion_1000.png` |
| **W** | `poly` | 300 K | `figures/figS2_surface_20frames_W_poly_default_inter_intra_300K.png` | `surface_frames/W_poly_default_inter_intra_300K/` | `surface_frames/W_poly_default_inter_intra_300K/surf_F01_ion_0050.png` | `surface_frames/W_poly_default_inter_intra_300K/surf_F10_ion_0500.png` | `surface_frames/W_poly_default_inter_intra_300K/surf_F20_ion_1000.png` |
| **W** | `poly` | 1848 K (0.50 Tm) | `figures/figS2_surface_20frames_W_poly_default_inter_intra_0.50Tm.png` | `surface_frames/W_poly_default_inter_intra_0.50Tm/` | `surface_frames/W_poly_default_inter_intra_0.50Tm/surf_F01_ion_0050.png` | `surface_frames/W_poly_default_inter_intra_0.50Tm/surf_F10_ion_0500.png` | `surface_frames/W_poly_default_inter_intra_0.50Tm/surf_F20_ion_1000.png` |
| **W** | `poly` | 2586 K (0.70 Tm) | `figures/figS2_surface_20frames_W_poly_default_inter_intra_0.70Tm.png` | `surface_frames/W_poly_default_inter_intra_0.70Tm/` | `surface_frames/W_poly_default_inter_intra_0.70Tm/surf_F01_ion_0050.png` | `surface_frames/W_poly_default_inter_intra_0.70Tm/surf_F10_ion_0500.png` | `surface_frames/W_poly_default_inter_intra_0.70Tm/surf_F20_ion_1000.png` |
