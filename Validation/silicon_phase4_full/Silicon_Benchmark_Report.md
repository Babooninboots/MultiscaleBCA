# Silicon_Phase4_Comprehensive_Benchmark

- **Total Runtime:** `187.84 s`
- **Suites Executed:** `channeling, tc_phase, surface`

## 1. Dopant Projected Ranges (SRIM-2013 Parity) & Crystallographic Channeling

| Group | Case | Ion | $E$ (keV) | Geometry | $R_p$ (Å) | $\Delta R_p$ (Å) | SRIM-2013 $R_p$ (Å) | Rel. Err |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| srim | `B_10keV_aSi` | B | 10 | a-Si | **395.3** | 188.7 | 376.0 | +5.1% |
| srim | `B_10keV_LS1` | B | 10 | a-Si | **464.7** | 234.1 | 376.0 | +23.6% |
| srim | `B_50keV_aSi` | B | 50 | a-Si | **1659.0** | 489.7 | 1650.0 | +0.5% |
| srim | `P_50keV_aSi` | P | 50 | a-Si | **672.9** | 281.9 | 665.0 | +1.2% |
| srim | `As_10keV_aSi` | As | 10 | a-Si | **118.3** | 49.2 | 126.0 | -6.1% |
| srim | `As_50keV_aSi` | As | 50 | a-Si | **395.7** | 144.7 | 373.0 | +6.1% |
| channeling | `B_10keV_rand` | B | 10 | <100> 7.0°/22.5° | **377.2** | 212.3 | — | — |
| channeling | `B_10keV_100` | B | 10 | <100> 0.0°/0.0° | **810.1** | 332.6 | — | — |
| channeling | `B_10keV_110` | B | 10 | <110> 0.0°/0.0° | **1380.7** | 600.5 | — | — |

![Channeling and SRIM Parity](figures/figSi1_channeling_and_srim.png)

## 2. Flux-Shifted Amorphization Phase Diagram $T_c(\dot{\Phi})$ (10 keV Si $\rightarrow$ Si)

- **Host Integer Conservation Audit:** `ALL PASS` (18/18 cells)
- **Morehead–Crowder Arrhenius Fit:** $E_{\mathrm{eff}} = 1.264\text{ eV}$ ($R^2 = 0.9996$)

| Flux (cm$^{-2}$s$^{-1}$) | Extracted $T_c$ (K) | Status | $f_a(T_{\min})$ | $f_a(T_{\max})$ |
| :---: | :---: | :---: | :---: | :---: |
| `1e+12` | **397.9** | interpolated | 1.000 | 0.089 |
| `1e+14` | **456.8** | interpolated | 1.000 | 0.239 |
| `1e+16` | **530.3** | interpolated | 1.000 | 0.445 |

| Tag | Flux | $T$ (K) | Peak $\langle f_a\rangle$ | $h_a$ (Å) | $V_{\mathrm{swell}}$ (Å$^3$) | `am_V/I` | `{311}` Rods | Host Audit |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `F1e12_T300K` | `1e+12` | 300 | 1.000 | 213.8 | 13149.0 | 1151/1047 | 0 | PASS |
| `F1e12_T340K` | `1e+12` | 340 | 0.858 | 129.7 | 8072.8 | 726/553 | 0 | PASS |
| `F1e12_T380K` | `1e+12` | 380 | 0.591 | 63.5 | 3861.7 | 405/283 | 0 | PASS |
| `F1e12_T420K` | `1e+12` | 420 | 0.387 | 40.0 | 2341.1 | 253/199 | 0 | PASS |
| `F1e12_T470K` | `1e+12` | 470 | 0.147 | 13.3 | 743.7 | 94/64 | 0 | PASS |
| `F1e12_T540K` | `1e+12` | 540 | 0.089 | 7.5 | 402.3 | 55/26 | 0 | PASS |
| `F1e14_T300K` | `1e+14` | 300 | 1.000 | 215.3 | 13526.8 | 1251/1142 | 0 | PASS |
| `F1e14_T340K` | `1e+14` | 340 | 1.000 | 219.4 | 13192.8 | 1290/1125 | 1 | PASS |
| `F1e14_T380K` | `1e+14` | 380 | 0.954 | 160.8 | 9835.4 | 937/784 | 0 | PASS |
| `F1e14_T420K` | `1e+14` | 420 | 0.687 | 89.3 | 5447.0 | 535/391 | 0 | PASS |
| `F1e14_T470K` | `1e+14` | 470 | 0.433 | 43.1 | 2582.9 | 324/216 | 0 | PASS |
| `F1e14_T540K` | `1e+14` | 540 | 0.239 | 20.2 | 1114.7 | 159/139 | 3 | PASS |
| `F1e16_T300K` | `1e+16` | 300 | 1.000 | 214.3 | 13509.7 | 1308/1152 | 0 | PASS |
| `F1e16_T340K` | `1e+16` | 340 | 0.998 | 233.8 | 14638.7 | 1280/1124 | 0 | PASS |
| `F1e16_T380K` | `1e+16` | 380 | 1.000 | 221.9 | 13550.4 | 1347/1201 | 2 | PASS |
| `F1e16_T420K` | `1e+16` | 420 | 0.993 | 208.8 | 12911.0 | 1162/1030 | 0 | PASS |
| `F1e16_T470K` | `1e+16` | 470 | 0.842 | 129.7 | 7972.4 | 800/601 | 0 | PASS |
| `F1e16_T540K` | `1e+16` | 540 | 0.445 | 54.0 | 3234.2 | 319/241 | 0 | PASS |

![Tc Phase Diagram](figures/figSi2_tc_phase_diagram.png)

## 3. Low-Energy 2 keV Ar $\rightarrow$ Si Surface Swelling, Oblique Ripples & Orchard Viscous Flow

- **Host Integer Conservation Audit:** `ALL PASS` (8/8 cells)
- **Max Extended Surface Volume Error:** `2.483e-10 Å^3`

| Case | Structure | $T$ (K) | $\theta$ (°) | $\eta\dot{\Phi}$ | $\langle h\rangle$ (Å) | $R_q$ (Å) | $h_a$ (Å) | Sputtered | Vol Err (Å$^3$) | Host Audit |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `sc_300K_0deg_orchON` | Single | 300 | 0 | 1e+23 | -0.528 | 0.094 | 22.8 | 38 | `1.47e-10` | PASS |
| `sc_300K_0deg_orchOFF` | Single | 300 | 0 | OFF | -0.515 | 0.184 | 21.7 | 54 | `2.48e-10` | PASS |
| `sc_300K_55deg_orchON` | Single | 300 | 55 | 1e+23 | -0.036 | 0.181 | 21.8 | 225 | `1.42e-10` | PASS |
| `sc_300K_55deg_orchOFF` | Single | 300 | 55 | OFF | -0.063 | 0.241 | 20.3 | 198 | `2.24e-10` | PASS |
| `sc_450K_0deg_orchON` | Single | 450 | 0 | 1e+23 | +0.116 | 0.212 | 3.9 | 60 | `1.48e-12` | PASS |
| `sc_700K_0deg_orchON` | Single | 700 | 0 | 1e+23 | +0.308 | 0.245 | 0.6 | 63 | `2.73e-12` | PASS |
| `poly_300K_0deg_orchON` | Poly | 300 | 0 | 1e+23 | -0.600 | 0.100 | 18.8 | 40 | `0.00e+00` | PASS |
| `poly_500K_0deg_orchON` | Poly | 500 | 0 | 1e+23 | -0.000 | 0.100 | 4.6 | 44 | `0.00e+00` | PASS |

![Surface Swelling and Orchard Flow](figures/figSi3_surface_swelling_orchard.png)

