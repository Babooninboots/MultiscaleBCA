# Suite B Physics Verification Report (He->Metals, Isochronal Recovery & Extended Silicon)

## B1. Low-Energy He -> Metals (W, Fe, Cu, Ni, Ti)

### B1.1 Ballistic Projected Range & Particle Reflection
| Case | $Z$ | $E$ (eV) | $R_p$ (Å) | $\Delta R_p$ (Å) | Reflection $R_N$ | Ballistic Vacancies |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `W_100eV` | 74 | 100 | 27.5 | 14.8 | 0.635 | 0 |
| `W_500eV` | 74 | 500 | 58.5 | 35.2 | 0.547 | 0 |
| `W_1000eV` | 74 | 1000 | 89.7 | 49.9 | 0.482 | 36 |
| `Fe_100eV` | 26 | 100 | 17.5 | 10.7 | 0.427 | 43 |
| `Fe_500eV` | 26 | 500 | 48.9 | 26.9 | 0.338 | 271 |
| `Cu_500eV` | 29 | 500 | 48.7 | 28.2 | 0.367 | 201 |
| `Ni_500eV` | 28 | 500 | 45.0 | 25.0 | 0.400 | 191 |
| `Ti_500eV` | 22 | 500 | 73.1 | 40.1 | 0.280 | 337 |

### B1.2 Sub-Threshold 100 eV He -> W Self-Trapping/TM & Linear TDS Ramp + Poly Fe GB Bubbles
| Case | Bubbles | GB Bubbles | Trap Mutations | Loop Punches | Outgassed He | Host Audit |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `W_100eV_TM_ON_TDS` | 0 | 0 | 1 | 34 | 522 | PASS |
| `W_100eV_TM_OFF_TDS` | 0 | 0 | 0 | 0 | 538 | PASS |
| `W_100eV_TM_ON_RT` | 1 | 0 | 1 | 19 | 421 | PASS |
| `Fe_500eV_Poly_GB` | 44 | 10 (cov=0.00027) | 13 | 254 | 120 | PASS |

### B1.3 Anisotropic Crystallographic Loop Punching (0.8 keV He)
| Case | Surface | Aniso LP | Bubbles | Loop Punches | Punched SIAs | Surf-Escaped LP SIAs |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Ti_0001_AnisoON` | (0,0,1) | True | 89 | 136 | 142 | 0 |
| `Ti_1010_AnisoON` | (1,0,0) | True | 107 | 133 | 134 | 10 |
| `Ti_1010_AnisoOFF` | (1,0,0) | False | 97 | 191 | 194 | 0 |
| `W_111_AnisoON` | (1,1,1) | True | 44 | 53 | 54 | 12 |
| `W_100_AnisoON` | (1,0,0) | True | 46 | 32 | 32 | 0 |

![Suite B1 He Metals](figures/figB1_he_metals_suite.png)

## B2. Isochronal Annealing Resistivity Recovery (Stage I–V)
| Element | $E$ (keV) | $T_{\text{start}}$–$T_{\text{end}}$ (K) | $\Delta\rho_0$ ($\mu\Omega\cdot$cm) | Final $\Delta\rho/\Delta\rho_0$ | Peak Recovery $T$ (K) | Host Audit |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** | 50 | 20–1300 | 14.428 | 0.0000 | 853.0 | PASS |
| **W** | 50 | 20–2200 | 6.319 | 0.0000 | 20.0 | PASS |
| **Cu** | 50 | 20–1000 | 2.789 | 0.0000 | 626.7 | PASS |
| **Si** | 10 | 100–1100 | 2.838 | 0.0000 | 181.6 | PASS |

![Suite B2 Isochronal Recovery](figures/figB2_isochronal_resistivity_recovery.png)

## B3. Covalent Silicon Extended Physics ($T_d$, Dynamic Dechanneling, 900 K SPER & $d_{\text{NN}}$ SRV)
| Dechanneling Case | Ions | Amorph ON | Mean $R_p$ (Å) | Early $R_p$ (Å) | Late $R_p$ (Å) | $h_{a\text{-Si}}$ (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `6e13` | 15 | True | 883.7 | 1030.5 | 868.5 | 0.5 |
| `2.4e14` | 60 | True | 599.5 | 813.3 | 405.1 | 36.5 |
| `6e14` | 150 | True | 482.8 | 677.8 | 406.7 | 279.9 |
| `1e15` | 250 | True | 448.4 | 561.7 | 391.9 | 480.2 |
| `1e15_NoAmorph` | 250 | False | 805.7 | 858.0 | 764.1 | 0.0 |

- **900 K SPER Regrowth (120 s):** $h_{a\text{-Si}}$ receded from `312.3 Å` (as-implanted 300 K) to `0.0 Å`.

![Suite B3 Silicon Extended](figures/figB3_silicon_extended.png)