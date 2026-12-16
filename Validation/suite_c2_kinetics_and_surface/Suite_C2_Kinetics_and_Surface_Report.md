# Suite C2 Publication Evidence Report: Cumulative Kinetics, Dynamic Surface PDE, EoS & V&V Scorecard

## C2.1 Cumulative Kinetics & FCC $\gamma_{\text{SFE}}$ Ablations (Sec 5.1–5.3)
| Material | $\gamma_{\text{SFE}}$ (mJ/m²) | Voids | SFTs | Vac Frank | Vac Perf | SIA Frank | SIA Perf | SIA Glissile Frac |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 316L (20) | 20 | 94 | 6 | 8 | 11 | 66 | 81 | 0.55 |
| Cu (45) | 45 | 100 | 20 | 4 | 6 | 62 | 52 | 0.46 |
| Ni (125) | 125 | 108 | 9 | 10 | 12 | 15 | 88 | 0.85 |
| Al (166) | 166 | 333 | 8 | 1 | 7 | 19 | 98 | 0.84 |

![C2.1 Kinetics & SFE](figures/figC2_1_kinetics_and_sfe_ablations.png)

## C2.2 2D Dynamic Surface Height Field & Spectral PDE Ablations (Sec 6.1–6.2)
| BH Case | Angle (deg) | BH Amp | $R_q$ (Å) | $\langle h\rangle$ (Å) | 2D FFT PSD $P_\parallel / P_\perp$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `0deg_BH_ON` | 0.0 | 1.0 | 0.166 | -0.924 | 1.670 |
| `55deg_BH_ON` | 55.0 | 1.0 | 0.302 | -0.146 | 1.256 |
| `80deg_BH_ON` | 80.0 | 1.0 | 0.403 | 0.916 | 1.087 |
| `55deg_BH_OFF` | 55.0 | 0.0 | 0.254 | -0.215 | 0.943 |

- **77 K Cryogenic Downhill Funneling:** OFF `Rq=0.369 Å, MaxSlope=0.107` vs ON `Rq=0.331 Å, MaxSlope=0.162` (Vol Err `5.12e-13 Å³`).
- **950 K Polycrystal GB Grooving & Diff Sputtering:** OFF `Rq=0.0000 Å` vs ON `Rq=1.0000 Å, Rz=4.1000 Å`.

![C2.2 Surface PDE](figures/figC2_2_surface_pde_ablations.png)

## C2.3 Native C++20 Verification Scorecard, Carnahan-Starling EoS & Applicability Boundaries (Sec 7.2.1, 8.1, 9.1)
| C++20 Test Binary | Live Result | Wall Time (s) |
| :--- | :---: | :---: |
| `test_milestone1.exe` | **PASS** | 10.49 |
| `test_milestone2.exe` | **PASS** | 12.36 |
| `test_milestone3.exe` | **PASS** | 27.30 |
| `test_high_temp_enhancements.exe` | **PASS** | 0.04 |
| `test_surface_heightfield.exe` | **PASS** | 20.83 |
| `test_silicon_diamond.exe` | **PASS** | 45.72 |
| `test_he_silicon_bubbles.exe` | **PASS** | 111.91 |
| `test_he_metals_bubbles.exe` | **PASS** | 24.02 |

![C2.3 EoS & Applicability](figures/figC2_3_eos_and_applicability_boundary.png)