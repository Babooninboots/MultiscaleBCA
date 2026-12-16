# Silicon_Phase4_Comprehensive_Benchmark

- **Total Runtime:** `98.93 s`
- **Suites Executed:** `he_bubbles`

## 4. $\mathrm{He} \rightarrow \mathrm{Si}$ Coupled Bubble Evolution, Shallow Blistering & Post-Anneal TDS

### 4.1 $0.1\text{--}40\text{ keV}$ $\mathrm{He} \rightarrow \mathrm{a\text{-}Si}$ SRIM-2013 Range Parity

| Case | $E$ (keV) | $R_p$ (Å) | $\Delta R_p$ (Å) | SRIM-2013 $R_p$ (Å) | Rel. Err | Backscatter $R_N$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `He_0p1keV_aSi` | 0.1 | **27.7** | 16.6 | 25.0 | +10.8% | 0.256 |
| `He_0p3keV_aSi` | 0.3 | **58.2** | 34.5 | 56.0 | +4.0% | 0.252 |
| `He_1keV_aSi` | 1.0 | **148.6** | 87.8 | 142.0 | +4.7% | 0.172 |
| `He_10keV_aSi` | 10.0 | **1172.0** | 495.8 | 1150.0 | +1.9% | 0.072 |
| `He_20keV_aSi` | 20.0 | **2145.7** | 791.3 | 2100.0 | +2.2% | 0.012 |
| `He_40keV_aSi` | 40.0 | **3942.6** | 1201.1 | 3780.0 | +4.3% | 0.004 |

### 4.2 Ultra-Low-Energy Shallow Blistering & Mid-Energy Nanocavity / TDS Annealing

- **Dual Integer Conservation Audit (Host $V-I$ & He Species):** `ALL PASS` (7/7 cells)
- **Max Dynamic-Surface Extended Volume Balance Error:** `4.802e-10 Å^3`

| Group | Case | $E$ (keV) | Anneal | $N_{\mathrm{bub}}$ | InBub / Outgas | Retained | Max $P$ (GPa) | LP SIAs | Bursts | Dual Audit |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| shallow_blister | `He_0p5keV_300K_surf` | 0.5 | As-Imp | 1 | 2 / 0 | 100.0% | 13.30 | 0 | 0 | PASS |
| shallow_blister | `He_1keV_300K_surf` | 1.0 | As-Imp | 1 | 1 / 0 | 100.0% | 0.87 | 0 | 0 | PASS |
| shallow_blister | `He_2keV_300K_surf` | 2.0 | As-Imp | 0 | 0 / 0 | 100.0% | 0.00 | 0 | 0 | PASS |
| nanocavity_anneal | `He_10keV_as_imp` | 10.0 | As-Imp | 1 | 1 / 0 | 100.0% | 0.87 | 0 | 0 | PASS |
| nanocavity_anneal | `He_10keV_anneal_650K` | 10.0 | 650 K/20s | 3 | 91 / 45 | 67.6% | 14.67 | 64 | 0 | PASS |
| nanocavity_anneal | `He_10keV_anneal_1100K` | 10.0 | 1100 K/300s | 0 | 0 / 138 | 0.0% | 0.00 | 63 | 0 | PASS |
| nanocavity_anneal | `He_10keV_tds_ramp` | 10.0 | Ramp 2.0 K/s | 0 | 0 / 144 | 0.0% | 0.00 | 74 | 0 | PASS |

![He-Si Coupled Bubbles and TDS](figures/figSi4_he_bubbles_and_tds.png)

