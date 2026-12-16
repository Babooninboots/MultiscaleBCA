# Master Summary: Anisotropic RCS & $k_i$ Defect Separation Matrix

This report compiles rigorous Wigner-Seitz Frenkel pair spatial separation ($L_{\text{sep}}^{\text{WS}}$) and replacement collision sequence (RCS) parameters across 9 target BCC and FCC metals.

## 1. Master Parameter Table (Grouped by Crystal Structure)

| Element | Struct | $a_0$ (Å) | $E_{d,\min}$ (eV) | $E_{d,\text{avg}}$ (eV) | $E_{m,1\text{D}}$ (eV) | $k_i^{\text{1D}}$ (Glide) | $\Delta R_{\text{glide}}$ (Å) | $k_i^{\text{3D}}$ (Ref) | Peak $L_{\text{sep}}^{\text{WS}}$ (Å) | Baseline (Å) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe** | BCC | 2.866 | 17.0 | 40.0 | 0.040 | `0.0050` | **6.05** | `0.0423` | 31.83 | 4.96 |
| **W** | BCC | 3.165 | 41.0 | 90.0 | 0.020 | `0.0023` | **15.05** | `0.0063` | 63.02 | 5.48 |
| **Mo** | BCC | 3.147 | 34.0 | 65.0 | 0.020 | `0.0015` | **7.94** | `0.0089` | 27.17 | 5.45 |
| **V** | BCC | 3.027 | 26.0 | 57.0 | 0.030 | `0.0015` | **3.90** | `0.0064` | 19.85 | 5.24 |
| **Ta** | BCC | 3.301 | 32.0 | 90.0 | 0.020 | `0.0016` | **8.58** | `0.0065` | 57.29 | 5.72 |
| **Cu** | FCC | 3.615 | 20.0 | 30.0 | 0.120 | `0.0091` | **5.46** | `0.0091` | 18.33 | 5.11 |
| **Pt** | FCC | 3.924 | 34.0 | 44.0 | 0.060 | `0.0024` | **5.23** | `0.0024` | 14.20 | 5.55 |
| **Ni** | FCC | 3.524 | 23.0 | 33.0 | 0.150 | `0.0101` | **5.44** | `0.0101` | 15.46 | 4.98 |
| **Au** | FCC | 4.078 | 34.0 | 43.0 | 0.060 | `0.0027` | **6.25** | `0.0027` | 20.27 | 5.77 |

## 2. BCC Metals: Crowdion Glide Dynamics (Fe, W, Mo, V, Ta)
BCC metals strongly exhibit 1D crowdion propagation along $\langle 111 \rangle$ (polar angle $\theta = 54.74^\circ$). Low migration barriers $E_{m,1\text{D}} \sim 0.005 - 0.04$ eV facilitate extended interstitial transport beyond the collision core.
- **Tungsten (W)** displays the largest single-crowdion separation ($L_{\text{sep}}^{\text{WS}} = 63.02\text{ \AA}$) and base glide offset ($\Delta R_{\text{glide}} = 15.05\text{ \AA}$) due to its exceptionally stiff lattice and small Peierls barrier.
- **Iron (Fe)**, **Molybdenum (Mo)**, **Tantalum (Ta)**, and **Vanadium (V)** form consistent 1D crowdions with glide parameters $k_i^{\text{1D}} \sim 0.0015 - 0.0050$.

![BCC Master Comparative Plot](rcs_ki_master_summary_bcc.png)

## 3. FCC Metals: Focuson Collision Sequences (Cu, Pt, Ni, Au)
FCC metals demonstrate close-packed focuson replacement sequences along $\langle 110 \rangle$ (polar angle $\theta = 90.0^\circ$) and secondary focusons along $\langle 100 \rangle$ (polar angle $\theta = 0.0^\circ$).
- Due to higher migration barriers ($E_{m,1\text{D}} = E_m \sim 0.06 - 0.15$ eV), long-range ballistic glide is heavily damped compared to BCC crowdions.
- All 4 FCC metals exhibit a highly uniform base glide offset of $\Delta R_{\text{glide}} = 5.2 - 6.3\text{ \AA}$, corresponding directly to $1.5 - 2.0$ nearest-neighbor atomic replacement steps.

![FCC Master Comparative Plot](rcs_ki_master_summary_fcc.png)

## 4. Comprehensive 9-Metal Comparison
![All Metals Master Comparative Plot](rcs_ki_master_summary.png)
