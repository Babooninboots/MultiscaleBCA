# Suite C1 Publication Evidence Report: Performance, Ballistic Kernel, Thermal Spike & Voxel-Free Polycrystal

## C1.1 OpenMP Strong Scaling, Bit-Determinism & Multi-Module Profiling (Sec 1, 8.2.3)
- **Deterministic `--seed 42` Cumulative Reproducibility:** `PASS (Bit-Identical)`

| Module / Physics Configuration (100 ions) | Wall Time (s) | ms / ion | Peak RSS (MB) |
| :--- | :---: | :---: | :---: |
| Single-Crystal Fe (10 keV) | 7.88 | 78.8 | 6.9 |
| Polycrystal Fe Ph0-4B (10 keV) | 9.45 | 94.5 | 20.4 |
| Fe + Dynamic Surface FFT (6 keV) | 1.45 | 14.5 | 6.4 |
| Covalent Si + 3D Amorph + Surf (2 keV Ar) | 1.64 | 16.4 | 5.9 |
| He -> Si Bubbles + Amorph + Surf (1 keV) | 3.11 | 31.1 | 6.3 |

![C1.1 Performance](figures/figC1_1_performance_and_scaling.png)

## C1.2 Ballistic Kernel Ablations (Sec 2.1–2.3)
| Oen-Robinson $w_{\text{loc}}$ | 10 keV B -> c-Si $\langle 100\rangle$ Mean $R_p$ (Å) | $\Delta R_p$ (Å) | $P_{90}$ Tail (Å) |
| :---: | :---: | :---: | :---: |
| 0.00 | 737.9 | 257.5 | 1019.6 |
| 0.25 | 768.4 | 295.4 | 1107.4 |
| 0.50 | 815.6 | 305.3 | 1186.5 |
| 0.75 | 841.3 | 366.0 | 1304.2 |
| 1.00 | 923.2 | 403.4 | 1456.0 |

- **100 keV Fe Thermal Dechanneling $R_p$:** Amorphous `314.3 Å`, Cryst 77 K `2375.7 Å`, Cryst 300 K `1789.9 Å`, Cryst 900 K `1084.7 Å`.

![C1.2 Ballistic Kernel](figures/figC1_2_ballistic_kernel_ablations.png)

## C1.3 Thermal Spike Expansion, Overlap Gates & Core-Shell Separation (Sec 3.1–3.3)
- **50 keV Fe Mean Molten Core Volume:** `300 K` = `12219 Å³` (`n=503`) vs `900 K` = `26635 Å³` (`n=271`, `+118.0%`, archived in `c1_3_thermal_spike_volumes.csv`).

| Case | Overlap Mode | Mean V | Mean I | Max $|V-I|$ Drift | Mean Max SIA Clust | Total SIA Loops ($n>6$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `Fe_150keV` | `main (0,0)` | 247.1 | 247.1 | 0 | 6.0 | 1 |
| `Fe_150keV` | `main+inter (1,0)` | 257.2 | 257.2 | 0 | 9.8 | 14 |
| `Fe_150keV` | `main+intra (0,1)` | 291.0 | 291.0 | 0 | 47.4 | 50 |
| `Fe_150keV` | `full (1,1)` | 287.0 | 287.0 | 0 | 46.5 | 50 |
| `W_500keV` | `main (0,0)` | 389.4 | 389.4 | 0 | 6.3 | 5 |
| `W_500keV` | `main+inter (1,0)` | 471.6 | 471.6 | 0 | 49.8 | 24 |
| `W_500keV` | `main+intra (0,1)` | 534.0 | 534.0 | 0 | 152.0 | 59 |
| `W_500keV` | `full (1,1)` | 597.0 | 597.0 | 0 | 175.3 | 87 |

![C1.3 Thermal Spike & Overlap](figures/figC1_3_thermal_spike_and_overlap.png)

## C1.4 Voxel-Free Analytical Polycrystal Scaling & Phase 4B Co-Evolution (Sec 4.1–4.3)
| Mean Grain Size $d_g$ (nm) | Scaled Box $L$ (nm) | Actual Peak RSS (MB) | Dense 1.5 Å Voxel Array (MB) | Memory Compression |
| :---: | :---: | :---: | :---: | :---: |
| 10 | 38 | **27.1** | 193.5 | `7.1×` |
| 30 | 116 | **23.7** | 5224.6 | `220.1×` |
| 100 | 385 | **23.9** | 193503.9 | `8093.0×` |
| 300 | 1155 | **25.5** | 5224605.6 | `204855.1×` |
| 500 | 1925 | **23.8** | 24187988.7 | `1018441.6×` |

### Phase 4B Rebake Trigger Comparison (50 keV Fe, 600 K, 120 ions)
| Rebake Mode | Max $|\Delta r|$ (Å) | Dissolved Grains | GB Abs V | GB Abs I | Wall Time (s) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Frozen_NoRebake` | 0.000 | 0 | 1113 | 6547 | 65.46 |
| `FixedInterval_50` | 1.198 | 0 | 1351 | 6595 | 66.44 |
| `Hybrid_Disp0.25a0` | 1.259 | 0 | 1224 | 6741 | 66.50 |

![C1.4 Voxel-Free Polycrystal](figures/figC1_4_voxel_free_polycrystal.png)