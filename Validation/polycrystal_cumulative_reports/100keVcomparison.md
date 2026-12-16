

Based on direct `1`-ion, `2`-ion (`--gb-rebake 1`), and `6`-ion timed probes on this machine for `900×900×900 Å³` (`90 nm` cube, `413` grains from `3×`-scaled [POLY_30.seed](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30.seed), `mean d_g = 120.3 Å`) and the `100`-ion `30 nm` baseline in [report.md](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/report.md), a `100`-ion `Fe + W` comparison across both versions takes roughly **~7–8 minutes total** sequentially.

### 1. Measured Component Timings (`100 keV`, `dt_event = 0.02 s`)

| Component (`900×900×900 Å³`, `413` grains)                   | Current (`Voxel-Free`)                     | `20261113` (`--gb-voxel 1.5`, default)      | `20261113` (`--gb-voxel 2.0`)                 |
|:------------------------------------------------------------ |:------------------------------------------:|:-------------------------------------------:|:---------------------------------------------:|
| **Voxel grid / Peak RAM**                                    | `0 MB` voxel (`1 MB` hint) / `40–48 MB`    | `216M` voxels (`2,471 MB`) / **`2,521 MB`** | `91.1M` voxels (`1,042 MB`) / **`~1,090 MB`** |
| **Patches / Facets**                                         | `64,738` / `4,134` (`eff_patch = 22.5 Å`)  | `232,060` / `2,761` (`patch = 12.0 Å`)      | `220,821` / `2,746` (`patch = 12.0 Å`)        |
| **Phase 0 startup**                                          | **`~0.7–0.9 s`**                           | **`~48.2 s`**                               | **`~20.0–20.5 s`**                            |
| **Phase 4B rebake** (`--gb-rebake 50`, ×2 in `100` ions)     | **`~0.26 s`** each (`~0.5 s` total)        | **`~4.9 s`** each (`~9.7 s` total)          | **`~2.6 s`** each (`~5.2 s` total)            |
| **Early per-ion step** (ions `2–6`, `--control-box 900,900`) | **Fe:** `0.94 s/ion` · **W:** `0.47 s/ion` | *(expected `~0.85–1.2 s` Fe / `~0.6 s` W)*  | **Fe:** `0.81 s/ion` · **W:** `0.60 s/ion`    |

*(For reference, in the `100`-ion `300×300 Å²` run from [report.md](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/report.md), higher late-ion overlap/TEM density brought full `100`-ion averages to `~1.18 s/ion` (Fe) and `~0.60 s/ion` (W) on `current`, and `~1.21 s/ion` (Fe) / `~0.62 s/ion` (W) on `20261113`.)*

---

### 2. Estimated Total Runtime (`100` Ions per Run)

| Comparison Setup                                                                                  | Current Fe  | Current W  | `20261113` Fe (`1.5 Å` / `2.0 Å`) | `20261113` W (`1.5 Å` / `2.0 Å`) | **4-Run Total**                                             |
|:------------------------------------------------------------------------------------------------- |:-----------:|:----------:|:---------------------------------:|:--------------------------------:|:-----------------------------------------------------------:|
| **A. `100` ions, `--control-box 900,900`** *(9× lower fluence, sparse overlaps)*                  | `~95–110 s` | `~48–56 s` | `~143–158 s` / `~110–125 s`       | `~118–123 s` / `~85–90 s`        | **`~6.8–7.3 min`** (`1.5 Å`) / **`~5.7–6.2 min`** (`2.0 Å`) |
| **B. `100` ions, `--control-box 300,300`** *(same `30 nm` spread & `1.11×10¹³ ions/cm²` fluence)* | `~120 s`    | `~62 s`    | `~179 s` / `~147 s`               | `~120 s` / `~87 s`               | **`~8.0 min`** (`1.5 Å`) / **`~6.9 min`** (`2.0 Å`)         |

---

### 3. Caveats That Change Runtime Significantly

1. **If scaling ions `9×` (`900` ions) to keep `1.11×10¹³ ions/cm²` across `--control-box 900,900`:** Lower-bound linear extrapolation alone is `~15 min` (Fe) and `~8–9 min` (W) per version (`~46+ min` combined), and actual time will be noticeably longer as cumulative defect/cluster lookups grow over `900` cascades (`18` rebakes).
2. **If building `900×900×900 Å³` by tiling `POLY_30.seed` `3×3×3` (`11,151` grains, keeping `d_g = 4 nm`) instead of scaling `3×` (`--poly-scale 3.0`, `413` grains):** `20261113`'s `bake_voxel_grid()` loops over all seeds per voxel (`O(N_voxels · N_grains)`), scaling its `~48.2 s` (`1.5 Å`) startup by `27×` to **~22 minutes just for initialization** (`~9 min` at `2.0 Å`), plus slower rebakes.
3. **Adaptive patch floor on `current`:** [PolyCrystalTopology.cpp](file:///g:/Files/Projects/BCA_Simulator/src/target/PolyCrystalTopology.cpp#L270-L273) clamps `effective_patch_size = max(patch_size, max_dim / 40.0)` (`22.5 Å` at `900 Å`), producing `64,738` patches on `current` vs `232,060` (`1.5 Å`) / `220,821` (`2.0 Å`) at fixed `12 Å` on `20261113`.
4. **Input compatibility reminders for `20261113`:** Use the pre-scaled `900×900×900 Å³` seed file and [POLY_30_0based.euler](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30_0based.euler) (since `20261113` lacks `--poly-scale` and 1-based Euler re-indexing), and use `--no-auto-box-cap` on `current` if matching the full lateral box.
