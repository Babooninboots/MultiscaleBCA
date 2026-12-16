# 90 nm (`900×900×900 Å³`) Cumulative Radiation Performance & Scaling Report: `100 keV` vs `500 keV` (`Current` vs `20261113`)

**Date:** 2026-11-14  
**Builds Evaluated:**
- **Current (`Voxel-Free Analytical Laguerre-Voronoi`):** [`build/Release/bca_simulator.exe`](file:///g:/Files/Projects/BCA_Simulator/build/Release/bca_simulator.exe)
- **`20261113` Backup (`Dense PolyVoxel Grid`, upgraded to `uint32_t` patch IDs):** [`BCA_backup_20261113/build/Release/bca_simulator.exe`](file:///g:/Files/Projects/BCA_Simulator/BCA_backup_20261113/build/Release/bca_simulator.exe)

---

## Executive Summary

Raising the incident ion energy from `100 keV` to `500 keV` on the scaled `900×900×900 Å³` (`90 nm`, `413` grains) polycrystalline target **does not increase relative runtime disparity** between `20261113` and `current`—instead, **relative disparity drops sharply**, while **absolute time difference ($\Delta t = T_{20261113} - T_{\text{current}}$) increases only modestly for short/medium runs (`N ≤ 100`) and converges downward at larger ion counts**:

- **Relative disparity ($T_{20261113} / T_{\text{current}}$) drops sharply at `500 keV`:**
  - At `100` ions (`--gb-rebake 50`), `20261113` at its default `--gb-voxel 1.5` drops from **`~2.2×–2.8×` (`Fe`)** and **`~2.6×–4.0×` (`W`)** at `100 keV` down to **`1.36×` (`+36%`, `Fe`)** and **`1.46×` (`+46%`, `W`)** at `500 keV`.
  - With `--gb-voxel 2.0`, `100`-ion disparity drops from **`1.54×` (`Fe`) / `2.06×` (`W`)** at `100 keV` down to **`1.16×` (`Fe`) / `1.19×` (`W`)** at `500 keV`.
  - Over `900` ions (`1.5 Å`), asymptotic disparity drops from **`~2.3×` (`Fe`) / `~3.1×` (`W`)** at `100 keV` to **`1.24×` (`Fe`) / `1.29×` (`W`)** at `500 keV`.
- **Per-ion cascade + TEM work shows zero divergence (`Δ ≈ 0`):** Increasing energy `5×` multiplies steady per-ion compute by **`4.06×–4.07×` (`Fe`: `0.90 → 3.66–3.67 s/ion`)** and **`4.80×–5.29×` (`W`: `0.47–0.49 → 2.34–2.46 s/ion`)**, yet `current` and `20261113` (`2.0 Å` and `1.5 Å`) track within cascade-to-cascade noise—even when packing `20` `500 keV` cascades into a `9×` tighter `--control-box 300,300` footprint.
- **Why absolute $\Delta t$ bumps modestly near `N ≈ 20–100`:** Phase 0 dense grid construction is fixed (`~48.2 s` at `1.5 Å`, `~20.3 s` at `2.0 Å` vs `~0.7–0.9 s` in `current`), but deeper/wider `500 keV` cascades absorb interstitials across more grains earlier, saturating Phase 4B incremental rebakes (`--gb-rebake 50`) to full-grid rebuild cost **by ion `20`** (`+49.72 s` @ `1.5 Å`, `+20.56 s` @ `2.0 Å`, vs `+19.75 s` / `+11.65 s` at `100 keV`). Meanwhile `current`'s analytical hint-grid refresh stays **`~0.24–0.26 s`** across both energies.
- **Memory & facet advantage persists unchanged:** Across all `90 nm` runs, `current` held **`41.6–73.4 MB`** peak working set (`0 MB` voxel RAM, `1 MB` hint grid) vs **`~1,088–1,130 MB`** (`2.0 Å`) and **`~2,519–2,561 MB`** (`1.5 Å`) in `20261113`—a **`97.3%` peak RAM reduction** at `1.5 Å`—while resolving all **`4,134`** analytical Laguerre facets vs `2,746–2,761` voxel-sampled facets.

![100-Ion Component Decomposition and Disparity Flip](figures/fig1_component_scaling_100_vs_500keV.png)

---

## 1. Benchmark Setup & Architectural Parity

### 1.1 Target Geometry & `uint32_t` Patch Upgrade
All `90 nm` tests used the `413`-grain microstructure from [`POLY_30.seed`](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30.seed) (`0..300 Å` base cube, `mean d_g = 40.11 Å`) homothetically scaled `3×` to `900×900×900 Å³` (`mean d_g = 120.324 Å`):
- **Current build:** Ingests [`POLY_30.seed`](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30.seed) and 1-based [`POLY_30.euler`](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30.euler) directly via `--poly-scale 3.0 --no-auto-box-cap`, automatically re-indexing raw grain IDs `1..413 → 0..412`. Its adaptive patch rule in [`PolyCrystalTopology.cpp`](file:///g:/Files/Projects/BCA_Simulator/src/target/PolyCrystalTopology.cpp) sets `effective_patch_size = max(12.0, 900.0 / 40.0) = 22.5 Å`, yielding **`64,738` sparse 32-bit patches** across **`4,134` facets**.
- **`20261113` build (`uint32_t` patch IDs):** Uses a pre-scaled `900×900×900 Å³` seed file and 0-based [`POLY_30_0based.euler`](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30_0based.euler). Following the `uint16_t → uint32_t` patch ID upgrade (`INVALID_PATCH_ID = 0xFFFFFFFFu`, `MAX_ACTIVE_PATCHES = 0x7FFFFFFEu`), `20261113` cleanly allocates **`232,060` patches across `2,761` facets** at default `--gb-voxel 1.5` (`600³ = 216,000,000` voxels, `2,471 MB`) and **`220,821` patches across `2,746` facets** at `--gb-voxel 2.0` (`450³ = 91,125,000` voxels, `1,042 MB`), without `uint16_t` overflow.

### 1.2 Matched Physics & CLI Parameters
To isolate energy (`100 keV` vs `500 keV`) and box-scale effects cleanly from `30 nm` baselines ([report.md](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/report.md) and [100keVcomparison.md](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/100keVcomparison.md)):
- **Common flags:** `--cumulative --delta-t 0.02 --control-box 900,900 --temp 300 --evol-mode 1` (Unbounded Open Medium, `dt_event = 0.02 s`, `T = 300 K`; `--no-auto-box-cap` added on `current`, `--gb-voxel 1.5` or `2.0` on `20261113`).
- **Fe (`Z=26`):** `M = 55.845`, `ρ = 7.874 g/cm³`, `a₀ = 2.866 Å`, `Ed_min = 17.0 eV`, `b_arc = -0.568`, `c_arc = 0.286`, `--r-glide 6.05`.
- **W (`Z=74`):** `M = 183.84`, `ρ = 19.25 g/cm³`, `a₀ = 3.165 Å`, `Ed_min = 41.0 eV`, `b_arc = -0.564`, `c_arc = 0.119`, `--r-glide 15.05`.

> [!NOTE]
> **Effect of `--auto-box-cap` on `current`:** When `--control-box` and `--no-auto-box-cap` are *omitted*, [`SimulationConfig::compute_energy_box_cap_A`](file:///g:/Files/Projects/BCA_Simulator/src/core/SimulationConfig.hpp#L132-L136) evaluates $L_{\text{cap}} = 200\,(E_{\text{ion}}/50\text{ keV})^{0.40}$, capping the irradiated footprint at **`263.9 Å`** (`100 keV`) vs **`502.4 Å`** (`500 keV`). Fixing `--control-box 900,900 --no-auto-box-cap` removes that confounding variable so both builds simulate the full `90 nm` cross-section identically.

---

## 2. Three-Component Runtime Scaling Analysis

The runtime difference $T_{20261113} - T_{\text{current}}$ splits cleanly into three independent terms:

$$T(N) = T_{\text{Phase 0}} + N \cdot t_{\text{ion}} + \sum_{k=1}^{\lfloor N / I_{\text{rebake}} \rfloor} t_{\text{rebake}}(k \cdot I_{\text{rebake}})$$

### 2.1 Phase 0 Initialization (Energy-Invariant Fixed Tax)
In `20261113`, `bake_voxel_grid()` evaluates all `413` Laguerre seeds across every voxel ($O(N_{\text{voxels}} \cdot N_{\text{grains}})$), independent of ion energy or species:
- **`current`:** `~0.69–0.87 s` (`64³` = `262,144` hint cells + analytical neighbor planes).
- **`20261113 @ 2.0 Å` (`91.125M` voxels):** `~20.0–20.5 s` (`~25×` slower init).
- **`20261113 @ 1.5 Å` (`216M` voxels, default):** `~48.2 s` (`~60×` slower init).

Because Phase 0 is constant in seconds (`+19.5 s` at `2.0 Å`, `+47.4 s` at `1.5 Å`), its relative weight shrinks `~4–5×` as ion energy rises from `100 keV` to `500 keV`.

### 2.2 Steady Per-Ion Cascade + TEM Cost (`4.1×–5.3×` Higher at `500 keV`, Zero Divergence)

![Measured Wall Time vs Ion Count and Marginal Per-Ion Speed](figures/fig2_ion_scaling_and_overlap.png)

Across sequential `1`-, `5`/`6`-, `20`-, and `50`-ion runs (without rebakes), wall time $T(N)$ scales cleanly linearly with **virtually identical slopes across builds** (`ions 6..20` steady marginal rate at `500 keV`; `ions 7..20` at `100 keV`):

| Material & Energy | `current` (`s/ion`) | `20261113 @ 2.0 Å` (`s/ion`) | `20261113 @ 1.5 Å` (`s/ion`) | `500 / 100 keV` Time Scaling | `500 / 100 keV` Vac Ratio (`20` ions) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Fe `100 keV` (`900×900`)** | `0.901` (`21..50`: `0.998`) | `0.901` (`21..50`: `1.046`) | `1.111` (`2..20` avg) | `1.00×` | `1.00×` (`~5.1–5.3k` V) |
| **Fe `500 keV` (`900×900`)** | `3.670` | `3.659` | `3.527` | **`4.07×`** (`cur`) / **`4.06×`** (`2.0 Å`) | **`3.68×`** (`19.09k` / `5.19k`) |
| **Fe `500 keV` (`300×300` ovlp)** | `3.656` (`20`-ion net) | `3.563` (`20`-ion net) | — | Matches `900×900` | `19.12k` / `19.31k` V |
| **W `100 keV` (`900×900`)** | `0.466` | `0.488` | `0.497` (`20`-ion net) | `1.00×` | `1.00×` (`~1.31–1.77k` V) |
| **W `500 keV` (`900×900`)** | `2.464` | `2.340` | `2.148` | **`5.29×`** (`cur`) / **`4.80×`** (`2.0 Å`) | **`7.07×`** (`cur`: `9.27k` / `1.31k`) |

Key architectural findings:
1. **Why `W` scales steeper with energy (`5.29×`) than `Fe` (`4.07×`):** Lighter `Fe` (`Z=26`) loses a larger fraction of `500 keV` kinetic energy to Lindhard electronic stopping (`Vac` grows `~3.64×–3.68×`), whereas heavy `W` (`Z=74`) retains higher nuclear stopping (`Vac` grows `~5.52×–7.07×`).
2. **Dense `2.47 GB` array lookup vs analytical hint grid:** Even at `500 keV` where every BCA step invokes [`PolycrystallineTarget::get_collision_partners`](file:///g:/Files/Projects/BCA_Simulator/src/target/PolycrystallineTarget.cpp#L79-L88) → `topology.get_voxel_at(p.pos)`, `20261113`'s sequential cache-localized indexing into its `1.04–2.47 GB` array incurs **no per-ion slowdown** relative to `current`'s `64³` hint grid + analytical Laguerre neighbor checks (`current` and `20261113` stay within `0%–13%`, actually slightly favoring `20261113` on those `20`-ion draws).
3. **High-density cascade overlap does not induce divergence:** Forcing all `20` `500 keV` `Fe` cascades into `--control-box 300,300` (`9×` higher defect density, `Δρ = 4.29–4.39 μΩ·cm` vs `0.47–0.49 μΩ·cm`) left per-ion times virtually untouched (`73.82 s` `current`, `91.76 s` `20261113 @ 2.0 Å`, vs `72.52 s` / `92.09 s` on `900×900`).

### 2.3 Phase 4B Incremental Rebake Saturation (`100 keV` vs `500 keV`)

![Phase 4B Rebake Saturation and 20-Ion Damage Evolution](figures/fig3_phase4b_rebake_saturation.png)

Using matched RNG pairs (`--ions N --gb-rebake N` vs `--gb-rebake 0` / default `50`), where the `N` cascades and defect totals are bit-identical and only the single Phase 4B call in [`CascadeEngine.cpp`](file:///g:/Files/Projects/BCA_Simulator/src/engine/CascadeEngine.cpp#L1769-L1808) differs:

| Build & Voxel Grid | Ion `2` Rebake (`Fe 100` → `Fe 500 keV`) | Ion `20` Rebake (`100 keV W / Fe` → `500 keV Fe`) | Ion `50` Rebake (`Fe 100 keV`) | Full-Box Phase 0 Cap |
| :--- | :---: | :---: | :---: | :---: |
| **`current` (Hint + Planes)** | `~0.26 s` → **`0.24 s`** | `~0.24 s` (`500 keV` within jitter) | `~0.25 s` | `~0.7–0.9 s` |
| **`20261113 @ 2.0 Å` (`450³`)** | `~2.6 s` → **`5.89 s`** (`2.26×`) | `—` / **`11.65 s`** → **`20.56 s`** | **`15.01 s`** | `~20.5 s` |
| **`20261113 @ 1.5 Å` (`600³`)** | `~4.9 s` → **`~14.5 s`** (`~3.0×`) | **`13.01 s`** (`W`) / **`19.75 s`** (`Fe`) → **`49.72 s`** | *(bounded `≤ 49.7 s`)* | `~48.2 s` |

Because a `500 keV` cascade ranges deep across multiple grain layers and absorbs `~17,600–18,900` interstitials into grain boundaries over just `20` ions (vs `~2,155` in `100 keV W` and `~5,113–5,226` in `100 keV Fe`), `active_grain_ids` touches almost the entire box by **ion `20`**, causing `20261113`'s incremental voxel rebake to hit **full-grid rebuild cost (`20.56 s` @ `2.0 Å`, `49.72 s` @ `1.5 Å`)** earlier than at `100 keV`. Conversely, `current` recomputes only analytical neighbor planes and its `64³` hint grid in [`incremental_active_shells_rebake`](file:///g:/Files/Projects/BCA_Simulator/src/target/PolyCrystalTopology.cpp#L843-L881) in `~0.24 s`.

---

## 3. Projected Multi-Ion Totals & Memory / Topology Tradeoff

![Projected Disparity Horizon N=25..900 and Peak Memory Footprint](figures/fig4_horizon_and_memory_footprint.png)

Combining measured Phase 0, steady per-ion rates, and Phase 4B costs under default `--gb-rebake 50` (every `50` ions):

### 3.1 `100`-Ion Comparison (`2` Phase 4B Rebakes)

| Scenario (`900×900×900 Å³`) | `current` Total | `20261113 @ 2.0 Å` Total (`Δt` / Ratio) | `20261113 @ 1.5 Å` Total (`Δt` / Ratio) |
| :--- | :---: | :---: | :---: |
| **Fe `100 keV` (`100` ions)** | **`91.3 s`** | `140.6 s` (**`+49.3 s`**, `1.54×`) | `198.7–255.7 s`\* (**`+107–164 s`**, **`2.2×–2.8×`**) |
| **Fe `500 keV` (`100` ions)** | **`368.2 s`** (`6.1 m`) | `427.5 s` (`7.1 m`, **`+59.3 s`**, `1.16×`) | `500.3 s` (`8.3 m`, **`+132.1 s`**, **`1.36×`**) |
| **W `100 keV` (`100` ions)** | **`48.0 s`** | `98.8 s` (**`+50.8 s`**, `2.06×`) | `123.9–194.3 s`\* (**`+76–146 s`**, **`2.6×–4.0×`**) |
| **W `500 keV` (`100` ions)** | **`247.8 s`** (`4.1 m`) | `295.1 s` (`4.9 m`, **`+47.3 s`**, `1.19×`) | `362.4 s` (`6.0 m`, **`+114.6 s`**, **`1.46×`**) |

*\*Note: `100 keV @ 1.5 Å` `100`-ion ranges reflect the exact measured ion-20 rebake lower bound (`19.75 s` Fe, `13.01 s` W) and the full `600³` rebuild cap (`48.2 s` per rebake).*

### 3.2 High-Fluence `900`-Ion Horizon (`18` Rebakes at `--gb-rebake 50`, `1.5 Å`)
Matching `30 nm` fluence across the `9×` larger `900×900 Å²` area requires `900` ions:
- **Fe (`100 keV`):** `current ~13.6 min` vs `20261113 @ 1.5 Å ~30.8 min` (**`~2.26×`** assuming rebakes saturate by ion `100+`).
- **Fe (`500 keV`):** `current ~55.1 min` vs `20261113 @ 1.5 Å ~68.6 min` (**`1.24×`**, `+13.5 min`).
- **W (`100 keV`):** `current ~7.1 min` vs `20261113 @ 1.5 Å ~22.1 min` (**`~3.13×`**).
- **W (`500 keV`):** `current ~37.0 min` vs `20261113 @ 1.5 Å ~47.9 min` (**`1.29×`**, `+10.9 min`).

### 3.3 Memory & Patch Capacity Scaling
- **Peak Working Set:** `current` stays between **`41.6–73.4 MB`** across all `90 nm` runs (`100` & `500 keV`, up to `50` ions), virtually unchanged from the `30 nm` baseline (`41.2–52.2 MB`), whereas `20261113` rises `~27×` from `85.6–95.5 MB` (`30 nm`) to **`2,519–2,561 MB`** at default `1.5 Å` (`1,088–1,130 MB` at `2.0 Å`).
- **Facet & Patch Quality:** Because `mean d_g` scales to `120.32 Å` (`~12 nm` grains), `20261113` still drops ~33% of geometric grain boundaries (`2,746–2,761` vs `4,134` facets) near voxel-quantized junctions while inflating patch count `~3.6×` (`232,060` vs `64,738`).

---

## 4. Microstructure & GB Absorption Parity (`20`-Ion Snapshot)

Direct `20`-ion comparisons confirm consistent primary damage generation alongside known `100 keV W` analytical-vs-voxel GB sink differences:

| Case (`20` Ions, `900×900`) | Surviving V | Surviving I | GB Absorbed V (`%`) | GB Absorbed I (`%`) | Total Clusters (`Max`) | $\Delta\rho$ (`μΩ·cm`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe `100 keV` (`cur` / `2.0Å` / `1.5Å`)** | `5,190` / `5,324` / `5,047` | `583` / `663` / `632` | `7.4%` / `7.8%` / `13.8%` | `89.6%` / `88.5%` / `89.2%` | `407` (`178`) / `469` (`215`) / `458` (`229`) | `0.126` / `0.131` / `0.124` |
| **Fe `500 keV` (`cur` / `2.0Å` / `1.5Å`)** | `19,093` / `19,363` / `18,790` | `2,565` / `3,004` / `3,296` | `8.1%` / `11.5%` / `10.0%` | `88.1%` / `86.5%` / `84.2%` | `1,793` (`349`) / `2,053` (`351`) / `2,146` (`289`) | `0.472` / `0.488` / `0.482` |
| **W `100 keV` (`cur` / `2.0Å` / `1.5Å`)** | `1,311` / `1,765` / `1,457` | `85` / `96` / `113` | `37.7%` / `32.4%` / `35.8%` | `96.0%` / `96.3%` / `95.0%` | `106` (`113`) / `122` (`118`) / `114` (`116`) | `0.041` / `0.055` / `0.046` |
| **W `500 keV` (`cur` / `2.0Å` / `1.5Å`)** | `9,268` / `9,735` / `10,156` | `300` / `305` / `398` | `8.5%` / `11.8%` / `5.4%` | `97.0%` / `97.2%` / `96.3%` | `367` (`374`) / `495` (`336`) / `486` (`343`) | `0.281` / `0.295` / `0.310` |

- **Bulk Fe damage parity:** At `500 keV`, surviving vacancies (`19,093` vs `18,790–19,363`, **`±1.6%`**) and resistivity increments (`0.472` vs `0.482–0.488 μΩ·cm`) agree closely across builds.
- **Depth-driven GB sink transition in W:** At `100 keV`, shallow W cascades lose `32%–38%` of vacancies to near-surface GBs (`current`'s `4,134` analytical facets capturing `37.7%` vs `32.4%` on `2.0 Å` voxels). At `500 keV`, deeper penetration shifts vacancy creation inside the `12 nm` grain interiors, cutting `gbV%` to `5.4%–11.8%` while `96%–97%` of mobile `15.05 Å` crowdions still reach grain boundaries.

---

## 5. Practical Benchmark Takeaways

1. **Expect shorter *relative* speedups at higher keV, but huge absolute time & RAM savings across multi-hundred-ion campaigns:** Even though relative overhead narrows from `~2.2×–4.0×` (`100 keV`) to `~1.36×–1.46×` (`500 keV`) at `100` ions, `current` eliminates **`~2.5 GB` RAM**, **`~48 s` Phase 0 wait**, and **`~50 s` per Phase 4B rebake** (saving `~11–14 minutes` on `900`-ion `500 keV` runs without `--gb-rebake 0`).
2. **If running `20261113` at `90 nm` for physics comparison:** Passing `--gb-voxel 2.0` reduces `20261113` peak RAM (`2.55 GB → 1.12 GB`) and rebake overhead (`49.7 s → 20.6 s`) with minimal runtime per-ion impact (`~3.66 s/ion` Fe, `~2.34 s/ion` W); avoid `3×3×3` periodic tiling (`11,151` grains) on `20261113`, which multiplies its `O(N_voxels · N_grains)` bake by `27×`.
3. **Always lock `--control-box 900,900 --no-auto-box-cap` when benchmarking `current` against older fixed-box builds** at `500 keV`, otherwise `L_cap(500 keV) = 502.4 Å` will alter lateral irradiation area and implied fluence/ion counts.

---

## Appendix: Complete Measured Probe Ledger (`900×900×900 Å³`)

All runs exited with status `0` and exact global mass conservation ($\sum V = \sum I$). Output logs for `500 keV` and `20`/`50`-ion runs reside under the scratch run folder (`scratch\p500`).

### A.1 `100 keV` Timed Probes

| Run Tag | Build / Voxel | Material | Ions | Flags | Wall Time (s) | Peak RAM (MB) | Surviving V / I |
| :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: |
| `Fe_cur_1` | `current` | Fe | `1` | default | `1.63` | `47.3` | — |
| `Fe_cur_6` | `current` | Fe | `6` | default | `6.35` | `47.6` | — |
| `Fe_cur_100_20` | `current` | Fe | `20` | default | `18.963` | `47.1` | `5,190 / 583` |
| `Fe_cur_100_50_rb50` | `current` | Fe | `50` | `--gb-rebake 50` | `49.150` | `58.6` | `12,081 / 1,554` |
| `Fe_bak_v20_1` | `20261113` (`2.0 Å`) | Fe | `1` | `--gb-voxel 2.0` | `21.33` | `1,089.8` | — |
| `Fe_bak_v20_6` | `20261113` (`2.0 Å`) | Fe | `6` | `--gb-voxel 2.0` | `25.39` | `1,091.1` | — |
| `Fe_bak_v20_100_20` | `20261113` (`2.0 Å`) | Fe | `20` | `--gb-voxel 2.0` | `38.004` | `1,092.8` | `5,324 / 663` |
| `Fe_bak20_100_rb20` | `20261113` (`2.0 Å`) | Fe | `20` | `--gb-voxel 2.0 --gb-rebake 20` | `49.656` | `1,107.6` | `5,324 / 663` |
| `Fe_bak20_100_50_rb0` | `20261113` (`2.0 Å`) | Fe | `50` | `--gb-voxel 2.0 --gb-rebake 0` | `69.380` | `1,097.9` | `12,329 / 1,631` |
| `Fe_bak20_100_50_rb50` | `20261113` (`2.0 Å`) | Fe | `50` | `--gb-voxel 2.0 --gb-rebake 50` | `84.392` | `1,109.1` | `12,329 / 1,631` |
| `Fe_bak_v15_1` | `20261113` (`1.5 Å`) | Fe | `1` | `--gb-voxel 1.5` | `49.04` | `2,521.1` | — |
| `Fe_bak15_100_20` | `20261113` (`1.5 Å`) | Fe | `20` | `--gb-voxel 1.5` | `70.146` | `2,525.1` | `5,047 / 632` |
| `Fe_bak15_100_rb20` | `20261113` (`1.5 Å`) | Fe | `20` | `--gb-voxel 1.5 --gb-rebake 20` | `89.895` | `2,538.7` | `5,047 / 632` |
| `W_cur_1` | `current` | W | `1` | default | `1.34` | `38.4` | — |
| `W_cur_6` | `current` | W | `6` | default | `3.68` | `39.7` | — |
| `W_cur_100_20` | `current` | W | `20` | default | `10.203` | `41.6` | `1,311 / 85` |
| `W_bak_v20_1` | `20261113` (`2.0 Å`) | W | `1` | `--gb-voxel 2.0` | `20.56` | `1,086.9` | — |
| `W_bak_v20_6` | `20261113` (`2.0 Å`) | W | `6` | `--gb-voxel 2.0` | `23.55` | `1,086.9` | — |
| `W_bak_v20_100_20` | `20261113` (`2.0 Å`) | W | `20` | `--gb-voxel 2.0` | `30.377` | `1,088.4` | `1,765 / 96` |
| `W_bak15_100_20` | `20261113` (`1.5 Å`) | W | `20` | `--gb-voxel 1.5` | `58.142` | `2,518.5` | `1,457 / 113` |
| `W_bak15_100_rb20` | `20261113` (`1.5 Å`) | W | `20` | `--gb-voxel 1.5 --gb-rebake 20` | `71.154` | `2,533.6` | `1,457 / 113` |
| `rebake_*` (`100 keV`, ×4) | `cur` / `2.0 Å` / `1.5 Å` | Fe | `2` | `--gb-rebake 1` vs `0` | `2.92` (`2.40` rb0) / `27.36` / `59.57` | — | — |

### A.2 `500 keV` Timed Probes

| Run Tag | Build / Voxel | Material | Ions | Flags | Wall Time (s) | Peak RAM (MB) | Surviving V / I (`Clusters`) |
| :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: |
| `Fe_cur_500_1` | `current` | Fe | `1` | default | `2.641` | `57.6` | `795 / 239` (`124`) |
| `Fe_cur_500_5` | `current` | Fe | `5` | default | `17.463` | `69.0` | `4,896 / 740` (`485`) |
| `Fe_cur_500_20` | `current` | Fe | `20` | default | `72.518` | `68.9` | `19,093 / 2,565` (`1,793`) |
| `Fe_cur_500_rb1_2` | `current` | Fe | `2` | `--gb-rebake 1` | `6.936` | `68.0` | `1,830 / 359` (`212`) |
| `Fe_cur_500_rb0_2` | `current` | Fe | `2` | `--gb-rebake 0` | `6.452` | `68.2` | `1,830 / 359` (`212`) |
| `Fe_cur_500_rb20` | `current` | Fe | `20` | `--gb-rebake 20` | `70.955` | `69.3` | `19,093 / 2,565` (`1,793`) |
| `Fe_cur_500_b300_20` | `current` | Fe | `20` | `--control-box 300,300` | `73.821` | `73.4` | `19,120 / 2,745` (`1,808`) |
| `Fe_bak_v20_500_1` | `20261113` (`2.0 Å`) | Fe | `1` | `--gb-voxel 2.0` | `23.702` | `1,110.1` | `1,206 / 115` (`98`) |
| `Fe_bak_v20_500_5` | `20261113` (`2.0 Å`) | Fe | `5` | `--gb-voxel 2.0` | `37.206` | `1,111.0` | `4,915 / 748` (`512`) |
| `Fe_bak_v20_500_20` | `20261113` (`2.0 Å`) | Fe | `20` | `--gb-voxel 2.0` | `92.090` | `1,117.8` | `19,363 / 3,004` (`2,053`) |
| `Fe_bak20_500_rb1_2` | `20261113` (`2.0 Å`) | Fe | `2` | `--gb-voxel 2.0 --gb-rebake 1` | `36.857` | `1,120.8` | `2,175 / 244` (`180`) |
| `Fe_bak20_500_rb0_2` | `20261113` (`2.0 Å`) | Fe | `2` | `--gb-voxel 2.0 --gb-rebake 0` | `25.084` | `1,110.5` | `2,175 / 244` (`180`) |
| `Fe_bak20_500_rb20` | `20261113` (`2.0 Å`) | Fe | `20` | `--gb-voxel 2.0 --gb-rebake 20` | `112.645` | `1,129.6` | `19,363 / 3,004` (`2,053`) |
| `Fe_bak20_500_b300_20` | `20261113` (`2.0 Å`) | Fe | `20` | `--gb-voxel 2.0 --control-box 300,300` | `91.759` | `1,117.4` | `19,309 / 3,054` (`1,970`) |
| `Fe_bak_v15_500_1` | `20261113` (`1.5 Å`) | Fe | `1` | `--gb-voxel 1.5` | `50.031` | `2,531.8` | `805 / 267` (`144`) |
| `Fe_bak_v15_500_5` | `20261113` (`1.5 Å`) | Fe | `5` | `--gb-voxel 1.5` | `63.191` | `2,543.7` | `4,804 / 895` (`570`) |
| `Fe_bak_v15_500_20` | `20261113` (`1.5 Å`) | Fe | `20` | `--gb-voxel 1.5` | `116.103` | `2,546.1` | `18,790 / 3,296` (`2,146`) |
| `Fe_bak15_500_rb1_2` | `20261113` (`1.5 Å`) | Fe | `2` | `--gb-voxel 1.5 --gb-rebake 1` | `82.418` | `2,545.9` | `1,830 / 390` (`248`) |
| `Fe_bak15_500_rb20` | `20261113` (`1.5 Å`) | Fe | `20` | `--gb-voxel 1.5 --gb-rebake 20` | `165.821` | `2,560.8` | `18,790 / 3,296` (`2,146`) |
| `W_cur_500_1` | `current` | W | `1` | default | `2.087` | `50.7` | `536 / 20` (`25`) |
| `W_cur_500_5` | `current` | W | `5` | default | `11.935` | `61.7` | `2,594 / 35` (`82`) |
| `W_cur_500_20` | `current` | W | `20` | default | `48.891` | `62.2` | `9,268 / 300` (`367`) |
| `W_bak_v20_500_1` | `20261113` (`2.0 Å`) | W | `1` | `--gb-voxel 2.0` | `23.175` | `1,096.5` | `548 / 73` (`27`) |
| `W_bak_v20_500_5` | `20261113` (`2.0 Å`) | W | `5` | `--gb-voxel 2.0` | `30.843` | `1,102.8` | `2,216 / 93` (`126`) |
| `W_bak_v20_500_20` | `20261113` (`2.0 Å`) | W | `20` | `--gb-voxel 2.0` | `65.940` | `1,106.7` | `9,735 / 305` (`495`) |
| `W_bak_v15_500_1` | `20261113` (`1.5 Å`) | W | `1` | `--gb-voxel 1.5` | `49.133` | `2,524.4` | `544 / 11` (`25`) |
| `W_bak_v15_500_5` | `20261113` (`1.5 Å`) | W | `5` | `--gb-voxel 1.5` | `59.057` | `2,531.4` | `2,801 / 60` (`110`) |
| `W_bak_v15_500_20` | `20261113` (`1.5 Å`) | W | `20` | `--gb-voxel 1.5` | `91.271` | `2,539.5` | `10,156 / 398` (`486`) |
