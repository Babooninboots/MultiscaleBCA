Ran check CLI flags and scratch files
Analyzed run_cumul_bench.py:L1-100
Analyzed W_cur_1.log:L1-27
Analyzed main.cpp:L1-120
Analyzed main.cpp:L121-180
Analyzed W_cur_6.log:L1-47
Ran check planar_emission_length usage
Created run_500kev_probe.py
Ran run 500 keV probes current

Running the initial `500 keV` `Fe` and `W` probes on `current` (`900×900×900 Å³`) to measure per-ion cascade and startup times cleanly without CPU contention before running `20261113`.

Ran run 500 keV probes backup 2.0A

Launched the `500 keV` `Fe` and `W` probes on the `20261113` build (`--gb-voxel 2.0`, 1 and 5 ions); waiting for completion before running `--gb-voxel 1.5` and scaling checks.

Ran run 500 keV Fe backup 1.5A
Analyzed PolyCrystalTopology.cpp:L450-550
Analyzed stdout.log:L1-43

Still waiting for `task-2190` (`20261113` `Fe` `--gb-voxel 1.5` at `500 keV`, 1 and 5 ions) to finish cleanly without CPU interference.

Ran run 500 keV W backup 1.5A
Analyzed PolyCrystalTopology.cpp:L650-750
Analyzed PolyCrystalTopology.cpp:L751-850

Waiting for `task-2197` (`20261113` `W` `--gb-voxel 1.5` at `500 keV`, 1 and 5 ions) to finish before running multi-ion convergence (`20` ions) and defect-overlap scaling checks.

Ran check progress flush behavior
Analyzed CascadeEngine.cpp:L1775-1865
Analyzed CascadeEngine.cpp:L1675-1775
Edited run_500kev_probe.py
Ran run 20-ion Fe 500 vs 100 keV probes
Analyzed CascadeEngine.cpp:L1400-1500

Launched the `20`-ion `Fe` comparison batch (`fe_20` at both `500 keV` and `100 keV` on `current` and `20261113 @ 2.0 Å`); waiting for it to finish cleanly so we get multi-ion convergence rates across both energies.

Ran run 20-ion W 500 vs 100 keV probes
Analyzed CascadeEngine.cpp:L1501-1600

Launched `w_20` (`20`-ion `W` probes at `500 keV` and `100 keV` for both `current` and `20261113 @ 2.0 Å`) to compare multi-ion `W` scaling cleanly before running Phase 4B rebake and higher-overlap checks.

Edited run_500kev_probe.py
Ran run 500 keV Phase 4B rebake probes
Analyzed PolycrystallineTarget.cpp:L1-100

Launched `rebake_500` to measure Phase 4B rebake timings at `500 keV` (`--gb-rebake 1` vs `0` on `current` and `20261113 @ 2.0 Å` / `1.5 Å`); waiting for it to finish cleanly.

Analyzed stdout.log:L1-30
Analyzed stdout.log:L1-30
Analyzed rebake_bak20_2.log:L1-30
Edited run_500kev_probe.py
Ran run 20-ion 500 keV backup 1.5A probes
Analyzed PolyCrystalTopology.cpp:L851-952

Running `v15_20` (`20` ions at `500 keV` on `20261113` with default `--gb-voxel 1.5` for `Fe` and `W`) to verify multi-ion cache/RAM behavior on the `2.47 GB` voxel grid; waiting for completion before measuring Phase 4B rebake scaling at ion 20 (`100 keV` vs `500 keV`).

Ran measure Phase 4B rebake at ion 20
Analyzed stdout.log:L1-90

Waiting for `task-2241` (`rebake_100_vs_500`: `--gb-rebake 20` cost at ion 20 for `100 keV` vs `500 keV` on `current` and `20261113 @ 2.0 Å`) before measuring default `1.5 Å` rebake at ion 20 (`rebake_v15_20`).

Edited run_500kev_probe.py
Ran measure 100 keV 1.5A rebake at ion 20

Launched `rebake_v15_100` (`Fe` at `100 keV`, `20` ions, default `--gb-voxel 1.5` with and without `--gb-rebake 20`) to measure the `1.5 Å` Phase 4B rebake cost at `100 keV`; waiting for completion before running the matching `500 keV` `1.5 Å` rebake and `300×300` overlap probes.

Edited run_500kev_probe.py
Ran measure 500 keV 1.5A rebake at ion 20
Analyzed SimulationConfig.hpp:L131-187

Waiting for `task-2255` (`Fe_bak15_500_rb20`, default `--gb-voxel 1.5`, `20` ions at `500 keV` with 1 Phase 4B rebake at ion 20) to finish cleanly.

Edited run_500kev_probe.py
Ran test 500 keV dense overlap scaling

Running `b300_500` (`Fe` at `500 keV`, `20` ions with `--control-box 300,300` to compress defects into a `9×` smaller footprint) to test whether dense cascade overlap introduces superlinear per-ion scaling or divergence between `current` and `20261113`; waiting for completion.

Ran measure 100 keV Phase 4B rebake at ion 50

Running `rb50_100` (`Fe` at `100 keV`, `50` ions on `20261113 @ 2.0 Å` with `--gb-rebake 0` vs `50`) to compare `100 keV` Phase 4B rebake cost at the default `50`-ion interval against the saturated `500 keV` rebake cost already observed by ion `20`.

Created calc_ratios.py
Ran verify projected 100 and 900 ion ratios

**No in relative terms (%), and nearly flat to slightly larger in absolute seconds ($\Delta t$) on short/medium runs** — raising the incident energy from `100 keV` to `500 keV` **shrinks the percentage disparity** dramatically (`2.06×–3.5×` down to `1.16×–1.46×` at `100` ions), because per-ion cascade compute (`~4.1×` for `Fe`, `~4.8×–5.3×` for `W`) grows identically in both versions while `20261113`'s grid-baking penalty remains bounded.

### 1. Empirically Measured Scaling (`900×900×900 Å³`, `413` grains, `dt_event = 0.02 s`)

All probes were run sequentially on `POLY_30` scaled `3×` (`--control-box 900,900 --temp 300 --evol-mode 1`, plus `--no-auto-box-cap` on `current`) into `scratch\p500`:

| Metric                                           | `current` (`100 keV`) | `current` (`500 keV`)   | `20261113 @ 2.0 Å` (`100 keV`) | `20261113 @ 2.0 Å` (`500 keV`) | `20261113 @ 1.5 Å` (`100 keV`) | `20261113 @ 1.5 Å` (`500 keV`) |
|:------------------------------------------------ |:---------------------:|:-----------------------:|:------------------------------:|:------------------------------:|:------------------------------:|:------------------------------:|
| **Phase 0 startup** (0–1 ion baseline)           | `~0.7–0.9 s`          | `~0.7–0.9 s`            | `~20.0–20.5 s`                 | `~20.0–20.5 s`                 | `~48.2 s`                      | `~48.2 s`                      |
| **Fe per-ion marginal** (`ions 6..20` / `7..20`) | `0.901 s/ion`         | `3.670 s/ion` (`4.07×`) | `0.901 s/ion`                  | `3.659 s/ion` (`4.06×`)        | `~1.05–1.11 s/ion`             | `3.527 s/ion`                  |
| **W per-ion marginal** (`ions 6..20` / `7..20`)  | `0.466 s/ion`         | `2.464 s/ion` (`5.29×`) | `0.488 s/ion`                  | `2.340 s/ion` (`4.80×`)        | —                              | `2.148 s/ion`                  |
| **Phase 4B rebake (`Fe`, ion 2)**                | `~0.26 s`             | `0.24 s`                | `~2.6 s`                       | `5.89 s` (`2.26×`)             | `~4.9 s`                       | `~14.5 s` (`~3.0×`)            |
| **Phase 4B rebake (`Fe`, ion 20)**               | —                     | `~0.24 s`               | `11.65 s`                      | `20.56 s` (saturated)          | `19.75 s`                      | `49.72 s` (saturated)          |
| **Peak RAM (`20` ions Fe / W)**                  | `47.1 / 41.6 MB`      | `68.9 / 62.2 MB`        | `1092.8 / 1088.4 MB`           | `1117.8 / 1106.7 MB`           | `2525.1 MB` (`Fe`)             | `2546.1 / 2539.5 MB`           |

*(Raw 20-ion run totals observed directly: `Fe` @ `500 keV`: `72.52 s` `current`, `92.09 s` `20261113 @ 2.0 Å`, `116.10 s` `20261113 @ 1.5 Å`; `W` @ `500 keV`: `48.89 s` `current`, `65.94 s` `20261113 @ 2.0 Å`, `91.27 s` `20261113 @ 1.5 Å`. For `Fe @ 100 keV`, `21..50` marginal on `2.0 Å` was `1.046 s/ion` with ion-50 rebake `15.01 s`, and `2..20` avg on `1.5 Å` was `1.111 s/ion`.)*

---

### 2. Why the Disparity Shifts the Way It Does

1. **Per-ion BCA + defect/TEM compute does NOT diverge (`Δ ≈ 0` between versions):**
   
   - Raising energy `5×` increases surviving vacancy accumulation per 20 ions from `~5,200` to `~19,100` (`Fe`) and `~1,310` to `~9,270` (`W`), scaling shared cascade + `TEM` work by `~4.1×` (`Fe`) and `~4.8×–5.3×` (`W`).
   - Despite `current` using the `64³` hint grid + analytical neighbor checks in [`PolyCrystalTopology::get_voxel_at`](file:///g:/Files/Projects/BCA_Simulator/src/target/PolyCrystalTopology.cpp#L687-L763) (called every collision in [`PolycrystallineTarget::get_collision_partners`](file:///g:/Files/Projects/BCA_Simulator/src/target/PolycrystallineTarget.cpp#L79-L88)) vs `20261113`'s `O(1)` read into its `1.04–2.47 GB` voxel array, steady `6..20` per-ion times stay matched within run/cascade variance (`3.670` vs `3.527–3.659 s/ion` for `Fe`; `2.464` vs `2.148–2.340 s/ion` for `W`).
   - Compressing the 20 `500 keV` `Fe` cascades into `--control-box 300,300` (`9×` higher defect density) still gave `73.82 s` (`current`) vs `91.76 s` (`20261113 @ 2.0 Å`, difference `+17.94 s` = Phase 0 only).

2. **Phase 0 is fixed, so its relative share collapses at `500 keV`:**
   
   - The `~19–48 s` voxel-baking penalty in `20261113` does not depend on ion energy. Adding `~48 s` (`1.5 Å`) to a `100`-ion `100 keV` `W` baseline (`~48 s` `current`) doubles runtime (`+100%` before rebakes), whereas adding `~48 s` to a `100`-ion `500 keV` `W` run (`~248 s` `current`) is only `+19%`.

3. **Phase 4B rebake saturates earlier at `500 keV`, giving a bounded early `Δt` bump:**
   
   - Deeper, wider `500 keV` cascades spread interstitial absorption across far more grains early on (`~20,000` GB-absorbed defects by ion 20 in `Fe`), saturating [`CascadeEngine`](file:///g:/Files/Projects/BCA_Simulator/src/engine/CascadeEngine.cpp#L1769-L1808) Phase 4B's `active_grain_ids` in `20261113` to a full-box voxel rebuild **by ion `20`** (`+20.56 s` @ `2.0 Å`, `+49.72 s` @ `1.5 Å`) rather than climbing slowly (`+11.65 s` @ `2.0 Å` / `+19.75 s` @ `1.5 Å` at ion 20, `+15.01 s` @ `2.0 Å` at ion 50 for `100 keV`).
   - Meanwhile, `current`'s analytical hint-grid refresh stays **`~0.24–0.26 s`** per rebake regardless of energy.

---

### 3. Projected End-to-End Disparity (`100` vs `900` ions, default `--gb-rebake 50`)

Using the measured Phase 0, `6..20` per-ion rates, and ion-20/50 rebake costs (`W` `100 keV @ 1.5 Å` inferred using `W 2.0 Å` per-ion rate + `Fe 1.5 Å` rebake bounds `[19.75 s .. 48.2 s]`):

- **At `100` ions (`2` rebakes):**
  
  - **Fe (`2.0 Å`):**
    - `100 keV`: `~91 s` (`current`) vs `~141 s` (`20261113`) → **`+49 s` (`1.54×` / `+54%`)**
    - `500 keV`: `~368 s` (`current`) vs `~428 s` (`20261113`) → **`+59 s` (`1.16×` / `+16%`)**
  - **Fe (default `1.5 Å`):**
    - `100 keV` (with ion-50/100 rebake bounded by `[19.75 s .. 48.2 s]`): `~91 s` vs `~199–250 s` → **`+107–158 s` (`~2.2×–2.7×`)**
    - `500 keV`: `~368 s` vs `~500 s` → **`+132 s` (`1.36×` / `+36%`)**
  - **W (`2.0 Å`):**
    - `100 keV`: `~48 s` vs `~99 s` → **`+51 s` (`2.06×` / `+106%`)**
    - `500 keV`: `~248 s` vs `~295 s` → **`+47 s` (`1.19×` / `+19%`)**
  - **W (default `1.5 Å`):**
    - `100 keV` (projected): `~48 s` vs `~137–194 s` → **`+89–146 s` (`~2.9×–4.0×`)**
    - `500 keV`: `~248 s` vs `~362 s` → **`+115 s` (`1.46×` / `+46%`)**

- **At `900` ions (`18` rebakes, default `1.5 Å`):**
  
  - **Fe:** drops from **`~2.2×–2.3×`** (`~14 min` vs `~31 min`, `100 keV`) to **`~1.24×`** (`~55 min` vs `~69 min`, `500 keV`).
  - **W:** drops from **`~3.2×`** (`~7 min` vs `~23 min`, `100 keV`) to **`~1.29×`** (`~37 min` vs `~48 min`, `500 keV`).

> [!NOTE]
> Above, `--control-box 900,900 --no-auto-box-cap` holds the irradiated box equal across both versions. If you omit those flags on `current`, [`SimulationConfig::compute_energy_box_cap_A`](file:///g:/Files/Projects/BCA_Simulator/src/core/SimulationConfig.hpp#L132-L136) caps the lateral box to `263.9 Å` at `100 keV` vs `502.4 Å` at `500 keV` (which alters ion count under `--fluence` or `dt_event` under `--flux`). No workspace source files were modified; all probe logs are stored under `scratch\p500`.
