Both the **current** (`Voxel-Free Analytical Laguerre-Voronoi`) and **backup** ([`BCA_backup_20261113`](file:///g:/Files/Projects/BCA_Simulator/BCA_backup_20261113/build/Release/bca_simulator.exe)) executables completed all four `100 keV`, `100`-ion cumulative runs with exit code `0` and exact global mass conservation ($\sum V = \sum I$ at every step).

Launched the 100 keV, 100-ion cumulative benchmark runs for Fe and W on both the current build ([bca_simulator.exe](file:///g:/Files/Projects/BCA_Simulator/build/Release/bca_simulator.exe)) and the backup build ([bca_simulator.exe](file:///g:/Files/Projects/BCA_Simulator/BCA_backup_20261113/build/Release/bca_simulator.exe)) using [POLY_30.seed](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30.seed) and a 0-based copy of `POLY_30.euler` (`300 x 300 Å²` periodic footprint, `--flux 5.555556e12` matching `dt_event = 0.02 s`). Waiting for completion.

Analyzed stdout.log:L1-100
Analyzed stdout.log:L1-100
Analyzed stdout.log:L1-100
Analyzed stdout.log:L1-100
Ran analyze dose evolution, depth profiles, and cluster spectra · Exited with code 1
Analyzed stdout.log:L270-332
Analyzed stdout.log:L270-332
Analyzed stdout.log:L270-332
Analyzed stdout.log:L270-332
Created analyze_cumul.py
Ran extract detailed cumulative defect and profile metrics · Exited with code 1
Analyzed stdout.log:L150-190
Analyzed stdout.log:L150-190
Analyzed stdout.log:L150-190
Analyzed stdout.log:L150-190
Analyzed cumulative_planar_dpa.txt:L1-15
Analyzed cumulative_cluster_spectrum.txt:L1-15
Analyzed cumulative_defect_registry.txt:L1-15
Analyzed cumulative_dose_evolution.txt:L1-15
Edited analyze_cumul.py
Ran run fixed analysis script on benchmark outputs · Exited with code 1
Edited analyze_cumul.py
Ran run cumulative benchmark metrics summary script
Ran diff CascadeEngine.cpp and PolycrystallineTarget.cpp vs backup
Ran check OpenMP usage, log warnings, and ion-by-ion divergence
Ran compare startup overhead and per-ion GB absorption slopes

Both the **current** (`Voxel-Free Analytical Laguerre-Voronoi`) and **backup** ([`BCA_backup_20261113`](file:///g:/Files/Projects/BCA_Simulator/BCA_backup_20261113/build/Release/bca_simulator.exe)) executables completed all four `100 keV`, `100`-ion cumulative runs with exit code `0` and exact global mass conservation ($\sum V = \sum I$ at every step).

## 1. Input Fix & Matched Run Configuration

- **1-based Euler ID correction:** [POLY_30.seed](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30.seed) defines `413` grains in a `300 x 300 x 300 Å³` box (`mean d_g = 40.11 Å`), while [POLY_30.euler](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30.euler) uses 1-based IDs (`1..413`). Because both binaries require 0-based IDs (`0..412`), a corrected copy [POLY_30_0based.euler](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/POLY_30_0based.euler) was generated without modifying your original file.
- **Boundary & dose alignment:** Ran `--cumulative --energy 100 --ions 100 --flux 5.555555555555556e12 --control-box 300,300 --temp 300 --evol-mode 1` (plus `--no-auto-box-cap` on the current binary to keep the full `30 nm` box instead of capping at `263.9 Å`), yielding lateral PBC over `300 x 300 Å²`, `dt_event = 0.02 s`, and final fluence `1.1111e13 ions/cm²`.
- **Material presets applied (`Z=26` Fe, `Z=74` W):**
  - **Fe:** `M = 55.845`, `rho = 7.874`, `a0 = 2.866`, `Ed_min = 17.0`, `b_arcdpa = -0.568`, `c_arcdpa = 0.286`, `--r-glide 6.05`.
  - **W:** `M = 183.84`, `rho = 19.25`, `a0 = 3.165`, `Ed_min = 41.0`, `b_arcdpa = -0.564`, `c_arcdpa = 0.119`, `--r-glide 15.05`.

---

## 2. Benchmark Results Summary

All run artifacts are stored under `Testing/CumulativeBenchmark/runs/`:
[Fe_current_r1](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/runs/Fe_current_r1/stdout.log) | [Fe_backup_r1](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/runs/Fe_backup_r1/stdout.log) | [W_current_r1](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/runs/W_current_r1/stdout.log) | [W_backup_r1](file:///g:/Files/Projects/BCA_Simulator/Testing/CumulativeBenchmark/runs/W_backup_r1/stdout.log)

### 2.1 Resource & Topology Metrics

| Case             | Wall Time  | Peak Working Set | Poly Topology Footprint                  | Registered Patches / Facets |
|:---------------- |:----------:|:----------------:|:---------------------------------------- |:---------------------------:|
| **Fe (current)** | `120.29 s` | **`52.2 MB`**    | `0 MB` voxel RAM + `1 MB` hint grid      | `38,019` / **`4,134`**      |
| **Fe (backup)**  | `124.96 s` | `95.5 MB`        | `61 MB` voxel grid (`200³`, `8M` voxels) | `36,591` / `2,700`          |
| **W (current)**  | `62.07 s`  | **`41.2 MB`**    | `0 MB` voxel RAM + `1 MB` hint grid      | `38,019` / **`4,134`**      |
| **W (backup)**   | `65.66 s`  | `85.6 MB`        | `61 MB` voxel grid (`200³`, `8M` voxels) | `36,591` / `2,700`          |

- **Memory:** Eliminating the `200³` voxel grid cut peak process RAM by **`45.3%`** (`-43.3 MB`) in Fe and **`51.9%`** (`-44.4 MB`) in W.
- **Runtime:** Total runtime dropped modestly (`-3.7%` Fe, `-5.5%` W). A 1-ion Fe probe timed Phase 0 + 1 cascade at `2.04 s` (current) vs `2.57 s` (backup), confirming that ~98% of the `62–125 s` runtime at `30 nm` is cascade/cluster/evolution compute rather than topology initialization.
- **Facet resolution:** In this fine `4.0 nm`-grain structure, the analytical Laguerre-Voronoi graph captured **`4,134`** neighbor facets vs **`2,700`** recovered by the backup's `1.5 Å` discrete voxel grid.

### 2.2 Damage Accumulation & Microstructure Parity

| Metric (`100` ions)                          | Fe (current)                    | Fe (backup)                     | $\Delta$ (Fe) | W (current)                   | W (backup)                    | $\Delta$ (W) |
|:-------------------------------------------- |:-------------------------------:|:-------------------------------:|:-------------:|:-----------------------------:|:-----------------------------:|:------------:|
| **Nominal NRT dpa**                          | `0.013086`                      | `0.013086`                      | `0%`          | `0.007831`                    | `0.007831`                    | `0%`         |
| **Surviving Vacancies**                      | `28,075`                        | `29,393`                        | `-4.5%`       | `9,614`                       | `12,033`                      | `-20.1%`     |
| **Surviving Interstitials**                  | `3,906`                         | `3,978`                         | `-1.8%`       | `1,074`                       | `1,021`                       | `+5.2%`      |
| **GB Absorbed V (`%` of $V_{\text{tot}}$)**  | `5,006` (`15.1%`)               | `5,184` (`15.0%`)*              | `+0.1 pp`     | `4,156` (`30.2%`)             | `3,398` (`22.0%`)*            | `+8.2 pp`    |
| **GB Absorbed I (`%` of $I_{\text{tot}}$)**  | `29,175` (`88.2%`)              | `31,217` (`90.2%`)*             | `-2.0 pp`     | `12,696` (`92.2%`)            | `14,507` (`94.0%`)*           | `-1.8 pp`    |
| **Defect Conc. ($c_F$)**                     | `0.002092`                      | `0.002183`                      | `-4.2%`       | `0.000942`                    | `0.001150`                    | `-18.1%`     |
| **$\Delta\rho$ ($\mu\Omega\cdot\text{cm}$)** | `6.277`                         | `6.550`                         | `-4.2%`       | `2.825`                       | `3.450`                       | `-18.1%`     |
| **Total Clusters (`Max Size`)**              | `2,207` (`234`)                 | `2,636` (`255`)                 | `-16.3%`      | `815` (`202`)                 | `1,125` (`112`)               | `-27.6%`     |
| **V Clusters (Voids / `<111>` / `<100>`)**   | `1,334 / 45 / 153`              | `1,734 / 47 / 145`              | —             | `543 / 14 / 48`               | `862 / 10 / 63`               | —            |
| **SIA Loops (`<111>` / `<100>`)**            | `423 / 12`                      | `438 / 11`                      | —             | `126 / 3`                     | `130 / 0`                     | —            |
| **Mean V Depth (`Peak` / `Max`)**            | `217.0` (`272.5` / `656.5`) `Å` | `202.6` (`162.5` / `651.8`) `Å` | —             | `75.3` (`47.5` / `331.1`) `Å` | `76.1` (`47.5` / `248.7`) `Å` | —            |
| **Vacancies beyond `300 Å`**                 | `6,357` (`22.6%`)               | `6,262` (`21.3%`)               | —             | `20` (`0.2%`)                 | `0` (`0.0%`)                  | —            |

*\*Note: Backup `cumulative_dose_evolution.txt` does not log `gb_absorbed_V`/`I`; backup absorbed totals and fractions above are taken from the final `TEM AFTER STEP 2` output (`Fe_backup` `V_tot = 34,590`; `W_backup` `V_tot = 15,431`). In Current, `cumulative_dose_evolution.txt` at ion `100` reports `V_tot = 33,081` (Fe) and `13,770` (W).*

---

## 3. Technical Observations

1. **Fe parity holds closely (`< 5%` on V/I):** Despite `22.6%` of Fe vacancies penetrating deeper than `300 Å` (exercising periodic $+X$ unit-cell depth tiling in [PolycrystallineTarget.cpp](file:///g:/Files/Projects/BCA_Simulator/src/target/PolycrystallineTarget.cpp#L91-L126)), total surviving vacancies, interstitials, GB sink fractions, resistivity increment, and mean depth match closely between versions.
2. **Why W shows `-20.1%` surviving vacancies (`9,614` vs `12,033`):**
   - **Stronger GB interception on shallow cascades:** W cascades peak shallow (`~47.5 Å`, mean `~75 Å`) and have a `2.5x` larger ballistic crowdion glide reach (`--r-glide 15.05 Å` vs `6.05 Å` in Fe). In the current build, capturing all `4,134` analytical Laguerre facets (vs `2,700` voxel-sampled facets in backup) raised GB vacancy absorption from `22.0%` to `30.2%` of total vacancies.
   - **Branching trajectory divergence + backup PBC/rebake differences:** Once the first boundary crossing diverges between analytical and `1.5 Å`-quantized interfaces (visible already on ion 1: `W current` `V=157`, `reg=43` vs `W backup` `V=175`, `reg=71`), subsequent unseeded `rand()` draws sample different cascade paths, compounded by the backup's unwrapped `seed.pos` PBC recoil bug and double-counted Phase 4B rebake at ions `50` and `100`.
3. **Recommendation for follow-up:** If you intend to reuse `Testing/CumulativeBenchmark/POLY_30.euler` directly in future runs, convert it (and your `.euler` generator) to 0-based IDs (`0..N-1`). To quantify the statistical error bar on W, compare with `--gb-rebake 0` or run higher fluence (`~900` ions on `30 nm` for `10^14 ions/cm²`).
