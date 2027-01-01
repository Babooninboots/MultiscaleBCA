# MultiscaleBCA — Core CLI Engine

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![Release](https://img.shields.io/github/v/release/Babooninboots/MultiscaleBCA?label=Release&color=007ec6)](https://github.com/Babooninboots/MultiscaleBCA/releases/latest)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25303711.svg)](https://doi.org/10.5281/zenodo.25303711)

**MultiscaleBCA** is an Apache-2.0 open-source, multithreaded **Binary Collision Approximation (BCA)** and continuous pseudo-MD radiation damage engine written in modern **C++20** (`OpenMP`), spanning timescales from ballistic scattering ($10^{-15}\text{ s}$) to high-dose cumulative microstructural and surface evolution ($10^2\text{ s}$) with exact integer mass conservation.

> **New in v1.2.0:**
> - **91-Element Literature Parameter Audit:** Full 4-way synchronization across `MaterialDatabase.cpp`, `elements_database.json`, `element_properties_library.md`, and `User_Manual.md` (speed of sound $C_s$ for Fe/Mg/Ni, complete DFT He parameters for Ti & Ni, Frenkel-pair resistivities $\rho_F$, vacancy migration energies $E_m^v$ for Ti/Ta/Co/Re/V/Zr, intrinsic stacking fault energies $\gamma_{\mathrm{SFE}}$ for Be/Hf/Zn/Rh/Pd/Ni/Pt/Pb, vacancy formation energies $E_f^v$, Ni elastic constants $C_{ij}$ & liquid viscosity, diamond cubic lattice assignment for C/Ge, and melting points for Ir/Ho/Lu/He).
> - **Primary Cascade Frenkel-Pair Production Upgrades (Plan A / B1 / C):** Per-lobe acoustic shell radius $R_{s,\mathrm{lobe}} = \sigma_v K^{-1/3} + \Delta R_{\mathrm{glide}}$ with dimensionless bounded shell-overlap salvage $f_{\mathrm{inter}} = 1 - \exp(-\kappa \phi_{\mathrm{shell}})$ ($\kappa = 2.0$, linear soft gate $p = 1.0$) and joint `intra + inter` NRT cap (with exact post-sum Byggmästar $\eta$ ordering in cumulative mode, preserving bit-identical low-energy viscoelastic benchmarks); covalent semiconductor (`Si`) sub-molten discrete recoil FP accounting with 6-neighbor SRV-safe interstitial placement in single-cascade mode (restoring Si production efficiency from `0.185` to `0.76–0.79`); and local-gated near-threshold `[E_{d,\min}, E_{d,\mathrm{avg}})` single-cascade accounting (eliminating artificial zero-yield artifacts at `0.1 keV W` without sub-threshold bleed).
> - **9/9 Native C++20 Verification Gates PASS** (including updated Ti/Ni He & $\rho_F$ assertions).

![Multiscale Binary Collision Approximation (BCA) Simulator: Layered Architecture & Coupling Paradigms](docs/fig1_architecture.jpg)

---

## 1. Quick Build (1 Command)

**Prerequisites:** CMake $\ge 3.15$ and a C++20 compiler with OpenMP (MSVC / Visual Studio 2022+, GCC 11+, or Clang 13+).

```powershell
# Windows (PowerShell / MSVC)
cmake -B build; cmake --build build --config Release -j
```

```bash
# Linux / macOS
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
```

This builds the CLI binary (`build/Release/bca_simulator.exe` on Windows, `build/bca_simulator` on Linux/macOS) and all 9 native C++20 gate verification executables.

---

## 2. CLI Run Examples

### Single-Cascade Primary Damage (150 keV Fe → Crystalline Fe ⟨100⟩)
```powershell
.\build\Release\bca_simulator.exe --energy-kev 150 --mode 1 --target-z 26 --ions 50 --hkl 1,0,0 --r-glide 6.05
```

### Cumulative Polycrystalline Damage & Grain Boundary Co-evolution (100 keV Fe → Poly Fe)
```powershell
.\build\Release\bca_simulator.exe --energy-kev 100 --mode 1 --target-z 26 --temp 600 --cumulative --flux 1e14 --ions 100 --evol-mode 2 --poly-seed SUPPORT/multiphase_FeCu.seed --poly-euler SUPPORT/multiphase_FeCu.euler
```

### Covalent Silicon Amorphization & Dynamic Surface Swelling/Erosion (2 keV Ar → Si)
```powershell
.\build\Release\bca_simulator.exe --energy-kev 2.0 --target-z 14 --ion-z 18 --mode 1 --ions 100 --temp 300 --cumulative --flux 1e14 --control-box 65.17,65.17 --evol-mode 2 --dynamic-surface --surface-grid 4.0 --seed 42
```

### Two-Window Viscoelastic Surface Rheology (2 keV Ar → Si, $65^\circ$, Corotational Jeffreys)
```powershell
.\build\Release\bca_simulator.exe --energy-kev 2.0 --target-z 14 --target-m 28.085 --target-rho 2.329 --target-a0 5.431 --ion-z 18 --ion-m 39.948 --mode 1 --angle 65 --azimuth 22.5 --temp 300 --planar-emission --planar-length 64 --hkl 1,0,0 --no-record-traj --ions 400 --cumulative --flux 1e15 --control-box 64,64 --evol-mode 2 --dynamic-surface --surface-grid 4 --surface-rheology corotational_jeffreys --visc-amorph-only --visc-beta 0.10 --visc-de-target 5 --spike-envelope exp --spike-substeps 20 --seed 2026
```

### Coupled $\text{He} \to \text{Si}$ Nanobubble Evolution & Linear-Ramp TDS (10 keV He → Si)
```powershell
.\build\Release\bca_simulator.exe --energy-kev 10.0 --target-z 14 --ion-z 2 --ion-m 4.003 --mode 1 --ions 100 --temp 300 --cumulative --flux 1e14 --control-box 80,80 --evol-mode 2 --dynamic-surface --enable-he-bubbles --post-anneal-temp 300 --post-anneal-end-temp 1200 --post-anneal-time 90 --post-anneal-ramp 10 --seed 42
```

---

## 3. Gate Verification Suite (9/9 PASS)

Run all 9 native C++20 verification suites from the repository root in a single line:

```powershell
# Windows (PowerShell)
$p=0; $t=@('test_milestone1','test_milestone2','test_milestone3','test_high_temp_enhancements','test_surface_heightfield','test_surface_viscoelastic','test_silicon_diamond','test_he_silicon_bubbles','test_he_metals_bubbles'); $t | ForEach-Object { & ".\build\Release\$_.exe" > $null; if($LASTEXITCODE -eq 0){$p++; Write-Host "[PASS] $_"}else{Write-Host "[FAIL] $_"} }; Write-Host "$p/$($t.Count) PASS"
```

```bash
# Linux / macOS
p=0; for t in test_milestone1 test_milestone2 test_milestone3 test_high_temp_enhancements test_surface_heightfield test_surface_viscoelastic test_silicon_diamond test_he_silicon_bubbles test_he_metals_bubbles; do ./build/$t >/dev/null && { p=$((p+1)); echo "[PASS] $t"; } || echo "[FAIL] $t"; done; echo "$p/9 PASS"
```

| Gate Target | Coverage |
| :--- | :--- |
| `test_milestone1` | Analytical Laguerre-Voronoi tiling, `uint32_t` patch scaling, `+X` depth tiling, `.euler` remapping |
| `test_milestone2` | 27-neighbor graph thermal spikes, 1D loop glide/Bai emission, 4-regime $S_{\text{GB}}(\Delta\theta)$ |
| `test_milestone3` | Phase 4B displacement-triggered rebaking, grain dissolution, open-surface & image-force sinks |
| `test_high_temp_enhancements` | Debye $\nu_0$, Stage V $K_{\text{net}}$, Water-Filling SIA absorption, Stage 3D climb, HCP `<a>`/`<c>` |
| `test_surface_heightfield` | 2D dynamic surface $h_{\text{mass}}(v,w,t)$ + rebuildable $h_{\text{el}}$, downhill funneling, BH/ES/Mullins FFT PDE, receding sweeps |
| `test_surface_viscoelastic` | Two-window $(t_{\text{bal}}, t_{\text{spike}})$ envelope, Sylvester modal Jeffreys, Jaumann vs. Oldroyd-B $|N_2|/N_1$ & fuse, `--visc-amorph-only` gating |
| `test_silicon_diamond` | 121-pt $T_d$ anisotropy, $\text{B}\to\text{Si}$ channeling, 3D `AmorphizationField`, SPER `"+1"`, Orchard flow |
| `test_he_silicon_bubbles` | $\text{He}\to\text{Si}$ Carnahan–Starling EoS, cap blister rupture, loop punching, permeation & TDS |
| `test_he_metals_bubbles` | $\text{He}\to\text{W/Fe/Cu/Ni/Ti}$ self-trapping, trap mutation, exact `erfcx` 1D reaction–diffusion outgassing, GB lenticular bubbles & anisotropic LP |

Optional Python CLI sanity check:
```powershell
python tests/test_cumulative_physics.py
```

---

## 4. Documentation & Repository Map

- **[User Manual](User_Manual.md):** Complete CLI flag reference, physics controls, output file schemas, and element library summary.
- **[Architecture Map](architecture_map.md):** Module-by-module C++20 code structure and data-flow manifest.
- **[Detailed Physics Models](detailed_physics_models.md):** Governing equations, thermodynamic scaling laws, and literature citations.
- **[Viscoelastic & Noble-Gas Benchmark Package (`viscoelastic/`)](viscoelastic/README.md):** Open reproduction scripts, 10-seed ablation and Deborah phase-diagram CSVs, high-fluence $10^{17}\text{ cm}^{-2}$ micro-patch and $40 \times 40\text{ nm}^2$ datasets, representative 2D height fields, and publication figures (`Fig1`–`Fig6`, `FigS1`–`FigS2`).
- **[Validation Evidence Catalog](Validation/EVIDENCE_CATALOG.md):** 13 benchmark & ablation suites, 17 Markdown reports, CSV matrices, and 300-DPI validation figures (`Validation/`).
- **[Element Properties Library](SUPPORT/data_tables/element_properties_library.md):** 92-element parameter table (backed by [src/core/elements_database.json](src/core/elements_database.json)).
- **Archived Releases (Zenodo):**
  - **All Versions (Concept DOI):** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25303711.svg)](https://doi.org/10.5281/zenodo.25303711) (`doi: 10.5281/zenodo.25303711`, always resolves to the latest release)
  - **v1.2.0** (91-Element Literature Parameter Audit & Primary Cascade FP Engine Upgrades — Plan A/B1/C): [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25857034.svg)](https://doi.org/10.5281/zenodo.25857034) (`doi: 10.5281/zenodo.25857034`)
  - **v1.1.1** (Literature-Calibrated He/VRH/Dth Parameters & Unified Open Benchmark Data): [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25780252.svg)](https://doi.org/10.5281/zenodo.25780252) (`doi: 10.5281/zenodo.25780252`)
  - **v1.1.0** (Two-Window Viscoelastic Surface Rheology & Open Benchmark Data): [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25739823.svg)](https://doi.org/10.5281/zenodo.25739823) (`doi: 10.5281/zenodo.25739823`)
  - **v1.0.0** (Core MultiscaleBCA Release & Methodological Review, [arXiv:2612.27811](https://arxiv.org/abs/2612.27811)): [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25303712.svg)](https://doi.org/10.5281/zenodo.25303712) (`doi: 10.5281/zenodo.25303712`)
- **Citation Metadata:** See [CITATION.cff](CITATION.cff).
- **License:** [Apache-2.0](LICENSE)
