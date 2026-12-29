# BCA Simulator - Complete User Manual

The **BCA Simulator** is an advanced, multithreaded Binary Collision Approximation (BCA) and continuous pseudo-MD radiation damage engine. It models ion-matter interactions, crystallographic channeling, thermal spike melting, subcascade fragmentation, non-linear shockwave interference, and high-dose cumulative microstructural evolution from 1 keV to 1000 keV.

---

## Table of Contents
1. [Key Features & Capabilities](#1-key-features--capabilities)
2. [Prerequisites & Build Instructions](#2-prerequisites--build-instructions)
3. [Graphical User Interface (GUI)](#3-graphical-user-interface-gui)
4. [Command-Line Interface (CLI)](#4-command-line-interface-cli)
5. [Morphology & Overlap Physics Controls](#5-morphology--overlap-physics-controls)
   - 5.1 [Replacement Collision Sequence Splitting Threshold (Blast Wave mu)](#51-replacement-collision-sequence-splitting-threshold-mu--n_textblast-e_davg)
   - 5.2 [Universal Morphology Scaling & Anisotropic Shell Equation](#52-universal-morphology-scaling--anisotropic-shell-equation)
   - 5.3 [BCC Two-Stage Vacancy Loop Collapse & Dislocation Reactions](#53-bcc-two-stage-vacancy-loop-collapse--dislocation-reactions)
   - 5.4 [FCC Four-State Collapse, SFT Energetics & Dislocation Reaction Network](#54-fcc-four-state-collapse-sft-energetics--dislocation-reaction-network)
   - 5.5 [Overlap Modes & Intra-Subdomain Trapping](#55-overlap-modes)
   - 5.6 [Polycrystalline Targets & Grain Boundary Co-evolution (Phases 0 – 4B)](#56-polycrystalline-targets--grain-boundary-co-evolution-phases-0--4b)
   - 5.7 [Dynamic 2D Surface Height Field & Thermal-Equilibrium High-T Kinetics](#57-dynamic-2d-surface-height-field--thermal-equilibrium-high-t-kinetics)
   - 5.8 [Covalent Semiconductor (Diamond Cubic Silicon) & 3D Amorphization Kinetics](#58-covalent-semiconductor-diamond-cubic-silicon--3d-amorphization-kinetics)
   - 5.9 [Decoupled 3D Visualization Pipeline (OVITO 3.0.0dev & PyVista)](#59-decoupled-3d-visualization-pipeline-ovito-300dev--pyvista)
6. [Output Files Reference](#6-output-files-reference)
7. [Automated Benchmarking, MD Calibration & Optimization Suite](#7-automated-benchmarking-md-calibration--optimization-suite)
   - 7.1 [Primary Frenkel Pair Benchmark across BCC & FCC Metals (10–500 keV)](#71-primary-frenkel-pair-benchmark-across-bcc--fcc-metals-10500-kev)
   - 7.2 [FCC Defect Morphology & Dislocation Reaction Verification Suite](#72-fcc-defect-morphology--dislocation-reaction-verification-suite)
   - 7.3 [Accelerated Morphology Optimizer](#73-accelerated-morphology-optimizer)
   - 7.4 [High-Energy Polycrystal Fluence Suite & Native C++ Milestone Verification](#74-high-energy-polycrystal-fluence-suite--native-c-milestone-verification)
   - 7.5 [Automated MD RCS Calibration Suite](#75-automated-md-rcs-calibration-suite)
   - 7.6 [Automated Primary Frenkel Pair Matrix Benchmark (NRT & MD up to 1 MeV)](#76-automated-primary-frenkel-pair-matrix-benchmark-nrt--md-up-to-1-mev)
   - 7.7 [Automated Depth-Resolved Spatial Benchmark](#77-automated-depth-resolved-spatial-benchmark)
   - 7.8 [Automated Damage Accumulation Benchmark](#78-automated-damage-accumulation-benchmark)
   - 7.9 [Automated Silicon (Diamond Cubic) Comprehensive Benchmark (Phase 4)](#79-automated-silicon-diamond-cubic-comprehensive-benchmark-phase-4)
8. [Built-in Element Properties Library](#8-built-in-element-properties-library)

---

## 1. Key Features & Capabilities

- **Atomic Ballistic Scattering & Kinematics:** Universal ZBL screening potential and classical scattering integral evaluated via Biersack's analytic MAGIC approximation. Features classical collision time-integral shifts ($\tau$), MARLOWE simultaneous collision vector momentum superposition for channeled ring encounters, and exact struck lattice site recoil birth with cohesive lattice binding energy ($E_b$) partitioning.
- **Dual-Mechanism Inelastic Electronic Stopping:** Equipartition between non-local path friction (Biersack-Varelas harmonic interpolation of Lindhard-Scharff and Bethe-Bloch) and local impact-parameter-dependent Oen-Robinson electron loss, governed by a smooth $5.0\text{ eV}$ low-energy plasmon cutoff.
- **Target Crystallography & Multi-Lattice Channeling:** Discrete 3D lattice generation supporting BCC, FCC, Diamond, and HCP structures with analytical Debye-Waller thermal vibration amplitudes ($u_1$) derived from numerical integration of the Debye function $\Phi(\Theta_D/T)$ and thread-safe OpenMP random number generation.
- **Directional Anisotropic Thresholds:** Crystallographic $E_d(\hat{u})$ tensor capturing crowdion and replacement collision sequence (RCS) propagation along close-packed axes ($\langle 100 \rangle, \langle 111 \rangle, \langle 110 \rangle$).
- **Subcascade Fragmentation (RCS-Derived Splitting Threshold):** Thermodynamically and crystallographically derived acoustic blast threshold ($\mu = N_{\text{blast}} \cdot E_{d,avg}$, with $N_{\text{blast}} = 233$ for BCC and $254$ for FCC/HCP) governing when energetic PKAs shatter into distinct subcascades.
- **Arc-dpa Baseline Defect Model:** Athermal Recombination-Corrected dpa model capturing the in-cascade defect efficiency plateau ($\xi(T_d)$).
- **Universal Thermodynamic Morphology & Anisotropic RCS Shell:** Molten core radius ($\sigma_v = k_v (E / \rho E_{coh})^{1/3}$), directional acoustic shell radius ($R_s(\hat{u}) = \sigma_v + \Delta R_{\text{glide}} \frac{E_{d,\text{avg}}}{E_d(\hat{u})}$ with $\Delta R_{\text{glide}} = k_i a_0 E_{d,\min}/E_{m,\text{1D}}$), layered $k_i$ defaults ($0.05$ for BCC Fe, $0.00$ baseline), and acoustic shockwave thickness ($\sigma_i = b \cdot 10^{-6} C_s T_m$).
- **Conserved 3D Gaussian Thermal Diffusion & Ambient-Temperature Melting Baseline:** Energy deposition smoothed via a normalized 3D Gaussian kernel ($\sigma_{\text{th}} = 0.65 a_0$) with electron-phonon coupling ($\eta_{e\text{-ph}} = 0.92$), ambient-temperature sensible heating $3 k_B \max(0, T_m - T_{\text{ambient}})$ referenced to `config.temperature_K`, and Richard's rule latent heat of fusion ($\Delta H_m = 1.15 k_B T_m$), capturing realistic high-temperature molten spike expansion while strictly conserving subdomain damage energy.
- **Multi-Subdomain Interference:** Inter-subdomain acoustic shell overlap ($R_s \pm 3\sigma_i$) and intra-subdomain bisecting-plane kinetic trapping.
- **Physical Density Caps & Exact Integer Mass Conservation:** Bounds on unit cell defect occupancy ($N_V \le \rho a_0^3$, $N_I \le 3$) and remainder-sorted normalization loops ensuring exact $\sum V = \sum I$.
- **Spherical Spontaneous Recombination (Closest-Pair Priority SRV):** Isotropic spherical SRV ($r \le \min(r_{\text{srv}}, \sqrt{3} a_0)$) sorted by Euclidean distance, eliminating Cartesian coordinate bias across both single-event and cumulative modes.
- **BCC Two-Stage Vacancy Loop Collapse & Dislocation Reactions:**
  - *Stage 1:* Direct in-cascade collapse of depleted zones ($S_V \ge S_{\min}^{\text{BCC}} = 28$) into glissile $\frac{1}{2}\langle 111 \rangle$ and sessile $a_0\langle 100 \rangle$ loops via English-Jenkins efficiency scaling.
  - *Stage 2:* Thermally activated shear collapse of 3D voids into loops ($E_{\text{shear}} S_V^{2/3}$ facet barrier).
  - *Stage 3:* Full dislocation reaction network: collinear merge, exothermic $\frac{1}{2}\langle 111 \rangle + \frac{1}{2}\langle 1\bar{1}\bar{1} \rangle \to a_0\langle 100 \rangle$ junction formation, asymmetric loop absorption, orthogonal dipole pinning, and opposite-type prismatic dipole annihilation.
- **FCC Four-State Collapse, SFT Energetics & Reaction Network:**
  - *Material Database:* Intrinsic $\{111\}$ stacking fault energy ($\gamma_{\text{SFE}}$) library across FCC metals (Ag, Au, Pb, Cu, Ni, Al, Pd, Pt, Rh, Ir), with CLI (`--sfe`) and GUI customization for engineering alloys (e.g. 316L steel).
  - *Stage 1:* Direct in-cascade vacancy core collapse into 3D Stacking Fault Tetrahedra (SFTs via the Silcox-Hirsch mechanism), 2D sessile faulted $\frac{1}{3}\langle 111 \rangle$ Frank loops, or 2D glissile $\frac{1}{2}\langle 110 \rangle$ perfect prismatic loops. Non-degenerate per-defect excess energy Boltzmann weighting ($T_{\text{eff}} = 2500\text{ K}$) avoids artificial single-state step functions.
  - *Dynamic SIA Partitioning:* Initial interstitial cluster branching ratio coupled to $\gamma_{\text{SFE}}$ ($P_{\text{glissile}} = \text{clamp}((\gamma_{\text{SFE}} - 20)/150, 0.10, 0.85)$), reproducing predominantly sessile Frank loops in low-$\gamma_{\text{SFE}}$ Cu/316L and predominantly glissile perfect loops in high-$\gamma_{\text{SFE}}$ Al.
  - *Stage 2 & 3 Kinetics:* 3D voids remain stable against thermal shear collapse (ZSW 1987); thermodynamic Frank loop unfaulting beyond $S_{\text{unfault}}$; crystallographic reactions including sessile Lomer-Cottrell locks, sessile Hirth locks, exothermic vector subtraction zipping ($\vec{b}_1 - \vec{b}_2$), Shockley sweeping unfaulting, and glissile SIA loop + vacancy SFT dislocation channel clearing with strict mass conservation ($N_V \equiv N_I$).
- **HCP `<a>` / `<c>` Loop Morphology, Collapse & Reactions ($\alpha$-Ti, $\alpha$-Zr):** Exact HCP atomic volume $\Omega_{\text{HCP}} = \frac{\sqrt{3}}{4} a_0^2 c_0$, built-in basal $I_1$ stacking fault energies (Ti: $150\text{ mJ/m}^2$, Zr: $135\text{ mJ/m}^2$), glissile `<a>`-type $\frac{1}{3}\langle 11\bar{2}0 \rangle$ prismatic loops for SIAs and vacancies, sessile faulted `<c>`-component $\frac{1}{6}\langle 20\bar{2}3 \rangle$ basal vacancy loops via Stage 1/2 collapse, and dedicated HCP dislocation reactions (including $60^\circ$ `<a> + <a>` exothermic zipping).
- **High-Dose Cumulative Damage & Ungated Arrhenius Reaction-Diffusion Kinetics:** Multi-cascade sequential overlap with Damage-Aware Ballistic Dechanneling, planar/curved surface binding barrier refraction ($U_s = E_{\text{coh}}$) with sputtering vacancy injection and backscattering accounting, free-surface ($u = h(v,w)$) 1D loop elastic image-force capture and 3D reaction-diffusion sink absorption, isolated `implanted` ion range tracking, Byggmästar defect suppression, molten core cluster dissolution, crowdion trapping, mass- and stiffness-dependent Debye attempt frequency ($\nu_0 = k_B \Theta_D / h$, zero hardcoded temperature gates), dynamic $D_{98,V}$ kinetic control volume ($V_{\text{kin}} = A_{\text{control}} \cdot D_{98,V}$), element-specific Frenkel pair resistivity $\rho_F(Z)$, dislocation bias ($Z_I = 1.20 > Z_V = 1.00$) with unlocked vacancy absorption on **all** SIA loops (glissile and sessile) using iterative Water-Filling reallocation, coupled quasi-steady Stage V Gibbs–Thomson/Silcox–Whelan/ZSW net thermal dissolution ($K_{\text{net}} = \max(0, K_{\text{emit}} - K_{\text{abs}}(\bar{C}_V))$), Stage 3D thermal-equilibrium SIA climb ($C_V^{\text{eq}}(T)$ with competing-sink screening $\lambda_{\text{scr}, j}$ and post-Step-3C supersaturation gating), $R_j$-weighted void Ostwald ripening, 1D glissile loop glide ($D_{\text{loop}} \propto S^{-0.65}$), homologous dislocation reaction gating ($0.25\,T_m$ BCC / $0.28\,T_m$ FCC & HCP), and decoupled post-tally dpa profiling.
- **2D Dynamic Surface Height Field $h(v, w, t)$, Mullins Smoothing & Viscoelastic Surface Rheology (`--dynamic-surface`, `--surface-rheology`):** Opt-in periodic 2D surface morphology evolution coupling oblique ray topographic shadowing, local inward normal $\hat{\mathbf{n}}_{\text{in}}(v,w)$ sputtering/reflection, volume-conserving Gaussian surface flux deposition (sputter craters, ballistic breakout, loop escape, Stage 3D climb), receding-surface bulk defect sweeping (`sweep_defects_above_surface()`), Carter–Vishnyakov ballistic relaxation, unconditionally stable 2D FFT spectral Mullins surface self-diffusion smoothing ($\partial h/\partial t = -B_s(T)\nabla_\perp^4 h$), optional **Dual-Window Temporal Envelope** ($t_{\text{bal}}, t_{\text{spike}}$) coupled to **Corotational Jeffreys (Jaumann)** or **Convected Jeffreys (Oldroyd-B)** viscoelastic film rheology (degenerating to Orchard 1962 in the Newtonian $De \to 0$ limit), and OVITO-ready `cumulative_surface_heightfield.{txt,vtk}` + `cumulative_surface_rheology.txt` export with simultaneous host crystal and surface volume conservation.
- **Covalent Silicon ($Z=14$) Amorphization & Decoupled 3D Visualization:** 121-point $T_d$ anisotropic $E_d(\hat{\mathbf{u}})$, 3D $1\,a_0$ `AmorphizationField` with flux-shifted $T_c(\dot{\Phi})$, SPER EOR `"+1"` release, Takeda `{311}` 1D rod defects, Orchard arbitrary-thickness viscous flow, and dual **OVITO `3.0.0dev` + PyVista** matrix-free 3D visualization rendering translucent $f_a = 0.5$ a-Si isosurfaces beneath the 2D free-surface mesh alongside sparse $f_a < 0.5$ c-Si defects and emerald-cyan `{311}` EOR bands.
- **Polycrystalline Targets & Grain Boundary Multiscale Co-evolution (Phases 0 – 4B):**
  - *Phase 0 (Voxel-Free Analytical Laguerre-Voronoi & Energy-Capped Box Alignment):* Ingests dual-stream `.seed` and `.euler` files. Precomputes Bunge $Z_1\text{-}X\text{-}Z_2$ frame rotations against 24 cubic symmetry operators $\mathcal{O}_h$ and supports arbitrary homothetic grain-size rescaling (`--grain-size`, `--poly-scale`). Eliminates dense 3D `PolyVoxel` RAM entirely (`0 MB` voxel array), storing sorted analytical Laguerre half-space planes (`LaguerreNeighborPlane`), a fixed $64^3$ triangle-inequality acceleration grid (`1 MB` `SeedHintCell`), and hint-pruned Sparse Active Patches (`uint32_t patch_id`, up to `MAX_ACTIVE_PATCHES = 0x7FFFFFFEu` for $\ge 90\text{ nm}$ / high-grain domains). Automatically couples `.seed` box dimensions, energy-dependent lateral capping ($L_{\text{cap}}(E) = 200\,(E/50\,\text{keV})^{0.40}\text{ \AA}$) with the $\pm 10\%$ snap rule, and `--fluence` / `--flux` scheduling.
  - *Phase 1B (Ballistics, 3D PBC Depth Tiling & Double Exclusion Gate):* Local frame coordinate/velocity transformation ($\mathbf{x}_{\text{loc}} = \mathbf{R}_g^T(\mathbf{x} - \mathbf{s}_g)$) with periodic unit-cell depth tiling (`kx`) for high-energy cascades, coupled with the Double Boundary Exclusion Gate (analytical Domain Ownership Gate via `get_voxel_at()` + $0.65 d_{\text{NN}}$ hard-core cutoff) to eliminate unrelaxed lattice overlap singularities ($b \to 0$ artificial multi-hundred-keV backscattering).
  - *Phase 2B (Graph Thermal Spike & Russian Roulette):* 27-neighborhood discrete graph diffusion querying analytical `get_voxel_at()` on-the-fly ($\alpha_\parallel = 1.50$ intra-boundary wetting, $\alpha_\perp = 0.45$ inter-grain Kapitza resistance, strictly conserving total energy) and local pre-melting enthalpy reduction ($0.75 E_m$). Implements two-step polarized defect partition via Stochastic Remainder Russian roulette, locking boundary-absorbed SIAs against intra-crystal SRV recombination.
  - *Phase 3 (Kinetics, Long-Range Vacancy GB Sink & Analytical Ray–Plane Interception):* Multi-grain GB sink strength (Brailsford & Bullough 1972) with species-signed sink efficiency ($\eta_V = 1.0$ on SIA-rich boundaries to enable self-healing) and spatially resolved long-range vacancy $\to$ GB Green's-function absorption ($P_{\text{GB},V}(d_\perp)$ via `get_distance_to_nearest_gb`), driving realistic high-temperature vacancy Denuded Zones (DZ); 1D glissile loop glide chord truncation ($\ell_{\text{1D}} \le \min(\lambda_{\text{mfp}}, \frac{2}{3} d_g^{(i)}, \sqrt{2 D_{\text{loop}} \Delta t})$); competition between unobstructed free-surface ($x=0$) escape and machine-precision analytical Ray–Plane boundary interception (`trace_ray_for_gb`); in-facet 2D defect homogenization ($D_{\text{GB}} \gg D_{\text{bulk}}$); and crystal-aligned Bai et al. (*Science* 2010) thermally activated SIA loop emission driven by Debye $\nu_0$.
  - *Phase 4B (Hybrid Displacement-Triggered Laguerre Weight Migration & Grain Dissolution Gate):* Surface-integral net volume growth across active grains ($\Delta V_i = \Omega_0 \sum \Delta N$, strictly conserving $\sum_{i \in \text{active}} \Delta V_i \equiv 0.0$ with crystal-structure-dispatched $\Omega_0 = a_0^3/2$ for BCC and $a_0^3/4$ for FCC); incremental transfer delta tracking (`applied_atoms_transferred_i_to_j`) preventing multi-rebake and post-dissolution double counting; regularized equivalent radius increment ($\Delta(r_i^2) = M_{\text{GB}} \frac{\Delta V_i}{2\pi \max(r_i, a_0)}$); hybrid event-driven rebake triggering immediately when clamped grain displacement reaches $\Delta r_{\max} = \max_{i \in \text{active}} |\sqrt{\max(0, r_i^2 + \Delta(r_i^2))} - r_i| \ge 0.25\,a_0$ (`--gb-rebake-disp`), when any grain crosses the Grain Dissolution Gate ($(r_i^2)_{\text{new}} \le (2 a_0)^2$), or when the relative event counter `ions_since_rebake` reaches the fallback ceiling $K_{\text{rebake}} = 50$ (`--gb-rebake`); and analytical hyperplane + $64^3$ hint-grid incremental rebaking (with one-time Phase-0 `misorientation_cache` population) preserving existing patch IDs.
  - *Open-Surface Mass Conservation & Beam Balance Ledger:* Enforces both the generalized open-surface crystal balance $(N_V^{\text{registry}} + \sum N_V^{\text{abs}}) - (N_I^{\text{registry}} + \sum N_I^{\text{abs}}) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}$ and incident beam accounting $N_{\text{ions}} \equiv N_{\text{implanted}} + N_{\text{backscattered}}$ at every ion event and rebake step.

---

## 2. Prerequisites & Build Instructions

### Prerequisites
- **C++ Compiler:** MSVC (Visual Studio 2022/2026), GCC 11+, or Clang 13+ with C++20 and OpenMP support.
- **CMake:** Version 3.15 or newer.
- **Python Environment:** Python 3.9+ with:
  ```bash
  pip install PyQt6 matplotlib numpy pandas scipy
  ```

### Building the C++ Binary

#### On Windows (Visual Studio Native Tools):
```powershell
# From the project root (g:\Files\Projects\BCA_Simulator)
mkdir build
cd build
cmake ..
cmake --build . --config Release
```
This builds the optimized standalone executable at:
`build\Release\bca_simulator.exe` (with `/arch:AVX2` enabled automatically for Release MSVC builds in `CMakeLists.txt` to accelerate SIMD viscoelastic surface kernels).

#### On Linux / macOS:
```bash
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
cmake --build . -j$(nproc)
```

---

## 3. Graphical User Interface (GUI)

Launch the unified 3-mode interactive dashboard with:
```bash
python BCA_GUI.py
```

```
┌───────────────────────────────────────────────────────────────────────────────────────────────┐
│ TOP MODE SWITCHER: [ 1. Single Ion ] | [ 2. Cumulative — Heavy Metal ] | [ 3. Semiconductor ] │
├──────────────────────────────────────────┬────────────────────────────────────────────────────┤
│ LEFT PANEL: 5 TABS (129 CLI) & RUN DOCK  │ RIGHT PANEL: WORKSPACE BAR & MODE-AWARE TABS (7)   │
│ Quick Scenario: [Mode-Scoped Presets]    │ Source: [dir] [Load] [Compare+] [View] [Slice][Exp]│
│ ──────────────────────────────────────── │ ── Single Ion ── │ ── Heavy Metal ── │ ── Si ──── │
│ [1. Beam & Target]  Cards 1A–1D (+Ion/OR)│ Trajectories     │ Overview (+S-N)   │ Overview   │
│ [2. Irrad & Surf]   Cards 2A–2E (+Surf/Am│ Implantation+PRAL│ Depth (+20-Slab)  │ Depth      │
│ [3. Morph & Clust]  Cards 3A–3E (+HCP)   │ Defect (+NRT/MD) │ Clusters (HCP/FCC)│ Amorph/311 │
│ [4. Poly & GB]      Cards 4A–4C          │ Cluster Dist     │ GB & Microstruct  │ Surf 2D/FFT│
│ [5. Out & Bench]    Cards 5A–5D (Matrix) │ Subdomain Vol/3D │ Surface (2D/FFT)  │ 3D Si/XTEM │
│ ──────────────────────────────────────── │ Benchmark Report │ Slice Ledger      │ Slice Ledg.│
│ Tier: [Single Run] | [Benchmark Matrix]  │  & Gallery (5x)  │ Benchmark Report  │ Bench. Rep.│
│ CLI Preview: ...             [Copy CLI]  │ ┌────────────────────────────────────────────────┐ │
│ Working Dir: [path] [Select Dir*][New]   │ │ Interactive Plots, AFM/FFT, 3D Silicon Preview,│ │
│ [Check Readiness / ▶ Run]     [■ Stop]   │ │ Markdown Reports, 4×5 Montages & CSV Explorer  │ │
│ Progress & Telemetry / Console Stream    │ └────────────────────────────────────────────────┘ │
└──────────────────────────────────────────┴────────────────────────────────────────────────────┘
* Select Dir color: Green = empty/new folder, Amber = non-empty (item count), Red = invalid path.
```

### Four-Mode Architecture & Execution Tiers

The top **Mode Switcher Bar** (backed by the extensible `gui/mode_profiles.py` registry) isolates workflows across four physical domains while preserving independent parameter snapshots per mode and **completely hiding** inapplicable cards:

1. **`Single Ion`:** OpenMP single-cascade physics, channeling, range/straggling, and primary FP/cluster/subdomain morphology. Automatically hides cumulative kinetics, dynamic surface, and amorphization cards; unlocks the `Si Channeling & SRIM (figSi1)` benchmark checkbox when target $Z \in \{14, 6\}$.
2. **`Cumulative — Heavy Metal`:** Sequential high-dose overlap for BCC/FCC/HCP metals (`Fe`, `W`, `Cu`, `Ni`, `Ti`, `Zr`, ...), grain boundary co-evolution, and 2D dynamic surface morphology (`Card 2D`). Automatically hides semiconductor amorphization cards and reveals `Card 3D (HCP <a>/<c> Collapse)` for HCP targets.
3. **`Cumulative — Semiconductor`:** Covalent diamond-cubic Silicon ($Z=14$) workflows featuring foreign-ion implantation (`B`/`P`/`As`/`Ar` $\to$ `Si`), precision Oen–Robinson/$Z_1$ stopping (`Card 1C`), 3D amorphization & Orchard viscoelastic flow (`Card 2E`), dynamic surface swelling/erosion (`Card 2D`), and Takeda `{311}` EOR kinetics while hiding metallic BCC/FCC/HCP collapse cards.
4. **`Cumulative - Anneal (TDS / Resistivity)`:** Unified post-implantation annealing mode integrating **Isochronal Annealing Resistivity Recovery** ($\Delta\rho(T)/\Delta\rho_0$ and differential $-\mathrm{d}(\Delta\rho/\Delta\rho_0)/\mathrm{d}T$ Stage I–V curves across metals and Si, written to `cumulative_anneal_recovery.txt`) and coupled $\text{He} \to \text{Si}$ nanobubble/nanocavity evolution, shallow blistering (`0.1–5 keV`), overpressure loop punching, and Thermal Desorption Spectroscopy (`Card 2F`), featuring 5 one-click TDS/Isochronal presets, the interactive **`Anneal (TDS & Resistivity)`** tab (`gui/viz_tabs_tds.py`), pressure-colored 3D bubble rendering, and the `Suite 4: He -> Si (figSi4)` benchmark bridge.

The pinned **Execution Dock** provides:
- **Execution Tier (`Single Run` vs. `Benchmark Matrix`):** Switches between executing a single `bca_simulator.exe` run (two-layer `Check Readiness` $\to$ `▶ Run Simulation` gate) and running any combination of the **5 automated benchmark suites** in the background via `BenchmarkSuiteWorker` with live cell progress (`已完成 X / N 单元`) and safe `■ Stop` cancellation.
- **Quick Working Directory Row (directly below `CLI Preview`):** Displays and edits the active working directory (bidirectionally synced with Card 5C) with a color-coded **`Select Dir`** button (**green** = empty or new folder ready to create, **amber** = non-empty folder showing item count, **red** = invalid file path) and a 1-click **`New Empty`** button.

### Partitioned Control Card Tabs (160/160 CLI Flags)

All **160 functional CLI flags** in `src/main.cpp` are bidirectionally serialized (CLI generation + `run_config.json` reverse-sync) across five scrollable tabs:

1. **`1. Beam & Target` (Cards 1A – 1D):**
   - *Card 1A (Incident Beam & Projectile):* Energy (`--energy-kev`), polar/azimuth angles (`--angle`, `--azimuth`), temperature (`--temp`), electronic stopping (`--elec-stop`), foreign-ion projectile selector (`Self-Ion` or presets `B/P/As/Ar/He` / custom `--ion-z`, `--ion-m`), and deterministic RNG `--seed`.
   - *Card 1B (Material & Lattice):* 92-element preset library + `Custom...`, lattice mode (`--mode 0/1`), atomic $Z/M/\rho/a_0$ (`--target-*`), optional `--ed-min`, and read-only DB summary.
   - *Card 1C (Precision Stopping & Kinetics Overrides):* `--or-alpha`, `--elec-local-weight`, `--elec-z1-scale`, `--srv-radius`, `--surface-binding-ev`, `--em-i`, `--em-v`, `--thermal-spike-eta-eph`, `--ed-grid-file`, and `--rho-fp`.
   - *Card 1D (Source Emission & Surface Frame):* Planar vs. point emission (`--planar-emission` / `--point-emission`), `--planar-length`, `--point-origin`, `--hkl`, and trajectory recording (`--record-traj` / `--max-traj`).
2. **`2. Irradiation & Surface` (Cards 2A – 2F):**
   - *Card 2A–2B (Dose Schedule, Time Step & PBC):* `--cumulative`, mutually exclusive Dose Schedule (`--ions` / `--fluence` / implied box), Boundary-Time Mode (`Δt=0` / `--flux` / `--dose-rate` / `--delta-t`), `--control-box`, and `--evol-mode`.
   - *Card 2C (Open-Surface Sink & Implanted Ledger):* `--no-sputter-vacancies`, `--no-surface-sink`, `--no-ballistic-surface-escape`, `--no-implanted-tracking`, and `--surface-image-a0`.
   - *Card 2D (Dynamic Surface Heightfield & Viscoelastic Rheology — Cumulative modes):* `--dynamic-surface` / `--no-dynamic-surface`, `--surface-grid`, `--surface-sigma`, `--surface-qs-ratio`, `--surface-qs-ev`, `--surface-ballistic-smooth`, `--surface-funnel-radius`, `--surface-funnel-strength`, `--surface-bh-amp`, `--surface-es-barrier`, `--surface-es-strength`, `--surface-es-slope-sat`, `--surface-gb-groove`, `--surface-diff-sputter`, plus all 9 viscoelastic rheology & temporal-envelope controls (`--surface-rheology`, `--visc-lambda1`, `--visc-beta`, `--visc-de-target`, `--visc-eta0`, `--visc-film-thickness`, `--spike-dth`, `--spike-envelope`, `--spike-substeps`).
   - *Card 2E (3D Amorphization & Orchard Flow — Semiconductor / TDS modes):* `--enable-amorphization` / `--no-amorphization`, `--am-voxel-a0`, `--am-crit-ev-a3`, `--am-het-gain`, `--am-rec-emin`, `--am-rec-epocket`, `--am-swelling-strain`, and `--am-rad-visc-eta-flux`.
   - *Card 2F (Thermal Anneal — Cumulative - Anneal (TDS / Resistivity) mode):* `--enable-he-bubbles` / `--no-he-bubbles`, `--he-em-ev`, `--he-esol-ev`, `--he-d0-a2-s`, `--he-cap-fracture-gpa`, `--he-elastic-swelling` / `--no-he-elastic-swelling`, post-anneal schedule (`Disabled` / `Isothermal` / `Linear TDS Ramp` / `Isochronal Step Anneal`), `--post-anneal-{isochronal,no-isochronal}`, and `--post-anneal-{temp,end-temp,time,ramp,steps}` with live ramp/isochronal step readout.
3. **`3. Morphology & Clusters` (Cards 3A – 3E):**
   - *Card 3A (Arc-dpa & Thermal Spike):* `--b-arc`, `--c-arc`, `--overlap-scalar`, `--intra-scalar`, `--intra-loop-eta`, `--intra-gate-power`, `--kv`, `--b-scaler`, `--r-glide` / `--ki` / `--auto-r-glide`, and `--inter-overlap` / `--intra-overlap`.
   - *Card 3B (BCC V-Loop Collapse):* `--vloop-111-ratio`, `--vloop-beta0`, `--vloop-min-size`.
   - *Card 3C (FCC Collapse & SFE):* `--sfe`, `--fcc-vloop-beta0`, `--fcc-vloop-min-size`.
   - *Card 3D (HCP `<a>`/`<c>` Collapse):* Auto-Boltzmann or explicit `--hcp-vloop-c-ratio`, `--hcp-vloop-beta0`, `--hcp-vloop-min-size`.
   - *Card 3E (Semiconductor EOR `{311}` Summary):* Contextual readout for Diamond Cubic Takeda `{311}` / `{111}` Frank / `1/2<110>` EOR kinetics.
4. **`4. Polycrystal & GB` (Cards 4A – 4C):**
   - Full Phase 0–4B controls (`--poly-seed`, `--poly-euler`, `--poly-scale`, `--grain-size`, `--poly-tile-x`, `--poly-tile-shuffle`, `--auto-box-cap`, `--box-cap-tol`, `--gb-thickness`, `--gb-voxel`, `--gb-sat`, `--gb-rebake`, `--gb-rebake-disp`, and all 7 $S_{\text{GB}}$ thermodynamic scaling flags).
5. **`5. Output, Runner & Benchmark Matrix` (Cards 5A – 5D):**
   - *Card 5A–5C:* `--tally-mode`, `--tally-bin`, `--export-ovito`/`--no-export-ovito`, `--export-subdomains`/`--no-export-subdomains`, `--evo-interval` (+ `Align Rebake`), structured slice archival, working directory selector, executable path, and pre-run cleanup toggle.
   - *Card 5D (Benchmark Matrix Config — visible in `Benchmark Matrix` tier):* Mode-filtered benchmark suite checkboxes, preset JSON loader, structured fields (`Elements`, `Energies`, `Temperatures`, `Fluences`, `Fluxes`, `Workers`, `--keep-raw`), and **`Advanced JSON Editor...`** modal dialog for full custom matrix editing.

### Right-Side Results Workspace & Visualization Tabs

The top **Results Workspace Bar** provides **`Load Results...`** (auto-detecting single-event folders, cumulative archives, multi-run parent directories, and all **5 Benchmark report directories**, automatically switching to the matching mode and reverse-syncing `run_config.json`), **`Compare (+)` / `Clear`**, **`View`**, global **`Slice`** scrubbing, and 1-click **`Export Analysis Pack`**.

- **Single Ion Mode Tabs (7):**
  1. **Trajectories:** Interactive 2D/3D HKL-frame scatter views (`trajectories.txt`).
  2. **Implantation Profile:** Stopped ion histogram (`depths.txt`) with live **Biersack PRAL** ($R_p \pm \Delta R_p$) and **Si SRIM-2013** reference overlays + deviation readout.
  3. **Defect Depth Profile:** Depth profile (`defect_profile.txt`) paired with **NRT-1975 / arc-dpa / Literature MD** yield comparison bars and PRAL damage peak $x_{E_d}$ marker.
  4. **Cluster Distribution**, **5. Subdomain Volume**, **6. Subdomains (First 10)**.
  7. **Benchmark Report & Gallery:** Unified viewer for `FP`, `Depth`, and `Si Channeling` benchmark outputs.
- **Cumulative — Heavy Metal Mode Tabs (7):**
  1. **Overview & Conservation:** Dual `PASS/FAIL` conservation badges, 7 KPIs, and 2×2 evolution canvas with overlaid **Schilling–Nakagawa** $\Delta\rho(\text{dpa})$ saturation fit and $R^2$ badge.
  2. **Depth & Implantation:** Multi-slice `planar`/`hemisphere`/`cylindrical` views, `IMPLANTED` range histogram, and switchable **20-Slab End-State Densities** (volumetric/areal/dislocation line density).
  3. **Clusters & Loops:** Crystal-dispatched `BCC` ($\frac{1}{2}\langle 111\rangle$/$\langle 100\rangle$), `FCC` (SFT/Frank/Perfect), and `HCP` (`<a>`/`<c>` with $f_{\langle c\rangle}$) population and radius evolution.
  4. **GB & Microstructure:** 3-stratum depth-layer GB absorption and Phase 4B migration diagnostics.
  5. **Surface Morphology (2D/FFT):** Slice-synced 2D `h(v,w)` AFM heightfield map, $R_q(\Phi)/\langle h\rangle(\Phi)/R_z(\Phi)$ curves with roughening exponent $\beta$ fit, 2D FFT PSD with $k_\parallel/k_\perp$ anisotropy, and real-time surface volume balance badge.
  6. **Slice Ledger & Archive:** Master slice table, JSON metadata inspector, and async OVITO VTK/preview triggers.
  7. **Benchmark Report & Gallery:** Loads `Accumulation` (`figA1–A6`) and `Surface Evolution` (`figS1/S3` + **4×5 20-Snapshot Montage** browser) reports, figures, and CSV matrices.
- **Cumulative — Semiconductor Mode Tabs (7):**
  1. **Overview & Conservation:** Dual **extended** conservation badges (host mass including `V_am/I_am` + surface volume including `V_am,swell`).
  2. **Depth & Implantation:** Dopant $R_p$, bulk V/I depth profiles, and amorphous interface markers.
  3. **Amorphization & EOR `{311}`:** $\langle f_a(x)\rangle$ & area-amorphous fraction profiles, multi-slice $d_{0.5}/d_{0.85}(\Phi)$ thickness growth, `"+1"` net excess interstitial depth profile, and Takeda `{311}` rod length/count + `{111}` Frank / `1/2<110>` EOR loop evolution.
  4. **Surface Morphology (2D/FFT):** Reused heightfield/FFT workspace highlighting negative-depth amorphous swelling uplift vs. sputter craters and Orchard viscous smoothing.
  5. **3D Silicon & XTEM:** Inline viewer switching between `silicon_3d_panel.png`, `ovito_preview.png`, and `ovito_preview_xtem.png`, with on-demand headless re-render controls (`f_a` threshold, `amber/magenta`, `--dual-isosurface`, `--show-implanted`) plus 1-click **PyVista 3D Viewer** and **`visualization.ovito`** launchers.
  6. **Slice Ledger & Archive:** Extended with `d_aSi (Å)`, `V_am,swell (Å³)`, and `{311} Rods` columns.
  7. **Benchmark Report & Gallery:** Loads `Silicon_Benchmark_Report.md`, `figSi1–Si3`, and all 3 Silicon benchmark CSV tables.
- **Cumulative - Anneal (TDS / Resistivity) Mode Tabs (8):**
  1. **Anneal (TDS & Resistivity):** Dedicated multi-view interactive workspace (`Combined`, `Isochronal Resistivity Focus`, `He Bubbles & TDS Focus`) displaying Isochronal Annealing Resistivity Recovery ($\Delta\rho/\Delta\rho_0$ and differential Stage I–V spectrum $-\mathrm{d}(\Delta\rho/\Delta\rho_0)/\mathrm{d}T$ on fixed pre-anneal reference volume), TDS outgassing rate $dN_{\text{out}}/dt$ + retained He %, 1D He depth profile, and Carnahan–Starling bubble radius–pressure phase map, paired with `Δρ₀ -> Δρ_end` & `He Cons` badges and a switchable `Recovery Steps / CS He Bubbles` table.
  2–8. Shares `Overview & Conservation`, `Depth & Implantation`, `Amorphization & EOR {311}`, `Surface Morphology (2D/FFT)` (with $-V_{\text{bub,el}}$ surface volume audit), `3D Silicon & XTEM` (with pressure-colored 3D He bubbles), `Slice Ledger & Archive`, and `Benchmark Report & Gallery` (`Suite 4: He -> Si` / `figSi4`).

- **Unified `Benchmark Report & Gallery` Capabilities (All 5 Suites):**
  - Renders full Markdown reports (`FP`, `Depth`, `Accumulation`, `Surface`, `Silicon`) in-app;
  - Browses all 300-DPI summary figures and 4×5 surface montages with category filters, search box, Fit/100%/+/- zoom, and `Save Copy...`;
  - Explores every generated CSV matrix with live substring filtering and numerical column sorting.

---

## 4. Command-Line Interface (CLI)

The simulator can be run in batch mode or integrated into automated Python scripts via `bca_simulator.exe`.

### Keyword Flag Mode (Recommended)

Pure keyword flags provide complete, self-documenting control over beam geometry, material properties, cumulative damage, open-surface exchange, defect morphology, polycrystalline evolution, and post-processing without requiring positional arguments (or optionally combined after leading positional arguments):

```powershell
# Pure keyword invocation (recommended, avoids positional num_ions override)
.\build\Release\bca_simulator.exe --energy-kev 100 --mode 1 --temp 300 --cumulative --flux 1e13 [flags]

# Mixed positional + keyword invocation (legacy scripts)
.\build\Release\bca_simulator.exe <energy_keV> <mode> <angle_deg> <num_ions> <record_traj> \
  <Z> <M> <rho> <a0> [flags]
```

#### Beam, Target, Emission & Baseline Morphology Flags:
| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `--energy-kev` | `<double>` | Incident ion kinetic energy strictly in keV (no eV auto-switching above `1000`). | `10.0` |
| `--mode` | `<0\|1\|amorph\|cryst>` | Target structure mode (`0`/`amorphous` or `1`/`crystalline`). | `1` |
| `--angle` / `--azimuth` | `<double>` | Incident polar angle $\theta$ and azimuthal angle $\phi$ (deg). | `0.0` / `0.0` |
| `--record-traj` / `--no-record-traj` | *(none)* | Enable or disable 3D particle path output to `trajectories.txt`. | `false` (`true` in GUI single-event) |
| `--max-traj` | `<int>` | Maximum cascades written to `trajectories.txt` (`0` = follow final `num_ions`). | `num_ions` when enabled |
| `--target-z` | `<int>` | Target atomic number $Z$; auto-populates omitted $M, \rho, a_0$ from `MaterialDatabase`. | `26` (Fe) |
| `--target-m` / `--target-rho` / `--target-a0` | `<double>` | Target atomic mass (amu), mass density ($\text{g/cm}^3$), and lattice parameter ($\text{\AA}$). | Fe DB |
| `--ion-z` / `--ion-m` | `<int>` / `<double>` | Incident projectile atomic number and mass (`<0` = self-ion `target->Z` / `target->M`, enabling heterologous implantation such as `B / As / Ar -> Si`). | `-1` (self-ion) |
| `--planar-emission` / `--point-emission` | *(none)* | Select random lateral planar window emission vs. single point origin. | Planar (`--planar-emission`) |
| `--hkl` | `<h,k,l>` | Comma-separated surface normal Miller indices (e.g. `1,0,0`). | `1,0,0` |
| `--planar-length` / `--point-origin` | `<double>` / `<x,y,z>` | Planar emission window length ($\text{\AA}$) or point origin coordinates ($\text{\AA}$). | `100.0` / `0,0,0` |
| `--ed-min` | `<double>` | Minimum threshold displacement energy override in eV (`<0` = DB default). | `-1.0` |
| `--b-arc` / `--c-arc` | `<double>` | Arc-dpa power-law exponent and high-energy asymptotic efficiency. | `-0.568` / `0.286` |
| `--elec-stop` / `--no-elec-stop` | `<0\|1>` / *(none)* | Toggle non-local + Oen-Robinson electronic stopping. | Enabled (`1`) |
| `--overlap-scalar` / `--kv` / `--b-scaler` | `<double>` | Inter-subdomain overlap scalar, molten core $k_v$, and shockwave scaler $b$. | `0.25` / `0.58` / `0.11` |
| `--intra-scalar` / `--intra-loop-eta` / `--intra-gate-power` | `<double>` | Supercritical intra-subdomain normalized overlap scalar $\beta_{\text{intra}}$, bisecting-plane loop sweep fraction $\eta_{\text{loop}}$, and $\mu$-gate exponent $p$. | `18.0` / `0.25` / `2.50` |
| `--auto-r-glide` | *(none)* | Auto-loads `MaterialDatabase` `delta_R_glide_default` when `--r-glide` and `--ki` are omitted. | `false` |
| `--inter-overlap` / `--intra-overlap` | `<0\|1>` | Enable/disable inter-subdomain acoustic overlap and intra-subdomain overlap. | `1` / `1` |

#### Cumulative & Microstructural Evolution Flags:
| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `--cumulative` | *(none)* | Activates multi-ion cumulative damage mode with cross-cascade overlap. | `false` |
| `--flux` | `<double>` | Incident ion flux $\phi$ ($\text{ions/cm}^2\text{/s}$); enables lateral PBC and auto-computes $\Delta t_{\text{event}} = 1 / (\phi A)$ when `--delta-t` is omitted. | `0.0` |
| `--dose-rate` | `<double>` | Continuous damage rate ($\text{dpa/s}$). | `0.0` |
| `--delta-t` | `<double>` | Explicit inter-cascade interval $\Delta t_{\text{event}}$ (s); disables PBC (open $\mathbb{R}^3$) unless paired with `--flux`. | `0.0` |
| `--temp` | `<double>` | Target temperature in Kelvin (governs thermal annealing and diffusion). | `300.0` |
| `--ions` / `--num-ions` | `<int>` | Total sequential incident ion count (overrides positional `num_ions` and sets explicit ion-count override). | `100` |
| `--fluence` | `<double>` | Target ion fluence $\Phi$ ($\text{ions/cm}^2$). Couples with finalized lateral BCA area $A$ to compute `num_ions` (or implies seed box size $L_{\text{implied}}$ when paired with explicit ion count on unscaled `.seed`). | `0.0` |
| `--energy` | `<double>` | Incident ion kinetic energy in keV (values $\ge 1000$ treated as eV; overrides positional `energy_keV`). | Positional |
| `--control-box`| `<Ly,Lz>` | Lateral control footprint dimensions in $\text{\AA}$ along $Y$ and $Z$ (e.g. `120,120` or `200,200`; overrides automatic `.seed` alignment/capping). Legacy alias: `<Lx,Ly>`. | Auto / `200,200` |
| `--box-ly` | `<double>` | Lateral control footprint length along $Y$ in $\text{\AA}$ (legacy alias: `--box-lx`; overrides auto alignment). | Auto / `200.0` |
| `--box-lz` | `<double>` | Lateral control footprint length along $Z$ in $\text{\AA}$ (legacy alias: `--box-ly` when paired with `--box-lx`; overrides auto alignment). | Auto / `200.0` |
| `--evol-mode` | `<0\|1\|2>` | Inter-cascade kinetics selector (no hardcoded temperature gates; driven continuously by Arrhenius factors & Debye $\nu_0$):<br>• `0`: Athermal / frozen microstructures.<br>• `1`: SIA sink sweep + 1D loop glide + dislocation reactions.<br>• `2`: Full coupled Stage I–V kinetics (Gibbs–Thomson/Silcox–Whelan thermal dissolution, unlocked glissile loop V absorption, Ostwald ripening, and long-range GB/surface vacancy sinks). | `1` |
| `--r-glide` / `--delta-r-glide` | `<double>` | **Primary** crowdion morphology parameter: ballistic crowdion glide distance $\Delta R_{\text{glide}}$ in $\text{\AA}$ (shared across **both single-cascade and cumulative modes**; overrides `--ki` and positional Arg #25 `ki`). | `0.0` (`6.05` Fe, `15.05` W) |
| `--ki` | `<double>` | **Auxiliary** dimensionless crowdion shell offset scaler $k_i$ (legacy fallback via $\Delta R_{\text{glide}} = k_i a_0 E_{d,\min}/E_{m,\text{1D}}$ when `--r-glide` is not set). | `0.0` (`0.0050` Fe, `0.0023` W) |
| `--no-sputter-vacancies` | *(none)* | Disables surface vacancy injection for sputtered target recoils (`N_sputtered`). | Sputter vacs ON |
| `--no-surface-sink` | *(none)* | Disables free-surface ($x=0$) 1D loop image-force escape and 3D reaction-diffusion sink; restores legacy front-wall reflection. | Surface sink ON |
| `--no-ballistic-surface-escape` | *(none)* | Disables outward vacuum escape of shallow acoustic-shell interstitial clusters across $x < 0$. | Ballistic escape ON |
| `--no-implanted-tracking` | *(none)* | Disables isolated primary ion range and backscattering (`N_implanted`, `N_backscattered`) ledger recording. | Tracking ON |
| `--surface-image-a0` | `<double>` | Elastic image-force surface capture standoff baseline in units of $a_0$ (effective threshold $\max(\text{val}\cdot a_0, \, 2 r_d)$). | `3.0` |
| `--dynamic-surface` / `--no-dynamic-surface` | *(none)* | Enables or disables the opt-in 2D periodic dynamic surface height field $h(v, w, t)$ for surface recession, adatom hillock growth, local normal sputtering, and spectral Mullins smoothing. | Disabled (`false`) |
| `--surface-grid` | `<double>` | Target lateral grid cell spacing in $\text{\AA}$ for the power-of-2 surface FFT mesh ($N_v, N_w \in [16, 128]$). | `5.0` |
| `--surface-sigma` | `<double>` | Volume-conserving periodic Gaussian flux splatting width in $\text{\AA}$ (`0.0` uses exact 4-cell bilinear splatting). | `4.0` |
| `--surface-qs-ratio` | `<double>` | Gjostein surface self-diffusion activation energy ratio $Q_s / E_{\text{coh}}$ governing $B_s(T)$ in Mullins thermal smoothing. | `0.38` |
| `--surface-qs-ev` | `<double>` | Explicit override for surface self-diffusion activation energy $Q_s$ in eV (`<0` uses `--surface-qs-ratio` $\times E_{\text{coh}}$). | `-1.0` |
| `--surface-ballistic-smooth` | `<double>` | Per-cascade energy-coupled Carter–Vishnyakov ballistic surface smoothing baseline $\nu_{\text{bal}}$ in $\text{\AA}^2$ (mildly scaled by near-surface nuclear energy $E_{\text{nuc,surf}}$ and $1000\text{ \AA}^2$ ref footprint). | `0.5` |
| `--surface-funnel-radius` | `<double>` | Athermal downhill funneling lateral capture radius in units of $a_0$ for arriving adatoms / escaped SIAs (`0.0` disables funneling). | `1.5` |
| `--surface-funnel-strength` | `<double>` | Dimensionless downhill funneling height-bias weight guiding arriving adatoms toward lower-lying step-edge hollows. | `1.25` |
| `--surface-gb-groove` | `<double>` | Polycrystal Mullins GB thermal grooving equilibrium dihedral tangent slope $m_0$ (Read–Shockley misorientation weighted; `0.0` disables). | `0.16` |
| `--surface-diff-sputter` | `<double>` | Polycrystal grain-orientation surface binding modulation amplitude $\delta_{\text{ori}}$ across $\{110\}/\{111\}/\{100\}/\{0001\}$ surfaces (`0.0` disables). | `0.18` |
| `--surface-bh-amp` | `<double>` | Oblique-incidence Bradley–Harper anisotropic curvature instability scaling multiplier (`0.0` disables). | `1.0` |
| `--surface-es-barrier` | `<double>` | Ehrlich–Schwoebel step-edge barrier $E_{\text{ES}}$ in eV (`<0` uses $0.04\,E_{\text{coh}}$; `0.0` disables). | `-1.0` |
| `--surface-es-strength` | `<double>` | Dimensionless Ehrlich–Schwoebel mound coarsening strength relative to $D_s(T)$, thermally quenched above $0.45\,T_m$ via $\exp(-(T/0.45\,T_m)^4)$ (`0.0` disables). | `0.06` |
| `--surface-es-slope-sat` | `<double>` | Conserved Villain/Siegert–Plischke ES saturation slope $s_0$ capping mound steepness. | `0.65` |
| `--surface-rheology` | `<string>` | Surface viscoelastic constitutive model: `newtonian` (exact Orchard 1962 baseline), `corotational_jeffreys` (Jaumann corotational derivative, bounded shear thinning & $N_2 = -N_1/2$), or `convected_jeffreys` (Oldroyd-B upper-convected comparison). | `newtonian` |
| `--visc-lambda1` | `<double>` | Viscoelastic relaxation time $\lambda_1$ in seconds (`<=0` disabled unless `--visc-de-target > 0`). | `0.0` |
| `--visc-beta` | `<double>` | Jeffreys retardation-to-relaxation ratio $\beta = \lambda_2 / \lambda_1 = \eta_s / \eta_0 \in [10^{-3}, 0.999]$. | `0.10` |
| `--visc-de-target` | `<double>` | Direct cascade Deborah number $De_{\text{spike}} = \lambda_1 / t_{\text{spike}}$ override for phase-diagram sweeps (`<0` uses explicit `--visc-lambda1`). | `-1.0` |
| `--visc-eta0` | `<double>` | Explicit zero-shear viscoelastic film viscosity $\eta_0$ override in $\text{Pa}\cdot\text{s}$ (`<0` auto-selects spike viscosity in Window I and radiation-enhanced $\eta_{\text{rad}}$ in Window II). | `-1.0` |
| `--visc-film-thickness` | `<double>` | Explicit viscoelastic film thickness $h_{\text{eff}}$ override in $\text{\AA}$ (`<0` auto-uses live `AmorphizationField` $h_a$ or near-surface spike radius $R_{s,\text{surf}}$). | `-1.0` |
| `--spike-dth` | `<double>` | Thermal-spike surface thermal diffusivity $D_{\text{th}}$ override in $\text{cm}^2/\text{s}$ (`<0` auto-loads from `MaterialDatabase::get_thermal_diffusivity_cm2_s`). | `-1.0` |
| `--spike-envelope` | `<string>` | Normalized temporal loading envelope $w(t)$ across Window I $[0, t_{\text{spike}}]$: `exp`, `gauss`, or `step`. | `exp` |
| `--spike-substeps` | `<int>` | Number of temporal substeps across Window I ($[0, t_{\text{spike}}]$) and Window II elastic-rebound stage (`[1, 128]`). | `16` |

> [!NOTE]
> **Coordinate Frame & Lateral Periodic Boundary Conditions:**
> In BCA Simulator, coordinates are strictly defined as follows:
> - **Penetration Depth ($+X$ / $\hat{\mathbf{u}}$)**: The target occupies the positive half-space $x \ge 0$. Ion cascades and atomic displacements propagate freely into the target along depth $+X$. Depth boundaries remain open (unbounded semi-infinite medium; sputtered atoms exit across $x = 0$). In polycrystalline targets, depth $+X$ unit-cell indexing wraps collision-partner lookups periodically across repeated microstructure blocks.
> - **Lateral Surface Plane ($Y, Z$ / $\hat{\mathbf{v}}, \hat{\mathbf{w}}$)**: Orthogonal to the depth penetration vector. When flux-driven periodic boundary conditions are active (`--flux`), Periodic Boundary Conditions (PBC) wrap defects across the lateral cross-sectional footprint $A = L_y \times L_z$ over $y \in [-L_y/2, L_y/2)$ and $z \in [-L_z/2, L_z/2)$.
> - **CLI Alignment**: To eliminate cognitive conflict with depth $X$, `--box-ly` ($Y$-length) and `--box-lz` ($Z$-length) are the primary flags. Legacy syntax `--box-lx` and `--box-ly` remains fully supported for backward compatibility.

#### Crystal Defect Morphology & Resistivity Flags:
| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `--sfe` | `<double>` | Override $\{111\}$ intrinsic (FCC) or $I_1$ basal (HCP) stacking fault energy $\gamma_{\text{SFE}}$ in $\text{mJ/m}^2$. | Database |
| `--rho-fp` | `<double>` | Override specific Frenkel pair resistivity $\rho_F$ in $\mu\Omega\cdot\text{cm/at}\%$ (`<0` = auto element table from Landolt–Börnstein III/25). | `-1.0` |
| `--fcc-vloop-beta0`| `<double>` | In-cascade FCC vacancy cluster collapse saturation efficiency $\beta_{\text{FCC}}$. | `0.55` |
| `--fcc-vloop-min-size`| `<int>` | Minimum core vacancy cluster size for in-cascade FCC collapse ($n=4$ SFT magic size).| `10` |
| `--hcp-vloop-beta0`| `<double>` | In-cascade HCP vacancy cluster collapse saturation efficiency $\beta_{\text{HCP}}$. | `0.40` |
| `--hcp-vloop-min-size`| `<int>` | Minimum core vacancy cluster size for in-cascade HCP collapse (`<a>` vs. `<c>`). | `18` |
| `--hcp-vloop-c-ratio`| `<double>` | Override HCP `<c>`-component basal vacancy loop branch fraction (`<0` = thermodynamic Boltzmann weighting). | `-1.0` |
| `--vloop-111-ratio`| `<double>` | In-cascade $\frac{1}{2}\langle 111 \rangle$ vacancy loop fraction in BCC targets ($<0$ = auto: $0.35$ for Fe, $0.85$ for others). | `-1.0` |
| `--vloop-beta0`| `<double>` | In-cascade BCC vacancy loop collapse saturation efficiency $\beta_0$. | `0.30` |
| `--vloop-min-size`| `<int>` | Minimum core vacancy cluster size for in-cascade BCC collapse. | `28` |

#### Covalent Semiconductor (Silicon) & 3D Amorphization Flags (Phase 1 + Phase 2):
| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `--srv-radius` | `<double>` | Override spontaneous recombination radius in units of $a_0$ (auto-scaled to $0.80\,a_0 \approx 4.34\text{ \AA}$ for `DIAMOND`). | `3.0` (`0.80` Si) |
| `--surface-binding-ev` | `<double>` | Override surface binding energy $U_s$ in eV (`<0` = target $E_{\text{coh}}$). | `-1.0` |
| `--em-i` / `--em-v` | `<double>` | Override 3D SIA / vacancy migration barrier in eV (`<0` = `MaterialDatabase`: $0.90\text{ eV}$ / $0.45\text{ eV}$ for Si). | `-1.0` |
| `--thermal-spike-eta-eph` | `<double>` | Override thermal-spike electron-phonon coupling $\eta_{e\text{-ph}}$ (`<0` = DB: `0.92` metals, `0.60` Si). | `-1.0` |
| `--ed-grid-file` | `<filepath>` | Load external 121-point (66 pos + 55 neg, or 66+66) $T_d$ directional $E_d(\hat{\mathbf{u}})/E_{d,\min}$ table for `DIAMOND`. | `""` |
| `--enable-amorphization` / `--no-amorphization` | *(none)* | Enable/disable 3D `AmorphizationField` for `COVALENT_SEMICONDUCTOR` targets in cumulative mode. | Enabled (`true`) |
| `--am-voxel-a0` | `<double>` | Amorphization voxel edge length in units of $a_0$ ($1.0\,a_0 = 5.431\text{ \AA}$ for Si). | `1.0` |
| `--am-crit-ev-a3` | `<double>` | Critical nuclear energy density $E_{\text{am}}^{\text{crit}}$ in $\text{eV/\AA}^3$ ($5.5\times 10^{23}\text{ eV/cm}^3 \approx 11\text{ eV/atom}$). | `0.55` |
| `--am-het-gain` | `<double>` | Damage-assisted heterogeneous amorphization gain $\gamma_{\text{het}}$. | `1.5` |
| `--am-rec-emin` / `--am-rec-epocket` | `<double>` | Inter-cascade graded thermal recovery barrier lower/upper bounds in eV ($E_{\min} \to E_{\text{pocket}}$). | `0.85` / `1.60` |
| `--am-swelling-strain` | `<double>` | Volumetric swelling strain $\varepsilon_{\text{am}}$ of $a\text{-Si}$ relative to $c\text{-Si}$ ($\sim 1.8\%$). | `0.018` |
| `--am-rad-visc-eta-flux` | `<double>` | Volkert/Umbach radiation-enhanced viscosity-flux product $\eta_{\text{rad}}\dot{\Phi}$ in $\text{Pa}\cdot\text{ions/cm}^2$ driving Orchard arbitrary-thickness viscous surface flow (`<= 0` disables). | `1.0e23` |
| `--or-alpha` | `<double>` | Oen–Robinson local electronic stopping impact-parameter exponent $\alpha_{\text{OR}}$. | `0.30` |
| `--elec-local-weight` | `<double>` | Local Oen–Robinson stopping fraction $w_{\text{loc}} \in [0, 1]$ (non-local weight $= 1 - w_{\text{loc}}$). | `0.50` |
| `--elec-z1-scale` | `<double>` | Explicit low-energy $S_e / S_{\text{LS}}$ multiplier (`<0` = auto calibrated Si $Z_1$ oscillation for $Z_2=14$, incl. `He: 1.12`, `B: 1.85`; exact `1.0` for all metals). | `-1.0` (auto) |
| `--enable-he-bubbles` / `--no-he-bubbles` | *(none)* | Enables/disables coupled `HeliumKineticsManager` bubble/nanocavity evolution (auto-enabled for `He (Z=2)` into `Si` and metallic targets; zero overhead on non-He ions). | Auto (`true` for `Z1=2`) |
| `--he-em-ev` / `--he-esol-ev` | `<double>` | Optional override (`std::optional`) of interstitial He migration barrier $E_m^{\text{He}}$ and cavity solution enthalpy $E_{\text{sol}}^{\text{He}}$ in eV (omitted = `MaterialDatabase`: Si `0.62/1.20`, W `0.06/6.16`, Fe `0.06/4.37`, Cu `0.08/3.65`, Ni `0.08/4.50`, Ti `0.10/3.10`). | Auto (`MaterialDatabase`) |
| `--he-d0-a2-s` | `<double>` | Optional override of interstitial He diffusivity prefactor $D_0^{\text{He}}$ in $\text{\AA}^2/\text{s}$ (omitted = `MaterialDatabase`). | Auto (`MaterialDatabase`) |
| `--he-cap-fracture-gpa` | `<double>` | Optional override of thin-ligament cap fracture stress $\sigma_{\text{frac}}$ (GPa) for shallow blister rupture ($0.1\text{–}5\text{ keV}$). | Auto (`MaterialDatabase`) |
| `--he-elastic-swelling` / `--no-he-elastic-swelling` | *(none)* | Enables/disables overpressurized bubble half-space elastic uplift writeback ($-V_{\text{bub,el}}$) to `SurfaceHeightField`. | Enabled (`true`) |
| `--he-self-trapping` / `--no-he-self-trapping` | *(none)* | Enables/disables metallic interstitial He self-trapping ($\text{He}_k$) & Trap Mutation ($\text{He}_m \to \text{He}_m V_1 + I_1$; automatically inactive in Si where $n_{\text{TM}}^{\text{bulk}} = 0$). | Enabled (`true`) |
| `--he-tm-bulk` | `<int>` | Optional override of bulk trap-mutation size threshold $n_{\text{TM}}^{\text{bulk}}$ (omitted = `MaterialDatabase`: W/Cu/Ni `6`, Fe/Ti `5`, Si `0`). | Auto (`MaterialDatabase`) |
| `--he-gb-seg-ev` | `<double>` | Optional override of general HAGB He segregation energy $E_{\text{seg}}^{\text{HAGB}}$ in eV (omitted = `MaterialDatabase`, scaled by local $S_{\text{GB}}/S_{\text{HAGB}}$). | Auto (`MaterialDatabase`) |
| `--he-gb-dihedral-ratio` | `<double>` | Optional override (`std::optional<double>`) of interfacial energy ratio $\gamma_{\text{GB}}/\gamma_s$ governing GB lenticular bubble dihedral half-angle $\cos\psi = \frac{1}{2}(\gamma_{\text{GB}}/\gamma_s)$ (omitted = clean metal DB `0.36–0.42`; accepts negative values for future heterogeneous interfaces). | Auto (`MaterialDatabase`) |
| `--he-aniso-lp` / `--no-he-aniso-lp` | *(none)* | Enables/disables anisotropic crystallographic loop punching along BCC $\frac{1}{2}\langle 111\rangle$/$\langle 100\rangle$, FCC $\frac{1}{2}\langle 110\rangle$, and HCP $\langle a\rangle/\langle c+a\rangle$ slip cylinders. | Enabled (`true`) |
| `--post-anneal-temp` / `--post-anneal-end-temp` | `<double>` | Post-implantation annealing start/isothermal temperature and end temperature for isochronal/ramp annealing (K). | `-1.0` / `-1.0` |
| `--post-anneal-time` / `--post-anneal-ramp` | `<double>` | Post-implantation annealing duration (s; `> 0` activates post-anneal stage) and linear TDS ramp rate $\mathrm{d}T/\mathrm{d}t$ (K/s). | `0.0` / `0.0` |
| `--post-anneal-isochronal` / `--no-post-anneal-isochronal` | *(none)* | Enables discrete equal-hold-time isochronal step annealing across `[T_start, T_end]` (`dt_step = time / steps`) for resistivity recovery curves. | `false` |
| `--post-anneal-steps` | `<int>` | Number of output intervals during post-implantation annealing (`cumulative_anneal_recovery.txt` + `cumulative_he_tds.txt`). | `40` |

#### Post-Processing Tally Flags:
| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `--tally-mode` | `<planar\|hemisphere\|cylindrical>` | Geometry mask for spatial dpa and cluster profiling. | `planar` |
| `--tally-bin` | `<double>` | Spatial bin width for post-simulation depth profiles in $\text{\AA}$. | `5.0` |

#### Polycrystalline Target & Grain Boundary Flags (Phases 0 – 4B):
| Flag | Argument | Description | Default |
| :--- | :--- | :--- | :--- |
| `--poly-seed` | `<filepath>` | Path to `.seed` file containing grain centers $\mathbf{s}_i$ and radii $r_i$ (weights $r_i^2$). Automatically activates polycrystalline target mode. | `""` |
| `--poly-euler` | `<filepath>` | Path to `.euler` file containing Bunge $Z_1\text{-}X\text{-}Z_2$ crystallographic Euler angles $(\phi_1, \Phi, \phi_2)$. | `""` |
| `--poly-scale` | `<double>` | Homothetic scaling multiplier $\lambda$ applied to `.seed` coordinates, radii, and box bounds (negative values rescale initial lateral width $L_{y,0}$ directly to $\lvert S_{\text{poly}}\rvert\text{ \AA}$). | `1.0` |
| `--poly-tile-x` | `<int>` | Tile the scaled `.seed`/`.euler` base unit cell into $K$ independent layers along depth $+X$ (`K * N_0 <= 65,534` grains) so shallow peak-damage and deep tail layers evolve independent grain weights and GB patch inventories. | `1` |
| `--poly-tile-shuffle` | *(none)* | Deterministically permute grain Euler orientations on tiled depth layers $k_x \ge 1$ when `--poly-tile-x > 1`. | `false` |
| `--grain-size` | `<double>` | Target mean grain diameter $d_g^{\text{target}}$ in $\text{\AA}$ (computes $\lambda = d_g^{\text{target}} / \bar{d}_g^{(0)}$ automatically). | `-1.0` (unset) |
| `--auto-box-cap` / `--no-auto-box-cap` | *(none)* | Enables/disables energy-dependent lateral BCA box capping $L_{\text{cap}}(E_{\text{ion}}) = 200.0\,\max(0.02, E_{\text{ion}}/50\,\text{keV})^{0.40}\text{ \AA}$ with automatic alignment to `.seed` dimensions within tolerance. | Enabled (`true`) |
| `--box-cap-tol` / `--box-snap-tol` | `<double>` | Fractional proximity tolerance $\varepsilon_{\text{snap}}$ for snapping $L_{\text{BCA}}$ cleanly to the scaled `.seed` cell when near $L_{\text{cap}}$. | `0.10` ($\pm 10\%$) |
| `--gb-thickness`| `<double>` | Physical interface transition width $\delta_{\text{GB}}$ in $\text{\AA}$. | `5.0` |
| `--gb-voxel` | `<double>` | Adaptive virtual sampling baseline step $\Delta_{\text{vox}}$ in $\text{\AA}$ for hint-pruned sparse patch initialization (zero 3D voxel array allocated). | `1.5` |
| `--gb-sat` | `<double>` | Interfacial excess defect saturation areal density $\rho_{\text{sat}}$ in $\text{atoms/\AA}^2$. | `0.10` |
| `--gb-rebake` | `<int>` | Fallback ceiling interval $K_{\text{rebake}}$ (in cascade events since the last rebake) for Phase 4B analytical hyperplane and $64^3$ hint-grid rebaking (`<= 0` disables Phase 4B). | `50` |
| `--gb-rebake-disp` | `<double>` | Primary Phase 4B event-driven displacement threshold $\Delta r_{\max} / a_0$ triggering an immediate rebake when any active grain shifts by $\ge \text{val} \cdot a_0$ (`<= 0.0` disables displacement trigger). | `0.25` |
| `--export-ovito` / `--no-export-ovito` | *(none)* | Enables/disables automatic export of evolved `.seed`/`.euler`, plane-projected GB patch table, and OVITO defect/cluster tables at simulation end. | Enabled (`true`) |
| `--evo-interval` / `--dump-evo-interval` | `<int>` | Snapshot interval (in cascade events) for writing intermediate evolution frames to `evo_frames/step_<ion>/` (`0` = final state only). | `0` |
| `--log-interval` | `<K\|auto>` | Row logging stride for `cumulative_dose_evolution.txt` and `cumulative_surface_rheology.txt` (`1` = every ion; `0`/`auto` selects `max(1, num_ions/2000)` when `num_ions > 10,000` for high-fluence $10^5\text{–}10^6$-ion runs with bit-identical physics and final summaries). | `1` |
| `--gb-s-hagb` | `<double>` | Random high-angle grain boundary plateau thermodynamic scaling parameter $S_{\text{HAGB}} = (\gamma / E_{\text{FP}}^{\text{gb}})_{\text{plateau}}$ in $\text{nm}^{-2}$. | `6.50` |
| `--gb-s-sigma3`| `<double>` | Thermodynamic scaling parameter $S_{\Sigma 3}$ for $\Sigma 3$ CSL boundaries in $\text{nm}^{-2}$. | `0.15` |
| `--gb-s-sigma11`| `<double>`| Thermodynamic scaling parameter $S_{\Sigma 11}$ for $\Sigma 11$ CSL boundaries in $\text{nm}^{-2}$. | `2.50` |
| `--gb-csl-prob`| `<double>` | Static phase-0 probability $P_{\text{CSL}}$ for $\Sigma 3 / \Sigma 11$ cusp assignment at matching misorientation angles via deterministic facet hashing. | `0.10` |
| `--gb-eta15` | `<double>` | LAGB Read-Shockley anchoring factor $\eta_{15} = S(15^\circ) / S_{\text{HAGB}}$ at $\Delta\theta = 15^\circ$. | `0.80` |
| `--gb-efp-ratio`| `<double>` | Dislocation core formation energy softening ratio $\rho_E = E_{\text{FP}}^{\text{bulk}} / E_{\text{FP}}(15^\circ)$. | `1.60` |
| `--gb-barrier` | `<double>` | Spatial offset distance barrier coefficient $\Delta_0$ in extra defect yield activation $\Delta N_{\text{GB}}^{\text{extra}}$. | `0.50` |

> [!NOTE]
> **Polycrystalline Simulation Pipeline Architecture (Phases 0 – 4B):**
> Polycrystalline mode operates across five distinct phases using a **Voxel-Free Analytical Laguerre-Voronoi** architecture (`0 MB` voxel array RAM) with strict de-biasing and exact mass conservation:
> - **Phase 0 (Microstructure Ingestion, Analytical Hyperplanes & Box Alignment)**: Ingests `.seed` and `.euler` files, optionally applies homothetic rescaling (`--grain-size` or `--poly-scale`), precomputes sorted `LaguerreNeighborPlane` half-space boundaries plus a fixed $1\text{ MB}$ ($64^3$) triangle-inequality `SeedHintCell` acceleration grid, and populates Sparse Active Patches (`uint32_t patch_id`, up to `MAX_ACTIVE_PATCHES = 0x7FFFFFFEu`) via hint-pruned virtual sampling with midpoint fallback. Lateral BCA box dimensions are aligned to the `.seed` cell or capped at $L_{\text{cap}}(E_{\text{ion}})$ via the $\pm 10\%$ snap rule and coupled to `--fluence` / `--flux` schedules. Low-$\Sigma$ CSL facets ($\Sigma 3, \Sigma 11$) are probabilistically tagged via deterministic `facet_key` hashing.
> - **Phase 1B (De-biased Ballistic Transport, Depth Tiling & Exclusion Gates)**: Ions traverse grains in local frames $\mathbf{x}_{\text{loc}} = \mathbf{R}_g^T(\mathbf{x} - \mathbf{s}_g)$ with periodic unit-cell depth tiling along $+X$ for deep cascades. The Double Boundary Exclusion Gate (analytical Domain Ownership via `get_voxel_at()` + $0.65 d_{\text{NN}}$ hard-core cutoff) prevents lattice extrapolation artifacts. Disordered boundary threshold reduction $E_d^{\text{GB}}(\hat{\mathbf{u}}_{\text{loc}}, \Delta\theta)$ modulates kinetic dissipation and secondary recoil branching; persistent defect logging is bypassed in Phase 1B to eliminate double counting.
> - **Phase 2B (Molten Spike Quench & Thermodynamic Polarized Partition)**: Serves as the sole arbiter of defect yields. Queries analytical `get_voxel_at()` on-the-fly across the 27-neighbor `ThermalSpikeGrid` diffusion stencil and evaluates the analytical Laguerre distance $d_{\text{offset}}$ from molten core centers $\mathbf{c}_{\text{core}}$ to the nearest boundary facet. Computes effective interaction cross-section $L_{\text{eff}}^2(E_{\text{sub}}, d_{\text{offset}})$ and boundary thermodynamic scaling $S_{\text{GB}} = (\gamma / E_{\text{FP}}^{\text{gb}})$ across four $C^1$-continuous regimes. Generates interface-induced extra defect quota $\Delta N_{\text{GB}}^{\text{extra}}$ and applies dual-step polarized partition: all vacancies are retained in bulk ($N_V^{\text{bulk}} = N_{\text{total}}^{\text{FP}}$), while interstitials partition into boundaries ($N_I^{\text{to\_GB}} = N_{\text{GB}}^{\text{extra}} + N_I^{\text{from\_bulk}}$) and bulk ($N_I^{\text{bulk}} = N_{\text{bulk\_base}} - N_I^{\text{from\_bulk}} \ge 0$), preserving strict identity $N_V^{\text{bulk}} \equiv N_I^{\text{bulk}} + N_I^{\text{to\_GB}}$.
> - **Phase 3 (Inter-Cascade Sink Sweeping & Analytical Ray–Plane Interception)**: Boundaries absorb point defects via Brailsford-Bullough sink kinetics ($C_{\text{GB}} = 24.0$). 1D glissile loops are intercepted by machine-precision analytical Ray–Plane intersections (`trace_ray_for_gb`, $\ell_{\text{1D}} \le \frac{2}{3} d_g^{(i)}$), followed by in-facet 2D defect homogenization and Bai et al. thermally activated loop emission ($\Gamma_{\text{emit}} = \nu_0 \exp(-E_{\text{emit}}/k_BT)$).
> - **Phase 4B (Hybrid Displacement-Triggered Laguerre Weight Migration & Grain Dissolution Gate)**: Net defect absorption drives grain boundary migration under exact volume conservation ($\sum_{i \in \text{active}} \Delta V_i \equiv 0.0$) with incremental transfer tracking (`applied_atoms_transferred_i_to_j`) preventing double counting across per-ion checks, rebakes, and grain dissolution transfers. Evaluated at the end of every ion step, Phase 4B triggers an immediate analytical hyperplane + hint-grid rebake whenever $\Delta r_{\max} = \max_{i \in \text{active}} |\sqrt{\max(0, r_i^2 + \Delta(r_i^2))} - r_i| \ge 0.25\,a_0$ (`--gb-rebake-disp`), any shrinking grain crosses $(r_i^2)_{\text{new}} \le (2 a_0)^2$ (Grain Dissolution Gate, transferring residual defects and transfer baselines to active neighbors with zero atom leakage), or `ions_since_rebake` reaches the fallback ceiling (`--gb-rebake 50`), resetting `ions_since_rebake = 0` after each rebake; a final tail-step settlement runs before post-tally/export whenever `ions_since_rebake > 0` (`--gb-rebake > 0`).

---

### Legacy Positional Argument Mode (with Optional Trailing Flags)

For single-cascade baseline runs, 28 positional arguments are supported (with optional trailing keyword flags such as `--r-glide <val>` appended at the end):
```bash
./build/Release/bca_simulator.exe <energy_keV> <mode> <angle_deg> <num_ions> <record_traj> \
  <Z> <M> <rho> <a0> <planar_toggle> <h> <k> <l> <azimuth_deg> <planar_len> \
  <px> <py> <pz> <ed_min> <b_arc> <c_arc> <elec_stop> <overlap_scalar> \
  <kv> <ki> <b_scaler> <enable_inter> <enable_intra> [--r-glide <dR_glide_A>] [flags]
```

| Arg # | Name | Type | Default | Description |
| :---: | :--- | :---: | :---: | :--- |
| **1** | `energy` | `double` | `10.0` | Incident ion kinetic energy in **keV**. |
| **2** | `mode` | `int` | `1` | `0` = Amorphous, `1` = Crystalline. |
| **3** | `angle` | `double` | `0.0` | Incident polar angle in degrees ($0^\circ$ = normal). |
| **4** | `num_ions` | `int` | `100` | Number of incident ions to simulate. |
| **5** | `record_traj` | `int` | `0` | `1` = Record trajectory steps to `trajectories.txt`, `0` = Off. |
| **6** | `target_Z` | `int` | `26` | Atomic number ($Z$) of target species. |
| **7** | `target_M` | `double` | `55.845` | Atomic mass ($M$) in amu. |
| **8** | `target_rho` | `double` | `7.874` | Mass density in $\text{g/cm}^3$. |
| **9** | `target_a0` | `double` | `2.866` | Lattice parameter ($a_0$) in $\text{\AA}$. |
| **10** | `planar_emission`| `int` | `0` | `1` = Planar emission window, `0` = Point emission source. |
| **11–13**| `h, k, l` | `int` | `1 0 0` | Miller indices of crystal surface normal. |
| **14** | `azimuth_deg` | `double` | `0.0` | Azimuthal angle of incident beam. |
| **15** | `planar_len` | `double` | `100.0` | Length of planar emission window in $\text{\AA}$. |
| **16–18**| `px, py, pz` | `double` | `0 0 0` | Point emission origin coordinates ($x_0, y_0, z_0$) in $\text{\AA}$. |
| **19** | `custom_ed_min` | `double` | `-1.0` | Minimum displacement threshold ($E_{d,min}$ in eV; `-1` uses DB). |
| **20** | `b_arcdpa` | `double` | `-0.568`| Arc-dpa power-law exponent. |
| **21** | `c_arcdpa` | `double` | `0.286` | Arc-dpa asymptotic constant. |
| **22** | `elec_stopping` | `int` | `1` | `1` = Enable Lindhard electronic stopping, `0` = Nuclear only. |
| **23** | `overlap_scalar` | `double` | `0.25` | Extra defects per shared unit cell in overlapping shells. |
| **24** | `kv` | `double` | `0.58` | Molten core volume expansion coefficient. |
| **25** | `ki` | `double` | `0.0` | **Auxiliary** legacy interstitial shell offset scaler (`0.0050` BCC Fe / `0.0023` BCC W preset). Used only as a fallback when the primary parameter `--r-glide <A>` ($\Delta R_{\text{glide}}$) is not supplied; append `--r-glide <val>` after positional arguments in single-cascade runs to set $\Delta R_{\text{glide}}$ directly. |
| **26** | `b_scaler` | `double` | `0.11` | Acoustic shockwave thickness scaling coefficient. |
| **27** | `enable_inter` | `int` | `1` | `1` = Enable inter-subdomain acoustic shell overlap. |
| **28** | `enable_intra` | `int` | `1` | `1` = Enable intra-subdomain shockwave interference. |

---

### Example CLI Commands

#### Example 1: Single-Cascade 150 keV Fe into Crystalline Fe (001) Normal Incidence
```powershell
.\build\Release\bca_simulator.exe 150 1 0.0 50 0 \
  26 55.845 7.874 2.866 \
  0 1 0 0 0.0 100.0 \
  0.0 0.0 0.0 17.0 -0.568 0.286 1 \
  0.25 0.58 0.0050 0.11 1 1 \
  --r-glide 6.05
```
*Note:* Even in single-cascade runs using the 28 positional arguments, passing `--r-glide 6.05` sets the primary parameter $\Delta R_{\text{glide}} = 6.05\text{ \AA}$ directly (matching the GUI launcher), while positional Arg #25 (`ki = 0.0050`) serves as the auxiliary fallback when `--r-glide` is omitted.

#### Example 2: Cumulative High-Dose Damage in Tungsten (BCC V-Loop Collapse & Reaction Network)
```powershell
.\build\Release\bca_simulator.exe 30 1 0.0 100 0 \
  74 183.84 19.25 3.165 \
  --cumulative --control-box 120,120 --evol-mode 1 --delta-t 1e-4 \
  --vloop-111-ratio 0.85 --vloop-min-size 28 --vloop-beta0 0.30
```

#### Example 3: Cumulative Damage in Copper (FCC SFT, Frank Loop & Channel Clearing)
```powershell
.\build\Release\bca_simulator.exe 30 1 0.0 100 0 \
  29 63.546 8.96 3.615 \
  --cumulative --control-box 120,120 --evol-mode 1 --delta-t 1e-4 \
  --sfe 45.0 --fcc-vloop-min-size 10 --fcc-vloop-beta0 0.55
```

#### Example 4: High-Temperature Annealing in Austenitic 316L Stainless Steel
```powershell
.\build\Release\bca_simulator.exe 50 1 0.0 100 0 \
  28 58.693 8.908 3.524 \
  --cumulative --control-box 150,150 --evol-mode 2 --temp 700 --delta-t 1e-3 \
  --sfe 20.0
```

#### Example 5: Polycrystalline Iron (104 Grains, Boundary Gating, GB Sink Sweep & Dynamic Coarsening)
```powershell
.\build\Release\bca_simulator.exe 10 1 0.0 40 0 \
  26 55.845 7.874 2.866 \
  --cumulative --control-box 200,200 --evol-mode 1 --delta-t 1e-6 \
  --poly-seed SUPPORT/multiphase_FeCu.seed \
  --poly-euler SUPPORT/multiphase_FeCu.euler \
  --gb-thickness 5.0 --gb-voxel 1.5 --gb-rebake 50 --gb-rebake-disp 0.25
```

#### Example 6: High-Energy ($500\text{ keV}$) Mesoscopic Polycrystal ($500\text{ nm}$ Grain Size, Fluence-Coupled & Energy-Capped Box)
```powershell
.\build\Release\bca_simulator.exe 500 1 0.0 100 0 \
  26 55.845 7.874 2.866 \
  --cumulative --flux 1e18 --fluence 1e14 --evol-mode 1 \
  --poly-seed SUPPORT/multiphase_FeCu.seed \
  --poly-euler SUPPORT/multiphase_FeCu.euler \
  --grain-size 5000.0 --auto-box-cap --box-cap-tol 0.10 --gb-rebake 50
```
*Note:* `--grain-size 5000.0` homothetically rescales the aggregate to $\bar{d}_g = 500\text{ nm}$ ($5000\text{ \AA}$) with `0 MB` voxel array RAM (`1 MB` $64^3$ hint grid). `--auto-box-cap` caps the lateral BCA window at $L_{\text{cap}}(500\text{ keV}) \approx 502.4\text{ \AA}$ (or snaps directly to the scaled `.seed` cell whenever within $\pm 10\%$), `--fluence 1e14` computes $N_{\text{ions}} = \max(1, \operatorname{round}(\Phi A_{\text{BCA}}))$ directly from the finalized lateral area, and `--flux 1e18` computes $\Delta t_{\text{event}} = 1 / (\phi A_{\text{BCA}})$. Periodic depth tiling wraps grain lookups along $+X$ for deep high-energy trajectories.

#### Example 7: High-Fluence Low-Energy Sputtering & Surface Morphology Evolution (`--dynamic-surface`)
```powershell
.\build\Release\bca_simulator.exe --energy-kev 3.0 --target-z 26 --mode 1 --ions 200 \
  --temp 300 --cumulative --flux 1e14 --control-box 80,80 --evol-mode 2 \
  --dynamic-surface --surface-grid 4.0 --surface-sigma 3.5 --export-ovito
```
*Note:* Activates the 2D periodic surface height field $h(v, w, t)$, exporting `cumulative_surface_heightfield.txt` and `cumulative_surface_heightfield.vtk` (for direct overlay with `cumulative_ovito_defects.txt` in OVITO) and tracking per-ion $\langle h\rangle$, $R_q$, and $R_z$ in columns 17–19 of `cumulative_dose_evolution.txt`. Raising `--temp` into the thermal-diffusion regime ($\gtrsim 0.5\,T_m$) activates spectral Mullins smoothing ($B_s \nabla_\perp^4 h$) while conserving $\langle h\rangle$.

#### Example 8: Silicon Channeling (`10 keV B -> Si`) & Cumulative Amorphization + Swelling Erosion (`2 keV Ar -> Si`)
```powershell
# Single-event 10 keV B -> Si <100> channeling vs. 7°/22.5° random incidence
.\build\Release\bca_simulator.exe --energy-kev 10.0 --target-z 14 --ion-z 5 --mode 1 --ions 200 --hkl 1,0,0 --angle 0.0
.\build\Release\bca_simulator.exe --energy-kev 10.0 --target-z 14 --ion-z 5 --mode 1 --ions 200 --hkl 1,0,0 --angle 7.0 --azimuth 22.5

# Cumulative 2 keV Ar -> Si with 3D AmorphizationField + 2D Dynamic Surface + DV > DI Strang splitting
.\build\Release\bca_simulator.exe --energy-kev 2.0 --target-z 14 --ion-z 18 --mode 1 --ions 100 \
  --temp 300 --cumulative --flux 1e14 --control-box 65.17,65.17 --evol-mode 2 \
  --dynamic-surface --surface-grid 4.0 --no-ovito --seed 42
```
*Note:* `--target-z 14` automatically activates `LatticeType::DIAMOND`, `BondingType::COVALENT_SEMICONDUCTOR`, exact 121-point $T_d$ displacement anisotropy, $d_{\text{NN}}$-rescaled interaction radii, explicit Si melting latent heat ($0.520\text{ eV/atom}$), dynamic $D_V > D_I$ symmetric Strang splitting, and the $1\,a_0$ 3D `AmorphizationField`, exporting `cumulative_amorphous_depth.txt` while auditing both integer host conservation and extended surface volume balance $\iint h\,dA \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\Omega - V_{\text{am,swell}}$. Passing `--seed` deterministically re-seeds per-ion RNG streams (`seed_thread_rng`) across OpenMP threads so repeated runs are bit-reproducible independent of thread scheduling.

#### Example 9: Low-Energy Viscoelastic Surface Rheology & Temporal Envelope (`1 keV Ar -> Si`, Corotational Jeffreys)
```powershell
# Oblique 1 keV Ar -> Si at 300 K with Corotational Jeffreys (De = 5) and exponential thermal-spike envelope
.\build\Release\bca_simulator.exe --energy-kev 1.0 --target-z 14 --ion-z 18 --mode 1 --angle 55 --azimuth 22.5 \
  --ions 400 --temp 300 --cumulative --flux 1e15 --control-box 80,80 --evol-mode 2 \
  --dynamic-surface --surface-grid 4.0 --surface-rheology corotational_jeffreys \
  --visc-de-target 5.0 --visc-beta 0.10 --spike-envelope exp --spike-substeps 16 --seed 2026 --no-export-ovito
```
*Note:* Couples timeless BCA cascades to the two-window temporal envelope ($t_{\text{bal}} \sim 5\times 10^{-14}\text{ s}$, $t_{\text{spike}} \sim 4\times 10^{-13}\text{ s}$) and Corotational Jeffreys surface solver without modifying the 19-column `cumulative_dose_evolution.txt` schema, writing 22-column viscoelastic telemetry (`De_spike`, `tau_rms_GPa`, `N1_rms_GPa`, `N2_rms_GPa`, `elastic_rebound_A`, etc.) to `cumulative_surface_rheology.txt`. Switch `--surface-rheology` to `newtonian` or `convected_jeffreys` for direct constitutive comparisons. For large multi-seed $\Phi = 10^{17}\text{ cm}^{-2}$ ensembles (with automatic `--log-interval auto` streaming telemetry aggregation), use the standalone runner:
```powershell
python viscoelastic/run_high_fluence_configurable.py --box-a 400 --surface-grid 6.25 --fluence 1e17 --seeds 2026 --workers 8
```

---

## 5. Morphology & Overlap Physics Controls

### 5.1 Replacement Collision Sequence Splitting Threshold ($\mu = N_{\text{blast}} E_{d,avg}$)
Cascades split into independent subcascades once kinetic damage energy exceeds the material-specific blast wave threshold $\mu = N_{\text{blast}} \cdot E_{d,avg}$, derived from the reach of thermally defocused Replacement Collision Sequences ($L_{\text{RCS}} = 3.5 d_{\text{NN}}$):
- **BCC Metals ($N_{\text{blast}} = 233$):**
  - **Iron ($\mu = 233 \times 40\text{ eV} = 9.32\text{ keV}$)**
  - **Tungsten ($\mu = 233 \times 90\text{ eV} = 20.97\text{ keV}$)**
  - **Molybdenum ($\mu = 233 \times 65\text{ eV} = 15.15\text{ keV}$)**
  - **Vanadium ($\mu = 233 \times 57\text{ eV} = 13.28\text{ keV}$)**
  - **Tantalum ($\mu = 233 \times 90\text{ eV} = 20.97\text{ keV}$)**
- **FCC & HCP Metals ($N_{\text{blast}} = 254$):**
  - **Copper ($\mu = 254 \times 30\text{ eV} = 7.62\text{ keV}$)**
  - **Nickel ($\mu = 254 \times 33\text{ eV} = 8.38\text{ keV}$)**
  - **Aluminum ($\mu = 254 \times 27\text{ eV} = 6.86\text{ keV}$)**
  - **Titanium ($\mu = 254 \times 30\text{ eV} = 7.62\text{ keV}$)**

---

### 5.2 Universal Morphology Scaling & Anisotropic Shell Equation
- **Molten Core Radius:**
  $$ \sigma_v = k_v \left( \frac{E_{sub}}{\rho_{atomic} E_{coh}} \right)^{1/3} $$
- **Directional Interstitial Shell Radius & Dual-Parameter Parameterization:**
  $$ R_s(\hat{u}) = \sigma_v + \Delta R_{\text{glide}} \cdot \frac{E_{d,\text{avg}}}{E_d(\hat{u})} $$
  - **$\Delta R_{\text{glide}}$ ($\text{\AA}$):** Outward spatial crowdion transport from atomistic Wigner-Seitz Frenkel pair separation. Calibrated presets: Fe ($6.05\text{ \AA}$), W ($15.05\text{ \AA}$), Mo ($7.94\text{ \AA}$), Ta ($8.58\text{ \AA}$), V ($3.90\text{ \AA}$), Cu ($5.46\text{ \AA}$), Ni ($5.44\text{ \AA}$).
  - **$k_i$ (Shell Offset Scaler):** Related via $\Delta R_{\text{glide}} = k_i \cdot a_0 \frac{E_{d,\min}}{E_{m,\text{1D}}}$.
- **Acoustic Shockwave Thickness:**
  $$ \sigma_i = (b \cdot 10^{-6}) \cdot C_s \cdot T_m $$
  Yields $\sigma_i \approx 1.0\text{ \AA}$ for Fe, and $\approx 2.1\text{ \AA}$ for W. The active interaction envelope spans $[R_s - 3\sigma_i, R_s + 3\sigma_i]$.

---

### 5.3 BCC Two-Stage Vacancy Loop Collapse & Dislocation Reactions

In BCC metals (Fe, W, Ta, Mo, V, Cr), depleted core vacancy zones collapse into planar prismatic dislocation loops:

1. **Stage 1 (In-Cascade Direct Collapse):**
   When subcascade energy satisfies $E_{\text{sub}} \ge \mu$ and core vacancy size $S_V \ge S_{\min}^{\text{BCC}}$ ($28$ atoms), the collapse probability follows the saturation law:
   $$ P_{\text{collapse}}^{\text{BCC}}(S_V) = \beta_0 \left[ 1 - \exp\left( - \frac{S_V - S_{\min}^{\text{BCC}}}{S_{\text{scale}}} \right) \right] $$
   with $\beta_0 = 0.30$ and $S_{\text{scale}} = 20.0$.
   - **Branching Ratio:** Glissile $\frac{1}{2}\langle 111 \rangle$ fraction is $35\%$ for Fe ($Z=26$) due to low magnetic core energies softening $\langle 100 \rangle$ loops, and $85\%$ for non-magnetic BCC metals (W, Mo, Ta, V).
2. **Stage 2 (Thermally Activated Void Shear Collapse):**
   Uncollapsed 3D voids can shear-collapse at elevated temperatures via Arrhenius kinetics driven by the surface energy reduction $E_{\text{void}}(S_V) - E_{\text{loop}}(S_V)$, overcoming a facet nucleation barrier $\Delta E = \max(0, \Delta F + E_{\text{shear}} S_V^{2/3})$ ($E_{\text{shear}} \approx 0.08\text{ eV}$, with Debye attempt frequency $\nu_0 = k_B \Theta_D / h$). In `--evol-mode 2`, all surviving voids and vacancy loops ($S_V \ge 2$) additionally participate in Stage V Gibbs–Thomson / Silcox–Whelan thermal vacancy dissolution while all SIA loops (both glissile and sessile) absorb diffusing vacancies with $Z_V = 1.00$.
3. **Stage 3 (BCC Dislocation Reaction Network):**
   - **Case A1 (Collinear Merge):** Overlapping loops with identical Burgers vectors merge ($S_1 + S_2$).
   - **Case A2 ($70.5^\circ$ Exothermic Reaction):** Colliding $\frac{1}{2}[111] + \frac{1}{2}[1\bar{1}\bar{1}] \to a_0[100]$ forms a sessile $\langle 100 \rangle$ loop ($\Delta(b^2) = -0.5 a_0^2 < 0$, exothermic).
   - **Case A3 (Asymmetric Absorption):** When size ratio $\eta_S = \max(S_1, S_2)/\min(S_1, S_2) > 2.5$, the larger loop rotates the smaller loop into its own orientation.
   - **Case A4 (Orthogonal Dipole Pinning):** Orthogonal loops pin into a sessile junction (`is_glissile = false`).
   - **Cases B1–B3 (Prismatic Dipole Annihilation):** Opposite-type $I+V$ loops annihilate mutually via coaxial cylinder overlap, non-collinear pipe diffusion ($\eta_S \ge 2.0$), or partial chord intersection.

---

### 5.4 FCC Four-State Collapse, SFT Energetics & Dislocation Reaction Network

In FCC metals (Cu, Ni, Al, Au, Ag, Pt, Pd, and austenitic steels), defect morphology is governed by the **$\{111\}$ intrinsic stacking fault energy ($\gamma_{\text{SFE}}$)**:

```mermaid
flowchart TD
    VCore["Vacancy Subcascade Core<br/>(E_sub >= mu, S_V >= 10)"] --> S1Collapse{"In-Cascade Collapse<br/>P_collapse(S_V)"}
    S1Collapse -- "No (1 - P)" --> Void["State 0: 3D Spherical Void<br/>(capillary emission / Ostwald ripening)"]
    S1Collapse -- "Yes (P_collapse)" --> Boltzmann["Excess Energy Boltzmann Sampling<br/>w_alpha = exp(-Delta E_alpha / (S_V * kB * Teff))<br/>Teff = 2500 K"]
    Boltzmann --> SFT["State 1: Stacking Fault Tetrahedron (SFT)<br/>b_sr = 1/6&lt;110&gt;, sessile faulted"]
    Boltzmann --> Frank["State 2: Frank Loop<br/>b_F = 1/3&lt;111&gt;, sessile faulted"]
    Boltzmann --> Perf["State 3: Perfect Prismatic Loop<br/>b_P = 1/2&lt;110&gt;, glissile"]

    SIACore["Primary SIA Cluster (S_I >= 4)"] --> SIABranch{"Dynamic SFE Partitioning<br/>P_gliss = clamp((gamma - 20)/150, 0.10, 0.85)"}
    SIABranch -- "P_gliss" --> SIAPerf["Glissile 1/2&lt;110&gt; Perfect Loop<br/>(Dominates in Al, Ni)"]
    SIABranch -- "1 - P_gliss" --> SIAFrank["Sessile 1/3&lt;111&gt; Frank Loop<br/>(Dominates in Cu, 316L, Au)"]
```

#### Four-State Energetics (ZSW 1987 Screened Formulation):
1. **State 0 — 3D Spherical Void (`!is_loop && !is_sft`):**
   $$ E_{\text{void}}(S) = 4\pi \left(\frac{3 S \Omega}{4\pi}\right)^{2/3} \gamma_s, \quad \Omega = \frac{a_0^3}{4} $$
2. **State 1 — 3D Stacking Fault Tetrahedron (`is_sft = true`, Vacancy Only, $S_V \ge 6$):**
   Bounded by six $\vec{b}_{\text{sr}} = \frac{1}{6}\langle 110 \rangle$ stair-rod dislocations ($b_{\text{sr}} = \frac{\sqrt{2}}{6}a_0$) of length $L = a_0 \sqrt{S_V / 2}$ and four $\{111\}$ stacking fault triangles ($A_{\text{SFT}} = \sqrt{3} L^2$):
   $$ E_{\text{SFT}}(S_V) = \frac{6 \mu_{\text{shear}} b_{\text{sr}}^2 L}{4\pi (1 - \nu)} \left[ \ln\left( \max\left(1.0, \, \frac{L}{b_{\text{sr}}}\right) \right) + 0.40 \right] + \sqrt{3} L^2 \gamma_{\text{SFE}} $$
   - **Mutual Elastic Screening:** Log cut-off uses $L/b_{\text{sr}}$ (rather than $4L/b_{\text{sr}}$), correctly capturing the multi-edge screening of the tetrahedron corners and preventing core penalties on small SFTs ($S_V = 6 \dots 15$).
   - **Interaction Radius:** Exact circumradius $r_{\text{SFT}}(S_V) = \frac{\sqrt{6}}{8} a_0 \sqrt{S_V}$.
3. **State 2 — 2D Sessile Faulted Frank Loop (`is_loop = true`, `is_faulted = true`, $\vec{b}_F = \frac{1}{3}\langle 111 \rangle$):**
   $$ E_{\text{Frank}}(S) = \frac{\mu_{\text{shear}} b_F^2}{2(1 - \nu)} R_F \left[ \ln\left( \max\left(1.5, \, \frac{4 R_F}{b_F}\right) \right) - 1 + E_{\text{core}} \right] + \pi R_F^2 \gamma_{\text{SFE}} $$
4. **State 3 — 2D Glissile Perfect Prismatic Loop (`is_loop = true`, `is_faulted = false`, $\vec{b}_P = \frac{1}{2}\langle 110 \rangle$):**
   $$ E_{\text{perfect}}(S) = \frac{\mu_{\text{shear}} b_P^2}{2(1 - \nu)} R_P \left[ \ln\left( \max\left(1.5, \, \frac{4 R_P}{b_P}\right) \right) - 1 + E_{\text{core}} \right] $$

#### Stage 1 In-Cascade Selection:
- **Per-Defect Excess Energy Boltzmann Weighting:**
  $$ w_\alpha = \exp\left( - \frac{\Delta E_\alpha(S_V)}{S_V \cdot k_B T_{\text{eff}}} \right), \quad T_{\text{eff}} = 2500\text{ K}, \quad \Delta E_\alpha = E_\alpha - \min_\beta E_\beta $$
  Normalizing $P_\alpha = w_\alpha / \sum w_\beta$ allows smooth multi-state coexistence matching atomistic and TEM observations across transition size regimes.
- **$\gamma_{\text{SFE}}$-Coupled Interstitial Partitioning:**
  $$ P_{\text{glissile}}(\text{SIA}) = \text{clamp}\left( \frac{\gamma_{\text{SFE}} - 20.0}{150.0}, \; 0.10, \; 0.85 \right), \quad P_{\text{Frank}}(\text{SIA}) = 1.0 - P_{\text{glissile}} $$
  Low-$\gamma_{\text{SFE}}$ metals (Cu, Au, 316L) generate $\sim 70\% \dots 90\%$ sessile Frank loops; high-$\gamma_{\text{SFE}}$ metals (Al, Ni) produce predominantly glissile perfect loops.

#### Stage 2 & 3 Kinetics and FCC/HCP Reaction Networks:
- **Void Thermal Stability & Stage V Dissolution:** Stress-free FCC 3D voids do not undergo spontaneous thermal shear collapse; in `--evol-mode 2`, all vacancy clusters ($2 \le S_V \le 6$ sub-critical clusters, $S_V > 6$ Gibbs–Thomson voids, vacancy loops via Silcox–Whelan line tension + SFE driving force, and SFTs via ZSW derivative) undergo adaptive multi-vacancy thermal emission competing with $R_j$-weighted Ostwald ripening.
- **Frank Loop Thermodynamic Unfaulting:** When $E_{\text{perfect}}(S) < E_{\text{Frank}}(S)$, loops overcome the Shockley nucleation barrier ($\Delta E = \max(0, \Delta F + 1.8\text{ eV})$) and rotate Burgers vector to one of the 3 coplanar $\frac{1}{2}\langle 110 \rangle$ directions.
- **HCP `<a>` / `<c>` Loop Assignment ($\alpha$-Ti, $\alpha$-Zr):** Using exact $\Omega_{\text{HCP}} = \frac{\sqrt{3}}{4}a_0^2 c_0$ and basal $I_1$ SFE ($150\text{ mJ/m}^2$ for Ti, $135\text{ mJ/m}^2$ for Zr), SIA loops ($S \ge 4$) form glissile `<a>`-type $\frac{1}{3}\langle 11\bar{2}0 \rangle$ prismatic loops, while collapsing vacancy cores ($S_V \ge 18$) branch between glissile `<a>` loops and sessile faulted `<c>`-component $\frac{1}{6}\langle 20\bar{2}3 \rangle$ basal loops (`--hcp-vloop-*`). Dedicated HCP reactions resolve collinear `<a>+<a>` merges, $60^\circ$ `<a>+<a>` exothermic zipping into the third canonical `<a>` loop, `<a>+<c>` pinning/absorption, and opposite-type `I+V` annihilation.
- **Case A1 ($0^\circ$ Collinear Merge):** Merges identical $\frac{1}{2}\langle 110 \rangle$ loops into $S_1 + S_2$.
- **Case A2 ($60^\circ$ Intersecting $\frac{1}{2}\langle 110 \rangle$):** Evaluates Frank's criterion via vector subtraction ($\Delta(b^2) = -0.5 a_0^2 < 0$, exothermic):
  - When $\eta_S > 2.5$ or $T \ge 0.28\,T_m$: line tension zips them into a single glissile loop with $\vec{b}_3 = \text{snap\_to\_canonical\_110}(\vec{b}_1 - \vec{b}_2)$.
  - When $\eta_S \le 2.5$ and $T < 0.28\,T_m$: forms a sessile **Lomer-Cottrell Lock**, pinning both loops.
- **Case A3 ($90^\circ$ Orthogonal $\frac{1}{2}\langle 110 \rangle$):** Forms a sessile **Hirth Lock** or absorbs into the dominant loop ($\eta_S > 3.0$).
- **Case A4 (Shockley Sweeping Unfaulting):** Glissile $\frac{1}{2}\langle 110 \rangle$ loop collides with a faulted Frank loop or same-type SFT, unfaulting and coalescing them into a single glissile $\frac{1}{2}\langle 110 \rangle$ loop ($S_1 + S_2$).
- **Case B4 (Dislocation Channel Clearing):** Glissile $\frac{1}{2}\langle 110 \rangle$ SIA loop collides with a vacancy SFT, annihilating $S_{\text{annih}} = \min(S_I, S_V)$ Frenkel pairs with exact integer mass conservation ($N_V \equiv N_I$). SFT remnants with $S_{\text{rem}} < 6$ degrade into 3D sub-critical vacancy clusters.

---

### 5.5 Overlap Modes & Decoupled Bisecting-Plane Loop Nucleation
- **`main` (`inter=0, intra=0`):** Isolated Arc-dpa subcascades with spherical spontaneous recombination.
- **`main + inter` (`inter=1, intra=0`):** Dynamic acoustic shell overlap between subcascades with $E \ge \mu$. Extra interstitials deposited in cold matrix between subcascades escape recombination.
- **`main + intra` (`inter=0, intra=1`):** Intra-subdomain multi-lobe shockwave collision ($2\sigma_v \le D_{AB} < 2(\sigma_v + \max(\Delta R_{\text{glide}}, a_0))$) with decoupled bisecting-plane giant SIA loop nucleation ($s_{\text{giant}} \ge 6$ governed by `--intra-loop-eta`) and partition-normalized supercritical defect generation ($\phi_{\text{intra}} \in [0, 1)$, soft-gated above $E_{\text{sub}} > \mu$ via `--intra-scalar` and `--intra-gate-power`).
- **`main + inter + intra` (`inter=1, intra=1` — Default):** Full multi-scale morphology model with both inter-subdomain shell overlap and intra-subdomain bisecting-plane loop nucleation active across single-event and cumulative modes.

---

### 5.6 Polycrystalline Targets & Grain Boundary Co-evolution (Phases 0 – 4B)

The polycrystalline engine simulates radiation damage across complex 3D grain structures, tracking dynamic boundary migration, solute/defect segregation, and grain coarsening under cumulative irradiation.

#### 1. Input Geometry & Crystallographic Orientation Files

Polycrystalline simulations require two coupled text files:

- **`.seed` File (Grain Centers & Sizes):**
  Defines the reference bounding box (using `# box_start:` / `# box_end:` headers) and the 3D positions $\mathbf{s}_i$ and radii $r_i$ (weights $w_i = r_i^2$) of all $N_g$ grains indexed sequentially $0 \dots N_g - 1$:
  ```text
  # box_start: 0.0 0.0 0.0
  # box_end:   300.0 300.0 300.0
  15.2   42.1   88.5   14.2
  85.0  120.4  210.1   22.8
  ...
  ```
  When `--grain-size` or `--poly-scale` is specified, box bounds and seed coordinates/radii are scaled homothetically while keeping $\delta_{\text{GB}} = 5.0\text{ \AA}$ fixed. Lateral BCA window extents are then aligned or capped via `resolve_poly_box_and_dose_schedule()`.
- **`.euler` File (Bunge $Z_1\text{-}X\text{-}Z_2$ Angles):**
  Contains the crystallographic orientation of each grain (`grain_id phi1 Phi phi2` in degrees). Both 0-based (`0..N_g-1`), 1-based (`1..N_g`), and unsorted or non-sequential integer IDs are accepted—entries are automatically sorted by ascending ID and re-indexed sequentially to `0..N_g-1`:
  ```text
  1   32.5  45.0  12.8
  2   115.2 60.0  88.1
  ...
  ```

#### 2. The Five Co-evolution Pipeline Phases

```mermaid
flowchart LR
    P0["Phase 0: Analytical Hyperplanes, Hint Grid & Box Alignment"] --> P1["Phase 1B: Local Frame, Depth Tiling & Exclusion Gates"]
    P1 --> P2["Phase 2B: Graph Spike Diffusion & Polarized Partition"]
    P2 --> P3["Phase 3: Sink Sweep, Ray-Plane Glide & Bai Emission"]
    P3 --> P4["Phase 4B: Volume Migration & Analytical Rebuild"]
    P4 -. "Next Cascade" .-> P1
```

- **Phase 0 (Voxel-Free Analytical Hyperplanes & Energy-Capped Box Alignment):** Eliminates dense 3D `PolyVoxel` arrays (`0 MB`), computing sorted `LaguerreNeighborPlane` half-space boundaries and a fixed $1\text{ MB}$ ($64^3$) triangle-inequality `SeedHintCell` acceleration grid alongside hint-pruned Sparse Active Patches (`uint32_t patch_id`, up to `MAX_ACTIVE_PATCHES = 0x7FFFFFFEu` + midpoint fallback). Applies homothetic rescaling (`--grain-size`, `--poly-scale`), aligns or caps lateral BCA dimensions at $L_{\text{cap}}(E_{\text{ion}}) = 200.0\,\max(0.02, E/50\,\text{keV})^{0.40}\text{ \AA}$ using the $\pm 10\%$ snap rule, and couples `--fluence` / `--flux` schedules.
- **Phase 1B (Periodic Depth Tiling & Boundary Exclusion Gate):** Applies depth ($+X$) unit-cell periodic wrapping (`kx`) for cascades exceeding the base cell depth, plus the **Domain Ownership Gate** via on-the-fly analytical `get_voxel_at()` (purging virtual extrapolated lattice points) and **GB Hard-Core Cutoff Gate** ($\|\mathbf{x}_{\text{atom}} - \mathbf{x}_0\| \ge 0.65 d_{\text{NN}}$), preventing artificial zero-impact parameter Coulomb scattering ($b \to 0$).
- **Phase 2B (27-Neighborhood Graph Diffusion & Russian Roulette):** Queries analytical `get_voxel_at()` dynamically across active `ThermalSpikeGrid` cells (wetting factor $\alpha_\parallel = 1.50$, Kapitza factor $\alpha_\perp = 0.45$, pre-melting $E_m^{\text{local}} = 0.75 E_m$). Frenkel pairs are partitioned via Stochastic Remainder Russian roulette, locking boundary SIAs against intra-crystal recombination and creating a vacancy-rich bulk core.
- **Phase 3 (Mesoscale Sink, Surface Escape Competition & Analytical Glide Kinetics):** Brailsford & Bullough sink absorption clears a Denuded Zone (DZ) adjacent to the grain boundaries, while shallow unobstructed defects undergo 3D reaction-diffusion absorption at the open surface $x=0$ ($P_{\text{surf}}(x) = \exp(-x/\lambda_s)\operatorname{erfc}(x / 2 L_{\text{diff}})$, activating thermal vacancy surface depletion at elevated temperature). 1D glissile loop glide is truncated at grain boundary chords ($\ell_{\text{1D}} \le \frac{2}{3} d_g^{(i)}$); loops in the top grain within $u_c \le \max(\text{surface\_image\_capture\_a0}\cdot a_0, \, 2 r_d)$ receive elastic image-force polarization toward $x=0$ when unobstructed by a grain boundary. Machine-precision analytical Ray–Plane intersections (`trace_ray_for_gb`) are evaluated strictly before free-surface arrival (`min(glide_dist, r_surf)`), absorbing unsaturated loops into boundary patches, pinning saturated loops as sessile pile-ups, or absorbing residual atoms reaching $x=0$ into $N_{I,\text{surf}}$ / $N_{V,\text{surf}}$. Boundaries undergo 2D in-facet homogenization and emit glissile SIA loops via the Bai et al. mechanism once over-saturated ($\rho_{\text{excess}} > 0.05\text{ atoms/\AA}^2$).
- **Phase 4B (Hybrid Displacement-Triggered Laguerre Weight Migration & Grain Dissolution Gate):** Net volume growth integrates incremental active-facet fluxes: $\Delta V_i = \Omega_0 \sum \Delta N_{j \to i}$ (strictly satisfying $\sum_{i \in \text{active}} \Delta V_i \equiv 0.0$ with BCC $\Omega_0 = a_0^3/2$ and FCC $\Omega_0 = a_0^3/4$, guarded against double counting by `GBFacetState::applied_atoms_transferred_i_to_j`). Equivalent radius increments are regularized as $\Delta(r_i^2) = M_{\text{GB}} \frac{\Delta V_i}{2\pi \max(r_i, a_0)}$, preventing zero-division divergence and clamping negative radicands before `sqrt`. Phase 4B executes an analytical hyperplane and $64^3$ hint-grid rebake (reusing Phase-0 cached pairwise misorientations and preserving existing patch IDs) as soon as $\Delta r_{\max} \ge 0.25\,a_0$ (`--gb-rebake-disp`), any grain shrinks below $r_{\min,\text{grain}} = 2.0 a_0$ (triggering the Grain Dissolution Gate and rehoming residual defects to active neighbor patches with synchronized transfer baselines), or `ions_since_rebake` reaches the 50-ion fallback ceiling (`--gb-rebake 50`).

#### 3. Open-Surface Mass Conservation Identity & Beam Particle Balance

Across all cumulative cascades, open-surface exchanges (sputtered vacancies, shallow ballistic breakout, 3D/1D free-surface sinks), GB sink sweeps, and grain rebakes, the simulation strictly audits two orthogonal integer conservation laws after every ion event and post-rebake settlement (`audit_mass_conservation()` halts unconditionally via `std::abort()` on any mismatch, even in Release builds):

$$
\left(N_V^{\text{registry}} + \sum_{p \in \text{Patches}} N_V^{\text{abs}}(p)\right) - \left(N_I^{\text{registry}} + \sum_{p \in \text{Patches}} N_I^{\text{abs}}(p)\right) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}
$$

$$
N_{\text{ions}} \equiv N_{\text{implanted}} + N_{\text{backscattered}}
$$

Stopped primary projectiles ($N_{\text{implanted}}$) are maintained in an isolated species ledger (`ImplantedIonRecord`) outside host $V/I$ reaction pools. Passing `--no-sputter-vacancies --no-surface-sink --no-ballistic-surface-escape` reproduces the legacy closed-surface identity $N_V^{\text{total}} \equiv N_I^{\text{total}}$.

---

### 5.7 Dynamic 2D Surface Height Field & Thermal-Equilibrium High-T Kinetics

1. **Coupled High-Temperature Vacancy/SIA Kinetics (`--evol-mode 2`):**
   - **Coupled Net Stage V Emission & Water-Filling Allocation:** Void/loop thermal emission evaluates $K_{\text{net}} = \max(0, K_{\text{emit}} - K_{\text{abs}}(\bar{C}_V))$ against quasi-steady matrix concentration $\bar{C}_V$ (protecting supercritical swelling-window voids around $0.45\text{–}0.55\,T_m$), while mobile vacancies absorbed onto SIA loops use iterative Water-Filling reallocation so saturated loops spill remaining vacancy quotas cleanly across surviving sinks without stranding monomers.
   - **Stage 3D Thermal-Equilibrium SIA Climb ($C_V^{\text{eq}}(T)$):** Unpaired SIA loops remaining at high homologous temperatures ($\gtrsim 0.55\text{–}0.70\,T_m$) climb-anneal via equilibrium thermal vacancies from active reservoirs (open free surface or GBs), gated by both medium competing-sink screening $\exp(-d_{\text{res}}/\lambda_{\text{scr}, j})$ and chemical-potential undersaturation $\max(0, 1 - \bar{C}_V^{\text{post}}/C_V^{\text{eq}}(T))$ so thermal vacancies never falsely pump voids inside the swelling window.
2. **2D Dynamic Surface Height Field $h(v, w, t)$ (`--dynamic-surface`, Opt-In):**
   - **Sign Convention & Local Physics:** Solid occupies $u \ge h(v, w)$ (`h > 0` = sputter crater recession; `h < 0` = adatom hillock / swelling advance). Both incident ray intersection (`trace_beam_entry_position()`) and recoil escape (`E * (d · n_in)^2 > U_s`) follow the local height $h(v, w)$ and inward normal $\hat{\mathbf{n}}_{\text{in}}$.
   - **Receding-Surface Sweep, Athermal Downhill Funneling & Dual Conservation:** Every atomic surface exchange (direct monolayer sputtering $\le 1.5\,a_0$, ballistic shell breakout, 1D/3D sink capture, Stage 3D climb, and uncovering of subsurface bulk defects/voids at $u < h(v, w)$) updates both `PersistentDefectRegistry` and the dynamic height field. For arriving adatoms/SIAs ($\Delta N < 0$), `--surface-funnel-radius` ($1.5\,a_0$) and `--surface-funnel-strength` (`1.25`) shift and weight deposition downhill along $+\nabla_\perp h$ toward step hollows even at cryogenic temperatures, strictly preserving integer host balance **and** integral volume balance $\iint h\,dv\,dw \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\,\Omega$.
   - **Spectral Mullins Thermal Diffusion, Oblique Bradley–Harper, Thermally Quenched Ehrlich–Schwoebel & Polycrystal GB Thermal Grooving:** Integrates anisotropic ballistic/BH curvature dispersion ($\nu_{\text{eff}} k^2 - g_\parallel k_\parallel^2 - g_\perp k_\perp^2 + B_{\text{bal}} k^4$, reproducing mid-oblique parallel ripples and grazing $90^\circ$ rotation) plus coupled ETD1 Mullins $B_s(T) k^4$ smoothing ($Q_s = 0.38\,E_{\text{coh}}$), conserved slope-saturated Ehrlich–Schwoebel mound coarsening (`--surface-es-*`, thermally quenched above $0.45\,T_m$ via $\exp(-(T/0.45\,T_m)^4)$), and live Phase-4B-synced polycrystalline GB dihedral thermal grooving + differential grain-orientation sputtering (`--surface-gb-groove`, `--surface-diff-sputter`) via zero-dependency 2D periodic mixed-radix R2C/C2R FFT while conserving $\bar{h}$ identically.
3. **Dual-Window Temporal Envelope & Viscoelastic Surface Rheology (`--surface-rheology`):**
   - **Non-Intrusive Timescale Bridge:** When `--surface-rheology` is set to `corotational_jeffreys` or `convected_jeffreys`, each finished BCA cascade computes physical traversal time $t_{\text{bal}} = R_{p,\text{eff}}/\bar{v}$ and thermal-spike cooling time $t_{\text{spike}} = R_{s,\text{surf}}^2 / (4 D_{\text{th}})$ (`ThermalSpikeGrid::compute_surface_spike_radius_A()` + `MaterialDatabase::get_thermal_diffusivity_cm2_s()`), partitioning $\Delta t_{\text{flux}} = 1/(\dot{\Phi}A)$ into **Window I** (normalized `exp`/`gauss`/`step` ballistic/BH loading over $[0, \min(t_{\text{spike}}, \Delta t_{\text{flux}})]$) and **Window II** (post-spike elastic rebound over $\min(\Delta t_{\text{relax}}, 10\lambda_1)$ + unconditionally stable exact 2-eigenvalue Jeffreys/Mullins creep over the remaining inter-cascade interval).
   - **Corotational Jeffreys vs. Convected Jeffreys (Oldroyd-B):** `corotational_jeffreys` evolves each grid cell's polymeric stress tensor via an exact norm-preserving Jaumann rotation-decay step, yielding bounded shear thinning $\eta_{\text{eff}} = \eta_s + \eta_p/(1 + Wi^2)$ and exact $N_2 = -N_1/2$ while degenerating to Orchard (1962) as $De \to 0$ and $|\nabla_\perp h| \ll 1$. `convected_jeffreys` provides the upper-convected Oldroyd-B comparison branch (with a `1e6 GPa` safety fuse setting `stress_diverged = 1` upon extensional blow-up). Both strictly preserve $\hat{h}_{0,0}$ volume invariance and emit 22-column telemetry to `cumulative_surface_rheology.txt`.

---

### 5.8 Covalent Semiconductor (Diamond Cubic Silicon) & 3D Amorphization Kinetics

Setting `--target-z 14` (Silicon) activates the `LatticeType::DIAMOND` + `BondingType::COVALENT_SEMICONDUCTOR` pathway while leaving all metallic (BCC/FCC/HCP) trajectories bit-identical:
1. **$T_d$ Anisotropy & $d_{\text{NN}}$-Rescaled Radii:** Collision partners carry exact A/B sublattice parity ($\pm 1$) into the 121-point $T_d$ double-triangle `EdTensor` ($E_d^{\text{A}}(-[111]) < E_d^{\text{A}}(+[111])$, hot-swappable via `--ed-grid-file`). All spatial cutoffs (vacancy lookup $0.45\,d_{\text{NN}}$, SRV $0.80\,a_0$, cluster connectivity $2.0\,d_{\text{NN}}$, $r_{IV} = 2.2\,d_{\text{NN}}$, sputter monolayer $1.5\,d_{\text{NN}}$, and `max_i_per_cell = 8`) are scaled to the diamond bond length $d_{\text{NN}} = 2.352\text{ \AA}$.
2. **Inverted-Mobility Kinetics ($D_V > D_I$):** Metallic 1D SIA crowdion glide is disabled (all `DIAMOND` loops are sessile `{111}` Frank or $\frac{1}{2}\langle 110\rangle$ perfect), and `TemporalEvolutionManager` automatically switches to 2nd-order symmetric Strang splitting ($\mathcal{S}_V(\Delta t/2)\,\mathcal{S}_I(\Delta t)\,\mathcal{S}_V(\Delta t/2)$) whenever $D_V > D_I$.
3. **3D `AmorphizationField`, Flux-Shifted $T_c(\dot{\Phi})$ & Bidirectional Swelling/Erosion:** In cumulative mode (`--enable-amorphization`, default `true`), a $1\,a_0$ ($5.431\text{ \AA}$) voxel field tracks $f_a \in [0, 1]$ with negative depth indices for outward $a\text{-Si}$ swelling caps, combining prompt heterogeneous damage + interfacial IBIEC (Step A) with inter-cascade $\Delta t_{\text{event}}$-coupled graded recovery ($0.85 \to 1.60\text{ eV}$, reproducing flux-shifted $T_c(\dot{\Phi})$ across $330\text{–}500\text{ K}$) and high-$T$ interfacial SPER ($E_{\text{SPER}} = 2.70\text{ eV}$) (Step B). Voxels with $f_a \ge 0.85$ absorb active bulk defects into an exact integer `(abs_V, abs_I)` `"+1"` ledger, mutually exclusively dechannel incoming ions (attenuating polycrystal orientation sputtering by $1 - f_a(\text{surf})$), release exact net excess `abs_I - abs_V` EOR interstitials upon SPER recrystallization, and preserve both integer host balance and extended surface volume balance $\iint h\,dA \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\Omega - V_{\text{am,swell}}$ even during sputter erosion through swelled $a\text{-Si}$.
4. **Phase 3 Silicon Microstructure, Orchard Viscous Flow & $Z_1$ Stopping:** Interstitial clusters ($8 \le S_I < 100$) form sessile **Takeda `{311}` 1D rod-like defects** ($\vec{b} = 0.042\,a_0\langle 116\rangle$, $|\vec{b}| \approx 1.41\text{ \AA}$) that thermally unfault into `{111}` Frank / $\frac{1}{2}\langle 110\rangle$ loops during high-$T$ EOR annealing; amorphous surfaces relax via exact overflow-safe **Orchard (1962) arbitrary-thickness radiation-enhanced viscous flow** (`--am-rad-visc-eta-flux`, c-Si $Q_s = 2.10\text{ eV}$); and Silicon targets automatically apply calibrated $Z_1$ electronic stopping oscillation factors (`He: 1.12`, `B: 1.85`, `P: 1.25`, `Si: 1.20`, `As: 0.88`; overridable via `--elec-z1-scale`, `--or-alpha`, `--elec-local-weight`) matching SRIM-2013 absolute $R_p$.
5. **$\text{He} \to \text{Si}$ Coupled Nanobubble/Nanocavity Evolution & Post-Implantation TDS (Phases H1–H5):** Injecting `--ion-z 2 --ion-m 4.003` into Silicon automatically activates `HeliumKineticsManager`, coupling Carnahan–Starling high-pressure He EoS ($y_P \le 0.62$, solid-He fugacity ceiling $y_\mu \le 0.50$), pressure-stabilized vacancy emission ($E_b^V + P_{\text{He}}\Omega_{\text{Si}}$), exact detailed-balance He detrapping with Ostwald solubility entropy prefactor ($S_0 = 0.02$, Myers $E_{\text{perm}} = 1.82\text{ eV}$), Myers–Trinkaus trap-retarded surface permeation, shallow thin-cap blister rupture (`0.1–5 keV`), Greenwood–Trinkaus overpressure dislocation loop punching ($\Delta(V-I)\equiv 0$), and post-implantation isothermal or linear-ramp TDS annealing (`--post-anneal-*`). Every step hard-audits both exact integer host conservation, exact integer helium species conservation, and extended surface volume balance $\iint h\,dA \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\Omega_{\text{Si}} - V_{\text{am,swell}} - V_{\text{bub,el}}$.

---

### 5.9 Decoupled 3D Visualization Pipeline (OVITO 3.0.0dev & PyVista)

For irradiated semiconductors (and optional `--dynamic-surface` metallic targets), the visualization toolchain decouples the continuous matrix fields from sparse residual crystalline defects rather than outputting background lattice/amorphous atoms:

1. **Four-Layer Decoupled Representation:**
   - **Layer 1 (2D Top Free Surface):** Triangulated `cumulative_surface_heightfield.vtk` showing sputter craters ($h > 0$), amorphous swelling caps ($h < 0$), and viscous/BH ripples (`Opacity ~ 0.40`).
   - **Layer 2 (3D $a\text{-Si}$ Envelope Isosurface at $f_a = 0.50$):** Extracted from `cumulative_amorphous_field.vtk` via periodic lateral ghost padding, Gaussian anti-aliasing (`--am-smooth-sigma 0.45`), Marching Cubes + Taubin non-shrinking smoothing, lateral control-box clipping, and a `0.6 Å` free-surface clamp (zero top-surface Z-fighting), rendered at `Opacity = 0.35` in high-contrast **amber** (`--am-color-preset amber`, default) or **magenta** (`--am-color-preset magenta`), with optional nested inner dense core shell at $f_a = 0.85$ (`--dual-isosurface`).
   - **Layer 3 (Sparse $c\text{-Si}$ Defects & `{311}` EOR Band, $f_a < 0.50$):** Isolated vacancies (sky blue), isolated interstitials (coral red), 8-atom `DIAMOND` clusters, EOR `{111}` Frank / $\frac{1}{2}\langle 110\rangle$ loops, **Takeda `{311}` 1D $\langle 110\rangle$ dual-rail bonded ribbons** (complementary bright emerald-cyan, protected up to `--eor-fa-cutoff 0.65` near the a/c boundary), and optional implanted dopant ions (`Atom Type 12`).
   - **Layer 4 (Pressure-Colored 3D He Bubbles & Empty Nanocavities, when present):** Exported as true-radius sphere meshes (`ovito_he_bubbles.vtk` + OVITO 3.0.0dev pressure-binned `ovito_he_bub_{empty,eq,over}.vtk`), colored by internal Carnahan–Starling pressure $P_{\text{He}}$ (GPa) with synchronized `turbo` colorbar and Panel (d) trapped-He depth histogram in `render_silicon_3d.py`.

2. **Workflow Commands:**
```powershell
# Step 1: Extract smooth VTK isosurface, surface mesh, {311} ribbons & f_a < 0.5 defect data
python scripts/export_ovito_pipeline.py --work-dir <run_dir> [--dual-isosurface] [--am-color-preset magenta]

# Step 2 (Backend A): Assemble OVITO 3.0.0dev session + perspective & XTEM previews
G:\Files\Projects\Ovito\ovitos.exe scripts/build_ovito_scene.py --work-dir <run_dir> --render-preview

# Step 3a (Backend B - Interactive): Launch PyVista viewer with live f_a threshold & XTEM clip sliders
#   Hotkeys: [1] Surface  [2] a-Si Shell  [3] {311}/EOR  [4] c-Si V/I  [5] Implanted  [x] XTEM  [p] 3D  [s] Save PNG
python scripts/render_silicon_3d.py --work-dir <run_dir> --interactive --theme dark

# Step 3b (Backend B - Publication): Render 2x2 multi-panel figure (3D + XTEM + Surface AFM + Depth Profile)
python scripts/render_silicon_3d.py --work-dir <run_dir> --headless --out <run_dir>/silicon_3d_panel.png
```

---

## 6. Output Files Reference

Upon simulation completion, the engine generates clean space-delimited ASCII data files in the working directory:

| Filename | Description | Format Columns |
| :--- | :--- | :--- |
| `depths.txt` | Primary ion stopping depths ($R_p$, $\Delta R_p$). | `depth_A` |
| `defect_profile.txt` | Depth-resolved distribution of surviving defects and damage energy. | `depth_A vacancies interstitials damage_energy_eV` |
| `cluster_distribution.txt` | Single-event cluster frequency spectra. | `size vac_count int_count` |
| `ion_defects.txt` | Per-cascade discrete defect tally for statistical analysis / box plots. | `ion_index vacancies interstitials` |
| `ion_clusters.txt` | Per-ion maximum cluster sizes and clustered fractions. | `ion_index max_vac_cluster max_int_cluster frac_vac_clustered frac_int_clustered` |
| `subdomains.txt` | Per-ion subcascade segmentation statistics. | `ion_index grid_subdomains gridless_subdomains volume energy` |
| `subdomain_morphology.txt` | Detailed morphological metrics for each subcascade. | `ion_index sub_id energy_eV volume_A3 area_A2 num_centers centroid_x centroid_y centroid_z Rs_A d_nn_A xi_nn d_intra_nn_mean_A d_intra_nn_med_A vacancies interstitials` |
| `subdomain_centers.txt` | Coordinates and metrics for all topological centers. | `ion_index sub_id center_id x_A y_A z_A energy_eV Rs_A d_intra_nn_A` |
| `subdomain_intra_distances.txt`| Nearest-neighbor distances between centers within the same subdomain. | `ion_index sub_id center_id energy_eV Rs_A d_intra_nn_A` |
| `subdomain_inter_distances.txt`| Pairwise center distances and separation ratios between distinct subdomains. | `ion_index sub1_id sub2_id E1_eV E2_eV Rs1_A Rs2_A d_inter_A xi` |
| `cascade_overlap.txt` | Core and acoustic shell overlap volume tallies per cascade. | `ion_index num_subdomains vol_core_overlap_A3 vol_acoustic_overlap_A3 total_volume_A3` |
| `trajectories.txt` | Complete 3D particle tracks (if recording enabled). | `ion_index particle_id parent_id x y z E` |
| `molten_cells_*.txt` | Spatial coordinates and domain IDs of molten cells (first 5 cascades). | `x y z domain_id` |
| `cumulative_dose_evolution.txt` | Per-ion cumulative tracking in sequential mode (19 columns; `active_depth_A` tracks $D_{98,V}$ and cols 17–19 track dynamic surface mean recession, RMS roughness $R_q$, and peak-valley $R_z$). | `ion dpa_nom vacancies interstitials clusters max_cluster_size delta_rho_uohm_cm fluence_ions_cm2 gb_absorbed_V gb_absorbed_I n_sputtered n_i_surf n_v_surf n_implanted n_backscattered active_depth_A surf_mean_u_A surf_Rq_A surf_Rz_A` |
| `cumulative_surface_heightfield.txt` | Evolved 2D surface height field grid & local inward normals (when `--dynamic-surface` is enabled). | `# META ...` + `iv iw v_A w_A h_A x_A y_A z_A nx ny nz` |
| `cumulative_surface_heightfield.vtk` | OVITO / ParaView-ready 3D surface mesh of $u = h(v, w, t)$ (when `--dynamic-surface` and `--export-ovito` are enabled). | Legacy ASCII VTK `POLYDATA` with `height_u_A` & `inward_normal` |
| `cumulative_surface_rheology.txt` | Sidecar viscoelastic & temporal-envelope telemetry (when `--dynamic-surface` is paired with viscoelastic rheology or `--visc-de-target`/`--visc-lambda1`; keeps `cumulative_dose_evolution.txt` unchanged). | `ion time_s t_ballistic_s t_spike_s dt_flux_s De_spike De_flux h_eff_A eta0_Pa_s eta_eff_mean_Pa_s Rq_A max_slope tau_rms_GPa N1_rms_GPa N2_rms_GPa elastic_rebound_A max_wi stress_diverged Rp_mean_A R_N sputter_yield gas_retention_frac` |
| `cumulative_amorphous_depth.txt` | Depth-resolved covalent semiconductor amorphization, swelling, and `"+1"` net-excess ledger profile (when `AmorphizationField` is active). | `# META du_A mean_aSi_thickness_A swelling_vol_A3 am_abs_V am_abs_I net_excess_I` + `depth_A mean_fa am_area_frac abs_V abs_I net_I` |
| `cumulative_amorphous_field.vtk` | Cropped 3D voxel scalar field of $f_a$, `"+1"` net excess (`abs_I - abs_V`), and solid mask (when `AmorphizationField` and `--export-ovito` are active). | Legacy ASCII VTK `STRUCTURED_POINTS` / `STRUCTURED_GRID` with `f_a`, `net_excess_I`, `in_solid` |
| `cumulative_he_bubbles.txt` | Per-bubble Carnahan–Starling EoS & overpressure catalog (when `HeliumKineticsManager` is active). | `# META ...` + `id x_A y_A z_A depth_A n_vac m_he radius_A he_v_ratio P_GPa Z_CS mu_ex_eV E_detrap_eV is_empty_cavity` |
| `cumulative_he_depth.txt` | 1D depth distribution of He partitioned across bubbles, mobile interstitials, and amorphous voxels. | `depth_A he_bubbles he_mobile he_amorph` |
| `cumulative_he_tds.txt` | Post-implantation isothermal or linear-ramp Thermal Desorption Spectroscopy (TDS) outgassing log. | `time_s temp_K he_outgassed_cumul outgas_rate_s he_in_bubbles he_mobile he_in_amorph num_bubbles num_empty_cavities mean_R_A mean_P_GPa` |
| `cumulative_anneal_recovery.txt` | Post-implantation Isochronal, Linear-Ramp, or Isothermal resistivity recovery trajectory on fixed pre-anneal reference volume. | `# META ...` + `step time_s dt_step_s temp_K vacancies interstitials clusters max_cluster c_F delta_rho_uohm_cm drho_norm recovery_frac neg_ddrho_dT am_aSi_thickness_A am_abs_V am_abs_I he_in_bubbles he_outgassed` |
| `cumulative_planar_dpa.txt` | Depth-resolved cumulative dpa profile from `DoseTallyEngine`. | `depth_A dpa_vac dpa_int vac_count int_count` |
| `cumulative_radial_dpa.txt` | Concentric hemispherical shell dpa profile from point sources. | `radius_A dpa_vac dpa_int vac_count int_count` |
| `cumulative_cylindrical_dpa.txt`| 2D cylindrical straggling map ($r_\perp \times x$). | `r_perp_A depth_x_A dpa count` |
| `cumulative_cluster_spectrum.txt`| Cumulative cluster size frequency distribution. | `size vac_clusters int_clusters` |
| `cumulative_defect_registry.txt`| Serialized 3D coordinate dump of active defects, clusters, surface exchange counters, and isolated implanted ion records. | `DEFECTS: id type x y z cluster_id dpa`<br>`CLUSTERS: id type size x y z radius is_loop is_glissile b_x b_y b_z is_sft is_faulted`<br>`LEDGER sputtered i_surf v_surf implanted backscattered`<br>`IMPLANTED: ion_index Z M x y z depth_A final_E_eV` |
| `cumulative_ovito_defects.txt` | OVITO-enriched defect, cluster & implanted table with resolved `grain_id`, `lattice_type`, `a0`, open-surface `META` counts, `{311}` rod geometry, and `local_fa`. | `META`, `U_AXIS`, `BOX`, `DEFECTS` (+`local_fa`), `CLUSTERS` (+`is_rod_311 rx ry rz rod_length_A local_fa`), `IMPLANTED` |
| `evolved_poly.seed` / `evolved_poly.euler` | Reconstructed surviving active grains (`is_active == true`) in native `POLY` 4-column `.seed` and 1-based contiguous `.euler` format. | `.seed: x y z radius`<br>`.euler: grain_id phi1 Phi phi2` |
| `evolved_poly_seed.dump` | LAMMPS dump snapshot of surviving grains (`ITEM: TIMESTEP` = accumulated ions, open-X / periodic-YZ box bounds). | `id x y z radius x_init y_init z_init r_init n_survived_int n_survived_vac` |
| `evolved_poly_grain_map.txt` | Complete grain evolution ledger tracking initial vs. final radii and dissolution status across all grains. | `new_id_1based orig_id_0based is_active x y z r_init r_final delta_r weight phi1 Phi phi2` |
| `cumulative_gb_patches.txt` | Plane-projected active GB patch coordinates, normals, areas, and excess defect inventories. | `patch_id grain_i grain_j x_proj y_proj z_proj nx ny nz area_A2 N_I_abs N_V_abs net_excess rho_excess_A2 eta_sink csl_sigma s_gb_nm2` |
| `evolved_grains.vtk` & `ovito_gb_surface.vtk` | 3D Laguerre-Voronoi grain polyhedra and GB surface VTK meshes (+ 9-bin `ovito_gb_bin_*.vtk` & `ovito_gb_patches.dump` generated by `scripts/export_ovito_pipeline.py`). | Legacy ASCII VTK `POLYDATA` with `CELL_DATA` scalars |
| `ovito_amorphous_isosurface.vtk` / `ovito_amorphous_core.vtk` | Smoothed, surface-clamped 3D a-Si isosurface mesh at $f_a = 0.50$ (and optional $f_a = 0.85$ core) generated by `scripts/export_ovito_pipeline.py`. | Legacy ASCII VTK `POLYDATA` (`IsoLevel`) |
| `ovito_surface_heightfield.vtk` & `ovito_rod311_ribbons.vtk` | Triangulated 2D top surface overlay & solid Takeda `{311}` EOR interstitial ribbons for OVITO `TriMeshVis` / PyVista. | Legacy ASCII VTK `POLYDATA` (`height_u_A` / `RodLength_A`, `ClusterSize`, `LocalFa`) |
| `ovito_he_bubbles.vtk` / `ovito_he_bub_{empty,eq,over,gb}.vtk` | True-radius 3D He bubble spheres, oriented oblate-spheroid GB lenticular bubbles (`lens_a_A, lens_c_A` along `(gb_nx, gb_ny, gb_nz)`), and empty nanocavities colored by internal pressure $P_{\text{He}}$ (GPa). | Legacy ASCII VTK `POLYDATA` (`Pressure_GPa`, `HeAtoms`, `Vacancies`, `HeVRatio`, `Is_GB_Bubble`, `Aspect_c_over_a`) |
| `ovito_defects_and_loops.data` & `visualization.ovito` | Reconstructed c-Si/metal point defects, oriented crystal blocks, bonded loops, `{311}` dual-rail ribbons, implanted ions, Burgers vector arrows (`ovito_loop_burgers.dump`), and turnkey `OVITO 3.0.0dev` scene + `ovito_preview*.png`. | LAMMPS `atom_style bond` (12 atom / 8 bond types) + `OVITO 3.0.0dev` session |
| `silicon_3d_panel.png` | Publication 2×2 Silicon decoupled visualization figure (3D perspective, orthographic XTEM, 2D surface AFM map, and 1D profile) from `scripts/render_silicon_3d.py`. | 180-DPI PNG |

### Console Output Format
At the conclusion of cumulative simulations, the engine logs crystal-aware defect tallies along with the GB and open-surface conservation ledger:
- **FCC Targets:**
  ```text
  === CUMULATIVE SIMULATION COMPLETE ===
  Surviving Vacancies: 1051
  Surviving Interstitials: 1051
  Total Clusters: 250
  Vacancy Clusters (3D Voids / SFTs / 1/3<111> Frank / 1/2<110> Perfect): 23 / 5 / 5 / 3
  SIA Loops (1/3<111> Frank / 1/2<110> Perfect): 69 / 22
  Max Cluster Size: 60
  Defect Concentration (cF): 0.00085957
  Resistivity Increment (dRho): 2.57871 uOhm*cm
  GB Absorbed (V / I): 0 / 0
  Open-Surface Ledger: Sputtered=0 | SurfSink(I=0, V=0) | Implanted=100 | Backscattered=0
  Host Conservation (V_tot - I_tot = 0 vs RHS = 0): PASS
  ```
- **BCC Targets (e.g. Polycrystalline Fe Open-Surface Run):**
  ```text
  === CUMULATIVE SIMULATION COMPLETE ===
  Surviving Vacancies: 3359
  Surviving Interstitials: 735
  Total Clusters: 261
  Vacancy Clusters (3D Voids / 1/2<111> Loops / <100> Loops): 154 / 5 / 15
  SIA Loops (1/2<111> / <100>): 83 / 0
  Max Cluster Size: 308
  Effective Kinetic Depth (D_98): 192.8 A
  Defect Concentration (cF): 0.0
  Resistivity Increment (dRho): 11.4 uOhm*cm
  GB Absorbed (V / I): 122 / 2338
  Open-Surface Ledger: Sputtered=20 | SurfSink(I=388, V=0) | Implanted=19 | Backscattered=1
  Host Conservation (V_tot - I_tot = 408 vs RHS = 408): PASS
  ```
- **HCP Targets (e.g. 30 keV Ti at 700 K, `--evol-mode 2`):**
  ```text
  === CUMULATIVE SIMULATION COMPLETE ===
  Surviving Vacancies: 767
  Surviving Interstitials: 777
  Total Clusters: 226
  Vacancy Clusters (3D Voids / <a> Prismatic Loops / <c> Basal Faulted Loops): 9 / 5 / 10
  SIA Loops (<a> Prismatic / <c> Basal): 85 / 0
  Max Cluster Size: 75
  Effective Kinetic Depth (D_98): 1256.45 A
  Defect Concentration (cF): 0.000481705
  Resistivity Increment (dRho): 2.02316 uOhm*cm
  GB Absorbed (V / I): 0 / 0
  Open-Surface Ledger: Sputtered=5 | SurfSink(I=26, V=41) | Implanted=15 | Backscattered=0
  Host Conservation (V_tot - I_tot = -10 vs RHS = -10): PASS
  ```
- **When `--dynamic-surface` is enabled**, two additional verification lines report final surface morphology and surface integral volume balance:
  ```text
  Dynamic Surface Morphology: <h>=0.194951 A | Rq=2.33083e-15 A | Rz=8.49321e-15 A | MaxSlope=2.50493e-16
  Surface Volume Balance: Int(h dA)=1247.68 A^3 vs (N_V_surf - N_I_surf)*Omega=1247.68 A^3 (|err|=2.27374e-13 A^3)
  ```

---

## 7. Automated Benchmarking, MD Calibration & Optimization Suite

The project includes an automated Python toolchain for validation, MD parameter calibration, and optimization:

### 7.1 Primary Frenkel Pair Benchmark across BCC & FCC Metals (10–500 keV)
```bash
python ../scratch/run_primary_fp_benchmark.py
```
Sweeps incident PKA energies from 10 keV to 500 keV across core nuclear metals (Fe, W, Ta, Mo, V), validating surviving Frenkel pair defect production against full-MD benchmarks (Setyawan 2011, Sand 2013, Stoller 2000, Malerba 2007).

### 7.2 FCC Defect Morphology & Dislocation Reaction Verification Suite
```bash
python ../scratch/test_fcc_clusters_and_reactions.py
```
Validates the SFE-coupled cluster branching ratio (Cu vs. Al), CLI `--sfe` overrides (316L stainless steel vs. Pt), fast SIA sweep channel clearing of SFTs, and thermal annealing coarsening in Ni.

### 7.3 Accelerated Morphology Optimizer
```bash
python ../optimize_morphology_150keV.py
```
Uses a 2-stage continuous optimizer (Latin Hypercube DoE + Bounded Nelder-Mead Downhill Simplex) to automatically tune $R_s$ and $\sigma_i$ at 150 keV against MD targets.

### 7.4 High-Energy Polycrystal Fluence Suite & Native C++ Milestone Verification
```bash
# C++20 verification targets (run from BCA_working root after Release build)
.\build\Release\test_milestone1.exe
.\build\Release\test_milestone2.exe
.\build\Release\test_milestone3.exe
.\build\Release\test_high_temp_enhancements.exe
.\build\Release\test_surface_heightfield.exe
.\build\Release\test_surface_viscoelastic.exe
.\build\Release\test_silicon_diamond.exe
.\build\Release\test_he_silicon_bubbles.exe
.\build\Release\test_he_metals_bubbles.exe
python tests/test_cumulative_physics.py
python scripts/run_open_transport_letter_study.py --quick

# 100 keV Fe/W 1,239-grain fluence sweep & automated analysis
python Testing/HighEnergy/run_experiment.py
python Testing/HighEnergy/analyze_experiment.py
```
`test_milestone1/2/3.exe`, `test_high_temp_enhancements.exe` (Tests 1–10), `test_surface_heightfield.exe` (Tests 1–8), `test_silicon_diamond.exe` (Silicon Phase 1+2 Gates 1–4: constants/$T_d$ duality/SRV rescaling, `10 keV B -> Si` channeling & dynamic dechanneling, flux-shifted $T_c(\dot{\Phi})$ & 900 K SPER EOR `"+1"` release, swelled a-Si sputter erosion sweep & single/polycrystal `2 keV Ar -> Si` exact conservation under $D_V > D_I$ Strang splitting), `tests/test_cumulative_physics.py`, and `tests/test_surface_benchmark.py` verify Laguerre-Voronoi topology, 27-neighbor graph thermal spikes, Bai loop emission, Phase 4B displacement-triggered rebaking, oblique sputtering + isolated implanted ion ledgers, 1D loop image-force escape vs. GB shielding competition, Arrhenius vacancy surface sink activation, Debye $\nu_0$ & ungated low-$T$ kinetics, coupled Stage V $K_{\text{net}}$ + Water-Filling SIA absorption, Stage 3D thermal climb (`C_V^eq` + screening $\lambda_{\text{scr}, j}$), homologous $0.25/0.28\,T_m$ dislocation reaction gates, dynamic $D_{98,V}$ & element $\rho_F$, HCP Ti `<a>`/`<c>` loops, and 2D dynamic surface height field geometry/splat/athermal downhill funneling/energy-coupled ballistic + oblique Bradley–Harper ripples/conserved Ehrlich–Schwoebel mounding/polycrystal GB thermal grooving & differential grain sputtering/spectral Mullins relaxation/receding-surface sweep/VTK export (`benchmark/run_surface_benchmark.py` for low-energy high-fluence Fe/W surface evolution + 20-snapshot PNG suites). `Testing/HighEnergy/run_experiment.py` and `analyze_experiment.py` archive multi-fluence snapshots and audit open-surface `mass_conserved` invariance.

### 7.5 Automated MD RCS Calibration Suite

To extend calibrated ballistic glide parameters ($\Delta R_{\text{glide}}$ and $k_i^{\text{1D}}$) to arbitrary elements and interatomic potentials without manual LAMMPS/OVITO scripting, `automation/` provides a standalone MD calibration pipeline anchored to `src/core/elements_database.json`.

#### Architecture (`automation/`)
- **`run_rcs_calibration.py`:** Unified CLI orchestrator managing Stage 1 equilibration, Stage 1.5 recoil energy calibration, Stage 2 concurrent shooting, Stage 3 OVITO extraction, diff preview export, and permission-gated 4-way database synchronization.
- **`potential_adapter.py`:** Auto-detects LAMMPS `pair_style` (`eam/fs`, `eam/alloy`, `eam`, `meam`, `adp`, `tersoff`, `sw`, `pace`, `snap`, or custom `--pair-template`), verifies element membership against potential headers, and selects short-range ZBL overlay transitions (`0.4~1.0` hardened vs. `0.7~1.5` unhardened).
- **`crystal_geometry.py` & `lammps_templates.py`:** Generates centered periodic slabs (`Atom ID 1` at $(0,0,0)$) honoring exact `(a0, c0)` and $c/a$ ratios from `elements_database.json` across BCC, FCC, and 3-Plane HCP (`{0001}`, `{10-10}`, `{10-11}`).
- **`recoil_calibrator.py` & `ws_extractor.py`:** Selects clean single-FP recoil energies, runs OVITO Wigner-Seitz + displacement analysis with NVT heat-sink auto-expansion, fits $k_i^{\text{1D}}$ and $\Delta R_{\text{glide}}$, and weights HCP planes `1:3:6`.
- **`db_updater.py`:** Dry-run preview by default; `--apply` / `--apply-from` backs up to `automation/backups/` and updates `src/core/elements_database.json`, `SUPPORT/data_tables/element_properties_library.md`, `elements_db.py`, and `src/core/MaterialDatabase.cpp` (with optional `--rebuild`).

```powershell
python -B BCA_v0.2/automation/run_rcs_calibration.py --element Ti --potential KiCalculation/CuAgAuNiPdPtAlPbFeMoTaWMgCoTiZr_Zhou04.eam.alloy --angles full --accel gpu
python -B BCA_v0.2/tests/test_rcs_automation.py -v
```

### 7.6 Automated Primary Frenkel Pair Matrix Benchmark (NRT & MD up to 1 MeV)

`BCA_v0.2/benchmark/run_fp_benchmark.py` automates primary Frenkel-pair (FP), real-space Euclidean cluster, and $n>6$ SIA dislocation loop benchmarks from `1 keV` to `1 MeV` against NRT-1975, Arc-dpa, literature MD, and manual MD datasets.

```powershell
python -B BCA_v0.2/benchmark/run_fp_benchmark.py --elements core --workers 4
python -B BCA_v0.2/tests/test_fp_benchmark.py -v
```

### 7.7 Automated Depth-Resolved Spatial Benchmark

`BCA_v0.2/benchmark/run_depth_benchmark.py` provides an automated **free-surface ($x = 0$) depth-resolved & spatial distribution benchmark** (`--seed --export-ovito --export-subdomains`) across core metals (`Fe, W, Cu, Ni, Ti`) at `300 K` from `10 keV` to `1000 keV`, comparing trajectory-matched subdomains, nuclear damage energy bins, real-space clusters/$n>6$ loops, and Biersack PRAL / optional SRIM `RANGE_3D.txt` profiles.

```powershell
python -B BCA_v0.2/benchmark/run_depth_benchmark.py --elements core --workers 8 --work-dir BCA_v0.2/benchmark/depth_runs/baseline_core_5metals
python -B BCA_v0.2/tests/test_depth_benchmark.py -v
```

### 7.8 Automated Damage Accumulation Benchmark

`BCA_working/benchmark/run_accumulation_benchmark.py` (powered by `benchmark/accumulation/accum_runner.py`, `accum_models.py`, `accum_ovito.py`, and `accum_report_generator.py`) automates finite-fluence cumulative damage accumulation benchmarking at fixed energy (`500 keV`), flux (`1.0e13 ions/(cm²·s)`), and max fluence (`1.0e14 ions/cm²`) across five temperature regimes (`300 K` Mode 1 plus `0.50 Tm`, `0.55 Tm`, `0.60 Tm`, and `0.70 Tm` Mode 2) for core metals (`Fe, W, Cu, Ni, Ti`) alongside matching `Fe`/`W` Polycrystal GB (Phase 0–4B) cells, capturing 20 `evo_frames/step_<N>/` snapshots, outlier-immune effective damage depth $D_{\max} = 1.02 \max(P_{99}(E_{\text{dam}}), P_{98}(\text{Vac}), P_{98}(\text{Imp}))$, 20-slab ($\Delta x = D_{\max}/20$) end-state volumetric/areal/line densities, HCP `<a>`/`<c>` loop classification with $\Omega_{\text{HCP}}$, `fit_schilling_nakagawa` unsaturated/annealed regime detection, conservation audits, and optional GUI-ported OVITO 3D scene rendering (`--render-ovito-preview --ovito-frames 4,10,15,20`).

```powershell
python -B BCA_working/benchmark/run_accumulation_benchmark.py --workers 8 --work-dir BCA_working/benchmark/accum_runs/working_500keV_5metals_5temps
python -B BCA_working/benchmark/run_accumulation_benchmark.py --elements Fe,W --poly-elements Fe,W --workers 8 --render-ovito-preview --ovito-frames 4,10,15,20
python -B BCA_working/tests/test_accumulation_benchmark.py -v
```

### 7.9 Automated Silicon (Diamond Cubic) & $\text{He} \to \text{Si}$ Comprehensive Benchmark (Phase 4 & H5)

`BCA_working/benchmark/run_silicon_benchmark.py` (powered by `benchmark/silicon/silicon_runner.py`, `silicon_models.py`, `silicon_report_generator.py`, and `data/default_silicon_config.json`) automates full semiconductor validation across 48 cells in four sub-suites: (1) `B/P/As -> Si` ($10\text{–}50\text{ keV}$) amorphous SRIM-2013 $R_p$ parity & `<110>/<100>/random` channeling profiles (`figSi1_channeling_and_srim.png`), (2) 18-cell `10 keV Si -> Si` flux-shifted $T_c(\dot{\Phi})$ amorphization phase diagram with Morehead–Crowder Arrhenius fit & `{311}` rod nucleation (`figSi2_tc_phase_diagram.png`), (3) 8-cell `2 keV Ar -> Si` single/polycrystal swelling, oblique Bradley–Harper ripples, paired Orchard viscous flow ON/OFF comparison, and extended surface volume balance audit (`figSi3_surface_swelling_orchard.png`), and (4) 13-cell `He -> Si` suite (`--suites he_bubbles`) covering $0.1\text{–}40\text{ keV}$ SRIM-2013 stopping, $0.5\text{–}2\text{ keV}$ shallow dynamic-surface blistering, and `10 keV` post-anneal coarsening + linear-ramp TDS effusion (`figSi4_he_bubbles_and_tds.png` + `Silicon_Benchmark_Report.md`).

```powershell
python -B BCA_working/benchmark/run_silicon_benchmark.py --workers 6 --out-dir BCA_working/benchmark/silicon_runs/phase4_silicon_full
python -B BCA_working/benchmark/run_silicon_benchmark.py --suites he_bubbles --workers 6 --out-dir BCA_working/benchmark/silicon_runs/phaseH5_he_bubbles
python -B BCA_working/tests/test_silicon_benchmark.py -v
python -B BCA_working/tests/test_silicon_visualization.py -v
```

---

## 8. Built-in Element Properties Library

The simulator includes an authoritative, comprehensive built-in library of **92 elements** ($Z=1$ to $Z=92$), providing atomic, crystallographic, threshold displacement, decoupled 3D/1D defect migration, stacking fault energy, and thermodynamic data.

### Authoritative References
- **Displacement Thresholds ($E_{d,min}, E_{d,avg}, E_{d,eff}$) & arc-dpa Parameters ($b_{arc}, c_{arc}$):**
  - A.Yu. Konobeyev et al., *Nucl. Energy Technol.* 3 (2017) 169–175.
- **Stacking Fault Energies ($\gamma_{\text{SFE}}$):**
  - S.J. Zinkle, *Comprehensive Nuclear Materials* 1 (2012) 65–98; J.P. Hirth & J. Lothe, *Theory of Dislocations* (1982).
- **Point Defect Migration Barriers ($E_m$ Interstitial, $E_m^v$ Vacancy):**
  - Fu et al., *Nature Materials* 2005; G.S. Was, *Fundamentals of Radiation Materials Science* (2017).
- **Subcascade Blast Wave Threshold ($\mu = N_{\text{blast}} E_{d,avg}$):**
  - Hydrodynamic acoustic stability limit derived from RCS reach ($N_{\text{blast}} = 233$ in BCC, $254$ in FCC/HCP).

### Core Nuclear & Engineering Metals Reference Table

| Element | $Z$ | Struct | $a_0$ ($\text{\AA}$) | Density ($\text{g/cm}^3$) | $\gamma_{\text{SFE}}$ ($\text{mJ/m}^2$) | $E_{d,min}$ (eV) | $E_{d,avg}$ (eV) | $E_{d,eff}$ (eV) | $E_m^i$ (eV) | $E_{m,\text{1D}}$ (eV) | $E_m^v$ (eV) | $\Delta R_{\text{glide}}$ ($\text{\AA}$) | $T_m$ (K) | $C_s$ (m/s) | Blast $\mu$ (keV) | $b_{arc}$ | $c_{arc}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Iron (Fe)** | 26 | BCC | 2.866 | 7.874 | 1000 | 17.0 | 40.0 | 129.0 | **0.340** | **0.040** | 0.67 | **6.05** | 1811 | 5120 | 9.32 | -0.568 | 0.286 |
| **Tungsten (W)** | 74 | BCC | 3.165 | 19.250 | 1000 | 41.0 | 90.0 | 150.0 | **0.054** | **0.020** | 1.78 | **15.05**| 3695 | 5220 | 20.97 | -0.564 | 0.119 |
| **Tantalum (Ta)** | 73 | BCC | 3.301 | 16.690 | 1000 | 32.0 | 90.0 | 125.0 | **0.080** | **0.020** | 1.25 | **8.58** | 3290 | 3390 | 20.97 | -1.000 | 0.720 |
| **Molybdenum (Mo)**| 42 | BCC | 3.147 | 10.280 | 1000 | 34.0 | 65.0 | 141.0 | **0.120** | **0.020** | 1.30 | **7.94** | 2896 | 6290 | 15.15 | -1.000 | 0.460 |
| **Vanadium (V)** | 23 | BCC | 3.027 | 6.110 | 1000 | 26.0 | 57.0 | 111.0 | **0.130** | **0.030** | 0.65 | **3.90** | 2183 | 4560 | 13.28 | -1.000 | 0.510 |
| **Copper (Cu)** | 29 | FCC | 3.615 | 8.960 | **45.0** | 20.0 | 30.0 | 99.0 | **0.120** | **0.120** | 0.71 | **5.46** | 1358 | 4760 | 7.62 | -0.548 | 0.118 |
| **Nickel (Ni)** | 28 | FCC | 3.524 | 8.908 | **125.0**| 23.0 | 33.0 | 142.0 | **0.150** | **0.150** | 1.08 | **5.44** | 1728 | 4900 | 8.38 | -1.007 | 0.227 |
| **Aluminum (Al)** | 13 | FCC | 4.049 | 2.700 | **166.0**| 16.0 | 27.0 | 61.0 | **0.110** | **0.110** | 0.61 | 0.00 | 933 | 6420 | 6.86 | -1.000 | 0.440 |
| **Silver (Ag)** | 47 | FCC | 4.085 | 10.490 | **16.0** | 21.0 | 28.0 | 70.0 | **0.080** | **0.080** | 0.66 | 0.00 | 1235 | 3650 | 7.11 | -1.000 | 0.350 |
| **Gold (Au)** | 79 | FCC | 4.078 | 19.300 | **32.0** | 34.0 | 43.0 | 100.0 | **0.060** | **0.060** | 0.71 | 0.00 | 1337 | 3240 | 10.92 | -0.789 | 0.130 |
| **Lead (Pb)** | 82 | FCC | 4.950 | 11.340 | **30.0** | 14.0 | 25.0 | 30.0 | **0.010** | **0.010** | 0.50 | 0.00 | 600 | 1260 | 6.35 | -1.000 | 0.500 |
| **Palladium (Pd)** | 46 | FCC | 3.890 | 12.020 | **180.0**| 34.0 | 44.0 | 85.0 | **0.150** | **0.150** | 0.75 | 0.00 | 1828 | 3070 | 11.18 | -1.000 | 0.300 |
| **Platinum (Pt)** | 78 | FCC | 3.924 | 21.450 | **322.0**| 34.0 | 44.0 | 123.0 | **0.060** | **0.060** | 1.35 | 0.00 | 2041 | 3260 | 11.18 | -1.122 | 0.112 |
| **Rhodium (Rh)** | 45 | FCC | 3.803 | 12.410 | **330.0**| 30.0 | 40.0 | 90.0 | **0.150** | **0.150** | 1.20 | 0.00 | 2237 | 4700 | 10.16 | -1.000 | 0.250 |
| **Iridium (Ir)** | 77 | FCC | 3.839 | 22.560 | **420.0**| 35.0 | 45.0 | 110.0 | **0.100** | **0.100** | 1.40 | 0.00 | 2719 | 4650 | 11.43 | -1.000 | 0.200 |
| **Titanium (Ti)** | 22 | HCP | 2.951 | 4.506 | **150.0** | 19.0 | 30.0 | 36.0 | **0.150** | **0.150** | 1.20 | 0.00 | 1941 | 6070 | 7.62 | -1.000 | 0.830 |
| **Zirconium (Zr)** | 40 | HCP | 3.232 | 6.520 | **135.0** | 22.0 | 40.0 | 57.0 | **0.100** | **0.100** | 0.70 | 0.00 | 2128 | 4650 | 10.16 | -1.000 | 0.700 |
| **Silicon (Si)** | 14 | Diamond | 5.431 | 2.329 | **55.0** | 12.5 | 20.0 | 20.0 | **0.900** | **0.900** | 0.45 | 0.00 | 1687 | 8430 | 2.00 | -0.500 | 0.970 |
| **Carbon (C)** | 6 | Diamond | 3.567 | 3.515 | — | 25.0 | 69.0 | 97.0 | **1.400** | **1.400** | 1.80 | 0.00 | 3823 | 18350 | 17.53 | -1.000 | 0.710 |

*Complete 92-element table available at:* [SUPPORT/data_tables/element_properties_library.md](file:///g:/Files/Projects/BCA_Simulator/BCA_v0.2/SUPPORT/data_tables/element_properties_library.md)

### Library Access APIs
- **C++:** `MaterialDatabase::get_properties(int Z)`, `MaterialDatabase::get_properties("Cu")`, `MaterialDatabase::get_stacking_fault_energy_mJ_m2(Z)`, `MaterialDatabase::get_vacancy_formation_energy_eV(Z)`, `MaterialDatabase::get_frenkel_pair_resistivity_uohm_cm_per_atpct(Z)`.
- **Python:** `import elements_db; el = elements_db.get_element("Cu")`.
- **JSON:** `src/core/elements_database.json` (synchronizable together with `elements_db.py`, `MaterialDatabase.cpp`, and `SUPPORT/data_tables/element_properties_library.md` via `automation/run_rcs_calibration.py`).
