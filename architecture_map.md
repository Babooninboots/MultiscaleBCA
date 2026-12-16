# MultiscaleBCA (BCA Simulator v1.0) — Comprehensive Architecture & Function Map

**MultiscaleBCA** (the core CLI engine of the **BCA Simulator**) is a high-performance, multithreaded Binary Collision Approximation (BCA) and continuous pseudo-MD radiation damage engine written in modern C++ (C++20) with a native command-line interface (CLI).

The software pipeline bridges atomic ballistic scattering, crystallographic ion channeling, thermal spike melting, topological subcascade segmentation, non-linear shockwave interference, point-defect clustering, high-dose cumulative cascade overlap, and inter-cascade temporal evolution with exact integer mass conservation.

---

```
                                  PIPELINE ARCHITECTURE
┌─────────────────────────────────────────────────────────────────────────────────────────┐
│                                APPLICATION ENTRYPOINT                                   │
│                 src/main.cpp (CLI Positional & Keyword Argument Parsing)                │
│                                          │                                              │
│                                          ▼                                              │
│       ┌────────────────────────────────────────────────────────────────────────┐        │
│       │                    TARGET MATERIAL INITIALIZATION                      │        │
│       │ AmorphousTarget | CrystallineTarget | PolycrystallineTarget(Voxel-Free)│        │
│       │   MaterialDatabase (92 Elements: Konobeyev Ed, Em, Tm, Debye, μ)       │        │
│       └──────────────────────────────────┬─────────────────────────────────────┘        │
│                                          │                                              │
│               ┌──────────────────────────┴──────────────────────────┐                   │
│               ▼                                                     ▼                   │
│ ┌───────────────────────────┐                         ┌───────────────────────────┐     │
│ │   MODE 1: SINGLE-EVENT    │                         │   MODE 2: CUMULATIVE      │     │
│ │   CascadeEngine::run()    │                         │   run_cumulative()        │     │
│ │   (OpenMP Embarrassing)   │                         │   (Sequential Overlap)    │     │
│ └─────────────┬─────────────┘                         └─────────────┬─────────────┘     │
│               │                                                     │                   │
│               ▼                                                     ▼                   │
│ ┌───────────────────────────┐                         ┌───────────────────────────┐     │
│ │ Ballistic Cascade Tree    │                         │ Boundary Dispatcher       │     │
│ │  - Time-Integral Shift τ  │                         │  - Flux (Φ): Active PBC   │     │
│ │  - Oen-Robinson Local Se  │                         │  - Explicit Δt: Open ℝ³   │     │
│ │  - MARLOWE Superposition  │                         └─────────────┬─────────────┘     │
│ │  - Exact Site Recoil Pos  │                                       │                   │
│ └─────────────┬─────────────┘                                       │                   │
│               │                                                     ▼                   │
│               ▼                                       ┌───────────────────────────┐     │
│ ┌───────────────────────────┐                         │ Persistent Target State   │     │
│ │ Thermal Spike Grid        │                         │  (PersistentDefectRegistry│     │
│ │  - 3D Gaussian Diffusion  │                         │   Sparse 3D Voxel Hash)   │     │
│ │  - Latent Heat Fusion ΔHm │                         └─────────────┬─────────────┘     │
│ │  - Electron-Phonon Damping│                                       │                   │
│ │  - BFS Molten Clustering  │                                       ▼                   │
│ └─────────────┬─────────────┘                         ┌───────────────────────────┐     │
│               │                                       │ Cross-Event Overlap       │     │
│               ▼                                       │  - Byggmästar Suppression │     │
│ ┌───────────────────────────┐                         │  - Molten Core Shrinkage  │     │
│ │ Morphological Core-Shell  │                         │  - Crowdion Trapping      │     │
│ │  - Arc-dpa Baseline       │                         └─────────────┬─────────────┘     │
│ │  - Dual-Core Coalescence  │                                       │                   │
│ │  - ClusterDistEngine CSD  │                                       ▼                   │
│ │  - Shifted Log-Normal dNN │                         ┌───────────────────────────┐     │
│ │  - Angular Exclusion Cone │                         │ Symmetrical 2-Way SRV     │     │
│ │  - Spherical SRV Annihil. │                         │ (I_new+V_old, V_new+I_old)│     │
│ │  - 26-Neighbor Clustering │                         └─────────────┬─────────────┘     │
│ └─────────────┬─────────────┘                                       │                   │
│               │                                                     ▼                   │
│               │                                       ┌───────────────────────────┐     │
│               │                                       │ Inter-Cascade Kinetics    │     │
│               │                                       │  (TemporalEvolutionMgr)   │     │
│               │                                       │  - Stage V Net Emission   │     │
│               │                                       │  - Water-Filling / Climb  │     │
│               │                                       │  - 1D Glissile Loop Glide │     │
│               │                                       │  - 2D Surface HeightField │     │
│               │                                       │    (FFT Mullins & Sweep)  │     │
│               │                                       └─────────────┬─────────────┘     │
│               │                                                     │                   │
│               │                                                     ▼                   │
│               │                                       ┌───────────────────────────┐     │
│               │                                       │ Decoupled Post-Tally      │     │
│               │                                       │  (DoseTallyEngine)        │     │
│               │                                       │  - 1D Planar Depth Slabs  │     │
│               │                                       │  - Hemispherical Shells   │     │
│               │                                       │  - 2D Cylindrical Rings   │     │
│               │                                       └─────────────┬─────────────┘     │
│               ▼                                                     ▼                   │
│ ┌─────────────────────────────────────────────────────────────────────────────────┐     │
│ │                              OUTPUTS & DIAGNOSTICS                              │     │
│ │   Single-Event: depths.txt, defect_profile.txt, cluster_distribution.txt        │     │
│ │   Cumulative: cumulative_dose_evolution.txt, cumulative_planar_dpa.txt,         │     │
│ │               cumulative_cluster_spectrum.txt, cumulative_defect_registry.txt,  │     │
│ │               cumulative_surface_heightfield.{txt,vtk},                         │     │
│ │               cumulative_amorphous_{depth.txt,field.vtk},                       │     │
│ │               cumulative_ovito_defects.txt (local_fa, {311}, IMPLANTED)         │     │
│ └─────────────────────────────────────────────────────────────────────────────────┘     │
└─────────────────────────────────────────────────────────────────────────────────────────┘
```

---

## 1. Application Entrypoint

### [`src/main.cpp`](src/main.cpp) (631 lines)

The central command-line interface (CLI) driver for the native C++ executable (`build/Release/bca_simulator.exe`). Supports dual argument parsing: legacy positional mode and complete pure-keyword mode (covering 100% of positional parameters without accidentally triggering `user_overrode_num_ions`).

- **Positional Argument Parser (Lines 104–158):**
  Guarded by `is_positional` (stops at first keyword flag starting with `-` that is not a negative number):
  
  - `argv[1–5]`: Incident energy ($E$, keV), target mode (0=amorphous, 1=crystalline), incident angle ($\theta^\circ$), ion count ($N$), trajectory recording toggle (0/1).
  - `argv[6–9]`: Target parameters ($Z$, mass $M$, mass density $\rho$, lattice constant $a_0$).
  - `argv[10–15]`: Planar emission toggle, surface normal $(h, k, l)$, azimuthal angle ($\phi^\circ$), emission window length.
  - `argv[16–18]`: Point emission source coordinates $(x_0, y_0, z_0)$.
  - `argv[19–21]`: Custom $E_{d,\min}$, Arc-dpa exponent $b_{arc}$, asymptotic constant $c_{arc}$.
  - `argv[22]`: Inelastic electronic stopping toggle (`enable_electronic_stopping`, 0/1).
  - `argv[23–26]`: Morphology parameters: `overlap_defect_scalar` (0.25), `kv` (0.58), `ki` (0.0 global baseline / 0.0050 for BCC Fe), `b` (0.11).
  - `argv[27–28]`: Feature toggles: `enable_inter_subdomain_overlap` and `enable_intra_subdomain_overlap`.

- **Keyword Flag Parser (Lines 161–380):**
  
  - `--energy-kev <val>`, `--mode <0|1|amorph|cryst>`, `--angle <deg>`, `--azimuth <deg>`, `--record-traj` / `--no-record-traj`, `--max-traj <N>`: Full pure-keyword beam, lattice, trajectory, and recording controls (avoiding positional `pos[3]` override of `user_overrode_num_ions` in fluence-scheduled polycrystals).
  - `--target-z <Z>`, `--target-m <amu>`, `--target-rho <g/cm^3>`, `--target-a0 <A>`: Target atomic/lattice overrides (`--target-z` auto-fills omitted $M, \rho, a_0$ from `MaterialDatabase`).
  - `--planar-emission` / `--point-emission`, `--hkl <h,k,l>`, `--planar-length <A>`, `--point-origin <x,y,z>`: Source geometry & surface orientation frame flags.
  - `--ed-min <eV>`, `--b-arc <val>`, `--c-arc <val>`, `--elec-stop <0|1>` (`--no-elec-stop`), `--overlap-scalar <val>`, `--kv <val>`, `--b-scaler <val>`, `--inter-overlap <0|1>`, `--intra-overlap <0|1>`: Single/overlap baseline keyword equivalents.
  
  - `--cumulative`: Enables sequential high-dose cascade overlap mode.
  - `--flux <val>`: Sets macroscopic ion flux $\Phi$ ($\text{ions/cm}^2\text{/s}$); activates lateral PBC in the surface plane ($Y, Z$; depth $+X$ open) and auto-computes $\Delta t_{\text{event}} = 1 / (\Phi A)$ when `--delta-t` is not explicitly given.
  - `--dose-rate <val>`: Sets continuous damage rate $\dot{K}$ ($\text{dpa/s}$).
  - `--delta-t <val>`: Sets explicit inter-cascade interval $\Delta t_{\text{event}}$ (s); disables PBC unless coupled with `--flux`.
  - `--temp <val>`: Target temperature (Kelvin), governing thermal vibrations and inter-cascade diffusion.
  - `--ions <val>` / `--num-ions <val>`: Total sequential ion count (sets `user_overrode_num_ions = true`).
  - `--fluence <val>`: Target ion fluence $\Phi$ in $\text{ions/cm}^2$; automatically couples with finalized lateral BCA cross section $A_{\text{cm}^2}$ to determine `num_ions` (or implies seed box size $L_{\text{implied}}$ if explicit `--ions` is supplied with unscaled topology).
  - `--energy <val>`: Incident kinetic energy in keV (values $\ge 1000$ treated as eV directly).
  - `--control-box <Ly,Lz>`: Lateral control footprint dimensions in $\text{\AA}$ along $Y$ and $Z$ (e.g. `150,150`; sets `user_overrode_box = true`). Flags `--box-ly` and `--box-lz` configure individual axes (with legacy aliases `--box-lx` and `--box-ly`).
  - `--tally-mode <planar|hemisphere|cylindrical>`: Decoupled post-processing geometry mask.
  - `--tally-bin <val>`: Spatial bin resolution for post-simulation profiling ($\text{\AA}$).
  - `--evol-mode <0|1|2>`: Inter-cascade kinetics selector (0: athermal frozen, 1: fast SIA sink sweep, 2: coupled diffusion).
  - `--r-glide <val>` / `--delta-r-glide <val>`: Primary parameter setting direct crowdion glide distance $\Delta R_{\text{glide}}$ in $\text{\AA}$ (e.g. 6.05 for Fe, 15.05 for W, 0.0 default).
  - `--ki <val>`: Auxiliary/legacy dimensionless crowdion shell offset scaler $k_i$ (mapped automatically to $\Delta R_{\text{glide}}$).
  - `--vloop-111-ratio <val>` / `--in-cascade-111-vloop-ratio <val>`: Custom in-cascade $\frac{1}{2}\langle 111 \rangle$ vacancy loop branching fraction $f_{111}^V \in [0, 1]$ (default: `0.35` for Fe $Z=26$, `0.85` for other BCC metals).
  - `--vloop-beta0 <val>`: In-cascade vacancy loop collapse saturation efficiency $\beta_0$ (default: `0.30`).
  - `--vloop-min-size <int>`: Minimum core vacancy cluster size $S_{\min,\text{collapse}}$ for loop collapse (default: `28`).
  - `--sfe <val>`: Custom $\{111\}$ / HCP $I_1$ basal stacking fault energy $\gamma_{\text{SFE}}$ in $\text{mJ/m}^2$ (overrides database value for FCC/HCP targets, e.g. 20.0 for 316L, 45.0 for Cu, 150.0 for Ti, 166.0 for Al).
  - `--rho-fp <val>`: Custom Frenkel pair electrical resistivity $\rho_F$ in $\mu\Omega\cdot\text{cm/at}\%$ (`< 0` auto-loads element-specific Landolt–Börnstein value from `MaterialDatabase`).
  - `--fcc-vloop-beta0 <val>`: In-cascade FCC vacancy cluster collapse saturation efficiency $\beta_{\text{FCC}}$ (default: `0.55`).
  - `--fcc-vloop-min-size <int>`: Minimum core vacancy cluster size for FCC collapse (default: `10`, corresponding to $n=4$ SFT magic size).
  - `--hcp-vloop-beta0 <val>`, `--hcp-vloop-min-size <int>`, `--hcp-vloop-c-ratio <val>`: HCP in-cascade vacancy collapse saturation efficiency ($\beta_{\text{HCP}} = 0.40$), minimum core size (`18`), and optional `<c>`-component basal loop branch fraction override (`< 0` uses thermodynamic Boltzmann weighting).
  - `--poly-seed <path>`: Path to `.seed` file specifying grain center coordinates $\mathbf{s}_i$ and radii $r_i$ (weights $r_i^2$).
  - `--poly-euler <path>`: Path to `.euler` file specifying Bunge $Z_1\text{-}X\text{-}Z_2$ crystallographic Euler angles $(\phi_1, \Phi, \phi_2)$.
  - `--poly-scale <val>`: Homothetic scaling factor applied to `.seed` dimensions/weights (negative values scale initial box lateral width $L_{y,0}$ directly to $|S_{\text{poly}}|\text{ \AA}$; default: `1.0`).
  - `--poly-tile-x <int>`: Duplicates the scaled `.seed`/`.euler` base microstructure $K$ independent times along depth `+X` (`box_size.x = K * base_Lx`, `K * N_0 <= 65,534` grains) so each depth layer evolves independent grain weights, dissolution gates, and GB patch inventories (default: `1`).
  - `--poly-tile-shuffle`: Deterministically permutes Euler orientations on layers $k_x \ge 1$ when `--poly-tile-x > 1`.
  - `--grain-size <val>`: Target mean grain diameter $d_g^{\text{target}}$ in $\text{\AA}$ for automatic homothetic rescaling ($\lambda = d_g^{\text{target}} / \bar{d}_g^{(0)}$).
  - `--auto-box-cap` / `--no-auto-box-cap`: Enables/disables energy-dependent lateral BCA box capping $L_{\text{cap}}(E_{\text{ion}}) = 200.0\,\max(0.02, E_{\text{ion}}/50\,\text{keV})^{0.40}\text{ \AA}$ (default: enabled).
  - `--box-cap-tol <val>` / `--box-snap-tol <val>`: Fractional snap tolerance $\varepsilon_{\text{snap}}$ for aligning lateral BCA box dimensions directly to the scaled `.seed` cell when near $L_{\text{cap}}$ (default: `0.10`).
  - `--gb-thickness <val>`: Grain boundary transition thickness $\delta_{\text{GB}}$ in $\text{\AA}$ (default: `5.0`).
  - `--gb-voxel <val>`: Adaptive virtual sampling step $\Delta_{\text{vox}}$ in $\text{\AA}$ for hint-pruned sparse patch registration (default: `1.5`; no 3D voxel array allocated).
  - `--gb-sat <val>`: Grain boundary excess defect saturation density $\rho_{\text{sat}}$ in $\text{atoms/\AA}^2$ (default: `0.10`).
  - `--gb-rebake <int>`: Fallback ceiling interval $K_{\text{rebake}}$ in cascade events for Phase 4B analytical rebaking (default: `50`; `<= 0` disables Phase 4B).
  - `--gb-rebake-disp <val>`: Primary Phase 4B displacement-trigger threshold $\Delta r_{\max} / a_0$ (default: `0.25`; `<= 0.0` disables displacement trigger and uses pure interval scheduling).
  - `--export-ovito` / `--no-export-ovito`: Enables/disables evolved microstructure (`.seed`/`.euler`), plane-projected GB patch table, and OVITO defect/cluster export upon simulation completion (default: enabled).
  - `--export-subdomains` / `--no-export-subdomains`: Enables/disables trajectory-matched per-subdomain spatial/yield export (`cumulative_subdomains.txt`) and `ThermalSpikeGrid` planar nuclear damage energy export (`cumulative_damage_depth.txt`) during cumulative simulations (default: disabled).
  - `--seed <uint32>`: Sets explicit RNG seed (`has_rng_seed = true`) driving `std::srand`, single-event LCG offsets, and `ITarget::set_rng_seed` epoch re-seeding for reproducible independent cascades at fixed incidence.
  - `--evo-interval <int>` / `--dump-evo-interval <int>`: Interval in cascade events for writing intermediate microstructure and OVITO snapshots to `evo_frames/step_<ion>/` (default: `0` = final state only).
  - `--gb-s-hagb <val>`: Random HAGB plateau thermodynamic scaling parameter $S_{\text{HAGB}} = (\gamma / E_{\text{FP}}^{\text{gb}})_{\text{plateau}}$ in $\text{nm}^{-2}$ (default: `6.50`).
  - `--gb-s-sigma3 <val>`: $\Sigma 3$ CSL boundary thermodynamic scaling parameter $S_{\Sigma 3}$ in $\text{nm}^{-2}$ (default: `0.15`).
  - `--gb-s-sigma11 <val>`: $\Sigma 11$ CSL boundary thermodynamic scaling parameter $S_{\Sigma 11}$ in $\text{nm}^{-2}$ (default: `2.50`).
  - `--gb-csl-prob <val>`: Static Phase-0 sampling probability $P_{\text{CSL}}$ for $\Sigma 3 / \Sigma 11$ cusp assignment at matching misorientation angles (default: `0.10`).
  - `--gb-eta15 <val>`: LAGB Read-Shockley anchoring factor $\eta_{15} = S(15^\circ) / S_{\text{HAGB}}$ at $\Delta\theta = 15^\circ$ (default: `0.80`).
  - `--gb-efp-ratio <val>`: Coupled formation energy softening ratio $\rho_E = E_{\text{FP}}^{\text{bulk}} / E_{\text{FP}}(15^\circ)$ (default: `1.60`).
  - `--gb-barrier <val>`: Offset distance barrier coefficient $\Delta_0$ in extra defect activation $\Delta N_{\text{GB}}^{\text{extra}}$ (default: `0.50`).
  - `--no-sputter-vacancies`: Disables near-surface vacancy injection for sputtered recoils (`enable_sputter_vacancies = false`).
  - `--no-surface-sink`: Disables free-surface ($x=0$) 1D loop image escape and 3D diffusion sink (`enable_surface_sink = false`; restores closed-wall front reflection).
  - `--no-ballistic-surface-escape`: Disables outward breakout of shallow acoustic-shell interstitial clusters across $x < 0$ (`enable_ballistic_surface_escape = false`).
  - `--no-implanted-tracking`: Disables isolated primary ion range/backscattering tracking (`track_implanted_ions = false`).
  - `--surface-image-a0 <val>`: Free-surface elastic image-force capture baseline in $a_0$ (default: `3.0`).
  - `--dynamic-surface` / `--no-dynamic-surface`: Enables/disables the opt-in 2D dynamic surface height field $h(v, w, t)$ (`enable_dynamic_surface`, default: `false`).
  - `--surface-grid <A>`, `--surface-sigma <A>`: Target lateral grid spacing (default: `5.0 Å`, rounded to nearest power-of-2 in `[16, 128]`) and volume-conserving periodic Gaussian deposition kernel width (default: `4.0 Å`; `0` = exact bilinear 4-cell splat).
  - `--surface-qs-ratio <val>`, `--surface-qs-ev <eV>`, `--surface-ballistic-smooth <A^2>`: Gjostein surface self-diffusion activation ratio $Q_s / E_{\text{coh}}$ (default: `0.38`) or explicit $Q_s$ override (default: `-1.0`), plus per-cascade energy-coupled Carter–Vishnyakov ballistic viscous smoothing $\nu_{\text{bal}}$ (default: `0.5 Å^2` at `1000 Å^2` ref, mildly scaled by near-surface `ThermalSpikeGrid` nuclear energy).
  - `--surface-funnel-radius <a0>`, `--surface-funnel-strength <val>`: Athermal downhill funneling lateral capture radius (default: `1.5 a0`; `0` disables) and height-bias weight (default: `1.25`) steering arriving adatoms/SIAs ($\Delta N < 0$) downhill into adjacent low-lying step hollows while conserving total volume.
  - `--surface-gb-groove <val>`, `--surface-diff-sputter <val>`: Polycrystal Mullins GB thermal grooving dihedral tangent slope $m_0$ (default: `0.16`; Read–Shockley weighted, `0` disables) and grain-orientation surface binding energy modulation $\delta_{\text{ori}}$ (default: `0.18`; `0` = isotropic $U_s$).
  - `--surface-bh-amp <val>`, `--surface-es-barrier <eV>`, `--surface-es-strength <val>`, `--surface-es-slope-sat <val>`: Oblique Bradley–Harper anisotropic curvature multiplier (default: `1.0`), Ehrlich–Schwoebel barrier $E_{\text{ES}}$ (`-1.0` = $0.04\,E_{\text{coh}}$), conserved ES mounding strength $c_{\text{ES}}$ (default: `0.06`, thermally quenched above $0.45\,T_m$ via $\exp(-(T/0.45\,T_m)^4)$), and saturation slope $s_0$ (default: `0.65`).
  - `--ion-z <Z>`, `--ion-m <amu>`: Incident projectile atomic number and mass (`< 0` defaults to self-ion `target->Z` / `target->M`, enabling heterologous implantation such as `B / As / Ar -> Si`).
  - `--srv-radius <a0>`, `--surface-binding-ev <eV>`, `--em-i <eV>`, `--em-v <eV>`, `--thermal-spike-eta-eph <val>`, `--ed-grid-file <path>`: Explicit overrides for SRV radius (defaults to $0.80\,a_0 \approx 4.34\text{ \AA}$ in `DIAMOND`), surface binding energy $U_s$, SIA/vacancy migration barriers, thermal-spike electron-phonon coupling $\eta_{e\text{-ph}}$ ($0.60$ for Si vs. $0.92$ metals), and external 121-point $T_d$ displacement threshold table hot-swap.
  - `--enable-amorphization` / `--no-amorphization`, `--am-voxel-a0 <val>`, `--am-crit-ev-a3 <val>`, `--am-het-gain <val>`, `--am-rec-emin <eV>`, `--am-rec-epocket <eV>`, `--am-swelling-strain <val>`, `--am-rad-visc-eta-flux <val>`: Phase 2–3B covalent semiconductor 3D `AmorphizationField` & Orchard radiation-enhanced viscous flow controls (voxel edge $1.0\,a_0$, $E_{\text{am}}^{\text{crit}} = 0.55\text{ eV/\AA}^3$, $\gamma_{\text{het}} = 1.5$, graded recovery $0.85 \to 1.60\text{ eV}$, swelling strain $\varepsilon_{\text{am}} = 0.018$, $\eta_{\text{rad}}\dot{\Phi} = 10^{23}\text{ Pa}\cdot\text{ions/cm}^2$).
  - `--or-alpha <val>`, `--elec-local-weight <val>`, `--elec-z1-scale <val>`: Phase 3C electronic stopping controls exposing Oen–Robinson exponent $\alpha_{\text{OR}}$ (`0.30`), local/non-local partition weight $w_{\text{loc}}$ (`0.50`), and $Z_1$ stopping multiplier (`< 0` auto-applies calibrated Si $Z_1$ oscillation table for $Z_2 = 14$ while preserving exact `1.0` for all metals).

- **Execution Dispatch (Lines 382–436):**
  
  - Instantiates `PolycrystallineTarget` (when `--poly-seed` and `--poly-euler` are set), `CrystallineTarget`, or `AmorphousTarget`, resolves `config.resolve_poly_box_and_dose_schedule(seed_box.y, seed_box.z)` (aligning/capping lateral BCA box dimensions, `tally_plane_area`, `planar_emission_length`, `num_ions`, and `delta_t_event_s`), and updates default `max_trajectories = num_ions` when `--record-traj` is enabled without `--max-traj`.
  - If `config.cumulative_mode == true`: Instantiates `PersistentDefectRegistry(6.0, config.target_a0)` and executes `engine.run_cumulative(registry)`.
  - Otherwise: Executes multithreaded single-event baseline `engine.run()` and writes `depths.txt`.

---

## 2. Core Foundation Layer (`src/core/`)

### [`src/core/Vector3D.hpp`](src/core/Vector3D.hpp) (33 lines)

High-performance 3D spatial vector implementation with inline operator overloads (`+`, `-`, `*`, `/`, `+=`, `*=`), Euclidean norms (`length()`, `length_squared()`), zero-safe normalization (`normalized()`), scalar dot product (`dot()`), and cross product (`cross()`).

### [`src/core/Particle.hpp`](src/core/Particle.hpp) (20 lines)

State record representing an active projectile, primary knock-on atom (PKA), or secondary recoil cascade particle. Tracks atomic number $Z$, mass $M$, kinetic energy $E$, 3D position vector `pos`, direction unit vector `dir`, initial crystal lattice birth coordinate `origin_pos` (used for sputter vacancy injection), active status, `is_primary` flag, unique `id`, and `parent_id` for genealogical tree traversal.

### [`src/core/SimulationConfig.hpp`](src/core/SimulationConfig.hpp) (203 lines)

Global runtime parameter container holding physical constants, numerical switches, and irradiation settings:

- **Ballistic & Projectile Parameters:** `incident_energy`, `ion_Z` (`-1` = self-ion), `ion_M` (`-1.0` = auto from `MaterialDatabase(ion_Z)`), `incident_angle_deg`, `azimuth_angle_deg`, `num_ions`, `E_d`, `E_c`, `temperature_K`, `hot_cross_section_factor`.
- **Target Geometry:** `use_crystalline_target`, `channeling_direction`, `surface_h/k/l`, `target_a0`, `planar_emission`, `planar_emission_length`, `point_emission_x/y/z`.
- **Arc-dpa Models:** `b_arcdpa`, `c_arcdpa`, `custom_ed_min`.
- **Morphology Constants:** `overlap_defect_scalar` (0.25 inter-subdomain overlap scalar), `intra_overlap_scalar` (18.0 calibrated dimensionless supercritical intra-subdomain overlap scalar $\beta_{\text{intra}}$; scales with `overlap_defect_scalar / 0.25` unless explicitly overridden via `--intra-scalar`), `intra_loop_sweep_eta` (bisecting-plane giant loop sweep fraction $\eta_{\text{loop}} = 0.25$), `intra_mu_gate_power` (supercritical soft-gate exponent $p = 2.50$), `auto_r_glide` (`--auto-r-glide`), `kv` (0.58), `delta_R_glide` (primary ballistic crowdion glide distance in $\text{\AA}$; defines the characteristic mode $x_0(1)$ in the shifted log-normal radial distribution; 0.0 global default, 6.05 for Fe, 15.05 for W), `ki` (auxiliary dimensionless scaler), `delta_R_glide_set` (override boolean), `b` (0.11), `enable_inter_subdomain_overlap`, `enable_intra_subdomain_overlap`.
- **Cumulative Damage & Overlap:**
  - `cumulative_mode`: Master toggle for persistent sequential damage.
  - `flux_defined`, `flux_ions_cm2_s`, `dose_rate_dpa_s`: Macroscopic beam flux inputs.
  - `fluence_defined`, `fluence_ions_cm2`: Target irradiation fluence ($\text{ions/cm}^2$) for coupled shot count or implied box sizing.
  - `explicit_delta_t`, `delta_t_event_s`: Explicit time interval between successive ions.
  - `control_length_x`, `control_length_y`: Lateral control footprint dimensions $L_y \times L_z$ ($\text{\AA}^2$; mapped along lateral axes $Y$ and $Z$, with depth $+X$ open).
  - `temporal_evolution_mode`: Mode 0 (athermal), Mode 1 (SIA sweep), Mode 2 (coupled diffusion).
  - `srv_radius_a0`: Athermal spontaneous recombination radius in units of $a_0$ (default: 3.0).
  - `bygga_cutoff_a`: Universal Byggmästar overlap saturation constant (0.75).
- **Open-Surface Exchange, Dynamic Surface Height Field & Isolated Implanted Ledger:**
  - `enable_sputter_vacancies` (`true`), `enable_surface_sink` (`true`), `enable_ballistic_surface_escape` (`true`), `track_implanted_ions` (`true`), `surface_image_capture_a0` (`3.0` $a_0$ free-surface elastic image capture standoff baseline).
  - `enable_dynamic_surface` (`false` opt-in), `surface_grid_spacing_A` (`5.0`), `surface_splat_sigma_A` (`4.0`), `surface_diff_q_ratio` (`0.38`), `surface_diff_q_eV` (`-1.0`), `surface_ballistic_smooth_A2` (`0.5`), `surface_sputter_monolayer_a0` (`1.5`).
- **Decoupled Post-Processing:** `tally_mode` (`"planar"`, `"hemisphere"`, `"cylindrical"`), `tally_bin_size` ($\text{\AA}$), `tally_plane_area` ($\text{\AA}^2$).
- **Polycrystalline, Homothetic Scaling & Box-Capping Mechanics (Phases 0 – 4B):**
  - `enable_polycrystal`: Master toggle for polycrystalline target geometry.
  - `poly_seed_file`, `poly_euler_file`: Input geometry and crystallographic orientation file paths.
  - `poly_scale_factor` (1.0), `target_grain_size_A` (-1.0): Homothetic scaling multiplier and target mean grain diameter $d_g^{\text{target}}$ ($\text{\AA}$).
  - `auto_box_cap` (`true`), `box_cap_snap_tol` (0.10): Enables energy-dependent RVE lateral box capping with $\pm 10\%$ fractional snap tolerance to `.seed` dimensions.
  - `user_overrode_box` (`false`), `user_overrode_num_ions` (`false`): CLI override tracking preserving explicit user `--control-box`/`--box-*` or `--ions` parameters.
  - `gb_thickness_A` (5.0 $\text{\AA}$): Grain boundary physical transition width $\delta_{\text{GB}}$.
  - `gb_voxel_size_A` (1.5 $\text{\AA}$): Adaptive virtual sampling baseline step $\Delta_{\text{vox}}$ for sparse patch registration (zero 3D voxel array allocated).
  - `gb_patch_size_A` (12.0 $\text{\AA}$): Mesoscale sparse facet patch baseline step $\Delta_{\text{patch}}$.
  - `gb_ed_scale` (0.50): Local displacement threshold reduction factor $\alpha_{Ed}^{\text{GB}}$ for disordered boundaries.
  - `gb_melt_factor` (0.75): Grain boundary pre-melting local enthalpy threshold reduction factor $\eta_{\text{melt}}$.
  - `gb_kapitza_alpha_perp` (0.45): Inter-grain cross-boundary Kapitza thermal resistance factor.
  - `gb_wetting_alpha_para` (1.50): Intra-boundary tangential thermal conductivity enhancement factor.
  - `gb_sat_density_A2` (0.10 $\text{atoms/\AA}^2$): Interfacial excess defect saturation areal density $\rho_{\text{sat}}$.
  - `gb_rebake_interval` (50): Fallback ceiling interval $K_{\text{rebake}}$ (in cascade events since last rebake) for incremental analytical hyperplane and $64^3$ hint-grid rebaking (`<= 0` disables Phase 4B).
  - `gb_rebake_disp_a0` (0.25): Primary Phase 4B event-driven displacement threshold $\Delta r_{\max} / a_0$ (`<= 0.0` disables displacement trigger).
  - `grain_min_radius_A` (-1.0 default $\to 2.0 a_0$ via `get_grain_min_radius_A()`): Minimum physical grain dissolution radius $r_{\min,\text{grain}} = 2.0 a_0$ ($5.73\text{ \AA}$ for Fe, $6.33\text{ \AA}$ for W).
  - `gb_s_hagb_nm2` (6.50 $\text{nm}^{-2}$): Plateau thermodynamic scaling parameter for random high-angle boundaries $S_{\text{HAGB}} = (\gamma / E_{\text{FP}}^{\text{gb}})_{\text{plateau}}$.
  - `gb_s_sigma3_nm2` (0.15 $\text{nm}^{-2}$): Deep cusp thermodynamic scaling parameter $S_{\Sigma 3}$ for $\Sigma 3$ coherent twin boundaries.
  - `gb_s_sigma11_nm2` (2.50 $\text{nm}^{-2}$): Intermediate cusp thermodynamic scaling parameter $S_{\Sigma 11}$ for $\Sigma 11$ boundaries.
  - `gb_csl_prob` (0.10): Static Phase-0 deterministic hashing probability $P_{\text{CSL}}$ for $\Sigma 3 / \Sigma 11$ cusp assignment.
  - `gb_lagb_eta15` (0.80): LAGB Read-Shockley anchoring factor $\eta_{15} = S(15^\circ) / S_{\text{HAGB}}$.
  - `gb_efp_ratio` (1.60): Dislocation core formation energy ratio $\rho_E = E_{\text{FP}}^{\text{bulk}} / E_{\text{FP}}(15^\circ)$.
  - `gb_barrier_delta0` (0.50): Spatial offset distance barrier coefficient $\Delta_0$ in extra defect activation $\Delta N_{\text{GB}}^{\text{extra}}$.
- **Semiconductor Overrides, $d_{\text{NN}}$-Rescaled Interaction Radii & Phase 2 Amorphization Controls:**
  - Overrides: `srv_radius_set`, `custom_surface_binding_eV`, `custom_em_i_eV`, `custom_em_v_eV`, `custom_eta_eph`, `custom_ed_grid_file`.
  - Phase 2 `AmorphizationField` knobs: `enable_amorphization` (`true`), `am_voxel_a0` (`1.0`), `am_crit_eV_A3` (`0.55`), `am_het_gain` (`1.5`), `am_ibiec_kappa` (`0.45`), `am_ibiec_ea_eV` (`0.35`), `am_rec_emin_eV` (`0.85`), `am_rec_epocket_eV` (`1.60`), `am_rec_power` (`1.5`), `am_rec_nu0_s` (`1e13`), `am_sper_v0_A_s` (`3.1e16`), `am_sper_ea_eV` (`2.70`), `am_ingest_thresh` (`0.85`), `am_release_thresh` (`0.30`), `am_swelling_strain` (`0.018`).
  - Lattice-aware scale helpers (`get_effective_srv_radius_A`, `get_effective_cluster_connect_A`, `get_effective_iv_recomb_radius_A`, `get_effective_sputter_monolayer_A`, `get_effective_image_capture_A`, `get_effective_funnel_radius_A`, `get_effective_surface_binding_eV`, `get_effective_eta_eph`): automatically rescale `DIAMOND` radii onto $d_{\text{NN}} = \frac{\sqrt{3}}{4}a_0$ / $a_{\text{eff}} = 0.5\,a_0$ (preventing $8\times$ interaction-volume inflation in 8-atom diamond cells) while remaining bit-identical for BCC/FCC/HCP metals.
- **Analytical Box & Dose Schedule Helpers:**
  - `compute_energy_box_cap_A()`: Evaluates $L_{\text{cap}}(E) = 200.0\,\max(0.02, E/50{,}000\text{ eV})^{0.40}\text{ [\AA]}$.
  - `compute_implied_seed_box_size_A()`: Derives implied lateral dimension $L_{\text{implied}}$ from $(\Phi, N_{\text{ions}})$ or $(\phi, \Delta t_{\text{event}})$ when unscaled and un-overridden.
  - `compute_aligned_or_capped_box_dim(seed_dim_A)`: Snaps $L_{\text{BCA}}$ to `seed_dim_A` when $L_{\text{seed}} \le L_{\text{cap}}$ or within `box_cap_snap_tol` ($\pm 10\%$); otherwise caps at $L_{\text{cap}}$.
  - `resolve_poly_box_and_dose_schedule(seed_box_ly_A, seed_box_lz_A)`: Updates `control_length_x/y`, `tally_plane_area`, `planar_emission_length`, and finalized `num_ions` / `delta_t_event_s`.

### [`src/core/MaterialDatabase.hpp`](src/core/MaterialDatabase.hpp) & [`.cpp`](src/core/MaterialDatabase.cpp)

Built-in material parameters for **92 elements** ($Z=1$ to $92$), extended with an orthogonal electronic bonding classifier `BondingType::{METALLIC, COVALENT_SEMICONDUCTOR}`, explicit melting latent heat `latent_heat_eV` (`< 0` falls back to Richard's rule $1.15 k_B T_m$ for all metals; `0.520 eV/atom` for Si), thermal-spike electron-phonon coupling `eta_eph` (`0.92` metals; `0.60` Si), element-specific **`HeliumMaterialParams`** (`get_helium_params(Z)` covering `Si`, `W`, `Fe`, `Cu`, `Ni`, `Ti`, and universal metallic fallback: $E_m^{\text{He}}$, $D_0^{\text{He}}$, $E_{\text{sol}}^{\text{He}}$, $E_b(\text{HeV}_1)$, $\Delta E_{\text{curv}}$, $E_b(\text{He}_2)$, $E_b(\text{He}_k)$, $n_{\text{TM}}^{\text{bulk}}$, $n_{\text{TM}}^{\text{surf}}$, $n_{\text{TM}}^{\text{GB}}$, $E_{\text{seg}}^{\text{HAGB}}$, $\gamma_{\text{GB}}/\gamma_s$, $f_{\text{pipe}}$, $\sigma_{\text{frac}}$, low-energy $Z_1=2$ screening scale $\alpha_{\text{He}}(Z_2)$ and electronic stopping scale $k_e^{\text{He}}(Z_2)$), and anisotropic single-crystal **`ElasticConstantsGPa`** (`get_elastic_constants_GPa(Z)`: $C_{11}, C_{12}, C_{44}, C_{66}$, Zener anisotropy $A$, and easy-slip shear modulus $\mu_{\text{easy}}$, including HCP Ti prismatic-preferred $\mu_{\text{eff}} = \min(C_{44}, C_{66}) = 35\text{ GPa}$). Provides $O(1)$ property queries for lattice types (`BCC`, `FCC`, `HCP`, `DIAMOND`, `AMORPHOUS`), atomic densities, threshold energies ($E_{d,\min}, E_{d,\text{avg}}, E_{d,\text{eff}}$), cohesive energies $E_{\text{coh}}$, speed of sound $C_s$, melting points $T_m$, Debye temperatures $\Theta_D$, decoupled migration barriers ($E_m$, $E_{m,\text{1D}}$, $E_m^v$), crowdion presets, stacking fault energies (`get_stacking_fault_energy_mJ_m2`, including $55\text{ mJ/m}^2$ for Si), monovacancy formation energies (`get_vacancy_formation_energy_eV`, $3.50\text{ eV}$ for Si), Frenkel pair resistivities (`get_frenkel_pair_resistivity_uohm_cm_per_atpct`), and unified lattice-aware geometry/elasticity helpers (`get_atomic_volume_A3`, `get_nearest_neighbor_A`, `get_coordination_number`, `get_effective_length_scale_A`, `get_shear_modulus_eV_A3`, `get_poisson_ratio`, `get_surface_energy_eV_A2`).

### [`src/core/EdTensor.hpp`](src/core/EdTensor.hpp) & [`.cpp`](src/core/EdTensor.cpp)

Calculates crystallographic directional threshold displacement energies $E_d(\hat{u})$ via `get_normalized_Ed(type, dir, sublattice_parity = 1)` for ballistic recoil displacement gating ($T_k > E_d(\hat{u})$) in `CascadeEngine::simulate_cascade()`:
- **BCC / FCC / HCP:** Irreducible stereographic folding into the standard $O_h$ $[100]\text{--}[110]\text{--}[111]$ triangle.
- **DIAMOND ($T_d$ Non-Centrosymmetric Double-Triangle):** Uses exact $T_d$ group chirality invariant $\sigma = \text{sgn}(d_x d_y d_z) \cdot \text{sublattice\_parity}$ to fold onto two 66-point (`121` unique points sharing the $[100]\text{--}[110]$ seam at $c=0$) barycentric simplex-10 triangles (`g_diamond_pos`, `g_diamond_neg`), enforcing inversion duality $E_d^{\mathrm{B}}(\mathbf{d}) \equiv E_d^{\mathrm{A}}(-\mathbf{d})$, softer anti-bonding $-\langle 111\rangle$ versus back-bond $+\langle 111\rangle$ thresholds, and machine-precision seam continuity ($< 10^{-10}$). Supports runtime hot-swap via `load_custom_diamond_grid(filepath)` / `clear_custom_diamond_grid()` (`--ed-grid-file`).

---

## 3. Physics Interaction Solvers (`src/physics/`)

- **[`ZBLPotential`](src/physics/ZBLPotential.hpp):** Evaluates classical Coulomb potential with the 4-exponential Ziegler-Biersack-Littmark universal screening function and universal screening length $a_U$.
- **`Scattering`:** Solves classical two-body scattering in the Center-of-Mass frame using Biersack's analytic **MAGIC** approximation. Provides `collision_kinematics()` computing transferred nuclear energy $T$, Center-of-Mass scattering angle $\theta_{\text{cm}}$, distance of closest approach $r_{\min}$, and classical collision time-integral shift $\tau = \sqrt{\max(0, r_{\min}^2 - b^2)} \sin(\theta_{\text{cm}}/2)$ (Robinson & Torrens, 1974), alongside Rodrigues deflection rotation.
- **[`ElectronicStopping`](src/physics/ElectronicStopping.hpp):** Dual-channel electronic energy dissipation combining:
  - Non-local path friction via Biersack-Varelas harmonic interpolation ($S_e^{-1} = S_{\text{LS}}^{-1} + S_{\text{BB}}^{-1}$) between low-energy Lindhard-Scharff ($S_{\text{LS}} \propto \sqrt{E}$) and high-energy relativistic Bethe-Bloch ($S_{\text{BB}}$), governed by a smooth low-energy plasmon cutoff at $E_{\text{th},e} = 5.0\text{ eV}$ ($\tanh^2((E - E_{\text{th},e})/5.0)$).
  - Local impact-parameter-dependent electronic stopping via the Oen-Robinson model:

    $$
    \Delta E_{e,\text{loc}}(E, r_{\min}) = w_{\text{loc}} \frac{0.045 \alpha^2}{2\pi a_U^2} S_e(E) \exp\left(-\frac{\alpha r_{\min}}{a_U}\right)
    $$

    equipartitioned with non-local path friction ($w_{\text{nonloc}} = 0.5, w_{\text{loc}} = 0.5$).

---

## 4. Target Lattice Environment Models (`src/target/`)

- **`ITarget`:** Abstract interface defining collision contracts with support for simultaneous multi-body collision encounters via `CollisionPartner` (`{dx, b, phi, atom_pos, is_empty_step, sublattice_parity}`), `get_collision_partners()`, `set_defect_registry()`, and `set_amorphization_field(const AmorphizationField*)`.
- **`AmorphousTarget`:** Models disordered media via stochastic mean free path $\lambda = (\rho_{\text{atomic}} \sigma_0)^{-1}$ and randomized impact parameters. Utilizes thread-safe `thread_local std::mt19937` generators to prevent OpenMP race conditions.
- **[`CrystallineTarget`](src/target/CrystallineTarget.hpp):** Projects trajectories across discrete 3D unit cells supporting:
  - **Dynamic Multi-Lattice Bases:** Parameterized unit cells for BCC (2 atoms), FCC (4 atoms), Diamond (8 atoms with alternating A/B `basis_parity` $\in \{+1,-1\}$ and $d_{\text{NN}} = \frac{\sqrt{3}}{4}a_0$), and HCP (4 atoms in orthorhombic cell $(a_0, \sqrt{3}a_0, c_0)$).
  - **Analytical Debye-Waller Thermal Vibrations:** Quantum + thermal 1D RMS amplitude $u_1$ computed from element Debye temperature $\Theta_D$ and atomic mass $M$ via numerical quadrature of the Debye function $\Phi(\Theta_D/T)$:

    $$
    u_1 = 12.0615 \sqrt{\frac{1}{M \Theta_D} \left(\frac{\Phi(\Theta_D/T)}{\Theta_D/T} + \frac{1}{4}\right)} \text{ \AA}
    $$

  - **Simultaneous Ring Collisions (MARLOWE):** Detects equidistant collision partners along channeling trajectories within axial ring tolerance $\Delta x - \Delta x_{\min} \le 0.05\text{ \AA}$, capturing symmetric channel forces without random azimuthal bias.
  - **Thread-Safe Determinism:** Deterministic `thread_local std::mt19937` generators eliminating data races in parallel single-cascade sweeps.
  - **Mutually Exclusive Amorphous Dechanneling (`set_amorphization_field`) & Damage-Aware Ballistic Dechanneling (`set_defect_registry`):** At Step 0 of `get_collision_partners()`, when `active_amorph_field != nullptr`, queries local amorphous fraction $f_a(\mathbf{r})$ and triggers randomized amorphous collision mechanics with probability $f_a$—returning immediately (strictly mutually exclusive with crystal defect scattering to prevent double-dechanneling; on `PolycrystallineTarget`, queried in global coordinates before local-grain rotation). In crystalline regions, queries `PersistentDefectRegistry` with bond-scaled vacancy tolerance (`0.45 * d_nn_A` in Diamond so nearest-neighbor B-sites are never falsely erased), dislocation loop static strain superposition ($u_{\text{eff}} = \sqrt{u_{\text{thermal}}^2 + u_{\text{static}}^2}$), and off-lattice interstitial channel obstruction.

### [`src/target/PolycrystallineTarget.hpp`](src/target/PolycrystallineTarget.hpp) & [`.cpp`](src/target/PolycrystallineTarget.cpp)

Encapsulates polycrystalline aggregate geometry, local frame coordinate rotations, periodic depth tiling, and dual-layer boundary collision gating:

- **Local Frame Velocity, 3D Periodic Tiling & Coordinate Projection:** Wraps depth coordinates modulo unit-cell length $L_x$ via $k_x = \lfloor (x - x_0)/L_x \rfloor$ (`pos_in_cell`, `effective_seed_pos`) so high-energy cascades exceeding a single unit cell's depth seamlessly traverse periodic grain layers. Transforms projectile position $\mathbf{x}$ and trajectory velocity $\mathbf{v}$ into the local lattice frame of the containing grain $g$:

  $$
  \mathbf{x}_{\text{loc}} = \mathbf{R}_g^T (\mathbf{x}_{\text{cell}} - \mathbf{s}_{g,\text{PBC}}), \qquad \mathbf{v}_{\text{loc}} = \mathbf{R}_g^T \mathbf{v}
  $$

  Generated collision partners $\mathbf{x}_{\text{atom,loc}}$ are transformed back into sample coordinates via $\mathbf{x}_{\text{atom}} = \mathbf{s}_{g,\text{eff}} + \mathbf{R}_g \mathbf{x}_{\text{atom,loc}}$.
- **Double Boundary Exclusion Gate (Anti-Artifact Protection):** Eliminates unrelaxed boundary lattice overlap singularities ($b \to 0$ artificial multi-hundred-keV backscattering):
  1. *Domain Ownership Gate:* Evaluates analytical `topology.get_voxel_at(atom_pos_global)` ($64^3$ hint-grid + Laguerre hyperplane check); if the extrapolated lattice site falls outside the boundary into a neighboring grain territory, it is rejected as an unphysical virtual site.
  2. *GB Hard-Core Cutoff Gate:* When traversing an analytical boundary buffer zone (`is_gb_voxel == true`), enforces a minimum separation distance:

     $$
     \|\mathbf{x}_{\text{atom}} - \mathbf{x}_0\| \ge r_{\min}^{\text{GB}} = 0.65 d_{\text{NN}} \approx 1.61\text{ \AA} \quad (\text{BCC Fe})
     $$

     Rejecting overlapping pseudo-lattice sites and assigning a smooth minimum coasting step $dx_{\min} = 0.5 r_{\min}^{\text{GB}}$.
- **Phase 1B De-biasing Principle:** Grain boundary threshold reduction $E_d^{\text{GB}}(\hat{\mathbf{u}}_{\text{loc}}, \Delta\theta) = E_d(\hat{\mathbf{u}}_{\text{loc}}) [1 - 0.50 \sin(\frac{\pi}{2} \min(1, \Delta\theta / 15^\circ))]$ is strictly reserved for nuclear stopping, kinetic dissipation, and secondary recoil branching into `ThermalSpikeGrid`. Defect creation is explicitly bypassed in Phase 1B, eliminating double accounting with Phase 2B.

### [`src/target/PolyCrystalTopology.hpp`](src/target/PolyCrystalTopology.hpp) & [`.cpp`](src/target/PolyCrystalTopology.cpp)

Implements the **Voxel-Free Analytical Laguerre-Voronoi Engine**, homothetic scaling, and compact $64^3$ spatial acceleration topology (`0 MB` voxel array RAM):

- **Ingestion, Homothetic Scaling, Multilayer `+X` Tiling & Orientation Analysis (`load_from_files`):** Ingests `# box_start:`, `# box_end:`, and grain records `(x, y, z, r)` from `.seed`, along with Bunge $Z_1\text{-}X\text{-}Z_2$ Euler angles $(\phi_1, \Phi, \phi_2)$ from `.euler` (supporting 0-based, 1-based, and unsorted/non-sequential integer IDs by sorting ascending and re-indexing `0..N_g-1`). Applies homothetic multiplier $\lambda$ (`target_grain_size_A` $\to d_g^{\text{target}} / \bar{d}_g^{(0)}$, negative `scale_factor` $\to -S_{\text{poly}} / L_{y,0}$, or direct `scale_factor`) to box bounds, seed centers, radii, weights $w_i = r_i^2$, and $d_g$ while keeping $\delta_{\text{GB}} = 5.0\text{ \AA}$ invariant, then optionally tiles $K_x$ independent layers along `+X` (`--poly-tile-x`, `--poly-tile-shuffle`). Sizes `effective_patch_size` and lateral sampling `(ny, nz)` from transverse extent `(Ly, Lz)` (clamping 20-bit `coarse_cell` capacity `<= 1,048,575`), sizes anisotropic hint grid `(hint_nx, hint_ny, hint_nz)` proportionally (`hint_nx` up to `512`), and precomputes $3\times 3$ rotation matrices $\mathbf{R}_g$.
- **Analytical Hyperplane Precomputation & Anisotropic Spatial-Culled Hint Grid (`bake_voxel_grid`):** Stores zero dense 3D voxels (`std::vector<PolyVoxel>` removed). Uses 3D spatial seed bins and exact Laguerre power lower-bound pruning ($\min d_{\text{bin}}^2 - w_{\max,\text{bin}} \le \text{second\_pow}$) to build sorted `LaguerreNeighborPlane` half-spaces in $\mathcal{O}(N_g)$ time, lazily caches pairwise misorientations only for neighbor pairs (static across Phase 4B), computes `inradius_safe_A`, and populates the anisotropic `SeedHintCell` grid in parallel (`~1 MB` for cubic, up to `8 MB` for `8:1` deep multilayer stacks).
- **On-the-Fly Point Location (`find_owner_grain`, `get_voxel_at`):** Resolves queries in $\mathcal{O}(1)$ average time by returning cached `is_deep_interior` hint cells immediately or checking `inradius_safe_A` and walking up to 3 greedy adjacency hops across `neighbors` (with full-seed fallback), constructing the 12-byte `PolyVoxel` descriptor (`uint16_t grain_id` / `neighbor_grain_id`, `uint32_t patch_id` defaulting to `INVALID_PATCH_ID = 0xFFFFFFFFu`) purely on the fly.
- **Hint-Pruned Sparse Active Patch Registry (`build_sparse_patch_registry`):** Samples boundary-proximal points using adaptive step `eff_vox = max(voxel_size, max_dim / 200.0)` ($10\text{--}200$ points/axis) while skipping `is_deep_interior` hint cells, maps coarse patches using `effective_patch_size = max(patch_size, max_dim / 40.0)` to sequential **`uint32_t patch_id`** values (`MAX_ACTIVE_PATCHES = 0x7FFFFFFEu` $\approx 2.15 \times 10^9$ patches, eliminating the `65,534` `uint16_t` overflow/aliasing ceiling for $\ge 90\text{ nm}$ or high-grain domains without changing `AnalyticalPatchInfo` `48 B` x64 struct size; 64-bit `patch_map` keys pack `(min(g1, g2) << 36) | (max(g1, g2) << 20) | coarse_cell`, bounding `grain_id` to `65,535` grains (`0xFFFF` sentinel) and `coarse_cell` to 20 bits), and inserts midpoint fallback patches for any active Voronoi neighbor pair lacking a virtual sample.
- **Analytical Nearest GB Distance Query (`get_distance_to_nearest_gb`):** Evaluates exact perpendicular offset $d_{\text{offset}} = h_{ij} - \mathbf{u}\cdot\hat{\mathbf{n}}_{ij}$ to adjacent `LaguerreNeighborPlane`s among candidate grain neighbors, returning `NearestGBQueryResult` (`d_offset_A`, `uint32_t patch_id`, `facet_key`) in $\mathcal{O}(|\mathcal{N}(g)|)$ time.
- **Analytical Ray–Plane Interception (`trace_ray_for_gb`):** Wraps origin into primary unit cell and intersects $\mathbf{r}(t) = \mathbf{r}_0 + t\,\hat{\mathbf{b}}$ analytically against all `LaguerreNeighborPlane`s of `initial_grain` ($\mathcal{O}(|\mathcal{N}(g)|)$ dot products, replacing 3D-DDA stepping), returning hit distance $r_{\text{hit}}$, neighbor grain ID, and target `uint32_t patch_id`.
- **Incremental Analytical Hyperplane Rebaking (`incremental_active_shells_rebake`):** Invokes `bake_voxel_grid()` to refresh analytical half-space planes and the $64^3$ `seed_hint_grid` under OpenMP (caching static pairwise `misorientation_cache` once at Phase 0 so subsequent rebakes avoid $\mathcal{O}(N_g^2)$ symmetry recomputation; $\sim 38\text{ ms}$ on 104 grains, $\sim 0.24\text{ s}$ on 413 grains), preserves existing `uint32_t patch_id` indices, and appends midpoint patches for newly touching active grain pairs (up to `MAX_ACTIVE_PATCHES`).

### [`src/target/GrainBoundaryStateRegistry.hpp`](src/target/GrainBoundaryStateRegistry.hpp) & [`.cpp`](src/target/GrainBoundaryStateRegistry.cpp)

Hierarchical two-level mesoscopic grain boundary state machine ($\mathcal{O}(N_{\text{patches}})$ initialization via `initialize_from_topology()` and `sync_new_patches()` directly from `AnalyticalPatchInfo`, zero voxel scans):

- **State Hierarchy:**
  - *Facet Level:* Keyed by unordered grain pair `(min(g1, g2), max(g1, g2))`, tracking facet area $A_{\text{facet}}$, misorientation angle $\Delta\theta$, CSL index `csl_sigma`, `std::vector<uint32_t> patch_ids`, thermodynamic scaling parameters (`s_gb_nm2`, `s_gb_A2`), and cumulative net atom exchange $\Delta N_{i \to j}$.
  - *Patch Level:* Compact vector `patches` (`GBPatchState` with `uint32_t patch_id`, `80 B` on x64) tracking $(N_I^{\text{abs}}, N_V^{\text{abs}})$, centroid coordinates, area $A_{\text{patch}}$, dynamic sink efficiency $\eta_{\text{sink}} = \max(0, 1 - (|\rho_{\text{excess}}| / \rho_{\text{sat}})^2)$, species-signed sink efficiency `get_sink_efficiency_for_species(is_interstitial, rho_sat)` (yielding $\eta = 1.0$ whenever incoming defects have opposite sign to boundary excess so they self-heal the interface), and patch thermodynamic scaling parameters (`s_gb_nm2`, `s_gb_A2`).
- **Probabilistic CSL Tagging (`determine_csl_sigma`):** At Phase-0 initialization, deterministically samples facets matching $\Sigma 3$ ($60.0^\circ, 70.5^\circ, 109.5^\circ \pm 2^\circ$) and $\Sigma 11$ ($50.5^\circ, 129.5^\circ \pm 2^\circ$) using MurmurHash3/SplitMix32 on `facet_key` with probability $P_{\text{CSL}} = 0.10$.
- **Four-Regime Thermodynamic Scaling Model (`evaluate_thermodynamic_scaling_nm2`):**
  - *Regime I ($\Sigma 3 / \Sigma 11$ Cusps):* Collapses $S_{\Sigma 3} = 0.15\text{ nm}^{-2}$ and $S_{\Sigma 11} = 2.50\text{ nm}^{-2}$.
  - *Regime II (LAGB, $\Delta\theta \le 15^\circ$):* Read-Shockley coupled softening $S_{\text{RS}}(\Delta\theta) = (\eta_{15} S_{\text{HAGB}}) \frac{u(1 - \ln u)}{\rho_E - (\rho_E - 1)u}$ with $u = \Delta\theta / 15^\circ$, left-derivative matched at $15^{\circ -}$ ($S'(15^{\circ -}) = 0.208\text{ nm}^{-2}/\text{deg}$).
  - *Regime III (Transition, $15^\circ < \Delta\theta < 30^\circ$):* Fritsch-Carlson monotonic cubic Hermite interpolation smoothly bridging $S(15^\circ) = 5.20\text{ nm}^{-2}$ to $S(30^\circ) = 6.50\text{ nm}^{-2}$ with $C^1$ derivative continuity and zero overshoot.
  - *Regime IV (General HAGB, $\Delta\theta \ge 30^\circ$):* Constant plateau $S_{\text{HAGB}} = 6.50\text{ nm}^{-2} = 0.0650\text{ \AA}^{-2}$.
- **Intra-Interface Self-Healing:** Co-located opposite-type defects recombine instantly ($I + V \to 0$) upon absorption, preserving net excess density $\rho_{\text{excess}} = (N_I^{\text{abs}} - N_V^{\text{abs}}) / A_{\text{patch}}$.
- **In-Facet 2D Homogenization (`homogenize_facets`):** Rapid 2D diffusion ($D_{\text{GB}} \gg D_{\text{bulk}}$) relaxes patch defect density toward the facet mean via largest-remainder integer redistribution.
- **Thermally Activated Loop Emission (`emit_loops_bai`):** Evaluates the Bai et al. (*Science* 327, 1631, 2010) mechanism using the element's Debye attempt frequency $\nu_0 = k_B \Theta_D / h$: when $\rho_{\text{excess}} > 0.05\text{ atoms/\AA}^2$, thermally emits glissile SIA loops ($S \in [4, 7]$) with crystal-aligned Burgers vectors ($\frac{1}{2}\langle 111 \rangle$ in BCC, $\frac{1}{2}\langle 110 \rangle$ in FCC, $\frac{1}{3}\langle 11\bar{2}0 \rangle$ in HCP rotated by $\mathbf{R}_g$) into neighbor grains at rate $\Gamma_{\text{emit}} = \nu_0 \exp(-E_{\text{emit}} / k_B T)$ ($E_{\text{emit}} = 0.35\text{ eV}$).
- **Laguerre Weight Migration & Grain Dissolution Gate (`calculate_weight_perturbations` & `apply_weight_perturbations`):**
  - Surface-integral volume conservation across active grains/facets: $\Delta V_i = \Omega_0 \sum_{j \in \mathcal{N}(i)} \Delta N_{j \to i}$ (strictly satisfying $\sum_{i \in \text{active}} \Delta V_i \equiv 0.0$, with crystal-structure-dispatched $\Omega_0 = a_0^3/2$ for BCC, $a_0^3/4$ for FCC, and $\frac{\sqrt{3}}{4} a_0^2 c_0$ for HCP via `registry.get_atomic_volume_A3()`), with `GBFacetState::applied_atoms_transferred_i_to_j` tracking cumulative already-applied facet transfers so per-ion checks and repeated Phase 4B cycles only integrate incremental deltas without double counting.
  - Regularized equivalent radius increment & clamped displacement: $\Delta(r_i^2) = M_{\text{GB}} \frac{\Delta V_i}{2\pi \max(r_i, a_0)}$ and $\Delta r_{\max} = \max_{i \in \text{active}} |\sqrt{\max(0, r_i^2 + \Delta(r_i^2))} - r_i|$, preventing zero-division divergence or negative-radicand `NaN` as $r_i \to 0$.
  - Grain Dissolution Gate: when $(r_i^2)_{\text{new}} \le (r_{\min,\text{grain}})^2 = (2 a_0)^2$, marks `is_active = false`, zeroes dead-facet transfer baselines, and transfers residual absorbed defects to active neighbor patches (synchronizing the recipient facet's `applied_atoms_transferred_i_to_j`) with zero atom leakage.
- **Global Mass Conservation Ledger Audit (`assert_mass_conservation`):** Verifies the open-surface displacement conservation identity across all cascade, sink, surface-exchange, and rebake events (with optional default-zero surface exchange arguments preserving legacy closed-domain unit tests):

  $$
  \left(N_V^{\text{registry}} + \sum_{p \in \text{Patches}} N_V^{\text{abs}}(p)\right) - \left(N_I^{\text{registry}} + \sum_{p \in \text{Patches}} N_I^{\text{abs}}(p)\right) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}
  $$

### [`src/target/PersistentDefectRegistry.hpp`](src/target/PersistentDefectRegistry.hpp) & [`.cpp`](src/target/PersistentDefectRegistry.cpp)

Sparse, unbounded 3D spatial defect registry tracking accumulated damage across sequential cascades:

- **`PersistentDefect`:** Struct tracking defect `id`, `type` (`VACANCY`, `INTERSTITIAL`), coordinate `pos` in continuous $\mathbb{R}^3$, `cluster_id`, `creation_dpa`, and boolean `active`.
- **`PersistentCluster`:** Struct tracking cluster `id`, `type`, defect count `size`, center-of-mass `centroid`, radius $r_d$, crystallographic Burgers vector $\vec{b}$, `is_loop` (distinguishing 2D planar dislocation loops from 3D spherical voids), `is_glissile` flag, `in_cascade_evaluated` flag, `is_sft` (3D stacking fault tetrahedron), `is_faulted` (Frank sessile faulted loop), `is_rod_311`, `rod_axis`, `rod_length_A` (Silicon Takeda `{311}` 1D `<110>` rod-like defect geometry), and list of constituent defect IDs.
- **`ImplantedIonRecord` & Open-Surface Exchange Ledger:** Tracks stopped primary ions (`ion_index`, `Z`, `M`, `pos`, `depth_A`, `final_E_eV`) in `implanted_records` strictly isolated from `voxel_map` and host $V/I$ defect reaction pools, alongside 64-bit counters `sputtered_atoms`, `surface_absorbed_interstitials`, `surface_absorbed_vacancies`, `implanted_ions`, and `backscattered_ions`. Enforces open-surface host conservation via `assert_open_surface_mass_conservation(gb_v_abs, gb_i_abs, am_v_abs, am_i_abs)` (`(V_bulk + V_GB + V_am) - (I_bulk + I_GB + I_am) == N_sputtered + N_I_surf - N_V_surf`).
- **Crystallographic Burgers Vector & Morphology Assignment:** Dispatched by crystal lattice structure:
  - *BCC Targets:* SIA clusters ($S \ge 4$) form 2D prismatic loops (`is_loop = true`) assigned one of 4 crystallographic $\frac{1}{2}\langle 111 \rangle$ Burgers vector variants, with $\sim 15\%$ probability of sessile $a_0\langle 100 \rangle$ variants for large clusters ($S \ge 15$). Vacancy clusters default to 3D spherical voids (`is_loop = false`, $r_v = (3 S_V \Omega_0 / 4\pi)^{1/3}$) until collapsed via Stage 1 in-cascade shock collapse or Stage 2 thermally activated void-to-loop collapse into 2D prismatic loops (`is_loop = true`, $R_L = \sqrt{S_V \Omega_0 / (\pi |\vec{b}|)}$). All $\frac{1}{2}\langle 111 \rangle$ loops (both SIA and vacancy) with $4 \le S \le 150$ are tagged `is_glissile = true`.
  - *FCC Targets:* SIA clusters ($S \ge 4$) partition dynamically via intrinsic stacking fault energy $\gamma_{\text{SFE}}$: probability $P_{\text{glissile}}(\text{SIA}) = \text{clamp}((\gamma_{\text{SFE}} - 20)/150, 0.10, 0.85)$ of forming glissile perfect $\frac{1}{2}\langle 110 \rangle$ prismatic loops (6 variants) versus sessile faulted $\frac{1}{3}\langle 111 \rangle$ Frank loops (4 variants, `is_faulted = true`). Vacancy clusters ($S_V \ge 10$) collapse in-cascade into either 3D SFTs (`is_sft = true`, circumradius $r_{\text{SFT}} = \frac{\sqrt{6}}{8} a_0 \sqrt{S_V}$), sessile Frank loops, or glissile perfect loops via per-defect excess energy Boltzmann weighting ($T_{\text{eff}} = 2500\text{ K}$).
  - *HCP Targets (`set_c0`, $\Omega_{\text{HCP}} = \frac{\sqrt{3}}{4} a_0^2 c_0$):* SIA clusters ($S \ge 4$) form glissile `<a>`-type $\frac{1}{3}\langle 11\bar{2}0 \rangle$ prismatic loops (3 basal variants, $|b_z| \le 0.25 c_0$, `is_faulted = false`). Vacancy clusters ($S_V \ge 18$) collapse in-cascade or thermally into either glissile `<a>` prismatic loops or sessile faulted `<c>`-component basal loops ($\frac{1}{6}\langle 20\bar{2}3 \rangle$, 6 variants, $|b_z| > 0.25 c_0$, `is_faulted = true`).
  - *DIAMOND Targets ($\Omega_{\text{DIAMOND}} = a_0^3 / 8$):* Interstitial clusters in $8 \le S_I < 100$ form sessile **Takeda `{311}` 1D rod-like defects** (`is_rod_311 = true`, $\vec{b}_{\{311\}} = 0.042\,a_0\langle 116\rangle$, $|\vec{b}| \approx 1.406\text{ \AA}$, orthogonal $\langle 110\rangle$ `rod_axis`, ribbon length $L_{\text{rod}} = S_I\Omega/(|\vec{b}|W_{\text{rod}})$ with prolate-spheroid capture radius), which thermally unfault during high-$T$ EOR annealing (`run_thermal_void_collapse`) or above $S_I \ge 100$ into sessile `{111}` $\frac{1}{3}\langle 111\rangle$ Frank or $\frac{1}{2}\langle 110\rangle$ perfect loops (`is_glissile = false` for all covalent semiconductor clusters); `dissolve_lone_monomer_clusters()` cleans up size-1 remnants after amorphous ingestion or surface sweeps.
- **`VoxelKey` & `VoxelKeyHash`:** 64-bit spatial hashing partitioning space into cubic voxels (size $2 a_0 \approx 6.0\text{ \AA}$) for $O(1)$ spatial range queries.
- **`translate_cluster()`, `emit_defects_from_cluster()`, `sweep_defects_above_surface()` & `compute_active_damage_depth_A()`:** `translate_cluster` updates defect coordinates and voxel hashes during 1D glide; `emit_defects_from_cluster` detaches thermally evaporated vacancies onto a $R_c + a_0$ Fibonacci shell with zero defect deletion/creation ($\Delta V_{\text{bulk}} \equiv 0$); `sweep_defects_above_surface(depth_below_surface_fn)` removes any active bulk defect uncovered into vacuum ($u < h(v,w)$) by a receding dynamic surface, dissolves/shrinks touched clusters, and credits `surface_absorbed_vacancies`/`surface_absorbed_interstitials` (returning `SurfaceSweepResult` positions so exact host conservation and integral surface volume balance hold simultaneously); `compute_active_damage_depth_A` evaluates the robust 98th-percentile active vacancy depth $D_{98,V} + 2 a_0$ in $O(N)$ (`std::nth_element`) for dynamic kinetic volume sizing.
- **`apply_athermal_recombination()`:** Executes **two-way symmetrical athermal spontaneous recombination**:
  - $I_{\text{new}} + V_{\text{old}} \to 0$ (new interstitials searching for pre-existing vacancies within $r_v$).
  - $V_{\text{new}} + I_{\text{old}} \to 0$ (new vacancies searching for pre-existing interstitials within $r_v$).
  - Enforces exact mass neutrality and reproduces the Schilling-Nakagawa athermal saturation law.
- **Cluster Graph Maintenance:** `create_cluster()`, `shrink_cluster()`, `absorb_into_cluster()`, `recompute_cluster_geometry()`, and `perform_cluster_analysis()` (BFS connectivity graph clustering).
- **Serialization & OVITO Export:** `export_to_file()` and backward-compatible `import_from_file()` persist `DEFECTS`, `CLUSTERS`, trailing `LEDGER` surface/beam counters, and `IMPLANTED` records; `export_ovito_defect_table(filename, topology, depth_axis, amorph_field)` embeds `sputtered`, `surf_I`, `surf_V`, `implanted`, `backscattered`, and `has_amorph` in the leading `META` header and backward-compatibly appends per-defect `local_fa` (sampled via `AmorphizationField::get_fraction_trilinear`), per-cluster `{311}` attributes (`is_rod_311`, `rx`, `ry`, `rz`, `rod_length_A`, `local_fa`), and an `IMPLANTED` dopant section for decoupled visualization filtering.

### [`src/target/AmorphizationField.hpp`](src/target/AmorphizationField.hpp) & [`.cpp`](src/target/AmorphizationField.cpp)

3D continuum-discrete amorphization state field for `COVALENT_SEMICONDUCTOR` targets (Phase 2 Silicon support), discretized on a fine $1\,a_0$ ($5.431\text{ \AA}$) lateral-periodic voxel grid with dynamic negative depth offset (`iu_min = -8` expandable upward) to track outward amorphous swelling caps ($h < 0$):
- **`AmorphVoxel` State & “+1” Net-Excess Ledger:** Each voxel stores amorphous fraction $f_a \in [0, 1]$, per-cascade nuclear deposition density `e_nuc_step`, and exact integer ingested host counters `(abs_V, abs_I)` whose net difference `abs_I - abs_V` tracks the end-of-range (EOR) `"+1"` interstitial excess.
- **Step A (`deposit_nuclear_energy`, `apply_cascade_damage_and_ibiec`):** Accumulates cascade nuclear energy density $\varepsilon_{\text{nuc}}$ (`eV/Å³`), drives damage-assisted heterogeneous amorphization $\Delta f_a^+ = (1 - f_a)(1 + \gamma_{\text{het}} f_a)(\varepsilon_{\text{nuc}} / E_{\text{am}}^{\text{crit}})$ competing against prompt interfacial IBIEC at c-Si/a-Si voxels, and writes exact swelling volume $\Delta V_{\text{swell}} = -\varepsilon_{\text{am}}\,\Delta f_a\,V_{\text{vox}}$ to `SurfaceHeightField::deposit_volume_vw()`.
- **Level-Triggered Defect Ingestion (`ingest_defects_in_amorphous_voxels`):** Absorbs all active `PersistentDefectRegistry` defects residing inside voxels with $f_a \ge 0.85$ into `(abs_V, abs_I)`, dissolving lone monomers and guaranteeing zero duplicate point defects inside continuous a-Si.
- **Step B (`advance_thermal_recovery`):** Advances inter-cascade thermal recovery over $\Delta t_{\text{event}}$ via semi-implicit exponential sub-stepping with disorder-graded barriers $E_{\text{rec}}(f_a) = 0.85 + 0.75\,(f_a / 0.85)^{1.5}\text{ eV}$ (reproducing flux-shifted $T_c(\dot{\Phi})$ across $330\text{–}500\text{ K}$) and planar c-Si/a-Si interfacial SPER ($v_0 = 3.1\times 10^{16}\text{ \AA/s}$, $E_{\text{SPER}} = 2.70\text{ eV}$); when a voxel recrystallizes below $f_a < 0.30$, reverses its swelling on `SurfaceHeightField` and releases exact net excess `abs_I - abs_V` interstitials (or vacancies if negative) back into `PersistentDefectRegistry`.
- **Bidirectional Surface-Erosion Sweep, Trilinear Sampling & 3D VTK Export (`sweep_voxels_above_surface`, `get_fraction_trilinear`, `export_depth_profile`, `export_3d_vtk_field`):** When sputter recession uncovers amorphous voxels above $u < h(v, w)$, zeroes $f_a$, credits `(abs_V, abs_I)` to the surface sink ledger, removes the voxel's prior swelling volume from `total_swelling_vol_A3`, and compensates $h(v, w)$ so both integer host conservation and extended surface volume balance $\iint h\,dA \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\Omega - V_{\text{am,swell}}$ hold to machine precision; exports 1D `cumulative_amorphous_depth.txt` and 3D `cumulative_amorphous_field.vtk` (`f_a`, `net_excess_I`, and `in_solid` scalars over cropped active depth `[iu_lo, iu_hi)` in `STRUCTURED_POINTS` for axis-aligned wafers or `STRUCTURED_GRID` for tilted crystal orientations).

---

## 5. Execution & Simulation Engine (`src/engine/`)

### [`src/engine/BoundaryManager.hpp`](src/engine/BoundaryManager.hpp) & [`.cpp`](src/engine/BoundaryManager.cpp)

Dispatches boundary conditions based on physical irradiation definitions:

- **Flux-Driven Mode (`config.flux_defined == true`):**
  - Lateral control area $A = L_y \times L_z$ ($\text{\AA}^2$).
  - Auto-computes event arrival interval: $\Delta t_{\text{event}} = \frac{1}{\Phi \cdot A}$.
  - **Activates lateral Periodic Boundary Conditions (PBC)** in the surface plane $(Y, Z)$ ($\hat{\mathbf{v}}, \hat{\mathbf{w}}$); the **depth axis $+X$ ($\hat{\mathbf{u}}$) remains open ($x \ge 0$)**.
  - Implements `apply_boundary()` wrapping lateral coordinates to $[-L_y/2, \, L_y/2)$ and $[-L_z/2, \, L_z/2)$ while preserving depth $x \ge 0$.
  - Implements `min_image_displacement()` for minimum image proximity queries.
- **Explicit Interval Mode (`config.explicit_delta_t == true`):**
  - Uses explicit time interval $\Delta t_{\text{event}}$ (`config.delta_t_event_s`).
  - **Disables PBC**, operating in unbounded continuous space $\mathbb{R}^3$.
- **Optional 2D Dynamic Surface Bridge (`set_surface_field`):** Exposes `get_surface_height_A(pos)`, `get_surface_normal(pos)`, and `get_depth_below_surface_A(pos)`, evaluating $h(v, w)$, $\hat{\mathbf{n}}_{\text{in}}(v, w)$, and $u - h(v, w)$ when a `SurfaceHeightField` is attached and seamlessly falling back to planar $h \equiv 0$ / $\hat{\mathbf{u}}$ otherwise.

### [`src/engine/SurfaceHeightField.hpp`](src/engine/SurfaceHeightField.hpp) & [`.cpp`](src/engine/SurfaceHeightField.cpp)

Periodic 2D surface height field $u = h(v, w, t)$ on a power-of-2 lateral mesh $N_v \times N_w$ (`16`–`128`) spanning $[-L_v/2, L_v/2) \times [-L_w/2, L_w/2)$ (`h > 0` = sputter cratering/recession, `h < 0` = adatom hillock/swelling outgrowth):

- **Bilinear Geometry, Local Normal & Oblique Ray Entry:** `get_height_A()`, `get_inward_normal()`, and `get_depth_below_surface_A()` use periodic bilinear interpolation and central-difference slopes ($\hat{\mathbf{n}}_{\text{in}} \propto \hat{\mathbf{u}} - \partial_v h\,\hat{\mathbf{v}} - \partial_w h\,\hat{\mathbf{w}}$). `trace_beam_entry_position()` steps incoming oblique rays from vacuum through $h_{\min}$ and refines the first solid intersection $u = h(v, w)$ via 8-step bisection to model local topographic shadowing.
- **Volume-Conserving Atomic Flux Splatting, Continuum Swelling Volume & Downhill Funneling (`deposit_atom_flux`, `deposit_volume_vw`):** Deposits $\Delta V = \Delta N \cdot \Omega$ (`+` for sputtered/vacancy craters, `-` for interstitial hillocks) or direct continuum swelling/contraction volume $\Delta V$ (from `AmorphizationField`) using an exactly normalized separable periodic 2D Gaussian kernel (width `sigma_A`, or exact 4-cell bilinear splat when `sigma_A <= 0`). When `delta_atoms < 0` and `funnel_radius_A > 0` / `funnel_strength > 0`, shifts the landing centroid downhill along $+\nabla_\perp h$ and multiplies stencil weights by $\exp(\text{clip}(\alpha_{\text{fun}}(h_{ij}-h_0)/a_0, -4, 4))$ prior to normalization, preventing sharp cryogenic summit spikes while preserving $\sum \Delta h_{ij}\,\Delta v\,\Delta w \equiv \Delta V$.
- **Exact Spectral Mullins, Oblique Bradley–Harper, Thermally Quenched Ehrlich–Schwoebel, Orchard Arbitrary-Thickness Viscous Flow & Live Polycrystal GB Thermal Grooving (`apply_mullins_relaxation`, `compute_orchard_viscous_rate_s`, `apply_ballistic_relaxation`):** Zero-dependency iterative radix-2 2D periodic FFT integrates anisotropic Carter–Vishnyakov + Bradley–Harper curvature instability, coupled ETD1 thermal Mullins $B_s(T) k^4$ diffusion ($Q_s = 2.10\text{ eV}$ default for covalent semiconductors vs. $0.38\,E_{\text{coh}}$ for metals) + conserved slope-saturated Ehrlich–Schwoebel mounding ($\nu_{\text{ES}}(T)$ thermally quenched above $0.45\,T_m$ via $\exp(-(T/0.45\,T_m)^4)$) + exact overflow-safe Orchard (1962) arbitrary-thickness amorphous radiation-enhanced viscous relaxation $|\omega_{\text{visc}}(k)|$ (reducing smoothly to thin-film $k^4$ for $2kh_a < 10^{-3}$ and thick-film $k$ for $2kh_a > 30$) + Read–Shockley weighted Laguerre-Voronoi GB dihedral grooving, all with exact zero-mode volume invariance ($\hat{h}_{0,0}$ preserved).
- **Morphology Metrics & OVITO VTK Export:** `compute_statistics()` (`mean_height_A`, `rms_roughness_Rq_A`, `peak_valley_Rz_A`, `max_slope`, `net_volume_A3`); `export_heightfield_table()` writes ASCII grids (`cumulative_surface_heightfield.txt`) and `export_vtk_surface_mesh()` writes Legacy VTK `POLYDATA` meshes (`cumulative_surface_heightfield.vtk`) with `height_u_A` scalars and `inward_normal` point vectors.

### [`src/engine/CrossEventOverlapEngine.hpp`](src/engine/CrossEventOverlapEngine.hpp) & [`.cpp`](src/engine/CrossEventOverlapEngine.cpp)

Evaluates physical cross-event collision mechanics between fresh subcascades and pre-existing clusters:

1. **Byggmästar Overlap Defect Suppression Model:**

   $$
   N(r) = \begin{cases} N_0(S), & r < r_d \\ N_p - [N_p - N_0(S)] \exp\left( - \frac{(r - r_d)^2}{(a \cdot r_c)^2} \right), & r \ge r_d \end{cases}
   $$

   where $r_c = \sigma_v$, $r_d$ is cluster radius, $a = 0.75$, and $N_0(S) = N_p \max(0, 1 - r_d/r_c)$. Scales new subcascade defect generation down by factor $\eta \in [0, 1]$.
2. **Molten Core Cluster Dissolution & Partial Shrinkage:**
   - Full engulfment ($d + r_d \le r_c$): dissolves cluster into core melt pool.
   - Partial overlap ($|d - r_c| < r_d$): computes two-sphere intersection volume $V_{\text{intersect}}$ and shrinks cluster by deterministic count $\Delta S = \min(S, \lfloor f \cdot S + 0.5 \rfloor)$. Preserves surviving loop remnant.
3. **Ballistic Trapping:**
   - Traps ballistic SIAs into existing interstitial loops if landing within capture radius $R_{\text{cap}} = r_d + 1.5 a_0$.

### [`src/engine/TemporalEvolutionManager.hpp`](src/engine/TemporalEvolutionManager.hpp) & [`.cpp`](src/engine/TemporalEvolutionManager.cpp)

Solves thermally activated defect kinetics between discrete cascade events over time interval $\Delta t_{\text{event}}$ via a **two-level, strictly orthogonalized multi-scale hybrid pipeline**:

- **Universal Parameterization, Debye Attempt Frequency, Covalent Strang Splitting & Dynamic Kinetic Volume:** Retrieves $E_m^I$, $E_{m,\text{1D}}^I$, $E_m^V$, and $E_f^V$ from `MaterialDatabase` (respecting `--em-i` / `--em-v` overrides), computes the Debye attempt frequency $\nu_0 = k_B \Theta_D / h$, aligns $(\Omega, z, b_{\text{nn}}, \mu, \nu, \gamma_s, r_{IV})$ across BCC/FCC/HCP/DIAMOND via `MaterialDatabase` and `config.get_effective_*`, disables metallic 1D SIA glide for `DIAMOND`/`COVALENT_SEMICONDUCTOR`, and resolves the kinetic sink volume dynamically via `set_active_depth()` / `resolve_control_volume_A3()` ($V_{\text{kin}} = A_{\text{control}} \cdot D_{98,V}$). When `D_V > D_I` (e.g. Si at 300 K where $E_m^V = 0.45\text{ eV} < E_m^I = 0.90\text{ eV}$), `run_stage3_coupled_diffusion()` dynamically executes **symmetric Strang splitting** ($\Delta t/2$ vacancy diffusion $\to \Delta t$ SIA sweep $\to \Delta t/2$ vacancy diffusion via `run_vacancy_diffusion_step()` with stochastic remainder rounding) rather than the metallic $D_I \gg D_V$ ordering. Also couples `AmorphizationField::advance_thermal_recovery()` inside `advance_time()`.
- **SIA Kinetics & 1D Loop Glide (`run_stage2_sia_sweep`, Mode 1 & sub-step of Mode 2):**
  - **Timescale-Separated Ordering:** In `evol_mode == 2`, `run_stage3_coupled_diffusion()` executes `run_stage2_sia_sweep` strictly *prior* to Stage V vacancy emission and Step 3 vacancy transport ($D_I \gg D_V$), preventing its trailing `perform_cluster_analysis()` from re-gluing freshly evaporated shell monovacancies.
  - **Step 1 (Convective Mean-Field & Free-Surface 3D Sink):** Unobstructed shallow SIAs ($0 \le \text{depth\_below\_surface} \le 6\lambda_s$, evaluated via `boundary.get_depth_below_surface_A`) are tested against `eval_surface_escape_probability` when `enable_surface_sink == true`, invoking `record_surface_flux()` to update `N_i_surf` and the 2D `SurfaceHeightField` when active. Remaining SIAs drain to stationary sinks, GB patches (with species-signed `get_sink_efficiency_for_species(..., true)` and `get_distance_to_nearest_gb` patch fallback), and 1D glissile loops with bounded Péclet number $Pe_j = \min(10^6, D_{\text{eff},1D}/D_I^{\text{3D}})$ (zero when $\sqrt{2 D_{\text{eff},1D}\Delta t} < 0.25 a_0$) and $r_{d,\text{eff}} = \min(r_{\text{box}}, r_d\sqrt{1+\alpha Pe})$. Mutual recombination erases paired vacancies immediately; glissile growth uses Hamilton Largest Remainder allocation.
  - **Stage 2 Thermal Void & Loop Evolution (`run_thermal_void_collapse`):** Dispatched across *BCC* (void $\to \frac{1}{2}\langle 111\rangle / a_0\langle 100\rangle$), *FCC* (voids thermally stable against shear collapse; Frank loop unfaulting $\frac{1}{3}\langle 111\rangle \to \frac{1}{2}\langle 110\rangle$), and *HCP* (void $\to$ glissile `<a>` $\frac{1}{3}\langle 11\bar{2}0\rangle$ vs. sessile faulted `<c>` $\frac{1}{6}\langle 20\bar{2}3\rangle$).
  - **Step 2 & 2B (`run_1d_loop_glide_and_sweep`):** Glissile loops ($\frac{1}{2}\langle 111 \rangle$ BCC, $\frac{1}{2}\langle 110 \rangle$ FCC, $\langle a\rangle$ HCP) glide by $\ell_{\text{1D}} = \min(\lambda_{\text{mfp}}, \frac{2}{3} d_g^{(i)}, \sqrt{2 D_{\text{eff}} \Delta t})$, race GB interception (using species-signed $\eta_{\text{sink}}$) against free-surface $u = h(v,w)$ image-force capture (`record_surface_flux`), and sweep isolated opposite-type monomers.
  - **Step 3 (`run_dislocation_reactions`):** Dispatched across *BCC* ($0.25\,T_m$ homologous pipe-diffusion reorganization gate in Case A5 comparable $\frac{1}{2}\langle 111\rangle + a_0\langle 100\rangle$), *FCC* ($0.28\,T_m$ homologous zipping gate for $60^\circ$ $\frac{1}{2}\langle 110\rangle$ loops + SFT channel clearing), and *HCP* (collinear `<a>+<a>` merge, $0.28\,T_m$-gated $60^\circ$ `<a>+<a>` exothermic zipping into the third canonical `<a>`, `<a>+<c>` absorption/pinning, and `I+V` prismatic annihilation).
- **Stage I Athermal Bypass (Mode 0):** Explicit frozen-microstructure baseline.
- **Stage III–V Coupled Vacancy Diffusion, Coupled Net Dissolution, Water-Filling & Stage 3D Climb (`run_stage3_coupled_diffusion`, Mode 2):**
  - *Coupled Net Stage V Thermal Vacancy Emission (`compute_vacancy_emission_rate`):* Detailed-balance Rate Theory emission $K_{\text{emit}} = Z_V (4\pi R_{\text{eff}} D_V / \Omega)\exp(-E_b / k_B T)$ covering sub-critical clusters ($2 \le S_V \le 6$), $S_V > 6$ 3D voids (Gibbs–Thomson $2\gamma_s\Omega/R_v$), vacancy dislocation loops (Silcox–Whelan line tension $+\,\mathbf{1}_{\text{faulted}}\gamma_{\text{SF}}\Omega/b$), and FCC SFTs (ZSW derivative). Evaluates quasi-steady coupled net emission $K_{\text{net},j} = \max(0, K_{\text{emit},j} - K_{\text{abs},j}(\bar{C}_V))$ against total sink strength $k_{\text{tot},V}^2$, protecting supercritical swelling-window voids while shrinking sub-critical clusters via adaptive sub-stepping and `emit_defects_from_cluster()`.
  - *Free-Surface ($u = h(v,w)$) & Polycrystal Long-Range GB Vacancy Sinks:* Unobstructed shallow vacancies escape to the free surface (`record_surface_flux`, incrementing $N_{V,\text{surf}}$ and carving surface craters); in polycrystals, grain-interior vacancies query `get_distance_to_nearest_gb()` and absorb into the nearest GB patch via 1D Green's-function probability $\eta_V \exp(-d_\perp / \lambda_{\text{bulk},V})\operatorname{erfc}(d_\perp / 2 L_{D,V})$ using species-signed $\eta_V$, generating physical vacancy denuded zones and relieving SIA GB supersaturation.
  - *Unlocked SIA Loop Absorption, Water-Filling Allocation & Dimer Suppression:* Remaining bulk vacancies partition across mutual $V + I$ recombination, **all** SIA loops/clusters (both glissile and sessile, static capture $Z_V = 1.00$), and all vacancy sinks ($S_V > 6$ voids, V-loops, SFTs). SIA loop quotas apply **iterative Water-Filling reallocation** when small loops saturate (`take > cap`), spilling leftover vacancy budget across surviving SIA loops and vacancy sinks without abandoning free monomers. At Step 3 end, `perform_cluster_analysis(..., allow_new_vac_clusters = !(K_emit(S_V=2)*dt > 1))` prevents ghost `V(2–6)` dimer re-nucleation when dimers are thermally unstable.
  - *Stage 3D Thermal-Equilibrium Self-Diffusion Climb (`run_thermal_equilibrium_sia_climb` & `compute_sia_loop_thermal_climb_rate`):* For unpaired SIA loops remaining after Step 3C when a physical vacancy reservoir exists (`enable_surface_sink` or `poly_topo && gb_registry`), evaluates Brailsford–Bullough equilibrium-vacancy climb $K_{\text{climb}}^{\text{eq}} \propto \exp(-E_f^V / k_B T)\exp(-d_{\text{res}}/\lambda_{\text{scr},j})\operatorname{erfc}(d_{\text{res}}/2 L_{\text{diff},V})\max(0, 1 - \bar{C}_V^{\text{post}}/C_V^{\text{eq}}(T))$, combining medium competing-sink screening $\lambda_{\text{scr},j} = (k_{\text{all\_sinks}}^2 - k_j^2)^{-1/2}$ with post-Step-3C vacancy supersaturation gating (preventing phantom surface vacancy pumping during peak swelling) and crediting shrunk loop atoms to the supplying reservoir (`record_surface_flux` or `gb_registry->absorb_interstitial_to_patch`).
  - *Spectral Mullins Surface Diffusion (`advance_time`):* At the end of each non-athermal `advance_time` step (`evol_mode >= 1`) when `surface_field != nullptr`, invokes `apply_mullins_relaxation()` to relax surface curvature $\partial h/\partial t = -B_s(T)\nabla_\perp^4 h$ with exact volume conservation.
- **Polycrystalline Grain Boundary Sink & Glide Network (Phase 3):**
  - *Facet Homogenization & Bai Emission:* Executes in-facet 2D defect homogenization (`homogenize_facets`) and crystal-aligned Bai et al. (*Science* 327, 1631, 2010) thermally activated SIA loop emission (`emit_loops_bai(..., nu0, props.type)`) into neighboring grains.
- **Helium Bubble Coupling & Post-Anneal Temperature Override:** Supports `set_helium_manager()` and `set_temperature_override()` / `get_effective_temperature_K()` so post-implantation isothermal and linear-ramp TDS annealing updates all species consistently; `compute_vacancy_emission_rate()` adds pressure stabilization $+P_{\text{He}}\Omega_{\text{Si}}$ when `c.he_atoms > 0` (leaving $m=0$ cavities bit-identical).

### [`src/engine/HeliumKineticsManager.hpp`](src/engine/HeliumKineticsManager.hpp) & [`.cpp`](src/engine/HeliumKineticsManager.cpp)

Dedicated coupled helium-defect and nanobubble/nanocavity evolution solver for `He (Z=2) -> Si` (instantiated only when `config.is_he_bubble_active()` is true; `nullptr` with zero overhead on all metallic and non-He runs):

- **Carnahan–Starling Soft-Sphere EoS & Exact Detailed-Balance Emission (`compute_he_eos`):** Evaluates $P_{\text{He}}$ ($y_P \le 0.62$), $\mu_{\text{ex}}^{\text{CS}}$ ($y_\mu \le 0.50$ solid-He freezing limit), and dimensionally consistent $K_{\text{emit}}^{\text{He}} = 4\pi R D_0^{\text{He}} S_0 \rho_{\text{He}} \exp(-(E_{\text{bind},0}(n) + E_m^{\text{He}} - \mu_{\text{ex}}^{\text{CS}})/k_B T)$ with Ostwald solubility entropy factor $S_0 = 0.02$.
- **Strict Operator-Splitting Pipeline (`advance_helium_kinetics`):**
  1. *Step H-A (Athermal Mechanical Relaxation — strictly before detrapping):* `run_shallow_cap_rupture()` bursts thin-ligament bubbles ($t_{\text{lig}} \le 0.5 a_0$ or $P_{\text{He}} > \sigma_{\text{frac}}(t_{\text{lig}}/R)^2$), venting He to `he_outgassed_surface`, carving $n\Omega_{\text{Si}}$ pinhole craters, and reversing prior elastic uplift; `run_bubble_loop_punching()` checks the image-modified Greenwood–Foreman–Rimmer / Trinkaus threshold $P_{\text{LP}}(R)$, expanding cavities by $+\Delta n$ vacancies and injecting exact $+\Delta n$ host SIAs (forming punched `{111}` Frank loops when $\Delta n \ge 8$).
  2. *Step H-B (Permeation Outgassing & Reaction–Diffusion):* Semi-implicit sub-stepped bubble detrapping splitting flux into Myers–Trinkaus trap-retarded surface permeation ($D_{\text{eff}}$) and intra-layer bulk exchange, followed by mobile He 1D Green's-function outgassing, depth-localized vacancy/bubble/GB trapping, and bounded 3D Brownian hops.
  3. *Step H-C (Coalescence & Elastic Uplift):* `run_bubble_coalescence()` merges overlapping bubbles conservatively; `refresh_pressures_and_elastic_swelling()` writes incremental half-space elastic uplift $\Delta V_{\text{bub,el}}$ to `SurfaceHeightField`.
- **Dual Conservation & Diagnostics:** Enforces exact integer He conservation (`assert_helium_conservation()`), tracks `ReleasedHeEvent` handovers from `PersistentDefectRegistry` and `AmorphizationField::abs_He`, and exports `cumulative_he_bubbles.txt`, `cumulative_he_depth.txt`, and `cumulative_he_tds.txt`.

### [`src/engine/DoseTallyEngine.hpp`](src/engine/DoseTallyEngine.hpp) & [`.cpp`](src/engine/DoseTallyEngine.cpp)

Decoupled post-processing engine computing volume-based metrics after active simulation completes:

- **1D Planar Depth Slabs (`cumulative_planar_dpa.txt`, Depth along $+X$):**

  $$
  \text{dpa}(x) = \frac{N_{\text{disp}}(x)}{\rho_{\text{atomic}} \cdot A_{\text{plane}} \cdot \Delta x}
  $$

- **Concentric Hemispherical Shells (`cumulative_radial_dpa.txt`, $x \ge 0$ Half-Space):**

  $$
  \text{dpa}(r) = \frac{N_{\text{disp}}(r)}{\rho_{\text{atomic}} \cdot \frac{2}{3}\pi [(r + \Delta r)^3 - r^3]}
  $$

- **2D Cylindrical Rings (`cumulative_cylindrical_dpa.txt`):** Radial-depth map $(r_\perp, x)$ with $r_\perp = \sqrt{y^2 + z^2}$ and depth $x \ge 0$ resolving forward beam straggling and lateral halos.
- **Summary Metrics (`SummaryMetrics`):** Frenkel pair inventory, clustered fraction $f_{\text{clust}}$, maximum cluster size, atomic defect concentration $c_F$ (on dynamic kinetic volume $A_{\text{control}} \cdot D_{98,V}$), and element-specific electrical resistivity increment $\Delta\rho = \rho_{\text{FP}}(Z) \cdot c_F \times 100$ (`config.get_effective_rho_fp(props.Z)`: e.g., $29.0$ Fe, $27.0$ W, $2.0$ Cu, $4.0$ Al, $42.0$ Ti $\mu\Omega\cdot\text{cm/at}\%$).
- **Cluster Size Spectra (`cumulative_cluster_spectrum.txt`):** Size-frequency distributions $N(S)$.

### [`src/engine/ClusterDistributionEngine.hpp`](src/engine/ClusterDistributionEngine.hpp)

Discretized multiscale interstitial placement engine bridging continuum thermal spike morphology and atomistic defect cluster distributions:

- **Crystallographic Jump Binning:** Discretizes the radial space beyond the molten core ($x = r - \sigma_v > 0$) into discrete 1D jump bins matching the close-packed lattice vector:

  $$
  \Delta r_{\text{bin}} = d_{\text{NN}} = \begin{cases} \frac{\sqrt{3}}{2} a_0 & (\text{BCC: } \langle 111 \rangle) \\ \frac{\sqrt{2}}{2} a_0 & (\text{FCC: } \langle 110 \rangle) \end{cases}
  $$

- **Size-Shifted Log-Normal Radial CDF Table:** Precomputes discrete probability distributions via error function $\text{erf}$ quadrature for cluster sizes $n \in [1, 6]$ with width $\sigma = 0.25$. The characteristic mode $x_0(n)$ smoothly shifts on a logarithmic scale from single crowdion reach ($x_0(1) = \Delta R_{\text{glide}}$) down to the high-density shockwave extrusion front ($x_0(6) = a_0$).
- **Cluster Size Partitioning (CSD):** Decomposes surviving Frenkel pair budgets $N_{\text{SIA}}$ into discrete clusters via power-law $P(s) \propto s^{-1.7}$ (Bacon et al., *JNM* 2000; Becquart et al., *JNM* 2010), bounded by $s_{\max} = 6$ for isolated cascades.
- **Overlap-Induced Giant Dislocation Loops:** Traps colliding shockwave masses in intra- and inter-subdomain overlap planes (the Calder "spaghetti zone"), nucleating macro-scale interstitial loops ($s \ge 6 \dots 100+$) at $r = \sigma_v + a_0$ (Calder et al., *Phil. Mag.* 2010; Sand et al., *EPL* 2013).
- **Sequential Inside-Out Placement with Angular Exclusion Cones:** Places largest clusters first, registering spherical exclusion half-angles $\theta_{\text{excl}}(n) = \arcsin\left(\min\left(0.95, \frac{r_{\text{loop}}(n)}{R(n)}\right)\right)$ with $r_{\text{loop}} = a_0 \sqrt{\frac{n}{\pi\sqrt{3}}}$. Guarantees non-overlapping radial projections, models elastic sweeping (Bacon et al., 2003; Dudarev, 2002), and executes loop coalescence under dense packing saturation.

### [`src/engine/ThermalSpikeGrid.hpp`](src/engine/ThermalSpikeGrid.hpp) & [`.cpp`](src/engine/ThermalSpikeGrid.cpp)

Discrete 3D grid accumulating recoil energy with physical continuum smoothing:

- **27-Neighborhood Anisotropic Graph Diffusion & Boundary Pre-Melting:**
  - *Tangential Wetting & Kapitza Resistance:* Queries `poly_topo->get_voxel_at(...)` dynamically on-the-fly across active cascade cells (without any global microstructure voxel array) to modulate thermal diffusion weights: $\alpha_\parallel = 1.50$ along contiguous boundary zones (accelerated boundary wetting) and $\alpha_\perp = 0.45$ across grain boundaries (Kapitza thermal boundary resistance), dynamically normalized so that $\sum_{k=1}^{27} \tilde{w}_k = 1.0$ (strictly conserving damage energy).
  - *Local Pre-Melting Enthalpy:* Boundaries experience reduced melting enthalpy threshold: $E_{\text{melt}}^{\text{local}} = \eta_{\text{melt}} E_m$ with $\eta_{\text{melt}} = 0.75$.
- **Thermodynamic Melting Threshold:** Incorporates sensible heat from the actual target ambient temperature $T_{\text{ambient}}$ (`config.temperature_K`, default $300\text{ K}$) up to $T_m$ plus either the explicit material latent heat of fusion (`latent_heat_eV > 0`, e.g., $0.520\text{ eV/atom}$ for Si giving $0.879\text{ eV/atom}$ at $300\text{ K}$) or Richard's rule ($\Delta H_m = 1.15 k_B T_m$ for metals):

  $$
  E_{m,\text{atom}}(T_{\text{ambient}}) = 3 k_B \max(0,\, T_m - T_{\text{ambient}}) + \begin{cases} \Delta H_m^{\text{explicit}}, & \Delta H_m^{\text{explicit}} > 0 \\ 1.15 k_B T_m, & \text{metals (default)} \end{cases}
  $$

- **Conserved 3D Gaussian Heat Diffusion:** Applies a normalized $3\times 3\times 3$ Gaussian diffusion smoothing kernel ($\sigma_{\text{th}} = 0.65 a_0$) with material-specific electron-phonon coupling damping (`eta_eph`, default `0.92` for metals, `0.60` for covalent Si; overridable via `--thermal-spike-eta-eph`), eliminating artificial 1-voxel perforations while strictly conserving subdomain damage energy.
- **Exact 3D Euclidean Distance Transform (EDT) & Criteria 2 & 3:** Segments contiguous molten domains via 26-neighbor BFS clustering, computes the exact linear-time $\mathcal{O}(N)$ 3D separable parabolic envelope EDT (Felzenszwalb & Huttenlocher, 2012), and filters multi-lobe topological centers through:
  1. *Criterion 3:* Inscribed-sphere non-maximum suppression + $\ge 40\%$ geometric necking ($\min_t \delta(\vec{r}(t)) \le 0.60 \min(\delta_A, \delta_B)$) and $\le 70\%$ thermal saddle energy drop ($\min_t E_{\text{smooth}}(\vec{r}(t)) \le 0.70 \min(E_A, E_B)$).
  2. *Criterion 2:* Iterative closest-pair dual-core coalescence merging center pairs satisfying $D < \max(2\sigma_v, 2.5 a_0)$, eliminating discrete grid plateau ripples in single-core cascades ($E_{\text{sub}} < \mu$) while anchoring Phase 1 shock-shell collisions at $2\sigma_v \le D_{AB} < 2 R_{s,\text{shell}} = 2(\sigma_v + \max(\Delta R_{\text{glide}}, a_0))$ so the active intersection interval remains dead-zone-free even when $\Delta R_{\text{glide}} = 0$.

### [`src/engine/CascadeEngine.hpp`](src/engine/CascadeEngine.hpp) & [`.cpp`](src/engine/CascadeEngine.cpp)

Central orchestrator containing two master execution loops:

1. **`simulate_cascade()`:** Propagates projectile and recoil trees. Implements:
   - Non-local and Oen-Robinson local electronic stopping equipartition.
   - Classical collision time-integral shift $\Delta x_{\text{eff}} = \Delta x - \bar{\tau}\cos(\bar{\theta}_{\text{cm}}/2)$.
   - MARLOWE simultaneous collision vector momentum superposition ($\sum_k \Delta \mathbf{p}_k$) for ring encounters.
   - Recoil birth at true struck lattice sites `partners[k].atom_pos` with dynamic displacement threshold $E_d(\hat{u})$ gating (`EdTensor::get_normalized_Ed`), `origin_pos` recording, and lattice binding energy $E_b = \min(E_{\text{coh}}, E_d(\hat{u}))$ deposited at the vacancy origin.
   - Unified front-surface handler `handle_front_surface_crossing(..., surf_field, poly_topo, lattice_type, diff_sputter_amp, amorph_field)` at $u < h(v, w)$ ($\mathbf{d}\cdot\hat{\mathbf{n}}_{\text{in}} < 0$) across both empty-step and real-collision branches: primary ions record backscattering (`primary_backscattered`), whereas secondary recoils evaluate local-normal and grain-orientation-modulated surface binding ($U_s^{\text{eff}}(\hat{\mathbf{n}}_{\text{cryst}})$ attenuated by $(1 - f_a(\text{surf}))$ so fully amorphized polycrystals sputter isotropically) for sputtering refraction or specular reflection across $\hat{\mathbf{n}}_{\text{in}}$, and deposits nuclear energy into `amorph_field` when active.
2. **`run()` (Single-Event Mode):** Launches arbitrary projectiles (`ion_Z`, `ion_M`) or self-ions, synchronizes `config.resolve_poly_box_and_dose_schedule(seed_box.y, seed_box.z)` when polycrystalline mode is active, then runs an embarrassingly parallel OpenMP loop across independent ions. Executes intra-cascade morphology with lattice-aware SRV/cluster/cell-cap parameters (`max_i_per_cell = max(3, max_v_per_cell)` for `DIAMOND`), evaluates analytical Laguerre distance $d_{\text{offset}}$ and effective interaction area $L_{\text{eff}}^2(E_{\text{sub}}, d_{\text{offset}})$, couples with 4-regime thermodynamic scaling $S_{\text{GB}} = (\gamma / E_{\text{FP}}^{\text{gb}})$ and dual-step polarized partition, places discrete clusters on 3D grid with non-overlapping angular exclusion cones via `ClusterDistributionEngine`, evaluates Euclidean-distance-sorted spherical SRV annihilation, and produces standard 1D defect depth profiles and cluster size histograms.
3. **`run_cumulative(PersistentDefectRegistry& registry, SurfaceStatistics* out_surface_stats)` (Cumulative Overlap Mode):** Resolves lateral box alignment/capping and fluence/flux scheduling via `config.resolve_poly_box_and_dose_schedule(seed_box.y, seed_box.z)` prior to `BoundaryManager` initialization, instantiates `SurfaceHeightField` when `config.enable_dynamic_surface` is enabled and `AmorphizationField` when `target_props.bonding == BondingType::COVALENT_SEMICONDUCTOR && config.enable_amorphization` (attaching to `target` for mutually exclusive dynamic dechanneling and to `temporal_mgr`), sets crystal lattice type and HCP $c_0$ on `registry`, then executes the sequential ion loop. Rays primary ions (`ion_Z`/`ion_M`) onto $u = h(v,w)$ via `trace_beam_entry_position()`, instantiates `ThermalSpikeGrid(..., config.temperature_K, target_props.latent_heat_eV, eff_eta_eph)`, runs Step A prompt amorphization/IBIEC + swelling writeback and level-triggered defect ingestion into `(abs_V, abs_I)`, records stopped primary ions into `ImplantedIonRecord` or `backscattered_ions`, handles sputtered recoil vacancies using `get_effective_sputter_monolayer_A()`, evaluates Byggmästar defect reduction and core dissolution, applies `ClusterDistributionEngine` and symmetrical two-way SRV (`get_effective_srv_radius_A`), computes Step 8.5 crystal-structure-dispatched collapse, runs ballistic smoothing + bidirectional surface defect & amorphous-voxel erosion sweeps (`run_surface_defect_sweep()`), advances time via `TemporalEvolutionManager` (including Step B graded thermal recovery + SPER EOR `"+1"` release, dynamic $D_V > D_I$ Strang splitting, and spectral Mullins smoothing), audits extended integer conservation $(V_{\text{bulk}}+V_{\text{GB}}+V_{\text{am}})-(I_{\text{bulk}}+I_{\text{GB}}+I_{\text{am}}) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}$ and extended surface volume balance $\iint h\,dA \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\Omega - V_{\text{am,swell}}$, exports `cumulative_amorphous_{depth.txt,field.vtk}`, `cumulative_surface_heightfield.{txt,vtk}`, and `cumulative_ovito_defects.txt` (with `amorph_field.get()` across final and `--evo-interval` snapshots), and prints BCC/FCC/HCP/DIAMOND summaries.
   - *Phase 2B Thermodynamic Scaling & Polarized Partition:* Evaluates the analytical Laguerre distance $d_{\text{offset}}$ via `get_distance_to_nearest_gb(c_core)` and effective cross-section $L_{\text{eff}}^2(E_{\text{sub}}, d_{\text{offset}}) = 2.10 \, \sigma_v^2 \max(0, 1 - (d_{\text{offset}}/R_s)^2)$. Computes extra boundary defect yield $\Delta N_{\text{GB}}^{\text{extra}} = \max(0, L_{\text{eff}}^2 S_{\text{GB}}[\text{\AA}^{-2}] - \Delta_0(d_{\text{offset}}/R_s)^2)$ and rounds $N_{\text{extra\_expect}} = \Delta N_{\text{GB}}^{\text{extra}} \eta_{\text{sink}}$ via Stochastic Remainder. Retains all vacancies in bulk ($N_V^{\text{bulk}} = N_{\text{total}}^{\text{FP}} = N_{\text{bulk\_base}} + N_{\text{GB}}^{\text{extra}}$), while partitioning interstitials into $N_I^{\text{to\_GB}} = N_{\text{GB}}^{\text{extra}} + N_I^{\text{from\_bulk}}$ and $N_I^{\text{bulk}} = N_{\text{bulk\_base}} - N_I^{\text{from\_bulk}} \ge 0$, rigorously auditing $N_V^{\text{bulk}} \equiv N_I^{\text{bulk}} + N_I^{\text{to\_GB}}$.
   - *Phase 4B Hybrid Displacement-Triggered & Fallback-Capped Analytical Hyperplane Rebake & Ledger Audit:* At the end of each ion step (when `gb_rebake_interval > 0`), evaluates `calculate_weight_perturbations()` across active facets to obtain $\Delta r_{\max}$ and `dissolved_grains`. Immediately triggers a Phase 4B rebake whenever $\Delta r_{\max} \ge \text{gb\_rebake\_disp\_a0} \cdot a_0$ (default $0.25\,a_0$), any grain reaches the dissolution threshold $(r_i^2)_{\text{new}} \le (2 a_0)^2$, or the relative counter `ions_since_rebake` reaches `gb_rebake_interval` (default 50), resetting `ions_since_rebake = 0` upon trigger. At the conclusion of the ion loop, if `ions_since_rebake > 0` (`gb_rebake_interval > 0`), runs one final Phase 4B tail-step settlement before post-tally and export so sub-threshold boundary migration is flushed to `.seed`, `_seed.dump`, and GB patches. Executes `apply_weight_perturbations()`, `incremental_active_shells_rebake()`, and `sync_new_patches()`, enforcing unconditional runtime auditing (`audit_mass_conservation` -> `std::abort()` on mismatch even under Release `NDEBUG`): $(V_{\text{bulk}} + V_{\text{GB}}) - (I_{\text{bulk}} + I_{\text{GB}}) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}$ and $N_{\text{implanted}} + N_{\text{backscattered}} \equiv N_{\text{ions}}$.

---

## 6. Verification Suite
- **[`tests/test_milestone1.cpp`](tests/test_milestone1.cpp), [`test_milestone2.cpp`](tests/test_milestone2.cpp), [`test_milestone3.cpp`](tests/test_milestone3.cpp), [`test_high_temp_enhancements.cpp`](tests/test_high_temp_enhancements.cpp), [`test_surface_heightfield.cpp`](tests/test_surface_heightfield.cpp), [`test_silicon_diamond.cpp`](tests/test_silicon_diamond.cpp), [`test_he_silicon_bubbles.cpp`](tests/test_he_silicon_bubbles.cpp) & [`test_he_metals_bubbles.cpp`](tests/test_he_metals_bubbles.cpp):** Native C++20 verification targets covering analytical Laguerre-Voronoi tiling, 27-neighbor graph thermal spikes, 1D loop glide/Bai emission, Phase 4B weight migration, grain dissolution, oblique sputtering + isolated implanted accounting, 1D loop image-force escape vs. GB shielding, $150\text{ K}$ vs. $600\text{ K}$ Arrhenius vacancy surface sink activation, 10 high-temperature/polycrystal/HCP verifications (Tests 1–10), 8 dynamic surface height field verifications (Tests 1–8 including ES high-$T$ thermal quenching above $0.45\,T_m$), 5 Silicon Phase 1–3 acceptance gates (`test_silicon_diamond.exe`), 5 `He -> Si` coupled bubble acceptance gates (`test_he_silicon_bubbles.exe`: Gates H1–H5), and 5 low-energy `He -> Metals` (`W, Fe, Cu, Ni, Ti`) acceptance gates (`test_he_metals_bubbles.exe`: Gate M1 element DB/EoS curvature/ballistic range & reflection; Gate M2 sub-threshold `100 eV He -> W` self-trapping + Trap Mutation & flux/thermal competition; Gate M3 polycrystalline `500 eV He -> Poly Fe` GB segregation, 2D pipe diffusion, two-tier lenticular nucleation & Phase 4B rebake invariance; Gate M4 anisotropic BCC/FCC/HCP crystallographic loop punching incl. HCP Ti basal vs. prismatic surface escape; Gate M5 `100 eV He -> W` high-$T$ linear TDS ramp & exact Host/He conservation).
- **[`tests/test_cumulative_physics.py`](tests/test_cumulative_physics.py):** Automated Python unit suite validating the Byggmästar sigmoid equation, flux-gated PBC dispatch, and cumulative CLI output file integrity.

---

## 7. Diagnostic and Output File Manifest

| File Name                         | Producer           | Description & Schema                                                                                                                                  |
|:--------------------------------- |:------------------ |:----------------------------------------------------------------------------------------------------------------------------------------------------- |
| `depths.txt`                      | `engine.run()`     | Primary ion stopping depths ($R_p$, $\Delta R_p$).                                                                                                    |
| `trajectories.txt`                | `simulate_cascade` | 3D ballistic coordinates (`ion id parent x y z E`).                                                                                                   |
| `defect_profile.txt`              | `engine.run()`     | 1D single-event depth profile (`depth_A vacancies interstitials damage_energy_eV`).                                                                   |
| `cluster_distribution.txt`        | `engine.run()`     | Single-event cluster frequency spectra (`size vac_count int_count`).                                                                                  |
| `subdomains.txt`                  | `engine.run()`     | Subcascade morphology summary per ion.                                                                                                                |
| `cumulative_dose_evolution.txt`   | `run_cumulative`   | Per-ion cumulative tracking (19 columns: `ion dpa_nom vacancies interstitials clusters max_cluster_size delta_rho_uohm_cm fluence_ions_cm2 gb_absorbed_V gb_absorbed_I n_sputtered n_i_surf n_v_surf n_implanted n_backscattered active_depth_A surf_mean_u_A surf_Rq_A surf_Rz_A`). |
| `cumulative_surface_heightfield.txt` | `SurfaceHeightField` | 2D dynamic surface height field ASCII table (`META` header + `iv iw v_A w_A h_A x_A y_A z_A nx ny nz`, `--dynamic-surface`). |
| `cumulative_surface_heightfield.vtk` | `SurfaceHeightField` | Legacy VTK `POLYDATA` 2D surface mesh with `height_u_A` scalars and `inward_normal` point vectors for OVITO / ParaView (`--dynamic-surface`). |
| `cumulative_amorphous_depth.txt` | `AmorphizationField` | Depth-resolved covalent semiconductor amorphization profile (`# META du_A mean_aSi_thickness_A swelling_vol_A3 am_abs_V am_abs_I net_excess_I` + `depth_A mean_fa am_area_frac abs_V abs_I net_I`). |
| `cumulative_amorphous_field.vtk` | `AmorphizationField` | Cropped 3D voxel scalar field (`STRUCTURED_POINTS` or tilted `STRUCTURED_GRID`) storing `f_a`, `net_excess_I` (`"+1"` excess), and `in_solid` for VTK/PyVista/ParaView (`--export-ovito`). |
| `cumulative_he_bubbles.txt` | `HeliumKinetics` | Per-bubble Carnahan–Starling table (22 cols, backward-compatible with 14-col legacy: `# META ... he_int_clusters he_in_gb num_gb_bubbles trap_mutations gb_bubble_coverage ...` + `id x y z depth n_vac m_he radius he_v_ratio P_GPa Z_CS mu_ex_eV E_detrap_eV is_empty_cavity is_gb_bubble gb_patch_id lens_a_A lens_c_A dihedral_deg gb_nx gb_ny gb_nz`). |
| `cumulative_he_depth.txt` | `HeliumKinetics` | 1D depth distribution of trapped, mobile, and a-Si-absorbed He (`depth_A he_bubbles he_mobile he_amorph`). |
| `cumulative_he_tds.txt` | `HeliumKinetics` | Post-implantation isothermal or linear-ramp TDS outgassing trajectory (`time_s temp_K he_outgassed_cumul outgas_rate_s he_in_bubbles he_mobile he_in_amorph num_bubbles num_empty_cavities mean_R_A mean_P_GPa`). |
| `cumulative_anneal_recovery.txt` | `CascadeEngine` | Post-implantation isothermal, linear-ramp, or equal-hold isochronal resistivity recovery log on fixed pre-anneal reference volume (`# META schedule rho_fp drho0_uohm_cm V0 I0 dt_hold_s` + `step time_s dt_step_s temp_K vacancies interstitials clusters max_cluster c_F delta_rho_uohm_cm drho_norm recovery_frac neg_ddrho_dT am_aSi_thickness_A am_abs_V am_abs_I he_in_bubbles he_outgassed`). |
| `cumulative_planar_dpa.txt`       | `DoseTallyEngine`  | Depth-resolved cumulative dpa profile (`depth_A dpa_vac dpa_int vac_count int_count`).                                                                |
| `cumulative_radial_dpa.txt`       | `DoseTallyEngine`  | Radial hemispherical shell dpa profile (`radius_A dpa_vac dpa_int vac_count int_count`).                                                              |
| `cumulative_cylindrical_dpa.txt`  | `DoseTallyEngine`  | 2D cylindrical straggling map (`r_perp_A depth_x_A dpa count`).                                                                                       |
| `cumulative_cluster_spectrum.txt` | `DoseTallyEngine`  | Cumulative cluster size frequency distribution (`size vac_clusters int_clusters`).                                                                    |
| `cumulative_defect_registry.txt`  | `DoseTallyEngine`  | Serialized 3D dump: `DEFECTS: id type x y z cluster_id dpa`; `CLUSTERS: id type size x y z radius is_loop is_glissile b_x b_y b_z is_sft is_faulted`; trailing `LEDGER sputtered i_surf v_surf implanted backscattered` & `IMPLANTED` ion range records. |
| `cumulative_ovito_defects.txt`    | `DefectRegistry`   | OVITO-enriched defect, cluster & implanted table with `META` (`lattice_type`, `a0`, `sputtered`, `surf_I`, `surf_V`, `implanted`, `backscattered`, `has_amorph`), `U_AXIS`, resolved `grain_id`, per-defect `local_fa`, cluster `{311}` fields (`is_rod_311`, `rod_axis`, `rod_length_A`, `local_fa`), and `IMPLANTED` dopant coordinates. |
| `cumulative_subdomains.txt`       | `run_cumulative`   | Trajectory-matched per-subdomain spatial & yield export (`--export-subdomains`). |
| `cumulative_damage_depth.txt`     | `run_cumulative`   | Continuous nuclear damage energy binned along depth $+X$ (`--export-subdomains`). |
| `evolved_poly.seed` / `.euler`    | `PolyTopology`     | Reconstructed surviving grains (`is_active == true`) with dynamic radii $r_i$ and re-indexed 1-based contiguous Euler orientations for `POLY`.         |
| `evolved_poly_seed.dump`          | `PolyTopology`     | LAMMPS dump (`ITEM: TIMESTEP` = accumulated ions, `ITEM: BOX BOUNDS ff pp pp`) of surviving grains (`id x y z radius x_init y_init z_init r_init n_survived_int n_survived_vac`). |
| `evolved_poly_grain_map.txt`      | `PolyTopology`     | Full grain evolution ledger (`new_id_1based orig_id_0based is_active x y z r_init r_final delta_r weight phi1 Phi phi2`).                              |
| `cumulative_gb_patches.txt`       | `GBStateRegistry`  | Active GB patch table with plane-projected centroids, normals, area $A_{\text{patch}}$, `(N_I_abs, N_V_abs)`, `net_excess`, `rho_excess_A2`, `eta_sink`. |
