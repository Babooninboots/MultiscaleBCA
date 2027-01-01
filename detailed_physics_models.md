# Comprehensive Physics Models & Governing Equations of the BCA Simulator

This technical document provides an exhaustive reference for the physical models, numerical equations, thermodynamic scaling laws, and morphological algorithms implemented in the BCA (Binary Collision Approximation) multi-scale damage simulator.

---

## Table of Contents
1. [Ion Transport & Binary Collision Approximation](#1-ion-transport--binary-collision-approximation)
2. [Electronic Stopping & Damage Energy Partitioning](#2-electronic-stopping--damage-energy-partitioning)
3. [Target Crystallography & Anisotropic Thresholds](#3-target-crystallography--anisotropic-thresholds)
4. [Subcascade Fragmentation & The Replacement Collision Sequence Splitting Threshold](#4-subcascade-fragmentation--the-replacement-collision-sequence-splitting-threshold)
5. [Arc-dpa Baseline Defect Production Model](#5-arc-dpa-baseline-defect-production-model)
6. [Universal Intrinsic Thermodynamic Scaling Laws](#6-universal-intrinsic-thermodynamic-scaling-laws)
7. [Intra-Subdomain Overlap & Kinetic Shockwave Trapping](#7-intra-subdomain-overlap--kinetic-shockwave-trapping)
8. [Inter-Subdomain Dynamic Acoustic Shell Overlap](#8-inter-subdomain-dynamic-acoustic-shell-overlap)
9. [Physical Lattice Density Caps & Exact Integer Mass Conservation](#9-physical-lattice-density-caps--exact-integer-mass-conservation)
10. [A-Thermal Spontaneous Recombination Volume (27-Cell SRV)](#10-a-thermal-spontaneous-recombination-volume-27-cell-srv)
11. [Material Parameter Reference Table](#11-material-parameter-reference-table)
12. [High-Dose Cumulative Damage & Cross-Event Overlap Kinetics](#12-high-dose-cumulative-damage--cross-event-overlap-kinetics)
13. [FCC & HCP Point Defect Cluster Morphology, Collapse & Crystallographic Dislocation Reaction Networks](#13-fcc-point-defect-cluster-generation-four-state-collapse--crystallographic-dislocation-reaction-network)
14. [Polycrystalline Target Dynamics, Grain Boundary Physics & Multiscale Co-evolution](#14-polycrystalline-target-dynamics-grain-boundary-physics--multiscale-co-evolution)
15. [Covalent Semiconductor (Diamond Cubic Silicon) Physics, $T_d$ Anisotropy & 3D Amorphization Kinetics](#15-covalent-semiconductor-diamond-cubic-silicon-physics-t_d-anisotropy--3d-amorphization-kinetics)
16. [Primary Literature References](#16-primary-literature-references)

---

## 1. Ion Transport & Binary Collision Approximation

### 1.1 Interatomic Screening Potential
Ion-atom collisions are governed by the classical Coulomb potential modulated by the universal **ZBL (Ziegler-Biersack-Littmark)** screening function:

$$ V(r) = \frac{Z_1 Z_2 e^2}{4\pi \varepsilon_0 r} \Phi\left(\frac{r}{a_U}\right) $$

where the universal screening length $a_U$ is:
$$ a_U = \frac{0.88534\, a_0^{Bohr}}{Z_1^{0.23} + Z_2^{0.23}} = \frac{0.46848\text{ \AA}}{Z_1^{0.23} + Z_2^{0.23}} $$

The universal screening function $\Phi(x)$ is represented by a sum of four exponential terms:
$$ \Phi(x) = 0.1818\, e^{-3.2 x} + 0.5099\, e^{-0.9423 x} + 0.2802\, e^{-0.4028 x} + 0.02817\, e^{-0.2016 x} $$
with $x = r / a_U$.

### 1.2 Classical Scattering Kinematics
For relative kinetic energy $E_{rel} = E \frac{M_2}{M_1 + M_2}$, the Center-of-Mass (CM) scattering angle $\theta_{CM}$ is obtained from the classical scattering integral:
$$ \theta_{CM} = \pi - 2b \int_{r_0}^{\infty} \frac{dr}{r^2 \sqrt{1 - \frac{V(r)}{E_{rel}} - \frac{b^2}{r^2}}} $$
where $b$ is the impact parameter and $r_0$ is the distance of closest approach, satisfying:
$$ 1 - \frac{V(r_0)}{E_{rel}} - \frac{b^2}{r_0^2} = 0 $$

In the computational engine, Biersack's analytic **MAGIC** formula approximation is evaluated to accelerate evaluation while preserving sub-percent angular precision across $0.01 \le \epsilon \le 100$.

### 1.3 Energy Transfer to Recoil Atoms
The kinetic energy $T$ transferred from the projectile ($M_1, Z_1$) to the target atom ($M_2, Z_2$) is:
$$ T = \gamma E \sin^2\left(\frac{\theta_{CM}}{2}\right), \quad \gamma = \frac{4 M_1 M_2}{(M_1 + M_2)^2} $$

The laboratory deflection angle $\theta_{lab}$ of the projectile and recoil angle $\theta_{recoil}$ are:
$$ \cos(\theta_{lab}) = \frac{\cos(\theta_{CM}) + \frac{M_1}{M_2}}{\sqrt{1 + 2\frac{M_1}{M_2}\cos(\theta_{CM}) + \left(\frac{M_1}{M_2}\right)^2}} $$
$$ \theta_{recoil} = \frac{\pi - \theta_{CM}}{2} $$

### 1.4 Classical Collision Time-Integral ($\tau$) Shift
In standard hard-sphere or instantaneous BCA approximations, particles scatter instantaneously at the intersection of incoming asymptotes. In realistic Coulomb scattering governed by screened potentials, the incoming particle undergoes a spatial shift $\tau$ along its trajectory prior to reaching the apsis of closest approach $r_{\min}$ (Robinson & Torrens, 1974):
$$ \tau = \sqrt{\max\left(0, r_{\min}^2 - b^2\right)} \sin\left(\frac{\theta_{CM}}{2}\right) $$
The effective forward step $\Delta x_{\text{eff}}$ prior to deflecting into the scattered trajectory is adjusted by the time-integral shift:
$$ \Delta x_{\text{eff}} = \max\left(0.05 \Delta x, \Delta x - \bar{\tau} \cos\left(\frac{\bar{\theta}_{CM}}{2}\right)\right) $$
This correction prevents artificial premature scattering and ensures spatial trajectory fidelity in close collisions.

### 1.5 Simultaneous Ring Collisions & MARLOWE Vector Superposition
When an ion travels along an open crystallographic channel (e.g., $\langle 100 \rangle$ or $\langle 110 \rangle$), it encounters symmetric rings of multiple equidistant lattice atoms simultaneously ($\Delta x_k - \Delta x_{\min} \le 0.05\text{ \AA}$). Randomly picking a single atom breaks crystal symmetry and induces artificial dechanneling. Following the MARLOWE algorithm (Robinson & Torrens, 1974), the engine evaluates scattering kinematics $\{T_k, \theta_{\text{cm},k}, \theta_{\text{lab},k}, \phi_k\}$ for all $m$ simultaneous collision partners and computes the resultant deflection via vector momentum superposition:
$$ \frac{\Delta \mathbf{p}_k}{p_0} = (\cos\theta_{\text{lab},k} - 1)\mathbf{u} + \sin\theta_{\text{lab},k}(\mathbf{v}\cos\phi_k + \mathbf{w}\sin\phi_k) $$
$$ \mathbf{d}_{\text{new}} = \left( \mathbf{u} + \sum_{k=1}^m \frac{\Delta \mathbf{p}_k}{p_0} \right)_{\text{normalized}} $$
In symmetric open channels ($\sum_k \sin\theta_{\text{lab},k}\cos\phi_k = 0$), transverse momentum transfers cancel identically, guiding channeled ions smoothly down crystal channels in quantitative agreement with experimental channeling ranges. Total energy transfers are strictly clamped ($\sum_k (T_k + \Delta E_{e,\text{loc},k}) \le E_{\text{in}}$) to guarantee rigorous conservation of energy.

### 1.6 Exact Recoil Birth Coordinates & Lattice Binding Energy ($E_b$) Partitioning
In traditional BCA codes, secondary recoils are often artificially spawned at the projectile's trajectory apex $\vec{r}_{\text{proj}}$, ignoring the impact parameter offset $b$. In this engine:
1. **True Lattice Site Recoil Birth:** Recoil particles originate at the exact 3D coordinates of the struck atom $\vec{r}_{\text{atom}} = \vec{r}_{\text{proj}} + \Delta x \hat{\mathbf{u}} + \vec{b}$, correctly reproducing the spatial orientation of Replacement Collision Sequences (RCS) along close-packed lattice rows.
2. **Lattice Binding Energy ($E_b$) Partitioning:** When an atom is struck with transfer energy exceeding its directional displacement threshold ($T_k > E_d(\hat{u})$), the atom expends the local lattice binding energy $E_b = \min(E_{\text{coh}}, E_d(\hat{u}))$ to break its equilibrium bonds (Norgett, Robinson, & Torrens, 1975). $E_b$ is deposited as localized thermal spike heat at $\vec{r}_{\text{atom}}$, and the recoil departs into the cascade with kinetic energy:
   $$ E_{\text{recoil}} = T_k - E_b $$
If $T_k \le E_d(\hat{u})$, the struck atom vibrates in place, and all transfer energy $T_k$ is deposited into the local thermal spike grid.

### 1.7 Planar Surface Binding Barrier ($U_s = E_{\text{coh}}$), Sputtering Refraction & Primary Backscattering
Implemented identically across both free-flight and collision steps via the shared surface-crossing handler `handle_front_surface_crossing()`, outward-directed particles crossing the target front surface ($x = \vec{r}\cdot\hat{\mathbf{u}} < 0$ with $u_x = \vec{d}\cdot\hat{\mathbf{u}} < 0$) encounter the planar surface binding barrier $U_s = E_{\text{coh}}$ (Sigmund, *Phys. Rev.* 184, 383, 1969; Robinson & Torrens, *Phys. Rev. B* 9, 5008, 1974):
1. **Primary Ion Backscattering (`is_primary == true`):** Incident projectiles exiting through $x < 0$ immediately terminate and increment the beam backscattering tally (`backscattered_ions` $\to N_{\text{backscattered}}$), bypassing planar host trapping and defect reaction pools.
2. **Secondary Recoil Sputtering ($E_{\perp} = E u_x^2 > U_s$):** The target recoil overcomes the planar potential barrier, loses surface binding energy $E_{\text{out}} = E - U_s$, and refracts away from the surface normal:
   $$ u_{x,\text{out}} = -\sqrt{\frac{E u_x^2 - U_s}{E - U_s}}, \qquad (u_y, u_z)_{\text{out}} = (u_y, u_z) \sqrt{\frac{E}{E - U_s}} $$
   In cumulative mode (`enable_sputter_vacancies = true`), each sputtered recoil increments `sputtered_atoms` ($N_{\text{sputtered}}$). Recoils originating within the surface monolayer ($u_{\text{orig}} - h_{\text{mass}} \le \Delta_{\text{ML}}$, where $\Delta_{\text{ML}} = 1.5\,a_0$ in metals or $1.5\,d_{\text{NN}}$ in diamond Si; evaluated identically whether `--dynamic-surface` is enabled or disabled) are credited directly to `surface_absorbed_vacancies` ($N_{V,\text{surf}}$) without leaving orphan bulk vacancies, while deeper recoils inject a subsurface host `VACANCY` at `Particle::origin_pos` (clamped to depth $\ge 0.25\,a_0$) prior to two-way SRV recombination, preserving exact open-surface host displacement balance.
3. **Specular Reflection ($E u_x^2 \le U_s$):** Sub-threshold recoils lack sufficient normal kinetic energy to escape and undergo specular reflection back into the subsurface ($x = 0, u_x \leftarrow -u_x$), preserving near-surface energy deposition and vacancy generation.

---

## 2. Electronic Stopping & Damage Energy Partitioning

### 2.1 Dual-Mechanism Non-Local & Local Impact-Parameter Electronic Stopping
Electronic excitation losses are partitioned into an equipartition of non-local electron-cloud path friction ($w_{\text{nonloc}} = 0.5$) and local impact-parameter-dependent electronic stopping ($w_{\text{loc}} = 0.5$):

1. **Non-Local Path Friction ($S_e(E)$):**
   Evaluated along the free-flight step $\Delta x$:
   $$ \Delta E_{e,\text{nonloc}} = w_{\text{nonloc}} \cdot S_e(E) \cdot \rho_{\text{atomic}} \cdot \Delta x $$
   where $S_e(E)$ combines velocity-proportional Lindhard-Scharff friction at low energies ($S_{\text{LS}} = k_L \sqrt{E}$) with relativistic Bethe-Bloch stopping ($S_{\text{BB}}$) via Biersack-Varelas harmonic interpolation:
   $$ \frac{1}{S_e(E)} = \frac{1}{S_{\text{LS}}(E)} + \frac{1}{S_{\text{BB}}(E)} $$
   To capture the bandgap/conduction plasmon cutoff in low-energy cascades, a smooth threshold cutoff factor is applied at $E_{\text{th},e} = 5.0\text{ eV}$:
   $$ f_{\text{cutoff}}(E) = \begin{cases} 0, & E \le E_{\text{th},e} \\ \tanh^2\left(\frac{E - E_{\text{th},e}}{5.0}\right), & E > E_{\text{th},e} \end{cases} $$

2. **Local Impact-Parameter-Dependent Loss (Oen-Robinson Model):**
   At each collision vertex, the projectile penetrates deeply into the target atom's electron shell. Following Oen & Robinson (1976), the localized electronic loss depends exponentially on the distance of closest approach $r_{\min}$:
   $$ \Delta E_{e,\text{loc}}(E, r_{\min}) = w_{\text{loc}} \cdot \frac{0.045 \, \alpha^2}{2\pi a_U^2} S_e(E) \exp\left(-\frac{\alpha \, r_{\min}}{a_U}\right) $$
   where $a_U$ is the ZBL universal screening length and $\alpha = 0.3$. This reproduces the anomalously low electronic energy loss of channeled ions (which stay at large $r_{\min}$ from channel walls) compared to random unchanneled trajectories.

### 2.2 Lindhard Damage Energy Partitioning
The fraction of PKA energy $E_{PKA}$ converted into nuclear motion (damage energy $\hat{E}_{dam}$) rather than lost to electronic excitation is determined via Robinson's formulation of the Lindhard partition function:
$$ \hat{E}_{dam} = \frac{E_{PKA}}{1 + k_L \cdot g(\varepsilon)} $$
where dimensionless reduced energy $\varepsilon$ and function $g(\varepsilon)$ are:
$$ \varepsilon = \frac{E_{PKA}}{86.931 \cdot Z_1 \cdot Z_2 \cdot (Z_1^{2/3} + Z_2^{2/3})^{1/2} \left(\frac{M_1 + M_2}{M_2}\right)} $$
$$ g(\varepsilon) = 3.4008\, \varepsilon^{1/6} + 0.40244\, \varepsilon^{3/4} + \varepsilon $$

---

## 3. Target Crystallography & Anisotropic Thresholds

### 3.1 Crystal Lattice Representation & Debye-Waller Thermal Vibration
For crystalline targets, atoms occupy discrete 3D unit cell sites defined dynamically according to the crystal system:
- **Body-Centered Cubic (BCC):** 2-atom basis: $(0,0,0)$ and $(\frac{1}{2}, \frac{1}{2}, \frac{1}{2})a_0$.
- **Face-Centered Cubic (FCC):** 4-atom basis: $(0,0,0)$, $(\frac{1}{2}, \frac{1}{2}, 0)a_0$, $(\frac{1}{2}, 0, \frac{1}{2})a_0$, and $(0, \frac{1}{2}, \frac{1}{2})a_0$.
- **Diamond Cubic (e.g. Si, Ge, C):** 8-atom basis comprising the 4 FCC sites plus 4 basis sites shifted by $(\frac{1}{4}, \frac{1}{4}, \frac{1}{4})a_0$.
- **Hexagonal Close-Packed (HCP, e.g. Ti, Zr, Mg):** 4-atom basis within an orthorhombic unit cell of dimensions $(a_0, \sqrt{3}a_0, c_0)$: $(0,0,0)$, $(\frac{1}{2}a_0, \frac{\sqrt{3}}{2}a_0, 0)$, $(\frac{1}{2}a_0, \frac{\sqrt{3}}{6}a_0, \frac{1}{2}c_0)$, and $(0, \frac{\sqrt{3}}{3}a_0, \frac{1}{2}c_0)$.

Thermal vibrations are incorporated via a 3D Gaussian displacement based on the analytical Debye-Waller 1D RMS thermal vibration amplitude $u_1$ (Gemmell, 1974):
$$ \vec{r}_{atom} = \vec{R}_{node} + \Delta\vec{r}_{th}, \quad \Delta\vec{r}_{th} \sim \mathcal{N}(0, u_1^2 \mathbf{I}) $$
where the quantum + thermal 1D RMS displacement $u_1$ is:
$$ u_1 = \sqrt{\frac{3 \hbar^2}{M k_B \Theta_D} \left[ \frac{\Phi(x)}{x} + \frac{1}{4} \right]} = 12.0615 \sqrt{\frac{1}{M \Theta_D} \left[ \frac{\Phi(x)}{x} + \frac{1}{4} \right]} \text{ \AA}, \quad x = \frac{\Theta_D}{T} $$
The Debye function $\Phi(x) = \frac{1}{x} \int_0^x \frac{t dt}{e^t - 1}$ is evaluated via 64-point numerical quadrature. For $T \to 0\text{ K}$, the term $\frac{1}{4}$ preserves zero-point vibrational motion ($u_1 = \sqrt{3\hbar^2 / 4 M k_B \Theta_D}$), while at high temperatures ($T \gg \Theta_D$), $u_1 \propto \sqrt{T}$. At $T = 300\text{ K}$, this yields $u_1 = 0.0617\text{ \AA}$ for $\alpha$-Fe ($\Theta_D = 470\text{ K}$) and $u_1 = 0.0394\text{ \AA}$ for W ($\Theta_D = 400\text{ K}$), eliminating the $>50\%$ thermal overestimation of prior heuristics.

### 3.2 Anisotropic Displacement Threshold $E_d(\hat{u})$
The threshold displacement energy $E_d$ depends strongly on recoil direction $\hat{u} = (\hat{u}_x, \hat{u}_y, \hat{u}_z)$ due to crystallographic close-packed row channeling:
$$ E_d(\hat{u}) = E_{d,min} \cdot f_{aniso}(\hat{u}) $$

For BCC lattices (Fe, W, Mo):
$$ f_{BCC}(\hat{u}) = 1.0 + c_{100} (\hat{u}_x^4 + \hat{u}_y^4 + \hat{u}_z^4) + c_{111} (\hat{u}_x^2 \hat{u}_y^2 + \hat{u}_y^2 \hat{u}_z^2 + \hat{u}_z^2 \hat{u}_x^2) $$
where $E_d$ reaches its minimum along $\langle 100 \rangle$ and $\langle 111 \rangle$ crowdion propagation directions.

### 3.3 Damage-Aware Ballistic Dechanneling (Cumulative Mode)
During sequential high-dose irradiation (`run_cumulative`), `CrystallineTarget::get_collision_partners()` queries the `PersistentDefectRegistry` in real time ($O(1)$ spatial voxel hash) to couple accumulated lattice disorder directly to ballistic ion channeling (Quaglieri et al., *NIMB* 413, 2017; Hobler et al., *NIMB* 393, 2016):
1. **Vacancy Site Skipping:** Ideal unit-cell basis sites residing within $0.25 a_0$ of an active registered vacancy (`has_vacancy_at`) are omitted from collision candidate generation.
2. **Dislocation Loop Static Strain Field ($u_{\text{static}}$):** Pre-existing defect clusters ($S \ge 4$) distort surrounding crystal rows via regularized long-range elastic dipole displacement fields, superimposing a dimensionally consistent ($\text{\AA}^2$) static mean-square displacement onto the Debye-Waller thermal vibration amplitude:
   $$ u_{\text{static}}^2(\vec{r}) = \sum_{c} \frac{\left(\alpha_{\text{disl}} \, |\vec{b}_c| \, r_{d,c}^2\right)^2}{\left(d_c^2 + r_{d,c}^2 + a_0^2\right)^2}, \qquad u_{\text{eff}}(\vec{r}) = \sqrt{u_{\text{thermal}}^2 + \min\!\left(u_{\text{static}}^2(\vec{r}),\; 0.25\,a_0^2\right)} $$
   where $\alpha_{\text{disl}} = 0.15$. Regularizing the denominator with $r_{d,c}^2 + a_0^2$ bounds the loop-core variance at $u_{\text{static}}^2(0) \le (\alpha_{\text{disl}}|\vec{b}_c|)^2$ for arbitrary loop radii $r_{d,c}$ while recovering the exact $1/r^4$ far-field elastic dipole decay.
3. **Off-Lattice Interstitial Channel Obstruction:** Active unclustered and clustered self-interstitial atoms residing within the local search box (`query_interstitials_in_box`) are injected directly as off-lattice collision partners inside open crystallographic channels, inducing realistic high-fluence dechanneling and shortening high-dose implantation tails.

---

## 4. Subcascade Fragmentation & The Replacement Collision Sequence Splitting Threshold

### 4.1 Physical Origin of the Acoustic Blast Splitting Threshold ($\mu = N_{\text{blast}} E_{d,avg}$)
Molecular Dynamics studies establish that collision cascades do not remain a single contiguous entity indefinitely; above a characteristic transition energy $\mu$, they shatter into distinct, isolated subcascades:
$$ \mu = N_{\text{blast}} \cdot E_{d,avg} $$

```
                       CASCADE ENERGY REGIMES
   E < μ (N_blast Ed)                           E >= μ (N_blast Ed)
┌──────────────────┐               ┌───────────────┐     ┌───────────────┐
│  Single Compact  │  ─────────>   │ Subcascade A  │ ··· │ Subcascade B  │
│   Thermal Spike  │               │ (Independent) │     │ (Independent) │
│  (No Splitting)  │               │    (E >= μ)   │     │    (E >= μ)   │
└──────────────────┘               └───────────────┘     └───────────────┘
```

**Replacement Collision Sequence (RCS) Derivation:**
A localized thermal spike acts as an acoustic piston, launching a supersonic compressive blast wave into the solid lattice. The critical core population $N_{\text{blast}}$ is derived from the physical reach of Replacement Collision Sequences (RCSs) along the closest-packed lattice directions ($\langle 111 \rangle$ in BCC, $\langle 110 \rangle$ in FCC, and $\langle 11\bar{2}0 \rangle$ in HCP):
$$ L_{\text{RCS}} = 3.5\, d_{\text{NN}} \implies N_{\text{blast}} = \frac{\frac{4}{3}\pi L_{\text{RCS}}^3}{\Omega} $$
Stable Frenkel pair separation along close-packed chains initiates when the primary knock-on atom at the cascade core boundary ($x=0$) overcomes the interatomic saddle-point potential barrier at $x = 0.5 d_{\text{NN}}$ to replace the first neighboring atom at $x = 1.0 d_{\text{NN}}$. Two subsequent in-line replacement hops carry kinetic energy forward through lattice sites at $x = 2.0 d_{\text{NN}}$ and $x = 3.0 d_{\text{NN}}$, and the terminal displaced recoil is ejected past the third site to relax into a stable interstitial crowdion or split dumbbell centered halfway between lattice planes at $x = 3.5 d_{\text{NN}}$ (midway between sites 3 and 4). Under ambient conditions ($300\text{ K}$) and cascade-induced thermal disorder, thermal defocusing limits the effective sequence propagation length to $L_{\text{RCS}} = 3.5 d_{\text{NN}}$.

- **BCC Metals (Fe, W, Ta, Cr, Mo, V, Nb):**
  With atomic volume $\Omega_{\text{BCC}} = \frac{4}{3\sqrt{3}} d_{\text{NN}}^3$, the effective blast core contains:
  $$ N_{\text{blast}}^{\text{BCC}} = \sqrt{3}\pi (3.5)^3 \approx 233\text{ atoms} $$
  Yielding $\mu = 233 \cdot E_{d,avg}$ ($9.32\text{ keV}$ for Fe, $20.97\text{ keV}$ for W, $15.15\text{ keV}$ for Mo).
- **FCC & HCP Metals (Cu, Ni, Al, Pt, Au, Ti, Zr):**
  With close-packed atomic volume $\Omega_{\text{CP}} = d_{\text{NN}}^3 / \sqrt{2}$, the blast core contains:
  $$ N_{\text{blast}}^{\text{CP}} = \frac{4\sqrt{2}\pi}{3}(3.5)^3 \approx 254\text{ atoms} $$
  Yielding $\mu = 254 \cdot E_{d,avg}$ ($7.62\text{ keV}$ for Cu, $8.38\text{ keV}$ for Ni, $6.86\text{ keV}$ for Al). The $+9\%$ increase directly reflects the higher atomic packing fraction ($\eta_{\text{CP}}/\eta_{\text{BCC}} = 0.7405/0.6802$).

Physically, $\mu$ represents the energy at which the expanding acoustic pulse can sustain a compressive stress exceeding the theoretical lattice cohesive and shear strength over a minimum stable core volume containing $N_{\text{blast}}$ atoms.
- **$E < \mu$:** Energy is fully absorbed within the local acoustic envelope, creating a single compact molten core without subcascade branching.
- **$E \ge \mu$:** The localized stress field induces hydrodynamic bifurcation into autonomous subcascades, each centered at its respective center-of-energy centroid.

### 4.2 Local Molten Phase Criterion & Conserved 3D Gaussian Thermal Diffusion
Grid cells ($V_{cell} = a_0^3$) undergo local thermal melting when accumulated kinetic energy exceeds the ambient-temperature-referenced thermodynamic melting enthalpy:
$$ E_{cell} \ge E_{melt}(T_{\text{ambient}}) = N_{atoms/cell} \cdot \left[ 3\, k_B \max\!\left(0,\, T_m - T_{\text{ambient}}\right) + 1.15\, k_B T_m \right] $$
where $3 k_B \max(0, T_m - T_{\text{ambient}})$ represents Dulong-Petit sensible heating from the actual target temperature $T_{\text{ambient}}$ (`config.temperature_K`) up to the melting point $T_m$, and $1.15 k_B T_m$ is Richard's rule latent heat of fusion ($\Delta H_m$). At $T_{\text{ambient}} = 300\text{ K}$ this reproduces the standard room-temperature baseline, whereas at elevated temperatures (e.g., $900\text{ K}$ in $\alpha$-Fe, $-27\%$ lower $E_{melt}$) molten thermal-spike volumes expand physically without ever dropping below the strictly positive latent-heat floor.

To bridge discrete BCA energy deposition with continuum pseudo-MD thermal equilibration during the $\sim 0.3\text{ ps}$ thermal spike lifetime (Vineyard, 1976; Finnis et al., 1991):
1. **3D Gaussian Heat Diffusion Kernel:** Deposited energy is smoothed across neighboring cells via a normalized $3 \times 3 \times 3$ Gaussian diffusion filter ($\sigma_{\text{th}} = 0.65 a_0$):
   $$ E_{\text{smooth}}(\vec{r}) = \sum_{\Delta \vec{r} \in \{-1, 0, 1\}^3} E_{\text{raw}}(\vec{r} + \Delta \vec{r}) \cdot \frac{\exp\left(-\frac{|\Delta \vec{r}|^2}{2\sigma_{\text{th}}^2}\right)}{\sum_{\Delta \vec{r}'} \exp\left(-\frac{|\Delta \vec{r}'|^2}{2\sigma_{\text{th}}^2}\right)} $$
2. **Electron-Phonon Coupling Damping:** Kinetic energy converted into lattice thermal vibrations is modulated by electron-phonon coupling efficiency $\eta_{e\text{-ph}} = 0.92$, accounting for heat dissipation into conduction electrons in metallic lattices (Finnis et al., 1991).
3. **Conserved Subcascade Damage Energy:** The smoothing pass eliminates artificial 1-voxel discretization shot noise and hollow core perforations when identifying connected molten domains and performing topological peeling, while the total integrated nuclear damage energy $T_d$ of each subdomain is strictly conserved for the Arc-dpa defect tally.

---

## 5. Arc-dpa Baseline Defect Production Model

### 5.1 NRT Baseline Defect Equation
The traditional Norgett-Robinson-Torrens (NRT) standard calculates Frenkel pair production $N_{NRT}$ as:
$$ N_{NRT}(T_d) = \begin{cases} 0, & T_d < E_d \\ 1, & E_d \le T_d < 2.5 E_d \\ \frac{0.8\, T_d}{2 E_d}, & T_d \ge 2.5 E_d \end{cases} $$

### 5.2 Athermal Recombination Correction ($\xi$)
In dense cascades, extensive in-cascade recombination during the thermal spike cooling phase reduces surviving defects. The **Arc-dpa** model introduces the defect production efficiency function $\xi(T_d)$:
$$ \xi(T_d) = \frac{1 - c_{arc}}{(2.5 E_d)^{b_{arc}}} T_d^{b_{arc}} + c_{arc} $$

The net baseline Frenkel pairs generated by a subcascade with damage energy $T_d$ is:
$$ N_{arc-dpa}(T_d) = N_{NRT}(T_d) \cdot \xi(T_d) = \left(\frac{0.8\, T_d}{2 E_d}\right) \left[ \frac{1 - c_{arc}}{(2.5 E_d)^{b_{arc}}} T_d^{b_{arc}} + c_{arc} \right] $$
where:
- $b_{arc} < 0$: Governs the rate of defect recombination as cascade energy increases.
- $c_{arc}$: Asymptotic efficiency plateau at high energy.

### 5.3 Super-Threshold Ballistic Displacement Gating (Sub-Threshold Phonon Guard)
Under low-energy light-ion irradiation (e.g., $0.1\text{–}0.5\text{ keV He}\to\text{W}$ where $T_{\max} \le E_{d,\min}$), summing many sub-threshold nuclear phonon transfers ($T_k < E_d(\hat{\mathbf{u}})$) across a cascade would exceed $E_{d,\text{avg}}$ in integrated damage energy $T_d$ even though zero binary collisions crossed the directional displacement threshold. `CascadeEngine::simulate_cascade()` therefore records the exact integer count of super-threshold binary displacements `num_ballistic_displacements` ($T_k > E_d(\hat{\mathbf{u}})$) per ion, and both `run()` and `run_cumulative()` cap total subcascade Frenkel-pair generation across the cascade by `rem_ballistic_disp`:
$$ \sum_{\text{sub}} N_{d,\text{sub}} \le N_{\text{disp}}^{\text{ballistic}} $$
This guarantees strictly zero spurious Frenkel-pair creation in purely sub-threshold cascades while leaving super-threshold cascades unaltered (since $N_{\text{arc-dpa}} \le N_{\text{NRT}} \le N_{\text{disp}}^{\text{ballistic}}$ above threshold).

### 5.4 Local-Gated Near-Threshold Accounting ($E_{d,\min} \le E_{\text{sub}} < E_{d,\text{avg}}$, Single-Cascade Mode)
In single-cascade mode (`CascadeEngine::run()`), when a subdomain's integrated damage energy lies in the anisotropic near-threshold band $E_{d,\min} \le E_{\text{sub}} < E_{d,\text{avg}}$ (e.g., $0.1\text{ keV W}\to\text{W}$ where $E_{d,\min} = 41\text{ eV}$, $E_{d,\text{avg}} = 90\text{ eV}$, and $T_d \approx 89.9\text{ eV}$), evaluating scalar NRT strictly at $E_{d,\text{avg}}$ would yield zero despite genuine directional recoil displacements along soft crystallographic axes ($\langle 100\rangle$ in BCC). `ThermalSpikeGrid` therefore records per-subdomain super-threshold displacement counts (`SubdomainInfo::ballistic_displacements`). A subdomain in $[E_{d,\min}, E_{d,\text{avg}})$ produces a near-threshold Frenkel pair **only** when `sub.ballistic_displacements > 0` (preventing global-counter bleed into sub-threshold fragments at $0.5\text{–}5\text{ keV}$):
- **Directional Crystals (`BCC`, `FCC`, `DIAMOND`):** Deterministic $1.0\text{ FP}$ (the directional threshold $E_d(\hat{\mathbf{u}})$ has already been passed locally).
- **Isotropic Targets (`HCP`, `AMORPHOUS`):** Smooth linear ramp $p_{\text{nt}} = (E_{\text{sub}} - E_{d,\min}) / (E_{d,\text{avg}} - E_{d,\min})$ sampled via Bernoulli trial.

### 5.5 Covalent Semiconductor Sub-Molten Discrete Recoil Accounting (Single-Cascade Mode)
In low-density diamond-cubic semiconductors (`Si`, $Z=14$, `BondingType::COVALENT_SEMICONDUCTOR`), sparse cascades deposit $\sim 70\text{–}80\%$ of their nuclear damage energy in isolated recoil cells that remain below the local thermal-spike melting enthalpy $E_{m,\text{atom}}(T)$ (`0.879 eV/atom` at $300\text{ K}$). In single-cascade `CascadeEngine::run()`, `ThermalSpikeGrid::collect_sub_molten_cells()` collects non-molten cells with $E_{\text{raw}} \ge E_{d,\min}$ ($12.5\text{ eV}$ for Si) and computes discrete local NRT/arc-dpa Frenkel pairs subject to:
1. **Zero Double-Counting Global Energy Cap:** Total sub-molten energy is strictly bounded by $E_{\text{cap}} = \max(0, E_{\text{raw,tot}} - \sum E_{\text{molten}})$ and capped by the remaining cascade ballistic displacement budget `rem_ballistic_disp`.
2. **SRV-Safe Integer Interstitial Offset:** Each sub-molten vacancy is placed at its recoil cell $(i,j,k)$, while its companion interstitial is placed at a random 6-neighbor adjacent unit cell ($\pm 1\,a_0 = 5.431\text{ \AA} > r_{\text{SRV}} = 4.345\text{ \AA}$ in Si), avoiding artificial same-cell `{0,0,0}` spontaneous self-annihilation while preserving genuine cross-cell recombination in dense overlap zones.

*(Note: `run_cumulative()` continues to track covalent sub-molten energy directly through the 3D `AmorphizationField` nuclear energy deposition and defect ingestion pipeline, leaving all cumulative `Ar -> Si` and `He -> Si` benchmarks bit-identical.)*

*Threshold and Arc-dpa Parameter Provenance:* Built-in directional displacement thresholds for benchmarked metals (`Fe: 17/40 eV`, `Cu: 20/30 eV`, `W: 41/90 eV`) match the Konobeyev et al. (2017) minimum and ASTM/average evaluations; when paired with Nordlund et al. (2018) Table 1 arc-dpa coefficients (`Fe: -0.568, 0.286`; `Cu: -0.548, 0.1177`; `W: -0.564, 0.119`), note that Nordlund et al. fitted Cu at $E_d = 33\text{ eV}$ and W at $E_d = 70\text{ eV}$ (for $0.1\text{–}2.0\text{ keV He}\to\text{W}$, $T_{\max} \le 166.8\text{ eV} < 2.5 E_{d,\text{avg}} = 225\text{ eV}$, so the high-energy $(b,c)$ branch is never entered). For diamond-cubic Si (`Ed_min = 12.5`, `Ed_avg = 20.0 eV`), `b = -0.50, c = 0.97` represents a high-survival covalent-semiconductor equivalent capturing minimal in-cascade thermal recombination.

---

## 6. Universal Intrinsic Thermodynamic Scaling Laws

Instead of relying on empirical scaling constants ($A/\text{keV}^{1/3}$), morphological features are derived directly from the fundamental thermodynamic and acoustic properties of the host material.

```
       CORE / VACANCY POOL                ACOUSTIC SHOCK SHELL
       ┌──────────────────┐               ┌──────────────────┐
       │   Molten Core    │               │  Acoustic Shell  │
       │    Radius σ_v    │               │     Radius R_s   │
       │                  │               │     Width σ_i    │
       └──────────────────┘               └──────────────────┘
                 │                                  │
    σ_v = k_v · (E / ρ E_coh)^(1/3)            R_s = σ_v
                                               σ_i = b · C_s · T_m
```

### 6.1 Molten Core Radius ($\sigma_v$)
The core radius $\sigma_v$ scales with the volumetric energy density required to overcome cohesive bonding $E_{coh}$:
$$ \sigma_v = k_v \left( \frac{E_{sub}}{\rho_{atomic} \cdot E_{coh}} \right)^{1/3} $$
where:
- $\rho_{atomic}$: Atomic number density ($\text{atoms/\AA}^3$).
- $E_{coh}$: Cohesive energy per atom ($\text{eV/atom}$).
- $k_v = 0.58$: Universal dimensionless core expansion constant.

### 6.2 Discrete Clustered Interstitial Shell & Shifted Log-Normal Radial Discretization
Rather than continuous spatial angular modulation $E_d(\hat{u})$ that distorts the shell into an unphysical continuous polyhedron ("sea urchin"), the interstitial distribution combines an isotropic baseline core boundary $\sigma_v$ with a **size-dependent shifted log-normal radial distribution** discretized into 1D crystallographic jump bins:
$$ \Delta r_{\text{bin}} = d_{\text{NN}} = \begin{cases} \frac{\sqrt{3}}{2} a_0 & (\text{BCC: } \langle 111 \rangle) \\ \frac{\sqrt{2}}{2} a_0 & (\text{FCC: } \langle 110 \rangle) \end{cases} $$

The radial coordinate beyond the molten core $x = r - \sigma_v > 0$ follows a log-normal probability density:
$$ P(x; \mu(n), \sigma) = \frac{1}{x \sigma \sqrt{2\pi}} \exp\left(-\frac{(\ln x - \mu(n))^2}{2\sigma^2}\right), \quad \sigma = 0.25 $$
where the characteristic mode $x_0(n) = \exp(\mu(n) - \sigma^2)$ shifts smoothly as a function of cluster size $n \in [1, 6]$:
$$ \ln x_0(n) = \ln(\Delta R_{\text{glide}}) - \frac{n - 1}{5} \ln\left(\frac{\Delta R_{\text{glide}}}{a_0}\right) $$
- **Single Interstitials ($n = 1$):** Peak at $x_0(1) = \Delta R_{\text{glide}}$, capturing ballistic/dynamic crowdion 1D glide reach.
- **Large Clusters / Loops ($n \ge 6$):** Peak at $x_0(6) = a_0$, capturing collective in-situ collapse at the high-density shockwave extrusion front ($\sigma_v + a_0$).
- **Intermediate Clusters ($n = 2 \sim 5$):** Monotonically interpolated between $\Delta R_{\text{glide}}$ and $a_0$.

#### Primary Parameter vs. Dimensionless Scaler
1. **Primary Parameter ($\Delta R_{\text{glide}}$, $\text{\AA}$):** Defines the characteristic mode $x_0(1)$ of single crowdion penetration measured from atomistic Wigner-Seitz Frenkel pair spatial separation in MD simulations ($\Delta R_{\text{glide}} \equiv \max(L_{\text{sep}}^{\text{WS}}) - L_{\text{baseline}}$).
2. **Auxiliary Dimensionless Scaler ($k_i^{\text{1D}}$):** Retained for theoretical scaling comparisons and backward compatibility:
   $$ k_i^{\text{1D}} \equiv \frac{\Delta R_{\text{glide}}}{a_0} \cdot \frac{E_{m,\text{1D}}}{E_{d,\min}} \iff \Delta R_{\text{glide}} = k_i \cdot a_0 \frac{E_{d,\min}}{E_{m,\text{1D}}} $$

#### Inside-Out Spatial Placement & Spherical Exclusion Cones
To prevent artificial coaxial defect overlap and model elastic sweep-up (Bacon et al., *JNM* 2003; Dudarev, *PRB* 2002):
1. **Cluster Size Partitioning:** Budget $N_{\text{SIA}}$ is decomposed via power-law $P(s) \propto s^{-1.7}$ (Bacon et al., 2000) for baseline cascades, plus overlap-induced giant dislocation loops ($s \ge 6$) on collision planes.
2. **Angular Exclusion Cone:** Each cluster of size $n$ subtends an exclusion half-angle:
   $$ \theta_{\text{excl}}(n) = \arcsin\left(\min\left(0.95, \frac{r_{\text{loop}}(n)}{R(n)}\right)\right), \quad r_{\text{loop}}(n) = a_0 \sqrt{\frac{n}{\pi \sqrt{3}}} $$
3. **Sequential Placement:** Largest clusters ($n \ge 6$) are placed first on collision planes; smaller clusters and monomers ($n=1$) fill unobstructed solid angles satisfying $\hat{u}_i \cdot \hat{u}_j < \cos(\theta_i + \theta_j)$. Dense packing conflicts automatically coalesce into loop coalescence.

#### Layered Defaults & Bidirectional Synchronization Strategy
1. **Core Engine Global Default (`SimulationConfig`):** $\Delta R_{\text{glide}} = 0.0\text{ \AA}$, $k_i = 0.00$ ($\implies R_s(\hat{u}) = \sigma_v$). Baseline simulations remain strictly anchored to isotropic energy conservation and Arc-dpa yield.
2. **Material-Specific Benchmarks (`MaterialDatabase` & `elements_db.py`):** Calibrated across 9 nuclear metals via pure single-Frenkel-pair MD simulations:
   - **BCC Metals:** Fe ($6.05\text{ \AA}$, $k_i = 0.0050$), W ($15.05\text{ \AA}$, $k_i = 0.0023$), Mo ($7.94\text{ \AA}$, $k_i = 0.0015$), Ta ($8.58\text{ \AA}$, $k_i = 0.0016$), V ($3.90\text{ \AA}$, $k_i = 0.0015$).
   - **FCC Metals:** Cu ($5.46\text{ \AA}$, $k_i = 0.0091$), Ni ($5.44\text{ \AA}$, $k_i = 0.0101$), Pt ($5.23\text{ \AA}$, $k_i = 0.0024$), Au ($6.25\text{ \AA}$, $k_i = 0.0027$).
3. **CLI Implementation (`bca_simulator`):** Ingests `--r-glide <val>` as primary, while supporting legacy positional arguments and `--ki <val>`.

### 6.3 Acoustic Boundary Layer Width ($\sigma_i$)
The thickness of the acoustic shock envelope $\sigma_i$ scales with the speed of sound $C_s$ and melting temperature $T_m$:
$$ \sigma_i = (b \cdot 10^{-6}) \cdot C_s \cdot T_m $$
where:
- $C_s$: Longitudinal speed of sound ($\text{m/s}$).
- $T_m$: Melting temperature ($\text{K}$).
- $b = 0.11$: Universal shockwave scaling constant.
- Gives $\sigma_i \approx 1.19\text{ \AA}$ for Fe ($C_s = 5950\text{ m/s}$), and $\sigma_i \approx 2.12\text{ \AA}$ for W ($C_s = 5220\text{ m/s}$).

---

## 7. Intra-Subdomain Overlap & Kinetic Shockwave Trapping

When complex subcascades develop multiple internal topological lobes, intra-subdomain interference governs the spatial defect distribution.

### 7.1 Exact 3D Euclidean Distance Transform (EDT), Saddle Check & Iterative Center Coalescence
For each connected molten domain $C_s$, the exact squared Euclidean distance field to the nearest non-molten exterior voxel is computed in $\mathcal{O}(N)$ linear time via three separable 1D lower parabolic envelope passes (Felzenszwalb & Huttenlocher, *Theory of Computing* 8, 2012):
$$ D^2(\vec{r}) = \min_{\vec{b} \notin C_s} \|\vec{r} - \vec{b}\|_2^2, \qquad \delta(\vec{r}) = \sqrt{D^2(\vec{r})} $$
Multi-lobe topological centers $\vec{c}_j$ are extracted as connected-plateau regional maxima of $D^2(\vec{r})$ and filtered through three geometric/thermodynamic validation steps (Calder et al., *Philos. Mag.* 90, 863, 2010):
1. **Inscribed-Sphere Overlap Suppression:** Two candidate centers $\vec{c}_A, \vec{c}_B$ whose inscribed spheres overlap ($\|\vec{c}_A - \vec{c}_B\|_2 \le \delta(\vec{c}_A) + \delta(\vec{c}_B)$) belong to the same core body; the shallower peak is suppressed.
2. **Topological & Thermal Saddle Necking Check:** Along the line segment $\vec{r}(t) = (1-t)\vec{c}_A + t\vec{c}_B$, distinct shock lobes must exhibit both a $\ge 40\%$ geometric waist constriction ($\min_t \delta(\vec{r}(t)) \le 0.60 \min(\delta_A, \delta_B)$) and a genuine thermal energy saddle drop ($\min_t E_{\text{smooth}}(\vec{r}(t)) \le 0.70 \min(E_A, E_B)$).
3. **Iterative Closest-Pair Dual-Core Coalescence ($D < \max(2\sigma_v, 2.5 a_0)$):** Surviving centers are iteratively unified (closest-pair first) until all remaining pairs satisfy $|\vec{c}_A - \vec{c}_B| \ge \max(2\sigma_v, 2.5 a_0)$:
   $$ \text{While } \exists (A, B) = \arg\min |\vec{c}_A - \vec{c}_B| < \max(2\sigma_v, 2.5 a_0) \implies \vec{c}_{\text{merged}} = \frac{1}{2} (\vec{c}_A + \vec{c}_B) $$
This eliminates discrete grid ripples in single-core cascades ($E_{\text{sub}} < \mu$) while preserving genuine multi-lobe shockwave bifurcation at high energies ($E_{\text{sub}} \ge \mu$).

### 7.2 Partition-Normalized Intra-Subdomain Overlap ($\phi_{\text{intra}}$) & Supercritical $\mu$-Gating
When a connected molten subdomain contains $K \ge 2$ topological lobes, the single-lobe molten core Gaussian width $\sigma_{v,\text{lobe}}$ and the pairwise acoustic shock-shell radius $R_{s,\text{shell}}$ (anchored on the post-coalescence core boundary $\sigma_v$ so $D_{AB} \ge 2\sigma_v$ never collapses the collision annulus even when $\Delta R_{\text{glide}} = 0$) are:
$$ \sigma_{v,\text{lobe}} = \sigma_v \cdot K^{-1/3}, \qquad R_{s,\text{shell}} = \sigma_v + \max(\Delta R_{\text{glide}},\, a_0) $$
The Gaussian core weight of lobe $c$ and the partition-normalized dimensionless overlap degree $\phi_{\text{intra}} \in [0, 1)$ over the molten domain are:
$$ w_{v,c}(\vec{r}) = \exp\left(-\frac{|\vec{r} - \vec{c}|^2}{2\sigma_{v,\text{lobe}}^2}\right), \qquad \phi_{\text{intra}} = \frac{\sum_{\vec{r} \in \text{cells}} \left[ \sum_{c=1}^K w_{v,c}(\vec{r}) - \max_{c} w_{v,c}(\vec{r}) \right]}{\sum_{\vec{r} \in \text{cells}} \sum_{c=1}^K w_{v,c}(\vec{r})} \in [0, 1) $$
Extra Frenkel pair production is soft-gated by the acoustic subcascade splitting threshold $\mu = N_{\text{blast}} E_{d,\text{avg}}$ (activating only for unsplit supercritical thermal spikes $E_{\text{sub}} > \mu$, Setyawan et al., *J. Nucl. Mater.* 462, 329, 2015) and sampled via Stochastic Remainder rounding:
$$ \langle N_{\text{extra}}^{\text{intra}} \rangle = \beta_{\text{intra}} \cdot \left[\max\left(0,\; \frac{E_{\text{sub}} - \mu}{E_{\text{sub}}}\right)\right]^p \cdot \phi_{\text{intra}} \cdot N_{\text{arc}}(E_{\text{sub}}) $$
where $\beta_{\text{intra}} = 18.0$ (`--intra-scalar`) is the calibrated dimensionless intra-subdomain overlap yield scalar (scaling proportionally with `overlap_defect_scalar / 0.25` unless explicitly overridden) and $p = 2.50$ (`--intra-gate-power`) is the supercritical soft-gate exponent.

### 7.3 Decoupled Bisecting-Plane Giant Dislocation Loop Nucleation & Two-Phase Shell Placement
Following the shockwave collision mechanism of Calder et al. (*Philos. Mag.* 90, 863, 2010) and Sand et al. (*EPL* 103, 46003, 2013), primary giant SIA loop nucleation on the bisecting plane is decoupled from extra defect proliferation ($N_{\text{extra}}^{\text{intra}} > 0$):
1. **Phase 1 (Bisecting-Plane Shock-Shell Intersection & Loop Sweeping):** Any pair of lobes $(A, B)$ whose coalesced core-anchored acoustic shells intersect satisfies:
   $$ 2\sigma_v \le D_{AB} < 2 R_{s,\text{shell}} = 2\sigma_v + 2\max(\Delta R_{\text{glide}},\, a_0) $$
   with normalized shell-thickness penetration depth:
   $$ f_{\mathrm{lens}}(D_{AB}) = \mathrm{clamp}\!\left(\frac{2 R_{s,\text{shell}} - D_{AB}}{2\max(\Delta R_{\text{glide}},\, a_0)},\; 0,\; 1\right) \in [0, 1] $$
   Colliding pairs are processed in order of ascending $D_{AB}$ (strongest head-on intersection first), ignoring negligible grazing overlaps ($s_{\text{cand}} < 3$ with $f_{\text{lens}} < 0.20$). A giant interstitial cluster ($s_{\text{giant}} \ge 6$, $\eta_{\text{loop}} = 0.25$) is swept from the subdomain interstitial budget $N_{I,\text{total}}$:
   $$ s_{\text{giant}} = \min\left(N_{\text{rem}},\; \max\left(6,\; \operatorname{round}_{\text{stoch}}\!\left(\eta_{\text{loop}}\, f_{\text{lens}}(D_{AB})\, N_{I,\text{total}}\right) + N_{\text{extra,pair}}^{\text{intra}}\right)\right) $$
   and placed on the bisecting-plane intersection circle centered at $\vec{m} = \frac{1}{2}(\vec{c}_A + \vec{c}_B)$ with radial offset $r_\perp = \sqrt{R_{s,\text{shell}}^2 - (D_{AB}/2)^2} > 0$, selecting an azimuthal site clear of core vacancy voxels and registering angular exclusion cones $\theta_{\text{excl}}(s_{\text{giant}})$ from both lobe centers (with polycrystalline GB ray-cast checks).
2. **Phase 2 (Baseline Power-Law Partition around Lobe Centers):** The remaining interstitial budget $N_{\text{rem}} = N_{I,\text{total}} - \sum s_{\text{giant}}$ is partitioned via `ClusterDistributionEngine::partition_clusters_power_law` ($P(s) \propto s^{-1.7}$, $s \in [1, 6]$) and placed around individual lobe centers $\vec{c}_k$ at radial offsets sampled beyond $\sigma_v$ (`dist_engine.sample_radius(s, sig_v, ...)`) subject to spherical exclusion cones and polycrystalline grain-boundary ray-casting.

---

## 8. Inter-Subdomain Dynamic Acoustic Shell Overlap

```
    Subcascade A (E_A > μ, K_A lobes)       Subcascade B (E_B > μ, K_B lobes)
    ┌──────────────────────────────┐        ┌──────────────────────────────┐
    │ Lobe core σ_{v,lobe}=σ_v K^-1/3       │ Lobe core σ_{v,lobe}=σ_v K^-1/3
    │ Shell [R_{s,lobe} ± 3σ_i]_A  │        │ Shell [R_{s,lobe} ± 3σ_i]_B  │
    └──────────────┬───────────────┘        └──────────────┬───────────────┘
                   │                                       │
                   └──────────────────┐  ┌─────────────────┘
                                      ▼  ▼
                     BOUNDED SHELL-OVERLAP FRACTION φ_shell(s)
                     - Dimensionless φ_shell(s) = V_ov(s) / V_shell(s) ∈ [0, 1]
                     - Saturating salvage f_inter = 1 - exp(-κ φ_shell), κ = 2.0
                     - Joint intra + inter strictly NRT-capped (N_tot <= N_NRT)
                     - Symmetric per-subdomain vacancy & cold-matrix SIA placement
```

### 8.1 Per-Lobe Gated Acoustic Envelope Projection
Only supercritical subcascades ($E_s > \mu = N_{\text{blast}} \cdot E_{d,\text{avg}}$) project active acoustic shells into the surrounding matrix. When a connected molten subdomain $s$ has $K_s \ge 1$ topological lobes (Section 7.1), each lobe projects a volume-conserving **per-lobe** acoustic shell radius rather than the full-subdomain radius:
$$ \sigma_{v,\text{lobe}}(s) = \sigma_v(s)\, K_s^{-1/3}, \qquad R_{s,\text{lobe}}(s) = \sigma_{v,\text{lobe}}(s) + \Delta R_{\text{glide}} $$
A grid cell $\vec{r}$ outside the molten core belongs to the acoustic shell $\mathcal{S}_s$ of subdomain $s$ if any lobe center $\vec{c}_{s,k}$ satisfies:
$$ \max\left(0,\; R_{s,\text{lobe}}(s) - 3\sigma_i\right)^2 \le |\vec{r} - \vec{c}_{s,k}|^2 \le \left(R_{s,\text{lobe}}(s) + 3\sigma_i\right)^2, \quad \vec{r} \notin \text{Core}_s $$
Each unique voxel in $\mathcal{S}_s$ is counted at most once per subdomain (deduplicating self-overlapping lobes within the same subdomain) to obtain total shell volume $V_{\text{shell}}(s) = |\mathcal{S}_s|$ and inter-subdomain overlap volume $V_{\text{ov}}(s) = |\{\vec{r} \in \mathcal{S}_s \mid N_{\text{subs}}(\vec{r}) \ge 2\}|$.

### 8.2 Dimensionless Bounded Salvage, Joint NRT Cap & Symmetric Placement
To guarantee mesh-size invariance and eliminate unbounded multi-hundred-FP tails when thick shells intersect (e.g., high-$T_m$ tungsten at $150\text{ keV}$), inter-subdomain defect generation is formulated as a bounded salvage fraction of the **virgin** athermal recombination pool $\Delta N_{\max}(s) = \max(0,\; N_{\text{NRT}}(E_s) - N_{\text{base,virgin}}(s))$:
$$ \phi_{\text{shell}}(s) = \frac{V_{\text{ov}}(s)}{\max(1,\; V_{\text{shell}}(s))} \in [0, 1], \qquad g_\mu(s) = \left[\max\left(0,\; \frac{E_s - \mu}{E_s}\right)\right]^{p_{\text{inter}}} $$
$$ f_{\text{inter}}(s) = 1 - \exp\!\left(-\kappa_{\text{inter}}\, \phi_{\text{shell}}(s)\right), \qquad \Delta N_{\text{inter}}^{\text{raw}}(s) = \left(\frac{\alpha_{\text{overlap}}}{0.25}\right) \cdot g_\mu(s) \cdot f_{\text{inter}}(s) \cdot \Delta N_{\max}(s) $$
with calibrated defaults $p_{\text{inter}} = 1.0$ (`inter_mu_gate_power`), $\kappa_{\text{inter}} = 2.0$ (`inter_overlap_kappa`), and $\alpha_{\text{overlap}} = 0.25$ (`--overlap-scalar`, disabled for covalent semiconductors where $\alpha_{\text{overlap}} = 0$).

Combined intra- and inter-subdomain production is strictly capped by the physical NRT upper bound on every subdomain:
$$ N_{\text{base,virgin}}(s) + \Delta N_{\text{intra,virgin}}(s) + \Delta N_{\text{inter,virgin}}(s) \le N_{\text{NRT}}(E_s) $$
- **Symmetric Placement:** For each participating subdomain $s$, $\Delta N_{\text{inter}}(s)$ vacancies are placed symmetrically inside its own molten core (respecting $N_V^{\max}$), and $\Delta N_{\text{inter}}(s)$ interstitials are distributed uniformly across its overlapping cold-matrix voxels $\{\vec{r} \in \mathcal{S}_s \mid N_{\text{subs}}(\vec{r}) \ge 2\}$.
- **Cumulative Mode Byggmästar Ordering:** In `CascadeEngine::run_cumulative()`, $\Delta N_{\max}(s)$ and $\Delta N_{\text{inter,virgin}}(s)$ are evaluated strictly on the **virgin** baseline before applying the Byggmästar overlap saturation factor $\eta(s)$ uniformly to the combined virgin sum (`eta * (N_base_virgin + N_intra_virgin + N_inter_virgin)`), preventing high-dose saturation bypass as $\eta \to 0$. Because $E_s \le \mu$ in all low-energy cascades, $g_\mu(s) \equiv 0$ and all low-energy cumulative viscoelastic benchmarks remain bit-identical.

---

## 9. Physical Lattice Density Caps & Exact Integer Mass Conservation

### 9.1 Geometric Defect Density Saturation
To prevent unphysical defect concentrations in spatial overlapping zones, local cell defect densities are bounded by crystal geometry:
$$ N_V(\vec{r}) \le N_V^{max} = \text{round}(\rho_{atomic} \cdot a_0^3) = \text{Atoms per Unit Cell} $$
$$ N_I(\vec{r}) \le N_I^{max} = 3\text{ Interstitials per Cell} $$

For BCC metals ($\text{Fe, W}$), $N_V^{max} = 2$ vacancies per unit cell.

### 9.2 Exact Integer Mass Conservation
Probabilistic sampling evaluates the expected defect assignment $f_j = N_{target} \frac{w_j}{\sum w}$:
$$ n_j = \lfloor f_j \rfloor + \mathcal{B}(1, f_j - \lfloor f_j \rfloor) $$

To eliminate stochastic drift and ensure exact integer thermal-spike conservation ($\sum N_V = \sum N_I = N_{target}$):
- **If $\sum n_j < N_{target}$:** Sort unselected cells by remainder $(f_j - \lfloor f_j \rfloor)$ descending, and increment cells below capacity until $\sum n_j = N_{target}$.
- **If $\sum n_j > N_{target}$:** Sort populated cells by remainder $(f_j - \lfloor f_j \rfloor)$ ascending, and decrement populated cells until $\sum n_j = N_{target}$.

> [!NOTE]
> Above intra-cascade integer normalization conserves Frenkel pairs generated inside the molten thermal spike; global cumulative crystal-plus-boundary balance across an open target surface ($u=0$) is governed by Sections 12.8 and 14.8: $(V_{\text{bulk}} + V_{\text{GB}}) - (I_{\text{bulk}} + I_{\text{GB}}) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}$.

---

## 10. Spherical Spontaneous Recombination Volume (SRV, Closest-Pair Priority)

### 10.1 Spherical Recombination Domain
During cascade thermalization, intense localized strain fields trigger spontaneous, barrierless recombination of nearby Frenkel pairs within a critical separation radius $r_{\text{srv}}$. The engine models the Spontaneous Recombination Volume (SRV) as an isotropic sphere of radius $r_{\text{srv}} \le \sqrt{3} a_0$ (corresponding to spontaneous recombination volumes of $\sim 50\text{--}80$ atomic volumes in DFT calculations):

$$ \mathcal{S}_{\text{srv}}(\vec{r}) = \left\{ \vec{r} + \Delta\vec{r} \;\middle|\; |\Delta\vec{r}| \le r_{\text{srv}} = \min(r_{\text{srv}}, \sqrt{3} a_0) \right\} $$

Offsets $\Delta\vec{r} = (\Delta x, \Delta y, \Delta z)$ are pre-sorted in ascending order of Euclidean distance $|\Delta\vec{r}|^2 = \Delta x^2 + \Delta y^2 + \Delta z^2$:
$$ |\Delta\vec{r}_1| \le |\Delta\vec{r}_2| \le \dots \le |\Delta\vec{r}_K| \le r_{\text{srv}} $$
This eliminates coordinate raster bias (e.g. favoring $-x$ over $+x$), ensuring that mutually closest Frenkel pairs undergo barrierless annihilation first.

### 10.2 Annihilation Algorithm
For every grid cell containing active interstitials ($N_I(\vec{r}_I) > 0$):
$$ \forall \vec{r}_V \in \mathcal{S}_{\text{srv}}(\vec{r}_I) \text{ ordered by } |\vec{r}_V - \vec{r}_I| \text{ ascending, with } N_V(\vec{r}_V) > 0: $$
$$ \Delta N = \min\left(N_I(\vec{r}_I), N_V(\vec{r}_V)\right) $$
$$ N_I(\vec{r}_I) \leftarrow N_I(\vec{r}_I) - \Delta N $$
$$ N_V(\vec{r}_V) \leftarrow N_V(\vec{r}_V) - \Delta N $$
When $N_I(\vec{r}_I) = 0$, search halts immediately. This step culls unstable close Frenkel pairs across both single-event and cumulative simulation modes, replicating the 60–80% in-cascade defect reduction observed in Molecular Dynamics.

---

## 11. Material Parameter Reference Table

The intrinsic properties populated in `MaterialDatabase.cpp` and used across all equations:

| Element | Lattice | $a_0$ (Å) | $\rho_{atomic}$ (Å$^{-3}$) | $E_{d,min}$ (eV) | $E_{d,avg}$ (eV) | $E_{coh}$ (eV) | $E_m^{\text{3D}}$ (eV) | $E_{m,\text{1D}}$ (eV) | $E_m^V$ (eV) | $C_s$ (m/s) | $T_m$ (K) | $b_{arc}$ | $c_{arc}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Iron (Fe)** | BCC | 2.866 | 0.0849 | 17.0 | 40.0 | 4.28 | 0.340 | 0.040 | 0.67 | 5,950 | 1,811 | -0.568 | 0.286 |
| **Tungsten (W)** | BCC | 3.165 | 0.0631 | 41.0 | 90.0 | 8.90 | 0.054 | 0.020 | 1.78 | 5,220 | 3,695 | -0.564 | 0.119 |
| **Chromium (Cr)**| BCC | 2.884 | 0.0833 | 28.0 | 40.0 | 4.10 | 0.120 | 0.030 | 0.95 | 5,940 | 2,180 | -1.000 | 0.370 |
| **Molybdenum (Mo)**| BCC | 3.147 | 0.0645 | 34.0 | 65.0 | 6.82 | 0.083 | 0.020 | 1.30 | 6,290 | 2,896 | -1.000 | 0.460 |
| **Copper (Cu)** | FCC | 3.615 | 0.0849 | 20.0 | 30.0 | 3.49 | 0.120 | 0.120 | 0.71 | 4,760 | 1,358 | -0.548 | 0.118 |
| **Aluminum (Al)**| FCC | 4.049 | 0.0603 | 16.0 | 27.0 | 3.39 | 0.110 | 0.110 | 0.61 | 6,420 | 933.5 | -1.000 | 0.440 |
| **Tantalum (Ta)**| BCC | 3.301 | 0.0556 | 32.0 | 90.0 | 8.10 | 0.020 | 0.020 | 0.70 | 3,390 | 3,290 | -1.000 | 0.720 |

---

## Summary of Universal Simulation Constants
- **Core Volume Scaler ($k_v$):** `0.58`
- **Crowdion Glide Distance ($\Delta R_{\text{glide}}$ & $k_i$):** Layered defaults: global baseline `0.00` ($R_s = \sigma_v$); calibrated database presets (`--auto-r-glide`) e.g. `6.05 Å` (`ki = 0.0050`) for BCC Fe, `15.05 Å` (`ki = 0.0023`) for BCC W ($\Delta R_{\text{glide}} = k_i a_0 E_{d,\min} / E_{m,\text{1D}}$)
- **Shockwave Variance Scaler ($b$):** `0.11` ($\sigma_i = b \times 10^{-6} C_s T_m$)
- **Inter-Subdomain Overlap Defect Scalar (`--overlap-scalar`):** `0.25` (with per-lobe $R_{s,\text{lobe}} = \sigma_v K^{-1/3} + \Delta R_{\text{glide}}$, dimensionless $\phi_{\text{shell}}$, $p_{\text{inter}} = 1.0$, $\kappa_{\text{inter}} = 2.0$, and joint `intra + inter` NRT cap)
- **Supercritical Intra-Subdomain Overlap Yield Scalar ($\beta_{\text{intra}}$, `--intra-scalar`):** `18.0` (dimensionless multiplier for normalized $\phi_{\text{intra}} \in [0, 1)$; scales with `--overlap-scalar / 0.25` when `--intra-scalar` is omitted)
- **Intra-Subdomain Supercritical Gate Exponent ($p$, `--intra-gate-power`):** `2.50`
- **Bisecting-Plane Loop Sweep Fraction ($\eta_{\text{loop}}$, `--intra-loop-eta`):** `0.25`
- **Transition Energy Cutoff ($\mu$):** $N_{\text{blast}} \cdot E_{d,avg}$ ($N_{\text{blast}} = 233$ BCC, $254$ FCC/HCP)
- **Spontaneous Recombination Neighborhood:** Spherical SRV ($r \le \min(r_{\text{srv}}, \sqrt{3} a_0)$), Euclidean-distance ordered
- **Byggmästar Overlap Saturation Constant ($a$):** `0.75`
- **Crowdion Capture Layer ($r_{\text{capture}}$):** `1.5` $a_0$

---

## 12. High-Dose Cumulative Damage & Cross-Event Overlap Kinetics

This section documents the governing physics, microstructural interaction equations, and temporal evolution formulations implemented to model cumulative radiation damage and cascade overlap up to high doses ($10^{-4}$ to $1.0\text{ dpa}$).

```
                     HIGH-DOSE CROSS-EVENT LIFECYCLE
                     
                      Incident Ion Strike (Event N)
                                    │
                                    ▼
                     ┌─────────────────────────────┐
                     │ Ballistic Recoil Cascade    │
                     │  (simulate_cascade, E_dam)  │
                     └──────────────┬──────────────┘
                                    ▼
                     ┌─────────────────────────────┐
                     │ Subcascade Thermal Spikes   │
                     │  (Centers c_k, Radius r_c)  │
                     └──────────────┬──────────────┘
                                    ▼
     ====================== OVERLAP INTERSECTION ======================
     1. Byggmästar Sigmoid Defect Suppression: N_new = eta(r) * N_arc
     2. Molten Spike Cluster Dissolution & Volume-Intersection Shrinkage (ΔS)
     3. Ballistic Crowdion Trapping (R_cap = r_d + 1.5 a_0)
                                    │
                                    ▼
     ================== SYMMETRICAL TWO-WAY SRV ===================
     1. New Interstitials  + Old Vacancies    --> 0   (r <= 3 a_0)
     2. New Vacancy Cores  + Old Interstitials--> 0   (r <= 3 a_0)
                                    │
                                    ▼
                     ┌─────────────────────────────┐
                     │ Update Persistent Registry  │
                     │  (Unbounded 3D Hash Grid)   │
                     └──────────────┬──────────────┘
                                    ▼
     ============== INTER-CASCADE TEMPORAL EVOLUTION ==============
     Elapsed Time: Δt_event = 1 / (Φ · A)  OR  Explicit Δt
     • Analytical Reaction-Diffusion Sink Sweeper
     • Dislocation Loop Coarsening (ΔS_j drained into sinks)
     • Background Diffusional Mutual Recombination (I + V --> 0)
                                    │
                                    ▼
                     Ready for Next Ion Event (N + 1)
```

---

### 12.1 The Multi-Scale Timescale Separation
Cumulative damage represents the interaction of a ballistic cascade with an **aged, partially annealed microstructure** due to the extreme separation of physical timescales:
* **Intracascade Ballistic & Quenching Lifetime:**
  $$\tau_{\text{cascade}} \approx 10^{-13}\text{ to } 10^{-11}\text{ s } (0.1\text{–}10\text{ ps})$$
* **Inter-Cascade Event Interval:**
  The mean time interval $\Delta t_{\text{event}}$ between successive ion strikes intersecting a representative microscopic cross-sectional area $A$ under ion flux $\Phi$ ($\text{ions}\cdot\text{cm}^{-2}\cdot\text{s}^{-1}$) is:
  $$\Delta t_{\text{event}} = \frac{1}{\Phi \cdot A} \sim 10^{-3}\text{ to } 10^2\text{ s}$$

$$\frac{\Delta t_{\text{event}}}{\tau_{\text{cascade}}} \sim 10^8\text{ to } 10^{14}$$

Dynamic cascades never collide simultaneously in real time. High-dose microstructure evolution is strictly governed by the sequential interplay between ballistic quenching, cross-event defect absorption, and inter-cascade thermal annealing.

---

### 12.2 Byggmästar Overlap Defect Suppression Model
When a newly generated subcascade overlaps with pre-existing defect clusters, the generation of surviving Frenkel pairs is suppressed because the molten core quenches against pre-existing sinks. The surviving defect production $N(r)$ as a function of separation distance $r$ from an existing cluster of radius $r_d$ is modeled via the parameter-free analytical formulation of **Byggmästar et al. (2019)**:

$$N(r) = \begin{cases} N_0(S), & r < r_d \\ N_p - [N_p - N_0(S)] \exp\left( - \frac{(r - r_d)^2}{(a \cdot r_c)^2} \right), & r \ge r_d \end{cases}$$

where:
* $N_p$: Primary baseline Frenkel pairs in virgin lattice (Arc-dpa prediction).
* $r_c = \sigma_v = k_v \left( \frac{E_{\text{sub}}}{\rho_{\text{atomic}} E_{\text{coh}}} \right)^{1/3}$: Subcascade molten core radius ($k_v = 0.58$).
* $r_d = \sqrt{\frac{S \cdot \Omega_{\text{atomic}}}{\pi |\vec{b}|}}$: Effective radius of pre-existing dislocation loop of size $S$.
* $a = 0.75$: Universal saturation cutoff constant.
* $N_0(S)$: Defect production at complete concentric overlap ($r = 0$):
  $$N_0(S) = N_p \cdot \max\left(0, 1 - \frac{r_d}{r_c}\right)$$
  When cluster radius exceeds core radius ($r_d \ge r_c$), new Frenkel pair production is completely quenched ($N_0 \to 0$).

The effective subcascade defect generation is:
$$N_d = \lfloor \eta \cdot \left(N_{\text{arc-dpa}}(E_{\text{sub}}) + \Delta N_{\text{intra,virgin}} + \Delta N_{\text{inter,virgin}}\right) + 0.5 \rfloor, \quad \eta = \frac{N(r)}{N_p} \in [0, 1]$$
where both $\Delta N_{\text{intra,virgin}}$ and $\Delta N_{\text{inter,virgin}}$ are evaluated against the virgin recombination pool $\Delta N_{\max} = \max(0, N_{\text{NRT}}(E_{\text{sub}}) - N_{\text{arc-dpa}}(E_{\text{sub}}))$ prior to applying $\eta$, guaranteeing that high-dose Byggmästar saturation ($\eta \to 0$) is never bypassed by shell-overlap salvage.

---

### 12.3 Molten Spike Cluster Dissolution & Deterministic Volume Shrinkage
Pre-existing clusters engulfed by the liquid core ($T \ge T_m$) are not completely annihilated into uncoordinated gas monomers. Instead, cluster evolution follows MD observations [Byggmästar et al., 2019; Gao et al., 1996]:

1. **Full Engulfment ($d + r_d \le r_c$):**
   * If cluster size $S \le 100$ defects, the cluster is absorbed into the molten core, its constituents recombining athermally with core vacancies during recrystallization quench ($\sim 10^{12}\text{ K/s}$).
2. **Partial Overlap ($|d - r_c| < r_d$):**
   * The cluster loses a deterministic fraction of its constituent defects proportional to the geometric intersection volume of the molten sphere ($r_1 = r_c$) and the defect cluster ($r_2 = r_d$) at distance $d$:
     $$V_{\text{intersect}}(r_c, r_d, d) = \frac{\pi (r_c + r_d - d)^2 (d^2 + 2 d r_d - 3 r_d^2 + 2 d r_c + 6 r_d r_c - 3 r_c^2)}{12 d}$$
   * The number of dissolved defects is:
     $$\Delta S = \min\left( S, \left\lfloor \frac{V_{\text{intersect}}}{\frac{4}{3}\pi r_d^3} \cdot S + 0.5 \right\rfloor \right)$$
   * The surviving unmolten remnant ($S_{\text{remnant}} = S - \Delta S$) remains intact with an updated center-of-mass centroid.
3. **Athermal Burgers Vector & Morphology Transitions:**
   Intense transient shear stresses and thermal relaxation along the core boundary trigger Burgers vector rotations in BCC iron and tungsten [Byggmästar et al., 2019]:
   $$\frac{1}{2}\langle 111 \rangle \longleftrightarrow \langle 100 \rangle$$
   $$\text{C}15 \text{ Cluster} \longleftrightarrow \frac{1}{2}\langle 111 \rangle \text{ Dislocation Loop}$$

---

### 12.4 Ballistic Crowdion Interception & 1D Glide Cylinder Trapping
Outside the molten core ($d > r_c$), newly generated ballistic interstitials are captured by pre-existing clusters:
1. **Spherical Capture Envelope:**
   For randomly thermalizing interstitials, the capture radius is:
   $$R_{\text{cap}}(S) = r_d(S) + r_{\text{capture}}, \quad r_{\text{capture}} \approx 1.5 a_0$$
2. **1D Crowdion Cylinder Interception:**
   Glissile $\langle 111 \rangle$ crowdions projected along close-packed rows are captured if their propagation line intersects the projected cross-section of a pre-existing dislocation loop:
   $$\sigma_{\text{1D}} = 2 r_d(S) \cdot \sin(\theta_{\text{glide}})$$
   Captured SIAs increment the target cluster: $S_{\text{new}} = S_{\text{old}} + 1$.

---

### 12.5 Symmetrical Two-Way Spontaneous A-Thermal Recombination (SRV)
Within the Spontaneous Recombination Volume ($r \le r_v \approx 2.5\text{–}3.3 a_0$, corresponding to $v_{\text{rec}} \approx 50\text{–}100\text{ atomic volumes}$), intense localized strain fields trigger barrierless Frenkel pair annihilation:
1. **$I_{\text{new}} + V_{\text{old}} \to 0$:** Newly generated interstitials landing within $r_v$ of pre-existing vacancies undergo immediate annihilation.
2. **$V_{\text{new}} + I_{\text{old}} \to 0$:** Pre-existing interstitials engulfed by the newly formed vacancy-rich depleted core undergo immediate annihilation.

This two-way annihilation enforces strict mass conservation and reproduces the experimental **Schilling-Nakagawa athermal resistivity saturation law** [Schilling et al., 1970; Nakagawa et al., 1974]:
$$\frac{dc_F}{d\phi} = \sigma_d (1 - 2 v_{\text{rec}} c_F) \implies \Delta\rho(\phi) = \Delta\rho_{\text{sat}} \left( 1 - e^{-2 v_{\text{rec}} \sigma_d \phi} \right)$$
where $c_F$ is atomic Frenkel defect concentration and $\Delta\rho_{\text{sat}} = \frac{\rho_{\text{FP}}}{2 v_{\text{rec}}}$.

---

### 12.6 Inter-Cascade Reaction-Diffusion Kinetics: Convective Mean-Field + Swept Collision Pipeline

To resolve the timescale mismatch and spatial double-counting between 3D continuum reaction-diffusion theory ($D_I^{\text{3D}}$) and 1D discrete dislocation loop glide ($D_{\text{loop}}^{\text{1D}}$), the inter-cascade temporal evolution is structured into a **two-level, strictly orthogonalized multi-scale hybrid pipeline**:

```
┌────────────────────────────────────────────────────────────────────────────────────────┐
│                                STEP 1: CONVECTIVE MEAN-FIELD                           │
│  - Free-surface 3D sink (u=0, unobstructed GB path): absorb shallow SIAs -> N_{I,surf} │
│  - Compute Pe = S^(-0.65) * exp(-(Em_1D - Em_3D)/kBT) [Intrinsic mobility ratio]       │
│  - Effective loop capture radius: r_{d,eff} = r_d * sqrt(1 + α_bias * Pe)              │
│  - Total SIA sink strength: k_{sink,I}^2 = Z_I * (k_{static}^2 + Σ 4π r_{d,eff} ρ)     │
│  - Solve analytical rate equation for c_I(t+Δt), obtain ΔN_I^{total}                   │
│  - Recombine ΔN_{IV} vacancies & immediately unregister them from registry             │
│  - Allocate ΔN_I^{glissile} integer atoms to loops via Largest Remainder Method        │
└───────────────────────────────────────────┬────────────────────────────────────────────┘
                                            │
                                            ▼
┌────────────────────────────────────────────────────────────────────────────────────────┐
│                               STEP 2: EXCLUSIVE 1D SWEEP                               │
│  - Image-force bias (u_c <= max(capture_a0*a0, 2*r_d), unobstructed) aims ±b to u=0    │
│  - Raycast race min(l_{1D}, r_surf): GB interception evaluated strictly before u=0     │
│  - Sweep cylinder V_{cyl} = π (r_d + a_0)^2 * step_dist via 3D Voxel Hash              │
│  - EXCLUSIVELY consume opposite-type monomers (I-loop->V, V-loop->I); zero double count│
│  - Remaining loop reaching u=0 is completely absorbed -> N_{I,surf} / N_{V,surf}       │
└───────────────────────────────────────────┬────────────────────────────────────────────┘
                                            │
                                            ▼
┌────────────────────────────────────────────────────────────────────────────────────────┐
│                              STEP 3: TOPOLOGY & STATE ARBITRATION                      │
│  - S_{final} = S_{init} + ΔS_{growth} - N_{V,swept}                                    │
│  - If S_{final} <= 0: Loop fully dissolves, unregister from PersistentDefectRegistry   │
│  - If 1 <= S_{final} < 4: Degenerates into sessile cluster/monomers                   │
│  - If S_{final} >= 15: 15% probability of flip to sessile a_0<100> (Marian et al.)     │
│  - If 4 <= S_{final} <= 150: Translates centroid r_{new} = apply_boundary(r + Δr)      │
│  - Spatial loop-loop collision & coalescence pass (D <= r_{d,1} + r_{d,2})             │
└────────────────────────────────────────────────────────────────────────────────────────┘
```

#### Step 1: Convective Mean-Field Analytical Rate Kinetics (Continuum SIA Pool)
1. **Debye Attempt Frequency ($\nu_0$) & Lattice-Aligned 3D/1D Diffusivities (Ungated Arrhenius Kinetics):**
   No hardcoded cryogenic ($77\text{ K}$) or Stage III ($450\text{ K}$) temperature gates are imposed when `--evol-mode 1` or `--evol-mode 2` is active; all recovery stages (Stage I $\to$ III $\to$ V) emerge continuously from Arrhenius kinetics using the element-specific Debye attempt frequency $\nu_0 = \frac{k_B \Theta_D}{h} \propto \sqrt{K_{\text{eff}} / M}$ (capturing both atomic mass inertia $M^{-1/2}$ and lattice stiffness; fallback $\nu_0 = 10^{13}\sqrt{55.845 / M}\text{ s}^{-1}$ when $\Theta_D \le 10\text{ K}$):
   $$\Gamma_\alpha^{\text{3D}}(T) = z_\alpha \nu_0 \exp\!\left( - \frac{E_m^\alpha}{k_B T} \right), \quad D_\alpha^{\text{3D}}(T) = \frac{1}{6} \Gamma_\alpha^{\text{3D}}(T) \, b_{\text{nn}}^2, \quad D_I^{\text{1D}}(T) = \nu_0 b_{\text{nn}}^2 \exp\!\left( - \frac{E_{m,\text{1D}}^I}{k_B T} \right)$$
   with crystal-aligned coordination and nearest-neighbor jump lengths $(z, b_{\text{nn}}) = (8, \frac{\sqrt{3}}{2}a_0)$ in BCC, $(12, \frac{a_0}{\sqrt{2}})$ in FCC, and $(12, a_0)$ in HCP. Exponents below $-70$ underflow cleanly to zero.

2. **Bounded Intrinsic Péclet Number & Dynamic Kinetic Control Volume ($V_{\text{kin}}$):**
   To decouple loop capture kinetics from macroscopic beam flux $\Phi$ while preventing low-$T$ exponential overflow when $D_I^{\text{3D}} \to 0$, the Péclet number is evaluated directly from the active diffusivity ratio [Barashev, Golubov, & Trinkaus, *Philos. Mag. A* 81, 2001, 2515–2532]:
   $$Pe_j = \begin{cases} \min\!\left(10^6,\; \dfrac{D_{\text{eff}, j}^{\text{1D}}}{D_I^{\text{3D}}}\right), & D_I^{\text{3D}} > 10^{-30}\text{ and }\sqrt{2 D_{\text{eff}, j}^{\text{1D}} \Delta t} \ge 0.25\,a_0 \\ 0, & \text{otherwise} \end{cases}$$
   with $D_{\text{eff}, j}^{\text{1D}} = D_I^{\text{1D}} S_j^{-0.65}$ and box-bounded convective capture radius [Ghoniem et al., 1981]:
   $$r_{d,\text{eff}, j} = \min\!\left(r_{\text{box}},\; r_{d, j} \sqrt{1 + \alpha_{\text{bias}} \cdot Pe_j}\right), \quad \alpha_{\text{bias}} = 1.20$$
   All sink strengths and defect concentrations share a **dynamic kinetic control volume** $V_{\text{kin}} = A_{\text{control}} \cdot D_{\text{kin}}$ updated every ion from the 98th-percentile active vacancy depth envelope (`PersistentDefectRegistry::compute_active_damage_depth_A`):
   $$D_{\text{kin}} = \max\!\left(20\text{ \AA},\; 10\,a_0,\; D_{98,V} + 2\,a_0\right)$$
   eliminating both the fixed-$1000\text{ \AA}$ dilution bias and single-ion deep channeling outlier distortion. Total interstitial sink strength combines static sinks (sessile clusters, voids, network dislocations $k_{\text{disl}}^2 \approx 10^{-6}\text{ \AA}^{-2}$) with glissile convective sinks ($Z_I = 1.20$):
   $$k_{\text{sink}, I}^2 = Z_I \left( k_{\text{static\_sinks}}^2 + \sum_{j \in \text{glissile}} \frac{4\pi r_{d,\text{eff}, j}}{V_{\text{kin}}} \right)$$

3. **Synchronized Mutual Recombination & Immediate Registry Eradication:**
   The total free SIA loss constant is $k_{\text{eff}, I}^2 = k_{\text{sink}, I}^2 + k_{IV}^2$, where $k_{IV}^2 = 4\pi r_{IV} \rho_V$ ($r_{IV} \approx 2.5 a_0$). Drained free SIAs follow:
   $$f_{\text{drained}} = 1 - \exp\left( - k_{\text{eff}, I}^2 D_I^{\text{3D}} \Delta t \right), \quad N_{\text{drained}} = \text{round}\left( N_I^{\text{isolated}} \cdot f_{\text{drained}} \right)$$
   Branching ratio for mutual recombination is $p_{\text{rec}} = k_{IV}^2 / k_{\text{eff}, I}^2$. Drained SIAs apportioned to recombination ($N_{IV} = \text{round}(N_{\text{drained}} \cdot p_{\text{rec}})$) are paired with the nearest isolated vacancy within diffusion length $L_D = \sqrt{2 D_I \Delta t}$. **Both defects are immediately erased from `PersistentDefectRegistry`**, ensuring that vacancies eliminated in the continuum reaction step are strictly inaccessible to Step 2 1D sweep, eliminating spatial double-counting.

4. **Integer-Conserving Largest Remainder Loop Coarsening:**
   The remaining drained SIAs apportioned to sinks ($N_{\text{sink}} = N_{\text{drained}} - N_{IV}$) are split between glissile loops and static sinks based on $k_{\text{glissile}, I}^2 / k_{\text{sink}, I}^2$. The glissile quota $\Delta N_I^{\text{glissile}}$ is distributed across active loops via the **Largest Remainder Method (Hamilton-Hare)**:
   $$q_j = \Delta N_I^{\text{glissile}} \cdot \frac{r_{d,\text{eff}, j}}{\sum_m r_{d,\text{eff}, m}}, \quad b_j = \lfloor q_j \rfloor, \quad R_j = q_j - b_j$$
   The integer shortfall $K = \Delta N_I^{\text{glissile}} - \sum b_j$ is allocated to loops with the $K$ highest remainders $R_j$. This guarantees exact integer mass conservation $\sum_j \Delta S_{j,\text{growth}} \equiv \Delta N_I^{\text{glissile}}$ and completely eliminates round-off stagnation (where $\lfloor \dots \rceil = 0$ for all loops).

5. **Free-Surface ($u = 0$) 3D Reaction-Diffusion SIA Sink:**
   Prior to bulk sink draining, when `enable_surface_sink == true`, unclustered isolated SIAs (`cluster_id < 0`) residing in the near-surface capture band ($0 \le x \le 6\lambda_s$ with effective sink screening length $\lambda_s = k_{\text{eff}, I}^{-1}$) are tested for unobstructed line-of-sight transport to $u = 0$ (`has_unobstructed_surface_path` queries `trace_ray_for_gb` along $-\hat{\mathbf{u}}$ over distance $x$ so interior grain boundaries shield deeper grains). Unobstructed monomers escape to the free surface with the exact 1D reaction-diffusion inverse-Gaussian absorption CDF (`eval_surface_escape_probability`), evaluated overflow- and subnormal-free via `erfcx_safe` (switching to a 9-term asymptotic expansion at $z \ge 20$):
   $$P_{\text{surf}}(x, \Delta t) = \frac{1}{2}\!\left[e^{-x/\lambda_s}\operatorname{erfc}(a - b) + e^{+x/\lambda_s}\operatorname{erfc}(a + b)\right], \qquad a = \frac{x}{2\sqrt{D_I^{\text{3D}}\Delta t}}, \quad b = \frac{\sqrt{D_I^{\text{3D}}\Delta t}}{\lambda_s}$$
   (with $\sqrt{D_I^{\text{3D}}\Delta t} = L_{\text{diff}} / \sqrt{2}$, $L_{\text{diff}} = \sqrt{2 D_I^{\text{3D}} \Delta t_{\text{event}}}$). Absorbed SIAs are removed from `PersistentDefectRegistry` and logged into `surface_absorbed_interstitials` ($N_{I,\text{surf}}$).

---

#### Step 2: Exclusive 1D Glissile SIA Loop Glide, Image-Force Escape & Kinematic Sweeping
1. **Obstacle-Limited 1D Glide Excursion (Friedel Slip-Plane Formulation):**
   Rather than an unphysical arbitrary cap, the glide excursion is bounded by the microstructural obstacle mean free path $\lambda_{\text{mfp}}$ [Friedel, 1964; Osetsky et al., 2003]. To maintain strict dimensional homogeneity ($[L^{-2}]$), the 3D cluster number density $\rho_{\text{cluster}, k}$ ($[L^{-3}]$) is projected onto the active slip plane via the effective obstacle interception diameter $2 r_{d, k}$:
   $$n_{s, \text{cluster}} = \sum_k 2 r_{d, k} \rho_{\text{cluster}, k} = \sum_k \frac{2 r_{d, k}}{V_{\text{control}}} \quad ([L^{-2}])$$
   The dimensionally consistent obstacle spacing yields:
   $$\lambda_{\text{mfp}} = \frac{1}{\sqrt{\rho_{\text{disl}} + n_{s, \text{cluster}}}} = \frac{1}{\sqrt{\rho_{\text{disl}} + \sum_k 2 r_{d, k} \rho_{\text{cluster}, k}}}, \qquad \ell_{\text{1D}, j} = \min\left( \lambda_{\text{mfp}}, \, \frac{2}{3} d_g^{(i)}, \, \sqrt{2 D_{\text{eff}, j} \Delta t_{\text{event}}} \right)$$
   with effective size-dependent diffusivity $D_{\text{eff}, j} = D_{\text{loop}} S_j^{-0.65}$ and polycrystal grain chord bound $\frac{2}{3} d_g^{(i)}$.
2. **Elastic Image-Force Polar Bias & GB vs. Surface Interception Race:**
   Dispatched symmetrically across glissile SIA loops (`Step 2A`, sweeping isolated vacancies) and glissile vacancy loops (`Step 2B`, sweeping isolated interstitials) via `run_1d_loop_glide_and_sweep()`:
   - **Image-Force Surface Capture (`enable_surface_sink == true`):** Loops whose centroid depth satisfies $0 \le u_c \le x_{\text{img}} = \max(\text{surface\_image\_capture\_a0}\cdot a_0, \, 2 r_d)$ (default `surface_image_capture_a0 = 3.0`) and possess an unobstructed GB-free ray to $u=0$ have their random $\pm\hat{\mathbf{b}}$ glide sign polarized toward the free surface ($\hat{\mathbf{b}}\cdot\hat{\mathbf{u}} < 0$).
   - **Legacy Reflection Fallback (`enable_surface_sink == false`):** Loops attempting to step below $u < 0.5\,a_0$ reflect elastically back into the crystal ($\hat{\mathbf{b}} \leftarrow -\hat{\mathbf{b}}$), preserving closed-surface accounting ($N_{I,\text{surf}} = N_{V,\text{surf}} = 0$).
   - **Geometric Ray-Limit Competition:** For surface-directed loops ($\hat{\mathbf{b}}\cdot\hat{\mathbf{u}} < 0$), the surface exit distance $r_{\text{surf}} = u_c / (-\hat{\mathbf{b}}\cdot\hat{\mathbf{u}})$ is raced against intervening grain boundaries over `ray_limit = std::min(glide_dist, r_surf)`. In polycrystals, `trace_ray_for_gb` is evaluated **strictly before** reaching $u = 0$, guaranteeing interior grain boundaries shield lower grains from free-surface loss.
3. **Exclusive Cylinder Sweep & Loop Extinction Hard Cap:**
   Loops advance over `step_dist = hits_surface ? r_surf : glide_dist`. Spatial queries over the swept cylinder volume $V_{\text{cyl}} = \pi (r_d + a_0)^2 \cdot \text{step\_dist}$ query **exclusively** opposite-type unclustered monomers (`cluster_id < 0`). Swept annihilation is hard-capped at $N_{\text{swept}} \le S_j$ (`shrink_cluster`).
   > [!IMPORTANT]
   > Free SIAs are strictly excluded from Step 2A cylinder detection because they have already been depleted by the convective sink term $r_{d,\text{eff}}$ in Step 1. This orthogonal separation severs the double-accounting pathway.
4. **Free-Surface Absorption ($u = 0$):**
   If `enable_surface_sink == true` and $r_{\text{surf}} \le \ell_{\text{1D}, j}$ without GB interception (`hits_surface == true`), any non-zero loop remnant surviving the swept cylinder transit (`actual_size > 0`) escapes completely at the free surface: its active defect count is logged into `surface_absorbed_interstitials` ($N_{I,\text{surf}}$) or `surface_absorbed_vacancies` ($N_{V,\text{surf}}$) and the cluster and defects are purged via `delete_cluster_and_defects()`.

---

#### Two-Stage BCC Vacancy Dislocation Loop Formation Model

To resolve the morphological dichotomy between 3D spherical voids (`is_loop = false`) and 2D planar vacancy prismatic loops (`is_loop = true`) in BCC metals, the simulator implements a two-stage vacancy loop collapse pipeline [English & Jenkins, *Philos. Mag.* 2008; Gilbert, Dudarev, & Derlet, *J. Phys.: Condens. Matter* 2008]:

1. **Stage 1: In-Cascade Direct Collapse (Acoustic Subcascade Regime):**
   When a subcascade exceeds the fragmentation threshold $E_{\text{sub}} \ge \mu$ and its quenched depleted core yields a compact vacancy cluster of size $S_V \ge S_{\min,\text{collapse}}$ (default $S_{\min} = 28$), transient thermo-elastic shock stresses drive athermal collapse into a 2D vacancy loop with probability:
   $$P_{\text{collapse}}^{\text{in-cascade}}(S_V) = \beta_0 \cdot \left[ 1 - \exp\left( - \frac{S_V - S_{\min,\text{collapse}}}{S_{\text{scale}}} \right) \right], \qquad \beta_0 = 0.30, \; S_{\text{scale}} = 20.0$$
   - **Crystallographic Branching ($\frac{1}{2}\langle 111 \rangle$ vs. $a_0\langle 100 \rangle$):** Driven by magnetic anomalous core softening in $\alpha$-Fe ($Z=26$) [Dudarev et al., *PRL* 2008], the default $\frac{1}{2}\langle 111 \rangle$ branching ratio is $f_{111}^V = 0.35$ in Fe and $f_{111}^V = 0.85$ in non-magnetic BCC metals (W, Mo, Cr, Ta, V, Nb), overridable via `--vloop-111-ratio`.
   - **Radial Shockwave Orientation:** Glissile $\frac{1}{2}\langle 111 \rangle$ vacancy loops select the crystallographic axis $\hat{\mathbf{b}}_k \in \left\{ \frac{1}{\sqrt{3}}[\pm 1, \pm 1, \pm 1] \right\}$ maximizing alignment with the relative core displacement vector $\vec{r}_{\text{rel}} = \vec{r}_{\text{cluster}} - \vec{r}_{\text{subcascade}}$:
     $$\hat{\mathbf{b}}_{111} = \arg\max_{\hat{\mathbf{b}}_k \in \langle 111 \rangle} \left| \hat{\mathbf{r}}_{\text{rel}} \cdot \hat{\mathbf{b}}_k \right|$$

2. **Stage 2: Thermally Activated Void-to-Loop Collapse (Inter-Cascade Aging):**
   During inter-cascade evolution $\Delta t_{\text{event}}$, uncollapsed 3D voids (`!is_loop`, $S_V \ge S_{\min,\text{collapse}}$) evaluate classical nucleation energetics between a 3D spherical void ($r_v = (3 S_V \Omega_0 / 4\pi)^{1/3}$) and an equal-volume 2D circular prismatic loop ($R_L = \sqrt{S_V \Omega_0 / (\pi b_\alpha)}$) for $\alpha \in \{111, 100\}$:
   $$E_{\text{void}}(S_V) = 4\pi r_v^2 \gamma_s \propto S_V^{2/3}, \qquad E_{\text{loop}}(S_V, b_\alpha) = \eta_\alpha \frac{\mu_{\text{shear}} b_\alpha^2}{2(1 - \nu)} R_L \left[ \ln\left( \frac{4 R_L}{b_\alpha} \right) - 1 + E_{\text{core}} \right] \propto S_V^{1/2} \ln S_V$$
   $$\Delta F_\alpha(S_V) = E_{\text{loop}}(S_V, b_\alpha) - E_{\text{void}}(S_V), \qquad \Delta E_{\text{barrier}, \alpha}(S_V) = \max\left( 0.0, \; \Delta F_\alpha(S_V) + E_{\text{shear}} \cdot S_V^{2/3} \right)$$
   Competing Poisson collapse rates $\Gamma_\alpha = \nu_0 \exp(-\Delta E_{\text{barrier},\alpha} / k_B T)$ yield total thermal collapse probability $P_{\text{collapse}}^{\text{thermal}} = 1 - \exp(-(\Gamma_{111} + \Gamma_{100})\Delta t_{\text{event}})$ and thermodynamic branching ratio $P(\langle 111 \rangle | \text{collapse}) = \Gamma_{111}/(\Gamma_{111} + \Gamma_{100})$.

3. **Mirror-Symmetric 1D Vacancy Loop Sweeping:**
   Glissile $\frac{1}{2}\langle 111 \rangle$ vacancy loops ($4 \le S_V \le 150$) undergo 1D Brownian glide along $\pm\hat{\mathbf{b}}_{111}$ ($D_{\text{V-loop}} = D_{V,\text{1D}} S_V^{-0.65}$) and sweep a cylindrical volume $V_{\text{cyl}} = \pi (r_d + a_0)^2 \ell_{\text{1D}}$ that **exclusively consumes isolated unclustered interstitials** (`DefectType::INTERSTITIAL`, `cluster_id < 0`), preserving strict mass conservation.

---

#### Step 3: Crystallographic Dislocation Reaction Network & State Arbitration
When a glissile loop approaches another dislocation loop within interaction range $d \le r_1 + r_2 + a_0$, `run_dislocation_reactions()` resolves a full crystallographic matrix partitioned into **Category A (Same-Type: $I+I$ or $V+V$)** and **Category B (Opposite-Type: $I+V$)**:

1. **Category A: Same-Type Loop Reactions ($I+I$ or $V+V$):**
   - **A1 (Collinear Merge, $|\hat{\mathbf{b}}_1 \cdot \hat{\mathbf{b}}_2| > 0.95$):** Coalesces into a single loop of size $S_1 + S_2$, preserving $\vec{b}_1$.
   - **A2 (Marian-Wirth-Perlado $\langle 100 \rangle$ Zipping, two non-collinear $\frac{1}{2}\langle 111 \rangle$, $\eta_S = \max(S_1,S_2)/\min(S_1,S_2) \le 2.5$, $S_1 + S_2 \ge 12$):** Exothermic junction reaction $\frac{1}{2}[111] + \frac{1}{2}[1\bar{1}\bar{1}] \to [100]$ producing a sessile $a_0\langle 100 \rangle$ loop (`is_glissile = false`) [Marian et al., *PRL* 2002].
   - **A3 (Asymmetric $\langle 111 \rangle$ Absorption, $\eta_S > 2.5$):** Dominant loop self-stress rotates the smaller loop's habit plane [Osetsky et al., 2003], absorbing it into a glissile $\frac{1}{2}\langle 111 \rangle$ loop of size $S_1 + S_2$.
   - **A4 (Sub-Critical Junction Pinning, $\eta_S \le 2.5$, $S_1 + S_2 < 12$):** Insufficient line tension to complete $\langle 100 \rangle$ zipping; both loops become immobilized (`is_glissile = false`).
   - **A5 (Mixed $\frac{1}{2}\langle 111 \rangle + a_0\langle 100 \rangle$ Reaction, $0.48 < |\hat{\mathbf{b}}_{111}\cdot\hat{\mathbf{b}}_{100}| < 0.68$):** Governed by size ratio $\rho_{111/100} = S_{111}/S_{100}$ across three regimes:
     - $\rho_{111/100} < 0.5$: Absorbed into dominant sessile $a_0\langle 100 \rangle$ loop.
     - $0.5 \le \rho_{111/100} \le 2.0$: Forms a sessile junction complex immobilizing the $\langle 111 \rangle$ loop at $T < 0.25\,T_m$, or reorganizes via pipe diffusion into a single sessile $a_0\langle 100 \rangle$ loop at $T \ge 0.25\,T_m$ (homologous pipe-diffusion scaling, e.g., $453\text{ K}$ in $\alpha$-Fe, $924\text{ K}$ in W).
     - $\rho_{111/100} > 2.0$: Dominant glissile $\frac{1}{2}\langle 111 \rangle$ loop untangles and converts the smaller $\langle 100 \rangle$ loop via $\frac{1}{2}[111] - [100] \to \frac{1}{2}[\bar{1}11]$.

2. **Category B: Opposite-Type Prismatic Loop Annihilation ($I\text{-Loop} + V\text{-Loop}$):**
   - **B1 (Collinear-Axis Overlapping Glide Cylinders, $|\hat{\mathbf{b}}_I \cdot \hat{\mathbf{b}}_V| > 0.95$ and $d_\perp \le 0.5(r_I + r_V)$):** Complete mutual annihilation of $S_{\text{annih}} = \min(S_I, S_V)$ Frenkel pairs from both clusters, leaving a surviving remnant $|S_I - S_V|$ of the larger species.
   - **B2 (Non-Collinear Large Size Disparity, $|\hat{\mathbf{b}}_I \cdot \hat{\mathbf{b}}_V| \le 0.95$ and $\eta_S \ge 2.0$):** Rapid core pipe diffusion consumes the smaller opposite-type loop ($S_{\text{annih}} = \min(S_I, S_V)$), preserving the larger loop's Burgers vector.
   - **B3 (Non-Collinear Comparable Size or Laterally Grazing Collinear Dipole):** Partial chord annihilation removes $S_{\text{annih}} = \max(1, \lfloor f_{\text{chord}} \min(S_I, S_V) \rfloor)$ with $f_{\text{chord}} = \text{clamp}(1 - d/(r_I + r_V + a_0), 0.02, 0.75)$ from both loops and locks the unannihilated remnants into a sessile dipole junction (`is_glissile = false`).

---

#### Stage III–V Coupled Vacancy Diffusion, Coupled Net Gibbs–Thomson Emission, Water-Filling Sink Allocation & Thermal-Equilibrium SIA Climb (`--evol-mode 2`)
In coupled reaction-diffusion mode (`evol_mode == 2`), fast Stage 2 SIA kinetics (`run_stage2_sia_sweep`) are strictly resolved **before** Stage V vacancy emission and Stage 3 vacancy diffusion (`run_stage3_coupled_diffusion`), preserving physical timescale separation ($D_I \gg D_V$) and preventing freshly evaporated shell monovacancies from being prematurely re-glued by Stage 2 cluster analysis. Vacancy evolution runs without any hardcoded temperature cutoff (governed continuously by $D_V(T)$ and $K_{\text{emit}}(S_V, T)$ using element-specific monovacancy formation energies $E_f^V$ from `MaterialDatabase::get_vacancy_formation_energy_eV`, e.g., $2.07\text{ eV}$ in Fe, $3.30\text{ eV}$ in W, $1.27\text{ eV}$ in Cu, $2.00\text{ eV}$ in Ti):

1. **Detailed-Balance Stage V Coupled Net Thermal Vacancy Emission (All Clusters $S_V \ge 2$):**
   For every vacancy cluster of size $S_V \ge 2$ and effective sink radius $R_{\text{eff}}$, the detailed-balance Rate Theory emission rate (`TemporalEvolutionManager::compute_vacancy_emission_rate`) is:
   $$K_{\text{emit}}(S_V) = Z_V \cdot \frac{4\pi R_{\text{eff}} D_V}{\Omega} \exp\!\left(-\frac{E_b(S_V)}{k_B T}\right), \qquad E_b(S_V) = \max\!\left(0,\; E_f^V - \frac{\partial E_{\text{cluster}}}{\partial S_V}\right)$$
   dispatched across four morphological regimes:
   - *Sub-critical 3D clusters ($2 \le S_V \le 6$, `!is_loop && !is_sft`):* Capillary law $E_b = E_f^V\!\left[1 - (S_V^{2/3} - (S_V - 1)^{2/3})/(2^{2/3} - 1)\right]$.
   - *3D spherical voids ($S_V > 6$, `!is_loop && !is_sft`):* **Gibbs–Thomson capillarity** $\frac{\partial E_{\text{void}}}{\partial S_V} = \frac{2\gamma_s \Omega}{R_v}$ with $R_v = (3 S_V \Omega / 4\pi)^{1/3}$ and $\gamma_s = E_{\text{coh}}/(3.2 a_0^2)$, naturally reproducing Stage V void recovery ($\sim 700\text{–}850\text{ K}$ in Fe, $\sim 1150\text{–}1400\text{ K}$ in W).
   - *2D vacancy dislocation loops (`is_loop`, BCC/FCC/HCP):* **Silcox–Whelan line tension + stacking fault driving force** [Silcox & Whelan, *Philos. Mag.* 5, 1960]:
     $$\frac{\partial E_{\text{loop}}}{\partial S_V} = \eta_\alpha \frac{\Omega}{2\pi b R_L}\cdot\frac{\mu_{\text{shear}} b^2}{2(1-\nu)}\left[\ln\!\left(\max\!\left(1.5, \frac{4 R_L}{b}\right)\right) + E_{\text{core}}\right] + \mathbf{1}_{\text{faulted}}\,\frac{\gamma_{\text{SF}} \Omega}{b}$$
   - *FCC Stacking Fault Tetrahedra (`is_sft`, $S_V \ge 6$):* Analytical ZSW derivative $\frac{\partial E_{\text{SFT}}}{\partial S_V} = \frac{a_0^2}{4 L}\cdot\frac{6\mu_{\text{shear}} b_{\text{sr}}^2}{4\pi(1-\nu)}[\ln(L/b_{\text{sr}}) + 1.40] + \frac{\sqrt{3}}{2}a_0^2 \gamma_{\text{SFE}}$.
   - *Quasi-Steady Coupled Net Emission ($K_{\text{net}} = \max(0, K_{\text{emit}} - K_{\text{abs}})$):* To eliminate operator-splitting artifacts in the void-swelling peak window ($0.45\text{–}0.55\,T_m$) where pure emission before re-absorption would falsely erode supercritical voids, each cluster's net emission is evaluated against the coupled quasi-steady matrix vacancy concentration $\bar{C}_V$ combining pulse-injected matrix vacancies and finite-inventory cluster emission balanced by total sink strength $k_{\text{tot},V}^2$:
     $$K_{\text{abs}, j}(\bar{C}_V) = 4\pi R_{\text{eff}, j} D_V \bar{C}_V, \qquad K_{\text{net}, j}(S_j) = \max\!\left(0,\; K_{\text{emit}, j}(S_j) - K_{\text{abs}, j}(\bar{C}_V)\right)$$
     Sub-critical clusters ($K_{\text{emit},j} > K_{\text{abs},j}$) undergo adaptive net shrinkage via `PersistentDefectRegistry::emit_defects_from_cluster()` ($\Delta V_{\text{bulk}} \equiv 0$), while supercritical voids ($K_{\text{emit},j} \le K_{\text{abs},j}$) are protected from spurious erosion and subsequently grow by Ostwald ripening in Step 3C.

2. **Free-Surface ($u = h(v,w)$) & Polycrystal Long-Range GB Vacancy Sinks:**
   Unobstructed shallow isolated vacancies ($0 \le u - h(v,w) \le 6\lambda_{s, V}$) are evaluated against `eval_surface_escape_probability` to feed $N_{V,\text{surf}}$ (defaulting to planar $h \equiv 0$ when `--dynamic-surface` is disabled). In polycrystals, remaining interior vacancies are then tested against their exact analytical orthogonal distance $d_\perp$ to the nearest Laguerre grain boundary (`PolyCrystalTopology::get_distance_to_nearest_gb`), absorbing into the target GB patch with species-signed sink efficiency $\eta_V$ (see Section 14.5).

3. **Unlocked Vacancy Absorption by ALL SIA Loops, Water-Filling Allocation & $R_j$-Weighted Ostwald Ripening:**
   Mobile matrix vacancies remaining in the crystal bulk partition across mutual $V + I \to 0$ recombination ($k_{IV,V}^2$), **all** interstitial loops/clusters—both glissile and sessile—with static toroidal/spherical capture bias $Z_V = 1.00$ ($k_{V,\text{loop},j}^2 = Z_V \cdot 4\pi R_j / V_{\text{kin}}$, preserving the standard $\sim 17\%$ dislocation bias $Z_I = 1.20 > Z_V = 1.00$ without double-counting Step 2 1D glide sweeping), and all large vacancy sinks ($S_V > 6$ voids, vacancy loops, and SFTs). SIA loop vacancy quotas use **iterative Water-Filling reallocation**: whenever a small SIA loop saturates (`take > cap`, complete annihilation), its unconsumed surplus is redistributed across surviving SIA loops (and spilled into surviving large vacancy sinks if all SIA loops are annihilated), preventing abandoned isolated vacancies. At the end of Stage 3, when vacancy dimers are thermally unstable ($K_{\text{emit}}(S_V=2)\,\Delta t > 1$), `perform_cluster_analysis(..., /*allow_new_vac_clusters=*/false)` suppresses artificial spatial re-nucleation of transient evaporated monovacancies into ghost `V(2–6)` clusters while preserving existing clusters and all interstitial clustering.

4. **Stage 3D — Thermal-Equilibrium Self-Diffusion Climb of Unpaired SIA Loops ($C_V^{\text{eq}}(T)$):**
   At high homologous temperatures ($T \gtrsim 0.55\text{–}0.70\,T_m$), once radiation-produced bulk vacancies and vacancy clusters have recovered below thermal equilibrium ($\bar{C}_V^{\text{post}} < C_V^{\text{eq}}(T)$), residual unpaired SIA loops still anneal via thermally generated equilibrium vacancies supplied by physical vacancy reservoirs (the open free surface $u=0$ when `enable_surface_sink == true`, and/or polycrystalline grain boundaries when `poly_topo && gb_registry`). For each surviving SIA loop, `compute_sia_loop_thermal_climb_rate` evaluates the exact Brailsford–Bullough self-diffusion climb rate attenuated by both competing-sink screening ($\lambda_{\text{scr}, j}$) and thermodynamic chemical-potential drive:
   $$K_{\text{climb}}^{\text{eq}}(S_I) = Z_V \frac{4\pi R_{\text{eff}}(S_I) D_V(T)}{\Omega}\exp\!\left(-\frac{E_f^V}{k_B T}\right)\cdot \exp\!\left(-\frac{d_{\text{res}}}{\lambda_{\text{scr},j}}\right)\operatorname{erfc}\!\left(\frac{d_{\text{res}}}{2\,L_{\text{diff}, V}}\right)\cdot \max\!\left(0,\, 1 - \frac{\bar{C}_V^{\text{post}}}{C_V^{\text{eq}}(T)}\right)$$
   where $d_{\text{res}}$ is the distance to the nearest active reservoir (free surface or grain boundary), $\lambda_{\text{scr},j} = (k_{\text{all\_sinks}}^2 - k_j^2)^{-1/2}$ is the medium vacancy screening length, and $L_{\text{diff},V} = \sqrt{2 D_V \Delta t}$. Crucially, while surviving swelling-peak voids maintain $\bar{C}_V^{\text{post}} \ge C_V^{\text{eq}}(T)$ and $\lambda_{\text{scr}, j} \sim 1\text{–}3\text{ nm}$, Stage 3D is naturally suppressed so surface thermal vacancies cannot artificially pump excess bulk vacancies into voids; once voids dissolve ($\bar{C}_V^{\text{post}} < C_V^{\text{eq}}$ and $\lambda_{\text{scr}, j}$ expands to the box scale), adaptive sub-stepping shrinks the remaining unpaired SIA loops by $n_{\text{apply}} \le S_I$ while crediting the exact compensating sink transfer to the supplying reservoir (`add_surface_absorbed_interstitials(n_apply)` or `gb_registry->absorb_interstitial_to_patch(pid, n_apply)`), maintaining exact integer mass conservation `(V_bulk + V_GB) - (I_bulk + I_GB) == N_sput + N_I_surf - N_V_surf`. In closed bulk systems with no physical reservoir (`enable_surface_sink == false` and no polycrystal GB), thermal climb is strictly suppressed ($K_{\text{climb}}^{\text{eq}} \equiv 0$).

---

### 12.7 Dual-Mode Boundary Management & Decoupled Post-Processing

#### Coordinate Convention & Boundary Dispatch:
Across all single-event and cumulative simulation domains, the **depth axis is $+X$** (or more generally $\hat{\mathbf{u}} = (h, k, l)/|(h, k, l)|$, defaulting to $+\hat{\mathbf{x}}$), with the solid target occupying the positive half-space $x \ge 0$ and the lateral target surface spanned by $(Y, Z)$ ($\hat{\mathbf{v}}, \hat{\mathbf{w}}$):
* **Mode A: Flux-Driven Irradiation (`flux_defined == true`):**
  * Lateral control footprint $A = L_y \times L_z$ ($\text{\AA}^2$). In polycrystalline targets (`enable_polycrystal == true`), lateral extents are automatically aligned to the scaled `.seed` cell or capped at the energy-dependent RVE bound $L_{\text{cap}}(E_{\text{ion}})$ via the $\pm 10\%$ snap rule (`SimulationConfig::resolve_poly_box_and_dose_schedule()`, see Sections 14.1.4–14.1.5).
  * Event recurrence interval: $\Delta t_{\text{event}} = \frac{1}{\Phi \cdot A}$.
  * **Lateral Periodic Boundary Conditions (PBC)** active in the surface plane $(Y, Z)$; the **depth axis $+X$ remains open ($x \ge 0$)** for ion penetration and sputtering, while polycrystalline collision-partner lookup wraps depth $+X$ periodically across unit cells.
  * Enforces zero net lateral flux divergence ($\nabla \cdot \vec{J}_{\text{lat}} = 0$), eliminating the unphysical "infinite sponge" defect depletion artifact while preserving free depth straggling along $+X$.
* **Mode B: Explicit Interval / Open Domain (`explicit_delta_t == true`):**
  * Uses explicit interval $\Delta t_{\text{event}} = \text{config.delta\_t\_event\_s}$.
  * **PBC disabled**: defects propagate freely in an unbounded continuous coordinate space $\mathbb{R}^3$.

#### Decoupled Spatial Tallying Formulations:
Volume-based metrics are calculated strictly **post-simulation** from the unbounded defect registry along the depth axis $x = \vec{r}\cdot\hat{\mathbf{u}} \ge 0$ and lateral plane $(y, z)$:
1. **1D Planar Depth Slabs (Planar Emission, Depth along $+X$):**
   $$\text{dpa}(x) = \frac{N_{\text{disp}}(x \le \xi < x + \Delta x)}{\rho_{\text{atomic}} \cdot A_{\text{plane}} \cdot \Delta x}$$
2. **Concentric Hemispherical Shells (Point Emission, $x \ge 0$ Half-Space):**
   $$\text{dpa}(r) = \frac{N_{\text{disp}}(r \le \xi < r + \Delta r)}{\rho_{\text{atomic}} \cdot \frac{2}{3}\pi \left[ (r + \Delta r)^3 - r^3 \right]}$$
3. **2D Cylindrical Rings (Forward Depth $x$ & Lateral Radius $r_\perp = \sqrt{y^2 + z^2}$):**
   $$\text{dpa}(r_\perp, x) = \frac{N_{\text{disp}}}{\rho_{\text{atomic}} \cdot \pi \left[ (r_\perp + \Delta r_\perp)^2 - r_\perp^2 \right] \Delta x}$$
4. **Element-Specific Electrical Resistivity Increment & Dynamic Control Volume:**
   $$\Delta\rho = \rho_{\text{FP}}(Z) \cdot c_F \times 100 = \rho_{\text{FP}}(Z) \cdot \frac{N_{\text{FP}}}{\rho_{\text{atomic}} \, A_{\text{control}} D_{\text{kin}}} \times 100$$
   where $\rho_{\text{FP}}(Z)$ is queried per element from `MaterialDatabase::get_frenkel_pair_resistivity_uohm_cm_per_atpct(Z)` (Landolt–Börnstein III/25, Ehrhart et al., 1991: e.g., $29.0\text{ }\mu\Omega\cdot\text{cm/at}\%$ in Fe, $27.0$ in W, $2.0$ in Cu, $4.0$ in Al, $7.1$ in Ni, $42.0$ in Ti, $40.0$ in Zr; overridable via `--rho-fp`), and $D_{\text{kin}} = \max(20\text{ \AA}, 10 a_0, D_{98,V} + 2 a_0)$ (adjusted to $\max(20\text{ \AA}, D_{\text{kin},0} - \bar{h})$ when `--dynamic-surface` is active) tracks the actual active damage layer thickness. Nominal dose is computed consistently on the same dynamic volume: $\text{dpa}_{\text{nom}}(N) = N \cdot N_{\text{NRT}} / (\rho_{\text{atomic}} A_{\text{control}} D_{\text{kin}})$.

---

### 12.8 Open-Surface Mass Exchange, Ballistic Shell Escape & Isolated Implanted Ion Ledger

Because real irradiation targets possess an open incident surface at $u = \vec{r}\cdot\hat{\mathbf{u}} = 0$ rather than a closed periodic box along depth, net crystal vacancies diverge systematically from interstitials whenever host atoms escape across $u = 0$:

1. **Sputter Vacancy Injection (`enable_sputter_vacancies == true`):**
   Every sputtered target recoil recorded by `handle_front_surface_crossing()` increments `sputtered_atoms` ($N_{\text{sputtered}}$). Under both `--dynamic-surface` and `--no-dynamic-surface`, surface-monolayer recoils ($u_{\text{orig}} \le \Delta_{\text{ML}}$) are absorbed directly into `surface_absorbed_vacancies` ($N_{V,\text{surf}}$) so sputter craters do not linger as orphan near-surface bulk vacancies, while deeper recoils deposit an unclustered subsurface host `VACANCY` at `Particle::origin_pos` (clamped to $u \ge 0.25\,a_0$) prior to intra/inter-cascade SRV recombination.
2. **Acoustic-Shell Ballistic Surface Escape (`enable_surface_sink && enable_ballistic_surface_escape`):**
   In near-surface subcascades ($u_{\text{core}}$ shallow), interstitial clusters launched from the acoustic shockwave shell along $\hat{\mathbf{d}}_{\text{shell}}$ by distance $r_{\text{val}}$ are checked against both GB interception and front-surface breakout over `ray_limit = std::min(r_val, d_to_surf)` where $d_{\text{to\_surf}} = u_{\text{core}} / (-\hat{\mathbf{d}}_{\text{shell}}\cdot\hat{\mathbf{u}})$ for $\hat{\mathbf{d}}_{\text{shell}}\cdot\hat{\mathbf{u}} < 0$:
   - An intervening grain boundary (`trace_ray_for_gb`) intercepts first (absorbing the cluster into the boundary patch or pinning it at $r_{\text{hit}} - 0.5\,a_0$).
   - If unobstructed and `(cluster_center).dot(u_axis) < 0.0`, the ejected interstitial cluster escapes into vacuum cleanly via `add_surface_absorbed_interstitials(s)` ($N_{I,\text{surf}}$) rather than artificially folding inward into deeper layers. When disabled (`--no-ballistic-surface-escape` or `--no-surface-sink`), candidate shell rays pointing into $u < 0.25\,a_0$ are rejected or specularly reflected.
3. **Isolated Implanted Ion Ledger (`track_implanted_ions == true`):**
   Every incident projectile either exits the front surface (`backscattered_ions`, $N_{\text{backscattered}}$) or stops inside the target and is appended as an `ImplantedIonRecord` (`ion_index`, `Z`, `M`, `pos`, `depth_A`, `final_E_eV`) with counter `implanted_ions` ($N_{\text{implanted}}$). Crucially, implanted ions are **strictly isolated** from `PersistentDefectRegistry` spatial voxel indexing, cluster analysis, SRV recombination, dislocation reactions, and grain boundary defect pools—keeping host $V/I$ crystal conservation transparent (`V_tot - I_tot == N_sputtered + N_I_surf - N_V_surf`) while reserving a dedicated clean species ledger for future interstitial solute reactions (e.g., inert-gas $\text{He}$-vacancy cluster nucleation).

---

### 12.9 2D Dynamic Surface Height Field $h(v, w, t)$, Erosion/Swelling & Spectral Mullins Smoothing

When `--dynamic-surface` (`enable_dynamic_surface == true`) is enabled in cumulative mode, the static planar boundary $u = 0$ is replaced by a continuous, periodic 2D surface height field $u = h(v, w, t)$ discretized on a power-of-2 grid $N_v \times N_w$ spanning $[-L_v/2, +L_v/2) \times [-L_w/2, +L_w/2)$ (`SurfaceHeightField`):

1. **Surface Sign Convention, Decoupled Mass vs. Elastic-Dome Fields, Bilinear Geometry & Local Inward Normal:**
   The solid target occupies $F(\mathbf{r}) = u - h_{\text{total}}(v, w) \ge 0$, while $F(\mathbf{r}) < 0$ is vacuum: $h > 0$ denotes **surface recession / sputter cratering**, and $h < 0$ denotes **outgrowth / adatom hillock growth / void-swelling advance**. Internally, `SurfaceHeightField` strictly decouples the **continuum mass surface** $h_{\text{mass}}(v, w)$ (`heights`, which receives sputter craters, SIA/V surface sinks, burst pinhole craters, semiconductor amorphous swelling $V_{\text{am,swell}}$, and all ballistic / Mullins / viscoelastic relaxation) from the **bubble elastic-dome uplift** $h_{\text{el}}(v, w)$ (`elastic_dome_heights`, rebuilt cleanly from active pressurized bubbles and never smoothed by spectral relaxation). Physical host ligament depth (`get_mass_depth_below_surface_A`) queries $u - h_{\text{mass}}(v, w)$ directly, while AFM topography exports, roughness/slope statistics ($R_q, R_z, \max|\nabla_\perp h|$), local inward normals $\hat{\mathbf{n}}_{\text{in}}(v, w)$, oblique ray-entry tracing (`trace_beam_entry_position()`), and extended surface volume conservation evaluate the live superposition $h_{\text{total}}(v, w) = h_{\text{mass}}(v, w) + h_{\text{el}}(v, w)$ via $C^1$-continuous periodic bilinear interpolation (bit-identical to $h_{\text{mass}}$ whenever no pressurized bubbles exist, e.g. `Ar -> Si`):
   $$\hat{\mathbf{n}}_{\text{in}}(v, w) = \frac{\hat{\mathbf{u}} - (\partial_v h_{\text{total}})\hat{\mathbf{v}} - (\partial_w h_{\text{total}})\hat{\mathbf{w}}}{\sqrt{1 + (\partial_v h_{\text{total}})^2 + (\partial_w h_{\text{total}})^2}}$$
   Incident ions intersect $u = h_{\text{total}}(v, w)$ via ray marching + 8-step bisection (`trace_beam_entry_position()`), capturing oblique-incidence shadowing. Inside `handle_front_surface_crossing()`, outward particles crossing $u < h_{\text{total}}(v, w)$ with $\mathbf{d}\cdot\hat{\mathbf{n}}_{\text{in}} < 0$ evaluate the local-normal sputtering criterion $E_\perp = E(\mathbf{d}\cdot\hat{\mathbf{n}}_{\text{in}})^2 > U_s$ and reflect specularly across $\hat{\mathbf{n}}_{\text{in}}$.

2. **Exact Volume-Conserving Surface Flux Deposition, Athermal Downhill Funneling & Dual Conservation Identity:**
   Every atomic surface exchange event deposits $\Delta V = \Delta N \cdot \Omega$ onto $h(v, w)$ via an exactly normalized separable periodic 2D Gaussian kernel of width $\sigma$ (`--surface-sigma`, default $4.0\text{ \AA}$, falling back to exact bilinear 4-cell splatting when $\sigma = 0$), using symmetric signed minimum-image periodic displacement so deposits wrapping across domain boundaries preserve isotropic Gaussian symmetry without origin spikes (`deposit_volume_vw`; batched 2-pass separable `deposit_volume_grid_vw` for bulk amorphous column updates):
   - *Direct surface-monolayer sputtering & crystallographic grain-orientation differential sputtering:* ($u_{\text{orig}} - h \le 1.5\,a_0$): increments $N_{\text{sputtered}}$ and $N_{V,\text{surf}}$ simultaneously and carves a crater $+\Omega$ at the exit site without leaving a spurious subsurface vacancy; deeper sputter recoils ($u_{\text{orig}} - h > 1.5\,a_0$) leave real subsurface bulk vacancies so no recession is double-counted until those vacancies reach the surface. In polycrystalline targets (`--surface-diff-sputter`, default $\delta_{\text{ori}} = 0.18$), `handle_front_surface_crossing()` rotates $\hat{\mathbf{n}}_{\text{in}}$ into the local surface grain crystal frame $\hat{\mathbf{n}}_{\text{cryst}} = \mathbf{R}_g^{\mathsf{T}}\hat{\mathbf{n}}_{\text{in}}$ and modulates the effective surface binding energy $U_s^{\text{eff}} = U_{s,0}\,\text{clamp}(1 + \delta_{\text{ori}}\,\phi_{\text{ori}}(\hat{\mathbf{n}}_{\text{cryst}}),\,0.5,\,1.8)$ using the cubic close-packing invariant $\Psi = n_x^4 + n_y^4 + n_z^4$ ($\{110\}$ highest in BCC, $\{111\}$ highest in FCC, $\{0001\}$ highest in HCP), producing realistic grain-to-grain sputter yield steps while conserving host and surface mass identically.
   - *Surface sink absorption & athermal downhill funneling:* ballistic shell breakout, 1D glissile loop glide, 3D free SIA/Vac diffusion, and Stage 3D thermal climb deposit $+\Omega$ per absorbed vacancy (`surf_V`, local recession) and $-\Omega$ per absorbed interstitial (`surf_I`, adatom hillock outgrowth). For arriving adatoms/SIAs ($\Delta N < 0$) when `--surface-funnel-radius` ($r_f$, default $1.5\,a_0$) and `--surface-funnel-strength` ($\alpha_{\text{fun}}$, default `1.25`) are positive, the landing centroid shifts downhill along $+\nabla_\perp h$ by $\Delta\mathbf{x}_{\text{fun}} = 0.5\,r_f\,\nabla_\perp h / \sqrt{1 + |\nabla_\perp h|^2}$ and each candidate grid cell weight is modulated by the bounded height bias $\exp\!\big(\text{clip}(\alpha_{\text{fun}}(h_{ij}-h_0)/a_0, -4, +4)\big)$ over $\max(3.5\sigma_{\text{eff}}, r_f + 2\sigma_{\text{eff}})$ before normalization. This relaxes cryogenic/low-$T$ adatoms off steep peaks into adjacent low-lying step hollows while strictly preserving $\sum \Delta h_{ij}\Delta v\Delta w \equiv \Delta N\cdot\Omega$.
   - *Receding-surface defect sweep* (`PersistentDefectRegistry::sweep_defects_above_surface()`): any active bulk defect uncovered into vacuum ($u < h(v, w)$) by surface recession is cleanly removed (shrinking/dissolving its parent cluster), credited to $N_{V,\text{surf}}$ or $N_{I,\text{surf}}$, and deposited onto $h(v, w)$ (e.g., opening a subsurface void into a surface pit).
   This guarantees **two simultaneous exact conservation laws** to machine precision at every ion step (including covalent semiconductor amorphous swelling $V_{\text{am,swell}}$ and ingested ledger $(V_{\text{am}}, I_{\text{am}})$, which vanish identically for metals):
   $$(V_{\text{bulk}} + V_{\text{GB}} + V_{\text{am}}) - (I_{\text{bulk}} + I_{\text{GB}} + I_{\text{am}}) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}, \qquad \iint h(v, w)\,dv\,dw \equiv \bigl(N_{V,\text{surf}} - N_{I,\text{surf}}\bigr)\,\Omega - V_{\text{am,swell}}$$

3. **Unconditionally Stable Spectral Mullins Thermal Diffusion, Oblique Bradley–Harper Curvature Instability, Ehrlich–Schwoebel Step Barrier & Polycrystal GB Thermal Grooving:**
   Surface morphological relaxation couples per-cascade athermal ballistic smoothing / oblique Bradley–Harper anisotropic curvature destabilization [Bradley & Harper, *J. Vac. Sci. Technol. A* 6, 2390, 1988; Carter & Vishnyakov, *Phys. Rev. B* 54, 17647, 1996; Makeev, Cuerno & Barabási, *NIMB* 197, 2002] with temperature-dependent Mullins capillarity, Ehrlich–Schwoebel (ES) conserved mound coarsening [Villain, *J. Phys. I France* 1, 19, 1991; Mullins, *J. Appl. Phys.* 28, 333, 1957], and polycrystalline grain-boundary thermal grooving [Mullins, *Acta Metall.* 6, 414, 1958]:
   - **Ballistic + Oblique Bradley–Harper Step (`apply_ballistic_relaxation`, `--surface-bh-amp` default `1.0`):**
     $$\hat{h}_{\mathbf{k}}^{+} = \hat{h}_{\mathbf{k}}\,\exp\!\Bigl(\text{clamp}\!\Bigl(-\bigl[\nu_{\text{eff}} k^2 - g_\parallel(\theta) k_\parallel^2 - g_\perp(\theta) k_\perp^2 + B_{\text{bal}} k^4\bigr],\,-60,\,0.25\Bigr)\Bigr)$$
     where $\nu_{\text{eff}} = \nu_{\text{bal}} f_{\text{spike}}(E_{\text{nuc,surf}})\min(1, 1000/L_v L_w)$ uses $f_{\text{spike}} = \min(2.5, 0.35 + 0.65\sqrt{E_{\text{nuc,surf}}/(500 E_{\text{coh}})})$. At near-normal incidence ($\sin^2\theta \ll 1$), $\nu_{\text{eff}}$ dominates and smooths ripples; at oblique incidence, $g_\parallel \propto \sin^2\theta(1.8\cos^2\theta + 0.35)$ and $g_\perp \propto \sin^2\theta(0.95 - 0.55\cos^2\theta)$ drive intermediate-angle ripples ($\mathbf{k}\parallel\hat{\mathbf{b}}_\perp$) and grazing-angle $90^\circ$ mode rotation ($\mathbf{k}\perp\hat{\mathbf{b}}_\perp$), stabilized at high $k$ by ion-induced 4th-order hyperdiffusion $B_{\text{bal}} = (\nu_{\text{eff}} + \max(g_\parallel, g_\perp)) a_{\text{BH}}^2$.
   - **Coupled ETD1 Mullins + Conserved Ehrlich–Schwoebel + Polycrystal GB Grooving (`apply_mullins_relaxation`):**
     $$\frac{\partial h}{\partial t} = -B_s(T)\nabla_\perp^4 h - \nabla_\perp \cdot \!\left(\frac{\nu_{\text{ES}}(T)}{1 + |\nabla_\perp h|^2/s_0^2}\,\nabla_\perp h\right) + \mathcal{F}_{\text{GB}}(v,w), \qquad B_s(T) = \frac{D_s(T)\,\gamma_s\,\Omega^{4/3}}{k_B T}$$
     where $D_s(T) = \nu_0 a_s^2 \exp(-Q_s / k_B T)$ ($Q_s = 0.38\,E_{\text{coh}}$, $\gamma_s = 0.25\,E_{\text{coh}}/a_s^2$) and $\nu_{\text{ES}}(T) = c_{\text{ES}}\,D_s(T)\,\bigl(1 - e^{-E_{\text{ES}}/(k_B T)}\bigr)\,\exp\!\bigl(-(T / 0.45\,T_m)^4\bigr)$ (`--surface-es-strength` default `0.06`, $E_{\text{ES}} = 0.04\,E_{\text{coh}}$ via `--surface-es-barrier`, saturation slope $s_0 = 0.65$ via `--surface-es-slope-sat`; the $\exp(-(T / 0.45\,T_m)^4)$ thermal quenching confines ES mound destabilization to the physical $0.25\text{--}0.45\,T_m$ epitaxial window while letting Mullins capillarity smooth high-$T$ surfaces above $0.45\,T_m$). On polycrystals (`--surface-gb-groove` dihedral tangent $m_0$, default `0.16`), `CascadeEngine::run_cumulative()` triggers Phase 4B displacement rebaking (`0.05 a0` sensitivity) both prior to and immediately following `TemporalEvolutionManager::advance_time()` so $\delta_{\text{GB}}$ always samples live evolving grain boundaries without phase lag. Each boundary trace is weighted by Read–Shockley misorientation $f_{\text{RS}}(\theta_{\text{mis}})$, smoothed to zero across shrinking grains approaching dissolution via smoothstep taper $f_{\text{vanish}}(r_{\min}) \in [0, 1]$, capped at single-trace intensity at triple junctions, and solved with a screened capillary Green's kernel $\hat{h}_{\text{GB},\mathbf{k}}^{\text{eq}} = 2\,\widehat{m\delta}_{\text{GB},\mathbf{k}} / (k^2 + k_{\text{scr}}^2)$ ($\ell_{\text{scr}} = \max(25\text{ \AA}, 0.45\min(L_v, L_w))$) to prevent deep pit spikes when tiny grains dissolve, driving equilibrium dihedral grooves ($+h$) flanked by grain ridges ($-h$). All operators strictly leave $\hat{h}_{0,0}$ invariant (exact volume conservation) and integrate via zero-dependency 2D periodic R2C/C2R FFT / ETD1 sub-cycling, exporting `cumulative_surface_heightfield.{txt,vtk}` and 19-column `cumulative_dose_evolution.txt` telemetry.

4. **Viscoelastic Constitutive Upgrade (Corotational / Convected Jeffreys), Phase Gating (`--visc-amorph-only`) & Dual-Window Temporal Envelope Coupling (`--surface-rheology`):**
   When `--surface-rheology` is set to `corotational_jeffreys` (default benchmark framework) or `convected_jeffreys` (Oldroyd-B comparison branch), the purely dissipative Newtonian Orchard (1962) film response is generalized to a memory-kernel viscoelastic constitutive law bridged to event-driven BCA cascades via a non-intrusive **Dual-Window Temporal Envelope** (leaving `--surface-rheology newtonian` bit-identical to the Orchard baseline). Setting `--visc-amorph-only` (`config.visc_amorph_only = true`) phase-gates both Window I and Window II viscoelastic flow strictly to targets with an active `AmorphizationField` (`amorph_field != nullptr`), preventing crystalline metals at $300\text{ K}$ from entering the Window I transient liquid-film solver while keeping amorphous silicon bit-identical:
   - **Characteristic Timescale Bridge (`CascadeTemporalEnvelope`):** After each unmodified `simulate_cascade()` call, `CascadeEngine` estimates the ballistic traversal time $t_{\text{ballistic}} = R_{p,\text{eff}} / \bar{v} \sim 10^{-14}\text{–}10^{-13}\text{ s}$ ($\bar{v} = \frac{1}{2}\sqrt{2 E_0 / M_1}$) and the near-surface thermal-spike cooling lifetime $t_{\text{spike}} = R_{s,\text{surf}}^2 / (4 D_{\text{th}}) \sim 10^{-13}\text{–}10^{-11}\text{ s}$ (`ThermalSpikeGrid::compute_surface_spike_radius_A()` with sub-$\mu$ radius-of-gyration and molten-sphere lower bounds; $D_{\text{th}}$ from `MaterialDatabase::get_thermal_diffusivity_cm2_s()` or `--spike-dth`), defining the cascade Deborah number $De_{\text{spike}} = \lambda_1 / t_{\text{spike}}$ (`--visc-lambda1` or `--visc-de-target`) and inter-event Deborah number $De_{\text{flux}} = \lambda_1 / \Delta t_{\text{flux}}$.
   - **Window I — Transient Thermal-Spike Loading (`apply_viscoelastic_spike_envelope`, $[0, \min(t_{\text{spike}}, \Delta t_{\text{flux}})]$):** Distributes the per-cascade Carter–Vishnyakov + Bradley–Harper modal forcing over $N_{\text{sub}}$ substeps (`--spike-substeps`) weighted by a normalized temporal envelope $w(t)$ (`--spike-envelope exp|gauss|step`, $\int w(t)\,dt = 1$, carrying over any residual impulse when $\Delta t_{\text{flux}} < t_{\text{spike}}$). Each non-zero Fourier mode advances the coupled 2-state Jeffreys system $(\hat{h}_{\mathbf{k}}, \hat{q}_{\mathbf{k}})$ ($\beta = \lambda_2/\lambda_1 = \eta_s/\eta_0 \in (0, 1)$ via `--visc-beta`) using an exact $2\times 2$ Sylvester matrix exponential:
     $$\beta\,\dot{\hat{h}}_{\mathbf{k}}^{\text{ve}} + \hat{q}_{\mathbf{k}} = -\omega_{\text{Orch}}(k)\,\hat{h}_{\mathbf{k}}, \qquad \lambda_1 \dot{\hat{q}}_{\mathbf{k}} + \hat{q}_{\mathbf{k}} = (1-\beta)\,\dot{\hat{h}}_{\mathbf{k}}^{\text{ve}} + (1-\beta)\frac{\lambda_1}{\lambda_1 + t_{\text{spike}}}\dot{\hat{h}}_{\mathbf{k}}^{\text{bal}}(t)$$
     while every real-space grid cell updates its persistent polymeric extra-stress tensor $\boldsymbol{\tau}_p = (\tau_{11}, \tau_{22}, \tau_{33}, \tau_{12})$ under either:
     - *Corotational Jeffreys (Jaumann derivative):* exact norm-preserving analytical rotation-decay step in $(\frac{1}{2}N_1, \tau_{12})$, yielding strictly bounded shear thinning $\eta_{\text{CJ}}(\dot{\gamma}) = \eta_s + \eta_p / (1 + Wi^2)$ and exact negative second normal stress difference $N_2 = -N_1/2$ without extensional blow-up;
     - *Convected Jeffreys (Oldroyd-B upper-convected derivative):* constant shear viscosity, $N_2 = 0$ in simple shear, and extensional divergence for $\lambda_1 \dot{\epsilon} \ge 1/2$ (guarded by a `1e6 GPa` safety fuse setting `stress_diverged = 1`).
     Normal stress differences couple back to surface evolution via the conserved finite-slope traction flux $\mathbf{J}_N = -(h_{\text{eff}}^2 / \eta_{\text{eff}})\frac{N_1 + N_2}{1 + |\nabla_\perp h|^2}\nabla_\perp h$ ($\partial_t h \mathrel{+}= -\nabla_\perp\cdot\mathbf{J}_N$), vanishing as $\mathcal{O}(|\nabla_\perp h|^3)$ in the small-slope limit and preserving $\hat{h}_{0,0}$ identically.
   - **Window II — Inter-Cascade Rebound & Exact Stiff Creep (`apply_viscoelastic_relaxation`, $[t_{\text{load}}, \Delta t_{\text{flux}}]$):** Splits $\Delta t_{\text{relax}}$ into a short elastic-rebound stage $\Delta t_{\text{reb}} = \min(\Delta t_{\text{relax}}, 10\lambda_1)$ capturing post-spike recovery (`elastic_rebound_A`) and a long-time unconditionally stable exact 2-eigenvalue Jeffreys + Mullins propagator ($\lambda_2 s^2 + (1+\lambda_1\omega_0)s + \omega_0 = 0$, strictly real negative roots $s_{\text{fast}} < s_{\text{slow}} < 0$), seamlessly bridging 12+ decades of stiffness ($\lambda_1 \sim 10^{-12}\text{ s}$ to $\Delta t_{\text{flux}} \sim 1\text{ s}$) and exporting dedicated sidecar telemetry `cumulative_surface_rheology.txt` without altering the 19-column `cumulative_dose_evolution.txt` schema.

---

## 13. FCC Point Defect Cluster Generation, Four-State Collapse & Crystallographic Dislocation Reaction Network

In Face-Centered Cubic (FCC) metals (Cu, Ni, Al, Au, Ag, Pt, Pd, and austenitic alloys), point defect cluster morphology and microstructural evolution differ fundamentally from BCC metals. While BCC cluster physics is governed by the competition between glissile $\frac{1}{2}\langle 111 \rangle$ and sessile $a_0\langle 100 \rangle$ full prismatic loops, FCC cluster physics is controlled by the **$\{111\}$ intrinsic stacking fault energy ($\gamma_{\text{SFE}}$)** [Zinkle, *Compreh. Nucl. Mater.* 1, 2012, 65–98; Hirth & Lothe, *Theory of Dislocations*, 1982].

### 13.1 Calibrated Four-State FCC Cluster Energetics (ZSW 1987 Formulation)
For an FCC crystal with lattice parameter $a_0$, atomic volume $\Omega = a_0^3 / 4$, isotropic shear modulus $\mu_{\text{shear}} \approx 0.26 (E_{\text{coh}} / \Omega)$, Poisson ratio $\nu = 0.33$, orientation-averaged surface energy $\gamma_s \approx E_{\text{coh}} / (2.8 a_0^2)$, and $\{111\}$ intrinsic stacking fault energy $\gamma_{\text{SFE}}$:

1. **State 0 — 3D Spherical Void (`!is_loop && !is_sft`):**
   $$r_v(S) = \left( \frac{3 S \Omega}{4\pi} \right)^{1/3}, \qquad E_{\text{void}}(S) = 4\pi r_v^2 \gamma_s$$

2. **State 1 — 3D Stacking Fault Tetrahedron (`is_sft = true`, Vacancy Only, $S_V \ge 6$):**
   Bounded by six $\vec{b}_{\text{sr}} = \frac{1}{6}\langle 110 \rangle$ stair-rod dislocations ($b_{\text{sr}} = \frac{\sqrt{2}}{6}a_0$) of edge length $L = a_0 \sqrt{S_V / 2}$ and four $\{111\}$ stacking fault triangles ($A_{\text{SFT}} = \sqrt{3} L^2$) [Silcox & Hirsch, 1959; Zinkle, Seitzman, & Wolfer, 1987, Eq. (3)]:
   $$E_{\text{SFT}}(S_V) = \frac{6 \mu_{\text{shear}} b_{\text{sr}}^2 L}{4\pi (1 - \nu)} \left[ \ln\left( \max\left(1.0, \, \frac{L}{b_{\text{sr}}}\right) \right) + 0.40 \right] + \sqrt{3} L^2 \gamma_{\text{SFE}}$$
   Effective interaction circumradius:
   $$r_{\text{SFT}}(S_V) = \frac{\sqrt{6}}{8} a_0 \sqrt{S_V}$$
   Diffusion sink strength: $k_{\text{SFT}}^2 = 4\pi r_{\text{SFT}} \rho$, with bias factors $Z_I = 1.05, Z_V = 1.00$. SFTs are strictly excluded from 3D void Ostwald ripening.

3. **State 2 — 2D Sessile Faulted Frank Loop (`is_loop = true`, `is_faulted = true`, $\vec{b}_F = \frac{1}{3}\langle 111 \rangle$):**
   $$b_F = \frac{a_0}{\sqrt{3}}, \quad R_F = \sqrt{\frac{S \Omega}{\pi b_F}}$$
   $$E_{\text{Frank}}(S) = \frac{\mu_{\text{shear}} b_F^2}{2(1 - \nu)} R_F \left[ \ln\left( \max\left(1.5, \, \frac{4 R_F}{b_F}\right) \right) - 1 + E_{\text{core}} \right] + \pi R_F^2 \gamma_{\text{SFE}}$$

4. **State 3 — 2D Glissile Perfect Prismatic Loop (`is_loop = true`, `is_faulted = false`, $\vec{b}_P = \frac{1}{2}\langle 110 \rangle$):**
   $$b_P = \frac{a_0}{\sqrt{2}}, \quad R_P = \sqrt{\frac{S \Omega}{\pi b_P}}$$
   $$E_{\text{perfect}}(S) = \frac{\mu_{\text{shear}} b_P^2}{2(1 - \nu)} R_P \left[ \ln\left( \max\left(1.5, \, \frac{4 R_P}{b_P}\right) \right) - 1 + E_{\text{core}} \right]$$

### 13.2 Stage 1: In-Cascade Collapse & Non-Degenerate Boltzmann Partitioning
- **Vacancy Core Collapse:** When $E_{\text{sub}} \ge \mu$ and $S_V \ge S_{\min}^{\text{FCC}} = 10$:
  $$P_{\text{collapse}}^{\text{FCC}}(S_V) = \beta_{\text{FCC}} \cdot \left[ 1 - \exp\left( - \frac{S_V - S_{\min}^{\text{FCC}}}{S_{\text{scale}}^{\text{FCC}}} \right) \right], \quad \beta_{\text{FCC}} = 0.55, \, S_{\text{scale}} = 15.0$$
- **Per-Defect Excess Energy Boltzmann Weighting:**
  $$w_\alpha = \exp\left( - \frac{\Delta E_\alpha(S_V)}{S_V \cdot k_B T_{\text{eff}}} \right), \quad T_{\text{eff}} = 2500\text{ K}, \quad \alpha \in \{\text{SFT}, \text{Frank}, \text{perfect}\}$$
- **$\gamma_{\text{SFE}}$-Coupled Interstitial Cluster Partitioning:**
  $$P_{\text{glissile}}(\text{SIA}) = \text{clamp}\left( \frac{\gamma_{\text{SFE}} - 20.0}{150.0}, \; 0.10, \; 0.85 \right), \quad P_{\text{Frank}}(\text{SIA}) = 1.0 - P_{\text{glissile}}$$

### 13.3 Stage 2 & 3: Reaction Network & Channel Clearing
- **Void Stability:** 3D spherical voids suppress spontaneous shear collapse in stress-free thermal aging; all vacancy clusters ($S_V \ge 2$, including 3D voids, Frank/perfect loops, and SFTs) evolve under unified Stage V coupled net thermal emission (Gibbs–Thomson / Silcox–Whelan / ZSW capillarity) and $R_j$-weighted Ostwald ripening ($S_V > 6$).
- **Frank Loop Thermodynamic Unfaulting:** Triggered when $E_{\text{perfect}}(S) < E_{\text{Frank}}(S)$ with activation barrier $\Delta E = \max(0, \Delta F + 1.8\text{ eV})$, rotating Burgers vector to coplanar $\frac{1}{2}\langle 110 \rangle$.
- **Dislocation Reactions:**
  - **Case A1:** $0^\circ$ collinear merge into single glissile loop ($S_1 + S_2$).
  - **Case A2:** $60^\circ$ intersecting $\frac{1}{2}\langle 110 \rangle$: forms sessile Lomer-Cottrell lock ($\eta_S \le 2.5, T < 0.28\,T_m$) or exothermic zipping via vector subtraction $\vec{b}_1 - \vec{b}_2$ projected onto canonical positive-hemisphere variant ($\eta_S > 2.5$ or $T \ge 0.28\,T_m$).
  - **Case A3:** $90^\circ$ orthogonal $\frac{1}{2}\langle 110 \rangle$: forms sessile Hirth lock or dominant loop absorption.
  - **Case A4:** Shockley sweeping unfaulting: Glissile $\frac{1}{2}\langle 110 \rangle$ sweeps and absorbs Frank loop / SFT.
  - **Case B4:** Dislocation channel clearing: Glissile SIA loop + vacancy SFT mutual annihilation with strict $N_V \equiv N_I$ integer Frenkel pair conservation.

### 13.6 HCP Point Defect Cluster Morphology (`<a>` vs. `<c>` Loops), Collapse & Dislocation Reactions

In Hexagonal Close-Packed (HCP) metals with $c/a < 1.633$ (e.g., $\alpha$-Ti with $a_0 = 2.951\text{ \AA}, c_0 = 4.684\text{ \AA}$, $\alpha$-Zr), the simulator operates in the orthorhombic HCP basis ($x \parallel [11\bar{2}0]$, $y \parallel [\bar{1}100]$, $z \parallel [0001]$) with exact atomic volume $\Omega_{\text{HCP}} = \frac{\sqrt{3}}{4} a_0^2 c_0$ ($17.66\text{ \AA}^3$ in Ti) and basal $I_1$ stacking fault energy $\gamma_{I_1}$ ($150\text{ mJ/m}^2$ in Ti, $135\text{ mJ/m}^2$ in Zr):

1. **Canonical Loop Families (`<a>` Prismatic vs. `<c>` Basal Faulted) [Griffiths, *JNM* 159, 1988]:**
   - **`<a>`-type Perfect Prismatic Loops ($\vec{b}_a = \frac{1}{3}\langle 11\bar{2}0 \rangle$):** Three basal directions $\vec{b}_a \in \{ a_0(1,0,0),\; a_0(\tfrac{1}{2}, \tfrac{\sqrt{3}}{2}, 0),\; a_0(-\tfrac{1}{2}, \tfrac{\sqrt{3}}{2}, 0) \}$, $|\vec{b}_a| = a_0$, $|b_z| \le 0.25 c_0$, `is_faulted = false`, **1D glissile** (`is_glissile = true` for $4 \le S \le 150$). All HCP interstitial loops ($S \ge 4$) are assigned to the `<a>` prismatic family.
   - **`<c>`-component Basal Faulted Loops ($\vec{b}_c = \frac{1}{6}\langle 20\bar{2}3 \rangle$):** Six basal-partial directions $\pm \frac{a_0}{\sqrt{3}}\hat{\mathbf{p}}_k + \frac{c_0}{2}\hat{\mathbf{z}}$ ($|\vec{b}_c| = \sqrt{a_0^2/3 + c_0^2/4} \approx 0.981 a_0$ in Ti, $|b_z| > 0.25 c_0$), `is_faulted = true`, **strictly sessile** (`is_glissile = false`), evolving solely by climb and Silcox–Whelan thermal vacancy emission.

2. **Two-Stage Vacancy Collapse (`<a>` vs. `<c>` Competition):**
   - *Stage 1 (In-Cascade):* For $E_{\text{sub}} \ge \mu$ and $S_V \ge S_{\min}^{\text{HCP}} = 18$, vacancy cores collapse with probability $P_{\text{collapse}}^{\text{HCP}} = \beta_{\text{HCP}}[1 - \exp(-(S_V - S_{\min}^{\text{HCP}})/S_{\text{scale}}^{\text{HCP}})]$ ($\beta_{\text{HCP}} = 0.40$, $S_{\text{scale}}^{\text{HCP}} = 18.0$), branching between `<a>` prismatic and `<c>` basal faulted loops via per-defect excess energy Boltzmann weighting ($E_{\text{loop}}^{\langle a\rangle}$ vs. $E_{\text{loop}}^{\langle c\rangle} + \pi R_c^2 \gamma_{I_1}$ at $T_{\text{eff}} = 2500\text{ K}$, or override `--hcp-vloop-c-ratio`).
   - *Stage 2 (Thermally Activated):* Competing Arrhenius shear-collapse rates $\Gamma_a, \Gamma_c$ convert 3D voids into `<a>` or `<c>` loops during inter-cascade aging.

3. **HCP Crystallographic Dislocation Reaction Network:**
   - **Same-Type `<a> + <a>`:** Collinear merge ($\cos\theta > 0.95$); $60^\circ$ intersecting basal loops ($0.40 < \cos\theta < 0.60$, forming a closed basal triangle $\vec{b}_1 \pm \vec{b}_2 = \vec{b}_3$) zip exothermically into the third canonical glissile `<a>` loop when $\eta_S > 2.5$ or $T \ge 0.28\,T_m$, else pin into a sessile junction.
   - **Same-Type `<a> + <c>`:** Large disparity ($\eta_S > 3.0$) yields absorption preserving the dominant loop's Burgers vector and fault state; comparable sizes lock into a sessile junction (`is_glissile = false`).
   - **Opposite-Type `I + V`:** Coaxial cylinder annihilation, pipe-diffusion consumption ($\eta_S \ge 2.0$), or partial chord annihilation + dipole pinning with exact integer conservation.

---

## 14. Polycrystalline Target Dynamics, Grain Boundary Physics & Multiscale Co-evolution

This section provides the mathematical and algorithmic formulation of the Polycrystal & Grain Boundary Co-evolution Pipeline (Phases 0 – 4B), bridging single-crystal ballistic BCA transport, anisotropic discrete graph thermal spikes, grain boundary sink networks, and dynamic Laguerre-Voronoi grain coarsening.

### 14.1 Polycrystalline Microstructure & Voxel-Free Analytical Laguerre-Voronoi Geometry (Phase 0)

A polycrystalline aggregate of $N_g$ grains is parameterized by grain seed positions $\mathbf{s}_i$, Laguerre weights $w_i = r_i^2$, and Bunge Euler angles $(\phi_1, \Phi, \phi_2)_i$.

#### 1. Bunge Euler Coordinate Frame Transformation
The orientation of grain $g$ is defined by Bunge $Z_1\text{-}X\text{-}Z_2$ convention Euler angles (Bunge, 1982). The transformation matrix $\mathbf{R}_g$ from the local crystallographic frame to the global sample frame is:

$$
\mathbf{R}_g = \mathbf{R}_z(\phi_1) \, \mathbf{R}_x(\Phi) \, \mathbf{R}_z(\phi_2)
$$

The inverse transformation from sample coordinates to the local grain frame is given by its transpose:

$$
\mathbf{R}_g^T = \mathbf{R}_z(-\phi_2) \, \mathbf{R}_x(-\Phi) \, \mathbf{R}_z(-\phi_1)
$$

The minimum misorientation angle $\Delta\theta_{ij}$ across a grain boundary between grains $i$ and $j$ is evaluated against all 24 proper rotational symmetry matrices $\mathbf{O}_k \in \mathcal{O}$ of the cubic system:

$$
\Delta\theta_{ij} = \min_{k \in [1, 24]} \arccos\left( \frac{\text{Tr}(\mathbf{R}_i^T \mathbf{R}_j \mathbf{O}_k) - 1}{2} \right)
$$

#### 2. Voxel-Free Analytical Laguerre-Voronoi & $64^3$ Hint-Grid Acceleration
Instead of allocating a dense 3D voxel array (`PolyVoxel` RAM $= 0\text{ MB}$, eliminating $\sim 40\text{--}100\text{ GB}$ memory barriers at mesoscopic grain sizes $d_g \ge 500\text{ nm}$), grain membership and grain boundary proximity are evaluated analytically in $\mathcal{O}(1)$ average time. For any query point $\mathbf{x}$, the weighted power distance (Aurenhammer, 1987) to seed $i$ is:

$$
d_{\text{power}}^2(\mathbf{x}, \mathbf{s}_i) = \|\Delta\mathbf{x}_{\text{PBC}}(\mathbf{x}, \mathbf{s}_i)\|^2 - w_i, \qquad w_i = r_i^2
$$

where lateral Periodic Boundary Conditions (PBC) are enforced along the $Y$ and $Z$ axes via the minimum image convention:

$$
\Delta y_{\text{PBC}} = y - s_{i,y} - L_y \left\lfloor \frac{y - s_{i,y}}{L_y} + 0.5 \right\rfloor
$$

(and identically along $Z$). In addition, collision-partner retrieval periodically wraps the depth coordinate ($+X$) into the primary unit cell ($k_x = \lfloor (x - x_0)/L_x \rfloor$) so high-energy cascades (e.g., $500\text{ keV}$) exceeding the base cell depth propagate across seamless periodic grain layers.

For each grain $i$, candidate Laguerre half-space dividing planes (`LaguerreNeighborPlane`) to neighboring seeds $j$ are precomputed and sorted in ascending order of plane offset $h_{ij}$:

$$
h_{ij} = \frac{\|\mathbf{d}_{ij}\|^2 + w_i - w_j}{2\|\mathbf{d}_{ij}\|}, \qquad \hat{\mathbf{n}}_{ij} = \frac{\Delta\mathbf{x}_{\text{PBC}}(\mathbf{s}_i, \mathbf{s}_j)}{\|\mathbf{d}_{ij}\|}, \qquad r_{\text{safe},i} = \max\left(0,\; h_{i,0} - \frac{1}{2}\delta_{\text{GB}}\right)
$$

Using the PBC displacement $\mathbf{u} = \Delta\mathbf{x}_{\text{PBC}}(\mathbf{s}_i, \mathbf{x})$, the signed perpendicular distance to facet $(i, j)$ is identical to the power-distance form:

$$
d_\perp(\mathbf{x}, \text{facet}_{ij}) = h_{ij} - \mathbf{u}\cdot\hat{\mathbf{n}}_{ij} = \frac{d_{\text{power}}^2(\mathbf{x}, \mathbf{s}_j) - d_{\text{power}}^2(\mathbf{x}, \mathbf{s}_i)}{2\|\mathbf{d}_{ij}\|}
$$

A point crosses hyperplane $j$ whenever $d_\perp < 0$, and lies inside the grain boundary transition zone (`is_gb_voxel = true`, unscaled default buffer width $\delta_{\text{GB}} = 5.0\text{ \AA}$) whenever $\min_j d_\perp \le \frac{1}{2}\delta_{\text{GB}}$.

To accelerate arbitrary global spatial queries (`find_owner_grain`) to $\mathcal{O}(1)$ regardless of grain count, a compact fixed-size $64^3$ coarse hint grid (`SeedHintCell`, $262{,}144 \times 4\text{ B} = 1\text{ MB}$ total RAM) stores each coarse cell's nominal grain ID and marks `is_deep_interior = 1` when:

$$
\min_j d_\perp(\mathbf{x}_{\text{cell}}, \text{facet}_{ij}) > \frac{1}{2}\delta_{\text{GB}} + 1.05\,R_{\text{cell}}, \qquad R_{\text{cell}} = \frac{1}{2}\sqrt{\Delta x_{\text{cell}}^2 + \Delta y_{\text{cell}}^2 + \Delta z_{\text{cell}}^2}
$$

By the triangle inequality, any query falling inside an `is_deep_interior` hint cell is guaranteed to belong strictly to the cached grain interior without inspecting neighbor planes; otherwise, `find_owner_grain()` verifies $r_{\text{safe},i}$ or performs up to 3 greedy adjacency hops across grain neighbors (with full-seed fallback if needed) and synthesizes the 12-byte `PolyVoxel` descriptor (`uint16_t` grain/neighbor IDs, `uint32_t patch_id` with `INVALID_PATCH_ID = 0xFFFFFFFFu` sentinel) strictly on the fly (`get_voxel_at()`).

#### 3. Hint-Pruned Sparse Active Patch Allocation
To avoid integer hash collision, dense 3D voxel scans, and memory bloat across $N_g$ grains, mesoscopic GB patch descriptors (`AnalyticalPatchInfo`) are generated dynamically via hint-pruned virtual boundary sampling:
1. A virtual coarse sampling lattice uses adaptive step $\Delta_{\text{eff}} = \max(\Delta_{\text{vox}}, L_{\max}/200)$ (clamped to $10\text{--}200$ points per axis), skipping any point whose enclosing $64^3$ `SeedHintCell` is marked `is_deep_interior`.
2. Boundary-proximal samples satisfying $d_\perp \le \frac{1}{2}\max(\delta_{\text{GB}}, 1.25\,\Delta_{\text{eff}})$ are mapped via adaptive coarse patch cell size $\Delta_{\text{patch,eff}} = \max(\Delta_{\text{patch}}, L_{\max}/40)$ ($\Delta_{\text{patch}} = 12.0\text{ \AA}$ baseline) into a 64-bit facet-cell key:

$$
\text{Key}(g_1, g_2, c) = (\min(g_1, g_2) \ll 36) \mid (\max(g_1, g_2) \ll 20) \mid c
$$

3. Unique keys receive monotonically increasing 32-bit indices (`uint32_t patch_id`, bounded by `MAX_ACTIVE_PATCHES = 0x7FFFFFFEu`, eliminating `uint16_t` saturation for $\ge 90\text{ nm}$ or high-grain aggregates while preserving up to $65{,}535$ grains via `0xFFFF` grain sentinels and 20-bit coarse cells), and any active Voronoi neighbor pair lacking a sampled patch receives a deterministic midpoint fallback patch so small or thin facets are never omitted.

#### 4. Homothetic Grain-Size Scaling & Fluence/Flux Box Coupling
A single reference `.seed` / `.euler` topological aggregate (mean grain size $\bar{d}_g^{(0)}$, reference lateral length $L_{y,0}$) can be scaled homothetically to sweep grain sizes (e.g., $d_g = 5\text{ nm} \to 500\text{ nm}$) while preserving dimensionless topology:

$$
\lambda = \begin{cases} d_g^{\text{target}} / \bar{d}_g^{(0)}, & \text{if } d_g^{\text{target}} > 0\text{ (\`--grain-size\`)} \\ (-S_{\text{poly}}) / L_{y,0}, & \text{if } S_{\text{poly}} < 0 \\ S_{\text{poly}}, & \text{otherwise (\`--poly-scale\`)} \end{cases}
$$

Geometric extents (`box_start`, `box_end`, `box_size`), grain centroids $\mathbf{s}_i$, radii $r_i$, Laguerre weights $w_i \leftarrow \lambda^2 w_i$, and grain sizes $d_g^{(i)}$ scale by $\lambda$, whereas physical GB transition width ($\delta_{\text{GB}} = 5.0\text{ \AA}$) and base patch size remain invariant.

When `--poly-scale 1.0` and `--grain-size` are unset and lateral box size is not manually overridden, `compute_implied_seed_box_size_A()` optionally computes an implied lateral dimension $L_{\text{implied}}$ from fluence/ion-count or flux/inter-cascade time arguments:

$$
L_{\text{implied}} = \begin{cases} 10^8 \sqrt{\dfrac{N_{\text{ions}}}{\Phi_{\text{ions/cm}^2}}}, & \text{with \`--fluence\` and explicit \`--ions\`} \\ \dfrac{10^8}{\sqrt{\phi_{\text{ions/(cm}^2\cdot\text{s})} \cdot \Delta t_{\text{event}}}}, & \text{with \`--flux\` and explicit \`--delta-t\`} \end{cases}
$$

After box alignment, `resolve_poly_box_and_dose_schedule()` couples the finalized BCA lateral cross-sectional area $A_{\text{cm}^2} = (L_x^{\text{BCA}} L_y^{\text{BCA}}) \times 10^{-16}\text{ cm}^2$ back to ion count $N_{\text{ions}} = \max(1, \operatorname{round}(\Phi A_{\text{cm}^2}))$ (when `--fluence` is given without explicit `--ions`) and inter-cascade interval $\Delta t_{\text{event}} = 1 / (\phi A_{\text{cm}^2})$ (when `--flux` is given without explicit `--delta-t`).

#### 5. Energy-Dependent Box Capping and the $\pm 10\%$ Snap Rule
Simulating a full mesoscopic $500\text{ nm}$ lateral window ($A = 2.5 \times 10^{-9}\text{ cm}^2$) at $\Phi = 10^{14}\text{ ions/cm}^2$ would require $2.5 \times 10^7$ cascades, even though individual cascades occupy a lateral damage envelope bounded by incident ion energy $E_{\text{ion}}$. To enable automated high-throughput polycrystal benchmarks, `SimulationConfig::compute_energy_box_cap_A()` defines an energy-dependent Representative Volume Element (RVE) lateral cap:

$$
L_{\text{cap}}(E_{\text{ion}}) = 200.0 \left[ \max\left(0.02,\; \frac{E_{\text{ion}}}{50{,}000\text{ eV}}\right) \right]^{0.40}\; [\text{\AA}]
$$

Given each lateral dimension $L_{\text{seed}}$ of the scaled `.seed` box, `compute_aligned_or_capped_box_dim()` applies an automatic **$\pm 10\%$ Snap Rule** (`box_cap_snap_tol = 0.10` default, controlled via `--auto-box-cap`, `--no-auto-box-cap`, and `--box-cap-tol`):

$$
L_{\text{BCA}} = \begin{cases} L_{\text{seed}}, & \text{if } \neg\text{auto\_box\_cap} \;\lor\; L_{\text{seed}} \le L_{\text{cap}} \;\lor\; \min\!\left(\dfrac{|L_{\text{seed}} - L_{\text{cap}}|}{L_{\text{seed}}},\; \dfrac{|L_{\text{seed}} - L_{\text{cap}}|}{\max(1.0, L_{\text{cap}})}\right) \le \varepsilon_{\text{snap}} \\ L_{\text{cap}}, & \text{otherwise} \end{cases}
$$

Whenever the periodic seed cell lies within tolerance of $L_{\text{cap}}$, $L_{\text{BCA}}$ snaps exactly to $L_{\text{seed}}$ to avoid boundary truncation artifacts; for ultra-coarse microstructures ($L_{\text{seed}} \gg L_{\text{cap}}$), the lateral irradiation window caps at $L_{\text{cap}}$ while preserving physical grain topology and scaling total shots to $N_{\text{ions}} = \Phi A_{\text{BCA}}$.

---

### 14.2 Local Frame Ballistic Transport & The Double Boundary Exclusion Gate (Phase 1B)

#### 1. Local Frame Collision Generation
When a projectile or recoil traverses grain $g$, its spatial coordinates and velocity are projected into the local crystal lattice:

$$
\mathbf{x}_{\text{loc}} = \mathbf{R}_g^T (\mathbf{x} - \mathbf{s}_g), \qquad \mathbf{v}_{\text{loc}} = \mathbf{R}_g^T \mathbf{v}
$$

Candidate collision partners $\mathbf{x}_{\text{atom,loc}}$ generated along crystallographic rows are mapped back to global coordinates using depth-periodic tiling $k_x = \lfloor (x - x_0)/L_x \rfloor$ so trajectories deeper than the base unit cell see seamless periodic grain seeds:

$$
\mathbf{x}_{\text{atom}} = \mathbf{s}_{g,\text{eff}} + \mathbf{R}_g \mathbf{x}_{\text{atom,loc}}
$$

#### 2. Double Boundary Exclusion Gate
To eliminate artificial Coulomb singularities ($b \to 0$) arising from unrelaxed lattice extrapolation across intersecting grain boundaries, all candidate collision atoms pass through a two-stage filter:

1. **Domain Ownership Gate:** Candidate atom ownership is queried via analytical `get_voxel_at()` ($64^3$ hint-grid + Laguerre hyperplane check in $\mathcal{O}(1)$ average time). If $\text{grain}(\mathbf{x}_{\text{atom}}) \neq g_{\text{current}}$, the atom belongs to an unphysical mathematical extrapolation into neighbor territory and is purged immediately.
2. **GB Hard-Core Cutoff Gate:** When the projectile lies within an analytical boundary transition buffer (`is_gb_voxel == true`), candidate atoms must satisfy a minimum physical separation (Samaras et al., 2003):

   $$
   \|\mathbf{x}_{\text{atom}} - \mathbf{x}_0\| \ge r_{\min}^{\text{GB}} = 0.65 \, d_{\text{NN}} \approx 1.61\text{ \AA} \quad (\text{BCC Fe})
   $$

   If violated, the overlapping site is rejected, and the projectile coasts forward by a safe step $dx_{\min} = 0.5 r_{\min}^{\text{GB}}$ to cross the boundary smoothly.

#### 3. Misorientation-Modulated Threshold Reduction
Disordered grain boundaries exhibit reduced displacement threshold energies and enhanced static disorder governed by the Read-Shockley relation (Read & Shockley, 1950):

$$
u_{\text{GB}}^2(\Delta\theta) = \left( u_{\text{GB},\max} \sin\left[ \frac{\pi}{2} \min\left(1.0, \frac{\Delta\theta}{\theta_{\text{HAGB}}}\right) \right] \right)^2, \quad \theta_{\text{HAGB}} = 15^\circ, \; u_{\text{GB},\max} = 0.15 a_0
$$

$$
E_d^{\text{GB}}(\hat{\mathbf{u}}_{\text{loc}}, \Delta\theta) = E_d(\hat{\mathbf{u}}_{\text{loc}}) \cdot \left[ 1.0 - 0.50 \sin\left( \frac{\pi}{2} \min\left(1.0, \frac{\Delta\theta}{15^\circ}\right) \right) \right]
$$

#### 4. Ballistic De-biasing Principle (Phase 1B vs. Phase 2B Separation)
To eliminate unphysical double counting between athermal BCA recoil generation and mesoscopic thermal spike quenching, the simulation pipeline enforces a strict de-biasing separation of responsibilities:
1. **Phase 1B Ballistic Scope:** The dynamically reduced threshold $E_d^{\text{GB}}(\hat{\mathbf{u}}_{\text{loc}}, \Delta\theta)$ is utilized *strictly* for:
   - Kinematic scattering cross-sections and stopping power dissipation.
   - Secondary recoil branching: recoils with transferred kinetic energy $T_k > E_d^{\text{GB}}$ branch into sub-trajectories, expending binding energy $E_b$; sub-threshold transfers $T_k \le E_d^{\text{GB}}$ are converted directly to thermal lattice vibrations.
   - Energy deposition into the `ThermalSpikeGrid` discrete voxel lattice.
2. **Defect Persistence Bypass:** Phase 1B explicitly bypasses registering stable interstitial-vacancy pairs into `PersistentDefectRegistry`. All surviving defect yields, spatial clustering, and interfacial defect absorption are adjudicated solely in **Phase 2B**.

---

### 14.3 27-Neighborhood Graph Diffusion & Boundary Pre-Melting (Phase 2B)

#### 1. Discrete Graph Thermal Spike Diffusion
Thermal spike energy diffusion across each active sub-cascade `ThermalSpikeGrid` queries `get_voxel_at()` on-the-fly (without a global 3D microstructure voxel array) to modulate local neighborhood weights:

$$
w(\text{idx} \to \text{n\_idx}) = w_0 \times \begin{cases} \alpha_\parallel = 1.50, & \text{if } \text{is\_gb}(\text{idx}) \land \text{is\_gb}(\text{n\_idx}) \text{ (tangential boundary wetting)} \\ \alpha_\perp = 0.45, & \text{if } \text{grain}(\text{idx}) \neq \text{grain}(\text{n\_idx}) \text{ (cross-boundary Kapitza resistance)} \\ 1.00, & \text{intra-grain bulk diffusion} \end{cases}
$$

Dynamic normalization ensures strict conservation of total cascade thermal energy:

$$
\tilde{w}_k = \frac{w_k}{\sum_{j=1}^{27} w_j}, \qquad \sum_{k=1}^{27} \tilde{w}_k \equiv 1.0
$$

#### 2. Local Boundary Pre-Melting Enthalpy
Due to excess interfacial free energy, grain boundaries melt at a reduced enthalpy threshold:

$$
E_{\text{melt}}^{\text{local}}(\mathbf{x}) = \eta_{\text{melt}} E_m, \qquad \eta_{\text{melt}} = 0.75
$$

---

### 14.4 Molten Spike Quench, Thermodynamic Scaling & Dual-Step Polarized Defect Partition (Phase 2B)

When a subcascade thermal spike quenches near or across a grain boundary, point defects undergo polarized spatial partitioning governed by local boundary thermodynamics and geometry. Phase 2B acts as the sole arbiter of surviving defect production.

#### 1. Analytical Laguerre Offset Distance & Effective Interaction Cross-Section
For each molten subcascade core centered at $\mathbf{c}_{\text{core}}$ with damage energy $E_{\text{sub}}$, the engine queries the exact perpendicular distance $d_{\text{offset}}$ to the nearest Laguerre boundary dividing plane via `poly_topo->get_distance_to_nearest_gb(c_core)`.

In a 3D Laguerre-Voronoi tessellation, the dividing plane between grain $i$ and neighbor grain $j$ satisfies the radical plane condition $d_{\text{power}}^2(\mathbf{x}, \mathbf{s}_i) = d_{\text{power}}^2(\mathbf{x}, \mathbf{s}_j)$. For any point $\mathbf{c}_{\text{core}} \in \text{grain } i$, the exact orthogonal distance to the facet dividing plane is evaluated analytically in $\mathcal{O}(1)$ time over active neighbors $\mathcal{N}(i)$:

$$
d_\perp(\mathbf{c}_{\text{core}}, \text{facet}_{ij}) = \frac{\left| d_{\text{power}}^2(\mathbf{c}_{\text{core}}, \mathbf{s}_j) - d_{\text{power}}^2(\mathbf{c}_{\text{core}}, \mathbf{s}_i) \right|}{2 \|\Delta\mathbf{x}_{\text{PBC}}(\mathbf{s}_i, \mathbf{s}_j)\|}
$$

$$
d_{\text{offset}}(\mathbf{c}_{\text{core}}) = \min_{j \in \mathcal{N}(i)} d_\perp(\mathbf{c}_{\text{core}}, \text{facet}_{ij})
$$

The molten core radius $\sigma_v$ and crowdion glide outer perimeter $R_s$ scale with subcascade energy:

$$
\sigma_v(E_{\text{sub}}) = k_v \left( \frac{E_{\text{sub}}}{\rho_{\text{atomic}} E_{\text{coh}}} \right)^{1/3}, \qquad R_s = \sigma_v + \Delta R_{\text{glide}}
$$

The effective geometric interaction cross-sectional area intersecting the boundary is:

$$
L_{\text{eff}}^2(E_{\text{sub}}, d_{\text{offset}}) = 2.10 \, \sigma_v^2(E_{\text{sub}}) \max\left( 0.0, \; 1.0 - \left( \frac{d_{\text{offset}}}{R_s} \right)^2 \right) \quad [\text{\AA}^2]
$$

When $d_{\text{offset}} \ge R_s$, the cascade does not physically reach the boundary ($L_{\text{eff}}^2 = 0$), recovering bulk single-crystal behavior.

#### 2. Four-Regime Thermodynamic Scaling Parameter Model
The interfacial defect generation capacity is governed by the characteristic thermodynamic scaling parameter $S_{\text{GB}} = (\gamma / E_{\text{FP}}^{\text{gb}})$, defined across four $C^1$-continuous regimes as a function of crystallographic misorientation $\Delta\theta$:

1. **Regime I: Probabilistic Coincidence Site Lattice (CSL) Cusps ($\Sigma 3 / \Sigma 11$):**
   Under the 24 cubic symmetry operators $\mathcal{O}_h$, 3D misorientations are bounded by the Mackenzie limit ($\Delta\theta \le 62.8^\circ$). Ideal $\langle 110 \rangle$ tilt boundaries exhibit deep energy cusps at $70.53^\circ$ and $109.47^\circ$ ($\Sigma 3$, reduced to $60.0^\circ$), and $129.52^\circ$ ($\Sigma 11$, reduced to $50.48^\circ$).
   During Phase-0 initialization, facets matching the tolerance window $|\Delta\theta - \theta_{\text{CSL}}| \le 2.0^\circ$ are probabilistically sampled via a deterministic MurmurHash3/SplitMix32 hash on `facet_key` with probability $P_{\text{CSL}} = 0.10$:
   - $\Sigma 3$ coherent twin facets: $S_{\Sigma 3} = 0.15\text{ nm}^{-2} = 0.0015\text{ \AA}^{-2}$.
   - $\Sigma 11$ facets: $S_{\Sigma 11} = 2.50\text{ nm}^{-2} = 0.0250\text{ \AA}^{-2}$.
   Static hashing ensures $100\%$ temporal repeatability across simulation restarts and rebaking events.

2. **Regime II: Low-Angle Grain Boundaries ($0^\circ < \Delta\theta \le 15^\circ$, Read-Shockley Coupled Softening):**
   Composed of discrete dislocation arrays, LAGB interfacial energy follows the Read-Shockley logarithmic scaling $\gamma(\Delta\theta) \propto \Delta\theta(A - \ln\Delta\theta)$, while dislocation core overlap couples with vacancy-interstitial formation energy softening $E_{\text{FP}}^{\text{gb}}(\Delta\theta) = E_{\text{FP}}^{\text{bulk}} - \kappa \Delta\theta$. Defining $u = \Delta\theta / 15^\circ \in (0, 1]$, the scaling parameter is parameterized as:

   $$
   S_{\text{RS}}(\Delta\theta) = (\eta_{15} S_{\text{HAGB}}) \frac{u(1 - \ln u)}{\rho_E - (\rho_E - 1)u}
   $$

   where $\eta_{15} = 0.80$ anchors the value at $\Delta\theta = 15^\circ$ ($S_{\text{RS}}(15^\circ) = 0.80 \times 6.50 = 5.20\text{ nm}^{-2}$), and $\rho_E = 1.60$ represents the formation energy ratio $E_{\text{FP}}^{\text{bulk}} / E_{\text{FP}}(15^\circ)$.
   The one-sided left derivative at the boundary $\Delta\theta = 15^{\circ -}$ evaluates analytically to:

   $$
   \left.\frac{d S_{\text{RS}}}{d(\Delta\theta)}\right|_{15^{\circ -}} = \frac{\eta_{15} S_{\text{HAGB}}}{15^\circ} (\rho_E - 1) = \frac{5.20 \times 0.60}{15.0} = 0.208\text{ nm}^{-2}/\text{deg}
   $$

3. **Regime III: Monotonic $C^1$ Cubic Hermite Transition ($15^\circ < \Delta\theta < 30^\circ$):**
   To eliminate artificial derivative discontinuities between the dislocation regime and the disordered boundary regime, a cubic Hermite transition polynomial is constructed over normalized coordinate $t = (\Delta\theta - 15^\circ)/15^\circ \in (0, 1)$:

   $$
   S_{\text{trans}}(\Delta\theta) = (2t^3 - 3t^2 + 1) S_{15} + (t^3 - 2t^2 + t) m_{15} + (-2t^3 + 3t^2) S_{\text{HAGB}}
   $$

   where $S_{15} = \eta_{15} S_{\text{HAGB}} = 5.20\text{ nm}^{-2}$. Applying the Fritsch-Carlson monotonicity constraint (Fritsch & Carlson, 1980), the left tangent is constrained by:

   $$
   m_{15} = \min\big( S_{15}(\rho_E - 1), \; 3(S_{\text{HAGB}} - S_{15}) \big) = \min(3.12, 3.90) = 3.12\text{ nm}^{-2}
   $$

   Since $m_{15} = S_{15}(\rho_E - 1)$ strictly satisfies the Fritsch-Carlson bound, the left derivative $\left.\frac{d S_{\text{trans}}}{d(\Delta\theta)}\right|_{15^{\circ +}} = \frac{m_{15}}{15^\circ} = 0.208\text{ nm}^{-2}/\text{deg}$ identically matches $\left.\frac{d S_{\text{RS}}}{d(\Delta\theta)}\right|_{15^{\circ -}}$, guaranteeing exact $C^1$ continuity, strict monotonicity ($\frac{dS}{d\theta} \ge 0$), and zero overshoot across $[15^\circ, 30^\circ]$.

4. **Regime IV: General High-Angle Grain Boundary (HAGB) Plateau ($\Delta\theta \ge 30^\circ$, Non-CSL):**
   Disordered amorphous-like high-angle boundaries reach a universal thermodynamic saturation plateau:

   $$
   S_{\text{HAGB}} = 6.50\text{ nm}^{-2} = 0.0650\text{ \AA}^{-2}
   $$

#### 3. Defect Yield Budget with Offset Activation Barrier
Total surviving defects are partitioned between single-crystal baseline production and interface-induced thermodynamic excess:
1. **Single-Crystal Baseline Quota ($N_{\text{bulk\_base}}$):**
   Calculated using bulk displacement energy $E_{d,\text{bulk}}$ via the Arc-dpa model coupled with Byggmästar cascade overlap reduction:

   $$
   N_{\text{bulk\_base}} = \text{compute\_arc\_dpa\_with\_overlap}(E_{\text{sub}}, E_{d,\text{bulk}})
   $$

2. **Boundary-Induced Extra Defect Increment ($\Delta N_{\text{GB}}^{\text{extra}}$):**
   The effective interaction cross-section $L_{\text{eff}}^2$ couples with thermodynamic scaling $S_{\text{GB}}[\text{\AA}^{-2}]$ against a quadratic spatial offset barrier $\Delta_0 = 0.50$:

   $$
   \Delta N_{\text{GB}}^{\text{extra}} = \max\left( 0.0, \; L_{\text{eff}}^2(E_{\text{sub}}, d_{\text{offset}}) \cdot S_{\text{GB}}[\text{\AA}^{-2}] - \Delta_0 \left( \frac{d_{\text{offset}}}{R_s} \right)^2 \right)
   $$

   Coupled with local patch sink efficiency $\eta_{\text{sink}} = \max(0, 1 - (|\rho_{\text{excess}}| / \rho_{\text{sat}})^2)$:

   $$
   N_{\text{extra\_expect}} = \Delta N_{\text{GB}}^{\text{extra}} \cdot \eta_{\text{sink}}
   $$

3. **Stochastic Remainder Unbiased Rounding:**
   Integer rounding via Stochastic Remainder Russian roulette prevents fractional defect round-off bias across small cascades:

   $$
   N_{\text{GB}}^{\text{extra}} = \lfloor N_{\text{extra\_expect}} \rfloor + \left( \xi < (N_{\text{extra\_expect}} - \lfloor N_{\text{extra\_expect}} \rfloor) \;?\; 1 : 0 \right), \quad \xi \sim \mathcal{U}[0, 1)
   $$

#### 4. Dual-Step Polarized Defect Partition & Strict Mass Conservation Ledger
Because grain boundaries possess high formation energies for interstitial insertion while repelling vacancy cores (Samaras et al., 2003; Bai et al., 2010), point defects undergo asymmetric spatial separation:

1. **Total Frenkel Pair Budget:**

   $$
   N_{\text{total}}^{\text{FP}} = N_{\text{bulk\_base}} + N_{\text{GB}}^{\text{extra}}
   $$

2. **Bulk Vacancy Allocation:**
   Vacancies are strictly excluded from grain boundaries and placed entirely within the bulk molten core:

   $$
   N_V^{\text{bulk}} = N_{\text{total}}^{\text{FP}}, \qquad N_V^{\text{to\_GB}} = 0
   $$

3. **Two-Channel Interstitial Partition:**
   Interstitials originate from both the bulk baseline budget and boundary-induced excess:
   - Bulk-to-boundary absorption fraction $f_{\text{polar}} = \min\left(0.85, \; \left[1 - \left(\frac{d_{\text{offset}}}{R_s}\right)^2\right] \eta_{\text{sink}}\right)$.
   - Stochastic round: $N_I^{\text{from\_bulk}} = \text{stochastic\_round}(f_{\text{polar}} \cdot N_{\text{bulk\_base}})$.
   - Interstitials absorbed into boundary patch:

     $$
     N_I^{\text{to\_GB}} = N_{\text{GB}}^{\text{extra}} + N_I^{\text{from\_bulk}}
     $$

   - Residual interstitials retained in bulk crystal:

     $$
     N_I^{\text{bulk}} = N_{\text{total}}^{\text{FP}} - N_I^{\text{to\_GB}} = N_{\text{bulk\_base}} - N_I^{\text{from\_bulk}} \ge 0
     $$

4. **SRV Exemption & Mass Invariant Identity:**
   Absorbed interstitials $N_I^{\text{to\_GB}}$ are deposited into the patch state ledger (`absorb_interstitial_to_patch(pid, N_I_to_GB)`) and exempted from intra-cascade spontaneous recombination (SRV). Residual bulk interstitials $N_I^{\text{bulk}}$ and bulk vacancies $N_V^{\text{bulk}}$ undergo standard morphological clustering and mutual SRV in the bulk crystal. Single-cascade atomic balance holds identically:

   $$
   N_V^{\text{bulk}} \equiv N_I^{\text{bulk}} + N_I^{\text{to\_GB}}
   $$

---

### 14.5 Multi-Grain Sink Strength, Long-Range Vacancy GB Absorption & 1D Glide Chord Truncation (Phase 3)

#### 1. Species-Signed GB Sink Efficiency & Brailsford–Bullough SIA Sink Strength
To prevent SIA-saturated boundaries from blocking incoming vacancies that physically recombine and self-heal inside the interface, patch sink efficiency is evaluated per species (`GrainBoundaryStateRegistry::get_sink_efficiency_for_species`):
$$
\eta_{\text{sink},I}(\rho_{\text{excess}}) = \begin{cases} 1, & \rho_{\text{excess}} \le 0 \\ \max\!\left(0, 1 - (\rho_{\text{excess}}/\rho_{\text{sat}})^2\right), & \rho_{\text{excess}} > 0 \end{cases}, \qquad
\eta_{\text{sink},V}(\rho_{\text{excess}}) = \begin{cases} 1, & \rho_{\text{excess}} \ge 0 \\ \max\!\left(0, 1 - (\rho_{\text{excess}}/\rho_{\text{sat}})^2\right), & \rho_{\text{excess}} < 0 \end{cases}
$$
For mobile SIAs, grain boundaries act as distributed Brailsford–Bullough sinks ($C_{\text{GB}} = 24.0$, with nearest-GB analytical patch fallback via `get_distance_to_nearest_gb`):
$$
k_{\text{GB},I}^2 = Z_{\text{GB},I} \frac{C_{\text{GB}} \, \bar{\eta}_{\text{sink},I}}{\bar{d}_g^2}
$$

#### 2. Spatially Resolved Long-Range Vacancy $\to$ GB Diffusion Absorption (Denuded Zone Formation)
In coupled reaction-diffusion mode (`--evol-mode 2`), every grain-interior isolated vacancy queries its exact analytical orthogonal distance $d_\perp$ and target `patch_id` to the nearest Laguerre boundary hyperplane via `PolyCrystalTopology::get_distance_to_nearest_gb()`, and is absorbed into the grain boundary with 1D reaction-diffusion Green's-function probability:
$$
P_{\text{GB},V}(d_\perp) = \begin{cases} \eta_{\text{sink},V}(\text{patch}), & d_\perp \le \frac{1}{2}\delta_{\text{GB}} \\ \eta_{\text{sink},V}(\text{patch}) \cdot \exp\!\left(-\dfrac{d_\perp}{\lambda_{\text{bulk},V}}\right)\operatorname{erfc}\!\left(\dfrac{d_\perp}{2 L_{D,V}}\right), & d_\perp > \frac{1}{2}\delta_{\text{GB}} \end{cases}
$$
where $\lambda_{\text{bulk},V} = (k_{\text{eff,bulk},V}^2)^{-1/2}$ and $L_{D,V} = \sqrt{2 D_V^{\text{3D}} \Delta t_{\text{event}}}$. This resolves high-temperature vacancy denuded zones (DZ) adjacent to grain boundaries while relieving excess SIA boundary supersaturation via intra-patch self-healing ($V_{\text{abs}} + I_{\text{abs}} \to 0$).

#### 3. 1D Glissile Loop Glide Chord Truncation & Analytical Ray–Plane Interception
Glissile dislocation loops ($\frac{1}{2}\langle 111 \rangle$ in BCC, $\frac{1}{2}\langle 110 \rangle$ in FCC, $\langle a\rangle = \frac{1}{3}\langle 11\bar{2}0\rangle$ in HCP) glide along their Burgers vector $\vec{b}$. In polycrystals, the glide path is bounded by the grain diameter $d_g^{(i)}$:

$$
\ell_{\text{1D}} \le \min\left( \lambda_{\text{mfp}}, \; \frac{2}{3} d_g^{(i)}, \; \sqrt{2 D_{\text{loop}} \Delta t} \right)
$$

Instead of 3D-DDA voxel traversal, `trace_ray_for_gb()` wraps the trajectory origin $\mathbf{r}_0$ into the primary unit cell, immediately registers $r_{\text{hit}} = 0$ if already inside the GB transition buffer, and analytically intersects $\mathbf{r}(t) = \mathbf{r}_0 + t\,\hat{\mathbf{b}}$ against all outward `LaguerreNeighborPlane` half-spaces bounding `initial_grain` ($\mathcal{O}(|\mathcal{N}(g)|) \sim 14$ dot products):

$$
t_{\text{hit}}^{(j)} = \frac{\left(h_{ij} - \frac{1}{2}\delta_{\text{GB}}\right) - \mathbf{u}_0 \cdot \hat{\mathbf{n}}_{ij}}{\hat{\mathbf{b}} \cdot \hat{\mathbf{n}}_{ij}}, \qquad \hat{\mathbf{b}} \cdot \hat{\mathbf{n}}_{ij} > 10^{-9}
$$

taking the smallest non-negative $t_{\text{hit}}$ (clamped to $0$ if inside the buffer zone of plane $j$):
1. **Unsaturated Boundary ($\eta_{\text{sink}} > 0$):** The loop is absorbed completely into the hit patch; the cluster is deleted from `PersistentDefectRegistry`, and its constituent defect count is credited to patch $N_{\text{abs}}$.
2. **Saturated Boundary ($\eta_{\text{sink}} \to 0$):** The loop halts at the boundary front and converts into a sessile pile-up (`is_glissile = false`).

---

### 14.6 In-Facet 2D Homogenization & Bai Thermally Activated Loop Emission (Phase 3)

#### 1. In-Facet 2D Defect Homogenization
Because boundary defect diffusion is much faster than bulk diffusion ($D_{\text{GB}} \gg D_{\text{bulk}}$), excess defects within the same facet redistribute toward the average areal density:

$$
\bar{\rho}_{\text{excess}} = \frac{\sum_{p \in \text{facet}} (N_{I,\text{abs}}(p) - N_{V,\text{abs}}(p))}{\sum_{p \in \text{facet}} A_{\text{patch}}(p)}
$$

Integer relaxation is performed using the Largest Remainder Method, followed by intra-patch self-healing annihilation ($I + V \to 0$).

#### 2. Thermally Activated Glissile SIA Loop Emission (Bai Mechanism)
As discovered by Bai et al. (*Science* 327, 1631, 2010), over-saturated grain boundaries emit glissile interstitial loops back into the adjacent crystal grains using the element's Debye attempt frequency $\nu_0 = k_B \Theta_D / h$:

$$
\Gamma_{\text{emit}} = \nu_0 \exp\left( - \frac{E_{\text{emit}}}{k_B T} \right), \quad \nu_0 = \frac{k_B \Theta_D}{h}, \; E_{\text{emit}} = 0.35\text{ eV}
$$

When a patch exceeds the critical threshold $\rho_{\text{excess}} > 0.05\text{ atoms/\AA}^2$ with $N_I^{\text{abs}} \ge 4$, an emission event is sampled:
- A loop of size $S_{\text{emit}} \in [4, 7]$ is subtracted from $N_I^{\text{abs}}$.
- The loop is placed in the neighboring grain along a crystal-aligned glissile glide cylinder ($\frac{1}{2}\langle 111 \rangle$ in BCC, $\frac{1}{2}\langle 110 \rangle$ in FCC, $\frac{1}{3}\langle 11\bar{2}0 \rangle$ in HCP, rotated by $\mathbf{R}_g$) at distance $1.5 a_0$ from the interface.
- Exact atomic conservation is preserved down to the single atom.

---

### 14.7 Dynamic Laguerre Weight Migration & Grain Dissolution Gate (Phase 4B)

#### 1. Surface-Integral Volume Conservation
To avoid the multi-facet collapse paradox, boundary migration is driven by the surface integral of net atomic fluxes across all contact facets of grain $i$:

$$
\Delta V_i = \Omega_0 \sum_{j \in \mathcal{N}(i)} \Delta N_{j \to i}
$$

Because every facet flux contributes symmetrically ($+\Delta N$ to grain $j$ and $-\Delta N$ to grain $i$), the total volume change across all grains satisfies exact algebraic conservation:

$$
\sum_{i=1}^{N_g} \Delta V_i \equiv 0.0
$$

#### 2. Denominator Regularization
The equivalent spherical radius increment is regularized against the lattice parameter $a_0$:

$$
\Delta(r_i^2) = M_{\text{GB}} \frac{\Delta V_i}{2\pi \max(r_i, a_0)}
$$

where $M_{\text{GB}}$ is grain boundary mobility. The term $\max(r_i, a_0)$ prevents division-by-zero divergence as $r_i \to 0$.

#### 3. Grain Dissolution Gate
When a grain shrinks below the continuum stability threshold:

$$
(r_i^2)_{\text{new}} \le r_{\min,\text{grain}}^2 = (2.0 a_0)^2 \approx 32.86\text{ \AA}^2 \quad (\text{BCC Fe})
$$

the grain enters the Grain Dissolution Gate:
1. Grain seed $i$ is unregistered (`is_active = false`, $r_i = 0$, $w_i = 0$).
2. Residual absorbed defects $(N_I^{\text{abs}}, N_V^{\text{abs}})$ on all patches touching grain $i$ are transferred to adjacent active neighbor patches.
3. During the subsequent incremental analytical rebuild, deactivating seed $i$ ($w_i = 0$) causes adjacent active grains to expand their half-spaces seamlessly across grain $i$'s former domain without negative weights, topological tears, or `NaN` singularities.

#### 4. Incremental Analytical Hyperplane & Hint-Grid Rebaking
Every $K_{\text{rebake}}$ events (default 50), net facet exchanges are accumulated incrementally via `GBFacetState::applied_atoms_transferred_i_to_j` (guaranteeing repeated Phase 4B cycles never double-count prior transfers) and `incremental_active_shells_rebake()` invokes `bake_voxel_grid()` to refresh all analytical `LaguerreNeighborPlane` boundaries and the compact $64^3$ `SeedHintCell` acceleration grid (`1 MB` RAM). Rebuilds complete in $< 50\text{ ms}$ (e.g., $\sim 38\text{ ms}$ on 104 grains at $500\text{ nm}$ scale), while preserving all existing `patch_id` indices and appending deterministic midpoint patches for newly formed active grain contacts via `sync_new_patches()`.

---

### 14.8 Global Generalized Mass Conservation Ledger Identity & Beam Balance

Throughout the entire simulation lifetime—spanning ballistic recoils, front-surface sputtering/backscattering, acoustic-shell surface escape, thermal spikes, athermal recombination, 3D/1D sink sweeping, facet homogenization, loop emission, and grain dissolution—two orthogonal integer conservation identities are audited at the end of each ion event and post-rebake step (`audit_mass_conservation()` in `CascadeEngine.cpp`):

1. **Host Crystal Displacement Conservation (Bulk + GB + Amorphous Network + Open Surface):**
   $$
   \left(N_V^{\text{registry}} + \sum_{p \in \text{Patches}} N_V^{\text{abs}}(p) + V_{\text{am}}\right) - \left(N_I^{\text{registry}} + \sum_{p \in \text{Patches}} N_I^{\text{abs}}(p) + I_{\text{am}}\right) \equiv N_{\text{sputtered}} + N_{I,\text{surf}} - N_{V,\text{surf}}
   $$
   verified concurrently by `PersistentDefectRegistry::assert_open_surface_mass_conservation(gb_v_abs, gb_i_abs, am_v_abs, am_i_abs)` (for single-crystal, polycrystalline, and covalent semiconductor runs) and `GrainBoundaryStateRegistry::assert_mass_conservation()`. For metallic targets, $V_{\text{am}} = I_{\text{am}} \equiv 0$; in the closed-surface legacy configuration (`--no-sputter-vacancies --no-surface-sink --no-ballistic-surface-escape`), $N_{\text{sputtered}} = N_{I,\text{surf}} = N_{V,\text{surf}} = 0$, reducing identically to $N_V^{\text{total}} \equiv N_I^{\text{total}}$.
2. **Incident Beam Particle Balance (Isolated Implanted Ledger):**
   $$
   N_{\text{ions}} \equiv N_{\text{implanted}} + N_{\text{backscattered}}
   $$
   tracked separately from host $V/I$ reaction pools (`ImplantedIonRecord`).

Any non-zero deviation halts execution unconditionally via `std::abort()` (active in both Debug and Release builds), guaranteeing absolute zero atom leakage.

---

## 15. Covalent Semiconductor (Diamond Cubic Silicon) Physics, $T_d$ Anisotropy & 3D Amorphization Kinetics

Directional $sp^3$ covalent semiconductors such as Diamond Cubic Silicon (`Z = 14`, `LatticeType::DIAMOND`, `BondingType::COVALENT_SEMICONDUCTOR`) depart fundamentally from close-packed metals in four respects: (i) non-centrosymmetric tetrahedral ($T_d$) sublattice displacement anisotropy, (ii) open 8-atom conventional cells ($a_0 = 5.431\text{ \AA}$, $d_{\text{NN}} = 0.433\,a_0 = 2.352\text{ \AA}$) with high covalent melting latent heat ($\Delta H_m = 0.520\text{ eV/atom}$) and weak electron-phonon damping ($\eta_{e\text{-ph}} = 0.60$), (iii) inverted neutral point-defect mobilities ($E_m^V = 0.45\text{ eV} < E_m^I = 0.90\text{ eV} \implies D_V > D_I$) with zero metallic 1D SIA crowdion glide, and (iv) irreversible crystalline-to-amorphous ($c\text{-Si}\leftrightarrow a\text{-Si}$) phase transformation with volumetric swelling, dynamic dechanneling, flux-shifted $T_c(\dot{\Phi})$, and high-temperature solid-phase epitaxial regrowth (SPER) releasing end-of-range (EOR) `"+1"` interstitials.

### 15.1 Orthogonal Bonding Classifier & Diamond Cubic Silicon Constants

`MaterialProperties` separates crystallographic structure (`LatticeType::DIAMOND`) from electronic bonding (`BondingType::COVALENT_SEMICONDUCTOR`) so metallic regression paths remain strictly untouched (`latent_heat_eV < 0`, `eta_eph = 0.92` for all metals). For Silicon ($Z = 14$):

| Physical Quantity | Symbol | Value / Formula | Physical Basis |
| :--- | :---: | :---: | :--- |
| Lattice constant & coordination | $a_0,\; z$ | $5.431\text{ \AA},\; 4$ | 8-atom diamond cubic conventional cell |
| Atomic volume & bond length | $\Omega,\; d_{\text{NN}}$ | $a_0^3/8 = 20.024\text{ \AA}^3,\; \frac{\sqrt{3}}{4}a_0 = 2.352\text{ \AA}$ | `MaterialDatabase::get_atomic_volume_A3`, `get_nearest_neighbor_A` |
| Melting latent heat & $\eta_{e\text{-ph}}$ | $\Delta H_m,\; \eta_{e\text{-ph}}$ | $0.520\text{ eV/atom},\; 0.60$ | $E_{m,\text{atom}}(300\text{ K}) = 3 k_B(1687 - 300) + 0.520 = 0.879\text{ eV}$ |
| Displacement thresholds & arc-dpa | $E_{d,\min},\; E_{d,\text{avg}},\; b,\; c$ | $12.5\text{ eV},\; 20.0\text{ eV},\; -0.50,\; 0.97$ | Holmström et al. (*PRB* 78, 045202, 2008); Nordlund et al. (*PRB* 57, 7556, 1998) |
| Elastic constants & SFE | $\mu,\; \nu,\; \gamma_{\text{SFE}}$ | $0.424\text{ eV/\AA}^3,\; 0.22,\; 55\text{ mJ/m}^2$ | Voigt-Reuss-Hill Si shear modulus; intrinsic $\{111\}$ SFE |
| Defect energetics | $E_f^V,\; E_m^I,\; E_m^V$ | $3.50\text{ eV},\; 0.90\text{ eV},\; 0.45\text{ eV}$ | Neutral $V/I$ barriers ($D_V > D_I$ at 300 K; `--em-i`/`--em-v` overridable) |
| Subcascade blast threshold | $\mu$ | $2.0\text{ keV}$ | Lower fragmentation threshold for open covalent cascades |

### 15.2 Non-Centrosymmetric $T_d$ Double-Triangle Displacement Threshold Tensor (`EdTensor`)

Because diamond cubic silicon consists of two interpenetrating FCC sublattices **A** ($s_{\text{sub}} = +1$, tetrahedral bonds along $+\langle 111\rangle$) and **B** ($s_{\text{sub}} = -1$, inverted bonds along $-\langle 111\rangle$), the crystal point group is $T_d$ (order 24, non-centrosymmetric) rather than $O_h$ (order 48). For any recoil direction $\hat{\mathbf{d}} = (d_x, d_y, d_z)$ on sublattice $s_{\text{sub}} \in \{+1, -1\}$ (`CollisionPartner::sublattice_parity`):

1. **Exact $T_d$ Chirality Invariant:**
   $$\sigma = \operatorname{sgn}(d_x d_y d_z)\cdot s_{\text{sub}} \in \{+1, -1\}$$
   Sorting absolute components $a \ge b \ge c \ge 0$ maps $\hat{\mathbf{d}}$ onto two simplex-10 barycentric triangles sharing the $[100]\text{--}[110]$ seam ($c = 0$):
   - $\sigma = +1$ (bond-pointing $+\langle 111\rangle$ octant, 66 grid nodes): higher back-bond threshold $E_d^{\text{A}}(+[111]) / E_{d,\min} = 2.20$.
   - $\sigma = -1$ (anti-bonding $-\langle 111\rangle$ open-channel octant, 66 nodes, 55 off-seam unique; **121 unique $T_d$ nodes total**): softer channel threshold $E_d^{\text{A}}(-[111]) / E_{d,\min} = 1.00$.
2. **Exact Inversion Duality & Seam Continuity:**
   $$E_d^{\text{B}}(\hat{\mathbf{d}}) \equiv E_d^{\text{A}}(-\hat{\mathbf{d}}), \qquad \lim_{c \to 0^+} E_d(a, b, c) \equiv \lim_{c \to 0^-} E_d(a, b, c)$$
   evaluated in $O(1)$ via piecewise-linear simplex-10 barycentric interpolation (`EdTensor::get_normalized_Ed`), with runtime external table hot-swapping via `--ed-grid-file` (`EdTensor::load_custom_diamond_grid`).

### 15.3 Bond-Length ($d_{\text{NN}}$) Scale Rescaling & Dynamic $D_V > D_I$ Symmetric Strang Splitting

In BCC iron $a_0 = 2.866\text{ \AA}$ ($d_{\text{NN}} = 0.866\,a_0$), whereas in diamond silicon $a_0 = 5.431\text{ \AA}$ ($d_{\text{NN}} = 0.433\,a_0$). Direct reuse of metallic $a_0$-scaled interaction radii would inflate interaction volumes by $\sim 8\times$ and misidentify nearest neighbors as vacancies ($0.45\,a_0 = 2.44\text{ \AA} > d_{\text{NN}} = 2.352\text{ \AA}$). For `LatticeType::DIAMOND`, all spatial cutoffs are anchored to $d_{\text{NN}} = 2.352\text{ \AA}$ or $a_{\text{eff}} = 0.5\,a_0 = 2.716\text{ \AA}$ (`SimulationConfig::get_effective_*` & `CrystallineTarget`):
- Vacancy lookup tolerance: $0.45\,d_{\text{NN}} = 1.058\text{ \AA}$ (strictly $< d_{\text{NN}}$, preserving all 4 covalent neighbors).
- Single-cascade & cumulative SRV radius: $0.80\,a_0 = 4.345\text{ \AA}$ ($\approx 1.85\,d_{\text{NN}}$, overridable via `--srv-radius`).
- Cluster BFS connectivity radius: $2.0\,d_{\text{NN}} = 4.703\text{ \AA}$; $I\text{--}V$ mutual recombination radius: $r_{IV} = 2.2\,d_{\text{NN}} = 5.174\text{ \AA}$.
- Direct sputter monolayer cutoff: $1.5\,d_{\text{NN}} = 3.528\text{ \AA}$; per-cell interstitial density cap relaxed to $\max(3, N_{V,\max}) = 8$.
- **Inverted-Mobility Symmetric Strang Splitting (`TemporalEvolutionManager`):** Metallic 1D SIA glide is disabled for `COVALENT_SEMICONDUCTOR` targets (all `DIAMOND` loops are sessile `{111}` Frank or $\frac{1}{2}\langle 110\rangle$ perfect). Whenever $D_V(T) > D_I(T)$, `run_stage3_coupled_diffusion()` switches automatically from metallic $I$-first ordering to 2nd-order symmetric Strang splitting:
  $$\mathcal{U}(\Delta t) = \mathcal{S}_V(\tfrac{\Delta t}{2}) \circ \mathcal{S}_I(\Delta t) \circ \mathcal{S}_V(\tfrac{\Delta t}{2})$$
  with stochastic remainder rounding on each half-step to avoid integer truncation bias at low $\Delta t$.

### 15.4 3D Amorphization Field (`AmorphizationField`), Flux-Shifted $T_c(\dot{\Phi})$ & SPER

For `COVALENT_SEMICONDUCTOR` targets in cumulative mode (`--enable-amorphization`, default `true`), `AmorphizationField` maintains a lateral-periodic 3D voxel grid of edge $\Delta_{\text{am}} = 1.0\,a_0 = 5.431\text{ \AA}$ (`--am-voxel-a0`) with dynamically expandable negative depth indices (`iu_min = -8`) to accommodate outward amorphous swelling caps ($h < 0$):

1. **Step A — Prompt Heterogeneous Amorphization & Interfacial IBIEC (`apply_cascade_damage_and_ibiec`):**
   During each cascade, nuclear recoil energy transferred to lattice atoms is deposited into voxels ($\varepsilon_{\text{nuc}}$ in $\text{eV/\AA}^3$). Upon cascade completion, each touched voxel updates:
   $$\Delta f_a^{+} = (1 - f_a)(1 + \gamma_{\text{het}} f_a)\frac{\varepsilon_{\text{nuc}}}{E_{\text{am}}^{\text{crit}}}, \qquad \Delta f_a^{\text{IBIEC}} = -\mathbf{1}_{\text{interface}}\,\kappa_{\text{IBIEC}}\frac{\varepsilon_{\text{nuc}}}{E_{\text{am}}^{\text{crit}}}\exp\!\left(-\frac{E_a^{\text{IBIEC}}}{k_B T}\right)$$
   with defaults $E_{\text{am}}^{\text{crit}} = 0.55\text{ eV/\AA}^3$ ($\approx 11\text{ eV/atom}$), $\gamma_{\text{het}} = 1.5$, $\kappa_{\text{IBIEC}} = 0.45$, $E_a^{\text{IBIEC}} = 0.35\text{ eV}$. Any positive/negative change $\Delta f_a$ writes the exact volumetric swelling/contraction $\Delta V_{\text{swell}} = -\varepsilon_{\text{am}}\,\Delta f_a\,V_{\text{vox}}$ ($\varepsilon_{\text{am}} = 0.018$, $\sim 1.8\%$ $a\text{-Si}$ expansion) directly to `SurfaceHeightField::deposit_volume_vw()`.

2. **Step B — Inter-Cascade $\Delta t_{\text{event}}$-Coupled Graded Recovery & Interfacial SPER (`advance_thermal_recovery`):**
   Between consecutive ions (interval $\Delta t_{\text{event}} = 1/(\dot{\Phi} A)$), voxels evolve under two temperature-separated mechanisms:
   - *Sub-threshold amorphous pockets ($0 < f_a < f_{\text{full}} = 0.85$):*
     $$\frac{\mathrm{d}f_a}{\mathrm{d}t} = -\nu_{\text{rec}}\,f_a\,\exp\!\left(-\frac{E_{\text{rec}}(f_a)}{k_B T}\right), \qquad E_{\text{rec}}(f_a) = E_{\min} + (E_{\text{pocket}} - E_{\min})\left(\frac{f_a}{f_{\text{full}}}\right)^{1.5}$$
     evaluated via an exact constant-temperature-epoch Arrhenius-clock lazy decay solver (1024-interval backward-integrated lifetime LUT $L_\beta(y)$ + 5 rate buckets with batched swelling writeback, flushing cleanly on temperature changes; $E_{\min} = 0.85\text{ eV}$, $E_{\text{pocket}} = 1.60\text{ eV}$, $\nu_{\text{rec}} = 10^{13}\text{ s}^{-1}$). Anchoring $E_{\min} = 0.85\text{ eV}$ prevents unphysical microsecond-scale collapse of divacancy/complex clusters at 300 K while naturally producing Arrhenius flux-shifted $T_c(\dot{\Phi})$ ($1/T_c \propto -\ln\dot{\Phi}$, e.g. $350\text{ K}$ at $10^{12}$, $415\text{ K}$ at $10^{14}$, $500\text{ K}$ at $10^{16}\text{ cm}^{-2}\text{s}^{-1}$).
   - *Continuous $a\text{-Si}$ / $c\text{-Si}$ Interface SPER ($f_a \ge 0.85$ adjacent to $f_a < 0.30$):*
     $$v_{\text{SPER}}(T) = v_0 \exp\!\left(-\frac{E_{\text{SPER}}}{k_B T}\right), \qquad \Delta f_a^{\text{SPER}} = -\min\!\left(f_a,\; \frac{v_{\text{SPER}}(T)\,\Delta t_{\text{event}}}{\Delta_{\text{am}}}\right)$$
     with $v_0 = 3.1 \times 10^{16}\text{ \AA/s}$ and $E_{\text{SPER}} = 2.70\text{ eV}$ [Olson & Roth, *Mater. Sci. Rep.* 3, 1, 1988].

### 15.5 Level-Triggered “+1” Ledger, Mutually Exclusive Dynamic Dechanneling & Bidirectional Surface Sweep

- **Level-Triggered Defect Ingestion & EOR “+1” Release:** Whenever a voxel satisfies $f_a \ge 0.85$, `ingest_defects_in_amorphous_voxels()` absorbs **all** active bulk vacancies and interstitials inside that voxel into integer voxel counters `(abs_V, abs_I)`, eliminating double-counting of discrete point defects inside continuous $a\text{-Si}$. Upon SPER recrystallization below $f_a < 0.30$, internal $V\text{--}I$ pairs annihilate inside the regrowing network and the exact net excess $\Delta N_{\text{EOR}} = \text{abs\_I} - \text{abs\_V}$ is released into `PersistentDefectRegistry` (capturing the semiconductor `"+1"` EOR interstitial source while preserving integer host balance).
- **Mutually Exclusive Dynamic Dechanneling:** At Step 0 of `CrystallineTarget::get_collision_partners()` (and in the global frame of `PolycrystallineTarget::get_collision_partners()` before local grain rotation), a projectile samples $f_a(\mathbf{r})$ and switches to randomized amorphous collision mechanics with probability $f_a$, returning immediately so crystalline static-strain and interstitial-obstruction checks never double-dechannel amorphous regions.
- **Orientation-Sputtering Attenuation & Bidirectional Swelled $a\text{-Si}$ Erosion Sweep:** On polycrystals, crystallographic surface binding modulation $\delta_{\text{ori}}$ is attenuated by $(1 - f_a(\text{surf}))$ so fully amorphized surfaces sputter isotropically. When sputter erosion recedes past an amorphous voxel ($u_{\text{center}} < h(v, w)$), `sweep_voxels_above_surface()` transfers `(abs_V, abs_I)` to $(N_{V,\text{surf}}, N_{I,\text{surf}})$, clears $f_a$, and removes its prior swelling volume from both `total_swelling_vol_A3` and `SurfaceHeightField`, preserving both exact integer host conservation and $\iint h\,dA \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\Omega - V_{\text{am,swell}}$ to machine precision.

### 15.6 Phase 3 Extensions: Takeda `{311}` Rod-Like Interstitials, Orchard (1962) Arbitrary-Thickness Viscous Flow & Silicon $Z_1$ Electronic Stopping

1. **Takeda `{311}` 1D Rod-Like Interstitial Defects & High-$T$ EOR Unfaulting (`PersistentDefectRegistry`, `TemporalEvolutionManager`):**
   In diamond silicon, intermediate interstitial clusters ($8 \le S_I < 100$) nucleate as sessile `{311}` ribbons (`is_rod_311 = true`) elongated along $\langle 110\rangle$ with Burgers vector $\vec{b}_{\{311\}} = 0.042\,a_0\langle 116\rangle$ ($|\vec{b}| \approx 1.406\text{ \AA}$, 12 canonical variants orthogonal to the $\langle 110\rangle$ rod axis), width $W_{\text{rod}} = 2\,d_{\text{NN}}$, ribbon length $L_{\text{rod}}(S_I) = \max(W_{\text{rod}}, S_I \Omega_{\text{Si}} / (|\vec{b}| W_{\text{rod}}))$, and prolate-spheroid diffusive capture radius $R_{\text{eff}} = \frac{L_{\text{rod}}/2}{\ln(2 L_{\text{rod}}/W_{\text{rod}})}$. Following Cowern et al. (*PRL* 82, 4460, 1999) and Claverie et al. (*NIMB* 147, 1, 1999), its excess energy per interstitial $E_f^{\{311\}}(S_I) = 0.85 + 2.40/\sqrt{S_I}\text{ eV/I}$ crosses above the `{111}` Frank / $\frac{1}{2}\langle 110\rangle$ loop energy near $S_I^* \approx 42$; during high-$T$ EOR annealing (`run_thermal_void_collapse`), supercritical `{311}` rods thermally unfault ($\Gamma = \nu_0 \exp(-E_a^{\text{unfault}}/k_B T)$) into sessile `{111}` Frank or $\frac{1}{2}\langle 110\rangle$ loops with exact interstitial conservation.
2. **Exact Overflow-Safe Orchard (1962) Arbitrary-Thickness Viscous Surface Flow (`SurfaceHeightField`):**
   Coupled with the live amorphous layer thickness $h_a$ from `AmorphizationField` and radiation-enhanced viscosity $\eta_{\text{rad}} = (\eta_{\text{rad}}\dot{\Phi}) / \dot{\Phi}_{\text{eff}}$ (`--am-rad-visc-eta-flux`, default $10^{23}\text{ Pa}\cdot\text{ions/cm}^2$ [Volkert 1991; Umbach et al. *PRL* 87, 246104, 2001]), each non-zero 2D FFT surface mode adds the exact Orchard dispersion rate alongside thermal Mullins capillarity ($Q_s = 2.10\text{ eV}$ default for c-Si):
   $$|\omega_{\text{visc}}(k)| = \frac{\gamma_s}{2\,\eta_{\text{rad}}}\,k \cdot \frac{\sinh(2 k h_a) - 2 k h_a}{\cosh(2 k h_a) + 2(k h_a)^2 + 1} \xrightarrow{2kh_a < 10^{-3}} \frac{\gamma_s h_a^3}{3\,\eta_{\text{rad}}}\,k^4, \qquad \xrightarrow{2kh_a > 30} \frac{\gamma_s}{2\,\eta_{\text{rad}}}\,k$$
   eliminating both the $\sim 10^4\text{–}10^5\times$ thin-film $k^4$ high-frequency overestimation and `sinh/cosh` floating-point overflow while leaving $\hat{h}_{0,0}$ strictly invariant.
3. **Silicon $Z_1$ Electronic Stopping Oscillation & Oen–Robinson Controls (`ElectronicStopping`):**
   When $Z_2 = 14$ (Si), `ElectronicStopping::get_z1_oscillation_scale()` applies calibrated low-energy $S_e / S_{\text{LS}}$ oscillation multipliers (`He: 1.12`, `B: 1.85`, `C: 1.75`, `N: 1.50`, `Si: 1.20`, `P: 1.25`, `Ar: 0.95`, `As: 0.88`, overridable via `--elec-z1-scale`, paired with `--or-alpha` and `--elec-local-weight`) prior to Bethe–Bloch harmonic interpolation, aligning `0.1–40 keV He -> a-Si` and `10–50 keV B/P/As -> a-Si` absolute projected ranges $R_p$ within $1\text{–}8\%$ of SRIM-2013 while maintaining exact `1.0` scaling for all non-Si (metallic) targets.

### 15.7 $\text{He} \to \text{Si}$ Coupled Point-Defect, Nanobubble/Nanocavity Evolution & Post-Implantation TDS (`HeliumKineticsManager`)

For helium irradiation into diamond-cubic silicon (`Z1 == 2`, `COVALENT_SEMICONDUCTOR`, auto-enabled unless `--no-he-bubbles`), `HeliumKineticsManager` couples interstitial He transport calibrated directly to the high-temperature single-crystal Si permeation measurements of Van Wieringen & Warmoltz (1956) ($E_m^{\text{He}} = Q_D = 29\text{ kcal/mol} = 1.26\text{ eV}$, $D_0^{\text{He}} = 0.11\text{ cm}^2/\text{s} = 1.1\times 10^{15}\text{ \AA}^2/\text{s}$, consistent with the $1.38\text{ eV}$ *ab initio* HF barrier of Estreicher et al. 1997) with host vacancy clusters (`PersistentCluster::he_atoms`, `bubble_pressure_GPa`), `AmorphizationField` (`AmorphVoxel::abs_He`), and `SurfaceHeightField` across both ultra-low-energy shallow blistering ($0.1\text{–}5\text{ keV}$) and mid-energy nanocavity/annealing regimes ($10\text{–}50\text{ keV} + 650\text{–}1200\text{ K}$):

1. **Carnahan–Starling Soft-Sphere Equation of State:** For a spherical bubble/cavity of $n$ host vacancies ($V_{\text{cav}} = n\Omega_{\text{Si}}$, $R = (3 V_{\text{cav}} / 4\pi)^{1/3}$) holding $m$ He atoms ($\rho_{\text{He}} = m / V_{\text{cav}}$), the Mills–Liebenberg–Bronson soft-sphere diameter $d_{\text{He}}(T) = 2.28\,(300/T)^{0.065}\text{ \AA}$ defines packing fraction $y = \frac{\pi}{6}\rho_{\text{He}} d_{\text{He}}^3$. Decoupled physical ceilings ($y_P = \min(y, 0.62)$ avoiding the $(1-y)^{-3}$ pole; $y_\mu = \min(y, 0.50)$ representing high-pressure solid-He freezing) yield:
   $$P_{\text{He}} = \rho_{\text{He}} k_B T\,\frac{1 + y_P + y_P^2 - y_P^3}{(1 - y_P)^3}, \qquad \frac{\mu_{\text{ex}}^{\text{CS}}(y_\mu)}{k_B T} = \frac{8 y_\mu - 9 y_\mu^2 + 3 y_\mu^3}{(1 - y_\mu)^3}$$
2. **Pressure-Modified Gibbs–Thomson & Exact Detailed-Balance He Emission:**
   - Internal gas pressure raises the vacancy evaporation barrier in `TemporalEvolutionManager::compute_vacancy_emission_rate()` via $E_b^V(n, m) = \max(0, E_f^V - 2\gamma_s\Omega_{\text{Si}}/R) + P_{\text{He}}\Omega_{\text{Si}}$ (bit-identical when $m = 0$; $\gamma_s = 0.085\text{ eV/\AA}^2 = 1.36\text{ J/m}^2$ per Tran et al. 2016 / Si(100) experiments), stabilizing embryonic $\text{He}_m V_n$ bubbles against thermal dissolution.
   - Equilibrium cavity-wall mobile He density follows exact Carnahan–Starling fugacity with element-specific dimensionless Ostwald solubility prefactor `he_s0_ostwald` ($S_0^{\text{Si}} = 2.0\times 10^{-4}$ for c-Si from Van Wieringen & Warmoltz 1956, yielding $\Pi_0^{\text{Si}} = D_0^{\text{He}} S_0^{\text{Si}} = 2.2\times 10^{11}\text{ \AA}^2/\text{s}$ matching Myers et al. 1993 and the $750\text{–}820\,^\circ\text{C}$ Corni 1997 TDS peak; $S_0 = 0.02$ for metals). Because Estreicher et al. (1997) show that neutral Si monovacancies repel He while divacancies and larger nanocavities trap He, the continuous cavity EoS sets zero curvature ($\Delta E_{\text{curv}}^{\text{Si}} = 0$, $E_{\text{bind},0}(n) \equiv H_S = 0.48\text{ eV} = 11\text{ kcal/mol}$, giving exact permeation activation energy $Q_P = H_S + Q_D = 1.74\text{ eV} \approx 40\text{ kcal/mol}$):
     $$K_{\text{emit}}^{\text{He}}(n, m, T) = 4\pi R\, D_0^{\text{He}}\, S_0\, \rho_{\text{He}}\, \exp\!\left(-\frac{E_{\text{bind},0}(n) + E_m^{\text{He}} - \mu_{\text{ex}}^{\text{CS}}(y_\mu)}{k_B T}\right)$$
3. **Strict Operator-Splitting Order (`Step H-A -> Step H-B -> Step H-C`):**
   - **Step H-A (Athermal Mechanical Relaxation — strictly prior to thermal detrapping):**
     - *Shallow Cap Rupture:* Evaluating physical host ligament thickness against the mass surface only—$t_{\text{lig}} = (u_b - h_{\text{mass}}(v_b,w_b)) - R$ via `get_mass_depth_below_surface_A()` so elastic dome uplift never artificially thickens the cap—when $t_{\text{lig}} \le 0.5\,a_0$ or $0 < t_{\text{lig}} < 2R$ with $P_{\text{He}} > \sigma_{\text{Si}}^{\text{frac}}(t_{\text{lig}}/R)^2$ ($\sigma_{\text{Si}}^{\text{frac}} = 7.0\text{ GPa}$), the bubble bursts: all $m$ He atoms transfer to `he_outgassed_surface`, all $n$ vacancies transfer to `surface_absorbed_vacancies` carving a $n\Omega_{\text{Si}}$ pinhole crater on $h_{\text{mass}}$, and `rebuild_bubble_elastic_dome()` removes its elastic dome cleanly.
     - *Greenwood–Foreman–Rimmer / Trinkaus Overpressure Loop Punching:* Using the same mass-surface depth $u_b - h_{\text{mass}}(v_b,w_b)$, when $P_{\text{He}} > P_{\text{LP}}(R) = \frac{2\gamma_s}{R} + f_{\text{img}}\frac{\mu_{\text{Si}} b_P}{2\pi(1-\nu) R}\max\!\bigl(1, \ln(8 R/b_P) - 1\bigr)$ (with near-surface image softening $f_{\text{img}} = \max(0.5, t_{\text{lig}}/3R)$), the cavity expands by $+\Delta n$ vacancies and injects an exact equal $+\Delta n$ host SIAs on an outer shell $R + 2 a_0$ (nucleating a punched `{111}` Frank loop when $\Delta n \ge 8$), preserving $\Delta(V - I) \equiv 0$.
   - **Step H-B (Semi-Implicit Sub-Stepped Permeation Outgassing & Exact 1D Reaction–Diffusion):** Bubbles partition $K_{\text{emit}}^{\text{He}}$ between Myers–Trinkaus trap-retarded surface permeation ($f_{\text{perm}} = \bigl[1 + 4\pi R N_{\text{bub}} x_{\text{surf}}/A\bigr]^{-1}\operatorname{erfc}(x_{\text{surf}}/2\sqrt{D_{\text{eff}}\Delta t})$ with Oriani effective diffusivity $D_{\text{eff}}$) and intra-layer bulk exchange; mobile $\text{He}_1$ (and mobile $\text{He}_2/\text{He}_3$ clusters in Step H-B0) evolve via a single-draw mutually exclusive 3-branch exact 1D reaction–diffusion partition (`eval_1d_reaction_diffusion_probs`, overflow- and subnormal-free via `erfcx_safe` at $z \ge 20$):
     $$p_{\text{out}}(x,\Delta t) = \frac{1}{2}\!\left[e^{-2ab}\operatorname{erfc}(a-b) + e^{+2ab}\operatorname{erfc}(a+b)\right], \quad p_{\text{surv}}(x,\Delta t) = e^{-b^2}\operatorname{erf}(a), \quad p_{\text{cap}} = 1 - p_{\text{out}} - p_{\text{surv}}$$
     where $a = x/(2\sqrt{D\Delta t})$ and $b = \sqrt{k_{\text{sink}}^2 D\Delta t}$. The $p_{\text{cap}}$ branch transfers $\text{He}_1$ (or atomically all $k$ atoms of $\text{He}_k$) into depth-localized vacancy/bubble/GB sinks, while the $p_{\text{surv}}$ branch samples the exact strictly positive method-of-images conditional surviving depth $G_{\text{abs}}(x,\Delta t; x_0)/\operatorname{erf}(a)$ (`sample_absorbing_wall_surviving_depth`, zero secondary outgassing deletion) plus bounded lateral Brownian hops.
   - **Step H-C (Bubble Coalescence & Rebuildable Elastic Half-Space Swelling):** Neighboring bubbles within $R_1 + R_2 + a_0$ coalesce conservatively; excess pressure above $2\gamma_s/R$ updates per-bubble $V_{\text{el},b} = \min\!\bigl(0.25\,V_{\text{cav}},\,\frac{3(1-\nu)}{2\mu}\max(0, P_{\text{He}} - 2\gamma_s/R)V_{\text{cav}}\bigr)$ and invokes `rebuild_bubble_elastic_dome()`, which clears `SurfaceHeightField::elastic_dome_heights` and re-deposits every active bubble at its live centroid `(v_b, w_b)` without touching $h_{\text{mass}}$—permanently eliminating centroid-drift dipole residuals while guaranteeing $\iint h_{\text{el}}\,dA \equiv -V_{\text{bub,el}}$.
4. **Post-Implantation Annealing/TDS & Dual Exact Integer Conservation:** When `--post-anneal-time > 0`, `CascadeEngine::run_cumulative()` drives isothermal (logarithmic $\Delta t$), linear-ramp (`--post-anneal-ramp`), or discrete equal-hold isochronal (`--post-anneal-isochronal`) annealing via `TemporalEvolutionManager::set_temperature_override()`, exporting `cumulative_he_{bubbles,depth,tds}.txt` and `cumulative_anneal_recovery.txt` while hard-auditing host mass conservation, helium species conservation ($N_{\text{He,mobile}} + N_{\text{He,intClus}} + N_{\text{He,bub}} + N_{\text{He,GB}} + N_{\text{He,am}} + N_{\text{He,out}} + N_{\text{He,bs}} \equiv N_{\text{He,ions}}$), and extended surface volume balance $\iint h\,dA \equiv (N_{V,\text{surf}} - N_{I,\text{surf}})\Omega - V_{\text{am,swell}} - V_{\text{bub,el}}$.

### 15.8 Low-Energy $\text{He} \to \text{Metals}$ (`W`, `Fe`, `Cu`, `Ni`, `Ti`): Self-Trapping, Polycrystalline GB Lenticular Bubbles & Anisotropic Crystallographic Loop Punching

Extending `HeliumKineticsManager` to metallic targets (`Z1 == 2`, `BondingType::METALLIC`) adds four physical mechanisms calibrated per element in `MaterialDatabase::get_helium_params(Z)` and `MaterialDatabase::get_elastic_constants_GPa(Z)` while keeping `He -> Si` and all non-He metallic simulations bit-identical:

1. **Element-Specific Low-Energy Stopping, Screening & Carnahan–Starling Curvature Calibration (Phase M1):**
   - For $Z_1 = 2$ incident on non-Si targets, `ZBLPotential` applies an effective low-energy ZBL screening-length scaling factor $\alpha_{\text{He}}(Z_2)$ (`W: 0.90, Fe: 0.92, Cu: 0.93, Ni: 0.92, Ti: 0.92`)—reflecting the systematic over-repulsiveness of universal ZBL for closed-shell low-energy He–metal collisions documented by Wolf et al. (2025) and Nordlund, Lehtola & Hobler (2025)—and `ElectronicStopping` applies low-energy Lindhard–Scharff calibration $k_e^{\text{He}}(Z_2)$ (`W: 1.05, Fe: 1.08, Cu: 1.06, Ni: 1.08, Ti: 1.10`), reproducing Eckstein/SRIM projected ranges and high reflection coefficients ($R_N \approx 0.45\text{–}0.70$ for $100\text{ eV He}\to\text{W}$ with strictly zero ballistic Frenkel pairs below $E_{\text{th}} \approx 492\text{ eV}$).
   - The zero-pressure cavity binding curvature in `compute_he_eos()` is generalized to $\Delta E_{\text{curv}}(Z_2) = E_{\text{sol}}^{\text{He}}(Z_2) - E_b(\text{HeV}_1, Z_2)$ using primary DFT benchmarks:
     - **BCC W** (`Becquart & Domain PRL 2006 / NIMB 2007 / JNM 2009`): $E_m^{\text{He}} = 0.06$, $E_{\text{sol}} = 6.16$, $E_b(\text{HeV}_1) = 4.57$ ($\Delta E_{\text{curv}} = 1.59\text{ eV}$), $E_b(\text{He}_2) = 1.03$, $E_b(\text{He}_{k\ge 3}) = 1.45\text{ eV}$; $\gamma_s = 3.25\text{ J/m}^2$ (`Tyson & Miller 1977`).
     - **BCC Fe** (`Fu & Willaime PRB 2005 Table I–III & Fig. 4a`; `Gao et al. JNM 2011`): $E_m^{\text{He}} = 0.06$, $E_{\text{sol}} = 4.37$ (VASP Seletskaia 2005; SIESTA `4.39`), $E_b(\text{HeV}_1) = 2.30$ ($\Delta E_{\text{curv}} = 2.07\text{ eV}$, giving exact $E_{\text{detrap}} = 2.30 + 0.06 = 2.36\text{ eV}$), $E_b(\text{He}_2) = 0.43$, $E_b(\text{He}_{k\ge 3}) = 0.95\text{ eV}$; $\gamma_s = 2.42\text{ J/m}^2$ (`Tyson & Miller 1977`).
     - **FCC Cu** (`González & Iglesias JMS 2014`; `González et al. MSMSE 2014 Tables 3 & 5`; `González et al. PRB 2015`): $E_m^{\text{He}} = 0.08$, $E_{\text{sol}} = 3.95$, $E_b(\text{HeV}_1) = 2.49$ ($\Delta E_{\text{curv}} = 1.46\text{ eV}$), $E_b(\text{He}_2) = 0.69$, $E_b(\text{He}_{k\ge 3}) = 1.14\text{ eV}$; $\gamma_s = 1.80\text{ J/m}^2$ (`Tyson & Miller 1977`).
     - **FCC Ni** (`Adams & Wolfer 1988`): `4.50 - 2.60 = 1.90 eV`; **HCP Ti** (`Wang et al. 2012`): `3.10 - 2.20 = 0.90 eV`; **Si**: `0.48 - 0.48 = 0.0 eV` (VWW 1956 flat cavity enthalpy).
   - Host thermal diffusivities $D_{\text{th}}(300\text{ K})$ use CRC 97th ed. Section 12 pure-metal values (`Cu: 1.17`, `Fe: 0.23`, `W: 0.68`, `c-Si: 0.88 cm²/s`) and the thick-film upper bound `0.015 cm²/s` for a-Si (noting the nanoscale $d < 100\text{ nm}$ diffuson limit $\sim 0.007\text{ cm}^2/\text{s}$ of Braun et al. 2016 and Debye heat capacity of Zink et al. 2006). Isotropic shear moduli `MaterialDatabase::get_shear_modulus_eV_A3()` use exact single-crystal Voigt–Reuss–Hill averages (`W: 160.8`, `Fe: 81.4`, `Cu: 47.3`, `Ni: 86.6`, `Ti: 43.4`, `Si: 68.0 GPa`) for elastic bubble dome swelling and void-to-loop criteria.

2. **Interstitial He Self-Trapping & Trap Mutation under Flux–Thermal Competition (Phase M2):**
   - Because $E_m^{\text{He}} \approx 0.06\text{–}0.10\text{ eV}$ yields sub-nanosecond surface escape times $\tau_{\text{surf}} = R_p^2 / (2 D_{\text{He}})$, finite-box discrete pairing is coupled with an area-independent 1D Green's-function steady-state Poisson dimerization hazard $\Lambda_{\text{nuc}}(b) \mathrel{+}= 8\pi r_{\text{He-He}} D_{\text{He}} [C_1^{\text{ss}}(x_b)]^2 (\Delta u / \dot{\Phi}_{\text{raw}})$ per $5\text{ \AA}$ depth bin, gating a single-atom coincidence slot only when $\Lambda_{\text{nuc}}(b) \ge 1.0$ (eliminating both finite-box shot noise and single-atom lifetime stretching while preserving exact integer He counts).
   - Discrete Channel 1 coexistence pairing uses the smooth harmonic competing-rates residence time across step duration, surface escape, and bulk vacancy trapping, $\tau_{\text{res}} = \bigl(\Delta t^{-1} + 2 D_{\text{He}}/u_{\text{mid}}^2 + k_{\text{vac}}^2 D_{\text{He}}\bigr)^{-1}$, together with thermal dimer survival $\exp(-\Gamma_{\text{diss}}(\text{He}_2)\Delta t)$, preventing artificial re-clustering in vacancy-rich cascades and during high-$T$ TDS ramps.
   - Mobile $\text{He}_k$ ($k \ge 2$) undergoes semi-implicit thermal dissociation $\Gamma_k = \nu_0 \exp(-(E_b(k) + E_m^{\text{He}})/k_B T)$ and—for small clusters ($k \le 3$) with semi-empirical mobility scaling $E_m(\text{He}_k) = E_m^{\text{He}} + 0.15(k-1)\text{ eV}$, $D_0(\text{He}_k) = D_0^{\text{He}} k^{-1.5}$—exact 3-branch 1D reaction–diffusion competition (`eval_1d_reaction_diffusion_probs`) against both the free surface and vacancy/bubble sinks (atomically converting $\text{He}_k + V \to \text{He}_k V$ upon capture, with `sample_absorbing_wall_surviving_depth` on $p_{\text{surv}}$ so clusters never bypass dense vacancy clouds or double-count surface outgassing); upon reaching $k \ge n_{\text{TM}}^{\text{bulk}}$ (`6` W [`Boisse 2014`, `Perez 2014`] / Ni, `5` Fe [`Gao 2011`, `Deng 2013` at 300 K] / Ti, `3` Cu [`Li et al. 2020 NIMB`]; $n_{\text{TM}}^{\text{surf}} = 3$ for $u < 15\text{ \AA}$, directly supported for W by `Hu et al. 2014a, 2015` and extrapolated to Fe/Cu based on near-surface and Fe-GB `Deng 2013` barrier reduction), **Trap Mutation** converts $\text{He}_m \to \text{He}_m V_1 + I_1$, ejecting the partner SIA either into the free surface (near-surface image sink) or onto the $2 a_0$ shell with exact $\Delta(V - I) \equiv 0$.

3. **Polycrystalline GB Segregation, 2D Pipe Transport & Lenticular GB Bubbles (Phase M3):**
   - `GBPatchState::he_atoms_seg` stores segregated interstitial He on analytical Laguerre–Voronoi facets with local segregation energy $E_{\text{seg}}(\text{patch}) = E_{\text{seg}}^{\text{HAGB}} (S_{\text{GB}}/S_{\text{HAGB}})$ ($\Sigma 3$ coherent twins collapse to weak trapping). Segregated He undergoes reversible thermal re-solution, 2D in-facet pipe diffusion ($E_m^{\text{GB}} = f_{\text{pipe}} E_m^{\text{He}}$), surface-outcrop short-circuit outgassing, and **two-tier lenticular nucleation**:
     - *Tier 1 ($N_V^{\text{abs}} > 0$):* Directly consumes 1 absorbed GB vacancy from the patch without emitting a bulk SIA ($\Delta(V_{\text{bulk}} + V_{\text{GB}}) \equiv 0$).
     - *Tier 2 ($N_V^{\text{abs}} = 0$, $m \ge n_{\text{TM}}^{\text{GB}} = 2$ on HAGB):* Nucleates a GB lenticular bubble while absorbing $+1$ SIA directly into the GB core (`absorb_interstitials(1)`).
   - Equilibrium lenticular geometry is governed by the dihedral half-angle $\psi = \arccos\!\bigl(\operatorname{clamp}(\frac{1}{2}\gamma_{\text{GB}}/\gamma_s, -0.95, 0.95)\bigr)$ (overridable via `std::optional<double>` `--he-gb-dihedral-ratio`, accepting negative interfacial energy ratios), volume factor $f_v(\psi) = 1 - \frac{3}{2}\cos\psi + \frac{1}{2}\cos^3\psi$, spherical-cap curvature radius $R_c = \bigl(3 V_{\text{cav}} / (4\pi f_v)\bigr)^{1/3}$, equatorial radius $a = R_c \sin\psi$, half-thickness $c = R_c (1 - \cos\psi)$, and aspect ratio $c/a = \tan(\psi/2) < 1$ (e.g. $c/a \approx 0.816$ at $\gamma_{\text{GB}}/\gamma_s = 0.40$). Stage V vacancy emission uses the exact lenticular Gibbs–Thomson curvature $2\gamma_s / R_c$, in-plane GB coalescence uses $a_1 + a_2 + a_0$, and Phase 4B grain-dissolution/rebake hooks transfer segregated He and re-anchor surviving GB bubbles with zero atom leakage.

4. **Anisotropic Crystallographic Loop Punching (Phase M4):**
   - Enabled via `--he-aniso-lp` (default `true`), overpressurized metallic bubbles evaluate directional loop-punching thresholds across all grain-rotated slip families $\hat{\mathbf{d}}_k = \mathbf{R}_g \hat{\mathbf{b}}_k$:
     - **BCC (`W`, `Fe`):** $\frac{1}{2}\langle 111\rangle$ glide cylinders (plus Dudarev high-$T$ $\langle 100\rangle$ branch in $\alpha$-Fe at $T \ge 500\text{ K}$), $\mu_{\text{eff}} = \frac{1}{3}(C_{11} - C_{12} + C_{44})$.
     - **FCC (`Cu`, `Ni`):** $\frac{1}{2}\langle 110\rangle$ glide cylinders with Zener-anisotropic $\{111\}\langle 110\rangle$ easy-slip shear modulus $\mu_{\text{easy}} = \frac{1}{3}(C_{11} - C_{12} + C_{44})$ (`40.8 GPa` in Cu vs. isotropic VRH `47.3 GPa` / Voigt `54.6 GPa`).
     - **HCP (`Ti`):** Prismatic-preferred basal $\langle a\rangle = \frac{1}{3}\langle 11\bar{2}0\rangle$ glide cylinders with $\mu_{\text{eff}} = \min(C_{44}, C_{66}) = 35\text{ GPa}$ versus stiff pyramidal $\langle c+a\rangle$ ($c/a = 1.587$).
   - Each direction evaluates exact free-surface projection $d_{\text{surf}}(\hat{\mathbf{d}}_k) = t_{\text{lig}} / \max(10^{-3}, -\hat{\mathbf{d}}_k\cdot\hat{\mathbf{u}})$ for directional image softening $f_{\text{img}}(\hat{\mathbf{d}}_k)$ and direct 1D free-surface escape protrusion (e.g., shallow `W(111)` and prismatic `Ti(10-10)` punch directly to the surface whereas basal `Ti(0001)` traps $\langle a\rangle$ loops parallel to the surface), while GB lenticular bubbles evaluate slip cylinders into both adjacent grains ($\mathbf{R}_{g_i}, \mathbf{R}_{g_j}$) and GB-core direct absorption.

---

## 16. Primary Literature References

1. **Byggmästar, J., Granberg, F., Sand, A. E., Pirttikoski, A., Alexander, R., Marinica, M.-C., & Nordlund, K.** (2019). *Collision cascades overlapping with self-interstitial defect clusters in Fe and W*. **Journal of Physics: Condensed Matter**, 31(24), 245402. [DOI: 10.1088/1361-648X/ab0fa7](https://doi.org/10.1088/1361-648X/ab0fa7).
2. **Gao, F., Bacon, D. J., Calder, A. F., Flewitt, P. E. J., & Lewis, T. A.** (1996). *Computer simulation of cascade damage in iron: II. Overlapping cascades*. **Journal of Nuclear Materials**, 230(1), 47–56. [DOI: 10.1016/0022-3115(96)00155-2](https://doi.org/10.1016/0022-3115(96)00155-2).
3. **Gao, F., Bacon, D. J., Osetsky, Y. N., Flewitt, P. E. J., & Lewis, T. A.** (2000). *Properties and evolution of sessile interstitial clusters produced by displacement cascades in α-iron*. **Journal of Nuclear Materials**, 276(1-3), 213–220. [DOI: 10.1016/S0022-3115(99)00180-4](https://doi.org/10.1016/S0022-3115(99)00180-4).
4. **Schilling, W., Burger, G., Isebeck, K., & Wenzl, H.** (1970). *Annealing stages in the electrical resistivity of irradiated fcc metals*. In **Vacancies and Interstitials in Metals**, North-Holland, Amsterdam, pp. 255–360.
5. **Nakagawa, M., Mansel, W., Böning, K., Rosner, P., & Vogl, G.** (1974). *High-dose reactor irradiation of iron at 4.6 K: Dose curves of electrical resistivity*. **Physical Review B**, 10(10), 4112–4120. [DOI: 10.1103/PhysRevB.10.4112](https://doi.org/10.1103/PhysRevB.10.4112).
6. **Soneda, N., & Diaz de la Rubia, T.** (1998). *Simulation of defect evolution in irradiated materials: Role of intracascade clustering and correlated recombination*. **Philosophical Magazine A**, 78(5), 995–1019. [DOI: 10.1080/01418619808239970](https://doi.org/10.1080/01418619808239970).
7. **Osetsky, Yu. N., Bacon, D. J., Serra, A., Singh, B. N., & Golubov, S. I.** (2003). *One-dimensional glide of small interstitial loops in metals*. **Philosophical Magazine**, 83(1), 61–91. [DOI: 10.1080/0141861021000016793](https://doi.org/10.1080/0141861021000016793).
8. **Marian, J., Wirth, B. D., & Perlado, J. M.** (2002). *Mechanism of formation and growth of $\langle 100 \rangle$ interstitial loops in ferritic materials*. **Physical Review Letters**, 88(25), 255507. [DOI: 10.1103/PhysRevLett.88.255507](https://doi.org/10.1103/PhysRevLett.88.255507).
9. **Oen, O. S., & Robinson, M. T.** (1976). *Computer studies of the reflection of light ions from solids*. **Nuclear Instruments and Methods**, 132, 647–653. [DOI: 10.1016/0029-554X(76)90806-5](https://doi.org/10.1016/0029-554X(76)90806-5).
10. **Biersack, J. P., & Varelas, C.** (1982). *Look-up tables and interpolation of electronic stopping cross-sections*. In **The Stopping and Ranges of Ions in Solids**, Pergamon, pp. 245–252.
11. **Robinson, M. T., & Torrens, I. M.** (1974). *Computer simulation of atomic-displacement cascades in solids in the binary-collision approximation*. **Physical Review B**, 9(12), 5008–5024. [DOI: 10.1103/PhysRevB.9.5008](https://doi.org/10.1103/PhysRevB.9.5008).
12. **Gemmell, D. S.** (1974). *Channeling and related effects in the motion of charged particles through crystals*. **Reviews of Modern Physics**, 46(1), 129–227. [DOI: 10.1103/RevModPhys.46.129](https://doi.org/10.1103/RevModPhys.46.129).
13. **Finnis, M. W., Agnew, P., & Foreman, A. J. E.** (1991). *Thermal excitation of electrons in energetic displacement cascades*. **Philosophical Magazine A**, 63(3), 569–584. [DOI: 10.1080/01418619108204853](https://doi.org/10.1080/01418619108204853).
14. **Norgett, M. J., Robinson, M. T., & Torrens, I. M.** (1975). *A proposed method of calculating displacement dose rates*. **Nuclear Engineering and Design**, 33(1), 50–54. [DOI: 10.1016/0029-5493(75)90035-7](https://doi.org/10.1016/0029-5493(75)90035-7).
15. **Zinkle, S. J., Seitzman, L. E., & Wolfer, W. G.** (1987). *Dose dependence of the microstructural evolution in neutron-irradiated copper*. **Philosophical Magazine A**, 55(1), 111–125. [DOI: 10.1080/01418618708209840](https://doi.org/10.1080/01418618708209840).
16. **Silcox, J., & Hirsch, P. B.** (1959). *Direct observations of defects in quenched gold*. **Philosophical Magazine**, 4(37), 72–89. [DOI: 10.1080/14786435908238228](https://doi.org/10.1080/14786435908238228).
17. **Zinkle, S. J.** (2012). *Radiation-induced defect clusters in FCC metals*. In **Comprehensive Nuclear Materials**, Elsevier, Vol. 1, pp. 65–98. [DOI: 10.1016/B978-0-08-056033-5.00003-8](https://doi.org/10.1016/B978-0-08-056033-5.00003-8).
18. **Hirth, J. P., & Lothe, J.** (1982). *Theory of Dislocations* (2nd ed.). John Wiley & Sons, New York.
19. **Osetsky, Yu. N., Rodney, D., & Bacon, D. J.** (2006). *Formation and properties of self-interstitial clusters and loops in FCC metals*. **Philosophical Magazine**, 86(15), 2295–2313. [DOI: 10.1080/14786430600640498](https://doi.org/10.1080/14786430600640498).
20. **Wirth, B. D., Bulatov, V. V., & Diaz de la Rubia, T.** (2000). *Dislocation loop interactions and channel clearing in irradiated FCC metals*. **Journal of Nuclear Materials**, 283-287, 773–777. [DOI: 10.1016/S0022-3115(00)00277-4](https://doi.org/10.1016/S0022-3115(00)00277-4).

21. **Aurenhammer, F.** (1987). *Power diagrams: properties, algorithms and applications*. **SIAM Journal on Computing**, 16(1), 78–96. [DOI: 10.1137/0216006](https://doi.org/10.1137/0216006).
22. **Bunge, H. J.** (1982). *Texture Analysis in Materials Science: Mathematical Methods*. Butterworths, London.
23. **Samaras, M., Derlet, P. M., Van Swygenhoven, H., & Victoria, M.** (2003). *Computer simulation of displacement cascades in nanocrystalline Ni*. **Physical Review B**, 68(22), 224111. [DOI: 10.1103/PhysRevB.68.224111](https://doi.org/10.1103/PhysRevB.68.224111).
24. **Read, W. T., & Shockley, W.** (1950). *Dislocation models of crystal grain boundaries*. **Physical Review**, 78(3), 275–289. [DOI: 10.1103/PhysRev.78.275](https://doi.org/10.1103/PhysRev.78.275).
25. **Kapitza, P. L.** (1941). *The study of heat transfer in Helium II*. **Journal of Physics (USSR)**, 4, 181–210.
26. **Brailsford, A. D., & Bullough, R.** (1972). *The rate theory of swelling due to irradiation*. **Journal of Nuclear Materials**, 44(2), 121–135. [DOI: 10.1016/0022-3115(72)90063-4](https://doi.org/10.1016/0022-3115(72)90063-4).
27. **Bai, X.-M., Voter, A. F., Hoagland, R. G., Lu, M., & Nastasi, M.** (2010). *Efficient annealing of radiation damage near grain boundaries via interstitial emission*. **Science**, 327(5973), 1631–1634. [DOI: 10.1126/science.1183723](https://doi.org/10.1126/science.1183723).
28. **Fritsch, F. N., & Carlson, R. E.** (1980). *Monotone piecewise cubic interpolation*. **SIAM Journal on Numerical Analysis**, 17(2), 238–246. [DOI: 10.1137/0717021](https://doi.org/10.1137/0717021).
29. **Mackenzie, J. K.** (1958). *Second paper on statistics associated with the random disorientation of cubes*. **Biometrika**, 45(1/2), 229–240. [DOI: 10.2307/2333063](https://doi.org/10.2307/2333063).
30. **Sigmund, P.** (1969). *Theory of sputtering. I. Sputtering yield of amorphous and polycrystalline targets*. **Physical Review**, 184(2), 383–416. [DOI: 10.1103/PhysRev.184.383](https://doi.org/10.1103/PhysRev.184.383).
31. **Ehrhart, P., Jung, P., Schultz, H., & Ullmaier, H.** (1991). *Atomic Defects in Metals*. **Landolt-Börnstein, Group III: Condensed Matter**, Vol. 25, Springer-Verlag, Berlin. [DOI: 10.1007/b37800](https://doi.org/10.1007/b37800).
32. **Silcox, J., & Whelan, M. J.** (1960). *Direct observations of the annealing of prismatic dislocation loops and of climb of dislocations in quenched aluminium*. **Philosophical Magazine**, 5(49), 1–23. [DOI: 10.1080/14786436008241196](https://doi.org/10.1080/14786436008241196).
33. **Griffiths, M.** (1988). *A review of microstructure evolution in zirconium alloys during irradiation*. **Journal of Nuclear Materials**, 159, 190–218. [DOI: 10.1016/0022-3115(88)90093-1](https://doi.org/10.1016/0022-3115(88)90093-1).
34. **Mullins, W. W.** (1957). *Theory of thermal grooving*. **Journal of Applied Physics**, 28(3), 333–339. [DOI: 10.1063/1.1722742](https://doi.org/10.1063/1.1722742).
35. **Carter, G., & Vishnyakov, V.** (1996). *Roughening and ripple instabilities on ion-bombarded Si surfaces*. **Physical Review B**, 54(24), 17647–17653. [DOI: 10.1103/PhysRevB.54.17647](https://doi.org/10.1103/PhysRevB.54.17647).
36. **Morehead, F. F., & Crowder, B. L.** (1970). *A model for the formation of amorphous Si by ion bombardment*. **Radiation Effects**, 6(1), 27–32. [DOI: 10.1080/00337577008235042](https://doi.org/10.1080/00337577008235042).
37. **Pelaz, L., Marqués, L. A., & Barbolla, J.** (2004). *Ion-beam-induced amorphization and recrystallization in silicon*. **Journal of Applied Physics**, 96(11), 5947–5976. [DOI: 10.1063/1.1808484](https://doi.org/10.1063/1.1808484).
38. **Holmström, E., Kuronen, A., & Nordlund, K.** (2008). *Threshold defect production in silicon determined by density functional theory molecular dynamics simulations*. **Physical Review B**, 78(4), 045202. [DOI: 10.1103/PhysRevB.78.045202](https://doi.org/10.1103/PhysRevB.78.045202).
39. **Nordlund, K., Ghaly, M., Averback, R. S., Caturla, M., Diaz de la Rubia, T., & Tarus, J.** (1998). *Defect production in collision cascades in elemental semiconductors and fcc metals*. **Physical Review B**, 57(13), 7556–7570. [DOI: 10.1103/PhysRevB.57.7556](https://doi.org/10.1103/PhysRevB.57.7556).
40. **Olson, G. L., & Roth, J. A.** (1988). *Kinetics of solid phase crystallization in amorphous silicon*. **Materials Science Reports**, 3(1), 1–77. [DOI: 10.1016/S0920-2307(88)80005-7](https://doi.org/10.1016/S0920-2307(88)80005-7).
41. **Carnahan, N. F., & Starling, K. E.** (1969). *Equation of state for nonattracting rigid spheres*. **Journal of Chemical Physics**, 51(2), 635–636. [DOI: 10.1063/1.1672048](https://doi.org/10.1063/1.1672048).
42. **Van Wieringen, A., & Warmoltz, N.** (1956). *On the permeation of hydrogen and helium in single crystal silicon and germanium at elevated temperatures*. **Physica**, 22(6-12), 849–865. [DOI: 10.1016/S0031-8914(56)90039-8](https://doi.org/10.1016/S0031-8914(56)90039-8).
43. **Myers, S. M., Follstaedt, D. M., Stein, H. J., & Wampler, W. R.** (1993). *Interaction of deuterium and helium with cavities in silicon*. **Physical Review B / Journal of Applied Physics**, 73(5), 2196–2206. [DOI: 10.1063/1.353122](https://doi.org/10.1063/1.353122).
44. **Corni, F., Calzolari, G., Frabboni, S., Nobili, C., Ottaviani, G., Tonini, R., Queirolo, G., Cerofolini, G., & Meda, L.** (1997). *Helium-implanted silicon: A study of bubble precursors*. **Journal of Applied Physics**, 81(9), 6109–6117. [DOI: 10.1063/1.364396](https://doi.org/10.1063/1.364396).
45. **Cerofolini, G. F., Corni, F., Frabboni, S., Nobili, C., Ottaviani, G., & Tonini, R.** (2000). *Hydrogen and helium bubbles in silicon*. **Materials Science and Engineering: R: Reports**, 27(1-2), 1–52. [DOI: 10.1016/S0927-796X(00)00007-3](https://doi.org/10.1016/S0927-796X(00)00007-3).
46. **Raineri, V., Saggio, M., & Rimini, E.** (2000). *Voids in silicon by He implantation: From basic to applications*. **Journal of Materials Research**, 15(7), 1449–1477. [DOI: 10.1557/JMR.2000.0211](https://doi.org/10.1557/JMR.2000.0211).
47. **Estreicher, S. K., Weber, J., Derecskei-Kovacs, A., & Marynick, D. S.** (1997). *Noble-gas-related defects in Si and the origin of the 1018 meV photoluminescence line*. **Physical Review B**, 55(8), 5037–5044. [DOI: 10.1103/PhysRevB.55.5037](https://doi.org/10.1103/PhysRevB.55.5037).
48. **Becquart, C. S., & Domain, C.** (2006). *Migration energy of He in W revisited by ab initio calculations*. **Physical Review Letters**, 97(19), 196402; see also **NIMB**, 255, 23–26 (2007) and **J. Nucl. Mater.**, 385, 223–227 (2009).
49. **Fu, C.-C., & Willaime, F.** (2005). *Ab initio study of helium in $\alpha$-Fe: Dissolution, migration, and clustering with vacancies*. **Physical Review B**, 72(6), 064117. [DOI: 10.1103/PhysRevB.72.064117](https://doi.org/10.1103/PhysRevB.72.064117).
50. **Gao, F., Deng, H., Heinisch, H. L., & Kurtz, R. J.** (2011). *A new Fe–He interatomic potential based on ab initio calculations in $\alpha$-Fe*. **Journal of Nuclear Materials**, 418, 115–120; see also **Deng, H. Q. et al.** (2013), **J. Nucl. Mater.**, 442, S667–S673.
51. **González, C., & Iglesias, R.** (2014). *Migration mechanisms of helium in copper and tungsten*. **Journal of Materials Science**, 49, 8127–8139; see also **González, C. et al.** (2014), **Modelling Simul. Mater. Sci. Eng.**, 22, 035019.
52. **Li, M., Hou, Q., Cui, J., Qiu, M., Yang, A., & Fu, B.** (2020). *Molecular dynamics simulations of helium self-trapping in copper and tungsten*. **Nuclear Instruments and Methods in Physics Research B**, 463, 30–39. [DOI: 10.1016/j.nimb.2019.11.033](https://doi.org/10.1016/j.nimb.2019.11.033).
53. **Boisse, J., De Backer, A., Domain, C., & Becquart, C. S.** (2014). *Modeling of the self-trapping of helium and the trap mutation in tungsten*. **Journal of Materials Research**, 29(20), 2374–2386; see also **Hu, L. et al.** (2014), **Surf. Sci.**, 626, L21–L25 and **J. Appl. Phys.**, 118, 163301 (2015).
54. **Konobeyev, A. Yu., Fischer, U., Korovin, Yu. A., & Simakov, S. P.** (2017). *Evaluation of effective threshold displacement energies and other data required for the calculation of advanced atomic displacement cross-sections*. **Nuclear Energy and Technology**, 3(3), 169–175.
55. **Nordlund, K., Zinkle, S. J., Sand, A. E., Granberg, F., Averback, R. S., Stoller, R., Suzudo, T., Malerba, L., Banhart, F., Weber, W. J., Willaime, F., Dudarev, S. L., & Simeone, D.** (2018). *Improving atomic displacement and replacement calculations with physically realistic damage models*. **Nature Communications**, 9, 1084.
56. **Braun, J. L. et al.** (2016). *Size effects on the thermal conductivity of amorphous silicon thin films*. **Physical Review B**, 93, 140201(R); see also **Zink, B. L., Pietri, R., & Hellman, F.** (2006), **Phys. Rev. Lett.**, 96, 055902.
57. **Wolf, P. M., Pitthan, E., & Primetzhofer, D.** (2025). *Experimental determination of interatomic potentials for low-energy light-ion scattering*. **Physical Review A**, 111(4), 042812; see also **Nordlund, K., Lehtola, S., & Hobler, G.** (2025), **Phys. Rev. A**, 111(3), 032818.
58. **Tyson, W. R., & Miller, W. A.** (1977). *Surface free energies of solid metals: Estimation from liquid surface tension measurements*. **Surface Science**, 62(1), 267–276; **Tran, R. et al.** (2016), **Scientific Data**, 3, 160080.
