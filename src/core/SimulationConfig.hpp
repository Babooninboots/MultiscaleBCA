#pragma once

#include <string>
#include <cmath>
#include <algorithm>
#include <optional>
#include "MaterialDatabase.hpp"

enum class SurfaceRheologyModel {
    NEWTONIAN_ORCHARD = 0,
    COROTATIONAL_JEFFREYS = 1,
    CONVECTED_JEFFREYS = 2
};

enum class SpikeEnvelopeType {
    EXP = 0,
    GAUSS = 1,
    STEP = 2
};

struct SimulationConfig {
    double incident_energy = 10000.0;
    int ion_Z = -1;                  // Incident projectile atomic number (<0 = self-ion target->Z)
    double ion_M = -1.0;             // Incident projectile atomic mass in amu (<0 = auto from MaterialDatabase(ion_Z) or target->M)
    double incident_angle_deg = 0.0;
    double azimuth_angle_deg = 0.0; 
    int num_ions = 100;
    bool record_trajectories = false;
    int max_trajectories = 5;
    
    double E_d = 40.0;
    double E_c = 1.0;
    // cell_size and grid_E_m are dynamically determined!
    double temperature_K = 300.0;
    double hot_cross_section_factor = 2.0;

    bool use_crystalline_target = true;
    bool channeling_direction = true;
    
    bool planar_emission = true;
    int surface_h = 1;
    int surface_k = 0;
    int surface_l = 0;
    double target_a0 = 2.866;
    double planar_emission_length = 100.0; 
    
    double point_emission_x = 0.0;
    double point_emission_y = 0.0;
    double point_emission_z = 0.0;
    
    double custom_ed_min = -1.0;
    
    double b_arcdpa = -0.568;
    double c_arcdpa = 0.286;
    
    bool enable_electronic_stopping = true;
    
    double overlap_defect_scalar = 0.25;
    double inter_overlap_kappa = 2.0;       // Saturation capture rate kappa_0 in 1 - exp(-kappa * phi_shell) for inter-subdomain overlap
    double inter_mu_gate_power = 1.0;       // Linear supercritical soft-gate exponent p = 1.0 for inter-subdomain overlap
    double intra_overlap_scalar = 18.0;     // Dimensionless supercritical intra-subdomain overlap yield scalar beta_intra (--intra-scalar)
    bool intra_overlap_scalar_set = false;  // When true, intra_overlap_scalar is used directly without scaling by overlap_defect_scalar/0.25
    double intra_loop_sweep_eta = 0.25;     // Fraction eta_loop of lobe SIA budget swept into bisecting-plane giant loops (--intra-loop-eta)
    double intra_mu_gate_power = 2.50;      // Supercritical soft-gate exponent p in max(0, (E_sub - mu)/E_sub)^p (--intra-gate-power)
    bool auto_r_glide = false;              // When true, falls back to MaterialDatabase delta_R_glide_default if --r-glide/--ki not set (--auto-r-glide)
    double kv = 0.58;
    double ki = 0.0;
    double delta_R_glide = 0.0; // Ballistic crowdion glide distance in Angstroms
    bool delta_R_glide_set = false; // When true, delta_R_glide overrides ki
    double b = 0.11; // Multiplied by 1e-6 internally
    
    bool enable_inter_subdomain_overlap = true;
    bool enable_intra_subdomain_overlap = true;

    // High-dose cumulative damage & cross-event overlap parameters
    bool cumulative_mode = false;
    bool flux_defined = false;
    double flux_ions_cm2_s = 0.0;
    double dose_rate_dpa_s = 0.0;
    bool explicit_delta_t = false;
    double delta_t_event_s = 0.0;
    double control_length_x = 200.0;
    double control_length_y = 200.0;
    int temporal_evolution_mode = 1; // 0: Athermal / Frozen, 1: Fast SIA Sweep, 2: Coupled Reaction-Diffusion
    double srv_radius_a0 = 3.0;
    bool srv_radius_set = false;     // True when user explicitly overrides --srv-radius
    double bygga_cutoff_a = 0.75;

    // Open-surface mass exchange & isolated implanted ion ledger (Host V/I vs Implanted)
    bool enable_sputter_vacancies = true;        // Generate surface vacancies matching sputtered recoils (N_sputtered)
    bool enable_surface_sink = true;             // Free-surface (x=0) image-force 1D loop escape & 3D diffusion sink
    bool enable_ballistic_surface_escape = true; // Allow unblocked shallow acoustic-shell clusters to escape at x<0
    bool track_implanted_ions = true;            // Track stopped primary ions separately (excluded from V/I reactions)
    double surface_image_capture_a0 = 3.0;       // Free-surface image-force capture standoff baseline (in a0)

    // 2D Dynamic Surface Height Field h(v, w, t) morphology & erosion/swelling evolution (Option B)
    bool enable_dynamic_surface = false;         // Opt-in 2D periodic surface height field (--dynamic-surface)
    double surface_grid_spacing_A = 5.0;         // Target lateral grid spacing for power-of-2 FFT mesh (A)
    double surface_splat_sigma_A = 4.0;          // Volume-conserving Gaussian deposition kernel width (A)
    double surface_diff_q_ratio = 0.38;          // Gjostein surface self-diffusion activation ratio Q_s / E_coh
    double surface_diff_q_eV = -1.0;             // Explicit override for surface self-diffusion Q_s (<0 = ratio * E_coh)
    double surface_ballistic_smooth_A2 = 0.5;    // Per-cascade Carter-Vishnyakov ballistic smoothing nu_bal (A^2 at 1000 A^2 ref)
    double surface_sputter_monolayer_a0 = 1.5;   // Surface escape depth (in a0) treated directly as immediate crater recession
    double surface_funnel_radius_a0 = 1.5;       // Athermal downhill funneling lateral capture radius (in a0; 0 = disabled)
    double surface_funnel_strength = 1.25;       // Downhill height-bias exponent weight for arriving adatoms / SIAs (dimensionless)
    double surface_gb_groove_slope = 0.16;       // Mullins GB thermal grooving dihedral tangent slope gamma_gb / (2*gamma_s) (0 = disabled)
    double surface_diff_sputter_amp = 0.18;      // Polycrystal grain-orientation U_s modulation amplitude across crystallographic facets (0 = isotropic)
    double surface_bh_amp = 1.0;                 // Oblique-incidence Bradley-Harper anisotropic curvature instability multiplier (0 = disabled)
    double surface_es_barrier_eV = -1.0;         // Ehrlich-Schwoebel step-edge barrier E_ES in eV (<0 = 0.04 * E_coh; 0 = disabled)
    double surface_es_strength = 0.06;           // Dimensionless Ehrlich-Schwoebel mounding destabilization strength relative to D_s(T)
    double surface_es_slope_sat = 0.65;          // Conserved Villain/Siegert-Plischke ES saturation slope s_0

    // Viscoelastic surface rheology & temporal envelope parameters (Open Transport Letter upgrade)
    SurfaceRheologyModel surface_rheology = SurfaceRheologyModel::NEWTONIAN_ORCHARD; // Default bit-identical Newtonian Orchard
    double visc_lambda1_s = 0.0;                 // Viscoelastic relaxation time lambda_1 (s; <=0 uses visc_de_target * t_spike)
    double visc_beta = 0.10;                     // Retardation-to-relaxation ratio beta = lambda_2 / lambda_1 = eta_s / eta_0 in (0, 1)
    double visc_de_target = -1.0;                // Direct Deborah number De_spike = lambda_1 / t_spike override (<0 = use visc_lambda1_s)
    double visc_eta0_Pa_s = -1.0;                // Explicit zero-shear film viscosity eta_0 override (Pa*s; <0 = auto)
    double visc_film_thickness_A = -1.0;         // Explicit viscoelastic flow layer thickness h_eff override (A; <0 = auto h_a / R_s)
    double spike_dth_cm2_s = -1.0;               // Thermal spike diffusivity D_th override (cm^2/s; <0 = MaterialDatabase auto)
    SpikeEnvelopeType spike_envelope = SpikeEnvelopeType::EXP; // Temporal loading envelope across [0, t_spike]
    int spike_substeps = 16;                     // Temporal substeps across Window I [0, t_spike] and elastic rebound window
    bool visc_amorph_only = false;               // Phase-gated Window I/II viscoelasticity (only active when AmorphizationField exists)

    // Two-stage BCC vacancy loop collapse parameters
    double vloop_in_cascade_beta0 = 0.30; // Saturation efficiency beta_0 for in-cascade direct collapse
    int vloop_min_size = 28;              // Minimum core vacancy cluster size S_min for collapse (25-35)
    double vloop_scale_size = 20.0;       // Characteristic scale S_scale in collapse saturation law
    double vloop_111_ratio = -1.0;        // In-cascade <111> V-loop ratio (<0 = auto: 0.35 for Fe, 0.85 for other BCC)
    double vloop_shear_barrier_eV = 0.08; // Internal void facet shear nucleation barrier coefficient E_shear (eV)

    double get_effective_vloop_111_ratio(int target_Z) const {
        if (vloop_111_ratio >= 0.0) {
            return (vloop_111_ratio > 1.0) ? 1.0 : vloop_111_ratio;
        }
        return (target_Z == 26) ? 0.35 : 0.85;
    }

    // Stacking fault energy & FCC/HCP cluster morphology parameters
    double custom_sfe_mJ_m2 = -1.0;       // User override for intrinsic/I1 basal SFE (<0 = auto from database)
    double custom_rho_fp = -1.0;          // User override for Frenkel pair resistivity uOhm*cm/at% (<0 = auto from database)
    double fcc_in_cascade_beta0 = 0.55;   // Direct in-cascade collapse saturation efficiency for FCC
    int fcc_vloop_min_size = 10;          // Minimum vacancy cluster size for FCC collapse (n=4 SFT magic size)
    double fcc_vloop_scale_size = 15.0;   // Characteristic scale S_scale for FCC collapse

    double hcp_in_cascade_beta0 = 0.40;   // Direct in-cascade collapse saturation efficiency for HCP (<a> / <c> loops)
    int hcp_vloop_min_size = 18;          // Minimum vacancy cluster size for HCP in-cascade collapse
    double hcp_vloop_scale_size = 18.0;   // Characteristic scale S_scale for HCP collapse
    double hcp_vloop_c_ratio = -1.0;      // Override <c>-component vacancy loop branch fraction (<0 = thermodynamic Boltzmann weight)

    double get_effective_sfe_mJ_m2(int target_Z) const {
        if (custom_sfe_mJ_m2 >= 0.0) {
            return custom_sfe_mJ_m2;
        }
        return MaterialDatabase::get_stacking_fault_energy_mJ_m2(target_Z);
    }

    double get_effective_rho_fp(int target_Z) const {
        if (custom_rho_fp >= 0.0) {
            return custom_rho_fp;
        }
        return MaterialDatabase::get_frenkel_pair_resistivity_uohm_cm_per_atpct(target_Z);
    }

    // Semiconductor / Silicon (DIAMOND / COVALENT_SEMICONDUCTOR) overrides & Phase 2 amorphization parameters
    double custom_surface_binding_eV = -1.0; // Surface binding energy U_s override (<0 = E_coh)
    double custom_em_i_eV = -1.0;            // SIA migration barrier override (<0 = props.E_m)
    double custom_em_v_eV = -1.0;            // Vacancy migration barrier override (<0 = props.E_m_v)
    double custom_eta_eph = -1.0;            // Thermal-spike electron-phonon coupling override (<0 = props.eta_eph)
    std::string custom_ed_grid_file = "";    // Optional external 121-point (or 66+66) Td Ed grid override file

    bool enable_amorphization = true;        // Enable 3D AmorphizationField for COVALENT_SEMICONDUCTOR in cumulative mode
    double am_voxel_a0 = 1.0;                // Amorphization voxel edge in a0 (1.0*a0 = 5.431 A for Si)
    double am_crit_eV_A3 = 0.55;             // Critical amorphization nuclear energy density E_am^crit (eV/A^3; 5.5e23 eV/cm^3)
    double am_het_gain = 1.5;                // Damage-assisted heterogeneous amorphization gain gamma_het
    double am_ibiec_kappa = 0.45;            // Interfacial prompt IBIEC efficiency kappa_IBIEC
    double am_ibiec_ea_eV = 0.35;            // Interfacial prompt IBIEC activation energy (eV)
    double am_rec_emin_eV = 0.85;            // Inter-cascade recovery lower barrier E_min (eV; escapes us-scale IV decay)
    double am_rec_epocket_eV = 1.60;         // High-disorder amorphous pocket recovery barrier E_pocket (eV)
    double am_rec_power = 1.5;               // Disorder-graded barrier exponent p_rec
    double am_rec_nu0_s = 1.0e13;            // Attempt frequency nu_rec (s^-1)
    double am_sper_v0_A_s = 3.1e16;          // Solid-phase epitaxial regrowth prefactor v_0 (A/s)
    double am_sper_ea_eV = 2.70;             // SPER activation energy E_SPER (eV)
    double am_ingest_thresh = 0.85;          // Level-triggered threshold f_a >= 0.85 to ingest bulk defects into a-Si
    double am_release_thresh = 0.30;         // Recrystallization threshold f_a < 0.30 to release EOR "+1" excess
    double am_swelling_strain = 0.018;       // Volumetric swelling strain epsilon_am of a-Si relative to c-Si (~1.8%)
    double am_rad_visc_eta_flux = 1.0e23;    // Phase 3B: Volkert/Umbach a-Si radiation viscosity-flux product eta_rad * Phi_dot [Pa * ions/cm^2] (<=0 disables)

    // Phase 3C: Semiconductor electronic stopping & Oen-Robinson calibration controls (defaults preserve all metals bit-identically)
    double elec_stop_or_alpha = 0.30;        // Oen-Robinson impact-parameter exponent alpha_OR (--or-alpha)
    double elec_stop_local_weight = 0.50;    // Local Oen-Robinson fraction w_loc; non-local fraction = 1 - w_loc (--elec-local-weight)
    double elec_stop_z1_scale = -1.0;        // Explicit S_e multiplier (<0 = auto: calibrated Si Z1 oscillation for Z2==14, exact 1.0 for all other targets)

    double get_effective_surface_binding_eV(const MaterialProperties& props) const {
        return (custom_surface_binding_eV > 0.0) ? custom_surface_binding_eV : props.E_coh;
    }
    double get_effective_eta_eph(const MaterialProperties& props) const {
        return (custom_eta_eph > 0.0) ? custom_eta_eph : props.eta_eph;
    }
    double get_effective_srv_radius_A(const MaterialProperties& props, bool single_cascade) const {
        double a0 = (target_a0 > 0.1) ? target_a0 : props.a0;
        if (props.type == LatticeType::DIAMOND) {
            if (srv_radius_set && srv_radius_a0 > 0.0) {
                return single_cascade ? std::min(srv_radius_a0, 0.85) * a0 : (srv_radius_a0 * a0);
            }
            return 0.80 * a0; // ~4.34 A (~1.85 d_NN) for covalent Si
        }
        if (single_cascade) {
            double r_a0 = (srv_radius_a0 > 0.0) ? std::min(srv_radius_a0, std::sqrt(3.0)) : std::sqrt(3.0);
            return r_a0 * a0;
        }
        return srv_radius_a0 * a0;
    }
    double get_effective_cluster_connect_A(const MaterialProperties& props) const {
        double a0 = (target_a0 > 0.1) ? target_a0 : props.a0;
        if (props.type == LatticeType::DIAMOND) {
            return 2.0 * MaterialDatabase::get_nearest_neighbor_A(props); // 4.70 A (1st-3rd shells in Si)
        }
        return std::sqrt(3.0) * a0;
    }
    double get_effective_iv_recomb_radius_A(const MaterialProperties& props) const {
        double a0 = (target_a0 > 0.1) ? target_a0 : props.a0;
        if (props.type == LatticeType::DIAMOND) {
            return 2.2 * MaterialDatabase::get_nearest_neighbor_A(props); // ~5.17 A
        }
        return 2.5 * a0;
    }
    double get_effective_sputter_monolayer_A(const MaterialProperties& props) const {
        double a0 = (target_a0 > 0.1) ? target_a0 : props.a0;
        if (props.type == LatticeType::DIAMOND) {
            double d_nn = MaterialDatabase::get_nearest_neighbor_A(props);
            return std::max(0.5 * d_nn, surface_sputter_monolayer_a0 * d_nn); // 1.5 * d_NN = 3.53 A
        }
        return std::max(0.5 * a0, surface_sputter_monolayer_a0 * a0);
    }
    double get_effective_image_capture_A(const MaterialProperties& props) const {
        double a_eff = MaterialDatabase::get_effective_length_scale_A(props);
        return surface_image_capture_a0 * a_eff;
    }
    double get_effective_funnel_radius_A(const MaterialProperties& props) const {
        double a_eff = MaterialDatabase::get_effective_length_scale_A(props);
        return surface_funnel_radius_a0 * a_eff;
    }
    
    // Decoupled post-processing tally parameters
    std::string tally_mode = "planar"; // "planar", "hemisphere", "cylindrical"
    double tally_bin_size = 5.0; // Angstroms
    double tally_plane_area = 40000.0; // Angstroms^2 (e.g. 200 x 200)

    // Polycrystalline & grain boundary parameters (Phases 0 - 4B)
    bool enable_polycrystal = false;
    std::string poly_seed_file = "";
    std::string poly_euler_file = "";
    double gb_thickness_A = 5.0;            // Interface transition buffer delta_GB (Angstroms)
    double gb_voxel_size_A = 1.5;           // Laguerre-Voronoi baking step Delta_vox (Angstroms)
    double gb_patch_size_A = 12.0;          // Mesoscale GB state patch step Delta_patch (Angstroms)
    double gb_ed_scale = 0.50;              // High-angle GB displacement threshold scaling factor alpha_Ed^GB
    double gb_melt_factor = 0.75;           // GB pre-melting enthalpy reduction factor eta_melt
    double gb_kapitza_alpha_perp = 0.45;    // Inter-grain / cross-GB Kapitza thermal resistance factor
    double gb_wetting_alpha_para = 1.50;    // Intra-GB tangential thermal conductivity acceleration factor
    double gb_sat_density_A2 = 0.10;        // GB excess defect saturation areal density rho_sat (atoms/A^2)
    int gb_rebake_interval = 50;            // Active shells incremental rebake fallback cap (events; <=0 disables Phase 4B)
    double gb_rebake_disp_a0 = 0.25;        // Primary Phase 4B rebake trigger threshold Delta_r_max / a0 (<=0 disables disp trigger)
    double grain_min_radius_A = -1.0;       // Minimum physical grain dissolution radius r_min,grain (<=0 auto-resolves to 2 * a0)

    double get_grain_min_radius_A() const {
        return (grain_min_radius_A > 0.0) ? grain_min_radius_A : (2.0 * target_a0);
    }
    bool export_ovito = true;               // Export evolved .seed/.euler, GB patches, and OVITO defect/cluster tables
    bool export_subdomains = false;         // Export trajectory-matched subdomains & damage-energy depth profiles (--export-subdomains)
    bool has_rng_seed = false;              // True when explicit RNG seed is passed (--seed <N>)
    uint32_t rng_seed = 0;                  // Explicit RNG seed offset for independent cascades at fixed incidence
    int dump_evo_interval = 0;              // Intermediate microstructure/OVITO snapshot interval in ions (0 = final only)
    int log_interval = 1;                   // Logging interval for cumulative_dose_evolution/rheology (1=every ion; 0=auto for N>10000)

    // Phase 2B v2.0: Thermodynamic GB scaling & dual-step polarized partition parameters
    double gb_s_hagb_nm2 = 6.50;            // HAGB plateau thermodynamic scaling S_HAGB (nm^-2; 0.065 A^-2)
    double gb_s_sigma3_nm2 = 0.15;          // Sigma3 coherent twin collapsed scaling S_Sigma3 (nm^-2)
    double gb_s_sigma11_nm2 = 2.50;         // Sigma11 symmetric tilt collapsed scaling S_Sigma11 (nm^-2)
    double gb_csl_prob = 0.10;              // Probabilistic CSL cusp tagging probability in angle window
    double gb_lagb_eta15 = 0.80;            // Read-Shockley 15 deg anchor ratio S_RS(15) / S_HAGB
    double gb_efp_ratio = 1.60;             // Bulk-to-15deg Frenkel pair formation energy softening ratio rho_15 = E_FP^bulk / E_FP(15)
    double gb_barrier_delta0 = 0.50;        // Offset distance activation barrier coefficient Delta_0

    // He Coupled Defect-Bubble / Nanocavity Evolution & Post-Implantation Annealing (Phases H1-H5 & M1-M4)
    bool enable_he_bubbles = true;          // Auto-enabled for He (Z=2) into Si & metallic targets; --no-he-bubbles disables
    bool he_bubbles_explicit = false;       // True if user explicitly passed --enable-he-bubbles or --no-he-bubbles
    std::optional<double> he_em_eV = std::nullopt;            // Override interstitial He migration barrier E_m^He (eV; nullopt = MaterialDatabase)
    std::optional<double> he_esol_eV = std::nullopt;          // Override He cavity solution enthalpy E_sol^He (eV; nullopt = MaterialDatabase)
    std::optional<double> he_d0_A2_s = std::nullopt;          // Override interstitial He diffusivity prefactor D0 (A^2/s; nullopt = MaterialDatabase)
    std::optional<double> he_cap_fracture_GPa = std::nullopt; // Override thin-ligament cap fracture stress sigma_frac (GPa; nullopt = MaterialDatabase)
    bool he_elastic_swelling = true;        // Couple overpressurized bubble elastic half-space uplift to SurfaceHeightField
    bool he_self_trapping = true;           // Enable interstitial He self-trapping & Trap Mutation (metals; auto-inactive in Si where tm_bulk=0)
    std::optional<int> he_tm_bulk = std::nullopt;             // Override bulk trap-mutation size threshold n_TM^bulk (nullopt = MaterialDatabase)
    std::optional<double> he_gb_seg_eV = std::nullopt;        // Override general HAGB He segregation energy E_seg^HAGB (eV; nullopt = MaterialDatabase)
    std::optional<double> he_gb_dihedral_ratio = std::nullopt;// Override gamma_GB / gamma_s (nullopt = MaterialDatabase; allows negative heterogeneous interface ratios)
    bool he_aniso_lp = true;                // Enable crystallographic anisotropic loop punching (BCC/FCC/HCP)
    double post_anneal_temp_K = -1.0;       // Post-implantation isothermal/start anneal temperature (K; <=0 uses temperature_K)
    double post_anneal_end_temp_K = -1.0;   // Target end temperature for isochronal/ramp annealing (K; <=0 uses T_start + ramp*t)
    double post_anneal_time_s = 0.0;        // Post-implantation thermal annealing duration (s; >0 activates post-anneal stage)
    double post_anneal_ramp_K_s = 0.0;      // Linear TDS temperature ramp rate dT/dt (K/s; 0 = isothermal at post_anneal_temp_K)
    bool post_anneal_isochronal = false;    // Discrete equal-hold-time isochronal step annealing from T_start to T_end
    int post_anneal_steps = 40;             // Number of adaptive/logarithmic output sub-steps during post-implantation anneal

    HeliumMaterialParams get_effective_he_params(const MaterialProperties& props) const {
        HeliumMaterialParams p = MaterialDatabase::get_helium_params(props.Z);
        if (he_em_eV.has_value()) p.he_em_eV = std::max(0.01, *he_em_eV);
        if (he_esol_eV.has_value()) p.he_esol_eV = std::max(0.10, *he_esol_eV);
        if (he_d0_A2_s.has_value()) p.he_d0_A2_s = std::max(1.0e6, *he_d0_A2_s);
        if (he_cap_fracture_GPa.has_value()) p.he_cap_fracture_GPa = std::max(0.5, *he_cap_fracture_GPa);
        if (he_tm_bulk.has_value()) p.he_tm_bulk = std::max(0, *he_tm_bulk);
        if (he_gb_seg_eV.has_value()) p.he_gb_seg_eV = std::max(0.0, *he_gb_seg_eV);
        if (he_gb_dihedral_ratio.has_value()) p.he_gb_dihedral_ratio = *he_gb_dihedral_ratio;
        return p;
    }

    bool is_he_bubble_active(int proj_Z, const MaterialProperties& props) const {
        (void)props;
        if (!enable_he_bubbles) return false;
        if (he_bubbles_explicit) return (proj_Z == 2);
        return (proj_Z == 2);
    }

    // Homothetic scaling, fluence/flux coupling & energy-dependent box capping (with 10% snap rule)
    double poly_scale_factor = 1.0;         // Dimensionless homothetic scaling factor lambda applied to .seed file
    double target_grain_size_A = -1.0;      // Target mean grain diameter d_g in Angstroms (<0 = use poly_scale_factor)
    int poly_tile_x = 1;                    // Independent depth-layer tiling count along +X (1 = single cell)
    bool poly_tile_shuffle = false;         // Deterministically shuffle/permute Euler orientations across layers kx >= 1
    bool fluence_defined = false;           // True when --fluence <ions/cm^2> is provided
    double fluence_ions_cm2 = 0.0;          // Target cumulative fluence Phi_tot (ions/cm^2)
    bool auto_box_cap = true;               // Automatically align/cap lateral BCA box using energy cap + 10% snap rule
    double box_cap_snap_tol = 0.10;         // Relative proximity tolerance (~10%) to snap L_BCA to L_seed
    bool user_overrode_box = false;         // True if user explicitly passed --control-box / --box-ly / --box-lz
    bool user_overrode_num_ions = false;    // True if user explicitly set num_ions via CLI

    // Energy-dependent lateral box cap L_cap(E_ion) = 200.0 * (E_ion / 50 keV)^0.40 [Angstroms]
    double compute_energy_box_cap_A() const {
        double e_ratio = std::max(0.02, incident_energy / 50000.0);
        return 200.0 * std::pow(e_ratio, 0.40);
    }

    // Implied .seed box dimension when user specifies (fluence, num_ions) or (flux, delta_t) without explicit grain scaling
    double compute_implied_seed_box_size_A() const {
        if ( std::abs(poly_scale_factor - 1.0) > 1e-9 || target_grain_size_A > 0.0 || user_overrode_box ) {
            return -1.0;
        }
        if (fluence_defined && fluence_ions_cm2 > 0.0 && user_overrode_num_ions && num_ions > 0) {
            return 1.0e8 * std::sqrt(static_cast<double>(num_ions) / fluence_ions_cm2);
        }
        if (flux_defined && flux_ions_cm2_s > 0.0 && explicit_delta_t && delta_t_event_s > 0.0) {
            return 1.0e8 / std::sqrt(flux_ions_cm2_s * delta_t_event_s);
        }
        return -1.0;
    }

    // Align to L_seed when L_seed <= L_cap or when L_cap is within box_cap_snap_tol (~10%) of L_seed; otherwise cap at L_cap
    double compute_aligned_or_capped_box_dim(double seed_dim_A) const {
        if (seed_dim_A <= 0.0) return 200.0;
        if (!auto_box_cap) return seed_dim_A;

        double l_cap = compute_energy_box_cap_A();
        double rel_diff_seed = std::abs(seed_dim_A - l_cap) / seed_dim_A;
        double rel_diff_cap = std::abs(seed_dim_A - l_cap) / std::max(1.0, l_cap);

        // If L_cap is close to L_seed (~10% tolerance) or L_seed <= L_cap, align directly to L_seed
        if (seed_dim_A <= l_cap || rel_diff_seed <= box_cap_snap_tol || rel_diff_cap <= box_cap_snap_tol) {
            return seed_dim_A;
        }
        return l_cap;
    }

    // Synchronize BCA control box dimensions (Ly, Lz), num_ions, and delta_t_event_s with scaled .seed box
    void resolve_poly_box_and_dose_schedule(double seed_box_ly_A, double seed_box_lz_A) {
        if (!user_overrode_box && seed_box_ly_A > 0.0 && seed_box_lz_A > 0.0) {
            control_length_x = compute_aligned_or_capped_box_dim(seed_box_ly_A);
            control_length_y = compute_aligned_or_capped_box_dim(seed_box_lz_A);
            tally_plane_area = control_length_x * control_length_y;
            planar_emission_length = std::min(control_length_x, control_length_y);
        }

        double area_cm2 = (control_length_x * control_length_y) * 1.0e-16;
        if (area_cm2 > 0.0) {
            if (fluence_defined && fluence_ions_cm2 > 0.0) {
                num_ions = std::max(1, static_cast<int>(std::round(fluence_ions_cm2 * area_cm2)));
            }
            if (flux_defined && flux_ions_cm2_s > 0.0 && !explicit_delta_t) {
                delta_t_event_s = 1.0 / (flux_ions_cm2_s * area_cm2);
            }
        }
    }
};
