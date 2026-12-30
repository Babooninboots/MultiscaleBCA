#include "TemporalEvolutionManager.hpp"
#include "SurfaceHeightField.hpp"
#include "../target/AmorphizationField.hpp"
#include "HeliumKineticsManager.hpp"
#include "../target/PolyCrystalTopology.hpp"
#include "../target/GrainBoundaryStateRegistry.hpp"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <random>

namespace {
    Vector3D snap_to_canonical_111(const Vector3D& v, double a0) {
        static const Vector3D b111_dirs[4] = {
            { 1.0,  1.0,  1.0},
            {-1.0,  1.0,  1.0},
            { 1.0, -1.0,  1.0},
            { 1.0,  1.0, -1.0}
        };
        int best_k = 0;
        double max_proj = -1.0;
        Vector3D v_norm = (v.length() > 1e-9) ? v.normalized() : Vector3D{1.0, 1.0, 1.0}.normalized();
        for (int k = 0; k < 4; ++k) {
            double proj = std::abs(v_norm.dot(b111_dirs[k].normalized()));
            if (proj > max_proj) {
                max_proj = proj;
                best_k = k;
            }
        }
        return b111_dirs[best_k].normalized() * (a0 * std::sqrt(3.0) / 2.0);
    }

    Vector3D snap_to_canonical_100(const Vector3D& v, double a0) {
        static const Vector3D b100_dirs[3] = {
            {1.0, 0.0, 0.0},
            {0.0, 1.0, 0.0},
            {0.0, 0.0, 1.0}
        };
        double ax = std::abs(v.x);
        double ay = std::abs(v.y);
        double az = std::abs(v.z);
        if (ax >= ay && ax >= az) return b100_dirs[0] * a0;
        if (ay >= ax && ay >= az) return b100_dirs[1] * a0;
        return b100_dirs[2] * a0;
    }

    Vector3D snap_to_canonical_hcp_a(const Vector3D& v, double a0) {
        static const Vector3D ba_dirs[3] = {
            { 1.0, 0.0, 0.0 },
            { 0.5, 0.8660254037844386, 0.0 },
            {-0.5, 0.8660254037844386, 0.0 }
        };
        int best_k = 0;
        double max_proj = -1.0;
        Vector3D v_norm = (v.length() > 1e-9) ? v.normalized() : Vector3D{1.0, 0.0, 0.0};
        for (int k = 0; k < 3; ++k) {
            double proj = std::abs(v_norm.dot(ba_dirs[k]));
            if (proj > max_proj) {
                max_proj = proj;
                best_k = k;
            }
        }
        return ba_dirs[best_k] * a0;
    }

    Vector3D get_canonical_hcp_c(uint32_t idx, double a0, double c0) {
        // 6 canonical 1/6<20-23> basal faulted partial vectors (I1 fault: +/- (a0/sqrt(3)) * p_k + (c0/2) * z_hat)
        const double inv_sqrt3 = 1.0 / std::sqrt(3.0);
        static const double px[6] = { 0.0,  0.0,  0.8660254037844386, -0.8660254037844386,  0.8660254037844386, -0.8660254037844386 };
        static const double py[6] = { 1.0, -1.0,  0.5,                -0.5,                -0.5,                 0.5 };
        uint32_t k = idx % 6u;
        return Vector3D{ px[k] * (a0 * inv_sqrt3), py[k] * (a0 * inv_sqrt3), 0.5 * c0 };
    }

    // Overflow- and subnormal-free scaled complementary error function erfcx(z) = exp(z^2)*erfc(z) for z >= 0.
    // Switches to 9-term asymptotic expansion at z >= 20 (last term ~1.2e-17, well above subnormal cliff).
    inline double erfcx_safe_tm(double z) {
        if (z < 0.0) z = 0.0;
        if (z < 20.0) {
            return std::exp(z * z) * std::erfc(z);
        }
        const double inv_2z2 = 1.0 / (2.0 * z * z);
        double term = 1.0;
        double sum = 1.0;
        for (int k = 1; k <= 8; ++k) {
            term *= -static_cast<double>(2 * k - 1) * inv_2z2;
            sum += term;
        }
        constexpr double INV_SQRT_PI = 0.56418958354775628695;
        return (INV_SQRT_PI / z) * sum;
    }
}

TemporalEvolutionManager::TemporalEvolutionManager(
    const SimulationConfig& config, 
    const MaterialProperties& props, 
    const BoundaryManager& boundary
) : config(config), props(props), boundary(boundary) {
    // Parameterize 3D macroscopic, 1D axial migration barriers, and vacancy formation energy from MaterialDatabase
    Em_I = (config.custom_em_i_eV > 0.0) ? config.custom_em_i_eV : ((props.E_m > 0.0) ? props.E_m : 0.34);
    Em_I_1D = (config.custom_em_i_eV > 0.0 && props.type == LatticeType::DIAMOND)
            ? config.custom_em_i_eV
            : ((props.E_m_1D > 0.0) ? props.E_m_1D : Em_I);
    Em_V = (config.custom_em_v_eV > 0.0) ? config.custom_em_v_eV : ((props.E_m_v > 0.0) ? props.E_m_v : 0.67);
    Ef_V = MaterialDatabase::get_vacancy_formation_energy_eV(props.Z);

    // Debye attempt frequency nu_0 = (k_B * Theta_D) / h ~ sqrt(K_eff / M), capturing both mass M^-1/2 and lattice stiffness
    const double kB_over_h = 2.083661912e10; // Hz / K
    if (props.debye_temp_K > 10.0) {
        nu0 = kB_over_h * props.debye_temp_K;
    } else {
        double m_eff = std::max(1.0, props.M);
        nu0 = 1.0e13 * std::sqrt(55.845 / m_eff);
    }
}

double TemporalEvolutionManager::get_atomic_volume_A3() const {
    return MaterialDatabase::get_atomic_volume_A3(props);
}

double TemporalEvolutionManager::resolve_control_volume_A3(const PersistentDefectRegistry& registry) const {
    double area = boundary.get_control_area_A2();
    if (area <= 0.0) area = 1.0e4;
    double depth = active_depth_A;
    if (depth <= 0.0) {
        depth = registry.compute_active_damage_depth_A(boundary.get_u_axis(), 20.0, 0.98);
    }
    depth = std::max(depth, std::max(20.0, 10.0 * props.a0));
    return std::max(1.0e3, area * depth);
}

double TemporalEvolutionManager::get_D_interstitial() const {
    const double kB = 8.617333262e-5; // eV / K
    double T = std::max(1.0, get_effective_temperature_K());
    double exp_arg = -Em_I / (kB * T);
    if (exp_arg < -70.0) return 0.0;
    double z_coord = MaterialDatabase::get_coordination_number(props.type);
    double b_nn = MaterialDatabase::get_nearest_neighbor_A(props);
    double gamma = z_coord * nu0 * std::exp(exp_arg);
    return (1.0 / 6.0) * gamma * (b_nn * b_nn); // A^2 / s (3D effective diffusivity)
}

double TemporalEvolutionManager::get_D_interstitial_1D() const {
    if (props.type == LatticeType::DIAMOND || props.bonding == BondingType::COVALENT_SEMICONDUCTOR) {
        return 0.0; // Covalent semiconductors lack metallic 1D crowdion loop glide
    }
    const double kB = 8.617333262e-5; // eV / K
    double T = std::max(1.0, get_effective_temperature_K());
    double exp_arg = -Em_I_1D / (kB * T);
    if (exp_arg < -70.0) return 0.0;
    double gamma_1d = 2.0 * nu0 * std::exp(exp_arg);
    double b_jump = MaterialDatabase::get_nearest_neighbor_A(props);
    return 0.5 * gamma_1d * (b_jump * b_jump); // A^2 / s (1D axial crowdion/loop glide diffusivity)
}

double TemporalEvolutionManager::get_D_vacancy() const {
    const double kB = 8.617333262e-5; // eV / K
    double T = std::max(1.0, get_effective_temperature_K());
    double exp_arg = -Em_V / (kB * T);
    if (exp_arg < -70.0) return 0.0;
    double z_coord = MaterialDatabase::get_coordination_number(props.type);
    double b_nn = MaterialDatabase::get_nearest_neighbor_A(props);
    double gamma = z_coord * nu0 * std::exp(exp_arg);
    return (1.0 / 6.0) * gamma * (b_nn * b_nn); // A^2 / s
}

void TemporalEvolutionManager::advance_time(PersistentDefectRegistry& registry, double delta_t) {
    last_step_he_outgassed = 0;
    if (delta_t <= 1.0e-15) return;
    const double T_eff = get_effective_temperature_K();

    // Coupled He -> Si kinetics (Step H-A Cap Rupture & Loop Punching -> Step H-B Detrapping & Reaction-Diffusion -> Step H-C Coalescence)
    // Run prior to Stage 2/3 so trapped He pressure immediately stabilizes vacancy clusters against Stage V emission
    if (helium_mgr && config.temporal_evolution_mode >= 1) {
        helium_mgr->set_beam_active(beam_active);
        double d_act = (active_depth_A > 0.0) ? active_depth_A : registry.compute_active_damage_depth_A(boundary.get_u_axis(), 20.0, 0.98);
        last_step_he_outgassed += helium_mgr->advance_helium_kinetics(
            registry, delta_t, T_eff, d_act, amorph_field, surface_field, poly_topo, gb_registry
        );
    }

    // Pure physics-driven mode selection (no hardcoded temperature gates; Arrhenius exp(-E/kB T) governs all stages)
    if (config.temporal_evolution_mode == 0) {
        run_stage1_athermal(registry, delta_t);
    } else if (config.temporal_evolution_mode == 1) {
        run_stage2_sia_sweep(registry, delta_t);
    } else {
        run_stage3_coupled_diffusion(registry, delta_t);
    }

    // Inter-cascade semiconductor thermal amorphization recovery (graded 0.85 -> 1.60 eV) + interfacial SPER + EOR release
    if (amorph_field && config.temporal_evolution_mode >= 1) {
        amorph_field->advance_thermal_recovery(delta_t, T_eff, config, registry, surface_field, 0.0);
    }

    // Post-Stage-3/SPER He ledger sync & elastic uplift refresh (captures any He freed by SIA recombination or SPER)
    if (helium_mgr) {
        int64_t out_before = helium_mgr->get_outgassed_surface();
        helium_mgr->sync_released_he(registry, amorph_field);
        helium_mgr->run_bubble_loop_punching(registry, T_eff, surface_field, poly_topo, gb_registry);
        helium_mgr->refresh_pressures_and_elastic_swelling(registry, T_eff, surface_field);
        last_step_he_outgassed += (helium_mgr->get_outgassed_surface() - out_before);
    }

    // Mullins curvature-driven surface self-diffusion smoothing + Ehrlich-Schwoebel mounding +
    // Polycrystal GB thermal grooving + Phase 3B Orchard Newtonian OR Corotational/Convected Jeffreys viscoelastic flow
    if (surface_field && config.temporal_evolution_mode >= 1) {
        if (has_ve_window_params && ve_window_params.model != SurfaceRheologyModel::NEWTONIAN_ORCHARD) {
            surface_field->apply_viscoelastic_relaxation(
                delta_t,
                T_eff,
                props,
                get_atomic_volume_A3(),
                ve_window_params,
                &last_ve_telemetry,
                config.surface_diff_q_ratio,
                config.surface_diff_q_eV,
                poly_topo,
                config.surface_gb_groove_slope,
                config.surface_es_strength,
                config.surface_es_barrier_eV,
                config.surface_es_slope_sat
            );
        } else {
            double am_thick_A = 0.0;
            double rad_visc_Pa_s = -1.0;
            if (beam_active && amorph_field && config.am_rad_visc_eta_flux > 0.0) {
                am_thick_A = amorph_field->compute_mean_amorphous_thickness_A(config.am_ingest_thresh);
                if (am_thick_A > 1e-6) {
                    double eff_flux = (config.flux_defined && config.flux_ions_cm2_s > 0.0)
                                    ? config.flux_ions_cm2_s
                                    : (1.0 / std::max(1e-30, delta_t * boundary.get_control_area_A2() * 1.0e-16));
                    if (eff_flux > 0.0) {
                        rad_visc_Pa_s = config.am_rad_visc_eta_flux / eff_flux;
                    }
                }
            }
            surface_field->apply_mullins_relaxation(
                delta_t,
                T_eff,
                props,
                get_atomic_volume_A3(),
                config.surface_diff_q_ratio,
                config.surface_diff_q_eV,
                poly_topo,
                config.surface_gb_groove_slope,
                config.surface_es_strength,
                config.surface_es_barrier_eV,
                config.surface_es_slope_sat,
                am_thick_A,
                rad_visc_Pa_s
            );
        }
    }
}

void TemporalEvolutionManager::run_stage1_athermal(PersistentDefectRegistry& registry, double delta_t) {
    // Stage I / Cryogenic: point defects are frozen; no thermal diffusion occurs
    (void)registry;
    (void)delta_t;
}

void TemporalEvolutionManager::run_thermal_void_collapse(PersistentDefectRegistry& registry, double delta_t) {
    if (delta_t <= 0.0) return;

    if (props.type == LatticeType::FCC) {
        // FCC: 3D spherical voids do not undergo spontaneous shear collapse into SFTs or loops in stress-free thermal aging (ZSW 1987).
        // Only evaluate thermodynamic Frank loop unfaulting (1/3<111> -> 1/2<110>)
        const double kB = 8.617333262e-5;
        double T = std::max(1.0, get_effective_temperature_K());
        double a0 = props.a0;
        double omega_fcc = (a0 * a0 * a0) / 4.0;
        double E_coh = (props.E_coh > 0.5) ? props.E_coh : 3.49;
        double mu_shear_fcc = 0.26 * (E_coh / omega_fcc);
        const double nu_fcc = 0.33;
        const double E_core = 0.5;
        double sfe_mJ_m2 = config.get_effective_sfe_mJ_m2(props.Z);
        double gamma_sfe = sfe_mJ_m2 * 6.241509e-5; // eV / A^2
        double b_F = a0 / std::sqrt(3.0);
        double b_P = a0 / std::sqrt(2.0);

        static const Vector3D b110_can[6] = {
            { 1.0 / std::sqrt(2.0),  1.0 / std::sqrt(2.0),  0.0 },
            { 1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0),  0.0 },
            { 1.0 / std::sqrt(2.0),  0.0,  1.0 / std::sqrt(2.0) },
            { 1.0 / std::sqrt(2.0),  0.0, -1.0 / std::sqrt(2.0) },
            { 0.0,  1.0 / std::sqrt(2.0),  1.0 / std::sqrt(2.0) },
            { 0.0,  1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0) }
        };

        std::vector<int32_t> frank_cids;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size >= 4 && c.is_loop && c.is_faulted && !c.is_sft) {
                frank_cids.push_back(cid);
            }
        }

        for (int32_t cid : frank_cids) {
            if (!registry.get_all_clusters().count(cid)) continue;
            auto& c = registry.get_cluster(cid);
            double S = static_cast<double>(c.size);

            double R_F = std::sqrt((S * omega_fcc) / (M_PI * b_F));
            double E_frank = (mu_shear_fcc * b_F * b_F / (2.0 * (1.0 - nu_fcc))) * R_F *
                             (std::log(std::max(1.5, 4.0 * R_F / b_F)) - 1.0 + E_core)
                             + M_PI * R_F * R_F * gamma_sfe;

            double R_P = std::sqrt((S * omega_fcc) / (M_PI * b_P));
            double E_perfect = (mu_shear_fcc * b_P * b_P / (2.0 * (1.0 - nu_fcc))) * R_P *
                               (std::log(std::max(1.5, 4.0 * R_P / b_P)) - 1.0 + E_core);

            // Thermodynamic unfaulting crossover: E_perfect < E_frank
            if (E_perfect < E_frank) {
                double dF_unfault = E_perfect - E_frank; // < 0
                double dE_bar = std::max(0.0, dF_unfault + 1.8); // 1.8 eV Shockley loop nucleation barrier
                double exp_unf = -dE_bar / (kB * T);
                double gamma_unf = (exp_unf < -80.0) ? 0.0 : (nu0 * std::exp(exp_unf));
                double p_unf = 1.0 - std::exp(-gamma_unf * delta_t);

                uint32_t h = static_cast<uint32_t>(cid * 2654435761u + c.size * 1999u);
                double roll = static_cast<double>(h % 10000u) / 10000.0;
                if (roll < p_unf) {
                    // Unfault to one of the 3 coplanar 1/2<110> vectors orthogonal to Frank b_F
                    Vector3D b_norm = c.burgers_vector.normalized();
                    int best_k = 0;
                    double min_dot = 1e30;
                    for (int k = 0; k < 6; ++k) {
                        double d_dot = std::abs(b_norm.dot(b110_can[k]));
                        if (d_dot < min_dot) {
                            min_dot = d_dot;
                            best_k = k;
                        }
                    }
                    c.burgers_vector = b110_can[best_k] * (a0 / std::sqrt(2.0));
                    c.is_faulted = false;
                    c.is_glissile = (c.size >= 4 && c.size <= 150);
                    registry.recompute_cluster_geometry(cid);
                }
            }
        }
        return;
    }

    if (props.type == LatticeType::HCP) {
        // HCP Stage 2 thermally activated void-to-loop collapse: <a> prismatic (1/3<11-20>) vs <c> basal faulted (1/6<20-23>)
        const double kB = 8.617333262e-5;
        double T = std::max(1.0, get_effective_temperature_K());
        double a0 = props.a0;
        double c0 = (props.c0 > 0.0) ? props.c0 : (1.633 * a0);
        double omega = (std::sqrt(3.0) / 4.0) * a0 * a0 * c0;
        double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.85;
        double gamma_s = E_coh / (3.2 * a0 * a0);
        double mu_shear = 0.27 * (E_coh / omega);
        const double nu_hcp = 0.32;
        const double E_core = 0.5;
        double E_shear = config.vloop_shear_barrier_eV;
        double sfe_mJ_m2 = config.get_effective_sfe_mJ_m2(props.Z);
        double gamma_sfe = sfe_mJ_m2 * 6.241509e-5; // eV / A^2 (I1 basal fault)

        double b_a = a0;
        double b_c = std::sqrt((a0 * a0) / 3.0 + 0.25 * c0 * c0);

        static const Vector3D ba_dirs[3] = {
            { 1.0, 0.0, 0.0 },
            { 0.5, 0.8660254037844386, 0.0 },
            {-0.5, 0.8660254037844386, 0.0 }
        };

        std::vector<int32_t> candidate_voids;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.type == DefectType::VACANCY && !c.is_loop && c.size >= config.hcp_vloop_min_size) {
                candidate_voids.push_back(cid);
            }
        }

        for (int32_t cid : candidate_voids) {
            if (!registry.get_all_clusters().count(cid)) continue;
            auto& c = registry.get_cluster(cid);
            double SV = static_cast<double>(c.size);
            double SV_23 = std::pow(SV, 2.0 / 3.0);

            double r_void = std::cbrt((3.0 * omega * SV) / (4.0 * M_PI));
            double E_void = 4.0 * M_PI * r_void * r_void * gamma_s;

            double R_a = std::sqrt((SV * omega) / (M_PI * b_a));
            double E_loop_a = (mu_shear * b_a * b_a / (2.0 * (1.0 - nu_hcp))) * R_a *
                              (std::log(std::max(1.5, 4.0 * R_a / b_a)) - 1.0 + E_core);

            double R_c = std::sqrt((SV * omega) / (M_PI * b_c));
            double E_loop_c = (mu_shear * b_c * b_c / (2.0 * (1.0 - nu_hcp))) * R_c *
                              (std::log(std::max(1.5, 4.0 * R_c / b_c)) - 1.0 + E_core)
                              + M_PI * R_c * R_c * gamma_sfe;

            double dE_bar_a = std::max(0.0, (E_loop_a - E_void) + E_shear * SV_23);
            double dE_bar_c = std::max(0.0, (E_loop_c - E_void) + E_shear * SV_23);

            double exp_a = -dE_bar_a / (kB * T);
            double exp_c = -dE_bar_c / (kB * T);
            double gamma_a = (exp_a < -70.0) ? 0.0 : (nu0 * std::exp(exp_a));
            double gamma_c = (exp_c < -70.0) ? 0.0 : (nu0 * std::exp(exp_c));
            double gamma_tot = gamma_a + gamma_c;
            if (gamma_tot <= 1e-30) continue;

            double prod_dt = gamma_tot * delta_t;
            double p_thermal = (prod_dt > 50.0) ? 1.0 : (1.0 - std::exp(-prod_dt));

            uint32_t h1 = static_cast<uint32_t>(cid * 2654435761u + c.size * 1999u);
            double u_coll = static_cast<double>(h1 % 10000u) / 10000.0;
            if (u_coll < p_thermal) {
                c.is_loop = true;
                double p_branch_c = (config.hcp_vloop_c_ratio >= 0.0)
                                  ? std::clamp(config.hcp_vloop_c_ratio, 0.0, 1.0)
                                  : (gamma_c / gamma_tot);
                uint32_t h2 = static_cast<uint32_t>(cid * 1103515245u + 12345u);
                double u_branch = static_cast<double>(h2 % 10000u) / 10000.0;
                if (u_branch < p_branch_c) {
                    // Sessile faulted <c>-component basal loop 1/6<20-23>
                    c.burgers_vector = get_canonical_hcp_c(h2, a0, c0);
                    c.is_faulted = true;
                    c.is_glissile = false;
                } else {
                    // Glissile <a>-type prismatic loop 1/3<11-20>
                    c.burgers_vector = ba_dirs[h2 % 3u] * b_a;
                    c.is_faulted = false;
                    c.is_glissile = (c.size >= 4 && c.size <= 150);
                }
                registry.recompute_cluster_geometry(cid);
            }
        }
        return;
    }

    if (props.type == LatticeType::DIAMOND) {
        // Phase 3A: Takeda {311} rod-like interstitial defects (b = 0.042*a0*<116>, |b| ~ 1.41 A)
        // thermodynamically unfault into sessile {111} Frank (1/3<111>) or 1/2<110> perfect dislocation loops
        // during high-temperature EOR annealing once loop total energy falls below {311} ribbon (end-cap + line) energy.
        // References: Takeda (1991), Cowern et al. PRL 82 (1999) 4460, Claverie et al. NIMB 147 (1999) 1.
        const double kB = 8.617333262e-5;
        double T = std::max(1.0, get_effective_temperature_K());
        double a0 = props.a0;
        double omega = MaterialDatabase::get_atomic_volume_A3(props);
        double mu_shear = MaterialDatabase::get_shear_modulus_eV_A3(props);
        double nu_si = MaterialDatabase::get_poisson_ratio(props);
        double gamma_sfe = config.get_effective_sfe_mJ_m2(props.Z) * 6.241509e-5; // eV / A^2 (~55 mJ/m^2)
        double b_F = a0 / std::sqrt(3.0);
        double b_P = a0 / std::sqrt(2.0);
        const double E_inf_311 = 0.85; // Asymptotic formation energy per I in {311} rod (eV/I; Cowern PRL 1999 / Claverie NIMB 1999 -> crossover S* ~ 42)
        const double E_cap_311 = 2.40; // Ribbon end-cap penalty scaling E_cap / sqrt(S_I) (eV)

        static const Vector3D b111_can[4] = {
            { 1.0,  1.0,  1.0}, {-1.0,  1.0,  1.0}, { 1.0, -1.0,  1.0}, { 1.0,  1.0, -1.0}
        };
        static const Vector3D b110_can[6] = {
            { 1.0,  1.0,  0.0}, { 1.0, -1.0,  0.0}, { 1.0,  0.0,  1.0},
            { 1.0,  0.0, -1.0}, { 0.0,  1.0,  1.0}, { 0.0,  1.0, -1.0}
        };

        std::vector<int32_t> candidate_rods;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.type == DefectType::INTERSTITIAL && c.is_rod_311 && c.size >= 20) {
                candidate_rods.push_back(cid);
            }
        }

        for (int32_t cid : candidate_rods) {
            if (!registry.get_all_clusters().count(cid)) continue;
            auto& c = registry.get_cluster(cid);
            double SI = static_cast<double>(c.size);

            double E_tot_311 = SI * (E_inf_311 + E_cap_311 / std::sqrt(SI));

            double R_F = std::sqrt((SI * omega) / (M_PI * b_F));
            double E_tot_F = (mu_shear * b_F * b_F / (2.0 * (1.0 - nu_si))) * R_F *
                             (std::log(std::max(1.5, 4.0 * R_F / b_F)) - 0.5) +
                             M_PI * R_F * R_F * gamma_sfe;

            double R_P = std::sqrt((SI * omega) / (M_PI * b_P));
            double E_tot_P = (mu_shear * b_P * b_P / (2.0 * (1.0 - nu_si))) * R_P *
                             (std::log(std::max(1.5, 4.0 * R_P / b_P)) - 0.5);

            double E_best_loop = std::min(E_tot_F, E_tot_P);
            double driving_per_I = (E_tot_311 - E_best_loop) / SI;
            if (driving_per_I <= 0.0) continue; // {311} rod remains thermodynamically favored at small S_I

            // Thermally activated {311} -> dislocation loop unfaulting barrier (~2.4-3.1 eV; active at EOR RTA >= 900-1050 K)
            double E_a_unfault = std::max(1.9, 3.10 - 1.20 * driving_per_I);
            double exp_arg = -E_a_unfault / (kB * T);
            if (exp_arg < -70.0) continue;
            double gamma_unfault = nu0 * std::exp(exp_arg);
            double prod = gamma_unfault * delta_t;
            double p_unfault = (prod > 50.0) ? 1.0 : (1.0 - std::exp(-prod));

            uint32_t h1 = static_cast<uint32_t>(cid * 2654435761u + c.size * 1999u);
            double u_roll = static_cast<double>(h1 % 10000u) / 10000.0;
            if (u_roll < p_unfault) {
                c.is_rod_311 = false;
                c.rod_axis = {0.0, 0.0, 0.0};
                c.rod_length_A = 0.0;
                c.is_loop = true;
                c.is_glissile = false;
                if (E_tot_F <= E_tot_P) {
                    c.burgers_vector = b111_can[h1 % 4u].normalized() * b_F;
                    c.is_faulted = true;
                } else {
                    c.burgers_vector = b110_can[h1 % 6u].normalized() * b_P;
                    c.is_faulted = false;
                }
                registry.recompute_cluster_geometry(cid);
            }
        }
        return;
    }

    if (props.type != LatticeType::BCC) return;

    const double kB = 8.617333262e-5;
    double T = std::max(1.0, get_effective_temperature_K());
    double a0 = props.a0;
    double omega = (a0 * a0 * a0) / 2.0; // BCC atomic volume (A^3)
    double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.28;

    // Orientation-averaged specific surface energy gamma_s (eV / A^2) [Tyson & Miller, Surf. Sci. 62, 1977]
    double gamma_s = E_coh / (3.2 * a0 * a0);

    // Effective isotropic shear modulus mu_shear (eV / A^3) & Poisson ratio nu [Bullough, Eyre, & Perrin, 1970]
    double mu_shear = 0.28 * (E_coh / omega);
    const double nu = 0.29;
    const double E_core = 0.5;
    double E_shear = config.vloop_shear_barrier_eV;

    // In alpha-Fe (Tm = 1811 K), high Zener anisotropy softens <100> dislocation core energy (Dudarev et al., PRL 2008)
    bool is_iron = (std::abs(props.Tm - 1811.0) < 25.0 && std::abs(a0 - 2.866) < 0.05);
    double aniso_100 = is_iron ? 0.76 : 1.00;

    static const Vector3D b111_dirs[4] = {
        { 1.0,  1.0,  1.0},
        {-1.0,  1.0,  1.0},
        { 1.0, -1.0,  1.0},
        { 1.0,  1.0, -1.0}
    };
    static const Vector3D b100_dirs[3] = {
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0}
    };

    double b_111 = 0.5 * std::sqrt(3.0) * a0;
    double b_100 = a0;

    std::vector<int32_t> candidate_voids;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.type == DefectType::VACANCY && !c.is_loop && c.size >= config.vloop_min_size) {
            candidate_voids.push_back(cid);
        }
    }

    for (int32_t cid : candidate_voids) {
        if (!registry.get_all_clusters().count(cid)) continue;
        auto& c = registry.get_cluster(cid);
        double SV = static_cast<double>(c.size);
        double SV_23 = std::pow(SV, 2.0 / 3.0);

        // 1. 3D spherical void surface energy E_void(S_V)
        double r_void = std::cbrt((3.0 * omega * SV) / (4.0 * M_PI));
        double E_void = 4.0 * M_PI * r_void * r_void * gamma_s;

        // 2. 2D planar prismatic loop elastic energy E_loop(S_V, b) for 1/2<111> and <100>
        double R_L_111 = std::sqrt((SV * omega) / (M_PI * b_111));
        double E_loop_111 = (mu_shear * b_111 * b_111 / (2.0 * (1.0 - nu))) * R_L_111 *
                            (std::log(std::max(1.5, 4.0 * R_L_111 / b_111)) - 1.0 + E_core);

        double R_L_100 = std::sqrt((SV * omega) / (M_PI * b_100));
        double E_loop_100 = aniso_100 * (mu_shear * b_100 * b_100 / (2.0 * (1.0 - nu))) * R_L_100 *
                            (std::log(std::max(1.5, 4.0 * R_L_100 / b_100)) - 1.0 + E_core);

        // 3. Free energy changes and shear nucleation barriers
        double dF_111 = E_loop_111 - E_void;
        double dF_100 = E_loop_100 - E_void;

        double dE_bar_111 = std::max(0.0, dF_111 + E_shear * SV_23);
        double dE_bar_100 = std::max(0.0, dF_100 + E_shear * SV_23);

        double exp_111 = -dE_bar_111 / (kB * T);
        double exp_100 = -dE_bar_100 / (kB * T);

        double gamma_111 = (exp_111 < -80.0) ? 0.0 : (nu0 * std::exp(exp_111));
        double gamma_100 = (exp_100 < -80.0) ? 0.0 : (nu0 * std::exp(exp_100));
        double gamma_tot = gamma_111 + gamma_100;
        if (gamma_tot <= 1e-30) continue;

        double prod_dt = gamma_tot * delta_t;
        double p_thermal = (prod_dt > 50.0) ? 1.0 : (1.0 - std::exp(-prod_dt));

        uint32_t h1 = static_cast<uint32_t>(cid * 2654435761u + c.size * 1999u);
        double u_coll = static_cast<double>(h1 % 10000u) / 10000.0;
        if (u_coll < p_thermal) {
            c.is_loop = true;
            double p_branch_111 = gamma_111 / gamma_tot;
            uint32_t h2 = static_cast<uint32_t>(cid * 1103515245u + 12345u);
            double u_branch = static_cast<double>(h2 % 10000u) / 10000.0;
            if (u_branch < p_branch_111) {
                c.burgers_vector = b111_dirs[h2 % 4u].normalized() * b_111;
                c.is_glissile = (c.size >= 4 && c.size <= 150);
            } else {
                c.burgers_vector = b100_dirs[h2 % 3u] * b_100;
                c.is_glissile = false;
            }
            registry.recompute_cluster_geometry(cid);
        }
    }
}

void TemporalEvolutionManager::run_dislocation_reactions(PersistentDefectRegistry& registry) {
    auto disp_fn = boundary.get_displacement_fn();
    double a0 = props.a0;

    if (props.type == LatticeType::FCC) {
        static const Vector3D b110_can[6] = {
            { 1.0 / std::sqrt(2.0),  1.0 / std::sqrt(2.0),  0.0 },
            { 1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0),  0.0 },
            { 1.0 / std::sqrt(2.0),  0.0,  1.0 / std::sqrt(2.0) },
            { 1.0 / std::sqrt(2.0),  0.0, -1.0 / std::sqrt(2.0) },
            { 0.0,  1.0 / std::sqrt(2.0),  1.0 / std::sqrt(2.0) },
            { 0.0,  1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0) }
        };

        auto snap_to_canonical_110 = [&](const Vector3D& v) -> Vector3D {
            int best_k = 0;
            double max_proj = -1.0;
            for (int k = 0; k < 6; ++k) {
                double proj = std::abs(v.dot(b110_can[k]));
                if (proj > max_proj) {
                    max_proj = proj;
                    best_k = k;
                }
            }
            return b110_can[best_k] * (a0 / std::sqrt(2.0));
        };

        std::vector<int32_t> fcc_cids;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size >= 4 && (c.is_loop || c.is_sft || c.burgers_vector.length() > 0.1 * a0)) {
                fcc_cids.push_back(cid);
            }
        }

        for (size_t i = 0; i < fcc_cids.size(); ++i) {
            int32_t cid1 = fcc_cids[i];
            if (!registry.get_all_clusters().count(cid1)) continue;

            for (size_t j = i + 1; j < fcc_cids.size(); ++j) {
                int32_t cid2 = fcc_cids[j];
                if (!registry.get_all_clusters().count(cid1) || !registry.get_all_clusters().count(cid2)) continue;

                auto& c1 = registry.get_cluster(cid1);
                auto& c2 = registry.get_cluster(cid2);
                if (c1.size < 4 || c2.size < 4) continue;
                if (!c1.is_glissile && !c2.is_glissile) continue;

                Vector3D sep = disp_fn ? disp_fn(c1.centroid, c2.centroid) : (c2.centroid - c1.centroid);
                double d = sep.length();
                if (d > (c1.radius + c2.radius + a0)) continue;

                int S1 = c1.size;
                int S2 = c2.size;
                double eta_S = static_cast<double>(std::max(S1, S2)) / static_cast<double>(std::max(1, std::min(S1, S2)));

                // =============================================================
                // CATEGORY A: Same-Type Reactions (I + I or V + V)
                // =============================================================
                if (c1.type == c2.type) {
                    int32_t cid_large = (S1 >= S2) ? cid1 : cid2;
                    int32_t cid_small = (S1 >= S2) ? cid2 : cid1;

                    bool both_perfect = (!c1.is_faulted && !c1.is_sft && !c2.is_faulted && !c2.is_sft &&
                                         c1.burgers_vector.length() > 0.1 * a0 && c2.burgers_vector.length() > 0.1 * a0);

                    if (both_perfect) {
                        Vector3D b1_hat = c1.burgers_vector.normalized();
                        Vector3D b2_hat = c2.burgers_vector.normalized();
                        double cos_b = std::abs(b1_hat.dot(b2_hat));

                        // Case A1: Collinear Merge (|b1 . b2| > 0.95)
                        if (cos_b > 0.95) {
                            std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                            registry.absorb_into_cluster(cid_large, ids_to_move);
                            registry.remove_cluster(cid_small);
                            auto& c_merged = registry.get_cluster(cid_large);
                            c_merged.is_loop = true;
                            c_merged.is_faulted = false;
                            c_merged.is_sft = false;
                            c_merged.is_glissile = (c_merged.size >= 4 && c_merged.size <= 150);
                            continue;
                        }

                        // Case A2: 60-degree intersecting 1/2<110> loops (0.40 < cos_b < 0.60)
                        if (cos_b > 0.40 && cos_b < 0.60) {
                            if (eta_S > 2.5 || get_effective_temperature_K() >= 0.28 * props.Tm) {
                                // Case A2a: Exothermic zipping via vector subtraction b1 - b2
                                Vector3D b_diff = c1.burgers_vector - c2.burgers_vector;
                                Vector3D b3 = snap_to_canonical_110(b_diff);
                                std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                                registry.absorb_into_cluster(cid_large, ids_to_move);
                                registry.remove_cluster(cid_small);
                                auto& c_merged = registry.get_cluster(cid_large);
                                c_merged.burgers_vector = b3;
                                c_merged.is_loop = true;
                                c_merged.is_faulted = false;
                                c_merged.is_sft = false;
                                c_merged.is_glissile = (c_merged.size >= 4 && c_merged.size <= 150);
                            } else {
                                // Case A2b: Lomer-Cottrell lock (pinned sessile stair-rod junction)
                                c1.is_glissile = false;
                                c2.is_glissile = false;
                            }
                            continue;
                        }

                        // Case A3: 90-degree orthogonal 1/2<110> loops (cos_b <= 0.15)
                        if (cos_b <= 0.15) {
                            if (eta_S > 3.0) {
                                Vector3D b_keep = registry.get_cluster(cid_large).burgers_vector;
                                std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                                registry.absorb_into_cluster(cid_large, ids_to_move);
                                registry.remove_cluster(cid_small);
                                auto& c_merged = registry.get_cluster(cid_large);
                                c_merged.burgers_vector = b_keep;
                                c_merged.is_loop = true;
                                c_merged.is_faulted = false;
                                c_merged.is_sft = false;
                                c_merged.is_glissile = (c_merged.size >= 4 && c_merged.size <= 150);
                            } else {
                                c1.is_glissile = false;
                                c2.is_glissile = false;
                            }
                            continue;
                        }
                    } else {
                        // Case A4: Glissile 1/2<110> + Sessile Faulted 1/3<111> Frank Loop or SFT
                        int32_t cid_gliss = c1.is_glissile ? cid1 : cid2;
                        int32_t cid_sess = c1.is_glissile ? cid2 : cid1;
                        Vector3D b_gliss = registry.get_cluster(cid_gliss).burgers_vector;
                        std::vector<int32_t> ids_to_move = registry.get_cluster(cid_sess).defect_ids;
                        registry.absorb_into_cluster(cid_gliss, ids_to_move);
                        registry.remove_cluster(cid_sess);
                        auto& c_merged = registry.get_cluster(cid_gliss);
                        c_merged.burgers_vector = b_gliss;
                        c_merged.is_loop = true;
                        c_merged.is_faulted = false;
                        c_merged.is_sft = false;
                        c_merged.is_glissile = (c_merged.size >= 4 && c_merged.size <= 150);
                        continue;
                    }
                }

                // =============================================================
                // CATEGORY B: Opposite-Type Reactions (I + V)
                // =============================================================
                if (c1.type != c2.type) {
                    int32_t cid_I = (c1.type == DefectType::INTERSTITIAL) ? cid1 : cid2;
                    int32_t cid_V = (c1.type == DefectType::VACANCY) ? cid1 : cid2;
                    auto& cI = registry.get_cluster(cid_I);
                    auto& cV = registry.get_cluster(cid_V);

                    // Case B4: Glissile SIA Loop + Vacancy SFT (Channel Clearing)
                    if (cV.is_sft) {
                        int s_annih = std::min(cI.size, cV.size);
                        int sI_old = cI.size;
                        int sV_old = cV.size;

                        registry.shrink_cluster(cid_I, s_annih);
                        registry.shrink_cluster(cid_V, s_annih);

                        if (sI_old >= sV_old) {
                            if (registry.get_all_clusters().count(cid_I)) {
                                auto& rem_I = registry.get_cluster(cid_I);
                                rem_I.is_loop = true;
                                rem_I.is_glissile = (rem_I.size >= 4 && rem_I.size <= 150);
                            }
                        } else {
                            if (registry.get_all_clusters().count(cid_V)) {
                                auto& rem_V = registry.get_cluster(cid_V);
                                if (rem_V.size >= 6) {
                                    rem_V.is_sft = true;
                                    rem_V.is_faulted = true;
                                    rem_V.is_glissile = false;
                                } else {
                                    rem_V.is_sft = false;
                                    rem_V.is_faulted = false;
                                    rem_V.is_loop = false;
                                    rem_V.is_glissile = false;
                                }
                                registry.recompute_cluster_geometry(cid_V);
                            }
                        }
                        continue;
                    }

                    // Cases B1 / B2 / B3: Prismatic Loop + Prismatic Loop
                    if (cI.burgers_vector.length() > 0.1 * a0 && cV.burgers_vector.length() > 0.1 * a0) {
                        Vector3D bI_hat = cI.burgers_vector.normalized();
                        Vector3D bV_hat = cV.burgers_vector.normalized();
                        double cos_b = std::abs(bI_hat.dot(bV_hat));

                        Vector3D rel_IV = disp_fn ? disp_fn(cI.centroid, cV.centroid) : (cV.centroid - cI.centroid);
                        double d_par = std::abs(rel_IV.dot(bI_hat));
                        double d_perp = std::sqrt(std::max(0.0, rel_IV.length_squared() - d_par * d_par));

                        // Case B1: Collinear overlapping cylinders -> Complete Annihilation
                        if (cos_b > 0.95 && d_perp <= 0.5 * (cI.radius + cV.radius)) {
                            int s_annih = std::min(cI.size, cV.size);
                            registry.shrink_cluster(cid_I, s_annih);
                            registry.shrink_cluster(cid_V, s_annih);
                            continue;
                        }

                        // Case B2: Non-collinear large disparity -> Pipe diffusion consumption
                        if (cos_b <= 0.95 && eta_S >= 2.0) {
                            int s_annih = std::min(cI.size, cV.size);
                            registry.shrink_cluster(cid_I, s_annih);
                            registry.shrink_cluster(cid_V, s_annih);
                            continue;
                        }

                        // Case B3: Partial Chord Annihilation & Dipole Pinning
                        double f_chord = 1.0 - d / (cI.radius + cV.radius + a0);
                        f_chord = std::clamp(f_chord, 0.02, 0.75);
                        int s_min = std::min(cI.size, cV.size);
                        int s_annih = std::max(1, static_cast<int>(std::floor(f_chord * s_min)));
                        s_annih = std::min(s_min, s_annih);

                        registry.shrink_cluster(cid_I, s_annih);
                        registry.shrink_cluster(cid_V, s_annih);

                        if (registry.get_all_clusters().count(cid_I)) {
                            registry.get_cluster(cid_I).is_glissile = false;
                        }
                        if (registry.get_all_clusters().count(cid_V)) {
                            registry.get_cluster(cid_V).is_glissile = false;
                        }
                        continue;
                    }
                }
            }
        }
        return;
    }

    if (props.type == LatticeType::HCP) {
        double c0 = (props.c0 > 0.0) ? props.c0 : (1.633 * a0);

        std::vector<int32_t> hcp_cids;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size >= 4 && (c.is_loop || c.burgers_vector.length() > 0.1 * a0)) {
                hcp_cids.push_back(cid);
            }
        }

        for (size_t i = 0; i < hcp_cids.size(); ++i) {
            int32_t cid1 = hcp_cids[i];
            if (!registry.get_all_clusters().count(cid1)) continue;

            for (size_t j = i + 1; j < hcp_cids.size(); ++j) {
                int32_t cid2 = hcp_cids[j];
                if (!registry.get_all_clusters().count(cid1) || !registry.get_all_clusters().count(cid2)) continue;

                auto& c1 = registry.get_cluster(cid1);
                auto& c2 = registry.get_cluster(cid2);
                if (c1.size < 4 || c2.size < 4) continue;
                if (!c1.is_glissile && !c2.is_glissile) continue;
                if (c1.burgers_vector.length() < 0.1 * a0 || c2.burgers_vector.length() < 0.1 * a0) continue;

                Vector3D sep = disp_fn ? disp_fn(c1.centroid, c2.centroid) : (c2.centroid - c1.centroid);
                double d = sep.length();
                if (d > (c1.radius + c2.radius + a0)) continue;

                bool is_c1 = c1.is_faulted || (std::abs(c1.burgers_vector.z) > 0.25 * c0);
                bool is_c2 = c2.is_faulted || (std::abs(c2.burgers_vector.z) > 0.25 * c0);
                bool is_a1 = !is_c1;
                bool is_a2 = !is_c2;

                Vector3D b1_hat = c1.burgers_vector.normalized();
                Vector3D b2_hat = c2.burgers_vector.normalized();
                double cos_b = std::abs(b1_hat.dot(b2_hat));

                int S1 = c1.size;
                int S2 = c2.size;
                double eta_S = static_cast<double>(std::max(S1, S2)) / static_cast<double>(std::max(1, std::min(S1, S2)));

                // CATEGORY A: Same-Type HCP Loop Reactions (I + I or V + V)
                if (c1.type == c2.type) {
                    int32_t cid_large = (S1 >= S2) ? cid1 : cid2;
                    int32_t cid_small = (S1 >= S2) ? cid2 : cid1;

                    if (is_a1 && is_a2) {
                        if (cos_b > 0.95) {
                            // Collinear <a> + <a> merge
                            std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                            registry.absorb_into_cluster(cid_large, ids_to_move);
                            registry.remove_cluster(cid_small);
                            auto& cm = registry.get_cluster(cid_large);
                            cm.is_loop = true;
                            cm.is_faulted = false;
                            cm.is_glissile = (cm.size >= 4 && cm.size <= 150);
                        } else if (cos_b > 0.40 && cos_b < 0.60) {
                            // 60-degree basal <a> + <a> -> third canonical <a> (b1 +/- b2 = b3)
                            if (eta_S > 2.5 || get_effective_temperature_K() >= 0.28 * props.Tm) {
                                double raw_dot = c1.burgers_vector.dot(c2.burgers_vector);
                                Vector3D b_res = (raw_dot > 0.0) ? (c1.burgers_vector - c2.burgers_vector)
                                                                 : (c1.burgers_vector + c2.burgers_vector);
                                Vector3D b_a3 = snap_to_canonical_hcp_a(b_res, a0);
                                std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                                registry.absorb_into_cluster(cid_large, ids_to_move);
                                registry.remove_cluster(cid_small);
                                auto& cm = registry.get_cluster(cid_large);
                                cm.burgers_vector = b_a3;
                                cm.is_loop = true;
                                cm.is_faulted = false;
                                cm.is_glissile = (cm.size >= 4 && cm.size <= 150);
                            } else {
                                c1.is_glissile = false;
                                c2.is_glissile = false;
                            }
                        }
                        continue;
                    }

                    // Mixed <a> + <c> reaction
                    if (eta_S > 3.0) {
                        Vector3D b_keep = registry.get_cluster(cid_large).burgers_vector;
                        bool fault_keep = registry.get_cluster(cid_large).is_faulted;
                        std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                        registry.absorb_into_cluster(cid_large, ids_to_move);
                        registry.remove_cluster(cid_small);
                        auto& cm = registry.get_cluster(cid_large);
                        cm.burgers_vector = b_keep;
                        cm.is_loop = true;
                        cm.is_faulted = fault_keep;
                        cm.is_glissile = (!fault_keep && std::abs(b_keep.z) <= 0.25 * c0 && cm.size >= 4 && cm.size <= 150);
                    } else {
                        c1.is_glissile = false;
                        c2.is_glissile = false;
                    }
                    continue;
                }

                // CATEGORY B: Opposite-Type HCP Loop Reactions (I-Loop + V-Loop)
                int32_t cid_I = (c1.type == DefectType::INTERSTITIAL) ? cid1 : cid2;
                int32_t cid_V = (c1.type == DefectType::VACANCY) ? cid1 : cid2;
                const auto& cI = registry.get_cluster(cid_I);
                const auto& cV = registry.get_cluster(cid_V);
                int SI = cI.size;
                int SV = cV.size;
                double rI = cI.radius;
                double rV = cV.radius;

                Vector3D bI_hat = cI.burgers_vector.normalized();
                double d_axial = sep.dot(bI_hat);
                double d_perp = (sep - (bI_hat * d_axial)).length();

                if (cos_b > 0.95 && d_perp <= 0.5 * (rI + rV)) {
                    int s_annih = std::min(SI, SV);
                    registry.shrink_cluster(cid_I, s_annih);
                    registry.shrink_cluster(cid_V, s_annih);
                } else if (cos_b <= 0.95 && eta_S >= 2.0) {
                    int s_annih = std::min(SI, SV);
                    registry.shrink_cluster(cid_I, s_annih);
                    registry.shrink_cluster(cid_V, s_annih);
                } else {
                    double denom = std::max(a0, rI + rV + a0);
                    double f_chord = std::clamp(1.0 - (d / denom), 0.02, 0.75);
                    int s_min = std::min(SI, SV);
                    int s_annih = std::min(s_min, std::max(1, static_cast<int>(std::floor(f_chord * s_min))));
                    registry.shrink_cluster(cid_I, s_annih);
                    registry.shrink_cluster(cid_V, s_annih);
                    if (registry.get_all_clusters().count(cid_I)) registry.get_cluster(cid_I).is_glissile = false;
                    if (registry.get_all_clusters().count(cid_V)) registry.get_cluster(cid_V).is_glissile = false;
                }
            }
        }
        return;
    }

    double b111_ref = 0.5 * std::sqrt(3.0) * a0;
    double b100_ref = a0;

    std::vector<int32_t> loop_cids;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size >= 4 && (c.is_loop || c.burgers_vector.length() > 0.1 * a0)) {
            loop_cids.push_back(cid);
        }
    }

    for (size_t i = 0; i < loop_cids.size(); ++i) {
        int32_t cid1 = loop_cids[i];
        if (!registry.get_all_clusters().count(cid1)) continue;

        for (size_t j = i + 1; j < loop_cids.size(); ++j) {
            int32_t cid2 = loop_cids[j];
            if (!registry.get_all_clusters().count(cid1) || !registry.get_all_clusters().count(cid2)) continue;

            auto& c1 = registry.get_cluster(cid1);
            auto& c2 = registry.get_cluster(cid2);
            if (c1.size < 4 || c2.size < 4) continue;
            if (!c1.is_glissile && !c2.is_glissile) continue;
            if (c1.burgers_vector.length() < 0.1 * a0 || c2.burgers_vector.length() < 0.1 * a0) continue;

            Vector3D sep = disp_fn ? disp_fn(c1.centroid, c2.centroid) : (c2.centroid - c1.centroid);
            double d = sep.length();
            if (d > (c1.radius + c2.radius + a0)) continue;

            double b1_len = c1.burgers_vector.length();
            double b2_len = c2.burgers_vector.length();
            bool is_111_1 = (std::abs(b1_len - b111_ref) < 0.065 * a0);
            bool is_100_1 = (std::abs(b1_len - b100_ref) < 0.065 * a0);
            bool is_111_2 = (std::abs(b2_len - b111_ref) < 0.065 * a0);
            bool is_100_2 = (std::abs(b2_len - b100_ref) < 0.065 * a0);

            Vector3D b1_hat = c1.burgers_vector.normalized();
            Vector3D b2_hat = c2.burgers_vector.normalized();
            double cos_b = std::abs(b1_hat.dot(b2_hat));

            int S1 = c1.size;
            int S2 = c2.size;
            double eta_S = static_cast<double>(std::max(S1, S2)) / static_cast<double>(std::max(1, std::min(S1, S2)));

            // =================================================================
            // CATEGORY A: Same-Type Loop Reactions (I + I or V + V)
            // =================================================================
            if (c1.type == c2.type) {
                int32_t cid_large = (S1 >= S2) ? cid1 : cid2;
                int32_t cid_small = (S1 >= S2) ? cid2 : cid1;

                // Case A1: Collinear Merge (|b1_hat . b2_hat| > 0.95)
                if (cos_b > 0.95) {
                    std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                    registry.absorb_into_cluster(cid_large, ids_to_move);
                    registry.remove_cluster(cid_small);
                    auto& c_merged = registry.get_cluster(cid_large);
                    c_merged.is_loop = true;
                    bool merged_111 = (std::abs(c_merged.burgers_vector.length() - b111_ref) < 0.065 * a0);
                    c_merged.is_glissile = merged_111 && (c_merged.size >= 4 && c_merged.size <= 150);
                    continue;
                }

                // Case A2 / A3 / A4: Two distinct 1/2<111> loops colliding
                if (is_111_1 && is_111_2) {
                    if (eta_S > 2.5) {
                        // Case A3: Asymmetric Loop Absorption (Large loop self-stress rotates small loop)
                        Vector3D b_keep = registry.get_cluster(cid_large).burgers_vector;
                        std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                        registry.absorb_into_cluster(cid_large, ids_to_move);
                        registry.remove_cluster(cid_small);
                        auto& c_merged = registry.get_cluster(cid_large);
                        c_merged.burgers_vector = b_keep;
                        c_merged.is_loop = true;
                        c_merged.is_glissile = (c_merged.size >= 4 && c_merged.size <= 150);
                    } else if ((S1 + S2) >= 12) {
                        // Case A2: Marian-Wirth-Perlado Exothermic Zipping -> Sessile a0<100>
                        double raw_dot = c1.burgers_vector.dot(c2.burgers_vector);
                        Vector3D b_comb = (raw_dot > 0.0) ? (c1.burgers_vector - c2.burgers_vector)
                                                          : (c1.burgers_vector + c2.burgers_vector);
                        Vector3D b_100 = snap_to_canonical_100(b_comb, a0);
                        std::vector<int32_t> ids_to_move = registry.get_cluster(cid_small).defect_ids;
                        registry.absorb_into_cluster(cid_large, ids_to_move);
                        registry.remove_cluster(cid_small);
                        auto& c_merged = registry.get_cluster(cid_large);
                        c_merged.burgers_vector = b_100;
                        c_merged.is_loop = true;
                        c_merged.is_glissile = false;
                    } else {
                        // Case A4: Sub-Critical Junction Pinning (S1 + S2 < 12)
                        c1.is_glissile = false;
                        c2.is_glissile = false;
                    }
                    continue;
                }

                // Case A5: Mixed 1/2<111> + a0<100> Reaction (0.48 < |b111_hat . b100_hat| < 0.68)
                if (((is_111_1 && is_100_2) || (is_100_1 && is_111_2)) && (cos_b > 0.48 && cos_b < 0.68)) {
                    int32_t cid_111 = is_111_1 ? cid1 : cid2;
                    int32_t cid_100 = is_100_1 ? cid1 : cid2;
                    int S_111 = registry.get_cluster(cid_111).size;
                    int S_100 = registry.get_cluster(cid_100).size;
                    double rho_ratio = static_cast<double>(S_111) / static_cast<double>(std::max(1, S_100));

                    if (rho_ratio < 0.5) {
                        // Dominant <100> absorbs <111> -> sessile a0<100>
                        Vector3D b_keep = registry.get_cluster(cid_100).burgers_vector;
                        std::vector<int32_t> ids_to_move = registry.get_cluster(cid_111).defect_ids;
                        registry.absorb_into_cluster(cid_100, ids_to_move);
                        registry.remove_cluster(cid_111);
                        auto& c_merged = registry.get_cluster(cid_100);
                        c_merged.burgers_vector = b_keep;
                        c_merged.is_loop = true;
                        c_merged.is_glissile = false;
                    } else if (rho_ratio > 2.0) {
                        // Dominant 1/2<111> untangles and converts <100> -> glissile 1/2<111>
                        Vector3D b_111 = registry.get_cluster(cid_111).burgers_vector;
                        Vector3D b_100 = registry.get_cluster(cid_100).burgers_vector;
                        double d_raw = b_111.dot(b_100);
                        Vector3D b_react = (d_raw > 0.0) ? (b_111 - b_100) : (b_111 + b_100);
                        Vector3D b_new_111 = snap_to_canonical_111(b_react, a0);
                        std::vector<int32_t> ids_to_move = registry.get_cluster(cid_100).defect_ids;
                        registry.absorb_into_cluster(cid_111, ids_to_move);
                        registry.remove_cluster(cid_100);
                        auto& c_merged = registry.get_cluster(cid_111);
                        c_merged.burgers_vector = b_new_111;
                        c_merged.is_loop = true;
                        c_merged.is_glissile = (c_merged.size >= 4 && c_merged.size <= 150);
                    } else {
                        // Comparable sizes (0.5 <= rho_ratio <= 2.0):
                        if (get_effective_temperature_K() >= 0.25 * props.Tm) {
                            // High-T pipe diffusion completes reorganization into sessile a0<100>
                            Vector3D b_keep = registry.get_cluster(cid_100).burgers_vector;
                            std::vector<int32_t> ids_to_move = registry.get_cluster(cid_111).defect_ids;
                            registry.absorb_into_cluster(cid_100, ids_to_move);
                            registry.remove_cluster(cid_111);
                            auto& c_merged = registry.get_cluster(cid_100);
                            c_merged.burgers_vector = b_keep;
                            c_merged.is_loop = true;
                            c_merged.is_glissile = false;
                        } else {
                            // Low-T sessile junction complex immobilizes the <111> loop
                            registry.get_cluster(cid_111).is_glissile = false;
                            registry.get_cluster(cid_100).is_glissile = false;
                        }
                    }
                    continue;
                }
            }
            // =================================================================
            // CATEGORY B: Opposite-Type Loop Reactions (I-Loop + V-Loop)
            // =================================================================
            else {
                int32_t cid_I = (c1.type == DefectType::INTERSTITIAL) ? cid1 : cid2;
                int32_t cid_V = (c1.type == DefectType::VACANCY) ? cid1 : cid2;
                const auto& cI = registry.get_cluster(cid_I);
                const auto& cV = registry.get_cluster(cid_V);
                int SI = cI.size;
                int SV = cV.size;
                double rI = cI.radius;
                double rV = cV.radius;

                Vector3D bI_hat = cI.burgers_vector.normalized();
                double d_axial = sep.dot(bI_hat);
                double d_perp = (sep - (bI_hat * d_axial)).length();

                if (cos_b > 0.95 && d_perp <= 0.5 * (rI + rV)) {
                    // Case B1: Collinear-Axis Overlapping Glide Cylinders -> Complete Mutual Annihilation
                    int s_annih = std::min(SI, SV);
                    registry.shrink_cluster(cid_I, s_annih);
                    registry.shrink_cluster(cid_V, s_annih);
                } else if (cos_b <= 0.95 && eta_S >= 2.0) {
                    // Case B2: Non-Collinear Large Size Disparity -> Pipe Diffusion Consumes Smaller Loop
                    int s_annih = std::min(SI, SV);
                    registry.shrink_cluster(cid_I, s_annih);
                    registry.shrink_cluster(cid_V, s_annih);
                } else {
                    // Case B3: Partial Chord Annihilation & Dipole Junction Pinning
                    double denom = std::max(a0, rI + rV + a0);
                    double f_chord = std::clamp(1.0 - (d / denom), 0.02, 0.75);
                    int s_min = std::min(SI, SV);
                    int s_annih = std::min(s_min, std::max(1, static_cast<int>(std::floor(f_chord * s_min))));
                    registry.shrink_cluster(cid_I, s_annih);
                    registry.shrink_cluster(cid_V, s_annih);
                    if (registry.get_all_clusters().count(cid_I)) {
                        registry.get_cluster(cid_I).is_glissile = false;
                    }
                    if (registry.get_all_clusters().count(cid_V)) {
                        registry.get_cluster(cid_V).is_glissile = false;
                    }
                }
            }
        }
    }
}

double TemporalEvolutionManager::eval_surface_escape_probability(
    double depth_A,
    double lambda_sink_A,
    double diff_length_A
) const {
    if (depth_A <= 0.0) return 1.0;
    if (diff_length_A <= 1e-12 || lambda_sink_A <= 1e-12) return 0.0;
    // Exact 1D reaction-diffusion inverse-Gaussian surface escape CDF over [0, dt]
    // Note: diff_length_A = sqrt(2 * D * dt), so sqrt(D * dt) = diff_length_A / sqrt(2).
    const double s_Ddt = diff_length_A * 0.70710678118654752440;
    const double a = depth_A / (2.0 * s_Ddt);
    if (lambda_sink_A >= 1.0e12) {
        return std::clamp(std::erfc(a), 0.0, 1.0);
    }
    const double b = s_Ddt / lambda_sink_A;
    const double two_ab = depth_A / lambda_sink_A;
    const double a2_b2 = a * a + b * b;
    const double exp_ab2 = (a2_b2 < 700.0) ? std::exp(-a2_b2) : 0.0;
    const double term2 = exp_ab2 * erfcx_safe_tm(a + b);
    double term1 = 0.0;
    if (a >= b) {
        term1 = exp_ab2 * erfcx_safe_tm(a - b);
    } else {
        const double exp_2ab = (two_ab < 700.0) ? std::exp(-two_ab) : 0.0;
        term1 = 2.0 * exp_2ab - exp_ab2 * erfcx_safe_tm(b - a);
    }
    return std::clamp(0.5 * (term1 + term2), 0.0, 1.0);
}

bool TemporalEvolutionManager::has_unobstructed_surface_path(
    const Vector3D& pos,
    const Vector3D& u_axis,
    double depth_A
) const {
    if (depth_A < 0.0) return false;
    if (!poly_topo || depth_A <= 1e-9) return true;
    RayCastResult ray = poly_topo->trace_ray_for_gb(pos, u_axis * -1.0, depth_A);
    return !ray.hit;
}

void TemporalEvolutionManager::record_surface_flux(
    PersistentDefectRegistry& registry,
    const Vector3D& pos,
    DefectType type,
    int count
) const {
    if (count <= 0) return;
    if (type == DefectType::INTERSTITIAL) {
        registry.add_surface_absorbed_interstitials(count);
        if (surface_field) {
            surface_field->deposit_atom_flux(
                pos,
                -static_cast<double>(count),
                get_atomic_volume_A3(),
                config.surface_splat_sigma_A,
                config.surface_funnel_radius_a0 * config.target_a0,
                config.surface_funnel_strength,
                config.target_a0
            );
        }
    } else {
        registry.add_surface_absorbed_vacancies(count);
        if (surface_field) {
            surface_field->deposit_atom_flux(pos, +static_cast<double>(count), get_atomic_volume_A3(), config.surface_splat_sigma_A);
        }
    }
}

void TemporalEvolutionManager::run_1d_loop_glide_and_sweep(
    PersistentDefectRegistry& registry,
    const std::vector<int32_t>& loop_cids,
    DefectType loop_type,
    double D_loop,
    double delta_t,
    double lambda_effective,
    double mean_dg
) {
    if (loop_cids.empty() || D_loop <= 0.0) return;
    auto disp_fn = boundary.get_displacement_fn();
    auto bc_fn = [&](const Vector3D& pos) { return boundary.apply_boundary(pos); };
    const Vector3D& u_axis = boundary.get_u_axis();
    DefectType opp_type = (loop_type == DefectType::INTERSTITIAL) ? DefectType::VACANCY : DefectType::INTERSTITIAL;

    for (int32_t cid : loop_cids) {
        if (!registry.get_all_clusters().count(cid)) continue;
        const auto& c = registry.get_cluster(cid);
        if (!c.is_loop || !c.is_glissile || c.size < 4 || c.burgers_vector.length() < 1e-3) continue;

        double D_eff = D_loop * std::pow(static_cast<double>(c.size), -0.65);
        double d_g_val = mean_dg;
        if (poly_topo) {
            PolyVoxel vox = poly_topo->get_voxel_at(c.centroid);
            if (vox.grain_id < poly_topo->num_grains()) {
                double d_gi = poly_topo->get_seed(vox.grain_id).d_g;
                if (d_gi > 1.0) d_g_val = d_gi;
            }
        }
        double chord_limit = (2.0 / 3.0) * d_g_val;
        double glide_dist = std::min({lambda_effective, chord_limit, std::sqrt(2.0 * D_eff * delta_t)});
        if (glide_dist < 0.25 * props.a0) continue;

        double sign = ((cid % 2) == 0) ? 1.0 : -1.0;
        Vector3D b_hat = c.burgers_vector.normalized() * sign;

        double u_c = boundary.get_depth_below_surface_A(c.centroid);
        double x_img = std::max(config.get_effective_image_capture_A(props), 2.0 * c.radius);
        if (config.enable_surface_sink) {
            if (u_c >= 0.0 && u_c <= x_img && has_unobstructed_surface_path(c.centroid, u_axis, u_c)) {
                // Elastic image force attracts glissile loops in top grain toward the free surface (u = h(v,w))
                if (b_hat.dot(u_axis) > 0.0) {
                    b_hat = b_hat * -1.0;
                }
            }
        } else if (boundary.get_depth_below_surface_A(c.centroid + b_hat * glide_dist) < 0.5 * props.a0) {
            b_hat = b_hat * -1.0; // Legacy front-wall reflection mode
        }

        double b_u = b_hat.dot(u_axis);
        double r_surf = (config.enable_surface_sink && u_c >= 0.0 && b_u < -1e-6) ? (u_c / (-b_u)) : 1.0e30;
        double ray_limit = std::min(glide_dist, r_surf);

        // GB Raycast Interception Check (evaluated strictly before reaching free surface)
        if (poly_topo) {
            RayCastResult ray = poly_topo->trace_ray_for_gb(c.centroid, b_hat, ray_limit);
            if (ray.hit) {
                bool is_sia_loop = (loop_type == DefectType::INTERSTITIAL);
                double eta_sink = gb_registry ? gb_registry->get_sink_efficiency_for_species(ray.patch_id, is_sia_loop, config.gb_sat_density_A2) : 1.0;
                double u_abs = (rand() % 10000) / 10000.0;
                if (u_abs < eta_sink && gb_registry && ray.patch_id != INVALID_PATCH_ID &&
                    ray.patch_id < static_cast<uint32_t>(gb_registry->num_patches())) {
                    int actual_size = 0;
                    for (int32_t did : c.defect_ids) {
                        if (did >= 0 && did < static_cast<int32_t>(registry.get_all_defects().size()) && registry.get_defect(did).active) {
                            actual_size++;
                        }
                    }
                    if (actual_size > 0) {
                        if (loop_type == DefectType::INTERSTITIAL) {
                            gb_registry->absorb_interstitial_to_patch(ray.patch_id, actual_size);
                        } else {
                            gb_registry->absorb_vacancy_to_patch(ray.patch_id, actual_size);
                        }
                        registry.delete_cluster_and_defects(cid);
                        continue;
                    }
                } else {
                    Vector3D pileup_pos = boundary.apply_boundary(c.centroid + b_hat * std::max(0.0, ray.r_hit - 0.5 * props.a0));
                    registry.translate_cluster(cid, pileup_pos - c.centroid, bc_fn);
                    registry.get_cluster(cid).is_glissile = false;
                    continue;
                }
            }
        }

        bool hits_surface = (config.enable_surface_sink && r_surf <= glide_dist);
        double step_dist = hits_surface ? r_surf : glide_dist;
        Vector3D glide_vec = b_hat * step_dist;

        if (step_dist > 1e-6) {
            Vector3D mid_pos = boundary.apply_boundary(c.centroid + glide_vec * 0.5);
            double cyl_radius = c.radius + props.a0;
            double search_r = std::sqrt(cyl_radius * cyl_radius + 0.25 * step_dist * step_dist);

            auto candidate_opps = registry.find_defects_in_sphere(mid_pos, search_r, opp_type, true, disp_fn);

            int max_capacity = c.size;
            int swept = 0;
            for (int32_t oid : candidate_opps) {
                if (swept >= max_capacity) break;
                const auto& od = registry.get_defect(oid);
                if (!od.active || od.cluster_id >= 0) continue;
                Vector3D rel = disp_fn ? disp_fn(c.centroid, od.pos) : (od.pos - c.centroid);
                double axial = rel.dot(b_hat);
                if (axial >= -0.5 * props.a0 && axial <= step_dist + 0.5 * props.a0) {
                    Vector3D perp = rel - (b_hat * axial);
                    if (perp.length() <= cyl_radius) {
                        registry.remove_defect(oid);
                        swept++;
                    }
                }
            }
            if (swept > 0) {
                registry.shrink_cluster(cid, swept);
            }
        }

        if (!registry.get_all_clusters().count(cid)) continue;

        if (hits_surface) {
            const auto& c_rem = registry.get_cluster(cid);
            Vector3D hit_pos = boundary.apply_boundary(c_rem.centroid + b_hat * r_surf);
            int actual_size = 0;
            for (int32_t did : c_rem.defect_ids) {
                if (did >= 0 && did < static_cast<int32_t>(registry.get_all_defects().size()) && registry.get_defect(did).active) {
                    actual_size++;
                }
            }
            if (actual_size > 0) {
                record_surface_flux(registry, hit_pos, loop_type, actual_size);
            }
            registry.delete_cluster_and_defects(cid);
            continue;
        }

        registry.translate_cluster(cid, glide_vec, bc_fn);
    }
}

void TemporalEvolutionManager::run_stage2_sia_sweep(PersistentDefectRegistry& registry, double delta_t) {
    // Stage 2 Thermal Void-to-Loop Collapse evaluation prior to transport & sweeping
    run_thermal_void_collapse(registry, delta_t);

    if (poly_topo && gb_registry) {
        std::cout << "[TEM START] V=" << (registry.count_active_vacancies() + gb_registry->get_total_absorbed_vacancies())
                  << " (reg " << registry.count_active_vacancies() << " abs " << gb_registry->get_total_absorbed_vacancies() << ")"
                  << " vs I=" << (registry.count_active_interstitials() + gb_registry->get_total_absorbed_interstitials())
                  << " (reg " << registry.count_active_interstitials() << " abs " << gb_registry->get_total_absorbed_interstitials() << ")" << std::endl;
    }
    double DI = get_D_interstitial();
    double DI_1D = get_D_interstitial_1D();
    if (DI <= 1.0e-30 && DI_1D <= 1.0e-30) return;

    double diff_length = (DI > 1.0e-30) ? std::sqrt(2.0 * DI * delta_t) : 0.0;
    double control_vol = resolve_control_volume_A3(registry);

    const double kB = 8.617333262e-5;
    double T = std::max(1.0, get_effective_temperature_K());

    double box_bound = 0.5 * std::min(boundary.get_Lx(), boundary.get_Ly());
    if (box_bound <= 0.0) box_bound = 100.0;

    // =========================================================================
    // STEP 1: Convective Mean-Field Analytical Rate Kinetics (Continuum SIA Pool)
    // =========================================================================
    const double Z_I = 1.20;
    const double alpha_bias = 1.20;

    double sum_static_sinks = 0.0;
    double sum_glissile_sinks = 0.0;
    std::vector<int32_t> glissile_sia_cids;
    std::vector<int32_t> glissile_vloop_cids;
    std::vector<int32_t> sessile_sia_cids;
    std::vector<int32_t> vac_sink_cids;
    std::vector<double> glissile_r_eff;

    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size <= 0) continue;
        if (c.type == DefectType::INTERSTITIAL) {
            bool is_gliss = c.is_glissile && (c.size >= 4) && (c.burgers_vector.length() > 1e-3);
            if (is_gliss) {
                double D_eff_1d = DI_1D * std::pow(static_cast<double>(c.size), -0.65);
                double glide_probe = (D_eff_1d > 1.0e-30) ? std::sqrt(2.0 * D_eff_1d * delta_t) : 0.0;
                double Pe = (DI > 1.0e-30 && glide_probe >= 0.25 * props.a0)
                          ? std::min(1.0e6, D_eff_1d / DI)
                          : 0.0;
                double r_eff = std::min(box_bound, c.radius * std::sqrt(1.0 + alpha_bias * Pe));
                double k_loop = Z_I * 4.0 * M_PI * r_eff / control_vol;
                sum_glissile_sinks += k_loop;
                glissile_sia_cids.push_back(cid);
                glissile_r_eff.push_back(r_eff);
            } else {
                double k_loop = Z_I * 4.0 * M_PI * c.radius / control_vol;
                sum_static_sinks += k_loop;
                sessile_sia_cids.push_back(cid);
            }
        } else if (c.type == DefectType::VACANCY) {
            if (c.is_sft) {
                // SFT sink strength: r_SFT = (sqrt(6)/8) * a0 * sqrt(S_V), with Z_I = 1.05
                double k_sft = Z_I * 4.0 * M_PI * c.radius / control_vol;
                sum_static_sinks += k_sft;
                vac_sink_cids.push_back(cid);
            } else if (c.is_loop) {
                if (c.is_glissile && c.size >= 4 && c.burgers_vector.length() > 1e-3) {
                    glissile_vloop_cids.push_back(cid);
                }
                double k_vloop = Z_I * 4.0 * M_PI * c.radius / control_vol;
                sum_static_sinks += k_vloop;
                vac_sink_cids.push_back(cid);
            } else if (c.size > 6) {
                double k_void = 4.0 * M_PI * c.radius / control_vol;
                sum_static_sinks += k_void;
                vac_sink_cids.push_back(cid);
            }
        }
    }

    double k_disl_sq = Z_I * 1.0e-6; // Background network dislocation sink strength (A^-2)
    double k_static_total_sq = sum_static_sinks + k_disl_sq;
    double k_sink_I_sq = k_static_total_sq + sum_glissile_sinks;

    double k_GB_sq = 0.0;
    double mean_dg = 50.0;
    if (poly_topo && gb_registry) {
        double sum_eta = 0.0;
        int n_p = gb_registry->num_patches();
        for (int p = 0; p < n_p; ++p) {
            sum_eta += gb_registry->get_sink_efficiency_for_species(p, true, config.gb_sat_density_A2);
        }
        double mean_eta = (n_p > 0) ? (sum_eta / n_p) : 1.0;

        double sum_dg = 0.0;
        int active_g = 0;
        for (const auto& s : poly_topo->get_seeds()) {
            if (s.is_active && s.d_g > 0.0) {
                sum_dg += s.d_g;
                active_g++;
            }
        }
        if (active_g > 0) mean_dg = sum_dg / active_g;

        const double C_GB = 24.0; // Brailsford & Bullough 1972
        const double Z_GB = 1.0;
        k_GB_sq = Z_GB * C_GB * mean_eta / (mean_dg * mean_dg);
        k_static_total_sq += k_GB_sq;
        k_sink_I_sq += k_GB_sq;
    }

    // Collect isolated free SIAs and Vacancies directly from O(1) compact monomer lists
    std::vector<int32_t> isolated_sias = registry.get_isolated_interstitial_ids();
    std::vector<int32_t> isolated_vs = registry.get_isolated_vacancy_ids();

    auto disp_fn = boundary.get_displacement_fn();
    auto bc_fn = [&](const Vector3D& pos) { return boundary.apply_boundary(pos); };

    if (!isolated_sias.empty() && DI > 1.0e-30) {
        double r_IV = 2.5 * props.a0;
        double k_IV_sq = 4.0 * M_PI * r_IV * static_cast<double>(isolated_vs.size()) / control_vol;
        double k_eff_I_sq = k_sink_I_sq + k_IV_sq;

        // Free-surface (u = 0) 3D reaction-diffusion absorption for shallow unobstructed SIAs
        if (config.enable_surface_sink) {
            const Vector3D& u_axis = boundary.get_u_axis();
            double lambda_s = 1.0 / std::sqrt(std::max(1.0e-12, k_eff_I_sq));
            std::vector<int32_t> remaining_sias;
            remaining_sias.reserve(isolated_sias.size());
            for (int32_t sia_id : isolated_sias) {
                const auto& sd = registry.get_defect(sia_id);
                if (!sd.active) continue;
                double depth_x = boundary.get_depth_below_surface_A(sd.pos);
                if (depth_x >= 0.0 && depth_x <= 6.0 * lambda_s &&
                    has_unobstructed_surface_path(sd.pos, u_axis, depth_x)) {
                    double p_surf = eval_surface_escape_probability(depth_x, lambda_s, diff_length);
                    double u_roll = (rand() % 10000) / 10000.0;
                    if (u_roll < p_surf) {
                        Vector3D spos = sd.pos;
                        registry.remove_defect(sia_id);
                        record_surface_flux(registry, spos, DefectType::INTERSTITIAL, 1);
                        continue;
                    }
                }
                remaining_sias.push_back(sia_id);
            }
            isolated_sias = std::move(remaining_sias);
        }

        double exponent = -k_eff_I_sq * DI * delta_t;
        double f_drained = (exponent < -50.0) ? 1.0 : (1.0 - std::exp(exponent));
        f_drained = std::clamp(f_drained, 0.0, 1.0);

        int total_drained_sia = static_cast<int>(std::round(isolated_sias.size() * f_drained));
        total_drained_sia = std::clamp(total_drained_sia, 0, static_cast<int>(isolated_sias.size()));

        double p_rec = (k_eff_I_sq > 1e-14) ? (k_IV_sq / k_eff_I_sq) : 0.0;
        int n_rec_target = static_cast<int>(std::round(total_drained_sia * p_rec));
        n_rec_target = std::clamp(n_rec_target, 0, total_drained_sia);

        std::vector<int32_t> sias_for_sinks;
        int sia_idx = 0;

        for (; sia_idx < n_rec_target; ++sia_idx) {
            int32_t sia_id = isolated_sias[sia_idx];
            if (!registry.get_defect(sia_id).active) continue;

            int32_t nearest_v = registry.find_nearest_defect(
                registry.get_defect(sia_id).pos,
                std::min(diff_length, 10.0 * props.a0),
                DefectType::VACANCY,
                disp_fn
            );

            if (nearest_v >= 0 && registry.get_defect(nearest_v).cluster_id < 0) {
                registry.remove_defect(nearest_v);
                registry.remove_defect(sia_id);
            } else {
                sias_for_sinks.push_back(sia_id);
            }
        }

        for (; sia_idx < total_drained_sia; ++sia_idx) {
            int32_t sia_id = isolated_sias[sia_idx];
            if (registry.get_defect(sia_id).active) {
                sias_for_sinks.push_back(sia_id);
            }
        }

        if (!sias_for_sinks.empty()) {
            // Drain to GB sinks
            double gb_ratio = (k_sink_I_sq > 1e-12) ? (k_GB_sq / k_sink_I_sq) : 0.0;
            int n_to_gb = static_cast<int>(std::round(sias_for_sinks.size() * gb_ratio));
            n_to_gb = std::clamp(n_to_gb, 0, static_cast<int>(sias_for_sinks.size()));

            std::vector<int32_t> sias_for_crystal_sinks;
            for (size_t idx = 0; idx < sias_for_sinks.size(); ++idx) {
                int32_t sia_id = sias_for_sinks[idx];
                if (!registry.get_defect(sia_id).active) continue;

                if (static_cast<int>(idx) < n_to_gb && poly_topo && gb_registry) {
                    Vector3D pos = registry.get_defect(sia_id).pos;
                    PolyVoxel vox = poly_topo->get_voxel_at(pos);
                    uint32_t pid = vox.patch_id;
                    if (pid == INVALID_PATCH_ID) {
                        NearestGBQueryResult ngb = poly_topo->get_distance_to_nearest_gb(pos);
                        if (ngb.found && ngb.patch_id != INVALID_PATCH_ID) {
                            pid = ngb.patch_id;
                        }
                    }
                    if (pid != INVALID_PATCH_ID && pid < static_cast<uint32_t>(gb_registry->num_patches())) {
                        gb_registry->absorb_interstitial_to_patch(pid, 1);
                        registry.remove_defect(sia_id);
                        continue;
                    }
                }
                sias_for_crystal_sinks.push_back(sia_id);
            }

            // Denuded Zone sweeping near boundaries
            if (poly_topo && gb_registry) {
                std::vector<int32_t> dz_survivors;
                for (int32_t sia_id : sias_for_crystal_sinks) {
                    if (!registry.get_defect(sia_id).active) continue;
                    Vector3D pos = registry.get_defect(sia_id).pos;
                    PolyVoxel vox = poly_topo->get_voxel_at(pos);
                    if (vox.is_gb_voxel && vox.patch_id != INVALID_PATCH_ID &&
                        vox.patch_id < static_cast<uint32_t>(gb_registry->num_patches())) {
                        gb_registry->absorb_interstitial_to_patch(vox.patch_id, 1);
                        registry.remove_defect(sia_id);
                    } else {
                        dz_survivors.push_back(sia_id);
                    }
                }
                sias_for_crystal_sinks = std::move(dz_survivors);
            }

            sias_for_sinks = std::move(sias_for_crystal_sinks);

            double glissile_ratio = (k_sink_I_sq > 1e-12) ? (sum_glissile_sinks / k_sink_I_sq) : 0.0;
            int n_glissile = static_cast<int>(std::round(sias_for_sinks.size() * glissile_ratio));
            n_glissile = std::clamp(n_glissile, 0, static_cast<int>(sias_for_sinks.size()));

            std::vector<int> loop_growth(glissile_sia_cids.size(), 0);
            if (!glissile_sia_cids.empty() && n_glissile > 0) {
                double total_weight = 0.0;
                for (double w : glissile_r_eff) total_weight += w;

                if (total_weight > 1e-12) {
                    struct RemItem {
                        size_t idx;
                        double rem;
                    };
                    std::vector<RemItem> rems(glissile_sia_cids.size());
                    int sum_base = 0;
                    for (size_t j = 0; j < glissile_sia_cids.size(); ++j) {
                        double quota = n_glissile * (glissile_r_eff[j] / total_weight);
                        int base = static_cast<int>(std::floor(quota));
                        loop_growth[j] = base;
                        sum_base += base;
                        rems[j] = {j, quota - base};
                    }
                    int shortfall = n_glissile - sum_base;
                    std::sort(rems.begin(), rems.end(), [](const RemItem& a, const RemItem& b) {
                        return a.rem > b.rem;
                    });
                    for (int k = 0; k < shortfall && k < static_cast<int>(rems.size()); ++k) {
                        loop_growth[rems[k].idx]++;
                    }
                } else {
                    int per_loop = n_glissile / glissile_sia_cids.size();
                    int rem = n_glissile % glissile_sia_cids.size();
                    for (size_t j = 0; j < glissile_sia_cids.size(); ++j) {
                        loop_growth[j] = per_loop + (j < static_cast<size_t>(rem) ? 1 : 0);
                    }
                }
            }

            size_t sia_ptr = 0;
            for (size_t j = 0; j < glissile_sia_cids.size(); ++j) {
                int to_add = loop_growth[j];
                if (to_add <= 0) continue;
                int32_t cid = glissile_sia_cids[j];
                std::vector<int32_t> batch;
                for (int k = 0; k < to_add && sia_ptr < sias_for_sinks.size(); ++k) {
                    batch.push_back(sias_for_sinks[sia_ptr++]);
                }
                if (!batch.empty() && registry.get_all_clusters().count(cid)) {
                    registry.absorb_into_cluster(cid, batch);
                }
            }

            // Remaining SIAs go to static sinks (sessile SIA loops grow; V-loops and voids shrink by 1; or recombine with nearest V)
            while (sia_ptr < sias_for_sinks.size()) {
                int32_t sia_id = sias_for_sinks[sia_ptr++];
                if (!registry.get_defect(sia_id).active) continue;

                if (!sessile_sia_cids.empty()) {
                    int32_t target_cid = sessile_sia_cids[sia_ptr % sessile_sia_cids.size()];
                    if (registry.get_all_clusters().count(target_cid)) {
                        registry.absorb_into_cluster(target_cid, {sia_id});
                        continue;
                    }
                }
                if (!vac_sink_cids.empty()) {
                    int32_t target_vcid = vac_sink_cids[sia_ptr % vac_sink_cids.size()];
                    if (registry.get_all_clusters().count(target_vcid) && registry.get_cluster(target_vcid).size > 0) {
                        registry.shrink_cluster(target_vcid, 1);
                        registry.remove_defect(sia_id);
                        continue;
                    }
                }
                // Fallback: recombine with nearest isolated vacancy in domain if available
                int32_t fallback_v = registry.find_nearest_defect(
                    registry.get_defect(sia_id).pos,
                    1000.0 * props.a0,
                    DefectType::VACANCY,
                    disp_fn
                );
                if (fallback_v >= 0 && registry.get_defect(fallback_v).cluster_id < 0) {
                    registry.remove_defect(fallback_v);
                    registry.remove_defect(sia_id);
                }
            }
        }
    }

    if (poly_topo && gb_registry) {
        std::cout << "[TEM AFTER STEP 1] V=" << (registry.count_active_vacancies() + gb_registry->get_total_absorbed_vacancies())
                  << " (reg " << registry.count_active_vacancies() << " abs " << gb_registry->get_total_absorbed_vacancies() << ")"
                  << " vs I=" << (registry.count_active_interstitials() + gb_registry->get_total_absorbed_interstitials())
                  << " (reg " << registry.count_active_interstitials() << " abs " << gb_registry->get_total_absorbed_interstitials() << ")" << std::endl;
    }
    // =========================================================================
    // STEP 2: Exclusive 1D Glissile Loop Glide & Mirror-Symmetric Sweeping
    // =========================================================================
    double rho_disl = 1.0e-6; // Background network dislocation density (A^-2)
    double sum_cluster_intercept = 0.0;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size > 0) {
            sum_cluster_intercept += 2.0 * std::max(props.a0, c.radius);
        }
    }
    double n_s_cluster = sum_cluster_intercept / control_vol;
    double rho_eff_obstacles = rho_disl + n_s_cluster;
    double lambda_mfp = 1.0 / std::sqrt(std::max(1e-12, rho_eff_obstacles));
    double lambda_effective = std::min(lambda_mfp, box_bound);

    // 2A: Glissile Interstitial Loops sweep isolated VACANCIES
    if (DI_1D > 1.0e-30) {
        run_1d_loop_glide_and_sweep(
            registry, glissile_sia_cids, DefectType::INTERSTITIAL, DI_1D, delta_t, lambda_effective, mean_dg
        );
    }

    // 2B: Mirror-Symmetric Glissile Vacancy Loops sweep isolated INTERSTITIALS
    double exp_vloop = -Em_I_1D / (kB * T);
    double DV_loop_1D = (DI_1D > 1.0e-30 && exp_vloop > -70.0) ? (DI_1D * std::exp(exp_vloop)) : 0.0;
    if (DV_loop_1D > 1.0e-30) {
        run_1d_loop_glide_and_sweep(
            registry, glissile_vloop_cids, DefectType::VACANCY, DV_loop_1D, delta_t, lambda_effective, mean_dg
        );
    }

    if (poly_topo && gb_registry) {
        std::cout << "[TEM AFTER STEP 2] V=" << (registry.count_active_vacancies() + gb_registry->get_total_absorbed_vacancies())
                  << " (reg " << registry.count_active_vacancies() << " abs " << gb_registry->get_total_absorbed_vacancies() << ")"
                  << " vs I=" << (registry.count_active_interstitials() + gb_registry->get_total_absorbed_interstitials())
                  << " (reg " << registry.count_active_interstitials() << " abs " << gb_registry->get_total_absorbed_interstitials() << ")" << std::endl;
    }
    // =========================================================================
    // STEP 3: Crystallographic Dislocation Reaction Network & State Arbitration
    // =========================================================================
    run_dislocation_reactions(registry);

    // Phase 3 Step 3: GB Facet 2D Homogenization & Bai Thermally-Activated Emission
    if (poly_topo && gb_registry) {
        double D_GB = DI * 1.0e4; // Ultra-fast GB diffusion D_GB >> D_bulk
        if (D_GB > 1.0e-30) {
            gb_registry->homogenize_facets(D_GB, delta_t, config.gb_patch_size_A);
        }

        auto emitted_loops = gb_registry->emit_loops_bai(
            get_effective_temperature_K(), delta_t, *poly_topo, props.a0, nu0, props.type
        );
        for (const auto& el : emitted_loops) {
            if (el.size < 4) continue;
            std::vector<int32_t> loop_dids;
            for (int k = 0; k < el.size; ++k) {
                Vector3D jpos = el.pos + Vector3D{
                    ((rand() % 100) / 100.0 - 0.5) * 0.5 * props.a0,
                    ((rand() % 100) / 100.0 - 0.5) * 0.5 * props.a0,
                    ((rand() % 100) / 100.0 - 0.5) * 0.5 * props.a0
                };
                int32_t did = registry.add_defect(DefectType::INTERSTITIAL, boundary.apply_boundary(jpos), 0.0);
                loop_dids.push_back(did);
            }
            int32_t new_cid = registry.create_cluster(DefectType::INTERSTITIAL, loop_dids);
            if (new_cid >= 0) {
                auto& clus = registry.get_cluster(new_cid);
                clus.is_loop = true;
                clus.is_glissile = true;
                clus.burgers_vector = el.burgers;
                registry.recompute_cluster_geometry(new_cid);
            }
        }
    }

    // Periodic cluster analysis on remaining defects (preserving loop states)
    registry.perform_cluster_analysis(config.get_effective_cluster_connect_A(props));
}

double TemporalEvolutionManager::compute_vacancy_emission_rate(const PersistentCluster& c) const {
    if (c.type != DefectType::VACANCY || c.size < 2) return 0.0;
    double DV = get_D_vacancy();
    if (DV <= 1.0e-30) return 0.0;

    const double kB = 8.617333262e-5; // eV / K
    double T = std::max(1.0, get_effective_temperature_K());
    double a0 = props.a0;
    double omega = get_atomic_volume_A3();
    double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.28;
    double SV = static_cast<double>(c.size);

    double R_eff = 0.0;
    double Eb_V = Ef_V;
    const double Z_V = 1.00;

    if (c.is_sft && c.size >= 6) {
        // FCC Stacking Fault Tetrahedron (ZSW derivative dE_SFT / dS_V)
        double mu_shear = 0.26 * (E_coh / omega);
        const double nu_fcc = 0.33;
        double b_sr = (std::sqrt(2.0) / 6.0) * a0;
        double sfe_mJ_m2 = config.get_effective_sfe_mJ_m2(props.Z);
        double gamma_sfe = sfe_mJ_m2 * 6.241509e-5; // eV / A^2
        double L = a0 * std::sqrt(SV / 2.0);
        double dE_dS = (a0 * a0 / (4.0 * std::max(1e-6, L))) *
                       ((6.0 * mu_shear * b_sr * b_sr) / (4.0 * M_PI * (1.0 - nu_fcc))) *
                       (std::log(std::max(1.0, L / b_sr)) + 1.40)
                       + 0.5 * std::sqrt(3.0) * a0 * a0 * gamma_sfe;
        Eb_V = std::max(0.0, Ef_V - dE_dS);
        R_eff = std::max(0.5 * a0, (std::sqrt(6.0) / 8.0) * a0 * std::sqrt(SV));
    } else if (c.is_loop && c.size >= 4) {
        // Prismatic / Faulted Vacancy Dislocation Loop (Silcox-Whelan line tension + stacking fault driving force)
        double b_mag = c.burgers_vector.length();
        if (b_mag < 0.1 * a0) {
            if (props.type == LatticeType::FCC || props.type == LatticeType::DIAMOND) {
                b_mag = c.is_faulted ? (a0 / std::sqrt(3.0)) : (a0 / std::sqrt(2.0));
            } else if (props.type == LatticeType::HCP) {
                double c0 = (props.c0 > 0.0) ? props.c0 : (1.633 * a0);
                b_mag = c.is_faulted ? std::sqrt((a0 * a0) / 3.0 + 0.25 * c0 * c0) : a0;
            } else {
                b_mag = 0.5 * std::sqrt(3.0) * a0;
            }
        }
        double R_L = std::max(0.5 * MaterialDatabase::get_effective_length_scale_A(props), std::sqrt((SV * omega) / (M_PI * b_mag)));
        double mu_shear = MaterialDatabase::get_shear_modulus_eV_A3(props);
        double nu_val = MaterialDatabase::get_poisson_ratio(props);
        const double E_core = 0.5;

        double aniso = 1.0;
        if (props.type == LatticeType::BCC && std::abs(props.Tm - 1811.0) < 25.0 &&
            std::abs(a0 - 2.866) < 0.05 && std::abs(b_mag - a0) < 0.065 * a0) {
            aniso = 0.76; // alpha-Fe <100> core softening (Dudarev et al. PRL 2008)
        }

        double dE_el_dS = aniso * (omega / (2.0 * M_PI * b_mag * R_L)) *
                          ((mu_shear * b_mag * b_mag) / (2.0 * (1.0 - nu_val))) *
                          (std::log(std::max(1.5, 4.0 * R_L / b_mag)) + E_core);
        double dE_sf_dS = 0.0;
        if (c.is_faulted) {
            double sfe_mJ_m2 = config.get_effective_sfe_mJ_m2(props.Z);
            double gamma_sfe = sfe_mJ_m2 * 6.241509e-5; // eV / A^2
            dE_sf_dS = (gamma_sfe * omega) / b_mag;
        }
        Eb_V = std::max(0.0, Ef_V - (dE_el_dS + dE_sf_dS));
        R_eff = R_L;
    } else if (c.size <= 6) {
        // Small sub-critical 3D vacancy clusters (2 <= S_V <= 6): capillary binding law
        const double cap_denom = std::pow(2.0, 2.0 / 3.0) - 1.0;
        double S_23 = std::pow(SV, 2.0 / 3.0);
        double Sm1_23 = std::pow(SV - 1.0, 2.0 / 3.0);
        Eb_V = std::max(0.0, Ef_V * (1.0 - (S_23 - Sm1_23) / cap_denom));
        R_eff = std::max(0.5 * a0, std::cbrt((3.0 * SV * omega) / (4.0 * M_PI)));
    } else {
        // 3D Spherical Void (S_V > 6): Gibbs-Thomson capillarity dE_void / dS_V = 2 * gamma_s * omega / R_v
        double gamma_s = MaterialDatabase::get_surface_energy_eV_A2(props);
        double R_v = std::max(0.5 * MaterialDatabase::get_effective_length_scale_A(props), std::cbrt((3.0 * SV * omega) / (4.0 * M_PI)));
        double dE_void_dS = (2.0 * gamma_s * omega) / R_v;
        Eb_V = std::max(0.0, Ef_V - dE_void_dS);
        R_eff = R_v;
    }

    // Pressure-modified Gibbs-Thomson stabilization for He-pressurized bubbles (Eb_V += P_He * Omega)
    // For lenticular GB bubbles, larger curvature radius R_curv = R_v / f_v(psi)^(1/3) also lowers capillary driving force!
    // Leaves empty spherical cavities (he_atoms == 0 && !is_gb_bubble) bit-identical!
    if (!c.is_sft && !c.is_loop && c.is_gb_bubble) {
        double gamma_s_gb = config.get_effective_he_params(props).he_gamma_s_eV_A2;
        double cos_psi = std::clamp(std::cos(c.gb_dihedral_rad), -0.85, 0.85);
        double fv = std::max(0.02, 1.0 - 1.5 * cos_psi + 0.5 * cos_psi * cos_psi * cos_psi);
        double R_curv = R_eff / std::cbrt(fv);
        double dE_lens = (2.0 * gamma_s_gb * omega) / std::max(1.0, R_curv);
        Eb_V = std::max(0.0, Ef_V - dE_lens);
    }
    if (!c.is_sft && !c.is_loop && c.he_atoms > 0) {
        const HeliumMaterialParams hp = config.get_effective_he_params(props);
        auto eos = HeliumKineticsManager::compute_he_eos(
            c.size, c.he_atoms, T, omega, hp.he_esol_eV, hp.he_em_eV, hp.he_d0_A2_s, hp.get_curv_eV(), hp.he_s0_ostwald
        );
        Eb_V += eos.P_eV_A3 * omega;
    }

    double exp_arg = -Eb_V / (kB * T);
    if (exp_arg < -70.0) return 0.0;
    // Detailed-balance Rate Theory emission rate: K_emit = Z_V * (4*pi*R_eff*D_V / omega) * exp(-Eb_V / kB*T)
    return Z_V * (4.0 * M_PI * R_eff * DV / omega) * std::exp(exp_arg);
}

double TemporalEvolutionManager::compute_sia_loop_thermal_climb_rate(const PersistentCluster& c) const {
    if (c.type != DefectType::INTERSTITIAL || c.size < 1) return 0.0;
    double DV = get_D_vacancy();
    if (DV <= 1.0e-30) return 0.0;

    const double kB = 8.617333262e-5; // eV / K
    double T = std::max(1.0, get_effective_temperature_K());
    double ef_arg = -Ef_V / (kB * T);
    if (ef_arg < -70.0) return 0.0;

    double a0 = props.a0;
    double omega = get_atomic_volume_A3();
    double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.28;
    double SI = static_cast<double>(c.size);
    const double Z_V = 1.00;

    double R_eff = 0.5 * a0;
    double dE_drive = Ef_V;

    if (c.size >= 4) {
        double b_mag = c.burgers_vector.length();
        if (b_mag < 0.1 * a0) {
            if (props.type == LatticeType::FCC || props.type == LatticeType::DIAMOND) {
                b_mag = c.is_faulted ? (a0 / std::sqrt(3.0)) : (a0 / std::sqrt(2.0));
            } else if (props.type == LatticeType::HCP) {
                double c0 = (props.c0 > 0.0) ? props.c0 : (1.633 * a0);
                b_mag = c.is_faulted ? std::sqrt((a0 * a0) / 3.0 + 0.25 * c0 * c0) : a0;
            } else {
                b_mag = 0.5 * std::sqrt(3.0) * a0;
            }
        }
        double R_L = std::max(0.5 * MaterialDatabase::get_effective_length_scale_A(props), std::sqrt((SI * omega) / (M_PI * b_mag)));
        double mu_shear = MaterialDatabase::get_shear_modulus_eV_A3(props);
        double nu_val = MaterialDatabase::get_poisson_ratio(props);
        const double E_core = 0.5;

        double aniso = 1.0;
        if (props.type == LatticeType::BCC && std::abs(props.Tm - 1811.0) < 25.0 &&
            std::abs(a0 - 2.866) < 0.05 && std::abs(b_mag - a0) < 0.065 * a0) {
            aniso = 0.76; // alpha-Fe <100> core softening (Dudarev et al. PRL 2008)
        }

        double dE_el_dS = aniso * (omega / (2.0 * M_PI * b_mag * R_L)) *
                          ((mu_shear * b_mag * b_mag) / (2.0 * (1.0 - nu_val))) *
                          (std::log(std::max(1.5, 4.0 * R_L / b_mag)) + E_core);
        double dE_sf_dS = 0.0;
        if (c.is_faulted) {
            double sfe_mJ_m2 = config.get_effective_sfe_mJ_m2(props.Z);
            double gamma_sfe = sfe_mJ_m2 * 6.241509e-5; // eV / A^2
            dE_sf_dS = (gamma_sfe * omega) / b_mag;
        }
        dE_drive = std::max(0.0, dE_el_dS + dE_sf_dS);
        R_eff = R_L;
    } else if (c.size >= 2) {
        R_eff = std::max(0.5 * a0, std::cbrt((3.0 * SI * omega) / (4.0 * M_PI)));
        dE_drive = 0.5 * Ef_V;
    }

    double drive_arg = -dE_drive / (kB * T);
    double drive_factor = (drive_arg < -50.0) ? 1.0 : std::max(0.0, 1.0 - std::exp(drive_arg));
    // Self-diffusion thermal climb: K_climb^eq = Z_V * (4*pi*R_eff*D_V/omega) * exp(-Ef_V/kBT) * [1 - exp(-dE_drive/kBT)]
    return Z_V * (4.0 * M_PI * R_eff * DV / omega) * std::exp(ef_arg) * drive_factor;
}

void TemporalEvolutionManager::run_thermal_equilibrium_sia_climb(PersistentDefectRegistry& registry, double delta_t) {
    // Requires a physical thermal vacancy reservoir (free surface or grain boundaries) to preserve exact lattice mass balance
    bool has_surf_res = config.enable_surface_sink;
    bool has_gb_res = (poly_topo != nullptr && gb_registry != nullptr);
    if (!has_surf_res && !has_gb_res) return;

    double DV = get_D_vacancy();
    if (DV <= 1.0e-30 || delta_t <= 0.0) return;

    const double kB = 8.617333262e-5;
    double T = std::max(1.0, get_effective_temperature_K());
    double ef_arg = -Ef_V / (kB * T);
    if (ef_arg < -70.0) return;

    double v_diff_length = std::sqrt(2.0 * DV * delta_t);
    if (v_diff_length <= 1.0e-6) return;

    double a0 = props.a0;
    double omega = get_atomic_volume_A3();
    double control_vol = resolve_control_volume_A3(registry);
    const double Z_V = 1.00;
    double C_V_eq = (1.0 / omega) * std::exp(ef_arg);

    // Compute competing bulk sink strength (for screened reservoir Green's function) and
    // post-Step-3C quasi-steady matrix vacancy supersaturation C_V_post vs C_V^eq(T).
    // When surviving bulk voids or free vacancies already maintain C_V_post >= C_V^eq(T),
    // Fick's law drives vacancies OUTWARD to the surface/GB rather than inward into bulk SIA loops,
    // preventing phantom surface vacancy pumping during the 0.50-0.60 Tm swelling window.
    if (registry.get_cluster_summary().int_clusters == 0) return;

    double k_all_sinks_sq = Z_V * 1.0e-6;
    double sum_emit_post = 0.0;
    std::vector<int32_t> sia_cids;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size <= 0) continue;
        double r_cap = std::max(0.5 * a0, c.radius);
        if (c.type == DefectType::INTERSTITIAL) {
            k_all_sinks_sq += Z_V * 4.0 * M_PI * r_cap / control_vol;
            if (c.size >= 2) sia_cids.push_back(cid);
        } else if (c.type == DefectType::VACANCY) {
            if (c.size > 6 || c.is_loop || c.is_sft) {
                k_all_sinks_sq += Z_V * 4.0 * M_PI * r_cap / control_vol;
            }
            if (c.size >= 2) {
                double ke = compute_vacancy_emission_rate(c);
                if (ke > 0.0) {
                    sum_emit_post += std::min(ke, static_cast<double>(c.size) / delta_t);
                }
            }
        }
    }
    if (sia_cids.empty()) return;

    const int iso_v_post = registry.get_isolated_vacancy_count();
    const int iso_i_post = registry.get_isolated_interstitial_count();
    double r_iv_eff = config.get_effective_iv_recomb_radius_A(props);
    double k_iv_post = 4.0 * M_PI * r_iv_eff * static_cast<double>(iso_i_post) / control_vol;
    double k_iv_v_post = 4.0 * M_PI * r_iv_eff * static_cast<double>(iso_v_post) / control_vol;
    k_all_sinks_sq += k_iv_post + k_iv_v_post;

    double k_tot_for_cv = k_all_sinks_sq - k_iv_v_post;
    if (has_surf_res) {
        double d_kin = std::max(20.0, control_vol / std::max(1.0, boundary.get_control_area_A2()));
        k_tot_for_cv += (M_PI * M_PI) / (4.0 * d_kin * d_kin);
    }
    if (has_gb_res) {
        double sum_eta_v = 0.0;
        int n_p = gb_registry->num_patches();
        for (int p = 0; p < n_p; ++p) {
            sum_eta_v += gb_registry->get_sink_efficiency_for_species(p, false, config.gb_sat_density_A2);
        }
        double mean_eta_v = (n_p > 0) ? (sum_eta_v / n_p) : 1.0;
        double sum_dg = 0.0;
        int active_g = 0;
        for (const auto& s : poly_topo->get_seeds()) {
            if (s.is_active && s.d_g > 0.0) { sum_dg += s.d_g; active_g++; }
        }
        double mean_dg = (active_g > 0) ? (sum_dg / active_g) : 50.0;
        k_tot_for_cv += 24.0 * mean_eta_v / (mean_dg * mean_dg);
    }

    double x_drain_post = DV * k_tot_for_cv * delta_t;
    double f_pulse_post = (x_drain_post > 50.0) ? 1.0 : (1.0 - std::exp(-x_drain_post));
    double supply_post = (static_cast<double>(iso_v_post) * f_pulse_post) / delta_t + sum_emit_post;
    double C_V_post = supply_post / (control_vol * DV * std::max(1.0e-12, k_tot_for_cv));
    double chem_drive = std::clamp(1.0 - C_V_post / std::max(1.0e-30, C_V_eq), 0.0, 1.0);
    if (chem_drive <= 1.0e-6) return;

    static thread_local std::mt19937 tl_rng(7919u);
    std::uniform_real_distribution<double> u_dist(0.0, 1.0);
    const Vector3D& u_axis = boundary.get_u_axis();

    for (int32_t lcid : sia_cids) {
        if (!registry.get_all_clusters().count(lcid)) continue;
        PersistentCluster sim_c = registry.get_cluster(lcid);
        if (sim_c.size < 2) continue;

        // Locate nearest physical thermal vacancy reservoir (free surface vs. nearest GB patch)
        double best_dist = 1.0e30;
        bool use_surface = false;
        uint32_t best_gb_patch = INVALID_PATCH_ID;

        if (has_surf_res) {
            double depth_x = std::max(0.0, boundary.get_depth_below_surface_A(sim_c.centroid));
            if (has_unobstructed_surface_path(sim_c.centroid, u_axis, depth_x)) {
                best_dist = depth_x;
                use_surface = true;
            }
        }
        if (has_gb_res) {
            NearestGBQueryResult ngb = poly_topo->get_distance_to_nearest_gb(sim_c.centroid);
            if (ngb.found && ngb.patch_id != INVALID_PATCH_ID &&
                ngb.patch_id < static_cast<uint32_t>(gb_registry->num_patches())) {
                if (ngb.d_offset_A < best_dist) {
                    best_dist = ngb.d_offset_A;
                    use_surface = false;
                    best_gb_patch = ngb.patch_id;
                }
            }
        }
        if (!use_surface && best_gb_patch == INVALID_PATCH_ID) continue;

        // Screened 1D reservoir-to-loop Green's function (attenuation by intervening sinks + diffusive reach)
        double k_self_j = Z_V * 4.0 * M_PI * std::max(0.5 * a0, sim_c.radius) / control_vol;
        double k_scr_j_sq = std::max(Z_V * 1.0e-6, k_all_sinks_sq - k_self_j);
        double lambda_scr_j = 1.0 / std::sqrt(k_scr_j_sq);
        double reach_factor = eval_surface_escape_probability(best_dist, lambda_scr_j, v_diff_length) * chem_drive;
        if (reach_factor <= 1.0e-9) continue;

        double t_rem = delta_t;
        int n_climb_total = 0;
        while (t_rem > 1.0e-18 && sim_c.size >= 1) {
            double K_climb = compute_sia_loop_thermal_climb_rate(sim_c) * reach_factor;
            if (K_climb <= 1.0e-30) break;

            double expected = K_climb * t_rem;
            if (expected <= 1.0) {
                double p_shrink = 1.0 - std::exp(-expected);
                if (u_dist(tl_rng) < p_shrink) {
                    n_climb_total += 1;
                    sim_c.size -= 1;
                }
                break;
            } else {
                int ds = std::max(1, static_cast<int>(std::floor(std::min(0.20 * sim_c.size, expected))));
                ds = std::min(ds, static_cast<int>(sim_c.size));
                double dt_used = static_cast<double>(ds) / K_climb;
                n_climb_total += ds;
                sim_c.size -= ds;
                t_rem -= dt_used;
                if (sim_c.size < 4) {
                    sim_c.is_loop = false;
                    sim_c.is_faulted = false;
                    sim_c.is_glissile = false;
                }
            }
        }

        if (n_climb_total > 0) {
            int actual_cap = registry.get_cluster(lcid).size;
            int n_apply = std::min(n_climb_total, actual_cap);
            if (n_apply > 0) {
                Vector3D climb_pos = sim_c.centroid;
                registry.shrink_cluster(lcid, n_apply);
                if (use_surface) {
                    // Emitting n_apply thermal vacancies from the free surface transports n_apply loop atoms to the surface
                    record_surface_flux(registry, climb_pos, DefectType::INTERSTITIAL, n_apply);
                } else {
                    // Emitting n_apply thermal vacancies from the GB patch deposits n_apply loop atoms onto that GB patch
                    gb_registry->absorb_interstitial_to_patch(best_gb_patch, n_apply);
                }
            }
        }
    }
}

void TemporalEvolutionManager::run_stage3_coupled_diffusion(PersistentDefectRegistry& registry, double delta_t) {
    double DI = get_D_interstitial();
    double DV = get_D_vacancy();

    if (DV > DI && DV > 1.0e-30 && delta_t > 0.0) {
        // Dynamic fast-species Strang splitting when vacancies outpace interstitials (e.g. neutral thermal Si: Em_V < Em_I)
        run_vacancy_diffusion_step(registry, 0.5 * delta_t, false, true);
        run_stage2_sia_sweep(registry, delta_t);
        run_vacancy_diffusion_step(registry, 0.5 * delta_t, true, true);
    } else {
        // Metallic / standard fast-SIA ordering (D_I >= D_V): preserves bit-identical metallic behavior
        run_stage2_sia_sweep(registry, delta_t);
        run_vacancy_diffusion_step(registry, delta_t, true, false);
    }
}

void TemporalEvolutionManager::run_vacancy_diffusion_step(
    PersistentDefectRegistry& registry,
    double delta_t,
    bool do_emission,
    bool use_stochastic_rounding
) {
    static thread_local std::mt19937 tl_rng(1337u);
    std::uniform_real_distribution<double> u_dist(0.0, 1.0);
    auto round_count = [&](double x) -> int {
        if (x <= 0.0) return 0;
        if (!use_stochastic_rounding) return static_cast<int>(std::round(x));
        double fl = std::floor(x);
        return static_cast<int>(fl) + ((u_dist(tl_rng) < (x - fl)) ? 1 : 0);
    };

    auto bc_fn = [&](const Vector3D& pos) { return boundary.apply_boundary(pos); };

    double DV = get_D_vacancy();
    if (DV <= 1.0e-30 || delta_t <= 0.0) return;
    if (registry.count_active_vacancies() <= 0) {
        if (do_emission) {
            run_thermal_equilibrium_sia_climb(registry, delta_t);
        }
        return;
    }

    double v_diff_length = std::sqrt(2.0 * DV * delta_t);
    double control_vol = resolve_control_volume_A3(registry);
    double a0 = props.a0;
    double a_eff = MaterialDatabase::get_effective_length_scale_A(props);
    double r_iv_eff = config.get_effective_iv_recomb_radius_A(props);
    double omega = get_atomic_volume_A3();
    const double Z_V = 1.00;

    // =========================================================================
    // 2. Coupled Quasi-Steady Stage V Thermal Vacancy Emission (ALL S_V >= 2):
    //    Compute self-consistent mean bulk free-vacancy concentration C_V_bar
    //    and integrate net flux K_net = max(0, K_emit(S_j) - K_abs(R_j, C_V_bar))
    //    so supercritical swelling-peak voids (0.45-0.55 Tm) survive & grow!
    // =========================================================================
    if (do_emission && registry.get_cluster_summary().vac_clusters > 0) {
        double k_loop_pre = 0.0;
        double k_void_pre = 0.0;
        double sum_emit_capped = 0.0;
        std::vector<int32_t> vac_cluster_cids;

        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size <= 0) continue;
            if (c.type == DefectType::INTERSTITIAL) {
                double r_cap = std::max(0.5 * a0, c.radius);
                k_loop_pre += Z_V * 4.0 * M_PI * r_cap / control_vol;
            } else if (c.type == DefectType::VACANCY && c.size >= 2) {
                vac_cluster_cids.push_back(cid);
                if (c.size > 6 || c.is_loop || c.is_sft) {
                    double r_cap = std::max(0.5 * a0, c.radius);
                    k_void_pre += Z_V * 4.0 * M_PI * r_cap / control_vol;
                }
                double ke = compute_vacancy_emission_rate(c);
                if (ke > 0.0) {
                    sum_emit_capped += std::min(ke, static_cast<double>(c.size) / delta_t);
                }
            }
        }

        if (!vac_cluster_cids.empty()) {
            const int iso_v_pre = registry.get_isolated_vacancy_count();
            const int iso_i_pre = registry.get_isolated_interstitial_count();

            double k_iv_pre = 4.0 * M_PI * r_iv_eff * static_cast<double>(iso_i_pre) / control_vol;
            double k_surf_pre = 0.0;
            if (config.enable_surface_sink) {
                double d_kin = std::max(20.0, control_vol / std::max(1.0, boundary.get_control_area_A2()));
                k_surf_pre = (M_PI * M_PI) / (4.0 * d_kin * d_kin);
            }
            double k_gb_pre = 0.0;
            if (poly_topo && gb_registry) {
                double sum_eta_v = 0.0;
                int n_p = gb_registry->num_patches();
                for (int p = 0; p < n_p; ++p) {
                    sum_eta_v += gb_registry->get_sink_efficiency_for_species(p, false, config.gb_sat_density_A2);
                }
                double mean_eta_v = (n_p > 0) ? (sum_eta_v / n_p) : 1.0;
                double sum_dg = 0.0;
                int active_g = 0;
                for (const auto& s : poly_topo->get_seeds()) {
                    if (s.is_active && s.d_g > 0.0) { sum_dg += s.d_g; active_g++; }
                }
                double mean_dg = (active_g > 0) ? (sum_dg / active_g) : 50.0;
                k_gb_pre = 24.0 * mean_eta_v / (mean_dg * mean_dg);
            }

            double k_tot_sq = k_loop_pre + k_void_pre + k_iv_pre + k_surf_pre + k_gb_pre + Z_V * 1.0e-6;
            double x_drain = DV * k_tot_sq * delta_t;
            double f_pulse = (x_drain > 50.0) ? 1.0 : (1.0 - std::exp(-x_drain));
            double supply_rate = (static_cast<double>(iso_v_pre) * f_pulse) / delta_t + sum_emit_capped;
            double C_V_bar = supply_rate / (control_vol * DV * k_tot_sq); // vacancies / A^3

            auto eval_cluster_radius = [&](const PersistentCluster& sc) -> double {
                double SV = static_cast<double>(sc.size);
                if (sc.is_sft && sc.size >= 6) {
                    return std::max(0.5 * a0, (std::sqrt(6.0) / 8.0) * a0 * std::sqrt(SV));
                }
                if (sc.is_loop && sc.size >= 4) {
                    double b_mag = sc.burgers_vector.length();
                    if (b_mag < 0.1 * a0) {
                        if (props.type == LatticeType::FCC || props.type == LatticeType::DIAMOND) b_mag = sc.is_faulted ? (a0 / std::sqrt(3.0)) : (a0 / std::sqrt(2.0));
                        else if (props.type == LatticeType::HCP) {
                            double c0 = (props.c0 > 0.0) ? props.c0 : (1.633 * a0);
                            b_mag = sc.is_faulted ? std::sqrt((a0 * a0) / 3.0 + 0.25 * c0 * c0) : a0;
                        } else b_mag = 0.5 * std::sqrt(3.0) * a0;
                    }
                    return std::max(0.5 * a_eff, std::sqrt((SV * omega) / (M_PI * b_mag)));
                }
                return std::max(0.5 * a_eff, std::cbrt((3.0 * SV * omega) / (4.0 * M_PI)));
            };

            for (int32_t vcid : vac_cluster_cids) {
                if (!registry.get_all_clusters().count(vcid)) continue;
                PersistentCluster sim_c = registry.get_cluster(vcid);
                if (sim_c.size < 2) continue;

                double t_rem = delta_t;
                int n_emit_total = 0;

                // Adaptive sub-stepping on net rate K_net = max(0, K_emit - K_abs(C_V_bar))
                while (t_rem > 1.0e-18 && sim_c.size >= 2) {
                    double K_emit = compute_vacancy_emission_rate(sim_c);
                    if (K_emit <= 1.0e-30) break;

                    double R_sim = eval_cluster_radius(sim_c);
                    double K_abs = Z_V * 4.0 * M_PI * R_sim * DV * C_V_bar;
                    double K_net = K_emit - K_abs;
                    if (K_net <= 1.0e-30) break; // Supercritical void in vacancy supersaturation: do not evaporate!

                    double expected = K_net * t_rem;
                    if (expected <= 1.0) {
                        double p_emit = 1.0 - std::exp(-expected);
                        if (u_dist(tl_rng) < p_emit) {
                            n_emit_total += 1;
                            sim_c.size -= 1;
                        }
                        break;
                    } else {
                        int max_drop = sim_c.size - 1;
                        int ds = std::max(1, static_cast<int>(std::floor(std::min(0.15 * sim_c.size, expected))));
                        ds = std::min(ds, max_drop);
                        double dt_used = static_cast<double>(ds) / K_net;
                        n_emit_total += ds;
                        sim_c.size -= ds;
                        t_rem -= dt_used;

                        if (sim_c.size < 6) sim_c.is_sft = false;
                        if (sim_c.size < 4) {
                            sim_c.is_loop = false;
                            sim_c.is_faulted = false;
                            sim_c.is_glissile = false;
                        }
                    }
                }

                if (n_emit_total > 0) {
                    registry.emit_defects_from_cluster(vcid, n_emit_total, a0, bc_fn);
                }
            }
        }
    }

    // =========================================================================
    // 3. Coupled Mobile Vacancy Diffusion:
    //    - Unlocked absorption by ALL SIA loops (glissile + sessile, Z_V = 1.00)
    //      with iterative Water-Filling reallocation (eliminates take > cap leaks)
    //    - Ostwald ripening & climb of surviving 3D voids (S_V > 6), V-loops & SFTs
    //    - Polycrystal long-range V -> GB Green's-function absorption (DZ)
    // =========================================================================
    std::vector<int32_t> isolated_vs;
    if (registry.get_isolated_vacancy_count() > 0) {
    double sum_loop_sinks_v = 0.0;
    double sum_void_sinks_v = 0.0;
    std::vector<int32_t> sia_loop_cids;
    std::vector<double> sia_loop_weights;
    std::vector<int32_t> vac_sink_cids;
    std::vector<double> vac_sink_weights;

    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size <= 0) continue;
        if (c.type == DefectType::INTERSTITIAL) {
            double r_cap = std::max(0.5 * a0, c.radius);
            sum_loop_sinks_v += Z_V * 4.0 * M_PI * r_cap / control_vol;
            sia_loop_cids.push_back(cid);
            sia_loop_weights.push_back(r_cap);
        } else if (c.type == DefectType::VACANCY && (c.size > 6 || c.is_loop || c.is_sft)) {
            double r_cap = std::max(0.5 * a0, c.radius);
            sum_void_sinks_v += Z_V * 4.0 * M_PI * r_cap / control_vol;
            vac_sink_cids.push_back(cid);
            vac_sink_weights.push_back(r_cap);
        }
    }

    isolated_vs = registry.get_isolated_vacancy_ids();
    const int isolated_sia_count = registry.get_isolated_interstitial_count();

    if (!isolated_vs.empty()) {
        double r_IV = r_iv_eff;
        double k_IV_v_sq = 4.0 * M_PI * r_IV * static_cast<double>(isolated_sia_count) / control_vol;
        double k_bulk_v_sq = sum_loop_sinks_v + sum_void_sinks_v + Z_V * 1.0e-6;
        double k_eff_bulk_v_sq = k_bulk_v_sq + k_IV_v_sq;

        // 3A. Free-surface (u = 0) 3D reaction-diffusion vacancy sink (surface denuded zone at elevated T)
        if (config.enable_surface_sink && !isolated_vs.empty() && v_diff_length > 1e-6) {
            double k_gb_sq_v = 0.0;
            if (poly_topo && gb_registry) {
                double sum_eta_v = 0.0;
                int n_p = gb_registry->num_patches();
                for (int p = 0; p < n_p; ++p) {
                    sum_eta_v += gb_registry->get_sink_efficiency_for_species(p, false, config.gb_sat_density_A2);
                }
                double mean_eta_v = (n_p > 0) ? (sum_eta_v / n_p) : 1.0;
                double sum_dg = 0.0;
                int active_g = 0;
                for (const auto& s : poly_topo->get_seeds()) {
                    if (s.is_active && s.d_g > 0.0) {
                        sum_dg += s.d_g;
                        active_g++;
                    }
                }
                double mean_dg = (active_g > 0) ? (sum_dg / active_g) : 50.0;
                k_gb_sq_v = 24.0 * mean_eta_v / (mean_dg * mean_dg);
            }
            double lambda_s_v = 1.0 / std::sqrt(std::max(1.0e-12, k_eff_bulk_v_sq + k_gb_sq_v));
            const Vector3D& u_axis = boundary.get_u_axis();
            std::vector<int32_t> remaining_vs;
            remaining_vs.reserve(isolated_vs.size());
            for (int32_t vid : isolated_vs) {
                const auto& vd = registry.get_defect(vid);
                if (!vd.active) continue;
                double depth_x = boundary.get_depth_below_surface_A(vd.pos);
                if (depth_x >= 0.0 && depth_x <= 6.0 * lambda_s_v &&
                    has_unobstructed_surface_path(vd.pos, u_axis, depth_x)) {
                    double p_surf = eval_surface_escape_probability(depth_x, lambda_s_v, v_diff_length);
                    if (u_dist(tl_rng) < p_surf) {
                        Vector3D vpos = vd.pos;
                        registry.remove_defect(vid);
                        record_surface_flux(registry, vpos, DefectType::VACANCY, 1);
                        continue;
                    }
                }
                remaining_vs.push_back(vid);
            }
            isolated_vs = std::move(remaining_vs);
        }

        // 3B. Polycrystal Long-Range Vacancy -> GB Diffusion Sink (Spatially Resolved Green's Function + Species-Signed eta_V)
        if (poly_topo && gb_registry && !isolated_vs.empty() && v_diff_length > 1e-6) {
            double lambda_bulk_v = 1.0 / std::sqrt(std::max(1.0e-12, k_eff_bulk_v_sq));
            double max_gb_reach = std::min(6.0 * lambda_bulk_v, 6.0 * v_diff_length);
            double half_gb = 0.5 * poly_topo->get_gb_thickness();

            std::vector<int32_t> remaining_vs;
            remaining_vs.reserve(isolated_vs.size());
            for (int32_t vid : isolated_vs) {
                const auto& vd = registry.get_defect(vid);
                if (!vd.active) continue;

                NearestGBQueryResult ngb = poly_topo->get_distance_to_nearest_gb(vd.pos);
                if (ngb.found && ngb.patch_id != INVALID_PATCH_ID &&
                    ngb.patch_id < static_cast<uint32_t>(gb_registry->num_patches())) {
                    double eta_v = gb_registry->get_sink_efficiency_for_species(ngb.patch_id, false, config.gb_sat_density_A2);
                    if (eta_v > 1e-12 && (ngb.d_offset_A <= half_gb || ngb.d_offset_A <= max_gb_reach)) {
                        double p_gb = (ngb.d_offset_A <= half_gb)
                                    ? eta_v
                                    : (eta_v * eval_surface_escape_probability(ngb.d_offset_A, lambda_bulk_v, v_diff_length));
                        if (u_dist(tl_rng) < p_gb) {
                            gb_registry->absorb_vacancy_to_patch(ngb.patch_id, 1);
                            registry.remove_defect(vid);
                            continue;
                        }
                    }
                }
                remaining_vs.push_back(vid);
            }
            isolated_vs = std::move(remaining_vs);
        }

        // 3C. Bulk Mutual Recombination & Radius-Weighted Hamilton + Iterative Water-Filling Allocation
        if (!isolated_vs.empty()) {
            auto disp_fn = boundary.get_displacement_fn();
            double exp_v = -k_eff_bulk_v_sq * DV * delta_t;
            double f_v_drained = (exp_v < -50.0) ? 1.0 : (1.0 - std::exp(exp_v));
            f_v_drained = std::clamp(f_v_drained, 0.0, 1.0);

            int num_v_drain = round_count(isolated_vs.size() * f_v_drained);
            num_v_drain = std::clamp(num_v_drain, 0, static_cast<int>(isolated_vs.size()));

            double p_rec_v = (k_eff_bulk_v_sq > 1e-14) ? (k_IV_v_sq / k_eff_bulk_v_sq) : 0.0;
            int n_rec_target = std::clamp(round_count(num_v_drain * p_rec_v), 0, num_v_drain);

            std::vector<int32_t> vs_for_sinks;
            vs_for_sinks.reserve(static_cast<size_t>(num_v_drain));
            int v_idx = 0;

            for (; v_idx < n_rec_target; ++v_idx) {
                int32_t vid = isolated_vs[v_idx];
                if (!registry.get_defect(vid).active) continue;

                int32_t nearest_i = registry.find_nearest_defect(
                    registry.get_defect(vid).pos,
                    std::min(v_diff_length, 10.0 * a0),
                    DefectType::INTERSTITIAL,
                    disp_fn
                );
                if (nearest_i >= 0 && registry.get_defect(nearest_i).cluster_id < 0) {
                    registry.remove_defect(nearest_i);
                    registry.remove_defect(vid);
                } else {
                    vs_for_sinks.push_back(vid);
                }
            }

            for (; v_idx < num_v_drain; ++v_idx) {
                int32_t vid = isolated_vs[v_idx];
                if (registry.get_defect(vid).active) {
                    vs_for_sinks.push_back(vid);
                }
            }

            double sum_cluster_sinks_v = sum_loop_sinks_v + sum_void_sinks_v;
            if (!vs_for_sinks.empty() && sum_cluster_sinks_v > 1e-14) {
                auto allocate_hamilton = [](int total_n, const std::vector<double>& weights) -> std::vector<int> {
                    std::vector<int> alloc(weights.size(), 0);
                    if (total_n <= 0 || weights.empty()) return alloc;
                    double w_sum = 0.0;
                    for (double w : weights) w_sum += w;
                    if (w_sum <= 1e-14) return alloc;

                    struct Rem { size_t idx; double rem; };
                    std::vector<Rem> rems(weights.size());
                    int base_sum = 0;
                    for (size_t j = 0; j < weights.size(); ++j) {
                        double q = total_n * (weights[j] / w_sum);
                        int b = static_cast<int>(std::floor(q));
                        alloc[j] = b;
                        base_sum += b;
                        rems[j] = {j, q - b};
                    }
                    int shortfall = total_n - base_sum;
                    std::sort(rems.begin(), rems.end(), [](const Rem& a, const Rem& b) { return a.rem > b.rem; });
                    for (int k = 0; k < shortfall && k < static_cast<int>(rems.size()); ++k) {
                        alloc[rems[k].idx]++;
                    }
                    return alloc;
                };

                int n_total_sinks = static_cast<int>(vs_for_sinks.size());
                int n_to_voids = vac_sink_cids.empty()
                    ? 0
                    : (sia_loop_cids.empty()
                        ? n_total_sinks
                        : std::clamp(round_count(n_total_sinks * (sum_void_sinks_v / sum_cluster_sinks_v)), 0, n_total_sinks));
                int n_to_sia_loops = n_total_sinks - n_to_voids;

                size_t v_ptr = 0;

                // Feed voids / V-loops / SFTs weighted by R_j
                auto feed_void_sinks = [&](int quota) {
                    if (quota <= 0 || vac_sink_cids.empty() || v_ptr >= vs_for_sinks.size()) return;
                    auto void_alloc = allocate_hamilton(quota, vac_sink_weights);
                    for (size_t j = 0; j < vac_sink_cids.size() && v_ptr < vs_for_sinks.size(); ++j) {
                        int take = void_alloc[j];
                        if (take <= 0) continue;
                        int32_t vcid = vac_sink_cids[j];
                        if (!registry.get_all_clusters().count(vcid)) continue;
                        std::vector<int32_t> batch;
                        for (int k = 0; k < take && v_ptr < vs_for_sinks.size(); ++k) {
                            int32_t vid = vs_for_sinks[v_ptr++];
                            if (registry.get_defect(vid).active) batch.push_back(vid);
                        }
                        if (!batch.empty()) {
                            registry.absorb_into_cluster(vcid, batch);
                        }
                    }
                };

                feed_void_sinks(n_to_voids);

                // Shrink SIA loops (BOTH glissile and sessile) via iterative Water-Filling so take > cap never leaks!
                if (n_to_sia_loops > 0 && !sia_loop_cids.empty()) {
                    int rem_sia_quota = n_to_sia_loops;
                    std::vector<int32_t> active_l_cids = sia_loop_cids;
                    std::vector<double> active_l_weights = sia_loop_weights;

                    while (rem_sia_quota > 0 && !active_l_cids.empty() && v_ptr < vs_for_sinks.size()) {
                        auto loop_alloc = allocate_hamilton(rem_sia_quota, active_l_weights);
                        int absorbed_this_pass = 0;
                        std::vector<int32_t> next_cids;
                        std::vector<double> next_weights;
                        next_cids.reserve(active_l_cids.size());
                        next_weights.reserve(active_l_weights.size());

                        for (size_t j = 0; j < active_l_cids.size() && v_ptr < vs_for_sinks.size(); ++j) {
                            int take = loop_alloc[j];
                            int32_t lcid = active_l_cids[j];
                            if (!registry.get_all_clusters().count(lcid)) continue;
                            int cap = registry.get_cluster(lcid).size;
                            if (cap <= 0) continue;

                            int actual_shrink = 0;
                            if (take > 0) {
                                int n_use = std::min(take, cap);
                                for (int k = 0; k < n_use && v_ptr < vs_for_sinks.size(); ++k) {
                                    int32_t vid = vs_for_sinks[v_ptr++];
                                    if (registry.get_defect(vid).active) {
                                        registry.remove_defect(vid);
                                        actual_shrink++;
                                    }
                                }
                                if (actual_shrink > 0) {
                                    registry.shrink_cluster(lcid, actual_shrink);
                                    absorbed_this_pass += actual_shrink;
                                }
                            }

                            if (registry.get_all_clusters().count(lcid) && registry.get_cluster(lcid).size > 0) {
                                next_cids.push_back(lcid);
                                next_weights.push_back(std::max(0.5 * a0, registry.get_cluster(lcid).radius));
                            }
                        }

                        rem_sia_quota -= absorbed_this_pass;
                        active_l_cids = std::move(next_cids);
                        active_l_weights = std::move(next_weights);
                        if (absorbed_this_pass == 0) break;
                    }

                    // If all SIA loops were annihilated and surplus drained vacancies remain, spill to surviving voids
                    if (rem_sia_quota > 0 && !vac_sink_cids.empty() && v_ptr < vs_for_sinks.size()) {
                        feed_void_sinks(rem_sia_quota);
                    }
                }
            }
        }
    }

    } // end if (isolated_vacancy_count > 0)

    // =========================================================================
    // 4. Stage 3D: Thermal-Equilibrium Vacancy C_V^eq(T) Self-Diffusion Climb
    //    Anneals unpaired/excess SIA loops via surface/GB thermal vacancy reservoirs
    //    (runs even when isolated_vs is empty, preserving exact mass conservation)
    // =========================================================================
    if (do_emission) {
        run_thermal_equilibrium_sia_climb(registry, delta_t);
    }

    if (v_diff_length > a_eff) {
        PersistentCluster v_dimer;
        v_dimer.type = DefectType::VACANCY;
        v_dimer.size = 2;
        bool vac_dimer_unstable = (compute_vacancy_emission_rate(v_dimer) * delta_t > 1.0);
        registry.perform_cluster_analysis(config.get_effective_cluster_connect_A(props), !vac_dimer_unstable);
    }
}
