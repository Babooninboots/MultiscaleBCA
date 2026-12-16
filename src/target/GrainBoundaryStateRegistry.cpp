#include "GrainBoundaryStateRegistry.hpp"
#include "PolyCrystalTopology.hpp"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cassert>

uint8_t GrainBoundaryStateRegistry::determine_csl_sigma(
    uint32_t facet_key,
    double misorientation_deg,
    double csl_prob
) {
    if (csl_prob <= 0.0) return 1;

    // Tolerance window delta_theta = 2.0 deg
    // Sigma 3 window: 3D cubic O24 reduced angle 60.0 deg (<111> twin) and 1D <110> tilt angles 70.5 deg, 109.5 deg
    bool in_sigma3 = (std::abs(misorientation_deg - 60.0) <= 2.0) ||
                     (std::abs(misorientation_deg - 70.5) <= 2.0) ||
                     (std::abs(misorientation_deg - 109.5) <= 2.0);

    // Sigma 11 window: 3D reduced / 1D <110> tilt angle 50.5 deg and supplementary 129.5 deg
    bool in_sigma11 = (std::abs(misorientation_deg - 50.5) <= 2.0) ||
                      (std::abs(misorientation_deg - 129.5) <= 2.0);

    if (!in_sigma3 && !in_sigma11) return 1;

    // Deterministic MurmurHash3/SplitMix32 finalizer on facet_key (static across entire simulation)
    uint32_t h = facet_key ^ 0x9E3779B9u;
    h ^= h >> 16;
    h *= 0x85EBCA6Bu;
    h ^= h >> 13;
    h *= 0xC2B2AE35u;
    h ^= h >> 16;
    double u_hash = static_cast<double>(h & 0xFFFFFFu) / static_cast<double>(0x1000000u);

    if (u_hash < csl_prob) {
        return in_sigma3 ? 3 : 11;
    }
    return 1;
}

double GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
    double misorientation_deg,
    uint8_t csl_sigma,
    double s_hagb_nm2,
    double s_sigma3_nm2,
    double s_sigma11_nm2,
    double eta15,
    double efp_ratio
) {
    // Regime I: Probabilistic deep CSL cusps (Sigma 3 / Sigma 11)
    if (csl_sigma == 3) {
        return s_sigma3_nm2;
    }
    if (csl_sigma == 11) {
        return s_sigma11_nm2;
    }

    // Singularity guard at 0 deg
    if (misorientation_deg <= 1e-5) {
        return 0.0;
    }

    const double theta1 = 15.0;
    const double theta2 = 30.0;
    double rho_E = std::max(1.001, efp_ratio);
    double s_15 = eta15 * s_hagb_nm2;

    // Regime II: Low-angle grain boundary (0 < dtheta <= 15 deg), Read-Shockley coupled softening
    if (misorientation_deg <= theta1) {
        double u = misorientation_deg / theta1;
        double numer = u * (1.0 - std::log(u));
        double denom = rho_E - (rho_E - 1.0) * u;
        return s_15 * (numer / std::max(1e-6, denom));
    }

    // Regime III: [15 deg, 30 deg] C1 monotonic Fritsch-Carlson cubic Hermite transition
    if (misorientation_deg < theta2) {
        double t = (misorientation_deg - theta1) / (theta2 - theta1); // t in (0, 1)
        // Left derivative dS/du at u = 1^- equals s_15 * (rho_E - 1.0)
        // Since (theta2 - theta1) == theta1 == 15 deg, raw Hermite tangent m_raw = dS/dt(0) = s_15 * (rho_E - 1.0)
        double m_raw = s_15 * (rho_E - 1.0);
        double fc_limit = 3.0 * std::max(0.0, s_hagb_nm2 - s_15);
        double m_15 = std::clamp(m_raw, 0.0, fc_limit);

        double t2 = t * t;
        double t3 = t2 * t;
        double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        double h10 = t3 - 2.0 * t2 + t;
        double h01 = -2.0 * t3 + 3.0 * t2;

        return h00 * s_15 + h10 * m_15 + h01 * s_hagb_nm2;
    }

    // Regime IV: General HAGB plateau (dtheta >= 30 deg)
    return s_hagb_nm2;
}

void GrainBoundaryStateRegistry::initialize_from_topology(
    const PolyCrystalTopology& topology,
    double s_hagb_nm2,
    double s_sigma3_nm2,
    double s_sigma11_nm2,
    double csl_prob,
    double eta15,
    double efp_ratio
) {
    cfg_s_hagb_nm2 = s_hagb_nm2;
    cfg_s_sigma3_nm2 = s_sigma3_nm2;
    cfg_s_sigma11_nm2 = s_sigma11_nm2;
    cfg_csl_prob = csl_prob;
    cfg_eta15 = eta15;
    cfg_efp_ratio = efp_ratio;

    const auto& topo_patches = topology.get_patch_infos();
    int n_patches = static_cast<int>(topo_patches.size());
    patches.clear();
    patches.resize(n_patches);
    facets.clear();

    for (int p = 0; p < n_patches; ++p) {
        const auto& tp = topo_patches[p];
        patches[p].patch_id = tp.patch_id;
        patches[p].grain_i = tp.grain_i;
        patches[p].grain_j = tp.grain_j;
        patches[p].centroid = tp.centroid;
        patches[p].area_A2 = tp.area_A2;
        patches[p].N_I_abs = 0;
        patches[p].N_V_abs = 0;
        patches[p].he_atoms_seg = 0;

        uint32_t f_key = make_facet_key(patches[p].grain_i, patches[p].grain_j);
        auto& facet = facets[f_key];
        if (facet.patch_ids.empty()) {
            facet.grain_i = patches[p].grain_i;
            facet.grain_j = patches[p].grain_j;
            facet.misorientation_deg = topology.get_misorientation_deg(facet.grain_i, facet.grain_j);
            facet.csl_sigma = determine_csl_sigma(f_key, facet.misorientation_deg, cfg_csl_prob);
            facet.s_gb_nm2 = evaluate_thermodynamic_scaling_nm2(
                facet.misorientation_deg,
                facet.csl_sigma,
                cfg_s_hagb_nm2,
                cfg_s_sigma3_nm2,
                cfg_s_sigma11_nm2,
                cfg_eta15,
                cfg_efp_ratio
            );
            facet.s_gb_A2 = 0.01 * facet.s_gb_nm2; // 1 nm^-2 = 0.01 A^-2
        }
        facet.area_A2 += patches[p].area_A2;
        facet.patch_ids.push_back(static_cast<uint32_t>(p));

        patches[p].csl_sigma = facet.csl_sigma;
        patches[p].s_gb_nm2 = facet.s_gb_nm2;
        patches[p].s_gb_A2 = facet.s_gb_A2;
    }

    std::cout << "[GrainBoundaryStateRegistry] Initialized " << patches.size() << " patches across " 
              << facets.size() << " facets." << std::endl;
}

void GrainBoundaryStateRegistry::absorb_interstitial_to_patch(uint32_t patch_id, int count) {
    if (patch_id < patches.size()) {
        patches[patch_id].absorb_interstitials(count);
    }
}

void GrainBoundaryStateRegistry::absorb_vacancy_to_patch(uint32_t patch_id, int count) {
    if (patch_id < patches.size()) {
        patches[patch_id].absorb_vacancies(count);
    }
}

double GrainBoundaryStateRegistry::get_sink_efficiency(uint32_t patch_id, double rho_sat) const {
    if (patch_id < patches.size()) {
        return patches[patch_id].get_sink_efficiency(rho_sat);
    }
    return 1.0;
}

double GrainBoundaryStateRegistry::get_sink_efficiency_for_species(
    uint32_t patch_id,
    bool is_interstitial,
    double rho_sat
) const {
    if (patch_id < patches.size()) {
        return patches[patch_id].get_sink_efficiency_for_species(is_interstitial, rho_sat);
    }
    return 1.0;
}

double GrainBoundaryStateRegistry::get_patch_s_gb_A2(uint32_t patch_id) const {
    if (patch_id < patches.size()) {
        return patches[patch_id].s_gb_A2;
    }
    return 0.01 * cfg_s_hagb_nm2;
}

double GrainBoundaryStateRegistry::get_facet_s_gb_A2(int g1, int g2) const {
    if (g1 < 0 || g2 < 0 || g1 == g2) return 0.0;
    uint32_t f_key = make_facet_key(g1, g2);
    auto it = facets.find(f_key);
    if (it != facets.end()) {
        return it->second.s_gb_A2;
    }
    return 0.01 * cfg_s_hagb_nm2;
}

void GrainBoundaryStateRegistry::calculate_weight_perturbations(
    PolyCrystalTopology& topology,
    double atomic_volume_A3,
    double M_GB,
    double a0,
    double grain_min_radius_A,
    std::vector<double>& out_delta_r2,
    std::vector<int>& out_dissolved_grains,
    double* out_max_delta_r_A
) {
    int num_g = topology.num_grains();
    out_delta_r2.assign(num_g, 0.0);
    out_dissolved_grains.clear();
    if (out_max_delta_r_A) *out_max_delta_r_A = 0.0;

    // 1. Calculate incremental net atom exchange per active facet since last applied weight update
    for (auto& [key, facet] : facets) {
        int gi = facet.grain_i;
        int gj = facet.grain_j;
        if (gi < 0 || gi >= num_g || gj < 0 || gj >= num_g ||
            !topology.get_seed(gi).is_active || !topology.get_seed(gj).is_active) {
            facet.net_atoms_transferred_i_to_j = 0;
            continue;
        }
        int64_t net_flux = 0;
        for (uint32_t pid : facet.patch_ids) {
            if (pid < patches.size()) {
                // Net excess SIA in patch represents atomic volume shifted across interface
                net_flux += (patches[pid].N_I_abs - patches[pid].N_V_abs);
            }
        }
        facet.net_atoms_transferred_i_to_j = net_flux - facet.applied_atoms_transferred_i_to_j;
    }

    // 2. Surface integral of net volume flux for each active grain: Delta V_i = Omega_0 * sum_j Delta N_{j -> i}
    std::vector<double> delta_V(num_g, 0.0);
    for (const auto& [key, facet] : facets) {
        int gi = facet.grain_i;
        int gj = facet.grain_j;
        if (gi < 0 || gi >= num_g || gj < 0 || gj >= num_g ||
            !topology.get_seed(gi).is_active || !topology.get_seed(gj).is_active) {
            continue;
        }
        double dV = facet.net_atoms_transferred_i_to_j * atomic_volume_A3;
        // Positive net_atoms means gj gained, gi lost
        delta_V[gi] -= dV;
        delta_V[gj] += dV;
    }

    // Global volume conservation check across active grains
    double sum_dV = 0.0;
    int active_g_count = 0;
    for (int i = 0; i < num_g; ++i) {
        if (topology.get_seed(i).is_active) {
            sum_dV += delta_V[i];
            active_g_count++;
        }
    }
    if (active_g_count > 0 && std::abs(sum_dV) > 1e-6) {
        // Distribute residual drift evenly across active grains to enforce exact 0
        double drift_per_grain = sum_dV / active_g_count;
        for (int i = 0; i < num_g; ++i) {
            if (topology.get_seed(i).is_active) {
                delta_V[i] -= drift_per_grain;
            }
        }
    }

    // 3. Regularized equivalent radius increment: Delta(r_i^2) = M_GB * Delta V_i / (2 * pi * max(r_i, a0))
    double max_delta_r = 0.0;
    for (int i = 0; i < num_g; ++i) {
        if (!topology.get_seed(i).is_active) continue;
        double ri = topology.get_seed(i).radius;
        double denom = 2.0 * M_PI * std::max(ri, a0);
        double d_r2 = M_GB * (delta_V[i] / denom);
        out_delta_r2[i] = d_r2;

        // Grain Dissolution Gate (evaluated prior to sqrt)
        double new_r2 = topology.get_seed(i).weight + d_r2;
        if (new_r2 <= grain_min_radius_A * grain_min_radius_A) {
            out_dissolved_grains.push_back(i);
        }

        // Clamped equivalent radius displacement |sqrt(max(0, r_i^2 + Delta(r_i^2))) - r_i|
        double clamped_new_r2 = std::max(0.0, new_r2);
        double delta_r = std::abs(std::sqrt(clamped_new_r2) - ri);
        if (delta_r > max_delta_r) {
            max_delta_r = delta_r;
        }
    }
    if (out_max_delta_r_A) {
        *out_max_delta_r_A = max_delta_r;
    }
}

void GrainBoundaryStateRegistry::apply_weight_perturbations(
    PolyCrystalTopology& topology,
    const std::vector<double>& delta_r2,
    const std::vector<int>& dissolved_grains
) {
    int num_g = topology.num_grains();
    for (int i = 0; i < num_g && i < static_cast<int>(delta_r2.size()); ++i) {
        if (!topology.get_seed(i).is_active) continue;
        topology.get_seed(i).weight += delta_r2[i];
        if (topology.get_seed(i).weight > 0.0) {
            topology.get_seed(i).radius = std::sqrt(topology.get_seed(i).weight);
            topology.get_seed(i).d_g = 2.0 * topology.get_seed(i).radius;
        } else {
            topology.get_seed(i).weight = 0.0;
            topology.get_seed(i).radius = 0.0;
            topology.get_seed(i).d_g = 0.0;
        }
    }

    // Record applied incremental transfer so subsequent Phase 4B steps only integrate new defect flux
    for (auto& [key, facet] : facets) {
        facet.applied_atoms_transferred_i_to_j += facet.net_atoms_transferred_i_to_j;
        facet.net_atoms_transferred_i_to_j = 0;
    }

    // Process dissolved grains
    for (int gid : dissolved_grains) {
        if (gid >= 0 && gid < num_g && topology.get_seed(gid).is_active) {
            topology.get_seed(gid).is_active = false;
            topology.get_seed(gid).weight = 0.0;
            topology.get_seed(gid).radius = 0.0;
            topology.get_seed(gid).d_g = 0.0;
            std::cout << "[GrainBoundaryStateRegistry] Grain " << gid 
                      << " dissolved via Grain Dissolution Gate." << std::endl;

            // Zero historical transfer baseline on facets touching the dissolved grain
            for (auto& [fkey, facet] : facets) {
                if (facet.grain_i == gid || facet.grain_j == gid) {
                    facet.applied_atoms_transferred_i_to_j = 0;
                    facet.net_atoms_transferred_i_to_j = 0;
                }
            }

            // Transfer residual defects & segregated He to active neighbor patches for strict mass & He conservation
            for (auto& p : patches) {
                if (p.grain_i == gid || p.grain_j == gid) {
                    if (p.N_I_abs > 0 || p.N_V_abs > 0 || p.he_atoms_seg > 0) {
                        int other_g = (p.grain_i == gid) ? p.grain_j : p.grain_i;
                        // Find an active patch bordering other_g and an active neighbor
                        uint32_t target_pid = INVALID_PATCH_ID;
                        for (const auto& cand : patches) {
                            if (cand.patch_id != p.patch_id &&
                                (cand.grain_i == other_g || cand.grain_j == other_g)) {
                                int cand_other = (cand.grain_i == other_g) ? cand.grain_j : cand.grain_i;
                                if (other_g >= 0 && other_g < num_g && topology.get_seed(other_g).is_active &&
                                    cand_other >= 0 && cand_other < num_g && topology.get_seed(cand_other).is_active) {
                                    target_pid = cand.patch_id;
                                    break;
                                }
                            }
                        }
                        if (target_pid == INVALID_PATCH_ID) {
                            // Fallback: find any active patch between two active grains
                            for (const auto& cand : patches) {
                                if (cand.patch_id != p.patch_id &&
                                    cand.grain_i >= 0 && cand.grain_i < num_g && topology.get_seed(cand.grain_i).is_active &&
                                    cand.grain_j >= 0 && cand.grain_j < num_g && topology.get_seed(cand.grain_j).is_active) {
                                    target_pid = cand.patch_id;
                                    break;
                                }
                            }
                        }

                        if (target_pid != INVALID_PATCH_ID && target_pid < patches.size()) {
                            int64_t shifted_net = static_cast<int64_t>(p.N_I_abs) - static_cast<int64_t>(p.N_V_abs);
                            patches[target_pid].N_I_abs += p.N_I_abs;
                            patches[target_pid].N_V_abs += p.N_V_abs;
                            patches[target_pid].he_atoms_seg += p.he_atoms_seg;
                            uint32_t target_fkey = make_facet_key(patches[target_pid].grain_i, patches[target_pid].grain_j);
                            auto fit = facets.find(target_fkey);
                            if (fit != facets.end()) {
                                fit->second.applied_atoms_transferred_i_to_j += shifted_net;
                            }
                            p.N_I_abs = 0;
                            p.N_V_abs = 0;
                            p.he_atoms_seg = 0;
                        } else if (p.he_atoms_seg > 0) {
                            // No active GB patch left in specimen -> release back to bulk mobile He pool
                            stranded_he_releases.push_back(StrandedGBHe{p.centroid, p.he_atoms_seg});
                            p.he_atoms_seg = 0;
                        }
                    }
                }
            }
        }
    }
}

void GrainBoundaryStateRegistry::sync_new_patches(const PolyCrystalTopology& topology) {
    const auto& topo_patches = topology.get_patch_infos();
    int total_topo_patches = static_cast<int>(topo_patches.size());
    if (total_topo_patches <= static_cast<int>(patches.size())) return;

    int old_size = static_cast<int>(patches.size());
    patches.resize(total_topo_patches);

    for (int p = old_size; p < total_topo_patches; ++p) {
        const auto& tp = topo_patches[p];
        patches[p].patch_id = tp.patch_id;
        patches[p].grain_i = tp.grain_i;
        patches[p].grain_j = tp.grain_j;
        patches[p].centroid = tp.centroid;
        patches[p].area_A2 = tp.area_A2;
        patches[p].N_I_abs = 0;
        patches[p].N_V_abs = 0;
        patches[p].he_atoms_seg = 0;

        uint32_t f_key = make_facet_key(patches[p].grain_i, patches[p].grain_j);
        auto& facet = facets[f_key];
        if (facet.patch_ids.empty()) {
            facet.grain_i = patches[p].grain_i;
            facet.grain_j = patches[p].grain_j;
            facet.misorientation_deg = topology.get_misorientation_deg(facet.grain_i, facet.grain_j);
            facet.csl_sigma = determine_csl_sigma(f_key, facet.misorientation_deg, cfg_csl_prob);
            facet.s_gb_nm2 = evaluate_thermodynamic_scaling_nm2(
                facet.misorientation_deg,
                facet.csl_sigma,
                cfg_s_hagb_nm2,
                cfg_s_sigma3_nm2,
                cfg_s_sigma11_nm2,
                cfg_eta15,
                cfg_efp_ratio
            );
            facet.s_gb_A2 = 0.01 * facet.s_gb_nm2;
        }
        facet.area_A2 += patches[p].area_A2;
        facet.patch_ids.push_back(static_cast<uint32_t>(p));

        patches[p].csl_sigma = facet.csl_sigma;
        patches[p].s_gb_nm2 = facet.s_gb_nm2;
        patches[p].s_gb_A2 = facet.s_gb_A2;
    }
}

int GrainBoundaryStateRegistry::get_total_absorbed_interstitials() const {
    int sum = 0;
    for (const auto& p : patches) sum += p.N_I_abs;
    return sum;
}

int GrainBoundaryStateRegistry::get_total_absorbed_vacancies() const {
    int sum = 0;
    for (const auto& p : patches) sum += p.N_V_abs;
    return sum;
}

void GrainBoundaryStateRegistry::absorb_he_to_patch(uint32_t patch_id, int32_t count) {
    if (count > 0 && patch_id < patches.size()) {
        patches[patch_id].he_atoms_seg += count;
    }
}

int32_t GrainBoundaryStateRegistry::remove_he_from_patch(uint32_t patch_id, int32_t count) {
    if (count <= 0 || patch_id >= patches.size()) return 0;
    int32_t rm = std::min(count, patches[patch_id].he_atoms_seg);
    patches[patch_id].he_atoms_seg -= rm;
    return rm;
}

int64_t GrainBoundaryStateRegistry::get_total_segregated_he() const {
    int64_t sum = 0;
    for (const auto& p : patches) sum += p.he_atoms_seg;
    return sum;
}

std::vector<GrainBoundaryStateRegistry::StrandedGBHe> GrainBoundaryStateRegistry::drain_stranded_he() {
    std::vector<StrandedGBHe> out;
    out.swap(stranded_he_releases);
    return out;
}

int32_t GrainBoundaryStateRegistry::diffuse_segregated_he_in_facets(
    double D_he_gb_A2_s,
    double delta_t_s,
    double patch_size_A,
    const std::function<bool(const Vector3D&)>& is_surface_outcrop_fn,
    std::mt19937& rng
) {
    if (delta_t_s <= 1.0e-18 || D_he_gb_A2_s <= 1.0e-25) return 0;
    const double lp2 = std::max(16.0, patch_size_A * patch_size_A);
    const double p_hop = 1.0 - std::exp(-std::min(60.0, 4.0 * D_he_gb_A2_s * delta_t_s / lp2));
    if (p_hop <= 1.0e-9) return 0;

    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int32_t total_outgassed = 0;

    for (const auto& [fkey, facet] : facets) {
        (void)fkey;
        const auto& pids = facet.patch_ids;
        if (pids.empty()) continue;

        int64_t facet_he = 0;
        for (uint32_t pid : pids) {
            if (pid < patches.size()) facet_he += patches[pid].he_atoms_seg;
        }
        if (facet_he <= 0) continue;

        // 1. Short-circuit surface outgassing from surface-outcropping patches along this facet
        if (is_surface_outcrop_fn) {
            for (uint32_t pid : pids) {
                if (pid >= patches.size() || patches[pid].he_atoms_seg <= 0) continue;
                if (is_surface_outcrop_fn(patches[pid].centroid)) {
                    int32_t m = patches[pid].he_atoms_seg;
                    int32_t out_n = 0;
                    if (p_hop >= 0.999999) {
                        out_n = m;
                    } else {
                        for (int32_t k = 0; k < m; ++k) {
                            if (u01(rng) < p_hop) out_n++;
                        }
                    }
                    patches[pid].he_atoms_seg -= out_n;
                    total_outgassed += out_n;
                }
            }
        }

        // 2. Integer-conserving 2D tangential redistribution among patches on the same facet
        if (pids.size() >= 2) {
            std::vector<std::pair<uint32_t, int32_t>> incoming;
            for (size_t idx = 0; idx < pids.size(); ++idx) {
                uint32_t pid = pids[idx];
                if (pid >= patches.size() || patches[pid].he_atoms_seg <= 0) continue;
                int32_t m = patches[pid].he_atoms_seg;
                int32_t hops = 0;
                for (int32_t k = 0; k < m; ++k) {
                    if (u01(rng) < 0.5 * p_hop) hops++;
                }
                if (hops > 0) {
                    patches[pid].he_atoms_seg -= hops;
                    for (int32_t h = 0; h < hops; ++h) {
                        size_t dst_idx = static_cast<size_t>(u01(rng) * static_cast<double>(pids.size()));
                        if (dst_idx >= pids.size()) dst_idx = pids.size() - 1;
                        uint32_t dst_pid = pids[dst_idx];
                        if (dst_pid < patches.size()) {
                            incoming.emplace_back(dst_pid, 1);
                        } else {
                            patches[pid].he_atoms_seg += 1;
                        }
                    }
                }
            }
            for (const auto& [dst_pid, cnt] : incoming) {
                patches[dst_pid].he_atoms_seg += cnt;
            }
        }
    }
    return total_outgassed;
}

bool GrainBoundaryStateRegistry::assert_mass_conservation(
    int active_vacancies,
    int active_interstitials,
    int n_sputtered,
    int n_i_surf,
    int n_v_surf
) const {
    int64_t total_v = static_cast<int64_t>(active_vacancies) + static_cast<int64_t>(get_total_absorbed_vacancies());
    int64_t total_i = static_cast<int64_t>(active_interstitials) + static_cast<int64_t>(get_total_absorbed_interstitials());
    int64_t net_rhs = static_cast<int64_t>(n_sputtered) + static_cast<int64_t>(n_i_surf) - static_cast<int64_t>(n_v_surf);
    return (total_v - total_i) == net_rhs;
}

void GrainBoundaryStateRegistry::homogenize_facets(double D_GB, double delta_t, double patch_size_A) {
    if (delta_t <= 0.0 || D_GB <= 0.0) return;
    double diff_factor = 1.0 - std::exp(-D_GB * delta_t / (patch_size_A * patch_size_A));
    diff_factor = std::clamp(diff_factor, 0.0, 1.0);
    if (diff_factor < 1e-6) return;

    for (auto& [key, facet] : facets) {
        if (facet.patch_ids.size() <= 1) continue;

        int total_I = 0;
        int total_V = 0;
        double total_area = 0.0;
        for (uint32_t pid : facet.patch_ids) {
            if (pid < patches.size()) {
                total_I += patches[pid].N_I_abs;
                total_V += patches[pid].N_V_abs;
                total_area += patches[pid].area_A2;
            }
        }
        if (total_area <= 1e-6) continue;

        // Largest remainder redistribution for N_I
        if (total_I > 0) {
            struct RemItem { uint32_t pid; double rem; };
            std::vector<RemItem> rems;
            int sum_base_I = 0;
            for (uint32_t pid : facet.patch_ids) {
                if (pid >= patches.size()) continue;
                double cur_I = patches[pid].N_I_abs;
                double target_I = total_I * (patches[pid].area_A2 / total_area);
                double relaxed_I = cur_I + diff_factor * (target_I - cur_I);
                int base_I = static_cast<int>(std::floor(relaxed_I));
                patches[pid].N_I_abs = base_I;
                sum_base_I += base_I;
                rems.push_back({pid, relaxed_I - base_I});
            }
            int shortfall_I = total_I - sum_base_I;
            std::sort(rems.begin(), rems.end(), [](const RemItem& a, const RemItem& b) {
                return a.rem > b.rem;
            });
            for (int k = 0; k < shortfall_I && k < static_cast<int>(rems.size()); ++k) {
                patches[rems[k].pid].N_I_abs++;
            }
        }

        // Largest remainder redistribution for N_V
        if (total_V > 0) {
            struct RemItem { uint32_t pid; double rem; };
            std::vector<RemItem> rems;
            int sum_base_V = 0;
            for (uint32_t pid : facet.patch_ids) {
                if (pid >= patches.size()) continue;
                double cur_V = patches[pid].N_V_abs;
                double target_V = total_V * (patches[pid].area_A2 / total_area);
                double relaxed_V = cur_V + diff_factor * (target_V - cur_V);
                int base_V = static_cast<int>(std::floor(relaxed_V));
                patches[pid].N_V_abs = base_V;
                sum_base_V += base_V;
                rems.push_back({pid, relaxed_V - base_V});
            }
            int shortfall_V = total_V - sum_base_V;
            std::sort(rems.begin(), rems.end(), [](const RemItem& a, const RemItem& b) {
                return a.rem > b.rem;
            });
            for (int k = 0; k < shortfall_V && k < static_cast<int>(rems.size()); ++k) {
                patches[rems[k].pid].N_V_abs++;
            }
        }

        // Intra-patch self-healing after redistribution (maintains mass conservation!)
        for (uint32_t pid : facet.patch_ids) {
            if (pid < patches.size()) {
                if (patches[pid].N_I_abs > 0 && patches[pid].N_V_abs > 0) {
                    int recomb = std::min(patches[pid].N_I_abs, patches[pid].N_V_abs);
                    patches[pid].N_I_abs -= recomb;
                    patches[pid].N_V_abs -= recomb;
                }
            }
        }
    }
}

std::vector<GrainBoundaryStateRegistry::EmittedLoop> GrainBoundaryStateRegistry::emit_loops_bai(
    double temperature_K, 
    double delta_t, 
    const PolyCrystalTopology& topology,
    double a0,
    double nu0,
    LatticeType lattice_type
) {
    std::vector<EmittedLoop> emitted;
    if (temperature_K <= 0.0 || delta_t <= 0.0 || nu0 <= 0.0) return emitted;

    const double kB = 8.617333262e-5; // eV / K
    const double E_emit = 0.35;       // eV (Bai et al. Science 2010)
    const double rho_emit_crit = 0.05; // atoms / A^2

    double exp_arg = -E_emit / (kB * std::max(1.0, temperature_K));
    double rate = (exp_arg < -70.0) ? 0.0 : (nu0 * std::exp(exp_arg));
    double p_emit = (rate * delta_t > 50.0) ? 0.999 : (1.0 - std::exp(-rate * delta_t));
    p_emit = std::clamp(p_emit, 0.0, 0.999);
    if (p_emit <= 1e-12) return emitted;

    for (auto& p : patches) {
        if (p.N_I_abs < 4) continue;
        double rho_excess = p.get_rho_excess();
        if (rho_excess < rho_emit_crit) continue;

        double u = (rand() % 10000) / 10000.0;
        if (u < p_emit) {
            int loop_size = 4 + (rand() % 4); // 4 to 7 atoms
            if (loop_size > p.N_I_abs) loop_size = p.N_I_abs;
            if (loop_size < 4) continue;

            // Pick an active target grain before deducting emitted loop atoms
            bool gi_active = (p.grain_i >= 0 && p.grain_i < topology.num_grains() && topology.get_seed(p.grain_i).is_active);
            bool gj_active = (p.grain_j >= 0 && p.grain_j < topology.num_grains() && topology.get_seed(p.grain_j).is_active);
            if (!gi_active && !gj_active) continue;

            int target_grain = p.grain_i;
            if (gi_active && gj_active) {
                target_grain = ((rand() % 2) == 0) ? p.grain_i : p.grain_j;
            } else if (gj_active) {
                target_grain = p.grain_j;
            }

            p.N_I_abs -= loop_size;

            // Compute nudge direction into target grain
            Vector3D seed_pos = topology.get_seed(target_grain).pos;
            Vector3D dir_into_grain = (seed_pos - p.centroid).normalized();
            if (dir_into_grain.length() < 1e-3) dir_into_grain = Vector3D{1.0, 0.0, 0.0};
            Vector3D emit_pos = p.centroid + dir_into_grain * (1.5 * a0);
            if (emit_pos.x < 0.25 * a0) emit_pos.x = 0.25 * a0;

            // Crystallographic glissile Burgers vector in local grain frame rotated to global
            const Matrix3x3& Rg = topology.get_seed(target_grain).R_g;
            Vector3D b_loc;
            if (lattice_type == LatticeType::FCC || lattice_type == LatticeType::DIAMOND) {
                b_loc = Vector3D{1.0, 1.0, 0.0}.normalized() * (a0 / std::sqrt(2.0));
            } else if (lattice_type == LatticeType::HCP) {
                b_loc = Vector3D{1.0, 0.0, 0.0} * a0; // <a> 1/3<11-20>
            } else {
                b_loc = Vector3D{1.0, 1.0, 1.0}.normalized() * (a0 * std::sqrt(3.0) / 2.0);
            }
            Vector3D b_glob = Rg * b_loc;

            emitted.push_back(EmittedLoop{target_grain, emit_pos, b_glob, loop_size});
        }
    }
    return emitted;
}

void GrainBoundaryStateRegistry::export_gb_patches_table(
    const PolyCrystalTopology& topology,
    const std::string& filename,
    double rho_sat
) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;

    int num_g = topology.num_grains();
    Vector3D box_start = topology.get_box_start();
    Vector3D box_end = topology.get_box_end();
    Vector3D box_size = topology.get_box_size();

    out << "# patch_id grain_i grain_j x_proj y_proj z_proj nx ny nz area_A2 N_I_abs N_V_abs net_excess rho_excess_A2 eta_sink csl_sigma s_gb_nm2\n"
        << std::fixed << std::setprecision(8)
        << "# box_start: " << box_start.x << " " << box_start.y << " " << box_start.z << "\n"
        << "# box_end: " << box_end.x << " " << box_end.y << " " << box_end.z << "\n";

    for (const auto& p : patches) {
        int gi = p.grain_i;
        int gj = p.grain_j;
        if (gi < 0 || gi >= num_g || gj < 0 || gj >= num_g) continue;
        const auto& si = topology.get_seed(gi);
        const auto& sj = topology.get_seed(gj);
        if (!si.is_active || !sj.is_active) continue;

        Vector3D d_ij = topology.apply_pbc_displacement(si.pos, sj.pos);
        double dist = d_ij.length();
        Vector3D n_ij = (dist > 1e-6) ? (d_ij * (1.0 / dist)) : Vector3D{1.0, 0.0, 0.0};
        double h_ij = (dist > 1e-6) ? ((dist * dist + si.weight - sj.weight) / (2.0 * dist)) : 0.0;

        Vector3D u = topology.apply_pbc_displacement(si.pos, p.centroid);
        double d_perp = h_ij - u.dot(n_ij);
        Vector3D c_proj = p.centroid + n_ij * d_perp;

        if (box_size.x > 1e-6) {
            c_proj.x = std::clamp(c_proj.x, box_start.x, box_end.x);
        }
        if (box_size.y > 1e-6) {
            double wy = std::fmod(c_proj.y - box_start.y, box_size.y);
            if (wy < 0.0) wy += box_size.y;
            c_proj.y = box_start.y + wy;
        }
        if (box_size.z > 1e-6) {
            double wz = std::fmod(c_proj.z - box_start.z, box_size.z);
            if (wz < 0.0) wz += box_size.z;
            c_proj.z = box_start.z + wz;
        }

        int net_excess = p.N_I_abs - p.N_V_abs;
        double rho_excess = p.get_rho_excess();
        double eta_sink = p.get_sink_efficiency(rho_sat);

        out << p.patch_id << " " << gi << " " << gj << " "
            << std::fixed << std::setprecision(6)
            << c_proj.x << " " << c_proj.y << " " << c_proj.z << " "
            << n_ij.x << " " << n_ij.y << " " << n_ij.z << " "
            << p.area_A2 << " " << p.N_I_abs << " " << p.N_V_abs << " " << net_excess << " "
            << std::scientific << std::setprecision(6) << rho_excess << " "
            << std::fixed << std::setprecision(6) << eta_sink << " "
            << static_cast<int>(p.csl_sigma) << " " << p.s_gb_nm2 << "\n";
    }
}
