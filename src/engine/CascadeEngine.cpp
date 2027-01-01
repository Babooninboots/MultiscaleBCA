#include <cassert>
#include <unordered_map>
#include <unordered_set>
#include <queue>
#include "CascadeEngine.hpp"
#include "BoundaryManager.hpp"
#include "CrossEventOverlapEngine.hpp"
#include "TemporalEvolutionManager.hpp"
#include "HeliumKineticsManager.hpp"
#include "DoseTallyEngine.hpp"
#include "../physics/Scattering.hpp"
#include "../physics/ElectronicStopping.hpp"
#include "../core/MaterialDatabase.hpp"
#include "../core/EdTensor.hpp"
#include "ClusterDistributionEngine.hpp"
#include "../target/PolycrystallineTarget.hpp"
#include <stack>
#include <cmath>
#include <iostream>
#include <fstream>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <map>
#include <iomanip>
#include <filesystem>

namespace {
// Front-surface barrier refraction, backscattering & sputtering check (Sigmund, Phys. Rev. 184, 1969).
// Supports both legacy planar surface (u = 0, surf_field == nullptr) and 2D dynamic height field u = h(v, w).
// Returns true if the particle escapes into vacuum (depth_below < 0) and terminates trajectory tracking.
bool handle_front_surface_crossing(
    Particle& p,
    const Vector3D& u_axis,
    double U_s,
    double min_vac_depth_A,
    CascadeSurfaceRecord* surface_rec,
    const SurfaceHeightField* surf_field = nullptr,
    const PolyCrystalTopology* poly_topo = nullptr,
    LatticeType lattice_type = LatticeType::BCC,
    double diff_sputter_amp = 0.0,
    const AmorphizationField* amorph_field = nullptr
) {
    double h_loc = surf_field ? surf_field->get_height_A(p.pos) : 0.0;
    double depth_below = p.pos.dot(u_axis) - h_loc;
    Vector3D n_in = surf_field ? surf_field->get_inward_normal(p.pos) : u_axis;
    double u_perp = p.dir.dot(n_in);
    if (depth_below < 0.0 && u_perp < 0.0) {
        if (p.is_primary) {
            if (surface_rec) {
                surface_rec->primary_backscattered = true;
                surface_rec->num_backscattered++;
            }
            return true; // Backscattered primary ion exits front surface into vacuum
        }
        double U_s_eff = U_s;
        if (poly_topo != nullptr && diff_sputter_amp > 1e-9 && !poly_topo->get_seeds().empty()) {
            Vector3D b_start = poly_topo->get_box_start();
            Vector3D b_end = poly_topo->get_box_end();
            Vector3D q_pos = p.origin_pos;
            q_pos.x = std::clamp(q_pos.x, b_start.x + 0.05, std::max(b_start.x + 0.1, b_end.x - 0.05));
            PolyVoxel vox = poly_topo->get_voxel_at(q_pos);
            if (vox.grain_id != INVALID_GRAIN_ID && vox.grain_id < static_cast<uint16_t>(poly_topo->num_grains())) {
                const GrainSeed& seed = poly_topo->get_seed(vox.grain_id);
                Vector3D n_cryst = (seed.R_g_inv * n_in).normalized();
                double phi_ori = 0.0;
                if (lattice_type == LatticeType::HCP) {
                    phi_ori = 2.0 * std::abs(n_cryst.z) - 1.0; // Basal {0001} highest close packing
                } else {
                    double psi = std::pow(n_cryst.x, 4) + std::pow(n_cryst.y, 4) + std::pow(n_cryst.z, 4);
                    if (lattice_type == LatticeType::FCC || lattice_type == LatticeType::DIAMOND) {
                        phi_ori = std::clamp(1.5 * ((2.0 / 3.0) - psi) * 2.0, -1.0, 1.0); // {111} > {110} > {100}
                    } else {
                        phi_ori = std::clamp(2.0 * (0.5 - std::abs(psi - 0.5)) - 1.0, -1.0, 1.0); // BCC {110} densest
                    }
                }
                double fa_surf = amorph_field ? amorph_field->get_surface_fraction(q_pos, h_loc) : 0.0;
                double cryst_weight = std::clamp(1.0 - fa_surf, 0.0, 1.0);
                U_s_eff = U_s * std::clamp(1.0 + diff_sputter_amp * cryst_weight * phi_ori, 0.5, 1.8);
            }
        }
        double E_perp = p.E * (u_perp * u_perp);
        if (E_perp > U_s_eff) {
            p.E -= U_s_eff; // Escapes surface as a sputtered atom
            if (surface_rec) {
                surface_rec->num_sputtered++;
                surface_rec->sputter_exit_positions.push_back(p.pos);
                Vector3D vpos = p.origin_pos;
                if (!surf_field) {
                    double orig_depth = vpos.dot(u_axis);
                    if (orig_depth < min_vac_depth_A) {
                        vpos = vpos + u_axis * (min_vac_depth_A - orig_depth);
                    }
                }
                surface_rec->sputter_vac_positions.push_back(vpos);
            }
            return true;
        }
        p.dir = (p.dir - n_in * (2.0 * u_perp)).normalized(); // Specular reflection across local inward normal
        p.pos = p.pos + u_axis * (-depth_below + (surf_field ? 1.0e-4 : 0.0));
    }
    return false;
}
} // namespace

CascadeEngine::CascadeEngine(const SimulationConfig& config, ITarget* target)
    : config(config), target(target) {}

void CascadeEngine::simulate_cascade(
    int ion_index,
    Particle primary,
    std::vector<double>& primary_depths,
    std::stringstream& traj_ss,
    ThermalSpikeGrid& grid,
    int& gridless_subcascades,
    CascadeSurfaceRecord* surface_rec,
    const SurfaceHeightField* surf_field,
    AmorphizationField* amorph_field,
    const BoundaryManager* bnd_mgr
) {
    std::stack<Particle> stack;
    stack.push(primary);
    
    int next_particle_id = 1;
    bool record = config.record_trajectories && (ion_index < config.max_trajectories);
    
    MaterialProperties target_props = MaterialDatabase::get_properties(target->Z);
    if (config.custom_ed_min > 0.0) {
        target_props.Ed_min = config.custom_ed_min;
    }
    double eff_Us = config.get_effective_surface_binding_eV(target_props);
    auto deposit_nuc = [&](const Vector3D& pos, double E_eV) {
        if (E_eV <= 0.0) return;
        grid.deposit_energy(pos, E_eV);
        if (amorph_field) {
            Vector3D wpos = bnd_mgr ? bnd_mgr->apply_boundary(pos) : pos;
            amorph_field->deposit_nuclear_energy(wpos, E_eV);
        }
    };
    
    double mu = target_props.mu_keV * 1000.0;
    double min_vac_depth_A = 0.25 * config.target_a0;

    Vector3D surface_normal = { (double)config.surface_h, (double)config.surface_k, (double)config.surface_l };
    if (surface_normal.length() < 0.1) surface_normal = {1.0, 0.0, 0.0};
    Vector3D u_axis = surface_normal.normalized();
    const PolycrystallineTarget* poly_target_surf = dynamic_cast<const PolycrystallineTarget*>(target);

    if (primary.E < mu) {
        gridless_subcascades = 1;
    } else {
        gridless_subcascades = 0;
    }

    bool primary_exited = false;

    while (!stack.empty()) {
        Particle p = stack.top();
        stack.pop();
        
        bool was_above_mu = (p.E >= mu);

        if (record) {
            traj_ss << ion_index << " " << p.id << " " << p.parent_id << " " 
                    << p.pos.x << " " << p.pos.y << " " << p.pos.z << " " << p.E << "\n";
        }

        while (p.E > config.E_c) {
            auto partners = target->get_collision_partners(p, mu, config.hot_cross_section_factor);
            double dx = partners[0].dx;

            // 1. Non-local Lindhard-Scharff / Biersack-Varelas electronic stopping along free flight
            if (config.enable_electronic_stopping) {
                double w_loc = std::clamp(config.elec_stop_local_weight, 0.0, 1.0);
                double w_nonloc = 1.0 - w_loc;
                double dE_elec = ElectronicStopping::get_delta_E(
                    p.E, dx, p.Z, target->Z, p.M, target->M, target->atomic_density_A3,
                    w_nonloc, config.elec_stop_z1_scale
                );
                p.E -= dE_elec;
            }

            if (p.E <= config.E_c) {
                if (p.E > 0.0) deposit_nuc(p.pos, p.E);
                if (was_above_mu && p.E < mu) {
                    gridless_subcascades++;
                    was_above_mu = false;
                }
                break;
            }

            if (partners[0].is_empty_step) {
                p.pos += p.dir * dx;
                if (handle_front_surface_crossing(p, u_axis, eff_Us, min_vac_depth_A, surface_rec, surf_field,
                                                  poly_target_surf ? &poly_target_surf->get_topology() : nullptr,
                                                  target_props.type, config.surface_diff_sputter_amp, amorph_field)) {
                    if (p.is_primary) primary_exited = true;
                    break;
                }
                if (record) {
                    traj_ss << ion_index << " " << p.id << " " << p.parent_id << " " 
                            << p.pos.x << " " << p.pos.y << " " << p.pos.z << " " << p.E << "\n";
                }
                continue;
            }

            // Orthonormal basis (u, v, w) around incoming particle direction
            Vector3D u = p.dir;
            Vector3D v = (std::abs(u.x) > 0.9) ? Vector3D{0, 1, 0} : Vector3D{1, 0, 0};
            Vector3D w = u.cross(v).normalized();
            v = w.cross(u).normalized();

            double E_in = p.E;
            double mass_ratio = p.M / target->M;
            std::vector<CollisionKinematics> kins(partners.size());
            std::vector<double> dE_locals(partners.size(), 0.0);

            double sum_T = 0.0;
            double sum_dE_loc = 0.0;
            double sum_tau_shift = 0.0;

            for (size_t k = 0; k < partners.size(); ++k) {
                kins[k] = Scattering::collision_kinematics(E_in, partners[k].b, p.Z, target->Z, p.M, target->M);
                if (config.enable_electronic_stopping) {
                    double w_loc = std::clamp(config.elec_stop_local_weight, 0.0, 1.0);
                    dE_locals[k] = ElectronicStopping::get_local_oen_robinson_loss(
                        E_in, kins[k].rmin, p.Z, target->Z, p.M,
                        w_loc, config.elec_stop_or_alpha, config.elec_stop_z1_scale
                    );
                }
                sum_T += kins[k].T;
                sum_dE_loc += dE_locals[k];
                sum_tau_shift += kins[k].tau * std::cos(0.5 * kins[k].theta_cm);
            }

            // Enforce strict energy conservation across simultaneous multi-body encounters
            double total_loss = sum_T + sum_dE_loc;
            double loss_scale = (total_loss > E_in && total_loss > 0.0) ? (0.9999 * E_in / total_loss) : 1.0;

            // Classical time-integral shift (Robinson & Torrens, 1974)
            double avg_tau_shift = sum_tau_shift / static_cast<double>(partners.size());
            double effective_dx = std::max(0.05 * dx, dx - avg_tau_shift);
            p.pos += p.dir * effective_dx;

            if (handle_front_surface_crossing(p, u_axis, eff_Us, min_vac_depth_A, surface_rec, surf_field,
                                              poly_target_surf ? &poly_target_surf->get_topology() : nullptr,
                                              target_props.type, config.surface_diff_sputter_amp, amorph_field)) {
                if (p.is_primary) primary_exited = true;
                break;
            }

            if (record) {
                traj_ss << ion_index << " " << p.id << " " << p.parent_id << " " 
                        << p.pos.x << " " << p.pos.y << " " << p.pos.z << " " << p.E << "\n";
            }

            // MARLOWE vector momentum superposition for simultaneous ring collisions
            Vector3D net_dir = u;
            for (size_t k = 0; k < partners.size(); ++k) {
                double theta_cm = kins[k].theta_cm;
                double theta_lab = std::atan2(std::sin(theta_cm), std::cos(theta_cm) + mass_ratio);
                double phi = partners[k].phi;

                net_dir = net_dir
                        + u * (std::cos(theta_lab) - 1.0)
                        + v * (std::sin(theta_lab) * std::cos(phi))
                        + w * (std::sin(theta_lab) * std::sin(phi));
            }
            if (net_dir.length() > 1e-12) {
                p.dir = net_dir.normalized();
            } else {
                p.dir = u * -1.0;
            }

            p.E -= total_loss * loss_scale;

            if (was_above_mu && p.E < mu) {
                gridless_subcascades++;
                was_above_mu = false;
            }

            // Spawn secondary recoils at exact struck lattice sites with lattice binding energy partitioning
            for (size_t k = 0; k < partners.size(); ++k) {
                double T_k = kins[k].T * loss_scale;
                double theta_cm = kins[k].theta_cm;
                double phi = partners[k].phi;

                double theta_recoil = std::atan2(std::sin(theta_cm), 1.0 - std::cos(theta_cm));
                Vector3D rec_dir = u * std::cos(theta_recoil) + 
                                   v * std::sin(theta_recoil) * std::cos(phi + M_PI) + 
                                   w * std::sin(theta_recoil) * std::sin(phi + M_PI);
                rec_dir = rec_dir.normalized();

                Vector3D eff_rec_dir = rec_dir;
                double ed_scale_factor = 1.0;
                const Vector3D& birth_pos = partners[k].atom_pos;

                PolycrystallineTarget* poly_target = dynamic_cast<PolycrystallineTarget*>(target);
                if (poly_target) {
                    PolyVoxel vox = poly_target->get_topology().get_voxel_at(birth_pos);
                    uint16_t gid = vox.grain_id;
                    if (gid < poly_target->get_topology().num_grains()) {
                        const GrainSeed& seed = poly_target->get_topology().get_seed(gid);
                        eff_rec_dir = (seed.R_g_inv * rec_dir).normalized();

                        if (vox.is_gb_voxel) {
                            double misorientation = vox.get_misorientation_deg();
                            double scale = std::sin(0.5 * M_PI * std::min(1.0, misorientation / 15.0));
                            ed_scale_factor = 1.0 - (1.0 - config.gb_ed_scale) * scale;
                        }
                    }
                }

                double dynamic_Ed = target_props.Ed_min
                                  * EdTensor::get_normalized_Ed(target_props.type, eff_rec_dir, partners[k].sublattice_parity)
                                  * ed_scale_factor;

                if (T_k > dynamic_Ed) {
                    grid.deposit_ballistic_displacement(birth_pos);
                    if (surface_rec) {
                        surface_rec->num_ballistic_displacements += 1;
                    }
                    // Lattice binding energy E_b expended locally to break site bonds (Robinson & Torrens, 1974)
                    double E_b = std::min(target_props.E_coh, dynamic_Ed);
                    deposit_nuc(birth_pos, E_b);

                    double E_recoil = T_k - E_b;
                    if (E_recoil > config.E_c) {
                        Particle secondary(target->Z, target->M, E_recoil, birth_pos, rec_dir, false, next_particle_id++, p.id);

                        if (was_above_mu && E_recoil < mu) {
                            gridless_subcascades++;
                        }

                        stack.push(secondary);
                    } else {
                        deposit_nuc(birth_pos, E_recoil);
                    }
                } else {
                    deposit_nuc(birth_pos, T_k);
                }
            }
        }

        if (p.is_primary) {
            double final_depth = surf_field ? surf_field->get_depth_below_surface_A(p.pos) : p.pos.dot(u_axis);
            if (!primary_exited) {
                primary_depths.push_back(std::max(0.0, final_depth));
                if (surface_rec) {
                    surface_rec->primary_backscattered = false;
                    surface_rec->primary_stop_pos = p.pos;
                    surface_rec->primary_depth_A = std::max(0.0, final_depth);
                    surface_rec->primary_final_E = std::max(0.0, p.E);
                }
            }
        }
    }
}

std::vector<double> CascadeEngine::run() {
    std::vector<double> primary_depths;
    primary_depths.reserve(config.num_ions);
    
    std::ofstream traj_file;
    if (config.record_trajectories) {
        traj_file.open("trajectories.txt");
        traj_file << "ion_index particle_id parent_id x y z E\n";
    }
    
    std::ofstream subdomains_file("subdomains.txt");
    subdomains_file << "ion_index grid_subdomains gridless_subdomains volume energy\n";
    std::ofstream sub_morph_file("subdomain_morphology.txt");
    sub_morph_file << "ion_index sub_id energy_eV volume_A3 area_A2 num_centers centroid_x centroid_y centroid_z Rs_A d_nn_A xi_nn d_intra_nn_mean_A d_intra_nn_med_A vacancies interstitials\n";
    std::ofstream sub_intra_file("subdomain_intra_distances.txt");
    sub_intra_file << "ion_index sub_id center_id energy_eV Rs_A d_intra_nn_A\n";
    std::ofstream sub_centers_file("subdomain_centers.txt");
    sub_centers_file << "ion_index sub_id center_id x_A y_A z_A energy_eV Rs_A d_intra_nn_A\n";
    std::ofstream sub_inter_file("subdomain_inter_distances.txt");
    sub_inter_file << "ion_index sub1_id sub2_id E1_eV E2_eV Rs1_A Rs2_A d_inter_A xi\n";
    std::ofstream cascade_overlap_file("cascade_overlap.txt");
    cascade_overlap_file << "ion_index num_subdomains vol_core_overlap_A3 vol_acoustic_overlap_A3 total_volume_A3\n";
    std::ofstream ion_defects_file("ion_defects.txt");
    ion_defects_file << "ion_index vacancies interstitials\n";
    std::ofstream ion_clusters_file("ion_clusters.txt");
    ion_clusters_file << "ion_index max_vac_cluster max_int_cluster frac_vac_clustered frac_int_clustered\n";

    Vector3D surface_normal = { (double)config.surface_h, (double)config.surface_k, (double)config.surface_l };
    if (surface_normal.length() < 0.1) surface_normal = {1.0, 0.0, 0.0};
    surface_normal = surface_normal.normalized();
    
    Vector3D u_axis = surface_normal;
    Vector3D v_axis;
    if (std::abs(u_axis.x) > 0.9) v_axis = {0, 1, 0};
    else v_axis = {1, 0, 0};
    Vector3D w_axis = u_axis.cross(v_axis).normalized();
    v_axis = w_axis.cross(u_axis).normalized();
    
    double th = config.incident_angle_deg * M_PI / 180.0;
    double ph = config.azimuth_angle_deg * M_PI / 180.0;
    
    Vector3D beam_dir = u_axis * std::cos(th) + v_axis * std::sin(th) * std::cos(ph) + w_axis * std::sin(th) * std::sin(ph);
    beam_dir = beam_dir.normalized();

    std::vector<Vector3D> start_positions(config.num_ions);
    for (int i = 0; i < config.num_ions; ++i) {
        if (config.planar_emission) {
            double v_rand = ((rand() % 10000 / 10000.0) - 0.5) * config.planar_emission_length;
            double w_rand = ((rand() % 10000 / 10000.0) - 0.5) * config.planar_emission_length;
            start_positions[i] = v_axis * v_rand + w_axis * w_rand;
        } else {
            start_positions[i] = {config.point_emission_x, config.point_emission_y, config.point_emission_z};
        }
    }

    int ions_finished = 0;
    std::map<int, std::pair<double, double>> global_defects;
    std::map<int, double> global_damage_energy;
    std::map<int, int> global_vac_clusters;
    std::map<int, int> global_int_clusters; // <vacancies, interstitials>

    #pragma omp parallel for
    for (int i = 0; i < config.num_ions; ++i) {
        unsigned int seed_val = (config.has_rng_seed ? (config.rng_seed + 12345u) : 12345u) + i * 1999u;
        if (config.has_rng_seed) {
            target->seed_thread_rng(config.rng_seed * 2654435761u + static_cast<uint32_t>(i) * 1013904223u + 42u);
        }
        auto get_rand = [&]() {
            seed_val = (1103515245 * seed_val + 12345) & 0x7fffffff;
            return static_cast<double>(seed_val) / 2147483648.0;
        };
        int proj_Z = (config.ion_Z > 0) ? config.ion_Z : target->Z;
        double proj_M = (config.ion_M > 0.0)
                      ? config.ion_M
                      : ((config.ion_Z > 0 && MaterialDatabase::has_element(config.ion_Z))
                            ? MaterialDatabase::get_properties(config.ion_Z).M
                            : target->M);
        Particle primary(proj_Z, proj_M, config.incident_energy, start_positions[i], beam_dir, true, 0, -1);
        std::vector<double> local_depths;
        std::stringstream local_ss;
        
        MaterialProperties target_props = MaterialDatabase::get_properties(target->Z);
        
        ThermalSpikeGrid grid(
            config.target_a0,
            target->atomic_density_A3,
            target_props.Tm,
            config.temperature_K,
            target_props.latent_heat_eV,
            config.get_effective_eta_eph(target_props)
        );
        PolycrystallineTarget* poly_target = dynamic_cast<PolycrystallineTarget*>(target);
        if (poly_target) {
            grid.set_poly_topology(&poly_target->get_topology(), config.gb_melt_factor, config.gb_kapitza_alpha_perp, config.gb_wetting_alpha_para);
        }
        
        int gridless_subcascades = 0;
        CascadeSurfaceRecord single_surf_rec;
        simulate_cascade(i, primary, local_depths, local_ss, grid, gridless_subcascades, &single_surf_rec);
        
        double mu = target_props.mu_keV * 1000.0;
        std::vector<Subcascade> subdomains = grid.analyze_subdomains(1.0 * mu);
        if (config.num_ions <= 5) {
            grid.export_cells(i, "molten_cells_" + std::to_string(i) + ".txt");
        }
        
        std::map<int, std::pair<double, double>> local_defects;
        double Ed = target_props.Ed_avg;
        double Ed_min = target_props.Ed_min;
        int rem_ballistic_disp_single = single_surf_rec.num_ballistic_displacements;
        
        std::unordered_map<GridIndex, int> ion_vac_grid;
        std::unordered_map<GridIndex, int> ion_int_grid;

        std::map<Subcascade*, int> sub_vacancies;
        std::map<Subcascade*, int> sub_interstitials;
        std::map<Subcascade*, int> sub_nrt_cap;
        
        const bool has_directional_ed = (target_props.type == LatticeType::BCC ||
                                         target_props.type == LatticeType::FCC ||
                                         target_props.type == LatticeType::DIAMOND);

        for (auto& sub : subdomains) {
            double Td = sub.energy;
            double Nd_raw = 0.0;
            double N_nrt_sub = (Td < Ed) ? 0.0 : ((Td < 2.5 * Ed) ? 1.0 : (0.8 * Td / (2.0 * Ed)));
            
            if (rem_ballistic_disp_single <= 0 || Td < Ed_min) {
                Nd_raw = 0.0;
            } else if (Td < Ed) {
                // Plan C: Near-threshold [Ed_min, Ed_avg) gated strictly by LOCAL ballistic displacements
                if (sub.ballistic_displacements > 0) {
                    if (has_directional_ed) {
                        Nd_raw = 1.0; // Directional Ed(u) already filtered in BCA collision loop
                    } else {
                        double denom = std::max(1e-6, Ed - Ed_min);
                        Nd_raw = std::clamp((Td - Ed_min) / denom, 0.0, 1.0);
                    }
                    N_nrt_sub = std::max(N_nrt_sub, 1.0);
                } else {
                    Nd_raw = 0.0;
                }
            } else if (Td < 2.5 * Ed) {
                Nd_raw = 1.0;
            } else {
                double term1 = std::pow(2.5 * Ed, config.b_arcdpa);
                double term2 = std::pow(Td, config.b_arcdpa);
                double xi = (1.0 - config.c_arcdpa) / term1 * term2 + config.c_arcdpa;
                Nd_raw = (0.8 * Td / (2.0 * Ed)) * xi;
            }
            
            int Nd = static_cast<int>(std::floor(Nd_raw));
            double rem = Nd_raw - Nd;
            if (get_rand() < rem) Nd++;
            Nd = std::min(Nd, rem_ballistic_disp_single);
            rem_ballistic_disp_single -= Nd;
            
            sub_vacancies[&sub] = Nd;
            sub_interstitials[&sub] = Nd;
            sub_nrt_cap[&sub] = std::max(Nd, static_cast<int>(std::floor(N_nrt_sub + 1e-9)));
        }
        
        // --- ADVANCED MORPHOLOGY OVERHAUL ---
        
        int max_v_per_cell = static_cast<int>(std::round(target->atomic_density_A3 * std::pow(config.target_a0, 3.0)));
        if (max_v_per_cell < 1) max_v_per_cell = 1;
        int max_i_per_cell = std::max(3, max_v_per_cell);
        
        std::map<GridIndex, std::vector<Subcascade*>> acoustic_shell_occupancy;
        std::map<Subcascade*, int> sub_shell_cell_count;
        std::map<Subcascade*, std::vector<GridIndex>> sub_ov_cells;
        
        // 1. Center Coalescence & Dynamic Shell Generation
        for (auto& sub : subdomains) {
            if (sub.cells.empty() || sub.topological_centers.empty()) continue;
            
            double rho_atomic = target->atomic_density_A3;
            double E_coh = target_props.E_coh;
            double sig_v = config.kv * std::pow(sub.energy / (rho_atomic * E_coh), 1.0/3.0);
            double em_1d = (target_props.E_m_1D > 1e-6) ? target_props.E_m_1D : target_props.E_m;
            double delta_R_glide = config.delta_R_glide_set
                ? config.delta_R_glide
                : ((config.ki > 0.0) ? (config.ki * (config.target_a0 * target_props.Ed_min / em_1d))
                                     : (config.auto_r_glide ? target_props.delta_R_glide_default : 0.0));
            double R_s = sig_v + delta_R_glide;
            double sig_i = (config.b * 1e-6) * target_props.C_s * target_props.Tm;
            
            // Coalesce Topological Centers iteratively (closest-pair priority) until all pairs satisfy D >= coalesce_dist
            double coalesce_dist = std::max(2.0 * sig_v, 2.5 * MaterialDatabase::get_effective_length_scale_A(target_props));
            std::vector<Vector3D> current_pts;
            for (const auto& tc : sub.topological_centers) {
                current_pts.push_back({
                    static_cast<double>(tc.x),
                    static_cast<double>(tc.y),
                    static_cast<double>(tc.z)
                });
            }
            bool changed = true;
            while (changed && current_pts.size() > 1) {
                changed = false;
                double best_dist = coalesce_dist;
                int best_a = -1;
                int best_b = -1;
                for (size_t a = 0; a < current_pts.size(); ++a) {
                    for (size_t b = a + 1; b < current_pts.size(); ++b) {
                        double dx = (current_pts[a].x - current_pts[b].x) * config.target_a0;
                        double dy = (current_pts[a].y - current_pts[b].y) * config.target_a0;
                        double dz = (current_pts[a].z - current_pts[b].z) * config.target_a0;
                        double d = std::sqrt(dx*dx + dy*dy + dz*dz);
                        if (d < best_dist) {
                            best_dist = d;
                            best_a = static_cast<int>(a);
                            best_b = static_cast<int>(b);
                        }
                    }
                }
                if (best_a >= 0 && best_b > best_a) {
                    current_pts[best_a] = (current_pts[best_a] + current_pts[best_b]) * 0.5;
                    current_pts.erase(current_pts.begin() + best_b);
                    changed = true;
                }
            }
            std::vector<GridIndex> merged_centers;
            for (const auto& pt : current_pts) {
                GridIndex gi = {
                    static_cast<int>(std::round(pt.x)),
                    static_cast<int>(std::round(pt.y)),
                    static_cast<int>(std::round(pt.z))
                };
                bool dup = false;
                for (const auto& ex : merged_centers) {
                    if (ex.x == gi.x && ex.y == gi.y && ex.z == gi.z) { dup = true; break; }
                }
                if (!dup) merged_centers.push_back(gi);
            }
            sub.topological_centers = merged_centers;
            
            // Plan A: Generate Dynamic Acoustic Shell using volume-conserving per-lobe radius R_s_lobe = sig_v * K^(-1/3) + delta_R_glide
            if (config.enable_inter_subdomain_overlap && sub.energy > mu && config.overlap_defect_scalar > 0.0) {
                size_t K_lobes_shell = std::max<size_t>(1, sub.topological_centers.size());
                double sig_v_shell = (K_lobes_shell >= 2) ? (sig_v * std::pow(static_cast<double>(K_lobes_shell), -1.0 / 3.0)) : sig_v;
                double R_s_lobe = sig_v_shell + delta_R_glide;
                int search_radius = static_cast<int>(std::ceil((R_s_lobe + 3.0 * sig_i) / config.target_a0));
                int min_x = 1e9, max_x = -1e9, min_y = 1e9, max_y = -1e9, min_z = 1e9, max_z = -1e9;
                for (const auto& c : sub.topological_centers) {
                    if (c.x < min_x) min_x = c.x; if (c.x > max_x) max_x = c.x;
                    if (c.y < min_y) min_y = c.y; if (c.y > max_y) max_y = c.y;
                    if (c.z < min_z) min_z = c.z; if (c.z > max_z) max_z = c.z;
                }
                
                std::unordered_set<GridIndex> core_set(sub.cells.begin(), sub.cells.end());
                double R_s_plus_sq = (R_s_lobe + 3.0 * sig_i) * (R_s_lobe + 3.0 * sig_i);
                double R_s_minus_sq = (R_s_lobe > 3.0 * sig_i) ? (R_s_lobe - 3.0 * sig_i)*(R_s_lobe - 3.0 * sig_i) : 0.0;
                int shell_cnt = 0;
                
                for (int x = min_x - search_radius; x <= max_x + search_radius; ++x) {
                    for (int y = min_y - search_radius; y <= max_y + search_radius; ++y) {
                        for (int z = min_z - search_radius; z <= max_z + search_radius; ++z) {
                            GridIndex cell = {x, y, z};
                            if (core_set.find(cell) != core_set.end()) continue;
                            
                            double sc_x = cell.x * config.target_a0;
                            double sc_y = cell.y * config.target_a0;
                            double sc_z = cell.z * config.target_a0;
                            
                            bool in_shell = false;
                            for (const auto& center : sub.topological_centers) {
                                double dx = sc_x - (center.x * config.target_a0);
                                double dy = sc_y - (center.y * config.target_a0);
                                double dz = sc_z - (center.z * config.target_a0);
                                double d2 = dx*dx + dy*dy + dz*dz;
                                if (d2 <= R_s_plus_sq && d2 >= R_s_minus_sq) {
                                    in_shell = true;
                                    break;
                                }
                            }
                            if (in_shell) {
                                acoustic_shell_occupancy[cell].push_back(&sub);
                                shell_cnt++;
                            }
                        }
                    }
                }
                sub_shell_cell_count[&sub] = shell_cnt;
            }
        }
        
        // 2. Plan A: Collect per-subdomain overlapping shell cells (dimensionless phi_shell applied in Step 3 with NRT ceiling)
        if (config.enable_inter_subdomain_overlap && config.overlap_defect_scalar > 0.0) {
            for (const auto& [cell, subs] : acoustic_shell_occupancy) {
                if (subs.size() >= 2) {
                    for (Subcascade* sp : subs) {
                        sub_ov_cells[sp].push_back(cell);
                    }
                }
            }
        }
        
        // 3. Morphological Placement (Bisecting Planes & Thermal Superposition)
        for (auto& sub : subdomains) {
            if (sub.cells.empty()) continue;
            
            double rho_atomic = target->atomic_density_A3;
            double E_coh = target_props.E_coh;
            double sig_v = config.kv * std::pow(sub.energy / (rho_atomic * E_coh), 1.0/3.0);
            double em_1d = (target_props.E_m_1D > 1e-6) ? target_props.E_m_1D : target_props.E_m;
            double delta_R_glide = config.delta_R_glide_set
                ? config.delta_R_glide
                : ((config.ki > 0.0) ? (config.ki * (config.target_a0 * target_props.Ed_min / em_1d))
                                     : (config.auto_r_glide ? target_props.delta_R_glide_default : 0.0));
            double R_s = sig_v + delta_R_glide;
            double sig_i = (config.b * 1e-6) * target_props.C_s * target_props.Tm;

            size_t K_lobes = std::max<size_t>(1, sub.topological_centers.size());
            double sig_v_lobe = (K_lobes >= 2) ? (sig_v * std::pow(static_cast<double>(K_lobes), -1.0 / 3.0)) : sig_v;
            double eff_glide_lobe = std::max(config.target_a0, delta_R_glide);
            // Anchor pairwise shock-shell boundary on coalesced core radius sig_v (D_AB >= 2*sig_v)
            // so [2*sig_v, 2*R_s_shell) always has non-zero collision width 2*max(delta_R_glide, a0)
            double R_s_shell = sig_v + eff_glide_lobe;
            
            int target_I_shell = sub_interstitials[&sub];
            int target_V_base = sub_vacancies[&sub];
            
            // --- Thermal Core Vacancies & Intra-subdomain Overlap ---
            double overlap_integral = 0.0;
            double w_v_total = 0.0;
            std::map<GridIndex, double> v_weights;
            
            for (const auto& cell : sub.cells) {
                double sc_x = cell.x * config.target_a0;
                double sc_y = cell.y * config.target_a0;
                double sc_z = cell.z * config.target_a0;
                
                double w_sum = 0.0;
                double w_max = 0.0;
                
                for (const auto& center : sub.topological_centers) {
                    double dx = sc_x - (center.x * config.target_a0);
                    double dy = sc_y - (center.y * config.target_a0);
                    double dz = sc_z - (center.z * config.target_a0);
                    double d2 = dx*dx + dy*dy + dz*dz;
                    double w = (sig_v_lobe > 0.0) ? std::exp(-d2 / (2.0 * sig_v_lobe * sig_v_lobe)) : ((d2 == 0.0) ? 1.0 : 0.0);
                    w_sum += w;
                    if (w > w_max) w_max = w;
                }
                
                double overlap = w_sum - w_max;
                overlap_integral += overlap;
                v_weights[cell] = w_sum;
                w_v_total += w_sum;
            }
            
            double phi_intra = (K_lobes >= 2 && w_v_total > 1e-12) ? (overlap_integral / w_v_total) : 0.0;
            int delta_N_max = std::max(0, sub_nrt_cap[&sub] - target_I_shell);
            int N_extra = 0;
            if (config.enable_intra_subdomain_overlap && K_lobes >= 2 && sub.energy > mu && phi_intra > 0.0 && delta_N_max > 0) {
                double gate_raw = std::max(0.0, (sub.energy - mu) / sub.energy);
                double p_gate = (config.intra_mu_gate_power > 0.0) ? config.intra_mu_gate_power : 1.0;
                double mu_gate = std::pow(gate_raw, p_gate);
                double beta_intra = config.intra_overlap_scalar_set
                    ? config.intra_overlap_scalar
                    : (config.intra_overlap_scalar * (config.overlap_defect_scalar / 0.25));
                double n_extra_expect = std::max(0.0, beta_intra * mu_gate * phi_intra * static_cast<double>(target_I_shell));
                int n_extra_floor = static_cast<int>(std::floor(n_extra_expect));
                double rem_extra = n_extra_expect - n_extra_floor;
                N_extra = n_extra_floor + ((get_rand() < rem_extra) ? 1 : 0);
                N_extra = std::min(N_extra, delta_N_max); // Hard NRT ceiling
            }

            // Plan A: Salvage-pool saturated inter-subdomain overlap (p = 1.0, jointly clamped to N_NRT)
            int delta_N_rem = std::max(0, delta_N_max - N_extra);
            int N_extra_inter = 0;
            int N_inter_overflow_I = 0;
            if (config.enable_inter_subdomain_overlap && sub.energy > mu && delta_N_rem > 0 && config.overlap_defect_scalar > 0.0) {
                int v_shell = sub_shell_cell_count[&sub];
                const auto& ov_cells = sub_ov_cells[&sub];
                if (v_shell > 0 && !ov_cells.empty()) {
                    double phi_shell = static_cast<double>(ov_cells.size()) / static_cast<double>(v_shell);
                    double p_inter = (config.inter_mu_gate_power > 0.0) ? config.inter_mu_gate_power : 1.0;
                    double g_mu = std::pow(std::max(0.0, (sub.energy - mu) / sub.energy), p_inter);
                    double kappa = config.inter_overlap_kappa * (config.overlap_defect_scalar / 0.25);
                    double f_inter = 1.0 - std::exp(-kappa * phi_shell);
                    double n_inter_expect = std::max(0.0, g_mu * f_inter * static_cast<double>(delta_N_rem));
                    int n_inter_floor = static_cast<int>(std::floor(n_inter_expect));
                    double rem_inter = n_inter_expect - n_inter_floor;
                    N_extra_inter = n_inter_floor + ((get_rand() < rem_inter) ? 1 : 0);
                    N_extra_inter = std::min(N_extra_inter, delta_N_rem);

                    // Symmetrically deposit N_extra_inter interstitials into this subdomain's overlapping shell cells
                    for (int k_ov = 0; k_ov < N_extra_inter; ++k_ov) {
                        bool placed_ov = false;
                        for (int attempt = 0; attempt < 8; ++attempt) {
                            size_t pick = static_cast<size_t>(get_rand() * ov_cells.size()) % ov_cells.size();
                            const GridIndex& c_ov = ov_cells[pick];
                            if (ion_int_grid[c_ov] < max_i_per_cell) {
                                ion_int_grid[c_ov] += 1;
                                placed_ov = true;
                                break;
                            }
                        }
                        if (!placed_ov) {
                            N_inter_overflow_I++;
                        }
                    }
                }
            }

            int total_target_V = target_V_base + N_extra + N_extra_inter;
            int total_target_I = target_I_shell + N_extra + N_inter_overflow_I;

            if (poly_target) {
                // Phase 2B v2.0: Molten Spike Quench, Thermodynamic Scaling S_GB, and Dual-Step Polarized Partition
                Vector3D c_core{0.0, 0.0, 0.0};
                std::vector<uint32_t> intersecting_patches;
                for (const auto& cell : sub.cells) {
                    Vector3D c_pos{(cell.x + 0.5) * config.target_a0, (cell.y + 0.5) * config.target_a0, (cell.z + 0.5) * config.target_a0};
                    c_core += c_pos;
                    PolyVoxel vox = poly_target->get_topology().get_voxel_at(c_pos);
                    if (vox.is_gb_voxel && vox.patch_id != INVALID_PATCH_ID) {
                        intersecting_patches.push_back(vox.patch_id);
                    }
                }
                c_core = c_core / static_cast<double>(sub.cells.size());

                NearestGBQueryResult gb_query = poly_target->get_topology().get_distance_to_nearest_gb(c_core);
                if (gb_query.found && gb_query.d_offset_A < R_s && R_s > 1e-6) {
                    double d_offset = gb_query.d_offset_A;
                    if (intersecting_patches.empty() && gb_query.patch_id != INVALID_PATCH_ID) {
                        intersecting_patches.push_back(gb_query.patch_id);
                    }

                    double dist_ratio2 = std::min(1.0, (d_offset * d_offset) / (R_s * R_s));
                    double geom_atten = std::max(0.0, 1.0 - dist_ratio2);
                    double L_eff2_A2 = 2.10 * sig_v * sig_v * geom_atten;
                    double delta_barrier = config.gb_barrier_delta0 * dist_ratio2;

                    double mean_eta = 1.0;
                    double mean_s_gb_A2 = poly_target->get_gb_registry().get_facet_s_gb_A2(gb_query.grain_i, gb_query.grain_j);
                    if (!intersecting_patches.empty()) {
                        double sum_e = 0.0;
                        double sum_s = 0.0;
                        for (uint32_t pid : intersecting_patches) {
                            sum_e += poly_target->get_gb_registry().get_sink_efficiency(pid, config.gb_sat_density_A2);
                            sum_s += poly_target->get_gb_registry().get_patch_s_gb_A2(pid);
                        }
                        mean_eta = sum_e / intersecting_patches.size();
                        mean_s_gb_A2 = sum_s / intersecting_patches.size();
                    }

                    int N_GB_extra = 0;
                    if (!intersecting_patches.empty()) {
                        double delta_N_extra = std::max(0.0, L_eff2_A2 * mean_s_gb_A2 - delta_barrier);
                        double N_extra_expect = delta_N_extra * mean_eta;
                        int N_extra_floor = static_cast<int>(std::floor(N_extra_expect));
                        double rem_extra = N_extra_expect - N_extra_floor;
                        N_GB_extra = N_extra_floor + ((get_rand() < rem_extra) ? 1 : 0);
                    }

                    int N_bulk_base = total_target_V;
                    int N_total_FP = N_bulk_base + N_GB_extra;
                    total_target_V = N_total_FP;

                    int N_I_from_bulk = 0;
                    if (!intersecting_patches.empty() && N_bulk_base > 0) {
                        double f_polar = std::min(0.85, geom_atten * mean_eta);
                        double N_from_bulk_expect = f_polar * N_bulk_base;
                        int N_fb_floor = static_cast<int>(std::floor(N_from_bulk_expect));
                        double rem_fb = N_from_bulk_expect - N_fb_floor;
                        N_I_from_bulk = N_fb_floor + ((get_rand() < rem_fb) ? 1 : 0);
                        N_I_from_bulk = std::min(N_bulk_base, N_I_from_bulk);
                    }

                    int N_I_to_GB = N_GB_extra + N_I_from_bulk;
                    total_target_I = N_total_FP - N_I_to_GB;

                    if (N_I_to_GB > 0 && !intersecting_patches.empty()) {
                        #pragma omp critical(gb_absorb)
                        {
                            for (int k = 0; k < N_I_to_GB; ++k) {
                                uint32_t pid = intersecting_patches[k % intersecting_patches.size()];
                                poly_target->get_gb_registry().absorb_interstitial_to_patch(pid, 1);
                            }
                        }
                    }
                }

                // Phase 2B Step 2: Vacancy repulsion at GB
                for (auto& [cell, w] : v_weights) {
                    Vector3D c_pos{(cell.x + 0.5) * config.target_a0, (cell.y + 0.5) * config.target_a0, (cell.z + 0.5) * config.target_a0};
                    if (poly_target->get_topology().get_voxel_at(c_pos).is_gb_voxel) {
                        w *= 0.15;
                    }
                }
                w_v_total = 0.0;
                for (const auto& [cell, w] : v_weights) w_v_total += w;
            }

            sub_vacancies[&sub] = total_target_V;
            sub_interstitials[&sub] = total_target_I;
            
            
            if (w_v_total > 0 && total_target_V > 0) {
                int sampled_v = 0;
                std::vector<std::pair<GridIndex, double>> v_rems;
                for (const auto& [cell, w] : v_weights) {
                    double f = total_target_V * (w / w_v_total);
                    int count = static_cast<int>(std::floor(f));
                    if (get_rand() < f - count) count++;
                    int current_v = ion_vac_grid[cell];
                    if (current_v + count > max_v_per_cell) count = max_v_per_cell - current_v;
                    if (count > 0) { ion_vac_grid[cell] += count; sampled_v += count; }
                    v_rems.push_back({cell, f - count});
                }
                if (sampled_v < total_target_V) {
                    std::sort(v_rems.begin(), v_rems.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
                    int start_idx = 0;
                    while (sampled_v < total_target_V && !v_rems.empty()) {
                        bool added = false;
                        for (size_t j = 0; j < v_rems.size(); ++j) {
                            GridIndex c = v_rems[(start_idx + j) % v_rems.size()].first;
                            if (ion_vac_grid[c] < max_v_per_cell) {
                                ion_vac_grid[c]++; sampled_v++; added = true;
                                start_idx = (start_idx + j + 1) % v_rems.size(); break;
                            }
                        }
                        if (!added) break;
                    }
                } else if (sampled_v > total_target_V) {
                    std::sort(v_rems.begin(), v_rems.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
                    int start_idx = 0;
                    while (sampled_v > total_target_V && !v_rems.empty()) {
                        bool removed = false;
                        for (size_t j = 0; j < v_rems.size(); ++j) {
                            GridIndex c = v_rems[(start_idx + j) % v_rems.size()].first;
                            if (ion_vac_grid[c] > 0) {
                                ion_vac_grid[c]--; sampled_v--; removed = true;
                                start_idx = (start_idx + j + 1) % v_rems.size(); break;
                            }
                        }
                        if (!removed) break;
                    }
                }
            }
            
            // --- Clustered Discrete Interstitial Shell & Overlap Trapping ---
            if (total_target_I > 0 && !sub.topological_centers.empty()) {
                ClusterDistributionEngine dist_engine(target_props.type, config.target_a0, delta_R_glide);

                auto place_cluster_on_grid = [&](int size, const Vector3D& raw_pos) {
                    double depth_u = raw_pos.dot(u_axis);
                    Vector3D pos = (depth_u < 0.25 * config.target_a0)
                        ? (raw_pos + u_axis * (0.25 * config.target_a0 - depth_u))
                        : raw_pos;

                    GridIndex base_cell = {
                        static_cast<int>(std::round(pos.x / config.target_a0)),
                        static_cast<int>(std::round(pos.y / config.target_a0)),
                        static_cast<int>(std::round(pos.z / config.target_a0))
                    };

                    struct CellCandidate {
                        GridIndex idx;
                        double d2;
                    };
                    std::vector<CellCandidate> candidates;
                    int rad = std::max(2, static_cast<int>(std::ceil(std::cbrt(static_cast<double>(size) / 2.0))));
                    for (int dx = -rad; dx <= rad; ++dx) {
                        for (int dy = -rad; dy <= rad; ++dy) {
                            for (int dz = -rad; dz <= rad; ++dz) {
                                double cx = (base_cell.x + dx) * config.target_a0;
                                double cy = (base_cell.y + dy) * config.target_a0;
                                double cz = (base_cell.z + dz) * config.target_a0;
                                double d2 = (cx - pos.x)*(cx - pos.x) + (cy - pos.y)*(cy - pos.y) + (cz - pos.z)*(cz - pos.z);
                                candidates.push_back({{base_cell.x + dx, base_cell.y + dy, base_cell.z + dz}, d2});
                            }
                        }
                    }
                    std::sort(candidates.begin(), candidates.end(), [](const CellCandidate& a, const CellCandidate& b) {
                        return a.d2 < b.d2;
                    });

                    int rem = size;
                    for (const auto& cand : candidates) {
                        if (rem <= 0) break;
                        int curr = ion_int_grid[cand.idx];
                        int space = std::max(0, max_i_per_cell - curr);
                        int add = std::min(rem, space);
                        if (add > 0) {
                            ion_int_grid[cand.idx] += add;
                            rem -= add;
                        }
                    }
                };

                auto deliver_cluster_to_target = [&](int s, const Vector3D& origin_pos, const Vector3D& target_pos) {
                    Vector3D disp = target_pos - origin_pos;
                    double r_val = disp.length();
                    if (poly_target && r_val > 1e-6) {
                        Vector3D dir = disp / r_val;
                        RayCastResult ray = poly_target->get_topology().trace_ray_for_gb(origin_pos, dir, r_val);
                        if (ray.hit) {
                            double mis = poly_target->get_topology().get_misorientation_deg(ray.from_grain, ray.to_grain);
                            if (mis < 15.0 && (r_val - ray.r_hit) > 0.5 * config.target_a0) {
                                double rem_dist = (r_val - ray.r_hit) * std::cos(mis * M_PI / 180.0);
                                place_cluster_on_grid(s, origin_pos + dir * (ray.r_hit + rem_dist));
                            } else {
                                double eta_sink = poly_target->get_gb_registry().get_sink_efficiency(ray.patch_id, config.gb_sat_density_A2);
                                if (get_rand() < eta_sink) {
                                    #pragma omp critical(gb_absorb)
                                    {
                                        poly_target->get_gb_registry().absorb_interstitial_to_patch(ray.patch_id, s);
                                    }
                                } else {
                                    place_cluster_on_grid(s, origin_pos + dir * std::max(0.0, ray.r_hit - 0.5 * config.target_a0));
                                }
                            }
                            return;
                        }
                    }
                    place_cluster_on_grid(s, target_pos);
                };

                int remaining_I = total_target_I;
                std::vector<ExclusionCone> exclusion_cones;

                // Phase 1: Giant clusters formed by intra-subdomain shock-shell intersection on the bisecting plane
                // Decoupled from N_extra > 0 (Calder et al., Philos. Mag. 90, 2010; Sand et al., EPL 103, 2013)
                if (config.enable_intra_subdomain_overlap && sub.topological_centers.size() >= 2 && remaining_I >= 6) {
                    struct CollidingLobePair {
                        size_t a;
                        size_t b;
                        Vector3D cA;
                        Vector3D cB;
                        double distAB;
                        double f_lens;
                    };
                    std::vector<CollidingLobePair> colliding_pairs;
                    double f_lens_sum = 0.0;
                    for (size_t a = 0; a < sub.topological_centers.size(); ++a) {
                        for (size_t b = a + 1; b < sub.topological_centers.size(); ++b) {
                            Vector3D cA = { sub.topological_centers[a].x * config.target_a0,
                                            sub.topological_centers[a].y * config.target_a0,
                                            sub.topological_centers[a].z * config.target_a0 };
                            Vector3D cB = { sub.topological_centers[b].x * config.target_a0,
                                            sub.topological_centers[b].y * config.target_a0,
                                            sub.topological_centers[b].z * config.target_a0 };
                            double distAB = (cB - cA).length();
                            if (distAB < 2.0 * R_s_shell && distAB > 1e-4) {
                                double f_lens = std::min(1.0, std::max(0.0, (2.0 * R_s_shell - distAB) / (2.0 * eff_glide_lobe)));
                                if (f_lens > 1e-4) {
                                    colliding_pairs.push_back({a, b, cA, cB, distAB, f_lens});
                                    f_lens_sum += f_lens;
                                }
                            }
                        }
                    }
                    std::sort(colliding_pairs.begin(), colliding_pairs.end(), [](const CollidingLobePair& x, const CollidingLobePair& y) {
                        return x.distAB < y.distAB;
                    });

                    for (const auto& cp : colliding_pairs) {
                        if (remaining_I < 6) break;

                        double pair_share = (f_lens_sum > 1e-12) ? (cp.f_lens / f_lens_sum) : (1.0 / colliding_pairs.size());
                        int n_extra_pair = static_cast<int>(std::floor(N_extra * pair_share + 0.5));
                        double swept_raw = config.intra_loop_sweep_eta * cp.f_lens * static_cast<double>(total_target_I);
                        int swept_int = static_cast<int>(std::floor(swept_raw));
                        if (get_rand() < (swept_raw - swept_int)) swept_int++;
                        int s_candidate = swept_int + n_extra_pair;

                        // Require genuine shock-front sweep or supercritical extra budget before clamping to loop threshold 6
                        if (s_candidate < 3 && cp.f_lens < 0.20) continue;

                        int s_giant = std::min(remaining_I, std::max(6, s_candidate));
                        if (s_giant > 0) {
                            Vector3D dAB = cp.cB - cp.cA;
                            Vector3D mid = (cp.cA + cp.cB) * 0.5;
                            Vector3D n_axis = dAB.normalized();
                            Vector3D arbitrary = (std::abs(n_axis.x) < 0.8) ? Vector3D{1.0, 0.0, 0.0} : Vector3D{0.0, 1.0, 0.0};
                            Vector3D e1 = n_axis.cross(arbitrary).normalized();
                            Vector3D e2 = n_axis.cross(e1).normalized();
                            double target_r = R_s_shell;
                            double half_d = 0.5 * cp.distAB;
                            double perp_dist = (target_r > half_d) ? std::sqrt(target_r * target_r - half_d * half_d) : 0.0;

                            // Sample azimuthal ring on bisecting plane, preferring sites clear of vacancy core cells
                            double phi0 = 2.0 * M_PI * get_rand();
                            Vector3D pos_giant = mid + (e1 * std::cos(phi0) + e2 * std::sin(phi0)) * perp_dist;
                            int best_vac_neighbors = 1000000;
                            for (int k_az = 0; k_az < 8; ++k_az) {
                                double phi_k = phi0 + k_az * (0.25 * M_PI);
                                Vector3D cand_pos = mid + (e1 * std::cos(phi_k) + e2 * std::sin(phi_k)) * perp_dist;
                                GridIndex gc = {
                                    static_cast<int>(std::round(cand_pos.x / config.target_a0)),
                                    static_cast<int>(std::round(cand_pos.y / config.target_a0)),
                                    static_cast<int>(std::round(cand_pos.z / config.target_a0))
                                };
                                int v_nb = 0;
                                for (int vx = -2; vx <= 2; ++vx) {
                                    for (int vy = -2; vy <= 2; ++vy) {
                                        for (int vz = -2; vz <= 2; ++vz) {
                                            auto vit = ion_vac_grid.find({gc.x + vx, gc.y + vy, gc.z + vz});
                                            if (vit != ion_vac_grid.end() && vit->second > 0) v_nb += vit->second;
                                        }
                                    }
                                }
                                if (v_nb < best_vac_neighbors) {
                                    best_vac_neighbors = v_nb;
                                    pos_giant = cand_pos;
                                    if (v_nb == 0) break;
                                }
                            }

                            deliver_cluster_to_target(s_giant, mid, pos_giant);
                            remaining_I -= s_giant;

                            Vector3D dir_from_A = (pos_giant - cp.cA).normalized();
                            double theta_excl = dist_engine.compute_exclusion_angle(s_giant, target_r);
                            exclusion_cones.push_back({dir_from_A, theta_excl, s_giant});
                            Vector3D dir_from_B = (pos_giant - cp.cB).normalized();
                            exclusion_cones.push_back({dir_from_B, theta_excl, s_giant});
                        }
                    }
                }

                // Phase 2: Partition remaining interstitials via baseline power law around lobe centers
                if (remaining_I > 0) {
                    std::vector<int> clusters = dist_engine.partition_clusters_power_law(remaining_I, get_rand);

                    size_t center_idx = 0;
                    for (int s : clusters) {
                        const auto& center_grid_idx = sub.topological_centers[center_idx % sub.topological_centers.size()];
                        Vector3D center_pos = {
                            center_grid_idx.x * config.target_a0,
                            center_grid_idx.y * config.target_a0,
                            center_grid_idx.z * config.target_a0
                        };
                        center_idx++;

                        double r_val = dist_engine.sample_radius(s, sig_v, get_rand(), get_rand());
                        double theta_excl = dist_engine.compute_exclusion_angle(s, r_val);

                        Vector3D best_dir{1.0, 0.0, 0.0};
                        bool found = false;
                        for (int attempt = 0; attempt < 50; ++attempt) {
                            double costh = 2.0 * get_rand() - 1.0;
                            double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
                            double phi = 2.0 * M_PI * get_rand();
                            Vector3D cand_dir{ sinth * std::cos(phi), sinth * std::sin(phi), costh };

                            if (!ClusterDistributionEngine::is_overlapping(cand_dir, theta_excl, exclusion_cones)) {
                                best_dir = cand_dir;
                                found = true;
                                break;
                            }
                        }

                        if (!found) {
                            double costh = 2.0 * get_rand() - 1.0;
                            double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
                            double phi = 2.0 * M_PI * get_rand();
                            best_dir = { sinth * std::cos(phi), sinth * std::sin(phi), costh };
                        } else {
                            exclusion_cones.push_back({best_dir, theta_excl, s});
                        }

                        Vector3D pos = center_pos + best_dir * r_val;
                        deliver_cluster_to_target(s, center_pos, pos);
                    }
                }
            }
        }
        
        // 3B. Plan B1: Covalent semiconductor single-event sub-molten isolated FP accounting
        // Strictly restricted to single-event run() and COVALENT_SEMICONDUCTOR (zero impact on metals & cumulative v1.1.1)
        if (target_props.bonding == BondingType::COVALENT_SEMICONDUCTOR && rem_ballistic_disp_single > 0) {
            auto submolten_cells = grid.get_submolten_cells();
            if (!submolten_cells.empty()) {
                double E_raw_tot = grid.get_total_raw_energy_eV();
                double E_molten_sum = 0.0;
                for (const auto& sub : subdomains) E_molten_sum += sub.energy;
                double E_rem_cap = std::max(0.0, E_raw_tot - E_molten_sum);

                double E_sub_raw = 0.0;
                for (const auto& [c_idx, e_val] : submolten_cells) E_sub_raw += e_val;
                double alpha_sub = (E_sub_raw > E_rem_cap && E_sub_raw > 1e-12) ? (E_rem_cap / E_sub_raw) : 1.0;

                static const GridIndex nn6_offsets[6] = {
                    {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}
                };
                for (const auto& [cell, e_raw] : submolten_cells) {
                    if (rem_ballistic_disp_single <= 0) break;
                    double Ec = alpha_sub * e_raw;
                    double nd_raw = 0.0;
                    if (Ec < Ed_min) {
                        nd_raw = 0.0;
                    } else if (Ec < Ed) {
                        nd_raw = (Ec - Ed_min) / std::max(1e-6, Ed - Ed_min);
                    } else if (Ec < 2.5 * Ed) {
                        nd_raw = 1.0;
                    } else {
                        double term1 = std::pow(2.5 * Ed, config.b_arcdpa);
                        double term2 = std::pow(Ec, config.b_arcdpa);
                        double xi = (1.0 - config.c_arcdpa) / term1 * term2 + config.c_arcdpa;
                        nd_raw = (0.8 * Ec / (2.0 * Ed)) * xi;
                    }
                    int nd = static_cast<int>(std::floor(nd_raw));
                    if (get_rand() < (nd_raw - nd)) nd++;
                    nd = std::min(nd, rem_ballistic_disp_single);
                    if (nd <= 0) continue;

                    int v_avail = std::max(0, max_v_per_cell - ion_vac_grid[cell]);
                    int placed = std::min(nd, v_avail);
                    if (placed <= 0) continue;
                    rem_ballistic_disp_single -= placed;
                    ion_vac_grid[cell] += placed;

                    // Offset interstitial by 1 integer cell (5.43 A > r_SRV = 4.34 A) from cell center so Step 4
                    // grid-SRV {(0,0,0)} does not instantaneously self-annihilate newly displaced isolated FPs
                    for (int k_p = 0; k_p < placed; ++k_p) {
                        int start_d = static_cast<int>(get_rand() * 6.0) % 6;
                        GridIndex target_ic = {cell.x + nn6_offsets[start_d].x, cell.y + nn6_offsets[start_d].y, cell.z + nn6_offsets[start_d].z};
                        for (int attempt = 0; attempt < 6; ++attempt) {
                            const GridIndex& off = nn6_offsets[(start_d + attempt) % 6];
                            GridIndex cand = {cell.x + off.x, cell.y + off.y, cell.z + off.z};
                            if (cand.x >= 0 && ion_int_grid[cand] < max_i_per_cell) {
                                target_ic = cand;
                                break;
                            }
                        }
                        ion_int_grid[target_ic] += 1;
                    }
                }
            }
        }

        // 4. Athermal Spherical Spontaneous Recombination Volume (SRV, closest-pair priority)
        double r_srv = config.get_effective_srv_radius_A(target_props, true) / std::max(0.1, config.target_a0);
        int srv_rad = static_cast<int>(std::ceil(r_srv));
        double r_srv_sq = r_srv * r_srv;
        std::vector<GridIndex> srv_offsets;
        for (int dx = -srv_rad; dx <= srv_rad; ++dx) {
            for (int dy = -srv_rad; dy <= srv_rad; ++dy) {
                for (int dz = -srv_rad; dz <= srv_rad; ++dz) {
                    if (dx*dx + dy*dy + dz*dz <= r_srv_sq + 1e-6) {
                        srv_offsets.push_back({dx, dy, dz});
                    }
                }
            }
        }
        std::sort(srv_offsets.begin(), srv_offsets.end(), [](const GridIndex& a, const GridIndex& b) {
            return (a.x*a.x + a.y*a.y + a.z*a.z) < (b.x*b.x + b.y*b.y + b.z*b.z);
        });

        std::vector<GridIndex> int_cells;
        for (const auto& [cell, count] : ion_int_grid) {
            if (count > 0) int_cells.push_back(cell);
        }
        for (const auto& icell : int_cells) {
            int& I = ion_int_grid[icell];
            for (const auto& off : srv_offsets) {
                if (I <= 0) break;
                GridIndex n_cell = {icell.x + off.x, icell.y + off.y, icell.z + off.z};
                auto v_it = ion_vac_grid.find(n_cell);
                if (v_it != ion_vac_grid.end() && v_it->second > 0) {
                    int& V = v_it->second;
                    int annihilate = std::min(I, V);
                    I -= annihilate;
                    V -= annihilate;
                }
            }
        }
        
        // --- 26-WAY CLUSTERING ---
        auto cluster_grid = [&](std::unordered_map<GridIndex, int>& grid, std::map<int, int>& global_clusters) {
            std::unordered_set<GridIndex> visited;
            for (const auto& [cell, count] : grid) {
                if (count > 0 && visited.find(cell) == visited.end()) {
                    int cluster_size = 0;
                    std::queue<GridIndex> q;
                    q.push(cell);
                    visited.insert(cell);
                    
                    while (!q.empty()) {
                        GridIndex curr = q.front();
                        q.pop();
                        cluster_size += grid[curr];
                        
                        for (int dx = -1; dx <= 1; ++dx) {
                            for (int dy = -1; dy <= 1; ++dy) {
                                for (int dz = -1; dz <= 1; ++dz) {
                                    if (dx == 0 && dy == 0 && dz == 0) continue;
                                    GridIndex neighbor = {curr.x + dx, curr.y + dy, curr.z + dz};
                                    if (grid.find(neighbor) != grid.end() && grid[neighbor] > 0 && visited.find(neighbor) == visited.end()) {
                                        visited.insert(neighbor);
                                        q.push(neighbor);
                                    }
                                }
                            }
                        }
                    }
                    if (cluster_size > 0) {
                        global_clusters[cluster_size]++;
                    }
                }
            }
        };
        
        int ion_total_v = 0;
        int ion_total_i = 0;
        for (const auto& [cell, count] : ion_vac_grid) {
            if (count > 0) {
                ion_total_v += count;
                double cx = cell.x * config.target_a0 + config.target_a0 / 2.0;
                double cy = cell.y * config.target_a0 + config.target_a0 / 2.0;
                double cz = cell.z * config.target_a0 + config.target_a0 / 2.0;
                double depth = Vector3D{cx, cy, cz}.dot(u_axis);
                int depth_bin = static_cast<int>(std::floor(depth / config.target_a0));
                local_defects[depth_bin].first += count;
            }
        }
        for (const auto& [cell, count] : ion_int_grid) {
            if (count > 0) {
                ion_total_i += count;
                double cx = cell.x * config.target_a0 + config.target_a0 / 2.0;
                double cy = cell.y * config.target_a0 + config.target_a0 / 2.0;
                double cz = cell.z * config.target_a0 + config.target_a0 / 2.0;
                double depth = Vector3D{cx, cy, cz}.dot(u_axis);
                int depth_bin = static_cast<int>(std::floor(depth / config.target_a0));
                local_defects[depth_bin].second += count;
            }
        }

        std::map<int, int> local_vac_clusters;
        std::map<int, int> local_int_clusters;
        cluster_grid(ion_vac_grid, local_vac_clusters);
        cluster_grid(ion_int_grid, local_int_clusters);

        int max_vac_cluster = 0;
        int clustered_v = 0;
        for (const auto& [s, c] : local_vac_clusters) {
            if (s > max_vac_cluster) max_vac_cluster = s;
            if (s >= 2) clustered_v += s * c;
        }
        double frac_vac_clustered = (ion_total_v > 0) ? (static_cast<double>(clustered_v) / ion_total_v) : 0.0;

        int max_int_cluster = 0;
        int clustered_i = 0;
        for (const auto& [s, c] : local_int_clusters) {
            if (s > max_int_cluster) max_int_cluster = s;
            if (s >= 2) clustered_i += s * c;
        }
        double frac_int_clustered = (ion_total_i > 0) ? (static_cast<double>(clustered_i) / ion_total_i) : 0.0;

        std::map<int, double> local_damage_energy;
        for (const auto& [cell, e_dep] : grid.get_grid()) {
            if (e_dep > 0.0) {
                double cx = cell.x * config.target_a0 + config.target_a0 / 2.0;
                double cy = cell.y * config.target_a0 + config.target_a0 / 2.0;
                double cz = cell.z * config.target_a0 + config.target_a0 / 2.0;
                double depth = Vector3D{cx, cy, cz}.dot(u_axis);
                int depth_bin = static_cast<int>(std::floor(depth / config.target_a0));
                local_damage_energy[depth_bin] += e_dep;
            }
        }

        #pragma omp critical
        {
            primary_depths.insert(primary_depths.end(), local_depths.begin(), local_depths.end());
            if (config.record_trajectories && !local_ss.str().empty()) {
                traj_file << local_ss.str();
            }
            
            ion_defects_file << i << " " << ion_total_v << " " << ion_total_i << "\n";
            ion_clusters_file << i << " " << max_vac_cluster << " " << max_int_cluster << " " << frac_vac_clustered << " " << frac_int_clustered << "\n";
            for (const auto& [s, c] : local_vac_clusters) global_vac_clusters[s] += c;
            for (const auto& [s, c] : local_int_clusters) global_int_clusters[s] += c;

            if (subdomains.empty()) {
                subdomains_file << i << " " << 0 << " " << gridless_subcascades << " " << 0.0 << " " << 0.0 << "\n";
            } else {
                for (const auto& sub : subdomains) {
                    subdomains_file << i << " " << subdomains.size() << " " << gridless_subcascades << " " << sub.volume << " " << sub.energy << "\n";
                }
            }

            // Morphology and separation distance logging
            struct SubMorphData {
                int id;
                double energy;
                double volume;
                double area;
                double Rs;
                Vector3D centroid;
                std::vector<Vector3D> centers;
                std::vector<double> intra_nn_dists;
                double mean_intra_nn;
                double median_intra_nn;
                int calc_vacancies;
                int calc_interstitials;
            };
            std::vector<SubMorphData> morph_list;
            double rho_atomic = target->atomic_density_A3;
            double E_coh = target_props.E_coh;
            
            for (size_t s = 0; s < subdomains.size(); ++s) {
                const auto& sub = subdomains[s];
                if (sub.cells.empty()) continue;
                double cx = 0.0, cy = 0.0, cz = 0.0;
                for (const auto& c : sub.cells) {
                    cx += c.x; cy += c.y; cz += c.z;
                }
                double cell_cnt = static_cast<double>(sub.cells.size());
                Vector3D cent = {
                    (cx / cell_cnt + 0.5) * config.target_a0,
                    (cy / cell_cnt + 0.5) * config.target_a0,
                    (cz / cell_cnt + 0.5) * config.target_a0
                };
                
                double sig_v = config.kv * std::pow(sub.energy / (rho_atomic * E_coh), 1.0 / 3.0);
                double em_1d = (target_props.E_m_1D > 1e-6) ? target_props.E_m_1D : target_props.E_m;
                double delta_R_glide = config.delta_R_glide_set
                    ? config.delta_R_glide
                    : ((config.ki > 0.0) ? (config.ki * (config.target_a0 * target_props.Ed_min / em_1d))
                                         : (config.auto_r_glide ? target_props.delta_R_glide_default : 0.0));
                double Rs = sig_v + delta_R_glide;
                
                double R_eff = std::cbrt((3.0 * sub.volume) / (4.0 * M_PI));
                double area = M_PI * R_eff * R_eff;
                int v_cnt = sub_vacancies.count(const_cast<Subcascade*>(&sub)) ? sub_vacancies[const_cast<Subcascade*>(&sub)] : 0;
                int i_cnt = sub_interstitials.count(const_cast<Subcascade*>(&sub)) ? sub_interstitials[const_cast<Subcascade*>(&sub)] : 0;
                
                std::vector<Vector3D> cent_coords;
                for (const auto& tc : sub.topological_centers) {
                    cent_coords.push_back({
                        (tc.x + 0.5) * config.target_a0,
                        (tc.y + 0.5) * config.target_a0,
                        (tc.z + 0.5) * config.target_a0
                    });
                }
                
                // Compute intra-center nearest neighbor distances (3D Voronoi Delaunay minimum edge)
                std::vector<double> intra_nns;
                double sum_intra_nn = 0.0;
                if (cent_coords.size() >= 2) {
                    for (size_t a = 0; a < cent_coords.size(); ++a) {
                        double min_d = 1e9;
                        for (size_t b = 0; b < cent_coords.size(); ++b) {
                            if (a == b) continue;
                            double d = (cent_coords[a] - cent_coords[b]).length();
                            if (d < min_d) min_d = d;
                        }
                        intra_nns.push_back(min_d);
                        sum_intra_nn += min_d;
                        
                        // Output to sub_intra_file and sub_centers_file
                        sub_intra_file << i << " " << s << " " << a << " " << sub.energy << " " << Rs << " " << min_d << "\n";
                        sub_centers_file << i << " " << s << " " << a << " " 
                                         << cent_coords[a].x << " " << cent_coords[a].y << " " << cent_coords[a].z << " " 
                                         << sub.energy << " " << Rs << " " << min_d << "\n";
                    }
                } else if (cent_coords.size() == 1) {
                    sub_centers_file << i << " " << s << " 0 " 
                                     << cent_coords[0].x << " " << cent_coords[0].y << " " << cent_coords[0].z << " " 
                                     << sub.energy << " " << Rs << " 0.0\n";
                }
                
                double mean_nn = 0.0;
                double med_nn = 0.0;
                if (!intra_nns.empty()) {
                    mean_nn = sum_intra_nn / static_cast<double>(intra_nns.size());
                    std::vector<double> sorted_nns = intra_nns;
                    std::sort(sorted_nns.begin(), sorted_nns.end());
                    size_t n = sorted_nns.size();
                    med_nn = (n % 2 == 1) ? sorted_nns[n / 2] : 0.5 * (sorted_nns[n / 2 - 1] + sorted_nns[n / 2]);
                }
                
                morph_list.push_back({static_cast<int>(s), sub.energy, sub.volume, area, Rs, cent, cent_coords, intra_nns, mean_nn, med_nn, v_cnt, i_cnt});
            }
            
            // Sphere overlap volume lambda
            auto calc_sphere_overlap = [](double r1, double r2, double d) -> double {
                if (d >= r1 + r2) return 0.0;
                if (d <= std::abs(r1 - r2)) {
                    double r_min = std::min(r1, r2);
                    return (4.0 / 3.0) * M_PI * r_min * r_min * r_min;
                }
                double term1 = M_PI * (r1 + r2 - d) * (r1 + r2 - d);
                double term2 = d * d + 2.0 * d * (r1 + r2) - 3.0 * (r1 - r2) * (r1 - r2);
                return (term1 * term2) / (12.0 * d);
            };

            double total_vol_core_overlap = 0.0;
            double total_vol_acoustic_overlap = 0.0;
            double total_subdomain_volume = 0.0;
            double sig_i_elem = (config.b * 1e-6) * target_props.C_s * target_props.Tm;

            for (size_t s = 0; s < morph_list.size(); ++s) {
                total_subdomain_volume += morph_list[s].volume;
            }

            // Inter-subdomain pairwise and nearest-neighbor distances, plus overlap volume
            for (size_t s1 = 0; s1 < morph_list.size(); ++s1) {
                double min_d = 1e9;
                double best_xi = 1e9;
                for (size_t s2 = 0; s2 < morph_list.size(); ++s2) {
                    if (s1 == s2) continue;
                    double d_inter = (morph_list[s1].centroid - morph_list[s2].centroid).length();
                    double sum_Rs = morph_list[s1].Rs + morph_list[s2].Rs;
                    double xi = (sum_Rs > 1e-4) ? (d_inter / sum_Rs) : 1e9;
                    if (d_inter < min_d) {
                        min_d = d_inter;
                        best_xi = xi;
                    }
                    if (s1 < s2) {
                        sub_inter_file << i << " " << morph_list[s1].id << " " << morph_list[s2].id << " " 
                                       << morph_list[s1].energy << " " << morph_list[s2].energy << " " 
                                       << morph_list[s1].Rs << " " << morph_list[s2].Rs << " " 
                                       << d_inter << " " << xi << "\n";
                                       
                        double r1 = morph_list[s1].Rs;
                        double r2 = morph_list[s2].Rs;
                        total_vol_core_overlap += calc_sphere_overlap(r1, r2, d_inter);
                        
                        double r1_ac = r1 + 3.0 * sig_i_elem;
                        double r2_ac = r2 + 3.0 * sig_i_elem;
                        total_vol_acoustic_overlap += calc_sphere_overlap(r1_ac, r2_ac, d_inter);
                    }
                }
                double d_nn = (min_d < 1e8) ? min_d : -1.0;
                double xi_nn = (min_d < 1e8) ? best_xi : -1.0;
                sub_morph_file << i << " " << morph_list[s1].id << " " << morph_list[s1].energy << " " 
                               << morph_list[s1].volume << " " << morph_list[s1].area << " " << morph_list[s1].centers.size() << " " 
                               << morph_list[s1].centroid.x << " " << morph_list[s1].centroid.y << " " << morph_list[s1].centroid.z << " " 
                               << morph_list[s1].Rs << " " << d_nn << " " << xi_nn << " "
                               << morph_list[s1].mean_intra_nn << " " << morph_list[s1].median_intra_nn << " "
                               << morph_list[s1].calc_vacancies << " " << morph_list[s1].calc_interstitials << "\n";
            }
            
            cascade_overlap_file << i << " " << morph_list.size() << " " 
                                 << total_vol_core_overlap << " " 
                                 << total_vol_acoustic_overlap << " " 
                                 << total_subdomain_volume << "\n";
            
            for (const auto& [bin, def] : local_defects) {
                global_defects[bin].first += def.first;
                global_defects[bin].second += def.second;
            }
            for (const auto& [bin, edam] : local_damage_energy) {
                global_damage_energy[bin] += edam;
            }
            
            ions_finished++;
            int step = std::max(1, config.num_ions / 100);
            if (ions_finished % step == 0 || ions_finished == config.num_ions) {
                std::cout << "PROGRESS: " << ions_finished << " / " << config.num_ions << std::endl;
            }
        }
    }

    if (config.record_trajectories) {
        traj_file.close();
    }
    subdomains_file.close();
    sub_morph_file.close();
    sub_intra_file.close();
    sub_centers_file.close();
    sub_inter_file.close();
    cascade_overlap_file.close();
    ion_defects_file.close();
    ion_clusters_file.close();
    
    std::ofstream def_file("defect_profile.txt");
    def_file << "depth_A vacancies interstitials damage_energy_eV\n";
    std::set<int> all_bins;
    for (const auto& [bin, _] : global_defects) all_bins.insert(bin);
    for (const auto& [bin, _] : global_damage_energy) all_bins.insert(bin);
    for (int bin : all_bins) {
        double v_count = global_defects.count(bin) ? global_defects[bin].first : 0.0;
        double i_count = global_defects.count(bin) ? global_defects[bin].second : 0.0;
        double e_dam = global_damage_energy.count(bin) ? global_damage_energy[bin] : 0.0;
        def_file << (bin * config.target_a0 + config.target_a0 / 2.0) << " " << v_count << " " << i_count << " " << e_dam << "\n";
    }
    def_file.close();
    
    std::ofstream clus_file("cluster_distribution.txt");
    clus_file << "size vac_count int_count\n";
    int max_size = 0;
    for (const auto& [s, c] : global_vac_clusters) if (s > max_size) max_size = s;
    for (const auto& [s, c] : global_int_clusters) if (s > max_size) max_size = s;
    
    for (int s = 1; s <= max_size; ++s) {
        int vc = global_vac_clusters.count(s) ? global_vac_clusters[s] : 0;
        int ic = global_int_clusters.count(s) ? global_int_clusters[s] : 0;
        if (vc > 0 || ic > 0) {
            clus_file << s << " " << vc << " " << ic << "\n";
        }
    }
    clus_file.close();

    return primary_depths;
}

void CascadeEngine::run_cumulative(PersistentDefectRegistry& registry, SurfaceStatistics* out_surface_stats) {
    target->set_defect_registry(&registry);
    PolycrystallineTarget* poly_target = dynamic_cast<PolycrystallineTarget*>(target);
    if (poly_target) {
        Vector3D seed_box = poly_target->get_topology().get_box_size();
        config.resolve_poly_box_and_dose_schedule(seed_box.y, seed_box.z);
    }
    BoundaryManager boundary(config);
    MaterialProperties target_props = MaterialDatabase::get_properties(target->Z);
    registry.set_lattice_type(target_props.type);
    registry.set_c0(target_props.c0);
    registry.set_stacking_fault_energy(config.get_effective_sfe_mJ_m2(target_props.Z));
    registry.set_pbc_frame(boundary.is_pbc_active(), boundary.get_Lx(), boundary.get_Ly(),
                           boundary.get_u_axis(), boundary.get_v_axis(), boundary.get_w_axis());
    if (config.custom_ed_min > 0.0) {
        target_props.Ed_min = config.custom_ed_min;
    }

    // Optional 2D dynamic surface height field h(v, w, t) (Option B)
    std::unique_ptr<SurfaceHeightField> surface_field;
    if (config.enable_dynamic_surface) {
        surface_field = std::make_unique<SurfaceHeightField>(
            boundary.get_Lx(), boundary.get_Ly(),
            config.surface_grid_spacing_A,
            boundary.get_u_axis(), boundary.get_v_axis(), boundary.get_w_axis()
        );
        boundary.set_surface_field(surface_field.get());
    }

    // Optional 3D Semiconductor AmorphizationField f_a(x) (Phase 2: COVALENT_SEMICONDUCTOR only)
    std::unique_ptr<AmorphizationField> amorph_field;
    if (target_props.bonding == BondingType::COVALENT_SEMICONDUCTOR && config.enable_amorphization) {
        double am_vox_A = std::max(1.0, config.am_voxel_a0 * config.target_a0);
        amorph_field = std::make_unique<AmorphizationField>(
            boundary.get_Lx(), boundary.get_Ly(),
            am_vox_A,
            boundary.get_u_axis(), boundary.get_v_axis(), boundary.get_w_axis()
        );
        target->set_amorphization_field(amorph_field.get());
    }

    CrossEventOverlapEngine overlap_engine(config, target_props, boundary);
    TemporalEvolutionManager temporal_mgr(config, target_props, boundary);
    if (poly_target) {
        temporal_mgr.set_poly_context(&poly_target->get_topology(), &poly_target->get_gb_registry());
    }
    if (surface_field) {
        temporal_mgr.set_surface_field(surface_field.get());
    }
    if (amorph_field) {
        temporal_mgr.set_amorphization_field(amorph_field.get());
    }
    const int eff_proj_Z_cumul = (config.ion_Z > 0) ? config.ion_Z : target->Z;
    std::unique_ptr<HeliumKineticsManager> helium_mgr;
    if (config.is_he_bubble_active(eff_proj_Z_cumul, target_props)) {
        uint32_t he_seed = config.has_rng_seed ? (config.rng_seed ^ 0x9E3779B9u) : 424242u;
        helium_mgr = std::make_unique<HeliumKineticsManager>(config, target_props, boundary, he_seed);
        temporal_mgr.set_helium_manager(helium_mgr.get());
    }
    double current_eval_temp_K = config.temperature_K;
    DoseTallyEngine tally_engine(config, target_props);

    Vector3D surface_normal = { (double)config.surface_h, (double)config.surface_k, (double)config.surface_l };
    if (surface_normal.length() < 0.1) surface_normal = {1.0, 0.0, 0.0};
    surface_normal = surface_normal.normalized();

    Vector3D u_axis = surface_normal;
    Vector3D v_axis;
    if (std::abs(u_axis.x) > 0.9) v_axis = {0, 1, 0};
    else v_axis = {1, 0, 0};
    Vector3D w_axis = u_axis.cross(v_axis).normalized();
    v_axis = w_axis.cross(u_axis).normalized();

    double th = config.incident_angle_deg * M_PI / 180.0;
    double ph = config.azimuth_angle_deg * M_PI / 180.0;

    Vector3D beam_dir = u_axis * std::cos(th) + v_axis * std::sin(th) * std::cos(ph) + w_axis * std::sin(th) * std::sin(ph);
    beam_dir = beam_dir.normalized();

    std::ofstream dose_log("cumulative_dose_evolution.txt");
    dose_log << "ion dpa_nom vacancies interstitials clusters max_cluster_size delta_rho_uohm_cm fluence_ions_cm2 gb_absorbed_V gb_absorbed_I n_sputtered n_i_surf n_v_surf n_implanted n_backscattered active_depth_A surf_mean_u_A surf_Rq_A surf_Rz_A\n";

    const bool use_viscoelastic_surface =
        (surface_field != nullptr) &&
        (config.surface_rheology != SurfaceRheologyModel::NEWTONIAN_ORCHARD) &&
        (!config.visc_amorph_only || amorph_field != nullptr);
    const bool log_surface_rheology =
        (surface_field != nullptr) && (use_viscoelastic_surface || config.visc_de_target > 0.0 || config.visc_lambda1_s > 0.0);
    std::ofstream rheology_log;
    if (log_surface_rheology) {
        rheology_log.open("cumulative_surface_rheology.txt");
        rheology_log << "ion time_s t_ballistic_s t_spike_s dt_flux_s De_spike De_flux h_eff_A eta0_Pa_s eta_eff_mean_Pa_s Rq_A max_slope tau_rms_GPa N1_rms_GPa N2_rms_GPa elastic_rebound_A max_wi stress_diverged Rp_mean_A R_N sputter_yield gas_retention_frac\n";
    }
    double implanted_depth_sum_A = 0.0;
    int64_t implanted_depth_count = 0;

    double Ed = target_props.Ed_avg;
    double mu = target_props.mu_keV * 1000.0;
    double rho = target->atomic_density_A3;
    if (rho <= 0.0) rho = 0.0848;
    double active_depth_A = poly_target
                          ? std::max(20.0, poly_target->get_topology().get_box_size().x)
                          : std::max(20.0, 10.0 * config.target_a0);
    double control_vol_A3 = boundary.get_control_area_A2() * active_depth_A;
    double atoms_in_control = rho * control_vol_A3;
    temporal_mgr.set_active_depth(active_depth_A);
    double dt_event = boundary.get_calculated_delta_t();

    std::cout << "Starting Cumulative Radiation Simulation:\n"
              << "  Ions: " << config.num_ions << "\n"
              << "  Boundary Mode: " << (boundary.is_pbc_active() ? "PBC Active (Lateral Y, Z; Depth +X Open)" : "Unbounded Open Medium") << "\n"
              << "  Control Footprint: " << boundary.get_Lx() << " x " << boundary.get_Ly() << " A^2\n"
              << "  Delta t per event: " << dt_event << " s\n"
              << "  Target Temperature: " << config.temperature_K << " K\n";
    if (surface_field) {
        std::cout << "  Dynamic 2D Surface Height Field: ACTIVE ("
                  << surface_field->get_Nv() << " x " << surface_field->get_Nw()
                  << " grid, dv=" << surface_field->get_dv() << " A, dw=" << surface_field->get_dw()
                  << " A, sigma=" << config.surface_splat_sigma_A << " A)\n";
    }
    if (helium_mgr) {
        const auto& hp = helium_mgr->get_he_params();
        std::cout << "  Helium Bubble-Defect Kinetics: ACTIVE (Em_He=" << hp.he_em_eV
                  << " eV, Esol_He=" << hp.he_esol_eV << " eV, D0=" << hp.he_d0_A2_s
                  << " A^2/s, TM_bulk=" << (config.he_self_trapping ? hp.he_tm_bulk : 0)
                  << ", elastic_swell=" << (config.he_elastic_swelling ? "ON" : "OFF") << ")\n";
    }
    std::cout << std::endl;

    auto run_surface_defect_sweep = [&]() {
        if (!surface_field) return;
        double omega_host = registry.get_atomic_volume_A3();
        double a_eff = MaterialDatabase::get_effective_length_scale_A(target_props);
        double funnel_r = config.get_effective_funnel_radius_A(target_props);
        auto depth_fn = [&](const Vector3D& pos) {
            return surface_field->get_depth_below_surface_A(pos);
        };
        for (int pass = 0; pass < 2; ++pass) {
            SurfaceSweepResult sw = registry.sweep_defects_above_surface(depth_fn, &u_axis, surface_field->get_max_height_A());
            for (const auto& vp : sw.swept_vac_positions) {
                surface_field->deposit_atom_flux(vp, +1.0, omega_host, config.surface_splat_sigma_A);
            }
            for (const auto& ip : sw.swept_sia_positions) {
                surface_field->deposit_atom_flux(
                    ip, -1.0, omega_host, config.surface_splat_sigma_A,
                    funnel_r,
                    config.surface_funnel_strength,
                    a_eff
                );
            }
            AmorphSweepResult asw{};
            if (amorph_field) {
                asw = amorph_field->sweep_voxels_above_surface(*surface_field, registry, omega_host, config);
            }
            if (helium_mgr) {
                helium_mgr->record_surface_swept_he(static_cast<int64_t>(sw.swept_he_atoms) + asw.swept_he_atoms);
            }
            if (sw.swept_vacancies == 0 && sw.swept_interstitials == 0 && asw.swept_voxels == 0) break;
        }
    };

    auto audit_mass_conservation = [&](const char* phase_label, int64_t expected_ions) {
        int v_reg = registry.count_active_vacancies();
        int i_reg = registry.count_active_interstitials();
        int64_t v_abs = poly_target ? poly_target->get_gb_registry().get_total_absorbed_vacancies() : 0;
        int64_t i_abs = poly_target ? poly_target->get_gb_registry().get_total_absorbed_interstitials() : 0;
        int64_t v_am = amorph_field ? amorph_field->get_total_absorbed_vacancies() : 0;
        int64_t i_am = amorph_field ? amorph_field->get_total_absorbed_interstitials() : 0;
        int64_t n_sp = registry.get_sputtered_atoms();
        int64_t n_is = registry.get_surface_absorbed_interstitials();
        int64_t n_vs = registry.get_surface_absorbed_vacancies();

        bool ok = registry.assert_open_surface_mass_conservation(v_abs, i_abs, v_am, i_am);
        if (poly_target) {
            ok = ok && poly_target->get_gb_registry().assert_mass_conservation(
                v_reg + static_cast<int>(v_am), i_reg + static_cast<int>(i_am),
                static_cast<int>(n_sp), static_cast<int>(n_is), static_cast<int>(n_vs)
            );
        }
        if (!ok) {
            int64_t lhs = (static_cast<int64_t>(v_reg) + v_abs + v_am) - (static_cast<int64_t>(i_reg) + i_abs + i_am);
            int64_t rhs = n_sp + n_is - n_vs;
            std::cerr << "[AUDIT ERROR] " << phase_label << " mass conservation violated: "
                      << "(V_reg=" << v_reg << " + V_GB=" << v_abs << " + V_am=" << v_am
                      << ") - (I_reg=" << i_reg << " + I_GB=" << i_abs << " + I_am=" << i_am << ") = " << lhs
                      << " vs (N_sputtered=" << n_sp << " + N_I_surf=" << n_is << " - N_V_surf=" << n_vs << ") = " << rhs
                      << std::endl;
            std::abort();
        }
        if (config.track_implanted_ions && expected_ions > 0) {
            int64_t tot_beam = registry.get_implanted_ions() + registry.get_backscattered_ions();
            if (tot_beam != expected_ions) {
                std::cerr << "[AUDIT ERROR] " << phase_label << " beam accounting mismatch: "
                          << "implanted(" << registry.get_implanted_ions() << ") + backscattered("
                          << registry.get_backscattered_ions() << ") = " << tot_beam
                          << " vs expected ions = " << expected_ions << std::endl;
                std::abort();
            }
        }
        if (helium_mgr) {
            helium_mgr->sync_released_he(registry, amorph_field.get());
            if (!helium_mgr->assert_helium_conservation(registry, amorph_field.get())) {
                int64_t n_mob = helium_mgr->count_mobile_he();
                int64_t n_ic = helium_mgr->count_int_cluster_he();
                int64_t n_bub = registry.count_cluster_he_atoms();
                int64_t n_am = amorph_field ? amorph_field->get_total_absorbed_he() : 0;
                int64_t tot_he = n_mob + n_ic + n_bub + helium_mgr->get_in_gb() + n_am
                               + helium_mgr->get_outgassed_surface() + helium_mgr->get_backscattered();
                std::cerr << "[AUDIT ERROR] " << phase_label << " helium conservation violated: "
                          << "mob=" << n_mob << " + int_clus=" << n_ic << " + bub=" << n_bub
                          << " + gb=" << helium_mgr->get_in_gb()
                          << " + am=" << n_am << " + outgas=" << helium_mgr->get_outgassed_surface()
                          << " + bs=" << helium_mgr->get_backscattered() << " = " << tot_he
                          << " vs total_he_ions=" << helium_mgr->get_total_he_ions() << std::endl;
                std::abort();
            }
        }
    };

    double cumulative_nominal_dpa = 0.0;
    int ions_since_rebake = 0;

    // Shared Phase 4B weight-perturbation & analytical rebake helper (periodic/displacement trigger or tail settlement)
    auto run_phase4b_step = [&](bool force_apply, double override_disp_a0) {
        if (!poly_target || config.gb_rebake_interval <= 0) return;

        std::vector<double> delta_r2;
        std::vector<int> dissolved_grains;
        double max_delta_r_A = 0.0;
        double atomic_vol = registry.get_atomic_volume_A3();
        double r_min_grain_A = config.get_grain_min_radius_A();

        poly_target->get_gb_registry().calculate_weight_perturbations(
            poly_target->get_topology(),
            atomic_vol,
            1.0, // M_GB mobility
            config.target_a0,
            r_min_grain_A,
            delta_r2,
            dissolved_grains,
            &max_delta_r_A
        );

        double eff_disp_a0 = (override_disp_a0 > 0.0) ? override_disp_a0 : config.gb_rebake_disp_a0;
        bool disp_triggered = (eff_disp_a0 > 0.0) &&
                              ((max_delta_r_A >= eff_disp_a0 * config.target_a0) ||
                               !dissolved_grains.empty());
        bool cap_triggered = (ions_since_rebake >= config.gb_rebake_interval);

        if (!(force_apply || disp_triggered || cap_triggered)) return;

        ions_since_rebake = 0;
        std::vector<int> active_grain_ids;
        for (size_t g = 0; g < delta_r2.size(); ++g) {
            if (std::abs(delta_r2[g]) > 1e-4) {
                active_grain_ids.push_back(static_cast<int>(g));
            }
        }
        for (int dg : dissolved_grains) {
            active_grain_ids.push_back(dg);
        }
        std::sort(active_grain_ids.begin(), active_grain_ids.end());
        active_grain_ids.erase(std::unique(active_grain_ids.begin(), active_grain_ids.end()), active_grain_ids.end());

        if (!active_grain_ids.empty()) {
            poly_target->get_gb_registry().apply_weight_perturbations(
                poly_target->get_topology(),
                delta_r2,
                dissolved_grains
            );
            poly_target->get_topology().incremental_active_shells_rebake(active_grain_ids);

            if (poly_target->get_topology().get_num_patches() > poly_target->get_gb_registry().num_patches()) {
                poly_target->get_gb_registry().sync_new_patches(poly_target->get_topology());
            }
            if (helium_mgr) {
                helium_mgr->sync_after_gb_rebake(registry, &poly_target->get_topology(), &poly_target->get_gb_registry());
            }
        }

        // Post-rebake mass conservation audit check
        audit_mass_conservation("Post-rebake", -1);
    };

    auto export_cumulative_outputs = [&](const std::string& dir_prefix, int64_t ion_step) {
        if (config.tally_mode == "planar") {
            tally_engine.compute_planar_dpa_profile(registry, config.tally_bin_size, boundary.get_control_area_A2(), dir_prefix + "cumulative_planar_dpa.txt");
        } else if (config.tally_mode == "hemisphere") {
            tally_engine.compute_hemispherical_dpa_profile(registry, config.tally_bin_size, {0,0,0}, dir_prefix + "cumulative_radial_dpa.txt");
        } else if (config.tally_mode == "cylindrical") {
            tally_engine.compute_cylindrical_dpa_map(registry, config.tally_bin_size, config.tally_bin_size, dir_prefix + "cumulative_cylindrical_dpa.txt");
        }

        tally_engine.export_cluster_spectrum(registry, dir_prefix + "cumulative_cluster_spectrum.txt");
        registry.export_to_file(dir_prefix + "cumulative_defect_registry.txt");

        if (surface_field) {
            surface_field->export_heightfield_table(dir_prefix + "cumulative_surface_heightfield.txt");
            if (config.export_ovito) {
                surface_field->export_vtk_surface_mesh(dir_prefix + "cumulative_surface_heightfield.vtk");
            }
        }

        if (amorph_field) {
            amorph_field->export_depth_profile(dir_prefix + "cumulative_amorphous_depth.txt", config.am_ingest_thresh);
            if (config.export_ovito) {
                amorph_field->export_3d_vtk_field(dir_prefix + "cumulative_amorphous_field.vtk", surface_field.get());
            }
        }
        if (helium_mgr) {
            helium_mgr->refresh_pressures_and_elastic_swelling(registry, current_eval_temp_K, surface_field.get());
            helium_mgr->export_bubble_table(
                dir_prefix + "cumulative_he_bubbles.txt",
                registry,
                current_eval_temp_K,
                poly_target ? &poly_target->get_topology() : nullptr,
                poly_target ? &poly_target->get_gb_registry() : nullptr
            );
            helium_mgr->export_he_depth_profile(dir_prefix + "cumulative_he_depth.txt", registry, amorph_field.get(), std::max(5.0, config.tally_bin_size));
            helium_mgr->export_tds_curve(dir_prefix + "cumulative_he_tds.txt");
        }
        if (config.export_ovito) {
            registry.export_ovito_defect_table(
                dir_prefix + "cumulative_ovito_defects.txt",
                poly_target ? &poly_target->get_topology() : nullptr,
                u_axis,
                amorph_field.get()
            );
            if (poly_target) {
                poly_target->get_topology().export_evolved_microstructure(dir_prefix + "evolved_poly", &registry, ion_step);
                poly_target->get_gb_registry().export_gb_patches_table(poly_target->get_topology(), dir_prefix + "cumulative_gb_patches.txt", config.gb_sat_density_A2);
            }
        }
    };

    std::ofstream cumul_sub_file;
    std::map<int, double> cumul_damage_energy;
    if (config.export_subdomains) {
        cumul_sub_file.open("cumulative_subdomains.txt");
        cumul_sub_file << "ion_index sub_id depth_x_A r_perp_rel_A cx_A cy_A cz_A energy_eV volume_A3 R_eff_A num_centers Rs_A d_intra_nn_mean_A Nd_base Nd_eff\n";
    }

    const int effective_log_interval = (config.log_interval == 0)
        ? ((config.num_ions > 10000) ? std::max(1, config.num_ions / 2000) : 1)
        : std::max(1, config.log_interval);
    int interval_div_count = 0;
    double interval_tau_peak_GPa = 0.0;
    double interval_max_wi = 0.0;
    double interval_min_ratio = 1.0e30;
    double interval_min_ratio_n1 = 0.0;
    double interval_min_ratio_n2 = 0.0;
    bool interval_has_ratio = false;

    for (int i = 0; i < config.num_ions; ++i) {
        Vector3D start_pos;
        if (boundary.is_pbc_active()) {
            double rx = ((rand() % 10000 / 10000.0) - 0.5) * boundary.get_Lx();
            double ry = ((rand() % 10000 / 10000.0) - 0.5) * boundary.get_Ly();
            start_pos = v_axis * rx + w_axis * ry;
        } else {
            if (config.planar_emission) {
                double rx = ((rand() % 10000 / 10000.0) - 0.5) * config.planar_emission_length;
                double ry = ((rand() % 10000 / 10000.0) - 0.5) * config.planar_emission_length;
                start_pos = v_axis * rx + w_axis * ry;
            } else {
                start_pos = {config.point_emission_x, config.point_emission_y, config.point_emission_z};
            }
        }
        if (surface_field) {
            start_pos = surface_field->trace_beam_entry_position(start_pos, beam_dir);
        }
        if (config.export_subdomains) {
            cumul_sub_file << "# ION_ENTRY " << i << " "
                           << start_pos.x << " " << start_pos.y << " " << start_pos.z << "\n";
        }

        int proj_Z = (config.ion_Z > 0) ? config.ion_Z : target->Z;
        double proj_M = (config.ion_M > 0.0)
                      ? config.ion_M
                      : ((config.ion_Z > 0 && MaterialDatabase::has_element(config.ion_Z))
                            ? MaterialDatabase::get_properties(config.ion_Z).M
                            : target->M);
        Particle primary(proj_Z, proj_M, config.incident_energy, start_pos, beam_dir, true, 0, -1);
        std::vector<double> local_depths;
        std::stringstream local_ss;
        ThermalSpikeGrid grid(
            config.target_a0,
            target->atomic_density_A3,
            target_props.Tm,
            config.temperature_K,
            target_props.latent_heat_eV,
            config.get_effective_eta_eph(target_props)
        );
        if (poly_target) {
            grid.set_poly_topology(&poly_target->get_topology(), config.gb_melt_factor, config.gb_kapitza_alpha_perp, config.gb_wetting_alpha_para);
        }
        int gridless_sub = 0;
        CascadeSurfaceRecord surf_rec;

        simulate_cascade(i, primary, local_depths, local_ss, grid, gridless_sub, &surf_rec, surface_field.get(), amorph_field.get(), &boundary);

        double surf_nuc_energy_eV = 0.0;
        if (surface_field || config.export_subdomains) {
            double bin_A = (config.tally_bin_size > 0.0) ? config.tally_bin_size : 5.0;
            double active_spike_depth_A = std::max(15.0, 5.0 * config.target_a0);
            for (const auto& [cell, e_dep] : grid.get_grid()) {
                if (e_dep <= 0.0) continue;
                Vector3D c_pos{
                    (cell.x + 0.5) * config.target_a0,
                    (cell.y + 0.5) * config.target_a0,
                    (cell.z + 0.5) * config.target_a0
                };
                if (surface_field) {
                    double d_below = surface_field->get_depth_below_surface_A(boundary.apply_boundary(c_pos));
                    if (d_below >= -config.target_a0 && d_below <= active_spike_depth_A) {
                        surf_nuc_energy_eV += e_dep;
                    }
                }
                if (config.export_subdomains) {
                    double d_cell = c_pos.dot(u_axis);
                    int b = std::max(0, static_cast<int>(std::floor(d_cell / bin_A)));
                    cumul_damage_energy[b] += e_dep;
                }
            }
        }

        std::vector<Subcascade> subdomains = grid.analyze_subdomains(1.0 * mu);
        int cumul_sub_counter = 0;

        struct SubCollapseContext {
            Vector3D centroid;
            Vector3D fallback_dir;
            double energy;
            double rc;
        };
        std::vector<SubCollapseContext> sub_contexts;
        std::vector<PersistentDefect> new_defects;
        auto get_rand_cumul = []() { return (rand() % 10000) / 10000.0; };

        if (config.track_implanted_ions) {
            if (surf_rec.primary_backscattered) {
                registry.record_backscattered_ion(1);
            } else {
                Vector3D stop_pos = boundary.apply_boundary(surf_rec.primary_stop_pos);
                double stop_depth = std::max(0.0, boundary.get_depth_below_surface_A(stop_pos));
                implanted_depth_sum_A += stop_depth;
                implanted_depth_count += 1;
                registry.record_implanted_ion(ImplantedIonRecord{
                    i, primary.Z, primary.M, stop_pos, stop_depth, surf_rec.primary_final_E
                });
            }
        }
        if (helium_mgr) {
            if (surf_rec.primary_backscattered) {
                helium_mgr->record_backscattered_he(1);
            } else {
                Vector3D stop_pos = boundary.apply_boundary(surf_rec.primary_stop_pos);
                helium_mgr->inject_implanted_he(stop_pos, amorph_field.get());
            }
        }

        if (config.enable_sputter_vacancies && !surf_rec.sputter_vac_positions.empty()) {
            double monolayer_A = config.get_effective_sputter_monolayer_A(target_props);
            if (surface_field) {
                double omega_host = registry.get_atomic_volume_A3();
                for (size_t k = 0; k < surf_rec.sputter_vac_positions.size(); ++k) {
                    Vector3D sp_pos = boundary.apply_boundary(surf_rec.sputter_vac_positions[k]);
                    Vector3D exit_pos = (k < surf_rec.sputter_exit_positions.size())
                                      ? boundary.apply_boundary(surf_rec.sputter_exit_positions[k])
                                      : sp_pos;
                    double sp_depth_below = surface_field->get_depth_below_surface_A(sp_pos);
                    registry.add_sputtered_atoms(1);
                    if (sp_depth_below <= monolayer_A) {
                        // Direct surface-monolayer sputter crater recession (exact volume & host mass balance)
                        registry.add_surface_absorbed_vacancies(1);
                        surface_field->deposit_atom_flux(exit_pos, +1.0, omega_host, config.surface_splat_sigma_A);
                    } else {
                        // Deeper recoil leaves a subsurface bulk vacancy (no double-recession until it reaches surface)
                        new_defects.push_back(PersistentDefect{-1, DefectType::VACANCY, sp_pos, -1, cumulative_nominal_dpa, true});
                    }
                }
            } else {
                for (const auto& sp_raw : surf_rec.sputter_vac_positions) {
                    Vector3D sp_pos = boundary.apply_boundary(sp_raw);
                    double sp_depth = sp_pos.dot(u_axis);
                    registry.add_sputtered_atoms(1);
                    if (sp_depth <= monolayer_A) {
                        // Match dynamic-surface monolayer sputter vacancy absorption (exact host mass balance)
                        registry.add_surface_absorbed_vacancies(1);
                    } else {
                        if (sp_depth < 0.25 * config.target_a0) {
                            sp_pos = sp_pos + u_axis * (0.25 * config.target_a0 - sp_depth);
                        }
                        new_defects.push_back(PersistentDefect{-1, DefectType::VACANCY, sp_pos, -1, cumulative_nominal_dpa, true});
                    }
                }
            }
        }

        int rem_ballistic_disp = surf_rec.num_ballistic_displacements;

        // Plan A sync in run_cumulative(): pre-coalesce & build per-lobe acoustic shells ONLY when >=2 subdomains exceed mu
        // (Zero overhead and bit-identical RNG sequence for all low-energy cascades where E_sub <= mu)
        std::map<Subcascade*, int> cumul_shell_count;
        std::map<Subcascade*, std::vector<GridIndex>> cumul_ov_cells;
        std::unordered_set<Subcascade*> cumul_pre_coalesced;
        if (config.enable_inter_subdomain_overlap && config.overlap_defect_scalar > 0.0) {
            int n_super_mu = 0;
            for (const auto& sub : subdomains) {
                if (!sub.cells.empty() && sub.energy > mu) n_super_mu++;
            }
            if (n_super_mu >= 2) {
                std::map<GridIndex, std::vector<Subcascade*>> cumul_shell_occ;
                double em_1d_c = (target_props.E_m_1D > 1e-6) ? target_props.E_m_1D : target_props.E_m;
                double delta_R_glide_c = config.delta_R_glide_set
                    ? config.delta_R_glide
                    : ((config.ki > 0.0) ? (config.ki * (config.target_a0 * target_props.Ed_min / em_1d_c))
                                         : (config.auto_r_glide ? target_props.delta_R_glide_default : 0.0));
                double sig_i_c = (config.b * 1e-6) * target_props.C_s * target_props.Tm;

                for (auto& sub : subdomains) {
                    if (sub.cells.empty() || sub.energy <= mu) continue;
                    double sig_v_c = config.kv * std::pow(sub.energy / (target->atomic_density_A3 * target_props.E_coh), 1.0 / 3.0);
                    if (!sub.topological_centers.empty()) {
                        double coalesce_dist = std::max(2.0 * sig_v_c, 2.5 * MaterialDatabase::get_effective_length_scale_A(target_props));
                        std::vector<Vector3D> current_pts;
                        for (const auto& tc : sub.topological_centers) {
                            current_pts.push_back({static_cast<double>(tc.x), static_cast<double>(tc.y), static_cast<double>(tc.z)});
                        }
                        bool changed = true;
                        while (changed && current_pts.size() > 1) {
                            changed = false;
                            double best_dist = coalesce_dist;
                            int best_a = -1, best_b = -1;
                            for (size_t a = 0; a < current_pts.size(); ++a) {
                                for (size_t b = a + 1; b < current_pts.size(); ++b) {
                                    double dx = (current_pts[a].x - current_pts[b].x) * config.target_a0;
                                    double dy = (current_pts[a].y - current_pts[b].y) * config.target_a0;
                                    double dz = (current_pts[a].z - current_pts[b].z) * config.target_a0;
                                    double d = std::sqrt(dx*dx + dy*dy + dz*dz);
                                    if (d < best_dist) { best_dist = d; best_a = static_cast<int>(a); best_b = static_cast<int>(b); }
                                }
                            }
                            if (best_a >= 0 && best_b > best_a) {
                                current_pts[best_a] = (current_pts[best_a] + current_pts[best_b]) * 0.5;
                                current_pts.erase(current_pts.begin() + best_b);
                                changed = true;
                            }
                        }
                        std::vector<GridIndex> merged_centers;
                        for (const auto& pt : current_pts) {
                            GridIndex gi = {static_cast<int>(std::round(pt.x)), static_cast<int>(std::round(pt.y)), static_cast<int>(std::round(pt.z))};
                            bool dup = false;
                            for (const auto& ex : merged_centers) {
                                if (ex.x == gi.x && ex.y == gi.y && ex.z == gi.z) { dup = true; break; }
                            }
                            if (!dup) merged_centers.push_back(gi);
                        }
                        sub.topological_centers = merged_centers;
                        cumul_pre_coalesced.insert(&sub);
                    }
                    if (sub.topological_centers.empty()) continue;

                    size_t K_sh = std::max<size_t>(1, sub.topological_centers.size());
                    double sig_v_sh = (K_sh >= 2) ? (sig_v_c * std::pow(static_cast<double>(K_sh), -1.0 / 3.0)) : sig_v_c;
                    double R_s_lobe = sig_v_sh + delta_R_glide_c;
                    int search_radius = static_cast<int>(std::ceil((R_s_lobe + 3.0 * sig_i_c) / config.target_a0));
                    int min_x = 1e9, max_x = -1e9, min_y = 1e9, max_y = -1e9, min_z = 1e9, max_z = -1e9;
                    for (const auto& c : sub.topological_centers) {
                        if (c.x < min_x) min_x = c.x; if (c.x > max_x) max_x = c.x;
                        if (c.y < min_y) min_y = c.y; if (c.y > max_y) max_y = c.y;
                        if (c.z < min_z) min_z = c.z; if (c.z > max_z) max_z = c.z;
                    }
                    std::unordered_set<GridIndex> core_set(sub.cells.begin(), sub.cells.end());
                    double rp2 = (R_s_lobe + 3.0 * sig_i_c) * (R_s_lobe + 3.0 * sig_i_c);
                    double rm2 = (R_s_lobe > 3.0 * sig_i_c) ? (R_s_lobe - 3.0 * sig_i_c) * (R_s_lobe - 3.0 * sig_i_c) : 0.0;
                    int sh_cnt = 0;
                    for (int x = min_x - search_radius; x <= max_x + search_radius; ++x) {
                        for (int y = min_y - search_radius; y <= max_y + search_radius; ++y) {
                            for (int z = min_z - search_radius; z <= max_z + search_radius; ++z) {
                                GridIndex cell = {x, y, z};
                                if (core_set.find(cell) != core_set.end()) continue;
                                double sc_x = cell.x * config.target_a0;
                                double sc_y = cell.y * config.target_a0;
                                double sc_z = cell.z * config.target_a0;
                                bool in_shell = false;
                                for (const auto& center : sub.topological_centers) {
                                    double dx = sc_x - (center.x * config.target_a0);
                                    double dy = sc_y - (center.y * config.target_a0);
                                    double dz = sc_z - (center.z * config.target_a0);
                                    double d2 = dx*dx + dy*dy + dz*dz;
                                    if (d2 <= rp2 && d2 >= rm2) { in_shell = true; break; }
                                }
                                if (in_shell) {
                                    cumul_shell_occ[cell].push_back(&sub);
                                    sh_cnt++;
                                }
                            }
                        }
                    }
                    cumul_shell_count[&sub] = sh_cnt;
                }
                for (const auto& [cell, subs] : cumul_shell_occ) {
                    if (subs.size() >= 2) {
                        for (Subcascade* sp : subs) cumul_ov_cells[sp].push_back(cell);
                    }
                }
            }
        }

        for (auto& sub : subdomains) {
            if (sub.cells.empty()) continue;

            // 1. Calculate subcascade centroid and molten core radius
            Vector3D centroid{0, 0, 0};
            for (const auto& c : sub.cells) {
                centroid.x += c.x * config.target_a0 + config.target_a0 / 2.0;
                centroid.y += c.y * config.target_a0 + config.target_a0 / 2.0;
                centroid.z += c.z * config.target_a0 + config.target_a0 / 2.0;
            }
            centroid = centroid / static_cast<double>(sub.cells.size());

            double sig_v = config.kv * std::pow(sub.energy / (target->atomic_density_A3 * target_props.E_coh), 1.0 / 3.0);
            double rc = sig_v;

            // 2. Cross-event overlap scan: Byggmastar suppression & molten core cluster dissolution
            double eta = overlap_engine.process_subcascade_overlap(centroid, sub.energy, rc, registry);

            // 3. Baseline virgin defect generation (Arc-dpa); Byggmastar eta is applied AFTER virgin intra+inter salvage
            //    so high-dose saturation (eta -> 0) can never be bypassed through an inflated salvage pool
            double Td = sub.energy;
            double Nd_raw = 0.0;
            double N_nrt_virgin = (Td < Ed) ? 0.0 : ((Td < 2.5 * Ed) ? 1.0 : (0.8 * Td / (2.0 * Ed)));
            if (rem_ballistic_disp <= 0 || Td < Ed) {
                Nd_raw = 0.0;
            } else if (Td < 2.5 * Ed) {
                Nd_raw = 1.0;
            } else {
                double term1 = std::pow(2.5 * Ed, config.b_arcdpa);
                double term2 = std::pow(Td, config.b_arcdpa);
                double xi = (1.0 - config.c_arcdpa) / term1 * term2 + config.c_arcdpa;
                Nd_raw = (0.8 * Td / (2.0 * Ed)) * xi;
            }
            double em_1d = (target_props.E_m_1D > 1e-6) ? target_props.E_m_1D : target_props.E_m;
            double delta_R_glide = config.delta_R_glide_set
                ? config.delta_R_glide
                : ((config.ki > 0.0) ? (config.ki * (config.target_a0 * target_props.Ed_min / em_1d))
                                     : (config.auto_r_glide ? target_props.delta_R_glide_default : 0.0));
            double R_s = sig_v + delta_R_glide;

            // Coalesce Topological Centers (skip if already pre-coalesced above)
            if (!sub.topological_centers.empty() && cumul_pre_coalesced.find(&sub) == cumul_pre_coalesced.end()) {
                double coalesce_dist = std::max(2.0 * sig_v, 2.5 * MaterialDatabase::get_effective_length_scale_A(target_props));
                std::vector<Vector3D> current_pts;
                for (const auto& tc : sub.topological_centers) {
                    current_pts.push_back({
                        static_cast<double>(tc.x),
                        static_cast<double>(tc.y),
                        static_cast<double>(tc.z)
                    });
                }
                bool changed = true;
                while (changed && current_pts.size() > 1) {
                    changed = false;
                    double best_dist = coalesce_dist;
                    int best_a = -1;
                    int best_b = -1;
                    for (size_t a = 0; a < current_pts.size(); ++a) {
                        for (size_t b = a + 1; b < current_pts.size(); ++b) {
                            double dx = (current_pts[a].x - current_pts[b].x) * config.target_a0;
                            double dy = (current_pts[a].y - current_pts[b].y) * config.target_a0;
                            double dz = (current_pts[a].z - current_pts[b].z) * config.target_a0;
                            double d = std::sqrt(dx*dx + dy*dy + dz*dz);
                            if (d < best_dist) {
                                best_dist = d;
                                best_a = static_cast<int>(a);
                                best_b = static_cast<int>(b);
                            }
                        }
                    }
                    if (best_a >= 0 && best_b > best_a) {
                        current_pts[best_a] = (current_pts[best_a] + current_pts[best_b]) * 0.5;
                        current_pts.erase(current_pts.begin() + best_b);
                        changed = true;
                    }
                }
                std::vector<GridIndex> merged_centers;
                for (const auto& pt : current_pts) {
                    GridIndex gi = {
                        static_cast<int>(std::round(pt.x)),
                        static_cast<int>(std::round(pt.y)),
                        static_cast<int>(std::round(pt.z))
                    };
                    bool dup = false;
                    for (const auto& ex : merged_centers) {
                        if (ex.x == gi.x && ex.y == gi.y && ex.z == gi.z) { dup = true; break; }
                    }
                    if (!dup) merged_centers.push_back(gi);
                }
                sub.topological_centers = merged_centers;
            }

            size_t K_lobes = std::max<size_t>(1, sub.topological_centers.size());
            double sig_v_lobe = (K_lobes >= 2) ? (sig_v * std::pow(static_cast<double>(K_lobes), -1.0 / 3.0)) : sig_v;
            double eff_glide_lobe = std::max(config.target_a0, delta_R_glide);
            // Anchor pairwise shock-shell boundary on coalesced core radius sig_v (D_AB >= 2*sig_v)
            // so [2*sig_v, 2*R_s_shell) always has non-zero collision width 2*max(delta_R_glide, a0)
            double R_s_shell = sig_v + eff_glide_lobe;

            // Compute virgin intra + inter increments bounded by virgin salvage pool (N_NRT - Nd_raw),
            // THEN multiply the sum by Byggmastar saturation factor eta
            double delta_N_max_virgin = std::max(0.0, N_nrt_virgin - Nd_raw);
            double n_intra_virgin = 0.0;
            if (config.enable_intra_subdomain_overlap && K_lobes >= 2 && sub.energy > mu && Nd_raw > 0.0 && delta_N_max_virgin > 0.0) {
                double overlap_integral = 0.0;
                double w_v_total = 0.0;
                for (const auto& cell : sub.cells) {
                    double sc_x = cell.x * config.target_a0;
                    double sc_y = cell.y * config.target_a0;
                    double sc_z = cell.z * config.target_a0;
                    double w_sum = 0.0;
                    double w_max = 0.0;
                    for (const auto& center : sub.topological_centers) {
                        double dx = sc_x - (center.x * config.target_a0);
                        double dy = sc_y - (center.y * config.target_a0);
                        double dz = sc_z - (center.z * config.target_a0);
                        double d2 = dx*dx + dy*dy + dz*dz;
                        double w = (sig_v_lobe > 0.0) ? std::exp(-d2 / (2.0 * sig_v_lobe * sig_v_lobe)) : ((d2 == 0.0) ? 1.0 : 0.0);
                        w_sum += w;
                        if (w > w_max) w_max = w;
                    }
                    overlap_integral += (w_sum - w_max);
                    w_v_total += w_sum;
                }
                double phi_intra = (w_v_total > 1e-12) ? (overlap_integral / w_v_total) : 0.0;
                if (phi_intra > 0.0) {
                    double gate_raw = std::max(0.0, (sub.energy - mu) / sub.energy);
                    double p_gate = (config.intra_mu_gate_power > 0.0) ? config.intra_mu_gate_power : 1.0;
                    double mu_gate = std::pow(gate_raw, p_gate);
                    double beta_intra = config.intra_overlap_scalar_set
                        ? config.intra_overlap_scalar
                        : (config.intra_overlap_scalar * (config.overlap_defect_scalar / 0.25));
                    n_intra_virgin = std::min(delta_N_max_virgin, std::max(0.0, beta_intra * mu_gate * phi_intra * Nd_raw));
                }
            }

            double delta_N_rem_virgin = std::max(0.0, delta_N_max_virgin - n_intra_virgin);
            double n_inter_virgin = 0.0;
            if (config.enable_inter_subdomain_overlap && sub.energy > mu && delta_N_rem_virgin > 0.0 && config.overlap_defect_scalar > 0.0) {
                auto cnt_it = cumul_shell_count.find(&sub);
                auto ov_it = cumul_ov_cells.find(&sub);
                if (cnt_it != cumul_shell_count.end() && cnt_it->second > 0 &&
                    ov_it != cumul_ov_cells.end() && !ov_it->second.empty()) {
                    double phi_shell = static_cast<double>(ov_it->second.size()) / static_cast<double>(cnt_it->second);
                    double p_inter = (config.inter_mu_gate_power > 0.0) ? config.inter_mu_gate_power : 1.0;
                    double g_mu = std::pow(std::max(0.0, (sub.energy - mu) / sub.energy), p_inter);
                    double kappa = config.inter_overlap_kappa * (config.overlap_defect_scalar / 0.25);
                    double f_inter = 1.0 - std::exp(-kappa * phi_shell);
                    n_inter_virgin = std::min(delta_N_rem_virgin, std::max(0.0, g_mu * f_inter * delta_N_rem_virgin));
                }
            }

            int N_bulk_base = std::min(
                static_cast<int>(std::floor(eta * (Nd_raw + n_intra_virgin + n_inter_virgin) + 0.5)),
                rem_ballistic_disp
            );
            rem_ballistic_disp -= N_bulk_base;
            int N_extra_intra = (n_intra_virgin > 0.0)
                ? std::min(N_bulk_base, static_cast<int>(std::floor(eta * n_intra_virgin + 0.5)))
                : 0;
            int N_inter_eff_I = (n_inter_virgin > 0.0)
                ? std::min(std::max(0, N_bulk_base - N_extra_intra), static_cast<int>(std::floor(eta * n_inter_virgin + 0.5)))
                : 0;

            int Nd = N_bulk_base;
            int n_to_gb = 0;
            if (poly_target) {
                std::vector<uint32_t> intersecting_patches;
                for (const auto& c : sub.cells) {
                    Vector3D c_pos{(c.x + 0.5) * config.target_a0, (c.y + 0.5) * config.target_a0, (c.z + 0.5) * config.target_a0};
                    PolyVoxel vox = poly_target->get_topology().get_voxel_at(c_pos);
                    if (vox.is_gb_voxel && vox.patch_id != INVALID_PATCH_ID) {
                        intersecting_patches.push_back(vox.patch_id);
                    }
                }

                NearestGBQueryResult gb_query = poly_target->get_topology().get_distance_to_nearest_gb(centroid);
                if (gb_query.found && gb_query.d_offset_A < R_s && R_s > 1e-6) {
                    double d_offset = gb_query.d_offset_A;
                    if (intersecting_patches.empty() && gb_query.patch_id != INVALID_PATCH_ID) {
                        intersecting_patches.push_back(gb_query.patch_id);
                    }

                    double dist_ratio2 = std::min(1.0, (d_offset * d_offset) / (R_s * R_s));
                    double geom_atten = std::max(0.0, 1.0 - dist_ratio2);
                    double L_eff2_A2 = 2.10 * sig_v * sig_v * geom_atten;
                    double delta_barrier = config.gb_barrier_delta0 * dist_ratio2;

                    double mean_eta = 1.0;
                    double mean_s_gb_A2 = poly_target->get_gb_registry().get_facet_s_gb_A2(gb_query.grain_i, gb_query.grain_j);
                    if (!intersecting_patches.empty()) {
                        double sum_e = 0.0;
                        double sum_s = 0.0;
                        for (uint32_t pid : intersecting_patches) {
                            sum_e += poly_target->get_gb_registry().get_sink_efficiency(pid, config.gb_sat_density_A2);
                            sum_s += poly_target->get_gb_registry().get_patch_s_gb_A2(pid);
                        }
                        mean_eta = sum_e / intersecting_patches.size();
                        mean_s_gb_A2 = sum_s / intersecting_patches.size();
                    }

                    int N_GB_extra = 0;
                    if (!intersecting_patches.empty()) {
                        double delta_N_extra = std::max(0.0, L_eff2_A2 * mean_s_gb_A2 - delta_barrier);
                        double N_extra_expect = delta_N_extra * mean_eta;
                        int N_extra_floor = static_cast<int>(std::floor(N_extra_expect));
                        double rem_extra = N_extra_expect - N_extra_floor;
                        N_GB_extra = N_extra_floor + ((get_rand_cumul() < rem_extra) ? 1 : 0);
                    }

                    Nd = N_bulk_base + N_GB_extra;

                    int N_I_from_bulk = 0;
                    if (!intersecting_patches.empty() && N_bulk_base > 0) {
                        double f_polar = std::min(0.85, geom_atten * mean_eta);
                        double N_from_bulk_expect = f_polar * N_bulk_base;
                        int N_fb_floor = static_cast<int>(std::floor(N_from_bulk_expect));
                        double rem_fb = N_from_bulk_expect - N_fb_floor;
                        N_I_from_bulk = N_fb_floor + ((get_rand_cumul() < rem_fb) ? 1 : 0);
                        N_I_from_bulk = std::min(N_bulk_base, N_I_from_bulk);
                    }

                    n_to_gb = N_GB_extra + N_I_from_bulk;
                    if (n_to_gb > 0 && !intersecting_patches.empty()) {
                        for (int k = 0; k < n_to_gb; ++k) {
                            uint32_t pid = intersecting_patches[k % intersecting_patches.size()];
                            poly_target->get_gb_registry().absorb_interstitial_to_patch(pid, 1);
                        }
                    }
                }
            }
            if (config.export_subdomains) {
                double d_sub = centroid.dot(u_axis);
                Vector3D rel_entry = centroid - start_pos;
                double dv_e = rel_entry.dot(v_axis);
                double dw_e = rel_entry.dot(w_axis);
                double r_perp_rel = std::sqrt(dv_e * dv_e + dw_e * dw_e);
                double r_eff = std::cbrt((3.0 * sub.volume) / (4.0 * M_PI));
                double d_intra_mean = 0.0;
                size_t n_tc = sub.topological_centers.size();
                if (n_tc >= 2) {
                    double sum_nn = 0.0;
                    for (size_t a_tc = 0; a_tc < n_tc; ++a_tc) {
                        double min_d = 1e18;
                        Vector3D ca{
                            (sub.topological_centers[a_tc].x + 0.5) * config.target_a0,
                            (sub.topological_centers[a_tc].y + 0.5) * config.target_a0,
                            (sub.topological_centers[a_tc].z + 0.5) * config.target_a0
                        };
                        for (size_t b_tc = 0; b_tc < n_tc; ++b_tc) {
                            if (a_tc == b_tc) continue;
                            Vector3D cb{
                                (sub.topological_centers[b_tc].x + 0.5) * config.target_a0,
                                (sub.topological_centers[b_tc].y + 0.5) * config.target_a0,
                                (sub.topological_centers[b_tc].z + 0.5) * config.target_a0
                            };
                            min_d = std::min(min_d, (ca - cb).length());
                        }
                        sum_nn += min_d;
                    }
                    d_intra_mean = sum_nn / static_cast<double>(n_tc);
                }
                cumul_sub_file << i << " " << cumul_sub_counter++ << " "
                               << std::fixed << std::setprecision(4)
                               << d_sub << " " << r_perp_rel << " "
                               << centroid.x << " " << centroid.y << " " << centroid.z << " "
                               << sub.energy << " " << sub.volume << " " << r_eff << " "
                               << n_tc << " " << R_s << " " << d_intra_mean << " "
                               << N_bulk_base << " " << Nd << "\n";
            }
            if (Nd <= 0) continue;
            int Nd_bulk_I = Nd - n_to_gb;

            // 4. Sample vacancies in core (inner depleted core pocket + peripheral cloud)
            const auto& anchor_cell = sub.cells[sub.cells.size() / 3];
            Vector3D core_offset_dir = Vector3D{
                anchor_cell.x * config.target_a0 + config.target_a0 / 2.0,
                anchor_cell.y * config.target_a0 + config.target_a0 / 2.0,
                anchor_cell.z * config.target_a0 + config.target_a0 / 2.0
            } - centroid;
            if (core_offset_dir.length() < 1e-3) {
                core_offset_dir = beam_dir;
            } else {
                core_offset_dir = core_offset_dir.normalized();
            }
            Vector3D core_pocket_center = centroid + core_offset_dir * (1.2 * config.target_a0);
            sub_contexts.push_back({centroid, core_offset_dir, sub.energy, rc});

            bool allow_ballistic_surf = (config.enable_surface_sink && config.enable_ballistic_surface_escape);
            double omega_host_sub = registry.get_atomic_volume_A3();
            int n_core_pocket = (Nd >= 8) ? static_cast<int>(std::round(0.72 * Nd)) : 0;
            for (int v = 0; v < n_core_pocket; ++v) {
                Vector3D jitter = {
                    ((rand() % 100 / 100.0) - 0.5) * 0.85 * config.target_a0,
                    ((rand() % 100 / 100.0) - 0.5) * 0.85 * config.target_a0,
                    ((rand() % 100 / 100.0) - 0.5) * 0.85 * config.target_a0
                };
                Vector3D pos = boundary.apply_boundary(core_pocket_center + jitter);
                if (surface_field) {
                    double d_below = surface_field->get_depth_below_surface_A(pos);
                    if (allow_ballistic_surf && d_below < 0.0) {
                        registry.add_surface_absorbed_vacancies(1);
                        surface_field->deposit_atom_flux(pos, +1.0, omega_host_sub, config.surface_splat_sigma_A);
                        continue;
                    }
                    if (d_below < 0.25 * config.target_a0) {
                        pos = pos + u_axis * (0.25 * config.target_a0 - d_below);
                    }
                } else {
                    if (pos.x < 0.25 * config.target_a0) pos.x = std::abs(pos.x) + 0.25 * config.target_a0;
                }
                new_defects.push_back(PersistentDefect{-1, DefectType::VACANCY, pos, -1, cumulative_nominal_dpa, true});
            }
            for (int v = n_core_pocket; v < Nd; ++v) {
                int cell_idx = rand() % sub.cells.size();
                const auto& c = sub.cells[cell_idx];
                Vector3D pos = {
                    c.x * config.target_a0 + config.target_a0 / 2.0 + ((rand() % 100 / 100.0) - 0.5) * config.target_a0,
                    c.y * config.target_a0 + config.target_a0 / 2.0 + ((rand() % 100 / 100.0) - 0.5) * config.target_a0,
                    c.z * config.target_a0 + config.target_a0 / 2.0 + ((rand() % 100 / 100.0) - 0.5) * config.target_a0
                };
                pos = boundary.apply_boundary(pos);
                if (surface_field) {
                    double d_below = surface_field->get_depth_below_surface_A(pos);
                    if (allow_ballistic_surf && d_below < 0.0) {
                        registry.add_surface_absorbed_vacancies(1);
                        surface_field->deposit_atom_flux(pos, +1.0, omega_host_sub, config.surface_splat_sigma_A);
                        continue;
                    }
                    if (d_below < 0.25 * config.target_a0) {
                        pos = pos + u_axis * (0.25 * config.target_a0 - d_below);
                    }
                } else {
                    if (pos.x < 0.25 * config.target_a0) pos.x = std::abs(pos.x) + 0.25 * config.target_a0;
                }
                new_defects.push_back(PersistentDefect{-1, DefectType::VACANCY, pos, -1, cumulative_nominal_dpa, true});
            }

            // 5. Sample interstitials in acoustic boundary shell using discrete cluster engine
            ClusterDistributionEngine dist_engine(target_props.type, config.target_a0, delta_R_glide);
            std::vector<ExclusionCone> exclusion_cones;

            auto deliver_cumul_cluster = [&](int s, const Vector3D& origin_pos, const Vector3D& target_pos) {
                if (s <= 0) return;
                Vector3D disp = target_pos - origin_pos;
                double r_val = disp.length();
                Vector3D dir_vec = (r_val > 1e-6) ? (disp / r_val) : u_axis;
                Vector3D cluster_center = target_pos;
                double c_depth = boundary.get_depth_below_surface_A(origin_pos);
                double dir_u = dir_vec.dot(u_axis);
                double d_to_surf = (dir_u < -1e-6 && c_depth >= 0.0) ? (c_depth / (-dir_u)) : 1e30;
                double ray_limit = allow_ballistic_surf ? std::min(r_val, d_to_surf) : r_val;
                bool absorbed_by_gb = false;
                if (poly_target && r_val > 1e-6) {
                    RayCastResult ray = poly_target->get_topology().trace_ray_for_gb(origin_pos, dir_vec, ray_limit);
                    if (ray.hit) {
                        double mis = poly_target->get_topology().get_misorientation_deg(ray.from_grain, ray.to_grain);
                        if (mis < 15.0 && (r_val - ray.r_hit) > 0.5 * config.target_a0) {
                            double rem_dist = (r_val - ray.r_hit) * std::cos(mis * M_PI / 180.0);
                            cluster_center = origin_pos + dir_vec * (ray.r_hit + rem_dist);
                        } else {
                            double eta_sink = poly_target->get_gb_registry().get_sink_efficiency(ray.patch_id, config.gb_sat_density_A2);
                            if (get_rand_cumul() < eta_sink && ray.patch_id != INVALID_PATCH_ID &&
                                ray.patch_id < static_cast<uint32_t>(poly_target->get_gb_registry().num_patches())) {
                                poly_target->get_gb_registry().absorb_interstitial_to_patch(ray.patch_id, s);
                                absorbed_by_gb = true;
                            } else {
                                cluster_center = origin_pos + dir_vec * std::max(0.0, ray.r_hit - 0.5 * config.target_a0);
                            }
                        }
                    }
                }
                if (absorbed_by_gb) return;

                double cc_depth = boundary.get_depth_below_surface_A(cluster_center);
                if (allow_ballistic_surf && cc_depth < 0.0) {
                    registry.add_surface_absorbed_interstitials(s);
                    if (surface_field) {
                        surface_field->deposit_atom_flux(
                            boundary.apply_boundary(cluster_center),
                            -static_cast<double>(s),
                            omega_host_sub,
                            config.surface_splat_sigma_A,
                            config.get_effective_funnel_radius_A(target_props),
                            config.surface_funnel_strength,
                            MaterialDatabase::get_effective_length_scale_A(target_props)
                        );
                    }
                    return;
                }
                if (cc_depth < 0.25 * config.target_a0) {
                    cluster_center = cluster_center + u_axis * (std::abs(cc_depth) + 0.25 * config.target_a0 - cc_depth);
                }
                for (int atom_i = 0; atom_i < s; ++atom_i) {
                    Vector3D jitter{
                        ((rand() % 1000) / 1000.0 - 0.5) * config.target_a0 * 0.8,
                        ((rand() % 1000) / 1000.0 - 0.5) * config.target_a0 * 0.8,
                        ((rand() % 1000) / 1000.0 - 0.5) * config.target_a0 * 0.8
                    };
                    Vector3D pos = boundary.apply_boundary(cluster_center + jitter);
                    double p_depth = boundary.get_depth_below_surface_A(pos);
                    if (p_depth < 0.25 * config.target_a0) {
                        pos = pos + u_axis * (std::abs(p_depth) + 0.25 * config.target_a0 - p_depth);
                    }
                    int32_t trapped_cid = overlap_engine.check_ballistic_trapping(pos, registry);
                    if (trapped_cid >= 0) {
                        int32_t did = registry.add_defect(DefectType::INTERSTITIAL, pos, cumulative_nominal_dpa);
                        registry.absorb_into_cluster(trapped_cid, {did});
                    } else {
                        new_defects.push_back(PersistentDefect{-1, DefectType::INTERSTITIAL, pos, -1, cumulative_nominal_dpa, true});
                    }
                }
            };

            int remaining_I = Nd_bulk_I;

            // Phase 0 (Plan A sync): Place inter-subdomain shell-overlap interstitials into overlapping shell cells
            if (N_inter_eff_I > 0 && remaining_I > 0) {
                auto ov_it = cumul_ov_cells.find(&sub);
                if (ov_it != cumul_ov_cells.end() && !ov_it->second.empty()) {
                    const auto& ov_cells = ov_it->second;
                    int n_place_ov = std::min(N_inter_eff_I, remaining_I);
                    for (int k_ov = 0; k_ov < n_place_ov; ++k_ov) {
                        size_t pick = static_cast<size_t>(get_rand_cumul() * ov_cells.size()) % ov_cells.size();
                        const GridIndex& c_ov = ov_cells[pick];
                        Vector3D ov_pos{
                            (c_ov.x + 0.5) * config.target_a0,
                            (c_ov.y + 0.5) * config.target_a0,
                            (c_ov.z + 0.5) * config.target_a0
                        };
                        deliver_cumul_cluster(1, centroid, ov_pos);
                        remaining_I -= 1;
                    }
                }
            }

            // Phase 1: Giant clusters formed by intra-subdomain shock-shell intersection on the bisecting plane
            if (config.enable_intra_subdomain_overlap && sub.topological_centers.size() >= 2 && remaining_I >= 6) {
                struct CollidingLobePair {
                    Vector3D cA;
                    Vector3D cB;
                    double distAB;
                    double f_lens;
                };
                std::vector<CollidingLobePair> colliding_pairs;
                double f_lens_sum = 0.0;
                for (size_t a = 0; a < sub.topological_centers.size(); ++a) {
                    for (size_t b = a + 1; b < sub.topological_centers.size(); ++b) {
                        Vector3D cA = { (sub.topological_centers[a].x + 0.5) * config.target_a0,
                                        (sub.topological_centers[a].y + 0.5) * config.target_a0,
                                        (sub.topological_centers[a].z + 0.5) * config.target_a0 };
                        Vector3D cB = { (sub.topological_centers[b].x + 0.5) * config.target_a0,
                                        (sub.topological_centers[b].y + 0.5) * config.target_a0,
                                        (sub.topological_centers[b].z + 0.5) * config.target_a0 };
                        double distAB = (cB - cA).length();
                        if (distAB < 2.0 * R_s_shell && distAB > 1e-4) {
                            double f_lens = std::min(1.0, std::max(0.0, (2.0 * R_s_shell - distAB) / (2.0 * eff_glide_lobe)));
                            if (f_lens > 1e-4) {
                                colliding_pairs.push_back({cA, cB, distAB, f_lens});
                                f_lens_sum += f_lens;
                            }
                        }
                    }
                }
                std::sort(colliding_pairs.begin(), colliding_pairs.end(), [](const CollidingLobePair& x, const CollidingLobePair& y) {
                    return x.distAB < y.distAB;
                });

                for (const auto& cp : colliding_pairs) {
                    if (remaining_I < 6) break;
                    double pair_share = (f_lens_sum > 1e-12) ? (cp.f_lens / f_lens_sum) : (1.0 / colliding_pairs.size());
                    int n_extra_pair = static_cast<int>(std::floor(N_extra_intra * pair_share + 0.5));
                    double swept_raw = config.intra_loop_sweep_eta * cp.f_lens * static_cast<double>(Nd_bulk_I);
                    int swept_int = static_cast<int>(std::floor(swept_raw));
                    if (get_rand_cumul() < (swept_raw - swept_int)) swept_int++;
                    int s_candidate = swept_int + n_extra_pair;
                    if (s_candidate < 3 && cp.f_lens < 0.20) continue;

                    int s_giant = std::min(remaining_I, std::max(6, s_candidate));
                    if (s_giant > 0) {
                        Vector3D dAB = cp.cB - cp.cA;
                        Vector3D mid = (cp.cA + cp.cB) * 0.5;
                        Vector3D n_axis = dAB.normalized();
                        Vector3D arbitrary = (std::abs(n_axis.x) < 0.8) ? Vector3D{1.0, 0.0, 0.0} : Vector3D{0.0, 1.0, 0.0};
                        Vector3D e1 = n_axis.cross(arbitrary).normalized();
                        Vector3D e2 = n_axis.cross(e1).normalized();
                        double target_r = R_s_shell;
                        double half_d = 0.5 * cp.distAB;
                        double perp_dist = (target_r > half_d) ? std::sqrt(target_r * target_r - half_d * half_d) : 0.0;
                        double phi_ring = 2.0 * M_PI * get_rand_cumul();
                        Vector3D perp = e1 * std::cos(phi_ring) + e2 * std::sin(phi_ring);
                        Vector3D pos_giant = mid + perp * perp_dist;
                        if (!allow_ballistic_surf && boundary.get_depth_below_surface_A(pos_giant) < 0.25 * config.target_a0) {
                            pos_giant = mid - perp * perp_dist;
                        }

                        deliver_cumul_cluster(s_giant, mid, pos_giant);
                        remaining_I -= s_giant;

                        Vector3D dir_from_A = (pos_giant - cp.cA).normalized();
                        double theta_excl = dist_engine.compute_exclusion_angle(s_giant, target_r);
                        exclusion_cones.push_back({dir_from_A, theta_excl, s_giant});
                        Vector3D dir_from_B = (pos_giant - cp.cB).normalized();
                        exclusion_cones.push_back({dir_from_B, theta_excl, s_giant});
                    }
                }
            }

            // Phase 2: Partition remaining interstitials via baseline power law
            if (remaining_I > 0) {
                std::vector<int> clusters = dist_engine.partition_clusters_power_law(remaining_I, get_rand_cumul);
                size_t center_idx = 0;

                for (int s : clusters) {
                    Vector3D origin_pos = centroid;
                    if (!sub.topological_centers.empty()) {
                        const auto& tc = sub.topological_centers[center_idx % sub.topological_centers.size()];
                        origin_pos = {
                            (tc.x + 0.5) * config.target_a0,
                            (tc.y + 0.5) * config.target_a0,
                            (tc.z + 0.5) * config.target_a0
                        };
                        center_idx++;
                    }
                    double r_val = dist_engine.sample_radius(s, sig_v, get_rand_cumul(), get_rand_cumul());
                    double theta_excl = dist_engine.compute_exclusion_angle(s, r_val);

                    Vector3D best_dir{1.0, 0.0, 0.0};
                    bool found = false;
                    for (int attempt = 0; attempt < 50; ++attempt) {
                        double costh = 2.0 * get_rand_cumul() - 1.0;
                        double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
                        double phi_sh = get_rand_cumul() * 2.0 * M_PI;
                        Vector3D cand_dir{ sinth * std::cos(phi_sh), sinth * std::sin(phi_sh), costh };
                        if (!allow_ballistic_surf && boundary.get_depth_below_surface_A(origin_pos + cand_dir * r_val) < 0.25 * config.target_a0) {
                            continue; // Reject ejection into front vacuum when ballistic surface escape is disabled
                        }
                        if (!ClusterDistributionEngine::is_overlapping(cand_dir, theta_excl, exclusion_cones)) {
                            best_dir = cand_dir;
                            found = true;
                            break;
                        }
                    }
                    if (!found) {
                        double costh = 2.0 * get_rand_cumul() - 1.0;
                        double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
                        double phi_sh = get_rand_cumul() * 2.0 * M_PI;
                        best_dir = { sinth * std::cos(phi_sh), sinth * std::sin(phi_sh), costh };
                        if (!allow_ballistic_surf && boundary.get_depth_below_surface_A(origin_pos + best_dir * r_val) < 0.25 * config.target_a0) {
                            double bu = best_dir.dot(u_axis);
                            if (bu < 0.0) best_dir = best_dir - u_axis * (2.0 * bu);
                        }
                    } else {
                        exclusion_cones.push_back({best_dir, theta_excl, s});
                    }

                    Vector3D cluster_center = origin_pos + best_dir * r_val;
                    deliver_cumul_cluster(s, origin_pos, cluster_center);
                }
            }
        }

        // 6. Two-way symmetrical spontaneous athermal recombination (SRV)
        double srv_r = config.get_effective_srv_radius_A(target_props, false);
        registry.apply_athermal_recombination(new_defects, srv_r, boundary.get_displacement_fn());

        // 7. Register surviving active defects into persistent registry
        for (const auto& d : new_defects) {
            if (d.active) {
                registry.add_defect(d.type, d.pos, cumulative_nominal_dpa);
            }
        }

        // 8. Dynamic cluster topology update
        registry.perform_cluster_analysis(config.get_effective_cluster_connect_A(target_props));

        // 8.2 Semiconductor Amorphization Step A + Level-Triggered Defect Ingestion ("+1" ledger)
        if (amorph_field) {
            amorph_field->apply_cascade_damage_and_ibiec(config.temperature_K, config, surface_field.get());
            amorph_field->ingest_defects_in_amorphous_voxels(registry, config.am_ingest_thresh);
        }

        // Per-cascade energy-coupled Carter-Vishnyakov + oblique Bradley-Harper OR Dual-Window Viscoelastic Spike Envelope
        CascadeTemporalEnvelope spike_env;
        ViscoelasticParams ve_win1_params;
        ViscoelasticParams ve_win2_params;
        ViscoelasticTelemetry ve_win1_tel;
        double dt_load_win1 = 0.0;
        double dt_relax_win2 = dt_event;

        if (surface_field) {
            if (use_viscoelastic_surface || log_surface_rheology) {
                // 1. Estimate ballistic traversal time t_ballistic ~ Rp_eff / v_bar [s]
                //    sqrt(2 eV / amu) = 1.3891388e14 A/s; v_bar ~ 0.5 * v0
                double v0_A_s = 1.3891388e14 * std::sqrt(std::max(1.0, config.incident_energy) / std::max(1.0, proj_M));
                double a_eff_surf = MaterialDatabase::get_effective_length_scale_A(target_props);
                double rp_eff_A = (!surf_rec.primary_backscattered && surf_rec.primary_depth_A > 0.0)
                                ? std::max(a_eff_surf, surf_rec.primary_depth_A)
                                : ((implanted_depth_count > 0)
                                      ? std::max(a_eff_surf, implanted_depth_sum_A / static_cast<double>(implanted_depth_count))
                                      : std::max(a_eff_surf, 2.0 * config.target_a0));
                spike_env.t_ballistic_s = rp_eff_A / std::max(1.0, 0.5 * v0_A_s);

                // 2. Estimate near-surface thermal-spike radius Rs_surf [A] and cooling lifetime t_spike = Rs^2 / (4 D_th)
                double active_spike_depth_A = std::max(15.0, 5.0 * config.target_a0);
                double rs_surf_A = grid.compute_surface_spike_radius_A(
                    active_spike_depth_A,
                    std::max(1.5 * a_eff_surf, 3.0),
                    [&](const Vector3D& p_cell) {
                        return surface_field->get_depth_below_surface_A(boundary.apply_boundary(p_cell));
                    }
                );
                // If molten subdomains near surface are larger, incorporate energy-weighted subdomain radius
                double sub_e_sum = 0.0;
                double sub_r_sum = 0.0;
                for (const auto& sd : subdomains) {
                    if (sd.volume > 0.0 && sd.energy > 0.0) {
                        double r_sd = std::cbrt((3.0 * sd.volume) / (4.0 * M_PI));
                        sub_r_sum += r_sd * sd.energy;
                        sub_e_sum += sd.energy;
                    }
                }
                if (sub_e_sum > 0.0) {
                    rs_surf_A = std::max(rs_surf_A, sub_r_sum / sub_e_sum);
                }

                double am_thick_now = amorph_field ? amorph_field->compute_mean_amorphous_thickness_A(config.am_ingest_thresh) : 0.0;
                bool is_amorph_surf = (amorph_field != nullptr && (am_thick_now > 1.0 || target_props.bonding == BondingType::COVALENT_SEMICONDUCTOR));
                double dth_cm2_s = (config.spike_dth_cm2_s > 0.0)
                                 ? config.spike_dth_cm2_s
                                 : MaterialDatabase::get_thermal_diffusivity_cm2_s(target_props, is_amorph_surf);
                double dth_A2_s = std::max(1.0e10, dth_cm2_s * 1.0e16);
                spike_env.Rs_surf_A = rs_surf_A;
                spike_env.D_th_A2_s = dth_A2_s;
                spike_env.t_spike_s = std::clamp((rs_surf_A * rs_surf_A) / (4.0 * dth_A2_s), 1.0e-14, 1.0e-9);
                spike_env.surf_nuc_energy_eV = surf_nuc_energy_eV;
                spike_env.E_coh_eV = target_props.E_coh;
                spike_env.nu_bal_A2 = config.surface_ballistic_smooth_A2;
                spike_env.bh_amp = config.surface_bh_amp;
                spike_env.sputter_atoms = static_cast<double>(surf_rec.num_sputtered);
                spike_env.atomic_vol_A3 = registry.get_atomic_volume_A3();
                spike_env.beam_dir = beam_dir;

                // 3. Resolve viscoelastic constitutive parameters for Window I (spike) & Window II (inter-cascade)
                double lam1_s = (config.visc_de_target > 0.0)
                              ? (config.visc_de_target * spike_env.t_spike_s)
                              : config.visc_lambda1_s;
                double gamma_s = (target_props.bonding == BondingType::COVALENT_SEMICONDUCTOR)
                               ? MaterialDatabase::get_surface_energy_eV_A2(target_props)
                               : (0.25 * std::max(0.5, target_props.E_coh) / std::pow(std::cbrt(registry.get_atomic_volume_A3()), 2.0));

                double h_win1 = (config.visc_film_thickness_A > 0.0)
                              ? config.visc_film_thickness_A
                              : (amorph_field ? std::max(am_thick_now, rs_surf_A) : (config.visc_amorph_only ? 0.0 : rs_surf_A));
                double h_win2 = (config.visc_film_thickness_A > 0.0)
                              ? config.visc_film_thickness_A
                              : (amorph_field ? am_thick_now : 0.0);

                double eta_win1 = (config.visc_eta0_Pa_s > 0.0)
                                ? config.visc_eta0_Pa_s
                                : MaterialDatabase::get_default_spike_viscosity_Pa_s(target_props);
                double eta_win2 = -1.0;
                if (config.visc_eta0_Pa_s > 0.0) {
                    eta_win2 = config.visc_eta0_Pa_s;
                } else if (amorph_field && config.am_rad_visc_eta_flux > 0.0 && h_win2 > 1.0e-6) {
                    double eff_flux = (config.flux_defined && config.flux_ions_cm2_s > 0.0)
                                    ? config.flux_ions_cm2_s
                                    : (1.0 / std::max(1.0e-30, dt_event * boundary.get_control_area_A2() * 1.0e-16));
                    if (eff_flux > 0.0) {
                        eta_win2 = config.am_rad_visc_eta_flux / eff_flux;
                    }
                }

                ve_win1_params.model = config.surface_rheology;
                ve_win1_params.lambda1_s = lam1_s;
                ve_win1_params.beta = config.visc_beta;
                ve_win1_params.eta0_Pa_s = eta_win1;
                ve_win1_params.h_eff_A = h_win1;
                ve_win1_params.gamma_s_eV_A2 = gamma_s;
                ve_win1_params.envelope = config.spike_envelope;
                ve_win1_params.substeps = config.spike_substeps;

                ve_win2_params = ve_win1_params;
                ve_win2_params.eta0_Pa_s = eta_win2;
                ve_win2_params.eta_rebound_Pa_s = eta_win1;
                ve_win2_params.h_eff_A = h_win2;
            }

            if (use_viscoelastic_surface) {
                dt_load_win1 = (dt_event > 0.0) ? std::min(spike_env.t_spike_s, dt_event) : spike_env.t_spike_s;
                dt_relax_win2 = (dt_event > 0.0) ? std::max(0.0, dt_event - dt_load_win1) : 0.0;
                ve_win1_tel = surface_field->apply_viscoelastic_spike_envelope(spike_env, ve_win1_params, dt_load_win1);
            } else {
                surface_field->apply_ballistic_relaxation(
                    config.surface_ballistic_smooth_A2,
                    surf_nuc_energy_eV,
                    target_props.E_coh,
                    beam_dir,
                    config.surface_bh_amp,
                    static_cast<double>(surf_rec.num_sputtered),
                    registry.get_atomic_volume_A3()
                );
            }
            run_surface_defect_sweep();
        }

        // 8.5 Stage 1: In-Cascade Direct Vacancy Loop Collapse (BCC metals, E_sub >= mu, S_V >= S_min_collapse)
        if (target_props.type == LatticeType::BCC && !sub_contexts.empty()) {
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
            auto disp_fn = boundary.get_displacement_fn();
            std::vector<int32_t> vclus_ids;
            for (const auto& [cid, clus] : registry.get_all_clusters()) {
                if (clus.type == DefectType::VACANCY && !clus.is_loop && !clus.in_cascade_evaluated) {
                    vclus_ids.push_back(cid);
                }
            }
            for (int32_t cid : vclus_ids) {
                auto& clus = registry.get_cluster(cid);
                clus.in_cascade_evaluated = true;
                if (clus.size < config.vloop_min_size) continue;

                // Match cluster to nearest parent subcascade from current ion strike
                int best_sub_idx = -1;
                double best_dist = 1e30;
                for (size_t s_idx = 0; s_idx < sub_contexts.size(); ++s_idx) {
                    Vector3D rel = disp_fn ? disp_fn(sub_contexts[s_idx].centroid, clus.centroid)
                                           : (clus.centroid - sub_contexts[s_idx].centroid);
                    double d = rel.length();
                    if (d < best_dist) {
                        best_dist = d;
                        best_sub_idx = static_cast<int>(s_idx);
                    }
                }
                if (best_sub_idx < 0) continue;
                const auto& psub = sub_contexts[best_sub_idx];
                if (psub.energy < mu) continue;

                // Evaluate English-Jenkins in-cascade collapse efficiency law
                double s_excess = static_cast<double>(clus.size - config.vloop_min_size);
                double s_scale = std::max(1.0, config.vloop_scale_size);
                double p_collapse = config.vloop_in_cascade_beta0 * (1.0 - std::exp(-s_excess / s_scale));
                double u_coll = (rand() % 10000) / 10000.0;
                if (u_coll < p_collapse) {
                    clus.is_loop = true;
                    Vector3D rel_vec = disp_fn ? disp_fn(psub.centroid, clus.centroid) : (clus.centroid - psub.centroid);
                    if (rel_vec.length() < 1e-3) {
                        rel_vec = psub.fallback_dir;
                    }
                    Vector3D rel_hat = rel_vec.normalized();

                    double f_111 = config.get_effective_vloop_111_ratio(target->Z);
                    double u_branch = (rand() % 10000) / 10000.0;
                    if (u_branch < f_111) {
                        // Glissile 1/2<111> vacancy loop oriented along relative subcascade vector
                        int best_k = 0;
                        double max_proj = -1.0;
                        for (int k = 0; k < 4; ++k) {
                            double proj = std::abs(rel_hat.dot(b111_dirs[k].normalized()));
                            if (proj > max_proj) {
                                max_proj = proj;
                                best_k = k;
                            }
                        }
                        clus.burgers_vector = b111_dirs[best_k].normalized() * (config.target_a0 * std::sqrt(3.0) / 2.0);
                        clus.is_glissile = (clus.size >= 4 && clus.size <= 150);
                    } else {
                        // Sessile a0<100> vacancy loop
                        int best_k = 0;
                        double max_proj = -1.0;
                        for (int k = 0; k < 3; ++k) {
                            double proj = std::abs(rel_hat.dot(b100_dirs[k]));
                            if (proj > max_proj) {
                                max_proj = proj;
                                best_k = k;
                            }
                        }
                        clus.burgers_vector = b100_dirs[best_k] * config.target_a0;
                        clus.is_glissile = false;
                    }
                    registry.recompute_cluster_geometry(cid);
                }
            }
        } else if (target_props.type == LatticeType::FCC && !sub_contexts.empty()) {
            static const Vector3D b110_dirs[6] = {
                { 1.0,  1.0,  0.0},
                { 1.0, -1.0,  0.0},
                { 1.0,  0.0,  1.0},
                { 1.0,  0.0, -1.0},
                { 0.0,  1.0,  1.0},
                { 0.0,  1.0, -1.0}
            };
            static const Vector3D b111_dirs[4] = {
                { 1.0,  1.0,  1.0},
                {-1.0,  1.0,  1.0},
                { 1.0, -1.0,  1.0},
                { 1.0,  1.0, -1.0}
            };

            auto disp_fn = boundary.get_displacement_fn();
            std::vector<int32_t> vclus_ids;
            for (const auto& [cid, clus] : registry.get_all_clusters()) {
                if (clus.type == DefectType::VACANCY && !clus.is_loop && !clus.is_sft && !clus.in_cascade_evaluated) {
                    vclus_ids.push_back(cid);
                }
            }

            double a0 = config.target_a0;
            double omega = (a0 * a0 * a0) / 4.0; // FCC atomic volume
            double E_coh = (target_props.E_coh > 0.5) ? target_props.E_coh : 3.49;
            double mu_shear = 0.26 * (E_coh / omega); // eV / A^3
            const double nu = 0.33;
            const double E_core = 0.5;
            double sfe_mJ_m2 = config.get_effective_sfe_mJ_m2(target_props.Z);
            double gamma_sfe = sfe_mJ_m2 * 6.241509e-5; // eV / A^2
            double b_sr = (std::sqrt(2.0) / 6.0) * a0;
            double b_F = a0 / std::sqrt(3.0);
            double b_P = a0 / std::sqrt(2.0);
            const double kB = 8.617333262e-5;
            const double T_eff = 2500.0; // Effective thermal spike quench temperature (K)
            const double kB_Teff = kB * T_eff; // ~0.2154 eV

            for (int32_t cid : vclus_ids) {
                auto& clus = registry.get_cluster(cid);
                clus.in_cascade_evaluated = true;
                if (clus.size < config.fcc_vloop_min_size) continue;

                // Match cluster to nearest parent subcascade
                int best_sub_idx = -1;
                double best_dist = 1e30;
                for (size_t s_idx = 0; s_idx < sub_contexts.size(); ++s_idx) {
                    Vector3D rel = disp_fn ? disp_fn(sub_contexts[s_idx].centroid, clus.centroid)
                                           : (clus.centroid - sub_contexts[s_idx].centroid);
                    double d = rel.length();
                    if (d < best_dist) {
                        best_dist = d;
                        best_sub_idx = static_cast<int>(s_idx);
                    }
                }
                if (best_sub_idx < 0) continue;
                const auto& psub = sub_contexts[best_sub_idx];
                if (psub.energy < mu) continue;

                // In-cascade collapse probability
                double s_excess = static_cast<double>(clus.size - config.fcc_vloop_min_size);
                double s_scale = std::max(1.0, config.fcc_vloop_scale_size);
                double p_collapse = config.fcc_in_cascade_beta0 * (1.0 - std::exp(-s_excess / s_scale));
                double u_coll = (rand() % 10000) / 10000.0;
                if (u_coll >= p_collapse) continue;

                double SV = static_cast<double>(clus.size);

                // Calibrated Four-State Energetics (ZSW 1987 screened formulation)
                // 1. SFT energy (State 1)
                double L = a0 * std::sqrt(SV / 2.0);
                double log_sft = std::log(std::max(1.0, L / b_sr));
                double E_sft = ((6.0 * mu_shear * b_sr * b_sr * L) / (4.0 * M_PI * (1.0 - nu))) * (log_sft + 0.40)
                               + std::sqrt(3.0) * L * L * gamma_sfe;

                // 2. Frank loop energy (State 2)
                double R_F = std::sqrt((SV * omega) / (M_PI * b_F));
                double E_frank = (mu_shear * b_F * b_F / (2.0 * (1.0 - nu))) * R_F *
                                 (std::log(std::max(1.5, 4.0 * R_F / b_F)) - 1.0 + E_core)
                                 + M_PI * R_F * R_F * gamma_sfe;

                // 3. Perfect prismatic loop energy (State 3)
                double R_P = std::sqrt((SV * omega) / (M_PI * b_P));
                double E_perfect = (mu_shear * b_P * b_P / (2.0 * (1.0 - nu))) * R_P *
                                   (std::log(std::max(1.5, 4.0 * R_P / b_P)) - 1.0 + E_core);

                // Per-defect excess energy Boltzmann weighting
                double min_E = std::min({E_sft, E_frank, E_perfect});
                double dE_sft = (E_sft - min_E) / SV;
                double dE_frank = (E_frank - min_E) / SV;
                double dE_perfect = (E_perfect - min_E) / SV;

                double w_sft = std::exp(-dE_sft / kB_Teff);
                double w_frank = std::exp(-dE_frank / kB_Teff);
                double w_perfect = std::exp(-dE_perfect / kB_Teff);
                double w_sum = w_sft + w_frank + w_perfect;

                double p_sft = w_sft / w_sum;
                double p_frank = w_frank / w_sum;

                Vector3D rel_vec = disp_fn ? disp_fn(psub.centroid, clus.centroid) : (clus.centroid - psub.centroid);
                if (rel_vec.length() < 1e-3) {
                    rel_vec = psub.fallback_dir;
                }
                Vector3D rel_hat = rel_vec.normalized();

                double u_state = (rand() % 10000) / 10000.0;
                if (u_state < p_sft && SV >= 6.0) {
                    clus.is_sft = true;
                    clus.is_loop = false;
                    clus.is_faulted = true;
                    clus.is_glissile = false;
                    clus.burgers_vector = {0.0, 0.0, 0.0};
                } else if (u_state < (p_sft + p_frank)) {
                    clus.is_sft = false;
                    clus.is_loop = true;
                    clus.is_faulted = true;
                    clus.is_glissile = false;
                    int best_k = 0;
                    double max_proj = -1.0;
                    for (int k = 0; k < 4; ++k) {
                        double proj = std::abs(rel_hat.dot(b111_dirs[k].normalized()));
                        if (proj > max_proj) {
                            max_proj = proj;
                            best_k = k;
                        }
                    }
                    clus.burgers_vector = b111_dirs[best_k].normalized() * (a0 / std::sqrt(3.0));
                } else {
                    clus.is_sft = false;
                    clus.is_loop = true;
                    clus.is_faulted = false;
                    clus.is_glissile = (clus.size >= 4 && clus.size <= 150);
                    int best_k = 0;
                    double max_proj = -1.0;
                    for (int k = 0; k < 6; ++k) {
                        double proj = std::abs(rel_hat.dot(b110_dirs[k].normalized()));
                        if (proj > max_proj) {
                            max_proj = proj;
                            best_k = k;
                        }
                    }
                    clus.burgers_vector = b110_dirs[best_k].normalized() * (a0 / std::sqrt(2.0));
                }
                registry.recompute_cluster_geometry(cid);
            }
        } else if (target_props.type == LatticeType::HCP && !sub_contexts.empty()) {
            // HCP Stage 1 In-Cascade Direct Vacancy Loop Collapse: <a> prismatic 1/3<11-20> vs <c> basal faulted 1/6<20-23>
            static const Vector3D ba_dirs[3] = {
                { 1.0, 0.0, 0.0 },
                { 0.5, 0.8660254037844386, 0.0 },
                {-0.5, 0.8660254037844386, 0.0 }
            };
            const double inv_sqrt3 = 1.0 / std::sqrt(3.0);
            static const double px_c[6] = { 0.0,  0.0,  0.8660254037844386, -0.8660254037844386,  0.8660254037844386, -0.8660254037844386 };
            static const double py_c[6] = { 1.0, -1.0,  0.5,                -0.5,                -0.5,                 0.5 };

            auto disp_fn = boundary.get_displacement_fn();
            std::vector<int32_t> vclus_ids;
            for (const auto& [cid, clus] : registry.get_all_clusters()) {
                if (clus.type == DefectType::VACANCY && !clus.is_loop && !clus.in_cascade_evaluated) {
                    vclus_ids.push_back(cid);
                }
            }

            double a0 = config.target_a0;
            double c0 = (target_props.c0 > 0.0) ? target_props.c0 : (1.633 * a0);
            double omega = (std::sqrt(3.0) / 4.0) * a0 * a0 * c0;
            double E_coh = (target_props.E_coh > 0.5) ? target_props.E_coh : 4.85;
            double mu_shear = 0.27 * (E_coh / omega);
            const double nu_hcp = 0.32;
            const double E_core = 0.5;
            double sfe_mJ_m2 = config.get_effective_sfe_mJ_m2(target_props.Z);
            double gamma_sfe = sfe_mJ_m2 * 6.241509e-5; // eV / A^2 (I1 basal fault)
            double b_a = a0;
            double b_c = std::sqrt((a0 * a0) / 3.0 + 0.25 * c0 * c0);
            const double kB_Teff = 8.617333262e-5 * 2500.0; // Quench Boltzmann scale

            for (int32_t cid : vclus_ids) {
                auto& clus = registry.get_cluster(cid);
                clus.in_cascade_evaluated = true;
                if (clus.size < config.hcp_vloop_min_size) continue;

                int best_sub_idx = -1;
                double best_dist = 1e30;
                for (size_t s_idx = 0; s_idx < sub_contexts.size(); ++s_idx) {
                    Vector3D rel = disp_fn ? disp_fn(sub_contexts[s_idx].centroid, clus.centroid)
                                           : (clus.centroid - sub_contexts[s_idx].centroid);
                    double d = rel.length();
                    if (d < best_dist) {
                        best_dist = d;
                        best_sub_idx = static_cast<int>(s_idx);
                    }
                }
                if (best_sub_idx < 0) continue;
                const auto& psub = sub_contexts[best_sub_idx];
                if (psub.energy < mu) continue;

                double s_excess = static_cast<double>(clus.size - config.hcp_vloop_min_size);
                double s_scale = std::max(1.0, config.hcp_vloop_scale_size);
                double p_collapse = config.hcp_in_cascade_beta0 * (1.0 - std::exp(-s_excess / s_scale));
                double u_coll = (rand() % 10000) / 10000.0;
                if (u_coll >= p_collapse) continue;

                double SV = static_cast<double>(clus.size);
                double R_a = std::sqrt((SV * omega) / (M_PI * b_a));
                double E_a = (mu_shear * b_a * b_a / (2.0 * (1.0 - nu_hcp))) * R_a *
                             (std::log(std::max(1.5, 4.0 * R_a / b_a)) - 1.0 + E_core);

                double R_c = std::sqrt((SV * omega) / (M_PI * b_c));
                double E_c = (mu_shear * b_c * b_c / (2.0 * (1.0 - nu_hcp))) * R_c *
                             (std::log(std::max(1.5, 4.0 * R_c / b_c)) - 1.0 + E_core)
                             + M_PI * R_c * R_c * gamma_sfe;

                double p_c = 0.0;
                if (config.hcp_vloop_c_ratio >= 0.0) {
                    p_c = std::clamp(config.hcp_vloop_c_ratio, 0.0, 1.0);
                } else {
                    double min_E = std::min(E_a, E_c);
                    double w_a = std::exp(-((E_a - min_E) / SV) / kB_Teff);
                    double w_c = std::exp(-((E_c - min_E) / SV) / kB_Teff);
                    p_c = w_c / (w_a + w_c);
                }

                Vector3D rel_vec = disp_fn ? disp_fn(psub.centroid, clus.centroid) : (clus.centroid - psub.centroid);
                if (rel_vec.length() < 1e-3) rel_vec = psub.fallback_dir;
                Vector3D rel_hat = rel_vec.normalized();

                clus.is_loop = true;
                double u_branch = (rand() % 10000) / 10000.0;
                if (u_branch < p_c) {
                    // Sessile <c>-component faulted basal loop 1/6<20-23>
                    int best_k = 0;
                    double max_proj = -1.0;
                    for (int k = 0; k < 6; ++k) {
                        Vector3D bc_vec{ px_c[k] * (a0 * inv_sqrt3), py_c[k] * (a0 * inv_sqrt3), 0.5 * c0 };
                        double proj = std::abs(rel_hat.dot(bc_vec.normalized()));
                        if (proj > max_proj) {
                            max_proj = proj;
                            best_k = k;
                        }
                    }
                    clus.burgers_vector = Vector3D{ px_c[best_k] * (a0 * inv_sqrt3), py_c[best_k] * (a0 * inv_sqrt3), 0.5 * c0 };
                    clus.is_faulted = true;
                    clus.is_glissile = false;
                } else {
                    // Glissile <a>-type prismatic loop 1/3<11-20>
                    int best_k = 0;
                    double max_proj = -1.0;
                    for (int k = 0; k < 3; ++k) {
                        double proj = std::abs(rel_hat.dot(ba_dirs[k]));
                        if (proj > max_proj) {
                            max_proj = proj;
                            best_k = k;
                        }
                    }
                    clus.burgers_vector = ba_dirs[best_k] * b_a;
                    clus.is_faulted = false;
                    clus.is_glissile = (clus.size >= 4 && clus.size <= 150);
                }
                registry.recompute_cluster_geometry(cid);
            }
        }

        // Dynamic kinetic volume update based on active damage layer depth (D_98,V + 2*a0)
        active_depth_A = registry.compute_active_damage_depth_A(u_axis, 20.0, 0.98);
        control_vol_A3 = boundary.get_control_area_A2() * active_depth_A;
        atoms_in_control = rho * control_vol_A3;
        temporal_mgr.set_active_depth(active_depth_A);

        // Synchronize live Phase 4B GB topology before Mullins thermal grooving samples surface GB intersections
        if (poly_target && surface_field && config.surface_gb_groove_slope > 0.0 &&
            config.temporal_evolution_mode >= 1 && config.gb_rebake_interval > 0) {
            run_phase4b_step(false, std::min(config.gb_rebake_disp_a0, 0.05));
        }

        // 9. Advance time: inter-cascade thermal evolution & sink sweeping (Window II viscoelastic relaxation)
        if (use_viscoelastic_surface) {
            temporal_mgr.set_viscoelastic_window_params(ve_win2_params, true);
        } else {
            temporal_mgr.set_viscoelastic_window_params(ve_win2_params, false);
        }
        if (dt_relax_win2 > 0.0) {
            temporal_mgr.advance_time(registry, dt_relax_win2);
        }

        // Sweep any bulk defects uncovered by dynamic surface recession during temporal evolution
        if (surface_field) {
            run_surface_defect_sweep();
        }

        // Refresh kinetic volume after temporal evolution before logging metrics
        active_depth_A = registry.compute_active_damage_depth_A(u_axis, 20.0, 0.98);
        if (surface_field) {
            active_depth_A = std::max(20.0, active_depth_A - surface_field->get_mean_height_A());
        }
        control_vol_A3 = boundary.get_control_area_A2() * active_depth_A;
        atoms_in_control = rho * control_vol_A3;
        temporal_mgr.set_active_depth(active_depth_A);

        // Global open-surface mass conservation audit check (Single crystal, Amorphous, and Polycrystal)
        audit_mass_conservation("Post-ion", static_cast<int64_t>(i + 1));

        // Phase 4B: Hybrid Displacement-Triggered & Fallback-Capped Laguerre Weight Perturbation and Rebake
        if (poly_target && config.gb_rebake_interval > 0) {
            ++ions_since_rebake;
            double post_disp_a0 = (surface_field && config.surface_gb_groove_slope > 0.0)
                                ? std::min(config.gb_rebake_disp_a0, 0.05)
                                : -1.0;
            run_phase4b_step(false, post_disp_a0);
        }

        // 10. Logging nominal dpa and microstructural evolution (recomputed consistently on current dynamic D_kin)
        double nrt_dpa = (0.8 * config.incident_energy / (2.0 * Ed));
        cumulative_nominal_dpa = (atoms_in_control > 0.0)
                               ? ((static_cast<double>(i + 1) * nrt_dpa) / atoms_in_control)
                               : 0.0;

        if (log_surface_rheology && surface_field) {
            const ViscoelasticTelemetry& win2_tel_acc = surface_field->get_last_viscoelastic_telemetry();
            if (ve_win1_tel.stress_diverged || win2_tel_acc.stress_diverged) {
                ++interval_div_count;
            }
            if (ve_win1_tel.tau_rms_GPa > interval_tau_peak_GPa) {
                interval_tau_peak_GPa = ve_win1_tel.tau_rms_GPa;
            }
            if (ve_win1_tel.max_wi > interval_max_wi) {
                interval_max_wi = ve_win1_tel.max_wi;
            }
            if (ve_win1_tel.N1_rms_GPa > 1.0e-12) {
                const double r = std::abs(ve_win1_tel.N2_rms_GPa) / ve_win1_tel.N1_rms_GPa;
                if (!interval_has_ratio || r < interval_min_ratio) {
                    interval_min_ratio = r;
                    interval_min_ratio_n1 = ve_win1_tel.N1_rms_GPa;
                    interval_min_ratio_n2 = ve_win1_tel.N2_rms_GPa;
                    interval_has_ratio = true;
                }
            }
        }

        const int step = std::max(1, config.num_ions / 10);
        const bool need_progress = ((i + 1) % step == 0 || i + 1 == config.num_ions);
        const bool need_evo_dump = (config.dump_evo_interval > 0 && ((i + 1) % config.dump_evo_interval == 0));
        const bool need_log = (effective_log_interval <= 1) || (i == 0) || ((i + 1) % effective_log_interval == 0) || (i + 1 == config.num_ions) || need_evo_dump;

        SummaryMetrics m{};
        if (need_log || need_progress) {
            m = tally_engine.compute_summary_metrics(registry, control_vol_A3);
        }

        if (need_log) {
            double inst_fluence = (boundary.get_control_area_A2() > 0.0)
                                ? (static_cast<double>(i + 1) / (boundary.get_control_area_A2() * 1.0e-16))
                                : 0.0;
            int gb_v_abs = poly_target ? poly_target->get_gb_registry().get_total_absorbed_vacancies() : 0;
            int gb_i_abs = poly_target ? poly_target->get_gb_registry().get_total_absorbed_interstitials() : 0;
            SurfaceStatistics surf_st = surface_field ? surface_field->compute_statistics() : SurfaceStatistics{};
            dose_log << i + 1 << " " << cumulative_nominal_dpa << " "
                     << m.total_vacancies << " " << m.total_interstitials << " "
                     << (m.vac_clusters + m.int_clusters) << " "
                     << std::max(m.max_vac_cluster, m.max_int_cluster) << " "
                     << m.delta_rho_uohm_cm << " "
                     << inst_fluence << " " << gb_v_abs << " " << gb_i_abs << " "
                     << registry.get_sputtered_atoms() << " "
                     << registry.get_surface_absorbed_interstitials() << " "
                     << registry.get_surface_absorbed_vacancies() << " "
                     << registry.get_implanted_ions() << " "
                     << registry.get_backscattered_ions() << " "
                     << active_depth_A << " "
                     << surf_st.mean_height_A << " "
                     << surf_st.rms_roughness_Rq_A << " "
                     << surf_st.peak_valley_Rz_A << "\n";

            if (log_surface_rheology && rheology_log.is_open()) {
                const ViscoelasticTelemetry& win2_tel = surface_field->get_last_viscoelastic_telemetry();
                double sim_time_s = static_cast<double>(i + 1) * dt_event;
                double de_spike = (spike_env.t_spike_s > 0.0) ? (ve_win1_params.lambda1_s / spike_env.t_spike_s) : 0.0;
                double de_flux = (dt_event > 0.0) ? (ve_win1_params.lambda1_s / dt_event) : 0.0;
                double rp_mean_now = (implanted_depth_count > 0)
                                   ? (implanted_depth_sum_A / static_cast<double>(implanted_depth_count))
                                   : 0.0;
                double rn_now = static_cast<double>(registry.get_backscattered_ions()) / static_cast<double>(i + 1);
                double sy_now = static_cast<double>(registry.get_sputtered_atoms()) / static_cast<double>(i + 1);
                double gas_ret = 0.0;
                if (helium_mgr) {
                    int64_t he_imp = static_cast<int64_t>(i + 1) - helium_mgr->get_backscattered();
                    if (he_imp > 0) {
                        int64_t he_retained = he_imp - helium_mgr->get_outgassed_surface();
                        gas_ret = std::clamp(static_cast<double>(he_retained) / static_cast<double>(he_imp), 0.0, 1.0);
                    }
                } else if (i + 1 > 0) {
                    gas_ret = static_cast<double>(registry.get_implanted_ions()) / static_cast<double>(i + 1);
                }
                rheology_log << (i + 1) << " "
                             << sim_time_s << " "
                             << spike_env.t_ballistic_s << " "
                             << spike_env.t_spike_s << " "
                             << dt_event << " "
                             << de_spike << " "
                             << de_flux << " "
                             << ve_win1_params.h_eff_A << " "
                             << ve_win1_params.eta0_Pa_s << " "
                             << ve_win1_tel.eta_eff_mean_Pa_s << " "
                             << surf_st.rms_roughness_Rq_A << " "
                             << surf_st.max_slope << " "
                             << interval_tau_peak_GPa << " "
                             << (interval_has_ratio ? interval_min_ratio_n1 : ve_win1_tel.N1_rms_GPa) << " "
                             << (interval_has_ratio ? interval_min_ratio_n2 : ve_win1_tel.N2_rms_GPa) << " "
                             << win2_tel.elastic_rebound_A << " "
                             << interval_max_wi << " "
                             << interval_div_count << " "
                             << rp_mean_now << " "
                             << rn_now << " "
                             << sy_now << " "
                             << gas_ret << "\n";
                interval_div_count = 0;
                interval_tau_peak_GPa = 0.0;
                interval_max_wi = 0.0;
                interval_min_ratio = 1.0e30;
                interval_min_ratio_n1 = 0.0;
                interval_min_ratio_n2 = 0.0;
                interval_has_ratio = false;
            }
        }

        if (need_progress) {
            std::cout << "CUMULATIVE PROGRESS: " << i + 1 << " / " << config.num_ions
                      << " ions | Nom dpa: " << cumulative_nominal_dpa
                      << " | Vac: " << m.total_vacancies << " | Int: " << m.total_interstitials
                      << " | Max Cluster: " << std::max(m.max_vac_cluster, m.max_int_cluster)
                      << " | dRho: " << m.delta_rho_uohm_cm << " uOhm*cm" << std::endl;
        }

        if (need_evo_dump) {
            dose_log.flush();
            std::string step_dir = "evo_frames/step_" + std::to_string(i + 1) + "/";
            std::error_code ec;
            std::filesystem::create_directories(step_dir, ec);
            export_cumulative_outputs(step_dir, static_cast<int64_t>(i + 1));
        }
    }

    dose_log.close();
    if (rheology_log.is_open()) {
        rheology_log.close();
    }
    if (config.export_subdomains) {
        cumul_sub_file.close();
        double bin_A = (config.tally_bin_size > 0.0) ? config.tally_bin_size : 5.0;
        int max_bin = 0;
        for (const auto& [b, _] : cumul_damage_energy) {
            if (b > max_bin) max_bin = b;
        }
        std::ofstream cdam_file("cumulative_damage_depth.txt");
        cdam_file << "# depth_A damage_energy_eV\n";
        for (int b = 0; b <= max_bin; ++b) {
            double e_dam = cumul_damage_energy.count(b) ? cumul_damage_energy[b] : 0.0;
            cdam_file << std::fixed << std::setprecision(2) << (b * bin_A + 0.5 * bin_A) << " "
                      << std::scientific << std::setprecision(6) << e_dam << "\n";
        }
        cdam_file.close();
    }

    // Final Phase 4B tail-step settlement before post-anneal / post-tally and export
    if (poly_target && config.gb_rebake_interval > 0 && ions_since_rebake > 0) {
        run_phase4b_step(true, -1.0);
    }

    // Optional Two-Step Post-Implantation Thermal Annealing (Isothermal, Linear Ramp TDS, or Isochronal Step Recovery)
    if (config.post_anneal_time_s > 0.0) {
        const double T_start = (config.post_anneal_temp_K > 0.0) ? config.post_anneal_temp_K : config.temperature_K;
        const double t_total = config.post_anneal_time_s;
        const double ramp_K_s = std::max(0.0, config.post_anneal_ramp_K_s);
        const bool is_isochronal = config.post_anneal_isochronal;
        const double T_end_target = (config.post_anneal_end_temp_K > 0.0)
                                  ? config.post_anneal_end_temp_K
                                  : ((ramp_K_s > 1e-12) ? (T_start + ramp_K_s * t_total) : T_start);
        const double eff_ramp = (ramp_K_s > 1e-12)
                              ? ramp_K_s
                              : ((config.post_anneal_end_temp_K > T_start + 1e-6 && !is_isochronal)
                                 ? ((config.post_anneal_end_temp_K - T_start) / t_total)
                                 : 0.0);
        const int n_steps = std::max(1, config.post_anneal_steps);
        const std::string sched_name = is_isochronal
                                     ? "isochronal"
                                     : ((eff_ramp > 1e-12) ? "linear_ramp" : "isothermal");

        std::cout << "\nStarting Post-Implantation Thermal Annealing (" << sched_name << "):\n"
                  << "  Start Temp: " << T_start << " K | End Temp: " << T_end_target
                  << " K | Duration: " << t_total << " s"
                  << " | Ramp: " << eff_ramp << " K/s | Steps: " << n_steps << "\n";

        // Fixed pre-anneal reference specimen depth & volume so annealing resistivity recovery Delta rho(T) is unaliased
        const double anneal_ref_depth_A = std::max(
            registry.compute_active_damage_depth_A(u_axis, 20.0, 0.98),
            std::max(20.0, 10.0 * target_props.a0)
        );
        const double anneal_ref_vol_A3 = std::max(1.0e3, boundary.get_control_area_A2() * anneal_ref_depth_A);
        const SummaryMetrics m0 = tally_engine.compute_summary_metrics(registry, anneal_ref_vol_A3);
        const double drho0_uohm_cm = m0.delta_rho_uohm_cm;

        if (helium_mgr) {
            helium_mgr->set_beam_active(false);
            helium_mgr->refresh_pressures_and_elastic_swelling(registry, T_start, surface_field.get());
            helium_mgr->record_tds_snapshot(0.0, T_start, 0.0, 0, registry, amorph_field.get());
        }

        struct AnnealRecoveryRow {
            int step{0};
            double time_s{0.0};
            double dt_step_s{0.0};
            double temp_K{300.0};
            int64_t vacancies{0};
            int64_t interstitials{0};
            int64_t clusters{0};
            int max_cluster{0};
            double c_F{0.0};
            double delta_rho_uohm_cm{0.0};
            double drho_norm{1.0};
            double recovery_frac{0.0};
            double neg_ddrho_dT{0.0};
            double am_aSi_thickness_A{0.0};
            int64_t am_abs_V{0};
            int64_t am_abs_I{0};
            int64_t he_in_bubbles{0};
            int64_t he_outgassed{0};
        };
        std::vector<AnnealRecoveryRow> recovery_rows;
        recovery_rows.reserve(static_cast<size_t>(n_steps) + 1);

        auto capture_recovery = [&](int s_idx, double t_s, double dt_step, double T_rec, double prev_T, double prev_norm) {
            AnnealRecoveryRow row;
            row.step = s_idx;
            row.time_s = t_s;
            row.dt_step_s = dt_step;
            row.temp_K = T_rec;
            SummaryMetrics ms = tally_engine.compute_summary_metrics(registry, anneal_ref_vol_A3);
            row.vacancies = ms.total_vacancies;
            row.interstitials = ms.total_interstitials;
            row.clusters = ms.vac_clusters + ms.int_clusters;
            row.max_cluster = std::max(ms.max_vac_cluster, ms.max_int_cluster);
            row.c_F = ms.atomic_defect_concentration;
            row.delta_rho_uohm_cm = ms.delta_rho_uohm_cm;
            row.drho_norm = (drho0_uohm_cm > 1e-30) ? (ms.delta_rho_uohm_cm / drho0_uohm_cm) : (s_idx == 0 ? 1.0 : 0.0);
            row.recovery_frac = 1.0 - row.drho_norm;
            if (s_idx > 0 && std::abs(T_rec - prev_T) > 1e-6) {
                row.neg_ddrho_dT = -(row.drho_norm - prev_norm) / (T_rec - prev_T);
            }
            if (amorph_field) {
                row.am_aSi_thickness_A = amorph_field->compute_mean_amorphous_thickness_A(config.am_ingest_thresh);
                row.am_abs_V = amorph_field->get_total_absorbed_vacancies();
                row.am_abs_I = amorph_field->get_total_absorbed_interstitials();
            }
            if (helium_mgr) {
                row.he_in_bubbles = registry.count_cluster_he_atoms();
                row.he_outgassed = helium_mgr->get_outgassed_surface();
            }
            return row;
        };

        // Step 0: pre-anneal as-irradiated baseline (Delta rho_0)
        AnnealRecoveryRow row0 = capture_recovery(0, 0.0, 0.0, config.temperature_K, config.temperature_K, 1.0);
        recovery_rows.push_back(row0);
        double prev_rec_T = row0.temp_K;
        double prev_rec_norm = row0.drho_norm;

        double t_prev = 0.0;
        const double t_min_log = std::min(t_total / static_cast<double>(n_steps), std::max(1.0e-4, t_total * 1.0e-4));
        temporal_mgr.set_beam_active(false); // Beam is OFF during post-implantation annealing (eta_rad -> inf)
        for (int s = 1; s <= n_steps; ++s) {
            double t_cur = 0.0;
            double dt_s = 0.0;
            double T_mid = T_start;
            double T_end = T_start;

            if (is_isochronal) {
                // Equal holding duration dt_hold at discrete isochronal temperature steps T_1 .. T_N
                dt_s = t_total / static_cast<double>(n_steps);
                t_cur = t_prev + dt_s;
                double T_step = (n_steps == 1)
                              ? T_end_target
                              : (T_start + (T_end_target - T_start) * (static_cast<double>(s - 1) / static_cast<double>(n_steps - 1)));
                T_mid = T_step;
                T_end = T_step;
            } else if (eff_ramp > 1e-12 || n_steps == 1) {
                t_cur = t_total * (static_cast<double>(s) / static_cast<double>(n_steps));
                dt_s = std::max(0.0, t_cur - t_prev);
                T_mid = T_start + eff_ramp * (0.5 * (t_prev + t_cur));
                T_end = T_start + eff_ramp * t_cur;
            } else {
                // Logarithmic time grid for isothermal coarsening / effusion
                double frac = static_cast<double>(s) / static_cast<double>(n_steps);
                t_cur = (s == n_steps) ? t_total : (t_min_log * std::pow(t_total / t_min_log, frac));
                dt_s = std::max(0.0, t_cur - t_prev);
                T_mid = T_start;
                T_end = T_start;
            }
            current_eval_temp_K = T_end;

            temporal_mgr.set_temperature_override(T_mid);
            active_depth_A = registry.compute_active_damage_depth_A(u_axis, 20.0, 0.98);
            temporal_mgr.set_active_depth(active_depth_A);
            temporal_mgr.advance_time(registry, dt_s);
            if (surface_field) {
                run_surface_defect_sweep();
            }
            audit_mass_conservation("Post-anneal", -1);
            if (helium_mgr) {
                helium_mgr->record_tds_snapshot(
                    t_cur, T_end, dt_s, temporal_mgr.get_last_step_he_outgassed(), registry, amorph_field.get()
                );
            }
            AnnealRecoveryRow r_step = capture_recovery(s, t_cur, dt_s, T_end, prev_rec_T, prev_rec_norm);
            recovery_rows.push_back(r_step);
            prev_rec_T = T_end;
            prev_rec_norm = r_step.drho_norm;
            t_prev = t_cur;
        }
        temporal_mgr.set_beam_active(true);
        temporal_mgr.set_temperature_override(-1.0);

        // Export cumulative_anneal_recovery.txt for Isochronal / Ramp / Isothermal resistivity recovery plots
        std::ofstream rec_out("cumulative_anneal_recovery.txt");
        if (rec_out.is_open()) {
            double dt_hold_meta = t_total / static_cast<double>(n_steps);
            rec_out << "# META schedule=" << sched_name
                    << " target_Z=" << target_props.Z
                    << " ion_Z=" << config.ion_Z
                    << " T_imp_K=" << std::fixed << std::setprecision(2) << config.temperature_K
                    << " T_start_K=" << T_start
                    << " T_end_K=" << T_end_target
                    << " rho_fp_uohm_cm_atpct=" << std::setprecision(4) << config.get_effective_rho_fp(target_props.Z)
                    << " ref_depth_A=" << std::setprecision(2) << anneal_ref_depth_A
                    << " drho0_uohm_cm=" << std::scientific << std::setprecision(6) << drho0_uohm_cm
                    << " V0=" << m0.total_vacancies
                    << " I0=" << m0.total_interstitials
                    << " dt_hold_s=" << std::scientific << std::setprecision(6) << dt_hold_meta << "\n";
            rec_out << "# step time_s dt_step_s temp_K vacancies interstitials clusters max_cluster "
                    << "c_F delta_rho_uohm_cm drho_norm recovery_frac neg_ddrho_dT "
                    << "am_aSi_thickness_A am_abs_V am_abs_I he_in_bubbles he_outgassed\n";
            for (const auto& r : recovery_rows) {
                rec_out << r.step << " "
                        << std::scientific << std::setprecision(6) << r.time_s << " " << r.dt_step_s << " "
                        << std::fixed << std::setprecision(2) << r.temp_K << " "
                        << r.vacancies << " " << r.interstitials << " " << r.clusters << " " << r.max_cluster << " "
                        << std::scientific << std::setprecision(6) << r.c_F << " " << r.delta_rho_uohm_cm << " "
                        << std::fixed << std::setprecision(6) << r.drho_norm << " " << r.recovery_frac << " "
                        << std::scientific << std::setprecision(6) << r.neg_ddrho_dT << " "
                        << std::fixed << std::setprecision(4) << r.am_aSi_thickness_A << " "
                        << r.am_abs_V << " " << r.am_abs_I << " " << r.he_in_bubbles << " " << r.he_outgassed << "\n";
            }
        }
    }

    target->set_defect_registry(nullptr);

    // Final cluster analysis before post-tally
    registry.perform_cluster_analysis(config.get_effective_cluster_connect_A(target_props));
    if (helium_mgr) {
        helium_mgr->sync_released_he(registry, amorph_field.get());
        helium_mgr->refresh_pressures_and_elastic_swelling(registry, current_eval_temp_K, surface_field.get());
    }

    // Decoupled post-simulation spatial tallying & OVITO exports
    export_cumulative_outputs("", static_cast<int64_t>(config.num_ions));

    active_depth_A = registry.compute_active_damage_depth_A(u_axis, 20.0, 0.98);
    control_vol_A3 = boundary.get_control_area_A2() * active_depth_A;
    SummaryMetrics final_m = tally_engine.compute_summary_metrics(registry, control_vol_A3);
    if (target_props.type == LatticeType::FCC) {
        int sfts = 0, frank_v = 0, perfect_v = 0, voids_3d = 0;
        int frank_i = 0, perfect_i = 0;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size <= 0) continue;
            if (c.type == DefectType::VACANCY) {
                if (c.is_sft) sfts++;
                else if (c.is_loop) {
                    if (c.is_faulted) frank_v++;
                    else perfect_v++;
                } else voids_3d++;
            } else {
                if (c.is_loop) {
                    if (c.is_faulted) frank_i++;
                    else perfect_i++;
                }
            }
        }
        std::cout << "\n=== CUMULATIVE SIMULATION COMPLETE ===\n"
                  << "Surviving Vacancies: " << final_m.total_vacancies << "\n"
                  << "Surviving Interstitials: " << final_m.total_interstitials << "\n"
                  << "Total Clusters: " << (final_m.vac_clusters + final_m.int_clusters) << "\n"
                  << "Vacancy Clusters (3D Voids / SFTs / 1/3<111> Frank / 1/2<110> Perfect): "
                  << voids_3d << " / " << sfts << " / " << frank_v << " / " << perfect_v << "\n"
                  << "SIA Loops (1/3<111> Frank / 1/2<110> Perfect): " << frank_i << " / " << perfect_i << "\n"
                  << "Max Cluster Size: " << std::max(final_m.max_vac_cluster, final_m.max_int_cluster) << "\n"
                  << "Effective Kinetic Depth (D_98): " << active_depth_A << " A\n"
                  << "Defect Concentration (cF): " << final_m.atomic_defect_concentration << "\n"
                  << "Resistivity Increment (dRho): " << final_m.delta_rho_uohm_cm << " uOhm*cm\n";
    } else if (target_props.type == LatticeType::HCP) {
        int vloops_a = 0, vloops_c = 0, voids_3d = 0, iloops_a = 0, iloops_c = 0;
        double c0_ref = registry.get_c0();
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size <= 0) continue;
            bool is_c = c.is_faulted || (std::abs(c.burgers_vector.z) > 0.25 * c0_ref);
            if (c.type == DefectType::VACANCY) {
                if (c.is_loop) { if (is_c) vloops_c++; else vloops_a++; }
                else voids_3d++;
            } else {
                if (c.is_loop) { if (is_c) iloops_c++; else iloops_a++; }
            }
        }
        std::cout << "\n=== CUMULATIVE SIMULATION COMPLETE ===\n"
                  << "Surviving Vacancies: " << final_m.total_vacancies << "\n"
                  << "Surviving Interstitials: " << final_m.total_interstitials << "\n"
                  << "Total Clusters: " << (final_m.vac_clusters + final_m.int_clusters) << "\n"
                  << "Vacancy Clusters (3D Voids / <a> Prismatic Loops / <c> Basal Faulted Loops): "
                  << voids_3d << " / " << vloops_a << " / " << vloops_c << "\n"
                  << "SIA Loops (<a> Prismatic / <c> Basal): " << iloops_a << " / " << iloops_c << "\n"
                  << "Max Cluster Size: " << std::max(final_m.max_vac_cluster, final_m.max_int_cluster) << "\n"
                  << "Effective Kinetic Depth (D_98): " << active_depth_A << " A\n"
                  << "Defect Concentration (cF): " << final_m.atomic_defect_concentration << "\n"
                  << "Resistivity Increment (dRho): " << final_m.delta_rho_uohm_cm << " uOhm*cm\n";
    } else if (target_props.type == LatticeType::DIAMOND) {
        int v_clusters_3d = 0, frank_v = 0, perfect_v = 0;
        int i_clusters_3d = 0, rods_311 = 0, frank_i = 0, perfect_i = 0;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size <= 0) continue;
            if (c.type == DefectType::VACANCY) {
                if (c.is_loop) {
                    if (c.is_faulted) frank_v++;
                    else perfect_v++;
                } else v_clusters_3d++;
            } else {
                if (c.is_rod_311) rods_311++;
                else if (c.is_loop) {
                    if (c.is_faulted) frank_i++;
                    else perfect_i++;
                } else i_clusters_3d++;
            }
        }
        std::cout << "\n=== CUMULATIVE SIMULATION COMPLETE (DIAMOND SEMICONDUCTOR) ===\n"
                  << "Surviving Vacancies: " << final_m.total_vacancies << "\n"
                  << "Surviving Interstitials: " << final_m.total_interstitials << "\n"
                  << "Total Clusters: " << (final_m.vac_clusters + final_m.int_clusters) << "\n"
                  << "Vacancy Clusters (3D / 1/3<111> Frank / 1/2<110> Perfect): "
                  << v_clusters_3d << " / " << frank_v << " / " << perfect_v << "\n"
                  << "Interstitial Clusters (3D / {311} Rods / 1/3<111> Frank / 1/2<110> Perfect): "
                  << i_clusters_3d << " / " << rods_311 << " / " << frank_i << " / " << perfect_i << "\n"
                  << "Max Cluster Size: " << std::max(final_m.max_vac_cluster, final_m.max_int_cluster) << "\n"
                  << "Effective Kinetic Depth (D_98): " << active_depth_A << " A\n"
                  << "Defect Concentration (cF): " << final_m.atomic_defect_concentration << "\n";
    } else {
        int vloops_111 = 0, vloops_100 = 0, voids_3d = 0, iloops_111 = 0, iloops_100 = 0;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.size <= 0) continue;
            bool is_111 = (std::abs(c.burgers_vector.length() - 0.5 * std::sqrt(3.0) * config.target_a0) < 0.065 * config.target_a0);
            if (c.type == DefectType::VACANCY) {
                if (c.is_loop) { if (is_111) vloops_111++; else vloops_100++; }
                else voids_3d++;
            } else {
                if (c.is_loop) { if (is_111) iloops_111++; else iloops_100++; }
            }
        }
        std::cout << "\n=== CUMULATIVE SIMULATION COMPLETE ===\n"
                  << "Surviving Vacancies: " << final_m.total_vacancies << "\n"
                  << "Surviving Interstitials: " << final_m.total_interstitials << "\n"
                  << "Total Clusters: " << (final_m.vac_clusters + final_m.int_clusters) << "\n"
                  << "Vacancy Clusters (3D Voids / 1/2<111> Loops / <100> Loops): " << voids_3d << " / " << vloops_111 << " / " << vloops_100 << "\n"
                  << "SIA Loops (1/2<111> / <100>): " << iloops_111 << " / " << iloops_100 << "\n"
                  << "Max Cluster Size: " << std::max(final_m.max_vac_cluster, final_m.max_int_cluster) << "\n"
                  << "Effective Kinetic Depth (D_98): " << active_depth_A << " A\n"
                  << "Defect Concentration (cF): " << final_m.atomic_defect_concentration << "\n"
                  << "Resistivity Increment (dRho): " << final_m.delta_rho_uohm_cm << " uOhm*cm\n";
    }
    {
        int64_t v_gb = poly_target ? poly_target->get_gb_registry().get_total_absorbed_vacancies() : 0;
        int64_t i_gb = poly_target ? poly_target->get_gb_registry().get_total_absorbed_interstitials() : 0;
        int64_t v_am = amorph_field ? amorph_field->get_total_absorbed_vacancies() : 0;
        int64_t i_am = amorph_field ? amorph_field->get_total_absorbed_interstitials() : 0;
        int64_t lhs = (static_cast<int64_t>(final_m.total_vacancies) + v_gb + v_am) - (static_cast<int64_t>(final_m.total_interstitials) + i_gb + i_am);
        int64_t rhs = registry.get_sputtered_atoms() + registry.get_surface_absorbed_interstitials() - registry.get_surface_absorbed_vacancies();
        std::cout << "GB Absorbed (V / I): " << v_gb << " / " << i_gb << "\n"
                  << "Open-Surface Ledger: Sputtered=" << registry.get_sputtered_atoms()
                  << " | SurfSink(I=" << registry.get_surface_absorbed_interstitials()
                  << ", V=" << registry.get_surface_absorbed_vacancies() << ")"
                  << " | Implanted=" << registry.get_implanted_ions()
                  << " | Backscattered=" << registry.get_backscattered_ions() << "\n"
                  << "Host Conservation (V_tot - I_tot = " << lhs << " vs RHS = " << rhs << "): "
                  << ((lhs == rhs) ? "PASS" : "FAIL") << "\n";
        if (helium_mgr) {
            int n_bub = 0, n_empty = 0;
            for (const auto& [cid, c] : registry.get_all_clusters()) {
                (void)cid;
                if (c.type == DefectType::VACANCY && !c.is_loop && !c.is_sft) {
                    if (c.he_atoms > 0) n_bub++;
                    else if (c.size >= 4) n_empty++;
                }
            }
            bool he_ok = helium_mgr->assert_helium_conservation(registry, amorph_field.get());
            std::cout << "Helium Bubble Ledger: Ions=" << helium_mgr->get_total_he_ions()
                      << " | Mobile=" << helium_mgr->count_mobile_he()
                      << " | IntClus=" << helium_mgr->count_int_cluster_he()
                      << " | InBubbles=" << registry.count_cluster_he_atoms()
                      << " (N_bub=" << n_bub << ", N_empty_cav=" << n_empty << ")"
                      << " | InGB=" << helium_mgr->get_in_gb()
                      << " | InAmorph=" << (amorph_field ? amorph_field->get_total_absorbed_he() : 0)
                      << " | Outgassed=" << helium_mgr->get_outgassed_surface()
                      << " | Backscattered=" << helium_mgr->get_backscattered()
                      << " | TrapMutations=" << helium_mgr->get_total_trap_mutation_events()
                      << " | LoopPunches=" << helium_mgr->get_total_loop_punch_events()
                      << " (SIAs=" << helium_mgr->get_total_punched_sias() << ")"
                      << " | Bursts=" << helium_mgr->get_total_burst_bubbles()
                      << " | He Conservation: " << (he_ok ? "PASS" : "FAIL") << "\n";
        }
        if (surface_field) {
            SurfaceStatistics final_surf = surface_field->compute_statistics();
            double am_swell_A3 = amorph_field ? amorph_field->get_total_swelling_vol_A3() : 0.0;
            double bub_el_A3 = helium_mgr ? helium_mgr->get_total_bubble_elastic_swelling_A3() : 0.0;
            double expected_vol_A3 = static_cast<double>(registry.get_surface_absorbed_vacancies() - registry.get_surface_absorbed_interstitials()) * registry.get_atomic_volume_A3() - am_swell_A3 - bub_el_A3;
            double vol_err_A3 = std::abs(final_surf.net_volume_A3 - expected_vol_A3);
            std::cout << "Dynamic Surface Morphology: <h>=" << final_surf.mean_height_A << " A"
                      << " | Rq=" << final_surf.rms_roughness_Rq_A << " A"
                      << " | Rz=" << final_surf.peak_valley_Rz_A << " A"
                      << " | MaxSlope=" << final_surf.max_slope << "\n"
                      << "Surface Volume Balance: Int(h dA)=" << final_surf.net_volume_A3
                      << " A^3 vs (N_V_surf - N_I_surf)*Omega - V_am_swell - V_bub_el=" << expected_vol_A3
                      << " A^3 (|err|=" << vol_err_A3 << " A^3)\n";
            if (out_surface_stats) {
                *out_surface_stats = final_surf;
            }
        }
        if (amorph_field) {
            target->set_amorphization_field(nullptr);
        }
        std::cout << std::endl;
    }
}




