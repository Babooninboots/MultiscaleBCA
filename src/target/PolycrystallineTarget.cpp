#include "PolycrystallineTarget.hpp"
#include "../core/MaterialDatabase.hpp"
#include <iostream>
#include <cmath>
#include <random>

PolycrystallineTarget::PolycrystallineTarget(
    int z, 
    double m, 
    double rho, 
    const SimulationConfig& config,
    const std::string& seed_file,
    const std::string& euler_file
) : config(config) {
    this->Z = z;
    this->M = m;
    this->density_g_cm3 = rho;
    this->atomic_density_A3 = rho / (m * 1.660539);

    // Initialize base single crystalline target
    base_target = std::make_unique<CrystallineTarget>(z, m, rho, config.temperature_K, config.target_a0);

    MaterialProperties props = MaterialDatabase::get_properties(z);
    if (props.crystal_structure == "FCC") {
        d_NN = config.target_a0 * std::sqrt(2.0) / 2.0;
    } else if (props.crystal_structure == "Diamond") {
        d_NN = config.target_a0 * std::sqrt(3.0) / 4.0;
    } else if (props.crystal_structure == "HCP") {
        d_NN = config.target_a0;
    } else {
        // Default BCC (111 direction)
        d_NN = config.target_a0 * std::sqrt(3.0) / 2.0;
    }

    // Load geometry, build Voxel-Free Analytical Laguerre-Voronoi graph, and register sparse active patches
    double eff_scale = config.poly_scale_factor;
    double implied_box_A = config.compute_implied_seed_box_size_A();
    if (implied_box_A > 0.0) {
        eff_scale = -implied_box_A;
    }

    bool ok = topology.load_from_files(
        seed_file, 
        euler_file, 
        config.gb_voxel_size_A, 
        config.gb_thickness_A, 
        config.gb_patch_size_A,
        eff_scale,
        config.target_grain_size_A,
        config.poly_tile_x,
        config.poly_tile_shuffle
    );
    if (!ok) {
        std::cerr << "[PolycrystallineTarget] Failed to load polycrystal files! Falling back to empty box." << std::endl;
    }

    gb_registry.initialize_from_topology(
        topology,
        config.gb_s_hagb_nm2,
        config.gb_s_sigma3_nm2,
        config.gb_s_sigma11_nm2,
        config.gb_csl_prob,
        config.gb_lagb_eta15,
        config.gb_efp_ratio
    );
}

void PolycrystallineTarget::set_defect_registry(const PersistentDefectRegistry* reg) {
    if (base_target) {
        base_target->set_defect_registry(reg);
    }
}

void PolycrystallineTarget::set_amorphization_field(const AmorphizationField* af) {
    // Store in global polycrystal frame (base_target operates in rotated local grain coordinates)
    active_amorph_field = af;
}

void PolycrystallineTarget::seed_thread_rng(uint32_t seed) {
    if (base_target) {
        base_target->seed_thread_rng(seed);
    }
}

std::tuple<double, double, double> PolycrystallineTarget::get_next_collision(
    const Particle& p, 
    double mu, 
    double hot_cross_section_factor
) {
    auto partners = get_collision_partners(p, mu, hot_cross_section_factor);
    if (!partners.empty()) {
        return {partners[0].dx, partners[0].b, partners[0].phi};
    }
    return {1.0, 0.0, 0.0};
}

std::vector<CollisionPartner> PolycrystallineTarget::get_collision_partners(
    const Particle& p, 
    double mu, 
    double hot_cross_section_factor
) {
    // 0. Global-frame mutually exclusive dynamic amorphous dechanneling
    if (active_amorph_field != nullptr) {
        static thread_local std::mt19937 tl_am_rng(7717u);
        std::uniform_real_distribution<double> uni_dist(0.0, 1.0);
        double f_a = active_amorph_field->get_fraction(p.pos);
        if (f_a >= 0.85 || (f_a > 1e-6 && uni_dist(tl_am_rng) < f_a)) {
            double rho_a = std::max(1e-4, this->atomic_density_A3 / 1.018);
            double dx_am = std::pow(rho_a, -1.0 / 3.0);
            double p_max_am = std::sqrt(std::pow(rho_a, -2.0 / 3.0) / M_PI);
            if (p.E < mu) {
                p_max_am *= std::sqrt(hot_cross_section_factor);
                dx_am /= hot_cross_section_factor;
            }
            double b_am = p_max_am * std::sqrt(uni_dist(tl_am_rng));
            double phi_am = 2.0 * M_PI * uni_dist(tl_am_rng);
            Vector3D flight_pos = p.pos + (p.dir * dx_am);
            return {{dx_am, b_am, phi_am, flight_pos, false, 0}};
        }
    }

    // 1. Identify current grain from 3D Voxel grid
    PolyVoxel vox = topology.get_voxel_at(p.pos);
    uint16_t gid = vox.grain_id;
    if (gid >= topology.num_grains()) gid = 0;

    const GrainSeed& seed = topology.get_seed(gid);

    // 2. Transform global particle state to local grain coordinate system (non-periodic along X depth, periodic in Y, Z)
    Vector3D box_start = topology.get_box_start();
    Vector3D rel_pos = topology.apply_pbc_displacement(seed.pos, p.pos);
    Vector3D effective_seed_pos = p.pos - rel_pos;
    Vector3D x_loc = seed.R_g_inv * rel_pos;
    Vector3D dir_loc = seed.R_g_inv * p.dir;

    Particle p_loc = p;
    p_loc.pos = x_loc;
    p_loc.dir = dir_loc.normalized();

    // 3. Modulate thermal / structural disorder if inside GB buffer
    double effective_hot_factor = hot_cross_section_factor;
    if (vox.is_gb_voxel) {
        double misorientation = vox.get_misorientation_deg();
        double u_gb_scale = std::sin(0.5 * M_PI * std::min(1.0, misorientation / 15.0));
        effective_hot_factor *= (1.0 + 1.5 * u_gb_scale);
    }

    // 4. Query base crystalline target for candidate lattice sites in local frame
    auto local_partners = base_target->get_collision_partners(p_loc, mu, effective_hot_factor);

    // 5. Transform partners to global frame and apply Boundary Exclusion Gate
    std::vector<CollisionPartner> valid_partners;
    valid_partners.reserve(local_partners.size());

    double r_min_gb = 0.65 * d_NN;

    for (auto& cp : local_partners) {
        if (cp.is_empty_step) continue;

        // Transform atom position from local frame back to global Cartesian frame
        Vector3D atom_pos_global = effective_seed_pos + (seed.R_g * cp.atom_pos);

        // --- GATE 0: Front Vacuum Half-Space Exclusion Gate (x < box_start.x is vacuum) ---
        if (atom_pos_global.x < box_start.x) {
            continue;
        }

        // --- GATE 1: Domain Ownership Gate ---
        // Verify that the candidate lattice atom lies inside the current grain's domain
        PolyVoxel atom_vox = topology.get_voxel_at(atom_pos_global);
        if (atom_vox.grain_id != gid) {
            continue; // Candidate belongs to mathematical extension into neighbor's territory
        }

        // --- GATE 2: Grain Boundary Hard-Core Exclusion Gate ---
        // In the interface transition zone, reject unrelaxed pseudo-atoms too close to entrance point
        if (vox.is_gb_voxel) {
            double approach_dist = (atom_pos_global - p.pos).length();
            if (approach_dist < r_min_gb) {
                continue; // Phase clash pseudo-atom inside core exclusion zone
            }
        }

        // Passed both exclusion gates
        cp.atom_pos = atom_pos_global;
        valid_partners.push_back(cp);
    }

    // 6. Fallback if all candidates were filtered out (e.g. crossing boundary exactly)
    if (valid_partners.empty()) {
        double safe_step = std::max(1.0, 0.5 * r_min_gb);
        Vector3D flight_pos = p.pos + (p.dir * safe_step);
        return {{safe_step, 0.0, 0.0, flight_pos, true}};
    }

    return valid_partners;
}
