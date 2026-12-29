#include "CrystallineTarget.hpp"
#include "../core/MaterialDatabase.hpp"
#include <cmath>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
    std::mt19937& cryst_tl_rng() {
        unsigned int tid = 0u;
#ifdef _OPENMP
        tid = static_cast<unsigned int>(omp_get_thread_num());
#endif
        thread_local std::mt19937 tl_rng(42u + tid * 1337u);
        return tl_rng;
    }

    uint64_t& cryst_tl_seed_epoch() {
        thread_local uint64_t tl_seed_epoch = 0;
        return tl_seed_epoch;
    }

    // Debye function Phi(x) = (1/x) * int_0^x t / (e^t - 1) dt
    double debye_phi(double x) {
        if (x <= 1e-4) return 1.0 - x / 4.0 + (x * x) / 36.0;
        const int N = 64;
        double h = x / N;
        double sum = 0.0;
        for (int i = 0; i < N; ++i) {
            double t = (i + 0.5) * h;
            sum += t / std::expm1(t);
        }
        return (sum * h) / x;
    }
}

CrystallineTarget::CrystallineTarget(int z, double m, double rho, double temp_K, double a0) 
    : rng(42), normal_dist(0.0, 1.0), uniform_dist(0.0, 1.0) {
    this->Z = z;
    this->M = m;
    this->density_g_cm3 = rho;
    this->atomic_density_A3 = rho / (M * 1.660539);
    this->a0 = a0;
    this->temperature_K = temp_K;

    MaterialProperties props = MaterialDatabase::get_properties(z);
    this->crystal_structure = props.crystal_structure;
    double theta_D = (props.debye_temp_K > 10.0) ? props.debye_temp_K : 300.0;

    // Analytical Debye-Waller 1D RMS thermal vibration amplitude u_1 (Gemmell, Rev. Mod. Phys. 46, 129, 1974):
    // u_1 = sqrt( (3 * hbar^2) / (M * k_B * Theta_D) * (Phi(Theta_D / T) / (Theta_D / T) + 1/4) )
    // Prefactor sqrt(3 * hbar^2 / (amu * k_B)) = 12.0615 A * sqrt(amu * K)
    if (temp_K <= 0.0) {
        this->thermal_sigma = 0.0;
    } else {
        double x = theta_D / temp_K;
        double phi_x = debye_phi(x);
        this->thermal_sigma = 12.0615 * std::sqrt((1.0 / (M * theta_D)) * (phi_x / x + 0.25));
    }

    // Populate multi-lattice unit cell basis, sublattice parity, and periodic dimensions
    if (crystal_structure == "FCC") {
        cell_ax = cell_ay = cell_az = a0;
        d_nn_A = a0 / std::sqrt(2.0);
        unit_basis = {
            {0.0, 0.0, 0.0},
            {0.5 * a0, 0.5 * a0, 0.0},
            {0.5 * a0, 0.0, 0.5 * a0},
            {0.0, 0.5 * a0, 0.5 * a0}
        };
        basis_parity.assign(unit_basis.size(), 0);
    } else if (crystal_structure == "Diamond") {
        cell_ax = cell_ay = cell_az = a0;
        d_nn_A = 0.25 * std::sqrt(3.0) * a0;
        Vector3D fcc[4] = {
            {0.0, 0.0, 0.0},
            {0.5 * a0, 0.5 * a0, 0.0},
            {0.5 * a0, 0.0, 0.5 * a0},
            {0.0, 0.5 * a0, 0.5 * a0}
        };
        Vector3D shift(0.25 * a0, 0.25 * a0, 0.25 * a0);
        for (int i = 0; i < 4; ++i) {
            unit_basis.push_back(fcc[i]);
            basis_parity.push_back(+1); // Sublattice A
            unit_basis.push_back(fcc[i] + shift);
            basis_parity.push_back(-1); // Sublattice B (inversion partner of A)
        }
    } else if (crystal_structure == "HCP") {
        cell_ax = a0;
        cell_ay = std::sqrt(3.0) * a0;
        cell_az = (props.c0 > 0.0) ? props.c0 : 1.633 * a0;
        d_nn_A = a0;
        unit_basis = {
            {0.0, 0.0, 0.0},
            {0.5 * cell_ax, 0.5 * cell_ay, 0.0},
            {0.5 * cell_ax, (1.0 / 6.0) * cell_ay, 0.5 * cell_az},
            {0.0, (2.0 / 3.0) * cell_ay, 0.5 * cell_az}
        };
        basis_parity.assign(unit_basis.size(), 0);
    } else {
        // Default BCC (2-atom basis)
        cell_ax = cell_ay = cell_az = a0;
        d_nn_A = 0.5 * std::sqrt(3.0) * a0;
        unit_basis = {
            {0.0, 0.0, 0.0},
            {0.5 * a0, 0.5 * a0, 0.5 * a0}
        };
        basis_parity.assign(unit_basis.size(), 0);
    }

    this->p_max_search = std::sqrt( std::pow(this->atomic_density_A3, -2.0/3.0) / M_PI );

    if (!unit_basis.empty()) {
        basis_min = unit_basis[0];
        basis_max = unit_basis[0];
        for (size_t i = 1; i < unit_basis.size(); ++i) {
            basis_min.x = std::min(basis_min.x, unit_basis[i].x);
            basis_min.y = std::min(basis_min.y, unit_basis[i].y);
            basis_min.z = std::min(basis_min.z, unit_basis[i].z);
            basis_max.x = std::max(basis_max.x, unit_basis[i].x);
            basis_max.y = std::max(basis_max.y, unit_basis[i].y);
            basis_max.z = std::max(basis_max.z, unit_basis[i].z);
        }
        basis_center = (basis_min + basis_max) * 0.5;
        cell_half_diag = (basis_max - basis_center).length();
    }
}

void CrystallineTarget::seed_thread_rng(uint32_t seed) {
    cryst_tl_rng().seed(seed);
    cryst_tl_seed_epoch() = seed_epoch;
}

std::vector<CollisionPartner> CrystallineTarget::get_collision_partners(const Particle& p, double mu, double hot_cross_section_factor) {
    auto& tl_rng = cryst_tl_rng();
    auto& tl_seed_epoch = cryst_tl_seed_epoch();
    if (has_custom_seed && tl_seed_epoch != seed_epoch) {
        unsigned int tid = 0u;
#ifdef _OPENMP
        tid = static_cast<unsigned int>(omp_get_thread_num());
#endif
        tl_rng.seed(custom_seed * 2654435761u + tid * 1337u + 42u);
        tl_seed_epoch = seed_epoch;
    }
    std::normal_distribution<double> norm_dist(0.0, 1.0);
    std::uniform_real_distribution<double> uni_dist(0.0, 1.0);

    // 0. Mutually exclusive dynamic amorphous dechanneling (zero double-dechanneling with discrete defects)
    if (active_amorph_field != nullptr) {
        double f_a = active_amorph_field->get_fraction(p.pos);
        if (f_a >= 0.85 || (f_a > 1e-6 && uni_dist(tl_rng) < f_a)) {
            double rho_a = std::max(1e-4, this->atomic_density_A3 / 1.018); // a-Si ~1.8% less dense than c-Si
            double dx_am = std::pow(rho_a, -1.0 / 3.0);
            double p_max_am = std::sqrt(std::pow(rho_a, -2.0 / 3.0) / M_PI);
            if (p.E < mu) {
                p_max_am *= std::sqrt(hot_cross_section_factor);
                dx_am /= hot_cross_section_factor;
            }
            double b_am = p_max_am * std::sqrt(uni_dist(tl_rng));
            double phi_am = 2.0 * M_PI * uni_dist(tl_rng);
            Vector3D flight_pos = p.pos + (p.dir * dx_am);
            return {{dx_am, b_am, phi_am, flight_pos, false, 0}};
        }
    }

    // 1. Identify current unit cell
    int cx = (int)std::floor(p.pos.x / cell_ax);
    int cy = (int)std::floor(p.pos.y / cell_ay);
    int cz = (int)std::floor(p.pos.z / cell_az);

    // Superimpose Quaglieri-Hobler static strain variance from dislocation loops onto Debye-Waller thermal vibration
    double u_stat_sq = (active_registry != nullptr) ? active_registry->get_static_strain_variance(p.pos) : 0.0;
    double current_sigma = std::sqrt(thermal_sigma * thermal_sigma + u_stat_sq);
    if (p.E < mu) {
        current_sigma *= std::sqrt(hot_cross_section_factor);
        if (current_sigma < 0.2) current_sigma = 0.2;
    }

    thread_local std::vector<AtomSite> candidates;
    candidates.clear();
    if (candidates.capacity() < 32) candidates.reserve(32);

    // 2. Search local 5x5x5 block of unit cells using a tight forward-ray cylinder AABB
    const double vac_match_tol = (crystal_structure == "Diamond") ? (0.45 * d_nn_A) : (0.45 * a0);
    const double vac_tol_sq = vac_match_tol * vac_match_tol;
    const int search_radius = 2;

    // 6-sigma cylindrical pre-culling before vacancy lookup & Box-Muller norm_dist sampling
    const double pad_6sig = 6.0 * current_sigma;
    const double dx_cull_min = 0.1 - pad_6sig;
    const double b_cull_max = p_max_search + pad_6sig;
    const double b_cull_max_sq = b_cull_max * b_cull_max;

    // World AABB of the 5x5x5 cell block containing all basis atoms
    const double wbox_min_x = (cx - search_radius) * cell_ax + basis_min.x;
    const double wbox_max_x = (cx + search_radius) * cell_ax + basis_max.x;
    const double wbox_min_y = (cy - search_radius) * cell_ay + basis_min.y;
    const double wbox_max_y = (cy + search_radius) * cell_ay + basis_max.y;
    const double wbox_min_z = (cz - search_radius) * cell_az + basis_min.z;
    const double wbox_max_z = (cz + search_radius) * cell_az + basis_max.z;

    const double far_x = (p.dir.x >= 0.0) ? wbox_max_x : wbox_min_x;
    const double far_y = (p.dir.y >= 0.0) ? wbox_max_y : wbox_min_y;
    const double far_z = (p.dir.z >= 0.0) ? wbox_max_z : wbox_min_z;
    const double t_hi = (far_x - p.pos.x) * p.dir.x + (far_y - p.pos.y) * p.dir.y + (far_z - p.pos.z) * p.dir.z;

    if (t_hi > dx_cull_min) {
        const double rx_ext = b_cull_max * std::sqrt(std::max(0.0, 1.0 - p.dir.x * p.dir.x));
        const double ry_ext = b_cull_max * std::sqrt(std::max(0.0, 1.0 - p.dir.y * p.dir.y));
        const double rz_ext = b_cull_max * std::sqrt(std::max(0.0, 1.0 - p.dir.z * p.dir.z));

        const double t0x = dx_cull_min * p.dir.x, t1x = t_hi * p.dir.x;
        const double t0y = dx_cull_min * p.dir.y, t1y = t_hi * p.dir.y;
        const double t0z = dx_cull_min * p.dir.z, t1z = t_hi * p.dir.z;

        const double aabb_min_x = std::max(wbox_min_x, p.pos.x + std::min(t0x, t1x) - rx_ext);
        const double aabb_max_x = std::min(wbox_max_x, p.pos.x + std::max(t0x, t1x) + rx_ext);
        const double aabb_min_y = std::max(wbox_min_y, p.pos.y + std::min(t0y, t1y) - ry_ext);
        const double aabb_max_y = std::min(wbox_max_y, p.pos.y + std::max(t0y, t1y) + ry_ext);
        const double aabb_min_z = std::max(wbox_min_z, p.pos.z + std::min(t0z, t1z) - rz_ext);
        const double aabb_max_z = std::min(wbox_max_z, p.pos.z + std::max(t0z, t1z) + rz_ext);

        const int ix_lo = std::max(cx - search_radius, static_cast<int>(std::floor((aabb_min_x - basis_max.x - 1.0e-9) / cell_ax)));
        const int ix_hi = std::min(cx + search_radius, static_cast<int>(std::floor((aabb_max_x - basis_min.x + 1.0e-9) / cell_ax)));
        const int iy_lo = std::max(cy - search_radius, static_cast<int>(std::floor((aabb_min_y - basis_max.y - 1.0e-9) / cell_ay)));
        const int iy_hi = std::min(cy + search_radius, static_cast<int>(std::floor((aabb_max_y - basis_min.y + 1.0e-9) / cell_ay)));
        const int iz_lo = std::max(cz - search_radius, static_cast<int>(std::floor((aabb_min_z - basis_max.z - 1.0e-9) / cell_az)));
        const int iz_hi = std::min(cz + search_radius, static_cast<int>(std::floor((aabb_max_z - basis_min.z + 1.0e-9) / cell_az)));

        if (ix_lo <= ix_hi && iy_lo <= iy_hi && iz_lo <= iz_hi) {
            // Hoist local vacancy lookup ONCE using the tight forward-ray AABB (with depth fast-skip)
            thread_local std::vector<Vector3D> local_vacancies;
            local_vacancies.clear();
            if (active_registry != nullptr && active_registry->count_active_vacancies() > 0) {
                const Vector3D pad_v{vac_match_tol, vac_match_tol, vac_match_tol};
                active_registry->query_vacancies_in_aabb(
                    Vector3D{aabb_min_x, aabb_min_y, aabb_min_z} - pad_v,
                    Vector3D{aabb_max_x, aabb_max_y, aabb_max_z} + pad_v,
                    local_vacancies
                );
            }
            const bool has_local_vacs = !local_vacancies.empty();
            const double cell_b_max = b_cull_max + cell_half_diag;
            const double cell_b_max_sq = cell_b_max * cell_b_max;

            for (int ix = ix_lo; ix <= ix_hi; ++ix) {
                const double ox = ix * cell_ax;
                for (int iy = iy_lo; iy <= iy_hi; ++iy) {
                    const double oy = iy * cell_ay;
                    for (int iz = iz_lo; iz <= iz_hi; ++iz) {
                        const double oz = iz * cell_az;
                        // Cell-level bounding-sphere vs forward cylinder pre-cull
                        const double rcx = (ox + basis_center.x) - p.pos.x;
                        const double rcy = (oy + basis_center.y) - p.pos.y;
                        const double rcz = (oz + basis_center.z) - p.pos.z;
                        const double dx_c = rcx * p.dir.x + rcy * p.dir.y + rcz * p.dir.z;
                        if (dx_c + cell_half_diag <= dx_cull_min) continue;
                        const double rc_sq = rcx * rcx + rcy * rcy + rcz * rcz;
                        if (rc_sq - dx_c * dx_c >= cell_b_max_sq) continue;

                        const Vector3D cell_origin(ox, oy, oz);
                        for (size_t bi = 0; bi < unit_basis.size(); ++bi) {
                            Vector3D atom_pos = cell_origin + unit_basis[bi];

                            Vector3D rel_raw = atom_pos - p.pos;
                            double dx_raw = rel_raw.dot(p.dir);
                            if (dx_raw <= dx_cull_min) continue;
                            double b_raw_sq = rel_raw.length_squared() - dx_raw * dx_raw;
                            if (b_raw_sq >= b_cull_max_sq) continue;

                            // Damage-aware vacancy check: skip lattice site if occupied by an active vacancy
                            if (has_local_vacs) {
                                bool is_vac = false;
                                for (const auto& vpos : local_vacancies) {
                                    if ((vpos - atom_pos).length_squared() <= vac_tol_sq) {
                                        is_vac = true;
                                        break;
                                    }
                                }
                                if (is_vac) continue;
                            }

                            // Add combined Debye-Waller thermal + static strain displacement
                            if (current_sigma > 0.0) {
                                atom_pos.x += norm_dist(tl_rng) * current_sigma;
                                atom_pos.y += norm_dist(tl_rng) * current_sigma;
                                atom_pos.z += norm_dist(tl_rng) * current_sigma;
                            }

                            Vector3D rel = atom_pos - p.pos;
                            double dx = rel.dot(p.dir);

                            // Must be strictly ahead of the particle
                            if (dx > 1e-1) {
                                Vector3D b_vec = rel - (p.dir * dx);
                                double b = b_vec.length();

                                if (b < p_max_search) {
                                    int8_t par = (bi < basis_parity.size()) ? basis_parity[bi] : 0;
                                    candidates.push_back({atom_pos, dx, b, b_vec, par});
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // 3. Inject off-lattice interstitials obstructing the channel into candidates (Direct Obstruction Dechanneling)
    if (active_registry != nullptr && active_registry->count_active_interstitials() > 0) {
        thread_local std::vector<Vector3D> sia_positions;
        sia_positions.clear();
        const double sia_t0 = 0.1;
        const double sia_t1 = 2.5 * a0;
        const double rx_s = p_max_search * std::sqrt(std::max(0.0, 1.0 - p.dir.x * p.dir.x));
        const double ry_s = p_max_search * std::sqrt(std::max(0.0, 1.0 - p.dir.y * p.dir.y));
        const double rz_s = p_max_search * std::sqrt(std::max(0.0, 1.0 - p.dir.z * p.dir.z));
        const Vector3D sia_min{
            p.pos.x + std::min(sia_t0 * p.dir.x, sia_t1 * p.dir.x) - rx_s,
            p.pos.y + std::min(sia_t0 * p.dir.y, sia_t1 * p.dir.y) - ry_s,
            p.pos.z + std::min(sia_t0 * p.dir.z, sia_t1 * p.dir.z) - rz_s
        };
        const Vector3D sia_max{
            p.pos.x + std::max(sia_t0 * p.dir.x, sia_t1 * p.dir.x) + rx_s,
            p.pos.y + std::max(sia_t0 * p.dir.y, sia_t1 * p.dir.y) + ry_s,
            p.pos.z + std::max(sia_t0 * p.dir.z, sia_t1 * p.dir.z) + rz_s
        };
        active_registry->query_interstitials_in_aabb(sia_min, sia_max, sia_positions);
        for (const auto& sia_pos : sia_positions) {
            Vector3D rel = sia_pos - p.pos;
            double dx = rel.dot(p.dir);
            if (dx > 1e-1 && dx <= 2.5 * a0) {
                Vector3D b_vec = rel - (p.dir * dx);
                double b = b_vec.length();
                if (b < p_max_search) {
                    candidates.push_back({sia_pos, dx, b, b_vec, 0});
                }
            }
        }
    }

    // Deep open channel step with no atom inside p_max_search
    if (candidates.empty()) {
        return {{a0, p_max_search, 0.0, p.pos + (p.dir * a0), true, 0}};
    }

    // Sort by axial flight distance dx (closest first)
    if (candidates.size() > 1) {
        std::sort(candidates.begin(), candidates.end(), [](const AtomSite& a, const AtomSite& b) {
            return a.dx < b.dx;
        });
    }

    // Local coordinate frame (u, v, w) of the incoming particle
    Vector3D u = p.dir;
    Vector3D v = (std::abs(u.x) > 0.9) ? Vector3D{0, 1, 0} : Vector3D{1, 0, 0};
    Vector3D w = u.cross(v).normalized();
    v = w.cross(u).normalized();

    // Collect all simultaneous collision partners within 0.05 A axial ring tolerance (MARLOWE algorithm)
    double min_dx = candidates[0].dx;
    std::vector<CollisionPartner> partners;
    for (const auto& site : candidates) {
        if (site.dx - min_dx <= 0.05) {
            double phi = std::atan2(site.b_vec.dot(w), site.b_vec.dot(v)) + M_PI;
            partners.push_back({min_dx, site.b, phi, site.pos, false, site.parity});
        } else {
            break;
        }
    }

    return partners;
}

std::tuple<double, double, double> CrystallineTarget::get_next_collision(const Particle& p, double mu, double hot_cross_section_factor) {
    auto partners = get_collision_partners(p, mu, hot_cross_section_factor);
    return {partners[0].dx, partners[0].b, partners[0].phi};
}



