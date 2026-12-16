#include "CrystallineTarget.hpp"
#include "../core/MaterialDatabase.hpp"
#include <cmath>
#include <algorithm>
#include <atomic>

namespace {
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
}

std::vector<CollisionPartner> CrystallineTarget::get_collision_partners(const Particle& p, double mu, double hot_cross_section_factor) {
    static std::atomic<unsigned int> thread_counter{0};
    thread_local std::mt19937 tl_rng(42u + thread_counter.fetch_add(1) * 1337u);
    thread_local uint64_t tl_seed_epoch = 0;
    if (has_custom_seed && tl_seed_epoch != seed_epoch) {
        tl_rng.seed(custom_seed * 2654435761u + thread_counter.fetch_add(1) * 1337u + 42u);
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

    std::vector<AtomSite> candidates;
    candidates.reserve(32);

    // 2. Search local 5x5x5 block of unit cells
    const double vac_match_tol = (crystal_structure == "Diamond") ? (0.45 * d_nn_A) : (0.45 * a0);
    int search_radius = 2;
    for (int ix = cx - search_radius; ix <= cx + search_radius; ++ix) {
        for (int iy = cy - search_radius; iy <= cy + search_radius; ++iy) {
            for (int iz = cz - search_radius; iz <= cz + search_radius; ++iz) {
                Vector3D cell_origin(ix * cell_ax, iy * cell_ay, iz * cell_az);
                for (size_t bi = 0; bi < unit_basis.size(); ++bi) {
                    Vector3D atom_pos = cell_origin + unit_basis[bi];

                    // Damage-aware vacancy check: skip lattice site if occupied by an active vacancy
                    if (active_registry != nullptr && active_registry->has_vacancy_at(atom_pos, vac_match_tol)) {
                        continue;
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

    // 3. Inject off-lattice interstitials obstructing the channel into candidates (Direct Obstruction Dechanneling)
    if (active_registry != nullptr) {
        std::vector<Vector3D> sia_positions;
        active_registry->query_interstitials_in_box(p.pos, 2.0 * a0, sia_positions);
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
    std::sort(candidates.begin(), candidates.end(), [](const AtomSite& a, const AtomSite& b) {
        return a.dx < b.dx;
    });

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



