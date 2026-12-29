#include "AmorphousTarget.hpp"
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
    std::mt19937& amorph_tl_rng() {
        unsigned int tid = 0u;
#ifdef _OPENMP
        tid = static_cast<unsigned int>(omp_get_thread_num());
#endif
        thread_local std::mt19937 tl_rng(42u + tid * 1337u);
        return tl_rng;
    }

    uint64_t& amorph_tl_seed_epoch() {
        thread_local uint64_t tl_seed_epoch = 0;
        return tl_seed_epoch;
    }
}

AmorphousTarget::AmorphousTarget(int z, double m, double rho) 
    : rng(42), uniform_dist(0.0, 1.0) {
    this->Z = z;
    this->M = m;
    this->density_g_cm3 = rho;
    this->atomic_density_A3 = rho / (M * 1.660539);
    p_max = std::sqrt( std::pow(this->atomic_density_A3, -2.0/3.0) / M_PI );
}

void AmorphousTarget::seed_thread_rng(uint32_t seed) {
    amorph_tl_rng().seed(seed);
    amorph_tl_seed_epoch() = seed_epoch;
}

std::tuple<double, double, double> AmorphousTarget::get_next_collision(const Particle& p, double mu, double hot_cross_section_factor) {
    auto& tl_rng = amorph_tl_rng();
    auto& tl_seed_epoch = amorph_tl_seed_epoch();
    if (has_custom_seed && tl_seed_epoch != seed_epoch) {
        unsigned int tid = 0u;
#ifdef _OPENMP
        tid = static_cast<unsigned int>(omp_get_thread_num());
#endif
        tl_rng.seed(custom_seed * 2654435761u + tid * 1337u + 42u);
        tl_seed_epoch = seed_epoch;
    }
    std::uniform_real_distribution<double> dist(0.0, 1.0);

    double R1 = dist(tl_rng);
    while (R1 <= 0.0) R1 = dist(tl_rng);
    
    double current_p_max = p_max;
    if (p.E < mu) {
        current_p_max = p_max * std::sqrt(hot_cross_section_factor);
    }
    
    double lambda = 1.0 / (M_PI * current_p_max * current_p_max * atomic_density_A3);
    double dx = -lambda * std::log(R1);
    
    double R2 = dist(tl_rng);
    double b = current_p_max * std::sqrt(R2);
    
    double R3 = dist(tl_rng);
    double phi = 2.0 * M_PI * R3;
    
    return {dx, b, phi};
}

std::vector<CollisionPartner> AmorphousTarget::get_collision_partners(const Particle& p, double mu, double hot_cross_section_factor) {
    auto [dx, b, phi] = get_next_collision(p, mu, hot_cross_section_factor);
    Vector3D u = p.dir;
    Vector3D v = (std::abs(u.x) > 0.9) ? Vector3D{0, 1, 0} : Vector3D{1, 0, 0};
    Vector3D w = u.cross(v).normalized();
    v = w.cross(u).normalized();
    // Struck atom lies at azimuth phi + pi opposite to projectile scattering azimuth phi
    Vector3D b_vec = v * (b * std::cos(phi + M_PI)) + w * (b * std::sin(phi + M_PI));
    Vector3D atom_pos = p.pos + (p.dir * dx) + b_vec;
    return {{dx, b, phi, atom_pos, false}};
}
