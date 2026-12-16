#include "AmorphousTarget.hpp"
#include <cmath>
#include <atomic>

AmorphousTarget::AmorphousTarget(int z, double m, double rho) 
    : rng(42), uniform_dist(0.0, 1.0) {
    this->Z = z;
    this->M = m;
    this->density_g_cm3 = rho;
    this->atomic_density_A3 = rho / (M * 1.660539);
    p_max = std::sqrt( std::pow(this->atomic_density_A3, -2.0/3.0) / M_PI );
}

std::tuple<double, double, double> AmorphousTarget::get_next_collision(const Particle& p, double mu, double hot_cross_section_factor) {
    static std::atomic<unsigned int> thread_counter{0};
    thread_local std::mt19937 tl_rng(42u + thread_counter.fetch_add(1) * 1337u);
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
