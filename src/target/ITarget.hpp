#pragma once

#include <cstdint>
#include <tuple>
#include <vector>
#include "../core/Particle.hpp"

class PersistentDefectRegistry;
class AmorphizationField;

struct CollisionPartner {
    double dx;
    double b;
    double phi;
    Vector3D atom_pos;
    bool is_empty_step{false};
    int8_t sublattice_parity{0}; // +1 (Diamond A), -1 (Diamond B), 0 (non-Diamond / amorphous)
};

class ITarget {
public:
    int Z;
    double M;
    double density_g_cm3;
    double atomic_density_A3;

    virtual ~ITarget() = default;
    virtual void set_rng_seed(uint32_t /*seed*/) {}
    virtual void seed_thread_rng(uint32_t /*seed*/) {}
    virtual void set_defect_registry(const PersistentDefectRegistry* /*reg*/) {}
    virtual void set_amorphization_field(const AmorphizationField* /*af*/) {}
    virtual std::tuple<double, double, double> get_next_collision(const Particle& p, double mu, double hot_cross_section_factor) = 0;

    virtual std::vector<CollisionPartner> get_collision_partners(const Particle& p, double mu, double hot_cross_section_factor) {
        auto [dx, b, phi] = get_next_collision(p, mu, hot_cross_section_factor);
        Vector3D flight_pos = p.pos + (p.dir * dx);
        return {{dx, b, phi, flight_pos, false, 0}};
    }
};
