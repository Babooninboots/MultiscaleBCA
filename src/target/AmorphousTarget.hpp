#pragma once

#include "ITarget.hpp"
#include <random>

class AmorphousTarget : public ITarget {
public:
    double p_max; // maximum impact parameter

    AmorphousTarget(int z, double m, double rho);

    std::tuple<double, double, double> get_next_collision(const Particle& p, double mu, double hot_cross_section_factor) override;
    std::vector<CollisionPartner> get_collision_partners(const Particle& p, double mu, double hot_cross_section_factor) override;

private:
    std::mt19937 rng;
    std::uniform_real_distribution<double> uniform_dist;
};
