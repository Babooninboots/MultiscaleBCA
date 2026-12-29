#pragma once

#include "ITarget.hpp"
#include <atomic>
#include <cstdint>
#include <random>

class AmorphousTarget : public ITarget {
public:
    double p_max; // maximum impact parameter

    AmorphousTarget(int z, double m, double rho);

    void set_rng_seed(uint32_t seed) override {
        custom_seed = seed;
        has_custom_seed = true;
        seed_epoch = global_seed_epoch_gen.fetch_add(1, std::memory_order_relaxed) + 1;
    }
    void seed_thread_rng(uint32_t seed) override;

    std::tuple<double, double, double> get_next_collision(const Particle& p, double mu, double hot_cross_section_factor) override;
    std::vector<CollisionPartner> get_collision_partners(const Particle& p, double mu, double hot_cross_section_factor) override;

private:
    inline static std::atomic<uint64_t> global_seed_epoch_gen{0};
    uint32_t custom_seed{0};
    bool has_custom_seed{false};
    uint64_t seed_epoch{0};
    std::mt19937 rng;
    std::uniform_real_distribution<double> uniform_dist;
};
