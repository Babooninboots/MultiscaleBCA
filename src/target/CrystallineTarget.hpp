#pragma once

#include "ITarget.hpp"
#include "PersistentDefectRegistry.hpp"
#include "AmorphizationField.hpp"
#include <atomic>
#include <cstdint>
#include <random>
#include <vector>
#include <string>

class CrystallineTarget : public ITarget {
public:
    double a0; // Lattice parameter (A)
    double cell_ax, cell_ay, cell_az; // Periodic unit cell dimensions (A)
    std::string crystal_structure;
    std::vector<Vector3D> unit_basis; // Basis atom offsets within the unit cell (A)
    std::vector<int8_t> basis_parity; // Sublattice parity (+1 Diamond A, -1 Diamond B, 0 other)
    Vector3D basis_min{0.0, 0.0, 0.0};
    Vector3D basis_max{0.0, 0.0, 0.0};
    Vector3D basis_center{0.0, 0.0, 0.0};
    double cell_half_diag{0.0};
    double d_nn_A{2.48};              // Nearest-neighbor bond spacing (A)
    double temperature_K;
    double thermal_sigma; // 1D Debye-Waller RMS displacement u_1 (A)
    double p_max_search; // Maximum impact parameter to consider a collision
    const PersistentDefectRegistry* active_registry{nullptr};
    const AmorphizationField* active_amorph_field{nullptr};

    CrystallineTarget(int z, double m, double rho, double temp_K, double a0);

    void set_rng_seed(uint32_t seed) override {
        custom_seed = seed;
        has_custom_seed = true;
        seed_epoch = global_seed_epoch_gen.fetch_add(1, std::memory_order_relaxed) + 1;
    }
    void seed_thread_rng(uint32_t seed) override;
    void set_defect_registry(const PersistentDefectRegistry* reg) override { active_registry = reg; }
    void set_amorphization_field(const AmorphizationField* af) override { active_amorph_field = af; }
    std::tuple<double, double, double> get_next_collision(const Particle& p, double mu, double hot_cross_section_factor) override;
    std::vector<CollisionPartner> get_collision_partners(const Particle& p, double mu, double hot_cross_section_factor) override;

private:
    inline static std::atomic<uint64_t> global_seed_epoch_gen{0};
    uint32_t custom_seed{0};
    bool has_custom_seed{false};
    uint64_t seed_epoch{0};
    std::mt19937 rng;
    std::normal_distribution<double> normal_dist;
    std::uniform_real_distribution<double> uniform_dist;

    struct AtomSite {
        Vector3D pos;
        double dx;
        double b;
        Vector3D b_vec;
        int8_t parity{0};
    };
};
