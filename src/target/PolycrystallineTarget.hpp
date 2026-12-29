#pragma once

#include "ITarget.hpp"
#include "CrystallineTarget.hpp"
#include "PolyCrystalTopology.hpp"
#include "GrainBoundaryStateRegistry.hpp"
#include "../core/SimulationConfig.hpp"
#include <memory>

class PolycrystallineTarget : public ITarget {
public:
    PolycrystallineTarget(
        int z, 
        double m, 
        double rho, 
        const SimulationConfig& config,
        const std::string& seed_file,
        const std::string& euler_file
    );

    void set_defect_registry(const PersistentDefectRegistry* reg) override;
    void set_amorphization_field(const AmorphizationField* af) override;
    void seed_thread_rng(uint32_t seed) override;

    std::tuple<double, double, double> get_next_collision(
        const Particle& p, 
        double mu, 
        double hot_cross_section_factor
    ) override;

    std::vector<CollisionPartner> get_collision_partners(
        const Particle& p, 
        double mu, 
        double hot_cross_section_factor
    ) override;

    // Direct accessors to internal geometry and state
    const PolyCrystalTopology& get_topology() const { return topology; }
    PolyCrystalTopology& get_topology() { return topology; }

    const GrainBoundaryStateRegistry& get_gb_registry() const { return gb_registry; }
    GrainBoundaryStateRegistry& get_gb_registry() { return gb_registry; }

    const CrystallineTarget* get_base_target() const { return base_target.get(); }
    CrystallineTarget* get_base_target() { return base_target.get(); }

    double get_d_NN() const { return d_NN; }

private:
    const SimulationConfig& config;
    std::unique_ptr<CrystallineTarget> base_target;
    PolyCrystalTopology topology;
    GrainBoundaryStateRegistry gb_registry;
    const AmorphizationField* active_amorph_field{nullptr};
    double d_NN{2.48}; // Nearest neighbor distance (A)
};
