#pragma once

#include "../core/Vector3D.hpp"
#include "../core/SimulationConfig.hpp"
#include "../core/MaterialDatabase.hpp"
#include "../target/PersistentDefectRegistry.hpp"
#include "BoundaryManager.hpp"
#include <vector>

class CrossEventOverlapEngine {
public:
    CrossEventOverlapEngine(const SimulationConfig& config, const MaterialProperties& props, const BoundaryManager& boundary);

    // Evaluate Byggmästar defect reduction factor eta in [0.0, 1.0]
    // for a subcascade of radius r_c at distance r from cluster of radius r_d
    double compute_byggmastar_efficiency(double r, double r_c, double r_d) const;

    // Scan subcascades against persistent target registry, apply dissolution/shrinkage
    // Returns net suppression factor for new defect generation
    double process_subcascade_overlap(
        const Vector3D& sub_center, 
        double sub_energy, 
        double sub_rc, 
        PersistentDefectRegistry& registry
    );

    // Ballistic SIA trapping into pre-existing interstitial clusters
    // Returns cluster_id if trapped, or -1 if untrapped
    int32_t check_ballistic_trapping(const Vector3D& sia_pos, PersistentDefectRegistry& registry);

private:
    SimulationConfig config;
    MaterialProperties props;
    const BoundaryManager& boundary;

    double calc_sphere_intersection_volume(double r1, double r2, double d) const;
};
