#pragma once

#include "../core/Particle.hpp"
#include "../core/SimulationConfig.hpp"
#include "../target/ITarget.hpp"
#include "ThermalSpikeGrid.hpp"
#include "SurfaceHeightField.hpp"
#include "../target/PersistentDefectRegistry.hpp"
#include "../target/AmorphizationField.hpp"
#include "BoundaryManager.hpp"
#include <vector>
#include <sstream>
#include <memory>

struct CascadeSurfaceRecord {
    bool primary_backscattered{false};
    Vector3D primary_stop_pos{0.0, 0.0, 0.0};
    double primary_depth_A{0.0};
    double primary_final_E{0.0};
    int num_backscattered{0};
    int num_sputtered{0};
    int num_ballistic_displacements{0};
    std::vector<Vector3D> sputter_vac_positions;
    std::vector<Vector3D> sputter_exit_positions;
};

class CascadeEngine {
public:
    CascadeEngine(const SimulationConfig& config, ITarget* target);

    // Run the full simulation for multiple incident ions (single-event mode)
    // Returns a list of final depths of the primary ions
    std::vector<double> run();

    // Run sequential high-dose cumulative irradiation with cross-event overlap
    void run_cumulative(PersistentDefectRegistry& registry, SurfaceStatistics* out_surface_stats = nullptr);

private:
    SimulationConfig config;
    ITarget* target;

    void simulate_cascade(
        int ion_index,
        Particle primary,
        std::vector<double>& primary_depths,
        std::stringstream& traj_ss,
        ThermalSpikeGrid& grid,
        int& gridless_subcascades,
        CascadeSurfaceRecord* surface_rec = nullptr,
        const SurfaceHeightField* surf_field = nullptr,
        AmorphizationField* amorph_field = nullptr,
        const BoundaryManager* bnd_mgr = nullptr
    );
};

