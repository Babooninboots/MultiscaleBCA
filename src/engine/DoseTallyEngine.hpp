#pragma once

#include "../core/Vector3D.hpp"
#include "../core/SimulationConfig.hpp"
#include "../core/MaterialDatabase.hpp"
#include "../target/PersistentDefectRegistry.hpp"
#include <string>
#include <vector>
#include <map>

struct SummaryMetrics {
    int total_vacancies{0};
    int total_interstitials{0};
    int net_frenkel_pairs{0};
    int vac_clusters{0};
    int int_clusters{0};
    int max_vac_cluster{0};
    int max_int_cluster{0};
    double frac_vac_clustered{0.0};
    double frac_int_clustered{0.0};
    double atomic_defect_concentration{0.0}; // c_F
    double delta_rho_uohm_cm{0.0}; // Electrical resistivity increment
};

class DoseTallyEngine {
public:
    DoseTallyEngine(const SimulationConfig& config, const MaterialProperties& props);

    // 1D Depth-slab dpa profile along depth axis +X / u_axis (Planar emission)
    void compute_planar_dpa_profile(
        const PersistentDefectRegistry& registry, 
        double bin_size_A, 
        double plane_area_A2, 
        const std::string& filename = "cumulative_planar_dpa.txt"
    ) const;

    // Concentric hemispherical shells dpa profile in x >= 0 half-space (Point emission)
    void compute_hemispherical_dpa_profile(
        const PersistentDefectRegistry& registry, 
        double bin_size_A, 
        const Vector3D& center = {0,0,0}, 
        const std::string& filename = "cumulative_radial_dpa.txt"
    ) const;

    // 2D Cylindrical ring map (r_perp in Y-Z plane, depth x along +X / u_axis)
    void compute_cylindrical_dpa_map(
        const PersistentDefectRegistry& registry, 
        double dr_A, 
        double dx_A, 
        const std::string& filename = "cumulative_cylindrical_dpa.txt"
    ) const;

    // Summary statistics and cluster spectra
    SummaryMetrics compute_summary_metrics(
        const PersistentDefectRegistry& registry, 
        double control_volume_A3
    ) const;

    void export_cluster_spectrum(
        const PersistentDefectRegistry& registry, 
        const std::string& filename = "cumulative_cluster_spectrum.txt"
    ) const;

private:
    SimulationConfig config;
    MaterialProperties props;
    Vector3D u_axis{1.0, 0.0, 0.0}; // Depth axis pointing into target (+X by default)
    Vector3D v_axis{0.0, 1.0, 0.0}; // Lateral surface axis 1 (Y by default)
    Vector3D w_axis{0.0, 0.0, 1.0}; // Lateral surface axis 2 (Z by default)
};
