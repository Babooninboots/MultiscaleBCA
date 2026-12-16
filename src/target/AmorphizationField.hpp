#pragma once

#include "../core/Vector3D.hpp"
#include "../core/SimulationConfig.hpp"
#include "PersistentDefectRegistry.hpp"
#include <cstdint>
#include <string>
#include <vector>

class SurfaceHeightField;

struct AmorphVoxel {
    double f_a{0.0};        // Local amorphous fraction [0.0, 1.0]
    double e_nuc_step{0.0}; // Nuclear energy density deposited during current cascade (eV / A^3)
    int32_t abs_V{0};       // Ingested bulk vacancies stored in amorphous network (host mass ledger)
    int32_t abs_I{0};       // Ingested bulk interstitials stored in amorphous network (abs_I - abs_V = "+1" excess)
    int32_t abs_He{0};      // Ingested helium atoms trapped in amorphous network (He species ledger)
    uint8_t touched{0};     // Scratch flag for O(cascade) touched-voxel updates
};

struct AmorphSweepResult {
    int64_t swept_voxels{0};
    int64_t swept_vacancies{0};
    int64_t swept_interstitials{0};
    int64_t swept_he_atoms{0};
    double removed_swelling_vol_A3{0.0};
};

class AmorphizationField {
public:
    AmorphizationField(
        double Lv_A,
        double Lw_A,
        double voxel_size_A,
        const Vector3D& u_axis_in = {1.0, 0.0, 0.0},
        const Vector3D& v_axis_in = {0.0, 1.0, 0.0},
        const Vector3D& w_axis_in = {0.0, 0.0, 1.0},
        int initial_iu_min = -8,
        int initial_iu_max = 64
    );

    // Coordinate & local-state queries
    double get_fraction(const Vector3D& pos) const;
    double get_fraction_trilinear(const Vector3D& pos) const;
    double get_surface_fraction(const Vector3D& pos, double surface_h_A) const;

    // Step A1: accumulate nuclear deposition energy during cascade tracking
    void deposit_nuclear_energy(const Vector3D& pos, double energy_eV);

    // Step A2: apply prompt heterogeneous amorphization + interfacial IBIEC and update swelling
    void apply_cascade_damage_and_ibiec(
        double T_K,
        const SimulationConfig& cfg,
        SurfaceHeightField* surf_field = nullptr
    );

    // Level-triggered ingestion: absorb ALL active registry defects inside voxels with f_a >= ingest_thresh
    int ingest_defects_in_amorphous_voxels(
        PersistentDefectRegistry& registry,
        double ingest_thresh = 0.85
    );

    // Step B: inter-cascade thermal recovery (graded 0.85 -> 1.60 eV semi-implicit) + interfacial SPER + EOR "+1" release
    void advance_thermal_recovery(
        double delta_t_s,
        double T_K,
        const SimulationConfig& cfg,
        PersistentDefectRegistry& registry,
        SurfaceHeightField* surf_field = nullptr,
        double current_dpa = 0.0
    );

    // Bidirectional surface-erosion sweep for voxels exposed above receding surface u_center < h(v, w)
    AmorphSweepResult sweep_voxels_above_surface(
        SurfaceHeightField& surf_field,
        PersistentDefectRegistry& registry,
        double omega_c_A3,
        const SimulationConfig& cfg
    );

    // Ingest a mobile/released helium atom into an amorphous voxel (returns true if voxel has f_a >= ingest_thresh)
    bool ingest_he_atom(const Vector3D& pos, int32_t count = 1, double ingest_thresh = 0.85);

    // Exact ledger & morphology accessors
    int64_t get_total_absorbed_vacancies() const { return total_abs_V; }
    int64_t get_total_absorbed_interstitials() const { return total_abs_I; }
    int64_t get_total_absorbed_he() const { return total_abs_He; }
    int64_t get_net_interstitial_excess() const { return total_abs_I - total_abs_V; }
    double get_total_swelling_vol_A3() const { return total_swelling_vol_A3; }
    double get_voxel_size_u_A() const { return du; }
    double get_voxel_volume_A3() const { return voxel_vol_A3; }
    int get_iu_min() const { return iu_min; }
    int get_iu_max() const { return iu_max; }

    double compute_mean_amorphous_thickness_A(double threshold = 0.85) const;
    double compute_max_fraction() const;
    void export_depth_profile(const std::string& filename, double threshold = 0.85) const;
    void export_3d_vtk_field(
        const std::string& filename,
        const SurfaceHeightField* surf_field = nullptr
    ) const;

private:
    double Lv, Lw;
    double du, dv, dw;
    double voxel_vol_A3;
    int Nv, Nw;
    int iu_min, iu_max; // Active depth slab indices [iu_min, iu_max)
    Vector3D u_axis, v_axis, w_axis;

    std::vector<AmorphVoxel> voxels;
    std::vector<size_t> touched_indices;

    int64_t total_abs_V{0};
    int64_t total_abs_I{0};
    int64_t total_abs_He{0};
    double total_swelling_vol_A3{0.0};

    static double wrap_periodic(double x, double period);
    static int wrap_index(int idx, int n);
    size_t flat_index(int iu, int iv, int iw) const;
    void pos_to_indices(const Vector3D& pos, int& iu, int& iv, int& iw) const;
    Vector3D indices_to_center_pos(int iu, int iv, int iw) const;
    void ensure_depth_index(int iu);
    bool has_crystalline_neighbor(int iu, int iv, int iw, double cryst_thresh) const;
};
