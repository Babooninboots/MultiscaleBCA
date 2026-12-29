#pragma once

#include "../core/Vector3D.hpp"
#include "../core/SimulationConfig.hpp"
#include "PersistentDefectRegistry.hpp"
#include <array>
#include <cstdint>
#include <deque>
#include <string>
#include <vector>

class SurfaceHeightField;

struct AmorphLedgerEntry {
    int32_t abs_V{0};       // Ingested bulk vacancies stored in amorphous network (host mass ledger)
    int32_t abs_I{0};       // Ingested bulk interstitials stored in amorphous network (abs_I - abs_V = "+1" excess)
    int32_t abs_He{0};      // Ingested helium atoms trapped in amorphous network (He species ledger)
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

    // Step B: inter-cascade thermal recovery (Arrhenius-clock lazy LUT + rate buckets) + interfacial SPER + EOR "+1" release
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
    struct VoxelCoord {
        int32_t iu{0};
        int32_t rem{0};
    };

    struct LayerSlab {
        bool allocated{false};
        int32_t active_count{0};
        int32_t hi_count{0};       // Count of voxels with f_a >= 0.50 (fast SPER layer filter)
        int32_t sat_count{0};      // Count of voxels with f_a >= 1.0 - 1e-12 (fast interior full-layer skip)
        int32_t ledger_count{0};   // Count of voxels with non-zero (abs_V, abs_I, abs_He)
        int32_t touched_count{0};  // Count of voxels touched in current cascade

        std::vector<double> f_a;            // Stored exact value (0 / >= f_full) or anchor for partial voxels
        std::vector<double> swelled_fa;     // Committed f_a reflected in total_swelling_vol_A3 & SurfaceHeightField
        std::vector<double> tau_dead;       // Exact Arrhenius extinction clock: current_tau + L_beta(f_a)
        std::vector<double> e_nuc_step;     // Per-cascade nuclear energy density (eV / A^3)
        std::vector<uint8_t> touched;       // Current-cascade scratch flag
        std::vector<uint8_t> in_receding;   // Membership flag in receding_ledger_coords
        std::vector<int8_t> bucket;         // -1 = not in partial bucket, 0..4 = partial rate bucket
        std::vector<uint32_t> bucket_pos;   // O(1) swap-remove index inside partial_buckets[bucket]
        std::vector<AmorphLedgerEntry> ledger; // Lazily allocated only when ledger_count > 0
    };

    static constexpr int N_BUCKETS = 5;    // 0: fast, 1: med, 2: slow, 3: ultra-slow, 4: frozen (gamma == 0)
    static constexpr int N_LUT = 1024;
    static constexpr double F_CUT_ZERO = 1.0e-6;

    double Lv, Lw;
    double half_Lv, half_Lw;
    double du, dv, dw;
    double inv_du, inv_dv, inv_dw;
    double voxel_vol_A3, inv_voxel_vol_A3;
    int Nv, Nw;
    size_t slice_sz;
    int iu_min, iu_max; // Active depth slab indices [iu_min, iu_max)
    Vector3D u_axis, v_axis, w_axis;
    bool is_canonical_xyz{false};

    std::deque<LayerSlab> slabs;
    std::vector<int32_t> col_min_iu;
    int32_t global_min_iu{INT32_MAX};

    std::vector<VoxelCoord> touched_coords;
    std::vector<VoxelCoord> newly_amorphized_coords;
    std::vector<VoxelCoord> receding_ledger_coords;
    std::array<std::vector<VoxelCoord>, N_BUCKETS> partial_buckets;
    std::array<double, N_BUCKETS> last_flush_tau{};
    std::array<double, N_BUCKETS> max_g_bucket{};

    // Constant-temperature epoch Arrhenius-clock LUT state
    bool lut_valid{false};
    double lut_T_K{-1.0};
    double lut_f_full{0.85};
    double lut_e_min{0.85};
    double lut_e_pkt{1.60};
    double lut_p_rec{1.5};
    double lut_nu_rec{1.0e13};
    double lut_gamma_max{0.0};
    double lut_beta{0.0};
    double lut_f_frozen{0.85};
    double lut_y_min{0.0};
    double lut_y_max{1.0};
    double lut_dy{1.0};
    double lut_inv_dy{1.0};
    double current_tau{0.0};
    std::array<double, N_LUT + 1> L_tab{};
    std::array<double, N_LUT> r_tab{};
    std::array<double, N_LUT> inv_r_tab{};
    std::array<double, N_LUT> one_minus_exp_tab{};

    // Scratch buffers for batched column swelling writeback (reused across calls)
    mutable std::vector<double> col_dV_scratch;
    mutable std::vector<uint8_t> col_dirty_scratch;
    mutable std::vector<int> dirty_cols_scratch;

    const PersistentDefectRegistry* last_ingested_registry{nullptr};
    double last_ingest_thresh{-1.0};

    int64_t total_abs_V{0};
    int64_t total_abs_I{0};
    int64_t total_abs_He{0};
    double total_swelling_vol_A3{0.0};
    double cached_thick_thresh{0.85};
    int64_t cached_thick_count{0};

    // Storage & indexing helpers
    void ensure_depth_index(int iu);
    void ensure_slab_allocated(LayerSlab& slab);
    void ensure_ledger_allocated(LayerSlab& slab);
    void reclaim_empty_top_slabs();
    static bool has_ledger(const LayerSlab& slab, int32_t rem);
    static bool is_voxel_active(const LayerSlab& slab, int32_t rem);
    void note_column_active(int32_t iu, int32_t rem);

    // Unified voxel state & bucket management
    void remove_from_partial_bucket(LayerSlab& slab, int32_t rem);
    void insert_into_partial_bucket(int32_t iu, int32_t rem, int8_t b, double tau_dead_val);
    int8_t classify_bucket(double f_a) const;
    void update_voxel_fa_state(int32_t iu, int32_t rem, double f_new);
    void add_ledger_entry(int32_t iu, int32_t rem, int32_t dV, int32_t dI, int32_t dHe);
    void release_voxel_ledger(
        int32_t iu,
        int32_t rem,
        PersistentDefectRegistry& registry,
        SurfaceHeightField* surf_field,
        double current_dpa
    );
    void queue_receding_ledger(int32_t iu, int32_t rem);
    void clear_voxel_completely(int32_t iu, int32_t rem);
    void commit_swelling_delta(
        LayerSlab& slab,
        int32_t rem,
        double f_target,
        double eps_am,
        SurfaceHeightField* surf_field,
        bool force_flush_zero = false
    );
    void flush_dirty_columns(SurfaceHeightField* surf_field, double sigma_A);

    // Arrhenius-clock LUT helpers
    double eval_L_from_fa(double f_a) const;
    double eval_fa_from_L(double L_rem) const;
    double eval_live_fa(const LayerSlab& slab, int32_t rem) const;
    void build_lut(double T_K, double f_full, double e_min, double e_pkt, double p_rec, double nu_rec);
    void ensure_lut_for_params(
        double T_K,
        const SimulationConfig& cfg,
        PersistentDefectRegistry& registry,
        SurfaceHeightField* surf_field,
        double current_dpa
    );
    void flush_partial_bucket(
        int b,
        double eps_am,
        double f_rel,
        PersistentDefectRegistry& registry,
        SurfaceHeightField* surf_field,
        double current_dpa
    );
    void flush_all_partial_buckets(
        double eps_am,
        double f_rel,
        PersistentDefectRegistry& registry,
        SurfaceHeightField* surf_field,
        double current_dpa
    );
    void rebase_clock_if_needed();

    // Coordinate helpers
    static double wrap_periodic(double x, double period);
    static int wrap_index(int idx, int n);
    void pos_to_indices(const Vector3D& pos, int& iu, int& iv, int& iw) const;
    Vector3D indices_to_center_pos(int iu, int iv, int iw) const;
    bool has_crystalline_neighbor(int iu, int iv, int iw, double cryst_thresh) const;
};
