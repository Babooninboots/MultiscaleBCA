#pragma once

#include "../core/Vector3D.hpp"
#include "../core/SimulationConfig.hpp"
#include "../core/MaterialDatabase.hpp"
#include "../target/PersistentDefectRegistry.hpp"
#include "BoundaryManager.hpp"
#include <cstdint>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

class SurfaceHeightField;
class AmorphizationField;
class PolyCrystalTopology;
class GrainBoundaryStateRegistry;

struct HeliumEoSResult {
    double R_A{0.0};
    double V_cav_A3{0.0};
    double rho_he_A3{0.0};
    double y_raw{0.0};
    double Z_CS{1.0};
    double P_eV_A3{0.0};
    double P_GPa{0.0};
    double mu_ex_eV{0.0};
    double E_bind_0_eV{1.05};
    double E_eff_detrap_eV{1.67};
    double K_emit_He_s{0.0};
};

struct LenticularGeometry {
    double R_eq_A{0.0};
    double R_curv_A{0.0};
    double a_gb_A{0.0};
    double c_gb_A{0.0};
    double psi_rad{1.5707963267948966};
    double f_v{1.0};
    double aspect_c_over_a{1.0};
};

struct MobileHeAtom {
    Vector3D pos{0.0, 0.0, 0.0};
    bool active{true};
};

struct InterstitialHeCluster {
    int32_t id{0};
    Vector3D pos{0.0, 0.0, 0.0};
    int32_t m_he{2};
    bool active{true};
};

struct HeTDSPoint {
    double time_s{0.0};
    double temp_K{300.0};
    int64_t he_outgassed_cumul{0};
    double outgas_rate_s{0.0};
    int64_t he_in_bubbles{0};
    int64_t he_mobile{0};
    int64_t he_in_amorph{0};
    int32_t num_bubbles{0};
    int32_t num_empty_cavities{0};
    double mean_radius_A{0.0};
    double mean_pressure_GPa{0.0};
};

class HeliumKineticsManager {
public:
    static constexpr double EV_A3_TO_GPA = 160.2176634;
    static constexpr double GPA_TO_EV_A3 = 1.0 / 160.2176634;

    HeliumKineticsManager(
        const SimulationConfig& cfg,
        const MaterialProperties& target_props,
        const BoundaryManager& boundary_mgr,
        uint32_t rng_seed = 424242u
    );

    // Exact Carnahan-Starling soft-sphere He EoS + diffusion-limited detailed-balance He emission rate
    static HeliumEoSResult compute_he_eos(
        int n_vac,
        int m_he,
        double T_K,
        double omega_A3,
        double he_esol_eV = 0.48,
        double he_em_eV = 1.26,
        double he_d0_A2_s = 1.1e15,
        double he_curv_eV = 0.0,
        double he_s0_ostwald = 2.0e-4
    );

    static double get_D_he_A2_s(double T_K, const HeliumMaterialParams& hp);
    static double get_D_he_A2_s(double T_K, const SimulationConfig& cfg, const MaterialProperties& props);
    static LenticularGeometry compute_lenticular_geometry(double V_cav_A3, double gamma_gb_over_gamma_s);

    void set_beam_active(bool active);
    const HeliumMaterialParams& get_he_params() const { return he_params; }

    // Ballistic accounting hooks
    void record_backscattered_he(int64_t count = 1);
    void inject_implanted_he(
        const Vector3D& pos,
        AmorphizationField* amorph_field = nullptr
    );
    void record_surface_swept_he(int64_t count);

    // Drain any He released by cluster dissolution / SPER back into mobile He pool or outgassed ledger
    void sync_released_he(
        PersistentDefectRegistry& registry,
        AmorphizationField* amorph_field = nullptr
    );

    // Full coupled step with strict physical operator ordering:
    //   Step H-A: Athermal shallow Cap Rupture + overpressure Loop Punching (BEFORE thermal detrapping!)
    //   Step H-B: Exact detailed-balance He thermal detrapping + mobile He reaction-diffusion & 1D Green outgassing
    //   Step H-C: Bubble coalescence + pressure cache refresh + exact elastic uplift writeback
    int64_t advance_helium_kinetics(
        PersistentDefectRegistry& registry,
        double delta_t_s,
        double T_K,
        double active_depth_A,
        AmorphizationField* amorph_field = nullptr,
        SurfaceHeightField* surf_field = nullptr,
        const PolyCrystalTopology* poly_topo = nullptr,
        GrainBoundaryStateRegistry* gb_reg = nullptr
    );

    // Step H-A standalone entrypoints (also directly unit-testable)
    int run_shallow_cap_rupture(
        PersistentDefectRegistry& registry,
        double T_K,
        SurfaceHeightField* surf_field = nullptr
    );
    int run_bubble_loop_punching(
        PersistentDefectRegistry& registry,
        double T_K,
        SurfaceHeightField* surf_field = nullptr,
        const PolyCrystalTopology* poly_topo = nullptr,
        GrainBoundaryStateRegistry* gb_reg = nullptr
    );
    int run_bubble_coalescence(PersistentDefectRegistry& registry);
    int run_trap_mutation_step(
        PersistentDefectRegistry& registry,
        double T_K,
        SurfaceHeightField* surf_field = nullptr,
        const PolyCrystalTopology* poly_topo = nullptr,
        GrainBoundaryStateRegistry* gb_reg = nullptr
    );
    int run_gb_he_segregation_kinetics(
        PersistentDefectRegistry& registry,
        double delta_t_s,
        double T_K,
        SurfaceHeightField* surf_field,
        const PolyCrystalTopology* poly_topo,
        GrainBoundaryStateRegistry* gb_reg
    );
    int feed_gb_bubbles_from_patches(
        PersistentDefectRegistry& registry,
        double T_K,
        GrainBoundaryStateRegistry* gb_reg
    );
    void sync_after_gb_rebake(
        PersistentDefectRegistry& registry,
        const PolyCrystalTopology* poly_topo,
        GrainBoundaryStateRegistry* gb_reg
    );
    double compute_gb_bubble_coverage_fraction(
        const PersistentDefectRegistry& registry,
        const PolyCrystalTopology* poly_topo,
        const GrainBoundaryStateRegistry* gb_reg
    ) const;
    void refresh_pressures_and_elastic_swelling(
        PersistentDefectRegistry& registry,
        double T_K,
        SurfaceHeightField* surf_field = nullptr
    );

    // TDS trajectory recording (during post-implantation annealing)
    void record_tds_snapshot(
        double elapsed_time_s,
        double T_K,
        double step_dt_s,
        int64_t step_outgassed,
        const PersistentDefectRegistry& registry,
        const AmorphizationField* amorph_field = nullptr
    );

    // Exact Helium Species Conservation Audit:
    //   He_mobile + He_int_clusters + He_in_bubbles + He_in_GB + He_in_am + He_outgassed + He_backscattered == N_He_ions
    bool assert_helium_conservation(
        const PersistentDefectRegistry& registry,
        const AmorphizationField* amorph_field = nullptr
    ) const;

    // Accessors
    int64_t count_mobile_he() const;
    int64_t count_int_cluster_he() const;
    int32_t count_active_int_clusters() const;
    int64_t get_total_he_ions() const { return total_he_ions; }
    int64_t get_outgassed_surface() const { return he_outgassed_surface; }
    int64_t get_in_gb() const { return he_in_gb; }
    int64_t get_backscattered() const { return he_backscattered; }
    int64_t get_total_loop_punch_events() const { return total_loop_punch_events; }
    int64_t get_total_punched_sias() const { return total_punched_sias; }
    int64_t get_total_surface_escaped_punched_sias() const { return total_surface_escaped_punched_sias; }
    int64_t get_total_gb_core_punched_sias() const { return total_gb_core_punched_sias; }
    int64_t get_total_gb_vac_fed() const { return total_gb_vac_fed; }
    int64_t get_total_burst_bubbles() const { return total_burst_bubbles; }
    int64_t get_total_trap_mutation_events() const { return total_trap_mutation_events; }
    int64_t get_total_dimer_nucleations() const { return total_dimer_nucleations; }
    double get_total_bubble_elastic_swelling_A3() const { return total_bubble_el_vol_A3; }
    const std::vector<HeTDSPoint>& get_tds_history() const { return tds_history; }

    // Diagnostic exporters
    void export_bubble_table(
        const std::string& filename,
        const PersistentDefectRegistry& registry,
        double T_K,
        const PolyCrystalTopology* poly_topo = nullptr,
        const GrainBoundaryStateRegistry* gb_reg = nullptr
    ) const;
    void export_he_depth_profile(
        const std::string& filename,
        const PersistentDefectRegistry& registry,
        const AmorphizationField* amorph_field,
        double bin_size_A = 10.0
    ) const;
    void export_tds_curve(const std::string& filename) const;

private:
    const SimulationConfig& config;
    MaterialProperties props;
    HeliumMaterialParams he_params;
    const BoundaryManager& boundary;
    std::mt19937 rng;

    std::vector<MobileHeAtom> mobile_he;
    std::vector<InterstitialHeCluster> int_he_clusters;
    int32_t next_int_cluster_id{1};
    bool beam_active_for_he{true};
    static constexpr double DIMER_BIN_WIDTH_A = 10.0;
    std::unordered_map<int, double> dimer_hazard_by_bin;
    std::unordered_map<int, Vector3D> unsettled_pair_slot_by_bin;
    double running_imp_depth_sum_A{0.0};
    int64_t imp_depth_samples{0};

    struct BubbleElasticEntry {
        double vol_A3{0.0};
        Vector3D pos_A{0.0, 0.0, 0.0};
    };
    std::unordered_map<int32_t, BubbleElasticEntry> bubble_el_vol_A3; // Per-bubble elastic uplift and last known centroid for exact delta writeback

    int64_t total_he_ions{0};
    int64_t he_outgassed_surface{0};
    int64_t he_in_gb{0};
    int64_t he_backscattered{0};
    int64_t total_loop_punch_events{0};
    int64_t total_punched_sias{0};
    int64_t total_surface_escaped_punched_sias{0};
    int64_t total_gb_core_punched_sias{0};
    int64_t total_gb_vac_fed{0};
    int64_t total_burst_bubbles{0};
    int64_t total_trap_mutation_events{0};
    int64_t total_dimer_nucleations{0};
    double total_bubble_el_vol_A3{0.0};

    std::vector<HeTDSPoint> tds_history;

    void anchor_gb_bubble_metadata(
        PersistentCluster& c,
        uint32_t patch_id,
        int32_t grain_i,
        int32_t grain_j,
        const Vector3D& gb_normal,
        double omega_A3,
        const GrainBoundaryStateRegistry* gb_reg
    ) const;
    void refresh_cluster_lenticular_dims(PersistentCluster& c, double omega_A3) const;
    void flush_unsettled_pair_slots_to_mobile();
    void sweep_he_above_surface(SurfaceHeightField* surf_field);
    int32_t stochastic_round(double expected);
    void rebuild_bubble_elastic_dome(
        const PersistentDefectRegistry& registry,
        SurfaceHeightField* surf_field
    );
};
