#pragma once

#include "../core/Vector3D.hpp"
#include "../core/EdTensor.hpp"
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <random>

struct GBPatchState {
    uint32_t patch_id{0xFFFFFFFFu};
    int grain_i{0};
    int grain_j{0};
    Vector3D centroid{0.0, 0.0, 0.0};
    double area_A2{1.0};
    int N_I_abs{0};
    int N_V_abs{0};
    int32_t he_atoms_seg{0};   // Segregated unclustered He atoms residing on this GB patch (Phase M3)
    uint8_t csl_sigma{1};      // 1 = General, 3 = Sigma3 Twin, 11 = Sigma11 Cusp
    double s_gb_nm2{6.50};     // Intrinsic thermodynamic scaling parameter (nm^-2)
    double s_gb_A2{0.0650};    // Intrinsic thermodynamic scaling parameter (A^-2)

    double get_rho_excess() const {
        if (area_A2 <= 1e-6) return 0.0;
        return static_cast<double>(N_I_abs - N_V_abs) / area_A2;
    }

    double get_sink_efficiency(double rho_sat = 0.10) const {
        if (rho_sat <= 1e-6) return 0.0;
        double rho = std::abs(get_rho_excess());
        double ratio = rho / rho_sat;
        return std::max(0.0, 1.0 - ratio * ratio);
    }

    // Species-signed sink efficiency: opposite-sign excess self-heals inside the GB (eta = 1.0)
    double get_sink_efficiency_for_species(bool is_interstitial, double rho_sat = 0.10) const {
        if (rho_sat <= 1e-6) return 0.0;
        double rho = get_rho_excess(); // >0 if SIA-rich, <0 if V-rich
        if (is_interstitial) {
            if (rho <= 0.0) return 1.0;
            double ratio = rho / rho_sat;
            return std::max(0.0, 1.0 - ratio * ratio);
        } else {
            if (rho >= 0.0) return 1.0;
            double ratio = (-rho) / rho_sat;
            return std::max(0.0, 1.0 - ratio * ratio);
        }
    }

    void absorb_interstitials(int count) {
        if (count <= 0) return;
        // In-interface recombination (Self-healing)
        if (N_V_abs > 0) {
            int recomb = std::min(count, N_V_abs);
            N_V_abs -= recomb;
            count -= recomb;
        }
        N_I_abs += count;
    }

    void absorb_vacancies(int count) {
        if (count <= 0) return;
        // In-interface recombination (Self-healing)
        if (N_I_abs > 0) {
            int recomb = std::min(count, N_I_abs);
            N_I_abs -= recomb;
            count -= recomb;
        }
        N_V_abs += count;
    }
};

struct GBFacetState {
    int grain_i{0};
    int grain_j{0};
    double misorientation_deg{0.0};
    double area_A2{0.0};
    uint8_t csl_sigma{1};      // 1 = General, 3 = Sigma3 Twin, 11 = Sigma11 Cusp
    double s_gb_nm2{6.50};     // Intrinsic thermodynamic scaling parameter (nm^-2)
    double s_gb_A2{0.0650};    // Intrinsic thermodynamic scaling parameter (A^-2)
    int64_t net_atoms_transferred_i_to_j{0};     // Incremental atoms transferred in current step
    int64_t applied_atoms_transferred_i_to_j{0}; // Cumulative atoms already applied to grain weights
    std::vector<uint32_t> patch_ids;
};

class PolyCrystalTopology;

class GrainBoundaryStateRegistry {
public:
    GrainBoundaryStateRegistry() = default;

    // Initialize state structures and pre-calibrate thermodynamic S_GB from topology
    void initialize_from_topology(
        const PolyCrystalTopology& topology,
        double s_hagb_nm2 = 6.50,
        double s_sigma3_nm2 = 0.15,
        double s_sigma11_nm2 = 2.50,
        double csl_prob = 0.10,
        double eta15 = 0.80,
        double efp_ratio = 1.60
    );

    // Deterministic Phase-0 probabilistic CSL cusp classification (Sigma3 / Sigma11)
    static uint8_t determine_csl_sigma(
        uint32_t facet_key,
        double misorientation_deg,
        double csl_prob = 0.10
    );

    // Four-regime thermodynamic scaling S_GB = (gamma / E_FP^gb) in nm^-2
    // Regime I:   Probabilistic Sigma3 (~0.15 nm^-2) & Sigma11 (~2.50 nm^-2) cusps
    // Regime II:  0 <= dtheta <= 15 deg Read-Shockley coupled softening
    // Regime III: 15 < dtheta < 30 deg C1 monotonic Fritsch-Carlson cubic Hermite transition
    // Regime IV:  dtheta >= 30 deg General HAGB plateau (6.50 nm^-2)
    static double evaluate_thermodynamic_scaling_nm2(
        double misorientation_deg,
        uint8_t csl_sigma = 1,
        double s_hagb_nm2 = 6.50,
        double s_sigma3_nm2 = 0.15,
        double s_sigma11_nm2 = 2.50,
        double eta15 = 0.80,
        double efp_ratio = 1.60
    );

    // Defect absorption
    void absorb_interstitial_to_patch(uint32_t patch_id, int count = 1);
    void absorb_vacancy_to_patch(uint32_t patch_id, int count = 1);

    // Phase M3: Spatial GB He segregation, 2D in-facet pipe transport & rebake release accounting
    struct StrandedGBHe {
        Vector3D pos{0.0, 0.0, 0.0};
        int32_t count{0};
    };
    void absorb_he_to_patch(uint32_t patch_id, int32_t count = 1);
    int32_t remove_he_from_patch(uint32_t patch_id, int32_t count);
    int64_t get_total_segregated_he() const;
    std::vector<StrandedGBHe> drain_stranded_he();
    int32_t diffuse_segregated_he_in_facets(
        double D_he_gb_A2_s,
        double delta_t_s,
        double patch_size_A,
        const std::function<bool(const Vector3D&)>& is_surface_outcrop_fn,
        std::mt19937& rng
    );

    // Sink efficiency & Thermodynamic scaling queries
    double get_sink_efficiency(uint32_t patch_id, double rho_sat = 0.10) const;
    double get_sink_efficiency_for_species(uint32_t patch_id, bool is_interstitial, double rho_sat = 0.10) const;
    double get_patch_s_gb_A2(uint32_t patch_id) const;
    double get_facet_s_gb_A2(int g1, int g2) const;

    // Phase 4B: Analytical volume conservation & Grain Dissolution Gate
    void calculate_weight_perturbations(
        PolyCrystalTopology& topology,
        double atomic_volume_A3,
        double M_GB,
        double a0,
        double grain_min_radius_A,
        std::vector<double>& out_delta_r2,
        std::vector<int>& out_dissolved_grains,
        double* out_max_delta_r_A = nullptr
    );

    // Apply perturbations and perform dissolution cleanup
    void apply_weight_perturbations(
        PolyCrystalTopology& topology,
        const std::vector<double>& delta_r2,
        const std::vector<int>& dissolved_grains
    );

    // Synchronize newly allocated patches after incremental rebake
    void sync_new_patches(const PolyCrystalTopology& topology);

    // Export active GB patches with plane-projected centroids and excess defect metrics
    void export_gb_patches_table(
        const PolyCrystalTopology& topology,
        const std::string& filename = "cumulative_gb_patches.txt",
        double rho_sat = 0.10
    ) const;

    // Global accounting & audit
    int get_total_absorbed_interstitials() const;
    int get_total_absorbed_vacancies() const;

    /** Check open-surface displacement balance: (active_V + V_GB) - (active_I + I_GB) == n_sputtered + n_i_surf - n_v_surf. */
    bool assert_mass_conservation(
        int active_vacancies,
        int active_interstitials,
        int n_sputtered = 0,
        int n_i_surf = 0,
        int n_v_surf = 0
    ) const;

    // Accessors
    const std::vector<GBPatchState>& get_patches() const { return patches; }
    std::vector<GBPatchState>& get_patches() { return patches; }

    const GBPatchState& get_patch(uint32_t id) const { return patches.at(id); }
    GBPatchState& get_patch(uint32_t id) { return patches.at(id); }

    const std::unordered_map<uint32_t, GBFacetState>& get_facets() const { return facets; }

    int num_patches() const { return static_cast<int>(patches.size()); }

    // Phase 3: In-facet 2D homogenization of excess defects
    void homogenize_facets(double D_GB, double delta_t, double patch_size_A = 12.0);

    // Phase 3: Thermally-activated glissile SIA loop emission (Bai et al. Science 2010)
    struct EmittedLoop {
        int target_grain{0};
        Vector3D pos{0.0, 0.0, 0.0};
        Vector3D burgers{0.0, 0.0, 0.0};
        int size{0};
    };
    std::vector<EmittedLoop> emit_loops_bai(
        double temperature_K, 
        double delta_t, 
        const PolyCrystalTopology& topology,
        double a0 = 2.866,
        double nu0 = 1.0e13,
        LatticeType lattice_type = LatticeType::BCC
    );

    static inline uint32_t make_facet_key(int g1, int g2) {
        return (static_cast<uint32_t>(std::min(g1, g2)) << 16) | static_cast<uint32_t>(std::max(g1, g2));
    }

private:
    std::vector<GBPatchState> patches;
    std::unordered_map<uint32_t, GBFacetState> facets;
    std::vector<StrandedGBHe> stranded_he_releases;

    double cfg_s_hagb_nm2{6.50};
    double cfg_s_sigma3_nm2{0.15};
    double cfg_s_sigma11_nm2{2.50};
    double cfg_csl_prob{0.10};
    double cfg_eta15{0.80};
    double cfg_efp_ratio{1.60};
};
