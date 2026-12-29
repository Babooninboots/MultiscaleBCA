#pragma once

#include "../core/SimulationConfig.hpp"
#include "../core/MaterialDatabase.hpp"
#include "../target/PersistentDefectRegistry.hpp"
#include "BoundaryManager.hpp"
#include "SurfaceHeightField.hpp"

class PolyCrystalTopology;
class GrainBoundaryStateRegistry;
class SurfaceHeightField;
class AmorphizationField;
class HeliumKineticsManager;

class TemporalEvolutionManager {
public:
    TemporalEvolutionManager(
        const SimulationConfig& config, 
        const MaterialProperties& props, 
        const BoundaryManager& boundary
    );

    void set_poly_context(const PolyCrystalTopology* topo, GrainBoundaryStateRegistry* reg) {
        poly_topo = topo;
        gb_registry = reg;
    }

    void set_surface_field(SurfaceHeightField* sf) {
        surface_field = sf;
    }

    void set_amorphization_field(AmorphizationField* af) {
        amorph_field = af;
    }

    void set_helium_manager(HeliumKineticsManager* hm) {
        helium_mgr = hm;
    }

    void set_temperature_override(double T_K) {
        override_temp_K = T_K;
    }

    void set_beam_active(bool active) {
        beam_active = active;
    }

    void set_viscoelastic_window_params(const ViscoelasticParams& params, bool active) {
        ve_window_params = params;
        has_ve_window_params = active;
    }

    const ViscoelasticTelemetry& get_last_ve_telemetry() const {
        return last_ve_telemetry;
    }

    double get_effective_temperature_K() const {
        return (override_temp_K > 0.0) ? override_temp_K : config.temperature_K;
    }

    int64_t get_last_step_he_outgassed() const { return last_step_he_outgassed; }

    // Dynamic kinetic damage depth D_kin (Angstroms); <= 0 auto-resolves from active registry D_98,V
    void set_active_depth(double depth_A) { active_depth_A = depth_A; }
    double get_active_depth() const { return active_depth_A; }

    // Advance the target microstructure by elapsed time delta_t (seconds)
    void advance_time(PersistentDefectRegistry& registry, double delta_t);

    // Calculate attempt frequency (s^-1) and diffusion coefficients (Angstroms^2 / s)
    double get_attempt_frequency() const { return nu0; }
    double get_D_interstitial() const;
    double get_D_interstitial_1D() const;
    double get_D_vacancy() const;

    // Evaluate Stage V thermal vacancy emission rate K_emit (vacancies / s) for a vacancy cluster
    double compute_vacancy_emission_rate(const PersistentCluster& cluster) const;
    // Evaluate thermal-equilibrium vacancy self-diffusion climb shrinkage rate K_climb^eq (SIAs / s) for an SIA cluster/loop
    double compute_sia_loop_thermal_climb_rate(const PersistentCluster& cluster) const;

    // Stage 2 thermally activated void-to-loop collapse & Stage 3 crystallographic dislocation reactions
    void run_thermal_void_collapse(PersistentDefectRegistry& registry, double delta_t);
    void run_dislocation_reactions(PersistentDefectRegistry& registry);

private:
    SimulationConfig config;
    MaterialProperties props;
    const BoundaryManager& boundary;

    double Em_I{0.34};    // 3D macroscopic SIA migration barrier (eV)
    double Em_I_1D{0.04}; // 1D axial crowdion / loop glide Peierls barrier (eV)
    double Em_V{0.67};    // Vacancy migration barrier (eV)
    double Ef_V{2.07};    // Monovacancy formation energy (eV)
    double nu0{1.0e13};   // s^-1 Debye attempt frequency (mass & stiffness dependent)
    double active_depth_A{-1.0}; // Dynamic kinetic damage layer depth D_kin (A)

    double get_atomic_volume_A3() const;
    double resolve_control_volume_A3(const PersistentDefectRegistry& registry) const;

    void run_stage1_athermal(PersistentDefectRegistry& registry, double delta_t);
    void run_stage2_sia_sweep(PersistentDefectRegistry& registry, double delta_t);
    void run_stage3_coupled_diffusion(PersistentDefectRegistry& registry, double delta_t);
    void run_vacancy_diffusion_step(
        PersistentDefectRegistry& registry,
        double delta_t,
        bool do_emission,
        bool use_stochastic_rounding
    );
    void run_thermal_equilibrium_sia_climb(PersistentDefectRegistry& registry, double delta_t);

    double eval_surface_escape_probability(double depth_A, double lambda_sink_A, double diff_length_A) const;
    bool has_unobstructed_surface_path(const Vector3D& pos, const Vector3D& u_axis, double depth_A) const;
    void record_surface_flux(PersistentDefectRegistry& registry, const Vector3D& pos, DefectType type, int count) const;
    void run_1d_loop_glide_and_sweep(
        PersistentDefectRegistry& registry,
        const std::vector<int32_t>& loop_cids,
        DefectType loop_type,
        double D_loop,
        double delta_t,
        double lambda_effective,
        double mean_dg
    );

    const PolyCrystalTopology* poly_topo{nullptr};
    GrainBoundaryStateRegistry* gb_registry{nullptr};
    SurfaceHeightField* surface_field{nullptr};
    AmorphizationField* amorph_field{nullptr};
    HeliumKineticsManager* helium_mgr{nullptr};
    double override_temp_K{-1.0};
    bool beam_active{true};
    int64_t last_step_he_outgassed{0};
    ViscoelasticParams ve_window_params;
    bool has_ve_window_params{false};
    ViscoelasticTelemetry last_ve_telemetry;
};
