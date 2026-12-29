#pragma once

#include "../core/Vector3D.hpp"
#include "../core/MaterialDatabase.hpp"
#include "../core/SimulationConfig.hpp"
#include <vector>
#include <complex>
#include <string>
#include <cstdint>

class PolyCrystalTopology;

struct CascadeTemporalEnvelope {
    double t_ballistic_s{0.0};
    double t_spike_s{0.0};
    double Rs_surf_A{5.0};
    double D_th_A2_s{1.0e14};
    double surf_nuc_energy_eV{0.0};
    double E_coh_eV{4.0};
    double nu_bal_A2{0.5};
    double bh_amp{0.0};
    double sputter_atoms{0.0};
    double atomic_vol_A3{20.0};
    Vector3D beam_dir{1.0, 0.0, 0.0};
};

struct ViscoelasticParams {
    SurfaceRheologyModel model{SurfaceRheologyModel::NEWTONIAN_ORCHARD};
    double lambda1_s{0.0};
    double beta{0.10};
    double eta0_Pa_s{-1.0};
    double eta_rebound_Pa_s{-1.0};
    double h_eff_A{0.0};
    double gamma_s_eV_A2{0.08};
    SpikeEnvelopeType envelope{SpikeEnvelopeType::EXP};
    int substeps{16};
};

struct ViscoelasticTelemetry {
    double tau_rms_GPa{0.0};
    double N1_rms_GPa{0.0};
    double N2_rms_GPa{0.0};
    double eta_eff_mean_Pa_s{0.0};
    double elastic_rebound_A{0.0};
    double max_wi{0.0};
    bool stress_diverged{false};
};

struct ViscoStressCell {
    double tau11_Pa{0.0};
    double tau22_Pa{0.0};
    double tau33_Pa{0.0};
    double tau12_Pa{0.0};
};

struct SurfaceStatistics {
    double mean_height_A{0.0};       // <h> along u_axis (>0 recession/erosion, <0 outgrowth/swelling)
    double rms_roughness_Rq_A{0.0};  // sqrt(<(h - <h>)^2>)
    double min_height_A{0.0};        // Highest protrusion / lowest u
    double max_height_A{0.0};        // Deepest crater / largest u
    double peak_valley_Rz_A{0.0};    // max_height - min_height
    double max_slope{0.0};           // max sqrt((dh/dv)^2 + (dh/dw)^2)
    double net_volume_A3{0.0};       // Integral h(v,w) dv dw = mean_height * L_v * L_w
};

/**
 * 2D Dynamic Surface Height Field h(v, w, t) on the periodic lateral surface plane (v_axis, w_axis).
 *
 * Sign convention:
 *   - Surface lies at u = h(v, w) along the inward depth normal u_axis (+X by default).
 *   - Solid occupies F(r) = u - h(v, w) >= 0; vacuum occupies F(r) < 0.
 *   - h > 0 represents surface recession / sputter cratering / erosion.
 *   - h < 0 represents surface outgrowth / adatom hillock growth / swelling advance.
 *   - Inward unit normal into solid:
 *       n_in(v, w) = (u_axis - (dh/dv)*v_axis - (dh/dw)*w_axis) / sqrt(1 + (dh/dv)^2 + (dh/dw)^2).
 *
 * Physics:
 *   - Exact volume-conserving periodic 2D Gaussian (or bilinear) deposition for atomic surface fluxes
 *     (sputtering craters, surface-absorbed vacancies/SIAs, 1D glissile loop escape, Stage 3D climb).
 *   - Unconditionally stable exact 2D periodic radix-2 FFT spectral solver for Mullins curvature-driven
 *     surface self-diffusion smoothing (dh/dt = -B_s(T) nabla^4 h) and Carter-Vishnyakov ballistic
 *     viscous smoothing (dh/dt = nu_bal nabla^2 h), conserving the k=0 mean height to machine precision.
 */
class SurfaceHeightField {
public:
    SurfaceHeightField(
        double Lv_A,
        double Lw_A,
        double target_grid_spacing_A,
        const Vector3D& u_axis,
        const Vector3D& v_axis,
        const Vector3D& w_axis
    );

    // Query local surface geometry at any 3D position
    double get_height_A(const Vector3D& pos) const;
    double get_height_vw_A(double v_A, double w_A) const;
    double get_elastic_dome_height_A(const Vector3D& pos) const;
    double get_elastic_dome_height_vw_A(double v_A, double w_A) const;
    Vector3D get_inward_normal(const Vector3D& pos) const;
    Vector3D get_inward_normal_vw(double v_A, double w_A) const;
    double get_depth_below_surface_A(const Vector3D& pos) const;
    double get_mass_depth_below_surface_A(const Vector3D& pos) const;

    // Find first intersection of an incoming vacuum ray with u = h(v, w)
    // Given lateral entry coordinates (v0, w0) on reference plane u = 0 and beam direction (beam_dir.dot(u_axis) > 0),
    // returns exact entry position on/just inside the surface (accounting for oblique shadowing).
    Vector3D trace_beam_entry_position(const Vector3D& ref_plane_pos, const Vector3D& beam_dir) const;

    // Volume-conserving atomic flux deposition with optional athermal downhill funneling:
    //   delta_atoms > 0 => material removed from solid (recession / crater, +h)
    //   delta_atoms < 0 => material added to solid (outgrowth / hillock, -h); when funnel_radius_A > 0,
    //                      arriving adatoms/SIAs funnel downhill (+grad h) toward lower-lying / step-edge sites.
    // Exact integral conservation: sum_{i,j} delta_h_{i,j} * dv * dw == delta_atoms * atomic_vol_A3.
    void deposit_atom_flux(
        const Vector3D& pos,
        double delta_atoms,
        double atomic_vol_A3,
        double sigma_A = 4.0,
        double funnel_radius_A = 0.0,
        double funnel_strength = 0.0,
        double funnel_step_A = 2.5
    );

    // Exact volume-conserving lateral deposit at (v_A, w_A): delta_vol_A3 > 0 = +h recession, < 0 = -h swelling/outgrowth
    void deposit_volume_vw(
        double v_A,
        double w_A,
        double delta_vol_A3,
        double sigma_A = 0.0
    );

    // Clear bubble elastic-dome field before rebuilding from active bubble list
    void clear_elastic_dome();

    // Exact volume-conserving elastic-dome deposit into elastic_dome_heights ONLY (never touches h_mass / heights)
    void add_elastic_dome_vw(
        double v_A,
        double w_A,
        double delta_vol_A3,
        double sigma_A = 0.0
    );

    // Exact volume-conserving batch lateral deposit from a 2D column-summed delta-volume grid (separable 2-pass Gaussian when dense)
    void deposit_volume_grid_vw(
        int src_Nv,
        int src_Nw,
        double src_dv,
        double src_dw,
        const std::vector<double>& col_dV_A3,
        const std::vector<int>& dirty_cols,
        double sigma_A = 0.0
    );

    // Exact spectral Carter-Vishnyakov ballistic surface smoothing + oblique Bradley-Harper curvature instability:
    //   h_k *= exp(-[(nu_eff k^2 - g_par k_par^2 - g_perp k_perp^2) + B_bal k^4])
    // When surf_nuc_energy_eV >= 0, scales nu_eff mildly with near-surface nuclear energy density vs E_coh.
    // When bh_amp > 0 and beam_dir is oblique, adds anisotropic BH curvature destabilization stabilized by B_bal k^4.
    void apply_ballistic_relaxation(
        double nu_bal_A2,
        double surf_nuc_energy_eV = -1.0,
        double E_coh_eV = 4.0,
        const Vector3D& beam_dir = {1.0, 0.0, 0.0},
        double bh_amp = 0.0,
        double sputter_atoms = 0.0,
        double atomic_vol_A3 = 11.77
    );

    // Exact overflow-safe Orchard (1962) arbitrary-thickness viscous relaxation rate |omega_visc(k)| [s^-1]:
    //   |omega_visc(k)| = (gamma_s / (2*eta_rad)) * k * [sinh(2*k*h_a) - 2*k*h_a] / [cosh(2*k*h_a) + 2*(k*h_a)^2 + 1]
    // Automatically reduces to thin-film (gamma_s * h_a^3 / (3*eta_rad)) * k^4 for 2*k*h_a < 1e-3
    // and thick-film (gamma_s / (2*eta_rad)) * k for 2*k*h_a > 30 without sinh/cosh overflow.
    static double compute_orchard_viscous_rate_s(
        double k_inv_A,
        double h_a_A,
        double gamma_s_eV_A2,
        double eta_rad_Pa_s
    );

    // Exact linear Jeffreys capillary+Mullins relaxation eigenrates (s_fast <= s_slow < 0) [s^-1]
    static void compute_jeffreys_linear_eigenrates(
        double omega0_s,
        double mullins_rate_s,
        double lambda1_s,
        double beta,
        double& s_fast_out,
        double& s_slow_out
    );

    // Window I: Transient temporal-envelope ballistic/BH loading coupled to Corotational/Convected Jeffreys memory
    ViscoelasticTelemetry apply_viscoelastic_spike_envelope(
        const CascadeTemporalEnvelope& env,
        const ViscoelasticParams& params,
        double window_duration_s = -1.0
    );

    // Window II: Inter-cascade viscoelastic rebound + exact 2-eigenvalue Jeffreys ETD + Mullins/ES/GB relaxation
    double apply_viscoelastic_relaxation(
        double delta_t_s,
        double T_K,
        const MaterialProperties& props,
        double atomic_vol_A3,
        const ViscoelasticParams& params,
        ViscoelasticTelemetry* out_telemetry = nullptr,
        double qs_ecoh_ratio = 0.38,
        double custom_qs_eV = -1.0,
        const PolyCrystalTopology* poly_topo = nullptr,
        double gb_groove_slope = 0.0,
        double es_strength = 0.0,
        double es_barrier_eV = -1.0,
        double es_slope_sat = 0.65
    );

    const ViscoelasticTelemetry& get_last_viscoelastic_telemetry() const { return last_ve_telemetry; }

    // Exact spectral Mullins thermal surface diffusion smoothing + optional Ehrlich-Schwoebel mounding +
    // Polycrystal Mullins GB thermal grooving + optional Orchard arbitrary-thickness amorphous viscous flow
    // (all volume-conserving on k=0 mode):
    // Returns B_s(T) in A^4 / s for diagnostics/testing.
    double apply_mullins_relaxation(
        double delta_t_s,
        double T_K,
        const MaterialProperties& props,
        double atomic_vol_A3,
        double qs_ecoh_ratio = 0.38,
        double custom_qs_eV = -1.0,
        const PolyCrystalTopology* poly_topo = nullptr,
        double gb_groove_slope = 0.0,
        double es_strength = 0.0,
        double es_barrier_eV = -1.0,
        double es_slope_sat = 0.65,
        double am_thickness_A = 0.0,
        double rad_viscosity_Pa_s = -1.0
    );

    // Direct spectral PDE evolution with explicit (nu_A2, B_A4) coefficients (useful for analytical unit tests)
    void apply_spectral_filter(double nu_dt_A2, double B_dt_A4);

    // Direct cell accessors (for diagnostics & unit tests)
    int get_Nv() const { return Nv; }
    int get_Nw() const { return Nw; }
    double get_Lv() const { return Lv; }
    double get_Lw() const { return Lw; }
    double get_dv() const { return dv; }
    double get_dw() const { return dw; }
    double get_cell_area_A2() const { return dv * dw; }
    double get_cell_height(int iv, int iw) const;      // Total AFM height h_mass + h_el
    double get_cell_mass_height(int iv, int iw) const; // Continuum mass height h_mass only
    void set_cell_height(int iv, int iw, double h_A);

    // Global surface morphology statistics
    SurfaceStatistics compute_statistics() const;
    double compute_rms_roughness_A() const;
    double get_min_height_A() const;
    double get_max_height_A() const;
    double get_mean_height_A() const;

    // Export surface heightfield ASCII table & Legacy VTK POLYDATA mesh (directly readable by OVITO / ParaView)
    void export_heightfield_table(const std::string& filename) const;
    void export_vtk_surface_mesh(const std::string& filename) const;

    void reset();

private:
    int Nv{32};
    int Nw{32};
    double Lv{200.0};
    double Lw{200.0};
    double dv{6.25};
    double dw{6.25};
    Vector3D u_axis{1.0, 0.0, 0.0};
    Vector3D v_axis{0.0, 1.0, 0.0};
    Vector3D w_axis{0.0, 0.0, 1.0};

    // Row-major continuum mass-surface grid h_mass[iv * Nw + iw]
    // (receives sputter, SIA/V sinks, burst craters, a-Si swelling, ballistic/Mullins/viscoelastic relaxation)
    std::vector<double> heights;
    // Separate bubble elastic-dome uplift grid h_el[iv * Nw + iw] (negative = uplift toward vacuum),
    // rebuilt from active bubbles and superposed live as h_total = h_mass + h_el for AFM/normals/raytracing/volume.
    std::vector<double> elastic_dome_heights;

    // Lazy-allocated viscoelastic memory state (zero memory overhead in Newtonian Orchard mode)
    // modal_memory_q is stored in transposed half-spectrum layout [n * Nv + m] to eliminate 50% of FFT transposes.
    std::vector<std::complex<double>> modal_memory_q;
    // SoA stress tensor arrays for contiguous 4-wide AVX2 vectorization
    std::vector<double> tau11_Pa;
    std::vector<double> tau22_Pa;
    std::vector<double> tau33_Pa;
    std::vector<double> tau12_Pa;
    ViscoelasticTelemetry last_ve_telemetry;
    double residual_envelope_frac{0.0};

    // Cached spectral wavenumbers & unit-viscosity Orchard rates across ions
    std::vector<double> cached_kv_arr;
    std::vector<double> cached_kw_arr;
    std::vector<double> cached_k4_grid;
    std::vector<double> cached_omega_unit_grid;
    double cached_omega_h_eff{-1.0};
    double cached_omega_gamma_s{-1.0};

    struct StressStepSummary {
        bool has_jn_nonzero{false};
        double max_jn_abs{0.0};
        double max_wi_step{0.0};
        double max_wi_ext_step{0.0};
    };

    void ensure_viscoelastic_state();
    void ensure_omega_unit_grid(double h_eff_A, double gamma_s_eV_A2);
    StressStepSummary update_realspace_stress_cells(
        const std::vector<double>& dh_dt_grid,
        double dt_s,
        const ViscoelasticParams& params,
        std::vector<double>& jn_v_out,
        std::vector<double>& jn_w_out,
        ViscoelasticTelemetry& tel_io
    );

    static int choose_power_of_two(double length_A, double target_spacing_A);
    static double wrap_periodic(double x, double period);
    static int wrap_index(int idx, int n);

    void cell_gradient(int iv, int iw, double& dh_dv, double& dh_dw) const;
    void cell_mass_gradient(int iv, int iw, double& dh_dv, double& dh_dw) const;
    double compute_mass_rms_roughness_A() const;
    double sample_grid_vw_A(const std::vector<double>& grid, double v_A, double w_A) const;
    void deposit_volume_to_grid_vw(
        std::vector<double>& grid,
        double v_A,
        double w_A,
        double delta_vol_A3,
        double sigma_A
    );
};
