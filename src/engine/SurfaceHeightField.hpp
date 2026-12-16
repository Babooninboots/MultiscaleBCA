#pragma once

#include "../core/Vector3D.hpp"
#include "../core/MaterialDatabase.hpp"
#include <vector>
#include <string>
#include <cstdint>

class PolyCrystalTopology;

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
    Vector3D get_inward_normal(const Vector3D& pos) const;
    Vector3D get_inward_normal_vw(double v_A, double w_A) const;
    double get_depth_below_surface_A(const Vector3D& pos) const;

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
    double get_cell_height(int iv, int iw) const;
    void set_cell_height(int iv, int iw, double h_A);

    // Global surface morphology statistics
    SurfaceStatistics compute_statistics() const;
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

    // Row-major grid h[iv * Nw + iw]
    std::vector<double> heights;

    static int choose_power_of_two(double length_A, double target_spacing_A);
    static double wrap_periodic(double x, double period);
    static int wrap_index(int idx, int n);

    void cell_gradient(int iv, int iw, double& dh_dv, double& dh_dw) const;
};
