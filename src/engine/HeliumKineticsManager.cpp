#include "HeliumKineticsManager.hpp"
#include "SurfaceHeightField.hpp"
#include "../target/AmorphizationField.hpp"
#include "../target/PolyCrystalTopology.hpp"
#include "../target/GrainBoundaryStateRegistry.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace {

// Overflow- and subnormal-free scaled complementary error function erfcx(z) = exp(z^2)*erfc(z) for z >= 0.
// Switches to 9-term asymptotic expansion at z >= 20 (last term ~1.2e-17, zero subnormal precision loss).
inline double erfcx_safe(double z) {
    if (z < 0.0) z = 0.0;
    if (z < 20.0) {
        return std::exp(z * z) * std::erfc(z);
    }
    const double inv_2z2 = 1.0 / (2.0 * z * z);
    double term = 1.0;
    double sum = 1.0;
    for (int k = 1; k <= 8; ++k) {
        term *= -static_cast<double>(2 * k - 1) * inv_2z2;
        sum += term;
    }
    constexpr double INV_SQRT_PI = 0.56418958354775628695;
    return (INV_SQRT_PI / z) * sum;
}

// Exact mutually exclusive 3-branch probabilities for 1D reaction-diffusion on x > 0 with
// absorbing free surface at x = 0 and uniform bulk sink strength k2_sink = 1 / lambda^2:
//   p_out  = 0.5 * [exp(-2ab)*erfc(a-b) + exp(+2ab)*erfc(a+b)]  (exact inverse-Gaussian CDF)
//   p_surv = exp(-b^2) * erf(a)                                  (still mobile in bulk at dt)
//   p_cap  = 1 - p_out - p_surv                                  (captured by bulk sinks)
// where a = x / (2*sqrt(D*dt)), b = sqrt(k2_sink * D * dt).
inline void eval_1d_reaction_diffusion_probs(
    double x_A,
    double k2_sink_A2,
    double D_dt_A2,
    bool surface_sink_on,
    double& p_out,
    double& p_surv,
    double& p_cap
) {
    const double k2 = std::max(0.0, k2_sink_A2);
    if (D_dt_A2 <= 1.0e-30) {
        p_out = (surface_sink_on && x_A <= 0.0) ? 1.0 : 0.0;
        p_cap = 0.0;
        p_surv = 1.0 - p_out;
        return;
    }
    if (!surface_sink_on) {
        p_out = 0.0;
        const double b2 = k2 * D_dt_A2;
        p_surv = (b2 < 700.0) ? std::exp(-b2) : 0.0;
        p_cap = std::max(0.0, 1.0 - p_surv);
        return;
    }
    if (x_A <= 0.0) {
        p_out = 1.0;
        p_surv = 0.0;
        p_cap = 0.0;
        return;
    }
    const double s_Ddt = std::sqrt(D_dt_A2);
    const double a = x_A / (2.0 * s_Ddt);
    if (k2 <= 1.0e-24) {
        p_out = std::clamp(std::erfc(a), 0.0, 1.0);
        p_surv = std::clamp(std::erf(a), 0.0, 1.0 - p_out);
        p_cap = 0.0;
        return;
    }
    const double k = std::sqrt(k2);
    const double b = k * s_Ddt;
    const double two_ab = x_A * k;
    const double a2_b2 = a * a + b * b;
    const double exp_ab2 = (a2_b2 < 700.0) ? std::exp(-a2_b2) : 0.0;
    const double term2 = exp_ab2 * erfcx_safe(a + b);
    double term1 = 0.0;
    if (a >= b) {
        term1 = exp_ab2 * erfcx_safe(a - b);
    } else {
        const double exp_2ab = (two_ab < 700.0) ? std::exp(-two_ab) : 0.0;
        term1 = 2.0 * exp_2ab - exp_ab2 * erfcx_safe(b - a);
    }
    p_out = std::clamp(0.5 * (term1 + term2), 0.0, 1.0);
    const double b2 = b * b;
    p_surv = std::clamp(((b2 < 700.0) ? std::exp(-b2) : 0.0) * std::erf(a), 0.0, 1.0 - p_out);
    p_cap = std::max(0.0, 1.0 - p_out - p_surv);
}

// Sample conditional depth x(dt) > 0 for a diffuser that ALREADY survived the absorbing wall x = 0:
//   f(x | surv) proportional to exp(-(x-x0)^2 / (2*sig^2)) - exp(-(x+x0)^2 / (2*sig^2))
// Strictly positive (zero secondary deletion / zero double-counting of surface outgassing).
inline double sample_absorbing_wall_surviving_depth(
    double x0,
    double sigma_x,
    double min_depth,
    double max_depth,
    std::mt19937& rng
) {
    const double x_start = std::max(min_depth, x0);
    if (sigma_x <= 1.0e-9) return std::clamp(x_start, min_depth, max_depth);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> n01(0.0, 1.0);

    // Small x0/sigma asymptotic limit is Rayleigh: x = sigma * sqrt(-2 * ln(U))
    if (x_start < 0.25 * sigma_x) {
        double u = std::max(1.0e-12, 1.0 - u01(rng));
        double x_ray = sigma_x * std::sqrt(-2.0 * std::log(u));
        return std::clamp(x_ray, min_depth, max_depth);
    }

    const double inv_sig2 = 1.0 / (sigma_x * sigma_x);
    for (int attempt = 0; attempt < 32; ++attempt) {
        double x_prop = std::abs(x_start + sigma_x * n01(rng));
        double p_acc = std::tanh(x_prop * x_start * inv_sig2);
        if (u01(rng) < p_acc) {
            return std::clamp(x_prop, min_depth, max_depth);
        }
    }
    double u = std::max(1.0e-12, 1.0 - u01(rng));
    double x_fallback = sigma_x * std::sqrt(-2.0 * std::log(u));
    return std::clamp(x_fallback, min_depth, max_depth);
}

} // namespace

HeliumKineticsManager::HeliumKineticsManager(
    const SimulationConfig& cfg,
    const MaterialProperties& target_props,
    const BoundaryManager& boundary_mgr,
    uint32_t rng_seed
)
    : config(cfg),
      props(target_props),
      he_params(cfg.get_effective_he_params(target_props)),
      boundary(boundary_mgr),
      rng(rng_seed) {}

HeliumEoSResult HeliumKineticsManager::compute_he_eos(
    int n_vac,
    int m_he,
    double T_K,
    double omega_A3,
    double he_esol_eV,
    double he_em_eV,
    double he_d0_A2_s,
    double he_curv_eV,
    double he_s0_ostwald
) {
    HeliumEoSResult out;
    const double kB = 8.617333262e-5; // eV / K
    const double T = std::max(1.0, T_K);
    const int n_eff = std::max(1, n_vac);
    const double omega = std::max(1.0, omega_A3);

    out.V_cav_A3 = static_cast<double>(n_eff) * omega;
    out.R_A = std::cbrt((3.0 * out.V_cav_A3) / (4.0 * M_PI));
    out.E_bind_0_eV = std::max(0.30, he_esol_eV - std::max(0.0, he_curv_eV) / std::pow(static_cast<double>(n_eff), 2.0 / 3.0));
    out.E_eff_detrap_eV = out.E_bind_0_eV + he_em_eV;

    if (m_he <= 0) {
        return out;
    }

    out.rho_he_A3 = static_cast<double>(m_he) / out.V_cav_A3;
    // Soft-sphere effective He diameter fitted to Mills-Liebenberg-Bronson (MLB 1980) high-pressure He EoS
    const double d_he = 2.28 * std::pow(300.0 / std::max(50.0, T), 0.065);
    const double v_hs = (M_PI / 6.0) * d_he * d_he * d_he;
    out.y_raw = v_hs * out.rho_he_A3;

    // Separate physical ceilings: y_P <= 0.62 prevents (1-y)^-3 pole; y_mu <= 0.50 reflects solid-He freezing transition
    const double y_P = std::min(0.62, out.y_raw);
    const double om_P = 1.0 - y_P;
    out.Z_CS = (1.0 + y_P + y_P * y_P - y_P * y_P * y_P) / (om_P * om_P * om_P);
    out.P_eV_A3 = out.rho_he_A3 * kB * T * out.Z_CS;
    out.P_GPa = out.P_eV_A3 * EV_A3_TO_GPA;

    const double y_mu = std::min(0.50, out.y_raw);
    const double om_mu = 1.0 - y_mu;
    const double mu_ex_over_kT = (8.0 * y_mu - 9.0 * y_mu * y_mu + 3.0 * y_mu * y_mu * y_mu) / (om_mu * om_mu * om_mu);
    out.mu_ex_eV = kB * T * mu_ex_over_kT;

    // Exact diffusion-limited detailed-balance He emission rate from Carnahan-Starling fugacity:
    //   C_He^eq = S_0 * (f_He / kB T) * exp(-E_bind_0 / kB T) = S_0 * rho_He * exp(-(E_bind_0 - mu_ex^CS) / kB T)  [A^-3]
    //   K_emit^He = 4*pi*R * D_0 * S_0 * rho_He * exp(-(E_bind_0 + E_m^He - mu_ex^CS) / kB T)                      [s^-1]
    // where S_0 is the element-specific dimensionless Ostwald solubility entropic prefactor
    // (c-Si: S_0 = 2.0e-4 with D_0 = 1.1e15 A^2/s -> Pi_0 = D_0 * S_0 = 2.2e11 A^2/s matching Van Wieringen &
    // Warmoltz 1956 / Myers 1993 and Corni 1997 750-820 C TDS peak; metals: S_0 = 0.02).
    const double s0_eff = std::max(1.0e-10, he_s0_ostwald);
    out.E_eff_detrap_eV = std::max(he_em_eV, out.E_bind_0_eV + he_em_eV - out.mu_ex_eV);
    const double exp_arg = -out.E_eff_detrap_eV / (kB * T);
    if (exp_arg > -80.0) {
        out.K_emit_He_s = 4.0 * M_PI * out.R_A * he_d0_A2_s * s0_eff * out.rho_he_A3 * std::exp(exp_arg);
    } else {
        out.K_emit_He_s = 0.0;
    }
    return out;
}

double HeliumKineticsManager::get_D_he_A2_s(double T_K, const HeliumMaterialParams& hp) {
    const double kB = 8.617333262e-5;
    const double T = std::max(1.0, T_K);
    const double arg = -hp.he_em_eV / (kB * T);
    if (arg < -80.0) return 0.0;
    return hp.he_d0_A2_s * std::exp(arg);
}

double HeliumKineticsManager::get_D_he_A2_s(double T_K, const SimulationConfig& cfg, const MaterialProperties& target_props) {
    return get_D_he_A2_s(T_K, cfg.get_effective_he_params(target_props));
}

LenticularGeometry HeliumKineticsManager::compute_lenticular_geometry(double V_cav_A3, double gamma_gb_over_gamma_s) {
    LenticularGeometry g;
    const double V = std::max(1.0e-6, V_cav_A3);
    g.R_eq_A = std::cbrt((3.0 * V) / (4.0 * M_PI));
    const double cos_psi = std::clamp(0.5 * gamma_gb_over_gamma_s, -0.85, 0.85);
    g.psi_rad = std::acos(cos_psi);
    const double sin_psi = std::sin(g.psi_rad);
    g.f_v = std::max(0.02, 1.0 - 1.5 * cos_psi + 0.5 * cos_psi * cos_psi * cos_psi);
    g.R_curv_A = g.R_eq_A / std::cbrt(g.f_v);
    g.a_gb_A = g.R_curv_A * sin_psi;
    g.c_gb_A = g.R_curv_A * (1.0 - cos_psi);
    g.aspect_c_over_a = (g.a_gb_A > 1.0e-9) ? (g.c_gb_A / g.a_gb_A) : 1.0;
    return g;
}

void HeliumKineticsManager::anchor_gb_bubble_metadata(
    PersistentCluster& c,
    uint32_t patch_id,
    int32_t grain_i,
    int32_t grain_j,
    const Vector3D& gb_normal,
    double omega_A3,
    const GrainBoundaryStateRegistry* gb_reg
) const {
    c.is_gb_bubble = true;
    c.gb_patch_id = patch_id;
    c.gb_grain_i = grain_i;
    c.gb_grain_j = grain_j;
    c.gb_normal = (gb_normal.length_squared() > 1.0e-9) ? gb_normal.normalized() : Vector3D{1.0, 0.0, 0.0};
    double s_ratio = 1.0;
    if (gb_reg && patch_id != INVALID_PATCH_ID && patch_id < static_cast<uint32_t>(gb_reg->num_patches())) {
        const auto& pt = gb_reg->get_patch(patch_id);
        s_ratio = (config.gb_s_hagb_nm2 > 1.0e-6) ? std::clamp(pt.s_gb_nm2 / config.gb_s_hagb_nm2, 0.0, 1.5) : 1.0;
    }
    double gamma_ratio_eff = he_params.he_gb_dihedral_ratio * s_ratio;
    double V_cav = static_cast<double>(std::max(1, c.size)) * std::max(1.0, omega_A3);
    auto lg = compute_lenticular_geometry(V_cav, gamma_ratio_eff);
    c.gb_dihedral_rad = lg.psi_rad;
    c.lens_a_A = lg.a_gb_A;
    c.lens_c_A = lg.c_gb_A;
}

void HeliumKineticsManager::refresh_cluster_lenticular_dims(PersistentCluster& c, double omega_A3) const {
    double V_cav = static_cast<double>(std::max(1, c.size)) * std::max(1.0, omega_A3);
    double R_eq = std::cbrt((3.0 * V_cav) / (4.0 * M_PI));
    if (!c.is_gb_bubble) {
        c.gb_dihedral_rad = M_PI * 0.5;
        c.lens_a_A = R_eq;
        c.lens_c_A = R_eq;
        return;
    }
    double cos_psi = std::clamp(std::cos(c.gb_dihedral_rad), -0.85, 0.85);
    auto lg = compute_lenticular_geometry(V_cav, 2.0 * cos_psi);
    c.lens_a_A = lg.a_gb_A;
    c.lens_c_A = lg.c_gb_A;
}

void HeliumKineticsManager::set_beam_active(bool active) {
    beam_active_for_he = active;
    if (!active) {
        flush_unsettled_pair_slots_to_mobile();
        dimer_hazard_by_bin.clear();
    }
}

void HeliumKineticsManager::flush_unsettled_pair_slots_to_mobile() {
    for (const auto& [bin_id, pos] : unsettled_pair_slot_by_bin) {
        (void)bin_id;
        mobile_he.push_back(MobileHeAtom{pos, true});
    }
    unsettled_pair_slot_by_bin.clear();
}

void HeliumKineticsManager::sweep_he_above_surface(SurfaceHeightField* surf_field) {
    if (!surf_field) return;
    for (auto& he : mobile_he) {
        if (!he.active) continue;
        double h_surf = surf_field->get_height_A(he.pos);
        if (he.pos.dot(boundary.get_u_axis()) < h_surf) {
            he.active = false;
            he_outgassed_surface++;
        }
    }
    for (auto it = unsettled_pair_slot_by_bin.begin(); it != unsettled_pair_slot_by_bin.end(); ) {
        double h_surf = surf_field->get_height_A(it->second);
        if (it->second.dot(boundary.get_u_axis()) < h_surf) {
            he_outgassed_surface++;
            it = unsettled_pair_slot_by_bin.erase(it);
        } else {
            ++it;
        }
    }
    for (auto& ic : int_he_clusters) {
        if (!ic.active) continue;
        double h_surf = surf_field->get_height_A(ic.pos);
        if (ic.pos.dot(boundary.get_u_axis()) < h_surf) {
            he_outgassed_surface += ic.m_he;
            ic.m_he = 0;
            ic.active = false;
        }
    }
    mobile_he.erase(
        std::remove_if(mobile_he.begin(), mobile_he.end(), [](const MobileHeAtom& a) { return !a.active; }),
        mobile_he.end()
    );
    int_he_clusters.erase(
        std::remove_if(int_he_clusters.begin(), int_he_clusters.end(), [](const InterstitialHeCluster& c) { return !c.active || c.m_he <= 0; }),
        int_he_clusters.end()
    );
}

int32_t HeliumKineticsManager::stochastic_round(double expected) {
    if (expected <= 0.0) return 0;
    int32_t base = static_cast<int32_t>(std::floor(expected));
    double frac = expected - static_cast<double>(base);
    if (frac > 1e-12) {
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        if (u01(rng) < frac) base++;
    }
    return base;
}

void HeliumKineticsManager::record_backscattered_he(int64_t count) {
    if (count <= 0) return;
    total_he_ions += count;
    he_backscattered += count;
}

void HeliumKineticsManager::inject_implanted_he(
    const Vector3D& pos,
    AmorphizationField* amorph_field
) {
    total_he_ions++;
    Vector3D p = boundary.apply_boundary(pos);
    double d_imp = std::max(0.0, boundary.get_depth_below_surface_A(p));
    running_imp_depth_sum_A += d_imp;
    imp_depth_samples++;
    if (amorph_field && amorph_field->ingest_he_atom(p, 1, config.am_ingest_thresh)) {
        return;
    }
    mobile_he.push_back(MobileHeAtom{p, true});
}

void HeliumKineticsManager::record_surface_swept_he(int64_t count) {
    if (count <= 0) return;
    he_outgassed_surface += count;
}

void HeliumKineticsManager::sync_released_he(
    PersistentDefectRegistry& registry,
    AmorphizationField* amorph_field
) {
    auto events = registry.drain_released_he_events();
    for (const auto& ev : events) {
        if (ev.count <= 0) continue;
        if (ev.to_surface) {
            he_outgassed_surface += ev.count;
            continue;
        }
        Vector3D p = boundary.apply_boundary(ev.pos);
        if (amorph_field && amorph_field->ingest_he_atom(p, ev.count, config.am_ingest_thresh)) {
            continue;
        }
        for (int32_t k = 0; k < ev.count; ++k) {
            mobile_he.push_back(MobileHeAtom{p, true});
        }
    }
}

void HeliumKineticsManager::rebuild_bubble_elastic_dome(
    const PersistentDefectRegistry& registry,
    SurfaceHeightField* surf_field
) {
    total_bubble_el_vol_A3 = 0.0;
    if (surf_field) {
        surf_field->clear_elastic_dome();
    }
    const Vector3D v_axis = boundary.get_v_axis();
    const Vector3D w_axis = boundary.get_w_axis();
    const double L_min = surf_field ? std::min(surf_field->get_Lv(), surf_field->get_Lw()) : 0.0;
    const auto& clusters = registry.get_all_clusters();

    for (auto it = bubble_el_vol_A3.begin(); it != bubble_el_vol_A3.end(); ) {
        auto cit = clusters.find(it->first);
        if (cit == clusters.end() || !cit->second.is_bubble() || it->second.vol_A3 <= 1e-15) {
            it = bubble_el_vol_A3.erase(it);
            continue;
        }
        const Vector3D& cpos = cit->second.centroid;
        it->second.pos_A = cpos;
        const double vol_el = it->second.vol_A3;
        total_bubble_el_vol_A3 += vol_el;
        if (surf_field) {
            // Negative delta_vol lifts surface toward vacuum (-h) with Boussinesq/Mindlin half-space dome width
            double vc = cpos.dot(v_axis);
            double wc = cpos.dot(w_axis);
            double depth_b = std::max(props.a0, boundary.get_mass_depth_below_surface_A(cpos));
            double sigma_dome = std::clamp(0.65 * depth_b, config.surface_splat_sigma_A, std::max(config.surface_splat_sigma_A, 0.28 * L_min));
            surf_field->add_elastic_dome_vw(vc, wc, -vol_el, sigma_dome);
        }
        ++it;
    }
}

int HeliumKineticsManager::run_shallow_cap_rupture(
    PersistentDefectRegistry& registry,
    double T_K,
    SurfaceHeightField* surf_field
) {
    const double omega = registry.get_atomic_volume_A3();
    const double a0 = props.a0;
    const double sigma_frac_GPa = std::max(0.5, he_params.he_cap_fracture_GPa);
    const double curv_eV = he_params.get_curv_eV();
    int burst_count = 0;

    std::vector<int32_t> to_burst;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (!c.is_bubble() || c.size <= 0) continue;
        auto eos = compute_he_eos(c.size, c.he_atoms, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
        double depth_c = boundary.get_mass_depth_below_surface_A(c.centroid);
        double t_lig = depth_c - eos.R_A;

        bool geom_breach = (t_lig <= 0.5 * a0);
        bool cap_fracture = false;
        if (c.size >= 3 && c.he_atoms >= 3 && t_lig > 0.0 && t_lig < 2.0 * eos.R_A) {
            double ratio = t_lig / std::max(1.0, eos.R_A);
            double p_crit_GPa = sigma_frac_GPa * ratio * ratio;
            if (eos.P_GPa > p_crit_GPa) {
                cap_fracture = true;
            }
        }
        if (geom_breach || cap_fracture) {
            to_burst.push_back(cid);
        }
    }

    for (int32_t cid : to_burst) {
        if (!registry.get_all_clusters().count(cid)) continue;
        auto& c = registry.get_cluster(cid);
        Vector3D cpos = c.centroid;
        int32_t m_he = c.he_atoms;
        int32_t n_vac = c.size;

        // Remove elastic dome entry for bursted bubble (rebuilt cleanly below)
        bubble_el_vol_A3.erase(cid);

        // Transfer all He directly to surface outgassed ledger before erasing cluster (zero double-release)
        c.he_atoms = 0;
        he_outgassed_surface += m_he;

        // Transfer all cavity vacancies to surface_absorbed_vacancies and carve pinhole crater (+h)
        registry.delete_cluster_and_defects(cid);
        registry.add_surface_absorbed_vacancies(n_vac);
        if (surf_field && n_vac > 0) {
            surf_field->deposit_atom_flux(cpos, static_cast<double>(n_vac), omega, config.surface_splat_sigma_A);
        }
        total_burst_bubbles++;
        burst_count++;
    }
    if (burst_count > 0) {
        rebuild_bubble_elastic_dome(registry, surf_field);
    }
    return burst_count;
}

int HeliumKineticsManager::run_bubble_loop_punching(
    PersistentDefectRegistry& registry,
    double T_K,
    SurfaceHeightField* surf_field,
    const PolyCrystalTopology* poly_topo,
    GrainBoundaryStateRegistry* gb_reg
) {
    const double kB = 8.617333262e-5;
    const double omega = registry.get_atomic_volume_A3();
    const double a0 = props.a0;
    const double c0_hcp = (props.c0 > 0.0) ? props.c0 : (1.633 * a0);
    const double gamma_s = he_params.he_gamma_s_eV_A2;
    const double mu_iso_eV_A3 = MaterialDatabase::get_shear_modulus_eV_A3(props);
    const double nu_val = MaterialDatabase::get_poisson_ratio(props);
    const double curv_eV = he_params.get_curv_eV();
    const ElasticConstantsGPa ec = MaterialDatabase::get_elastic_constants_GPa(props.Z);
    const double b_P_iso = (props.type == LatticeType::DIAMOND || props.type == LatticeType::FCC)
                         ? (a0 / std::sqrt(2.0))
                         : ((props.type == LatticeType::HCP) ? a0 : (a0 * std::sqrt(3.0) / 2.0));
    const double lp_geom = 1.0 / (2.0 * M_PI * std::max(0.2, 1.0 - nu_val));
    const Vector3D u_axis = boundary.get_u_axis();
    const bool use_aniso = config.he_aniso_lp && (props.bonding == BondingType::METALLIC);

    struct PunchCandidate {
        Vector3D dir_samp{1.0, 0.0, 0.0};
        Vector3D burgers_samp{0.0, 0.0, 0.0};
        Vector3D slip_normal_samp{0.0, 0.0, 0.0};
        double b_mag_A{2.5};
        double mu_eff_eV_A3{0.4};
        double L_surf_A{1.0e9};
        double f_img{1.0};
        double P_lp_eV_A3{0.0};
        bool is_gb_core_sink{false};
        bool is_glissile{true};
        bool is_faulted{false};
    };

    auto append_grain_candidates = [&](
        const Matrix3x3& R_g,
        std::vector<PunchCandidate>& out_cands,
        bool filter_halfspace,
        const Vector3D& halfspace_normal
    ) {
        const double mu_easy_eV = ec.mu_easy_slip_GPa * GPA_TO_EV_A3;
        auto push_cand = [&](const Vector3D& d_crys, double b_mag, double mu_eV, const Vector3D& n_crys, bool gliss, bool fault) {
            Vector3D d_s = (R_g * d_crys).normalized();
            if (filter_halfspace && d_s.dot(halfspace_normal) < -0.15) return;
            PunchCandidate pc;
            pc.dir_samp = d_s;
            pc.burgers_samp = d_s * b_mag;
            pc.slip_normal_samp = (n_crys.length_squared() > 1e-9) ? (R_g * n_crys).normalized() : Vector3D{0.0, 0.0, 0.0};
            pc.b_mag_A = b_mag;
            pc.mu_eff_eV_A3 = std::max(1.0e-4, mu_eV);
            pc.is_glissile = gliss;
            pc.is_faulted = fault;
            out_cands.push_back(pc);
        };

        if (props.type == LatticeType::BCC) {
            const double b111 = 0.5 * std::sqrt(3.0) * a0;
            static const Vector3D dirs111[4] = {
                {1.0, 1.0, 1.0}, {-1.0, 1.0, 1.0}, {1.0, -1.0, 1.0}, {1.0, 1.0, -1.0}
            };
            for (const auto& d : dirs111) {
                Vector3D dn = d.normalized();
                Vector3D n_sl{-dn.y, dn.x, 0.0};
                if (n_sl.length_squared() < 1e-6) n_sl = {0.0, -dn.z, dn.y};
                push_cand(dn, b111, mu_easy_eV, n_sl.normalized(), true, false);
                push_cand(dn * -1.0, b111, mu_easy_eV, n_sl.normalized(), true, false);
            }
            // alpha-Fe secondary <100> branch at T >= 500 K with Dudarev elastic softening (0.76)
            if (props.Z == 26 && T_K >= 500.0) {
                static const Vector3D dirs100[3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
                for (const auto& d : dirs100) {
                    push_cand(d, a0, 0.76 * mu_easy_eV, d, false, false);
                    push_cand(d * -1.0, a0, 0.76 * mu_easy_eV, d, false, false);
                }
            }
        } else if (props.type == LatticeType::FCC) {
            const double b110 = a0 / std::sqrt(2.0);
            static const Vector3D dirs110[6] = {
                {1.0, 1.0, 0.0}, {1.0, -1.0, 0.0}, {1.0, 0.0, 1.0},
                {1.0, 0.0, -1.0}, {0.0, 1.0, 1.0}, {0.0, 1.0, -1.0}
            };
            for (const auto& d : dirs110) {
                Vector3D dn = d.normalized();
                Vector3D n_sl{1.0, 1.0, 1.0};
                if (std::abs(dn.dot(n_sl)) > 0.1) n_sl = {1.0, -1.0, 1.0};
                if (std::abs(dn.dot(n_sl)) > 0.1) n_sl = {1.0, 1.0, -1.0};
                push_cand(dn, b110, mu_easy_eV, n_sl.normalized(), true, false);
                push_cand(dn * -1.0, b110, mu_easy_eV, n_sl.normalized(), true, false);
            }
        } else if (props.type == LatticeType::HCP) {
            // Primary easy-glide prismatic {10-10}<11-20> <a> system (mu_eff = min(C44, C66) = 35 GPa in Ti!)
            const double mu_a_eV = std::min(ec.C44, ec.C66) * GPA_TO_EV_A3;
            static const Vector3D ba_dirs[3] = {
                {1.0, 0.0, 0.0},
                {0.5, 0.8660254037844386, 0.0},
                {-0.5, 0.8660254037844386, 0.0}
            };
            const Vector3D c_hat{0.0, 0.0, 1.0};
            for (const auto& d : ba_dirs) {
                Vector3D n_prism = d.cross(c_hat).normalized(); // {10-10} prismatic plane normal
                push_cand(d, a0, mu_a_eV, n_prism, true, false);
                push_cand(d * -1.0, a0, mu_a_eV, n_prism, true, false);
            }
            // Secondary high-barrier <c> / <c+a> branch (only opens at extreme overpressure)
            const double mu_c_eV = ec.C44 * GPA_TO_EV_A3;
            const double b_ca = std::sqrt((a0 * a0) / 3.0 + 0.25 * c0_hcp * c0_hcp);
            push_cand(c_hat, c0_hcp, mu_c_eV, c_hat, false, true);
            push_cand(c_hat * -1.0, c0_hcp, mu_c_eV, c_hat, false, true);
            for (const auto& d : ba_dirs) {
                Vector3D d_ca = (d * (a0 / std::sqrt(3.0)) + c_hat * (0.5 * c0_hcp)).normalized();
                push_cand(d_ca, b_ca, mu_c_eV, c_hat, false, true);
                push_cand(d_ca * -1.0, b_ca, mu_c_eV, c_hat, false, true);
            }
        }
    };

    std::vector<int32_t> bubble_cids;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.is_bubble() && c.he_atoms >= 3) {
            bubble_cids.push_back(cid);
        }
    }

    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int punch_events = 0;
    for (int32_t cid : bubble_cids) {
        if (!registry.get_all_clusters().count(cid)) continue;
        auto& c = registry.get_cluster(cid);
        int n_cur = c.size;
        int m_cur = c.he_atoms;
        Vector3D cpos = c.centroid;
        const bool is_gb = c.is_gb_bubble;
        const double cos_psi = is_gb ? std::clamp(std::cos(c.gb_dihedral_rad), -0.85, 0.85) : 0.0;
        const double fv_lens = is_gb ? std::max(0.02, 1.0 - 1.5 * cos_psi + 0.5 * cos_psi * cos_psi * cos_psi) : 1.0;
        const double inv_cbrt_fv = 1.0 / std::cbrt(fv_lens);
        const double depth_c = boundary.get_mass_depth_below_surface_A(cpos);

        if (!use_aniso) {
            // Bit-identical isotropic path for Silicon (DIAMOND) or --no-he-aniso-lp
            auto eval_lp_threshold = [&](int n_test, double& R_out) -> double {
                double V_t = static_cast<double>(std::max(1, n_test)) * omega;
                double R_eq = std::cbrt((3.0 * V_t) / (4.0 * M_PI));
                R_out = R_eq * inv_cbrt_fv;
                double t_lig = std::max(0.0, depth_c - R_out);
                double f_img = (t_lig < 3.0 * R_out) ? std::max(0.5, t_lig / std::max(1e-6, 3.0 * R_out)) : 1.0;
                double log_term = std::max(1.0, std::log(std::max(1.0, 8.0 * R_out / b_P_iso)) - 1.0);
                double p_disl = f_img * lp_geom * log_term * (mu_iso_eV_A3 * b_P_iso / R_out);
                return (2.0 * gamma_s / R_out) + p_disl;
            };

            double R0 = 0.0;
            double P_lp0 = eval_lp_threshold(n_cur, R0);
            auto eos0 = compute_he_eos(n_cur, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
            if (eos0.P_eV_A3 <= P_lp0) {
                c.bubble_pressure_GPa = eos0.P_GPa;
                continue;
            }

            int max_dn = std::max(4, 2 * m_cur);
            int delta_n = 0;
            double R_new = R0;
            for (int dn = 1; dn <= max_dn; ++dn) {
                double P_lp_t = eval_lp_threshold(n_cur + dn, R_new);
                auto eos_t = compute_he_eos(n_cur + dn, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
                delta_n = dn;
                if (eos_t.P_eV_A3 <= P_lp_t) break;
            }
            if (delta_n <= 0) continue;

            std::vector<int32_t> new_v_ids;
            new_v_ids.reserve(delta_n);
            for (int k = 0; k < delta_n; ++k) {
                new_v_ids.push_back(registry.add_defect(DefectType::VACANCY, cpos, 0.0));
            }
            registry.absorb_into_cluster(cid, new_v_ids);
            refresh_cluster_lenticular_dims(registry.get_cluster(cid), omega);

            double shell_r = R_new + 2.0 * a0;
            double phi0 = 2.0 * M_PI * u01(rng);
            double cos_th0 = -1.0 + 2.0 * u01(rng);
            double sin_th0 = std::sqrt(std::max(0.0, 1.0 - cos_th0 * cos_th0));
            Vector3D punch_dir{sin_th0 * std::cos(phi0), sin_th0 * std::sin(phi0), cos_th0};
            Vector3D loop_center = boundary.apply_boundary(cpos + punch_dir * shell_r);

            double h_surf = surf_field ? surf_field->get_height_A(loop_center) : 0.0;
            double u_loc = loop_center.dot(u_axis);
            if (u_loc < h_surf + 0.5 * a0) {
                loop_center += u_axis * ((h_surf + 0.5 * a0) - u_loc);
            }

            std::vector<int32_t> new_i_ids;
            new_i_ids.reserve(delta_n);
            for (int k = 0; k < delta_n; ++k) {
                double gphi = 2.39996322972865332 * static_cast<double>(k + 1);
                double uz = -1.0 + 2.0 * ((static_cast<double>(k) + 0.5) / static_cast<double>(delta_n));
                double st = std::sqrt(std::max(0.0, 1.0 - uz * uz));
                Vector3D off{st * std::cos(gphi), st * std::sin(gphi), uz};
                Vector3D ipos = boundary.apply_boundary(loop_center + off * (0.4 * a0));
                double h_i = surf_field ? surf_field->get_height_A(ipos) : 0.0;
                double u_i = ipos.dot(u_axis);
                if (u_i < h_i + 0.5 * a0) {
                    ipos += u_axis * ((h_i + 0.5 * a0) - u_i);
                }
                new_i_ids.push_back(registry.add_defect(DefectType::INTERSTITIAL, ipos, 0.0));
            }

            if (delta_n >= 8 && props.type == LatticeType::DIAMOND) {
                Vector3D b_frank = Vector3D{1.0, 1.0, 1.0}.normalized() * (a0 / std::sqrt(3.0));
                registry.create_cluster(DefectType::INTERSTITIAL, new_i_ids, b_frank, true, true, false, false, false, true);
            }

            auto eos_post = compute_he_eos(registry.get_cluster(cid).size, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
            registry.get_cluster(cid).bubble_pressure_GPa = eos_post.P_GPa;
            total_loop_punch_events++;
            total_punched_sias += delta_n;
            punch_events++;
            continue;
        }

        // =====================================================================
        // Phase M4: Crystallographic Anisotropic Loop Punching (BCC / FCC / HCP)
        // =====================================================================
        std::vector<PunchCandidate> cands;
        if (is_gb && poly_topo) {
            int gi = c.gb_grain_i;
            int gj = c.gb_grain_j;
            Vector3D n_gb = (c.gb_normal.length_squared() > 1e-9) ? c.gb_normal.normalized() : Vector3D{1.0, 0.0, 0.0};
            if (gi >= 0 && gi < poly_topo->num_grains() && poly_topo->get_seed(gi).is_active) {
                append_grain_candidates(poly_topo->get_seed(gi).R_g, cands, true, n_gb * -1.0);
            }
            if (gj >= 0 && gj < poly_topo->num_grains() && poly_topo->get_seed(gj).is_active) {
                append_grain_candidates(poly_topo->get_seed(gj).R_g, cands, true, n_gb);
            }
            // Direct GB-core interstitial injection channel when patch is not SIA-saturated
            if (gb_reg && c.gb_patch_id != INVALID_PATCH_ID && c.gb_patch_id < static_cast<uint32_t>(gb_reg->num_patches()) &&
                gb_reg->get_sink_efficiency_for_species(c.gb_patch_id, true, config.gb_sat_density_A2) > 0.05) {
                PunchCandidate gb_pc;
                gb_pc.is_gb_core_sink = true;
                gb_pc.b_mag_A = b_P_iso;
                gb_pc.mu_eff_eV_A3 = 0.85 * (ec.mu_easy_slip_GPa * GPA_TO_EV_A3);
                gb_pc.L_surf_A = 1.0e9;
                gb_pc.f_img = 1.0;
                gb_pc.is_glissile = false;
                cands.push_back(gb_pc);
            }
        } else {
            Matrix3x3 R_g = Matrix3x3::identity();
            if (poly_topo) {
                PolyVoxel vox = poly_topo->get_voxel_at(cpos);
                if (vox.grain_id < static_cast<uint16_t>(poly_topo->num_grains())) {
                    R_g = poly_topo->get_seed(vox.grain_id).R_g;
                }
            }
            append_grain_candidates(R_g, cands, false, {0.0, 0.0, 0.0});
        }
        if (cands.empty()) continue;

        auto eval_cand_threshold = [&](PunchCandidate& pc, int n_test, double& R_curv_out) -> double {
            double V_t = static_cast<double>(std::max(1, n_test)) * omega;
            double R_eq = std::cbrt((3.0 * V_t) / (4.0 * M_PI));
            R_curv_out = R_eq * inv_cbrt_fv;
            double L_surf = 1.0e9;
            if (!pc.is_gb_core_sink) {
                double dot_u = pc.dir_samp.dot(u_axis);
                if (dot_u < -1.0e-3) {
                    L_surf = std::max(0.0, depth_c - R_curv_out) / (-dot_u);
                }
            }
            pc.L_surf_A = L_surf;
            pc.f_img = (L_surf < 1.0e8) ? (1.0 - 0.5 * std::exp(-L_surf / std::max(1.0, 3.0 * R_curv_out))) : 1.0;
            double log_term = std::max(1.0, std::log(std::max(1.0, 8.0 * R_curv_out / pc.b_mag_A)) - 1.0);
            double p_disl = pc.f_img * lp_geom * log_term * (pc.mu_eff_eV_A3 * pc.b_mag_A / R_curv_out);
            pc.P_lp_eV_A3 = (2.0 * gamma_s / R_curv_out) + p_disl;
            return pc.P_lp_eV_A3;
        };

        double P_lp_min = 1.0e30;
        double R0_curv = 0.0;
        for (auto& pc : cands) {
            double r_tmp = 0.0;
            double p_th = eval_cand_threshold(pc, n_cur, r_tmp);
            R0_curv = r_tmp;
            if (p_th < P_lp_min) P_lp_min = p_th;
        }
        auto eos0 = compute_he_eos(n_cur, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
        if (eos0.P_eV_A3 <= P_lp_min) {
            c.bubble_pressure_GPa = eos0.P_GPa;
            continue;
        }

        // Boltzmann-weighted selection among lowest-threshold crystallographic slip directions
        const double kT_sel = std::max(0.025, kB * std::max(300.0, T_K));
        std::vector<double> weights(cands.size(), 0.0);
        double w_sum = 0.0;
        for (size_t idx = 0; idx < cands.size(); ++idx) {
            if (eos0.P_eV_A3 <= cands[idx].P_lp_eV_A3) continue;
            double dE_eV = (cands[idx].P_lp_eV_A3 - P_lp_min) * (4.0 * omega);
            double w = std::exp(-std::min(40.0, dE_eV / kT_sel));
            weights[idx] = w;
            w_sum += w;
        }
        size_t chosen_idx = 0;
        if (w_sum > 1.0e-18) {
            double pick = u01(rng) * w_sum;
            double acc = 0.0;
            for (size_t idx = 0; idx < cands.size(); ++idx) {
                acc += weights[idx];
                if (acc >= pick) {
                    chosen_idx = idx;
                    break;
                }
            }
        }
        PunchCandidate chosen = cands[chosen_idx];

        // Find minimum delta_n vacancies needed to relax P_He <= P_LP(chosen, R_new)
        int max_dn = std::max(4, 2 * m_cur);
        int delta_n = 0;
        double R_new_curv = R0_curv;
        for (int dn = 1; dn <= max_dn; ++dn) {
            double P_lp_t = eval_cand_threshold(chosen, n_cur + dn, R_new_curv);
            auto eos_t = compute_he_eos(n_cur + dn, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
            delta_n = dn;
            if (eos_t.P_eV_A3 <= P_lp_t) break;
        }
        if (delta_n <= 0) continue;

        // 1. Expand bubble cavity by +delta_n vacancies
        std::vector<int32_t> new_v_ids;
        new_v_ids.reserve(delta_n);
        for (int k = 0; k < delta_n; ++k) {
            new_v_ids.push_back(registry.add_defect(DefectType::VACANCY, cpos, 0.0));
        }
        registry.absorb_into_cluster(cid, new_v_ids);
        refresh_cluster_lenticular_dims(registry.get_cluster(cid), omega);

        // 2. Emit exact +delta_n host SIAs along chosen crystallographic slip cylinder / GB core
        if (chosen.is_gb_core_sink && gb_reg && c.gb_patch_id != INVALID_PATCH_ID) {
            gb_reg->absorb_interstitial_to_patch(c.gb_patch_id, delta_n);
            total_gb_core_punched_sias += delta_n;
        } else if (config.enable_surface_sink && chosen.is_glissile &&
                   chosen.L_surf_A <= (config.surface_image_capture_a0 + 2.0) * a0) {
            // Direct 1D glide escape of punched prismatic SIA loop onto free surface (adatom protrusion)
            Vector3D exit_pos = boundary.apply_boundary(cpos + chosen.dir_samp * chosen.L_surf_A);
            registry.add_surface_absorbed_interstitials(delta_n);
            if (surf_field) {
                surf_field->deposit_atom_flux(exit_pos, -static_cast<double>(delta_n), omega, config.surface_splat_sigma_A);
            }
            total_surface_escaped_punched_sias += delta_n;
        } else {
            double shell_r = std::max(R_new_curv, c.radius) + 2.0 * a0;
            Vector3D loop_center = boundary.apply_boundary(cpos + chosen.dir_samp * shell_r);
            double h_surf = surf_field ? surf_field->get_height_A(loop_center) : 0.0;
            double u_loc = loop_center.dot(u_axis);
            if (u_loc < h_surf + 0.5 * a0) {
                loop_center += u_axis * ((h_surf + 0.5 * a0) - u_loc);
            }

            // Build orthonormal plane perpendicular to chosen Burgers vector for disc-like prismatic loop placement
            Vector3D b_hat = chosen.dir_samp.normalized();
            Vector3D ref_v = (std::abs(b_hat.x) < 0.8) ? Vector3D{1.0, 0.0, 0.0} : Vector3D{0.0, 1.0, 0.0};
            Vector3D t1 = b_hat.cross(ref_v).normalized();
            Vector3D t2 = b_hat.cross(t1).normalized();
            double r_loop = std::sqrt((static_cast<double>(delta_n) * omega) / (M_PI * chosen.b_mag_A));

            std::vector<int32_t> new_i_ids;
            new_i_ids.reserve(delta_n);
            for (int k = 0; k < delta_n; ++k) {
                double ang = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(delta_n);
                double rad_k = 0.65 * r_loop;
                Vector3D ipos = boundary.apply_boundary(loop_center + (t1 * std::cos(ang) + t2 * std::sin(ang)) * rad_k);
                double h_i = surf_field ? surf_field->get_height_A(ipos) : 0.0;
                double u_i = ipos.dot(u_axis);
                if (u_i < h_i + 0.5 * a0) {
                    ipos += u_axis * ((h_i + 0.5 * a0) - u_i);
                }
                new_i_ids.push_back(registry.add_defect(DefectType::INTERSTITIAL, ipos, 0.0));
            }

            // Create explicit crystallographic glissile prismatic SIA loop when delta_n >= 4
            if (delta_n >= 4) {
                registry.create_cluster(
                    DefectType::INTERSTITIAL,
                    new_i_ids,
                    chosen.burgers_samp,
                    true,
                    true,
                    chosen.is_glissile,
                    false,
                    false,
                    chosen.is_faulted
                );
            }
        }

        auto eos_post = compute_he_eos(registry.get_cluster(cid).size, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
        registry.get_cluster(cid).bubble_pressure_GPa = eos_post.P_GPa;

        total_loop_punch_events++;
        total_punched_sias += delta_n;
        punch_events++;
    }
    return punch_events;
}

int HeliumKineticsManager::run_bubble_coalescence(PersistentDefectRegistry& registry) {
    const double d_coal = 1.0 * props.a0;
    int merged = 0;

    std::vector<int32_t> vac_cids;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.type == DefectType::VACANCY && c.size > 0 && !c.is_loop && !c.is_sft) {
            vac_cids.push_back(cid);
        }
    }
    std::sort(vac_cids.begin(), vac_cids.end());

    std::unordered_set<int32_t> dead;
    for (size_t i = 0; i < vac_cids.size(); ++i) {
        int32_t c1 = vac_cids[i];
        if (dead.count(c1) || !registry.get_all_clusters().count(c1)) continue;
        for (size_t j = i + 1; j < vac_cids.size(); ++j) {
            int32_t c2 = vac_cids[j];
            if (dead.count(c2) || !registry.get_all_clusters().count(c2)) continue;

            const auto& cl1 = registry.get_cluster(c1);
            const auto& cl2 = registry.get_cluster(c2);
            if (cl1.he_atoms <= 0 && cl2.he_atoms <= 0) continue;

            bool same_gb_facet = cl1.is_gb_bubble && cl2.is_gb_bubble &&
                                 cl1.gb_grain_i == cl2.gb_grain_i && cl1.gb_grain_j == cl2.gb_grain_j;
            double r1_eff = (same_gb_facet && cl1.lens_a_A > cl1.radius) ? cl1.lens_a_A : cl1.radius;
            double r2_eff = (same_gb_facet && cl2.lens_a_A > cl2.radius) ? cl2.lens_a_A : cl2.radius;
            double r_cut = r1_eff + r2_eff + d_coal;
            Vector3D disp = boundary.min_image_displacement(cl1.centroid, cl2.centroid);
            if (disp.length_squared() <= r_cut * r_cut) {
                int32_t keep = (cl1.size >= cl2.size) ? c1 : c2;
                int32_t drop = (cl1.size >= cl2.size) ? c2 : c1;
                auto& c_keep = registry.get_cluster(keep);
                auto& c_drop = registry.get_cluster(drop);

                if (!c_keep.is_gb_bubble && c_drop.is_gb_bubble) {
                    c_keep.is_gb_bubble = true;
                    c_keep.gb_patch_id = c_drop.gb_patch_id;
                    c_keep.gb_grain_i = c_drop.gb_grain_i;
                    c_keep.gb_grain_j = c_drop.gb_grain_j;
                    c_keep.gb_normal = c_drop.gb_normal;
                    c_keep.gb_dihedral_rad = c_drop.gb_dihedral_rad;
                }

                c_keep.he_atoms += c_drop.he_atoms;
                c_drop.he_atoms = 0; // Already transferred to c_keep

                // Transfer tracked elastic uplift key to surviving bubble without altering net surface volume
                auto el_it = bubble_el_vol_A3.find(drop);
                if (el_it != bubble_el_vol_A3.end()) {
                    auto& dst = bubble_el_vol_A3[keep];
                    dst.vol_A3 += el_it->second.vol_A3;
                    dst.pos_A = c_keep.centroid;
                    bubble_el_vol_A3.erase(el_it);
                }

                std::vector<int32_t> move_ids = c_drop.defect_ids;
                registry.absorb_into_cluster(keep, move_ids);
                refresh_cluster_lenticular_dims(registry.get_cluster(keep), registry.get_atomic_volume_A3());
                registry.remove_cluster(drop);
                dead.insert(drop);
                merged++;
                if (drop == c1) break;
            }
        }
    }
    return merged;
}

int HeliumKineticsManager::run_trap_mutation_step(
    PersistentDefectRegistry& registry,
    double T_K,
    SurfaceHeightField* surf_field,
    const PolyCrystalTopology* poly_topo,
    GrainBoundaryStateRegistry* gb_reg
) {
    if (!config.he_self_trapping || he_params.he_tm_bulk < 2) return 0;
    const double omega = registry.get_atomic_volume_A3();
    const double a0 = props.a0;
    const double curv_eV = he_params.get_curv_eV();
    const Vector3D u_axis = boundary.get_u_axis();
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    int tm_count = 0;
    for (auto& ic : int_he_clusters) {
        if (!ic.active || ic.m_he < 2) continue;

        double depth_c = boundary.get_depth_below_surface_A(ic.pos);
        if (depth_c < 0.0 && config.enable_surface_sink) {
            he_outgassed_surface += ic.m_he;
            ic.m_he = 0;
            ic.active = false;
            continue;
        }

        // Check GB proximity for two-tier GB nucleation:
        //   Tier 1: Consume existing GBPatchState::N_V_abs > 0 without emitting a bulk SIA
        //   Tier 2: When N_V_abs == 0 and m_he >= n_TM^GB, emit SIA directly into GB core (unless saturated)
        bool near_gb = false;
        uint32_t gb_pid = INVALID_PATCH_ID;
        NearestGBQueryResult gbq_tm;
        if (poly_topo && gb_reg) {
            gbq_tm = poly_topo->get_distance_to_nearest_gb(ic.pos);
            if (gbq_tm.found && gbq_tm.patch_id != INVALID_PATCH_ID && gbq_tm.d_offset_A <= 0.5 * config.gb_thickness_A) {
                const auto& pt = gb_reg->get_patch(gbq_tm.patch_id);
                double s_ratio = (config.gb_s_hagb_nm2 > 1e-6) ? (pt.s_gb_nm2 / config.gb_s_hagb_nm2) : 1.0;
                if (s_ratio > 0.30) {
                    near_gb = true;
                    gb_pid = gbq_tm.patch_id;
                }
            }
        }

        bool consume_gb_vac = false;
        int n_tm_loc = (depth_c < 15.0 && he_params.he_tm_surf >= 2) ? he_params.he_tm_surf : he_params.he_tm_bulk;
        if (near_gb && gb_pid != INVALID_PATCH_ID && gb_reg) {
            const auto& pt = gb_reg->get_patch(gb_pid);
            if (pt.N_V_abs > 0) {
                consume_gb_vac = true;
                n_tm_loc = 2; // Immediately nucleate on existing GB vacancy
            } else if (he_params.he_tm_gb >= 2) {
                n_tm_loc = he_params.he_tm_gb;
            }
        }

        if (ic.m_he < n_tm_loc) continue;

        // Nucleate size-1 vacancy bubble cluster He_m V_1
        Vector3D bpos = boundary.apply_boundary(ic.pos);
        double h_surf = surf_field ? surf_field->get_height_A(bpos) : 0.0;
        double u_loc = bpos.dot(u_axis);
        if (u_loc < h_surf + 0.5 * a0) {
            bpos += u_axis * ((h_surf + 0.5 * a0) - u_loc);
        }
        int32_t vid = registry.add_defect(DefectType::VACANCY, bpos, 0.0);
        int32_t new_cid = registry.create_cluster(DefectType::VACANCY, {vid});
        if (new_cid < 0) {
            registry.remove_defect(vid);
            continue;
        }
        auto& cl = registry.get_cluster(new_cid);
        cl.he_atoms = ic.m_he;
        if (near_gb && gb_pid != INVALID_PATCH_ID) {
            anchor_gb_bubble_metadata(cl, gb_pid, gbq_tm.grain_i, gbq_tm.grain_j, gbq_tm.plane_normal, omega, gb_reg);
        } else {
            refresh_cluster_lenticular_dims(cl, omega);
        }
        auto eos_init = compute_he_eos(1, ic.m_he, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
        cl.bubble_pressure_GPa = eos_init.P_GPa;

        // Host mass conservation partner:
        //   Tier 1 GB: transfer 1 vacancy from GBPatchState::N_V_abs (Delta(V_bulk + V_GB) == 0, no SIA emitted)
        //   Tier 2 GB: absorb +1 SIA into GB core unless saturated (Delta(V_tot - I_tot) == 0)
        //   Near-surface / Bulk: push +1 SIA to free surface (image capture) or 2*a0 shell inside solid
        if (consume_gb_vac && gb_reg && gb_pid != INVALID_PATCH_ID) {
            gb_reg->get_patch(gb_pid).N_V_abs -= 1;
        } else if (near_gb && gb_reg && gb_pid != INVALID_PATCH_ID &&
                   gb_reg->get_sink_efficiency_for_species(gb_pid, true, config.gb_sat_density_A2) > 0.05) {
            gb_reg->absorb_interstitial_to_patch(gb_pid, 1);
        } else if (config.enable_surface_sink && depth_c <= config.surface_image_capture_a0 * a0) {
            registry.add_surface_absorbed_interstitials(1);
            if (surf_field) {
                surf_field->deposit_atom_flux(bpos, -1.0, omega, config.surface_splat_sigma_A);
            }
        } else {
            double phi0 = 2.0 * M_PI * u01(rng);
            double cos_th0 = -1.0 + 2.0 * u01(rng);
            double sin_th0 = std::sqrt(std::max(0.0, 1.0 - cos_th0 * cos_th0));
            Vector3D push_dir{sin_th0 * std::cos(phi0), sin_th0 * std::sin(phi0), cos_th0};
            Vector3D ipos = boundary.apply_boundary(bpos + push_dir * (2.0 * a0));
            double h_i = surf_field ? surf_field->get_height_A(ipos) : 0.0;
            double u_i = ipos.dot(u_axis);
            if (u_i < h_i + 0.5 * a0) {
                ipos += u_axis * ((h_i + 0.5 * a0) - u_i);
            }
            registry.add_defect(DefectType::INTERSTITIAL, ipos, 0.0);
        }

        ic.m_he = 0;
        ic.active = false;
        total_trap_mutation_events++;
        tm_count++;
    }

    int_he_clusters.erase(
        std::remove_if(int_he_clusters.begin(), int_he_clusters.end(), [](const InterstitialHeCluster& c) { return !c.active || c.m_he <= 0; }),
        int_he_clusters.end()
    );
    return tm_count;
}

int HeliumKineticsManager::run_gb_he_segregation_kinetics(
    PersistentDefectRegistry& registry,
    double delta_t_s,
    double T_K,
    SurfaceHeightField* surf_field,
    const PolyCrystalTopology* poly_topo,
    GrainBoundaryStateRegistry* gb_reg
) {
    if (!poly_topo || !gb_reg || delta_t_s <= 1.0e-18 || T_K <= 1.0) return 0;

    const double kB = 8.617333262e-5;
    const double omega = registry.get_atomic_volume_A3();
    const double a0 = props.a0;
    const double curv_eV = he_params.get_curv_eV();
    const Vector3D u_axis = boundary.get_u_axis();
    const bool self_trap_active = config.he_self_trapping && (he_params.he_tm_bulk >= 2) && (he_params.he_eb_he2_eV > 0.0);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Reconcile scalar he_in_gb against exact patch sum
    he_in_gb = gb_reg->get_total_segregated_he();
    if (he_in_gb <= 0) return 0;

    // 1. Reversible thermal re-solution from GB patches back into bulk mobile He at high T or weak-segregation cusps
    constexpr double NU0_SEG = 1.0e13;
    for (auto& pt : gb_reg->get_patches()) {
        if (pt.he_atoms_seg <= 0) continue;
        double s_ratio = (config.gb_s_hagb_nm2 > 1e-6) ? std::clamp(pt.s_gb_nm2 / config.gb_s_hagb_nm2, 0.0, 1.5) : 1.0;
        double e_seg = he_params.he_gb_seg_eV * s_ratio;
        double arg = -(e_seg + he_params.he_em_eV) / (kB * T_K);
        if (arg > -70.0) {
            double rate = NU0_SEG * std::exp(arg);
            double p_rel = 1.0 - std::exp(-std::min(60.0, rate * delta_t_s));
            int32_t m_rel = std::min(pt.he_atoms_seg, stochastic_round(static_cast<double>(pt.he_atoms_seg) * p_rel));
            if (m_rel > 0) {
                pt.he_atoms_seg -= m_rel;
                he_in_gb -= m_rel;
                for (int32_t k = 0; k < m_rel; ++k) {
                    mobile_he.push_back(MobileHeAtom{boundary.apply_boundary(pt.centroid), true});
                }
            }
        }
    }

    // 2. Map active GB bubbles by owning patch and facet
    std::unordered_map<uint32_t, int32_t> patch_to_gb_bub;
    std::unordered_map<uint32_t, std::vector<int32_t>> facet_to_gb_bubs;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.type == DefectType::VACANCY && c.size > 0 && !c.is_loop && !c.is_sft && c.is_gb_bubble) {
            if (c.gb_patch_id != INVALID_PATCH_ID) patch_to_gb_bub[c.gb_patch_id] = cid;
            if (c.gb_grain_i >= 0 && c.gb_grain_j >= 0) {
                uint32_t fk = GrainBoundaryStateRegistry::make_facet_key(c.gb_grain_i, c.gb_grain_j);
                facet_to_gb_bubs[fk].push_back(cid);
            }
        }
    }

    int nucleated_gb_bubbles = 0;
    auto run_patch_feed_and_nucleation = [&]() {
        for (auto& pt : gb_reg->get_patches()) {
            if (pt.he_atoms_seg <= 0) continue;

            // Feed existing GB bubble on the same patch or nearby on the same facet
            int32_t target_cid = -1;
            auto pit = patch_to_gb_bub.find(pt.patch_id);
            if (pit != patch_to_gb_bub.end() && registry.get_all_clusters().count(pit->second)) {
                target_cid = pit->second;
            } else {
                uint32_t fk = GrainBoundaryStateRegistry::make_facet_key(pt.grain_i, pt.grain_j);
                auto fit = facet_to_gb_bubs.find(fk);
                if (fit != facet_to_gb_bubs.end()) {
                    double best_d2 = 1.0e30;
                    for (int32_t cand_cid : fit->second) {
                        if (!registry.get_all_clusters().count(cand_cid)) continue;
                        const auto& cl = registry.get_cluster(cand_cid);
                        double r_cap = std::max(cl.lens_a_A, cl.radius) + 0.75 * std::sqrt(std::max(16.0, pt.area_A2));
                        double d2 = boundary.min_image_displacement(pt.centroid, cl.centroid).length_squared();
                        if (d2 <= r_cap * r_cap && d2 < best_d2) {
                            best_d2 = d2;
                            target_cid = cand_cid;
                        }
                    }
                }
            }
            if (target_cid >= 0) {
                auto& cl = registry.get_cluster(target_cid);
                int32_t m_tr = pt.he_atoms_seg;
                cl.he_atoms += m_tr;
                pt.he_atoms_seg = 0;
                he_in_gb -= m_tr;
                continue;
            }

            // Two-Tier GB Lenticular Bubble Nucleation:
            //   Tier 1: N_V_abs > 0 -> directly consume 1 absorbed GB vacancy (NO SIA emitted!)
            //   Tier 2: N_V_abs == 0 & he_atoms_seg >= n_TM^GB (HAGB) -> GB-core Trap Mutation (absorb_interstitial_to_patch(1))
            double s_ratio = (config.gb_s_hagb_nm2 > 1e-6) ? std::clamp(pt.s_gb_nm2 / config.gb_s_hagb_nm2, 0.0, 1.5) : 1.0;
            bool tier1_vac = (pt.N_V_abs > 0);
            int n_tm_gb = std::max(2, he_params.he_tm_gb);
            bool tier2_tm = (!tier1_vac) && self_trap_active && (s_ratio > 0.30) && (pt.he_atoms_seg >= n_tm_gb);
            if (!tier1_vac && !tier2_tm) continue;

            Vector3D bpos = boundary.apply_boundary(pt.centroid);
            double h_surf = surf_field ? surf_field->get_height_A(bpos) : 0.0;
            double u_loc = bpos.dot(u_axis);
            if (u_loc < h_surf + 0.5 * a0) {
                bpos += u_axis * ((h_surf + 0.5 * a0) - u_loc);
            }

            Vector3D gb_norm{1.0, 0.0, 0.0};
            if (pt.grain_i >= 0 && pt.grain_i < poly_topo->num_grains() &&
                pt.grain_j >= 0 && pt.grain_j < poly_topo->num_grains()) {
                Vector3D sd = poly_topo->apply_pbc_displacement(poly_topo->get_seed(pt.grain_i).pos, poly_topo->get_seed(pt.grain_j).pos);
                if (sd.length_squared() > 1e-9) gb_norm = sd.normalized();
            }

            int32_t vid = registry.add_defect(DefectType::VACANCY, bpos, 0.0);
            int32_t new_cid = registry.create_cluster(DefectType::VACANCY, {vid});
            if (new_cid < 0) {
                registry.remove_defect(vid);
                continue;
            }
            int32_t m_tr = pt.he_atoms_seg;
            pt.he_atoms_seg = 0;
            he_in_gb -= m_tr;

            auto& cl = registry.get_cluster(new_cid);
            cl.he_atoms = m_tr;
            anchor_gb_bubble_metadata(cl, pt.patch_id, pt.grain_i, pt.grain_j, gb_norm, omega, gb_reg);
            auto eos_init = compute_he_eos(1, m_tr, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
            cl.bubble_pressure_GPa = eos_init.P_GPa;

            if (tier1_vac) {
                pt.N_V_abs -= 1; // Exact Delta(V_bulk + V_GB) == (+1) + (-1) == 0
                total_gb_vac_fed += 1;
            } else {
                total_trap_mutation_events++;
                if (gb_reg->get_sink_efficiency_for_species(pt.patch_id, true, config.gb_sat_density_A2) > 0.05) {
                    gb_reg->absorb_interstitial_to_patch(pt.patch_id, 1); // Exact Delta(V_tot - I_tot) == 0
                } else {
                    Vector3D ipos = boundary.apply_boundary(bpos + gb_norm * (2.0 * a0));
                    double h_i = surf_field ? surf_field->get_height_A(ipos) : 0.0;
                    double u_i = ipos.dot(u_axis);
                    if (u_i < h_i + 0.5 * a0) ipos += u_axis * ((h_i + 0.5 * a0) - u_i);
                    registry.add_defect(DefectType::INTERSTITIAL, ipos, 0.0);
                }
            }

            patch_to_gb_bub[pt.patch_id] = new_cid;
            uint32_t fk = GrainBoundaryStateRegistry::make_facet_key(pt.grain_i, pt.grain_j);
            facet_to_gb_bubs[fk].push_back(new_cid);
            nucleated_gb_bubbles++;
        }
    };

    // Pass A: Instantaneous local capture & Two-Tier nucleation on already-coincident GB patches
    run_patch_feed_and_nucleation();

    // 3. 2D In-GB fast pipe diffusion, surface-outcrop short-circuit outgassing & 2D in-facet He-He encounter
    const double em_gb = 0.70 * he_params.he_em_eV;
    const double arg_gb = -em_gb / (kB * T_K);
    const double D_he_gb = (arg_gb > -80.0) ? (he_params.he_d0_A2_s * std::exp(arg_gb)) : 0.0;
    const double patch_size = std::max(6.0, std::sqrt(std::max(16.0, config.gb_thickness_A * config.gb_thickness_A * 4.0)));
    auto is_surface_outcrop = [&](const Vector3D& pos_p) -> bool {
        if (!config.enable_surface_sink) return false;
        double d_s = boundary.get_depth_below_surface_A(pos_p);
        return d_s <= std::max(config.gb_thickness_A, 1.5 * a0);
    };
    int32_t out_from_gb = gb_reg->diffuse_segregated_he_in_facets(D_he_gb, delta_t_s, patch_size, is_surface_outcrop, rng);
    if (out_from_gb > 0) {
        he_in_gb -= out_from_gb;
        he_outgassed_surface += out_from_gb;
    }

    // 2D in-facet He-He attractive encounter on HAGB facets holding >= n_TM^GB dispersed segregated He
    if (self_trap_active && D_he_gb > 1.0e-25) {
        const int n_tm_gb = std::max(2, he_params.he_tm_gb);
        for (const auto& [fk, facet] : gb_reg->get_facets()) {
            (void)fk;
            double s_ratio = (config.gb_s_hagb_nm2 > 1e-6) ? (facet.s_gb_nm2 / config.gb_s_hagb_nm2) : 1.0;
            if (s_ratio <= 0.30 || facet.patch_ids.size() < 2) continue;
            int64_t f_he = 0;
            uint32_t anchor_pid = INVALID_PATCH_ID;
            for (uint32_t pid : facet.patch_ids) {
                if (pid < static_cast<uint32_t>(gb_reg->num_patches())) {
                    int32_t mh = gb_reg->get_patch(pid).he_atoms_seg;
                    if (mh > 0) {
                        f_he += mh;
                        if (anchor_pid == INVALID_PATCH_ID) anchor_pid = pid;
                    }
                }
            }
            if (f_he < n_tm_gb || anchor_pid == INVALID_PATCH_ID) continue;
            double p_meet = 1.0 - std::exp(-std::min(60.0, (4.0 * D_he_gb * delta_t_s) / std::max(100.0, facet.area_A2)));
            if (u01(rng) < p_meet) {
                // Gather segregated He on this facet onto anchor_pid (exact integer transfer)
                for (uint32_t pid : facet.patch_ids) {
                    if (pid == anchor_pid || pid >= static_cast<uint32_t>(gb_reg->num_patches())) continue;
                    int32_t mh = gb_reg->get_patch(pid).he_atoms_seg;
                    if (mh > 0) {
                        gb_reg->get_patch(pid).he_atoms_seg = 0;
                        gb_reg->get_patch(anchor_pid).he_atoms_seg += mh;
                    }
                }
            }
        }
    }

    // Pass B: Nucleate / feed after 2D in-facet transport & He-He encounter
    run_patch_feed_and_nucleation();

    he_in_gb = gb_reg->get_total_segregated_he();
    return nucleated_gb_bubbles;
}

int HeliumKineticsManager::feed_gb_bubbles_from_patches(
    PersistentDefectRegistry& registry,
    double T_K,
    GrainBoundaryStateRegistry* gb_reg
) {
    if (!gb_reg) return 0;
    const double omega = registry.get_atomic_volume_A3();
    const double gamma_s = he_params.he_gamma_s_eV_A2;
    const double curv_eV = he_params.get_curv_eV();
    int total_fed = 0;

    std::vector<int32_t> gb_cids;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.is_bubble() && c.is_gb_bubble && c.gb_patch_id != INVALID_PATCH_ID &&
            c.gb_patch_id < static_cast<uint32_t>(gb_reg->num_patches())) {
            gb_cids.push_back(cid);
        }
    }

    for (int32_t cid : gb_cids) {
        if (!registry.get_all_clusters().count(cid)) continue;
        auto& c = registry.get_cluster(cid);
        auto& pt = gb_reg->get_patch(c.gb_patch_id);
        if (pt.N_V_abs <= 0) continue;

        double cos_psi = std::clamp(std::cos(c.gb_dihedral_rad), -0.85, 0.85);
        double fv = std::max(0.02, 1.0 - 1.5 * cos_psi + 0.5 * cos_psi * cos_psi * cos_psi);
        double inv_cbrt_fv = 1.0 / std::cbrt(fv);

        int dn_feed = 0;
        while (pt.N_V_abs - dn_feed > 0) {
            int n_try = c.size + dn_feed;
            auto eos = compute_he_eos(n_try, c.he_atoms, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
            double R_curv = eos.R_A * inv_cbrt_fv;
            double P_lap_gb = 2.0 * gamma_s / std::max(1.0, R_curv);
            if (eos.P_eV_A3 <= P_lap_gb) break;
            dn_feed++;
        }
        if (dn_feed > 0) {
            pt.N_V_abs -= dn_feed;
            std::vector<int32_t> v_ids;
            v_ids.reserve(dn_feed);
            for (int k = 0; k < dn_feed; ++k) {
                v_ids.push_back(registry.add_defect(DefectType::VACANCY, c.centroid, 0.0));
            }
            registry.absorb_into_cluster(cid, v_ids);
            refresh_cluster_lenticular_dims(registry.get_cluster(cid), omega);
            total_fed += dn_feed;
            total_gb_vac_fed += dn_feed;
        }
    }
    return total_fed;
}

void HeliumKineticsManager::sync_after_gb_rebake(
    PersistentDefectRegistry& registry,
    const PolyCrystalTopology* poly_topo,
    GrainBoundaryStateRegistry* gb_reg
) {
    if (!poly_topo || !gb_reg) return;
    const double omega = registry.get_atomic_volume_A3();

    // 1. Drain any stranded GB He released when a grain dissolved with zero remaining active neighbor patches
    auto stranded = gb_reg->drain_stranded_he();
    for (const auto& st : stranded) {
        if (st.count <= 0) continue;
        Vector3D p = boundary.apply_boundary(st.pos);
        for (int32_t k = 0; k < st.count; ++k) {
            mobile_he.push_back(MobileHeAtom{p, true});
        }
    }
    he_in_gb = gb_reg->get_total_segregated_he();

    // 2. Re-project surviving GB bubbles onto updated Laguerre hyperplanes (detach cleanly to spherical bulk if GB migrated away)
    for (const auto& [cid, c_const] : registry.get_all_clusters()) {
        if (!c_const.is_gb_bubble) continue;
        auto& c = registry.get_cluster(cid);
        auto gbq = poly_topo->get_distance_to_nearest_gb(c.centroid);
        double detach_tol = 0.5 * config.gb_thickness_A + std::max(props.a0, c.lens_c_A);
        if (!gbq.found || gbq.patch_id == INVALID_PATCH_ID || gbq.d_offset_A > detach_tol) {
            c.is_gb_bubble = false;
            c.gb_patch_id = INVALID_PATCH_ID;
            c.gb_grain_i = -1;
            c.gb_grain_j = -1;
            c.gb_normal = {0.0, 0.0, 0.0};
            c.gb_dihedral_rad = M_PI * 0.5;
            refresh_cluster_lenticular_dims(c, omega);
        } else {
            anchor_gb_bubble_metadata(c, gbq.patch_id, gbq.grain_i, gbq.grain_j, gbq.plane_normal, omega, gb_reg);
        }
    }
}

double HeliumKineticsManager::compute_gb_bubble_coverage_fraction(
    const PersistentDefectRegistry& registry,
    const PolyCrystalTopology* poly_topo,
    const GrainBoundaryStateRegistry* gb_reg
) const {
    if (!poly_topo || !gb_reg) return 0.0;
    double sum_bubble_area = 0.0;
    double max_bub_depth = 50.0;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        (void)cid;
        if (c.type != DefectType::VACANCY || c.size <= 0 || c.is_loop || c.is_sft || !c.is_gb_bubble) continue;
        if (c.he_atoms <= 0 && c.size < 4) continue;
        double a_eff = (c.lens_a_A > 1e-6) ? c.lens_a_A : c.radius;
        sum_bubble_area += M_PI * a_eff * a_eff;
        max_bub_depth = std::max(max_bub_depth, boundary.get_depth_below_surface_A(c.centroid) + 20.0);
    }
    if (sum_bubble_area <= 0.0) return 0.0;

    double sum_gb_area = 0.0;
    const Vector3D u_axis = boundary.get_u_axis();
    for (const auto& pt : gb_reg->get_patches()) {
        if (pt.grain_i < 0 || pt.grain_j < 0 ||
            pt.grain_i >= poly_topo->num_grains() || pt.grain_j >= poly_topo->num_grains()) continue;
        if (!poly_topo->get_seed(pt.grain_i).is_active || !poly_topo->get_seed(pt.grain_j).is_active) continue;
        double d_p = pt.centroid.dot(u_axis);
        if (d_p >= 0.0 && d_p <= max_bub_depth) {
            sum_gb_area += pt.area_A2;
        }
    }
    if (sum_gb_area <= 1.0e-6) return 0.0;
    return std::min(1.0, sum_bubble_area / sum_gb_area);
}

void HeliumKineticsManager::refresh_pressures_and_elastic_swelling(
    PersistentDefectRegistry& registry,
    double T_K,
    SurfaceHeightField* surf_field
) {
    const double omega = registry.get_atomic_volume_A3();
    const double gamma_s = he_params.he_gamma_s_eV_A2;
    const double mu_shear = MaterialDatabase::get_shear_modulus_eV_A3(props);
    const double nu_val = MaterialDatabase::get_poisson_ratio(props);
    const double curv_eV = he_params.get_curv_eV();
    const double el_coeff = (3.0 * (1.0 - nu_val)) / std::max(1e-6, 2.0 * mu_shear);

    // Clean up any vanished bubble keys from elastic swelling map
    for (auto it = bubble_el_vol_A3.begin(); it != bubble_el_vol_A3.end(); ) {
        auto cit = registry.get_all_clusters().find(it->first);
        if (cit == registry.get_all_clusters().end() || !cit->second.is_bubble()) {
            it = bubble_el_vol_A3.erase(it);
        } else {
            ++it;
        }
    }

    for (const auto& [cid, c_const] : registry.get_all_clusters()) {
        if (c_const.type != DefectType::VACANCY) continue;
        auto& c = registry.get_cluster(cid);
        if (c.he_atoms <= 0) {
            c.bubble_pressure_GPa = 0.0;
            bubble_el_vol_A3.erase(cid);
            continue;
        }
        auto eos = compute_he_eos(c.size, c.he_atoms, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
        c.bubble_pressure_GPa = eos.P_GPa;
        refresh_cluster_lenticular_dims(c, omega);

        if (config.he_elastic_swelling && surf_field) {
            double R_lap = eos.R_A;
            if (c.is_gb_bubble) {
                double cos_psi = std::clamp(std::cos(c.gb_dihedral_rad), -0.85, 0.85);
                double fv = std::max(0.02, 1.0 - 1.5 * cos_psi + 0.5 * cos_psi * cos_psi * cos_psi);
                R_lap = eos.R_A / std::cbrt(fv);
            }
            double P_laplace = 2.0 * gamma_s / std::max(1.0, R_lap);
            double dP_over = std::max(0.0, eos.P_eV_A3 - P_laplace);
            // Cap elastic strain contribution at physical 25% of cavity volume to stay in linear elasticity
            double target_el_vol = std::min(0.25 * eos.V_cav_A3, el_coeff * dP_over * eos.V_cav_A3);
            if (target_el_vol > 1e-15) {
                bubble_el_vol_A3[cid] = BubbleElasticEntry{target_el_vol, c.centroid};
            } else {
                bubble_el_vol_A3.erase(cid);
            }
        }
    }

    // Rebuild elastic_dome_heights from scratch over active bubbles (zero centroid-drift dipoles, exact volume)
    rebuild_bubble_elastic_dome(registry, surf_field);
}

int64_t HeliumKineticsManager::advance_helium_kinetics(
    PersistentDefectRegistry& registry,
    double delta_t_s,
    double T_K,
    double active_depth_A,
    AmorphizationField* amorph_field,
    SurfaceHeightField* surf_field,
    const PolyCrystalTopology* poly_topo,
    GrainBoundaryStateRegistry* gb_reg
) {
    sync_released_he(registry, amorph_field);
    if (!beam_active_for_he && !unsettled_pair_slot_by_bin.empty()) {
        flush_unsettled_pair_slots_to_mobile();
        dimer_hazard_by_bin.clear();
    }
    sweep_he_above_surface(surf_field);
    if (delta_t_s <= 1.0e-18 || T_K <= 1.0) {
        refresh_pressures_and_elastic_swelling(registry, T_K, surf_field);
        return 0;
    }

    int64_t outgassed_before = he_outgassed_surface;
    const double kB = 8.617333262e-5;
    const double omega = registry.get_atomic_volume_A3();
    const double a0 = props.a0;
    const double curv_eV = he_params.get_curv_eV();
    const Vector3D u_axis = boundary.get_u_axis();
    const bool self_trap_active = config.he_self_trapping && (he_params.he_tm_bulk >= 2) && (he_params.he_eb_he2_eV > 0.0);

    // =========================================================================
    // Step H-A (STRICTLY FIRST): Athermal Shallow Cap Rupture & Loop Punching
    // Prevents spurious room-temperature gas leakage before mechanical relaxation
    // =========================================================================
    run_shallow_cap_rupture(registry, T_K, surf_field);
    if (poly_topo && gb_reg) {
        feed_gb_bubbles_from_patches(registry, T_K, gb_reg);
    }
    run_bubble_loop_punching(registry, T_K, surf_field, poly_topo, gb_reg);

    // =========================================================================
    // Step H-B0-GB (Phase M3): Polycrystalline GB Segregation, 2D Pipe Diffusion,
    //                          Outcrop Outgassing & Two-Tier Lenticular Nucleation
    // =========================================================================
    if (poly_topo && gb_reg) {
        run_gb_he_segregation_kinetics(registry, delta_t_s, T_K, surf_field, poly_topo, gb_reg);
    }

    // =========================================================================
    // Step H-B0 (Phase M2): Interstitial He_k Thermal Dissociation, Reaction-
    //                       Diffusion Mobility (He_2/He_3) & Trap Mutation
    // =========================================================================
    const double D_he = get_D_he_A2_s(T_K, he_params);
    const double area = std::max(100.0, boundary.get_control_area_A2());
    const double depth_eff = std::max(50.0, active_depth_A);
    const double V_kin = area * depth_eff;
    const double r_he_v = 1.8 * MaterialDatabase::get_nearest_neighbor_A(props); // ~4.23 A in Si
    const double r_he_he = 2.5 * a0; // Long-range elastic He-He capture radius in metals (Becquart 2006)
    const double r_he_cap_pad = 0.5 * a0;
    const Vector3D v_axis = boundary.get_v_axis();
    const Vector3D w_axis = boundary.get_w_axis();
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> n01(0.0, 1.0);

    if (self_trap_active && !int_he_clusters.empty()) {
        // Pre-collect vacancy/bubble sinks so mobile He_2/He_3 clusters undergo proper
        // reaction-diffusion competition (He_k + V -> He_k V) instead of bypassing vacancies.
        struct VacSinkH0 {
            bool is_cluster{false};
            int32_t id{-1};
            double u_depth{0.0};
            double weight_base{1.0};
        };
        std::vector<VacSinkH0> vac_sinks_h0;
        double k2_vac_h0 = 0.0;
        for (const auto& [cid, c] : registry.get_all_clusters()) {
            if (c.type != DefectType::VACANCY || c.size <= 0 || c.is_loop || c.is_sft) continue;
            double R_cap = std::max(r_he_v, c.radius + r_he_cap_pad);
            double w = 4.0 * M_PI * R_cap;
            k2_vac_h0 += w / V_kin;
            vac_sinks_h0.push_back(VacSinkH0{true, cid, c.centroid.dot(u_axis), w});
        }
        for (const auto& d : registry.get_all_defects()) {
            if (!d.active || d.type != DefectType::VACANCY || d.cluster_id >= 0) continue;
            double w = 4.0 * M_PI * r_he_v;
            k2_vac_h0 += w / V_kin;
            vac_sinks_h0.push_back(VacSinkH0{false, d.id, d.pos.dot(u_axis), w});
        }
        std::unordered_map<int32_t, int32_t> promoted_vac_h0;

        constexpr double NU0_DISS = 1.0e13;
        for (auto& ic : int_he_clusters) {
            if (!ic.active || ic.m_he < 2) continue;

            // 1. Semi-implicit thermal dissociation He_k -> He_{k-1} + He_1
            int n_sub = std::clamp(static_cast<int>(ic.m_he), 4, 16);
            double dt_sub = delta_t_s / static_cast<double>(n_sub);
            for (int s = 0; s < n_sub && ic.active && ic.m_he >= 2; ++s) {
                double eb_k = (ic.m_he == 2) ? he_params.he_eb_he2_eV : he_params.he_eb_cluster_eV;
                double arg = -(eb_k + he_params.he_em_eV) / (kB * T_K);
                if (arg < -80.0) break;
                double rate = NU0_DISS * std::exp(arg);
                double p_drop = 1.0 - std::exp(-std::min(60.0, rate * dt_sub));
                if (u01(rng) < p_drop) {
                    if (ic.m_he == 2) {
                        mobile_he.push_back(MobileHeAtom{ic.pos, true});
                        mobile_he.push_back(MobileHeAtom{ic.pos, true});
                        ic.m_he = 0;
                        ic.active = false;
                    } else {
                        ic.m_he -= 1;
                        mobile_he.push_back(MobileHeAtom{ic.pos, true});
                    }
                }
            }
            if (!ic.active || ic.m_he < 2) continue;

            // 2. Exact 1D reaction-diffusion competition for mobile small clusters He_2, He_3
            if (ic.m_he <= 3) {
                double em_k = he_params.he_em_eV + 0.15 * static_cast<double>(ic.m_he - 1);
                double arg_m = -em_k / (kB * T_K);
                double D_k = (arg_m > -80.0) ? (he_params.he_d0_A2_s * std::pow(static_cast<double>(ic.m_he), -1.5) * std::exp(arg_m)) : 0.0;
                double D_dt_k = D_k * delta_t_s;
                if (D_dt_k > 1.0e-18) {
                    double x_surf_k = boundary.get_depth_below_surface_A(ic.pos);
                    double p_out_k = 0.0, p_surv_k = 1.0, p_cap_k = 0.0;
                    eval_1d_reaction_diffusion_probs(
                        x_surf_k, k2_vac_h0, D_dt_k, config.enable_surface_sink,
                        p_out_k, p_surv_k, p_cap_k
                    );

                    double u_branch = u01(rng);
                    if (u_branch < p_out_k) {
                        he_outgassed_surface += ic.m_he;
                        ic.m_he = 0;
                        ic.active = false;
                        continue;
                    }
                    if (u_branch < p_out_k + p_cap_k && !vac_sinks_h0.empty()) {
                        // Atomic capture of all ic.m_he atoms by depth-localized vacancy/bubble sink (He_k + V -> He_k V)
                        double u_ic = ic.pos.dot(u_axis);
                        double L_diff_k = std::sqrt(2.0 * D_dt_k);
                        double z_scale_k = std::max(25.0, std::min(L_diff_k, 150.0));
                        double w_sum_k = 0.0;
                        std::vector<double> w_loc_k(vac_sinks_h0.size(), 0.0);
                        for (size_t si = 0; si < vac_sinks_h0.size(); ++si) {
                            double du_s = std::abs(u_ic - vac_sinks_h0[si].u_depth);
                            w_loc_k[si] = vac_sinks_h0[si].weight_base * std::exp(-std::min(20.0, du_s / z_scale_k));
                            w_sum_k += w_loc_k[si];
                        }
                        if (w_sum_k > 1.0e-18) {
                            double pick = u01(rng) * w_sum_k;
                            size_t chosen = vac_sinks_h0.size() - 1;
                            double acc = 0.0;
                            for (size_t si = 0; si < vac_sinks_h0.size(); ++si) {
                                acc += w_loc_k[si];
                                if (acc >= pick) {
                                    chosen = si;
                                    break;
                                }
                            }
                            const auto& sk = vac_sinks_h0[chosen];
                            bool captured = false;
                            if (sk.is_cluster && registry.get_all_clusters().count(sk.id)) {
                                auto& c = registry.get_cluster(sk.id);
                                c.he_atoms += ic.m_he;
                                c.is_loop = false;
                                c.is_glissile = false;
                                captured = true;
                            } else if (!sk.is_cluster) {
                                int32_t vid = sk.id;
                                auto pit = promoted_vac_h0.find(vid);
                                if (pit != promoted_vac_h0.end() && registry.get_all_clusters().count(pit->second)) {
                                    registry.get_cluster(pit->second).he_atoms += ic.m_he;
                                    captured = true;
                                } else if (vid >= 0 && vid < static_cast<int32_t>(registry.get_all_defects().size())) {
                                    const auto& vd = registry.get_defect(vid);
                                    if (vd.active && vd.cluster_id < 0) {
                                        int32_t new_cid = registry.create_cluster(DefectType::VACANCY, {vid});
                                        if (new_cid >= 0) {
                                            registry.get_cluster(new_cid).he_atoms = ic.m_he;
                                            promoted_vac_h0[vid] = new_cid;
                                            captured = true;
                                        }
                                    } else if (vd.active && vd.cluster_id >= 0 && registry.get_all_clusters().count(vd.cluster_id)) {
                                        registry.get_cluster(vd.cluster_id).he_atoms += ic.m_he;
                                        captured = true;
                                    }
                                }
                            }
                            if (captured) {
                                ic.m_he = 0;
                                ic.active = false;
                                continue;
                            }
                        }
                    }

                    // p_surv branch: sample conditional surviving depth (> 0, zero secondary outgassing deletion)
                    // plus bounded lateral (v, w) Brownian hop.
                    double sig_u = std::min(std::sqrt(2.0 * D_dt_k), 0.25 * depth_eff);
                    double sig_lat = std::min(std::sqrt(2.0 * D_dt_k / 3.0), 0.25 * depth_eff);
                    if (sig_u > 0.1 || sig_lat > 0.1) {
                        double h_loc = surf_field ? surf_field->get_height_A(ic.pos) : 0.0;
                        double new_depth = config.enable_surface_sink
                            ? sample_absorbing_wall_surviving_depth(x_surf_k, sig_u, 0.5 * a0, std::max(2.0 * depth_eff, x_surf_k + 4.0 * sig_u), rng)
                            : std::max(0.5 * a0, x_surf_k + sig_u * n01(rng));
                        double target_u = h_loc + new_depth;
                        Vector3D np = ic.pos
                            + u_axis * (target_u - ic.pos.dot(u_axis))
                            + v_axis * (sig_lat * n01(rng))
                            + w_axis * (sig_lat * n01(rng));
                        np = boundary.apply_boundary(np);
                        double dn = boundary.get_depth_below_surface_A(np);
                        if (dn < 0.5 * a0) {
                            np += u_axis * (0.5 * a0 - dn);
                        }
                        ic.pos = np;
                    }
                }
            }
        }
        int_he_clusters.erase(
            std::remove_if(int_he_clusters.begin(), int_he_clusters.end(), [](const InterstitialHeCluster& c) { return !c.active || c.m_he <= 0; }),
            int_he_clusters.end()
        );
        run_trap_mutation_step(registry, T_K, surf_field, poly_topo, gb_reg);
    }

    // =========================================================================
    // Step H-B1: Exact Detailed-Balance Bubble He Thermal Detrapping &
    //            Myers-Trinkaus Trap-Retarded Surface Permeation (Sub-stepped)
    // =========================================================================

    std::vector<int32_t> bub_cids;
    double k2_bub_layer = 0.0;
    double sum_k_emit_layer = 0.0;
    double sum_m_layer = 0.0;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.is_bubble()) {
            bub_cids.push_back(cid);
            double R_cap = std::max(r_he_v, c.radius + r_he_cap_pad);
            k2_bub_layer += (4.0 * M_PI * R_cap) / V_kin;
            auto eos_i = compute_he_eos(c.size, c.he_atoms, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
            sum_k_emit_layer += eos_i.K_emit_He_s;
            sum_m_layer += static_cast<double>(c.he_atoms);
        }
    }
    const double n_bub_active = std::max(1.0, static_cast<double>(bub_cids.size()));
    const double nu_emit_mean = (sum_m_layer > 0.0) ? (sum_k_emit_layer / sum_m_layer) : 0.0;
    // Oriani trap-retarded effective diffusivity through reversible bubble band
    const double trap_ratio = (nu_emit_mean > 1.0e-30) ? ((k2_bub_layer * D_he) / nu_emit_mean) : 1.0e30;
    const double D_eff_perm = D_he / (1.0 + std::min(1.0e30, trap_ratio));

    for (int32_t cid : bub_cids) {
        if (!registry.get_all_clusters().count(cid)) continue;
        auto& c = registry.get_cluster(cid);
        int32_t m_cur = c.he_atoms;
        if (m_cur <= 0) continue;

        auto eos0 = compute_he_eos(c.size, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
        if (eos0.K_emit_He_s * delta_t_s <= 1e-12) continue;

        const double x_surf = std::max(a0, boundary.get_depth_below_surface_A(c.centroid));
        const double erfc_lag = (config.enable_surface_sink && D_eff_perm > 1e-30)
            ? std::erfc(x_surf / std::max(1.0e-12, 2.0 * std::sqrt(D_eff_perm * delta_t_s)))
            : 0.0;

        // Semi-implicit exponential sub-stepping (1..16 sub-steps) tracks dropping CS fugacity without negative m
        int n_sub = std::clamp(static_cast<int>(std::ceil((eos0.K_emit_He_s * delta_t_s) / std::max(1.0, 0.25 * m_cur))), 1, 16);
        double dt_sub = delta_t_s / static_cast<double>(n_sub);
        int32_t total_permeated = 0;
        int32_t total_emitted_bulk = 0;

        for (int s = 0; s < n_sub && m_cur > 0; ++s) {
            auto eos_s = compute_he_eos(c.size, m_cur, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
            double f_perm = 0.0;
            if (config.enable_surface_sink && erfc_lag > 1e-15) {
                double geom_factor = 1.0 / (1.0 + (4.0 * M_PI * eos_s.R_A * n_bub_active * x_surf) / area);
                f_perm = std::clamp(geom_factor * erfc_lag, 0.0, 1.0);
            }
            double K_perm = eos_s.K_emit_He_s * f_perm;
            double K_bulk = eos_s.K_emit_He_s * (1.0 - f_perm);

            if (K_perm > 0.0 && m_cur > 0) {
                double rate_p = K_perm / static_cast<double>(m_cur);
                double frac_p = 1.0 - std::exp(-std::min(60.0, rate_p * dt_sub));
                int32_t dm_p = std::min(m_cur, stochastic_round(static_cast<double>(m_cur) * frac_p));
                m_cur -= dm_p;
                total_permeated += dm_p;
            }
            if (K_bulk > 0.0 && m_cur > 0) {
                double rate_b = K_bulk / static_cast<double>(m_cur);
                double frac_b = 1.0 - std::exp(-std::min(60.0, rate_b * dt_sub));
                int32_t dm_b = std::min(m_cur, stochastic_round(static_cast<double>(m_cur) * frac_b));
                m_cur -= dm_b;
                total_emitted_bulk += dm_b;
            }
        }

        if (total_permeated > 0 || total_emitted_bulk > 0) {
            c.he_atoms = m_cur;
            he_outgassed_surface += total_permeated;
            double emit_r = eos0.R_A + 1.0 * a0;
            for (int32_t k = 0; k < total_emitted_bulk; ++k) {
                double phi = 2.0 * M_PI * u01(rng);
                double uz = -1.0 + 2.0 * u01(rng);
                double st = std::sqrt(std::max(0.0, 1.0 - uz * uz));
                Vector3D pos_e = boundary.apply_boundary(c.centroid + Vector3D{st * std::cos(phi), st * std::sin(phi), uz} * emit_r);
                double h_loc = surf_field ? surf_field->get_height_A(pos_e) : 0.0;
                double u_loc = pos_e.dot(u_axis);
                if (u_loc < h_loc + 0.25 * a0) {
                    pos_e += u_axis * ((h_loc + 0.25 * a0) - u_loc);
                }
                mobile_he.push_back(MobileHeAtom{pos_e, true});
            }
            // If an embryonic He_m V_1 lost all its He, dissolve back into an isolated monovacancy
            if (c.he_atoms == 0 && c.size <= 1) {
                registry.dissolve_lone_monomer_clusters({cid});
            }
        }
    }

    // =========================================================================
    // Step H-B2: Mobile He Reaction-Diffusion, Vacancy/Cluster Trapping,
    //            Dual-Channel Self-Trapping (Phase M2) & Green Outgassing
    // =========================================================================
    // Collect all sinks (bubbles/voids + isolated vacancies + interstitial He_k clusters)
    enum class HeSinkKind : uint8_t { VAC_CLUSTER = 0, VAC_MONOMER = 1, INT_HE_CLUSTER = 2 };
    struct HeSink {
        HeSinkKind kind{HeSinkKind::VAC_CLUSTER};
        int32_t id{-1};
        Vector3D pos{0.0, 0.0, 0.0};
        double u_depth{0.0};
        double R_cap{4.0};
        double weight_base{1.0};
    };
    std::vector<HeSink> sinks;
    double k2_sinks = 0.0;
    double k2_vac_only = 0.0;

    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.type != DefectType::VACANCY || c.size <= 0 || c.is_loop || c.is_sft) continue;
        double R_cap = std::max(r_he_v, c.radius + r_he_cap_pad);
        double w = 4.0 * M_PI * R_cap;
        k2_sinks += w / V_kin;
        k2_vac_only += w / V_kin;
        sinks.push_back(HeSink{HeSinkKind::VAC_CLUSTER, cid, c.centroid, c.centroid.dot(u_axis), R_cap, w});
    }
    for (const auto& d : registry.get_all_defects()) {
        if (!d.active || d.type != DefectType::VACANCY || d.cluster_id >= 0) continue;
        double w = 4.0 * M_PI * r_he_v;
        k2_sinks += w / V_kin;
        k2_vac_only += w / V_kin;
        sinks.push_back(HeSink{HeSinkKind::VAC_MONOMER, d.id, d.pos, d.pos.dot(u_axis), r_he_v, w});
    }
    if (self_trap_active) {
        for (size_t ic_idx = 0; ic_idx < int_he_clusters.size(); ++ic_idx) {
            const auto& ic = int_he_clusters[ic_idx];
            if (!ic.active || ic.m_he < 2) continue;
            double R_cap = r_he_he * std::pow(static_cast<double>(ic.m_he) / 2.0, 1.0 / 3.0);
            double w = 4.0 * M_PI * R_cap;
            k2_sinks += w / V_kin;
            sinks.push_back(HeSink{HeSinkKind::INT_HE_CLUSTER, static_cast<int32_t>(ic_idx), ic.pos, ic.pos.dot(u_axis), R_cap, w});
        }
    }

    double k2_gb = 0.0;
    if (poly_topo) {
        double dg = std::max(30.0, poly_topo->get_mean_grain_diameter_A());
        k2_gb = 24.0 / (dg * dg);
    }
    double k2_tot = k2_sinks + k2_gb;
    double lambda_he = 1.0 / std::sqrt(std::max(k2_tot, 1.0e-12));

    // Area-independent Poisson dimerization hazard accumulation Lambda_nuc(b) during active beam
    // (Eliminates finite-box shot-noise suppression when dt_event >> tau_surf without stretching single-atom lifetime)
    if (self_trap_active && beam_active_for_he && D_he > 1e-25 && imp_depth_samples > 0 && total_he_ions > 0) {
        const double Rp_eff = std::max(5.0, running_imp_depth_sum_A / static_cast<double>(imp_depth_samples));
        const double ret_frac = std::clamp(static_cast<double>(imp_depth_samples) / static_cast<double>(total_he_ions), 0.05, 1.0);
        const double flux_raw_A = 1.0 / std::max(1.0e-18, area * delta_t_s);
        const double flux_ret_A = flux_raw_A * ret_frac;
        const double max_u_zone = std::max(60.0, 3.0 * Rp_eff);
        const double lam_eff = std::min(lambda_he, max_u_zone);
        const int n_bins_haz = std::max(1, static_cast<int>(std::ceil(max_u_zone / DIMER_BIN_WIDTH_A)));
        for (int b = 0; b < n_bins_haz; ++b) {
            double x_b = (static_cast<double>(b) + 0.5) * DIMER_BIN_WIDTH_A;
            double g_1d = 0.0;
            if (lam_eff > 1e-6) {
                double e_diff = std::exp(-std::min(60.0, std::abs(x_b - Rp_eff) / lam_eff));
                double e_surf = -std::expm1(-std::min(60.0, 2.0 * std::min(x_b, Rp_eff) / lam_eff));
                g_1d = 0.5 * lam_eff * e_diff * e_surf;
            } else {
                g_1d = std::min(x_b, Rp_eff);
            }
            double C1_ss = (flux_ret_A * g_1d) / D_he;
            // dLambda_nuc(b) = 8*pi*r_HeHe*D_He * C1_ss^2 * (V_bin * dt) = 8*pi*r_HeHe*D_He * C1_ss^2 * (du / flux_raw_A)
            double d_haz = 8.0 * M_PI * r_he_he * D_he * (C1_ss * C1_ss) * (DIMER_BIN_WIDTH_A / flux_raw_A);
            if (d_haz > 0.0) {
                dimer_hazard_by_bin[b] = std::min(10.0, dimer_hazard_by_bin[b] + d_haz);
            }
        }
    }

    if (D_he > 1e-25 && !mobile_he.empty()) {
        const double D_dt_he = D_he * delta_t_s;
        double L_diff = std::sqrt(2.0 * D_dt_he);

        // Channel 1 (High-coexistence discrete pairing): when >= 2 mobile He genuinely coexist in the same depth band
        // Residence time uses harmonic competing-rates mean across step dt, surface escape, and bulk vacancy trapping.
        if (self_trap_active && mobile_he.size() >= 2) {
            constexpr double NU0_DISS_C1 = 1.0e13;
            double arg_d2 = -(he_params.he_eb_he2_eV + he_params.he_em_eV) / (kB * T_K);
            double rate_d2 = (arg_d2 > -80.0) ? (NU0_DISS_C1 * std::exp(arg_d2)) : 0.0;
            double dimer_thermal_surv = std::exp(-std::min(60.0, rate_d2 * delta_t_s));
            if (dimer_thermal_surv > 1.0e-4) {
                const double V_bin = area * DIMER_BIN_WIDTH_A;
                for (size_t i = 0; i < mobile_he.size(); ++i) {
                    if (!mobile_he[i].active) continue;
                    double ui = std::max(0.0, boundary.get_depth_below_surface_A(mobile_he[i].pos));
                    for (size_t j = i + 1; j < mobile_he.size(); ++j) {
                        if (!mobile_he[j].active) continue;
                        double uj = std::max(0.0, boundary.get_depth_below_surface_A(mobile_he[j].pos));
                        if (std::abs(ui - uj) > 1.5 * DIMER_BIN_WIDTH_A) continue;
                        double u_mid = std::max(a0, 0.5 * (ui + uj));
                        double inv_tau = (1.0 / std::max(1.0e-18, delta_t_s)) + (k2_vac_only * D_he);
                        if (config.enable_surface_sink) {
                            inv_tau += (2.0 * D_he) / std::max(1.0e-6, u_mid * u_mid);
                        }
                        double tau_res = 1.0 / std::max(1.0e-30, inv_tau);
                        double p_pair_disc = (1.0 - std::exp(-std::min(60.0, (8.0 * M_PI * r_he_he * D_he * tau_res) / std::max(100.0, V_bin)))) * dimer_thermal_surv;
                        if (u01(rng) < p_pair_disc) {
                            Vector3D d_ij = boundary.min_image_displacement(mobile_he[i].pos, mobile_he[j].pos);
                            Vector3D mid = boundary.apply_boundary(mobile_he[i].pos + d_ij * 0.5);
                            int_he_clusters.push_back(InterstitialHeCluster{next_int_cluster_id++, mid, 2, true});
                            mobile_he[i].active = false;
                            mobile_he[j].active = false;
                            int bm = std::max(0, static_cast<int>(std::floor(0.5 * (ui + uj) / DIMER_BIN_WIDTH_A)));
                            auto hit = dimer_hazard_by_bin.find(bm);
                            if (hit != dimer_hazard_by_bin.end()) hit->second = std::max(0.0, hit->second - 1.0);
                            total_dimer_nucleations++;
                            break;
                        }
                    }
                }
            }
        }

        // Track isolated vacancies promoted to size-1 bubbles within this step
        std::unordered_map<int32_t, int32_t> promoted_vac_to_cid;

        for (auto& he : mobile_he) {
            if (!he.active) continue;

            // Channel 2 (Rare Poisson coincident-arrival gated pairing — ONLY when Lambda_nuc(b) >= 1.0)
            // Ordinary 99.8% of ions bypass this gate and undergo unstretched tau_surf escape!
            if (self_trap_active && beam_active_for_he) {
                double x_he = std::max(0.0, boundary.get_depth_below_surface_A(he.pos));
                int b_cur = std::max(0, static_cast<int>(std::floor(x_he / DIMER_BIN_WIDTH_A)));
                int b_partner = -1;
                for (int db : {0, -1, 1}) {
                    int bt = b_cur + db;
                    if (bt >= 0 && unsettled_pair_slot_by_bin.count(bt)) {
                        b_partner = bt;
                        break;
                    }
                }
                if (b_partner >= 0) {
                    Vector3D p_wait = unsettled_pair_slot_by_bin[b_partner];
                    unsettled_pair_slot_by_bin.erase(b_partner);
                    Vector3D d_ij = boundary.min_image_displacement(p_wait, he.pos);
                    Vector3D mid = boundary.apply_boundary(p_wait + d_ij * 0.5);
                    int_he_clusters.push_back(InterstitialHeCluster{next_int_cluster_id++, mid, 2, true});
                    he.active = false;
                    auto hit = dimer_hazard_by_bin.find(b_partner);
                    if (hit != dimer_hazard_by_bin.end()) hit->second = std::max(0.0, hit->second - 1.0);
                    total_dimer_nucleations++;
                    continue;
                }
                int b_arm = -1;
                for (int db : {0, -1, 1}) {
                    int bt = b_cur + db;
                    auto hit = dimer_hazard_by_bin.find(bt);
                    if (bt >= 0 && hit != dimer_hazard_by_bin.end() && hit->second >= 1.0 && !unsettled_pair_slot_by_bin.count(bt)) {
                        b_arm = bt;
                        break;
                    }
                }
                if (b_arm >= 0) {
                    unsettled_pair_slot_by_bin[b_arm] = he.pos;
                    he.active = false;
                    continue;
                }
            }

            // Exact 1D reaction-diffusion 3-branch partition (p_out + p_cap + p_surv == 1)
            double x_surf = boundary.get_depth_below_surface_A(he.pos);
            double p_out = 0.0, p_surv = 1.0, p_cap = 0.0;
            eval_1d_reaction_diffusion_probs(
                x_surf, k2_tot, D_dt_he, config.enable_surface_sink,
                p_out, p_surv, p_cap
            );
            double u_branch = u01(rng);

            // 1. Free-surface exact inverse-Gaussian outgassing
            if (u_branch < p_out) {
                he.active = false;
                he_outgassed_surface++;
                continue;
            }

            // 1b. Phase M3: Spatial misorientation- & CSL-dependent GB segregation capture
            if (poly_topo && gb_reg) {
                auto gbq = poly_topo->get_distance_to_nearest_gb(he.pos);
                if (gbq.found && gbq.patch_id != INVALID_PATCH_ID && gbq.patch_id < static_cast<uint32_t>(gb_reg->num_patches())) {
                    const auto& pt = gb_reg->get_patch(gbq.patch_id);
                    double s_ratio = (config.gb_s_hagb_nm2 > 1e-6) ? std::clamp(pt.s_gb_nm2 / config.gb_s_hagb_nm2, 0.0, 1.0) : 1.0;
                    double p_gb_out = 0.0, p_gb_surv = 1.0, p_gb_cap_unused = 0.0;
                    eval_1d_reaction_diffusion_probs(gbq.d_offset_A, k2_tot, D_dt_he, true, p_gb_out, p_gb_surv, p_gb_cap_unused);
                    if (u01(rng) < s_ratio * p_gb_out) {
                        gb_reg->absorb_he_to_patch(gbq.patch_id, 1);
                        he_in_gb++;
                        he.active = false;
                        continue;
                    }
                }
            }

            // 2. Bulk trapping by bubbles/voids, isolated vacancies, interstitial He_k clusters, or GBs
            if (k2_tot > 1e-12 && u_branch < p_out + p_cap) {
                // Fallback scalar GB intercept only when gb_reg is absent
                if (!gb_reg && k2_gb > 0.0 && u01(rng) < (k2_gb / k2_tot)) {
                    he.active = false;
                    he_in_gb++;
                    continue;
                }
                if (!sinks.empty()) {
                    // Depth-localized sink competition so He feeds bubbles/vacancies/clusters in its own depth band
                    double u_he = he.pos.dot(u_axis);
                    double z_scale = std::max(25.0, std::min(L_diff, 150.0));
                    double w_sum = 0.0;
                    std::vector<double> w_loc(sinks.size(), 0.0);
                    for (size_t s_idx = 0; s_idx < sinks.size(); ++s_idx) {
                        double du_s = std::abs(u_he - sinks[s_idx].u_depth);
                        double loc = std::exp(-std::min(20.0, du_s / z_scale));
                        w_loc[s_idx] = sinks[s_idx].weight_base * loc;
                        w_sum += w_loc[s_idx];
                    }
                    if (w_sum > 1e-18) {
                        double pick = u01(rng) * w_sum;
                        size_t chosen = sinks.size() - 1;
                        double acc = 0.0;
                        for (size_t s_idx = 0; s_idx < sinks.size(); ++s_idx) {
                            acc += w_loc[s_idx];
                            if (acc >= pick) {
                                chosen = s_idx;
                                break;
                            }
                        }
                        const auto& sk = sinks[chosen];
                        if (sk.kind == HeSinkKind::INT_HE_CLUSTER) {
                            if (sk.id >= 0 && sk.id < static_cast<int32_t>(int_he_clusters.size()) && int_he_clusters[sk.id].active) {
                                int_he_clusters[sk.id].m_he++;
                                he.active = false;
                                continue;
                            }
                        } else if (sk.kind == HeSinkKind::VAC_CLUSTER && registry.get_all_clusters().count(sk.id)) {
                            auto& c = registry.get_cluster(sk.id);
                            c.he_atoms++;
                            c.is_loop = false;
                            c.is_glissile = false;
                            he.active = false;
                            continue;
                        } else if (sk.kind == HeSinkKind::VAC_MONOMER) {
                            int32_t vid = sk.id;
                            auto pit = promoted_vac_to_cid.find(vid);
                            if (pit != promoted_vac_to_cid.end() && registry.get_all_clusters().count(pit->second)) {
                                registry.get_cluster(pit->second).he_atoms++;
                                he.active = false;
                                continue;
                            } else if (vid >= 0 && vid < static_cast<int32_t>(registry.get_all_defects().size())) {
                                const auto& vd = registry.get_defect(vid);
                                if (vd.active && vd.cluster_id < 0) {
                                    int32_t new_cid = registry.create_cluster(DefectType::VACANCY, {vid});
                                    if (new_cid >= 0) {
                                        registry.get_cluster(new_cid).he_atoms = 1;
                                        promoted_vac_to_cid[vid] = new_cid;
                                        he.active = false;
                                        continue;
                                    }
                                } else if (vd.active && vd.cluster_id >= 0 && registry.get_all_clusters().count(vd.cluster_id)) {
                                    registry.get_cluster(vd.cluster_id).he_atoms++;
                                    he.active = false;
                                    continue;
                                }
                            }
                        }
                    }
                }
            }

            // 3. p_surv branch: sample conditional surviving depth (> 0, zero secondary outgassing deletion)
            //    plus bounded lateral (v, w) Brownian hop.
            double sig_u = std::min(L_diff, 0.25 * depth_eff);
            double sig_lat = std::min(L_diff / std::sqrt(3.0), 0.25 * depth_eff);
            if (sig_u > 0.1 || sig_lat > 0.1) {
                double h_loc = surf_field ? surf_field->get_height_A(he.pos) : 0.0;
                double new_depth = config.enable_surface_sink
                    ? sample_absorbing_wall_surviving_depth(x_surf, sig_u, 0.5 * a0, std::max(2.0 * depth_eff, x_surf + 4.0 * sig_u), rng)
                    : std::max(0.5 * a0, x_surf + sig_u * n01(rng));
                double target_u = h_loc + new_depth;
                Vector3D next_pos = he.pos
                    + u_axis * (target_u - he.pos.dot(u_axis))
                    + v_axis * (sig_lat * n01(rng))
                    + w_axis * (sig_lat * n01(rng));
                next_pos = boundary.apply_boundary(next_pos);
                double depth_next = boundary.get_depth_below_surface_A(next_pos);
                if (depth_next < 0.5 * a0) {
                    next_pos += u_axis * (0.5 * a0 - depth_next);
                }
                if (amorph_field && amorph_field->ingest_he_atom(next_pos, 1, config.am_ingest_thresh)) {
                    he.active = false;
                    continue;
                }
                he.pos = next_pos;
            }
        }

        // Compact mobile_he vector
        mobile_he.erase(
            std::remove_if(mobile_he.begin(), mobile_he.end(), [](const MobileHeAtom& a) { return !a.active; }),
            mobile_he.end()
        );
    }

    // =========================================================================
    // Step H-B3 (Phase M2/M3): Post-Capture Trap Mutation & GB Kinetics Check
    // =========================================================================
    if (self_trap_active) {
        run_trap_mutation_step(registry, T_K, surf_field, poly_topo, gb_reg);
    }
    if (poly_topo && gb_reg) {
        run_gb_he_segregation_kinetics(registry, delta_t_s, T_K, surf_field, poly_topo, gb_reg);
        feed_gb_bubbles_from_patches(registry, T_K, gb_reg);
    }

    // =========================================================================
    // Step H-C: Bubble Coalescence, Post-Capture Cap/LP Check & Elastic Swelling
    // =========================================================================
    run_bubble_coalescence(registry);
    run_shallow_cap_rupture(registry, T_K, surf_field);
    run_bubble_loop_punching(registry, T_K, surf_field, poly_topo, gb_reg);
    refresh_pressures_and_elastic_swelling(registry, T_K, surf_field);

    return he_outgassed_surface - outgassed_before;
}

void HeliumKineticsManager::record_tds_snapshot(
    double elapsed_time_s,
    double T_K,
    double step_dt_s,
    int64_t step_outgassed,
    const PersistentDefectRegistry& registry,
    const AmorphizationField* amorph_field
) {
    HeTDSPoint pt;
    pt.time_s = elapsed_time_s;
    pt.temp_K = T_K;
    pt.he_outgassed_cumul = he_outgassed_surface;
    pt.outgas_rate_s = (step_dt_s > 1e-18) ? (static_cast<double>(step_outgassed) / step_dt_s) : 0.0;
    pt.he_mobile = count_mobile_he() + count_int_cluster_he();
    pt.he_in_amorph = amorph_field ? amorph_field->get_total_absorbed_he() : 0;

    double sum_r = 0.0;
    double sum_p = 0.0;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        (void)cid;
        if (c.type != DefectType::VACANCY || c.size <= 0 || c.is_loop || c.is_sft) continue;
        if (c.he_atoms > 0) {
            pt.num_bubbles++;
            pt.he_in_bubbles += c.he_atoms;
            sum_r += c.radius;
            sum_p += c.bubble_pressure_GPa;
        } else if (c.size >= 4) {
            pt.num_empty_cavities++;
        }
    }
    if (pt.num_bubbles > 0) {
        pt.mean_radius_A = sum_r / static_cast<double>(pt.num_bubbles);
        pt.mean_pressure_GPa = sum_p / static_cast<double>(pt.num_bubbles);
    }
    tds_history.push_back(pt);
}

int64_t HeliumKineticsManager::count_mobile_he() const {
    int64_t cnt = static_cast<int64_t>(unsettled_pair_slot_by_bin.size());
    for (const auto& a : mobile_he) {
        if (a.active) cnt++;
    }
    return cnt;
}

int64_t HeliumKineticsManager::count_int_cluster_he() const {
    int64_t cnt = 0;
    for (const auto& ic : int_he_clusters) {
        if (ic.active && ic.m_he > 0) cnt += ic.m_he;
    }
    return cnt;
}

int32_t HeliumKineticsManager::count_active_int_clusters() const {
    int32_t cnt = 0;
    for (const auto& ic : int_he_clusters) {
        if (ic.active && ic.m_he > 0) cnt++;
    }
    return cnt;
}

bool HeliumKineticsManager::assert_helium_conservation(
    const PersistentDefectRegistry& registry,
    const AmorphizationField* amorph_field
) const {
    int64_t n_mob = count_mobile_he();
    int64_t n_int_clus = count_int_cluster_he();
    int64_t n_bub = registry.count_cluster_he_atoms();
    int64_t n_am = amorph_field ? amorph_field->get_total_absorbed_he() : 0;
    int64_t accounted = n_mob + n_int_clus + n_bub + he_in_gb + n_am + he_outgassed_surface + he_backscattered;
    return accounted == total_he_ions;
}

void HeliumKineticsManager::export_bubble_table(
    const std::string& filename,
    const PersistentDefectRegistry& registry,
    double T_K,
    const PolyCrystalTopology* poly_topo,
    const GrainBoundaryStateRegistry* gb_reg
) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;
    const double omega = registry.get_atomic_volume_A3();

    int n_bub = 0;
    int n_gb_bub = 0;
    int n_empty = 0;
    int64_t tot_he_bub = 0;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        (void)cid;
        if (c.type != DefectType::VACANCY || c.size <= 0 || c.is_loop || c.is_sft) continue;
        if (c.he_atoms > 0) {
            n_bub++;
            if (c.is_gb_bubble) n_gb_bub++;
            tot_he_bub += c.he_atoms;
        } else if (c.size >= 4) {
            n_empty++;
        }
    }

    double gb_cov = compute_gb_bubble_coverage_fraction(registry, poly_topo, gb_reg);

    out << "# META T_K=" << std::fixed << std::setprecision(2) << T_K
        << " total_he_ions=" << total_he_ions
        << " he_mobile=" << count_mobile_he()
        << " he_int_clusters=" << count_int_cluster_he()
        << " he_in_bubbles=" << tot_he_bub
        << " he_in_gb=" << he_in_gb
        << " he_outgassed=" << he_outgassed_surface
        << " he_backscattered=" << he_backscattered
        << " num_bubbles=" << n_bub
        << " num_gb_bubbles=" << n_gb_bub
        << " num_empty_cavities=" << n_empty
        << " trap_mutations=" << total_trap_mutation_events
        << " loop_punches=" << total_loop_punch_events
        << " punched_sias=" << total_punched_sias
        << " surf_escaped_punched_sias=" << total_surface_escaped_punched_sias
        << " gb_core_punched_sias=" << total_gb_core_punched_sias
        << " gb_vac_fed=" << total_gb_vac_fed
        << " gb_bubble_coverage=" << std::setprecision(5) << gb_cov
        << " burst_bubbles=" << total_burst_bubbles
        << " bubble_el_swell_A3=" << std::setprecision(4) << total_bubble_el_vol_A3 << "\n";
    out << "# id x_A y_A z_A depth_A n_vac m_he radius_A he_v_ratio P_GPa Z_CS mu_ex_eV E_detrap_eV is_empty_cavity"
        << " is_gb_bubble gb_patch_id lens_a_A lens_c_A dihedral_deg gb_nx gb_ny gb_nz\n";

    const double curv_eV = he_params.get_curv_eV();
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.type != DefectType::VACANCY || c.size <= 0 || c.is_loop || c.is_sft) continue;
        if (c.he_atoms <= 0 && c.size < 4) continue;
        auto eos = compute_he_eos(c.size, c.he_atoms, T_K, omega, he_params.he_esol_eV, he_params.he_em_eV, he_params.he_d0_A2_s, curv_eV, he_params.he_s0_ostwald);
        double depth_A = boundary.get_mass_depth_below_surface_A(c.centroid);
        double ratio = static_cast<double>(c.he_atoms) / static_cast<double>(std::max(1, c.size));
        double la = (c.lens_a_A > 1e-6) ? c.lens_a_A : eos.R_A;
        double lc = (c.lens_c_A > 1e-6) ? c.lens_c_A : eos.R_A;
        double psi_deg = c.gb_dihedral_rad * (180.0 / M_PI);
        int64_t pid_out = (c.is_gb_bubble && c.gb_patch_id != INVALID_PATCH_ID) ? static_cast<int64_t>(c.gb_patch_id) : -1;
        out << cid << " " << std::fixed << std::setprecision(4)
            << c.centroid.x << " " << c.centroid.y << " " << c.centroid.z << " " << depth_A << " "
            << c.size << " " << c.he_atoms << " " << eos.R_A << " " << ratio << " "
            << eos.P_GPa << " " << eos.Z_CS << " " << eos.mu_ex_eV << " " << eos.E_eff_detrap_eV << " "
            << (c.he_atoms == 0 ? 1 : 0) << " "
            << (c.is_gb_bubble ? 1 : 0) << " " << pid_out << " "
            << la << " " << lc << " " << std::setprecision(2) << psi_deg << " "
            << std::setprecision(4) << c.gb_normal.x << " " << c.gb_normal.y << " " << c.gb_normal.z << "\n";
    }
}

void HeliumKineticsManager::export_he_depth_profile(
    const std::string& filename,
    const PersistentDefectRegistry& registry,
    const AmorphizationField* amorph_field,
    double bin_size_A
) const {
    (void)amorph_field;
    std::ofstream out(filename);
    if (!out.is_open()) return;
    double bin = std::max(2.0, bin_size_A);
    const Vector3D u_axis = boundary.get_u_axis();

    double max_d = 50.0;
    for (const auto& a : mobile_he) {
        if (a.active) max_d = std::max(max_d, a.pos.dot(u_axis));
    }
    for (const auto& [b_id, pos_w] : unsettled_pair_slot_by_bin) {
        (void)b_id;
        max_d = std::max(max_d, pos_w.dot(u_axis));
    }
    for (const auto& ic : int_he_clusters) {
        if (ic.active && ic.m_he > 0) max_d = std::max(max_d, ic.pos.dot(u_axis));
    }
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        (void)cid;
        if (c.is_bubble()) max_d = std::max(max_d, c.centroid.dot(u_axis));
    }

    int n_bins = std::max(1, static_cast<int>(std::ceil((max_d + bin) / bin)));
    std::vector<int64_t> mob_bins(n_bins, 0);
    std::vector<int64_t> bub_he_bins(n_bins, 0);
    std::vector<int64_t> bub_v_bins(n_bins, 0);

    for (const auto& a : mobile_he) {
        if (!a.active) continue;
        int b = std::clamp(static_cast<int>(std::floor(a.pos.dot(u_axis) / bin)), 0, n_bins - 1);
        mob_bins[b]++;
    }
    for (const auto& [b_id, pos_w] : unsettled_pair_slot_by_bin) {
        (void)b_id;
        int b = std::clamp(static_cast<int>(std::floor(pos_w.dot(u_axis) / bin)), 0, n_bins - 1);
        mob_bins[b]++;
    }
    for (const auto& ic : int_he_clusters) {
        if (!ic.active || ic.m_he <= 0) continue;
        int b = std::clamp(static_cast<int>(std::floor(ic.pos.dot(u_axis) / bin)), 0, n_bins - 1);
        mob_bins[b] += ic.m_he;
    }
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        (void)cid;
        if (!c.is_bubble()) continue;
        int b = std::clamp(static_cast<int>(std::floor(c.centroid.dot(u_axis) / bin)), 0, n_bins - 1);
        bub_he_bins[b] += c.he_atoms;
        bub_v_bins[b] += c.size;
    }

    out << "# depth_A total_he mobile_he bubble_he bubble_vac\n";
    for (int b = 0; b < n_bins; ++b) {
        int64_t tot = mob_bins[b] + bub_he_bins[b];
        if (tot == 0 && bub_v_bins[b] == 0) continue;
        out << std::fixed << std::setprecision(2) << ((static_cast<double>(b) + 0.5) * bin) << " "
            << tot << " " << mob_bins[b] << " " << bub_he_bins[b] << " " << bub_v_bins[b] << "\n";
    }
}

void HeliumKineticsManager::export_tds_curve(const std::string& filename) const {
    if (tds_history.empty()) return;
    std::ofstream out(filename);
    if (!out.is_open()) return;
    out << "# time_s temp_K he_outgassed_cumul outgas_rate_s he_in_bubbles he_mobile he_in_amorph num_bubbles num_empty_cavities mean_R_A mean_P_GPa\n";
    for (const auto& pt : tds_history) {
        out << std::scientific << std::setprecision(6) << pt.time_s << " "
            << std::fixed << std::setprecision(2) << pt.temp_K << " "
            << pt.he_outgassed_cumul << " "
            << std::scientific << std::setprecision(6) << pt.outgas_rate_s << " "
            << pt.he_in_bubbles << " " << pt.he_mobile << " " << pt.he_in_amorph << " "
            << pt.num_bubbles << " " << pt.num_empty_cavities << " "
            << std::fixed << std::setprecision(4) << pt.mean_radius_A << " " << pt.mean_pressure_GPa << "\n";
    }
}
