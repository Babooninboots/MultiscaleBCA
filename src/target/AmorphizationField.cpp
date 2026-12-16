#include "AmorphizationField.hpp"
#include "../engine/SurfaceHeightField.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

AmorphizationField::AmorphizationField(
    double Lv_A,
    double Lw_A,
    double voxel_size_A,
    const Vector3D& u_axis_in,
    const Vector3D& v_axis_in,
    const Vector3D& w_axis_in,
    int initial_iu_min,
    int initial_iu_max
)
    : Lv(std::max(10.0, Lv_A)),
      Lw(std::max(10.0, Lw_A)),
      du(std::max(1.0, voxel_size_A)),
      iu_min(std::min(-4, initial_iu_min)),
      iu_max(std::max(16, initial_iu_max)),
      u_axis(u_axis_in.normalized()),
      v_axis(v_axis_in.normalized()),
      w_axis(w_axis_in.normalized()) {
    Nv = std::max(4, static_cast<int>(std::round(Lv / du)));
    Nw = std::max(4, static_cast<int>(std::round(Lw / du)));
    dv = Lv / static_cast<double>(Nv);
    dw = Lw / static_cast<double>(Nw);
    voxel_vol_A3 = du * dv * dw;

    size_t nu = static_cast<size_t>(iu_max - iu_min);
    voxels.assign(nu * static_cast<size_t>(Nv) * static_cast<size_t>(Nw), AmorphVoxel{});
}

double AmorphizationField::wrap_periodic(double x, double period) {
    double half = 0.5 * period;
    double shifted = std::fmod(x + half, period);
    if (shifted < 0.0) shifted += period;
    return shifted - half;
}

int AmorphizationField::wrap_index(int idx, int n) {
    int r = idx % n;
    return (r < 0) ? (r + n) : r;
}

size_t AmorphizationField::flat_index(int iu, int iv, int iw) const {
    size_t layer = static_cast<size_t>(iu - iu_min);
    return (layer * static_cast<size_t>(Nv) + static_cast<size_t>(iv)) * static_cast<size_t>(Nw)
         + static_cast<size_t>(iw);
}

void AmorphizationField::pos_to_indices(const Vector3D& pos, int& iu, int& iv, int& iw) const {
    double u = pos.dot(u_axis);
    double v = wrap_periodic(pos.dot(v_axis), Lv);
    double w = wrap_periodic(pos.dot(w_axis), Lw);

    iu = static_cast<int>(std::floor(u / du));
    iv = wrap_index(static_cast<int>(std::floor((v + 0.5 * Lv) / dv)), Nv);
    iw = wrap_index(static_cast<int>(std::floor((w + 0.5 * Lw) / dw)), Nw);
}

Vector3D AmorphizationField::indices_to_center_pos(int iu, int iv, int iw) const {
    double uc = (static_cast<double>(iu) + 0.5) * du;
    double vc = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
    double wc = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
    return u_axis * uc + v_axis * vc + w_axis * wc;
}

void AmorphizationField::ensure_depth_index(int iu) {
    if (iu >= iu_min && iu < iu_max) return;
    int new_min = iu_min;
    int new_max = iu_max;
    if (iu < new_min) {
        new_min = std::min(iu - 4, iu_min - 8);
    }
    if (iu >= new_max) {
        new_max = std::max(iu + 16, iu_max + 32);
    }
    size_t slice_sz = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    size_t new_nu = static_cast<size_t>(new_max - new_min);
    std::vector<AmorphVoxel> next_voxels(new_nu * slice_sz, AmorphVoxel{});

    int old_nu = iu_max - iu_min;
    int shift = iu_min - new_min;
    for (int k = 0; k < old_nu; ++k) {
        size_t src_off = static_cast<size_t>(k) * slice_sz;
        size_t dst_off = static_cast<size_t>(k + shift) * slice_sz;
        std::copy(
            voxels.begin() + static_cast<ptrdiff_t>(src_off),
            voxels.begin() + static_cast<ptrdiff_t>(src_off + slice_sz),
            next_voxels.begin() + static_cast<ptrdiff_t>(dst_off)
        );
    }
    if (shift != 0 && !touched_indices.empty()) {
        size_t idx_shift = static_cast<size_t>(shift) * slice_sz;
        for (size_t& tid : touched_indices) {
            tid += idx_shift;
        }
    }
    voxels = std::move(next_voxels);
    iu_min = new_min;
    iu_max = new_max;
}

bool AmorphizationField::has_crystalline_neighbor(int iu, int iv, int iw, double cryst_thresh) const {
    const int du_off[6] = {-1, 1, 0, 0, 0, 0};
    const int dv_off[6] = {0, 0, -1, 1, 0, 0};
    const int dw_off[6] = {0, 0, 0, 0, -1, 1};
    for (int d = 0; d < 6; ++d) {
        int nu = iu + du_off[d];
        if (nu < iu_min || nu >= iu_max) {
            // Deeper bulk beyond iu_max is pristine crystalline silicon
            if (nu >= iu_max) return true;
            continue;
        }
        int nv = wrap_index(iv + dv_off[d], Nv);
        int nw = wrap_index(iw + dw_off[d], Nw);
        if (voxels[flat_index(nu, nv, nw)].f_a < cryst_thresh) {
            return true;
        }
    }
    return false;
}

double AmorphizationField::get_fraction(const Vector3D& pos) const {
    int iu = 0, iv = 0, iw = 0;
    pos_to_indices(pos, iu, iv, iw);
    if (iu < iu_min || iu >= iu_max) return 0.0;
    return voxels[flat_index(iu, iv, iw)].f_a;
}

double AmorphizationField::get_fraction_trilinear(const Vector3D& pos) const {
    if (voxels.empty() || Nv <= 0 || Nw <= 0) return 0.0;
    double u = pos.dot(u_axis);
    double v = wrap_periodic(pos.dot(v_axis), Lv);
    double w = wrap_periodic(pos.dot(w_axis), Lw);

    // Continuous voxel-center coordinates: center of index i is (i + 0.5) * d
    double fu = (u / du) - 0.5;
    double fv = ((v + 0.5 * Lv) / dv) - 0.5;
    double fw = ((w + 0.5 * Lw) / dw) - 0.5;

    int iu0 = static_cast<int>(std::floor(fu));
    int iv0 = static_cast<int>(std::floor(fv));
    int iw0 = static_cast<int>(std::floor(fw));

    double tu = fu - static_cast<double>(iu0);
    double tv = fv - static_cast<double>(iv0);
    double tw = fw - static_cast<double>(iw0);

    auto sample = [&](int iu, int iv, int iw) -> double {
        if (iu < iu_min || iu >= iu_max) return 0.0;
        return voxels[flat_index(iu, wrap_index(iv, Nv), wrap_index(iw, Nw))].f_a;
    };

    double c000 = sample(iu0,     iv0,     iw0);
    double c100 = sample(iu0 + 1, iv0,     iw0);
    double c010 = sample(iu0,     iv0 + 1, iw0);
    double c110 = sample(iu0 + 1, iv0 + 1, iw0);
    double c001 = sample(iu0,     iv0,     iw0 + 1);
    double c101 = sample(iu0 + 1, iv0,     iw0 + 1);
    double c011 = sample(iu0,     iv0 + 1, iw0 + 1);
    double c111 = sample(iu0 + 1, iv0 + 1, iw0 + 1);

    double c00 = c000 * (1.0 - tu) + c100 * tu;
    double c10 = c010 * (1.0 - tu) + c110 * tu;
    double c01 = c001 * (1.0 - tu) + c101 * tu;
    double c11 = c011 * (1.0 - tu) + c111 * tu;

    double c0 = c00 * (1.0 - tv) + c10 * tv;
    double c1 = c01 * (1.0 - tv) + c11 * tv;

    return std::clamp(c0 * (1.0 - tw) + c1 * tw, 0.0, 1.0);
}

double AmorphizationField::get_surface_fraction(const Vector3D& pos, double surface_h_A) const {
    double v = wrap_periodic(pos.dot(v_axis), Lv);
    double w = wrap_periodic(pos.dot(w_axis), Lw);
    int iu = static_cast<int>(std::floor((surface_h_A + 0.5 * du) / du));
    int iv = wrap_index(static_cast<int>(std::floor((v + 0.5 * Lv) / dv)), Nv);
    int iw = wrap_index(static_cast<int>(std::floor((w + 0.5 * Lw) / dw)), Nw);
    if (iu < iu_min || iu >= iu_max) return 0.0;
    return voxels[flat_index(iu, iv, iw)].f_a;
}

void AmorphizationField::deposit_nuclear_energy(const Vector3D& pos, double energy_eV) {
    if (energy_eV <= 0.0) return;
    int iu = 0, iv = 0, iw = 0;
    pos_to_indices(pos, iu, iv, iw);
    ensure_depth_index(iu);
    size_t idx = flat_index(iu, iv, iw);
    AmorphVoxel& vox = voxels[idx];
    vox.e_nuc_step += energy_eV / voxel_vol_A3;
    if (!vox.touched) {
        vox.touched = 1;
        touched_indices.push_back(idx);
    }
}

void AmorphizationField::apply_cascade_damage_and_ibiec(
    double T_K,
    const SimulationConfig& cfg,
    SurfaceHeightField* surf_field
) {
    if (touched_indices.empty()) return;

    const double kB = 8.617333262e-5; // eV / K
    const double T = std::max(1.0, T_K);
    const double e_crit = std::max(0.05, cfg.am_crit_eV_A3);
    const double gamma_het = std::max(0.0, cfg.am_het_gain);
    const double ibiec_arg = -cfg.am_ibiec_ea_eV / (kB * T);
    const double ibiec_factor = (ibiec_arg < -70.0) ? 0.0 : (cfg.am_ibiec_kappa * std::exp(ibiec_arg));
    const double eps_am = std::max(0.0, cfg.am_swelling_strain);
    const size_t slice_sz = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);

    for (size_t idx : touched_indices) {
        AmorphVoxel& vox = voxels[idx];
        double e_nuc = vox.e_nuc_step;
        vox.e_nuc_step = 0.0;
        vox.touched = 0;
        if (e_nuc <= 0.0) continue;

        int layer = static_cast<int>(idx / slice_sz);
        int rem = static_cast<int>(idx % slice_sz);
        int iu = iu_min + layer;
        int iv = rem / Nw;
        int iw = rem % Nw;

        double f_old = vox.f_a;
        double norm_e = e_nuc / e_crit;
        double df_plus = norm_e * (1.0 + gamma_het * f_old);

        // Prompt interfacial IBIEC acts exclusively on partially amorphous or C-A interface voxels
        bool is_interface = (f_old > 1e-6 && f_old < 1.0) ||
                            (f_old >= 1.0 - 1e-6 && has_crystalline_neighbor(iu, iv, iw, 0.50));
        double df_ibiec = is_interface ? (-ibiec_factor * norm_e) : 0.0;

        double f_new = std::clamp(f_old + df_plus + df_ibiec, 0.0, 1.0);
        if (f_new < 1e-6) f_new = 0.0;
        vox.f_a = f_new;

        double df = f_new - f_old;
        if (std::abs(df) > 1e-12 && eps_am > 0.0) {
            double dV_sw = eps_am * df * voxel_vol_A3;
            total_swelling_vol_A3 += dV_sw;
            if (surf_field) {
                double vc = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
                double wc = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
                // Negative delta_vol lifts surface toward vacuum (-h)
                surf_field->deposit_volume_vw(vc, wc, -dV_sw, cfg.surface_splat_sigma_A);
            }
        }
    }
    touched_indices.clear();
}

bool AmorphizationField::ingest_he_atom(const Vector3D& pos, int32_t count, double ingest_thresh) {
    if (count <= 0) return false;
    int iu = 0, iv = 0, iw = 0;
    pos_to_indices(pos, iu, iv, iw);
    if (iu < iu_min || iu >= iu_max) return false;
    AmorphVoxel& vox = voxels[flat_index(iu, iv, iw)];
    if (vox.f_a < ingest_thresh) return false;
    vox.abs_He += count;
    total_abs_He += count;
    return true;
}

int AmorphizationField::ingest_defects_in_amorphous_voxels(
    PersistentDefectRegistry& registry,
    double ingest_thresh
) {
    // Level-triggered ingestion: scan ALL active registry defects every ion so no orphan crystal defects survive in a-Si
    std::vector<int32_t> to_ingest;
    const auto& all_defs = registry.get_all_defects();
    to_ingest.reserve(64);

    for (const auto& d : all_defs) {
        if (!d.active) continue;
        if (get_fraction(d.pos) >= ingest_thresh) {
            to_ingest.push_back(d.id);
        }
    }
    if (to_ingest.empty()) return 0;

    std::vector<int32_t> touched_cids;
    touched_cids.reserve(to_ingest.size());

    for (int32_t did : to_ingest) {
        const auto& d = registry.get_defect(did);
        if (!d.active) continue;
        DefectType dtype = d.type;
        Vector3D dpos = d.pos;
        int32_t cid = d.cluster_id;

        int iu = 0, iv = 0, iw = 0;
        pos_to_indices(dpos, iu, iv, iw);
        if (iu < iu_min || iu >= iu_max) continue;

        if (cid >= 0) touched_cids.push_back(cid);
        registry.remove_defect(did);

        AmorphVoxel& vox = voxels[flat_index(iu, iv, iw)];
        if (dtype == DefectType::VACANCY) {
            vox.abs_V++;
            total_abs_V++;
        } else {
            vox.abs_I++;
            total_abs_I++;
        }
    }

    registry.dissolve_lone_monomer_clusters(touched_cids);

    // Absorb any He atoms released from bubbles whose vacancies were just ingested into a-Si
    auto rel_he = registry.drain_released_he_events();
    for (const auto& ev : rel_he) {
        if (ev.count <= 0) continue;
        if (!ev.to_surface && ingest_he_atom(ev.pos, ev.count, ingest_thresh)) {
            continue;
        }
        // If centroid sat just outside f_a >= ingest_thresh, re-queue so HeliumKineticsManager catches it
        registry.push_released_he_event(ev.pos, ev.count, ev.to_surface);
    }

    return static_cast<int>(to_ingest.size());
}

void AmorphizationField::advance_thermal_recovery(
    double delta_t_s,
    double T_K,
    const SimulationConfig& cfg,
    PersistentDefectRegistry& registry,
    SurfaceHeightField* surf_field,
    double current_dpa
) {
    if (delta_t_s <= 1e-18 || T_K <= 1.0) return;

    const double kB = 8.617333262e-5; // eV / K
    const double T = std::max(1.0, T_K);
    const double f_full = std::clamp(cfg.am_ingest_thresh, 0.50, 0.99);
    const double f_rel = std::clamp(cfg.am_release_thresh, 0.05, f_full - 0.05);
    const double e_min = std::max(0.10, cfg.am_rec_emin_eV);
    const double e_pkt = std::max(e_min, cfg.am_rec_epocket_eV);
    const double p_rec = std::max(0.5, cfg.am_rec_power);
    const double nu_rec = std::max(1.0, cfg.am_rec_nu0_s);
    const double eps_am = std::max(0.0, cfg.am_swelling_strain);

    const double sper_arg = -cfg.am_sper_ea_eV / (kB * T);
    const double v_sper = (sper_arg < -70.0) ? 0.0 : (cfg.am_sper_v0_A_s * std::exp(sper_arg));
    const double df_sper_max = (v_sper * delta_t_s) / du;

    const size_t slice_sz = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    const int nu = iu_max - iu_min;

    // Snapshot C-A interface mask before updating so SPER advances cleanly by one step without in-loop cascade
    std::vector<uint8_t> sper_interface;
    if (df_sper_max > 1e-12) {
        sper_interface.assign(voxels.size(), 0);
        for (int layer = 0; layer < nu; ++layer) {
            int iu = iu_min + layer;
            for (int iv = 0; iv < Nv; ++iv) {
                for (int iw = 0; iw < Nw; ++iw) {
                    size_t idx = flat_index(iu, iv, iw);
                    if (voxels[idx].f_a >= f_full && has_crystalline_neighbor(iu, iv, iw, f_rel)) {
                        sper_interface[idx] = 1;
                    }
                }
            }
        }
    }

    for (size_t idx = 0; idx < voxels.size(); ++idx) {
        AmorphVoxel& vox = voxels[idx];
        if (vox.f_a <= 1e-9 && vox.abs_V == 0 && vox.abs_I == 0 && vox.abs_He == 0) continue;

        double f_old = vox.f_a;
        double f_new = f_old;

        if (f_old > 1e-9 && f_old < f_full) {
            // B1: Graded-barrier thermal recovery (0.85 -> 1.60 eV) with semi-implicit exponential sub-stepping
            auto eval_gamma = [&](double fa) -> double {
                double r = std::clamp(fa / f_full, 0.0, 1.0);
                double E_rec = e_min + (e_pkt - e_min) * std::pow(r, p_rec);
                double arg = -E_rec / (kB * T);
                return (arg < -70.0) ? 0.0 : (nu_rec * std::exp(arg));
            };
            double g0 = eval_gamma(f_new);
            if (g0 > 0.0) {
                int n_sub = std::clamp(static_cast<int>(std::ceil((g0 * delta_t_s) / 0.5)), 1, 4);
                double dt_sub = delta_t_s / static_cast<double>(n_sub);
                for (int s = 0; s < n_sub; ++s) {
                    double gs = eval_gamma(f_new);
                    double dec = gs * dt_sub;
                    f_new = (dec > 60.0) ? 0.0 : (f_new * std::exp(-dec));
                    if (f_new < 1e-6) {
                        f_new = 0.0;
                        break;
                    }
                }
            }
        } else if (f_old >= f_full && !sper_interface.empty() && sper_interface[idx]) {
            // B2: Planar C-A interface SPER front recession
            f_new = std::max(0.0, f_old - std::min(f_old, df_sper_max));
            if (f_new < 1e-6) f_new = 0.0;
        }

        vox.f_a = f_new;
        double df = f_new - f_old;

        int layer = static_cast<int>(idx / slice_sz);
        int rem = static_cast<int>(idx % slice_sz);
        int iu = iu_min + layer;
        int iv = rem / Nw;
        int iw = rem % Nw;

        if (std::abs(df) > 1e-12 && eps_am > 0.0) {
            double dV_sw = eps_am * df * voxel_vol_A3;
            total_swelling_vol_A3 += dV_sw;
            if (surf_field) {
                double vc = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
                double wc = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
                surf_field->deposit_volume_vw(vc, wc, -dV_sw, cfg.surface_splat_sigma_A);
            }
        }

        // EOR "+1" net-excess & trapped He release when an amorphous voxel recrystallizes below f_rel
        if (f_new < f_rel && (vox.abs_V > 0 || vox.abs_I > 0 || vox.abs_He > 0)) {
            int32_t n_ann = std::min(vox.abs_V, vox.abs_I);
            vox.abs_V -= n_ann;
            vox.abs_I -= n_ann;
            total_abs_V -= n_ann;
            total_abs_I -= n_ann;

            Vector3D cpos = indices_to_center_pos(iu, iv, iw);
            if (surf_field) {
                double h_loc = surf_field->get_height_A(cpos);
                double u_cur = cpos.dot(u_axis);
                if (u_cur < h_loc + 0.5 * du) {
                    cpos += u_axis * ((h_loc + 0.5 * du) - u_cur);
                }
            }
            while (vox.abs_I > 0) {
                registry.add_defect(DefectType::INTERSTITIAL, cpos, current_dpa);
                vox.abs_I--;
                total_abs_I--;
            }
            while (vox.abs_V > 0) {
                registry.add_defect(DefectType::VACANCY, cpos, current_dpa);
                vox.abs_V--;
                total_abs_V--;
            }
            if (vox.abs_He > 0) {
                registry.push_released_he_event(cpos, vox.abs_He, false);
                total_abs_He -= vox.abs_He;
                vox.abs_He = 0;
            }
        }
    }
}

AmorphSweepResult AmorphizationField::sweep_voxels_above_surface(
    SurfaceHeightField& surf_field,
    PersistentDefectRegistry& registry,
    double omega_c_A3,
    const SimulationConfig& cfg
) {
    AmorphSweepResult res;
    const double eps_am = std::max(0.0, cfg.am_swelling_strain);
    const size_t slice_sz = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);

    for (size_t idx = 0; idx < voxels.size(); ++idx) {
        AmorphVoxel& vox = voxels[idx];
        if (vox.f_a <= 1e-12 && vox.abs_V == 0 && vox.abs_I == 0 && vox.abs_He == 0) continue;

        int layer = static_cast<int>(idx / slice_sz);
        int rem = static_cast<int>(idx % slice_sz);
        int iu = iu_min + layer;
        int iv = rem / Nw;
        int iw = rem % Nw;

        double uc = (static_cast<double>(iu) + 0.5) * du;
        double vc = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
        double wc = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
        double h_loc = surf_field.get_height_vw_A(vc, wc);

        if (uc < h_loc) {
            int64_t dv_abs = vox.abs_V;
            int64_t di_abs = vox.abs_I;
            double sw_vol = eps_am * vox.f_a * voxel_vol_A3;

            if (dv_abs > 0) {
                registry.add_surface_absorbed_vacancies(dv_abs);
                total_abs_V -= dv_abs;
                res.swept_vacancies += dv_abs;
            }
            if (di_abs > 0) {
                registry.add_surface_absorbed_interstitials(di_abs);
                total_abs_I -= di_abs;
                res.swept_interstitials += di_abs;
            }
            total_swelling_vol_A3 -= sw_vol;
            res.removed_swelling_vol_A3 += sw_vol;
            res.swept_voxels++;

            // Bidirectional height writeback preserving Int(h dA) == Omega*(N_V_surf - N_I_surf) - V_am_swell
            double dV_writeback = static_cast<double>(dv_abs - di_abs) * omega_c_A3 + sw_vol;
            if (std::abs(dV_writeback) > 1e-15) {
                surf_field.deposit_volume_vw(vc, wc, dV_writeback, cfg.surface_splat_sigma_A);
            }

            if (vox.abs_He > 0) {
                total_abs_He -= vox.abs_He;
                res.swept_he_atoms += vox.abs_He;
                vox.abs_He = 0;
            }
            vox.f_a = 0.0;
            vox.abs_V = 0;
            vox.abs_I = 0;
        }
    }
    return res;
}

double AmorphizationField::compute_mean_amorphous_thickness_A(double threshold) const {
    if (voxels.empty() || Nv <= 0 || Nw <= 0) return 0.0;
    double count = 0.0;
    for (const auto& vox : voxels) {
        if (vox.f_a >= threshold) count += 1.0;
    }
    return (count / static_cast<double>(Nv * Nw)) * du;
}

double AmorphizationField::compute_max_fraction() const {
    double m = 0.0;
    for (const auto& vox : voxels) {
        if (vox.f_a > m) m = vox.f_a;
    }
    return m;
}

void AmorphizationField::export_depth_profile(const std::string& filename, double threshold) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;

    const int nu = iu_max - iu_min;
    const size_t slice_sz = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    const double inv_slice = 1.0 / static_cast<double>(std::max<size_t>(1, slice_sz));

    out << "# META du_A=" << std::fixed << std::setprecision(4) << du
        << " mean_aSi_thickness_A=" << compute_mean_amorphous_thickness_A(threshold)
        << " swelling_vol_A3=" << std::setprecision(6) << total_swelling_vol_A3
        << " am_abs_V=" << total_abs_V
        << " am_abs_I=" << total_abs_I
        << " net_excess_I=" << (total_abs_I - total_abs_V) << "\n";
    out << "# depth_A mean_fa am_area_frac abs_V abs_I net_I\n";

    for (int layer = 0; layer < nu; ++layer) {
        int iu = iu_min + layer;
        double sum_fa = 0.0;
        int n_am = 0;
        int64_t sv = 0, si = 0;
        size_t off = static_cast<size_t>(layer) * slice_sz;
        for (size_t k = 0; k < slice_sz; ++k) {
            const auto& v = voxels[off + k];
            sum_fa += v.f_a;
            if (v.f_a >= threshold) n_am++;
            sv += v.abs_V;
            si += v.abs_I;
        }
        if (sum_fa <= 1e-9 && sv == 0 && si == 0) continue;
        double depth_c = (static_cast<double>(iu) + 0.5) * du;
        out << std::fixed << std::setprecision(3) << depth_c << " "
            << std::setprecision(6) << (sum_fa * inv_slice) << " "
            << (static_cast<double>(n_am) * inv_slice) << " "
            << sv << " " << si << " " << (si - sv) << "\n";
    }
}

void AmorphizationField::export_3d_vtk_field(
    const std::string& filename,
    const SurfaceHeightField* surf_field
) const {
    if (voxels.empty() || Nv <= 0 || Nw <= 0) return;
    std::ofstream out(filename);
    if (!out.is_open()) return;

    // Crop depth slab to active non-zero range [iu_lo, iu_hi) plus safety padding
    const size_t slice_sz = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    int active_min = iu_max;
    int active_max = iu_min - 1;
    for (int iu = iu_min; iu < iu_max; ++iu) {
        size_t off = static_cast<size_t>(iu - iu_min) * slice_sz;
        bool has_signal = false;
        for (size_t k = 0; k < slice_sz; ++k) {
            const auto& v = voxels[off + k];
            if (v.f_a > 1e-6 || v.abs_V != 0 || v.abs_I != 0) {
                has_signal = true;
                break;
            }
        }
        if (has_signal) {
            if (iu < active_min) active_min = iu;
            if (iu > active_max) active_max = iu;
        }
    }

    int iu_lo = std::max(iu_min, -1);
    int iu_hi = std::min(iu_max, 8);
    if (active_max >= active_min) {
        iu_lo = std::max(iu_min, std::min(0, active_min) - 1);
        iu_hi = std::min(iu_max, active_max + 2);
    }
    if (iu_hi <= iu_lo) {
        iu_lo = iu_min;
        iu_hi = std::min(iu_max, iu_min + 2);
    }
    const int Nu = iu_hi - iu_lo;
    const size_t total_pts = static_cast<size_t>(Nu) * static_cast<size_t>(Nv) * static_cast<size_t>(Nw);

    // Check whether (u_axis, v_axis, w_axis) aligns with canonical Cartesian (+X, +Y, +Z)
    const bool is_canonical_xyz =
        (std::abs(u_axis.x - 1.0) < 1e-6 && std::abs(u_axis.y) < 1e-6 && std::abs(u_axis.z) < 1e-6) &&
        (std::abs(v_axis.x) < 1e-6 && std::abs(v_axis.y - 1.0) < 1e-6 && std::abs(v_axis.z) < 1e-6) &&
        (std::abs(w_axis.x) < 1e-6 && std::abs(w_axis.y) < 1e-6 && std::abs(w_axis.z - 1.0) < 1e-6);

    out << "# vtk DataFile Version 3.0\n";
    // Compact single-line VTK header (< 255 chars) carrying grid framing metadata
    out << "BCA_AMORPH_3D Lv=" << std::fixed << std::setprecision(3) << Lv
        << " Lw=" << Lw << " du=" << std::setprecision(4) << du
        << " dv=" << dv << " dw=" << dw
        << " iu_lo=" << iu_lo << " iu_hi=" << iu_hi << "\n";
    out << "ASCII\n";

    if (is_canonical_xyz) {
        double u0 = (static_cast<double>(iu_lo) + 0.5) * du;
        double v0 = -0.5 * Lv + 0.5 * dv;
        double w0 = -0.5 * Lw + 0.5 * dw;
        out << "DATASET STRUCTURED_POINTS\n";
        out << "DIMENSIONS " << Nu << " " << Nv << " " << Nw << "\n";
        out << "ORIGIN " << std::fixed << std::setprecision(6) << u0 << " " << v0 << " " << w0 << "\n";
        out << "SPACING " << std::fixed << std::setprecision(6) << du << " " << dv << " " << dw << "\n";
    } else {
        out << "DATASET STRUCTURED_GRID\n";
        out << "DIMENSIONS " << Nu << " " << Nv << " " << Nw << "\n";
        out << "POINTS " << total_pts << " double\n";
        out << std::fixed << std::setprecision(5);
        for (int iw = 0; iw < Nw; ++iw) {
            for (int iv = 0; iv < Nv; ++iv) {
                for (int iu = iu_lo; iu < iu_hi; ++iu) {
                    Vector3D p = indices_to_center_pos(iu, iv, iw);
                    out << p.x << " " << p.y << " " << p.z << "\n";
                }
            }
        }
    }

    out << "POINT_DATA " << total_pts << "\n";

    // Scalar 1: local amorphous fraction f_a in [0, 1] (VTK x=iu fastest, y=iv, z=iw slowest)
    out << "SCALARS f_a double 1\n";
    out << "LOOKUP_TABLE default\n";
    out << std::fixed << std::setprecision(4);
    for (int iw = 0; iw < Nw; ++iw) {
        for (int iv = 0; iv < Nv; ++iv) {
            for (int iu = iu_lo; iu < iu_hi; ++iu) {
                out << voxels[flat_index(iu, iv, iw)].f_a << "\n";
            }
        }
    }

    // Scalar 2: net ingested interstitial excess (abs_I - abs_V, the "+1" excess ledger)
    out << "SCALARS net_excess_I int 1\n";
    out << "LOOKUP_TABLE default\n";
    for (int iw = 0; iw < Nw; ++iw) {
        for (int iv = 0; iv < Nv; ++iv) {
            for (int iu = iu_lo; iu < iu_hi; ++iu) {
                const auto& vox = voxels[flat_index(iu, iv, iw)];
                out << (vox.abs_I - vox.abs_V) << "\n";
            }
        }
    }

    // Scalar 3: solid-side indicator (1 if voxel center is below free surface u >= h(v,w), 0 in vacuum)
    out << "SCALARS in_solid int 1\n";
    out << "LOOKUP_TABLE default\n";
    for (int iw = 0; iw < Nw; ++iw) {
        double wc = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
        for (int iv = 0; iv < Nv; ++iv) {
            double vc = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
            double h_surf = surf_field ? surf_field->get_height_vw_A(vc, wc) : 0.0;
            for (int iu = iu_lo; iu < iu_hi; ++iu) {
                double uc = (static_cast<double>(iu) + 0.5) * du;
                out << ((uc >= h_surf - 1e-9) ? 1 : 0) << "\n";
            }
        }
    }
}
