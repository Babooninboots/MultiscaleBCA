#include "AmorphizationField.hpp"
#include "../engine/SurfaceHeightField.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <unordered_set>

namespace {
constexpr double KB_EV_K = 8.617333262e-5;
constexpr double EXP_ARG_LIMIT = 70.0;
constexpr double HI_FA_THRESH = 0.50;
constexpr double SAT_FA_THRESH = 1.0 - 1.0e-12;
constexpr double ACTIVE_FA_EPS = 1.0e-12;
constexpr double B0_LAMBDA_MIN = 1.0e-2;
constexpr double B1_LAMBDA_MIN = 1.0e-5;
constexpr double B2_LAMBDA_MIN = 1.0e-8;
} // namespace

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
      half_Lv(0.5 * std::max(10.0, Lv_A)),
      half_Lw(0.5 * std::max(10.0, Lw_A)),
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
    inv_du = 1.0 / du;
    inv_dv = 1.0 / dv;
    inv_dw = 1.0 / dw;
    voxel_vol_A3 = du * dv * dw;
    inv_voxel_vol_A3 = 1.0 / voxel_vol_A3;
    slice_sz = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);

    is_canonical_xyz =
        (std::abs(u_axis.x - 1.0) < 1e-6 && std::abs(u_axis.y) < 1e-6 && std::abs(u_axis.z) < 1e-6) &&
        (std::abs(v_axis.x) < 1e-6 && std::abs(v_axis.y - 1.0) < 1e-6 && std::abs(v_axis.z) < 1e-6) &&
        (std::abs(w_axis.x) < 1e-6 && std::abs(w_axis.y) < 1e-6 && std::abs(w_axis.z - 1.0) < 1e-6);

    slabs.resize(static_cast<size_t>(iu_max - iu_min));
    col_min_iu.assign(slice_sz, std::numeric_limits<int32_t>::max());
    global_min_iu = std::numeric_limits<int32_t>::max();
    col_dV_scratch.assign(slice_sz, 0.0);
    col_dirty_scratch.assign(slice_sz, 0);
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

void AmorphizationField::pos_to_indices(const Vector3D& pos, int& iu, int& iv, int& iw) const {
    const double u = is_canonical_xyz ? pos.x : pos.dot(u_axis);
    const double v = is_canonical_xyz ? pos.y : pos.dot(v_axis);
    const double w = is_canonical_xyz ? pos.z : pos.dot(w_axis);

    iu = static_cast<int>(std::floor(u * inv_du));

    const double fv = (v + half_Lv) * inv_dv;
    if (fv >= 0.0 && fv < static_cast<double>(Nv)) {
        iv = static_cast<int>(fv);
    } else {
        const double vw = wrap_periodic(v, Lv);
        iv = wrap_index(static_cast<int>(std::floor((vw + half_Lv) * inv_dv)), Nv);
    }

    const double fw = (w + half_Lw) * inv_dw;
    if (fw >= 0.0 && fw < static_cast<double>(Nw)) {
        iw = static_cast<int>(fw);
    } else {
        const double ww = wrap_periodic(w, Lw);
        iw = wrap_index(static_cast<int>(std::floor((ww + half_Lw) * inv_dw)), Nw);
    }
}

Vector3D AmorphizationField::indices_to_center_pos(int iu, int iv, int iw) const {
    double uc = (static_cast<double>(iu) + 0.5) * du;
    double vc = -half_Lv + (static_cast<double>(iv) + 0.5) * dv;
    double wc = -half_Lw + (static_cast<double>(iw) + 0.5) * dw;
    if (is_canonical_xyz) return {uc, vc, wc};
    return u_axis * uc + v_axis * vc + w_axis * wc;
}

void AmorphizationField::ensure_depth_index(int iu) {
    if (iu >= iu_min && iu < iu_max) return;
    while (iu < iu_min) {
        slabs.emplace_front();
        --iu_min;
    }
    while (iu >= iu_max) {
        slabs.emplace_back();
        ++iu_max;
    }
}

void AmorphizationField::ensure_slab_allocated(LayerSlab& slab) {
    if (slab.allocated) return;
    slab.f_a.assign(slice_sz, 0.0);
    slab.swelled_fa.assign(slice_sz, 0.0);
    slab.tau_dead.assign(slice_sz, 0.0);
    slab.e_nuc_step.assign(slice_sz, 0.0);
    slab.touched.assign(slice_sz, 0);
    slab.in_receding.assign(slice_sz, 0);
    slab.bucket.assign(slice_sz, -1);
    slab.bucket_pos.assign(slice_sz, 0);
    slab.allocated = true;
}

void AmorphizationField::ensure_ledger_allocated(LayerSlab& slab) {
    if (!slab.ledger.empty()) return;
    slab.ledger.assign(slice_sz, AmorphLedgerEntry{});
}

void AmorphizationField::reclaim_empty_top_slabs() {
    while (slabs.size() > 16 && iu_min < global_min_iu - 4) {
        const LayerSlab& front = slabs.front();
        if (front.allocated && (front.active_count != 0 || front.touched_count != 0)) {
            break;
        }
        slabs.pop_front();
        ++iu_min;
    }
}

bool AmorphizationField::has_ledger(const LayerSlab& slab, int32_t rem) {
    if (slab.ledger_count == 0 || slab.ledger.empty()) return false;
    const auto& le = slab.ledger[static_cast<size_t>(rem)];
    return (le.abs_V != 0 || le.abs_I != 0 || le.abs_He != 0);
}

bool AmorphizationField::is_voxel_active(const LayerSlab& slab, int32_t rem) {
    return (slab.f_a[static_cast<size_t>(rem)] > ACTIVE_FA_EPS) || has_ledger(slab, rem);
}

void AmorphizationField::note_column_active(int32_t iu, int32_t rem) {
    int32_t& cmin = col_min_iu[static_cast<size_t>(rem)];
    if (iu < cmin) {
        cmin = iu;
        if (iu < global_min_iu) {
            global_min_iu = iu;
        }
    }
}

void AmorphizationField::remove_from_partial_bucket(LayerSlab& slab, int32_t rem) {
    const size_t r = static_cast<size_t>(rem);
    const int8_t b = slab.bucket[r];
    if (b < 0) return;

    auto& vec = partial_buckets[static_cast<size_t>(b)];
    const uint32_t pos = slab.bucket_pos[r];
    const uint32_t last_idx = static_cast<uint32_t>(vec.size() - 1);
    if (pos < last_idx) {
        const VoxelCoord moved = vec[last_idx];
        vec[pos] = moved;
        slabs[static_cast<size_t>(moved.iu - iu_min)].bucket_pos[static_cast<size_t>(moved.rem)] = pos;
    }
    vec.pop_back();
    slab.bucket[r] = -1;
    slab.bucket_pos[r] = 0;
}

void AmorphizationField::insert_into_partial_bucket(int32_t iu, int32_t rem, int8_t b, double tau_dead_val) {
    LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    const size_t r = static_cast<size_t>(rem);
    const int8_t old_b = slab.bucket[r];
    if (old_b != b) {
        if (old_b >= 0) {
            remove_from_partial_bucket(slab, rem);
        }
        auto& vec = partial_buckets[static_cast<size_t>(b)];
        slab.bucket[r] = b;
        slab.bucket_pos[r] = static_cast<uint32_t>(vec.size());
        vec.push_back({iu, rem});
    }
    slab.tau_dead[r] = tau_dead_val;
}

int8_t AmorphizationField::classify_bucket(double f_a) const {
    if (!lut_valid) return 0;
    if (lut_gamma_max <= 0.0 || f_a >= lut_f_frozen) return 4;
    if (lut_beta <= 1.0e-12) return 0;
    const double ratio = std::clamp(f_a / lut_f_full, 0.0, 1.0);
    const double arg = -lut_beta * std::pow(ratio, lut_p_rec);
    if (arg <= -EXP_ARG_LIMIT) return 4;
    const double lambda_rel = std::exp(arg);
    if (lambda_rel > B0_LAMBDA_MIN) return 0;
    if (lambda_rel > B1_LAMBDA_MIN) return 1;
    if (lambda_rel > B2_LAMBDA_MIN) return 2;
    return 3;
}

void AmorphizationField::update_voxel_fa_state(int32_t iu, int32_t rem, double f_new) {
    LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    if (!slab.allocated) {
        if (f_new <= ACTIVE_FA_EPS) return;
        ensure_slab_allocated(slab);
    }
    const size_t r = static_cast<size_t>(rem);
    const double f_old = slab.f_a[r];
    const bool had_led = has_ledger(slab, rem);
    const bool was_active = (f_old > ACTIVE_FA_EPS) || had_led;
    const bool now_active = (f_new > ACTIVE_FA_EPS) || had_led;

    if (was_active != now_active) {
        slab.active_count += now_active ? 1 : -1;
        if (now_active) {
            note_column_active(iu, rem);
        }
    } else if (now_active) {
        note_column_active(iu, rem);
    }

    const bool was_thick = (f_old >= cached_thick_thresh);
    const bool now_thick = (f_new >= cached_thick_thresh);
    if (was_thick != now_thick) {
        cached_thick_count += now_thick ? 1 : -1;
    }

    const bool was_hi = (f_old >= HI_FA_THRESH);
    const bool now_hi = (f_new >= HI_FA_THRESH);
    if (was_hi != now_hi) {
        slab.hi_count += now_hi ? 1 : -1;
    }

    const bool was_sat = (f_old >= SAT_FA_THRESH);
    const bool now_sat = (f_new >= SAT_FA_THRESH);
    if (was_sat != now_sat) {
        slab.sat_count += now_sat ? 1 : -1;
    }

    const double eff_ingest_thresh = (last_ingest_thresh > 0.0) ? last_ingest_thresh : cached_thick_thresh;
    if (f_old < eff_ingest_thresh && f_new >= eff_ingest_thresh) {
        newly_amorphized_coords.push_back({iu, rem});
    }

    slab.f_a[r] = f_new;

    // Maintain partial-bucket membership
    const double bucket_f_full = lut_valid ? lut_f_full : 0.995;
    if (f_new > ACTIVE_FA_EPS && f_new < bucket_f_full) {
        const int8_t b = classify_bucket(f_new);
        const double t_dead = (lut_valid && b < 4) ? (current_tau + eval_L_from_fa(f_new)) : 0.0;
        insert_into_partial_bucket(iu, rem, b, t_dead);
    } else {
        if (slab.bucket[r] >= 0) {
            remove_from_partial_bucket(slab, rem);
        }
        slab.tau_dead[r] = 0.0;
        if (f_new >= bucket_f_full) {
            slab.in_receding[r] = 0;
        }
    }
}

void AmorphizationField::add_ledger_entry(int32_t iu, int32_t rem, int32_t dV, int32_t dI, int32_t dHe) {
    if (dV == 0 && dI == 0 && dHe == 0) return;
    ensure_depth_index(iu);
    LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    ensure_slab_allocated(slab);
    ensure_ledger_allocated(slab);

    const size_t r = static_cast<size_t>(rem);
    const bool had_led = has_ledger(slab, rem);
    const bool was_active = (slab.f_a[r] > ACTIVE_FA_EPS) || had_led;

    auto& le = slab.ledger[r];
    le.abs_V += dV;
    le.abs_I += dI;
    le.abs_He += dHe;
    total_abs_V += dV;
    total_abs_I += dI;
    total_abs_He += dHe;

    const bool now_led = (le.abs_V != 0 || le.abs_I != 0 || le.abs_He != 0);
    if (had_led != now_led) {
        slab.ledger_count += now_led ? 1 : -1;
    }
    const bool now_active = (slab.f_a[r] > ACTIVE_FA_EPS) || now_led;
    if (was_active != now_active) {
        slab.active_count += now_active ? 1 : -1;
    }
    if (now_active) {
        note_column_active(iu, rem);
    }
}

void AmorphizationField::queue_receding_ledger(int32_t iu, int32_t rem) {
    LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    const size_t r = static_cast<size_t>(rem);
    if (!slab.in_receding[r] && has_ledger(slab, rem)) {
        slab.in_receding[r] = 1;
        receding_ledger_coords.push_back({iu, rem});
    }
}

void AmorphizationField::release_voxel_ledger(
    int32_t iu,
    int32_t rem,
    PersistentDefectRegistry& registry,
    SurfaceHeightField* surf_field,
    double current_dpa
) {
    LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    if (!has_ledger(slab, rem)) return;

    const size_t r = static_cast<size_t>(rem);
    auto& le = slab.ledger[r];
    const int32_t n_ann = std::min(le.abs_V, le.abs_I);
    le.abs_V -= n_ann;
    le.abs_I -= n_ann;
    total_abs_V -= n_ann;
    total_abs_I -= n_ann;

    const int iv = rem / Nw;
    const int iw = rem % Nw;
    Vector3D cpos = indices_to_center_pos(iu, iv, iw);
    if (surf_field) {
        const double h_loc = surf_field->get_height_A(cpos);
        const double u_cur = is_canonical_xyz ? cpos.x : cpos.dot(u_axis);
        if (u_cur < h_loc + 0.5 * du) {
            cpos += u_axis * ((h_loc + 0.5 * du) - u_cur);
        }
    }
    while (le.abs_I > 0) {
        registry.add_defect(DefectType::INTERSTITIAL, cpos, current_dpa);
        le.abs_I--;
        total_abs_I--;
    }
    while (le.abs_V > 0) {
        registry.add_defect(DefectType::VACANCY, cpos, current_dpa);
        le.abs_V--;
        total_abs_V--;
    }
    if (le.abs_He > 0) {
        registry.push_released_he_event(cpos, le.abs_He, false);
        total_abs_He -= le.abs_He;
        le.abs_He = 0;
    }

    slab.ledger_count--;
    slab.in_receding[r] = 0;
    if (slab.f_a[r] <= ACTIVE_FA_EPS) {
        slab.active_count--;
    }
}

void AmorphizationField::clear_voxel_completely(int32_t iu, int32_t rem) {
    LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    if (!slab.allocated) return;
    const size_t r = static_cast<size_t>(rem);
    const bool had_led = has_ledger(slab, rem);
    const double f_old = slab.f_a[r];
    const bool was_active = (f_old > ACTIVE_FA_EPS) || had_led;

    if (had_led) {
        auto& le = slab.ledger[r];
        le.abs_V = 0;
        le.abs_I = 0;
        le.abs_He = 0;
        slab.ledger_count--;
    }
    if (f_old >= cached_thick_thresh) cached_thick_count--;
    if (f_old >= HI_FA_THRESH) slab.hi_count--;
    if (f_old >= SAT_FA_THRESH) slab.sat_count--;
    if (slab.bucket[r] >= 0) remove_from_partial_bucket(slab, rem);

    slab.f_a[r] = 0.0;
    slab.swelled_fa[r] = 0.0;
    slab.tau_dead[r] = 0.0;
    slab.in_receding[r] = 0;
    if (was_active) {
        slab.active_count--;
    }
}

void AmorphizationField::commit_swelling_delta(
    LayerSlab& slab,
    int32_t rem,
    double f_target,
    double eps_am,
    SurfaceHeightField* surf_field,
    bool force_flush_zero
) {
    const size_t r = static_cast<size_t>(rem);
    const double df_sw = f_target - slab.swelled_fa[r];
    if (eps_am <= 0.0) {
        slab.swelled_fa[r] = f_target;
        return;
    }
    if (std::abs(df_sw) > 1.0e-15 || (force_flush_zero && f_target == 0.0 && slab.swelled_fa[r] != 0.0)) {
        const double dV_sw = eps_am * df_sw * voxel_vol_A3;
        total_swelling_vol_A3 += dV_sw;
        slab.swelled_fa[r] = f_target;
        if (surf_field) {
            col_dV_scratch[r] -= dV_sw;
            if (!col_dirty_scratch[r]) {
                col_dirty_scratch[r] = 1;
                dirty_cols_scratch.push_back(rem);
            }
        }
    }
}

void AmorphizationField::flush_dirty_columns(SurfaceHeightField* surf_field, double sigma_A) {
    if (!dirty_cols_scratch.empty()) {
        if (surf_field) {
            surf_field->deposit_volume_grid_vw(Nv, Nw, dv, dw, col_dV_scratch, dirty_cols_scratch, sigma_A);
        }
        for (int c : dirty_cols_scratch) {
            col_dV_scratch[static_cast<size_t>(c)] = 0.0;
            col_dirty_scratch[static_cast<size_t>(c)] = 0;
        }
        dirty_cols_scratch.clear();
    }
}

void AmorphizationField::build_lut(
    double T_K,
    double f_full,
    double e_min,
    double e_pkt,
    double p_rec,
    double nu_rec
) {
    lut_T_K = T_K;
    lut_f_full = f_full;
    lut_e_min = e_min;
    lut_e_pkt = e_pkt;
    lut_p_rec = p_rec;
    lut_nu_rec = nu_rec;

    const double inv_kBT = 1.0 / (KB_EV_K * std::max(1.0, T_K));
    const double arg_min = -e_min * inv_kBT;
    lut_gamma_max = (arg_min <= -EXP_ARG_LIMIT) ? 0.0 : (nu_rec * std::exp(arg_min));
    lut_beta = (e_pkt - e_min) * inv_kBT;
    lut_y_max = std::log(f_full / F_CUT_ZERO);

    // Compute exact freezing threshold matching original E_rec >= 70 * kB * T cutoff
    if (lut_gamma_max <= 0.0) {
        lut_f_frozen = 0.0;
    } else if (e_pkt * inv_kBT > EXP_ARG_LIMIT && e_pkt > e_min + 1.0e-15) {
        const double frac = (EXP_ARG_LIMIT / inv_kBT - e_min) / (e_pkt - e_min);
        lut_f_frozen = (frac <= 0.0) ? 0.0 : (f_full * std::pow(std::clamp(frac, 0.0, 1.0), 1.0 / p_rec));
    } else {
        lut_f_frozen = f_full;
    }

    // Build backward-integrated lifetime table on [lut_y_min, lut_y_max]
    if (lut_gamma_max > 0.0 && lut_f_frozen > F_CUT_ZERO) {
        lut_y_min = (lut_f_frozen < f_full) ? std::max(0.0, std::log(f_full / lut_f_frozen)) : 0.0;
        if (lut_y_min >= lut_y_max) {
            lut_f_frozen = 0.0;
            lut_dy = 1.0;
            lut_inv_dy = 1.0;
            L_tab.fill(0.0);
        } else {
            lut_dy = (lut_y_max - lut_y_min) / static_cast<double>(N_LUT);
            lut_inv_dy = 1.0 / lut_dy;

            // 4-point Gauss-Legendre nodes & weights on [-1, 1]
            static constexpr double gl_x[4] = {
                -0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526
            };
            static constexpr double gl_w[4] = {
                0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538
            };

            auto eval_log_a = [&](double y) -> double {
                return std::min(EXP_ARG_LIMIT, lut_beta * std::exp(-p_rec * y));
            };

            L_tab[N_LUT] = 0.0;
            const double half_dy = 0.5 * lut_dy;
            for (int k = N_LUT - 1; k >= 0; --k) {
                const double y0 = lut_y_min + static_cast<double>(k) * lut_dy;
                const double y1 = y0 + lut_dy;
                const double mid = y0 + half_dy;
                double integral = 0.0;
                for (int q = 0; q < 4; ++q) {
                    integral += gl_w[q] * std::exp(eval_log_a(mid + half_dy * gl_x[q]));
                }
                integral *= half_dy;
                L_tab[static_cast<size_t>(k)] = L_tab[static_cast<size_t>(k + 1)] + integral;

                const double log_a0 = eval_log_a(y0);
                const double log_a1 = eval_log_a(y1);
                const double d_log_a = log_a0 - log_a1;
                if (d_log_a > 1.0e-4) {
                    const double r_k = d_log_a * lut_inv_dy;
                    r_tab[static_cast<size_t>(k)] = r_k;
                    inv_r_tab[static_cast<size_t>(k)] = 1.0 / r_k;
                    one_minus_exp_tab[static_cast<size_t>(k)] = -std::expm1(-d_log_a);
                } else {
                    r_tab[static_cast<size_t>(k)] = 0.0;
                    inv_r_tab[static_cast<size_t>(k)] = 0.0;
                    one_minus_exp_tab[static_cast<size_t>(k)] = 0.0;
                }
            }
        }
    } else {
        lut_y_min = 0.0;
        lut_dy = 1.0;
        lut_inv_dy = 1.0;
        L_tab.fill(0.0);
    }

    // Precompute tight upper bounds max_g_bucket[b] = max_{f in [f_lo, f_hi]} f * exp(-beta * (f/f_full)^p_rec)
    auto eval_g = [&](double f) -> double {
        if (f <= 0.0) return 0.0;
        const double r = std::clamp(f / f_full, 0.0, 1.0);
        const double arg = -lut_beta * std::pow(r, p_rec);
        return (arg <= -EXP_ARG_LIMIT) ? 0.0 : (f * std::exp(arg));
    };
    auto lambda_to_f = [&](double lam) -> double {
        if (lut_beta <= 1.0e-12) return lut_f_frozen;
        const double val = -std::log(lam) / lut_beta;
        return std::clamp(f_full * std::pow(val, 1.0 / p_rec), F_CUT_ZERO, lut_f_frozen);
    };

    max_g_bucket.fill(0.0);
    if (lut_gamma_max > 0.0 && lut_f_frozen > F_CUT_ZERO) {
        const double f_b0_hi = lambda_to_f(B0_LAMBDA_MIN);
        const double f_b1_hi = lambda_to_f(B1_LAMBDA_MIN);
        const double f_b2_hi = lambda_to_f(B2_LAMBDA_MIN);
        const double f_lo_arr[4] = {F_CUT_ZERO, f_b0_hi, f_b1_hi, f_b2_hi};
        const double f_hi_arr[4] = {f_b0_hi, f_b1_hi, f_b2_hi, lut_f_frozen};
        const double f_peak = (lut_beta * p_rec > 1.0e-12)
            ? (f_full * std::pow(1.0 / (lut_beta * p_rec), 1.0 / p_rec))
            : f_full;

        for (int b = 0; b < 4; ++b) {
            const double lo = f_lo_arr[b];
            const double hi = f_hi_arr[b];
            if (hi < lo) continue;
            double mg = std::max(eval_g(lo), eval_g(hi));
            if (f_peak >= lo && f_peak <= hi) {
                mg = std::max(mg, eval_g(f_peak));
            }
            max_g_bucket[static_cast<size_t>(b)] = mg;
        }
    }

    lut_valid = true;
}

double AmorphizationField::eval_L_from_fa(double f_a) const {
    if (!lut_valid || lut_gamma_max <= 0.0 || f_a <= F_CUT_ZERO) return 0.0;
    if (f_a >= lut_f_frozen) return L_tab[0];
    const double y = std::log(lut_f_full / f_a);
    if (y <= lut_y_min) return L_tab[0];
    if (y >= lut_y_max) return 0.0;

    const double pos = (y - lut_y_min) * lut_inv_dy;
    const int k = std::clamp(static_cast<int>(pos), 0, N_LUT - 1);
    const size_t ku = static_cast<size_t>(k);
    const double u = y - (lut_y_min + static_cast<double>(k) * lut_dy);
    const double dL = L_tab[ku] - L_tab[ku + 1];
    const double om = one_minus_exp_tab[ku];
    if (om > 0.0) {
        const double frac = (-std::expm1(-r_tab[ku] * u)) / om;
        return std::max(0.0, L_tab[ku] - dL * std::clamp(frac, 0.0, 1.0));
    }
    return std::max(0.0, L_tab[ku] - dL * std::clamp(u * lut_inv_dy, 0.0, 1.0));
}

double AmorphizationField::eval_fa_from_L(double L_rem) const {
    if (!lut_valid || lut_gamma_max <= 0.0 || lut_f_frozen <= F_CUT_ZERO) return 0.0;
    if (L_rem <= 0.0) return 0.0;
    if (L_rem >= L_tab[0]) return lut_f_frozen;

    // L_tab is strictly decreasing from L_tab[0] to L_tab[N_LUT] = 0.0
    int lo = 0;
    int hi = N_LUT;
    while (hi - lo > 1) {
        const int mid = (lo + hi) >> 1;
        if (L_tab[static_cast<size_t>(mid)] >= L_rem) {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    const size_t ku = static_cast<size_t>(lo);
    const double L0 = L_tab[ku];
    const double L1 = L_tab[ku + 1];
    const double dL = L0 - L1;
    double y = lut_y_min + static_cast<double>(lo) * lut_dy;
    if (dL > 0.0) {
        const double s = std::clamp((L0 - L_rem) / dL, 0.0, 1.0);
        const double om = one_minus_exp_tab[ku];
        if (om > 0.0) {
            const double arg = std::max(1.0e-300, 1.0 - s * om);
            const double u = -inv_r_tab[ku] * std::log(arg);
            y += std::clamp(u, 0.0, lut_dy);
        } else {
            y += s * lut_dy;
        }
    }

    const double f = lut_f_full * std::exp(-y);
    return (f < F_CUT_ZERO) ? 0.0 : std::min(f, lut_f_frozen);
}

double AmorphizationField::eval_live_fa(const LayerSlab& slab, int32_t rem) const {
    if (!slab.allocated) return 0.0;
    const size_t r = static_cast<size_t>(rem);
    const int8_t b = slab.bucket[r];
    if (b < 0 || b == 4 || !lut_valid) {
        return slab.f_a[r];
    }
    return eval_fa_from_L(slab.tau_dead[r] - current_tau);
}

void AmorphizationField::rebase_clock_if_needed() {
    if (current_tau <= 1.0e8) return;
    const double shift = current_tau;
    for (int b = 0; b < 4; ++b) {
        for (const VoxelCoord& vc : partial_buckets[static_cast<size_t>(b)]) {
            slabs[static_cast<size_t>(vc.iu - iu_min)].tau_dead[static_cast<size_t>(vc.rem)] -= shift;
        }
        last_flush_tau[static_cast<size_t>(b)] -= shift;
    }
    current_tau = 0.0;
}

void AmorphizationField::flush_partial_bucket(
    int b,
    double eps_am,
    double f_rel,
    PersistentDefectRegistry& registry,
    SurfaceHeightField* surf_field,
    double current_dpa
) {
    auto& vec = partial_buckets[static_cast<size_t>(b)];
    size_t i = 0;
    while (i < vec.size()) {
        const VoxelCoord vc = vec[i];
        LayerSlab& slab = slabs[static_cast<size_t>(vc.iu - iu_min)];
        const size_t r = static_cast<size_t>(vc.rem);
        const double f_live = eval_fa_from_L(slab.tau_dead[r] - current_tau);

        commit_swelling_delta(slab, vc.rem, f_live, eps_am, surf_field, true);

        if (f_live <= 0.0) {
            if (has_ledger(slab, vc.rem)) {
                release_voxel_ledger(vc.iu, vc.rem, registry, surf_field, current_dpa);
            }
            update_voxel_fa_state(vc.iu, vc.rem, 0.0);
            // Current index i now holds the swapped-in tail element
            continue;
        }

        if (f_live < f_rel && has_ledger(slab, vc.rem)) {
            release_voxel_ledger(vc.iu, vc.rem, registry, surf_field, current_dpa);
        }

        const int8_t b_new = classify_bucket(f_live);
        if (b_new == b) {
            const double saved_tau_dead = slab.tau_dead[r];
            update_voxel_fa_state(vc.iu, vc.rem, f_live);
            slab.tau_dead[r] = saved_tau_dead;
            ++i;
        } else {
            update_voxel_fa_state(vc.iu, vc.rem, f_live);
            // Voxel was swap-removed out of bucket b; re-check slot i
        }
    }
    last_flush_tau[static_cast<size_t>(b)] = current_tau;
}

void AmorphizationField::flush_all_partial_buckets(
    double eps_am,
    double f_rel,
    PersistentDefectRegistry& registry,
    SurfaceHeightField* surf_field,
    double current_dpa
) {
    for (int b = 0; b < 4; ++b) {
        if (!partial_buckets[static_cast<size_t>(b)].empty()) {
            flush_partial_bucket(b, eps_am, f_rel, registry, surf_field, current_dpa);
        }
        last_flush_tau[static_cast<size_t>(b)] = current_tau;
    }
}

void AmorphizationField::ensure_lut_for_params(
    double T_K,
    const SimulationConfig& cfg,
    PersistentDefectRegistry& registry,
    SurfaceHeightField* surf_field,
    double current_dpa
) {
    const double T = std::max(1.0, T_K);
    const double f_full = std::clamp(cfg.am_ingest_thresh, 0.50, 0.99);
    const double f_rel = std::clamp(cfg.am_release_thresh, 0.05, f_full - 0.05);
    const double e_min = std::max(0.10, cfg.am_rec_emin_eV);
    const double e_pkt = std::max(e_min, cfg.am_rec_epocket_eV);
    const double p_rec = std::max(0.5, cfg.am_rec_power);
    const double nu_rec = std::max(1.0, cfg.am_rec_nu0_s);
    const double eps_am = std::max(0.0, cfg.am_swelling_strain);

    if (lut_valid &&
        std::abs(T - lut_T_K) < 1.0e-9 &&
        std::abs(f_full - lut_f_full) < 1.0e-12 &&
        std::abs(e_min - lut_e_min) < 1.0e-12 &&
        std::abs(e_pkt - lut_e_pkt) < 1.0e-12 &&
        std::abs(p_rec - lut_p_rec) < 1.0e-12 &&
        std::abs(nu_rec - lut_nu_rec) < 1.0e-6) {
        return;
    }

    // Flush existing partial voxels at the OLD temperature/LUT before switching epoch
    if (lut_valid) {
        flush_all_partial_buckets(eps_am, f_rel, registry, surf_field, current_dpa);
    }

    current_tau = 0.0;
    last_flush_tau.fill(0.0);
    build_lut(T, f_full, e_min, e_pkt, p_rec, nu_rec);

    // Collect and re-classify all partial voxels (including any previously frozen or pre-LUT voxels)
    std::vector<VoxelCoord> to_reclass;
    size_t tot = 0;
    for (int b = 0; b < N_BUCKETS; ++b) tot += partial_buckets[static_cast<size_t>(b)].size();
    to_reclass.reserve(tot);
    for (int b = 0; b < N_BUCKETS; ++b) {
        auto& vec = partial_buckets[static_cast<size_t>(b)];
        for (const VoxelCoord& vc : vec) {
            LayerSlab& slab = slabs[static_cast<size_t>(vc.iu - iu_min)];
            slab.bucket[static_cast<size_t>(vc.rem)] = -1;
            slab.bucket_pos[static_cast<size_t>(vc.rem)] = 0;
            to_reclass.push_back(vc);
        }
        vec.clear();
    }
    for (const VoxelCoord& vc : to_reclass) {
        LayerSlab& slab = slabs[static_cast<size_t>(vc.iu - iu_min)];
        const double f_val = slab.f_a[static_cast<size_t>(vc.rem)];
        if (f_val > ACTIVE_FA_EPS && f_val < f_full) {
            const int8_t b = classify_bucket(f_val);
            const double t_dead = (b < 4) ? eval_L_from_fa(f_val) : 0.0;
            insert_into_partial_bucket(vc.iu, vc.rem, b, t_dead);
        }
    }
}

bool AmorphizationField::has_crystalline_neighbor(int iu, int iv, int iw, double cryst_thresh) const {
    const int du_off[6] = {-1, 1, 0, 0, 0, 0};
    const int dv_off[6] = {0, 0, -1, 1, 0, 0};
    const int dw_off[6] = {0, 0, 0, 0, -1, 1};
    for (int d = 0; d < 6; ++d) {
        const int nu = iu + du_off[d];
        if (nu < iu_min || nu >= iu_max) {
            // Deeper bulk beyond iu_max is pristine crystalline silicon
            if (nu >= iu_max) return true;
            continue;
        }
        const LayerSlab& nslab = slabs[static_cast<size_t>(nu - iu_min)];
        if (!nslab.allocated) {
            if (nu >= iu_min) return true;
            continue;
        }
        const int nv = wrap_index(iv + dv_off[d], Nv);
        const int nw = wrap_index(iw + dw_off[d], Nw);
        const int32_t nrem = nv * Nw + nw;
        if (eval_live_fa(nslab, nrem) < cryst_thresh) {
            return true;
        }
    }
    return false;
}

double AmorphizationField::get_fraction(const Vector3D& pos) const {
    int iu = 0, iv = 0, iw = 0;
    pos_to_indices(pos, iu, iv, iw);
    if (iu < iu_min || iu >= iu_max) return 0.0;
    const LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    if (!slab.allocated) return 0.0;
    return eval_live_fa(slab, iv * Nw + iw);
}

double AmorphizationField::get_fraction_trilinear(const Vector3D& pos) const {
    if (slabs.empty() || Nv <= 0 || Nw <= 0) return 0.0;
    const double u = is_canonical_xyz ? pos.x : pos.dot(u_axis);
    const double v = wrap_periodic(is_canonical_xyz ? pos.y : pos.dot(v_axis), Lv);
    const double w = wrap_periodic(is_canonical_xyz ? pos.z : pos.dot(w_axis), Lw);

    // Continuous voxel-center coordinates: center of index i is (i + 0.5) * d
    const double fu = (u * inv_du) - 0.5;
    const double fv = ((v + half_Lv) * inv_dv) - 0.5;
    const double fw = ((w + half_Lw) * inv_dw) - 0.5;

    const int iu0 = static_cast<int>(std::floor(fu));
    const int iv0 = static_cast<int>(std::floor(fv));
    const int iw0 = static_cast<int>(std::floor(fw));

    const double tu = fu - static_cast<double>(iu0);
    const double tv = fv - static_cast<double>(iv0);
    const double tw = fw - static_cast<double>(iw0);

    auto sample = [&](int iu, int iv, int iw) -> double {
        if (iu < iu_min || iu >= iu_max) return 0.0;
        const LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
        if (!slab.allocated) return 0.0;
        return eval_live_fa(slab, wrap_index(iv, Nv) * Nw + wrap_index(iw, Nw));
    };

    const double c000 = sample(iu0,     iv0,     iw0);
    const double c100 = sample(iu0 + 1, iv0,     iw0);
    const double c010 = sample(iu0,     iv0 + 1, iw0);
    const double c110 = sample(iu0 + 1, iv0 + 1, iw0);
    const double c001 = sample(iu0,     iv0,     iw0 + 1);
    const double c101 = sample(iu0 + 1, iv0,     iw0 + 1);
    const double c011 = sample(iu0,     iv0 + 1, iw0 + 1);
    const double c111 = sample(iu0 + 1, iv0 + 1, iw0 + 1);

    const double c00 = c000 * (1.0 - tu) + c100 * tu;
    const double c10 = c010 * (1.0 - tu) + c110 * tu;
    const double c01 = c001 * (1.0 - tu) + c101 * tu;
    const double c11 = c011 * (1.0 - tu) + c111 * tu;

    const double c0 = c00 * (1.0 - tv) + c10 * tv;
    const double c1 = c01 * (1.0 - tv) + c11 * tv;

    return std::clamp(c0 * (1.0 - tw) + c1 * tw, 0.0, 1.0);
}

double AmorphizationField::get_surface_fraction(const Vector3D& pos, double surface_h_A) const {
    const int iu = static_cast<int>(std::floor((surface_h_A + 0.5 * du) * inv_du));
    if (iu < iu_min || iu >= iu_max) return 0.0;
    const LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    if (!slab.allocated) return 0.0;

    const double v = wrap_periodic(is_canonical_xyz ? pos.y : pos.dot(v_axis), Lv);
    const double w = wrap_periodic(is_canonical_xyz ? pos.z : pos.dot(w_axis), Lw);
    const int iv = wrap_index(static_cast<int>(std::floor((v + half_Lv) * inv_dv)), Nv);
    const int iw = wrap_index(static_cast<int>(std::floor((w + half_Lw) * inv_dw)), Nw);
    return eval_live_fa(slab, iv * Nw + iw);
}

void AmorphizationField::deposit_nuclear_energy(const Vector3D& pos, double energy_eV) {
    if (energy_eV <= 0.0) return;
    int iu = 0, iv = 0, iw = 0;
    pos_to_indices(pos, iu, iv, iw);
    ensure_depth_index(iu);
    LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    ensure_slab_allocated(slab);

    const int32_t rem = iv * Nw + iw;
    const size_t r = static_cast<size_t>(rem);
    slab.e_nuc_step[r] += energy_eV * inv_voxel_vol_A3;
    if (!slab.touched[r]) {
        slab.touched[r] = 1;
        slab.touched_count++;
        touched_coords.push_back({iu, rem});
    }
}

void AmorphizationField::apply_cascade_damage_and_ibiec(
    double T_K,
    const SimulationConfig& cfg,
    SurfaceHeightField* surf_field
) {
    if (touched_coords.empty()) return;

    const double T = std::max(1.0, T_K);
    const double e_crit = std::max(0.05, cfg.am_crit_eV_A3);
    const double inv_e_crit = 1.0 / e_crit;
    const double gamma_het = std::max(0.0, cfg.am_het_gain);
    const double ibiec_arg = -cfg.am_ibiec_ea_eV / (KB_EV_K * T);
    const double ibiec_factor = (ibiec_arg < -EXP_ARG_LIMIT) ? 0.0 : (cfg.am_ibiec_kappa * std::exp(ibiec_arg));
    const double eps_am = std::max(0.0, cfg.am_swelling_strain);
    const double f_full_cfg = std::clamp(cfg.am_ingest_thresh, 0.50, 0.99);
    const double bucket_f_full = lut_valid ? lut_f_full : f_full_cfg;

    for (const VoxelCoord& vc : touched_coords) {
        LayerSlab& slab = slabs[static_cast<size_t>(vc.iu - iu_min)];
        const size_t r = static_cast<size_t>(vc.rem);
        const double e_nuc = slab.e_nuc_step[r];
        slab.e_nuc_step[r] = 0.0;
        slab.touched[r] = 0;
        slab.touched_count--;
        if (e_nuc <= 0.0) continue;

        const double f_old = eval_live_fa(slab, vc.rem);
        const double norm_e = e_nuc * inv_e_crit;
        const double df_plus = norm_e * (1.0 + gamma_het * f_old);

        // Prompt interfacial IBIEC acts exclusively on partially amorphous or C-A interface voxels
        double df_ibiec = 0.0;
        if (ibiec_factor > 0.0) {
            bool is_interface = (f_old > F_CUT_ZERO && f_old < 1.0);
            if (!is_interface && f_old >= 1.0 - F_CUT_ZERO) {
                const int iv = vc.rem / Nw;
                const int iw = vc.rem % Nw;
                is_interface = has_crystalline_neighbor(vc.iu, iv, iw, HI_FA_THRESH);
            }
            if (is_interface) {
                df_ibiec = -ibiec_factor * norm_e;
            }
        }

        double f_new = std::clamp(f_old + df_plus + df_ibiec, 0.0, 1.0);
        if (f_new < F_CUT_ZERO) f_new = 0.0;

        commit_swelling_delta(slab, vc.rem, f_new, eps_am, surf_field, true);
        update_voxel_fa_state(vc.iu, vc.rem, f_new);

        if (f_new < bucket_f_full && has_ledger(slab, vc.rem)) {
            queue_receding_ledger(vc.iu, vc.rem);
        }
    }
    flush_dirty_columns(surf_field, cfg.surface_splat_sigma_A);
    touched_coords.clear();
}

bool AmorphizationField::ingest_he_atom(const Vector3D& pos, int32_t count, double ingest_thresh) {
    if (count <= 0) return false;
    int iu = 0, iv = 0, iw = 0;
    pos_to_indices(pos, iu, iv, iw);
    if (iu < iu_min || iu >= iu_max) return false;
    const LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
    if (!slab.allocated) return false;
    const int32_t rem = iv * Nw + iw;
    if (eval_live_fa(slab, rem) < ingest_thresh) return false;
    add_ledger_entry(iu, rem, 0, 0, count);
    return true;
}

int AmorphizationField::ingest_defects_in_amorphous_voxels(
    PersistentDefectRegistry& registry,
    double ingest_thresh
) {
    // Incremental exact ingestion: check only newly added/moved defects + newly amorphized voxels
    if (registry.count_active_vacancies() <= 0 && registry.count_active_interstitials() <= 0) {
        newly_amorphized_coords.clear();
        registry.clear_pending_amorph_check_ids();
        last_ingested_registry = &registry;
        last_ingest_thresh = ingest_thresh;
        return 0;
    }

    std::vector<int32_t> to_ingest;
    to_ingest.reserve(64);
    const auto& all_defs = registry.get_all_defects();

    if (&registry == last_ingested_registry && std::abs(ingest_thresh - last_ingest_thresh) < 1.0e-12) {
        thread_local std::unordered_set<int32_t> seen_ids;
        thread_local std::vector<int32_t> box_ids;
        seen_ids.clear();

        for (int32_t did : registry.get_pending_amorph_check_ids()) {
            if (did < 0 || did >= static_cast<int32_t>(all_defs.size())) continue;
            const auto& d = all_defs[did];
            if (!d.active) continue;
            if (get_fraction(d.pos) >= ingest_thresh && seen_ids.insert(did).second) {
                to_ingest.push_back(did);
            }
        }

        if (!newly_amorphized_coords.empty()) {
            const Vector3D half_ext{
                0.5 * (std::abs(u_axis.x) * du + std::abs(v_axis.x) * dv + std::abs(w_axis.x) * dw) + 1.0e-6,
                0.5 * (std::abs(u_axis.y) * du + std::abs(v_axis.y) * dv + std::abs(w_axis.y) * dw) + 1.0e-6,
                0.5 * (std::abs(u_axis.z) * du + std::abs(v_axis.z) * dv + std::abs(w_axis.z) * dw) + 1.0e-6
            };
            for (const VoxelCoord& vc : newly_amorphized_coords) {
                if (vc.iu < iu_min || vc.iu >= iu_max) continue;
                const LayerSlab& slab = slabs[static_cast<size_t>(vc.iu - iu_min)];
                if (!slab.allocated || eval_live_fa(slab, vc.rem) < ingest_thresh) continue;
                const int iv = vc.rem / Nw;
                const int iw = vc.rem % Nw;
                const Vector3D center = indices_to_center_pos(vc.iu, iv, iw);
                box_ids.clear();
                registry.query_defect_ids_in_aabb(center - half_ext, center + half_ext, box_ids);
                for (int32_t did : box_ids) {
                    if (did < 0 || did >= static_cast<int32_t>(all_defs.size())) continue;
                    const auto& d = all_defs[did];
                    if (d.active && get_fraction(d.pos) >= ingest_thresh && seen_ids.insert(did).second) {
                        to_ingest.push_back(did);
                    }
                }
            }
        }
        std::sort(to_ingest.begin(), to_ingest.end());
    } else {
        registry.for_each_defect_in_all_voxels([&](int32_t did) {
            if (did < 0 || did >= static_cast<int32_t>(all_defs.size())) return;
            const auto& d = all_defs[did];
            if (d.active && get_fraction(d.pos) >= ingest_thresh) {
                to_ingest.push_back(did);
            }
        });
        std::sort(to_ingest.begin(), to_ingest.end());
        last_ingested_registry = &registry;
        last_ingest_thresh = ingest_thresh;
    }

    newly_amorphized_coords.clear();
    registry.clear_pending_amorph_check_ids();
    if (to_ingest.empty()) return 0;

    std::vector<int32_t> touched_cids;
    touched_cids.reserve(to_ingest.size());

    for (int32_t did : to_ingest) {
        const auto& d = registry.get_defect(did);
        if (!d.active) continue;
        const DefectType dtype = d.type;
        const Vector3D dpos = d.pos;
        const int32_t cid = d.cluster_id;

        int iu = 0, iv = 0, iw = 0;
        pos_to_indices(dpos, iu, iv, iw);
        if (iu < iu_min || iu >= iu_max) continue;

        if (cid >= 0) touched_cids.push_back(cid);
        registry.remove_defect(did);

        const int32_t rem = iv * Nw + iw;
        if (dtype == DefectType::VACANCY) {
            add_ledger_entry(iu, rem, 1, 0, 0);
        } else {
            add_ledger_entry(iu, rem, 0, 1, 0);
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
    if (delta_t_s <= 1.0e-18 || T_K <= 1.0 || global_min_iu == std::numeric_limits<int32_t>::max()) return;

    const double T = std::max(1.0, T_K);
    const double f_full = std::clamp(cfg.am_ingest_thresh, 0.50, 0.99);
    const double f_rel = std::clamp(cfg.am_release_thresh, 0.05, f_full - 0.05);
    const double eps_am = std::max(0.0, cfg.am_swelling_strain);

    // Ensure constant-temperature Arrhenius-clock LUT matches current parameters
    ensure_lut_for_params(T, cfg, registry, surf_field, current_dpa);

    // Advance dimensionless Arrhenius clock
    if (lut_gamma_max > 0.0) {
        current_tau += lut_gamma_max * delta_t_s;
    }

    // Flush any partial rate bucket whose maximum possible drift exceeds eps_f
    const double eps_f = surf_field ? 1.0e-4 : 1.0e-2;
    if (lut_gamma_max > 0.0) {
        for (int b = 0; b < 4; ++b) {
            const size_t bu = static_cast<size_t>(b);
            if (partial_buckets[bu].empty()) {
                last_flush_tau[bu] = current_tau;
                continue;
            }
            const double dtau_since = current_tau - last_flush_tau[bu];
            if (dtau_since * max_g_bucket[bu] >= eps_f) {
                flush_partial_bucket(b, eps_am, f_rel, registry, surf_field, current_dpa);
            }
        }
    }

    // Always inspect the tiny set of voxels with non-zero ledger below f_full (typically 0 below 650 K)
    if (!receding_ledger_coords.empty()) {
        size_t wpos = 0;
        for (size_t i = 0; i < receding_ledger_coords.size(); ++i) {
            const VoxelCoord vc = receding_ledger_coords[i];
            if (vc.iu < iu_min || vc.iu >= iu_max) continue;
            LayerSlab& slab = slabs[static_cast<size_t>(vc.iu - iu_min)];
            if (!slab.allocated) continue;
            const size_t r = static_cast<size_t>(vc.rem);
            if (!slab.in_receding[r] || !has_ledger(slab, vc.rem)) {
                slab.in_receding[r] = 0;
                continue;
            }

            const double f_live = eval_live_fa(slab, vc.rem);
            if (f_live >= f_full) {
                slab.in_receding[r] = 0;
                continue;
            }

            if (f_live < f_rel) {
                commit_swelling_delta(slab, vc.rem, f_live, eps_am, surf_field, true);
                release_voxel_ledger(vc.iu, vc.rem, registry, surf_field, current_dpa);
                update_voxel_fa_state(vc.iu, vc.rem, f_live);
            } else {
                receding_ledger_coords[wpos++] = vc;
            }
        }
        receding_ledger_coords.resize(wpos);
    }

    // B2: Planar C-A interface SPER front recession (skipped completely at low T where df_sper_max <= 1e-12)
    const double sper_arg = -cfg.am_sper_ea_eV / (KB_EV_K * T);
    const double v_sper = (sper_arg < -EXP_ARG_LIMIT) ? 0.0 : (cfg.am_sper_v0_A_s * std::exp(sper_arg));
    const double df_sper_max = (v_sper * delta_t_s) * inv_du;

    if (df_sper_max > 1.0e-12) {
        thread_local std::vector<VoxelCoord> sper_targets;
        sper_targets.clear();

        const int nu = iu_max - iu_min;
        const int32_t full_slice_i32 = static_cast<int32_t>(slice_sz);
        for (int layer = 0; layer < nu; ++layer) {
            const LayerSlab& slab = slabs[static_cast<size_t>(layer)];
            if (!slab.allocated || slab.hi_count == 0) continue;

            // Fast O(1) skip for strictly interior fully-saturated amorphous layers
            if (layer > 0 && layer + 1 < nu) {
                const LayerSlab& prev = slabs[static_cast<size_t>(layer - 1)];
                const LayerSlab& next = slabs[static_cast<size_t>(layer + 1)];
                if (prev.allocated && next.allocated &&
                    prev.sat_count == full_slice_i32 &&
                    slab.sat_count == full_slice_i32 &&
                    next.sat_count == full_slice_i32) {
                    continue;
                }
            }

            const int32_t iu = iu_min + layer;
            for (int32_t rem = 0; rem < full_slice_i32; ++rem) {
                if (slab.f_a[static_cast<size_t>(rem)] >= f_full) {
                    const int iv = rem / Nw;
                    const int iw = rem % Nw;
                    if (has_crystalline_neighbor(iu, iv, iw, f_rel)) {
                        sper_targets.push_back({iu, rem});
                    }
                }
            }
        }

        for (const VoxelCoord& vc : sper_targets) {
            LayerSlab& slab = slabs[static_cast<size_t>(vc.iu - iu_min)];
            const size_t r = static_cast<size_t>(vc.rem);
            const double f_old = slab.f_a[r];
            double f_new = std::max(0.0, f_old - std::min(f_old, df_sper_max));
            if (f_new < F_CUT_ZERO) f_new = 0.0;

            commit_swelling_delta(slab, vc.rem, f_new, eps_am, surf_field, true);

            if (f_new < f_rel && has_ledger(slab, vc.rem)) {
                release_voxel_ledger(vc.iu, vc.rem, registry, surf_field, current_dpa);
            }
            update_voxel_fa_state(vc.iu, vc.rem, f_new);
            if (f_new >= f_rel && f_new < f_full && has_ledger(slab, vc.rem)) {
                queue_receding_ledger(vc.iu, vc.rem);
            }
        }
    }

    flush_dirty_columns(surf_field, cfg.surface_splat_sigma_A);
    rebase_clock_if_needed();
}

AmorphSweepResult AmorphizationField::sweep_voxels_above_surface(
    SurfaceHeightField& surf_field,
    PersistentDefectRegistry& registry,
    double omega_c_A3,
    const SimulationConfig& cfg
) {
    AmorphSweepResult res;
    if (global_min_iu == std::numeric_limits<int32_t>::max() || slabs.empty()) return res;

    const double h_max = surf_field.get_max_height_A();
    const int32_t iu_cut = static_cast<int32_t>(std::floor(h_max * inv_du - 0.5 + 1.0e-9));
    if (global_min_iu > iu_cut) return res;

    const double eps_am = std::max(0.0, cfg.am_swelling_strain);
    const int32_t old_global_min = global_min_iu;
    bool need_recompute_global_min = false;
    const int32_t n_cols = static_cast<int32_t>(slice_sz);

    for (int32_t rem = 0; rem < n_cols; ++rem) {
        const size_t r = static_cast<size_t>(rem);
        int32_t iu_start = col_min_iu[r];
        if (iu_start > iu_cut) continue;

        const bool was_global_min_col = (iu_start == old_global_min);
        if (iu_start < iu_min) iu_start = iu_min;

        const int iv = rem / Nw;
        const int iw = rem % Nw;
        const double vc = -half_Lv + (static_cast<double>(iv) + 0.5) * dv;
        const double wc = -half_Lw + (static_cast<double>(iw) + 0.5) * dw;
        const double h_loc = surf_field.get_height_vw_A(vc, wc);

        int32_t iu = iu_start;
        for (; iu < iu_max; ++iu) {
            const double uc = (static_cast<double>(iu) + 0.5) * du;
            if (uc >= h_loc) break;

            LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
            if (!slab.allocated || !is_voxel_active(slab, rem)) continue;

            int64_t dv_abs = 0;
            int64_t di_abs = 0;
            int64_t dhe_abs = 0;
            if (has_ledger(slab, rem)) {
                const auto& le = slab.ledger[r];
                dv_abs = le.abs_V;
                di_abs = le.abs_I;
                dhe_abs = le.abs_He;
            }
            // Exact cancellation of swelling volume previously committed to SurfaceHeightField
            const double sw_vol = eps_am * slab.swelled_fa[r] * voxel_vol_A3;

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
            if (dhe_abs > 0) {
                total_abs_He -= dhe_abs;
                res.swept_he_atoms += dhe_abs;
            }
            total_swelling_vol_A3 -= sw_vol;
            res.removed_swelling_vol_A3 += sw_vol;
            res.swept_voxels++;

            // Bidirectional height writeback preserving Int(h dA) == Omega*(N_V_surf - N_I_surf) - V_am_swell
            const double dV_writeback = static_cast<double>(dv_abs - di_abs) * omega_c_A3 + sw_vol;
            if (std::abs(dV_writeback) > 1.0e-15) {
                col_dV_scratch[r] += dV_writeback;
                if (!col_dirty_scratch[r]) {
                    col_dirty_scratch[r] = 1;
                    dirty_cols_scratch.push_back(rem);
                }
            }

            clear_voxel_completely(iu, rem);
        }

        // Tighten col_min_iu[r] to the next active depth in this column
        int32_t next_active = std::numeric_limits<int32_t>::max();
        for (int32_t j = iu; j < iu_max; ++j) {
            const LayerSlab& slab = slabs[static_cast<size_t>(j - iu_min)];
            if (slab.allocated && is_voxel_active(slab, rem)) {
                next_active = j;
                break;
            }
        }
        col_min_iu[r] = next_active;
        if (was_global_min_col && next_active > old_global_min) {
            need_recompute_global_min = true;
        }
    }

    if (need_recompute_global_min) {
        int32_t gmin = std::numeric_limits<int32_t>::max();
        for (int32_t cm : col_min_iu) {
            if (cm < gmin) gmin = cm;
        }
        global_min_iu = gmin;
    }

    if (!dirty_cols_scratch.empty()) {
        surf_field.deposit_volume_grid_vw(Nv, Nw, dv, dw, col_dV_scratch, dirty_cols_scratch, cfg.surface_splat_sigma_A);
        for (int c : dirty_cols_scratch) {
            col_dV_scratch[static_cast<size_t>(c)] = 0.0;
            col_dirty_scratch[static_cast<size_t>(c)] = 0;
        }
        dirty_cols_scratch.clear();
    }

    reclaim_empty_top_slabs();
    return res;
}

double AmorphizationField::compute_mean_amorphous_thickness_A(double threshold) const {
    if (slabs.empty() || Nv <= 0 || Nw <= 0) return 0.0;
    if (std::abs(threshold - cached_thick_thresh) < 1.0e-12 &&
        (!lut_valid || lut_f_full <= cached_thick_thresh + 1.0e-12)) {
        return (static_cast<double>(cached_thick_count) / static_cast<double>(slice_sz)) * du;
    }
    double count = 0.0;
    for (const LayerSlab& slab : slabs) {
        if (!slab.allocated || slab.active_count == 0) continue;
        if (threshold >= HI_FA_THRESH && slab.hi_count == 0) continue;
        for (size_t r = 0; r < slice_sz; ++r) {
            if (eval_live_fa(slab, static_cast<int32_t>(r)) >= threshold) count += 1.0;
        }
    }
    return (count / static_cast<double>(slice_sz)) * du;
}

double AmorphizationField::compute_max_fraction() const {
    double m = 0.0;
    for (const LayerSlab& slab : slabs) {
        if (!slab.allocated || slab.active_count == 0) continue;
        if (slab.sat_count > 0) return 1.0;
        for (size_t r = 0; r < slice_sz; ++r) {
            const double fv = eval_live_fa(slab, static_cast<int32_t>(r));
            if (fv > m) m = fv;
        }
    }
    return m;
}

void AmorphizationField::export_depth_profile(const std::string& filename, double threshold) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;

    const int nu = iu_max - iu_min;
    const double inv_slice = 1.0 / static_cast<double>(std::max<size_t>(1, slice_sz));

    out << "# META du_A=" << std::fixed << std::setprecision(4) << du
        << " mean_aSi_thickness_A=" << compute_mean_amorphous_thickness_A(threshold)
        << " swelling_vol_A3=" << std::setprecision(6) << total_swelling_vol_A3
        << " am_abs_V=" << total_abs_V
        << " am_abs_I=" << total_abs_I
        << " net_excess_I=" << (total_abs_I - total_abs_V) << "\n";
    out << "# depth_A mean_fa am_area_frac abs_V abs_I net_I\n";

    for (int layer = 0; layer < nu; ++layer) {
        const LayerSlab& slab = slabs[static_cast<size_t>(layer)];
        if (!slab.allocated || slab.active_count == 0) continue;

        double sum_fa = 0.0;
        int n_am = 0;
        int64_t sv = 0, si = 0;
        const bool has_led_slab = (slab.ledger_count > 0 && !slab.ledger.empty());
        for (size_t r = 0; r < slice_sz; ++r) {
            const double fa = eval_live_fa(slab, static_cast<int32_t>(r));
            sum_fa += fa;
            if (fa >= threshold) n_am++;
            if (has_led_slab) {
                sv += slab.ledger[r].abs_V;
                si += slab.ledger[r].abs_I;
            }
        }
        if (sum_fa <= 1.0e-9 && sv == 0 && si == 0) continue;
        const double depth_c = (static_cast<double>(iu_min + layer) + 0.5) * du;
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
    if (slabs.empty() || Nv <= 0 || Nw <= 0) return;
    std::ofstream out(filename);
    if (!out.is_open()) return;

    // Crop depth slab to active non-zero range [iu_lo, iu_hi) plus safety padding
    int active_min = iu_max;
    int active_max = iu_min - 1;
    for (int iu = iu_min; iu < iu_max; ++iu) {
        const LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
        if (!slab.allocated || slab.active_count == 0) continue;
        bool has_signal = (slab.ledger_count > 0);
        if (!has_signal) {
            for (size_t r = 0; r < slice_sz; ++r) {
                if (eval_live_fa(slab, static_cast<int32_t>(r)) > F_CUT_ZERO) {
                    has_signal = true;
                    break;
                }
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

    out << "# vtk DataFile Version 3.0\n";
    out << "BCA_AMORPH_3D Lv=" << std::fixed << std::setprecision(3) << Lv
        << " Lw=" << Lw << " du=" << std::setprecision(4) << du
        << " dv=" << dv << " dw=" << dw
        << " iu_lo=" << iu_lo << " iu_hi=" << iu_hi << "\n";
    out << "ASCII\n";

    if (is_canonical_xyz) {
        const double u0 = (static_cast<double>(iu_lo) + 0.5) * du;
        const double v0 = -half_Lv + 0.5 * dv;
        const double w0 = -half_Lw + 0.5 * dw;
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
                    const Vector3D p = indices_to_center_pos(iu, iv, iw);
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
            const int32_t rem = iv * Nw + iw;
            for (int iu = iu_lo; iu < iu_hi; ++iu) {
                const LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
                out << (slab.allocated ? eval_live_fa(slab, rem) : 0.0) << "\n";
            }
        }
    }

    // Scalar 2: net ingested interstitial excess (abs_I - abs_V, the "+1" excess ledger)
    out << "SCALARS net_excess_I int 1\n";
    out << "LOOKUP_TABLE default\n";
    for (int iw = 0; iw < Nw; ++iw) {
        for (int iv = 0; iv < Nv; ++iv) {
            const int32_t rem = iv * Nw + iw;
            for (int iu = iu_lo; iu < iu_hi; ++iu) {
                const LayerSlab& slab = slabs[static_cast<size_t>(iu - iu_min)];
                int32_t net_i = 0;
                if (slab.allocated && slab.ledger_count > 0 && !slab.ledger.empty()) {
                    const auto& le = slab.ledger[static_cast<size_t>(rem)];
                    net_i = le.abs_I - le.abs_V;
                }
                out << net_i << "\n";
            }
        }
    }

    // Scalar 3: solid-side indicator (1 if voxel center is below free surface u >= h(v,w), 0 in vacuum)
    out << "SCALARS in_solid int 1\n";
    out << "LOOKUP_TABLE default\n";
    for (int iw = 0; iw < Nw; ++iw) {
        const double wc = -half_Lw + (static_cast<double>(iw) + 0.5) * dw;
        for (int iv = 0; iv < Nv; ++iv) {
            const double vc = -half_Lv + (static_cast<double>(iv) + 0.5) * dv;
            const double h_surf = surf_field ? surf_field->get_height_vw_A(vc, wc) : 0.0;
            for (int iu = iu_lo; iu < iu_hi; ++iu) {
                const double uc = (static_cast<double>(iu) + 0.5) * du;
                out << ((uc >= h_surf - 1.0e-9) ? 1 : 0) << "\n";
            }
        }
    }
}
