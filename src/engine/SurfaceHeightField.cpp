#include "SurfaceHeightField.hpp"
#include "../target/PolyCrystalTopology.hpp"
#include <cmath>
#include <complex>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>

namespace {
void fft_1d_radix2(std::vector<std::complex<double>>& a, bool inverse) {
    const size_t n = a.size();
    if (n <= 1) return;

    // Bit-reversal permutation
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }

    const double sign = inverse ? 1.0 : -1.0;
    for (size_t len = 2; len <= n; len <<= 1) {
        const double ang = sign * 2.0 * M_PI / static_cast<double>(len);
        const std::complex<double> wlen(std::cos(ang), std::sin(ang));
        const size_t half = len >> 1;
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (size_t j = 0; j < half; ++j) {
                const std::complex<double> u = a[i + j];
                const std::complex<double> v = a[i + j + half] * w;
                a[i + j] = u + v;
                a[i + j + half] = u - v;
                w *= wlen;
            }
        }
    }

    if (inverse) {
        const double inv_n = 1.0 / static_cast<double>(n);
        for (auto& x : a) x *= inv_n;
    }
}

void fft_2d_radix2(std::vector<std::complex<double>>& buf, int Nv, int Nw, bool inverse) {
    std::vector<std::complex<double>> line_w(static_cast<size_t>(Nw));
    for (int iv = 0; iv < Nv; ++iv) {
        size_t off = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
        for (int iw = 0; iw < Nw; ++iw) line_w[iw] = buf[off + iw];
        fft_1d_radix2(line_w, inverse);
        for (int iw = 0; iw < Nw; ++iw) buf[off + iw] = line_w[iw];
    }
    std::vector<std::complex<double>> line_v(static_cast<size_t>(Nv));
    for (int iw = 0; iw < Nw; ++iw) {
        for (int iv = 0; iv < Nv; ++iv) line_v[iv] = buf[static_cast<size_t>(iv) * Nw + iw];
        fft_1d_radix2(line_v, inverse);
        for (int iv = 0; iv < Nv; ++iv) buf[static_cast<size_t>(iv) * Nw + iw] = line_v[iv];
    }
}
} // namespace

int SurfaceHeightField::choose_power_of_two(double length_A, double target_spacing_A) {
    double L = std::max(10.0, length_A);
    double ds = std::max(1.0, target_spacing_A);
    double raw = L / ds;
    int p = 16;
    int best_p = 16;
    double best_err = std::abs(std::log2(raw) - std::log2(16.0));
    while (p <= 128) {
        double err = std::abs(std::log2(raw) - std::log2(static_cast<double>(p)));
        if (err < best_err) {
            best_err = err;
            best_p = p;
        }
        p <<= 1;
    }
    return best_p;
}

double SurfaceHeightField::wrap_periodic(double x, double period) {
    double r = std::fmod(x, period);
    if (r < 0.0) r += period;
    if (r >= period) r -= period;
    return r;
}

int SurfaceHeightField::wrap_index(int idx, int n) {
    int r = idx % n;
    return (r < 0) ? (r + n) : r;
}

SurfaceHeightField::SurfaceHeightField(
    double Lv_A,
    double Lw_A,
    double target_grid_spacing_A,
    const Vector3D& u_ax,
    const Vector3D& v_ax,
    const Vector3D& w_ax
) : Lv(std::max(10.0, Lv_A)),
    Lw(std::max(10.0, Lw_A)),
    u_axis(u_ax.normalized()),
    v_axis(v_ax.normalized()),
    w_axis(w_ax.normalized()) {
    Nv = choose_power_of_two(Lv, target_grid_spacing_A);
    Nw = choose_power_of_two(Lw, target_grid_spacing_A);
    dv = Lv / static_cast<double>(Nv);
    dw = Lw / static_cast<double>(Nw);
    heights.assign(static_cast<size_t>(Nv) * static_cast<size_t>(Nw), 0.0);
}

void SurfaceHeightField::reset() {
    std::fill(heights.begin(), heights.end(), 0.0);
}

double SurfaceHeightField::get_cell_height(int iv, int iw) const {
    int i = wrap_index(iv, Nv);
    int j = wrap_index(iw, Nw);
    return heights[static_cast<size_t>(i) * static_cast<size_t>(Nw) + static_cast<size_t>(j)];
}

void SurfaceHeightField::set_cell_height(int iv, int iw, double h_A) {
    int i = wrap_index(iv, Nv);
    int j = wrap_index(iw, Nw);
    heights[static_cast<size_t>(i) * static_cast<size_t>(Nw) + static_cast<size_t>(j)] = h_A;
}

void SurfaceHeightField::cell_gradient(int iv, int iw, double& dh_dv, double& dh_dw) const {
    double h_vp = get_cell_height(iv + 1, iw);
    double h_vm = get_cell_height(iv - 1, iw);
    double h_wp = get_cell_height(iv, iw + 1);
    double h_wm = get_cell_height(iv, iw - 1);
    dh_dv = (h_vp - h_vm) / (2.0 * dv);
    dh_dw = (h_wp - h_wm) / (2.0 * dw);
}

double SurfaceHeightField::get_height_vw_A(double v_A, double w_A) const {
    double vs = wrap_periodic(v_A + 0.5 * Lv, Lv);
    double ws = wrap_periodic(w_A + 0.5 * Lw, Lw);

    double fv = vs / dv - 0.5;
    double fw = ws / dw - 0.5;

    int i0 = static_cast<int>(std::floor(fv));
    int j0 = static_cast<int>(std::floor(fw));
    double tv = fv - static_cast<double>(i0);
    double tw = fw - static_cast<double>(j0);

    double h00 = get_cell_height(i0, j0);
    double h10 = get_cell_height(i0 + 1, j0);
    double h01 = get_cell_height(i0, j0 + 1);
    double h11 = get_cell_height(i0 + 1, j0 + 1);

    double h0 = h00 * (1.0 - tv) + h10 * tv;
    double h1 = h01 * (1.0 - tv) + h11 * tv;
    return h0 * (1.0 - tw) + h1 * tw;
}

double SurfaceHeightField::get_height_A(const Vector3D& pos) const {
    return get_height_vw_A(pos.dot(v_axis), pos.dot(w_axis));
}

Vector3D SurfaceHeightField::get_inward_normal_vw(double v_A, double w_A) const {
    double vs = wrap_periodic(v_A + 0.5 * Lv, Lv);
    double ws = wrap_periodic(w_A + 0.5 * Lw, Lw);

    double fv = vs / dv - 0.5;
    double fw = ws / dw - 0.5;

    int i0 = static_cast<int>(std::floor(fv));
    int j0 = static_cast<int>(std::floor(fw));
    double tv = fv - static_cast<double>(i0);
    double tw = fw - static_cast<double>(j0);

    double gv00, gw00, gv10, gw10, gv01, gw01, gv11, gw11;
    cell_gradient(i0, j0, gv00, gw00);
    cell_gradient(i0 + 1, j0, gv10, gw10);
    cell_gradient(i0, j0 + 1, gv01, gw01);
    cell_gradient(i0 + 1, j0 + 1, gv11, gw11);

    double gv0 = gv00 * (1.0 - tv) + gv10 * tv;
    double gv1 = gv01 * (1.0 - tv) + gv11 * tv;
    double dh_dv = gv0 * (1.0 - tw) + gv1 * tw;

    double gw0 = gw00 * (1.0 - tv) + gw10 * tv;
    double gw1 = gw01 * (1.0 - tv) + gw11 * tv;
    double dh_dw = gw0 * (1.0 - tw) + gw1 * tw;

    // F(r) = u - h(v,w) >= 0 in solid => inward normal points along +grad(F) = u_axis - dh/dv * v_axis - dh/dw * w_axis
    Vector3D n = u_axis - v_axis * dh_dv - w_axis * dh_dw;
    return n.normalized();
}

Vector3D SurfaceHeightField::get_inward_normal(const Vector3D& pos) const {
    return get_inward_normal_vw(pos.dot(v_axis), pos.dot(w_axis));
}

double SurfaceHeightField::get_depth_below_surface_A(const Vector3D& pos) const {
    return pos.dot(u_axis) - get_height_A(pos);
}

Vector3D SurfaceHeightField::trace_beam_entry_position(const Vector3D& ref_plane_pos, const Vector3D& beam_dir) const {
    Vector3D dir = beam_dir.normalized();
    double bu = dir.dot(u_axis);
    double bv = dir.dot(v_axis);
    double bw = dir.dot(w_axis);

    double v0 = ref_plane_pos.dot(v_axis);
    double w0 = ref_plane_pos.dot(w_axis);

    // Fast exact path for normal incidence
    if (std::abs(bv) < 1e-7 && std::abs(bw) < 1e-7) {
        double h_loc = get_height_vw_A(v0, w0);
        return u_axis * (h_loc + 1.0e-4) + v_axis * v0 + w_axis * w0;
    }

    if (bu <= 1e-6) {
        double h_loc = get_height_vw_A(v0, w0);
        return u_axis * (h_loc + 1.0e-4) + v_axis * v0 + w_axis * w0;
    }

    // Ray passes through (u=0, v0, w0): r(s) = ref_plane_pos + s * dir
    // Start safely in vacuum above the highest protrusion (lowest u = min_h)
    double h_min = get_min_height_A();
    double h_max = get_max_height_A();
    double s_start = (h_min - 1.0) / bu;
    double s_end = (h_max + 2.0) / bu;
    double step_s = std::max(0.1, 0.25 * std::min(dv, dw));

    double s_prev = s_start;
    double f_prev = (s_prev * bu) - get_height_vw_A(v0 + s_prev * bv, w0 + s_prev * bw);

    double s_hit = s_end;
    bool found = false;
    for (double s = s_start + step_s; s <= s_end + step_s; s += step_s) {
        double u_cur = s * bu;
        double h_cur = get_height_vw_A(v0 + s * bv, w0 + s * bw);
        double f_cur = u_cur - h_cur;
        if (f_cur >= 0.0) {
            // Bisect between [s_prev, s] to locate exact first intersection
            double lo = s_prev;
            double hi = s;
            for (int it = 0; it < 8; ++it) {
                double mid = 0.5 * (lo + hi);
                double f_mid = (mid * bu) - get_height_vw_A(v0 + mid * bv, w0 + mid * bw);
                if (f_mid >= 0.0) hi = mid;
                else lo = mid;
            }
            s_hit = hi;
            found = true;
            break;
        }
        s_prev = s;
        f_prev = f_cur;
    }

    if (!found) {
        double h_loc = get_height_vw_A(v0, w0);
        return u_axis * (h_loc + 1.0e-4) + v_axis * v0 + w_axis * w0;
    }

    double u_hit = s_hit * bu + 1.0e-4;
    double v_hit = wrap_periodic(v0 + s_hit * bv + 0.5 * Lv, Lv) - 0.5 * Lv;
    double w_hit = wrap_periodic(w0 + s_hit * bw + 0.5 * Lw, Lw) - 0.5 * Lw;
    return u_axis * u_hit + v_axis * v_hit + w_axis * w_hit;
}

void SurfaceHeightField::deposit_atom_flux(
    const Vector3D& pos,
    double delta_atoms,
    double atomic_vol_A3,
    double sigma_A,
    double funnel_radius_A,
    double funnel_strength,
    double funnel_step_A
) {
    if (std::abs(delta_atoms) < 1e-15 || atomic_vol_A3 <= 0.0) return;

    double delta_vol = delta_atoms * atomic_vol_A3; // + => recession (+h), - => outgrowth (-h)
    double total_dh_cells = delta_vol / (dv * dw);

    double vs = wrap_periodic(pos.dot(v_axis) + 0.5 * Lv, Lv);
    double ws = wrap_periodic(pos.dot(w_axis) + 0.5 * Lw, Lw);

    const bool use_funnel = (delta_atoms < 0.0 && funnel_radius_A > 1e-6 && funnel_strength > 1e-6);

    if (sigma_A <= 1e-6 && !use_funnel) {
        // Exact periodic bilinear 4-cell splatting
        double fv = vs / dv - 0.5;
        double fw = ws / dw - 0.5;
        int i0 = static_cast<int>(std::floor(fv));
        int j0 = static_cast<int>(std::floor(fw));
        double tv = fv - static_cast<double>(i0);
        double tw = fw - static_cast<double>(j0);

        int ia = wrap_index(i0, Nv);
        int ib = wrap_index(i0 + 1, Nv);
        int ja = wrap_index(j0, Nw);
        int jb = wrap_index(j0 + 1, Nw);

        heights[static_cast<size_t>(ia) * Nw + ja] += total_dh_cells * (1.0 - tv) * (1.0 - tw);
        heights[static_cast<size_t>(ib) * Nw + ja] += total_dh_cells * tv * (1.0 - tw);
        heights[static_cast<size_t>(ia) * Nw + jb] += total_dh_cells * (1.0 - tv) * tw;
        heights[static_cast<size_t>(ib) * Nw + jb] += total_dh_cells * tv * tw;
        return;
    }

    double eff_sigma = std::max(sigma_A, 0.5 * std::min(dv, dw));
    if (use_funnel) {
        eff_sigma = std::max(eff_sigma, 0.45 * funnel_radius_A);

        // Downhill slope-directed lateral relaxation along +grad(h)
        double v_rel = vs - 0.5 * Lv;
        double w_rel = ws - 0.5 * Lw;
        double h_tmp = get_height_vw_A(v_rel, w_rel);
        double step_probe = std::max(0.5, 0.5 * std::min(dv, dw));
        double gv = (get_height_vw_A(v_rel + step_probe, w_rel) - get_height_vw_A(v_rel - step_probe, w_rel)) / (2.0 * step_probe);
        double gw = (get_height_vw_A(v_rel, w_rel + step_probe) - get_height_vw_A(v_rel, w_rel - step_probe)) / (2.0 * step_probe);
        double denom_g = std::sqrt(1.0 + gv * gv + gw * gw);
        double r_shift = 0.5 * funnel_radius_A;
        vs = wrap_periodic(vs + r_shift * (gv / denom_g), Lv);
        ws = wrap_periodic(ws + r_shift * (gw / denom_g), Lw);
        (void)h_tmp;
    }
    double inv_2sig2 = 1.0 / (2.0 * eff_sigma * eff_sigma);

    int center_i = wrap_index(static_cast<int>(std::floor(vs / dv)), Nv);
    int center_j = wrap_index(static_cast<int>(std::floor(ws / dw)), Nw);

    double cutoff_A = use_funnel ? std::max(3.5 * eff_sigma, funnel_radius_A + 2.0 * eff_sigma) : (3.5 * eff_sigma);
    int rad_i = std::min(Nv / 2 - 1, std::max(1, static_cast<int>(std::ceil(cutoff_A / dv))));
    int rad_j = std::min(Nw / 2 - 1, std::max(1, static_cast<int>(std::ceil(cutoff_A / dw))));

    // Precompute exact normalized 1D separable periodic Gaussian weights
    const int span_i = 2 * rad_i + 1;
    const int span_j = 2 * rad_j + 1;
    std::vector<double> wv(span_i, 0.0);
    std::vector<double> ww(span_j, 0.0);
    std::vector<int> iv_idx(span_i, 0);
    std::vector<int> iw_idx(span_j, 0);

    double sum_v = 0.0;
    for (int di = -rad_i; di <= rad_i; ++di) {
        int ii = wrap_index(center_i + di, Nv);
        double vc = (static_cast<double>(ii) + 0.5) * dv;
        double diff_v = vc - vs;
        if (diff_v > 0.5 * Lv) diff_v -= Lv;
        if (diff_v < -0.5 * Lv) diff_v += Lv;
        double wt = std::exp(-(diff_v * diff_v) * inv_2sig2);
        wv[di + rad_i] = wt;
        iv_idx[di + rad_i] = ii;
        sum_v += wt;
    }

    double sum_w = 0.0;
    for (int dj = -rad_j; dj <= rad_j; ++dj) {
        int jj = wrap_index(center_j + dj, Nw);
        double wc = (static_cast<double>(jj) + 0.5) * dw;
        double diff_w = wc - ws;
        if (diff_w > 0.5 * Lw) diff_w -= Lw;
        if (diff_w < -0.5 * Lw) diff_w += Lw;
        double wt = std::exp(-(diff_w * diff_w) * inv_2sig2);
        ww[dj + rad_j] = wt;
        iw_idx[dj + rad_j] = jj;
        sum_w += wt;
    }

    if (sum_v <= 1e-30 || sum_w <= 1e-30) {
        heights[static_cast<size_t>(center_i) * Nw + center_j] += total_dh_cells;
        return;
    }

    if (use_funnel) {
        // Height-biased downhill funneling into lower-lying / step-edge cells (+h), conserving total mass exactly
        double h0 = get_height_vw_A(vs - 0.5 * Lv, ws - 0.5 * Lw);
        double step_scale = std::max(1.0, funnel_step_A);
        std::vector<double> w_2d(static_cast<size_t>(span_i) * static_cast<size_t>(span_j), 0.0);
        double w_sum = 0.0;
        for (int a = 0; a < span_i; ++a) {
            size_t row_off = static_cast<size_t>(iv_idx[a]) * static_cast<size_t>(Nw);
            for (int b = 0; b < span_j; ++b) {
                double h_ij = heights[row_off + static_cast<size_t>(iw_idx[b])];
                double bias_arg = std::clamp(funnel_strength * (h_ij - h0) / step_scale, -4.0, 4.0);
                double w_val = wv[a] * ww[b] * std::exp(bias_arg);
                w_2d[static_cast<size_t>(a) * span_j + b] = w_val;
                w_sum += w_val;
            }
        }
        if (w_sum <= 1e-30) {
            heights[static_cast<size_t>(center_i) * Nw + center_j] += total_dh_cells;
            return;
        }
        double norm_fun = total_dh_cells / w_sum;
        for (int a = 0; a < span_i; ++a) {
            size_t row_off = static_cast<size_t>(iv_idx[a]) * static_cast<size_t>(Nw);
            for (int b = 0; b < span_j; ++b) {
                heights[row_off + static_cast<size_t>(iw_idx[b])] += norm_fun * w_2d[static_cast<size_t>(a) * span_j + b];
            }
        }
        return;
    }

    double norm = total_dh_cells / (sum_v * sum_w);
    for (int a = 0; a < span_i; ++a) {
        double wa_norm = wv[a] * norm;
        size_t row_off = static_cast<size_t>(iv_idx[a]) * static_cast<size_t>(Nw);
        for (int b = 0; b < span_j; ++b) {
            heights[row_off + static_cast<size_t>(iw_idx[b])] += wa_norm * ww[b];
        }
    }
}

void SurfaceHeightField::deposit_volume_vw(
    double v_A,
    double w_A,
    double delta_vol_A3,
    double sigma_A
) {
    if (std::abs(delta_vol_A3) <= 1e-18) return;
    double v = wrap_periodic(v_A, Lv);
    double w = wrap_periodic(w_A, Lw);
    double total_dh_cells = delta_vol_A3 / (dv * dw);

    int center_i = wrap_index(static_cast<int>(std::floor((v + 0.5 * Lv) / dv)), Nv);
    int center_j = wrap_index(static_cast<int>(std::floor((w + 0.5 * Lw) / dw)), Nw);

    if (sigma_A <= 1e-6) {
        heights[static_cast<size_t>(center_i) * Nw + center_j] += total_dh_cells;
        return;
    }

    double sigma_eff = std::max(sigma_A, 0.35 * std::min(dv, dw));
    double inv_2sig2 = 1.0 / (2.0 * sigma_eff * sigma_eff);
    int half_i = std::min(Nv / 2, static_cast<int>(std::ceil(3.5 * sigma_eff / dv)));
    int half_j = std::min(Nw / 2, static_cast<int>(std::ceil(3.5 * sigma_eff / dw)));

    int span_i = std::min(Nv, 2 * half_i + 1);
    int span_j = std::min(Nw, 2 * half_j + 1);
    std::vector<int> iv_idx(span_i);
    std::vector<int> iw_idx(span_j);
    std::vector<double> wv(span_i, 0.0);
    std::vector<double> ww(span_j, 0.0);

    double sum_v = 0.0;
    for (int a = 0; a < span_i; ++a) {
        int ii = wrap_index(center_i - half_i + a, Nv);
        iv_idx[a] = ii;
        double vc = -0.5 * Lv + (static_cast<double>(ii) + 0.5) * dv;
        double d = wrap_periodic(vc - v, Lv);
        wv[a] = std::exp(-(d * d) * inv_2sig2);
        sum_v += wv[a];
    }
    double sum_w = 0.0;
    for (int b = 0; b < span_j; ++b) {
        int jj = wrap_index(center_j - half_j + b, Nw);
        iw_idx[b] = jj;
        double wc = -0.5 * Lw + (static_cast<double>(jj) + 0.5) * dw;
        double d = wrap_periodic(wc - w, Lw);
        ww[b] = std::exp(-(d * d) * inv_2sig2);
        sum_w += ww[b];
    }
    if (sum_v * sum_w <= 1e-30) {
        heights[static_cast<size_t>(center_i) * Nw + center_j] += total_dh_cells;
        return;
    }
    double norm = total_dh_cells / (sum_v * sum_w);
    for (int a = 0; a < span_i; ++a) {
        double wa_norm = wv[a] * norm;
        size_t row_off = static_cast<size_t>(iv_idx[a]) * static_cast<size_t>(Nw);
        for (int b = 0; b < span_j; ++b) {
            heights[row_off + static_cast<size_t>(iw_idx[b])] += wa_norm * ww[b];
        }
    }
}

void SurfaceHeightField::apply_spectral_filter(double nu_dt_A2, double B_dt_A4) {
    if (nu_dt_A2 <= 1e-18 && B_dt_A4 <= 1e-18) return;

    const size_t total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    std::vector<std::complex<double>> buf(total);
    for (size_t idx = 0; idx < total; ++idx) {
        buf[idx] = std::complex<double>(heights[idx], 0.0);
    }

    // 1. Forward 1D FFT along rows (w-direction, length Nw)
    std::vector<std::complex<double>> line_w(static_cast<size_t>(Nw));
    for (int iv = 0; iv < Nv; ++iv) {
        size_t off = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
        for (int iw = 0; iw < Nw; ++iw) line_w[iw] = buf[off + iw];
        fft_1d_radix2(line_w, false);
        for (int iw = 0; iw < Nw; ++iw) buf[off + iw] = line_w[iw];
    }

    // 2. Forward 1D FFT along columns (v-direction, length Nv)
    std::vector<std::complex<double>> line_v(static_cast<size_t>(Nv));
    for (int iw = 0; iw < Nw; ++iw) {
        for (int iv = 0; iv < Nv; ++iv) line_v[iv] = buf[static_cast<size_t>(iv) * Nw + iw];
        fft_1d_radix2(line_v, false);
        for (int iv = 0; iv < Nv; ++iv) buf[static_cast<size_t>(iv) * Nw + iw] = line_v[iv];
    }

    // 3. Apply exact analytical decay factor exp(-(nu_dt * k^2 + B_dt * k^4))
    //    k=(0,0) has decay == 1.0 identically, conserving total surface volume to machine precision.
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    for (int m = 0; m < Nv; ++m) {
        int km = (m <= Nv / 2) ? m : (m - Nv);
        double kv = static_cast<double>(km) * two_pi_Lv;
        double kv2 = kv * kv;
        size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw);
        for (int n = 0; n < Nw; ++n) {
            if (m == 0 && n == 0) continue;
            int kn = (n <= Nw / 2) ? n : (n - Nw);
            double kw = static_cast<double>(kn) * two_pi_Lw;
            double k2 = kv2 + kw * kw;
            double arg = nu_dt_A2 * k2 + B_dt_A4 * (k2 * k2);
            double factor = (arg > 60.0) ? 0.0 : std::exp(-arg);
            buf[off + static_cast<size_t>(n)] *= factor;
        }
    }

    // 4. Inverse 1D FFT along columns
    for (int iw = 0; iw < Nw; ++iw) {
        for (int iv = 0; iv < Nv; ++iv) line_v[iv] = buf[static_cast<size_t>(iv) * Nw + iw];
        fft_1d_radix2(line_v, true);
        for (int iv = 0; iv < Nv; ++iv) buf[static_cast<size_t>(iv) * Nw + iw] = line_v[iv];
    }

    // 5. Inverse 1D FFT along rows and write back real part
    for (int iv = 0; iv < Nv; ++iv) {
        size_t off = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
        for (int iw = 0; iw < Nw; ++iw) line_w[iw] = buf[off + iw];
        fft_1d_radix2(line_w, true);
        for (int iw = 0; iw < Nw; ++iw) heights[off + iw] = line_w[iw].real();
    }
}

void SurfaceHeightField::apply_ballistic_relaxation(
    double nu_bal_A2,
    double surf_nuc_energy_eV,
    double E_coh_eV,
    const Vector3D& beam_dir,
    double bh_amp,
    double sputter_atoms,
    double atomic_vol_A3
) {
    if (nu_bal_A2 <= 1e-18 && bh_amp <= 1e-18) return;
    double area_A2 = std::max(100.0, Lv * Lw);
    double e_factor = 1.0;
    if (surf_nuc_energy_eV >= 0.0) {
        double e_coh = std::max(0.5, E_coh_eV);
        double e_ref = 500.0 * e_coh; // ~2.14 keV (Fe), ~4.45 keV (W)
        double ratio = std::max(0.0, surf_nuc_energy_eV / e_ref);
        // Mild square-root cascade spike coupling bounded to [0.35, 2.5]
        e_factor = std::min(2.5, 0.35 + 0.65 * std::sqrt(ratio));
    }
    double footprint_scale = std::min(1.0, 1000.0 / area_A2);
    double nu_eff = nu_bal_A2 * e_factor * footprint_scale;

    if (bh_amp <= 1e-9) {
        if (nu_eff > 1e-18) apply_spectral_filter(nu_eff, 0.0);
        return;
    }

    // Oblique Bradley-Harper (1988) + Makeev-Barabasi 4th-order ballistic dispersion
    Vector3D bd = (beam_dir.length_squared() > 1e-12) ? beam_dir.normalized() : u_axis;
    double cos_th = std::clamp(bd.dot(u_axis), 0.05, 1.0);
    double sin2_th = std::max(0.0, 1.0 - cos_th * cos_th);
    if (sin2_th < 1e-4) {
        if (nu_eff > 1e-18) apply_spectral_filter(nu_eff, 0.0);
        return;
    }

    double bv = bd.dot(v_axis);
    double bw = bd.dot(w_axis);
    double bnorm = std::hypot(bv, bw);
    double bpar_v = (bnorm > 1e-12) ? (bv / bnorm) : 1.0;
    double bpar_w = (bnorm > 1e-12) ? (bw / bnorm) : 0.0;
    double bperp_v = -bpar_w;
    double bperp_w = bpar_v;

    double a_s = std::cbrt(std::max(1.0, atomic_vol_A3));
    double bh_scale = bh_amp * e_factor * (0.25 + 0.35 * std::max(0.0, sputter_atoms)) * footprint_scale * (a_s * a_s * 0.25);
    // Reproduces normal smoothing, mid-oblique parallel ripples (k || beam), and grazing 90-deg ripple rotation
    double g_par = bh_scale * sin2_th * (1.8 * cos_th * cos_th + 0.35);
    double g_perp = bh_scale * sin2_th * (0.95 - 0.55 * cos_th * cos_th);

    // Ion-induced 4th-order hyperdiffusion ensures high-k grid-cutoff stability at finite ripple wavelength
    double a_bh = 3.5; // characteristic cascade surface width (A)
    double B_bal = (nu_eff + std::max(g_par, g_perp)) * (a_bh * a_bh);

    const size_t total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    std::vector<std::complex<double>> buf(total);
    for (size_t idx = 0; idx < total; ++idx) buf[idx] = std::complex<double>(heights[idx], 0.0);

    fft_2d_radix2(buf, Nv, Nw, false);

    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    for (int m = 0; m < Nv; ++m) {
        int km = (m <= Nv / 2) ? m : (m - Nv);
        double kv = static_cast<double>(km) * two_pi_Lv;
        size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw);
        for (int n = 0; n < Nw; ++n) {
            if (m == 0 && n == 0) continue; // Exact k=0 volume preservation
            int kn = (n <= Nw / 2) ? n : (n - Nw);
            double kw = static_cast<double>(kn) * two_pi_Lw;
            double k2 = kv * kv + kw * kw;
            double k_par = kv * bpar_v + kw * bpar_w;
            double k_perp = kv * bperp_v + kw * bperp_w;
            // arg > 0 => damping; arg < 0 => unstable BH band
            double arg = nu_eff * k2 - g_par * (k_par * k_par) - g_perp * (k_perp * k_perp) + B_bal * (k2 * k2);
            double factor = (arg > 60.0) ? 0.0 : std::exp(std::clamp(-arg, -60.0, 0.25));
            buf[off + static_cast<size_t>(n)] *= factor;
        }
    }

    fft_2d_radix2(buf, Nv, Nw, true);
    for (size_t idx = 0; idx < total; ++idx) heights[idx] = buf[idx].real();
}

double SurfaceHeightField::compute_orchard_viscous_rate_s(
    double k_inv_A,
    double h_a_A,
    double gamma_s_eV_A2,
    double eta_rad_Pa_s
) {
    if (k_inv_A <= 1e-12 || h_a_A <= 1e-9 || gamma_s_eV_A2 <= 0.0 || eta_rad_Pa_s <= 0.0) {
        return 0.0;
    }
    // 1 eV / A^3 = 1.602176634e11 Pa => (gamma_s [eV/A^2] / eta [Pa*s]) * 1.602176634e11 = [A / s]
    constexpr double EV_A3_TO_PA = 1.602176634e11;
    double v_cap_A_s = (gamma_s_eV_A2 / eta_rad_Pa_s) * EV_A3_TO_PA;
    double x = 2.0 * k_inv_A * h_a_A;

    if (x < 1.0e-3) {
        // Exact thin-film Taylor limit: (sinh(x) - x)/(cosh(x) + 0.5*x^2 + 1) = x^3 / 12
        // => (v_cap / 2) * k * (8 k^3 h_a^3 / 12) = (v_cap * h_a^3 / 3) * k^4
        double k2 = k_inv_A * k_inv_A;
        double h3 = h_a_A * h_a_A * h_a_A;
        return (v_cap_A_s * h3 / 3.0) * (k2 * k2);
    }
    if (x > 30.0) {
        // Exact overflow-safe thick-film asymptote: factor -> 1.0
        return 0.5 * v_cap_A_s * k_inv_A;
    }
    double num = std::sinh(x) - x;
    double den = std::cosh(x) + 0.5 * x * x + 1.0;
    return 0.5 * v_cap_A_s * k_inv_A * (num / den);
}

double SurfaceHeightField::apply_mullins_relaxation(
    double delta_t_s,
    double T_K,
    const MaterialProperties& props,
    double atomic_vol_A3,
    double qs_ecoh_ratio,
    double custom_qs_eV,
    const PolyCrystalTopology* poly_topo,
    double gb_groove_slope,
    double es_strength,
    double es_barrier_eV,
    double es_slope_sat,
    double am_thickness_A,
    double rad_viscosity_Pa_s
) {
    if (delta_t_s <= 1e-18 || T_K <= 1.0 || atomic_vol_A3 <= 0.0) return 0.0;

    const double kB = 8.617333262e-5; // eV / K
    const double kB_over_h = 2.083661912e10; // Hz / K
    double nu0 = (props.debye_temp_K > 10.0)
               ? (kB_over_h * props.debye_temp_K)
               : (1.0e13 * std::sqrt(55.845 / std::max(1.0, props.M)));

    double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.0;
    // Covalent semiconductors (c-Si) default to Q_s ~ 2.10 eV; metals preserve Gjostein Q_s = 0.38 * E_coh
    double Q_s = (custom_qs_eV > 0.0)
               ? custom_qs_eV
               : ((props.bonding == BondingType::COVALENT_SEMICONDUCTOR)
                     ? 2.10
                     : (std::max(0.10, qs_ecoh_ratio) * E_coh));

    double a_s = std::cbrt(atomic_vol_A3);
    // Broken-bond surface free energy gamma_s [eV / A^2]
    double gamma_s = (props.bonding == BondingType::COVALENT_SEMICONDUCTOR)
                   ? MaterialDatabase::get_surface_energy_eV_A2(props)
                   : (0.25 * E_coh / (a_s * a_s));

    double exp_arg = -Q_s / (kB * T_K);
    double D_s = (exp_arg < -70.0) ? 0.0 : (nu0 * (a_s * a_s) * std::exp(exp_arg)); // A^2 / s

    // Mullins 4th-order capillarity coefficient: B_s(T) = D_s * gamma_s * Omega^2 * nu_s / (k_B * T)
    double B_s = D_s * gamma_s * std::pow(a_s, 4.0) / (kB * T_K); // A^4 / s
    double B_dt = B_s * delta_t_s;

    const bool use_visc = (am_thickness_A > 1e-6 && rad_viscosity_Pa_s > 0.0);
    if (!use_visc && B_dt <= 1e-18) return B_s;

    const bool use_gb_groove = (poly_topo != nullptr && gb_groove_slope > 1e-9 && !poly_topo->get_seeds().empty() && B_dt > 1e-18);
    double eff_es_barrier = (es_barrier_eV >= 0.0) ? es_barrier_eV : (0.04 * E_coh);
    const bool use_es = (es_strength > 1e-9 && eff_es_barrier > 1e-9 && D_s > 1e-18 && B_s > 1e-18);

    if (!use_gb_groove && !use_es && !use_visc) {
        apply_spectral_filter(0.0, B_dt);
        return B_s;
    }

    const size_t total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;

    // Precompute equilibrium Mullins GB thermal groove Fourier modes h_gb_eq_k = 2 * FT(m_gb * delta_gb) / k^2
    std::vector<std::complex<double>> h_gb_eq;
    if (use_gb_groove) {
        h_gb_eq.assign(total, std::complex<double>(0.0, 0.0));
        Vector3D b_start = poly_topo->get_box_start();
        Vector3D b_end = poly_topo->get_box_end();
        double x_lo = b_start.x + 0.05;
        double x_hi = std::max(x_lo + 0.1, b_end.x - 0.05);
        double sigma_gb = std::max(0.5 * std::min(dv, dw), 0.5 * poly_topo->get_gb_thickness());
        double inv_norm_gb = 1.0 / (std::sqrt(2.0 * M_PI) * sigma_gb);
        double inv_2sig2 = 1.0 / (2.0 * sigma_gb * sigma_gb);

        double sum_src = 0.0;
        const double r_cut = std::max(0.8 * poly_topo->get_gb_thickness(), 2.0 * a_s);
        const double w_taper = std::max(4.0, 2.5 * sigma_gb);
        const double max_src_cap = gb_groove_slope * inv_norm_gb;
        for (int iv = 0; iv < Nv; ++iv) {
            double v_c = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
            for (int iw = 0; iw < Nw; ++iw) {
                double w_c = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
                double h_loc = get_cell_height(iv, iw);
                Vector3D p_surf = u_axis * std::clamp(h_loc, x_lo, x_hi) + v_axis * v_c + w_axis * w_c;
                NearestGBQueryResult ngb = poly_topo->get_distance_to_nearest_gb(p_surf);
                double val = 0.0;
                if (ngb.found && ngb.d_offset_A < 3.0 * sigma_gb &&
                    ngb.grain_i >= 0 && ngb.grain_i < poly_topo->num_grains() &&
                    ngb.grain_j >= 0 && ngb.grain_j < poly_topo->num_grains()) {
                    const GrainSeed& si = poly_topo->get_seed(ngb.grain_i);
                    const GrainSeed& sj = poly_topo->get_seed(ngb.grain_j);
                    if (si.is_active && sj.is_active) {
                        double r_min = std::min(si.radius, sj.radius);
                        double t_vanish = std::clamp((r_min - r_cut) / w_taper, 0.0, 1.0);
                        double f_vanish = t_vanish * t_vanish * (3.0 - 2.0 * t_vanish);
                        if (f_vanish > 1e-6) {
                            double mis = poly_topo->get_misorientation_deg(ngb.grain_i, ngb.grain_j);
                            double rs = 1.0;
                            if (mis < 15.0) {
                                rs = (mis > 1e-3) ? ((mis / 15.0) * (1.0 - std::log(mis / 15.0))) : 0.0;
                            }
                            double d = ngb.d_offset_A;
                            val = gb_groove_slope * rs * f_vanish * inv_norm_gb * std::exp(-(d * d) * inv_2sig2);
                            val = std::min(val, max_src_cap);
                        }
                    }
                }
                h_gb_eq[static_cast<size_t>(iv) * Nw + iw] = std::complex<double>(val, 0.0);
                sum_src += val;
            }
        }
        double mean_src = sum_src / static_cast<double>(total);
        for (size_t idx = 0; idx < total; ++idx) {
            h_gb_eq[idx] -= std::complex<double>(mean_src, 0.0);
        }
        fft_2d_radix2(h_gb_eq, Nv, Nw, false);
        h_gb_eq[0] = std::complex<double>(0.0, 0.0);
        // Screened capillary wavenumber prevents logarithmic pit singularity on shrinking small grains
        double ell_scr = std::max(25.0, 0.45 * std::min(Lv, Lw));
        double k_scr2 = 1.0 / (ell_scr * ell_scr);
        for (int m = 0; m < Nv; ++m) {
            int km = (m <= Nv / 2) ? m : (m - Nv);
            double kv = static_cast<double>(km) * two_pi_Lv;
            size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw);
            for (int n = 0; n < Nw; ++n) {
                if (m == 0 && n == 0) continue;
                int kn = (n <= Nw / 2) ? n : (n - Nw);
                double kw = static_cast<double>(kn) * two_pi_Lw;
                double k2 = kv * kv + kw * kw;
                h_gb_eq[off + static_cast<size_t>(n)] *= (2.0 / std::max(1e-12, k2 + k_scr2));
            }
        }
    }

    if (!use_es) {
        std::vector<std::complex<double>> buf(total);
        for (size_t idx = 0; idx < total; ++idx) buf[idx] = std::complex<double>(heights[idx], 0.0);
        fft_2d_radix2(buf, Nv, Nw, false);
        for (int m = 0; m < Nv; ++m) {
            int km = (m <= Nv / 2) ? m : (m - Nv);
            double kv = static_cast<double>(km) * two_pi_Lv;
            size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw);
            for (int n = 0; n < Nw; ++n) {
                if (m == 0 && n == 0) continue;
                int kn = (n <= Nw / 2) ? n : (n - Nw);
                double kw = static_cast<double>(kn) * two_pi_Lw;
                double k2 = kv * kv + kw * kw;
                double w_visc = use_visc ? compute_orchard_viscous_rate_s(std::sqrt(k2), am_thickness_A, gamma_s, rad_viscosity_Pa_s) : 0.0;
                double rate_k = B_s * (k2 * k2) + w_visc;
                double arg = rate_k * delta_t_s;
                double dec = (arg > 60.0) ? 0.0 : std::exp(-arg);
                size_t id = off + static_cast<size_t>(n);
                if (use_gb_groove) {
                    buf[id] = buf[id] * dec + h_gb_eq[id] * (1.0 - dec);
                } else {
                    buf[id] *= dec;
                }
            }
        }
        fft_2d_radix2(buf, Nv, Nw, true);
        for (size_t idx = 0; idx < total; ++idx) heights[idx] = buf[idx].real();
        return B_s;
    }

    // Coupled ETD1 semi-implicit integration for conserved nonlinear Ehrlich-Schwoebel + Mullins (+ GB grooving)
    double eff_Tm = (props.Tm > 10.0) ? props.Tm : (420.0 * E_coh);
    double hom_ratio = T_K / (0.45 * eff_Tm);
    double hom_pow4 = hom_ratio * hom_ratio * hom_ratio * hom_ratio;
    // Physical high-T thermal quenching of the ES step barrier above ~0.45 Tm (step-edge detachment / roughening)
    double f_es_quench = (hom_pow4 > 70.0) ? 0.0 : std::exp(-hom_pow4);
    double s_es = 1.0 - std::exp(-eff_es_barrier / (kB * T_K));
    double nu_es = es_strength * D_s * s_es * f_es_quench; // A^2 / s
    double gamma_max = (nu_es * nu_es) / std::max(1e-18, 4.0 * B_s);
    int n_sub = std::clamp(static_cast<int>(std::ceil((gamma_max * delta_t_s) / 0.20)), 1, 64);
    double dt_sub = delta_t_s / static_cast<double>(n_sub);
    double dt_es_eff = std::min(dt_sub, 0.30 / std::max(1e-12, gamma_max));
    double inv_s0_2 = 1.0 / std::max(1e-6, es_slope_sat * es_slope_sat);

    std::vector<std::complex<double>> buf(total);
    std::vector<std::complex<double>> jv_buf(total);
    std::vector<std::complex<double>> jw_buf(total);
    std::vector<double> gv_grid(total, 0.0);
    std::vector<double> gw_grid(total, 0.0);

    for (int sub = 0; sub < n_sub; ++sub) {
        // 1. Evaluate periodic gradients and saturated ES current J = nu_es / (1 + |grad h|^2 / s0^2) * grad h
        for (int iv = 0; iv < Nv; ++iv) {
            for (int iw = 0; iw < Nw; ++iw) {
                double gv = 0.0, gw = 0.0;
                cell_gradient(iv, iw, gv, gw);
                double g2 = gv * gv + gw * gw;
                double mob = nu_es / (1.0 + g2 * inv_s0_2);
                size_t id = static_cast<size_t>(iv) * Nw + iw;
                gv_grid[id] = mob * gv;
                gw_grid[id] = mob * gw;
            }
        }
        for (size_t idx = 0; idx < total; ++idx) {
            buf[idx] = std::complex<double>(heights[idx], 0.0);
            jv_buf[idx] = std::complex<double>(gv_grid[idx], 0.0);
            jw_buf[idx] = std::complex<double>(gw_grid[idx], 0.0);
        }

        fft_2d_radix2(buf, Nv, Nw, false);
        fft_2d_radix2(jv_buf, Nv, Nw, false);
        fft_2d_radix2(jw_buf, Nv, Nw, false);

        for (int m = 0; m < Nv; ++m) {
            int km = (m <= Nv / 2) ? m : (m - Nv);
            double kv = (m == Nv / 2) ? 0.0 : (static_cast<double>(km) * two_pi_Lv);
            double kv_phys = static_cast<double>(km) * two_pi_Lv;
            size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw);
            for (int n = 0; n < Nw; ++n) {
                if (m == 0 && n == 0) continue; // Exact k=0 volume invariance
                int kn = (n <= Nw / 2) ? n : (n - Nw);
                double kw = (n == Nw / 2) ? 0.0 : (static_cast<double>(kn) * two_pi_Lw);
                double kw_phys = static_cast<double>(kn) * two_pi_Lw;
                double k2 = kv_phys * kv_phys + kw_phys * kw_phys;
                double w_visc = use_visc ? compute_orchard_viscous_rate_s(std::sqrt(k2), am_thickness_A, gamma_s, rad_viscosity_Pa_s) : 0.0;
                double rate_k = B_s * (k2 * k2) + w_visc;
                double arg = rate_k * dt_sub;
                double dec = (arg > 60.0) ? 0.0 : std::exp(-arg);
                double etd_phi = (arg > 1e-6) ? ((1.0 - dec) / rate_k) : dt_sub;
                etd_phi = std::min(etd_phi, dt_es_eff);

                size_t id = off + static_cast<size_t>(n);
                // S_k = -(i*kv * Jv_k + i*kw * Jw_k) = -i * (kv * Jv_k + kw * Jw_k)
                std::complex<double> div_j = jv_buf[id] * kv + jw_buf[id] * kw;
                std::complex<double> s_k(div_j.imag(), -div_j.real());

                std::complex<double> next_h = buf[id] * dec + s_k * etd_phi;
                if (use_gb_groove) {
                    next_h += h_gb_eq[id] * (1.0 - dec);
                }
                buf[id] = next_h;
            }
        }

        fft_2d_radix2(buf, Nv, Nw, true);
        for (size_t idx = 0; idx < total; ++idx) heights[idx] = buf[idx].real();
    }
    return B_s;
}

double SurfaceHeightField::get_min_height_A() const {
    if (heights.empty()) return 0.0;
    return *std::min_element(heights.begin(), heights.end());
}

double SurfaceHeightField::get_max_height_A() const {
    if (heights.empty()) return 0.0;
    return *std::max_element(heights.begin(), heights.end());
}

double SurfaceHeightField::get_mean_height_A() const {
    if (heights.empty()) return 0.0;
    double sum = 0.0;
    for (double h : heights) sum += h;
    return sum / static_cast<double>(heights.size());
}

SurfaceStatistics SurfaceHeightField::compute_statistics() const {
    SurfaceStatistics st;
    if (heights.empty()) return st;

    double sum = 0.0;
    double hmin = std::numeric_limits<double>::max();
    double hmax = std::numeric_limits<double>::lowest();
    for (double h : heights) {
        sum += h;
        if (h < hmin) hmin = h;
        if (h > hmax) hmax = h;
    }
    double mean = sum / static_cast<double>(heights.size());

    double var_sum = 0.0;
    double max_sl = 0.0;
    for (int iv = 0; iv < Nv; ++iv) {
        for (int iw = 0; iw < Nw; ++iw) {
            double h = get_cell_height(iv, iw);
            double dh = h - mean;
            var_sum += dh * dh;
            double gv = 0.0, gw = 0.0;
            cell_gradient(iv, iw, gv, gw);
            double sl = std::sqrt(gv * gv + gw * gw);
            if (sl > max_sl) max_sl = sl;
        }
    }

    st.mean_height_A = mean;
    st.rms_roughness_Rq_A = std::sqrt(var_sum / static_cast<double>(heights.size()));
    st.min_height_A = hmin;
    st.max_height_A = hmax;
    st.peak_valley_Rz_A = hmax - hmin;
    st.max_slope = max_sl;
    st.net_volume_A3 = mean * Lv * Lw;
    return st;
}

void SurfaceHeightField::export_heightfield_table(const std::string& filename) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;

    SurfaceStatistics st = compute_statistics();
    out << std::fixed << std::setprecision(6);
    out << "# META Nv=" << Nv << " Nw=" << Nw
        << " Lv_A=" << Lv << " Lw_A=" << Lw
        << " dv_A=" << dv << " dw_A=" << dw
        << " mean_h_A=" << st.mean_height_A
        << " rms_Rq_A=" << st.rms_roughness_Rq_A
        << " peak_valley_Rz_A=" << st.peak_valley_Rz_A
        << " max_slope=" << st.max_slope
        << " net_vol_A3=" << st.net_volume_A3 << "\n";
    out << "iv iw v_A w_A h_A x_A y_A z_A nx ny nz\n";

    for (int iv = 0; iv < Nv; ++iv) {
        double v_c = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
        for (int iw = 0; iw < Nw; ++iw) {
            double w_c = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
            double h = get_cell_height(iv, iw);
            Vector3D p = u_axis * h + v_axis * v_c + w_axis * w_c;
            Vector3D n = get_inward_normal_vw(v_c, w_c);
            out << iv << " " << iw << " "
                << v_c << " " << w_c << " " << h << " "
                << p.x << " " << p.y << " " << p.z << " "
                << n.x << " " << n.y << " " << n.z << "\n";
        }
    }
}

void SurfaceHeightField::export_vtk_surface_mesh(const std::string& filename) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;

    const int n_pts = Nv * Nw;
    const int n_quads = (Nv - 1) * (Nw - 1);

    out << "# vtk DataFile Version 3.0\n";
    out << "BCA Simulator 2D Dynamic Surface Height Field\n";
    out << "ASCII\n";
    out << "DATASET POLYDATA\n";
    out << "POINTS " << n_pts << " double\n";
    out << std::fixed << std::setprecision(5);

    for (int iv = 0; iv < Nv; ++iv) {
        double v_c = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
        for (int iw = 0; iw < Nw; ++iw) {
            double w_c = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
            double h = get_cell_height(iv, iw);
            Vector3D p = u_axis * h + v_axis * v_c + w_axis * w_c;
            out << p.x << " " << p.y << " " << p.z << "\n";
        }
    }

    out << "POLYGONS " << n_quads << " " << (n_quads * 5) << "\n";
    for (int iv = 0; iv < Nv - 1; ++iv) {
        for (int iw = 0; iw < Nw - 1; ++iw) {
            int p00 = iv * Nw + iw;
            int p10 = (iv + 1) * Nw + iw;
            int p11 = (iv + 1) * Nw + (iw + 1);
            int p01 = iv * Nw + (iw + 1);
            out << "4 " << p00 << " " << p10 << " " << p11 << " " << p01 << "\n";
        }
    }

    out << "POINT_DATA " << n_pts << "\n";
    out << "SCALARS height_u_A double 1\n";
    out << "LOOKUP_TABLE default\n";
    for (int iv = 0; iv < Nv; ++iv) {
        for (int iw = 0; iw < Nw; ++iw) {
            out << get_cell_height(iv, iw) << "\n";
        }
    }

    out << "NORMALS inward_normal double\n";
    for (int iv = 0; iv < Nv; ++iv) {
        double v_c = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * dv;
        for (int iw = 0; iw < Nw; ++iw) {
            double w_c = -0.5 * Lw + (static_cast<double>(iw) + 0.5) * dw;
            Vector3D n = get_inward_normal_vw(v_c, w_c);
            out << n.x << " " << n.y << " " << n.z << "\n";
        }
    }
}
