#include "SurfaceHeightField.hpp"
#include "../target/PolyCrystalTopology.hpp"
#include <cmath>
#include <complex>
#include <deque>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace {
struct Fft1DPlan {
    size_t n{0};
    bool odd_log2{false};
    std::vector<size_t> bitrev;
    std::vector<std::complex<double>> twiddles_fwd;
    std::vector<std::complex<double>> twiddles_inv;
    // Half-angle twiddles W_N^k = exp(-/+ i*2*pi*k / N) for R2C/C2R of length 2*n
    std::vector<std::complex<double>> r2c_tw_fwd;
    std::vector<std::complex<double>> r2c_tw_inv;
};

const Fft1DPlan& get_fft1d_plan(size_t n) {
    thread_local std::deque<Fft1DPlan> cache;
    for (const auto& p : cache) {
        if (p.n == n) return p;
    }
    Fft1DPlan plan;
    plan.n = n;
    plan.bitrev.resize(n, 0);
    size_t log2n = 0;
    for (size_t tmp = n; tmp > 1; tmp >>= 1) log2n++;
    plan.odd_log2 = ((log2n & 1u) != 0u);

    // Exact mixed-radix digit-reversal matching stage radices (optional radix-2, then radix-4s)
    std::vector<size_t> radices;
    if (plan.odd_log2) radices.push_back(2);
    size_t rem_n = plan.odd_log2 ? (n >> 1) : n;
    while (rem_n >= 4) {
        radices.push_back(4);
        rem_n >>= 2;
    }
    for (size_t i = 0; i < n; ++i) {
        size_t j = 0;
        size_t rem = i;
        for (size_t r : radices) {
            j = j * r + (rem % r);
            rem /= r;
        }
        plan.bitrev[i] = j;
    }

    // Store radix-4 stage twiddles (W1, W2, W3) contiguously for each stage len = 4*q
    size_t start_len = plan.odd_log2 ? 8 : 4;
    for (size_t len = start_len; len <= n; len <<= 2) {
        const size_t q = len >> 2;
        const double base_ang = 2.0 * M_PI / static_cast<double>(len);
        for (size_t j = 0; j < q; ++j) {
            const double a1 = base_ang * static_cast<double>(j);
            const double a2 = 2.0 * a1;
            const double a3 = 3.0 * a1;
            plan.twiddles_fwd.emplace_back(std::cos(a1), -std::sin(a1));
            plan.twiddles_fwd.emplace_back(std::cos(a2), -std::sin(a2));
            plan.twiddles_fwd.emplace_back(std::cos(a3), -std::sin(a3));
            plan.twiddles_inv.emplace_back(std::cos(a1), std::sin(a1));
            plan.twiddles_inv.emplace_back(std::cos(a2), std::sin(a2));
            plan.twiddles_inv.emplace_back(std::cos(a3), std::sin(a3));
        }
    }

    // R2C/C2R twiddles for real length N = 2*n
    const size_t N2 = n << 1;
    plan.r2c_tw_fwd.resize(n);
    plan.r2c_tw_inv.resize(n);
    const double r2c_base = 2.0 * M_PI / static_cast<double>(N2);
    for (size_t k = 0; k < n; ++k) {
        const double ang = r2c_base * static_cast<double>(k);
        const double c = std::cos(ang);
        const double s = std::sin(ang);
        plan.r2c_tw_fwd[k] = std::complex<double>(c, -s);
        plan.r2c_tw_inv[k] = std::complex<double>(c, s);
    }

    cache.push_back(std::move(plan));
    return cache.back();
}

void fft_1d_radix4_prepermuted(std::complex<double>* a, const Fft1DPlan& plan, bool inverse) {
    const size_t n = plan.n;
    if (n <= 1) return;

    size_t len = 4;
    if (plan.odd_log2) {
        // Initial radix-2 pass for odd log2(n) (e.g. 2, 8, 32, 128)
        for (size_t i = 0; i < n; i += 2) {
            const double u0r = a[i].real(), u0i = a[i].imag();
            const double u1r = a[i + 1].real(), u1i = a[i + 1].imag();
            a[i] = std::complex<double>(u0r + u1r, u0i + u1i);
            a[i + 1] = std::complex<double>(u0r - u1r, u0i - u1i);
        }
        len = 8;
    }

    const std::complex<double>* tw_all = inverse ? plan.twiddles_inv.data() : plan.twiddles_fwd.data();
    size_t tw_off = 0;
    const double sgn = inverse ? 1.0 : -1.0;

    for (; len <= n; len <<= 2) {
        const size_t q = len >> 2;
        const std::complex<double>* tw = tw_all + tw_off;
        tw_off += 3 * q;
        for (size_t i = 0; i < n; i += len) {
            std::complex<double>* p0 = a + i;
            std::complex<double>* p1 = p0 + q;
            std::complex<double>* p2 = p1 + q;
            std::complex<double>* p3 = p2 + q;
            for (size_t j = 0; j < q; ++j) {
                const std::complex<double> w1 = tw[3 * j];
                const std::complex<double> w2 = tw[3 * j + 1];
                const std::complex<double> w3 = tw[3 * j + 2];

                const double x0r = p0[j].real(), x0i = p0[j].imag();
                const double a1r = p1[j].real(), a1i = p1[j].imag();
                const double a2r = p2[j].real(), a2i = p2[j].imag();
                const double a3r = p3[j].real(), a3i = p3[j].imag();

                const double x1r = a1r * w1.real() - a1i * w1.imag();
                const double x1i = a1r * w1.imag() + a1i * w1.real();
                const double x2r = a2r * w2.real() - a2i * w2.imag();
                const double x2i = a2r * w2.imag() + a2i * w2.real();
                const double x3r = a3r * w3.real() - a3i * w3.imag();
                const double x3i = a3r * w3.imag() + a3i * w3.real();

                const double t0r = x0r + x2r, t0i = x0i + x2i;
                const double t1r = x0r - x2r, t1i = x0i - x2i;
                const double t2r = x1r + x3r, t2i = x1i + x3i;
                const double t3r = x1r - x3r, t3i = x1i - x3i;

                // fwd: -i * t3 = (t3i, -t3r); inv: +i * t3 = (-t3i, t3r)
                const double m3r = -sgn * t3i;
                const double m3i =  sgn * t3r;

                p0[j] = std::complex<double>(t0r + t2r, t0i + t2i);
                p1[j] = std::complex<double>(t1r + m3r, t1i + m3i);
                p2[j] = std::complex<double>(t0r - t2r, t0i - t2i);
                p3[j] = std::complex<double>(t1r - m3r, t1i - m3i);
            }
        }
    }

    if (inverse) {
        const double inv_n = 1.0 / static_cast<double>(n);
        for (size_t i = 0; i < n; ++i) {
            a[i] = std::complex<double>(a[i].real() * inv_n, a[i].imag() * inv_n);
        }
    }
}

void fft_1d_radix4(std::complex<double>* a, const Fft1DPlan& plan, bool inverse, std::complex<double>* perm_buf) {
    const size_t n = plan.n;
    if (n <= 1) return;
    const size_t* bitrev = plan.bitrev.data();
    for (size_t i = 0; i < n; ++i) {
        perm_buf[i] = a[bitrev[i]];
    }
    std::copy(perm_buf, perm_buf + n, a);
    fft_1d_radix4_prepermuted(a, plan, inverse);
}

void fft_r2c_1d(
    const double* x,
    std::complex<double>* X,
    const Fft1DPlan& plan_row,
    std::complex<double>* work
) {
    const size_t M = plan_row.n;
    const size_t* bitrev = plan_row.bitrev.data();
    // Fused pack + mixed-radix digit-reversal (eliminates perm copy & separate reversal pass)
    for (size_t i = 0; i < M; ++i) {
        const size_t src = bitrev[i];
        work[i] = std::complex<double>(x[2 * src], x[2 * src + 1]);
    }
    fft_1d_radix4_prepermuted(work, plan_row, false);
    const std::complex<double>* tw = plan_row.r2c_tw_fwd.data();

    X[0] = std::complex<double>(work[0].real() + work[0].imag(), 0.0);
    X[M] = std::complex<double>(work[0].real() - work[0].imag(), 0.0);
    for (size_t k = 1; k < M; ++k) {
        const std::complex<double> zk = work[k];
        const std::complex<double> zmk = work[M - k];
        const double ar = 0.5 * (zk.real() + zmk.real());
        const double ai = 0.5 * (zk.imag() - zmk.imag());
        const double br = 0.5 * (zk.real() - zmk.real());
        const double bi = 0.5 * (zk.imag() + zmk.imag());
        // O[k] = -i*B = (bi, -br)
        const double or_ = bi;
        const double oi_ = -br;
        const double wr = tw[k].real();
        const double wi = tw[k].imag();
        X[k] = std::complex<double>(ar + (or_ * wr - oi_ * wi), ai + (or_ * wi + oi_ * wr));
    }
}

void fft_c2r_1d(
    const std::complex<double>* X,
    double* x,
    const Fft1DPlan& plan_row,
    std::complex<double>* tmp,
    std::complex<double>* work
) {
    const size_t M = plan_row.n;
    const std::complex<double>* tw = plan_row.r2c_tw_inv.data();
    const size_t* bitrev = plan_row.bitrev.data();

    tmp[0] = std::complex<double>(0.5 * (X[0].real() + X[M].real()), 0.5 * (X[0].real() - X[M].real()));
    for (size_t k = 1; k < M; ++k) {
        const std::complex<double> xk = X[k];
        const std::complex<double> xmk = X[M - k];
        const double er = 0.5 * (xk.real() + xmk.real());
        const double ei = 0.5 * (xk.imag() - xmk.imag());
        const double dr = 0.5 * (xk.real() - xmk.real());
        const double di = 0.5 * (xk.imag() + xmk.imag());
        // O[k] = conj(W_N^k) * D; Z[k] = E + i * O[k]
        const double wr = tw[k].real();
        const double wi = tw[k].imag();
        const double or_ = dr * wr - di * wi;
        const double oi_ = dr * wi + di * wr;
        tmp[k] = std::complex<double>(er - oi_, ei + or_);
    }
    for (size_t i = 0; i < M; ++i) {
        work[i] = tmp[bitrev[i]];
    }
    fft_1d_radix4_prepermuted(work, plan_row, true);
    for (size_t j = 0; j < M; ++j) {
        x[2 * j] = work[j].real();
        x[2 * j + 1] = work[j].imag();
    }
}

void transpose_blocked_16(
    const std::complex<double>* src,
    std::complex<double>* dst,
    int rows,
    int cols
) {
    constexpr int B = 16;
    for (int r0 = 0; r0 < rows; r0 += B) {
        const int r1 = std::min(rows, r0 + B);
        for (int c0 = 0; c0 < cols; c0 += B) {
            const int c1 = std::min(cols, c0 + B);
            for (int r = r0; r < r1; ++r) {
                const size_t src_row = static_cast<size_t>(r) * static_cast<size_t>(cols);
                for (int c = c0; c < c1; ++c) {
                    dst[static_cast<size_t>(c) * static_cast<size_t>(rows) + static_cast<size_t>(r)] =
                        src[src_row + static_cast<size_t>(c)];
                }
            }
        }
    }
}

// Exact Hermitian half-spectrum 2D R2C FFT: real (Nv x Nw) -> complex (Nv x (Nw/2 + 1))
// Hoists Fft1DPlan lookups & uses L1 stack scratch for Nv, Nw/2 <= 256 (zero TLS calls in hot loops)
void fft_2d_r2c(const double* in, std::complex<double>* out_k, int Nv, int Nw) {
    const int Nw_h = Nw / 2 + 1;
    const size_t M_row = static_cast<size_t>(Nw / 2);
    const size_t N_col = static_cast<size_t>(Nv);
    const Fft1DPlan& plan_row = get_fft1d_plan(M_row);
    const Fft1DPlan& plan_col = get_fft1d_plan(N_col);

    std::complex<double> stack_work[256];
    std::complex<double> stack_perm[256];
    thread_local std::vector<std::complex<double>> heap_work;
    thread_local std::vector<std::complex<double>> heap_perm;
    thread_local std::vector<std::complex<double>> trans_buf;

    std::complex<double>* work = (M_row <= 256) ? stack_work : (heap_work.resize(M_row), heap_work.data());
    std::complex<double>* perm = (N_col <= 256) ? stack_perm : (heap_perm.resize(N_col), heap_perm.data());
    trans_buf.resize(static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h));

    for (int iv = 0; iv < Nv; ++iv) {
        fft_r2c_1d(in + static_cast<size_t>(iv) * static_cast<size_t>(Nw),
                   out_k + static_cast<size_t>(iv) * static_cast<size_t>(Nw_h),
                   plan_row, work);
    }
    transpose_blocked_16(out_k, trans_buf.data(), Nv, Nw_h);
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(trans_buf.data() + static_cast<size_t>(iw) * N_col, plan_col, false, perm);
    }
    transpose_blocked_16(trans_buf.data(), out_k, Nw_h, Nv);
}

// Combined two-real half-spectrum forward FFT sharing plan lookup & stack scratch
void fft_2d_two_real_r2c(
    const double* a,
    const double* b,
    std::complex<double>* a_k,
    std::complex<double>* b_k,
    int Nv,
    int Nw
) {
    const int Nw_h = Nw / 2 + 1;
    const size_t M_row = static_cast<size_t>(Nw / 2);
    const size_t N_col = static_cast<size_t>(Nv);
    const Fft1DPlan& plan_row = get_fft1d_plan(M_row);
    const Fft1DPlan& plan_col = get_fft1d_plan(N_col);

    std::complex<double> stack_work[256];
    std::complex<double> stack_perm[256];
    thread_local std::vector<std::complex<double>> heap_work;
    thread_local std::vector<std::complex<double>> heap_perm;
    thread_local std::vector<std::complex<double>> trans_buf;

    std::complex<double>* work = (M_row <= 256) ? stack_work : (heap_work.resize(M_row), heap_work.data());
    std::complex<double>* perm = (N_col <= 256) ? stack_perm : (heap_perm.resize(N_col), heap_perm.data());
    trans_buf.resize(static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h));

    for (int iv = 0; iv < Nv; ++iv) {
        const size_t r_in = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
        const size_t r_out = static_cast<size_t>(iv) * static_cast<size_t>(Nw_h);
        fft_r2c_1d(a + r_in, a_k + r_out, plan_row, work);
        fft_r2c_1d(b + r_in, b_k + r_out, plan_row, work);
    }
    transpose_blocked_16(a_k, trans_buf.data(), Nv, Nw_h);
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(trans_buf.data() + static_cast<size_t>(iw) * N_col, plan_col, false, perm);
    }
    transpose_blocked_16(trans_buf.data(), a_k, Nw_h, Nv);

    transpose_blocked_16(b_k, trans_buf.data(), Nv, Nw_h);
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(trans_buf.data() + static_cast<size_t>(iw) * N_col, plan_col, false, perm);
    }
    transpose_blocked_16(trans_buf.data(), b_k, Nw_h, Nv);
}

// Exact Hermitian half-spectrum 2D R2C FFT outputting TRANSPOSED layout [iw * Nv + iv] (only 1 transpose!)
void fft_2d_r2c_transposed(const double* in, std::complex<double>* out_kt, int Nv, int Nw) {
    const int Nw_h = Nw / 2 + 1;
    const size_t M_row = static_cast<size_t>(Nw / 2);
    const size_t N_col = static_cast<size_t>(Nv);
    const Fft1DPlan& plan_row = get_fft1d_plan(M_row);
    const Fft1DPlan& plan_col = get_fft1d_plan(N_col);

    std::complex<double> stack_work[256];
    std::complex<double> stack_perm[256];
    thread_local std::vector<std::complex<double>> heap_work;
    thread_local std::vector<std::complex<double>> heap_perm;
    thread_local std::vector<std::complex<double>> row_k;

    std::complex<double>* work = (M_row <= 256) ? stack_work : (heap_work.resize(M_row), heap_work.data());
    std::complex<double>* perm = (N_col <= 256) ? stack_perm : (heap_perm.resize(N_col), heap_perm.data());
    row_k.resize(static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h));

    for (int iv = 0; iv < Nv; ++iv) {
        fft_r2c_1d(in + static_cast<size_t>(iv) * static_cast<size_t>(Nw),
                   row_k.data() + static_cast<size_t>(iv) * static_cast<size_t>(Nw_h),
                   plan_row, work);
    }
    transpose_blocked_16(row_k.data(), out_kt, Nv, Nw_h);
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(out_kt + static_cast<size_t>(iw) * N_col, plan_col, false, perm);
    }
}

// Combined two-real transposed half-spectrum R2C FFT (only 2 transposes total instead of 4!)
void fft_2d_two_real_r2c_transposed(
    const double* a,
    const double* b,
    std::complex<double>* a_kt,
    std::complex<double>* b_kt,
    int Nv,
    int Nw
) {
    const int Nw_h = Nw / 2 + 1;
    const size_t M_row = static_cast<size_t>(Nw / 2);
    const size_t N_col = static_cast<size_t>(Nv);
    const Fft1DPlan& plan_row = get_fft1d_plan(M_row);
    const Fft1DPlan& plan_col = get_fft1d_plan(N_col);

    std::complex<double> stack_work[256];
    std::complex<double> stack_perm[256];
    thread_local std::vector<std::complex<double>> heap_work;
    thread_local std::vector<std::complex<double>> heap_perm;
    thread_local std::vector<std::complex<double>> row_a;
    thread_local std::vector<std::complex<double>> row_b;

    std::complex<double>* work = (M_row <= 256) ? stack_work : (heap_work.resize(M_row), heap_work.data());
    std::complex<double>* perm = (N_col <= 256) ? stack_perm : (heap_perm.resize(N_col), heap_perm.data());
    row_a.resize(static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h));
    row_b.resize(static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h));

    for (int iv = 0; iv < Nv; ++iv) {
        const size_t r_in = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
        const size_t r_out = static_cast<size_t>(iv) * static_cast<size_t>(Nw_h);
        fft_r2c_1d(a + r_in, row_a.data() + r_out, plan_row, work);
        fft_r2c_1d(b + r_in, row_b.data() + r_out, plan_row, work);
    }
    transpose_blocked_16(row_a.data(), a_kt, Nv, Nw_h);
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(a_kt + static_cast<size_t>(iw) * N_col, plan_col, false, perm);
    }
    transpose_blocked_16(row_b.data(), b_kt, Nv, Nw_h);
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(b_kt + static_cast<size_t>(iw) * N_col, plan_col, false, perm);
    }
}

// Exact Hermitian half-spectrum 2D C2R FFT from const TRANSPOSED layout [iw * Nv + iv] (only 1 transpose!)
void fft_2d_c2r_from_transposed(const std::complex<double>* in_kt, double* out, int Nv, int Nw) {
    const int Nw_h = Nw / 2 + 1;
    const size_t M_row = static_cast<size_t>(Nw / 2);
    const size_t N_col = static_cast<size_t>(Nv);
    const size_t spec_total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h);
    const Fft1DPlan& plan_row = get_fft1d_plan(M_row);
    const Fft1DPlan& plan_col = get_fft1d_plan(N_col);

    std::complex<double> stack_tmp[256];
    std::complex<double> stack_work[256];
    std::complex<double> stack_perm[256];
    thread_local std::vector<std::complex<double>> heap_tmp;
    thread_local std::vector<std::complex<double>> heap_work;
    thread_local std::vector<std::complex<double>> heap_perm;
    thread_local std::vector<std::complex<double>> col_buf;
    thread_local std::vector<std::complex<double>> row_k;

    std::complex<double>* tmp = (M_row <= 256) ? stack_tmp : (heap_tmp.resize(M_row), heap_tmp.data());
    std::complex<double>* work = (M_row <= 256) ? stack_work : (heap_work.resize(M_row), heap_work.data());
    std::complex<double>* perm = (N_col <= 256) ? stack_perm : (heap_perm.resize(N_col), heap_perm.data());
    col_buf.resize(spec_total);
    row_k.resize(spec_total);

    std::copy(in_kt, in_kt + spec_total, col_buf.data());
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(col_buf.data() + static_cast<size_t>(iw) * N_col, plan_col, true, perm);
    }
    transpose_blocked_16(col_buf.data(), row_k.data(), Nw_h, Nv);
    for (int iv = 0; iv < Nv; ++iv) {
        fft_c2r_1d(row_k.data() + static_cast<size_t>(iv) * static_cast<size_t>(Nw_h),
                   out + static_cast<size_t>(iv) * static_cast<size_t>(Nw),
                   plan_row, tmp, work);
    }
}

// Exact Hermitian half-spectrum 2D C2R FFT: const complex (Nv x (Nw/2 + 1)) -> real (Nv x Nw)
void fft_2d_c2r(const std::complex<double>* in_k, double* out, int Nv, int Nw) {
    const int Nw_h = Nw / 2 + 1;
    const size_t M_row = static_cast<size_t>(Nw / 2);
    const size_t N_col = static_cast<size_t>(Nv);
    const Fft1DPlan& plan_row = get_fft1d_plan(M_row);
    const Fft1DPlan& plan_col = get_fft1d_plan(N_col);

    std::complex<double> stack_tmp[256];
    std::complex<double> stack_work[256];
    std::complex<double> stack_perm[256];
    thread_local std::vector<std::complex<double>> heap_tmp;
    thread_local std::vector<std::complex<double>> heap_work;
    thread_local std::vector<std::complex<double>> heap_perm;
    thread_local std::vector<std::complex<double>> trans_buf;
    thread_local std::vector<std::complex<double>> row_k;

    std::complex<double>* tmp = (M_row <= 256) ? stack_tmp : (heap_tmp.resize(M_row), heap_tmp.data());
    std::complex<double>* work = (M_row <= 256) ? stack_work : (heap_work.resize(M_row), heap_work.data());
    std::complex<double>* perm = (N_col <= 256) ? stack_perm : (heap_perm.resize(N_col), heap_perm.data());
    trans_buf.resize(static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h));
    row_k.resize(static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h));

    transpose_blocked_16(in_k, trans_buf.data(), Nv, Nw_h);
    for (int iw = 0; iw < Nw_h; ++iw) {
        fft_1d_radix4(trans_buf.data() + static_cast<size_t>(iw) * N_col, plan_col, true, perm);
    }
    transpose_blocked_16(trans_buf.data(), row_k.data(), Nw_h, Nv);
    for (int iv = 0; iv < Nv; ++iv) {
        fft_c2r_1d(row_k.data() + static_cast<size_t>(iv) * static_cast<size_t>(Nw_h),
                   out + static_cast<size_t>(iv) * static_cast<size_t>(Nw),
                   plan_row, tmp, work);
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
    elastic_dome_heights.assign(static_cast<size_t>(Nv) * static_cast<size_t>(Nw), 0.0);

    // Precompute spectral wavenumbers & k^4 table once per surface field
    const int q_nv = Nv / 2 + 1;
    const int q_nw = Nw / 2 + 1;
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    cached_kv_arr.resize(static_cast<size_t>(Nv));
    cached_kw_arr.resize(static_cast<size_t>(q_nw));
    cached_k4_grid.assign(static_cast<size_t>(q_nv) * static_cast<size_t>(q_nw), 0.0);
    for (int m = 0; m < Nv; ++m) {
        const int km = (m <= Nv / 2) ? m : (m - Nv);
        cached_kv_arr[static_cast<size_t>(m)] = (m == Nv / 2) ? 0.0 : (static_cast<double>(km) * two_pi_Lv);
    }
    for (int n = 0; n < q_nw; ++n) {
        cached_kw_arr[static_cast<size_t>(n)] = (n == Nw / 2) ? 0.0 : (static_cast<double>(n) * two_pi_Lw);
    }
    for (int mr = 0; mr < q_nv; ++mr) {
        const double kv_phys = static_cast<double>(mr) * two_pi_Lv;
        const size_t off = static_cast<size_t>(mr) * static_cast<size_t>(q_nw);
        for (int nr = 0; nr < q_nw; ++nr) {
            if (mr == 0 && nr == 0) continue;
            const double kw_phys = static_cast<double>(nr) * two_pi_Lw;
            const double k2 = kv_phys * kv_phys + kw_phys * kw_phys;
            cached_k4_grid[off + static_cast<size_t>(nr)] = k2 * k2;
        }
    }
}

void SurfaceHeightField::ensure_omega_unit_grid(double h_eff_A, double gamma_s_eV_A2) {
    const int q_nv = Nv / 2 + 1;
    const int q_nw = Nw / 2 + 1;
    const size_t q_total = static_cast<size_t>(q_nv) * static_cast<size_t>(q_nw);
    if (cached_omega_unit_grid.size() == q_total &&
        std::abs(h_eff_A - cached_omega_h_eff) <= 1.0e-6 * std::max(1.0, cached_omega_h_eff) &&
        std::abs(gamma_s_eV_A2 - cached_omega_gamma_s) <= 1.0e-9 * std::max(1.0e-3, cached_omega_gamma_s)) {
        return;
    }
    cached_omega_unit_grid.assign(q_total, 0.0);
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    for (int mr = 0; mr < q_nv; ++mr) {
        const double kv_phys = static_cast<double>(mr) * two_pi_Lv;
        const size_t off = static_cast<size_t>(mr) * static_cast<size_t>(q_nw);
        for (int nr = 0; nr < q_nw; ++nr) {
            if (mr == 0 && nr == 0) continue;
            const double kw_phys = static_cast<double>(nr) * two_pi_Lw;
            const double k = std::sqrt(kv_phys * kv_phys + kw_phys * kw_phys);
            cached_omega_unit_grid[off + static_cast<size_t>(nr)] =
                compute_orchard_viscous_rate_s(k, h_eff_A, gamma_s_eV_A2, 1.0);
        }
    }
    cached_omega_h_eff = h_eff_A;
    cached_omega_gamma_s = gamma_s_eV_A2;
}

void SurfaceHeightField::reset() {
    std::fill(heights.begin(), heights.end(), 0.0);
    std::fill(elastic_dome_heights.begin(), elastic_dome_heights.end(), 0.0);
    std::fill(modal_memory_q.begin(), modal_memory_q.end(), std::complex<double>(0.0, 0.0));
    std::fill(tau11_Pa.begin(), tau11_Pa.end(), 0.0);
    std::fill(tau22_Pa.begin(), tau22_Pa.end(), 0.0);
    std::fill(tau33_Pa.begin(), tau33_Pa.end(), 0.0);
    std::fill(tau12_Pa.begin(), tau12_Pa.end(), 0.0);
    last_ve_telemetry = ViscoelasticTelemetry{};
    residual_envelope_frac = 0.0;
}

double SurfaceHeightField::get_cell_height(int iv, int iw) const {
    int i = wrap_index(iv, Nv);
    int j = wrap_index(iw, Nw);
    size_t idx = static_cast<size_t>(i) * static_cast<size_t>(Nw) + static_cast<size_t>(j);
    double h_m = heights[idx];
    double h_e = elastic_dome_heights.empty() ? 0.0 : elastic_dome_heights[idx];
    return h_m + h_e;
}

double SurfaceHeightField::get_cell_mass_height(int iv, int iw) const {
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

void SurfaceHeightField::cell_mass_gradient(int iv, int iw, double& dh_dv, double& dh_dw) const {
    double h_vp = get_cell_mass_height(iv + 1, iw);
    double h_vm = get_cell_mass_height(iv - 1, iw);
    double h_wp = get_cell_mass_height(iv, iw + 1);
    double h_wm = get_cell_mass_height(iv, iw - 1);
    dh_dv = (h_vp - h_vm) / (2.0 * dv);
    dh_dw = (h_wp - h_wm) / (2.0 * dw);
}

double SurfaceHeightField::sample_grid_vw_A(const std::vector<double>& grid, double v_A, double w_A) const {
    if (grid.empty()) return 0.0;
    double vs = wrap_periodic(v_A + 0.5 * Lv, Lv);
    double ws = wrap_periodic(w_A + 0.5 * Lw, Lw);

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

    double h00 = grid[static_cast<size_t>(ia) * static_cast<size_t>(Nw) + static_cast<size_t>(ja)];
    double h10 = grid[static_cast<size_t>(ib) * static_cast<size_t>(Nw) + static_cast<size_t>(ja)];
    double h01 = grid[static_cast<size_t>(ia) * static_cast<size_t>(Nw) + static_cast<size_t>(jb)];
    double h11 = grid[static_cast<size_t>(ib) * static_cast<size_t>(Nw) + static_cast<size_t>(jb)];

    double h0 = h00 * (1.0 - tv) + h10 * tv;
    double h1 = h01 * (1.0 - tv) + h11 * tv;
    return h0 * (1.0 - tw) + h1 * tw;
}

double SurfaceHeightField::get_height_vw_A(double v_A, double w_A) const {
    return sample_grid_vw_A(heights, v_A, w_A) + sample_grid_vw_A(elastic_dome_heights, v_A, w_A);
}

double SurfaceHeightField::get_height_A(const Vector3D& pos) const {
    return get_height_vw_A(pos.dot(v_axis), pos.dot(w_axis));
}

double SurfaceHeightField::get_elastic_dome_height_vw_A(double v_A, double w_A) const {
    return sample_grid_vw_A(elastic_dome_heights, v_A, w_A);
}

double SurfaceHeightField::get_elastic_dome_height_A(const Vector3D& pos) const {
    return get_elastic_dome_height_vw_A(pos.dot(v_axis), pos.dot(w_axis));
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

double SurfaceHeightField::get_mass_depth_below_surface_A(const Vector3D& pos) const {
    double h_mass = sample_grid_vw_A(heights, pos.dot(v_axis), pos.dot(w_axis));
    return pos.dot(u_axis) - h_mass;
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

    // Precompute exact normalized 1D separable periodic Gaussian weights using thread_local scratch buffers
    const int span_i = 2 * rad_i + 1;
    const int span_j = 2 * rad_j + 1;
    thread_local std::vector<double> wv;
    thread_local std::vector<double> ww;
    thread_local std::vector<int> iv_idx;
    thread_local std::vector<int> iw_idx;
    thread_local std::vector<double> w_2d;
    wv.resize(static_cast<size_t>(span_i));
    ww.resize(static_cast<size_t>(span_j));
    iv_idx.resize(static_cast<size_t>(span_i));
    iw_idx.resize(static_cast<size_t>(span_j));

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
        w_2d.resize(static_cast<size_t>(span_i) * static_cast<size_t>(span_j));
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

void SurfaceHeightField::deposit_volume_to_grid_vw(
    std::vector<double>& grid,
    double v_A,
    double w_A,
    double delta_vol_A3,
    double sigma_A
) {
    if (std::abs(delta_vol_A3) <= 1e-18 || grid.empty()) return;
    double vs = wrap_periodic(v_A + 0.5 * Lv, Lv);
    double ws = wrap_periodic(w_A + 0.5 * Lw, Lw);
    double v_centered = vs - 0.5 * Lv;
    double w_centered = ws - 0.5 * Lw;
    double total_dh_cells = delta_vol_A3 / (dv * dw);

    int center_i = wrap_index(static_cast<int>(std::floor(vs / dv)), Nv);
    int center_j = wrap_index(static_cast<int>(std::floor(ws / dw)), Nw);

    if (sigma_A <= 1e-6) {
        grid[static_cast<size_t>(center_i) * Nw + center_j] += total_dh_cells;
        return;
    }

    double sigma_eff = std::max(sigma_A, 0.35 * std::min(dv, dw));
    double inv_2sig2 = 1.0 / (2.0 * sigma_eff * sigma_eff);
    int half_i = std::min(Nv / 2, static_cast<int>(std::ceil(3.5 * sigma_eff / dv)));
    int half_j = std::min(Nw / 2, static_cast<int>(std::ceil(3.5 * sigma_eff / dw)));

    int span_i = std::min(Nv, 2 * half_i + 1);
    int span_j = std::min(Nw, 2 * half_j + 1);
    thread_local std::vector<int> iv_idx;
    thread_local std::vector<int> iw_idx;
    thread_local std::vector<double> wv;
    thread_local std::vector<double> ww;
    iv_idx.resize(static_cast<size_t>(span_i));
    iw_idx.resize(static_cast<size_t>(span_j));
    wv.resize(static_cast<size_t>(span_i));
    ww.resize(static_cast<size_t>(span_j));

    double sum_v = 0.0;
    for (int a = 0; a < span_i; ++a) {
        int ii = wrap_index(center_i - half_i + a, Nv);
        iv_idx[a] = ii;
        double vc = -0.5 * Lv + (static_cast<double>(ii) + 0.5) * dv;
        double d = vc - v_centered;
        if (d > 0.5 * Lv) d -= Lv;
        if (d < -0.5 * Lv) d += Lv;
        double wt = std::exp(-(d * d) * inv_2sig2);
        wv[a] = wt;
        sum_v += wt;
    }
    double sum_w = 0.0;
    for (int b = 0; b < span_j; ++b) {
        int jj = wrap_index(center_j - half_j + b, Nw);
        iw_idx[b] = jj;
        double wc = -0.5 * Lw + (static_cast<double>(jj) + 0.5) * dw;
        double d = wc - w_centered;
        if (d > 0.5 * Lw) d -= Lw;
        if (d < -0.5 * Lw) d += Lw;
        double wt = std::exp(-(d * d) * inv_2sig2);
        ww[b] = wt;
        sum_w += wt;
    }
    if (sum_v * sum_w <= 1e-30) {
        grid[static_cast<size_t>(center_i) * Nw + center_j] += total_dh_cells;
        return;
    }
    double norm = total_dh_cells / (sum_v * sum_w);
    for (int a = 0; a < span_i; ++a) {
        double wa_norm = wv[a] * norm;
        size_t row_off = static_cast<size_t>(iv_idx[a]) * static_cast<size_t>(Nw);
        for (int b = 0; b < span_j; ++b) {
            grid[row_off + static_cast<size_t>(iw_idx[b])] += wa_norm * ww[b];
        }
    }
}

void SurfaceHeightField::deposit_volume_vw(
    double v_A,
    double w_A,
    double delta_vol_A3,
    double sigma_A
) {
    deposit_volume_to_grid_vw(heights, v_A, w_A, delta_vol_A3, sigma_A);
}

void SurfaceHeightField::clear_elastic_dome() {
    std::fill(elastic_dome_heights.begin(), elastic_dome_heights.end(), 0.0);
}

void SurfaceHeightField::add_elastic_dome_vw(
    double v_A,
    double w_A,
    double delta_vol_A3,
    double sigma_A
) {
    deposit_volume_to_grid_vw(elastic_dome_heights, v_A, w_A, delta_vol_A3, sigma_A);
}

void SurfaceHeightField::deposit_volume_grid_vw(
    int src_Nv,
    int src_Nw,
    double src_dv,
    double src_dw,
    const std::vector<double>& col_dV_A3,
    const std::vector<int>& dirty_cols,
    double sigma_A
) {
    if (dirty_cols.empty() || src_Nv <= 0 || src_Nw <= 0) return;

    if (sigma_A <= 1e-6 || dirty_cols.size() <= 64) {
        for (int c : dirty_cols) {
            double dV = col_dV_A3[static_cast<size_t>(c)];
            if (std::abs(dV) <= 1e-18) continue;
            int iv_s = c / src_Nw;
            int iw_s = c % src_Nw;
            double vc = -0.5 * Lv + (static_cast<double>(iv_s) + 0.5) * src_dv;
            double wc = -0.5 * Lw + (static_cast<double>(iw_s) + 0.5) * src_dw;
            deposit_volume_vw(vc, wc, dV, sigma_A);
        }
        return;
    }

    // Exact 2-pass separable 1D periodic Gaussian splat: O(Nv * Nw * (span_i + span_j)) instead of O(N_dirty * span_i * span_j)
    const double sigma_eff = std::max(sigma_A, 0.35 * std::min(dv, dw));
    const double inv_2sig2 = 1.0 / (2.0 * sigma_eff * sigma_eff);
    const int half_i = std::min(Nv / 2, static_cast<int>(std::ceil(3.5 * sigma_eff / dv)));
    const int half_j = std::min(Nw / 2, static_cast<int>(std::ceil(3.5 * sigma_eff / dw)));
    const int span_i = std::min(Nv, 2 * half_i + 1);
    const int span_j = std::min(Nw, 2 * half_j + 1);
    const double inv_cell_area = 1.0 / (dv * dw);

    thread_local std::vector<double> tmp_vw;
    thread_local std::vector<double> wv;
    thread_local std::vector<double> ww;
    thread_local std::vector<int> iv_idx;
    thread_local std::vector<int> iw_idx;
    thread_local std::vector<uint8_t> row_has_nz;
    thread_local std::vector<uint8_t> col_has_nz;

    const size_t tmp_sz = static_cast<size_t>(Nv) * static_cast<size_t>(src_Nw);
    tmp_vw.assign(tmp_sz, 0.0);
    wv.resize(static_cast<size_t>(span_i));
    ww.resize(static_cast<size_t>(span_j));
    iv_idx.resize(static_cast<size_t>(span_i));
    iw_idx.resize(static_cast<size_t>(span_j));
    row_has_nz.assign(static_cast<size_t>(src_Nv), 0);
    col_has_nz.assign(static_cast<size_t>(src_Nw), 0);

    for (int c : dirty_cols) {
        if (std::abs(col_dV_A3[static_cast<size_t>(c)]) <= 1e-18) continue;
        row_has_nz[static_cast<size_t>(c / src_Nw)] = 1;
        col_has_nz[static_cast<size_t>(c % src_Nw)] = 1;
    }

    // Pass 1: splat along v-axis (src_Nv -> Nv) for each active source row
    for (int iv_s = 0; iv_s < src_Nv; ++iv_s) {
        if (!row_has_nz[static_cast<size_t>(iv_s)]) continue;
        double v_A = -0.5 * Lv + (static_cast<double>(iv_s) + 0.5) * src_dv;
        double vs = wrap_periodic(v_A + 0.5 * Lv, Lv);
        double v_centered = vs - 0.5 * Lv;
        int center_i = wrap_index(static_cast<int>(std::floor(vs / dv)), Nv);

        double sum_v = 0.0;
        for (int a = 0; a < span_i; ++a) {
            int ii = wrap_index(center_i - half_i + a, Nv);
            iv_idx[static_cast<size_t>(a)] = ii;
            double vc = -0.5 * Lv + (static_cast<double>(ii) + 0.5) * dv;
            double d = vc - v_centered;
            if (d > 0.5 * Lv) d -= Lv;
            if (d < -0.5 * Lv) d += Lv;
            double wt = std::exp(-(d * d) * inv_2sig2);
            wv[static_cast<size_t>(a)] = wt;
            sum_v += wt;
        }
        const size_t src_row_off = static_cast<size_t>(iv_s) * static_cast<size_t>(src_Nw);
        if (sum_v <= 1e-30) {
            const size_t dst_row_off = static_cast<size_t>(center_i) * static_cast<size_t>(src_Nw);
            for (int iw_s = 0; iw_s < src_Nw; ++iw_s) {
                if (!col_has_nz[static_cast<size_t>(iw_s)]) continue;
                double dV = col_dV_A3[src_row_off + static_cast<size_t>(iw_s)];
                if (std::abs(dV) > 1e-18) {
                    tmp_vw[dst_row_off + static_cast<size_t>(iw_s)] += dV;
                }
            }
            continue;
        }
        const double inv_sum_v = 1.0 / sum_v;
        for (int a = 0; a < span_i; ++a) wv[static_cast<size_t>(a)] *= inv_sum_v;

        for (int iw_s = 0; iw_s < src_Nw; ++iw_s) {
            if (!col_has_nz[static_cast<size_t>(iw_s)]) continue;
            double dV = col_dV_A3[src_row_off + static_cast<size_t>(iw_s)];
            if (std::abs(dV) <= 1e-18) continue;
            for (int a = 0; a < span_i; ++a) {
                tmp_vw[static_cast<size_t>(iv_idx[static_cast<size_t>(a)]) * static_cast<size_t>(src_Nw) + static_cast<size_t>(iw_s)] +=
                    wv[static_cast<size_t>(a)] * dV;
            }
        }
    }

    // Pass 2: splat along w-axis (src_Nw -> Nw) into heights
    for (int iw_s = 0; iw_s < src_Nw; ++iw_s) {
        if (!col_has_nz[static_cast<size_t>(iw_s)]) continue;
        double w_A = -0.5 * Lw + (static_cast<double>(iw_s) + 0.5) * src_dw;
        double ws = wrap_periodic(w_A + 0.5 * Lw, Lw);
        double w_centered = ws - 0.5 * Lw;
        int center_j = wrap_index(static_cast<int>(std::floor(ws / dw)), Nw);

        double sum_w = 0.0;
        for (int b = 0; b < span_j; ++b) {
            int jj = wrap_index(center_j - half_j + b, Nw);
            iw_idx[static_cast<size_t>(b)] = jj;
            double wc = -0.5 * Lw + (static_cast<double>(jj) + 0.5) * dw;
            double d = wc - w_centered;
            if (d > 0.5 * Lw) d -= Lw;
            if (d < -0.5 * Lw) d += Lw;
            double wt = std::exp(-(d * d) * inv_2sig2);
            ww[static_cast<size_t>(b)] = wt;
            sum_w += wt;
        }
        if (sum_w <= 1e-30) {
            for (int i_surf = 0; i_surf < Nv; ++i_surf) {
                double val = tmp_vw[static_cast<size_t>(i_surf) * static_cast<size_t>(src_Nw) + static_cast<size_t>(iw_s)];
                if (std::abs(val) > 1e-18) {
                    heights[static_cast<size_t>(i_surf) * static_cast<size_t>(Nw) + static_cast<size_t>(center_j)] += val * inv_cell_area;
                }
            }
            continue;
        }
        const double scale_w = inv_cell_area / sum_w;
        for (int b = 0; b < span_j; ++b) ww[static_cast<size_t>(b)] *= scale_w;

        for (int i_surf = 0; i_surf < Nv; ++i_surf) {
            double val = tmp_vw[static_cast<size_t>(i_surf) * static_cast<size_t>(src_Nw) + static_cast<size_t>(iw_s)];
            if (std::abs(val) <= 1e-18) continue;
            const size_t dst_row_off = static_cast<size_t>(i_surf) * static_cast<size_t>(Nw);
            for (int b = 0; b < span_j; ++b) {
                heights[dst_row_off + static_cast<size_t>(iw_idx[static_cast<size_t>(b)])] += val * ww[static_cast<size_t>(b)];
            }
        }
    }
}

void SurfaceHeightField::apply_spectral_filter(double nu_dt_A2, double B_dt_A4) {
    if (nu_dt_A2 <= 1e-18 && B_dt_A4 <= 1e-18) return;

    const int Nw_h = Nw / 2 + 1;
    const size_t spec_total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h);
    thread_local std::vector<std::complex<double>> buf;
    buf.resize(spec_total);
    fft_2d_r2c(heights.data(), buf.data(), Nv, Nw);

    // Apply exact analytical decay factor exp(-(nu_dt * k^2 + B_dt * k^4))
    // k=(0,0) has decay == 1.0 identically, conserving total surface volume to machine precision.
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    for (int m = 0; m < Nv; ++m) {
        int km = (m <= Nv / 2) ? m : (m - Nv);
        double kv = static_cast<double>(km) * two_pi_Lv;
        double kv2 = kv * kv;
        size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw_h);
        for (int n = 0; n < Nw_h; ++n) {
            if (m == 0 && n == 0) continue;
            double kw = static_cast<double>(n) * two_pi_Lw;
            double k2 = kv2 + kw * kw;
            double arg = nu_dt_A2 * k2 + B_dt_A4 * (k2 * k2);
            double factor = (arg > 60.0) ? 0.0 : std::exp(-arg);
            buf[off + static_cast<size_t>(n)] *= factor;
        }
    }

    fft_2d_c2r(buf.data(), heights.data(), Nv, Nw);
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

    const int Nw_h = Nw / 2 + 1;
    const size_t spec_total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h);
    thread_local std::vector<std::complex<double>> buf;
    buf.resize(spec_total);
    fft_2d_r2c(heights.data(), buf.data(), Nv, Nw);

    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    for (int m = 0; m < Nv; ++m) {
        int km = (m <= Nv / 2) ? m : (m - Nv);
        double kv = static_cast<double>(km) * two_pi_Lv;
        size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw_h);
        for (int n = 0; n < Nw_h; ++n) {
            if (m == 0 && n == 0) continue; // Exact k=0 volume preservation
            double kw = static_cast<double>(n) * two_pi_Lw;
            double k2 = kv * kv + kw * kw;
            double k_par = kv * bpar_v + kw * bpar_w;
            double k_perp = kv * bperp_v + kw * bperp_w;
            // arg > 0 => damping; arg < 0 => unstable BH band
            double arg = nu_eff * k2 - g_par * (k_par * k_par) - g_perp * (k_perp * k_perp) + B_bal * (k2 * k2);
            double factor = (arg > 60.0) ? 0.0 : std::exp(std::clamp(-arg, -60.0, 0.25));
            buf[off + static_cast<size_t>(n)] *= factor;
        }
    }

    fft_2d_c2r(buf.data(), heights.data(), Nv, Nw);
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

void SurfaceHeightField::compute_jeffreys_linear_eigenrates(
    double omega0_s,
    double mullins_rate_s,
    double lambda1_s,
    double beta,
    double& s_fast_out,
    double& s_slow_out
) {
    double w0 = std::max(0.0, omega0_s);
    double wm = std::max(0.0, mullins_rate_s);
    double b = std::clamp(beta, 1.0e-3, 0.999999);
    if (lambda1_s <= 1.0e-18 || w0 <= 0.0) {
        double r = -(w0 + wm);
        s_fast_out = r;
        s_slow_out = r;
        return;
    }
    // 2x2 state matrix A for y = [h_k, q_k]^T:
    //   a11 = -(w0 / b + wm),  a12 = -1 / b
    //   a21 = -(1 - b) * w0 / (b * lam1),  a22 = -1 / (b * lam1)
    double inv_b = 1.0 / b;
    double inv_bl = 1.0 / (b * lambda1_s);
    double a11 = -(w0 * inv_b + wm);
    double a22 = -inv_bl;
    double tr = a11 + a22; // strictly < 0
    double det = (w0 + wm) * inv_bl; // >= 0
    double diff = a11 - a22;
    double disc = diff * diff + 4.0 * (1.0 - b) * w0 * inv_b * inv_bl;
    double sq = std::sqrt(std::max(0.0, disc));
    s_fast_out = 0.5 * (tr - sq);
    s_slow_out = (std::abs(s_fast_out) > 1.0e-30) ? (det / s_fast_out) : 0.5 * (tr + sq);
    if (s_slow_out > 0.0) s_slow_out = 0.0;
}

void SurfaceHeightField::ensure_viscoelastic_state() {
    const size_t total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    const size_t spec_total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw / 2 + 1);
    if (modal_memory_q.size() != spec_total) {
        modal_memory_q.assign(spec_total, std::complex<double>(0.0, 0.0));
    }
    if (tau11_Pa.size() != total) {
        tau11_Pa.assign(total, 0.0);
        tau22_Pa.assign(total, 0.0);
        tau33_Pa.assign(total, 0.0);
        tau12_Pa.assign(total, 0.0);
    }
}

namespace {
// Quadrant-symmetric cached 2x2 Jeffreys modal propagator:
//   [h_new, q_new]^T = E * [h, q]^T + P * [f1, f2]^T
// Unconditionally stable for all dt > 0, lambda1 > 0, beta in (0, 1).
struct JeffreysProp2x2 {
    double E11, E12, E21, E22;
    double P11, P12, P21, P22;
};

JeffreysProp2x2 compute_jeffreys_prop_2x2(
    double omega0_s,
    double mullins_rate_s,
    double lambda1_s,
    double beta,
    double dt_s
) {
    JeffreysProp2x2 pr{1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0};
    if (dt_s <= 0.0) return pr;
    const double w0 = std::max(0.0, omega0_s);
    const double wm = std::max(0.0, mullins_rate_s);
    const double b = std::clamp(beta, 1.0e-3, 0.999999);

    if (lambda1_s <= 1.0e-18 || w0 <= 1.0e-30) {
        const double rate = w0 + wm;
        const double arg = rate * dt_s;
        const double dec = (arg > 60.0) ? 0.0 : std::exp(-arg);
        const double phi = (arg > 1.0e-6) ? ((1.0 - dec) / rate) : dt_s;
        pr.E11 = dec;
        pr.E22 = 0.0;
        pr.P11 = phi;
        return pr;
    }

    const double inv_b = 1.0 / b;
    const double inv_bl = 1.0 / (b * lambda1_s);
    const double a11 = -(w0 * inv_b + wm);
    const double a12 = -inv_b;
    const double a21 = -(1.0 - b) * w0 * inv_b / lambda1_s;
    const double a22 = -inv_bl;
    const double det = (w0 + wm) * inv_bl;

    double s1 = 0.0, s2 = 0.0;
    SurfaceHeightField::compute_jeffreys_linear_eigenrates(w0, wm, lambda1_s, b, s1, s2);

    auto safe_exp = [](double x) {
        if (x < -70.0) return 0.0;
        if (x > 40.0) return std::exp(40.0);
        return std::exp(x);
    };

    const double e1 = safe_exp(s1 * dt_s);
    const double e2 = safe_exp(s2 * dt_s);

    // Sylvester formula for E = exp(A * dt)
    double c1 = 0.0;
    double c0 = 0.0;
    if (std::abs(s1 - s2) > 1.0e-12 * std::max(1.0, std::abs(s1))) {
        c1 = (e1 - e2) / (s1 - s2);
        c0 = e2 - c1 * s2;
    } else {
        c1 = dt_s * e1;
        c0 = e1 * (1.0 - s1 * dt_s);
    }

    pr.E11 = c0 + c1 * a11;
    pr.E12 = c1 * a12;
    pr.E21 = c1 * a21;
    pr.E22 = c0 + c1 * a22;

    if (det > 1.0e-30) {
        const double M11 = pr.E11 - 1.0;
        const double M12 = pr.E12;
        const double M21 = pr.E21;
        const double M22 = pr.E22 - 1.0;
        const double inv_det = 1.0 / det;
        pr.P11 = inv_det * (a22 * M11 - a12 * M21);
        pr.P12 = inv_det * (a22 * M12 - a12 * M22);
        pr.P21 = inv_det * (-a21 * M11 + a11 * M21);
        pr.P22 = inv_det * (-a21 * M12 + a11 * M22);
    } else {
        pr.P11 = dt_s;
        pr.P22 = dt_s;
    }
    return pr;
}

std::vector<double> build_normalized_envelope_weights(SpikeEnvelopeType type, int n_sub, double dt_sub) {
    int n = std::max(1, n_sub);
    std::vector<double> w(static_cast<size_t>(n), 1.0);
    if (n == 1 || type == SpikeEnvelopeType::STEP) {
        double val = 1.0 / std::max(1.0e-30, static_cast<double>(n) * dt_sub);
        std::fill(w.begin(), w.end(), val);
        return w;
    }
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        double u = (static_cast<double>(i) + 0.5) / static_cast<double>(n); // in (0, 1)
        if (type == SpikeEnvelopeType::EXP) {
            // Truncated exponential decay across 3 characteristic lifetimes
            w[static_cast<size_t>(i)] = std::exp(-3.0 * u);
        } else {
            // Truncated Gaussian pulse centered at u = 0.35 with sigma = 0.22
            double z = (u - 0.35) / 0.22;
            w[static_cast<size_t>(i)] = std::exp(-0.5 * z * z);
        }
        sum += w[static_cast<size_t>(i)] * dt_sub;
    }
    double inv_sum = (sum > 1.0e-30) ? (1.0 / sum) : (1.0 / std::max(1.0e-30, static_cast<double>(n) * dt_sub));
    for (double& v : w) v *= inv_sum;
    return w;
}
} // namespace

SurfaceHeightField::StressStepSummary SurfaceHeightField::update_realspace_stress_cells(
    const std::vector<double>& dh_dt_grid,
    double dt_s,
    const ViscoelasticParams& params,
    std::vector<double>& jn_v_out,
    std::vector<double>& jn_w_out,
    ViscoelasticTelemetry& tel_io
) {
    StressStepSummary summary;
    const size_t total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    if (jn_v_out.size() != total) jn_v_out.resize(total);
    if (jn_w_out.size() != total) jn_w_out.resize(total);
    if (dt_s <= 0.0 || params.eta0_Pa_s <= 0.0 || params.h_eff_A <= 1.0e-9) {
        std::fill(jn_v_out.begin(), jn_v_out.end(), 0.0);
        std::fill(jn_w_out.begin(), jn_w_out.end(), 0.0);
        return summary;
    }

    ensure_viscoelastic_state();

    const double b = std::clamp(params.beta, 1.0e-3, 0.999999);
    const double eta0 = params.eta0_Pa_s;
    const double eta_s = b * eta0;
    const double eta_p = (1.0 - b) * eta0;
    const double lam1 = params.lambda1_s;
    const double h_eff = std::max(1.0, params.h_eff_A);
    const double h_eff2 = h_eff * h_eff;
    const double inv_2dv = 0.5 / dv;
    const double inv_2dw = 0.5 / dw;
    const double inv_dv2 = 1.0 / (dv * dv);
    const double inv_dw2 = 1.0 / (dw * dw);
    const double inv_h_eff = 1.0 / h_eff;
    const double max_D_N = 0.20 * (dv * dw) / std::max(1.0e-30, dt_s);
    const bool has_lam1 = (lam1 > 1.0e-18);
    const double decay_arg_lam1 = has_lam1 ? (dt_s / lam1) : 0.0;
    const double dec_lam1 = has_lam1 ? ((decay_arg_lam1 > 70.0) ? 0.0 : std::exp(-decay_arg_lam1)) : 0.0;
    const double inv_lam1 = has_lam1 ? (1.0 / lam1) : 0.0;
    const bool is_newtonian = (!has_lam1 || params.model == SurfaceRheologyModel::NEWTONIAN_ORCHARD);
    const bool is_cj = (!is_newtonian && params.model == SurfaceRheologyModel::COROTATIONAL_JEFFREYS);
    constexpr double STRESS_CAP_PA = 1.0e15; // 1e6 GPa divergence fuse for Oldroyd-B blow-up detection

    double tau_sq_sum = 0.0;
    double n1_sq_sum = 0.0;
    double n2_sq_sum = 0.0;
    double eta_eff_sum = 0.0;
    double max_wi_step = 0.0;
    double max_wi_ext_step = 0.0;
    double max_jn_abs = 0.0;
    bool diverged = tel_io.stress_diverged;

    const double* __restrict h_ptr = heights.data();
    const double* __restrict dhdt_ptr = dh_dt_grid.data();
    double* __restrict t11_ptr = tau11_Pa.data();
    double* __restrict t22_ptr = tau22_Pa.data();
    double* __restrict t33_ptr = tau33_Pa.data();
    double* __restrict t12_ptr = tau12_Pa.data();
    double* __restrict jnv_ptr = jn_v_out.data();
    double* __restrict jnw_ptr = jn_w_out.data();
    const double dt_over_lam1 = has_lam1 ? (dt_s * inv_lam1) : 0.0;

    auto scalar_newt_cell = [&](size_t id, size_t ivp_id, size_t ivm_id, size_t iwp_id, size_t iwm_id) {
        const double h_c = h_ptr[id], h_vp = h_ptr[ivp_id], h_vm = h_ptr[ivm_id], h_wp = h_ptr[iwp_id], h_wm = h_ptr[iwm_id];
        const double gv = (h_vp - h_vm) * inv_2dv, gw = (h_wp - h_wm) * inv_2dw;
        const double g2 = gv * gv + gw * gw, g = std::sqrt(g2);
        const double h_dot = dhdt_ptr[id];
        const double dhdot_dv = (dhdt_ptr[ivp_id] - dhdt_ptr[ivm_id]) * inv_2dv;
        const double dhdot_dw = (dhdt_ptr[iwp_id] - dhdt_ptr[iwm_id]) * inv_2dw;
        const double gamma_dot = std::sqrt(dhdot_dv * dhdot_dv + dhdot_dw * dhdot_dw) * g + (std::abs(h_dot) * inv_h_eff) * g;
        const double h_lap = (h_vp + h_vm - 2.0 * h_c) * inv_dv2 + (h_wp + h_wm - 2.0 * h_c) * inv_dw2;
        const double one_plus_g2 = 1.0 + g2;
        const double eps_dot = std::abs(gv * dhdot_dv + gw * dhdot_dw) / one_plus_g2 + std::abs(h_lap * h_dot) / std::sqrt(one_plus_g2);
        const double wi = lam1 * gamma_dot, wi_ext = lam1 * eps_dot;
        if (wi > max_wi_step) max_wi_step = wi;
        if (wi_ext > max_wi_ext_step) max_wi_ext_step = wi_ext;
        const double c11 = 2.0 * eta_p * eps_dot, c22 = -c11, c12 = eta_p * gamma_dot;
        t11_ptr[id] = c11; t22_ptr[id] = c22; t33_ptr[id] = 0.0; t12_ptr[id] = c12;
        eta_eff_sum += eta0;
        const double N1 = c11 - c22, N2 = c22;
        tau_sq_sum += c11 * c11 + c22 * c22 + 2.0 * c12 * c12;
        n1_sq_sum += N1 * N1; n2_sq_sum += N2 * N2;
        double D_N = (h_eff2 / std::max(1.0e-12, eta0)) * ((N1 + N2) / one_plus_g2);
        D_N = std::clamp(D_N, -max_D_N, max_D_N);
        const double jv_val = -D_N * gv, jw_val = -D_N * gw;
        jnv_ptr[id] = jv_val; jnw_ptr[id] = jw_val;
        const double a_jn = std::max(std::abs(jv_val), std::abs(jw_val));
        if (a_jn > max_jn_abs) max_jn_abs = a_jn;
    };

    auto scalar_cj_cell = [&](size_t id, size_t ivp_id, size_t ivm_id, size_t iwp_id, size_t iwm_id) {
        const double h_c = h_ptr[id], h_vp = h_ptr[ivp_id], h_vm = h_ptr[ivm_id], h_wp = h_ptr[iwp_id], h_wm = h_ptr[iwm_id];
        const double gv = (h_vp - h_vm) * inv_2dv, gw = (h_wp - h_wm) * inv_2dw;
        const double g2 = gv * gv + gw * gw, g = std::sqrt(g2);
        const double h_dot = dhdt_ptr[id];
        const double dhdot_dv = (dhdt_ptr[ivp_id] - dhdt_ptr[ivm_id]) * inv_2dv;
        const double dhdot_dw = (dhdt_ptr[iwp_id] - dhdt_ptr[iwm_id]) * inv_2dw;
        const double gamma_dot = std::sqrt(dhdot_dv * dhdot_dv + dhdot_dw * dhdot_dw) * g + (std::abs(h_dot) * inv_h_eff) * g;
        const double h_lap = (h_vp + h_vm - 2.0 * h_c) * inv_dv2 + (h_wp + h_wm - 2.0 * h_c) * inv_dw2;
        const double one_plus_g2 = 1.0 + g2;
        const double eps_dot = std::abs(gv * dhdot_dv + gw * dhdot_dw) / one_plus_g2 + std::abs(h_lap * h_dot) / std::sqrt(one_plus_g2);
        const double wi = lam1 * gamma_dot, wi_ext = lam1 * eps_dot;
        if (wi > max_wi_step) max_wi_step = wi;
        if (wi_ext > max_wi_ext_step) max_wi_ext_step = wi_ext;

        const double old11 = t11_ptr[id], old22 = t22_ptr[id], old33 = t33_ptr[id], old12 = t12_ptr[id];
        const double u0 = 0.5 * (old11 - old22), s_mean0 = 0.5 * (old11 + old22);
        const double inv_denom = 1.0 / (1.0 + wi * wi);
        const double wi_e = 2.0 * eta_p * eps_dot;
        const double u_eq = (wi_e + wi * eta_p * gamma_dot) * inv_denom;
        const double v_eq = (eta_p * gamma_dot - wi * wi_e) * inv_denom;
        const double phi = gamma_dot * dt_s;
        double c_phi, s_phi;
        if (std::abs(phi) < 1.0e-2) {
            const double p2 = phi * phi;
            c_phi = 1.0 - p2 * (0.5 - p2 * (1.0 / 24.0));
            s_phi = phi * (1.0 - p2 * ((1.0 / 6.0) - p2 * (1.0 / 120.0)));
        } else {
            c_phi = std::cos(phi);
            s_phi = std::sin(phi);
        }
        const double du = u0 - u_eq, dv_st = old12 - v_eq;
        const double u1 = u_eq + dec_lam1 * (c_phi * du + s_phi * dv_st);
        const double v1 = v_eq + dec_lam1 * (-s_phi * du + c_phi * dv_st);
        const double s_mean1 = s_mean0 * dec_lam1;
        const double n11 = s_mean1 + u1, n22 = s_mean1 - u1, n33 = old33 * dec_lam1, n12 = v1;
        t11_ptr[id] = n11; t22_ptr[id] = n22; t33_ptr[id] = n33; t12_ptr[id] = n12;

        const double eta_cell = eta_s + eta_p * inv_denom;
        eta_eff_sum += eta_cell;
        const double N1 = n11 - n22, N2 = n22 - n33;
        tau_sq_sum += n11 * n11 + n22 * n22 + n33 * n33 + 2.0 * n12 * n12;
        n1_sq_sum += N1 * N1; n2_sq_sum += N2 * N2;
        double D_N = (h_eff2 / std::max(1.0e-12, eta_cell)) * ((N1 + N2) / one_plus_g2);
        D_N = std::clamp(D_N, -max_D_N, max_D_N);
        const double jv_val = -D_N * gv, jw_val = -D_N * gw;
        jnv_ptr[id] = jv_val; jnw_ptr[id] = jw_val;
        const double a_jn = std::max(std::abs(jv_val), std::abs(jw_val));
        if (a_jn > max_jn_abs) max_jn_abs = a_jn;
    };

    auto scalar_ob_cell = [&](size_t id, size_t ivp_id, size_t ivm_id, size_t iwp_id, size_t iwm_id) {
        const double h_c = h_ptr[id], h_vp = h_ptr[ivp_id], h_vm = h_ptr[ivm_id], h_wp = h_ptr[iwp_id], h_wm = h_ptr[iwm_id];
        const double gv = (h_vp - h_vm) * inv_2dv, gw = (h_wp - h_wm) * inv_2dw;
        const double g2 = gv * gv + gw * gw, g = std::sqrt(g2);
        const double h_dot = dhdt_ptr[id];
        const double dhdot_dv = (dhdt_ptr[ivp_id] - dhdt_ptr[ivm_id]) * inv_2dv;
        const double dhdot_dw = (dhdt_ptr[iwp_id] - dhdt_ptr[iwm_id]) * inv_2dw;
        const double gamma_dot = std::sqrt(dhdot_dv * dhdot_dv + dhdot_dw * dhdot_dw) * g + (std::abs(h_dot) * inv_h_eff) * g;
        const double h_lap = (h_vp + h_vm - 2.0 * h_c) * inv_dv2 + (h_wp + h_wm - 2.0 * h_c) * inv_dw2;
        const double one_plus_g2 = 1.0 + g2;
        const double eps_dot = std::abs(gv * dhdot_dv + gw * dhdot_dw) / one_plus_g2 + std::abs(h_lap * h_dot) / std::sqrt(one_plus_g2);
        const double wi = lam1 * gamma_dot, wi_ext = lam1 * eps_dot;
        if (wi > max_wi_step) max_wi_step = wi;
        if (wi_ext > max_wi_ext_step) max_wi_ext_step = wi_ext;

        const double old11 = t11_ptr[id], old22 = t22_ptr[id], old33 = t33_ptr[id], old12 = t12_ptr[id];
        const double two_lam1_eps = 2.0 * lam1 * eps_dot;
        const double a = 2.0 * eps_dot * dt_s;
        double dec22 = dec_lam1, e11 = dec_lam1;
        bool blew_up_11 = false;
        if (a < 1.0e-2) {
            const double ea = 1.0 + a * (1.0 + a * (0.5 + a * ((1.0 / 6.0) + a * ((1.0 / 24.0) + a * (1.0 / 120.0)))));
            dec22 = dec_lam1 / ea;
            e11 = dec_lam1 * ea;
        } else {
            const double r22_dt = dt_over_lam1 + a;
            dec22 = (r22_dt > 70.0) ? 0.0 : std::exp(-r22_dt);
            const double exp_arg11 = a - dt_over_lam1;
            if (exp_arg11 > 35.0) blew_up_11 = true;
            else e11 = (exp_arg11 < -70.0) ? 0.0 : std::exp(exp_arg11);
        }
        const double tau22_eq = (-2.0 * eta_p * eps_dot) / (1.0 + two_lam1_eps);
        const double tau22_new = tau22_eq + (old22 - tau22_eq) * dec22;
        const double tau12_src = eta_p * gamma_dot + lam1 * gamma_dot * 0.5 * (old22 + tau22_new);
        double tau12_new = tau12_src + (old12 - tau12_src) * dec_lam1;
        const double r11 = (1.0 - two_lam1_eps) * inv_lam1;
        double tau11_new = old11;
        const double src11 = (2.0 * eta_p * eps_dot + 2.0 * lam1 * gamma_dot * 0.5 * (old12 + tau12_new)) * inv_lam1;
        if (blew_up_11) {
            diverged = true;
            tau11_new = STRESS_CAP_PA;
        } else if (std::abs(r11 * dt_s) > 1.0e-6) {
            tau11_new = old11 * e11 + src11 * ((1.0 - e11) / r11);
        } else {
            tau11_new = old11 * e11 + src11 * dt_s;
        }
        if (!std::isfinite(tau11_new) || std::abs(tau11_new) >= STRESS_CAP_PA) {
            diverged = true;
            tau11_new = std::copysign(STRESS_CAP_PA, std::isfinite(tau11_new) ? tau11_new : 1.0);
        }
        if (!std::isfinite(tau12_new) || std::abs(tau12_new) >= STRESS_CAP_PA) {
            diverged = true;
            tau12_new = std::copysign(STRESS_CAP_PA, std::isfinite(tau12_new) ? tau12_new : 1.0);
        }
        const double n11 = tau11_new, n22 = std::clamp(tau22_new, -STRESS_CAP_PA, STRESS_CAP_PA), n33 = old33 * dec_lam1, n12 = tau12_new;
        t11_ptr[id] = n11; t22_ptr[id] = n22; t33_ptr[id] = n33; t12_ptr[id] = n12;
        eta_eff_sum += eta0;
        const double N1 = n11 - n22, N2 = n22 - n33;
        tau_sq_sum += n11 * n11 + n22 * n22 + n33 * n33 + 2.0 * n12 * n12;
        n1_sq_sum += N1 * N1; n2_sq_sum += N2 * N2;
        double D_N = (h_eff2 / std::max(1.0e-12, eta0)) * ((N1 + N2) / one_plus_g2);
        if (std::abs(D_N) > max_D_N) {
            if (std::abs(N1) > 1.0e12 || std::abs(n11) >= STRESS_CAP_PA * 0.5) diverged = true;
            D_N = std::clamp(D_N, -max_D_N, max_D_N);
        }
        const double jv_val = -D_N * gv, jw_val = -D_N * gw;
        jnv_ptr[id] = jv_val; jnw_ptr[id] = jw_val;
        const double a_jn = std::max(std::abs(jv_val), std::abs(jw_val));
        if (a_jn > max_jn_abs) max_jn_abs = a_jn;
    };

#if defined(__AVX2__)
    auto hsum256 = [](__m256d v) -> double {
        __m128d lo = _mm256_castpd256_pd128(v);
        __m128d hi = _mm256_extractf128_pd(v, 1);
        __m128d s = _mm_add_pd(lo, hi);
        return _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s)));
    };
    auto hmax256 = [](__m256d v) -> double {
        __m128d lo = _mm256_castpd256_pd128(v);
        __m128d hi = _mm256_extractf128_pd(v, 1);
        __m128d m = _mm_max_pd(lo, hi);
        return _mm_cvtsd_f64(_mm_max_sd(m, _mm_unpackhi_pd(m, m)));
    };
    const __m256d v_abs_mask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7FFFFFFFFFFFFFFFLL));
    const __m256d v_one = _mm256_set1_pd(1.0);
    const __m256d v_two = _mm256_set1_pd(2.0);
    const __m256d v_half = _mm256_set1_pd(0.5);
    const __m256d v_inv2dv = _mm256_set1_pd(inv_2dv);
    const __m256d v_inv2dw = _mm256_set1_pd(inv_2dw);
    const __m256d v_invdv2 = _mm256_set1_pd(inv_dv2);
    const __m256d v_invdw2 = _mm256_set1_pd(inv_dw2);
    const __m256d v_invheff = _mm256_set1_pd(inv_h_eff);
    const __m256d v_heff2 = _mm256_set1_pd(h_eff2);
    const __m256d v_lam1 = _mm256_set1_pd(lam1);
    const __m256d v_inv_lam1 = _mm256_set1_pd(inv_lam1);
    const __m256d v_dec = _mm256_set1_pd(dec_lam1);
    const __m256d v_dts = _mm256_set1_pd(dt_s);
    const __m256d v_eta0 = _mm256_set1_pd(eta0);
    const __m256d v_etas = _mm256_set1_pd(eta_s);
    const __m256d v_etap = _mm256_set1_pd(eta_p);
    const __m256d v_two_etap = _mm256_set1_pd(2.0 * eta_p);
    const __m256d v_eta_floor = _mm256_set1_pd(1.0e-12);
    const __m256d v_inv_eta0_safe = _mm256_set1_pd(h_eff2 / std::max(1.0e-12, eta0));
    const __m256d v_maxDN = _mm256_set1_pd(max_D_N);
    const __m256d v_neg_maxDN = _mm256_set1_pd(-max_D_N);
    const __m256d v_tay_thr = _mm256_set1_pd(1.0e-2);
    const __m256d v_cap = _mm256_set1_pd(STRESS_CAP_PA);
    const __m256d v_r11_thr = _mm256_set1_pd(1.0e-6);
    const __m256d v_c1_24 = _mm256_set1_pd(1.0 / 24.0);
    const __m256d v_c1_6 = _mm256_set1_pd(1.0 / 6.0);
    const __m256d v_c1_120 = _mm256_set1_pd(1.0 / 120.0);

    __m256d acc_tau2 = _mm256_setzero_pd();
    __m256d acc_n12 = _mm256_setzero_pd();
    __m256d acc_n22 = _mm256_setzero_pd();
    __m256d acc_eta = _mm256_setzero_pd();
    __m256d acc_wi = _mm256_setzero_pd();
    __m256d acc_wie = _mm256_setzero_pd();
    __m256d acc_jn = _mm256_setzero_pd();
#endif

    if (is_newtonian) {
        for (int iv = 0; iv < Nv; ++iv) {
            const int ip = (iv + 1 == Nv) ? 0 : (iv + 1);
            const int im = (iv == 0) ? (Nv - 1) : (iv - 1);
            const size_t row_off = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
            const size_t ip_off = static_cast<size_t>(ip) * static_cast<size_t>(Nw);
            const size_t im_off = static_cast<size_t>(im) * static_cast<size_t>(Nw);
            scalar_newt_cell(row_off, ip_off, im_off, row_off + 1, row_off + static_cast<size_t>(Nw - 1));
            for (int iw = 1; iw < Nw - 1; ++iw) {
                const size_t u = static_cast<size_t>(iw), id = row_off + u;
                scalar_newt_cell(id, ip_off + u, im_off + u, id + 1, id - 1);
            }
            if (Nw > 1) {
                const size_t last = static_cast<size_t>(Nw - 1);
                scalar_newt_cell(row_off + last, ip_off + last, im_off + last, row_off, row_off + last - 1);
            }
        }
    } else if (is_cj) {
        for (int iv = 0; iv < Nv; ++iv) {
            const int ip = (iv + 1 == Nv) ? 0 : (iv + 1);
            const int im = (iv == 0) ? (Nv - 1) : (iv - 1);
            const size_t row_off = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
            const size_t ip_off = static_cast<size_t>(ip) * static_cast<size_t>(Nw);
            const size_t im_off = static_cast<size_t>(im) * static_cast<size_t>(Nw);

            scalar_cj_cell(row_off, ip_off, im_off, row_off + 1, row_off + static_cast<size_t>(Nw - 1));
            int iw = 1;
#if defined(__AVX2__)
            for (; iw + 4 <= Nw - 1; iw += 4) {
                const size_t u = static_cast<size_t>(iw);
                const size_t id = row_off + u;
                const __m256d h_c  = _mm256_loadu_pd(h_ptr + id);
                const __m256d h_vp = _mm256_loadu_pd(h_ptr + ip_off + u);
                const __m256d h_vm = _mm256_loadu_pd(h_ptr + im_off + u);
                const __m256d h_wp = _mm256_loadu_pd(h_ptr + id + 1);
                const __m256d h_wm = _mm256_loadu_pd(h_ptr + id - 1);
                const __m256d gv = _mm256_mul_pd(_mm256_sub_pd(h_vp, h_vm), v_inv2dv);
                const __m256d gw = _mm256_mul_pd(_mm256_sub_pd(h_wp, h_wm), v_inv2dw);
                const __m256d g2 = _mm256_add_pd(_mm256_mul_pd(gv, gv), _mm256_mul_pd(gw, gw));
                const __m256d g  = _mm256_sqrt_pd(g2);

                const __m256d h_dot = _mm256_loadu_pd(dhdt_ptr + id);
                const __m256d dhdv = _mm256_mul_pd(_mm256_sub_pd(_mm256_loadu_pd(dhdt_ptr + ip_off + u), _mm256_loadu_pd(dhdt_ptr + im_off + u)), v_inv2dv);
                const __m256d dhdw = _mm256_mul_pd(_mm256_sub_pd(_mm256_loadu_pd(dhdt_ptr + id + 1), _mm256_loadu_pd(dhdt_ptr + id - 1)), v_inv2dw);
                const __m256d grad_hdot = _mm256_sqrt_pd(_mm256_add_pd(_mm256_mul_pd(dhdv, dhdv), _mm256_mul_pd(dhdw, dhdw)));
                const __m256d abs_hdot = _mm256_and_pd(h_dot, v_abs_mask);
                const __m256d gamma_dot = _mm256_mul_pd(_mm256_add_pd(grad_hdot, _mm256_mul_pd(abs_hdot, v_invheff)), g);

                const __m256d phi = _mm256_mul_pd(gamma_dot, v_dts);
                if (_mm256_movemask_pd(_mm256_cmp_pd(_mm256_and_pd(phi, v_abs_mask), v_tay_thr, _CMP_GE_OQ))) {
                    for (int k = 0; k < 4; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        scalar_cj_cell(id + sk, ip_off + u + sk, im_off + u + sk, id + sk + 1, id + sk - 1);
                    }
                    continue;
                }

                const __m256d two_hc = _mm256_mul_pd(v_two, h_c);
                const __m256d h_lap = _mm256_add_pd(
                    _mm256_mul_pd(_mm256_sub_pd(_mm256_add_pd(h_vp, h_vm), two_hc), v_invdv2),
                    _mm256_mul_pd(_mm256_sub_pd(_mm256_add_pd(h_wp, h_wm), two_hc), v_invdw2)
                );
                const __m256d one_g2 = _mm256_add_pd(v_one, g2);
                const __m256d inv_one_g2 = _mm256_div_pd(v_one, one_g2);
                const __m256d metric = _mm256_mul_pd(_mm256_and_pd(_mm256_add_pd(_mm256_mul_pd(gv, dhdv), _mm256_mul_pd(gw, dhdw)), v_abs_mask), inv_one_g2);
                const __m256d curv = _mm256_div_pd(_mm256_and_pd(_mm256_mul_pd(h_lap, h_dot), v_abs_mask), _mm256_sqrt_pd(one_g2));
                const __m256d eps_dot = _mm256_add_pd(metric, curv);

                const __m256d wi = _mm256_mul_pd(v_lam1, gamma_dot);
                const __m256d wi_ext = _mm256_mul_pd(v_lam1, eps_dot);
                acc_wi = _mm256_max_pd(acc_wi, wi);
                acc_wie = _mm256_max_pd(acc_wie, wi_ext);

                const __m256d old11 = _mm256_loadu_pd(t11_ptr + id);
                const __m256d old22 = _mm256_loadu_pd(t22_ptr + id);
                const __m256d old33 = _mm256_loadu_pd(t33_ptr + id);
                const __m256d old12 = _mm256_loadu_pd(t12_ptr + id);
                const __m256d u0 = _mm256_mul_pd(v_half, _mm256_sub_pd(old11, old22));
                const __m256d sm0 = _mm256_mul_pd(v_half, _mm256_add_pd(old11, old22));

                const __m256d inv_den = _mm256_div_pd(v_one, _mm256_add_pd(v_one, _mm256_mul_pd(wi, wi)));
                const __m256d wi_e = _mm256_mul_pd(v_two_etap, eps_dot);
                const __m256d eg = _mm256_mul_pd(v_etap, gamma_dot);
                const __m256d u_eq = _mm256_mul_pd(_mm256_add_pd(wi_e, _mm256_mul_pd(wi, eg)), inv_den);
                const __m256d v_eq = _mm256_mul_pd(_mm256_sub_pd(eg, _mm256_mul_pd(wi, wi_e)), inv_den);

                const __m256d p2 = _mm256_mul_pd(phi, phi);
                const __m256d c_phi = _mm256_sub_pd(v_one, _mm256_mul_pd(p2, _mm256_sub_pd(v_half, _mm256_mul_pd(p2, v_c1_24))));
                const __m256d s_phi = _mm256_mul_pd(phi, _mm256_sub_pd(v_one, _mm256_mul_pd(p2, _mm256_sub_pd(v_c1_6, _mm256_mul_pd(p2, v_c1_120)))));

                const __m256d du = _mm256_sub_pd(u0, u_eq);
                const __m256d dvst = _mm256_sub_pd(old12, v_eq);
                const __m256d u1 = _mm256_add_pd(u_eq, _mm256_mul_pd(v_dec, _mm256_add_pd(_mm256_mul_pd(c_phi, du), _mm256_mul_pd(s_phi, dvst))));
                const __m256d v1 = _mm256_add_pd(v_eq, _mm256_mul_pd(v_dec, _mm256_sub_pd(_mm256_mul_pd(c_phi, dvst), _mm256_mul_pd(s_phi, du))));
                const __m256d sm1 = _mm256_mul_pd(sm0, v_dec);

                const __m256d n11 = _mm256_add_pd(sm1, u1);
                const __m256d n22 = _mm256_sub_pd(sm1, u1);
                const __m256d n33 = _mm256_mul_pd(old33, v_dec);
                const __m256d n12 = v1;
                _mm256_storeu_pd(t11_ptr + id, n11);
                _mm256_storeu_pd(t22_ptr + id, n22);
                _mm256_storeu_pd(t33_ptr + id, n33);
                _mm256_storeu_pd(t12_ptr + id, n12);

                const __m256d eta_c = _mm256_add_pd(v_etas, _mm256_mul_pd(v_etap, inv_den));
                acc_eta = _mm256_add_pd(acc_eta, eta_c);
                const __m256d N1 = _mm256_sub_pd(n11, n22);
                const __m256d N2 = _mm256_sub_pd(n22, n33);
                acc_tau2 = _mm256_add_pd(acc_tau2, _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(n11, n11), _mm256_mul_pd(n22, n22)),
                                                                 _mm256_add_pd(_mm256_mul_pd(n33, n33), _mm256_mul_pd(v_two, _mm256_mul_pd(n12, n12)))));
                acc_n12 = _mm256_add_pd(acc_n12, _mm256_mul_pd(N1, N1));
                acc_n22 = _mm256_add_pd(acc_n22, _mm256_mul_pd(N2, N2));

                __m256d D_N = _mm256_mul_pd(_mm256_div_pd(v_heff2, _mm256_max_pd(v_eta_floor, eta_c)),
                                            _mm256_mul_pd(_mm256_add_pd(N1, N2), inv_one_g2));
                D_N = _mm256_min_pd(_mm256_max_pd(D_N, v_neg_maxDN), v_maxDN);
                const __m256d jv = _mm256_mul_pd(_mm256_sub_pd(_mm256_setzero_pd(), D_N), gv);
                const __m256d jw = _mm256_mul_pd(_mm256_sub_pd(_mm256_setzero_pd(), D_N), gw);
                _mm256_storeu_pd(jnv_ptr + id, jv);
                _mm256_storeu_pd(jnw_ptr + id, jw);
                acc_jn = _mm256_max_pd(acc_jn, _mm256_max_pd(_mm256_and_pd(jv, v_abs_mask), _mm256_and_pd(jw, v_abs_mask)));
            }
#endif
            for (; iw < Nw - 1; ++iw) {
                const size_t u = static_cast<size_t>(iw), id = row_off + u;
                scalar_cj_cell(id, ip_off + u, im_off + u, id + 1, id - 1);
            }
            if (Nw > 1) {
                const size_t last = static_cast<size_t>(Nw - 1);
                scalar_cj_cell(row_off + last, ip_off + last, im_off + last, row_off, row_off + last - 1);
            }
        }
    } else {
        // CONVECTED_JEFFREYS (Oldroyd-B)
        for (int iv = 0; iv < Nv; ++iv) {
            const int ip = (iv + 1 == Nv) ? 0 : (iv + 1);
            const int im = (iv == 0) ? (Nv - 1) : (iv - 1);
            const size_t row_off = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
            const size_t ip_off = static_cast<size_t>(ip) * static_cast<size_t>(Nw);
            const size_t im_off = static_cast<size_t>(im) * static_cast<size_t>(Nw);

            scalar_ob_cell(row_off, ip_off, im_off, row_off + 1, row_off + static_cast<size_t>(Nw - 1));
            int iw = 1;
#if defined(__AVX2__)
            for (; iw + 4 <= Nw - 1; iw += 4) {
                const size_t u = static_cast<size_t>(iw);
                const size_t id = row_off + u;
                const __m256d h_c  = _mm256_loadu_pd(h_ptr + id);
                const __m256d h_vp = _mm256_loadu_pd(h_ptr + ip_off + u);
                const __m256d h_vm = _mm256_loadu_pd(h_ptr + im_off + u);
                const __m256d h_wp = _mm256_loadu_pd(h_ptr + id + 1);
                const __m256d h_wm = _mm256_loadu_pd(h_ptr + id - 1);
                const __m256d gv = _mm256_mul_pd(_mm256_sub_pd(h_vp, h_vm), v_inv2dv);
                const __m256d gw = _mm256_mul_pd(_mm256_sub_pd(h_wp, h_wm), v_inv2dw);
                const __m256d g2 = _mm256_add_pd(_mm256_mul_pd(gv, gv), _mm256_mul_pd(gw, gw));
                const __m256d g  = _mm256_sqrt_pd(g2);

                const __m256d h_dot = _mm256_loadu_pd(dhdt_ptr + id);
                const __m256d dhdv = _mm256_mul_pd(_mm256_sub_pd(_mm256_loadu_pd(dhdt_ptr + ip_off + u), _mm256_loadu_pd(dhdt_ptr + im_off + u)), v_inv2dv);
                const __m256d dhdw = _mm256_mul_pd(_mm256_sub_pd(_mm256_loadu_pd(dhdt_ptr + id + 1), _mm256_loadu_pd(dhdt_ptr + id - 1)), v_inv2dw);
                const __m256d grad_hdot = _mm256_sqrt_pd(_mm256_add_pd(_mm256_mul_pd(dhdv, dhdv), _mm256_mul_pd(dhdw, dhdw)));
                const __m256d abs_hdot = _mm256_and_pd(h_dot, v_abs_mask);
                const __m256d gamma_dot = _mm256_mul_pd(_mm256_add_pd(grad_hdot, _mm256_mul_pd(abs_hdot, v_invheff)), g);

                const __m256d two_hc = _mm256_mul_pd(v_two, h_c);
                const __m256d h_lap = _mm256_add_pd(
                    _mm256_mul_pd(_mm256_sub_pd(_mm256_add_pd(h_vp, h_vm), two_hc), v_invdv2),
                    _mm256_mul_pd(_mm256_sub_pd(_mm256_add_pd(h_wp, h_wm), two_hc), v_invdw2)
                );
                const __m256d one_g2 = _mm256_add_pd(v_one, g2);
                const __m256d inv_one_g2 = _mm256_div_pd(v_one, one_g2);
                const __m256d metric = _mm256_mul_pd(_mm256_and_pd(_mm256_add_pd(_mm256_mul_pd(gv, dhdv), _mm256_mul_pd(gw, dhdw)), v_abs_mask), inv_one_g2);
                const __m256d curv = _mm256_div_pd(_mm256_and_pd(_mm256_mul_pd(h_lap, h_dot), v_abs_mask), _mm256_sqrt_pd(one_g2));
                const __m256d eps_dot = _mm256_add_pd(metric, curv);

                const __m256d a = _mm256_mul_pd(_mm256_mul_pd(v_two, eps_dot), v_dts);
                if (_mm256_movemask_pd(_mm256_cmp_pd(a, v_tay_thr, _CMP_GE_OQ))) {
                    for (int k = 0; k < 4; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        scalar_ob_cell(id + sk, ip_off + u + sk, im_off + u + sk, id + sk + 1, id + sk - 1);
                    }
                    continue;
                }

                const __m256d old11 = _mm256_loadu_pd(t11_ptr + id);
                const __m256d old22 = _mm256_loadu_pd(t22_ptr + id);
                const __m256d old33 = _mm256_loadu_pd(t33_ptr + id);
                const __m256d old12 = _mm256_loadu_pd(t12_ptr + id);

                const __m256d two_lam1_eps = _mm256_mul_pd(_mm256_mul_pd(v_two, v_lam1), eps_dot);
                const __m256d ea = _mm256_add_pd(v_one, _mm256_mul_pd(a, _mm256_add_pd(v_one, _mm256_mul_pd(a, _mm256_add_pd(v_half, _mm256_mul_pd(a, _mm256_add_pd(v_c1_6, _mm256_mul_pd(a, _mm256_add_pd(v_c1_24, _mm256_mul_pd(a, v_c1_120))))))))));
                const __m256d dec22 = _mm256_div_pd(v_dec, ea);
                const __m256d e11 = _mm256_mul_pd(v_dec, ea);

                const __m256d t22_eq = _mm256_div_pd(_mm256_mul_pd(_mm256_sub_pd(_mm256_setzero_pd(), v_two_etap), eps_dot), _mm256_add_pd(v_one, two_lam1_eps));
                const __m256d t22_new = _mm256_add_pd(t22_eq, _mm256_mul_pd(_mm256_sub_pd(old22, t22_eq), dec22));
                const __m256d lg = _mm256_mul_pd(v_lam1, gamma_dot);
                const __m256d t12_src = _mm256_add_pd(_mm256_mul_pd(v_etap, gamma_dot), _mm256_mul_pd(lg, _mm256_mul_pd(v_half, _mm256_add_pd(old22, t22_new))));
                const __m256d t12_new = _mm256_add_pd(t12_src, _mm256_mul_pd(_mm256_sub_pd(old12, t12_src), v_dec));

                const __m256d r11 = _mm256_mul_pd(_mm256_sub_pd(v_one, two_lam1_eps), v_inv_lam1);
                const __m256d src11 = _mm256_mul_pd(_mm256_add_pd(_mm256_mul_pd(v_two_etap, eps_dot), _mm256_mul_pd(lg, _mm256_add_pd(old12, t12_new))), v_inv_lam1);
                const __m256d abs_r11dt = _mm256_and_pd(_mm256_mul_pd(r11, v_dts), v_abs_mask);
                const __m256d mask_big = _mm256_cmp_pd(abs_r11dt, v_r11_thr, _CMP_GT_OQ);
                const __m256d coeff = _mm256_blendv_pd(v_dts, _mm256_div_pd(_mm256_sub_pd(v_one, e11), r11), mask_big);
                const __m256d t11_new = _mm256_add_pd(_mm256_mul_pd(old11, e11), _mm256_mul_pd(src11, coeff));

                const __m256d N1 = _mm256_sub_pd(t11_new, t22_new);
                const __m256d n33 = _mm256_mul_pd(old33, v_dec);
                const __m256d N2 = _mm256_sub_pd(t22_new, n33);
                const __m256d D_N_raw = _mm256_mul_pd(v_inv_eta0_safe, _mm256_mul_pd(_mm256_add_pd(N1, N2), inv_one_g2));
                const __m256d bad_mask = _mm256_or_pd(
                    _mm256_or_pd(_mm256_cmp_pd(_mm256_and_pd(t11_new, v_abs_mask), v_cap, _CMP_GE_OQ),
                                 _mm256_cmp_pd(_mm256_and_pd(t12_new, v_abs_mask), v_cap, _CMP_GE_OQ)),
                    _mm256_or_pd(_mm256_cmp_pd(_mm256_and_pd(t22_new, v_abs_mask), v_cap, _CMP_GT_OQ),
                                 _mm256_cmp_pd(_mm256_and_pd(D_N_raw, v_abs_mask), v_maxDN, _CMP_GT_OQ))
                );
                const __m256d nan_mask = _mm256_or_pd(_mm256_cmp_pd(t11_new, t11_new, _CMP_UNORD_Q),
                                                      _mm256_cmp_pd(t12_new, t12_new, _CMP_UNORD_Q));
                if (_mm256_movemask_pd(_mm256_or_pd(bad_mask, nan_mask))) {
                    for (int k = 0; k < 4; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        scalar_ob_cell(id + sk, ip_off + u + sk, im_off + u + sk, id + sk + 1, id + sk - 1);
                    }
                    continue;
                }

                acc_wi = _mm256_max_pd(acc_wi, lg);
                acc_wie = _mm256_max_pd(acc_wie, _mm256_mul_pd(v_lam1, eps_dot));
                _mm256_storeu_pd(t11_ptr + id, t11_new);
                _mm256_storeu_pd(t22_ptr + id, t22_new);
                _mm256_storeu_pd(t33_ptr + id, n33);
                _mm256_storeu_pd(t12_ptr + id, t12_new);
                acc_eta = _mm256_add_pd(acc_eta, v_eta0);
                acc_tau2 = _mm256_add_pd(acc_tau2, _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(t11_new, t11_new), _mm256_mul_pd(t22_new, t22_new)),
                                                                 _mm256_add_pd(_mm256_mul_pd(n33, n33), _mm256_mul_pd(v_two, _mm256_mul_pd(t12_new, t12_new)))));
                acc_n12 = _mm256_add_pd(acc_n12, _mm256_mul_pd(N1, N1));
                acc_n22 = _mm256_add_pd(acc_n22, _mm256_mul_pd(N2, N2));
                const __m256d jv = _mm256_mul_pd(_mm256_sub_pd(_mm256_setzero_pd(), D_N_raw), gv);
                const __m256d jw = _mm256_mul_pd(_mm256_sub_pd(_mm256_setzero_pd(), D_N_raw), gw);
                _mm256_storeu_pd(jnv_ptr + id, jv);
                _mm256_storeu_pd(jnw_ptr + id, jw);
                acc_jn = _mm256_max_pd(acc_jn, _mm256_max_pd(_mm256_and_pd(jv, v_abs_mask), _mm256_and_pd(jw, v_abs_mask)));
            }
#endif
            for (; iw < Nw - 1; ++iw) {
                const size_t u = static_cast<size_t>(iw), id = row_off + u;
                scalar_ob_cell(id, ip_off + u, im_off + u, id + 1, id - 1);
            }
            if (Nw > 1) {
                const size_t last = static_cast<size_t>(Nw - 1);
                scalar_ob_cell(row_off + last, ip_off + last, im_off + last, row_off, row_off + last - 1);
            }
        }
    }

#if defined(__AVX2__)
    tau_sq_sum += hsum256(acc_tau2);
    n1_sq_sum += hsum256(acc_n12);
    n2_sq_sum += hsum256(acc_n22);
    eta_eff_sum += hsum256(acc_eta);
    max_wi_step = std::max(max_wi_step, hmax256(acc_wi));
    max_wi_ext_step = std::max(max_wi_ext_step, hmax256(acc_wie));
    max_jn_abs = std::max(max_jn_abs, hmax256(acc_jn));
#endif

    const double inv_n = 1.0 / static_cast<double>(total);
    constexpr double PA_TO_GPA = 1.0e-9;
    tel_io.tau_rms_GPa = std::sqrt(tau_sq_sum * inv_n) * PA_TO_GPA;
    tel_io.N1_rms_GPa = std::sqrt(n1_sq_sum * inv_n) * PA_TO_GPA;
    tel_io.N2_rms_GPa = std::sqrt(n2_sq_sum * inv_n) * PA_TO_GPA;
    tel_io.eta_eff_mean_Pa_s = eta_eff_sum * inv_n;
    tel_io.max_wi = std::max(tel_io.max_wi, max_wi_step);
    tel_io.stress_diverged = diverged;
    summary.has_jn_nonzero = (max_jn_abs > 1.0e-22);
    summary.max_jn_abs = max_jn_abs;
    summary.max_wi_step = max_wi_step;
    summary.max_wi_ext_step = max_wi_ext_step;
    return summary;
}

ViscoelasticTelemetry SurfaceHeightField::apply_viscoelastic_spike_envelope(
    const CascadeTemporalEnvelope& env,
    const ViscoelasticParams& params,
    double window_duration_s
) {
    ViscoelasticTelemetry tel;
    tel.eta_eff_mean_Pa_s = (params.eta0_Pa_s > 0.0) ? params.eta0_Pa_s : 0.0;

    // Fallback to exact original ballistic relaxation in Newtonian mode or invalid spike window
    if (params.model == SurfaceRheologyModel::NEWTONIAN_ORCHARD || env.t_spike_s <= 1.0e-20) {
        apply_ballistic_relaxation(
            env.nu_bal_A2,
            env.surf_nuc_energy_eV,
            env.E_coh_eV,
            env.beam_dir,
            env.bh_amp,
            env.sputter_atoms,
            env.atomic_vol_A3
        );
        last_ve_telemetry = tel;
        return tel;
    }

    ensure_viscoelastic_state();

    const double t_spike = env.t_spike_s;
    const double t_win = (window_duration_s > 0.0) ? std::min(t_spike, window_duration_s) : t_spike;
    const double load_frac = std::clamp(t_win / t_spike, 0.0, 1.0);
    // Carryover from any prior high-flux overlapped spike
    const double effective_impulse_scale = load_frac + residual_envelope_frac;
    residual_envelope_frac = std::max(0.0, 1.0 - load_frac);

    const int n_sub = std::clamp(params.substeps, 1, 128);
    const double dt_sub = t_win / static_cast<double>(n_sub);
    const std::vector<double> weights = build_normalized_envelope_weights(params.envelope, n_sub, dt_sub);

    // Compute per-cascade ballistic & Bradley-Harper spectral arguments (exact parity with apply_ballistic_relaxation)
    const double area_A2 = std::max(100.0, Lv * Lw);
    double e_factor = 1.0;
    if (env.surf_nuc_energy_eV >= 0.0) {
        double e_coh = std::max(0.5, env.E_coh_eV);
        double e_ref = 500.0 * e_coh;
        double ratio = std::max(0.0, env.surf_nuc_energy_eV / e_ref);
        e_factor = std::min(2.5, 0.35 + 0.65 * std::sqrt(ratio));
    }
    const double footprint_scale = std::min(1.0, 1000.0 / area_A2);
    const double nu_eff = env.nu_bal_A2 * e_factor * footprint_scale;

    Vector3D bd = (env.beam_dir.length_squared() > 1.0e-12) ? env.beam_dir.normalized() : u_axis;
    double cos_th = std::clamp(bd.dot(u_axis), 0.05, 1.0);
    double sin2_th = std::max(0.0, 1.0 - cos_th * cos_th);
    double bv = bd.dot(v_axis);
    double bw = bd.dot(w_axis);
    double bnorm = std::hypot(bv, bw);
    double bpar_v = (bnorm > 1.0e-12) ? (bv / bnorm) : 1.0;
    double bpar_w = (bnorm > 1.0e-12) ? (bw / bnorm) : 0.0;
    double bperp_v = -bpar_w;
    double bperp_w = bpar_v;

    double g_par = 0.0, g_perp = 0.0, B_bal = 0.0;
    if (env.bh_amp > 1.0e-9 && sin2_th >= 1.0e-4) {
        double a_s = std::cbrt(std::max(1.0, env.atomic_vol_A3));
        double bh_scale = env.bh_amp * e_factor * (0.25 + 0.35 * std::max(0.0, env.sputter_atoms))
                        * footprint_scale * (a_s * a_s * 0.25);
        g_par = bh_scale * sin2_th * (1.8 * cos_th * cos_th + 0.35);
        g_perp = bh_scale * sin2_th * (0.95 - 0.55 * cos_th * cos_th);
        const double a_bh = 3.5;
        B_bal = (nu_eff + std::max(g_par, g_perp)) * (a_bh * a_bh);
    }

    const size_t total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    const int Nw_h = Nw / 2 + 1;
    const size_t spec_total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h);
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    const double b = std::clamp(params.beta, 1.0e-3, 0.999999);
    const double lam1 = std::max(0.0, params.lambda1_s);
    const double alpha_mem = (lam1 > 0.0) ? (lam1 / (lam1 + t_spike)) : 0.0;
    const bool use_visc = (params.h_eff_A > 1.0e-6 && params.eta0_Pa_s > 0.0 && params.gamma_s_eV_A2 > 0.0);

    thread_local std::vector<std::complex<double>> h_k;
    thread_local std::vector<std::complex<double>> jv_k;
    thread_local std::vector<std::complex<double>> jw_k;
    thread_local std::vector<double> dh_dt_grid;
    thread_local std::vector<double> new_h_grid;
    thread_local std::vector<double> jn_v;
    thread_local std::vector<double> jn_w;
    thread_local std::vector<double> clamped_arg_grid;
    thread_local std::vector<JeffreysProp2x2> prop_quad;

    h_k.resize(spec_total);
    jv_k.resize(spec_total);
    jw_k.resize(spec_total);
    dh_dt_grid.resize(total);
    new_h_grid.resize(total);
    jn_v.assign(total, 0.0);
    jn_w.assign(total, 0.0);
    clamped_arg_grid.assign(spec_total, 0.0);

    const int q_nv = Nv / 2 + 1;
    const int q_nw = Nw_h;
    prop_quad.resize(static_cast<size_t>(q_nv) * static_cast<size_t>(q_nw));
    if (use_visc) {
        ensure_omega_unit_grid(params.h_eff_A, params.gamma_s_eV_A2);
    }
    const double* omega_unit_grid = cached_omega_unit_grid.data();
    const double* kv_arr = cached_kv_arr.data();
    const double* kw_arr = cached_kw_arr.data();

    // Precompute transposed half-spectrum ballistic args ONCE ([n * Nv + m])
    for (int m = 0; m < Nv; ++m) {
        int km = (m <= Nv / 2) ? m : (m - Nv);
        double kv_phys = static_cast<double>(km) * two_pi_Lv;
        for (int n = 0; n < Nw_h; ++n) {
            if (m == 0 && n == 0) continue;
            double kw_phys = static_cast<double>(n) * two_pi_Lw;
            double k2 = kv_phys * kv_phys + kw_phys * kw_phys;
            double k_par = kv_phys * bpar_v + kw_phys * bpar_w;
            double k_perp = kv_phys * bperp_v + kw_phys * bperp_w;
            double arg_tot = nu_eff * k2 - g_par * (k_par * k_par) - g_perp * (k_perp * k_perp) + B_bal * (k2 * k2);
            clamped_arg_grid[static_cast<size_t>(n) * static_cast<size_t>(Nv) + static_cast<size_t>(m)] = std::clamp(arg_tot, -0.25, 60.0);
        }
    }

    // Forward transposed R2C FFT ONCE (only 1 transpose!); h_k stays in [n * Nv + m] layout
    fft_2d_r2c_transposed(heights.data(), h_k.data(), Nv, Nw);

    double current_eta_eff = (params.eta0_Pa_s > 0.0) ? params.eta0_Pa_s : 1.0;
    double cached_inv_eta = -1.0;
    bool has_jn_nonzero = false;
    const double inv_dt_sub = 1.0 / std::max(1.0e-30, dt_sub);
    const double f2_pref = (lam1 > 1.0e-18) ? ((1.0 - b) * alpha_mem / lam1) : 0.0;
    const bool has_f2_pref = (f2_pref > 0.0);
    const double jn_skip_thr = 1.0e-18 * std::min(dv, dw);

    for (int sub = 0; sub < n_sub; ++sub) {
        const double w_env = weights[static_cast<size_t>(sub)] * effective_impulse_scale;

        const bool use_jn = (sub > 0 && has_jn_nonzero);
        if (use_jn) {
            fft_2d_two_real_r2c_transposed(jn_v.data(), jn_w.data(), jv_k.data(), jw_k.data(), Nv, Nw);
        }
        const double inv_eta_eff = use_visc ? (1.0 / std::max(1.0e-30, current_eta_eff)) : 0.0;

        // Recompute quadrant-symmetric 2x2 Jeffreys propagator ONLY when effective viscosity changes >= 0.001%
        if (sub == 0 || std::abs(inv_eta_eff - cached_inv_eta) > 1.0e-5 * std::max(1.0, cached_inv_eta)) {
            for (int mr = 0; mr < q_nv; ++mr) {
                const size_t pr_off = static_cast<size_t>(mr) * static_cast<size_t>(q_nw);
                for (int nr = 0; nr < q_nw; ++nr) {
                    if (mr == 0 && nr == 0) continue;
                    const double omega_k = use_visc ? (omega_unit_grid[pr_off + static_cast<size_t>(nr)] * inv_eta_eff) : 0.0;
                    prop_quad[pr_off + static_cast<size_t>(nr)] = compute_jeffreys_prop_2x2(omega_k, 0.0, lam1, b, dt_sub);
                }
            }
            cached_inv_eta = inv_eta_eff;
        }

        for (int n = 0; n < Nw_h; ++n) {
            const double kw = kw_arr[static_cast<size_t>(n)];
            const size_t n_off = static_cast<size_t>(n) * static_cast<size_t>(Nv);
            for (int m = 0; m < Nv; ++m) {
                if (m == 0 && n == 0) continue; // Exact k=0 volume preservation
                const int mr = (m <= Nv / 2) ? m : (Nv - m);
                const size_t id = n_off + static_cast<size_t>(m);
                const size_t pr_id = static_cast<size_t>(mr) * static_cast<size_t>(q_nw) + static_cast<size_t>(n);

                const double hr = h_k[id].real();
                const double hi = h_k[id].imag();
                const double qr = modal_memory_q[id].real();
                const double qi = modal_memory_q[id].imag();

                const double bal_c = -clamped_arg_grid[id] * w_env;
                const double br = bal_c * hr;
                const double bi = bal_c * hi;

                double f1r = br;
                double f1i = bi;
                if (use_jn) {
                    const double kv = kv_arr[static_cast<size_t>(m)];
                    const std::complex<double> jvc = jv_k[id];
                    const std::complex<double> jwc = jw_k[id];
                    const double div_r = jvc.real() * kv + jwc.real() * kw;
                    const double div_i = jvc.imag() * kv + jwc.imag() * kw;
                    f1r += div_i;
                    f1i -= div_r;
                }

                double f2r = 0.0;
                double f2i = 0.0;
                if (has_f2_pref && use_visc && omega_unit_grid[pr_id] > 0.0) {
                    f2r = f2_pref * br;
                    f2i = f2_pref * bi;
                }

                const JeffreysProp2x2& P = prop_quad[pr_id];
                h_k[id] = std::complex<double>(
                    hr * P.E11 + qr * P.E12 + f1r * P.P11 + f2r * P.P12,
                    hi * P.E11 + qi * P.E12 + f1i * P.P11 + f2i * P.P12
                );
                modal_memory_q[id] = std::complex<double>(
                    hr * P.E21 + qr * P.E22 + f1r * P.P21 + f2r * P.P22,
                    hi * P.E21 + qi * P.E22 + f1i * P.P21 + f2i * P.P22
                );
            }
        }

        // Exact C2R inverse directly from transposed const h_k (only 1 transpose!)
        fft_2d_c2r_from_transposed(h_k.data(), new_h_grid.data(), Nv, Nw);
        for (size_t idx = 0; idx < total; ++idx) {
            const double new_h = new_h_grid[idx];
            dh_dt_grid[idx] = (new_h - heights[idx]) * inv_dt_sub;
            heights[idx] = new_h;
        }

        if (use_visc) {
            StressStepSummary ss = update_realspace_stress_cells(dh_dt_grid, dt_sub, params, jn_v, jn_w, tel);
            has_jn_nonzero = (ss.max_jn_abs * dt_sub > jn_skip_thr);
            if (tel.eta_eff_mean_Pa_s > 0.0) {
                current_eta_eff = tel.eta_eff_mean_Pa_s;
            }
        }
    }

    last_ve_telemetry = tel;
    return tel;
}

double SurfaceHeightField::apply_viscoelastic_relaxation(
    double delta_t_s,
    double T_K,
    const MaterialProperties& props,
    double atomic_vol_A3,
    const ViscoelasticParams& params,
    ViscoelasticTelemetry* out_telemetry,
    double qs_ecoh_ratio,
    double custom_qs_eV,
    const PolyCrystalTopology* poly_topo,
    double gb_groove_slope,
    double es_strength,
    double es_barrier_eV,
    double es_slope_sat
) {
    // Exact Newtonian fallback preserves bit-identical behavior when NEWTONIAN_ORCHARD or lambda1 == 0
    if (params.model == SurfaceRheologyModel::NEWTONIAN_ORCHARD || params.lambda1_s <= 1.0e-18) {
        double B_s = apply_mullins_relaxation(
            delta_t_s,
            T_K,
            props,
            atomic_vol_A3,
            qs_ecoh_ratio,
            custom_qs_eV,
            poly_topo,
            gb_groove_slope,
            es_strength,
            es_barrier_eV,
            es_slope_sat,
            params.h_eff_A,
            params.eta0_Pa_s
        );
        if (out_telemetry) {
            *out_telemetry = last_ve_telemetry;
        }
        return B_s;
    }

    if (delta_t_s <= 1.0e-18 || T_K <= 1.0 || atomic_vol_A3 <= 0.0) {
        if (out_telemetry) *out_telemetry = last_ve_telemetry;
        return 0.0;
    }

    ensure_viscoelastic_state();

    const double kB = 8.617333262e-5;
    const double kB_over_h = 2.083661912e10;
    double nu0 = (props.debye_temp_K > 10.0)
               ? (kB_over_h * props.debye_temp_K)
               : (1.0e13 * std::sqrt(55.845 / std::max(1.0, props.M)));
    double E_coh = (props.E_coh > 0.5) ? props.E_coh : 4.0;
    double Q_s = (custom_qs_eV > 0.0)
               ? custom_qs_eV
               : ((props.bonding == BondingType::COVALENT_SEMICONDUCTOR)
                     ? 2.10
                     : (std::max(0.10, qs_ecoh_ratio) * E_coh));
    double a_s = std::cbrt(atomic_vol_A3);
    double gamma_s = (params.gamma_s_eV_A2 > 0.0)
                   ? params.gamma_s_eV_A2
                   : ((props.bonding == BondingType::COVALENT_SEMICONDUCTOR)
                         ? MaterialDatabase::get_surface_energy_eV_A2(props)
                         : (0.25 * E_coh / (a_s * a_s)));

    double exp_arg = -Q_s / (kB * T_K);
    double D_s = (exp_arg < -70.0) ? 0.0 : (nu0 * (a_s * a_s) * std::exp(exp_arg));
    double B_s = D_s * gamma_s * std::pow(a_s, 4.0) / (kB * T_K);

    const bool use_visc = (params.h_eff_A > 1.0e-6 && params.eta0_Pa_s > 0.0);
    if (!use_visc && B_s * delta_t_s <= 1.0e-18) {
        // Still decay stored real-space stress tensor cleanly over delta_t_s
        double dec = (delta_t_s / params.lambda1_s > 70.0) ? 0.0 : std::exp(-delta_t_s / params.lambda1_s);
        for (size_t idx = 0; idx < tau11_Pa.size(); ++idx) {
            tau11_Pa[idx] *= dec; tau22_Pa[idx] *= dec; tau33_Pa[idx] *= dec; tau12_Pa[idx] *= dec;
        }
        for (auto& q : modal_memory_q) q *= dec;
        if (out_telemetry) *out_telemetry = last_ve_telemetry;
        return B_s;
    }

    const size_t total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw);
    const int Nw_h = Nw / 2 + 1;
    const size_t spec_total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h);
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;
    const double b = std::clamp(params.beta, 1.0e-3, 0.999999);
    const double lam1 = params.lambda1_s;

    ViscoelasticTelemetry tel = last_ve_telemetry;
    double rq_before_rebound = compute_mass_rms_roughness_A();

    // Stage II-A: Short elastic-rebound transient [0, dt_reb] with dt_reb = min(delta_t_s, 10 * lambda1)
    double dt_reb = use_visc ? std::min(delta_t_s, 10.0 * lam1) : 0.0;
    double dt_long = std::max(0.0, delta_t_s - dt_reb);

    thread_local std::vector<std::complex<double>> h_k;
    thread_local std::vector<std::complex<double>> jv_k;
    thread_local std::vector<std::complex<double>> jw_k;
    thread_local std::vector<double> dh_dt;
    thread_local std::vector<double> new_h_grid;
    thread_local std::vector<double> jn_v;
    thread_local std::vector<double> jn_w;
    thread_local std::vector<double> wm_grid;
    thread_local std::vector<JeffreysProp2x2> prop_quad;

    const int q_nv = Nv / 2 + 1;
    const int q_nw = Nw_h;
    const double* omega_unit_grid = nullptr;
    const double* kv_arr = cached_kv_arr.data();
    const double* kw_arr = cached_kw_arr.data();

    bool h_k_ready = false;
    if (use_visc && (dt_reb > 1.0e-22 || dt_long > 1.0e-22)) {
        ensure_omega_unit_grid(params.h_eff_A, gamma_s);
        omega_unit_grid = cached_omega_unit_grid.data();
        const size_t q_total = static_cast<size_t>(q_nv) * static_cast<size_t>(q_nw);
        wm_grid.resize(q_total);
        prop_quad.resize(q_total);
        if (B_s > 0.0) {
            const double* k4 = cached_k4_grid.data();
            for (size_t id = 0; id < q_total; ++id) {
                wm_grid[id] = B_s * k4[id];
            }
        } else {
            std::fill(wm_grid.begin(), wm_grid.end(), 0.0);
        }
        h_k.resize(spec_total);
        fft_2d_r2c_transposed(heights.data(), h_k.data(), Nv, Nw);
        h_k_ready = true;
    }

    if (dt_reb > 1.0e-22) {
        int n_reb = std::clamp(params.substeps, 4, 64);
        double dt_sub = dt_reb / static_cast<double>(n_reb);
        const double inv_dt_sub = 1.0 / std::max(1.0e-30, dt_sub);
        const double jn_skip_thr = 1.0e-18 * std::min(dv, dw);
        jv_k.resize(spec_total);
        jw_k.resize(spec_total);
        dh_dt.resize(total);
        new_h_grid.resize(total);
        jn_v.assign(total, 0.0);
        jn_w.assign(total, 0.0);

        ViscoelasticParams reb_params = params;
        if (params.eta_rebound_Pa_s > 0.0) {
            reb_params.eta0_Pa_s = params.eta_rebound_Pa_s;
        }
        const double reb_eta0 = (reb_params.eta0_Pa_s > 0.0) ? reb_params.eta0_Pa_s : params.eta0_Pa_s;
        double cur_eta = reb_eta0;
        double cached_inv_eta = -1.0;
        bool has_jn_nonzero = false;

        for (int sub = 0; sub < n_reb; ++sub) {
            const bool use_jn = (sub > 0 && has_jn_nonzero);
            if (use_jn) {
                fft_2d_two_real_r2c_transposed(jn_v.data(), jn_w.data(), jv_k.data(), jw_k.data(), Nv, Nw);
            }
            const double inv_eta = 1.0 / std::max(1.0e-30, cur_eta);

            if (sub == 0 || std::abs(inv_eta - cached_inv_eta) > 1.0e-5 * std::max(1.0, cached_inv_eta)) {
                for (int mr = 0; mr < q_nv; ++mr) {
                    const size_t pr_off = static_cast<size_t>(mr) * static_cast<size_t>(q_nw);
                    for (int nr = 0; nr < q_nw; ++nr) {
                        if (mr == 0 && nr == 0) continue;
                        const size_t oid = pr_off + static_cast<size_t>(nr);
                        prop_quad[oid] = compute_jeffreys_prop_2x2(omega_unit_grid[oid] * inv_eta, wm_grid[oid], lam1, b, dt_sub);
                    }
                }
                cached_inv_eta = inv_eta;
            }

            for (int n = 0; n < Nw_h; ++n) {
                const double kw = kw_arr[static_cast<size_t>(n)];
                const size_t n_off = static_cast<size_t>(n) * static_cast<size_t>(Nv);
                for (int m = 0; m < Nv; ++m) {
                    if (m == 0 && n == 0) continue;
                    const int mr = (m <= Nv / 2) ? m : (Nv - m);
                    const size_t id = n_off + static_cast<size_t>(m);
                    const size_t pr_id = static_cast<size_t>(mr) * static_cast<size_t>(q_nw) + static_cast<size_t>(n);

                    const double hr = h_k[id].real();
                    const double hi = h_k[id].imag();
                    const double qr = modal_memory_q[id].real();
                    const double qi = modal_memory_q[id].imag();

                    double f1r = 0.0;
                    double f1i = 0.0;
                    if (use_jn) {
                        const double kv = kv_arr[static_cast<size_t>(m)];
                        const std::complex<double> jvc = jv_k[id];
                        const std::complex<double> jwc = jw_k[id];
                        const double div_r = jvc.real() * kv + jwc.real() * kw;
                        const double div_i = jvc.imag() * kv + jwc.imag() * kw;
                        f1r = div_i;
                        f1i = -div_r;
                    }

                    const JeffreysProp2x2& P = prop_quad[pr_id];
                    h_k[id] = std::complex<double>(
                        hr * P.E11 + qr * P.E12 + f1r * P.P11,
                        hi * P.E11 + qi * P.E12 + f1i * P.P11
                    );
                    modal_memory_q[id] = std::complex<double>(
                        hr * P.E21 + qr * P.E22 + f1r * P.P21,
                        hi * P.E21 + qi * P.E22 + f1i * P.P21
                    );
                }
            }
            fft_2d_c2r_from_transposed(h_k.data(), new_h_grid.data(), Nv, Nw);
            for (size_t idx = 0; idx < total; ++idx) {
                const double new_h = new_h_grid[idx];
                dh_dt[idx] = (new_h - heights[idx]) * inv_dt_sub;
                heights[idx] = new_h;
            }
            StressStepSummary ss = update_realspace_stress_cells(dh_dt, dt_sub, reb_params, jn_v, jn_w, tel);
            has_jn_nonzero = (ss.max_jn_abs * dt_sub > jn_skip_thr);
            if (tel.eta_eff_mean_Pa_s > 0.0) cur_eta = tel.eta_eff_mean_Pa_s;

            // Exact linear early-exit: when stress feedback J_N and Weissenberg numbers are negligible
            // and eta_eff has converged to eta0, collapse remaining substeps into 1 exact 2x2 Jeffreys step.
            const double dt_rem = static_cast<double>(n_reb - 1 - sub) * dt_sub;
            if (sub + 1 < n_reb &&
                ss.max_jn_abs * dt_rem <= 1.0e-8 * std::min(dv, dw) &&
                ss.max_wi_step < 1.0e-3 &&
                ss.max_wi_ext_step < 1.0e-3 &&
                std::abs(cur_eta - reb_eta0) <= 1.0e-6 * std::max(1.0e-30, reb_eta0)) {
                const double inv_eta_lin = 1.0 / std::max(1.0e-30, cur_eta);
                for (int mr = 0; mr < q_nv; ++mr) {
                    const size_t pr_off = static_cast<size_t>(mr) * static_cast<size_t>(q_nw);
                    for (int nr = 0; nr < q_nw; ++nr) {
                        if (mr == 0 && nr == 0) continue;
                        const size_t oid = pr_off + static_cast<size_t>(nr);
                        prop_quad[oid] = compute_jeffreys_prop_2x2(omega_unit_grid[oid] * inv_eta_lin, wm_grid[oid], lam1, b, dt_rem);
                    }
                }
                for (int n = 0; n < Nw_h; ++n) {
                    const size_t n_off = static_cast<size_t>(n) * static_cast<size_t>(Nv);
                    for (int m = 0; m < Nv; ++m) {
                        if (m == 0 && n == 0) continue;
                        const int mr = (m <= Nv / 2) ? m : (Nv - m);
                        const size_t id = n_off + static_cast<size_t>(m);
                        const double hr = h_k[id].real();
                        const double hi = h_k[id].imag();
                        const double qr = modal_memory_q[id].real();
                        const double qi = modal_memory_q[id].imag();
                        const JeffreysProp2x2& P = prop_quad[static_cast<size_t>(mr) * static_cast<size_t>(q_nw) + static_cast<size_t>(n)];
                        h_k[id] = std::complex<double>(hr * P.E11 + qr * P.E12, hi * P.E11 + qi * P.E12);
                        modal_memory_q[id] = std::complex<double>(hr * P.E21 + qr * P.E22, hi * P.E21 + qi * P.E22);
                    }
                }
                fft_2d_c2r_from_transposed(h_k.data(), heights.data(), Nv, Nw);
                const double dec_rem = (lam1 > 1.0e-18) ? ((dt_rem / lam1 > 70.0) ? 0.0 : std::exp(-dt_rem / lam1)) : 0.0;
                for (size_t idx = 0; idx < total; ++idx) {
                    tau11_Pa[idx] *= dec_rem;
                    tau22_Pa[idx] *= dec_rem;
                    tau33_Pa[idx] *= dec_rem;
                    tau12_Pa[idx] *= dec_rem;
                }
                tel.tau_rms_GPa *= dec_rem;
                tel.N1_rms_GPa *= dec_rem;
                tel.N2_rms_GPa *= dec_rem;
                break;
            }
        }
    }

    double rq_after_rebound = compute_mass_rms_roughness_A();
    tel.elastic_rebound_A = std::abs(rq_before_rebound - rq_after_rebound);

    // Stage II-B: Unconditionally stable long-time exact 2-eigenvalue Jeffreys propagator over dt_long
    const bool has_es_or_gb = (poly_topo != nullptr && gb_groove_slope > 1.0e-9) || (es_strength > 1.0e-9 && D_s > 1.0e-18);
    if (dt_long > 1.0e-22) {
        if (use_visc) {
            if (!h_k_ready) {
                h_k.resize(spec_total);
                fft_2d_r2c_transposed(heights.data(), h_k.data(), Nv, Nw);
            }
            const double inv_eta0 = 1.0 / std::max(1.0e-30, params.eta0_Pa_s);
            for (int mr = 0; mr < q_nv; ++mr) {
                const size_t pr_off = static_cast<size_t>(mr) * static_cast<size_t>(q_nw);
                for (int nr = 0; nr < q_nw; ++nr) {
                    if (mr == 0 && nr == 0) continue;
                    const size_t oid = pr_off + static_cast<size_t>(nr);
                    const double w0 = omega_unit_grid[oid] * inv_eta0;
                    const double wm = has_es_or_gb ? 0.0 : wm_grid[oid];
                    prop_quad[oid] = compute_jeffreys_prop_2x2(w0, wm, lam1, b, dt_long);
                }
            }
            for (int n = 0; n < Nw_h; ++n) {
                const size_t n_off = static_cast<size_t>(n) * static_cast<size_t>(Nv);
                for (int m = 0; m < Nv; ++m) {
                    if (m == 0 && n == 0) continue;
                    const int mr = (m <= Nv / 2) ? m : (Nv - m);
                    const size_t id = n_off + static_cast<size_t>(m);
                    const double hr = h_k[id].real();
                    const double hi = h_k[id].imag();
                    const double qr = modal_memory_q[id].real();
                    const double qi = modal_memory_q[id].imag();
                    const JeffreysProp2x2& P = prop_quad[static_cast<size_t>(mr) * static_cast<size_t>(q_nw) + static_cast<size_t>(n)];
                    h_k[id] = std::complex<double>(hr * P.E11 + qr * P.E12, hi * P.E11 + qi * P.E12);
                    modal_memory_q[id] = std::complex<double>(hr * P.E21 + qr * P.E22, hi * P.E21 + qi * P.E22);
                }
            }
            fft_2d_c2r_from_transposed(h_k.data(), heights.data(), Nv, Nw);

            double dec_stress = (dt_long / lam1 > 70.0) ? 0.0 : std::exp(-dt_long / lam1);
            for (size_t idx = 0; idx < total; ++idx) {
                tau11_Pa[idx] *= dec_stress;
                tau22_Pa[idx] *= dec_stress;
                tau33_Pa[idx] *= dec_stress;
                tau12_Pa[idx] *= dec_stress;
            }
            tel.tau_rms_GPa *= dec_stress;
            tel.N1_rms_GPa *= dec_stress;
            tel.N2_rms_GPa *= dec_stress;
        }

        // Apply optional ES / GB grooving terms (passing am_thickness = 0 so viscous flow is not double-counted)
        if ((poly_topo != nullptr && gb_groove_slope > 1.0e-9) || (es_strength > 1.0e-9 && D_s > 1.0e-18)) {
            apply_mullins_relaxation(
                dt_long,
                T_K,
                props,
                atomic_vol_A3,
                qs_ecoh_ratio,
                custom_qs_eV,
                poly_topo,
                gb_groove_slope,
                es_strength,
                es_barrier_eV,
                es_slope_sat,
                0.0,
                -1.0
            );
        } else if (!use_visc && B_s * dt_long > 1.0e-18) {
            apply_spectral_filter(0.0, B_s * dt_long);
        }
    }

    last_ve_telemetry = tel;
    if (out_telemetry) *out_telemetry = tel;
    return B_s;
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
    const int Nw_h = Nw / 2 + 1;
    const size_t spec_total = static_cast<size_t>(Nv) * static_cast<size_t>(Nw_h);
    const double two_pi_Lv = 2.0 * M_PI / Lv;
    const double two_pi_Lw = 2.0 * M_PI / Lw;

    // Precompute equilibrium Mullins GB thermal groove Fourier modes h_gb_eq_k = 2 * FT(m_gb * delta_gb) / k^2
    std::vector<std::complex<double>> h_gb_eq;
    if (use_gb_groove) {
        std::vector<double> src_grid(total, 0.0);
        h_gb_eq.assign(spec_total, std::complex<double>(0.0, 0.0));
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
                double h_loc = get_cell_mass_height(iv, iw);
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
                src_grid[static_cast<size_t>(iv) * Nw + iw] = val;
                sum_src += val;
            }
        }
        double mean_src = sum_src / static_cast<double>(total);
        for (size_t idx = 0; idx < total; ++idx) {
            src_grid[idx] -= mean_src;
        }
        fft_2d_r2c(src_grid.data(), h_gb_eq.data(), Nv, Nw);
        h_gb_eq[0] = std::complex<double>(0.0, 0.0);
        // Screened capillary wavenumber prevents logarithmic pit singularity on shrinking small grains
        double ell_scr = std::max(25.0, 0.45 * std::min(Lv, Lw));
        double k_scr2 = 1.0 / (ell_scr * ell_scr);
        for (int m = 0; m < Nv; ++m) {
            int km = (m <= Nv / 2) ? m : (m - Nv);
            double kv = static_cast<double>(km) * two_pi_Lv;
            size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw_h);
            for (int n = 0; n < Nw_h; ++n) {
                if (m == 0 && n == 0) continue;
                double kw = static_cast<double>(n) * two_pi_Lw;
                double k2 = kv * kv + kw * kw;
                h_gb_eq[off + static_cast<size_t>(n)] *= (2.0 / std::max(1e-12, k2 + k_scr2));
            }
        }
    }

    if (!use_es) {
        std::vector<std::complex<double>> buf(spec_total);
        fft_2d_r2c(heights.data(), buf.data(), Nv, Nw);
        for (int m = 0; m < Nv; ++m) {
            int km = (m <= Nv / 2) ? m : (m - Nv);
            double kv = static_cast<double>(km) * two_pi_Lv;
            size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw_h);
            for (int n = 0; n < Nw_h; ++n) {
                if (m == 0 && n == 0) continue;
                double kw = static_cast<double>(n) * two_pi_Lw;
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
        fft_2d_c2r(buf.data(), heights.data(), Nv, Nw);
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

    std::vector<std::complex<double>> buf(spec_total);
    std::vector<std::complex<double>> jv_buf(spec_total);
    std::vector<std::complex<double>> jw_buf(spec_total);
    std::vector<double> gv_grid(total, 0.0);
    std::vector<double> gw_grid(total, 0.0);

    for (int sub = 0; sub < n_sub; ++sub) {
        // 1. Evaluate periodic gradients and saturated ES current J = nu_es / (1 + |grad h|^2 / s0^2) * grad h
        for (int iv = 0; iv < Nv; ++iv) {
            for (int iw = 0; iw < Nw; ++iw) {
                double gv = 0.0, gw = 0.0;
                cell_mass_gradient(iv, iw, gv, gw);
                double g2 = gv * gv + gw * gw;
                double mob = nu_es / (1.0 + g2 * inv_s0_2);
                size_t id = static_cast<size_t>(iv) * Nw + iw;
                gv_grid[id] = mob * gv;
                gw_grid[id] = mob * gw;
            }
        }
        fft_2d_r2c(heights.data(), buf.data(), Nv, Nw);
        fft_2d_r2c(gv_grid.data(), jv_buf.data(), Nv, Nw);
        fft_2d_r2c(gw_grid.data(), jw_buf.data(), Nv, Nw);

        for (int m = 0; m < Nv; ++m) {
            int km = (m <= Nv / 2) ? m : (m - Nv);
            double kv = (m == Nv / 2) ? 0.0 : (static_cast<double>(km) * two_pi_Lv);
            double kv_phys = static_cast<double>(km) * two_pi_Lv;
            size_t off = static_cast<size_t>(m) * static_cast<size_t>(Nw_h);
            for (int n = 0; n < Nw_h; ++n) {
                if (m == 0 && n == 0) continue; // Exact k=0 volume invariance
                double kw = (n == Nw / 2) ? 0.0 : (static_cast<double>(n) * two_pi_Lw);
                double kw_phys = static_cast<double>(n) * two_pi_Lw;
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

        fft_2d_c2r(buf.data(), heights.data(), Nv, Nw);
    }
    return B_s;
}

double SurfaceHeightField::get_min_height_A() const {
    if (heights.empty()) return 0.0;
    const bool has_el = (elastic_dome_heights.size() == heights.size());
    double hmin = std::numeric_limits<double>::max();
    for (size_t idx = 0; idx < heights.size(); ++idx) {
        double h = heights[idx] + (has_el ? elastic_dome_heights[idx] : 0.0);
        if (h < hmin) hmin = h;
    }
    return hmin;
}

double SurfaceHeightField::get_max_height_A() const {
    if (heights.empty()) return 0.0;
    const bool has_el = (elastic_dome_heights.size() == heights.size());
    double hmax = std::numeric_limits<double>::lowest();
    for (size_t idx = 0; idx < heights.size(); ++idx) {
        double h = heights[idx] + (has_el ? elastic_dome_heights[idx] : 0.0);
        if (h > hmax) hmax = h;
    }
    return hmax;
}

double SurfaceHeightField::get_mean_height_A() const {
    if (heights.empty()) return 0.0;
    const bool has_el = (elastic_dome_heights.size() == heights.size());
    double sum = 0.0;
    for (size_t idx = 0; idx < heights.size(); ++idx) {
        sum += heights[idx] + (has_el ? elastic_dome_heights[idx] : 0.0);
    }
    return sum / static_cast<double>(heights.size());
}

double SurfaceHeightField::compute_mass_rms_roughness_A() const {
    if (heights.empty()) return 0.0;
    const double* h_ptr = heights.data();
    const size_t n = heights.size();
    double sum = 0.0;
    for (size_t idx = 0; idx < n; ++idx) {
        sum += h_ptr[idx];
    }
    const double mean = sum / static_cast<double>(n);
    double var_sum = 0.0;
    for (size_t idx = 0; idx < n; ++idx) {
        const double dh = h_ptr[idx] - mean;
        var_sum += dh * dh;
    }
    return std::sqrt(var_sum / static_cast<double>(n));
}

double SurfaceHeightField::compute_rms_roughness_A() const {
    if (heights.empty()) return 0.0;
    const double* h_ptr = heights.data();
    const bool has_el = (elastic_dome_heights.size() == heights.size());
    const double* e_ptr = has_el ? elastic_dome_heights.data() : nullptr;
    const size_t n = heights.size();
    double sum = 0.0;
    for (size_t idx = 0; idx < n; ++idx) {
        sum += h_ptr[idx] + (has_el ? e_ptr[idx] : 0.0);
    }
    const double mean = sum / static_cast<double>(n);
    double var_sum = 0.0;
    for (size_t idx = 0; idx < n; ++idx) {
        const double dh = (h_ptr[idx] + (has_el ? e_ptr[idx] : 0.0)) - mean;
        var_sum += dh * dh;
    }
    return std::sqrt(var_sum / static_cast<double>(n));
}

SurfaceStatistics SurfaceHeightField::compute_statistics() const {
    SurfaceStatistics st;
    if (heights.empty()) return st;

    const double* h_ptr = heights.data();
    const bool has_el = (elastic_dome_heights.size() == heights.size());
    const double* e_ptr = has_el ? elastic_dome_heights.data() : nullptr;
    const size_t n = heights.size();
    double sum = 0.0;
    double hmin = std::numeric_limits<double>::max();
    double hmax = std::numeric_limits<double>::lowest();
    for (size_t idx = 0; idx < n; ++idx) {
        const double h = h_ptr[idx] + (has_el ? e_ptr[idx] : 0.0);
        sum += h;
        if (h < hmin) hmin = h;
        if (h > hmax) hmax = h;
    }
    const double mean = sum / static_cast<double>(n);

    const double inv_2dv = 0.5 / dv;
    const double inv_2dw = 0.5 / dw;
    double var_sum = 0.0;
    double max_sl_sq = 0.0;
    for (int iv = 0; iv < Nv; ++iv) {
        const int ip = (iv + 1 == Nv) ? 0 : (iv + 1);
        const int im = (iv == 0) ? (Nv - 1) : (iv - 1);
        const size_t row_off = static_cast<size_t>(iv) * static_cast<size_t>(Nw);
        const size_t ip_off = static_cast<size_t>(ip) * static_cast<size_t>(Nw);
        const size_t im_off = static_cast<size_t>(im) * static_cast<size_t>(Nw);
        for (int iw = 0; iw < Nw; ++iw) {
            const int jp = (iw + 1 == Nw) ? 0 : (iw + 1);
            const int jm = (iw == 0) ? (Nw - 1) : (iw - 1);
            const size_t c_idx = row_off + static_cast<size_t>(iw);
            const size_t p_v = ip_off + static_cast<size_t>(iw);
            const size_t m_v = im_off + static_cast<size_t>(iw);
            const size_t p_w = row_off + static_cast<size_t>(jp);
            const size_t m_w = row_off + static_cast<size_t>(jm);
            const double h = h_ptr[c_idx] + (has_el ? e_ptr[c_idx] : 0.0);
            const double dh = h - mean;
            var_sum += dh * dh;
            const double h_vp = h_ptr[p_v] + (has_el ? e_ptr[p_v] : 0.0);
            const double h_vm = h_ptr[m_v] + (has_el ? e_ptr[m_v] : 0.0);
            const double h_wp = h_ptr[p_w] + (has_el ? e_ptr[p_w] : 0.0);
            const double h_wm = h_ptr[m_w] + (has_el ? e_ptr[m_w] : 0.0);
            const double gv = (h_vp - h_vm) * inv_2dv;
            const double gw = (h_wp - h_wm) * inv_2dw;
            const double sl_sq = gv * gv + gw * gw;
            if (sl_sq > max_sl_sq) max_sl_sq = sl_sq;
        }
    }

    st.mean_height_A = mean;
    st.rms_roughness_Rq_A = std::sqrt(var_sum / static_cast<double>(n));
    st.min_height_A = hmin;
    st.max_height_A = hmax;
    st.peak_valley_Rz_A = hmax - hmin;
    st.max_slope = std::sqrt(max_sl_sq);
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
