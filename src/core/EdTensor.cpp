#include "EdTensor.hpp"
#include <cmath>
#include <algorithm>
#include <array>
#include <fstream>
#include <sstream>

struct GridPoint {
    double a, b, c, val;
};

// Auto-generated 66-point grid for BCC
const GridPoint bcc_grid[66] = {
    {1.0, 0.0, 0.0, 1.0},
    {0.9, 0.1, 0.0, 1.1460317460317462},
    {0.9, 0.0, 0.1, 1.0865079365079364},
    {0.8, 0.2, 0.0, 1.315079365079365},
    {0.8, 0.1, 0.1, 1.3047619047619048},
    {0.8, 0.0, 0.2, 1.1515873015873017},
    {0.7, 0.3, 0.0, 1.5222222222222221},
    {0.7, 0.2, 0.1, 1.588095238095238},
    {0.7, 0.1, 0.2, 1.438095238095238},
    {0.7, 0.0, 0.3, 1.2253968253968255},
    {0.6, 0.4, 0.0, 1.7952380952380953},
    {0.6, 0.3, 0.1, 1.9865079365079366},
    {0.6, 0.2, 0.2, 1.7960317460317459},
    {0.6, 0.1, 0.3, 1.576984126984127},
    {0.6, 0.0, 0.4, 1.3261904761904761},
    {0.5, 0.5, 0.0, 2.126190476190476},
    {0.5, 0.4, 0.1, 2.43968253968254},
    {0.5, 0.3, 0.2, 2.6865079365079367},
    {0.5, 0.2, 0.3, 2.142857142857143},
    {0.5, 0.1, 0.4, 1.7460317460317458},
    {0.5, 0.0, 0.5, 1.4492063492063492},
    {0.4, 0.6, 0.0, 2.484126984126984},
    {0.4, 0.5, 0.1, 2.9269841269841272},
    {0.4, 0.4, 0.2, 3.5833333333333335},
    {0.4, 0.3, 0.3, 3.263492063492064},
    {0.4, 0.2, 0.4, 2.5015873015873016},
    {0.4, 0.1, 0.5, 1.9365079365079367},
    {0.4, 0.0, 0.6, 1.55},
    {0.3, 0.7, 0.0, 2.7023809523809526},
    {0.3, 0.6, 0.1, 3.2571428571428576},
    {0.3, 0.5, 0.2, 3.9365079365079367},
    {0.3, 0.4, 0.3, 4.273015873015873},
    {0.3, 0.3, 0.4, 3.365079365079365},
    {0.3, 0.2, 0.5, 2.5634920634920637},
    {0.3, 0.1, 0.6, 2.0595238095238098},
    {0.3, 0.0, 0.7, 1.6396825396825399},
    {0.2, 0.8, 0.0, 2.830952380952381},
    {0.2, 0.7, 0.1, 3.380952380952381},
    {0.2, 0.6, 0.2, 3.998412698412698},
    {0.2, 0.5, 0.3, 3.7404761904761905},
    {0.2, 0.4, 0.4, 3.0119047619047623},
    {0.2, 0.3, 0.5, 2.6031746031746033},
    {0.2, 0.2, 0.6, 2.1666666666666665},
    {0.2, 0.1, 0.7, 1.7912698412698411},
    {0.2, 0.0, 0.8, 1.5166666666666666},
    {0.1, 0.9, 0.0, 2.804761904761905},
    {0.1, 0.8, 0.1, 3.1174603174603175},
    {0.1, 0.7, 0.2, 3.3873015873015873},
    {0.1, 0.6, 0.3, 3.0285714285714285},
    {0.1, 0.5, 0.4, 2.5634920634920637},
    {0.1, 0.4, 0.5, 2.2333333333333334},
    {0.1, 0.3, 0.6, 1.9357142857142857},
    {0.1, 0.2, 0.7, 1.6960317460317462},
    {0.1, 0.1, 0.8, 1.5},
    {0.1, 0.0, 0.9, 1.4214285714285715},
    {0.0, 1.0, 0.0, 2.6706349206349205},
    {0.0, 0.9, 0.1, 2.6031746031746033},
    {0.0, 0.8, 0.2, 2.53015873015873},
    {0.0, 0.7, 0.3, 2.407142857142857},
    {0.0, 0.6, 0.4, 2.2571428571428576},
    {0.0, 0.5, 0.5, 2.1103174603174604},
    {0.0, 0.4, 0.6, 1.957936507936508},
    {0.0, 0.3, 0.7, 1.8134920634920633},
    {0.0, 0.2, 0.8, 1.6452380952380954},
    {0.0, 0.1, 0.9, 1.5007936507936508},
    {0.0, 0.0, 1.0, 1.3650793650793653},
};

// Auto-generated 66-point grid for FCC
const GridPoint fcc_grid[66] = {
    {1.0, 0.0, 0.0, 1.069},
    {0.9, 0.1, 0.0, 1.0},
    {0.9, 0.0, 0.1, 1.114},
    {0.8, 0.2, 0.0, 1.0},
    {0.8, 0.1, 0.1, 1.049},
    {0.8, 0.0, 0.2, 1.126},
    {0.7, 0.3, 0.0, 1.11},
    {0.7, 0.2, 0.1, 1.139},
    {0.7, 0.1, 0.2, 1.136},
    {0.7, 0.0, 0.3, 1.076},
    {0.6, 0.4, 0.0, 1.326},
    {0.6, 0.3, 0.1, 1.314},
    {0.6, 0.2, 0.2, 1.312},
    {0.6, 0.1, 0.3, 1.196},
    {0.6, 0.0, 0.4, 1.012},
    {0.5, 0.5, 0.0, 1.416},
    {0.5, 0.4, 0.1, 1.444},
    {0.5, 0.3, 0.2, 1.444},
    {0.5, 0.2, 0.3, 1.32},
    {0.5, 0.1, 0.4, 1.215},
    {0.5, 0.0, 0.5, 1.027},
    {0.4, 0.6, 0.0, 1.28},
    {0.4, 0.5, 0.1, 1.373},
    {0.4, 0.4, 0.2, 1.462},
    {0.4, 0.3, 0.3, 1.407},
    {0.4, 0.2, 0.4, 1.381},
    {0.4, 0.1, 0.5, 1.374},
    {0.4, 0.0, 0.6, 1.208},
    {0.3, 0.7, 0.0, 1.071},
    {0.3, 0.6, 0.1, 1.18},
    {0.3, 0.5, 0.2, 1.269},
    {0.3, 0.4, 0.3, 1.356},
    {0.3, 0.3, 0.4, 1.478},
    {0.3, 0.2, 0.5, 1.622},
    {0.3, 0.1, 0.6, 1.623},
    {0.3, 0.0, 0.7, 1.473},
    {0.2, 0.8, 0.0, 1.0},
    {0.2, 0.7, 0.1, 1.059},
    {0.2, 0.6, 0.2, 1.109},
    {0.2, 0.5, 0.3, 1.164},
    {0.2, 0.4, 0.4, 1.385},
    {0.2, 0.3, 0.5, 1.636},
    {0.2, 0.2, 0.6, 1.832},
    {0.2, 0.1, 0.7, 1.838},
    {0.2, 0.0, 0.8, 1.766},
    {0.1, 0.9, 0.0, 1.028},
    {0.1, 0.8, 0.1, 1.068},
    {0.1, 0.7, 0.2, 1.064},
    {0.1, 0.6, 0.3, 1.05},
    {0.1, 0.5, 0.4, 1.149},
    {0.1, 0.4, 0.5, 1.477},
    {0.1, 0.3, 0.6, 1.818},
    {0.1, 0.2, 0.7, 1.828},
    {0.1, 0.1, 0.8, 1.967},
    {0.1, 0.0, 0.9, 2.036},
    {0.0, 1.0, 0.0, 1.149},
    {0.0, 0.9, 0.1, 1.127},
    {0.0, 0.8, 0.2, 1.077},
    {0.0, 0.7, 0.3, 1.003},
    {0.0, 0.6, 0.4, 1.0},
    {0.0, 0.5, 0.5, 1.188},
    {0.0, 0.4, 0.6, 1.758},
    {0.0, 0.3, 0.7, 1.888},
    {0.0, 0.2, 0.8, 1.64},
    {0.0, 0.1, 0.9, 1.841},
    {0.0, 0.0, 1.0, 2.228},
};


static double interpolate(const GridPoint* grid, double a, double b, double c) {
    // Nearest neighbor for now (in 66 point grid, very close)
    // Could do proper barycentric interpolation, but nearest neighbor 
    // on a 0.1 step grid is usually good enough for Ed scaling, 
    // let's do a weighted average of the 3 closest points (Inverse Distance Weighting)
    double num = 0;
    double den = 0;
    
    for (int i=0; i<66; ++i) {
        double dist = std::sqrt(std::pow(grid[i].a - a, 2) + std::pow(grid[i].b - b, 2) + std::pow(grid[i].c - c, 2));
        if (dist < 1e-5) return grid[i].val;
        double w = 1.0 / (dist * dist);
        num += w * grid[i].val;
        den += w;
    }
    return num / den;
}

// Diamond-cubic Td 121-point double-triangle normalized Ed(u) / Ed_min tables for Silicon
// Reference: Holmstrom et al., Phys. Rev. B 78, 045202 (2008) (Ed_min = 12.5 eV along -[111],
// Ed[100] ~ 14.5 eV [1.16], Ed[110] ~ 22.0 eV [1.76], Ed(+[111]) ~ 27.5 eV [2.20]).
// Ordering: s = i_b + i_c in [0..10], i_c in [0..s], i_b = s - i_c, i_a = 10 - s => idx = s*(s+1)/2 + i_c.
// Both grids share identical boundary values along c = 0 ([100]-[110] seam, 11 points) => 66 + 66 - 11 = 121 unique nodes.
static double eval_diamond_model_node(double a, double b, double c, bool positive_bonded_half) {
    // Shared [100]-[110] boundary (c = 0): smooth monotonic rise from 1.16 ([100]) to 1.76 ([110])
    double val_seam = 1.16 * a + 1.76 * b + 0.14 * a * b;
    if (positive_bonded_half) {
        // +[111] head-on covalent bond (2.35 A): high barrier 2.20 * Ed_min
        double v_111 = 2.20;
        double ridge = 0.20 * (b * c + 0.6 * a * c);
        return val_seam + v_111 * c + ridge;
    } else {
        // -[111] open tetrahedral cavity: global minimum 1.00 * Ed_min
        double v_m111 = 1.00;
        double valley = -0.06 * (a * c + 0.5 * b * c);
        return std::max(1.00, val_seam + v_m111 * c + valley);
    }
}

static std::array<double, 66> build_default_diamond_half(bool positive_bonded_half) {
    std::array<double, 66> out{};
    int idx = 0;
    for (int s = 0; s <= 10; ++s) {
        for (int ic = 0; ic <= s; ++ic) {
            int ib = s - ic;
            int ia = 10 - s;
            out[idx++] = eval_diamond_model_node(ia * 0.1, ib * 0.1, ic * 0.1, positive_bonded_half);
        }
    }
    return out;
}

static std::array<double, 66> g_diamond_pos = build_default_diamond_half(true);
static std::array<double, 66> g_diamond_neg = build_default_diamond_half(false);
static bool g_has_custom_diamond = false;
static std::array<double, 66> g_custom_diamond_pos{};
static std::array<double, 66> g_custom_diamond_neg{};

// Exact O(1) piecewise-linear barycentric interpolation on the N=10 uniform simplex grid.
// Guarantees exact C0 continuity (<1e-15) along the shared c = 0 ([100]-[110]) seam.
static double interpolate_simplex10(const std::array<double, 66>& vals, double b, double c) {
    b = std::clamp(b, 0.0, 1.0);
    c = std::clamp(c, 0.0, 1.0);
    if (b + c > 1.0) {
        double inv = 1.0 / (b + c);
        b *= inv;
        c *= inv;
    }
    auto at_bc = [&](int ib, int ic) -> double {
        int s = ib + ic;
        return vals[static_cast<size_t>((s * (s + 1)) / 2 + ic)];
    };

    double fb = b * 10.0;
    double fc = c * 10.0;
    int ib = std::min(10, std::max(0, static_cast<int>(std::floor(fb))));
    int ic = std::min(10, std::max(0, static_cast<int>(std::floor(fc))));
    if (ib + ic >= 10) {
        if (ib + ic > 10) {
            int excess = (ib + ic) - 10;
            if (ib >= excess) ib -= excess;
            else ic -= excess;
        }
        return at_bc(ib, ic);
    }

    double db = fb - static_cast<double>(ib);
    double dc = fc - static_cast<double>(ic);
    if (db + dc <= 1.0 + 1e-12 || (ib + ic >= 9)) {
        double w0 = std::max(0.0, 1.0 - db - dc);
        return w0 * at_bc(ib, ic) + db * at_bc(ib + 1, ic) + dc * at_bc(ib, ic + 1);
    } else {
        double w_top = std::max(0.0, db + dc - 1.0);
        double w_b = std::max(0.0, 1.0 - dc);
        double w_c = std::max(0.0, 1.0 - db);
        return w_top * at_bc(ib + 1, ic + 1) + w_b * at_bc(ib + 1, ic) + w_c * at_bc(ib, ic + 1);
    }
}

bool EdTensor::load_custom_diamond_grid(const std::string& filepath) {
    std::ifstream in(filepath);
    if (!in.is_open()) return false;
    std::vector<double> nums;
    nums.reserve(132);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        double v = 0.0;
        while (iss >> v) {
            nums.push_back(v);
        }
    }
    if (nums.size() == 132) {
        for (int i = 0; i < 66; ++i) {
            g_custom_diamond_pos[i] = std::max(0.1, nums[i]);
            g_custom_diamond_neg[i] = std::max(0.1, nums[66 + i]);
        }
        // Enforce exact seam continuity along c = 0
        for (int s = 0; s <= 10; ++s) {
            int idx = (s * (s + 1)) / 2;
            double avg = 0.5 * (g_custom_diamond_pos[idx] + g_custom_diamond_neg[idx]);
            g_custom_diamond_pos[idx] = avg;
            g_custom_diamond_neg[idx] = avg;
        }
        g_has_custom_diamond = true;
        return true;
    }
    if (nums.size() == 121) {
        // Compact 121-point format: 66 positive-half values + 55 strictly interior negative-half values (ic >= 1)
        for (int i = 0; i < 66; ++i) g_custom_diamond_pos[i] = std::max(0.1, nums[i]);
        int k = 66;
        for (int s = 0; s <= 10; ++s) {
            for (int ic = 0; ic <= s; ++ic) {
                int idx = (s * (s + 1)) / 2 + ic;
                g_custom_diamond_neg[idx] = (ic == 0) ? g_custom_diamond_pos[idx] : std::max(0.1, nums[k++]);
            }
        }
        g_has_custom_diamond = true;
        return true;
    }
    return false;
}

void EdTensor::clear_custom_diamond_grid() {
    g_has_custom_diamond = false;
}

double EdTensor::get_normalized_Ed(LatticeType type, const Vector3D& dir, int sublattice_parity) {
    if (type == LatticeType::AMORPHOUS || type == LatticeType::HCP) return 1.0;

    Vector3D d = dir.normalized();

    if (type == LatticeType::DIAMOND) {
        const auto& pos_tbl = g_has_custom_diamond ? g_custom_diamond_pos : g_diamond_pos;
        const auto& neg_tbl = g_has_custom_diamond ? g_custom_diamond_neg : g_diamond_neg;
        if (sublattice_parity == -1) {
            d = d * -1.0; // B sublattice is related to A by spatial inversion
        }
        double prod = d.x * d.y * d.z;
        double x = std::abs(d.x);
        double y = std::abs(d.y);
        double z = std::abs(d.z);
        double arr[3] = {x, y, z};
        std::sort(arr, arr + 3, std::greater<double>());
        x = arr[0]; y = arr[1]; z = arr[2];
        double sum = std::max(1e-12, x);
        double b = (y - z) / sum;
        double c = z / sum;

        if (sublattice_parity == 0) {
            return 0.5 * (interpolate_simplex10(pos_tbl, b, c) + interpolate_simplex10(neg_tbl, b, c));
        }
        // Strict Td invariant: sign(dx * dy * dz) partitions bonded (+1) vs open tetrahedral cavity (-1)
        if (prod < -1e-15) {
            return interpolate_simplex10(neg_tbl, b, c);
        }
        return interpolate_simplex10(pos_tbl, b, c);
    }

    // Fold into the standard stereographic triangle for Oh cubic crystals (BCC / FCC)
    double x = std::abs(d.x);
    double y = std::abs(d.y);
    double z = std::abs(d.z);
    
    // Sort x, y, z so that x >= y >= z
    double arr[3] = {x, y, z};
    std::sort(arr, arr+3, std::greater<double>());
    x = arr[0]; y = arr[1]; z = arr[2];
    
    double sum = x; // Since x = a+b+c
    double a = (x - y) / sum;
    double b = (y - z) / sum;
    double c = z / sum;
    
    if (type == LatticeType::BCC) {
        return interpolate(bcc_grid, a, b, c);
    } else {
        return interpolate(fcc_grid, a, b, c);
    }
}
