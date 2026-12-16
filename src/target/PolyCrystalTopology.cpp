#include "PolyCrystalTopology.hpp"
#include "PersistentDefectRegistry.hpp"
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

std::vector<Matrix3x3> PolyCrystalTopology::cubic_symmetry_matrices;

void PolyCrystalTopology::init_cubic_symmetry() {
    if (!cubic_symmetry_matrices.empty()) return;
    cubic_symmetry_matrices.reserve(24);

    int signs[8][3] = {
        { 1,  1,  1}, { 1, -1, -1}, {-1,  1, -1}, {-1, -1,  1},
        {-1, -1, -1}, {-1,  1,  1}, { 1, -1,  1}, { 1,  1, -1}
    };

    int perms[6][3] = {
        {0, 1, 2}, {1, 2, 0}, {2, 0, 1},
        {0, 2, 1}, {2, 1, 0}, {1, 0, 2}
    };

    for (int p = 0; p < 6; ++p) {
        for (int s = 0; s < 8; ++s) {
            Matrix3x3 m;
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) {
                    m.m[r][c] = 0.0;
                }
            }
            m.m[0][perms[p][0]] = static_cast<double>(signs[s][0]);
            m.m[1][perms[p][1]] = static_cast<double>(signs[s][1]);
            m.m[2][perms[p][2]] = static_cast<double>(signs[s][2]);

            double det = m.m[0][0] * (m.m[1][1] * m.m[2][2] - m.m[1][2] * m.m[2][1])
                       - m.m[0][1] * (m.m[1][0] * m.m[2][2] - m.m[1][2] * m.m[2][0])
                       + m.m[0][2] * (m.m[1][0] * m.m[2][1] - m.m[1][1] * m.m[2][0]);

            if (std::abs(det - 1.0) < 1e-5) {
                bool exists = false;
                for (const auto& existing : cubic_symmetry_matrices) {
                    double diff = 0.0;
                    for (int r = 0; r < 3; ++r) {
                        for (int c = 0; c < 3; ++c) {
                            diff += std::abs(existing.m[r][c] - m.m[r][c]);
                        }
                    }
                    if (diff < 1e-4) {
                        exists = true;
                        break;
                    }
                }
                if (!exists) {
                    cubic_symmetry_matrices.push_back(m);
                }
            }
        }
    }
}

Matrix3x3 PolyCrystalTopology::euler_to_matrix(double phi1_deg, double Phi_deg, double phi2_deg) {
    double rad = M_PI / 180.0;
    double phi1 = phi1_deg * rad;
    double Phi = Phi_deg * rad;
    double phi2 = phi2_deg * rad;

    double c1 = std::cos(phi1), s1 = std::sin(phi1);
    double C  = std::cos(Phi),  S  = std::sin(Phi);
    double c2 = std::cos(phi2), s2 = std::sin(phi2);

    Matrix3x3 R_inv;
    R_inv.m[0][0] =  c1 * c2 - s1 * s2 * C;
    R_inv.m[0][1] =  s1 * c2 + c1 * s2 * C;
    R_inv.m[0][2] =  s2 * S;

    R_inv.m[1][0] = -c1 * s2 - s1 * c2 * C;
    R_inv.m[1][1] = -s1 * s2 + c1 * c2 * C;
    R_inv.m[1][2] =  c2 * S;

    R_inv.m[2][0] =  s1 * S;
    R_inv.m[2][1] = -c1 * S;
    R_inv.m[2][2] =  C;

    return R_inv;
}

double PolyCrystalTopology::get_misorientation_deg(int g1, int g2) const {
    if (g1 == g2 || g1 < 0 || g2 < 0 || g1 >= static_cast<int>(seeds.size()) || g2 >= static_cast<int>(seeds.size())) {
        return 0.0;
    }
    init_cubic_symmetry();

    const auto& R1_inv = seeds[g1].R_g_inv;
    const auto& R2 = seeds[g2].R_g;

    double max_tr = -3.0;
    Matrix3x3 R12 = R1_inv * R2;
    for (const auto& O : cubic_symmetry_matrices) {
        Matrix3x3 M = R12 * O;
        double tr = M.trace();
        if (tr > max_tr) max_tr = tr;
    }

    double cos_val = std::clamp((max_tr - 1.0) * 0.5, -1.0, 1.0);
    return std::acos(cos_val) * (180.0 / M_PI);
}

double PolyCrystalTopology::get_mean_grain_diameter_A() const {
    if (seeds.empty()) return 0.0;
    double sum_dg = 0.0;
    int active_cnt = 0;
    for (const auto& s : seeds) {
        if (s.is_active) {
            sum_dg += s.d_g;
            active_cnt++;
        }
    }
    return (active_cnt > 0) ? (sum_dg / active_cnt) : 0.0;
}

bool PolyCrystalTopology::load_from_files(
    const std::string& seed_file, 
    const std::string& euler_file, 
    double voxel_size_A, 
    double gb_thickness_A,
    double patch_size_A,
    double scale_factor,
    double target_grain_size_A,
    int tile_x,
    bool shuffle_tile_orientations
) {
    this->voxel_size = voxel_size_A;
    this->gb_thickness = gb_thickness_A;
    this->patch_size = patch_size_A;

    init_cubic_symmetry();

    // 1. Parse .seed file
    std::ifstream sfile(seed_file);
    if (!sfile.is_open()) {
        std::cerr << "Error: Unable to open seed file: " << seed_file << std::endl;
        return false;
    }

    seeds.clear();
    misorientation_cache.clear();
    std::string line;
    while (std::getline(sfile, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            if (line.find("box_start:") != std::string::npos) {
                std::stringstream ss(line.substr(line.find("box_start:") + 10));
                ss >> box_start.x >> box_start.y >> box_start.z;
            } else if (line.find("box_end:") != std::string::npos) {
                std::stringstream ss(line.substr(line.find("box_end:") + 8));
                ss >> box_end.x >> box_end.y >> box_end.z;
            }
            continue;
        }

        std::stringstream ss(line);
        double x, y, z, r;
        if (ss >> x >> y >> z >> r) {
            GrainSeed s;
            s.id = static_cast<int>(seeds.size());
            s.pos = {x, y, z};
            s.initial_pos = s.pos;
            s.radius = r;
            s.initial_radius = r;
            s.weight = r * r;
            s.d_g = 2.0 * r;
            s.is_active = true;
            seeds.push_back(s);
        }
    }
    sfile.close();

    box_size = box_end - box_start;
    if (box_size.x <= 0.0 || box_size.y <= 0.0 || box_size.z <= 0.0) {
        box_size = {300.0, 300.0, 300.0};
        box_end = box_start + box_size;
    }

    // Apply homothetic scaling if requested via target_grain_size_A, scale_factor, or implied box size (< 0)
    double lambda = scale_factor;
    if (target_grain_size_A > 0.0) {
        double mean_dg_0 = get_mean_grain_diameter_A();
        if (mean_dg_0 > 1e-6) {
            lambda = target_grain_size_A / mean_dg_0;
        }
    } else if (scale_factor < 0.0 && box_size.y > 1e-6) {
        double implied_box_A = -scale_factor;
        lambda = implied_box_A / box_size.y;
    }
    if (lambda > 0.0 && std::abs(lambda - 1.0) > 1e-9) {
        box_start = box_start * lambda;
        box_end = box_end * lambda;
        box_size = box_end - box_start;
        for (auto& s : seeds) {
            s.pos = s.pos * lambda;
            s.initial_pos = s.pos;
            s.radius *= lambda;
            s.initial_radius = s.radius;
            s.weight = s.radius * s.radius;
            s.d_g = 2.0 * s.radius;
        }
    }

    // 2. Parse .euler file (supports 0-based, 1-based, unsorted, or non-sequential IDs via ascending sort + re-index)
    std::ifstream efile(euler_file);
    if (!efile.is_open()) {
        std::cerr << "Error: Unable to open euler file: " << euler_file << std::endl;
        return false;
    }

    std::map<int, Vector3D> parsed_eulers;
    while (std::getline(efile, line)) {
        size_t first_non_ws = line.find_first_not_of(" \t\r\n");
        if (first_non_ws == std::string::npos || line[first_non_ws] == '#') continue;

        std::stringstream ss(line);
        int raw_gid = 0;
        double phi1 = 0.0, Phi = 0.0, phi2 = 0.0;
        if (ss >> raw_gid >> phi1 >> Phi >> phi2) {
            parsed_eulers[raw_gid] = {phi1, Phi, phi2};
        }
    }
    efile.close();

    size_t num_assigned = 0;
    bool is_canonical_zero_based = (parsed_eulers.size() == seeds.size());
    for (const auto& [raw_gid, angles] : parsed_eulers) {
        if (num_assigned >= seeds.size()) break;
        if (raw_gid != static_cast<int>(num_assigned)) {
            is_canonical_zero_based = false;
        }
        seeds[num_assigned].euler_deg = angles;
        seeds[num_assigned].R_g_inv = euler_to_matrix(angles.x, angles.y, angles.z);
        seeds[num_assigned].R_g = seeds[num_assigned].R_g_inv.transpose();
        ++num_assigned;
    }

    if (parsed_eulers.empty()) {
        std::cerr << "[PolyCrystalTopology] Warning: .euler file '" << euler_file
                  << "' yielded 0 orientation records; seeds retain identity orientation." << std::endl;
    } else {
        if (parsed_eulers.size() > seeds.size()) {
            std::cerr << "[PolyCrystalTopology] Warning: .euler file has " << parsed_eulers.size()
                      << " records for " << seeds.size() << " seeds; trailing sorted entries ignored." << std::endl;
        } else if (parsed_eulers.size() < seeds.size()) {
            std::cerr << "[PolyCrystalTopology] Warning: .euler file has " << parsed_eulers.size()
                      << " records for " << seeds.size() << " seeds; remaining seeds retain identity orientation." << std::endl;
        }
        if (!is_canonical_zero_based) {
            int min_raw_id = parsed_eulers.begin()->first;
            int max_raw_id = parsed_eulers.rbegin()->first;
            std::cout << "[PolyCrystalTopology] Sorted and re-indexed " << num_assigned
                      << " Euler orientations (raw IDs " << min_raw_id << ".." << max_raw_id
                      << " -> grains 0.." << (num_assigned - 1) << ")." << std::endl;
        }
    }

    // 2.5 Optional independent multilayer tiling along +X depth axis
    if (tile_x > 1 && !seeds.empty()) {
        size_t base_n = seeds.size();
        int max_safe_tiles = static_cast<int>(65534u / std::max<size_t>(1, base_n));
        if (max_safe_tiles < 1) max_safe_tiles = 1;
        if (tile_x > max_safe_tiles) {
            std::cerr << "[PolyCrystalTopology] Warning: --poly-tile-x " << tile_x
                      << " would exceed 65,534 grain limit; clamping to " << max_safe_tiles << "." << std::endl;
            tile_x = max_safe_tiles;
        }
        double base_Lx = box_size.x;
        seeds.reserve(base_n * static_cast<size_t>(tile_x));
        for (int kx = 1; kx < tile_x; ++kx) {
            std::vector<size_t> perm(base_n);
            for (size_t i = 0; i < base_n; ++i) perm[i] = i;
            if (shuffle_tile_orientations && base_n > 1) {
                uint64_t rng = 0x9E3779B97F4A7C15ULL ^ (static_cast<uint64_t>(kx) * 0xBF58476D1CE4E5B9ULL);
                for (size_t i = base_n - 1; i > 0; --i) {
                    rng += 0x9E3779B97F4A7C15ULL;
                    uint64_t z = rng;
                    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
                    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
                    z ^= (z >> 31);
                    size_t j = static_cast<size_t>(z % (i + 1));
                    std::swap(perm[i], perm[j]);
                }
            }
            for (size_t i = 0; i < base_n; ++i) {
                GrainSeed copy_s = seeds[i];
                copy_s.id = static_cast<int>(seeds.size());
                copy_s.pos.x += static_cast<double>(kx) * base_Lx;
                copy_s.initial_pos = copy_s.pos;
                if (shuffle_tile_orientations) {
                    const GrainSeed& orient_src = seeds[perm[i]];
                    copy_s.euler_deg = orient_src.euler_deg;
                    copy_s.R_g = orient_src.R_g;
                    copy_s.R_g_inv = orient_src.R_g_inv;
                }
                seeds.push_back(copy_s);
            }
        }
        box_end.x = box_start.x + static_cast<double>(tile_x) * base_Lx;
        box_size.x = box_end.x - box_start.x;
    }

    // 3. Virtual sampling, anisotropic hint grid & coarse patch sizing anchored to transverse extent (Y, Z)
    double lat_dim = std::max({box_size.y, box_size.z, 1.0});
    double eff_vox_lat = std::max(voxel_size, lat_dim / 200.0);
    ny = std::clamp(static_cast<int>(std::round(box_size.y / eff_vox_lat)), 10, 200);
    nz = std::clamp(static_cast<int>(std::round(box_size.z / eff_vox_lat)), 10, 200);

    int max_nx_cap = std::max(200, std::min(1200, 16000000 / std::max(1, ny * nz)));
    double eff_vox_x = std::max(eff_vox_lat, box_size.x / static_cast<double>(max_nx_cap));
    nx = std::clamp(static_cast<int>(std::round(box_size.x / eff_vox_x)), 10, max_nx_cap);

    effective_patch_size = std::max(patch_size, lat_dim / 40.0);
    coarse_nx = std::max(1, static_cast<int>(std::round(box_size.x / effective_patch_size)));
    coarse_ny = std::max(1, static_cast<int>(std::round(box_size.y / effective_patch_size)));
    coarse_nz = std::max(1, static_cast<int>(std::round(box_size.z / effective_patch_size)));
    uint64_t total_coarse = static_cast<uint64_t>(coarse_nx) * coarse_ny * coarse_nz;
    if (total_coarse > 1048575ULL) {
        double scale_up = std::cbrt(static_cast<double>(total_coarse) / 900000.0);
        effective_patch_size *= scale_up;
        coarse_nx = std::max(1, static_cast<int>(std::round(box_size.x / effective_patch_size)));
        coarse_ny = std::max(1, static_cast<int>(std::round(box_size.y / effective_patch_size)));
        coarse_nz = std::max(1, static_cast<int>(std::round(box_size.z / effective_patch_size)));
    }

    hint_ny = 64;
    hint_nz = 64;
    double aspect_x = box_size.x / lat_dim;
    hint_nx = std::clamp(static_cast<int>(std::round(64.0 * aspect_x)), 64, 512);
    double hint_mb = (static_cast<double>(hint_nx) * hint_ny * hint_nz * sizeof(SeedHintCell)) / (1024.0 * 1024.0);

    std::cout << "[PolyCrystalTopology] Voxel-Free Analytical Laguerre-Voronoi Engine: Ingested "
              << seeds.size() << " grains (mean d_g = " << get_mean_grain_diameter_A() << " A, scale = "
              << lambda << ", tile_x = " << std::max(1, tile_x) << "). Box: "
              << box_size.x << "x" << box_size.y << "x" << box_size.z
              << " A^3 (Voxel RAM: 0 MB, Hint Grid: " << hint_nx << "x" << hint_ny << "x" << hint_nz
              << " = " << std::fixed << std::setprecision(1) << hint_mb << " MB)." << std::endl;

    // 4. Build analytical Laguerre hyperplane graph, anisotropic acceleration hint grid, and sparse patch registry
    bake_voxel_grid();
    build_sparse_patch_registry();

    return true;
}

Vector3D PolyCrystalTopology::apply_pbc_displacement(const Vector3D& from, const Vector3D& to) const {
    double dx = to.x - from.x;
    double dy = to.y - from.y;
    double dz = to.z - from.z;

    // Lateral PBC in Y and Z
    double Ly = box_size.y;
    if (dy > 0.5 * Ly) dy -= Ly;
    else if (dy < -0.5 * Ly) dy += Ly;

    double Lz = box_size.z;
    if (dz > 0.5 * Lz) dz -= Lz;
    else if (dz < -0.5 * Lz) dz += Lz;

    return {dx, dy, dz};
}

void PolyCrystalTopology::bake_voxel_grid() {
    int num_seeds = static_cast<int>(seeds.size());
    double half_delta = 0.5 * gb_thickness;

    int active_count = 0;
    double max_r = 0.0;
    for (int i = 0; i < num_seeds; ++i) {
        seeds[i].neighbors.clear();
        seeds[i].neighbor_planes.clear();
        seeds[i].inradius_safe_A = 0.0;
        if (seeds[i].is_active) {
            active_count++;
            if (seeds[i].radius > max_r) max_r = seeds[i].radius;
        }
    }
    if (active_count == 0) {
        seed_hint_grid.assign(static_cast<size_t>(hint_nx) * hint_ny * hint_nz, SeedHintCell{0, 0, 0});
        return;
    }

    double vol_tot = std::max(1.0, box_size.x * box_size.y * box_size.z);
    double d_mean = std::cbrt(vol_tot / static_cast<double>(active_count));
    double max_w = max_r * max_r;

    // 0. Build 3D spatial acceleration bins over active seeds for O(N_g) neighbor culling & hint grid construction
    double b_bin = std::max({2.0 * d_mean, 2.5 * max_r, 20.0});
    int by_n = std::clamp(static_cast<int>(std::ceil(box_size.y / b_bin)), 1, 16);
    int bz_n = std::clamp(static_cast<int>(std::ceil(box_size.z / b_bin)), 1, 16);
    int max_bx = std::max(1, 2048 / std::max(1, by_n * bz_n));
    int bx_n = std::clamp(static_cast<int>(std::ceil(box_size.x / b_bin)), 1, std::min(64, max_bx));
    int num_bins = bx_n * by_n * bz_n;

    double bx_len = box_size.x / bx_n;
    double by_len = box_size.y / by_n;
    double bz_len = box_size.z / bz_n;

    std::vector<std::vector<int>> bin_seeds(num_bins);
    std::vector<Vector3D> bin_centers(num_bins);
    std::vector<double> bin_max_weight(num_bins, -1.0);
    std::vector<std::array<int, 3>> seed_bin_coords(num_seeds, {0, 0, 0});

    for (int bx = 0; bx < bx_n; ++bx) {
        for (int by = 0; by < by_n; ++by) {
            for (int bz = 0; bz < bz_n; ++bz) {
                int b_idx = (bx * by_n + by) * bz_n + bz;
                bin_centers[b_idx] = {
                    box_start.x + (bx + 0.5) * bx_len,
                    box_start.y + (by + 0.5) * by_len,
                    box_start.z + (bz + 0.5) * bz_len
                };
            }
        }
    }

    for (int s = 0; s < num_seeds; ++s) {
        if (!seeds[s].is_active) continue;
        double wy = std::fmod(seeds[s].pos.y - box_start.y, box_size.y); if (wy < 0.0) wy += box_size.y;
        double wz = std::fmod(seeds[s].pos.z - box_start.z, box_size.z); if (wz < 0.0) wz += box_size.z;
        int bx = std::clamp(static_cast<int>((seeds[s].pos.x - box_start.x) / bx_len), 0, bx_n - 1);
        int by = std::clamp(static_cast<int>(wy / by_len), 0, by_n - 1);
        int bz = std::clamp(static_cast<int>(wz / bz_len), 0, bz_n - 1);
        seed_bin_coords[s] = {bx, by, bz};
        int b_idx = (bx * by_n + by) * bz_n + bz;
        bin_seeds[b_idx].push_back(s);
        if (seeds[s].weight > bin_max_weight[b_idx]) {
            bin_max_weight[b_idx] = seeds[s].weight;
        }
    }

    auto min_d2_to_bin = [&](const Vector3D& pos, int b_idx) -> double {
        Vector3D d = apply_pbc_displacement(pos, bin_centers[b_idx]);
        double dx = std::max(0.0, std::abs(d.x) - 0.5 * bx_len);
        double dy = std::max(0.0, std::abs(d.y) - 0.5 * by_len);
        double dz = std::max(0.0, std::abs(d.z) - 0.5 * bz_len);
        return dx * dx + dy * dy + dz * dz;
    };

    // 1. Build bounded analytical Laguerre hyperplane list per active grain (OpenMP parallel across grains)
    #pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < num_seeds; ++i) {
        if (!seeds[i].is_active) continue;

        double r_cut = (active_count <= 550)
                     ? 1e30
                     : std::max({4.0 * d_mean + 2.0 * max_r, 4.5 * seeds[i].radius + 2.0 * max_r, 60.0});
        double r_cut_sq = (r_cut > 1e14) ? 1e30 : (r_cut * r_cut);

        std::vector<int> cand_ids;
        if (active_count <= 550) {
            cand_ids.reserve(num_seeds);
            for (int j = 0; j < num_seeds; ++j) {
                if (j != i && seeds[j].is_active) cand_ids.push_back(j);
            }
        } else {
            for (int pass = 0; pass < 2; ++pass) {
                cand_ids.clear();
                for (int b_idx = 0; b_idx < num_bins; ++b_idx) {
                    if (bin_seeds[b_idx].empty()) continue;
                    if (min_d2_to_bin(seeds[i].pos, b_idx) > r_cut_sq) continue;
                    for (int j : bin_seeds[b_idx]) {
                        if (j != i) cand_ids.push_back(j);
                    }
                }
                if (static_cast<int>(cand_ids.size()) >= std::min(active_count - 1, 48)) break;
                r_cut *= 2.0;
                r_cut_sq = r_cut * r_cut;
            }
            if (static_cast<int>(cand_ids.size()) < std::min(active_count - 1, 24)) {
                cand_ids.clear();
                for (int j = 0; j < num_seeds; ++j) {
                    if (j != i && seeds[j].is_active) cand_ids.push_back(j);
                }
            }
        }

        seeds[i].neighbor_planes.reserve(cand_ids.size());
        for (int j : cand_ids) {
            Vector3D d_ij = apply_pbc_displacement(seeds[i].pos, seeds[j].pos);
            double dist_sq = d_ij.length_squared();
            if (dist_sq < 1e-12 || (r_cut_sq < 1e29 && dist_sq > r_cut_sq)) continue;
            double dist = std::sqrt(dist_sq);

            LaguerreNeighborPlane plane;
            plane.neighbor_id = j;
            plane.seed_dist_A = dist;
            plane.unit_normal = d_ij * (1.0 / dist);
            plane.plane_offset_A = (dist_sq + seeds[i].weight - seeds[j].weight) / (2.0 * dist);
            plane.misorientation_q = 0;
            seeds[i].neighbor_planes.push_back(plane);
        }

        // Sort planes by ascending signed distance h_ij for Cauchy-Schwarz early exit
        std::sort(seeds[i].neighbor_planes.begin(), seeds[i].neighbor_planes.end(),
            [](const LaguerreNeighborPlane& a, const LaguerreNeighborPlane& b) {
                return a.plane_offset_A < b.plane_offset_A;
            });

        if (!seeds[i].neighbor_planes.empty()) {
            seeds[i].inradius_safe_A = std::max(0.0, seeds[i].neighbor_planes[0].plane_offset_A - half_delta);
        }
    }

    // 1b. Populate static misorientation_cache strictly for active neighbor pairs (once across all Phase 4B steps)
    for (int i = 0; i < num_seeds; ++i) {
        if (!seeds[i].is_active) continue;
        for (auto& plane : seeds[i].neighbor_planes) {
            int j = plane.neighbor_id;
            uint32_t key = (static_cast<uint32_t>(std::min(i, j)) << 16) | static_cast<uint32_t>(std::max(i, j));
            auto it = misorientation_cache.find(key);
            if (it == misorientation_cache.end()) {
                double deg = get_misorientation_deg(i, j);
                double clamped = std::clamp(deg, 0.0, 62.8);
                uint8_t q = static_cast<uint8_t>(std::round((clamped / 62.8) * 255.0));
                misorientation_cache[key] = q;
                plane.misorientation_q = q;
            } else {
                plane.misorientation_q = it->second;
            }
        }
    }

    // 2. Build Anisotropic Triangle-Inequality Acceleration & Seed-Hint Grid using exact Bin Lower-Bound Pruning
    seed_hint_grid.assign(static_cast<size_t>(hint_nx) * hint_ny * hint_nz, SeedHintCell{0, 0, 0});
    double dx_cell = box_size.x / hint_nx;
    double dy_cell = box_size.y / hint_ny;
    double dz_cell = box_size.z / hint_nz;
    double cell_circumradius = 0.5 * std::sqrt(dx_cell * dx_cell + dy_cell * dy_cell + dz_cell * dz_cell);
    double interior_margin = half_delta + cell_circumradius * 1.05;

    std::vector<std::unordered_set<int>> adj(num_seeds);

    #pragma omp parallel
    {
        std::vector<std::unordered_set<int>> local_adj(num_seeds);
        std::vector<uint8_t> bin_visited(num_bins, 0);
        std::vector<int> visited_list;
        visited_list.reserve(32);

        #pragma omp for schedule(static)
        for (int hx = 0; hx < hint_nx; ++hx) {
            double cx = box_start.x + (hx + 0.5) * dx_cell;
            int bx0 = std::clamp(static_cast<int>((cx - box_start.x) / bx_len), 0, bx_n - 1);

            for (int hy = 0; hy < hint_ny; ++hy) {
                double cy = box_start.y + (hy + 0.5) * dy_cell;
                int by0 = std::clamp(static_cast<int>((cy - box_start.y) / by_len), 0, by_n - 1);

                for (int hz = 0; hz < hint_nz; ++hz) {
                    double cz = box_start.z + (hz + 0.5) * dz_cell;
                    int bz0 = std::clamp(static_cast<int>((cz - box_start.z) / bz_len), 0, bz_n - 1);
                    Vector3D cpos{cx, cy, cz};

                    int best_seed = -1;
                    double best_pow = 1e30;
                    int second_seed = -1;
                    double second_pow = 1e30;

                    auto eval_bin = [&](int b_idx) {
                        for (int s : bin_seeds[b_idx]) {
                            Vector3D disp = apply_pbc_displacement(cpos, seeds[s].pos);
                            double pow_d = disp.length_squared() - seeds[s].weight;
                            if (pow_d < best_pow) {
                                second_pow = best_pow;
                                second_seed = best_seed;
                                best_pow = pow_d;
                                best_seed = s;
                            } else if (pow_d < second_pow) {
                                second_pow = pow_d;
                                second_seed = s;
                            }
                        }
                    };

                    // Evaluate immediate 3x3x3 neighborhood bins first to tighten power bounds
                    visited_list.clear();
                    for (int dbx = -1; dbx <= 1; ++dbx) {
                        int bx = bx0 + dbx;
                        if (bx < 0 || bx >= bx_n) continue;
                        for (int dby = -1; dby <= 1; ++dby) {
                            int by = (by0 + dby + by_n) % by_n;
                            for (int dbz = -1; dbz <= 1; ++dbz) {
                                int bz = (bz0 + dbz + bz_n) % bz_n;
                                int b_idx = (bx * by_n + by) * bz_n + bz;
                                if (!bin_visited[b_idx]) {
                                    bin_visited[b_idx] = 1;
                                    visited_list.push_back(b_idx);
                                    if (!bin_seeds[b_idx].empty()) {
                                        eval_bin(b_idx);
                                    }
                                }
                            }
                        }
                    }

                    // Exact Laguerre power lower-bound pruning across any remaining bins
                    for (int b_idx = 0; b_idx < num_bins; ++b_idx) {
                        if (bin_visited[b_idx] || bin_seeds[b_idx].empty()) continue;
                        if (min_d2_to_bin(cpos, b_idx) - bin_max_weight[b_idx] <= second_pow) {
                            eval_bin(b_idx);
                        }
                    }

                    for (int vb : visited_list) bin_visited[vb] = 0;

                    if (best_seed < 0) best_seed = 0;

                    // Compute exact distance from cell center to nearest Laguerre hyperplane of best_seed
                    double min_d_perp = 1e30;
                    int closest_nbr = second_seed;
                    for (const auto& pl : seeds[best_seed].neighbor_planes) {
                        int j = pl.neighbor_id;
                        Vector3D disp_j = apply_pbc_displacement(cpos, seeds[j].pos);
                        double pow_j = disp_j.length_squared() - seeds[j].weight;
                        double d_perp = (pow_j - best_pow) / (2.0 * pl.seed_dist_A);
                        if (d_perp < min_d_perp) {
                            min_d_perp = d_perp;
                            closest_nbr = j;
                        }
                    }

                    int h_idx = hint_index(hx, hy, hz);
                    seed_hint_grid[h_idx].grain_id = static_cast<uint16_t>(best_seed);
                    seed_hint_grid[h_idx].is_deep_interior = (min_d_perp > interior_margin) ? 1 : 0;

                    if (closest_nbr >= 0 && closest_nbr < num_seeds && closest_nbr != best_seed) {
                        if (min_d_perp <= interior_margin * 1.5) {
                            local_adj[best_seed].insert(closest_nbr);
                            local_adj[closest_nbr].insert(best_seed);
                        }
                    }
                }
            }
        }

        #pragma omp critical
        {
            for (int s = 0; s < num_seeds; ++s) {
                adj[s].insert(local_adj[s].begin(), local_adj[s].end());
            }
        }
    }

    // Ensure every grain has its closest Laguerre planes in neighbors list
    for (int s = 0; s < num_seeds; ++s) {
        if (!seeds[s].is_active) continue;
        int limit = std::min(static_cast<int>(seeds[s].neighbor_planes.size()), 18);
        for (int k = 0; k < limit; ++k) {
            int nbr = seeds[s].neighbor_planes[k].neighbor_id;
            adj[s].insert(nbr);
            adj[nbr].insert(s);
        }
    }

    for (int s = 0; s < num_seeds; ++s) {
        seeds[s].neighbors.assign(adj[s].begin(), adj[s].end());
        std::sort(seeds[s].neighbors.begin(), seeds[s].neighbors.end());
    }
}

void PolyCrystalTopology::build_sparse_patch_registry() {
    patch_map.clear();
    patch_infos.clear();
    facet_to_patches.clear();
    uint32_t next_patch_id = 0;
    bool warned_patch_limit = false;

    double sx = box_size.x / nx;
    double sy = box_size.y / ny;
    double sz = box_size.z / nz;
    double half_delta = 0.5 * std::max(gb_thickness, 1.25 * std::max({sx, sy, sz}));
    double area_per_sample = (sx * sy * sz) / (2.0 * half_delta);

    int num_seeds = static_cast<int>(seeds.size());

    struct AccumPatch {
        int grain_i{0};
        int grain_j{0};
        Vector3D centroid_sum{0.0, 0.0, 0.0};
        int count{0};
    };
    std::vector<AccumPatch> accum_list;
    accum_list.reserve(4096);

    for (int ix = 0; ix < nx; ++ix) {
        double vx = box_start.x + (ix + 0.5) * sx;
        int hx = std::clamp(static_cast<int>((ix + 0.5) * sx / box_size.x * hint_nx), 0, hint_nx - 1);
        int cx = std::clamp(static_cast<int>((ix + 0.5) * sx / effective_patch_size), 0, coarse_nx - 1);

        for (int iy = 0; iy < ny; ++iy) {
            double vy = box_start.y + (iy + 0.5) * sy;
            int hy = std::clamp(static_cast<int>((iy + 0.5) * sy / box_size.y * hint_ny), 0, hint_ny - 1);
            int cy = std::clamp(static_cast<int>((iy + 0.5) * sy / effective_patch_size), 0, coarse_ny - 1);

            for (int iz = 0; iz < nz; ++iz) {
                int hz = std::clamp(static_cast<int>((iz + 0.5) * sz / box_size.z * hint_nz), 0, hint_nz - 1);
                const SeedHintCell& hint = seed_hint_grid[hint_index(hx, hy, hz)];
                if (hint.is_deep_interior) continue; // Skip deep grain interiors in O(1)

                double vz = box_start.z + (iz + 0.5) * sz;
                Vector3D vpos{vx, vy, vz};

                int g1 = find_owner_grain(vpos, hint.grain_id);
                if (g1 < 0 || g1 >= num_seeds || !seeds[g1].is_active) continue;

                Vector3D disp1 = apply_pbc_displacement(vpos, seeds[g1].pos);
                double pow1 = disp1.length_squared() - seeds[g1].weight;

                int g2 = -1;
                double second_pow = 1e30;
                double best_seed_dist = 1.0;

                for (int nbr : seeds[g1].neighbors) {
                    if (nbr == g1 || !seeds[nbr].is_active) continue;
                    Vector3D disp2 = apply_pbc_displacement(vpos, seeds[nbr].pos);
                    double pow2 = disp2.length_squared() - seeds[nbr].weight;
                    if (pow2 < second_pow) {
                        second_pow = pow2;
                        g2 = nbr;
                    }
                }
                if (g2 < 0) continue;

                Vector3D s_disp = apply_pbc_displacement(seeds[g1].pos, seeds[g2].pos);
                best_seed_dist = s_disp.length();
                if (best_seed_dist <= 1e-6) continue;

                double d_perp = (second_pow - pow1) / (2.0 * best_seed_dist);
                if (d_perp > half_delta) continue;

                int cz = std::clamp(static_cast<int>((iz + 0.5) * sz / effective_patch_size), 0, coarse_nz - 1);
                int coarse_cell = (cx * coarse_ny + cy) * coarse_nz + cz;

                uint16_t min_g = static_cast<uint16_t>(std::min(g1, g2));
                uint16_t max_g = static_cast<uint16_t>(std::max(g1, g2));

                uint64_t key = (static_cast<uint64_t>(min_g) << 36) |
                               (static_cast<uint64_t>(max_g) << 20) |
                               static_cast<uint64_t>(coarse_cell);

                auto it = patch_map.find(key);
                if (it == patch_map.end()) {
                    if (next_patch_id < MAX_ACTIVE_PATCHES) {
                        uint32_t pid = next_patch_id++;
                        patch_map[key] = pid;
                        accum_list.push_back(AccumPatch{min_g, max_g, vpos, 1});
                        uint32_t f_key = (static_cast<uint32_t>(min_g) << 16) | static_cast<uint32_t>(max_g);
                        facet_to_patches[f_key].push_back(pid);
                    } else if (!warned_patch_limit) {
                        std::cerr << "[PolyCrystalTopology] Warning: Reached MAX_ACTIVE_PATCHES (" << MAX_ACTIVE_PATCHES
                                  << "); additional sub-patches skipped." << std::endl;
                        warned_patch_limit = true;
                    }
                } else {
                    uint32_t pid = it->second;
                    accum_list[pid].centroid_sum += vpos;
                    accum_list[pid].count++;
                }
            }
        }
    }

    // Ensure every active neighbor pair has at least one fallback patch
    for (int i = 0; i < num_seeds; ++i) {
        if (!seeds[i].is_active) continue;
        for (int j : seeds[i].neighbors) {
            if (j <= i || !seeds[j].is_active) continue;
            uint32_t f_key = (static_cast<uint32_t>(i) << 16) | static_cast<uint32_t>(j);
            if (facet_to_patches.find(f_key) == facet_to_patches.end() && next_patch_id < MAX_ACTIVE_PATCHES) {
                Vector3D d_ij = apply_pbc_displacement(seeds[i].pos, seeds[j].pos);
                Vector3D mid = seeds[i].pos + d_ij * 0.5;
                double wx = std::clamp(mid.x - box_start.x, 0.0, box_size.x);
                double wy = std::fmod(mid.y - box_start.y, box_size.y); if (wy < 0.0) wy += box_size.y;
                double wz = std::fmod(mid.z - box_start.z, box_size.z); if (wz < 0.0) wz += box_size.z;

                int cx = std::clamp(static_cast<int>(wx / effective_patch_size), 0, coarse_nx - 1);
                int cy = std::clamp(static_cast<int>(wy / effective_patch_size), 0, coarse_ny - 1);
                int cz = std::clamp(static_cast<int>(wz / effective_patch_size), 0, coarse_nz - 1);
                int coarse_cell = (cx * coarse_ny + cy) * coarse_nz + cz;

                uint64_t key = (static_cast<uint64_t>(i) << 36) |
                               (static_cast<uint64_t>(j) << 20) |
                               static_cast<uint64_t>(coarse_cell);
                uint32_t pid = next_patch_id++;
                patch_map[key] = pid;
                Vector3D wmid{box_start.x + wx, box_start.y + wy, box_start.z + wz};
                accum_list.push_back(AccumPatch{i, j, wmid, 1});
                facet_to_patches[f_key].push_back(pid);
            }
        }
    }

    num_patches = static_cast<int>(next_patch_id);
    patch_infos.resize(num_patches);
    for (int p = 0; p < num_patches; ++p) {
        patch_infos[p].patch_id = static_cast<uint32_t>(p);
        patch_infos[p].grain_i = accum_list[p].grain_i;
        patch_infos[p].grain_j = accum_list[p].grain_j;
        patch_infos[p].centroid = accum_list[p].centroid_sum / static_cast<double>( std::max(1, accum_list[p].count) );
        patch_infos[p].area_A2 = std::max(1.0, accum_list[p].count * area_per_sample);
    }

    std::cout << "[PolyCrystalTopology] Built Sparse Active Patch Registry: " 
              << num_patches << " active patches (sparse 32-bit capacity: " 
              << num_patches << " / " << MAX_ACTIVE_PATCHES << ")." << std::endl;
}

int PolyCrystalTopology::find_owner_grain(const Vector3D& wpos, int hint_grain) const {
    int num_seeds = static_cast<int>(seeds.size());
    if (num_seeds == 0) return 0;

    int curr = (hint_grain >= 0 && hint_grain < num_seeds && seeds[hint_grain].is_active) ? hint_grain : -1;
    if (curr < 0) {
        for (int s = 0; s < num_seeds; ++s) {
            if (seeds[s].is_active) { curr = s; break; }
        }
        if (curr < 0) return 0;
    }

    Vector3D disp_curr = apply_pbc_displacement(wpos, seeds[curr].pos);
    double dist_sq = disp_curr.length_squared();

    // Fast inradius ball check: if inside safe inscribed sphere of grain curr, ownership is guaranteed
    if (dist_sq <= seeds[curr].inradius_safe_A * seeds[curr].inradius_safe_A) {
        return curr;
    }

    double best_pow = dist_sq - seeds[curr].weight;

    // Greedy steepest-descent walk on convex Laguerre power diagram (1-2 hops max)
    for (int hop = 0; hop < 3; ++hop) {
        int next_best = curr;
        for (int nbr : seeds[curr].neighbors) {
            if (!seeds[nbr].is_active) continue;
            Vector3D disp = apply_pbc_displacement(wpos, seeds[nbr].pos);
            double pow_d = disp.length_squared() - seeds[nbr].weight;
            if (pow_d < best_pow) {
                best_pow = pow_d;
                next_best = nbr;
            }
        }
        if (next_best == curr) break;
        curr = next_best;
    }

    return curr;
}

uint32_t PolyCrystalTopology::resolve_patch_id(int g1, int g2, const Vector3D& wpos) const {
    if (num_patches <= 0) return INVALID_PATCH_ID;
    uint16_t min_g = static_cast<uint16_t>(std::min(g1, g2));
    uint16_t max_g = static_cast<uint16_t>(std::max(g1, g2));

    int cx = std::clamp(static_cast<int>((wpos.x - box_start.x) / effective_patch_size), 0, coarse_nx - 1);
    int cy = std::clamp(static_cast<int>((wpos.y - box_start.y) / effective_patch_size), 0, coarse_ny - 1);
    int cz = std::clamp(static_cast<int>((wpos.z - box_start.z) / effective_patch_size), 0, coarse_nz - 1);
    int coarse_cell = (cx * coarse_ny + cy) * coarse_nz + cz;

    uint64_t key = (static_cast<uint64_t>(min_g) << 36) |
                   (static_cast<uint64_t>(max_g) << 20) |
                   static_cast<uint64_t>(coarse_cell);

    auto it = patch_map.find(key);
    if (it != patch_map.end()) {
        return it->second;
    }

    // Fallback to closest registered patch on facet (min_g, max_g)
    uint32_t f_key = (static_cast<uint32_t>(min_g) << 16) | static_cast<uint32_t>(max_g);
    auto fit = facet_to_patches.find(f_key);
    if (fit != facet_to_patches.end() && !fit->second.empty()) {
        uint32_t best_pid = fit->second[0];
        double best_d2 = 1e30;
        for (uint32_t pid : fit->second) {
            Vector3D d = apply_pbc_displacement(wpos, patch_infos[pid].centroid);
            double d2 = d.length_squared();
            if (d2 < best_d2) {
                best_d2 = d2;
                best_pid = pid;
            }
        }
        return best_pid;
    }

    return 0;
}

PolyVoxel PolyCrystalTopology::get_voxel_at(const Vector3D& pos) const {
    return get_voxel_at(pos.x, pos.y, pos.z);
}

PolyVoxel PolyCrystalTopology::get_voxel_at(double x, double y, double z) const {
    PolyVoxel vox;
    if (seeds.empty()) return vox;

    double rx = x - box_start.x;
    double ry = y - box_start.y;
    double rz = z - box_start.z;

    double Lx = box_size.x;
    double Ly = box_size.y;
    double Lz = box_size.z;

    // Depth axis X is non-periodic (open front vacuum x < box_start.x and open bottom x > box_end.x).
    // Never wrap negative x (vacuum region (-50 A, 0)) onto the bottom boundary x = Lx!
    bool outside_x = (rx < 0.0 || rx > Lx);
    double wx = std::clamp(rx, 0.0, std::max(0.0, Lx - 1e-6));
    double wy = std::fmod(ry, Ly); if (wy < 0.0) wy += Ly;
    double wz = std::fmod(rz, Lz); if (wz < 0.0) wz += Lz;

    // 1. O(1) lookup in anisotropic triangle-inequality acceleration grid
    int hx = std::clamp(static_cast<int>((wx / Lx) * hint_nx), 0, hint_nx - 1);
    int hy = std::clamp(static_cast<int>((wy / Ly) * hint_ny), 0, hint_ny - 1);
    int hz = std::clamp(static_cast<int>((wz / Lz) * hint_nz), 0, hint_nz - 1);

    const SeedHintCell& hint = seed_hint_grid[hint_index(hx, hy, hz)];
    if (outside_x) {
        // In vacuum region (x < box_start.x) or beyond bottom (x > box_end.x): no grain boundary exists.
        Vector3D wpos_clamped{box_start.x + wx, box_start.y + wy, box_start.z + wz};
        vox.grain_id = static_cast<uint16_t>(find_owner_grain(wpos_clamped, hint.grain_id));
        vox.neighbor_grain_id = 0xFFFF;
        vox.patch_id = INVALID_PATCH_ID;
        vox.is_gb_voxel = 0;
        vox.gb_flags = 0;
        vox.misorientation_q = 0;
        return vox;
    }
    if (hint.is_deep_interior) {
        vox.grain_id = hint.grain_id;
        vox.neighbor_grain_id = 0xFFFF;
        vox.patch_id = INVALID_PATCH_ID;
        vox.is_gb_voxel = 0;
        vox.gb_flags = 0;
        vox.misorientation_q = 0;
        return vox;
    }

    // 2. Analytical Laguerre evaluation near grain boundary
    Vector3D wpos{box_start.x + wx, box_start.y + wy, box_start.z + wz};
    int g1 = find_owner_grain(wpos, hint.grain_id);

    vox.grain_id = static_cast<uint16_t>(g1);
    vox.neighbor_grain_id = 0xFFFF;
    vox.patch_id = INVALID_PATCH_ID;
    vox.is_gb_voxel = 0;
    vox.gb_flags = 0;
    vox.misorientation_q = 0;

    Vector3D disp1 = apply_pbc_displacement(wpos, seeds[g1].pos);
    double pow1 = disp1.length_squared() - seeds[g1].weight;

    int g2 = -1;
    double second_pow = 1e30;
    for (int nbr : seeds[g1].neighbors) {
        if (nbr == g1 || !seeds[nbr].is_active) continue;
        Vector3D disp2 = apply_pbc_displacement(wpos, seeds[nbr].pos);
        double pow2 = disp2.length_squared() - seeds[nbr].weight;
        if (pow2 < second_pow) {
            second_pow = pow2;
            g2 = nbr;
        }
    }

    if (g2 >= 0) {
        Vector3D seed_disp = apply_pbc_displacement(seeds[g1].pos, seeds[g2].pos);
        double seed_dist = seed_disp.length();
        if (seed_dist > 1e-6) {
            double d_perp = (second_pow - pow1) / (2.0 * seed_dist);
            if (d_perp <= 0.5 * gb_thickness) {
                vox.is_gb_voxel = 1;
                vox.neighbor_grain_id = static_cast<uint16_t>(g2);
                vox.patch_id = resolve_patch_id(g1, g2, wpos);

                uint32_t m_key = (static_cast<uint32_t>(std::min(g1, g2)) << 16) | static_cast<uint32_t>(std::max(g1, g2));
                auto mit = misorientation_cache.find(m_key);
                vox.misorientation_q = (mit != misorientation_cache.end()) ? mit->second : 0;
            }
        }
    }

    return vox;
}

RayCastResult PolyCrystalTopology::trace_ray_for_gb(const Vector3D& origin, const Vector3D& dir, double max_dist) const {
    RayCastResult result;
    if (max_dist <= 0.0 || dir.length_squared() < 1e-8 || seeds.empty()) return result;

    // Depth axis X is non-periodic: rays originating in the vacuum region (x < box_start.x) or beyond box_end.x do not hit GBs
    double rx = origin.x - box_start.x;
    if (rx < 0.0 || rx > box_size.x) return result;

    Vector3D u_dir = dir.normalized();

    double ry = origin.y - box_start.y;
    double rz = origin.z - box_start.z;
    double wx = rx;
    double wy = std::fmod(ry, box_size.y); if (wy < 0.0) wy += box_size.y;
    double wz = std::fmod(rz, box_size.z); if (wz < 0.0) wz += box_size.z;

    Vector3D w_origin{box_start.x + wx, box_start.y + wy, box_start.z + wz};
    PolyVoxel init_vox = get_voxel_at(w_origin);
    uint16_t initial_grain = init_vox.grain_id;
    if (initial_grain >= seeds.size() || !seeds[initial_grain].is_active) return result;

    // If already inside GB buffer, return immediate hit
    if (init_vox.is_gb_voxel && init_vox.neighbor_grain_id != 0xFFFF) {
        result.hit = true;
        result.r_hit = 0.0;
        result.from_grain = initial_grain;
        result.to_grain = init_vox.neighbor_grain_id;
        result.patch_id = init_vox.patch_id;
        result.hit_pos = origin;
        Vector3D normal_disp = apply_pbc_displacement(seeds[result.from_grain].pos, seeds[result.to_grain].pos);
        result.plane_normal = normal_disp.normalized();
        return result;
    }

    // Analytical Ray-Plane intersection against convex Laguerre polyhedron planes of initial_grain
    // Local coordinate relative to seed_g1: u(t) = u0 + t * u_dir
    Vector3D u0 = apply_pbc_displacement(seeds[initial_grain].pos, w_origin);
    double half_delta = 0.5 * gb_thickness;

    double best_t = max_dist + 1.0;
    int hit_neighbor = -1;
    Vector3D hit_normal{1.0, 0.0, 0.0};

    for (const auto& pl : seeds[initial_grain].neighbor_planes) {
        double denom = u_dir.dot(pl.unit_normal);
        if (denom > 1e-9) {
            // Distance to enter GB buffer (plane_offset - half_delta) or exact dividing plane
            double numer = (pl.plane_offset_A - half_delta) - u0.dot(pl.unit_normal);
            double t = numer / denom;
            if (t < 0.0) {
                // Check exact dividing plane if already within half_delta of this plane
                double numer_center = pl.plane_offset_A - u0.dot(pl.unit_normal);
                if (numer_center >= 0.0) t = 0.0;
            }
            if (t >= 0.0 && t <= max_dist && t < best_t) {
                best_t = t;
                hit_neighbor = pl.neighbor_id;
                hit_normal = pl.unit_normal;
            }
        }
    }

    if (hit_neighbor >= 0 && best_t <= max_dist) {
        Vector3D hit_pos_global = origin + (u_dir * best_t);
        double hrx = hit_pos_global.x - box_start.x;
        // If ray exits into vacuum (x < box_start.x) or beyond bottom (x > box_end.x), do not wrap to opposite X face
        if (hrx < 0.0 || hrx > box_size.x) {
            return result;
        }
        double hry = std::fmod(hit_pos_global.y - box_start.y, box_size.y); if (hry < 0.0) hry += box_size.y;
        double hrz = std::fmod(hit_pos_global.z - box_start.z, box_size.z); if (hrz < 0.0) hrz += box_size.z;
        Vector3D w_hit{box_start.x + hrx, box_start.y + hry, box_start.z + hrz};

        result.hit = true;
        result.r_hit = best_t;
        result.from_grain = initial_grain;
        result.to_grain = static_cast<uint16_t>(hit_neighbor);
        result.patch_id = resolve_patch_id(initial_grain, hit_neighbor, w_hit);
        result.hit_pos = hit_pos_global;
        result.plane_normal = hit_normal;
    }

    return result;
}

void PolyCrystalTopology::incremental_active_shells_rebake(const std::vector<int>& active_grain_ids) {
    if (active_grain_ids.empty()) return;
    // 1. Refresh analytical Laguerre hyperplane graph and 64^3 acceleration grid
    bake_voxel_grid();

    // 2. Append any newly exposed (min_g, max_g, coarse_cell) patches while preserving existing patch_ids
    int num_seeds = static_cast<int>(seeds.size());
    uint32_t next_patch_id = static_cast<uint32_t>(patch_infos.size());

    for (int i = 0; i < num_seeds; ++i) {
        if (!seeds[i].is_active) continue;
        for (int j : seeds[i].neighbors) {
            if (j <= i || !seeds[j].is_active) continue;
            uint32_t f_key = (static_cast<uint32_t>(i) << 16) | static_cast<uint32_t>(j);
            if (facet_to_patches.find(f_key) == facet_to_patches.end() && next_patch_id < MAX_ACTIVE_PATCHES) {
                Vector3D d_ij = apply_pbc_displacement(seeds[i].pos, seeds[j].pos);
                Vector3D mid = seeds[i].pos + d_ij * 0.5;
                double wx = std::clamp(mid.x - box_start.x, 0.0, box_size.x);
                double wy = std::fmod(mid.y - box_start.y, box_size.y); if (wy < 0.0) wy += box_size.y;
                double wz = std::fmod(mid.z - box_start.z, box_size.z); if (wz < 0.0) wz += box_size.z;

                int cx = std::clamp(static_cast<int>(wx / effective_patch_size), 0, coarse_nx - 1);
                int cy = std::clamp(static_cast<int>(wy / effective_patch_size), 0, coarse_ny - 1);
                int cz = std::clamp(static_cast<int>(wz / effective_patch_size), 0, coarse_nz - 1);
                int coarse_cell = (cx * coarse_ny + cy) * coarse_nz + cz;

                uint64_t key = (static_cast<uint64_t>(i) << 36) |
                               (static_cast<uint64_t>(j) << 20) |
                               static_cast<uint64_t>(coarse_cell);
                uint32_t pid = next_patch_id++;
                patch_map[key] = pid;
                Vector3D wmid{box_start.x + wx, box_start.y + wy, box_start.z + wz};
                patch_infos.push_back(AnalyticalPatchInfo{pid, i, j, wmid, effective_patch_size * effective_patch_size});
                facet_to_patches[f_key].push_back(pid);
            }
        }
    }
    num_patches = static_cast<int>(patch_infos.size());
}

int PolyCrystalTopology::num_active_grains() const {
    int count = 0;
    for (const auto& s : seeds) {
        if (s.is_active) count++;
    }
    return count;
}

NearestGBQueryResult PolyCrystalTopology::get_distance_to_nearest_gb(const Vector3D& pos) const {
    NearestGBQueryResult res;
    if (seeds.empty()) return res;

    double rx = pos.x - box_start.x;
    // Depth axis X is non-periodic: points in the vacuum region (x < box_start.x) or beyond box_end.x are outside the target
    if (rx < 0.0 || rx > box_size.x) return res;

    double ry = pos.y - box_start.y;
    double rz = pos.z - box_start.z;

    double wx = rx;
    double wy = std::fmod(ry, box_size.y); if (wy < 0.0) wy += box_size.y;
    double wz = std::fmod(rz, box_size.z); if (wz < 0.0) wz += box_size.z;

    int hx = std::clamp(static_cast<int>((wx / box_size.x) * hint_nx), 0, hint_nx - 1);
    int hy = std::clamp(static_cast<int>((wy / box_size.y) * hint_ny), 0, hint_ny - 1);
    int hz = std::clamp(static_cast<int>((wz / box_size.z) * hint_nz), 0, hint_nz - 1);
    int hint_g = seed_hint_grid[hint_index(hx, hy, hz)].grain_id;

    Vector3D wpos{box_start.x + wx, box_start.y + wy, box_start.z + wz};
    int g_curr = find_owner_grain(wpos, hint_g);
    if (g_curr < 0 || g_curr >= static_cast<int>(seeds.size()) || !seeds[g_curr].is_active) {
        return res;
    }

    Vector3D disp_curr = apply_pbc_displacement(wpos, seeds[g_curr].pos);
    double pow_curr = disp_curr.length_squared() - seeds[g_curr].weight;

    double min_d_perp = 1e30;
    int best_neighbor = -1;
    Vector3D best_dir{0.0, 0.0, 0.0};

    for (int s : seeds[g_curr].neighbors) {
        if (s == g_curr || s < 0 || s >= static_cast<int>(seeds.size()) || !seeds[s].is_active) continue;
        Vector3D disp_s = apply_pbc_displacement(wpos, seeds[s].pos);
        double pow_s = disp_s.length_squared() - seeds[s].weight;
        Vector3D seed_disp = apply_pbc_displacement(seeds[g_curr].pos, seeds[s].pos);
        double seed_dist = seed_disp.length();
        if (seed_dist > 1e-6) {
            double d_perp = std::abs(pow_s - pow_curr) / (2.0 * seed_dist);
            if (d_perp < min_d_perp) {
                min_d_perp = d_perp;
                best_neighbor = s;
                best_dir = seed_disp * (1.0 / seed_dist);
            }
        }
    }

    if (best_neighbor < 0) return res;

    res.found = true;
    res.d_offset_A = min_d_perp;
    res.grain_i = std::min(g_curr, best_neighbor);
    res.grain_j = std::max(g_curr, best_neighbor);
    res.plane_normal = (g_curr == res.grain_i) ? best_dir : (best_dir * -1.0);

    Vector3D proj_pos = wpos + best_dir * min_d_perp;
    // Clamp projected X within [0, box_size.x] instead of wrapping negative X across PBC to box_end.x
    double prx = std::clamp(proj_pos.x - box_start.x, 0.0, box_size.x);
    double pry = std::fmod(proj_pos.y - box_start.y, box_size.y); if (pry < 0.0) pry += box_size.y;
    double prz = std::fmod(proj_pos.z - box_start.z, box_size.z); if (prz < 0.0) prz += box_size.z;
    Vector3D wproj{box_start.x + prx, box_start.y + pry, box_start.z + prz};

    res.projected_pos = wproj;
    res.patch_id = resolve_patch_id(res.grain_i, res.grain_j, wproj);
    return res;
}

void PolyCrystalTopology::export_evolved_microstructure(
    const std::string& prefix,
    const PersistentDefectRegistry* defect_registry,
    int64_t accumulated_ions
) const {
    int surv_count = num_active_grains();
    std::string seed_path = prefix + ".seed";
    std::string euler_path = prefix + ".euler";
    std::string map_path = prefix + "_grain_map.txt";
    std::string dump_path = prefix + "_seed.dump";

    std::ofstream s_out(seed_path);
    std::ofstream e_out(euler_path);
    std::ofstream m_out(map_path);
    std::ofstream d_out(dump_path);
    if (!s_out.is_open() || !e_out.is_open() || !m_out.is_open() || !d_out.is_open()) return;

    std::vector<int32_t> grain_int_counts(seeds.size(), 0);
    std::vector<int32_t> grain_vac_counts(seeds.size(), 0);
    if (defect_registry != nullptr && !seeds.empty()) {
        for (const auto& d : defect_registry->get_all_defects()) {
            if (!d.active) continue;
            Vector3D qpos = d.pos;
            // Clamp only near-surface -X spillover onto open front surface (do not wrap x < 0 to box_end.x)
            if (qpos.x < box_start.x) qpos.x = box_start.x + 1e-6;
            uint16_t gid = get_voxel_at(qpos).grain_id;
            if (gid < seeds.size()) {
                if (d.type == DefectType::INTERSTITIAL) {
                    ++grain_int_counts[gid];
                } else {
                    ++grain_vac_counts[gid];
                }
            }
        }
    }

    s_out << "# POLY seed state: " << prefix << "  |  " << surv_count << " grains  |  distribution=evolved\n"
          << "# columns: x y z radius\n"
          << std::fixed << std::setprecision(8)
          << "# box_start: " << box_start.x << " " << box_start.y << " " << box_start.z << "\n"
          << "# box_end: " << box_end.x << " " << box_end.y << " " << box_end.z << "\n";

    e_out << "# POLY orientation state: " << prefix << "  |  mode=evolved  |  columns: grain_id phi1 Phi phi2 (zxz, degrees)\n";

    m_out << "# new_id_1based orig_id_0based is_active x y z r_init r_final delta_r weight phi1 Phi phi2\n"
          << "# box_start: " << std::fixed << std::setprecision(8) << box_start.x << " " << box_start.y << " " << box_start.z << "\n"
          << "# box_end: " << box_end.x << " " << box_end.y << " " << box_end.z << "\n";

    d_out << "ITEM: TIMESTEP\n"
          << accumulated_ions << "\n"
          << "ITEM: NUMBER OF ATOMS\n"
          << surv_count << "\n"
          << "ITEM: BOX BOUNDS ff pp pp\n"
          << std::fixed << std::setprecision(8)
          << box_start.x << " " << box_end.x << "\n"
          << box_start.y << " " << box_end.y << "\n"
          << box_start.z << " " << box_end.z << "\n"
          << "ITEM: ATOMS id x y z radius x_init y_init z_init r_init n_survived_int n_survived_vac\n";

    int new_id_1based = 0;
    for (size_t i = 0; i < seeds.size(); ++i) {
        const auto& s = seeds[i];
        int mapped_id = -1;
        if (s.is_active) {
            mapped_id = ++new_id_1based;
            s_out << std::fixed << std::setprecision(8)
                  << s.pos.x << " " << s.pos.y << " " << s.pos.z << " " << s.radius << "\n";
            e_out << mapped_id << " "
                  << std::fixed << std::setprecision(6)
                  << s.euler_deg.x << " " << s.euler_deg.y << " " << s.euler_deg.z << "\n";
            d_out << s.id << " "
                  << std::fixed << std::setprecision(8)
                  << s.pos.x << " " << s.pos.y << " " << s.pos.z << " " << s.radius << " "
                  << s.initial_pos.x << " " << s.initial_pos.y << " " << s.initial_pos.z << " " << s.initial_radius << " "
                  << grain_int_counts[i] << " " << grain_vac_counts[i] << "\n";
        }
        double delta_r = s.radius - s.initial_radius;
        m_out << mapped_id << " " << s.id << " " << (s.is_active ? 1 : 0) << " "
              << std::fixed << std::setprecision(6)
              << s.pos.x << " " << s.pos.y << " " << s.pos.z << " "
              << s.initial_radius << " " << s.radius << " " << delta_r << " " << s.weight << " "
              << s.euler_deg.x << " " << s.euler_deg.y << " " << s.euler_deg.z << "\n";
    }
}
