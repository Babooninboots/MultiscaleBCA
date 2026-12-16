#pragma once

#include "../core/Vector3D.hpp"
#include <vector>
#include <string>
#include <cmath>
#include <cstdint>
#include <array>
#include <memory>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// 3x3 Matrix for 3D crystallographic frame rotations
struct Matrix3x3 {
    double m[3][3]{
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0}
    };

    Matrix3x3() = default;

    static Matrix3x3 identity() {
        return Matrix3x3();
    }

    Matrix3x3 transpose() const {
        Matrix3x3 res;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                res.m[i][j] = m[j][i];
            }
        }
        return res;
    }

    Matrix3x3 operator*(const Matrix3x3& o) const {
        Matrix3x3 res;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                res.m[i][j] = m[i][0] * o.m[0][j] + m[i][1] * o.m[1][j] + m[i][2] * o.m[2][j];
            }
        }
        return res;
    }

    Vector3D operator*(const Vector3D& v) const {
        return {
            m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
            m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z
        };
    }

    double trace() const {
        return m[0][0] + m[1][1] + m[2][2];
    }
};

class PersistentDefectRegistry;

inline constexpr uint16_t INVALID_GRAIN_ID = 0xFFFFu;
inline constexpr uint32_t INVALID_PATCH_ID = 0xFFFFFFFFu;

// Compact 12-byte spatial query representation (returned on-the-fly by Voxel-Free Analytical Laguerre-Voronoi)
struct PolyVoxel {
    uint16_t grain_id{0};               // Current grain ID
    uint16_t neighbor_grain_id{0xFFFF}; // Adjacent neighbor grain ID across boundary (0xFFFF if internal)
    uint32_t patch_id{INVALID_PATCH_ID}; // Sparse active patch index (INVALID_PATCH_ID if non-GB)
    uint8_t  is_gb_voxel : 1;           // 1 if within 0.5 * delta_GB of Laguerre dividing hyperplane
    uint8_t  gb_flags    : 7;           // Status flags (e.g. saturation, disorder)
    uint8_t  misorientation_q{0};       // Quantized misorientation angle (0-255 mapping 0 to 62.8 deg)

    double get_misorientation_deg() const {
        return (static_cast<double>(misorientation_q) / 255.0) * 62.8;
    }

    void set_misorientation_deg(double deg) {
        double clamped = std::clamp(deg, 0.0, 62.8);
        misorientation_q = static_cast<uint8_t>(std::round((clamped / 62.8) * 255.0));
    }
};

// Precomputed analytical Laguerre dividing hyperplane between grain i and neighbor j
struct LaguerreNeighborPlane {
    int neighbor_id{-1};
    Vector3D unit_normal{0.0, 0.0, 0.0}; // Outward normal n_ij = d_ij / ||d_ij|| from seed i toward seed j
    double plane_offset_A{0.0};          // Signed distance h_ij = (||d_ij||^2 + w_i - w_j) / (2 * ||d_ij||)
    double seed_dist_A{0.0};             // ||d_ij||
    uint8_t misorientation_q{0};         // Pre-quantized misorientation (0-255 -> 0-62.8 deg)
    bool is_true_facet{false};           // True if 2D clipped polygon on plane has positive area
};

struct GrainSeed {
    int id{0};
    Vector3D pos{0.0, 0.0, 0.0};
    Vector3D initial_pos{0.0, 0.0, 0.0};
    double radius{10.0};
    double initial_radius{10.0};
    double weight{100.0}; // r_i^2
    Vector3D euler_deg{0.0, 0.0, 0.0}; // phi1, Phi, phi2 in Bunge degrees
    Matrix3x3 R_g;     // Crystal to sample frame
    Matrix3x3 R_g_inv; // Sample to crystal frame (R_g^T)
    double d_g{20.0};  // Equivalent diameter = 2 * radius
    bool is_active{true}; // false if dissolved via Grain Dissolution Gate
    std::vector<int> neighbors;
    std::vector<LaguerreNeighborPlane> neighbor_planes; // Sorted by ascending plane_offset_A for Cauchy-Schwarz early exit
    double inradius_safe_A{0.0}; // min_j(h_ij) - 0.5 * delta_GB: ball radius guaranteed strictly inside grain interior
};

// Analytical metadata for a registered GB patch (replaces 3D voxel-counting in GrainBoundaryStateRegistry)
struct AnalyticalPatchInfo {
    uint32_t patch_id{INVALID_PATCH_ID};
    int grain_i{0};
    int grain_j{0};
    Vector3D centroid{0.0, 0.0, 0.0};
    double area_A2{144.0};
};

// Compact 4-byte cell in the fixed 64x64x64 (1 MB) triangle-inequality acceleration grid
struct SeedHintCell {
    uint16_t grain_id{0};
    uint8_t is_deep_interior{0}; // 1 if entire cell circumsphere is strictly > 0.5 * delta_GB inside grain_id
    uint8_t reserved{0};
};

struct RayCastResult {
    bool hit{false};
    double r_hit{0.0};
    uint16_t from_grain{0};
    uint16_t to_grain{0};
    uint32_t patch_id{INVALID_PATCH_ID};
    Vector3D hit_pos{0.0, 0.0, 0.0};
    Vector3D plane_normal{1.0, 0.0, 0.0};
};

struct NearestGBQueryResult {
    bool found{false};
    double d_offset_A{1e9};
    int grain_i{-1};
    int grain_j{-1};
    uint32_t patch_id{INVALID_PATCH_ID};
    Vector3D plane_normal{1.0, 0.0, 0.0};
    Vector3D projected_pos{0.0, 0.0, 0.0};
};

class PolyCrystalTopology {
public:
    PolyCrystalTopology() = default;

    // Load geometry from .seed and .euler files (with optional homothetic scaling and +X multilayer tiling)
    bool load_from_files(
        const std::string& seed_file, 
        const std::string& euler_file, 
        double voxel_size_A = 1.5, 
        double gb_thickness_A = 5.0,
        double patch_size_A = 12.0,
        double scale_factor = 1.0,
        double target_grain_size_A = -1.0,
        int tile_x = 1,
        bool shuffle_tile_orientations = false
    );

    // Build Voxel-Free Analytical Laguerre-Voronoi hyperplane graph and 64^3 acceleration grid
    void bake_voxel_grid();

    // Analytical 2D polygon-clipping sparse active patch registration (zero 3D voxels)
    void build_sparse_patch_registry();

    // O(1) analytical Laguerre query at arbitrary global Cartesian coordinates (with 3D PBC)
    PolyVoxel get_voxel_at(const Vector3D& pos) const;
    PolyVoxel get_voxel_at(double x, double y, double z) const;

    // Analytical Ray-Plane intersection against convex Laguerre polyhedron facets (O(|N(g)|), machine precision)
    RayCastResult trace_ray_for_gb(const Vector3D& origin, const Vector3D& dir, double max_dist) const;

    // O(|N(g)|) analytical Laguerre hyperplane normal distance and nearest patch query
    NearestGBQueryResult get_distance_to_nearest_gb(const Vector3D& pos) const;

    // Refresh analytical Laguerre hyperplanes and patches after Phase 4B weight perturbations
    void incremental_active_shells_rebake(const std::vector<int>& active_grain_ids);

    // Export surviving active grains to <prefix>.seed, 1-based contiguous <prefix>.euler,
    // <prefix>_grain_map.txt, and LAMMPS dump <prefix>_seed.dump (timestep = accumulated ions)
    void export_evolved_microstructure(
        const std::string& prefix = "evolved_poly",
        const PersistentDefectRegistry* defect_registry = nullptr,
        int64_t accumulated_ions = 0
    ) const;

    // Coordinate conversion utilities (3D periodic minimum image across X, Y, Z)
    Vector3D apply_pbc_displacement(const Vector3D& from, const Vector3D& to) const;

    // Resolve patch_id for facet (g1, g2) at wrapped position wpos
    uint32_t resolve_patch_id(int g1, int g2, const Vector3D& wpos) const;

    // Accessors
    const std::vector<GrainSeed>& get_seeds() const { return seeds; }
    std::vector<GrainSeed>& get_seeds() { return seeds; }
    const GrainSeed& get_seed(int id) const { return seeds.at(id); }
    GrainSeed& get_seed(int id) { return seeds.at(id); }
    int num_grains() const { return static_cast<int>(seeds.size()); }
    int num_active_grains() const;
    double get_mean_grain_diameter_A() const;

    Vector3D get_box_start() const { return box_start; }
    Vector3D get_box_end() const { return box_end; }
    Vector3D get_box_size() const { return box_size; }
    double get_voxel_size() const { return voxel_size; }
    double get_gb_thickness() const { return gb_thickness; }
    double get_patch_size() const { return effective_patch_size; }
    int get_num_patches() const { return num_patches; }

    int get_nx() const { return nx; }
    int get_ny() const { return ny; }
    int get_nz() const { return nz; }

    double get_misorientation_deg(int g1, int g2) const;

    const std::unordered_map<uint64_t, uint32_t>& get_patch_map() const { return patch_map; }
    const std::vector<AnalyticalPatchInfo>& get_patch_infos() const { return patch_infos; }

private:
    static constexpr uint32_t MAX_ACTIVE_PATCHES = 0x7FFFFFFEu; // Safe signed-int and 32-bit sentinel bound

    Vector3D box_start{0.0, 0.0, 0.0};
    Vector3D box_end{300.0, 300.0, 300.0};
    Vector3D box_size{300.0, 300.0, 300.0};
    double voxel_size{1.5};
    double gb_thickness{5.0};
    double patch_size{12.0};
    double effective_patch_size{12.0};
    int num_patches{0};

    int nx{200}, ny{200}, nz{200};
    int coarse_nx{25}, coarse_ny{25}, coarse_nz{25};

    std::vector<GrainSeed> seeds;
    std::vector<AnalyticalPatchInfo> patch_infos;
    std::unordered_map<uint64_t, uint32_t> patch_map;
    std::unordered_map<uint32_t, std::vector<uint32_t>> facet_to_patches;
    std::unordered_map<uint32_t, uint8_t> misorientation_cache;

    int hint_nx{64}, hint_ny{64}, hint_nz{64};
    std::vector<SeedHintCell> seed_hint_grid;

    inline int hint_index(int hx, int hy, int hz) const {
        return (hx * hint_ny + hy) * hint_nz + hz;
    }

    // 24 Cubic crystal symmetry rotation matrices
    static std::vector<Matrix3x3> cubic_symmetry_matrices;
    static void init_cubic_symmetry();

    // Helper: Euler angles to Bunge rotation matrix
    static Matrix3x3 euler_to_matrix(double phi1_deg, double Phi_deg, double phi2_deg);

    // Find owner grain for wrapped position wpos starting from hint grain
    int find_owner_grain(const Vector3D& wpos, int hint_grain) const;
};
