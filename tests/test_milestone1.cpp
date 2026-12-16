#include "../src/target/PolyCrystalTopology.hpp"
#include "../src/target/GrainBoundaryStateRegistry.hpp"
#include "../src/target/PolycrystallineTarget.hpp"
#include "../src/core/SimulationConfig.hpp"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cmath>

static void require_true(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "TEST FAILURE: " << msg << std::endl;
        std::exit(1);
    }
}

void test_matrix_and_euler() {
    std::cout << "[Test 1] Testing Euler rotation matrix and cubic symmetry..." << std::endl;

    // Test Identity
    Matrix3x3 I = Matrix3x3::identity();
    assert(std::abs(I.trace() - 3.0) < 1e-9);

    PolyCrystalTopology topo;
    bool ok = topo.load_from_files(
        "SUPPORT/multiphase_FeCu.seed", 
        "SUPPORT/multiphase_FeCu.euler", 
        1.5, 5.0, 12.0
    );
    assert(ok);
    assert(topo.num_grains() == 104);

    // Verify all 104 rotation matrices are orthonormal
    for (int i = 0; i < topo.num_grains(); ++i) {
        const auto& s = topo.get_seed(i);
        Matrix3x3 prod = s.R_g * s.R_g_inv;
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                double expected = (r == c) ? 1.0 : 0.0;
                assert(std::abs(prod.m[r][c] - expected) < 1e-6);
            }
        }
    }

    // Verify misorientations for mode=low_angle
    double max_mis = 0.0;
    int sampled = 0;
    for (int i = 0; i < 10; ++i) {
        for (int j = i + 1; j < 10; ++j) {
            double mis = topo.get_misorientation_deg(i, j);
            if (mis > max_mis) max_mis = mis;
            sampled++;
        }
    }
    std::cout << "  Sampled " << sampled << " grain pairs. Max misorientation: " << max_mis << " deg." << std::endl;
    // For low-angle dataset, neighboring misorientations should be small (< 25 deg)
    assert(max_mis < 25.0);
    std::cout << "  Euler & Orthonormality tests PASSED." << std::endl;
}

void test_sparse_active_patches() {
    std::cout << "[Test 2] Testing Sparse Active Patch Registry..." << std::endl;
    PolyCrystalTopology topo;
    topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);

    int num_patches = topo.get_num_patches();
    std::cout << "  Active patches count: " << num_patches << " (32-bit uint32 index)" << std::endl;
    assert(num_patches > 0);

    GrainBoundaryStateRegistry reg;
    reg.initialize_from_topology(topo);
    assert(reg.num_patches() == num_patches);

    // Test defect absorption and self-healing
    uint32_t test_pid = 0;
    reg.absorb_interstitial_to_patch(test_pid, 5);
    assert(reg.get_patch(test_pid).N_I_abs == 5);
    assert(reg.get_patch(test_pid).N_V_abs == 0);

    // Self-healing: absorbing 3 vacancies should annihilate with 3 interstitials
    reg.absorb_vacancy_to_patch(test_pid, 3);
    assert(reg.get_patch(test_pid).N_I_abs == 2);
    assert(reg.get_patch(test_pid).N_V_abs == 0);

    // Absorbing 4 more vacancies: 2 annihilate with remaining 2 interstitials, 2 remain as vacancies
    reg.absorb_vacancy_to_patch(test_pid, 4);
    assert(reg.get_patch(test_pid).N_I_abs == 0);
    assert(reg.get_patch(test_pid).N_V_abs == 2);

    std::cout << "  Defect absorption & self-healing tests PASSED." << std::endl;
}

void test_volume_conservation_and_dissolution() {
    std::cout << "[Test 3] Testing Volume Conservation, Negative-Radicand Guard & Post-Dissolution Idempotency..." << std::endl;
    PolyCrystalTopology topo;
    topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);

    GrainBoundaryStateRegistry reg;
    reg.initialize_from_topology(topo);

    std::vector<double> delta_r2;
    std::vector<int> dissolved;
    double max_delta_r_A = 0.0;
    double atomic_vol = 11.77; // BCC Fe atomic volume in A^3
    double a0 = 2.866;
    double r_min_dissolution = 2.0 * a0;

    reg.calculate_weight_perturbations(topo, atomic_vol, 1.0, a0, r_min_dissolution, delta_r2, dissolved, &max_delta_r_A);
    require_true(delta_r2.size() == static_cast<size_t>(topo.num_grains()), "delta_r2 size mismatch");
    require_true(max_delta_r_A == 0.0, "Initial max_delta_r_A must be 0");

    // Find a patch touching grain 0 (where grain_i == 0 < grain_j, so positive N_I shrinks grain 0)
    uint32_t g0_pid = INVALID_PATCH_ID;
    for (const auto& p : reg.get_patches()) {
        if (p.grain_i == 0) {
            g0_pid = p.patch_id;
            break;
        }
    }
    require_true(g0_pid != INVALID_PATCH_ID, "Expected at least one patch with grain_i == 0");

    // Set grain 0 radius to 3.0 * a0 and inject enough interstitials to drive new_r2 < 0 (negative radicand test)
    topo.get_seed(0).radius = 3.0 * a0;
    topo.get_seed(0).weight = (3.0 * a0) * (3.0 * a0);
    const int injected_I = 500;
    reg.absorb_interstitial_to_patch(g0_pid, injected_I);

    reg.calculate_weight_perturbations(topo, atomic_vol, 1.0, a0, r_min_dissolution, delta_r2, dissolved, &max_delta_r_A);
    require_true(!std::isnan(max_delta_r_A), "max_delta_r_A must not be NaN when new_r2 < 0");
    require_true(max_delta_r_A >= 0.25 * a0, "max_delta_r_A must exceed 0.25 * a0 displacement threshold");
    bool found_0 = false;
    for (int g : dissolved) {
        if (g == 0) found_0 = true;
    }
    require_true(found_0, "Grain 0 must trigger dissolution gate");

    reg.apply_weight_perturbations(topo, delta_r2, dissolved);
    require_true(!topo.get_seed(0).is_active, "Grain 0 must be marked inactive after dissolution");
    require_true(reg.get_total_absorbed_interstitials() == injected_I, "Dissolution defect transfer must conserve total absorbed I");

    // Post-dissolution idempotency check: with zero new defect flux, next step must see zero perturbation
    reg.calculate_weight_perturbations(topo, atomic_vol, 1.0, a0, r_min_dissolution, delta_r2, dissolved, &max_delta_r_A);
    require_true(dissolved.empty(), "No additional grains should dissolve without new flux");
    require_true(max_delta_r_A < 1e-9, "Post-dissolution zero-flux step must have max_delta_r_A == 0 (no dead-facet reversal or double counting)");
    for (size_t g = 0; g < delta_r2.size(); ++g) {
        require_true(std::abs(delta_r2[g]) < 1e-9, "Post-dissolution zero-flux delta_r2[g] must be 0");
    }

    std::cout << "  Grain Dissolution Gate, Negative-Radicand Guard & Post-Dissolution Idempotency verified." << std::endl;
}

void test_boundary_exclusion_gate() {
    std::cout << "[Test 4] Testing PolycrystallineTarget Boundary Exclusion Gate..." << std::endl;
    SimulationConfig config;
    config.gb_voxel_size_A = 1.5;
    config.gb_thickness_A = 5.0;
    config.gb_patch_size_A = 12.0;

    PolycrystallineTarget target(26, 55.845, 7.874, config, "SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler");

    // Sample particle at grain center
    const auto& seed0 = target.get_topology().get_seed(0);
    Particle p(26, 55.845, 1000.0, seed0.pos, Vector3D{1.0, 0.0, 0.0});

    auto partners = target.get_collision_partners(p, 100.0, 2.0);
    assert(!partners.empty());

    // Verify that every valid collision partner has atom_pos belonging to the current grain
    for (const auto& cp : partners) {
        if (cp.is_empty_step) continue;
        PolyVoxel vox = target.get_topology().get_voxel_at(cp.atom_pos);
        assert(vox.grain_id == 0);
    }
    std::cout << "  Domain ownership & Boundary Exclusion Gate tests PASSED." << std::endl;
}

void test_euler_id_remapping() {
    std::cout << "[Test 5] Testing 1-based and non-sequential sorted .euler ID remapping..." << std::endl;

    // 1. Verify 1-based Poly.euler (1..122) maps cleanly onto seeds[0..121]
    PolyCrystalTopology topo_poly;
    bool ok_poly = topo_poly.load_from_files(
        "Testing/CumulativeBenchmark/Poly.seed",
        "Testing/CumulativeBenchmark/Poly.euler",
        1.5, 5.0, 12.0
    );
    require_true(ok_poly, "Failed to load 1-based Poly.seed/Poly.euler");
    require_true(topo_poly.num_grains() == 122, "Poly.seed expected 122 grains");
    const auto& g0 = topo_poly.get_seed(0);
    const auto& g121 = topo_poly.get_seed(121);
    require_true(std::abs(g0.euler_deg.x - (-60.071272)) < 1e-6, "Poly g0 euler.x mismatch");
    require_true(std::abs(g0.euler_deg.y - 46.981918) < 1e-6, "Poly g0 euler.y mismatch");
    require_true(std::abs(g0.euler_deg.z - (-148.564885)) < 1e-6, "Poly g0 euler.z mismatch");
    require_true(std::abs(g121.euler_deg.x - (-35.038727)) < 1e-6, "Poly g121 euler.x mismatch");
    require_true(std::abs(g121.euler_deg.y - 81.059125) < 1e-6, "Poly g121 euler.y mismatch");
    require_true(std::abs(g121.euler_deg.z - (-158.093515)) < 1e-6, "Poly g121 euler.z mismatch");

    // 2. Verify unsorted, gapped, non-sequential IDs (with negative and large gaps) sort & re-index identically
    PolyCrystalTopology topo_ref;
    bool ok_ref = topo_ref.load_from_files(
        "SUPPORT/multiphase_FeCu.seed",
        "SUPPORT/multiphase_FeCu.euler",
        1.5, 5.0, 12.0
    );
    require_true(ok_ref, "Failed to load reference multiphase_FeCu topology");
    int n = topo_ref.num_grains();
    require_true(n == 104, "Reference multiphase_FeCu expected 104 grains");

    const std::string tmp_euler = "Testing/Temporary/test_nonseq_remapped.euler";
    {
        std::ofstream fout(tmp_euler);
        require_true(fout.is_open(), "Failed to open temporary test_nonseq_remapped.euler for writing");
        fout << "  # Indented comment should be ignored\n\n";
        fout << std::setprecision(12);
        // Emit rows in interleaved order with gapped IDs (e.g. -50, -33, ..., preserving rank order)
        for (int k = 0; k < n; ++k) {
            int idx = (k * 37) % n; // gcd(37, 104) == 1 -> permutation of 0..103
            int nonseq_id = idx * 17 - 50;
            const auto& ang = topo_ref.get_seed(idx).euler_deg;
            fout << nonseq_id << " " << ang.x << " " << ang.y << " " << ang.z << "\n";
        }
    }

    PolyCrystalTopology topo_nonseq;
    bool ok_nonseq = topo_nonseq.load_from_files("SUPPORT/multiphase_FeCu.seed", tmp_euler, 1.5, 5.0, 12.0);
    std::remove(tmp_euler.c_str());
    require_true(ok_nonseq, "Failed to load unsorted non-sequential .euler");
    require_true(topo_nonseq.num_grains() == n, "Non-sequential .euler grain count mismatch");

    for (int i = 0; i < n; ++i) {
        const auto& a = topo_ref.get_seed(i);
        const auto& b = topo_nonseq.get_seed(i);
        require_true(std::abs(a.euler_deg.x - b.euler_deg.x) < 1e-6, "Non-seq euler.x mismatch");
        require_true(std::abs(a.euler_deg.y - b.euler_deg.y) < 1e-6, "Non-seq euler.y mismatch");
        require_true(std::abs(a.euler_deg.z - b.euler_deg.z) < 1e-6, "Non-seq euler.z mismatch");
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                require_true(std::abs(a.R_g.m[r][c] - b.R_g.m[r][c]) < 1e-6, "Non-seq R_g mismatch");
            }
        }
    }

    // 3. Verify 1-based POLY_30.euler (1..413) matches 0-based POLY_30_0based.euler (0..412) across all 413 grains
    PolyCrystalTopology topo_p30_1;
    bool ok_p30_1 = topo_p30_1.load_from_files(
        "Testing/CumulativeBenchmark/POLY_30.seed",
        "Testing/CumulativeBenchmark/POLY_30.euler",
        1.5, 5.0, 12.0
    );
    PolyCrystalTopology topo_p30_0;
    bool ok_p30_0 = topo_p30_0.load_from_files(
        "Testing/CumulativeBenchmark/POLY_30.seed",
        "Testing/CumulativeBenchmark/POLY_30_0based.euler",
        1.5, 5.0, 12.0
    );
    require_true(ok_p30_1 && ok_p30_0, "Failed to load POLY_30 1-based / 0-based datasets");
    require_true(topo_p30_1.num_grains() == 413 && topo_p30_0.num_grains() == 413, "POLY_30 expected 413 grains");
    for (int i = 0; i < 413; ++i) {
        const auto& a = topo_p30_1.get_seed(i);
        const auto& b = topo_p30_0.get_seed(i);
        require_true(std::abs(a.euler_deg.x - b.euler_deg.x) < 1e-12, "POLY_30 euler.x mismatch");
        require_true(std::abs(a.euler_deg.y - b.euler_deg.y) < 1e-12, "POLY_30 euler.y mismatch");
        require_true(std::abs(a.euler_deg.z - b.euler_deg.z) < 1e-12, "POLY_30 euler.z mismatch");
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                require_true(std::abs(a.R_g.m[r][c] - b.R_g.m[r][c]) < 1e-12, "POLY_30 R_g mismatch");
            }
        }
    }

    std::cout << "  1-based & non-sequential sorted .euler remapping tests PASSED." << std::endl;
}

void test_uint32_patch_id_beyond_uint16() {
    std::cout << "[Test 6] Testing 90 nm x 90 nm x 90 nm uint32_t patch_id scaling (> 65535 patches)..." << std::endl;

    const std::string tmp_seed = "Testing/Temporary/test_90nm_1000g.seed";
    const std::string tmp_euler = "Testing/Temporary/test_90nm_1000g.euler";
    {
        std::ofstream sf(tmp_seed);
        std::ofstream ef(tmp_euler);
        require_true(sf.is_open() && ef.is_open(), "Failed to create temporary 90nm 1000-grain test files");
        sf << "# box_start: 0.0 0.0 0.0\n";
        sf << "# box_end: 900.0 900.0 900.0\n";

        int gid = 0;
        const double step = 90.0; // 10x10x10 grains = 1000 grains across 900 A (90 nm) cube
        for (int ix = 0; ix < 10; ++ix) {
            for (int iy = 0; iy < 10; ++iy) {
                for (int iz = 0; iz < 10; ++iz) {
                    uint32_t h = static_cast<uint32_t>(gid) * 2654435761u + 1013904223u;
                    auto next_u = [&h]() {
                        h ^= h << 13;
                        h ^= h >> 17;
                        h ^= h << 5;
                        return static_cast<double>(h & 0xFFFFu) / 65535.0;
                    };
                    double jx = (next_u() - 0.5) * 44.0;
                    double jy = (next_u() - 0.5) * 44.0;
                    double jz = (next_u() - 0.5) * 44.0;
                    double x = std::fmod((ix + 0.5) * step + jx + 900.0, 900.0);
                    double y = std::fmod((iy + 0.5) * step + jy + 900.0, 900.0);
                    double z = std::fmod((iz + 0.5) * step + jz + 900.0, 900.0);
                    double r = 43.0 + next_u() * 4.0;
                    sf << x << " " << y << " " << z << " " << r << "\n";
                    ef << gid << " " << (next_u() * 180.0) << " " << (next_u() * 90.0) << " " << (next_u() * 180.0) << "\n";
                    ++gid;
                }
            }
        }
    }

    PolyCrystalTopology topo;
    bool ok = topo.load_from_files(tmp_seed, tmp_euler, 1.5, 5.0, 12.0);
    std::remove(tmp_seed.c_str());
    std::remove(tmp_euler.c_str());

    require_true(ok, "Failed to load 90nm 1000-grain topology");
    require_true(topo.num_grains() == 1000, "Expected 1000 grains in 90nm test");
    int num_patches = topo.get_num_patches();
    std::cout << "  90 nm (1000 grains) active patches count: " << num_patches << std::endl;
    require_true(num_patches > 65535, "Expected > 65535 patches to exercise uint32_t patch_id past uint16 limit");

    GrainBoundaryStateRegistry reg;
    reg.initialize_from_topology(topo);
    require_true(reg.num_patches() == num_patches, "Registry patch count mismatch above 65535");

    const auto& infos = topo.get_patch_infos();
    require_true(static_cast<int>(infos.size()) == num_patches, "patch_infos size mismatch");

    uint32_t hi_pid = static_cast<uint32_t>(num_patches - 1);
    require_true(hi_pid > 65535u, "Expected hi_pid > 65535");
    require_true(infos[hi_pid].patch_id == hi_pid, "High-index AnalyticalPatchInfo.patch_id mismatch");
    require_true(reg.get_patch(hi_pid).patch_id == hi_pid, "High-index GBPatchState.patch_id mismatch");

    uint32_t resolved = topo.resolve_patch_id(infos[hi_pid].grain_i, infos[hi_pid].grain_j, infos[hi_pid].centroid);
    require_true(resolved != INVALID_PATCH_ID && resolved < static_cast<uint32_t>(num_patches),
                 "High-index resolve_patch_id returned invalid ID");

    // Verify defect absorption, self-healing, and sink efficiency at patch_id > 65535 without uint16 truncation
    reg.absorb_interstitial_to_patch(hi_pid, 5);
    reg.absorb_vacancy_to_patch(hi_pid, 2);
    require_true(reg.get_patch(hi_pid).N_I_abs == 3, "High-index patch SIA count mismatch");
    require_true(reg.get_patch(hi_pid).N_V_abs == 0, "High-index patch vacancy self-healing mismatch");
    require_true(reg.get_sink_efficiency(hi_pid) <= 1.0 && reg.get_sink_efficiency(hi_pid) >= 0.0,
                 "High-index sink efficiency out of range");

    // Verify sentinel separation at grain 0 center (deep bulk -> INVALID_PATCH_ID)
    PolyVoxel bulk_vox = topo.get_voxel_at(topo.get_seed(0).pos);
    require_true(!bulk_vox.is_gb_voxel && bulk_vox.patch_id == INVALID_PATCH_ID,
                 "Deep bulk voxel expected INVALID_PATCH_ID");

    std::cout << "  90 nm uint32_t patch_id scaling (> 65535 patches) PASSED." << std::endl;
}

void test_multilayer_depth_tiling_exactness() {
    std::cout << "[Test 7] Testing +X Multilayer Depth Tiling (1,239 grains) & Spatial-Culled Laguerre Exactness..." << std::endl;
    PolyCrystalTopology topo;
    bool ok = topo.load_from_files(
        "Testing/CumulativeBenchmark/POLY_30.seed",
        "Testing/CumulativeBenchmark/POLY_30.euler",
        1.5, 5.0, 12.0,
        1.0, -1.0,
        3, false
    );
    require_true(ok, "Failed to load 3x depth-tiled POLY_30");
    require_true(topo.num_grains() == 413 * 3, "Expected 1,239 grains for tile_x=3");
    Vector3D bs = topo.get_box_start();
    Vector3D be = topo.get_box_end();
    Vector3D sz = topo.get_box_size();
    require_true(std::abs(sz.x - 900.0) < 1e-6 && std::abs(sz.y - 300.0) < 1e-6 && std::abs(sz.z - 300.0) < 1e-6,
                 "Expected 900x300x300 box_size for tile_x=3");
    require_true(topo.get_patch_size() <= 12.5, "Lateral patch_size should remain anchored to Y/Z (<= 12.5 A)");

    // Brute-force Laguerre verification across 500 random 3D positions spanning all 3 depth layers
    uint64_t rng = 0x123456789ABCDEF0ULL;
    auto next_u = [&]() -> double {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return static_cast<double>((rng * 0x2545F4914F6CDD1DULL) >> 11) / static_cast<double>(1ULL << 53);
    };

    const auto& seeds = topo.get_seeds();
    for (int k = 0; k < 500; ++k) {
        Vector3D p{
            bs.x + next_u() * sz.x,
            bs.y + next_u() * sz.y,
            bs.z + next_u() * sz.z
        };
        int exact_g = 0;
        double best_pow = 1e30;
        for (int s = 0; s < topo.num_grains(); ++s) {
            if (!seeds[s].is_active) continue;
            Vector3D d = topo.apply_pbc_displacement(p, seeds[s].pos);
            double pd = d.length_squared() - seeds[s].weight;
            if (pd < best_pow) {
                best_pow = pd;
                exact_g = s;
            }
        }
        PolyVoxel v = topo.get_voxel_at(p);
        require_true(v.grain_id == static_cast<uint16_t>(exact_g),
                     "Spatial-culled get_voxel_at grain_id must match brute-force Laguerre ownership exactly");
    }

    // Verify independent patch IDs across distinct depth layers at same lateral (Y, Z)
    PolyVoxel v_layer0 = topo.get_voxel_at({150.0, 150.0, 150.0});
    PolyVoxel v_layer1 = topo.get_voxel_at({450.0, 150.0, 150.0});
    PolyVoxel v_layer2 = topo.get_voxel_at({750.0, 150.0, 150.0});
    require_true(v_layer0.grain_id != v_layer1.grain_id && v_layer1.grain_id != v_layer2.grain_id,
                 "Depth layers must map to distinct independent grain IDs");
    require_true((v_layer1.grain_id - v_layer0.grain_id) == 413 && (v_layer2.grain_id - v_layer1.grain_id) == 413,
                 "Corresponding points across tiled layers should offset by N_0=413 grains");

    std::cout << "  +X Multilayer Depth Tiling (1,239 grains) & Spatial-Culled Laguerre Exactness PASSED." << std::endl;
}

int main() {
    std::cout << "=================================================" << std::endl;
    std::cout << "Running BCA Simulator - Milestone 1 Verifications" << std::endl;
    std::cout << "=================================================" << std::endl;

    test_matrix_and_euler();
    test_sparse_active_patches();
    test_volume_conservation_and_dissolution();
    test_boundary_exclusion_gate();
    test_euler_id_remapping();
    test_uint32_patch_id_beyond_uint16();
    test_multilayer_depth_tiling_exactness();

    std::cout << "=================================================" << std::endl;
    std::cout << "ALL MILESTONE 1 TESTS PASSED SUCCESSFULLY!" << std::endl;
    std::cout << "=================================================" << std::endl;
    return 0;
}
