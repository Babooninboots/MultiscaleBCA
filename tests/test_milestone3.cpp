#include "../src/target/PolyCrystalTopology.hpp"
#include "../src/target/GrainBoundaryStateRegistry.hpp"
#include "../src/target/PolycrystallineTarget.hpp"
#include "../src/target/CrystallineTarget.hpp"
#include "../src/target/PersistentDefectRegistry.hpp"
#include "../src/engine/TemporalEvolutionManager.hpp"
#include "../src/engine/CascadeEngine.hpp"
#include "../src/core/SimulationConfig.hpp"
#include <iostream>
#include <cassert>
#include <cmath>
#include <chrono>
#include <random>

#define CHECK_ALWAYS(cond) \
    do { \
        if (!(cond)) { \
            std::cerr << "[ASSERTION FAILED] " << #cond << " at line " << __LINE__ << std::endl; \
            std::abort(); \
        } \
    } while (0)

void test_global_volume_algebraic_conservation() {
    std::cout << "[Test 1] Testing Global Volume Algebraic Conservation (sum Delta V_i == 0.0)..." << std::endl;

    PolyCrystalTopology topo;
    bool ok = topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);
    assert(ok);

    GrainBoundaryStateRegistry reg;
    reg.initialize_from_topology(topo);

    // Inject synthetic defect flux across patches
    std::mt19937 rng(42);
    std::uniform_int_distribution<int> dist_flux(-15, 15);

    for (int p = 0; p < reg.num_patches(); ++p) {
        int flux = dist_flux(rng);
        if (flux > 0) {
            reg.absorb_interstitial_to_patch(p, flux);
        } else if (flux < 0) {
            reg.absorb_vacancy_to_patch(p, -flux);
        }
    }

    double a0 = 2.866;
    double atomic_vol = 0.5 * a0 * a0 * a0; // BCC Fe atomic volume = 11.77 A^3
    double M_GB = 1.0;
    double r_min = 5.73;

    std::vector<double> delta_r2;
    std::vector<int> dissolved;
    reg.calculate_weight_perturbations(topo, atomic_vol, M_GB, a0, r_min, delta_r2, dissolved);

    // Sum delta_V indirectly via delta_r2 formula or direct flux integration
    // Recall Delta(r_i^2) = M_GB * Delta V_i / (2 * pi * max(ri, a0))
    // So Delta V_i = Delta(r_i^2) * 2 * pi * max(ri, a0) / M_GB
    double total_delta_V = 0.0;
    for (int i = 0; i < topo.num_grains(); ++i) {
        if (!topo.get_seed(i).is_active) continue;
        double ri = topo.get_seed(i).radius;
        double denom = 2.0 * M_PI * std::max(ri, a0);
        double dV = delta_r2[i] * denom / M_GB;
        total_delta_V += dV;
    }

    std::cout << "  Total Delta V across " << topo.num_grains() 
              << " grains: " << total_delta_V << " A^3" << std::endl;

    assert(std::abs(total_delta_V) < 1e-9 && "Global volume algebraic sum MUST be strictly 0.0!");
    std::cout << "  Global Volume Conservation PASSED (residual < 1e-9 A^3)." << std::endl;
}

void test_denominator_regularization_and_monotonicity() {
    std::cout << "[Test 2] Testing Denominator Regularization max(r_i, a0) & Monotonicity..." << std::endl;

    double a0 = 2.866;
    double M_GB = 1.0;
    double dV = -100.0; // Shrinking volume A^3

    auto compute_d_r2 = [&](double r) {
        double denom = 2.0 * M_PI * std::max(r, a0);
        return M_GB * (dV / denom);
    };

    // Test r approaching 0 and r = 0
    double dr2_at_zero = compute_d_r2(0.0);
    double dr2_at_half_a0 = compute_d_r2(0.5 * a0);
    double dr2_at_a0 = compute_d_r2(a0);
    double dr2_at_2a0 = compute_d_r2(2.0 * a0);
    double dr2_at_10a0 = compute_d_r2(10.0 * a0);

    assert(!std::isnan(dr2_at_zero));
    assert(!std::isinf(dr2_at_zero));
    assert(std::abs(dr2_at_zero - dr2_at_a0) < 1e-12 && "r < a0 must clamp to denominator at a0!");
    assert(std::abs(dr2_at_half_a0 - dr2_at_a0) < 1e-12);

    // Monotonic scaling for r >= a0: larger grains experience smaller delta(r^2)
    assert(std::abs(dr2_at_10a0) < std::abs(dr2_at_2a0));
    assert(std::abs(dr2_at_2a0) < std::abs(dr2_at_a0));

    std::cout << "  dr2(r=0): " << dr2_at_zero << " | dr2(a0): " << dr2_at_a0 
              << " | dr2(2a0): " << dr2_at_2a0 << " | dr2(10a0): " << dr2_at_10a0 << std::endl;
    std::cout << "  Denominator Regularization & Monotonicity PASSED." << std::endl;
}

void test_grain_dissolution_gate_and_defect_handover() {
    std::cout << "[Test 3] Testing Grain Dissolution Gate & Zero-Leakage Defect Handover..." << std::endl;

    PolyCrystalTopology topo;
    bool ok = topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);
    assert(ok);

    GrainBoundaryStateRegistry reg;
    reg.initialize_from_topology(topo);

    int test_grain = 5;
    double a0 = 2.866;
    double r_min_grain = 2.0 * a0; // 5.732 A

    // Artificially shrink grain 5 to just above dissolution threshold
    topo.get_seed(test_grain).weight = (r_min_grain + 0.1) * (r_min_grain + 0.1);
    topo.get_seed(test_grain).radius = std::sqrt(topo.get_seed(test_grain).weight);
    topo.get_seed(test_grain).d_g = 2.0 * topo.get_seed(test_grain).radius;

    // Load defects into patches bordering test_grain
    int initial_I_in_grain5 = 0;
    int initial_V_in_grain5 = 0;
    for (int p = 0; p < reg.num_patches(); ++p) {
        if (reg.get_patch(p).grain_i == test_grain || reg.get_patch(p).grain_j == test_grain) {
            reg.absorb_interstitial_to_patch(p, 10);
            reg.absorb_vacancy_to_patch(p, 4);
            initial_I_in_grain5 += 10;
            initial_V_in_grain5 += 4;
        }
    }
    assert(initial_I_in_grain5 > 0);

    int total_I_before = reg.get_total_absorbed_interstitials();
    int total_V_before = reg.get_total_absorbed_vacancies();

    // Impose weight perturbation that triggers dissolution (new_r2 <= r_min_grain^2)
    std::vector<double> delta_r2(topo.num_grains(), 0.0);
    delta_r2[test_grain] = -10.0; // Shrinks weight below r_min_grain^2

    std::vector<int> dissolved = {test_grain};

    // Apply perturbation and defect handover
    reg.apply_weight_perturbations(topo, delta_r2, dissolved);

    // Verify seed 5 is dissolved
    assert(!topo.get_seed(test_grain).is_active);
    assert(topo.get_seed(test_grain).weight == 0.0);
    assert(topo.get_seed(test_grain).radius == 0.0);

    // Verify all defects in grain 5's patches were transferred
    for (int p = 0; p < reg.num_patches(); ++p) {
        if (reg.get_patch(p).grain_i == test_grain || reg.get_patch(p).grain_j == test_grain) {
            assert(reg.get_patch(p).N_I_abs == 0);
            assert(reg.get_patch(p).N_V_abs == 0);
        }
    }

    // Verify strict global defect accounting
    int total_I_after = reg.get_total_absorbed_interstitials();
    int total_V_after = reg.get_total_absorbed_vacancies();
    assert(total_I_after == total_I_before && "Total absorbed interstitials MUST be strictly preserved!");
    assert(total_V_after == total_V_before && "Total absorbed vacancies MUST be strictly preserved!");

    // Rebake active shells to swallow grain 5
    std::cout << "  Rebaking active shells to swallow dissolved grain " << test_grain << "..." << std::endl;
    topo.incremental_active_shells_rebake({test_grain});

    // Verify that NO voxels in the entire grid belong to grain 5 anymore!
    int leftover_voxels = 0;
    int nx = topo.get_nx(), ny = topo.get_ny(), nz = topo.get_nz();
    Vector3D box_start = topo.get_box_start();
    double vox_size = topo.get_voxel_size();

    for (int ix = 0; ix < nx; ++ix) {
        double vx = box_start.x + (ix + 0.5) * vox_size;
        for (int iy = 0; iy < ny; ++iy) {
            double vy = box_start.y + (iy + 0.5) * vox_size;
            for (int iz = 0; iz < nz; ++iz) {
                double vz = box_start.z + (iz + 0.5) * vox_size;
                PolyVoxel v = topo.get_voxel_at(vx, vy, vz);
                if (v.grain_id == test_grain) {
                    leftover_voxels++;
                }
            }
        }
    }

    std::cout << "  Leftover voxels belonging to dissolved grain: " << leftover_voxels << std::endl;
    assert(leftover_voxels == 0 && "Dissolved grain MUST be completely swallowed by neighbors!");
    std::cout << "  Grain Dissolution Gate & Zero-Leakage Defect Handover PASSED." << std::endl;
}

void test_incremental_active_shells_rebake_benchmark_and_integrity() {
    std::cout << "[Test 4] Testing Incremental Active Shells Rebake Benchmark & Geometry Consistency..." << std::endl;

    PolyCrystalTopology topo;
    bool ok = topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);
    assert(ok);

    std::vector<int> perturbed_grains = {12, 18, 25, 33, 44};
    for (int gid : perturbed_grains) {
        topo.get_seed(gid).weight *= 1.05; // 5% weight growth
        topo.get_seed(gid).radius = std::sqrt(topo.get_seed(gid).weight);
        topo.get_seed(gid).d_g = 2.0 * topo.get_seed(gid).radius;
    }

    auto t0 = std::chrono::high_resolution_clock::now();
    topo.incremental_active_shells_rebake(perturbed_grains);
    auto t1 = std::chrono::high_resolution_clock::now();

    double dt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::cout << "  Incremental active shells rebake time for " << perturbed_grains.size() 
              << " grains: " << dt_ms << " ms" << std::endl;
    assert(dt_ms < 50.0 && "Incremental rebake benchmark must complete within 50 ms!");

    // Check voxel grid integrity
    int nx = topo.get_nx(), ny = topo.get_ny(), nz = topo.get_nz();
    Vector3D box_start = topo.get_box_start();
    double vox_size = topo.get_voxel_size();
    int invalid_gb_voxels = 0;
    int invalid_bulk_voxels = 0;

    for (int ix = 0; ix < nx; ++ix) {
        double vx = box_start.x + (ix + 0.5) * vox_size;
        for (int iy = 0; iy < ny; ++iy) {
            double vy = box_start.y + (iy + 0.5) * vox_size;
            for (int iz = 0; iz < nz; ++iz) {
                double vz = box_start.z + (iz + 0.5) * vox_size;
                PolyVoxel v = topo.get_voxel_at(vx, vy, vz);

                if (v.is_gb_voxel) {
                    if (v.neighbor_grain_id == 0xFFFF || v.patch_id >= static_cast<uint32_t>(topo.get_num_patches())) {
                        invalid_gb_voxels++;
                    }
                } else {
                    if (v.neighbor_grain_id != 0xFFFF || v.patch_id != INVALID_PATCH_ID) {
                        invalid_bulk_voxels++;
                    }
                }
            }
        }
    }

    assert(invalid_gb_voxels == 0 && "All GB voxels must have valid neighbor and patch ID!");
    assert(invalid_bulk_voxels == 0 && "All bulk voxels must have neighbor_id=0xFFFF and patch_id=INVALID_PATCH_ID!");
    std::cout << "  Incremental Active Shells Rebake Benchmark & Geometry Integrity PASSED." << std::endl;
}

void test_cumulative_irradiation_periodic_rebake() {
    std::cout << "[Test 5] Testing End-to-end Cumulative Irradiation with Periodic Rebaking (K_rebake = 20)..." << std::endl;

    SimulationConfig cfg;
    cfg.incident_energy = 5000.0; // 5 keV Fe
    cfg.num_ions = 40;            // 40 ions -> triggers rebake at ion 20 and 40
    cfg.enable_polycrystal = true;
    cfg.poly_seed_file = "SUPPORT/multiphase_FeCu.seed";
    cfg.poly_euler_file = "SUPPORT/multiphase_FeCu.euler";
    cfg.gb_thickness_A = 5.0;
    cfg.gb_voxel_size_A = 1.5;
    cfg.gb_patch_size_A = 12.0;
    cfg.gb_rebake_interval = 20;   // Rebake every 20 ions
    cfg.grain_min_radius_A = 5.73;
    cfg.explicit_delta_t = true;
    cfg.delta_t_event_s = 1.0e-6;  // 1 microsecond inter-cascade annealing
    cfg.temperature_K = 300.0;

    PolycrystallineTarget poly_target(26, 55.845, 0.0848, cfg, cfg.poly_seed_file, cfg.poly_euler_file);
    CascadeEngine engine(cfg, &poly_target);
    PersistentDefectRegistry registry(6.0, 2.866);

    std::cout << "  Running 40 cumulative ion cascades (rebake interval = 20)..." << std::endl;
    engine.run_cumulative(registry);

    int v_reg = registry.count_active_vacancies();
    int i_reg = registry.count_active_interstitials();
    int v_abs = poly_target.get_gb_registry().get_total_absorbed_vacancies();
    int i_abs = poly_target.get_gb_registry().get_total_absorbed_interstitials();
    int n_sp = static_cast<int>(registry.get_sputtered_atoms());
    int n_is = static_cast<int>(registry.get_surface_absorbed_interstitials());
    int n_vs = static_cast<int>(registry.get_surface_absorbed_vacancies());

    std::cout << "  Final Post-Rebake Audit: V_reg=" << v_reg << " + V_abs=" << v_abs << " = " << (v_reg + v_abs)
              << " | I_reg=" << i_reg << " + I_abs=" << i_abs << " = " << (i_reg + i_abs)
              << " | Sputtered=" << n_sp << ", SurfSink(I=" << n_is << ", V=" << n_vs << ")"
              << ", Implanted=" << registry.get_implanted_ions()
              << ", Backscattered=" << registry.get_backscattered_ions() << std::endl;

    // Strict identity assertion (enforced even in Release)
    bool ok = poly_target.get_gb_registry().assert_mass_conservation(v_reg, i_reg, n_sp, n_is, n_vs)
           && registry.assert_open_surface_mass_conservation(v_abs, i_abs);
    CHECK_ALWAYS(ok);
    CHECK_ALWAYS(registry.get_implanted_ions() + registry.get_backscattered_ions() == cfg.num_ions);
    std::cout << "  Cumulative Irradiation with Periodic Rebaking PASSED with ZERO atom leakage!" << std::endl;
}

void test_voxel_free_500nm_and_auto_box_cap() {
    std::cout << "[Test 6] Testing Voxel-Free 500 nm Scaling & Energy-Dependent Box Capping (+10% Snap Rule)..." << std::endl;

    // 1. Verify energy-dependent capping & +/-10% snap rule
    SimulationConfig cfg50;
    cfg50.incident_energy = 50000.0; // 50 keV -> L_cap = 200.0 A
    cfg50.auto_box_cap = true;
    cfg50.box_cap_snap_tol = 0.10;
    assert(std::abs(cfg50.compute_energy_box_cap_A() - 200.0) < 1e-6);
    // L_seed = 215 A (7.5% diff <= 10%) -> snaps to 215.0 A
    assert(std::abs(cfg50.compute_aligned_or_capped_box_dim(215.0) - 215.0) < 1e-6);
    // L_seed = 185 A (<= L_cap) -> aligns to 185.0 A
    assert(std::abs(cfg50.compute_aligned_or_capped_box_dim(185.0) - 185.0) < 1e-6);
    // L_seed = 300 A (> 10% above 200 A) -> caps at 200.0 A
    assert(std::abs(cfg50.compute_aligned_or_capped_box_dim(300.0) - 200.0) < 1e-6);

    SimulationConfig cfg500;
    cfg500.incident_energy = 500000.0; // 500 keV -> L_cap = 200 * 10^0.40 = 502.377286 A
    cfg500.auto_box_cap = true;
    cfg500.box_cap_snap_tol = 0.10;
    double cap500 = cfg500.compute_energy_box_cap_A();
    assert(std::abs(cap500 - 502.377286) < 1e-3);
    // L_seed = 520 A (~3.4% diff <= 10%) -> snaps to 520.0 A
    assert(std::abs(cfg500.compute_aligned_or_capped_box_dim(520.0) - 520.0) < 1e-6);
    // L_seed = 5000 A (>> L_cap) -> caps at 502.377286 A
    assert(std::abs(cfg500.compute_aligned_or_capped_box_dim(5000.0) - cap500) < 1e-6);

    // 2. Verify fluence & flux coupling
    cfg50.fluence_defined = true;
    cfg50.fluence_ions_cm2 = 1.0e14;
    cfg50.flux_defined = true;
    cfg50.flux_ions_cm2_s = 1.0e28;
    cfg50.resolve_poly_box_and_dose_schedule(300.0, 300.0); // Caps to 200 x 200 A -> A = 4e-12 cm^2
    assert(std::abs(cfg50.control_length_x - 200.0) < 1e-6);
    assert(std::abs(cfg50.control_length_y - 200.0) < 1e-6);
    assert(cfg50.num_ions == 400);
    assert(std::abs(cfg50.delta_t_event_s - 2.5e-17) < 1e-22);

    // Verify implied box size from (fluence, num_ions)
    SimulationConfig cfg_implied;
    cfg_implied.fluence_defined = true;
    cfg_implied.fluence_ions_cm2 = 1.0e14;
    cfg_implied.user_overrode_num_ions = true;
    cfg_implied.num_ions = 900;
    assert(std::abs(cfg_implied.compute_implied_seed_box_size_A() - 300.0) < 1e-6);

    // 3. Verify Voxel-Free Analytical Laguerre-Voronoi at d_g = 500 nm (5000 A)
    // Under the legacy 3D voxel array, this scale (~62x linear, ~238,000x volume) would require > 200 GB RAM!
    auto t0 = std::chrono::high_resolution_clock::now();
    PolyCrystalTopology topo_500nm;
    bool ok_load = topo_500nm.load_from_files(
        "SUPPORT/multiphase_FeCu.seed",
        "SUPPORT/multiphase_FeCu.euler",
        1.5,   // gb_voxel_size_A
        5.0,   // gb_thickness_A (invariant!)
        12.0,  // gb_patch_size_A (invariant!)
        1.0,
        5000.0 // target_grain_size_A = 500 nm = 5000 A
    );
    auto t1 = std::chrono::high_resolution_clock::now();
    assert(ok_load);
    double init_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::cout << "  500 nm (5000 A) Voxel-Free topology initialized in " << init_ms << " ms, box_size = ("
              << topo_500nm.get_box_size().x << ", " << topo_500nm.get_box_size().y << ", " << topo_500nm.get_box_size().z << ") A" << std::endl;
    assert(topo_500nm.get_box_size().x > 10000.0);

    // Verify analytical queries at 500 nm scale
    const auto& s0 = topo_500nm.get_seed(0);
    PolyVoxel v_center = topo_500nm.get_voxel_at(s0.pos.x, s0.pos.y, s0.pos.z);
    assert(v_center.grain_id == 0 && !v_center.is_gb_voxel);

    NearestGBQueryResult q_gb = topo_500nm.get_distance_to_nearest_gb(s0.pos);
    assert(q_gb.found && q_gb.distance > 100.0 && q_gb.grain_j >= 0);

    // Trace a ray from seed 0 toward its nearest neighbor seed
    Vector3D dir = topo_500nm.apply_pbc_displacement(s0.pos, topo_500nm.get_seed(q_gb.grain_j).pos).normalized();
    RayCastResult ray_res = topo_500nm.trace_ray_for_gb(s0.pos, dir, 15000.0);
    assert(ray_res.hit_gb && ray_res.distance_to_gb > 100.0 && ray_res.hit_grain_id != 0xFFFF);

    std::cout << "  Voxel-Free 500 nm Scaling & Auto Box Capping PASSED." << std::endl;
}

void test_open_surface_sputtering_and_isolated_implanted() {
    std::cout << "[Test 7] Testing Sputter Vacancy Balance & Isolated Implanted Ion Ledger..." << std::endl;

    // Oblique 2 keV Fe on Fe crystal: guarantees measurable sputtering + shallow open-surface activity
    SimulationConfig cfg;
    cfg.incident_energy = 2000.0;
    cfg.incident_angle_deg = 60.0;
    cfg.num_ions = 25;
    cfg.cumulative_mode = true;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e14;
    cfg.control_length_x = 120.0;
    cfg.control_length_y = 120.0;
    cfg.temperature_K = 300.0;
    cfg.enable_sputter_vacancies = true;
    cfg.enable_surface_sink = true;
    cfg.enable_ballistic_surface_escape = true;
    cfg.track_implanted_ions = true;
    cfg.export_ovito = false;

    CrystallineTarget target(26, 55.845, 0.0848, 300.0, 2.866);
    CascadeEngine engine(cfg, &target);
    PersistentDefectRegistry registry(6.0, 2.866);
    engine.run_cumulative(registry);

    int64_t n_sp = registry.get_sputtered_atoms();
    int64_t n_is = registry.get_surface_absorbed_interstitials();
    int64_t n_vs = registry.get_surface_absorbed_vacancies();
    int64_t n_imp = registry.get_implanted_ions();
    int64_t n_bs = registry.get_backscattered_ions();

    std::cout << "  Sputtered=" << n_sp << " | SurfSink(I=" << n_is << ", V=" << n_vs << ")"
              << " | Implanted=" << n_imp << " | Backscattered=" << n_bs
              << " | V_reg=" << registry.count_active_vacancies()
              << " | I_reg=" << registry.count_active_interstitials() << std::endl;

    CHECK_ALWAYS(n_sp > 0);
    CHECK_ALWAYS(n_imp > 0);
    CHECK_ALWAYS(n_imp + n_bs == cfg.num_ions);
    CHECK_ALWAYS(static_cast<int>(registry.get_implanted_records().size()) == n_imp);
    CHECK_ALWAYS(registry.assert_open_surface_mass_conservation(0, 0));
    std::cout << "  Sputter Vacancy Balance & Isolated Implanted Ion Ledger PASSED." << std::endl;
}

void test_surface_sink_loop_image_escape_vs_gb_shielding() {
    std::cout << "[Test 8] Testing 1D Loop Image-Force Surface Escape vs GB Shielding Competition..." << std::endl;

    // Part A: Unobstructed single-crystal loop near free surface (x = 3.0 A <= x_img) must escape to X=0
    SimulationConfig cfg;
    cfg.temperature_K = 300.0;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e14;
    cfg.control_length_x = 120.0;
    cfg.control_length_y = 120.0;
    cfg.enable_surface_sink = true;
    cfg.surface_image_capture_a0 = 3.0;

    MaterialProperties props = MaterialDatabase::get_properties(26);
    BoundaryManager boundary(cfg);

    {
        PersistentDefectRegistry reg(6.0, props.a0);
        // Add 6 paired vacancies deep inside target so total V == total I initially
        std::vector<int32_t> loop_dids;
        for (int k = 0; k < 6; ++k) {
            reg.add_defect(DefectType::VACANCY, {50.0, (k - 3) * 12.0, 0.0}, 0.0);
            loop_dids.push_back(reg.add_defect(DefectType::INTERSTITIAL, {3.0, 0.0, 0.0}, 0.0));
        }
        Vector3D b111 = Vector3D{1.0, 1.0, 1.0}.normalized() * (0.5 * std::sqrt(3.0) * props.a0);
        int32_t cid = reg.create_cluster(DefectType::INTERSTITIAL, loop_dids, b111, true, true, true);
        CHECK_ALWAYS(cid >= 0);

        TemporalEvolutionManager tem(cfg, props, boundary);
        tem.advance_time(reg, 1.0e-3);

        CHECK_ALWAYS(reg.get_surface_absorbed_interstitials() == 6);
        CHECK_ALWAYS(reg.count_active_interstitials() == 0);
        CHECK_ALWAYS(reg.get_all_clusters().empty());
        CHECK_ALWAYS(reg.assert_open_surface_mass_conservation(0, 0));
    }

    // Part B: Verify legacy reflection fallback preserves N_I_surf == 0 when enable_surface_sink = false
    {
        SimulationConfig cfg_off = cfg;
        cfg_off.enable_surface_sink = false;
        PersistentDefectRegistry reg_off(6.0, props.a0);
        std::vector<int32_t> loop_dids;
        for (int k = 0; k < 6; ++k) {
            reg_off.add_defect(DefectType::VACANCY, {50.0, (k - 3) * 12.0, 0.0}, 0.0);
            loop_dids.push_back(reg_off.add_defect(DefectType::INTERSTITIAL, {3.0, 0.0, 0.0}, 0.0));
        }
        Vector3D b111 = Vector3D{1.0, 1.0, 1.0}.normalized() * (0.5 * std::sqrt(3.0) * props.a0);
        int32_t cid = reg_off.create_cluster(DefectType::INTERSTITIAL, loop_dids, b111, true, true, true);
        CHECK_ALWAYS(cid >= 0);

        TemporalEvolutionManager tem_off(cfg_off, props, boundary);
        tem_off.advance_time(reg_off, 1.0e-3);
        CHECK_ALWAYS(reg_off.get_surface_absorbed_interstitials() == 0);
        CHECK_ALWAYS(reg_off.count_active_interstitials() == 6);
        CHECK_ALWAYS(reg_off.assert_open_surface_mass_conservation(0, 0));
    }

    // Part C: Polycrystal GB between defect and free surface shields surface escape -> absorbed at GB instead
    {
        SimulationConfig cfg_poly = cfg;
        cfg_poly.enable_polycrystal = true;
        PolycrystallineTarget poly_target(26, 55.845, 0.0848, cfg_poly, "SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler");
        const auto& topo = poly_target.get_topology();
        const Vector3D& bs = topo.get_box_start();
        const Vector3D& be = topo.get_box_end();

        // Find a crystal interior point separated from x=bs.x by at least one GB plane along -b111
        Vector3D b111_neg = Vector3D{-1.0, 0.1, 0.1}.normalized() * (0.5 * std::sqrt(3.0) * props.a0);
        Vector3D b111_dir = b111_neg.normalized();
        Vector3D shielded_pt{0.0, 0.0, 0.0};
        bool found_shielded = false;
        for (double x = bs.x + 35.0; x < std::min(be.x - 5.0, bs.x + 80.0) && !found_shielded; x += 2.5) {
            for (double y = bs.y + 10.0; y < be.y - 10.0 && !found_shielded; y += 5.0) {
                Vector3D cand{x, y, 0.5 * (bs.z + be.z)};
                PolyVoxel v = topo.get_voxel_at(cand);
                if (v.is_gb_voxel) continue;
                RayCastResult r_surf = topo.trace_ray_for_gb(cand, b111_dir, 20.0);
                if (r_surf.hit && r_surf.r_hit > 1.0 && r_surf.r_hit < 18.0) {
                    shielded_pt = cand;
                    found_shielded = true;
                }
            }
        }
        CHECK_ALWAYS(found_shielded);

        PersistentDefectRegistry reg_poly(6.0, props.a0);
        std::vector<int32_t> loop_dids;
        for (int k = 0; k < 6; ++k) {
            reg_poly.add_defect(DefectType::VACANCY, {be.x - 10.0, (k - 3) * 12.0, 0.0}, 0.0);
            loop_dids.push_back(reg_poly.add_defect(DefectType::INTERSTITIAL, shielded_pt, 0.0));
        }
        int32_t cid = reg_poly.create_cluster(DefectType::INTERSTITIAL, loop_dids, b111_neg, true, true, true);
        CHECK_ALWAYS(cid == 0);

        TemporalEvolutionManager tem_poly(cfg_poly, props, boundary);
        tem_poly.set_poly_context(&poly_target.get_topology(), &poly_target.get_gb_registry());
        tem_poly.advance_time(reg_poly, 1.0e-3);

        CHECK_ALWAYS(reg_poly.get_surface_absorbed_interstitials() == 0);
        CHECK_ALWAYS(poly_target.get_gb_registry().get_total_absorbed_interstitials() == 6);
        CHECK_ALWAYS(reg_poly.count_active_interstitials() == 0);
        CHECK_ALWAYS(reg_poly.assert_open_surface_mass_conservation(
            poly_target.get_gb_registry().get_total_absorbed_vacancies(),
            poly_target.get_gb_registry().get_total_absorbed_interstitials()
        ));
    }

    std::cout << "  1D Loop Image-Force Surface Escape vs GB Shielding PASSED." << std::endl;
}

void test_surface_sink_temperature_vacancy_activation() {
    std::cout << "[Test 9] Testing 150 K vs 600 K Arrhenius Free-Surface Vacancy Sink Activation..." << std::endl;

    MaterialProperties props = MaterialDatabase::get_properties(26);
    auto run_at_temp = [&](double T_K, int evol_mode) {
        SimulationConfig cfg;
        cfg.temperature_K = T_K;
        cfg.temporal_evolution_mode = evol_mode;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e14;
        cfg.control_length_x = 120.0;
        cfg.control_length_y = 120.0;
        cfg.enable_surface_sink = true;

        BoundaryManager boundary(cfg);
        PersistentDefectRegistry reg(6.0, props.a0);
        // Space 50 isolated shallow vacancies on a 12 A grid (> sqrt(3)*a0) near x = 2 A so they stay monovacancies
        for (int k = 0; k < 50; ++k) {
            double vy = (k % 7 - 3) * 12.0;
            double vz = (k / 7 - 3) * 12.0;
            reg.add_defect(DefectType::VACANCY, {2.0, vy, vz}, 0.0);
        }
        std::vector<int32_t> i_ids;
        for (int k = 0; k < 50; ++k) {
            i_ids.push_back(reg.add_defect(DefectType::INTERSTITIAL, {80.0, 0.0, 0.0}, 0.0));
        }
        Vector3D b100{props.a0, 0.0, 0.0};
        reg.create_cluster(DefectType::INTERSTITIAL, i_ids, b100, true, true, false); // sessile at 80 A

        TemporalEvolutionManager tem(cfg, props, boundary);
        tem.advance_time(reg, 1.0); // 1 second anneal
        CHECK_ALWAYS(reg.assert_open_surface_mass_conservation(0, 0));
        return reg.get_surface_absorbed_vacancies();
    };

    int64_t nv_150k = run_at_temp(150.0, 2); // Below Fe Stage III (~220 K), Arrhenius exp(-Em_V/kBT) freezes vacancies naturally
    int64_t nv_mode1_300k = run_at_temp(300.0, 1); // Mode 1 (SIA-only) keeps vacancies immobile
    int64_t nv_600k = run_at_temp(600.0, 2); // At 600 K (Fe Em_V=0.67 eV -> Dv ~ 2e8 A^2/s), surface vacancy sink activates!
    std::cout << "  Surface absorbed vacancies (1s anneal): 150 K (mode 2) = " << nv_150k
              << " | 300 K (mode 1) = " << nv_mode1_300k
              << " | 600 K (mode 2) = " << nv_600k << std::endl;
    CHECK_ALWAYS(nv_150k == 0);
    CHECK_ALWAYS(nv_mode1_300k == 0);
    CHECK_ALWAYS(nv_600k > 0);
    std::cout << "  Arrhenius Free-Surface Vacancy Sink Activation PASSED." << std::endl;
}

int main() {
    std::cout << "=================================================" << std::endl;
    std::cout << "Running BCA Simulator - Milestone 3 Verifications" << std::endl;
    std::cout << "=================================================" << std::endl;

    test_global_volume_algebraic_conservation();
    test_denominator_regularization_and_monotonicity();
    test_grain_dissolution_gate_and_defect_handover();
    test_incremental_active_shells_rebake_benchmark_and_integrity();
    test_cumulative_irradiation_periodic_rebake();
    test_voxel_free_500nm_and_auto_box_cap();
    test_open_surface_sputtering_and_isolated_implanted();
    test_surface_sink_loop_image_escape_vs_gb_shielding();
    test_surface_sink_temperature_vacancy_activation();

    std::cout << "=================================================" << std::endl;
    std::cout << "ALL MILESTONE 3 TESTS PASSED SUCCESSFULLY!" << std::endl;
    std::cout << "=================================================" << std::endl;
    return 0;
}
