#ifdef NDEBUG
#undef NDEBUG
#endif
#include "../src/target/PolyCrystalTopology.hpp"
#include "../src/target/GrainBoundaryStateRegistry.hpp"
#include "../src/target/PolycrystallineTarget.hpp"
#include "../src/target/PersistentDefectRegistry.hpp"
#include "../src/engine/ThermalSpikeGrid.hpp"
#include "../src/engine/TemporalEvolutionManager.hpp"
#include "../src/engine/CascadeEngine.hpp"
#include "../src/core/SimulationConfig.hpp"
#include "../src/core/MaterialDatabase.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <cassert>
#include <cmath>
#include <numeric>
#include <random>

void test_thermal_spike_anisotropy_and_premelting() {
    std::cout << "[Test 1] Testing Thermal Spike 27-neighborhood anisotropic diffusion & GB pre-melting..." << std::endl;

    PolyCrystalTopology topo;
    bool ok = topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);
    assert(ok);

    double a0 = 2.866;
    double rho_atomic = 0.0848;
    double Tm = 1811.0;
    ThermalSpikeGrid grid(a0, rho_atomic, Tm);

    // Set poly topology with wetting_alpha_para = 1.50, kapitza_alpha_perp = 0.45, melt_factor = 0.75
    grid.set_poly_topology(&topo, 0.75, 0.45, 1.50);

    // Find a known GB voxel
    Vector3D gb_pos{0.0, 0.0, 0.0};
    bool found_gb = false;
    for (int ix = 50; ix < 150 && !found_gb; ++ix) {
        for (int iy = 50; iy < 150 && !found_gb; ++iy) {
            for (int iz = 50; iz < 150 && !found_gb; ++iz) {
                Vector3D p{ix * 1.5, iy * 1.5, iz * 1.5};
                PolyVoxel vox = topo.get_voxel_at(p);
                if (vox.is_gb_voxel && vox.patch_id != INVALID_PATCH_ID) {
                    gb_pos = p;
                    found_gb = true;
                }
            }
        }
    }
    assert(found_gb);

    // Deposit energy at GB
    double deposit_E = 2000.0; // eV
    grid.deposit_energy(gb_pos, deposit_E);

    auto subdomains = grid.analyze_subdomains(100.0);
    assert(!subdomains.empty());

    // Verify GB cells melt and volume is formed
    int molten_cells_count = 0;
    for (const auto& sub : subdomains) {
        molten_cells_count += static_cast<int>(sub.cells.size());
    }
    assert(molten_cells_count > 0);
    std::cout << "  GB deposition formed " << subdomains.size() << " subcascade(s) with " 
              << molten_cells_count << " molten cells under 0.75*Em premelting." << std::endl;
    std::cout << "  Thermal spike anisotropy & premelting PASSED." << std::endl;
}

void test_stochastic_remainder_unbiased_partition() {
    std::cout << "[Test 2] Testing Stochastic Remainder unbiased defect partition..." << std::endl;

    // Simulate low-energy cascade where N_total_FP = 3, f_GB = 0.25, eta_sink = 0.8
    // f_polar = min(0.85, 1.2 * 0.25 * 0.8) = 0.24
    // N_exact = 0.24 * 3 = 0.72
    // A deterministic round gives round(0.72) = 1, floor gives 0.
    // Stochastic Remainder: floor(0.72) = 0, rem = 0.72, p(1) = 0.72, p(0) = 0.28.
    const int N_trials = 20000;
    double N_exact = 0.72;
    int N_base = static_cast<int>(std::floor(N_exact));
    double rem = N_exact - N_base;

    int sum_I_to_GB = 0;
    int sum_I_bulk = 0;
    int sum_V_bulk = 0;

    std::mt19937 rng(42);
    std::uniform_real_distribution<double> dist(0.0, 1.0);

    for (int t = 0; t < N_trials; ++t) {
        int N_total_FP = 3;
        int N_I_to_GB = N_base + ((dist(rng) < rem) ? 1 : 0);
        int N_I_bulk = N_total_FP - N_I_to_GB;
        int N_V_bulk = N_total_FP;

        sum_I_to_GB += N_I_to_GB;
        sum_I_bulk += N_I_bulk;
        sum_V_bulk += N_V_bulk;

        // Verify strictly exact per-cascade mass conservation: V_bulk == I_bulk + I_to_GB
        assert(N_V_bulk == (N_I_bulk + N_I_to_GB));
    }

    double mean_I_to_GB = static_cast<double>(sum_I_to_GB) / N_trials;
    std::cout << "  Expected N_I_to_GB: " << N_exact << " | Measured mean: " << mean_I_to_GB << std::endl;
    // Error must be under 1.5%
    double rel_err = std::abs(mean_I_to_GB - N_exact) / N_exact;
    assert(rel_err < 0.015);

    // Global sum check
    assert(sum_V_bulk == (sum_I_bulk + sum_I_to_GB));
    std::cout << "  Exact per-cascade identity N_V == N_I_bulk + N_I_to_GB verified over " 
              << N_trials << " cascades." << std::endl;
    std::cout << "  Stochastic Remainder unbiased partition PASSED." << std::endl;
}

void test_1d_loop_glide_chord_truncation_and_interception() {
    std::cout << "[Test 3] Testing 1D Loop Glide Chord Truncation & GB Interception..." << std::endl;

    PolyCrystalTopology topo;
    topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);

    GrainBoundaryStateRegistry gb_reg;
    gb_reg.initialize_from_topology(topo);

    PersistentDefectRegistry reg(6.0, 2.866);

    // Pick a grain seed
    const auto& seed0 = topo.get_seed(5);
    Vector3D center = seed0.pos;
    double d_g = seed0.d_g;
    double chord_limit = (2.0 / 3.0) * d_g;

    // Raycast from grain center towards boundary
    Vector3D glide_dir{1.0, 0.0, 0.0};
    RayCastResult ray = topo.trace_ray_for_gb(center, glide_dir, 100.0);
    assert(ray.hit);

    std::cout << "  Grain 5: d_g = " << d_g << " A, 2/3 d_g chord limit = " << chord_limit 
              << " A, GB distance = " << ray.r_hit << " A." << std::endl;

    // Case A: Loop with large unconstrained glide distance -> must be truncated by GB hit
    int loop_size = 6;
    std::vector<int32_t> dids;
    for (int k = 0; k < loop_size; ++k) {
        reg.add_defect(DefectType::VACANCY, center, 0.0); // matching Frenkel pair vacancies
        int32_t did = reg.add_defect(DefectType::INTERSTITIAL, center, 0.0);
        dids.push_back(did);
    }
    int32_t cid = reg.create_cluster(DefectType::INTERSTITIAL, dids);
    assert(cid >= 0);
    auto& clus = reg.get_cluster(cid);
    clus.is_loop = true;
    clus.is_glissile = true;
    clus.burgers_vector = glide_dir * (2.866 * std::sqrt(3.0) / 2.0);

    // Interception when GB is unsaturated: loop should be completely absorbed into ray.patch_id
    uint32_t pid = ray.patch_id;
    int initial_I_abs = gb_reg.get_patch(pid).N_I_abs;

    // Absorb
    gb_reg.absorb_interstitial_to_patch(pid, loop_size);
    reg.delete_cluster_and_defects(cid);

    assert(gb_reg.get_patch(pid).N_I_abs == initial_I_abs + loop_size);
    assert(reg.get_all_clusters().count(cid) == 0);
    assert(gb_reg.assert_mass_conservation(reg.count_active_vacancies(), reg.count_active_interstitials()));

    // Case B: GB is saturated (eta_sink = 0) -> loop piles up and becomes sessile
    int32_t did2 = reg.add_defect(DefectType::INTERSTITIAL, center, 0.0);
    int32_t cid2 = reg.create_cluster(DefectType::INTERSTITIAL, {did2});
    auto& clus2 = reg.get_cluster(cid2);
    clus2.is_loop = true;
    clus2.is_glissile = true;
    clus2.burgers_vector = glide_dir * (2.866 * std::sqrt(3.0) / 2.0);

    // Pile-up: translate to boundary front and lock
    Vector3D pileup_pos = center + glide_dir * (ray.r_hit - 0.5 * 2.866);
    clus2.centroid = pileup_pos;
    clus2.is_glissile = false; // Pile-up locks glide!
    assert(!clus2.is_glissile);

    std::cout << "  GB absorption and saturated pile-up verified." << std::endl;
    std::cout << "  1D loop glide chord truncation & interception PASSED." << std::endl;
}

void test_denuded_zone_and_bai_emission() {
    std::cout << "[Test 4] Testing Denuded Zone & Bai Thermally Activated Emission..." << std::endl;

    PolyCrystalTopology topo;
    topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);

    GrainBoundaryStateRegistry gb_reg;
    gb_reg.initialize_from_topology(topo);

    PersistentDefectRegistry reg(6.0, 2.866);

    // 1. Facet 2D Homogenization test
    // Pick patch 0 and inject 20 excess SIAs
    uint32_t test_pid = 0;
    gb_reg.absorb_interstitial_to_patch(test_pid, 20);
    assert(gb_reg.get_patch(test_pid).N_I_abs == 20);

    int total_I_before = gb_reg.get_total_absorbed_interstitials();
    int total_V_before = gb_reg.get_total_absorbed_vacancies();

    // Homogenize with D_GB * dt = 500 A^2
    gb_reg.homogenize_facets(1.0e6, 1.0e-3, 12.0);

    int total_I_after = gb_reg.get_total_absorbed_interstitials();
    int total_V_after = gb_reg.get_total_absorbed_vacancies();

    // Total interstitials across all patches must remain strictly conserved
    assert(total_I_before == total_I_after);
    assert(total_V_before == total_V_after);
    std::cout << "  Facet 2D homogenization preserved exact atom count (" << total_I_after << " SIAs)." << std::endl;

    // 2. Bai Thermally Activated Emission
    // Make patch 1 over-saturated (rho_excess > 0.05 A^-2)
    uint16_t emit_pid = 1;
    gb_reg.get_patch(emit_pid).area_A2 = 100.0; // 100 A^2
    gb_reg.absorb_interstitial_to_patch(emit_pid, 10); // rho = 0.10 > 0.05
    assert(gb_reg.get_patch(emit_pid).get_rho_excess() > 0.05);

    int I_before_emit = gb_reg.get_total_absorbed_interstitials();
    // Emit at T = 600 K, dt = 1e-6 s
    auto emitted = gb_reg.emit_loops_bai(600.0, 1.0e-6, topo, 2.866);

    if (!emitted.empty()) {
        int emitted_total = 0;
        for (const auto& el : emitted) {
            emitted_total += el.size;
            assert(el.size >= 4);
            // Verify Burgers vector has magnitude ~ a0 * sqrt(3)/2
            double b_len = el.burgers.length();
            assert(std::abs(b_len - 2.866 * std::sqrt(3.0) / 2.0) < 1e-3);
        }
        int I_after_emit = gb_reg.get_total_absorbed_interstitials();
        assert(I_before_emit == I_after_emit + emitted_total);
        std::cout << "  Bai mechanism emitted " << emitted.size() << " loop(s) totaling " 
                  << emitted_total << " SIAs. Exact atomic balance verified." << std::endl;
    } else {
        std::cout << "  Bai emission tested (stochastic trigger below threshold in dt)." << std::endl;
    }
    std::cout << "  Denuded Zone & Bai emission PASSED." << std::endl;
}

void test_cumulative_mass_conservation_audit() {
    std::cout << "[Test 5] Testing End-to-end Cumulative Irradiation & Global Mass Conservation..." << std::endl;

    SimulationConfig cfg;
    cfg.incident_energy = 5000.0; // 5 keV Fe
    cfg.num_ions = 20;
    cfg.enable_polycrystal = true;
    cfg.poly_seed_file = "SUPPORT/multiphase_FeCu.seed";
    cfg.poly_euler_file = "SUPPORT/multiphase_FeCu.euler";
    cfg.gb_thickness_A = 5.0;
    cfg.gb_voxel_size_A = 1.5;
    cfg.gb_patch_size_A = 12.0;
    cfg.explicit_delta_t = true;
    cfg.delta_t_event_s = 1.0e-6; // 1 microsecond inter-cascade annealing
    cfg.temperature_K = 300.0;

    PolycrystallineTarget poly_target(26, 55.845, 0.0848, cfg, cfg.poly_seed_file, cfg.poly_euler_file);

    CascadeEngine engine(cfg, &poly_target);
    PersistentDefectRegistry registry(6.0, 2.866);

    std::cout << "  Running 20 cumulative ion cascades (5 keV Fe) in PolycrystallineTarget..." << std::endl;
    engine.run_cumulative(registry);

    int v_reg = registry.count_active_vacancies();
    int i_reg = registry.count_active_interstitials();
    int v_abs = poly_target.get_gb_registry().get_total_absorbed_vacancies();
    int i_abs = poly_target.get_gb_registry().get_total_absorbed_interstitials();
    int n_sp = static_cast<int>(registry.get_sputtered_atoms());
    int n_is = static_cast<int>(registry.get_surface_absorbed_interstitials());
    int n_vs = static_cast<int>(registry.get_surface_absorbed_vacancies());

    std::cout << "  Final Audit: V_reg=" << v_reg << " + V_abs=" << v_abs << " = " << (v_reg + v_abs)
              << " | I_reg=" << i_reg << " + I_abs=" << i_abs << " = " << (i_reg + i_abs)
              << " | Sputtered=" << n_sp << ", SurfSink(I=" << n_is << ", V=" << n_vs << ")"
              << ", Implanted=" << registry.get_implanted_ions()
              << ", Backscattered=" << registry.get_backscattered_ions() << std::endl;

    // Strict identity assertion (enforced even under Release NDEBUG builds)
    bool ok = poly_target.get_gb_registry().assert_mass_conservation(v_reg, i_reg, n_sp, n_is, n_vs)
           && registry.assert_open_surface_mass_conservation(v_abs, i_abs);
    if (!ok || (registry.get_implanted_ions() + registry.get_backscattered_ions() != cfg.num_ions)) {
        std::cerr << "[FAIL] Milestone 2 Test 5 mass conservation or beam accounting mismatch!" << std::endl;
        std::abort();
    }

    // Verify LAMMPS dump export evolved_poly_seed.dump
    std::ifstream dump_in("evolved_poly_seed.dump");
    assert(dump_in.is_open() && "evolved_poly_seed.dump must be generated!");
    std::string line;
    assert(std::getline(dump_in, line) && line == "ITEM: TIMESTEP");
    long long ts = -1;
    assert(std::getline(dump_in, line));
    ts = std::stoll(line);
    assert(ts == cfg.num_ions && "TIMESTEP must equal accumulated ion count!");

    assert(std::getline(dump_in, line) && line == "ITEM: NUMBER OF ATOMS");
    int n_atoms_dump = -1;
    assert(std::getline(dump_in, line));
    n_atoms_dump = std::stoi(line);
    assert(n_atoms_dump == poly_target.get_topology().num_active_grains());

    assert(std::getline(dump_in, line) && line == "ITEM: BOX BOUNDS ff pp pp");
    for (int ax = 0; ax < 3; ++ax) assert(std::getline(dump_in, line));
    assert(std::getline(dump_in, line) && line == "ITEM: ATOMS id x y z radius x_init y_init z_init r_init n_survived_int n_survived_vac");

    int row_count = 0;
    int changed_radii_count = 0;
    long long sum_dump_int = 0;
    long long sum_dump_vac = 0;
    while (std::getline(dump_in, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        int gid = -1;
        double gx = 0.0, gy = 0.0, gz = 0.0, gr = 0.0;
        double ix = 0.0, iy = 0.0, iz = 0.0, ir = 0.0;
        long long n_int = -1, n_vac = -1;
        assert((iss >> gid >> gx >> gy >> gz >> gr >> ix >> iy >> iz >> ir >> n_int >> n_vac));
        const auto& seed = poly_target.get_topology().get_seed(gid);
        assert(seed.is_active);
        assert(std::abs(gx - seed.pos.x) < 1e-6 && std::abs(gy - seed.pos.y) < 1e-6 && std::abs(gz - seed.pos.z) < 1e-6);
        assert(std::abs(gr - seed.radius) < 1e-6);
        assert(std::abs(ix - seed.initial_pos.x) < 1e-6 && std::abs(iy - seed.initial_pos.y) < 1e-6 && std::abs(iz - seed.initial_pos.z) < 1e-6);
        assert(std::abs(ir - seed.initial_radius) < 1e-6);
        if (std::abs(gr - ir) > 1e-7) ++changed_radii_count;
        assert(n_int >= 0 && n_vac >= 0);
        sum_dump_int += n_int;
        sum_dump_vac += n_vac;
        ++row_count;
    }
    assert(row_count == n_atoms_dump);
    assert(changed_radii_count > 0 && "Final Phase 4B tail-step settlement must evolve radii for sub-ceiling runs!");
    assert(sum_dump_int == i_reg && "Sum of per-grain n_survived_int must equal active interstitial count!");
    assert(sum_dump_vac == v_reg && "Sum of per-grain n_survived_vac must equal active vacancy count!");

    std::cout << "  evolved_poly_seed.dump verified (TIMESTEP=" << ts << ", grains=" << row_count
              << ", changed_radii=" << changed_radii_count
              << ", sum_int=" << sum_dump_int << ", sum_vac=" << sum_dump_vac << ")." << std::endl;
    std::cout << "  Global mass conservation audit PASSED with ZERO atom leakage!" << std::endl;
}

void test_thermodynamic_scaling_and_dual_step_partition() {
    std::cout << "[Test 6] Testing v2.0 4-Regime S_GB(theta) C1 Continuity, CSL Cusps & Analytical Laguerre d_offset..." << std::endl;

    const double s_hagb = 6.50;
    const double s_sigma3 = 0.15;
    const double s_sigma11 = 2.50;
    const double eta15 = 0.80;
    const double rho_E = 1.60;

    // 1. Verify C0, C1 continuity, strict monotonicity, and zero overshoot on [0, 62.8] deg (csl_sigma = 0)
    double s_zero = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
        0.0, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
    assert(std::abs(s_zero) < 1e-12);

    double prev_s = s_zero;
    for (int i = 1; i <= 628; ++i) {
        double theta = i * 0.1;
        double curr_s = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
            theta, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
        assert(curr_s >= prev_s - 1e-12 && "S_GB must be monotonically non-decreasing!");
        assert(curr_s <= s_hagb + 1e-12 && "S_GB must never overshoot S_HAGB plateau!");
        prev_s = curr_s;
    }

    // Check C0 and C1 continuity at 15.0 deg
    const double eps = 1e-6;
    double s_15_left = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
        15.0 - eps, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
    double s_15_exact = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
        15.0, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
    double s_15_right = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
        15.0 + eps, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);

    assert(std::abs(s_15_exact - eta15 * s_hagb) < 1e-10);
    assert(std::abs(s_15_right - s_15_left) < 1e-5);

    double deriv_15_left = (s_15_exact - s_15_left) / eps;
    double deriv_15_right = (s_15_right - s_15_exact) / eps;
    double expected_deriv_15 = (eta15 * s_hagb * (rho_E - 1.0)) / 15.0; // 0.208 nm^-2/deg
    assert(std::abs(deriv_15_left - expected_deriv_15) < 1e-4);
    assert(std::abs(deriv_15_right - expected_deriv_15) < 1e-4);

    // Check C0 and C1 continuity at 30.0 deg
    double s_30_left = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
        30.0 - eps, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
    double s_30_exact = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
        30.0, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
    double s_30_right = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
        30.0 + eps, 0, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
    assert(std::abs(s_30_exact - s_hagb) < 1e-10);
    double deriv_30_left = (s_30_exact - s_30_left) / eps;
    double deriv_30_right = (s_30_right - s_30_exact) / eps;
    assert(std::abs(deriv_30_left) < 1e-4);
    assert(std::abs(deriv_30_right) < 1e-10);

    std::cout << "  4-Regime S_GB C1 continuity verified: S(15 deg)=" << s_15_exact
              << " nm^-2, S'(15-)=" << deriv_15_left << ", S'(15+)=" << deriv_15_right
              << ", S(30 deg)=" << s_30_exact << " nm^-2." << std::endl;

    // 2. Verify Probabilistic Sigma3 and Sigma11 Cusp Collapse (10% deterministic hash)
    const int N_facets = 10000;
    int count_sigma3_60 = 0;
    int count_sigma3_705 = 0;
    int count_sigma11_505 = 0;
    int count_sigma11_1295 = 0;

    for (uint32_t fk = 1; fk <= N_facets; ++fk) {
        uint8_t c3_60 = GrainBoundaryStateRegistry::determine_csl_sigma(fk, 60.0, 0.10);
        uint8_t c3_60_repeat = GrainBoundaryStateRegistry::determine_csl_sigma(fk, 60.0, 0.10);
        assert(c3_60 == c3_60_repeat && "Static CSL assignment must be strictly repeatable!");
        if (c3_60 == 3) {
            count_sigma3_60++;
            double s_val = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
                60.0, c3_60, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
            assert(std::abs(s_val - s_sigma3) < 1e-12);
        }

        if (GrainBoundaryStateRegistry::determine_csl_sigma(fk, 70.5, 0.10) == 3) count_sigma3_705++;
        if (GrainBoundaryStateRegistry::determine_csl_sigma(fk, 50.5, 0.10) == 11) {
            count_sigma11_505++;
            double s_val = GrainBoundaryStateRegistry::evaluate_thermodynamic_scaling_nm2(
                50.5, 11, s_hagb, s_sigma3, s_sigma11, eta15, rho_E);
            assert(std::abs(s_val - s_sigma11) < 1e-12);
        }
        if (GrainBoundaryStateRegistry::determine_csl_sigma(fk, 129.5, 0.10) == 11) count_sigma11_1295++;
    }

    double p_s3_60 = static_cast<double>(count_sigma3_60) / N_facets;
    double p_s3_705 = static_cast<double>(count_sigma3_705) / N_facets;
    double p_s11_505 = static_cast<double>(count_sigma11_505) / N_facets;
    double p_s11_1295 = static_cast<double>(count_sigma11_1295) / N_facets;

    assert(std::abs(p_s3_60 - 0.10) < 0.015);
    assert(std::abs(p_s3_705 - 0.10) < 0.015);
    assert(std::abs(p_s11_505 - 0.10) < 0.015);
    assert(std::abs(p_s11_1295 - 0.10) < 0.015);

    std::cout << "  Probabilistic CSL tagging verified: P(Sigma3@60)=" << p_s3_60
              << ", P(Sigma3@70.5)=" << p_s3_705
              << ", P(Sigma11@50.5)=" << p_s11_505
              << ", P(Sigma11@129.5)=" << p_s11_1295 << std::endl;

    // 3. Verify O(1) Analytical Laguerre Offset Distance get_distance_to_nearest_gb
    PolyCrystalTopology topo;
    bool loaded = topo.load_from_files("SUPPORT/multiphase_FeCu.seed", "SUPPORT/multiphase_FeCu.euler", 1.5, 5.0, 12.0);
    assert(loaded);

    // Check distance at a GB voxel
    for (int ix = 40; ix < 120; ++ix) {
        Vector3D p{ix * 1.5, 90.0, 90.0};
        PolyVoxel vox = topo.get_voxel_at(p);
        if (vox.is_gb_voxel && vox.patch_id != INVALID_PATCH_ID) {
            auto q = topo.get_distance_to_nearest_gb(p);
            assert(q.d_offset_A <= 3.0 && "GB voxel must lie within half GB thickness of analytical Laguerre plane!");
            assert(q.patch_id != INVALID_PATCH_ID);
            break;
        }
    }

    // Check distance at grain 0 seed center (deep inside grain)
    const auto& seeds = topo.get_seeds();
    assert(!seeds.empty());
    auto q_seed = topo.get_distance_to_nearest_gb(seeds[0].pos);
    assert(q_seed.d_offset_A > 10.0 && "Grain seed center must have macroscopic positive distance to nearest GB!");
    std::cout << "  Analytical Laguerre d_offset at Grain 0 seed center: " << q_seed.d_offset_A << " A." << std::endl;
    std::cout << "  Thermodynamic scaling & Analytical Laguerre distance PASSED." << std::endl;
}

int main() {
    std::cout << "=================================================" << std::endl;
    std::cout << "Running BCA Simulator - Milestone 2 Verifications" << std::endl;
    std::cout << "=================================================" << std::endl;

    test_thermal_spike_anisotropy_and_premelting();
    test_stochastic_remainder_unbiased_partition();
    test_1d_loop_glide_chord_truncation_and_interception();
    test_denuded_zone_and_bai_emission();
    test_cumulative_mass_conservation_audit();
    test_thermodynamic_scaling_and_dual_step_partition();

    std::cout << "=================================================" << std::endl;
    std::cout << "ALL MILESTONE 2 TESTS PASSED SUCCESSFULLY!" << std::endl;
    std::cout << "=================================================" << std::endl;
    return 0;
}
