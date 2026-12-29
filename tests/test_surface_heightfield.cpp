#include <iostream>
#include <fstream>
#include <sstream>
#include <cmath>
#include <cassert>
#include <vector>
#include <string>
#include <tuple>
#include <filesystem>
#include "../src/core/SimulationConfig.hpp"
#include "../src/core/MaterialDatabase.hpp"
#include "../src/engine/SurfaceHeightField.hpp"
#include "../src/engine/BoundaryManager.hpp"
#include "../src/engine/CascadeEngine.hpp"
#include "../src/target/CrystallineTarget.hpp"
#include "../src/target/PolycrystallineTarget.hpp"
#include "../src/target/PersistentDefectRegistry.hpp"

static void require(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << std::endl;
        std::exit(1);
    }
}

// Test 1: Periodic bilinear interpolation, analytical local inward normal, oblique ray entry & exact splat volume conservation
static void test_geometry_normal_and_splat_conservation() {
    std::cout << "\n--- Test 1: HeightField Geometry, Local Normals, Oblique Ray & Splat Conservation ---\n";
    const double Lv = 160.0;
    const double Lw = 160.0;
    SurfaceHeightField sf(Lv, Lw, 2.5, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    require(sf.get_Nv() == 64 && sf.get_Nw() == 64, "Expected 64x64 power-of-2 grid for 160 A / 2.5 A");

    // 1A. Analytical sinusoidal surface h(v, w) = h0 + A * sin(2*pi*v / Lv)
    const double h0 = 3.5;
    const double A = 4.0;
    const double kv = 2.0 * M_PI / Lv;
    for (int iv = 0; iv < sf.get_Nv(); ++iv) {
        double v_c = -0.5 * Lv + (iv + 0.5) * sf.get_dv();
        double h_val = h0 + A * std::sin(kv * v_c);
        for (int iw = 0; iw < sf.get_Nw(); ++iw) {
            sf.set_cell_height(iv, iw, h_val);
        }
    }

    // Check height & normal at v = 0 (where sin = 0, dh/dv = A*kv)
    double h_at_0 = sf.get_height_A({0.0, 0.0, 12.3});
    require(std::abs(h_at_0 - h0) < 0.02, "Bilinear height at v=0 should match h0");

    Vector3D n_num = sf.get_inward_normal({0.0, 0.0, 0.0});
    double slope_exact = A * kv;
    Vector3D n_exact = Vector3D{1.0, -slope_exact, 0.0}.normalized();
    double n_err = (n_num - n_exact).length();
    std::cout << "  Analytic normal err = " << n_err << " | n_num=(" << n_num.x << "," << n_num.y << "," << n_num.z << ")\n";
    require(n_err < 0.01, "Central-difference interpolated inward normal should match analytic normal within 1%");

    // Check oblique ray entry lands right on u = h(v, w) + 1e-4
    Vector3D beam_dir = Vector3D{std::cos(0.6), std::sin(0.6), 0.0}.normalized();
    Vector3D entry = sf.trace_beam_entry_position({0.0, -15.0, 10.0}, beam_dir);
    double depth_at_entry = sf.get_depth_below_surface_A(entry);
    std::cout << "  Oblique entry pos=(" << entry.x << "," << entry.y << "," << entry.z << "), depth_below=" << depth_at_entry << " A\n";
    require(depth_at_entry >= 0.0 && depth_at_entry < 0.05, "Oblique ray entry must lie just inside u = h(v,w)");

    // 1B. Exact Gaussian and bilinear splat volume conservation across periodic wrap boundaries
    sf.reset();
    const double omega = 11.77; // Fe atomic volume (A^3)
    double net_atoms = 0.0;
    sf.deposit_atom_flux({0.0, -79.8, 79.9}, +5.0, omega, 4.0); net_atoms += 5.0;
    sf.deposit_atom_flux({0.0,  12.3, -45.6}, -3.0, omega, 4.0); net_atoms -= 3.0;
    sf.deposit_atom_flux({0.0,  79.9, -79.9}, +2.5, omega, 0.0); net_atoms += 2.5; // bilinear mode

    SurfaceStatistics st = sf.compute_statistics();
    double expected_vol = net_atoms * omega;
    double err_vol = std::abs(st.net_volume_A3 - expected_vol);
    std::cout << "  Splat volume = " << st.net_volume_A3 << " vs expected = " << expected_vol << " (|err|=" << err_vol << " A^3)\n";
    require(err_vol < 1.0e-10, "Periodic Gaussian + bilinear splatting must conserve total volume to machine precision");
    std::cout << "[PASS] Test 1\n";
}

// Test 2: Spectral Mullins relaxation analytical dispersion accuracy, stability, and temperature gating
static void test_spectral_mullins_relaxation() {
    std::cout << "\n--- Test 2: Spectral Mullins Diffusion Exact Dispersion & Stability ---\n";
    const double L = 128.0;
    SurfaceHeightField sf(L, L, 2.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}); // 64x64

    const double h0 = 2.25;
    const double A0 = 3.0;
    const int mode_m = 2;
    const double kv = 2.0 * M_PI * mode_m / L;
    for (int iv = 0; iv < sf.get_Nv(); ++iv) {
        double v_c = -0.5 * L + (iv + 0.5) * sf.get_dv();
        double val = h0 + A0 * std::cos(kv * v_c);
        for (int iw = 0; iw < sf.get_Nw(); ++iw) {
            sf.set_cell_height(iv, iw, val);
        }
    }

    SurfaceStatistics st_before = sf.compute_statistics();
    const double B_dt = 2500.0; // A^4
    sf.apply_spectral_filter(0.0, B_dt);
    SurfaceStatistics st_after = sf.compute_statistics();

    double expected_ratio = std::exp(-B_dt * std::pow(kv, 4.0));
    double actual_ratio = st_after.rms_roughness_Rq_A / st_before.rms_roughness_Rq_A;
    double mean_drift = std::abs(st_after.mean_height_A - st_before.mean_height_A);
    std::cout << "  Analytic decay ratio = " << expected_ratio << " vs FFT ratio = " << actual_ratio
              << " | mean_drift = " << mean_drift << " A\n";
    require(std::abs(actual_ratio - expected_ratio) < 1.0e-9, "Spectral Mullins decay must match exp(-B*k^4*dt) exactly");
    require(mean_drift < 1.0e-12, "Spectral Mullins step must conserve zero-mode mean height to < 1e-12 A");

    // Physical Fe material test: frozen at 300 K, active smoothing at 1050 K, unconditionally stable at huge dt=1e4 s
    MaterialProperties fe = MaterialDatabase::get_properties(26);
    double omega_fe = (fe.a0 * fe.a0 * fe.a0) / 2.0;

    SurfaceHeightField sf_300(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    sf_300.deposit_atom_flux({0, 0, 0}, +50.0, omega_fe, 4.0);
    SurfaceStatistics s300_0 = sf_300.compute_statistics();
    double Bs_300 = sf_300.apply_mullins_relaxation(1.0, 300.0, fe, omega_fe, 0.38, -1.0);
    SurfaceStatistics s300_1 = sf_300.compute_statistics();
    require(Bs_300 < 1.0e-6, "Fe Mullins coefficient at 300 K must be negligible");
    require(std::abs(s300_1.rms_roughness_Rq_A - s300_0.rms_roughness_Rq_A) < 1.0e-9, "300 K crater must remain frozen");

    SurfaceHeightField sf_1050(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    sf_1050.deposit_atom_flux({0, 0, 0}, +50.0, omega_fe, 4.0);
    SurfaceStatistics s1050_0 = sf_1050.compute_statistics();
    double Bs_1050 = sf_1050.apply_mullins_relaxation(0.05, 1050.0, fe, omega_fe, 0.38, -1.0);
    SurfaceStatistics s1050_1 = sf_1050.compute_statistics();
    std::cout << "  Fe 1050 K: B_s=" << Bs_1050 << " A^4/s | Rq: " << s1050_0.rms_roughness_Rq_A
              << " -> " << s1050_1.rms_roughness_Rq_A << " A\n";
    require(Bs_1050 > 1.0e5, "Fe Mullins coefficient at 1050 K must be active");
    require(s1050_1.rms_roughness_Rq_A < 0.7 * s1050_0.rms_roughness_Rq_A, "1050 K Mullins relaxation must significantly smooth crater");
    require(std::abs(s1050_1.mean_height_A - s1050_0.mean_height_A) < 1.0e-12, "1050 K Mullins relaxation must conserve mean height");

    // Stability under extreme dt = 1e4 s
    sf_1050.apply_mullins_relaxation(1.0e4, 1500.0, fe, omega_fe, 0.38, -1.0);
    SurfaceStatistics s_ext = sf_1050.compute_statistics();
    require(std::isfinite(s_ext.mean_height_A) && std::isfinite(s_ext.rms_roughness_Rq_A), "Spectral solver must remain unconditionally stable at dt=1e4 s");
    require(std::abs(s_ext.mean_height_A - s1050_0.mean_height_A) < 1.0e-12, "Mean height must remain exact after extreme dt smoothing");
    std::cout << "[PASS] Test 2\n";
}

// Test 3: Receding-surface defect sweep preserves exact host mass & surface volume conservation
static void test_receding_surface_defect_sweep() {
    std::cout << "\n--- Test 3: Receding-Surface Defect Sweep & Exact Conservation ---\n";
    PersistentDefectRegistry reg(6.0, 2.866);
    reg.set_lattice_type(LatticeType::BCC);
    double omega = reg.get_atomic_volume_A3();

    SurfaceHeightField sf(100.0, 100.0, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});

    // Create 10 Frenkel pairs: 5 shallow vacancies (u=1..3 A) + 5 deep vacancies (u=10..14 A), 3 shallow SIAs (u=1.5..2.5 A) + 7 deep SIAs
    for (int k = 0; k < 5; ++k) reg.add_defect(DefectType::VACANCY, {1.0 + 0.4 * k, 5.0, 5.0});
    for (int k = 0; k < 5; ++k) reg.add_defect(DefectType::VACANCY, {10.0 + 1.0 * k, 5.0, 5.0});
    for (int k = 0; k < 3; ++k) reg.add_defect(DefectType::INTERSTITIAL, {1.5 + 0.4 * k, -10.0, 5.0});
    for (int k = 0; k < 7; ++k) reg.add_defect(DefectType::INTERSTITIAL, {12.0 + 1.0 * k, -10.0, 5.0});
    reg.perform_cluster_analysis(5.0);
    require(reg.assert_open_surface_mass_conservation(), "Initial balanced registry must conserve mass");

    // Simulate 2000 sputtered monolayer atoms uniformly receding the surface to ~2.35 A
    for (int k = 0; k < 2000; ++k) {
        double v = -50.0 + (k % 25) * 4.0;
        double w = -50.0 + ((k / 25) % 25) * 4.0;
        reg.add_sputtered_atoms(1);
        reg.add_surface_absorbed_vacancies(1);
        sf.deposit_atom_flux({0.0, v, w}, +1.0, omega, 4.0);
    }

    SurfaceSweepResult sw = reg.sweep_defects_above_surface([&](const Vector3D& p) {
        return sf.get_depth_below_surface_A(p);
    });
    for (const auto& vp : sw.swept_vac_positions) sf.deposit_atom_flux(vp, +1.0, omega, 4.0);
    for (const auto& ip : sw.swept_sia_positions) sf.deposit_atom_flux(ip, -1.0, omega, 4.0);

    std::cout << "  Swept V=" << sw.swept_vacancies << " | Swept I=" << sw.swept_interstitials
              << " | Remaining V=" << reg.count_active_vacancies() << " I=" << reg.count_active_interstitials() << "\n";
    require(sw.swept_vacancies > 0 && sw.swept_interstitials > 0, "Expected shallow V and I to be swept by recessed surface");
    require(reg.assert_open_surface_mass_conservation(), "Host mass conservation must hold identically after surface sweep");

    SurfaceStatistics st = sf.compute_statistics();
    double expected_vol = static_cast<double>(reg.get_surface_absorbed_vacancies() - reg.get_surface_absorbed_interstitials()) * omega;
    require(std::abs(st.net_volume_A3 - expected_vol) < 1.0e-8, "Surface volume integral must equal (N_V_surf - N_I_surf)*Omega");
    std::cout << "[PASS] Test 3\n";
}

// Test 4: End-to-end cumulative low-energy sputtering erosion + thermal smoothing (300 K vs 1050 K) + VTK/ASCII export
static void test_end_to_end_erosion_and_thermal_smoothing() {
    std::cout << "\n--- Test 4: End-to-End Cumulative Erosion, Thermal Smoothing & VTK Export ---\n";
    auto run_case = [](double temp_K, SurfaceStatistics& out_stats, int64_t& out_sput, double& out_vol_err, bool check_exports) {
        SimulationConfig cfg;
        cfg.incident_energy = 3000.0; // 3 keV Fe -> Fe: strong near-surface sputtering
        cfg.num_ions = 120;
        cfg.temperature_K = temp_K;
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e14;
        cfg.control_length_x = 80.0;
        cfg.control_length_y = 80.0;
        cfg.temporal_evolution_mode = 2;
        cfg.target_a0 = 2.866;
        cfg.enable_dynamic_surface = true;
        cfg.surface_grid_spacing_A = 4.0;
        cfg.surface_splat_sigma_A = 3.5;
        cfg.surface_ballistic_smooth_A2 = 0.25;
        cfg.export_ovito = check_exports;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 4242u;

        std::srand(cfg.rng_seed);
        CrystallineTarget target(26, 55.845, 7.874, temp_K, cfg.target_a0);
        target.set_rng_seed(cfg.rng_seed);

        PersistentDefectRegistry reg(6.0, cfg.target_a0);
        CascadeEngine engine(cfg, &target);
        engine.run_cumulative(reg, &out_stats);

        require(reg.assert_open_surface_mass_conservation(), "End-to-end dynamic surface run must pass exact host conservation");
        double expected_vol = static_cast<double>(reg.get_surface_absorbed_vacancies() - reg.get_surface_absorbed_interstitials()) * reg.get_atomic_volume_A3();
        out_vol_err = std::abs(out_stats.net_volume_A3 - expected_vol);
        out_sput = reg.get_sputtered_atoms();

        if (check_exports) {
            require(std::filesystem::exists("cumulative_surface_heightfield.txt"), "ASCII heightfield table must be exported");
            require(std::filesystem::exists("cumulative_surface_heightfield.vtk"), "VTK surface mesh must be exported");
            std::ifstream vtk("cumulative_surface_heightfield.vtk");
            std::string first_line;
            std::getline(vtk, first_line);
            require(first_line.find("# vtk DataFile") != std::string::npos, "VTK file must start with valid VTK header");
        }
    };

    SurfaceStatistics st_300, st_1050;
    int64_t sput_300 = 0, sput_1050 = 0;
    double verr_300 = 0.0, verr_1050 = 0.0;

    run_case(300.0, st_300, sput_300, verr_300, true);
    run_case(1050.0, st_1050, sput_1050, verr_1050, false);

    std::cout << "  300 K : sput=" << sput_300 << " | <h>=" << st_300.mean_height_A
              << " A | Rq=" << st_300.rms_roughness_Rq_A << " A | Rz=" << st_300.peak_valley_Rz_A
              << " A | vol_err=" << verr_300 << " A^3\n";
    std::cout << "  1050 K: sput=" << sput_1050 << " | <h>=" << st_1050.mean_height_A
              << " A | Rq=" << st_1050.rms_roughness_Rq_A << " A | Rz=" << st_1050.peak_valley_Rz_A
              << " A | vol_err=" << verr_1050 << " A^3\n";

    require(sput_300 > 50, "3 keV Fe 120-ion run should produce substantial sputtering (>50 atoms)");
    require(verr_300 < 1.0e-6 && verr_1050 < 1.0e-6, "Macroscopic surface volume balance must hold to < 1e-6 A^3");
    require(st_300.rms_roughness_Rq_A > 1.0e-3, "300 K sputtering must develop non-zero surface roughness");
    require(st_1050.rms_roughness_Rq_A < st_300.rms_roughness_Rq_A, "1050 K Mullins thermal diffusion must smooth roughness relative to 300 K");
    std::cout << "[PASS] Test 4\n";
}

// Test 5: Polycrystal + Dynamic Surface simultaneous mass & volume conservation
static void test_polycrystal_dynamic_surface() {
    std::cout << "\n--- Test 5: Polycrystal + Dynamic Surface Conservation ---\n";
    const std::string seed_path = "SUPPORT/multiphase_FeCu.seed";
    const std::string euler_path = "SUPPORT/multiphase_FeCu.euler";
    if (!std::filesystem::exists(seed_path) || !std::filesystem::exists(euler_path)) {
        std::cout << "  [SKIP] SUPPORT/multiphase_FeCu.{seed,euler} not found in CWD; run from BCA_working root.\n";
        return;
    }

    SimulationConfig cfg;
    cfg.incident_energy = 15000.0;
    cfg.num_ions = 40;
    cfg.temperature_K = 900.0;
    cfg.cumulative_mode = true;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e14;
    cfg.temporal_evolution_mode = 2;
    cfg.target_a0 = 2.866;
    cfg.enable_polycrystal = true;
    cfg.poly_seed_file = seed_path;
    cfg.poly_euler_file = euler_path;
    cfg.poly_scale_factor = -100.0;
    cfg.gb_rebake_interval = 20;
    cfg.enable_dynamic_surface = true;
    cfg.surface_grid_spacing_A = 5.0;
    cfg.export_ovito = false;
    cfg.has_rng_seed = true;
    cfg.rng_seed = 777u;

    std::srand(cfg.rng_seed);
    PolycrystallineTarget poly(26, 55.845, 7.874, cfg, seed_path, euler_path);
    Vector3D sbox = poly.get_topology().get_box_size();
    cfg.resolve_poly_box_and_dose_schedule(sbox.y, sbox.z);
    poly.set_rng_seed(cfg.rng_seed);

    PersistentDefectRegistry reg(6.0, cfg.target_a0);
    CascadeEngine engine(cfg, &poly);
    SurfaceStatistics surf_st;
    engine.run_cumulative(reg, &surf_st);

    int64_t v_gb = poly.get_gb_registry().get_total_absorbed_vacancies();
    int64_t i_gb = poly.get_gb_registry().get_total_absorbed_interstitials();
    require(reg.assert_open_surface_mass_conservation(v_gb, i_gb), "Polycrystal + dynamic surface must preserve exact host conservation");

    double expected_vol = static_cast<double>(reg.get_surface_absorbed_vacancies() - reg.get_surface_absorbed_interstitials()) * reg.get_atomic_volume_A3();
    double vol_err = std::abs(surf_st.net_volume_A3 - expected_vol);
    std::cout << "  Poly+Surf: GB(V/I)=" << v_gb << "/" << i_gb
              << " | <h>=" << surf_st.mean_height_A << " A | Rq=" << surf_st.rms_roughness_Rq_A
              << " A | vol_err=" << vol_err << " A^3\n";
    require(vol_err < 1.0e-6, "Polycrystal dynamic surface volume balance must hold to < 1e-6 A^3");
    std::cout << "[PASS] Test 5\n";
}

// Test 6: Athermal downhill funneling conservation + peak-to-valley bias & energy-coupled ballistic smoothing
static void test_downhill_funneling_and_energy_ballistic() {
    std::cout << "\n--- Test 6: Downhill Funneling & Energy-Coupled Ballistic Smoothing ---\n";
    const double Lv = 100.0;
    const double Lw = 100.0;
    const double omega = 11.77;
    const double a0 = 2.866;

    // 6A. Pre-existing hillock at (0, 0) [negative h protrusion]; compare symmetric splat vs downhill funneling
    SurfaceHeightField sf_sym(Lv, Lw, 3.125, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    SurfaceHeightField sf_fun(Lv, Lw, 3.125, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    sf_sym.deposit_atom_flux({0.0, 0.0, 0.0}, -40.0, omega, 3.5);
    sf_fun.deposit_atom_flux({0.0, 0.0, 0.0}, -40.0, omega, 3.5);

    double h_peak_before = sf_fun.get_min_height_A();
    // Repeated adatom arrivals near the summit (with slight offset to engage gradient + height bias)
    for (int k = 0; k < 20; ++k) {
        Vector3D p{0.0, 1.5, 0.0};
        sf_sym.deposit_atom_flux(p, -2.0, omega, 3.5, 0.0, 0.0, a0);
        sf_fun.deposit_atom_flux(p, -2.0, omega, 3.5, 1.5 * a0, 1.25, a0);
    }

    SurfaceStatistics st_sym = sf_sym.compute_statistics();
    SurfaceStatistics st_fun = sf_fun.compute_statistics();
    double expected_vol = -80.0 * omega;
    double err_fun = std::abs(st_fun.net_volume_A3 - expected_vol);
    std::cout << "  Peak before=" << h_peak_before << " A | Sym min_h=" << st_sym.min_height_A
              << " A (Rq=" << st_sym.rms_roughness_Rq_A << ") | Fun min_h=" << st_fun.min_height_A
              << " A (Rq=" << st_fun.rms_roughness_Rq_A << ") | vol_err=" << err_fun << "\n";
    require(err_fun < 1.0e-10, "Downhill funneling must conserve total surface volume to machine precision");
    require(std::abs(st_fun.min_height_A) < std::abs(st_sym.min_height_A),
            "Downhill funneling must suppress summit pile-up relative to symmetric Gaussian splat");
    require(st_fun.rms_roughness_Rq_A < st_sym.rms_roughness_Rq_A,
            "Downhill funneling must yield lower RMS roughness than isotropic splatting");

    // 6B. Energy-coupled 2nd-order ballistic smoothing: higher surface nuclear energy => stronger smoothing, exact mean_h
    SurfaceHeightField sf_loE(Lv, Lw, 3.125, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    SurfaceHeightField sf_hiE(Lv, Lw, 3.125, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    sf_loE.deposit_atom_flux({0.0, 0.0, 0.0}, +50.0, omega, 3.5);
    sf_hiE.deposit_atom_flux({0.0, 0.0, 0.0}, +50.0, omega, 3.5);
    double mean_before = sf_loE.get_mean_height_A();

    for (int k = 0; k < 20; ++k) {
        sf_loE.apply_ballistic_relaxation(0.5, 400.0, 4.28);
        sf_hiE.apply_ballistic_relaxation(0.5, 8000.0, 4.28);
    }
    SurfaceStatistics s_lo = sf_loE.compute_statistics();
    SurfaceStatistics s_hi = sf_hiE.compute_statistics();
    std::cout << "  Energy ballistic: Rq(400 eV)=" << s_lo.rms_roughness_Rq_A
              << " A vs Rq(8000 eV)=" << s_hi.rms_roughness_Rq_A << " A\n";
    require(s_hi.rms_roughness_Rq_A < s_lo.rms_roughness_Rq_A,
            "Higher near-surface nuclear energy must drive stronger 2nd-order ballistic smoothing");
    require(std::abs(s_hi.mean_height_A - mean_before) < 1.0e-12,
            "Energy-coupled ballistic relaxation must conserve zero-mode mean height");
    std::cout << "[PASS] Test 6\n";
}

// Test 7: Polycrystal GB thermal grooving (dihedral equilibrium & conservation) + differential grain sputtering
static void test_gb_grooving_and_differential_sputtering() {
    std::cout << "\n--- Test 7: Polycrystal GB Thermal Grooving & Differential Sputtering ---\n";
    const std::string seed_path = "SUPPORT/multiphase_FeCu.seed";
    const std::string euler_path = "SUPPORT/multiphase_FeCu.euler";
    if (!std::filesystem::exists(seed_path) || !std::filesystem::exists(euler_path)) {
        std::cout << "  [SKIP] SUPPORT/multiphase_FeCu.{seed,euler} not found in CWD; run from BCA_working root.\n";
        return;
    }

    SimulationConfig cfg;
    cfg.enable_polycrystal = true;
    cfg.poly_seed_file = seed_path;
    cfg.poly_euler_file = euler_path;
    cfg.poly_scale_factor = -100.0;
    cfg.target_a0 = 2.866;
    cfg.temperature_K = 1050.0;
    std::srand(123u);
    PolycrystallineTarget poly(26, 55.845, 7.874, cfg, seed_path, euler_path);
    const PolyCrystalTopology& topo = poly.get_topology();
    MaterialProperties fe = MaterialDatabase::get_properties(26);
    double omega = (fe.a0 * fe.a0 * fe.a0) / 2.0;

    // 7A. Thermal grooving turns an initially flat polycrystal surface into GB grooves (+h) with flanking ridges (-h)
    SurfaceHeightField sf(100.0, 100.0, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    sf.apply_mullins_relaxation(0.5, 1050.0, fe, omega, 0.38, -1.0, &topo, 0.20, 0.0, -1.0, 0.65);
    SurfaceStatistics st_hot = sf.compute_statistics();

    SurfaceHeightField sf_cold(100.0, 100.0, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    sf_cold.apply_mullins_relaxation(0.5, 300.0, fe, omega, 0.38, -1.0, &topo, 0.20, 0.0, -1.0, 0.65);
    SurfaceStatistics st_cold = sf_cold.compute_statistics();

    std::cout << "  GB groove @ 1050K: Rq=" << st_hot.rms_roughness_Rq_A << " A | Rz=" << st_hot.peak_valley_Rz_A
              << " A (h=[" << st_hot.min_height_A << "," << st_hot.max_height_A << "]) | net_vol=" << st_hot.net_volume_A3 << "\n";
    require(std::abs(st_hot.net_volume_A3) < 1.0e-10, "Mullins GB thermal grooving must conserve total solid volume identically");
    require(st_hot.rms_roughness_Rq_A > 0.05 && st_hot.max_height_A > 0.05 && st_hot.min_height_A < -0.02,
            "1050 K polycrystal must develop +h GB grooves balanced by -h flanking ridges");
    require(st_cold.rms_roughness_Rq_A < 1.0e-9, "300 K frozen diffusivity must suppress thermal GB grooving");

    // 7A-bis. Vanishing-grain pit guard: when an emerging surface grain shrinks toward r -> r_dissolve,
    // its groove taper + screened Green's kernel must cleanly extinguish local pit spikes rather than pinning a deep crater
    PolyCrystalTopology topo_vanish = topo;
    int target_gid = topo_vanish.get_voxel_at({0.5, 0.0, 0.0}).grain_id;
    topo_vanish.get_seed(target_gid).radius = 1.5 * fe.a0; // below r_cut -> smoothstep taper = 0
    topo_vanish.get_seed(target_gid).weight = std::pow(1.5 * fe.a0, 2);
    SurfaceHeightField sf_van(100.0, 100.0, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    sf_van.apply_mullins_relaxation(0.5, 1050.0, fe, omega, 0.38, -1.0, &topo_vanish, 0.20, 0.0, -1.0, 0.65);
    double h_at_vanish = sf_van.get_height_A({0.0, 0.0, 0.0});
    SurfaceStatistics st_van = sf_van.compute_statistics();
    std::cout << "  Vanishing grain check (gid=" << target_gid << ", r=1.5*a0): h_local=" << h_at_vanish
              << " A | max_h=" << st_van.max_height_A << " A (healthy max_h=" << st_hot.max_height_A << " A)\n";
    require(std::abs(st_van.net_volume_A3) < 1.0e-10, "Vanishing-grain taper must preserve exact volume conservation");
    require(st_van.max_height_A <= st_hot.max_height_A * 1.15 && h_at_vanish <= st_hot.max_height_A,
            "Shrinking grain near dissolution must not form a deeper pit/spike than healthy GB grooves");

    // 7B. Differential grain sputtering: contrast U_s modulation across {100} vs {110} vs {111} surface orientations
    // Build synthetic 1x1x1-grain query directly via CascadeEngine differential sputtering run vs isotropic run
    SimulationConfig c_iso;
    c_iso.incident_energy = 4000.0;
    c_iso.num_ions = 60;
    c_iso.temperature_K = 300.0;
    c_iso.cumulative_mode = true;
    c_iso.flux_defined = true;
    c_iso.flux_ions_cm2_s = 1e14;
    c_iso.control_length_x = 100.0;
    c_iso.control_length_y = 100.0;
    c_iso.enable_polycrystal = true;
    c_iso.poly_seed_file = seed_path;
    c_iso.poly_euler_file = euler_path;
    c_iso.poly_scale_factor = -100.0;
    c_iso.gb_rebake_interval = 0;
    c_iso.enable_dynamic_surface = true;
    c_iso.surface_grid_spacing_A = 4.0;
    c_iso.surface_diff_sputter_amp = 0.0;
    c_iso.export_ovito = false;
    c_iso.has_rng_seed = true;
    c_iso.rng_seed = 9001u;

    SimulationConfig c_diff = c_iso;
    c_diff.surface_diff_sputter_amp = 0.25;

    std::srand(9001u);
    PolycrystallineTarget p_iso(26, 55.845, 7.874, c_iso, seed_path, euler_path);
    Vector3D sb = p_iso.get_topology().get_box_size();
    c_iso.resolve_poly_box_and_dose_schedule(sb.y, sb.z);
    p_iso.set_rng_seed(9001u);
    PersistentDefectRegistry r_iso(6.0, c_iso.target_a0);
    CascadeEngine e_iso(c_iso, &p_iso);
    SurfaceStatistics s_iso;
    e_iso.run_cumulative(r_iso, &s_iso);

    std::srand(9001u);
    PolycrystallineTarget p_diff(26, 55.845, 7.874, c_diff, seed_path, euler_path);
    c_diff.resolve_poly_box_and_dose_schedule(sb.y, sb.z);
    p_diff.set_rng_seed(9001u);
    PersistentDefectRegistry r_diff(6.0, c_diff.target_a0);
    CascadeEngine e_diff(c_diff, &p_diff);
    SurfaceStatistics s_diff;
    e_diff.run_cumulative(r_diff, &s_diff);

    double exp_vol_diff = static_cast<double>(r_diff.get_surface_absorbed_vacancies() - r_diff.get_surface_absorbed_interstitials()) * omega;
    require(std::abs(s_diff.net_volume_A3 - exp_vol_diff) < 1.0e-6, "Differential sputtering must conserve surface volume");
    require(r_diff.get_sputtered_atoms() != r_iso.get_sputtered_atoms(),
            "Grain-orientation Us modulation must alter polycrystal sputter trajectory decisions");
    std::cout << "  Diff sputter: Y_iso=" << (r_iso.get_sputtered_atoms() / 60.0)
              << " vs Y_diff=" << (r_diff.get_sputtered_atoms() / 60.0) << "\n";
    std::cout << "[PASS] Test 7\n";
}

// Test 8: Oblique Bradley-Harper curvature instability & Ehrlich-Schwoebel step-edge coarsening
static void test_bh_and_es_instabilities() {
    std::cout << std::defaultfloat << std::setprecision(6);
    std::cout << "\n--- Test 8: Oblique Bradley-Harper & Ehrlich-Schwoebel Instabilities ---\n";
    const double L = 160.0;
    MaterialProperties fe = MaterialDatabase::get_properties(26);
    double omega = (fe.a0 * fe.a0 * fe.a0) / 2.0;

    // 8A. Compare near-normal (7 deg) vs mid-oblique (55 deg) vs grazing (80 deg) BH dispersion over ~6e14 cm^-2
    auto run_bh_angle = [&](double theta_deg) {
        SurfaceHeightField sf(L, L, 2.5, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
        // Symmetric isotropic perturbation across mode 2..4 (wavelengths 80, 53, 40 A)
        const double kv = 2.0 * M_PI / L;
        for (int iv = 0; iv < sf.get_Nv(); ++iv) {
            double vc = -0.5 * L + (iv + 0.5) * sf.get_dv();
            for (int iw = 0; iw < sf.get_Nw(); ++iw) {
                double wc = -0.5 * L + (iw + 0.5) * sf.get_dw();
                double h = 0.08 * (std::sin(2.0 * kv * vc) + std::sin(3.0 * kv * vc) + std::sin(4.0 * kv * vc)
                                 + std::sin(2.0 * kv * wc) + std::sin(3.0 * kv * wc) + std::sin(4.0 * kv * wc));
                sf.set_cell_height(iv, iw, h);
            }
        }
        double th = theta_deg * M_PI / 180.0;
        Vector3D bdir{std::cos(th), std::sin(th), 0.0}; // Beam projected along +v axis
        for (int k = 0; k < 1500; ++k) {
            sf.apply_ballistic_relaxation(0.5, 5000.0, fe.E_coh, bdir, 2.0, 2.0, omega);
        }
        // Compute directional energy along v (parallel to beam projection) vs w (transverse)
        double var_v = 0.0, var_w = 0.0;
        for (int iv = 0; iv < sf.get_Nv(); ++iv) {
            for (int iw = 0; iw < sf.get_Nw(); ++iw) {
                int ivp = (iv + 1) % sf.get_Nv();
                int iwp = (iw + 1) % sf.get_Nw();
                double dv_h = sf.get_cell_height(ivp, iw) - sf.get_cell_height(iv, iw);
                double dw_h = sf.get_cell_height(iv, iwp) - sf.get_cell_height(iv, iw);
                var_v += dv_h * dv_h;
                var_w += dw_h * dw_h;
            }
        }
        SurfaceStatistics st = sf.compute_statistics();
        return std::tuple<double, double, double, double>{st.rms_roughness_Rq_A, st.mean_height_A, var_v, var_w};
    };

    auto [rq7, mh7, vv7, vw7] = run_bh_angle(7.0);
    auto [rq55, mh55, vv55, vw55] = run_bh_angle(55.0);
    auto [rq80, mh80, vv80, vw80] = run_bh_angle(80.0);
    std::cout << "  BH 7 deg : Rq=" << rq7 << " (vv=" << vv7 << ", vw=" << vw7 << ")\n"
              << "  BH 55 deg: Rq=" << rq55 << " (vv=" << vv55 << ", vw=" << vw55 << ") -> k || beam\n"
              << "  BH 80 deg: Rq=" << rq80 << " (vv=" << vv80 << ", vw=" << vw80 << ") -> 90-deg rotation\n";
    require(std::abs(mh55) < 1e-12 && std::abs(mh80) < 1e-12, "BH dispersion must preserve zero mean height");
    require(rq55 > rq7 * 1.5, "Oblique 55 deg BH curvature instability must amplify ripples relative to 7 deg");
    require(vv55 > vw55, "At 55 deg, parallel ripple modulation (k || beam) must dominate transverse");
    require(vw80 > vv80, "At grazing 80 deg, ripples must undergo 90-deg mode rotation (k perp beam)");

    // 8B. Ehrlich-Schwoebel step-edge barrier coarsening inside the physical epitaxial window (750 K ~ 0.41 Tm on 512x512 A^2)
    //     plus verification of high-T thermal quenching exp(-(T / 0.45 Tm)^4) at 0.70 Tm (1268 K)
    const double L_es = 512.0;
    SurfaceHeightField sf_noes(L_es, L_es, 8.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    SurfaceHeightField sf_es(L_es, L_es, 8.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    SurfaceHeightField sf_hi_es(L_es, L_es, 8.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    const double k1 = 2.0 * M_PI / L_es;
    for (int iv = 0; iv < sf_es.get_Nv(); ++iv) {
        double vc = -0.5 * L_es + (iv + 0.5) * sf_es.get_dv();
        for (int iw = 0; iw < sf_es.get_Nw(); ++iw) {
            double wc = -0.5 * L_es + (iw + 0.5) * sf_es.get_dw();
            double h = 0.08 * (std::sin(k1 * vc) + 0.5 * std::cos(k1 * wc));
            sf_noes.set_cell_height(iv, iw, h);
            sf_es.set_cell_height(iv, iw, h);
            sf_hi_es.set_cell_height(iv, iw, h);
        }
    }
    const double rq_init = sf_es.compute_statistics().rms_roughness_Rq_A;
    sf_noes.apply_mullins_relaxation(500.0, 750.0, fe, omega, 0.38, -1.0, nullptr, 0.0, 0.0, -1.0, 0.65);
    sf_es.apply_mullins_relaxation(500.0, 750.0, fe, omega, 0.38, -1.0, nullptr, 0.0, 0.08, -1.0, 0.65);
    sf_hi_es.apply_mullins_relaxation(0.5, 1268.0, fe, omega, 0.38, -1.0, nullptr, 0.0, 0.08, -1.0, 0.65);
    SurfaceStatistics s_noes = sf_noes.compute_statistics();
    SurfaceStatistics s_es = sf_es.compute_statistics();
    SurfaceStatistics s_hi_es = sf_hi_es.compute_statistics();
    std::cout << "  ES 750K (0.41Tm, 512A, c_ES=0.08): No-ES Rq=" << s_noes.rms_roughness_Rq_A
              << " A vs ES Rq=" << s_es.rms_roughness_Rq_A
              << " A (max_slope=" << s_es.max_slope << ", <h>=" << s_es.mean_height_A << ")\n"
              << "  ES 1268K (0.70Tm quenched, 512A): init Rq=" << rq_init
              << " A -> Rq=" << s_hi_es.rms_roughness_Rq_A << " A\n";
    require(std::abs(s_es.mean_height_A) < 1e-12 && std::abs(s_hi_es.mean_height_A) < 1e-12,
            "Conserved ES mounding must preserve zero-mode volume to <1e-12 A");
    require(s_es.rms_roughness_Rq_A > s_noes.rms_roughness_Rq_A * 1.5 && s_es.max_slope < 2.0,
            "Sub-0.1 ES step barrier in 0.25-0.45 Tm must grow bounded-slope mounds instead of decaying flat");
    require(s_hi_es.rms_roughness_Rq_A < rq_init * 0.2,
            "Thermal quenching above 0.45 Tm must suppress ES runaway at 0.70 Tm so capillarity smooths the surface");
    std::cout << "[PASS] Test 8\n";
}

int main() {
    test_geometry_normal_and_splat_conservation();
    test_spectral_mullins_relaxation();
    test_receding_surface_defect_sweep();
    test_end_to_end_erosion_and_thermal_smoothing();
    test_polycrystal_dynamic_surface();
    test_downhill_funneling_and_energy_ballistic();
    test_gb_grooving_and_differential_sputtering();
    test_bh_and_es_instabilities();
    std::cout << "\nALL 8 SURFACE HEIGHT FIELD TESTS PASSED!\n";
    return 0;
}
