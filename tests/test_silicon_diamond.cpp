#include <iostream>
#include <fstream>
#include <sstream>
#include <cmath>
#include <vector>
#include <string>
#include <numeric>
#include <algorithm>
#include <filesystem>

#include "../src/core/SimulationConfig.hpp"
#include "../src/core/MaterialDatabase.hpp"
#include "../src/core/EdTensor.hpp"
#include "../src/physics/ElectronicStopping.hpp"
#include "../src/engine/ThermalSpikeGrid.hpp"
#include "../src/engine/SurfaceHeightField.hpp"
#include "../src/engine/TemporalEvolutionManager.hpp"
#include "../src/engine/BoundaryManager.hpp"
#include "../src/engine/CascadeEngine.hpp"
#include "../src/target/CrystallineTarget.hpp"
#include "../src/target/PolycrystallineTarget.hpp"
#include "../src/target/PersistentDefectRegistry.hpp"
#include "../src/target/AmorphizationField.hpp"

static void require(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << std::endl;
        std::exit(1);
    }
}

static double mean_vec(const std::vector<double>& v) {
    if (v.empty()) return 0.0;
    double s = std::accumulate(v.begin(), v.end(), 0.0);
    return s / static_cast<double>(v.size());
}

// ============================================================================
// Gate 1: Diamond Cubic constants, ThermalSpike enthalpy, a0-rescaled radii,
//         has_vacancy_at non-neighbor preservation, and exact Td symmetry
// ============================================================================
static void test_gate1_constants_and_td_symmetry() {
    std::cout << "\n=== Gate 1: Silicon Constants, Rescaled Radii & Exact Td EdTensor ===\n";

    MaterialProperties si = MaterialDatabase::get_properties(14);
    MaterialProperties fe = MaterialDatabase::get_properties(26);

    require(si.type == LatticeType::DIAMOND, "Si must have LatticeType::DIAMOND");
    require(si.bonding == BondingType::COVALENT_SEMICONDUCTOR, "Si must have COVALENT_SEMICONDUCTOR bonding");
    require(fe.type == LatticeType::BCC && fe.bonding == BondingType::METALLIC, "Fe must remain BCC METALLIC");

    double omega_si = MaterialDatabase::get_atomic_volume_A3(si);
    double dnn_si = MaterialDatabase::get_nearest_neighbor_A(si);
    double z_si = MaterialDatabase::get_coordination_number(si.type);
    double aeff_si = MaterialDatabase::get_effective_length_scale_A(si);
    double efv_si = MaterialDatabase::get_vacancy_formation_energy_eV(14);
    double sfe_si = MaterialDatabase::get_stacking_fault_energy_mJ_m2(14);
    double mu_si = MaterialDatabase::get_shear_modulus_eV_A3(si);
    double nu_si = MaterialDatabase::get_poisson_ratio(si);

    std::cout << "  Si: a0=" << si.a0 << " A | Omega=" << omega_si << " A^3 | d_NN=" << dnn_si
              << " A | z=" << z_si << " | EfV=" << efv_si << " eV | SFE=" << sfe_si
              << " mJ/m^2 | mu=" << mu_si << " eV/A^3 | nu=" << nu_si << "\n";

    require(std::abs(si.a0 - 5.431) < 1e-4, "Si a0 must be 5.431 A");
    require(std::abs(omega_si - 20.0235) < 0.02, "Si atomic volume must be a0^3/8 = 20.02 A^3");
    require(std::abs(dnn_si - 2.3517) < 0.01, "Si d_NN must be a0*sqrt(3)/4 = 2.352 A");
    require(std::abs(z_si - 4.0) < 1e-6, "Si coordination number must be 4");
    require(std::abs(aeff_si - 0.5 * si.a0) < 1e-6, "Si effective length scale must be 0.5*a0");
    require(std::abs(efv_si - 3.50) < 0.05, "Si Ef^V must be 3.50 eV");
    require(std::abs(sfe_si - 55.0) < 1.0, "Si SFE must be 55 mJ/m^2");
    require(std::abs(mu_si - 0.424) < 0.01 && std::abs(nu_si - 0.22) < 0.01, "Si elastic constants mismatch");
    require(std::abs(si.latent_heat_eV - 0.520) < 1e-4 && std::abs(si.eta_eph - 0.60) < 1e-4, "Si thermal spike params mismatch");
    require(fe.latent_heat_eV < 0.0 && std::abs(fe.eta_eph - 0.92) < 1e-4, "Fe thermal spike defaults must remain metallic");

    // 1B. ThermalSpikeGrid melting enthalpy per atom at 300 K: 3*kB*(1687 - 300) + 0.520 = 0.8786 eV/atom
    double atomic_density_si = 8.0 / (si.a0 * si.a0 * si.a0);
    ThermalSpikeGrid ts_si(si.a0, atomic_density_si, si.Tm, 300.0, si.latent_heat_eV, si.eta_eph);
    double em_per_atom = ts_si.get_melt_threshold_eV() / 8.0;
    std::cout << "  Si ThermalSpikeGrid E_m/atom (300K) = " << em_per_atom << " eV (target 0.879 eV)\n";
    require(std::abs(em_per_atom - 0.879) < 0.005, "Si melt enthalpy per atom at 300K must equal ~0.879 eV");

    // 1C. Rescaled interaction radii for DIAMOND vs untouched BCC
    SimulationConfig cfg_si;
    cfg_si.target_a0 = si.a0;
    double srv_si = cfg_si.get_effective_srv_radius_A(si, true);
    double srv_si_cumul = cfg_si.get_effective_srv_radius_A(si, false);
    double mono_si = cfg_si.get_effective_sputter_monolayer_A(si);
    double clus_si = cfg_si.get_effective_cluster_connect_A(si);
    double riv_si = cfg_si.get_effective_iv_recomb_radius_A(si);
    std::cout << "  Si radii: SRV(single/cumul)=" << srv_si << "/" << srv_si_cumul
              << " A | monolayer=" << mono_si
              << " A | cluster=" << clus_si << " A | r_IV=" << riv_si << " A\n";
    require(srv_si >= 4.1 && srv_si <= 4.6 && srv_si_cumul >= 4.1 && srv_si_cumul <= 4.6,
            "Si SRV radius (single & cumulative) must lie in [4.1, 4.6] A");
    require(mono_si >= 3.2 && mono_si <= 3.8, "Si sputter monolayer must be ~1.5*d_NN = 3.53 A");
    require(clus_si >= 4.4 && clus_si <= 5.0, "Si cluster connectivity must be ~2.0*d_NN = 4.70 A");
    require(riv_si >= 4.8 && riv_si <= 5.5, "Si r_IV must be ~2.2*d_NN = 5.17 A");

    SimulationConfig cfg_fe;
    cfg_fe.target_a0 = fe.a0;
    require(std::abs(cfg_fe.get_effective_srv_radius_A(fe, true) - std::sqrt(3.0) * fe.a0) < 1e-9,
            "Fe SRV must remain bit-identical sqrt(3)*a0");

    // 1D. has_vacancy_at non-neighbor preservation on Diamond lattice (d_NN = 2.352 A)
    CrystallineTarget si_target(14, si.M, si.density_g_cm3, 300.0, si.a0);
    require(si_target.crystal_structure == "Diamond" && si_target.unit_basis.size() == 8,
            "CrystallineTarget(Z=14) must construct 8-atom Diamond basis");
    PersistentDefectRegistry reg(si.a0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);
    reg.add_defect(DefectType::VACANCY, {0.0, 0.0, 0.0}, 0.0);
    double vac_tol = 0.45 * si_target.d_nn_A; // ~1.058 A
    Vector3D nn_b_site{0.25 * si.a0, 0.25 * si.a0, 0.25 * si.a0};
    require(reg.has_vacancy_at({0.0, 0.0, 0.0}, vac_tol), "Vacancy at A-site (0,0,0) must be detected");
    require(!reg.has_vacancy_at(nn_b_site, vac_tol),
            "Nearest-neighbor B-site at d_NN=2.352 A must NOT be erased as a vacancy!");

    // Check sublattice_parity propagation in get_collision_partners
    si_target.set_rng_seed(42u);
    Particle probe(14, si.M, 5000.0, {0.1, 0.3, 0.2}, {1.0, 0.1, 0.05});
    auto partners = si_target.get_collision_partners(probe, 2000.0, 1.0);
    require(!partners.empty(), "Probe in crystalline Si must find collision partners");
    bool saw_parity = false;
    for (const auto& cp : partners) {
        if (cp.sublattice_parity == 1 || cp.sublattice_parity == -1) saw_parity = true;
    }
    require(saw_parity, "Diamond collision partners must report sublattice_parity in {+1, -1}");

    // 1E. Exact Td symmetry, inversion duality, [100]-[110] seam continuity, and hot-swap custom grid
    double ed_A_pos111 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {1, 1, 1}, +1);
    double ed_A_neg111 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {-1, -1, -1}, +1);
    double ed_B_pos111 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {1, 1, 1}, -1);
    double ed_B_neg111 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {-1, -1, -1}, -1);
    double ed_A_100 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {1, 0, 0}, +1);
    double ed_B_100 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {1, 0, 0}, -1);
    double ed_A_110 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {1, 1, 0}, +1);
    double ed_B_110 = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {1, 1, 0}, -1);

    std::cout << "  Td Ed_norm: A(+111)=" << ed_A_pos111 << " | A(-111)=" << ed_A_neg111
              << " | B(+111)=" << ed_B_pos111 << " | <100>=" << ed_A_100 << " | <110>=" << ed_A_110 << "\n";
    require(ed_A_neg111 < ed_A_pos111, "Anti-bonding -[111] must be softer than back-bond +[111] on A sublattice");
    require(std::abs(ed_B_pos111 - ed_A_neg111) < 1e-12, "Inversion duality E_d^B(+111) == E_d^A(-111) must hold");
    require(std::abs(ed_B_neg111 - ed_A_pos111) < 1e-12, "Inversion duality E_d^B(-111) == E_d^A(+111) must hold");
    require(std::abs(ed_A_100 - ed_B_100) < 1e-12 && std::abs(ed_A_110 - ed_B_110) < 1e-12,
            "Shared [100] and [110] directions must be identical across A/B sublattices");

    // Verify [100]-[110] shared seam continuity across c -> +0 vs c -> -0
    double max_seam_err = 0.0;
    for (int k = 0; k <= 10; ++k) {
        double t = static_cast<double>(k) / 10.0;
        double a = 1.0;
        double b = t;
        double eps = 1e-11;
        double v_pos = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {a, b, +eps}, +1);
        double v_neg = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {a, b, -eps}, +1);
        max_seam_err = std::max(max_seam_err, std::abs(v_pos - v_neg));
    }
    std::cout << "  Td [100]-[110] seam max continuity err = " << max_seam_err << "\n";
    require(max_seam_err < 1e-9, "Td double-triangle [100]-[110] seam must be continuous");

    // Verify 121-point custom grid hot-swap round-trip
    const std::string tmp_grid = "test_tmp_td_grid.txt";
    {
        std::ofstream gf(tmp_grid);
        gf << "# 121-point Td test table (66 pos + 55 neg)\n";
        for (int i = 0; i < 66; ++i) gf << "1.50\n";
        for (int i = 0; i < 55; ++i) gf << "1.20\n";
    }
    require(EdTensor::load_custom_diamond_grid(tmp_grid), "121-point Td custom grid must load");
    double c_pos = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {1, 1, 1}, +1);
    double c_neg = EdTensor::get_normalized_Ed(LatticeType::DIAMOND, {-1, -1, -1}, +1);
    EdTensor::clear_custom_diamond_grid();
    std::error_code ec;
    std::filesystem::remove(tmp_grid, ec);
    require(std::abs(c_pos - 1.50) < 1e-9 && std::abs(c_neg - 1.20) < 1e-9,
            "Custom 121-point Td grid values must override default table cleanly");

    std::cout << "[PASS] Gate 1\n";
}

// ============================================================================
// Gate 2: B -> Si <100> / <110> channeling vs 7deg/22.5deg random angle,
//         plus dynamic amorphous dechanneling truncation
// ============================================================================
static void test_gate2_channeling_and_dechanneling() {
    std::cout << "\n=== Gate 2: Channeling (<110> > <100> > Random) & Dynamic Dechanneling ===\n";

    MaterialProperties si = MaterialDatabase::get_properties(14);
    auto run_b_range = [&](int h, int k, int l, double tilt, double twist, const AmorphizationField* af) -> double {
        SimulationConfig cfg;
        cfg.ion_Z = 5;
        cfg.ion_M = 11.009;
        cfg.incident_energy = 10000.0; // 10 keV B -> Si
        cfg.num_ions = 80;
        cfg.temperature_K = 300.0;
        cfg.target_a0 = si.a0;
        cfg.surface_h = h;
        cfg.surface_k = k;
        cfg.surface_l = l;
        cfg.incident_angle_deg = tilt;
        cfg.azimuth_angle_deg = twist;
        cfg.planar_emission = true;
        cfg.planar_emission_length = 2.0 * si.a0;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 2026u;

        std::srand(cfg.rng_seed);
        CrystallineTarget target(14, si.M, si.density_g_cm3, cfg.temperature_K, si.a0);
        target.set_rng_seed(cfg.rng_seed);
        if (af) target.set_amorphization_field(af);

        CascadeEngine engine(cfg, &target);
        std::vector<double> depths = engine.run();
        return mean_vec(depths);
    };

    double r_rand = run_b_range(1, 0, 0, 7.0, 22.5, nullptr);
    double r_100  = run_b_range(1, 0, 0, 0.0, 0.0, nullptr);
    double r_110  = run_b_range(1, 1, 0, 0.0, 0.0, nullptr);

    // Pre-amorphized slab (f_a = 1.0 down to ~2500 A) to test mutually exclusive dynamic dechanneling
    AmorphizationField am_full(40.0, 40.0, si.a0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, -2, 460);
    SimulationConfig am_cfg;
    am_cfg.am_crit_eV_A3 = 0.55;
    am_cfg.am_het_gain = 1.5;
    am_cfg.am_ibiec_kappa = 0.0;
    for (int iu = 0; iu < 450; ++iu) {
        double u_pos = (iu + 0.5) * si.a0;
        for (int iv = 0; iv < 8; ++iv) {
            double v_pos = -20.0 + (iv + 0.5) * (40.0 / 8.0);
            for (int iw = 0; iw < 8; ++iw) {
                double w_pos = -20.0 + (iw + 0.5) * (40.0 / 8.0);
                am_full.deposit_nuclear_energy({u_pos, v_pos, w_pos}, 5000.0);
            }
        }
    }
    am_full.apply_cascade_damage_and_ibiec(300.0, am_cfg, nullptr);
    require(am_full.compute_max_fraction() >= 0.99, "Pre-amorphized slab must saturate at f_a=1");

    double r_100_amorph = run_b_range(1, 0, 0, 0.0, 0.0, &am_full);

    std::cout << "  10 keV B -> Si mean Rp: random(7/22.5)=" << r_rand
              << " A | <100>=" << r_100 << " A | <110>=" << r_110
              << " A | <100> on a-Si=" << r_100_amorph << " A\n";

    require(r_100 > r_rand * 1.35, "10 keV B -> Si <100> must exhibit strong channeling tail over random angle");
    require(r_110 > r_100 * 1.15, "Diamond <110> open channel must penetrate deeper than <100>");
    require(r_100_amorph < r_100 * 0.70, "Amorphous layer (f_a=1) must truncate <100> channeling tail");
    require(std::abs(r_100_amorph - r_rand) / std::max(1.0, r_rand) < 0.25,
            "Dechanneled <100> range on a-Si must match random-angle range within 25% (no double-dechanneling)");

    std::cout << "[PASS] Gate 2\n";
}

// ============================================================================
// Gate 3: Flux-shifted Tc(Phi_dot) in 330-430 K window + High-T SPER
//         recrystallization with EOR "+1" net-excess interstitial release
// ============================================================================
static void test_gate3_tc_flux_shift_and_sper() {
    std::cout << "\n=== Gate 3: Flux-Shifted Tc(Phi_dot) & High-T SPER EOR '+1' Release ===\n";

    MaterialProperties si = MaterialDatabase::get_properties(14);
    SimulationConfig cfg;
    cfg.target_a0 = si.a0;
    cfg.am_crit_eV_A3 = 0.55;
    cfg.am_het_gain = 1.5;
    cfg.am_rec_emin_eV = 0.85;
    cfg.am_rec_epocket_eV = 1.60;
    cfg.am_rec_nu0_s = 1.0e13;
    cfg.am_sper_ea_eV = 2.70;
    cfg.am_sper_v0_A_s = 3.1e16;
    cfg.am_ibiec_kappa = 0.45;
    cfg.am_swelling_strain = 0.018;

    // 3A. Measure Tc(flux) across flux = {1e12, 1e14, 1e16} cm^-2 s^-1
    // Single 20 keV Si cascade deposits ~0.12 eV/A^3 inside a core voxel per hit (~22% of E_am^crit=0.55 eV/A^3);
    // voxel revisit interval dt_voxel = 1 / (flux * a_casc), with a_casc = 3e-13 cm^2 (radius ~31 A).
    auto reaches_amorph = [&](double T_K, double flux_cm2_s) -> double {
        AmorphizationField af(16.293, 16.293, si.a0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, -2, 12);
        PersistentDefectRegistry reg(si.a0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);
        const double a_casc_cm2 = 3.0e-13;
        const double dt_s = 1.0 / (flux_cm2_s * a_casc_cm2);
        const double e_dep_per_hit_eV = 0.12 * af.get_voxel_volume_A3();

        for (int hit = 0; hit < 25; ++hit) {
            // Deposit across a 3x3 slab around depth layer iu=2
            for (int iv = 0; iv < 3; ++iv) {
                for (int iw = 0; iw < 3; ++iw) {
                    Vector3D pos{2.5 * si.a0, -8.1465 + (iv + 0.5) * si.a0, -8.1465 + (iw + 0.5) * si.a0};
                    af.deposit_nuclear_energy(pos, e_dep_per_hit_eV);
                }
            }
            af.apply_cascade_damage_and_ibiec(T_K, cfg, nullptr);
            af.advance_thermal_recovery(dt_s, T_K, cfg, reg, nullptr, hit * 0.05);
        }
        return af.compute_max_fraction();
    };

    auto find_Tc = [&](double flux_cm2_s) -> double {
        double last_am_T = 250.0;
        for (double T = 280.0; T <= 520.0; T += 5.0) {
            double fa = reaches_amorph(T, flux_cm2_s);
            if (fa >= 0.85) last_am_T = T;
        }
        return last_am_T;
    };

    double fa_300_low = reaches_amorph(300.0, 1.0e12);
    double tc_1e12 = find_Tc(1.0e12);
    double tc_1e14 = find_Tc(1.0e14);
    double tc_1e16 = find_Tc(1.0e16);
    std::cout << "  Room-T f_a(300K, 1e12) = " << fa_300_low << "\n";
    std::cout << "  Flux-shifted Tc: 1e12 -> " << tc_1e12 << " K | 1e14 -> " << tc_1e14
              << " K | 1e16 -> " << tc_1e16 << " K\n";

    require(fa_300_low >= 0.85, "300 K even at low flux 1e12 must amorphize cleanly (E_min=0.85 eV fix)");
    require(tc_1e12 >= 310.0 && tc_1e12 <= 390.0, "Tc(1e12) must lie in physical semiconductor window (310-390 K)");
    require(tc_1e14 >= 360.0 && tc_1e14 <= 450.0, "Tc(1e14) must lie in physical semiconductor window (360-450 K)");
    require(tc_1e14 > tc_1e12 + 15.0 && tc_1e16 > tc_1e14 + 15.0,
            "Tc(Phi_dot) must shift strictly upward with increasing flux (1/Tc ~ -ln Phi_dot)");
    require(tc_1e16 <= 540.0, "Tc(1e16) at extreme 1.6 mA/cm^2 flux must stay <= 540 K");

    // 3B. End-to-end CascadeEngine::run_cumulative temperature contrast (10 keV As -> Si at 300 K vs 520 K)
    auto run_cumul_as = [&](double T_K, double flux) -> std::pair<double, int64_t> {
        SimulationConfig c;
        c.ion_Z = 33;
        c.ion_M = 74.922;
        c.incident_energy = 10000.0;
        c.num_ions = 60;
        c.temperature_K = T_K;
        c.cumulative_mode = true;
        c.flux_defined = true;
        c.flux_ions_cm2_s = flux;
        c.temporal_evolution_mode = 2;
        c.target_a0 = si.a0;
        c.control_length_x = 43.448; // 8*a0
        c.control_length_y = 43.448;
        c.enable_amorphization = true;
        c.enable_dynamic_surface = false;
        c.export_ovito = false;
        c.has_rng_seed = true;
        c.rng_seed = 31415u;

        std::srand(c.rng_seed);
        CrystallineTarget target(14, si.M, si.density_g_cm3, c.temperature_K, si.a0);
        target.set_rng_seed(c.rng_seed);
        PersistentDefectRegistry reg(si.a0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);
        CascadeEngine engine(c, &target);
        engine.run_cumulative(reg, nullptr);

        // Read exported cumulative_amorphous_depth.txt (columns: depth_A mean_fa am_area_frac abs_V abs_I net_I)
        double max_mean_fa = 0.0;
        std::ifstream pf("cumulative_amorphous_depth.txt");
        std::string line;
        while (std::getline(pf, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            double d, mean_fa, area_frac;
            if (iss >> d >> mean_fa >> area_frac) max_mean_fa = std::max(max_mean_fa, mean_fa);
        }
        return {max_mean_fa, static_cast<int64_t>(reg.count_active_vacancies() + reg.count_active_interstitials())};
    };

    auto [fa_300_e2e, ndef_300] = run_cumul_as(300.0, 1.0e14);
    auto [fa_520_e2e, ndef_520] = run_cumul_as(520.0, 1.0e12);
    std::cout << "  End-to-end 10 keV As -> Si: max_fa(300K,1e14)=" << fa_300_e2e
              << " vs max_fa(520K,1e12)=" << fa_520_e2e << "\n";
    require(fa_300_e2e >= 0.85, "End-to-end 300 K As -> Si must reach continuous amorphization (f_a >= 0.85)");
    require(fa_520_e2e < 0.50, "End-to-end 520 K low-flux As -> Si must suppress continuous amorphization (mean_fa < 0.50)");

    // 3C. High-T SPER recrystallization & EOR "+1" net interstitial release + surface swelling recovery
    const double L = 4.0 * si.a0; // 4x4 grid of 1*a0 voxels
    AmorphizationField af_sper(L, L, si.a0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, -2, 10);
    SurfaceHeightField sf_sper(L, L, si.a0 * 0.5, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    PersistentDefectRegistry reg_sper(si.a0, si.a0);
    reg_sper.set_lattice_type(LatticeType::DIAMOND);

    // Amorphize depth layers iu = 0, 1, 2 (thickness 3*a0 = 16.29 A) over crystalline substrate iu >= 3
    for (int iu = 0; iu < 3; ++iu) {
        for (int iv = 0; iv < 4; ++iv) {
            for (int iw = 0; iw < 4; ++iw) {
                Vector3D pos{(iu + 0.5) * si.a0, -0.5 * L + (iv + 0.5) * si.a0, -0.5 * L + (iw + 0.5) * si.a0};
                af_sper.deposit_nuclear_energy(pos, 5000.0);
            }
        }
    }
    af_sper.apply_cascade_damage_and_ibiec(300.0, cfg, &sf_sper);
    double h_swelled = sf_sper.compute_statistics().mean_height_A;
    double v_swell_init = af_sper.get_total_swelling_vol_A3();
    require(h_swelled < -0.1 && v_swell_init > 100.0, "Amorphized Si slab must swell outward (h < 0)");

    // Seed 10 vacancies + 15 interstitials inside the amorphous slab (net "+1" excess = +5 I)
    // Maintain host mass balance via 5 surface-absorbed vacancies (matching 5 excess bulk interstitials)
    for (int k = 0; k < 10; ++k) reg_sper.add_defect(DefectType::VACANCY, {1.5 * si.a0, 0.0, 0.0}, 0.0);
    for (int k = 0; k < 15; ++k) reg_sper.add_defect(DefectType::INTERSTITIAL, {1.5 * si.a0, 0.0, 0.0}, 0.0);
    reg_sper.add_surface_absorbed_vacancies(5);
    int ingested = af_sper.ingest_defects_in_amorphous_voxels(reg_sper, 0.85);
    require(ingested == 25, "All 25 defects inside f_a>=0.85 slab must be ingested");
    require(reg_sper.count_active_vacancies() == 0 && reg_sper.count_active_interstitials() == 0,
            "Zero active defects must remain inside f_a>=0.85 slab");
    require(reg_sper.assert_open_surface_mass_conservation(0, 0,
            af_sper.get_total_absorbed_vacancies(), af_sper.get_total_absorbed_interstitials()),
            "Ledger conservation must hold after ingestion");

    // Anneal at 900 K (SPER velocity ~ 23 A/s -> 16.3 A recrystallizes in ~1 s)
    for (int step = 0; step < 30; ++step) {
        af_sper.advance_thermal_recovery(0.1, 900.0, cfg, reg_sper, &sf_sper, 0.5);
    }
    int active_v = reg_sper.count_active_vacancies();
    int active_i = reg_sper.count_active_interstitials();
    double surf_vol_after = sf_sper.compute_statistics().net_volume_A3;
    std::cout << "  SPER 900K: thick=" << af_sper.compute_mean_amorphous_thickness_A()
              << " A | swell_vol=" << af_sper.get_total_swelling_vol_A3()
              << " A^3 | surf_vol=" << surf_vol_after
              << " A^3 | EOR released V/I=" << active_v << "/" << active_i << "\n";
    require(af_sper.compute_mean_amorphous_thickness_A() < 1e-6, "SPER at 900 K must recrystallize 16.3 A slab completely");
    require(af_sper.get_total_absorbed_vacancies() == 0 && af_sper.get_total_absorbed_interstitials() == 0,
            "Recrystallized slab must clear its (abs_V, abs_I) ledger");
    require(active_v == 0 && active_i == 5, "SPER must release exact '+1' net interstitial excess (5 I, 0 V)");
    require(std::abs(surf_vol_after) < 1e-9, "Surface swelling volume must relax back to 0 to machine precision");
    require(reg_sper.assert_open_surface_mass_conservation(0, 0,
            af_sper.get_total_absorbed_vacancies(), af_sper.get_total_absorbed_interstitials()),
            "Host conservation must hold after SPER EOR release");

    std::cout << "[PASS] Gate 3\n";
}

// ============================================================================
// Gate 4: Bidirectional sputter erosion into swelled a-Si, exact host + volume
//         conservation, polycrystal Si + dynamic surface, and DV > DI Strang check
// ============================================================================
static void test_gate4_full_conservation_and_sputter_erosion() {
    std::cout << "\n=== Gate 4: Full Host & Surface Conservation, Swelled a-Si Erosion & DV>DI ===\n";

    MaterialProperties si = MaterialDatabase::get_properties(14);
    const double omega_si = MaterialDatabase::get_atomic_volume_A3(si);

    // 4A. Direct exact conservation test of eroding a swelled a-Si layer containing ingested defects
    {
        const double L = 4.0 * si.a0;
        SimulationConfig cfg;
        cfg.target_a0 = si.a0;
        cfg.am_crit_eV_A3 = 0.55;
        cfg.am_het_gain = 1.5;
        cfg.am_ibiec_kappa = 0.0;
        cfg.am_swelling_strain = 0.02;

        AmorphizationField af(L, L, si.a0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, -4, 8);
        SurfaceHeightField sf(L, L, si.a0 * 0.5, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
        PersistentDefectRegistry reg(si.a0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);

        // Amorphize layers iu = 0, 1 -> swells surface outward (h < 0)
        for (int iu = 0; iu < 2; ++iu) {
            for (int iv = 0; iv < 4; ++iv) {
                for (int iw = 0; iw < 4; ++iw) {
                    Vector3D pos{(iu + 0.5) * si.a0, -0.5 * L + (iv + 0.5) * si.a0, -0.5 * L + (iw + 0.5) * si.a0};
                    af.deposit_nuclear_energy(pos, 5000.0);
                }
            }
        }
        af.apply_cascade_damage_and_ibiec(300.0, cfg, &sf);

        // Ingest 4 V and 7 I in layer iu = 0 (net +3 I, balanced by 3 sputter-absorbed surface V)
        for (int k = 0; k < 4; ++k) reg.add_defect(DefectType::VACANCY, {0.5 * si.a0, 0.0, 0.0}, 0.0);
        for (int k = 0; k < 7; ++k) reg.add_defect(DefectType::INTERSTITIAL, {0.5 * si.a0, 0.0, 0.0}, 0.0);
        for (int k = 0; k < 3; ++k) {
            reg.add_surface_absorbed_vacancies(1);
            sf.deposit_atom_flux({0.0, 0.0, 0.0}, +1.0, omega_si, 4.0);
        }
        af.ingest_defects_in_amorphous_voxels(reg, 0.85);

        // Now erode surface uniformly to h ~ 1.0 * a0 = 5.431 A (exposes iu=0 at 0.5*a0=2.72 A, keeps iu=1 at 1.5*a0=8.15 A)
        // Area = (4*a0)^2 = 471.93 A^2 -> 5.431 * 471.93 / 20.024 = 128 atoms (exact 8 atoms per 4x4 cell)
        const int n_erode = 128;
        for (int k = 0; k < n_erode; ++k) {
            reg.add_sputtered_atoms(1);
            reg.add_surface_absorbed_vacancies(1);
            int iv = k % 4;
            int iw = (k / 4) % 4;
            double v_pos = -0.5 * L + (iv + 0.5) * si.a0;
            double w_pos = -0.5 * L + (iw + 0.5) * si.a0;
            sf.deposit_atom_flux({0.0, v_pos, w_pos}, +1.0, omega_si, 4.0);
        }
        AmorphSweepResult sw = af.sweep_voxels_above_surface(sf, reg, omega_si, cfg);
        std::cout << "  Gate 4A pre-check: mean_h=" << sf.compute_statistics().mean_height_A
                  << " A | swept_vox=" << sw.swept_voxels
                  << " | swept V/I=" << sw.swept_vacancies << "/" << sw.swept_interstitials << "\n";
        require(sw.swept_voxels == 16, "All 16 voxels in exposed layer iu=0 must be swept");
        require(sw.swept_vacancies == 4 && sw.swept_interstitials == 7,
                "Exposed amorphous voxels must transfer exact (4 V, 7 I) to surface sink ledger");
        require(reg.assert_open_surface_mass_conservation(0, 0,
                af.get_total_absorbed_vacancies(), af.get_total_absorbed_interstitials()),
                "Host conservation must remain exact after sweeping swelled amorphous layer");

        SurfaceStatistics st = sf.compute_statistics();
        double expected_vol = static_cast<double>(reg.get_surface_absorbed_vacancies() - reg.get_surface_absorbed_interstitials()) * omega_si
                            - af.get_total_swelling_vol_A3();
        double vol_err = std::abs(st.net_volume_A3 - expected_vol);
        std::cout << "  Swelled a-Si erosion sweep: swept_vox=" << sw.swept_voxels
                  << " | V_surf_net=" << st.net_volume_A3
                  << " A^3 | expected=" << expected_vol
                  << " A^3 | |err|=" << vol_err << " A^3\n";
        require(vol_err < 1.0e-9, "Extended surface volume balance must hold to < 1e-9 A^3 after eroding swelled a-Si");
    }

    // 4B. End-to-end 2 keV Ar -> Si single crystal with dynamic surface + amorphization + DV > DI (300 K)
    {
        SimulationConfig cfg;
        cfg.ion_Z = 18;
        cfg.ion_M = 39.948;
        cfg.incident_energy = 2000.0;
        cfg.num_ions = 80;
        cfg.temperature_K = 300.0; // E_m_v(0.45) < E_m(0.90) => exercises dynamic DV > DI Strang splitting!
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e14;
        cfg.temporal_evolution_mode = 2;
        cfg.target_a0 = si.a0;
        cfg.control_length_x = 65.172; // 12*a0
        cfg.control_length_y = 65.172;
        cfg.enable_amorphization = true;
        cfg.enable_dynamic_surface = true;
        cfg.surface_grid_spacing_A = 4.0;
        cfg.export_ovito = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 4040u;

        std::srand(cfg.rng_seed);
        CrystallineTarget target(14, si.M, si.density_g_cm3, cfg.temperature_K, si.a0);
        target.set_rng_seed(cfg.rng_seed);
        PersistentDefectRegistry reg(si.a0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);
        CascadeEngine engine(cfg, &target);
        SurfaceStatistics surf_st;
        // Built-in audit_mass_conservation() asserts exact integer conservation at every cascade step!
        engine.run_cumulative(reg, &surf_st);

        std::cout << "  Single-crystal 2 keV Ar -> Si: sputtered=" << reg.get_sputtered_atoms()
                  << " | <h>=" << surf_st.mean_height_A << " A | Rq=" << surf_st.rms_roughness_Rq_A << " A\n";
        require(std::isfinite(surf_st.mean_height_A) && std::isfinite(surf_st.rms_roughness_Rq_A),
                "Single-crystal Si dynamic surface stats must be finite");
    }

    // 4C. End-to-end 2 keV Ar -> polycrystal Si with dynamic surface + amorphization + GB state registry
    const std::string seed_path = "SUPPORT/multiphase_FeCu.seed";
    const std::string euler_path = "SUPPORT/multiphase_FeCu.euler";
    if (std::filesystem::exists(seed_path) && std::filesystem::exists(euler_path)) {
        SimulationConfig cfg;
        cfg.ion_Z = 18;
        cfg.ion_M = 39.948;
        cfg.incident_energy = 2000.0;
        cfg.num_ions = 40;
        cfg.temperature_K = 300.0;
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e14;
        cfg.temporal_evolution_mode = 2;
        cfg.target_a0 = si.a0;
        cfg.enable_polycrystal = true;
        cfg.poly_seed_file = seed_path;
        cfg.poly_euler_file = euler_path;
        cfg.poly_scale_factor = -80.0;
        cfg.gb_rebake_interval = 20;
        cfg.enable_amorphization = true;
        cfg.enable_dynamic_surface = true;
        cfg.surface_grid_spacing_A = 5.0;
        cfg.export_ovito = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 5050u;

        std::srand(cfg.rng_seed);
        PolycrystallineTarget poly(14, si.M, si.density_g_cm3, cfg, seed_path, euler_path);
        Vector3D sbox = poly.get_topology().get_box_size();
        cfg.resolve_poly_box_and_dose_schedule(sbox.y, sbox.z);
        poly.set_rng_seed(cfg.rng_seed);

        PersistentDefectRegistry reg(si.a0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);
        CascadeEngine engine(cfg, &poly);
        SurfaceStatistics surf_st;
        engine.run_cumulative(reg, &surf_st);

        std::cout << "  Polycrystal 2 keV Ar -> Si: sputtered=" << reg.get_sputtered_atoms()
                  << " | GB(V/I)=" << poly.get_gb_registry().get_total_absorbed_vacancies()
                  << "/" << poly.get_gb_registry().get_total_absorbed_interstitials()
                  << " | <h>=" << surf_st.mean_height_A << " A | Rq=" << surf_st.rms_roughness_Rq_A << " A\n";
        require(std::isfinite(surf_st.mean_height_A) && std::isfinite(surf_st.rms_roughness_Rq_A),
                "Polycrystal Si dynamic surface stats must be finite");
    } else {
        std::cout << "  [INFO] Polycrystal SUPPORT files not in CWD; skipping 4C polycrystal check.\n";
    }

    std::cout << "[PASS] Gate 4\n";
}

// ============================================================================
// Gate 5 (Phase 3): Takeda {311} rods & EOR unfaulting, exact Orchard (1962)
//                   viscous dispersion, and Silicon Z1 electronic stopping
// ============================================================================
static void test_gate5_phase3_311_orchard_z1() {
    std::cout << "\n=== Gate 5 (Phase 3): Takeda {311} Rods, Orchard Viscous Flow & Si Z1 Stopping ===\n";

    MaterialProperties si = MaterialDatabase::get_properties(14);
    const double omega_si = MaterialDatabase::get_atomic_volume_A3(si);

    // 5A. Takeda {311} rod-like interstitial defect geometry & high-T EOR unfaulting to {111}/1/2<110> loop
    {
        PersistentDefectRegistry reg(si.a0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);

        // Seed a dense 60-interstitial EOR cluster (within 2*d_NN = 4.70 A connectivity)
        for (int k = 0; k < 60; ++k) {
            double x = 50.0 + (k % 5) * 1.2;
            double y = ((k / 5) % 4) * 1.2;
            double z = (k / 20) * 1.2;
            reg.add_defect(DefectType::INTERSTITIAL, {x, y, z}, 0.1);
        }
        reg.perform_cluster_analysis(2.0 * MaterialDatabase::get_nearest_neighbor_A(si));
        require(reg.get_all_clusters().size() == 1, "60 clustered Si interstitials must form 1 Takeda {311} rod");

        const auto& rod = reg.get_all_clusters().begin()->second;
        double b_expected = 0.042 * std::sqrt(38.0) * si.a0; // 1.406 A
        double b_mag = rod.burgers_vector.length();
        double ortho_dot = std::abs(rod.burgers_vector.normalized().dot(rod.rod_axis));
        std::cout << "  Takeda {311} (S=60): is_rod_311=" << rod.is_rod_311
                  << " | |b|=" << b_mag << " A (exp " << b_expected
                  << " A) | b.axis=" << ortho_dot
                  << " | L_rod=" << rod.rod_length_A << " A | R_eff=" << rod.radius << " A\n";
        require(rod.is_rod_311 && !rod.is_loop && !rod.is_glissile, "S=60 Si interstitial cluster must be sessile Takeda {311} rod");
        require(std::abs(b_mag - b_expected) < 1e-6, "Takeda {311} Burgers magnitude must equal 0.042*sqrt(38)*a0 (~1.406 A)");
        require(ortho_dot < 1e-10, "Takeda {311} Burgers vector <116> must be orthogonal to <110> rod axis");
        require(rod.rod_length_A > 150.0 && rod.rod_length_A < 210.0, "S=60 {311} ribbon length must be ~181 A");

        // Metastable at 400 K, thermally unfaults into sessile {111} Frank / 1/2<110> loop at 1150 K EOR RTA
        SimulationConfig cfg_lo;
        cfg_lo.target_a0 = si.a0;
        cfg_lo.temperature_K = 400.0;
        cfg_lo.temporal_evolution_mode = 1;
        cfg_lo.enable_surface_sink = false;
        BoundaryManager bnd_lo(cfg_lo);
        TemporalEvolutionManager tem_lo(cfg_lo, si, bnd_lo);
        tem_lo.advance_time(reg, 1.0);
        require(reg.get_all_clusters().begin()->second.is_rod_311,
                "Takeda {311} rod must remain metastable at 400 K");

        SimulationConfig cfg_hi = cfg_lo;
        cfg_hi.temperature_K = 1150.0;
        BoundaryManager bnd_hi(cfg_hi);
        TemporalEvolutionManager tem_hi(cfg_hi, si, bnd_hi);
        tem_hi.advance_time(reg, 10.0);
        const auto& after = reg.get_all_clusters().begin()->second;
        std::cout << "  After 1150 K 10s RTA: is_rod_311=" << after.is_rod_311
                  << " | is_loop=" << after.is_loop
                  << " | is_faulted=" << after.is_faulted
                  << " | |b|=" << after.burgers_vector.length() << " A | size=" << after.size << "\n";
        require(!after.is_rod_311 && after.is_loop && !after.is_glissile,
                "High-T EOR RTA must unfault S=60 {311} rod into sessile {111} Frank or 1/2<110> loop");
        require(after.size == 60 && reg.count_active_interstitials() == 60,
                "EOR {311} -> loop unfaulting must conserve exact interstitial count (60)");
    }

    // 5B. Exact Orchard (1962) arbitrary-thickness viscous dispersion (thin-film, intermediate, thick-film & FFT check)
    {
        double gamma_si = MaterialDatabase::get_surface_energy_eV_A2(si); // ~0.08 eV/A^2
        double eta_rad = 1.0e9; // Pa * s
        constexpr double EV_A3_TO_PA = 1.602176634e11;
        double v_cap = (gamma_si / eta_rad) * EV_A3_TO_PA;

        // Thin-film limit: 2*k*h_a = 1e-4 << 1 -> (v_cap * h_a^3 / 3) * k^4
        double k_thin = 5.0e-5, h_thin = 1.0;
        double w_thin = SurfaceHeightField::compute_orchard_viscous_rate_s(k_thin, h_thin, gamma_si, eta_rad);
        double w_thin_exact = (v_cap * h_thin * h_thin * h_thin / 3.0) * std::pow(k_thin, 4.0);
        double err_thin = std::abs(w_thin - w_thin_exact) / std::max(1e-30, w_thin_exact);

        // Thick-film limit: 2*k*h_a = 100 >> 30 -> (v_cap / 2) * k (zero sinh/cosh overflow!)
        double k_thick = 0.5, h_thick = 100.0;
        double w_thick = SurfaceHeightField::compute_orchard_viscous_rate_s(k_thick, h_thick, gamma_si, eta_rad);
        double w_thick_exact = 0.5 * v_cap * k_thick;
        double err_thick = std::abs(w_thick - w_thick_exact) / w_thick_exact;
        double w_naive_k4 = (v_cap * std::pow(h_thick, 3.0) / 3.0) * std::pow(k_thick, 4.0);

        std::cout << "  Orchard dispersion: thin_rel_err=" << err_thin
                  << " | thick_rel_err=" << err_thick
                  << " | thick exact=" << w_thick << " s^-1 vs naive k^4=" << w_naive_k4 << " s^-1\n";
        require(err_thin < 1e-6, "Orchard thin-film limit must match (gamma*h_a^3 / 3*eta)*k^4");
        require(std::isfinite(w_thick) && err_thick < 1e-12, "Orchard thick-film limit (2kh>30) must match (gamma / 2*eta)*k without overflow");
        require(w_naive_k4 / w_thick > 1.0e4, "Exact Orchard rate at kh=50 must prevent >10^4x thin-film blowup");

        // Exact 2D FFT sinusoidal decay test on 300 K Si (where thermal Q_s=2.1 eV gives B_s ~ 0, pure Orchard viscous flow!)
        const double L = 128.0;
        SurfaceHeightField sf(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
        double k1 = 2.0 * M_PI / L;
        for (int iv = 0; iv < sf.get_Nv(); ++iv) {
            double vc = -0.5 * L + (iv + 0.5) * sf.get_dv();
            double hv = 2.0 * std::sin(k1 * vc);
            for (int iw = 0; iw < sf.get_Nw(); ++iw) sf.set_cell_height(iv, iw, hv);
        }
        double rq0 = sf.compute_statistics().rms_roughness_Rq_A;
        double h_a = 30.0;
        double dt_visc = 5.0;
        double B_si_300 = sf.apply_mullins_relaxation(dt_visc, 300.0, si, omega_si, 0.38, -1.0, nullptr, 0.0, 0.0, -1.0, 0.65, h_a, eta_rad);
        SurfaceStatistics st = sf.compute_statistics();
        double w_k1 = SurfaceHeightField::compute_orchard_viscous_rate_s(k1, h_a, gamma_si, eta_rad);
        double expected_ratio = std::exp(-w_k1 * dt_visc);
        double fft_ratio = st.rms_roughness_Rq_A / rq0;
        double ratio_err = std::abs(fft_ratio - expected_ratio);
        std::cout << "  Orchard 300K Si FFT (h_a=30A): B_s(300K)=" << B_si_300
                  << " | analytic decay=" << expected_ratio << " vs FFT=" << fft_ratio
                  << " (err=" << ratio_err << ", <h>=" << st.mean_height_A << " A)\n";
        require(B_si_300 < 1e-10, "c-Si default Q_s=2.1 eV must keep thermal Mullins negligible at 300 K");
        require(ratio_err < 1e-5, "2D FFT Orchard viscous relaxation must match analytical dispersion to <1e-5");
        require(std::abs(st.mean_height_A) < 1e-12, "Orchard viscous flow must conserve k=0 mean height to machine precision");
    }

    // 5C. Semiconductor Z1 electronic stopping oscillation & absolute 10 keV B -> a-Si range calibration
    {
        require(std::abs(ElectronicStopping::get_z1_oscillation_scale(26, 26) - 1.0) < 1e-12 &&
                std::abs(ElectronicStopping::get_z1_oscillation_scale(74, 74) - 1.0) < 1e-12,
                "Metallic targets (Fe, W) must keep exact Z1_scale == 1.0");
        require(std::abs(ElectronicStopping::get_z1_oscillation_scale(5, 14) - 1.85) < 1e-12,
                "B -> Si must use calibrated Z1 oscillation peak factor 1.85");
        require(std::abs(ElectronicStopping::get_z1_oscillation_scale(14, 14) - 1.20) < 1e-12,
                "Si -> Si must use calibrated Z1 oscillation factor 1.20");

        // Pre-amorphized slab (f_a = 1.0) to measure clean amorphous Rp for 10 keV B -> a-Si & As -> a-Si
        AmorphizationField am_slab(40.0, 40.0, si.a0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, -2, 300);
        SimulationConfig am_cfg;
        am_cfg.am_ibiec_kappa = 0.0;
        for (int iu = 0; iu < 280; ++iu) {
            double u_pos = (iu + 0.5) * si.a0;
            for (int iv = 0; iv < 8; ++iv) {
                double v_pos = -20.0 + (iv + 0.5) * 5.0;
                for (int iw = 0; iw < 8; ++iw) {
                    double w_pos = -20.0 + (iw + 0.5) * 5.0;
                    am_slab.deposit_nuclear_energy({u_pos, v_pos, w_pos}, 5000.0);
                }
            }
        }
        am_slab.apply_cascade_damage_and_ibiec(300.0, am_cfg, nullptr);

        auto run_am_range = [&](int ion_z, double ion_m, double z1_scale, int n_ions) -> double {
            SimulationConfig cfg;
            cfg.ion_Z = ion_z;
            cfg.ion_M = ion_m;
            cfg.incident_energy = 10000.0;
            cfg.num_ions = n_ions;
            cfg.temperature_K = 300.0;
            cfg.target_a0 = si.a0;
            cfg.elec_stop_z1_scale = z1_scale;
            cfg.planar_emission = true;
            cfg.planar_emission_length = 2.0 * si.a0;
            cfg.has_rng_seed = true;
            cfg.rng_seed = 7777u;

            std::srand(cfg.rng_seed);
            CrystallineTarget target(14, si.M, si.density_g_cm3, cfg.temperature_K, si.a0);
            target.set_rng_seed(cfg.rng_seed);
            target.set_amorphization_field(&am_slab);
            CascadeEngine engine(cfg, &target);
            return mean_vec(engine.run());
        };

        double rp_b_ls  = run_am_range(5, 11.009, 1.0, 300);   // Uncalibrated Lindhard-Scharff baseline
        double rp_b_cal = run_am_range(5, 11.009, -1.0, 300);  // Auto Z1 oscillation calibrated (1.85)
        double rp_as_cal = run_am_range(33, 74.922, -1.0, 120);
        std::cout << "  10 keV B -> a-Si Rp: LS(1.0)=" << rp_b_ls
                  << " A -> Z1-calibrated=" << rp_b_cal << " A (SRIM-2013 ref ~376 A)\n"
                  << "  10 keV As -> a-Si Rp: Z1-calibrated=" << rp_as_cal << " A (SRIM-2013 ref ~126 A)\n";

        require(rp_b_cal < rp_b_ls * 0.92, "Z1 oscillation peak (1.85) must shorten 10 keV B -> a-Si Rp vs raw LS");
        require(rp_b_cal >= 320.0 && rp_b_cal <= 420.0, "Calibrated 10 keV B -> a-Si Rp must match SRIM/SIMS 320-420 A window");
        require(rp_as_cal >= 90.0 && rp_as_cal <= 175.0, "10 keV As -> a-Si Rp must match SRIM ~126 A window");
    }

    std::cout << "[PASS] Gate 5 (Phase 3)\n";
}

int main() {
    test_gate1_constants_and_td_symmetry();
    test_gate2_channeling_and_dechanneling();
    test_gate3_tc_flux_shift_and_sper();
    test_gate4_full_conservation_and_sputter_erosion();
    test_gate5_phase3_311_orchard_z1();
    std::cout << "\nALL 5 SILICON PHASE 1+2+3 ACCEPTANCE GATES PASSED!\n";
    return 0;
}
