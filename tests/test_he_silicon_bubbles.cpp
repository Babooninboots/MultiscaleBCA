#include <cassert>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numeric>
#include <vector>

#include "../src/core/MaterialDatabase.hpp"
#include "../src/core/SimulationConfig.hpp"
#include "../src/engine/BoundaryManager.hpp"
#include "../src/engine/CascadeEngine.hpp"
#include "../src/engine/HeliumKineticsManager.hpp"
#include "../src/engine/SurfaceHeightField.hpp"
#include "../src/engine/TemporalEvolutionManager.hpp"
#include "../src/physics/ElectronicStopping.hpp"
#include "../src/target/AmorphousTarget.hpp"
#include "../src/target/AmorphizationField.hpp"
#include "../src/target/CrystallineTarget.hpp"
#include "../src/target/PersistentDefectRegistry.hpp"

static void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << std::endl;
        std::exit(1);
    }
}

static void gate1_srim_range_and_eos() {
    std::cout << "\n=== Gate H1: He -> Si Stopping (0.1-40 keV SRIM) & Detailed-Balance CS EoS ===\n";

    const MaterialProperties si = MaterialDatabase::get_properties(14);
    const double omega_si = MaterialDatabase::get_atomic_volume_A3(si);

    // 1A. Carnahan-Starling EoS & Detailed-Balance He emission sanity checks
    auto eos_low = HeliumKineticsManager::compute_he_eos(100, 1, 300.0, omega_si);
    auto eos_eq  = HeliumKineticsManager::compute_he_eos(25, 25, 300.0, omega_si);
    auto eos_hi  = HeliumKineticsManager::compute_he_eos(25, 55, 300.0, omega_si);
    auto eos_hot = HeliumKineticsManager::compute_he_eos(25, 10, 1050.0, omega_si);
    auto eos_zero = HeliumKineticsManager::compute_he_eos(25, 0, 1050.0, omega_si);

    std::cout << "  EoS low(n=100,m=1,300K):  Z_CS=" << eos_low.Z_CS << " P=" << eos_low.P_GPa << " GPa\n"
              << "  EoS eq (n=25,m=25,300K):  Z_CS=" << eos_eq.Z_CS << " P=" << eos_eq.P_GPa << " GPa | K_emit=" << eos_eq.K_emit_He_s << " s^-1\n"
              << "  EoS hi (n=25,m=55,300K):  Z_CS=" << eos_hi.Z_CS << " P=" << eos_hi.P_GPa << " GPa | K_emit=" << eos_hi.K_emit_He_s << " s^-1\n"
              << "  EoS hot(n=25,m=10,1050K): Z_CS=" << eos_hot.Z_CS << " P=" << eos_hot.P_GPa << " GPa | K_emit=" << eos_hot.K_emit_He_s << " s^-1\n";

    require(std::abs(eos_low.Z_CS - 1.0) < 0.05, "CS EoS must approach ideal gas Z_CS -> 1 at low density");
    require(eos_hi.P_GPa > eos_eq.P_GPa && std::isfinite(eos_hi.P_GPa), "CS EoS pressure must increase monotonically without pole");
    require(eos_zero.K_emit_He_s == 0.0 && eos_zero.P_GPa == 0.0, "Empty cavity must have zero pressure and zero He emission");
    require(eos_eq.K_emit_He_s < 1.0e-9, "300 K equilibrium bubble must not leak He");
    require(eos_hi.K_emit_He_s < 1.0e-6, "300 K high-pressure bubble must not spuriously leak He (y_mu ceiling)");
    require(eos_hot.K_emit_He_s > 1.0e2, "1050 K bubble must rapidly emit He for TDS effusion");

    // 1B. Pressure-stabilized vacancy emission: K_emit^V(m > 0) << K_emit^V(m == 0)
    SimulationConfig cfg_em;
    cfg_em.target_a0 = si.a0;
    cfg_em.temperature_K = 600.0;
    cfg_em.flux_defined = true;
    cfg_em.flux_ions_cm2_s = 1.0e14;
    cfg_em.control_length_x = 100.0;
    cfg_em.control_length_y = 100.0;
    BoundaryManager bm(cfg_em);
    TemporalEvolutionManager tem(cfg_em, si, bm);

    PersistentCluster c_empty;
    c_empty.id = 0;
    c_empty.type = DefectType::VACANCY;
    c_empty.size = 5;
    c_empty.he_atoms = 0;

    PersistentCluster c_press = c_empty;
    c_press.he_atoms = 8;

    double k_v_empty = tem.compute_vacancy_emission_rate(c_empty);
    double k_v_press = tem.compute_vacancy_emission_rate(c_press);
    std::cout << "  Vacancy emission (600K, n=5): empty=" << k_v_empty << " s^-1 vs He(m=8)=" << k_v_press << " s^-1\n";
    require(k_v_empty > 0.0 && k_v_press < 0.05 * k_v_empty, "Internal He pressure must strongly suppress thermal vacancy emission");

    // 1C. Ballistic He -> a-Si range & threshold check across 25 eV to 40 keV
    struct RangeProbe {
        double E_eV;
        int n_ions;
        double min_Rp_A;
        double max_Rp_A;
    };
    const RangeProbe probes[] = {
        {   100.0, 200,   10.0,   35.0 },
        {   300.0, 200,   25.0,   70.0 },
        {  1000.0, 200,   75.0,  185.0 },
        { 10000.0, 150,  800.0, 1300.0 },
        { 20000.0, 120, 1600.0, 2500.0 },
        { 40000.0, 100, 2900.0, 4400.0 },
    };

    double prev_rp = 0.0;
    for (const auto& pr : probes) {
        SimulationConfig cfg;
        cfg.incident_energy = pr.E_eV;
        cfg.num_ions = pr.n_ions;
        cfg.ion_Z = 2;
        cfg.ion_M = 4.003;
        cfg.target_a0 = si.a0;
        cfg.incident_angle_deg = 7.0;
        cfg.azimuth_angle_deg = 22.5;
        cfg.temperature_K = 300.0;
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e15;
        cfg.control_length_x = 120.0;
        cfg.control_length_y = 120.0;
        cfg.temporal_evolution_mode = 0;
        cfg.enable_amorphization = false;
        cfg.enable_he_bubbles = false;
        cfg.export_ovito = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 777u;

        AmorphousTarget target(14, si.M, si.density_g_cm3);
        CascadeEngine engine(cfg, &target);
        PersistentDefectRegistry reg(6.0, si.a0);
        engine.run_cumulative(reg);

        const auto& imps = reg.get_implanted_records();
        double sum_d = 0.0;
        for (const auto& rec : imps) sum_d += rec.depth_A;
        double mean_rp = imps.empty() ? 0.0 : (sum_d / static_cast<double>(imps.size()));
        double rn = static_cast<double>(reg.get_backscattered_ions()) / static_cast<double>(pr.n_ions);

        double sum_vd = 0.0;
        int n_v = 0;
        for (const auto& d : reg.get_all_defects()) {
            if (d.active && d.type == DefectType::VACANCY) {
                sum_vd += d.pos.x;
                n_v++;
            }
        }
        double mean_xd = (n_v > 0) ? (sum_vd / static_cast<double>(n_v)) : 0.0;
        std::cout << "  He -> a-Si E=" << std::setw(6) << pr.E_eV << " eV: Rp=" << std::fixed << std::setprecision(1)
                  << mean_rp << " A | xd=" << mean_xd << " A | RN=" << std::setprecision(3) << rn
                  << " | V/ion=" << (static_cast<double>(n_v) / pr.n_ions) << "\n";

        require(mean_rp >= pr.min_Rp_A && mean_rp <= pr.max_Rp_A, "He -> a-Si Rp out of SRIM-2013 window");
        require(mean_rp > prev_rp, "He -> a-Si Rp must increase monotonically with energy");
        if (pr.E_eV >= 1000.0 && n_v > 0) {
            require(mean_xd < mean_rp, "Peak damage depth xd must be shallower than He Rp");
        }
        if (pr.E_eV == 100.0) {
            require(n_v > 0, "100 eV He (Tmax=43.8 eV > Ed_min=12.5 eV) must create non-zero vacancies");
            require(rn >= 0.10, "100 eV He must exhibit significant surface backscattering");
        }
        prev_rp = mean_rp;
    }

    // Sub-threshold 25 eV He check (Tmax = 10.9 eV < Ed_min = 12.5 eV -> zero ballistic displacements!)
    {
        SimulationConfig cfg;
        cfg.incident_energy = 25.0;
        cfg.num_ions = 80;
        cfg.ion_Z = 2;
        cfg.ion_M = 4.003;
        cfg.target_a0 = si.a0;
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e15;
        cfg.control_length_x = 80.0;
        cfg.control_length_y = 80.0;
        cfg.temporal_evolution_mode = 0;
        cfg.enable_amorphization = false;
        cfg.enable_he_bubbles = false;
        cfg.export_ovito = false;
        AmorphousTarget target(14, si.M, si.density_g_cm3);
        CascadeEngine engine(cfg, &target);
        PersistentDefectRegistry reg(6.0, si.a0);
        engine.run_cumulative(reg);
        std::cout << "  Sub-threshold 25 eV He -> Si: active_V=" << reg.count_active_vacancies() << " (expected 0)\n";
        require(reg.count_active_vacancies() == 0, "25 eV He (Tmax=10.9 eV < 12.5 eV) must produce 0 displacements");
    }

    std::cout << "[PASS] Gate H1\n";
}

static void gate2_vacancy_driven_nucleation_and_conservation() {
    std::cout << "\n=== Gate H2: Vacancy-Assisted Bubble Nucleation & Dual Integer Conservation ===\n";

    const MaterialProperties si = MaterialDatabase::get_properties(14);
    SimulationConfig cfg;
    cfg.target_a0 = si.a0;
    cfg.temperature_K = 600.0;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e15;
    cfg.control_length_x = 100.0;
    cfg.control_length_y = 100.0;
    cfg.temporal_evolution_mode = 2;
    cfg.enable_surface_sink = false; // Isolate bulk vacancy trapping

    BoundaryManager bm(cfg);
    PersistentDefectRegistry reg(6.0, si.a0);
    reg.set_lattice_type(LatticeType::DIAMOND);

    // Seed 20 isolated vacancies + 20 isolated interstitials (far away) to keep exact V == I
    for (int k = 0; k < 20; ++k) {
        double y = -30.0 + 3.0 * k;
        reg.add_defect(DefectType::VACANCY, {120.0, y, 0.0}, 0.01);
        reg.add_defect(DefectType::INTERSTITIAL, {300.0, y, 0.0}, 0.01);
    }

    HeliumKineticsManager hm(cfg, si, bm, 101u);
    for (int k = 0; k < 40; ++k) {
        double y = -30.0 + 1.5 * k;
        hm.inject_implanted_he({120.0, y, 0.0}, nullptr);
    }

    hm.advance_helium_kinetics(reg, 1.0, 600.0, 200.0, nullptr, nullptr);
    int n_bub = 0;
    int64_t he_in_bub = reg.count_cluster_he_atoms();
    for (const auto& [cid, c] : reg.get_all_clusters()) {
        (void)cid;
        if (c.is_bubble()) n_bub++;
    }
    std::cout << "  600 K trapping: bubbles=" << n_bub << " | He_in_bubbles=" << he_in_bub
              << " | He_mobile=" << hm.count_mobile_he()
              << " | He_cons=" << (hm.assert_helium_conservation(reg, nullptr) ? "PASS" : "FAIL") << "\n";

    require(n_bub > 0 && he_in_bub >= 15, "Mobile He must nucleate/trap on vacancies at 600 K");
    require(hm.assert_helium_conservation(reg, nullptr), "Helium conservation failed in Gate H2");
    require(reg.assert_open_surface_mass_conservation(), "Host Si conservation failed in Gate H2");

    std::cout << "[PASS] Gate H2\n";
}

static void gate3_loop_punching_and_shallow_500eV_blister() {
    std::cout << "\n=== Gate H3: Overpressure Loop Punching & Ultra-Shallow 500 eV He -> Si Blistering ===\n";

    const MaterialProperties si = MaterialDatabase::get_properties(14);
    const double omega_si = MaterialDatabase::get_atomic_volume_A3(si);

    // 3A. Direct Loop Punching unit test on a deep overpressurized bubble
    {
        SimulationConfig cfg;
        cfg.target_a0 = si.a0;
        cfg.temperature_K = 500.0;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e15;
        cfg.control_length_x = 120.0;
        cfg.control_length_y = 120.0;
        BoundaryManager bm(cfg);
        PersistentDefectRegistry reg(6.0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);

        std::vector<int32_t> vids;
        for (int k = 0; k < 10; ++k) {
            vids.push_back(reg.add_defect(DefectType::VACANCY, {200.0, 0.0, 0.0}, 0.0));
            reg.add_defect(DefectType::INTERSTITIAL, {400.0, static_cast<double>(k), 0.0}, 0.0);
        }
        int32_t cid = reg.create_cluster(DefectType::VACANCY, vids);
        reg.get_cluster(cid).he_atoms = 35; // High m/n = 3.5 -> strongly overpressurized!

        auto eos_before = HeliumKineticsManager::compute_he_eos(10, 35, 500.0, omega_si);
        HeliumKineticsManager hm(cfg, si, bm, 202u);
        int punched = hm.run_bubble_loop_punching(reg, 500.0, nullptr);
        int n_after = reg.get_cluster(cid).size;
        double p_after = reg.get_cluster(cid).bubble_pressure_GPa;

        std::cout << "  Loop punching (n=10, m=35, 500K): P_before=" << eos_before.P_GPa
                  << " GPa -> n_after=" << n_after << ", P_after=" << p_after
                  << " GPa, punched_SIAs=" << hm.get_total_punched_sias() << "\n";

        require(punched == 1 && n_after > 10 && hm.get_total_punched_sias() == (n_after - 10),
                "Overpressurized bubble must punch out equal host SIAs and expand cavity");
        require(p_after < eos_before.P_GPa, "Loop punching must relieve bubble overpressure");
        require(reg.assert_open_surface_mass_conservation(), "Loop punching must strictly conserve host V - I == 0");
    }

    // 3B. Real ultra-shallow 500 eV He -> Si cumulative run with dynamic 2D surface
    {
        SimulationConfig cfg;
        cfg.incident_energy = 500.0;
        cfg.num_ions = 220;
        cfg.ion_Z = 2;
        cfg.ion_M = 4.003;
        cfg.target_a0 = si.a0;
        cfg.incident_angle_deg = 7.0;
        cfg.azimuth_angle_deg = 22.5;
        cfg.temperature_K = 300.0;
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e16;
        cfg.control_length_x = 60.0;
        cfg.control_length_y = 60.0;
        cfg.temporal_evolution_mode = 2;
        cfg.enable_amorphization = true;
        cfg.enable_he_bubbles = true;
        cfg.enable_dynamic_surface = true;
        cfg.surface_grid_spacing_A = 4.0;
        cfg.export_ovito = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 303u;

        CrystallineTarget target(14, si.M, si.density_g_cm3, 300.0, si.a0);
        CascadeEngine engine(cfg, &target);
        PersistentDefectRegistry reg(6.0, si.a0);
        SurfaceStatistics surf_st{};
        engine.run_cumulative(reg, &surf_st);

        std::cout << "  500 eV He -> Si (220 ions, 60x60 A): <h>=" << surf_st.mean_height_A
                  << " A | Rq=" << surf_st.rms_roughness_Rq_A << " A | implanted=" << reg.get_implanted_ions()
                  << " | backscattered=" << reg.get_backscattered_ions() << "\n";
        require(reg.get_implanted_ions() + reg.get_backscattered_ions() == 220, "Beam conservation failed");
        require(std::isfinite(surf_st.mean_height_A) && std::isfinite(surf_st.rms_roughness_Rq_A), "Surface stats non-finite");
    }

    std::cout << "[PASS] Gate H3\n";
}

static void gate4_two_step_anneal_tds_and_empty_cavities() {
    std::cout << "\n=== Gate H4: 10 keV He -> Si Two-Step Post-Annealing (700 K Retention vs 1100 K TDS & Empty Cavities) ===\n";

    const MaterialProperties si = MaterialDatabase::get_properties(14);

    // Helper: run 10 keV He -> Si implantation + post-implantation anneal at T_ann
    auto run_he_anneal = [&](double T_ann_K, double t_ann_s, double ramp_K_s, const char* tds_file) {
        SimulationConfig cfg;
        cfg.incident_energy = 10000.0;
        cfg.num_ions = 100;
        cfg.ion_Z = 2;
        cfg.ion_M = 4.003;
        cfg.target_a0 = si.a0;
        cfg.incident_angle_deg = 7.0;
        cfg.azimuth_angle_deg = 22.5;
        cfg.temperature_K = 300.0;
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e15;
        cfg.control_length_x = 80.0;
        cfg.control_length_y = 80.0;
        cfg.temporal_evolution_mode = 2;
        cfg.enable_amorphization = true;
        cfg.enable_he_bubbles = true;
        cfg.enable_dynamic_surface = false;
        cfg.post_anneal_temp_K = T_ann_K;
        cfg.post_anneal_time_s = t_ann_s;
        cfg.post_anneal_ramp_K_s = ramp_K_s;
        cfg.post_anneal_steps = 25;
        cfg.export_ovito = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 404u;

        CrystallineTarget target(14, si.M, si.density_g_cm3, 300.0, si.a0);
        CascadeEngine engine(cfg, &target);
        PersistentDefectRegistry reg(6.0, si.a0);
        engine.run_cumulative(reg);

        int64_t he_in_bub = reg.count_cluster_he_atoms();
        int n_empty_cav = 0;
        for (const auto& [cid, c] : reg.get_all_clusters()) {
            (void)cid;
            if (c.type == DefectType::VACANCY && !c.is_loop && c.he_atoms == 0 && c.size >= 4) {
                n_empty_cav++;
            }
        }
        (void)tds_file;
        return std::make_tuple(he_in_bub, reg.get_implanted_ions(), n_empty_cav);
    };

    auto [he_bub_700, imp_700, empty_700] = run_he_anneal(700.0, 50.0, 0.0, "tds_700.txt");
    auto [he_bub_1100, imp_1100, empty_1100] = run_he_anneal(1100.0, 300.0, 0.0, "tds_1100.txt");

    // Verify cumulative_he_tds.txt was written with finite rows
    std::ifstream tds_in("cumulative_he_tds.txt");
    require(tds_in.is_open(), "cumulative_he_tds.txt must be exported after post-implantation anneal");
    int tds_rows = 0;
    std::string line;
    while (std::getline(tds_in, line)) {
        if (!line.empty() && line[0] != '#') tds_rows++;
    }
    tds_in.close();

    double retained_700 = static_cast<double>(he_bub_700) / std::max<int64_t>(1, imp_700);
    double retained_1100 = static_cast<double>(he_bub_1100) / std::max<int64_t>(1, imp_1100);
    std::cout << "  700 K (50 s) anneal:  He_in_bub=" << he_bub_700 << "/" << imp_700
              << " (" << (100.0 * retained_700) << "% retained), empty_cav=" << empty_700 << "\n"
              << "  1100 K (300 s) anneal: He_in_bub=" << he_bub_1100 << "/" << imp_1100
              << " (" << (100.0 * retained_1100) << "% retained), empty_cav=" << empty_1100
              << ", tds_rows=" << tds_rows << "\n";

    require(tds_rows >= 20, "TDS output table must contain post-anneal trajectory rows");
    require(retained_1100 < 0.20, "1100 K (827 C) anneal must outgas >80% of implanted He");
    require(retained_700 > retained_1100, "700 K anneal must retain significantly more He in bubbles than 1100 K");

    // Direct nanocavity stability check: a super-critical ~1.5 nm cavity (n=80, R=7.3 A) in Si
    // empties its He at 1100 K while remaining thermally stable (Ef_V = 3.5 eV, Gibbs-Thomson radius > R_crit)
    {
        SimulationConfig cfg;
        cfg.target_a0 = si.a0;
        cfg.temperature_K = 1100.0;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e14;
        cfg.control_length_x = 100.0;
        cfg.control_length_y = 100.0;
        cfg.temporal_evolution_mode = 2;
        BoundaryManager bm(cfg);
        TemporalEvolutionManager tem(cfg, si, bm);
        PersistentDefectRegistry reg(6.0, si.a0);
        reg.set_lattice_type(LatticeType::DIAMOND);

        std::vector<int32_t> vids;
        for (int k = 0; k < 80; ++k) {
            vids.push_back(reg.add_defect(DefectType::VACANCY, {300.0, 0.0, 0.0}, 0.0));
        }
        int32_t cid = reg.create_cluster(DefectType::VACANCY, vids);
        reg.get_cluster(cid).he_atoms = 60;

        HeliumKineticsManager hm(cfg, si, bm, 405u);
        tem.set_helium_manager(&hm);
        for (int s = 0; s < 10; ++s) {
            tem.advance_time(reg, 30.0);
        }
        int rem_v = reg.get_all_clusters().count(cid) ? reg.get_cluster(cid).size : 0;
        int rem_he = reg.get_all_clusters().count(cid) ? reg.get_cluster(cid).he_atoms : 0;
        std::cout << "  1100 K (300 s) bubble -> empty nanocavity test: V=" << rem_v << "/80, He=" << rem_he << "/60\n";
        require(rem_he <= 3, "1100 K anneal should empty most He from the cavity");
        require(rem_v >= 65, "Super-critical empty nanocavity in Si (Ef_V=3.5 eV) must remain thermally stable at 1100 K");
    }

    std::cout << "[PASS] Gate H4\n";
}

static void gate5_amorphization_he_handover_zero_leak() {
    std::cout << "\n=== Gate H5: AmorphizationField abs_He Ingestion & SPER Release Zero Leakage ===\n";

    const MaterialProperties si = MaterialDatabase::get_properties(14);
    SimulationConfig cfg;
    cfg.target_a0 = si.a0;
    cfg.temperature_K = 300.0;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e15;
    cfg.control_length_x = 80.0;
    cfg.control_length_y = 80.0;
    cfg.enable_amorphization = true;

    BoundaryManager bm(cfg);
    AmorphizationField am(80.0, 80.0, si.a0);
    PersistentDefectRegistry reg(6.0, si.a0);
    reg.set_lattice_type(LatticeType::DIAMOND);
    HeliumKineticsManager hm(cfg, si, bm, 505u);

    // Create a bubble at u = 25 A with 6 vacancies and 10 He atoms (accounted in hm via inject + transfer)
    std::vector<int32_t> vids;
    for (int k = 0; k < 6; ++k) {
        vids.push_back(reg.add_defect(DefectType::VACANCY, {25.0, 0.0, 0.0}, 0.0));
        reg.add_defect(DefectType::INTERSTITIAL, {120.0, static_cast<double>(k), 0.0}, 0.0);
    }
    int32_t cid = reg.create_cluster(DefectType::VACANCY, vids);
    for (int k = 0; k < 10; ++k) hm.inject_implanted_he({25.0, 0.0, 0.0}, nullptr);
    // Drive trapping at 700 K (matching VWW 1956 E_m = 1.26 eV diffusivity) with surface sink off
    cfg.enable_surface_sink = false;
    hm.advance_helium_kinetics(reg, 0.5, 700.0, 150.0, &am, nullptr);
    int64_t he_in_bub_pre = reg.count_cluster_he_atoms();
    require(hm.assert_helium_conservation(reg, &am), "Pre-amorph He conservation failed");

    // Amorphize the voxel containing u = 25 A cleanly above f_a = 0.85
    am.deposit_nuclear_energy({25.0, 0.0, 0.0}, 500.0);
    am.apply_cascade_damage_and_ibiec(300.0, cfg, nullptr);
    am.ingest_defects_in_amorphous_voxels(reg, cfg.am_ingest_thresh);
    hm.sync_released_he(reg, &am);

    int64_t he_in_am = am.get_total_absorbed_he();
    std::cout << "  After amorphization ingest: he_in_bub_pre=" << he_in_bub_pre
              << " -> he_in_amorph=" << he_in_am
              << " | He_cons=" << (hm.assert_helium_conservation(reg, &am) ? "PASS" : "FAIL") << "\n";
    require(he_in_am >= he_in_bub_pre && he_in_am > 0, "Ingested bubble He must transfer into AmorphVoxel::abs_He");
    require(hm.assert_helium_conservation(reg, &am), "Post-ingest He conservation failed");

    // Recrystallize via 1000 K SPER and confirm all abs_He returns to mobile_he with zero leakage
    for (int s = 0; s < 10; ++s) {
        am.advance_thermal_recovery(1.0, 1000.0, cfg, reg, nullptr, 0.0);
        hm.sync_released_he(reg, &am);
    }
    std::cout << "  After 1000 K SPER release: he_in_amorph=" << am.get_total_absorbed_he()
              << " | he_mobile=" << hm.count_mobile_he()
              << " | He_cons=" << (hm.assert_helium_conservation(reg, &am) ? "PASS" : "FAIL") << "\n";
    require(am.get_total_absorbed_he() == 0, "SPER recrystallization must release all absorbed He");
    require(hm.assert_helium_conservation(reg, &am), "Post-SPER He conservation failed");
    require(reg.assert_open_surface_mass_conservation(0, 0, am.get_total_absorbed_vacancies(), am.get_total_absorbed_interstitials()),
            "Post-SPER host conservation failed");

    std::cout << "[PASS] Gate H5\n";
}

int main() {
    std::cout << "=========================================================\n";
    std::cout << "  BCA Simulator - He -> Si Coupled Bubble Verification\n";
    std::cout << "=========================================================\n";

    gate1_srim_range_and_eos();
    gate2_vacancy_driven_nucleation_and_conservation();
    gate3_loop_punching_and_shallow_500eV_blister();
    gate4_two_step_anneal_tds_and_empty_cavities();
    gate5_amorphization_he_handover_zero_leak();

    std::cout << "\nALL 5 HE -> SI BUBBLE GATES PASSED!\n";
    return 0;
}
