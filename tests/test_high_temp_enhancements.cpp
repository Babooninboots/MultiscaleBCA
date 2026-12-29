#include "../src/core/SimulationConfig.hpp"
#include "../src/core/MaterialDatabase.hpp"
#include "../src/engine/BoundaryManager.hpp"
#include "../src/engine/TemporalEvolutionManager.hpp"
#include "../src/engine/ThermalSpikeGrid.hpp"
#include "../src/engine/DoseTallyEngine.hpp"
#include "../src/target/PersistentDefectRegistry.hpp"
#include "../src/target/PolyCrystalTopology.hpp"
#include "../src/target/GrainBoundaryStateRegistry.hpp"
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <vector>

#define CHECK_ALWAYS(cond) do { \
    if (!(cond)) { \
        std::cerr << "[ASSERTION FAILED] " << #cond << " at line " << __LINE__ << std::endl; \
        std::exit(1); \
    } \
} while (0)

void test_debye_nu0_and_ungated_arrhenius() {
    std::cout << "[Test 1] Testing Debye attempt frequency nu_0(M, Theta_D) & ungated low-T kinetics..." << std::endl;
    SimulationConfig cfg;
    cfg.temperature_K = 50.0;
    cfg.temporal_evolution_mode = 2;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e14;
    cfg.control_length_x = 120.0;
    cfg.control_length_y = 120.0;
    cfg.enable_surface_sink = false;
    BoundaryManager bm(cfg);

    auto get_nu0 = [&](int Z) {
        TemporalEvolutionManager tem(cfg, MaterialDatabase::get_properties(Z), bm);
        return tem.get_attempt_frequency();
    };

    double nu_Be = get_nu0(4);
    double nu_Fe = get_nu0(26);
    double nu_Cu = get_nu0(29);
    double nu_Au = get_nu0(79);
    double nu_Pb = get_nu0(82);
    std::cout << "  nu0 (Hz): Be=" << nu_Be << " Fe=" << nu_Fe << " Cu=" << nu_Cu
              << " Au=" << nu_Au << " Pb=" << nu_Pb << std::endl;
    CHECK_ALWAYS(nu_Be > nu_Fe && nu_Fe > nu_Cu && nu_Cu > nu_Au && nu_Au > nu_Pb);

    // W at 50 K (below legacy 77 K gate!): Stage I SIA migration is already active (Em_I = 0.054 eV)
    MaterialProperties props_W = MaterialDatabase::get_properties(74);
    TemporalEvolutionManager tem_W(cfg, props_W, bm);
    CHECK_ALWAYS(tem_W.get_D_interstitial() > 1.0e6);
    CHECK_ALWAYS(tem_W.get_D_vacancy() == 0.0); // Em_V = 1.78 eV frozen naturally

    // alpha-Fe at 30 K: DI is frozen naturally and ratio_diff must NOT overflow on a glissile loop
    cfg.temperature_K = 30.0;
    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);
    TemporalEvolutionManager tem_Fe(cfg, props_Fe, bm);
    CHECK_ALWAYS(tem_Fe.get_D_interstitial() == 0.0);

    PersistentDefectRegistry reg_Fe(6.0, props_Fe.a0);
    std::vector<int32_t> loop_ids;
    for (int k = 0; k < 10; ++k) {
        loop_ids.push_back(reg_Fe.add_defect(DefectType::INTERSTITIAL, {40.0, 0.0, 0.0}, 0.0));
    }
    reg_Fe.create_cluster(DefectType::INTERSTITIAL, loop_ids, Vector3D{1,1,1}.normalized() * (0.5 * std::sqrt(3.0) * props_Fe.a0), true, true, true);
    for (int k = 0; k < 10; ++k) {
        reg_Fe.add_defect(DefectType::VACANCY, {80.0, k * 10.0, 0.0}, 0.0);
    }
    tem_Fe.advance_time(reg_Fe, 1.0);
    CHECK_ALWAYS(reg_Fe.assert_open_surface_mass_conservation(0, 0));
    std::cout << "  Debye nu_0 & ungated low-T Arrhenius kinetics PASSED." << std::endl;
}

void test_stage5_gibbs_thomson_dissolution() {
    std::cout << "[Test 2] Testing Stage V Gibbs-Thomson void & Silcox-Whelan loop thermal dissolution..." << std::endl;
    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);

    auto eval_rate = [&](double T_K, int size, bool is_loop, bool is_faulted, int Z = 26) {
        SimulationConfig cfg;
        cfg.temperature_K = T_K;
        cfg.temporal_evolution_mode = 2;
        BoundaryManager bm(cfg);
        MaterialProperties p = MaterialDatabase::get_properties(Z);
        TemporalEvolutionManager tem(cfg, p, bm);
        PersistentCluster c;
        c.type = DefectType::VACANCY;
        c.size = size;
        c.is_loop = is_loop;
        c.is_faulted = is_faulted;
        if (is_loop && p.type == LatticeType::FCC) {
            c.burgers_vector = is_faulted
                ? Vector3D{1,1,1}.normalized() * (p.a0 / std::sqrt(3.0))
                : Vector3D{1,1,0}.normalized() * (p.a0 / std::sqrt(2.0));
        } else if (is_loop) {
            c.burgers_vector = Vector3D{1,1,1}.normalized() * (0.5 * std::sqrt(3.0) * p.a0);
        }
        return tem.compute_vacancy_emission_rate(c);
    };

    // Capillarity check: smaller void (S=12) emits strictly faster than larger void (S=80) at 850 K in Fe
    double k_300 = eval_rate(300.0, 20, false, false);
    double k_850_small = eval_rate(850.0, 12, false, false);
    double k_850_large = eval_rate(850.0, 80, false, false);
    std::cout << "  Fe Void K_emit (s^-1): 300K(S=20)=" << k_300
              << " | 850K(S=12)=" << k_850_small
              << " | 850K(S=80)=" << k_850_large << std::endl;
    CHECK_ALWAYS(k_300 < 1.0e-10);
    CHECK_ALWAYS(k_850_small > 1.0);
    CHECK_ALWAYS(k_850_small > k_850_large);

    // High-SFE Al: faulted Frank loop emits faster than unfaulted Perfect loop at 550 K
    double k_Al_frank = eval_rate(550.0, 30, true, true, 13);
    double k_Al_perf  = eval_rate(550.0, 30, true, false, 13);
    std::cout << "  Al 550K V-loop K_emit: Frank=" << k_Al_frank << " | Perfect=" << k_Al_perf << std::endl;
    CHECK_ALWAYS(k_Al_frank > k_Al_perf);

    // End-to-end multi-vacancy dissolution of an S_V = 25 void at 900 K over 10 s with exact mass conservation
    SimulationConfig cfg;
    cfg.temperature_K = 900.0;
    cfg.temporal_evolution_mode = 2;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e14;
    cfg.control_length_x = 150.0;
    cfg.control_length_y = 150.0;
    cfg.enable_surface_sink = false;
    BoundaryManager bm(cfg);

    PersistentDefectRegistry reg(6.0, props_Fe.a0);
    std::vector<int32_t> v_ids, i_ids;
    for (int k = 0; k < 25; ++k) {
        v_ids.push_back(reg.add_defect(DefectType::VACANCY, {60.0, 0.0, 0.0}, 0.0));
        i_ids.push_back(reg.add_defect(DefectType::INTERSTITIAL, {120.0, 40.0, 40.0}, 0.0));
    }
    int32_t void_cid = reg.create_cluster(DefectType::VACANCY, v_ids, {0,0,0}, false);
    reg.create_cluster(DefectType::INTERSTITIAL, i_ids, Vector3D{props_Fe.a0, 0.0, 0.0}, true, true, false); // sessile <100>
    CHECK_ALWAYS(reg.get_cluster(void_cid).size == 25);

    TemporalEvolutionManager tem(cfg, props_Fe, bm);
    tem.advance_time(reg, 10.0);

    int max_v_clus = 0;
    for (const auto& [cid, c] : reg.get_all_clusters()) {
        if (c.type == DefectType::VACANCY && c.size > max_v_clus) max_v_clus = c.size;
    }
    std::cout << "  Fe S_V=25 void after 10s @ 900K: max_v_cluster=" << max_v_clus
              << " | active_V=" << reg.count_active_vacancies()
              << " | active_I=" << reg.count_active_interstitials() << std::endl;
    CHECK_ALWAYS(max_v_clus < 25);
    CHECK_ALWAYS(reg.assert_open_surface_mass_conservation(0, 0));
    std::cout << "  Stage V Gibbs-Thomson dissolution PASSED." << std::endl;
}

void test_glissile_loop_vacancy_absorption() {
    std::cout << "[Test 3] Testing unlocked vacancy absorption by glissile SIA loops..." << std::endl;
    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);
    SimulationConfig cfg;
    cfg.temperature_K = 650.0;
    cfg.temporal_evolution_mode = 2;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e14;
    cfg.control_length_x = 150.0;
    cfg.control_length_y = 150.0;
    cfg.enable_surface_sink = false;
    BoundaryManager bm(cfg);

    PersistentDefectRegistry reg(6.0, props_Fe.a0);
    std::vector<int32_t> i_ids;
    for (int k = 0; k < 40; ++k) {
        i_ids.push_back(reg.add_defect(DefectType::INTERSTITIAL, {60.0, 0.0, 0.0}, 0.0));
    }
    // Glissile 1/2<111> SIA loop
    Vector3D b111 = Vector3D{1.0, 1.0, 1.0}.normalized() * (0.5 * std::sqrt(3.0) * props_Fe.a0);
    int32_t lcid = reg.create_cluster(DefectType::INTERSTITIAL, i_ids, b111, true, true, true);
    CHECK_ALWAYS(reg.get_cluster(lcid).is_glissile);

    // Place 40 isolated vacancies well off the [111] glide line (e.g., orthogonal in Y-Z) so only Step 3 3D vacancy diffusion absorbs them
    for (int k = 0; k < 40; ++k) {
        double vy = -65.0 + (k % 5) * 12.0;
        double vz = 45.0 + (k / 5) * 12.0;
        reg.add_defect(DefectType::VACANCY, {100.0, vy, vz}, 0.0);
    }

    TemporalEvolutionManager tem(cfg, props_Fe, bm);
    tem.advance_time(reg, 0.1);

    int remaining_i = reg.count_active_interstitials();
    std::cout << "  Glissile SIA loop (initial 40) after 0.1s @ 650K: remaining_I=" << remaining_i
              << " | remaining_V=" << reg.count_active_vacancies() << std::endl;
    CHECK_ALWAYS(remaining_i < 40);
    CHECK_ALWAYS(reg.assert_open_surface_mass_conservation(0, 0));
    std::cout << "  Unlocked glissile SIA loop vacancy absorption PASSED." << std::endl;
}

void test_thermal_spike_ambient_baseline() {
    std::cout << "[Test 4] Testing ThermalSpikeGrid Tm - T_ambient melting baseline..." << std::endl;
    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);
    ThermalSpikeGrid g300(props_Fe.a0, props_Fe.atomic_density_A3, props_Fe.Tm, 300.0);
    ThermalSpikeGrid g900(props_Fe.a0, props_Fe.atomic_density_A3, props_Fe.Tm, 900.0);
    ThermalSpikeGrid g1500(props_Fe.a0, props_Fe.atomic_density_A3, props_Fe.Tm, 1500.0);

    double em300 = g300.get_melt_threshold_eV();
    double em900 = g900.get_melt_threshold_eV();
    double em1500 = g1500.get_melt_threshold_eV();
    std::cout << "  Fe cell melt threshold E_m (eV): 300K=" << em300
              << " | 900K=" << em900 << " | 1500K=" << em1500 << std::endl;
    CHECK_ALWAYS(em300 > em900 && em900 > em1500 && em1500 > 0.0);

    // Deposit identical 155 eV cascade kernel at x=30 A (corner voxels get ~0.98 eV: molten at 900K [0.83 eV], solid at 300K [1.14 eV])
    g300.deposit_energy({30.0, 0.0, 0.0}, 155.0);
    g900.deposit_energy({30.0, 0.0, 0.0}, 155.0);
    auto sub300 = g300.analyze_subdomains(1.0e9);
    auto sub900 = g900.analyze_subdomains(1.0e9);
    size_t cells300 = sub300.empty() ? 0 : sub300[0].cells.size();
    size_t cells900 = sub900.empty() ? 0 : sub900[0].cells.size();
    std::cout << "  Molten cells for 155 eV spike: 300K=" << cells300 << " | 900K=" << cells900 << std::endl;
    CHECK_ALWAYS(cells900 > cells300);
    std::cout << "  ThermalSpikeGrid Tm - T_ambient baseline PASSED." << std::endl;
}

void test_polycrystal_long_range_vacancy_gb_sink() {
    std::cout << "[Test 5] Testing polycrystal long-range V -> GB diffusion absorption & species-signed eta_V..." << std::endl;
    PolyCrystalTopology topo;
    bool ok = topo.load_from_files(
        "BCA_backup_20261113/Testing/CumulativeBenchmark/Poly.seed",
        "BCA_backup_20261113/Testing/CumulativeBenchmark/Poly.euler",
        1.5, 5.0, 12.0, 1.0
    );
    if (!ok) {
        std::cout << "  Skipping polycrystal seed test (seed file not found in expected relative path)." << std::endl;
        return;
    }
    GrainBoundaryStateRegistry gb_reg;
    gb_reg.initialize_from_topology(topo);

    // Verify species-signed sink efficiency on a SIA-saturated patch
    uint32_t test_pid = 0;
    double area0 = gb_reg.get_patch(test_pid).area_A2;
    int sat_n = static_cast<int>(std::ceil(area0 * 0.12));
    gb_reg.absorb_interstitial_to_patch(test_pid, sat_n);
    double eta_I = gb_reg.get_sink_efficiency_for_species(test_pid, true, 0.10);
    double eta_V = gb_reg.get_sink_efficiency_for_species(test_pid, false, 0.10);
    std::cout << "  SIA-saturated patch: eta_I=" << eta_I << " | eta_V=" << eta_V << std::endl;
    CHECK_ALWAYS(eta_I <= 1.0e-9);
    CHECK_ALWAYS(std::abs(eta_V - 1.0) < 1.0e-9);

    // Re-initialize clean GB registry for long-range vacancy diffusion test
    GrainBoundaryStateRegistry gb_clean;
    gb_clean.initialize_from_topology(topo);

    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);
    SimulationConfig cfg;
    cfg.temperature_K = 650.0;
    cfg.temporal_evolution_mode = 2;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e14;
    cfg.control_length_x = topo.get_box_size().y;
    cfg.control_length_y = topo.get_box_size().z;
    cfg.enable_surface_sink = false;
    BoundaryManager bm(cfg);

    PersistentDefectRegistry reg(6.0, props_Fe.a0);
    int placed_v = 0;
    // Place vacancies strictly in grain interiors (NOT in GB voxels, d_offset > 6 A)
    for (const auto& seed : topo.get_seeds()) {
        if (!seed.is_active) continue;
        if (seed.pos.x < 25.0 || seed.pos.x > topo.get_box_size().x - 25.0) continue;
        PolyVoxel vx = topo.get_voxel_at(seed.pos);
        NearestGBQueryResult ngb = topo.get_distance_to_nearest_gb(seed.pos);
        if (!vx.is_gb_voxel && ngb.found && ngb.d_offset_A > 6.0) {
            reg.add_defect(DefectType::VACANCY, seed.pos, 0.0);
            placed_v++;
            if (placed_v >= 40) break;
        }
    }
    // Balance with sessile <100> SIA loop far from vacancies
    std::vector<int32_t> i_ids;
    for (int k = 0; k < placed_v; ++k) {
        i_ids.push_back(reg.add_defect(DefectType::INTERSTITIAL, {150.0, 150.0, 150.0}, 0.0));
    }
    reg.create_cluster(DefectType::INTERSTITIAL, i_ids, Vector3D{props_Fe.a0, 0.0, 0.0}, true, true, false);

    TemporalEvolutionManager tem(cfg, props_Fe, bm);
    tem.set_poly_context(&topo, &gb_clean);
    tem.advance_time(reg, 0.5);

    int gb_v = gb_clean.get_total_absorbed_vacancies();
    std::cout << "  Grain-interior vacancies placed=" << placed_v
              << " | Long-range GB absorbed V=" << gb_v << std::endl;
    CHECK_ALWAYS(placed_v >= 20);
    CHECK_ALWAYS(gb_v > 0);
    CHECK_ALWAYS(reg.assert_open_surface_mass_conservation(gb_clean.get_total_absorbed_vacancies(), gb_clean.get_total_absorbed_interstitials()));
    std::cout << "  Polycrystal long-range V -> GB diffusion absorption PASSED." << std::endl;
}

void test_dynamic_d98_and_element_rho_fp() {
    std::cout << "[Test 6] Testing dynamic D_98,V kinetic depth & element-specific rho_F..." << std::endl;
    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);
    PersistentDefectRegistry reg(6.0, props_Fe.a0);
    for (int k = 0; k < 99; ++k) {
        reg.add_defect(DefectType::VACANCY, {10.0 + k * 0.8, 0.0, 0.0}, 0.0); // 10..88.4 A
    }
    reg.add_defect(DefectType::VACANCY, {2500.0, 0.0, 0.0}, 0.0); // single extreme channeling outlier

    double d98 = reg.compute_active_damage_depth_A({1.0, 0.0, 0.0}, 20.0, 0.98);
    std::cout << "  D_98,V with 1 outlier at 2500 A: " << d98 << " A" << std::endl;
    CHECK_ALWAYS(d98 > 80.0 && d98 < 120.0); // Robustly ignores the 2500 A outlier!

    // Element-specific rho_F comparison
    SimulationConfig cfg;
    double vol = 1.0e6;
    auto eval_drho = [&](int Z) {
        MaterialProperties p = MaterialDatabase::get_properties(Z);
        PersistentDefectRegistry r(6.0, p.a0);
        for (int k = 0; k < 100; ++k) {
            r.add_defect(DefectType::VACANCY, {10.0, static_cast<double>(k), 0.0}, 0.0);
            r.add_defect(DefectType::INTERSTITIAL, {20.0, static_cast<double>(k), 0.0}, 0.0);
        }
        DoseTallyEngine tally(cfg, p);
        SummaryMetrics m = tally.compute_summary_metrics(r, vol);
        // Normalize by atomic concentration to extract effective rho_F
        return m.delta_rho_uohm_cm / (m.atomic_defect_concentration * 100.0);
    };

    double rho_Ti = eval_drho(22);
    double rho_Fe = eval_drho(26);
    double rho_Al = eval_drho(13);
    double rho_Cu = eval_drho(29);
    std::cout << "  Effective rho_F (uOhm*cm/at%): Ti=" << rho_Ti << " Fe=" << rho_Fe
              << " Al=" << rho_Al << " Cu=" << rho_Cu << std::endl;
    CHECK_ALWAYS(std::abs(rho_Ti - 42.0) < 1e-6);
    CHECK_ALWAYS(std::abs(rho_Fe - 29.0) < 1e-6);
    CHECK_ALWAYS(std::abs(rho_Al - 4.0) < 1e-6);
    CHECK_ALWAYS(std::abs(rho_Cu - 2.0) < 1e-6);
    std::cout << "  Dynamic D_98,V & element-specific rho_F PASSED." << std::endl;
}

void test_hcp_ti_loops_and_reactions() {
    std::cout << "[Test 7] Testing HCP Ti atomic volume, <a>/<c> loops, and 60-deg <a>+<a> reaction..." << std::endl;
    MaterialProperties props_Ti = MaterialDatabase::get_properties(22);
    CHECK_ALWAYS(props_Ti.type == LatticeType::HCP);

    PersistentDefectRegistry reg(6.0, props_Ti.a0);
    reg.set_lattice_type(LatticeType::HCP);
    reg.set_c0(props_Ti.c0);
    double omega_ti = reg.get_atomic_volume_A3();
    double omega_expected = (std::sqrt(3.0) / 4.0) * props_Ti.a0 * props_Ti.a0 * props_Ti.c0;
    std::cout << "  Ti atomic volume: " << omega_ti << " A^3 (expected " << omega_expected << ")" << std::endl;
    CHECK_ALWAYS(std::abs(omega_ti - omega_expected) < 1e-6);

    // 1. SIA cluster via perform_cluster_analysis must get glissile <a> 1/3<11-20> Burgers vector
    for (int k = 0; k < 8; ++k) {
        reg.add_defect(DefectType::INTERSTITIAL, {40.0 + k * 0.2, 0.0, 0.0}, 0.0);
    }
    reg.perform_cluster_analysis(std::sqrt(3.0) * props_Ti.a0);
    CHECK_ALWAYS(reg.get_all_clusters().size() == 1);
    const auto& sia_c = reg.get_all_clusters().begin()->second;
    CHECK_ALWAYS(sia_c.is_loop);
    CHECK_ALWAYS(sia_c.is_glissile);
    CHECK_ALWAYS(!sia_c.is_faulted);
    CHECK_ALWAYS(std::abs(sia_c.burgers_vector.z) < 1e-6);
    CHECK_ALWAYS(std::abs(sia_c.burgers_vector.length() - props_Ti.a0) < 1e-4);

    // 2. <c>-component basal faulted vacancy loop 1/6<20-23> must be faulted & sessile
    std::vector<int32_t> vc_ids;
    for (int k = 0; k < 16; ++k) {
        vc_ids.push_back(reg.add_defect(DefectType::VACANCY, {100.0, 0.0, 0.0}, 0.0));
    }
    Vector3D bc_vec{0.0, props_Ti.a0 / std::sqrt(3.0), 0.5 * props_Ti.c0};
    int32_t vc_cid = reg.create_cluster(DefectType::VACANCY, vc_ids, bc_vec, true, false, false, true, false, true);
    const auto& vc_c = reg.get_cluster(vc_cid);
    CHECK_ALWAYS(vc_c.is_loop);
    CHECK_ALWAYS(vc_c.is_faulted);
    CHECK_ALWAYS(!vc_c.is_glissile);
    CHECK_ALWAYS(std::abs(vc_c.burgers_vector.z) > 0.25 * props_Ti.c0);

    // 3. HCP 60-deg <a> + <a> exothermic zipping reaction into 3rd canonical <a> loop at 600 K
    PersistentDefectRegistry reg_rxn(6.0, props_Ti.a0);
    reg_rxn.set_lattice_type(LatticeType::HCP);
    reg_rxn.set_c0(props_Ti.c0);
    std::vector<int32_t> l1_ids, l2_ids;
    for (int k = 0; k < 10; ++k) l1_ids.push_back(reg_rxn.add_defect(DefectType::INTERSTITIAL, {50.0, 0.0, 0.0}, 0.0));
    for (int k = 0; k < 10; ++k) l2_ids.push_back(reg_rxn.add_defect(DefectType::INTERSTITIAL, {51.0, 0.0, 0.0}, 0.0));
    Vector3D ba1{props_Ti.a0, 0.0, 0.0};
    Vector3D ba2{0.5 * props_Ti.a0, 0.8660254037844386 * props_Ti.a0, 0.0};
    reg_rxn.create_cluster(DefectType::INTERSTITIAL, l1_ids, ba1, true, true, true);
    reg_rxn.create_cluster(DefectType::INTERSTITIAL, l2_ids, ba2, true, true, true);

    SimulationConfig cfg;
    cfg.temperature_K = 600.0;
    cfg.temporal_evolution_mode = 2;
    BoundaryManager bm(cfg);
    TemporalEvolutionManager tem_Ti(cfg, props_Ti, bm);
    tem_Ti.run_dislocation_reactions(reg_rxn);
    CHECK_ALWAYS(reg_rxn.get_all_clusters().size() == 1);
    const auto& merged = reg_rxn.get_all_clusters().begin()->second;
    CHECK_ALWAYS(merged.size == 20);
    CHECK_ALWAYS(merged.is_glissile);
    CHECK_ALWAYS(std::abs(merged.burgers_vector.x + 0.5 * props_Ti.a0) < 1e-4 || std::abs(merged.burgers_vector.x - 0.5 * props_Ti.a0) < 1e-4);
    CHECK_ALWAYS(std::abs(merged.burgers_vector.length() - props_Ti.a0) < 1e-4);

    std::cout << "  HCP Ti <a>/<c> loops & dislocation reactions PASSED." << std::endl;
}

void test_coupled_net_emission_and_water_filling() {
    std::cout << "[Test 8] Testing coupled net Stage V emission (swelling window) & Water-Filling SIA allocation..." << std::endl;
    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);

    // Subtest A: Fe at 0.50 Tm (906 K) with supersaturated matrix vacancies.
    // A supercritical void (S=150) must NOT be wiped out by operator-split pure emission,
    // while a sub-critical small void (S=10) shrinks/dissolves.
    {
        SimulationConfig cfg;
        cfg.temperature_K = 0.50 * props_Fe.Tm; // ~905.5 K
        cfg.temporal_evolution_mode = 2;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e13;
        cfg.control_length_x = 150.0;
        cfg.control_length_y = 150.0;
        cfg.enable_surface_sink = false;
        BoundaryManager bm(cfg);

        PersistentDefectRegistry reg(6.0, props_Fe.a0);
        std::vector<int32_t> big_v, small_v, sia_ids;
        for (int k = 0; k < 150; ++k) big_v.push_back(reg.add_defect(DefectType::VACANCY, {60.0, 0.0, 0.0}, 0.0));
        for (int k = 0; k < 10; ++k)  small_v.push_back(reg.add_defect(DefectType::VACANCY, {100.0, 40.0, 0.0}, 0.0));
        for (int k = 0; k < 40; ++k)  sia_ids.push_back(reg.add_defect(DefectType::INTERSTITIAL, {120.0, -40.0, 0.0}, 0.0));
        int32_t big_cid = reg.create_cluster(DefectType::VACANCY, big_v, {0,0,0}, false);
        int32_t small_cid = reg.create_cluster(DefectType::VACANCY, small_v, {0,0,0}, false);
        reg.create_cluster(DefectType::INTERSTITIAL, sia_ids, Vector3D{props_Fe.a0, 0.0, 0.0}, true, true, false); // sessile <100>
        // Add 250 isolated vacancies (supersaturated pulse) + matching 370 balanced? No, track exact initial delta (V0 - I0) = 410 - 40 = 370.
        for (int k = 0; k < 250; ++k) {
            double vy = -60.0 + (k % 10) * 13.0;
            double vz = -60.0 + ((k / 10) % 10) * 13.0;
            double vx = 40.0 + (k / 100) * 25.0;
            reg.add_defect(DefectType::VACANCY, {vx, vy, vz}, 0.0);
        }
        int init_delta = reg.count_active_vacancies() - reg.count_active_interstitials();

        TemporalEvolutionManager tem(cfg, props_Fe, bm);
        tem.advance_time(reg, 0.025);

        const auto& all_c = reg.get_all_clusters();
        int big_size = all_c.count(big_cid) ? all_c.at(big_cid).size : 0;
        int small_size = all_c.count(small_cid) ? all_c.at(small_cid).size : 0;
        int final_delta = reg.count_active_vacancies() - reg.count_active_interstitials();
        std::cout << "  Fe 0.50 Tm (906K) 25ms: big_void=" << big_size
                  << " (init 150) | small_void=" << small_size << " (init 10)"
                  << " | delta_V-I=" << final_delta << " (init " << init_delta << ")" << std::endl;
        CHECK_ALWAYS(big_size >= 150);
        CHECK_ALWAYS(small_size < 10);
        CHECK_ALWAYS(final_delta == init_delta);
    }

    // Subtest B: Water-Filling take > cap redistribution across unequal sessile SIA loops.
    // Two sessile <100> SIA loops (S=5 and S=50) + 40 isolated vacancies at 650 K over 0.5 s:
    // Loop S=5 saturates (cap=5) and its surplus MUST water-fill into Loop S=50 so zero vacancies are abandoned.
    {
        SimulationConfig cfg;
        cfg.temperature_K = 650.0;
        cfg.temporal_evolution_mode = 2;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e14;
        cfg.control_length_x = 120.0;
        cfg.control_length_y = 120.0;
        cfg.enable_surface_sink = false;
        BoundaryManager bm(cfg);

        PersistentDefectRegistry reg(6.0, props_Fe.a0);
        std::vector<int32_t> i_small, i_large;
        for (int k = 0; k < 5; ++k)  i_small.push_back(reg.add_defect(DefectType::INTERSTITIAL, {50.0, -30.0, 0.0}, 0.0));
        for (int k = 0; k < 50; ++k) i_large.push_back(reg.add_defect(DefectType::INTERSTITIAL, {80.0,  30.0, 0.0}, 0.0));
        reg.create_cluster(DefectType::INTERSTITIAL, i_small, Vector3D{props_Fe.a0, 0.0, 0.0}, true, true, false);
        reg.create_cluster(DefectType::INTERSTITIAL, i_large, Vector3D{props_Fe.a0, 0.0, 0.0}, true, true, false);

        for (int k = 0; k < 40; ++k) {
            double vy = -40.0 + (k % 8) * 11.0;
            double vz = -30.0 + (k / 8) * 14.0;
            reg.add_defect(DefectType::VACANCY, {65.0, vy, vz}, 0.0);
        }
        int init_delta = reg.count_active_vacancies() - reg.count_active_interstitials();

        TemporalEvolutionManager tem(cfg, props_Fe, bm);
        tem.advance_time(reg, 0.5);

        int rem_v = reg.count_active_vacancies();
        int rem_i = reg.count_active_interstitials();
        std::cout << "  Water-Filling Fe 650K (S=5, S=50 + 40 V): rem_V=" << rem_v
                  << " | rem_I=" << rem_i << std::endl;
        CHECK_ALWAYS(rem_v == 0);
        CHECK_ALWAYS(rem_i == 15);
        CHECK_ALWAYS((rem_v - rem_i) == init_delta);
    }

    std::cout << "  Coupled net emission & Water-Filling allocation PASSED." << std::endl;
}

void test_thermal_equilibrium_sia_climb_reservoir() {
    std::cout << "[Test 9] Testing Stage 3D thermal-equilibrium C_V^eq(T) SIA loop climb & reservoir conservation..." << std::endl;
    MaterialProperties props_Fe = MaterialDatabase::get_properties(26);

    auto run_climb_case = [&](double T_K, bool open_surface, double dt_s) {
        SimulationConfig cfg;
        cfg.temperature_K = T_K;
        cfg.temporal_evolution_mode = 2;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e13;
        cfg.control_length_x = 150.0;
        cfg.control_length_y = 150.0;
        cfg.enable_surface_sink = open_surface;
        BoundaryManager bm(cfg);

        PersistentDefectRegistry reg(6.0, props_Fe.a0);
        std::vector<int32_t> i_ids;
        for (int k = 0; k < 40; ++k) {
            i_ids.push_back(reg.add_defect(DefectType::INTERSTITIAL, {60.0, 0.0, 0.0}, 0.0));
        }
        // Unpaired sessile <100> SIA loop (zero bulk vacancies)
        reg.create_cluster(DefectType::INTERSTITIAL, i_ids, Vector3D{props_Fe.a0, 0.0, 0.0}, true, true, false);
        // Simulate pre-existing excess of 40 surface-lost vacancies so global open-surface conservation starts balanced (V_bulk - I_bulk = -40 = -N_V_surf)
        reg.add_surface_absorbed_vacancies(40);
        CHECK_ALWAYS(reg.assert_open_surface_mass_conservation(0, 0));

        TemporalEvolutionManager tem(cfg, props_Fe, bm);
        tem.advance_time(reg, dt_s);

        CHECK_ALWAYS(reg.assert_open_surface_mass_conservation(0, 0));
        return std::pair<int64_t, int64_t>{static_cast<int64_t>(reg.count_active_interstitials()), reg.get_surface_absorbed_interstitials()};
    };

    // 1. Fe at 2/3 Tm (1207 K), open surface reservoir: unpaired SIA loop climbs away via C_V^eq(T)
    auto [rem_open, surf_i_open] = run_climb_case(1207.0, true, 1.0);
    std::cout << "  Fe 1207K (open surface, 1.0s): rem_I=" << rem_open
              << " | surf_I_credit=" << surf_i_open << std::endl;
    CHECK_ALWAYS(rem_open < 40);
    CHECK_ALWAYS(surf_i_open == (40 - rem_open));

    // 2. Fe at 2/3 Tm (1207 K), closed bulk (no surface/GB reservoir): strictly frozen (no phantom vacancy creation)
    auto [rem_closed, surf_i_closed] = run_climb_case(1207.0, false, 1.0);
    std::cout << "  Fe 1207K (closed bulk,  1.0s): rem_I=" << rem_closed
              << " | surf_I_credit=" << surf_i_closed << std::endl;
    CHECK_ALWAYS(rem_closed == 40);
    CHECK_ALWAYS(surf_i_closed == 0);

    // 3. Fe at 300 K, open surface reservoir: Arrhenius frozen (C_V^eq(300K) ~ 0)
    auto [rem_300, surf_i_300] = run_climb_case(300.0, true, 1.0);
    std::cout << "  Fe 300K  (open surface, 1.0s): rem_I=" << rem_300
              << " | surf_I_credit=" << surf_i_300 << std::endl;
    CHECK_ALWAYS(rem_300 == 40);
    CHECK_ALWAYS(surf_i_300 == 0);

    std::cout << "  Thermal-equilibrium SIA climb & reservoir conservation PASSED." << std::endl;
}

void test_homologous_reaction_temperature_gates() {
    std::cout << "[Test 10] Testing homologous dislocation reaction temperature gates (0.25 Tm BCC / 0.28 Tm FCC-HCP)..." << std::endl;
    MaterialProperties props_W = MaterialDatabase::get_properties(74); // Tm = 3695 K -> 0.25 Tm = 923.75 K

    auto run_bcc_a5_case = [&](double T_K) {
        PersistentDefectRegistry reg(6.0, props_W.a0);
        std::vector<int32_t> l111, l100;
        for (int k = 0; k < 12; ++k) l111.push_back(reg.add_defect(DefectType::INTERSTITIAL, {60.0, 0.0, 0.0}, 0.0));
        for (int k = 0; k < 12; ++k) l100.push_back(reg.add_defect(DefectType::INTERSTITIAL, {61.0, 0.0, 0.0}, 0.0));
        Vector3D b111 = Vector3D{1.0, 1.0, 1.0}.normalized() * (0.5 * std::sqrt(3.0) * props_W.a0);
        Vector3D b100 = Vector3D{props_W.a0, 0.0, 0.0};
        reg.create_cluster(DefectType::INTERSTITIAL, l111, b111, true, true, true);
        reg.create_cluster(DefectType::INTERSTITIAL, l100, b100, true, true, false);

        SimulationConfig cfg;
        cfg.temperature_K = T_K;
        cfg.temporal_evolution_mode = 2;
        BoundaryManager bm(cfg);
        TemporalEvolutionManager tem(cfg, props_W, bm);
        tem.run_dislocation_reactions(reg);
        return static_cast<int>(reg.get_all_clusters().size());
    };

    // At 500 K (0.135 Tm < 0.25 Tm): W must NOT pipe-diffusion merge comparable 1/2<111> + <100> loops
    int n_clusters_500 = run_bcc_a5_case(500.0);
    // At 1000 K (0.271 Tm >= 0.25 Tm): W reorganizes via pipe diffusion into 1 sessile <100> loop
    int n_clusters_1000 = run_bcc_a5_case(1000.0);
    std::cout << "  W 1/2<111>+<100> comparable reaction: clusters@500K=" << n_clusters_500
              << " (expected 2) | clusters@1000K=" << n_clusters_1000 << " (expected 1)" << std::endl;
    CHECK_ALWAYS(n_clusters_500 == 2);
    CHECK_ALWAYS(n_clusters_1000 == 1);

    std::cout << "  Homologous reaction temperature gates PASSED." << std::endl;
}

int main() {
    std::cout << "========================================================" << std::endl;
    std::cout << "Running High-Temperature, Polycrystal & HCP Verifications" << std::endl;
    std::cout << "========================================================" << std::endl;

    test_debye_nu0_and_ungated_arrhenius();
    test_stage5_gibbs_thomson_dissolution();
    test_glissile_loop_vacancy_absorption();
    test_thermal_spike_ambient_baseline();
    test_polycrystal_long_range_vacancy_gb_sink();
    test_dynamic_d98_and_element_rho_fp();
    test_hcp_ti_loops_and_reactions();
    test_coupled_net_emission_and_water_filling();
    test_thermal_equilibrium_sia_climb_reservoir();
    test_homologous_reaction_temperature_gates();

    std::cout << "========================================================" << std::endl;
    std::cout << "ALL HIGH-TEMP / POLYCRYSTAL / HCP TESTS PASSED!" << std::endl;
    std::cout << "========================================================" << std::endl;
    return 0;
}
