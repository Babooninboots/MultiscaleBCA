#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "core/MaterialDatabase.hpp"
#include "core/SimulationConfig.hpp"
#include "engine/BoundaryManager.hpp"
#include "engine/CascadeEngine.hpp"
#include "engine/HeliumKineticsManager.hpp"
#include "target/AmorphousTarget.hpp"
#include "target/CrystallineTarget.hpp"
#include "target/GrainBoundaryStateRegistry.hpp"
#include "target/PersistentDefectRegistry.hpp"
#include "target/PolyCrystalTopology.hpp"
#include "target/PolycrystallineTarget.hpp"

namespace {

static void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << std::endl;
        std::exit(1);
    }
}

struct BubbleTableSummary {
    int64_t total_he_ions{0};
    int64_t he_mobile{0};
    int64_t he_int_clusters{0};
    int64_t he_in_bubbles{0};
    int64_t he_in_gb{0};
    int64_t he_outgassed{0};
    int64_t he_backscattered{0};
    int num_bubbles{0};
    int num_gb_bubbles{0};
    int num_empty_cavities{0};
    int64_t trap_mutations{0};
    int64_t loop_punches{0};
    int64_t punched_sias{0};
    int64_t surf_escaped_punched_sias{0};
    int64_t gb_core_punched_sias{0};
    int64_t gb_vac_fed{0};
    double gb_bubble_coverage{0.0};
    double max_P_GPa{0.0};
    double max_R_A{0.0};
    double min_gb_aspect{1.0};
};

BubbleTableSummary parse_bubble_table(const std::string& filename) {
    BubbleTableSummary s;
    std::ifstream in(filename);
    if (!in.is_open()) return s;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line.rfind("# META", 0) == 0) {
            std::istringstream iss(line.substr(6));
            std::string tok;
            while (iss >> tok) {
                auto eq = tok.find('=');
                if (eq == std::string::npos) continue;
                std::string k = tok.substr(0, eq);
                std::string v = tok.substr(eq + 1);
                if (k == "total_he_ions") s.total_he_ions = std::stoll(v);
                else if (k == "he_mobile") s.he_mobile = std::stoll(v);
                else if (k == "he_int_clusters") s.he_int_clusters = std::stoll(v);
                else if (k == "he_in_bubbles") s.he_in_bubbles = std::stoll(v);
                else if (k == "he_in_gb") s.he_in_gb = std::stoll(v);
                else if (k == "he_outgassed") s.he_outgassed = std::stoll(v);
                else if (k == "he_backscattered") s.he_backscattered = std::stoll(v);
                else if (k == "num_bubbles") s.num_bubbles = std::stoi(v);
                else if (k == "num_gb_bubbles") s.num_gb_bubbles = std::stoi(v);
                else if (k == "num_empty_cavities") s.num_empty_cavities = std::stoi(v);
                else if (k == "trap_mutations") s.trap_mutations = std::stoll(v);
                else if (k == "loop_punches") s.loop_punches = std::stoll(v);
                else if (k == "punched_sias") s.punched_sias = std::stoll(v);
                else if (k == "surf_escaped_punched_sias") s.surf_escaped_punched_sias = std::stoll(v);
                else if (k == "gb_core_punched_sias") s.gb_core_punched_sias = std::stoll(v);
                else if (k == "gb_vac_fed") s.gb_vac_fed = std::stoll(v);
                else if (k == "gb_bubble_coverage") s.gb_bubble_coverage = std::stod(v);
            }
            continue;
        }
        if (line[0] == '#') continue;
        std::istringstream iss(line);
        int id, nv, mh, emp;
        double x, y, z, d, R, ratio, P, Zcs, muex, edet;
        if (iss >> id >> x >> y >> z >> d >> nv >> mh >> R >> ratio >> P >> Zcs >> muex >> edet >> emp) {
            s.max_P_GPa = std::max(s.max_P_GPa, P);
            s.max_R_A = std::max(s.max_R_A, R);
            int is_gb = 0;
            int64_t gb_pid = -1;
            double la = R, lc = R, psi_deg = 90.0, nx = 0.0, ny = 0.0, nz = 0.0;
            if (iss >> is_gb >> gb_pid >> la >> lc >> psi_deg >> nx >> ny >> nz) {
                if (is_gb != 0 && la > 1e-6) {
                    s.min_gb_aspect = std::min(s.min_gb_aspect, lc / la);
                }
            }
        }
    }
    return s;
}

struct BallisticRangeStat {
    double mean_Rp_A{0.0};
    double R_N{0.0};
    int64_t final_vac{0};
    int64_t final_sia{0};
};

BallisticRangeStat run_he_metal_ballistic(int Z_target, double E_eV, int n_ions, uint32_t seed) {
    const auto& props = MaterialDatabase::get_properties(Z_target);
    SimulationConfig cfg;
    cfg.incident_energy = E_eV;
    cfg.ion_Z = 2;
    cfg.ion_M = 4.0026;
    cfg.incident_angle_deg = 7.0;
    cfg.azimuth_angle_deg = 17.0;
    cfg.num_ions = n_ions;
    cfg.temperature_K = 300.0;
    cfg.E_d = props.Ed_avg;
    cfg.target_a0 = props.a0;
    cfg.use_crystalline_target = false; // Amorphous/random incidence for SRIM/SDTrimSP comparison
    cfg.cumulative_mode = true;
    cfg.temporal_evolution_mode = 0; // Pure athermal ballistic check
    cfg.enable_he_bubbles = false;
    cfg.he_bubbles_explicit = true;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e15;
    cfg.control_length_x = 120.0;
    cfg.control_length_y = 120.0;
    cfg.export_ovito = false;
    cfg.has_rng_seed = true;
    cfg.rng_seed = seed;

    AmorphousTarget target(props.Z, props.M, props.density_g_cm3);
    CascadeEngine engine(cfg, &target);
    PersistentDefectRegistry reg(6.0, props.a0);
    engine.run_cumulative(reg);

    BallisticRangeStat out;
    out.final_vac = reg.count_active_vacancies();
    out.final_sia = reg.count_active_interstitials();
    const auto& imps = reg.get_implanted_records();
    double sum_d = 0.0;
    for (const auto& rec : imps) sum_d += rec.depth_A;
    out.mean_Rp_A = imps.empty() ? 0.0 : (sum_d / static_cast<double>(imps.size()));
    out.R_N = static_cast<double>(reg.get_backscattered_ions()) / static_cast<double>(std::max(1, n_ions));
    return out;
}

void test_gate_m1_params_eos_and_ballistic_ranges() {
    std::cout << "\n=== Gate M1: Element-Specific He Metal Params, EoS Curvature & Low-E Reflection ===\n";

    // 1. Verify element-specific MaterialDatabase He params & elastic constants
    const auto hp_si = MaterialDatabase::get_helium_params(14);
    const auto hp_w  = MaterialDatabase::get_helium_params(74);
    const auto hp_fe = MaterialDatabase::get_helium_params(26);
    const auto hp_cu = MaterialDatabase::get_helium_params(29);
    const auto hp_ni = MaterialDatabase::get_helium_params(28);
    const auto hp_ti = MaterialDatabase::get_helium_params(22);

    require(std::abs(hp_si.he_em_eV - 1.26) < 1e-6 && std::abs(hp_si.he_esol_eV - 0.48) < 1e-6 && std::abs(hp_si.get_curv_eV()) < 1e-9, "Si He VWW params mismatch");
    require(hp_si.he_tm_bulk == 0, "Si bulk TM must stay disabled");
    require(std::abs(hp_w.he_esol_eV - 6.16) < 1e-6 && std::abs(hp_w.get_curv_eV() - 1.59) < 1e-6, "W He params mismatch");
    require(std::abs(hp_fe.he_esol_eV - 4.37) < 1e-6 && std::abs(hp_fe.he_eb_he2_eV - 0.43) < 1e-6 && std::abs(hp_fe.he_eb_hev1_eV - 2.30) < 1e-6 && hp_fe.he_tm_bulk == 5, "Fe He params mismatch");
    require(std::abs(hp_cu.he_esol_eV - 3.95) < 1e-6 && std::abs(hp_cu.he_eb_hev1_eV - 2.49) < 1e-6 && hp_cu.he_tm_bulk == 3, "Cu He params mismatch");
    require(std::abs(hp_ni.he_esol_eV - 4.50) < 1e-6 && std::abs(hp_ni.he_eb_he2_eV - 0.22) < 1e-6 && hp_ni.he_tm_bulk == 6, "Ni He params mismatch");
    require(std::abs(hp_ti.he_esol_eV - 2.67) < 1e-6 && std::abs(hp_ti.he_eb_hev1_eV - 1.10) < 1e-6 && std::abs(hp_ti.he_em_eV - 0.30) < 1e-6 && std::abs(hp_ti.he_eb_he2_eV - 0.66) < 1e-6 && hp_ti.he_tm_bulk == 5, "Ti He params mismatch");

    const auto ec_w  = MaterialDatabase::get_elastic_constants_GPa(74);
    const auto ec_cu = MaterialDatabase::get_elastic_constants_GPa(29);
    const auto ec_ti = MaterialDatabase::get_elastic_constants_GPa(22);
    require(std::abs(ec_w.zener_A - 1.0) < 0.05, "W Zener anisotropy mismatch");
    require(ec_cu.zener_A > 3.0 && ec_cu.mu_easy_slip_GPa < 45.0, "Cu anisotropic slip modulus mismatch");
    require(std::abs(ec_ti.C66 - 35.0) < 1e-6 && std::abs(ec_ti.mu_easy_slip_GPa - 35.0) < 1e-6, "Ti prismatic C66=35 GPa mismatch");

    // Verify std::optional<double> he_gb_dihedral_ratio supports negative interfacial energy ratios
    SimulationConfig cfg_neg;
    require(!cfg_neg.he_gb_dihedral_ratio.has_value(), "Default he_gb_dihedral_ratio must be nullopt");
    cfg_neg.he_gb_dihedral_ratio = -0.25;
    auto hp_w_neg = cfg_neg.get_effective_he_params(MaterialDatabase::get_properties(74));
    require(std::abs(hp_w_neg.he_gb_dihedral_ratio - (-0.25)) < 1e-9, "Negative he_gb_dihedral_ratio must pass through");

    // 2. Verify W HeV1 curvature binding (4.57 eV, Becquart 2007/2009) -> zero RT leakage, realistic ~1500-1800 K TDS desorption
    const double omega_w = MaterialDatabase::get_atomic_volume_A3(MaterialDatabase::get_properties(74));
    auto eos_w_rt = HeliumKineticsManager::compute_he_eos(1, 1, 300.0, omega_w, hp_w.he_esol_eV, hp_w.he_em_eV, hp_w.he_d0_A2_s, hp_w.get_curv_eV(), hp_w.he_s0_ostwald);
    auto eos_w_hi = HeliumKineticsManager::compute_he_eos(1, 1, 1650.0, omega_w, hp_w.he_esol_eV, hp_w.he_em_eV, hp_w.he_d0_A2_s, hp_w.get_curv_eV(), hp_w.he_s0_ostwald);
    std::cout << "  W He1V1 EoS: E_bind_0=" << eos_w_rt.E_bind_0_eV << " eV | K_emit(300K)=" << eos_w_rt.K_emit_He_s
              << " s^-1 | K_emit(1650K)=" << eos_w_hi.K_emit_He_s << " s^-1\n";
    require(std::abs(eos_w_rt.E_bind_0_eV - 4.57) < 1e-6, "W He1V1 E_bind_0 must equal 4.57 eV");
    require(eos_w_rt.K_emit_He_s < 1e-20, "W He1V1 must not detrap at 300 K");
    require(eos_w_hi.K_emit_He_s > 1e-3, "W He1V1 must thermally detrap near 1650 K");

    // 3. Low-energy He -> W/Fe/Cu/Ni/Ti ballistic range & reflection verification (100 eV & 1000 eV)
    struct BenchCase { int Z; const char* sym; double E_eV; double rp_lo; double rp_hi; double rn_lo; double rn_hi; bool expect_zero_v; };
    const std::vector<BenchCase> cases = {
        {74, "W",  100.0,  6.0,  35.0, 0.40, 0.78, true},   // Sub-threshold (E_th ~ 492 eV) -> strictly 0 ballistic vacancies!
        {74, "W", 1000.0, 35.0, 140.0, 0.25, 0.68, false},
        {26, "Fe", 100.0,  8.0,  35.0, 0.18, 0.60, false},
        {29, "Cu", 500.0, 22.0,  95.0, 0.15, 0.55, false},
        {28, "Ni", 500.0, 20.0,  90.0, 0.15, 0.55, false},
        {22, "Ti", 500.0, 30.0, 130.0, 0.10, 0.48, false},
    };
    for (size_t idx = 0; idx < cases.size(); ++idx) {
        const auto& c = cases[idx];
        auto st = run_he_metal_ballistic(c.Z, c.E_eV, 250, 71001u + static_cast<uint32_t>(idx) * 13u);
        std::cout << "  He -> " << c.sym << " E=" << std::setw(4) << c.E_eV
                  << " eV: Rp=" << std::fixed << std::setprecision(1) << st.mean_Rp_A
                  << " A | RN=" << std::setprecision(3) << st.R_N
                  << " | V=" << st.final_vac << "\n";
        require(st.mean_Rp_A >= c.rp_lo && st.mean_Rp_A <= c.rp_hi, "Ballistic Rp out of expected window");
        require(st.R_N >= c.rn_lo && st.R_N <= c.rn_hi, "Ballistic RN reflection out of expected window");
        if (c.expect_zero_v) {
            require(st.final_vac == 0, "Sub-threshold 100 eV He -> W must create 0 ballistic vacancies");
        }
    }
    std::cout << "  [PASS] Gate M1 verified!\n";
}

BubbleTableSummary run_he_metal_coupled(
    int Z_target,
    double E_eV,
    double T_K,
    double flux_cm2_s,
    int n_ions,
    bool enable_self_trapping,
    bool enable_dyn_surf,
    uint32_t seed
) {
    const auto& props = MaterialDatabase::get_properties(Z_target);
    SimulationConfig cfg;
    cfg.incident_energy = E_eV;
    cfg.ion_Z = 2;
    cfg.ion_M = 4.0026;
    cfg.incident_angle_deg = 7.0;
    cfg.azimuth_angle_deg = 17.0;
    cfg.num_ions = n_ions;
    cfg.temperature_K = T_K;
    cfg.E_d = props.Ed_avg;
    cfg.target_a0 = props.a0;
    cfg.use_crystalline_target = true;
    cfg.channeling_direction = false;
    cfg.cumulative_mode = true;
    cfg.temporal_evolution_mode = 2;
    cfg.enable_he_bubbles = true;
    cfg.he_self_trapping = enable_self_trapping;
    cfg.enable_dynamic_surface = enable_dyn_surf;
    cfg.surface_grid_spacing_A = 5.0;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = flux_cm2_s;
    cfg.control_length_x = 80.0;
    cfg.control_length_y = 80.0;
    cfg.export_ovito = false;
    cfg.has_rng_seed = true;
    cfg.rng_seed = seed;

    CrystallineTarget target(props.Z, props.M, props.density_g_cm3, T_K, props.a0);
    CascadeEngine engine(cfg, &target);
    PersistentDefectRegistry reg(6.0, props.a0);
    engine.run_cumulative(reg); // Built-in strict Host & He conservation aborts on any violation
    return parse_bubble_table("cumulative_he_bubbles.txt");
}

void test_gate_m2_self_trapping_and_trap_mutation() {
    std::cout << "\n=== Gate M2: Sub-Threshold 100 eV He -> W Self-Trapping, Flux & Thermal Competition ===\n";

    // 1. Sub-threshold 100 eV He -> W (0 ballistic vacancies!) at high plasma flux (1e20 cm^-2 s^-1, 300 K)
    //    MUST nucleate near-surface bubbles via self-trapping + Trap Mutation with exact Host & He conservation!
    auto w_hi_flux = run_he_metal_coupled(74, 100.0, 300.0, 1.0e20, 600, true, true, 82001u);
    std::cout << "  100 eV He->W (300K, 1e20, TM=ON):  Ions=" << w_hi_flux.total_he_ions
              << " | TM=" << w_hi_flux.trap_mutations << " | N_bub=" << w_hi_flux.num_bubbles
              << " | He_bub=" << w_hi_flux.he_in_bubbles << " | Outgas=" << w_hi_flux.he_outgassed
              << " | BS=" << w_hi_flux.he_backscattered << " | LP=" << w_hi_flux.loop_punches
              << " | maxP=" << w_hi_flux.max_P_GPa << " GPa\n";
    require(w_hi_flux.total_he_ions == 600, "W high-flux total_he_ions mismatch");
    require(w_hi_flux.he_mobile + w_hi_flux.he_int_clusters + w_hi_flux.he_in_bubbles + w_hi_flux.he_in_gb + w_hi_flux.he_outgassed + w_hi_flux.he_backscattered == 600, "W high-flux He conservation mismatch");
    require(w_hi_flux.trap_mutations >= 1, "Sub-threshold 100 eV He->W must trigger Trap Mutation");
    require(w_hi_flux.num_bubbles >= 1 && w_hi_flux.he_in_bubbles >= 3, "Sub-threshold 100 eV He->W must nucleate pressurized bubbles");

    // 2. Control check: same 100 eV He -> W with --no-he-self-trapping -> ZERO trap mutations & ZERO bubbles!
    auto w_no_tm = run_he_metal_coupled(74, 100.0, 300.0, 1.0e20, 400, false, false, 82001u);
    std::cout << "  100 eV He->W (300K, 1e20, TM=OFF): TM=" << w_no_tm.trap_mutations
              << " | N_bub=" << w_no_tm.num_bubbles << " | He_bub=" << w_no_tm.he_in_bubbles << "\n";
    require(w_no_tm.trap_mutations == 0 && w_no_tm.num_bubbles == 0, "TM=OFF sub-threshold W must produce 0 bubbles");

    // 3. Low flux (1e15 cm^-2 s^-1, 300 K) -> negligible dimer hazard, dramatically lower retention than 1e20
    auto w_lo_flux = run_he_metal_coupled(74, 100.0, 300.0, 1.0e15, 400, true, false, 82002u);
    std::cout << "  100 eV He->W (300K, 1e15, TM=ON):  TM=" << w_lo_flux.trap_mutations
              << " | N_bub=" << w_lo_flux.num_bubbles << " | He_bub=" << w_lo_flux.he_in_bubbles << "\n";
    require(w_lo_flux.he_in_bubbles < w_hi_flux.he_in_bubbles, "Low flux must retain fewer He in bubbles than high flux");
    require(w_lo_flux.trap_mutations == 0, "Low flux 1e15 sub-threshold W should have 0 TM in 400 ions");

    // 4. High temperature (1050 K, 1e18 cm^-2 s^-1) -> thermal dissociation suppresses embryonic He_2 clusters
    auto w_hi_temp = run_he_metal_coupled(74, 100.0, 1050.0, 1.0e18, 400, true, false, 82003u);
    std::cout << "  100 eV He->W (1050K, 1e18, TM=ON): TM=" << w_hi_temp.trap_mutations
              << " | N_bub=" << w_hi_temp.num_bubbles << " | He_bub=" << w_hi_temp.he_in_bubbles << "\n";
    require(w_hi_temp.he_in_bubbles < w_hi_flux.he_in_bubbles, "High T thermal dissociation must suppress He2 self-trapping");

    // 5. Multi-metal coupled smoke verification across Fe, Cu, Ni, Ti (500 eV, 300 K, 1e18 cm^-2 s^-1)
    for (const auto& [Z_m, sym] : std::vector<std::pair<int, const char*>>{{26, "Fe"}, {29, "Cu"}, {28, "Ni"}, {22, "Ti"}}) {
        auto st = run_he_metal_coupled(Z_m, 500.0, 300.0, 1.0e18, 160, true, false, 83000u + static_cast<uint32_t>(Z_m));
        std::cout << "  500 eV He->" << sym << " (300K, 1e18): Ions=" << st.total_he_ions
                  << " | TM=" << st.trap_mutations << " | N_bub=" << st.num_bubbles
                  << " | He_bub=" << st.he_in_bubbles << " | LP=" << st.loop_punches
                  << " | maxP=" << st.max_P_GPa << " GPa\n";
        require(st.total_he_ions == 160, "Multi-metal total_he_ions mismatch");
        require(st.he_mobile + st.he_int_clusters + st.he_in_bubbles + st.he_in_gb + st.he_outgassed + st.he_backscattered == 160, "Multi-metal He conservation mismatch");
        require(st.num_bubbles >= 1 && st.he_in_bubbles >= 1, "Multi-metal 500 eV He must nucleate bubbles");
    }
    std::cout << "  [PASS] Gate M2 verified!\n";
}

void test_gate_m3_poly_gb_segregation_and_lenticular_bubbles() {
    std::cout << "\n=== Gate M3: Polycrystalline GB Segregation, Lenticular Geometry & Phase 4B Conservation ===\n";

    // 1. Exact lenticular geometry analytical check
    const double V_test = 1000.0;
    auto g_sph = HeliumKineticsManager::compute_lenticular_geometry(V_test, 0.0);
    auto g_w   = HeliumKineticsManager::compute_lenticular_geometry(V_test, 0.42);
    auto g_60  = HeliumKineticsManager::compute_lenticular_geometry(V_test, 1.00);
    auto g_neg = HeliumKineticsManager::compute_lenticular_geometry(V_test, -0.25);

    std::cout << "  Lenticular check: ratio=0.0 -> c/a=" << g_sph.aspect_c_over_a
              << " | ratio=0.42(W) -> psi=" << (g_w.psi_rad * 180.0 / 3.14159265358979323846)
              << " deg, c/a=" << g_w.aspect_c_over_a << ", a/Req=" << (g_w.a_gb_A / g_w.R_eq_A)
              << " | ratio=1.0 -> c/a=" << g_60.aspect_c_over_a
              << " | ratio=-0.25 -> psi=" << (g_neg.psi_rad * 180.0 / 3.14159265358979323846) << " deg\n";
    require(std::abs(g_sph.aspect_c_over_a - 1.0) < 1e-6 && std::abs(g_sph.f_v - 1.0) < 1e-6, "ratio=0 must be exact sphere");
    require(g_w.aspect_c_over_a < 0.85 && g_w.a_gb_A > g_w.R_eq_A && g_w.R_curv_A > g_w.R_eq_A, "Clean W HAGB must flatten");
    require(std::abs(g_60.f_v - 0.3125) < 1e-6 && std::abs(g_60.aspect_c_over_a - std::tan(3.14159265358979323846 / 6.0)) < 1e-5, "psi=60 deg exact check failed");
    require(std::isfinite(g_neg.R_curv_A) && g_neg.psi_rad > 1.5707963267948966, "Negative interfacial ratio must remain finite with psi > 90 deg");

    // 2. Direct Two-Tier GB Nucleation check:
    //    Tier 1 (N_V_abs > 0) consumes GB vacancy without SIA emission;
    //    Tier 2 (N_V_abs == 0, he_atoms_seg >= n_TM^GB) absorbs +1 SIA into GB core!
    const auto& fe = MaterialDatabase::get_properties(26);
    {
        SimulationConfig cfg;
        cfg.target_a0 = fe.a0;
        cfg.temperature_K = 600.0;
        cfg.ion_Z = 2;
        cfg.ion_M = 4.0026;
        cfg.cumulative_mode = true;
        cfg.control_length_x = 120.0;
        cfg.control_length_y = 120.0;
        cfg.enable_he_bubbles = true;
        cfg.he_self_trapping = true;
        cfg.gb_rebake_interval = 0;

        PolycrystallineTarget poly(fe.Z, fe.M, fe.density_g_cm3, cfg,
            "Testing/CumulativeBenchmark/Poly.seed", "Testing/CumulativeBenchmark/Poly.euler");
        auto& topo = poly.get_topology();
        auto& gb_reg = poly.get_gb_registry();

        // Pick two active deep HAGB patches (> 25 A below surface so no surface outcrop outgassing)
        uint32_t pid_tier1 = INVALID_PATCH_ID;
        uint32_t pid_tier2 = INVALID_PATCH_ID;
        for (const auto& pt : gb_reg.get_patches()) {
            if (pt.centroid.x > 30.0 && pt.centroid.x < 120.0 && pt.csl_sigma == 1 && pt.s_gb_nm2 > 4.0) {
                if (pid_tier1 == INVALID_PATCH_ID) pid_tier1 = pt.patch_id;
                else if (pt.grain_i != gb_reg.get_patch(pid_tier1).grain_i || pt.grain_j != gb_reg.get_patch(pid_tier1).grain_j) {
                    pid_tier2 = pt.patch_id;
                    break;
                }
            }
        }
        require(pid_tier1 != INVALID_PATCH_ID && pid_tier2 != INVALID_PATCH_ID, "Need two interior HAGB patches for Tier1/Tier2 check");

        BoundaryManager bm(cfg);
        PersistentDefectRegistry reg(6.0, fe.a0);
        reg.set_lattice_type(fe.type);
        HeliumKineticsManager hm(cfg, fe, bm, 93001u);

        // Preload Tier 1 patch with 3 absorbed GB vacancies + 2 segregated He
        gb_reg.absorb_vacancy_to_patch(pid_tier1, 3);
        int64_t v_gb_before = gb_reg.get_total_absorbed_vacancies();
        int64_t i_gb_before = gb_reg.get_total_absorbed_interstitials();
        gb_reg.absorb_he_to_patch(pid_tier1, 2);
        // Also register those 2 He in total_he_ions via inject + direct accounting: simpler -> run segregation kinetics directly
        // Preload Tier 2 patch with 0 GB vacancies + 3 segregated He
        gb_reg.absorb_he_to_patch(pid_tier2, 3);

        int nuc = hm.run_gb_he_segregation_kinetics(reg, 1.0e-4, 600.0, nullptr, &topo, &gb_reg);
        int64_t v_gb_after = gb_reg.get_total_absorbed_vacancies();
        int64_t i_gb_after = gb_reg.get_total_absorbed_interstitials();
        int64_t v_bulk_after = reg.count_active_vacancies();
        int64_t i_bulk_after = reg.count_active_interstitials();
        std::cout << "  Two-Tier GB Nucleation: nuc=" << nuc
                  << " | V_GB: " << v_gb_before << "->" << v_gb_after
                  << " | I_GB: " << i_gb_before << "->" << i_gb_after
                  << " | V_bulk=" << v_bulk_after << " | I_bulk=" << i_bulk_after << "\n";
        require(nuc == 2, "Both Tier-1 and Tier-2 HAGB patches must nucleate lenticular GB bubbles");
        require(v_gb_after == v_gb_before - 1, "Tier-1 patch must consume exactly 1 GB vacancy");
        require(i_gb_after == i_gb_before + 1, "Tier-2 patch must absorb +1 SIA into GB core");
        require(i_bulk_after == 0, "Neither Tier-1 nor unsaturated Tier-2 should emit bulk SIAs");
        // Exact host balance: (V_bulk + V_GB) - (I_bulk + I_GB) == (2 + 2) - (0 + 1) == 3 == initial (0 + 3) - 0!
        require((v_bulk_after + v_gb_after) - (i_bulk_after + i_gb_after) == v_gb_before - i_gb_before, "Two-Tier GB nucleation violated host conservation");

        int n_gb_len = 0;
        for (const auto& [cid, cl] : reg.get_all_clusters()) {
            (void)cid;
            if (cl.is_gb_bubble) {
                n_gb_len++;
                require(cl.lens_c_A < cl.lens_a_A, "HAGB bubble must be flattened (c_gb < a_gb)");
            }
        }
        require(n_gb_len == 2, "Both nucleated GB bubbles must carry lenticular GB metadata");
    }

    // 3. Live polycrystalline 500 eV He -> Poly Fe with Phase 4B rebake enabled
    {
        SimulationConfig cfg;
        cfg.incident_energy = 500.0;
        cfg.ion_Z = 2;
        cfg.ion_M = 4.0026;
        cfg.incident_angle_deg = 7.0;
        cfg.azimuth_angle_deg = 17.0;
        cfg.num_ions = 200;
        cfg.temperature_K = 550.0;
        cfg.E_d = fe.Ed_avg;
        cfg.target_a0 = fe.a0;
        cfg.use_crystalline_target = true;
        cfg.channeling_direction = false;
        cfg.cumulative_mode = true;
        cfg.temporal_evolution_mode = 2;
        cfg.enable_he_bubbles = true;
        cfg.he_self_trapping = true;
        cfg.he_aniso_lp = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e18;
        cfg.control_length_x = 120.0;
        cfg.control_length_y = 120.0;
        cfg.gb_rebake_interval = 40;
        cfg.export_ovito = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 93005u;

        PolycrystallineTarget poly(fe.Z, fe.M, fe.density_g_cm3, cfg,
            "Testing/CumulativeBenchmark/Poly.seed", "Testing/CumulativeBenchmark/Poly.euler");
        CascadeEngine engine(cfg, &poly);
        PersistentDefectRegistry reg(6.0, fe.a0);
        engine.run_cumulative(reg); // Built-in Host + He conservation audit runs on EVERY ion & Phase 4B rebake!

        auto st = parse_bubble_table("cumulative_he_bubbles.txt");
        std::cout << "  Live 500 eV He -> Poly Fe (550K, Phase 4B rebake): Ions=" << st.total_he_ions
                  << " | N_bub=" << st.num_bubbles << " | N_GB_bub=" << st.num_gb_bubbles
                  << " | min(c/a)_GB=" << std::fixed << std::setprecision(3) << st.min_gb_aspect
                  << " | f_cov_GB=" << std::setprecision(5) << st.gb_bubble_coverage
                  << " | GB_vac_fed=" << st.gb_vac_fed << " | InGB_seg=" << st.he_in_gb << "\n";
        require(st.total_he_ions == 200, "Poly Fe total_he_ions mismatch");
        require(st.he_mobile + st.he_int_clusters + st.he_in_bubbles + st.he_in_gb + st.he_outgassed + st.he_backscattered == 200, "Poly Fe He conservation mismatch");
        require(st.num_gb_bubbles >= 1, "Poly Fe must nucleate lenticular GB bubbles");
        require(st.min_gb_aspect < 0.90, "Poly Fe GB bubbles must be flattened (c/a < 0.90)");
        require(st.gb_bubble_coverage > 0.0, "Poly Fe GB bubble coverage must be positive");
    }

    std::cout << "  [PASS] Gate M3 verified!\n";
}

void test_gate_m4_anisotropic_crystallographic_loop_punching() {
    std::cout << "\n=== Gate M4: Anisotropic Crystallographic Loop Punching (BCC W, FCC Cu, HCP Ti) ===\n";

    // Helper: plant a pressurized bubble at given depth & evaluate anisotropic loop punching directly
    struct LPTestResult {
        int punches{0};
        int64_t surf_escaped_sias{0};
        int glissile_loops{0};
        double max_angle_err_rad{0.0};
        double max_bz_abs{0.0};
        double post_P_GPa{0.0};
    };

    auto run_lp_probe = [&](int Z_t, int h, int k, int l, double depth_A, int n_vac_init, int m_he_init, double T_K) -> LPTestResult {
        const auto& props = MaterialDatabase::get_properties(Z_t);
        SimulationConfig cfg;
        cfg.target_a0 = props.a0;
        cfg.temperature_K = T_K;
        cfg.surface_h = h;
        cfg.surface_k = k;
        cfg.surface_l = l;
        cfg.control_length_x = 120.0;
        cfg.control_length_y = 120.0;
        cfg.enable_he_bubbles = true;
        cfg.he_aniso_lp = true;
        cfg.enable_surface_sink = true;

        BoundaryManager bm(cfg);
        PersistentDefectRegistry reg(6.0, props.a0);
        reg.set_lattice_type(props.type);
        reg.set_c0(props.c0);
        HeliumKineticsManager hm(cfg, props, bm, 94001u + static_cast<uint32_t>(Z_t));

        Vector3D bpos = bm.get_u_axis() * depth_A;
        std::vector<int32_t> vids;
        for (int i = 0; i < n_vac_init; ++i) vids.push_back(reg.add_defect(DefectType::VACANCY, bpos, 0.0));
        reg.add_sputtered_atoms(n_vac_init); // Establish exact initial V-I = N_sput baseline before LP check
        int32_t cid = reg.create_cluster(DefectType::VACANCY, vids);
        reg.get_cluster(cid).he_atoms = m_he_init;

        LPTestResult out;
        out.punches = hm.run_bubble_loop_punching(reg, T_K, nullptr, nullptr, nullptr);
        out.surf_escaped_sias = hm.get_total_surface_escaped_punched_sias();
        out.post_P_GPa = reg.get_cluster(cid).bubble_pressure_GPa;

        // Verify exact host conservation: V_bulk - I_bulk == N_I_surf
        require(reg.assert_open_surface_mass_conservation(0, 0, 0, 0), "Anisotropic LP violated host mass conservation");

        // Verify crystallographic Burgers vector alignment of all punched SIA loops
        std::vector<Vector3D> valid_axes;
        if (props.type == LatticeType::BCC) {
            valid_axes = {
                Vector3D{1,1,1}.normalized(), Vector3D{-1,1,1}.normalized(),
                Vector3D{1,-1,1}.normalized(), Vector3D{1,1,-1}.normalized()
            };
        } else if (props.type == LatticeType::FCC) {
            valid_axes = {
                Vector3D{1,1,0}.normalized(), Vector3D{1,-1,0}.normalized(),
                Vector3D{1,0,1}.normalized(), Vector3D{1,0,-1}.normalized(),
                Vector3D{0,1,1}.normalized(), Vector3D{0,1,-1}.normalized()
            };
        } else if (props.type == LatticeType::HCP) {
            valid_axes = {
                Vector3D{1.0, 0.0, 0.0},
                Vector3D{0.5, 0.8660254037844386, 0.0},
                Vector3D{-0.5, 0.8660254037844386, 0.0}
            };
        }

        for (const auto& [cl_id, cl] : reg.get_all_clusters()) {
            (void)cl_id;
            if (cl.type == DefectType::INTERSTITIAL && cl.is_loop) {
                if (cl.is_glissile) out.glissile_loops++;
                Vector3D b_hat = cl.burgers_vector.normalized();
                out.max_bz_abs = std::max(out.max_bz_abs, std::abs(b_hat.z));
                double best_dot = 0.0;
                for (const auto& ax : valid_axes) {
                    best_dot = std::max(best_dot, std::abs(b_hat.dot(ax)));
                }
                double ang_err = std::acos(std::clamp(best_dot, -1.0, 1.0));
                out.max_angle_err_rad = std::max(out.max_angle_err_rad, ang_err);
            }
        }
        return out;
    };

    // 1. BCC W: deep bubble punches glissile 1/2<111> loop; shallow W(111) escapes straight to surface along [111]!
    auto w_deep = run_lp_probe(74, 1, 0, 0, 80.0, 10, 45, 600.0);
    auto w_111_shallow = run_lp_probe(74, 1, 1, 1, 14.0, 10, 45, 600.0);
    std::cout << "  BCC W(100) deep:   punches=" << w_deep.punches << " | glissile_loops=" << w_deep.glissile_loops
              << " | <111> err=" << w_deep.max_angle_err_rad << " rad | postP=" << w_deep.post_P_GPa << " GPa\n";
    std::cout << "  BCC W(111) shallow: punches=" << w_111_shallow.punches
              << " | surf_escaped_SIAs=" << w_111_shallow.surf_escaped_sias << "\n";
    require(w_deep.punches == 1 && w_deep.glissile_loops == 1 && w_deep.max_angle_err_rad < 1e-3, "W deep LP must nucleate exact 1/2<111> glissile loop");
    require(w_111_shallow.punches == 1 && w_111_shallow.surf_escaped_sias > 0, "Shallow W(111) LP must escape directly along [111] to free surface");

    // 2. FCC Cu: high Zener anisotropy (mu_{111}=40.8 GPa) punches exact 1/2<110> glissile loop at lower pressure than W!
    auto cu_deep = run_lp_probe(29, 1, 0, 0, 80.0, 10, 45, 600.0);
    std::cout << "  FCC Cu(100) deep:  punches=" << cu_deep.punches << " | glissile_loops=" << cu_deep.glissile_loops
              << " | <110> err=" << cu_deep.max_angle_err_rad << " rad | postP=" << cu_deep.post_P_GPa << " GPa\n";
    require(cu_deep.punches == 1 && cu_deep.glissile_loops == 1 && cu_deep.max_angle_err_rad < 1e-3, "Cu deep LP must nucleate exact 1/2<110> glissile loop");
    require(cu_deep.post_P_GPa < w_deep.post_P_GPa, "Anisotropic soft Cu must relax to lower post-LP pressure than stiff W");

    // 3. HCP Ti: Basal Ti(0001) vs Prismatic Ti(10-10) surface-escape anisotropy + exact basal <a> Burgers vector!
    auto ti_basal_shallow = run_lp_probe(22, 0, 0, 1, 14.0, 10, 45, 600.0);
    auto ti_prism_shallow = run_lp_probe(22, 1, 0, 0, 14.0, 10, 45, 600.0);
    std::cout << "  HCP Ti(0001) shallow:  punches=" << ti_basal_shallow.punches
              << " | glissile_<a>=" << ti_basal_shallow.glissile_loops
              << " | |b_z|=" << ti_basal_shallow.max_bz_abs
              << " | surf_escaped_SIAs=" << ti_basal_shallow.surf_escaped_sias << "\n";
    std::cout << "  HCP Ti(10-10) shallow: punches=" << ti_prism_shallow.punches
              << " | surf_escaped_SIAs=" << ti_prism_shallow.surf_escaped_sias << "\n";
    require(ti_basal_shallow.punches == 1 && ti_basal_shallow.glissile_loops == 1, "Ti(0001) must punch basal <a> loop trapped parallel to surface");
    require(ti_basal_shallow.max_angle_err_rad < 1e-3 && ti_basal_shallow.max_bz_abs < 1e-3, "Ti <a> loop Burgers vector must lie strictly in basal (0001) plane");
    require(ti_basal_shallow.surf_escaped_sias == 0, "Ti(0001) <a> glide cylinders lie parallel to surface -> 0 direct surface escape");
    require(ti_prism_shallow.punches == 1 && ti_prism_shallow.surf_escaped_sias > 0, "Ti(10-10) <a> glide cylinders exit directly to surface -> positive escape");

    std::cout << "  [PASS] Gate M4 verified!\n";
}

// =========================================================================
// Gate M5: End-to-End High-T He -> W TDS Ramp & Dual Conservation Audit
// =========================================================================
void test_gate_m5_high_t_tds_and_conservation() {
    std::cout << "\n=== Gate M5: He -> W Self-Trapping Implantation + High-T Linear TDS Ramp (300 -> 2100 K) ===\n";
    const auto& props = MaterialDatabase::get_properties(74); // W

    SimulationConfig cfg;
    cfg.incident_energy = 100.0;
    cfg.ion_Z = 2;
    cfg.ion_M = 4.0026;
    cfg.incident_angle_deg = 7.0;
    cfg.azimuth_angle_deg = 17.0;
    cfg.num_ions = 600;
    cfg.temperature_K = 300.0;
    cfg.E_d = props.Ed_avg;
    cfg.target_a0 = props.a0;
    cfg.use_crystalline_target = true;
    cfg.channeling_direction = false;
    cfg.cumulative_mode = true;
    cfg.temporal_evolution_mode = 2;
    cfg.enable_he_bubbles = true;
    cfg.he_self_trapping = true;
    cfg.he_aniso_lp = true;
    cfg.enable_amorphization = false;
    cfg.enable_dynamic_surface = false;
    cfg.flux_defined = true;
    cfg.flux_ions_cm2_s = 1.0e20;
    cfg.control_length_x = 80.0;
    cfg.control_length_y = 80.0;
    cfg.export_ovito = false;
    cfg.has_rng_seed = true;
    cfg.rng_seed = 82001u;
    cfg.post_anneal_temp_K = 300.0;
    cfg.post_anneal_time_s = 900.0;
    cfg.post_anneal_ramp_K_s = 2.0; // 300 K -> 2100 K
    cfg.post_anneal_steps = 36;
    cfg.post_anneal_isochronal = false;

    const auto orig_cwd = std::filesystem::current_path();
    const auto out_dir = orig_cwd / "tmp_gate_m5_he_w_tds";
    std::error_code ec;
    std::filesystem::remove_all(out_dir, ec);
    std::filesystem::create_directories(out_dir, ec);
    std::filesystem::current_path(out_dir, ec);

    {
        CrystallineTarget target(props.Z, props.M, props.density_g_cm3, cfg.temperature_K, props.a0);
        CascadeEngine engine(cfg, &target);
        PersistentDefectRegistry reg(6.0, props.a0);
        engine.run_cumulative(reg);
    }

    const auto bub_path = out_dir / "cumulative_he_bubbles.txt";
    const auto tds_path = out_dir / "cumulative_he_tds.txt";
    const auto rec_path = out_dir / "cumulative_anneal_recovery.txt";
    const bool has_bub = std::filesystem::exists(bub_path) && std::filesystem::file_size(bub_path) > 0;
    const bool has_tds = std::filesystem::exists(tds_path) && std::filesystem::file_size(tds_path) > 0;
    const bool has_rec = std::filesystem::exists(rec_path) && std::filesystem::file_size(rec_path) > 0;

    BubbleTableSummary bub_sum = parse_bubble_table(bub_path.string());

    std::ifstream f_tds(tds_path);
    std::string line;
    double first_out = -1.0, last_out = -1.0;
    double peak_rate = 0.0, peak_T = 0.0;
    double first_bub_he = -1.0, bub_he_500K = -1.0, last_bub_he = -1.0;
    int n_tds_rows = 0;
    while (std::getline(f_tds, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        double t_s = 0.0, T_K = 0.0, cum_out = 0.0, rate = 0.0, he_bub = 0.0;
        if (iss >> t_s >> T_K >> cum_out >> rate >> he_bub) {
            if (n_tds_rows == 0) {
                first_out = cum_out;
                first_bub_he = he_bub;
            }
            if (T_K <= 505.0) {
                bub_he_500K = he_bub;
            }
            last_out = cum_out;
            last_bub_he = he_bub;
            if (rate > peak_rate) {
                peak_rate = rate;
                peak_T = T_K;
            }
            n_tds_rows++;
        }
    }
    f_tds.close();

    std::filesystem::current_path(orig_cwd, ec);
    std::filesystem::remove_all(out_dir, ec);

    const int accounted = bub_sum.he_mobile + bub_sum.he_int_clusters + bub_sum.he_in_gb
                        + bub_sum.he_in_bubbles + bub_sum.he_outgassed + bub_sum.he_backscattered;
    std::cout << "  TDS rows=" << n_tds_rows << " | He_bub: " << first_bub_he
              << " (500K:" << bub_he_500K << ") -> " << last_bub_he
              << " | Outgassed: " << first_out << " -> " << last_out
              << " | Peak T_TDS=" << peak_T << " K (rate=" << peak_rate << " He/s)\n";
    std::cout << "  Ledger: total=" << bub_sum.total_he_ions << " accounted=" << accounted
              << " (mob=" << bub_sum.he_mobile << ", intClus=" << bub_sum.he_int_clusters
              << ", gb=" << bub_sum.he_in_gb << ", bub=" << bub_sum.he_in_bubbles
              << ", out=" << bub_sum.he_outgassed << ", bs=" << bub_sum.he_backscattered << ")\n";

    require(has_bub && has_tds && has_rec, "Gate M5 must emit cumulative_he_bubbles.txt, cumulative_he_tds.txt, and cumulative_anneal_recovery.txt");
    require(n_tds_rows >= 30, "Gate M5 TDS must have full ramp steps");
    require(first_bub_he > 0.0, "Gate M5 must start anneal with self-trapped He bubbles in W");
    require(bub_he_500K >= 0.90 * first_bub_he, "W bubbles must remain thermally stable up to 500 K");
    require(last_out > first_out && last_bub_he == 0.0, "High-T W ramp (to 2100 K) must fully desorb He from bubbles");
    require(peak_T >= 700.0 && peak_T <= 2150.0, "W bubble TDS peak must lie in high-T burst/detrapping window (700-2100 K)");
    require(bub_sum.he_int_clusters == 0, "Interstitial He clusters must fully dissociate by 2100 K");
    require(bub_sum.total_he_ions == 600 && accounted == 600, "Gate M5 exact integer He conservation failed");

    std::cout << "  [PASS] Gate M5 verified!\n";
}

} // namespace

int main() {
    std::cout << "=====================================================================\n";
    std::cout << "  BCA Simulator - He -> Metals (Fe/W/Cu/Ti/Ni) Phases M1 - M5\n";
    std::cout << "=====================================================================\n";
    test_gate_m1_params_eos_and_ballistic_ranges();
    test_gate_m2_self_trapping_and_trap_mutation();
    test_gate_m3_poly_gb_segregation_and_lenticular_bubbles();
    test_gate_m4_anisotropic_crystallographic_loop_punching();
    test_gate_m5_high_t_tds_and_conservation();
    std::cout << "\nALL HE -> METALS PHASE M1 - M5 GATES PASSED!\n";
    return 0;
}
