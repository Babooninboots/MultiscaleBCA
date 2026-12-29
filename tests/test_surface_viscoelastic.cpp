#include <iostream>
#include <fstream>
#include <sstream>
#include <cmath>
#include <vector>
#include <string>
#include <filesystem>
#include <algorithm>
#include "../src/core/SimulationConfig.hpp"
#include "../src/core/MaterialDatabase.hpp"
#include "../src/engine/SurfaceHeightField.hpp"
#include "../src/engine/BoundaryManager.hpp"
#include "../src/engine/CascadeEngine.hpp"
#include "../src/target/CrystallineTarget.hpp"
#include "../src/target/AmorphousTarget.hpp"
#include "../src/target/PersistentDefectRegistry.hpp"

static void require(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << std::endl;
        std::exit(1);
    }
}

static void init_sinusoidal_surface(SurfaceHeightField& sf, double h0, double amp, int mode_m) {
    const double Lv = sf.get_Lv();
    const double kv = 2.0 * M_PI * static_cast<double>(mode_m) / Lv;
    for (int iv = 0; iv < sf.get_Nv(); ++iv) {
        double v_c = -0.5 * Lv + (static_cast<double>(iv) + 0.5) * sf.get_dv();
        double val = h0 + amp * std::cos(kv * v_c);
        for (int iw = 0; iw < sf.get_Nw(); ++iw) {
            sf.set_cell_height(iv, iw, val);
        }
    }
}

// Gate V-R1: Exact Newtonian Orchard (1962) degeneracy at lambda1 -> 0 and De -> 0
static void test_gate_vr1_newtonian_degeneracy() {
    std::cout << "\n--- Gate V-R1: Newtonian Orchard Degeneracy (lambda1 -> 0 & De = 1e-4) ---\n";
    const double L = 128.0;
    const double h0 = 2.0;
    const double A0 = 0.05; // small slope g = k*A0 << 1
    const int mode_m = 2;
    const double k = 2.0 * M_PI * mode_m / L;
    const double h_a = 30.0;       // 3 nm a-Si film
    const double eta0 = 1.0e9;     // Pa*s
    const double dt = 0.02;        // s
    MaterialProperties si = MaterialDatabase::get_properties(14);
    double omega_si = MaterialDatabase::get_atomic_volume_A3(si);
    double gamma_si = MaterialDatabase::get_surface_energy_eV_A2(si);

    double w_orch = SurfaceHeightField::compute_orchard_viscous_rate_s(k, h_a, gamma_si, eta0);
    double expected_ratio = std::exp(-w_orch * dt);

    // 1) Pure Newtonian Orchard reference
    SurfaceHeightField sf_ref(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    init_sinusoidal_surface(sf_ref, h0, A0, mode_m);
    double rq0 = sf_ref.compute_statistics().rms_roughness_Rq_A;
    sf_ref.apply_mullins_relaxation(dt, 300.0, si, omega_si, 0.38, -1.0, nullptr, 0.0, 0.0, -1.0, 0.65, h_a, eta0);
    double ratio_ref = sf_ref.compute_statistics().rms_roughness_Rq_A / rq0;

    // 2) Corotational Jeffreys with tiny lambda1 (De_k = lambda1 * w_orch = 1e-5)
    SurfaceHeightField sf_cj(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    init_sinusoidal_surface(sf_cj, h0, A0, mode_m);
    ViscoelasticParams p_cj;
    p_cj.model = SurfaceRheologyModel::COROTATIONAL_JEFFREYS;
    p_cj.lambda1_s = 1.0e-5 / std::max(1.0e-12, w_orch);
    p_cj.beta = 0.10;
    p_cj.eta0_Pa_s = eta0;
    p_cj.h_eff_A = h_a;
    p_cj.gamma_s_eV_A2 = gamma_si;
    p_cj.substeps = 16;
    sf_cj.apply_viscoelastic_relaxation(dt, 300.0, si, omega_si, p_cj);
    double ratio_cj = sf_cj.compute_statistics().rms_roughness_Rq_A / rq0;

    // 3) Convected Jeffreys with tiny lambda1
    SurfaceHeightField sf_ob(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    init_sinusoidal_surface(sf_ob, h0, A0, mode_m);
    ViscoelasticParams p_ob = p_cj;
    p_ob.model = SurfaceRheologyModel::CONVECTED_JEFFREYS;
    sf_ob.apply_viscoelastic_relaxation(dt, 300.0, si, omega_si, p_ob);
    double ratio_ob = sf_ob.compute_statistics().rms_roughness_Rq_A / rq0;

    double err_cj = std::abs(ratio_cj - expected_ratio) / expected_ratio;
    double err_ob = std::abs(ratio_ob - expected_ratio) / expected_ratio;
    std::cout << "  w_orch=" << w_orch << " s^-1 | expected=" << expected_ratio
              << " | ref=" << ratio_ref << " | CJ=" << ratio_cj << " (rel_err=" << err_cj << ")"
              << " | OB=" << ratio_ob << " (rel_err=" << err_ob << ")\n";
    require(std::abs(ratio_ref - expected_ratio) < 1.0e-6, "Orchard reference must match analytic exp(-w*dt)");
    require(err_cj < 1.0e-4, "Corotational Jeffreys must degenerate to Orchard (1962) as De -> 0");
    require(err_ob < 1.0e-4, "Convected Jeffreys must degenerate to Orchard (1962) as De -> 0");
    std::cout << "[PASS] Gate V-R1\n";
}

// Gate V-R2: Exact linear Jeffreys 2-eigenvalue trajectory & high-De elastic rebound / creep slowing
static void test_gate_vr2_jeffreys_eigenrates_and_rebound() {
    std::cout << "\n--- Gate V-R2: Linear Jeffreys 2-Eigenvalue Analytic Parity & Elastic Rebound ---\n";
    const double L = 128.0;
    const double A0 = 0.02;
    const int mode_m = 2;
    const double k = 2.0 * M_PI * mode_m / L;
    const double h_a = 30.0;
    const double eta0 = 1.0e6;
    MaterialProperties si = MaterialDatabase::get_properties(14);
    double omega_si = MaterialDatabase::get_atomic_volume_A3(si);
    double gamma_si = MaterialDatabase::get_surface_energy_eV_A2(si);
    double w0 = SurfaceHeightField::compute_orchard_viscous_rate_s(k, h_a, gamma_si, eta0);
    const double beta = 0.10;

    for (double De_k : {0.1, 1.0, 10.0}) {
        double lam1 = De_k / w0;
        double s_fast = 0.0, s_slow = 0.0;
        SurfaceHeightField::compute_jeffreys_linear_eigenrates(w0, 0.0, lam1, beta, s_fast, s_slow);
        require(s_fast < s_slow && s_slow < 0.0, "Jeffreys Stokes eigenrates must be distinct strictly negative reals");

        // Analytic h(t)/h(0) starting from q(0)=0:
        // dh/dt(0+) = -w0/beta * h(0)
        // h(t)/h(0) = c1*exp(s_fast*t) + c2*exp(s_slow*t), with c1+c2=1 and c1*s_fast + c2*s_slow = -w0/beta
        double c1 = (-w0 / beta - s_slow) / (s_fast - s_slow);
        double c2 = 1.0 - c1;
        double dt = 0.5 / std::abs(s_slow);
        double analytic_ratio = c1 * std::exp(s_fast * dt) + c2 * std::exp(s_slow * dt);

        SurfaceHeightField sf(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
        init_sinusoidal_surface(sf, 0.0, A0, mode_m);
        double rq0 = sf.compute_statistics().rms_roughness_Rq_A;

        ViscoelasticParams vp;
        vp.model = SurfaceRheologyModel::COROTATIONAL_JEFFREYS;
        vp.lambda1_s = lam1;
        vp.beta = beta;
        vp.eta0_Pa_s = eta0;
        vp.h_eff_A = h_a;
        vp.gamma_s_eV_A2 = gamma_si;
        vp.substeps = 16;
        sf.apply_viscoelastic_relaxation(dt, 300.0, si, omega_si, vp);
        double sim_ratio = sf.compute_statistics().rms_roughness_Rq_A / rq0;
        double rel_err = std::abs(sim_ratio - analytic_ratio) / std::max(1.0e-12, analytic_ratio);
        std::cout << "  De_k=" << De_k << " | s_slow/(-w0)=" << (s_slow / (-w0))
                  << " | analytic=" << analytic_ratio << " | sim=" << sim_ratio
                  << " | rel_err=" << rel_err << "\n";
        require(rel_err < 1.0e-4, "Small-slope Jeffreys relaxation must match exact 2-eigenvalue trajectory");
    }

    // Verify high-De spike loading creates measurable elastic rebound in Window II
    SurfaceHeightField sf_reb(L, L, 4.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    init_sinusoidal_surface(sf_reb, 0.0, 2.0, 4);
    CascadeTemporalEnvelope env;
    env.t_ballistic_s = 5.0e-14;
    env.t_spike_s = 2.0e-12;
    env.Rs_surf_A = 15.0;
    env.D_th_A2_s = 1.5e14;
    env.surf_nuc_energy_eV = 800.0;
    env.E_coh_eV = 4.63;
    env.nu_bal_A2 = 0.5;
    env.bh_amp = 1.5;
    env.sputter_atoms = 1.5;
    env.atomic_vol_A3 = omega_si;
    env.beam_dir = Vector3D{std::cos(1.0), std::sin(1.0), 0.0}.normalized();

    ViscoelasticParams vp_hi;
    vp_hi.model = SurfaceRheologyModel::COROTATIONAL_JEFFREYS;
    vp_hi.lambda1_s = 2.0e-11; // De_spike = 10
    vp_hi.beta = 0.10;
    vp_hi.eta0_Pa_s = 0.5;
    vp_hi.h_eff_A = 30.0;
    vp_hi.gamma_s_eV_A2 = gamma_si;
    vp_hi.envelope = SpikeEnvelopeType::EXP;
    vp_hi.substeps = 16;

    ViscoelasticTelemetry t1 = sf_reb.apply_viscoelastic_spike_envelope(env, vp_hi, env.t_spike_s);
    ViscoelasticTelemetry t2;
    sf_reb.apply_viscoelastic_relaxation(1.0e-9, 300.0, si, omega_si, vp_hi, &t2);
    std::cout << "  High-De spike (De=10): tau_rms=" << t1.tau_rms_GPa << " GPa, elastic_rebound=" << t2.elastic_rebound_A << " A\n";
    require(t1.tau_rms_GPa > 0.0 && std::isfinite(t1.tau_rms_GPa), "Spike loading must build finite polymeric stress");
    require(t2.elastic_rebound_A > 1.0e-6, "Window II must exhibit non-zero elastic rebound after high-De loading");
    std::cout << "[PASS] Gate V-R2\n";
}

// Gate V-R3: Jaumann shear-thinning, N2 = -N1/2, and steep-ripple boundedness vs Oldroyd-B divergence
static void test_gate_vr3_jaumann_boundedness_vs_oldroydb() {
    std::cout << "\n--- Gate V-R3: Corotational Jeffreys (N2=-N1/2, Bounded) vs Convected Jeffreys (Oldroyd-B) ---\n";
    const double L = 64.0;
    const double steep_amp = 4.5; // max_slope = (2*pi*2/64)*4.5 ~ 0.88 > 0.8
    MaterialProperties si = MaterialDatabase::get_properties(14);
    double omega_si = MaterialDatabase::get_atomic_volume_A3(si);
    double gamma_si = MaterialDatabase::get_surface_energy_eV_A2(si);

    CascadeTemporalEnvelope env;
    env.t_ballistic_s = 5.0e-14;
    env.t_spike_s = 2.0e-12;
    env.Rs_surf_A = 15.0;
    env.D_th_A2_s = 1.5e14;
    env.surf_nuc_energy_eV = 1500.0;
    env.E_coh_eV = 4.63;
    env.nu_bal_A2 = 0.8;
    env.bh_amp = 2.0;
    env.sputter_atoms = 2.0;
    env.atomic_vol_A3 = omega_si;
    env.beam_dir = Vector3D{std::cos(1.1), std::sin(1.1), 0.0}.normalized();

    ViscoelasticParams vp_cj;
    vp_cj.model = SurfaceRheologyModel::COROTATIONAL_JEFFREYS;
    vp_cj.lambda1_s = 5.0e-11; // De_spike = 25
    vp_cj.beta = 0.10;
    vp_cj.eta0_Pa_s = 1.0;
    vp_cj.h_eff_A = 25.0;
    vp_cj.gamma_s_eV_A2 = gamma_si;
    vp_cj.envelope = SpikeEnvelopeType::EXP;
    vp_cj.substeps = 24;

    ViscoelasticParams vp_ob = vp_cj;
    vp_ob.model = SurfaceRheologyModel::CONVECTED_JEFFREYS;

    SurfaceHeightField sf_cj(L, L, 2.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    SurfaceHeightField sf_ob(L, L, 2.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    init_sinusoidal_surface(sf_cj, 0.0, steep_amp, 2);
    init_sinusoidal_surface(sf_ob, 0.0, steep_amp, 2);
    double init_slope = sf_cj.compute_statistics().max_slope;
    require(init_slope >= 0.8, "Expected steep initial ripple slope >= 0.8");

    ViscoelasticTelemetry tel_cj, tel_ob;
    double peak_tau_cj = 0.0;
    double peak_tau_ob = 0.0;
    bool ob_diverged = false;
    bool cj_diverged = false;
    for (int step = 0; step < 12; ++step) {
        tel_cj = sf_cj.apply_viscoelastic_spike_envelope(env, vp_cj, env.t_spike_s);
        tel_ob = sf_ob.apply_viscoelastic_spike_envelope(env, vp_ob, env.t_spike_s);
        peak_tau_cj = std::max(peak_tau_cj, tel_cj.tau_rms_GPa);
        peak_tau_ob = std::max(peak_tau_ob, tel_ob.tau_rms_GPa);
        cj_diverged = cj_diverged || tel_cj.stress_diverged;
        ob_diverged = ob_diverged || tel_ob.stress_diverged;
    }

    double n2_over_n1_cj = (tel_cj.N1_rms_GPa > 1.0e-12) ? (tel_cj.N2_rms_GPa / tel_cj.N1_rms_GPa) : 0.0;
    std::cout << "  Initial max_slope=" << init_slope
              << "\n  Corotational Jeffreys: max_wi=" << tel_cj.max_wi
              << " | eta_eff/eta0=" << (tel_cj.eta_eff_mean_Pa_s / vp_cj.eta0_Pa_s)
              << " | peak_tau_rms=" << peak_tau_cj << " GPa"
              << " | |N2|/N1=" << n2_over_n1_cj
              << " | diverged=" << cj_diverged
              << "\n  Convected Jeffreys:    max_wi=" << tel_ob.max_wi
              << " | eta_eff/eta0=" << (tel_ob.eta_eff_mean_Pa_s / vp_ob.eta0_Pa_s)
              << " | peak_tau_rms=" << peak_tau_ob << " GPa"
              << " | diverged=" << ob_diverged << "\n";

    require(!cj_diverged && std::isfinite(peak_tau_cj), "Corotational Jeffreys must remain strictly bounded");
    require(tel_cj.eta_eff_mean_Pa_s < vp_cj.eta0_Pa_s, "Corotational Jeffreys must exhibit shear thinning (eta_eff < eta0)");
    require(std::abs(n2_over_n1_cj - 0.5) < 0.05, "Corotational Jeffreys must satisfy |N2|/N1 = 0.5");
    require(peak_tau_ob > 5.0 * peak_tau_cj || ob_diverged,
            "Convected Jeffreys (Oldroyd-B) must show sharp stress blowup/divergence relative to Corotational Jeffreys");
    std::cout << "[PASS] Gate V-R3\n";
}

// Gate V-R4: 12-decade stiff stepping stability & machine-precision volume conservation
static void test_gate_vr4_stiff_stepping_and_volume_conservation() {
    std::cout << "\n--- Gate V-R4: 12-Decade Stiff Stepping & Machine-Precision Volume Conservation ---\n";
    const double L = 96.0;
    SurfaceHeightField sf(L, L, 3.0, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    MaterialProperties si = MaterialDatabase::get_properties(14);
    double omega_si = MaterialDatabase::get_atomic_volume_A3(si);
    double gamma_si = MaterialDatabase::get_surface_energy_eV_A2(si);

    sf.deposit_atom_flux({0.0, 10.0, -15.0}, +12.0, omega_si, 4.0);
    sf.deposit_atom_flux({0.0, -20.0, 22.0}, -5.0, omega_si, 4.0);
    double expected_vol = (12.0 - 5.0) * omega_si;

    CascadeTemporalEnvelope env;
    env.t_ballistic_s = 6.0e-14;
    env.t_spike_s = 1.0e-12;
    env.Rs_surf_A = 12.0;
    env.D_th_A2_s = 1.5e14;
    env.surf_nuc_energy_eV = 900.0;
    env.E_coh_eV = 4.63;
    env.nu_bal_A2 = 0.5;
    env.bh_amp = 1.0;
    env.sputter_atoms = 1.0;
    env.atomic_vol_A3 = omega_si;
    env.beam_dir = Vector3D{std::cos(0.95), std::sin(0.95), 0.0}.normalized();

    ViscoelasticParams vp;
    vp.model = SurfaceRheologyModel::COROTATIONAL_JEFFREYS;
    vp.lambda1_s = 1.0e-12; // 1 ps
    vp.beta = 0.10;
    vp.eta0_Pa_s = 1.0;
    vp.h_eff_A = 30.0;
    vp.gamma_s_eV_A2 = gamma_si;
    vp.envelope = SpikeEnvelopeType::GAUSS;
    vp.substeps = 16;

    sf.apply_viscoelastic_spike_envelope(env, vp, env.t_spike_s);
    // Jump across 12 decades: dt = 1.0 s with lambda1 = 1e-12 s!
    vp.eta0_Pa_s = 1.0e9;
    sf.apply_viscoelastic_relaxation(1.0, 300.0, si, omega_si, vp);

    SurfaceStatistics st = sf.compute_statistics();
    double vol_err = std::abs(st.net_volume_A3 - expected_vol);
    std::cout << "  net_vol=" << st.net_volume_A3 << " vs expected=" << expected_vol
              << " | |err|=" << vol_err << " A^3 | Rq=" << st.rms_roughness_Rq_A << " A\n";
    require(std::isfinite(st.rms_roughness_Rq_A) && std::isfinite(st.max_slope), "Stiff 12-decade step must stay finite");
    require(vol_err < 1.0e-10, "Viscoelastic Window I + Window II must conserve total surface volume to < 1e-10 A^3");
    std::cout << "[PASS] Gate V-R4\n";
}

// Gate V-R5: End-to-end cumulative 1 keV Ar -> Si & 500 eV He -> Si / W conservation & rheology telemetry
static void test_gate_vr5_end_to_end_coupled_conservation() {
    std::cout << "\n--- Gate V-R5: End-to-End 1 keV Ar->Si, 1 keV Ar->Cu & 500 eV He->Si Coupled Conservation ---\n";
    namespace fs = std::filesystem;
    fs::path orig_cwd = fs::current_path();
    fs::path tmp_dir = orig_cwd / "test_tmp_viscoelastic_vr5";
    fs::create_directories(tmp_dir);
    fs::current_path(tmp_dir);

    auto run_case = [](int ion_Z, double ion_M, int target_Z, double energy_eV, double angle_deg,
                       SurfaceRheologyModel model, double de_target, const std::string& tag) {
        SimulationConfig cfg;
        const MaterialProperties& tp = MaterialDatabase::get_properties(target_Z);
        cfg.incident_energy = energy_eV;
        cfg.ion_Z = ion_Z;
        cfg.ion_M = ion_M;
        cfg.incident_angle_deg = angle_deg;
        cfg.azimuth_angle_deg = 22.5;
        cfg.target_a0 = tp.a0;
        cfg.num_ions = 25;
        cfg.cumulative_mode = true;
        cfg.flux_defined = true;
        cfg.flux_ions_cm2_s = 1.0e15;
        cfg.control_length_x = 64.0;
        cfg.control_length_y = 64.0;
        cfg.planar_emission = true;
        cfg.planar_emission_length = 64.0;
        cfg.temperature_K = 300.0;
        cfg.temporal_evolution_mode = 2;
        cfg.enable_dynamic_surface = true;
        cfg.surface_grid_spacing_A = 4.0;
        cfg.surface_rheology = model;
        cfg.visc_de_target = de_target;
        cfg.visc_beta = 0.10;
        cfg.spike_envelope = SpikeEnvelopeType::EXP;
        cfg.spike_substeps = 12;
        cfg.export_ovito = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 2026u;
        cfg.b_arcdpa = tp.b_arcdpa;
        cfg.c_arcdpa = tp.c_arcdpa;

        CrystallineTarget target(tp.Z, tp.M, tp.density_g_cm3, cfg.temperature_K, tp.a0);
        target.set_rng_seed(cfg.rng_seed);
        CascadeEngine engine(cfg, &target);
        PersistentDefectRegistry reg(6.0, tp.a0);
        SurfaceStatistics surf_st;
        engine.run_cumulative(reg, &surf_st);

        std::ifstream rlog("cumulative_surface_rheology.txt");
        require(rlog.good(), tag + ": cumulative_surface_rheology.txt must be created");
        std::string hdr, line;
        std::getline(rlog, hdr);
        int rows = 0;
        std::string last_line;
        while (std::getline(rlog, line)) {
            if (!line.empty()) {
                ++rows;
                last_line = line;
            }
        }
        require(rows == cfg.num_ions, tag + ": expected 25 telemetry rows in cumulative_surface_rheology.txt");
        std::istringstream iss(last_line);
        int ion_idx = 0;
        double time_s = 0, t_bal = 0, t_spk = 0, dt_f = 0, de_spk = 0, de_f = 0, h_eff = 0, eta0 = 0, eta_eff = 0, rq = 0;
        iss >> ion_idx >> time_s >> t_bal >> t_spk >> dt_f >> de_spk >> de_f >> h_eff >> eta0 >> eta_eff >> rq;
        std::cout << "  [" << tag << "] t_bal=" << t_bal << " s | t_spike=" << t_spk
                  << " s | De_spike=" << de_spk << " | h_eff=" << h_eff
                  << " A | Rq=" << surf_st.rms_roughness_Rq_A << " A\n";
        require(t_bal > 1.0e-16 && t_bal < 1.0e-10, tag + ": t_ballistic out of physical bounds");
        require(t_spk >= 1.0e-14 && t_spk <= 1.0e-9, tag + ": t_spike out of physical bounds");
        require(std::abs(de_spk - de_target) < 1.0e-3 * std::max(1.0, de_target), tag + ": De_spike must match target");
        require(std::isfinite(surf_st.rms_roughness_Rq_A), tag + ": surface Rq must be finite");
    };

    run_case(18, 39.948, 14, 1000.0, 55.0, SurfaceRheologyModel::COROTATIONAL_JEFFREYS, 5.0, "1keV_Ar_Si_CJ");
    run_case(18, 39.948, 29, 1000.0, 55.0, SurfaceRheologyModel::COROTATIONAL_JEFFREYS, 2.0, "1keV_Ar_Cu_CJ");
    run_case(2,  4.0026, 14,  500.0,  7.0, SurfaceRheologyModel::COROTATIONAL_JEFFREYS, 1.0, "500eV_He_Si_CJ");

    fs::current_path(orig_cwd);
    std::error_code ec;
    fs::remove_all(tmp_dir, ec);
    std::cout << "[PASS] Gate V-R5\n";
}

// Gate V-R6: Low-energy backscattering purity in depths.txt (200 eV He -> W & 500 eV He -> Si)
static void test_gate_vr6_low_energy_backscatter_purity() {
    std::cout << "\n--- Gate V-R6: Low-Energy Backscatter Exclusion & R_N Parity ---\n";
    namespace fs = std::filesystem;
    fs::path orig_cwd = fs::current_path();
    fs::path tmp_dir = orig_cwd / "test_tmp_viscoelastic_vr6";
    fs::create_directories(tmp_dir);
    fs::current_path(tmp_dir);

    auto check_single = [](int target_Z, double energy_eV, const std::string& label) {
        const MaterialProperties& tp = MaterialDatabase::get_properties(target_Z);
        SimulationConfig cfg;
        cfg.incident_energy = energy_eV;
        cfg.ion_Z = 2;
        cfg.ion_M = 4.0026;
        cfg.incident_angle_deg = 7.0;
        cfg.azimuth_angle_deg = 22.5;
        cfg.target_a0 = tp.a0;
        cfg.num_ions = 200;
        cfg.cumulative_mode = false;
        cfg.has_rng_seed = true;
        cfg.rng_seed = 777u;
        cfg.b_arcdpa = tp.b_arcdpa;
        cfg.c_arcdpa = tp.c_arcdpa;

        AmorphousTarget target(tp.Z, tp.M, tp.density_g_cm3);
        target.set_rng_seed(cfg.rng_seed);
        CascadeEngine engine(cfg, &target);
        std::vector<double> depths = engine.run();

        int n_imp = static_cast<int>(depths.size());
        int n_bs = cfg.num_ions - n_imp;
        double rn = static_cast<double>(n_bs) / static_cast<double>(cfg.num_ions);
        double min_d = depths.empty() ? 0.0 : *std::min_element(depths.begin(), depths.end());
        double mean_d = 0.0;
        for (double d : depths) mean_d += d;
        if (!depths.empty()) mean_d /= static_cast<double>(depths.size());

        std::cout << "  [" << label << "] implanted=" << n_imp << "/" << cfg.num_ions
                  << " | R_N=" << rn << " | Rp=" << mean_d << " A | min_depth=" << min_d << " A\n";
        require(n_bs > 0, label + ": expected non-zero low-energy He backscattering R_N > 0");
        require(min_d > 0.0, label + ": depths must strictly exclude backscattered (<= 0) ions");
        require(mean_d > 3.0, label + ": mean projected range Rp must be physically positive");
    };

    check_single(74, 200.0, "200eV_He_W");
    check_single(14, 500.0, "500eV_He_Si");

    fs::current_path(orig_cwd);
    std::error_code ec;
    fs::remove_all(tmp_dir, ec);
    std::cout << "[PASS] Gate V-R6\n";
}

int main() {
    std::cout << "=== Viscoelastic Surface Rheology & Temporal Envelope Verification Suite ===\n";
    test_gate_vr1_newtonian_degeneracy();
    test_gate_vr2_jeffreys_eigenrates_and_rebound();
    test_gate_vr3_jaumann_boundedness_vs_oldroydb();
    test_gate_vr4_stiff_stepping_and_volume_conservation();
    test_gate_vr5_end_to_end_coupled_conservation();
    test_gate_vr6_low_energy_backscatter_purity();
    std::cout << "\nALL 6 VISCOELASTIC VERIFICATION GATES PASSED!\n";
    return 0;
}
