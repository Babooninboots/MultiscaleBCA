#include "core/SimulationConfig.hpp"
#include "target/AmorphousTarget.hpp"
#include "target/CrystallineTarget.hpp"
#include "target/PolycrystallineTarget.hpp"
#include "engine/CascadeEngine.hpp"
#include <iostream>
#include <fstream>
#include <numeric>
#include <cmath>
#include <cstdlib>
#include <string>

int main(int argc, char* argv[]) {
    SimulationConfig config;
    
    config.incident_energy = 10000.0;
    int mode = 1;
    config.incident_angle_deg = 0.0;
    config.num_ions = 100;
    config.record_trajectories = false;
    config.max_trajectories = 5;
    config.temperature_K = 300.0;
    
    int target_Z = 26;
    double target_M = 55.845;
    double target_rho = 7.874;
    config.target_a0 = 2.866;

    bool user_overrode_max_traj = false;
    bool has_target_z_kw = false;
    bool has_target_m = false;
    bool has_target_rho = false;
    bool has_target_a0 = false;

    // Check for help flag
    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        if (arg == "--help" || arg == "-h") {
            std::cout << "BCA Simulator Usage:\n"
                      << "  bca_simulator [energy_keV] [mode: 0=amorphous, 1=crystalline] [angle_deg] [num_ions] ...\n"
                      << "  bca_simulator [keyword flags...]\n\n"
                      << "Beam, Target & Geometry Keyword Flags:\n"
                      << "  --energy-kev <val>        Incident energy strictly in keV\n"
                      << "  --energy <val>            Incident energy (<1000 treated as keV, >=1000 treated as eV)\n"
                      << "  --mode <0|1|amorph|cryst> Target lattice mode (0=amorphous, 1=crystalline)\n"
                      << "  --angle <deg>             Incident polar angle relative to surface normal (default: 0.0)\n"
                      << "  --azimuth <deg>           Incident azimuthal angle (default: 0.0)\n"
                      << "  --temp <K>                Target temperature in Kelvin (default: 300.0)\n"
                      << "  --ions <N> / --num-ions   Incident ion count (sets user_overrode_num_ions=true)\n"
                      << "  --record-traj / --no-record-traj  Enable/disable trajectories.txt export\n"
                      << "  --max-traj <N>            Maximum cascades recorded to trajectories.txt\n"
                      << "  --target-z <Z>            Target atomic number (auto-fills M/rho/a0 if omitted)\n"
                      << "  --target-m <amu>          Target atomic mass (amu)\n"
                      << "  --target-rho <g/cm^3>     Target mass density (g/cm^3)\n"
                      << "  --target-a0 <A>           Target lattice constant (Angstroms)\n"
                      << "  --planar-emission / --point-emission  Select planar or point source emission\n"
                      << "  --hkl <h,k,l>             Surface normal Miller indices (e.g. 1,0,0)\n"
                      << "  --planar-length <A>       Planar emission window side length (Angstroms)\n"
                      << "  --point-origin <x,y,z>    Point source origin coordinates (Angstroms)\n"
                      << "  --ed-min <eV>             Minimum displacement threshold override (<0 = DB default)\n"
                      << "  --b-arc <val> / --c-arc   Arc-dpa model parameters (b, c)\n"
                      << "  --elec-stop <0|1> / --no-elec-stop  Toggle electronic stopping\n"
                      << "  --overlap-scalar <val>    Inter-subdomain voxel overlap scalar (default: 0.25)\n"
                      << "  --intra-scalar <val>      Intra-subdomain normalized overlap scalar beta_intra (default: 18.0)\n"
                      << "  --intra-loop-eta <val>    Bisecting-plane giant loop sweep fraction eta_loop (default: 0.25)\n"
                      << "  --intra-gate-power <val>  Supercritical mu-gate exponent p in ((E_sub-mu)/E_sub)^p (default: 2.50)\n"
                      << "  --kv <val> / --b-scaler   Core volume scaler kv and shockwave width scaler b\n"
                      << "  --inter-overlap <0|1> / --intra-overlap <0|1>  Subdomain overlap toggles\n\n"
                      << "Cumulative, Open-Surface & Morphology Keyword Flags:\n"
                      << "  --cumulative              Enable high-dose cumulative cascade overlap mode\n"
                      << "  --flux <val>              Set ion flux (ions/cm^2/s), activating lateral PBC\n"
                      << "  --delta-t <val>           Set explicit inter-cascade time interval (s)\n"
                      << "  --dose-rate <val>         Set dose rate (dpa/s), activating lateral PBC\n"
                      << "  --fluence <val>           Total target fluence (ions/cm^2) for ion count or box scaling\n"
                      << "  --control-box <Ly,Lz>     Override lateral box footprint in Angstroms (sets --box-ly/--box-lz)\n"
                      << "  --box-ly <val> / --box-lz Set individual lateral box extents (legacy alias: --box-lx)\n"
                      << "  --tally-mode <mode>       Post-tally mode: planar, hemisphere, cylindrical\n"
                      << "  --tally-bin <val>         Spatial tally bin size (Angstroms)\n"
                      << "  --evol-mode <0|1|2>       Temporal evolution (0=frozen, 1=SIA sweep, 2=coupled diff.)\n"
                      << "  --r-glide <val>           Ballistic crowdion glide distance (A, e.g. 6.05 Fe, 15.05 W)\n"
                      << "  --auto-r-glide            Auto-load MaterialDatabase delta_R_glide_default if --r-glide/--ki omitted\n"
                      << "  --ki <val>                Auxiliary crowdion shell scaler (dimensionless)\n"
                      << "  --vloop-111-ratio <val>   In-cascade <111> vacancy loop ratio (<0 = DB auto)\n"
                      << "  --vloop-beta0 <val> / --vloop-min-size <N>  BCC vacancy collapse parameters\n"
                      << "  --sfe <val>               Custom {111}/I1 stacking fault energy (mJ/m^2, FCC/HCP targets)\n"
                      << "  --rho-fp <val>            Custom Frenkel pair resistivity (uOhm*cm/at%, <0 = DB auto)\n"
                      << "  --fcc-vloop-beta0 <val> / --fcc-vloop-min-size <N>  FCC collapse parameters\n"
                      << "  --hcp-vloop-beta0 <val> / --hcp-vloop-min-size <N> / --hcp-vloop-c-ratio <val>  HCP collapse parameters\n"
                      << "  --no-sputter-vacancies    Disable near-surface vacancy injection from sputtering\n"
                      << "  --no-surface-sink         Disable x=0 1D loop image escape and 3D diffusion sink\n"
                      << "  --no-ballistic-surface-escape  Disable shallow acoustic-shell escape at x<0\n"
                      << "  --no-implanted-tracking   Disable isolated primary implanted/backscattered ledger\n"
                      << "  --surface-image-a0 <val>  Free-surface image-force capture baseline in a0 (default: 3.0)\n"
                      << "  --dynamic-surface / --no-dynamic-surface  Enable/disable 2D dynamic surface height field h(v,w,t)\n"
                      << "  --surface-grid <A>        Target lateral cell size for 2D surface height field (default: 5.0)\n"
                      << "  --surface-sigma <A>       Gaussian deposition kernel width for surface fluxes (default: 4.0)\n"
                      << "  --surface-qs-ratio <val>  Surface self-diffusion ratio Q_s / E_coh for Mullins smoothing (default: 0.38)\n"
                      << "  --surface-qs-ev <eV>      Explicit override for surface self-diffusion activation Q_s (eV)\n"
                      << "  --surface-ballistic-smooth <A^2>  Per-cascade Carter-Vishnyakov ballistic smoothing (default: 0.5)\n"
                      << "  --surface-funnel-radius <a0>  Athermal downhill funneling radius for arriving adatoms (default: 1.5)\n"
                      << "  --surface-funnel-strength <val>  Downhill funneling height-bias weight (default: 1.25)\n"
                      << "  --surface-gb-groove <val>   Mullins GB thermal grooving dihedral tangent slope (default: 0.16; 0=off)\n"
                      << "  --surface-diff-sputter <val> Polycrystal grain-orientation U_s modulation amp (default: 0.18; 0=off)\n"
                      << "  --surface-bh-amp <val>      Oblique Bradley-Harper curvature instability multiplier (default: 1.0; 0=off)\n"
                      << "  --surface-es-barrier <eV>   Ehrlich-Schwoebel step barrier E_ES in eV (<0 = 0.04*E_coh; 0=off)\n"
                      << "  --surface-es-strength <val> Ehrlich-Schwoebel mounding destabilization strength (default: 0.06; 0=off)\n"
                      << "  --surface-es-slope-sat <val> Ehrlich-Schwoebel conserved saturation slope s_0 (default: 0.65)\n"
                      << "  --surface-rheology <mode>   Surface rheology: newtonian | corotational_jeffreys | convected_jeffreys\n"
                      << "  --visc-lambda1 <s>          Viscoelastic relaxation time lambda_1 in seconds (default: 0)\n"
                      << "  --visc-beta <val>           Jeffreys retardation ratio beta = lambda_2 / lambda_1 in (0,1) (default: 0.10)\n"
                      << "  --visc-de-target <De>       Target Deborah number De = lambda_1 / t_spike override (<0 = use lambda1)\n"
                      << "  --visc-eta0 <Pa*s>          Zero-shear viscoelastic film viscosity override (<0 = auto)\n"
                      << "  --visc-film-thickness <A>   Viscoelastic film thickness h_eff override in A (<0 = auto h_a / R_s)\n"
                      << "  --spike-dth <cm^2/s>        Thermal-spike diffusivity D_th override (<0 = DB auto)\n"
                      << "  --spike-envelope <shape>    Temporal loading envelope: exp | gauss | step (default: exp)\n"
                      << "  --spike-substeps <N>        Temporal substeps per spike & rebound window (default: 16)\n"
                      << "  --visc-amorph-only          Gate Window I/II viscoelasticity on AmorphizationField != nullptr\n"
                      << "  --he-self-trapping / --no-he-self-trapping  Toggle metallic interstitial He self-trapping & TM\n"
                      << "  --he-tm-bulk <N>          Override bulk He trap-mutation size threshold (default: DB auto)\n"
                      << "  --he-gb-seg-ev <eV>       Override HAGB He segregation energy (default: DB auto)\n"
                      << "  --he-gb-dihedral-ratio <val> Override gamma_GB / gamma_s ratio (default: DB auto; supports <0)\n"
                      << "  --he-aniso-lp / --no-he-aniso-lp  Toggle anisotropic crystallographic loop punching\n"
                      << "  --post-anneal-temp <K> / --post-anneal-end-temp <K>  Post-anneal start & end temp (K)\n"
                      << "  --post-anneal-time <s> / --post-anneal-ramp <K/s>  Anneal duration & TDS ramp rate\n"
                      << "  --post-anneal-isochronal / --no-post-anneal-isochronal / --post-anneal-steps <N>\n\n"
                      << "Polycrystalline & Export Keyword Flags (Phases 0 - 4B):\n"
                      << "  --poly-seed <file> / --poly-euler <file>  Laguerre-Voronoi seed & Euler files\n"
                      << "  --poly-scale <val>        Homothetic scale factor lambda (<0 scales width to |val| A)\n"
                      << "  --grain-size <val>        Target mean grain size d_g in Angstroms\n"
                      << "  --poly-tile-x <K> / --poly-tile-shuffle  +X depth tiling count & layer shuffle\n"
                      << "  --auto-box-cap / --no-auto-box-cap  Toggle energy-dependent lateral box cap\n"
                      << "  --box-cap-tol <val>       Relative tolerance for snapping capped box (default: 0.10)\n"
                      << "  --gb-thickness <A> / --gb-voxel <A> / --gb-sat <atoms/A^2>  GB interface params\n"
                      << "  --gb-rebake <K> / --gb-rebake-disp <a0>  Phase 4B rebake ceiling & disp trigger\n"
                      << "  --gb-s-hagb / --gb-s-sigma3 / --gb-s-sigma11 / --gb-csl-prob / --gb-eta15 / --gb-efp-ratio / --gb-barrier\n"
                      << "  --export-ovito / --no-export-ovito  Toggle OVITO & evolved poly exports\n"
                      << "  --export-subdomains       Export cumulative_subdomains.txt & cumulative_damage_depth.txt\n"
                      << "  --seed <N>                Explicit RNG seed for independent stochastic sampling\n"
                      << "  --evo-interval <N>        Snapshot export interval in ions (0 = final only)\n"
                      << "  --log-interval <K|auto>   Dose/rheology log interval in ions (default: 1; auto: max(1,N/2000) for N>10000)\n";
            return 0;
        }
    }

    // Collect positional arguments up until first non-numeric keyword flag
    std::vector<std::string> pos_args;
    for (int i = 1; i < argc; ++i) {
        if (argv[i][0] == '-') {
            if (std::isdigit(argv[i][1]) || (argv[i][1] == '.' && std::isdigit(argv[i][2]))) {
                pos_args.push_back(argv[i]);
            } else {
                break; // Encountered a keyword flag
            }
        } else {
            pos_args.push_back(argv[i]);
        }
    }

    if (!pos_args.empty()) {
        if (pos_args.size() > 0) config.incident_energy = std::stod(pos_args[0]) * 1000.0;
        if (pos_args.size() > 1) mode = std::stoi(pos_args[1]);
        if (pos_args.size() > 2) config.incident_angle_deg = std::stod(pos_args[2]);
        if (pos_args.size() > 3) {
            config.num_ions = std::stoi(pos_args[3]);
            config.user_overrode_num_ions = true;
        }
        if (pos_args.size() > 4) {
            config.record_trajectories = (std::stoi(pos_args[4]) != 0);
            if (config.record_trajectories) config.max_trajectories = config.num_ions;
        }
        if (pos_args.size() > 5) target_Z = std::stoi(pos_args[5]);
        if (pos_args.size() > 6) { target_M = std::stod(pos_args[6]); has_target_m = true; }
        if (pos_args.size() > 7) { target_rho = std::stod(pos_args[7]); has_target_rho = true; }
        if (pos_args.size() > 8) { config.target_a0 = std::stod(pos_args[8]); has_target_a0 = true; }
        
        if (pos_args.size() > 9) config.planar_emission = (std::stoi(pos_args[9]) != 0);
        if (pos_args.size() > 10) config.surface_h = std::stoi(pos_args[10]);
        if (pos_args.size() > 11) config.surface_k = std::stoi(pos_args[11]);
        if (pos_args.size() > 12) config.surface_l = std::stoi(pos_args[12]);
        
        if (pos_args.size() > 13) config.azimuth_angle_deg = std::stod(pos_args[13]);
        if (pos_args.size() > 14) config.planar_emission_length = std::stod(pos_args[14]);
        
        if (pos_args.size() > 15) config.point_emission_x = std::stod(pos_args[15]);
        if (pos_args.size() > 16) config.point_emission_y = std::stod(pos_args[16]);
        if (pos_args.size() > 17) config.point_emission_z = std::stod(pos_args[17]);
        
        if (pos_args.size() > 18) config.custom_ed_min = std::stod(pos_args[18]);
        
        if (pos_args.size() > 19) config.b_arcdpa = std::stod(pos_args[19]);
        if (pos_args.size() > 20) config.c_arcdpa = std::stod(pos_args[20]);
        
        if (pos_args.size() > 21) config.enable_electronic_stopping = (std::stoi(pos_args[21]) != 0);
        if (pos_args.size() > 22) config.overlap_defect_scalar = std::stod(pos_args[22]);
        if (pos_args.size() > 23) config.kv = std::stod(pos_args[23]);
        if (pos_args.size() > 24) config.ki = std::stod(pos_args[24]);
        if (pos_args.size() > 25) config.b = std::stod(pos_args[25]);
        if (pos_args.size() > 26) config.enable_inter_subdomain_overlap = (std::stoi(pos_args[26]) != 0);
        if (pos_args.size() > 27) config.enable_intra_subdomain_overlap = (std::stoi(pos_args[27]) != 0);
    }

    // Support keyword flags for cumulative and advanced simulation modes
    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        if (arg == "--cumulative") {
            config.cumulative_mode = true;
        } else if (arg == "--flux" && a + 1 < argc) {
            config.flux_defined = true;
            config.flux_ions_cm2_s = std::stod(argv[++a]);
        } else if (arg == "--dose-rate" && a + 1 < argc) {
            config.flux_defined = true;
            config.dose_rate_dpa_s = std::stod(argv[++a]);
        } else if (arg == "--delta-t" && a + 1 < argc) {
            config.explicit_delta_t = true;
            config.delta_t_event_s = std::stod(argv[++a]);
        } else if (arg == "--temp" && a + 1 < argc) {
            config.temperature_K = std::stod(argv[++a]);
        } else if ((arg == "--ions" || arg == "--num-ions") && a + 1 < argc) {
            config.num_ions = std::stoi(argv[++a]);
            config.user_overrode_num_ions = true;
        } else if (arg == "--fluence" && a + 1 < argc) {
            config.fluence_defined = true;
            config.fluence_ions_cm2 = std::stod(argv[++a]);
        } else if (arg == "--energy" && a + 1 < argc) {
            double val = std::stod(argv[++a]);
            config.incident_energy = (val < 1000.0) ? (val * 1000.0) : val;
        } else if (arg == "--tally-mode" && a + 1 < argc) {
            config.tally_mode = argv[++a];
        } else if (arg == "--tally-bin" && a + 1 < argc) {
            config.tally_bin_size = std::stod(argv[++a]);
        } else if (arg == "--control-box" && a + 1 < argc) {
            config.user_overrode_box = true;
            std::string box_str = argv[++a];
            size_t comma = box_str.find(',');
            if (comma != std::string::npos) {
                config.control_length_x = std::stod(box_str.substr(0, comma));
                config.control_length_y = std::stod(box_str.substr(comma + 1));
            } else {
                config.control_length_x = std::stod(box_str);
                config.control_length_y = config.control_length_x;
            }
        } else if (arg == "--box-lz" && a + 1 < argc) {
            config.user_overrode_box = true;
            config.control_length_y = std::stod(argv[++a]);
        } else if (arg == "--box-lx" && a + 1 < argc) {
            config.user_overrode_box = true;
            config.control_length_x = std::stod(argv[++a]);
        } else if (arg == "--box-ly" && a + 1 < argc) {
            config.user_overrode_box = true;
            bool has_box_lx = false;
            for (int j = 1; j < argc; ++j) {
                if (std::string(argv[j]) == "--box-lx") {
                    has_box_lx = true;
                    break;
                }
            }
            if (has_box_lx) {
                config.control_length_y = std::stod(argv[++a]);
            } else {
                config.control_length_x = std::stod(argv[++a]);
            }
        } else if (arg == "--evol-mode" && a + 1 < argc) {
            config.temporal_evolution_mode = std::stoi(argv[++a]);
        } else if ((arg == "--r-glide" || arg == "--delta-r-glide") && a + 1 < argc) {
            config.delta_R_glide = std::stod(argv[++a]);
            config.delta_R_glide_set = true;
        } else if (arg == "--ki" && a + 1 < argc) {
            config.ki = std::stod(argv[++a]);
        } else if ((arg == "--vloop-111-ratio" || arg == "--in-cascade-111-vloop-ratio") && a + 1 < argc) {
            config.vloop_111_ratio = std::stod(argv[++a]);
        } else if (arg == "--vloop-beta0" && a + 1 < argc) {
            config.vloop_in_cascade_beta0 = std::stod(argv[++a]);
        } else if (arg == "--vloop-min-size" && a + 1 < argc) {
            config.vloop_min_size = std::stoi(argv[++a]);
        } else if (arg == "--sfe" && a + 1 < argc) {
            config.custom_sfe_mJ_m2 = std::stod(argv[++a]);
        } else if (arg == "--rho-fp" && a + 1 < argc) {
            config.custom_rho_fp = std::stod(argv[++a]);
        } else if (arg == "--fcc-vloop-beta0" && a + 1 < argc) {
            config.fcc_in_cascade_beta0 = std::stod(argv[++a]);
        } else if (arg == "--fcc-vloop-min-size" && a + 1 < argc) {
            config.fcc_vloop_min_size = std::stoi(argv[++a]);
        } else if (arg == "--hcp-vloop-beta0" && a + 1 < argc) {
            config.hcp_in_cascade_beta0 = std::stod(argv[++a]);
        } else if (arg == "--hcp-vloop-min-size" && a + 1 < argc) {
            config.hcp_vloop_min_size = std::stoi(argv[++a]);
        } else if (arg == "--hcp-vloop-c-ratio" && a + 1 < argc) {
            config.hcp_vloop_c_ratio = std::stod(argv[++a]);
        } else if (arg == "--poly-seed" && a + 1 < argc) {
            config.poly_seed_file = argv[++a];
            config.enable_polycrystal = true;
        } else if (arg == "--poly-euler" && a + 1 < argc) {
            config.poly_euler_file = argv[++a];
            config.enable_polycrystal = true;
        } else if (arg == "--poly-scale" && a + 1 < argc) {
            config.poly_scale_factor = std::stod(argv[++a]);
        } else if (arg == "--poly-tile-x" && a + 1 < argc) {
            config.poly_tile_x = std::max(1, std::stoi(argv[++a]));
        } else if (arg == "--poly-tile-shuffle") {
            config.poly_tile_shuffle = true;
        } else if (arg == "--grain-size" && a + 1 < argc) {
            config.target_grain_size_A = std::stod(argv[++a]);
        } else if (arg == "--auto-box-cap") {
            config.auto_box_cap = true;
        } else if (arg == "--no-auto-box-cap") {
            config.auto_box_cap = false;
        } else if ((arg == "--box-cap-tol" || arg == "--box-snap-tol") && a + 1 < argc) {
            config.box_cap_snap_tol = std::stod(argv[++a]);
        } else if (arg == "--gb-thickness" && a + 1 < argc) {
            config.gb_thickness_A = std::stod(argv[++a]);
        } else if (arg == "--gb-voxel" && a + 1 < argc) {
            config.gb_voxel_size_A = std::stod(argv[++a]);
        } else if (arg == "--gb-sat" && a + 1 < argc) {
            config.gb_sat_density_A2 = std::stod(argv[++a]);
        } else if (arg == "--gb-rebake" && a + 1 < argc) {
            config.gb_rebake_interval = std::stoi(argv[++a]);
        } else if (arg == "--gb-rebake-disp" && a + 1 < argc) {
            config.gb_rebake_disp_a0 = std::stod(argv[++a]);
        } else if (arg == "--export-ovito") {
            config.export_ovito = true;
        } else if (arg == "--no-export-ovito") {
            config.export_ovito = false;
        } else if (arg == "--export-subdomains") {
            config.export_subdomains = true;
        } else if (arg == "--no-export-subdomains") {
            config.export_subdomains = false;
        } else if (arg == "--seed" && a + 1 < argc) {
            config.rng_seed = static_cast<uint32_t>(std::stoul(argv[++a]));
            config.has_rng_seed = true;
        } else if ((arg == "--evo-interval" || arg == "--dump-evo-interval") && a + 1 < argc) {
            config.dump_evo_interval = std::stoi(argv[++a]);
        } else if (arg == "--log-interval" && a + 1 < argc) {
            std::string li_str = argv[++a];
            if (li_str == "auto" || li_str == "0") {
                config.log_interval = 0;
            } else {
                config.log_interval = std::max(1, std::stoi(li_str));
            }
        } else if (arg == "--gb-s-hagb" && a + 1 < argc) {
            config.gb_s_hagb_nm2 = std::stod(argv[++a]);
        } else if (arg == "--gb-s-sigma3" && a + 1 < argc) {
            config.gb_s_sigma3_nm2 = std::stod(argv[++a]);
        } else if (arg == "--gb-s-sigma11" && a + 1 < argc) {
            config.gb_s_sigma11_nm2 = std::stod(argv[++a]);
        } else if (arg == "--gb-csl-prob" && a + 1 < argc) {
            config.gb_csl_prob = std::stod(argv[++a]);
        } else if (arg == "--gb-eta15" && a + 1 < argc) {
            config.gb_lagb_eta15 = std::stod(argv[++a]);
        } else if (arg == "--gb-efp-ratio" && a + 1 < argc) {
            config.gb_efp_ratio = std::stod(argv[++a]);
        } else if (arg == "--gb-barrier" && a + 1 < argc) {
            config.gb_barrier_delta0 = std::stod(argv[++a]);
        } else if (arg == "--no-sputter-vacancies") {
            config.enable_sputter_vacancies = false;
        } else if (arg == "--no-surface-sink") {
            config.enable_surface_sink = false;
        } else if (arg == "--no-ballistic-surface-escape") {
            config.enable_ballistic_surface_escape = false;
        } else if (arg == "--no-implanted-tracking") {
            config.track_implanted_ions = false;
        } else if (arg == "--surface-image-a0" && a + 1 < argc) {
            config.surface_image_capture_a0 = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--dynamic-surface") {
            config.enable_dynamic_surface = true;
        } else if (arg == "--no-dynamic-surface") {
            config.enable_dynamic_surface = false;
        } else if (arg == "--surface-grid" && a + 1 < argc) {
            config.surface_grid_spacing_A = std::max(1.0, std::stod(argv[++a]));
        } else if (arg == "--surface-sigma" && a + 1 < argc) {
            config.surface_splat_sigma_A = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-qs-ratio" && a + 1 < argc) {
            config.surface_diff_q_ratio = std::max(0.10, std::stod(argv[++a]));
        } else if (arg == "--surface-qs-ev" && a + 1 < argc) {
            config.surface_diff_q_eV = std::stod(argv[++a]);
        } else if (arg == "--surface-ballistic-smooth" && a + 1 < argc) {
            config.surface_ballistic_smooth_A2 = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-funnel-radius" && a + 1 < argc) {
            config.surface_funnel_radius_a0 = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-funnel-strength" && a + 1 < argc) {
            config.surface_funnel_strength = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-gb-groove" && a + 1 < argc) {
            config.surface_gb_groove_slope = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-diff-sputter" && a + 1 < argc) {
            config.surface_diff_sputter_amp = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-bh-amp" && a + 1 < argc) {
            config.surface_bh_amp = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-es-barrier" && a + 1 < argc) {
            config.surface_es_barrier_eV = std::stod(argv[++a]);
        } else if (arg == "--surface-es-strength" && a + 1 < argc) {
            config.surface_es_strength = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--surface-es-slope-sat" && a + 1 < argc) {
            config.surface_es_slope_sat = std::max(0.05, std::stod(argv[++a]));
        } else if (arg == "--surface-rheology" && a + 1 < argc) {
            std::string r_str = argv[++a];
            if (r_str == "corotational_jeffreys" || r_str == "corotational" || r_str == "cj") {
                config.surface_rheology = SurfaceRheologyModel::COROTATIONAL_JEFFREYS;
            } else if (r_str == "convected_jeffreys" || r_str == "oldroyd_b" || r_str == "oldroyd-b" || r_str == "convected") {
                config.surface_rheology = SurfaceRheologyModel::CONVECTED_JEFFREYS;
            } else {
                config.surface_rheology = SurfaceRheologyModel::NEWTONIAN_ORCHARD;
            }
        } else if (arg == "--visc-lambda1" && a + 1 < argc) {
            config.visc_lambda1_s = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--visc-beta" && a + 1 < argc) {
            config.visc_beta = std::clamp(std::stod(argv[++a]), 1.0e-3, 0.999);
        } else if (arg == "--visc-de-target" && a + 1 < argc) {
            config.visc_de_target = std::stod(argv[++a]);
        } else if (arg == "--visc-eta0" && a + 1 < argc) {
            config.visc_eta0_Pa_s = std::stod(argv[++a]);
        } else if (arg == "--visc-film-thickness" && a + 1 < argc) {
            config.visc_film_thickness_A = std::stod(argv[++a]);
        } else if (arg == "--visc-amorph-only") {
            config.visc_amorph_only = true;
        } else if (arg == "--no-visc-amorph-only") {
            config.visc_amorph_only = false;
        } else if (arg == "--spike-dth" && a + 1 < argc) {
            config.spike_dth_cm2_s = std::stod(argv[++a]);
        } else if (arg == "--spike-envelope" && a + 1 < argc) {
            std::string e_str = argv[++a];
            if (e_str == "gauss" || e_str == "gaussian") {
                config.spike_envelope = SpikeEnvelopeType::GAUSS;
            } else if (e_str == "step" || e_str == "box") {
                config.spike_envelope = SpikeEnvelopeType::STEP;
            } else {
                config.spike_envelope = SpikeEnvelopeType::EXP;
            }
        } else if (arg == "--spike-substeps" && a + 1 < argc) {
            config.spike_substeps = std::clamp(std::stoi(argv[++a]), 1, 128);
        } else if (arg == "--log-interval" && a + 1 < argc) {
            config.log_interval = std::max(0, std::stoi(argv[++a]));
        } else if (arg == "--energy-kev" && a + 1 < argc) {
            config.incident_energy = std::stod(argv[++a]) * 1000.0;
        } else if (arg == "--mode" && a + 1 < argc) {
            std::string m_str = argv[++a];
            if (m_str == "0" || m_str == "amorphous" || m_str == "amorph") mode = 0;
            else mode = 1;
        } else if (arg == "--angle" && a + 1 < argc) {
            config.incident_angle_deg = std::stod(argv[++a]);
        } else if (arg == "--azimuth" && a + 1 < argc) {
            config.azimuth_angle_deg = std::stod(argv[++a]);
        } else if (arg == "--record-traj") {
            config.record_trajectories = true;
        } else if (arg == "--no-record-traj") {
            config.record_trajectories = false;
        } else if (arg == "--max-traj" && a + 1 < argc) {
            config.max_trajectories = std::max(0, std::stoi(argv[++a]));
            user_overrode_max_traj = true;
        } else if (arg == "--target-z" && a + 1 < argc) {
            target_Z = std::stoi(argv[++a]);
            has_target_z_kw = true;
        } else if (arg == "--target-m" && a + 1 < argc) {
            target_M = std::stod(argv[++a]);
            has_target_m = true;
        } else if (arg == "--target-rho" && a + 1 < argc) {
            target_rho = std::stod(argv[++a]);
            has_target_rho = true;
        } else if (arg == "--target-a0" && a + 1 < argc) {
            config.target_a0 = std::stod(argv[++a]);
            has_target_a0 = true;
        } else if (arg == "--ion-z" && a + 1 < argc) {
            config.ion_Z = std::stoi(argv[++a]);
        } else if (arg == "--ion-m" && a + 1 < argc) {
            config.ion_M = std::stod(argv[++a]);
        } else if (arg == "--srv-radius" && a + 1 < argc) {
            config.srv_radius_a0 = std::max(0.0, std::stod(argv[++a]));
            config.srv_radius_set = true;
        } else if (arg == "--surface-binding-ev" && a + 1 < argc) {
            config.custom_surface_binding_eV = std::stod(argv[++a]);
        } else if (arg == "--em-i" && a + 1 < argc) {
            config.custom_em_i_eV = std::stod(argv[++a]);
        } else if (arg == "--em-v" && a + 1 < argc) {
            config.custom_em_v_eV = std::stod(argv[++a]);
        } else if (arg == "--thermal-spike-eta-eph" && a + 1 < argc) {
            config.custom_eta_eph = std::stod(argv[++a]);
        } else if (arg == "--ed-grid-file" && a + 1 < argc) {
            config.custom_ed_grid_file = argv[++a];
        } else if (arg == "--enable-amorphization") {
            config.enable_amorphization = true;
        } else if (arg == "--no-amorphization") {
            config.enable_amorphization = false;
        } else if (arg == "--am-voxel-a0" && a + 1 < argc) {
            config.am_voxel_a0 = std::max(0.25, std::stod(argv[++a]));
        } else if (arg == "--am-crit-ev-a3" && a + 1 < argc) {
            config.am_crit_eV_A3 = std::max(0.05, std::stod(argv[++a]));
        } else if (arg == "--am-het-gain" && a + 1 < argc) {
            config.am_het_gain = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--am-rec-emin" && a + 1 < argc) {
            config.am_rec_emin_eV = std::max(0.1, std::stod(argv[++a]));
        } else if (arg == "--am-rec-epocket" && a + 1 < argc) {
            config.am_rec_epocket_eV = std::max(0.2, std::stod(argv[++a]));
        } else if (arg == "--am-swelling-strain" && a + 1 < argc) {
            config.am_swelling_strain = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--am-rad-visc-eta-flux" && a + 1 < argc) {
            config.am_rad_visc_eta_flux = std::stod(argv[++a]);
        } else if (arg == "--or-alpha" && a + 1 < argc) {
            config.elec_stop_or_alpha = std::max(0.05, std::stod(argv[++a]));
        } else if (arg == "--elec-local-weight" && a + 1 < argc) {
            config.elec_stop_local_weight = std::clamp(std::stod(argv[++a]), 0.0, 1.0);
        } else if (arg == "--elec-z1-scale" && a + 1 < argc) {
            config.elec_stop_z1_scale = std::stod(argv[++a]);
        }

        // He coupled bubble (Si & Metals) & post-implantation anneal dispatch block
        if (arg == "--enable-he-bubbles") {
            config.enable_he_bubbles = true;
            config.he_bubbles_explicit = true;
        } else if (arg == "--no-he-bubbles") {
            config.enable_he_bubbles = false;
            config.he_bubbles_explicit = true;
        } else if (arg == "--he-em-ev" && a + 1 < argc) {
            config.he_em_eV = std::max(0.01, std::stod(argv[++a]));
        } else if (arg == "--he-esol-ev" && a + 1 < argc) {
            config.he_esol_eV = std::max(0.10, std::stod(argv[++a]));
        } else if (arg == "--he-d0-a2-s" && a + 1 < argc) {
            config.he_d0_A2_s = std::max(1.0e6, std::stod(argv[++a]));
        } else if (arg == "--he-cap-fracture-gpa" && a + 1 < argc) {
            config.he_cap_fracture_GPa = std::max(0.5, std::stod(argv[++a]));
        } else if (arg == "--he-elastic-swelling") {
            config.he_elastic_swelling = true;
        } else if (arg == "--no-he-elastic-swelling") {
            config.he_elastic_swelling = false;
        } else if (arg == "--he-self-trapping") {
            config.he_self_trapping = true;
        } else if (arg == "--no-he-self-trapping") {
            config.he_self_trapping = false;
        } else if (arg == "--he-tm-bulk" && a + 1 < argc) {
            config.he_tm_bulk = std::max(0, std::stoi(argv[++a]));
        } else if (arg == "--he-gb-seg-ev" && a + 1 < argc) {
            config.he_gb_seg_eV = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--he-gb-dihedral-ratio" && a + 1 < argc) {
            config.he_gb_dihedral_ratio = std::stod(argv[++a]);
        } else if (arg == "--he-aniso-lp") {
            config.he_aniso_lp = true;
        } else if (arg == "--no-he-aniso-lp") {
            config.he_aniso_lp = false;
        } else if (arg == "--post-anneal-temp" && a + 1 < argc) {
            config.post_anneal_temp_K = std::max(1.0, std::stod(argv[++a]));
        } else if (arg == "--post-anneal-end-temp" && a + 1 < argc) {
            config.post_anneal_end_temp_K = std::stod(argv[++a]);
        } else if (arg == "--post-anneal-time" && a + 1 < argc) {
            config.post_anneal_time_s = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--post-anneal-ramp" && a + 1 < argc) {
            config.post_anneal_ramp_K_s = std::max(0.0, std::stod(argv[++a]));
        } else if (arg == "--post-anneal-isochronal") {
            config.post_anneal_isochronal = true;
        } else if (arg == "--no-post-anneal-isochronal") {
            config.post_anneal_isochronal = false;
        } else if (arg == "--post-anneal-steps" && a + 1 < argc) {
            config.post_anneal_steps = std::max(1, std::stoi(argv[++a]));
        }

        // Second top-level CLI dispatch block (resets block nesting depth for MSVC C1061)
        if (arg == "--planar-emission") {
            config.planar_emission = true;
        } else if (arg == "--point-emission") {
            config.planar_emission = false;
        } else if (arg == "--hkl" && a + 1 < argc) {
            std::string s = argv[++a];
            size_t c1 = s.find(',');
            size_t c2 = (c1 != std::string::npos) ? s.find(',', c1 + 1) : std::string::npos;
            if (c1 != std::string::npos && c2 != std::string::npos) {
                config.surface_h = std::stoi(s.substr(0, c1));
                config.surface_k = std::stoi(s.substr(c1 + 1, c2 - c1 - 1));
                config.surface_l = std::stoi(s.substr(c2 + 1));
            }
        } else if (arg == "--planar-length" && a + 1 < argc) {
            config.planar_emission_length = std::stod(argv[++a]);
        } else if (arg == "--point-origin" && a + 1 < argc) {
            std::string s = argv[++a];
            size_t c1 = s.find(',');
            size_t c2 = (c1 != std::string::npos) ? s.find(',', c1 + 1) : std::string::npos;
            if (c1 != std::string::npos && c2 != std::string::npos) {
                config.point_emission_x = std::stod(s.substr(0, c1));
                config.point_emission_y = std::stod(s.substr(c1 + 1, c2 - c1 - 1));
                config.point_emission_z = std::stod(s.substr(c2 + 1));
            }
        } else if (arg == "--ed-min" && a + 1 < argc) {
            config.custom_ed_min = std::stod(argv[++a]);
        } else if (arg == "--b-arc" && a + 1 < argc) {
            config.b_arcdpa = std::stod(argv[++a]);
        } else if (arg == "--c-arc" && a + 1 < argc) {
            config.c_arcdpa = std::stod(argv[++a]);
        } else if (arg == "--elec-stop" && a + 1 < argc) {
            config.enable_electronic_stopping = (std::stoi(argv[++a]) != 0);
        } else if (arg == "--no-elec-stop") {
            config.enable_electronic_stopping = false;
        } else if (arg == "--overlap-scalar" && a + 1 < argc) {
            config.overlap_defect_scalar = std::stod(argv[++a]);
        } else if (arg == "--intra-scalar" && a + 1 < argc) {
            config.intra_overlap_scalar = std::stod(argv[++a]);
            config.intra_overlap_scalar_set = true;
        } else if (arg == "--intra-loop-eta" && a + 1 < argc) {
            config.intra_loop_sweep_eta = std::stod(argv[++a]);
        } else if (arg == "--intra-gate-power" && a + 1 < argc) {
            config.intra_mu_gate_power = std::stod(argv[++a]);
        } else if (arg == "--auto-r-glide") {
            config.auto_r_glide = true;
        } else if (arg == "--kv" && a + 1 < argc) {
            config.kv = std::stod(argv[++a]);
        } else if (arg == "--b-scaler" && a + 1 < argc) {
            config.b = std::stod(argv[++a]);
        } else if (arg == "--inter-overlap" && a + 1 < argc) {
            config.enable_inter_subdomain_overlap = (std::stoi(argv[++a]) != 0);
        } else if (arg == "--intra-overlap" && a + 1 < argc) {
            config.enable_intra_subdomain_overlap = (std::stoi(argv[++a]) != 0);
        }
    }

    if (has_target_z_kw && MaterialDatabase::has_element(target_Z)) {
        const auto& dbp = MaterialDatabase::get_properties(target_Z);
        if (!has_target_m) target_M = dbp.M;
        if (!has_target_rho) target_rho = dbp.density_g_cm3;
        if (!has_target_a0 && dbp.a0 > 0.0) config.target_a0 = dbp.a0;
    }

    config.use_crystalline_target = (mode != 0);
    config.channeling_direction = true; 

    ITarget* target = nullptr;
    if (config.enable_polycrystal && !config.poly_seed_file.empty() && !config.poly_euler_file.empty()) {
        std::cout << "[Target] Instantiating PolycrystallineTarget with seeds: " 
                  << config.poly_seed_file << ", euler: " << config.poly_euler_file << std::endl;
        auto* poly = new PolycrystallineTarget(target_Z, target_M, target_rho, config, config.poly_seed_file, config.poly_euler_file);
        Vector3D seed_box = poly->get_topology().get_box_size();
        config.resolve_poly_box_and_dose_schedule(seed_box.y, seed_box.z);
        target = poly;
    } else if (config.use_crystalline_target) {
        config.resolve_poly_box_and_dose_schedule(0.0, 0.0);
        target = new CrystallineTarget(target_Z, target_M, target_rho, config.temperature_K, config.target_a0);
    } else {
        config.resolve_poly_box_and_dose_schedule(0.0, 0.0);
        target = new AmorphousTarget(target_Z, target_M, target_rho);
    }

    if (config.record_trajectories && !user_overrode_max_traj) {
        config.max_trajectories = config.num_ions;
    }

    if (!config.custom_ed_grid_file.empty()) {
        if (!EdTensor::load_custom_diamond_grid(config.custom_ed_grid_file)) {
            std::cerr << "[Warning] Failed to load custom Diamond Ed grid: " << config.custom_ed_grid_file << std::endl;
        }
    }

    if (config.has_rng_seed) {
        std::srand(config.rng_seed);
        target->set_rng_seed(config.rng_seed);
    }

    CascadeEngine engine(config, target);

    if (config.cumulative_mode) {
        PersistentDefectRegistry registry(6.0, config.target_a0);
        engine.run_cumulative(registry);
    } else {
        std::cout << "Starting simulation with " << config.num_ions << " ions..." << std::endl;
        std::vector<double> depths = engine.run();
        
        double mean_depth = 0;
        double variance = 0;
        
        std::ofstream depths_file("depths.txt");
        for (double d : depths) {
            mean_depth += d;
            depths_file << d << "\n";
        }
        depths_file.close();
        
        if (depths.size() > 0) {
            mean_depth /= depths.size();
            for (double d : depths) variance += (d - mean_depth) * (d - mean_depth);
            variance /= depths.size();
        }
        
        int n_implanted = static_cast<int>(depths.size());
        int n_backscattered = std::max(0, config.num_ions - n_implanted);
        double rn_frac = (config.num_ions > 0) ? (static_cast<double>(n_backscattered) / static_cast<double>(config.num_ions)) : 0.0;
        std::cout << "Mean Projected Range (Rp): " << mean_depth << " A" << std::endl;
        std::cout << "Longitudinal Straggling (dRp): " << std::sqrt(variance) << " A" << std::endl;
        std::cout << "Implanted Ions: " << n_implanted << " / " << config.num_ions
                  << " | Backscattered: " << n_backscattered << " (R_N = " << rn_frac << ")" << std::endl;
    }
    
    delete target;
    return 0;
}

