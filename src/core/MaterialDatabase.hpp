#pragma once

#include "Vector3D.hpp"
#include "EdTensor.hpp"
#include <string>
#include <vector>

enum class BondingType {
    METALLIC,
    COVALENT_SEMICONDUCTOR
};

struct MaterialProperties {
    // Identity
    int Z;
    std::string symbol;
    std::string name;
    std::string group_period;
    
    // Lattice structure & density
    LatticeType type;
    std::string crystal_structure; // "BCC", "FCC", "HCP", "Diamond", "Amorphous", etc.
    double M;                      // Atomic mass (amu)
    double a0;                     // Lattice constant a0 (Angstroms)
    double c0;                     // Lattice constant c0 for HCP (Angstroms, 0.0 if cubic)
    double density_g_cm3;          // Mass density (g/cm^3)
    double atomic_density_A3;      // Atomic density (atoms/Angstrom^3)
    
    // Threshold Displacement Energies (Konobeyev et al. 2017)
    double Ed_min;                 // Minimum threshold displacement energy (eV)
    double Ed_avg;                 // Average / ASTM threshold displacement energy (eV)
    double Ed_eff;                 // Effective displacement energy (eV)
    
    // Arc-dpa Parameters
    double b_arcdpa;               // Power law exponent b
    double c_arcdpa;               // Efficiency parameter c
    
    // Defect Migration Barriers
    double E_m;                    // 3D macroscopic interstitial migration barrier (eV)
    double E_m_1D;                 // 1D axial crowdion / glissile loop glide barrier (eV)
    double E_m_v;                  // Vacancy migration barrier (eV)
    
    // Thermodynamics & Mechanics
    double Tm;                     // Melting temperature (K)
    double E_coh;                  // Cohesive energy (eV/atom)
    double C_s;                    // Longitudinal sound speed (m/s)
    double debye_temp_K;           // Debye temperature (K)
    double mu_keV;                 // Blast threshold = N_blast * Ed_avg / 1000.0 (keV; N_blast=233 BCC, 254 FCC/HCP)
    
    // BCA Thermal Spike
    double overlap_scalar;         // Extra defect generation per unit overlap
    double ki_default;             // Recommended ballistic crowdion shell offset scaler (0.0050 for Fe, 0.0 default)
    double delta_R_glide_default;  // Recommended ballistic crowdion glide distance in Angstroms (6.05 for Fe, 15.05 for W, 0.0 default)

    // Orthogonal electronic bonding & semiconductor thermal-spike physics (defaults preserve all metallic entries)
    BondingType bonding = BondingType::METALLIC;
    double latent_heat_eV = -1.0;  // Latent heat of fusion Delta H_m (eV/atom; <0 = Richard's rule 1.15 * k_B * Tm)
    double eta_eph = 0.92;         // Thermal-spike electron-phonon coupling efficiency (0.92 metals; ~0.60 covalent Si)
};

struct HeliumMaterialParams {
    double he_em_eV{1.26};               // Interstitial He migration barrier E_m^He (eV; VWW 1956 Si default)
    double he_d0_A2_s{1.1e15};           // Interstitial He diffusivity prefactor D_0 (A^2/s; VWW 1956 Si 0.11 cm^2/s)
    double he_s0_ostwald{2.0e-4};        // Dimensionless Ostwald solubility prefactor S_0 (Si: 2.0e-4 from VWW 1956; metals: 0.02)
    double he_esol_eV{0.48};             // He solution enthalpy from infinite cavity E_sol^He (eV; VWW 1956 Si H_S = 11 kcal/mol)
    double he_eb_hev1_eV{0.48};          // Substitutional HeV1 binding energy in metals (or flat cavity H_S in Si; zero curvature)
    double he_eb_he2_eV{0.0};            // Interstitial He-He dimer binding energy E_b(He2) (eV; 0 = no self-trapping)
    double he_eb_cluster_eV{0.0};        // Interstitial He_k (k>=3) binding plateau (eV)
    int    he_tm_bulk{0};                // Bulk trap-mutation size threshold n_TM^bulk (0 = disabled)
    int    he_tm_surf{0};                // Near-surface (<15 A) trap-mutation threshold n_TM^surf
    int    he_tm_gb{0};                  // HAGB core trap-mutation threshold n_TM^GB (when N_V_abs == 0)
    double he_gb_seg_eV{0.30};           // General HAGB He segregation energy E_seg^HAGB (eV)
    double he_gb_dihedral_ratio{0.38};   // Default clean-metal gamma_HAGB / gamma_s (cos(psi) = ratio / 2)
    double he_gamma_s_eV_A2{0.085};      // Orientation-averaged surface energy gamma_s (eV/A^2; Tyson & Miller 1977 / Tran 2016)
    double he_cap_fracture_GPa{7.0};     // Thin-ligament cap fracture strength sigma_frac (GPa)
    double he_zbl_screen_alpha{1.0};     // Z1==2 effective low-energy ZBL screening-length scale alpha_He(Z2)
    double he_elec_stop_scale{1.0};      // Z1==2 low-energy electronic stopping scale k_e^He(Z2)

    double get_curv_eV() const {
        return std::max(0.0, he_esol_eV - he_eb_hev1_eV);
    }
};

struct ElasticConstantsGPa {
    double C11{231.0};
    double C12{135.0};
    double C44{116.0};
    double C33{231.0}; // HCP c-axis stiffness (equals C11 for cubic)
    double C13{135.0}; // HCP coupling stiffness (equals C12 for cubic)
    double C66{48.0};  // (C11 - C12)/2 (prismatic shear modulus in HCP)
    double zener_A{1.0};
    double mu_easy_slip_GPa{70.0}; // (C11-C12+C44)/3 cubic, min(C44,C66) HCP
};

class MaterialDatabase {
public:
    static const MaterialProperties& get_properties(int Z);
    static const MaterialProperties& get_properties(const std::string& symbol);
    static bool has_element(int Z);
    static bool has_element(const std::string& symbol);
    static std::vector<MaterialProperties> get_all_elements();
    static double get_default_overlap_scalar(LatticeType type);
    static double get_stacking_fault_energy_mJ_m2(int Z);
    static double get_stacking_fault_energy_mJ_m2(const std::string& symbol);
    static double get_vacancy_formation_energy_eV(int Z);
    static double get_vacancy_formation_energy_eV(const std::string& symbol);
    static double get_frenkel_pair_resistivity_uohm_cm_per_atpct(int Z);
    static double get_frenkel_pair_resistivity_uohm_cm_per_atpct(const std::string& symbol);

    // Unified crystal-geometry & elastic-scale helpers (exact metallic identity for BCC/FCC/HCP; d_NN/a_eff-corrected for DIAMOND)
    static double get_atomic_volume_A3(const MaterialProperties& props);
    static double get_nearest_neighbor_A(const MaterialProperties& props);
    static double get_coordination_number(LatticeType type);
    static double get_effective_length_scale_A(const MaterialProperties& props);
    static double get_shear_modulus_eV_A3(const MaterialProperties& props);
    static double get_poisson_ratio(const MaterialProperties& props);
    static double get_surface_energy_eV_A2(const MaterialProperties& props);
    static HeliumMaterialParams get_helium_params(int Z);
    static ElasticConstantsGPa get_elastic_constants_GPa(int Z);

    // Thermal-spike diffusivity D_th [cm^2/s] and transient fluidized-layer zero-shear viscosity [Pa*s]
    static double get_thermal_diffusivity_cm2_s(const MaterialProperties& props, bool is_amorphous = false);
    static double get_default_spike_viscosity_Pa_s(const MaterialProperties& props);
};
