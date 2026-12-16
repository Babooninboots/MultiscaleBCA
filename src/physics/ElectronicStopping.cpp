#include "ElectronicStopping.hpp"
#include "ZBLPotential.hpp"
#include "../core/MaterialDatabase.hpp"
#include <cmath>
#include <algorithm>

double ElectronicStopping::get_z1_oscillation_scale(int Z1, int Z2, double custom_z1_scale) {
    if (custom_z1_scale > 0.0) return custom_z1_scale;
    // Phase M1: Low-energy He (Z1 == 2) electronic stopping calibration for metals (preserves all non-He metals bit-identically)
    if (Z1 == 2 && Z2 != 14) {
        if (MaterialDatabase::has_element(Z2)) {
            return MaterialDatabase::get_helium_params(Z2).he_elec_stop_scale;
        }
        return 1.0;
    }
    // Preserve all non-Si (metallic) non-He stopping cross-sections bit-identically
    if (Z2 != 14) return 1.0;

    // Phase 3C: Calibrated low-energy Z1 electronic stopping oscillation factors S_e / S_LS in Silicon (Z2 = 14)
    // References: Eisen (1968), Hobler & Simionescu NIMB 102 (1995) 24, SRIM-2013 Si implantation tables.
    switch (Z1) {
        case 2:  return 1.12; // Helium -> Si (calibrated to SRIM-2013 across 0.1-50 keV: Rp ~ 18 A at 100 eV, 120 A at 1 keV, 1050 A at 10 keV)
        case 5:  return 1.85; // Boron -> Si (strong Z1 peak; matches SRIM-2013 at 10 keV ~385 A & 50 keV ~1630 A)
        case 6:  return 1.75; // Carbon -> Si
        case 7:  return 1.50; // Nitrogen -> Si
        case 14: return 1.20; // Silicon -> Si self-implantation
        case 15: return 1.25; // Phosphorus -> Si (matches SRIM-2013 at 50 keV ~670 A)
        case 18: return 0.95; // Argon -> Si
        case 33: return 0.88; // Arsenic -> Si (near Z1 trough; matches SRIM-2013 at 10 keV ~120 A)
        case 49: return 0.95; // Indium -> Si
        case 51: return 0.95; // Antimony -> Si
        default: return 1.00;
    }
}

double ElectronicStopping::stopping_cross_section(double E, int Z1, int Z2, double M1, double custom_z1_scale) {
    // Low-energy electronic stopping threshold cutoff (E_th = 5.0 eV)
    // Below E_th, recoils cannot excite plasmon/electron-hole modes efficiently (Caro & Victoria, Phys. Rev. A 40 (1989) 2287)
    constexpr double E_th = 5.0;
    if (E <= E_th || M1 <= 0.0) return 0.0;

    // Smooth turn-on factor above E_th
    double u = (E - E_th) / 5.0;
    double cutoff_factor = (u >= 3.0) ? 1.0 : std::pow(std::tanh(u), 2.0);

    // 1. Low-energy Lindhard-Scharff stopping cross-section S_LS (eV * A^2) with optional Z1 oscillation scaling
    // k_LS = 1.212 * Z1^(7/6) * Z2 / (Z1^(2/3) + Z2^(2/3))^(3/2) * M1^(-1/2)
    double z1_23 = std::pow(static_cast<double>(Z1), 2.0 / 3.0);
    double z2_23 = std::pow(static_cast<double>(Z2), 2.0 / 3.0);
    double z_term = std::pow(z1_23 + z2_23, 1.5);
    double k_LS = 1.212 * std::pow(static_cast<double>(Z1), 1.0 / 6.0) * Z1 * Z2 / z_term / std::sqrt(M1);
    double z1_osc = get_z1_oscillation_scale(Z1, Z2, custom_z1_scale);
    double S_LS = z1_osc * k_LS * std::sqrt(E);

    // 2. High-energy Bethe-Bloch stopping cross-section S_BB (eV * A^2) with Biersack-Varelas interpolation
    // Prevents unphysical sqrt(E) divergence above ~25 keV/amu (Ziegler, Biersack, & Littmark, 1985)
    double E_keV_per_amu = (E * 1e-3) / M1;
    if (E_keV_per_amu > 1.0) {
        // Mean excitation potential I0 ~ 10 eV * Z2
        double I_eV = 10.0 * Z2;
        // 4 * m_e / M_p * E = 4 * (1 / 1836.15) * (E / M1) = 2.1785 * E_keV_per_amu (in eV)
        double E_max_eV = 2178.5 * E_keV_per_amu;
        double arg = E_max_eV / I_eV + 1.0 + (10.0 / E_keV_per_amu);
        if (arg > 1.01) {
            // Prefactor 4*pi * e^4 * (M_p / m_e) in eV^2 * A^2 / keV_per_amu ~ 0.240 * Z1^2 * Z2 / E_keV_per_amu
            double S_BB = (240.0 * Z1 * Z1 * Z2 / E_keV_per_amu) * std::log(arg);
            if (S_BB > 0.0) {
                S_LS = (S_LS * S_BB) / (S_LS + S_BB);
            }
        }
    }

    return cutoff_factor * S_LS;
}

double ElectronicStopping::get_delta_E(
    double E,
    double dx,
    int Z1,
    int Z2,
    double M1,
    double M2,
    double density_atoms_per_A3,
    double nonlocal_weight,
    double custom_z1_scale
) {
    (void)M2;
    if (E <= 5.0 || dx <= 0.0 || nonlocal_weight <= 0.0) return 0.0;

    double S_e = stopping_cross_section(E, Z1, Z2, M1, custom_z1_scale);
    double delta_E = nonlocal_weight * density_atoms_per_A3 * S_e * dx;
    return std::min(delta_E, E);
}

double ElectronicStopping::get_local_oen_robinson_loss(
    double E,
    double r_min,
    int Z1,
    int Z2,
    double M1,
    double local_weight,
    double or_alpha,
    double custom_z1_scale
) {
    // Oen-Robinson impact-parameter-dependent inelastic loss (Oen & Robinson, Nucl. Instrum. Methods 132 (1976) 647)
    // dE_loc(E, r_min) = local_weight * (alpha^2 / (2 * pi * a_U^2)) * S_e(E) * exp(-alpha * r_min / a_U)
    // With alpha = 0.3, integrating 2*pi*b db over [0, inf) recovers local_weight * S_e(E)
    if (E <= 5.0 || local_weight <= 0.0) return 0.0;

    double a_U = ZBLPotential::screening_length(Z1, Z2);
    if (a_U <= 1e-6) return 0.0;

    double alpha = std::max(0.05, or_alpha);
    double S_e = stopping_cross_section(E, Z1, Z2, M1, custom_z1_scale);
    double norm_factor = (alpha * alpha) / (2.0 * M_PI * a_U * a_U);
    double dE_loc = local_weight * norm_factor * S_e * std::exp(-alpha * std::max(0.0, r_min) / a_U);

    return std::min(dE_loc, E);
}
