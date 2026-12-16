#include "ZBLPotential.hpp"
#include "../core/MaterialDatabase.hpp"
#include <cmath>

constexpr double a0 = 0.529177; // Bohr radius in Angstroms
constexpr double e2_over_4pi_eps0 = 14.39965; // eV * Angstrom

double ZBLPotential::screening_length(int Z1, int Z2) {
    double a_u = 0.88534 * a0 / (std::pow(Z1, 0.23) + std::pow(Z2, 0.23));
    // Phase M1: Element-specific low-energy screening-length calibration alpha_He(Z_host) strictly for Z==2 (He)
    // Preserves all non-He heavy-ion and He->Si (alpha=1.0) potentials bit-identically.
    if ((Z1 == 2 && Z2 != 2) || (Z2 == 2 && Z1 != 2)) {
        int Z_host = (Z1 == 2) ? Z2 : Z1;
        if (Z_host != 14 && MaterialDatabase::has_element(Z_host)) {
            a_u *= MaterialDatabase::get_helium_params(Z_host).he_zbl_screen_alpha;
        }
    }
    return a_u;
}

double ZBLPotential::screening_function(double x) {
    return 0.1818 * std::exp(-3.2 * x) +
           0.5099 * std::exp(-0.9423 * x) +
           0.2802 * std::exp(-0.4028 * x) +
           0.02817 * std::exp(-0.2016 * x);
}

double ZBLPotential::potential(int Z1, int Z2, double r) {
    double a = screening_length(Z1, Z2);
    double phi = screening_function(r / a);
    return e2_over_4pi_eps0 * Z1 * Z2 / r * phi; // eV
}

double ZBLPotential::derivative(int Z1, int Z2, double r) {
    double a = screening_length(Z1, Z2);
    double x = r / a;
    double dphi_dx = -0.1818 * 3.2 * std::exp(-3.2 * x)
                     -0.5099 * 0.9423 * std::exp(-0.9423 * x)
                     -0.2802 * 0.4028 * std::exp(-0.4028 * x)
                     -0.02817 * 0.2016 * std::exp(-0.2016 * x);
    
    double phi = screening_function(x);
    // V = C * phi / r
    // dV/dr = C * (dphi/dr / r - phi / r^2) = C/r * (dphi_dx * 1/a - phi/r)
    double C = e2_over_4pi_eps0 * Z1 * Z2;
    return C / r * (dphi_dx / a - phi / r);
}
