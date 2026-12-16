#include "Scattering.hpp"
#include "ZBLPotential.hpp"
#include <cmath>
#include <iostream>

double Scattering::find_rmin(double E_cm, double b, int Z1, int Z2) {
    // Root finding for 1 - V(r)/E_cm - (b/r)^2 = 0
    double r = b;
    if (r < 1e-5) r = 1e-5;
    double r_old = r;
    
    // Simple Bisection or Newton-Raphson
    // Function f(r) = E_cm - V(r) - E_cm * (b/r)^2
    // We want f(r) = 0.
    
    double r_low = 1e-6;
    double r_high = b + 5.0; // rmin is always <= b
    if (b == 0.0) r_high = 5.0;
    
    for (int i = 0; i < 50; ++i) {
        double r_mid = (r_low + r_high) / 2.0;
        double V = ZBLPotential::potential(Z1, Z2, r_mid);
        double f = E_cm - V - E_cm * (b * b) / (r_mid * r_mid);
        
        if (f > 0) {
            r_high = r_mid;
        } else {
            r_low = r_mid;
        }
        if (r_high - r_low < 1e-5) break;
    }
    return (r_low + r_high) / 2.0;
}

double Scattering::scattering_angle(double E_cm, double b, double rmin, int Z1, int Z2) {
    if (b == 0.0) return M_PI; // Head on collision
    
    // Gauss-Mehler quadrature
    // integral = int_0^1 dx / sqrt(1 - V(rmin/x)/E_cm - (b*x/rmin)^2)
    // where x = rmin / r.
    
    const int N = 32; // Number of integration points
    double sum = 0.0;
    
    for (int i = 1; i <= N; ++i) {
        double phi = M_PI * (2.0 * i - 1.0) / (4.0 * N);
        double cos_phi = std::cos(phi);
        double x = cos_phi; // x in [0, 1]
        
        double r = rmin / x;
        double V = ZBLPotential::potential(Z1, Z2, r);
        
        // Denominator logic: g(x) = (1 - V/E_cm - (b/r)^2) / (1 - x^2)
        // L'Hopital rule at x = 1 (r = rmin)
        double g;
        if (std::abs(1.0 - x) < 1e-6) {
            double dV_dr = ZBLPotential::derivative(Z1, Z2, rmin);
            // d(1 - V/E_cm - (b x/rmin)^2)/dx at x=1
            // = (rmin^2 / E_cm) * dV_dr / rmin - 2 * b^2 / rmin^2
            // Actually simpler: lim x->1 g(x) = 0.5 * ( - rmin / E_cm * dV_dr + 2 * (b/rmin)^2 )
            g = 0.5 * (-rmin / E_cm * dV_dr + 2.0 * (b*b)/(rmin*rmin));
        } else {
            g = (1.0 - V / E_cm - (b*b)/(r*r)) / (1.0 - x*x);
        }
        
        if (g < 0.0) g = 0.0; // Numeric safety
        
        sum += 1.0 / std::sqrt(g);
    }
    
    sum *= M_PI / (2.0 * N);
    
    double theta_cm = M_PI - 2.0 * b / rmin * sum;
    if (theta_cm < 0.0) theta_cm = 0.0;
    if (theta_cm > M_PI) theta_cm = M_PI;
    
    return theta_cm;
}

std::tuple<double, double> Scattering::nuclear_scattering(double E, double b, int Z1, int Z2, double M1, double M2) {
    auto kin = collision_kinematics(E, b, Z1, Z2, M1, M2);
    return {kin.T, kin.theta_cm};
}

CollisionKinematics Scattering::collision_kinematics(double E, double b, int Z1, int Z2, double M1, double M2) {
    double E_cm = E * M2 / (M1 + M2);
    double rmin = find_rmin(E_cm, b, Z1, Z2);
    double theta_cm = scattering_angle(E_cm, b, rmin, Z1, Z2);
    
    // Energy transfer T = 4 * M1 * M2 / (M1 + M2)^2 * E * sin^2(theta_cm / 2)
    double gamma = 4.0 * M1 * M2 / ((M1 + M2) * (M1 + M2));
    double sin_half = std::sin(theta_cm / 2.0);
    double T = gamma * E * sin_half * sin_half;
    
    // Classical scattering time-integral shift tau (Robinson & Torrens, Phys. Rev. B 9 (1974) 5008; Biersack & Haggmark, 1980)
    double rad_diff = std::max(0.0, rmin * rmin - b * b);
    double tau = std::sqrt(rad_diff) * sin_half;
    
    return {T, theta_cm, rmin, tau};
}
