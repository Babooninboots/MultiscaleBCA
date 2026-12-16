#pragma once

#include "../core/Particle.hpp"
#include <tuple>

struct CollisionKinematics {
    double T;        // Energy transfer to recoil (eV)
    double theta_cm; // Center-of-mass scattering angle (rad)
    double rmin;     // Distance of closest approach (Angstroms)
    double tau;      // Classical scattering time-integral shift (Angstroms)
};

class Scattering {
public:
    // Returns {Energy transfer T (eV), Center of Mass Scattering Angle (rad)}
    static std::tuple<double, double> nuclear_scattering(double E, double b, int Z1, int Z2, double M1, double M2);

    // Full two-body scattering kinematics including closest approach rmin and time-integral tau
    static CollisionKinematics collision_kinematics(double E, double b, int Z1, int Z2, double M1, double M2);
    
    // Calculate distance of closest approach
    static double find_rmin(double E_cm, double b, int Z1, int Z2);
    
    // Gauss-Mehler quadrature for scattering angle
    static double scattering_angle(double E_cm, double b, double rmin, int Z1, int Z2);
};
