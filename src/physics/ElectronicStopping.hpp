#pragma once

class ElectronicStopping {
public:
    // Low-energy Z1 electronic stopping oscillation multiplier relative to Lindhard-Scharff
    // (custom_z1_scale > 0 overrides; < 0 applies calibrated Si Z1 table when Z2 == 14 and exact 1.0 for all other targets)
    static double get_z1_oscillation_scale(int Z1, int Z2, double custom_z1_scale = -1.0);

    // Electronic stopping cross-section S_e(E) in eV * A^2 (Lindhard-Scharff + Z1 oscillation + Biersack-Varelas Bragg peak interpolation)
    static double stopping_cross_section(double E, int Z1, int Z2, double M1, double custom_z1_scale = -1.0);

    // Non-local continuous electronic energy loss over distance dx (Angstroms)
    // Uses equipartition weight (default 0.5 when paired with Oen-Robinson local loss, or 1.0 for pure continuous)
    static double get_delta_E(
        double E,
        double dx,
        int Z1,
        int Z2,
        double M1,
        double M2,
        double density_atoms_per_A3,
        double nonlocal_weight = 0.5,
        double custom_z1_scale = -1.0
    );

    // Local impact-parameter-dependent Oen-Robinson electronic energy loss (eV) at closest approach r_min (Angstroms)
    static double get_local_oen_robinson_loss(
        double E,
        double r_min,
        int Z1,
        int Z2,
        double M1,
        double local_weight = 0.5,
        double or_alpha = 0.3,
        double custom_z1_scale = -1.0
    );
};
