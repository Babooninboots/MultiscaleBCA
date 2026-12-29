#include "BoundaryManager.hpp"
#include "SurfaceHeightField.hpp"
#include <cmath>
#include <iostream>

BoundaryManager::BoundaryManager(const SimulationConfig& config) {
    Lx = config.control_length_x;
    Ly = config.control_length_y;
    control_area_A2 = Lx * Ly;

    // Construct orthonormal surface basis: u_axis is depth (+X default), (v_axis, w_axis) span lateral plane (Y, Z)
    Vector3D surface_normal = {
        static_cast<double>(config.surface_h),
        static_cast<double>(config.surface_k),
        static_cast<double>(config.surface_l)
    };
    if (surface_normal.length() < 0.1) surface_normal = {1.0, 0.0, 0.0};
    u_axis = surface_normal.normalized();

    if (std::abs(u_axis.x) > 0.9) v_axis = {0.0, 1.0, 0.0};
    else v_axis = {1.0, 0.0, 0.0};
    w_axis = u_axis.cross(v_axis).normalized();
    v_axis = w_axis.cross(u_axis).normalized();

    if (config.flux_defined) {
        pbc_active = true;
        double area_cm2 = control_area_A2 * 1.0e-16;
        if (config.flux_ions_cm2_s > 0.0) {
            double arrival_rate = config.flux_ions_cm2_s * area_cm2;
            calculated_delta_t = (arrival_rate > 0.0) ? (1.0 / arrival_rate) : 0.0;
        } else if (config.dose_rate_dpa_s > 0.0) {
            double estimated_vol_A3 = control_area_A2 * 1000.0;
            double n_atoms = estimated_vol_A3 * 0.0848; // Fe default density
            double target_dpa_per_cascade = 100.0 / n_atoms;
            calculated_delta_t = target_dpa_per_cascade / config.dose_rate_dpa_s;
        } else {
            calculated_delta_t = 0.0;
        }
    } else if (config.explicit_delta_t) {
        pbc_active = false;
        calculated_delta_t = config.delta_t_event_s;
    } else {
        pbc_active = false;
        calculated_delta_t = 0.0;
    }
}

Vector3D BoundaryManager::apply_boundary(const Vector3D& pos) const {
    if (!pbc_active) return pos;

    // Depth coordinate along u_axis (+X by default) remains open (ux >= 0 in semi-infinite target)
    double ux = pos.dot(u_axis);
    double vy = pos.dot(v_axis);
    double wz = pos.dot(w_axis);

    // Periodic in lateral axis 1 (v_axis, Y by default)
    while (vy >= Lx / 2.0) vy -= Lx;
    while (vy < -Lx / 2.0) vy += Lx;

    // Periodic in lateral axis 2 (w_axis, Z by default)
    while (wz >= Ly / 2.0) wz -= Ly;
    while (wz < -Ly / 2.0) wz += Ly;

    return u_axis * ux + v_axis * vy + w_axis * wz;
}

Vector3D BoundaryManager::min_image_displacement(const Vector3D& from, const Vector3D& to) const {
    Vector3D d = to - from;
    if (!pbc_active) return d;

    // Depth displacement along u_axis (+X) is open; lateral components along (v_axis, w_axis) obey PBC
    double du = d.dot(u_axis);
    double dv = d.dot(v_axis);
    double dw = d.dot(w_axis);

    while (dv > Lx / 2.0) dv -= Lx;
    while (dv < -Lx / 2.0) dv += Lx;

    while (dw > Ly / 2.0) dw -= Ly;
    while (dw < -Ly / 2.0) dw += Ly;

    return u_axis * du + v_axis * dv + w_axis * dw;
}

double BoundaryManager::get_surface_height_A(const Vector3D& pos) const {
    if (surface_field) {
        return surface_field->get_height_A(pos);
    }
    return 0.0;
}

Vector3D BoundaryManager::get_surface_normal(const Vector3D& pos) const {
    if (surface_field) {
        return surface_field->get_inward_normal(pos);
    }
    return u_axis;
}

double BoundaryManager::get_depth_below_surface_A(const Vector3D& pos) const {
    if (surface_field) {
        return surface_field->get_depth_below_surface_A(pos);
    }
    return pos.dot(u_axis);
}

double BoundaryManager::get_mass_depth_below_surface_A(const Vector3D& pos) const {
    if (surface_field) {
        return surface_field->get_mass_depth_below_surface_A(pos);
    }
    return pos.dot(u_axis);
}
