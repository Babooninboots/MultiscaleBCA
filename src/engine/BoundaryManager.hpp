#pragma once

#include "../core/Vector3D.hpp"
#include "../core/SimulationConfig.hpp"
#include <functional>

class SurfaceHeightField;

class BoundaryManager {
public:
    explicit BoundaryManager(const SimulationConfig& config);

    // Optional 2D dynamic surface height field h(v, w, t) attachment (non-owning)
    void set_surface_field(const SurfaceHeightField* sf) { surface_field = sf; }
    const SurfaceHeightField* get_surface_field() const { return surface_field; }
    bool has_dynamic_surface() const { return surface_field != nullptr; }

    // Surface queries (seamlessly fall back to planar u = 0 when dynamic surface is inactive)
    double get_surface_height_A(const Vector3D& pos) const;
    Vector3D get_surface_normal(const Vector3D& pos) const;
    double get_depth_below_surface_A(const Vector3D& pos) const;
    double get_mass_depth_below_surface_A(const Vector3D& pos) const;

    // Apply boundary wrapping to a position (periodic in lateral surface plane Y, Z; open along depth axis +X)
    Vector3D apply_boundary(const Vector3D& pos) const;

    // Minimum image displacement vector from 'from' to 'to' (periodic in lateral plane Y, Z; open along depth +X)
    Vector3D min_image_displacement(const Vector3D& from, const Vector3D& to) const;

    bool is_pbc_active() const { return pbc_active; }
    double get_control_area_A2() const { return control_area_A2; }
    double get_calculated_delta_t() const { return calculated_delta_t; }
    double get_Lx() const { return Lx; } // Lateral dimension 1 (along Y / v_axis)
    double get_Ly() const { return Ly; } // Lateral dimension 2 (along Z / w_axis)
    double get_Lz() const { return Ly; } // Alias for lateral dimension 2 (along Z / w_axis)
    double get_box_ly() const { return Lx; }
    double get_box_lz() const { return Ly; }
    const Vector3D& get_u_axis() const { return u_axis; }
    const Vector3D& get_v_axis() const { return v_axis; }
    const Vector3D& get_w_axis() const { return w_axis; }

    // Callback function wrapper for spatial lookups in registry
    std::function<Vector3D(const Vector3D&, const Vector3D&)> get_displacement_fn() const {
        return [this](const Vector3D& a, const Vector3D& b) {
            return this->min_image_displacement(a, b);
        };
    }

private:
    bool pbc_active{false};
    double Lx{200.0}; // Lateral dimension 1 along v_axis (Y for default (1,0,0) surface)
    double Ly{200.0}; // Lateral dimension 2 along w_axis (Z for default (1,0,0) surface)
    double control_area_A2{40000.0};
    double calculated_delta_t{0.0};
    Vector3D u_axis{1.0, 0.0, 0.0}; // Depth axis pointing into target (+X by default)
    Vector3D v_axis{0.0, 1.0, 0.0}; // Lateral surface axis 1 (Y by default)
    Vector3D w_axis{0.0, 0.0, 1.0}; // Lateral surface axis 2 (Z by default)
    const SurfaceHeightField* surface_field{nullptr};
};
