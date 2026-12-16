#include "DoseTallyEngine.hpp"
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>

DoseTallyEngine::DoseTallyEngine(const SimulationConfig& config, const MaterialProperties& props)
    : config(config), props(props) {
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
}

void DoseTallyEngine::compute_planar_dpa_profile(
    const PersistentDefectRegistry& registry, 
    double bin_size_A, 
    double plane_area_A2, 
    const std::string& filename
) const {
    std::map<int, int> bin_vac;
    std::map<int, int> bin_int;
    double rho = props.atomic_density_A3;
    if (rho <= 0.0) rho = 0.0848;

    for (const auto& d : registry.get_all_defects()) {
        if (!d.active) continue;
        // Depth coordinate along u_axis (+X by default, positive into target)
        double depth_x = d.pos.dot(u_axis);
        int b = static_cast<int>(std::floor(depth_x / bin_size_A));
        if (b < 0) b = 0;
        if (d.type == DefectType::VACANCY) bin_vac[b]++;
        else bin_int[b]++;
    }

    int max_bin = 0;
    for (const auto& [b, _] : bin_vac) if (b > max_bin) max_bin = b;
    for (const auto& [b, _] : bin_int) if (b > max_bin) max_bin = b;

    std::ofstream out(filename);
    if (!out.is_open()) return;

    out << "# depth_A dpa_vac dpa_int vac_count int_count\n";
    double slab_vol = plane_area_A2 * bin_size_A;
    double slab_atoms = rho * slab_vol;

    for (int b = 0; b <= max_bin; ++b) {
        double depth = b * bin_size_A + bin_size_A / 2.0;
        int nv = bin_vac.count(b) ? bin_vac[b] : 0;
        int ni = bin_int.count(b) ? bin_int[b] : 0;
        double dpa_v = (slab_atoms > 0) ? (static_cast<double>(nv) / slab_atoms) : 0.0;
        double dpa_i = (slab_atoms > 0) ? (static_cast<double>(ni) / slab_atoms) : 0.0;
        out << std::fixed << std::setprecision(2) << depth << " "
            << std::scientific << std::setprecision(6) << dpa_v << " " << dpa_i << " "
            << nv << " " << ni << "\n";
    }
}

void DoseTallyEngine::compute_hemispherical_dpa_profile(
    const PersistentDefectRegistry& registry, 
    double bin_size_A, 
    const Vector3D& center, 
    const std::string& filename
) const {
    std::map<int, int> bin_vac;
    std::map<int, int> bin_int;
    double rho = props.atomic_density_A3;
    if (rho <= 0.0) rho = 0.0848;

    for (const auto& d : registry.get_all_defects()) {
        if (!d.active) continue;
        double r = (d.pos - center).length();
        int b = static_cast<int>(std::floor(r / bin_size_A));
        if (d.type == DefectType::VACANCY) bin_vac[b]++;
        else bin_int[b]++;
    }

    int max_bin = 0;
    for (const auto& [b, _] : bin_vac) if (b > max_bin) max_bin = b;
    for (const auto& [b, _] : bin_int) if (b > max_bin) max_bin = b;

    std::ofstream out(filename);
    if (!out.is_open()) return;

    out << "# radius_A dpa_vac dpa_int vac_count int_count\n";

    for (int b = 0; b <= max_bin; ++b) {
        double r1 = b * bin_size_A;
        double r2 = (b + 1) * bin_size_A;
        double shell_vol = (2.0 / 3.0) * M_PI * (r2 * r2 * r2 - r1 * r1 * r1); // hemisphere (x >= 0)
        double shell_atoms = rho * shell_vol;

        int nv = bin_vac.count(b) ? bin_vac[b] : 0;
        int ni = bin_int.count(b) ? bin_int[b] : 0;
        double dpa_v = (shell_atoms > 0) ? (static_cast<double>(nv) / shell_atoms) : 0.0;
        double dpa_i = (shell_atoms > 0) ? (static_cast<double>(ni) / shell_atoms) : 0.0;
        out << std::fixed << std::setprecision(2) << (r1 + r2) / 2.0 << " "
            << std::scientific << std::setprecision(6) << dpa_v << " " << dpa_i << " "
            << nv << " " << ni << "\n";
    }
}

void DoseTallyEngine::compute_cylindrical_dpa_map(
    const PersistentDefectRegistry& registry, 
    double dr_A, 
    double dx_A, 
    const std::string& filename
) const {
    std::map<std::pair<int, int>, int> grid_vac;
    double rho = props.atomic_density_A3;
    if (rho <= 0.0) rho = 0.0848;

    for (const auto& d : registry.get_all_defects()) {
        if (!d.active || d.type != DefectType::VACANCY) continue;
        // Depth along u_axis (+X by default); lateral radius in (v_axis, w_axis) = (Y, Z) plane
        double depth_x = d.pos.dot(u_axis);
        double vy = d.pos.dot(v_axis);
        double wz = d.pos.dot(w_axis);
        double r_perp = std::sqrt(vy * vy + wz * wz);
        int br = static_cast<int>(std::floor(r_perp / dr_A));
        int bx = static_cast<int>(std::floor(depth_x / dx_A));
        if (bx < 0) bx = 0;
        grid_vac[{br, bx}]++;
    }

    std::ofstream out(filename);
    if (!out.is_open()) return;

    out << "# r_perp_A depth_x_A dpa count\n";
    for (const auto& [cell, count] : grid_vac) {
        int br = cell.first;
        int bx = cell.second;
        double r1 = br * dr_A;
        double r2 = (br + 1) * dr_A;
        double vol = M_PI * (r2 * r2 - r1 * r1) * dx_A;
        double atoms = rho * vol;
        double dpa = (atoms > 0) ? (static_cast<double>(count) / atoms) : 0.0;

        out << std::fixed << std::setprecision(2) << (r1 + r2) / 2.0 << " "
            << std::fixed << std::setprecision(2) << (bx + 0.5) * dx_A << " "
            << std::scientific << std::setprecision(6) << dpa << " "
            << count << "\n";
    }
}

SummaryMetrics DoseTallyEngine::compute_summary_metrics(
    const PersistentDefectRegistry& registry, 
    double control_volume_A3
) const {
    SummaryMetrics m;
    m.total_vacancies = registry.count_active_vacancies();
    m.total_interstitials = registry.count_active_interstitials();
    m.net_frenkel_pairs = (m.total_vacancies + m.total_interstitials) / 2;

    double rho = props.atomic_density_A3;
    if (rho <= 0.0) rho = 0.0848;
    double total_atoms = rho * control_volume_A3;
    if (total_atoms > 0) {
        m.atomic_defect_concentration = static_cast<double>(m.net_frenkel_pairs) / total_atoms;
    }

    // Element-specific Frenkel pair resistivity rho_F (uOhm*cm / at%)
    double rho_fp = config.get_effective_rho_fp(props.Z);
    m.delta_rho_uohm_cm = (m.atomic_defect_concentration * 100.0) * rho_fp;

    int clus_v_count = 0;
    int clus_i_count = 0;
    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size <= 0) continue;
        if (c.type == DefectType::VACANCY) {
            m.vac_clusters++;
            if (c.size > m.max_vac_cluster) m.max_vac_cluster = c.size;
            clus_v_count += c.size;
        } else {
            m.int_clusters++;
            if (c.size > m.max_int_cluster) m.max_int_cluster = c.size;
            clus_i_count += c.size;
        }
    }

    m.frac_vac_clustered = (m.total_vacancies > 0) ? (static_cast<double>(clus_v_count) / m.total_vacancies) : 0.0;
    m.frac_int_clustered = (m.total_interstitials > 0) ? (static_cast<double>(clus_i_count) / m.total_interstitials) : 0.0;

    return m;
}

void DoseTallyEngine::export_cluster_spectrum(
    const PersistentDefectRegistry& registry, 
    const std::string& filename
) const {
    std::map<int, int> vac_spec;
    std::map<int, int> int_spec;

    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size <= 0) continue;
        if (c.type == DefectType::VACANCY) vac_spec[c.size]++;
        else int_spec[c.size]++;
    }

    int max_s = 0;
    for (const auto& [s, _] : vac_spec) if (s > max_s) max_s = s;
    for (const auto& [s, _] : int_spec) if (s > max_s) max_s = s;

    std::ofstream out(filename);
    if (!out.is_open()) return;

    out << "size vac_clusters int_clusters\n";
    for (int s = 1; s <= max_s; ++s) {
        int nv = vac_spec.count(s) ? vac_spec[s] : 0;
        int ni = int_spec.count(s) ? int_spec[s] : 0;
        if (nv > 0 || ni > 0) {
            out << s << " " << nv << " " << ni << "\n";
        }
    }
}
