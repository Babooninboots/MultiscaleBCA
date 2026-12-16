#include "CrossEventOverlapEngine.hpp"
#include <cmath>
#include <algorithm>
#include <iostream>

CrossEventOverlapEngine::CrossEventOverlapEngine(
    const SimulationConfig& config, 
    const MaterialProperties& props, 
    const BoundaryManager& boundary
) : config(config), props(props), boundary(boundary) {}

double CrossEventOverlapEngine::compute_byggmastar_efficiency(double r, double r_c, double r_d) const {
    if (r_c <= 0.1) return 1.0;
    double N0_ratio = std::max(0.0, 1.0 - (r_d / r_c));
    if (r < r_d) {
        return N0_ratio;
    }
    double a = config.bygga_cutoff_a; // default 0.75
    double denom = a * r_c;
    double delta_r = r - r_d;
    double exponent = -(delta_r * delta_r) / (denom * denom);
    double eta = 1.0 - (1.0 - N0_ratio) * std::exp(exponent);
    return std::clamp(eta, 0.0, 1.0);
}

double CrossEventOverlapEngine::calc_sphere_intersection_volume(double r1, double r2, double d) const {
    if (d >= r1 + r2) return 0.0;
    if (d <= std::abs(r1 - r2)) {
        double r_small = std::min(r1, r2);
        return (4.0 / 3.0) * M_PI * r_small * r_small * r_small;
    }
    double term1 = (r1 + r2 - d) * (r1 + r2 - d);
    double term2 = (d * d + 2.0 * d * r2 - 3.0 * r2 * r2 + 2.0 * d * r1 + 6.0 * r1 * r2 - 3.0 * r1 * r1);
    return (M_PI * term1 * term2) / (12.0 * d);
}

double CrossEventOverlapEngine::process_subcascade_overlap(
    const Vector3D& sub_center, 
    double sub_energy, 
    double sub_rc, 
    PersistentDefectRegistry& registry
) {
    if (sub_rc <= 0.1) return 1.0;

    auto disp_fn = boundary.get_displacement_fn();
    double min_efficiency = 1.0;

    // 1. Scan for pre-existing interstitial clusters
    std::vector<int32_t> int_clusters = registry.find_clusters_in_sphere(sub_center, sub_rc, DefectType::INTERSTITIAL, disp_fn);
    std::vector<std::pair<int32_t, int>> loss_I_list;
    int total_loss_I = 0;
    for (int32_t cid : int_clusters) {
        const auto& c = registry.get_cluster(cid);
        Vector3D disp = disp_fn(sub_center, c.centroid);
        double dist = disp.length();

        // Evaluate Byggmästar defect reduction
        double eff = compute_byggmastar_efficiency(dist, sub_rc, c.radius);
        if (eff < min_efficiency) min_efficiency = eff;

        // Core thermal spike dissolution / partial shrinkage candidate
        if (dist + c.radius <= sub_rc) {
            loss_I_list.push_back({cid, c.size});
            total_loss_I += c.size;
        } else if (dist < sub_rc + c.radius) {
            double v_int = calc_sphere_intersection_volume(sub_rc, c.radius, dist);
            double v_clus = (4.0 / 3.0) * M_PI * c.radius * c.radius * c.radius;
            if (v_clus > 0.0) {
                double f = v_int / v_clus;
                int defects_lost = static_cast<int>(std::floor(f * c.size + 0.5));
                if (defects_lost > 0) {
                    loss_I_list.push_back({cid, defects_lost});
                    total_loss_I += defects_lost;
                }
            }
        }
    }

    // 2. Scan for pre-existing vacancy clusters (depleted zones)
    std::vector<int32_t> vac_clusters = registry.find_clusters_in_sphere(sub_center, sub_rc, DefectType::VACANCY, disp_fn);
    std::vector<std::pair<int32_t, int>> loss_V_list;
    int total_loss_V = 0;
    for (int32_t cid : vac_clusters) {
        const auto& c = registry.get_cluster(cid);
        Vector3D disp = disp_fn(sub_center, c.centroid);
        double dist = disp.length();

        if (dist + c.radius <= sub_rc) {
            loss_V_list.push_back({cid, c.size});
            total_loss_V += c.size;
        } else if (dist < sub_rc + c.radius) {
            double v_int = calc_sphere_intersection_volume(sub_rc, c.radius, dist);
            double v_clus = (4.0 / 3.0) * M_PI * c.radius * c.radius * c.radius;
            if (v_clus > 0.0) {
                double f = v_int / v_clus;
                int defects_lost = static_cast<int>(std::floor(f * c.size + 0.5));
                if (defects_lost > 0) {
                    loss_V_list.push_back({cid, defects_lost});
                    total_loss_V += defects_lost;
                }
            }
        }
    }

    // 3. Mass-conserving mutual core recombination between overlapped I and V clusters
    int rem_I = std::min(total_loss_I, total_loss_V);
    for (const auto& [cid, loss] : loss_I_list) {
        if (rem_I <= 0) break;
        int take = std::min(rem_I, loss);
        registry.shrink_cluster(cid, take);
        rem_I -= take;
    }
    int rem_V = std::min(total_loss_I, total_loss_V);
    for (const auto& [cid, loss] : loss_V_list) {
        if (rem_V <= 0) break;
        int take = std::min(rem_V, loss);
        registry.shrink_cluster(cid, take);
        rem_V -= take;
    }

    return min_efficiency;
}

int32_t CrossEventOverlapEngine::check_ballistic_trapping(const Vector3D& sia_pos, PersistentDefectRegistry& registry) {
    auto disp_fn = boundary.get_displacement_fn();
    double r_capture = 1.5 * props.a0;

    for (const auto& [cid, c] : registry.get_all_clusters()) {
        if (c.size <= 0 || c.type != DefectType::INTERSTITIAL) continue;
        Vector3D disp = disp_fn(c.centroid, sia_pos);
        double dist = disp.length();
        if (dist <= c.radius + r_capture) {
            return cid;
        }
    }
    return -1;
}
