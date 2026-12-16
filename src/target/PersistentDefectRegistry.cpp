#include "PersistentDefectRegistry.hpp"
#include "PolyCrystalTopology.hpp"
#include "AmorphizationField.hpp"
#include <cmath>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <queue>
#include <algorithm>

PersistentDefectRegistry::PersistentDefectRegistry(double voxel_size, double a0)
    : voxel_size(voxel_size), a0(a0) {}

int32_t PersistentDefectRegistry::add_defect(DefectType type, const Vector3D& pos, double dpa) {
    int32_t id;
    if (!free_defect_ids.empty()) {
        id = free_defect_ids.back();
        free_defect_ids.pop_back();
        defects[id] = PersistentDefect{id, type, pos, -1, dpa, true};
    } else {
        id = next_defect_id++;
        defects.push_back(PersistentDefect{id, type, pos, -1, dpa, true});
    }

    VoxelKey vk = get_voxel_key(pos);
    voxel_map[vk].push_back(id);

    if (type == DefectType::VACANCY) active_vacancies++;
    else active_interstitials++;

    return id;
}

void PersistentDefectRegistry::remove_defect(int32_t defect_id) {
    if (defect_id < 0 || defect_id >= static_cast<int32_t>(defects.size())) return;
    auto& d = defects[defect_id];
    if (!d.active) return;

    d.active = false;
    if (d.type == DefectType::VACANCY) active_vacancies--;
    else active_interstitials--;

    VoxelKey vk = get_voxel_key(d.pos);
    auto it = voxel_map.find(vk);
    if (it != voxel_map.end()) {
        auto& vec = it->second;
        vec.erase(std::remove(vec.begin(), vec.end(), defect_id), vec.end());
        if (vec.empty()) voxel_map.erase(it);
    }

    if (d.cluster_id >= 0 && clusters.count(d.cluster_id)) {
        auto& c = clusters[d.cluster_id];
        auto cit = std::find(c.defect_ids.begin(), c.defect_ids.end(), defect_id);
        if (cit != c.defect_ids.end()) {
            c.defect_ids.erase(cit);
            c.size = static_cast<int32_t>(c.defect_ids.size());
            if (c.size == 0) {
                if (c.he_atoms > 0) {
                    push_released_he_event(c.centroid, c.he_atoms, false);
                }
                clusters.erase(d.cluster_id);
            } else {
                recompute_cluster_geometry(d.cluster_id);
            }
        }
    }

    free_defect_ids.push_back(defect_id);
}

int32_t PersistentDefectRegistry::create_cluster(
    DefectType type,
    const std::vector<int32_t>& defect_ids,
    const Vector3D& b_vec,
    bool is_loop_flag,
    bool has_explicit_glissile,
    bool explicit_glissile,
    bool in_cascade_eval,
    bool is_sft_flag,
    bool is_faulted_flag,
    bool is_rod_311_flag,
    const Vector3D& rod_axis_in
) {
    if (defect_ids.empty()) return -1;
    int32_t cid = next_cluster_id++;
    PersistentCluster cluster;
    cluster.id = cid;
    cluster.type = type;
    cluster.burgers_vector = b_vec;
    cluster.defect_ids = defect_ids;
    cluster.size = static_cast<int32_t>(defect_ids.size());
    cluster.in_cascade_evaluated = in_cascade_eval;
    cluster.is_sft = is_sft_flag;
    cluster.is_faulted = is_faulted_flag;
    cluster.is_rod_311 = is_rod_311_flag;
    cluster.rod_axis = rod_axis_in;

    bool has_b_vec = (b_vec.length() > 0.1 * a0);

    if (is_sft_flag || is_rod_311_flag) {
        cluster.is_loop = false;
        cluster.is_glissile = false;
    } else if (is_loop_flag || (type == DefectType::INTERSTITIAL && cluster.size >= 4 && has_b_vec) || (type == DefectType::VACANCY && has_b_vec)) {
        cluster.is_loop = true;
    } else {
        cluster.is_loop = false;
    }

    if (lattice_type == LatticeType::FCC) {
        double b_half_110 = a0 / std::sqrt(2.0);
        bool is_110_loop = (std::abs(b_vec.length() - b_half_110) < 0.08 * a0);
        bool can_glide = !cluster.is_faulted && !cluster.is_sft && is_110_loop && (cluster.size >= 4 && cluster.size <= 150);
        if (has_explicit_glissile) {
            cluster.is_glissile = explicit_glissile && cluster.is_loop && can_glide;
        } else {
            cluster.is_glissile = cluster.is_loop && can_glide;
        }
    } else if (lattice_type == LatticeType::HCP) {
        double c_eff = get_c0();
        bool is_a_loop = !cluster.is_faulted && (std::abs(b_vec.z) <= 0.25 * c_eff) &&
                         (std::abs(b_vec.length() - a0) < 0.08 * a0);
        bool can_glide = is_a_loop && (cluster.size >= 4 && cluster.size <= 150);
        if (has_explicit_glissile) {
            cluster.is_glissile = explicit_glissile && cluster.is_loop && can_glide;
        } else {
            cluster.is_glissile = cluster.is_loop && can_glide;
        }
    } else if (lattice_type == LatticeType::DIAMOND) {
        // Covalent Diamond-cubic (Si): sessile {111} Frank / 1/2<110> loops (no metallic 1D crowdion loop glide)
        cluster.is_glissile = false;
    } else {
        double b_half_111 = a0 * std::sqrt(3.0) / 2.0;
        bool is_111_loop = (std::abs(b_vec.length() - b_half_111) < 0.065 * a0);
        if (has_explicit_glissile) {
            cluster.is_glissile = explicit_glissile && cluster.is_loop && (cluster.size >= 4 && cluster.size <= 150) && is_111_loop;
        } else {
            cluster.is_glissile = cluster.is_loop && (cluster.size >= 4 && cluster.size <= 150) && is_111_loop;
        }
    }

    for (int32_t did : defect_ids) {
        if (did >= 0 && did < static_cast<int32_t>(defects.size())) {
            defects[did].cluster_id = cid;
        }
    }

    clusters[cid] = cluster;
    recompute_cluster_geometry(cid);
    return cid;
}

void PersistentDefectRegistry::remove_cluster(int32_t cluster_id) {
    if (!clusters.count(cluster_id)) return;
    auto& c = clusters[cluster_id];
    if (c.he_atoms > 0) {
        push_released_he_event(c.centroid, c.he_atoms, false);
        c.he_atoms = 0;
    }
    for (int32_t did : c.defect_ids) {
        if (did >= 0 && did < static_cast<int32_t>(defects.size())) {
            defects[did].cluster_id = -1;
        }
    }
    clusters.erase(cluster_id);
}

void PersistentDefectRegistry::delete_cluster_and_defects(int32_t cluster_id) {
    if (!clusters.count(cluster_id)) return;
    auto& c = clusters[cluster_id];
    if (c.he_atoms > 0) {
        push_released_he_event(c.centroid, c.he_atoms, false);
        c.he_atoms = 0;
    }
    auto defect_ids_copy = c.defect_ids;
    clusters.erase(cluster_id);
    for (int32_t did : defect_ids_copy) {
        remove_defect(did);
    }
}

int64_t PersistentDefectRegistry::count_cluster_he_atoms() const {
    int64_t sum = 0;
    for (const auto& [cid, c] : clusters) {
        (void)cid;
        sum += c.he_atoms;
    }
    for (const auto& ev : released_he_events) {
        sum += ev.count;
    }
    return sum;
}

std::vector<ReleasedHeEvent> PersistentDefectRegistry::drain_released_he_events() {
    std::vector<ReleasedHeEvent> out;
    out.swap(released_he_events);
    return out;
}

void PersistentDefectRegistry::push_released_he_event(const Vector3D& pos, int32_t count, bool to_surface) {
    if (count <= 0) return;
    released_he_events.push_back(ReleasedHeEvent{pos, count, to_surface});
}

double PersistentDefectRegistry::get_atomic_volume_A3() const {
    if (lattice_type == LatticeType::FCC) {
        return (a0 * a0 * a0) / 4.0;
    }
    if (lattice_type == LatticeType::HCP) {
        double c_eff = get_c0();
        return (std::sqrt(3.0) / 4.0) * a0 * a0 * c_eff;
    }
    if (lattice_type == LatticeType::DIAMOND) {
        return (a0 * a0 * a0) / 8.0;
    }
    return (a0 * a0 * a0) / 2.0;
}

int PersistentDefectRegistry::emit_defects_from_cluster(
    int32_t cluster_id,
    int count_to_emit,
    double shell_offset_A,
    const std::function<Vector3D(const Vector3D&)>& apply_bc
) {
    if (!clusters.count(cluster_id) || count_to_emit <= 0) return 0;
    auto& c = clusters[cluster_id];
    int available = static_cast<int>(c.defect_ids.size());
    int n_emit = std::min(count_to_emit, available);
    if (n_emit <= 0) return 0;

    // If emitting leaves <= 1 defect and no trapped He, dissolve the entire cluster into isolated monomers;
    // keep size == 1 alive when he_atoms > 0 (embryonic He_m V_1 bubble)
    bool has_he = (c.he_atoms > 0);
    bool dissolve_all = has_he ? ((available - n_emit) <= 0) : ((available - n_emit) <= 1);
    int detach_count = dissolve_all ? available : n_emit;
    Vector3D center = c.centroid;
    double emit_radius = c.radius + std::max(0.5 * a0, shell_offset_A);

    int emitted = 0;
    for (int i = 0; i < detach_count && !c.defect_ids.empty(); ++i) {
        int32_t did = c.defect_ids.back();
        c.defect_ids.pop_back();
        if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
        auto& d = defects[did];
        if (!d.active) continue;

        d.cluster_id = -1;
        // Move only the thermally emitted defects onto the shell; if dissolving the last monomer, leave it at cluster core
        if (i < n_emit) {
            double golden_phi = 2.39996322972865332 * static_cast<double>(did + i + 1);
            double u_z = -1.0 + 2.0 * (static_cast<double>((static_cast<uint32_t>(did * 2654435761u + i * 1999u)) % 10000u) / 10000.0);
            double sin_th = std::sqrt(std::max(0.0, 1.0 - u_z * u_z));
            Vector3D dir{sin_th * std::cos(golden_phi), sin_th * std::sin(golden_phi), u_z};
            Vector3D new_pos = center + dir * emit_radius;
            if (apply_bc) new_pos = apply_bc(new_pos);

            VoxelKey old_vk = get_voxel_key(d.pos);
            d.pos = new_pos;
            VoxelKey new_vk = get_voxel_key(d.pos);
            if (!(old_vk == new_vk)) {
                auto it = voxel_map.find(old_vk);
                if (it != voxel_map.end()) {
                    auto& vec = it->second;
                    vec.erase(std::remove(vec.begin(), vec.end(), did), vec.end());
                    if (vec.empty()) voxel_map.erase(it);
                }
                voxel_map[new_vk].push_back(did);
            }
            emitted++;
        }
    }

    c.size = static_cast<int32_t>(c.defect_ids.size());
    if (c.size == 0 || (c.size <= 1 && c.he_atoms <= 0)) {
        if (c.he_atoms > 0) {
            push_released_he_event(c.centroid, c.he_atoms, false);
            c.he_atoms = 0;
        }
        for (int32_t rem_did : c.defect_ids) {
            if (rem_did >= 0 && rem_did < static_cast<int32_t>(defects.size())) {
                defects[rem_did].cluster_id = -1;
            }
        }
        clusters.erase(cluster_id);
    } else {
        recompute_cluster_geometry(cluster_id);
    }
    return emitted;
}

double PersistentDefectRegistry::compute_active_damage_depth_A(
    const Vector3D& depth_axis,
    double min_depth_A,
    double quantile
) const {
    std::vector<double> depths;
    depths.reserve(static_cast<size_t>(std::max(0, active_vacancies)));
    for (const auto& d : defects) {
        if (d.active && d.type == DefectType::VACANCY) {
            double x = d.pos.dot(depth_axis);
            if (x > 0.0) depths.push_back(x);
        }
    }
    if (depths.empty()) {
        for (const auto& d : defects) {
            if (d.active) {
                double x = d.pos.dot(depth_axis);
                if (x > 0.0) depths.push_back(x);
            }
        }
    }
    if (depths.empty()) {
        return std::max(min_depth_A, 10.0 * a0);
    }
    double q = std::clamp(quantile, 0.50, 1.0);
    size_t idx = static_cast<size_t>(std::floor(q * static_cast<double>(depths.size() - 1)));
    std::nth_element(depths.begin(), depths.begin() + idx, depths.end());
    double d_q = depths[idx];
    return std::max({min_depth_A, 10.0 * a0, d_q + 2.0 * a0});
}

void PersistentDefectRegistry::shrink_cluster(int32_t cluster_id, int defects_to_remove) {
    if (!clusters.count(cluster_id) || defects_to_remove <= 0) return;
    auto& c = clusters[cluster_id];
    int count = std::min(defects_to_remove, static_cast<int>(c.defect_ids.size()));

    for (int i = 0; i < count; ++i) {
        int32_t did = c.defect_ids.back();
        c.defect_ids.pop_back();
        remove_defect(did);
    }
    c.size = static_cast<int32_t>(c.defect_ids.size());
    if (c.size == 0) {
        if (c.he_atoms > 0) {
            push_released_he_event(c.centroid, c.he_atoms, false);
            c.he_atoms = 0;
        }
        clusters.erase(cluster_id);
    } else {
        recompute_cluster_geometry(cluster_id);
    }
}

void PersistentDefectRegistry::absorb_into_cluster(int32_t cluster_id, const std::vector<int32_t>& new_defect_ids) {
    if (!clusters.count(cluster_id) || new_defect_ids.empty()) return;
    auto& c = clusters[cluster_id];
    Vector3D anchor = c.centroid;
    if (!c.defect_ids.empty()) {
        int32_t first_did = c.defect_ids[0];
        if (first_did >= 0 && first_did < static_cast<int32_t>(defects.size()) && defects[first_did].active) {
            anchor = defects[first_did].pos;
        }
    }
    for (int32_t did : new_defect_ids) {
        if (did >= 0 && did < static_cast<int32_t>(defects.size())) {
            auto& d = defects[did];
            if (!d.active) continue;
            VoxelKey old_vk = get_voxel_key(d.pos);
            double off_x = ((did % 7) - 3) * 0.08 * a0;
            double off_y = (((did / 7) % 7) - 3) * 0.08 * a0;
            double off_z = (((did / 49) % 7) - 3) * 0.08 * a0;
            d.pos = anchor + Vector3D{off_x, off_y, off_z};
            VoxelKey new_vk = get_voxel_key(d.pos);
            if (!(old_vk == new_vk)) {
                auto it = voxel_map.find(old_vk);
                if (it != voxel_map.end()) {
                    auto& vec = it->second;
                    vec.erase(std::remove(vec.begin(), vec.end(), did), vec.end());
                    if (vec.empty()) voxel_map.erase(it);
                }
                voxel_map[new_vk].push_back(did);
            }
            d.cluster_id = cluster_id;
            c.defect_ids.push_back(did);
        }
    }
    c.size = static_cast<int32_t>(c.defect_ids.size());
    recompute_cluster_geometry(cluster_id);
}

void PersistentDefectRegistry::translate_cluster(int32_t cluster_id, const Vector3D& disp, const std::function<Vector3D(const Vector3D&)>& apply_bc) {
    if (!clusters.count(cluster_id)) return;
    auto& c = clusters[cluster_id];
    for (int32_t did : c.defect_ids) {
        if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
        auto& d = defects[did];
        if (!d.active) continue;

        VoxelKey old_vk = get_voxel_key(d.pos);
        Vector3D new_pos = d.pos + disp;
        if (apply_bc) new_pos = apply_bc(new_pos);
        d.pos = new_pos;
        VoxelKey new_vk = get_voxel_key(d.pos);

        if (!(old_vk == new_vk)) {
            auto it = voxel_map.find(old_vk);
            if (it != voxel_map.end()) {
                auto& vec = it->second;
                vec.erase(std::remove(vec.begin(), vec.end(), did), vec.end());
                if (vec.empty()) voxel_map.erase(it);
            }
            voxel_map[new_vk].push_back(did);
        }
    }
    recompute_cluster_geometry(cluster_id);
}

void PersistentDefectRegistry::recompute_cluster_geometry(int32_t cluster_id) {
    if (!clusters.count(cluster_id)) return;
    auto& c = clusters[cluster_id];
    if (c.defect_ids.empty()) {
        c.size = 0;
        c.radius = 0.0;
        return;
    }

    Vector3D sum_pos{0, 0, 0};
    int count = 0;
    for (int32_t did : c.defect_ids) {
        if (did >= 0 && did < static_cast<int32_t>(defects.size()) && defects[did].active) {
            sum_pos += defects[did].pos;
            count++;
        }
    }

    if (count == 0) return;
    c.centroid = sum_pos / static_cast<double>(count);
    c.size = count;

    double max_dist_sq = 0.0;
    for (int32_t did : c.defect_ids) {
        if (did >= 0 && did < static_cast<int32_t>(defects.size()) && defects[did].active) {
            double d2 = (defects[did].pos - c.centroid).length_squared();
            if (d2 > max_dist_sq) max_dist_sq = d2;
        }
    }
    if (c.size < 4) {
        c.is_glissile = false;
        c.is_sft = false;
        c.is_faulted = false;
        c.is_rod_311 = false;
        c.rod_length_A = 0.0;
        if (c.type == DefectType::VACANCY) {
            c.is_loop = false;
            c.burgers_vector = {0.0, 0.0, 0.0};
        } else {
            c.is_loop = false;
        }
    } else if (c.size > 150) {
        c.is_glissile = false;
    }

    if (c.size < 6 && c.is_sft) {
        c.is_sft = false;
        c.is_faulted = false;
    }
    if (c.size < 8 && c.is_rod_311) {
        c.is_rod_311 = false;
        c.is_faulted = false;
        c.rod_length_A = 0.0;
        c.burgers_vector = {0.0, 0.0, 0.0};
    }

    double atomic_vol = get_atomic_volume_A3();
    if (c.is_sft) {
        // Tetrahedron circumradius: r_SFT = (sqrt(6)/8) * a0 * sqrt(S_V)
        double r_sft = (std::sqrt(6.0) / 8.0) * a0 * std::sqrt(static_cast<double>(c.size));
        c.radius = std::max(r_sft, 0.5 * a0);
        c.rod_length_A = 0.0;
    } else if (c.is_rod_311) {
        // Takeda {311} 1D rod-like interstitial defect elongated along <110> with b = 0.042*a0*<116> (|b| ~ 1.406 A in Si)
        double d_nn = a0 * std::sqrt(3.0) / 4.0;
        double b_mag = (c.burgers_vector.length() > 0.05 * a0) ? c.burgers_vector.length() : (0.042 * std::sqrt(38.0) * a0);
        double w_rod = 2.0 * d_nn; // ~4.70 A ribbon width (~2-3 <110> interstitial chains)
        double l_rod = std::max(w_rod, (static_cast<double>(c.size) * atomic_vol) / (b_mag * w_rod));
        c.rod_length_A = l_rod;
        // Prolate-spheroid electrostatic/diffusive capture radius: R_eff = (L/2) / ln(2L/W)
        double sphere_radius = std::cbrt((3.0 * static_cast<double>(c.size) * atomic_vol) / (4.0 * M_PI));
        double r_prolate = (l_rod > 1.5 * w_rod)
                         ? (0.5 * l_rod / std::log((2.0 * l_rod) / w_rod))
                         : sphere_radius;
        c.radius = std::max({r_prolate, sphere_radius, 0.5 * d_nn});
    } else if (c.is_loop) {
        c.rod_length_A = 0.0;
        double b_mag = c.burgers_vector.length();
        if (b_mag < 0.1 * a0) {
            if (lattice_type == LatticeType::FCC || lattice_type == LatticeType::DIAMOND) {
                b_mag = c.is_faulted ? (a0 / std::sqrt(3.0)) : (a0 / std::sqrt(2.0));
            } else if (lattice_type == LatticeType::HCP) {
                double c_eff = get_c0();
                b_mag = c.is_faulted ? std::sqrt((a0 * a0) / 3.0 + 0.25 * c_eff * c_eff) : a0;
            } else {
                b_mag = a0 * std::sqrt(3.0) / 2.0;
            }
        }
        double disc_radius = std::sqrt((c.size * atomic_vol) / (M_PI * b_mag));
        c.radius = std::max(disc_radius, 0.5 * a0);
    } else {
        double sphere_radius = std::cbrt((3.0 * c.size * atomic_vol) / (4.0 * M_PI));
        c.radius = std::max(std::sqrt(max_dist_sq), sphere_radius);
    }
}

std::pair<int, int> PersistentDefectRegistry::apply_athermal_recombination(
    std::vector<PersistentDefect>& new_defects, 
    double srv_radius,
    const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp
) {
    int recombined_i = 0;
    int recombined_v = 0;
    double srv_r2 = srv_radius * srv_radius;

    // 1. New interstitials searching for pre-existing vacancies
    for (auto& n_i : new_defects) {
        if (!n_i.active || n_i.type != DefectType::INTERSTITIAL) continue;
        int32_t target_v_id = find_nearest_defect(n_i.pos, srv_radius, DefectType::VACANCY, min_disp);
        if (target_v_id >= 0) {
            remove_defect(target_v_id);
            n_i.active = false;
            recombined_i++;
        }
    }

    // 2. New vacancies searching for pre-existing interstitials
    for (auto& n_v : new_defects) {
        if (!n_v.active || n_v.type != DefectType::VACANCY) continue;
        int32_t target_i_id = find_nearest_defect(n_v.pos, srv_radius, DefectType::INTERSTITIAL, min_disp);
        if (target_i_id >= 0) {
            remove_defect(target_i_id);
            n_v.active = false;
            recombined_v++;
        }
    }

    return {recombined_i, recombined_v};
}

std::vector<int32_t> PersistentDefectRegistry::find_defects_in_sphere(
    const Vector3D& center, 
    double radius, 
    DefectType filter_type, 
    bool active_only,
    const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp
) const {
    std::vector<int32_t> result;
    if (active_only) {
        if (filter_type == DefectType::VACANCY && active_vacancies <= 0) return result;
        if (filter_type == DefectType::INTERSTITIAL && active_interstitials <= 0) return result;
    }
    double r2 = radius * radius;
    int search_voxels = static_cast<int>(std::ceil(radius / voxel_size));
    // Sparse fallback: avoid O((2R/dx)^3) empty voxel probing when search cube exceeds occupied voxels
    const double cube_cells = std::pow(2.0 * static_cast<double>(search_voxels) + 1.0, 3.0);
    if (search_voxels > 12 || cube_cells > static_cast<double>(voxel_map.size()) * 2.0) {
        for (const auto& [vk, id_list] : voxel_map) {
            (void)vk;
            for (int32_t did : id_list) {
                if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
                const auto& d = defects[did];
                if (active_only && !d.active) continue;
                if (d.type != filter_type) continue;

                Vector3D disp = min_disp ? min_disp(center, d.pos) : (d.pos - center);
                if (disp.length_squared() <= r2) {
                    result.push_back(did);
                }
            }
        }
        return result;
    }

    VoxelKey base_vk = get_voxel_key(center);
    for (int dx = -search_voxels; dx <= search_voxels; ++dx) {
        for (int dy = -search_voxels; dy <= search_voxels; ++dy) {
            for (int dz = -search_voxels; dz <= search_voxels; ++dz) {
                VoxelKey cur_vk{base_vk.x + dx, base_vk.y + dy, base_vk.z + dz};
                auto it = voxel_map.find(cur_vk);
                if (it == voxel_map.end()) continue;

                for (int32_t did : it->second) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
                    const auto& d = defects[did];
                    if (active_only && !d.active) continue;
                    if (d.type != filter_type) continue;

                    Vector3D disp = min_disp ? min_disp(center, d.pos) : (d.pos - center);
                    if (disp.length_squared() <= r2) {
                        result.push_back(did);
                    }
                }
            }
        }
    }
    return result;
}

int32_t PersistentDefectRegistry::find_nearest_defect(
    const Vector3D& pos, 
    double max_radius, 
    DefectType filter_type,
    const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp
) const {
    if (filter_type == DefectType::VACANCY && active_vacancies <= 0) return -1;
    if (filter_type == DefectType::INTERSTITIAL && active_interstitials <= 0) return -1;

    double best_dist_sq = max_radius * max_radius;
    int32_t best_id = -1;
    int search_voxels = static_cast<int>(std::ceil(max_radius / voxel_size));
    // Sparse fallback: avoid O((2R/dx)^3) billions of empty hash lookups for large capture radii (e.g. 1000*a0)
    const double cube_cells = std::pow(2.0 * static_cast<double>(search_voxels) + 1.0, 3.0);
    if (search_voxels > 12 || cube_cells > static_cast<double>(voxel_map.size()) * 2.0) {
        for (const auto& [vk, id_list] : voxel_map) {
            (void)vk;
            for (int32_t did : id_list) {
                if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
                const auto& d = defects[did];
                if (!d.active || d.type != filter_type) continue;

                Vector3D disp = min_disp ? min_disp(pos, d.pos) : (d.pos - pos);
                double d2 = disp.length_squared();
                if (d2 < best_dist_sq) {
                    best_dist_sq = d2;
                    best_id = did;
                }
            }
        }
        return best_id;
    }

    VoxelKey base_vk = get_voxel_key(pos);
    for (int dx = -search_voxels; dx <= search_voxels; ++dx) {
        for (int dy = -search_voxels; dy <= search_voxels; ++dy) {
            for (int dz = -search_voxels; dz <= search_voxels; ++dz) {
                VoxelKey cur_vk{base_vk.x + dx, base_vk.y + dy, base_vk.z + dz};
                auto it = voxel_map.find(cur_vk);
                if (it == voxel_map.end()) continue;

                for (int32_t did : it->second) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
                    const auto& d = defects[did];
                    if (!d.active || d.type != filter_type) continue;

                    Vector3D disp = min_disp ? min_disp(pos, d.pos) : (d.pos - pos);
                    double d2 = disp.length_squared();
                    if (d2 < best_dist_sq) {
                        best_dist_sq = d2;
                        best_id = did;
                    }
                }
            }
        }
    }
    return best_id;
}

std::vector<int32_t> PersistentDefectRegistry::find_clusters_in_sphere(
    const Vector3D& center, 
    double radius, 
    DefectType filter_type,
    const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp
) const {
    std::vector<int32_t> result;
    for (const auto& [cid, c] : clusters) {
        if (c.size <= 0 || c.type != filter_type) continue;
        Vector3D disp = min_disp ? min_disp(center, c.centroid) : (c.centroid - center);
        double dist = disp.length();
        if (dist <= radius + c.radius) {
            result.push_back(cid);
        }
    }
    return result;
}

bool PersistentDefectRegistry::has_vacancy_at(const Vector3D& pos, double tol) const {
    if (active_vacancies <= 0) return false;
    const double tol_sq = tol * tol;
    VoxelKey vk = get_voxel_key(pos);
    // Check current voxel and 1-voxel neighborhood if near boundary
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                auto it = voxel_map.find(VoxelKey{vk.x + dx, vk.y + dy, vk.z + dz});
                if (it == voxel_map.end()) continue;
                for (int32_t did : it->second) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
                    const auto& d = defects[did];
                    if (d.active && d.type == DefectType::VACANCY) {
                        if ((d.pos - pos).length_squared() <= tol_sq) {
                            return true;
                        }
                    }
                }
            }
        }
    }
    return false;
}

double PersistentDefectRegistry::get_static_strain_variance(const Vector3D& pos) const {
    if (clusters.empty()) return 0.0;
    // Quaglieri-Hobler static strain displacement variance induced by dislocation loops:
    // u_static^2(r) = alpha_disl * sum_j (|b_j| * r_d,j^2) / (|r - c_j|^2 + a0^2)
    const double alpha_disl = 0.15;
    const double a0_sq = a0 * a0;
    const double cutoff_sq = (25.0 * a0) * (25.0 * a0);
    double u_stat_sq = 0.0;

    for (const auto& [cid, c] : clusters) {
        if (c.size < 4 || c.radius <= 0.0) continue;
        double d2 = (pos - c.centroid).length_squared();
        if (d2 > cutoff_sq) continue;
        double b_mag = (c.burgers_vector.length() > 1e-3) ? c.burgers_vector.length() : (0.866 * a0);
        u_stat_sq += alpha_disl * (b_mag * c.radius * c.radius) / (d2 + a0_sq);
    }
    return std::min(u_stat_sq, 0.25 * a0_sq);
}

void PersistentDefectRegistry::query_interstitials_in_box(
    const Vector3D& center,
    double half_span,
    std::vector<Vector3D>& out_positions
) const {
    if (active_interstitials <= 0) return;
    int sv = std::max(1, static_cast<int>(std::ceil(half_span / voxel_size)));
    VoxelKey vk = get_voxel_key(center);
    for (int dx = -sv; dx <= sv; ++dx) {
        for (int dy = -sv; dy <= sv; ++dy) {
            for (int dz = -sv; dz <= sv; ++dz) {
                auto it = voxel_map.find(VoxelKey{vk.x + dx, vk.y + dy, vk.z + dz});
                if (it == voxel_map.end()) continue;
                for (int32_t did : it->second) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
                    const auto& d = defects[did];
                    if (d.active && d.type == DefectType::INTERSTITIAL) {
                        out_positions.push_back(d.pos);
                    }
                }
            }
        }
    }
}

void PersistentDefectRegistry::perform_cluster_analysis(double connectivity_radius, bool allow_new_vac_clusters) {
    auto old_clusters = clusters;
    std::unordered_set<int32_t> visited;
    std::unordered_set<int32_t> consumed_old_he;
    clusters.clear();
    next_cluster_id = 0;

    static const Vector3D b110_dirs[6] = {
        { 1.0,  1.0,  0.0},
        { 1.0, -1.0,  0.0},
        { 1.0,  0.0,  1.0},
        { 1.0,  0.0, -1.0},
        { 0.0,  1.0,  1.0},
        { 0.0,  1.0, -1.0}
    };
    static const Vector3D b111_dirs[4] = {
        { 1.0,  1.0,  1.0},
        {-1.0,  1.0,  1.0},
        { 1.0, -1.0,  1.0},
        { 1.0,  1.0, -1.0}
    };
    static const Vector3D b100_dirs[3] = {
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0}
    };

    for (size_t i = 0; i < defects.size(); ++i) {
        int32_t did = static_cast<int32_t>(i);
        if (!defects[did].active || visited.count(did)) continue;

        DefectType target_type = defects[did].type;
        if (!allow_new_vac_clusters && target_type == DefectType::VACANCY && defects[did].cluster_id < 0) {
            visited.insert(did);
            continue;
        }
        std::vector<int32_t> cluster_members;
        std::queue<int32_t> q;

        visited.insert(did);
        q.push(did);

        while (!q.empty()) {
            int32_t cur = q.front();
            q.pop();
            cluster_members.push_back(cur);

            std::vector<int32_t> neighbors = find_defects_in_sphere(defects[cur].pos, connectivity_radius, target_type);
            for (int32_t nid : neighbors) {
                if (!allow_new_vac_clusters && target_type == DefectType::VACANCY && defects[nid].cluster_id < 0) {
                    continue;
                }
                if (!visited.count(nid)) {
                    visited.insert(nid);
                    q.push(nid);
                }
            }
        }

        // Sum trapped He & preserve GB lenticular anchor inherited from any pre-existing bubble/vacancy clusters
        int32_t inherited_he = 0;
        double inherited_p_gpa = 0.0;
        int32_t best_gb_anc_cid = -1;
        int32_t best_gb_anc_size = -1;
        for (int32_t mdid : cluster_members) {
            int32_t ocid = defects[mdid].cluster_id;
            if (ocid >= 0 && old_clusters.count(ocid)) {
                const auto& oc = old_clusters.at(ocid);
                if (oc.type == target_type && oc.is_gb_bubble && oc.size > best_gb_anc_size) {
                    best_gb_anc_size = oc.size;
                    best_gb_anc_cid = ocid;
                }
                if (!consumed_old_he.count(ocid) && oc.type == target_type && oc.he_atoms > 0) {
                    inherited_he += oc.he_atoms;
                    inherited_p_gpa = std::max(inherited_p_gpa, oc.bubble_pressure_GPa);
                    consumed_old_he.insert(ocid);
                }
            }
        }

        if (cluster_members.size() >= 2 || (target_type == DefectType::VACANCY && inherited_he > 0)) {
            int32_t best_old_cid = -1;
            int32_t best_old_size = -1;
            for (int32_t mdid : cluster_members) {
                int32_t ocid = defects[mdid].cluster_id;
                if (ocid >= 0 && old_clusters.count(ocid)) {
                    const auto& oc = old_clusters.at(ocid);
                    if (oc.type == target_type && oc.size > best_old_size) {
                        best_old_size = oc.size;
                        best_old_cid = ocid;
                    }
                }
            }

            Vector3D b_vec{0, 0, 0};
            bool is_loop_flag = false;
            bool has_explicit_gliss = false;
            bool explicit_gliss = false;
            bool in_casc_eval = false;
            bool is_sft_flag = false;
            bool is_faulted_flag = false;
            bool is_rod_311_flag = false;
            Vector3D rod_axis_vec{0, 0, 0};

            if (best_old_cid >= 0) {
                const auto& anc = old_clusters.at(best_old_cid);
                b_vec = anc.burgers_vector;
                is_loop_flag = anc.is_loop;
                in_casc_eval = anc.in_cascade_evaluated;
                is_sft_flag = anc.is_sft;
                is_faulted_flag = anc.is_faulted;
                is_rod_311_flag = anc.is_rod_311;
                rod_axis_vec = anc.rod_axis;
                if (anc.size >= 4) {
                    has_explicit_gliss = true;
                    explicit_gliss = anc.is_glissile;
                }
            }

            if (target_type == DefectType::INTERSTITIAL) {
                // Canonical Takeda {311} variants: b = 0.042*a0*<116> paired with orthogonal <110> rod elongation axis
                static const Vector3D b116_dirs[12] = {
                    { 1.0,  1.0,  6.0}, { 1.0, -1.0,  6.0}, {-1.0,  1.0,  6.0}, { 1.0,  1.0, -6.0},
                    { 1.0,  6.0,  1.0}, { 1.0,  6.0, -1.0}, {-1.0,  6.0,  1.0}, { 1.0, -6.0,  1.0},
                    { 6.0,  1.0,  1.0}, { 6.0,  1.0, -1.0}, { 6.0, -1.0,  1.0}, {-6.0,  1.0,  1.0}
                };
                static const Vector3D rod110_axes[12] = {
                    { 1.0, -1.0,  0.0}, { 1.0,  1.0,  0.0}, { 1.0,  1.0,  0.0}, { 1.0, -1.0,  0.0},
                    { 1.0,  0.0, -1.0}, { 1.0,  0.0,  1.0}, { 1.0,  0.0,  1.0}, { 1.0,  0.0, -1.0},
                    { 0.0,  1.0, -1.0}, { 0.0,  1.0,  1.0}, { 0.0,  1.0,  1.0}, { 0.0,  1.0, -1.0}
                };

                if (lattice_type == LatticeType::DIAMOND) {
                    uint32_t h = static_cast<uint32_t>(cluster_members[0]) * 2654435761u;
                    if (cluster_members.size() >= 100) {
                        // Large EOR interstitial clusters (>= 100 I) transition into sessile {111} Frank or 1/2<110> perfect loops
                        if (!is_loop_flag || is_rod_311_flag || b_vec.length() < 0.35 * a0) {
                            bool make_frank = ((h % 100u) < 65u);
                            if (make_frank) {
                                b_vec = b111_dirs[h % 4u].normalized() * (a0 / std::sqrt(3.0));
                                is_faulted_flag = true;
                            } else {
                                b_vec = b110_dirs[h % 6u].normalized() * (a0 / std::sqrt(2.0));
                                is_faulted_flag = false;
                            }
                        }
                        is_loop_flag = true;
                        is_rod_311_flag = false;
                        rod_axis_vec = {0.0, 0.0, 0.0};
                    } else if (cluster_members.size() >= 8) {
                        // Preserve already-unfaulted loops; otherwise form Takeda {311} rod-like interstitial defect
                        if (!is_loop_flag) {
                            if (!is_rod_311_flag || b_vec.length() < 0.05 * a0) {
                                uint32_t v_idx = h % 12u;
                                b_vec = b116_dirs[v_idx] * (0.042 * a0); // |b| = 0.042 * sqrt(38) * a0 ~ 1.406 A in Si
                                rod_axis_vec = rod110_axes[v_idx].normalized();
                            }
                            is_rod_311_flag = true;
                            is_faulted_flag = true;
                            is_loop_flag = false;
                        }
                    } else {
                        is_loop_flag = false;
                        is_rod_311_flag = false;
                        is_faulted_flag = false;
                        b_vec = {0.0, 0.0, 0.0};
                        rod_axis_vec = {0.0, 0.0, 0.0};
                    }
                    has_explicit_gliss = true;
                    explicit_gliss = false;
                } else if (b_vec.length() < 0.1 * a0) {
                    uint32_t h = static_cast<uint32_t>(cluster_members[0]) * 2654435761u;
                    if (lattice_type == LatticeType::FCC) {
                        double p_gliss = (stacking_fault_energy_mJ_m2 - 20.0) / 150.0;
                        if (p_gliss < 0.10) p_gliss = 0.10;
                        if (p_gliss > 0.85) p_gliss = 0.85;

                        double roll = static_cast<double>(h % 10000u) / 10000.0;
                        if (roll < p_gliss) {
                            // Perfect glissile 1/2<110> loop
                            b_vec = b110_dirs[h % 6u].normalized() * (a0 / std::sqrt(2.0));
                            is_loop_flag = true;
                            is_faulted_flag = false;
                            has_explicit_gliss = true;
                            explicit_gliss = (cluster_members.size() >= 4 && cluster_members.size() <= 150);
                        } else {
                            // Sessile faulted 1/3<111> Frank loop
                            b_vec = b111_dirs[h % 4u].normalized() * (a0 / std::sqrt(3.0));
                            is_loop_flag = true;
                            is_faulted_flag = true;
                            has_explicit_gliss = true;
                            explicit_gliss = false;
                        }
                    } else if (lattice_type == LatticeType::HCP) {
                        // HCP interstitial clusters: <a>-type 1/3<11-20> prismatic loops (glissile in basal plane)
                        static const Vector3D b_hcp_a_dirs[3] = {
                            { 1.0, 0.0, 0.0 },
                            { 0.5, 0.8660254037844386, 0.0 },
                            {-0.5, 0.8660254037844386, 0.0 }
                        };
                        b_vec = b_hcp_a_dirs[h % 3u] * a0;
                        is_loop_flag = (cluster_members.size() >= 4);
                        is_faulted_flag = false;
                        has_explicit_gliss = true;
                        explicit_gliss = (cluster_members.size() >= 4 && cluster_members.size() <= 150);
                    } else {
                        if (cluster_members.size() >= 15 && (h % 100u) < 15u) {
                            b_vec = b100_dirs[h % 3u] * a0;
                        } else {
                            b_vec = b111_dirs[h % 4u].normalized() * (a0 * std::sqrt(3.0) / 2.0);
                        }
                    }
                }
                if (cluster_members.size() >= 4 && lattice_type != LatticeType::DIAMOND) {
                    is_loop_flag = true;
                }
            }

            int32_t new_cid = create_cluster(target_type, cluster_members, b_vec, is_loop_flag, has_explicit_gliss, explicit_gliss, in_casc_eval, is_sft_flag, is_faulted_flag, is_rod_311_flag, rod_axis_vec);
            if (new_cid >= 0 && best_gb_anc_cid >= 0 && old_clusters.count(best_gb_anc_cid)) {
                const auto& gba = old_clusters.at(best_gb_anc_cid);
                auto& nc = clusters[new_cid];
                nc.is_gb_bubble = true;
                nc.gb_patch_id = gba.gb_patch_id;
                nc.gb_grain_i = gba.gb_grain_i;
                nc.gb_grain_j = gba.gb_grain_j;
                nc.gb_normal = gba.gb_normal;
                nc.gb_dihedral_rad = gba.gb_dihedral_rad;
                nc.lens_a_A = gba.lens_a_A;
                nc.lens_c_A = gba.lens_c_A;
            }
            if (new_cid >= 0 && inherited_he > 0) {
                auto& nc = clusters[new_cid];
                nc.he_atoms = inherited_he;
                nc.bubble_pressure_GPa = inherited_p_gpa;
                nc.is_loop = false;
                nc.is_glissile = false;
            }
        } else {
            defects[did].cluster_id = -1;
        }
    }

    // Safety net: any old bubble whose members all became inactive releases its He cleanly (zero leakage)
    for (const auto& [ocid, oc] : old_clusters) {
        if (oc.he_atoms > 0 && !consumed_old_he.count(ocid)) {
            push_released_he_event(oc.centroid, oc.he_atoms, false);
        }
    }
}

SurfaceSweepResult PersistentDefectRegistry::sweep_defects_above_surface(
    const std::function<double(const Vector3D&)>& depth_below_surface_fn
) {
    SurfaceSweepResult res;
    if (!depth_below_surface_fn) return res;

    std::vector<int32_t> to_sweep;
    for (const auto& d : defects) {
        if (!d.active) continue;
        if (depth_below_surface_fn(d.pos) < 0.0) {
            to_sweep.push_back(d.id);
        }
    }
    if (to_sweep.empty()) return res;

    std::unordered_set<int32_t> touched_clusters;
    for (int32_t did : to_sweep) {
        if (did < 0 || did >= static_cast<int32_t>(defects.size())) continue;
        const auto& d = defects[did];
        if (!d.active) continue;
        DefectType dtype = d.type;
        Vector3D dpos = d.pos;
        if (d.cluster_id >= 0) touched_clusters.insert(d.cluster_id);

        size_t rel_before = released_he_events.size();
        remove_defect(did);
        if (released_he_events.size() > rel_before) {
            for (size_t k = rel_before; k < released_he_events.size(); ++k) {
                res.swept_he_atoms += released_he_events[k].count;
            }
            released_he_events.resize(rel_before);
        }
        if (dtype == DefectType::VACANCY) {
            surface_absorbed_vacancies++;
            res.swept_vacancies++;
            res.swept_vac_positions.push_back(dpos);
        } else {
            surface_absorbed_interstitials++;
            res.swept_interstitials++;
            res.swept_sia_positions.push_back(dpos);
        }
    }

    dissolve_lone_monomer_clusters(std::vector<int32_t>(touched_clusters.begin(), touched_clusters.end()));

    return res;
}

void PersistentDefectRegistry::dissolve_lone_monomer_clusters(const std::vector<int32_t>& touched_cids) {
    for (int32_t cid : touched_cids) {
        auto it = clusters.find(cid);
        if (it != clusters.end() && (it->second.size == 0 || (it->second.size <= 1 && it->second.he_atoms <= 0))) {
            if (it->second.he_atoms > 0) {
                push_released_he_event(it->second.centroid, it->second.he_atoms, false);
            }
            for (int32_t rem_did : it->second.defect_ids) {
                if (rem_did >= 0 && rem_did < static_cast<int32_t>(defects.size())) {
                    defects[rem_did].cluster_id = -1;
                }
            }
            clusters.erase(it);
        }
    }
}

bool PersistentDefectRegistry::assert_open_surface_mass_conservation(
    int64_t gb_v_abs,
    int64_t gb_i_abs,
    int64_t am_v_abs,
    int64_t am_i_abs
) const {
    int64_t total_v = static_cast<int64_t>(active_vacancies) + gb_v_abs + am_v_abs;
    int64_t total_i = static_cast<int64_t>(active_interstitials) + gb_i_abs + am_i_abs;
    int64_t net_surface_rhs = sputtered_atoms + surface_absorbed_interstitials - surface_absorbed_vacancies;
    return (total_v - total_i) == net_surface_rhs;
}

void PersistentDefectRegistry::export_to_file(const std::string& filename) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;

    out << "DEFECTS " << active_vacancies + active_interstitials << "\n";
    for (const auto& d : defects) {
        if (!d.active) continue;
        out << d.id << " " << static_cast<int>(d.type) << " " << d.pos.x << " " << d.pos.y << " " << d.pos.z << " " << d.cluster_id << " " << d.creation_dpa << "\n";
    }

    out << "CLUSTERS " << clusters.size() << "\n";
    for (const auto& [cid, c] : clusters) {
        out << c.id << " " << static_cast<int>(c.type) << " " << c.size << " " << c.centroid.x << " " << c.centroid.y << " " << c.centroid.z << " " << c.radius << " " << static_cast<int>(c.is_loop) << " " << static_cast<int>(c.is_glissile) << " " << c.burgers_vector.x << " " << c.burgers_vector.y << " " << c.burgers_vector.z << " " << static_cast<int>(c.is_sft) << " " << static_cast<int>(c.is_faulted) << "\n";
    }

    out << "LEDGER " << sputtered_atoms << " " << surface_absorbed_interstitials << " "
        << surface_absorbed_vacancies << " " << implanted_ions << " " << backscattered_ions << "\n";
    out << "IMPLANTED " << implanted_records.size() << "\n";
    for (const auto& rec : implanted_records) {
        out << rec.ion_index << " " << rec.Z << " " << rec.M << " "
            << rec.pos.x << " " << rec.pos.y << " " << rec.pos.z << " "
            << rec.depth_A << " " << rec.final_E_eV << "\n";
    }
}

void PersistentDefectRegistry::export_ovito_defect_table(
    const std::string& filename,
    const PolyCrystalTopology* topology,
    const Vector3D& depth_axis,
    const AmorphizationField* amorph_field
) const {
    std::ofstream out(filename);
    if (!out.is_open()) return;

    std::string lat_str = (lattice_type == LatticeType::FCC) ? "FCC" :
                          (lattice_type == LatticeType::HCP) ? "HCP" :
                          (lattice_type == LatticeType::DIAMOND) ? "DIAMOND" : "BCC";
    out << "META lattice_type " << lat_str << " a0 " << std::fixed << std::setprecision(6) << a0
        << " active_V " << active_vacancies << " active_I " << active_interstitials
        << " num_clusters " << clusters.size()
        << " sputtered " << sputtered_atoms
        << " surf_I " << surface_absorbed_interstitials
        << " surf_V " << surface_absorbed_vacancies
        << " implanted " << implanted_ions
        << " backscattered " << backscattered_ions
        << " has_amorph " << (amorph_field ? 1 : 0) << "\n";
    out << "U_AXIS " << std::fixed << std::setprecision(6)
        << depth_axis.x << " " << depth_axis.y << " " << depth_axis.z << "\n";

    if (topology != nullptr) {
        Vector3D bs = topology->get_box_start();
        Vector3D be = topology->get_box_end();
        out << "BOX " << std::fixed << std::setprecision(6)
            << bs.x << " " << bs.y << " " << bs.z << " "
            << be.x << " " << be.y << " " << be.z << "\n";
    }

    out << "# DEFECT_COLUMNS: id type(0=V,1=I) x y z cluster_id grain_id creation_dpa local_fa\n";
    out << "DEFECTS " << active_vacancies + active_interstitials << "\n";
    for (const auto& d : defects) {
        if (!d.active) continue;
        int gid = -1;
        if (topology != nullptr) {
            Vector3D qpos = d.pos;
            if (qpos.x < topology->get_box_start().x) qpos.x = topology->get_box_start().x + 1e-6;
            gid = static_cast<int>(topology->get_voxel_at(qpos).grain_id);
        }
        double local_fa = amorph_field ? amorph_field->get_fraction_trilinear(d.pos) : 0.0;
        out << d.id << " " << static_cast<int>(d.type) << " "
            << std::fixed << std::setprecision(6)
            << d.pos.x << " " << d.pos.y << " " << d.pos.z << " "
            << d.cluster_id << " " << gid << " " << d.creation_dpa << " "
            << std::setprecision(4) << local_fa << "\n";
    }

    out << "# CLUSTER_COLUMNS: id type(0=V,1=I) size cx cy cz radius is_loop is_glissile bx by bz is_sft is_faulted grain_id is_rod_311 rx ry rz rod_length_A local_fa he_atoms bubble_pressure_GPa\n";
    out << "CLUSTERS " << clusters.size() << "\n";
    for (const auto& [cid, c] : clusters) {
        if (c.size <= 0) continue;
        int gid = -1;
        if (topology != nullptr) {
            Vector3D qpos = c.centroid;
            if (qpos.x < topology->get_box_start().x) qpos.x = topology->get_box_start().x + 1e-6;
            gid = static_cast<int>(topology->get_voxel_at(qpos).grain_id);
        }
        double local_fa = amorph_field ? amorph_field->get_fraction_trilinear(c.centroid) : 0.0;
        out << c.id << " " << static_cast<int>(c.type) << " " << c.size << " "
            << std::fixed << std::setprecision(6)
            << c.centroid.x << " " << c.centroid.y << " " << c.centroid.z << " "
            << c.radius << " " << static_cast<int>(c.is_loop) << " " << static_cast<int>(c.is_glissile) << " "
            << c.burgers_vector.x << " " << c.burgers_vector.y << " " << c.burgers_vector.z << " "
            << static_cast<int>(c.is_sft) << " " << static_cast<int>(c.is_faulted) << " "
            << gid << " " << static_cast<int>(c.is_rod_311) << " "
            << c.rod_axis.x << " " << c.rod_axis.y << " " << c.rod_axis.z << " "
            << c.rod_length_A << " " << std::setprecision(4) << local_fa << " "
            << c.he_atoms << " " << std::setprecision(4) << c.bubble_pressure_GPa << "\n";
    }

    if (!implanted_records.empty()) {
        out << "# IMPLANTED_COLUMNS: ion_index Z x y z depth_A local_fa\n";
        out << "IMPLANTED " << implanted_records.size() << "\n";
        for (const auto& rec : implanted_records) {
            double local_fa = amorph_field ? amorph_field->get_fraction_trilinear(rec.pos) : 0.0;
            out << rec.ion_index << " " << rec.Z << " "
                << std::fixed << std::setprecision(6)
                << rec.pos.x << " " << rec.pos.y << " " << rec.pos.z << " "
                << rec.depth_A << " " << std::setprecision(4) << local_fa << "\n";
        }
    }
}

bool PersistentDefectRegistry::import_from_file(const std::string& filename) {
    std::ifstream in(filename);
    if (!in.is_open()) return false;

    clear();
    std::string tag;
    int num_def = 0;
    if (in >> tag >> num_def && tag == "DEFECTS") {
        for (int i = 0; i < num_def; ++i) {
            int32_t id, type_int, cid;
            double x, y, z, dpa;
            in >> id >> type_int >> x >> y >> z >> cid >> dpa;
            add_defect(static_cast<DefectType>(type_int), {x, y, z}, dpa);
        }
    }
    double conn_r = (lattice_type == LatticeType::DIAMOND) ? (0.5 * std::sqrt(3.0) * a0) : (std::sqrt(3.0) * a0);
    perform_cluster_analysis(conn_r);

    std::string next_tag;
    while (in >> next_tag) {
        if (next_tag == "CLUSTERS") {
            int num_c = 0;
            in >> num_c;
            std::string dummy_line;
            std::getline(in, dummy_line);
            for (int i = 0; i < num_c; ++i) {
                std::getline(in, dummy_line);
            }
        } else if (next_tag == "LEDGER") {
            in >> sputtered_atoms >> surface_absorbed_interstitials >> surface_absorbed_vacancies
               >> implanted_ions >> backscattered_ions;
        } else if (next_tag == "IMPLANTED") {
            size_t num_imp = 0;
            in >> num_imp;
            implanted_records.reserve(num_imp);
            for (size_t i = 0; i < num_imp; ++i) {
                ImplantedIonRecord rec;
                in >> rec.ion_index >> rec.Z >> rec.M >> rec.pos.x >> rec.pos.y >> rec.pos.z
                   >> rec.depth_A >> rec.final_E_eV;
                implanted_records.push_back(rec);
            }
        }
    }
    return true;
}

void PersistentDefectRegistry::clear() {
    defects.clear();
    voxel_map.clear();
    clusters.clear();
    free_defect_ids.clear();
    implanted_records.clear();
    released_he_events.clear();
    next_defect_id = 0;
    next_cluster_id = 0;
    active_vacancies = 0;
    active_interstitials = 0;
    sputtered_atoms = 0;
    surface_absorbed_interstitials = 0;
    surface_absorbed_vacancies = 0;
    implanted_ions = 0;
    backscattered_ions = 0;
}
