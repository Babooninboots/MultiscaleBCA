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
#include <array>

namespace {
inline bool pack_voxel_key(const VoxelKey& k, uint64_t& out) noexcept {
    constexpr int64_t kMax = (1LL << 20) - 1; // 1,048,575
    if (k.x < -kMax || k.x > kMax || k.y < -kMax || k.y > kMax || k.z < -kMax || k.z > kMax) {
        return false;
    }
    const uint64_t ux = static_cast<uint64_t>(k.x + kMax);
    const uint64_t uy = static_cast<uint64_t>(k.y + kMax);
    const uint64_t uz = static_cast<uint64_t>(k.z + kMax);
    out = (1ULL << 63) | (ux << 42) | (uy << 21) | uz;
    return true;
}

inline size_t hash_u64(uint64_t x) noexcept {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return static_cast<size_t>(x);
}

inline uint64_t pack_2d_key(int32_t a, int32_t b) noexcept {
    return (static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(b));
}
} // namespace

PersistentDefectRegistry::PersistentDefectRegistry(double voxel_size, double a0)
    : voxel_size(voxel_size), a0(a0) {}

void PersistentDefectRegistry::set_pbc_frame(
    bool active,
    double L_v,
    double L_w,
    const Vector3D& u_ax,
    const Vector3D& v_ax,
    const Vector3D& w_ax
) {
    pbc_enabled = active && (L_v > 0.0) && (L_w > 0.0);
    pbc_Lv = L_v;
    pbc_Lw = L_w;
    pbc_u_axis = (u_ax.length_squared() > 1e-12) ? u_ax.normalized() : Vector3D{1.0, 0.0, 0.0};
    pbc_v_axis = (v_ax.length_squared() > 1e-12) ? v_ax.normalized() : Vector3D{0.0, 1.0, 0.0};
    pbc_w_axis = (w_ax.length_squared() > 1e-12) ? w_ax.normalized() : Vector3D{0.0, 0.0, 1.0};
}

void PersistentDefectRegistry::ensure_depth_bounds() const {
    if (depth_bounds_valid) return;
    bool has_vac = false;
    bool has_int = false;
    int64_t v_lo = 0, v_hi = 0, i_lo = 0, i_hi = 0;
    for (const auto& [vx, slice] : vx_slices) {
        if (slice.vac_count > 0) {
            if (!has_vac) { v_lo = v_hi = vx; has_vac = true; }
            else { if (vx < v_lo) v_lo = vx; if (vx > v_hi) v_hi = vx; }
        }
        if (slice.int_count > 0) {
            if (!has_int) { i_lo = i_hi = vx; has_int = true; }
            else { if (vx < i_lo) i_lo = vx; if (vx > i_hi) i_hi = vx; }
        }
    }
    if (has_vac) { min_vac_vx = v_lo; max_vac_vx = v_hi; }
    else { min_vac_vx = 1; max_vac_vx = 0; }
    if (has_int) { min_int_vx = i_lo; max_int_vx = i_hi; }
    else { min_int_vx = 1; max_int_vx = 0; }
    depth_bounds_valid = true;
}

void PersistentDefectRegistry::iso_register(int32_t did) {
    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
    const auto& d = defects[did];
    if (!d.active || d.cluster_id >= 0) return;
    if (static_cast<size_t>(did) >= iso_pos.size()) {
        iso_pos.resize(static_cast<size_t>(did) + 1, -1);
    }
    if (iso_pos[static_cast<size_t>(did)] >= 0) return;
    auto& list = (d.type == DefectType::VACANCY) ? isolated_vac_ids : isolated_int_ids;
    iso_pos[static_cast<size_t>(did)] = static_cast<int32_t>(list.size());
    list.push_back(did);
}

void PersistentDefectRegistry::iso_unregister(int32_t did) {
    if (did < 0 || static_cast<size_t>(did) >= iso_pos.size()) return;
    const int32_t pos = iso_pos[static_cast<size_t>(did)];
    if (pos < 0) return;
    const auto& d = defects[did];
    auto& list = (d.type == DefectType::VACANCY) ? isolated_vac_ids : isolated_int_ids;
    const size_t idx = static_cast<size_t>(pos);
    const size_t last = list.size() - 1;
    if (idx < list.size()) {
        if (idx != last) {
            const int32_t moved = list[last];
            list[idx] = moved;
            iso_pos[static_cast<size_t>(moved)] = pos;
        }
        list.pop_back();
    }
    iso_pos[static_cast<size_t>(did)] = -1;
}

void PersistentDefectRegistry::cluster_index_upsert(int32_t cid, const Vector3D& centroid, double radius) {
    const VoxelKey new_vk = get_cluster_cell_key(centroid);
    auto it = cluster_cell_of.find(cid);
    if (it == cluster_cell_of.end()) {
        cluster_spatial_map[new_vk].push_back(cid);
        cluster_cell_of.emplace(cid, new_vk);
    } else if (!(it->second == new_vk)) {
        auto mit = cluster_spatial_map.find(it->second);
        if (mit != cluster_spatial_map.end()) {
            auto& vec = mit->second;
            for (size_t i = 0; i < vec.size(); ++i) {
                if (vec[i] == cid) {
                    vec[i] = vec.back();
                    vec.pop_back();
                    break;
                }
            }
            if (vec.empty()) cluster_spatial_map.erase(mit);
        }
        cluster_spatial_map[new_vk].push_back(cid);
        it->second = new_vk;
    }
    if (radius > max_cluster_radius_A) {
        max_cluster_radius_A = radius;
    } else {
        max_cluster_radius_dirty = true;
    }
    strain_cache_dirty = true;
}

void PersistentDefectRegistry::cluster_index_erase(int32_t cid) {
    auto cit = clusters.find(cid);
    if (cit != clusters.end() && cit->second.radius >= max_cluster_radius_A - 1e-9) {
        max_cluster_radius_dirty = true;
    }
    auto it = cluster_cell_of.find(cid);
    if (it != cluster_cell_of.end()) {
        auto mit = cluster_spatial_map.find(it->second);
        if (mit != cluster_spatial_map.end()) {
            auto& vec = mit->second;
            for (size_t i = 0; i < vec.size(); ++i) {
                if (vec[i] == cid) {
                    vec[i] = vec.back();
                    vec.pop_back();
                    break;
                }
            }
            if (vec.empty()) cluster_spatial_map.erase(mit);
        }
        cluster_cell_of.erase(it);
    }
    strain_cache_dirty = true;
}

void PersistentDefectRegistry::erase_cluster_entry(int32_t cid) {
    cluster_index_erase(cid);
    clusters.erase(cid);
}

void PersistentDefectRegistry::reset_cluster_spatial_index() {
    cluster_spatial_map.clear();
    cluster_cell_of.clear();
    max_cluster_radius_A = 0.0;
    max_cluster_radius_dirty = false;
    strain_cache_dirty = true;
}

void PersistentDefectRegistry::ensure_max_cluster_radius() const {
    if (!max_cluster_radius_dirty) return;
    double mr = 0.0;
    for (const auto& [cid, c] : clusters) {
        (void)cid;
        if (c.size > 0 && c.radius > mr) mr = c.radius;
    }
    max_cluster_radius_A = mr;
    max_cluster_radius_dirty = false;
}

void PersistentDefectRegistry::ensure_strain_cache() const {
    if (!strain_cache_dirty) return;
    strain_entries.clear();
    strain_2d_buckets.clear();
    strain_cell_size_A = std::max(50.0, 12.5 * a0);
    const double alpha_disl = 0.15;
    for (const auto& [cid, c] : clusters) {
        (void)cid;
        if (c.size < 4 || c.radius <= 0.0) continue;
        const double b_mag = (c.burgers_vector.length() > 1e-3) ? c.burgers_vector.length() : (0.866 * a0);
        const double u_amp = alpha_disl * b_mag * c.radius * c.radius; // [A^3]
        const double core_sq = c.radius * c.radius + a0 * a0;          // [A^2]
        strain_entries.push_back(StrainClusterEntry{
            c.centroid.x, c.centroid.y, c.centroid.z, u_amp * u_amp, core_sq
        });
    }
    if (strain_entries.size() > 48) {
        const double inv_s = 1.0 / strain_cell_size_A;
        strain_2d_buckets.reserve(strain_entries.size());
        for (uint32_t idx = 0; idx < static_cast<uint32_t>(strain_entries.size()); ++idx) {
            const auto& e = strain_entries[idx];
            const int32_t cy = static_cast<int32_t>(std::floor(e.cy * inv_s));
            const int32_t cz = static_cast<int32_t>(std::floor(e.cz * inv_s));
            strain_2d_buckets[pack_2d_key(cy, cz)].push_back(idx);
        }
    }
    strain_cache_dirty = false;
}

int32_t PersistentDefectRegistry::alloc_voxel_bucket() {
    if (!free_voxel_buckets.empty()) {
        int32_t idx = free_voxel_buckets.back();
        free_voxel_buckets.pop_back();
        voxel_buckets[static_cast<size_t>(idx)].clear();
        return idx;
    }
    int32_t idx = static_cast<int32_t>(voxel_buckets.size());
    voxel_buckets.emplace_back();
    return idx;
}

void PersistentDefectRegistry::free_voxel_bucket(int32_t idx) {
    if (idx < 0 || static_cast<size_t>(idx) >= voxel_buckets.size()) return;
    voxel_buckets[static_cast<size_t>(idx)].clear();
    free_voxel_buckets.push_back(idx);
}

void PersistentDefectRegistry::voxel_table_rehash(size_t new_cap) {
    if (new_cap < 64) new_cap = 64;
    size_t cap = 64;
    while (cap < new_cap) cap <<= 1;
    std::vector<FlatVoxelSlot> next(cap);
    const size_t mask = cap - 1;
    for (const auto& s : voxel_slots) {
        if (s.key_bits >= (1ULL << 63)) {
            size_t i = hash_u64(s.key_bits) & mask;
            while (next[i].key_bits != 0) i = (i + 1) & mask;
            next[i] = s;
        }
    }
    voxel_slots.swap(next);
    voxel_tomb_count = 0;
}

const PersistentDefectRegistry::VoxelBucket* PersistentDefectRegistry::find_voxel_bucket(
    const VoxelKey& vk,
    uint32_t* out_vac,
    uint32_t* out_int
) const {
    uint64_t pk = 0;
    if (pack_voxel_key(vk, pk)) {
        const size_t n = voxel_slots.size();
        if (n == 0) return nullptr;
        const size_t mask = n - 1;
        size_t i = hash_u64(pk) & mask;
        while (true) {
            const auto& s = voxel_slots[i];
            if (s.key_bits == 0) return nullptr;
            if (s.key_bits == pk) {
                if (out_vac) *out_vac = s.vac_cnt;
                if (out_int) *out_int = s.int_cnt;
                return &voxel_buckets[static_cast<size_t>(s.bucket_idx)];
            }
            i = (i + 1) & mask;
        }
    }
    auto it = overflow_voxel_map.find(vk);
    if (it == overflow_voxel_map.end()) return nullptr;
    auto cit = overflow_voxel_counts.find(vk);
    if (cit != overflow_voxel_counts.end()) {
        if (out_vac) *out_vac = cit->second.first;
        if (out_int) *out_int = cit->second.second;
    }
    return &voxel_buckets[static_cast<size_t>(it->second)];
}

void PersistentDefectRegistry::for_each_defect_in_all_voxels(const std::function<void(int32_t)>& fn) const {
    for (const auto& s : voxel_slots) {
        if (s.key_bits >= (1ULL << 63) && s.bucket_idx >= 0) {
            voxel_buckets[static_cast<size_t>(s.bucket_idx)].for_each(fn);
        }
    }
    for (const auto& [vk, bidx] : overflow_voxel_map) {
        (void)vk;
        voxel_buckets[static_cast<size_t>(bidx)].for_each(fn);
    }
}

void PersistentDefectRegistry::voxel_insert_defect(const VoxelKey& vk, int32_t did, DefectType type) {
    bool was_empty = false;
    uint64_t pk = 0;
    if (pack_voxel_key(vk, pk)) {
        if (voxel_slots.empty() ||
            (voxel_live_count + voxel_tomb_count + 1) * 10 >= voxel_slots.size() * 6 ||
            voxel_tomb_count * 4 >= voxel_slots.size()) {
            size_t target = voxel_slots.empty() ? 64 : ((voxel_live_count * 2 >= voxel_slots.size()) ? (voxel_slots.size() * 2) : voxel_slots.size());
            voxel_table_rehash(target);
        }
        const size_t mask = voxel_slots.size() - 1;
        size_t i = hash_u64(pk) & mask;
        size_t first_tomb = voxel_slots.size();
        while (true) {
            auto& s = voxel_slots[i];
            if (s.key_bits == 0) {
                size_t dst = (first_tomb < voxel_slots.size()) ? first_tomb : i;
                auto& ds = voxel_slots[dst];
                if (ds.key_bits == 1) voxel_tomb_count--;
                int32_t bidx = alloc_voxel_bucket();
                ds.key_bits = pk;
                ds.bucket_idx = bidx;
                ds.vac_cnt = (type == DefectType::VACANCY) ? 1u : 0u;
                ds.int_cnt = (type == DefectType::INTERSTITIAL) ? 1u : 0u;
                voxel_buckets[static_cast<size_t>(bidx)].push_back(did);
                voxel_live_count++;
                was_empty = true;
                break;
            }
            if (s.key_bits == pk) {
                voxel_buckets[static_cast<size_t>(s.bucket_idx)].push_back(did);
                if (type == DefectType::VACANCY) s.vac_cnt++;
                else s.int_cnt++;
                break;
            }
            if (s.key_bits == 1 && first_tomb == voxel_slots.size()) {
                first_tomb = i;
            }
            i = (i + 1) & mask;
        }
    } else {
        auto it = overflow_voxel_map.find(vk);
        if (it == overflow_voxel_map.end()) {
            int32_t bidx = alloc_voxel_bucket();
            overflow_voxel_map.emplace(vk, bidx);
            overflow_voxel_counts[vk] = {
                (type == DefectType::VACANCY) ? 1u : 0u,
                (type == DefectType::INTERSTITIAL) ? 1u : 0u
            };
            voxel_buckets[static_cast<size_t>(bidx)].push_back(did);
            was_empty = true;
        } else {
            voxel_buckets[static_cast<size_t>(it->second)].push_back(did);
            auto& cnt = overflow_voxel_counts[vk];
            if (type == DefectType::VACANCY) cnt.first++;
            else cnt.second++;
        }
    }

    auto& slice = vx_slices[vk.x];
    if (was_empty) {
        voxel_slice_idx[vk] = slice.keys.size();
        slice.keys.push_back(vk);
    }
    if (type == DefectType::VACANCY) {
        if (slice.vac_count++ == 0) depth_bounds_valid = false;
    } else {
        if (slice.int_count++ == 0) depth_bounds_valid = false;
    }
    depth_cache_valid = false;
}

void PersistentDefectRegistry::voxel_erase_defect(const VoxelKey& vk, int32_t did, DefectType type) {
    bool erased = false;
    bool became_empty = false;
    uint64_t pk = 0;
    if (pack_voxel_key(vk, pk)) {
        if (!voxel_slots.empty()) {
            const size_t mask = voxel_slots.size() - 1;
            size_t i = hash_u64(pk) & mask;
            while (true) {
                auto& s = voxel_slots[i];
                if (s.key_bits == 0) break;
                if (s.key_bits == pk) {
                    auto& bkt = voxel_buckets[static_cast<size_t>(s.bucket_idx)];
                    if (bkt.erase_one(did)) {
                        erased = true;
                        if (type == DefectType::VACANCY && s.vac_cnt > 0) s.vac_cnt--;
                        else if (type == DefectType::INTERSTITIAL && s.int_cnt > 0) s.int_cnt--;
                        if (bkt.empty()) {
                            became_empty = true;
                            free_voxel_bucket(s.bucket_idx);
                            s.key_bits = 1; // tombstone
                            s.bucket_idx = -1;
                            s.vac_cnt = 0;
                            s.int_cnt = 0;
                            voxel_live_count--;
                            voxel_tomb_count++;
                        }
                    }
                    break;
                }
                i = (i + 1) & mask;
            }
        }
    } else {
        auto it = overflow_voxel_map.find(vk);
        if (it != overflow_voxel_map.end()) {
            auto& bkt = voxel_buckets[static_cast<size_t>(it->second)];
            if (bkt.erase_one(did)) {
                erased = true;
                auto& cnt = overflow_voxel_counts[vk];
                if (type == DefectType::VACANCY && cnt.first > 0) cnt.first--;
                else if (type == DefectType::INTERSTITIAL && cnt.second > 0) cnt.second--;
                if (bkt.empty()) {
                    became_empty = true;
                    free_voxel_bucket(it->second);
                    overflow_voxel_counts.erase(vk);
                    overflow_voxel_map.erase(it);
                }
            }
        }
    }

    if (erased) {
        auto sit = vx_slices.find(vk.x);
        if (sit != vx_slices.end()) {
            auto& slice = sit->second;
            if (type == DefectType::VACANCY) {
                if (--slice.vac_count == 0) depth_bounds_valid = false;
            } else {
                if (--slice.int_count == 0) depth_bounds_valid = false;
            }
            if (became_empty) {
                auto idx_it = voxel_slice_idx.find(vk);
                if (idx_it != voxel_slice_idx.end()) {
                    size_t pos = idx_it->second;
                    size_t last = slice.keys.size() - 1;
                    if (pos != last) {
                        VoxelKey moved = slice.keys[last];
                        slice.keys[pos] = moved;
                        voxel_slice_idx[moved] = pos;
                    }
                    slice.keys.pop_back();
                    voxel_slice_idx.erase(idx_it);
                }
                if (slice.keys.empty()) {
                    vx_slices.erase(sit);
                    depth_bounds_valid = false;
                }
            }
        }
    }
    depth_cache_valid = false;
}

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
    if (static_cast<size_t>(id) >= iso_pos.size()) {
        iso_pos.resize(static_cast<size_t>(id) + 1, -1);
    }

    VoxelKey vk = get_voxel_key(pos);
    voxel_insert_defect(vk, id, type);

    if (type == DefectType::VACANCY) active_vacancies++;
    else active_interstitials++;
    iso_register(id);

    dirty_defect_ids.push_back(id);
    dirty_positions.push_back(pos);
    pending_amorph_check_ids.push_back(id);

    return id;
}

void PersistentDefectRegistry::remove_defect(int32_t defect_id) {
    if (defect_id < 0 || defect_id >= static_cast<int32_t>(defects.size())) return;
    auto& d = defects[defect_id];
    if (!d.active) return;

    iso_unregister(defect_id);
    d.active = false;
    if (d.type == DefectType::VACANCY) active_vacancies--;
    else active_interstitials--;

    VoxelKey vk = get_voxel_key(d.pos);
    voxel_erase_defect(vk, defect_id, d.type);

    if (d.cluster_id >= 0 && clusters.count(d.cluster_id)) {
        auto& c = clusters[d.cluster_id];
        auto cit = std::find(c.defect_ids.begin(), c.defect_ids.end(), defect_id);
        if (cit != c.defect_ids.end()) {
            c.defect_ids.erase(cit);
            c.size = static_cast<int32_t>(c.defect_ids.size());
            cluster_summary_dirty = true;
            if (c.size == 0) {
                if (c.he_atoms > 0) {
                    push_released_he_event(c.centroid, c.he_atoms, false);
                }
                erase_cluster_entry(d.cluster_id);
            } else {
                recompute_cluster_geometry(d.cluster_id);
                dirty_cluster_ids.push_back(d.cluster_id);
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
    const Vector3D& rod_axis_in,
    int32_t preferred_cid
) {
    if (defect_ids.empty()) return -1;
    int32_t cid = (preferred_cid >= 0 && !clusters.count(preferred_cid))
                ? preferred_cid
                : next_cluster_id++;
    if (cid >= next_cluster_id) next_cluster_id = cid + 1;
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
            iso_unregister(did);
            defects[did].cluster_id = cid;
            if (defects[did].active) {
                dirty_defect_ids.push_back(did);
                dirty_positions.push_back(defects[did].pos);
            }
        }
    }

    clusters[cid] = cluster;
    dirty_cluster_ids.push_back(cid);
    cluster_summary_dirty = true;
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
            if (defects[did].active) {
                iso_register(did);
                dirty_defect_ids.push_back(did);
                dirty_positions.push_back(defects[did].pos);
            }
        }
    }
    erase_cluster_entry(cluster_id);
    cluster_summary_dirty = true;
}

void PersistentDefectRegistry::delete_cluster_and_defects(int32_t cluster_id) {
    if (!clusters.count(cluster_id)) return;
    auto& c = clusters[cluster_id];
    if (c.he_atoms > 0) {
        push_released_he_event(c.centroid, c.he_atoms, false);
        c.he_atoms = 0;
    }
    auto defect_ids_copy = c.defect_ids;
    erase_cluster_entry(cluster_id);
    cluster_summary_dirty = true;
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
        iso_register(did);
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
                voxel_erase_defect(old_vk, did, d.type);
                voxel_insert_defect(new_vk, did, d.type);
            } else {
                depth_cache_valid = false;
            }
            dirty_defect_ids.push_back(did);
            dirty_positions.push_back(d.pos);
            pending_amorph_check_ids.push_back(did);
            emitted++;
        } else {
            dirty_defect_ids.push_back(did);
            dirty_positions.push_back(d.pos);
        }
    }

    c.size = static_cast<int32_t>(c.defect_ids.size());
    cluster_summary_dirty = true;
    if (c.size == 0 || (c.size <= 1 && c.he_atoms <= 0)) {
        if (c.he_atoms > 0) {
            push_released_he_event(c.centroid, c.he_atoms, false);
            c.he_atoms = 0;
        }
        for (int32_t rem_did : c.defect_ids) {
            if (rem_did >= 0 && rem_did < static_cast<int32_t>(defects.size())) {
                defects[rem_did].cluster_id = -1;
                if (defects[rem_did].active) {
                    iso_register(rem_did);
                    dirty_defect_ids.push_back(rem_did);
                    dirty_positions.push_back(defects[rem_did].pos);
                }
            }
        }
        erase_cluster_entry(cluster_id);
    } else {
        recompute_cluster_geometry(cluster_id);
        dirty_cluster_ids.push_back(cluster_id);
    }
    return emitted;
}

double PersistentDefectRegistry::compute_active_damage_depth_A(
    const Vector3D& depth_axis,
    double min_depth_A,
    double quantile
) const {
    const double q = std::clamp(quantile, 0.50, 1.0);
    if (depth_cache_valid &&
        std::abs(depth_axis.x - cached_depth_axis.x) < 1e-12 &&
        std::abs(depth_axis.y - cached_depth_axis.y) < 1e-12 &&
        std::abs(depth_axis.z - cached_depth_axis.z) < 1e-12 &&
        std::abs(min_depth_A - cached_depth_min_A) < 1e-12 &&
        std::abs(q - cached_depth_quantile) < 1e-12) {
        return cached_depth_result_A;
    }

    auto finish_cache = [&](double result) -> double {
        cached_depth_axis = depth_axis;
        cached_depth_min_A = min_depth_A;
        cached_depth_quantile = q;
        cached_depth_result_A = result;
        depth_cache_valid = true;
        return result;
    };

    const bool is_axis_x = (depth_axis.x > 0.999999 && std::abs(depth_axis.y) < 1e-9 && std::abs(depth_axis.z) < 1e-9);
    if (is_axis_x) {
        auto compute_from_slices = [&](bool vac_only) -> double {
            int64_t total_pos = 0;
            for (const auto& [vx, slice] : vx_slices) {
                if (vx < 0) continue;
                if (vx == 0) {
                    for (const VoxelKey& vk : slice.keys) {
                        const VoxelBucket* bkt = find_voxel_bucket(vk);
                        if (!bkt) continue;
                        bkt->for_each([&](int32_t did) {
                            const auto& d = defects[did];
                            if (d.active && (!vac_only || d.type == DefectType::VACANCY) && d.pos.x > 0.0) {
                                total_pos++;
                            }
                        });
                    }
                } else {
                    total_pos += vac_only ? slice.vac_count : (slice.vac_count + slice.int_count);
                }
            }
            if (total_pos <= 0) return -1.0;

            const int64_t target_idx = static_cast<int64_t>(std::floor(q * static_cast<double>(total_pos - 1)));
            int64_t prefix = 0;
            thread_local std::vector<double> slice_depths;
            for (const auto& [vx, slice] : vx_slices) {
                if (vx < 0) continue;
                int64_t s_cnt = 0;
                if (vx == 0) {
                    slice_depths.clear();
                    for (const VoxelKey& vk : slice.keys) {
                        const VoxelBucket* bkt = find_voxel_bucket(vk);
                        if (!bkt) continue;
                        bkt->for_each([&](int32_t did) {
                            const auto& d = defects[did];
                            if (d.active && (!vac_only || d.type == DefectType::VACANCY) && d.pos.x > 0.0) {
                                slice_depths.push_back(d.pos.x);
                            }
                        });
                    }
                    s_cnt = static_cast<int64_t>(slice_depths.size());
                    if (s_cnt == 0) continue;
                    if (prefix + s_cnt > target_idx) {
                        size_t local_idx = static_cast<size_t>(target_idx - prefix);
                        std::nth_element(slice_depths.begin(), slice_depths.begin() + local_idx, slice_depths.end());
                        return slice_depths[local_idx];
                    }
                } else {
                    s_cnt = vac_only ? slice.vac_count : (slice.vac_count + slice.int_count);
                    if (s_cnt == 0) continue;
                    if (prefix + s_cnt > target_idx) {
                        slice_depths.clear();
                        slice_depths.reserve(static_cast<size_t>(s_cnt));
                        for (const VoxelKey& vk : slice.keys) {
                            const VoxelBucket* bkt = find_voxel_bucket(vk);
                            if (!bkt) continue;
                            bkt->for_each([&](int32_t did) {
                                const auto& d = defects[did];
                                if (d.active && (!vac_only || d.type == DefectType::VACANCY)) {
                                    slice_depths.push_back(d.pos.x);
                                }
                            });
                        }
                        if (slice_depths.empty()) return -1.0;
                        size_t local_idx = std::min(static_cast<size_t>(target_idx - prefix), slice_depths.size() - 1);
                        std::nth_element(slice_depths.begin(), slice_depths.begin() + local_idx, slice_depths.end());
                        return slice_depths[local_idx];
                    }
                }
                prefix += s_cnt;
            }
            return -1.0;
        };

        double d_q = (active_vacancies > 0) ? compute_from_slices(true) : -1.0;
        if (d_q < 0.0 && (active_vacancies + active_interstitials) > 0) {
            d_q = compute_from_slices(false);
        }
        if (d_q < 0.0) {
            return finish_cache(std::max(min_depth_A, 10.0 * a0));
        }
        return finish_cache(std::max({min_depth_A, 10.0 * a0, d_q + 2.0 * a0}));
    }

    thread_local std::vector<double> depths;
    depths.clear();
    if (active_vacancies > 0) {
        depths.reserve(static_cast<size_t>(active_vacancies));
        for_each_defect_in_all_voxels([&](int32_t did) {
            const auto& d = defects[did];
            if (d.active && d.type == DefectType::VACANCY) {
                double x = d.pos.dot(depth_axis);
                if (x > 0.0) depths.push_back(x);
            }
        });
    }
    if (depths.empty() && (active_vacancies + active_interstitials) > 0) {
        for_each_defect_in_all_voxels([&](int32_t did) {
            const auto& d = defects[did];
            if (d.active) {
                double x = d.pos.dot(depth_axis);
                if (x > 0.0) depths.push_back(x);
            }
        });
    }
    if (depths.empty()) {
        return finish_cache(std::max(min_depth_A, 10.0 * a0));
    }
    size_t idx = static_cast<size_t>(std::floor(q * static_cast<double>(depths.size() - 1)));
    std::nth_element(depths.begin(), depths.begin() + idx, depths.end());
    double d_q = depths[idx];
    return finish_cache(std::max({min_depth_A, 10.0 * a0, d_q + 2.0 * a0}));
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
    cluster_summary_dirty = true;
    if (c.size == 0) {
        if (c.he_atoms > 0) {
            push_released_he_event(c.centroid, c.he_atoms, false);
            c.he_atoms = 0;
        }
        erase_cluster_entry(cluster_id);
    } else {
        recompute_cluster_geometry(cluster_id);
        dirty_cluster_ids.push_back(cluster_id);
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
                voxel_erase_defect(old_vk, did, d.type);
                voxel_insert_defect(new_vk, did, d.type);
            } else {
                depth_cache_valid = false;
            }
            iso_unregister(did);
            d.cluster_id = cluster_id;
            c.defect_ids.push_back(did);
            dirty_defect_ids.push_back(did);
            dirty_positions.push_back(d.pos);
            pending_amorph_check_ids.push_back(did);
        }
    }
    c.size = static_cast<int32_t>(c.defect_ids.size());
    cluster_summary_dirty = true;
    recompute_cluster_geometry(cluster_id);
    dirty_cluster_ids.push_back(cluster_id);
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
            voxel_erase_defect(old_vk, did, d.type);
            voxel_insert_defect(new_vk, did, d.type);
        } else {
            depth_cache_valid = false;
        }
        dirty_positions.push_back(d.pos);
        pending_amorph_check_ids.push_back(did);
    }
    recompute_cluster_geometry(cluster_id);
    dirty_cluster_ids.push_back(cluster_id);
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
    cluster_index_upsert(cluster_id, c.centroid, c.radius);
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
    if (search_voxels > 12 || cube_cells > static_cast<double>(voxel_occupied_count()) * 2.0) {
        for_each_defect_in_all_voxels([&](int32_t did) {
            if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
            const auto& d = defects[did];
            if (active_only && !d.active) return;
            if (d.type != filter_type) return;

            Vector3D disp = min_disp ? min_disp(center, d.pos) : (d.pos - center);
            if (disp.length_squared() <= r2) {
                result.push_back(did);
            }
        });
        return result;
    }

    ensure_depth_bounds();
    VoxelKey base_vk = get_voxel_key(center);
    int64_t vx_lo = base_vk.x - search_voxels;
    int64_t vx_hi = base_vk.x + search_voxels;
    if (active_only) {
        const int64_t d_lo = (filter_type == DefectType::VACANCY) ? min_vac_vx : min_int_vx;
        const int64_t d_hi = (filter_type == DefectType::VACANCY) ? max_vac_vx : max_int_vx;
        if (vx_lo < d_lo) vx_lo = d_lo;
        if (vx_hi > d_hi) vx_hi = d_hi;
        if (vx_lo > vx_hi) return result;
    }
    const bool want_vac = (filter_type == DefectType::VACANCY);
    for (int64_t vx = vx_lo; vx <= vx_hi; ++vx) {
        for (int dy = -search_voxels; dy <= search_voxels; ++dy) {
            for (int dz = -search_voxels; dz <= search_voxels; ++dz) {
                uint32_t vc = 0, ic = 0;
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, base_vk.y + dy, base_vk.z + dz}, &vc, &ic);
                if (!bkt || (active_only && (want_vac ? vc : ic) == 0)) continue;

                bkt->for_each([&](int32_t did) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (active_only && !d.active) return;
                    if (d.type != filter_type) return;

                    Vector3D disp = min_disp ? min_disp(center, d.pos) : (d.pos - center);
                    if (disp.length_squared() <= r2) {
                        result.push_back(did);
                    }
                });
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
    if (search_voxels > 12 || cube_cells > static_cast<double>(voxel_occupied_count()) * 2.0) {
        for_each_defect_in_all_voxels([&](int32_t did) {
            if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
            const auto& d = defects[did];
            if (!d.active || d.type != filter_type) return;

            Vector3D disp = min_disp ? min_disp(pos, d.pos) : (d.pos - pos);
            double d2 = disp.length_squared();
            if (d2 < best_dist_sq) {
                best_dist_sq = d2;
                best_id = did;
            }
        });
        return best_id;
    }

    ensure_depth_bounds();
    VoxelKey base_vk = get_voxel_key(pos);
    int64_t vx_lo = base_vk.x - search_voxels;
    int64_t vx_hi = base_vk.x + search_voxels;
    const bool want_vac = (filter_type == DefectType::VACANCY);
    const int64_t d_lo = want_vac ? min_vac_vx : min_int_vx;
    const int64_t d_hi = want_vac ? max_vac_vx : max_int_vx;
    if (vx_lo < d_lo) vx_lo = d_lo;
    if (vx_hi > d_hi) vx_hi = d_hi;
    if (vx_lo > vx_hi) return -1;

    for (int64_t vx = vx_lo; vx <= vx_hi; ++vx) {
        for (int dy = -search_voxels; dy <= search_voxels; ++dy) {
            for (int dz = -search_voxels; dz <= search_voxels; ++dz) {
                uint32_t vc = 0, ic = 0;
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, base_vk.y + dy, base_vk.z + dz}, &vc, &ic);
                if (!bkt || (want_vac ? vc : ic) == 0) continue;

                bkt->for_each([&](int32_t did) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (!d.active || d.type != filter_type) return;

                    Vector3D disp = min_disp ? min_disp(pos, d.pos) : (d.pos - pos);
                    double d2 = disp.length_squared();
                    if (d2 < best_dist_sq) {
                        best_dist_sq = d2;
                        best_id = did;
                    }
                });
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
    if (clusters.empty()) return result;

    if (clusters.size() <= 32 || (min_disp && !pbc_enabled)) {
        for (const auto& [cid, c] : clusters) {
            if (c.size <= 0 || c.type != filter_type) continue;
            Vector3D disp = min_disp ? min_disp(center, c.centroid) : (c.centroid - center);
            if (disp.length() <= radius + c.radius) {
                result.push_back(cid);
            }
        }
        return result;
    }

    ensure_max_cluster_radius();
    const double R_eff = radius + max_cluster_radius_A;
    if (min_disp && pbc_enabled && (2.0 * R_eff >= pbc_Lv || 2.0 * R_eff >= pbc_Lw)) {
        for (const auto& [cid, c] : clusters) {
            if (c.size <= 0 || c.type != filter_type) continue;
            Vector3D disp = min_disp(center, c.centroid);
            if (disp.length() <= radius + c.radius) {
                result.push_back(cid);
            }
        }
        return result;
    }

    std::array<double, 2> v_shifts{0.0, 0.0};
    int nv_sh = 1;
    std::array<double, 2> w_shifts{0.0, 0.0};
    int nw_sh = 1;
    if (min_disp && pbc_enabled) {
        const double vc = center.dot(pbc_v_axis);
        const double wc = center.dot(pbc_w_axis);
        if (vc + R_eff >= 0.5 * pbc_Lv) v_shifts[nv_sh++] = -pbc_Lv;
        else if (vc - R_eff < -0.5 * pbc_Lv) v_shifts[nv_sh++] = pbc_Lv;
        if (wc + R_eff >= 0.5 * pbc_Lw) w_shifts[nw_sh++] = -pbc_Lw;
        else if (wc - R_eff < -0.5 * pbc_Lw) w_shifts[nw_sh++] = pbc_Lw;
    }

    const double cs = get_cluster_cell_size();
    const double inv_cs = 1.0 / cs;
    const bool need_dedup = (nv_sh * nw_sh > 1);
    thread_local std::vector<int32_t> seen_cids;
    if (need_dedup) seen_cids.clear();

    for (int iv = 0; iv < nv_sh; ++iv) {
        for (int iw = 0; iw < nw_sh; ++iw) {
            const Vector3D qc = center + pbc_v_axis * v_shifts[iv] + pbc_w_axis * w_shifts[iw];
            const int64_t x0 = static_cast<int64_t>(std::floor((qc.x - R_eff) * inv_cs));
            const int64_t x1 = static_cast<int64_t>(std::floor((qc.x + R_eff) * inv_cs));
            const int64_t y0 = static_cast<int64_t>(std::floor((qc.y - R_eff) * inv_cs));
            const int64_t y1 = static_cast<int64_t>(std::floor((qc.y + R_eff) * inv_cs));
            const int64_t z0 = static_cast<int64_t>(std::floor((qc.z - R_eff) * inv_cs));
            const int64_t z1 = static_cast<int64_t>(std::floor((qc.z + R_eff) * inv_cs));
            for (int64_t cx = x0; cx <= x1; ++cx) {
                for (int64_t cy = y0; cy <= y1; ++cy) {
                    for (int64_t cz = z0; cz <= z1; ++cz) {
                        auto mit = cluster_spatial_map.find(VoxelKey{cx, cy, cz});
                        if (mit == cluster_spatial_map.end()) continue;
                        for (int32_t cid : mit->second) {
                            auto cit = clusters.find(cid);
                            if (cit == clusters.end()) continue;
                            const auto& c = cit->second;
                            if (c.size <= 0 || c.type != filter_type) continue;
                            Vector3D disp = min_disp ? min_disp(center, c.centroid) : (c.centroid - center);
                            if (disp.length() <= radius + c.radius) {
                                if (need_dedup) {
                                    if (std::find(seen_cids.begin(), seen_cids.end(), cid) != seen_cids.end()) continue;
                                    seen_cids.push_back(cid);
                                }
                                result.push_back(cid);
                            }
                        }
                    }
                }
            }
        }
    }
    return result;
}

int32_t PersistentDefectRegistry::find_trapping_interstitial_cluster(
    const Vector3D& sia_pos,
    double r_capture,
    const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp
) const {
    if (clusters.empty() || get_cluster_summary().int_clusters == 0) return -1;

    if (clusters.size() <= 32 || (min_disp && !pbc_enabled)) {
        for (const auto& [cid, c] : clusters) {
            if (c.size <= 0 || c.type != DefectType::INTERSTITIAL) continue;
            Vector3D disp = min_disp ? min_disp(c.centroid, sia_pos) : (sia_pos - c.centroid);
            const double rc = c.radius + r_capture;
            if (disp.length_squared() <= rc * rc) {
                return cid;
            }
        }
        return -1;
    }

    ensure_max_cluster_radius();
    const double R_eff = r_capture + max_cluster_radius_A;
    if (min_disp && pbc_enabled && (2.0 * R_eff >= pbc_Lv || 2.0 * R_eff >= pbc_Lw)) {
        for (const auto& [cid, c] : clusters) {
            if (c.size <= 0 || c.type != DefectType::INTERSTITIAL) continue;
            Vector3D disp = min_disp(c.centroid, sia_pos);
            const double rc = c.radius + r_capture;
            if (disp.length_squared() <= rc * rc) {
                return cid;
            }
        }
        return -1;
    }

    std::array<double, 2> v_shifts{0.0, 0.0};
    int nv_sh = 1;
    std::array<double, 2> w_shifts{0.0, 0.0};
    int nw_sh = 1;
    if (min_disp && pbc_enabled) {
        const double vc = sia_pos.dot(pbc_v_axis);
        const double wc = sia_pos.dot(pbc_w_axis);
        if (vc + R_eff >= 0.5 * pbc_Lv) v_shifts[nv_sh++] = -pbc_Lv;
        else if (vc - R_eff < -0.5 * pbc_Lv) v_shifts[nv_sh++] = pbc_Lv;
        if (wc + R_eff >= 0.5 * pbc_Lw) w_shifts[nw_sh++] = -pbc_Lw;
        else if (wc - R_eff < -0.5 * pbc_Lw) w_shifts[nw_sh++] = pbc_Lw;
    }

    const double cs = get_cluster_cell_size();
    const double inv_cs = 1.0 / cs;
    for (int iv = 0; iv < nv_sh; ++iv) {
        for (int iw = 0; iw < nw_sh; ++iw) {
            const Vector3D qc = sia_pos + pbc_v_axis * v_shifts[iv] + pbc_w_axis * w_shifts[iw];
            const int64_t x0 = static_cast<int64_t>(std::floor((qc.x - R_eff) * inv_cs));
            const int64_t x1 = static_cast<int64_t>(std::floor((qc.x + R_eff) * inv_cs));
            const int64_t y0 = static_cast<int64_t>(std::floor((qc.y - R_eff) * inv_cs));
            const int64_t y1 = static_cast<int64_t>(std::floor((qc.y + R_eff) * inv_cs));
            const int64_t z0 = static_cast<int64_t>(std::floor((qc.z - R_eff) * inv_cs));
            const int64_t z1 = static_cast<int64_t>(std::floor((qc.z + R_eff) * inv_cs));
            for (int64_t cx = x0; cx <= x1; ++cx) {
                for (int64_t cy = y0; cy <= y1; ++cy) {
                    for (int64_t cz = z0; cz <= z1; ++cz) {
                        auto mit = cluster_spatial_map.find(VoxelKey{cx, cy, cz});
                        if (mit == cluster_spatial_map.end()) continue;
                        for (int32_t cid : mit->second) {
                            auto cit = clusters.find(cid);
                            if (cit == clusters.end()) continue;
                            const auto& c = cit->second;
                            if (c.size <= 0 || c.type != DefectType::INTERSTITIAL) continue;
                            Vector3D disp = min_disp ? min_disp(c.centroid, sia_pos) : (sia_pos - c.centroid);
                            const double rc = c.radius + r_capture;
                            if (disp.length_squared() <= rc * rc) {
                                return cid;
                            }
                        }
                    }
                }
            }
        }
    }
    return -1;
}

bool PersistentDefectRegistry::has_vacancy_at(const Vector3D& pos, double tol) const {
    if (active_vacancies <= 0) return false;
    ensure_depth_bounds();
    const double tol_sq = tol * tol;
    VoxelKey vk = get_voxel_key(pos);
    int64_t vx_lo = std::max(vk.x - 1, min_vac_vx);
    int64_t vx_hi = std::min(vk.x + 1, max_vac_vx);
    if (vx_lo > vx_hi) return false;
    for (int64_t vx = vx_lo; vx <= vx_hi; ++vx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                uint32_t vc = 0;
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, vk.y + dy, vk.z + dz}, &vc, nullptr);
                if (!bkt || vc == 0) continue;
                bool found = false;
                bkt->for_each([&](int32_t did) {
                    if (found || did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (d.active && d.type == DefectType::VACANCY) {
                        if ((d.pos - pos).length_squared() <= tol_sq) {
                            found = true;
                        }
                    }
                });
                if (found) return true;
            }
        }
    }
    return false;
}

double PersistentDefectRegistry::get_static_strain_variance(const Vector3D& pos) const {
    if (clusters.empty()) return 0.0;
    ensure_strain_cache();
    if (strain_entries.empty()) return 0.0;

    // Regularized dislocation-loop static strain displacement variance:
    // u_static^2(r) = sum_j (alpha_disl * |b_j| * r_d,j^2)^2 / (|r - c_j|^2 + r_d,j^2 + a0^2)^2 [A^2]
    // Bounded at loop core u_static^2(0) <= (alpha_disl * |b|)^2 while recovering 1/r^4 dipole decay in far field.
    const double a0_sq = a0 * a0;
    const double cutoff = 25.0 * a0;
    const double cutoff_sq = cutoff * cutoff;
    double u_stat_sq = 0.0;

    if (strain_entries.size() <= 48) {
        for (const auto& e : strain_entries) {
            const double dx = pos.x - e.cx;
            const double dy = pos.y - e.cy;
            const double dz = pos.z - e.cz;
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > cutoff_sq) continue;
            const double denom = d2 + e.core_sq;
            u_stat_sq += e.coeff / (denom * denom);
        }
        return std::min(u_stat_sq, 0.25 * a0_sq);
    }

    const double inv_s = 1.0 / strain_cell_size_A;
    const int32_t cy0 = static_cast<int32_t>(std::floor((pos.y - cutoff) * inv_s));
    const int32_t cy1 = static_cast<int32_t>(std::floor((pos.y + cutoff) * inv_s));
    const int32_t cz0 = static_cast<int32_t>(std::floor((pos.z - cutoff) * inv_s));
    const int32_t cz1 = static_cast<int32_t>(std::floor((pos.z + cutoff) * inv_s));
    for (int32_t cy = cy0; cy <= cy1; ++cy) {
        for (int32_t cz = cz0; cz <= cz1; ++cz) {
            auto bit = strain_2d_buckets.find(pack_2d_key(cy, cz));
            if (bit == strain_2d_buckets.end()) continue;
            for (uint32_t idx : bit->second) {
                const auto& e = strain_entries[idx];
                const double dx = pos.x - e.cx;
                const double dy = pos.y - e.cy;
                const double dz = pos.z - e.cz;
                const double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 > cutoff_sq) continue;
                const double denom = d2 + e.core_sq;
                u_stat_sq += e.coeff / (denom * denom);
            }
        }
    }
    return std::min(u_stat_sq, 0.25 * a0_sq);
}

void PersistentDefectRegistry::query_interstitials_in_box(
    const Vector3D& center,
    double half_span,
    std::vector<Vector3D>& out_positions
) const {
    if (active_interstitials <= 0) return;
    ensure_depth_bounds();
    int sv = std::max(1, static_cast<int>(std::ceil(half_span / voxel_size)));
    VoxelKey vk = get_voxel_key(center);
    int64_t vx_lo = std::max(vk.x - sv, min_int_vx);
    int64_t vx_hi = std::min(vk.x + sv, max_int_vx);
    if (vx_lo > vx_hi) return;
    for (int64_t vx = vx_lo; vx <= vx_hi; ++vx) {
        for (int dy = -sv; dy <= sv; ++dy) {
            for (int dz = -sv; dz <= sv; ++dz) {
                uint32_t ic = 0;
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, vk.y + dy, vk.z + dz}, nullptr, &ic);
                if (!bkt || ic == 0) continue;
                bkt->for_each([&](int32_t did) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (d.active && d.type == DefectType::INTERSTITIAL) {
                        out_positions.push_back(d.pos);
                    }
                });
            }
        }
    }
}

void PersistentDefectRegistry::query_vacancies_in_box(
    const Vector3D& center,
    double half_span,
    std::vector<Vector3D>& out_positions
) const {
    if (active_vacancies <= 0) return;
    ensure_depth_bounds();
    int sv = std::max(1, static_cast<int>(std::ceil(half_span / voxel_size)));
    VoxelKey vk = get_voxel_key(center);
    int64_t vx_lo = std::max(vk.x - sv, min_vac_vx);
    int64_t vx_hi = std::min(vk.x + sv, max_vac_vx);
    if (vx_lo > vx_hi) return;
    for (int64_t vx = vx_lo; vx <= vx_hi; ++vx) {
        for (int dy = -sv; dy <= sv; ++dy) {
            for (int dz = -sv; dz <= sv; ++dz) {
                uint32_t vc = 0;
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, vk.y + dy, vk.z + dz}, &vc, nullptr);
                if (!bkt || vc == 0) continue;
                bkt->for_each([&](int32_t did) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (d.active && d.type == DefectType::VACANCY) {
                        if (std::abs(d.pos.x - center.x) <= half_span &&
                            std::abs(d.pos.y - center.y) <= half_span &&
                            std::abs(d.pos.z - center.z) <= half_span) {
                            out_positions.push_back(d.pos);
                        }
                    }
                });
            }
        }
    }
}

void PersistentDefectRegistry::query_vacancies_in_aabb(
    const Vector3D& min_corner,
    const Vector3D& max_corner,
    std::vector<Vector3D>& out_positions
) const {
    if (active_vacancies <= 0) return;
    ensure_depth_bounds();
    const double eps = 1.0e-9;
    const double x_lo = min_corner.x - eps, x_hi = max_corner.x + eps;
    const double y_lo = min_corner.y - eps, y_hi = max_corner.y + eps;
    const double z_lo = min_corner.z - eps, z_hi = max_corner.z + eps;
    VoxelKey kmin = get_voxel_key({x_lo, y_lo, z_lo});
    VoxelKey kmax = get_voxel_key({x_hi, y_hi, z_hi});
    int64_t vx_lo = std::max(kmin.x, min_vac_vx);
    int64_t vx_hi = std::min(kmax.x, max_vac_vx);
    if (vx_lo > vx_hi) return;
    for (int64_t vx = vx_lo; vx <= vx_hi; ++vx) {
        for (int64_t vy = kmin.y; vy <= kmax.y; ++vy) {
            for (int64_t vz = kmin.z; vz <= kmax.z; ++vz) {
                uint32_t vc = 0;
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, vy, vz}, &vc, nullptr);
                if (!bkt || vc == 0) continue;
                bkt->for_each([&](int32_t did) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (d.active && d.type == DefectType::VACANCY &&
                        d.pos.x >= x_lo && d.pos.x <= x_hi &&
                        d.pos.y >= y_lo && d.pos.y <= y_hi &&
                        d.pos.z >= z_lo && d.pos.z <= z_hi) {
                        out_positions.push_back(d.pos);
                    }
                });
            }
        }
    }
}

void PersistentDefectRegistry::query_interstitials_in_aabb(
    const Vector3D& min_corner,
    const Vector3D& max_corner,
    std::vector<Vector3D>& out_positions
) const {
    if (active_interstitials <= 0) return;
    ensure_depth_bounds();
    const double eps = 1.0e-9;
    const double x_lo = min_corner.x - eps, x_hi = max_corner.x + eps;
    const double y_lo = min_corner.y - eps, y_hi = max_corner.y + eps;
    const double z_lo = min_corner.z - eps, z_hi = max_corner.z + eps;
    VoxelKey kmin = get_voxel_key({x_lo, y_lo, z_lo});
    VoxelKey kmax = get_voxel_key({x_hi, y_hi, z_hi});
    int64_t vx_lo = std::max(kmin.x, min_int_vx);
    int64_t vx_hi = std::min(kmax.x, max_int_vx);
    if (vx_lo > vx_hi) return;
    for (int64_t vx = vx_lo; vx <= vx_hi; ++vx) {
        for (int64_t vy = kmin.y; vy <= kmax.y; ++vy) {
            for (int64_t vz = kmin.z; vz <= kmax.z; ++vz) {
                uint32_t ic = 0;
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, vy, vz}, nullptr, &ic);
                if (!bkt || ic == 0) continue;
                bkt->for_each([&](int32_t did) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (d.active && d.type == DefectType::INTERSTITIAL &&
                        d.pos.x >= x_lo && d.pos.x <= x_hi &&
                        d.pos.y >= y_lo && d.pos.y <= y_hi &&
                        d.pos.z >= z_lo && d.pos.z <= z_hi) {
                        out_positions.push_back(d.pos);
                    }
                });
            }
        }
    }
}

void PersistentDefectRegistry::query_defect_ids_in_aabb(
    const Vector3D& min_corner,
    const Vector3D& max_corner,
    std::vector<int32_t>& out_ids
) const {
    if (active_vacancies <= 0 && active_interstitials <= 0) return;
    const double eps = 1.0e-9;
    const double x_lo = min_corner.x - eps, x_hi = max_corner.x + eps;
    const double y_lo = min_corner.y - eps, y_hi = max_corner.y + eps;
    const double z_lo = min_corner.z - eps, z_hi = max_corner.z + eps;
    VoxelKey kmin = get_voxel_key({x_lo, y_lo, z_lo});
    VoxelKey kmax = get_voxel_key({x_hi, y_hi, z_hi});
    for (int64_t vx = kmin.x; vx <= kmax.x; ++vx) {
        for (int64_t vy = kmin.y; vy <= kmax.y; ++vy) {
            for (int64_t vz = kmin.z; vz <= kmax.z; ++vz) {
                const VoxelBucket* bkt = find_voxel_bucket(VoxelKey{vx, vy, vz});
                if (!bkt) continue;
                bkt->for_each([&](int32_t did) {
                    if (did < 0 || did >= static_cast<int32_t>(defects.size())) return;
                    const auto& d = defects[did];
                    if (!d.active) return;
                    if (d.pos.x >= x_lo && d.pos.x <= x_hi &&
                        d.pos.y >= y_lo && d.pos.y <= y_hi &&
                        d.pos.z >= z_lo && d.pos.z <= z_hi) {
                        out_ids.push_back(did);
                    }
                });
            }
        }
    }
}

ClusterSummaryStats PersistentDefectRegistry::get_cluster_summary() const {
    if (!cluster_summary_dirty) return cached_cluster_summary;
    ClusterSummaryStats cs;
    for (const auto& [cid, c] : clusters) {
        (void)cid;
        if (c.size <= 0) continue;
        if (c.type == DefectType::VACANCY) {
            cs.vac_clusters++;
            if (c.size > cs.max_vac_cluster) cs.max_vac_cluster = c.size;
            cs.clus_v_count += c.size;
        } else {
            cs.int_clusters++;
            if (c.size > cs.max_int_cluster) cs.max_int_cluster = c.size;
            cs.clus_i_count += c.size;
        }
    }
    cached_cluster_summary = cs;
    cluster_summary_dirty = false;
    return cs;
}

void PersistentDefectRegistry::finalize_analyzed_component(
    DefectType target_type,
    const std::vector<int32_t>& cluster_members,
    const std::unordered_map<int32_t, PersistentCluster>& old_clusters,
    std::unordered_set<int32_t>& consumed_old_he,
    bool preserve_old_id
) {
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

        int32_t new_cid = create_cluster(target_type, cluster_members, b_vec, is_loop_flag, has_explicit_gliss, explicit_gliss, in_casc_eval, is_sft_flag, is_faulted_flag, is_rod_311_flag, rod_axis_vec, preserve_old_id ? best_old_cid : -1);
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
    } else if (!cluster_members.empty()) {
        defects[cluster_members[0]].cluster_id = -1;
        if (defects[cluster_members[0]].active) {
            iso_register(cluster_members[0]);
        }
    }
}

void PersistentDefectRegistry::perform_cluster_analysis(double connectivity_radius, bool allow_new_vac_clusters) {
    auto next_stamp = [&]() -> uint32_t {
        if (bfs_stamp.size() < defects.size()) {
            bfs_stamp.resize(defects.size(), 0);
        }
        if (++bfs_stamp_epoch == 0) {
            std::fill(bfs_stamp.begin(), bfs_stamp.end(), 0);
            bfs_stamp_epoch = 1;
        }
        return bfs_stamp_epoch;
    };

    bool do_full_rebuild = clusters_need_full_rebuild
                        || (std::abs(connectivity_radius - last_cluster_connectivity_radius) > 1.0e-9)
                        || (allow_new_vac_clusters && !last_allow_new_vac_clusters);

    if (!do_full_rebuild) {
        // Ensure clusters whose he_atoms were externally zeroed via get_cluster() are dissolved cleanly
        for (const auto& [cid, c] : clusters) {
            if (c.size <= 1 && c.he_atoms <= 0) {
                dirty_cluster_ids.push_back(cid);
            }
        }
        if (dirty_defect_ids.empty() && dirty_cluster_ids.empty() && dirty_positions.empty()) {
            last_allow_new_vac_clusters = allow_new_vac_clusters;
            return;
        }

        const uint32_t scope_epoch = next_stamp();
        std::vector<int32_t> scope_list;
        std::queue<int32_t> scope_q;
        std::unordered_set<int32_t> touched_old_cids;
        scope_list.reserve(64);

        auto enqueue_scope = [&](int32_t id) {
            if (id < 0 || id >= static_cast<int32_t>(defects.size())) return;
            if (!defects[id].active) return;
            if (bfs_stamp[static_cast<size_t>(id)] == scope_epoch) return;
            bfs_stamp[static_cast<size_t>(id)] = scope_epoch;
            scope_list.push_back(id);
            scope_q.push(id);
        };

        for (int32_t did : dirty_defect_ids) {
            enqueue_scope(did);
        }
        for (int32_t cid : dirty_cluster_ids) {
            auto cit = clusters.find(cid);
            if (cit == clusters.end()) continue;
            touched_old_cids.insert(cid);
            for (int32_t mdid : cit->second.defect_ids) {
                enqueue_scope(mdid);
            }
        }
        for (const Vector3D& dpos : dirty_positions) {
            auto nv = find_defects_in_sphere(dpos, connectivity_radius, DefectType::VACANCY);
            for (int32_t nid : nv) {
                if (!allow_new_vac_clusters && defects[nid].cluster_id < 0) continue;
                enqueue_scope(nid);
            }
            auto ni = find_defects_in_sphere(dpos, connectivity_radius, DefectType::INTERSTITIAL);
            for (int32_t nid : ni) {
                enqueue_scope(nid);
            }
        }

        while (!scope_q.empty()) {
            if (defects.size() > 256 && scope_list.size() > defects.size() / 3) {
                do_full_rebuild = true;
                break;
            }
            int32_t cur = scope_q.front();
            scope_q.pop();
            const DefectType cur_type = defects[cur].type;
            const int32_t ocid = defects[cur].cluster_id;
            if (ocid >= 0 && !touched_old_cids.count(ocid)) {
                auto cit = clusters.find(ocid);
                if (cit != clusters.end()) {
                    touched_old_cids.insert(ocid);
                    for (int32_t mdid : cit->second.defect_ids) {
                        enqueue_scope(mdid);
                    }
                }
            }
            if (!allow_new_vac_clusters && cur_type == DefectType::VACANCY && ocid < 0) {
                continue;
            }
            std::vector<int32_t> neighbors = find_defects_in_sphere(defects[cur].pos, connectivity_radius, cur_type);
            for (int32_t nid : neighbors) {
                if (!allow_new_vac_clusters && cur_type == DefectType::VACANCY && defects[nid].cluster_id < 0) {
                    continue;
                }
                enqueue_scope(nid);
            }
        }

        if (!do_full_rebuild) {
            std::unordered_map<int32_t, PersistentCluster> old_touched;
            old_touched.reserve(touched_old_cids.size());
            for (int32_t ocid : touched_old_cids) {
                auto cit = clusters.find(ocid);
                if (cit != clusters.end()) {
                    cluster_index_erase(ocid);
                    old_touched.emplace(ocid, std::move(cit->second));
                    clusters.erase(cit);
                }
            }

            std::sort(scope_list.begin(), scope_list.end());
            std::unordered_set<int32_t> consumed_old_he;
            const uint32_t comp_epoch = next_stamp();
            for (int32_t did : scope_list) {
                if (!defects[did].active || bfs_stamp[static_cast<size_t>(did)] == comp_epoch) continue;
                DefectType target_type = defects[did].type;
                if (!allow_new_vac_clusters && target_type == DefectType::VACANCY && defects[did].cluster_id < 0) {
                    bfs_stamp[static_cast<size_t>(did)] = comp_epoch;
                    continue;
                }
                std::vector<int32_t> cluster_members;
                std::queue<int32_t> q;
                bfs_stamp[static_cast<size_t>(did)] = comp_epoch;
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
                        if (bfs_stamp[static_cast<size_t>(nid)] != comp_epoch) {
                            bfs_stamp[static_cast<size_t>(nid)] = comp_epoch;
                            q.push(nid);
                        }
                    }
                }
                finalize_analyzed_component(target_type, cluster_members, old_touched, consumed_old_he, true);
            }

            for (const auto& [ocid, oc] : old_touched) {
                if (oc.he_atoms > 0 && !consumed_old_he.count(ocid)) {
                    push_released_he_event(oc.centroid, oc.he_atoms, false);
                }
            }

            dirty_defect_ids.clear();
            dirty_cluster_ids.clear();
            dirty_positions.clear();
            clusters_need_full_rebuild = false;
            cluster_summary_dirty = true;
            last_cluster_connectivity_radius = connectivity_radius;
            last_allow_new_vac_clusters = allow_new_vac_clusters;
            return;
        }
    }

    auto old_clusters = std::move(clusters);
    clusters.clear();
    reset_cluster_spatial_index();
    next_cluster_id = 0;
    std::unordered_set<int32_t> consumed_old_he;
    const uint32_t full_epoch = next_stamp();

    for (size_t i = 0; i < defects.size(); ++i) {
        int32_t did = static_cast<int32_t>(i);
        if (!defects[did].active || bfs_stamp[i] == full_epoch) continue;

        DefectType target_type = defects[did].type;
        if (!allow_new_vac_clusters && target_type == DefectType::VACANCY && defects[did].cluster_id < 0) {
            bfs_stamp[i] = full_epoch;
            continue;
        }
        std::vector<int32_t> cluster_members;
        std::queue<int32_t> q;

        bfs_stamp[i] = full_epoch;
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
                if (bfs_stamp[static_cast<size_t>(nid)] != full_epoch) {
                    bfs_stamp[static_cast<size_t>(nid)] = full_epoch;
                    q.push(nid);
                }
            }
        }

        finalize_analyzed_component(target_type, cluster_members, old_clusters, consumed_old_he, false);
    }

    // Safety net: any old bubble whose members all became inactive releases its He cleanly (zero leakage)
    for (const auto& [ocid, oc] : old_clusters) {
        if (oc.he_atoms > 0 && !consumed_old_he.count(ocid)) {
            push_released_he_event(oc.centroid, oc.he_atoms, false);
        }
    }

    dirty_defect_ids.clear();
    dirty_cluster_ids.clear();
    dirty_positions.clear();
    clusters_need_full_rebuild = false;
    cluster_summary_dirty = true;
    last_cluster_connectivity_radius = connectivity_radius;
    last_allow_new_vac_clusters = allow_new_vac_clusters;
}

SurfaceSweepResult PersistentDefectRegistry::sweep_defects_above_surface(
    const std::function<double(const Vector3D&)>& depth_below_surface_fn,
    const Vector3D* u_axis_hint,
    double max_surface_u_A
) {
    SurfaceSweepResult res;
    if (!depth_below_surface_fn) return res;
    if (active_vacancies <= 0 && active_interstitials <= 0) return res;

    std::vector<int32_t> to_sweep;
    if (u_axis_hint != nullptr && std::isfinite(max_surface_u_A)) {
        if (u_axis_hint->x > 0.999999 && std::abs(u_axis_hint->y) < 1e-9 && std::abs(u_axis_hint->z) < 1e-9) {
            const int64_t vx_max = static_cast<int64_t>(std::floor(max_surface_u_A / voxel_size));
            for (auto sit = vx_slices.begin(); sit != vx_slices.end() && sit->first <= vx_max; ++sit) {
                for (const VoxelKey& vk : sit->second.keys) {
                    const VoxelBucket* bkt = find_voxel_bucket(vk);
                    if (!bkt) continue;
                    bkt->for_each([&](int32_t did) {
                        const auto& d = defects[did];
                        if (d.active && depth_below_surface_fn(d.pos) < 0.0) {
                            to_sweep.push_back(did);
                        }
                    });
                }
            }
        } else {
            const double ux = u_axis_hint->x;
            const double uy = u_axis_hint->y;
            const double uz = u_axis_hint->z;
            for (const auto& [vx, slice] : vx_slices) {
                (void)vx;
                for (const VoxelKey& vk : slice.keys) {
                    double u_min_vox = ((ux >= 0.0) ? static_cast<double>(vk.x) : static_cast<double>(vk.x + 1)) * voxel_size * ux
                                     + ((uy >= 0.0) ? static_cast<double>(vk.y) : static_cast<double>(vk.y + 1)) * voxel_size * uy
                                     + ((uz >= 0.0) ? static_cast<double>(vk.z) : static_cast<double>(vk.z + 1)) * voxel_size * uz;
                    if (u_min_vox >= max_surface_u_A) continue;
                    const VoxelBucket* bkt = find_voxel_bucket(vk);
                    if (!bkt) continue;
                    bkt->for_each([&](int32_t did) {
                        const auto& d = defects[did];
                        if (d.active && depth_below_surface_fn(d.pos) < 0.0) {
                            to_sweep.push_back(did);
                        }
                    });
                }
            }
        }
    } else {
        for_each_defect_in_all_voxels([&](int32_t did) {
            const auto& d = defects[did];
            if (d.active && depth_below_surface_fn(d.pos) < 0.0) {
                to_sweep.push_back(did);
            }
        });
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
                    if (defects[rem_did].active) {
                        iso_register(rem_did);
                        dirty_defect_ids.push_back(rem_did);
                        dirty_positions.push_back(defects[rem_did].pos);
                    }
                }
            }
            cluster_index_erase(cid);
            clusters.erase(it);
            cluster_summary_dirty = true;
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
    isolated_vac_ids.clear();
    isolated_int_ids.clear();
    iso_pos.clear();
    voxel_slots.clear();
    voxel_live_count = 0;
    voxel_tomb_count = 0;
    voxel_buckets.clear();
    free_voxel_buckets.clear();
    overflow_voxel_map.clear();
    overflow_voxel_counts.clear();
    vx_slices.clear();
    voxel_slice_idx.clear();
    pending_amorph_check_ids.clear();
    clusters.clear();
    reset_cluster_spatial_index();
    strain_entries.clear();
    strain_2d_buckets.clear();
    depth_bounds_valid = false;
    min_vac_vx = 1;
    max_vac_vx = 0;
    min_int_vx = 1;
    max_int_vx = 0;
    free_defect_ids.clear();
    implanted_records.clear();
    released_he_events.clear();
    clusters_need_full_rebuild = true;
    cluster_summary_dirty = true;
    depth_cache_valid = false;
    last_cluster_connectivity_radius = -1.0;
    last_allow_new_vac_clusters = true;
    dirty_defect_ids.clear();
    dirty_cluster_ids.clear();
    dirty_positions.clear();
    bfs_stamp.clear();
    bfs_stamp_epoch = 0;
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
