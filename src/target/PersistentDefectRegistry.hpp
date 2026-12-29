#pragma once

#include "../core/Vector3D.hpp"
#include "../core/EdTensor.hpp"
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <map>
#include <limits>
#include <cstdint>
#include <string>
#include <functional>
#include <memory>

enum class DefectType : uint8_t {
    VACANCY = 0,
    INTERSTITIAL = 1
};

class PolyCrystalTopology;
class AmorphizationField;

struct PersistentDefect {
    int32_t id;
    DefectType type;
    Vector3D pos;
    int32_t cluster_id{-1};
    double creation_dpa{0.0};
    bool active{true};
};

struct PersistentCluster {
    int32_t id;
    DefectType type;
    int32_t size{0};
    Vector3D centroid{0.0, 0.0, 0.0};
    double radius{0.0};
    Vector3D burgers_vector{0.0, 0.0, 0.0};
    bool is_loop{false};
    bool is_glissile{false};
    bool in_cascade_evaluated{false};
    bool is_sft{false};
    bool is_faulted{false};
    bool is_rod_311{false};
    Vector3D rod_axis{0.0, 0.0, 0.0};
    double rod_length_A{0.0};
    int32_t he_atoms{0};                         // Trapped helium atoms m inside vacancy cavity/bubble (0 for non-He runs)
    double bubble_pressure_GPa{0.0};             // Cached Carnahan-Starling internal He pressure (GPa)
    bool is_gb_bubble{false};                    // True if anchored on a polycrystalline GB plane (lenticular lens)
    uint32_t gb_patch_id{0xFFFFFFFFu};           // Owning GB patch ID (INVALID_PATCH_ID if bulk)
    int32_t gb_grain_i{-1};                      // Adjacent grain i across GB facet
    int32_t gb_grain_j{-1};                      // Adjacent grain j across GB facet
    Vector3D gb_normal{0.0, 0.0, 0.0};           // Unit normal to GB plane
    double gb_dihedral_rad{1.5707963267948966};  // Equilibrium dihedral half-angle psi (pi/2 = spherical)
    double lens_a_A{0.0};                        // In-plane equatorial radius a_gb (A)
    double lens_c_A{0.0};                        // Normal half-thickness c_gb (A)
    std::vector<int32_t> defect_ids;

    bool is_bubble() const { return type == DefectType::VACANCY && he_atoms > 0; }
};

struct ReleasedHeEvent {
    Vector3D pos{0.0, 0.0, 0.0};
    int32_t count{0};
    bool to_surface{false};
};

struct SurfaceSweepResult {
    int swept_vacancies{0};
    int swept_interstitials{0};
    int32_t swept_he_atoms{0};
    std::vector<Vector3D> swept_vac_positions;
    std::vector<Vector3D> swept_sia_positions;
};

struct ClusterSummaryStats {
    int vac_clusters{0};
    int int_clusters{0};
    int max_vac_cluster{0};
    int max_int_cluster{0};
    int clus_v_count{0};
    int clus_i_count{0};
};

/** Stopped incident ion tracked outside host V/I defect reaction pools (e.g., future He solutes). */
struct ImplantedIonRecord {
    int ion_index{0};
    int Z{0};
    double M{0.0};
    Vector3D pos{0.0, 0.0, 0.0};
    double depth_A{0.0};
    double final_E_eV{0.0};
};

struct VoxelKey {
    int64_t x, y, z;
    bool operator==(const VoxelKey& o) const {
        return x == o.x && y == o.y && z == o.z;
    }
};

struct VoxelKeyHash {
    std::size_t operator()(const VoxelKey& k) const noexcept {
        std::size_t h = 14695981039346656037ULL;
        h ^= std::hash<int64_t>()(k.x) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<int64_t>()(k.y) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<int64_t>()(k.z) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

class PersistentDefectRegistry {
public:
    explicit PersistentDefectRegistry(double voxel_size = 6.0, double a0 = 2.866);

    // Spatial indexing & insertion
    int32_t add_defect(DefectType type, const Vector3D& pos, double dpa = 0.0);
    void remove_defect(int32_t defect_id);

    // Cluster management
    int32_t create_cluster(
        DefectType type,
        const std::vector<int32_t>& defect_ids,
        const Vector3D& b_vec = {0,0,0},
        bool is_loop_flag = false,
        bool has_explicit_glissile = false,
        bool explicit_glissile = false,
        bool in_cascade_eval = false,
        bool is_sft_flag = false,
        bool is_faulted_flag = false,
        bool is_rod_311_flag = false,
        const Vector3D& rod_axis_in = {0.0, 0.0, 0.0},
        int32_t preferred_cid = -1
    );
    void set_lattice_type(LatticeType lt) { lattice_type = lt; }
    LatticeType get_lattice_type() const { return lattice_type; }
    void set_c0(double c) { c0 = c; }
    double get_c0() const { return (c0 > 0.0) ? c0 : (1.633 * a0); }
    double get_atomic_volume_A3() const;
    void set_stacking_fault_energy(double sfe) { stacking_fault_energy_mJ_m2 = sfe; }
    double get_stacking_fault_energy() const { return stacking_fault_energy_mJ_m2; }
    void set_pbc_frame(bool active, double L_v, double L_w, const Vector3D& u_ax, const Vector3D& v_ax, const Vector3D& w_ax);
    void remove_cluster(int32_t cluster_id);
    void delete_cluster_and_defects(int32_t cluster_id);
    void shrink_cluster(int32_t cluster_id, int defects_to_remove);
    // Mass-conserving emission of defects from a cluster back into isolated free point defects
    int emit_defects_from_cluster(
        int32_t cluster_id,
        int count_to_emit,
        double shell_offset_A,
        const std::function<Vector3D(const Vector3D&)>& apply_bc = nullptr
    );
    void absorb_into_cluster(int32_t cluster_id, const std::vector<int32_t>& new_defect_ids);
    void translate_cluster(int32_t cluster_id, const Vector3D& disp, const std::function<Vector3D(const Vector3D&)>& apply_bc = nullptr);
    void recompute_cluster_geometry(int32_t cluster_id);

    // Compute robust effective damage depth along depth_axis (quantile-based D_98,V + 2*a0)
    double compute_active_damage_depth_A(
        const Vector3D& depth_axis,
        double min_depth_A = 20.0,
        double quantile = 0.98
    ) const;

    // Two-way symmetrical athermal spontaneous recombination (SRV)
    // Returns pair of <recombined_new_I, recombined_new_V>
    std::pair<int, int> apply_athermal_recombination(
        std::vector<PersistentDefect>& new_defects, 
        double srv_radius,
        const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp = nullptr
    );

    // Spatial query methods
    std::vector<int32_t> find_defects_in_sphere(
        const Vector3D& center, 
        double radius, 
        DefectType filter_type, 
        bool active_only = true,
        const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp = nullptr
    ) const;

    int32_t find_nearest_defect(
        const Vector3D& pos, 
        double max_radius, 
        DefectType filter_type,
        const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp = nullptr
    ) const;

    std::vector<int32_t> find_clusters_in_sphere(
        const Vector3D& center, 
        double radius, 
        DefectType filter_type,
        const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp = nullptr
    ) const;

    // Zero-allocation ballistic capture lookup for an incoming interstitial against existing SIA clusters
    int32_t find_trapping_interstitial_cluster(
        const Vector3D& sia_pos,
        double r_capture,
        const std::function<Vector3D(const Vector3D&, const Vector3D&)>& min_disp = nullptr
    ) const;

    // Damage-aware BCA ballistic dechanneling queries (O(1) flat open-addressing voxel hash lookups)
    bool has_vacancy_at(const Vector3D& pos, double tol) const;
    double get_static_strain_variance(const Vector3D& pos) const;
    void query_interstitials_in_box(const Vector3D& center, double half_span, std::vector<Vector3D>& out_positions) const;
    void query_vacancies_in_box(const Vector3D& center, double half_span, std::vector<Vector3D>& out_positions) const;
    void query_vacancies_in_aabb(const Vector3D& min_corner, const Vector3D& max_corner, std::vector<Vector3D>& out_positions) const;
    void query_interstitials_in_aabb(const Vector3D& min_corner, const Vector3D& max_corner, std::vector<Vector3D>& out_positions) const;
    void query_defect_ids_in_aabb(const Vector3D& min_corner, const Vector3D& max_corner, std::vector<int32_t>& out_ids) const;
    void for_each_defect_in_all_voxels(const std::function<void(int32_t)>& fn) const;
    const std::vector<int32_t>& get_pending_amorph_check_ids() const { return pending_amorph_check_ids; }
    void clear_pending_amorph_check_ids() { pending_amorph_check_ids.clear(); }
    ClusterSummaryStats get_cluster_summary() const;

    // O(1) compact lists of active isolated monomers (cluster_id < 0)
    const std::vector<int32_t>& get_isolated_vacancy_ids() const { return isolated_vac_ids; }
    const std::vector<int32_t>& get_isolated_interstitial_ids() const { return isolated_int_ids; }
    int get_isolated_vacancy_count() const { return static_cast<int>(isolated_vac_ids.size()); }
    int get_isolated_interstitial_count() const { return static_cast<int>(isolated_int_ids.size()); }

    // Cluster identification in target
    void perform_cluster_analysis(double connectivity_radius, bool allow_new_vac_clusters = true);

    // Accessors
    const PersistentDefect& get_defect(int32_t id) const { return defects[id]; }
    PersistentDefect& get_defect(int32_t id) { return defects[id]; }
    const PersistentCluster& get_cluster(int32_t id) const { return clusters.at(id); }
    PersistentCluster& get_cluster(int32_t id) { return clusters.at(id); }

    const std::unordered_map<int32_t, PersistentCluster>& get_all_clusters() const { return clusters; }
    const std::vector<PersistentDefect>& get_all_defects() const { return defects; }

    int32_t count_active_vacancies() const { return active_vacancies; }
    int32_t count_active_interstitials() const { return active_interstitials; }
    int64_t count_cluster_he_atoms() const;
    std::vector<ReleasedHeEvent> drain_released_he_events();
    void push_released_he_event(const Vector3D& pos, int32_t count, bool to_surface = false);

    // Open-surface mass exchange & isolated implanted species ledger
    void add_sputtered_atoms(int64_t count) { if (count > 0) sputtered_atoms += count; }
    void add_surface_absorbed_interstitials(int64_t count) { if (count > 0) surface_absorbed_interstitials += count; }
    void add_surface_absorbed_vacancies(int64_t count) { if (count > 0) surface_absorbed_vacancies += count; }
    void record_implanted_ion(const ImplantedIonRecord& rec) {
        implanted_ions++;
        implanted_records.push_back(rec);
    }
    void record_backscattered_ion(int64_t count = 1) { if (count > 0) backscattered_ions += count; }

    int64_t get_sputtered_atoms() const { return sputtered_atoms; }
    int64_t get_surface_absorbed_interstitials() const { return surface_absorbed_interstitials; }
    int64_t get_surface_absorbed_vacancies() const { return surface_absorbed_vacancies; }
    int64_t get_implanted_ions() const { return implanted_ions; }
    int64_t get_backscattered_ions() const { return backscattered_ions; }
    const std::vector<ImplantedIonRecord>& get_implanted_records() const { return implanted_records; }

    /** Check open-surface host displacement balance: (V_bulk + V_GB + V_am) - (I_bulk + I_GB + I_am) == N_sputtered + N_I_surf - N_V_surf. */
    bool assert_open_surface_mass_conservation(
        int64_t gb_v_abs = 0,
        int64_t gb_i_abs = 0,
        int64_t am_v_abs = 0,
        int64_t am_i_abs = 0
    ) const;

    /** Dissolve any clusters in touched_cids that have shrunk to size <= 1 back into isolated monomers. */
    void dissolve_lone_monomer_clusters(const std::vector<int32_t>& touched_cids);

    /**
     * Sweep active bulk defects uncovered into vacuum (depth_below_surface_fn(pos) < 0) by a receding dynamic surface.
     * Removes each uncovered defect cleanly (updating/dissolving parent clusters) and credits surface_absorbed_vacancies /
     * surface_absorbed_interstitials so exact host mass conservation holds identically.
     */
    SurfaceSweepResult sweep_defects_above_surface(
        const std::function<double(const Vector3D&)>& depth_below_surface_fn,
        const Vector3D* u_axis_hint = nullptr,
        double max_surface_u_A = std::numeric_limits<double>::infinity()
    );

    // Serialization
    void export_to_file(const std::string& filename) const;
    void export_ovito_defect_table(
        const std::string& filename,
        const PolyCrystalTopology* topology = nullptr,
        const Vector3D& depth_axis = {1.0, 0.0, 0.0},
        const AmorphizationField* amorph_field = nullptr
    ) const;
    bool import_from_file(const std::string& filename);

    void clear();

private:
    double voxel_size;
    double a0;
    double c0{0.0};
    LatticeType lattice_type{LatticeType::BCC};
    double stacking_fault_energy_mJ_m2{80.0};
    int32_t next_defect_id{0};
    int32_t next_cluster_id{0};
    int32_t active_vacancies{0};
    int32_t active_interstitials{0};
    int64_t sputtered_atoms{0};
    int64_t surface_absorbed_interstitials{0};
    int64_t surface_absorbed_vacancies{0};
    int64_t implanted_ions{0};
    int64_t backscattered_ions{0};

    struct VoxelBucket {
        static constexpr uint8_t kSmallCap = 4;
        int32_t small_ids[kSmallCap]{};
        uint8_t n_small{0};
        std::vector<int32_t> extra_ids;

        bool empty() const noexcept { return n_small == 0 && extra_ids.empty(); }
        void clear() noexcept { n_small = 0; extra_ids.clear(); }
        void push_back(int32_t id) {
            if (n_small < kSmallCap) {
                small_ids[n_small++] = id;
            } else {
                extra_ids.push_back(id);
            }
        }
        bool erase_one(int32_t id) {
            for (uint8_t i = 0; i < n_small; ++i) {
                if (small_ids[i] == id) {
                    if (!extra_ids.empty()) {
                        small_ids[i] = extra_ids.back();
                        extra_ids.pop_back();
                    } else {
                        small_ids[i] = small_ids[--n_small];
                    }
                    return true;
                }
            }
            for (size_t i = 0; i < extra_ids.size(); ++i) {
                if (extra_ids[i] == id) {
                    extra_ids[i] = extra_ids.back();
                    extra_ids.pop_back();
                    return true;
                }
            }
            return false;
        }
        template <typename Fn>
        void for_each(Fn&& fn) const {
            for (uint8_t i = 0; i < n_small; ++i) fn(small_ids[i]);
            for (int32_t id : extra_ids) fn(id);
        }
    };

    struct FlatVoxelSlot {
        uint64_t key_bits{0}; // 0=empty, 1=tombstone, bit63=1 valid packed (vx, vy, vz)
        uint32_t vac_cnt{0};
        uint32_t int_cnt{0};
        int32_t bucket_idx{-1};
        uint32_t _pad{0};
    };

    struct VxSlice {
        std::vector<VoxelKey> keys;
        int32_t vac_count{0};
        int32_t int_count{0};
    };

    struct StrainClusterEntry {
        double cx{0.0};
        double cy{0.0};
        double cz{0.0};
        double coeff{0.0};   // (alpha_disl * |b| * r_d^2)^2 [A^6]
        double core_sq{0.0}; // r_d^2 + a0^2 [A^2]
    };

    std::vector<PersistentDefect> defects;
    std::vector<int32_t> isolated_vac_ids;
    std::vector<int32_t> isolated_int_ids;
    std::vector<int32_t> iso_pos; // index by defect_id; -1 if not active isolated monomer

    // Open-addressing flat voxel hash map + pooled inline-4 buckets (overflow fallback for extreme coords)
    std::vector<FlatVoxelSlot> voxel_slots;
    size_t voxel_live_count{0};
    size_t voxel_tomb_count{0};
    std::vector<VoxelBucket> voxel_buckets;
    std::vector<int32_t> free_voxel_buckets;
    std::unordered_map<VoxelKey, int32_t, VoxelKeyHash> overflow_voxel_map;
    std::unordered_map<VoxelKey, std::pair<uint32_t, uint32_t>, VoxelKeyHash> overflow_voxel_counts;

    std::map<int64_t, VxSlice> vx_slices;
    std::unordered_map<VoxelKey, size_t, VoxelKeyHash> voxel_slice_idx;
    std::vector<int32_t> pending_amorph_check_ids;
    std::unordered_map<int32_t, PersistentCluster> clusters;
    std::vector<int32_t> free_defect_ids;
    std::vector<ImplantedIonRecord> implanted_records;
    std::vector<ReleasedHeEvent> released_he_events;

    // Optional lateral PBC frame for exact periodic cluster spatial queries
    bool pbc_enabled{false};
    double pbc_Lv{0.0};
    double pbc_Lw{0.0};
    Vector3D pbc_u_axis{1.0, 0.0, 0.0};
    Vector3D pbc_v_axis{0.0, 1.0, 0.0};
    Vector3D pbc_w_axis{0.0, 0.0, 1.0};

    // Cluster centroid spatial hash for O(1) ballistic trapping & sphere queries
    std::unordered_map<VoxelKey, std::vector<int32_t>, VoxelKeyHash> cluster_spatial_map;
    std::unordered_map<int32_t, VoxelKey> cluster_cell_of;
    mutable double max_cluster_radius_A{0.0};
    mutable bool max_cluster_radius_dirty{false};

    // Lazy 2D lateral bucket cache for Quaglieri-Hobler static strain variance
    mutable bool strain_cache_dirty{true};
    mutable std::vector<StrainClusterEntry> strain_entries;
    mutable double strain_cell_size_A{64.0};
    mutable std::unordered_map<uint64_t, std::vector<uint32_t>> strain_2d_buckets;

    // Lazy depth-slice bounds cache for fast-skipping empty vacancy/interstitial depth ranges
    mutable bool depth_bounds_valid{false};
    mutable int64_t min_vac_vx{1};
    mutable int64_t max_vac_vx{0};
    mutable int64_t min_int_vx{1};
    mutable int64_t max_int_vx{0};

    // Dirty-cached O(1) cluster summary & active depth quantile
    mutable ClusterSummaryStats cached_cluster_summary;
    mutable bool cluster_summary_dirty{true};
    mutable bool depth_cache_valid{false};
    mutable Vector3D cached_depth_axis{0.0, 0.0, 0.0};
    mutable double cached_depth_min_A{0.0};
    mutable double cached_depth_quantile{0.0};
    mutable double cached_depth_result_A{0.0};

    void ensure_depth_bounds() const;
    void ensure_max_cluster_radius() const;
    void ensure_strain_cache() const;

    void iso_register(int32_t did);
    void iso_unregister(int32_t did);

    double get_cluster_cell_size() const { return std::max(20.0, 4.0 * a0); }
    VoxelKey get_cluster_cell_key(const Vector3D& pos) const {
        const double cs = get_cluster_cell_size();
        return {
            static_cast<int64_t>(std::floor(pos.x / cs)),
            static_cast<int64_t>(std::floor(pos.y / cs)),
            static_cast<int64_t>(std::floor(pos.z / cs))
        };
    }
    void cluster_index_upsert(int32_t cid, const Vector3D& centroid, double radius);
    void cluster_index_erase(int32_t cid);
    void erase_cluster_entry(int32_t cid);
    void reset_cluster_spatial_index();

    int32_t alloc_voxel_bucket();
    void free_voxel_bucket(int32_t idx);
    void voxel_table_rehash(size_t new_cap);
    const VoxelBucket* find_voxel_bucket(const VoxelKey& vk, uint32_t* out_vac = nullptr, uint32_t* out_int = nullptr) const;
    size_t voxel_occupied_count() const noexcept { return voxel_live_count + overflow_voxel_map.size(); }

    void voxel_insert_defect(const VoxelKey& vk, int32_t did, DefectType type);
    void voxel_erase_defect(const VoxelKey& vk, int32_t did, DefectType type);

    // Incremental local cluster analysis state (dirty tracking + epoch-stamped BFS)
    bool clusters_need_full_rebuild{true};
    double last_cluster_connectivity_radius{-1.0};
    bool last_allow_new_vac_clusters{true};
    std::vector<int32_t> dirty_defect_ids;
    std::vector<int32_t> dirty_cluster_ids;
    std::vector<Vector3D> dirty_positions;
    std::vector<uint32_t> bfs_stamp;
    uint32_t bfs_stamp_epoch{0};

    void finalize_analyzed_component(
        DefectType target_type,
        const std::vector<int32_t>& cluster_members,
        const std::unordered_map<int32_t, PersistentCluster>& old_clusters,
        std::unordered_set<int32_t>& consumed_old_he,
        bool preserve_old_id = false
    );

    VoxelKey get_voxel_key(const Vector3D& pos) const {
        return {
            static_cast<int64_t>(std::floor(pos.x / voxel_size)),
            static_cast<int64_t>(std::floor(pos.y / voxel_size)),
            static_cast<int64_t>(std::floor(pos.z / voxel_size))
        };
    }
};
