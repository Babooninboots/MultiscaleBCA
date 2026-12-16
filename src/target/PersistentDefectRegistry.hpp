#pragma once

#include "../core/Vector3D.hpp"
#include "../core/EdTensor.hpp"
#include <vector>
#include <unordered_map>
#include <unordered_set>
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
        const Vector3D& rod_axis_in = {0.0, 0.0, 0.0}
    );
    void set_lattice_type(LatticeType lt) { lattice_type = lt; }
    LatticeType get_lattice_type() const { return lattice_type; }
    void set_c0(double c) { c0 = c; }
    double get_c0() const { return (c0 > 0.0) ? c0 : (1.633 * a0); }
    double get_atomic_volume_A3() const;
    void set_stacking_fault_energy(double sfe) { stacking_fault_energy_mJ_m2 = sfe; }
    double get_stacking_fault_energy() const { return stacking_fault_energy_mJ_m2; }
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

    // Damage-aware BCA ballistic dechanneling queries (O(1) voxel hash lookups)
    bool has_vacancy_at(const Vector3D& pos, double tol) const;
    double get_static_strain_variance(const Vector3D& pos) const;
    void query_interstitials_in_box(const Vector3D& center, double half_span, std::vector<Vector3D>& out_positions) const;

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
        const std::function<double(const Vector3D&)>& depth_below_surface_fn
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

    std::vector<PersistentDefect> defects;
    std::unordered_map<VoxelKey, std::vector<int32_t>, VoxelKeyHash> voxel_map;
    std::unordered_map<int32_t, PersistentCluster> clusters;
    std::vector<int32_t> free_defect_ids;
    std::vector<ImplantedIonRecord> implanted_records;
    std::vector<ReleasedHeEvent> released_he_events;

    VoxelKey get_voxel_key(const Vector3D& pos) const {
        return {
            static_cast<int64_t>(std::floor(pos.x / voxel_size)),
            static_cast<int64_t>(std::floor(pos.y / voxel_size)),
            static_cast<int64_t>(std::floor(pos.z / voxel_size))
        };
    }
};
