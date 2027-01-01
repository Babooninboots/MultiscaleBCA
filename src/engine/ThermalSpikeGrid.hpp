#pragma once

#include "../core/Vector3D.hpp"
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <functional>
#include <string>
#include <set>

class PolyCrystalTopology;

struct GridIndex {
    int x, y, z;
    bool operator==(const GridIndex& o) const {
        return x == o.x && y == o.y && z == o.z;
    }
    bool operator<(const GridIndex& o) const {
        if (x != o.x) return x < o.x;
        if (y != o.y) return y < o.y;
        return z < o.z;
    }
};

namespace std {
    template <>
    struct hash<GridIndex> {
        size_t operator()(const GridIndex& k) const {
            size_t h1 = std::hash<int>()(k.x);
            size_t h2 = std::hash<int>()(k.y);
            size_t h3 = std::hash<int>()(k.z);
            return h1 ^ (h2 << 1) ^ (h3 << 2);
        }
    };
}

struct Subcascade {
    double volume;
    double energy;
    std::vector<GridIndex> cells;
    std::unordered_map<GridIndex, int> cell_layers;
    std::vector<GridIndex> topological_centers;
    int max_layer;
    std::set<GridIndex> shell_cells;
    int ballistic_displacements{0};
};

class ThermalSpikeGrid {
public:
    ThermalSpikeGrid(
        double cell_size,
        double atomic_density,
        double Tm,
        double T_ambient = 300.0,
        double latent_heat_eV = -1.0,
        double eta_eph_in = 0.92
    );

    double get_melt_threshold_eV() const { return E_m; }

    void set_poly_topology(
        const PolyCrystalTopology* topo, 
        double gb_melt_factor = 0.75, 
        double alpha_perp = 0.45, 
        double alpha_para = 1.50
    ) {
        poly_topo = topo;
        melt_factor = gb_melt_factor;
        kapitza_alpha_perp = alpha_perp;
        wetting_alpha_para = alpha_para;
    }

    void deposit_energy(const Vector3D& pos, double energy);
    void deposit_ballistic_displacement(const Vector3D& pos);

    std::vector<Subcascade> analyze_subdomains(double shell_energy_cutoff);

    double get_total_raw_energy_eV() const;
    std::vector<std::pair<GridIndex, double>> get_submolten_cells() const;

    // Effective near-surface thermal-spike characteristic radius R_s [A] (handles low-energy sub-mu cascades)
    double compute_surface_spike_radius_A(
        double depth_cutoff_A,
        double fallback_min_A,
        const std::function<double(const Vector3D&)>& depth_fn
    ) const;

    void export_cells(int ion_index, const std::string& filename);

    const std::unordered_map<GridIndex, double>& get_grid() const { return grid; }

private:
    double cell_size;
    double E_m;
    double cell_volume;
    double eta_eph{0.92};
    
    std::unordered_map<GridIndex, double> grid;
    std::unordered_map<GridIndex, int> disp_grid;
    std::unordered_map<GridIndex, int> cell_domains;

    const PolyCrystalTopology* poly_topo{nullptr};
    double melt_factor{0.75};
    double kapitza_alpha_perp{0.45};
    double wetting_alpha_para{1.50};
};
