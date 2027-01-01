#include "ThermalSpikeGrid.hpp"
#include "../target/PolyCrystalTopology.hpp"
#include <cmath>
#include <queue>
#include <unordered_set>
#include <fstream>
#include <set>
#include <algorithm>

namespace {
// 1D Squared Euclidean Distance Transform via Lower Parabolic Envelope
// (Felzenszwalb & Huttenlocher, Theory of Computing 8, 415-428, 2012)
void edt_1d(const std::vector<double>& f, std::vector<double>& d, int n) {
    std::vector<int> v(n);
    std::vector<double> z(n + 1);
    int k = 0;
    v[0] = 0;
    z[0] = -1e20;
    z[1] = +1e20;
    for (int q = 1; q < n; ++q) {
        double s = ((f[q] + static_cast<double>(q * q)) - (f[v[k]] + static_cast<double>(v[k] * v[k])))
                   / static_cast<double>(2 * q - 2 * v[k]);
        while (s <= z[k]) {
            --k;
            s = ((f[q] + static_cast<double>(q * q)) - (f[v[k]] + static_cast<double>(v[k] * v[k])))
                / static_cast<double>(2 * q - 2 * v[k]);
        }
        ++k;
        v[k] = q;
        z[k] = s;
        z[k + 1] = +1e20;
    }
    k = 0;
    for (int q = 0; q < n; ++q) {
        while (z[k + 1] < static_cast<double>(q)) {
            ++k;
        }
        double dx = static_cast<double>(q - v[k]);
        d[q] = dx * dx + f[v[k]];
    }
}
} // anonymous namespace

ThermalSpikeGrid::ThermalSpikeGrid(
    double cell_size,
    double atomic_density,
    double Tm,
    double T_ambient,
    double latent_heat_eV,
    double eta_eph_in
)
    : cell_size(cell_size), eta_eph(std::clamp(eta_eph_in, 0.05, 1.0)) {
    cell_volume = cell_size * cell_size * cell_size;
    // Enthalpy of melting per atom: Dulong-Petit sensible heat from T_ambient to Tm
    // plus material-specific latent heat of fusion (defaulting to Richard's rule 1.15 * k_B * Tm for metals;
    // e.g. 0.520 eV/atom = 3.58 * k_B * Tm for covalent Silicon)
    double k_B = 8.617333262e-5; // eV/K
    double T_amb = std::max(0.0, T_ambient);
    double dT = std::max(0.0, Tm - T_amb);
    double delta_H_m = (latent_heat_eV > 0.0) ? latent_heat_eV : (1.15 * k_B * Tm);
    double E_m_atom = 3.0 * k_B * dT + delta_H_m;
    double N_atoms = cell_volume * atomic_density;
    E_m = N_atoms * E_m_atom;
}

void ThermalSpikeGrid::deposit_energy(const Vector3D& pos, double energy) {
    if (energy <= 0.0 || pos.x < 0.0) return;
    int ix = static_cast<int>(std::floor(pos.x / cell_size));
    int iy = static_cast<int>(std::floor(pos.y / cell_size));
    int iz = static_cast<int>(std::floor(pos.z / cell_size));
    grid[{ix, iy, iz}] += energy;
}

void ThermalSpikeGrid::deposit_ballistic_displacement(const Vector3D& pos) {
    if (pos.x < 0.0) return;
    int ix = static_cast<int>(std::floor(pos.x / cell_size));
    int iy = static_cast<int>(std::floor(pos.y / cell_size));
    int iz = static_cast<int>(std::floor(pos.z / cell_size));
    disp_grid[{ix, iy, iz}] += 1;
}

double ThermalSpikeGrid::get_total_raw_energy_eV() const {
    double total = 0.0;
    for (const auto& [idx, energy] : grid) {
        if (energy > 0.0 && idx.x >= 0) total += energy;
    }
    return total;
}

std::vector<std::pair<GridIndex, double>> ThermalSpikeGrid::get_submolten_cells() const {
    std::vector<std::pair<GridIndex, double>> out;
    out.reserve(grid.size());
    for (const auto& [idx, energy] : grid) {
        if (energy > 0.0 && idx.x >= 0 && cell_domains.find(idx) == cell_domains.end()) {
            out.push_back({idx, energy});
        }
    }
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
        if (a.second != b.second) return a.second > b.second;
        return a.first < b.first;
    });
    return out;
}

std::vector<Subcascade> ThermalSpikeGrid::analyze_subdomains(double shell_energy_cutoff) {
    // Apply a conserved 3x3x3 3D Gaussian thermal-spike diffusion kernel (sigma_th = 0.65 * cell_size)
    // with material-dependent electron-phonon coupling efficiency eta_eph (0.92 metals; ~0.60 Si)
    const double sigma_th = 0.65;
    double kernel[3][3][3];
    double k_sum = 0.0;
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                double r2 = static_cast<double>(dx*dx + dy*dy + dz*dz);
                double w = std::exp(-r2 / (2.0 * sigma_th * sigma_th));
                kernel[dx + 1][dy + 1][dz + 1] = w;
                k_sum += w;
            }
        }
    }
    for (int dx = 0; dx < 3; ++dx)
        for (int dy = 0; dy < 3; ++dy)
            for (int dz = 0; dz < 3; ++dz)
                kernel[dx][dy][dz] /= k_sum;

    std::unordered_map<GridIndex, double> smoothed_grid;
    smoothed_grid.reserve(grid.size() * 4);
    for (const auto& [idx, energy] : grid) {
        if (energy <= 0.0 || idx.x < 0) continue;
        double damped_E = energy * eta_eph;

        if (poly_topo != nullptr) {
            Vector3D c_pos{(idx.x + 0.5) * cell_size, (idx.y + 0.5) * cell_size, (idx.z + 0.5) * cell_size};
            PolyVoxel vox_c = poly_topo->get_voxel_at(c_pos);

            double mod_kernel[3][3][3];
            double sum_mod = 0.0;
            for (int dx = -1; dx <= 1; ++dx) {
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dz = -1; dz <= 1; ++dz) {
                        if (idx.x + dx < 0) {
                            // Front vacuum boundary (x < 0): adiabatic reflection at free surface x = 0
                            mod_kernel[dx + 1][dy + 1][dz + 1] = 0.0;
                            continue;
                        }
                        double w = kernel[dx + 1][dy + 1][dz + 1];
                        Vector3D n_pos{(idx.x + dx + 0.5) * cell_size, (idx.y + dy + 0.5) * cell_size, (idx.z + dz + 0.5) * cell_size};
                        PolyVoxel vox_n = poly_topo->get_voxel_at(n_pos);

                        if (vox_c.is_gb_voxel && vox_n.is_gb_voxel) {
                            w *= wetting_alpha_para; // Tangential GB wetting
                        } else if (vox_c.grain_id != vox_n.grain_id) {
                            w *= kapitza_alpha_perp; // Cross-boundary Kapitza thermal resistance
                        }
                        mod_kernel[dx + 1][dy + 1][dz + 1] = w;
                        sum_mod += w;
                    }
                }
            }

            double inv_sum = (sum_mod > 1e-12) ? (1.0 / sum_mod) : 1.0;
            for (int dx = -1; dx <= 1; ++dx) {
                if (idx.x + dx < 0) continue;
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dz = -1; dz <= 1; ++dz) {
                        GridIndex n_idx{idx.x + dx, idx.y + dy, idx.z + dz};
                        smoothed_grid[n_idx] += damped_E * (mod_kernel[dx + 1][dy + 1][dz + 1] * inv_sum);
                    }
                }
            }
        } else {
            double valid_sum = 0.0;
            for (int dx = -1; dx <= 1; ++dx) {
                if (idx.x + dx < 0) continue;
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dz = -1; dz <= 1; ++dz) {
                        valid_sum += kernel[dx + 1][dy + 1][dz + 1];
                    }
                }
            }
            double inv_valid = (valid_sum > 1e-12) ? (1.0 / valid_sum) : 1.0;
            for (int dx = -1; dx <= 1; ++dx) {
                if (idx.x + dx < 0) continue;
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dz = -1; dz <= 1; ++dz) {
                        GridIndex n_idx{idx.x + dx, idx.y + dy, idx.z + dz};
                        smoothed_grid[n_idx] += damped_E * (kernel[dx + 1][dy + 1][dz + 1] * inv_valid);
                    }
                }
            }
        }
    }

    std::unordered_set<GridIndex> unvisited_molten;
    for (const auto& [idx, energy] : smoothed_grid) {
        double threshold = E_m;
        if (poly_topo != nullptr) {
            Vector3D c_pos{(idx.x + 0.5) * cell_size, (idx.y + 0.5) * cell_size, (idx.z + 0.5) * cell_size};
            PolyVoxel vox = poly_topo->get_voxel_at(c_pos);
            if (vox.is_gb_voxel) {
                threshold = E_m * melt_factor; // GB pre-melting
            }
        }
        if (energy >= threshold) {
            unvisited_molten.insert(idx);
        }
    }
    
    std::vector<Subcascade> subdomains;
    std::vector<GridIndex> offsets;
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                if (dx != 0 || dy != 0 || dz != 0) {
                    offsets.push_back({dx, dy, dz});
                }
            }
        }
    }
    
    int domain_id = 0;
    while (!unvisited_molten.empty()) {
        GridIndex start = *unvisited_molten.begin();
        unvisited_molten.erase(start);
        
        Subcascade sub;
        sub.energy = 0.0;
        
        std::queue<GridIndex> q;
        q.push(start);
        cell_domains[start] = domain_id;
        
        std::unordered_set<GridIndex> sub_set;
        double raw_energy_sum = 0.0;
        double smoothed_energy_sum = 0.0;
        while (!q.empty()) {
            GridIndex curr = q.front();
            q.pop();
            
            sub.cells.push_back(curr);
            sub_set.insert(curr);
            smoothed_energy_sum += smoothed_grid[curr];
            auto raw_it = grid.find(curr);
            if (raw_it != grid.end()) {
                raw_energy_sum += raw_it->second * eta_eph;
            }
            auto disp_it = disp_grid.find(curr);
            if (disp_it != disp_grid.end()) {
                sub.ballistic_displacements += disp_it->second;
            }
            
            for (const auto& off : offsets) {
                GridIndex neighbor = {curr.x + off.x, curr.y + off.y, curr.z + off.z};
                
                if (unvisited_molten.find(neighbor) != unvisited_molten.end()) {
                    unvisited_molten.erase(neighbor);
                    q.push(neighbor);
                    cell_domains[neighbor] = domain_id;
                }
            }
        }
        sub.energy = std::max(raw_energy_sum, smoothed_energy_sum);
        
        sub.volume = sub.cells.size() * cell_volume;
        
        // --- EXACT 3D EUCLIDEAN DISTANCE TRANSFORM (EDT) & REGIONAL MAXIMA ---
        int min_x = sub.cells[0].x, max_x = sub.cells[0].x;
        int min_y = sub.cells[0].y, max_y = sub.cells[0].y;
        int min_z = sub.cells[0].z, max_z = sub.cells[0].z;
        for (const auto& c : sub.cells) {
            if (c.x < min_x) min_x = c.x; if (c.x > max_x) max_x = c.x;
            if (c.y < min_y) min_y = c.y; if (c.y > max_y) max_y = c.y;
            if (c.z < min_z) min_z = c.z; if (c.z > max_z) max_z = c.z;
        }

        // Pad bounding box by 1 voxel on all sides so exterior non-molten cells (f = 0) bound the domain
        const int x0 = min_x - 1, nx = (max_x - min_x) + 3;
        const int y0 = min_y - 1, ny = (max_y - min_y) + 3;
        const int z0 = min_z - 1, nz = (max_z - min_z) + 3;

        auto idx3 = [ny, nz](int ix, int iy, int iz) -> size_t {
            return static_cast<size_t>((ix * ny + iy) * nz + iz);
        };

        const double INF_DIST = 1e18;
        std::vector<double> d_grid(static_cast<size_t>(nx) * ny * nz, 0.0);
        for (const auto& c : sub.cells) {
            d_grid[idx3(c.x - x0, c.y - y0, c.z - z0)] = INF_DIST;
        }

        // Pass 1: 1D EDT along X
        {
            std::vector<double> f_line(nx), d_line(nx);
            for (int iy = 0; iy < ny; ++iy) {
                for (int iz = 0; iz < nz; ++iz) {
                    for (int ix = 0; ix < nx; ++ix) f_line[ix] = d_grid[idx3(ix, iy, iz)];
                    edt_1d(f_line, d_line, nx);
                    for (int ix = 0; ix < nx; ++ix) d_grid[idx3(ix, iy, iz)] = d_line[ix];
                }
            }
        }
        // Pass 2: 1D EDT along Y
        {
            std::vector<double> f_line(ny), d_line(ny);
            for (int ix = 0; ix < nx; ++ix) {
                for (int iz = 0; iz < nz; ++iz) {
                    for (int iy = 0; iy < ny; ++iy) f_line[iy] = d_grid[idx3(ix, iy, iz)];
                    edt_1d(f_line, d_line, ny);
                    for (int iy = 0; iy < ny; ++iy) d_grid[idx3(ix, iy, iz)] = d_line[iy];
                }
            }
        }
        // Pass 3: 1D EDT along Z
        {
            std::vector<double> f_line(nz), d_line(nz);
            for (int ix = 0; ix < nx; ++ix) {
                for (int iy = 0; iy < ny; ++iy) {
                    for (int iz = 0; iz < nz; ++iz) f_line[iz] = d_grid[idx3(ix, iy, iz)];
                    edt_1d(f_line, d_line, nz);
                    for (int iz = 0; iz < nz; ++iz) d_grid[idx3(ix, iy, iz)] = d_line[iz];
                }
            }
        }

        std::unordered_map<GridIndex, int> d2_map;
        d2_map.reserve(sub.cells.size());
        int max_d2 = 0;
        sub.max_layer = 0;
        GridIndex global_max_cell = sub.cells[0];

        for (const auto& cell : sub.cells) {
            double d2_val = d_grid[idx3(cell.x - x0, cell.y - y0, cell.z - z0)];
            int d2_int = std::max(1, static_cast<int>(std::llround(d2_val)));
            d2_map[cell] = d2_int;
            int layer = std::max(0, static_cast<int>(std::floor(std::sqrt(static_cast<double>(d2_int)) - 1.0 + 1e-9)));
            sub.cell_layers[cell] = layer;
            if (layer > sub.max_layer) {
                sub.max_layer = layer;
            }
            if (d2_int > max_d2) {
                max_d2 = d2_int;
                global_max_cell = cell;
            }
        }

        // Extract multi-lobe topological centers via Connected-Plateau Regional Maxima of EDT
        std::unordered_set<GridIndex> visited_plateau;
        visited_plateau.reserve(sub.cells.size());
        std::vector<std::pair<int, GridIndex>> candidate_centers;

        for (const auto& cell : sub.cells) {
            if (visited_plateau.find(cell) != visited_plateau.end()) continue;
            int val = d2_map[cell];
            // Suppress single-voxel surface bumps when the subdomain possesses a deeper core
            if (max_d2 > 1 && val <= 1) {
                visited_plateau.insert(cell);
                continue;
            }

            std::queue<GridIndex> pq;
            pq.push(cell);
            visited_plateau.insert(cell);
            std::vector<GridIndex> plateau;
            bool is_regional_max = true;

            while (!pq.empty()) {
                GridIndex curr = pq.front();
                pq.pop();
                plateau.push_back(curr);

                for (const auto& off : offsets) {
                    GridIndex nb = {curr.x + off.x, curr.y + off.y, curr.z + off.z};
                    auto it = d2_map.find(nb);
                    if (it != d2_map.end()) {
                        if (it->second > val) {
                            is_regional_max = false;
                        } else if (it->second == val && visited_plateau.find(nb) == visited_plateau.end()) {
                            visited_plateau.insert(nb);
                            pq.push(nb);
                        }
                    }
                }
            }

            if (is_regional_max && !plateau.empty()) {
                double sx = 0.0, sy = 0.0, sz = 0.0;
                for (const auto& p : plateau) {
                    sx += p.x; sy += p.y; sz += p.z;
                }
                GridIndex center_pt = {
                    static_cast<int>(std::llround(sx / plateau.size())),
                    static_cast<int>(std::llround(sy / plateau.size())),
                    static_cast<int>(std::llround(sz / plateau.size()))
                };
                candidate_centers.push_back({val, center_pt});
            }
        }

        // Sort candidate centers descending by squared Euclidean depth
        std::sort(candidate_centers.begin(), candidate_centers.end(),
                  [](const std::pair<int, GridIndex>& a, const std::pair<int, GridIndex>& b) {
                      return a.first > b.first;
                  });

        // Inscribed-sphere non-maximum suppression and topological saddle check
        std::vector<std::pair<int, GridIndex>> filtered_centers;
        for (const auto& cand : candidate_centers) {
            bool suppressed = false;
            double r_cand = std::sqrt(static_cast<double>(cand.first));
            for (const auto& kept : filtered_centers) {
                double dx = static_cast<double>(cand.second.x - kept.second.x);
                double dy = static_cast<double>(cand.second.y - kept.second.y);
                double dz = static_cast<double>(cand.second.z - kept.second.z);
                double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
                double r_kept = std::sqrt(static_cast<double>(kept.first));

                // Criterion A: Inscribed sphere overlap (two distinct lobes must not have overlapping cores)
                if (dist <= (r_kept + r_cand)) {
                    suppressed = true;
                    break;
                }

                // Criterion B: Topological & thermal saddle check along the connecting line
                double e_kept = smoothed_grid.count(kept.second) ? smoothed_grid[kept.second] : E_m;
                double e_cand = smoothed_grid.count(cand.second) ? smoothed_grid[cand.second] : E_m;
                double ref_energy = std::min(e_kept, e_cand);
                double ref_radius = std::min(r_kept, r_cand);

                int steps = std::max(2, static_cast<int>(std::round(dist * 2.0)));
                double min_depth_along_line = ref_radius;
                double min_energy_along_line = ref_energy;
                for (int s = 1; s < steps; ++s) {
                    double t = static_cast<double>(s) / static_cast<double>(steps);
                    GridIndex pt = {
                        static_cast<int>(std::llround(kept.second.x * (1.0 - t) + cand.second.x * t)),
                        static_cast<int>(std::llround(kept.second.y * (1.0 - t) + cand.second.y * t)),
                        static_cast<int>(std::llround(kept.second.z * (1.0 - t) + cand.second.z * t))
                    };
                    auto e_it = smoothed_grid.find(pt);
                    double e_pt = (e_it != smoothed_grid.end()) ? e_it->second : 0.0;
                    if (e_pt < min_energy_along_line) {
                        min_energy_along_line = e_pt;
                    }
                    auto it = d2_map.find(pt);
                    double d_pt = (it != d2_map.end()) ? std::sqrt(static_cast<double>(it->second)) : 0.0;
                    if (d_pt < min_depth_along_line) {
                        min_depth_along_line = d_pt;
                    }
                }

                // Distinct lobes require both a >= 40% geometric neck constriction and a genuine thermal saddle drop (< 0.70 * E_ref)
                bool has_geometric_saddle = (min_depth_along_line <= 0.60 * ref_radius);
                bool has_thermal_saddle = (min_energy_along_line <= 0.70 * ref_energy) && (min_energy_along_line <= 0.85 * E_m || min_depth_along_line > 0.0);
                if (!has_geometric_saddle || !has_thermal_saddle) {
                    suppressed = true;
                    break;
                }
            }
            if (!suppressed) {
                filtered_centers.push_back(cand);
            }
        }

        for (const auto& fc : filtered_centers) {
            sub.topological_centers.push_back(fc.second);
        }
        if (sub.topological_centers.empty()) {
            sub.topological_centers.push_back(global_max_cell);
        }

        if (sub.energy > shell_energy_cutoff) {
            std::set<GridIndex> core_set(sub.cells.begin(), sub.cells.end());
            for (const auto& cell : sub.cells) {
                for (int dx = -3; dx <= 3; ++dx) {
                    for (int dy = -3; dy <= 3; ++dy) {
                        for (int dz = -3; dz <= 3; ++dz) {
                            GridIndex neighbor = {cell.x + dx, cell.y + dy, cell.z + dz};
                            if (core_set.find(neighbor) == core_set.end()) {
                                sub.shell_cells.insert(neighbor);
                            }
                        }
                    }
                }
            }
        }
        
        subdomains.push_back(sub);
        domain_id++;
    }
    
    return subdomains;
}

void ThermalSpikeGrid::export_cells(int ion_index, const std::string& filename) {
    std::ofstream out(filename);
    out << "x y z domain_id\n";
    for (const auto& [idx, d_id] : cell_domains) {
        double cx = idx.x * cell_size + cell_size / 2.0;
        double cy = idx.y * cell_size + cell_size / 2.0;
        double cz = idx.z * cell_size + cell_size / 2.0;
        out << cx << " " << cy << " " << cz << " " << d_id << "\n";
    }
}

double ThermalSpikeGrid::compute_surface_spike_radius_A(
    double depth_cutoff_A,
    double fallback_min_A,
    const std::function<double(const Vector3D&)>& depth_fn
) const {
    double e_sum = 0.0;
    Vector3D centroid{0.0, 0.0, 0.0};
    struct SurfCell {
        Vector3D pos;
        double e;
    };
    std::vector<SurfCell> active_cells;
    active_cells.reserve(grid.size());

    for (const auto& [cell, e_dep] : grid) {
        if (e_dep <= 0.0) continue;
        Vector3D c_pos{
            (static_cast<double>(cell.x) + 0.5) * cell_size,
            (static_cast<double>(cell.y) + 0.5) * cell_size,
            (static_cast<double>(cell.z) + 0.5) * cell_size
        };
        double d_below = depth_fn ? depth_fn(c_pos) : c_pos.x;
        if (d_below >= -cell_size && d_below <= depth_cutoff_A) {
            e_sum += e_dep;
            centroid += c_pos * e_dep;
            active_cells.push_back({c_pos, e_dep});
        }
    }

    double r_floor = std::max(1.0, fallback_min_A);
    if (e_sum <= 1.0e-12 || active_cells.empty()) {
        return r_floor;
    }

    centroid = centroid * (1.0 / e_sum);
    double r2_sum = 0.0;
    for (const auto& sc : active_cells) {
        Vector3D diff = sc.pos - centroid;
        r2_sum += sc.e * diff.length_squared();
    }
    double r_gyr = std::sqrt(r2_sum / e_sum);

    // Equivalent molten-sphere radius from deposited nuclear energy and local melting enthalpy density
    double em_density = (cell_volume > 1.0e-12 && E_m > 1.0e-12) ? (E_m / cell_volume) : 0.05;
    double vol_eq = (e_sum * eta_eph) / std::max(1.0e-6, em_density);
    double r_melt = std::cbrt((3.0 * vol_eq) / (4.0 * M_PI));

    return std::max({r_floor, r_gyr, r_melt});
}

