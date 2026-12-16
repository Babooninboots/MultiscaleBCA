#ifndef CLUSTER_DISTRIBUTION_ENGINE_HPP
#define CLUSTER_DISTRIBUTION_ENGINE_HPP

#include "../core/Vector3D.hpp"
#include "../core/EdTensor.hpp"
#include <vector>
#include <cmath>
#include <algorithm>
#include <functional>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

struct ExclusionCone {
    Vector3D dir;       // Unit direction vector from center
    double theta_excl;  // Exclusion half-angle in radians
    int cluster_size;   // Size of cluster claiming this cone
};

struct DiscreteClusterInstance {
    int size;           // Number of atoms in this cluster
    Vector3D position;  // Center position of the cluster
    Vector3D direction; // Unit direction from core center
    double radius;      // Distance from core center
};

class ClusterDistributionEngine {
public:
    static constexpr int MAX_BASELINE_SIZE = 6;
    static constexpr int NUM_RADIAL_BINS = 16;
    static constexpr double SIGMA_LOGNORMAL = 0.25;
    static constexpr double ALPHA_CSD = 1.7;

    double cdf_table[MAX_BASELINE_SIZE + 1][NUM_RADIAL_BINS];
    double d_NN;
    double a0;
    double delta_R_glide;

    ClusterDistributionEngine(LatticeType lattice, double a0, double delta_R_glide)
        : a0(a0), delta_R_glide(delta_R_glide) {
        if (lattice == LatticeType::FCC) {
            d_NN = a0 * std::sqrt(2.0) / 2.0;
        } else {
            // Default to BCC (111 direction)
            d_NN = a0 * std::sqrt(3.0) / 2.0;
        }
        build_lognormal_table();
    }

    void build_lognormal_table() {
        double eff_glide = std::max(a0, delta_R_glide);
        for (int n = 1; n <= MAX_BASELINE_SIZE; ++n) {
            double frac = (n - 1) / 5.0; // n=1 -> 0, n=6 -> 1
            double x0 = std::exp(std::log(eff_glide) - frac * std::log(eff_glide / a0));
            // Peak/mode of log-normal is exp(mu - sigma^2) => mu = ln(x0) + sigma^2
            double mu = std::log(x0) + SIGMA_LOGNORMAL * SIGMA_LOGNORMAL;

            double sum_p = 0.0;
            double probs[NUM_RADIAL_BINS];
            for (int k = 0; k < NUM_RADIAL_BINS; ++k) {
                double x_low = k * d_NN;
                double x_high = (k + 1) * d_NN;
                double erf_high = std::erf((std::log(x_high) - mu) / (std::sqrt(2.0) * SIGMA_LOGNORMAL));
                double erf_low = (x_low <= 1e-6) ? -1.0 : std::erf((std::log(x_low) - mu) / (std::sqrt(2.0) * SIGMA_LOGNORMAL));
                double p = 0.5 * (erf_high - erf_low);
                probs[k] = std::max(0.0, p);
                sum_p += probs[k];
            }

            if (sum_p > 1e-12) {
                double accum = 0.0;
                for (int k = 0; k < NUM_RADIAL_BINS; ++k) {
                    accum += probs[k] / sum_p;
                    cdf_table[n][k] = std::min(1.0, accum);
                }
                cdf_table[n][NUM_RADIAL_BINS - 1] = 1.0;
            } else {
                for (int k = 0; k < NUM_RADIAL_BINS; ++k) {
                    cdf_table[n][k] = 1.0;
                }
            }
        }
    }

    // Sample radial offset x > 0 beyond sigma_v, returns absolute radial distance r = sigma_v + x
    double sample_radius(int n, double sigma_v, double rand_val, double rand_intra) const {
        int eff_n = std::min(MAX_BASELINE_SIZE, std::max(1, n));
        int selected_bin = 0;
        for (int k = 0; k < NUM_RADIAL_BINS; ++k) {
            if (rand_val <= cdf_table[eff_n][k]) {
                selected_bin = k;
                break;
            }
        }
        double x = (selected_bin + rand_intra) * d_NN;
        return sigma_v + x;
    }

    // Effective physical dislocation loop radius in Angstroms
    double compute_loop_radius(int n) const {
        // A = n * Omega / |b|, in BCC Omega / |b| = a0^2 / sqrt(3)
        double factor = a0 * std::sqrt(std::max(1, n) / (M_PI * std::sqrt(3.0)));
        return std::max(0.5 * a0, factor);
    }

    // Angular half-angle of the exclusion cone in radians
    double compute_exclusion_angle(int n, double R) const {
        double r_loop = compute_loop_radius(n);
        if (R <= 1e-6) return M_PI;
        double sin_val = std::min(0.95, r_loop / R);
        return std::asin(sin_val);
    }

    // Check if new_dir with angle theta overlaps any existing exclusion cone
    static bool is_overlapping(const Vector3D& new_dir, double new_theta, const std::vector<ExclusionCone>& cones) {
        for (const auto& cone : cones) {
            double dot = new_dir.dot(cone.dir);
            double min_sep = new_theta + cone.theta_excl;
            if (min_sep >= M_PI) return true;
            if (dot >= std::cos(min_sep)) {
                return true; // Angle between directions < sum of exclusion angles
            }
        }
        return false;
    }

    // Partition an interstitial budget into discrete cluster sizes via power law P(s) ~ s^(-alpha)
    template <typename RandFunc>
    static std::vector<int> partition_clusters_power_law(int N_SIA, RandFunc&& get_rand) {
        std::vector<int> clusters;
        if (N_SIA <= 0) return clusters;

        double probs[MAX_BASELINE_SIZE + 1];
        double sum_p = 0.0;
        for (int s = 1; s <= MAX_BASELINE_SIZE; ++s) {
            probs[s] = std::pow(s, -ALPHA_CSD);
            sum_p += probs[s];
        }
        double cdf[MAX_BASELINE_SIZE + 1];
        double acc = 0.0;
        for (int s = 1; s <= MAX_BASELINE_SIZE; ++s) {
            acc += probs[s] / sum_p;
            cdf[s] = acc;
        }
        cdf[MAX_BASELINE_SIZE] = 1.0;

        int remaining = N_SIA;
        while (remaining > 0) {
            double r = get_rand();
            int s = 1;
            for (int j = 1; j <= MAX_BASELINE_SIZE; ++j) {
                if (r <= cdf[j]) {
                    s = j;
                    break;
                }
            }
            if (s > remaining) s = remaining;
            clusters.push_back(s);
            remaining -= s;
        }

        std::sort(clusters.begin(), clusters.end(), std::greater<int>());
        return clusters;
    }
};

#endif // CLUSTER_DISTRIBUTION_ENGINE_HPP
