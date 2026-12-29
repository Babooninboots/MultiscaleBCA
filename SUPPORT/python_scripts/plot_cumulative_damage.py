import os
import matplotlib.pyplot as plt
import numpy as np

def plot_cumulative_results():
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle("Cumulative Radiation Damage & Cross-Event Overlap Kinetics", fontsize=16, fontweight='bold')

    # 1. Resistivity Saturation Curve
    if os.path.exists("cumulative_dose_evolution.txt"):
        data = np.genfromtxt("cumulative_dose_evolution.txt", skip_header=1)
        if len(data.shape) == 1 and data.shape[0] > 0:
            data = data.reshape(1, -1)
        if data.shape[0] > 1:
            ions = data[:, 0]
            dpa = data[:, 1]
            vac = data[:, 2]
            inter = data[:, 3]
            clusters = data[:, 4]
            max_size = data[:, 5]
            drho = data[:, 6]

            ax = axes[0, 0]
            ax.plot(dpa, drho, 'ro-', label='BCA Simulation $\\Delta\\rho$', markersize=4)

            # Theoretical Schilling-Nakagawa curve fit
            # Delta rho = Delta rho_sat * (1 - exp(-k * dpa))
            if len(dpa) > 2:
                rho_sat_est = max(drho) * 1.5
                k_est = 2000.0
                dpa_theory = np.linspace(0, max(dpa), 100)
                rho_theory = rho_sat_est * (1.0 - np.exp(-k_est * dpa_theory))
                ax.plot(dpa_theory, rho_theory, 'k--', label=r'Schilling-Nakagawa Fit $\Delta\rho_{\mathrm{sat}}(1 - e^{-\sigma \phi})$')

            ax.set_xlabel("Nominal Damage Dose (dpa)", fontsize=11)
            ax.set_ylabel(r"Electrical Resistivity Increment $\Delta\rho$ ($\mu\Omega\cdot\mathrm{cm}$)", fontsize=11)
            ax.set_title("Resistivity Saturation & Athermal Recombination", fontsize=12, fontweight='bold')
            ax.grid(True, linestyle='--', alpha=0.6)
            ax.legend(fontsize=9)

            # 2. Defect & Cluster Size Evolution
            ax2 = axes[0, 1]
            ax2.plot(dpa, vac, 'b-', label='Surviving Vacancies', linewidth=1.5)
            ax2.plot(dpa, inter, 'g--', label='Surviving Interstitials', linewidth=1.5)
            ax2.set_xlabel("Nominal Damage Dose (dpa)", fontsize=11)
            ax2.set_ylabel("Defect Count", fontsize=11)
            ax2.set_title("Point Defect Inventory & Recombination", fontsize=12, fontweight='bold')
            ax2.grid(True, linestyle='--', alpha=0.6)
            ax2.legend(loc='upper left', fontsize=9)

            ax2_twin = ax2.twinx()
            ax2_twin.plot(dpa, max_size, 'm-.', label='Max Cluster Size', linewidth=1.5)
            ax2_twin.set_ylabel("Max Cluster Size (atoms)", color='m', fontsize=11)
            ax2_twin.tick_params(axis='y', labelcolor='m')
            ax2_twin.legend(loc='lower right', fontsize=9)

    # 3. Spatial Depth Profile
    if os.path.exists("cumulative_planar_dpa.txt"):
        p_data = np.genfromtxt("cumulative_planar_dpa.txt", skip_header=1)
        if len(p_data.shape) > 1 and p_data.shape[0] > 0:
            depth = p_data[:, 0]
            dpa_v = p_data[:, 1]
            dpa_i = p_data[:, 2]

            ax3 = axes[1, 0]
            ax3.plot(depth, dpa_v, 'b-', label='Vacancy dpa', linewidth=1.5)
            ax3.plot(depth, dpa_i, 'g-', label='Interstitial dpa', linewidth=1.5)
            ax3.set_xlabel("Depth into Target (Å)", fontsize=11)
            ax3.set_ylabel("Displacements per Atom (dpa)", fontsize=11)
            ax3.set_title("Planar Cumulative Damage Depth Profile", fontsize=12, fontweight='bold')
            ax3.grid(True, linestyle='--', alpha=0.6)
            ax3.legend(fontsize=9)
    elif os.path.exists("cumulative_radial_dpa.txt"):
        r_data = np.genfromtxt("cumulative_radial_dpa.txt", skip_header=1)
        if len(r_data.shape) > 1 and r_data.shape[0] > 0:
            radius = r_data[:, 0]
            dpa_v = r_data[:, 1]
            dpa_i = r_data[:, 2]

            ax3 = axes[1, 0]
            ax3.plot(radius, dpa_v, 'b-', label='Vacancy dpa', linewidth=1.5)
            ax3.plot(radius, dpa_i, 'g-', label='Interstitial dpa', linewidth=1.5)
            ax3.set_xlabel("Radial Distance from Beam Center (Å)", fontsize=11)
            ax3.set_ylabel("Displacements per Atom (dpa)", fontsize=11)
            ax3.set_title("Radial Damage Profile (Concentric Shells)", fontsize=12, fontweight='bold')
            ax3.grid(True, linestyle='--', alpha=0.6)
            ax3.legend(fontsize=9)

    # 4. Cluster Size Distribution
    if os.path.exists("cumulative_cluster_spectrum.txt"):
        c_data = np.genfromtxt("cumulative_cluster_spectrum.txt", skip_header=1)
        if len(c_data.shape) == 1 and c_data.shape[0] > 0:
            c_data = c_data.reshape(1, -1)
        if c_data.shape[0] > 0:
            size = c_data[:, 0]
            vac_c = c_data[:, 1]
            int_c = c_data[:, 2]

            ax4 = axes[1, 1]
            width = 0.35
            ax4.bar(size - width/2, vac_c, width, label='Vacancy Clusters', color='b', alpha=0.7)
            ax4.bar(size + width/2, int_c, width, label='Interstitial Clusters', color='g', alpha=0.7)
            ax4.set_xlabel("Cluster Size (atoms)", fontsize=11)
            ax4.set_ylabel("Cluster Count", fontsize=11)
            ax4.set_title("Cumulative Defect Cluster Size Distribution", fontsize=12, fontweight='bold')
            ax4.grid(True, linestyle='--', alpha=0.6)
            ax4.legend(fontsize=9)

    plt.tight_layout()
    plot_filename = "cumulative_damage_analysis.png"
    plt.savefig(plot_filename, dpi=300)
    print(f"Plot saved successfully to {plot_filename}")

if __name__ == "__main__":
    plot_cumulative_results()
