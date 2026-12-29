import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import pandas as pd
import numpy as np
import os
from matplotlib.collections import LineCollection

def plot_trajectories_and_energy():
    if not os.path.exists('trajectories.txt'):
        print("trajectories.txt not found.")
        return

    print("Loading trajectory data...")
    df = pd.read_csv('trajectories.txt', sep=' ')
    
    # 1. Trajectory Visualization colored by Energy
    fig, ax = plt.subplots(figsize=(10, 6))
    plt.title('Ion Trajectories Colored by Kinetic Energy')
    plt.xlabel('Depth X (Angstroms)')
    plt.ylabel('Transverse Y (Angstroms)')
    
    grouped = df.groupby(['ion_index', 'particle_id'])
    
    lines = []
    energies = []
    
    for (ion_index, pid), group in grouped:
        x = group['x'].values
        y = group['y'].values
        e = group['E'].values
        
        points = np.array([x, y]).T.reshape(-1, 1, 2)
        segments = np.concatenate([points[:-1], points[1:]], axis=1)
        segment_energies = (e[:-1] + e[1:]) / 2.0
        
        lines.extend(segments)
        energies.extend(segment_energies)
        
    lines = np.array(lines)
    energies = np.array(energies)
    
    norm = mcolors.LogNorm(vmin=max(1.0, energies.min()), vmax=energies.max())
    lc = LineCollection(lines, cmap='inferno', norm=norm, alpha=0.7, linewidths=1.0)
    lc.set_array(energies)
    
    ax.add_collection(lc)
    ax.autoscale()
    
    cbar = fig.colorbar(lc, ax=ax)
    cbar.set_label('Kinetic Energy (eV)')
    
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig('trajectories_energy.png', dpi=300)
    
    # 2. Recoil Energy Distribution
    print("Calculating recoil energy distribution...")
    recoils = df[df['particle_id'] > 0].groupby(['ion_index', 'particle_id']).first()
    recoil_energies = recoils['E'].values
    
    plt.figure(figsize=(10, 6))
    plt.title('Initial Recoil Energy Distribution')
    plt.xlabel('Recoil Energy (eV)')
    plt.ylabel('Count')
    
    if len(recoil_energies) > 0:
        min_e = max(1.0, recoil_energies.min())
        max_e = recoil_energies.max()
        bins = np.logspace(np.log10(min_e), np.log10(max_e), 50)
        
        plt.hist(recoil_energies, bins=bins, color='steelblue', edgecolor='black', alpha=0.8)
        plt.xscale('log')
        plt.yscale('log')
    else:
        plt.text(0.5, 0.5, "No recoils found.", ha='center', va='center')
        
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig('recoil_distribution.png', dpi=300)

    # 3. 2D Heatmap: Depth vs Energy Deposited (Delta E)
    print("Generating Depth vs Energy Deposited Heatmap...")
    plt.figure(figsize=(10, 6))
    
    x_vals_all = []
    delta_e_vals = []
    
    for (ion_index, pid), group in grouped:
        x = group['x'].values
        e = group['E'].values
        # Delta E is the difference between current state and next state
        delta_e = e[:-1] - e[1:]
        x_start = x[:-1]
        
        x_vals_all.extend(x_start)
        delta_e_vals.extend(delta_e)
        
    x_vals_all = np.array(x_vals_all)
    delta_e_vals = np.array(delta_e_vals)
    
    # Filter out near-zero energy transfers to allow log scale
    valid_idx = delta_e_vals > 0.1
    x_vals_all = x_vals_all[valid_idx]
    delta_e_vals = delta_e_vals[valid_idx]
    
    if len(delta_e_vals) > 0:
        x_bins = np.linspace(min(0, x_vals_all.min()), x_vals_all.max(), 100)
        e_bins = np.logspace(np.log10(delta_e_vals.min()), np.log10(delta_e_vals.max()), 100)
        
        plt.hist2d(x_vals_all, delta_e_vals, bins=[x_bins, e_bins], norm=mcolors.LogNorm(), cmap='magma')
        plt.colorbar(label='Occurrence (Count)')
    
        plt.yscale('log')
        plt.title('Energy Deposition Distribution (Depth vs $\Delta)')
        plt.xlabel('Depth X (Angstroms)')
        plt.ylabel('Energy Deposited per Event $\Delta (eV)')
    else:
        plt.title('No valid energy transfers found')
        
    plt.tight_layout()
    plt.savefig('heatmap_depth_vs_energy.png', dpi=300)
    print("Saved heatmap_depth_vs_energy.png")

if __name__ == '__main__':
    plot_trajectories_and_energy()
