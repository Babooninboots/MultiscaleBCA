import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import pandas as pd
import numpy as np
import os

def plot_thermal_spike():
    if not os.path.exists('molten_cells.txt'):
        print("molten_cells.txt not found.")
        return

    print("Loading molten cells data...")
    df = pd.read_csv('molten_cells.txt', sep=' ')
    
    if df.empty:
        print("No molten cells found.")
        return
        
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    ax.set_title('Thermal Spike Map (Single Cascade)')
    ax.set_xlabel('X (Angstroms)')
    ax.set_ylabel('Y (Angstroms)')
    ax.set_zlabel('Z (Angstroms)')
    
    # Calculate volume of each domain
    # Cell size is 5 A, so cell volume is 125 A^3
    cell_volume = 125.0  
    domain_counts = df['domain_id'].value_counts()
    domain_volumes = domain_counts * cell_volume
    
    # Map the volume back to each cell
    df['volume'] = df['domain_id'].map(domain_volumes)
    
    # Sort the dataframe so that smaller (or larger) volumes are drawn in a specific order if desired
    # We will just plot them. Using a log norm since volumes can span orders of magnitude.
    norm = mcolors.LogNorm(vmin=df['volume'].min(), vmax=df['volume'].max())
    
    scatter = ax.scatter(df['x'], df['y'], df['z'], c=df['volume'], cmap='plasma', 
                         norm=norm, s=20, alpha=0.8, edgecolors='k', linewidth=0.5)
    
    cbar = plt.colorbar(scatter, ax=ax, pad=0.1)
    cbar.set_label('Sub-domain Volume ($\AA^3$)')
    
    # Keep aspect ratio roughly equal
    max_range = np.array([df['x'].max()-df['x'].min(), df['y'].max()-df['y'].min(), df['z'].max()-df['z'].min()]).max() / 2.0
    mid_x = (df['x'].max()+df['x'].min()) * 0.5
    mid_y = (df['y'].max()+df['y'].min()) * 0.5
    mid_z = (df['z'].max()+df['z'].min()) * 0.5
    
    ax.set_xlim(mid_x - max_range, mid_x + max_range)
    ax.set_ylim(mid_y - max_range, mid_y + max_range)
    ax.set_zlim(mid_z - max_range, mid_z + max_range)

    plt.tight_layout()
    plt.savefig('thermal_spike_map.png', dpi=300)
    print("Saved thermal_spike_map.png")

if __name__ == '__main__':
    plot_thermal_spike()
