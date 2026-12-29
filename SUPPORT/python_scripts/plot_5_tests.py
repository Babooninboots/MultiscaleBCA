import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import pandas as pd
import numpy as np
import os

def generate_summary():
    if not os.path.exists('subdomains.txt'):
        print("subdomains.txt not found.")
        return

    print("Loading subdomain data...")
    df_sub = pd.read_csv('subdomains.txt', sep=' ')
    
    # Extract number of subdomains for each of the 5 cascades
    summary_data = []
    
    fig = plt.figure(figsize=(20, 4))
    
    for i in range(5):
        # Data for this ion
        ion_data = df_sub[df_sub['ion_index'] == i]
        num_grid_sub = ion_data['grid_subdomains'].iloc[0] if not ion_data.empty else 0
        num_gridless_sub = ion_data['gridless_subdomains'].iloc[0] if not ion_data.empty else 0
        
        summary_data.append({
            'Cascade': i+1,
            'Grid Subdomains': num_grid_sub,
            'Gridless Subcascades': num_gridless_sub
        })
        
        # Load cells for this ion
        cell_file = f'molten_cells_{i}.txt'
        if os.path.exists(cell_file):
            df_cells = pd.read_csv(cell_file, sep=' ')
            
            if not df_cells.empty:
                ax = fig.add_subplot(1, 5, i+1, projection='3d')
                ax.set_title(f'Cascade {i+1} (100 keV)\n{num_grid_sub} Sub-domains')
                
                # Calculate volume
                cell_volume = 125.0
                domain_counts = df_cells['domain_id'].value_counts()
                domain_volumes = domain_counts * cell_volume
                df_cells['volume'] = df_cells['domain_id'].map(domain_volumes)
                
                norm = mcolors.LogNorm(vmin=125, vmax=df_cells['volume'].max())
                scatter = ax.scatter(df_cells['x'], df_cells['y'], df_cells['z'], c=df_cells['volume'], cmap='plasma', 
                                     norm=norm, s=10, alpha=0.6, edgecolors='none')
                
                max_range = np.array([df_cells['x'].max()-df_cells['x'].min(), df_cells['y'].max()-df_cells['y'].min(), df_cells['z'].max()-df_cells['z'].min()]).max() / 2.0
                mid_x = (df_cells['x'].max()+df_cells['x'].min()) * 0.5
                mid_y = (df_cells['y'].max()+df_cells['y'].min()) * 0.5
                mid_z = (df_cells['z'].max()+df_cells['z'].min()) * 0.5
                
                ax.set_xlim(mid_x - max_range, mid_x + max_range)
                ax.set_ylim(mid_y - max_range, mid_y + max_range)
                ax.set_zlim(mid_z - max_range, mid_z + max_range)
                
                ax.set_xticklabels([])
                ax.set_yticklabels([])
                ax.set_zticklabels([])

    cbar_ax = fig.add_axes([0.92, 0.15, 0.01, 0.7])
    cbar = fig.colorbar(scatter, cax=cbar_ax)
    cbar.set_label('Sub-domain Volume ($\AA^3$)')
    
    plt.subplots_adjust(left=0.02, right=0.9, wspace=0.1)
    plt.savefig('thermal_spike_5_tests.png', dpi=300)
    print("Saved thermal_spike_5_tests.png")
    
    summary_df = pd.DataFrame(summary_data)
    print("\n=== Summary of 100 keV Tests ===")
    print(summary_df.to_string(index=False))

if __name__ == '__main__':
    generate_summary()
