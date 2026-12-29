import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import os

def plot_subdomains():
    if not os.path.exists('subdomains.txt'):
        print("subdomains.txt not found.")
        return

    print("Loading subdomain data...")
    df = pd.read_csv('subdomains.txt', sep=' ')
    
    if df.empty:
        print("No subdomains found.")
        return
        
    plt.figure(figsize=(10, 6))
    plt.title('Sub-domain Volume Distribution')
    plt.xlabel('Subdomain Volume ($\AA^3$)')
    plt.ylabel('Number of Sub-domains')
    
    volumes = df['volume'].values
    
    min_vol = max(1.0, volumes.min())
    max_vol = volumes.max()
    
    # We want discrete bars for a column chart. 
    # Let's use fewer bins to make the column chart legible, or use the same logspace bins.
    bins = np.logspace(np.log10(min_vol), np.log10(max_vol), 15)
        
    counts, edges = np.histogram(volumes, bins=bins)
    
    # Width of bars in log scale
    widths = edges[1:] - edges[:-1]
    
    bars = plt.bar(edges[:-1], counts, width=widths, color='crimson', align='edge', edgecolor='black')
    
    # Add numbers above columns
    for bar, count in zip(bars, counts):
        if count > 0:
            plt.text(bar.get_x() + bar.get_width()/2.0, bar.get_height(), f'{int(count)}', 
                     ha='center', va='bottom', fontsize=9, fontweight='bold')
    
    plt.xscale('log')
    # Use a linear y-scale or symlog so the bars are easy to read with numbers
    plt.grid(True, axis='y', linestyle='--', alpha=0.6)
    
    plt.tight_layout()
    plt.savefig('subdomain_distribution.png', dpi=300)

    print("Generating defect cluster size prediction...")
    
    E_d = 40.0
    N_blast = 233  # BCC Fe acoustic blast threshold multiplier
    mu = N_blast * E_d  # 9.32 keV
    n_fr = 530
    S = 1.63
    Q = 0.8
    exponent = 1 + S - 1.5 * Q
    
    n_vals = np.arange(1, n_fr)
    G_n = (n_vals**(-S)) * ((1 - n_vals/n_fr)**exponent)
    G_n = G_n / G_n[0]
    
    plt.figure(figsize=(8, 6))
    plt.title(f'Predicted Final Defect Cluster Size Distribution\n(using $\\mu = {mu/1000:.2f}$ keV)')
    plt.xlabel('Number of Defects in Cluster ($n$)')
    plt.ylabel('Normalized Frequency $G(n, E)$')
    
    plt.plot(n_vals, G_n, '-', color='darkgreen', linewidth=2)
    plt.xscale('log')
    plt.yscale('log')
    plt.grid(True, linestyle='--', alpha=0.6)
    
    plt.tight_layout()
    plt.savefig('defect_cluster_prediction.png', dpi=300)

if __name__ == '__main__':
    plot_subdomains()
