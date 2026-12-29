import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

file_path = "g:/Files/Projects/BCA_Simulator/fcc_ed_table.md"
with open(file_path, 'r') as f:
    lines = f.readlines()

points_X = []
points_Y = []
values_Ed_cu_pt = []
values_Ed_al = []

min_al = 1000.0
min_cu = 1000.0
min_pt = 1000.0

parsed_data = []
for line in lines[2:]:
    parts = [p.strip() for p in line.split('|') if p.strip()]
    if len(parts) >= 6:
        a = float(parts[0])
        b = float(parts[1])
        c = float(parts[2])
        ed_al = float(parts[3])
        ed_cu = float(parts[4])
        ed_pt = float(parts[5])
        
        if ed_al < min_al: min_al = ed_al
        if ed_cu < min_cu: min_cu = ed_cu
        if ed_pt < min_pt: min_pt = ed_pt
        
        parsed_data.append((a, b, c, ed_al, ed_cu, ed_pt))

for a, b, c, ed_al, ed_cu, ed_pt in parsed_data:
    norm_al = ed_al / min_al
    norm_cu = ed_cu / min_cu
    norm_pt = ed_pt / min_pt
    
    # Cu and Pt average
    avg_cu_pt = (norm_cu + norm_pt) / 2.0
    
    u = 1.0
    v = b + c
    w = c
    
    norm = np.sqrt(u**2 + v**2 + w**2)
    xn, yn, zn = u/norm, v/norm, w/norm
    X = yn / (1 + xn)
    Y = zn / (1 + xn)
    
    points_X.append(X)
    points_Y.append(Y)
    values_Ed_cu_pt.append(avg_cu_pt)
    values_Ed_al.append(norm_al)

grid_x, grid_y = np.mgrid[0:0.45:500j, 0:0.4:500j]

def plot_map(values, title, filename, max_level=2.5):
    grid_z = griddata((points_X, points_Y), values, (grid_x, grid_y), method='cubic')

    mask = np.zeros_like(grid_x, dtype=bool)
    for i in range(grid_x.shape[0]):
        for j in range(grid_x.shape[1]):
            X_val = grid_x[i, j]
            Y_val = grid_y[i, j]
            if Y_val > X_val or Y_val < 0:
                mask[i, j] = True
            else:
                x = (1 - X_val**2 - Y_val**2) / (1 + X_val**2 + Y_val**2)
                y = 2 * X_val / (1 + X_val**2 + Y_val**2)
                if y > x:
                    mask[i, j] = True

    grid_z[mask] = np.nan

    plt.figure(figsize=(8, 7))
    cmap = plt.get_cmap('viridis') 
    contour = plt.contourf(grid_x, grid_y, grid_z, levels=np.linspace(1.0, max_level, 50), cmap=cmap, extend='max')
    plt.colorbar(contour, label='Normalized  / E_{d,min}$')

    plt.text(0, 0, '<100>', ha='right', va='top', fontsize=12)
    X_110 = (1/np.sqrt(2)) / (1 + 1/np.sqrt(2))
    plt.text(X_110, 0, '<110>', ha='left', va='top', fontsize=12)
    X_111 = (1/np.sqrt(3)) / (1 + 1/np.sqrt(3))
    plt.text(X_111, X_111, '<111>', ha='left', va='bottom', fontsize=12)

    x_bound = np.linspace(0, X_111, 100)
    plt.plot(x_bound, x_bound, 'k-', linewidth=1.5)

    x_bound2 = np.linspace(0, X_110, 100)
    plt.plot(x_bound2, np.zeros_like(x_bound2), 'k-', linewidth=1.5)

    x_bound3 = np.linspace(X_111, X_110, 100)
    y_bound3 = [np.sqrt(max(0, 1 - X_v**2 - 2*X_v)) for X_v in x_bound3]
    plt.plot(x_bound3, y_bound3, 'k-', linewidth=1.5)

    plt.axis('equal')
    plt.axis('off')
    plt.title(title)
    plt.savefig(filename, dpi=150, bbox_inches='tight')
    plt.close()

# Plot Universal FCC (Cu + Pt)
plot_map(values_Ed_cu_pt, 'Universal FCC Normalized $ Map (Cu + Pt)', 'g:/Files/Projects/BCA_Simulator/universal_fcc_ed_map_cu_pt.png', max_level=2.5)

# Plot Al Independent
plot_map(values_Ed_al, 'Independent Aluminum (Al) Normalized $ Map', 'g:/Files/Projects/BCA_Simulator/al_ed_map_normalized.png', max_level=1.8) # Al has a much lower max anisotropy (~1.6)

print("Done")
