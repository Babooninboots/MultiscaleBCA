import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# Data points for Fe
data_fe = [
    [1, 0, 0, 17],
    [1, 1, 0, 40],
    [1, 1, 1, 20],
    [2, 1, 0, 30],
    [4, 3, 0, 35],
    [4, 1, 0, 22],
    [2, 1, 1, 40],
    [4, 1, 1, 25],
    [2, 2, 1, 30],
    [4, 4, 1, 45],
    [4, 4, 3, 25],
    [3, 2, 1, 55],
    [4, 3, 1, 60],
    [3, 1, 1, 30],
    [5, 3, 1, 50],
    [6, 5, 1, 55],
    [3, 3, 2, 25],
    [5, 4, 3, 35],
]

# Data points for W
data_w = [
    [1, 0, 0, 45],
    [1, 1, 0, 130],
    [1, 1, 1, 45],
    [2, 1, 0, 80],
    [4, 3, 0, 110],
    [4, 1, 0, 55],
    [2, 1, 1, 65],
    [4, 1, 1, 50],
    [2, 2, 1, 100],
    [4, 4, 1, 120],
    [4, 4, 3, 70],
    [3, 2, 1, 220],
    [4, 3, 1, 180],
    [3, 1, 1, 55],
    [5, 3, 1, 160],
    [6, 5, 1, 140],
    [3, 3, 2, 80],
    [5, 4, 3, 100],
]

def create_normalized_map(data, ed_min, name, cmap='plasma', outfile=''):
    points_X = []
    points_Y = []
    values_Ed_norm = []
    
    for u, v, w, ed in data:
        norm = np.sqrt(u**2 + v**2 + w**2)
        xn, yn, zn = u/norm, v/norm, w/norm
        X = yn / (1 + xn)
        Y = zn / (1 + xn)
        
        points_X.append(X)
        points_Y.append(Y)
        values_Ed_norm.append(ed / ed_min)
        
    grid_x, grid_y = np.mgrid[0:0.45:500j, 0:0.4:500j]
    grid_z = griddata((points_X, points_Y), values_Ed_norm, (grid_x, grid_y), method='cubic')
    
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
    # We can fix the vmin/vmax to 1.0 -> 5.0 to easily compare the materials
    contour = plt.contourf(grid_x, grid_y, grid_z, levels=np.linspace(1.0, 5.0, 50), cmap=cmap, extend='max')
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
    plt.title(f'Normalized Ed Anisotropy Map for {name}')
    plt.savefig(outfile, dpi=150, bbox_inches='tight')
    plt.close()

create_normalized_map(data_fe, 17.0, 'BCC Fe', 'plasma', 'C:/Users/babooninboots/.gemini/antigravity/brain/07739714-53bc-4b3a-94f2-0d6bc789a02e/rebuilt_ed_map_fe_norm.png')
create_normalized_map(data_w, 45.0, 'BCC W', 'jet', 'C:/Users/babooninboots/.gemini/antigravity/brain/07739714-53bc-4b3a-94f2-0d6bc789a02e/rebuilt_ed_map_w_norm.png')

print("Done")
