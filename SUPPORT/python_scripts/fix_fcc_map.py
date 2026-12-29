import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# Data format: [u, v, w, Cu_Ed, Pt_Ed]
data = [
    [1, 0, 0, 21.0, 37.0],
    [1, 1, 0, 23.0, 39.0],
    [1, 1, 1, 45.0, 75.0],
    [2, 1, 0, 29.0, 47.0],
    [4, 3, 0, 20.0, 34.0],
    [4, 1, 0, 20.0, 35.0],
    [2, 1, 1, 20.5, 35.0],
    [4, 1, 1, 22.0, 38.0],
    [2, 2, 1, 24.0, 40.0],
    [4, 4, 1, 21.0, 35.0],
    [4, 4, 3, 36.0, 55.0],
    [3, 2, 1, 33.0, 40.0],
    [4, 3, 1, 26.0, 38.0],
    [3, 1, 1, 21.0, 36.0],
    [5, 3, 1, 32.0, 45.0],
    [6, 5, 1, 22.0, 36.0],
    [3, 3, 2, 40.0, 65.0],
    [5, 4, 3, 38.0, 60.0]
]

cu_min = 20.0
pt_min = 34.0

table_md = "| a (100) | b (110) | c (111) | Direction | Cu Norm | Pt Norm | FCC Universal Avg (Cu+Pt) |\n"
table_md += "| :---: | :---: | :---: | :---: | :---: | :---: | :---: |\n"

points_X = []
points_Y = []
values_Ed_avg = []

for u, v, w, cu_ed, pt_ed in data:
    c = w / u
    b = (v - w) / u
    a = (u - v) / u
    
    cu_norm = cu_ed / cu_min
    pt_norm = pt_ed / pt_min
    
    avg_norm = (cu_norm + pt_norm) / 2.0
    
    direction = f"[{u}{v}{w}]"
    
    table_md += f"| {a:.3f} | {b:.3f} | {c:.3f} | {direction} | {cu_norm:.3f} | {pt_norm:.3f} | **{avg_norm:.3f}** |\n"
    
    norm = np.sqrt(u**2 + v**2 + w**2)
    xn, yn, zn = u/norm, v/norm, w/norm
    X = yn / (1 + xn)
    Y = zn / (1 + xn)
    
    points_X.append(X)
    points_Y.append(Y)
    values_Ed_avg.append(avg_norm)

with open("g:/Files/Projects/BCA_Simulator/fcc_corrected_table.md", "w") as f:
    f.write(table_md)

grid_x, grid_y = np.mgrid[0:0.45:500j, 0:0.4:500j]
grid_z = griddata((points_X, points_Y), values_Ed_avg, (grid_x, grid_y), method='cubic')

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
contour = plt.contourf(grid_x, grid_y, grid_z, levels=np.linspace(1.0, 2.5, 50), cmap=cmap, extend='max')
plt.colorbar(contour, label='Universal Normalized  / E_{d,min}$')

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
plt.title('Corrected Universal FCC Normalized $ Map (Cu + Pt)')
plt.savefig('g:/Files/Projects/BCA_Simulator/universal_fcc_ed_map_cu_pt_corrected.png', dpi=150, bbox_inches='tight')

print("Done")
