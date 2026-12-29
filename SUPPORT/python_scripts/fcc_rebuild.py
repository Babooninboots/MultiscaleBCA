import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# Data format: [u, v, w, Pt, Cu, Al]
data = [
    [1, 0, 0, 37, 21, 17.0],
    [1, 1, 0, 39, 22.5, 16.0],
    [1, 1, 1, 75, 45, 14.0],
    [2, 1, 0, 47, 29, 18.9],
    [2, 1, 1, 55, 38, 16.2],
    [2, 2, 1, 40, 23, 13.6],
    [3, 2, 1, 45, 35, 18.1],
    [4, 1, 0, 36, 21, 19.6],
    [4, 3, 0, 35, 20, 13.8],
    [3, 1, 1, 45, 30, 15.6],
    [3, 3, 1, 38, 23, 12.1],
    [3, 3, 2, 55, 36, 15.7]
]

pt_min = 34.0
cu_min = 20.0
al_min = 12.1

table_md = "| a (100) | b (110) | c (111) | Direction | Pt Norm | Cu Norm | Al Norm | FCC Universal Avg |\n"
table_md += "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |\n"

points_X = []
points_Y = []
values_Ed_avg = []

for u, v, w, pt_ed, cu_ed, al_ed in data:
    c = w / u
    b = (v - w) / u
    a = (u - v) / u
    
    pt_norm = pt_ed / pt_min
    cu_norm = cu_ed / cu_min
    al_norm = al_ed / al_min
    
    avg_norm = (pt_norm + cu_norm + al_norm) / 3.0
    
    direction = f"[{u}{v}{w}]"
    
    table_md += f"| {a:.3f} | {b:.3f} | {c:.3f} | {direction} | {pt_norm:.3f} | {cu_norm:.3f} | {al_norm:.3f} | **{avg_norm:.3f}** |\n"
    
    norm = np.sqrt(u**2 + v**2 + w**2)
    xn, yn, zn = u/norm, v/norm, w/norm
    X = yn / (1 + xn)
    Y = zn / (1 + xn)
    
    points_X.append(X)
    points_Y.append(Y)
    values_Ed_avg.append(avg_norm)

with open("g:/Files/Projects/BCA_Simulator/fcc_averaged_ed_table.md", "w") as f:
    f.write(table_md)

# Generate interpolation grid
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
# FCC limits: generally between 1.0 and 2.5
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
plt.title('Universal FCC Averaged Normalized $ Map')
plt.savefig('g:/Files/Projects/BCA_Simulator/fcc_averaged_ed_map.png', dpi=150, bbox_inches='tight')

print("Done")
