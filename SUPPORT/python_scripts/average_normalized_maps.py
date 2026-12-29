import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# [u, v, w, Fe_Ed, W_Ed]
data = [
    [1, 0, 0, 17, 45],
    [1, 1, 0, 40, 130],
    [1, 1, 1, 20, 45],
    [2, 1, 0, 30, 80],
    [4, 3, 0, 35, 110],
    [4, 1, 0, 22, 55],
    [2, 1, 1, 40, 65],
    [4, 1, 1, 25, 50],
    [2, 2, 1, 30, 100],
    [4, 4, 1, 45, 120],
    [4, 4, 3, 25, 70],
    [3, 2, 1, 55, 220],
    [4, 3, 1, 60, 180],
    [3, 1, 1, 30, 55],
    [5, 3, 1, 50, 160],
    [6, 5, 1, 55, 140],
    [3, 3, 2, 25, 80],
    [5, 4, 3, 35, 100],
]

table_md = "| a (100) | b (110) | c (111) | Direction | Avg Normalized $ |\n| :---: | :---: | :---: | :---: | :---: |\n"

points_X = []
points_Y = []
values_Ed_avg = []

fe_min = 17.0
w_min = 45.0

for u, v, w, fe_ed, w_ed in data:
    c = w / u
    b = (v - w) / u
    a = (u - v) / u
    
    fe_norm = fe_ed / fe_min
    w_norm = w_ed / w_min
    avg_norm = (fe_norm + w_norm) / 2.0
    
    direction = f"[{u}{v}{w}]" if u < 10 else f"[{u},{v},{w}]"
    
    table_md += f"| {a:.3f} | {b:.3f} | {c:.3f} | {direction} | {avg_norm:.3f} |\n"
    
    norm = np.sqrt(u**2 + v**2 + w**2)
    xn, yn, zn = u/norm, v/norm, w/norm
    X = yn / (1 + xn)
    Y = zn / (1 + xn)
    
    points_X.append(X)
    points_Y.append(Y)
    values_Ed_avg.append(avg_norm)

with open("C:/Users/babooninboots/.gemini/antigravity/brain/07739714-53bc-4b3a-94f2-0d6bc789a02e/averaged_ed_table.md", "w") as f:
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
contour = plt.contourf(grid_x, grid_y, grid_z, levels=np.linspace(1.0, 5.0, 50), cmap=cmap, extend='max')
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
plt.title('Universal BCC Averaged Normalized $ Map')
plt.savefig('C:/Users/babooninboots/.gemini/antigravity/brain/07739714-53bc-4b3a-94f2-0d6bc789a02e/averaged_ed_map.png', dpi=150, bbox_inches='tight')

print("Done")
