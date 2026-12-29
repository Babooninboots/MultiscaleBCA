import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# 18 Anchor Points
data = [
    [1.0, 0.0, 0.0, 21.0, 37.0],
    [0.0, 1.0, 0.0, 23.0, 39.0],
    [0.0, 0.0, 1.0, 45.0, 75.0],
    [0.5, 0.5, 0.0, 29.0, 47.0],
    [0.25, 0.75, 0.0, 20.0, 34.0],
    [0.75, 0.25, 0.0, 20.0, 35.0],
    [0.5, 0.0, 0.5, 20.5, 35.0],
    [0.75, 0.0, 0.25, 22.0, 38.0],
    [0.0, 0.5, 0.5, 24.0, 40.0],
    [0.0, 0.75, 0.25, 21.0, 35.0],
    [0.0, 0.25, 0.75, 36.0, 55.0],
    [0.3333, 0.3333, 0.3333, 33.0, 40.0],
    [0.25, 0.5, 0.25, 26.0, 38.0],
    [0.6667, 0.0, 0.3333, 21.0, 36.0],
    [0.4, 0.4, 0.2, 32.0, 45.0],
    [0.1667, 0.6667, 0.1667, 22.0, 36.0],
    [0.0, 0.3333, 0.6667, 40.0, 65.0],
    [0.2, 0.2, 0.6, 38.0, 60.0]
]

points = []
cu_vals = []
pt_vals = []

for a, b, c, cu_ed, pt_ed in data:
    points.append([a, b, c])
    cu_vals.append(cu_ed)
    pt_vals.append(pt_ed)

points = np.array(points)
cu_vals = np.array(cu_vals)
pt_vals = np.array(pt_vals)

# Generate 66 high-res points
grid_points = []
for a_step in range(10, -1, -1):
    for b_step in range(10 - a_step, -1, -1):
        c_step = 10 - a_step - b_step
        grid_points.append([a_step/10.0, b_step/10.0, c_step/10.0])

grid_points = np.array(grid_points)

# Interpolate Cu and Pt values
# We project the 3D points (a,b,c) to 2D for interpolation to avoid coplanar issues in 3D
def project_2d(abc):
    a = abc[:, 0]
    b = abc[:, 1]
    c = abc[:, 2]
    # Simple projection to 2D plane a+b+c=1
    x = b + 0.5 * c
    y = np.sqrt(3)/2 * c
    return np.column_stack((x, y))

points_2d = project_2d(points)
grid_points_2d = project_2d(grid_points)

cu_interp = griddata(points_2d, cu_vals, grid_points_2d, method='cubic')
pt_interp = griddata(points_2d, pt_vals, grid_points_2d, method='cubic')

# Handle NaNs from extrapolation by filling with linear/nearest
if np.isnan(cu_interp).any():
    mask = np.isnan(cu_interp)
    cu_interp[mask] = griddata(points_2d, cu_vals, grid_points_2d[mask], method='nearest')
if np.isnan(pt_interp).any():
    mask = np.isnan(pt_interp)
    pt_interp[mask] = griddata(points_2d, pt_vals, grid_points_2d[mask], method='nearest')

cu_min = 20.0
pt_min = 34.0

table_md = "| **a(100)** | **b(110)** | **c(111)** | **Ed_Cu** | **Ed_Pt** | **Cu Norm** | **Pt Norm** | **Avg Norm** |\n"
table_md += "| ---------- | ---------- | ---------- | --------- | --------- | ----------- | ----------- | ------------ |\n"

map_X = []
map_Y = []
map_values = []

for i, (a, b, c) in enumerate(grid_points):
    cu = max(20.0, float(cu_interp[i]))
    pt = max(34.0, float(pt_interp[i]))
    
    cu_n = cu / cu_min
    pt_n = pt / pt_min
    avg_n = (cu_n + pt_n) / 2.0
    
    table_md += f"| {a:.1f} | {b:.1f} | {c:.1f} | {cu:.1f} | {pt:.1f} | {cu_n:.3f} | {pt_n:.3f} | {avg_n:.3f} |\n"
    
    # Calculate X, Y for the stereographic plot
    u = 1.0
    v = b + c
    w = c
    if a == 1.0 and b == 0 and c == 0:
        u, v, w = 1.0, 0.0, 0.0
        
    norm = np.sqrt(u**2 + v**2 + w**2)
    xn, yn, zn = u/norm, v/norm, w/norm
    X = yn / (1 + xn)
    Y = zn / (1 + xn)
    
    map_X.append(X)
    map_Y.append(Y)
    map_values.append(avg_n)

with open("g:/Files/Projects/BCA_Simulator/fcc_ed_table_highres.md", "w") as f:
    f.write(table_md)

grid_x, grid_y = np.mgrid[0:0.45:500j, 0:0.4:500j]
grid_z = griddata((map_X, map_Y), map_values, (grid_x, grid_y), method='cubic')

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
plt.title('High-Res Corrected Universal FCC Normalized $ Map')
plt.savefig('g:/Files/Projects/BCA_Simulator/universal_fcc_ed_map_cu_pt_highres.png', dpi=150, bbox_inches='tight')

print("Done")
