import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata
import re

file_path = "g:/Files/Projects/BCA_Simulator/bcc_ed_table.md"
with open(file_path, 'r') as f:
    lines = f.readlines()

points_X = []
points_Y = []
values_Ed_avg = []

# Baseline min values from [100] (first row of data)
min_fe = 20.0
min_ta = 30.0
min_w = 42.0

for line in lines[2:]: # skip header and separator
    parts = [p.strip() for p in line.split('|') if p.strip()]
    if len(parts) >= 6:
        a = float(parts[0])
        b = float(parts[1])
        c = float(parts[2])
        ed_fe = float(parts[3])
        ed_ta = float(parts[4])
        ed_w = float(parts[5])
        
        avg_norm = (ed_fe/min_fe + ed_ta/min_ta + ed_w/min_w) / 3.0
        
        # Convert a,b,c to u,v,w
        # We know c = w/u, b = (v-w)/u, a = (u-v)/u
        # Let's just set u=1 (since it's a direction, scaling doesn't matter)
        # Then w = c, v = b + c, and a = 1 - (b+c) -> wait, a+b+c=1.
        # So u=1, v=b+c, w=c is valid!
        u = 1.0
        v = b + c
        w = c
        
        norm = np.sqrt(u**2 + v**2 + w**2)
        xn, yn, zn = u/norm, v/norm, w/norm
        X = yn / (1 + xn)
        Y = zn / (1 + xn)
        
        points_X.append(X)
        points_Y.append(Y)
        values_Ed_avg.append(avg_norm)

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
plt.title('Universal BCC Averaged Normalized $ Map (From High-Res Table)')
plt.savefig('g:/Files/Projects/BCA_Simulator/universal_bcc_ed_map_highres.png', dpi=150, bbox_inches='tight')

print("Done")
