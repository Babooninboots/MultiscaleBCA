import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

file_path = "g:/Files/Projects/BCA_Simulator/fcc_ed_table.md"
with open(file_path, 'r') as f:
    lines = f.readlines()

points_X = []
points_Y = []
values_Ed_avg = []

# Baseline min values from [110] or global min?
# Let's find the min for each material from the table to be rigorous.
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

print(f"Minima found - Al: {min_al}, Cu: {min_cu}, Pt: {min_pt}")

# Weights
w_al = 0.1
w_cu = 0.45
w_pt = 0.45

for a, b, c, ed_al, ed_cu, ed_pt in parsed_data:
    norm_al = ed_al / min_al
    norm_cu = ed_cu / min_cu
    norm_pt = ed_pt / min_pt
    
    avg_norm = w_al * norm_al + w_cu * norm_cu + w_pt * norm_pt
    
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
plt.title('Universal FCC Averaged Normalized $ Map (Al=0.1, Cu=0.45, Pt=0.45)')
plt.savefig('g:/Files/Projects/BCA_Simulator/universal_fcc_ed_map_highres.png', dpi=150, bbox_inches='tight')

print("Done")
