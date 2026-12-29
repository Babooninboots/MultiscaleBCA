import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# Data points estimated from Ed Fe.png
# Format: [u, v, w, Ed]
data_points = [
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
    [3, 2, 1, 55], # Interior peak
    [4, 3, 1, 60], # Interior peak
    [3, 1, 1, 30],
    [5, 3, 1, 50],
    [6, 5, 1, 55],
    [3, 3, 2, 25],
    [5, 4, 3, 35],
]

table_md = "| a (100) | b (110) | c (111) | E_d (eV) |\n| :---: | :---: | :---: | :---: |\n"

points_X = []
points_Y = []
values_Ed = []

for u, v, w, ed in data_points:
    # Calculate a, b, c
    c = w / u
    b = (v - w) / u
    a = (u - v) / u
    
    table_md += f"| {a:.3f} | {b:.3f} | {c:.3f} | {ed:.1f} |\n"
    
    # Stereographic projection coordinates
    norm = np.sqrt(u**2 + v**2 + w**2)
    xn, yn, zn = u/norm, v/norm, w/norm
    X = yn / (1 + xn)
    Y = zn / (1 + xn)
    
    points_X.append(X)
    points_Y.append(Y)
    values_Ed.append(ed)

with open("C:/Users/babooninboots/.gemini/antigravity/brain/07739714-53bc-4b3a-94f2-0d6bc789a02e/ed_table.md", "w") as f:
    f.write(table_md)

# Generate grid for plotting
grid_x, grid_y = np.mgrid[0:0.45:500j, 0:0.4:500j]

# Interpolate using RBF or cubic
grid_z = griddata((points_X, points_Y), values_Ed, (grid_x, grid_y), method='cubic')

# Mask points outside the triangle
# The triangle is bounded by Y = 0, X = Y, and the arc X^2 + Y^2 + ... (actually bounded by X = Y and the curve for [1,1,0] to [1,1,1] to [1,0,0])
# Actually, the boundary is u >= v >= w >= 0.
# So y <= x, and z <= y. 
# In stereographic coords: Y <= X.
# And the right boundary is when v=u (i.e. x=y before projection).
# If x=y, then X = x/(1+x). Since x^2+x^2+z^2=1 => 2x^2+z^2=1. z = sqrt(1-2x^2).
# Y = sqrt(1-2x^2)/(1+x).
mask = np.zeros_like(grid_x, dtype=bool)
for i in range(grid_x.shape[0]):
    for j in range(grid_x.shape[1]):
        X_val = grid_x[i, j]
        Y_val = grid_y[i, j]
        if Y_val > X_val or Y_val < 0:
            mask[i, j] = True
        else:
            # Check if it's within the right boundary (v <= u)
            # Inverse stereographic projection:
            # x = (1 - X^2 - Y^2) / (1 + X^2 + Y^2)
            # y = 2X / (1 + X^2 + Y^2)
            # z = 2Y / (1 + X^2 + Y^2)
            x = (1 - X_val**2 - Y_val**2) / (1 + X_val**2 + Y_val**2)
            y = 2 * X_val / (1 + X_val**2 + Y_val**2)
            if y > x:
                mask[i, j] = True

grid_z[mask] = np.nan

plt.figure(figsize=(8, 7))
cmap = plt.get_cmap('plasma') # or 'inferno'
contour = plt.contourf(grid_x, grid_y, grid_z, levels=50, cmap=cmap)
plt.colorbar(contour, label='Threshold displacement energy (eV)')

# Plot the vertices
# [100]
plt.text(0, 0, '[100]', ha='right', va='top')
# [110]
X_110 = (1/np.sqrt(2)) / (1 + 1/np.sqrt(2))
plt.text(X_110, 0, '[110]', ha='left', va='top')
# [111]
X_111 = (1/np.sqrt(3)) / (1 + 1/np.sqrt(3))
plt.text(X_111, X_111, '[111]', ha='left', va='bottom')

# Outline the triangle
x_bound = np.linspace(0, X_111, 100)
y_bound = x_bound # [100] to [111]
plt.plot(x_bound, y_bound, 'k-', linewidth=1.5)

x_bound2 = np.linspace(0, X_110, 100)
y_bound2 = np.zeros_like(x_bound2) # [100] to [110]
plt.plot(x_bound2, y_bound2, 'k-', linewidth=1.5)

x_bound3 = np.linspace(X_111, X_110, 100)
# calculate y for the [111] to [110] boundary (where x = y)
# x = y -> X = y/(1+y) where y = 1/sqrt(2+z^2/y^2). 
# Actually, the boundary is simply the projection of the great circle where x=y.
y_bound3 = []
for X_v in x_bound3:
    # Solve for Y_v such that x = y
    # x = (1 - X_v^2 - Y_v^2) / (1 + X_v^2 + Y_v^2)
    # y = 2X_v / (1 + X_v^2 + Y_v^2)
    # 1 - X_v^2 - Y_v^2 = 2X_v  => Y_v = sqrt(1 - X_v^2 - 2X_v)
    val = 1 - X_v**2 - 2*X_v
    y_bound3.append(np.sqrt(max(0, val)))
plt.plot(x_bound3, y_bound3, 'k-', linewidth=1.5)

plt.axis('equal')
plt.axis('off')
plt.title('Rebuilt Ed Anisotropy Map for BCC Fe')
plt.savefig('C:/Users/babooninboots/.gemini/antigravity/brain/07739714-53bc-4b3a-94f2-0d6bc789a02e/rebuilt_ed_map.png', dpi=150, bbox_inches='tight')

print("Done")
