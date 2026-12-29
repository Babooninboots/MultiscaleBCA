import os

# Parse BCC and FCC tables
def parse_table(filepath):
    data = []
    with open(filepath, 'r') as f:
        lines = f.readlines()
        for line in lines[2:]:
            parts = [p.strip() for p in line.split('|') if p.strip()]
            if len(parts) >= 6:
                # bcc: a, b, c, Ed_Fe, Ed_Ta, Ed_W
                # fcc: a, b, c, Cu, Pt, CuN, PtN, AvgN
                a = float(parts[0])
                b = float(parts[1])
                c = float(parts[2])
                if "bcc" in filepath:
                    # we need the avg norm from the bcc data
                    ed_fe = float(parts[3])
                    ed_ta = float(parts[4])
                    ed_w = float(parts[5])
                    avg_norm = (ed_fe/20.0 + ed_ta/30.0 + ed_w/42.0) / 3.0
                else:
                    avg_norm = float(parts[-1])
                data.append((a, b, c, avg_norm))
    return data

bcc_data = parse_table("g:/Files/Projects/BCA_Simulator/bcc_ed_table.md")
fcc_data = parse_table("g:/Files/Projects/BCA_Simulator/fcc_ed_table_highres.md")

hpp_content = """#ifndef ED_TENSOR_HPP
#define ED_TENSOR_HPP

#include "Vector3D.hpp"
#include <vector>

enum class LatticeType {
    BCC,
    FCC,
    HCP,
    AMORPHOUS
};

class EdTensor {
public:
    static double get_normalized_Ed(LatticeType type, const Vector3D& dir);
};

#endif
"""

cpp_content = """#include "EdTensor.hpp"
#include <cmath>
#include <algorithm>

struct GridPoint {
    double a, b, c, val;
};

// Auto-generated 66-point grid for BCC
const GridPoint bcc_grid[66] = {
"""
for a, b, c, val in bcc_data:
    cpp_content += f"    {{{a}, {b}, {c}, {val}}},\n"
cpp_content += "};\n\n"

cpp_content += "// Auto-generated 66-point grid for FCC\nconst GridPoint fcc_grid[66] = {\n"
for a, b, c, val in fcc_data:
    cpp_content += f"    {{{a}, {b}, {c}, {val}}},\n"
cpp_content += "};\n\n"

cpp_content += """
static double interpolate(const GridPoint* grid, double a, double b, double c) {
    // Nearest neighbor for now (in 66 point grid, very close)
    // Could do proper barycentric interpolation, but nearest neighbor 
    // on a 0.1 step grid is usually good enough for Ed scaling, 
    // let's do a weighted average of the 3 closest points (Inverse Distance Weighting)
    double num = 0;
    double den = 0;
    
    for (int i=0; i<66; ++i) {
        double dist = std::sqrt(std::pow(grid[i].a - a, 2) + std::pow(grid[i].b - b, 2) + std::pow(grid[i].c - c, 2));
        if (dist < 1e-5) return grid[i].val;
        double w = 1.0 / (dist * dist);
        num += w * grid[i].val;
        den += w;
    }
    return num / den;
}

double EdTensor::get_normalized_Ed(LatticeType type, const Vector3D& dir) {
    if (type == LatticeType::AMORPHOUS || type == LatticeType::HCP) return 1.0;
    
    Vector3D d = dir.normalized();
    
    // Fold into the standard stereographic triangle for cubic crystals
    double x = std::abs(d.x);
    double y = std::abs(d.y);
    double z = std::abs(d.z);
    
    // Sort x, y, z so that x >= y >= z
    double arr[3] = {x, y, z};
    std::sort(arr, arr+3, std::greater<double>());
    x = arr[0]; y = arr[1]; z = arr[2];
    
    // Now convert (x,y,z) to barycentric coordinates (a, b, c)
    // For the standard triangle [100]-[110]-[111]:
    // [100] is (1,0,0) -> a=1
    // [110] is (1/sqrt(2), 1/sqrt(2), 0) -> b=1
    // [111] is (1/sqrt(3), 1/sqrt(3), 1/sqrt(3)) -> c=1
    // So z is proportional to c.
    // y is proportional to b + c.
    // x is proportional to a + b + c.
    // Normalization a+b+c=1.
    // Therefore:
    // c = z / (1/sqrt(3))? No, simply:
    // The direction is proportional to a*[100] + b*[110] + c*[111]
    // Vector = (a + b + c, b + c, c)
    // We have x = a + b + c, y = b + c, z = c  (up to a scalar normalization)
    
    double sum = x; // Since x = a+b+c
    double a = (x - y) / sum;
    double b = (y - z) / sum;
    double c = z / sum;
    
    if (type == LatticeType::BCC) {
        return interpolate(bcc_grid, a, b, c);
    } else {
        return interpolate(fcc_grid, a, b, c);
    }
}
"""

with open("g:/Files/Projects/BCA_Simulator/src/core/EdTensor.hpp", "w") as f:
    f.write(hpp_content)
    
with open("g:/Files/Projects/BCA_Simulator/src/core/EdTensor.cpp", "w") as f:
    f.write(cpp_content)

print("EdTensor generated.")
