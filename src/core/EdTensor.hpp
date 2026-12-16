#ifndef ED_TENSOR_HPP
#define ED_TENSOR_HPP

#include "Vector3D.hpp"
#include <string>
#include <vector>

enum class LatticeType {
    BCC,
    FCC,
    HCP,
    DIAMOND,
    AMORPHOUS
};

class EdTensor {
public:
    // sublattice_parity: +1 (A sublattice), -1 (B sublattice), 0 (sublattice-averaged)
    static double get_normalized_Ed(LatticeType type, const Vector3D& dir, int sublattice_parity = 1);
    static bool load_custom_diamond_grid(const std::string& filepath);
    static void clear_custom_diamond_grid();
};

#endif
