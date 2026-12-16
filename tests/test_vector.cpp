#include "../src/core/Vector3D.hpp"
#include <iostream>

void test_vector() {
    Vector3D v1(1, 0, 0);
    Vector3D v2(0, 1, 0);
    Vector3D v3 = v1.cross(v2);
    
    if (v3.x == 0 && v3.y == 0 && v3.z == 1) {
        std::cout << "Vector cross product OK." << std::endl;
    } else {
        std::cout << "Vector cross product FAILED." << std::endl;
    }
}

int main() {
    test_vector();
    return 0;
}
