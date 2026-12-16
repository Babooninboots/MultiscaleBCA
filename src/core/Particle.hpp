#pragma once

#include "Vector3D.hpp"

struct Particle {
    int Z;
    double M;
    double E;
    Vector3D pos;
    Vector3D dir;
    Vector3D origin_pos{0.0, 0.0, 0.0};

    bool active{true};
    bool is_primary{true};
    int id{0};
    int parent_id{-1};

    Particle(int z, double m, double e, const Vector3D& p, const Vector3D& d, bool primary = true, int pid = 0, int p_parent_id = -1)
        : Z(z), M(m), E(e), pos(p), dir(d.normalized()), origin_pos(p), active(true), is_primary(primary), id(pid), parent_id(p_parent_id) {}
};
