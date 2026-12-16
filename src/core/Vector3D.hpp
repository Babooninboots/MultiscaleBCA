#pragma once

#include <cmath>

struct Vector3D {
    double x{0.0}, y{0.0}, z{0.0};

    Vector3D() = default;
    Vector3D(double x, double y, double z) : x(x), y(y), z(z) {}

    Vector3D operator+(const Vector3D& other) const { return {x + other.x, y + other.y, z + other.z}; }
    Vector3D operator-(const Vector3D& other) const { return {x - other.x, y - other.y, z - other.z}; }
    Vector3D operator*(double scalar) const { return {x * scalar, y * scalar, z * scalar}; }
    Vector3D operator/(double scalar) const { return {x / scalar, y / scalar, z / scalar}; }

    Vector3D& operator+=(const Vector3D& other) { x += other.x; y += other.y; z += other.z; return *this; }
    Vector3D& operator*=(double scalar) { x *= scalar; y *= scalar; z *= scalar; return *this; }

    double dot(const Vector3D& other) const { return x * other.x + y * other.y + z * other.z; }
    Vector3D cross(const Vector3D& other) const {
        return {y * other.z - z * other.y, z * other.x - x * other.z, x * other.y - y * other.x};
    }

    double length_squared() const { return x * x + y * y + z * z; }
    double length() const { return std::sqrt(length_squared()); }

    Vector3D normalized() const {
        double len = length();
        if (len > 0) return *this / len;
        return *this;
    }
};
