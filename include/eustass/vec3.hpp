#pragma once

namespace eustass {

// Toolbox (T.14): a 3D vector, x east, y north, z up
struct Vec3 {
    double x, y, z;
};

// Toolbox (T.14): add, subtract and scale vectors
Vec3 operator+(const Vec3& a, const Vec3& b);
Vec3 operator-(const Vec3& a, const Vec3& b);
Vec3 operator*(double s, const Vec3& a);

// Toolbox (T.14): dot product, a . b = ax bx + ay by + az bz
// a, b = vectors
// returns a . b
double dot(const Vec3& a, const Vec3& b);

// Toolbox (T.14): cross product, a x b = (ay bz - az by, az bx - ax bz, ax by - ay bx)
// a, b = vectors
// returns a vector at right angles to both (right-hand rule)
Vec3 cross(const Vec3& a, const Vec3& b);

// Toolbox (T.14): length, |a| = sqrt(a . a)
// a = vector
// returns |a|
double norm(const Vec3& a);

}
