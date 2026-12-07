#pragma once

namespace eustass {

// a 3D vector, x east, y north, z up (each 0 unless you set it)
struct Vec3 {
    double x = 0, y = 0, z = 0;
};

// add, subtract and scale vectors
// none of these check their inputs, so they stay fast: NaN in gives NaN out
Vec3 operator+(const Vec3& a, const Vec3& b);
Vec3 operator-(const Vec3& a, const Vec3& b);
Vec3 operator*(double s, const Vec3& a);

// dot product, a . b = ax bx + ay by + az bz
// a, b = vectors
// returns a . b
double dot(const Vec3& a, const Vec3& b);

// cross product, a x b = (ay bz - az by, az bx - ax bz, ax by - ay bx)
// a, b = vectors
// returns a vector at right angles to both (right-hand rule)
Vec3 cross(const Vec3& a, const Vec3& b);

// length, |a| = sqrt(a . a)
// a = vector
// returns |a|
double norm(const Vec3& a);

}
