#include <doctest/doctest.h>
#include "check.hpp"
#include "eustass/vec3.hpp"

TEST_CASE("Vec3 starts at 0") {
    eustass::Vec3 v;
    CHECK(v.x == 0);
    CHECK(v.y == 0);
    CHECK(v.z == 0);
    eustass::Vec3 w{1, 2, 3};   // brace setup still works
    CHECK(w.z == 3);
}

TEST_CASE("Vec3") {
    using eustass::Vec3;
    Vec3 ex{1, 0, 0}, ey{0, 1, 0};

    // dot
    CHECK(eustass::dot(ex, ey) == 0.0);
    CHECK(eustass::dot(Vec3{1, 2, 3}, Vec3{4, 5, 6}) == 32.0);

    // cross: x cross y = z, and y cross x = -z
    Vec3 z = eustass::cross(ex, ey);
    CHECK(z.x == 0.0);
    CHECK(z.y == 0.0);
    CHECK(z.z == 1.0);
    CHECK(eustass::cross(ey, ex).z == -1.0);
    Vec3 g = eustass::cross(Vec3{1, 2, 3}, Vec3{4, 5, 6});   // every part nonzero: (2*6 - 3*5, 3*4 - 1*6, 1*5 - 2*4)
    CHECK((g.x == -3.0 && g.y == 6.0 && g.z == -3.0));

    // norm
    CHECK(eustass::norm(Vec3{3, 4, 0}) == 5.0);
    CHECK(eustass::norm(Vec3{0, 0, 0}) == 0.0);

    // add, subtract, scale
    Vec3 s = Vec3{1, 2, 3} + Vec3{4, 5, 6};
    Vec3 d = Vec3{4, 5, 6} - Vec3{1, 2, 3};
    Vec3 k = 2.0 * Vec3{1, -2, 3};
    CHECK((s.x == 5.0 && s.y == 7.0 && s.z == 9.0));
    CHECK((d.x == 3.0 && d.y == 3.0 && d.z == 3.0));
    CHECK((k.x == 2.0 && k.y == -4.0 && k.z == 6.0));

    // triangle (0,0,0), (1,0,0), (0,1,0): area 0.5, normal (0, 0, 1)
    Vec3 A{0, 0, 0}, B{1, 0, 0}, C{0, 1, 0};
    Vec3 n = eustass::cross(B - A, C - A);
    CHECK(rel_err(0.5 * eustass::norm(n), 0.5) < 1e-15);
    Vec3 nhat = (1.0 / eustass::norm(n)) * n;
    CHECK((nhat.x == 0.0 && nhat.y == 0.0 && nhat.z == 1.0));

    // no bad-input checks: every finite x, y, z is a valid vector
}
