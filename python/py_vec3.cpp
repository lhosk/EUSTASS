// Python bindings for eustass/vec3.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/vec3.hpp"

void bind_vec3(py::module_& m) {
    py::class_<eustass::Vec3>(m, "Vec3", R"doc(A 3D vector: x east, y north, z up.

Supports a + b, a - b and s * a. The vector functions don't check their inputs, so they
stay fast: NaN in gives NaN out.

#### Attributes

    x (float): east
    y (float): north
    z (float): up

#### Examples

    >>> eu.Vec3(1, 2, 3) + eu.Vec3(1, 1, 1)
    Vec3(2.0, 3.0, 4.0)
)doc")
        .def(py::init([](double x, double y, double z) { return eustass::Vec3{x, y, z}; }), "x"_a = 0, "y"_a = 0, "z"_a = 0)
        .def_readwrite("x", &eustass::Vec3::x, "east")
        .def_readwrite("y", &eustass::Vec3::y, "north")
        .def_readwrite("z", &eustass::Vec3::z, "up")
        .def("__add__", [](const eustass::Vec3& a, const eustass::Vec3& b) { return a + b; })
        .def("__sub__", [](const eustass::Vec3& a, const eustass::Vec3& b) { return a - b; })
        .def("__rmul__", [](const eustass::Vec3& a, double s) { return s * a; })
        .def("__repr__", [](const eustass::Vec3& a) {
            return py::str("Vec3({!r}, {!r}, {!r})").format(a.x, a.y, a.z); });

    m.def("dot", &eustass::dot, "a"_a, "b"_a, R"doc(Dot product.

    a · b = aₓbₓ + a_y·b_y + a_z·b_z

#### Parameters

    a (Vec3): the first vector
    b (Vec3): the second vector

#### Returns

    float: a · b

#### Examples

    >>> eu.dot(eu.Vec3(1, 2, 3), eu.Vec3(4, 5, 6))
    32.0
)doc");

    m.def("cross", &eustass::cross, "a"_a, "b"_a, R"doc(Cross product.

    a × b = (a_y·b_z − a_z·b_y,  a_z·bₓ − aₓ·b_z,  aₓ·b_y − a_y·bₓ)

#### Parameters

    a (Vec3): the first vector
    b (Vec3): the second vector

#### Returns

    Vec3: a vector at right angles to both (right-hand rule)

#### Examples

    >>> eu.cross(eu.Vec3(1, 0, 0), eu.Vec3(0, 1, 0))
    Vec3(0.0, 0.0, 1.0)
)doc");

    m.def("norm", &eustass::norm, "a"_a, R"doc(Length of a vector.

    |a| = √(a · a)

#### Parameters

    a (Vec3): the vector

#### Returns

    float: |a|

#### Examples

    >>> eu.norm(eu.Vec3(3, 4, 0))
    5.0
)doc");
}
