// Shared by every file in python/: the pybind11 headers, to_numpy, and one bind_ function
// per library header. Every file includes this, so all of them convert types the same way.
#pragma once
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>         // std::vector <-> Python list; returned vectors use to_numpy instead
#include <pybind11/functional.h>  // std::function <-> Python functions
#include <pybind11/eigen.h>       // Eigen vectors/matrices <-> numpy arrays
#include <pybind11/numpy.h>
#include <vector>

namespace py = pybind11;
using namespace pybind11::literals;

// a std::vector<double> as a numpy array (copy)
inline py::array_t<double> to_numpy(const std::vector<double>& v) {
    return py::array_t<double>(static_cast<py::ssize_t>(v.size()), v.data());
}

void bind_constants(py::module_& m);  // python/py_constants.cpp
void bind_power(py::module_& m);  // python/py_power.cpp
void bind_spectrum(py::module_& m);  // python/py_spectrum.cpp
void bind_numerics(py::module_& m);  // python/py_numerics.cpp
void bind_linalg(py::module_& m);  // python/py_linalg.cpp
void bind_ode(py::module_& m);  // python/py_ode.cpp
void bind_stats(py::module_& m);  // python/py_stats.cpp
void bind_vec3(py::module_& m);  // python/py_vec3.cpp
