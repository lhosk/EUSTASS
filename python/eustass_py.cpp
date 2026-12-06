// Python module for EUSTASS: "import eustass" in Python calls the C++ library.
// Adding a C++ function to Python = one m.def(...) line in the right section below.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>         // std::vector <-> Python list; returned vectors use to_numpy instead
#include <pybind11/functional.h>  // std::function <-> Python functions
#include <pybind11/eigen.h>       // Eigen vectors/matrices <-> numpy arrays
#include <pybind11/numpy.h>
#include <random>

#include "eustass/constants.hpp"
#include "eustass/power.hpp"
#include "eustass/spectrum.hpp"
#include "eustass/numerics.hpp"
#include "eustass/linalg.hpp"
#include "eustass/ode.hpp"
#include "eustass/stats.hpp"
#include "eustass/vec3.hpp"

namespace py = pybind11;
using namespace pybind11::literals;

// a std::vector<double> as a numpy array (copy)
static py::array_t<double> to_numpy(const std::vector<double>& v) {
    return py::array_t<double>(static_cast<py::ssize_t>(v.size()), v.data());
}

PYBIND11_MODULE(eustass, m) {
    m.doc() = "EUSTASS: Engineered Ultra-flexible Sustainable Technology for Adaptive Solar Surfaces";

    // ---------- constants.hpp ----------
    m.attr("h") = eustass::h;
    m.attr("c") = eustass::c;
    m.attr("q") = eustass::q;
    m.attr("kB") = eustass::kB;
    m.attr("m0") = eustass::m0;
    m.attr("eps0") = eustass::eps0;
    m.attr("pi") = eustass::pi;
    m.attr("hbar") = eustass::hbar;
    m.attr("hc_eVnm") = eustass::hc_eVnm;
    m.attr("sigma_sb") = eustass::sigma_sb;
    m.def("kT_over_q", &eustass::kT_over_q, "T"_a, "thermal voltage kB T / q (V), T in K");

    // ---------- power.hpp ----------
    m.def("surface_power_W", &eustass::surface_power_W, "area_m2"_a, "G_W_m2"_a, "eta"_a, "f"_a,
          "power from any surface, P = A G eta f");

    // ---------- spectrum.hpp ----------
    m.def("photon_energy_eV", &eustass::photon_energy_eV, "lambda_nm"_a, "photon energy (eV) from wavelength (nm)");
    m.def("wavelength_nm", &eustass::wavelength_nm, "E_eV"_a, "wavelength (nm) from photon energy (eV)");
    m.def("photon_flux_per_nm", py::vectorize(&eustass::photon_flux_per_nm), "P_W_m2_nm"_a, "lambda_nm"_a,
          "photons per m^2 per s per nm; works on single numbers or whole arrays");
    m.def("photon_current_A_m2", &eustass::photon_current_A_m2, "photons_m2_s"_a, "current density (A/m^2), J = q Phi");

    py::class_<eustass::Spectrum>(m, "Spectrum", "a spectrum table: wavelength (nm) and power per nm (W m^-2 nm^-1)")
        .def(py::init<>())
        .def(py::init([](std::vector<double> lam_nm, std::vector<double> P_W_m2_nm) { return eustass::Spectrum{lam_nm, P_W_m2_nm}; }),
             "lam_nm"_a, "P_W_m2_nm"_a)
        .def_property("lam_nm", [](const eustass::Spectrum& s) { return to_numpy(s.lam_nm); },
                                [](eustass::Spectrum& s, std::vector<double> v) { s.lam_nm = std::move(v); })
        .def_property("P_W_m2_nm", [](const eustass::Spectrum& s) { return to_numpy(s.P_W_m2_nm); },
                                   [](eustass::Spectrum& s, std::vector<double> v) { s.P_W_m2_nm = std::move(v); })
        .def("__len__", [](const eustass::Spectrum& s) { return s.lam_nm.size(); });
    m.def("photon_flux_above_gap", &eustass::photon_flux_above_gap, "sp"_a, "Eg_eV"_a,
          "photons per m^2 per second that a band gap of Eg_eV can absorb (m^-2 s^-1)");
    m.def("check_spectrum", &eustass::check_spectrum, "sp"_a,
          "checks a spectrum is usable; raises ValueError naming the problem if not");

    py::class_<eustass::GapSplit>(m, "GapSplit", "where the sunlight goes for one gap, in W/m^2")
        .def(py::init<>())
        .def_readwrite("Eg_eV", &eustass::GapSplit::Eg_eV)
        .def_readwrite("lam_g_nm", &eustass::GapSplit::lam_g_nm)
        .def_readwrite("P_in", &eustass::GapSplit::P_in)
        .def_readwrite("through", &eustass::GapSplit::through)
        .def_readwrite("heat", &eustass::GapSplit::heat)
        .def_readwrite("usable", &eustass::GapSplit::usable);

    py::class_<eustass::GapSplitNorm>(m, "GapSplitNorm", "the same split as shares of P_in")
        .def(py::init<>())
        .def_readwrite("Eg_eV", &eustass::GapSplitNorm::Eg_eV)
        .def_readwrite("lam_g_nm", &eustass::GapSplitNorm::lam_g_nm)
        .def_readwrite("P_in", &eustass::GapSplitNorm::P_in)
        .def_readwrite("through_norm", &eustass::GapSplitNorm::through_norm)
        .def_readwrite("heat_norm", &eustass::GapSplitNorm::heat_norm)
        .def_readwrite("usable_norm", &eustass::GapSplitNorm::usable_norm);

    m.def("load_g173", &eustass::load_g173, "path"_a, "column"_a = 2, "load a G173 csv; column 1 = AM0, 2 = global, 3 = direct");
    m.def("total_power_W_m2", &eustass::total_power_W_m2, "sp"_a, "total power in a spectrum (W/m^2)");
    m.def("total_photon_flux", &eustass::total_photon_flux, "sp"_a, "total photons in a spectrum, photons/(s*m^2)");

    // ---------- numerics.hpp ----------
    m.def("one_minus_cos", &eustass::one_minus_cos, "x"_a, "1 - cos x without losing digits");
    m.def("trapz", &eustass::trapz, "x"_a, "y"_a, "area under y(x), trapezoid rule");
    m.def("cumulative_trapz", [](const std::vector<double>& x, const std::vector<double>& y) {
              return to_numpy(eustass::cumulative_trapz(x, y)); }, "x"_a, "y"_a, "running area under y(x); S[0] = 0");
    m.def("simpson", &eustass::simpson, "f"_a, "a"_a, "b"_a, "N"_a, "area under f from a to b, Simpson's rule, N even");
    m.def("interp", &eustass::interp, "x"_a, "xs"_a, "ys"_a, "straight-line lookup between table rows");
    m.def("bisect", &eustass::bisect, "f"_a, "a"_a, "b"_a, "tol"_a, "where f = 0, by bisection");
    m.def("lambert_w", &eustass::lambert_w, "z"_a, "Lambert W: the w with w e^w = z");
    m.def("golden_max", &eustass::golden_max, "f"_a, "a"_a, "b"_a, "tol"_a, "where a one-peaked f is largest");
    m.def("amdahl_speedup", &eustass::amdahl_speedup, "p"_a, "N"_a, "best speedup from N threads");

    // ---------- linalg.hpp ----------
    m.def("thomas", [](const std::vector<double>& a, const std::vector<double>& b,
                       const std::vector<double>& c, const std::vector<double>& d) {
              return to_numpy(eustass::thomas(a, b, c, d)); },
          "a"_a, "b"_a, "c"_a, "d"_a, "solve a tridiagonal system");
    m.def("newton_system", &eustass::newton_system, "F"_a, "J"_a, "x0"_a, "tol"_a, "Newton's method for F(x) = 0");
    m.def("lowest_eigenvalues", [](const std::vector<double>& diag, const std::vector<double>& off, int k) {
              return to_numpy(eustass::lowest_eigenvalues(diag, off, k)); },
          "diag"_a, "off"_a, "k"_a, "lowest k eigenvalues of a symmetric tridiagonal matrix");

    // ---------- ode.hpp ----------
    m.def("euler_step", &eustass::euler_step, "f"_a, "t"_a, "y"_a, "h"_a, "one Euler step of dy/dt = f(t, y)");
    m.def("rk4_step", &eustass::rk4_step, "f"_a, "t"_a, "y"_a, "h"_a, "one RK4 step of dy/dt = f(t, y)");
    m.def("implicit_diffusion_step", [](std::vector<double> c, double D, double h, double dt, double c_left, double c_right) {
              eustass::implicit_diffusion_step(c, D, h, dt, c_left, c_right);
              return to_numpy(c); },
          "c"_a, "D"_a, "h"_a, "dt"_a, "c_left"_a, "c_right"_a, "one implicit diffusion step; returns the new c");

    // ---------- stats.hpp ----------
    m.def("mc_pi", [](long N, unsigned long long seed) { std::mt19937_64 rng(seed); return eustass::mc_pi(N, rng); },
          "N"_a, "seed"_a = 42, "estimate pi by throwing N darts");
    m.def("levenberg_marquardt", [](const eustass::Model& model, const std::vector<double>& x,
                                    const std::vector<double>& y, std::vector<double> theta0) {
              return to_numpy(eustass::levenberg_marquardt(model, x, y, std::move(theta0))); },
          "model"_a, "x"_a, "y"_a, "theta0"_a, "least-squares fit; model(x, theta) returns y");

    // ---------- vec3.hpp ----------
    py::class_<eustass::Vec3>(m, "Vec3", "3D vector: x east, y north, z up")
        .def(py::init([](double x, double y, double z) { return eustass::Vec3{x, y, z}; }), "x"_a = 0, "y"_a = 0, "z"_a = 0)
        .def_readwrite("x", &eustass::Vec3::x)
        .def_readwrite("y", &eustass::Vec3::y)
        .def_readwrite("z", &eustass::Vec3::z)
        .def("__add__", [](const eustass::Vec3& a, const eustass::Vec3& b) { return a + b; })
        .def("__sub__", [](const eustass::Vec3& a, const eustass::Vec3& b) { return a - b; })
        .def("__rmul__", [](const eustass::Vec3& a, double s) { return s * a; })
        .def("__repr__", [](const eustass::Vec3& a) {
            return py::str("Vec3({!r}, {!r}, {!r})").format(a.x, a.y, a.z); });
    m.def("dot", &eustass::dot, "a"_a, "b"_a, "dot product");
    m.def("cross", &eustass::cross, "a"_a, "b"_a, "cross product");
    m.def("norm", &eustass::norm, "a"_a, "length");
}
