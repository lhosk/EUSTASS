// Python module for EUSTASS: "import eustass" in Python calls the C++ library.
// Each library header has its own file here: python/py_<header>.cpp.
// To add a C++ function to Python: one m.def(...) in that file, with its hover note.
// The text in m.doc() below is what editors show when you hover "eustass" itself.
#include "bindings.hpp"

PYBIND11_MODULE(eustass, m) {
    m.doc() = R"doc(## EUSTASS: Engineered Ultra-flexible Sustainable Technology for Adaptive Solar Surfaces
### Fast C++ physics and numerics for solar surfaces, called from Python. Every function checks its inputs and raises ValueError with a clear message when something is off.


#### Constants
    The physical constants every calculation uses, in SI units from CODATA 2022

#### Power
    Electrical power from any surface, based on its size, the sunlight on it, how efficient its cells are, and how much of the time it faces the sun

#### Spectrum
    Converting between a photon's wavelength and its energy, counting photons and the current they can make, loading the standard solar spectrum (ASTM G173) to total up its power and photons, and finding how much a band gap absorbs and where the rest of the power goes

#### Numerics
    Numerical building blocks: areas under tables and functions, values between table rows, roots and peaks of functions, the Lambert W function, trig that keeps its precision at tiny angles, and how much faster code runs on more threads

#### Linear algebra
    Linear algebra: fast solves for tridiagonal systems, Newton's method for several nonlinear equations at once, and the lowest eigenvalues of symmetric tridiagonal matrices

#### ODEs
    Stepping equations forward in time: Euler and Runge-Kutta steps, plus implicit diffusion steps that stay stable at any step size

#### Statistics
    Monte Carlo sampling and fitting a model's parameters to data (least squares)

#### Vectors
    A small 3D vector with dot products, cross products and lengths, for directions and surface geometry
)doc";

    // one per library header; inside each file a class comes before the functions that use it
    bind_constants(m);
    bind_power(m);
    bind_spectrum(m);
    bind_numerics(m);
    bind_linalg(m);
    bind_ode(m);
    bind_stats(m);
    bind_vec3(m);
}
