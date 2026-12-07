// Python module for EUSTASS: "import eustass" in Python calls the C++ library.
// Each library header has its own file here: python/py_<header>.cpp.
// To add a C++ function to Python: one m.def(...) in that file, with its hover note.
// The text in m.doc() below is what editors show when you hover "eustass" itself.
#include "bindings.hpp"

PYBIND11_MODULE(eustass, m) {
    m.doc() = R"doc(## EUSTASS: Engineered Ultra-flexible Sustainable Technology for Adaptive Solar Surfaces
### Fast C++ physics and numerics for solar surfaces, called from Python. Every function checks its inputs and raises ValueError with a clear message when something is off.


#### Constants
    physical constants in SI units (h, c, q, kB, ...) and the thermal voltage

#### Power
    power from any surface covered in solar cells

#### Spectrum
    sunlight tables, photon counts, and where the power goes for a band gap

#### Numerics
    integrals, table lookups, roots and peaks

#### Linear algebra
    tridiagonal solves, Newton's method for systems, eigenvalues

#### ODEs
    Euler and Runge-Kutta steps, implicit diffusion

#### Statistics
    Monte Carlo and least-squares fitting

#### Vectors
    3D vectors: x east, y north, z up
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
