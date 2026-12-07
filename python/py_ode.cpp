// Python bindings for eustass/ode.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/ode.hpp"

void bind_ode(py::module_& m) {
    m.def("check_step_inputs", &eustass::check_step_inputs, "t"_a, "y"_a, "h"_a, R"doc(Check the inputs of one time step.

Raises ValueError naming the problem if t or y isn't finite, or h isn't
positive and finite. euler_step and rk4_step run this first.

#### Parameters

    t (float): time now, finite
    y (float): value now, finite
    h (float): step size, > 0

#### Returns

    None: nothing comes back; it raises ValueError if something is wrong

#### Examples

    >>> eu.check_step_inputs(0.0, 1.0, 0.1)
)doc");

    m.def("euler_step", &eustass::euler_step, "f"_a, "t"_a, "y"_a, "h"_a, R"doc(One Euler step for dy/dt = f(t, y).

    y_next = y + h · f(t, y)

#### Parameters

    f (function): the slope, f(t, y) -> float; a step that comes out NaN or infinite raises ValueError
    t (float): time now, finite
    y (float): value now, finite
    h (float): step size, > 0

#### Returns

    float: y after the step

#### Examples

    >>> eu.euler_step(lambda t, y: -y, 0.0, 1.0, 0.1)
    0.9
)doc");

    m.def("rk4_step", &eustass::rk4_step, "f"_a, "t"_a, "y"_a, "h"_a, R"doc(One Runge-Kutta 4 step for dy/dt = f(t, y).

    y_next = y + (h/6) · (k₁ + 2k₂ + 2k₃ + k₄)

#### Parameters

    f (function): the slope, f(t, y) -> float; a step that comes out NaN or infinite raises ValueError
    t (float): time now, finite
    y (float): value now, finite
    h (float): step size, > 0

#### Returns

    float: y after the step

#### Examples

    >>> round(eu.rk4_step(lambda t, y: -y, 0.0, 1.0, 0.1), 6)
    0.904837
)doc");

    m.def("implicit_diffusion_step", [](std::vector<double> c, double D, double h, double dt, double c_left, double c_right) {
              eustass::implicit_diffusion_step(c, D, h, dt, c_left, c_right);
              return to_numpy(c); },
          "c"_a, "D"_a, "h"_a, "dt"_a, "c_left"_a, "c_right"_a, R"doc(One implicit Euler step of the diffusion equation (stable for any dt).

    ∂c/∂t = D · ∂²c/∂x²

#### Parameters

    c (list of float): concentration on an even grid, ends included, at least 3 points
    D (float): diffusion coefficient (m²/s), 0 or more
    h (float): grid spacing (m), > 0
    dt (float): time step (s), > 0
    c_left (float): value held at the left end
    c_right (float): value held at the right end

#### Returns

    numpy array: the new c

#### Examples

    >>> [round(v, 4) for v in eu.implicit_diffusion_step([0.0, 1.0, 0.0], 1.0, 1.0, 1.0, 0.0, 0.0).tolist()]
    [0.0, 0.3333, 0.0]
)doc");
}
