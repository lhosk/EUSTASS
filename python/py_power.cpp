// Python bindings for eustass/power.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/power.hpp"

void bind_power(py::module_& m) {
    m.def("surface_power_W", &eustass::surface_power_W, "area_m2"_a, "G_W_m2"_a, "eta"_a, "f"_a, R"doc(Power from any surface covered in solar cells.

    P = A · G · η · f

#### Parameters

    area_m2 (float): A, active area covered by working cells (m²), 0 or more
    G_W_m2 (float): G, sunlight hitting the surface (W/m²), 0 or more
    eta (float): η, efficiency as a fraction, 0 to 1
    f (float): facing-the-sun factor (angle and time), 0 to 1

#### Returns

    float: power (W)

#### Examples

    >>> eu.surface_power_W(2.0, 1000.0, 0.2, 0.5)
    200.0
)doc");
}
