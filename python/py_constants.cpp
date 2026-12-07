// Python bindings for eustass/constants.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/constants.hpp"

void bind_constants(py::module_& m) {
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

    m.def("kT_over_q", &eustass::kT_over_q, "T"_a, R"doc(Thermal voltage.

    V_T = k_B · T / q

#### Parameters

    T (float): temperature (K), finite and 0 or more

#### Returns

    float: thermal voltage (V), about 0.02585 V at 300 K

#### Examples

    >>> round(eu.kT_over_q(300), 5)
    0.02585
)doc");
}
