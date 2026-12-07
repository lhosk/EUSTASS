// Python bindings for eustass/numerics.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/numerics.hpp"

void bind_numerics(py::module_& m) {
    m.def("one_minus_cos", &eustass::one_minus_cos, "x"_a, R"doc(1 − cos x without losing digits when x is tiny.

    1 − cos x = 2 sin²(x/2)

#### Parameters

    x (float): angle (rad), finite

#### Returns

    float: 1 − cos x

#### Examples

    >>> eu.one_minus_cos(1e-8)
    5.0000000000000005e-17
)doc");

    m.def("trapz", &eustass::trapz, "x"_a, "y"_a, R"doc(Area under y(x) with the trapezoid rule.

    ∫ y dx ≈ Σ (x_{i+1} − x_i) · (y_i + y_{i+1}) / 2

#### Parameters

    x (list of float): sample points, finite and increasing, at least 2
    y (list of float): value at each x, finite, same size as x

#### Returns

    float: area under y from x[0] to x[-1]

#### Examples

    >>> eu.trapz([0.0, 1.0, 2.0], [5.0, 7.0, 4.0])
    11.5
)doc");

    m.def("cumulative_trapz", [](const std::vector<double>& x, const std::vector<double>& y) {
              return to_numpy(eustass::cumulative_trapz(x, y)); }, "x"_a, "y"_a, R"doc(Running trapezoid area.

    S_k = ∫ y dx  from x[0] to x[k]

#### Parameters

    x (list of float): sample points, finite and increasing, at least 2
    y (list of float): value at each x, finite, same size as x

#### Returns

    numpy array: S, same size as x, with S[0] = 0 and S[-1] = trapz(x, y)

#### Examples

    >>> eu.cumulative_trapz([0.0, 1.0, 2.0], [5.0, 7.0, 4.0]).tolist()
    [0.0, 6.0, 11.5]
)doc");

    m.def("simpson", &eustass::simpson, "f"_a, "a"_a, "b"_a, "N"_a, R"doc(Area under f(x) from a to b with Simpson's rule.

    ∫ f dx ≈ (h/3) · [f₀ + 4f₁ + 2f₂ + 4f₃ + … + f_N],   h = (b − a) / N

#### Parameters

    f (function): the function to integrate, f(x) -> float, finite between a and b
    a (float): start, finite
    b (float): end, finite
    N (int): number of intervals, even and at least 2

#### Returns

    float: area under f from a to b

#### Examples

    >>> round(eu.simpson(lambda x: x * x, 0.0, 3.0, 10), 10)
    9.0
)doc");

    m.def("interp", &eustass::interp, "x"_a, "xs"_a, "ys"_a, R"doc(Straight-line lookup between table points.

    y = y_i + (y_{i+1} − y_i) · (x − x_i) / (x_{i+1} − x_i)

#### Parameters

    x (float): where to look, between xs[0] and xs[-1]
    xs (list of float): table x values, finite and increasing, at least 2
    ys (list of float): table y values, finite, same size as xs

#### Returns

    float: y at x

#### Examples

    >>> eu.interp(1.5, [1.0, 2.0], [10.0, 20.0])
    15.0
)doc");

    m.def("bisect", &eustass::bisect, "f"_a, "a"_a, "b"_a, "tol"_a, R"doc(Root of f by bisection: the x where f(x) = 0.

Halves the bracket [a, b] until it is narrower than tol.

#### Parameters

    f (function): the function, f(x) -> float, must change sign between a and b and never give NaN
    a (float): bracket start, finite
    b (float): bracket end, finite, a < b
    tol (float): stop when the bracket is narrower than this, > 0

#### Returns

    float: x where f(x) = 0

#### Examples

    >>> round(eu.bisect(lambda x: x * x - 2, 0.0, 2.0, 1e-12), 6)
    1.414214
)doc");

    m.def("lambert_w", &eustass::lambert_w, "z"_a, R"doc(Lambert W function (principal branch).

    W(z) is the w with  w · eʷ = z

#### Parameters

    z (float): argument, 0 or more and finite

#### Returns

    float: W(z)

#### Examples

    >>> round(eu.lambert_w(1.0), 6)
    0.567143
)doc");

    m.def("golden_max", &eustass::golden_max, "f"_a, "a"_a, "b"_a, "tol"_a, R"doc(Peak of a one-peaked function, by golden-section search.

Shrinks [a, b] by the golden ratio, 0.618, each step.

#### Parameters

    f (function): the function, f(x) -> float, with one peak between a and b and never NaN
    a (float): bracket start, finite
    b (float): bracket end, finite, a < b
    tol (float): stop when the bracket is narrower than this, > 0

#### Returns

    float: x where f is largest

#### Examples

    >>> round(eu.golden_max(lambda x: -(x - 2) ** 2, 0.0, 5.0, 1e-9), 6)
    2.0
)doc");

    m.def("amdahl_speedup", &eustass::amdahl_speedup, "p"_a, "N"_a, R"doc(Best speedup from N threads (Amdahl's law).

    S = 1 / ((1 − p) + p / N)

#### Parameters

    p (float): share of the work that runs in parallel, 0 to 1
    N (int): number of threads, at least 1

#### Returns

    float: the speedup S

#### Examples

    >>> round(eu.amdahl_speedup(0.9, 8), 4)
    4.7059
)doc");
}
