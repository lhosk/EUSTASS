// Python bindings for eustass/stats.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/stats.hpp"
#include <random>

void bind_stats(py::module_& m) {
    m.def("mc_pi", [](long long N, unsigned long long seed) { std::mt19937_64 rng(seed); return eustass::mc_pi(N, rng); },
          "N"_a, "seed"_a = 42, R"doc(Estimate π by throwing random darts at a square.

    π ≈ 4 · (darts inside the quarter circle) / N

The error is about 1.64 / √N.

#### Parameters

    N (int): number of darts, > 0
    seed (int, default 42): random seed (same seed, same answer)

#### Returns

    float: the estimate of π

#### Examples

    >>> round(eu.mc_pi(100000), 3)
    3.145
)doc");

    m.def("levenberg_marquardt", [](const eustass::Model& model, const std::vector<double>& x,
                                    const std::vector<double>& y, std::vector<double> theta0) {
              return to_numpy(eustass::levenberg_marquardt(model, x, y, std::move(theta0))); },
          "model"_a, "x"_a, "y"_a, "theta0"_a, R"doc(Least-squares fit with Levenberg-Marquardt.

    (JᵀJ + λI) · Δθ = Jᵀr

#### Parameters

    model (function): the function to fit, model(x, theta) -> float
    x (list of float): inputs, at least as many as theta0
    y (list of float): data, same size as x
    theta0 (list of float): starting guess for the parameters, at least 1

#### Returns

    numpy array: the best parameters

#### Examples

    >>> fit = eu.levenberg_marquardt(lambda x, t: t[0] * x + t[1], [0.0, 1.0, 2.0, 3.0], [1.0, 3.0, 5.0, 7.0], [0.0, 0.0])
    >>> [round(v, 6) for v in fit.tolist()]
    [2.0, 1.0]
)doc");
}
