// Python bindings for eustass/linalg.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/linalg.hpp"

void bind_linalg(py::module_& m) {
    m.def("thomas", [](const std::vector<double>& a, const std::vector<double>& b,
                       const std::vector<double>& c, const std::vector<double>& d) {
              return to_numpy(eustass::thomas(a, b, c, d)); },
          "a"_a, "b"_a, "c"_a, "d"_a, R"doc(Solve a tridiagonal system (Thomas algorithm).

    a_i · x_{i−1} + b_i · x_i + c_i · x_{i+1} = d_i

#### Parameters

    a (list of float): below the diagonal (a[0] is not used)
    b (list of float): the diagonal
    c (list of float): above the diagonal (c[-1] is not used)
    d (list of float): right side; all four the same size, at least 1, all finite

#### Returns

    numpy array: x

#### Examples

    >>> [round(v, 6) for v in eu.thomas([0.0, 1.0, 1.0], [2.0, 2.0, 2.0], [1.0, 1.0, 0.0], [3.0, 4.0, 3.0]).tolist()]
    [1.0, 1.0, 1.0]
)doc");

    m.def("newton_system", &eustass::newton_system, "F"_a, "J"_a, "x0"_a, "tol"_a, R"doc(Newton's method for a system F(x) = 0.

    J(x) · Δx = −F(x),   x → x + Δx

Halves Δx when |F| grows. Raises RuntimeError if the Jacobian is singular or it
hasn't converged after 100 steps.

#### Parameters

    F (function): residual, F(x) -> numpy array the same size as x, finite at x0
    J (function): Jacobian (all partial derivatives of F), J(x) -> n × n numpy array
    x0 (numpy array): starting guess, at least 1 entry
    tol (float): stop when |F| is below this, > 0

#### Returns

    numpy array: x where F(x) = 0

#### Examples

    >>> import numpy as np
    >>> x = eu.newton_system(lambda x: np.array([x[0] ** 2 - 4]), lambda x: np.array([[2 * x[0]]]), np.array([1.0]), 1e-12)
    >>> round(x.tolist()[0], 6)
    2.0
)doc");

    m.def("sturm_count", &eustass::sturm_count, "diag"_a, "off"_a, "x"_a, R"doc(How many eigenvalues of a symmetric tridiagonal matrix are below x (Sturm count).

    q_1 = α_1 − x,   q_i = (α_i − x) − β_{i−1}² / q_{i−1}   (α = diag, β = off)

    count = how many q_i are negative

An eigenvalue exactly at x can land either way.

#### Parameters

    diag (list of float): the diagonal, at least 1 entry
    off (list of float): the off-diagonal, one shorter than diag
    x (float): the value to count below, finite

#### Returns

    int: how many eigenvalues are below x

#### Examples

    >>> eu.sturm_count([2.0, 2.0], [1.0], 2.5)
    1
)doc");

    m.def("lowest_eigenvalues", [](const std::vector<double>& diag, const std::vector<double>& off, int k) {
              return to_numpy(eustass::lowest_eigenvalues(diag, off, k)); },
          "diag"_a, "off"_a, "k"_a, R"doc(Lowest k eigenvalues of a symmetric tridiagonal matrix.

Uses Sturm counts and bisection.

#### Parameters

    diag (list of float): the diagonal, at least 1 entry
    off (list of float): the off-diagonal, one shorter than diag
    k (int): how many, 1 to len(diag)

#### Returns

    numpy array: the k lowest eigenvalues, smallest first

#### Examples

    >>> [round(v, 6) for v in eu.lowest_eigenvalues([2.0, 2.0, 2.0], [-1.0, -1.0], 1).tolist()]
    [0.585786]
)doc");
}
