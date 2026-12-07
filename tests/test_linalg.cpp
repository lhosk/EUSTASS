#include <doctest/doctest.h>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>
#include "check.hpp"
#include "eustass/linalg.hpp"

TEST_CASE("thomas") {
    // -u'' = 1 on [0, 1], u(0) = u(1) = 0, 9 inside nodes: the answer is u = x(1 - x)/2
    const int n = 9;
    const double h = 0.1;
    std::vector<double> a(n, -1.0), b(n, 2.0), c(n, -1.0), d(n, h * h);
    std::vector<double> u = eustass::thomas(a, b, c, d);
    CHECK(rel_err(u[4], 0.125) < 1e-12);                       // u(0.5)
    for (int i = 0; i < n; i++) {
        double x = (i + 1) * h;
        CHECK(rel_err(u[i], x * (1.0 - x) / 2.0) < 1e-12);     // every node
    }

    // all-zero right side gives all zeros
    CHECK(eustass::thomas({0, -1, -1}, {2, 2, 2}, {-1, -1, 0}, {0, 0, 0}) == std::vector<double>{0, 0, 0});

    // 1 x 1: 4 x = 8
    CHECK(rel_err(eustass::thomas({0}, {4}, {0}, {8})[0], 2.0) < 1e-15);

    // bad input
    CHECK_THROWS_AS(eustass::thomas({}, {}, {}, {}), std::invalid_argument);                     // empty
    CHECK_THROWS_AS(eustass::thomas({0, 1}, {2, 2, 2}, {1, 1, 0}, {1, 1, 1}), std::invalid_argument); // a wrong size
    CHECK_THROWS_AS(eustass::thomas({0, 1, 1}, {2, 2, 2}, {1, 0}, {1, 1, 1}), std::invalid_argument); // c wrong size
    CHECK_THROWS_AS(eustass::thomas({0, 1, 1}, {2, 2, 2}, {1, 1, 0}, {1, 1}), std::invalid_argument); // d wrong size
    CHECK_THROWS_AS(eustass::thomas({0, 1}, {0, 2}, {1, 0}, {1, 1}), std::invalid_argument);          // zero pivot
    CHECK_THROWS_AS(eustass::thomas({0, 1}, {INFINITY, 2}, {1, 0}, {1, 1}), std::invalid_argument);   // infinite pivot
    CHECK_THROWS_AS(eustass::thomas({0, 1}, {2, 2}, {1, 0}, {3, NAN}), std::invalid_argument);       // NaN in d
    CHECK_THROWS_AS(eustass::thomas({0, 1}, {2, INFINITY}, {1, 0}, {3, 3}), std::invalid_argument);  // b infinite
    CHECK_THROWS_AS(eustass::thomas({NAN, 1}, {2, 2}, {1, 0}, {3, 3}), std::invalid_argument);       // NaN in a
    CHECK_THROWS_AS(eustass::thomas({0, 1, 1}, {1e-300, 1, 1}, {1e-10, 0.5, 0}, {1e10, 1, 1}), std::invalid_argument);  // finite, but the answer overflows
}

TEST_CASE("newton_system") {
    // x^2 + y^2 = 4 and x y = 1, from (2, 0.5)
    auto F = [](const Eigen::VectorXd& v) {
        Eigen::VectorXd f(2);
        f << v(0) * v(0) + v(1) * v(1) - 4.0, v(0) * v(1) - 1.0;
        return f;
    };
    auto J = [](const Eigen::VectorXd& v) {
        Eigen::MatrixXd j(2, 2);
        j << 2.0 * v(0), 2.0 * v(1),
             v(1),       v(0);
        return j;
    };
    Eigen::VectorXd x0(2);
    x0 << 2.0, 0.5;
    Eigen::VectorXd x = eustass::newton_system(F, J, x0, 1e-13);
    CHECK(rel_err(x(0), 1.9318516526) < 1e-10);
    CHECK(rel_err(x(1), 0.5176380902) < 1e-10);

    // damping: plain Newton on atan(x) = 0 from x = 2 runs away (|x| grows every step),
    // but halving the step while |F| grows brings it to the root at 0
    auto Fa = [](const Eigen::VectorXd& v) { Eigen::VectorXd f(1); f << std::atan(v(0)); return f; };
    auto Ja = [](const Eigen::VectorXd& v) { Eigen::MatrixXd j(1, 1); j << 1.0 / (1.0 + v(0) * v(0)); return j; };
    Eigen::VectorXd start(1);
    start << 2.0;
    CHECK(std::abs(eustass::newton_system(Fa, Ja, start, 1e-14)(0)) < 1e-13);

    // no root: x^2 + 1 = 0 never happens, so it has to give up with an error
    auto Fn = [](const Eigen::VectorXd& v) { Eigen::VectorXd f(1); f << v(0) * v(0) + 1.0; return f; };
    auto Jn = [](const Eigen::VectorXd& v) { Eigen::MatrixXd j(1, 1); j << 2.0 * v(0); return j; };
    CHECK_THROWS_AS(eustass::newton_system(Fn, Jn, start, 1e-12), std::runtime_error);

    // bad input
    Eigen::VectorXd empty(0);
    CHECK_THROWS_AS(eustass::newton_system(F, J, empty, 1e-12), std::invalid_argument);   // x0 empty
    CHECK_THROWS_AS(eustass::newton_system(F, J, x0, 0.0), std::invalid_argument);        // tol = 0
    CHECK_THROWS_AS(eustass::newton_system(F, J, x0, -1.0), std::invalid_argument);       // tol negative
    Eigen::VectorXd bad(2);
    bad << NAN, 0.5;
    CHECK_THROWS_AS(eustass::newton_system(F, J, bad, 1e-12), std::invalid_argument);     // x0 NaN
    auto F3 = [](const Eigen::VectorXd&) { return Eigen::VectorXd::Ones(3); };
    CHECK_THROWS_AS(eustass::newton_system(F3, J, x0, 1e-12), std::invalid_argument);     // F wrong size
    auto J3 = [](const Eigen::VectorXd&) { return Eigen::MatrixXd::Identity(3, 3); };
    CHECK_THROWS_AS(eustass::newton_system(F, J3, x0, 1e-12), std::invalid_argument);     // J wrong size
    auto Jzero = [](const Eigen::VectorXd&) { return Eigen::MatrixXd::Zero(2, 2); };
    CHECK_THROWS_AS(eustass::newton_system(F, Jzero, x0, 1e-12), std::runtime_error);     // J singular
    auto F_nan = [](const Eigen::VectorXd& v) { Eigen::VectorXd r(1); r(0) = std::sqrt(v(0)); return r; };   // NaN for v < 0
    auto J_one = [](const Eigen::VectorXd&) { return Eigen::MatrixXd::Identity(1, 1); };
    CHECK_THROWS_AS(eustass::newton_system(F_nan, J_one, Eigen::VectorXd::Constant(1, -1.0), 1e-12), std::invalid_argument);  // F NaN at x0
}

TEST_CASE("sturm_count") {
    // [[2, 1], [1, 2]] has eigenvalues 1 and 3
    CHECK(eustass::sturm_count({2, 2}, {1}, 0.0) == 0);
    CHECK(eustass::sturm_count({2, 2}, {1}, 2.5) == 1);
    CHECK(eustass::sturm_count({2, 2}, {1}, 4.0) == 2);

    // particle in a box, 9 nodes, h = 0.1: eigenvalues 9.79, 38.2, 82.4, 138.2, ...
    std::vector<double> d(9, 200.0), e(8, -100.0);
    CHECK(eustass::sturm_count(d, e, 0.0) == 0);
    CHECK(eustass::sturm_count(d, e, 10.0) == 1);
    CHECK(eustass::sturm_count(d, e, 40.0) == 2);
    CHECK(eustass::sturm_count(d, e, 83.0) == 3);
    CHECK(eustass::sturm_count(d, e, 1000.0) == 9);  // above every one

    // a 1 x 1 matrix is just its number
    CHECK(eustass::sturm_count({5}, {}, 4.0) == 0);
    CHECK(eustass::sturm_count({5}, {}, 6.0) == 1);

    // bad input
    CHECK_THROWS_AS(eustass::sturm_count({}, {}, 1.0), std::invalid_argument);            // empty
    CHECK_THROWS_AS(eustass::sturm_count({2, 2}, {}, 1.0), std::invalid_argument);        // off too short
    CHECK_THROWS_AS(eustass::sturm_count({2, 2}, {1, 1}, 1.0), std::invalid_argument);    // off too long
    CHECK_THROWS_AS(eustass::sturm_count({2, NAN}, {1}, 1.0), std::invalid_argument);     // diag NaN
    CHECK_THROWS_AS(eustass::sturm_count({2, 2}, {INFINITY}, 1.0), std::invalid_argument); // off infinite
    CHECK_THROWS_AS(eustass::sturm_count({2, 2}, {1}, NAN), std::invalid_argument);       // x NaN
    CHECK_THROWS_AS(eustass::sturm_count({2, 2}, {1}, INFINITY), std::invalid_argument);  // x infinite
}

TEST_CASE("lowest_eigenvalues") {
    // [[2, 1], [1, 2]] has eigenvalues 1 and 3
    std::vector<double> E2 = eustass::lowest_eigenvalues({2, 2}, {1}, 2);
    CHECK(rel_err(E2[0], 1.0) < 1e-13);
    CHECK(rel_err(E2[1], 3.0) < 1e-13);

    // particle in a box on 9 nodes, h = 0.1: E_j = (2 - 2 cos(j pi / 10)) / h^2
    const int n = 9;
    const double h = 0.1;
    std::vector<double> diag(n, 2.0 / (h * h)), off(n - 1, -1.0 / (h * h));
    std::vector<double> E = eustass::lowest_eigenvalues(diag, off, 3);
    REQUIRE(E.size() == 3);
    for (int j = 1; j <= 3; j++)
        CHECK(rel_err(E[j - 1], (2.0 - 2.0 * std::cos(j * std::numbers::pi / 10.0)) / (h * h)) < 1e-12);

    // 1 x 1
    CHECK(rel_err(eustass::lowest_eigenvalues({7.5}, {}, 1)[0], 7.5) < 1e-13);

    // bad input
    CHECK_THROWS_AS(eustass::lowest_eigenvalues({}, {}, 1), std::invalid_argument);           // empty
    CHECK_THROWS_AS(eustass::lowest_eigenvalues({2, 2}, {1, 1}, 1), std::invalid_argument);   // off wrong size
    CHECK_THROWS_AS(eustass::lowest_eigenvalues({2, 2}, {1}, 0), std::invalid_argument);      // k = 0
    CHECK_THROWS_AS(eustass::lowest_eigenvalues({2, 2}, {1}, 3), std::invalid_argument);      // k too big
    CHECK_THROWS_AS(eustass::lowest_eigenvalues({2, NAN}, {1}, 1), std::invalid_argument);    // diag NaN
    CHECK_THROWS_AS(eustass::lowest_eigenvalues({2, 2}, {NAN}, 1), std::invalid_argument);    // off NaN
}
