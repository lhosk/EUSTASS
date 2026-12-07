#include <doctest/doctest.h>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>
#include "check.hpp"
#include "eustass/numerics.hpp"

TEST_CASE("one_minus_cos") {
    // computed directly, 1 - cos(1e-8) loses every digit
    CHECK(1.0 - std::cos(1e-8) == 0.0);

    // the rewrite keeps them: 1 - cos x = x^2/2 for small x
    CHECK(rel_err(eustass::one_minus_cos(1e-8), 5.0e-17) < 1e-12);
    CHECK(rel_err(eustass::one_minus_cos(std::numbers::pi), 2.0) < 1e-15);
    CHECK(rel_err(eustass::one_minus_cos(std::numbers::pi / 2), 1.0) < 1e-15);
    CHECK(eustass::one_minus_cos(0.0) == 0.0);

    // bad input
    CHECK_THROWS_AS(eustass::one_minus_cos(NAN), std::invalid_argument);       // x NaN
    CHECK_THROWS_AS(eustass::one_minus_cos(INFINITY), std::invalid_argument);  // x infinite
}

TEST_CASE("trapz") {
    // hand-worked: 1*(5+7)/2 + 1*(7+4)/2 = 6 + 5.5
    CHECK(rel_err(eustass::trapz({0, 1, 2}, {5, 7, 4}), 11.5) < 1e-12);

    // uneven steps: 0.5*(1+3)/2 + 1.5*(3+2)/2 = 1 + 3.75
    CHECK(rel_err(eustass::trapz({0, 0.5, 2}, {1, 3, 2}), 4.75) < 1e-12);

    // straight line y = 2x + 1 from 0 to 3 is exact: 9 + 3
    CHECK(rel_err(eustass::trapz({0, 0.7, 1.9, 3}, {1, 2.4, 4.8, 7}), 12.0) < 1e-12);

    // sin from 0 to pi = 2, with 1001 points
    std::vector<double> x(1001), y(1001);
    for (int i = 0; i < 1001; i++) {
        x[i] = std::numbers::pi * i / 1000.0;
        y[i] = std::sin(x[i]);
    }
    CHECK(rel_err(eustass::trapz(x, y), 2.0) < 1e-5);

    // zero everywhere gives zero
    CHECK(eustass::trapz({0, 1, 2}, {0, 0, 0}) == 0.0);

    // bad input
    CHECK_THROWS_AS(eustass::trapz({0, 1, 2}, {1, 2}), std::invalid_argument);      // sizes differ
    CHECK_THROWS_AS(eustass::trapz({1}, {1}), std::invalid_argument);               // 1 point
    CHECK_THROWS_AS(eustass::trapz({}, {}), std::invalid_argument);                 // 0 points
    CHECK_THROWS_AS(eustass::trapz({0, 2, 1}, {1, 2, 3}), std::invalid_argument);   // out of order
    CHECK_THROWS_AS(eustass::trapz({0, 1, 1}, {1, 2, 3}), std::invalid_argument);   // repeated x
    CHECK_THROWS_AS(eustass::trapz({0, NAN, 2}, {1, 2, 3}), std::invalid_argument); // NaN in x
    CHECK_THROWS_AS(eustass::trapz({0, 1, INFINITY}, {1, 2, 3}), std::invalid_argument); // x infinite
    CHECK_THROWS_AS(eustass::trapz({0, 1, 2}, {1, NAN, 3}), std::invalid_argument);      // NaN in y
    CHECK_THROWS_AS(eustass::trapz({0, 1, 2}, {1, INFINITY, 3}), std::invalid_argument); // y infinite
}

TEST_CASE("cumulative_trapz") {
    // hand-worked: slices 6 and 5.5, so the running total is 0, 6, 11.5
    std::vector<double> S = eustass::cumulative_trapz({0, 1, 2}, {5, 7, 4});
    REQUIRE(S.size() == 3);
    CHECK(S[0] == 0.0);
    CHECK(rel_err(S[1], 6.0) < 1e-12);
    CHECK(rel_err(S[2], 11.5) < 1e-12);

    // uneven steps: 0.5*(1+3)/2 = 1, then 1 + 1.5*(3+2)/2 = 4.75
    std::vector<double> S2 = eustass::cumulative_trapz({0, 0.5, 2}, {1, 3, 2});
    CHECK(rel_err(S2[1], 1.0) < 1e-12);
    CHECK(rel_err(S2[2], 4.75) < 1e-12);

    // sin from 0 to pi: halfway (pi/2) the area is 1, and the last entry equals trapz
    std::vector<double> x(1001), y(1001);
    for (int i = 0; i < 1001; i++) {
        x[i] = std::numbers::pi * i / 1000.0;
        y[i] = std::sin(x[i]);
    }
    std::vector<double> Ss = eustass::cumulative_trapz(x, y);
    CHECK(rel_err(Ss[500], 1.0) < 1e-5);
    CHECK(rel_err(Ss.back(), eustass::trapz(x, y)) < 1e-14);

    // zero everywhere gives zeros
    CHECK(eustass::cumulative_trapz({0, 1, 2}, {0, 0, 0}) == std::vector<double>{0, 0, 0});

    // bad input
    CHECK_THROWS_AS(eustass::cumulative_trapz({0, 1, 2}, {1, 2}), std::invalid_argument);      // sizes differ
    CHECK_THROWS_AS(eustass::cumulative_trapz({1}, {1}), std::invalid_argument);               // 1 point
    CHECK_THROWS_AS(eustass::cumulative_trapz({}, {}), std::invalid_argument);                 // 0 points
    CHECK_THROWS_AS(eustass::cumulative_trapz({0, 2, 1}, {1, 2, 3}), std::invalid_argument);   // out of order
    CHECK_THROWS_AS(eustass::cumulative_trapz({0, 1, 1}, {1, 2, 3}), std::invalid_argument);   // repeated x
    CHECK_THROWS_AS(eustass::cumulative_trapz({0, NAN, 2}, {1, 2, 3}), std::invalid_argument); // NaN in x
    CHECK_THROWS_AS(eustass::cumulative_trapz({0, 1, INFINITY}, {1, 2, 3}), std::invalid_argument); // x infinite
    CHECK_THROWS_AS(eustass::cumulative_trapz({0, 1, 2}, {1, NAN, 3}), std::invalid_argument);      // NaN in y
    CHECK_THROWS_AS(eustass::cumulative_trapz({0, 1, 2}, {1, INFINITY, 3}), std::invalid_argument); // y infinite
}

TEST_CASE("simpson") {
    auto sinf = [](double x) { return std::sin(x); };
    const double pi = std::numbers::pi;

    // sin from 0 to pi = 2; error (result - 2) at 10 and 100 intervals
    double e10  = eustass::simpson(sinf, 0.0, pi, 10)  - 2.0;
    double e100 = eustass::simpson(sinf, 0.0, pi, 100) - 2.0;
    CHECK(rel_err(e10,  1.0952e-4) < 1e-3);
    CHECK(rel_err(e100, 1.0825e-8) < 1e-3);

    // error ~ h^4: 10x more intervals cuts it about 10,000x
    CHECK(e10 / e100 > 9000);
    CHECK(e10 / e100 < 11000);

    // x^2/(e^x - 1) from 0 to 50 = 2*zeta(3); at x = 0 it's 0/0, the limit is 0
    auto bose2 = [](double x) { return x == 0 ? 0.0 : x * x / std::expm1(x); };
    CHECK(rel_err(eustass::simpson(bose2, 0.0, 50.0, 1000), 2.404113806) < 1e-7);

    // x^3/(e^x - 1) from 0 to 50 = pi^4/15
    auto bose3 = [](double x) { return x == 0 ? 0.0 : x * x * x / std::expm1(x); };
    CHECK(rel_err(eustass::simpson(bose3, 0.0, 50.0, 1000), pi * pi * pi * pi / 15.0) < 1e-6);

    // Simpson is exact for cubics: x^3 from 1 to 2 = (16 - 1) / 4 = 3.75, even with N = 2
    // (starts away from 0 and ends where f isn't 0, so the end weights and the step both count)
    auto cube = [](double x) { return x * x * x; };
    CHECK(rel_err(eustass::simpson(cube, 1.0, 2.0, 2), 3.75) < 1e-15);
    CHECK(rel_err(eustass::simpson(cube, 1.0, 2.0, 10), 3.75) < 1e-14);

    // zero function gives zero
    CHECK(eustass::simpson([](double) { return 0.0; }, 0.0, 1.0, 10) == 0.0);

    // bad input
    CHECK_THROWS_AS(eustass::simpson(sinf, 0.0, pi, 3),  std::invalid_argument);       // N odd
    CHECK_THROWS_AS(eustass::simpson(sinf, 0.0, pi, 0),  std::invalid_argument);       // N = 0
    CHECK_THROWS_AS(eustass::simpson(sinf, 0.0, pi, -2), std::invalid_argument);       // N negative
    CHECK_THROWS_AS(eustass::simpson(sinf, NAN, pi, 10), std::invalid_argument);       // a NaN
    CHECK_THROWS_AS(eustass::simpson(sinf, 0.0, INFINITY, 10), std::invalid_argument); // b infinite
    CHECK_THROWS_AS(eustass::simpson([](double) { return NAN; }, 0.0, 1.0, 10), std::invalid_argument);     // f gives NaN
    CHECK_THROWS_AS(eustass::simpson([](double x) { return 1.0 / x; }, 0.0, 1.0, 10), std::invalid_argument); // f infinite at 0
}

TEST_CASE("interp") {
    std::vector<double> xs = {1, 2, 4};
    std::vector<double> ys = {10, 20, 0};

    // between points
    CHECK(rel_err(eustass::interp(1.5, xs, ys), 15.0) < 1e-12);   // halfway from 10 to 20
    CHECK(rel_err(eustass::interp(3.0, xs, ys), 10.0) < 1e-12);   // halfway from 20 to 0

    // exactly on a point
    CHECK(rel_err(eustass::interp(1.0, xs, ys), 10.0) < 1e-12);   // first point
    CHECK(rel_err(eustass::interp(2.0, xs, ys), 20.0) < 1e-12);   // middle point
    CHECK(eustass::interp(4.0, xs, ys) == 0.0);                   // last point

    // longer table: 22 is 20% of the way from (20, 50) to (30, 80)
    CHECK(rel_err(eustass::interp(22.0, {0, 10, 20, 30}, {0, 100, 50, 80}), 56.0) < 1e-12);

    // bad input
    CHECK_THROWS_AS(eustass::interp(0.5, xs, ys), std::invalid_argument);                  // below the table
    CHECK_THROWS_AS(eustass::interp(4.5, xs, ys), std::invalid_argument);                  // above the table
    CHECK_THROWS_AS(eustass::interp(NAN, xs, ys), std::invalid_argument);                  // x NaN
    CHECK_THROWS_AS(eustass::interp(1.5, {1, 2, 4}, {10, 20}), std::invalid_argument);     // sizes differ
    CHECK_THROWS_AS(eustass::interp(1.0, {1}, {10}), std::invalid_argument);               // 1 point
    CHECK_THROWS_AS(eustass::interp(1.5, {1, 4, 2}, {10, 0, 20}), std::invalid_argument);  // out of order
    CHECK_THROWS_AS(eustass::interp(1.5, {1, 2, 2}, {10, 20, 30}), std::invalid_argument); // repeated x
    // exactly on a table point gives that point's value back, with no rounding, at both ends too
    CHECK(eustass::interp(2.0, {1, 2}, {10, 0.001}) == 0.001);
    CHECK(eustass::interp(1.0, {1, 2}, {10, 0.001}) == 10.0);
    CHECK(eustass::interp(2.0, {1, 2, 4}, {10, 0.001, 7}) == 0.001);

    CHECK_THROWS_AS(eustass::interp(1.5, {1, 2, 4}, {10, NAN, 0}), std::invalid_argument);       // NaN in ys
    CHECK_THROWS_AS(eustass::interp(1.5, {1, 2, INFINITY}, {10, 20, 0}), std::invalid_argument); // xs infinite
}

TEST_CASE("bisect") {
    // x = cos x
    auto f = [](double x) { return x - std::cos(x); };
    CHECK(rel_err(eustass::bisect(f, 0.0, 1.0, 1e-13), 0.739085133215) < 1e-11);

    // root exactly at an end
    CHECK(eustass::bisect([](double x) { return x - 2.0; }, 2.0, 5.0, 1e-12) == 2.0);

    // bad input
    auto never = [](double x) { return x * x + 1.0; };
    CHECK_THROWS_AS(eustass::bisect(never, -1.0, 1.0, 1e-12), std::invalid_argument); // no sign change
    CHECK_THROWS_AS(eustass::bisect(f, 1.0, 0.0, 1e-12), std::invalid_argument);      // a > b
    CHECK_THROWS_AS(eustass::bisect(f, 1.0, 1.0, 1e-12), std::invalid_argument);      // a = b
    CHECK_THROWS_AS(eustass::bisect(f, NAN, 1.0, 1e-12), std::invalid_argument);      // a NaN
    CHECK_THROWS_AS(eustass::bisect(f, 0.0, INFINITY, 1e-12), std::invalid_argument); // b infinite
    CHECK_THROWS_AS(eustass::bisect(f, 0.0, 1.0, 0.0), std::invalid_argument);        // tol = 0
    CHECK_THROWS_AS(eustass::bisect(f, 0.0, 1.0, -1e-6), std::invalid_argument);      // tol negative

    // tiny values: f(a) * f(b) would round to 0, but the signs still differ
    CHECK(std::abs(eustass::bisect([](double x) { return 1e-200 * (x - 0.3); }, 0.0, 1.0, 1e-12) - 0.3) < 1e-11);

    // f giving NaN, at an end or in the middle
    CHECK_THROWS_AS(eustass::bisect([](double) { return NAN; }, 0.0, 1.0, 1e-12), std::invalid_argument);
    auto nan_at_a = [](double x) { return x == 0.0 ? NAN : -1.0 - x; };   // NaN at one end, negative at the other
    CHECK_THROWS_AS(eustass::bisect(nan_at_a, 0.0, 1.0, 1e-12), std::invalid_argument);
    auto hole = [](double x) { return x < 0.5 ? -1.0 : (x > 0.6 ? 1.0 : NAN); };
    CHECK_THROWS_AS(eustass::bisect(hole, 0.0, 1.0, 1e-12), std::invalid_argument);
}

TEST_CASE("lambert_w") {
    CHECK(rel_err(eustass::lambert_w(1.0), 0.567143290410) < 1e-12);
    CHECK(rel_err(eustass::lambert_w(10.0), 1.745528002741) < 1e-12);
    CHECK(rel_err(eustass::lambert_w(std::numbers::e), 1.0) < 1e-12);
    CHECK(eustass::lambert_w(0.0) == 0.0);

    // huge argument like the solar-cell case: check w + ln w = ln z
    double w = eustass::lambert_w(1e18);
    CHECK(rel_err(w + std::log(w), std::log(1e18)) < 1e-14);

    // bad input
    CHECK_THROWS_AS(eustass::lambert_w(-1.0), std::invalid_argument);     // z negative
    CHECK_THROWS_AS(eustass::lambert_w(NAN), std::invalid_argument);      // z NaN
    CHECK_THROWS_AS(eustass::lambert_w(INFINITY), std::invalid_argument); // z infinite
}

TEST_CASE("golden_max") {
    // simple hill, peak at 2
    auto hill = [](double x) { return -(x - 2.0) * (x - 2.0); };
    CHECK(rel_err(eustass::golden_max(hill, 0.0, 5.0, 1e-10), 2.0) < 1e-9);

    // a test solar cell: P(V) = V [Jsc - J0 (e^(V/VT) - 1)], peak at 0.941984 V (same as Lambert W)
    const double Jsc = 0.025, J0 = 1e-19, VT = 0.025852;
    auto P = [&](double V) { return V * (Jsc - J0 * std::expm1(V / VT)); };
    double Vmp = eustass::golden_max(P, 0.5, 1.1, 1e-10);
    CHECK(rel_err(Vmp, 0.941984) < 1e-6);
    CHECK(rel_err(Vmp, VT * (eustass::lambert_w(std::numbers::e * (Jsc / J0 + 1.0)) - 1.0)) < 1e-8);

    // bad input
    CHECK_THROWS_AS(eustass::golden_max(hill, 5.0, 0.0, 1e-10), std::invalid_argument);   // a > b
    CHECK_THROWS_AS(eustass::golden_max(hill, NAN, 5.0, 1e-10), std::invalid_argument);   // a NaN
    CHECK_THROWS_AS(eustass::golden_max(hill, 0.0, INFINITY, 1e-10), std::invalid_argument); // b infinite
    CHECK_THROWS_AS(eustass::golden_max(hill, 0.0, 5.0, 0.0), std::invalid_argument);     // tol = 0
    auto cliff = [](double x) { return x > 2.0 ? NAN : -(x - 1) * (x - 1); };
    CHECK_THROWS_AS(eustass::golden_max(cliff, 0.0, 5.0, 1e-10), std::invalid_argument);  // f gives NaN
}

TEST_CASE("amdahl_speedup") {
    CHECK(rel_err(eustass::amdahl_speedup(0.95, 8), 5.92593) < 1e-5);
    CHECK(rel_err(eustass::amdahl_speedup(0.95, 1000000000), 20.0) < 1e-6); // ceiling 1 / (1 - p)
    CHECK(eustass::amdahl_speedup(0.0, 8) == 1.0);                          // nothing parallel
    CHECK(rel_err(eustass::amdahl_speedup(1.0, 8), 8.0) < 1e-15);           // all parallel
    CHECK(eustass::amdahl_speedup(0.5, 1) == 1.0);                          // one thread

    // bad input
    CHECK_THROWS_AS(eustass::amdahl_speedup(-0.1, 8), std::invalid_argument); // p negative
    CHECK_THROWS_AS(eustass::amdahl_speedup(1.1, 8), std::invalid_argument);  // p above 1
    CHECK_THROWS_AS(eustass::amdahl_speedup(NAN, 8), std::invalid_argument);  // p NaN
    CHECK_THROWS_AS(eustass::amdahl_speedup(0.5, 0), std::invalid_argument);  // N = 0
    CHECK_THROWS_AS(eustass::amdahl_speedup(0.5, -4), std::invalid_argument); // N negative
}
