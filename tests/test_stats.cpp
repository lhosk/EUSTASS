#include <doctest/doctest.h>
#include <cmath>
#include <numbers>
#include <random>
#include <stdexcept>
#include <vector>
#include "check.hpp"
#include "eustass/stats.hpp"

TEST_CASE("mc_pi") {
    // N = 10^6: standard error about 0.0016, so stay within 5 of those
    std::mt19937_64 rng(42);
    double est = eustass::mc_pi(1000000, rng);
    CHECK(std::abs(est - std::numbers::pi) < 5 * 0.0016);

    // same seed, same answer
    std::mt19937_64 r1(7), r2(7);
    CHECK(eustass::mc_pi(10000, r1) == eustass::mc_pi(10000, r2));

    // bad input
    CHECK_THROWS_AS(eustass::mc_pi(0, rng), std::invalid_argument);   // N = 0
    CHECK_THROWS_AS(eustass::mc_pi(-5, rng), std::invalid_argument);  // N negative
    CHECK_THROWS_AS(eustass::mc_pi(-5000000000LL, rng), std::invalid_argument);  // past 32 bits, still read as negative
}

TEST_CASE("levenberg_marquardt") {
    // exact data y = 2 e^(0.5 x) at x = 0..4, fit a e^(b x) from a poor guess
    eustass::Model model = [](double x, const std::vector<double>& th) { return th[0] * std::exp(th[1] * x); };
    std::vector<double> x = {0, 1, 2, 3, 4}, y(5);
    for (int i = 0; i < 5; i++) y[i] = 2.0 * std::exp(0.5 * x[i]);

    std::vector<double> th = eustass::levenberg_marquardt(model, x, y, {1.0, 0.1});
    REQUIRE(th.size() == 2);
    CHECK(rel_err(th[0], 2.0) < 1e-8);
    CHECK(rel_err(th[1], 0.5) < 1e-8);

    // straight line through exact points: y = 3 x - 1
    eustass::Model line = [](double xi, const std::vector<double>& p) { return p[0] * xi + p[1]; };
    std::vector<double> th2 = eustass::levenberg_marquardt(line, {0, 1, 2}, {-1, 2, 5}, {0.0, 0.0});
    CHECK(rel_err(th2[0], 3.0) < 1e-8);
    CHECK(rel_err(th2[1], -1.0) < 1e-8);

    // bad input
    CHECK_THROWS_AS(eustass::levenberg_marquardt(model, x, {1, 2}, {1.0, 0.1}), std::invalid_argument);   // sizes differ
    CHECK_THROWS_AS(eustass::levenberg_marquardt(model, x, y, {}), std::invalid_argument);                // theta0 empty
    CHECK_THROWS_AS(eustass::levenberg_marquardt(model, {1}, {2}, {1.0, 0.1}), std::invalid_argument);    // fewer points than parameters
    CHECK_THROWS_AS(eustass::levenberg_marquardt(model, {0, NAN}, {1, 2}, {1.0, 0.1}), std::invalid_argument); // x NaN
    CHECK_THROWS_AS(eustass::levenberg_marquardt(model, {0, 1}, {1, NAN}, {1.0, 0.1}), std::invalid_argument); // y NaN
    CHECK_THROWS_AS(eustass::levenberg_marquardt(model, x, y, {NAN, 0.1}), std::invalid_argument);        // theta0 NaN
    eustass::Model broken = [](double, const std::vector<double>&) { return NAN; };
    CHECK_THROWS_AS(eustass::levenberg_marquardt(broken, x, y, {1.0, 0.1}), std::invalid_argument);       // model gives NaN
}
