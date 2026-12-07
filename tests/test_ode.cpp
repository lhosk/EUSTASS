#include <doctest/doctest.h>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>
#include "check.hpp"
#include "eustass/ode.hpp"

TEST_CASE("check_step_inputs") {
    CHECK_NOTHROW(eustass::check_step_inputs(0.0, 1.0, 0.1));
    CHECK_NOTHROW(eustass::check_step_inputs(-5.0, 0.0, 1e-9));  // negative time and zero value are fine
    CHECK_THROWS_AS(eustass::check_step_inputs(NAN, 1.0, 0.1), std::invalid_argument);       // t NaN
    CHECK_THROWS_AS(eustass::check_step_inputs(INFINITY, 1.0, 0.1), std::invalid_argument);  // t infinite
    CHECK_THROWS_AS(eustass::check_step_inputs(0.0, NAN, 0.1), std::invalid_argument);       // y NaN
    CHECK_THROWS_AS(eustass::check_step_inputs(0.0, -INFINITY, 0.1), std::invalid_argument); // y infinite
    CHECK_THROWS_AS(eustass::check_step_inputs(0.0, 1.0, 0.0), std::invalid_argument);       // h = 0
    CHECK_THROWS_AS(eustass::check_step_inputs(0.0, 1.0, -0.1), std::invalid_argument);      // h negative
    CHECK_THROWS_AS(eustass::check_step_inputs(0.0, 1.0, NAN), std::invalid_argument);       // h NaN
    CHECK_THROWS_AS(eustass::check_step_inputs(0.0, 1.0, INFINITY), std::invalid_argument);  // h infinite
}

TEST_CASE("euler_step and rk4_step") {
    // y' = y, y(0) = 1, step 0.1 to t = 1 (exact e)
    auto f = [](double, double y) { return y; };
    double ye = 1.0, yr = 1.0;
    for (int i = 0; i < 10; i++) {
        ye = eustass::euler_step(f, 0.1 * i, ye, 0.1);
        yr = eustass::rk4_step(f, 0.1 * i, yr, 0.1);
    }
    CHECK(rel_err(ye, 2.5937424601) < 1e-10);
    CHECK(rel_err(yr, 2.718279744) < 1e-9);

    // halve the step: RK4 error falls about 16x
    double yh = 1.0;
    for (int i = 0; i < 20; i++) yh = eustass::rk4_step(f, 0.05 * i, yh, 0.05);
    double ratio = (std::numbers::e - yr) / (std::numbers::e - yh);
    CHECK(ratio > 14.0);
    CHECK(ratio < 17.0);

    // slope that depends on t: y' = 2t from 0, one step of 1 gives 1 (RK4 exact for polynomials this small)
    CHECK(rel_err(eustass::rk4_step([](double t, double) { return 2.0 * t; }, 0.0, 0.0, 1.0), 1.0) < 1e-15);

    // bad input (both use the same input check)
    CHECK_THROWS_AS(eustass::rk4_step(f, NAN, 1.0, 0.1), std::invalid_argument);        // t NaN
    CHECK_THROWS_AS(eustass::rk4_step(f, 0.0, INFINITY, 0.1), std::invalid_argument);   // y infinite
    CHECK_THROWS_AS(eustass::rk4_step(f, 0.0, 1.0, 0.0), std::invalid_argument);        // h = 0
    CHECK_THROWS_AS(eustass::rk4_step(f, 0.0, 1.0, -0.1), std::invalid_argument);       // h negative
    CHECK_THROWS_AS(eustass::euler_step(f, NAN, 1.0, 0.1), std::invalid_argument);      // t NaN
    CHECK_THROWS_AS(eustass::euler_step(f, 0.0, NAN, 0.1), std::invalid_argument);      // y NaN
    CHECK_THROWS_AS(eustass::euler_step(f, 0.0, 1.0, 0.0), std::invalid_argument);      // h = 0
    CHECK_THROWS_AS(eustass::euler_step(f, 0.0, 1.0, INFINITY), std::invalid_argument); // h infinite
    CHECK_THROWS_AS(eustass::rk4_step(f, 0.0, 1.0, INFINITY), std::invalid_argument);   // h infinite

    // f giving NaN or infinity
    auto nan_slope = [](double, double) { return NAN; };
    auto inf_slope = [](double, double) { return INFINITY; };
    CHECK_THROWS_AS(eustass::euler_step(nan_slope, 0.0, 1.0, 0.1), std::invalid_argument);
    CHECK_THROWS_AS(eustass::rk4_step(inf_slope, 0.0, 1.0, 0.1), std::invalid_argument);
}

TEST_CASE("implicit_diffusion_step") {
    // heat equation, c = sin(pi x) on [0, 1], ends at 0, D = 1: amplitude at t = 0.1 is e^(-0.1 pi^2)
    const int N = 101;
    const double h = 1.0 / (N - 1), dt = 1e-4;
    std::vector<double> c(N);
    for (int i = 0; i < N; i++) c[i] = std::sin(std::numbers::pi * i * h);
    for (int s = 0; s < 1000; s++) eustass::implicit_diffusion_step(c, 1.0, h, dt, 0.0, 0.0);
    CHECK(rel_err(c[50], 0.372708) < 1e-3);
    CHECK(c[0] == 0.0);
    CHECK(c[N - 1] == 0.0);

    // stable with a huge step: one step of dt = 1 stays between 0 and 1 (explicit would blow up)
    std::vector<double> c2(N);
    for (int i = 0; i < N; i++) c2[i] = std::sin(std::numbers::pi * i * h);
    eustass::implicit_diffusion_step(c2, 1.0, h, 1.0, 0.0, 0.0);
    CHECK(*std::max_element(c2.begin(), c2.end()) < 1.0);
    CHECK(*std::min_element(c2.begin(), c2.end()) >= 0.0);

    // ends held at 1 and 3: after one huge step it settles into the straight line between them
    std::vector<double> c4(11, 0.0);
    eustass::implicit_diffusion_step(c4, 1.0, 0.1, 1e6, 1.0, 3.0);
    for (int i = 0; i <= 10; i++) CHECK(std::abs(c4[i] - (1.0 + 2.0 * 0.1 * i)) < 1e-6);

    // D = 0: nothing moves inside, ends set to the boundary values
    std::vector<double> c3 = {5, 1, 2, 3, 5};
    eustass::implicit_diffusion_step(c3, 0.0, 0.1, 0.1, 0.0, 9.0);
    CHECK(c3 == std::vector<double>{0, 1, 2, 3, 9});

    // bad input
    std::vector<double> ok = {0, 1, 0};
    std::vector<double> tiny = {0, 1};
    std::vector<double> nan_c = {0, NAN, 0};
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(tiny, 1.0, 0.1, 0.1, 0, 0), std::invalid_argument);  // c too short
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(nan_c, 1.0, 0.1, 0.1, 0, 0), std::invalid_argument); // c NaN
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, -1.0, 0.1, 0.1, 0, 0), std::invalid_argument);   // D negative
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, 1.0, 0.0, 0.1, 0, 0), std::invalid_argument);    // h = 0
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, 1.0, 0.1, 0.0, 0, 0), std::invalid_argument);    // dt = 0
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, 1.0, 0.1, 0.1, NAN, 0), std::invalid_argument);  // c_left NaN
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, 1.0, 0.1, 0.1, 0, INFINITY), std::invalid_argument); // c_right infinite
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, INFINITY, 0.1, 0.1, 0, 0), std::invalid_argument);   // D infinite
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, 1.0, INFINITY, 0.1, 0, 0), std::invalid_argument);   // h infinite
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(ok, 1.0, 0.1, INFINITY, 0, 0), std::invalid_argument);   // dt infinite
    std::vector<double> c_d{0.0, 1.0, 0.0};
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(c_d, NAN, 0.1, 0.01, 0.0, 0.0), std::invalid_argument);       // D NaN
    CHECK_THROWS_AS(eustass::implicit_diffusion_step(c_d, INFINITY, 0.1, 0.01, 0.0, 0.0), std::invalid_argument);  // D infinite
}
