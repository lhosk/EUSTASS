#include <doctest/doctest.h>
#include <cmath>
#include <stdexcept>
#include "check.hpp"
#include "eustass/power.hpp"

TEST_CASE("surface_power_W") {
    CHECK(rel_err(eustass::surface_power_W(10, 1000, 0.20, 0.4), 800.0) < 1e-12);
    CHECK(rel_err(eustass::surface_power_W(0.3, 1000, 0.25, 0.8), 60.0) < 1e-12);
    CHECK(rel_err(eustass::surface_power_W(2, 500, 0.22, 1.0), 220.0) < 1e-12);

    // no area or no sunlight gives no power
    CHECK(eustass::surface_power_W(0, 1000, 0.20, 0.4) == 0.0);
    CHECK(eustass::surface_power_W(10, 0, 0.20, 0.4) == 0.0);

    CHECK_THROWS_AS(eustass::surface_power_W(-1, 1000, 0.4, 0.2), std::invalid_argument);
    CHECK_THROWS_AS(eustass::surface_power_W(10, -100, 0.4, 0.2), std::invalid_argument);
    CHECK_THROWS_AS(eustass::surface_power_W(10, 1000, 400, 0.2), std::invalid_argument);
    CHECK_THROWS_AS(eustass::surface_power_W(10, 1000, 0.4, 200), std::invalid_argument);
    CHECK_THROWS_AS(eustass::surface_power_W(10, 1000, -0.1, 0.2), std::invalid_argument);  // eta negative
    CHECK_THROWS_AS(eustass::surface_power_W(10, 1000, 0.4, -0.2), std::invalid_argument);  // f negative
    CHECK_THROWS_AS(eustass::surface_power_W(NAN, 1000, 0.4, 0.2), std::invalid_argument);  // area NaN
    CHECK_THROWS_AS(eustass::surface_power_W(10, NAN, 0.4, 0.2), std::invalid_argument);    // G NaN
    CHECK_THROWS_AS(eustass::surface_power_W(10, 1000, NAN, 0.2), std::invalid_argument);   // eta NaN
    CHECK_THROWS_AS(eustass::surface_power_W(10, 1000, 0.4, NAN), std::invalid_argument);   // f NaN
    CHECK_THROWS_AS(eustass::surface_power_W(INFINITY, 1000, 0.4, 0.2), std::invalid_argument);  // area infinite
    CHECK_THROWS_AS(eustass::surface_power_W(10, INFINITY, 0.4, 0.2), std::invalid_argument);    // G infinite
}