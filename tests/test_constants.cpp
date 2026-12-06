#include <doctest/doctest.h>
#include <cmath>
#include <stdexcept>
#include "check.hpp"
#include "eustass/constants.hpp"

TEST_CASE("constants worked out from others") {
    CHECK(rel_err(eustass::hbar, 1.0545718176461565e-34) < 1e-14);   // h / (2 pi)
    CHECK(rel_err(eustass::hc_eVnm, 1239.8419843320025) < 1e-14);    // h c / q, in eV nm
    CHECK(rel_err(eustass::sigma_sb, 5.670374419184429e-8) < 1e-14); // Stefan-Boltzmann, CODATA 5.670374419e-8
}

TEST_CASE("kT_over_q") {
    CHECK(rel_err(eustass::kT_over_q(300.0), 0.0258519997864) < 1e-10);  // room temperature, about 25.85 mV
    CHECK(rel_err(eustass::kT_over_q(1.0), 8.61733326215e-5) < 1e-10);   // per kelvin, which is kB in eV/K
    CHECK(rel_err(eustass::kT_over_q(600.0), 2 * eustass::kT_over_q(300.0)) < 1e-15);  // twice as hot, twice the voltage

    // zero kelvin gives zero
    CHECK(eustass::kT_over_q(0.0) == 0.0);

    // it's constexpr, so it also works when the program compiles
    static_assert(eustass::kT_over_q(0.0) == 0.0);

    // bad input
    CHECK_THROWS_AS(eustass::kT_over_q(-1.0), std::invalid_argument);      // T negative
    CHECK_THROWS_AS(eustass::kT_over_q(NAN), std::invalid_argument);       // T NaN
    CHECK_THROWS_AS(eustass::kT_over_q(INFINITY), std::invalid_argument);  // T infinite
}
