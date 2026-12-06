#pragma once
#include <cmath>

// How far off "got" is from "want", as a fraction
// e.g. 0.01 means 1% off
inline double rel_err(double got, double want) {
    return std::abs(got - want) / std::abs(want);
}