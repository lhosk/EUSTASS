#include "eustass/power.hpp"
#include <stdexcept>

namespace eustass {

double surface_power_W(double area_m2, double G_W_m2, double eta, double f) {
    if (!(area_m2 >= 0)) throw std::invalid_argument("area_m2 can't be negative");
    if (!(G_W_m2 >= 0))  throw std::invalid_argument("G_W_m2 can't be negative");
    if (!(eta >= 0 && eta <= 1)) throw std::invalid_argument("eta must be between 0 and 1");
    if (!(f >= 0 && f <= 1))     throw std::invalid_argument("f must be between 0 and 1");
    return area_m2 * G_W_m2 * eta * f;
}

}
