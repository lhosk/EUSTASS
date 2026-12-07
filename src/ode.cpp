#include "eustass/ode.hpp"
#include "eustass/linalg.hpp"
#include <cmath>
#include <stdexcept>

namespace eustass {

void check_step_inputs(double t, double y, double h) {
    if (!std::isfinite(t)) throw std::invalid_argument("t must be finite");
    if (!std::isfinite(y)) throw std::invalid_argument("y must be finite");
    if (!(h > 0) || !std::isfinite(h)) throw std::invalid_argument("h must be positive and finite");
}

double euler_step(const std::function<double(double, double)>& f, double t, double y, double h) {
    check_step_inputs(t, y, h);
    double y_next = y + h * f(t, y);
    if (!std::isfinite(y_next)) throw std::invalid_argument("the step gave NaN or infinity: check f");
    return y_next;
}

double rk4_step(const std::function<double(double, double)>& f, double t, double y, double h) {
    check_step_inputs(t, y, h);
    double k1 = f(t, y);
    double k2 = f(t + h / 2.0, y + h / 2.0 * k1);
    double k3 = f(t + h / 2.0, y + h / 2.0 * k2);
    double k4 = f(t + h, y + h * k3);
    double y_next = y + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    if (!std::isfinite(y_next)) throw std::invalid_argument("the step gave NaN or infinity: check f");
    return y_next;
}

void implicit_diffusion_step(std::vector<double>& c, double D, double h, double dt,
                             double c_left, double c_right) {
    if (c.size() < 3) throw std::invalid_argument("c needs at least 3 points");
    for (double v : c) if (!std::isfinite(v)) throw std::invalid_argument("c must be finite");
    if (!(D >= 0) || !std::isfinite(D)) throw std::invalid_argument("D must be finite and not negative");
    if (!(h > 0) || !std::isfinite(h)) throw std::invalid_argument("h must be positive and finite");
    if (!(dt > 0) || !std::isfinite(dt)) throw std::invalid_argument("dt must be positive and finite");
    if (!std::isfinite(c_left) || !std::isfinite(c_right)) throw std::invalid_argument("c_left and c_right must be finite");

    // inside points: -r c_(i-1) + (1 + 2r) c_i - r c_(i+1) = c_i(old), r = D dt / h^2
    const std::size_t m = c.size() - 2;
    const double r = D * dt / (h * h);
    std::vector<double> a(m, -r), b(m, 1.0 + 2.0 * r), cc(m, -r), d(m);
    for (std::size_t i = 0; i < m; i++) d[i] = c[i + 1];
    d[0]     += r * c_left;      // known end values move to the right side
    d[m - 1] += r * c_right;

    std::vector<double> inside = thomas(a, b, cc, d);
    c[0] = c_left;
    for (std::size_t i = 0; i < m; i++) c[i + 1] = inside[i];
    c[m + 1] = c_right;
}

}
