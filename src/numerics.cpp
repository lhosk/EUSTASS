#include "eustass/numerics.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eustass {

double one_minus_cos(double x) {
    if (!std::isfinite(x)) throw std::invalid_argument("x must be finite");
    double s = std::sin(x / 2.0);
    return 2.0 * s * s;
}

double trapz(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() != y.size()) throw std::invalid_argument("x and y must be the same length");
    if (x.size() < 2) throw std::invalid_argument("need at least 2 points");
    for (std::size_t i = 0; i < x.size(); i++)
        if (!std::isfinite(x[i]) || !std::isfinite(y[i])) throw std::invalid_argument("x and y must be finite");

    double sum = 0.0;
    for (std::size_t i = 0; i + 1 < x.size(); i++) {
        if (!(x[i+1] > x[i])) throw std::invalid_argument("x must be increasing");
        sum += (x[i+1] - x[i]) * (y[i] + y[i+1]) / 2.0;
    }
    return sum;
}

std::vector<double> cumulative_trapz(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() != y.size()) throw std::invalid_argument("x and y must be the same length");
    if (x.size() < 2) throw std::invalid_argument("need at least 2 points");
    for (std::size_t i = 0; i < x.size(); i++)
        if (!std::isfinite(x[i]) || !std::isfinite(y[i])) throw std::invalid_argument("x and y must be finite");

    std::vector<double> S(x.size(), 0.0);   // S[0] = 0: nothing added yet
    for (std::size_t i = 0; i + 1 < x.size(); i++) {
        if (!(x[i+1] > x[i])) throw std::invalid_argument("x must be increasing");
        S[i+1] = S[i] + (x[i+1] - x[i]) * (y[i] + y[i+1]) / 2.0;   // total so far + the next slice
    }
    return S;
}

double simpson(const std::function<double(double)>& f, double a, double b, int N) {
    if (!std::isfinite(a) || !std::isfinite(b)) throw std::invalid_argument("a and b must be finite");
    if (N < 2) throw std::invalid_argument("N must be at least 2");
    if (N % 2 != 0) throw std::invalid_argument("N must be even");

    double h = (b - a) / N;
    double sum = f(a) + f(b);                // ends get weight 1
    for (int i = 1; i < N; i++) {
        double w = (i % 2 == 1) ? 4.0 : 2.0;
        sum += w * f(a + i * h);
    }
    if (!std::isfinite(sum)) throw std::invalid_argument("f must give finite values between a and b");
    return sum * h / 3.0;
}

double interp(double x, const std::vector<double>& xs, const std::vector<double>& ys) {
    if (xs.size() != ys.size()) throw std::invalid_argument("xs and ys must be the same length");
    if (xs.size() < 2) throw std::invalid_argument("need at least 2 points");
    for (std::size_t k = 0; k < xs.size(); k++) {
        if (!std::isfinite(xs[k]) || !std::isfinite(ys[k])) throw std::invalid_argument("xs and ys must be finite");
        if (k > 0 && !(xs[k] > xs[k-1])) throw std::invalid_argument("xs must be increasing");
    }
    // written as !(a && b) so a NaN x also throws
    if (!(x >= xs.front() && x <= xs.back())) throw std::invalid_argument("x is outside the table");

    // exactly on the last point: give its value back as is (the line through the last pair would round it)
    if (x == xs.back()) return ys.back();

    // find the two points around x
    std::size_t i = std::upper_bound(xs.begin(), xs.end(), x) - xs.begin() - 1;

    // straight line between (xs[i], ys[i]) and (xs[i+1], ys[i+1])
    return ys[i] + (ys[i+1] - ys[i]) * (x - xs[i]) / (xs[i+1] - xs[i]);
}

double bisect(const std::function<double(double)>& f, double a, double b, double tol) {
    if (!std::isfinite(a) || !std::isfinite(b)) throw std::invalid_argument("a and b must be finite");
    if (!(a < b)) throw std::invalid_argument("a must be less than b");
    if (!(tol > 0)) throw std::invalid_argument("tol must be positive");

    double fa = f(a), fb = f(b);
    if (std::isnan(fa) || std::isnan(fb)) throw std::invalid_argument("f gave NaN at a or b");
    if (fa == 0) return a;
    if (fb == 0) return b;
    // compare signs, not fa * fb < 0: the product of two tiny values can round to 0
    if ((fa < 0) == (fb < 0)) throw std::invalid_argument("f must change sign between a and b");

    for (int it = 0; it < 200 && (b - a) > tol; it++) {
        double m = 0.5 * (a + b);
        double fm = f(m);
        if (std::isnan(fm)) throw std::invalid_argument("f gave NaN between a and b");
        if (fm == 0) return m;
        if ((fm < 0) == (fa < 0)) { a = m; fa = fm; }   // root is in the right half
        else                      { b = m; }            // root is in the left half
    }
    return 0.5 * (a + b);
}

double lambert_w(double z) {
    if (!std::isfinite(z)) throw std::invalid_argument("z must be finite");
    if (z < 0) throw std::invalid_argument("z can't be negative");
    if (z == 0) return 0.0;

    // starting guess: log(1 + z) for small z, ln z - ln ln z for big z
    double w = (z < 3.0) ? std::log1p(z) : std::log(z) - std::log(std::log(z));

    // Newton on w e^w = z, written as (w - z e^-w) / (w + 1) so e^w never overflows
    for (int it = 0; it < 100; it++) {
        double dw = (w - z * std::exp(-w)) / (w + 1.0);
        w -= dw;
        if (std::abs(dw) <= 1e-15 * (1.0 + std::abs(w))) break;
    }
    return w;
}

double golden_max(const std::function<double(double)>& f, double a, double b, double tol) {
    if (!std::isfinite(a) || !std::isfinite(b)) throw std::invalid_argument("a and b must be finite");
    if (!(a < b)) throw std::invalid_argument("a must be less than b");
    if (!(tol > 0)) throw std::invalid_argument("tol must be positive");

    const double phi = (std::sqrt(5.0) - 1.0) / 2.0;    // 0.618...
    auto value = [&f](double x) {
        double v = f(x);
        if (std::isnan(v)) throw std::invalid_argument("f gave NaN between a and b");
        return v;
    };
    double c = b - phi * (b - a), d = a + phi * (b - a);
    double fc = value(c), fd = value(d);

    for (int it = 0; it < 500 && (b - a) > tol; it++) {
        if (fc > fd) {          // peak is left of d: drop [d, b], old c becomes new d
            b = d; d = c; fd = fc;
            c = b - phi * (b - a); fc = value(c);
        } else {                // peak is right of c: drop [a, c], old d becomes new c
            a = c; c = d; fc = fd;
            d = a + phi * (b - a); fd = value(d);
        }
    }
    return 0.5 * (a + b);
}

double amdahl_speedup(double p, int N) {
    if (!(p >= 0 && p <= 1)) throw std::invalid_argument("p must be between 0 and 1");
    if (N < 1) throw std::invalid_argument("N must be at least 1");
    return 1.0 / ((1.0 - p) + p / N);
}

}
