#pragma once
#include <functional>
#include <vector>

namespace eustass {

// 1 - cos x without losing digits, 1 - cos x = 2 sin^2(x/2)
// x = angle (rad), finite
// returns 1 - cos x
double one_minus_cos(double x);

// area under y(x) with the trapezoid rule
// x = sample points, finite and sorted increasing, at least 2
// y = value at each x, finite, same size as x
// returns the area under y from x.front() to x.back()
double trapz(const std::vector<double>& x, const std::vector<double>& y);

// running trapezoid area, S_k = area from x.front() up to x[k]
// x = sample points, finite and sorted increasing, at least 2
// y = value at each x, finite, same size as x
// returns S, same size as x, with S[0] = 0 and S.back() = trapz(x, y)
std::vector<double> cumulative_trapz(const std::vector<double>& x, const std::vector<double>& y);

// area under f(x) from a to b with Simpson's rule
// f = the function to integrate, finite between a and b
// a = start, b = end (finite)
// N = number of intervals, even and at least 2
// returns the area under f from a to b
double simpson(const std::function<double(double)>& f, double a, double b, int N);

// straight-line lookup between table points
// x = where to look, between xs.front() and xs.back()
// xs = table x values, finite and sorted increasing, at least 2
// ys = table y values, finite, same size as xs
// returns y at x
double interp(double x, const std::vector<double>& xs, const std::vector<double>& ys);

// root of f by bisection
// f = the function, must change sign between a and b and never give NaN
// a = bracket start, b = bracket end (a < b, finite)
// tol = stop when the bracket is narrower than this (> 0)
// returns x where f(x) = 0
double bisect(const std::function<double(double)>& f, double a, double b, double tol);

// Lambert W (principal branch), the w with w e^w = z
// z = argument, z >= 0 and finite
// returns W(z)
double lambert_w(double z);

// peak of a one-peaked function by golden-section search
// f = the function, one peak between a and b and never NaN
// a = bracket start, b = bracket end (a < b, finite)
// tol = stop when the bracket is narrower than this (> 0)
// returns x where f is largest
double golden_max(const std::function<double(double)>& f, double a, double b, double tol);

// best speedup from N threads, S = 1 / ((1 - p) + p / N)
// p = share of the work that runs in parallel, 0 to 1
// N = number of threads, at least 1
// returns the speedup S
double amdahl_speedup(double p, int N);

}
