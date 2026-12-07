#pragma once
#include <functional>
#include <random>
#include <vector>

namespace eustass {

// estimate pi by throwing darts, pi = 4 (share inside the quarter circle)
// N = number of darts (> 0); the error is about 1.64 / sqrt(N)
// rng = seeded generator (same seed, same answer)
// returns the estimate of pi
double mc_pi(long long N, std::mt19937_64& rng);

// A model to fit: y = model(x, theta)
using Model = std::function<double(double, const std::vector<double>&)>;

// least-squares fit with Levenberg-Marquardt, (J^T J + lambda I) dtheta = J^T r
// model = the function to fit, y = model(x, theta)
// x = inputs, at least as many as theta0
// y = data, same size as x
// theta0 = starting guess for the parameters, at least 1, where the model gives finite values
// returns the best parameters
std::vector<double> levenberg_marquardt(const Model& model, const std::vector<double>& x,
                                        const std::vector<double>& y, std::vector<double> theta0);

}
