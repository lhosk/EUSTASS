#include "eustass/stats.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <Eigen/Dense>

namespace eustass {

double mc_pi(long long N, std::mt19937_64& rng) {
    if (N <= 0) throw std::invalid_argument("N must be positive");
    std::uniform_real_distribution<double> u(0.0, 1.0);
    long long inside = 0;
    for (long long i = 0; i < N; i++) {
        double x = u(rng), y = u(rng);
        if (x * x + y * y < 1.0) inside++;
    }
    return 4.0 * static_cast<double>(inside) / static_cast<double>(N);
}

std::vector<double> levenberg_marquardt(const Model& model, const std::vector<double>& x,
                                        const std::vector<double>& y, std::vector<double> theta0) {
    const std::size_t n = x.size(), p = theta0.size();
    if (p < 1) throw std::invalid_argument("theta0 must have at least 1 parameter");
    if (y.size() != n) throw std::invalid_argument("x and y must be the same length");
    if (n < p) throw std::invalid_argument("need at least as many points as parameters");
    for (double v : x) if (!std::isfinite(v)) throw std::invalid_argument("x must be finite");
    for (double v : y) if (!std::isfinite(v)) throw std::invalid_argument("y must be finite");
    for (double v : theta0) if (!std::isfinite(v)) throw std::invalid_argument("theta0 must be finite");

    std::vector<double> theta = theta0;

    // residuals r_i = y_i - model(x_i, theta)
    auto residuals = [&](const std::vector<double>& th) {
        Eigen::VectorXd r(n);
        for (std::size_t i = 0; i < n; i++) r(i) = y[i] - model(x[i], th);
        return r;
    };

    Eigen::VectorXd r = residuals(theta);
    double cost = r.squaredNorm();
    if (!std::isfinite(cost)) throw std::invalid_argument("model gives NaN or infinity at theta0");
    double lambda = 1e-3;

    for (int it = 0; it < 500; it++) {
        // Jacobian of the model, J_ij = d model(x_i) / d theta_j, by central differences
        Eigen::MatrixXd J(n, p);
        for (std::size_t j = 0; j < p; j++) {
            double step = 1e-6 * (1.0 + std::abs(theta[j]));
            std::vector<double> up = theta, dn = theta;
            up[j] += step; dn[j] -= step;
            for (std::size_t i = 0; i < n; i++)
                J(i, j) = (model(x[i], up) - model(x[i], dn)) / (2.0 * step);
        }

        Eigen::MatrixXd JtJ = J.transpose() * J;
        Eigen::VectorXd Jtr = J.transpose() * r;

        // try steps, raising lambda (smaller, safer steps) until the fit improves
        bool improved = false;
        while (lambda < 1e12) {
            Eigen::MatrixXd A = JtJ + lambda * Eigen::MatrixXd::Identity(p, p);
            Eigen::VectorXd dtheta = A.ldlt().solve(Jtr);

            std::vector<double> trial = theta;
            for (std::size_t j = 0; j < p; j++) trial[j] += dtheta(j);
            Eigen::VectorXd r_new = residuals(trial);
            double cost_new = r_new.squaredNorm();

            if (std::isfinite(cost_new) && cost_new < cost) {
                double change = cost - cost_new;
                theta = trial; r = r_new; cost = cost_new;
                lambda = std::max(lambda / 10.0, 1e-12);   // it worked: act more like Gauss-Newton
                improved = true;
                if (dtheta.norm() < 1e-14 * (1.0 + Eigen::Map<Eigen::VectorXd>(theta.data(), p).norm())
                    || change < 1e-30 + 1e-15 * cost) return theta;
                break;
            }
            lambda *= 10.0;                                  // it didn't: smaller step
        }
        if (!improved) return theta;                         // no step helps: at the best fit
    }
    return theta;
}

}
