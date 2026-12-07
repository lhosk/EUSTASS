#include "eustass/linalg.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eustass {

std::vector<double> thomas(const std::vector<double>& a, const std::vector<double>& b,
                           const std::vector<double>& c, const std::vector<double>& d) {
    const std::size_t n = b.size();
    if (n < 1) throw std::invalid_argument("need at least 1 row");
    if (a.size() != n || c.size() != n || d.size() != n)
        throw std::invalid_argument("a, b, c and d must be the same size");
    for (std::size_t i = 0; i < n; i++)
        if (!std::isfinite(a[i]) || !std::isfinite(b[i]) || !std::isfinite(c[i]) || !std::isfinite(d[i]))
            throw std::invalid_argument("a, b, c and d must be finite");

    std::vector<double> cp(n), dp(n), x(n);

    // forward sweep: c'_i = c_i / (b_i - a_i c'_(i-1)), d'_i = (d_i - a_i d'_(i-1)) / (same)
    for (std::size_t i = 0; i < n; i++) {
        double den = b[i] - (i > 0 ? a[i] * cp[i-1] : 0.0);
        if (den == 0 || !std::isfinite(den)) throw std::invalid_argument("zero pivot: the system can't be solved this way");
        cp[i] = (i + 1 < n) ? c[i] / den : 0.0;
        dp[i] = (d[i] - (i > 0 ? a[i] * dp[i-1] : 0.0)) / den;
    }

    // back substitution: x_i = d'_i - c'_i x_(i+1)
    x[n-1] = dp[n-1];
    for (std::size_t i = n - 1; i-- > 0;) x[i] = dp[i] - cp[i] * x[i+1];
    for (double v : x) if (!std::isfinite(v)) throw std::invalid_argument("the answer overflowed: the system is too badly scaled to solve this way");
    return x;
}

Eigen::VectorXd newton_system(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                              const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& J,
                              Eigen::VectorXd x0, double tol) {
    const Eigen::Index n = x0.size();
    if (n < 1) throw std::invalid_argument("x0 must have at least 1 entry");
    if (!(tol > 0)) throw std::invalid_argument("tol must be positive");
    if (!x0.allFinite()) throw std::invalid_argument("x0 must be finite");

    Eigen::VectorXd x = x0;
    Eigen::VectorXd f = F(x);
    if (f.size() != n) throw std::invalid_argument("F must return a vector the same size as x");
    if (!f.allFinite()) throw std::invalid_argument("F must give finite values at x0");

    for (int it = 0; it < 100; it++) {
        if (f.norm() < tol) return x;

        Eigen::MatrixXd Jx = J(x);
        if (Jx.rows() != n || Jx.cols() != n) throw std::invalid_argument("J must return an n x n matrix");

        // solve J dx = -F
        Eigen::FullPivLU<Eigen::MatrixXd> lu(Jx);
        if (!lu.isInvertible()) throw std::runtime_error("Jacobian is singular");
        Eigen::VectorXd dx = lu.solve(-f);

        // damping: halve the step while it makes |F| bigger
        double t = 1.0;
        Eigen::VectorXd x_new = x + dx, f_new = F(x_new);
        for (int h = 0; h < 30 && !(f_new.norm() < f.norm()); h++) {
            t /= 2.0;
            x_new = x + t * dx;
            f_new = F(x_new);
        }
        x = x_new;
        f = f_new;
    }
    if (f.norm() < tol) return x;
    throw std::runtime_error("newton_system didn't converge in 100 steps");
}

int sturm_count(const std::vector<double>& diag, const std::vector<double>& off, double x) {
    if (diag.empty()) throw std::invalid_argument("diag must have at least 1 entry");
    if (off.size() != diag.size() - 1) throw std::invalid_argument("off must have diag.size() - 1 entries");
    for (double v : diag) if (!std::isfinite(v)) throw std::invalid_argument("diag must be finite");
    for (double v : off)  if (!std::isfinite(v)) throw std::invalid_argument("off must be finite");
    if (!std::isfinite(x)) throw std::invalid_argument("x must be finite");

    int count = 0;
    double q = 1.0;
    for (std::size_t i = 0; i < diag.size(); i++) {
        double e2 = (i > 0) ? off[i-1] * off[i-1] : 0.0;
        q = (diag[i] - x) - (i > 0 ? e2 / q : 0.0);
        if (q == 0) q = -std::numeric_limits<double>::epsilon() * (std::abs(x) + 1.0);
        if (q < 0) count++;
    }
    return count;
}

std::vector<double> lowest_eigenvalues(const std::vector<double>& diag,
                                       const std::vector<double>& off, int k) {
    const std::size_t n = diag.size();
    if (n < 1) throw std::invalid_argument("diag must have at least 1 entry");
    if (off.size() != n - 1) throw std::invalid_argument("off must have diag.size() - 1 entries");
    if (k < 1 || static_cast<std::size_t>(k) > n) throw std::invalid_argument("k must be between 1 and diag.size()");
    for (double v : diag) if (!std::isfinite(v)) throw std::invalid_argument("diag must be finite");
    for (double v : off)  if (!std::isfinite(v)) throw std::invalid_argument("off must be finite");

    // every eigenvalue sits inside these bounds (Gershgorin circles)
    double lo = diag[0], hi = diag[0];
    for (std::size_t i = 0; i < n; i++) {
        double r = (i > 0 ? std::abs(off[i-1]) : 0.0) + (i + 1 < n ? std::abs(off[i]) : 0.0);
        lo = std::min(lo, diag[i] - r);
        hi = std::max(hi, diag[i] + r);
    }
    double pad = 1e-12 * (std::abs(lo) + std::abs(hi) + 1.0);
    lo -= pad; hi += pad;

    // bisect for each eigenvalue: the j-th one is where the count steps past j
    std::vector<double> E(k);
    for (int j = 0; j < k; j++) {
        double a = lo, b = hi;
        for (int it = 0; it < 200 && (b - a) > 1e-15 * (std::abs(a) + std::abs(b)) + 1e-300; it++) {
            double m = 0.5 * (a + b);
            if (sturm_count(diag, off, m) > j) b = m;
            else a = m;
        }
        E[j] = 0.5 * (a + b);
    }
    return E;
}

}
