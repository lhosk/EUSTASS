#pragma once
#include <functional>
#include <vector>
#include <Eigen/Dense>

namespace eustass {

// solve a tridiagonal system, a_i x_(i-1) + b_i x_i + c_i x_(i+1) = d_i
// a = below the diagonal (a[0] is not used)
// b = the diagonal
// c = above the diagonal (c[n-1] is not used)
// d = right side
// all four the same size, at least 1, all finite
// returns x
std::vector<double> thomas(const std::vector<double>& a, const std::vector<double>& b,
                           const std::vector<double>& c, const std::vector<double>& d);

// Newton's method for F(x) = 0, solving J dx = -F each step, halving dx if |F| grows
// F = residual, returns a vector the same size as x, finite at x0
// J = Jacobian (all partial derivatives of F), returns an n x n matrix
// x0 = starting guess, at least 1 entry
// tol = stop when |F| is below this (> 0)
// returns x where F(x) = 0; throws std::runtime_error if the Jacobian is singular or it hasn't converged after 100 steps
Eigen::VectorXd newton_system(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                              const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& J,
                              Eigen::VectorXd x0, double tol);

// how many eigenvalues of a symmetric tridiagonal matrix are below x (Sturm count)
// runs down the rows of T - xI: q_1 = alpha_1 - x, q_i = (alpha_i - x) - beta_(i-1)^2 / q_(i-1)
// (alpha = diag, beta = off) and counts the negative q's, which equals the number of eigenvalues below x
// diag = the diagonal, at least 1 entry
// off = the off-diagonal, size diag.size() - 1
// x = the value to count below, finite
// returns how many eigenvalues are below x (an eigenvalue exactly at x can land either way)
int sturm_count(const std::vector<double>& diag, const std::vector<double>& off, double x);

// lowest k eigenvalues of a symmetric tridiagonal matrix (Sturm count + bisection)
// diag = the diagonal, at least 1 entry
// off = the off-diagonal, size diag.size() - 1
// k = how many, 1 to diag.size()
// returns the k lowest eigenvalues, smallest first
std::vector<double> lowest_eigenvalues(const std::vector<double>& diag,
                                       const std::vector<double>& off, int k);

}
