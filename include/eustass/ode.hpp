#pragma once
#include <functional>
#include <vector>

namespace eustass {

// checks the inputs of one time step, and throws std::invalid_argument naming the problem if not:
// t and y finite, h positive and finite. euler_step and rk4_step call it first.
// t = time now, y = value now, h = step size
void check_step_inputs(double t, double y, double h);

// one Euler step for dy/dt = f(t, y), y_next = y + h f(t, y)
// f = the slope dy/dt = f(t, y); a step that comes out NaN or infinite throws
// t = time now, y = value now (finite)
// h = step size (> 0)
// returns y after the step
double euler_step(const std::function<double(double, double)>& f, double t, double y, double h);

// one RK4 step for dy/dt = f(t, y), y_next = y + h/6 (k1 + 2 k2 + 2 k3 + k4)
// f = the slope dy/dt = f(t, y); a step that comes out NaN or infinite throws
// t = time now, y = value now (finite)
// h = step size (> 0)
// returns y after the step
double rk4_step(const std::function<double(double, double)>& f, double t, double y, double h);

// one implicit Euler step of dc/dt = D d2c/dx2 (stable for any dt)
// c = concentration on an even grid, ends included, at least 3 points (updated in place)
// D = diffusion coefficient (m^2/s, >= 0)
// h = grid spacing (m, > 0)
// dt = time step (s, > 0)
// c_left, c_right = values held at the two ends
void implicit_diffusion_step(std::vector<double>& c, double D, double h, double dt,
                             double c_left, double c_right);

}
