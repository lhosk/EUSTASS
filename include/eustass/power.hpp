#pragma once

namespace eustass {

// power from any surface, P = A * G * eta * f
// area_m2, A = active area, the part covered by working cells (m^2), 0 or more
// G_W_m2, G = solar irradiance (W/m^2), 0 or more
// eta = efficiency of the surface as a fraction, 0 to 1 (unitless)
// f = facing-the-sun factor (angle and time), 0 to 1 (unitless)
// returns power in Watts (W)
double surface_power_W(double area_m2, double G_W_m2, double eta, double f);

} // namespace eustass
