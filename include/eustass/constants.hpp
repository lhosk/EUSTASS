#pragma once
#include <limits>
#include <numbers>
#include <stdexcept>

namespace eustass {

// SI values (2019 definitions)
inline constexpr double h  = 6.62607015e-34;   // Planck's constant (J*s)
inline constexpr double c  = 299792458.0;      // Speed of light (m/s)
inline constexpr double q  = 1.602176634e-19;  // Elementary charge (C)
inline constexpr double kB = 1.380649e-23;     // Boltzmann's constant (J/K)

// Measured values (CODATA 2022)
inline constexpr double m0   = 9.1093837139e-31; // Electron rest mass (kg)
inline constexpr double eps0 = 8.8541878188e-12; // Vacuum permittivity (F/m)

// Derived values
inline constexpr double pi       = std::numbers::pi;                                           // Pi (unitless)
inline constexpr double hbar     = h / (2 * pi);                                               // Reduced Planck's constant (J*s)
inline constexpr double hc_eVnm  = h * c / q * 1e9;                                            // hc for E (eV) = hc_eVnm / wavelength (nm), about 1239.84 (eV*nm)
inline constexpr double sigma_sb = 2 * pi*pi*pi*pi*pi * kB*kB*kB*kB / (15.0 * h*h*h * c*c);    // Stefan-Boltzmann constant (W/(m^2*K^4))

// Thermal voltage, kB T / q (V), T in K, 0 or more
inline constexpr double kT_over_q(double T) {
    if (!(T >= 0 && T < std::numeric_limits<double>::infinity())) throw std::invalid_argument("T must be finite and not negative");
    return kB * T / q;
}

} // namespace eustass
