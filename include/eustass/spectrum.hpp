#pragma once
#include <vector>
#include <string>

namespace eustass {

// Equation (3.1): photon energy from wavelength, E = hc / lambda
// lambda_nm = wavelength (nm)
// returns photon energy (eV)
double photon_energy_eV(double lambda_nm);

// Equation (3.1): wavelength from photon energy, lambda = hc / E
// E_eV = photon energy (eV)
// returns wavelength (nm)
double wavelength_nm(double E_eV);

// Equation (3.2): photon flux from spectral irradiance, Phi_lambda = P_lambda * lambda / (h c)
// P_W_m2_nm = P_lambda, power per nm at this wavelength (W m^-2 nm^-1)
// lambda_nm = wavelength (nm)
// returns photons per m^2 per second per nm
double photon_flux_per_nm(double P_W_m2_nm, double lambda_nm);

// Equation (3.2): current from a photon flux, J = q * Phi
// photons_m2_s = photons absorbed per m^2 per second
// returns current density (A/m^2), one electron per photon
double photon_current_A_m2(double photons_m2_s);

// Equation (3.3): a spectrum table, one row per wavelength
struct Spectrum {
    std::vector<double> lam_nm; // wavelength (nm)
    std::vector<double> P_W_m2_nm; // P_lambda at that wavelength (W m^-2 nm^-1)
};

// Equation (3.3): where the sunlight goes for one band gap, in W/m^2
// through + heat + usable = P_in
struct GapSplit {
    double Eg_eV; // the band gap this split is for (eV)
    double lam_g_nm; // its cutoff wavelength, hc / Eg (nm)
    double P_in; // all the power coming in (W/m^2)
    double through; // passes through, below the gap (W/m^2)
    double heat; // absorbed, lost as heat (W/m^2)
    double usable; // absorbed, Eg kept per photon (W/m^2)
};

// Equation (3.3): the same split as shares of P_in
// through_norm + heat_norm + usable_norm = 1
struct GapSplitNorm {
    double Eg_eV; // the band gap this split is for (eV)
    double lam_g_nm; // its cutoff wavelength, hc / Eg (nm)
    double P_in; // all the power coming in (W/m^2)
    double through_norm; // share that passes through, below the gap (0 to 1)
    double heat_norm; // share absorbed, lost as heat (0 to 1)
    double usable_norm; // share absorbed, Eg kept per photon (0 to 1)
};

// Equation (3.3): load the standard sunlight table (ASTM G173)
// path = path to the csv (1 header line, then lambda_nm,am0,global,direct)
// column = 1 for AM0 (space), 2 for AM1.5G global (the standard), 3 for direct
// returns the wavelengths (nm) and that column (W m^-2 nm^-1)
Spectrum load_g173(const std::string& path, int column = 2);

// Equation (3.3): total power in a spectrum, P_in = integral of P_lambda dlambda
// sp = the spectrum (wavelength in nm, power per nm in W m^-2 nm^-1)
// returns the total power (W/m^2)
double total_power_W_m2(const Spectrum& sp);

// Equation (3.3): total photon flux in a spectrum, Phi_total = integral of Phi_lambda dlambda
// sp = the spectrum
// returns photons per m^2 per second (m^-2 s^-1)
double total_photon_flux(const Spectrum& sp);

}
