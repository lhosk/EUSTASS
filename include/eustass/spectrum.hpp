#pragma once
#include <vector>
#include <string>

namespace eustass {

// photon energy from wavelength, E = hc / lambda
// lambda_nm = wavelength (nm), > 0
// returns photon energy (eV)
double photon_energy_eV(double lambda_nm);

// wavelength from photon energy, lambda = hc / E
// E_eV = photon energy (eV), > 0
// returns wavelength (nm)
double wavelength_nm(double E_eV);

// photon flux from spectral irradiance, Phi_lambda = P_lambda * lambda / (h c)
// P_W_m2_nm = P_lambda, power per nm at this wavelength (W m^-2 nm^-1), 0 or more
// lambda_nm = wavelength (nm), > 0
// returns photons per m^2 per second per nm
double photon_flux_per_nm(double P_W_m2_nm, double lambda_nm);

// current from a photon flux, J = q * Phi
// photons_m2_s = photons absorbed per m^2 per second, 0 or more
// returns current density (A/m^2), one electron per photon
double photon_current_A_m2(double photons_m2_s);

// a spectrum table, one row per wavelength
struct Spectrum {
    std::vector<double> lam_nm; // wavelength (nm)
    std::vector<double> P_W_m2_nm; // P_lambda at that wavelength (W m^-2 nm^-1)
};

// checks a spectrum is usable, and throws std::invalid_argument naming the problem if not:
// both columns the same length, at least 2 rows, wavelengths positive, finite and increasing
// with no repeats, powers finite and not negative. Every function that takes a Spectrum calls it.
// sp = the spectrum
void check_spectrum(const Spectrum& sp);

// where the sunlight goes for one band gap, in W/m^2
// through + heat + usable = P_in
struct GapSplit {
    double Eg_eV = 0; // the band gap this split is for (eV)
    double lam_g_nm = 0; // its cutoff wavelength, hc / Eg (nm)
    double P_in = 0; // all the power coming in (W/m^2)
    double through = 0; // passes through, below the gap (W/m^2)
    double heat = 0; // absorbed, lost as heat (W/m^2)
    double usable = 0; // absorbed, Eg kept per photon (W/m^2)
};

// the same split as shares of P_in
// through_norm + heat_norm + usable_norm = 1
struct GapSplitNorm {
    double Eg_eV = 0; // the band gap this split is for (eV)
    double lam_g_nm = 0; // its cutoff wavelength, hc / Eg (nm)
    double P_in = 0; // all the power coming in (W/m^2)
    double through_norm = 0; // share that passes through, below the gap (0 to 1)
    double heat_norm = 0; // share absorbed, lost as heat (0 to 1)
    double usable_norm = 0; // share absorbed, Eg kept per photon (0 to 1)
};

// load the standard sunlight table (ASTM G173)
// path = path to the csv (1 header line, then lambda_nm,am0,global,direct)
// column = 1 for AM0 (space), 2 for AM1.5G global (the standard), 3 for direct
// returns the wavelengths (nm) and that column (W m^-2 nm^-1)
// throws if the file won't open, column isn't 1 to 3, or a cell isn't a number (the message names the line)
Spectrum load_g173(const std::string& path, int column = 2);

// total power in a spectrum, P_in = integral of P_lambda dlambda
// sp = the spectrum (wavelength in nm, power per nm in W m^-2 nm^-1)
// returns the total power (W/m^2)
double total_power_W_m2(const Spectrum& sp);

// total photon flux in a spectrum, Phi_total = integral of Phi_lambda dlambda
// sp = the spectrum
// returns photons per m^2 per second (m^-2 s^-1)
double total_photon_flux(const Spectrum& sp);

// area under the spectrum from its start up to a cutoff wavelength
// photons = false: power, P_abs = integral from 0 to lambda_g of P_lambda dlambda (W/m^2)
// photons = true: photons, Phi_above = integral from 0 to lambda_g of Phi_lambda dlambda (m^-2 s^-1)
// a cutoff before the first row gives 0, one past the last row gives the whole spectrum
// sp = the spectrum
// lam_g_nm = cutoff wavelength (nm), > 0 and finite
// photons = true to count photons, false to add up power
// returns the power (W/m^2) or photons per m^2 per second (m^-2 s^-1) below the cutoff
double integrate_to_cutoff(const Spectrum& sp, double lam_g_nm, bool photons);

// photon flux above the band gap, Phi_above = integral from 0 to lambda_g of Phi_lambda dlambda
// where lambda_g = hc / Eg is the cutoff: only photons shorter than it can be absorbed
// sp = the spectrum
// Eg_eV = band gap (eV), > 0
// returns photons per m^2 per second that can be absorbed (m^-2 s^-1)
double photon_flux_above_gap(const Spectrum& sp, double Eg_eV);

// where the sunlight goes for one band gap
// P_absorbed = integral from 0 to lambda_g of P_lambda dlambda
// usable = Eg * Phi_above, the photons above the gap each keep Eg
// through = P_in - P_absorbed, heat = P_absorbed - usable
// sp = the spectrum
// Eg_eV = band gap (eV), > 0
// returns a GapSplit with Eg_eV, lam_g_nm, P_in, through, heat, usable (W/m^2)
GapSplit power_split(const Spectrum& sp, double Eg_eV);

// the same split as shares of the power coming in
// through_norm = through / P_in, heat_norm = heat / P_in, usable_norm = usable / P_in
// so through_norm + heat_norm + usable_norm = 1
// s = a split in W/m^2, from power_split; throws std::invalid_argument if P_in isn't positive and finite,
//     a part is negative or not finite, or the parts don't add up to P_in (within 1e-9 * P_in)
// returns a GapSplitNorm with Eg_eV, lam_g_nm and P_in copied over, and the three shares (0 to 1)
GapSplitNorm normalize(const GapSplit& s);

}
