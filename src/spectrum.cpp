#include "eustass/spectrum.hpp"
#include "eustass/constants.hpp"
#include "eustass/numerics.hpp"
#include <cmath>
#include <vector>
#include <stdexcept>
#include <sstream>
#include <fstream>

namespace eustass {

double photon_energy_eV(double lambda_nm) {
    if (!(lambda_nm > 0) || !std::isfinite(lambda_nm)) throw std::invalid_argument("lambda_nm must be positive and finite");
    return (hc_eVnm / lambda_nm);
}

double wavelength_nm(double E_eV) {
    if (!(E_eV > 0) || !std::isfinite(E_eV)) throw std::invalid_argument("E_eV must be positive and finite");
    return (hc_eVnm / E_eV);
}

double photon_flux_per_nm(double P_W_m2_nm, double lambda_nm) {
    if (!(P_W_m2_nm >= 0) || !std::isfinite(P_W_m2_nm)) throw std::invalid_argument("P_W_m2_nm must be finite and not negative");
    if (!(lambda_nm > 0) || !std::isfinite(lambda_nm)) throw std::invalid_argument("lambda_nm must be positive and finite");
    double lambda_m = lambda_nm * 1e-9;
    return P_W_m2_nm * lambda_m / (h * c);
}

double photon_current_A_m2(double photons_m2_s) {
    if (!(photons_m2_s >= 0) || !std::isfinite(photons_m2_s)) throw std::invalid_argument("photons_m2_s must be finite and not negative");
    return q * photons_m2_s;
}

void check_spectrum(const Spectrum& sp) {
    if (sp.lam_nm.size() != sp.P_W_m2_nm.size()) throw std::invalid_argument("lam_nm and P_W_m2_nm must be the same length");
    if (sp.lam_nm.size() < 2) throw std::invalid_argument("a spectrum needs at least 2 rows");
    for (std::size_t i = 0; i < sp.lam_nm.size(); i++) {
        if (!(sp.lam_nm[i] > 0) || !std::isfinite(sp.lam_nm[i])) throw std::invalid_argument("lam_nm must be positive and finite");
        if (!(sp.P_W_m2_nm[i] >= 0) || !std::isfinite(sp.P_W_m2_nm[i])) throw std::invalid_argument("P_W_m2_nm must be finite and not negative");
        if (i > 0 && !(sp.lam_nm[i] > sp.lam_nm[i - 1])) throw std::invalid_argument("lam_nm must be increasing, with no repeats");
    }
}

Spectrum load_g173(const std::string& path, int column) {
    if (column < 1 || column > 3) throw std::invalid_argument("column must be 1 (AM0), 2 (global) or 3 (direct)");

    std::ifstream file(path);
    if (!file) throw std::invalid_argument("can't open " + path);

    Spectrum sp;
    std::string line;
    std::getline(file, line);

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        std::stringstream row(line);
        std::string cell;
        std::vector<double> values;
        while (std::getline(row, cell, ',')) values.push_back(std::stod(cell));
        if (values.size() != 4) throw std::invalid_argument("a row in " + path + " doesn't have 4 columns");

        sp.lam_nm.push_back(values[0]);
        sp.P_W_m2_nm.push_back(values[column]);
    }

    if (sp.lam_nm.empty()) throw std::invalid_argument("no data rows in " + path);
    check_spectrum(sp);
    return sp;
}

double total_power_W_m2(const Spectrum& sp) {
    check_spectrum(sp);
    return trapz(sp.lam_nm, sp.P_W_m2_nm);
}

double total_photon_flux(const Spectrum& sp) {
    check_spectrum(sp);
    std::vector<double> Phi(sp.lam_nm.size());
    for (std::size_t i = 0; i < sp.lam_nm.size(); i++)
        Phi[i] = photon_flux_per_nm(sp.P_W_m2_nm[i], sp.lam_nm[i]);
    return trapz(sp.lam_nm, Phi);
}

double integrate_to_cutoff(const Spectrum& sp, double lam_g_nm, bool photons) {
    check_spectrum(sp);
    if (!(lam_g_nm > 0) || !std::isfinite(lam_g_nm)) throw std::invalid_argument("lam_g_nm must be positive and finite");
    if (lam_g_nm <= sp.lam_nm.front()) return 0.0;

    auto value = [photons](double P, double lam) { return photons ? photon_flux_per_nm(P, lam) : P; };

    std::vector<double> lam, y;
    for (std::size_t i = 0; i < sp.lam_nm.size() && sp.lam_nm[i] < lam_g_nm; i++) {
        lam.push_back(sp.lam_nm[i]);
        y.push_back(value(sp.P_W_m2_nm[i], sp.lam_nm[i]));
    }

    if (lam_g_nm <= sp.lam_nm.back()) {
        lam.push_back(lam_g_nm);
        y.push_back(value(interp(lam_g_nm, sp.lam_nm, sp.P_W_m2_nm), lam_g_nm));
    }

    return trapz(lam, y);
}

double photon_flux_above_gap(const Spectrum& sp, double Eg_eV) {
    check_spectrum(sp);
    if (!(Eg_eV > 0) || !std::isfinite(Eg_eV)) throw std::invalid_argument("Eg_eV must be positive and finite");
    return integrate_to_cutoff(sp, wavelength_nm(Eg_eV), true);
}

GapSplit power_split(const Spectrum& sp, double Eg_eV) {
    check_spectrum(sp);
    if (!(Eg_eV > 0) || !std::isfinite(Eg_eV)) throw std::invalid_argument("Eg_eV must be positive and finite");

    double lam_g_nm = wavelength_nm(Eg_eV);
    double P_in = total_power_W_m2(sp);

    double phi_above = integrate_to_cutoff(sp, lam_g_nm, true);
    double absorbed = integrate_to_cutoff(sp, lam_g_nm, false);

    double usable = Eg_eV * q * phi_above;
    double heat = absorbed - usable;
    double through = P_in - absorbed;

    return GapSplit{Eg_eV, lam_g_nm, P_in, through, heat, usable};
}

GapSplitNorm normalize(const GapSplit& s) {
    if (!(s.P_in > 0) || !std::isfinite(s.P_in)) throw std::invalid_argument("P_in must be positive and finite");
    if (!(s.through >= 0) || !std::isfinite(s.through)) throw std::invalid_argument("through must be finite and not negative");
    if (!(s.heat >= 0) || !std::isfinite(s.heat)) throw std::invalid_argument("heat must be finite and not negative");
    if (!(s.usable >= 0) || !std::isfinite(s.usable)) throw std::invalid_argument("usable must be finite and not negative");
    if (std::abs(s.through + s.heat + s.usable - s.P_in) > 1e-9 * s.P_in)
        throw std::invalid_argument("through + heat + usable must add up to P_in");

    double through_norm = s.through / s.P_in;
    double heat_norm = s.heat / s.P_in;
    double usable_norm = s.usable / s.P_in;
    return GapSplitNorm{s.Eg_eV, s.lam_g_nm, s.P_in, through_norm, heat_norm, usable_norm};
}

}
