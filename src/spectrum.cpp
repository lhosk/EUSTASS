#include "eustass/spectrum.hpp"
#include "eustass/constants.hpp"
#include "eustass/numerics.hpp"
#include <cmath>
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
    return sp;
}

double total_power_W_m2(const Spectrum& sp) {
    return trapz(sp.lam_nm, sp.P_W_m2_nm);          // trapz checks the input
}

double total_photon_flux(const Spectrum& sp) {
    if (sp.P_W_m2_nm.size() != sp.lam_nm.size()) throw std::invalid_argument("lam_nm and P_W_m2_nm must be the same length");
    std::vector<double> Phi(sp.lam_nm.size());
    for (std::size_t i = 0; i < sp.lam_nm.size(); i++)
        Phi[i] = photon_flux_per_nm(sp.P_W_m2_nm[i], sp.lam_nm[i]);
    return trapz(sp.lam_nm, Phi);
}

}
