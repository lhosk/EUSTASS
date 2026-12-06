#include <doctest/doctest.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include "check.hpp"
#include "eustass/constants.hpp"
#include "eustass/spectrum.hpp"

TEST_CASE("photon_energy_eV and wavelength_nm") {
    // full digits, so even a slightly wrong hc (like 1239.9 instead of 1239.84198) fails
    CHECK(rel_err(eustass::photon_energy_eV(500), 2.479683968664005) < 1e-12);
    CHECK(rel_err(eustass::photon_energy_eV(800), 1.549802480415003) < 1e-12);
    CHECK(rel_err(eustass::photon_energy_eV(1100), 1.127129076665457) < 1e-12);
    CHECK_THROWS_AS(eustass::photon_energy_eV(0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_energy_eV(-1), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_energy_eV(NAN), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_energy_eV(INFINITY), std::invalid_argument);

    CHECK(rel_err(eustass::wavelength_nm(1.34), 925.2552121880616) < 1e-12);
    CHECK(rel_err(eustass::wavelength_nm(1.55), 799.8980544077435) < 1e-12);
    CHECK(rel_err(eustass::wavelength_nm(eustass::photon_energy_eV(633.0)), 633.0) < 1e-14);  // there and back
    CHECK_THROWS_AS(eustass::wavelength_nm(0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::wavelength_nm(-1), std::invalid_argument);
    CHECK_THROWS_AS(eustass::wavelength_nm(NAN), std::invalid_argument);
    CHECK_THROWS_AS(eustass::wavelength_nm(INFINITY), std::invalid_argument);
}

TEST_CASE("photon_flux_per_nm and photon_current_A_m2") {
    CHECK(rel_err(eustass::photon_flux_per_nm(1.0, 500.0), 2.5170582837714e18) < 1e-10);
    CHECK(rel_err(eustass::photon_flux_per_nm(2.0, 1000.0), 1.0068233135085e19) < 1e-10);
    CHECK(eustass::photon_flux_per_nm(0.0, 500.0) == 0.0);
    CHECK_THROWS_AS(eustass::photon_flux_per_nm(-1.0, 500.0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_flux_per_nm(1.0, 0.0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_flux_per_nm(1.0, -5.0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_flux_per_nm(INFINITY, 500.0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_flux_per_nm(1.0, INFINITY), std::invalid_argument);

    CHECK(rel_err(eustass::photon_current_A_m2(4.3055712927811e21), 689.82857213150) < 1e-10);
    CHECK(eustass::photon_current_A_m2(0.0) == 0.0);
    CHECK_THROWS_AS(eustass::photon_current_A_m2(-1.0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_current_A_m2(NAN), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_current_A_m2(INFINITY), std::invalid_argument);
}

TEST_CASE("load_g173") {
    const std::string path = std::string(EUSTASS_DATA_DIR) + "/g173.csv";

    // global column (the default): 2002 rows from 280 to 4000 nm
    auto sp = eustass::load_g173(path);
    CHECK(sp.lam_nm.size() == 2002);
    CHECK(sp.P_W_m2_nm.size() == 2002);
    CHECK(sp.lam_nm[0] == 280.0);                          // first row
    CHECK(rel_err(sp.P_W_m2_nm[0], 4.7309e-23) < 1e-12);
    CHECK(sp.lam_nm[340] == 500.0);                        // a row in the middle
    CHECK(rel_err(sp.P_W_m2_nm[340], 1.5451) < 1e-12);
    CHECK(sp.lam_nm.back() == 4000.0);                     // last row
    CHECK(rel_err(sp.P_W_m2_nm.back(), 0.0071043) < 1e-12);

    // the other columns
    CHECK(rel_err(eustass::load_g173(path, 1).P_W_m2_nm[0], 0.082) < 1e-12);     // AM0 at 280 nm
    CHECK(rel_err(eustass::load_g173(path, 3).P_W_m2_nm[340], 1.3391) < 1e-12);  // direct at 500 nm
    CHECK(eustass::load_g173(path, 2).P_W_m2_nm == sp.P_W_m2_nm);                        // leaving the column out means 2

    // bad input
    CHECK_THROWS_AS(eustass::load_g173("no_such_file.csv"), std::invalid_argument);  // missing file
    CHECK_THROWS_AS(eustass::load_g173(path, 0), std::invalid_argument);             // column 0 is the wavelength
    CHECK_THROWS_AS(eustass::load_g173(path, 4), std::invalid_argument);             // there's no column 4

    // bad files, written to the temp folder: a row with 3 columns, no data rows, a word where a number goes
    const std::string header = "lambda_nm,am0,global,direct\n";
    auto bad_file = [](const std::string& name, const std::string& text) {
        auto file = std::filesystem::temp_directory_path() / name;
        std::ofstream(file) << text;
        return file.string();
    };
    const std::string three_cols = bad_file("eustass_three_cols.csv", header + "280,0.082,4.7309e-23\n");
    const std::string no_rows    = bad_file("eustass_no_rows.csv", header);
    const std::string a_word     = bad_file("eustass_a_word.csv", header + "280,abc,4.7309e-23,2.5361e-26\n");
    CHECK_THROWS_AS(eustass::load_g173(three_cols), std::invalid_argument);  // a row without 4 columns
    CHECK_THROWS_AS(eustass::load_g173(no_rows), std::invalid_argument);     // only the header
    CHECK_THROWS_AS(eustass::load_g173(a_word), std::invalid_argument);      // "abc" isn't a number
    for (const auto& f : {three_cols, no_rows, a_word}) std::filesystem::remove(f);
}

TEST_CASE("total_power_W_m2") {
    const std::string path = std::string(EUSTASS_DATA_DIR) + "/g173.csv";

    CHECK(rel_err(eustass::total_power_W_m2(eustass::load_g173(path)), 1000.37066) < 1e-7);     // AM1.5G, the standard
    CHECK(rel_err(eustass::total_power_W_m2(eustass::load_g173(path, 1)), 1347.93432) < 1e-7);  // AM0, space
    CHECK(rel_err(eustass::total_power_W_m2(eustass::load_g173(path, 3)), 900.13933) < 1e-7);   // direct only

    // hand-worked: two slices, 1*(1+3)/2 + 1*(3+1)/2 = 4
    eustass::Spectrum small{{400, 401, 402}, {1, 3, 1}};
    CHECK(rel_err(eustass::total_power_W_m2(small), 4.0) < 1e-12);

    // no light gives no power
    eustass::Spectrum dark{{400, 401, 402}, {0, 0, 0}};
    CHECK(eustass::total_power_W_m2(dark) == 0.0);

    // bad input (trapz catches these)
    eustass::Spectrum empty{};
    eustass::Spectrum one_row{{500}, {1.5}};
    eustass::Spectrum mismatched{{400, 401, 402}, {1, 2}};
    CHECK_THROWS_AS(eustass::total_power_W_m2(empty), std::invalid_argument);       // no rows
    CHECK_THROWS_AS(eustass::total_power_W_m2(one_row), std::invalid_argument);     // 1 row
    CHECK_THROWS_AS(eustass::total_power_W_m2(mismatched), std::invalid_argument);  // columns differ in length
}

TEST_CASE("total_photon_flux") {
    const std::string path = std::string(EUSTASS_DATA_DIR) + "/g173.csv";

    CHECK(rel_err(eustass::total_photon_flux(eustass::load_g173(path)), 4.30557129278e21) < 1e-9);     // AM1.5G, the standard
    CHECK(rel_err(eustass::total_photon_flux(eustass::load_g173(path, 1)), 6.14777797615e21) < 1e-9);  // AM0, space
    CHECK(rel_err(eustass::total_photon_flux(eustass::load_g173(path, 3)), 3.98780377519e21) < 1e-9);  // direct only

    // hand-worked: photons per nm are P * lambda / (h c), so in units of 1e-9 / (h c) the rows are
    // 1*400, 3*401, 1*402, and two slices give (400 + 1203)/2 + (1203 + 402)/2 = 1604
    eustass::Spectrum small{{400, 401, 402}, {1, 3, 1}};
    CHECK(rel_err(eustass::total_photon_flux(small), 1604e-9 / (eustass::h * eustass::c)) < 1e-12);

    // no light gives no photons
    eustass::Spectrum dark{{400, 401, 402}, {0, 0, 0}};
    CHECK(eustass::total_photon_flux(dark) == 0.0);

    // bad input
    eustass::Spectrum empty{};
    eustass::Spectrum one_row{{500}, {1.5}};
    eustass::Spectrum mismatched{{400, 401, 402}, {1, 2}};
    eustass::Spectrum negative_power{{400, 401, 402}, {1, -3, 1}};
    eustass::Spectrum nan_power{{400, 401, 402}, {1, NAN, 1}};
    eustass::Spectrum zero_wavelength{{0, 401, 402}, {1, 3, 1}};
    CHECK_THROWS_AS(eustass::total_photon_flux(empty), std::invalid_argument);            // no rows
    CHECK_THROWS_AS(eustass::total_photon_flux(one_row), std::invalid_argument);          // 1 row
    CHECK_THROWS_AS(eustass::total_photon_flux(mismatched), std::invalid_argument);       // columns differ in length
    CHECK_THROWS_AS(eustass::total_photon_flux(negative_power), std::invalid_argument);   // power can't be negative
    CHECK_THROWS_AS(eustass::total_photon_flux(nan_power), std::invalid_argument);        // or NaN
    CHECK_THROWS_AS(eustass::total_photon_flux(zero_wavelength), std::invalid_argument);  // wavelength must be positive
}
