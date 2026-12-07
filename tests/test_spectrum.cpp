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
    CHECK_THROWS_AS(eustass::photon_flux_per_nm(NAN, 500.0), std::invalid_argument);   // P NaN
    CHECK_THROWS_AS(eustass::photon_flux_per_nm(1.0, NAN), std::invalid_argument);     // lambda NaN

    CHECK(rel_err(eustass::photon_current_A_m2(4.3055712927811e21), 689.82857213150) < 1e-10);
    CHECK(eustass::photon_current_A_m2(0.0) == 0.0);
    CHECK_THROWS_AS(eustass::photon_current_A_m2(-1.0), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_current_A_m2(NAN), std::invalid_argument);
    CHECK_THROWS_AS(eustass::photon_current_A_m2(INFINITY), std::invalid_argument);
}

TEST_CASE("check_spectrum") {
    // good ones pass
    CHECK_NOTHROW(eustass::check_spectrum(eustass::load_g173(std::string(EUSTASS_DATA_DIR) + "/g173.csv")));
    CHECK_NOTHROW(eustass::check_spectrum(eustass::Spectrum{{400, 401}, {1, 3}}));     // 2 rows is enough
    CHECK_NOTHROW(eustass::check_spectrum(eustass::Spectrum{{400, 401}, {0, 0}}));     // no light is fine

    // the columns
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, 401, 402}, {1, 2}}), std::invalid_argument);  // different lengths
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, 401}, {1, 2, 3}}), std::invalid_argument);    // the other way
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{}), std::invalid_argument);                         // no rows
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{500}, {1.5}}), std::invalid_argument);             // 1 row

    // the wavelengths
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{401, 400, 402}, {1, 3, 1}}), std::invalid_argument);       // out of order
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, 400, 402}, {1, 3, 1}}), std::invalid_argument);       // repeated
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{0, 401, 402}, {1, 3, 1}}), std::invalid_argument);         // zero
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{-400, 401, 402}, {1, 3, 1}}), std::invalid_argument);      // negative
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, NAN, 402}, {1, 3, 1}}), std::invalid_argument);       // NaN
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, 401, INFINITY}, {1, 3, 1}}), std::invalid_argument);  // infinite

    // the powers
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, 401, 402}, {1, -3, 1}}), std::invalid_argument);      // negative
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, 401, 402}, {1, NAN, 1}}), std::invalid_argument);     // NaN
    CHECK_THROWS_AS(eustass::check_spectrum(eustass::Spectrum{{400, 401, 402}, {1, INFINITY, 1}}), std::invalid_argument);  // infinite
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
    const std::string backwards  = bad_file("eustass_backwards.csv", header + "281,1,1,1\n280,1,1,1\n");
    const std::string half_word  = bad_file("eustass_half_word.csv", header + "280,1.5abc,1,1\n281,1,1,1\n");
    const std::string too_big    = bad_file("eustass_too_big.csv", header + "280,1e999,1,1\n281,1,1,1\n");
    CHECK_THROWS_AS(eustass::load_g173(three_cols), std::invalid_argument);  // a row without 4 columns
    CHECK_THROWS_AS(eustass::load_g173(no_rows), std::invalid_argument);     // only the header
    CHECK_THROWS_AS(eustass::load_g173(a_word), std::invalid_argument);      // "abc" isn't a number
    CHECK_THROWS_AS(eustass::load_g173(backwards), std::invalid_argument);   // wavelengths going down
    CHECK_THROWS_AS(eustass::load_g173(half_word, 1), std::invalid_argument); // "1.5abc" is only partly a number
    CHECK_THROWS_AS(eustass::load_g173(too_big, 1), std::invalid_argument);   // 1e999 is too big for a double
    try { eustass::load_g173(a_word); } catch (const std::invalid_argument& e) {
        CHECK(std::string(e.what()).find("line 2") != std::string::npos);    // the message says where
    }

    // a file saved on Windows (lines end in \r\n) reads the same
    const std::string windows = bad_file("eustass_windows.csv", "lambda_nm,am0,global,direct\r\n280,1,2,3\r\n281,4,5,6\r\n");
    auto w = eustass::load_g173(windows);
    CHECK(w.lam_nm == std::vector<double>{280, 281});
    CHECK(w.P_W_m2_nm == std::vector<double>{2, 5});
    for (const auto& f : {three_cols, no_rows, a_word, backwards, half_word, too_big, windows}) std::filesystem::remove(f);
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

    // bad input (check_spectrum catches these)
    eustass::Spectrum empty{};
    eustass::Spectrum one_row{{500}, {1.5}};
    eustass::Spectrum mismatched{{400, 401, 402}, {1, 2}};
    CHECK_THROWS_AS(eustass::total_power_W_m2(empty), std::invalid_argument);       // no rows
    CHECK_THROWS_AS(eustass::total_power_W_m2(one_row), std::invalid_argument);     // 1 row
    CHECK_THROWS_AS(eustass::total_power_W_m2(mismatched), std::invalid_argument);  // columns differ in length
    CHECK_THROWS_AS(eustass::total_power_W_m2(eustass::Spectrum{{400, 401, 402}, {1, -3, 1}}), std::invalid_argument);  // negative power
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

TEST_CASE("photon_flux_above_gap") {
    const std::string path = std::string(EUSTASS_DATA_DIR) + "/g173.csv";
    const auto sp = eustass::load_g173(path);

    // AM1.5G for silicon (1.12 eV), the best single gap (1.34 eV) and a perovskite-like gap (1.55 eV)
    CHECK(rel_err(eustass::photon_flux_above_gap(sp, 1.12), 2.7344555269347234e21) < 1e-12);
    CHECK(rel_err(eustass::photon_flux_above_gap(sp, 1.34), 2.1865474604811344e21) < 1e-12);
    CHECK(rel_err(eustass::photon_flux_above_gap(sp, 1.55), 1.7016548889418143e21) < 1e-12);
    CHECK(rel_err(eustass::photon_flux_above_gap(eustass::load_g173(path, 1), 1.34), 2.650548904982694e21) < 1e-12);   // AM0, space
    CHECK(rel_err(eustass::photon_flux_above_gap(eustass::load_g173(path, 3), 1.34), 1.9414641097109248e21) < 1e-12);  // direct only

    // hand-worked: cutoff at 401.5 nm, between the rows. Power there is halfway from 3 to 1, so 2.
    // In units of 1e-9 / (h c) the points are 1*400, 3*401 and 2*401.5:
    // (400 + 1203)/2 * 1 + (1203 + 803)/2 * 0.5 = 801.5 + 501.5 = 1303
    eustass::Spectrum small{{400, 401, 402}, {1, 3, 1}};
    CHECK(rel_err(eustass::photon_flux_above_gap(small, eustass::hc_eVnm / 401.5), 1303e-9 / (eustass::h * eustass::c)) < 1e-12);

    // cutoff right on a row (401 nm): just the first slice, (400 + 1203)/2 = 801.5
    CHECK(rel_err(eustass::photon_flux_above_gap(small, eustass::hc_eVnm / 401.0), 801.5e-9 / (eustass::h * eustass::c)) < 1e-12);

    // the two ends: a tiny gap absorbs everything, a huge one nothing
    CHECK(eustass::photon_flux_above_gap(sp, 0.2) == eustass::total_photon_flux(sp));  // cutoff past 4000 nm
    CHECK(eustass::photon_flux_above_gap(sp, 5.0) == 0.0);                             // cutoff before 280 nm

    // a bigger gap never absorbs more
    CHECK(eustass::photon_flux_above_gap(sp, 1.55) < eustass::photon_flux_above_gap(sp, 1.34));

    // no light gives no photons
    eustass::Spectrum dark{{400, 401, 402}, {0, 0, 0}};
    CHECK(eustass::photon_flux_above_gap(dark, 3.09) == 0.0);

    // bad input
    CHECK_THROWS_AS(eustass::photon_flux_above_gap(sp, 0.0), std::invalid_argument);       // Eg_eV = 0
    CHECK_THROWS_AS(eustass::photon_flux_above_gap(sp, -1.34), std::invalid_argument);     // Eg_eV negative
    CHECK_THROWS_AS(eustass::photon_flux_above_gap(sp, NAN), std::invalid_argument);       // Eg_eV NaN
    CHECK_THROWS_AS(eustass::photon_flux_above_gap(sp, INFINITY), std::invalid_argument);  // Eg_eV infinite
    eustass::Spectrum mismatched{{400, 401, 402}, {1, 2}};
    CHECK_THROWS_AS(eustass::photon_flux_above_gap(mismatched, 1.34), std::invalid_argument);  // bad spectrum
}

TEST_CASE("power_split") {
    const std::string path = std::string(EUSTASS_DATA_DIR) + "/g173.csv";
    const auto sp = eustass::load_g173(path);

    // AM1.5G at 1.34 eV, every field
    auto s = eustass::power_split(sp, 1.34);
    CHECK(s.Eg_eV == 1.34);
    CHECK(rel_err(s.lam_g_nm, 925.2552121880616) < 1e-12);
    CHECK(rel_err(s.P_in, 1000.3706555734398) < 1e-12);
    CHECK(rel_err(s.through, 299.17879014662117) < 1e-12);
    CHECK(rel_err(s.heat, 231.75834188462039) < 1e-12);
    CHECK(rel_err(s.usable, 469.4335235421982) < 1e-12);

    // silicon, AM0 and direct
    auto si = eustass::power_split(sp, 1.12);
    CHECK(rel_err(si.through, 192.52163213122469) < 1e-12);
    CHECK(rel_err(si.heat, 317.16797922191421) < 1e-12);
    CHECK(rel_err(si.usable, 490.68104422030086) < 1e-12);
    auto am0 = eustass::power_split(eustass::load_g173(path, 1), 1.34);
    CHECK(rel_err(am0.usable, 569.05076806023283) < 1e-12);
    auto direct = eustass::power_split(eustass::load_g173(path, 3), 1.34);
    CHECK(rel_err(direct.usable, 416.81616993201317) < 1e-12);

    // the three parts add back up to P_in, and usable matches the photon count
    CHECK(rel_err(s.through + s.heat + s.usable, s.P_in) < 1e-12);
    CHECK(rel_err(s.usable, 1.34 * eustass::q * eustass::photon_flux_above_gap(sp, 1.34)) < 1e-12);

    // hand-worked: cutoff at 401.5 nm, power there is 2
    // P_in = (1+3)/2 + (3+1)/2 = 4, absorbed = (1+3)/2 * 1 + (3+2)/2 * 0.5 = 3.25, so through = 0.75
    // usable = Eg * 1303e-9 / (h c) with Eg = hc / 401.5 nm, which is 1303 / 401.5
    eustass::Spectrum small{{400, 401, 402}, {1, 3, 1}};
    auto h = eustass::power_split(small, eustass::hc_eVnm / 401.5);
    CHECK(rel_err(h.P_in, 4.0) < 1e-12);
    CHECK(rel_err(h.through, 0.75) < 1e-12);
    CHECK(rel_err(h.usable, 1303.0 / 401.5) < 1e-12);
    CHECK(rel_err(h.heat, 3.25 - 1303.0 / 401.5) < 1e-9);

    // the two ends: a tiny gap absorbs everything, a huge one nothing
    auto tiny = eustass::power_split(sp, 0.2);
    CHECK(tiny.through == 0.0);
    CHECK(rel_err(tiny.heat + tiny.usable, tiny.P_in) < 1e-12);
    auto huge = eustass::power_split(sp, 5.0);
    CHECK(huge.through == huge.P_in);
    CHECK(huge.heat == 0.0);
    CHECK(huge.usable == 0.0);

    // a bigger gap lets more through
    CHECK(eustass::power_split(sp, 1.55).through > s.through);

    // a spectrum that starts at zero power, with the cutoff inside its first slice: heat is exactly 0 there,
    // and rounding mustn't push it below 0, or normalize would reject power_split's own answer
    eustass::Spectrum lead{{400, 401, 402}, {0, 3, 1}};
    int negative_heat = 0, rejected = 0;
    for (int k = 1; k < 1000; k++) {
        auto e = eustass::power_split(lead, eustass::hc_eVnm / (400.0 + k * 1e-3));
        if (e.heat < 0) negative_heat++;
        try { eustass::normalize(e); } catch (const std::invalid_argument&) { rejected++; }
    }
    CHECK(negative_heat == 0);
    CHECK(rejected == 0);

    // cutoff exactly on the last row: everything is absorbed, nothing below zero passes through
    CHECK(eustass::power_split(sp, eustass::photon_energy_eV(4000.0)).through >= 0.0);

    // no light gives zeros
    eustass::Spectrum dark{{400, 401, 402}, {0, 0, 0}};
    auto d = eustass::power_split(dark, 3.09);
    CHECK(d.P_in == 0.0);
    CHECK(d.through == 0.0);
    CHECK(d.heat == 0.0);
    CHECK(d.usable == 0.0);

    // bad input
    CHECK_THROWS_AS(eustass::power_split(sp, 0.0), std::invalid_argument);       // Eg_eV = 0
    CHECK_THROWS_AS(eustass::power_split(sp, -1.34), std::invalid_argument);     // Eg_eV negative
    CHECK_THROWS_AS(eustass::power_split(sp, NAN), std::invalid_argument);       // Eg_eV NaN
    CHECK_THROWS_AS(eustass::power_split(sp, INFINITY), std::invalid_argument);  // Eg_eV infinite
    eustass::Spectrum mismatched{{400, 401, 402}, {1, 2}};
    CHECK_THROWS_AS(eustass::power_split(mismatched, 1.34), std::invalid_argument);  // bad spectrum
}

TEST_CASE("integrate_to_cutoff") {
    const std::string path = std::string(EUSTASS_DATA_DIR) + "/g173.csv";
    const auto sp = eustass::load_g173(path);

    // AM1.5G up to 1000 nm (a table row), power and photons
    CHECK(rel_err(eustass::integrate_to_cutoff(sp, 1000.0, false), 739.96319773393941) < 1e-12);
    CHECK(rel_err(eustass::integrate_to_cutoff(sp, 1000.0, true), 2.375561654930868e21) < 1e-12);

    // the same numbers photon_flux_above_gap and power_split use at 1.34 eV
    const double lam_g = eustass::wavelength_nm(1.34);
    CHECK(rel_err(eustass::integrate_to_cutoff(sp, lam_g, true), eustass::photon_flux_above_gap(sp, 1.34)) < 1e-15);
    CHECK(rel_err(eustass::integrate_to_cutoff(sp, lam_g, false), 701.19186542681859) < 1e-12);

    // hand-worked: cutoff at 401.5 nm, between the rows. Power there is halfway from 3 to 1, so 2.
    // power: (1+3)/2 * 1 + (3+2)/2 * 0.5 = 3.25
    // photons, in units of 1e-9 / (h c): (400 + 1203)/2 * 1 + (1203 + 803)/2 * 0.5 = 1303
    eustass::Spectrum small{{400, 401, 402}, {1, 3, 1}};
    CHECK(rel_err(eustass::integrate_to_cutoff(small, 401.5, false), 3.25) < 1e-12);
    CHECK(rel_err(eustass::integrate_to_cutoff(small, 401.5, true), 1303e-9 / (eustass::h * eustass::c)) < 1e-12);
    CHECK(rel_err(eustass::integrate_to_cutoff(small, 401.0, false), 2.0) < 1e-12);  // right on a row: just the first slice

    // the two ends: before the table gives 0, past it gives everything
    CHECK(eustass::integrate_to_cutoff(small, 400.0, false) == 0.0);
    CHECK(eustass::integrate_to_cutoff(small, 100.0, true) == 0.0);
    CHECK(eustass::integrate_to_cutoff(small, 402.0, false) == eustass::total_power_W_m2(small));
    CHECK(eustass::integrate_to_cutoff(sp, 5000.0, true) == eustass::total_photon_flux(sp));

    // no light gives nothing
    eustass::Spectrum dark{{400, 401, 402}, {0, 0, 0}};
    CHECK(eustass::integrate_to_cutoff(dark, 401.5, false) == 0.0);
    CHECK(eustass::integrate_to_cutoff(dark, 401.5, true) == 0.0);

    // bad input
    CHECK_THROWS_AS(eustass::integrate_to_cutoff(sp, 0.0, true), std::invalid_argument);       // lam_g_nm = 0
    CHECK_THROWS_AS(eustass::integrate_to_cutoff(sp, -925.0, true), std::invalid_argument);    // lam_g_nm negative
    CHECK_THROWS_AS(eustass::integrate_to_cutoff(sp, NAN, false), std::invalid_argument);      // lam_g_nm NaN
    CHECK_THROWS_AS(eustass::integrate_to_cutoff(sp, INFINITY, false), std::invalid_argument); // lam_g_nm infinite
    eustass::Spectrum mismatched{{400, 401, 402}, {1, 2}};
    CHECK_THROWS_AS(eustass::integrate_to_cutoff(mismatched, 401.5, true), std::invalid_argument);  // bad spectrum
}

TEST_CASE("GapSplit and GapSplitNorm start at 0") {
    eustass::GapSplit s;
    CHECK(s.Eg_eV == 0); CHECK(s.lam_g_nm == 0); CHECK(s.P_in == 0);
    CHECK(s.through == 0); CHECK(s.heat == 0); CHECK(s.usable == 0);
    eustass::GapSplitNorm n;
    CHECK(n.Eg_eV == 0); CHECK(n.lam_g_nm == 0); CHECK(n.P_in == 0);
    CHECK(n.through_norm == 0); CHECK(n.heat_norm == 0); CHECK(n.usable_norm == 0);
    CHECK_THROWS_AS(eustass::normalize(s), std::invalid_argument);   // an empty split has no P_in
}

TEST_CASE("normalize") {
    const std::string path = std::string(EUSTASS_DATA_DIR) + "/g173.csv";
    const auto sp = eustass::load_g173(path);

    // AM1.5G at 1.34 eV, every field
    auto s = eustass::power_split(sp, 1.34);
    auto n = eustass::normalize(s);
    CHECK(n.Eg_eV == s.Eg_eV);
    CHECK(n.lam_g_nm == s.lam_g_nm);
    CHECK(n.P_in == s.P_in);
    CHECK(rel_err(n.through_norm, 0.29906793894821287) < 1e-12);
    CHECK(rel_err(n.heat_norm, 0.23167247119196052) < 1e-12);
    CHECK(rel_err(n.usable_norm, 0.46925958985982658) < 1e-12);
    CHECK(std::abs(n.through_norm + n.heat_norm + n.usable_norm - 1.0) < 1e-15);  // the shares add up to 1

    // hand-made split: 1 + 1 + 2 = 4, so 0.25, 0.25 and 0.5
    eustass::GapSplit h{1.5, 826.6, 4.0, 1.0, 1.0, 2.0};
    auto hn = eustass::normalize(h);
    CHECK(hn.Eg_eV == 1.5);
    CHECK(hn.lam_g_nm == 826.6);
    CHECK(hn.P_in == 4.0);
    CHECK(hn.through_norm == 0.25);
    CHECK(hn.heat_norm == 0.25);
    CHECK(hn.usable_norm == 0.5);

    // zeros are fine: a tiny gap lets nothing through, a huge one absorbs nothing
    auto tiny = eustass::normalize(eustass::power_split(sp, 0.2));
    CHECK(tiny.through_norm == 0.0);
    CHECK(std::abs(tiny.heat_norm + tiny.usable_norm - 1.0) < 1e-15);
    auto huge = eustass::normalize(eustass::power_split(sp, 5.0));
    CHECK(huge.through_norm == 1.0);
    CHECK(huge.heat_norm == 0.0);
    CHECK(huge.usable_norm == 0.0);

    // rounding-size differences in the sum still pass
    CHECK_NOTHROW(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, 1.0, 1.0, 2.0 + 1e-12}));

    // bad input
    CHECK_THROWS_AS(eustass::normalize(eustass::power_split(eustass::Spectrum{{400, 401}, {0, 0}}, 3.0)), std::invalid_argument);  // dark: P_in = 0
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, -4.0, 1.0, 1.0, 2.0}), std::invalid_argument);       // P_in negative
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, NAN, 1.0, 1.0, 2.0}), std::invalid_argument);        // P_in NaN
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, INFINITY, 1.0, 1.0, 2.0}), std::invalid_argument);   // P_in infinite
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, -1.0, 3.0, 2.0}), std::invalid_argument);       // through negative
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, NAN, 1.0, 2.0}), std::invalid_argument);        // through NaN
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, 3.0, -1.0, 2.0}), std::invalid_argument);       // heat negative
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, 1.0, INFINITY, 2.0}), std::invalid_argument);   // heat infinite
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, 3.0, 2.0, -1.0}), std::invalid_argument);       // usable negative
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, 1.0, 1.0, NAN}), std::invalid_argument);        // usable NaN
    CHECK_THROWS_AS(eustass::normalize(eustass::GapSplit{1.5, 826.6, 4.0, 1.0, 1.0, 1.0}), std::invalid_argument);        // parts add to 3, not 4
}
