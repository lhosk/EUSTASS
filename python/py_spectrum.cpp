// Python bindings for eustass/spectrum.hpp.
// Each m.def(...) is one function; the text in R"doc(...)doc" is what editors show on hover.
#include "bindings.hpp"
#include "eustass/spectrum.hpp"

void bind_spectrum(py::module_& m) {
    m.def("photon_energy_eV", &eustass::photon_energy_eV, "lambda_nm"_a, R"doc(Photon energy from wavelength.

    E = hc / λ

#### Parameters

    lambda_nm (float): λ, wavelength (nm), > 0

#### Returns

    float: photon energy (eV)

#### Examples

    >>> round(eu.photon_energy_eV(500), 4)
    2.4797
)doc");

    m.def("wavelength_nm", &eustass::wavelength_nm, "E_eV"_a, R"doc(Wavelength from photon energy.

    λ = hc / E

#### Parameters

    E_eV (float): E, photon energy (eV), > 0

#### Returns

    float: wavelength (nm)

#### Examples

    >>> round(eu.wavelength_nm(1.34), 2)
    925.26
)doc");

    // vectorize lets it take single numbers or whole arrays; np.broadcast first, so mismatched
    // shapes raise ValueError like numpy does (vectorize alone raises RuntimeError)
    m.def("photon_flux_per_nm", [](py::array_t<double, py::array::forcecast> P_W_m2_nm,
                                   py::array_t<double, py::array::forcecast> lambda_nm) -> py::object {
              static auto flux = py::vectorize(&eustass::photon_flux_per_nm);
              py::module_::import("numpy").attr("broadcast")(P_W_m2_nm, lambda_nm);
              return flux(P_W_m2_nm, lambda_nm); },
          "P_W_m2_nm"_a, "lambda_nm"_a, R"doc(Photons per second per m² per nm, from power per nm.

    Φ_λ = P_λ · λ / (hc)

Works on single numbers or whole numpy arrays.

#### Parameters

    P_W_m2_nm (float or array): P_λ, power per nm at this wavelength (W m⁻² nm⁻¹), 0 or more
    lambda_nm (float or array): λ, wavelength (nm), > 0

#### Returns

    float or array: photons per m² per second per nm (m⁻² s⁻¹ nm⁻¹)

#### Examples

    >>> f"{eu.photon_flux_per_nm(1.0, 500.0):.4e}"
    '2.5171e+18'
)doc");

    m.def("photon_current_A_m2", &eustass::photon_current_A_m2, "photons_m2_s"_a, R"doc(Current from a photon flux, one electron per photon.

    J = q · Φ

#### Parameters

    photons_m2_s (float): Φ, photons absorbed per m² per second, 0 or more

#### Returns

    float: current density (A/m²)

#### Examples

    >>> round(eu.photon_current_A_m2(2.1865e21), 2)
    350.32
)doc");

    py::class_<eustass::Spectrum>(m, "Spectrum", R"doc(A spectrum table, one row per wavelength.

#### Attributes

    lam_nm (numpy array): wavelengths (nm), positive and increasing
    P_W_m2_nm (numpy array): power per nm at each wavelength (W m⁻² nm⁻¹), 0 or more

#### Examples

    >>> sp = eu.Spectrum([400.0, 401.0, 402.0], [1.0, 3.0, 1.0])
    >>> len(sp)
    3
)doc")
        .def(py::init<>(), "An empty spectrum.")
        .def(py::init([](std::vector<double> lam_nm, std::vector<double> P_W_m2_nm) { return eustass::Spectrum{std::move(lam_nm), std::move(P_W_m2_nm)}; }),
             "lam_nm"_a, "P_W_m2_nm"_a, "A spectrum from wavelengths (nm) and power per nm (W m⁻² nm⁻¹).")
        .def_property("lam_nm", [](const eustass::Spectrum& s) { return to_numpy(s.lam_nm); },
                                [](eustass::Spectrum& s, std::vector<double> v) { s.lam_nm = std::move(v); },
                      "wavelengths (nm)")
        .def_property("P_W_m2_nm", [](const eustass::Spectrum& s) { return to_numpy(s.P_W_m2_nm); },
                                   [](eustass::Spectrum& s, std::vector<double> v) { s.P_W_m2_nm = std::move(v); },
                      "power per nm at each wavelength (W m⁻² nm⁻¹)")
        .def("__len__", [](const eustass::Spectrum& s) { return s.lam_nm.size(); }, "number of rows")
        .def("__repr__", [](const eustass::Spectrum& s) {
            if (s.lam_nm.empty()) return py::str("Spectrum(0 rows)");
            return py::str("Spectrum({} rows, {:g} to {:g} nm)").format(s.lam_nm.size(), s.lam_nm.front(), s.lam_nm.back()); });

    m.def("check_spectrum", &eustass::check_spectrum, "sp"_a, R"doc(Check a spectrum is usable.

Raises ValueError naming the problem if not. Every function that takes a
Spectrum runs this first.

Checks: both columns the same length, at least 2 rows, wavelengths
positive, finite and increasing with no repeats, powers finite and not
negative.

#### Parameters

    sp (Spectrum): the sunlight table to check

#### Returns

    None: nothing comes back; it raises ValueError if something is wrong

#### Examples

    >>> eu.check_spectrum(eu.Spectrum([400.0, 401.0], [1.0, 3.0]))
)doc");

    m.def("load_g173", &eustass::load_g173, "path"_a, "column"_a = 2, R"doc(Load the standard sunlight table (ASTM G173).

#### Parameters

    path (str): path to the csv (1 header line, then lambda_nm, am0, global, direct); a cell that
        isn't a number raises ValueError saying which line
    column (int, default 2): 1 for AM0 (space), 2 for AM1.5G global (the standard), 3 for direct

#### Returns

    Spectrum: 2002 rows from 280 to 4000 nm

#### Examples

    >>> sp = eu.load_g173("data/g173.csv")
    >>> len(sp)
    2002
)doc");

    m.def("total_power_W_m2", &eustass::total_power_W_m2, "sp"_a, R"doc(All the power in a spectrum.

    P_in = ∫ P_λ dλ

#### Parameters

    sp (Spectrum): the sunlight table, from load_g173 or one you made

#### Returns

    float: total power (W/m²): 1000.37 for global, 1347.93 for AM0, 900.14 for direct

#### Examples

    >>> round(eu.total_power_W_m2(sp), 2)
    1000.37
)doc");

    m.def("total_photon_flux", &eustass::total_photon_flux, "sp"_a, R"doc(All the photons in a spectrum.

    Φ_total = ∫ Φ_λ dλ = ∫ P_λ · λ / (hc) dλ

#### Parameters

    sp (Spectrum): the sunlight table, from load_g173 or one you made

#### Returns

    float: photons per m² per second (m⁻² s⁻¹)

#### Examples

    >>> f"{eu.total_photon_flux(sp):.4e}"
    '4.3056e+21'
)doc");

    m.def("integrate_to_cutoff", &eustass::integrate_to_cutoff, "sp"_a, "lam_g_nm"_a, "photons"_a, R"doc(Area under the spectrum from its start up to a cutoff wavelength.

    P_abs = ∫ P_λ dλ from 0 to λ_g   (photons = False)

    Φ_above = ∫ Φ_λ dλ from 0 to λ_g   (photons = True)

A cutoff before the first row gives 0, one past the last row gives the whole spectrum.

#### Parameters

    sp (Spectrum): the sunlight table, from load_g173 or one you made
    lam_g_nm (float): λ_g, cutoff wavelength (nm), > 0 and finite
    photons (bool): True to count photons, False to add up power

#### Returns

    float: power (W/m²) or photons per m² per second (m⁻² s⁻¹) below the cutoff

#### Examples

    >>> round(eu.integrate_to_cutoff(sp, 1000.0, False), 2)
    739.96
    >>> f"{eu.integrate_to_cutoff(sp, 1000.0, True):.4e}"
    '2.3756e+21'
)doc");

    m.def("photon_flux_above_gap", &eustass::photon_flux_above_gap, "sp"_a, "Eg_eV"_a, R"doc(Photons with enough energy to be absorbed by a band gap.

    Φ_above = ∫ Φ_λ dλ  from 0 to λ_g,   λ_g = hc / E_g

Only photons shorter than the cutoff λ_g can be absorbed.

#### Parameters

    sp (Spectrum): the sunlight table, from load_g173 or one you made
    Eg_eV (float): E_g, band gap (eV), > 0

#### Returns

    float: photons per m² per second that can be absorbed (m⁻² s⁻¹)

#### Examples

    >>> f"{eu.photon_flux_above_gap(sp, 1.34):.4e}"
    '2.1865e+21'
)doc");

    py::class_<eustass::GapSplit>(m, "GapSplit", R"doc(Where the sunlight goes for one band gap, in W/m².

    P_in = through + heat + usable

#### Attributes

    Eg_eV (float): the band gap this split is for (eV)
    lam_g_nm (float): its cutoff wavelength, hc / E_g (nm)
    P_in (float): all the power coming in (W/m²)
    through (float): passes through, below the gap (W/m²)
    heat (float): absorbed, lost as heat (W/m²)
    usable (float): absorbed, E_g kept per photon (W/m²)
)doc")
        .def(py::init<>())
        .def_readwrite("Eg_eV", &eustass::GapSplit::Eg_eV, "the band gap this split is for (eV)")
        .def_readwrite("lam_g_nm", &eustass::GapSplit::lam_g_nm, "its cutoff wavelength, hc / E_g (nm)")
        .def_readwrite("P_in", &eustass::GapSplit::P_in, "all the power coming in (W/m²)")
        .def_readwrite("through", &eustass::GapSplit::through, "passes through, below the gap (W/m²)")
        .def_readwrite("heat", &eustass::GapSplit::heat, "absorbed, lost as heat (W/m²)")
        .def_readwrite("usable", &eustass::GapSplit::usable, "absorbed, E_g kept per photon (W/m²)")
        .def("__repr__", [](const eustass::GapSplit& s) {
            return py::str("GapSplit(Eg_eV={!r}, lam_g_nm={!r}, P_in={!r}, through={!r}, heat={!r}, usable={!r})")
                .format(s.Eg_eV, s.lam_g_nm, s.P_in, s.through, s.heat, s.usable); });

    m.def("power_split", &eustass::power_split, "sp"_a, "Eg_eV"_a, R"doc(Where the sunlight goes for one band gap.

    P_abs = ∫ P_λ dλ from 0 to λ_g

    P_usable = E_g · Φ_above

    P_heat = P_abs − P_usable

    P_through = P_in − P_abs

#### Parameters

    sp (Spectrum): the sunlight table, from load_g173 or one you made
    Eg_eV (float): E_g, band gap (eV), > 0

#### Returns

    GapSplit: Eg_eV, lam_g_nm, P_in, through, heat, usable (W/m²)

#### Examples

    >>> s = eu.power_split(sp, 1.34)
    >>> round(s.through, 2), round(s.heat, 2), round(s.usable, 2)
    (299.18, 231.76, 469.43)
)doc");

    py::class_<eustass::GapSplitNorm>(m, "GapSplitNorm", R"doc(The same split as shares of P_in.

    through_norm + heat_norm + usable_norm = 1

#### Attributes

    Eg_eV (float): the band gap this split is for (eV)
    lam_g_nm (float): its cutoff wavelength, hc / E_g (nm)
    P_in (float): all the power coming in (W/m²)
    through_norm (float): share that passes through, below the gap (0 to 1)
    heat_norm (float): share absorbed, lost as heat (0 to 1)
    usable_norm (float): share absorbed, E_g kept per photon (0 to 1)
)doc")
        .def(py::init<>())
        .def_readwrite("Eg_eV", &eustass::GapSplitNorm::Eg_eV, "the band gap this split is for (eV)")
        .def_readwrite("lam_g_nm", &eustass::GapSplitNorm::lam_g_nm, "its cutoff wavelength, hc / E_g (nm)")
        .def_readwrite("P_in", &eustass::GapSplitNorm::P_in, "all the power coming in (W/m²)")
        .def_readwrite("through_norm", &eustass::GapSplitNorm::through_norm, "share that passes through, below the gap (0 to 1)")
        .def_readwrite("heat_norm", &eustass::GapSplitNorm::heat_norm, "share absorbed, lost as heat (0 to 1)")
        .def_readwrite("usable_norm", &eustass::GapSplitNorm::usable_norm, "share absorbed, E_g kept per photon (0 to 1)")
        .def("__repr__", [](const eustass::GapSplitNorm& s) {
            return py::str("GapSplitNorm(Eg_eV={!r}, lam_g_nm={!r}, P_in={!r}, through_norm={!r}, heat_norm={!r}, usable_norm={!r})")
                .format(s.Eg_eV, s.lam_g_nm, s.P_in, s.through_norm, s.heat_norm, s.usable_norm); });

    m.def("normalize", &eustass::normalize, "s"_a, R"doc(The same split as shares of the power coming in.

    through_norm = P_through / P_in

    heat_norm = P_heat / P_in

    usable_norm = P_usable / P_in

The three shares add up to 1. Raises ValueError if P_in isn't positive, a
part is negative, or the parts don't add up to P_in.

#### Parameters

    s (GapSplit): a split in W/m², usually from power_split

#### Returns

    GapSplitNorm: Eg_eV, lam_g_nm and P_in copied over, plus through_norm, heat_norm and usable_norm (0 to 1)

#### Examples

    >>> n = eu.normalize(eu.power_split(sp, 1.34))
    >>> round(n.through_norm, 4), round(n.heat_norm, 4), round(n.usable_norm, 4)
    (0.2991, 0.2317, 0.4693)
)doc");
}
