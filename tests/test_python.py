# Tests for the Python module: every function once from Python, called with its
# argument names, so a mistake in python/ (a wrong name, argument or
# return) shows up here. Build the module first (see the README), then, from EUSTASS/:
#   python tests/test_python.py               uses the module in build/python/
#   python tests/test_python.py other/folder  uses the module in other/folder/
import doctest
import math
import os
import re
import sys
from pathlib import Path

try:
    import numpy as np
except ImportError:
    sys.exit(f"numpy isn't installed for this Python ({sys.executable}).\n"
             "Install it with: pip install numpy")

ROOT = Path(__file__).resolve().parent.parent
MODULE_DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "build" / "python"
sys.path.insert(0, str(MODULE_DIR))
try:
    import eustass as eu
except ImportError as e:
    sys.exit(f"Can't import eustass from {MODULE_DIR}: {e}\n"
             f"The module has to be built with this same Python ({sys.version.split()[0]}).\n"
             "Activate the Python you want, delete build/CMakeCache.txt and build again.")

DATA = str(ROOT / "data" / "g173.csv")
checks = 0


def close(got, want, tol=1e-12):
    global checks
    checks += 1
    got, want = np.asarray(got, float), np.asarray(want, float)
    assert got.shape == want.shape, f"shape {got.shape}, wanted {want.shape}"
    assert np.all(np.abs(got - want) <= tol * np.maximum(np.abs(want), 1e-300)), f"got {got}, wanted {want}"


def ok(condition, message):
    global checks
    checks += 1
    assert condition, message


def bad(fn, *args):
    global checks
    checks += 1
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError(f"{fn.__name__}{args} should raise ValueError")


# constants
close([eu.h, eu.c, eu.q, eu.kB], [6.62607015e-34, 299792458.0, 1.602176634e-19, 1.380649e-23], 0)
close([eu.m0, eu.eps0, eu.pi], [9.1093837139e-31, 8.8541878188e-12, math.pi], 0)
close([eu.hbar, eu.sigma_sb], [1.0545718176461565e-34, 5.670374419184429e-8], 1e-14)
close(eu.hc_eVnm, 1239.8419843320025)
close(eu.kT_over_q(T=300.0), 0.025851999786435535)
bad(eu.kT_over_q, -1.0)

# power
close(eu.surface_power_W(area_m2=10.0, G_W_m2=1000.0, eta=0.20, f=0.455), 910.0)
bad(eu.surface_power_W, -1.0, 1000.0, 0.2, 0.4)

# spectrum
close(eu.photon_energy_eV(lambda_nm=550.0), 2.254258153330914)
close(eu.wavelength_nm(E_eV=1.34), 925.2552121880616)
close(eu.photon_flux_per_nm(P_W_m2_nm=1.0, lambda_nm=500.0), 2.5170582837714e18, 1e-10)
close(eu.photon_flux_per_nm(np.array([1.0, 2.0]), np.array([500.0, 1000.0])), [2.5170582837714e18, 1.0068233135085e19], 1e-10)
close(eu.photon_current_A_m2(photons_m2_s=4.3055712927811e21), 689.8285721315, 1e-10)
bad(eu.photon_energy_eV, 0.0)
bad(eu.photon_flux_per_nm, -1.0, 500.0)

sp = eu.load_g173(DATA)
ok(len(sp) == 2002 and isinstance(sp.lam_nm, np.ndarray) and isinstance(sp.P_W_m2_nm, np.ndarray), "Spectrum columns come back as numpy arrays")
close([sp.lam_nm[0], sp.lam_nm[-1], sp.P_W_m2_nm[340]], [280.0, 4000.0, 1.5451])
close(eu.total_power_W_m2(sp), 1000.37066, 1e-7)
close(eu.total_photon_flux(sp=sp), 4.30557129278e21, 1e-9)
close(eu.integrate_to_cutoff(sp=sp, lam_g_nm=1000.0, photons=False), 739.96319773393941)
close(eu.integrate_to_cutoff(sp, 1000.0, True), 2.375561654930868e21)
bad(eu.integrate_to_cutoff, sp, 0.0, True)
close(eu.photon_flux_above_gap(sp=sp, Eg_eV=1.34), 2.1865474604811344e21)
bad(eu.photon_flux_above_gap, sp, 0.0)
ok(isinstance(eu.photon_flux_per_nm(1.0, 500.0), float), "photon_flux_per_nm gives a plain number for plain numbers")
bad(eu.photon_flux_per_nm, np.array([1.0, 2.0]), np.array([500.0, 600.0, 700.0]))   # shapes that don't fit together
s = eu.power_split(sp=sp, Eg_eV=1.34)
close([s.through, s.heat, s.usable], [299.17879014662117, 231.75834188462039, 469.4335235421982])
bad(eu.power_split, sp, 0.0)
n = eu.normalize(s=s)
ok(repr(s).startswith("GapSplit(Eg_eV=1.34, lam_g_nm=925.255") and repr(n).startswith("GapSplitNorm(Eg_eV=1.34"), "splits print their fields")
ok(repr(sp) == "Spectrum(2002 rows, 280 to 4000 nm)" and repr(eu.Spectrum()) == "Spectrum(0 rows)", "spectra print their size")
ok(repr(eu.GapSplit()) == "GapSplit(Eg_eV=0.0, lam_g_nm=0.0, P_in=0.0, through=0.0, heat=0.0, usable=0.0)", "an empty split is all zeros")
close([n.through_norm, n.heat_norm, n.usable_norm], [0.29906793894821287, 0.23167247119196052, 0.46925958985982658])
bad(eu.normalize, eu.GapSplit())
close(eu.total_power_W_m2(sp=eu.load_g173(path=DATA, column=1)), 1347.93432, 1e-7)
small = eu.Spectrum(lam_nm=[400.0, 401.0, 402.0], P_W_m2_nm=[1.0, 3.0, 1.0])
close(eu.total_power_W_m2(small), 4.0)
bad(eu.load_g173, DATA, 4)
ok(eu.check_spectrum(sp=small) is None, "a good spectrum passes check_spectrum")
bad(eu.check_spectrum, eu.Spectrum([400.0, 401.0, 402.0], [1.0, 2.0]))
bad(eu.load_g173, "no_such_file.csv")
gs = eu.GapSplit()
gs.heat = 2.5
close([gs.heat, gs.usable], [2.5, 0.0])

# numerics
close(eu.one_minus_cos(x=1e-8), 5e-17)
close(eu.trapz(x=[0.0, 1.0, 2.0], y=[5.0, 7.0, 4.0]), 11.5)
bad(eu.trapz, [0.0, 1.0, 2.0], [5.0, float("nan"), 4.0])
S = eu.cumulative_trapz(x=[0.0, 1.0, 2.0], y=[5.0, 7.0, 4.0])
ok(isinstance(S, np.ndarray), "cumulative_trapz gives a numpy array")
close(S, [0.0, 6.0, 11.5])
close(eu.simpson(f=lambda x: x * x * x / math.expm1(x) if x else 0.0, a=0.0, b=50.0, N=1000), math.pi ** 4 / 15, 1e-6)
close(eu.interp(x=1.5, xs=[1.0, 2.0, 4.0], ys=[10.0, 20.0, 0.0]), 15.0)
close(eu.bisect(f=lambda x: x - math.cos(x), a=0.0, b=1.0, tol=1e-13), 0.739085133215, 1e-11)
close(eu.bisect(lambda x: 1e-200 * (x - 0.3), 0.0, 1.0, 1e-12), 0.3, 1e-10)
close(eu.lambert_w(z=1.0), 0.567143290410)
close(eu.golden_max(f=lambda x: -(x - 2.0) ** 2, a=0.0, b=5.0, tol=1e-10), 2.0, 1e-9)
close(eu.amdahl_speedup(p=0.95, N=8), 5.925925925925926)
bad(eu.trapz, [0.0, 1.0, 2.0], [1.0, 2.0])
bad(eu.simpson, math.sin, 0.0, 1.0, 3)
bad(eu.bisect, lambda x: x * x + 1, -1.0, 1.0, 1e-12)

# linear algebra
x = eu.thomas(a=[0.0, -1.0, -1.0], b=[2.0, 2.0, 2.0], c=[-1.0, -1.0, 0.0], d=[1.0, 0.0, 1.0])
ok(isinstance(x, np.ndarray), "thomas gives a numpy array")
close(x, [1.0, 1.0, 1.0])
root = eu.newton_system(F=lambda v: np.array([v[0] ** 2 + v[1] ** 2 - 4.0, v[0] * v[1] - 1.0]),
                        J=lambda v: np.array([[2 * v[0], 2 * v[1]], [v[1], v[0]]]), x0=np.array([2.0, 0.5]), tol=1e-13)
close(root, [1.9318516525781366, 0.5176380902050415], 1e-10)
ok(eu.sturm_count(diag=[2.0, 2.0], off=[1.0], x=2.5) == 1 and eu.sturm_count([2.0, 2.0], [1.0], 4.0) == 2, "sturm_count counts eigenvalues below x")
bad(eu.sturm_count, [2.0, 2.0], [], 1.0)
close(eu.lowest_eigenvalues(diag=[2.0, 2.0], off=[1.0], k=2), [1.0, 3.0], 1e-13)
bad(eu.lowest_eigenvalues, [2.0, 2.0], [1.0], 3)

# time steps
ok(eu.check_step_inputs(t=0.0, y=1.0, h=0.1) is None, "good step inputs pass check_step_inputs")
bad(eu.check_step_inputs, 0.0, 1.0, 0.0)
close(eu.euler_step(f=lambda t, y: y, t=0.0, y=1.0, h=0.1), 1.1)
close(eu.rk4_step(f=lambda t, y: 2.0 * t, t=0.0, y=0.0, h=1.0), 1.0)
c_old = [5.0, 1.0, 2.0, 3.0, 5.0]
c_new = eu.implicit_diffusion_step(c=c_old, D=0.0, h=0.1, dt=0.1, c_left=0.0, c_right=9.0)
close(c_new, [0.0, 1.0, 2.0, 3.0, 9.0])
ok(c_old == [5.0, 1.0, 2.0, 3.0, 5.0], "the list you pass in stays the same; the new one comes back")
bad(eu.euler_step, lambda t, y: y, 0.0, 1.0, 0.0)

# statistics
ok(abs(eu.mc_pi(1000000) - math.pi) < 5 * 0.0016, "mc_pi lands near pi")
ok(eu.mc_pi(N=10000, seed=7) == eu.mc_pi(N=10000, seed=7), "same seed, same answer")
th = eu.levenberg_marquardt(model=lambda x, th: th[0] * math.exp(th[1] * x), x=[0.0, 1.0, 2.0, 3.0, 4.0],
                            y=[2.0 * math.exp(0.5 * x) for x in range(5)], theta0=[1.0, 0.1])
close(th, [2.0, 0.5], 1e-8)
bad(eu.mc_pi, 0)
bad(eu.mc_pi, -(2**40))   # past 32 bits: still a ValueError, not a TypeError, on Windows too
bad(eu.levenberg_marquardt, lambda x, th: float("nan"), [0.0, 1.0], [1.0, 2.0], [1.0])

# vectors
a, b = eu.Vec3(x=1.0, y=2.0, z=3.0), eu.Vec3(4.0, 5.0, 6.0)
s, d, k, n = a + b, b - a, 2.0 * a, eu.cross(a=eu.Vec3(1, 0, 0), b=eu.Vec3(0, 1, 0))
close([s.x, s.y, s.z, d.x, d.y, d.z, k.x, k.y, k.z], [5, 7, 9, 3, 3, 3, 2, 4, 6], 0)
close([eu.dot(a=a, b=b), n.z, eu.norm(a=eu.Vec3(3, 4, 0))], [32.0, 1.0, 5.0], 0)
ok(repr(eu.Vec3(1e-9, 2.5, -3)) == "Vec3(1e-09, 2.5, -3.0)", "vectors print with full digits")

# argument names and their order, as Python shows them; they have to match the C++ headers
names = {
    "kT_over_q": ["T"], "surface_power_W": ["area_m2", "G_W_m2", "eta", "f"],
    "photon_energy_eV": ["lambda_nm"], "wavelength_nm": ["E_eV"], "photon_flux_per_nm": ["P_W_m2_nm", "lambda_nm"],
    "photon_current_A_m2": ["photons_m2_s"], "load_g173": ["path", "column"], "total_power_W_m2": ["sp"],
    "total_photon_flux": ["sp"], "check_spectrum": ["sp"], "integrate_to_cutoff": ["sp", "lam_g_nm", "photons"], "photon_flux_above_gap": ["sp", "Eg_eV"], "power_split": ["sp", "Eg_eV"], "normalize": ["s"], "one_minus_cos": ["x"], "trapz": ["x", "y"], "cumulative_trapz": ["x", "y"],
    "simpson": ["f", "a", "b", "N"], "interp": ["x", "xs", "ys"], "bisect": ["f", "a", "b", "tol"], "lambert_w": ["z"],
    "golden_max": ["f", "a", "b", "tol"], "amdahl_speedup": ["p", "N"], "thomas": ["a", "b", "c", "d"],
    "newton_system": ["F", "J", "x0", "tol"], "sturm_count": ["diag", "off", "x"], "lowest_eigenvalues": ["diag", "off", "k"],
    "check_step_inputs": ["t", "y", "h"], "euler_step": ["f", "t", "y", "h"], "rk4_step": ["f", "t", "y", "h"],
    "implicit_diffusion_step": ["c", "D", "h", "dt", "c_left", "c_right"], "mc_pi": ["N", "seed"],
    "levenberg_marquardt": ["model", "x", "y", "theta0"], "dot": ["a", "b"], "cross": ["a", "b"], "norm": ["a"],
}
for fn, want in names.items():
    first_line = getattr(eu, fn).__doc__.splitlines()[0]
    got = re.findall(r"(?:^|, )(\w+): ", first_line[first_line.index("(") + 1:first_line.rindex(")")])
    ok(got == want, f"{fn} takes {got}, the header says {want}")

# every function's notes (what editors show on hover) have Parameters and Returns,
# and every example in them gives what it says
for fn in names:
    doc = getattr(eu, fn).__doc__
    ok("Parameters" in doc and "Returns" in doc and ">>>" in doc, f"{fn} is missing Parameters, Returns or an example in its notes")
os.chdir(ROOT)  # the examples load data/g173.csv
runner = doctest.DocTestRunner(optionflags=doctest.NORMALIZE_WHITESPACE)
for test in doctest.DocTestFinder(exclude_empty=True).find(eu, "eustass", globs={"eu": eu, "sp": eu.load_g173(DATA)}):
    runner.run(test)
ok(runner.failures == 0, f"{runner.failures} examples in the notes give the wrong answer (see above)")

print(f"Python module: {checks} checks passed")
