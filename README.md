<div align="center">

# EUSTASS

**Engineered Ultra-flexible Sustainable Technology for Adaptive Solar Surfaces**

A C++20 library, usable from Python too, for designing flexible solar materials: from how much sunlight reaches a surface, to how a cell turns it into power, to how the material bends and ages.

[Install](#install-the-tools) · [Build](#build) · [Tests](#run-the-tests) · [C++](#use-it-in-your-own-c-program) · [Python](#use-it-from-python) · [VS Code](#use-it-in-vs-code) · [Functions](#function-reference) · [License](#license)

[![build](https://github.com/lhosk/EUSTASS/actions/workflows/build.yml/badge.svg)](https://github.com/lhosk/EUSTASS/actions/workflows/build.yml)

</div>

<br>

## What's in it

| Header | What it does |
|---|---|
| `eustass/constants.hpp` | The physical constants every calculation uses, in SI units from CODATA 2022 |
| `eustass/power.hpp` | Electrical power from any surface, based on its size, the sunlight on it, how efficient its cells are, and how much of the time it faces the sun |
| `eustass/spectrum.hpp` | Converting between a photon's wavelength and its energy, counting photons and the current they can make, loading the standard solar spectrum (ASTM G173) to total up its power and photons, and finding how much a band gap absorbs and where the rest of the power goes |
| `eustass/numerics.hpp` | Numerical building blocks: areas under tables and functions, values between table rows, roots and peaks of functions, the Lambert W function, trig that keeps its precision at tiny angles, and how much faster code runs on more threads |
| `eustass/linalg.hpp` | Linear algebra: fast solves for tridiagonal systems, Newton's method for several nonlinear equations at once, and the lowest eigenvalues of symmetric tridiagonal matrices |
| `eustass/ode.hpp` | Stepping equations forward in time: Euler and Runge-Kutta steps, plus implicit diffusion steps that stay stable at any step size |
| `eustass/stats.hpp` | Monte Carlo sampling and fitting a model's parameters to data (least squares) |
| `eustass/vec3.hpp` | A small 3D vector with dot products, cross products and lengths, for directions and surface geometry |

Headers are in `include/eustass/`, and each one's code is in the `.cpp` of the same name in `src/`.

<br>

## Install the tools

You need a C++20 compiler, CMake 3.20 or newer, and Git. Python 3 is only needed for the Python module (see [Use it from Python](#use-it-from-python)).

### Windows


Use the compiler and CMake from MSYS2's UCRT64 for everything. Mixing them with another MinGW, Visual Studio's compiler, or a separate CMake install can break the build.

1. Install [Git for Windows](https://git-scm.com/download/win). It comes with Git Bash, a terminal where every command in this README works.
2. Install [MSYS2](https://www.msys2.org/). In the MSYS2 terminal it opens at the end, run:
   ```
   pacman -S --needed base-devel mingw-w64-ucrt-x86_64-toolchain mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja
   ```
3. Add `C:\msys64\ucrt64\bin` to your PATH: search Windows for "Edit environment variables for your account", edit `Path`, and add the folder.
4. For the Python module, install Python from [python.org](https://www.python.org/downloads/) and tick "Add python.exe to PATH". Use this Python, not the one that comes with MSYS2: the build is set up for the python.org one. That's why the Windows commands below start Python with `py`, which always runs the python.org one.
5. Open a new Git Bash and check:
   ```bash
   which g++ cmake        # both should be in /c/msys64/ucrt64/bin
   g++ --version
   cmake --version
   ```
   If `which` shows a different folder, another install comes first on your PATH. Uninstall it, or put `C:\msys64\ucrt64\bin` ahead of it.

### macOS

```bash
xcode-select --install      # Apple's compiler
brew install cmake          # needs Homebrew, from brew.sh
```
For the Python module, install Python 3 from [python.org](https://www.python.org/downloads/) or with `brew install python`.

### Linux (Ubuntu or Debian)

```bash
sudo apt update
sudo apt install build-essential cmake git python3-dev python3-venv
```
On Fedora: `sudo dnf install gcc-c++ cmake git python3-devel`.

If `cmake --version` says something older than 3.20 (Ubuntu 20.04 ships 3.16, for example), get a newer CMake from Kitware, the company that makes it: their [APT repository](https://apt.kitware.com/) for Ubuntu, or the official downloads at [cmake.org/download](https://cmake.org/download/).

<br>

## Build

In a terminal, in the folder where you want EUSTASS:

```bash
git clone https://github.com/lhosk/EUSTASS.git
cd EUSTASS
cmake -S . -B build          # Windows: cmake -S . -B build -G Ninja
cmake --build build
```

The first command sets up the build. It looks for Eigen 3.4, the linear algebra library EUSTASS uses, and if it isn't on your computer, CMake downloads it automatically, so the first run needs internet. There's nothing to install by hand. The second command compiles everything. After you change the code, it's the only one you need to run again.

### What the build makes

| Where | What |
|---|---|
| `build/libeustass.a` | The compiled library. Same name on Windows, macOS and Linux with the compilers above |
| `include/eustass/` | The headers. They stay where they are; nothing gets copied |
| `build/python/` | The Python module, if you build it (see [Use it from Python](#use-it-from-python)) |
| `build/eustass_tests` | The tests, if you build them (see [Run the tests](#run-the-tests)) |

The Python module's file name includes your Python version and system. For Python 3.13 it's `eustass.cp313-win_amd64.pyd` on Windows, `eustass.cpython-313-darwin.so` on macOS, and `eustass.cpython-313-x86_64-linux-gnu.so` on Linux.

### Run the tests

The tests check every function: the right answers, and an error for each kind of bad input. The first run needs internet, since CMake downloads doctest, the small library the tests use.

```bash
cmake -S . -B build -DEUSTASS_TESTS=ON       # Windows: add -G Ninja
cmake --build build
./build/eustass_tests
```

It ends with `Status: SUCCESS!` when everything passes. To test the Python module too, build it (see [Use it from Python](#use-it-from-python)), then run `python tests/test_python.py` from the `EUSTASS` folder. GitHub runs all of this on Windows, macOS and Linux after every push.

<br>

## Use it in your own C++ program

You never have to copy the library or the headers anywhere. Pick one of the three ways below. They all build this small program:

**`my_project/main.cpp`**

```cpp
#include <cstdio>
#include "eustass/power.hpp"
#include "eustass/spectrum.hpp"

int main() {
    // 10 m^2 of cells in full sun, 20% efficient, facing the sun 45.5% of the time
    std::printf("%.0f W\n", eustass::surface_power_W(10.0, 1000.0, 0.20, 0.455));
    // the energy of one green photon
    std::printf("%.4f eV\n", eustass::photon_energy_eV(550.0));
}
```

It prints `910 W` and `2.2543 eV`.

### Way 1: with CMake, from a copy next to your project

1. Put the `EUSTASS` folder next to your project:

   ```text
   my_project/
   ├── CMakeLists.txt
   └── main.cpp
   EUSTASS/
   ```

2. Make **`my_project/CMakeLists.txt`**:

   ```cmake
   cmake_minimum_required(VERSION 3.20)
   project(my_project LANGUAGES CXX)
   set(CMAKE_CXX_STANDARD 20)

   add_subdirectory(../EUSTASS eustass)
   add_executable(my_project main.cpp)
   target_link_libraries(my_project PRIVATE eustass)
   ```

3. In a terminal in the `my_project` folder, build and run it:

   ```bash
   cmake -S . -B build          # Windows: add -G Ninja
   cmake --build build
   ./build/my_project
   ```

   CMake builds EUSTASS along with your program and sets up the include paths and Eigen for you.

### Way 2: with CMake, straight from GitHub

1. Make the same **`my_project/CMakeLists.txt`** as in Way 1, but replace the `add_subdirectory` line with:

   ```cmake
   include(FetchContent)
   FetchContent_Declare(eustass
     GIT_REPOSITORY https://github.com/lhosk/EUSTASS.git
     GIT_TAG main)
   FetchContent_MakeAvailable(eustass)
   ```

2. Build and run it the same way as in Way 1. CMake downloads EUSTASS the first time you run `cmake -S . -B build`, so you don't need a copy.

### Way 3: without CMake

1. Build EUSTASS first (see [Build](#build)).

2. Point your compiler at the headers and the library:

   ```bash
   g++ -std=c++20 main.cpp -I path/to/EUSTASS/include path/to/EUSTASS/build/libeustass.a -o my_project
   ```

   If your code includes `linalg.hpp`, also add Eigen's headers with `-I`. When CMake downloaded Eigen for you, they're in `EUSTASS/build/_deps/eigen-src`.

<br>

## Use it from Python

Every function works from Python as `import eustass`, with the same names and arguments as in C++.

Python is only needed for this module, both to build it and to use it. The C++ library doesn't need Python at all. The module is compiled for one Python version (3.13, say), so build it with the same Python you'll run it with.

1. In a terminal in the `EUSTASS` folder, make a virtual environment and build the module in it:

   ```bash
   python3 -m venv .venv                  # Windows: py -m venv .venv
   source .venv/bin/activate              # Windows Git Bash: source .venv/Scripts/activate
                                          # Windows PowerShell: .venv\Scripts\Activate.ps1
   pip install numpy
   cmake -S . -B build -DEUSTASS_PYTHON=ON        # Windows: add -G Ninja
   cmake --build build
   ```

   That puts the module in `build/python/` (a `.pyd` file on Windows, `.so` on macOS and Linux).

2. In Python, point at that folder and import it:

   ```python
   import sys
   sys.path.insert(0, "build/python")
   import eustass as eu

   print(eu.photon_energy_eV(550.0))                       # 2.2542...
   print(eu.surface_power_W(10.0, 1000.0, 0.20, 0.455))    # 910.0
   ```

   Arrays come back as numpy arrays. Bad input raises `ValueError` (and `newton_system` raises `RuntimeError` when it can't converge). A few functions work a little differently in Python:
   - `mc_pi(N, seed=42)` takes a seed instead of a random generator.
   - `implicit_diffusion_step` gives back the new `c` instead of changing your list.
   - `photon_flux_per_nm` also takes whole numpy arrays.

3. Optional: to see each function's notes (inputs, units, an example) when you hover it in VS Code, write a hints file next to the module. Run this again after each rebuild:

   ```bash
   pip install pybind11-stubgen
   PYTHONPATH=build/python python -m pybind11_stubgen eustass -o build/python --numpy-array-remove-parameters --ignore-unresolved-names "m|n"
   ```

<br>

## Use it in VS Code

1. Install the **C/C++** and **CMake Tools** extensions (both by Microsoft), plus **Python** if you'll use the Python module.
2. **File → Open Folder** and pick the `EUSTASS` folder.
3. CMake Tools asks for a **kit**: pick your compiler. On Windows that's the GCC in `C:\msys64\ucrt64\bin`; on Linux, GCC; on macOS, Clang. To change it later: **Ctrl+Shift+P → CMake: Select a Kit** (Cmd+Shift+P on macOS).
4. Build with **F7** or the **Build** button in the bottom bar.
5. For the Python module, make the `.venv` from the section above, then create `.vscode/settings.json`:
   ```json
   {
     "cmake.configureSettings": {
       "EUSTASS_PYTHON": "ON",
       "Python_EXECUTABLE": "${workspaceFolder}/.venv/Scripts/python.exe"
     },
     "python.analysis.extraPaths": ["${workspaceFolder}/build/python"]
   }
   ```
   On macOS and Linux the Python path is `${workspaceFolder}/.venv/bin/python`. The first part builds the module with your `.venv`'s Python. The second lets VS Code find `import eustass`, and its hover notes if you made the hints file.
6. **Ctrl+Shift+P → Python: Select Interpreter** and pick `.venv`.

<br>

## How the code is written

- **SI units inside.** Any other unit is written into the name: `lambda_nm`, `E_eV`, `G_W_m2`.
- **Bad input throws** `std::invalid_argument` with a message naming the problem. NaN and infinity count as bad input, including from a function you pass in. The one other error is `std::runtime_error`, when `newton_system` can't solve its system. A result too big for a double, from inputs like 1e300, comes back as infinity. The vector functions (`dot`, `cross`, `norm`) don't check their inputs so they stay fast: NaN in gives NaN out.
- **No hidden state.** Plain functions, no globals, same input gives the same answer.
- **Every function points to its equation** in the comment above it.

<br>

## Function reference

Click a header to see its functions.

<details>
<summary><b>constants.hpp</b>: Physical constants and the thermal voltage.</summary>

`#include "eustass/constants.hpp"` (everything is in the header, there's no `.cpp`)

| In code | Value | Unit | Meaning |
|---|---|---|---|
| `h` | 6.62607015e-34 | J s | Planck constant |
| `c` | 299792458 | m/s | speed of light |
| `q` | 1.602176634e-19 | C | electron charge |
| `kB` | 1.380649e-23 | J/K | Boltzmann constant |
| `m0` | 9.1093837139e-31 | kg | electron mass |
| `eps0` | 8.8541878188e-12 | F/m | vacuum permittivity |
| `pi` | 3.14159... | none | pi |
| `hbar` | `h / (2 pi)` | J s | reduced Planck constant |
| `hc_eVnm` | about 1239.84 | eV nm | $hc$, so a photon's energy in eV is `hc_eVnm / lambda_nm` |
| `sigma_sb` | about 5.6704e-8 | W m⁻² K⁻⁴ | Stefan-Boltzmann constant |

<br>

The thermal voltage: the energy of heat at temperature T, as a voltage. About 25.85 mV at 300 K.

<h4><code>constexpr double kT_over_q(double T);</code></h4>

$$\Large V_T = \frac{k_B T}{q}$$

<br><br>

</details>

<details>
<summary><b>power.hpp</b>: Power from any surface.</summary>

`#include "eustass/power.hpp"` (code in `src/power.cpp`)

| Symbol | In code | Unit | Meaning |
|---|---|---|---|
| $P$ | `surface_power_W(...)` | W | electrical power out |
| $A$ | `area_m2` | m² | active area, the part covered by working cells |
| $G$ | `G_W_m2` | W/m² | sunlight hitting the surface |
| $\eta$ | `eta` | none | cell efficiency |
| $f$ | `f` | none | how much of the time and angle the surface faces the sun |

<br>

Electrical power from a surface.

<h4><code>double surface_power_W(double area_m2, double G_W_m2, double eta, double f);</code></h4>

$$\Large P = A\,G\,\eta\,f$$

<br><br>

</details>

<details>
<summary><b>spectrum.hpp</b>: Photons, photon counting and sunlight spectra.</summary>

`#include "eustass/spectrum.hpp"` (code in `src/spectrum.cpp`)

| Symbol | In code | Unit | Meaning |
|---|---|---|---|
| $\lambda$ | `lambda_nm` | nm | wavelength |
| $E$ | `E_eV` | eV | photon energy |
| $h$ | `h` | J s | Planck constant |
| $c$ | `c` | m/s | speed of light |
| $hc$ | `hc_eVnm` | eV nm | 1239.84 |
| $q$ | `q` | C | electron charge |
| $P_\lambda$ | `P_W_m2_nm`, `sp.P_W_m2_nm` | W m⁻² nm⁻¹ | sunlight power per nm of wavelength |
| $P_{in}$ | `total_power_W_m2(...)` | W/m² | all the sunlight power in a spectrum |
| $\Phi_\lambda$ | `photon_flux_per_nm(...)` | m⁻² s⁻¹ nm⁻¹ | photons per nm of wavelength |
| $\Phi_{total}$ | `total_photon_flux(...)` | m⁻² s⁻¹ | all the photons in a spectrum |
| $\Phi$ | `photons_m2_s` | m⁻² s⁻¹ | photons absorbed |
| $J$ | `photon_current_A_m2(...)` | A/m² | current density |
| $E_g$ | `Eg_eV` | eV | band gap |
| $\lambda_g$ | `lam_g_nm` | nm | cutoff wavelength, $hc/E_g$ |
| $\Phi_\text{above}$ | `photon_flux_above_gap(...)` | m⁻² s⁻¹ | photons with enough energy to be absorbed |
| $P_{abs}$ | `integrate_to_cutoff(..., false)` | W/m² | power absorbed, below the cutoff |
| $P_{through}, P_{heat}, P_{usable}$ | `through`, `heat`, `usable` | W/m² | the three parts of `GapSplit` |
| shares | `through_norm`, `heat_norm`, `usable_norm` | none | the three parts ÷ $P_{in}$, in `GapSplitNorm` |

<br>

A photon's energy from its wavelength.

<h4><code>double photon_energy_eV(double lambda_nm);</code></h4>

$$\Large E = \frac{hc}{\lambda}$$

<br><br>

A photon's wavelength from its energy.

<h4><code>double wavelength_nm(double E_eV);</code></h4>

$$\Large \lambda = \frac{hc}{E}$$

<br><br>

Photons per second per m² per nm, from the power per nm.

<h4><code>double photon_flux_per_nm(double P_W_m2_nm, double lambda_nm);</code></h4>

$$\Large \Phi_\lambda = \frac{P_\lambda\,\lambda}{hc}$$

<br><br>

The current if every photon gives one electron.

<h4><code>double photon_current_A_m2(double photons_m2_s);</code></h4>

$$\Large J = q\,\Phi$$

<br><br>

A sunlight table: wavelength in nm, and $P_\lambda$ in W m⁻² nm⁻¹ at each one.

<h4><code>struct Spectrum { std::vector&lt;double&gt; lam_nm; std::vector&lt;double&gt; P_W_m2_nm; };</code></h4>

<br><br>

Checks a spectrum is usable: both columns the same length, at least 2 rows, wavelengths positive and increasing with no repeats, and powers that aren't negative. It throws naming the problem. Every function that takes a `Spectrum` runs it first, and you can call it yourself on one you made.

<h4><code>void check_spectrum(const Spectrum&amp; sp);</code></h4>

<br><br>

Reads the ASTM G173 table (`lambda_nm,am0,global,direct`, 2002 rows, 280 to 4000 nm). Column 1 = AM0 (space), 2 = global (ground, default), 3 = direct. It reads files saved on Windows too, and a cell that isn't a number throws with the line it's on.

The table is in `data/g173.csv`, and `data/make_g173.py` remakes it from `pvlib.spectrum.get_reference_spectra()`: one header line, then one row per wavelength in that column order.

<h4><code>Spectrum load_g173(const std::string&amp; path, int column = 2);</code></h4>

<br><br>

All the power in a spectrum. 1000.37 W/m² for global, 1347.93 for AM0, 900.14 for direct.

<h4><code>double total_power_W_m2(const Spectrum&amp; sp);</code></h4>

$$\Large P_{in} = \int P_\lambda\,d\lambda$$

<br><br>

All the photons in a spectrum. About 4.3056e21 photons m⁻² s⁻¹ for global.

<h4><code>double total_photon_flux(const Spectrum&amp; sp);</code></h4>

$$\Large \Phi_{total} = \int \frac{P_\lambda\,\lambda}{hc}\,d\lambda$$

<br><br>

The power or photons in a spectrum from its start up to a cutoff wavelength `lam_g_nm`. `photons = false` adds up power (W/m²), `true` counts photons (m⁻² s⁻¹). A cutoff before the first row gives 0, one past the last row gives the whole spectrum. Up to 1000 nm in global sunlight: about 739.96 W/m² and 2.3756e21 photons m⁻² s⁻¹.

<h4><code>double integrate_to_cutoff(const Spectrum&amp; sp, double lam_g_nm, bool photons);</code></h4>

$$\Large P_{abs} = \int_0^{\lambda_g} P_\lambda\,d\lambda \qquad \Phi_\text{above} = \int_0^{\lambda_g} \frac{P_\lambda\,\lambda}{hc}\,d\lambda$$

<br><br>

Photons per second hitting each m² that have enough energy to be absorbed by a band gap of `Eg_eV`: everything shorter than the cutoff $\lambda_g = hc/E_g$. About 2.1865e21 photons m⁻² s⁻¹ for global sunlight and 1.34 eV.

<h4><code>double photon_flux_above_gap(const Spectrum&amp; sp, double Eg_eV);</code></h4>

$$\Large \Phi_\text{above} = \int_0^{\lambda_g} \frac{P_\lambda\,\lambda}{hc}\, d\lambda$$

<br><br>

Where the sunlight goes for one band gap. `GapSplit` is in W/m². `GapSplitNorm` is the same split as shares of $P_{in}$, adding up to 1. Every field starts at 0.

<h4><code>struct GapSplit { double Eg_eV; double lam_g_nm; double P_in; double through; double heat; double usable; };</code><br><code>struct GapSplitNorm { double Eg_eV; double lam_g_nm; double P_in; double through_norm; double heat_norm; double usable_norm; };</code></h4>

$$\Large P_{in} = P_{through} + P_{heat} + P_{usable}$$

<br><br>

Where the sunlight goes for one band gap: what passes through, what's lost as heat, and what the cell can use. About 299.18, 231.76 and 469.43 W/m² for global sunlight and 1.34 eV.

<h4><code>GapSplit power_split(const Spectrum&amp; sp, double Eg_eV);</code></h4>

$$\Large P_{abs} = \int_0^{\lambda_g} P_\lambda\,d\lambda \qquad P_{usable} = E_g\,\Phi_\text{above} \qquad P_{heat} = P_{abs} - P_{usable} \qquad P_{through} = P_{in} - P_{abs}$$

<br><br>

The same split as shares of the power coming in, adding up to 1. It throws if $P_{in}$ isn't positive, a part is negative, or the parts don't add up to $P_{in}$. About 0.2991, 0.2317 and 0.4693 for global sunlight and 1.34 eV.

<h4><code>GapSplitNorm normalize(const GapSplit&amp; s);</code></h4>

$$\Large \text{share} = \frac{P_{part}}{P_{in}} \qquad \frac{P_{through}}{P_{in}} + \frac{P_{heat}}{P_{in}} + \frac{P_{usable}}{P_{in}} = 1$$

<br><br>

</details>

<details>
<summary><b>numerics.hpp</b>: Integrals, table lookups, roots and peaks.</summary>

`#include "eustass/numerics.hpp"` (code in `src/numerics.cpp`)

| Symbol | In code | Unit | Meaning |
|---|---|---|---|
| $x_i, y_i$ | `x`, `y` / `xs`, `ys` | none | table points |
| $f$ | `f` | none | function |
| $a, b$ | `a`, `b` | none | start and end |
| $N$ | `N` | none | intervals (Simpson) or threads (Amdahl) |
| $h$ | `h` | none | interval width, $(b - a)/N$ |
| $W$ | `lambert_w(z)` | none | Lambert W |
| $\varphi$ | `phi` | none | 0.6180339887 |
| $p$ | `p` | none | parallel share of the work |
| $S$ | `amdahl_speedup(p, N)` | none | speedup |

<br>

1 - cos x without losing digits when x is tiny.

<h4><code>double one_minus_cos(double x);</code></h4>

$$\Large 1 - \cos x = 2\sin^2\frac{x}{2}$$

<br><br>

The area under a table of points. The spacing can be uneven.

<h4><code>double trapz(const std::vector&lt;double&gt;&amp; x, const std::vector&lt;double&gt;&amp; y);</code></h4>

$$\Large \int y\,dx \approx \sum_i (x_{i+1} - x_i)\,\frac{y_i + y_{i+1}}{2}$$

<br><br>

The running area up to every point, starting at 0.

One pass, then `interp` gives the area up to any $x$.

<h4><code>std::vector&lt;double&gt; cumulative_trapz(const std::vector&lt;double&gt;&amp; x, const std::vector&lt;double&gt;&amp; y);</code></h4>

$$\Large S_0 = 0, \qquad S_{i+1} = S_i + (x_{i+1} - x_i)\,\frac{y_i + y_{i+1}}{2}$$

<br><br>

The area under a function you pass in. Far more accurate than `trapz`; N must be even.

<h4><code>double simpson(const std::function&lt;double(double)&gt;&amp; f, double a, double b, int N);</code></h4>

$$\Large \int_a^b f\,dx \approx \frac{h}{3}\left[f_0 + 4f_1 + 2f_2 + 4f_3 + \dots + 4f_{N-1} + f_N\right]$$

<br><br>

The value between two table rows, on a straight line.

<h4><code>double interp(double x, const std::vector&lt;double&gt;&amp; xs, const std::vector&lt;double&gt;&amp; ys);</code></h4>

$$\Large y = y_i + (y_{i+1} - y_i)\,\frac{x - x_i}{x_{i+1} - x_i}$$

<br><br>

Where a function crosses zero, found by halving a bracket.

<h4><code>double bisect(const std::function&lt;double(double)&gt;&amp; f, double a, double b, double tol);</code></h4>

$$\Large m = \frac{a + b}{2}$$

<br><br>

The w that solves w e^w = z.

<h4><code>double lambert_w(double z);</code></h4>

$$\Large W e^{W} = z$$

<br><br>

The top of a one-peaked function, with no slopes needed.

<h4><code>double golden_max(const std::function&lt;double(double)&gt;&amp; f, double a, double b, double tol);</code></h4>

$$\Large c = b - \varphi(b - a), \qquad d = a + \varphi(b - a), \qquad \varphi = \frac{\sqrt{5} - 1}{2}$$

<br><br>

The most speedup N threads can give.

<h4><code>double amdahl_speedup(double p, int N);</code></h4>

$$\Large S = \frac{1}{(1 - p) + p/N}$$

<br><br>

</details>

<details>
<summary><b>linalg.hpp</b>: Solving systems of equations and finding eigenvalues.</summary>

`#include "eustass/linalg.hpp"` (code in `src/linalg.cpp`)

| Symbol | In code | Unit | Meaning |
|---|---|---|---|
| $a_i, b_i, c_i$ | `a`, `b`, `c` | none | below, on and above the diagonal |
| $d_i$ | `d` | none | right side |
| $\mathbf{F}$ | `F` | none | residual, zero at the answer |
| $J$ | `J` | none | Jacobian, all partial derivatives of $\mathbf{F}$ |
| $\mathbf{x}_0$ | `x0` | none | starting guess |
| $H$ | `diag`, `off` | none | symmetric tridiagonal matrix |
| $\alpha_i, \beta_i$ | `diag`, `off` | none | the diagonal and off-diagonal of $H$ |
| $k$ | `k` | none | how many eigenvalues |
| $x$ | `x` | none | value to count eigenvalues below |

<br>

Solves a tridiagonal system in one sweep down and one back.

<h4><code>std::vector&lt;double&gt; thomas(const std::vector&lt;double&gt;&amp; a, const std::vector&lt;double&gt;&amp; b, const std::vector&lt;double&gt;&amp; c, const std::vector&lt;double&gt;&amp; d);</code></h4>

$$\Large a_i x_{i-1} + b_i x_i + c_i x_{i+1} = d_i$$

<br><br>

Newton's method for several equations at once, with damping. It throws `std::runtime_error` if the Jacobian is singular or it hasn't converged after 100 steps.

<h4><code>Eigen::VectorXd newton_system(const std::function&lt;Eigen::VectorXd(const Eigen::VectorXd&amp;)&gt;&amp; F, const std::function&lt;Eigen::MatrixXd(const Eigen::VectorXd&amp;)&gt;&amp; J, Eigen::VectorXd x0, double tol);</code></h4>

$$\Large J\,\Delta\mathbf{x} = -\mathbf{F}(\mathbf{x}), \qquad \mathbf{x} \leftarrow \mathbf{x} + \Delta\mathbf{x}$$

<br><br>

How many eigenvalues of a symmetric tridiagonal matrix are below `x`. It runs down the rows of $H - xI$ and counts the negative $q$'s. An eigenvalue exactly at `x` can land either way.

<h4><code>int sturm_count(const std::vector&lt;double&gt;&amp; diag, const std::vector&lt;double&gt;&amp; off, double x);</code></h4>

$$\Large q_1 = \alpha_1 - x, \qquad q_i = (\alpha_i - x) - \frac{\beta_{i-1}^2}{q_{i-1}}, \qquad \text{count} = \#\{q_i < 0\}$$

<br><br>

The lowest k eigenvalues of a symmetric tridiagonal matrix. It bisects with `sturm_count` until each one is pinned down.

<h4><code>std::vector&lt;double&gt; lowest_eigenvalues(const std::vector&lt;double&gt;&amp; diag, const std::vector&lt;double&gt;&amp; off, int k);</code></h4>

$$\Large H\boldsymbol{\psi} = E\boldsymbol{\psi}$$

<br><br>

</details>

<details>
<summary><b>ode.hpp</b>: Stepping through time.</summary>

`#include "eustass/ode.hpp"` (code in `src/ode.cpp`)

| Symbol | In code | Unit | Meaning |
|---|---|---|---|
| $t$ | `t` | none | time |
| $y$ | `y` | none | value |
| $h$ | `h` | none | step size |
| $f(t, y)$ | `f` | none | slope $dy/dt$ |
| $c_i$ | `c` | none | concentration at node $i$ |
| $D$ | `D` | m²/s | diffusion coefficient |
| $h$ | `h` | m | node spacing (diffusion) |
| $\Delta t$ | `dt` | s | time step |

<br>

Checks the inputs of one time step and throws `std::invalid_argument` naming the problem: `t` and `y` must be finite, `h` positive and finite. `euler_step` and `rk4_step` call it first.

<h4><code>void check_step_inputs(double t, double y, double h);</code></h4>

<br><br>

One Euler step of dy/dt = f(t, y).

<h4><code>double euler_step(const std::function&lt;double(double, double)&gt;&amp; f, double t, double y, double h);</code></h4>

$$\Large y_{n+1} = y_n + h\,f(t_n, y_n)$$

<br><br>

One RK4 step: four slopes, far more accurate than Euler.

<h4><code>double rk4_step(const std::function&lt;double(double, double)&gt;&amp; f, double t, double y, double h);</code></h4>

$$\Large y_{n+1} = y_n + \frac{h}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right)$$

$$\Large k_1 = f(t_n, y_n), \quad k_2 = f\!\left(t_n + \tfrac{h}{2}, y_n + \tfrac{h}{2}k_1\right)$$

$$\Large k_3 = f\!\left(t_n + \tfrac{h}{2}, y_n + \tfrac{h}{2}k_2\right), \quad k_4 = f(t_n + h, y_n + h k_3)$$

<br><br>

One diffusion step that stays stable for any time step.

<h4><code>void implicit_diffusion_step(std::vector&lt;double&gt;&amp; c, double D, double h, double dt, double c_left, double c_right);</code></h4>

$$\Large \frac{c_i^{n+1} - c_i^n}{\Delta t} = D\,\frac{c_{i-1}^{n+1} - 2c_i^{n+1} + c_{i+1}^{n+1}}{h^2}$$

<br><br>

</details>

<details>
<summary><b>stats.hpp</b>: Random sampling and fitting models to data.</summary>

`#include "eustass/stats.hpp"` (code in `src/stats.cpp`)

| Symbol | In code | Unit | Meaning |
|---|---|---|---|
| $N$ | `N` | none | samples |
| $\theta$ | `theta` | none | parameters |
| $\mathbf{r}$ | `r` | none | residuals, data minus model |
| $J$ | `J` | none | Jacobian of the model |
| $\lambda$ | `lambda` | none | damping |

<br>

Estimates π with random darts, the basic Monte Carlo check.

<h4><code>double mc_pi(long long N, std::mt19937_64&amp; rng);</code></h4>

$$\Large \pi \approx 4\,\frac{\#\{x^2 + y^2 < 1\}}{N}$$

<br><br>

Fits a model's parameters to data (least squares).

<h4><code>using Model = std::function&lt;double(double, const std::vector&lt;double&gt;&amp;)&gt;;</code><br><code>std::vector&lt;double&gt; levenberg_marquardt(const Model&amp; model, const std::vector&lt;double&gt;&amp; x, const std::vector&lt;double&gt;&amp; y, std::vector&lt;double&gt; theta0);</code></h4>

$$\Large \left(J^T J + \lambda I\right)\Delta\theta = J^T\mathbf{r}, \qquad \mathbf{r} = \mathbf{y} - \text{model}(\mathbf{x}, \theta)$$

<br><br>

</details>

<details>
<summary><b>vec3.hpp</b>: A small 3D vector.</summary>

`#include "eustass/vec3.hpp"` (code in `src/vec3.cpp`)

| Symbol | In code | Unit | Meaning |
|---|---|---|---|
| $\mathbf{a}, \mathbf{b}$ | `Vec3 a`, `Vec3 b` | none | vectors, x east, y north, z up (each 0 unless you set it) |

<br>

Add, subtract and scale vectors, so `a + b`, `a - b` and `2.0 * a` work like normal vector math.

<h4><code>Vec3 operator+(const Vec3&amp; a, const Vec3&amp; b);</code><br><code>Vec3 operator-(const Vec3&amp; a, const Vec3&amp; b);</code><br><code>Vec3 operator*(double s, const Vec3&amp; a);</code></h4>

$$\Large \mathbf{a} \pm \mathbf{b} = \left(a_x \pm b_x,\ a_y \pm b_y,\ a_z \pm b_z\right), \qquad s\,\mathbf{a} = \left(s a_x,\ s a_y,\ s a_z\right)$$

<br><br>

The dot product of two vectors.

<h4><code>double dot(const Vec3&amp; a, const Vec3&amp; b);</code></h4>

$$\Large \mathbf{a} \cdot \mathbf{b} = a_x b_x + a_y b_y + a_z b_z$$

<br><br>

The cross product of two vectors.

<h4><code>Vec3 cross(const Vec3&amp; a, const Vec3&amp; b);</code></h4>

$$\Large \mathbf{a} \times \mathbf{b} = \left(a_y b_z - a_z b_y,\ a_z b_x - a_x b_z,\ a_x b_y - a_y b_x\right)$$

<br><br>

The length of a vector.

<h4><code>double norm(const Vec3&amp; a);</code></h4>

$$\Large |\mathbf{a}| = \sqrt{\mathbf{a} \cdot \mathbf{a}}$$

<br><br>

</details>

<br>

## License

Released under the [MIT License](LICENSE).

Made by Lucas Hoskin.