# Makes data/g173.csv: the ASTM G173-03 standard sunlight table
from pathlib import Path
import numpy as np
from pvlib.spectrum import get_reference_spectra

spec = get_reference_spectra()

out = Path(__file__).parent / "g173.csv"
with open(out, "w", newline="\n") as f:
    f.write("lambda_nm,am0,global,direct\n")
    for lam, row in spec.iterrows():
        f.write(f"{lam:.10g},{row['extraterrestrial']:.10g},{row['global']:.10g},{row['direct']:.10g}\n")

# check: area under the global column should be 1000.4 W/m^2, direct 900.1
lam = spec.index.to_numpy()
print(f"wrote {out.name}: {len(spec)} rows")
print(f"global total: {np.trapezoid(spec['global'], lam):.2f} W/m^2")
print(f"direct total: {np.trapezoid(spec['direct'], lam):.2f} W/m^2")