# Sky130 gm/Id Python Tools

Python tools for characterizing Sky130 MOS devices, generating gm/Id lookup
tables (LUTs), and using those LUTs in analog circuit design scripts.

The repository supports two workflows:

1. **Generate LUTs** with ngspice and the Sky130 PDK.
2. **Load existing LUTs** and query transistor quantities for sizing.

The generated LUT format is text-based and is not included in this repository
because it is machine-, PDK-, corner-, and simulation-output-dependent.

## Repository layout

```text
gmid_python/
  __init__.py
  gmid_engine.py
  gmid_lookup.py
  gmid_standalone.py
examples/
  ota_v3.py
  ota_v4.py
README.md
USAGE.md
EXAMPLES.md
requirements.txt
pyproject.toml
```

## Installation

From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -m pip install -e .
```

For LUT loading and lookup, NumPy and pandas are required. Generating LUTs
also requires ngspice, a Sky130 PDK installation, and write access to the
selected output directory.

## Quick start

List generated tables and load the standard tt NMOS LUT:

```python
from gmid_python.gmid_lookup import list_luts, load_model

results_dir = "~/sky130_work/gmid_lut"
for lut in list_luts(results_dir):
    print(lut["file"], lut["device"], lut["corner"], lut["temp"])

n = load_model(
    "nfet_01v8",
    corner="tt",
    results_dir=results_dir,
    alias="n",
)

gain = n.lookup("GM_GDS", GM_ID=12, L=1.2)
id_per_width = n.lookup("ID_W", GM_ID=12, L=1.2)
print("gain:", gain)
print("ID/W:", id_per_width, "A/um")
```

Use `L` values that exist in the selected LUT. The standard tables in the OTA
examples have different available lengths; inspect `n.lengths` and `p.lengths`.

## Documentation

- [USAGE.md](USAGE.md): LUT generation, loading, lookup syntax, units, and
  sizing equations.
- [EXAMPLES.md](EXAMPLES.md): OTA v3/v4 examples and expected invocation.

## Notes

- LUT voltages use the engine's n-type convention.
- For PMOS, swept voltage signs are flipped internally and `VBS < 0` is
  reverse body bias.
- LUT lookup values are matched/interpolated according to the gm/Id curve;
  lengths and bias points not present in the LUT can raise an error.
- Results should be verified by circuit simulation, especially corner,
  operating-point, and body-bias effects.
