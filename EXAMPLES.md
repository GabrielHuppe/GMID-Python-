# Examples

## OTA v3

[ota_v3.py](examples/ota_v3.py) is a compact LUT lookup example. It loads the
standard NFET and PFET tt LUTs and looks up a gain and device width.

Run from the repository root:

```bash
python3 examples/ota_v3.py
```

The script adds the repository root to `sys.path`, so it can be run directly
without installing the package. It assumes `~/sky130_work/gmid_lut` contains
the referenced tables.

## OTA v4

[ota_v4.py](examples/ota_v4.py) demonstrates OTA sizing with LUT lookups:

- stage transconductances and currents;
- transistor widths;
- intrinsic gains;
- bias mirror dimensions;
- compensation values;
- headroom estimates;
- an ngspice-oriented netlist text block.

Run:

```bash
python3 examples/ota_v4.py
```

## Adjusting LUT location

Change `results_dir` in an example if tables are elsewhere:

```python
results_dir = "/absolute/path/to/gmid_lut"
```

For LUT loading, the path may also be `~`/home-relative.

## LUT length checks

The examples use lengths available in the tables they target. Inspect models
before changing `L`:

```python
print(n.lengths)
print(p.lengths)
```

An unsimulated length will raise a lookup error rather than be interpolated
by length. The OTA examples are demonstrations, not tapeout-ready designs;
verify their operating points and stability in ngspice.
