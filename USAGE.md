# Usage Guide

## 1. Generate LUTs

The standalone tool exposes the PDK/ngspice LUT-generation workflow. Run a
short Python script from the repository root:

```python
from gmid_python.gmid_standalone import simulate_transistor

result = simulate_transistor(
    device="nfet_01v8",
    corner="tt",
    pdk_path="/path/to/sky130A",
    ngspice_path="/path/to/ngspice",
    output_dir="~/sky130_work/gmid_lut",
    lengths_um=[0.15, 0.25, 0.5, 1.0, 2.0],
)
print(result["path"])
```

If PDK and ngspice are on the automatically detected paths, `pdk_path` and
`ngspice_path` may be omitted. Replace `nfet_01v8` with `pfet_01v8` to
generate the PMOS table. Generating LUTs may take time because each
device/length/bias/voltage point is simulated.

## 2. Discover LUTs

```python
from gmid_python.gmid_lookup import list_luts

for lut in list_luts("~/sky130_work/gmid_lut"):
    print(lut)
```

Each entry includes `file`, `device`, `corner`, `temp`, `w`, and `path`.

## 3. Load an exact device/corner

```python
from gmid_python.gmid_lookup import load_model

n = load_model(
    "nfet_01v8",
    corner="tt",
    results_dir="~/sky130_work/gmid_lut",
    alias="n",
)
p = load_model(
    "pfet_01v8",
    corner="tt",
    results_dir="~/sky130_work/gmid_lut",
    alias="p",
)
```

`load_model()` raises `FileNotFoundError` if no matching table is found and
`ValueError` if more than one table matches the device/corner (for example,
tables generated at different temperatures). Load a specific file when that
ambiguity exists:

```python
from gmid_python.gmid_lookup import load_lut

n = load_lut(
    "lut_nfet_01v8_tt.txt",
    results_dir="~/sky130_work/gmid_lut",
    alias="n",
)
```

## 4. Inspect available operating points

```python
print(n.lengths)
print(n.vdss)
print(n.vbss)
print(n.default_vds)
print(n.default_vbs)
```

The `L` argument must be present in `lengths`. Bias values are matched to
the nearest swept value; supplied values are not interpolated between LUT
bias grids.

## 5. Complete lookup syntax

```python
# model.lookup(parameter, *, GM_ID, L, VDS=None, VBS=None)

n = load_model("nfet_01v8", "tt", results_dir="~/sky130_work/gmid_lut")
p = load_model("pfet_01v8", "tt", results_dir="~/sky130_work/gmid_lut")

gm_id_n = 12.0
length_n = 1.2
gm_id_p = 15.0
length_p = 1.0

# Omit both optional biases: use nearest default VDS and VBS.
gain_n = n.lookup("GM_GDS", GM_ID=gm_id_n, L=length_n)

# Supply VDS only.
gain_n_vds = n.lookup("GM_GDS", GM_ID=gm_id_n, L=length_n, VDS=0.9)

# Supply VBS only.
gain_p_vbs = p.lookup("GM_GDS", GM_ID=gm_id_p, L=length_p, VBS=-0.6)

# Supply both.
gain_p_bias = p.lookup(
    "GM_GDS", GM_ID=gm_id_p, L=length_p, VDS=0.9, VBS=-0.6
)

# Parameter names are case-insensitive.
gain_n_lowercase = n.lookup("gm_gds", GM_ID=gm_id_n, L=length_n)

quantity_names = (
    "GM_GDS",
    "ID_W",
    "CGS_W",
    "CGD_W",
    "CDD_W",
    "CGG_W",
    "FT",
    "VGS",
    "VTH",
    "VDSAT",
)

nmos_values = {
    quantity: n.lookup(quantity, GM_ID=gm_id_n, L=length_n)
    for quantity in quantity_names
}

print(nmos_values)
print("Selected operating point:", n.last_operating_point)
print("LUT source:", n.source)
```

## 6. Lookup quantities and units

| Name | Meaning | Units |
|---|---|---|
| `GM_GDS` | gm/gds intrinsic gain | dimensionless |
| `ID_W` | drain current per unit width | A/um |
| `CGS_W` | gate-source capacitance per unit width | F/um |
| `CGD_W` | gate-drain capacitance per unit width | F/um |
| `CDD_W` | drain capacitance per unit width | F/um |
| `CGG_W` | gate capacitance per unit width | F/um |
| `FT` | transit frequency | Hz |
| `VGS` | gate-source voltage magnitude | V |
| `VTH` | threshold voltage magnitude | V |
| `VDSAT` | saturation voltage magnitude | V |

Availability depends on what was captured by the LUT generation engine.
Unknown names and unavailable quantities raise errors.

## 7. Sizing a transistor

Given target gm and gm/Id:

```text
ID = gm / (gm/Id)
W = ID / (ID/W)
```

Example:

```python
p = load_model("pfet_01v8", "tt", results_dir="~/sky130_work/gmid_lut")

gm_required = 125.66e-6
gm_id = 15.0
length_um = 1.0
vbs = -0.6

drain_current = gm_required / gm_id
current_per_width = p.lookup(
    "ID_W",
    GM_ID=gm_id,
    L=length_um,
    VBS=vbs,
)
width_um = drain_current / current_per_width
print(drain_current, width_um)

cgs = width_um * p.lookup(
    "CGS_W", GM_ID=gm_id, L=length_um, VBS=vbs
)
print(cgs)
```

Capacities are per micrometre of width, so capacitance = `W * lookup(...)`.

## 8. Errors and verification

Common failures include:

- requesting a channel length not present in `model.lengths`;
- requesting gm/Id outside the available range for that length/bias;
- loading more than one LUT for the same device/corner;
- asking for a quantity not captured in the selected LUT;
- running a project-root script from a location where `gmid_python` is not on
  Python's import path.

The lookup API does not extrapolate unsimulated lengths or gm/Id values.
Verify LUT operating points, body bias, corners, and calculated circuits with
ngspice before fabrication or publication.
