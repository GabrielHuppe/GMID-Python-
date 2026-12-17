"""Run Window 1 transistor characterization directly from Python.

This module uses gmid_engine for PDK discovery, ngspice simulation, and LUT
generation. It does not import or require Streamlit.
"""
import math
import os
import re
import sys
from typing import Callable, Optional, Sequence

if __package__:
    from .. import gmid_engine as eng
else:
    import gmid_python.gmid_engine as eng


ProgressCallback = Callable[[int, int, str], None]


def _find_pdk(pdk_path: Optional[str]) -> str:
    pdk = eng.resolve_pdk(pdk_path) if pdk_path else eng.autodetect_pdk()
    if not pdk:
        raise FileNotFoundError(
            "Sky130 PDK not found. Set pdk_path to the sky130A folder or a parent folder."
        )
    return pdk


def list_devices(pdk_path: Optional[str] = None) -> list:
    """Return transistor model names available in the selected or detected PDK."""
    return eng.scan_devices(_find_pdk(pdk_path))


def list_lookup_tables(output_dir: str = "~/sky130_work/gmid_lut") -> list:
    """List LUT files already generated in output_dir."""
    return eng.list_luts(output_dir)


def read_lookup_table(path: str, derive_quantities: bool = False):
    """Read a generated LUT as a pandas DataFrame.

    Set derive_quantities=True to add the derived columns used by the design
    window, such as gm/Id, intrinsic gain, and current per width.
    """
    data = eng.read_lut(path)
    return eng.derive(data) if derive_quantities else data


def _numeric_values(values: Sequence[float], name: str) -> list:
    try:
        parsed = [float(value) for value in values]
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must contain numeric values") from exc
    if not parsed or not all(math.isfinite(value) for value in parsed):
        raise ValueError(f"{name} must contain finite values")
    return parsed


def _voltage_sweep(values: Sequence[float], name: str) -> tuple:
    parsed = _numeric_values(values, name)
    if len(parsed) != 3:
        raise ValueError(f"{name} must contain (start, stop, step)")
    start, stop, step = parsed
    if start >= stop or step <= 0:
        raise ValueError(f"{name} requires stop > start and step > 0")
    return start, stop, step


def _print_progress(done: int, total: int, message: str) -> None:
    print(f"[{done}/{total}] {message}")


def simulate_transistor(
    *,
    device: str = "nfet_01v8",
    output_dir: str = "~/sky130_work/gmid_lut",
    pdk_path: Optional[str] = None,
    ngspice_path: Optional[str] = None,
    corner: str = "tt",
    temperature_c: float = 27.0,
    width_um: float = 1.0,
    lengths_um: Optional[Sequence[float]] = None,
    vgs_sweep: Optional[Sequence[float]] = None,
    vds_sweep: Optional[Sequence[float]] = None,
    vbs_values: Optional[Sequence[float]] = None,
    jobs: int = 0,
    timeout_s: int = 900,
    keep_run_files: bool = True,
    inner_name: str = "",
    progress_callback: Optional[ProgressCallback] = None,
) -> dict:
    """Simulate a MOS device and write its gm/Id lookup table.

    Voltage arguments use the app's n-type convention, including for PMOS:
    VGS and VDS are positive magnitudes, and negative VBS is reverse body bias.
    Pass voltage sweeps as (start, stop, step). Defaults follow Window 1.

    Returns the result dictionary from gmid_engine.simulate, including the
    generated LUT path, row count, elapsed time, and any failed sweep points.
    """
    if not re.fullmatch(r"[np]fet_\w+", device):
        raise ValueError("device must look like 'nfet_01v8' or 'pfet_01v8'")
    if corner not in {"tt", "ss", "ff", "sf", "fs"}:
        raise ValueError("corner must be one of: tt, ss, ff, sf, fs")

    pdk = _find_pdk(pdk_path)
    if ngspice_path:
        expanded_ngspice = os.path.expanduser(ngspice_path)
        if not os.path.isfile(expanded_ngspice):
            raise FileNotFoundError(f"ngspice executable not found: {expanded_ngspice}")
        ngspice = eng.find_ngspice(expanded_ngspice)
    else:
        ngspice = eng.find_ngspice()
    if not ngspice:
        raise FileNotFoundError(
            "ngspice was not found. Install it or pass its executable path as ngspice_path."
        )

    vmax = eng.default_vmax(device)
    step = eng.default_step(vmax)
    lengths = _numeric_values(
        lengths_um if lengths_um is not None else eng.default_lengths(vmax), "lengths_um"
    )
    if any(length <= 0 for length in lengths):
        raise ValueError("all channel lengths must be greater than zero")

    vgs = _voltage_sweep(vgs_sweep if vgs_sweep is not None else (0.0, vmax, step), "vgs_sweep")
    vds = _voltage_sweep(vds_sweep if vds_sweep is not None else (0.0, vmax, step), "vds_sweep")
    vbs = _numeric_values(
        vbs_values if vbs_values is not None else (0.0, -vmax / 6, -vmax / 3, -vmax / 2),
        "vbs_values",
    )
    if any(value > 0.5 for value in vbs):
        raise ValueError("VBS values above +0.5 V can forward-bias the junction")

    try:
        temperature_c = float(temperature_c)
        width_um = float(width_um)
    except (TypeError, ValueError) as exc:
        raise ValueError("temperature_c and width_um must be numeric") from exc
    if not math.isfinite(temperature_c) or not math.isfinite(width_um):
        raise ValueError("temperature_c and width_um must be finite")
    if width_um < 0.1:
        raise ValueError("width_um must be at least 0.1 um")
    if not isinstance(jobs, int) or jobs < 0:
        raise ValueError("jobs must be a non-negative integer (0 selects automatically)")
    if not isinstance(timeout_s, int) or timeout_s < 30:
        raise ValueError("timeout_s must be an integer of at least 30")

    config = eng.SimConfig(
        pdk=pdk,
        ngspice=ngspice,
        device=device,
        out_dir=os.path.expanduser(output_dir),
        corner=corner,
        temp=temperature_c,
        w=width_um,
        l_list=lengths,
        vgs=vgs,
        vds=vds,
        vbs_list=vbs,
        jobs=jobs,
        timeout_s=timeout_s,
        keep_files=keep_run_files,
        inner_name=inner_name.strip(),
    )
    return eng.simulate(config, progress=progress_callback or _print_progress)


def main() -> int:
    """Run a default Window 1 sweep; edit these settings for your setup."""
    result = simulate_transistor(
        # Set pdk_path explicitly if the PDK is not in an autodetected location.
        pdk_path=None,
        device="nfet_01v8",
        output_dir="~/sky130_work/gmid_lut",
        corner="tt",
    )
    print(f"\nWrote {result['rows']:,} rows to {result['path']}")
    print(f"Elapsed time: {result['seconds']:.1f} s")
    if result["errors"]:
        print("Some sweep points failed:")
        for error in result["errors"]:
            print(f"  - {error}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
