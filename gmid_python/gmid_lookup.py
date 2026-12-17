"""Load simulated gm/Id lookup tables for use from Python design scripts."""
import os

if __package__:
    from .. import gmid_engine as eng
else:
    import gmid_python.gmid_engine as eng


DEFAULT_RESULTS_DIR = "~/sky130_work/gmid_lut"


def list_luts(results_dir=DEFAULT_RESULTS_DIR):
    """Return metadata for the LUT files found in results_dir."""
    return eng.list_luts(results_dir)


def load_lut(lut_path, *, results_dir=DEFAULT_RESULTS_DIR, alias=None):
    """Load a LUT file and return a GMIDLookup object.

    lut_path may be an absolute path, a path relative to the current directory,
    or a filename inside results_dir.
    """
    path = os.path.expanduser(os.fspath(lut_path))
    if not os.path.isfile(path) and not os.path.isabs(path):
        candidate = os.path.join(os.path.expanduser(results_dir), path)
        if os.path.isfile(candidate):
            path = candidate
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Lookup table file not found: {path}")

    path = os.path.abspath(path)
    data = eng.derive(eng.read_lut(path))
    metadata = eng.parse_meta(path)
    name = alias or metadata["device"]
    if not name or name == "?":
        name = os.path.basename(path)
    return eng.GMIDLookup(data, name=name, source=path)


def load_model(
    device,
    corner="tt",
    *,
    results_dir=DEFAULT_RESULTS_DIR,
    alias=None,
):
    """Load the unique LUT for device and corner from results_dir.

    Raises FileNotFoundError if there is no match and ValueError if multiple
    files match. Use load_lut with an exact filename to resolve ambiguity.
    """
    matches = [
        item
        for item in list_luts(results_dir)
        if item["device"] == device and item["corner"] == corner
    ]
    if not matches:
        raise FileNotFoundError(
            f"No LUT found for device={device!r}, corner={corner!r} "
            f"in {os.path.expanduser(results_dir)!r}"
        )
    if len(matches) > 1:
        files = ", ".join(item["file"] for item in matches)
        raise ValueError(
            f"Multiple LUTs found for device={device!r}, corner={corner!r}: {files}. "
            "Use load_lut() with the exact file."
        )
    return load_lut(matches[0]["path"], results_dir=results_dir, alias=alias)
