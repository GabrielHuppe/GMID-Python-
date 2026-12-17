"""
gmid_engine.py - simulation engine and gm/Id design maths (no Streamlit inside)
==============================================================================
Used by gmid_app.py.  Contains:
  * discovery of the PDK, ngspice and the transistor models
  * the ngspice 4-D sweep (L x Vbs x Vgs x Vds) and the lookup-table file
  * LUT loading, derived quantities and gm/Id sizing functions
Voltage sign convention: Vgs, Vds, Vbs are in "n-type convention" (positive Vgs/Vds
for an ON device, PMOS sign flipped internally; Vbs < 0 = reverse body bias).
"""
import glob
import math
import os
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

LIB_REL = os.path.join("libs.tech", "ngspice", "sky130.lib.spice")
CANDIDATES = ["id", "gm", "gds", "gmbs", "vth", "vdsat", "cgg", "cgd", "cgs", "cdd", "css"]
REQUIRED = ["id", "gm", "gds"]
GMID_MAX = 35.0
FALLBACK_DEVICES = ["nfet_01v8", "nfet_01v8_lvt", "pfet_01v8", "pfet_01v8_lvt", "pfet_01v8_hvt",
                    "nfet_03v3_nvt", "nfet_05v0_nvt", "nfet_g5v0d10v5", "pfet_g5v0d10v5"]


class EngineError(Exception):
    def __init__(self, msg, log_path=None):
        super().__init__(msg)
        self.log_path = log_path


# ------------------------------ discovery --------------------------------
def resolve_pdk(path):
    """Accepts the PDK root (sky130A), a sub-folder of it, or a parent folder."""
    if not path or not path.strip():
        return None
    p = os.path.abspath(os.path.expanduser(path.strip()))
    if not os.path.isdir(p):
        return None
    cur = p
    for _ in range(6):                                   # the folder itself or its parents
        if os.path.isfile(os.path.join(cur, LIB_REL)):
            return cur
        nxt = os.path.dirname(cur)
        if nxt == cur:
            break
        cur = nxt
    hits = []                                            # or a parent of the PDK (e.g. ~/pdk)
    for pat in ("sky130A", "sky130a", "*/sky130A", "*/*/sky130A", "sky130/versions/*/sky130A",
                "volare/sky130/versions/*/sky130A"):
        hits += [c for c in glob.glob(os.path.join(p, pat)) if os.path.isfile(os.path.join(c, LIB_REL))]
    return max(hits, key=os.path.getmtime) if hits else None


def autodetect_pdk():
    home = os.path.expanduser("~")
    cands = []
    if os.environ.get("PDK_ROOT"):
        cands.append(os.environ["PDK_ROOT"])
    cands += [home + "/pdk", home + "/.volare", home + "/sky130A", home]
    for c in cands:
        r = resolve_pdk(c)
        if r:
            return r
    return None


def find_ngspice(custom=""):
    if custom and os.path.isfile(os.path.expanduser(custom)):
        return os.path.expanduser(custom)
    p = shutil.which("ngspice")
    if p:
        return p
    for c in ("/opt/homebrew/bin/ngspice", "/usr/local/bin/ngspice", "/opt/local/bin/ngspice"):
        if os.path.isfile(c):
            return c
    return None


def scan_devices(pdk):
    """MOS devices found in libs.ref/sky130_fd_pr/spice (short names, e.g. nfet_01v8)."""
    d = os.path.join(pdk, "libs.ref", "sky130_fd_pr", "spice")
    names = set()
    if os.path.isdir(d):
        rx = re.compile(r"^sky130_fd_pr__([np]fet_[A-Za-z0-9_]+?)(?:__|\.)")
        for fn in os.listdir(d):
            m = rx.match(fn)
            if m:
                names.add(m.group(1))
    return sorted(names) or list(FALLBACK_DEVICES)


def default_vmax(device):
    if "g5v0" in device:
        return 5.0
    m = re.search(r"_(\d\d)v(\d)", device)
    return float(f"{int(m.group(1))}.{m.group(2)}") if m else 1.8


def default_step(vmax):
    return 0.05 if vmax <= 2 else (0.1 if vmax <= 5 else 0.5)


def default_lengths(vmax):
    return [0.15, 0.25, 0.5, 1.0, 2.0] if vmax <= 1.8 else [0.5, 1.0, 2.0, 4.0]


# ------------------------------ configuration ----------------------------
@dataclass
class SimConfig:
    pdk: str
    ngspice: str
    device: str                       # short name, e.g. "nfet_01v8"
    out_dir: str
    corner: str = "tt"
    temp: float = 27.0
    w: float = 1.0
    l_list: list = field(default_factory=lambda: [0.15, 0.25, 0.5, 1.0, 2.0])
    vgs: tuple = (0.0, 1.8, 0.05)
    vds: tuple = (0.0, 1.8, 0.05)
    vbs_list: list = field(default_factory=lambda: [0.0, -0.3, -0.6, -0.9])
    jobs: int = 0
    timeout_s: int = 900
    keep_files: bool = True
    inner_name: str = ""

    @property
    def sign(self):
        return -1.0 if self.device.startswith("pfet") else 1.0

    @property
    def inner(self):
        return self.inner_name or f"msky130_fd_pr__{self.device}"

    @property
    def folder(self):
        return os.path.expanduser(self.out_dir)

    @property
    def lut_path(self):
        return os.path.join(self.folder, f"lut_{self.device}_{self.corner}.txt")

    @property
    def run_root(self):
        return os.path.join(self.folder, "runs", f"{self.device}_{self.corner}")


# ------------------------------ netlists ---------------------------------
def _vec(cfg, q):
    return f"@m.xm1.{cfg.inner}[{q}]"


def _instance(cfg, L):
    w = cfg.w
    ad = 0.29 * w                      # same formulas xschem uses for nf = 1
    pd_ = 2 * (w + 0.29)
    nrd = 0.29 / w
    return (f"XM1 d g 0 b sky130_fd_pr__{cfg.device} L={L:g} W={w:g} nf=1 ad={ad:g} as={ad:g} "
            f"pd={pd_:g} ps={pd_:g} nrd={nrd:g} nrs={nrd:g} sa=0 sb=0 sd=0 mult=1")


def _header(cfg, vbs, vg, vd):
    lib = os.path.join(cfg.pdk, LIB_REL)
    s = cfg.sign
    return (f"* Sky130 gm/Id LUT run\n.lib \"{lib}\" {cfg.corner}\n.temp {cfg.temp:g}\n"
            f".options numdgt=7\nVg g 0 {s * vg:g}\nVd d 0 {s * vd:g}\nVb b 0 {s * vbs:g}\n")


def _write_spiceinit(run_dir, pdk):
    src = os.path.join(pdk, "libs.tech", "ngspice", "spiceinit")
    text = open(src).read() if os.path.isfile(src) else ""
    for line in ("set ngbehavior=hsa", "set ng_nomodcheck"):
        if line not in text:
            text += "\n" + line
    with open(os.path.join(run_dir, ".spiceinit"), "w") as f:
        f.write(text + "\n")


def _run_ngspice(cfg, run_dir):
    r = subprocess.run([cfg.ngspice, "-b", "cir.spice"], cwd=run_dir, capture_output=True,
                       text=True, timeout=cfg.timeout_s)
    with open(os.path.join(run_dir, "ngspice.log"), "w") as f:
        f.write(r.stdout + "\n" + r.stderr)
    return r.stdout + r.stderr


def probe(cfg):
    """One .op run to learn which device quantities this ngspice/model exposes."""
    d = os.path.join(cfg.run_root, "_probe")
    os.makedirs(d, exist_ok=True)
    _write_spiceinit(d, cfg.pdk)
    prints = "\n".join(f"print {_vec(cfg, q)}" for q in CANDIDATES)
    net = (_header(cfg, 0.0, cfg.vgs[1] / 2, cfg.vds[1] / 2) + _instance(cfg, cfg.l_list[0]) +
           f"\n.control\nop\n{prints}\nquit\n.endc\n.end\n")
    with open(os.path.join(d, "cir.spice"), "w") as f:
        f.write(net)
    out = _run_ngspice(cfg, d).lower()
    found = [q for q in CANDIDATES
             if re.search(re.escape(_vec(cfg, q).lower()) + r"\s*=\s*[-+0-9.e]+", out)]
    missing = [q for q in REQUIRED if q not in found]
    if missing:
        raise EngineError(
            f"ngspice did not return {missing} for '{_vec(cfg, 'id')}'. The model may not exist, "
            f"may not be in the '{cfg.corner}' corner, or its instance name differs "
            f"(see 'Advanced > instance name').", os.path.join(d, "ngspice.log"))
    return found


# ------------------------------ simulation -------------------------------
def _parse_wrdata(path, names):
    with open(path) as f:
        first = f.readline().split()
    try:
        float(first[0])
        skip = 0
    except ValueError:
        skip = 1
    raw = np.loadtxt(path, skiprows=skip, ndmin=2)
    n, nc = len(names), raw.shape[1]
    if nc == n + 1:
        cols = range(1, n + 1)
    elif nc == 2 * n:
        cols = range(1, 2 * n, 2)
    elif nc == n:
        cols = range(n)
    else:
        raise EngineError(f"Unexpected number of columns ({nc}) in {path}")
    return pd.DataFrame({nm: raw[:, c] for nm, c in zip(names, cols)})


def _simulate_one(cfg, L, vbs, quants):
    d = os.path.join(cfg.run_root, f"L{L:g}_vbs{vbs:g}".replace("-", "m"))
    os.makedirs(d, exist_ok=True)
    _write_spiceinit(d, cfg.pdk)
    s = cfg.sign
    vecs = " ".join(_vec(cfg, q) for q in quants)
    dc = (f"dc Vd {s * cfg.vds[0]:g} {s * cfg.vds[1]:g} {s * cfg.vds[2]:g} "
          f"Vg {s * cfg.vgs[0]:g} {s * cfg.vgs[1]:g} {s * cfg.vgs[2]:g}")
    net = (_header(cfg, vbs, 0.0, 0.0) + _instance(cfg, L) +
           f"\n.save v(g) v(d) {vecs}\n.control\nset wr_vecnames\nset wr_singlescale\n"
           f"{dc}\nwrdata out.dat v(g) v(d) {vecs}\nquit\n.endc\n.end\n")
    with open(os.path.join(d, "cir.spice"), "w") as f:
        f.write(net)
    out_file = os.path.join(d, "out.dat")
    if os.path.exists(out_file):
        os.remove(out_file)
    _run_ngspice(cfg, d)
    if not os.path.isfile(out_file):
        raise EngineError(f"no output for L={L:g}, Vbs={vbs:g}", os.path.join(d, "ngspice.log"))
    df = _parse_wrdata(out_file, ["vg", "vd"] + quants)
    res = pd.DataFrame({"L": L, "W": cfg.w, "vbs": vbs,
                        "vgs": (s * df["vg"]).round(6), "vds": (s * df["vd"]).round(6)})
    for q in quants:
        res[q] = df[q].abs()
    return res


def _add_file_derived(df):
    out = df.copy()
    idv = out["id"].where(out["id"] > 0)
    out["gm_id"] = out["gm"] / idv
    out["gm_gds"] = out["gm"] / out["gds"].where(out["gds"] > 0)
    if "cgg" in out:
        out["ft"] = out["gm"] / (2 * np.pi * out["cgg"].where(out["cgg"] > 0))
    return out


def simulate(cfg, progress=None):
    """Runs all (L, Vbs) simulations and writes the LUT text file.
    progress(done, total, message) is called from the calling thread."""
    note = progress or (lambda *a: None)
    if not cfg.ngspice:
        raise EngineError("ngspice was not found.")
    os.makedirs(cfg.run_root, exist_ok=True)
    note(0, 1, "Probing ngspice and the model...")
    quants = probe(cfg)
    jobs = [(L, v) for L in cfg.l_list for v in cfg.vbs_list]
    total = len(jobs)
    n_jobs = cfg.jobs or min(8, os.cpu_count() or 2)
    t0, frames, errors = time.time(), [], []
    note(0, total, f"Running {total} ngspice simulations ({n_jobs} in parallel)...")
    with ThreadPoolExecutor(max_workers=n_jobs) as ex:
        futs = {ex.submit(_simulate_one, cfg, L, v, quants): (L, v) for L, v in jobs}
        for i, fu in enumerate(as_completed(futs), 1):
            L, v = futs[fu]
            try:
                frames.append(fu.result())
                note(i, total, f"Finished {i}/{total}  (L={L:g} um, Vbs={v:g} V)")
            except Exception as e:  # noqa: BLE001
                errors.append(f"L={L:g}, Vbs={v:g}: {e}")
                note(i, total, f"FAILED {i}/{total}  (L={L:g} um, Vbs={v:g} V)")
    if not frames:
        raise EngineError("All simulations failed:\n" + "\n".join(errors),
                          os.path.join(cfg.run_root, "_probe", "ngspice.log"))
    df = pd.concat(frames).sort_values(["L", "vbs", "vgs", "vds"]).reset_index(drop=True)
    full = _add_file_derived(df[["L", "W", "vbs", "vgs", "vds"] + quants])
    os.makedirs(cfg.folder, exist_ok=True)
    with open(cfg.lut_path, "w") as f:
        f.write(f"# Sky130 gm/Id lookup table | device={cfg.device} corner={cfg.corner} "
                f"temp={cfg.temp:g}C W={cfg.w:g}um\n")
        f.write("# L, W in um | voltages in V (n-type convention, PMOS sign flipped; vbs<0 = reverse bias)\n")
        f.write("# id, gm, gds, gmbs in A or S (magnitudes) | vth, vdsat in V (magnitudes) | caps in F | ft in Hz\n")
        f.write("# gm_id in 1/V, gm_gds dimensionless (intrinsic gain)\n")
        full.to_csv(f, sep=" ", index=False, float_format="%.6e")
    if not cfg.keep_files:
        shutil.rmtree(cfg.run_root, ignore_errors=True)
    return dict(rows=len(full), seconds=time.time() - t0, errors=errors, path=cfg.lut_path)


# ---------------------------- LUT files ----------------------------------
def parse_meta(path):
    meta = {"device": "?", "corner": "?", "temp": "?", "w": "?"}
    try:
        with open(path) as f:
            head = "".join(next(f, "") for _ in range(6))
    except OSError:
        return meta
    for key, rx in (("device", r"device=(\S+)"), ("corner", r"corner=(\S+)"),
                    ("temp", r"temp=([-\d.]+)"), ("w", r"W=([\d.]+)")):
        m = re.search(rx, head)
        if m:
            meta[key] = m.group(1)
    return meta


def list_luts(folder):
    folder = os.path.expanduser(folder)
    out = []
    for p in glob.glob(os.path.join(folder, "lut_*.txt")):
        m = parse_meta(p)
        m.update(path=p, file=os.path.basename(p), mtime=os.path.getmtime(p))
        out.append(m)
    return sorted(out, key=lambda x: -x["mtime"])


def read_lut(path):
    return pd.read_csv(path, sep=r"\s+", comment="#")


# ------------------------- derived quantities ----------------------------
def derive(df):
    d = df[(df["id"] > 1e-15) & (df["gds"] > 0)].copy()
    d["gmid"] = d["gm"] / d["id"]
    d = d[d["gmid"] < GMID_MAX]
    d["idw"] = d["id"] / d["W"]                       # A per um
    d["gain"] = d["gm"] / d["gds"]
    if "cgg" in d:
        d = d[d["cgg"] > 0]
        d["ft"] = d["gm"] / (2 * np.pi * d["cgg"])
    for c in ("cgg", "cgd", "cgs", "cdd"):
        if c in d:
            d[c + "_w"] = d[c] / d["W"]                # F per um
    if "vth" in d:
        d["vov"] = d["vgs"] - d["vth"]
    if "gmbs" in d:
        d["gmbs_gm"] = d["gmbs"] / d["gm"]
    return d.reset_index(drop=True)


def sel(df, **kw):
    m = np.ones(len(df), bool)
    for k, v in kw.items():
        m &= np.isclose(df[k], v, atol=1e-6)
    return df[m]


def nearest(values, target):
    v = np.asarray(sorted(set(values)))
    return float(v[np.argmin(np.abs(v - target))])


def slice_curve(d, L, vds, vbs):
    """Monotonic gm/Id curve (strong-inversion side of the gm/Id peak) for one (L, Vds, Vbs)."""
    s = sel(d, L=L, vds=vds, vbs=vbs).sort_values("vgs")
    if s.empty:
        return s
    k = int(np.argmax(s["gmid"].to_numpy()))
    s = s.iloc[k:].copy()
    s["gmid_m"] = np.minimum.accumulate(s["gmid"].to_numpy())
    s = s.drop_duplicates("gmid_m", keep="first").sort_values("gmid_m")
    return s


def gmid_range(d, Ls, vds, vbs):
    los, his = [], []
    for L in Ls:
        s = slice_curve(d, L, vds, vbs)
        if len(s) > 1:
            los.append(s["gmid_m"].min())
            his.append(s["gmid_m"].max())
    if not los:
        return None
    lo, hi = max(los), min(his)
    return (lo, hi) if lo < hi else (min(los), max(his))


def _interp(s, gmid, col, log=False):
    x, y = s["gmid_m"].to_numpy(), s[col].to_numpy()
    if log:
        y = np.log10(y)
    v = np.interp(gmid, x, y)
    return float(10 ** v if log else v)


class GMIDLookup:
    """Lookup facade for one simulated transistor LUT.

    Parameters are expressed in the LUT's n-type voltage convention. If VDS or
    VBS is omitted, the closest available VDS to half the maximum and the VBS
    closest to zero are selected. The selected values are exposed as attributes.
    L must be one of the channel lengths present in the LUT.
    """

    METRICS = {
        "GM_GDS": ("gain", True),
        "ID_W": ("idw", True),
        "CGS_W": ("cgs_w", True),
        "CGD_W": ("cgd_w", True),
        "CDD_W": ("cdd_w", True),
        "CGG_W": ("cgg_w", True),
        "FT": ("ft", True),
        "VGS": ("vgs", False),
        "VTH": ("vth", False),
        "VDSAT": ("vdsat", False),
    }

    def __init__(self, data, name="transistor", source=""):
        self.data = data.copy()
        self.name = name
        self.source = source
        if self.data.empty:
            raise ValueError(f"{name}: the LUT contains no usable operating points")
        self.lengths = sorted(float(x) for x in self.data["L"].dropna().unique())
        self.vdss = sorted(float(x) for x in self.data["vds"].dropna().unique())
        self.vbss = sorted(float(x) for x in self.data["vbs"].dropna().unique())
        self.default_vds = nearest(self.vdss, self.vdss[-1] / 2)
        self.default_vbs = nearest(self.vbss, 0.0)
        self.last_operating_point = None

    def lookup(self, parameter, *, GM_ID, L, VDS=None, VBS=None):
        """Interpolate a LUT quantity at gm/Id and channel length.

        Example: n.lookup("GM_GDS", GM_ID=15, L=1.0, VDS=0.9, VBS=0.0)
        VDS/VBS can be omitted; the selected defaults are reported in
        ``last_operating_point`` and in the app's model summary.
        """
        key = str(parameter).strip().upper()
        if key not in self.METRICS:
            raise KeyError(f"Unknown lookup '{parameter}'. Available: {', '.join(self.METRICS)}")
        col, log_interp = self.METRICS[key]
        if col not in self.data.columns:
            raise KeyError(f"{self.name}: '{key}' is unavailable in this LUT (missing {col})")
        try:
            length = float(L)
            gmid = float(GM_ID)
        except (TypeError, ValueError) as exc:
            raise ValueError("L and GM_ID must be numeric") from exc
        if not np.isfinite(length) or not np.isfinite(gmid):
            raise ValueError("L and GM_ID must be finite numbers")
        matches = [x for x in self.lengths if np.isclose(x, length, rtol=0, atol=1e-8)]
        if not matches:
            avail = ", ".join(f"{x:g}" for x in self.lengths)
            raise ValueError(f"{self.name}: L={length:g} um was not simulated. Available L: {avail} um")
        length = matches[0]
        vds = nearest(self.vdss, self.default_vds if VDS is None else float(VDS))
        vbs = nearest(self.vbss, self.default_vbs if VBS is None else float(VBS))
        curve = slice_curve(self.data, length, vds, vbs)
        if len(curve) < 2:
            raise ValueError(f"{self.name}: insufficient data for L={length:g}, VDS={vds:g}, VBS={vbs:g}")
        lo, hi = float(curve["gmid_m"].min()), float(curve["gmid_m"].max())
        if not lo <= gmid <= hi:
            raise ValueError(f"{self.name}: GM_ID={gmid:g} is outside [{lo:.3g}, {hi:.3g}] 1/V "
                             f"for L={length:g}, VDS={vds:g}, VBS={vbs:g}")
        self.last_operating_point = {"L": length, "VDS": vds, "VBS": vbs, "GM_ID": gmid}
        return _interp(curve, gmid, col, log=log_interp)

    def __repr__(self):
        return (f"GMIDLookup(name={self.name!r}, lengths={self.lengths}, "
                f"default_VDS={self.default_vds:g}, default_VBS={self.default_vbs:g})")


# ----------------------------- sizing ------------------------------------
def size_one(d, L, vds, vbs, gm_req, gmid):
    """Sizing at a given gm requirement and gm/Id. Returns a dict or None if out of range."""
    s = slice_curve(d, L, vds, vbs)
    if len(s) < 2 or not (s["gmid_m"].min() <= gmid <= s["gmid_m"].max()):
        return None
    idw = _interp(s, gmid, "idw", log=True)
    gain = _interp(s, gmid, "gain", log=True)
    Id = gm_req / gmid
    W = Id / idw
    r = dict(L=L, vds=vds, vbs=vbs, gmid=gmid, gm=gm_req, Id=Id, idw=idw, W=W,
             vgs=_interp(s, gmid, "vgs"), gain=gain, gain_db=20 * math.log10(gain),
             gds=gm_req / gain, ro=gain / gm_req)
    for c in ("vth", "vdsat", "vov"):
        if c in s:
            r[c] = _interp(s, gmid, c)
    if "ft" in s:
        r["ft"] = _interp(s, gmid, "ft", log=True)
    for c in ("cgg", "cgd", "cgs"):
        if c + "_w" in s:
            r[c] = _interp(s, gmid, c + "_w", log=True) * W
    if "gmbs_gm" in s:
        r["gmbs"] = _interp(s, gmid, "gmbs_gm", log=True) * gm_req
    return r


def xschem_attrs(W, L, nf=1, mult=1):
    """Instance attributes for the sky130 xschem symbols (same formulas as the PDK symbols)."""
    wf = W / nf
    ad = int((nf + 1) / 2) * wf * 0.29
    as_ = int((nf + 2) / 2) * wf * 0.29
    pd_ = 2 * int((nf + 1) / 2) * (wf + 0.29)
    ps = 2 * int((nf + 2) / 2) * (wf + 0.29)
    nr = 0.29 / W
    return (f"W={W:g} L={L:g} nf={nf} mult={mult} ad={ad:.4g} as={as_:.4g} pd={pd_:.4g} "
            f"ps={ps:.4g} nrd={nr:.4g} nrs={nr:.4g} sa=0 sb=0 sd=0")


def si(x, unit="", digits=3):
    if x is None or not np.isfinite(x):
        return "-"
    if x == 0:
        return f"0 {unit}"
    for f, p in ((1e9, "G"), (1e6, "M"), (1e3, "k"), (1, ""), (1e-3, "m"), (1e-6, "u"),
                 (1e-9, "n"), (1e-12, "p"), (1e-15, "f")):
        if abs(x) >= f * 0.9995:
            return f"{x / f:.{digits}g} {p}{unit}"
    return f"{x:.3g} {unit}"