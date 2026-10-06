"""Figure 4 (mechanism) for the JGR: Oceans manuscript.
Re-plots the Task 1b longitude-depth composite in the same style as the other paper figures
(DejaVu Sans, large labels, boxed legends, grid, red=El Nino / blue=La Nina).
Reuses isotherm_depth_2d / data handling from results/task1_relabeling/lon_depth_composite.py.
Run with the `enso` conda env:  python (see environment.yml) make_fig_mechanism.py
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, sys
import numpy as np, pandas as pd, xarray as xr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

SC = float(os.environ.get("FIGSCALE", "1")); SUF = os.environ.get("FIGSUF", "")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = PAPER_ROOT + ""
sys.path.insert(0, f"{ANALYSIS}/task1_relabeling")
from lon_depth_composite import isotherm_depth_2d  # noqa

GODAS_DIR = GODAS_DIR + ""
LABELS = f"{ROOT}/results/task3_labels/oni_djf_labels.csv"
CACHE = f"{HERE}/mechanism_composite.npz"

if not os.path.exists(CACHE):
    ds = xr.open_mfdataset(sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)),
                           combine="by_coords", parallel=False,
                           preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"))
    T = ds["pottmp"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280))
    lat, lon, depth = T["lat"].values, T["lon"].values, T["level"].values
    time = pd.to_datetime(T["time"].values)
    Tall = T.values
    w3 = np.cos(np.deg2rad(lat)).reshape(1, 1, -1, 1)
    Tz = np.nansum(Tall * w3, axis=2) / np.sum(w3 * ~np.isnan(Tall), axis=2)
    lab = pd.read_csv(LABELS)
    jf = np.where(time.month == 12, time.year + 1, time.year)
    cat = np.array([dict(zip(lab["jf_year"], lab["category"])).get(y, "NA") for y in jf])
    djf = np.isin(time.month, [12, 1, 2])
    Tel = np.nanmean(Tz[djf & (cat == "El Nino")], axis=0)
    Tla = np.nanmean(Tz[djf & (cat == "La Nina")], axis=0)
    np.savez(CACHE, lon=lon, depth=depth, Tel=Tel, Tla=Tla)
d = np.load(CACHE); lon, depth, Tel, Tla = d["lon"], d["depth"], d["Tel"], d["Tla"]
diff = Tel - Tla
iso = {(t, s): isotherm_depth_2d(T2, depth, t) for t in (24, 26) for s, T2 in (("el", Tel), ("la", Tla))}
thick = {s: iso[(24, s)] - iso[(26, s)] for s in ("el", "la")}

RED, BLUE = "red", "blue"
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import BoundaryNorm
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 17, "axes.titlesize": 20,
                     "axes.labelsize": 19, "xtick.labelsize": 17, "ytick.labelsize": 17})
fig = plt.figure(figsize=(13 * SC, 13.5 * SC))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 0.025], height_ratios=[1.5, 1], hspace=0.42, wspace=0.03)
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[1, 0], sharex=a); cax = fig.add_subplot(gs[0, 1])
levels = np.arange(-6, 7, 1)
norm = BoundaryNorm(levels, ncolors=plt.get_cmap("RdBu_r").N)
pc = a.pcolormesh(lon, depth, diff, cmap="RdBu_r", norm=norm, shading="auto")
cb = fig.colorbar(pc, cax=cax, ticks=levels[::2]); cb.set_label("El Niño − La Niña temperature (°C)", fontsize=16)
for (t, s, ls) in [(24, "el", "-"), (26, "el", "--"), (24, "la", "-"), (26, "la", "--")]:
    a.plot(lon, iso[(t, s)], color=RED if s == "el" else BLUE, ls=ls, lw=3.2)
a.set_ylim(250, 0); a.set_ylabel("Depth (m)")
a.set_title("(a) Temperature Change and 24°C / 26°C Isotherms (DJF, 5°S–5°N)", pad=34)
for ax in (a, b):
    for x in (200, 240): ax.axvline(x, color="k", ls=":", lw=1.8)
for lo, hi, name in [(150, 200, "West"), (200, 240, "Central"), (240, 280, "East")]:      # band names ABOVE the panel
    a.annotate(name, xy=((lo + hi) / 2, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 7), textcoords="offset points",
               ha="center", va="bottom", fontsize=17, weight="bold", annotation_clip=False)
b.axvspan(200, 240, color="gold", alpha=0.25)
b.plot(lon, thick["la"], color=BLUE, lw=3.2); b.plot(lon, thick["el"], color=RED, lw=3.2)
b.set_ylabel("24–26°C layer thickness (m)")
cen = (lon >= 200) & (lon <= 240)
tl, te = np.nanmean(thick["la"][cen]), np.nanmean(thick["el"][cen])
print("central-band mean thickness  La Nina %.1f m, El Nino %.1f m" % (tl, te))
b.set_title(f"(b) Second-Layer Thickness: Central Band {tl:.0f} m → {te:.0f} m", loc="center")
b.set_ylim(0, 130); b.grid(alpha=0.3)
xt = [150, 180, 210, 240, 270]
b.set_xticks(xt); b.set_xticklabels([f"{v}°E" if v < 180 else ("180°" if v == 180 else f"{360 - v}°W") for v in xt])
a.tick_params(labelbottom=False); b.set_xlabel("Longitude"); b.set_xlim(150, 280)
hA = [Line2D([], [], color=RED, lw=3.2, ls="-", label="El Niño, 24°C"), Line2D([], [], color=RED, lw=3.2, ls="--", label="El Niño, 26°C"),
      Line2D([], [], color=BLUE, lw=3.2, ls="-", label="La Niña, 24°C"), Line2D([], [], color=BLUE, lw=3.2, ls="--", label="La Niña, 26°C")]
legA = a.legend(handles=hA, loc="upper center", bbox_to_anchor=(0.5, -0.03), ncol=4, frameon=True, fontsize=15, columnspacing=1.8, title="Isotherms in (a)", title_fontsize=14)
hB = [Line2D([], [], color=RED, lw=3.2, label="El Niño"), Line2D([], [], color=BLUE, lw=3.2, label="La Niña"),
      Patch(facecolor="gold", alpha=0.35, label="Central band (160°W–120°W)")]
b.legend(handles=hB, loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=3, frameon=True, fontsize=15, columnspacing=1.8, title="Thickness in (b)", title_fontsize=14)
fig.savefig(f"{HERE}/fig_mechanism{SUF}.png", dpi=170, bbox_inches="tight")
print("saved")
