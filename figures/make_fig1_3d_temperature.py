"""Figure 1: GODAS temperature for three Decembers (neutral 1985, El Nino 1997, La Nina 1988).
Left: cutaway 3-D block of the upper Pacific (top face = surface map 0-60N, front face = equatorial
longitude-depth section).  Right: the same equatorial section in 2-D.
Land and sea floor (GODAS missing values) are drawn in grey.  Colours are 2 degC temperature classes between 20 and 30 degC;
water colder than 20 degC is left white (the white region under the coloured part lies below the warm-water volume),
except on the top surface map, where it is shaded pale blue-grey so the shape of the basin is visible.
Smoothing: the field is filled under land, smoothed lightly (Gaussian) and interpolated to a fine grid
before classification, so class boundaries are smooth curves rather than grid-cell steps.
Usage:  python make_fig1_3d_temperature.py [palette]     palette = clean | classic   (default clean)
Environment: `enso` conda env (xarray, netCDF4, scipy, matplotlib). GODAS monthly potential temperature files
pottmp.<year>.nc (NOAA PSL): set GODAS_DIR; output directory OUT_DIR (default: this script's folder)."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys, os
import numpy as np, xarray as xr
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import ndimage as ndi
from scipy.interpolate import RegularGridInterpolator
from mpl_toolkits.mplot3d import Axes3D, proj3d  # noqa
from matplotlib.axes import Axes
from matplotlib.transforms import offset_copy

GODAS_DIR = os.environ.get("GODAS_DIR", GODAS_DIR + "")
OUT = os.environ.get("OUT_DIR", os.path.dirname(os.path.abspath(__file__)))
palette = sys.argv[1] if len(sys.argv) > 1 else "clean"
EDGES = [20, 22, 24, 26, 28, 30]
PALETTES = {
    "clean": ["#fff2a8", "#fdbf6f", "#f46d43", "#c1272d", "#6a0d2b"],
    "classic": ["#7fff7f", "#ffe600", "#ff4500", "#8b0000", "#3a0000"],
}
COLORS = PALETTES[palette]
CASES = [
    (1985, "December 1985 (neutral)"),
    (1997, "December 1997 (El Niño)"),
    (1988, "December 1988 (La Niña)"),
]
LON0, LON1, LAT1, ZMAX = 140.0, 300.0, 60.0, 250.0
SIGMA = (0.7, 1.0, 1.2)  # Gaussian smoothing in (depth level, lat cell, lon cell) before interpolation
DL, DZ, DLAT = 0.5, 2.0, 0.5  # fine grid: lon deg, depth m, lat deg
FS = 9.5
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paper_style import apply_style, lon_ticks, mark_bands, DPI
from matplotlib.lines import Line2D

apply_style()
XT = [140, 180, 220, 260, 300]
XTL = ["140°E", "180°", "140°W", "100°W", "60°W"]


def load_prepare(year):
    ds = xr.open_dataset(f"{GODAS_DIR}/pottmp.{year}.nc")
    da = ds["pottmp"].sel(time=ds["time"].dt.month == 12).isel(time=0) - 273.15
    da = da.sel(level=slice(0, ZMAX), lat=slice(-2.0, LAT1 + 2), lon=slice(LON0 - 2, LON1 + 2)).load()
    z, lat, lon = da["level"].values, da["lat"].values, da["lon"].values
    T = da.values.copy()
    ocean = ~np.isnan(T)
    # Pacific-only mask: ocean cells of the surface level connected (4-neighbour) to the equatorial central Pacific
    lab, _ = ndi.label(ocean[0])
    j0, i0 = int(np.argmin(np.abs(lat))), int(np.argmin(np.abs(lon - 200)))
    pacific2d = lab == lab[j0, i0]
    # fill land / below-bottom cells with the nearest valid value, then smooth, so interpolation does not spread NaNs
    idx = ndi.distance_transform_edt(~ocean, return_distances=False, return_indices=True)
    Tf = ndi.gaussian_filter(T[tuple(idx)], sigma=SIGMA, mode="nearest")
    return z, lat, lon, Tf, ocean, pacific2d


def classify(T, mask):
    k = np.digitize(T, EDGES) - 1
    k = np.where(k >= 5, 4, k)
    k = np.where(k < 0, -1, k)  # -1: colder than 20 degC
    return np.where(mask, k, -3)  # -3: not drawn (land / other basins / below sea floor)


COOL = "#dde6ee"
LAND = "#5a5a5a"


def rgba(k, cool=False):
    out = np.zeros(k.shape + (4,))
    if cool:
        out[k == -1] = matplotlib.colors.to_rgba(COOL)
    for c, col in enumerate(COLORS):
        out[k == c] = matplotlib.colors.to_rgba(col)
    out[k == -3] = matplotlib.colors.to_rgba(LAND)  # land / sea floor
    return out  # k = -1 -> fully transparent


def fields(year):
    z, lat, lon, Tf, ocean, pacific2d = load_prepare(year)
    f = RegularGridInterpolator((z, lat, lon), Tf, bounds_error=False, fill_value=None)
    fm = RegularGridInterpolator(
        (z, lat, lon), ocean.astype(float), method="nearest", bounds_error=False, fill_value=None
    )
    fp = RegularGridInterpolator(
        (lat, lon), pacific2d.astype(float), method="nearest", bounds_error=False, fill_value=None
    )
    lonf = np.arange(LON0, LON1 + 1e-6, DL)
    zf = np.arange(0, ZMAX + 1e-6, DZ)
    latf = np.arange(0, LAT1 + 1e-6, DLAT)
    # equatorial front section (lat = 0): depth x lon
    Z, L = np.meshgrid(zf, lonf, indexing="ij")
    P = np.stack([Z, np.zeros_like(Z), L], -1)
    Tsec = f(P)
    msec = fm(P) > 0.5
    # top face: surface map (z = 0.0 -> top model level), lat x lon
    La, Lo = np.meshgrid(latf, lonf, indexing="ij")
    P2 = np.stack([np.full_like(La, z[0]), La, Lo], -1)
    Ttop = f(P2)
    mtop = fm(P2) > 0.5
    return dict(lonf=lonf, zf=zf, latf=latf, Tsec=Tsec, msec=msec, Ttop=Ttop, mtop=mtop)


def block(ax, d):
    X, Y = np.meshgrid(d["lonf"], d["latf"])
    ax.plot_surface(
        X,
        Y,
        np.zeros_like(X),
        facecolors=rgba(classify(d["Ttop"], d["mtop"]), cool=True),
        rstride=1,
        cstride=1,
        shade=False,
        linewidth=0,
        antialiased=False,
    )
    Xf, Zf = np.meshgrid(d["lonf"], d["zf"])
    ax.plot_surface(
        Xf,
        np.zeros_like(Xf),
        Zf,
        facecolors=rgba(classify(d["Tsec"], d["msec"])),
        rstride=1,
        cstride=1,
        shade=False,
        linewidth=0,
        antialiased=False,
    )
    ax.set_xlim(LON0, LON1)
    ax.set_ylim(0, LAT1)
    ax.set_zlim(ZMAX, 0)
    ax.set_xticks(XT)
    ax.set_xticklabels(XTL)
    ax.set_yticks([0, 20, 40, 60])
    ax.set_yticklabels(["0", "20°N", "40°N", "60°N"])
    ax.set_zticks([])
    ax.set_zlabel("")
    for zz in (0, 50, 100, 150, 200, 250):
        ax.text(LON0 - 3, 0, zz, str(zz), ha="right", va="center", fontsize=FS - 1)
    ax.set_xlabel("Longitude", labelpad=2, fontsize=FS)
    ax.set_ylabel("Latitude", labelpad=2, fontsize=FS)
    ax.view_init(elev=27, azim=-62)
    ax.set_box_aspect((1.55, 1.25, 0.85), zoom=1.28)
    for a_ in (ax.xaxis, ax.yaxis, ax.zaxis):
        a_.pane.set_facecolor((0.965, 0.965, 0.965, 1))
        a_.pane.set_edgecolor("0.78")
    x2, y2, _ = proj3d.proj_transform(LON0, 0, 125, ax.get_proj())  # mid-depth point on the west edge
    Axes.text(
        ax,
        x2,
        y2,
        "Depth (m)",
        rotation=90,
        ha="center",
        va="center",
        fontsize=FS,
        transform=offset_copy(ax.transData, fig=ax.figure, x=-0.40, y=0.0, units="inches"),
    )
    ax.tick_params(axis="x", pad=-3, labelsize=FS - 2)
    ax.tick_params(axis="y", pad=3, labelsize=FS - 1)


def section(ax, d, last=False, first=False):
    Tm = np.where(d["msec"], d["Tsec"], np.nan)
    ax.pcolormesh(
        d["lonf"],
        d["zf"],
        np.where(~d["msec"], 1.0, np.nan),
        cmap=matplotlib.colors.ListedColormap([LAND]),
        shading="nearest",
        zorder=0,
    )
    ax.contourf(d["lonf"], d["zf"], Tm, levels=EDGES, colors=COLORS, extend="max")
    ax.contour(d["lonf"], d["zf"], Tm, levels=[24], colors="k", linewidths=1.2, linestyles="-")
    ax.contour(d["lonf"], d["zf"], Tm, levels=[26], colors="k", linewidths=1.2, linestyles="--")
    ax.contour(d["lonf"], d["zf"], Tm, levels=[20], colors="0.35", linewidths=1.2, linestyles=":")
    ax.set_ylim(ZMAX, 0)
    ax.set_xlim(150, 280)
    ax.set_ylabel("Depth (m)")
    ax.set_xlabel("Longitude" if last else "")
    lon_ticks(ax)
    mark_bands([ax], names_on=ax if first else None)


fig = plt.figure(figsize=(7.4, 9.6))
gs = fig.add_gridspec(
    3, 2, width_ratios=[1.3, 1.0], hspace=0.26, wspace=0.14, left=0.075, right=0.955, top=0.96, bottom=0.13
)
for i, (yr, title) in enumerate(CASES):
    d = fields(yr)
    ax3 = fig.add_subplot(gs[i, 0], projection="3d")
    block(ax3, d)
    ax3.text2D(0.0, 1.07, title, transform=ax3.transAxes, fontsize=FS + 1, va="top")
    # panel letter for the row, at the left edge of the figure, outside both panels of the row
    pos = ax3.get_position()
    fig.text(0.012, pos.y0 + 1.07 * pos.height, f"({'abc'[i]})", fontsize=11, fontweight="bold", va="top", ha="left")
    ax2 = fig.add_subplot(gs[i, 1])
    section(ax2, d, last=(i == 2), first=(i == 0))
    if i == 0:
        ax2.set_title("Equatorial section (0°N)", fontsize=FS + 1, pad=18)
handles = [Patch(facecolor=c, edgecolor="0.4", lw=0.4, label=f"{EDGES[k]}–{EDGES[k+1]}") for k, c in enumerate(COLORS)]
handles += [
    Line2D([], [], color="k", lw=1.2, ls="-", label="24 °C isotherm"),
    Line2D([], [], color="k", lw=1.2, ls="--", label="26 °C isotherm"),
    Line2D([], [], color="0.35", lw=1.2, ls=":", label="20 °C isotherm"),
    Patch(facecolor=COOL, edgecolor="0.4", lw=0.4, label="< 20 (surface map only)"),
    Patch(facecolor="white", edgecolor="0.4", lw=0.4, label="blank: < 20 at depth"),
    Patch(facecolor=LAND, edgecolor="0.4", lw=0.4, label="Land / sea floor"),
]
fig.legend(
    handles=handles,
    loc="lower center",
    ncol=5,
    title="Temperature class (°C)",
    title_fontsize=FS - 0.5,
    fontsize=FS - 1.5,
    frameon=True,
    bbox_to_anchor=(0.5, 0.005),
    columnspacing=1.0,
    handlelength=1.4,
)
out = f"{OUT}/fig1_3d_temperature_ws.png"
fig.savefig(out, dpi=DPI)
print("saved", out)
