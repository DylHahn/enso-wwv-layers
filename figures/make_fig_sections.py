"""Flat-section alternative to Figure 1 (not in the paper): equatorial longitude-depth sections (5S-5N mean) of GODAS temperature in December 1985 (neutral), December 1997
(El Nino) and December 1988 (La Nina), drawn with the layer definitions of Figure 2 plus the 20 C isotherm.  Needs GODAS_DIR.
Writes fig_examples_ws.png."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
_sys.path.insert(0, _d)
_r = _d
while not _os.path.exists(_os.path.join(_r, "repo_paths.py")) and _r != _os.path.dirname(_r):
    _r = _os.path.dirname(_r)
_sys.path.insert(0, _r)
from repo_paths import GODAS_DIR
import numpy as np
import xarray as xr
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from paper_style import V1C, V2C, DPI, apply_style, lon_ticks, mark_bands, smooth_section

apply_style()
CASES = (
    (1985, "(a) December 1985 (neutral)"),
    (1997, "(b) December 1997 (El Niño)"),
    (1988, "(c) December 1988 (La Niña)"),
)
fig, axs = plt.subplots(3, 1, figsize=(7.0, 7.6), sharex=True)
for ax, (yr, title) in zip(axs, CASES):
    ds = xr.open_dataset(f"{GODAS_DIR}/pottmp.{yr}.nc")
    T = (ds["pottmp"] - 273.15).sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280)).isel(time=11)
    lat, lon, depth = T["lat"].values, T["lon"].values, T["level"].values
    w = np.cos(np.deg2rad(lat)).reshape(-1, 1)
    A = T.values  # (level, lat, lon)
    ok = ~np.isnan(A)
    Tz = np.nansum(A * w[None], axis=1) / np.sum(w[None] * ok, axis=1)
    Tz[np.sum(ok, axis=1) == 0] = np.nan
    zl, zd, Z = smooth_section(Tz, lon, depth)
    ax.contourf(zl, zd, Z, levels=[-10, 24, 26, 40], colors=[(1, 1, 1, 0), V2C, V1C], hatches=[None, "///", None])
    ax.contour(zl, zd, Z, levels=[24, 26], colors="k", linewidths=1.2, linestyles=["-", "--"])
    ax.contour(zl, zd, Z, levels=[20], colors="0.35", linewidths=1.2, linestyles=[":"])
    ax.set_ylim(250, 0)
    ax.set_xlim(150, 280)
    ax.set_ylabel("Depth (m)")
    ax.set_title(title)
    ds.close()
mark_bands(axs, names_on=axs[0])
axs[0].set_title(axs[0].get_title(), pad=18)
lon_ticks(axs[2])
axs[2].set_xlabel("Longitude")
fig.legend(
    handles=[
        Patch(fc=V1C, ec="k", lw=0.5, label="warm layer $V_1$ ($T\\geq26^\\circ$C)"),
        Patch(fc=V2C, ec="#3b6f94", hatch="///", lw=0.5, label="cooler layer $V_2$ ($24\\leq T<26^\\circ$C)"),
        Patch(fc="white", ec="0.5", lw=0.5, label="$T<24^\\circ$C"),
        plt.Line2D([], [], color="k", ls="--", lw=1.2, label="26$^\\circ$C isotherm"),
        plt.Line2D([], [], color="k", ls="-", lw=1.2, label="24$^\\circ$C isotherm"),
        plt.Line2D([], [], color="0.35", ls=":", lw=1.2, label="20$^\\circ$C isotherm"),
    ],
    loc="lower center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, -0.01),
)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(f"{_d}/fig_examples_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_examples_ws.png")
