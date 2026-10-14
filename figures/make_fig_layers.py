"""Figure 1 of the paper: definition of the two layers on the DJF composite equatorial sections (5S-5N mean) for La Nina and El Nino.
First layer V1 (T >= 26 C), second layer V2 (24 <= T < 26 C), water colder than 24 C blank; dotted lines mark the west, central and east
bands.  The composite sections are interpolated to a finer grid (cubic) for display only.  Reads mechanism_composite.npz (built by
make_ws_figures.py 5).  Writes fig_layers_ws.png."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
_sys.path.insert(0, _d)
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.ndimage import zoom
from paper_style import V1C, V2C, DPI, apply_style

apply_style()
HERE = _d
c = np.load(f"{HERE}/mechanism_composite.npz", allow_pickle=True)
lon, depth = c["lon"], c["depth"]
FAC = 5


def smooth(T):
    """Add a surface row (depth 0 = top level), fill land by the nearest valid value along longitude, interpolate cubically."""
    T = np.vstack([T[:1], T])
    d = np.concatenate([[0.0], depth])
    valid = ~np.isnan(T)
    F = T.copy()
    for k in range(F.shape[0]):
        row = F[k]
        if np.isnan(row).any() and valid[k].any():
            idx = np.where(valid[k], np.arange(row.size), -1)
            np.maximum.accumulate(idx, out=idx)
            row[:] = np.where(idx >= 0, row[np.maximum(idx, 0)], row[valid[k]][0])
    Z = zoom(F, FAC, order=3, mode="nearest")
    M = zoom(valid.astype(float), FAC, order=1, mode="nearest") > 0.5
    zl = np.interp(np.linspace(0, lon.size - 1, Z.shape[1]), np.arange(lon.size), lon)
    zd = np.interp(np.linspace(0, d.size - 1, Z.shape[0]), np.arange(d.size), d)
    return zl, zd, np.where(M, Z, np.nan)


fig, axs = plt.subplots(2, 1, figsize=(7.0, 5.6), sharex=True)
for ax, T, title in (
    (axs[0], c["Tla"], "(a) La Niña composite (DJF)"),
    (axs[1], c["Tel"], "(b) El Niño composite (DJF)"),
):
    zl, zd, Z = smooth(T)
    ax.contourf(zl, zd, Z, levels=[-10, 24, 26, 40], colors=["#ffffff", V2C, V1C])
    ax.contour(zl, zd, Z, levels=[24, 26], colors="k", linewidths=1.1, linestyles=["-", "--"])
    for x in (200, 240):
        ax.axvline(x, color="gray", ls=":", lw=1)
    ax.set_ylim(250, 0)
    ax.set_xlim(150, 280)
    ax.set_ylabel("Depth (m)")
    ax.set_title(title)
    for x, lab in ((175, "West"), (220, "Central"), (260, "East")):
        ax.text(x, 243, lab, ha="center", va="bottom", fontsize=8.5, color="0.25")
axs[0].annotate(
    "second layer reaches the surface",
    xy=(222, 4),
    xytext=(222, 62),
    ha="center",
    fontsize=8.5,
    arrowprops=dict(arrowstyle="->", lw=1),
)
axs[1].annotate(
    "second layer below a warm surface",
    xy=(222, 100),
    xytext=(222, 160),
    ha="center",
    fontsize=8.5,
    arrowprops=dict(arrowstyle="->", lw=1),
)
xt = [150, 180, 210, 240, 270]
axs[1].set_xticks(xt)
axs[1].set_xticklabels([f"{v}°E" if v < 180 else (f"{360 - v}°W" if v > 180 else "180°") for v in xt])
axs[1].set_xlabel("Longitude")
fig.legend(
    handles=[
        Patch(fc=V1C, label="first layer $V_1$ ($T\\geq26^\\circ$C)"),
        Patch(fc=V2C, label="second layer $V_2$ ($24\\leq T<26^\\circ$C)"),
        Patch(fc="white", ec="0.6", label="$T<24^\\circ$C"),
        plt.Line2D([], [], color="k", ls="--", lw=1.1, label="26$^\\circ$C isotherm"),
        plt.Line2D([], [], color="k", ls="-", lw=1.1, label="24$^\\circ$C isotherm"),
    ],
    loc="lower center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, -0.02),
)
fig.tight_layout(rect=(0, 0.09, 1, 1))
fig.savefig(f"{HERE}/fig_layers_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_layers_ws.png")
