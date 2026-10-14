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
from paper_style import V1C, V2C, DPI, apply_style, lon_ticks, mark_bands, smooth_section

apply_style()
HERE = _d
c = np.load(f"{HERE}/mechanism_composite.npz", allow_pickle=True)
lon, depth = c["lon"], c["depth"]

fig, axs = plt.subplots(2, 1, figsize=(7.0, 5.8), sharex=True)
for ax, T, title in (
    (axs[0], c["Tla"], "(a) La Ni\u00f1a composite (DJF)"),
    (axs[1], c["Tel"], "(b) El Ni\u00f1o composite (DJF)"),
):
    zl, zd, Z = smooth_section(T, lon, depth)
    ax.contourf(zl, zd, Z, levels=[-10, 24, 26, 40], colors=[(1, 1, 1, 0), V2C, V1C], hatches=[None, "///", None])
    ax.contour(zl, zd, Z, levels=[24, 26], colors="k", linewidths=1.2, linestyles=["-", "--"])
    ax.set_ylim(250, 0)
    ax.set_xlim(150, 280)
    ax.set_ylabel("Depth (m)")
    ax.set_title(title)
mark_bands(axs, names_on=axs[0])
axs[0].set_title(axs[0].get_title(), pad=18)
axs[0].annotate(
    "second layer reaches the surface",
    xy=(222, 4),
    xytext=(222, 62),
    ha="center",
    fontsize=8.5,
    arrowprops=dict(arrowstyle="->", lw=1),
    bbox=dict(fc="white", ec="none", alpha=0.7, pad=1.5),
)
axs[1].annotate(
    "second layer below a warm surface",
    xy=(222, 100),
    xytext=(222, 160),
    ha="center",
    fontsize=8.5,
    arrowprops=dict(arrowstyle="->", lw=1),
    bbox=dict(fc="white", ec="none", alpha=0.7, pad=1.5),
)
lon_ticks(axs[1])
axs[1].set_xlabel("Longitude")
fig.legend(
    handles=[
        Patch(fc=V1C, ec="k", lw=0.5, label="first layer $V_1$ ($T\\geq26^\\circ$C)"),
        Patch(fc=V2C, ec="#3b6f94", hatch="///", lw=0.5, label="second layer $V_2$ ($24\\leq T<26^\\circ$C)"),
        Patch(fc="white", ec="0.5", lw=0.5, label="$T<24^\\circ$C"),
        plt.Line2D([], [], color="k", ls="--", lw=1.2, label="26$^\\circ$C isotherm"),
        plt.Line2D([], [], color="k", ls="-", lw=1.2, label="24$^\\circ$C isotherm"),
        Patch(fc="#fff2b3", ec="k", ls=":", lw=1.0, label="central band"),
    ],
    loc="lower center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, -0.02),
)
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f"{HERE}/fig_layers_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_layers_ws.png")
