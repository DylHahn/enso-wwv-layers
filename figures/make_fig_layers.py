"""Figure 1 of the paper: definition of the two layers on the DJF composite equatorial sections (5S-5N mean) for La Nina and El Nino.
First layer V1 (T >= 26 C), second layer V2 (24 <= T < 26 C), water colder than 24 C blank; dotted lines mark the west, central and east
bands.  Reads mechanism_composite.npz (built by make_ws_figures.py 5).  Writes fig_layers_ws.png."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

HERE = _os.path.dirname(_os.path.abspath(__file__))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9.5})
c = np.load(f"{HERE}/mechanism_composite.npz", allow_pickle=True)
lon, depth = c["lon"], c["depth"]
cmap = ListedColormap(["#ffffff", "#7fb3d5", "#e67e22"])  # <24, 24-26, >=26
fig, axs = plt.subplots(2, 1, figsize=(7.0, 5.4), sharex=True)
for ax, T, title in (
    (axs[0], c["Tla"], "(a) La Niña composite (DJF)"),
    (axs[1], c["Tel"], "(b) El Niño composite (DJF)"),
):
    cls = np.where(T >= 26, 2, np.where(T >= 24, 1, 0)).astype(float)
    cls[np.isnan(T)] = np.nan
    ax.pcolormesh(lon, depth, cls, cmap=cmap, vmin=0, vmax=2, shading="auto")
    ax.contour(lon, depth, T, levels=[24, 26], colors="k", linewidths=[1.2, 1.2], linestyles=["-", "--"])
    for x in (200, 240):
        ax.axvline(x, color="gray", ls=":", lw=1)
    ax.set_ylim(250, 0)
    ax.set_xlim(150, 280)
    ax.set_ylabel("Depth (m)")
    ax.set_title(title, loc="left")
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
axs[0].legend(
    handles=[
        Patch(fc="#e67e22", label="first layer $V_1$ ($T\\geq26^\\circ$C)"),
        Patch(fc="#7fb3d5", label="second layer $V_2$ ($24\\leq T<26^\\circ$C)"),
        Patch(fc="white", ec="0.6", label="$T<24^\\circ$C"),
    ],
    loc="lower right",
    fontsize=8,
    framealpha=0.9,
)
fig.tight_layout()
fig.savefig(f"{HERE}/fig_layers_ws.png", dpi=300, bbox_inches="tight")
print("saved fig_layers_ws.png")
