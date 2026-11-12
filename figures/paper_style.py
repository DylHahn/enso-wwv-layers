"""Shared style for the figures of the paper: one font, one set of sizes, one palette, one set of conventions.
ENSO phases: El Nino red, La Nina blue, Neutral gray (brown in Figures 3 and 5, where Figure 3 shades each phase light, medium and dark for V1, V2 and their sum).  Layers: first layer V1 orange (solid fill), second layer V2 light blue (hatched fill).
Figure 7 separates the two temperature thresholds with an Okabe-Ito blue/vermillion pair and repeats the distinction with marker shape (circle, square) and line style, so that it also reads in grayscale.
The central band (160W-120W) is a pale yellow band bounded by dotted lines in every figure that shows the bands; the band names sit above
the top panel.  Legends sit outside the axes.  Longitude runs 150E to 80W (150-280 on the 0-360 axis), depth increases downward.
smooth_section() interpolates a longitude-depth section to a finer grid for display only."""

import numpy as np
import matplotlib
from scipy.ndimage import zoom

RED, BLUE, GRAY = "#d62728", "#1f77b4", "#7f7f7f"  # El Nino, La Nina, Neutral
V1C, V2C = "#e0761b", "#9ec5e0"  # first and second layer (fills)
V2LINE = "#2f6a96"  # second layer as a line colour (the fill colour is too light for lines)
CENTRAL = "#fff2b3"  # central-band shading
BLACK, MID = "#222222", "#8c8c8c"  # comparison series (grayscale)
TH24, TH20 = (
    "#0072B2",
    "#D55E00",
)  # Figure 7: 24 C threshold blue, 20 C threshold vermillion (Okabe-Ito, colorblind-safe)
DPI = 300
BANDS = ((150, 200, "West"), (200, 240, "Central"), (240, 280, "East"))


def apply_style():
    matplotlib.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.5,
            "axes.grid": False,
            "hatch.color": "#3b6f94",
            "hatch.linewidth": 0.6,
            "figure.dpi": 100,
        }
    )


def lon_ticks(ax):
    xt = [150, 180, 210, 240, 270]
    ax.set_xticks(xt)
    ax.set_xticklabels([f"{v}°E" if v < 180 else ("180°" if v == 180 else f"{360 - v}°W") for v in xt])


def mark_bands(axs, names_on=None):
    """Central band shading, dotted band boundaries, and band names above `names_on`."""
    for ax in axs:
        ax.axvspan(200, 240, color=CENTRAL, alpha=0.35, zorder=0.5, lw=0)
        for x in (200, 240):
            ax.axvline(x, color="k", ls=":", lw=1.1, zorder=5)
    if names_on is not None:
        for lo, hi, name in BANDS:
            names_on.annotate(
                name,
                xy=((lo + hi) / 2, 1.0),
                xycoords=("data", "axes fraction"),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=8.5,
                weight="bold",
                annotation_clip=False,
            )


def smooth_section(T, lon, depth, fac=5):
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
    Z = zoom(F, fac, order=3, mode="nearest")
    M = zoom(valid.astype(float), fac, order=1, mode="nearest") > 0.5
    zl = np.interp(np.linspace(0, lon.size - 1, Z.shape[1]), np.arange(lon.size), lon)
    zd = np.interp(np.linspace(0, d.size - 1, Z.shape[0]), np.arange(d.size), d)
    return zl, zd, np.where(M, Z, np.nan)


def panel_letters(fig, pairs, pad_pt=5, fontsize=11):
    """Label panels (a), (b), ... outside each panel: to the left of its y-axis label and tick labels, level with its title
    (or with the top of the frame when the panel has no title).  A panel cropped at its frame and labels then carries no
    letter.  pairs: iterable of (axes, letter).  Call after the layout is final and before saving with bbox_inches="tight"."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    pad = pad_pt * fig.dpi / 72.0
    for ax, letter in pairs:
        left = min(b.x0 for b in (ax.bbox, ax.yaxis.get_tightbbox(r)) if b is not None)
        if ax.title.get_text():
            tb = ax.title.get_window_extent(r)
            y, va = (tb.y0 + tb.y1) / 2, "center"
        else:
            y, va = ax.bbox.y1, "top"
        x, y = inv.transform((left - pad, y))
        fig.text(x, y, f"({letter})", ha="right", va=va, fontsize=fontsize, fontweight="bold")
