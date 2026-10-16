"""Figure 7 of the paper: lead-lag comparison with Nino 3.4.  (a) lag correlation (volume leads Nino 3.4 by the lag) for the four
combinations of temperature threshold (24 or 20 C) and western edge of the box (150E or 120E); (b) best lead correlation (solid) and the
partial correlation beyond persistence at a 3-month lead (dotted) as the western edge of the box moves from 120E to 170E.
Encoding: threshold = hue (24 C blue, 20 C vermillion) AND marker (circle, square); box = solid (150E) or dashed (120E); in (b) raw = solid,
partial = dotted.  Writes fig_leadlag_ws.png (color, used in the manuscript), fig_leadlag_ws_gray.png (grayscale-safe version), and vector
files fig_leadlag_ws.pdf / .eps / fig_leadlag_ws_gray.pdf.  Reads the monthly series in results/ and 05_robustness/western_boundary_sweep.csv.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
_sys.path.insert(0, _d)
_r = _d
while not _os.path.exists(_os.path.join(_r, "repo_paths.py")) and _r != _os.path.dirname(_r):
    _r = _os.path.dirname(_r)
_sys.path.insert(0, _r)
from repo_paths import RESULTS, ANALYSIS
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from paper_style import BLACK, MID, RED, V1C as ORANGE, DPI, apply_style

_sys.path.insert(0, f"{ANALYSIS}/07_additional_analyses")
from common import load_sst

apply_style()
HERE = _d
ts = pd.read_csv(f"{RESULTS}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[
    ["time", "V_total24", "V20"]
].rename(columns={"V_total24": "V24_box150", "V20": "V20_box150"})
w = pd.read_csv(f"{RESULTS}/04_lead_lag/conventional_wwv_monthly.csv", parse_dates=["time"]).rename(
    columns={"WWV_conventional": "V20_box120"}
)
b120 = pd.read_csv(f"{RESULTS}/04_lead_lag/box120_extras_monthly.csv", parse_dates=["time"])
df = (
    ts.merge(w, on="time")
    .merge(b120, on="time")
    .merge(load_sst("Nino3.4"), on="time")
    .sort_values("time")
    .reset_index(drop=True)
)
for c in ("V24_box150", "V20_box150", "V24_box120", "V20_box120", "SST"):
    df[c + "_a"] = df[c] - df[c].groupby(df.time.dt.month).transform("mean")
y = df["SST_a"].values
n = len(y)
lags = np.arange(0, 13)
WB = pd.read_csv(f"{RESULTS}/05_robustness/western_boundary_sweep.csv")
WB = WB[WB.period == "full"]
GRID = "#dcdcdc"


def draw(gray, stem):
    c24, c20 = (BLACK, MID) if gray else (RED, ORANGE)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
    ax = axs[0]
    style = {
        "V24_box150": (c24, "-", "o", "24°C, 150°E–80°W"),
        "V20_box150": (c20, "-", "s", "20°C, 150°E–80°W"),
        "V24_box120": (c24, "--", "o", "24°C, 120°E–80°W"),
        "V20_box120": (c20, "--", "s", "20°C, 120°E–80°W (conventional)"),
    }
    for s, (col, ls, mk, lab) in style.items():
        x = df[s + "_a"].values
        ax.plot(
            lags,
            [np.corrcoef(x[: n - l], y[l:])[0, 1] for l in lags],
            color=col,
            ls=ls,
            lw=1.4,
            marker=mk,
            ms=3.5,
            markevery=2,
            label=lab,
        )
    ax.set_xlabel("Lag (months); volume leads Niño 3.4")
    ax.set_ylabel("Correlation with Niño 3.4")
    ax.set_title("(a) Lead–lag correlation")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, frameon=False, fontsize=8)
    ax = axs[1]
    for s, col, mk, lab in (("V24", c24, "o", "24°C"), ("V20", c20, "s", "20°C")):
        g = WB[WB.series == s].sort_values("west_boundary")
        ax.plot(
            g.west_boundary,
            g.best_lead_r,
            color=col,
            ls="-",
            lw=1.4,
            marker=mk,
            ms=3.5,
            markevery=2,
            label=f"{lab}: best lead correlation",
        )
        ax.plot(
            g.west_boundary,
            g.partial_corr_tau3,
            color=col,
            ls=":",
            lw=1.6,
            marker=mk,
            ms=3.5,
            markevery=2,
            label=f"{lab}: partial, 3-month lead",
        )
    ax.set_xlabel("Western edge of the box (°E)")
    ax.set_ylabel("Correlation")
    ax.set_title("(b) Box width")
    ax.text(
        0.03,
        0.96,
        "raw lead correlation is not forecast skill",
        transform=ax.transAxes,
        fontsize=7.5,
        va="top",
        style="italic",
    )
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{HERE}/{stem}.png", dpi=DPI, bbox_inches="tight")
    fig.savefig(f"{HERE}/{stem}.pdf", bbox_inches="tight")
    if not gray:
        fig.savefig(f"{HERE}/{stem}.eps", bbox_inches="tight")
    plt.close(fig)
    print("saved", stem)


draw(False, "fig_leadlag_ws")
draw(True, "fig_leadlag_ws_gray")
