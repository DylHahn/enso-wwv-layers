"""Figure 7 of the paper, what the split keeps.  (a) lag correlation (volume leads Nino 3.4 by the lag) for the four combinations of
temperature threshold (24 or 20 C) and western edge of the box (150E or 120E); (b) skill that V1+V2 or the conventional WWV of an earlier month adds to a
cross-validated hindcast of the DJF ONI from the Nino 3.4 anomaly of that month (persistence), with the 95% season-bootstrap interval for V1+V2
shaded (07_additional_analyses/T_hindcast.csv; V1 and V2 alone, and the persistence skill, are in the table and the text).
Encoding in (a): threshold = hue (24 C blue, 20 C vermillion) AND marker (circle, square); box = solid (150E) or dashed (120E).
Writes fig_leadlag_ws.png (color, used in the manuscript), fig_leadlag_ws_gray.png (grayscale-safe version), and vector files
fig_leadlag_ws.pdf / .eps / fig_leadlag_ws_gray.pdf.  The box-width sweep that was panel (b) is in 05_robustness/western_boundary_sweep.csv.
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
from paper_style import BLACK, MID, TH24, TH20, DPI, apply_style, panel_letters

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
HC = pd.read_csv(f"{RESULTS}/07_additional_analyses/T_hindcast.csv")
MON = {3: "Mar", 4: "Apr", 5: "May", 6: "Jun", 7: "Jul", 8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov"}
GRID = "#dcdcdc"


def draw(gray, stem):
    c24, c20 = (BLACK, MID) if gray else (TH24, TH20)
    fig, axs = plt.subplots(2, 1, figsize=(6.6, 8.2), gridspec_kw={"hspace": 0.62})
    ax = axs[0]
    style = {
        "V24_box150": (c24, "-", "o", "24°C, 150°E–80°W: the sum $V_1+V_2$"),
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
    ax.set_title("Lead–lag correlation with Niño 3.4")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=8)
    ax = axs[1]
    for key, col, ls, mk, lab in (
        ("sum", c24, "-", "o", "$V_1+V_2$ ($T\\geq24$°C, 150°E–80°W)"),
        ("WWV", c20, "--", "s", "conventional WWV ($T\\geq20$°C, 120°E–80°W)"),
    ):
        g = HC[HC.added == key].sort_values("predictor_month")
        if key == "sum":
            ax.fill_between(g.predictor_month, g.gain_ci_lo, g.gain_ci_hi, color=col, alpha=0.18, lw=0, zorder=1,
                            label="95% interval for $V_1+V_2$")
        ax.plot(g.predictor_month, g.gain_over_persistence, color=col, ls=ls, lw=1.6, marker=mk, ms=5, label=lab, zorder=3)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(list(MON))
    ax.set_xticklabels(list(MON.values()))
    ax.set_xlim(2.7, 11.3)
    ax.set_xlabel("Month of the predictors (target: following DJF ONI)")
    ax.set_ylabel("Skill added to persistence")
    ax.set_ylim(-0.2, 0.7)
    ax.set_yticks(np.arange(-0.2, 0.71, 0.1))
    ax.set_title("Cross-validated hindcast skill added to Niño 3.4 persistence")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", ncol=1, frameon=False, fontsize=8)
    fig.suptitle("Lead–lag correlation and hindcast skill of warm-water volume indices", fontsize=12, y=0.955)
    panel_letters(fig, zip(axs, "ab"))
    fig.savefig(f"{HERE}/{stem}.png", dpi=DPI, bbox_inches="tight")
    fig.savefig(f"{HERE}/{stem}.pdf", bbox_inches="tight")
    if not gray:
        fig.savefig(f"{HERE}/{stem}.eps", bbox_inches="tight")
    plt.close(fig)
    print("saved", stem)


draw(False, "fig_leadlag_ws")
draw(True, "fig_leadlag_ws_gray")
