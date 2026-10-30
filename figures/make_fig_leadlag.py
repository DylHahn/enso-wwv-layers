"""Figure 7 of the paper, what the split keeps.  (a) lag correlation (volume leads Nino 3.4 by the lag) for the four combinations of
temperature threshold (24 or 20 C) and western edge of the box (150E or 120E); (b) cross-validated hindcast skill of the DJF ONI from
predictors of an earlier month: Nino 3.4 persistence alone and with V1+V2 or the conventional WWV added, with the skill added by V1+V2
shaded (V1 and V2 alone are in the table and the text)
(07_additional_analyses/T_hindcast.csv); filled markers where the 95% season-bootstrap interval of the gain over persistence is above zero.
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
from paper_style import BLACK, MID, TH24, TH20, DPI, apply_style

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
    ax.set_title("(a) How far ahead each volume tracks Niño 3.4")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=8)
    ax.text(0.97, 0.96, "raw lead correlation\nis not forecast skill", transform=ax.transAxes, fontsize=7.5, va="top", ha="right",
            style="italic")
    ax = axs[1]
    hstyle = (
        ("persistence", BLACK, "-", None, "Niño 3.4 of that month alone (persistence)"),
        ("sum", c24, "-", "o", "Niño 3.4 + the sum $V_1+V_2$"),
        ("WWV", c20, "--", "s", "Niño 3.4 + conventional WWV"),
    )
    P = HC[HC.added == "persistence"].sort_values("predictor_month")
    S = HC[HC.added == "sum"].sort_values("predictor_month")
    ax.fill_between(P.predictor_month, P.skill.values, S.skill.values, color="0.75" if gray else "#cfe3f1", lw=0, zorder=1)
    ax.text(3.98, 0.215, "added by $V_1+V_2$", fontsize=8.5, ha="center", va="center", color="0.15", zorder=4)
    for key, col, ls, mk, lab in hstyle:
        g = HC[HC.added == key].sort_values("predictor_month")
        ax.plot(g.predictor_month, g.skill, color=col, ls=ls, lw=1.6, zorder=2)
        if mk is None:
            continue
        sig = g.gain_ci_lo > 0
        ax.scatter(g.predictor_month[~sig], g.skill[~sig], marker=mk, s=26, facecolor="white", edgecolor=col, lw=1.0, zorder=3)
        ax.scatter(g.predictor_month[sig], g.skill[sig], marker=mk, s=26, color=col, zorder=3)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(list(MON))
    ax.set_xticklabels(list(MON.values()))
    ax.set_xlim(2.7, 11.3)
    ax.set_xlabel("Month in which the predictors are measured")
    ax.set_ylabel("Skill in predicting the DJF ONI")
    ax.set_ylim(-0.2, 1.0)
    ax.set_yticks(np.arange(-0.2, 1.01, 0.2))
    ax.set_title("(b) Predicting the coming winter from an earlier month (cross-validated)")
    from matplotlib.lines import Line2D

    hb = [Line2D([], [], color=col, ls=ls, lw=1.6, marker=mk, ms=5, label=lab) for key, col, ls, mk, lab in hstyle]
    hb.append(Line2D([], [], ls="", marker="o", ms=5, mfc="white", mec="0.3", label="open marker: gain not significant"))
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(handles=hb, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=8)
    fig.suptitle("What the split keeps: the warm water still leads ENSO", fontsize=12, y=0.955)
    fig.savefig(f"{HERE}/{stem}.png", dpi=DPI, bbox_inches="tight")
    fig.savefig(f"{HERE}/{stem}.pdf", bbox_inches="tight")
    if not gray:
        fig.savefig(f"{HERE}/{stem}.eps", bbox_inches="tight")
    plt.close(fig)
    print("saved", stem)


draw(False, "fig_leadlag_ws")
draw(True, "fig_leadlag_ws_gray")
