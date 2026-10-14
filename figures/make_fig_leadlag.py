"""Figure of the lead-lag comparison with Nino 3.4: (a) lag correlation (volume leads Nino 3.4 by the lag) for the four combinations of
temperature threshold (24 or 20 C) and western edge of the box (150E or 120E); (b) best lead correlation and the partial correlation beyond
persistence at a 3-month lead as the western edge of the box moves from 120E to 170E.  Reads the monthly series in results/ and
05_robustness/western_boundary_sweep.csv.  Writes fig_leadlag_ws.png."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, ANALYSIS
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

_sys.path.insert(0, f"{ANALYSIS}/07_additional_analyses")
from common import load_sst

HERE = _os.path.dirname(_os.path.abspath(__file__))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9.5})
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
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))
ax = axs[0]
style = {
    "V24_box150": ("#c0392b", "-", "24°C, 150°E–80°W"),
    "V20_box150": ("#2980b9", "-", "20°C, 150°E–80°W"),
    "V24_box120": ("#c0392b", "--", "24°C, 120°E–80°W"),
    "V20_box120": ("#2980b9", "--", "20°C, 120°E–80°W (conventional)"),
}
for s, (col, ls, lab) in style.items():
    x = df[s + "_a"].values
    r = [np.corrcoef(x[: n - l], y[l:])[0, 1] for l in lags]
    ax.plot(lags, r, color=col, ls=ls, lw=1.8, label=lab)
ax.set_xlabel("Lag (months); volume leads Niño 3.4")
ax.set_ylabel("Correlation with Niño 3.4")
ax.set_title("(a) Lead–lag correlation", loc="left")
ax.legend(fontsize=7.2, loc="upper right", frameon=False)
ax.grid(alpha=0.3)
ax = axs[1]
WB = pd.read_csv(f"{RESULTS}/05_robustness/western_boundary_sweep.csv")
WB = WB[WB.period == "full"]
for s, col, lab in (("V24", "#c0392b", "24°C"), ("V20", "#2980b9", "20°C")):
    g = WB[WB.series == s].sort_values("west_boundary")
    ax.plot(g.west_boundary, g.best_lead_r, color=col, ls="-", lw=1.8, label=f"{lab}: best lead correlation")
    ax.plot(g.west_boundary, g.partial_corr_tau3, color=col, ls=":", lw=1.8, label=f"{lab}: partial, 3-month lead")
ax.set_xlabel("Western edge of the box (°E)")
ax.set_ylabel("Correlation")
ax.set_title("(b) Box width", loc="left")
ax.legend(fontsize=7.2, loc="upper left", frameon=False)
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(f"{HERE}/fig_leadlag_ws.png", dpi=300, bbox_inches="tight")
print("saved fig_leadlag_ws.png")
