"""Figure of the ARI comparison with ONI labels: (a) ARI of SST-only and SST+V1 clustering by Nino region (DJF mean);
(b) gain from adding V1 with 95% paired-bootstrap intervals, to the region's own SST and to a baseline that already has Nino 3.4 SST,
and with V1 taken 3 months before the SST month; (c) gain against the lead of V1 (0-6 months) for the four regions.
Reads 07_additional_analyses/C2_own_region_ari_gain.csv, CD_ari_paired_bootstrap.csv and P_lagged_v1_ari.csv.  Writes fig_ari_ws.png."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
_sys.path.insert(0, _d)
_r = _d
while not _os.path.exists(_os.path.join(_r, "repo_paths.py")) and _r != _os.path.dirname(_r):
    _r = _os.path.dirname(_r)
_sys.path.insert(0, _r)
from repo_paths import RESULTS
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from paper_style import GRAY, V1C, BLACK, TH24, TH20, DPI, apply_style

apply_style()
HERE = _d
RA = f"{RESULTS}/07_additional_analyses"
C2 = pd.read_csv(f"{RA}/C2_own_region_ari_gain.csv")
C2 = C2[(C2.month == "DJF mean") & (C2.scheme == "per-month")].reset_index(drop=True)
CD = pd.read_csv(f"{RA}/CD_ari_paired_bootstrap.csv")
CD = CD[
    (CD.month == "DJF mean")
    & (CD.scheme == "per-month")
    & (CD.analysis == "C")
    & ~CD.comparison.str.contains("existing")
]
P = pd.read_csv(f"{RA}/P_lagged_v1_ari.csv")
P3 = P[P.lead_months == 3].reset_index(drop=True)
regions = ["Niño 1+2", "Niño 3", "Niño 3.4", "Niño 4"]
x = np.arange(4)
fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.1], height_ratios=[1, 0.95], hspace=0.8, wspace=0.3)
axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
ax = axs[0]
ax.bar(x - 0.19, C2.ARI_second, 0.36, color=TH24, edgecolor="k", linewidth=0.6, label="SST only")
ax.bar(x + 0.19, C2.ARI_first, 0.36, color=TH20, edgecolor="k", linewidth=0.6, hatch="///", label="SST and $V_1$")
ax.set_xticks(x)
ax.set_xticklabels(regions, fontsize=8)
ax.set_ylabel("ARI against ONI labels")
ax.set_ylim(0, 0.8)
ax.set_title("(a) Agreement with ONI states")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=False)
ax = axs[1]
ax.axhline(0, color="k", lw=0.8)
ax.errorbar(
    x - 0.2,
    C2["diff"],
    yerr=[C2["diff"] - C2.ci_lo, C2.ci_hi - C2["diff"]],
    fmt="o",
    color=TH20,
    capsize=3,
    label="$V_1$ added to the region's SST",
)
order = {"(1+2, 3.4, V1) minus (1+2, 3.4)": 0, "(3, 3.4, V1) minus (3, 3.4)": 1, "(4, 3.4, V1) minus (4, 3.4)": 3}
cd = CD[CD.comparison.isin(order)].copy()
cd["x"] = cd.comparison.map(order)
ax.errorbar(
    cd.x,
    cd["diff"],
    yerr=[cd["diff"] - cd.ci_lo, cd.ci_hi - cd["diff"]],
    fmt="s",
    color=TH24,
    capsize=3,
    label="$V_1$ added to the region's SST and Niño 3.4 SST",
)
ax.errorbar(
    x + 0.2,
    P3["gain"],
    yerr=[P3["gain"] - P3.ci_lo, P3.ci_hi - P3["gain"]],
    fmt="^",
    color=BLACK,
    capsize=3,
    label="$V_1$ from 3 months earlier added to the region's SST",
)
ax.set_xticks(x)
ax.set_xticklabels(regions, fontsize=8)
ax.set_ylabel("ARI gain from adding $V_1$")
ax.set_title("(b) Gain and 95% bootstrap interval")
ax.set_ylim(-0.4, 0.6)
ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.14), ncol=1, frameon=False, fontsize=8)
ax = axs[2]
ax.axhline(0, color="k", lw=0.8)
ax.axvline(3, color="0.5", ls=":", lw=1.0)
for (reg, nice), col, mk in zip(
    (("Nino1+2", "Niño 1+2"), ("Nino3", "Niño 3"), ("Nino3.4", "Niño 3.4"), ("Nino4", "Niño 4")),
    ("#E69F00", "#009E73", "#0072B2", "#CC79A7"),
    ("o", "s", "D", "^"),
):
    q = P[P.region == reg].sort_values("lead_months")
    ax.plot(q.lead_months, q["gain"], marker=mk, color=col, lw=1.6, ms=5, label=nice)
ax.set_xticks(range(7))
ax.set_xlabel("Lead of $V_1$ before the SST month (months)")
ax.set_ylabel("ARI gain from adding $V_1$")
ax.set_ylim(-0.35, 0.3)
ax.set_title("(c) Gain from adding $V_1$ to the region's SST, by lead of $V_1$")
ax.grid(alpha=0.3)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, frameon=False)
fig.savefig(f"{HERE}/fig_ari_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_ari_ws.png")
