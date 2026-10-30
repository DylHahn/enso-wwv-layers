"""Figure 7, agreement of K = 3 clusters with the ONI categories:
(a) for one variable at a time (Nino R SST, V1, V2), the ARI of K-means and the best ARI reachable by cutting the same variable at two
    thresholds (07_additional_analyses/R_ari_ceiling.csv);
(b) gain in ARI from adding V1 or V2 of the same month to the region's SST, with 95% paired-bootstrap intervals
    (C2_own_region_ari_gain.csv for V1, P_lagged_v2_ari.csv at lead 0 for V2);
(c), (d) gain from adding V1 (c) or V2 (d) taken 0-6 months before the SST month (P_lagged_v1_ari.csv, P_lagged_v2_ari.csv).
Writes fig_ari_ws.png."""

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
from paper_style import V1C, V2LINE, TH24, DPI, apply_style

apply_style()
matplotlib.rcParams["hatch.color"] = "0.35"
HERE = _d
RA = f"{RESULTS}/07_additional_analyses"
REG = ["Nino1+2", "Nino3", "Nino3.4", "Nino4"]
NICE = ["Niño 1+2", "Niño 3", "Niño 3.4", "Niño 4"]
RC = pd.read_csv(f"{RA}/R_ari_ceiling.csv").set_index("feature")
C2 = pd.read_csv(f"{RA}/C2_own_region_ari_gain.csv")
C2 = C2[(C2.month == "DJF mean") & (C2.scheme == "per-month")].reset_index(drop=True)
P1 = pd.read_csv(f"{RA}/P_lagged_v1_ari.csv")
P2 = pd.read_csv(f"{RA}/P_lagged_v2_ari.csv")
G0 = P2[P2.lead_months == 0].set_index("region").loc[REG].reset_index()

fig = plt.figure(figsize=(7.2, 7.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1], height_ratios=[1, 0.9], hspace=0.75, wspace=0.32)

# (a) one variable at a time
ax = fig.add_subplot(gs[0, 0])
feats = [f"SST {r}" for r in REG] + ["V1", "V2"]
labs = NICE + ["$V_1$", "$V_2$"]
x = np.arange(len(feats))
ax.bar(x - 0.19, RC.loc[feats, "ARI_kmeans"], 0.36, color=TH24, edgecolor="k", lw=0.6, label="K-means")
ax.bar(
    x + 0.19,
    RC.loc[feats, "ARI_best_cut"],
    0.36,
    facecolor="white",
    edgecolor="k",
    lw=0.6,
    hatch="///",
    label="best two-threshold cut",
)
ax.axvline(3.5, color="0.6", lw=0.8, ls=":")
ax.set_xticks(x)
ax.set_xticklabels(labs, fontsize=7.5, rotation=30, ha="right")
ax.set_ylabel("ARI against ONI labels")
ax.set_ylim(0, 1.0)
ax.set_title("(a) One variable at a time", fontsize=9.5)
ax.grid(axis="y", alpha=0.3)
ax.set_axisbelow(True)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2, frameon=False, fontsize=7.5)

# (b) gain from adding V1 or V2 to the region's SST, same month
ax = fig.add_subplot(gs[0, 1])
xr = np.arange(4)
ax.axhline(0, color="k", lw=0.8)
ax.errorbar(
    xr - 0.12,
    C2["diff"],
    yerr=[C2["diff"] - C2.ci_lo, C2.ci_hi - C2["diff"]],
    fmt="o",
    color=V1C,
    capsize=3,
    label="$V_1$ added to the region's SST",
)
ax.errorbar(
    xr + 0.12,
    G0["gain"],
    yerr=[G0["gain"] - G0.ci_lo, G0.ci_hi - G0["gain"]],
    fmt="D",
    ms=5,
    color=V2LINE,
    capsize=3,
    label="$V_2$ added to the region's SST",
)
ax.set_xticks(xr)
ax.set_xticklabels(NICE, fontsize=7.5, rotation=30, ha="right")
ax.set_ylabel("ARI gain")
ax.set_ylim(-0.45, 0.5)
ax.set_title("(b) Gain, same month, with 95% interval", fontsize=9.5)
ax.grid(axis="y", alpha=0.3)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=1, frameon=False, fontsize=7.5)

# (c), (d) gain against the lead of the volume
cols = ("#E69F00", "#009E73", "#0072B2", "#CC79A7")
mks = ("o", "s", "D", "^")
for k, (P, nm) in enumerate(((P1, "$V_1$"), (P2, "$V_2$"))):
    ax = fig.add_subplot(gs[1, k])
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(3, color="0.5", ls=":", lw=1.0)
    for reg, nice, c, m in zip(REG, NICE, cols, mks):
        q = P[P.region == reg].sort_values("lead_months")
        ax.plot(q.lead_months, q["gain"], marker=m, color=c, lw=1.5, ms=4.5, label=nice)
    ax.set_xticks(range(7))
    ax.set_xlabel(f"Lead of {nm} before the SST month (months)", fontsize=8.5)
    ax.set_ylim(-0.4, 0.3)
    ax.grid(alpha=0.3)
    ax.set_title(f"({'cd'[k]}) Gain from adding {nm}, by lead", fontsize=9.5)
    if k == 0:
        ax.set_ylabel("ARI gain")
h, l = ax.get_legend_handles_labels()
fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=4, frameon=False)
fig.savefig(f"{HERE}/fig_ari_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_ari_ws.png")
