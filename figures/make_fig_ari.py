"""Figure of the ARI comparison with ONI labels: (a) ARI of SST-only and SST+V1 clustering by Nino region (DJF mean);
(b) gain from adding V1 with 95% paired-bootstrap intervals, to the region's own SST and to a baseline that already has Nino 3.4 SST.
Reads 07_additional_analyses/C2_own_region_ari_gain.csv and CD_ari_paired_bootstrap.csv.  Writes fig_ari_ws.png."""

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
from paper_style import GRAY, V1C, BLACK, RED, V1C as ORANGE, DPI, apply_style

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
regions = ["Niño 1+2", "Niño 3", "Niño 3.4", "Niño 4"]
x = np.arange(4)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1, 1.1]})
ax = axs[0]
ax.bar(x - 0.19, C2.ARI_second, 0.36, color=ORANGE, edgecolor="k", linewidth=0.6, label="SST only")
ax.bar(x + 0.19, C2.ARI_first, 0.36, color=RED, edgecolor="k", linewidth=0.6, hatch="///", label="SST and $V_1$")
ax.set_xticks(x)
ax.set_xticklabels(regions, fontsize=8)
ax.set_ylabel("ARI against ONI labels")
ax.set_ylim(0, 0.8)
ax.set_title("(a) Agreement with ONI states")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=False)
ax = axs[1]
ax.axhline(0, color="k", lw=0.8)
ax.errorbar(
    x - 0.12,
    C2["diff"],
    yerr=[C2["diff"] - C2.ci_lo, C2.ci_hi - C2["diff"]],
    fmt="o",
    color=RED,
    capsize=3,
    label="$V_1$ added to the region's SST",
)
order = {"(1+2, 3.4, V1) minus (1+2, 3.4)": 0, "(3, 3.4, V1) minus (3, 3.4)": 1, "(4, 3.4, V1) minus (4, 3.4)": 3}
cd = CD[CD.comparison.isin(order)].copy()
cd["x"] = cd.comparison.map(order)
ax.errorbar(
    cd.x + 0.12,
    cd["diff"],
    yerr=[cd["diff"] - cd.ci_lo, cd.ci_hi - cd["diff"]],
    fmt="s",
    color=ORANGE,
    capsize=3,
    label="$V_1$ added to the region's SST and Niño 3.4 SST",
)
ax.set_xticks(x)
ax.set_xticklabels(regions, fontsize=8)
ax.set_ylabel("ARI gain from adding $V_1$")
ax.set_title("(b) Gain and 95% bootstrap interval")
ax.set_ylim(-0.35, 0.6)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(f"{HERE}/fig_ari_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_ari_ws.png")
