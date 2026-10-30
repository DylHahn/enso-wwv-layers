"""Figure 8, each layer volume compared with a single volume (07_additional_analyses/analysis_T_split_adds.py); three panels stacked,
each with its own legend, under an overall title.  Series: V1 alone (T >= 26 C), V2 alone (24 <= T < 26 C), their sum V1+V2 (T >= 24 C) and
the conventional WWV (T >= 20 C, 120E-80W), in the Okabe-Ito palette (sum blue and WWV vermillion as in Figure 7).
(a) K-means on volumes only, ARI against the ONI categories for the volume taken 0-7 months before the DJF month (T_kmeans_by_lead.csv;
    the paired bootstrap intervals quoted in the text are in T_kmeans_paired.csv);
(b) correlation with the Nino 3.4 anomaly against lead (T_leadlag.csv); V2 is negative because it varies opposite to Nino 3.4;
(c) cross-validated skill for the cold-tongue (N_CT) and warm-pool (N_WP) indices of Ren and Jin (2011), with 95% bootstrap intervals
    (T_enso_type_skill.csv).
Writes fig_split_ws.png."""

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
from paper_style import TH24, TH20, DPI, apply_style

apply_style()
HERE = _d
RA = f"{RESULTS}/07_additional_analyses"
K = pd.read_csv(f"{RA}/T_kmeans_by_lead.csv")
LL = pd.read_csv(f"{RA}/T_leadlag.csv")
ET = pd.read_csv(f"{RA}/T_enso_type_skill.csv")
ORDER = ("V1", "V2", "sum", "WWV")
STY = {
    "V1": dict(color="#CC79A7", marker="o", ls="-", lw=1.8),
    "V2": dict(color="#009E73", marker="D", ls="-", lw=1.8),
    "sum": dict(color=TH24, marker="s", ls="--", lw=1.5),
    "WWV": dict(color=TH20, marker="^", ls=":", lw=1.6),
}
LAB = {
    "V1": "$V_1$ ($T\\geq26$°C)",
    "V2": "$V_2$ ($24\\leq T<26$°C)",
    "sum": "$V_1+V_2$ ($T\\geq24$°C)",
    "WWV": "conventional WWV ($T\\geq20$°C)",
}

fig, axs = plt.subplots(3, 1, figsize=(7.2, 9.6), gridspec_kw={"hspace": 0.5})
fig.subplots_adjust(top=0.925)
ax = axs[0]
for f in ORDER:
    q = K[K.feature == f].sort_values("lead_months")
    ax.plot(q.lead_months, q.ARI, ms=5, label=LAB[f], **STY[f])
ax.set_xticks(range(8))
ax.set_xlabel("Lead of the volume before DJF (months)")
ax.set_ylabel("ARI with DJF ONI phase")
ax.set_ylim(0, 0.5)
ax.set_yticks(np.arange(0, 0.51, 0.1))
ax.grid(alpha=0.3)
ax.legend(loc="upper right", fontsize=8, frameon=False)
ax.set_title("(a) K-means classification of DJF ENSO phase from one volume", fontsize=10)

ax = axs[1]
for f in ORDER:
    q = LL[LL.series == f].sort_values("lag_months")
    ax.plot(q.lag_months, q.r, ms=4.5, label=LAB[f], **STY[f])
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(range(0, 13))
ax.set_xlabel("Lag (months); volume leads Niño 3.4")
ax.set_ylabel("Correlation with Niño 3.4")
ax.set_ylim(-1, 1)
ax.set_yticks(np.arange(-1, 1.01, 0.25))
ax.grid(alpha=0.3)
ax.legend(loc="lower right", ncol=2, fontsize=8, frameon=False)
ax.set_title("(b) Lead–lag correlation with Niño 3.4", fontsize=10)

ax = axs[2]
x = np.arange(2)
w = 0.2
for k, f in enumerate(ORDER):
    q = ET[ET.predictor == f].set_index("target").loc[["NCT", "NWP"]]
    xs = x + (k - 1.5) * w
    ax.bar(xs, q.skill, w, color=STY[f]["color"], lw=0, label=LAB[f])
    ax.errorbar(xs, q.skill, yerr=[q.skill - q.ci_lo, q.ci_hi - q.skill], fmt="none", ecolor="k", capsize=2, lw=0.8)
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels(["$N_{CT}=N_3-\\alpha N_4$, cold tongue (eastern Pacific)\nNiño 3: 5°S–5°N, 150°W–90°W",
                    "$N_{WP}=N_4-\\alpha N_3$, warm pool (central Pacific)\nNiño 4: 5°S–5°N, 160°E–150°W"], fontsize=8.5)
ax.set_ylabel("Cross-validated skill")
ax.set_ylim(-0.4, 1.2)
ax.set_yticks(np.arange(-0.4, 1.21, 0.2))
ax.grid(axis="y", alpha=0.3)
ax.set_axisbelow(True)
ax.legend(loc="upper center", ncol=2, fontsize=8, frameon=False)
ax.set_title("(c) Cross-validated skill for DJF ENSO-type indices", fontsize=10)
fig.suptitle("Individual layer volumes compared with integrated warm-water volumes", fontsize=12)
fig.savefig(f"{HERE}/fig_split_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_split_ws.png")
