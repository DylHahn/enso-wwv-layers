"""Figure 8, what the layer split adds over a single volume (07_additional_analyses/analysis_T_split_adds.py); three panels stacked,
each with its own legend, under an overall title:
(a) K-means on volumes only, ARI against the ONI categories for the volume taken 0-7 months before the DJF month, for (V1, V2), V1+V2 and
    the conventional WWV (T_kmeans_by_lead.csv; the paired bootstrap intervals quoted in the text are in T_kmeans_paired.csv);
(b) correlation with the Nino 3.4 anomaly against lead for the contrast z(V1) - z(V2), the sum V1+V2 and the conventional WWV (T_leadlag.csv);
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
matplotlib.rcParams["hatch.color"] = "0.35"
HERE = _d
RA = f"{RESULTS}/07_additional_analyses"
K = pd.read_csv(f"{RA}/T_kmeans_by_lead.csv")
LL = pd.read_csv(f"{RA}/T_leadlag.csv")
ET = pd.read_csv(f"{RA}/T_enso_type_skill.csv")
SPLIT = "#7b3294"  # the split (purple); one number V1+V2 blue and conventional WWV vermillion, as in Figure 7
STY = {
    "split": dict(color=SPLIT, marker="o", ls="-", lw=1.9),
    "sum": dict(color=TH24, marker="s", ls="--", lw=1.5),
    "WWV": dict(color=TH20, marker="^", ls=":", lw=1.6),
}

fig, axs = plt.subplots(3, 1, figsize=(7.2, 9.6), gridspec_kw={"hspace": 0.5})
fig.subplots_adjust(top=0.925)
LAB = {
    "split": "split: $V_1$ and $V_2$ as two inputs",
    "sum": "the sum $V_1+V_2$ (one number)",
    "WWV": "conventional WWV (one number)",
}
ax = axs[0]
for f in ("split", "sum", "WWV"):
    q = K[K.feature == f].sort_values("lead_months")
    ax.plot(q.lead_months, q.ARI, ms=5, label=LAB[f], **STY[f])
ax.set_xticks(range(8))
ax.set_xlabel("Months before the winter month that the volumes are taken")
ax.set_ylabel("Agreement with ONI categories (ARI)")
ax.set_ylim(0, 0.5)
ax.set_yticks(np.arange(0, 0.51, 0.1))
ax.grid(alpha=0.3)
ax.legend(loc="upper right", fontsize=8, frameon=False)
ax.set_title("(a) Sorting winters into El Niño, neutral and La Niña from volumes alone", fontsize=9.5)

ax = axs[1]
for f, s_, lab in (
    ("contrast", "split", "split: contrast $z(V_1)-z(V_2)$, warm minus cool layer"),
    ("sum", "sum", LAB["sum"]),
    ("WWV", "WWV", LAB["WWV"]),
):
    q = LL[LL.series == f].sort_values("lag_months")
    ax.plot(q.lag_months, q.r, ms=4.5, label=lab, **STY[s_])
ax.set_xticks(range(0, 13))
ax.set_xlabel("Months by which the volume leads Niño 3.4")
ax.set_ylabel("Correlation with Niño 3.4")
ax.set_ylim(0, 1)
ax.set_yticks(np.arange(0, 1.01, 0.2))
ax.grid(alpha=0.3)
ax.legend(loc="upper right", fontsize=8, frameon=False)
ax.set_title("(b) Timing: in step with Niño 3.4 (contrast) or ahead of it (sum, WWV)", fontsize=9.5)

ax = axs[2]
x = np.arange(2)
w = 0.26
for k, (f, h) in enumerate((("split", None), ("sum", "///"), ("WWV", "xx"))):
    q = ET[ET.predictor == f].set_index("target").loc[["NCT", "NWP"]]
    c = STY[f]["color"]
    ax.bar(x + (k - 1) * w, q.skill, w, color=c if h is None else "white", edgecolor=c, hatch=h, lw=1.2, label=LAB[f])
    ax.errorbar(x + (k - 1) * w, q.skill, yerr=[q.skill - q.ci_lo, q.ci_hi - q.skill], fmt="none", ecolor="k", capsize=2, lw=0.8)
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels(["cold-tongue index $N_{CT}$\n(eastern-Pacific warming)", "warm-pool index $N_{WP}$\n(central-Pacific warming)"],
                   fontsize=8.5)
ax.set_ylabel("Cross-validated skill")
ax.set_ylim(-0.4, 1.3)
ax.set_yticks(np.arange(-0.4, 1.21, 0.2))
ax.grid(axis="y", alpha=0.3)
ax.set_axisbelow(True)
ax.legend(loc="upper center", ncol=2, fontsize=8, frameon=False)
ax.set_title("(c) Explaining eastern- and central-Pacific ENSO (Ren and Jin 2011 indices)", fontsize=9.5)
fig.suptitle("What the split adds over a single volume", fontsize=12)
fig.savefig(f"{HERE}/fig_split_ws.png", dpi=DPI, bbox_inches="tight")
print("saved fig_split_ws.png")
