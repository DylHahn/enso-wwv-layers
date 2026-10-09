"""K-means with K = 3, 4, 5 (left to right) for December, first layer (top) and second layer (bottom),
for Nino 3.4, Nino 1+2 and Nino 4.  Same features and standardisation as the main analysis (Nino SST, layer volume in 1e14 m^3),
KMeans(random_state=0, n_init=10); clusters are ordered by mean SST (coldest first).  Strong El Nino (1982, 1997, 2015) and La Nina
(1988, 1998, 1999, 2007, 2010) years are labelled with the calendar year of the December point.
Usage: python make_fig_kmeans_k345.py   -> fig_kmeans_k345_Nino3.4.png, fig_kmeans_k345_Nino1+2.png, fig_kmeans_k345_Nino4.png (next to this script).
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import os, sys
import numpy as np, pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{ANALYSIS}/02_ari_vs_oni")
from run_circularity_check import load_sst, REGIONS

ts = pd.read_csv(f"{RESULTS}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[["time", "V1", "V2"]]
EL, LA = [1982, 1997, 2015], [1988, 1998, 1999, 2007, 2010]
PAL = [
    "#1f77b4",
    "#7f7f7f",
    "#d62728",
    "#2ca02c",
    "#9467bd",
]  # cold ... warm for K=3; extra clusters take the next colours
NICE = {"Nino1+2": "Niño 1+2", "Nino3.4": "Niño 3.4", "Nino4": "Niño 4"}
for region in NICE:
    df = ts.merge(load_sst(REGIONS[region]), on="time")
    df = df[df.time.dt.month == 12].reset_index(drop=True)
    df["year"] = df.time.dt.year
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.6), gridspec_kw={"hspace": 0.32, "wspace": 0.25})
    for i, L in enumerate(("V1", "V2")):
        X = np.c_[df.SST.values, df[L].values / 1e14]
        Z = StandardScaler().fit_transform(X)
        for j, K in enumerate((3, 4, 5)):
            ax = axs[i, j]
            cl = KMeans(n_clusters=K, random_state=0, n_init=10).fit_predict(Z)
            ms = {c: X[cl == c, 0].mean() for c in range(K)}
            rank = {c: r for r, c in enumerate(sorted(ms, key=ms.get))}
            for c in range(K):
                P = X[cl == c]
                ax.scatter(
                    P[:, 0],
                    P[:, 1],
                    s=30,
                    color=PAL[rank[c]] if K == 3 else plt.cm.coolwarm(rank[c] / (K - 1)),
                    alpha=0.9,
                    lw=0,
                )
            for yrs, mk in ((EL, "o"), (LA, "*")):
                for y in yrs:
                    r = np.where(df.year.values == y)[0]
                    if len(r):
                        r = r[0]
                        ax.scatter(
                            *X[r], s=90 if mk == "o" else 190, marker=mk, color="none", edgecolor="k", lw=1.2, zorder=4
                        )
                        ax.text(
                            X[r, 0],
                            X[r, 1],
                            f" {y}",
                            fontsize=8,
                            weight="bold",
                            zorder=5,
                            path_effects=[pe.withStroke(linewidth=2.2, foreground="white")],
                        )
            ax.set_title(f"K = {K}, {'first' if L == 'V1' else 'second'} layer", fontsize=11)
            ax.grid(alpha=0.3)
            ax.set_xlabel(f"{NICE[region]} index (°C)")
            ax.set_ylabel(
                ("Volume, $T\\geq26^\\circ$C" if L == "V1" else "Volume, $24^\\circ$C$\\leq T<26^\\circ$C")
                + r" ($10^{14}$ m$^3$)",
                fontsize=9,
            )
    fig.savefig(f"{HERE}/fig_kmeans_k345_{region}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("saved", region)
