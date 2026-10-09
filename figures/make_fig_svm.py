"""Clean replot of the Nino 3.4 K-means + linear-SVM figure (main-text Figure 4), in the style of the other
manuscript figures. Same procedure as results/05_robustness/seed_stability.py (K=3, clusters ordered by mean SST,
hard-margin linear SVM between coldest and warmest cluster, features standardised).
Run with the `enso` conda env:  python make_fig_svm.py [Nino3.4]   (region name optional; default Nino3.4)
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, sys
import numpy as np, pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.spatial import ConvexHull
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC
from adjustText import adjust_text
import matplotlib.patheffects as pe

SC = float(os.environ.get("FIGSCALE", "1"))
SUF = os.environ.get("FIGSUF", "")
HERE = os.path.dirname(os.path.abspath(__file__))
R = RESULTS + ""
sys.path.insert(0, f"{ANALYSIS}/02_ari_vs_oni")
from run_circularity_check import load_sst, REGIONS

region = sys.argv[1] if len(sys.argv) > 1 else "Nino3.4"
nice = {"Nino1+2": "Niño 1+2", "Nino3": "Niño 3", "Nino3.4": "Niño 3.4", "Nino4": "Niño 4"}[region]
out = {"Nino3.4": "fig_svm34.png", "Nino1+2": "fig_svm12.png", "Nino4": "fig_svm4.png", "Nino3": "fig_svm3.png"}[
    region
].replace(".png", SUF + ".png")

ts = pd.read_csv(f"{R}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[["time", "V1", "V2"]]
df = ts.merge(load_sst(REGIONS[region]), on="time")
df["year"] = df.time.dt.year
df["month"] = df.time.dt.month
EL, LA = {12: [1982, 1997, 2015], 1: [1983, 1998, 2016], 2: [1983, 1998, 2016]}, {
    12: [1988, 1998, 1999, 2007, 2010],
    1: [1989, 1999, 2000, 2008, 2011],
    2: [1989, 1999, 2000, 2008, 2011],
}
CL = ["#1f77b4", "#7f7f7f", "#d62728"]  # La Nina-like, Neutral, El Nino-like (matches Figs 2-3)
MON = {12: "December", 1: "January", 2: "February"}
LAYER = {"V1": "First Layer", "V2": "Second Layer"}
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 15,
        "axes.titlesize": 17,
        "axes.labelsize": 16,
        "xtick.labelsize": 14,
        "ytick.labelsize": 14,
    }
)
fig, axs = plt.subplots(3, 2, figsize=(15.5 * SC, 18.5 * SC), gridspec_kw={"hspace": 0.34, "wspace": 0.27})
panel = iter("abcdef")
for i, m in enumerate((12, 1, 2)):
    sub = df[df.month == m].reset_index(drop=True)
    for j, L in enumerate(("V1", "V2")):
        ax = axs[i, j]
        X = np.c_[sub.SST.values, sub[L].values / 1e14]
        sc = StandardScaler().fit(X)
        Z = sc.transform(X)
        cl = KMeans(n_clusters=3, random_state=0, n_init=10).fit_predict(Z)
        ms = {c: X[cl == c, 0].mean() for c in np.unique(cl)}
        om = {o: n for n, o in enumerate(sorted(ms, key=ms.get))}
        co = np.array([om[c] for c in cl])
        mk = np.isin(co, [0, 2])
        svm = SVC(kernel="linear", C=1e6).fit(Z[mk], np.where(co[mk] == 0, -1, 1))
        w, b = svm.coef_[0], svm.intercept_[0]
        # boundary in physical coordinates: w1*(x-mu1)/s1 + w2*(y-mu2)/s2 + b = c
        a1, a2 = w[0] / sc.scale_[0], w[1] / sc.scale_[1]
        c0 = b - w[0] * sc.mean_[0] / sc.scale_[0] - w[1] * sc.mean_[1] / sc.scale_[1]
        xr, yr = np.ptp(X[:, 0]), np.ptp(X[:, 1])
        xs = np.linspace(X[:, 0].min() - 0.3 * xr, X[:, 0].max() + 0.3 * xr, 50)
        for off, st, lw, colr in ((0, "-", 2.6, "k"), (1, "--", 1.8, "magenta"), (-1, "--", 1.8, "magenta")):
            ax.plot(xs, (off - c0 - a1 * xs) / a2, st, color=colr, lw=lw, zorder=3)
        for k in range(3):  # cluster hulls + points
            P = X[co == k]
            if len(P) >= 3:
                h = ConvexHull(P)
                ax.fill(P[h.vertices, 0], P[h.vertices, 1], color=CL[k], alpha=0.16, lw=0, zorder=1)
                ax.plot(
                    *np.append(P[h.vertices], P[h.vertices][:1], axis=0).T, color=CL[k], lw=1.2, alpha=0.6, zorder=1
                )
            ax.scatter(P[:, 0], P[:, 1], s=26 * SC, color=CL[k], alpha=0.85, zorder=2, lw=0)
        ax.scatter(
            X[svm_idx := np.where(mk)[0][svm.support_], 0],
            X[svm_idx, 1],
            s=190 * SC,
            facecolor="none",
            edgecolor="k",
            lw=1.6,
            zorder=4,
        )
        texts = []
        for yrs, mkr, colr in ((EL[m], "o", "#d62728"), (LA[m], "*", "#1f77b4")):
            for y in yrs:
                r = np.where(sub.year.values == y)[0]
                if len(r):
                    r = r[0]
                    ax.scatter(
                        X[r, 0],
                        X[r, 1],
                        s=(150 if mkr == "o" else 330) * SC,
                        marker=mkr,
                        color=colr,
                        edgecolor="k",
                        lw=1.5,
                        zorder=5,
                    )
                    texts.append(
                        ax.text(
                            X[r, 0],
                            X[r, 1],
                            str(y),
                            fontsize=11,
                            color=colr,
                            weight="bold",
                            zorder=6,
                            path_effects=[pe.withStroke(linewidth=3.2, foreground="white")],
                        )
                    )
        ax.set_xlim(X[:, 0].min() - 0.12 * xr, X[:, 0].max() + 0.22 * xr)  # room on the El Nino side for the labels
        ax.set_ylim(X[:, 1].min() - 0.18 * yr, X[:, 1].max() + 0.18 * yr)
        adjust_text(
            texts,
            ax=ax,
            expand=(2.0, 2.8),
            force_text=(0.9, 1.3),
            force_static=(0.6, 1.0),
            iter_lim=400,
            arrowprops=dict(arrowstyle="-", color="0.4", lw=0.8),
        )
        ax.set_title(f"({next(panel)}) {MON[m]}, {LAYER[L]}")
        ax.grid(alpha=0.3)
        ax.set_xlabel(f"{nice} Index (°C)")
        ax.set_ylabel(
            ("Volume, $T\\geq26^\\circ$C" if L == "V1" else "Volume, $24^\\circ$C$\\leq T<26^\\circ$C")
            + r" ($10^{14}$ m$^3$)",
            fontsize=14,
        )
        print(m, L, "w =", np.round(w, 3))
handles = [
    Line2D([], [], marker="o", ls="", color="#d62728", mec="k", ms=11, label="Strong El Niño year"),
    Line2D([], [], marker="*", ls="", color="#1f77b4", mec="k", ms=17, label="Strong La Niña year"),
    Line2D([], [], marker="o", ls="", mfc="none", mec="k", ms=13, label="Support vector"),
    Line2D([], [], color="k", lw=2.6, label="SVM decision boundary"),
    Line2D([], [], color="magenta", ls="--", lw=1.8, label="Margin"),
]
for c, n in zip(CL, ("La Niña-like cluster", "Neutral cluster", "El Niño-like cluster")):
    handles.append(Line2D([], [], marker="s", ls="", color=c, alpha=0.6, ms=12, label=n))
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=True, fontsize=13.5, bbox_to_anchor=(0.5, 0.012))
fig.savefig(f"{HERE}/{out}", dpi=150, bbox_inches="tight")
print("saved", out)
