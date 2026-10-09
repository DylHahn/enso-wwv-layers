"""EXPLORATORY (not used in the paper).  K=3 (SST, V1) and (SST, V2) scatter for Nino 3 and Nino 4 with El Nino points split EP/CP, and a
check of whether the K=4/5 sub-clusters line up with EP/CP.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans

TS_PATH = RESULTS + "/01_volumes_composites/monthly_timeseries.csv"
EP_CP_PATH = RESULTS + "/exploratory/oni_ep_cp_labels.csv"
OUT_DIR = RESULTS + "/exploratory"

REGIONS = {
    "Nino3": INDEX_DIR + "/nina3.data",
    "Nino4": INDEX_DIR + "/nina4.data",
}


def load_sst(url):
    raw = pd.read_csv(url, sep=r"\s+", header=None, skiprows=1)
    times, vals = [], []
    for i in range(len(raw)):
        try:
            year = int(raw.loc[i, 0])
        except ValueError:
            continue
        if year < 1980 or year > 2023:
            continue
        for month in range(1, 13):
            try:
                val = float(raw.loc[i, month])
            except (TypeError, ValueError):
                continue
            if val < -90:
                continue
            times.append(pd.Timestamp(year, month, 1))
            vals.append(val)
    return pd.DataFrame({"time": times, "SST": vals})


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])[["time", "V1", "V2"]]
    ep_cp = pd.read_csv(EP_CP_PATH)

    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    k45_lines = []

    for col_idx, (region, url) in enumerate(REGIONS.items()):
        sst = load_sst(url)
        df = pd.merge(ts, sst, on="time", how="inner")
        df["year"] = df["time"].dt.year
        dec = df[df["time"].dt.month == 12].copy()
        dec["jf_year"] = dec["year"] + 1
        dec = dec.merge(ep_cp[["jf_year", "category", "ep_cp"]], on="jf_year", how="left")

        for row_idx, (vcol, vlabel) in enumerate([("V1", "V1 (>=26C)"), ("V2", "V2 (24-26C)")]):
            ax = axes[row_idx, col_idx]
            neutral = dec[dec["category"] == "Neutral"]
            lanina = dec[dec["category"] == "La Nina"]
            ep = dec[dec["ep_cp"] == "EP"]
            cp = dec[dec["ep_cp"] == "CP"]

            ax.scatter(neutral["SST"], neutral[vcol], color="gray", s=40, label="Neutral", zorder=2)
            ax.scatter(
                lanina["SST"],
                lanina[vcol],
                color="blue",
                marker="*",
                s=130,
                edgecolors="black",
                linewidths=0.8,
                label="La Nina",
                zorder=3,
            )
            ax.scatter(
                cp["SST"],
                cp[vcol],
                color="orange",
                marker="^",
                s=110,
                edgecolors="black",
                linewidths=0.8,
                label="El Nino - CP",
                zorder=4,
            )
            ax.scatter(
                ep["SST"],
                ep[vcol],
                color="red",
                marker="o",
                s=110,
                edgecolors="black",
                linewidths=0.8,
                label="El Nino - EP",
                zorder=4,
            )

            for _, r in pd.concat([ep, cp]).iterrows():
                ax.annotate(
                    str(int(r["year"])), (r["SST"], r[vcol]), fontsize=7, xytext=(4, 4), textcoords="offset points"
                )

            ax.set_title(f"December, {region}: SST vs {vlabel}")
            ax.set_xlabel(f"{region} Index (°C)")
            ax.set_ylabel(vlabel)
            ax.grid(alpha=0.3)
            if row_idx == 0 and col_idx == 0:
                ax.legend(fontsize=8)

        # --- K=4/5 alignment check: does the extra cluster track EP/CP? ---
        for K in [4, 5]:
            for vcol in ["V1", "V2"]:
                X = dec[["SST", vcol]].values
                Xs = StandardScaler().fit_transform(X)
                km = KMeans(n_clusters=K, random_state=0, n_init=10)
                cluster = km.fit_predict(Xs)
                dec[f"cluster_K{K}_{vcol}"] = cluster

                # restrict to El Nino years, see how EP vs CP years split across clusters
                el_nino_rows = dec[dec["category"] == "El Nino"]
                tab = el_nino_rows.groupby([f"cluster_K{K}_{vcol}", "ep_cp"]).size().unstack(fill_value=0)
                line = f"{region}, {vcol}, K={K}:\n{tab.to_string()}\n"
                k45_lines.append(line)
                print(line)

    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/ep_cp_scatter_nino3_nino4.png", dpi=150, bbox_inches="tight")
    print(f"Saved scatter figure to {OUT_DIR}/ep_cp_scatter_nino3_nino4.png")

    with open(f"{OUT_DIR}/k45_ep_cp_alignment.txt", "w") as f:
        f.write("\n".join(k45_lines))
    print(f"Saved K=4/5 alignment check to {OUT_DIR}/k45_ep_cp_alignment.txt")


if __name__ == "__main__":
    main()
