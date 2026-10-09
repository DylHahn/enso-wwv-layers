"""Repeat of the main clustering with monthly anomalies instead of raw values (4 regions x 3 months x 2 layers); compares the sign of w_vol
and the cluster agreement (ARI).  Writes anomaly_reclustering.csv.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC
from sklearn.metrics import adjusted_rand_score

TS_PATH = RESULTS + "/01_volumes_composites/monthly_timeseries.csv"
OUT_DIR = RESULTS + "/05_robustness"

REGIONS = {
    "Nino1+2": INDEX_DIR + "/nina1.data",
    "Nino3": INDEX_DIR + "/nina3.data",
    "Nino3.4": INDEX_DIR + "/nina34.data",
    "Nino4": INDEX_DIR + "/nina4.data",
}
MONTHS = {12: "December", 1: "January", 2: "February"}
LAYERS = {"V1": "First", "V2": "Second"}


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


def cluster_and_svm(sub, sst_col, vol_col, seed=0):
    X = sub[[sst_col, vol_col]].values
    Xs = StandardScaler().fit_transform(X)
    km = KMeans(n_clusters=3, random_state=seed, n_init=10)
    raw_cluster = km.fit_predict(Xs)
    mean_sst = {c: sub.loc[raw_cluster == c, sst_col].mean() for c in np.unique(raw_cluster)}
    order_map = {old: new for new, old in enumerate(sorted(mean_sst, key=mean_sst.get))}
    cluster_ord = np.array([order_map[c] for c in raw_cluster])

    mask = np.isin(cluster_ord, [0, 2])
    y = np.where(cluster_ord[mask] == 0, -1, 1)
    svm = SVC(kernel="linear", C=1e6)
    svm.fit(Xs[mask], y)
    return cluster_ord, svm.coef_[0]


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])[["time", "V1", "V2"]]
    ts["cal_month"] = ts["time"].dt.month
    for col in ["V1", "V2"]:
        clim = ts.groupby("cal_month")[col].transform("mean")
        ts[f"{col}_anom"] = ts[col] - clim

    rows = []
    for region, url in REGIONS.items():
        sst = load_sst(url)
        sst["cal_month"] = sst["time"].dt.month
        clim = sst.groupby("cal_month")["SST"].transform("mean")
        sst["SST_anom"] = sst["SST"] - clim

        df = pd.merge(ts, sst, on="time", how="inner")
        df["year"] = df["time"].dt.year
        df["month"] = df["time"].dt.month

        for month, month_name in MONTHS.items():
            sub = df[df["month"] == month].reset_index(drop=True)
            for vcol, layer_name in LAYERS.items():
                cluster_raw, w_raw = cluster_and_svm(sub, "SST", vcol)
                cluster_anom, w_anom = cluster_and_svm(sub, "SST_anom", f"{vcol}_anom")
                ari = adjusted_rand_score(cluster_raw, cluster_anom)
                rows.append(
                    dict(
                        region=region,
                        month=month_name,
                        layer=layer_name,
                        w_raw_vol=w_raw[1],
                        w_anom_vol=w_anom[1],
                        sign_raw=np.sign(w_raw[1]),
                        sign_anom=np.sign(w_anom[1]),
                        sign_match=np.sign(w_raw[1]) == np.sign(w_anom[1]),
                        ari_raw_vs_anom_clusters=ari,
                    )
                )

    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/anomaly_reclustering.csv", index=False)
    print(out.to_string(index=False))

    print(
        f"\nSign match rate (raw vs anomaly SVM volume-coefficient sign): "
        f"{out['sign_match'].mean():.1%} ({out['sign_match'].sum()}/{len(out)})"
    )
    print(
        f"Mean ARI between raw-clustering and anomaly-clustering cluster assignments: "
        f"{out['ari_raw_vs_anom_clusters'].mean():.3f}"
    )

    mismatches = out[~out["sign_match"]]
    if len(mismatches):
        print("\nCases where the sign FLIPS between raw and anomaly versions:")
        print(mismatches.to_string(index=False))
    else:
        print("\nNo sign flips -- the opposite-sign pattern is identical under raw values and anomalies.")


if __name__ == "__main__":
    main()
