"""Task 2 (enso_revision_plan.md): for each Nino index x month, compare K=3
clusterings on 5 feature sets -- (a) SST only, (b) (SST,V1), (c) (SST,V2),
(d) (V1,V2) with no SST, (e) (SST,V1,V2) -- scored against ONI-based labels
(adjusted Rand index) and by silhouette score.

Question: do the volumes add information beyond SST? Does (d) alone recover
ENSO states?

Reuses results/task1_relabeling/monthly_timeseries.csv for V1/V2 (volumes
are one shared basin-wide quantity, confirmed in results/audit.md -- only
the paired SST differs by region) and results/task3_labels/oni_djf_labels.csv
for labels.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score

TS_PATH = RESULTS + "/task1_relabeling/monthly_timeseries.csv"
LABELS_PATH = RESULTS + "/task3_labels/oni_djf_labels.csv"
OUT_DIR = RESULTS + "/task2_circularity"

REGIONS = {
    "Nino1+2": INDEX_DIR + "/nina1.data",
    "Nino3": INDEX_DIR + "/nina3.data",
    "Nino3.4": INDEX_DIR + "/nina34.data",
    "Nino4": INDEX_DIR + "/nina4.data",
}

MONTH_NAMES = {12: "December", 1: "January", 2: "February"}

FEATURE_SETS = {
    "(a) SST only": ["SST"],
    "(b) SST, V1": ["SST", "V1"],
    "(c) SST, V2": ["SST", "V2"],
    "(d) V1, V2 (no SST)": ["V1", "V2"],
    "(e) SST, V1, V2": ["SST", "V1", "V2"],
}

CATEGORY_CODE = {"La Nina": 0, "Neutral": 1, "El Nino": 2}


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
    labels = pd.read_csv(LABELS_PATH)

    rows = []
    for region, url in REGIONS.items():
        print(f"Loading SST for {region}...")
        sst = load_sst(url)
        df = pd.merge(ts, sst, on="time", how="inner")
        df["year"] = df["time"].dt.year
        df["month"] = df["time"].dt.month

        for month in [12, 1, 2]:
            sub = df[df["month"] == month].copy()
            sub["jf_year"] = np.where(month == 12, sub["year"] + 1, sub["year"])
            sub = sub.merge(labels[["jf_year", "category"]], on="jf_year", how="inner")
            sub["cat_code"] = sub["category"].map(CATEGORY_CODE)

            for fname, cols in FEATURE_SETS.items():
                X = sub[cols].values
                Xs = StandardScaler().fit_transform(X)
                km = KMeans(n_clusters=3, random_state=0, n_init=10)
                cluster = km.fit_predict(Xs)

                ari = adjusted_rand_score(sub["cat_code"].values, cluster)
                sil = silhouette_score(Xs, cluster) if len(np.unique(cluster)) > 1 else np.nan

                rows.append(dict(region=region, month=MONTH_NAMES[month],
                                  feature_set=fname, n=len(sub),
                                  ARI=ari, silhouette=sil))

    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/circularity_results.csv", index=False)
    print(out.to_string(index=False))

    # summary: mean ARI / silhouette per feature set, across all 12 region x month combos
    summary = out.groupby("feature_set")[["ARI", "silhouette"]].agg(["mean", "std"])
    summary.to_csv(f"{OUT_DIR}/circularity_summary.csv")
    print("\n=== Mean across all 12 region x month combinations ===")
    print(summary.to_string())


if __name__ == "__main__":
    main()
