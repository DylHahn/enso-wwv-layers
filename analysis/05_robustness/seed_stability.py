"""Seed stability of K=3 K-means + linear SVM: 4 regions x 3 months x 2 layers, 50 random seeds.  Reports how often each year changes cluster
(seed_stability_flip_rates.csv) and the range of the SVM normal vector (seed_stability_w_ranges.csv).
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
N_SEEDS = 50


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


def run_one(sub_df, vcol, seed):
    X = sub_df[["SST", vcol]].values
    scaler = StandardScaler()
    Xs = scaler.fit_transform(X)
    km = KMeans(n_clusters=3, random_state=seed, n_init=10)
    raw_cluster = km.fit_predict(Xs)
    mean_sst = {c: sub_df.loc[raw_cluster == c, "SST"].mean() for c in np.unique(raw_cluster)}
    order_map = {old: new for new, old in enumerate(sorted(mean_sst, key=mean_sst.get))}
    cluster_ord = np.array([order_map[c] for c in raw_cluster])

    mask = np.isin(cluster_ord, [0, 2])
    y = np.where(cluster_ord[mask] == 0, -1, 1)
    svm = SVC(kernel="linear", C=1e6)
    svm.fit(Xs[mask], y)
    w = svm.coef_[0]
    return cluster_ord, w


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])[["time", "V1", "V2"]]

    flip_rows = []
    wrange_rows = []
    target_w_range = None  # Nino3.4, December, V1 -- the specific case to explain

    for region, url in REGIONS.items():
        sst = load_sst(url)
        df = pd.merge(ts, sst, on="time", how="inner")
        df["year"] = df["time"].dt.year
        df["month"] = df["time"].dt.month

        for month, month_name in MONTHS.items():
            sub = df[df["month"] == month].reset_index(drop=True)
            for vcol, layer_name in LAYERS.items():
                cluster_runs = np.zeros((N_SEEDS, len(sub)), dtype=int)
                w_runs = np.zeros((N_SEEDS, 2))
                for seed in range(N_SEEDS):
                    cluster_ord, w = run_one(sub, vcol, seed)
                    cluster_runs[seed] = cluster_ord
                    w_runs[seed] = w

                # per-year flip rate: fraction of seeds disagreeing with the mode
                modes = stats_mode_per_column(cluster_runs)
                flip_rate = (cluster_runs != modes[None, :]).mean(axis=0)
                for i, yr in enumerate(sub["year"].values):
                    flip_rows.append(
                        dict(region=region, month=month_name, layer=layer_name, year=int(yr), flip_rate=flip_rate[i])
                    )

                w0_min, w0_max = w_runs[:, 0].min(), w_runs[:, 0].max()
                w1_min, w1_max = w_runs[:, 1].min(), w_runs[:, 1].max()
                wrange_rows.append(
                    dict(
                        region=region,
                        month=month_name,
                        layer=layer_name,
                        w0_min=w0_min,
                        w0_max=w0_max,
                        w1_min=w1_min,
                        w1_max=w1_max,
                        w0_std=w_runs[:, 0].std(),
                        w1_std=w_runs[:, 1].std(),
                    )
                )

                if region == "Nino3.4" and month == 12 and vcol == "V1":
                    target_w_range = w_runs.copy()

    flips = pd.DataFrame(flip_rows)
    flips.to_csv(f"{OUT_DIR}/seed_stability_flip_rates.csv", index=False)
    wranges = pd.DataFrame(wrange_rows)
    wranges.to_csv(f"{OUT_DIR}/seed_stability_w_ranges.csv", index=False)

    print("=== Overall flip-rate summary ===")
    print(f"Mean flip rate across all (year, combo) pairs: {flips['flip_rate'].mean():.4f}")
    print(f"Fraction of (year,combo) pairs with ANY flip (rate>0): {(flips['flip_rate']>0).mean():.4f}")
    print("\nTop 15 least-stable (year, combo) pairs:")
    print(flips.sort_values("flip_rate", ascending=False).head(15).to_string(index=False))

    print("\n=== SVM w-vector range summary (across 50 seeds) ===")
    print(wranges.to_string(index=False))

    print("\n=== Target case: Nino3.4, December, V1 (first layer) ===")
    print(f"w0 range across 50 seeds: [{target_w_range[:,0].min():.4f}, {target_w_range[:,0].max():.4f}]")
    print(f"w1 range across 50 seeds: [{target_w_range[:,1].min():.4f}, {target_w_range[:,1].max():.4f}]")
    print("Does this range include the original notebook's (0.738, 0.726)?")
    in_range_w0 = target_w_range[:, 0].min() <= 0.738 <= target_w_range[:, 0].max()
    in_range_w1 = target_w_range[:, 1].min() <= 0.726 <= target_w_range[:, 1].max()
    print(f"  w0=0.738 in range: {in_range_w0}; w1=0.726 in range: {in_range_w1}")
    unique_w = np.unique(np.round(target_w_range, 6), axis=0)
    print(f"Number of DISTINCT w vectors across 50 seeds: {len(unique_w)}")
    print(unique_w)


def stats_mode_per_column(arr_2d):
    """Mode along axis=0 for each column, without scipy.stats.mode version headaches."""
    n_cols = arr_2d.shape[1]
    modes = np.empty(n_cols, dtype=int)
    for j in range(n_cols):
        vals, counts = np.unique(arr_2d[:, j], return_counts=True)
        modes[j] = vals[np.argmax(counts)]
    return modes


if __name__ == "__main__":
    main()
