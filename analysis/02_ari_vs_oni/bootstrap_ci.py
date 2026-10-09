"""Bootstrap 95% intervals (1000 resamples of seasons) for the ARI against ONI labels of SST-only, volume-only and (SST, V1) clustering,
per month and region.  Volume-only does not depend on the region.  Writes bootstrap_ci_results.csv and oni_nino34_correlation.txt.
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
from sklearn.metrics import adjusted_rand_score

TS_PATH = RESULTS + "/01_volumes_composites/monthly_timeseries.csv"
LABELS_PATH = RESULTS + "/03_event_labels/oni_djf_labels.csv"
OUT_DIR = RESULTS + "/02_ari_vs_oni"

REGIONS = {
    "Nino1+2": INDEX_DIR + "/nina1.data",
    "Nino3": INDEX_DIR + "/nina3.data",
    "Nino3.4": INDEX_DIR + "/nina34.data",
    "Nino4": INDEX_DIR + "/nina4.data",
}
MONTH_NAMES = {12: "December", 1: "January", 2: "February"}
CATEGORY_CODE = {"La Nina": 0, "Neutral": 1, "El Nino": 2}
N_BOOT = 1000
SEED = 0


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


def bootstrap_ari(X, cat_codes, n_boot=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    n = len(cat_codes)
    aris = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        Xb, yb = X[idx], cat_codes[idx]
        Xs = StandardScaler().fit_transform(Xb)
        km = KMeans(n_clusters=3, random_state=0, n_init=10)
        cluster = km.fit_predict(Xs)
        aris[b] = adjusted_rand_score(yb, cluster)
    lo, hi = np.percentile(aris, [2.5, 97.5])
    return aris.mean(), lo, hi


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])[["time", "V1", "V2"]]
    labels = pd.read_csv(LABELS_PATH)

    region_month_df = {}
    for region, url in REGIONS.items():
        sst = load_sst(url)
        df = pd.merge(ts, sst, on="time", how="inner")
        df["year"] = df["time"].dt.year
        df["month"] = df["time"].dt.month
        region_month_df[region] = df

    rows = []
    # --- SST-only and SST+V1, per region per month ---
    for region, df in region_month_df.items():
        for month in [12, 1, 2]:
            sub = df[df["month"] == month].copy()
            sub["jf_year"] = np.where(month == 12, sub["year"] + 1, sub["year"])
            sub = sub.merge(labels[["jf_year", "category"]], on="jf_year", how="inner")
            cat_codes = sub["category"].map(CATEGORY_CODE).values

            for fname, cols in [("SST only", ["SST"]), ("SST, V1", ["SST", "V1"])]:
                X = sub[cols].values
                point_ari = adjusted_rand_score(
                    cat_codes,
                    KMeans(n_clusters=3, random_state=0, n_init=10).fit_predict(StandardScaler().fit_transform(X)),
                )
                boot_mean, lo, hi = bootstrap_ari(X, cat_codes)
                rows.append(
                    dict(
                        region=region,
                        month=MONTH_NAMES[month],
                        feature_set=fname,
                        n=len(sub),
                        point_ARI=point_ari,
                        boot_mean_ARI=boot_mean,
                        ci_lo=lo,
                        ci_hi=hi,
                    )
                )

    # --- volume-only, per month (region-independent) ---
    df0 = next(iter(region_month_df.values()))
    for month in [12, 1, 2]:
        sub = df0[df0["month"] == month].copy()
        sub["jf_year"] = np.where(month == 12, sub["year"] + 1, sub["year"])
        sub = sub.merge(labels[["jf_year", "category"]], on="jf_year", how="inner")
        cat_codes = sub["category"].map(CATEGORY_CODE).values
        X = sub[["V1", "V2"]].values
        point_ari = adjusted_rand_score(
            cat_codes,
            KMeans(n_clusters=3, random_state=0, n_init=10).fit_predict(StandardScaler().fit_transform(X)),
        )
        boot_mean, lo, hi = bootstrap_ari(X, cat_codes)
        rows.append(
            dict(
                region="(all, region-independent)",
                month=MONTH_NAMES[month],
                feature_set="V1, V2 (no SST)",
                n=len(sub),
                point_ARI=point_ari,
                boot_mean_ARI=boot_mean,
                ci_lo=lo,
                ci_hi=hi,
            )
        )

    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/bootstrap_ci_results.csv", index=False)
    print(out.to_string(index=False))

    # ONI ~ smoothed Nino3.4 check
    n34 = region_month_df["Nino3.4"].copy()
    clim = n34.groupby(n34["time"].dt.month)["SST"].transform("mean")
    n34["anom"] = n34["SST"] - clim
    n34["jf_year"] = np.where(n34["month"] == 12, n34["year"] + 1, n34["year"])
    djf_mean = n34[n34["month"].isin([12, 1, 2])].groupby("jf_year")["anom"].mean()
    oni = labels.set_index("jf_year")["oni"]
    merged = pd.concat([djf_mean, oni], axis=1, join="inner").dropna()
    corr = merged["anom"].corr(merged["oni"])
    print(f"\nCorrelation between ONI and DJF-mean Nino3.4 SST anomaly: r = {corr:.4f}")
    with open(f"{OUT_DIR}/oni_nino34_correlation.txt", "w") as f:
        f.write(f"Correlation between ONI (DJF) and DJF-mean Nino3.4 SST anomaly, 1980-2023: r = {corr:.4f}\n")


if __name__ == "__main__":
    main()
