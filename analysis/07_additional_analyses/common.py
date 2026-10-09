"""Shared helpers for the additional analyses (stage 07). Everything reads LOCAL copies of the NOAA index files
(data/indices/, retrieval date in data/indices/RETRIEVED.txt) so that results do not drift when NOAA revises them.
Environment: python (see environment.yml) (numpy, pandas, scipy, scikit-learn, xarray, matplotlib)."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, numpy as np, pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC
from sklearn.metrics import adjusted_rand_score, silhouette_score

ROOT = PAPER_ROOT + ""
RES = f"{ROOT}/results"
OUT = f"{RESULTS}/07_additional_analyses"
os.makedirs(OUT, exist_ok=True)
GODAS_DIR = GODAS_DIR + ""  # pottmp.<year>.nc, NOAA PSL GODAS
INDEX_DIR = f"{ROOT}/data/indices"
REGIONS = {"Nino1+2": "nina1.data", "Nino3": "nina3.data", "Nino3.4": "nina34.data", "Nino4": "nina4.data"}
MONTHS = {12: "December", 1: "January", 2: "February"}
CODE = {"La Nina": 0, "Neutral": 1, "El Nino": 2}


def load_sst(region):
    raw = pd.read_csv(f"{INDEX_DIR}/{REGIONS[region]}", sep=r"\s+", header=None, skiprows=1)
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


def load_volumes():
    return pd.read_csv(f"{RES}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[
        ["time", "V1", "V2", "V_total24", "V20"]
    ]


def load_labels():
    return pd.read_csv(f"{RES}/03_event_labels/oni_djf_labels.csv")


def month_table(region, month, labels=None):
    """one row per year for a calendar month: SST, V1, V2, jf_year, category (the layout used throughout the paper)"""
    ts = load_volumes()
    df = ts.merge(load_sst(region), on="time")
    df["year"] = df.time.dt.year
    df["month"] = df.time.dt.month
    sub = df[df.month == month].copy()
    sub["jf_year"] = np.where(month == 12, sub.year + 1, sub.year)
    labels = load_labels() if labels is None else labels
    sub = sub.merge(labels[["jf_year", "category", "oni"]], on="jf_year", how="left")
    sub["cat_code"] = sub.category.map(CODE)
    return sub.reset_index(drop=True)


def kmeans_svm(X, seed=0, n_init=10):
    """K=3 on standardised X (col 0 = SST); clusters ordered by mean SST; hard-margin linear SVM between coldest and warmest.
    Returns (ordered cluster labels, w in standardised space, intercept, scaler, Z)."""
    sc = StandardScaler().fit(X)
    Z = sc.transform(X)
    cl = KMeans(n_clusters=3, random_state=seed, n_init=n_init).fit_predict(Z)
    ms = {c: X[cl == c, 0].mean() for c in np.unique(cl)}
    om = {o: n for n, o in enumerate(sorted(ms, key=ms.get))}
    co = np.array([om[c] for c in cl])
    m = np.isin(co, [0, 2])
    svm = SVC(kernel="linear", C=1e6).fit(Z[m], np.where(co[m] == 0, -1, 1))
    return co, svm.coef_[0], svm.intercept_[0], sc, Z


def ari_of(df, cols, seed=0, n_init=10):
    Z = StandardScaler().fit_transform(df[cols].values)
    return adjusted_rand_score(
        df.cat_code.values, KMeans(n_clusters=3, random_state=seed, n_init=n_init).fit_predict(Z)
    )
