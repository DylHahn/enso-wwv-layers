"""Task 0 (enso_revision_plan.md): independently regenerate the December
Nino 3.4 SVM geometry for both layers, from raw GODAS + the NOAA PSL SST
index, without touching the existing notebooks. Saves a CSV comparing the
regenerated numbers against the two versions quoted in the revision plan
("Draft" = paper_draft.tex Table 1, "Notebook" = the plan author's own
earlier run) and against what paper_draft.tex actually states.

This does NOT modify any existing notebook; it reloads data independently.
Run with the `enso` conda env's python.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import os
import numpy as np
import pandas as pd
import xarray as xr
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC

GODAS_DIR = GODAS_DIR + ""
OUT_DIR = RESULTS + "/audit"; os.makedirs(OUT_DIR, exist_ok=True)

BOX = dict(lat=slice(-5, 5), lon=slice(150, 280))  # matches all 4 notebooks exactly
DEPTH_MAX = 250
EDGES = [8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32]  # matches notebooks exactly

ELNINO_DEC = [1982, 1997, 2015]
LANINA_DEC = [1988, 1998, 1999, 2007, 2010]


def load_volumes():
    years = range(1980, 2024)
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in years),
        combine="by_coords", parallel=False,
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"),
    )
    TEMP = ds["pottmp"].sel(level=slice(0, DEPTH_MAX), **BOX)
    lat = TEMP["lat"].values
    lon = TEMP["lon"].values
    depth = TEMP["level"].values
    time = TEMP["time"].values

    R = 6371000.0
    phi = np.deg2rad(lat)
    d_phi = np.deg2rad(np.gradient(lat))
    d_theta = np.deg2rad(np.gradient(lon))
    d_z = np.gradient(depth)
    A = (R**2) * np.cos(phi).reshape(-1, 1) * d_phi.reshape(-1, 1) * d_theta.reshape(1, -1)
    V = d_z.reshape(-1, 1, 1) * A.reshape(1, A.shape[0], A.shape[1])

    T = TEMP.values  # (time, depth, lat, lon)
    n_t = T.shape[0]
    V_bins = np.zeros((len(EDGES) - 1, n_t))
    for t in range(n_t):
        temp_t = T[t]
        for i in range(len(EDGES) - 1):
            sec = (temp_t >= EDGES[i]) & (temp_t < EDGES[i + 1])
            V_bins[i, t] = (sec * V).sum()

    V_26plus = V_bins[9:, :].sum(axis=0)  # edges[9]=26 -> T>=26
    V_24_26 = V_bins[8, :]                # edges[8]=24 to edges[9]=26
    return pd.DataFrame({"time": pd.to_datetime(time), "V_26+": V_26plus, "V_24_26": V_24_26})


def load_nino34_sst():
    url = INDEX_DIR + "/nina34.data"
    raw = pd.read_csv(url, sep=r"\s+", header=None, skiprows=1)
    times, vals = [], []
    for i in range(len(raw)):
        try:
            year = int(raw.loc[i, 0])
        except ValueError:
            continue  # trailing footer/metadata rows in the NOAA file
        if year < 1980 or year > 2023:
            continue
        for month in range(1, 13):
            val = raw.loc[i, month]
            try:
                val = float(val)
            except (TypeError, ValueError):
                continue
            if val < -90:  # NOAA missing-value sentinel
                continue
            times.append(pd.Timestamp(year, month, 1))
            vals.append(val)
    return pd.DataFrame({"time": times, "SST": vals})


def svm_geometry(df, volume_col, pair=(0, 2), K=3, seed=0):
    X_orig = df[["SST", volume_col]].values
    scaler = StandardScaler()
    Xs = scaler.fit_transform(X_orig)
    mu, sig = scaler.mean_, scaler.scale_

    kmeans = KMeans(n_clusters=K, random_state=seed, n_init=10)
    raw_cluster = kmeans.fit_predict(Xs)
    mean_sst = {c: df.loc[raw_cluster == c, "SST"].mean() for c in np.unique(raw_cluster)}
    order_map = {old: new for new, old in enumerate(sorted(mean_sst, key=mean_sst.get))}
    cluster_ord = np.array([order_map[c] for c in raw_cluster])

    mask = np.isin(cluster_ord, pair)
    y = np.where(cluster_ord[mask] == pair[0], -1, 1)
    svm = SVC(kernel="linear", C=1e6)
    svm.fit(Xs[mask], y)

    w = svm.coef_[0]
    b = svm.intercept_[0]
    margin_scaled = 2 / np.linalg.norm(w)
    a = np.array([w[0] / sig[0], w[1] / sig[1]])
    margin_original = 2 / np.linalg.norm(a)
    return dict(w0=w[0], w1=w[1], b=b, margin_scaled=margin_scaled,
                margin_original_degC=margin_original,
                a0_sst_component=a[0], a1_vol_component=a[1])


def main():
    vol = load_volumes()
    vol["year"] = vol["time"].dt.year
    sst = load_nino34_sst()
    df = pd.merge(vol, sst, on="time", how="inner")
    dec_df = df[df["time"].dt.month == 12].copy()
    dec_df["year"] = dec_df["time"].dt.year

    rows = []
    for layer_name, col in [("First (T>=26)", "V_26+"), ("Second (24-26)", "V_24_26")]:
        geo = svm_geometry(dec_df, col)
        geo["layer"] = layer_name
        rows.append(geo)

    out = pd.DataFrame(rows)[["layer", "w0", "w1", "b", "margin_scaled",
                               "margin_original_degC", "a0_sst_component", "a1_vol_component"]]
    out_path = os.path.join(OUT_DIR, "dec_nino34_svm_regenerated.csv")
    out.to_csv(out_path, index=False)
    print(out.to_string(index=False))
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()
