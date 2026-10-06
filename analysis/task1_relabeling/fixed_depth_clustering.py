"""Task 1 (enso_revision_plan.md): repeat the two-layer K-means + SVM
clustering with FIXED DEPTH layers (0-50m, 50-150m mean temperature) instead
of the paper's fixed TEMPERATURE layers (>=26C, 24-26C). If the opposite-sign
volume-coefficient pattern is really about vertical heat redistribution (not
an artifact of defining layers by temperature, where warming alone moves
water from one class to the other by definition), it should survive this
swap. Uses December, Nino 3.4, matching the paper's own representative
example (Table 1 / results/audit.md) for direct comparison.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC

GODAS_DIR = GODAS_DIR + ""
BOX = dict(lat=slice(-5, 5), lon=slice(150, 280))
OUT_DIR = RESULTS + "/task1_relabeling"

ELNINO_DEC = [1982, 1997, 2015]
LANINA_DEC = [1988, 1998, 1999, 2007, 2010]


def load_depth_layer_means():
    years = range(1980, 2024)
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in years),
        combine="by_coords", parallel=False,
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"),
    )
    TEMP = ds["pottmp"].sel(level=slice(0, 150), **BOX)
    lat = TEMP["lat"].values
    w = np.cos(np.deg2rad(lat))  # area weight (lon weight is uniform, cancels in a mean)

    def layer_mean(lo, hi):
        sub = TEMP.sel(level=slice(lo, hi))
        # weight by cos(lat); average over level, lat, lon
        weighted = sub.weighted(xr.DataArray(w, dims=["lat"], coords={"lat": sub["lat"]}))
        return weighted.mean(dim=["level", "lat", "lon"])

    layer1 = layer_mean(0, 50).compute()    # 0-50 m
    layer2 = layer_mean(50, 150).compute()  # 50-150 m

    df = pd.DataFrame({
        "time": pd.to_datetime(TEMP["time"].values),
        "T_0_50": layer1.values,
        "T_50_150": layer2.values,
    })
    return df


def load_nino34_sst():
    url = INDEX_DIR + "/nina34.data"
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


def svm_geometry_and_plot(df, feature_col, title, save_name):
    X_orig = df[["SST", feature_col]].values
    scaler = StandardScaler()
    Xs = scaler.fit_transform(X_orig)
    mu, sig = scaler.mean_, scaler.scale_

    kmeans = KMeans(n_clusters=3, random_state=0, n_init=10)
    raw_cluster = kmeans.fit_predict(Xs)
    mean_sst = {c: df.loc[raw_cluster == c, "SST"].mean() for c in np.unique(raw_cluster)}
    order_map = {old: new for new, old in enumerate(sorted(mean_sst, key=mean_sst.get))}
    cluster_ord = np.array([order_map[c] for c in raw_cluster])

    pair = (0, 2)
    mask = np.isin(cluster_ord, pair)
    y = np.where(cluster_ord[mask] == pair[0], -1, 1)
    svm = SVC(kernel="linear", C=1e6)
    svm.fit(Xs[mask], y)

    w = svm.coef_[0]
    b = svm.intercept_[0]
    margin_scaled = 2 / np.linalg.norm(w)
    a = np.array([w[0] / sig[0], w[1] / sig[1]])

    fig, ax = plt.subplots(figsize=(8, 6))
    colors = ["tab:blue", "tab:gray", "tab:red"]
    for c in range(3):
        sub = df[cluster_ord == c]
        ax.scatter(sub["SST"], sub[feature_col], color=colors[c], s=30)
    elnino = df[df["year"].isin(ELNINO_DEC)]
    lanina = df[df["year"].isin(LANINA_DEC)]
    ax.scatter(elnino["SST"], elnino[feature_col], facecolors="none", edgecolors="black",
               s=120, marker="o", linewidths=1.8, label="El Nino Year")
    ax.scatter(lanina["SST"], lanina[feature_col], facecolors="none", edgecolors="black",
               s=140, marker="*", linewidths=1.8, label="La Nina Year")
    x1 = np.linspace(df["SST"].min(), df["SST"].max(), 200)
    x_s = (x1 - mu[0]) / sig[0]
    y_s = -(w[0] * x_s + b) / w[1]
    y_dec = mu[1] + sig[1] * y_s
    ax.plot(x1, y_dec, color="black", linewidth=2, label="Decision Boundary")
    ax.set_title(title)
    ax.set_xlabel("Nino 3.4 Index (°C)")
    ax.set_ylabel(feature_col)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.savefig(f"{OUT_DIR}/{save_name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    return dict(feature=feature_col, w0=w[0], w1=w[1], b=b,
                margin_scaled=margin_scaled,
                a0_sst_component=a[0], a1_feature_component=a[1],
                sign_of_feature_component=("+" if a[1] > 0 else "-"))


def main():
    layers = load_depth_layer_means()
    sst = load_nino34_sst()
    df = pd.merge(layers, sst, on="time", how="inner")
    df["year"] = df["time"].dt.year
    dec_df = df[df["time"].dt.month == 12].copy()

    rows = []
    rows.append(svm_geometry_and_plot(
        dec_df, "T_0_50", "December, 0-50m mean temperature (Nino 3.4)",
        "fixed_depth_0_50_svm"))
    rows.append(svm_geometry_and_plot(
        dec_df, "T_50_150", "December, 50-150m mean temperature (Nino 3.4)",
        "fixed_depth_50_150_svm"))

    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/fixed_depth_svm_geometry.csv", index=False)
    print(out.to_string(index=False))
    print(f"\nSaved to {OUT_DIR}/fixed_depth_svm_geometry.csv and *_svm.png figures")


if __name__ == "__main__":
    main()
