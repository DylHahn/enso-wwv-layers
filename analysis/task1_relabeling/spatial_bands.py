"""Task 1b (requested after Task 1, before Task 2): V1/V2 broken out by
longitude band -- west (150E-160W), central (160W-120W), east (120W-80W) --
to find which band drives the V2 (24-26C) decrease during El Nino.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import numpy as np
import pandas as pd
import xarray as xr

GODAS_DIR = GODAS_DIR + ""
BOX = dict(lat=slice(-5, 5), lon=slice(150, 280))
DEPTH_MAX = 250
EDGES = [8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32]
LABELS_PATH = RESULTS + "/task3_labels/oni_djf_labels.csv"
OUT_DIR = RESULTS + "/task1_relabeling"

BANDS = {
    "west": (150, 200),     # 150E-160W
    "central": (200, 240),  # 160W-120W
    "east": (240, 280),     # 120W-80W
}


def main():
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
    n_t = TEMP.shape[0]

    R = 6371000.0
    phi = np.deg2rad(lat)
    d_phi = np.deg2rad(np.gradient(lat))
    d_theta = np.deg2rad(np.gradient(lon))
    d_z = np.gradient(depth)
    A = (R**2) * np.cos(phi).reshape(-1, 1) * d_phi.reshape(-1, 1) * d_theta.reshape(1, -1)
    V = d_z.reshape(-1, 1, 1) * A.reshape(1, A.shape[0], A.shape[1])

    band_masks = {name: (lon >= lo) & (lon < hi) for name, (lo, hi) in BANDS.items()}
    band_masks["east"] = (lon >= BANDS["east"][0]) & (lon <= BANDS["east"][1])  # inclusive at 80W

    print(f"Loading {n_t} months...")
    T_all = TEMP.values  # (time, depth, lat, lon)

    rows = []
    for t in range(n_t):
        Tt = T_all[t]
        row = {"time": time[t]}
        for band_name, mask in band_masks.items():
            V_bins = np.zeros(len(EDGES) - 1)
            for i in range(len(EDGES) - 1):
                sec = (Tt[:, :, mask] >= EDGES[i]) & (Tt[:, :, mask] < EDGES[i + 1])
                V_bins[i] = (sec * V[:, :, mask]).sum()
            row[f"V1_{band_name}"] = V_bins[9:].sum()
            row[f"V2_{band_name}"] = V_bins[8]
        rows.append(row)
        if (t + 1) % 100 == 0:
            print(f"  {t + 1}/{n_t}")

    ts = pd.DataFrame(rows)
    ts["time"] = pd.to_datetime(ts["time"])
    ts_path = f"{OUT_DIR}/monthly_timeseries_by_band.csv"
    ts.to_csv(ts_path, index=False)
    print(f"Saved monthly series to {ts_path}")

    # DJF composites by ONI category
    labels = pd.read_csv(LABELS_PATH)
    ts["month"] = ts["time"].dt.month
    ts["year"] = ts["time"].dt.year
    djf = ts[ts["month"].isin([12, 1, 2])].copy()
    djf["jf_year"] = np.where(djf["month"] == 12, djf["year"] + 1, djf["year"])
    merged = djf.merge(labels[["jf_year", "category"]], on="jf_year", how="inner")

    band_vars = [f"{v}_{b}" for b in BANDS for v in ("V1", "V2")]
    comp = merged.groupby("category")[band_vars].mean()
    comp.to_csv(f"{OUT_DIR}/composites_by_band.csv")
    print("\nDJF composite means by category and band:")
    print(comp.to_string())

    print("\nEl Nino - La Nina swings by band:")
    swing = comp.loc["El Nino"] - comp.loc["La Nina"]
    summary_lines = []
    for b in BANDS:
        v1s, v2s = swing[f"V1_{b}"], swing[f"V2_{b}"]
        line = f"  {b:8s}: V1 swing = {v1s:+.3e}   V2 swing = {v2s:+.3e}"
        print(line)
        summary_lines.append(line)

    v2_swings = {b: swing[f"V2_{b}"] for b in BANDS}
    dominant = min(v2_swings, key=v2_swings.get)  # most negative = largest decrease
    conclusion = f"\nBand contributing most to the V2 decrease: '{dominant}' (V2 swing = {v2_swings[dominant]:+.3e})"
    print(conclusion)

    with open(f"{OUT_DIR}/spatial_bands_summary.txt", "w") as f:
        f.write("El Nino - La Nina DJF composite swings by longitude band:\n")
        f.write("\n".join(summary_lines) + "\n")
        f.write(conclusion + "\n")


if __name__ == "__main__":
    main()
