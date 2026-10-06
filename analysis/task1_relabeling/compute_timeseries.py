"""Task 1 (enso_revision_plan.md): monthly time series of V1, V2, V_total
(>=24C), conventional-style V20 (>=20C), and west/east isotherm depths
(20/24/26C), over the full 1980-2023 record. Independent of any notebook --
reloads GODAS directly. Box matches the audit (results/audit.md): 5S-5N,
150E-80W, 0-250m -- confirmed identical across all four region notebooks.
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
EDGES = [8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32]  # matches the notebooks

WEST_LON = (150, 200)  # 150E-160W
EAST_LON = (200, 280)  # 160W-80W

OUT_PATH = RESULTS + "/task1_relabeling/monthly_timeseries.csv"


def isotherm_depths(T, depths, thresholds):
    """T: (depth, lat, lon) for one time step. Returns dict threshold ->
    (lat, lon) array of the depth where T first drops below threshold,
    scanning from the surface down, linearly interpolated between the
    bracketing levels. NaN where the isotherm is never reached within the
    depth range (censored -- deeper than our 250 m cutoff), or where the
    column is land (NaN throughout)."""
    out = {}
    below_all = np.isnan(T[0])  # land mask (surface already NaN -> whole column NaN)
    for thr in thresholds:
        mask_below = T < thr  # (depth, lat, lon), NaN comparisons -> False
        reaches = mask_below.any(axis=0)  # ever goes below thr within range
        first_idx = np.argmax(mask_below, axis=0)  # first True index (0 if none)

        # gather bracketing values via advanced indexing
        lat_n, lon_n = T.shape[1], T.shape[2]
        jj, kk = np.meshgrid(np.arange(lat_n), np.arange(lon_n), indexing="ij")
        idx_hi = first_idx  # first level that IS below threshold
        idx_lo = np.clip(first_idx - 1, 0, None)  # level just above (still >= thr)

        T_hi = T[idx_hi, jj, kk]
        T_lo = T[idx_lo, jj, kk]
        d_hi = depths[idx_hi]
        d_lo = depths[idx_lo]

        with np.errstate(invalid="ignore", divide="ignore"):
            frac = (T_lo - thr) / (T_lo - T_hi)
        frac = np.clip(frac, 0, 1)
        depth_cross = d_lo + frac * (d_hi - d_lo)
        depth_cross = np.where(idx_hi == 0, depths[0], depth_cross)  # crosses at/above surface level
        depth_cross = np.where(reaches, depth_cross, np.nan)  # never reached -> censored
        depth_cross = np.where(below_all, np.nan, depth_cross)  # land
        out[thr] = depth_cross
    return out


def area_weights(lat_vals):
    return np.cos(np.deg2rad(lat_vals))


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

    west_mask = (lon >= WEST_LON[0]) & (lon < WEST_LON[1])
    east_mask = (lon >= EAST_LON[0]) & (lon <= EAST_LON[1])
    w_lat = area_weights(lat)

    print(f"Loading {n_t} months of data...")
    T_all = TEMP.values  # (time, depth, lat, lon) -- loads into memory once

    rows = []
    for t in range(n_t):
        Tt = T_all[t]  # (depth, lat, lon)

        V_bins = np.zeros(len(EDGES) - 1)
        for i in range(len(EDGES) - 1):
            sec = (Tt >= EDGES[i]) & (Tt < EDGES[i + 1])
            V_bins[i] = (sec * V).sum()
        V1 = V_bins[9:].sum()       # T>=26
        V2 = V_bins[8]              # 24<=T<26
        V_total24 = V_bins[8:].sum()  # T>=24
        V20 = V_bins[6:].sum()      # T>=20, conventional-WWV style

        d_iso = isotherm_depths(Tt, depth, [20, 24, 26])

        def weighted_mean(field2d, lonmask):
            sub = field2d[:, lonmask]
            w2 = np.broadcast_to(w_lat[:, None], sub.shape)
            valid = ~np.isnan(sub)
            if not valid.any():
                return np.nan
            return float(np.nansum(sub * w2 * valid) / np.nansum(w2 * valid))

        row = dict(time=time[t], V1=V1, V2=V2, V_total24=V_total24, V20=V20)
        for thr in [20, 24, 26]:
            row[f"D{thr}_west"] = weighted_mean(d_iso[thr], west_mask)
            row[f"D{thr}_east"] = weighted_mean(d_iso[thr], east_mask)
        rows.append(row)

        if (t + 1) % 100 == 0:
            print(f"  {t + 1}/{n_t}")

    out = pd.DataFrame(rows)
    out.to_csv(OUT_PATH, index=False)
    print(f"\nSaved {len(out)} months to {OUT_PATH}")
    print(out.describe())


if __name__ == "__main__":
    main()
