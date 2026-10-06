"""Task 4 follow-up: compute the two series still missing for a fair 4-way
box/threshold comparison, plus D20 for the Clarke & Zhang benchmark check:
  - V24 over the 120E-80W box (V20 and V_total24 already exist over the
    150E-80W box from Task 1; V20 over 120E-80W is already
    "WWV_conventional" from the first Task 4 pass)
  - D20: mean depth of the 20C isotherm, 5S-5N, 120E-80W (area-weighted),
    for the direct Clarke & Zhang (2019) 3-month-lead r=0.72 comparison
Single GODAS pass over the wider box computes both at once.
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
BOX = dict(lat=slice(-5, 5), lon=slice(120, 280))
DEPTH_MAX = 250
OUT_PATH = RESULTS + "/task4_leadlag/box120_extras_monthly.csv"


def isotherm_depth(T, depths, threshold):
    """T: (depth, lat, lon) for one time step -> (lat, lon) depth of isotherm."""
    below_all = np.isnan(T[0])
    mask_below = T < threshold
    reaches = mask_below.any(axis=0)
    first_idx = np.argmax(mask_below, axis=0)
    lat_n, lon_n = T.shape[1], T.shape[2]
    jj, kk = np.meshgrid(np.arange(lat_n), np.arange(lon_n), indexing="ij")
    idx_hi = first_idx
    idx_lo = np.clip(first_idx - 1, 0, None)
    T_hi = T[idx_hi, jj, kk]
    T_lo = T[idx_lo, jj, kk]
    d_hi = depths[idx_hi]
    d_lo = depths[idx_lo]
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = (T_lo - threshold) / (T_lo - T_hi)
    frac = np.clip(frac, 0, 1)
    depth_cross = d_lo + frac * (d_hi - d_lo)
    depth_cross = np.where(idx_hi == 0, depths[0], depth_cross)
    depth_cross = np.where(reaches, depth_cross, np.nan)
    depth_cross = np.where(below_all, np.nan, depth_cross)
    return depth_cross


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
    w_lat = np.cos(np.deg2rad(lat))

    print(f"Loading {n_t} months over the 120E-80W box...")
    T_all = TEMP.values

    v24 = np.empty(n_t)
    d20_mean = np.empty(n_t)
    for t in range(n_t):
        Tt = T_all[t]
        v24[t] = ((Tt >= 24) * V).sum()
        d20 = isotherm_depth(Tt, depth, 20)
        w2 = np.broadcast_to(w_lat[:, None], d20.shape)
        valid = ~np.isnan(d20)
        d20_mean[t] = np.nansum(d20 * w2 * valid) / np.nansum(w2 * valid)
        if (t + 1) % 100 == 0:
            print(f"  {t + 1}/{n_t}")

    out = pd.DataFrame({"time": pd.to_datetime(time), "V24_box120": v24, "D20_box120": d20_mean})
    out.to_csv(OUT_PATH, index=False)
    print(f"Saved to {OUT_PATH}")
    print(out.describe())


if __name__ == "__main__":
    main()
