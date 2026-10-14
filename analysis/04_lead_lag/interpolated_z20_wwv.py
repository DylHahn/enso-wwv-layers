"""Conventional WWV from interpolated 20 C isotherm depths, as a check on the level-centre classification used elsewhere.

WWV = sum over columns of Z20 * dA, where Z20 is the depth of the first downward crossing of 20 C, linearly interpolated between
level centres (Z20 = 0 if the top level is already colder than 20 C; Z20 = bottom of the 0-250 m range if the column never falls below
20 C inside it).  Box: 5S-5N, 120E-80W, upper 250 m (the box of Meinen and McPhaden 2000).  Needs GODAS_DIR.
Writes conventional_wwv_interpolated_monthly.csv and interpolated_z20_lagcorr.csv; compares with the level-centre version
(conventional_wwv_monthly.csv) and prints best lead lag with Nino 3.4 for both.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR
import numpy as np
import pandas as pd
import xarray as xr

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from lead_lag_analysis import load_nino34_anom, anomaly, lag_corr_with_sig, LAGS

OUT_DIR = RESULTS + "/04_lead_lag"
BOX = dict(lat=slice(-5, 5), lon=slice(120, 280))
DEPTH_MAX = 250.0


def z20_depth(T, depth, thr=20.0, bottom=DEPTH_MAX):
    """T: (level, lat, lon) in C (NaN = land / below sea floor); returns Z of the first downward crossing of thr."""
    nl = T.shape[0]
    Z = np.full(T.shape[1:], np.nan)
    valid_top = ~np.isnan(T[0])
    Z[valid_top] = 0.0
    done = ~valid_top | (T[0] < thr)  # cold surface: Z = 0 (stays 0)
    for k in range(nl - 1):
        Tk, Tn = T[k], T[k + 1]
        cross = ~done & (Tk >= thr) & (Tn < thr)
        frac = (Tk - thr) / (Tk - Tn)
        Z = np.where(cross, depth[k] + frac * (depth[k + 1] - depth[k]), Z)
        # column ends (sea floor) while still warm: Z = last valid level
        ends = ~done & ~cross & (Tk >= thr) & np.isnan(Tn)
        Z = np.where(ends, depth[k], Z)
        done = done | cross | ends
    Z = np.where(~done & valid_top, np.minimum(bottom, depth[-1]), Z)  # warm through the whole range
    return np.minimum(Z, bottom)


def main():
    years = range(1980, 2024)
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in years),
        combine="by_coords",
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"),
    )
    TEMP = ds["pottmp"].sel(level=slice(0, DEPTH_MAX), **BOX)
    lat, lon, depth, time = TEMP["lat"].values, TEMP["lon"].values, TEMP["level"].values, TEMP["time"].values
    R = 6371000.0
    A = (
        (R**2)
        * np.cos(np.deg2rad(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lon)).reshape(1, -1)
    )
    T_all = TEMP.values
    rows = []
    for t in range(T_all.shape[0]):
        Z = z20_depth(T_all[t], depth)
        ok = ~np.isnan(Z)
        rows.append((pd.Timestamp(time[t]), float((Z[ok] * A[ok]).sum())))
    new = pd.DataFrame(rows, columns=["time", "WWV_interp20"])
    new.to_csv(f"{OUT_DIR}/conventional_wwv_interpolated_monthly.csv", index=False)

    old = pd.read_csv(f"{OUT_DIR}/conventional_wwv_monthly.csv", parse_dates=["time"])
    nino = load_nino34_anom()
    df = new.merge(old, on="time").merge(nino, on="time").sort_values("time").reset_index(drop=True)
    for c in ("WWV_interp20", "WWV_conventional"):
        df[c + "_anom"] = anomaly(df, c)
    print(
        "corr of the two WWV anomaly series:",
        round(np.corrcoef(df.WWV_interp20_anom, df.WWV_conventional_anom)[0, 1], 4),
    )
    out = []
    for c, label in (("WWV_conventional", "level-centre"), ("WWV_interp20", "interpolated Z20")):
        res = lag_corr_with_sig(df[c + "_anom"], df["nino34_anom"], LAGS)
        res["method"] = label
        out.append(res)
        lead = res[res.lag >= 0]
        b = lead.loc[lead.r.idxmax()]
        print(
            f"{label:18s} best lead lag {int(b.lag)} months, r = {b.r:.3f}; r at lag 4 = {res.loc[res.lag == 4, 'r'].iloc[0]:.3f}, lag 5 = {res.loc[res.lag == 5, 'r'].iloc[0]:.3f}"
        )
    pd.concat(out).to_csv(f"{OUT_DIR}/interpolated_z20_lagcorr.csv", index=False)


if __name__ == "__main__":
    main()
