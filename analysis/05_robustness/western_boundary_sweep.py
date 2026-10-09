"""Best leading correlation and partial correlation (tau = 3 months) as the western edge of the box moves from 120E to 170E in 5-degree steps
(east edge fixed at 80W), for WWV (>= 20 C) and V_total (>= 24 C), for the full record and sub-periods.
Loads the 120E-80W box once.  Writes western_boundary_sweep.csv and .png.  Needs GODAS_DIR.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import xarray as xr

GODAS_DIR = GODAS_DIR + ""
BOX = dict(lat=slice(-5, 5), lon=slice(120, 280))
DEPTH_MAX = 250
OUT_DIR = RESULTS + "/05_robustness"
WEST_BOUNDARIES = list(range(120, 171, 5))
PERIODS = {
    "full": ("1980-01-01", "2023-12-31"),
    "1980-1999": ("1980-01-01", "1999-12-31"),
    "2000-2023": ("2000-01-01", "2023-12-31"),
}


def load_nino34_anom():
    raw = pd.read_csv(INDEX_DIR + "/nina34.data", sep=r"\s+", header=None, skiprows=1)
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
    df = pd.DataFrame({"time": times, "SST": vals})
    df["cal_month"] = df["time"].dt.month
    clim = df.groupby("cal_month")["SST"].transform("mean")
    df["nino34_anom"] = df["SST"] - clim
    return df[["time", "nino34_anom"]]


def anomaly(series, cal_month):
    clim = pd.Series(series).groupby(cal_month).transform("mean")
    return series - clim.values


def corr_at_lag(a, b, lag, n):
    if lag >= 0:
        return np.corrcoef(a[: n - lag], b[lag:])[0, 1]
    return np.corrcoef(a[-lag:], b[: n + lag])[0, 1]


def best_leading(a, b):
    n = len(a)
    best_r, best_lag = 0, 1
    for lag in range(1, 13):
        r = corr_at_lag(a, b, lag, n)
        if abs(r) > abs(best_r):
            best_r, best_lag = r, lag
    return best_r, best_lag


def partial_corr_tau3(vol_anom, nino_anom, tau=3):
    n = len(nino_anom)
    n34_t = nino_anom[: n - tau]
    n34_future = nino_anom[tau:]
    v_t = vol_anom[: n - tau]
    r_yv = np.corrcoef(n34_future, v_t)[0, 1]
    r_yx = np.corrcoef(n34_future, n34_t)[0, 1]
    r_xv = np.corrcoef(n34_t, v_t)[0, 1]
    denom = np.sqrt((1 - r_yx**2) * (1 - r_xv**2))
    return (r_yv - r_yx * r_xv) / denom if denom != 0 else np.nan


def main():
    years = range(1980, 2024)
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in years),
        combine="by_coords",
        parallel=False,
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

    print(f"Loading {n_t} months over the full 120E-80W box (once)...")
    T_all = TEMP.values  # (time, depth, lat, lon)

    # per-timestep volumes at each western boundary, both thresholds
    v20 = {w: np.empty(n_t) for w in WEST_BOUNDARIES}
    v24 = {w: np.empty(n_t) for w in WEST_BOUNDARIES}
    for t in range(n_t):
        Tt = T_all[t]
        mask20_full = Tt >= 20
        mask24_full = Tt >= 24
        for w in WEST_BOUNDARIES:
            lon_mask = lon >= w
            v20[w][t] = (mask20_full[:, :, lon_mask] * V[:, :, lon_mask]).sum()
            v24[w][t] = (mask24_full[:, :, lon_mask] * V[:, :, lon_mask]).sum()
        if (t + 1) % 100 == 0:
            print(f"  {t + 1}/{n_t}")

    time_s = pd.to_datetime(time)
    cal_month = time_s.month.values
    nino34 = load_nino34_anom().set_index("time").reindex(time_s)["nino34_anom"].values

    rows = []
    for w in WEST_BOUNDARIES:
        v20_anom_full = anomaly(v20[w], cal_month)
        v24_anom_full = anomaly(v24[w], cal_month)
        for period_name, (start, end) in PERIODS.items():
            mask = (time_s >= start) & (time_s <= end)
            idx = np.where(mask)[0]
            nino_sub = nino34[idx]
            for label, series_anom_full in [("V20", v20_anom_full), ("V24", v24_anom_full)]:
                vol_sub = series_anom_full[idx]
                best_r, best_lag = best_leading(vol_sub, nino_sub)
                pcorr = partial_corr_tau3(vol_sub, nino_sub)
                rows.append(
                    dict(
                        west_boundary=w,
                        period=period_name,
                        series=label,
                        best_lead_r=best_r,
                        best_lead_lag=best_lag,
                        partial_corr_tau3=pcorr,
                    )
                )

    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/western_boundary_sweep.csv", index=False)
    print(out.to_string(index=False))

    # plot: best_lead_r and partial_corr_tau3 vs western boundary, one panel per period
    fig, axes = plt.subplots(2, 3, figsize=(16, 8), sharex=True)
    for col_idx, period_name in enumerate(PERIODS):
        for label, color in [("V20", "tab:blue"), ("V24", "tab:orange")]:
            sub = out[(out["period"] == period_name) & (out["series"] == label)].sort_values("west_boundary")
            axes[0, col_idx].plot(sub["west_boundary"], sub["best_lead_r"], "o-", color=color, label=label)
            axes[1, col_idx].plot(sub["west_boundary"], sub["partial_corr_tau3"], "o-", color=color, label=label)
        axes[0, col_idx].set_title(period_name)
        axes[0, col_idx].axvline(150, color="gray", linestyle=":", label="this paper's box" if col_idx == 0 else None)
        axes[1, col_idx].axvline(150, color="gray", linestyle=":")
        axes[1, col_idx].set_xlabel("Western boundary (°E)")
        axes[0, col_idx].grid(alpha=0.3)
        axes[1, col_idx].grid(alpha=0.3)
    axes[0, 0].set_ylabel("Best leading r vs Nino3.4")
    axes[1, 0].set_ylabel("Partial corr (tau=3mo), beats persistence")
    axes[0, 0].legend(fontsize=8)
    fig.suptitle("Western boundary sweep (eastern edge fixed at 80W)")
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/western_boundary_sweep.png", dpi=150, bbox_inches="tight")
    print(f"\nSaved figure to {OUT_DIR}/western_boundary_sweep.png")


if __name__ == "__main__":
    main()
