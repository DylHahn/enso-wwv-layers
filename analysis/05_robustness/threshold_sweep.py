"""Lead correlation and persistence-beating partial correlation (tau = 3, 6, 9 months) as the volume threshold is varied from 20 to 27 C
(150E-80W box fixed).  Writes threshold_sweep.csv and threshold_sweep.png.  Needs GODAS_DIR.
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
BOX = dict(lat=slice(-5, 5), lon=slice(150, 280))
DEPTH_MAX = 250
OUT_DIR = RESULTS + "/05_robustness"
THRESHOLDS = list(range(20, 28))  # 20..27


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


def partial_and_r2(vol_anom, nino_anom, tau):
    n = len(nino_anom)
    n34_t = nino_anom[: n - tau]
    n34_future = nino_anom[tau:]
    v_t = vol_anom[: n - tau]
    v_t_std = (v_t - v_t.mean()) / v_t.std()

    X0 = np.column_stack([np.ones_like(n34_t), n34_t])
    beta0, *_ = np.linalg.lstsq(X0, n34_future, rcond=None)
    resid0 = n34_future - X0 @ beta0
    r2_base = 1 - (resid0 @ resid0) / ((n34_future - n34_future.mean()) ** 2).sum()

    X1 = np.column_stack([np.ones_like(n34_t), n34_t, v_t_std])
    beta1, *_ = np.linalg.lstsq(X1, n34_future, rcond=None)
    resid1 = n34_future - X1 @ beta1
    r2_full = 1 - (resid1 @ resid1) / ((n34_future - n34_future.mean()) ** 2).sum()

    r_yv = np.corrcoef(n34_future, v_t)[0, 1]
    r_yx = np.corrcoef(n34_future, n34_t)[0, 1]
    r_xv = np.corrcoef(n34_t, v_t)[0, 1]
    denom = np.sqrt((1 - r_yx**2) * (1 - r_xv**2))
    pcorr = (r_yv - r_yx * r_xv) / denom if denom != 0 else np.nan
    return pcorr, r2_full - r2_base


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

    print(f"Loading {n_t} months over the 150E-80W box (once)...")
    T_all = TEMP.values

    vols = {thr: np.empty(n_t) for thr in THRESHOLDS}
    for t in range(n_t):
        Tt = T_all[t]
        for thr in THRESHOLDS:
            vols[thr][t] = ((Tt >= thr) * V).sum()
        if (t + 1) % 100 == 0:
            print(f"  {t + 1}/{n_t}")

    time_s = pd.to_datetime(time)
    cal_month = time_s.month.values
    nino34 = load_nino34_anom().set_index("time").reindex(time_s)["nino34_anom"].values

    rows = []
    for thr in THRESHOLDS:
        vol_anom = anomaly(vols[thr], cal_month)
        best_r, best_lag = best_leading(vol_anom, nino34)
        for tau in [3, 6, 9]:
            pcorr, r2_gain = partial_and_r2(vol_anom, nino34, tau)
            rows.append(
                dict(
                    threshold=thr,
                    tau=tau,
                    best_lead_r=best_r,
                    best_lead_lag=best_lag,
                    partial_corr=pcorr,
                    R2_gain=r2_gain,
                )
            )

    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/threshold_sweep.csv", index=False)
    print(out.to_string(index=False))

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    best_only = out.drop_duplicates("threshold")
    axes[0].plot(best_only["threshold"], best_only["best_lead_r"], "o-", color="black")
    axes[0].set_xlabel("Volume threshold (°C)")
    axes[0].set_ylabel("Best leading r vs Nino3.4")
    axes[0].axvline(24, color="gray", linestyle=":", label="this paper's V_total threshold")
    axes[0].axvline(26, color="gray", linestyle="--", label="this paper's V1 threshold")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    for tau, color in [(3, "tab:blue"), (6, "tab:orange"), (9, "tab:green")]:
        sub = out[out["tau"] == tau]
        axes[1].plot(sub["threshold"], sub["partial_corr"], "o-", color=color, label=f"tau={tau}mo")
    axes[1].set_xlabel("Volume threshold (°C)")
    axes[1].set_ylabel("Partial corr (beats persistence)")
    axes[1].axvline(24, color="gray", linestyle=":")
    axes[1].axvline(26, color="gray", linestyle="--")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    fig.suptitle("Threshold sweep, 150E-80W box")
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/threshold_sweep.png", dpi=150, bbox_inches="tight")
    print(f"\nSaved figure to {OUT_DIR}/threshold_sweep.png")


if __name__ == "__main__":
    main()
