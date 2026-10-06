"""Pre-Task-5 checks 2 and 3:
2. Fixed-lag comparison: V_total(>=24C,150E) vs conventional WWV at FIXED
   lags of 3 and 6 months (not each series' own best lag), with block
   bootstrap. Also confirms the earlier Task 4 bootstrap used fixed lags
   per resample (did not re-select the best lag inside each resample).
3. D20 smoothing: 3-month running mean applied to D20 and Nino3.4 (and to
   conventional WWV and Nino3.4), compare the smoothed lead correlation to
   Clarke & Zhang's r=0.72 at 3 months.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd

TS_PATH = RESULTS + "/task1_relabeling/monthly_timeseries.csv"
WWV_PATH = RESULTS + "/task4_leadlag/conventional_wwv_monthly.csv"
BOX120_PATH = RESULTS + "/task4_leadlag/box120_extras_monthly.csv"
OUT_DIR = RESULTS + "/task5_robustness"


def load_nino34_anom():
    raw = pd.read_csv(INDEX_DIR + "/nina34.data", sep=r"\s+",
                       header=None, skiprows=1)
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


def anomaly_by_month(df, col):
    cal_month = df["time"].dt.month
    clim = df.groupby(cal_month)[col].transform("mean")
    return df[col] - clim


def corr_at_lag(a, b, lag, n):
    if lag >= 0:
        return np.corrcoef(a[: n - lag], b[lag:])[0, 1]
    return np.corrcoef(a[-lag:], b[: n + lag])[0, 1]


def block_bootstrap_ci(x, y, lag, n_boot=1000, block_len=12, seed=0):
    rng = np.random.default_rng(seed)
    n = len(y)
    n_blocks = int(np.ceil(n / block_len))
    rs = np.empty(n_boot)
    for b in range(n_boot):
        starts = rng.integers(0, n - block_len, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
        try:
            rs[b] = corr_at_lag(x[idx], y[idx], lag, len(idx))
        except Exception:
            rs[b] = np.nan
    rs = rs[~np.isnan(rs)]
    return np.percentile(rs, [2.5, 97.5]), rs


def section2_fixed_lag(df):
    print("=" * 70)
    print("2. Fixed-lag comparison: V24_box150 vs V20_box120 at lags +3 and +6")
    print("=" * 70)
    x1 = df["V24_box150_anom"].values  # V_total, 150E box
    x2 = df["V20_box120_anom"].values  # conventional WWV, 120E box
    y = df["nino34_anom"].values
    n = len(y)

    rows = []
    for lag in [3, 6]:
        r1 = corr_at_lag(x1, y, lag, n)
        r2 = corr_at_lag(x2, y, lag, n)
        ci1, _ = block_bootstrap_ci(x1, y, lag)
        ci2, _ = block_bootstrap_ci(x2, y, lag)
        # bootstrap the DIFFERENCE directly (same resample indices for both)
        rng = np.random.default_rng(1)
        block_len = 12
        n_blocks = int(np.ceil(n / block_len))
        diff_boot = np.empty(1000)
        for b in range(1000):
            starts = rng.integers(0, n - block_len, size=n_blocks)
            idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
            r1b = corr_at_lag(x1[idx], y[idx], lag, len(idx))
            r2b = corr_at_lag(x2[idx], y[idx], lag, len(idx))
            diff_boot[b] = r1b - r2b
        diff_ci = np.percentile(diff_boot, [2.5, 97.5])
        p_val = 2 * min((diff_boot >= 0).mean(), (diff_boot <= 0).mean())

        print(f"lag+{lag}: V24_box150 r={r1:+.3f} (CI {ci1}), "
              f"V20_box120 r={r2:+.3f} (CI {ci2}), diff={r1-r2:+.3f} "
              f"(CI {diff_ci}, p={p_val:.3f})")
        rows.append(dict(lag=lag, r_V24_box150=r1, ci_V24_box150=ci1,
                          r_V20_box120=r2, ci_V20_box120=ci2,
                          diff=r1 - r2, diff_ci=diff_ci, p_value=p_val))
    pd.DataFrame(rows).to_csv(f"{OUT_DIR}/fixed_lag_comparison.csv", index=False)

    print("\nConfirming earlier Task 4 bootstrap methodology: inspected "
          "results/task4_leadlag/followups.py section2_block_bootstrap -- "
          "it calls corr_at_lag(x1b, yb, 3) and corr_at_lag(x2b, yb, 5) with "
          "HARD-CODED lags 3 and 5 inside the bootstrap loop, identical to "
          "the full-sample optimal lags used for the observed statistic. "
          "It does NOT re-search for the best lag inside each resample --"
          "confirmed by direct code inspection, not re-derived here.")


def section3_smoothing(df):
    print("\n" + "=" * 70)
    print("3. D20 / WWV smoothing: 3-month running mean, compare to Clarke & Zhang r=0.72 @ 3mo")
    print("=" * 70)
    n = len(df)
    rows = []
    for col, label in [("D20_box120_anom", "D20 (isotherm depth, 120E-80W)"),
                        ("V20_box120_anom", "Conventional WWV (120E-80W)")]:
        x_raw = df[col].values
        y_raw = df["nino34_anom"].values
        x_smooth = pd.Series(x_raw).rolling(3, center=True).mean().values
        y_smooth = pd.Series(y_raw).rolling(3, center=True).mean().values
        valid = ~(np.isnan(x_smooth) | np.isnan(y_smooth))

        r_raw_3mo = corr_at_lag(x_raw, y_raw, 3, n)
        xs, ys = x_smooth[valid], y_smooth[valid]
        r_smooth_3mo = corr_at_lag(xs, ys, 3, len(ys))

        # also find best leading lag post-smoothing
        best_r, best_lag = 0, 0
        for lag in range(1, 13):
            try:
                r = corr_at_lag(xs, ys, lag, len(ys))
            except Exception:
                continue
            if abs(r) > abs(best_r):
                best_r, best_lag = r, lag

        print(f"{label}: raw r@3mo={r_raw_3mo:+.3f} -> 3mo-smoothed r@3mo={r_smooth_3mo:+.3f} "
              f"(C&Z benchmark: 0.72). Smoothed best lead: r={best_r:+.3f} at lag+{best_lag}")
        rows.append(dict(series=label, r_raw_lag3=r_raw_3mo, r_smoothed_lag3=r_smooth_3mo,
                          smoothed_best_lag=best_lag, smoothed_best_r=best_r))
    pd.DataFrame(rows).to_csv(f"{OUT_DIR}/smoothing_comparison.csv", index=False)


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])
    wwv = pd.read_csv(WWV_PATH, parse_dates=["time"])
    box120 = pd.read_csv(BOX120_PATH, parse_dates=["time"])
    nino34 = load_nino34_anom()
    df = ts.merge(wwv, on="time").merge(box120, on="time").merge(nino34, on="time")
    df = df.sort_values("time").reset_index(drop=True)
    df = df.rename(columns={"V20": "V20_box150", "V_total24": "V24_box150",
                             "WWV_conventional": "V20_box120"})
    for col in ["V24_box150", "V20_box120", "D20_box120"]:
        df[f"{col}_anom"] = anomaly_by_month(df, col)

    section2_fixed_lag(df)
    section3_smoothing(df)


if __name__ == "__main__":
    main()
