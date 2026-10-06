"""Task 4 follow-ups (requested after the initial lead-lag pass):
1. Fair comparison: V20 and V24 over BOTH boxes (150E-80W, 120E-80W) -> 4
   series, repeat lag correlations for all, plus D20 (isotherm depth,
   120E-80W) for the direct Clarke & Zhang 3-month r=0.72 benchmark.
2. Significance of the V_total24(150box) vs WWV(120box,20C) difference via
   block bootstrap (block length 12 months).
3. Beat persistence: regress Nino3.4(t+tau) on [Nino3.4(t), volume(t)] for
   tau=3,6,9 months; report volume's partial correlation and R^2 gain.
4. Period split: repeat lag correlations for 1980-1999 and 2000-2023
   separately, for all 4 volume series + D20.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TS_PATH = RESULTS + "/task1_relabeling/monthly_timeseries.csv"
WWV_PATH = RESULTS + "/task4_leadlag/conventional_wwv_monthly.csv"
BOX120_PATH = RESULTS + "/task4_leadlag/box120_extras_monthly.csv"
OUT_DIR = RESULTS + "/task4_leadlag"
LAGS = range(-12, 13)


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


def lag_corr(x, y, lags):
    n_total = len(x)
    rows = []
    for lag in lags:
        if lag >= 0:
            xs = x.iloc[: n_total - lag].values
            ys = y.iloc[lag:].values
        else:
            xs = x.iloc[-lag:].values
            ys = y.iloc[: n_total + lag].values
        n = len(xs)
        r = np.corrcoef(xs, ys)[0, 1]
        r1x = np.corrcoef(xs[:-1], xs[1:])[0, 1]
        r1y = np.corrcoef(ys[:-1], ys[1:])[0, 1]
        denom = 1 + r1x * r1y
        n_eff = n * (1 - r1x * r1y) / denom if denom != 0 else n
        n_eff = max(n_eff, 4)
        t_crit = stats.t.ppf(0.975, df=n_eff - 2)
        r_crit = t_crit / np.sqrt(n_eff - 2 + t_crit ** 2)
        rows.append(dict(lag=lag, r=r, n=n, n_eff=n_eff, r_crit_95=r_crit,
                          significant=abs(r) > r_crit))
    return pd.DataFrame(rows)


def build_master_df():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])
    wwv = pd.read_csv(WWV_PATH, parse_dates=["time"])
    box120 = pd.read_csv(BOX120_PATH, parse_dates=["time"])
    nino34 = load_nino34_anom()
    df = ts.merge(wwv, on="time").merge(box120, on="time").merge(nino34, on="time")
    df = df.sort_values("time").reset_index(drop=True)
    df = df.rename(columns={"V20": "V20_box150", "V_total24": "V24_box150",
                             "WWV_conventional": "V20_box120"})
    for col in ["V20_box150", "V20_box120", "V24_box150", "V24_box120", "D20_box120"]:
        df[f"{col}_anom"] = anomaly_by_month(df, col)
    return df


def section1_fair_comparison(df):
    print("=" * 70)
    print("1. Fair comparison: V20/V24 over both boxes, plus D20")
    print("=" * 70)
    series = ["V20_box150", "V24_box150", "V20_box120", "V24_box120"]
    results = {}
    for col in series:
        res = lag_corr(df[f"{col}_anom"], df["nino34_anom"], LAGS)
        results[col] = res
        res.to_csv(f"{OUT_DIR}/lagcorr_{col}.csv", index=False)
        pos = res[res["lag"] > 0]
        best = pos.loc[pos["r"].abs().idxmax()]
        print(f"{col:14s}: best leading r={best['r']:+.3f} at lag+{best['lag']:.0f} "
              f"(sig={best['significant']})")

    d20_res = lag_corr(df["D20_box120_anom"], df["nino34_anom"], LAGS)
    d20_res.to_csv(f"{OUT_DIR}/lagcorr_D20_box120.csv", index=False)
    lag3 = d20_res[d20_res["lag"] == 3].iloc[0]
    print(f"\nD20_box120 at lag+3 (Clarke & Zhang benchmark lag): r={lag3['r']:+.3f} "
          f"(C&Z report r=0.72) -- sig={lag3['significant']}")
    pos = d20_res[d20_res["lag"] > 0]
    best = pos.loc[pos["r"].abs().idxmax()]
    print(f"D20_box120 best leading: r={best['r']:+.3f} at lag+{best['lag']:.0f}")

    fig, ax = plt.subplots(figsize=(11, 6))
    labels = {"V20_box150": "V20, 150E-80W box", "V24_box150": "V24, 150E-80W box (=V_total, Task 4 main)",
              "V20_box120": "V20, 120E-80W box (=conventional WWV)", "V24_box120": "V24, 120E-80W box"}
    for col, res in results.items():
        ax.plot(res["lag"], res["r"], label=labels[col], linewidth=2)
    ax.plot(d20_res["lag"], d20_res["r"], label="D20 (isotherm depth), 120E-80W", linewidth=2,
            color="black", linestyle="--")
    ax.axhline(0, color="gray", linewidth=0.8)
    ax.axvline(0, color="gray", linewidth=0.8, linestyle=":")
    ax.set_xlabel("Lag (months) -- positive = leads Nino 3.4")
    ax.set_ylabel("Correlation with Nino 3.4 anomaly")
    ax.set_title("Fair comparison: volume threshold x box choice, plus D20")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    fig.savefig(f"{OUT_DIR}/lag_correlation_fair_comparison.png", dpi=150, bbox_inches="tight")
    print(f"Saved figure to {OUT_DIR}/lag_correlation_fair_comparison.png")
    return results, d20_res


def section2_block_bootstrap(df, n_boot=1000, block_len=12, seed=0):
    print("\n" + "=" * 70)
    print("2. Block bootstrap: is V24_box150@lag+3 significantly different from V20_box120@lag+5?")
    print("=" * 70)
    rng = np.random.default_rng(seed)
    x1 = df["V24_box150_anom"].values
    x2 = df["V20_box120_anom"].values
    y = df["nino34_anom"].values
    n = len(y)

    def corr_at_lag(a, b, lag):
        if lag >= 0:
            return np.corrcoef(a[: n - lag], b[lag:])[0, 1]
        return np.corrcoef(a[-lag:], b[: n + lag])[0, 1]

    obs_r1 = corr_at_lag(x1, y, 3)
    obs_r2 = corr_at_lag(x2, y, 5)
    obs_diff = obs_r1 - obs_r2
    print(f"Observed: r(V24_box150, lag+3) = {obs_r1:.4f}, r(V20_box120, lag+5) = {obs_r2:.4f}, "
          f"diff = {obs_diff:+.4f}")

    n_blocks = int(np.ceil(n / block_len))
    diffs = np.empty(n_boot)
    for b in range(n_boot):
        starts = rng.integers(0, n - block_len, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
        x1b, x2b, yb = x1[idx], x2[idx], y[idx]
        try:
            r1b = corr_at_lag(x1b, yb, 3)
            r2b = corr_at_lag(x2b, yb, 5)
            diffs[b] = r1b - r2b
        except Exception:
            diffs[b] = np.nan
    diffs = diffs[~np.isnan(diffs)]
    ci_lo, ci_hi = np.percentile(diffs, [2.5, 97.5])
    p_value = 2 * min((diffs >= 0).mean(), (diffs <= 0).mean())
    print(f"Block bootstrap (n={len(diffs)}, block={block_len}mo): "
          f"diff 95% CI = [{ci_lo:+.4f}, {ci_hi:+.4f}], two-sided p = {p_value:.3f}")

    out = pd.DataFrame({"observed_r1_V24_box150_lag3": [obs_r1],
                         "observed_r2_V20_box120_lag5": [obs_r2],
                         "observed_diff": [obs_diff],
                         "ci_lo": [ci_lo], "ci_hi": [ci_hi], "p_value": [p_value]})
    out.to_csv(f"{OUT_DIR}/block_bootstrap_difference_test.csv", index=False)
    return out


def section3_beat_persistence(df):
    print("\n" + "=" * 70)
    print("3. Beat persistence: Nino3.4(t+tau) ~ Nino3.4(t) + volume(t)")
    print("=" * 70)
    series = ["V20_box150", "V24_box150", "V20_box120", "V24_box120", "D20_box120"]
    y_full = df["nino34_anom"].values
    n = len(y_full)
    rows = []
    for tau in [3, 6, 9]:
        n34_t = y_full[: n - tau]
        n34_future = y_full[tau:]
        for col in series:
            v_t = df[f"{col}_anom"].values[: n - tau]
            # standardize before regression -- volume anomalies are O(1e14),
            # Nino3.4 anomalies are O(1); mixing these raw in the same
            # np.linalg.lstsq design matrix causes severe numerical
            # ill-conditioning (confirmed: produced impossible negative
            # in-sample R^2 gains before this fix -- OLS R^2 cannot decrease
            # when adding a predictor to the same training data)
            v_t = (v_t - v_t.mean()) / v_t.std()

            # baseline: Nino3.4(t+tau) ~ Nino3.4(t)
            X0 = np.column_stack([np.ones_like(n34_t), n34_t])
            beta0, *_ = np.linalg.lstsq(X0, n34_future, rcond=None)
            resid0 = n34_future - X0 @ beta0
            r2_base = 1 - (resid0 @ resid0) / ((n34_future - n34_future.mean()) ** 2).sum()

            # full: + volume(t)
            X1 = np.column_stack([np.ones_like(n34_t), n34_t, v_t])
            beta1, *_ = np.linalg.lstsq(X1, n34_future, rcond=None)
            resid1 = n34_future - X1 @ beta1
            r2_full = 1 - (resid1 @ resid1) / ((n34_future - n34_future.mean()) ** 2).sum()

            # partial correlation of v_t with n34_future, controlling for n34_t
            r_yv = np.corrcoef(n34_future, v_t)[0, 1]
            r_yx = np.corrcoef(n34_future, n34_t)[0, 1]
            r_xv = np.corrcoef(n34_t, v_t)[0, 1]
            denom = np.sqrt((1 - r_yx ** 2) * (1 - r_xv ** 2))
            pcorr = (r_yv - r_yx * r_xv) / denom if denom != 0 else np.nan

            rows.append(dict(tau=tau, series=col, R2_persistence_only=r2_base,
                              R2_with_volume=r2_full, R2_gain=r2_full - r2_base,
                              partial_corr_volume=pcorr))
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/beat_persistence.csv", index=False)
    print(out.to_string(index=False))
    return out


def section4_period_split(df):
    print("\n" + "=" * 70)
    print("4. Period split: 1980-1999 vs 2000-2023")
    print("=" * 70)
    series = ["V20_box150", "V24_box150", "V20_box120", "V24_box120", "D20_box120"]
    rows = []
    for period_name, (start, end) in [("1980-1999", ("1980-01-01", "1999-12-31")),
                                        ("2000-2023", ("2000-01-01", "2023-12-31"))]:
        sub = df[(df["time"] >= start) & (df["time"] <= end)].reset_index(drop=True)
        for col in series:
            res = lag_corr(sub[f"{col}_anom"], sub["nino34_anom"], LAGS)
            pos = res[res["lag"] > 0]
            best = pos.loc[pos["r"].abs().idxmax()]
            rows.append(dict(period=period_name, series=col, best_lead_lag=best["lag"],
                              best_lead_r=best["r"], significant=best["significant"],
                              n_eff=best["n_eff"]))
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/period_split.csv", index=False)
    print(out.to_string(index=False))
    return out


if __name__ == "__main__":
    df = build_master_df()
    section1_fair_comparison(df)
    section2_block_bootstrap(df)
    section3_beat_persistence(df)
    section4_period_split(df)
