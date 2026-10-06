"""Task 4 (enso_revision_plan.md): lead-lag analysis. Monthly anomalies for
V1, V2, V_total (>=24C), and conventional WWV (>=20C, 120E-80W), lagged
correlation with Nino 3.4 anomaly at lags -12..+12 months (positive lag =
volume leads), with 95% significance accounting for autocorrelation via
effective sample size (Chelton 1983 / Davis 1976 approach).

Question: does either layer lead Nino 3.4 better or earlier than
conventional WWV? Literature benchmarks: WWV leads ~6mo, r~0.71 (Singh &
Delcroix 2013); WWV leads ~4mo r~0.66, D20 leads ~3mo r~0.72 (Clarke & Zhang
2019).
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


def anomaly(df, col):
    cal_month = df["time"].dt.month
    clim = df.groupby(cal_month)[col].transform("mean")
    return df[col] - clim


def lag_corr_with_sig(x, y, lags):
    """x, y: pandas Series indexed by consecutive months (same index). Positive
    lag means x leads y: correlate x[t] with y[t+lag]."""
    rows = []
    n_total = len(x)
    for lag in lags:
        if lag >= 0:
            xs = x.iloc[: n_total - lag].values
            ys = y.iloc[lag:].values
        else:
            xs = x.iloc[-lag:].values
            ys = y.iloc[: n_total + lag].values
        n = len(xs)
        r = np.corrcoef(xs, ys)[0, 1]

        # effective sample size (Chelton 1983): N_eff = N*(1-r1x*r1y)/(1+r1x*r1y)
        r1x = np.corrcoef(xs[:-1], xs[1:])[0, 1]
        r1y = np.corrcoef(ys[:-1], ys[1:])[0, 1]
        denom = 1 + r1x * r1y
        n_eff = n * (1 - r1x * r1y) / denom if denom != 0 else n
        n_eff = max(n_eff, 4)  # guard

        # 95% critical r from effective dof via t-distribution
        t_crit = stats.t.ppf(0.975, df=n_eff - 2)
        r_crit = t_crit / np.sqrt(n_eff - 2 + t_crit ** 2)

        rows.append(dict(lag=lag, r=r, n=n, n_eff=n_eff, r_crit_95=r_crit,
                          significant=abs(r) > r_crit))
    return pd.DataFrame(rows)


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])
    wwv = pd.read_csv(WWV_PATH, parse_dates=["time"])
    nino34 = load_nino34_anom()

    df = ts.merge(wwv, on="time").merge(nino34, on="time")
    df = df.sort_values("time").reset_index(drop=True)

    for col in ["V1", "V2", "V_total24", "WWV_conventional"]:
        df[f"{col}_anom"] = anomaly(df, col)

    results = {}
    for col in ["V1", "V2", "V_total24", "WWV_conventional"]:
        res = lag_corr_with_sig(df[f"{col}_anom"], df["nino34_anom"], LAGS)
        results[col] = res
        res.to_csv(f"{OUT_DIR}/lagcorr_{col}.csv", index=False)

        best_idx = res["r"].abs().idxmax()
        best = res.loc[best_idx]
        print(f"{col}: best |r| = {best['r']:.3f} at lag {best['lag']:+d} "
              f"(positive lag = volume leads), significant={best['significant']}, "
              f"n_eff={best['n_eff']:.1f}")

    # --- figure: all four lag-correlation curves ---
    fig, ax = plt.subplots(figsize=(11, 6))
    labels = {"V1": "V1 (>=26C)", "V2": "V2 (24-26C)",
              "V_total24": "V_total (>=24C)", "WWV_conventional": "Conventional WWV (>=20C, 120E-80W)"}
    colors = {"V1": "tab:red", "V2": "tab:blue", "V_total24": "tab:purple", "WWV_conventional": "black"}
    for col, res in results.items():
        ax.plot(res["lag"], res["r"], label=labels[col], color=colors[col], linewidth=2)
    ax.axhline(0, color="gray", linewidth=0.8)
    ax.axvline(0, color="gray", linewidth=0.8, linestyle=":")
    # approximate significance band using WWV_conventional's r_crit profile (shown as shaded reference)
    ref = results["WWV_conventional"]
    ax.fill_between(ref["lag"], -ref["r_crit_95"], ref["r_crit_95"], color="gray", alpha=0.15,
                     label="~95% significance (conventional WWV's n_eff)")
    ax.set_xlabel("Lag (months) -- positive = volume leads Nino 3.4")
    ax.set_ylabel("Correlation with Nino 3.4 anomaly")
    ax.set_title("Lead-lag correlation: layer volumes and conventional WWV vs. Nino 3.4")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    fig.savefig(f"{OUT_DIR}/lag_correlation_all.png", dpi=150, bbox_inches="tight")
    print(f"\nSaved figure to {OUT_DIR}/lag_correlation_all.png")


if __name__ == "__main__":
    main()
