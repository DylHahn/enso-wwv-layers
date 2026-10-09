"""E. Like-for-like WWV comparison: separates the BOX effect (150E-80W vs 120E-80W) from the THRESHOLD effect (>=24 C vs >=20 C).
Series (all volumes of the upper 250 m, 5S-5N): V24@150E (this paper's V_total), V20@150E, V24@120E, V20@120E (conventional WWV).
Anomalies = deviations from each series' own 1980-2023 monthly climatology; Nino 3.4 anomaly from the pinned PSL file.
Lag correlation r(lag) with the volume leading Nino 3.4 by `lag` months, lags -12..12.
Bootstrap of correlation DIFFERENCES (2000 resamples), moving blocks of 12 and 24 months, two variants:
  'existing'    : as results/04_lead_lag/followups.py -- resample the three monthly series with the same block indices, THEN apply the lag
                  (lagged pairs that straddle a block seam mix two blocks);
  'pair-intact' : draw block indices t from the original record and use the original pairs (x[t], y[t+lag]) -- every lagged pair stays intact.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

TL = f"{RES}/04_lead_lag"
ts = pd.read_csv(f"{RES}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[
    ["time", "V_total24", "V20"]
].rename(columns={"V_total24": "V24_box150", "V20": "V20_box150"})
w = pd.read_csv(f"{TL}/conventional_wwv_monthly.csv", parse_dates=["time"]).rename(
    columns={"WWV_conventional": "V20_box120"}
)
b120 = pd.read_csv(f"{TL}/box120_extras_monthly.csv", parse_dates=["time"])
sst = load_sst("Nino3.4")
df = ts.merge(w, on="time").merge(b120, on="time").merge(sst, on="time").sort_values("time").reset_index(drop=True)


def anom(s):
    return s - s.groupby(df.time.dt.month).transform("mean")


for c in ("V24_box150", "V20_box150", "V24_box120", "V20_box120", "D20_box120", "SST"):
    df[c + "_a"] = anom(df[c])
y = df["SST_a"].values
n = len(y)


def r_lag(x, yy, lag):
    return np.corrcoef(x[: n - lag], yy[lag:])[0, 1] if lag >= 0 else np.corrcoef(x[-lag:], yy[: n + lag])[0, 1]


SER = ["V24_box150", "V20_box150", "V24_box120", "V20_box120"]
rows = []
best = {}
for s in SER:
    x = df[s + "_a"].values
    rr = {lag: r_lag(x, y, lag) for lag in range(-12, 13)}
    bl = max([l for l in rr if l > 0], key=lambda l: rr[l])
    best[s] = bl
    rows.append(dict(series=s, best_leading_lag=bl, r_best=rr[bl], r_lag3=rr[3], r_lag4=rr[4], r_lag5=rr[5]))
L = pd.DataFrame(rows)
print(L.round(3).to_string(index=False))
L.to_csv(f"{OUT}/E_lag_correlations.csv", index=False)
print("(existing files: V24_box150 0.709@3, V20_box150 0.663@3, V24_box120 0.540@4, V20_box120 0.524@5)")
PAIRS = [
    ("V24_box150", "V20_box120", "headline: this paper's volume minus conventional WWV"),
    ("V20_box150", "V20_box120", "BOX effect at 20 C (150E vs 120E)"),
    ("V24_box120", "V20_box120", "THRESHOLD effect in the 120E box (24 vs 20 C)"),
    ("V24_box150", "V24_box120", "BOX effect at 24 C (150E vs 120E)"),
    ("V24_box150", "V20_box150", "THRESHOLD effect in the 150E box (24 vs 20 C)"),
]
B = 2000
rng = np.random.default_rng(11)
out = []


def boot_diff(sa, sb, la, lb, block, variant):
    xa, xb = df[sa + "_a"].values, df[sb + "_a"].values
    d = np.empty(B)
    nb = int(np.ceil(n / block))
    for i in range(B):
        if variant == "existing":
            idx = np.concatenate([np.arange(s, s + block) for s in rng.integers(0, n - block, size=nb)])[:n]
            d[i] = r_lag(xa[idx], y[idx], la) - r_lag(xb[idx], y[idx], lb)
        else:
            m = max(la, lb)
            idx = np.concatenate([np.arange(s, s + block) for s in rng.integers(0, n - m - block, size=nb)])[:n]
            d[i] = np.corrcoef(xa[idx], y[idx + la])[0, 1] - np.corrcoef(xb[idx], y[idx + lb])[0, 1]
    return d


for sa, sb, desc in PAIRS:
    for lagmode in ("own best lag", "common lag 3"):
        la, lb = (best[sa], best[sb]) if lagmode == "own best lag" else (3, 3)
        obs = r_lag(df[sa + "_a"].values, y, la) - r_lag(df[sb + "_a"].values, y, lb)
        for variant in ("existing", "pair-intact"):
            for block in (12, 24):
                d = boot_diff(sa, sb, la, lb, block, variant)
                lo, hi = np.percentile(d, [2.5, 97.5])
                out.append(
                    dict(
                        comparison=f"{sa} - {sb}",
                        description=desc,
                        lags=lagmode,
                        lag_a=la,
                        lag_b=lb,
                        bootstrap=variant,
                        block_months=block,
                        observed_diff=obs,
                        ci_lo=lo,
                        ci_hi=hi,
                    )
                )
O = pd.DataFrame(out)
O.to_csv(f"{OUT}/E_block_bootstrap_differences.csv", index=False)
pd.set_option("display.width", 250)
print(
    O[O.lags == "own best lag"]
    .pivot_table(
        index=["comparison", "observed_diff"], columns=["bootstrap", "block_months"], values=["ci_lo", "ci_hi"]
    )
    .round(3)
    .to_string()
)
print("\ncommon lag 3:")
print(
    O[O.lags == "common lag 3"]
    .pivot_table(
        index=["comparison", "observed_diff"], columns=["bootstrap", "block_months"], values=["ci_lo", "ci_hi"]
    )
    .round(3)
    .to_string()
)
