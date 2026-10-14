"""O. Block-bootstrap intervals for differences between lead correlations when the best lead lag (1-12 months) is RE-SELECTED within every
resample, so that the interval includes the uncertainty of choosing the lag (the intervals of analysis E hold each lag fixed).
Pair-intact moving blocks of 12 and 24 months, 2000 resamples; the difference is r_a(best lag of a) - r_b(best lag of b).
Also includes the conventional WWV from interpolated 20 C depths (04_lead_lag/interpolated_z20_wwv.py).  Writes O_lag_reselection_bootstrap.csv.
"""

import os as _os, sys as _sys

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

TL = f"{RES}/04_lead_lag"
ts = pd.read_csv(f"{RES}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[
    ["time", "V_total24", "V20"]
].rename(columns={"V_total24": "V24_box150", "V20": "V20_box150"})
w = pd.read_csv(f"{TL}/conventional_wwv_monthly.csv", parse_dates=["time"]).rename(
    columns={"WWV_conventional": "V20_box120"}
)
wi = pd.read_csv(f"{TL}/conventional_wwv_interpolated_monthly.csv", parse_dates=["time"]).rename(
    columns={"WWV_interp20": "Z20_box120"}
)
b120 = pd.read_csv(f"{TL}/box120_extras_monthly.csv", parse_dates=["time"])
df = (
    ts.merge(w, on="time")
    .merge(wi, on="time")
    .merge(b120, on="time")
    .merge(load_sst("Nino3.4"), on="time")
    .sort_values("time")
    .reset_index(drop=True)
)
SER = ["V24_box150", "V20_box150", "V24_box120", "V20_box120", "Z20_box120"]
for c in SER + ["SST"]:
    df[c + "_a"] = df[c] - df[c].groupby(df.time.dt.month).transform("mean")
y = df["SST_a"].values
n = len(y)
LAGS = list(range(1, 13))


def best_r(x, yy_idx, idx):
    rs = [np.corrcoef(x[idx], y[yy_idx + l])[0, 1] for l in LAGS]
    k = int(np.argmax(rs))
    return rs[k], LAGS[k]


def full_best(x):
    rs = [np.corrcoef(x[: n - l], y[l:])[0, 1] for l in LAGS]  # all available pairs, as in analysis E
    k = int(np.argmax(rs))
    return rs[k], LAGS[k]


obs = {s: full_best(df[s + "_a"].values) for s in SER}
PAIRS = [
    ("V24_box150", "V20_box120"),
    ("V24_box150", "Z20_box120"),
    ("V20_box150", "V20_box120"),
    ("V24_box120", "V20_box120"),
    ("V24_box150", "V24_box120"),
    ("V24_box150", "V20_box150"),
]
rng = np.random.default_rng(23)
B = 2000
rows = []
for block in (12, 24):
    nb = int(np.ceil((n - 12) / block))
    draws = [
        np.concatenate([np.arange(s, s + block) for s in rng.integers(0, n - 12 - block, size=nb)])[: n - 12]
        for _ in range(B)
    ]
    cache = {s: np.array([best_r(df[s + "_a"].values, idx, idx) for idx in draws]) for s in SER}
    for a, b in PAIRS:
        d = cache[a][:, 0] - cache[b][:, 0]
        lo, hi = np.percentile(d, [2.5, 97.5])
        rows.append(
            dict(
                comparison=f"{a} - {b}",
                block_months=block,
                observed_diff=obs[a][0] - obs[b][0],
                lag_a=obs[a][1],
                lag_b=obs[b][1],
                ci_lo=lo,
                ci_hi=hi,
                share_resamples_a_larger=float((d > 0).mean()),
            )
        )
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/O_lag_reselection_bootstrap.csv", index=False)
print({s: (round(v[0], 3), v[1]) for s, v in obs.items()})
print(R.round(3).to_string(index=False))
