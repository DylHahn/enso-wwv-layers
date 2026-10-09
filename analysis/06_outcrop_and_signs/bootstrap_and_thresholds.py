"""(A) Bootstrap 95% intervals (2000 resamples of the 14 complete El Nino and 16 La Nina seasons) for the central-Pacific diagnostics: 24 and 26 C
isotherm-depth swings, layer thickness and the V1 and V2 swings by band (bootstrap_mechanism.csv).
(B) Layer-threshold sensitivity of the opposite sign: V1(b) = T >= b and V2(b) = b-2 <= T < b for b = 24..28 C, sign of w_vol over 10 seeds
(threshold_sign_test.csv).  Needs GODAS_DIR on the first run (it writes a cache file next to its outputs).
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, sys
import numpy as np, pandas as pd, xarray as xr
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC

HERE = RESULTS + "/06_outcrop_and_signs"
os.makedirs(HERE, exist_ok=True)
ROOT = RESULTS + ""
sys.path.insert(0, f"{ANALYSIS}/01_volumes_composites")
from lon_depth_composite import isotherm_depth_2d  # noqa

sys.path.insert(0, f"{ANALYSIS}/05_robustness")

GODAS_DIR = GODAS_DIR + ""
LABELS = pd.read_csv(f"{ROOT}/03_event_labels/oni_djf_labels.csv")
THR = list(range(20, 29))
CACHE = f"{HERE}/godas_cache.npz"
rng = np.random.default_rng(0)

# ---------------- load GODAS once ----------------
if not os.path.exists(CACHE):
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)),
        combine="by_coords",
        parallel=False,
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"),
    )
    T = ds["pottmp"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280))
    lat, lon, depth = T["lat"].values, T["lon"].values, T["level"].values
    time = pd.to_datetime(T["time"].values)
    R = 6371000.0
    A = (
        R**2
        * np.cos(np.deg2rad(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lon)).reshape(1, -1)
    )
    V = np.gradient(depth).reshape(-1, 1, 1) * A[None]
    Tall = T.values
    w3 = np.cos(np.deg2rad(lat)).reshape(1, 1, -1, 1)
    Tz = np.nansum(Tall * w3, axis=2) / np.sum(w3 * ~np.isnan(Tall), axis=2)  # (time, depth, lon)
    Vge = np.array([[((Tall[t] >= th) * V).sum() for th in THR] for t in range(len(time))])  # (time, thr)
    np.savez(CACHE, lon=lon, depth=depth, time=time.values.astype("datetime64[ns]"), Tz=Tz, Vge=Vge)
d = np.load(CACHE, allow_pickle=True)
lon, depth, Tz, Vge = d["lon"], d["depth"], d["Tz"], d["Vge"]
time = pd.to_datetime(d["time"])
vge = lambda th: Vge[:, THR.index(th)]

# validation against the baseline V1/V2 series
base = pd.read_csv(f"{ROOT}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])
v1, v2 = vge(26), vge(24) - vge(26)
print(
    "baseline check  max rel diff V1: %.2e  V2: %.2e"
    % (np.max(np.abs(v1 / base.V1.values - 1)), np.max(np.abs(v2 / base.V2.values - 1)))
)

# ---------------- seasons ----------------
jf = np.where(time.month == 12, time.year + 1, time.year)
djf = np.isin(time.month, [12, 1, 2])
cat_map = dict(zip(LABELS.jf_year, LABELS.category))
seasons = {c: [] for c in ("El Nino", "La Nina")}
for y in sorted(set(jf[djf])):
    c = cat_map.get(y)
    idx = np.where(djf & (jf == y))[0]
    if c in seasons and len(idx) == 3:
        seasons[c].append(Tz[idx].mean(axis=0))  # (depth, lon)
S = {c: np.array(v) for c, v in seasons.items()}
print("complete DJF seasons used:", {c: len(v) for c, v in S.items()})

bands = {"West": (150, 200), "Central": (200, 240), "East": (240, 280)}
bm = {n: (lon >= lo) & (lon < hi) for n, (lo, hi) in bands.items()}


def stats(el, la):
    Tel, Tla = el.mean(0), la.mean(0)
    iso = {(t, s): isotherm_depth_2d(T2, depth, t) for t in (24, 26) for s, T2 in (("el", Tel), ("la", Tla))}
    out = {}
    for n, m in bm.items():
        d24 = np.nanmean(iso[(24, "el")][m] - iso[(24, "la")][m])
        d26 = np.nanmean(iso[(26, "el")][m] - iso[(26, "la")][m])
        thl = np.nanmean((iso[(24, "la")] - iso[(26, "la")])[m])
        the = np.nanmean((iso[(24, "el")] - iso[(26, "el")])[m])
        out[n] = dict(D24_swing=d24, D26_swing=d26, thick_la=thl, thick_el=the, thick_change=the - thl)
    return out


pt = stats(S["El Nino"], S["La Nina"])
B = 2000
boots = []
for _ in range(B):
    el = S["El Nino"][rng.integers(0, len(S["El Nino"]), len(S["El Nino"]))]
    la = S["La Nina"][rng.integers(0, len(S["La Nina"]), len(S["La Nina"]))]
    boots.append(stats(el, la))
rows = []
for n in bands:
    for k in pt[n]:
        arr = np.array([b[n][k] for b in boots])
        rows.append(
            dict(band=n, stat=k, estimate=pt[n][k], ci_lo=np.nanpercentile(arr, 2.5), ci_hi=np.nanpercentile(arr, 97.5))
        )

# band volume swings (seasonal means from monthly band series)
bv = pd.read_csv(f"{ROOT}/01_volumes_composites/monthly_timeseries_by_band.csv", parse_dates=["time"])
bj = np.where(bv.time.dt.month == 12, bv.time.dt.year + 1, bv.time.dt.year)
bd = bv.time.dt.month.isin([12, 1, 2]).values


def seas(col, c):
    v = []
    for y in sorted(set(bj[bd])):
        idx = np.where(bd & (bj == y))[0]
        if cat_map.get(y) == c and len(idx) == 3:
            v.append(bv[col].values[idx].mean())
    return np.array(v)


for n, key in (("West", "west"), ("Central", "central"), ("East", "east")):
    for L in ("V1", "V2"):
        e, l = seas(f"{L}_{key}", "El Nino"), seas(f"{L}_{key}", "La Nina")
        est = e.mean() - l.mean()
        arr = [e[rng.integers(0, len(e), len(e))].mean() - l[rng.integers(0, len(l), len(l))].mean() for _ in range(B)]
        rows.append(
            dict(
                band=n,
                stat=f"{L}_swing_m3",
                estimate=est,
                ci_lo=np.percentile(arr, 2.5),
                ci_hi=np.percentile(arr, 97.5),
            )
        )
pd.DataFrame(rows).to_csv(f"{HERE}/bootstrap_mechanism.csv", index=False)
print(pd.DataFrame(rows).round(2).to_string(index=False))

# ---------------- (B) threshold sensitivity ----------------
sys.path.insert(0, f"{ANALYSIS}/02_ari_vs_oni")
from run_circularity_check import load_sst, REGIONS  # noqa

MONTHS = {12: "December", 1: "January", 2: "February"}


def run_one(X, seed):
    Xs = StandardScaler().fit_transform(X)
    cl = KMeans(n_clusters=3, random_state=seed, n_init=10).fit_predict(Xs)
    ms = {c: X[cl == c, 0].mean() for c in np.unique(cl)}
    om = {o: n for n, o in enumerate(sorted(ms, key=ms.get))}
    co = np.array([om[c] for c in cl])
    m = np.isin(co, [0, 2])
    w = SVC(kernel="linear", C=1e6).fit(Xs[m], np.where(co[m] == 0, -1, 1)).coef_[0]
    return w


rows = []
for region, url in REGIONS.items():
    sst = load_sst(url)
    for b in (24, 25, 26, 27, 28):
        df = pd.DataFrame({"time": time, "V1": vge(b), "V2": vge(b - 2) - vge(b)}).merge(sst, on="time")
        for month, mn in MONTHS.items():
            sub = df[df.time.dt.month == month]
            for L in ("V1", "V2"):
                X = sub[["SST", L]].values
                ws = np.array([run_one(X, s) for s in range(10)])
                rows.append(
                    dict(
                        region=region,
                        upper_threshold=b,
                        layer=L,
                        month=mn,
                        n=len(sub),
                        frac_seeds_wvol_positive=(ws[:, 1] > 0).mean(),
                        wvol_median=np.median(ws[:, 1]),
                    )
                )
res = pd.DataFrame(rows)
res.to_csv(f"{HERE}/threshold_sign_test.csv", index=False)
summ = res.groupby(["region", "upper_threshold", "layer"]).frac_seeds_wvol_positive.mean().unstack("layer").round(2)
print(summ.to_string())
res34 = (
    res[res.region == "Nino3.4"]
    .pivot_table(index=["upper_threshold", "month"], columns="layer", values="wvol_median")
    .round(2)
)
print(res34.to_string())
