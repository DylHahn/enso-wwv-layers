"""V2 outcrop split: the 24-26 C volume is partitioned by whether the top-level temperature of the water column is < 26 C (the layer outcrops)
or >= 26 C (the layer lies below a warm surface layer), with the area fraction of each longitude band whose top level is < 26 C, by ENSO phase.
Writes v2_outcrop_split_*.csv.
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
R = RESULTS
sys.path.insert(0, f"{ANALYSIS}/02_ari_vs_oni")
from run_circularity_check import load_sst, REGIONS

G = GODAS_DIR + ""
ds = xr.open_mfdataset(
    sorted(f"{G}/pottmp.{y}.nc" for y in range(1980, 2024)),
    combine="by_coords",
    parallel=False,
    preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"),
)
T = ds["pottmp"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280))
lat, lon, depth = T["lat"].values, T["lon"].values, T["level"].values
time = pd.to_datetime(T["time"].values)
Tall = T.values
Rr = 6371000.0
A = (
    Rr**2
    * np.cos(np.deg2rad(lat)).reshape(-1, 1)
    * np.deg2rad(np.gradient(lat)).reshape(-1, 1)
    * np.deg2rad(np.gradient(lon)).reshape(1, -1)
)
V = np.gradient(depth).reshape(-1, 1, 1) * A[None]
band = {"West": lon < 200, "Central": (lon >= 200) & (lon < 240), "East": lon >= 240}
v2o, v2s, frac = [], [], {b: [] for b in band}
for t in range(len(time)):
    Tt = Tall[t]
    in24 = (Tt >= 24) & (Tt < 26)
    out = (Tt[0] < 26)[None]  # column outcrops if top level < 26C
    v2o.append((in24 * V * out).sum())
    v2s.append((in24 * V * ~out).sum())
    ocean = ~np.isnan(Tt[0])
    for b, lm in band.items():
        m2 = ocean & lm[None, :]
        frac[b].append(((Tt[0] < 26) & m2).sum() / max(m2.sum(), 1))
d = pd.DataFrame({"time": time, "V2_outcrop": v2o, "V2_subsurface": v2s, **{f"pinned_{b}": frac[b] for b in band}})
d.to_csv(f"{HERE}/v2_outcrop_split_monthly.csv", index=False)
base = pd.read_csv(f"{R}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])
print(
    "check V2_out+V2_sub vs V2: max rel diff %.1e"
    % np.max(np.abs((d.V2_outcrop + d.V2_subsurface) / base.V2.values - 1))
)
lab = pd.read_csv(f"{R}/03_event_labels/oni_djf_labels.csv")
cat = dict(zip(lab.jf_year, lab.category))
jf = np.where(d.time.dt.month == 12, d.time.dt.year + 1, d.time.dt.year)
djf = d.time.dt.month.isin([12, 1, 2]).values
rows = []
for c in ("El Nino", "La Nina"):
    idx = [i for i in range(len(d)) if djf[i] and cat.get(jf[i]) == c]
    rows.append(
        dict(
            phase=c,
            V2_out=d.V2_outcrop.values[idx].mean() / 1e14,
            V2_sub=d.V2_subsurface.values[idx].mean() / 1e14,
            **{f"pinned_{b}": d[f"pinned_{b}"].values[idx].mean() for b in band},
        )
    )
sw = pd.DataFrame(rows)
print(sw.round(3).to_string(index=False))
print(
    "El Nino - La Nina swing: V2_out %.2f  V2_sub %.2f (1e14 m3)"
    % (sw.V2_out[0] - sw.V2_out[1], sw.V2_sub[0] - sw.V2_sub[1])
)
sw.to_csv(f"{HERE}/v2_outcrop_split_composites.csv", index=False)
# sign tests with the split volumes
out = []
for reg, url in REGIONS.items():
    x = d.merge(load_sst(url), on="time")
    for m, mn in ((12, "Dec"), (1, "Jan"), (2, "Feb")):
        s = x[x.time.dt.month == m]
        for L in ("V2_outcrop", "V2_subsurface"):
            X = np.c_[s.SST.values, s[L].values]
            Z = StandardScaler().fit_transform(X)
            pos = 0
            for sd in range(10):
                cl = KMeans(n_clusters=3, random_state=sd, n_init=10).fit_predict(Z)
                ms = {k: X[cl == k, 0].mean() for k in np.unique(cl)}
                om = {o: n for n, o in enumerate(sorted(ms, key=ms.get))}
                co = np.array([om[k] for k in cl])
                mk = np.isin(co, [0, 2])
                pos += SVC(kernel="linear", C=1e6).fit(Z[mk], np.where(co[mk] == 0, -1, 1)).coef_[0][1] > 0
            out.append(
                dict(region=reg, month=mn, layer=L, r_SST=np.corrcoef(s.SST, s[L])[0, 1], frac_wvol_positive=pos / 10)
            )
o = pd.DataFrame(out)
o.to_csv(f"{HERE}/v2_outcrop_split_signs.csv", index=False)
print(o.groupby("layer")[["r_SST", "frac_wvol_positive"]].agg(["min", "max", "mean"]).round(2).to_string())
