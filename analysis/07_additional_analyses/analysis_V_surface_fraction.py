"""V. The surface fraction below 26 C as a predictor: what it measures, how it compares with V2, and whether it holds up.
Not used in the paper; a diagnostic for the "is V2 just SST?" question (follows analysis U, which first reported it).

Surface fraction: share of the ocean area of the box (5S-5N, 150E-80W) whose top-level temperature is below a threshold (26 C, and 25
and 27 C as checks), monthly; "top level" is the GODAS 5 m level (the same field the layer volumes come from), or the EN4 5.0 m level
for the EN4 check.  Band versions use west 150E-160W, central 160W-120W, east 120W-80W.  Anomalies are departures from the 1980-2023
calendar-month mean, as for the volumes.

Tests, all with the procedures of Figure 8 (analysis T): 43 complete DJF seasons; leave-one-season-out linear regression; skill =
1 - MSE / variance; 95% intervals from 4000 season resamples of the cross-validated errors; paired intervals from the same resamples.
  V_enso_type.csv  skill for the cold-tongue (N_CT) and warm-pool (N_WP) indices of Ren and Jin (2011) for single predictors, paired
                   differences between predictors, and the gain of adding a second predictor; GODAS and EN4.
  V_lead_skill.csv the same with the predictor taken from an earlier month (September, October, November) and the DJF index as target.
  V_kmeans.csv     K-means (K = 3) ARI against the ONI categories, DJF mean, leads 0-3, with 1000-resample intervals and the best
                   two-threshold ceiling; paired differences at lead 0.
  V_leadlag.csv    correlation with the Nino 3.4 anomaly, series leading by 0-6 months.
  V_relations.csv  correlations between the surface fraction and the volumes (monthly anomalies and DJF means).
Needs GODAS_DIR.
"""

import os as _os, sys as _sys

_here = _os.path.dirname(_os.path.abspath(__file__))
_d = _here
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
_sys.path.insert(0, _here)
from repo_paths import RESULTS, GODAS_DIR, REPO
import numpy as np
import pandas as pd
import xarray as xr
import multiprocessing as mp
import analysis_T_split_adds as T

OUT = f"{RESULTS}/07_additional_analyses"
BANDS = {"box": (150, 281), "west": (150, 200), "central": (200, 240), "east": (240, 281)}
EN4_DIR = f"{REPO}/data/EN4_data"


def surface_fractions(T0, lat, lon, prefix):
    """T0: (time, lat, lon) top-level temperature in C; returns dict of monthly series"""
    A = np.cos(np.deg2rad(lat))[:, None] * np.ones((1, len(lon)))
    ocean = ~np.isnan(T0)
    out = {}
    for thr in (25, 26, 27):
        for b, (lo, hi) in BANDS.items():
            if thr != 26 and b != "box":
                continue
            m = ((lon >= lo) & (lon < hi))[None, None, :]
            w = A[None] * ocean * m
            out[f"{prefix}cool{thr}_{b}"] = ((T0 < thr) * w).sum((1, 2)) / w.sum((1, 2))
    return out


def godas():
    ds = xr.open_mfdataset(sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)), combine="by_coords",
                           preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="T"))
    T0 = ds["T"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280)).isel(level=0).load()
    M = pd.DataFrame({"time": pd.to_datetime(T0.time.values)})
    for k, v in surface_fractions(T0.values, T0.lat.values, T0.lon.values, "").items():
        M[k] = v
    return M


def en4():
    ds = xr.open_mfdataset(sorted(f"{EN4_DIR}/en4_temp_{y}.nc" for y in range(1980, 2024)), combine="by_coords")
    Tt = (ds["temperature"] - 273.15).sel(depth=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280)).load()
    lat, lon, dep = Tt.lat.values, Tt.lon.values, Tt.depth.values
    A = (6371000.0**2 * np.cos(np.deg2rad(lat))[:, None] * np.deg2rad(np.gradient(lat))[:, None]
         * np.deg2rad(np.gradient(lon))[None, :])
    V = np.gradient(dep)[None, :, None, None] * A[None, None]
    Ta = Tt.values
    time = pd.to_datetime(Tt.time.values)
    time = pd.to_datetime({"year": time.year, "month": time.month, "day": 1})  # EN4 stamps mid-month; align with GODAS
    M = pd.DataFrame({"time": time})
    M["en4_V1"] = np.nansum((Ta >= 26) * V, (1, 2, 3)) / 1e15
    M["en4_V2"] = np.nansum(((Ta >= 24) & (Ta < 26)) * V, (1, 2, 3)) / 1e15
    M["en4_sum"] = M.en4_V1 + M.en4_V2
    for k, v in surface_fractions(Ta[:, 0], lat, lon, "en4_").items():
        if k.endswith("_box") and "cool26" in k:
            M[k] = v
    return M


def anomalies(df):
    out = df.copy()
    for c in df.columns.drop("time"):
        out[c] = df[c] - df.groupby(df.time.dt.month)[c].transform("mean")
    return out


def djf_table(D):
    d = D.copy()
    d["jf"] = np.where(d.time.dt.month == 12, d.time.dt.year + 1, d.time.dt.year)
    S = d[d.time.dt.month.isin([12, 1, 2])].groupby("jf").filter(lambda g: len(g) == 3).groupby("jf").mean(numeric_only=True)
    S = S[S.index.isin(T.LAB.jf_year)]
    a = np.where(S.N3a * S.N4a > 0, 0.4, 0.0)
    S["NCT"], S["NWP"] = S.N3a - a * S.N4a, S.N4a - a * S.N3a
    return S


def compare(S, tgt, singles, diffs, adds, rng, tag):
    """singles: {name: [cols]}; diffs: [(a, b)] skill(a) - skill(b); adds: [(base, extra)] gain of extra over base"""
    yv = S[tgt].values
    E = {k: T.loo(S[c].values, yv) for k, c in singles.items()}
    idx = [rng.integers(0, len(yv), len(yv)) for _ in range(T.B_CV)]
    sk = lambda e, i: 1 - e[i].mean() / yv[i].var()
    rows = []
    for k, e in E.items():
        bs = [sk(e, i) for i in idx]
        rows.append(dict(data=tag, target=tgt, kind="single", what=k, value=1 - e.mean() / yv.var(),
                         ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5), n_seasons=len(yv)))
    for a, b in diffs:
        bs = [sk(E[a], i) - sk(E[b], i) for i in idx]
        rows.append(dict(data=tag, target=tgt, kind="difference", what=f"{a} minus {b}",
                         value=(E[b].mean() - E[a].mean()) / yv.var(), ci_lo=np.percentile(bs, 2.5),
                         ci_hi=np.percentile(bs, 97.5), n_seasons=len(yv)))
    for base, extra in adds:
        e0, e1 = E[base], T.loo(S[singles[base] + singles[extra]].values, yv)
        bs = [sk(e1, i) - sk(e0, i) for i in idx]
        rows.append(dict(data=tag, target=tgt, kind="added", what=f"{extra} added to {base}",
                         value=(e0.mean() - e1.mean()) / yv.var(), ci_lo=np.percentile(bs, 2.5),
                         ci_hi=np.percentile(bs, 97.5), n_seasons=len(yv)))
    return rows


def boot_feature(args):
    return T.boot_single(args)


def main():
    G = godas()
    E4 = en4()
    U = pd.read_csv(f"{OUT}/U_monthly.csv", parse_dates=["time"])[["time", "V2_surface"]]
    base = T.D[["time", "V1", "V2", "Vsum", "V1a", "V2a", "Vsuma", "N34a", "N3a", "N4a"]]
    D = base.merge(anomalies(G), on="time").merge(anomalies(U), on="time").merge(anomalies(E4), on="time", how="left")
    print("months:", len(D), "EN4 months:", D.en4_V2.notna().sum())

    # relations
    S = djf_table(D)
    rel = []
    for x in ("cool26_box", "cool26_central"):
        for y_ in ("V2a", "V2_surface", "V1a", "Vsuma", "N34a", "N3a", "N4a", "NCT", "NWP"):
            if y_ in ("NCT", "NWP"):
                rel.append(dict(scale="DJF", x=x, y=y_, r=np.corrcoef(S[x], S[y_])[0, 1]))
                continue
            rel.append(dict(scale="monthly", x=x, y=y_, r=np.corrcoef(D[x], D[y_])[0, 1]))
            rel.append(dict(scale="DJF", x=x, y=y_, r=np.corrcoef(S[x], S[y_])[0, 1]))
    R = pd.DataFrame(rel)
    R.round(4).to_csv(f"{OUT}/V_relations.csv", index=False)

    # ENSO type, GODAS
    singles = {"cool26_box": ["cool26_box"], "cool25_box": ["cool25_box"], "cool27_box": ["cool27_box"],
               "cool26_central": ["cool26_central"], "cool26_east": ["cool26_east"], "cool26_west": ["cool26_west"],
               "V2": ["V2a"], "V2_surface": ["V2_surface"], "V1": ["V1a"], "sum": ["Vsuma"], "Nino3.4 SST": ["N34a"]}
    diffs = [("cool26_box", "V2"), ("cool26_box", "sum"), ("cool26_box", "Nino3.4 SST"), ("cool26_central", "V2"),
             ("cool26_central", "cool26_box"), ("V2", "sum")]
    adds = [("cool26_box", "V2"), ("V2", "cool26_box"), ("Nino3.4 SST", "cool26_box"), ("Nino3.4 SST", "V2"),
            ("sum", "cool26_box")]
    rng = np.random.default_rng(51)
    rows = []
    for tgt in ("NCT", "NWP"):
        rows += compare(S, tgt, singles, diffs, adds, rng, "GODAS")
    # EN4: volumes and surface fraction from EN4, indices from ERSST as before
    SE = S.dropna(subset=["en4_V2"])
    singles_e = {"cool26_box": ["en4_cool26_box"], "V2": ["en4_V2"], "V1": ["en4_V1"], "sum": ["en4_sum"]}
    rng = np.random.default_rng(53)
    for tgt in ("NCT", "NWP"):
        rows += compare(SE, tgt, singles_e, [("cool26_box", "V2"), ("V2", "sum"), ("cool26_box", "sum")],
                        [("cool26_box", "V2"), ("V2", "cool26_box")], rng, "EN4")
    ET = pd.DataFrame(rows)
    ET.round(4).to_csv(f"{OUT}/V_enso_type.csv", index=False)

    # earlier months: predictor in month M, DJF index as target
    lab = T.LAB[["jf_year"]]
    rows = []
    rng = np.random.default_rng(57)
    Sidx = S[["NCT", "NWP"]]
    for M_ in (9, 10, 11):
        x = D[D.time.dt.month == M_].assign(jf=lambda q: q.time.dt.year + 1).set_index("jf")
        X = x.join(Sidx, how="inner")
        for tgt in ("NCT", "NWP"):
            r = compare(X, tgt, {"cool26_box": ["cool26_box"], "V2": ["V2a"], "V1": ["V1a"], "sum": ["Vsuma"],
                                 "Nino3.4 SST": ["N34a"]}, [("cool26_box", "V2")], [("Nino3.4 SST", "cool26_box")], rng, "GODAS")
            for q in r:
                q["predictor_month"] = M_
            rows += r
    LS = pd.DataFrame(rows)
    LS.round(4).to_csv(f"{OUT}/V_lead_skill.csv", index=False)

    # lead-lag with Nino 3.4
    y = D.N34a.values
    cols = {"cool26_box": "cool26_box", "cool25_box": "cool25_box", "cool27_box": "cool27_box", "cool26_central": "cool26_central",
            "V2": "V2a", "V1": "V1a", "sum": "Vsuma"}
    LL = pd.DataFrame({k: [T.lagcorr(D[c].values, y, L) for L in range(7)] for k, c in cols.items()})
    LL.index.name = "lag_months"
    LL.round(4).to_csv(f"{OUT}/V_leadlag.csv")

    # K-means ARI against ONI categories (raw monthly values, as for the volumes in Figure 8a)
    for k in ("cool26_box", "cool26_central", "cool25_box", "cool27_box"):
        T.D[k] = G.set_index("time").loc[T.D.time, k].values
        T.FEATS[k] = [k]
    jobs = [(f, L) for f in ("cool26_box", "cool26_central", "cool25_box", "cool27_box") for L in range(4)]
    with mp.get_context("fork").Pool(min(8, _os.cpu_count() or 1)) as p:  # fork: workers inherit the added features
        K = pd.DataFrame(p.map(boot_feature, jobs))
    ceil = []
    for f, L in jobs:
        tabs = [T.month_table(m, {f: L}) for m in T.MONTHS]
        ceil.append(np.mean([T.best_cut(t[f"{f}:{f}"].values, t.c.values) for t in tabs]))
    K["ARI_best_cut"] = ceil
    pj = [("cool26_box", 0, "V2", 0, 61), ("cool26_box", 0, "V1", 0, 62), ("cool26_box", 0, "sum", 0, 63)]
    with mp.get_context("fork").Pool(3) as p:
        KP = pd.DataFrame(p.map(T.boot_paired, pj))
    pd.concat([K.assign(kind="single"), KP.assign(kind="paired")]).round(4).to_csv(f"{OUT}/V_kmeans.csv", index=False)

    pd.set_option("display.width", 220)
    print(R.round(2).to_string(index=False))
    print(ET.round(2).to_string(index=False))
    print(LS.round(2).to_string(index=False))
    print(LL.round(2).to_string())
    print(K.round(3).to_string(index=False))
    print(KP.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
