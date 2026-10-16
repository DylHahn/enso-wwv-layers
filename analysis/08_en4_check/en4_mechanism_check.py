"""Second-product check of the central-Pacific mechanism: GODAS and EN4 (EN.4.2.2 g10 objective analyses) side by side.

Both products go through the same code (the procedure of analysis_G_robustness.py G2 and bootstrap_and_thresholds.py):
  * potential temperature (EN4 'temperature' is sea_water_potential_temperature), 5S-5N, 150E-80W, levels with centre <= 250 m,
    native levels (GODAS 24 levels, 5-238 m; EN4 18 levels, 5.0-235.4 m), level-centre classification, dz = gradient of the
    level depths, cell area from the native grid (GODAS 1/3 deg lat x 1 deg lon; EN4 1 x 1 deg);
  * DJF months of the 45 ONI-labelled seasons (results/03_event_labels/oni_djf_labels.csv); point estimates average all DJF months
    of the 16 El Nino and 16 La Nina seasons; bands west 150E-160W, central 160W-120W, east 120W-80W;
  * isotherm depths from the cos(lat)-weighted 5S-5N mean section, linearly interpolated between level centres and set to the top
    level (GODAS 5 m, EN4 5.0 m) where the top level is already colder than the isotherm;
  * outcrop split: V2 in columns whose top-level temperature is < 26 C versus >= 26 C; surface < 26 C fraction = share of ocean
    columns in the band whose top level is < 26 C, pooled over the DJF months of each phase;
  * central-band bootstrap intervals for the thinning and the V2 swing: 2000 resamples of the complete seasons (14 El Nino, 16 La Nina)
    within each phase, as in bootstrap_and_thresholds.py.
Needs GODAS_DIR (pottmp.<year>.nc) and EN4_DIR (en4_temp_<year>.nc from download_en4_subset.py).
Writes results/08_en4_check/en4_vs_godas.csv and en4_vs_godas_table.txt.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, REPO, ANALYSIS
import numpy as np
import pandas as pd
import xarray as xr

_sys.path.insert(0, f"{ANALYSIS}/01_volumes_composites")
from lon_depth_composite import isotherm_depth_2d  # noqa: E402

EN4_DIR = _os.environ.get("EN4_DIR", _os.path.join(REPO, "data", "EN4_data"))
OUT = f"{RESULTS}/08_en4_check"
YEARS = range(1980, 2024)
BANDS = {"west": (150, 200), "central": (200, 240), "east": (240, 280)}
B = 2000


def load(product):
    if product == "GODAS":
        ds = xr.open_mfdataset(
            sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in YEARS),
            combine="by_coords",
            preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="T"),
        )
        T = ds["T"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280)).rename(level="depth")
    else:
        ds = xr.open_mfdataset(sorted(f"{EN4_DIR}/en4_temp_{y}.nc" for y in YEARS), combine="by_coords")
        T = (ds["temperature"] - 273.15).sel(depth=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280))
    T = T.load()
    return T.values, T["lat"].values, T["lon"].values, T["depth"].values, pd.to_datetime(T["time"].values)


def monthly(product):
    Tall, lat, lon, depth, time = load(product)
    R = 6371000.0
    A = (
        R**2
        * np.cos(np.deg2rad(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lon)).reshape(1, -1)
    )
    V = np.gradient(depth).reshape(-1, 1, 1) * A[None]
    w3 = np.cos(np.deg2rad(lat)).reshape(1, 1, -1, 1)
    Tz = np.nansum(Tall * w3, axis=2) / np.sum(w3 * ~np.isnan(Tall), axis=2)  # (time, depth, lon)
    bm = {b: (lon >= lo) & ((lon < hi) if b != "east" else (lon <= hi)) for b, (lo, hi) in BANDS.items()}
    rows = []
    for t in range(len(time)):
        Tt = Tall[t]
        top = Tt[0]
        out = (top < 26)[None]
        ocean = ~np.isnan(top)
        row = {"time": time[t]}
        for b, m in bm.items():
            Vb, Tb = V[:, :, m], Tt[:, :, m]
            in1 = Tb >= 26
            in2 = (Tb >= 24) & (Tb < 26)
            row[f"V1_{b}"] = np.nansum(in1 * Vb)
            row[f"V2_{b}"] = np.nansum(in2 * Vb)
            row[f"V2out_{b}"] = np.nansum(in2 * Vb * out[:, :, m])
            row[f"V2sub_{b}"] = np.nansum(in2 * Vb * ~out[:, :, m])
            row[f"Nout_{b}"] = ((top < 26) & ocean)[:, m].sum()
            row[f"Nocean_{b}"] = ocean[:, m].sum()
        rows.append(row)
    Q = pd.DataFrame(rows)
    Q["jf_year"] = np.where(Q.time.dt.month == 12, Q.time.dt.year + 1, Q.time.dt.year)
    Q["i"] = np.arange(len(Q))
    lab = pd.read_csv(f"{RESULTS}/03_event_labels/oni_djf_labels.csv")
    D = Q[Q.time.dt.month.isin([12, 1, 2])].merge(lab[["jf_year", "category"]], on="jf_year", how="inner")
    return D, Tz, lon, depth


def stats(D, Tz, lon, depth):
    E, L = D[D.category == "El Nino"], D[D.category == "La Nina"]
    TE, TL = Tz[E.i.values].mean(0), Tz[L.i.values].mean(0)
    iso = {(t, p): isotherm_depth_2d(T2, depth, t) for t in (24, 26) for p, T2 in (("E", TE), ("L", TL))}
    out = {}
    for b, (lo, hi) in BANDS.items():
        mk = (lon >= lo) & ((lon < hi) if b != "east" else (lon <= hi))
        out[f"{b}_V1_swing"] = (E[f"V1_{b}"].mean() - L[f"V1_{b}"].mean()) / 1e14
        out[f"{b}_V2_swing"] = (E[f"V2_{b}"].mean() - L[f"V2_{b}"].mean()) / 1e14
        out[f"{b}_D24_swing"] = np.nanmean(iso[(24, "E")][mk] - iso[(24, "L")][mk])
        out[f"{b}_D26_swing"] = np.nanmean(iso[(26, "E")][mk] - iso[(26, "L")][mk])
        out[f"{b}_thick_La"] = np.nanmean((iso[(24, "L")] - iso[(26, "L")])[mk])
        out[f"{b}_thick_El"] = np.nanmean((iso[(24, "E")] - iso[(26, "E")])[mk])
        out[f"{b}_thick_change"] = out[f"{b}_thick_El"] - out[f"{b}_thick_La"]
        out[f"{b}_surfcool_frac_La"] = L[f"Nout_{b}"].sum() / L[f"Nocean_{b}"].sum()
        out[f"{b}_surfcool_frac_El"] = E[f"Nout_{b}"].sum() / E[f"Nocean_{b}"].sum()
    for p, X in (("La", L), ("El", E)):
        out[f"box_V2out_{p}"] = sum(X[f"V2out_{b}"].mean() for b in BANDS) / 1e14
        out[f"box_V2sub_{p}"] = sum(X[f"V2sub_{b}"].mean() for b in BANDS) / 1e14
    return out


def central_bootstrap(D, Tz, lon, depth, seed=0):
    """complete seasons only (3 DJF months present), resampled within phase"""
    rng = np.random.default_rng(seed)
    by = {s: g for s, g in D.groupby("jf_year") if len(g) == 3}
    seas = {p: [s for s, g in by.items() if g.category.iloc[0] == p] for p in ("El Nino", "La Nina")}
    est = stats(pd.concat([by[s] for p in seas for s in seas[p]]), Tz, lon, depth)
    bs = []
    for _ in range(B):
        pick = [s for p in seas for s in rng.choice(seas[p], size=len(seas[p]), replace=True)]
        r = stats(pd.concat([by[s] for s in pick]), Tz, lon, depth)
        bs.append((r["central_thick_change"], r["central_V2_swing"]))
    bs = np.array(bs)
    return dict(
        n_El=len(seas["El Nino"]),
        n_La=len(seas["La Nina"]),
        central_thick_change_complete=est["central_thick_change"],
        central_thick_change_lo=np.nanpercentile(bs[:, 0], 2.5),
        central_thick_change_hi=np.nanpercentile(bs[:, 0], 97.5),
        central_V2_swing_complete=est["central_V2_swing"],
        central_V2_swing_lo=np.percentile(bs[:, 1], 2.5),
        central_V2_swing_hi=np.percentile(bs[:, 1], 97.5),
    )


def main():
    _os.makedirs(OUT, exist_ok=True)
    res = {}
    for product in ("GODAS", "EN4"):
        D, Tz, lon, depth = monthly(product)
        r = stats(D, Tz, lon, depth)
        r.update(central_bootstrap(D, Tz, lon, depth))
        r["top_level_m"] = float(depth[0])
        r["n_levels_le_250m"] = len(depth)
        res[product] = r
        print(product, "done", flush=True)
    df = pd.DataFrame(res)
    df.index.name = "quantity"
    df.to_csv(f"{OUT}/en4_vs_godas.csv")
    with open(f"{OUT}/en4_vs_godas_table.txt", "w") as f:
        f.write(df.round(2).to_string())
    print(df.round(2).to_string())


if __name__ == "__main__":
    main()
