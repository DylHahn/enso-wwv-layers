"""Q. Second-layer volume at each longitude, split by whether the column's top-level temperature is < 26 C (the layer reaches the
surface) or >= 26 C (below a warm surface layer), DJF composites of the 45 labelled seasons (16 El Nino, 16 La Nina), as in Table 4.
Same domain and procedure as outcrop_split.py: GODAS 1980-2023, 5S-5N, 150E-80W, levels with centre <= 250 m, level-centre
classification, dz = gradient of the level depths; the volume at a longitude is the sum over latitude and depth of its 1-degree column.
  Q_v2_by_longitude.csv : lon, V2 reaching the surface and below a warm surface for La Nina and El Nino (m^3 per 1-degree column).
  Q_v2_band_split.csv   : the same summed over the west, central and east bands and the box, in 10^6 km^3, with the El Nino minus
                          La Nina change; the band and box sums reproduce Tables 3 and 4.
  Q_v2_thickness_maps.csv : DJF composite maps over 10S-10N, 140E-75W (the paper's box and its surroundings): thickness of the
                          24-26 C layer in each column (m; sum of dz over levels with 24 <= T < 26 C, levels with centre <= 250 m) and the
                          top-level temperature, for La Nina and El Nino.  Read by figures/make_ws_figures.py 5 (Figure 6).
Needs GODAS_DIR.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR
import numpy as np
import pandas as pd
import xarray as xr

OUT = f"{RESULTS}/07_additional_analyses"
BANDS = {"west": (150, 200), "central": (200, 240), "east": (240, 280)}


def main():
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)),
        combine="by_coords",
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="T"),
    )
    T = ds["T"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280)).load()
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
    Ta = T.values
    in2 = (Ta >= 24) & (Ta < 26)
    surf = (Ta[:, 0] < 26)[:, None]  # top level cooler than 26 C: the column's second layer reaches the surface
    out = np.nansum(in2 * surf * V[None], axis=(1, 2))  # (time, lon)
    sub = np.nansum(in2 * ~surf * V[None], axis=(1, 2))

    lab = pd.read_csv(f"{RESULTS}/03_event_labels/oni_djf_labels.csv")
    cmap = dict(zip(lab.jf_year, lab.category))
    jf = np.where(time.month == 12, time.year + 1, time.year)
    cat = np.array([cmap.get(y, "NA") for y in jf])
    djf = np.isin(time.month, [12, 1, 2])
    L = pd.DataFrame({"lon": lon})
    for p, tag in (("La Nina", "LaNina"), ("El Nino", "ElNino")):
        m = djf & (cat == p)
        L[f"V2_surface_{tag}"] = out[m].mean(0)
        L[f"V2_below_warm_{tag}"] = sub[m].mean(0)
    L.to_csv(f"{OUT}/Q_v2_by_longitude.csv", index=False)

    rows = []
    masks = {b: (lon >= lo) & ((lon < hi) if b != "east" else (lon <= hi)) for b, (lo, hi) in BANDS.items()}
    masks["box"] = np.ones_like(lon, bool)
    for b, mk in masks.items():
        r = {"band": b}
        for part in ("surface", "below_warm"):
            for tag in ("LaNina", "ElNino"):
                r[f"{part}_{tag}"] = L.loc[mk, f"V2_{part}_{tag}"].sum() / 1e15
            r[f"{part}_change"] = r[f"{part}_ElNino"] - r[f"{part}_LaNina"]
        r["total_LaNina"] = r["surface_LaNina"] + r["below_warm_LaNina"]
        r["total_ElNino"] = r["surface_ElNino"] + r["below_warm_ElNino"]
        r["total_change"] = r["total_ElNino"] - r["total_LaNina"]
        r["surface_share_LaNina"] = r["surface_LaNina"] / r["total_LaNina"]
        r["surface_share_ElNino"] = r["surface_ElNino"] / r["total_ElNino"]
        rows.append(r)
    S = pd.DataFrame(rows)
    S.round(5).to_csv(f"{OUT}/Q_v2_band_split.csv", index=False)
    print("units 10^6 km^3")
    print(S.round(3).to_string(index=False))
    maps(ds, cat, djf)


def maps(ds, cat, djf):
    T = ds["T"].sel(level=slice(0, 250), lat=slice(-10, 10), lon=slice(140, 285)).load()
    dz = np.gradient(T["level"].values)
    Ta = T.values
    h2 = np.nansum(((Ta >= 24) & (Ta < 26)) * dz[None, :, None, None], axis=1)
    top = Ta[:, 0]
    h2 = np.where(np.isnan(top), np.nan, h2)
    lat, lon = T["lat"].values, T["lon"].values
    LA, LO = np.meshgrid(lat, lon, indexing="ij")
    M = pd.DataFrame({"lat": LA.ravel(), "lon": LO.ravel()})
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # land columns have no ocean values
        for p, tag in (("La Nina", "LaNina"), ("El Nino", "ElNino")):
            m = djf & (cat == p)
            M[f"thickness_24_26_m_{tag}"] = np.nanmean(h2[m], 0).ravel()
            M[f"top_level_T_{tag}"] = np.nanmean(top[m], 0).ravel()
    M.round(3).to_csv(f"{OUT}/Q_v2_thickness_maps.csv", index=False)
    print("maps written", M.shape)


if __name__ == "__main__":
    main()
