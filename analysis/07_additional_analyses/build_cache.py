"""Monthly band quantities from GODAS (1980-2023, box 5S-5N, 150E-280E, levels <= 250 m) used by analyses A, B, G.
Same grid conventions as results/01_volumes_composites/compute_timeseries.py and spatial_bands.py:
  cell volume = dz * R^2 cos(phi) dphi dtheta, dz = np.gradient(level depths); V1 = 26 <= T < 32, V2 = 24 <= T < 26;
  bands: west 150-200E, central 200-240E, east 240-280E (inclusive).
Per month and band: V1, V2, V2_out (columns whose TOP-level temperature < 26 C), V2_sub (top level >= 26 C),
  A_out / A_sub / A_ocean (horizontal area of such columns), count-based outcrop fraction, fixed-depth layer means
  (0-50 m: levels 5..45; 50-150 m: levels 55..145; cos(lat)-weighted, equal level weights, as in fixed_depth_clustering.py).
Also saves the lat-weighted zonal-mean temperature Tz(time, depth, lon) for isotherm diagnostics.
Output: data/cache/godas_band_cache.npz and supplement/07_additional_analyses/monthly_band_quantities.csv"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
import xarray as xr

os.makedirs(f"{ROOT}/data/cache", exist_ok=True)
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
A2 = (
    R**2
    * np.cos(np.deg2rad(lat)).reshape(-1, 1)
    * np.deg2rad(np.gradient(lat)).reshape(-1, 1)
    * np.deg2rad(np.gradient(lon)).reshape(1, -1)
)  # (lat, lon)
dz = np.gradient(depth)
V = dz.reshape(-1, 1, 1) * A2[None]
BANDS = {"west": (lon >= 150) & (lon < 200), "central": (lon >= 200) & (lon < 240), "east": (lon >= 240) & (lon <= 280)}
w_lat = np.cos(np.deg2rad(lat))
L1 = depth <= 50
L2 = (depth >= 50) & (depth <= 150)
Tall = T.values
rows = []
Tz = np.empty((len(time), len(depth), len(lon)))
w3 = w_lat.reshape(1, -1, 1)
for t in range(len(time)):
    Tt = Tall[t]
    ocean = ~np.isnan(Tt[0])
    top_cool = ocean & (Tt[0] < 26)
    valid = ~np.isnan(Tt)
    Tz[t] = np.nansum(Tt * w3, axis=1) / np.sum(w3 * valid, axis=1)
    row = {"time": time[t]}
    for b, m in BANDS.items():
        Tb = Tt[:, :, m]
        Vb = V[:, :, m]
        in2 = (Tb >= 24) & (Tb < 26)
        row[f"V1_{b}"] = (((Tb >= 26) & (Tb < 32)) * Vb).sum()
        row[f"V2_{b}"] = (in2 * Vb).sum()
        co = top_cool[:, m][None]
        cs = (ocean[:, m] & ~top_cool[:, m])[None]
        row[f"V2out_{b}"] = (in2 * Vb * co).sum()
        row[f"V2sub_{b}"] = (in2 * Vb * cs).sum()
        Ab = A2[:, m]
        row[f"Aout_{b}"] = (Ab * top_cool[:, m]).sum()
        row[f"Asub_{b}"] = (Ab * (ocean[:, m] & ~top_cool[:, m])).sum()
        row[f"Aocean_{b}"] = (Ab * ocean[:, m]).sum()
        row[f"Nout_{b}"] = top_cool[:, m].sum()
        row[f"Nocean_{b}"] = ocean[:, m].sum()
        for name, L in (("T050", L1), ("T50150", L2)):
            sub = Tt[L][:, :, m]
            ww = np.broadcast_to(w_lat.reshape(1, -1, 1), sub.shape)
            ok = ~np.isnan(sub)
            row[f"{name}_{b}"] = (np.nansum(sub * ww) / ww[ok].sum()) if ok.any() else np.nan
    for name, L in (("T050", L1), ("T50150", L2)):  # whole box (lon 150-280), as in fixed_depth_clustering.py
        sub = Tt[L]
        ww = np.broadcast_to(w_lat.reshape(1, -1, 1), sub.shape)
        ok = ~np.isnan(sub)
        row[f"{name}_box"] = np.nansum(sub * ww) / ww[ok].sum()
    rows.append(row)
df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/monthly_band_quantities.csv", index=False)
np.savez(
    f"{ROOT}/data/cache/godas_band_cache.npz",
    time=time.values.astype("datetime64[ns]"),
    lon=lon,
    lat=lat,
    depth=depth,
    dz=dz,
    Tz=Tz,
)
# ---- validation against the existing band series
old = pd.read_csv(f"{RES}/01_volumes_composites/monthly_timeseries_by_band.csv", parse_dates=["time"]).merge(
    df[["time"] + [c for c in df.columns if c.startswith(("V1_", "V2_"))]], on="time", suffixes=("_old", "")
)
mx = max(np.max(np.abs(old[c] / old[c + "_old"] - 1)) for c in [c for c in df.columns if c.startswith(("V1_", "V2_"))])
print("max relative difference vs existing monthly_timeseries_by_band.csv (V1,V2 by band):", mx)
print("levels (m):", depth.tolist())
print("dz used (np.gradient):", np.round(dz, 2).tolist(), " sum =", dz.sum())
