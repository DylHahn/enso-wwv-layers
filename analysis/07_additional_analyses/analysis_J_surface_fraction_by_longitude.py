"""J. Where is the surface cooler than 26 C?  For each longitude, the fraction of 5S-5N model columns whose top-level (5 m) temperature is below 26 C,
composited over the DJF months of El Nino and La Nina seasons (same ONI labels and same DJF months as the composites in Tables 4-5: all DJF months in the
record of the 16 El Nino and 16 La Nina labelled seasons).  Count-based, as the band fractions in Table 5.  Needs GODAS (GODAS_DIR).
Writes J_surface_below26_by_longitude.csv (lon, frac_LaNina, frac_ElNino) and J_band_check.csv (band means, to compare with Table 5).
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
import xarray as xr

lab = load_labels()
cat = dict(zip(lab.jf_year, lab.category))
cols = {"La Nina": [], "El Nino": []}
for y in range(1980, 2024):
    ds = xr.open_dataset(f"{GODAS_DIR}/pottmp.{y}.nc")
    T = ds["pottmp"].isel(level=0).sel(lat=slice(-5, 5), lon=slice(150, 280)) - 273.15
    lon = T["lon"].values
    t = pd.to_datetime(T["time"].values)
    for i, tt in enumerate(t):
        if tt.month not in (12, 1, 2):
            continue
        c = cat.get(tt.year + 1 if tt.month == 12 else tt.year)
        if c in cols:
            v = T.isel(time=i).values
            ok = np.isfinite(v)  # ocean columns only (land is NaN)
            cols[c].append(
                np.where(ok.sum(axis=0) > 0, ((v < 26.0) & ok).sum(axis=0) / np.maximum(ok.sum(axis=0), 1), np.nan)
            )  # fraction over latitude, per longitude
    ds.close()
out = pd.DataFrame(
    {"lon": lon, "frac_LaNina": np.nanmean(cols["La Nina"], axis=0), "frac_ElNino": np.nanmean(cols["El Nino"], axis=0)}
)
out.to_csv(f"{OUT}/J_surface_below26_by_longitude.csv", index=False)
bands = {"west": (150, 200), "central": (200, 240), "east": (240, 280.01)}
chk = pd.DataFrame(
    [
        {
            "band": b,
            "frac_LaNina": out[(out.lon >= lo) & (out.lon < hi)].frac_LaNina.mean(),
            "frac_ElNino": out[(out.lon >= lo) & (out.lon < hi)].frac_ElNino.mean(),
        }
        for b, (lo, hi) in bands.items()
    ]
)
chk.to_csv(f"{OUT}/J_band_check.csv", index=False)
print("months used:", {k: len(v) for k, v in cols.items()})
print(chk.round(3).to_string(index=False))
print("Table 5 (count-based): west 0.08/0.00, central 0.80/0.10, east 0.84/0.49")
