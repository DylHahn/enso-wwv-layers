"""H. Vertical resolution.
Facts from the code (compute_timeseries.py, lon_depth_composite.py): volumes classify each model CELL by its level-centre temperature
(no vertical interpolation); dz = np.gradient(level depths); isotherm depths (D24, D26) ARE linearly interpolated between the two
bracketing level centres (isotherm_depth_2d), and set to the shallowest level (5 m) where the top level is already colder than the isotherm.
This script (i) lists the GODAS levels and thicknesses used, and (ii) quantifies how much the Table 4 isotherm diagnostics could move
within one level spacing, by recomputing them with the isotherm placed at the upper or lower bracketing level centre instead of at the
linearly interpolated depth."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

Q = pd.read_csv(f"{OUT}/monthly_band_quantities.csv", parse_dates=["time"])
C = np.load(f"{ROOT}/data/cache/godas_band_cache.npz")
lon, depth, dz, Tz = C["lon"], C["depth"], C["dz"], C["Tz"]
print("GODAS levels in the upper 250 m (m):", depth.tolist())
print("thickness used (np.gradient, m):", dz.tolist(), "; total", float(dz.sum()), "m")
print(
    "true cell edges if levels are cell centres (spacing 10 m to 225 m): cells [0,10],[10,20],...; the two deepest levels (225 m, 238 m) have thickness 11.5 and 13 m in the code"
)


def iso(T2d, thr, mode):
    mask_below = T2d < thr
    reaches = mask_below.any(0)
    first = np.argmax(mask_below, 0)
    k = np.arange(T2d.shape[1])
    hi = first
    lo = np.clip(first - 1, 0, None)
    Thi, Tlo = T2d[hi, k], T2d[lo, k]
    dhi, dlo = depth[hi], depth[lo]
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.clip((Tlo - thr) / (Tlo - Thi), 0, 1)
    d = {
        "interpolated": dlo + frac * (dhi - dlo),
        "upper bracket (level above)": dlo,
        "lower bracket (level below)": dhi,
    }[mode]
    d = np.where(hi == 0, depth[0], d)
    return np.where(reaches, d, np.nan)


lab = load_labels()
Q["month"] = Q.time.dt.month
Q["year"] = Q.time.dt.year
Q["jf_year"] = np.where(Q.month == 12, Q.year + 1, Q.year)
Q["i"] = np.arange(len(Q))
D = Q[Q.month.isin([12, 1, 2])].merge(lab[["jf_year", "category"]], on="jf_year", how="inner")
TE, TL = Tz[D[D.category == "El Nino"].i.values].mean(0), Tz[D[D.category == "La Nina"].i.values].mean(0)
BANDS = {"west": (lon >= 150) & (lon < 200), "central": (lon >= 200) & (lon < 240), "east": (lon >= 240) & (lon <= 280)}
rows = []
for mode in ("interpolated", "upper bracket (level above)", "lower bracket (level below)"):
    I = {(t, p): iso(T2, t, mode) for t in (24, 26) for p, T2 in (("E", TE), ("L", TL))}
    for b, mk in BANDS.items():
        thL = np.nanmean((I[(24, "L")] - I[(26, "L")])[mk])
        thE = np.nanmean((I[(24, "E")] - I[(26, "E")])[mk])
        rows.append(
            dict(
                isotherm_depth=mode,
                band=b,
                D24_swing=np.nanmean(I[(24, "E")][mk] - I[(24, "L")][mk]),
                D26_swing=np.nanmean(I[(26, "E")][mk] - I[(26, "L")][mk]),
                thick_La=thL,
                thick_El=thE,
                thick_change=thE - thL,
            )
        )
R_ = pd.DataFrame(rows)
R_.to_csv(f"{OUT}/H_isotherm_depth_vertical_sensitivity.csv", index=False)
print(
    "\nTable 4 diagnostics (m) with the isotherm placed by linear interpolation (as in the paper) vs at the bracketing level centres:"
)
print(R_.round(1).to_string(index=False))
