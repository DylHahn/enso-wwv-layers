"""Volume of every 2 C temperature class above 20 C (20-22, 22-24, 24-26, 26-28, >=28 C) in the paper's box, the classes drawn in
the temperature-class figures of the companion zonal-thermocline-slope paper.

Same domain and procedure as compute_timeseries.py: GODAS 1980-2023, 5S-5N, 150E-80W, levels with centre <= 250 m, level-centre
classification, dz = gradient of the level depths.  V1 = (26-28) + (>=28), V2 = (24-26), and the classes sum to the volume above 20 C
in this box (not the conventional WWV, whose box starts at 120E).
DJF season means by ONI category use complete seasons only, as in Figure 3 (14 El Nino, 16 La Nina, 13 Neutral).
Writes class_volumes_monthly.csv and class_volumes_djf.csv.  Needs GODAS_DIR.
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

OUT = f"{RESULTS}/01_volumes_composites"
CLASSES = [("20-22", 20, 22), ("22-24", 22, 24), ("24-26", 24, 26), ("26-28", 26, 28), (">=28", 28, 99)]


def main():
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)),
        combine="by_coords",
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="T"),
    )
    T = ds["T"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280)).load()
    lat, lon, depth = T["lat"].values, T["lon"].values, T["level"].values
    R = 6371000.0
    A = (
        R**2
        * np.cos(np.deg2rad(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lat)).reshape(-1, 1)
        * np.deg2rad(np.gradient(lon)).reshape(1, -1)
    )
    V = np.gradient(depth).reshape(-1, 1, 1) * A[None]
    Tall = T.values
    rows = []
    for t, tm in enumerate(pd.to_datetime(T["time"].values)):
        Tt = Tall[t]
        row = {"time": tm}
        for name, lo, hi in CLASSES:
            row[name] = float((((Tt >= lo) & (Tt < hi)) * V).sum())
        rows.append(row)
    M = pd.DataFrame(rows)
    M.to_csv(f"{OUT}/class_volumes_monthly.csv", index=False)

    # consistency with the paper's V1 and V2 series
    base = pd.read_csv(f"{OUT}/monthly_timeseries.csv", parse_dates=["time"])
    print("max rel diff V1:", np.max(np.abs((M["26-28"] + M[">=28"]) / base.V1 - 1)))
    print("max rel diff V2:", np.max(np.abs(M["24-26"] / base.V2 - 1)))

    lab = pd.read_csv(f"{RESULTS}/03_event_labels/oni_djf_labels.csv")
    M["jf_year"] = np.where(M.time.dt.month == 12, M.time.dt.year + 1, M.time.dt.year)
    D = M[M.time.dt.month.isin([12, 1, 2])]
    S = D.groupby("jf_year").filter(lambda g: len(g) == 3).groupby("jf_year")[[c[0] for c in CLASSES]].mean()
    S = S.join(lab.set_index("jf_year")["category"])
    C = S.groupby("category").mean().T / 1e14
    C["n_seasons"] = None
    n = S.groupby("category").size()
    C = C[["La Nina", "Neutral", "El Nino"]]
    C["El Nino minus La Nina"] = C["El Nino"] - C["La Nina"]
    C.loc["sum (>=20)"] = C.sum()
    C.index.name = "class_C"
    C.to_csv(f"{OUT}/class_volumes_djf.csv")
    print("complete seasons:", n.to_dict())
    print(C.round(2).to_string())


if __name__ == "__main__":
    main()
