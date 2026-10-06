"""Task 4 (enso_revision_plan.md): conventional WWV, defined per the plan as
volume above the 20C isotherm over 5S-5N, 120E-80W (the literature's
standard box -- wider than this paper's own 150E-80W domain, confirmed in
results/audit.md). Computed separately here since it needs its own GODAS
load over the wider longitude range.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import numpy as np
import pandas as pd
import xarray as xr

GODAS_DIR = GODAS_DIR + ""
BOX = dict(lat=slice(-5, 5), lon=slice(120, 280))  # conventional WWV box
DEPTH_MAX = 250
OUT_PATH = RESULTS + "/task4_leadlag/conventional_wwv_monthly.csv"


def main():
    years = range(1980, 2024)
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in years),
        combine="by_coords", parallel=False,
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="pottmp"),
    )
    TEMP = ds["pottmp"].sel(level=slice(0, DEPTH_MAX), **BOX)
    lat = TEMP["lat"].values
    lon = TEMP["lon"].values
    depth = TEMP["level"].values
    time = TEMP["time"].values
    n_t = TEMP.shape[0]

    R = 6371000.0
    phi = np.deg2rad(lat)
    d_phi = np.deg2rad(np.gradient(lat))
    d_theta = np.deg2rad(np.gradient(lon))
    d_z = np.gradient(depth)
    A = (R**2) * np.cos(phi).reshape(-1, 1) * d_phi.reshape(-1, 1) * d_theta.reshape(1, -1)
    V = d_z.reshape(-1, 1, 1) * A.reshape(1, A.shape[0], A.shape[1])

    print(f"Loading {n_t} months over the 120E-80W conventional-WWV box...")
    T_all = TEMP.values

    wwv = np.empty(n_t)
    for t in range(n_t):
        mask = T_all[t] >= 20
        wwv[t] = (mask * V).sum()
        if (t + 1) % 100 == 0:
            print(f"  {t + 1}/{n_t}")

    out = pd.DataFrame({"time": pd.to_datetime(time), "WWV_conventional": wwv})
    out.to_csv(OUT_PATH, index=False)
    print(f"Saved to {OUT_PATH}")
    print(out.describe())


if __name__ == "__main__":
    main()
