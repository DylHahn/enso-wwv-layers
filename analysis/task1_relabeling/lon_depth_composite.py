"""Task 1b (requested after Task 1, before Task 2): longitude-depth plot of
the El Nino minus La Nina DJF temperature composite (5S-5N mean), with the
composite-mean 24C and 26C isotherms overlaid (El Nino solid, La Nina
dashed). Answers: is the V2 decrease mainly eastern cold-tongue surface
water warming past 26C (horizontal), or thinning of a subsurface 24-26C
layer (vertical)?
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GODAS_DIR = GODAS_DIR + ""
BOX = dict(lat=slice(-5, 5), lon=slice(150, 280))
DEPTH_MAX = 250
LABELS_PATH = RESULTS + "/task3_labels/oni_djf_labels.csv"
OUT_DIR = RESULTS + "/task1_relabeling"


def isotherm_depth_2d(T2d, depths, threshold):
    """T2d: (depth, lon). Returns (lon,) depth of the isotherm, linearly
    interpolated, NaN if never reached within range or if land throughout."""
    below_all = np.isnan(T2d[0])
    mask_below = T2d < threshold
    reaches = mask_below.any(axis=0)
    first_idx = np.argmax(mask_below, axis=0)
    lon_n = T2d.shape[1]
    kk = np.arange(lon_n)
    idx_hi = first_idx
    idx_lo = np.clip(first_idx - 1, 0, None)
    T_hi = T2d[idx_hi, kk]
    T_lo = T2d[idx_lo, kk]
    d_hi = depths[idx_hi]
    d_lo = depths[idx_lo]
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = (T_lo - threshold) / (T_lo - T_hi)
    frac = np.clip(frac, 0, 1)
    depth_cross = d_lo + frac * (d_hi - d_lo)
    depth_cross = np.where(idx_hi == 0, depths[0], depth_cross)
    depth_cross = np.where(reaches, depth_cross, np.nan)
    depth_cross = np.where(below_all, np.nan, depth_cross)
    return depth_cross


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
    time = pd.to_datetime(TEMP["time"].values)

    w_lat = np.cos(np.deg2rad(lat))
    print("Loading data and computing 5S-5N zonal mean (depth, lon) per month...")
    T_all = TEMP.values  # (time, depth, lat, lon)
    # lat-weighted mean over the 5S-5N band -> (time, depth, lon)
    w3 = w_lat.reshape(1, 1, -1, 1)
    valid = ~np.isnan(T_all)
    T_zonal = np.nansum(T_all * w3, axis=2) / np.sum(w3 * valid, axis=2)

    labels = pd.read_csv(LABELS_PATH)
    month = time.month
    year = time.year
    jf_year = np.where(month == 12, year + 1, year)
    cat_map = dict(zip(labels["jf_year"], labels["category"]))
    category = np.array([cat_map.get(y, "NA") for y in jf_year])
    is_djf = np.isin(month, [12, 1, 2])

    el_nino_mask = is_djf & (category == "El Nino")
    la_nina_mask = is_djf & (category == "La Nina")
    print(f"El Nino DJF months: {el_nino_mask.sum()}, La Nina DJF months: {la_nina_mask.sum()}")

    T_el_nino = np.nanmean(T_zonal[el_nino_mask], axis=0)  # (depth, lon)
    T_la_nina = np.nanmean(T_zonal[la_nina_mask], axis=0)
    diff = T_el_nino - T_la_nina

    d24_el = isotherm_depth_2d(T_el_nino, depth, 24)
    d26_el = isotherm_depth_2d(T_el_nino, depth, 26)
    d24_la = isotherm_depth_2d(T_la_nina, depth, 24)
    d26_la = isotherm_depth_2d(T_la_nina, depth, 26)

    pd.DataFrame({
        "lon": lon, "D24_el_nino": d24_el, "D26_el_nino": d26_el,
        "D24_la_nina": d24_la, "D26_la_nina": d26_la,
    }).to_csv(f"{OUT_DIR}/lon_depth_isotherms.csv", index=False)

    fig, ax = plt.subplots(figsize=(12, 6))
    vmax = np.nanmax(np.abs(diff))
    pc = ax.pcolormesh(lon, depth, diff, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    cb = fig.colorbar(pc, ax=ax)
    cb.set_label("El Nino minus La Nina DJF temperature (°C)")

    ax.plot(lon, d24_el, color="black", linewidth=2, label="24°C, El Nino")
    ax.plot(lon, d26_el, color="black", linewidth=2, linestyle="-.", label="26°C, El Nino")
    ax.plot(lon, d24_la, color="black", linewidth=2, linestyle="--", label="24°C, La Nina")
    ax.plot(lon, d26_la, color="black", linewidth=2, linestyle=":", label="26°C, La Nina")

    ax.invert_yaxis()
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Depth (m)")
    xt = [150, 180, 210, 240, 270]
    ax.set_xticks(xt)
    ax.set_xticklabels([f"{v}E" if v < 180 else (f"{360-v}W" if v > 180 else "180") for v in xt])
    ax.set_title("El Nino minus La Nina DJF composite temperature (5°S-5°N mean)\n"
                 "with composite-mean 24°C/26°C isotherms")
    ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/lon_depth_composite.png", dpi=150, bbox_inches="tight")
    print(f"Saved figure to {OUT_DIR}/lon_depth_composite.png")
    print(f"Saved isotherm table to {OUT_DIR}/lon_depth_isotherms.csv")


if __name__ == "__main__":
    main()
