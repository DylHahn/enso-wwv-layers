"""S. Why the box starts at 150E, and how the results depend on its western edge.
GODAS 1980-2023, 5S-5N, 0-250 m (levels with centre <= 250 m), 120E-80W, level-centre classification as in compute_timeseries.py.
  S_far_west_properties.csv : what the 120E-150E strip excluded from the paper's box is: its land share in the 5S-5N x 0-250 m
                              section (GODAS missing values), the easternmost land column west of the date line, the share of ocean
                              columns and months whose top level is < 26 C (where the second layer could reach the surface), the mean
                              top-level temperature, and the correlation of its first-layer volume anomaly with the Nino 3.4 anomaly
                              and with the first-layer anomaly of 150E-80W.
  S_western_edge_sweep.csv  : for western edges 120E-170E, the DJF El Nino minus La Nina change of V1, V2 and V1+V2 (complete seasons,
                              10^6 km^3), the number of the 12 region-month cases with r(SST, V1) > 0 and r(SST, V2) < 0, the K-means
                              (K = 3, volumes only, same month) ARI against ONI of (V1, V2) and of V1+V2, and the best lead correlation
                              of the V1+V2 anomaly with the Nino 3.4 anomaly.
The 150E row reproduces the paper's V1 and V2 (checked against monthly_timeseries.csv).  Needs GODAS_DIR.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
import xarray as xr

EDGES = (120, 130, 140, 145, 150, 155, 160, 170)


def main():
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)),
        combine="by_coords",
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="T"),
    )
    T = ds["T"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(120, 280)).load()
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
    V1 = np.nansum((Ta >= 26) * V[None], axis=(1, 2))  # (time, lon)
    V2 = np.nansum(((Ta >= 24) & (Ta < 26)) * V[None], axis=(1, 2))
    ocean = ~np.isnan(Ta[0])  # (depth, lat, lon)
    ocean_share = (V * ocean).sum(axis=(0, 1)) / (V * np.ones_like(ocean)).sum(axis=(0, 1))
    top = Ta[:, 0]  # (time, lat, lon)
    cool = np.where(np.isnan(top), np.nan, top < 26)

    base = load_volumes()
    m150 = lon >= 150
    assert np.allclose(V1[:, m150].sum(1), base.V1.values, rtol=1e-5) and np.allclose(V2[:, m150].sum(1), base.V2.values, rtol=1e-5)

    n34 = load_sst("Nino3.4").set_index("time").SST.reindex(time).values
    an = lambda x: x - pd.Series(x).groupby(time.month).transform("mean").values
    fw = (lon >= 120) & (lon < 150)
    cen = (lon >= 200) & (lon < 240)
    west_of_dateline = lon < 180
    fwV1 = V1[:, fw].sum(1)
    P = dict(
        land_share_120_150=1 - ocean_share[fw].mean(),
        easternmost_land_column_west_of_180E=lon[west_of_dateline][ocean_share[west_of_dateline] < 0.999].max(),
        land_share_150E_80W_excluding_coast=1 - ocean_share[(lon >= 150) & (lon < 275)].mean(),
        surface_below26_share_120_150=np.nanmean(cool[:, :, fw]),
        surface_below26_share_central=np.nanmean(cool[:, :, cen]),
        mean_top_level_T_120_150=np.nanmean(top[:, :, fw]),
        r_farwest_V1_with_Nino34=np.corrcoef(an(fwV1), an(n34))[0, 1],
        r_farwest_V1_with_V1_150E_80W=np.corrcoef(an(fwV1), an(V1[:, m150].sum(1)))[0, 1],
        farwest_V1_change=None,
    )

    lab = load_labels()
    cm = dict(zip(lab.jf_year, lab.category))
    jf = np.where(time.month == 12, time.year + 1, time.year)
    djf = np.isin(time.month, [12, 1, 2])

    def change(x):
        S = pd.DataFrame({"x": x, "jf": jf})[djf].groupby("jf").filter(lambda g: len(g) == 3).groupby("jf").x.mean()
        c = S.groupby(S.index.map(lambda y: cm.get(y, "NA"))).mean()
        return (c["El Nino"] - c["La Nina"]) / 1e15

    P["farwest_V1_change"] = change(fwV1)
    pd.Series(P).to_csv(f"{OUT}/S_far_west_properties.csv", header=["value"])
    print(pd.Series(P).round(4).to_string())

    ssts = {r: load_sst(r).set_index("time").SST.reindex(time).values for r in REGIONS}

    def ari_same_month(X):
        out = []
        for m in (12, 1, 2):
            sel = time.month == m
            y = np.array([CODE.get(cm.get(q, ""), -1) for q in jf[sel]])
            ok = y >= 0
            Z = StandardScaler().fit_transform(X[sel][ok])
            out.append(adjusted_rand_score(y[ok], KMeans(n_clusters=3, random_state=0, n_init=10).fit_predict(Z)))
        return np.mean(out)

    rows = []
    for w in EDGES:
        mk = lon >= w
        v1, v2 = V1[:, mk].sum(1), V2[:, mk].sum(1)
        vt = v1 + v2
        pos1 = neg2 = 0
        for r in REGIONS:
            for m in (12, 1, 2):
                sel = time.month == m
                pos1 += np.corrcoef(ssts[r][sel], v1[sel])[0, 1] > 0
                neg2 += np.corrcoef(ssts[r][sel], v2[sel])[0, 1] < 0
        lr = [np.corrcoef(an(vt)[: len(vt) - L], an(n34)[L:])[0, 1] for L in range(13)]
        rows.append(
            dict(
                western_edge_E=w,
                V1_change=change(v1),
                V2_change=change(v2),
                V1plusV2_change=change(vt),
                cases_r_SST_V1_positive=pos1,
                cases_r_SST_V2_negative=neg2,
                ARI_kmeans_V1_V2=ari_same_month(np.c_[v1, v2]),
                ARI_kmeans_V1plusV2=ari_same_month(np.c_[vt]),
                best_lead_r_V1plusV2=max(lr),
                best_lead_months_V1plusV2=int(np.argmax(lr)),
            )
        )
    S = pd.DataFrame(rows)
    S.round(4).to_csv(f"{OUT}/S_western_edge_sweep.csv", index=False)
    print(S.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
