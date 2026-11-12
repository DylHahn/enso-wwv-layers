"""U. Why the second layer behaves as it does: what V2 measures, why it carries little lead information, and why it follows the
eastern-Pacific (cold-tongue) part of ENSO.  Same domain and procedure as the layer volumes: GODAS 1980-2023, 5S-5N, 150E-80W, levels
with centre <= 250 m, level-centre classification, dz = gradient of the level depths.

Definitions.  In each column, Z26 = metres of the column at T >= 26 C and Z24 = metres at T >= 24 C; with temperature decreasing
downward these are the depths of the 26 C and 24 C surfaces (0 where the surface is cooler), so V1 = integral of Z26, V1+V2 = integral of
Z24 and V2 = integral of h2 = Z24 - Z26.  "Surface" means the top level (5 m).

Outputs (07_additional_analyses/):
  U_monthly.csv          box totals by month (10^6 km^3 or fraction): V2 split into the part in columns whose surface is cooler than
                         26 C (V2_surface) and the part below a warm surface (V2_buried); V2 below 50 m (V2_below50); V1 in the top
                         50 m and below 50 m; the share of the box area whose surface is cooler than 26 C (cool_area, SST only).
  U_band_monthly.csv     band means (west 150E-160W, central 160W-120W, east 120W-80W) of Z26, Z24, h2 (m) and the surface temperature.
  U_identity.csv         check that the lag correlation of V2 with Nino 3.4 follows from V2 = (V1+V2) - V1.
  U_leadlag.csv          correlation with the Nino 3.4 anomaly, series leading by 0-12 months.
  U_month_oni.csv        correlation of each series in calendar month m (June-December) with the following DJF ONI.
  U_band_composites.csv  El Nino minus La Nina composites of the band anomalies by month of the event (Jan of the developing year to
                         Feb of the following year), with 95% intervals from 2000 resamples of the events within each phase.
  U_enso_type.csv        leave-one-season-out skill (43 complete DJF seasons) for the cold-tongue and warm-pool indices of Ren and
                         Jin (2011) from single predictors and from predictor pairs, with 95% season-bootstrap intervals and paired
                         intervals for the gain of the second predictor in a pair.
  U_ep_cp.csv            band anomalies (DJF) averaged over the El Nino winters classified as eastern-Pacific (N_CT > N_WP) or
                         central-Pacific (N_WP >= N_CT), with 95% intervals from resampling the winters of each type.
Needs GODAS_DIR.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from repo_paths import RESULTS, GODAS_DIR
import numpy as np
import pandas as pd
import xarray as xr
import analysis_T_split_adds as T  # shared series (V1, V2, sums, Nino anomalies), labels, loo() and skill_ci()

OUT = f"{RESULTS}/07_additional_analyses"
BANDS = {"west": (150, 200), "central": (200, 240), "east": (240, 281)}
MONTHS_EVENT = ["Jan0", "Feb0", "Mar0", "Apr0", "May0", "Jun0", "Jul0", "Aug0", "Sep0", "Oct0", "Nov0", "Dec0", "Jan1", "Feb1"]


def fields():
    ds = xr.open_mfdataset(
        sorted(f"{GODAS_DIR}/pottmp.{y}.nc" for y in range(1980, 2024)),
        combine="by_coords",
        preprocess=lambda d: (d["pottmp"] - 273.15).to_dataset(name="T"),
    )
    Tt = ds["T"].sel(level=slice(0, 250), lat=slice(-5, 5), lon=slice(150, 280)).load()
    lat, lon, dep = Tt.lat.values, Tt.lon.values, Tt.level.values
    time = pd.to_datetime(Tt.time.values)
    Ta = Tt.values  # (time, level, lat, lon)
    dz = np.gradient(dep)
    A = (6371000.0**2 * np.cos(np.deg2rad(lat))[:, None] * np.deg2rad(np.gradient(lat))[:, None]
         * np.deg2rad(np.gradient(lon))[None, :])  # m^2
    ocean = ~np.isnan(Ta[:, 0])  # (time, lat, lon)
    z26 = np.nansum((Ta >= 26) * dz[None, :, None, None], 1)  # (time, lat, lon) m
    z24 = np.nansum((Ta >= 24) * dz[None, :, None, None], 1)
    h2 = z24 - z26
    cool = (Ta[:, 0] < 26) & ocean
    deep = (dep > 50)[None, :, None, None]
    in1 = Ta >= 26
    in2 = (Ta >= 24) & (Ta < 26)
    V = dz[None, :, None, None] * A[None, None]
    M = pd.DataFrame({"time": time})
    M["V2_surface"] = np.nansum(h2 * cool * A[None], (1, 2)) / 1e15
    M["V2_buried"] = np.nansum(h2 * (~cool & ocean) * A[None], (1, 2)) / 1e15
    M["V2_below50"] = np.nansum(in2 * deep * V, (1, 2, 3)) / 1e15
    M["V1_top50"] = np.nansum(in1 * ~deep * V, (1, 2, 3)) / 1e15
    M["V1_below50"] = np.nansum(in1 * deep * V, (1, 2, 3)) / 1e15
    M["cool_area"] = (cool * A[None]).sum((1, 2)) / (ocean * A[None]).sum((1, 2))
    w = np.cos(np.deg2rad(lat))[None, :, None] * ocean
    latmean = lambda a: np.nansum(a * w, 1) / w.sum(1)  # (time, lon)
    Z26, Z24, SST = latmean(z26), latmean(z24), latmean(np.where(ocean, Ta[:, 0], 0.0))
    B = pd.DataFrame({"time": time})
    for b, (lo, hi) in BANDS.items():
        m = (lon >= lo) & (lon < hi)
        B[f"Z26_{b}"], B[f"Z24_{b}"] = Z26[:, m].mean(1), Z24[:, m].mean(1)
        B[f"h2_{b}"], B[f"SST_{b}"] = (Z24 - Z26)[:, m].mean(1), SST[:, m].mean(1)
    return M, B


def anomalies(df):
    out = df.copy()
    for c in df.columns.drop("time"):
        out[c] = df[c] - df.groupby(df.time.dt.month)[c].transform("mean")
    return out


def lagcorr(x, y, L):
    return np.corrcoef(x[: len(x) - L], y[L:])[0, 1]


def main():
    M, B = fields()
    M.round(6).to_csv(f"{OUT}/U_monthly.csv", index=False)
    B.round(4).to_csv(f"{OUT}/U_band_monthly.csv", index=False)
    D = T.D[["time", "V1a", "V2a", "Vsuma", "WWVa", "N34a", "N3a", "N4a"]].merge(anomalies(M), on="time").merge(anomalies(B), on="time")
    y = D.N34a.values
    series = {"V1": "V1a", "V2": "V2a", "sum": "Vsuma", "V2_surface": "V2_surface", "V2_buried": "V2_buried",
              "V2_below50": "V2_below50", "V1_top50": "V1_top50", "V1_below50": "V1_below50", "cool_area": "cool_area"}
    series.update({f"{v}_{b}": f"{v}_{b}" for b in BANDS for v in ("Z26", "Z24", "h2")})

    # identity: V2 = sum - V1, so r(V2) = (sd_sum r_sum - sd_V1 r_V1) / sd_V2
    s1, s2, ss = D.V1a.std(), D.V2a.std(), D.Vsuma.std()
    rows = []
    for L in range(13):
        r1, rs, r2 = (lagcorr(D[c].values, y, L) for c in ("V1a", "Vsuma", "V2a"))
        rows.append(dict(lag_months=L, r_V1=r1, r_sum=rs, r_V2=r2, r_V2_from_identity=(ss * rs - s1 * r1) / s2))
    I = pd.DataFrame(rows)
    I.round(4).to_csv(f"{OUT}/U_identity.csv", index=False)
    print(f"sd of anomalies (10^6 km^3): V1 {s1 / 1e15:.3f}, V2 {s2 / 1e15:.3f}, sum {ss / 1e15:.3f}")
    print(I.round(3).to_string(index=False))

    LL = pd.DataFrame({k: [lagcorr(D[c].values, y, L) for L in range(13)] for k, c in series.items()})
    LL.index.name = "lag_months"
    LL.round(4).to_csv(f"{OUT}/U_leadlag.csv")

    lab = T.LAB[["jf_year", "oni"]]
    rows = []
    for m in range(6, 13):
        x = D[D.time.dt.month == m].assign(jf_year=lambda q: q.time.dt.year + 1).merge(lab, on="jf_year")
        rows.append(dict(month=m, n=len(x), **{k: np.corrcoef(x[c], x.oni)[0, 1] for k, c in series.items()}))
    MO = pd.DataFrame(rows)
    MO.round(4).to_csv(f"{OUT}/U_month_oni.csv", index=False)

    # El Nino minus La Nina composites by month of the event, band anomalies
    cat = T.LAB.set_index("jf_year").category
    rng = np.random.default_rng(41)
    yrs = {c: np.array([y_ for y_, k in cat.items() if k == c]) for c in ("El Nino", "La Nina")}
    Dt = D.set_index("time")
    bcols = [f"{v}_{b}" for b in BANDS for v in ("Z26", "Z24", "h2", "SST")]

    def comp(years, k):
        t = [pd.Timestamp(year=int(y_) - 1 + k // 12, month=k % 12 + 1, day=1) for y_ in years]
        t = [s for s in t if s in Dt.index]
        return Dt.loc[t, bcols].mean()

    rows = []
    for k, nm in enumerate(MONTHS_EVENT):
        est = comp(yrs["El Nino"], k) - comp(yrs["La Nina"], k)
        bs = np.array([(comp(rng.choice(yrs["El Nino"], len(yrs["El Nino"])), k)
                        - comp(rng.choice(yrs["La Nina"], len(yrs["La Nina"])), k)).values for _ in range(2000)])
        for j, c in enumerate(bcols):
            rows.append(dict(month=nm, k=k, series=c, diff=est[c], ci_lo=np.percentile(bs[:, j], 2.5),
                             ci_hi=np.percentile(bs[:, j], 97.5)))
    BC = pd.DataFrame(rows)
    BC.round(4).to_csv(f"{OUT}/U_band_composites.csv", index=False)

    # ENSO type, DJF seasons
    d = D.copy()
    d["jf"] = np.where(d.time.dt.month == 12, d.time.dt.year + 1, d.time.dt.year)
    S = d[d.time.dt.month.isin([12, 1, 2])].groupby("jf").filter(lambda g: len(g) == 3).groupby("jf").mean(numeric_only=True)
    S = S[S.index.isin(T.LAB.jf_year)]
    a = np.where(S.N3a * S.N4a > 0, 0.4, 0.0)
    S["NCT"], S["NWP"] = S.N3a - a * S.N4a, S.N4a - a * S.N3a
    single = {"V2": ["V2a"], "V2_surface": ["V2_surface"], "V2_buried": ["V2_buried"], "V2_below50": ["V2_below50"],
              "cool_area": ["cool_area"], "h2_central": ["h2_central"], "h2_east": ["h2_east"], "h2_west": ["h2_west"],
              "V1": ["V1a"], "V1_top50": ["V1_top50"], "V1_below50": ["V1_below50"], "sum": ["Vsuma"], "Nino3.4 SST": ["N34a"]}
    pairs = {"cool_area + V2_surface": (["cool_area"], ["V2_surface"]), "Nino3.4 SST + V2": (["N34a"], ["V2a"]),
             "Nino3.4 SST + V1": (["N34a"], ["V1a"]), "V2_surface + V2_buried": (["V2_surface"], ["V2_buried"])}
    rng = np.random.default_rng(43)
    rows = []
    for tgt in ("NCT", "NWP"):
        yv = S[tgt].values
        for k, c in single.items():
            sk, lo, hi, _ = T.skill_ci(T.loo(S[c].values, yv), yv, rng)
            rows.append(dict(target=tgt, predictors=k, kind="single", n_seasons=len(yv), skill=sk, ci_lo=lo, ci_hi=hi))
        for k, (c0, c1) in pairs.items():
            e0, e01 = T.loo(S[c0].values, yv), T.loo(S[c0 + c1].values, yv)
            sk, lo, hi, idx = T.skill_ci(e01, yv, rng)
            g = [(e0[i] - e01[i]).mean() / yv[i].var() for i in idx]
            rows.append(dict(target=tgt, predictors=k, kind="pair", n_seasons=len(yv), skill=sk, ci_lo=lo, ci_hi=hi,
                             gain_of_second=(e0.mean() - e01.mean()) / yv.var(), gain_ci_lo=np.percentile(g, 2.5),
                             gain_ci_hi=np.percentile(g, 97.5)))
    ET = pd.DataFrame(rows)
    ET.round(4).to_csv(f"{OUT}/U_enso_type.csv", index=False)

    # eastern- vs central-Pacific El Nino winters
    el = S[S.index.isin(yrs["El Nino"])]
    groups = {"eastern-Pacific (N_CT > N_WP)": el[el.NCT > el.NWP], "central-Pacific (N_WP >= N_CT)": el[el.NCT <= el.NWP]}
    ecols = [f"{v}_{b}" for b in BANDS for v in ("Z26", "Z24", "h2")] + ["V1a", "V2a", "Vsuma", "V2_surface", "V2_buried", "cool_area"]
    rng = np.random.default_rng(47)
    rows = []
    for g, q in groups.items():
        bs = np.array([q.iloc[rng.integers(0, len(q), len(q))][ecols].mean().values for _ in range(2000)])
        for j, c in enumerate(ecols):
            rows.append(dict(group=g, n_winters=len(q), winters=" ".join(str(i) for i in q.index), series=c, mean=q[c].mean(),
                             ci_lo=np.percentile(bs[:, j], 2.5), ci_hi=np.percentile(bs[:, j], 97.5)))
    EP = pd.DataFrame(rows)
    EP.round(4).to_csv(f"{OUT}/U_ep_cp.csv", index=False)
    print("written U_* to", OUT)


if __name__ == "__main__":
    main()
