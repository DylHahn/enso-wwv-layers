"""G. Robustness.
G1  sign test (K=3 + linear SVM, 50 seeds; fraction of seeds with the expected sign of w_vol: V1 > 0, V2 < 0) separately for seasons
    with jf_year 1980-1999 and 2000-2023 (seasons labelled by the year of their January; the record ends Dec 2023, so the second half contains the December 2023 month of the 2023/24 season but no January or February 2024);
G2  main composites (Table 4 band swings and Table 5 outcrop split) separately for the two periods, 95% bootstrap intervals
    (2000 resamples of seasons within phase and period);
G3  strongest-El-Nino-removed test: (i) all years, (ii) without 1982/83, 1997/98, 2015/16 (as in Table S6), (iii) additionally without 2023/24
    (December 2023 is the only month of that season in the record; Jan/Feb 2024 are not).  Reported with 10 seeds (as in Table S6) and 50 seeds.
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

sys.path.insert(0, f"{ANALYSIS}/01_volumes_composites")
from lon_depth_composite import isotherm_depth_2d

EXPECT = {"V1": 1, "V2": -1}


def sign_frac(X, layer, seeds):
    ws = np.array([kmeans_svm(X, s, 10)[1][1] for s in seeds])
    return float((np.sign(ws) == EXPECT[layer]).mean()), float(np.median(ws))


rows = []
# ---------------- G1 ----------------
for reg in REGIONS:
    for m, mn in MONTHS.items():
        t = month_table(reg, m)
        for per, sel in (("1980-1999", t.jf_year <= 1999), ("2000-2023", t.jf_year >= 2000)):
            s = t[sel]
            for L in ("V1", "V2"):
                f, med = sign_frac(s[["SST", L]].values, L, range(50))
                rows.append(
                    dict(
                        test="G1 period split",
                        region=reg,
                        month=mn,
                        layer=L,
                        subset=per,
                        n=len(s),
                        n_ElNino=int((s.category == "El Nino").sum()),
                        n_LaNina=int((s.category == "La Nina").sum()),
                        frac_expected_sign_50seeds=f,
                        median_w_vol=med,
                    )
                )
G1 = pd.DataFrame(rows)
G1.to_csv(f"{OUT}/G1_sign_test_by_period.csv", index=False)
print("G1: cases (of 24) with the expected sign in ALL 50 seeds, by period:")
print(G1.assign(ok=G1.frac_expected_sign_50seeds == 1).groupby("subset").ok.agg(["sum", "count"]).to_string())
print("G1 exceptions (fraction of seeds with expected sign < 1):")
print(
    G1[G1.frac_expected_sign_50seeds < 1][
        [
            "region",
            "month",
            "layer",
            "subset",
            "n",
            "n_ElNino",
            "n_LaNina",
            "frac_expected_sign_50seeds",
            "median_w_vol",
        ]
    ]
    .round(2)
    .to_string(index=False)
)
# ---------------- G3 ----------------
rows = []
DROP3 = {12: [1982, 1997, 2015], 1: [1983, 1998, 2016], 2: [1983, 1998, 2016]}
for reg in REGIONS:
    for m, mn in MONTHS.items():
        t = month_table(reg, m)
        variants = {
            "(i) all years": t,
            "(ii) without strongest El Nino (1982,1997,2015)": t[~t.year.isin(DROP3[m])],
            "(iii) also without 2023/24": t[~t.year.isin(DROP3[m]) & ~((t.jf_year == 2024))],
        }
        for vn, s in variants.items():
            for L in ("V1", "V2"):
                X = s[["SST", L]].values
                f10, _ = sign_frac(X, L, range(10))
                f50, med = sign_frac(X, L, range(50))
                rows.append(
                    dict(
                        test="G3 strongest El Nino removed",
                        region=reg,
                        month=mn,
                        layer=L,
                        variant=vn,
                        n=len(s),
                        frac_expected_10seeds=f10,
                        frac_expected_50seeds=f50,
                        median_w_vol=med,
                    )
                )
G3 = pd.DataFrame(rows)
G3.to_csv(f"{OUT}/G3_strongest_elnino_removed.csv", index=False)
print("\nG3: cases (of 24) where the expected sign holds in ALL seeds:")
print(
    G3.assign(ok10=G3.frac_expected_10seeds == 1, ok50=G3.frac_expected_50seeds == 1)
    .groupby("variant")[["ok10", "ok50"]]
    .sum()
    .to_string()
)
print("G3 exceptions:")
print(
    G3[G3.frac_expected_50seeds < 1][
        ["region", "month", "layer", "variant", "n", "frac_expected_10seeds", "frac_expected_50seeds", "median_w_vol"]
    ]
    .round(2)
    .to_string(index=False)
)
print(
    "\n2023/24 in the data: ONI DJF =",
    float(load_labels().query("jf_year==2024").oni.iloc[0]),
    "->",
    load_labels().query("jf_year==2024").category.iloc[0],
    "; December 2023 rows in the December tables:",
    int((month_table("Nino3.4", 12).jf_year == 2024).sum()),
    "; January/February 2024 rows:",
    int((month_table("Nino3.4", 1).jf_year == 2024).sum()),
)
# ---------------- G2 ----------------
Q = pd.read_csv(f"{OUT}/monthly_band_quantities.csv", parse_dates=["time"])
C = np.load(f"{ROOT}/data/cache/godas_band_cache.npz")
Q["month"] = Q.time.dt.month
Q["year"] = Q.time.dt.year
lon, depth, Tz = C["lon"], C["depth"], C["Tz"]
Q["jf_year"] = np.where(Q.month == 12, Q.year + 1, Q.year)
Q["i"] = np.arange(len(Q))
D = Q[Q.month.isin([12, 1, 2])].merge(load_labels()[["jf_year", "category"]], on="jf_year", how="inner")
BANDS = {"west": (lon >= 150) & (lon < 200), "central": (lon >= 200) & (lon < 240), "east": (lon >= 240) & (lon <= 280)}


def composite_stats(rows_):
    E, L = rows_[rows_.category == "El Nino"], rows_[rows_.category == "La Nina"]
    out = {}
    TE, TL = Tz[E.i.values].mean(0), Tz[L.i.values].mean(0)
    iso = {(t, p): isotherm_depth_2d(T2, depth, t) for t in (24, 26) for p, T2 in (("E", TE), ("L", TL))}
    for b, mk in BANDS.items():
        out[f"{b}_V1_swing"] = (E[f"V1_{b}"].mean() - L[f"V1_{b}"].mean()) / 1e14
        out[f"{b}_V2_swing"] = (E[f"V2_{b}"].mean() - L[f"V2_{b}"].mean()) / 1e14
        out[f"{b}_D24_swing"] = np.nanmean(iso[(24, "E")][mk] - iso[(24, "L")][mk])
        out[f"{b}_D26_swing"] = np.nanmean(iso[(26, "E")][mk] - iso[(26, "L")][mk])
        thL = np.nanmean((iso[(24, "L")] - iso[(26, "L")])[mk])
        thE = np.nanmean((iso[(24, "E")] - iso[(26, "E")])[mk])
        out[f"{b}_thick_La"] = thL
        out[f"{b}_thick_El"] = thE
        out[f"{b}_thick_change"] = thE - thL
        out[f"{b}_V2out_swing"] = (E[f"V2out_{b}"].mean() - L[f"V2out_{b}"].mean()) / 1e14
        out[f"{b}_V2sub_swing"] = (E[f"V2sub_{b}"].mean() - L[f"V2sub_{b}"].mean()) / 1e14
        out[f"{b}_surfcool_frac_La"] = L[f"Nout_{b}"].sum() / L[f"Nocean_{b}"].sum()
        out[f"{b}_surfcool_frac_El"] = E[f"Nout_{b}"].sum() / E[f"Nocean_{b}"].sum()
    return out


rng = np.random.default_rng(5)
B = 2000
res = []
for per, sel in (
    ("all (January years 1980-2024)", D.jf_year >= 0),
    ("1980-1999", D.jf_year <= 1999),
    ("2000-2023", D.jf_year >= 2000),
):
    d = D[sel]
    seas = {p: sorted(d[d.category == p].jf_year.unique()) for p in ("El Nino", "La Nina")}
    by = {s: g for s, g in d.groupby("jf_year")}
    est = composite_stats(d)
    bs = []
    for _ in range(B):
        pick = {p: rng.choice(seas[p], size=len(seas[p]), replace=True) for p in seas}
        bs.append(composite_stats(pd.concat([by[s] for p in pick for s in pick[p]])))
    bs = pd.DataFrame(bs)
    for k, v in est.items():
        lo, hi = np.nanpercentile(bs[k], [2.5, 97.5])
        res.append(
            dict(
                period=per,
                n_ElNino=len(seas["El Nino"]),
                n_LaNina=len(seas["La Nina"]),
                quantity=k,
                estimate=v,
                ci_lo=lo,
                ci_hi=hi,
            )
        )
G2 = pd.DataFrame(res)
G2.to_csv(f"{OUT}/G2_composites_by_period.csv", index=False)
print("\nG2: seasons per period/phase:", G2.groupby("period")[["n_ElNino", "n_LaNina"]].first().to_dict("index"))
pd.set_option("display.width", 250)
for q in (
    "thick_change",
    "V2_swing",
    "V1_swing",
    "D26_swing",
    "D24_swing",
    "V2out_swing",
    "V2sub_swing",
    "thick_La",
    "thick_El",
):
    sub = G2[G2.quantity.str.endswith(q)].copy()
    sub["band"] = sub.quantity.str.split("_").str[0]
    print(f"\n{q}:")
    print(
        sub.assign(
            txt=lambda x: x.estimate.round(2).astype(str)
            + " ["
            + x.ci_lo.round(2).astype(str)
            + ", "
            + x.ci_hi.round(2).astype(str)
            + "]"
        )
        .pivot(index="band", columns="period", values="txt")
        .to_string()
    )
for q in ("surfcool_frac_La", "surfcool_frac_El"):
    sub = G2[G2.quantity.str.endswith(q)].copy()
    sub["band"] = sub.quantity.str.split("_").str[0]
    print(f"\n{q} (central/east/west):")
    print(sub.pivot(index="band", columns="period", values="estimate").round(2).to_string())
