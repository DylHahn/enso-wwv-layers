"""T. What splitting the warm water into two layers adds over a single volume (Section 3.5 and Figure 8 of the paper).
The split is (V1, V2); the single volume is V1+V2 (the volume above 24 C in the same box) and, for reference, the conventional WWV
(T >= 20 C, 120E-80W).  Monthly anomalies are departures from the 1980-2023 calendar-month mean.
  (a) K-means on volumes only (K = 3, standardised, seed 0; point estimates n_init = 10, resamples n_init = 5): ARI against the ONI
      categories for each DJF month with the volume taken L = 0..7 months before that month, DJF mean, for (V1, V2), V1 alone,
      V2 alone, V1+V2 and WWV.  95% intervals from 1000
      resamples of the years of each month; paired intervals for the split at L = 0 minus V1+V2 or WWV at L = 0 and at their best
      lead, of V1 or V2 alone minus V1+V2, and of (V1, V2) minus V1 or V2 alone, all at L = 0 unless stated, on the seasons
      common to both (T_kmeans_by_lead.csv, T_kmeans_paired.csv).  For each single volume and lead, the K-means ARI is set
      against the best ARI of any two-threshold division of the same volume, the ceiling for a one-variable classification
      (T_kmeans_ceiling_by_lead.csv).
  (b) Correlation of anomalies with the Nino 3.4 SST anomaly, volume leading by 0..12 months, for the contrast
      C = z(V1) - z(V2) (standardised anomalies), the sum V1+V2, V1, V2 and WWV; moving-block bootstrap (12-month blocks, 2000
      resamples) of the lag of the largest correlation and of the correlations at lag 0 and at the sum's best lead
      (T_leadlag.csv, T_leadlag_bootstrap.csv).
  (c) ENSO type: DJF-mean anomalies of the 43 complete seasons; the cold-tongue and warm-pool indices of Ren and Jin (2011),
      N_CT = N3 - a N4 and N_WP = N4 - a N3 with a = 2/5 when N3 N4 > 0 and 0 otherwise; leave-one-season-out linear regression
      skill (1 - MSE / variance) of (V1, V2), V1+V2, WWV, Nino 3.4 SST, and V1 and V2 alone; 95% intervals from 4000 season resamples of the
      cross-validated errors, and paired intervals of the MSE difference (T_enso_type_skill.csv).
  (d) Hindcast: DJF ONI predicted from the Nino 3.4 anomaly of an earlier month M (persistence) with and without a volume anomaly
      of the same month, leave-one-season-out linear regression; skill and the paired MSE gain over persistence with a 95% season
      bootstrap interval (T_hindcast.csv).
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
from multiprocessing import Pool
from sklearn.linear_model import LinearRegression

B_ARI, B_LAG, B_CV = 1000, 2000, 4000
LEADS = range(0, 8)


def series():
    ts = load_volumes()[["time", "V1", "V2"]]
    cw = pd.read_csv(f"{RESULTS}/04_lead_lag/conventional_wwv_monthly.csv", parse_dates=["time"]).rename(
        columns={"WWV_conventional": "WWV"}
    )
    d = ts.merge(cw[["time", "WWV"]], on="time")
    for r, k in (("Nino3.4", "N34"), ("Nino3", "N3"), ("Nino4", "N4")):
        d = d.merge(load_sst(r).rename(columns={"SST": k}), on="time")
    d["Vsum"] = d.V1 + d.V2
    for c in ("V1", "V2", "Vsum", "WWV", "N34", "N3", "N4"):
        d[c + "a"] = d[c] - d.groupby(d.time.dt.month)[c].transform("mean")
    z = lambda s: (s - s.mean()) / s.std()
    d["C"] = z(d.V1a) - z(d.V2a)
    return d.reset_index(drop=True)


D = series()
LAB = load_labels()
FEATS = {"split": ["V1", "V2"], "sum": ["Vsum"], "WWV": ["WWV"], "V1": ["V1"], "V2": ["V2"]}  # V1, V2 last: earlier seeds unchanged


# ---------------- (a) K-means on volumes only, by lead
def month_table(m, lead_by_feat):
    """one row per season for DJF month m; feature f taken lead_by_feat[f] months before month m; only seasons with all present"""
    out = None
    for f, L in lead_by_feat.items():
        v = D[["time"] + FEATS[f]].copy()
        v["time"] = v.time + pd.DateOffset(months=L)
        v = v[v.time.dt.month == m].rename(columns={c: f"{f}:{c}" for c in FEATS[f]})
        v["jf_year"] = np.where(m == 12, v.time.dt.year + 1, v.time.dt.year)
        v = v.drop(columns="time")
        out = v if out is None else out.merge(v, on="jf_year")
    out = out.merge(LAB[["jf_year", "category"]], on="jf_year")
    out["c"] = out.category.map(CODE)
    return out.reset_index(drop=True)


def ari(t, f, n_init):
    Z = StandardScaler().fit_transform(t[[f"{f}:{c}" for c in FEATS[f]]].values)
    return adjusted_rand_score(t.c, KMeans(n_clusters=3, random_state=0, n_init=n_init).fit_predict(Z))


def best_cut(x, c):
    """largest ARI of any division of a single volume into three classes by two thresholds, in either orientation"""
    xs = np.unique(x)
    best = 0.0
    for i in range(len(xs)):
        for j in range(i + 1, len(xs)):
            lab = np.digitize(x, [xs[i], xs[j]])
            best = max(best, adjusted_rand_score(c, lab), adjusted_rand_score(c, 2 - lab))
    return best


def ceiling_by_lead():
    """K-means ARI against the best two-threshold ARI of the same single volume, by lead (DJF mean)"""
    rows = []
    for f in ("V1", "V2", "sum", "WWV"):
        for L in LEADS:
            tabs = [month_table(m, {f: L}) for m in MONTHS]
            rows.append(dict(feature=f, lead_months=L, ARI_kmeans=np.mean([ari(t, f, 10) for t in tabs]),
                             ARI_best_cut=np.mean([best_cut(t[f"{f}:{FEATS[f][0]}"].values, t.c.values) for t in tabs])))
    return pd.DataFrame(rows)


def boot_single(args):
    f, L = args
    tabs = {m: month_table(m, {f: L}) for m in MONTHS}
    rng = np.random.default_rng(1000 + 10 * L + list(FEATS).index(f))
    est = np.mean([ari(tabs[m], f, 10) for m in MONTHS])
    bs = [np.mean([ari(t.iloc[rng.integers(0, len(t), len(t))], f, 5) for t in tabs.values()]) for _ in range(B_ARI)]
    return dict(feature=f, lead_months=L, ARI=est, ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5),
                n_seasons_Dec=len(tabs[12]))


def boot_paired(args):
    first, Lf, other, Lo, seed = args
    tabs = {m: month_table(m, {first: Lf, other: Lo}) for m in MONTHS}
    rng = np.random.default_rng(seed)
    diff = lambda T, n: np.mean([ari(t, first, n) - ari(t, other, n) for t in T.values()])
    est = diff(tabs, 10)
    bs = [diff({m: t.iloc[rng.integers(0, len(t), len(t))] for m, t in tabs.items()}, 5) for _ in range(B_ARI)]
    return dict(comparison=f"{first} (lead {Lf}) minus {other} (lead {Lo})", difference=est, ci_lo=np.percentile(bs, 2.5),
                ci_hi=np.percentile(bs, 97.5), n_seasons_Dec=len(tabs[12]))


# ---------------- (b) lead-lag with Nino 3.4
LAGCOLS = {"contrast": "C", "sum": "Vsuma", "V1": "V1a", "V2": "V2a", "WWV": "WWVa"}


def lagcorr(x, y, L):
    return np.corrcoef(x[: len(x) - L], y[L:])[0, 1]


def leadlag():
    y = D.N34a.values
    rows = [dict(series=k, lag_months=L, r=lagcorr(D[c].values, y, L)) for k, c in LAGCOLS.items() for L in range(13)]
    LL = pd.DataFrame(rows)
    best = LL.loc[LL.groupby("series").r.apply(lambda s: s.abs().idxmax())].set_index("series")
    Ls = int(best.loc["sum", "lag_months"])
    rng = np.random.default_rng(7)
    n, blk = len(D), 12
    out = []
    for _ in range(B_LAG):
        starts = rng.integers(0, n - blk + 1, int(np.ceil(n / blk)))
        idx = np.concatenate([np.arange(s, s + blk) for s in starts])[:n]
        # keep each lagged pair intact: resample pairs (x_t, y_t+L) for every lag from the same block indices
        res = {}
        for k in ("contrast", "sum", "WWV"):
            x = D[LAGCOLS[k]].values
            rr = []
            for L in range(13):
                xi, yi = x[: n - L], y[L:]
                j = idx[idx < n - L]
                rr.append(np.corrcoef(xi[j], yi[j])[0, 1])
            res[k] = rr
        out.append(
            dict(
                contrast_best_lag=int(np.argmax(np.abs(res["contrast"]))),
                sum_best_lag=int(np.argmax(np.abs(res["sum"]))),
                WWV_best_lag=int(np.argmax(np.abs(res["WWV"]))),
                contrast_r0=res["contrast"][0],
                sum_r0=res["sum"][0],
                sum_r_at_best=res["sum"][Ls],
                contrast_minus_sum_r0=res["contrast"][0] - res["sum"][0],
            )
        )
    return LL, best, pd.DataFrame(out)


# ---------------- (c) ENSO type, (d) hindcast
def loo(X, y):
    n = len(y)
    pr = np.empty(n)
    for i in range(n):
        m = np.arange(n) != i
        s = StandardScaler().fit(X[m])
        pr[i] = LinearRegression().fit(s.transform(X[m]), y[m]).predict(s.transform(X[i : i + 1]))[0]
    return (pr - y) ** 2


def skill_ci(e, y, rng):
    idx = [rng.integers(0, len(y), len(y)) for _ in range(B_CV)]
    sk = [1 - e[i].mean() / y[i].var() for i in idx]
    return 1 - e.mean() / y.var(), np.percentile(sk, 2.5), np.percentile(sk, 97.5), idx


def enso_type():
    d = D.copy()
    d["jf"] = np.where(d.time.dt.month == 12, d.time.dt.year + 1, d.time.dt.year)
    S = d[d.time.dt.month.isin([12, 1, 2])].groupby("jf").filter(lambda g: len(g) == 3).groupby("jf")[
        ["V1a", "V2a", "Vsuma", "WWVa", "N34a", "N3a", "N4a"]
    ].mean()
    S = S[S.index.isin(LAB.jf_year)]
    a = np.where(S.N3a * S.N4a > 0, 0.4, 0.0)
    S["NCT"] = S.N3a - a * S.N4a
    S["NWP"] = S.N4a - a * S.N3a
    preds = {"split": ["V1a", "V2a"], "sum": ["Vsuma"], "WWV": ["WWVa"], "Nino3.4 SST": ["N34a"]}
    rows = []
    rng = np.random.default_rng(11)
    for tgt in ("NCT", "NWP"):
        y = S[tgt].values
        E = {k: loo(S[c].values, y) for k, c in preds.items()}
        for k, e in E.items():
            sk, lo, hi, idx = skill_ci(e, y, rng)
            row = dict(target=tgt, predictor=k, n_seasons=len(y), skill=sk, ci_lo=lo, ci_hi=hi)
            if k in ("sum", "WWV"):
                dm = [(e[i] - E["split"][i]).mean() / y[i].var() for i in idx]  # skill(split) - skill(k)
                row.update(skill_split_minus_this=(e.mean() - E["split"].mean()) / y.var(), diff_ci_lo=np.percentile(dm, 2.5),
                           diff_ci_hi=np.percentile(dm, 97.5))
            rows.append(row)
    # each layer alone, on its own random stream so that the intervals above are unchanged: skill, and paired differences
    # against the sum (this minus sum) and against the two layers together (split minus this)
    rng2 = np.random.default_rng(12)
    for tgt in ("NCT", "NWP"):
        y = S[tgt].values
        Es, Esum = loo(S[preds["split"]].values, y), loo(S[preds["sum"]].values, y)
        for k in ("V1", "V2"):
            e = loo(S[[k + "a"]].values, y)
            sk, lo, hi, idx = skill_ci(e, y, rng2)
            dsum = [(Esum[i] - e[i]).mean() / y[i].var() for i in idx]
            dsp = [(e[i] - Es[i]).mean() / y[i].var() for i in idx]
            rows.append(dict(target=tgt, predictor=k, n_seasons=len(y), skill=sk, ci_lo=lo, ci_hi=hi,
                             skill_split_minus_this=(e.mean() - Es.mean()) / y.var(), diff_ci_lo=np.percentile(dsp, 2.5),
                             diff_ci_hi=np.percentile(dsp, 97.5), skill_this_minus_sum=(Esum.mean() - e.mean()) / y.var(),
                             sum_diff_ci_lo=np.percentile(dsum, 2.5), sum_diff_ci_hi=np.percentile(dsum, 97.5)))
    return pd.DataFrame(rows)


def hindcast():
    lab = LAB[["jf_year", "oni"]]
    rows = []
    rng = np.random.default_rng(13)
    for M in range(3, 12):
        x = D[D.time.dt.month == M].copy()
        x["jf_year"] = x.time.dt.year + 1
        x = x.merge(lab, on="jf_year").sort_values("jf_year")
        y = x.oni.values
        base = loo(x[["N34a"]].values, y)
        for k, cols in {"persistence": [], "V1": ["V1a"], "V2": ["V2a"], "sum": ["Vsuma"], "WWV": ["WWVa"],
                        "split": ["V1a", "V2a"]}.items():
            e = base if k == "persistence" else loo(x[["N34a"] + cols].values, y)
            sk, lo, hi, idx = skill_ci(e, y, rng)
            g = [(base[i] - e[i]).mean() / y[i].var() for i in idx]
            rows.append(dict(predictor_month=M, lead_to_December=12 - M, added=k, n_seasons=len(y), skill=sk, ci_lo=lo,
                             ci_hi=hi, gain_over_persistence=(base.mean() - e.mean()) / y.var(),
                             gain_ci_lo=np.percentile(g, 2.5), gain_ci_hi=np.percentile(g, 97.5)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    pd.set_option("display.width", 220)
    with Pool(min(8, _os.cpu_count() or 1)) as p:
        K = pd.DataFrame(p.map(boot_single, [(f, L) for f in FEATS for L in LEADS]))
    K.round(4).to_csv(f"{OUT}/T_kmeans_by_lead.csv", index=False)
    print(K.round(3).to_string(index=False))
    best = {f: int(K[K.feature == f].set_index("lead_months").ARI.idxmax()) for f in ("sum", "WWV")}
    jobs = [("split", 0, "sum", 0, 21), ("split", 0, "WWV", 0, 22), ("split", 0, "sum", best["sum"], 23),
            ("split", 0, "WWV", best["WWV"], 24), ("V1", 0, "sum", 0, 25), ("V2", 0, "sum", 0, 26), ("split", 0, "V1", 0, 27),
            ("split", 0, "V2", 0, 28)]
    with Pool(8) as p:
        KP = pd.DataFrame(p.map(boot_paired, jobs))
    KP.round(4).to_csv(f"{OUT}/T_kmeans_paired.csv", index=False)
    KC = ceiling_by_lead()
    KC.round(4).to_csv(f"{OUT}/T_kmeans_ceiling_by_lead.csv", index=False)
    print(KC.round(3).to_string(index=False))
    print(KP.round(3).to_string(index=False))
    LL, bestlag, LB = leadlag()
    LL.round(4).to_csv(f"{OUT}/T_leadlag.csv", index=False)
    summ = dict(
        r_sum_contrast_same_month=np.corrcoef(D.Vsuma, D.C)[0, 1],
        contrast_best_lag=int(bestlag.loc["contrast", "lag_months"]),
        contrast_best_r=bestlag.loc["contrast", "r"],
        sum_best_lag=int(bestlag.loc["sum", "lag_months"]),
        sum_best_r=bestlag.loc["sum", "r"],
        WWV_best_lag=int(bestlag.loc["WWV", "lag_months"]),
        WWV_best_r=bestlag.loc["WWV", "r"],
        share_contrast_best_lag_0=(LB.contrast_best_lag == 0).mean(),
        share_sum_best_lag_2_to_4=LB.sum_best_lag.between(2, 4).mean(),
        share_WWV_best_lag_3_to_7=LB.WWV_best_lag.between(3, 7).mean(),
        contrast_r0_lo=np.percentile(LB.contrast_r0, 2.5),
        contrast_r0_hi=np.percentile(LB.contrast_r0, 97.5),
        contrast_minus_sum_r0=bestlag.loc["contrast", "r"] - LL[(LL.series == "sum") & (LL.lag_months == 0)].r.iloc[0],
        contrast_minus_sum_r0_lo=np.percentile(LB.contrast_minus_sum_r0, 2.5),
        contrast_minus_sum_r0_hi=np.percentile(LB.contrast_minus_sum_r0, 97.5),
    )
    pd.Series(summ).to_csv(f"{OUT}/T_leadlag_bootstrap.csv", header=["value"])
    print(bestlag.round(3).to_string())
    print(pd.Series(summ).round(3).to_string())
    ET = enso_type()
    ET.round(4).to_csv(f"{OUT}/T_enso_type_skill.csv", index=False)
    print(ET.round(3).to_string(index=False))
    HC = hindcast()
    HC.round(4).to_csv(f"{OUT}/T_hindcast.csv", index=False)
    print(HC[HC.predictor_month.isin([11, 9, 7, 5, 3])].round(2).to_string(index=False))
