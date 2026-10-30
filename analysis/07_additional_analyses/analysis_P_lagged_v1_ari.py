"""P. ARI against ONI with a layer volume taken L months before the SST month (volume leading), L = 0..6.
Usage: python analysis_P_lagged_v1_ari.py [V1|V2]   (default V1; V2 writes P_lagged_v2_*.csv with the same layout, V1 replaced by V2)
For each DJF month m the features are Nino R SST in month m and V1 in month m-L (L = 3 is the 3-month lead of the 24 C volume in
Figure 8).  Same clustering and paired bootstrap as analysis_C2_own_region_gain.py (K = 3 on standardised features, seed 0; point
estimates n_init=10, resamples n_init=5; 500 resamples).
  P_lagged_v1_ari.csv      : by lead and region, DJF-mean ARI(SST), ARI(SST, V1_L), own-region gain with a per-month paired-bootstrap
                             interval; for L = 0 and L = 3 also the shared-season interval and the gain over (Nino R SST, Nino 3.4 SST).
  P_lagged_v1_diagnostics.csv : by lead, within-month correlation of V1_L with the DJF ONI, skewness of V1_L and ARI of V1_L alone;
                             by region, correlation of the SST with the ONI, skewness of the SST and the mean size of the warmest
                             SST-only and (SST, V1) clusters (DJF means over the three months).
  P_lagged_v1_by_month.csv : point estimates by month for L = 0 and L = 3 (ARI of SST alone and of SST with V1_L).
L = 0 reproduces C2_own_region_ari_gain.csv (V1) and the SST, V2 row of circularity_results.csv (V2).
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
from multiprocessing import Pool
from scipy.stats import skew

B = 500
LAYER = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in ("V1", "V2") else "V1"
SEED0 = {"V1": 100, "V2": 600}[LAYER]  # V1 seeds unchanged from the first version of this script
TAG = LAYER.lower()
LEADS = range(0, 7)
SSTR = {"1+2": "Nino1+2", "3": "Nino3", "3.4": "Nino3.4", "4": "Nino4"}


def tables(lead):
    ssts = {k: load_sst(v).rename(columns={"SST": f"SST{k}"}) for k, v in SSTR.items()}
    labels = load_labels()
    ts = load_volumes()
    v = ts[["time", LAYER]].copy()
    v["time"] = v.time + pd.DateOffset(months=lead)  # the volume of month t-L is paired with SST of month t
    out = {}
    for m in MONTHS:
        d = ts[["time"]].merge(v, on="time")
        for k in SSTR:
            d = d.merge(ssts[k], on="time")
        d = d[d.time.dt.month == m].copy()
        d["year"] = d.time.dt.year
        d["jf_year"] = np.where(m == 12, d.year + 1, d.year)
        d = d.merge(labels[["jf_year", "category", "oni"]], on="jf_year", how="inner")
        d["cat_code"] = d.category.map(CODE)
        out[m] = d.reset_index(drop=True)
    return out


def labels_of(d, cols, n_init):
    Z = StandardScaler().fit_transform(d[cols].values)
    return KMeans(n_clusters=3, random_state=0, n_init=n_init).fit_predict(Z)


def ari_rows(d, cols, n_init):
    return adjusted_rand_score(d.cat_code.values, labels_of(d, cols, n_init))


def warm_size(d, cols):
    """size of the cluster with the highest mean of the first feature (SST)"""
    cl = labels_of(d, cols, 10)
    x = d[cols[0]].values
    return np.bincount(cl)[np.argmax([x[cl == c].mean() for c in range(3)])]


def paired(tabs, colsA, colsB, scheme, seed):
    rng = np.random.default_rng(seed)
    obs = {m: ari_rows(tabs[m], colsA, 10) - ari_rows(tabs[m], colsB, 10) for m in MONTHS}
    seasons = sorted(set().union(*[set(tabs[m].jf_year) for m in MONTHS]))
    avg = []
    for _ in range(B):
        if scheme == "per-month":
            samp = {m: tabs[m].iloc[rng.integers(0, len(tabs[m]), len(tabs[m]))] for m in MONTHS}
        else:
            pick = rng.choice(seasons, size=len(seasons), replace=True)
            samp = {m: pd.concat([tabs[m][tabs[m].jf_year == s] for s in pick]) for m in MONTHS}
        avg.append(np.mean([ari_rows(samp[m], colsA, 5) - ari_rows(samp[m], colsB, 5) for m in MONTHS]))
    lo, hi = np.percentile(avg, [2.5, 97.5])
    return np.mean(list(obs.values())), lo, hi


def task(args):
    lead, k = args
    tabs = tables(lead)
    s, v = f"SST{k}", LAYER
    seed = SEED0 + 10 * lead + list(SSTR).index(k)
    row = dict(
        lead_months=lead,
        region=SSTR[k],
        ARI_SST=np.mean([ari_rows(tabs[m], [s], 10) for m in MONTHS]),
        **{f"ARI_SST_{LAYER}": np.mean([ari_rows(tabs[m], [s, v], 10) for m in MONTHS])},
    )
    row["gain"], row["ci_lo"], row["ci_hi"] = paired(tabs, [s, v], [s], "per-month", seed)
    if lead in (0, 3):
        _, row["ci_lo_shared"], row["ci_hi_shared"] = paired(tabs, [s, v], [s], "shared-season", seed + 1000)
        if k != "3.4":
            row["gain_with_N34"], row["ci_lo_with_N34"], row["ci_hi_with_N34"] = paired(
                tabs, [s, "SST3.4", v], [s, "SST3.4"], "per-month", seed + 2000
            )
    print(f"lead {lead} {SSTR[k]:8s} gain {row['gain']:+.3f} [{row['ci_lo']:+.3f}, {row['ci_hi']:+.3f}]", flush=True)
    return row


def diagnostics():
    rows = []
    for lead in LEADS:
        tabs = tables(lead)
        rows.append(
            dict(
                kind=f"{LAYER} lead",
                lead_months=lead,
                r_with_ONI=np.mean([tabs[m][[LAYER, "oni"]].corr().iloc[0, 1] for m in MONTHS]),
                skewness=np.mean([skew(tabs[m][LAYER]) for m in MONTHS]),
                ARI_alone=np.mean([ari_rows(tabs[m], [LAYER], 10) for m in MONTHS]),
            )
        )
    tabs = tables(0)
    for k, reg in SSTR.items():
        s = f"SST{k}"
        rows.append(
            dict(
                kind="SST",
                region=reg,
                r_with_ONI=np.mean([tabs[m][[s, "oni"]].corr().iloc[0, 1] for m in MONTHS]),
                skewness=np.mean([skew(tabs[m][s]) for m in MONTHS]),
                ARI_alone=np.mean([ari_rows(tabs[m], [s], 10) for m in MONTHS]),
                warm_cluster_SST=np.mean([warm_size(tabs[m], [s]) for m in MONTHS]),
                **{f"warm_cluster_SST_{LAYER}": np.mean([warm_size(tabs[m], [s, LAYER]) for m in MONTHS])},
                n_ElNino_labels=np.mean([(tabs[m].category == "El Nino").sum() for m in MONTHS]),
            )
        )
    return pd.DataFrame(rows)


def by_month():
    rows = []
    for lead in (0, 3):
        tabs = tables(lead)
        for k, reg in SSTR.items():
            for m, mn in MONTHS.items():
                rows.append(
                    dict(
                        lead_months=lead,
                        region=reg,
                        month=mn,
                        n=len(tabs[m]),
                        ARI_SST=ari_rows(tabs[m], [f"SST{k}"], 10),
                        **{f"ARI_SST_{LAYER}": ari_rows(tabs[m], [f"SST{k}", LAYER], 10)},
                    )
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    BM = by_month()
    BM.round(4).to_csv(f"{OUT}/P_lagged_{TAG}_by_month.csv", index=False)
    print(BM.round(3).to_string())
    D = diagnostics()
    D.round(4).to_csv(f"{OUT}/P_lagged_{TAG}_diagnostics.csv", index=False)
    print(D.round(3).to_string())
    with Pool(min(8, _os.cpu_count() or 1)) as p:
        rows = p.map(task, [(L, k) for L in LEADS for k in SSTR])
    P = pd.DataFrame(rows)
    P.round(4).to_csv(f"{OUT}/P_lagged_{TAG}_ari.csv", index=False)
    print(P.round(3).to_string())
    if LAYER == "V1":
        C2 = pd.read_csv(f"{OUT}/C2_own_region_ari_gain.csv")
        C2 = C2[(C2.month == "DJF mean") & (C2.scheme == "per-month")]
        print("lead 0 matches C2 point estimates:", np.allclose(P[P.lead_months == 0]["gain"].values, C2["diff"].values, atol=1e-4))
    else:
        S = pd.read_csv(f"{RESULTS}/02_ari_vs_oni/circularity_results.csv")
        s2 = S[S.feature_set.str.contains("SST, V2") & ~S.feature_set.str.contains("V1")].groupby("region").ARI.mean()
        print("lead 0 matches circularity (SST, V2):", np.allclose(P[P.lead_months == 0].set_index("region")["ARI_SST_V2"].reindex(s2.index).values, s2.values, atol=1e-4))
