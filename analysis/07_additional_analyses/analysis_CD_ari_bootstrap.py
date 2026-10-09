"""C. ARI gain from adding V1 to an SST baseline that already contains Nino 3.4 SST:
      baseline (Nino R SST, Nino 3.4 SST)  vs  (Nino R SST, Nino 3.4 SST, V1),  R = 1+2, 3, 4.
   D. Volume-only vs SST-only:  ARI(V1, V2)  minus  ARI(Nino R SST only),  R = 1+2, 3, 3.4, 4.
Paired bootstrap, 500 resamples: the SAME resampled years feed both feature sets being compared (K-means seed 0, n_init=5 in the
resamples, to keep the bootstrap fast; point estimates use n_init=10 as in the paper's ARI table).  The DJF mean averages the three months.
Two resampling schemes are reported:
  'per-month'  : each calendar month resamples its own 44 years independently (the scheme used earlier in this project);
  'shared-season': seasons (jf_year) are resampled once and used for all three months (respects the strong overlap between
                   Dec, Jan and Feb of the same event)."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

B = 500
rng = np.random.default_rng(31)
SSTR = {"1+2": "Nino1+2", "3": "Nino3", "3.4": "Nino3.4", "4": "Nino4"}
ssts = {k: load_sst(v).rename(columns={"SST": f"SST{k}"}) for k, v in SSTR.items()}
labels = load_labels()
ts = load_volumes()
tabs = {}
for m in MONTHS:
    d = ts[["time", "V1", "V2"]]
    for k in SSTR:
        d = d.merge(ssts[k], on="time")
    d = d[d.time.dt.month == m].copy()
    d["year"] = d.time.dt.year
    d["jf_year"] = np.where(m == 12, d.year + 1, d.year)
    d = d.merge(labels[["jf_year", "category"]], on="jf_year", how="inner")
    d["cat_code"] = d.category.map(CODE)
    tabs[m] = d.reset_index(drop=True)


def ari_rows(d, cols, n_init):
    Z = StandardScaler().fit_transform(d[cols].values)
    return adjusted_rand_score(d.cat_code.values, KMeans(n_clusters=3, random_state=0, n_init=n_init).fit_predict(Z))


def diff_stat(tabs_, colsA, colsB, n_init):  # per-month ARI(A)-ARI(B)
    return {m: ari_rows(tabs_[m], colsA, n_init) - ari_rows(tabs_[m], colsB, n_init) for m in MONTHS}


def boot(colsA, colsB, scheme):
    out = {m: [] for m in MONTHS}
    avg = []
    seasons = sorted(set().union(*[set(tabs[m].jf_year) for m in MONTHS]))
    for _ in range(B):
        if scheme == "per-month":
            samp = {m: tabs[m].iloc[rng.integers(0, len(tabs[m]), len(tabs[m]))] for m in MONTHS}
        else:
            pick = rng.choice(seasons, size=len(seasons), replace=True)
            samp = {m: pd.concat([tabs[m][tabs[m].jf_year == s] for s in pick]) for m in MONTHS}
        dm = diff_stat(samp, colsA, colsB, 5)
        for m in MONTHS:
            out[m].append(dm[m])
        avg.append(np.mean(list(dm.values())))
    return out, np.array(avg)


rows = []


def run(tag, name, colsA, colsB):
    obs = diff_stat(tabs, colsA, colsB, 10)
    obsA = {m: ari_rows(tabs[m], colsA, 10) for m in MONTHS}
    obsB = {m: ari_rows(tabs[m], colsB, 10) for m in MONTHS}
    for scheme in ("per-month", "shared-season"):
        per, avg = boot(colsA, colsB, scheme)
        for m, mn in MONTHS.items():
            lo, hi = np.percentile(per[m], [2.5, 97.5])
            rows.append(
                dict(
                    analysis=tag,
                    comparison=name,
                    scheme=scheme,
                    month=mn,
                    ARI_first=obsA[m],
                    ARI_second=obsB[m],
                    diff=obs[m],
                    ci_lo=lo,
                    ci_hi=hi,
                )
            )
        lo, hi = np.percentile(avg, [2.5, 97.5])
        rows.append(
            dict(
                analysis=tag,
                comparison=name,
                scheme=scheme,
                month="DJF mean",
                ARI_first=np.mean(list(obsA.values())),
                ARI_second=np.mean(list(obsB.values())),
                diff=np.mean(list(obs.values())),
                ci_lo=lo,
                ci_hi=hi,
            )
        )
    r = [x for x in rows if x["comparison"] == name and x["month"] == "DJF mean"]
    print(
        f"{tag} {name:55s} DJF mean diff {r[0]['diff']:+.3f}  per-month CI [{r[0]['ci_lo']:+.3f}, {r[0]['ci_hi']:+.3f}] | shared-season CI [{r[1]['ci_lo']:+.3f}, {r[1]['ci_hi']:+.3f}]"
    )


print("C. gain from adding V1 to (Nino R SST, Nino 3.4 SST)")
run("C", "(1+2, 3.4, V1) minus (1+2, 3.4)", ["SST1+2", "SST3.4", "V1"], ["SST1+2", "SST3.4"])
run("C", "(3, 3.4, V1) minus (3, 3.4)", ["SST3", "SST3.4", "V1"], ["SST3", "SST3.4"])
run("C", "(4, 3.4, V1) minus (4, 3.4)", ["SST4", "SST3.4", "V1"], ["SST4", "SST3.4"])
run("C", "(3.4, V1) minus (3.4)  [existing check]", ["SST3.4", "V1"], ["SST3.4"])
run("C", "(1+2, V1) minus (1+2)  [existing check]", ["SST1+2", "V1"], ["SST1+2"])
print("D. volume-only (V1,V2) minus SST-only")
for k in SSTR:
    run("D", f"(V1,V2) minus (Nino {k} SST only)", ["V1", "V2"], [f"SST{k}"])
R_ = pd.DataFrame(rows).round(4)
R_.to_csv(f"{OUT}/CD_ari_paired_bootstrap.csv", index=False)
