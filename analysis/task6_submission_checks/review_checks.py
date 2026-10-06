"""Pre-submission review follow-ups (kept small).
 (a) sign test without the strong El Nino years (1982/83, 1997/98, 2015/16); (b) sign test on linearly detrended series;
 (c) paired bootstrap of ARI(SST+V1) - ARI(SST only) per region; (d) V2 outcrop split (surface T<26 vs >=26 columns)
 and fraction of central-band area where the 26C isotherm is pinned at the top level.
Run with the `enso` conda env."""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, sys
import numpy as np, pandas as pd, xarray as xr
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC
from sklearn.metrics import adjusted_rand_score
HERE = RESULTS + "/task6_submission_checks"; os.makedirs(HERE, exist_ok=True); R = RESULTS
sys.path.insert(0, f"{ANALYSIS}/task2_circularity")
from run_circularity_check import load_sst, REGIONS
ts = pd.read_csv(f"{R}/task1_relabeling/monthly_timeseries.csv", parse_dates=["time"])[["time", "V1", "V2"]]
lab = pd.read_csv(f"{R}/task3_labels/oni_djf_labels.csv"); CODE = {"La Nina": 0, "Neutral": 1, "El Nino": 2}
MON = {12: "Dec", 1: "Jan", 2: "Feb"}
SST = {r: load_sst(u) for r, u in REGIONS.items()}

def sign_frac(X, seeds=10):
    Z = StandardScaler().fit_transform(X); pos = 0
    for s in range(seeds):
        cl = KMeans(n_clusters=3, random_state=s, n_init=10).fit_predict(Z)
        ms = {c: X[cl == c, 0].mean() for c in np.unique(cl)}; om = {o: n for n, o in enumerate(sorted(ms, key=ms.get))}
        co = np.array([om[c] for c in cl]); m = np.isin(co, [0, 2])
        w = SVC(kernel="linear", C=1e6).fit(Z[m], np.where(co[m] == 0, -1, 1)).coef_[0]; pos += w[1] > 0
    return pos / seeds

def sign_test(label, drop_years=None, detrend=False):
    out = []
    for reg in REGIONS:
        d = ts.merge(SST[reg], on="time"); d["y"] = d.time.dt.year; d["m"] = d.time.dt.month
        for m in (12, 1, 2):
            sub = d[d.m == m].copy()
            if drop_years: sub = sub[~sub.y.isin(drop_years[m])]
            if detrend:
                for c in ("SST", "V1", "V2"):
                    sub[c] = sub[c] - np.polyval(np.polyfit(sub.y, sub[c], 1), sub.y) + sub[c].mean()
            for L in ("V1", "V2"):
                out.append(dict(test=label, region=reg, month=MON[m], layer=L, n=len(sub), frac_wvol_positive=sign_frac(sub[["SST", L]].values)))
    return pd.DataFrame(out)

res = [sign_test("without strong El Nino", drop_years={12: [1982, 1997, 2015], 1: [1983, 1998, 2016], 2: [1983, 1998, 2016]}),
       sign_test("detrended", detrend=True)]
res = pd.concat(res); res.to_csv(f"{HERE}/review_sign_tests.csv", index=False)
print(res.groupby(["test", "layer"]).frac_wvol_positive.agg(["min", "max", "mean"]).round(2))
print("cases not at expected extreme:", res[((res.layer == "V1") & (res.frac_wvol_positive < 1)) | ((res.layer == "V2") & (res.frac_wvol_positive > 0))][["test","region","month","layer","frac_wvol_positive"]].to_string(index=False))

# ---- (c) paired bootstrap of ARI gain
rng = np.random.default_rng(1); B = 500; rows = []
for reg in REGIONS:
    d = ts.merge(SST[reg], on="time"); d["y"] = d.time.dt.year; d["m"] = d.time.dt.month
    data = {}
    for m in (12, 1, 2):
        s = d[d.m == m].copy(); s["jf"] = np.where(m == 12, s.y + 1, s.y); s = s.merge(lab[["jf_year", "category"]], left_on="jf", right_on="jf_year")
        s["code"] = s.category.map(CODE); data[m] = s
    def ari(s, cols):
        Z = StandardScaler().fit_transform(s[cols].values)
        return adjusted_rand_score(s.code.values, KMeans(n_clusters=3, random_state=0, n_init=5).fit_predict(Z))
    obs = np.mean([ari(data[m], ["SST", "V1"]) - ari(data[m], ["SST"]) for m in data])
    bs = []
    for _ in range(B):
        bs.append(np.mean([ari(data[m].iloc[rng.integers(0, len(data[m]), len(data[m]))], ["SST", "V1"]) - ari(data[m].iloc[rng.integers(0, len(data[m]), len(data[m]))], ["SST"]) for m in data]))
    rows.append(dict(region=reg, ari_gain=obs, ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5)))
    print(rows[-1])
pd.DataFrame(rows).to_csv(f"{HERE}/review_ari_gain_bootstrap.csv", index=False)
