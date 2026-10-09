"""Sign test of the volume component w_vol of the SVM boundary (K=3 K-means, 10 random initialisations per case) for the two layers, four Nino regions
and the three winter months, (a) without the strong El Nino seasons 1982/83, 1997/98 and 2015/16 and (b) on linearly detrended series.
A case is consistent when every initialisation gives w_vol > 0 for V1 or w_vol < 0 for V2.  Writes review_sign_tests.csv (appendix sign-test table).
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, sys
import numpy as np, pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.svm import SVC

HERE = RESULTS + "/06_outcrop_and_signs"
os.makedirs(HERE, exist_ok=True)
R = RESULTS
sys.path.insert(0, f"{ANALYSIS}/02_ari_vs_oni")
from run_circularity_check import load_sst, REGIONS

ts = pd.read_csv(f"{R}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[["time", "V1", "V2"]]
MON = {12: "Dec", 1: "Jan", 2: "Feb"}
SST = {r: load_sst(u) for r, u in REGIONS.items()}


def sign_frac(X, seeds=10):
    Z = StandardScaler().fit_transform(X)
    pos = 0
    for s in range(seeds):
        cl = KMeans(n_clusters=3, random_state=s, n_init=10).fit_predict(Z)
        ms = {c: X[cl == c, 0].mean() for c in np.unique(cl)}
        om = {o: n for n, o in enumerate(sorted(ms, key=ms.get))}
        co = np.array([om[c] for c in cl])
        m = np.isin(co, [0, 2])
        w = SVC(kernel="linear", C=1e6).fit(Z[m], np.where(co[m] == 0, -1, 1)).coef_[0]
        pos += w[1] > 0
    return pos / seeds


def sign_test(label, drop_years=None, detrend=False):
    out = []
    for reg in REGIONS:
        d = ts.merge(SST[reg], on="time")
        d["y"] = d.time.dt.year
        d["m"] = d.time.dt.month
        for m in (12, 1, 2):
            sub = d[d.m == m].copy()
            if drop_years:
                sub = sub[~sub.y.isin(drop_years[m])]
            if detrend:
                for c in ("SST", "V1", "V2"):
                    sub[c] = sub[c] - np.polyval(np.polyfit(sub.y, sub[c], 1), sub.y) + sub[c].mean()
            for L in ("V1", "V2"):
                out.append(
                    dict(
                        test=label,
                        region=reg,
                        month=MON[m],
                        layer=L,
                        n=len(sub),
                        frac_wvol_positive=sign_frac(sub[["SST", L]].values),
                    )
                )
    return pd.DataFrame(out)


res = [
    sign_test(
        "without strong El Nino", drop_years={12: [1982, 1997, 2015], 1: [1983, 1998, 2016], 2: [1983, 1998, 2016]}
    ),
    sign_test("detrended", detrend=True),
]
res = pd.concat(res)
res.to_csv(f"{HERE}/review_sign_tests.csv", index=False)
print(res.groupby(["test", "layer"]).frac_wvol_positive.agg(["min", "max", "mean"]).round(2))
print(
    "cases not at expected extreme:",
    res[((res.layer == "V1") & (res.frac_wvol_positive < 1)) | ((res.layer == "V2") & (res.frac_wvol_positive > 0))][
        ["test", "region", "month", "layer", "frac_wvol_positive"]
    ].to_string(index=False),
)
