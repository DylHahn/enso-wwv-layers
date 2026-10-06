"""Flag checks: (1) ARI gain from adding V1 to SST alone, per region, with K-means n_init = 5 (used for the point estimates quoted in the paper's text:
+0.21, +0.10, -0.04, -0.06) versus n_init = 10 (used for Table 6); (2) does K=4 separate the two strongest El Nino years in the second-layer
clustering for EVERY region and month (the supplement shows December for Nino 3.4, 1+2 and 4 only)?"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys; sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from common import *
print("(1) mean over DJF of ARI(SST,V1) - ARI(SST):")
for reg in REGIONS:
    out = {}
    for ni in (5, 10):
        out[ni] = np.mean([ari_of(month_table(reg, m).dropna(subset=["cat_code"]), ["SST", "V1"], 0, ni) - ari_of(month_table(reg, m).dropna(subset=["cat_code"]), ["SST"], 0, ni) for m in MONTHS])
    print(f"  {reg:8s} n_init=5: {out[5]:+.3f}   n_init=10: {out[10]:+.3f}")
print("\n(2) K=4 on (SST, V2): are the two strongest El Nino years (Dec 1997 & 2015; Jan/Feb 1998 & 2016) alone in a cluster of their own?")
STR = {12: [1997, 2015], 1: [1998, 2016], 2: [1998, 2016]}
for reg in REGIONS:
    for m, mn in MONTHS.items():
        t = month_table(reg, m); X = StandardScaler().fit_transform(t[["SST", "V2"]].values)
        res = []
        for seed in (0,):
            cl = KMeans(n_clusters=4, random_state=seed, n_init=10).fit_predict(X)
            ids = [cl[t.index[t.year == y][0]] for y in STR[m]]; same = ids[0] == ids[1]
            members = sorted(t.year[cl == ids[0]].tolist()) if same else None
            res.append((same, members))
        print(f"  {reg:8s} {mn:9s}: both in the same cluster = {res[0][0]}; cluster members = {res[0][1]}")
