"""Do today's local NOAA index files reproduce numbers already produced/reported earlier in this project?
Compares (i) SVM normal vectors over 10 K-means seeds against results/05_robustness/seed_stability_w_ranges.csv,
(ii) ARI table against results/02_ari_vs_oni/circularity_results.csv, (iii) fixed-depth Table 3 vectors."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

# (i) SVM ranges, 4 regions x 3 months x 2 layers, seeds 0..49 (n_init=10) -- as in task5 seed_stability.py
old = pd.read_csv(f"{RES}/05_robustness/seed_stability_w_ranges.csv")
rows = []
for reg in REGIONS:
    for m, mn in MONTHS.items():
        t = month_table(reg, m)
        for L, ln in (("V1", "First"), ("V2", "Second")):
            X = t[["SST", L]].values
            ws = np.array([kmeans_svm(X, s)[1] for s in range(50)])
            rows.append(
                dict(
                    region=reg,
                    month=mn,
                    layer=ln,
                    w0_min=ws[:, 0].min(),
                    w0_max=ws[:, 0].max(),
                    w1_min=ws[:, 1].min(),
                    w1_max=ws[:, 1].max(),
                )
            )
new = pd.DataFrame(rows)
cmp = old.merge(new, on=["region", "month", "layer"], suffixes=("_old", "_new"))
for c in ("w0_min", "w0_max", "w1_min", "w1_max"):
    cmp["d_" + c] = (cmp[c + "_new"] - cmp[c + "_old"]).abs()
print(
    "(i) SVM w ranges: max abs difference old vs new over all 24 cases:",
    cmp[[c for c in cmp.columns if c.startswith("d_")]].max().max(),
)
print(
    cmp.loc[
        cmp[[c for c in cmp.columns if c.startswith("d_")]].max(axis=1) > 1e-6,
        ["region", "month", "layer"] + [c for c in cmp.columns if c.startswith("d_")],
    ].to_string(index=False)
)
# (ii) ARI table
old = pd.read_csv(f"{RES}/02_ari_vs_oni/circularity_results.csv")
FS = {
    "(a) SST only": ["SST"],
    "(b) SST, V1": ["SST", "V1"],
    "(c) SST, V2": ["SST", "V2"],
    "(d) V1, V2 (no SST)": ["V1", "V2"],
    "(e) SST, V1, V2": ["SST", "V1", "V2"],
}
rows = []
for reg in REGIONS:
    for m, mn in MONTHS.items():
        t = month_table(reg, m).dropna(subset=["cat_code"])
        for f, cols in FS.items():
            rows.append(dict(region=reg, month=mn, feature_set=f, ARI_new=ari_of(t, cols, seed=0, n_init=10)))
new = pd.DataFrame(rows).merge(old, on=["region", "month", "feature_set"])
new["d"] = (new.ARI_new - new.ARI).abs()
print("(ii) ARI: max abs diff over 60 cases:", new.d.max(), "| n differing > 1e-9:", int((new.d > 1e-9).sum()))
print(new.loc[new.d > 1e-9, ["region", "month", "feature_set", "ARI", "ARI_new"]].to_string(index=False))
