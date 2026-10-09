"""B. Fixed-depth control by longitude band. Feature = cos(lat)-weighted mean temperature of 0-50 m (levels 5..45) or 50-150 m
(levels 55..145) over the whole box or one band; Nino 3.4 (and, in the full grid, every Nino region) SST on the other axis.
K=3 + linear SVM as in the paper (seed 0, n_init=10: values comparable to Table 3), sign over 50 seeds, and the plain
within-month Pearson correlation of the feature with SST.  The whole-box December / Nino 3.4 rows must reproduce Table 3
(0-50 m: (0.734, 0.654); 50-150 m: (0.797, 0.703))."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

Q = pd.read_csv(f"{OUT}/monthly_band_quantities.csv", parse_dates=["time"])
AREAS = ["box", "west", "central", "east"]
LAYERS = {"T050": "0-50 m", "T50150": "50-150 m"}
rows = []
for reg in REGIONS:
    sst = load_sst(reg)
    for m, mn in MONTHS.items():
        t = Q.merge(sst, on="time")
        t = t[t.time.dt.month == m].reset_index(drop=True)
        for area in AREAS:
            for lk, ln in LAYERS.items():
                X = t[["SST", f"{lk}_{area}"]].values
                co, w, b, sc, Z = kmeans_svm(X, 0, 10)
                ws = np.array([kmeans_svm(X, s, 10)[1] for s in range(50)])
                a = w / sc.scale_  # physical-unit components (w/sigma), the quantity listed in the paper's Table 3
                rows.append(
                    dict(
                        region=reg,
                        month=mn,
                        area=area,
                        layer=ln,
                        w_SST=w[0],
                        w_feat=w[1],
                        a_SST_physical=a[0],
                        a_feat_physical=a[1],
                        frac_seeds_wfeat_positive=(ws[:, 1] > 0).mean(),
                        wfeat_range_min=ws[:, 1].min(),
                        wfeat_range_max=ws[:, 1].max(),
                        r_SST_feature=np.corrcoef(X[:, 0], X[:, 1])[0, 1],
                        n=len(t),
                    )
                )
R_ = pd.DataFrame(rows)
R_.to_csv(f"{OUT}/B_fixed_depth_by_band_full_grid.csv", index=False)
print("Reproduce Table 3 (December, Nino 3.4, whole box):")
print(
    R_[(R_.region == "Nino3.4") & (R_.month == "December") & (R_.area == "box")][
        ["layer", "w_SST", "w_feat", "a_SST_physical", "a_feat_physical"]
    ]
    .round(3)
    .to_string(index=False)
)
print(
    "  -> Table 3 lists (0.734, 0.654) and (0.797, 0.703): these are the PHYSICAL-unit components a = w/sigma, not the standardised w."
)
print(
    "\nDecember, Nino 3.4, by band (seed 0 vector; share of 50 seeds with w_feat>0; range of w_feat over 50 seeds; r with SST):"
)
print(
    R_[(R_.region == "Nino3.4") & (R_.month == "December")][
        [
            "area",
            "layer",
            "w_SST",
            "w_feat",
            "frac_seeds_wfeat_positive",
            "wfeat_range_min",
            "wfeat_range_max",
            "r_SST_feature",
        ]
    ]
    .round(3)
    .to_string(index=False)
)
sg = R_.assign(sign_pos=R_.w_feat > 0)
print("\nFull grid (all regions x months): fraction of cases with a positive feature coefficient, by area and layer:")
print(sg.groupby(["area", "layer"]).sign_pos.agg(["mean", "sum", "count"]).round(2).to_string())
print("min / max r(SST, feature) by area and layer over the full grid:")
print(R_.groupby(["area", "layer"]).r_SST_feature.agg(["min", "max"]).round(2).to_string())
