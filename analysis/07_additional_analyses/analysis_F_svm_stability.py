"""F. SVM stability for all 24 region x month x layer cases (50 K-means seeds, n_init=10, as in the appendix table of SVM ranges; the first-10-seed range is also given).
Per seed: w in standardised space; unit normal n = w/||w|| (n_SST, n_vol); angle theta = atan2(n_vol, n_SST) in degrees (0 = SST axis, 90 = volume axis);
and the standardised centroid-difference vector between the El Nino-like and La Nina-like clusters, d = mean(z | El Nino-like) - mean(z | La Nina-like),
with its direction angle and the cosine between d and the SVM normal."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

rows = []
for reg in REGIONS:
    for m, mn in MONTHS.items():
        t = month_table(reg, m)
        for L, ln in (("V1", "First"), ("V2", "Second")):
            X = t[["SST", L]].values
            recs = []
            for s in range(50):
                co, w, b, sc, Z = kmeans_svm(X, s, 10)
                n = w / np.linalg.norm(w)
                d = Z[co == 2].mean(0) - Z[co == 0].mean(0)
                recs.append(
                    dict(
                        seed=s,
                        wS=w[0],
                        wV=w[1],
                        norm=np.linalg.norm(w),
                        nS=n[0],
                        nV=n[1],
                        theta=np.degrees(np.arctan2(n[1], n[0])),
                        dS=d[0],
                        dV=d[1],
                        theta_d=np.degrees(np.arctan2(d[1], d[0])),
                        cos_nd=float(n @ d / np.linalg.norm(d)),
                        n_la=int((co == 0).sum()),
                        n_el=int((co == 2).sum()),
                    )
                )
            r = pd.DataFrame(recs)
            r10 = r[r.seed < 10]
            row = dict(region=reg, month=mn, layer=ln)
            for c in ("nS", "nV", "theta", "dS", "dV", "theta_d", "cos_nd", "wS", "wV"):
                row.update(
                    {
                        f"{c}_mean": r[c].mean(),
                        f"{c}_min": r[c].min(),
                        f"{c}_max": r[c].max(),
                        f"{c}_min10": r10[c].min(),
                        f"{c}_max10": r10[c].max(),
                    }
                )
            row.update(
                dict(
                    n_distinct_theta=int(r.theta.round(3).nunique()),
                    sign_nV_ok=bool((r.nV > 0).all() if L == "V1" else (r.nV < 0).all()),
                    n_la_min=int(r.n_la.min()),
                    n_la_max=int(r.n_la.max()),
                    n_el_min=int(r.n_el.min()),
                    n_el_max=int(r.n_el.max()),
                )
            )
            rows.append(row)
R_ = pd.DataFrame(rows)
R_.to_csv(f"{OUT}/F_svm_stability_normalised.csv", index=False)
pd.set_option("display.width", 250)
print("All 24 cases: sign of n_vol consistent in every seed:", R_.sign_nV_ok.all())
print(
    R_[
        [
            "region",
            "month",
            "layer",
            "nV_mean",
            "nV_min",
            "nV_max",
            "theta_mean",
            "theta_min",
            "theta_max",
            "cos_nd_mean",
            "cos_nd_min",
        ]
    ]
    .round(2)
    .to_string(index=False)
)
print(
    "\nWidest range of theta over seeds:",
    round(float((R_.theta_max - R_.theta_min).max()), 1),
    "deg; median range",
    round(float((R_.theta_max - R_.theta_min).median()), 1),
)
print(
    "Widest range of n_vol:",
    round(float((R_.nV_max - R_.nV_min).max()), 2),
    "; of raw w_vol:",
    round(float((R_.wV_max - R_.wV_min).max()), 2),
)
# proposed replacement for Table 1 (Nino 3.4): unit-normal volume component and angle, with 50-seed ranges
t1 = R_[R_.region == "Nino3.4"]
lines = [
    "% Proposed replacement for Table 1 (Nino 3.4): unit normal of the SVM boundary in standardised space.",
    "% n_vol = w_vol/||w|| (mean [min, max] over 50 K-means initialisations); theta = atan2(n_vol, n_SST) in degrees.",
    "\\begin{tabular}{lcccc}",
    "\\toprule",
    "Month & Layer & $n_{\\text{vol}}$ & $\\theta$ ($^\\circ$) & centroid direction ($^\\circ$)\\\\",
    "\\midrule",
]
for _, r in t1.iterrows():
    lines.append(
        f"{r.month} & {r.layer} & {r.nV_mean:+.2f} [{r.nV_min:+.2f}, {r.nV_max:+.2f}] & {r.theta_mean:+.0f} [{r.theta_min:+.0f}, {r.theta_max:+.0f}] & {r.theta_d_mean:+.0f} [{r.theta_d_min:+.0f}, {r.theta_d_max:+.0f}]\\\\".replace(
            "+", "$+$"
        ).replace(
            "-", "$-$"
        )
    )
lines += ["\\bottomrule", "\\end{tabular}"]
open(f"{OUT}/F_proposed_Table1.tex", "w").write("\n".join(lines))
print("\n" + "\n".join(lines))
