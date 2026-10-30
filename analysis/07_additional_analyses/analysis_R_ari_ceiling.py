"""R. Why K = 3 clusters agree only partly with the ONI categories.
For one feature at a time (Nino R SST for each region, and V1 and V2, which do not depend on the region), and for each DJF month:
  * ARI of K-means (K = 3, standardised, seed 0, n_init = 10, as in the paper) against the ONI labels;
  * the best ARI reachable by cutting the same feature at two thresholds (every pair of midpoints between sorted values is tried).
    This ceiling uses the labels, so it is a diagnostic of how well the feature orders the seasons, not a classifier;
  * the K-means ARI of the linearly detrended feature;
  * the K-means cluster sizes (coldest to warmest by mean SST; for V2, by the mean SST of the same seasons), the number of seasons
    whose cluster differs from the ONI category, the median |ONI| of those seasons, and the share of them placed one category too cold
    (El Nino -> Neutral or Neutral -> La Nina).
Writes R_ari_ceiling_by_month.csv, R_ari_ceiling.csv (DJF means) and R_misclassified_seasons.csv.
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
from scipy.signal import detrend

FEATURES = [("SST", r) for r in REGIONS] + [("V1", None), ("V2", None)]


def kmeans_ordered(x, order_by):
    """K = 3 on the standardised feature; clusters ordered by the mean of order_by (cold to warm)"""
    Z = StandardScaler().fit_transform(np.c_[x])
    cl = KMeans(n_clusters=3, random_state=0, n_init=10).fit_predict(Z)
    o = np.argsort([order_by[cl == c].mean() for c in range(3)])
    rank = {c: i for i, c in enumerate(o)}
    return np.array([rank[c] for c in cl])


def best_cut(x, y):
    xs = np.unique(x)
    mids = (xs[:-1] + xs[1:]) / 2
    best = -1.0
    for i in range(len(mids)):
        for j in range(i + 1, len(mids)):
            best = max(best, adjusted_rand_score(y, np.digitize(x, [mids[i], mids[j]])))
    return best


def main():
    rows, wrong_rows = [], []
    for feat, reg in FEATURES:
        for m, mn in MONTHS.items():
            d = month_table(reg or "Nino3.4", m).dropna(subset=["cat_code"]).reset_index(drop=True)
            col = "SST" if feat == "SST" else feat
            x = d[col].values.astype(float)
            y = d.cat_code.values.astype(int)
            cl = kmeans_ordered(x, d.SST.values)
            wrong = cl != y
            down = ((y == 2) & (cl == 1)) | ((y == 1) & (cl == 0))
            rows.append(
                dict(
                    feature=feat if feat != "SST" else f"SST {reg}",
                    month=mn,
                    ARI_kmeans=adjusted_rand_score(y, cl),
                    ARI_best_cut=best_cut(x, y),
                    ARI_kmeans_detrended=adjusted_rand_score(y, kmeans_ordered(detrend(x) + x.mean(), d.SST.values)),
                    size_cold=int((cl == 0).sum()),
                    size_mid=int((cl == 1).sum()),
                    size_warm=int((cl == 2).sum()),
                    n_LaNina=int((y == 0).sum()),
                    n_Neutral=int((y == 1).sum()),
                    n_ElNino=int((y == 2).sum()),
                    n_misclassified=int(wrong.sum()),
                    median_absONI_misclassified=float(np.median(np.abs(d.oni[wrong]))) if wrong.any() else np.nan,
                    share_one_category_too_cold=float(down[wrong].mean()) if wrong.any() else np.nan,
                )
            )
            for i in np.where(wrong)[0]:
                wrong_rows.append(
                    dict(
                        feature=rows[-1]["feature"],
                        month=mn,
                        season=f"{d.jf_year[i] - 1}/{str(d.jf_year[i])[-2:]}",
                        ONI=d.oni[i],
                        ONI_category=d.category[i],
                        cluster=["La Nina-like", "Neutral", "El Nino-like"][cl[i]],
                    )
                )
    Rm = pd.DataFrame(rows)
    Rm.round(4).to_csv(f"{OUT}/R_ari_ceiling_by_month.csv", index=False)
    num = [c for c in Rm.columns if c not in ("feature", "month")]
    Rs = Rm.groupby("feature", sort=False)[num].mean()
    Rs.round(4).to_csv(f"{OUT}/R_ari_ceiling.csv")
    pd.DataFrame(wrong_rows).to_csv(f"{OUT}/R_misclassified_seasons.csv", index=False)
    pd.set_option("display.width", 250)
    print(Rm.round(2).to_string(index=False))
    print(Rs.round(2).to_string())
    W = pd.DataFrame(wrong_rows)
    print("all misclassified: median |ONI| %.2f, share with |ONI| < 1.0: %.2f" % (W.ONI.abs().median(), (W.ONI.abs() < 1.0).mean()))


if __name__ == "__main__":
    main()
