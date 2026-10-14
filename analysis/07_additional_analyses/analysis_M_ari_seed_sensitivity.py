"""M. Seed sensitivity of the ARI scores of Table 7.  The paper's point estimates use one K-means seed (0, 10 restarts); here every
region x feature set x month is repeated with 100 seeds (each 10 restarts).  Reports, for the region mean over December-February,
the value at seed 0, and the mean, 5th and 95th percentile over seeds, and the same for the ARI gain from adding V1 to SST.
Writes M_ari_seed_sensitivity.csv.
"""

import os as _os, sys as _sys

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

SETS = {
    "SST only": ["SST"],
    "SST, V1": ["SST", "V1"],
    "SST, V2": ["SST", "V2"],
    "V1, V2": ["V1", "V2"],
    "SST, V1, V2": ["SST", "V1", "V2"],
}
SEEDS = range(100)
lab = load_labels()
res = {}  # (region, set) -> array over seeds of month-mean ARI
for reg in REGIONS:
    tabs = [month_table(reg, m, lab).dropna(subset=["cat_code"]) for m in MONTHS]
    for name, cols in SETS.items():
        res[(reg, name)] = np.array([np.mean([ari_of(t, cols, seed=s) for t in tabs]) for s in SEEDS])
rows = []
for reg in REGIONS:
    for name in SETS:
        a = res[(reg, name)]
        rows.append(
            dict(
                region=reg, features=name, seed0=a[0], mean=a.mean(), p05=np.percentile(a, 5), p95=np.percentile(a, 95)
            )
        )
    g = res[(reg, "SST, V1")] - res[(reg, "SST only")]
    rows.append(
        dict(
            region=reg,
            features="gain: SST,V1 minus SST",
            seed0=g[0],
            mean=g.mean(),
            p05=np.percentile(g, 5),
            p95=np.percentile(g, 95),
        )
    )
R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/M_ari_seed_sensitivity.csv", index=False)
print(R.round(3).to_string(index=False))
