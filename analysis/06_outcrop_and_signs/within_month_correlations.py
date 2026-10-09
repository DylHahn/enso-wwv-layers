"""Pearson correlations within each calendar month (Dec, Jan, Feb) of Nino SST with V1, of SST with V2, and of V1 with V2, for the four Nino
regions.  Writes within_month_correlations.csv.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import sys

sys.path.insert(0, ANALYSIS + "/02_ari_vs_oni")
import numpy as np, pandas as pd
from run_circularity_check import load_sst, REGIONS

ts = pd.read_csv(RESULTS + "/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])[["time", "V1", "V2"]]
rows = []
for reg, url in REGIONS.items():
    d = ts.merge(load_sst(url), on="time")
    for m, mn in ((12, "Dec"), (1, "Jan"), (2, "Feb")):
        x = d[d.time.dt.month == m]
        rows.append(
            (
                reg,
                mn,
                len(x),
                np.corrcoef(x.SST, x.V1)[0, 1],
                np.corrcoef(x.SST, x.V2)[0, 1],
                np.corrcoef(x.V1, x.V2)[0, 1],
            )
        )
df = pd.DataFrame(rows, columns=["region", "month", "n", "r(SST,V1)", "r(SST,V2)", "r(V1,V2)"])
df.to_csv(RESULTS + "/06_outcrop_and_signs/within_month_correlations.csv", index=False)
print(df.round(2).to_string(index=False))
print(df.groupby("region")[["r(SST,V1)", "r(SST,V2)"]].mean().round(2))
