"""I. Which DJF seasons are in each half of the period split, and how they relate to the season counts used elsewhere.
Seasons are labelled by the year of their January (jf_year).  The volume record runs Jan 1980 - Dec 2023, so 1979/80 (jf_year 1980) has only Jan and Feb
and 2023/24 (jf_year 2024) has only Dec; the 43 complete DJF seasons are jf_year 1981-2023.  Writes I_period_seasons.csv and I_period_counts.csv.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

lab = load_labels()
ts = load_volumes()
ts["m"] = ts.time.dt.month
ts["y"] = ts.time.dt.year
ts["jf_year"] = np.where(ts.m == 12, ts.y + 1, ts.y)
d = ts[ts.m.isin([12, 1, 2])]
months = d.groupby("jf_year").m.apply(
    lambda s: "+".join({12: "Dec", 1: "Jan", 2: "Feb"}[x] for x in sorted(s, key=lambda x: (x != 12, x)))
)
S = lab[["jf_year", "category", "oni"]].copy()
S["months_in_record"] = S.jf_year.map(months)
S["complete"] = S.months_in_record == "Dec+Jan+Feb"
S["half"] = np.where(S.jf_year <= 1999, "1980-1999", "2000-2023(+Dec 2023)")
S["winter"] = S.jf_year.astype(int).astype(str).radd("").map(lambda x: f"{int(x)-1}/{x[-2:]}")
S.to_csv(f"{OUT}/I_period_seasons.csv", index=False)
rows = []
for half, g in list(S.groupby("half")) + [("all", S)]:
    for cat in ("El Nino", "La Nina", "Neutral"):
        c = g[g.category == cat]
        rows.append(
            dict(
                half=half,
                category=cat,
                labelled=len(c),
                complete_DJF=int(c.complete.sum()),
                December_table=int(c.months_in_record.str.contains("Dec").sum()),
                January_table=int(c.months_in_record.str.contains("Jan").sum()),
                seasons=" ".join(str(int(x)) for x in c.jf_year),
            )
        )
C = pd.DataFrame(rows)
C.to_csv(f"{OUT}/I_period_counts.csv", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 120)
print(C.to_string(index=False))
print("incomplete seasons:", S[~S.complete][["jf_year", "category", "months_in_record"]].to_dict("records"))
