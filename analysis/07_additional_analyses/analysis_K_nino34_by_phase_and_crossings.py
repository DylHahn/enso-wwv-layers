"""K. Two small descriptive numbers used in the text.
 (1) Nino 3.4 SST of the DJF months of El Nino, La Nina and Neutral seasons (why the 26 C boundary was chosen), from the pinned PSL file.
 (2) Longitudes where the fraction of columns with surface < 26 C crosses 0.5 (from J_surface_below26_by_longitude.csv).
Writes K_nino34_by_phase.csv and prints the crossings."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

s = load_sst("Nino3.4")
s["m"] = s.time.dt.month
s["y"] = s.time.dt.year
s["jf"] = np.where(s.m == 12, s.y + 1, s.y)
d = s[s.m.isin([12, 1, 2])].merge(load_labels()[["jf_year", "category"]], left_on="jf", right_on="jf_year")
t = d.groupby("category").SST.agg(["mean", "min", "max", "count"])
t.loc["all DJF months"] = [
    s[s.m.isin([12, 1, 2])].SST.mean(),
    s[s.m.isin([12, 1, 2])].SST.min(),
    s[s.m.isin([12, 1, 2])].SST.max(),
    int(s.m.isin([12, 1, 2]).sum()),
]
t.round(3).to_csv(f"{OUT}/K_nino34_by_phase.csv")
print(t.round(2).to_string())
J = pd.read_csv(f"{OUT}/J_surface_below26_by_longitude.csv")


def lon_cross(col, lev=0.5):
    x = J[col].values
    i = np.where((x[:-1] < lev) & (x[1:] >= lev))[0]
    return [round(float(J.lon[j] + (lev - x[j]) / (x[j + 1] - x[j]) * (J.lon[j + 1] - J.lon[j])), 1) for j in i]


for c in ("frac_LaNina", "frac_ElNino"):
    print(
        c,
        "crosses 0.5 (deg E) at",
        lon_cross(c),
        "; max",
        round(float(J[c].max()), 2),
        "at",
        float(J.lon[J[c].idxmax()]),
    )
