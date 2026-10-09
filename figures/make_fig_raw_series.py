"""Unadjusted monthly layer volume (solid, left axis) and Nino 3.4 SST (dotted, right axis), 1980-2023,
first layer (top) and second layer (bottom).  Shaded bars mark the strong El Nino (red) and La Nina (blue) years annotated in the main text.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import os, sys
import numpy as np, pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{ANALYSIS}/02_ari_vs_oni")
from run_circularity_check import load_sst, REGIONS

ts = pd.read_csv(f"{RESULTS}/01_volumes_composites/monthly_timeseries.csv", parse_dates=["time"])
df = ts.merge(load_sst(REGIONS["Nino3.4"]), on="time")
EL, LA = [1982, 1997, 2015], [1988, 1998, 1999, 2007, 2010]
fig, axs = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True)
for ax, L, name, col in (
    (axs[0], "V1", "First layer volume ($T\\geq26^\\circ$C)", "#d95f02"),
    (axs[1], "V2", "Second layer volume ($24^\\circ$C$\\leq T<26^\\circ$C)", "#1b9e77"),
):
    for y in EL:
        ax.axvspan(pd.Timestamp(y, 6, 1), pd.Timestamp(y + 1, 6, 1), color="#d62728", alpha=0.13, lw=0)
    for y in LA:
        ax.axvspan(pd.Timestamp(y, 6, 1), pd.Timestamp(y + 1, 6, 1), color="#1f77b4", alpha=0.13, lw=0)
    ax.plot(df.time, df[L] / 1e14, color=col, lw=1.4)
    ax.set_ylabel(name + r" ($10^{14}$ m$^3$)", fontsize=10)
    ax.grid(alpha=0.3)
    a2 = ax.twinx()
    a2.plot(df.time, df.SST, color="k", ls=":", lw=1.3)
    a2.set_ylabel("Niño 3.4 SST (°C)", fontsize=10)
axs[1].set_xlabel("Year")
fig.savefig(f"{HERE}/fig_raw_series.png", dpi=150, bbox_inches="tight")
print("saved")
