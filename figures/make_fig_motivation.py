"""Motivation figures for the JGR: Oceans manuscript.
 fig_composites.png : DJF composites of V1, V2 and V_total (>=24C) by ONI category (season means, +/-1 SEM)
 fig_anomalies.png  : monthly anomalies (own 1980-2023 monthly climatology) of Nino 3.4 SST, V1, V2
Run with the `enso` conda env.
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
SC = float(os.environ.get("FIGSCALE", "1")); SUF = os.environ.get("FIGSUF", "")
HERE = os.path.dirname(os.path.abspath(__file__)); R = RESULTS + ""
sys.path.insert(0, f"{ANALYSIS}/task2_circularity")
from run_circularity_check import load_sst, REGIONS
ts = pd.read_csv(f"{R}/task1_relabeling/monthly_timeseries.csv", parse_dates=["time"])
lab = pd.read_csv(f"{R}/task3_labels/oni_djf_labels.csv"); cat = dict(zip(lab.jf_year, lab.category))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 16, "axes.titlesize": 19, "axes.labelsize": 17,
                     "xtick.labelsize": 16, "ytick.labelsize": 16})
RED, BLUE, GRAY = "#d62728", "#1f77b4", "#7f7f7f"

# ---------- composites ----------
jf = np.where(ts.time.dt.month == 12, ts.time.dt.year + 1, ts.time.dt.year); djf = ts.time.dt.month.isin([12, 1, 2]).values
ts["Vt"] = ts.V1 + ts.V2
seas = {}
for y in sorted(set(jf[djf])):
    idx = np.where(djf & (jf == y))[0]
    if len(idx) == 3 and y in cat: seas.setdefault(cat[y], []).append(ts.loc[idx, ["V1", "V2", "Vt"]].mean().values)
order = [("La Nina", "La Niña", BLUE), ("Neutral", "Neutral", GRAY), ("El Nino", "El Niño", RED)]
n = {k: len(v) for k, v in seas.items()}; print("complete DJF seasons:", n)
fig, axs = plt.subplots(1, 3, figsize=(16 * SC, 5.6 * SC), gridspec_kw={"wspace": 0.38})
titles = ["(a) First Layer $V_1$ ($T\\geq26^\\circ$C)", "(b) Second Layer $V_2$ ($24^\\circ$C$\\leq T<26^\\circ$C)", "(c) Combined Volume ($T\\geq24^\\circ$C)"]
for j, ax in enumerate(axs):
    means, sems = [], []
    for key, _, _ in order:
        a = np.array(seas[key])[:, j] / 1e14; means.append(a.mean()); sems.append(a.std(ddof=1) / np.sqrt(len(a)))
    ax.bar(range(3), means, yerr=sems, color=[c for _, _, c in order], capsize=7, edgecolor="k", lw=1.2, error_kw={"lw": 2}, alpha=0.85, zorder=2)
    for q, (key, _, _) in enumerate(order):                      # individual DJF seasons (deterministic horizontal spread)
        a = np.array(seas[key])[:, j] / 1e14; xs = q + np.random.default_rng(7 + q).uniform(-0.2, 0.2, len(a))   # random horizontal jitter (not time order)
        ax.scatter(xs, a, s=34, color="white", edgecolor="k", lw=1.0, zorder=4)
    ax.set_xticks(range(3)); ax.set_xticklabels([f"{l}\n(n={n[k]})" for k, l, _ in order], fontsize=14)
    ax.set_title(titles[j], fontsize=16); ax.grid(axis="y", alpha=0.3); ax.set_axisbelow(True)
    sw = means[2] - means[0]
    ax.text(0.5, 0.97, ("El Niño − La Niña: %+.1f" % sw).replace("-", "−"), transform=ax.transAxes, ha="center", va="top", fontsize=15,
            bbox=dict(boxstyle="round", fc="white", ec="k"))
    ax.set_ylim(0, max(np.array(seas[k])[:, j].max() / 1e14 for k in seas) * 1.22)
axs[0].set_ylabel(r"DJF volume ($10^{14}$ m$^3$)")
fig.savefig(f"{HERE}/fig_composites{SUF}.png", dpi=170, bbox_inches="tight"); plt.close(fig)

# ---------- anomalies (S9 style: volume solid, Nino 3.4 dotted; seasonal cycle removed) ----------
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.dates as mdates
sst = load_sst(REGIONS["Nino3.4"]); d = ts.merge(sst, on="time")
for c in ("V1", "V2", "SST"):
    d[c + "a"] = d[c] - d.groupby(d.time.dt.month)[c].transform("mean")
r1 = np.corrcoef(d.SSTa, d.V1a)[0, 1]; r2 = np.corrcoef(d.SSTa, d.V2a)[0, 1]; print("anomaly r: V1 %.2f V2 %.2f" % (r1, r2))
el, la = (1982, 1997, 2015), (1988, 1998, 1999, 2007, 2010)
fig, axs = plt.subplots(2, 1, figsize=(17 * SC, 11.5 * SC), sharex=True, gridspec_kw={"hspace": 0.22})
for ax, col, ttl, lim, r in ((axs[0], "V1a", "(a) First Layer ($T\\geq26^\\circ$C)", 6, r1), (axs[1], "V2a", "(b) Second Layer ($24^\\circ$C$\\leq T<26^\\circ$C)", 3.2, r2)):
    for y in el: ax.axvspan(pd.Timestamp(y, 1, 1), pd.Timestamp(y, 12, 31), color=RED, alpha=0.2, lw=0)
    for y in la: ax.axvspan(pd.Timestamp(y, 1, 1), pd.Timestamp(y, 12, 31), color=BLUE, alpha=0.2, lw=0)
    ax.plot(d.time, d[col] / 1e14, "k", lw=2.4); ax.axhline(0, color="k", lw=0.8, alpha=0.6)
    ax.set_ylim(-lim, lim); ax.set_ylabel(r"Volume anomaly ($10^{14}$ m$^3$)"); ax.grid(alpha=0.3)
    ax.set_title(ttl + f"   (correlation with Niño 3.4: {r:+.2f})".replace("-", "−"), fontsize=18)
    tw = ax.twinx(); tw.plot(d.time, d.SSTa, "k", lw=2.4, ls=":"); tw.set_ylim(-2.5, 2.5); tw.set_ylabel("Niño 3.4 SST anomaly (°C)")
ax = axs[1]; ax.set_xlim(pd.Timestamp(1980, 1, 1), pd.Timestamp(2023, 12, 31))
ax.xaxis.set_major_locator(mdates.YearLocator(2)); ax.xaxis.set_minor_locator(mdates.YearLocator(1)); ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
plt.setp(ax.get_xticklabels(), rotation=45, ha="right"); ax.tick_params(axis="x", which="minor", length=4)
handles = [Line2D([], [], color="k", lw=2.4, label="Volume anomaly (left axis)"), Line2D([], [], color="k", lw=2.4, ls=":", label="Niño 3.4 SST anomaly (right axis)"),
           Patch(facecolor=RED, alpha=0.3, label="Strong El Niño year"), Patch(facecolor=BLUE, alpha=0.3, label="Strong La Niña year")]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=True, fontsize=15, bbox_to_anchor=(0.5, 0.02))
fig.savefig(f"{HERE}/fig_anomalies{SUF}.png", dpi=150, bbox_inches="tight")
print("saved")
