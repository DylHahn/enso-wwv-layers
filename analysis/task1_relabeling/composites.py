"""Task 1 (enso_revision_plan.md): DJF composites by ONI category, and the
direct test of the relabeling question -- when V1 rises and V2 falls, does
V_total (>=24C) stay roughly constant (reclassification) or move with V1
(real heat change)?
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TS_PATH = RESULTS + "/task1_relabeling/monthly_timeseries.csv"
LABELS_PATH = RESULTS + "/task3_labels/oni_djf_labels.csv"
OUT_DIR = RESULTS + "/task1_relabeling"

VARS = ["V1", "V2", "V_total24", "V20", "D20_west", "D20_east",
        "D24_west", "D24_east", "D26_west", "D26_east"]


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])
    labels = pd.read_csv(LABELS_PATH)

    ts["month"] = ts["time"].dt.month
    ts["year"] = ts["time"].dt.year
    djf = ts[ts["month"].isin([12, 1, 2])].copy()
    # map each Dec/Jan/Feb month to its DJF season's January/February year
    djf["jf_year"] = np.where(djf["month"] == 12, djf["year"] + 1, djf["year"])

    merged = djf.merge(labels[["jf_year", "category", "oni"]], on="jf_year", how="inner")

    # composite mean +/- SEM per category
    comp = merged.groupby("category")[VARS].agg(["mean", "std", "count"])
    comp.to_csv(f"{OUT_DIR}/composites_by_category.csv")
    print(comp)

    # --- the relabeling question ---
    cat_means = merged.groupby("category")[["V1", "V2", "V_total24", "V20"]].mean()
    el_nino = cat_means.loc["El Nino"]
    la_nina = cat_means.loc["La Nina"]
    neutral = cat_means.loc["Neutral"]

    v1_swing = el_nino["V1"] - la_nina["V1"]
    v2_swing = el_nino["V2"] - la_nina["V2"]
    vtotal_swing = el_nino["V_total24"] - la_nina["V_total24"]
    v20_swing = el_nino["V20"] - la_nina["V20"]

    relative_vtotal_swing = abs(vtotal_swing) / abs(v1_swing)  # how much of V1's swing survives in V_total
    relative_v20_swing = abs(v20_swing) / abs(v1_swing)

    with open(f"{OUT_DIR}/relabeling_question.txt", "w") as f:
        msg = (
            f"El Nino - La Nina composite swings (DJF months, 1980-2023):\n"
            f"  V1 (>=26C):        {v1_swing:+.3e} m^3\n"
            f"  V2 (24-26C):       {v2_swing:+.3e} m^3\n"
            f"  V_total (>=24C):   {vtotal_swing:+.3e} m^3  "
            f"({relative_vtotal_swing*100:.1f}% of |V1 swing| survives)\n"
            f"  V20 (conventional WWV-style, >=20C): {v20_swing:+.3e} m^3  "
            f"({relative_v20_swing*100:.1f}% of |V1 swing| survives)\n\n"
            f"Category means:\n{cat_means.to_string()}\n"
        )
        f.write(msg)
        print("\n" + msg)

    # plot: composite bar chart with error bars, one panel per variable
    fig, axes = plt.subplots(2, 5, figsize=(22, 9))
    cats = ["La Nina", "Neutral", "El Nino"]
    colors = {"La Nina": "tab:blue", "Neutral": "tab:gray", "El Nino": "tab:red"}
    for ax, var in zip(axes.flat, VARS):
        means = [merged.loc[merged["category"] == c, var].mean() for c in cats]
        sems = [merged.loc[merged["category"] == c, var].std() / np.sqrt((merged["category"] == c).sum())
                for c in cats]
        ax.bar(cats, means, yerr=sems, color=[colors[c] for c in cats], capsize=5)
        ax.set_title(var, fontsize=11)
        ax.tick_params(axis="x", rotation=20)
    fig.suptitle("DJF composites by ONI category (mean ± SEM), 1980-2023", fontsize=14)
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/composites_by_category.png", dpi=150, bbox_inches="tight")
    print(f"\nSaved figure to {OUT_DIR}/composites_by_category.png")


if __name__ == "__main__":
    main()
