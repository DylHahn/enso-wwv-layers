"""Task 4 (enso_revision_plan.md): composite (Nino3.4, V1) and (Nino3.4, V2)
phase diagrams, comparable to the Clarke & Zhang (2019) clockwise loop.
Composites built as a generic ENSO-year cycle: months -12 to +11 relative to
January of each event's DJF peak season, averaged across all El Nino events
and, separately, all La Nina events (using the ONI-based labels).
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TS_PATH = RESULTS + "/task1_relabeling/monthly_timeseries.csv"
LABELS_PATH = RESULTS + "/task3_labels/oni_djf_labels.csv"
OUT_DIR = RESULTS + "/task4_leadlag"


def load_nino34_anom():
    raw = pd.read_csv(INDEX_DIR + "/nina34.data", sep=r"\s+",
                       header=None, skiprows=1)
    times, vals = [], []
    for i in range(len(raw)):
        try:
            year = int(raw.loc[i, 0])
        except ValueError:
            continue
        if year < 1980 or year > 2023:
            continue
        for month in range(1, 13):
            try:
                val = float(raw.loc[i, month])
            except (TypeError, ValueError):
                continue
            if val < -90:
                continue
            times.append(pd.Timestamp(year, month, 1))
            vals.append(val)
    df = pd.DataFrame({"time": times, "SST": vals})
    df["cal_month"] = df["time"].dt.month
    clim = df.groupby("cal_month")["SST"].transform("mean")
    df["nino34_anom"] = df["SST"] - clim
    return df[["time", "nino34_anom"]]


def anomaly(df, col):
    cal_month = df["time"].dt.month
    clim = df.groupby(cal_month)[col].transform("mean")
    return df[col] - clim


def build_composite(df, peak_jan_years, offsets):
    """df indexed by a continuous monthly 'time'. For each event's peak
    January (month 0), gather month offsets (e.g. -12..11) and average
    across events."""
    df = df.set_index("time")
    stacks = {off: [] for off in offsets}
    for jan_year in peak_jan_years:
        jan0 = pd.Timestamp(jan_year, 1, 1)
        for off in offsets:
            t = jan0 + pd.DateOffset(months=off)
            if t in df.index:
                stacks[off].append(df.loc[t])
    composite = pd.DataFrame({off: pd.concat(stacks[off], axis=1).mean(axis=1)
                               for off in offsets if stacks[off]}).T
    composite.index.name = "month_offset"
    return composite


def main():
    ts = pd.read_csv(TS_PATH, parse_dates=["time"])
    nino34 = load_nino34_anom()
    df = ts.merge(nino34, on="time").sort_values("time").reset_index(drop=True)
    for col in ["V1", "V2"]:
        df[f"{col}_anom"] = anomaly(df, col)

    labels = pd.read_csv(LABELS_PATH)
    el_nino_years = labels.loc[labels["category"] == "El Nino", "jf_year"].tolist()
    la_nina_years = labels.loc[labels["category"] == "La Nina", "jf_year"].tolist()

    offsets = list(range(-12, 12))
    cols = ["nino34_anom", "V1_anom", "V2_anom"]
    comp_el_nino = build_composite(df[["time"] + cols], el_nino_years, offsets)
    comp_la_nina = build_composite(df[["time"] + cols], la_nina_years, offsets)
    comp_el_nino.to_csv(f"{OUT_DIR}/composite_cycle_el_nino.csv")
    comp_la_nina.to_csv(f"{OUT_DIR}/composite_cycle_la_nina.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14, 6.5))
    for ax, vcol, title in zip(axes, ["V1_anom", "V2_anom"],
                                ["(Nino 3.4, V1) phase diagram", "(Nino 3.4, V2) phase diagram"]):
        for comp, color, label in [(comp_el_nino, "tab:red", "El Nino composite"),
                                     (comp_la_nina, "tab:blue", "La Nina composite")]:
            x = comp["nino34_anom"].values
            y = comp[vcol].values
            ax.plot(x, y, color=color, linewidth=1.5, label=label, zorder=2)
            # arrows to show chronological direction
            for i in range(0, len(x) - 1, 3):
                ax.annotate("", xy=(x[i + 1], y[i + 1]), xytext=(x[i], y[i]),
                            arrowprops=dict(arrowstyle="->", color=color, lw=1.2), zorder=3)
            # mark month_offset=0 (peak January)
            zero_idx = list(comp.index).index(0)
            ax.scatter([x[zero_idx]], [y[zero_idx]], color=color, s=80, zorder=4,
                       edgecolors="black", marker="o")
        ax.axhline(0, color="gray", linewidth=0.8)
        ax.axvline(0, color="gray", linewidth=0.8)
        ax.set_xlabel("Nino 3.4 anomaly (°C)")
        ax.set_ylabel(f"{vcol.replace('_anom', '')} anomaly (m³)")
        ax.set_title(title)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=9)

    fig.suptitle("Composite ENSO-cycle phase diagram (months -12 to +11 relative to peak January)\n"
                 "filled circle = peak January (month 0); arrows show chronological direction",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/phase_diagram.png", dpi=150, bbox_inches="tight")
    print(f"Saved phase diagram to {OUT_DIR}/phase_diagram.png")


if __name__ == "__main__":
    main()
