"""Task 3 item 3-4 (requested after EP/CP labels were built): repeat the
Task 1b longitude-band V1/V2 composites separately for EP and CP El Ninos.
Includes a sensitivity check excluding 2002 and 2009 (the two events that
were borderline under Ren & Jin but classified CP by sign).
"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import numpy as np
import pandas as pd

TS_BAND_PATH = RESULTS + "/task1_relabeling/monthly_timeseries_by_band.csv"
EP_CP_PATH = RESULTS + "/task3_labels/oni_ep_cp_labels.csv"
OUT_DIR = RESULTS + "/task3_labels"

BANDS = ["west", "central", "east"]
BORDERLINE_DEC_YEARS = [2002, 2009]


def main():
    ts = pd.read_csv(TS_BAND_PATH, parse_dates=["time"])
    labels = pd.read_csv(EP_CP_PATH)

    ts["month"] = ts["time"].dt.month
    ts["year"] = ts["time"].dt.year
    djf = ts[ts["month"].isin([12, 1, 2])].copy()
    djf["jf_year"] = np.where(djf["month"] == 12, djf["year"] + 1, djf["year"])

    # per-season mean (across that season's own Dec/Jan/Feb) for each band var
    band_vars = [f"{v}_{b}" for b in BANDS for v in ("V1", "V2")]
    season_mean = djf.groupby("jf_year")[band_vars].mean().reset_index()

    merged = season_mean.merge(labels[["jf_year", "dec_year", "category", "ep_cp"]],
                                on="jf_year", how="left")

    def composite(df_subset, label):
        row = {"group": label, "n_events": len(df_subset)}
        for v in band_vars:
            row[v] = df_subset[v].mean()
        return row

    la_nina = merged[merged["category"] == "La Nina"]
    el_nino_all = merged[merged["category"] == "El Nino"]
    ep = merged[merged["ep_cp"] == "EP"]
    cp = merged[merged["ep_cp"] == "CP"]
    cp_excl = cp[~cp["dec_year"].isin(BORDERLINE_DEC_YEARS)]

    rows = [
        composite(la_nina, "La Nina (baseline)"),
        composite(el_nino_all, "El Nino (all)"),
        composite(ep, "El Nino - EP"),
        composite(cp, "El Nino - CP (sign-only, incl. 2002/2009)"),
        composite(cp_excl, "El Nino - CP (2002/2009 excluded, sensitivity)"),
    ]
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT_DIR}/ep_cp_band_composites.csv", index=False)
    print(out.to_string(index=False))

    # swings relative to La Nina baseline, for V2 in each band (the quantity of interest)
    base = out[out["group"] == "La Nina (baseline)"].iloc[0]
    print("\n=== V2 swing relative to La Nina baseline, by band ===")
    lines = []
    for _, row in out.iterrows():
        if row["group"] == "La Nina (baseline)":
            continue
        parts = [f"{row['group']:48s} (n={row['n_events']:.0f}):"]
        for b in BANDS:
            swing = row[f"V2_{b}"] - base[f"V2_{b}"]
            parts.append(f" {b}={swing:+.3e}")
        line = "".join(parts)
        print(line)
        lines.append(line)

    which_list = merged[["jf_year", "dec_year", "category", "ep_cp"]][
        merged["category"] == "El Nino"
    ].sort_values("dec_year")
    print("\nEl Nino years by group:")
    print(which_list.to_string(index=False))

    with open(f"{OUT_DIR}/ep_cp_band_summary.txt", "w") as f:
        f.write("V2 swing relative to La Nina baseline, by band:\n")
        f.write("\n".join(lines) + "\n\n")
        f.write("El Nino years by group:\n")
        f.write(which_list.to_string(index=False) + "\n")


if __name__ == "__main__":
    main()
