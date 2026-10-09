"""EXPLORATORY (not used for any number or figure in the paper).  Eastern / central Pacific typing of the El Nino seasons with the Ren and Jin
(2011) N_CT and N_WP indices built from Nino 3 and Nino 4 SST anomalies; N_CT = N3 - a*N4, N_WP = N4 - a*N3, a = 0.4 if N3*N4 > 0 else 0.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import numpy as np
import pandas as pd

LABELS_PATH = RESULTS + "/03_event_labels/oni_djf_labels.csv"
OUT_DIR = RESULTS + "/exploratory"

ALPHA = 0.4
# Classify purely by sign of N_CT - N_WP (no ambiguity margin) -- confirmed
# with the user after 2002/2009 initially fell inside a provisional margin;
# dropping the margin matches the literature (2002, 2004, 2009 -> CP) and
# the standard binary EP/CP convention.
AMBIGUOUS_MARGIN = 0.0

# years the user wants checked directly against the literature
LITERATURE_CHECK = {1997: "EP", 2015: "EP", 2002: "CP", 2004: "CP", 2009: "CP"}


def load_sst_anomaly(url):
    raw = pd.read_csv(url, sep=r"\s+", header=None, skiprows=1)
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
    df["anom"] = df["SST"] - clim
    return df


def djf_mean_anomaly(df):
    df = df.copy()
    df["year"] = df["time"].dt.year
    df["jf_year"] = np.where(df["cal_month"] == 12, df["year"] + 1, df["year"])
    djf = df[df["cal_month"].isin([12, 1, 2])]
    return djf.groupby("jf_year")["anom"].mean()


def main():
    n3 = load_sst_anomaly(INDEX_DIR + "/nina3.data")
    n4 = load_sst_anomaly(INDEX_DIR + "/nina4.data")
    n3_djf = djf_mean_anomaly(n3).rename("N3")
    n4_djf = djf_mean_anomaly(n4).rename("N4")

    labels = pd.read_csv(LABELS_PATH)
    df = labels.merge(n3_djf, left_on="jf_year", right_index=True, how="left")
    df = df.merge(n4_djf, left_on="jf_year", right_index=True, how="left")

    alpha = np.where(df["N3"] * df["N4"] > 0, ALPHA, 0.0)
    df["N_CT"] = df["N3"] - alpha * df["N4"]
    df["N_WP"] = df["N4"] - alpha * df["N3"]

    def classify(row):
        if row["category"] != "El Nino":
            return ""
        diff = row["N_CT"] - row["N_WP"]
        if abs(diff) < AMBIGUOUS_MARGIN:
            return "mixed/ambiguous"
        return "EP" if diff > 0 else "CP"

    df["ep_cp"] = df.apply(classify, axis=1)
    df.to_csv(f"{OUT_DIR}/oni_ep_cp_labels.csv", index=False)

    el_nino = df[df["category"] == "El Nino"][
        ["dec_year", "jf_year", "oni", "N3", "N4", "N_CT", "N_WP", "ep_cp"]
    ].reset_index(drop=True)
    print(el_nino.to_string(index=False))
    el_nino.to_csv(f"{OUT_DIR}/el_nino_ep_cp_table.csv", index=False)

    print("\n=== Literature cross-check ===")
    lines = []
    for dec_year, expected in LITERATURE_CHECK.items():
        row = el_nino[el_nino["dec_year"] == dec_year]
        if row.empty:
            line = f"Dec {dec_year}: NOT in El Nino list (check ONI category)"
        else:
            got = row.iloc[0]["ep_cp"]
            match = "OK" if got == expected else "MISMATCH"
            line = f"Dec {dec_year}: expected {expected}, got {got}  [{match}]"
        print(line)
        lines.append(line)
    with open(f"{OUT_DIR}/literature_check.txt", "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
