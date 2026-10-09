"""ONI-based DJF season labels from the NOAA CPC ONI file: El Nino (ONI >= +0.5), La Nina (<= -0.5), Neutral, plus a strength class.
The YR column of a 'DJF' row is the year of the January (DJF 1998 = Dec 1997 + Jan + Feb 1998).  Writes oni_djf_labels.csv.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import pandas as pd

OUT_PATH = RESULTS + "/03_event_labels/oni_djf_labels.csv"


def strength_class(oni):
    a = abs(oni)
    if a >= 2.0:
        return "very strong"
    if a >= 1.5:
        return "strong"
    if a >= 1.0:
        return "moderate"
    if a >= 0.5:
        return "weak"
    return "none"


def main():
    df = pd.read_csv(INDEX_DIR + "/oni.ascii.txt", sep=r"\s+")
    djf = df[df["SEAS"] == "DJF"].copy()
    djf = djf.rename(columns={"YR": "jf_year", "ANOM": "oni"})
    djf["dec_year"] = djf["jf_year"] - 1
    djf = djf[(djf["jf_year"] >= 1980) & (djf["jf_year"] <= 2024)]  # covers the 1980-2023 record

    djf["category"] = djf["oni"].apply(lambda v: "El Nino" if v >= 0.5 else ("La Nina" if v <= -0.5 else "Neutral"))
    djf["strength"] = djf["oni"].apply(strength_class)

    out = djf[["dec_year", "jf_year", "oni", "category", "strength"]].reset_index(drop=True)
    out.to_csv(OUT_PATH, index=False)
    print(out.to_string(index=False))
    print(f"\nSaved {len(out)} DJF seasons to {OUT_PATH}")

    # sanity check against the paper's existing 7 hand-picked validation years
    hand_picked_el_nino = {1982, 1997, 2015}
    hand_picked_la_nina = {1988, 1998, 1999, 2007, 2010}
    oni_el_nino = set(out.loc[out["category"] == "El Nino", "dec_year"])
    oni_la_nina = set(out.loc[out["category"] == "La Nina", "dec_year"])
    print(
        "\nHand-picked El Nino Decembers also ONI El Nino?",
        hand_picked_el_nino.issubset(oni_el_nino),
        hand_picked_el_nino - oni_el_nino,
    )
    print(
        "Hand-picked La Nina Decembers also ONI La Nina?",
        hand_picked_la_nina.issubset(oni_la_nina),
        hand_picked_la_nina - oni_la_nina,
    )


if __name__ == "__main__":
    main()
