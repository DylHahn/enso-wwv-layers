"""L. Sensitivity of the central-Pacific mechanism numbers to the season set.
Primary composites average all DJF months of the 45 ONI-labelled seasons (16 El Nino, 16 La Nina), which include two incomplete El Nino
seasons (1979/80 = Jan-Feb only, 2023/24 = Dec only).  Here the same quantities are recomputed from complete seasons only
(jf_year 1981-2023: 14 El Nino, 16 La Nina) and compared.  Isotherm statistics for complete seasons are the point estimates of
06_outcrop_and_signs/bootstrap_and_thresholds.py (bootstrap_mechanism.csv).  Writes L_complete_vs_all_seasons.csv.
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS
import numpy as np
import pandas as pd

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import OUT, load_labels

BANDS = ["west", "central", "east"]
lab = load_labels()
Q = pd.read_csv(f"{OUT}/monthly_band_quantities.csv", parse_dates=["time"])
Q["month"], Q["year"] = Q.time.dt.month, Q.time.dt.year
D = Q[Q.month.isin([12, 1, 2])].copy()
D["jf_year"] = np.where(D.month == 12, D.year + 1, D.year)
D = D.merge(lab[["jf_year", "category"]], on="jf_year", how="inner")
for q in ("V1", "V2", "V2out", "V2sub", "Aout", "Asub", "Aocean", "Nout", "Nocean"):
    D[f"{q}_basin"] = sum(D[f"{q}_{b}"] for b in BANDS)
sets = {"all45": D, "complete43": D[(D.jf_year >= 1981) & (D.jf_year <= 2023)]}


def terms(rows, band, part):
    E, L = rows[rows.category == "El Nino"], rows[rows.category == "La Nina"]
    v, a = f"V2{part}_{band}", f"A{part}_{band}"
    VE, VL, AE, AL = E[v].mean(), L[v].mean(), E[a].mean(), L[a].mean()
    hE, hL = (VE / AE if AE > 0 else None), (VL / AL if AL > 0 else None)
    hE = hL if hE is None else hE
    hL = hE if hL is None else hL
    dA, dh = AE - AL, hE - hL
    return np.array([VE - VL, dA * hL, AL * dh, dA * dh]) / 1e14


rows = []
for name, S in sets.items():
    n_el, n_la = S[S.category == "El Nino"].jf_year.nunique(), S[S.category == "La Nina"].jf_year.nunique()
    for b in BANDS + ["basin"]:
        E_, L_ = S[S.category == "El Nino"], S[S.category == "La Nina"]
        rows.append((name, f"{b} V1 swing", (E_[f"V1_{b}"].mean() - L_[f"V1_{b}"].mean()) / 1e14, n_el, n_la))
        rows.append((name, f"{b} V2 swing", (E_[f"V2_{b}"].mean() - L_[f"V2_{b}"].mean()) / 1e14, n_el, n_la))
        tot = terms(S, b, "out") + terms(S, b, "sub")
        for k, lbl in enumerate(["V2 total", "area term", "thickness term", "cross term"]):
            rows.append((name, f"{b} decomposition {lbl}", tot[k], n_el, n_la))
        if b == "basin":
            for part in ("out", "sub"):
                t = terms(S, b, part)
                rows.append((name, f"basin V2 {part} swing", t[0], n_el, n_la))
        else:
            for ph, G in (("La Nina", L_), ("El Nino", E_)):
                rows.append(
                    (name, f"{b} surface<26C fraction, {ph}", G[f"Nout_{b}"].sum() / G[f"Nocean_{b}"].sum(), n_el, n_la)
                )
# isotherm quantities: all 45 seasons from the per-longitude composites, complete seasons from the bootstrap point estimates
iso = pd.read_csv(f"{RESULTS}/01_volumes_composites/lon_depth_isotherms.csv")
edges = {"west": (150, 200), "central": (200, 240), "east": (240, 280)}
for b, (lo, hi) in edges.items():
    m = (iso.lon >= lo) & (iso.lon < hi)
    g = iso[m]
    d24, d26 = (g.D24_el_nino - g.D24_la_nina).mean(), (g.D26_el_nino - g.D26_la_nina).mean()
    tl, te = (g.D24_la_nina - g.D26_la_nina).mean(), (g.D24_el_nino - g.D26_el_nino).mean()
    for k, v in (
        ("D24 swing", d24),
        ("D26 swing", d26),
        ("thickness La Nina", tl),
        ("thickness El Nino", te),
        ("thickness change", te - tl),
    ):
        rows.append(("all45", f"{b} {k}", v, 16, 16))
bm = pd.read_csv(f"{RESULTS}/06_outcrop_and_signs/bootstrap_mechanism.csv")
nm = {
    "D24_swing": "D24 swing",
    "D26_swing": "D26 swing",
    "thick_la": "thickness La Nina",
    "thick_el": "thickness El Nino",
    "thick_change": "thickness change",
}
for _, r in bm.iterrows():
    if r["stat"] in nm and r["band"].lower() in edges:
        rows.append(("complete43", f"{r['band'].lower()} {nm[r['stat']]}", r["estimate"], 14, 16))
R = pd.DataFrame(rows, columns=["season_set", "quantity", "value", "n_el_nino", "n_la_nina"])
W = R.pivot_table(index="quantity", columns="season_set", values="value", sort=False).reset_index()
W["difference"] = W["complete43"] - W["all45"]
W.to_csv(f"{OUT}/L_complete_vs_all_seasons.csv", index=False)
print(W.round(3).to_string(index=False))
