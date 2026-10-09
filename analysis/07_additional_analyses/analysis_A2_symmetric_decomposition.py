"""A2. Symmetric version of the area/thickness decomposition in analysis_A_decomposition.py.
A uses La Nina as the reference state:   dV = dA*h_L + A_L*dh + dA*dh.
Using El Nino as the reference instead:  dV = dA*h_E + A_E*dh - dA*dh.
The symmetric split is the average of the two (equivalently the cross term dA*dh is shared equally between the area and thickness terms):
   area term = dA * (h_L + h_E)/2,   thickness term = dh * (A_L + A_E)/2,   no cross term.
Same data, same convention for zero-area phases, same bootstrap draws (seed 2026, 2000 resamples of seasons within phase) as A,
so the La Nina-based and symmetric columns are directly comparable. Writes A2_symmetric_decomposition.csv (1e14 m3)."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS, INDEX_DIR
import sys

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *

Q = pd.read_csv(f"{OUT}/monthly_band_quantities.csv", parse_dates=["time"])
lab = load_labels()
Q["month"] = Q.time.dt.month
Q["year"] = Q.time.dt.year
D = Q[Q.month.isin([12, 1, 2])].copy()
D["jf_year"] = np.where(D.month == 12, D.year + 1, D.year)
D = D.merge(lab[["jf_year", "category"]], on="jf_year", how="inner")
BANDS = ["west", "central", "east"]
for q in ("V2out", "V2sub", "Aout", "Asub"):
    D[f"{q}_basin"] = sum(D[f"{q}_{b}"] for b in BANDS)
U = 1e14


def terms(rows, band, part):
    vcol, acol = f"V2{part}_{band}", f"A{part}_{band}"
    E, L = rows[rows.category == "El Nino"], rows[rows.category == "La Nina"]
    VE, VL, AE, AL = E[vcol].mean(), L[vcol].mean(), E[acol].mean(), L[acol].mean()
    hE = VE / AE if AE > 0 else None
    hL = VL / AL if AL > 0 else None
    if hE is None:
        hE = hL if hL is not None else 0.0
    if hL is None:
        hL = hE
    dA, dh = AE - AL, hE - hL
    return dict(
        dV=(VE - VL) / U,
        La_area=dA * hL / U,
        La_thickness=AL * dh / U,
        La_cross=dA * dh / U,
        El_area=dA * hE / U,
        El_thickness=AE * dh / U,
        El_cross=-dA * dh / U,
        sym_area=dA * (hL + hE) / 2 / U,
        sym_thickness=dh * (AL + AE) / 2 / U,
    )


def total(rows, band):
    a, b = terms(rows, band, "out"), terms(rows, band, "sub")
    return {k: a[k] + b[k] for k in a}


seasons = {p: sorted(D[D.category == p].jf_year.unique()) for p in ("El Nino", "La Nina")}
rng = np.random.default_rng(2026)
B = 2000
by_season = {s: g for s, g in D.groupby("jf_year")}


def resample():
    parts = []
    for p in ("El Nino", "La Nina"):
        pick = rng.choice(seasons[p], size=len(seasons[p]), replace=True)
        parts.append(pd.concat([by_season[s] for s in pick]))
    return pd.concat(parts)


boots = [resample() for _ in range(B)]
rows = []
for band in BANDS + ["basin"]:
    for part, pname in (
        ("out", "outcropping (surface < 26 C)"),
        ("sub", "below a warm surface (>= 26 C)"),
        ("tot", "total V2 (sum of both parts)"),
    ):
        f = (lambda r: terms(r, band, part)) if part != "tot" else (lambda r: total(r, band))
        est = f(D)
        bs = pd.DataFrame([f(r) for r in boots])
        for k in est:
            lo, hi = np.percentile(bs[k], [2.5, 97.5])
            rows.append(
                dict(
                    band=band,
                    part=pname,
                    quantity=k,
                    estimate=est[k],
                    ci_lo=lo,
                    ci_hi=hi,
                    share_of_dV=(est[k] / est["dV"] if abs(est["dV"]) > 1e-12 else np.nan),
                )
            )
R_ = pd.DataFrame(rows)
R_.to_csv(f"{OUT}/A2_symmetric_decomposition.csv", index=False)
chk = R_[R_.quantity.isin(["La_area", "La_thickness", "La_cross"])].pivot_table(
    index=["band", "part"], columns="quantity", values="estimate"
)[["La_area", "La_thickness", "La_cross"]]
old = pd.read_csv(f"{OUT}/A_decomposition.csv")
old = old[old.quantity.isin(["area_term", "thickness_term", "cross_term"])].pivot_table(
    index=["band", "part"], columns="quantity", values="estimate"
)
print(
    "max |La-based here - analysis A| =",
    float(np.abs(chk.values - old[["area_term", "thickness_term", "cross_term"]].reindex(chk.index).values).max()),
)
for band in BANDS + ["basin"]:
    print("---", band)
    s = R_[
        (R_.band == band)
        & R_.quantity.isin(
            [
                "dV",
                "La_area",
                "La_thickness",
                "La_cross",
                "El_area",
                "El_thickness",
                "El_cross",
                "sym_area",
                "sym_thickness",
            ]
        )
    ].copy()
    s["txt"] = s.apply(
        lambda r: f"{r.estimate:+.2f} [{r.ci_lo:+.2f},{r.ci_hi:+.2f}] ({100*r.share_of_dV:.0f}%)", axis=1
    )
    print(
        s.pivot(index="part", columns="quantity", values="txt")[
            [
                "dV",
                "La_area",
                "La_thickness",
                "La_cross",
                "El_area",
                "El_thickness",
                "El_cross",
                "sym_area",
                "sym_thickness",
            ]
        ].to_string()
    )
