"""A. Area vs thickness decomposition of the El Nino - La Nina change in V2, split into
   (i) outcropping part  (columns with top-level T < 26 C) and (ii) part below a warm surface (top-level T >= 26 C).
For a part with area A (m^2) and mean thickness h = V/A (m):   V = A*h and, with La Nina as the reference state,
   dV = dA*h_L  +  A_L*dh  +  dA*dh          (area term, thickness term, cross term).
Composites use ALL DJF months of ONI-labelled seasons (as in Table 5); uncertainty = bootstrap over seasons within
phase (2000 resamples, 2.5/97.5 percentiles).  Convention: where a phase has zero area, its thickness is set equal to the other phase's (so the whole change is attributed to the area term).
Bands: west 150E-160W, central 160W-120W, east 120W-80W; 'basin' = sum of the three bands."""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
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
for q in ("V2out", "V2sub", "Aout", "Asub", "Aocean", "Nout", "Nocean", "V1", "V2"):
    D[f"{q}_basin"] = sum(D[f"{q}_{b}"] for b in BANDS)
UNITS = {"V": 1e14, "A": 1e12}  # report volumes in 1e14 m3 and areas in 1e12 m2


def comp(rows, phase):
    return rows[rows.category == phase]


def terms(rows, band, part):
    vcol, acol = f"V2{part}_{band}", f"A{part}_{band}"
    E, L = comp(rows, "El Nino"), comp(rows, "La Nina")
    VE, VL, AE, AL = E[vcol].mean(), L[vcol].mean(), E[acol].mean(), L[acol].mean()
    hE = VE / AE if AE > 0 else None
    hL = VL / AL if AL > 0 else None
    if hE is None:
        hE = hL if hL is not None else 0.0
    if hL is None:
        hL = hE
    dA, dh = AE - AL, hE - hL
    return dict(
        dV=(VE - VL) / UNITS["V"],
        area_term=dA * hL / UNITS["V"],
        thickness_term=AL * dh / UNITS["V"],
        cross_term=dA * dh / UNITS["V"],
        A_L=AL / UNITS["A"],
        A_E=AE / UNITS["A"],
        h_L=hL,
        h_E=hE,
        V_L=VL / UNITS["V"],
        V_E=VE / UNITS["V"],
    )


seasons = {p: sorted(D[D.category == p].jf_year.unique()) for p in ("El Nino", "La Nina")}
print("seasons:", {p: len(s) for p, s in seasons.items()})
rng = np.random.default_rng(2026)
B = 2000
by_season = {s: g for s, g in D.groupby("jf_year")}


def resample():
    parts = []
    for p in ("El Nino", "La Nina"):
        pick = rng.choice(seasons[p], size=len(seasons[p]), replace=True)
        parts.append(pd.concat([by_season[s] for s in pick]))
    return pd.concat(parts)


boot_rows = [resample() for _ in range(B)]
rows = []


def total_terms(rows_, band):
    a, b = terms(rows_, band, "out"), terms(rows_, band, "sub")
    return {k: a[k] + b[k] for k in ("dV", "area_term", "thickness_term", "cross_term")}


for band in BANDS + ["basin"]:
    for part, pname in (
        ("out", "outcropping (surface < 26 C)"),
        ("sub", "below a warm surface (>= 26 C)"),
        ("tot", "total V2 (sum of both parts)"),
    ):
        est = terms(D, band, part) if part != "tot" else total_terms(D, band)
        bs = pd.DataFrame([terms(r, band, part) if part != "tot" else total_terms(r, band) for r in boot_rows])
        for k in ("dV", "area_term", "thickness_term", "cross_term"):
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
        for k in (("A_L", "A_E", "h_L", "h_E", "V_L", "V_E") if part != "tot" else ()):
            rows.append(
                dict(band=band, part=pname, quantity=k, estimate=est[k], ci_lo=np.nan, ci_hi=np.nan, share_of_dV=np.nan)
            )
R_ = pd.DataFrame(rows)
R_.to_csv(f"{OUT}/A_decomposition.csv", index=False)
# ---- reproduce Table 5 composites (V2 outcrop/subsurface, 1e14 m3; surface<26 fraction, count-based) as a check
chk = []
for ph in ("La Nina", "El Nino"):
    r = comp(D, ph)
    chk.append(
        dict(
            phase=ph,
            V2_out=r.V2out_basin.mean() / 1e14,
            V2_sub=r.V2sub_basin.mean() / 1e14,
            **{f"frac_{b}_count": r[f"Nout_{b}"].sum() / r[f"Nocean_{b}"].sum() for b in BANDS},
            **{f"frac_{b}_area": r[f"Aout_{b}"].sum() / r[f"Aocean_{b}"].sum() for b in BANDS},
        )
    )
print(
    "\nCheck against Table 5 (V2_out 3.57/1.24, V2_sub 1.72/2.09; surface<26 fraction W 0.08/0.00, C 0.80/0.10, E 0.84/0.49):"
)
print(pd.DataFrame(chk).round(3).to_string(index=False))
pd.DataFrame(chk).to_csv(f"{OUT}/A_table5_reproduction_check.csv", index=False)
show = R_[R_.quantity.isin(["dV", "area_term", "thickness_term", "cross_term"])].copy()
for c in ("estimate", "ci_lo", "ci_hi"):
    show[c] = show[c].round(2)
show["share_of_dV"] = (show.share_of_dV * 100).round(0)
print("\nDecomposition of El Nino - La Nina change (1e14 m3), 95% bootstrap intervals; share = % of that part's dV:")
for band in BANDS + ["basin"]:
    print(f"--- {band}")
    print(show[show.band == band].drop(columns="band").to_string(index=False))
