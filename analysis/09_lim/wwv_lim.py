"""Linear inverse model (LIM) of Nino 3.4 and the layer volumes: does splitting the warm water at 26 C separate a slow recharge
mode from a simultaneous surface signal?  Stage 1: GODAS (models A-D, tau test, bootstrap, forecasts).  Stage 2 (see the
STAGE 2 block below): the fixed-depth control, EN4 and the 25/27 C boundaries at the same tau0 = 3.

This script only READS existing series; it changes no existing script, figure or result.  Outputs go to results/09_lim/.

Data (the same series and anomaly definition as the paper)
  * V1 (T >= 26 C) and V2 (24 <= T < 26 C), GODAS, 5S-5N, 150E-80W, upper 250 m, monthly 1980-2023:
    results/01_volumes_composites/monthly_timeseries.csv (via load_volumes() in analysis/07_additional_analyses/common.py).
    Vsum = V1 + V2 (the volume above 24 C).
  * Nino 3.4, Nino 3, Nino 4 SST: the pinned NOAA PSL files in data/indices/ (via load_sst() in common.py).
  * Anomalies: departure from the 1980-2023 mean of each calendar month (as in analysis_T_split_adds.py).
  * Cold-tongue index (forecast target only), monthly version of the paper's DJF index (Ren and Jin 2011):
        N_CT = N3' - a N4',  a = 2/5 if N3' N4' > 0, else 0.
  * Main run: anomalies linearly detrended; sensitivity runs: no detrending, and a centred 3-month running mean
    (Penland and Sardeshmukh 1995).  Each variable is standardised to unit variance; the scale factors are saved
    (lim_scale_factors.csv) so loadings can be read in physical units (loading x sigma).

State vectors
  A (sum):   x = (N34, Vsum)          B (split): x = (N34, V1, V2)
  C:         x = (N34, V1)            D:         x = (N34, V2)
  N34 only:  x = (N34)  - a one-variable LIM (damped persistence), used only as a forecast baseline.

LIM (Penland and Sardeshmukh 1995)
  dx/dt = L x + noise.  With C(0) = <x(t) x(t)^T> and C(tau0) = <x(t+tau0) x(t)^T>:
      G(tau0) = C(tau0) C(0)^-1,     L = (1/tau0) logm G(tau0),
      Q = -(L C(0) + C(0) L^T)       (fluctuation-dissipation relation: the noise covariance; must be positive definite).
  Eigenmodes of L:  L u = lambda u;  e-folding time -1/Re(lambda);  period 2 pi / |Im(lambda)| for a complex pair.
  Loadings: each eigenvector is rotated so that its N34 component is real and positive (the largest component if N34 is
  < 0.2 of the largest) and scaled so that the largest |component| is 1.  "in-phase" = real part (same-time sign relative to
  N34); "phase" = angle in degrees; for an oscillatory mode a positive phase means the variable LEADS N34 by
  phase/360 x period months.

Rules fixed before looking at the results (not tuned to H1-H3)
  * tau0: for tau0 = 1..5, tau0 is acceptable if, for BOTH model A and model B, (i) logm G is real and Q positive definite at
    tau0 and at tau0 + 1, and (ii) the modes at tau0 and tau0 + 1 match one to one (same number, same real/complex type),
    every e-folding time changes by < 25 % and every eigenvector similarity |u1^H u2| is > 0.9.  The smallest acceptable tau0
    is used for every model and variant.  If none is acceptable, the valid tau0 with the smallest mean error of
    expm(L tau) against the observed C(tau) C(0)^-1 over tau = 1..12 (model B) is used, and this is reported.
  * ENSO mode: the slowest oscillatory mode; if there is none, the mode with the largest N34 share |u_N34|^2 / |u|^2.
  * Bootstrap: 2000 resamples of whole calendar years (12-month blocks), seed 0; each lagged pair (x(t), x(t+tau0)) is kept
    intact; anomalies, trend and standardisation are fixed from the full record.  Bootstrap modes are matched to the
    full-sample modes by eigenvector similarity (Hungarian assignment).  Resamples in which logm G is not real are dropped and
    counted.  Intervals are 2.5 and 97.5 percentiles.
  * Forecasts: x_hat(t + tau) = expm(L tau) x(t), tau = 1..12 months, cross-validated by 4-year blocks (1980-83, ..., 2020-23):
    L is fitted on pairs whose two months both lie outside the block, and forecasts are verified only when the start and the
    verifying month both lie inside it.  N_CT is forecast by regressing N_CT on the state (fitted on the training months) and
    applying it to x_hat.  Persistence: x_hat(t + tau) = x(t).  Paired differences between models: 2000 resamples of the
    start years, seed 1.

Outputs (results/09_lim/)
  lim_eigen_summary.csv, lim_tau_test.csv, lim_recon_error.csv, lim_noise_corr.csv, lim_forecast_skill.csv,
  lim_forecast_diff.csv, lim_scale_factors.csv, lim_key_numbers.md (every number the summary uses), and
  fig_lim_eigen.png, fig_lim_loadings.png, fig_lim_tau_test.png, fig_lim_forecast_skill.png.
  LIM_SUMMARY.md is written by hand from these files.

Usage: python wwv_lim.py [all|stage1|stage2]   (stage 2 needs GODAS_DIR for the 25/27 C series on first run)
"""

import os as _os, sys as _sys

_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d):
    _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, ANALYSIS, PAPER_ROOT

_sys.path.insert(0, f"{ANALYSIS}/07_additional_analyses")
_sys.path.insert(0, f"{PAPER_ROOT}/figures")
from common import load_volumes, load_sst  # noqa: E402  (the paper's own loaders)
from paper_style import apply_style, DPI, V1C, V2LINE, BLACK, MID  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.linalg import logm, expm  # noqa: E402
from scipy.optimize import linear_sum_assignment  # noqa: E402
from scipy.signal import detrend  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = f"{RESULTS}/09_lim"
_os.makedirs(OUT, exist_ok=True)

MODELS = {"A": ["N34", "Vsum"], "B": ["N34", "V1", "V2"], "C": ["N34", "V1"], "D": ["N34", "V2"]}
FC_MODELS = {**MODELS, "N34only": ["N34"]}
ALLVARS = ["N34", "V1", "V2", "Vsum"]
TAU0S = range(1, 7)
LEADS = range(1, 13)
NBOOT = 2000
VARIANTS = {"detrended": dict(detrend=True, smooth=False),  # main run
            "not_detrended": dict(detrend=False, smooth=False),
            "detrended_3mo_mean": dict(detrend=True, smooth=True)}
UNITS = {"N34": "deg C", "V1": "1e6 km3", "V2": "1e6 km3", "Vsum": "1e6 km3", "NCT": "deg C"}


# ----------------------------------------------------------------------------- data
def prepare(detrend_on=True, smooth=False):
    """Monthly anomalies (calendar-month climatology 1980-2023), optionally detrended and 3-month smoothed.
    Returns the anomaly table in physical units (volumes in 1e6 km^3, SST in deg C)."""
    v = load_volumes()[["time", "V1", "V2"]].copy()
    v[["V1", "V2"]] = v[["V1", "V2"]] / 1e15  # m^3 -> 1e6 km^3
    for r, k in (("Nino3.4", "N34"), ("Nino3", "N3"), ("Nino4", "N4")):
        v = v.merge(load_sst(r).rename(columns={"SST": k}), on="time")
    v["Vsum"] = v.V1 + v.V2
    d = pd.DataFrame({"time": v.time})
    for c in ("N34", "N3", "N4", "V1", "V2", "Vsum"):
        d[c] = v[c] - v.groupby(v.time.dt.month)[c].transform("mean")  # x' = x - mean of its calendar month
    if detrend_on:
        for c in ("N34", "N3", "N4", "V1", "V2", "Vsum"):
            d[c] = detrend(d[c].values, type="linear")  # remove the least-squares line
    a = np.where(d.N3 * d.N4 > 0, 0.4, 0.0)
    d["NCT"] = d.N3 - a * d.N4  # Ren and Jin (2011) cold-tongue index, monthly
    if smooth:
        cols = ["N34", "V1", "V2", "Vsum", "NCT"]
        d[cols] = d[cols].rolling(3, center=True).mean()
        d = d.dropna().reset_index(drop=True)
    return d.reset_index(drop=True)


def standardise(d, cols=None):
    """z = (x - mean) / sigma for every variable; sigma kept for physical units."""
    sig = {c: d[c].std(ddof=0) for c in (cols or ALLVARS + ["NCT"])}
    z = d.copy()
    for c in sig:
        z[c] = (d[c] - d[c].mean()) / sig[c]
    return z, sig


# ----------------------------------------------------------------------------- LIM core
def fit_lim(Z, idx, tau0):
    """Z: (T, n) standardised state; idx: start months t (pairs (t, t + tau0)).
    C(0) = mean x(t) x(t)^T, C(tau0) = mean x(t+tau0) x(t)^T, G = C(tau0) C(0)^-1, L = logm(G) / tau0,
    Q = -(L C(0) + C(0) L^T)."""
    X0, X1 = Z[idx], Z[idx + tau0]
    C0 = X0.T @ X0 / len(idx)
    Ct = X1.T @ X0 / len(idx)
    G = Ct @ np.linalg.inv(C0)
    Lc = logm(G) / tau0
    Lc = np.atleast_2d(Lc)
    re = np.real(Lc)
    imag_ratio = float(np.abs(np.imag(Lc)).max() / max(np.abs(re).max(), 1e-12))
    Q = -(re @ C0 + C0 @ re.T)
    qe = np.linalg.eigvalsh((Q + Q.T) / 2)
    return dict(L=re, C0=C0, G=G, Q=Q, imag_ratio=imag_ratio, logm_real=imag_ratio < 1e-6,
                q_min=float(qe.min()), q_pd=bool(qe.min() > 0), cond=float(np.linalg.cond(C0)))


def modes(L, names):
    """Eigenmodes of L, one entry per real eigenvalue or complex-conjugate pair, slowest first."""
    lam, U = np.linalg.eig(L)
    out = []
    for k in range(len(lam)):
        if lam[k].imag < -1e-10:  # keep one member of each conjugate pair
            continue
        u = U[:, k] / np.linalg.norm(U[:, k])
        osc = abs(lam[k].imag) > 1e-10
        i_ref = names.index("N34")
        if abs(u[i_ref]) < 0.2 * np.abs(u).max():
            i_ref = int(np.argmax(np.abs(u)))
        ur = u * np.exp(-1j * np.angle(u[i_ref]))  # reference component real and positive
        ur = ur / np.abs(ur).max()
        out.append(dict(lam=lam[k], u=u, osc=osc,
                        decay=-1.0 / lam[k].real if lam[k].real < 0 else np.inf,
                        period=2 * np.pi / abs(lam[k].imag) if osc else np.nan,
                        amp=np.abs(ur), phase=np.degrees(np.angle(ur)), inphase=ur.real, quad=ur.imag,
                        n34_share=float(abs(u[names.index("N34")]) ** 2), ref=names[i_ref]))
    out.sort(key=lambda m: -m["decay"])
    for r, m in enumerate(out, 1):
        m["rank"] = r
    osc = [m for m in out if m["osc"]]
    enso = osc[0] if osc else max(out, key=lambda m: m["n34_share"])
    for m in out:
        m["enso"] = m is enso
    return out


def match(ref, new):
    """Hungarian matching of modes by eigenvector similarity |u_ref^H u_new| (unit vectors). Returns {i_ref: (i_new, sim)}."""
    S = np.array([[abs(np.vdot(r["u"], n["u"])) for n in new] for r in ref])
    ri, ci = linear_sum_assignment(-S)
    return {int(i): (int(j), float(S[i, j])) for i, j in zip(ri, ci)}


def starts(T, tau, years, keep_years=None, drop_years=None):
    """Indices t with t + tau inside the record, optionally restricted by the years of t and of t + tau."""
    t = np.arange(T - tau)
    ok = np.ones(len(t), bool)
    if keep_years is not None:
        ok &= np.isin(years[t], keep_years) & np.isin(years[t + tau], keep_years)
    if drop_years is not None:
        ok &= ~np.isin(years[t], drop_years) & ~np.isin(years[t + tau], drop_years)
    return t[ok]


# ----------------------------------------------------------------------------- tau test
def tau_test(z, variant, models=MODELS):
    """L, its modes and the consistency checks for tau0 = 1..6; reconstruction error of expm(L tau) against the observed
    G(tau) = C(tau) C(0)^-1 for tau = 1..12."""
    years = z.time.dt.year.values
    rows, rec, fits = [], [], {}
    for mname, names in models.items():
        Z = z[names].values
        Gobs = {}
        for tau in LEADS:
            f = fit_lim(Z, starts(len(Z), tau, years), tau)
            Gobs[tau] = f["G"]
        for tau0 in TAU0S:
            f = fit_lim(Z, starts(len(Z), tau0, years), tau0)
            ms = modes(f["L"], names)
            fits[(mname, tau0)] = (f, ms)
            errs = [np.linalg.norm(expm(f["L"] * tau) - Gobs[tau]) / np.linalg.norm(Gobs[tau]) for tau in LEADS]
            for tau, e in zip(LEADS, errs):
                rec.append(dict(variant=variant, model=mname, tau0=tau0, tau=tau, rel_error=e))
            for m in ms:
                row = dict(variant=variant, model=mname, tau0=tau0, mode=m["rank"], enso_mode=m["enso"],
                           eig_re=m["lam"].real, eig_im=abs(m["lam"].imag), decay_months=m["decay"],
                           period_months=m["period"], logm_real=f["logm_real"], imag_ratio=f["imag_ratio"],
                           Q_pos_def=f["q_pd"], Q_min_eig=f["q_min"], cond_C0=f["cond"],
                           recon_err_mean=float(np.mean(errs)))
                for i, v in enumerate(names):
                    row[f"{v}_inphase"] = m["inphase"][i]
                    row[f"{v}_amp"] = m["amp"][i]
                    row[f"{v}_phase_deg"] = m["phase"][i]
                rows.append(row)
    return pd.DataFrame(rows), pd.DataFrame(rec), fits


def choose_tau0(fits):
    """The pre-declared rule in the module docstring."""
    def valid(m, t):
        f, _ = fits[(m, t)]
        return f["logm_real"] and f["q_pd"]

    def stable(m, t):
        (_, a), (_, b) = fits[(m, t)], fits[(m, t + 1)]
        if len(a) != len(b) or [x["osc"] for x in a] != [x["osc"] for x in b]:
            return False
        for i, (j, s) in match(a, b).items():
            if s <= 0.9 or abs(b[j]["decay"] - a[i]["decay"]) / a[i]["decay"] >= 0.25:
                return False
        return True

    for t in range(1, 6):
        if all(valid(m, t) and valid(m, t + 1) and stable(m, t) for m in ("A", "B")):
            return t, "smallest tau0 at which A and B are valid (real L, Q positive definite) and stable to tau0 + 1"
    ok = [t for t in TAU0S if valid("B", t) and valid("A", t)]
    pool = ok if ok else list(TAU0S)
    err = {t: np.mean([np.linalg.norm(expm(fits[("B", t)][0]["L"] * k) - fits[("B", k)][0]["G"])
                       / np.linalg.norm(fits[("B", k)][0]["G"]) for k in TAU0S]) for t in pool}
    t = min(err, key=err.get)
    return t, ("no tau0 met the stability rule; " + ("valid" if ok else "NO valid") +
               " tau0 with the smallest reconstruction error used")


# ----------------------------------------------------------------------------- bootstrap of the eigen-analysis
def eigen_with_bootstrap(z, sig, variant, tau0, seed=0, models=MODELS, split=("B", "V1", "V2", 1.0, 1.0), dataset="GODAS"):
    """split = (model, layer 1, layer 2, w1, w2): the model whose ENSO mode is decomposed, its two layers, and the weights that
    turn sigma-scaled loadings into the quantity that is summed (1, 1 for volumes; layer thicknesses for mean temperatures)."""
    years = z.time.dt.year.values
    uy = np.unique(years)
    by_year = {y: np.where(years == y)[0] for y in uy}
    rng = np.random.default_rng(seed)
    draws = [rng.choice(uy, size=len(uy), replace=True) for _ in range(NBOOT)]  # same years for every model
    rows, qrows = [], []
    for mname, names in models.items():
        Z = z[names].values
        T = len(Z)
        f = fit_lim(Z, starts(T, tau0, years), tau0)
        ms = modes(f["L"], names)
        nm = len(ms)
        B = {k: [] for k in ("decay", "period", "osc", "inphase", "quad", "amp", "phase", "sim", "v1v2_opposite")}
        Qc, Qpd = [], []
        n_bad = 0
        for ys in draws:
            idx = np.concatenate([by_year[y] for y in ys])
            idx = idx[idx + tau0 < T]
            fb = fit_lim(Z, idx, tau0)
            if not fb["logm_real"]:
                n_bad += 1
                continue
            mb = modes(fb["L"], names)
            mt = match(ms, mb)
            rec = {k: np.full((nm, len(names)) if k in ("inphase", "quad", "amp", "phase") else nm, np.nan)
                   for k in ("decay", "period", "osc", "inphase", "quad", "amp", "phase", "sim", "v1v2_opposite")}
            for i, (j, s) in mt.items():
                rec["decay"][i] = mb[j]["decay"]
                rec["period"][i] = mb[j]["period"]
                rec["osc"][i] = float(mb[j]["osc"])
                rec["inphase"][i] = mb[j]["inphase"]
                rec["quad"][i] = mb[j]["quad"]
                rec["amp"][i] = mb[j]["amp"]
                rec["phase"][i] = mb[j]["phase"]
                rec["sim"][i] = s
                if split[1] in names and split[2] in names:
                    rec["v1v2_opposite"][i] = float(np.sign(mb[j]["inphase"][names.index(split[1])])
                                                    != np.sign(mb[j]["inphase"][names.index(split[2])]))
            for k in B:
                B[k].append(rec[k])
            q = fb["Q"]
            Qpd.append(fb["q_pd"])
            # noise correlations are only defined when Q is a valid covariance (positive definite)
            Qc.append(q / np.sqrt(np.outer(np.diag(q), np.diag(q))) if fb["q_pd"] else np.full(q.shape, np.nan))
        B = {k: np.array(v) for k, v in B.items()}
        pct = lambda a: (np.nanpercentile(a, 2.5), np.nanpercentile(a, 97.5)) if np.isfinite(a).any() else (np.nan, np.nan)
        for i, m in enumerate(ms):
            d_lo, d_hi = pct(np.where(np.isfinite(B["decay"][:, i]), B["decay"][:, i], np.nan))
            p_lo, p_hi = pct(B["period"][:, i])
            row = dict(variant=variant, dataset=dataset, model=mname, state=",".join(names), tau0=tau0, mode=m["rank"],
                       enso_mode=m["enso"], oscillatory=m["osc"], eig_re=m["lam"].real, eig_im=abs(m["lam"].imag),
                       decay_months=m["decay"], decay_lo=d_lo, decay_hi=d_hi,
                       period_months=m["period"], period_lo=p_lo, period_hi=p_hi,
                       boot_frac_oscillatory=np.nanmean(B["osc"][:, i]),
                       boot_median_similarity=np.nanmedian(B["sim"][:, i]),
                       boot_n_used=int(np.isfinite(B["decay"][:, i]).sum()), boot_n_logm_complex=n_bad,
                       boot_frac_Q_pos_def=float(np.mean(Qpd)), boot_n_Q_not_pd=int(np.sum(~np.array(Qpd, bool))),
                       logm_real=f["logm_real"], Q_pos_def=f["q_pd"], Q_min_eig=f["q_min"], cond_C0=f["cond"])
            for j, v in enumerate(names):
                lo, hi = pct(B["inphase"][:, i, j])
                row[f"{v}_inphase"], row[f"{v}_inphase_lo"], row[f"{v}_inphase_hi"] = m["inphase"][j], lo, hi
                row[f"{v}_amp"] = m["amp"][j]
                row[f"{v}_phase_deg"] = m["phase"][j]
                if m["osc"]:
                    # lead relative to the nearer alignment with N34: same sign (|phase| <= 90) or opposite sign (|phase| > 90).
                    # x_k(t) ~ |u_k| cos(w t + phase_k): a positive relative phase means the variable (or its negative) peaks
                    # BEFORE N34 by phase / 360 x period months.
                    ph = m["phase"][j]
                    anti = abs(ph) > 90
                    rel = ((ph - 180 + 180) % 360) - 180 if anti else ph
                    row[f"{v}_antiphase"] = anti
                    row[f"{v}_lead_months"] = rel / 360 * m["period"]
                row[f"{v}_frac_same_sign_as_boot_point"] = np.nanmean(np.sign(B["inphase"][:, i, j]) == np.sign(m["inphase"][j]))
            if mname == split[0] and m["enso"]:
                # How much of V1's ENSO-mode signal survives in V1 + V2 (physical units, 1e6 km^3 per unit mode amplitude).
                # Complex loading c_v = (in-phase + i quadrature) x sigma_v.  In-phase = same time as N34; quadrature = the part
                # 90 deg ahead (the precursor part of an oscillation).
                #   cancel_inphase = -(c_V2,in sigma) / (c_V1,in sigma): fraction of V1's same-time signal removed by V2 in the sum
                #   quad_ratio     =  (c_V2,quad)     / (c_V1,quad)    : what V2 adds to (or removes from) V1's leading part
                #   sum_phase      = angle(c_V1 + c_V2): the phase of the sum implied by model B (compare with model A's V1+V2)
                i1, i2 = names.index(split[1]), names.index(split[2])
                s1, s2 = sig[split[1]] * split[3], sig[split[2]] * split[4]

                def decomp(inph, quad):
                    c1 = (inph[..., i1] + 1j * quad[..., i1]) * s1
                    c2 = (inph[..., i2] + 1j * quad[..., i2]) * s2
                    return -c2.real / c1.real, c2.imag / c1.imag, np.degrees(np.angle(c1 + c2))

                pt = decomp(m["inphase"], m["quad"])
                bt = decomp(B["inphase"][:, i, :], B["quad"][:, i, :])
                for key, a, b in zip(("cancel_inphase", "quad_ratio", "sum_phase_deg"), pt, bt):
                    row[key] = float(a)
                    row[key + "_lo"], row[key + "_hi"] = pct(b)
            if split[1] in names and split[2] in names:
                row["V1_V2_opposite_sign"] = bool(np.sign(m["inphase"][names.index(split[1])]) != np.sign(m["inphase"][names.index(split[2])]))
                row["boot_frac_V1_V2_opposite"] = np.nanmean(B["v1v2_opposite"][:, i])
            rows.append(row)
        Qc = np.array(Qc)
        qf = f["Q"] / np.sqrt(np.outer(np.diag(f["Q"]), np.diag(f["Q"])))
        for a in range(len(names)):
            for b in range(a + 1, len(names)):
                lo, hi = np.nanpercentile(Qc[:, a, b], [2.5, 97.5])
                qrows.append(dict(variant=variant, model=mname, tau0=tau0, pair=f"{names[a]}-{names[b]}",
                                  noise_corr=qf[a, b], lo=lo, hi=hi, boot_frac_Q_pos_def=float(np.mean(Qpd))))
    return pd.DataFrame(rows), pd.DataFrame(qrows)


# ----------------------------------------------------------------------------- cross-validated forecasts
def forecasts(z, sig, tau0):
    years = z.time.dt.year.values
    blocks = [list(range(y, y + 4)) for y in range(1980, 2024, 4)]
    recs = []
    for mname, names in FC_MODELS.items():
        Z = z[names].values
        T = len(Z)
        for blk in blocks:
            tr = starts(T, tau0, years, drop_years=blk)
            f = fit_lim(Z, tr, tau0)
            # N_CT from the state: N_CT(t) ~ c + b . x(t), fitted on the training months
            trm = ~np.isin(years, blk)
            Xr = np.column_stack([np.ones(trm.sum()), Z[trm]])
            beta = np.linalg.lstsq(Xr, z.NCT.values[trm], rcond=None)[0]
            for tau in LEADS:
                M = expm(f["L"] * tau)
                for t in starts(T, tau, years, keep_years=blk):
                    xh = M @ Z[t]
                    recs.append(dict(model=mname, lead=tau, t=t, year=years[t],
                                     N34_fc=xh[0] * sig["N34"], N34_obs=Z[t + tau, 0] * sig["N34"],
                                     N34_pers=Z[t, 0] * sig["N34"],
                                     NCT_fc=(beta[0] + beta[1:] @ xh) * sig["NCT"],
                                     NCT_obs=z.NCT.values[t + tau] * sig["NCT"], NCT_pers=z.NCT.values[t] * sig["NCT"]))
    R = pd.DataFrame(recs)
    rows = []
    for (mname, tau), g in R.groupby(["model", "lead"]):
        for tgt in ("N34", "NCT"):
            fc, ob, pe = g[f"{tgt}_fc"], g[f"{tgt}_obs"], g[f"{tgt}_pers"]
            rows.append(dict(lead=tau, model=mname, target=tgt, n=len(g), corr=np.corrcoef(fc, ob)[0, 1],
                             rmse=float(np.sqrt(np.mean((fc - ob) ** 2))),
                             persistence_corr=np.corrcoef(pe, ob)[0, 1],
                             persistence_rmse=float(np.sqrt(np.mean((pe - ob) ** 2))), units=UNITS[tgt]))
    S = pd.DataFrame(rows)
    # paired year bootstrap of model differences (same start months in every model)
    rng = np.random.default_rng(1)
    uy = np.unique(R.year)
    draws = [rng.choice(uy, size=len(uy), replace=True) for _ in range(NBOOT)]
    pairs = [("B", "A"), ("B", "N34only"), ("A", "N34only"), ("C", "N34only"), ("D", "N34only"), ("B", "persistence")]
    drows = []
    for tau in LEADS:
        g = R[R.lead == tau]
        W = {m: g[g.model == m].sort_values("t").reset_index(drop=True) for m in FC_MODELS}
        yr = W["B"].year.values
        rows_by_year = {y: np.where(yr == y)[0] for y in uy}
        for tgt in ("N34", "NCT"):
            ob = W["B"][f"{tgt}_obs"].values
            P = {m: W[m][f"{tgt}_fc"].values for m in FC_MODELS}
            P["persistence"] = W["B"][f"{tgt}_pers"].values

            def score(ix):
                return {m: (np.corrcoef(P[m][ix], ob[ix])[0, 1], np.sqrt(np.mean((P[m][ix] - ob[ix]) ** 2))) for m in P}

            full = score(np.arange(len(ob)))
            bs = [score(np.concatenate([rows_by_year[y] for y in ys])) for ys in draws]
            for a, b in pairs:
                dc = np.array([s[a][0] - s[b][0] for s in bs])
                dr = np.array([s[a][1] - s[b][1] for s in bs])
                drows.append(dict(lead=tau, target=tgt, comparison=f"{a} minus {b}",
                                  d_corr=full[a][0] - full[b][0], d_corr_lo=np.percentile(dc, 2.5), d_corr_hi=np.percentile(dc, 97.5),
                                  d_rmse=full[a][1] - full[b][1], d_rmse_lo=np.percentile(dr, 2.5), d_rmse_hi=np.percentile(dr, 97.5)))
    return S, pd.DataFrame(drows)


# ----------------------------------------------------------------------------- figures
MCOL = {"A": "#D55E00", "B": "#0072B2", "C": V1C, "D": V2LINE, "N34only": "#009E73", "persistence": MID}
MSTY = {"A": ("s", "-"), "B": ("o", "-"), "C": ("^", "--"), "D": ("v", "--"), "N34only": ("D", ":"), "persistence": ("x", "-.")}
VCOL = {"N34": BLACK, "V1": V1C, "V2": V2LINE, "Vsum": MID}
MLAB = {"A": "A: N34, V1+V2", "B": "B: N34, V1, V2", "C": "C: N34, V1", "D": "D: N34, V2", "N34only": "N34 only (damped persistence)",
        "persistence": "persistence"}


def fig_eigen(E):
    e = E[E.variant == "detrended"]
    fig, axs = plt.subplots(1, 2, figsize=(7.5, 3.4))
    labels = []
    for k, (_, r) in enumerate(e.iterrows()):
        lab = f"{r.model} mode {r['mode']}" + (" (ENSO)" if r.enso_mode else "")
        labels.append(lab)
        c, (mk, _) = MCOL[r.model], MSTY[r.model]
        axs[0].errorbar(r.decay_months, k, xerr=[[r.decay_months - r.decay_lo], [r.decay_hi - r.decay_months]],
                        fmt=mk, color=c, ms=6, capsize=2, lw=1.2)
        if r.oscillatory:
            axs[1].errorbar(r.period_months / 12, k, xerr=[[(r.period_months - r.period_lo) / 12], [(r.period_hi - r.period_months) / 12]],
                            fmt=mk, color=c, ms=6, capsize=2, lw=1.2)
            axs[1].annotate(f"oscillatory in {100 * r.boot_frac_oscillatory:.0f}% of resamples", (r.period_months / 12, k),
                            xytext=(4, 5), textcoords="offset points", fontsize=7, color="#444")
    for ax in axs:
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels)
        ax.invert_yaxis()
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    axs[1].set_yticklabels([])
    axs[0].set_xlabel("e-folding time (months)")
    axs[1].set_xlabel("period (years); real modes have none")
    axs[0].set_title("(a) Decay time of each LIM mode", loc="left")
    axs[1].set_title("(b) Period of oscillatory modes", loc="left")
    fig.suptitle(f"LIM eigenmodes, GODAS 1980–2023, detrended, τ0 = {int(e.tau0.iloc[0])} months (95% year-block bootstrap)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_lim_eigen.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def fig_loadings(E):
    e = E[(E.variant == "detrended") & E.model.isin(["A", "B"])]
    n = len(e)
    fig, axs = plt.subplots(1, n, figsize=(2.3 * n, 3.0), sharey=True)
    for ax, (_, r) in zip(np.atleast_1d(axs), e.iterrows()):
        names = r.state.split(",")
        x = np.arange(len(names))
        val = np.array([r[f"{v}_inphase"] for v in names])
        lo = np.array([r[f"{v}_inphase_lo"] for v in names])
        hi = np.array([r[f"{v}_inphase_hi"] for v in names])
        ax.bar(x, val, color=[VCOL[v] for v in names], width=0.6, edgecolor="white", lw=1)
        ax.errorbar(x, val, yerr=[val - lo, hi - val], fmt="none", color="#333", capsize=3, lw=1)
        ax.axhline(0, color="#999", lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels([{"Vsum": "V1+V2"}.get(v, v) for v in names])
        t = f"{r.model} mode {r['mode']}" + (" (ENSO)" if r.enso_mode else "")
        t += f"\n{r.decay_months:.1f} mo decay" + (f", {r.period_months / 12:.1f} yr period" if r.oscillatory else ", real")
        ax.set_title(t, fontsize=8.5)
        ax.spines[["top", "right"]].set_visible(False)
    np.atleast_1d(axs)[0].set_ylabel("in-phase loading (N34 = +1 reference)")
    fig.suptitle("Mode loadings, models A and B (same-time component; bars: 95% year-block bootstrap)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_lim_loadings.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def fig_tau(TT, tau0):
    t = TT[(TT.variant == "detrended") & TT.model.isin(["A", "B"])]
    fig, axs = plt.subplots(1, 3, figsize=(8.5, 3.0))
    for (m, mode), g in t.groupby(["model", "mode"]):
        mk, ls = MSTY[m]
        mode_ls = ls if mode == 1 else "--"
        fc = MCOL[m] if mode == 1 else "white"  # later modes: hollow markers, dashed line
        axs[0].plot(g.tau0, g.decay_months, marker=mk, ls=mode_ls, color=MCOL[m], mfc=fc, label=f"{m} mode {mode}")
        bad = g[~g.logm_real.astype(bool)]
        axs[0].plot(bad.tau0, bad.decay_months, "x", color="#c00", ms=9, mew=1.5,
                    label="logm G not real (L inconsistent)" if (m, mode) == ("B", 1) else None)
        osc = g[np.isfinite(g.period_months)]
        if len(osc):
            axs[1].plot(osc.tau0, osc.period_months / 12, marker=mk, ls=mode_ls, color=MCOL[m], mfc=fc, label=f"{m} mode {mode}")
            badp = osc[~osc.logm_real.astype(bool)]
            axs[1].plot(badp.tau0, badp.period_months / 12, "x", color="#c00", ms=9, mew=1.5)
    for m, g in t.groupby("model"):
        g = g.drop_duplicates("tau0")
        mk, ls = MSTY[m]
        axs[2].plot(g.tau0, g.recon_err_mean, marker=mk, ls=ls, color=MCOL[m], label=MLAB[m])
    for ax in axs:
        ax.axvline(tau0, color="#bbb", lw=3, zorder=0)
        ax.set_xlabel("τ0 (months)")
        ax.set_xticks(list(TAU0S))
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("e-folding time (months)")
    axs[1].set_ylabel("period (years)")
    axs[2].set_ylabel("mean relative error of exp(Lτ)")
    axs[0].set_title("(a) Decay times", loc="left")
    axs[1].set_title("(b) Periods", loc="left")
    axs[2].set_title("(c) Fit to C(τ)C(0)⁻¹, τ = 1–12", loc="left")
    axs[0].legend(fontsize=6.5, frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.45))
    axs[2].legend(fontsize=7, frameon=False)
    fig.suptitle("Tau test: dependence of L on the fitting lag τ0 (grey: chosen τ0)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_lim_tau_test.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def fig_skill(S):
    fig, axs = plt.subplots(2, 2, figsize=(7.5, 5.4), sharex=True)
    for i, tgt in enumerate(("N34", "NCT")):
        s = S[S.target == tgt]
        for m in ("A", "B", "N34only"):
            g = s[s.model == m]
            mk, ls = MSTY[m]
            axs[i, 0].plot(g.lead, g["corr"], marker=mk, ls=ls, color=MCOL[m], ms=4, label=MLAB[m])
            axs[i, 1].plot(g.lead, g.rmse, marker=mk, ls=ls, color=MCOL[m], ms=4, label=MLAB[m])
        g = s[s.model == "B"]
        mk, ls = MSTY["persistence"]
        axs[i, 0].plot(g.lead, g.persistence_corr, marker=mk, ls=ls, color=MCOL["persistence"], ms=4, label="persistence")
        axs[i, 1].plot(g.lead, g.persistence_rmse, marker=mk, ls=ls, color=MCOL["persistence"], ms=4, label="persistence")
        name = "Niño 3.4" if tgt == "N34" else "cold-tongue index N_CT"
        axs[i, 0].set_ylabel(f"{name}: correlation")
        axs[i, 1].set_ylabel(f"{name}: RMSE (°C)")
    for ax in axs.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#eee", lw=0.6)
    for ax in axs[1]:
        ax.set_xlabel("lead (months)")
    axs[0, 0].legend(fontsize=7, frameon=False)
    fig.suptitle("Cross-validated LIM forecasts (4-year blocks left out), GODAS 1980–2023", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_lim_forecast_skill.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------- key numbers
def md(df, fmt=".3g"):
    """Plain markdown table (no extra dependency)."""
    def f(x):
        if isinstance(x, (float, np.floating)):
            return "" if np.isnan(x) else format(x, fmt)
        return str(x)
    head = "| " + " | ".join(map(str, df.columns)) + " |"
    sep = "|" + "|".join("---" for _ in df.columns) + "|"
    body = ["| " + " | ".join(f(x) for x in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join([head, sep] + body)


def key_numbers(E, TT, Q, S, D, tau0, why, sig):
    L = [f"# LIM key numbers (generated by wwv_lim.py; GODAS, stage 1)\n", f"tau0 = {tau0} months: {why}.\n"]
    L.append("## Scale factors (sigma of the detrended anomalies)\n")
    L += [f"- {k}: {v:.4g} {UNITS[k]}" for k, v in sig.items()]
    L.append("\n## Checks at the chosen tau0 (all variants)\n")
    c = E.drop_duplicates(["variant", "model"])[["variant", "model", "logm_real", "Q_pos_def", "Q_min_eig", "cond_C0", "boot_n_logm_complex", "boot_frac_Q_pos_def"]]
    L.append(md(c, ".3g"))
    L.append("\n## Validity over tau0 = 1..6 (detrended)\n")
    v = TT[TT.variant == "detrended"].drop_duplicates(["model", "tau0"])[["model", "tau0", "logm_real", "Q_pos_def", "Q_min_eig", "cond_C0", "recon_err_mean"]]
    L.append(md(v, ".3g"))
    L.append("\n## Eigenmodes at the chosen tau0\n")
    cols = ["variant", "model", "mode", "enso_mode", "oscillatory", "decay_months", "decay_lo", "decay_hi", "period_months",
            "period_lo", "period_hi", "boot_frac_oscillatory", "boot_median_similarity"]
    L.append(md(E[cols], ".3g"))
    L.append("\n## Loadings (in-phase, N34 = +1; 95% intervals) and leads of oscillatory modes\n")
    for _, r in E.iterrows():
        names = r.state.split(",")
        parts = [f"{v} {r[f'{v}_inphase']:+.2f} [{r[f'{v}_inphase_lo']:+.2f}, {r[f'{v}_inphase_hi']:+.2f}], amp {r[f'{v}_amp']:.2f}, phase {r[f'{v}_phase_deg']:+.0f} deg"
                 + (f", {'anti-phase, ' if r[f'{v}_antiphase'] else ''}lead {r[f'{v}_lead_months']:+.1f} mo" if r.oscillatory else "") for v in names]
        extra = ""
        if "V1_V2_opposite_sign" in r and pd.notna(r.get("V1_V2_opposite_sign")):
            extra = f"; V1/V2 opposite: {bool(r.V1_V2_opposite_sign)} (boot {100 * r.boot_frac_V1_V2_opposite:.0f}%)"
        L.append(f"- {r.variant} {r.model} mode {r['mode']}{' (ENSO)' if r.enso_mode else ''}: " + "; ".join(parts) + extra)
    L.append("\n## Model B ENSO mode: what the sum keeps of V1 (physical units)\n")
    for _, r in E[(E.model == "B") & E.enso_mode].iterrows():
        L.append(f"- {r.variant}: V2 removes {100 * r.cancel_inphase:.0f}% [{100 * r.cancel_inphase_lo:.0f}, {100 * r.cancel_inphase_hi:.0f}] "
                 f"of V1's same-time (in-phase) signal; V2 changes V1's leading (quadrature) part by {100 * r.quad_ratio:+.0f}% "
                 f"[{100 * r.quad_ratio_lo:+.0f}, {100 * r.quad_ratio_hi:+.0f}]; phase of V1+V2 implied by B {r.sum_phase_deg:+.0f} deg "
                 f"[{r.sum_phase_deg_lo:+.0f}, {r.sum_phase_deg_hi:+.0f}]")
    for _, r in E[(E.model == "A") & E.enso_mode].iterrows():
        L.append(f"- {r.variant}: model A, phase of V1+V2 {r.Vsum_phase_deg:+.0f} deg")
    L.append("\n## Noise covariance Q as correlations (95% intervals over resamples with Q positive definite)\n")
    L.append(md(Q, ".2f"))
    L.append("\n## Forecast skill (cross-validated)\n")
    L.append(md(S, ".3f"))
    L.append("\n## Paired forecast differences (95% year bootstrap)\n")
    L.append(md(D, ".3f"))
    open(f"{OUT}/lim_key_numbers.md", "w").write("\n".join(L) + "\n")


# ============================================================================= STAGE 2
# Same LIM, same tau0 (3 months, chosen in stage 1), same preprocessing (anomalies, linear detrending, standardisation) and
# the same year-block bootstrap (seed 0, so every run uses the same resampled years), applied to:
#   * the paper's fixed-depth control: mean temperature of 0-50 m and 50-150 m over the box (cos(lat)-weighted, equal level
#     weights; results/07_additional_analyses/monthly_band_quantities.csv, built by build_cache.py).  Model B_fd =
#     (N34, T_0-50, T_50-150); model A_fd = (N34, T_0-150) with T_0-150 = (50 T_0-50 + 100 T_50-150) / 150, the
#     thickness-weighted mean (proportional to 0-150 m heat content).  The same-time "cancellation" uses the thickness
#     weights 50 and 100 m, the analogue of adding the two volumes;
#   * EN4 (EN.4.2.2 g10) with the 26 C boundary;
#   * GODAS with the layer boundary b = 25 and 27 C: V1(b) = b <= T < 32 C, V2(b) = b - 2 <= T < b (the paper's definition).
# The EN4 and 25/27 C volumes use the classification of analysis/01_volumes_composites/compute_timeseries.py (the code that
# made the saved 26 C series): cell volume dz R^2 cos(phi) dphi dtheta from np.gradient of the native level depths, lat and lon,
# level-centre classification, upper 250 m, 5S-5N, 150E-80W; temperature is read by load() of
# analysis/08_en4_check/en4_mechanism_check.py.  The same function must reproduce the saved GODAS 26 C series (checked).
# Nino 3.4 is the same NOAA index in every run.
TAU0_STAGE2 = 3


def layer_volume_series(product, bounds):
    """Monthly V1(b), V2(b) in 1e6 km^3 for each boundary b; cached in results/09_lim/layer_series_<product>.csv."""
    cache = f"{OUT}/layer_series_{product}.csv"
    want = [f"{k}_{b}" for b in bounds for k in ("V1", "V2")]
    if _os.path.exists(cache):
        c = pd.read_csv(cache, parse_dates=["time"])
        if all(w in c for w in want):
            return c
    _sys.path.insert(0, f"{ANALYSIS}/08_en4_check")
    from en4_mechanism_check import load  # noqa: E402  (reads GODAS_DIR / EN4_DIR)

    Tall, lat, lon, depth, time = load(product)
    R = 6371000.0
    A = (R**2 * np.cos(np.deg2rad(lat)).reshape(-1, 1) * np.deg2rad(np.gradient(lat)).reshape(-1, 1)
         * np.deg2rad(np.gradient(lon)).reshape(1, -1))
    V = np.gradient(depth).reshape(-1, 1, 1) * A[None]  # cell volume (m^3)
    rows = []
    for t in range(len(time)):
        Tt = Tall[t]
        row = {"time": pd.Timestamp(time[t]).to_period("M").to_timestamp()}  # month start (EN4 stamps mid-month)
        for b in bounds:
            row[f"V1_{b}"] = (((Tt >= b) & (Tt < 32)) * V).sum() / 1e15  # V1(b) = b <= T < 32 C
            row[f"V2_{b}"] = (((Tt >= b - 2) & (Tt < b)) * V).sum() / 1e15  # V2(b) = b-2 <= T < b
        rows.append(row)
    c = pd.DataFrame(rows)
    c.to_csv(cache, index=False, float_format="%.10g")
    return c


def check_godas_26(c):
    """The recomputed GODAS 26 C series must equal the saved series (results/01_volumes_composites/monthly_timeseries.csv)."""
    s = load_volumes()[["time", "V1", "V2"]].merge(c[["time", "V1_26", "V2_26"]], on="time")
    e1 = np.max(np.abs(s.V1 / 1e15 - s.V1_26) / (s.V1 / 1e15))
    e2 = np.max(np.abs(s.V2 / 1e15 - s.V2_26) / (s.V2 / 1e15))
    assert len(s) == 528 and e1 < 1e-6 and e2 < 1e-6, (len(s), e1, e2)
    return float(max(e1, e2))


def anomalies(v, cols, detrend_on=True):
    """Departure from the 1980-2023 mean of each calendar month, then linear detrending (as prepare())."""
    d = pd.DataFrame({"time": v.time})
    for c in cols:
        d[c] = v[c] - v.groupby(v.time.dt.month)[c].transform("mean")
        if detrend_on:
            d[c] = detrend(d[c].values, type="linear")
    return d.reset_index(drop=True)


def stage2_runs():
    n34 = load_sst("Nino3.4").rename(columns={"SST": "N34"})
    runs = []
    v = load_volumes()[["time", "V1", "V2"]].copy()
    v[["V1", "V2"]] = v[["V1", "V2"]] / 1e15
    v = v.merge(n34, on="time")
    v["Vsum"] = v.V1 + v.V2
    runs.append(dict(run="GODAS 26 C (stage 1 main)", dataset="GODAS", data=v, l1="V1", l2="V2", lsum="Vsum", w=(1.0, 1.0)))
    f = pd.read_csv(f"{RESULTS}/07_additional_analyses/monthly_band_quantities.csv", parse_dates=["time"])
    f = f[["time", "T050_box", "T50150_box"]].rename(columns={"T050_box": "T050", "T50150_box": "T50150"}).merge(n34, on="time")
    f["T0150"] = (50 * f.T050 + 100 * f.T50150) / 150
    runs.append(dict(run="GODAS fixed depth 0-50 / 50-150 m", dataset="GODAS", data=f, l1="T050", l2="T50150",
                     lsum="T0150", w=(50.0, 100.0)))
    en = layer_volume_series("EN4", [26]).merge(n34, on="time")
    en = en.rename(columns={"V1_26": "V1", "V2_26": "V2"})
    en["Vsum"] = en.V1 + en.V2
    runs.append(dict(run="EN4 26 C", dataset="EN4", data=en, l1="V1", l2="V2", lsum="Vsum", w=(1.0, 1.0)))
    g = layer_volume_series("GODAS", [25, 26, 27])
    err = check_godas_26(g)
    g = g.merge(n34, on="time")
    for b in (25, 27):
        gb = g[["time", "N34", f"V1_{b}", f"V2_{b}"]].rename(columns={f"V1_{b}": "V1", f"V2_{b}": "V2"})
        gb["Vsum"] = gb.V1 + gb.V2
        runs.append(dict(run=f"GODAS {b} C", dataset="GODAS", data=gb, l1="V1", l2="V2", lsum="Vsum", w=(1.0, 1.0)))
    for r in runs:
        assert len(r["data"]) == 528, (r["run"], len(r["data"]))
    return runs, err


def stage2():
    runs, err26 = stage2_runs()
    E_all, Q_all, TT_all = [], [], []
    for r in runs:
        cols = ["N34", r["l1"], r["l2"], r["lsum"]]
        z, sig = standardise(anomalies(r["data"], cols), cols)
        models = {"A": ["N34", r["lsum"]], "B": ["N34", r["l1"], r["l2"]]}
        TT, _, _ = tau_test(z, r["run"], models)
        E, Q = eigen_with_bootstrap(z, sig, r["run"], TAU0_STAGE2, models=models,
                                    split=("B", r["l1"], r["l2"], r["w"][0], r["w"][1]), dataset=r["dataset"])
        E["layer1"], E["layer2"], E["layer_sum"] = r["l1"], r["l2"], r["lsum"]
        TT["layer1"], TT["layer2"] = r["l1"], r["l2"]
        E_all.append(E)
        Q_all.append(Q)
        TT_all.append(TT)
    E, Q, TT = (pd.concat(x, ignore_index=True) for x in (E_all, Q_all, TT_all))
    E.to_csv(f"{OUT}/lim_stage2_eigen_summary.csv", index=False, float_format="%.5g")
    Q.to_csv(f"{OUT}/lim_stage2_noise_corr.csv", index=False, float_format="%.4g")
    TT.to_csv(f"{OUT}/lim_stage2_tau_test.csv", index=False, float_format="%.5g")
    C = stage2_table(E, TT, runs)
    C.to_csv(f"{OUT}/lim_stage2_comparison.csv", index=False, float_format="%.4g")
    fig_stage2(E, runs)
    stage2_key_numbers(C, TT, Q, err26)
    print(f"stage 2 done (tau0 = {TAU0_STAGE2}); GODAS 26 C recomputation matches the saved series to {err26:.1e}")


def stage2_table(E, TT, runs):
    rows = []
    for r in runs:
        e = E[E.variant == r["run"]]
        b = e[(e.model == "B") & e.enso_mode].iloc[0]
        a = e[(e.model == "A") & e.enso_mode].iloc[0]
        fast = e[(e.model == "B") & ~e.enso_mode.astype(bool)]
        l1, l2 = r["l1"], r["l2"]
        tb = TT[(TT.variant == r["run"]) & (TT.model == "B")].drop_duplicates("tau0")
        te = TT[(TT.variant == r["run"]) & (TT.model == "B") & TT.enso_mode.astype(bool)]
        rows.append(dict(
            run=r["run"], layer1=l1, layer2=l2,
            B_osc=bool(b.oscillatory), B_period_yr=b.period_months / 12, B_period_lo=b.period_lo / 12, B_period_hi=b.period_hi / 12,
            B_frac_osc=b.boot_frac_oscillatory, B_decay=b.decay_months, B_decay_lo=b.decay_lo, B_decay_hi=b.decay_hi,
            L1_inphase=b[f"{l1}_inphase"], L1_lo=b[f"{l1}_inphase_lo"], L1_hi=b[f"{l1}_inphase_hi"], L1_phase=b[f"{l1}_phase_deg"],
            L1_lead=b.get(f"{l1}_lead_months", np.nan),
            L2_inphase=b[f"{l2}_inphase"], L2_lo=b[f"{l2}_inphase_lo"], L2_hi=b[f"{l2}_inphase_hi"], L2_phase=b[f"{l2}_phase_deg"],
            L2_lead=b.get(f"{l2}_lead_months", np.nan), L2_antiphase=b.get(f"{l2}_antiphase", np.nan),
            opposite=bool(b.V1_V2_opposite_sign), boot_frac_opposite=b.boot_frac_V1_V2_opposite,
            cancel=b.cancel_inphase, cancel_lo=b.cancel_inphase_lo, cancel_hi=b.cancel_inphase_hi,
            quad_ratio=b.quad_ratio, quad_lo=b.quad_ratio_lo, quad_hi=b.quad_ratio_hi,
            sum_phase_B=b.sum_phase_deg, sum_phase_B_lo=b.sum_phase_deg_lo, sum_phase_B_hi=b.sum_phase_deg_hi,
            sum_phase_A=a[f"{r['lsum']}_phase_deg"], A_period_yr=a.period_months / 12,
            B_fast_decay=fast.decay_months.iloc[0] if len(fast) else np.nan,
            B_share_fit_invalid=b.boot_n_logm_complex / NBOOT, B_share_Q_not_pd=b.boot_n_Q_not_pd / NBOOT,
            A_share_fit_invalid=a.boot_n_logm_complex / NBOOT, A_share_Q_not_pd=a.boot_n_Q_not_pd / NBOOT,
            B_cond_C0=b.cond_C0,
            B_tau0_valid=",".join(str(int(t)) for t in tb.tau0[tb.logm_real.astype(bool) & tb.Q_pos_def.astype(bool)]),
            B_enso_period_range_yr=f"{te.period_months.min() / 12:.2f}-{te.period_months.max() / 12:.2f}",
            B_enso_decay_range=f"{te.decay_months.min():.1f}-{te.decay_months.max():.1f}"))
    return pd.DataFrame(rows)


def fig_stage2(E, runs):
    n = len(runs)
    fig, axs = plt.subplots(1, n, figsize=(2.0 * n, 3.4), sharey=True)
    lab = {"N34": "N34", "V1": "V1", "V2": "V2", "T050": "0–50 m", "T50150": "50–150 m"}
    col = {"N34": BLACK, "V1": V1C, "V2": V2LINE, "T050": "#b07aa1", "T50150": "#7f6a99"}
    for ax, r in zip(axs, runs):
        b = E[(E.variant == r["run"]) & (E.model == "B") & E.enso_mode.astype(bool)].iloc[0]
        names = ["N34", r["l1"], r["l2"]]
        val = np.array([b[f"{v}_inphase"] for v in names])
        lo = np.array([b[f"{v}_inphase_lo"] for v in names])
        hi = np.array([b[f"{v}_inphase_hi"] for v in names])
        x = np.arange(3)
        ax.bar(x, val, color=[col[v] for v in names], width=0.6, edgecolor="white", lw=1)
        ax.errorbar(x, val, yerr=[val - lo, hi - val], fmt="none", color="#333", capsize=3, lw=1)
        ax.axhline(0, color="#999", lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels([lab[v] for v in names], fontsize=8)
        name = r["run"].replace(" (stage 1 main)", " (main)").replace("GODAS fixed depth 0-50 / 50-150 m", "GODAS fixed depth")
        c, lo_, hi_ = 100 * b.cancel_inphase, 100 * b.cancel_inphase_lo, 100 * b.cancel_inphase_hi
        note = (f"sum cancels {c:.0f}% [{lo_:.0f}, {hi_:.0f}]" if c > 0 else
                f"no cancellation:\nlayer 2 adds {-c:.0f}% [{-hi_:.0f}, {-lo_:.0f}]")
        ax.set_title(f"{name}\n{note}", fontsize=8.2)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("in-phase loading on the ENSO mode\n(N34 = +1 reference)")
    axs[0].set_ylim(-1.15, 1.15)
    fig.suptitle(f"Model B ENSO-mode loadings across runs (τ0 = {TAU0_STAGE2} months; 95% year-block bootstrap)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_lim_stage2_loadings.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def stage2_key_numbers(C, TT, Q, err26):
    cols = ["variant", "tau0", "mode", "enso_mode", "decay_months", "period_months", "logm_real", "Q_pos_def", "cond_C0",
            "recon_err_mean"]
    L = ["# LIM stage 2 key numbers (generated by wwv_lim.py)\n",
         f"tau0 = {TAU0_STAGE2} months in every run; detrended anomalies; 2000 year-block resamples (seed 0, same years in every run).",
         f"Recomputed GODAS 26 C volumes match the saved series to a relative difference of {err26:.1e}.\n",
         "## Comparison (model B ENSO mode unless stated)\n", md(C, ".3g"),
         "\n## Tau test, model B, all runs\n", md(TT[TT.model == "B"][cols], ".3g"),
         "\n## Tau test, model A, all runs\n", md(TT[TT.model == "A"][cols], ".3g"),
         "\n## Noise correlations (95% intervals over resamples with Q positive definite)\n", md(Q, ".2f")]
    open(f"{OUT}/lim_stage2_key_numbers.md", "w").write("\n".join(L) + "\n")


# ----------------------------------------------------------------------------- main
def main():
    which = _sys.argv[1] if len(_sys.argv) > 1 else "all"
    if which in ("all", "stage1"):
        stage1()
    if which in ("all", "stage2"):
        apply_style()
        stage2()


def stage1():
    apply_style()
    TT_all, REC_all, E_all, Q_all = [], [], [], []
    fits_main = None
    for vname, opt in VARIANTS.items():
        d = prepare(opt["detrend"], opt["smooth"])
        z, sig = standardise(d)
        TT, REC, fits = tau_test(z, vname)
        TT_all.append(TT)
        REC_all.append(REC)
        if vname == "detrended":
            fits_main, sig_main, z_main = fits, sig, z
            tau0, why = choose_tau0(fits)
        E, Q = eigen_with_bootstrap(z, sig, vname, tau0)  # every variant at the tau0 chosen for the main run
        E_all.append(E)
        Q_all.append(Q)
    TT, REC, E, Q = (pd.concat(x, ignore_index=True) for x in (TT_all, REC_all, E_all, Q_all))
    S, D = forecasts(z_main, sig_main, tau0)
    TT.to_csv(f"{OUT}/lim_tau_test.csv", index=False, float_format="%.5g")
    REC.to_csv(f"{OUT}/lim_recon_error.csv", index=False, float_format="%.5g")
    E.to_csv(f"{OUT}/lim_eigen_summary.csv", index=False, float_format="%.5g")
    Q.to_csv(f"{OUT}/lim_noise_corr.csv", index=False, float_format="%.4g")
    S.to_csv(f"{OUT}/lim_forecast_skill.csv", index=False, float_format="%.4g")
    D.to_csv(f"{OUT}/lim_forecast_diff.csv", index=False, float_format="%.4g")
    pd.DataFrame([dict(variable=k, sigma=v, units=UNITS[k]) for k, v in sig_main.items()]).to_csv(
        f"{OUT}/lim_scale_factors.csv", index=False, float_format="%.5g")
    fig_eigen(E)
    fig_loadings(E)
    fig_tau(TT, tau0)
    fig_skill(S)
    key_numbers(E, TT, Q, S, D, tau0, why, sig_main)
    print(f"tau0 = {tau0} ({why}); outputs in {OUT}")


if __name__ == "__main__":
    main()
