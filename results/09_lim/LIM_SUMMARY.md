# LIM analysis: summary (stages 1 and 2)

This summary is written by hand. Every number in it comes from `lim_key_numbers.md` (stage 1), `lim_stage2_key_numbers.md` (stage 2) and the CSV files in this folder.

**Reproduce:** run `analysis/09_lim/wwv_lim.py` (`all`, `stage1` or `stage2`). The first stage 2 run needs `GODAS_DIR`, because it reads GODAS to build the 25/27 °C series; the series are then cached in `layer_series_*.csv`.

**Nothing in the paper, or in any existing script or result, has been changed.**

**Decisions after the stage 1 review:**
- the fast mode of model B and the forecast results stay out of any paper text;
- the τ0 fallback is reported;
- τ0 = 3 months is used in every run.

## Method in brief
- **Models.** A linear inverse model, dx/dt = Lx + noise, fitted to monthly anomalies (the paper's definition: departure from the 1980–2023 calendar-month mean, then linearly detrended), with each variable standardized:
  - **A:** Niño 3.4 with the summed layer (x = (N34, layer 1 + layer 2));
  - **B:** Niño 3.4 with the two layers (x = (N34, layer 1, layer 2)).
- **Fit.** L = logm(C(τ0) C(0)⁻¹)/τ0.
- **Checks:**
  - the noise covariance Q = −(L C(0) + C(0) Lᵀ) must be positive definite;
  - logm must be real.
- **ENSO mode.** The slowest oscillatory eigenmode of L.
- **Loadings.** Each eigenvector is rotated so that N34 is real and positive.
  - The *in-phase* loading is the part of the variable at the same time as N34.
  - The *phase* tells whether the variable leads N34.
- **Bootstrap.** 2000 resamples of whole calendar years. The seed is fixed, so every run uses the same resampled years. "Opposite signs in x% of resamples" is counted over the resamples with a valid fit (for the main run, 1891 of 2000).
- **Same-time cancellation** (model B's ENSO mode, in physical units). This is the share of layer 1's same-time signal that layer 2 removes when the two are added. Volumes are added directly. The fixed-depth layers are combined with thickness weights (50 m and 100 m), the analogue of adding heat content.

### τ0
No τ0 passed the stability rule fixed in advance. The fast mode of model B changes too much between τ0 = 1, 2 and 3, and model B's logm is not real for τ0 ≥ 4. The declared fallback chose **τ0 = 3 months**: among the τ0 at which A and B are both valid (1–3), it is the one that best reproduces the observed lag covariances. All runs use it.

## Stage 1 (GODAS, 26 °C): results

**H1 (model A has a slow oscillatory recharge mode): supported.**
- Period 43 months, 95% interval 37–52 (3.6 years, 3.1–4.3); e-folding time 16 months (11–26).
- V1+V2 leads N34 by 64° of the cycle, about 7.7 months.

**H2 (model B adds a fast mode with V2 and N34 opposite): not supported as stated.**
- B's fast mode (1.2 months) is an exchange between V1 and V2 with almost no N34 loading (−0.05).
- It depends on τ0, so it is not used further.

**ENSO mode of model B:**
- V1 has a same-time loading of +0.71 (0.53 to 0.81) and leads N34 by 5.1 months.
- V2 has a same-time loading of −0.89 (−0.98 to −0.79) and is nearly anti-phase with N34: its minimum comes about 1.6 months after the N34 peak.
- The signs are opposite in 100% of resamples.

**H3 (the V2 signal cancels in the sum): supported.**
- Adding the layers cancels **50% (41–68%)** of V1's same-time signal.
- V2 reinforces V1's leading part slightly (+12%, +4 to +21%).
- The phase of the sum implied by B (+66°) matches model A's own (+64°).

The stage 1 sensitivity runs (no detrending, 3-month running mean) agree.

## Stage 2: fixed-depth control, EN4, and the 25/27 °C boundaries (τ0 = 3 in all)
**Inputs:**
- **Fixed-depth control:** the paper's own layers, the mean temperature of 0–50 m and of 50–150 m over the box (`monthly_band_quantities.csv`).
- **EN4 and the 25/27 °C layers:** computed with the classification code that made the saved 26 °C series, so only the dataset or the boundary changes. That function reproduces the saved GODAS 26 °C series to a relative difference of 2×10⁻⁷.
- **Niño 3.4:** the same NOAA index in every run.

### Comparison of all runs (model B, ENSO mode)

| Run | Period, yr (95%) | Layer 1 same-time loading (lead) | Layer 2 same-time loading (timing) | Opposite signs in resamples | Same-time cancellation in the sum (95%) |
|---|---|---|---|---|---|
| GODAS 26 °C (main) | 3.4 (3.0–4.2) | V1 +0.71 (0.53, 0.81); leads 5.1 mo | V2 −0.89 (−0.98, −0.79); anti-phase, lags 1.6 mo | 100% | **50%** (41–68) |
| GODAS fixed depth, 0–50 / 50–150 m | 3.9 (3.1–5.7) | 0–50 m +0.92 (0.77, 0.99); leads 1.6 mo | 50–150 m **+0.48** (0.18, 0.66); leads 7.3 mo | **0.4%** (8 of 2000) | **none**: the deep layer *adds* 106% (45–139) |
| EN4 26 °C | 3.5 (3.0–4.1) | V1 +0.66 (0.50, 0.78); leads 5.6 mo | V2 −0.82 (−0.94, −0.70); anti-phase, lags 1.3 mo | 100% | **42%** (34–57) |
| GODAS 25 °C | 3.4 (2.8–4.1) | V1 +0.54 (0.32, 0.69); leads 6.4 mo | V2 −0.81 (−0.95, −0.66); anti-phase, 0.1 mo | 99.85% (3 of 2000 not) | **44%** (33–68) |
| GODAS 27 °C | 3.7 (3.2–4.6) | V1 +0.87 (0.66, 0.92); leads 3.6 mo | V2 −0.86 (−0.92, −0.71); anti-phase, lags 3.7 mo | 100% | **50%** (40–69) |

### Further columns

| Run | Layer 2 change to layer 1's leading part | Phase of the sum: implied by B / model A | A period, yr | Fit not valid (logm not real) | Q not positive definite | cond C(0), B | τ0 at which B is valid | B ENSO period over τ0 = 1–6, yr |
|---|---|---|---|---|---|---|---|---|
| GODAS 26 °C (main) | +12% (4–21) | +66° / +64° | 3.6 | 5.4% | 24.8% | 15.3 | 1–3 | 3.20–3.65 |
| GODAS fixed depth | +729% (437–1454) | +41° / +40° | 4.1 | 0.0% | 5.2% | 66.3 | 1–6 | 3.44–3.87 |
| EN4 26 °C | +8% (0–16) | +64° / +64° | 3.6 | 6.8% | 20.2% | 11.3 | 1–3 | 3.30–3.68 |
| GODAS 25 °C | 0% (−8 to +7) | +70° / +67° | 3.5 | 0.0% | 15.2% | 9.5 | 1–5 | 3.12–3.63 |
| GODAS 27 °C | +52% (32–75) | +60° / +59° | 3.8 | 15.8% | 21.1% | 21.5 | 1–3 | 3.43–3.75 |

**How to read these columns:**
- The shares in "Fit not valid" and "Q not positive definite" are out of all 2000 resamples. For model A:
  - its fit is valid in every resample of every run;
  - Q is not positive definite in 2–11% of resamples;
  - it is valid at every τ0 from 1 to 6 in every run.
- **The main run's numbers match stage 1.** Stage 1 reported Q as positive definite in 74% of the *valid* fits; that is the same 24.8% of all resamples.
- The tau tests for both models in every run are in `lim_stage2_tau_test.csv` and `lim_stage2_key_numbers.md`.

### What stage 2 shows

1. **The opposite loadings come from splitting by temperature class, not from layer geometry.**
   - With the paper's fixed-depth layers in place of V1 and V2, model B keeps an ENSO mode of similar period (3.9 years). Both depth layers load *positively*, with opposite signs in only **0.4%** of resamples (8 of 2000).
   - The 50–150 m layer carries the recharge-like lead (7.3 months). It adds to the 0–50 m layer's same-time signal rather than cancelling it.
   - The noise correlations show the same contrast. The random forcing of the two depth layers is positively correlated (+0.70, 0.53 to 0.83), whereas that of V1 and V2 is negatively correlated in every temperature-class run (−0.58 to −0.69).
   - So the anti-phase and the cancellation appear only when the water is divided by temperature.

2. **The result holds in EN4.** V1 and V2 again have opposite signs in 100% of resamples.
   - V1 leads N34 by 5.6 months, and V2 is nearly anti-phase with it (lag 1.3 months).
   - The cancellation is 42% (34–57%), against 50% in GODAS, and the two intervals overlap.
   - The period is 3.5 years.

3. **The result holds at the 25 °C and 27 °C boundaries.**
   - The signs are opposite in 99.85% of resamples at 25 °C and in 100% of the valid resamples at 27 °C, and the cancellation is 44% (33–68%) and 50% (40–69%).
   - What changes with the boundary is timing:
     - At 25 °C, V2 (23–25 °C) is almost exactly anti-phase with N34, and it doesn't change V1's leading part.
     - At 27 °C, V2 (25–27 °C) lags N34 by 3.7 months and adds 52% to V1's leading part. Part of the 25–27 °C class behaves like the warm layer.
   - In both cases, the sum still loses about half of the warm layer's same-time signal.

## Caveats
- **Short record.** The record is 44 years, with about 15 El Niño and 16 La Niña events, and the intervals on periods and decay times are wide.
- **The τ0 rule failed.** It failed because of B's fast mode. τ0 = 3 comes from the declared fallback.
  - Model B is valid only for τ0 ≤ 3 at 26 °C, in EN4 and at 27 °C, and for τ0 ≤ 5 at 25 °C.
  - B's ENSO period drifts with τ0 by about 0.4–0.5 years in every run.
- **Model B with temperature classes is less robust than model A:**
  - its fit is not valid in 5–16% of resamples (0% at 25 °C);
  - Q is not positive definite in 15–25%;
  - its C(0) is worse conditioned (9.5–21.5, against about 3.6 for A).
- **The fixed-depth model is well behaved but strongly collinear.** Its fit is valid at every τ0 and Q is positive definite in 95% of resamples, but cond C(0) = 66, because the two depth layers are strongly correlated with each other and with N34.
- **The cancellation and phase measures were added after the stage 1 loadings were inspected.** They are arithmetic on the ENSO mode and were then applied unchanged to every stage 2 run. No τ0, data or model choice was changed.
- **What the fixed-depth control shows, and what it doesn't.**
  - It shows that the anti-phase belongs to the temperature-class split.
  - Some opposite-signed behavior is expected by construction once volume is split at an isotherm: water that warms past 26 °C leaves V2 and enters V1. The paper already says so.
  - The LIM measures how large this is and when it happens. It does not, on its own, show *where* it happens; that is the paper's outcrop split.
- **The paper's circularity caution applies.** V2 contains the outcropping surface water cooler than 26 °C, so part of its anti-phase loading with Niño 3.4 is built into the definitions.
- **No seasonality.** A LIM is stationary, so it ignores ENSO's seasonal phase-locking.

## Files
**Stage 1:**
- `lim_eigen_summary.csv`, `lim_tau_test.csv`, `lim_recon_error.csv`, `lim_noise_corr.csv`, `lim_forecast_skill.csv`, `lim_forecast_diff.csv`, `lim_scale_factors.csv`, `lim_key_numbers.md`.
- Figures: `fig_lim_eigen.png`, `fig_lim_loadings.png`, `fig_lim_tau_test.png`, `fig_lim_forecast_skill.png`.

**Stage 2:**
- `lim_stage2_comparison.csv` (the tables above), `lim_stage2_eigen_summary.csv`, `lim_stage2_tau_test.csv`, `lim_stage2_noise_corr.csv`, `lim_stage2_key_numbers.md`.
- Series: `layer_series_GODAS.csv` (V1, V2 at 25, 26 and 27 °C) and `layer_series_EN4.csv` (26 °C).
- Figure: `fig_lim_stage2_loadings.png`.
