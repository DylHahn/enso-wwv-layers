# Task 4 — lead-lag analysis: summary

Scope: per `enso_revision_plan.md` Task 4. Monthly anomalies (relative to
the 1980-2023 monthly climatology) for V1, V2, V_total (>=24°C, this
paper's own 150°E-80°W box), and conventional WWV (>=20°C, the literature's
120°E-80°W box, computed separately — confirmed wider than this paper's own
domain, per `results/audit.md`). Lagged correlation with Nino 3.4 anomaly,
lags -12 to +12 months (positive lag = volume leads), with 95% significance
via effective sample size (Chelton 1983: `N_eff = N(1-r1x*r1y)/(1+r1x*r1y)`,
using each series' own lag-1 autocorrelation).

## Lag correlation results

Two numbers matter here and shouldn't be conflated: the **global best |r|**
(whichever lag, leading or lagging) and the **best leading correlation**
(restricted to positive lag — "does this volume predict Nino 3.4 ahead of
time," the question the literature benchmarks actually address). Full
curves in `lagcorr_{V1,V2,V_total24,WWV_conventional}.csv`,
`lag_correlation_all.png`.

| Series | Global best r (lag) | Best **leading** r (lag>0) |
|---|---|---|
| V1 (>=26°C) | +0.824 (lag +1) | +0.824 (lag +1) |
| V2 (24-26°C) | −0.828 (lag −2, i.e. lags Nino3.4) | −0.665 (lag +1) |
| V_total (>=24°C) | +0.709 (lag +3) | +0.709 (lag +3) |
| Conventional WWV (>=20°C, 120°E-80°W) | −0.548 (lag −8, lags) | **+0.524 (lag +5)** |

All values in the table are statistically significant at 95% (effective
n~26-46 depending on lag, due to strong autocorrelation in these monthly
series — nominal n=516-528 drastically overstates independent information).

## Does either layer lead Nino 3.4 better or earlier than conventional WWV?

**V_total (>=24°C) leads by 3 months at r=0.709 — closely matching Clarke &
Zhang's (2019) D20 benchmark (3-month lead, r=0.72)**, and meaningfully
**better** than conventional WWV's own leading correlation computed here
(5-month lead, r=0.524). V1 alone shows the single strongest correlation of
any series (r=0.824) but at only a 1-month lead — a much shorter lead than
the literature's WWV framing, and plausibly a near-contemporaneous
relationship rather than a genuine precursor signal (V1, defined as T>=26°C
volume, is almost mechanically tied to SST itself at short lag, similar in
spirit to the SST-circularity concern raised in Task 2 — flagged as a
caveat, not stated as a clean "better" result). V2 does not lead at all; its
strongest relationship is at lag −2 (V2 lags Nino 3.4).

**Honest discrepancy worth flagging**: conventional WWV's best leading
correlation here (5mo, r=0.524) has the right lag timing relative to the
literature (between Singh & Delcroix's 6-month lead and Clarke & Zhang's
4-month lead) but a **noticeably weaker correlation magnitude** than either
benchmark (0.66-0.71 in the literature vs. 0.524 here). Possible reasons not
resolved here: different study periods, reanalysis product differences, or
methodological differences (the literature often uses D20 — isotherm depth
— rather than an integrated volume anomaly; these are related but not
identical quantities). This should be stated as a limitation if this result
goes in the paper, not presented as a clean reproduction of the literature.

**Bottom line**: this paper's own V_total (>=24°C, narrower 150°E-80°W box)
leads Nino 3.4 about as well as the literature's D20 benchmark, and better
than this paper's own computation of conventional WWV over the literature's
wider box. That's a genuinely interesting result for the paper, but V1's
very short (1-month) lead should not be oversold as a "better precursor"
finding given the likely near-contemporaneous/definitional relationship
between V1 and SST.

## Phase diagram (`phase_diagram.png`)

Composite ENSO-cycle trajectories (months −12 to +11 relative to each
event's peak January, averaged separately across all El Nino and all La
Nina seasons) in (Nino 3.4, V1) and (Nino 3.4, V2) space, comparable to
Clarke & Zhang's (2019) phase-diagram figure.

**Both panels show clear loops, not straight lines or random scatter** —
qualitatively consistent with a genuine lead-lag/hysteresis relationship
rather than simple contemporaneous covariation. Visually, both the El Nino
and La Nina composite loops in both panels **rotate clockwise**: in (Nino
3.4, V1) space, the approach to the El Nino peak takes a path through lower
Nino 3.4 values (V1 rising first), while the decline from peak retraces at
higher Nino 3.4 values (V1 falling first) — consistent with the classic
recharge-discharge asymmetry and with Clarke & Zhang's reported clockwise
rotation. This is a qualitative, visual read of the composite, not a
separately computed rotation statistic.

## Follow-ups (requested after the initial pass)

### 1. Fair comparison: box choice x threshold choice, plus D20

The original comparison mixed two things at once (box AND threshold
differed between "V_total" and "conventional WWV"). Isolated properly —
V20 and V24, each over both boxes (`lag_correlation_fair_comparison.png`):

| Series | Best leading r | Lag |
|---|---|---|
| V20, 150°E-80°W | 0.663 | +3 |
| V24, 150°E-80°W (=V_total, main result above) | **0.709** | +3 |
| V20, 120°E-80°W (=conventional WWV) | 0.524 | +5 |
| V24, 120°E-80°W | 0.540 | +4 |
| D20 (isotherm depth), 120°E-80°W | 0.526 | +5 |

**The box choice matters far more than the threshold choice.** Both
thresholds (20°C, 24°C) score clearly higher on the 150°E-80°W box than on
the 120°E-80°W box (0.66-0.71 vs 0.52-0.54) — the narrower box this paper
actually uses outperforms the literature's conventional box regardless of
which isotherm you pick. Within each box, 24°C edges out 20°C slightly.

**D20 at exactly the Clarke & Zhang benchmark lag (3 months): r=0.477**,
well short of their reported 0.72 — D20's own best lead in this dataset is
actually 5 months (r=0.526), two months later than C&Z found. This is a
genuine, unresolved discrepancy with the literature (different study
period, reanalysis product, or methodological details could all
contribute) and should be reported as a limitation, not smoothed over.

### 2. Is the V_total vs. conventional-WWV difference significant?

Block bootstrap (1000 resamples, 12-month blocks, preserving
autocorrelation structure) on the specific comparison V24_150°E@lag+3
(r=0.709) vs. V20_120°E@lag+5 (r=0.524):

**Observed difference = +0.185, 95% CI [+0.150, +0.299], p < 0.001.**
The improvement from using this paper's own box is statistically robust,
not a fluke of a single point estimate.

### 3. Does volume information beat pure persistence?

Regression of Nino3.4(t+tau) on [Nino3.4(t), volume(t)] for tau=3,6,9
months, for all 5 series (`beat_persistence.csv`):

| tau | Best series (by partial r) | Partial r | R² gain over persistence |
|---|---|---|---|
| 3 | V20, 150°E-80°W | 0.547 | +0.111 (0.628 -> 0.739) |
| 6 | V20, 150°E-80°W | 0.508 | +0.205 (0.207 -> 0.412) |
| 9 | V20, 150°E-80°W | 0.452 | +0.199 (0.024 -> 0.224) |

**Every series beats persistence at every horizon tested**, with partial
correlations of 0.40-0.55 and R² gains of 0.10-0.20. Interesting nuance:
**V20 (not V24) gives the best partial correlation/R² gain at every
horizon**, even though V24 (150°E box) had the single highest raw lag
correlation in the fair comparison above. These are different questions —
raw correlation with the future value vs. marginal contribution beyond
what persistence already explains — and they don't have to agree. Both are
real, reportable results; don't present only the more flattering one. As
persistence itself collapses at longer lead (R²: 0.63 -> 0.21 -> 0.02 for
tau=3,6,9), the volume/isotherm information becomes proportionally far more
valuable, even as its own raw partial correlation slowly declines.

### 4. Period split: 1980-1999 vs. 2000-2023

`period_split.csv` — all 5 series, best leading lag/r in each sub-period:

| Series | 1980-1999 | 2000-2023 |
|---|---|---|
| V20, 150°E-80°W | r=0.717 (lag+5) | r=0.641 (lag+3) |
| V24, 150°E-80°W | r=0.739 (lag+3) | r=0.707 (lag+2) |
| V20, 120°E-80°W | r=0.653 (lag+7) | r=0.416, **not significant** (lag+4) |
| V24, 120°E-80°W | r=0.641 (lag+6) | r=0.457, **not significant** (lag+3) |
| D20, 120°E-80°W | r=0.652 (lag+7) | r=0.420, **not significant** (lag+4) |

**The 120°E-80°W (conventional) series lose statistical significance
entirely in 2000-2023**, while the 150°E-80°W series remain significant
(though somewhat weaker) in both periods. Lead times also shorten in the
later period across the board (e.g. V20_120 drops from a 7-month to a
4-month best lead). This is directionally consistent with McPhaden (2012,
already cited in the paper) on a 21st-century shift in the WWV-ENSO
relationship. Caveat: splitting 44 years in half leaves only ~11-19
effective independent samples per period (autocorrelation), so these
sub-period results are lower power and should be presented as suggestive,
not conclusive, on their own.

## Files produced

- `results/task4_leadlag/compute_conventional_wwv.py`,
  `conventional_wwv_monthly.csv`
- `results/task4_leadlag/lead_lag_analysis.py`,
  `lagcorr_V1.csv`, `lagcorr_V2.csv`, `lagcorr_V_total24.csv`,
  `lagcorr_WWV_conventional.csv`, `lag_correlation_all.png`
- `results/task4_leadlag/phase_diagram.py`, `phase_diagram.png`,
  `composite_cycle_el_nino.csv`, `composite_cycle_la_nina.csv`
- `results/task4_leadlag/compute_box120_extras.py`, `box120_extras_monthly.csv`
- `results/task4_leadlag/followups.py` -- `lagcorr_V20_box150.csv`,
  `lagcorr_V24_box150.csv`, `lagcorr_V20_box120.csv`,
  `lagcorr_V24_box120.csv`, `lagcorr_D20_box120.csv`,
  `lag_correlation_fair_comparison.png`,
  `block_bootstrap_difference_test.csv`, `beat_persistence.csv`,
  `period_split.csv`
