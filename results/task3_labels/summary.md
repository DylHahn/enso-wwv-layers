# Task 3 — objective event labels and EP/CP typing: summary

Scope: per `enso_revision_plan.md` Task 3, items 3-5 added after the initial
pass, and a further round of fixes (sensitivity exclusion corrected to all
three borderline years, amplitude control, permutation test, factual
corrections) requested after that. ONI-based El Nino/La Nina/Neutral DJF
labels were already built as a Task 1 prerequisite.

## Method and a confirmed detail: anomalies, not raw SST

Following Ren & Jin (2011): `N_CT = N3 - alpha*N4` (Cold Tongue/EP index),
`N_WP = N4 - alpha*N3` (Warm Pool/CP index), `alpha = 0.4` when `N3*N4 > 0`
else 0. **N3 and N4 are Nino 3 and Nino 4 SST *anomalies*** (DJF-mean,
relative to the 1980-2023 monthly climatology per calendar month) —
confirmed directly: Nino 3 raw SST has mean ~26.0°C (std 1.26°C) while the
anomaly series has mean ~0 (std 0.88°C). Raw SST would have biased every
index toward Nino4 (warm pool) since raw Nino4 SST runs warmer than raw
Nino3 almost everywhere in the basin — confirmed not present here.

## Classification: sign-only, confirmed against the literature

All 5 literature-check years match under sign-only classification (no
ambiguity margin): 1997, 2015 -> EP; 2002, 2004, 2009 -> CP.

**Three years are borderline under Ren & Jin, ranked by |N_CT - N_WP|**:
2006 (0.018, classified EP), 2009 (0.019, CP), 2002 (0.034, CP) — clearly
separated from the next-closest case (2018 at 0.118, more than 3x larger).
All three are classified by sign and flagged as borderline; sensitivity
checks below exclude all three, not just 2002/2009.

Full table, all 16 El Nino seasons (`el_nino_ep_cp_table.csv`):

| Dec year | ONI | N3 | N4 | N_CT | N_WP | EP/CP |
|---|---|---|---|---|---|---|
| 1979 | 0.62 | 0.205 | 0.374 | 0.056 | 0.292 | CP |
| 1982 | 2.14 | 2.607 | 0.628 | 2.356 | −0.415 | EP |
| 1986 | 1.18 | 0.934 | 0.528 | 0.723 | 0.154 | EP |
| 1987 | 0.63 | 0.447 | 0.558 | 0.224 | 0.379 | CP |
| 1991 | 1.54 | 1.201 | 0.795 | 0.883 | 0.314 | EP |
| 1994 | 0.88 | 0.647 | 0.788 | 0.332 | 0.529 | CP |
| 1997 | 2.22 | 2.811 | 0.795 | 2.493 | −0.330 | EP |
| 2002 | 0.90 | 0.657 | 0.681 | 0.385 | 0.418 | **CP (borderline)** |
| 2004 | 0.62 | 0.294 | 0.771 | −0.014 | 0.654 | CP |
| 2006 | 0.62 | 0.644 | 0.631 | 0.392 | 0.374 | **EP (borderline)** |
| 2009 | 1.47 | 1.137 | 1.151 | 0.677 | 0.696 | **CP (borderline)** |
| 2014 | 0.73 | 0.391 | 0.741 | 0.094 | 0.585 | CP |
| 2015 | 2.50 | 2.344 | 1.405 | 1.782 | 0.467 | EP |
| 2018 | 0.99 | 0.867 | 0.951 | 0.487 | 0.604 | CP |
| 2019 | 0.71 | 0.334 | 0.975 | −0.056 | 0.841 | CP |
| 2023 | 1.84 | 2.041 | 1.316 | 1.515 | 0.499 | EP |

7 EP, 9 CP. **EP ONI ranges 0.62-2.50** (not 1.5-2.5 as an earlier draft of
this summary incorrectly stated — 2006 at ONI=0.62 and 1986 at ONI=1.18 are
both EP and both weak/moderate). CP ONI ranges 0.62-1.47. **Note for
awareness**: some other EP/CP classification schemes in the literature
describe 1991-92 as CP or mixed rather than clean EP; the Ren & Jin
sign-only method used here gives 1991 a comfortably clear EP classification
(N_CT=0.883 vs N_WP=0.314, gap=0.57, not a borderline case by this method)
— the discrepancy reflects differences between classification schemes, not
an error in this calculation.

## EP/CP scatter: do EP and CP occupy different (SST,V1)/(SST,V2) regions?

`ep_cp_scatter_nino3_nino4.png`. **Yes, clearly, in V2 especially**: the
strongest EP events (1997, 2015, 1982, 2023) sit at dramatically lower V2
than CP events at comparable or even lower SST — 1997 has the lowest V2 in
the entire 1980-2023 record in both Nino3 and Nino4 space. On Nino3, EP
events spread across a much wider SST range (24.4-28.4°C) than CP events
(24-26.5°C); on Nino4 the ranges overlap more, but EP reaches higher V1 at a
given Nino4 SST. (See the amplitude-control section below before reading
too much into "EP reaches more extreme values" — EP events in this record
are also, on average, larger-ONI events.)

## Do K=4/5 extra clusters line up with EP/CP rather than magnitude?

Majority-vote purity (`k45_ep_cp_alignment.txt`) is 73-80% across
Nino3/Nino4 x V1/V2 x K=4/5 (n=15; the 1979-80 CP event's December predates
the 1980-2023 record). The relevant baseline is the majority-class
fraction **53.3% (8/15 El Nino Decembers are CP)**, not a round 56% —
9/16=56% uses the full 16-season record, but the December-only subsample
used for clustering loses the 1979 event, giving 8/15=53.3% instead.

**Permutation test (1000 label shuffles per combination,
`k45_permutation_test.csv`)**, comparing observed purity to the null
distribution of purity under random EP/CP label shuffles:

| Region | Feature | K | Observed | Baseline | Permutation p-value |
|---|---|---|---|---|---|
| Nino3 | V1 | 4 | 0.800 | 0.533 | **0.021** |
| Nino3 | V2 | 4 | 0.800 | 0.533 | **0.027** |
| Nino3 | V1 | 5 | 0.800 | 0.533 | 0.075 |
| Nino3 | V2 | 5 | 0.800 | 0.533 | **0.031** |
| Nino4 | V1 | 4 | 0.800 | 0.533 | **0.024** |
| Nino4 | V2 | 4 | 0.733 | 0.533 | 0.085 |
| Nino4 | V1 | 5 | 0.800 | 0.533 | **0.018** |
| Nino4 | V2 | 5 | 0.733 | 0.533 | 0.066 |

5 of 8 combinations are significant at p<0.05; the other 3 (p=0.07-0.09)
are suggestive but don't cross the conventional threshold. **Answer: the
K=4/5 clusters track EP/CP better than chance in most combinations tested,
with real but not universal statistical support** — not simply magnitude,
but the effect is not uniformly strong across every region/feature/K choice.

## Band composites (Task 1b repeated for EP vs CP) and amplitude control

`ep_cp_band_composites.csv`. V2 swing relative to La Nina baseline:

| Group (n) | West | Central | East |
|---|---|---|---|
| El Nino, all (16) | −8.83e13 | −1.69e14 | +5.90e13 |
| El Nino − EP (7) | −8.53e13 | −2.06e14 | +5.03e13 |
| El Nino − CP, sign-only (9) | −9.07e13 | −1.40e14 | +6.58e13 |

**Sensitivity check, corrected to exclude all three borderline years**
(`ep_cp_sensitivity_core_only.csv`) — not just 2002/2009 as an earlier pass
did, but also 2006 from the EP side:

| Group (n) | Central V2 swing |
|---|---|
| EP, core only, 2006 excluded (6) | **−2.127e14** |
| CP, core only, 2002+2009 excluded (7) | **−1.245e14** |

Excluding all three borderline events widens the raw EP-vs-CP gap slightly
further (ratio ~1.7x vs ~1.5x with all included) — the raw group-average
gap is not an artifact of the borderline classifications.

### Amplitude control (requested after the raw comparison above)

**(a) Regression of V2_band on ONI + is_EP, across all 16 El Ninos**
(`amplitude_control_regression.csv`):

| Band | beta(is_EP) | p-value | R² (ONI only) | R² (ONI + EP) |
|---|---|---|---|---|
| West | −2.12e12 | 0.610 | 0.433 | 0.445 |
| Central | −2.46e13 | **0.146** | 0.748 | 0.787 |
| East | +1.17e13 | 0.585 | 0.240 | 0.258 |

The central-band EP coefficient has the expected sign (EP associated with
more shrinkage beyond what ONI alone predicts) and a modest R² improvement
(0.748 -> 0.787), **but does not reach statistical significance** (p=0.146,
n=16, 13 degrees of freedom). This is a small, underpowered sample — this
result is consistent with a real EP-specific effect but does not establish
one.

**(b) Matched pair: 1991 (EP, ONI=1.54) vs 2009 (CP, ONI=1.47)** — nearly
identical ONI, different type (`matched_pair_2009_1991.csv`):

| Year | Type | ONI | Central V2 |
|---|---|---|---|
| 1991 | EP | 1.54 | 8.01e13 |
| 2009 | CP | 1.47 | 7.55e13 |

**This goes the opposite direction from the group-average claim**: at
matched amplitude, the EP event (1991) has *higher* central V2 (less
depleted) than the CP event (2009), not lower. With n=1 per type this single
comparison can't settle anything on its own, but combined with the
regression's non-significant p=0.146, **the honest conclusion is that the
raw EP > CP central-band shrinkage difference does not clearly survive
controlling for event amplitude** — it may be substantially, perhaps
mostly, an amplitude effect (EP events in this record tend to be larger
ONI events) rather than a distinct spatial-pattern effect of EP vs CP type
per se. The raw group averages and the K=4/5 clustering/permutation result
are real and separately well-supported; the *specific* claim that EP and CP
differ in central-band V2 response *beyond* their difference in amplitude
is not well-supported by this sample.

### Revised answers

**Does CP shrink central-band V2 as much as EP?** Raw group averages: no,
CP shrinks it less (confirmed robust to excluding all three borderline
events). **Controlling for ONI amplitude**: the difference is directionally
present but not statistically significant (p=0.146), and the one
amplitude-matched pair available (1991 vs 2009) contradicts it. Most
plausible summary: EP events have larger central-band V2 depletion mostly
because EP events in this record tend to be bigger events, not because EP
and CP are distinct patterns with equal-amplitude events behaving
differently.

**Does the warm pool edge shift differently between EP and CP?** The
clearest, best-supported type difference is the **K=4/5 clustering/
permutation result** (real, mostly-significant structural separation in
(SST, V1/V2) space) and the **scatter plot** (EP events reaching more
extreme low-V2 values). The band-composite central-vs-east split is
real in the raw averages but, per the amplitude control above, should not
be presented as established evidence of a genuinely different spatial
mechanism — only as an amplitude-correlated pattern in this specific
16-event sample.

## Files produced

- `results/task3_labels/build_ep_cp_labels.py`, `oni_ep_cp_labels.csv`,
  `el_nino_ep_cp_table.csv`, `literature_check.txt`
- `results/task3_labels/ep_cp_band_composites.py`, `ep_cp_band_composites.csv`,
  `ep_cp_band_summary.txt`
- `results/task3_labels/ep_cp_scatter_and_k45.py`,
  `ep_cp_scatter_nino3_nino4.png`, `k45_ep_cp_alignment.txt`
- `results/task3_labels/ep_cp_fixes.py` -- `ep_cp_sensitivity_core_only.csv`,
  `amplitude_control_regression.csv`, `matched_pair_2009_1991.csv`,
  `k45_permutation_test.csv`
