# Task 1 — relabeling check: summary

Scope: per `enso_revision_plan.md` Task 1 (plus a Task 1b spatial follow-up
requested after the initial pass). Uses ONI-based DJF season labels (minimal
Task 3 prerequisite, `results/task3_labels/oni_djf_labels.csv` — El
Nino/La Nina/Neutral only, not yet the EP/CP typing, which is the rest of
Task 3). Sanity-checked: all 7 of the paper's hand-picked validation years
match their ONI category exactly.

## Question 1: when V1 rises and V2 falls, does V_total change?

DJF composite means by ONI category, full box (5°S–5°N, 150°E–80°W),
1980–2023 (`composites_by_category.csv`, `composites_by_category.png`):

| | El Nino | La Nina | swing (El Nino − La Nina) |
|---|---|---|---|
| V1 (≥26°C) | 1.286e15 | 0.874e15 | **+4.12e14** |
| V2 (24–26°C) | 3.33e14 | 5.29e14 | **−1.96e14** |
| V_total (≥24°C) | 1.619e15 | 1.403e15 | **+2.17e14** |
| V20 (≥20°C, conventional-WWV style) | 1.996e15 | 1.889e15 | **+1.07e14** |

V_total and V20 both still swing positive (not flat), so the warm-water
envelope itself is larger in El Nino than La Nina, not just redistributed
within a fixed envelope. But every one of these volumes is defined by an
isotherm boundary, so **every change here is, mechanically, water crossing
an isotherm** — V_total growing doesn't mean "real heat" as opposed to
"relabeling" in some other, non-isotherm sense; it means the 24°C isotherm
itself is enclosing more volume. Section "Task 1b" below pins down exactly
which isotherm is moving, where, and why the 24–26°C class in particular
shrinks.

## Question 2: does the opposite-sign pattern survive with fixed depth layers?

Repeated the December Nino 3.4 K-means(K=3) + linear SVM exactly as in the
paper (same clusters-by-mean-SST ordering, same coldest-vs-warmest pair),
but replacing the temperature-defined layers with **fixed depth layers**:
mean temperature in 0–50m and 50–150m (`fixed_depth_svm_geometry.csv`,
`fixed_depth_0_50_svm.png`, `fixed_depth_50_150_svm.png`).

| Layer | SVM normal vector (SST, feature) | Sign of feature component |
|---|---|---|
| 0–50m mean T | (0.734, 0.654) | **+** |
| 50–150m mean T | (0.797, 0.703) | **+** |

**Answer: no.** Both depth layers have a **positive** coefficient — El Nino
years are warmer than La Nina years in *both* 0–50m and 50–150m, with no
sign reversal. **This rules out vertical heat redistribution between
layers**: if El Nino heat were moving from one depth band into another
(e.g. surface cooling while a subsurface band warms, or vice versa), the two
fixed-depth layers would show opposite signs the way the two temperature
layers do. They don't — both simply warm together. Whatever is producing
the temperature-layers' sign flip, it is not heat moving from one depth to
another.

## Task 1b: where does the V2 decrease come from, and is it horizontal or vertical?

### V1/V2 by longitude band

El Nino − La Nina DJF swings, split into west (150°E–160°W), central
(160°W–120°W), east (120°W–80°W) (`spatial_bands.py`,
`composites_by_band.csv`, `spatial_bands_summary.txt`):

| Band | V1 swing | V2 swing |
|---|---|---|
| West | −6.21e13 | −8.83e13 |
| **Central** | **+3.67e14** | **−1.67e14** |
| East | +1.07e14 | **+5.92e13** |

The **central Pacific (160°W–120°W) drives essentially all of the V2
decrease** (−1.67e14 of the total −1.96e14). The far-east band — the
classic cold tongue, and where I originally expected the effect — actually
has a **positive** V2 swing: upwelled water there is often colder than 24°C
during La Nina, so El Nino warming moves it *up into* the 24–26°C class
rather than out of it. The west band contributes a small decrease tied to
discharge (both layers there shrink together, isotherms shoal — see below).

### Longitude–depth composite (`lon_depth_composite.py`, `lon_depth_composite.png`, `lon_depth_isotherms.csv`)

El Nino minus La Nina DJF temperature (5°S–5°N mean), with composite-mean
24°C/26°C isotherms overlaid, shows the mechanism directly. In the central
band specifically:

| | D24 swing | D26 swing | 24–26°C layer thickness |
|---|---|---|---|
| West | −22.9m | −13.8m | 26.6m → 17.5m (−9.1m) |
| **Central** | **+38.4m** | **+82.9m** | **65.9m → 21.4m (−44.5m)** |
| East | +39.9m | +8.2m | 2.9m → 34.6m (+31.7m) |

In the central Pacific, during La Nina the 26°C isotherm sits essentially
**at the surface** (SST itself is already below 26°C across most of
160°W–120°W — the cold-tongue extension) while the 24°C isotherm is much
deeper (40–130m, shoaling eastward). The 24–26°C "layer" there during La
Nina is therefore not a thin subsurface sandwich — it's most of the surface
mixed layer, sitting between a surface-pinned 26°C threshold and a deep
24°C threshold. During El Nino this same near-surface water **warms in
place**: the 26°C isotherm deepens sharply (+82.9m) as the surface itself
crosses above 26°C, while the 24°C isotherm deepens much less (+38.4m) —
the net effect is that **the 26°C isotherm moves faster than the 24°C
isotherm**, and the 24–26°C class shrinks (−44.5m of thickness) because
most of what used to occupy it has been absorbed into the ≥26°C class, not
because a deep layer got squeezed from both sides.

**Answer to the horizontal/vertical question**: mainly **(a), near-surface
warming past 26°C** — but located in the **central Pacific**, not the
far-eastern cold tongue as the question anticipated. The "thinning" in the
central band is a consequence of that near-surface crossing (the 26°C
isotherm racing past the 24°C isotherm), not an independent vertical squeeze
of a pre-existing deep subsurface layer. The west band shows a smaller,
genuinely different mechanism (discharge: both isotherms shoal together,
consistent with a modest real volume loss rather than a crossing effect).

## Bottom line

The paper's central two-layer finding needs reframing, not retraction. The
fixed-depth test rules out vertical heat redistribution between layers as
the explanation for the opposite-sign SVM coefficient. What actually
produces the sign flip is that the **24–26°C class shrinks because the
26°C isotherm moves faster (deepens more) than the 24°C isotherm**,
concentrated in the central Pacific, where La Nina leaves a thick
near-surface 24–26°C layer that El Nino warms past 26°C. A revised paper
should describe the two-layer result in these terms — an isotherm-crossing-
rate effect concentrated in the central Pacific — rather than framing the
SVM coefficient's sign as direct evidence of vertical heat redistribution.

## Files produced

- `results/task3_labels/build_oni_labels.py`, `oni_djf_labels.csv`
- `results/task1_relabeling/compute_timeseries.py`, `monthly_timeseries.csv`
- `results/task1_relabeling/composites.py`, `composites_by_category.csv`,
  `composites_by_category.png`, `relabeling_question.txt`
- `results/task1_relabeling/fixed_depth_clustering.py`,
  `fixed_depth_svm_geometry.csv`, `fixed_depth_0_50_svm.png`,
  `fixed_depth_50_150_svm.png`
- `results/task1_relabeling/spatial_bands.py`,
  `monthly_timeseries_by_band.csv`, `composites_by_band.csv`,
  `spatial_bands_summary.txt`
- `results/task1_relabeling/lon_depth_composite.py`,
  `lon_depth_composite.png`, `lon_depth_isotherms.csv`
