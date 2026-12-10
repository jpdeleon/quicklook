# TDV search

A transit duration variation (TDV) is a change in transit duration over time.
The search is named after what it measures, not after a cause, in the same way
as the [TTV search](ttv-search.md).
A slow change in the sky-projected impact parameter `b` makes the transit
shorter and shallower as `b` grows (and longer as it shrinks). Two or more
TESS sectors far enough apart can then show a secular drift in transit shape.
`--tdv-search` fits the transit shape in each sector and tests whether `b`
changes with time. It looks for a slow trend only. Duration changes that vary
from one transit to the next are not modelled.

Until #102 the search was called the "precession search". The old names still
work, with a deprecation warning: the `quicklook.precession*` modules,
`--precession-search`, `--precession-mode`, the `precession_search` and
`precession_mode` arguments of `TessQuickLook`, and the `precession` extra. New
runs write `tdv_*` HDF5 keys and `*_tdv.png` / `*_tdv_folds.png` figures. The
GUI run summary still reads the `precession_*` keys of older runs.

## Causes of TDVs

Agol & Fabrycky (2018, §3.2) list three causes for planets around a single
star:

1. **Torque from the star's rotational oblateness.** The stellar equatorial
   bulge torques the orbit. This is a convincing model for the duration
   changes of Kepler-13 b (Szabó et al. 2012).
2. **Eccentricity variations from resonant interactions.** Near a mean-motion
   resonance the planets' eccentricities oscillate. This changes both the
   length of the chord across the star and the speed of the planet along it.
   Observed in KOI-142 (Nesvorný et al. 2013).
3. **Inclination changes from secular precession of the orbital plane.**
   Torques from other planets tilt the orbit, which changes the chord length.
   Observed in Kepler-117 (Almenara et al. 2015) and Kepler-108 (Mills &
   Fabrycky 2017). KOI-120.01 went from fully transiting to no transits at all
   during the Kepler mission.

Slow secular precession of the eccentricity is expected from general relativity,
stellar oblateness and tidal distortion. For planets around single stars it has
not yet produced an observable TDV.

Circumbinary planets add two more:

- **Moving-target effect.** If the transit happens while the star moves in the
  same direction as the planet, the transit lasts longer. If they move in
  opposite directions, it is shorter.
- **Extreme precession.** In Kepler-413 (Kostov et al. 2014) a 4° mutual
  inclination made the transits stop and then start again nearly half a
  precession cycle later.

The `eb` mode measures a related effect in hierarchical triples, where the
third star makes the inner binary's orbit precess (V907 Sco, Zasche et al.
2023; see [Eclipsing binaries](#eclipsing-binaries)).

### What the fit can tell apart

The planet branch fits a circular orbit with `a/Rs` shared across sectors.
Any duration change is therefore expressed as a drift in `b`. The table shows
how each cause appears in that fit:

| Cause | How it appears in the fit |
|-------|---------------------------|
| Stellar-oblateness torque, secular inclination change | A drift in `b` at fixed `a/Rs`, with `T14` trending opposite to `b`. The reported `di/dt` describes the actual change in inclination. |
| Resonant eccentricity variation | Chord length and chord speed change, but the fit expresses both as a drift in `b`, so `di/dt` does not describe a real change in inclination. Such systems usually show TTVs as well, so run `--ttv-search` in the same command. |
| Circumbinary moving-target effect | Not modelled. The search assumes a single star and a fixed ephemeris for each sector. |
| Transits that stop or start | A sector without a detectable transit is reported as `no_transit` and excluded from the fit. No depth upper limit is computed. |

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jpdeleon/quicklook/blob/main/notebook/tdv_search.ipynb) Example notebook: [`notebook/tdv_search.ipynb`](https://github.com/jpdeleon/quicklook/blob/main/notebook/tdv_search.ipynb) runs the TOI-1355 b and V907 Sco examples below.

Install the optional transit-fitting dependency before running the search.

```bash
pip install 'quicklook-package[tdv]'
ql run --name TOI-1355 --sector all --exptime 120 --tdv-search --save
```

In the GUI: Sector `all` (or a list such as `57,58,77-84`), Exposure Time
`120`, tick **TDV search** under Period Search, and Run. The
`*_tdv.png` figure is shown under the quicklook figure, followed by
`*_tdv_folds.png` for a candidate. With Period
Min/Max 2.1/2.25 this reproduces the TOI-1355 b run below. Its quicklook
figure, folded at the refined ephemeris described next, is shown here; the
`*_tdv.png` and `*_tdv_folds.png` figures appear in the sections below.

![TOI-1355 quicklook figure from the TDV run, phase-folded at the timing-refined ephemeris](img/toi1355-tdv-quicklook.png)

**Ephemeris refinement.** Over a multi-year baseline the TLS period grid is
coarser than the timing precision: for TOI-1355 b the grid points nearest
the true period are 1.35e-4 d apart, and the TLS period (2.170207 d) puts
the sector mid-times 13 min early and 15 min late at the two ends of the
baseline. When the TDV search
times at least three sectors on the TLS ephemeris, quicklook fits their
mid-time offsets with a straight line in epoch, reruns TLS on a fine grid
around the fitted period for the transit model, and reports the fitted
period and T0 (labelled *timing* in the figure). For TOI-1355 b that gives
`P = 2.170263 ± 0.0000005 d`, matching the TFOP period, and the sector
mid-times then agree to ±0.13 min. The search periodogram and SDE are kept,
and the original values are saved as `period_tls`, `T0_tls`,
`duration_tls` and `depth_tls` (with `ephem_refined = True`).

**Fold-panel transit fit.** TLS fits one template, a near-central transit
(b = 0.32) stretched in time and scaled to the mean in-transit depth, so a
grazing, V-shaped transit like this one comes out as a wider, shallower box
whatever the period. For any periodic TLS signal, quicklook therefore also
fits a circular, limb-darkened transit (TLS's own transit model) with Rp/Rs,
b, a/Rs, mid-time and baseline free to the binned fold, and draws that
curve in the phase-folded panel ("transit fit (b=…)"); the dashed depth line
and T14 markers follow it. The fit is only used when it beats a flat line by
Δχ² > 25; otherwise the panel keeps the TLS model. Its values are listed as
*b (fit)*, *Duration (fit)* and *Depth (fit)* and saved as `fold_fit_rp_rs`,
`fold_fit_b`, `fold_fit_a_rs`, `fold_fit_t14`, `fold_fit_depth` and
`fold_fit_delta_chi2_box` (improvement over the same model with b = 0). TLS's
own duration and depth are left as the search reported them. For TOI-1355 b
the fit gives b = 0.91, T14 = 2.13 h and depth = 5.01 ppt.

The search runs after the TLS (and optional TTV) search. It needs a
multi-sector light curve (`--sector all` or `--sectors ...`; quicklook already
requires a single `--exptime` there, so cadences are not mixed) and either a
periodic TLS signal (SDE >= 7, >= 3 transits) or a `--custom-ephem`.

`--tdv-mode` picks the branch: `planet` (fit `b` per sector, below),
`eb` (fit the inner-binary inclination of an eclipsing binary; see
[Eclipsing binaries](#eclipsing-binaries)) or `auto` (the default: `eb` when
SIMBAD lists the target as an eclipsing binary, else `planet`). The GUI has
the same choice next to the **TDV search** checkbox.

For a planet with suspected timing variations, enable `--ttv-search --tdv-search`
in the same multi-sector run. The first pass locates individual transits. The
shape fit centers its windows on those measurements and refits each measured
midtime alongside the sector geometry. This accounts for timing uncertainty in
the comparison of constant and drifting impact parameter. Both passes use the
same photometry, so the first-pass times serve only as starting points.

Untimed events share a sector offset, as do timed transits with fewer than five
in-transit cadences. In a sector with timed transits, baseline around a transit
that falls in a gap or past the sector edge is left out, since it cannot
constrain a mid-time. If the first pass yields no usable times
for the selected ephemeris, the usual per-sector fit runs. A significant TTV
detection is optional. The original TTV O–C series stays available. For sectors
with usable timings, the HDF5 arrays `tdv_timing_sector`,
`tdv_timing_epoch`, and `tdv_timing_offset` give the final offset
in days for each covered epoch, including shared offsets for untimed events.
In those sectors `tdv_dt0` is the mean offset across covered epochs.
The planet branch always writes the three arrays; they are empty when no sector
had usable timings.

## Method

1. **Sector windows.** Sector time ranges and the SPOC `CROWDSAP`/`FLFRCSAP`
   keywords are recorded when sectors are stitched. Data within 1.5 T14 of each
   transit are kept per sector; sectors with fewer than 5 in-transit cadences
   are dropped.
2. **Joint transit fit** (`pizzetti`, circular orbit, quadratic limb darkening
   fixed at (0.35, 0.25)). `a/Rs` and limb darkening are shared across sectors
   because they do not change with time. `Rp/Rs`, `b`, a mid-time offset and a
   flux baseline are free in each sector, so a shape change is not forced into
   one parameter. Errors come from the Jacobian covariance, scaled up by the
   reduced χ² when that is above 1. `T14` and depth errors come from 2000
   draws of that covariance. Long-cadence data (> 10 min) are supersampled.
3. **a/Rs prior.** When ExoFOP lists R\* and M\*, Kepler's third law gives a
   Gaussian prior on `a/Rs`. At moderate `b` a free `a/Rs` lets every sector's
   `b` slide together and biases `db/dt`. At high `b`, where recent detections
   sit (TOI-1355 b, TOI-1518 b), the light curve constrains `b` on its own.
4. **Trend models.** Static, linear and (with >= 4 sectors) quadratic `b(t)`,
   generalized least squares using the joint fit’s full covariance between sector impact parameters, compared by BIC.

Geometry (circular orbit): `b = (a/Rs) cos i`, so
`di/dt = -(db/dt) / ((a/Rs) sin i)`, valid when the drift comes from a change in
inclination (see [Causes of TDVs](#causes-of-tdvs)). Only `|b|` is measurable, so a trend that
passes through `b = 0` looks like a V.

## Corrupted transit windows

A transit window is dropped, with a warning, when the data more than one
duration before or after mid-transit sit more than twice as far from the
sector's baseline (and more than 5σ) as the deepest dip in any other window. A
mistimed transit is only as deep as the others, so it is kept. Smaller steps,
isolated outliers, and two equally bad windows are not removed.

## Sector quality

A sector is left out of the trend fits, and listed in the verdict and in
`tdv_excluded_sectors`, when it cannot constrain `b`:

| Quality | Meaning |
|---------|---------|
| `no_transit` | `b >= 1 + Rp/Rs`, a degenerate `Rp/Rs`, or a transit model less than 5σ better than a flat line |
| `mid_time_at_bound` | the mid-time ran into its limit (large timing variations; use `--ttv-search`) |
| `b_unconstrained` | no finite `b` error exists |

A fit with `b` pinned near 0 is **not** excluded: the Jacobian vanishes there, so
its error is the upward 68% point of the profile likelihood instead (with `a/Rs`
held fixed, so it is somewhat optimistic). A vanished transit is reported as
`no_transit`; no depth upper limit is computed.

## Candidate test

A **TDV candidate** needs all of:

- `|db/dt| >= 3σ`
- `BIC(static) - BIC(linear) >= 2`
- none of the blocking flags below

| Flag | Blocks | Meaning |
|------|:------:|---------|
| `excluded_sectors` | no | at least one sector was left out (see above) |
| `most_sectors_excluded` | yes | more than half of the sectors were left out |
| `diagonal_errors` | no | the `b` covariance was not positive definite; correlations were ignored |
| `low_b` | no | median `b` < 0.4: `db/dt` is likely underestimated and detection is much weaker, so a null result says little. In injections at `b = 0.3` the median fitted slope was 86% of the true one (53% for WASP-33) |
| `short_baseline` | yes | sectors span < 1 yr; `db/dt` is reported but not trusted |
| `rp_absorbs_b` | yes | `grazing_degeneracy` and `depth_change` together: `Rp/Rs` may be absorbing the `b` change |
| `shape_sign_mismatch` | yes | `T14` trend has the same sign as `db/dt` (geometry requires the opposite) |
| `b_at_boundary` | yes | some sector's `b` is pinned at 0, where only the size of `b`, not its sign, is known |
| `grazing_degeneracy` | no | `|corr(b, Rp/Rs)| > 0.95` in some sector (expected near b ~ 1) |
| `contamination_varies` | no | `CROWDSAP` range across sectors > 0.01: dilution changes can mimic a depth change |
| `mixed_cadence` | no | sector cadences differ by > 10% |
| `t0_offset` | no | a sector's mid-time is > 3σ off the ephemeris (TTVs can distort shape); with 3+ sectors the offsets are taken from a linear refit of the per-sector mid-times, so a slightly wrong period or T0 (common for a TLS ephemeris over years) does not trip it |
| `depth_change` | no | `Rp/Rs` trend at >= 3σ (dilution, or transit-depth variations) |
| `nonlinear` | no | the quadratic model beats the linear one by ΔBIC >= 2 |

## Outputs

- Log line with `db/dt`, significance, ΔBIC, the verdict and flags.
- `*_tdv.png`: `b`, `T14` and `(Rp/Rs)^2` per sector against time, with
  the static/linear/quadratic fits on the `b` panel. A sector whose `b`
  uncertainty is larger than ±1, or that was excluded, is left out of all three panels and named in
  the figure. A large uncertainty only affects the figure; an excluded sector is also left
  out of the trend fits. The saved `*_tls.h5` arrays include every sector.
- `*_tdv_folds.png` (planet branch, candidates only): the phase-folded
  transit of each sector with its best-fit model and fitted `b` and `T14`, plus
  a panel overlaying every sector's model, to see the change in impact
  parameter directly.
- `*_tls.h5` keys (with `--save`): `tdv_candidate`, `tdv_db_dt`
  (+`_err`), `tdv_significance`, `tdv_delta_bic`,
  `tdv_baseline_yr`, `tdv_di_dt` (deg/yr),
  `tdv_years_to_exit` (years from the last sector until
  `b = 1 + Rp/Rs`), `tdv_flags`, `tdv_reason`,
  `tdv_a_rs`, `tdv_a_rs_prior`, `tdv_excluded_sectors`, and per-sector arrays
  `tdv_{sectors,t_mid,b,b_err,rp_rs,rp_rs_err,depth,depth_err,t14,t14_err,dt0,cadence,crowdsap,flfrcsap,corr_b_rp}`.

For TOI-1355 b, the sector panels show how each fitted model follows the
phase-folded transit data. Compare the overlaid models to see how the fitted
transit duration changes across sectors.

![TOI-1355 b phase-folded transits by TESS sector with fitted models and a model overlay](img/TOI1355b_precession_folds.png)

## Eclipsing binaries

In a hierarchical triple the third star makes the inner binary's orbit
precess, so its inclination `i` can drift by degrees per year and the eclipses
deepen or fade (V907 Sco, Zasche et al. 2023). `--tdv-mode eb` fits `i`
in each sector.

```bash
ql run --name <EB> --sector all --exptime 120 --tdv-search --tdv-mode eb \
  --custom-ephem <T0> <T0err> <P> <Perr> <T14 [h]> <T14err> --save
```

Give the **binary** period with `T0` at the deeper (primary) eclipse. For
near-equal eclipses TLS usually finds `P/2`, which folds both eclipses
together, so pass `--custom-ephem` in that case.

**Model.** Two spherical, limb-darkened stars on a circular orbit. Each
eclipse is a `pizzetti` occultation of one star by an opaque disc (exact for
any radius ratio, including an occulter larger than the star), diluted by the
other star's light (`L = J k²`) and an optional fixed third light. Ellipsoidal
variation and reflection are left out; the flattened light curve has mostly
removed them for detached systems. (`ellc` has no wheels and needs a Fortran
build; PHOEBE takes seconds per model, too slow for a joint least-squares fit.)

- **Shared:** `(R1+R2)/a`, `k = R2/R1`, the surface-brightness ratio `J`, and
  the secondary-eclipse offset from phase 0.5 (about `(2P/π) e cos ω`).
- **Per sector:** `i`, a mid-time offset and a baseline. The radii are shared,
  so any change in eclipse depth or duration has to come from `i`.
- Windows of 1.5 T14 around both eclipses are kept per sector. A sector
  without secondary-eclipse coverage still counts; `J` is then less constrained.

**Trend test.** The same static/linear/quadratic BIC comparison as the planet
branch, on `i(t)` with the joint covariance. Also reported:
`b = cos(i)/(R1/a)` and `db/dt = -(sin i/(R1/a)) di/dt`, so the GUI `db/dt`
column covers both branches (the hover gives `di/dt`).

**Model-free depth check.** In each sector the primary depth is measured from
the data alone: the out-of-eclipse median minus the mean within 0.1 T14 of
mid-eclipse. As `i` moves toward 90° the eclipse deepens, so this depth must
trend with the same sign as `di/dt`.

A **TDV candidate** needs `|di/dt| >= 3σ`, `ΔBIC >= 2` and none of the
blocking flags:

| Flag | Blocks | Meaning |
|------|:------:|---------|
| `short_baseline` | yes | sectors span < 1 yr |
| `i_at_boundary` | yes | some sector's `i` is within 0.1° of 90°, where the covariance errors mean nothing |
| `depth_sign_mismatch` | yes | measured depth trend opposite to `di/dt` at >= 2σ |
| `dilution_mimics_depth` | yes | `contamination_varies` and the fractional `CROWDSAP` trend has the same sign and at least half the magnitude of the fractional depth trend over the same sectors |
| `contamination_varies` | no | `CROWDSAP` range across sectors > 0.01 |
| `mixed_cadence`, `t0_offset`, `nonlinear` | no | as in the planet branch |
| `no_secondary` | no | no sector covers a secondary eclipse: the secondary timing offset and its uncertainty are unavailable, and `J` is constrained only through dilution |
| `eccentric` | no | the secondary eclipse is > 3σ off phase 0.5 |

**Precession period.** The inner orbit normal precesses on a cone of
half-angle at most the mutual inclination `J` about the total angular
momentum, so `|di/dt| <= (2π/P_ν) sin J / sin i`. A measured `di/dt` alone
therefore gives an upper limit, `P_ν <= 2π / (sin i |di/dt|)`, reported as
`max_nodal_period_yr` when the trend is detected. With the outer orbit and
masses, `nodal_precession_period` gives `P_ν` from the quadrupole formula
(Söderhjelm 1975; Zasche et al. 2023 eqs. 2-3). For V907 Sco
(P1 = 3.7762 d, P2 = 142.01 d, e2 = 0.467, 2.56 + 2.74 M☉, m3 = 1.06 M☉,
J = 26.2°) it gives 63.7 yr against the published 63.5 (+3.3/-2.6) yr.

**Validation: V907 Sco (real data).** V907 Sco has only FFI light curves,
at a different cadence in each sector (S13: 30 min, S39: 10 min, S66: 200 s),
so `ql run --sector all` (one `--exptime`) cannot stitch them;
`scripts/validate_tdv_v907sco.py` downloads the TESS-SPOC light curves,
flattens each sector with both eclipses masked and calls
`search_eb_tdv` with the Zasche et al. ephemeris.

| Sector (year) | this branch: `i` | depth | Zasche et al. 2023: `i1` |
|---|---|---|---|
| 13 (2019) | 74.50 ± 0.05° | 1.6 ppt | 73.37 ± 0.25° ("very subtle dip") |
| 39 (2021) | 78.03 ± 0.04° | 55 ppt | 76.57 / 76.61 ± 0.02° |
| 66 (2023) | 81.64 ± 0.06° | 148 ppt | (after the paper; FRAM 2022: 78.55°) |

`di/dt = 1.80 ± 0.02 °/yr` (candidate), `P_ν <= 204 yr` (published 63.5 yr).
Between S13 and S39 the rate is 1.84 °/yr against 1.68 ± 0.13 °/yr from the
published inclinations. The absolute `i` is about 1.2° higher than published:
in partial eclipses `k` is poorly constrained (fitted 1.85; the paper's radii
give 1.06) and moves all sectors together, while the rate is stable (1.86
°/yr with the paper's 5.9% third light). The formal errors come from the
Jacobian and do not include this model systematic; treat them as lower limits.
The fitted secondary offset (−19.9 min, flagged `eccentric`) has the sign and
size that the published `e cos ω` predicts (−15 min).

![V907 Sco EB TDV figure](img/precession-v907sco.png)

**Outputs.** The log line gives `di/dt` and the period limit.
`*_tdv.png` shows `i` (with the trend fits), T14 and the measured
primary depth (open squares: model depth). `*_tls.h5` has `tdv_mode =
"eb"`, `tdv_{di_dt,db_dt,ddepth_dt}` (+`_err`),
`tdv_significance`, `tdv_delta_bic`, `tdv_baseline_yr`,
`tdv_max_nodal_period_yr`, the binary
`tdv_eb_{r_sum,k,sb_ratio,dt_sec}` (+`_err`) and
`tdv_eb_third_light`, and per-sector arrays
`tdv_{sectors,t_mid,inc,inc_err,b,b_err,depth,depth_err,depth_data,depth_data_err,t14,t14_err,dt0,cadence,crowdsap,flfrcsap,has_secondary}`.

```python
from quicklook.tdv_eb import (
    search_eb_tdv, nodal_precession_period, max_inclination_rate,
)

result = search_eb_tdv(time, flux, flux_err, spans, period, t0, duration,
                              third_light=0.0)
result.di_dt, result.di_dt_err, result.is_candidate, result.max_nodal_period_yr
p_nu = nodal_precession_period(p_inner, p_outer, m1a, m1b, m_third, mutual_inc_deg, e_outer)
```

## Python API

```python
from quicklook.tdv import SectorSpan, search_tdv, a_rs_from_star

result = search_tdv(
    time, flux, flux_err, spans, period, t0, duration,
    a_rs_prior=a_rs_from_star(period, r_star, m_star, r_err, m_err),
)
result.db_dt, result.db_dt_err, result.is_candidate, result.flags
```

## Validation

**TOI-1355 b (real data).** `ql run --name TOI-1355 --sector all --exptime 120
--period-limits 2.1 2.25 --tdv-search` fits the five 2-min sectors
(57, 58, 77, 78, 84; 2.0 yr) and, in the original diagonal-error validation, gave `db/dt = 0.0149 ± 0.0012 /yr`
(12σ, ΔBIC = 146, candidate), within 1σ of the published
`0.01633 +0.00081/-0.00076 /yr` (Watanabe et al. 2026, who also used the
2019-2020 FFI sectors). `b` rises from 0.902 to 0.930, `T14` falls from 2.18 h
to 2.01 h, and `Rp/Rs` stays at 0.078-0.079. The `grazing_degeneracy` flag
(max `|corr(b, Rp/Rs)|` = 0.95) is informational here because `Rp/Rs` does not
trend.

With the current full-covariance method, `db/dt = 0.0148 ± 0.0009 /yr`
(16.9σ, ΔBIC = 284) — the same candidate, more significant — now that every
stitched sector normalizes to the same baseline. Previously,
`TessQuickLook.get_lc()` reselected each sector's raw, un-normalized flux
column *after* `LightCurveCollection.stitch()` had already normalized it, so
sectors downloaded at different absolute brightness levels (aperture,
background, pipeline drift) kept those offsets instead of settling on a
common baseline of 1 — visible as level jumps between TOI-1355's five sectors
in the raw light curve, which biased the per-sector transit-shape fit this
search depends on.

![TOI-1355 TDV figure](img/precession-toi1355.png)

On synthetic four-sector light curves (three years, b ≈ 0.8) the tests check
recovery of an injected `db/dt` of ±0.03–0.04 /yr and a null false-positive
rate ≤ 5% over 20 noise realisations (`tests/test_tdv.py`).

## Not yet implemented

- EB branch: eccentric-orbit eclipse shapes (only the secondary offset is
  fitted), ellipsoidal/reflection terms, a fitted third light, and a CLI option
  for the triple's outer orbit (use `nodal_precession_period` from Python).
- MCMC posteriors, LDTk limb-darkening priors, SAP vs PDCSAP comparison,
  half-sector splits.
- A regression run against TOI-1518 b, and an automated TOI-1355 b
  regression test (needs network).

## References

- Agol & Fabrycky (2018), transit timing and duration variations (review, Handbook of Exoplanets), arXiv:1706.09849
- Almenara et al. (2015), Kepler-117; Mills & Fabrycky (2017), Kepler-108; Nesvorný et al. (2013), KOI-142; Kostov et al. (2014), Kepler-413 (TDV examples cited by Agol & Fabrycky)
- Watanabe et al. (2026), TOI-1355 b, arXiv:2608.17387
- Zasche et al. (2023), V907 Sco, arXiv:2302.04613
- Watanabe, Narita & Hori (2024), TOI-1518 b, PASJ, doi:10.1093/pasj/psae019
- Söderhjelm (1975), A&A 42, 229 (quadrupole nodal precession)
- Szabó et al. (2012), KOI-13, doi:10.1111/j.1745-3933.2012.01219.x
- Winn (2010), transit duration, arXiv:1001.2010
