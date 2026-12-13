# TTV search

Transit Least Squares (TLS) folds the light curve on a strictly linear
ephemeris. When transit-timing variations (TTVs) are larger than about half a
transit duration, the folded transit is smeared and loses signal. The iterative
multi-planet search then masks transits at the linear ephemeris, leaves the
displaced ones in, and can find them again as a fake second signal near the
same period. With `--ttv-search` (CLI) or the **TTV search** checkbox (GUI),
QuickLook fits every transit on its own.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jpdeleon/quicklook/blob/main/notebook/ttv_search.ipynb) Example notebook: [`notebook/ttv_search.ipynb`](https://github.com/jpdeleon/quicklook/blob/main/notebook/ttv_search.ipynb) runs the TOI-216 and TOI-6109 examples below.

This is step 5 of [issue #42](https://github.com/jpdeleon/quicklook/issues/42).
For slow changes in transit *shape* instead of timing, see the
[TDV search](tdv-search.md).

## Causes of TTVs

A transit timing variation (TTV) is a departure of the transit times from a
linear ephemeris `T0 + n·P`. Agol & Fabrycky (2018, §§2–3) describe these
mechanisms:

1. **Near-resonant interaction.** Close to a mean-motion resonance, changes in
   semi-major axis and eccentricity produce a TTV cycle whose period depends on
   the distance from the resonance. This is the "super-period"
   `P_TTV = 1 / |j/P2 − k/P1|` (their Eq. 10). For example, a period ratio of
   1.52, near 3:2, gives a cycle of 38 inner orbits. For a resonance of order
   above one, the amplitude grows with eccentricity. Examples include
   Kepler-18 (Cochran et al. 2011) and Kepler-19 (Ballard et al. 2011), whose
   companion does not transit.
2. **Libration in resonance.** The largest TTVs come from orbital period
   changes as a system librates about a mean-motion resonance. The libration
   period scales with the planet-to-star mass ratio to the −2/3 power.
   Examples include GJ 876, Kepler-30 (Fabrycky et al. 2012), Kepler-223
   (Mills et al. 2016) and TOI-216 b/c (Dawson et al. 2021). TOI-216 is the
   [example](#example) below.
3. **Chopping.** A smaller variation on the synodic period
   `P_syn = (1/P1 − 1/P2)⁻¹`, where transits alternate early and late (their
   §3.1). Chopping breaks the mass–eccentricity degeneracy, so it can give a
   unique mass.
4. **Non-resonant perturbations.** Pairs far from resonance still perturb each
   other's transit times. Their Eq. 7 gives the general sum over perturbers,
   valid when the mass ratios are small and no pair is in resonance.
5. **Moving target.** When the inner body is very massive, as in a
   circumbinary system, the star's reflex motion shifts the transits.
   Kepler-16 (Doyle et al. 2011) shows a TTV of about 8 days on a 225-day
   orbit.
6. **Tides from a distant body.** A distant companion's tide changes the inner
   orbit's period slightly, so the transit times vary over the companion's
   orbit. Examples are Kepler-419 (Dawson et al. 2014; period ratio 9.7) and
   TOI-4562 b, whose companion has a period of about 3990 d.

TTVs can also reveal a planet that does not transit, such as Kepler-46
(Nesvorný et al. 2012) and KOI-142 (Nesvorný et al. 2013). In two-planet
systems, TTVs give the perturber's mass relative to the star. For near-resonant
pairs, the mass and eccentricity are degenerate. When both planets transit,
their TTVs anti-correlate: `δt2 = −δt1 (m1/m2)(P2/P1)^(2/3)` (their Eq. 9).

### What the test can tell apart

The search times each transit and tests the O−C against a linear ephemeris
(see [How it works](#how-it-works)). It flags a TTV but does not fit a
dynamical model, so it gives neither the cause nor a perturber mass. The table
shows how each cause appears:

| Cause | How it appears in the search |
|-------|------------------------------|
| Near-resonant super-period | A smooth O−C trend or sinusoid. If the baseline is much shorter than `P_TTV`, the linear fit absorbs most of the variation into a slightly wrong period, and the detection loses power. Stitch sectors years apart to cover more of the cycle (see cycle-count ambiguity in step 6). |
| Libration in resonance | Large O−C, which can exceed the default ±1-duration window. Use `--ttv-window` (see [Large TTVs](#large-ttvs)). |
| Chopping | A small alternating pattern on the synodic period. It is often below the per-transit timing precision of TESS. |
| Moving target (circumbinary) | Shifts of many transit durations that change from transit to transit. Widen the window with `--ttv-window`. The transit duration also varies, which this search stores but does not test. |
| Tides from a distant body | A slow O−C variation over the companion's orbit. It is detectable only when the baseline covers a good part of that orbit. |
| Non-transiting perturber | A flagged TTV with no second transit signal. Identifying or weighing the perturber needs a dynamical fit outside Quicklook. |

Starspot crossings and rotation aliases can mimic TTVs on active stars. The
vetting in step 4 rejects them.

## How it works

The search lives in `quicklook/ttv.py`, and `quicklook/ttv_pipeline.py`
connects it to the pipeline:

1. **Starting ephemeris.** A `--custom-ephem` comes first: its transits are
   timed whatever TLS found, because on young, spotted stars TLS locks onto
   the rotation period and the fits would time starspots. (`--mask-ephem` cuts
   those transits out, so it disables this; a catalogue TFOP ephemeris does
   not take over from TLS.) Otherwise it is the TLS period, T0 and duration.
   TLS versions older than 2.0.2 convert its best-fit width to days by dividing by every epoch in the
   baseline, including those in data gaps, so on stitched multi-year light
   curves its duration comes out far too short (TOI-270 c: 0.11 h for a
   1.66 h transit). quicklook rescales it by the fraction of epochs that have
   data. TLS 2.0.2 and later handle gaps internally. Quicklook keeps TLS's value as `duration_tls_raw` in `*_tls.h5`.
   The TLS signal must count as periodic, as in the single-transit search
   (SDE ≥ 7 and at least 3 transits). Otherwise, if
   `--single-event-search` is also on, three or more single events are
   chained (see below).
2. **Per-transit fits.** Around each predicted time `T0 + n·P`, a trapezoid
   (ingress 15% of the duration) on a local linear baseline is fitted with a
   free mid-time within ±δ, a free depth and a free duration (0.5–2.5× the
   TLS value). δ is one duration, capped at a quarter of the period;
   `--ttv-window N` widens it to N durations, capped at 0.45 P (see
   [Large TTVs](#large-ttvs)). A coarse
   grid over the mid-time is refined with `scipy.optimize.least_squares`. The
   timing error comes from the Jacobian, scaled up by the reduced χ² when the
   local scatter exceeds white noise. An epoch is skipped if it has less than
   half the expected cadences in transit or within one duration on either
   side, if its depth SNR is below 3 (higher in a widened window), if the fit is pinned at ±δ, or if its
   timing error is not positive or exceeds δ. A singular fit covariance
   (for example long cadence with no point in ingress or egress) gives such
   errors, and a zero error would take infinite weight in the O−C fit.
   **Red-noise inflation.** These errors assume white noise. Correlated noise
   on ingress timescales, which young and spotted stars have plenty of, makes
   them too small. `red_noise_beta` uses the time-averaging method
   ([Pont et al. 2006](https://ui.adsabs.harvard.edu/abs/2006MNRAS.373..231P);
   [Winn et al. 2008](https://ui.adsabs.harvard.edu/abs/2008ApJ...683.1076W)). It bins the
   out-of-transit residuals (more than one duration from each predicted
   time) on 5 timescales from the ingress (15% of the duration) to half the
   duration. At each timescale it takes the scatter of the bin means over the
   white-noise expectation σ₁/√N·√(M/(M−1)), and β is the median over the
   timescales. Every timing error is multiplied by β, which is clipped to
   1–10 and stored as `ttv_beta`.
3. **O−C.** A weighted linear ephemeris goes through the fitted times. The O−C
   amplitude is half its peak-to-peak. The χ² of the linear model gives a
   p-value. TTVs are flagged when p < 10⁻³ **and** p stays below 10⁻³
   after dropping the transit with the largest |O−C|/σ. Per-transit timing
   errors have heavier tails than a Gaussian: on simulated light curves
   without TTVs, the plain χ² test alone flags 2–3% at p < 10⁻³, and the
   leave-worst-out check brings this to 0 of 120. At 2-min cadence with a
   2.6 min timing error, a 6 min sinusoidal TTV is detected 70% of the time
   and a 12 min one every time.
   **Correlated noise.** `scripts/calibrate_ttv_pvalue.py` injects one
   sector of transits (P = 2.5 d, 2.4 h) into white plus AR(1) noise
   (ARIMA(1,0,0), correlation time ~1.6 h), where white-noise fits understate
   timing errors ([Kálmán et al. 2022](https://doi.org/10.48550/arxiv.2208.01716)).
   200 linear and 60 TTV (±22 min sinusoid) injections per depth:

   | Depth | Per-transit S/N | O−C χ²/dof raw → β | False alarms raw → S/N-gated | TTV recovered raw → gated |
   |---|---|---|---|---|
   | 1.0 ppt | 8.4 | 12.2 → 2.73 | 9.0% → 0.5% | 67% → 3% |
   | 1.5 ppt | 12.1 | 4.14 → 0.94 | 0% → 0% | 92% → 88% |
   | 3.0 ppt | 24.0 | 2.69 → 0.60 | 0% → 0% | 100% → 100% |

   Above the vetting S/N gate (step 4), β brings the null χ²/dof to about 1
   and `ttv_pvalue` is calibrated. Below it the mid-time distribution is far
   from Gaussian ([Judkovsky, Ofir & Aharonson 2023](https://doi.org/10.3847/1538-3881/ad07ce))
   and the raw test over-flags; the gate is what rejects those. Tested in
   `tests/test_ttv_calibration.py`.

   To inspect individual mid-time uncertainties, run
   `uv run scripts/calibrate_ttv_pvalue.py --bootstrap-midtimes 256`.
   This parametric bootstrap uses two synthetic sectors that flag a TTV before
   the S/N gate. For each fitted epoch it holds the fitted transit shape and
   center fixed, generates fresh white and AR(1) noise with the injection
   parameters, and refits from the original ephemeris prediction. The reported
   percentiles describe offsets from the generating center among accepted
   refits. The acceptance count shows how often an epoch could still be timed.

   | Injection and epoch | Accepted refits | Central 68% offset (min) | Central 95% offset (min) | β-inflated fit error (min) |
   |---|---:|---:|---:|---:|
   | Linear ephemeris, 1 ppt, epoch 1 | 232/256 | −16.4 to +25.0 | −40.2 to +169.9 | 9.5 |
   | Sinusoidal TTV, 3 ppt, epoch 0 | 256/256 | −2.7 to +2.5 | −6.0 to +5.3 | 3.0 |

   The shallow epoch has a long positive tail and 24 failed refits. The deeper
   epoch has a nearly symmetric distribution on the scale of its fitted error.
   These are examples from two selected injections. The false-alarm and
   recovery estimates above use the full injection ensemble.
4. **Vetting.** Once the rotation period is known (in
   `append_tls_results`), `vet_ttv_detection` turns the statistical verdict
   (`ttv_detected_raw`) into `ttv_detected`. It requires that the timed period
   is within 1% of a catalogue period, when one exists. The catalogue periods
   are the loaded TFOP/custom ephemeris and every ExoFOP planet entry, ignoring
   TFOP's 0.1 d placeholders. It also requires that the timed period is not
   within 3% of 1, 2, 3, 1/2 or 1/3 times the rotation period (`Prot_gls`, else
   `Prot_ls`). Finally the median per-transit S/N of the timed transits must be
   at least 10 (`TTV_DETECTION_SNR_MIN`): fits to shallower transits wander, and
   their quoted timing errors fall 4-10 times short of the scatter. Spot and
   facula crossings are checked per transit: each transit is refitted with
   the median duration at its fitted mid-time, its residuals are binned on an
   ingress timescale, and the largest in-transit bin over the out-of-transit
   bin scatter is stored in `ttv_anomaly_snrs`. Transits at 4σ or more count as
   anomalous (`ttv_n_anomalous`). If the TTV is no longer significant once
   they are dropped, `ttv_spot_crossing` is set and the detection is rejected:
   spots occulted near ingress or egress drag the fitted mid-time
   ([Baluev et al. 2022](https://doi.org/10.51194/vak2021.2022.1.1.075);
   [Mazeh et al. 2013](https://doi.org/10.1088/0067-0049/208/2/16)). The common
   duration matters, because a free per-transit fit absorbs a large spot by
   shrinking the duration and shifting the mid-time. The summary
   panel and O−C title say "rejected (vetting)" when a raw detection fails these
   checks.
5. **Masking at fitted times.** The iterative re-search (`--iterative`)
   removes the primary's transits at their fitted times. An epoch whose fit
   failed but that has data on both sides of its prediction is masked over its
   whole ±`ttv_delta` window, since a displaced transit could be anywhere in
   it; the count is saved as `ttv_n_unfitted`. Every later candidate is
   treated the same way: its transits are fitted on the remaining light curve
   and masked where they are, so its displaced transits do not come back as a
   new signal at the same period. The search repeats until no candidate
   passes the SDE cut
   ([Li et al. 2019](https://doi.org/10.1088/1538-3873/aaf44d)). Epochs with
   too little data for either keep the linear-ephemeris mask.
6. **Cycle-count ambiguity.** Between fitted transits more than 30 d apart
   (e.g. sectors a year apart), the orbit count can be off by one. Every
   ±1-cycle shift per gap (up to 4 gaps) whose linear fit is within Δχ² = 9 of
   the best is reported, with its period.
7. **Chaining single events.** With both searches on and no periodic TLS
   signal, three or more single events that agree in depth and duration (the
   duotransit test) are chained. The longest period that places each event
   within one duration of `t0 + n·P` gives the starting ephemeris. As with
   duotransits, an integer fraction of that period also fits. If at least
   three transits are then fitted, the target becomes `periodic` and
   `ttv_source` is `chain`.

QATS ([Carter & Agol 2013](https://doi.org/10.1088/0004-637x/765/2/132)) is
not implemented. It would be the next step for transits too shallow to fit one
by one.

## Example

TOI-216 has two planets near a 2:1 resonance with known TTVs. Stitching
sectors 1–6:

```bash
ql run --name TOI-216 --sectors 1,2,3,4,5,6 --exptime 120 --window-length 1 --ttv-search --save
```

TLS finds TOI-216 c at P = 34.556 d (SDE 41), depth 17.3 ppt (matching
TFOP's 17.4 ppt). All 5 transits are fitted. The O−C swings by ±9.3 min
(p = 3.9×10⁻³⁸, still 5.2×10⁻²⁰ without the worst transit), so TTVs are
flagged. With no epoch missing between transits, the cycle count is unique.

![TOI-216 sectors 1-6 with the TTV search](img/ttv-toi216-s1-6.png)

The auto-optimized window (0.48 d, only ~2.4–3× the 4.7 h transit duration)
still let the biweight filter partially fit the transit, flattening the depth
and leaving small symmetric bumps on either side of the aligned transits
(panel 7). The window-length grid search is calibrated against generic
injected transits (duration 0.05–0.5 d), not against this specific candidate's
long, shallow one, so "3×" from that search is not a guaranteed safety
margin — Hippke & Heller (2019) report measurable depth bias persisting past
that ratio for biweight. A fixed `--window-length 1` (d) — about 5–6× the
duration — fixes it: fewer in-transit points fall inside each window, so the
local robust mean isn't pulled toward the transit.

## Shallow transits: QATS

Per-transit fits need every transit to stand out on its own. When fewer than
half of the covered transits can be fitted, the TTV search also runs a
quasi-periodic automated transit search
([QATS; Carter & Agol 2013](https://doi.org/10.1088/0004-637x/765/2/132),
`quicklook/qats.py`). On a grid of an eighth of a transit duration, it finds
the sequence of transit times that maximises the summed box S/N, with each
spacing allowed within P ± `ttv_delta`, and picks the number of transits by
S/N = S<sub>M</sub>/√M. Weak transits then add up while each may shift. On
15 synthetic 0.4 ppt transits with a ±72 min TTV (per-transit S/N ≈ 3),
per-transit fits time 3–4 and QATS finds all 15 with a median error of
~20 min. QATS times carry no individual errors, so they are saved as
`qats_times`, `qats_epochs` and `qats_oc` (with `qats_snr`, `qats_n_transits`
and `qats_ran`) but do not enter the O−C test.

## River diagram

Whenever an ephemeris is timed, `<name>_river.png` is written next to the
summary figure. Each row is one orbit and each column a phase bin within
±3 transit durations of the linear prediction, coloured by flux. A strictly
periodic transit is a vertical stripe; TTVs make it wiggle or drift, and a
slightly wrong period makes it slant. Orbits without data are blank rows.
Fitted mid-times are circled and single-event detections marked with a cross.
The O−C panel on the right shares the epoch axis; it is measured against the
weighted linear fit through the fitted times, while the river is centred on
the input ephemeris. TTVs smear the phase-folded transit, which is how they
bias box searches ([Leleu et al. 2021](https://doi.org/10.1051/0004-6361/202141471)).
Regenerate the example below with `uv run scripts/plot_river_example.py`.

![River diagram of a synthetic ±72 min TTV](img/ttv-river.png)

## Diagnostic figures for active stars

On young, spotted stars the global detrending leaves residuals larger than the
transits, so TLS locks onto variability and the per-transit fits above have
nothing to time. With `--ttv-search`, QuickLook therefore also times the
transits on the **raw** (normalised) flux (`quicklook/ttv_local.py`):

- Each transit is fitted with a trapezoid plus its own cubic baseline over
  ±0.3 d (±1.2 transit durations for transits longer than 6 h). The baseline is
  projected out of each window, which equals the joint least-squares fit.
- The ephemeris is the timed one (custom, TLS or chain) when at least 3
  transits were fitted. Otherwise it is the TOI ephemeris or `--custom-ephem` (skipped with
  `--mask-ephem`, which cuts those transits out).
- A grid over (duration, common offset) of all transits stacked checks the
  ephemeris and sets the duration. The grid runs from 0.75 to 6 h and extends
  (to at most 16 h or P/4) to twice the duration estimate, and while its best
  duration sits on the last row, so transits of 8-9 h are not forced to fit a
  shorter box.
- Visits are blocks of data separated by more than 5 d (usually sectors).
  Each visit gets one mean offset, and each transit its own, scanned over
  ±6 h (capped at P/4).
- Errors are calibrated by injection: 10 transits per visit at random phases
  away from the real ones, recovered with the same fit. The error used is the
  larger of the formal error and the 68th percentile of |recovered − injected|.
  On spotted stars the formal errors are several times too small.
- A χ² test of a straight line through the visit means flags TTVs that only
  show up between sectors.

Two byproduct figures are written next to the main one:

| File | Content |
|------|---------|
| `*_ttv.png` | O−C of single transits (dots; × = SNR < 3 or at the scan edge) and visit means (squares); duration × offset map; per-visit offset scans |
| `*_ttv_transits.png` | Every transit after removing its own baseline, with the fitted trapezoid |

TOI-6109 (a ~3 d, up to 40 ppt rotator) shows why this matters. TLS on
sectors 18, 58 and 85 peaks at 18.4 d on spot residuals. Timing b and c with
their published ephemerides instead gives:

```bash
ql run --name TOI-6109 --sectors 18,58,85 --exptime 120 --ttv-search \
  --custom-ephem 2458791.0538 0.001 5.690476 0.00001 1.75 0.2 --save
```

![TTV diagnostics of TOI-6109 b](img/ttv-diagnostics-toi6109b.png)

The visit means of b are +6 ± 8, +170 ± 4 and +18 ± 2 min from the published
ephemeris. The stacked map shows two ridges, at 0 and +170 min. In S58 b is
late while c is early (+2, −28 and +54 min for c). The S18 single-transit
errors are large (132 min calibrated σ) because spot residuals there make false
dips. This is why the visit means are the quantity to trust.

The extra `*_tls.h5` fields are `ttv_local_source`, `ttv_local_period`,
`ttv_local_t0`, `ttv_local_duration`, `ttv_local_best_offset`,
`ttv_local_visit_{epochs,oc,err,snr}`, `ttv_local_visit_chi2`,
`ttv_local_visit_pvalue` and `ttv_local_{epochs,oc,err,snr,usable}` (days).

## Figure layout

When at least 3 transits are fitted (and the target is not `mono`/`duo`):

| Panel | Default | TTV layout |
|-------|---------|------------|
| 4 | Flattened light curve + TLS transits | Transits highlighted at their fitted times |
| 7 | Odd/even transits | Every transit aligned on its own fitted mid-time, coloured by epoch, with the binned median |
| 8 | Secondary eclipse | O−C (minutes) with errors, amplitude and p-value; red when TTVs are detected; notes other cycle counts that also fit |
| 9 | Summary | Adds TTV source, mean period, transits timed, TTV amplitude, p-values and the number of cycle solutions |

The odd/even and secondary-eclipse checks are not shown in this layout. Run
without `--ttv-search` to see them.

## Saved outputs

These fields are added to `*_tls.h5`:

| Field | Description |
|-------|-------------|
| `ttv_search` | `True` |
| `ttv_source` | `tls`, `chain`, or empty if nothing was timed |
| `ttv_detected` | TTVs significant by both p-values **and** passing the vetting (period match, no rotation alias, median per-transit S/N ≥ 10, and with `--ttv-null` the empirical null) |
| `ttv_detected_raw` | TTVs significant by both p-values, before vetting |
| `ttv_beta` | Red-noise factor applied to every `ttv_tc_errs` (≥ 1) |
| `ttv_anomaly_snrs`, `ttv_n_anomalous` | Per-transit in-transit residual bump (σ) and the number ≥ 4σ |
| `ttv_spot_crossing` | True if the TTV vanishes without the anomalous transits (vetoed); None if none are anomalous |
| `ttv_period_match` | Timed period within 1% of a catalogue period (`None` if none is known) |
| `ttv_rotation_alias` | Timed period aliases the rotation period (`None` if unknown) |
| `ttv_snr_median`, `ttv_low_snr` | Median per-transit S/N of the timed transits, and whether it is below 10 (`None` if nothing was timed) |
| `ttv_amplitude`, `ttv_rms` | Half the O−C peak-to-peak and the O−C RMS (days) |
| `ttv_pvalue`, `ttv_pvalue_robust` | χ² p-value of a linear ephemeris, and the same without the worst transit |
| `n_ttv_transits` | Number of fitted transits |
| `ttv_period`, `ttv_t0` | Weighted linear ephemeris through the fitted times |
| `ttv_delta` | Half-width of the mid-time search window (days) |
| `ttv_epochs`, `ttv_tcs`, `ttv_tc_errs`, `ttv_durations`, `ttv_depths`, `ttv_snrs`, `ttv_oc` | Per-transit fits |
| `ttv_n_cycle_solutions`, `ttv_alt_periods` | Number of cycle-count solutions and the periods of the alternatives |
| `ttv_n_unfitted`, `ttv_unfitted_epochs` | Covered epochs whose fit failed, masked over their whole timing window (set with `--iterative`) |
| `n_fitted_transits`, `n_unfitted_transits` | Per iterative candidate: transits masked at fitted times, and unfitted epochs masked over their window |
| `ttv_oc_slope_rho`, `ttv_oc_slope_p`, `ttv_oc_curvature_rho`, `ttv_oc_curvature_p` | Spearman correlation of the O−C with the out-of-transit raw-flux slope and curvature at each transit |
| `ttv_oc_rotation_p` | F-test p-value for O−C following a sinusoid in the rotation phase (NaN without a rotation period) |
| `ttv_null_ran` | True if `--ttv-null` ran (only on a raw detection) |
| `ttv_null_status`, `ttv_null_n_controls` | `not_run`, `untested` or `tested`, and the number of finite off-phase statistics (0–3) |
| `ttv_null_control_methods` | For each phase, `transit_fit`, `timing_score` or `untested` |
| `ttv_fixed_shape` | Whether GP timing fixed the folded depth and the ephemeris duration |
| `ttv_local_slopes`, `ttv_local_curvatures`, `ttv_rotation_phases` | Per timed epoch, relative flux per day, relative flux per day² and rotation phase (fractional part of mid-time divided by the rotation period). Unavailable values are NaN. |
| `ttv_oc_depth_rho`, `ttv_oc_depth_p`, `ttv_oc_rotation_phase_rho`, `ttv_oc_rotation_phase_p` | Spearman correlations with the saved depths and phases. Constant depth gives NaN. The rotation veto uses the circular sinusoid test. |
| `ttv_null_statistic` | The real test statistic: the larger of `ttv_pvalue` and `ttv_pvalue_robust` |
| `ttv_null_fap`, `ttv_null_n_injections`, `ttv_null_n_requested` | Empirical false-alarm probability (1 + k)/(1 + n), usable injections, injections requested |
| `ttv_null_injection_statistics`, `ttv_null_injection_reaches` | Statistic of each injection (NaN if < 3 timed), and whether any is as significant as the real one |
| `ttv_null_control_phases`, `ttv_null_control_statistics`, `ttv_null_control_fires` | Off-phase controls, their statistics, and whether any passes the 1e-3 threshold |

The GUI's TLS summary page shows `TTV [min]` (red when detected) and `p_TTV`
columns, which can be sorted and filtered.

## Empirical null for active stars

On spotted young stars the timing errors are too small even after β or the
gp-joint covariance, and the χ² test rejects a linear ephemeris for windows
that hold no transit at all. In a per-sector gp-joint search of young cluster
members, the test fired on 26 of 154 sectors of known young hosts, and
windows shifted half a period from the transit gave p-values down to 1e-135.

`--ttv-null N` builds a null from the light curve itself when the raw test
fires:

1. The real timing windows (±δ plus half a duration) are cut out.
2. **Off-phase controls**: the same timing at the found period, shifted by
   0.25, 0.5 and 0.75 in phase. There is no transit there. A control that
   passes the threshold means the test fires on variability.
3. **Injections**: N constant-period transits with the fitted depth and
   duration, at random phases far enough from the cut windows. They have no
   TTV by construction. The empirical false-alarm probability is
   (1 + k)/(1 + n), where k of the n usable injections are at least as
   significant as the real signal. Its smallest value is 1/(n + 1).

The timing method is the real one: gp-joint reuses the rotation covariance
learned for the real fit (learned once), and the trapezoid fits reuse the
real β. The injections use a fixed random seed, so reruns are identical.

A GP transit fit requires a detectable dip. If it cannot time three distinct
off-phase epochs, Quicklook checks each covered window for a flux difference
between the expected ingress and egress. It projects the flux onto the timing
derivative of the fitted template using the same GP covariance. The resulting
offsets and errors test whether variability can mimic a timing pattern even in
the absence of a dip. This fallback applies only to controls. Windows need
coverage of both edges and a local baseline. Each control records its method.

A requested null with zero usable controls and zero usable injections is
`untested` and blocks a vetted detection. The raw verdict is preserved.
Either a usable control or a usable injection gives `tested`; inspect both
counts to see which evidence contributed. The FAP is NaN without injections.

When the null ran, the detection is also rejected if the O−C rank-correlates
with the out-of-transit flux slope (p < 0.01), the signature of spot-driven
shifts (Holczer et al. 2015), or follows the rotation phase (F-test p < 0.01).
These diagnostics are saved for every timed target but change the verdict only
with `--ttv-null`.

```
ql run --name TOI-580 --sector 34 --flatten-method gp-joint --ttv-search --ttv-null 20 --save
```

Limits: random-phase injections do not test variability locked to the transit
phase (an orbital period near a multiple of the rotation period; see
`ttv_rotation_alias`). Each control and injection costs one timing fit, so N = 20 adds 23 fits to the
TTV step; it runs only for raw detections.

### Worked example on Kepler photometry

The figure uses the repository's KIC 6184894 Q15 photometry with an injected
2.8-day transit train and a sinusoidal timing variation of 17.3 minutes.
The upper panel shows the fitted O−C and one-sigma errors. Below, the three
diamonds correspond to phases 0.25, 0.5 and 0.75. None of the 20 constant-period
injections reached the observed statistic, giving an empirical FAP of 1/21.
The phase-0.25 transit-fit control nevertheless crossed the veto threshold.
The phase-0.75 control used the timing-score fallback.

![Fitted timing residuals and the three off-phase and twenty injection control statistics on Kepler Q15 photometry](img/ttv-gp-null-example.png)

Reproduce the figure from the repository root with
`OPENBLAS_NUM_THREADS=1 python -m scripts.plot_ttv_null_example`.

## Validation on young planets

A blind run on the 263 transiting hosts younger than 1 Gyr in the NASA
Exoplanet Archive (TGLC PSF photometry, `--quality-bitmask hardest`, one
sector each) timed 22 hosts on their catalogue period or on variability.
Without β or vetting, 7 were flagged. On the 15 hosts consistent with a
linear ephemeris, the median O−C χ²/dof was 2.9: the white-noise errors were
too small by about 1.7×. With β (median 1.19, up to 2.25) the median χ²/dof
drops to 1.4. WASP-14, WASP-178, TOI-4153 and Kepler-616 are no longer
flagged. HIP 67522 and TIC 434398831 timed stellar variability (1.42 d and
1.78 d against planets at 6.96/14.3 d and 3.69/6.21 d), and the period check
rejects them. HAT-P-70 (χ²/dof 7.6 after β, 8 transits) is still flagged
although no TTVs are published for it. Treat a single-sector FFI detection as
a candidate for follow-up, not a result.

**Rate against Kepler.** `ql ttv-rate <dir>` compares a batch's detection
rate (targets with ≥ 3 timed transits) with the Kepler TTV catalogue
([Mazeh et al. 2013](https://doi.org/10.1088/0067-0049/208/2/16): 130 of 1960
KOIs with highly significant TTVs, 143 including small short-period
modulations, 7.3%). One TESS sector is far less sensitive than twelve Kepler
quarters, so a rate well above Kepler's points to false alarms. It also
reports the Spearman rank correlation between orbital period and TTV
amplitude among detections, which should not be negative (Mazeh et al. find
the TTV period correlated with orbital period and amplitude). On the young-host
batch, the pre-vetting outputs (`biweight_hardest`, 39 timed targets) give
7/39 = 18% (95% CI 7.5–34%), p = 0.02 for a rate this high at Kepler's, while
the vetted run (`notch_hard`, 42 timed) gives 1/42 = 2.4% (0.1–13%),
consistent with Kepler.

## Caveats

- The p-value is only as good as the timing errors. β corrects for
  correlated noise in the out-of-transit light curve, not for noise that
  occurs only during transits (spot crossings). Spot crossings, flares and
  detrending residuals inside one transit can shift its fitted time. Check the
  aligned-transit panel before trusting a detection.
- TTVs larger than δ (one duration) are pinned to the window edge and skipped.
  For such systems the transits are usually also missed by TLS. Chaining
  single events (with `--single-event-search`) uses a one-duration tolerance
  too.
- Depth and duration are fitted per transit and stored, but not yet tested for
  variation.

## Large TTVs

The default ±1-duration window misses transits displaced by more than about
one duration from the linear ephemeris, for example TOI-4504 c, whose TTVs
reach ±2 d on an 83 d orbit with 7.5 h transits. `--ttv-window N` searches
±N durations instead, capped at 0.45 P so that the windows of neighbouring
transits never overlap:

```bash
ql run --name TOI-4504.01 --sector all --exptime 120 --ttv-search --ttv-window 7 --save
```

A wider window tries more mid-times, so noise dips pass a fixed SNR cut more
often. The per-transit depth SNR cut therefore rises with the window width to
keep the false-alarm probability per window equal to that of SNR 3 over ±1
duration, counting one independent trial per duration (`snr_threshold`): about
3.3 at ±3 durations, 3.5 at ±7 and 3.6 at ±10. In pure-noise simulations this
keeps accepted false fits at 1–2% of epochs up to ±10 durations, where a fixed
SNR 3 cut accepts 11%. The cut applied is saved as `ttv_snr_min` next to
`ttv_delta`.

A wider window cannot recover transits that are too shallow to detect one at
a time (TOI-1408 c, for example, is 87 ppm deep). Those need a search that
stacks transits along a non-linear ephemeris (QATS) or a photodynamical model.

### Joint rotation-GP timing on variable stars

GP timing removes upward outliers from each likelihood window before fitting.
The cutoff is six times the larger of the window's robust scatter (scaled MAD)
and the cadence's flux error above the window median. The same rule applies to
controls and injections.

With `--ttv-fixed-shape`, the duration comes from the ephemeris being timed.
Quicklook estimates one depth from an exposure-integrated trapezoid on the
folded, flattened flux, then holds both values fixed while fitting each
mid-time on the raw flux with its local GP baseline. Large timing excursions
can smear the fold and bias this depth. The default shared-shape fit estimates
depth and duration jointly with the mid-times.

Combine `--flatten-method gp-joint` and `--ttv-search` to fit transit times
on raw photometry at native cadence, including 20 s observations. The timing
seed follows the usual order of precedence (unmasked custom ephemeris, GP-TLS
detection, or the optional single-event chain). Choose `--ttv-window` wide
enough to include the expected timing excursions and leave out-of-transit
photometry to constrain the stellar rotation covariance.

The timing fit learns the GP hyperparameters once outside the possible transit
windows. Each covered epoch has its own center and local GP likelihood. A
trapezoid averaged over each exposure has a common depth and duration across
epochs. Reported timing errors propagate shared-shape uncertainty and use the
residual scatter within each window, conditional on the GP hyperparameters.
A window may report less scatter than the GP predicts, but never less than
the 1% tail of what the GP allows for that many cadences, so a short window
that is quiet by chance cannot shrink its error. Epochs that fail the SNR,
edge, error or coverage cuts after the fit are dropped and the shared depth
and duration are refit once without them.
The aligned-transit panel uses the fitted baseline for display. The raw-flux
cubic diagnostic provides an independent timing comparison where its cadence
and window coverage criteria are met.

Injection tests on quality-filtered Kepler Q14/Q15 photometry of KIC 6184894
and KIC 7303287 calibrate the errors. Across 375 timed injections, the
residual divided by the reported error has a standard deviation of 1.00, and
the nominal 68% intervals cover 72.8%. Regenerate both figures with
`OPENBLAS_NUM_THREADS=1 python -m scripts.plot_ttv_gp_calibration`.

![Aligned transits and recovered versus injected mid-times](img/ttv-gp-injection-recovery.png)

![Timing residuals and interval coverage by quarter](img/ttv-gp-calibration.png)

TOI-6109 b (about 1.9 ppt deep, P = 5.69 d, on a 40 ppt, 3 d rotator; Dattilo
et al. 2025, arXiv:2509.15313) shows the method at its limit. Against the
published linear ephemeris the sector 58 transits arrive about 3 h late,
beyond the default +-1 duration window, so widen the window:

```bash
ql run --name TOI-6109 --sectors 18,58,85 --exptime 120 --flatten-method gp-joint \
  --period-limits 0.1 50 --ttv-search --ttv-window 3 \
  --custom-ephem 2458791.0538 0.001 5.690476 0.00001 1.75 0.2 --save
```

![TOI-6109 Quicklook report with joint-GP transit timing](img/ttv-gp-toi6109-report.png)

Six transits are timed, with per-transit S/N 3.6 to 5.5. Against the published
ephemeris they fall at +178 and +183 min in sector 58 and +4 to +32 min in
sector 85. Epoch 193 (-74 min) is a false timing: its real, late transit runs
into a 5 h data gap and fails the coverage check, so a noise dip just above the
S/N threshold is fitted instead. Vetting rejects the TTV claim because the
median per-transit S/N is below 10. The raw-flux cubic diagnostic and transit
gallery below give the independent comparison; their visit means are relative
to the run's own fitted linear ephemeris, not the published one.

![TOI-6109 local cubic TTV diagnostic](img/ttv-gp-toi6109-diagnostics.png)

![TOI-6109 individual-transit gallery](img/ttv-gp-toi6109-transits.png)

A blind joint-GP search over 0.1-50 d does not find either planet first: TLS
peaks at 28.9 d (SDE 19.2) on a single event at the start of sector 18. With
`--iterative --max-planets 3` (no `--custom-ephem`), the second candidate is
planet b at 5.6897 d (SDE 14.3), with a smeared 1.15 ppt depth:

![TOI-6109 b recovered as the second iterative candidate](img/ttv-gp-toi6109-iterative-b.png)

Planet c (P = 8.54 d) is not recovered. Masking b with `--mask-ephem` and
searching iteratively gives 40.16 d (SDE 10.0) as the second candidate. Its
epoch coincides with one transit of c, but the fold is noise:

![Second iterative candidate with b masked: no recovery of c](img/ttv-gp-toi6109-masked-b.png)

Three things work against the blind search here. Hour-scale TTVs between
sectors smear a strictly periodic fold. `--mask-ephem` masks one T14 around
the linear ephemeris, so b's late sector 58 transits leak through. And the
sectors are only median-normalized before stitching: a single rotation GP,
with one amplitude and one mean, models all three sectors, although the
variability roughly doubles in sector 85. Dattilo et al. recover both planets
with BLS on Notch/LOCoR-detrended data over 0.5-30 d.

Giving each sector (`--gp-segment-gap 10`) or each orbit (`--gp-segment-gap 0.5`)
its own GP filter and mean does not change this. b is again the second
iterative candidate (5.6897 d, SDE 12.5), and c is not found with or without
b masked. In every run the top candidates are seeded by a ramp of about
13 ppt over the first ~2 h of sector 18 (BTJD 1790.66-1790.75), which neither
the rotation GP nor the per-segment polynomial absorbs.

Trimming 0.25 d from every edge of the data and of gaps longer than 1 d
(`--edge-cutoff 0.25`) removes that ramp, and the blind search then recovers both
planets:

| Run (`--period-limits 0.1 50 --iterative --max-planets 3 --edge-cutoff 0.25`) | Candidate 1 | Candidate 2 | Candidate 3 |
|---|---|---|---|
| blind | **b** 5.6896 d, SDE 12.4 | 31.24 d, SDE 10.7 | **c** 8.5397 d, SDE 13.2 |
| b masked (`--custom-ephem ... --mask-ephem`) | 25.99 d, SDE 10.8 | 32.44 d, SDE 12.1 | **c** 8.5397 d, SDE 11.9 |
| b masked, `--gp-segment-gap 10` | 35.58 d, SDE 10.0 | 31.94 d, SDE 11.2 | **c** 8.5397 d, SDE 13.3 |

c's TLS mid-time lands 3.5 h before the paper's T0 projected onto sector 18,
consistent with its TTVs; its fold is 1.4 ppt deep against the paper's 1.9 ppt.
The long-period candidates are not real: each folds a few residual edge or
gap features.

```shell
ql run --name TOI-6109 --sectors 18,58,85 --exptime 120 --flatten-method gp-joint \
  --period-limits 0.1 50 --iterative --max-planets 3 --edge-cutoff 0.25 --save
```

![TOI-6109 c recovered as the third iterative candidate with --edge-cutoff 0.25](img/ttv-gp-toi6109-edge-cutoff-c.png)

## References

- Agol & Fabrycky (2018), transit timing and duration variations (review, Handbook of Exoplanets), arXiv:1706.09849
- Examples of each cause, as cited there: Cochran et al. (2011), Kepler-18; Ballard et al. (2011), Kepler-19; Fabrycky et al. (2012), Kepler-30; Mills et al. (2016), Kepler-223; Dawson et al. (2021), TOI-216; Doyle et al. (2011), Kepler-16; Dawson et al. (2014), Kepler-419; Nesvorný et al. (2012), Kepler-46; Nesvorný et al. (2013), KOI-142
