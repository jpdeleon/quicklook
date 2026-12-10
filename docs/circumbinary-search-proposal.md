# Circumbinary search: design notes

This page is the original proposal, kept for the method details and the Kepler reference figures. For usage, options and outputs see [Circumbinary Search](circumbinary-search.md).

Add an opt-in `--circumbinary-search` flag to `ql run`. A planet orbiting an eclipsing binary can transit either moving star. Even when the planet's orbital period is well constrained, its transit times, depths, and durations can vary. The proposed flag selects a dedicated search immediately after light-curve loading, before generic detrending or the periodic transit search.

## Single-target usage

The first implementation fits a shared eccentric binary orbit and measures individual events. Install the `tdv` extra for `pizzetti`. Supply a catalog CSV with one matching target row to initialize the binary ephemeris, or let the search estimate it by box least squares. Use full BJD (TDB) for `epoch_bjd` and days for `period_days`. Optional starting values are `secondary_phase`, `eccentricity`, `omega_deg`, `inclination_deg`, `radius_sum_over_a`, `radius_ratio` (B/A), and `flux_ratio` (B/A). Additional source and uncertainty columns are retained as provenance. The fit currently uses these values as starting estimates.

```csv
target,period_days,epoch_bjd,source
KIC8572936,27.79578193,2454979.72301,Welsh et al. 2012 binary ephemeris
```

```bash
ql run --name KIC8572936 --circumbinary-search --eb-catalog binaries.csv --lc-file q4.fits --lc-file q5.fits --save
ql run --name "EPIC 219394517" --circumbinary-search --pipeline EVEREST --sector 7 --save
```

For K2, `--sector` selects the campaign. Archive retrieval defaults to the latest matching segment. Use `--sector all` or an explicit segment list and select a single cadence with `--exptime` in seconds if products overlap. EVEREST v2 supplies corrected flux (`FCOR`), raw comparison photometry (`FRAW`), and raw measurement errors (`FRAW_ERR`). The input preserves flags marking outliers and transits excluded from the EVEREST fit. [EVEREST product documentation](https://luger.dev/everest/fitsfiles.html)

With `--save`, the result is a single `<target>_circumbinary.zip` containing the fit and event list (`search.json`), quality-selected photometry, model, residuals and independently masked reduction (`lightcurve.csv`), and an overview plot. Event epochs use full BJD TDB, durations use days, and depths are fractional. Each chunk is searched twice with the same single-event detector, on the binary-subtracted flux and on independently flattened flux with eclipses masked. Masked-pass windows crossing a masked cadence are discarded. Closest centers within half the shorter duration are paired one-to-one. The top-level event measurements use the residual fit when available. `primary_pass` identifies that measurement and `masked_detection` stores the masked fit when available. Inspect eclipse overlap, comparison-window coverage, and raw versus corrected depths when vetting events. The orbit hypotheses and their limits are described below. Survey-wide validation belongs with the catalog runs.

For TESS SPOC archive photometry:

```bash
ql run --name TOI-1338 --circumbinary-search --save
```

The [validation report](circumbinary-validation.md) records recovery on known planets, injection and false-alarm tests, and pixel-level vetting of the catalog pilot.

## Search and outputs

1. **Prepare the photometry and binary priors.** Read a versioned catalog row keyed by TIC or KIC. Convert the primary eclipse epoch to the light curve’s time system and retain the source, uncertainty, and component convention for each measurement. Use the period and epoch to predict eclipse windows, then refine them on the observed data. Optional priors include eccentricity components, inclination, fractional radii, passband flux ratio, and mass ratio. Where an ephemeris is missing, seed it with a box least squares search and check for a half-period alias. Preserve exposure lengths, flux errors, quality flags, and gaps.

2. **Fit the detached binary.** Use one eccentric Keplerian orbit for both eclipses. Jointly fit the period, primary epoch, inclination, scaled sum of radii, radius ratio, and eccentricity components. These set the conjunction times and projected velocities, including unequal eclipse durations. Evaluate two limb-darkened `pizzetti` occultations, swapping the visible background star and occulter at secondary eclipse. If their visible fractions are `v_A` and `v_B` and the out-of-eclipse flux ratio is `L = F_B/F_A`, the binary flux is `(v_A + L v_B)/(1 + L)`. Include aperture dilution where known and integrate over each exposure. Share the geometry across segments, fit segment baselines, and use flux ratios appropriate to each passband. With the shape fixed, measure individual eclipse time shifts and uncertainties. This extends the existing circular-shape binary TDV fitter. [Quicklook binary model](https://github.com/jpdeleon/quicklook/blob/main/quicklook/tdv_eb.py)

3. **Search and check the residuals.** Save the original flux, binary model, and flattened residuals. Independently mask primary and secondary eclipse windows in the original observations and flatten the remaining flux. Scan both reductions for dips across a range of durations. For each event, compare original photometry and both reductions, recording coverage in each. A masked interval carries no evidence for or against a dip. Flag features that recur at binary ingress or egress. Record event time, duration, depth, uncertainties, signal-to-noise ratio, and binary phase.

4. **Link events.** Scan trial planet periods and conjunction epochs for the initial coplanar search. Use a measured or trial stellar mass ratio to place each star around the barycenter. Score timing and duration agreement with crossings of either star, allowing two crossings during one conjunction. Penalize a missing event only where coverage and sensitivity support detection. Retain isolated dips, alternative host assignments, and period aliases.

5. **Save the evidence.** With `--save`, write machine-readable event measurements, orbit rankings, binary-fit parameters, both reductions, and coverage flags. Plot the annotated light curve, original and residual transit close-ups, folded stellar eclipses with their fits, and observed-minus-calculated eclipse times with uncertainties.

## Reproduction benchmark

Use the original Kepler photometry and the discovery baseline for Kepler-34 (KIC 8572936) and Kepler-35 (KIC 9837578). The benchmark needs a Kepler light-curve input path into the same search used for TESS. Withhold published planet ephemerides and event times during the search.

Compare the recovered events with the three transits in Figure 1 and four in Figure 2. Match detections one-to-one to published events and report timing offsets, missed events, and unmatched detections. Inspect the transit close-ups and eclipse timing residuals against the corresponding photometric panels. The radial-velocity panels and photodynamical model curves require spectroscopy and a joint dynamical fit. [Welsh et al. (2012), Figures 1–2](https://arxiv.org/pdf/1204.3955#page=9) · [Quicklook issue #75](https://github.com/jpdeleon/quicklook/issues/75)

Before surveying new targets, freeze search thresholds and include TOI-1338 as a TESS control. Inject transits before eclipse removal, including near ingress and egress, and measure recovery and false alarms. The catalog survey, vetting, and ranked candidate shortlist are tracked in [issue #80](https://github.com/jpdeleon/quicklook/issues/80).

## Reference output figures

These figures show the observed signals the blind search should recover. The triangles mark approximate transit centers read from Welsh et al. and the colors identify the published host star. The close-ups use a common flux scale within each system to show how transit depth and duration vary. Each bottom row folds the stellar eclipses using the published binary ephemeris. Blind recovery and eclipse-timing residuals remain implementation milestones. [Welsh et al., Figures 1–2](https://arxiv.org/pdf/1204.3955#page=9)

Each point is a finite, zero-quality-flag Kepler long-cadence PDCSAP measurement from Q4–Q8. The overview uses each quarter's median flux for normalization. The transit panels use the median flux 7–13 hours either side of the labeled center and show deviations in parts per thousand. [Kepler-34 light curves at MAST](https://archive.stsci.edu/missions/kepler/lightcurves/0085/008572936/) · [Kepler-35 light curves at MAST](https://archive.stsci.edu/missions/kepler/lightcurves/0098/009837578/)

![Kepler-34 light curve, three published transit windows, and folded stellar eclipses](img/circumbinary-kepler-34.png)

![Kepler-35 light curve, four published transit windows, and folded stellar eclipses](img/circumbinary-kepler-35.png)

### Single-target diagnostics

The ZIP includes an eclipse-fold and timing-residual figure (`eclipses.png`) and one raw/subtracted/masked close-up per event, numbered in JSON order. Each event retains the search measurement and adds a local exposure-integrated trapezoid fit with a linear baseline. Its center (BJD TDB), duration (days), and fractional depth have formal one-sigma errors conditional on fixed ingress fraction and independent errors, scaled up for excess scatter. Insufficient baseline, a bound-limited fit, or a singular fit yields a null local fit. The binary timing table uses time shifts of the fitted, folded eclipse shape with a local linear baseline. It requires both eclipse wings and both flanks. Contact flags identify a fitted event window intersecting a model contact and recurrence at that contact in a distinct binary cycle.

### Interpreting orbit hypotheses

The `orbit_search` object retains up to 20 hypotheses. Every original dip remains available in `events`, including isolated and eclipse-overlapping events. Event IDs in a hypothesis are one-based positions in that list. Supply `mass_ratio` as M_B/M_A in the EB catalog if known. Otherwise the search tries 0.25, 0.5, 1 and 2. Radius and flux ratios have separate meanings.

The linker projects the two stars from the eccentric binary fit and assumes a small planet on a circular, prograde, coplanar Keplerian orbit. It tests planet periods from three binary periods to the larger of 30 binary periods and twice the observation span. These are search bounds. Pairs of observed centers and trial host assignments seed a conjunction epoch and integer cycle aliases. At least one seed must be outside stellar eclipse. Events can join either star in the same conjunction. Timing agreement uses the projected separation divided by relative speed, with a tolerance of half the detected duration plus one exposure. Predicted durations use the projected chord and local relative speed, allowing a factor of three for the measured width. Accelerated motion during a long or grazing transit can violate this approximation.

The ranking score adds 3 per out-of-eclipse match or 0.25 per eclipse-overlapping match, subtracts half the sum of squared normalized timing and log-duration discrepancies, and subtracts 2 per detectable missing crossing. For that penalty the model must predict a nongrazing crossing of a previously matched star, with coverage in the core and both flanks, sufficient local precision for the shallowest matched depth on that star, and no comparable flux loss. The score is a heuristic. Single-conjunction solutions have a null `period_days`; `trial_period_days` records the evaluated geometry. Multi-conjunction periods are discrete aliases conditional on the assumptions. Full interacting orbits, eccentric planets, and inclined or precessing planet orbits require further modeling.
