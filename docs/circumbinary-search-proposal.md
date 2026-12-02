# Proposal for a circumbinary planet search

Add an opt-in `--circumbinary-search` flag to `ql run`. A planet orbiting an eclipsing binary can transit either moving star. Even when the planet's orbital period is well constrained, its transit times, depths, and durations can vary. The proposed flag selects a dedicated search immediately after light-curve loading, before generic detrending or the periodic transit search.

Example invocation once implemented:

```bash
ql run --name TOI-1338 --circumbinary-search --save
```

## Search and outputs

1. Estimate the binary period and fit the primary and secondary eclipses separately. Fit the secondary eclipse phase to accommodate eccentric binaries. Measure individual eclipse times, subtract the binary light-curve model, and retain the original flux and cadence quality flags.
2. Search the residuals for individual dips over a range of durations. Record midtime, duration, depth, signal-to-noise ratio, measurement uncertainties, and binary phase. Flag events near eclipse edges for inspection against the original flux.
3. Rank trial planet periods and conjunction epochs by how well the detected events fit transit windows for either star, using the fitted binary geometry. Account for observing gaps and ambiguous host-star assignments. Report competing period aliases and retain individual events when the data cannot constrain a period.
4. With `--save`, write the event table and a diagnostic figure showing the annotated light curve, transit close-ups, folded primary and secondary eclipses, and observed-minus-calculated eclipse times for each star.

## Reproduction benchmark

Use the original Kepler photometry and the discovery baseline for Kepler-34 (KIC 8572936) and Kepler-35 (KIC 9837578). The benchmark needs a Kepler light-curve input path into the same search used for TESS. Withhold published planet ephemerides and event times during the search.

Compare the recovered events with the three transits in Figure 1 and four in Figure 2. Match detections one-to-one to published events and report timing offsets, missed events, and unmatched detections. Inspect the transit close-ups and eclipse timing residuals against the corresponding photometric panels. The radial-velocity panels and photodynamical model curves require spectroscopy and a joint dynamical fit. [Welsh et al. (2012), Figures 1–2](https://arxiv.org/pdf/1204.3955#page=9) · [Quicklook issue #75](https://github.com/jpdeleon/quicklook/issues/75)
