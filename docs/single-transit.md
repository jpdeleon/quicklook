# Single-transit search

Transit Least Squares (TLS) needs about three transits, so a planet whose
transit appears only once or twice in the data is never found reliably by the
periodic search. With `--single-event-search` (CLI) or the **Single-transit
search** checkbox (GUI), QuickLook also looks for individual dips, pairs two
matching dips into a duotransit, and classifies each target.

This is tracked in [issue #42](https://github.com/jpdeleon/quicklook/issues/42).

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jpdeleon/quicklook/blob/main/notebook/single_transit_search.ipynb) Example notebook: [`notebook/single_transit_search.ipynb`](https://github.com/jpdeleon/quicklook/blob/main/notebook/single_transit_search.ipynb) runs both examples below.

## How it works

The search runs after TLS on its own detrended light curve (see
[Detrending](#detrending)), using `quicklook/single_event.py`:

1. **Box search over a stellar duration grid.** A box is slid across the light
   curve for 12 log-spaced durations. The range runs from grazing transits at
   half the longest gap-free stretch of data (not the total span, which can be
   years for stitched sectors) up to eccentric orbits at ~1000 d, using the
   ExoFOP stellar density (see [Stellar density](#stellar-density)) and capped
   at 1.5 d. Long-period transits can be much shorter or longer than the usual 1-12 h
   ([Talens, Aigrain et al. 2025](https://doi.org/10.3847/2515-5172/ae2305)).
2. **Red-noise-aware SNR.** Each trial's depth is divided by the larger of the
   white-noise expectation and the robust scatter of box depths across the
   whole light curve at that duration, so correlated noise does not create
   false events.
3. **Gap and edge exclusion.** A trial needs at least 0.1 d (or a quarter of
   the duration, if longer) of data on both sides, so dips at a data edge or gap
   edge are not reported, while a long transit just after the data start still
   is.
4. **Systematics test.** The strongest peaks with SNR ≥ 7 have their centre
   and duration refined, then are fitted locally with a transit model and with
   step and quadratic-ramp models (all on a linear baseline; the step position
   is scanned). An event is kept only if the transit beats the better systematics
   model by ΔBIC ≥ 10, in the spirit of
   [Foreman-Mackey et al. 2016](https://doi.org/10.3847/0004-6256/152/6/206).
5. **Period lower limit.** For the strongest event, `P min` is the smallest
   period whose other transits would all fall outside the covered data. Data
   gaps can hide a second transit, so this can be shorter than the distance to
   the far data edge.
6. **Duotransit pairing** (`quicklook/duo.py`). Two events whose depths agree
   within 3σ (each event's σ is depth/SNR plus a 5% systematic floor) and whose
   durations agree within a factor of 1.5 form a duotransit. Their separation
   ΔT allows periods ΔT/n. An alias is dropped if any of its other predicted
   transits lands in covered data
   ([Cooke et al. 2020](https://doi.org/10.1093/mnras/staa3569);
   [Hawthorn et al. 2024](https://doi.org/10.1093/mnras/stad3783)). The rest are
   weighted by P<sup>-5/3</sup> (transit probability × log-uniform period
   prior) and by how likely the observed duration is for a transit at that
   period around the host star
   ([Osborn et al. 2016](https://doi.org/10.1093/mnras/stw137)), with a tail for
   eccentric orbits. Finally the partial data each survivor does not rule out (a
   predicted transit cut by a gap edge or too thinly sampled to count as
   covered) are tested: a box with the events' mean depth and duration is laid
   on those cadences, and the alias weight is multiplied by exp(−Δχ²/2), where
   Δχ² is the chi-square with the box minus without
   ([Kovács 2019](https://doi.org/10.1051/0004-6361/201935349)). A half-seen dip
   at the predicted time favours the alias, and flat data there disfavour it.
   |Δχ²| is capped at 100 because the box is only an approximate shape.

## Stellar density

The duration grid, the detrending window floor and the duo alias ranking all
depend on the host's mean density. It comes from ExoFOP, first as M/R³ and
otherwise from log g and R (ρ ∝ g/R), trying every stellar-parameter row for
each method in turn. When neither is available the search no longer assumes
solar density silently: it logs a warning and uses a log-normal prior,
log₁₀ ρ ~ N(0, 0.5 dex), whose 2σ range (0.1–10 ρ☉) spans late M dwarfs to
subgiants. With the prior the duration grid and the window cover that range,
and the duo duration likelihood is averaged over it. The prior is on log
density rather than linear density, since a linear prior on the circular
density biases the impact parameter and radius ratio
([Gilbert et al. 2022](https://doi.org/10.3847/1538-3881/ac7f2f)). Densities
measured from the transit itself
([Sandford & Kipping 2017](https://doi.org/10.3847/1538-3881/aa94bf)) need a
full fit and are left to it. The source is saved as `stellar_density_source`.

## Detrending

The pipeline's detrending window is tuned for TLS: short enough to remove
stellar variability, often 3x a catalogue duration or 0.5-1 d. A window shorter
than ~3x the transit duration eats into the transit
([Hippke et al. 2019](https://doi.org/10.3847/1538-3881/ab3984)), and even a
3x window sags into a long dip near a data edge (TOI-2180 b in sector 48). So
the single-event search detrends the raw light curve itself
(`quicklook/single_event_detrend.py`). TLS and the default figure keep the
pipeline's flattened light curve.

1. **Window choice.** The biweight window is raised to at least 3x the longest
   trial duration for the host star (~2.9 d for a Sun-like star), unless
   - you set `--window_length` (or the GUI window field) yourself, or
   - the star rotates fast (a Lomb-Scargle peak with power ≥ 0.1 below 2 d),
     since a wide window would leave the variability in.
2. **Duration cap with a warning.** If the window is still shorter than 3x the
   longest trial duration, the first pass only tries durations up to
   window / 3 and logs a warning.
3. **Mask and re-detrend.** Detected events are masked (event plus one
   half-duration on each side), the trend is interpolated across them, as the
   [wotan documentation](https://github.com/hippke/wotan) recommends, and the search is
   repeated with the full duration grid. The mask only grows between passes,
   so an event first found too short is re-measured at its real duration (up to
   3 passes).

The single-event trend is drawn as a dashed green line on panel 1 of the
mono/duo figure, labelled with the window and whether events were masked.

## Classification

| `event_class` | Meaning |
|---------------|---------|
| `periodic` | TLS found a signal with SDE ≥ 7 and at least 3 transits |
| `duo` | No periodic signal; two consistent events with at least one allowed alias |
| `mono` | No periodic signal; at least one single event, but no consistent pair |
| `none` | None of the above |

Two transits are not enough for `periodic`: TLS can fit P = ΔT with exactly two
transits, but that is just one of the ΔT/n aliases, which the duo pairing lists
instead.

An event that coincides with a TLS transit is "explained". For a `periodic`
target, any unexplained event is still reported, and a second figure,
`*_mono.png`, shows the strongest one. Several events with no consistent pair
are reported as `mono`, and the strongest event is the one described.

Duotransits need both transits in the light curve, so stitch the sectors with
`--sectors` (e.g. `--sectors 19,48 --exptime 120`) or `--sector all`.
`--each-sector` runs each sector separately and can only find single events.

## Example

TOI-2180 b (P ≈ 261 d) transits once in TESS sector 48, 0.25 d after the data start:

```bash
ql run --name TOI-2180 --sector 48 --single-event-search --save
```

![TOI-2180 sector 48, mono layout](img/single-transit-toi2180-s48.png)

The search finds one 22 h, 4 ppt event (SNR 50) that beats a step model by
ΔBIC ≈ 3100. TLS reports SDE 14.6 but with a single transit, so the target is
`mono`. `P min` is 12.4 d rather than ~25 d because a second transit at that
period would fall in the mid-sector gap. Panel 1 also shows why longer
detrending windows matter for long transits: the 3 d biweight trend sags into
the dip and leaves shoulders on either side.

TOI-2180 b also transits in sector 19, 780.5 d (3 × P) earlier. Stitching the
two sectors gives a duotransit:

```bash
ql run --name TOI-2180 --sectors 19,48 --exptime 120 --single-event-search --save
```

![TOI-2180 sectors 19+48, duo layout](img/duo-transit-toi2180-s19-48.png)

The two events agree in depth (4.1 and 3.7 ppt) and duration (21.2 and 22.1 h).
Of the 780.49/n aliases, 31 survive the coverage check (P ≥ 25.2 d). With the
host's density (0.24 ρ<sub>☉</sub>), the true period, 260.16 d (n = 3), is the
most likely at 39%, but 390.24 d (n = 2) is close at 31% and 195.12 d (n = 4)
gets 20%. Two sectors alone cannot settle the period. A third sector, or a
targeted observation at a predicted time, would.

## Figure layout

For a `periodic` (or `none`) target the 9-panel figure is unchanged. For a
`mono` or `duo` target these panels change:

| Panel | Default | Mono layout | Duo layout |
|-------|---------|-------------|------------|
| 1 | Raw light curve + trend | Same, with the event shaded and the single-event trend (dashed) | Same, both events shaded |
| 4 | Flattened light curve + TLS transits | Single-event detrended light curve with the event shaded | Same, both events shaded |
| 5 | TLS periodogram | Single-event SNR vs time, threshold and detected events | Same |
| 7 | Odd/even transits | Zoom on the event with the transit model and the best systematics model (with ΔBIC) | Both events overlaid on their own T0, with depth and duration ratios |
| 8 | Secondary eclipse | Periods not excluded by the data, with `P min` | Allowed aliases ΔT/n and their relative probability |
| 9 | Summary | Class, event T0, duration, depth, SNR, ΔBIC, `P min`, gap distance and radius estimate | Class, both T0s, ΔT, mean duration and depth, depth ratio, SNRs, number of aliases, most likely P, `P min`, radius estimate |

When the light curve spans separate sectors (any gap longer than 10 d), the
time panels (1, 4 and 5) use a broken x-axis: one sub-panel per sector, a
shared flux axis and diagonal break marks, so years-long gaps do not squeeze
each sector into a sliver. Orbit gaps and consecutive sectors stay on one axis.
The helper (`quicklook/broken_axis.py`) is ported from
[allesfitter2](https://github.com/jpdeleon/allesfitter2/blob/main/allesfitter/plot_utils.py).

## Saved outputs

When the search is enabled, these fields are added to `*_tls.h5`:

| Field | Description |
|-------|-------------|
| `single_event_search` | `True` |
| `event_class` | `none` / `mono` / `duo` / `periodic` |
| `n_events` | Number of individually detected events |
| `n_unexplained_events` | Events not coinciding with a TLS transit |
| `single_event_t0`, `_duration`, `_depth`, `_snr` | Strongest unexplained event (days, fraction) |
| `single_event_delta_bic_null`, `_delta_bic_systematics` | BIC margin over a flat baseline and over the best step/ramp model |
| `single_event_dist_to_gap` | Distance to the nearest data gap or edge (days) |
| `p_min` | Period lower limit (days): the shortest allowed alias for a duo, otherwise from the strongest unexplained event; NaN without one |
| `event_t0s`, `event_durations`, `event_depths`, `event_snrs` | All detected events |
| `duo_t0s`, `duo_delta_t`, `duo_depth_ratio` | The duotransit pair (empty/NaN otherwise) |
| `n_aliases`, `p_aliases`, `p_alias_weights` | Allowed periods ΔT/n and their normalised weights |
| `p_alias_template_dchi2` | Per alias: χ² with the box at its partially covered predicted transits minus without (0 if there are none; < 0 favours the alias) |
| `p_best` | Most likely alias (days) |
| `single_event_window` | Biweight window used by the single-event detrending (days) |
| `single_event_window_reason` | `floor` (raised to 3x the longest trial duration), `pipeline` (already wide enough), `user` or `fast rotator` |
| `single_event_max_duration` | Longest trial duration in the first pass (days) |
| `single_event_redetrended` | `True` if events were masked and the light curve re-detrended |
| `stellar_density` | Density used, in solar units (the prior's centre when unknown) |
| `stellar_density_source` | `exofop_mass_radius`, `exofop_logg_radius` or `prior` |
| `stellar_density_sigma_dex` | 1σ width in dex: 0 for catalogue values, 0.5 for the prior |

The GUI's TLS summary page shows `Class`, `N_ev`, `P_min [d]` and `N_alias`
columns, plus `SE win [d]` (the single-event detrending window), which can be
sorted and filtered (e.g. type `duo` under Class).

## Period posteriors with MonoTools (optional)

The alias weights above are a ranking, not a posterior. For a real period
posterior, `--monotools` (with `--single-event-search`) hands the strongest
mono or duo detection to [MonoTools](https://github.com/hposborn/MonoTools)
(Osborn et al. 2022), which fits a transit model with the period marginalised
over the gaps a mono allows or over the ΔT/n aliases of a duo, using the
stellar density as a prior. MonoTools 1.0.0 requires Lightkurve 1.11 and SciPy 1.12. Install it in a separate
environment and point Quicklook to its Python executable:

```sh
uv venv --python 3.10 ~/.venvs/monotools
uv pip install --python ~/.venvs/monotools/bin/python 'MonoTools==1.0.0' 'setuptools<81'
export QUICKLOOK_MONOTOOLS_PYTHON="$HOME/.venvs/monotools/bin/python"
```

MonoTools 1.0.0 raises a `NameError` in `compute_period_gaps` for a mono
transit on a continuously observed sector. A two-sector duo smoke test also
raised a cadence-key `KeyError` in MonoTools' `init_GP` for a short light
curve. Quicklook records `failed` for these fits. Sampling takes minutes per target. Without the package, or if the fit fails,
the run continues and `monotools_status` records why.

| Key | Meaning |
|---|---|
| `monotools_status` | `ok`, `unavailable` (not installed), `failed` or `skipped` (not mono/duo) |
| `monotools_p_median`, `monotools_p_lower`, `monotools_p_upper` | Weighted 50th, 16th and 84th percentiles of the period (days) |
| `monotools_alias_periods`, `monotools_alias_probs` | Per period gap (mono) or alias (duo): median period and posterior probability |

The adapter (`quicklook/monotools_adapter.py`) follows the `pymc` branch API
(`lightcurve.multilc.stack`, `fit.monoModel.add_mono`/`add_duo`,
`sample_model`, `trace.posterior["per_00"]` and `["logprob_marg_00"]`); its
tests use a stub module, so check it against your installed MonoTools version.

## Caveats

- A single transit gives only a lower limit on the period, never a TLS period.
- Alias weights are a ranking, not a posterior: they assume uniform impact
  parameter, a simple eccentricity tail and the catalogue stellar density
  (or the broad prior, which flattens the ranking, when ExoFOP has none).
  For a posterior, use `--monotools` (see above).
- Hard quality-flag masking already removes momentum-dump cadences, so they
  show up as gaps; check `single_event_dist_to_gap` for events close to one.
- No detrending separates a long transit from variability on similar
  timescales. A 22 h, 4 ppt transit on a 2 ppt, P = 6 d signal comes out ~25%
  shallow; on a P = 20 d signal it is recovered. For fast rotators the
  pipeline window is kept, so long transits there can be missed.
- Scattered light, flares on the way down and residual detrending artefacts can
  still pass the systematics test. Always look at the event zoom (panel 7).
- Scattered light dims many stars at the same time, which one target cannot
  tell apart from a transit. For a batch, run `ql shared-epochs <dir>` (see
  [batch processing](batch.md)) to flag events that several stars share.
