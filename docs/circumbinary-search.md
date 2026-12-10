# Circumbinary Search

A planet orbiting both stars of an eclipsing binary (a circumbinary planet)
does not transit on a fixed period. The stars move around their common
centre of mass, so the planet crosses a different part of the sky each time
and can transit either star. Its transit times shift by hours to days
between conjunctions, durations change with the stars' speeds across the
sky, and the planet can cross both stars at a single conjunction or miss
them entirely. A periodic search such as TLS, which stacks transits at one
period, therefore misses these planets.

`--circumbinary-search` takes a different route for a detached eclipsing
binary:

1. it fits the two-star eclipse model to the light curve;
2. it searches what is left, transit by transit, for individual dips;
3. it ranks orbit hypotheses that could connect those dips.

The output is a list of individual events to vet, not a planet
detection. On real binaries most events are eclipse residuals or
systematics; see [Validation](#validation).

This mode is separate from the rest of `ql run`. It does not make the
quicklook figure or run TLS, and it accepts only the options listed under
[Options](#options).

## Quick start

The binary fit uses `pizzetti`, from the `tdv` extra:

```bash
pip install 'quicklook-package[tdv]'
```

```bash
# TESS SPOC 2-minute light curves from MAST, with a catalog binary ephemeris
ql run --name "TIC 260128333" --circumbinary-search --sectors 4-12 --exptime 120 \
    --eb-catalog binaries.csv --save

# Local Kepler files (one --lc-file per quarter)
ql run --name KIC8572936 --circumbinary-search --eb-catalog binaries.csv \
    --lc-file q4_llc.fits --lc-file q5_llc.fits --save

# K2 EVEREST v2; --sector selects the campaign
ql run --name "EPIC 219394517" --circumbinary-search --pipeline EVEREST --sector 7 --save
```

Without `--save`, the command prints the fitted binary period and the
numbers of events and orbit hypotheses. With `--save` it also writes
`<target>_circumbinary.zip` to `--outdir` (see [Outputs](#outputs)).

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `--circumbinary-search` | off | Run this mode instead of the normal pipeline. |
| `--eb-catalog CSV` | none | Binary priors; one row must match `--name` (see [EB catalog](#eb-catalog)). |
| `--lc-file FITS` | none | Local light-curve file; repeat for several segments. Replaces the MAST download. |
| `--pipeline` | `SPOC` | Archive source: `SPOC`, `TESS-SPOC` or `EVEREST` (K2). |
| `--sector` | latest | One TESS sector or K2 campaign, or `all`. |
| `--sectors` | none | A list such as `4-12` or `4,5,10`. |
| `--exptime` | any | Cadence in **seconds** (for example `120`, `1800`); needed when several cadences overlap. |
| `--fluxtype` | `pdcsap` | `pdcsap` (EVEREST: `FCOR`) or `sap` (EVEREST: `FRAW`). |
| `--quality-bitmask` | `hard` | Mission quality mask (`none`, `default`, `hard`, `hardest`). |
| `--save`, `--outdir`, `--overwrite` | off, `.`, off | Write the ZIP; refuse to replace an existing one unless `--overwrite`. |

Any other `ql run` option given on the command line is rejected with
"Unsupported circumbinary options". `--sector`, `--sectors` and `--exptime`
select archive products and cannot be combined with `--lc-file`.
`--eb-catalog` and `--lc-file` require `--circumbinary-search`.

### Input light curves

Accepted FITS files are Kepler and TESS SPOC/TESS-SPOC light curves
(`PDCSAP_FLUX` or `SAP_FLUX`) and K2 EVEREST v2 (`FCOR` or `FRAW`). Times
must be BJD TDB; they are converted to full BJD using each file's
`BJDREFI`/`BJDREFF` (EVEREST: BJD − 2454833). Every file must have the same
`OBJECT`, and overlapping cadences are refused, so pick one product per
segment. Each file needs at least 20 usable cadences. When `--name` is a
`TIC`, `KIC` or `EPIC` number it must match the files. For an archive
search, a result more than 1″ from the target is refused, so a crowded
search needs exact local files.

For EVEREST, the default `hard` mask drops cadences flagged by the
spacecraft mask or excluded from the EVEREST fit (bit 23). This removes
their raw and corrected flux from the output. To inspect a real eclipse
that may have been flagged, rerun with `--quality-bitmask none`. This
retains otherwise usable bit-23 cadences and disables spacecraft quality
filtering.

## EB catalog

The catalog is a CSV with a `target` column and one matching row per run.
Spaces and case in names are ignored (`TIC 260128333` matches
`tic260128333`). Every column except `target` is optional, and other
columns (source, uncertainties) are kept as provenance in the output.

| Column | Unit | Use |
| --- | --- | --- |
| `period_days` | days | Binary period. Give it with `epoch_bjd`, or neither. |
| `epoch_bjd` | full BJD TDB | A primary-eclipse time. |
| `secondary_phase` | 0–1 | Secondary eclipse phase; otherwise found from the data. |
| `eccentricity`, `omega_deg` | –, degrees | Starting orbit shape. |
| `inclination_deg` | degrees | Starting inclination. |
| `radius_sum_over_a` | – | (R_A + R_B)/a, starting value. |
| `radius_ratio` | – | R_B/R_A, starting value. |
| `flux_ratio` | – | F_B/F_A in the observed band, starting value. |
| `mass_ratio` | – | M_B/M_A for orbit linking; otherwise 0.25, 0.5, 1 and 2 are tried. |

```csv
target,period_days,epoch_bjd,source
KIC8572936,27.79578193,2454979.72301,Welsh et al. 2012 binary ephemeris
TIC260128333,14.608582815613214,2458585.1666739844,Prsa2022 v1.0
```

The second row is TOI-1338, from the [TESS EB catalog](https://archive.stsci.edu/hlsp/tess-ebs)
(Prša et al. 2022); add 2,457,000 to its BTJD epochs.

The geometry values are only starting points; the fit is free to move
them. Without a period and epoch, the search finds them with box least
squares (0.6 d to the lesser of 100 d and half the time span), corrects a
half-period detection when alternate eclipses differ in depth, and fits
both the found period and twice it, keeping the better fit. Supply the
catalog ephemeris when it is known: it is faster and avoids aliases.

## How it works

1. **Normalize.** Each file is split at gaps longer than 0.5 d, and pieces
   with fewer than 20 cadences are dropped. Each piece is divided by a 3-day
   running median.
2. **Fit the binary.** One eccentric Keplerian orbit is shared by both
   eclipses. Two limb-darkened `pizzetti` occultations, with the occulting
   and occulted star swapped at secondary eclipse, give the binary flux
   `(v_A + L v_B)/(1 + L)`. Here `v_A` and `v_B` are the visible fractions
   of each star and `L = F_B/F_A`. The fit is integrated over each exposure
   and uses only cadences near the two eclipses. It has eight free
   parameters: mid-time and period shifts, the radius sum (as a fraction of
   the periastron separation), the radius ratio, the impact parameter (in
   units of R_A + R_B), the eccentricity, ω and the flux ratio. It runs from
   two starting geometries, the catalog/photometric one and a grazing
   near-equal-star one, and keeps the lower robust (soft-L1) cost. A model
   with no eclipse deeper than three times the median error is rejected.
3. **Time the eclipses.** The fitted eclipse shape is shifted, with a local
   linear baseline, to time each fully covered primary and secondary
   eclipse. The result is a table of observed-minus-calculated (O − C)
   times.
4. **Search two reductions.** Every piece is searched twice for single
   dips with the [single-transit detector](single-transit.md), which
   requires S/N ≥ 7 and a BIC advantage ≥ 10 over a step or ramp, and keeps
   at most five events per pass:
    - *subtracted*: the binary model removed, then re-flattened with a
      3-day window;
    - *masked*: the original flux flattened independently with all eclipse
      cadences masked. An event whose window touches a masked cadence is
      discarded.

    Detections from the two passes whose centres fall within half the
    shorter duration are paired one to one. The subtracted-pass measurement
    is kept when both exist (`primary_pass`).

5. **Measure each event.** Every event gets a local exposure-integrated
   trapezoid fit with a linear baseline (`local_fit`). It also gets
   independent depths from the raw aperture flux and from the masked
   reduction, its binary phase, and whether it overlaps an eclipse or a
   recurring eclipse contact.
6. **Link events.** Pairs of events, at least one outside eclipse, seed
   trial planet orbits. Each orbit is circular, prograde and coplanar, with
   a period from 3 binary periods to the larger of 30 binary periods and
   twice the time span, and the planet may cross either star. Each
   hypothesis is scored:
    - +3 per out-of-eclipse match, or +0.25 per in-eclipse match;
    - minus half the squared timing and log-duration discrepancies;
    - −2 per crossing that the data cover and are sensitive enough to see,
      but that has no dip.

    The best 20 hypotheses are kept. The [design notes](circumbinary-search-proposal.md#interpreting-orbit-hypotheses)
    give the full rules.

## Outputs

The console line is
`<target>: binary period <P> d, <N> candidate events, <M> orbit hypotheses`.
The ZIP contains:

| File | Contents |
| --- | --- |
| `search.json` | Everything below, as JSON (`target`, `sources`, `catalog`, `binary_fit`, `orbit_search`, `events`). |
| `lightcurve.csv` | Per cadence: `time` (BJD TDB), `flux`, `raw_flux`, `error`, `quality`, `source`, `normalized_input`, `normalized_error`, `binary_model`, `eclipse_mask`, `residual_flux` (subtracted) and `masked_flat_flux` (masked). |
| `lightcurve.png` | Normalized flux with the binary model; both reductions with event times marked. |
| `eclipses.png` | Primary and secondary eclipses folded with the fit, and eclipse O − C in minutes. |
| `events/0001.png`, … | Per event, in `events` order: raw aperture flux above, both reductions below, ±2 durations. |

`sources` records each input file: mission, archive ID, segment, pipeline,
flux column, quality mask, exposure and cadences used. `binary_fit` holds
`period_days`, `epoch_bjd`, `secondary_phase`, `eccentricity`, `omega_deg`,
`inclination_deg`, `radius_sum_over_a`, `radius_ratio`, `flux_ratio` and
`eclipse_timings`. Each timing has `eclipse`, `cycle`, `predicted_bjd`,
`oc_days` and `timing_error_days`. Without a catalog period, `binary_fit`
also lists `trial_periods_days`.

`events` is sorted by decreasing S/N. Times are BJD TDB, durations are in
days, and depths are fractional:

| Field | Meaning |
| --- | --- |
| `t0`, `duration`, `depth`, `snr` | Detection from the single-event search. |
| `delta_bic_null`, `delta_bic_systematics` | BIC advantage of a transit over a flat baseline, and over the better of a step and a ramp. |
| `primary_pass` | `residual` (subtracted) or `masked`: which reduction the top-level values come from. |
| `masked_detection` | The paired masked-pass detection, if any. |
| `local_fit` | Trapezoid fit: centre, duration and depth with one-sigma errors, or null if it could not be fitted. |
| `raw_depth`, `comparison_depth` | Depth in the raw aperture flux and in the masked reduction (null without coverage). |
| `comparison_points` | Masked-reduction cadences inside the event window; 0 means the masked pass says nothing. |
| `binary_phase`, `eclipse_overlap` | Phase from primary eclipse; whether the window touches an eclipse. |
| `contact`, `recurrent_contact` | Eclipse contact (ingress or egress) the window touches, and whether another binary cycle shows the same. |
| `source`, `exposure_days`, `n_in`, `dist_to_gap` | Input file index, cadence, in-window points and distance to the nearest gap. |

`orbit_search` holds `period_bounds_days`, `mass_ratios` and up to 20
`hypotheses`. Each hypothesis has `score`, `mass_ratio`, `period_days`
(null when only one conjunction is linked), `trial_period_days`,
`conjunction_bjd` and `distinct_conjunctions`. It also has `matches`, each
with a one-based event number, a host star `A` or `B`, a conjunction, a
predicted duration and a timing discrepancy, and
`detectable_missing_crossings`.

## Example: TOI-1338

TOI-1338 (TIC 260128333) is a 14.6-day eclipsing binary with a
circumbinary planet ([Kostov et al. 2020](https://arxiv.org/abs/2004.07783)).
Using the catalog row above:

```bash
ql run --name "TIC 260128333" --circumbinary-search --sectors 4-12 --exptime 120 \
    --eb-catalog binaries.csv --save
```

```text
TIC260128333: binary period 14.6087536 d, 4 candidate events, 20 orbit hypotheses
```

The fit gives e = 0.149, ω = 119°, R_B/R_A = 0.23 and F_B/F_A = 0.004, and
times 22 eclipses. The four events, by decreasing S/N:

| BTJD | Duration (h) | Depth (ppt) | S/N | Pass | In eclipse | Note |
| --- | ---: | ---: | ---: | --- | --- | --- |
| 1526.737 | 4.9 | 2.5 | 10.5 | subtracted | yes | eclipse residual |
| 1471.557 | 2.7 | 3.9 | 9.1 | masked | no | masked-only; origin unverified |
| 1541.347 | 4.5 | 2.6 | 9.0 | subtracted | yes | eclipse residual |
| 1579.059 | 10.0 | 2.8 | 9.0 | subtracted | no | published sector 10 transit |

The published sector 10 transit is recovered, about 24 minutes from its
published centre. The sector 6 transit is missed. This matches the
[validation report](circumbinary-validation.md#known-planets).

![TOI-1338: light curve with binary model, and both reductions with event times](img/circumbinary-toi1338-lightcurve.png)

![TOI-1338: folded primary and secondary eclipses with the fit, and eclipse O − C](img/circumbinary-toi1338-eclipses.png)

![TOI-1338: the sector 10 transit in the raw aperture flux and both reductions](img/circumbinary-toi1338-event.png)

## Vetting events

Most events are not planets. Before taking one further:

- **Eclipse overlap.** Distrust events with `eclipse_overlap` or
  `recurrent_contact`: a small error in the eclipse model leaves dips at
  the same binary phase in every cycle.
- **Both reductions.** A real transit should appear in both. If
  `comparison_points` is 0, the masked pass could not test the event.
- **Raw versus corrected depth.** A dip that is much deeper or shallower in
  `raw_depth` than in the corrected flux points to the light-curve
  pipeline.
- **Gaps and edges.** Events near a gap (small `dist_to_gap`) or at a
  momentum dump are suspect.
- **Pixels.** Check that the flux loss is centred on the target in the
  target-pixel file. In the catalog pilot the only surviving event failed
  this check.
- **Orbit hypotheses.** These are discrete aliases under a simple circular,
  coplanar model. The host star and cycle count are often ambiguous. On
  Kepler-34 the top hypothesis assigned the wrong host to one of three
  published transits.

## Troubleshooting

The binary fit needs both eclipses covered, ideally over several binary
cycles. A single TESS sector holds fewer than two cycles of a 14-day
binary, and the quality mask can remove an eclipse. Typical errors:

| Error | Cause and fix |
| --- | --- |
| `Could not fit either binary period alias; supply a catalog ephemeris` | The BLS ephemeris was wrong or too few eclipses were covered. Add an `--eb-catalog` row and more sectors. |
| `No data in an expected eclipse window` | No cadences at the primary or secondary phase. Add sectors, or try `--quality-bitmask default`. |
| `Insufficient eclipse coverage for a joint binary fit` | Fewer than 25 cadences in the two eclipse windows. |
| `No resolved binary eclipse in the fitted model` | The fitted eclipses are shallower than three times the median error; the target may not be an eclipsing binary at this period. |
| `Archive search includes neighboring targets` | The MAST search returned another star; download the target's FITS and use `--lc-file`. |
| `Overlapping cadences` | Two products cover the same time; pass `--exptime` or one file per segment. |

For TOI-1338, sector 10 alone fails without a catalog row (no period
alias fits) and with one (an eclipse window has no data). Sectors 4–12
with the catalog row run.

## Validation

The [validation report](circumbinary-validation.md) has the details.

- **Known planets.** With binary information only, the search recovered 3/3
  covered published transits of Kepler-34, 2/4 of Kepler-35 and 1/2 of
  TOI-1338. Each target also gave extra dips, mostly overlapping
  eclipses.
- **Injections.** Recovery of injected 1–6 ppt, 3–8 h transits ranged from
  18/24 on one K2 binary to 0/24 on a fresh TESS binary. Simulated null
  light curves gave up to 7 false triggers per 8 curves.
- **Catalog pilot.** Five catalogued TESS binaries produced one event for
  review. Pixel-level vetting excluded it, leaving an empty shortlist.

These are small samples. They describe how the search behaves; they are
not a completeness or false-alarm rate.

## Limitations

- Detached binaries only: the model has no ellipsoidal variation,
  reflection or spots, so contact and semi-detached binaries leave large
  residuals.
- The binary fit is photometric. Eccentricity and inclination can be
  degenerate without radial velocities or catalog values.
- The duration grid extends to about 1.5 days. A piece shorter than the
  three-day detrending window can still be searched if it has at least
  20 usable cadences. A dip needs baseline coverage on both sides.
- Orbit linking assumes a small planet on a circular, coplanar,
  non-interacting orbit. Eccentric, inclined or precessing planets need a
  photodynamical model.
- Not available in the web GUI.

## Python API

```python
from quicklook.circumbinary import search, save_results
from quicklook.circumbinary_io import catalog_row, read_curves
from quicklook.circumbinary_orbits import link_events

prior = catalog_row("binaries.csv", "KIC8572936")  # {} without a catalog
frame, sources = read_curves(["q4.fits", "q5.fits"], "hard", "pdcsap")
binary_fit, events = search(frame, sources, prior)
orbits = link_events(frame, binary_fit, events, prior)
save_results("KIC8572936_circumbinary.zip", "KIC8572936", frame, sources,
             prior, binary_fit, events, overwrite=False, orbits=orbits)
```

## See also

- [Design notes and Kepler reference figures](circumbinary-search-proposal.md)
- [Validation report](circumbinary-validation.md)
- [Eclipsing binaries in the TDV search](tdv-search.md#eclipsing-binaries), for
  precession of a binary in a triple
- [Welsh et al. (2012)](https://arxiv.org/abs/1204.3955), Kepler-34 and
  Kepler-35
