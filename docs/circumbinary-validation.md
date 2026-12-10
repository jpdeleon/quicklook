# Circumbinary transit-search validation

Five cataloged TESS binaries produced one event for pixel-level review and an empty candidate shortlist. The dip appeared in two aperture extractions, but the pixels with the greatest flux loss were displaced from the binary in both. This small pilot measures search and vetting behavior. Its yield cannot establish a planet occurrence rate.

## Catalog pilot

Use the Prša TESS EB v1.0 catalog, signal ID 1, with sector 1 coverage, morphology coefficient below 0.35, a binary period of 4–12 days, TESS magnitude 8–12, and measured primary and secondary positions from the two-Gaussian fit. Sort by numeric TIC ID and select the first five. Add 2,457,000 to the catalog epoch and compute secondary phase as the secondary minus primary position modulo one. Search the sector 1 TESS-SPOC 30-minute light curve for each target using those binary priors. [Versioned input catalog](https://archive.stsci.edu/hlsps/tess-ebs/hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv)

| TIC | Frozen fitter (e5b04b9) | Revised fitter (b027d7b) | Events returned by revised search |
| --- | --- | --- | ---: |
| 38937499 | Unresolved eclipse fit | Fit completed | 0 |
| 39018208 | Unresolved eclipse fit | Fit completed | 0 |
| 52079677 | Fit completed | Fit completed | 0 |
| 92349924 | Unresolved eclipse fit | Fit completed | 1 |
| 92352621 | Unresolved eclipse fit | Fit completed | 0 |

The original optimizer could move both modeled stars clear of eclipse. The revision fits the primary impact parameter in units of the sum of the stellar radii and expresses that sum as a fraction of the periastron separation. A second starting geometry allows shallow eclipses between grazing stars. The five targets informed this revision.

**TIC 92349924.** The residual event is centered at BTJD 1342.512, with a fitted duration of 2.8 hours and depth of 9.5 parts per thousand. Raw aperture depths are 10.6 and 10.4 parts per thousand in the 30-minute and two-minute products respectively, measured within 0.055 days of BTJD 1342.506. For each pixel, subtract the median inside that window from the mean of the two flank medians, using flanks 0.11–0.28 days from the center and quality-zero cadences. At both cadences the brightest difference pixel is about 2.5 pixels from the target position. Applying the same calculation to the known secondary eclipse places the peak within one pixel of the target. The event difference forms a broad diagonal feature across the stamp. Its spatial pattern fails the on-target check, so the event is excluded. The data leave its physical cause unresolved. [30-minute target pixels at MAST](https://archive.stsci.edu/hlsps/tess-spoc/s0001/target/0000/0000/9234/9924/hlsp_tess-spoc_tess_phot_0000000092349924-s0001_tess_v1_tp.fits) · [Two-minute target pixels at MAST](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2018206045859-s0001-0000000092349924-0120-s_tp.fits)

![Pixel-level flux loss during the stellar eclipse and the residual event in two TESS extractions](img/circumbinary-tic92349924-difference.png)

## Known planets

The search received binary information only. All three systems had been used in development. Both fitter revisions returned the counts below. Kepler comparisons use the published windows in Welsh et al. Figures 1–2. For TOI-1338 the independent timing reference is Wang & Liu Table 1. [Welsh et al.](https://arxiv.org/pdf/1204.3955#page=9) · [Wang & Liu](https://arxiv.org/abs/2404.18415)

| System and photometry | Matched published windows / covered windows | Other reported dips |
| --- | --- | --- |
| Kepler-34, Q4–Q8 long cadence | 3 / 3 | 11, all overlapping stellar eclipses |
| Kepler-35, Q4–Q8 long cadence | 2 / 4 | 10, including 8 overlapping stellar eclipses |
| TOI-1338, sectors 4–12 SPOC two-minute | 1 / 2 | 2, both overlapping stellar eclipses |

For TOI-1338 the sector 10 event was found at BTJD 1579.059, about 24 minutes from the published center. The sector 6 event at 1483.905 was missed. Sector 3 has no two-minute coverage and is excluded from the denominator. An initial TESS-SPOC 30-minute run on the available sectors in 1–12 with a binary ephemeris derived from sectors 4–5 failed the original binary-fit check. The two-minute run used the Prša catalog ephemeris.

## Injections and false alarms

Use the committed benchmark runner with one mission-delivered FITS file, quality mask `hard`, and seed 80081. Inject one exposure-integrated trapezoid per realization into the mission flux before **both** binary fitting and flattening. Use depths of 1, 3, and 6 parts per thousand, durations of 3 and 8 hours, and two placements per duration either clear of eclipse or straddling a stellar contact. For each duration and placement class, reuse the same two centers across depths. This is 24 trials per light curve, conditional on sampled windows with local baseline coverage. EVEREST injections measure sensitivity downstream of the mission pipeline.

Refit each realization using the same binary prior as its unmodified control. Count a new recovery when a returned center is within half an injected duration and the unmodified control has no trigger in that window. Retain the normal search thresholds (S/N 7 and a BIC advantage of 10 over the systematics model) and the normal maximum of five accepted events per contiguous chunk. For eight planet-free null realizations per input, reuse the observed timestamps, formal errors, baseline, fitted binary and median phase-binned eclipse residual. Generate noise with robust out-of-eclipse scatter and lag-one correlation, resetting at gaps. These simulations omit complex stellar and instrumental variability. Triggers in unmodified real light curves are reported separately from false triggers in the simulated nulls.

| Fitter and target | New recoveries / 24 | Clear / 12 | Contact / 12 | Simulated false triggers (8 curves) | Triggers in unmodified data |
| --- | ---: | ---: | ---: | ---: | ---: |
| e5b04b9, EPIC 219394517 (development) | 16 | 8 | 8 | 0 | 5 |
| e5b04b9, EPIC 212173112 (held out) | 1 | 0 | 1 | 7 | 5 |
| b027d7b, EPIC 219394517 (repeat) | 17 | 8 | 9 | 0 | 5 |
| b027d7b, EPIC 212173112 (repeat) | 1 | 0 | 1 | 7 | 5 |
| b027d7b, TIC 140659980 (held out) | 4 | 2 | 2 | 4 | 0 |


EPIC 212173112 was held out of initial development and had five sham triggers, all inside stellar eclipses. Three injected windows coincided with sham triggers for the original fitter. The raw per-trial matches and sham coincidences are available in the results bundle.

TIC 140659980 was selected as the next TIC under the pilot selection rule before inspecting its photometry. On that fresh target the revised search recovered four 6-ppt, three-hour injections and missed all eight-hour injections. Its nulls produced four out-of-eclipse triggers across two of eight realizations. This is too little evidence to estimate a survey-wide false-positive rate. In particular, clean-looking dips outside stellar eclipses still require independent source checks.

## Independent eclipse-masked search

The two-pass search runs the same detector separately on each reduction, with the original thresholds and a limit of five events per pass per chunk. A masked-pass event must have an eclipse-free fitted window. The residual pass can still recover events that overlap stellar eclipses. Each injected trial is compared with the unmodified light curve searched in the same mode. The table counts distinct recovered injections and distinct null triggers after pairing coincident events.

| Target | Residual recoveries / 24 | Two-pass recoveries / 24 | Residual false triggers / 8 curves | Two-pass false triggers / 8 curves |
| --- | ---: | ---: | ---: | ---: |
| EPIC 219394517 | 17 | 18 | 0 | 0 |
| EPIC 212173112 | 1 | 4 | 7 | 7 |
| TIC 140659980 | 4 | 7 | 4 | 4 |
| TIC 144000467 | 0 | 0 | 0 | 0 |

At search revision `2c88577`, the independent pass added seven recoveries across the four targets. Every residual-pass recovery was retained, and the 32 simulated null light curves produced the same 11 distinct false triggers. The first three rows replay the identical injection windows and null realizations used above. TIC 144000467 was the next eligible TIC under the pilot selection rule and was selected before inspecting its sector 1 photometry. Each target contributes only two distinct centers per duration and placement class. The fresh target yielded zero recoveries even at the highest tested depth of 6 ppt. These results do not establish survey-wide completeness.

Kepler-34 and Kepler-35 retain the same event lists by center, including the same three and two published windows. TOI-1338 gains a 2.7-hour masked-only event at BTJD 1471.557 (S/N 9.1), outside the two covered reference windows. Its origin is unverified. The sector 6 published transit is still missed. The five-target catalog pilot retains the single displaced TIC 92349924 event, leaving the vetted shortlist empty.

## Reproduction

The results bundle contains the selected catalog rows, source-product checksums, event lists, per-injection matches, simulated null events, and the empty machine-readable shortlist. The original JSON files are grouped by fitter commit. The `two-pass/` directory contains the paired-search benchmarks, catalog-pilot and known-planet events, and the new TESS prior. [Results bundle](data/circumbinary-validation.zip) · [Benchmark script](https://github.com/jpdeleon/quicklook/blob/main/scripts/benchmark_circumbinary.py)

Use Quicklook with the `tdv` extra installed and the matching fitter revision. For the original fitter, use the benchmark script from this report against an editable installation at `e5b04b9`. Download the K2 products for EPIC 219394517 (campaign 7) and EPIC 212173112 (campaign 5), or the TESS-SPOC sector 1 product for TIC 140659980. The TESS run takes the catalog row from the results bundle. [EVEREST archive](https://stdatu.stsci.edu/hlsp/everest) · [TESS-SPOC archive](https://archive.stsci.edu/hlsp/tess-spoc)

```bash
python scripts/benchmark_circumbinary.py campaign.fits --out k2.json
python scripts/benchmark_circumbinary.py sector1.fits --eb-catalog tess-holdout-prior.csv --out tess.json
```

## Event linking on the Kepler controls

Using the same Q4–Q8 event lists, binary ephemerides, and default mass-ratio trials, the highest-ranked Kepler-34 hypothesis links days 227.43, 508.33, and 513.85 into two conjunctions with a trial period of 281.78 days. It assigns A/B/B in chronological order. The published assignments are A/A/B. Kepler-35's highest-ranked hypothesis includes extra detections. A lower-ranked 63.31-day alias links the detected published windows on days 460.27 and 586.49 as two A crossings two cycles apart. These cases demonstrate the host and cycle-count ambiguity of the circular coplanar approximation. [Published event panels](https://arxiv.org/pdf/1204.3955#page=9)
