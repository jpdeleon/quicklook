# Periodic search on observed TESS photometry

This extends the [search-model benchmark](search-model-benchmark.md) with injection recovery in a larger sample of actual TESS SPOC light curves and calibration of the iterative SDE cutoff. The two production search paths are rotation-aware biweight detrending followed by CPU TLS and the joint rotation-GP search.

## Findings

Joint GP recovered the stronger injected transit on **56/84** observed light curves, compared with **49/84** for biweight + CPU TLS. Each of the 49 biweight recoveries was also a joint-GP recovery. On the 32 held-out targets, the counts were 21 and 17. The counts were identical between the single- and double-injection trials. These are paired trials on the same TICs.

| Photometry | Targets | Biweight + CPU TLS | Joint GP |
|---|---:|---:|---:|
| 120 s, one sector | 32 | 21 | 23 |
| 120 s, two sectors | 32 | 16 | 19 |
| 20 s, two sectors | 20 | 12 | 14 |
| **All** | **84** | **49** | **56** |

### Iterative cutoff

At SDE ≥ 5, both searches returned an extra peak on nearly every eligible single-injection control. The table reports the calibration choice and its performance on the held-out TICs. Trials are conditional on the correct primary being found with SDE ≥ 5, including when the tested shared cutoff would prevent the masked re-search.

| Model and policy | SDE cutoff | Extra peaks on calibration controls | Extra peaks on holdout controls | Injected secondaries recovered on holdout |
|---|---:|---:|---:|---:|
| Biweight, current | 5 | 29/31 | 16/17 | 7/17 |
| Biweight, shared | 17 | 3/31 | 5/17 | 3/17 |
| Biweight, secondary-only | 18 | 3/31 | 6/17 | 3/17 |
| Joint GP, current | 5 | 34/35 | 20/21 | 12/21 |
| Joint GP, shared | 30 | 3/35 | 2/21 | 1/21 |
| Joint GP, secondary-only | 30 | 3/35 | 2/21 | 1/21 |

Joint GP's calibrated SDE ≥ 30 reached the 10% holdout target by point estimate (9.5%, 95% Wilson interval 2.7–28.9%). The shared cutoff prevented a second search on 13 of the 21 holdout single-injection trials that passed the original primary gate. Keeping the primary gate at 5 gave the same holdout result, with 1/21 injected secondaries recovered instead of 12/21 at the current cutoff. The biweight cutoffs exceeded the 10% target on holdout.

The observed comparison supports joint GP for primary detection. For iterative detection, SDE 30 is a conservative joint-GP cutoff for this sample, with substantial loss of sensitivity to second planets. I would keep it as an opt-in setting through `--min-sde-iterative 30` while evaluating secondary vetting beyond SDE. The present CLI applies that cutoff to both searches. The 21 eligible holdout controls leave substantial uncertainty about the extra-candidate rate on other targets.

The [per-search records](data/observed-search-results.csv) contain all 504 searches. The [threshold sweep](data/observed-search-thresholds.csv) includes both models, both threshold policies, and the calibration and holdout counts at every tested cutoff.

## Study design

The sample contains 84 distinct TICs drawn from the available SPOC light curves in the Lightkurve cache with a fixed seed. It includes 32 single-sector 120 s light curves, 32 stitched 120 s light curves and 20 stitched 20 s light curves. Each stitched light curve uses two consecutive sectors. The four TICs in the original benchmark were excluded. The manifest freezes the split within each cadence and sector group, with 52 TICs for calibration and 32 different TICs for holdout validation. The local cache is a convenience sample of targets with available products. TIC 67743054 failed the injection-coverage rule after quality masking. Before evaluating holdout recoveries, it was replaced by TIC 270705374 from the same 120 s single-sector holdout group. The manifest records the final sample.

SPOC photometry was quality-masked and normalized per sector, following the original benchmark. Each target supplied three searches per model.

- **Native.** Search the unmodified light curve. Native signals have no truth labels in this study.
- **Single injection.** Add one exposure-integrated transit at a period of 1.8–3.7 d, duration of 70–120 min, and depth of 2.5–5.0 ppt.
- **Double injection.** Keep the primary injection and add a transit at a period of 4.2–8.5 d, duration of 60–130 min, and depth of 0.6–2.4 ppt.

Injection draws use a TIC-specific seed and are identical for both models. Each signal has at least three sampled events. The secondary period avoids selected low-order period ratios and at least 80% of its in-transit samples survive the ideal primary transit mask, so the trial measures the iterative search with a reasonably observable second signal. To match an injection, the period must be within 1% and the phase-folded epoch must be within half the injected duration. The study scores recovery in primary-then-secondary order and checks how often the secondary appears first.

The run used Quicklook's search implementation at `450134a`, Lightkurve 2.6.0, TLS 2.3.0, and Wotan 1.10. Both models search a 0.8–12 d period range with stellar priors disabled and use Quicklook's usual transit mask, duplicate-period check and masked re-search. The experiment examines at most one secondary candidate. A single-injection control contributes to the iterative calibration if its first candidate matches the injection and has SDE ≥ 5. An accepted extra peak on such a control is counted as unmatched to a second injection. It may be a signal already present in the observed photometry.

The threshold rule was set before reviewing the run results. For each model, select the lowest tested threshold whose accepted extra-candidate rate is at most 10% on eligible calibration controls. The sweep tests integer SDE thresholds from 5 to 20, then 25, 30, and 40, with an option to suppress secondaries. It measures the same fixed denominator of eligible controls at every threshold. The **shared** policy models the current `--min-sde-iterative` option, which applies the cutoff to both the first and second detections. The **secondary-only** policy holds the first-detection gate at 5 and applies the calibrated cutoff to the second detection. The observed holdout is used to evaluate the frozen choices. Wilson intervals describe the sampling uncertainty in the reported binomial rates.

## Reproduce

Use the [target manifest](data/observed-search-targets.csv) to obtain the exact SPOC FITS files, with the product directory layout under Lightkurve's `mastDownload/TESS` cache. Run from the repository root.

```sh
export CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python -m scripts.calibrate_observed_search "$tess_cache" \
    docs/data/observed-search-targets.csv observed-results.csv --workers 8
python -m scripts.calibrate_observed_search "$tess_cache" \
    docs/data/observed-search-targets.csv observed-results.csv --summarize threshold-sweep.csv
```
