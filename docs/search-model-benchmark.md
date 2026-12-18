# Periodic transit search benchmark

Benchmark for [Quicklook issue #123](https://github.com/jpdeleon/quicklook/issues/123). The two search paths are biweight detrending followed by TLS and the joint rotation-GP transit search. The comparison uses Quicklook commit `59347da`, TLS 2.3.0, Wotan 1.10, and Lightkurve 2.6.0.

## Recommendation

Keep biweight as the default for single-target, batch, and fan-out runs for now. Joint GP is promising for active stars and was faster after warm-up on this CPU, including on stitched fast-cadence data. Before promoting it, measure both paths on a CUDA host and calibrate detection and iterative-search thresholds on a larger set of observed light curves. The [observed-data follow-up](observed-search-calibration.md) measures primary recovery and calibrates the iterative SDE cutoff on independent TESS targets.

## Method

The main experiment crosses two activity levels, two cadences (20 s and 120 s), and one or two sectors. Each of the eight configurations has three paired noise realizations. The mock light curves include a rotation signal with a harmonic and time-dependent amplitude, correlated noise on roughly hour timescales, cadence-scaled white noise, and missing cadences. Two-sector simulations have a ten-day inter-sector gap and a 0.3% flux step. Noise seeds are shared across configurations, so counts should be read as results for this test matrix.

Each base curve is searched as a no-injection control and with three exposure-integrated transit injections, one at a time. The shallow injection is 0.45 ppt deep and 90 minutes long, the short injection is 1.2 ppt deep and 30 minutes long, and the strong injection is 2.5 ppt deep and 120 minutes long. Injection periods span 2.3–4.8 days, with epochs drawn ahead of the search. A recovery requires the top peak's period to be within 1% and its epoch to be within half a transit duration. Harmonics do not count as recoveries.

Both models receive identical photometry and use a 0.8–12 day period range in the main matrix. The full-range spot checks use the standard 0.1-day floor and extended upper limit. The harness calls Quicklook's production flattening and search methods, including rotation-aware window selection for biweight and the model-specific edge cutoffs. It uses the default single GP filter, with stellar priors, catalog ephemerides, and raw sigma clipping omitted. Wall time covers detrending and periodic search through the initial vetting metrics. Catalog calls, downloads, plot generation, and TTV are outside the timed section. Runs used one search thread per process on an AMD EPYC 7542. Each configuration was pinned to a separate CPU. The warm timing summary excludes seed zero from each configuration to reduce startup and Numba compilation effects.

GTLS was unavailable on this host. These wall times compare CPU paths. A separate pilot captured first-call timing with a fresh Numba cache, since that affects latency on a clean install.

## Recovery and warm CPU time

| Simulated injection | Biweight + TLS | Joint GP |
|---|---:|---:|
| Shallow | 6/24 | 10/24 |
| Short | 9/24 | 22/24 |
| Strong | 16/24 | 24/24 |
| All | 31/72 | 56/72 |

Recovery on active curves increased from 4/36 to 28/36. On quiet curves it was 27/36 with biweight and 28/36 with joint GP. Every recovered peak passed both SDE cuts at 5.

| Cadence | Sectors | Biweight + TLS median | Joint GP median | Median paired speedup |
|---|---:|---:|---:|---:|
| 120 s | 1 | 2.97 s | 0.53 s | 5.8× |
| 120 s | 2 | 11.57 s | 1.19 s | 9.6× |
| 20 s | 1 | 27.67 s | 0.78 s | 35.0× |
| 20 s | 2 | 42.08 s | 1.51 s | 27.8× |

There are 16 warm pairs per row. The speedup compares the two production search paths, not the two noise models on equal data. The joint search bins the light curve to 10-minute bins before searching, while detrend-then-TLS searches every cadence. For a two-sector 20 s curve, that is roughly 6,900 points against roughly 196,000, so binning accounts for most of the larger 20 s speedups. The table measures per-target search time. Batch queue throughput, worker startup, and multi-thread scaling were outside the benchmark.

## SDE on no-injection controls

At the current `rank-tls` SDE cutoff (SDE > 5), 20 of 24 biweight controls and 18 of 24 joint GP controls passed. The iterative cutoff (SDE ≥ 5) gave the same counts. Applying the default ranking depth cut as well (1 to <100 ppt) leaves 11 biweight peaks and zero joint GP peaks. The other ranking filters were outside this comparison. The depth cut also limits sensitivity to the injected 0.45 ppt signals.

In a threshold sweep, SDE > 7 left 8 biweight and 1 joint GP control peaks. SDE > 8 left 5 biweight and zero joint GP control peaks. These results describe the simulated controls and are insufficient to set an operational threshold.

## Iterative search

On 12 simulated 120 s single-planet curves, biweight recovered the primary in 7 cases and joint GP in 12. Applying Quicklook's existing masking and re-search with `--min-sde-iterative 5 --max-planets 2` produced an extra candidate in 4 of the 7 biweight recoveries and 10 of the 12 joint GP recoveries. On the seven curves where both methods recovered the primary, biweight added an extra candidate on 4 and joint GP on 6. These are false secondary candidates on curves containing exactly one injected signal.

## Full period grid and first-call timing

On a quiet single-sector 120 s simulation, both models recovered the short injection on the standard period grid. On a stitched active 20 s simulation, only joint GP recovered it. The null and short searches took 44.2–46.2 s with biweight and 1.8–2.4 s with joint GP on that stitched curve. Those are two paired spot checks.

The first searches in the fresh-cache 120 s pilot took about 24 s for biweight and 67 s for joint GP. The next paired search in the same process took about 10 s and 0.5 s respectively. This one pilot shows the possible magnitude of JIT startup and is separate from the warm timing summary.

## SPOC light-curve checks

The observed comparison uses 120 s photometry for TIC 172370679, sector 15, and TIC 260128333, sectors 4–5. It also uses 20 s photometry for TIC 350618622, sectors 27–28, and TIC 464646604, sectors 103–104. Each was run without an injection and with the same three injections used in the simulations. All four targets use one injection draw (seed 0): the same period, and the same epoch offset from each light curve's first cadence. The original SPOC light curves were quality-masked and normalized per sector. They can contain unrelated astrophysical or instrumental signals, so the observed cases are excluded from the false-positive counts.

On the two stitched 20 s targets, joint GP recovered all six injections and biweight recovered one. Neither model recovered the six injections on the two 120 s targets. These four targets are a small check of the production data path.

## Reproduce

[Per-run results](data/search-model-benchmark.csv) include the main matrix, the observed runs, the iterative checks, the full-grid checks, and the fresh-cache pilot. The `dataset` column says which run each row came from, and `signal` is `none` for the no-injection controls.

Run from the repo root after installing the package. Each command writes one dataset; concatenate the files, keeping the first header, to rebuild the CSV.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run="python -m scripts.benchmark_search_models"

# Main matrix (192 rows).
$run synthetic.csv --dataset synthetic

# Iterative extra-candidate check (24 rows).
$run iterative.csv --dataset iterative --cadences 120 --signals strong --iterative-control

# Full-period-grid spot checks (8 rows).
$run full-quiet.csv --dataset full-range --full-period-range --replicates 1 \
    --cadences 120 --sectors 1 --activity quiet --signals none short
$run full-active.csv --dataset full-range --full-period-range --replicates 1 \
    --cadences 20 --sectors 2 --activity active --signals none short

# First-call pilot with an empty Numba cache (4 rows).
NUMBA_CACHE_DIR="$(mktemp -d)" $run cold.csv --dataset cold-pilot --replicates 1 \
    --cadences 120 --sectors 1 --activity quiet --signals none shallow

# SPOC light curves (32 rows): one --fits per target, sectors comma-separated.
$run observed.csv --dataset observed --replicates 0 \
    --fits tic172370679_s15.fits \
    --fits tic260128333_s04.fits,tic260128333_s05.fits \
    --fits tic350618622_s27.fits,tic350618622_s28.fits \
    --fits tic464646604_s103.fits,tic464646604_s104.fits
```

The `--fits` names stand for the SPOC light-curve files of those targets and sectors (20 s for TIC 350618622 and TIC 464646604, 120 s otherwise). The main matrix used one process per configuration, each pinned to its own CPU; the commands above run each dataset in a single process, so warm timings can differ. On a CUDA host with the GPU extra installed, the biweight arm uses Quicklook's normal GTLS dispatch and logs fallback to CPU if it occurs.
